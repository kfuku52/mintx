//! Offline end-to-end tests. The override serves local files only.
#![cfg(unix)]

use std::{
    fs,
    io::Write,
    os::unix::fs::{symlink, PermissionsExt},
    path::Path,
    process::{Command, Output},
};

use bzip2::{write::BzEncoder, Compression};
use flate2::write::GzEncoder;
use serde_json::json;

const RUN: &str = "DRR016127";
const CACHE: &str = "cache/ddbj/DRR016127";
const FILE: &str = "DRR016127.fastq.bz2";
const BASE: &str =
    "https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA001/DRA001688/DRX014496/";
const SEQ: &str = concat!(
    "GGGTCGGATCCATCGGGATGGTACAAGGCGACATACTAACTTCCATCGAGCAATCCGCTTGTGA",
    "ACGTTCTAAGCGAGACCGCGAAGGAATCGGAGCGGCTGAGAAGTCACCTACTCTGAAGCTCC",
    "TAGGTTGCGCTATCATGACGTCACAGAGTACGCATGAGTGATTGATATGGCTGCATGCGGCAAT",
);

// A probe can be delayed before or after the first byte. File transfers
// support a disconnect followed by a range with a matching or changed tag.
const CURL: &str = r#"#!/bin/sh
set -eu
for url do :; done
printf '%s\n' "$*" >> log
case "$url" in
  https://ddbj.nig.ac.jp/search/api/entries/sra-run/DRR016127)
    /bin/cat entry; exit ;;
  https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA001/DRA001688/DRX01449[67]/)
    /bin/cat index; exit ;;
  https://www.ebi.ac.uk/ena/portal/api/filereport*library_layout*)
    /bin/cat report; exit ;;
  https://www.ebi.ac.uk/ena/portal/api/filereport*run_accession,tax_id*)
    echo '[{"run_accession":"DRR016127","tax_id":"3702"}]'; exit ;;
  https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/3702)
    if [ -f replace ]; then
      path="cache/ddbj/DRR016127/$(/bin/cat replace)"
      /bin/cp "$path" copy
      /bin/mv copy "$path"
    fi
    echo '{"taxId":"3702","geneticCode":1}'; exit ;;
  https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA001/DRA001688/DRX01449[67]/*.fastq.bz2) provider=ddbj ;;
  https://ftp.sra.ebi.ac.uk/vol1/fastq/DRR016/DRR016127/*.fastq.gz) provider=ena ;;
  *) exit 1 ;;
esac
file=${url##*/}
part="cache/ddbj/DRR016127/.$file.part"
size=$(( $(/usr/bin/wc -c < "$file") + 0 ))
last=$((size-1))
tag='"origin"'
if [ -f weak ]; then tag='W/"origin"'; fi
inject_checkpoint() {
  if [ -f "inject-$1" ]; then
    printf keep > unexpected
    /bin/mv unexpected "$part.resume"
    if [ -f fail ]; then exit 22; fi
  fi
}
case "$*" in
  *"--continue-at 0 "*)
    echo "$provider full $file" >> transfers
    case "$provider" in
      ddbj)
        inject_checkpoint full
        if [ -f append ]; then printf keep >> "$part"; fi
        if [ -f overrun ]; then size=1; fi
        if [ -f legacy ]; then
          test ! -s "$part"
          /bin/cat "$file"; exit
        fi
        if [ -f mutate ]; then
          printf keep > cache/ddbj/DRR016127/fastq.verified.json
          exit 22
        fi
        if [ -f trickle ]; then
          printf 'HTTP/1.1 200 OK\r\nContent-Length: %s\r\nETag: %s\r\n\r\n' "$size" "$tag"
          i=0
          while [ "$i" -lt 20 ]; do
            /bin/dd if="$file" bs=1 skip="$i" count=1 2>/dev/null
            /bin/sleep 0.5
            i=$((i+1))
          done
          /bin/dd if="$file" bs=1 skip=20 2>/dev/null
          exit
        fi
        if [ -f interrupt ] || [ -f inject-suffix ]; then
          printf 'HTTP/1.1 200 OK\r\nContent-Length: %s\r\nETag: %s\r\n\r\n' "$size" "$tag"
          /bin/dd if="$file" bs=1 count=20 2>/dev/null
          exit 18
        fi ;;
    esac
    printf 'HTTP/1.1 200 OK\r\nContent-Length: %s\r\nETag: %s\r\n\r\n' "$size" "$tag"
    /bin/cat "$file" ;;
  *"--continue-at 20 "*)
    echo "$provider suffix" >> transfers
    inject_checkpoint suffix
    if [ -f overwrite ]; then
      printf 01234567890123456789 > "$part"
      exit 22
    fi
    case "$*" in
      *"Range: bytes=20-$last "*"If-Range: $tag "*) ;;
      *) exit 1 ;;
    esac
    if [ -f interrupt ]; then exit 22; fi
    if [ -f changed ]; then tag='"changed"'; fi
    [ -f legacy ] || printf 'HTTP/1.1 206 Partial\r\nContent-Range: bytes 20-%s/%s\r\nETag: %s\r\n\r\n' "$last" "$size" "$tag"
    /bin/dd if="$file" bs=1 skip=20 2>/dev/null ;;
  *"--continue-at "[1-9]*)
    [ -f trickle ] || exit 1
    echo "$provider retry" >> transfers
    printf 'HTTP/1.1 503 Unavailable\r\n\r\n' ;;
  *"Range: bytes=0-"*)
    if [ -f "ignore-$provider" ]; then
      printf 'HTTP/1.1 200 OK\r\nContent-Length: 9000000000\r\n\r\n'
      exec /bin/sleep 30
    fi
    if [ -f "slow-$provider" ]; then /bin/sleep 0.25; fi
    printf 'HTTP/1.1 206 Partial\r\nContent-Range: bytes 0-%s/%s\r\n\r\n' "$last" "$size"
    if [ -f "drip-$provider" ]; then
      /bin/dd if="$file" bs=1 count=1 2>/dev/null
      /bin/sleep 0.25
      /bin/dd if="$file" bs=1 skip=1 2>/dev/null
    else
      /bin/cat "$file"
    fi ;;
  *) exit 1 ;;
esac
"#;

fn bz2(data: &[u8]) -> Vec<u8> {
    let mut out = BzEncoder::new(Vec::new(), Compression::default());
    out.write_all(data).unwrap();
    out.finish().unwrap()
}

fn setup(paired: bool) -> tempfile::TempDir {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("curl"), CURL).unwrap();
    fs::set_permissions(dir.join("curl"), fs::Permissions::from_mode(0o700)).unwrap();
    let entry = json!({"identifier":RUN,"type":"sra-run","status":"public",
    "accessibility":"public-access","distribution":[
        {"type":"DataDownload","encodingFormat":"FASTQ","contentUrl":BASE}
    ]});
    fs::write(dir.join("entry"), entry.to_string()).unwrap();
    let mut index =
        String::from("<a href=\"?C=N;O=D\">Name</a><a href=\"DRR016128.fastq.bz2\">other</a>");
    let mut mate = mintx_io::Record {
        id: String::new(),
        seq: SEQ.as_bytes()[68..].to_vec(),
        qual: None,
    };
    mate.reverse_complement_in_place();
    let right = String::from_utf8(mate.seq).unwrap();
    for i in (1..=if paired { 2 } else { 1 }).rev() {
        let bases = if i == 2 {
            &right
        } else if paired {
            &SEQ[..124]
        } else {
            SEQ
        };
        let data: String = (1..=8)
            .map(|id| format!("@{RUN}.{id}/{i}\n{bases}\n+\n{}\n", "I".repeat(bases.len())))
            .collect();
        fs::write(dir.join(format!("{i}.fq")), &data).unwrap();
        let name = if paired {
            format!("{RUN}_{i}.fastq.bz2")
        } else {
            FILE.to_owned()
        };
        index.push_str(&format!("<a href=\"{name}\">{name}</a>\n"));
        fs::write(dir.join(&name), bz2(data.as_bytes())).unwrap();
    }
    fs::write(dir.join("index"), index).unwrap();
    fs::write(dir.join("tx.fa"), format!(">t\n{SEQ}\n")).unwrap();
    let mut out = GzEncoder::new(Vec::new(), flate2::Compression::default());
    out.write_all(&fs::read(dir.join("1.fq")).unwrap()).unwrap();
    let data = out.finish().unwrap();
    let report = json!([{"run_accession":RUN,"library_layout":"SINGLE",
        "fastq_bytes":data.len().to_string(),"fastq_md5":format!("{:x}",md5::compute(&data)),
        "fastq_ftp":"ftp.sra.ebi.ac.uk/vol1/fastq/DRR016/DRR016127/DRR016127.fastq.gz"}]);
    fs::write(dir.join("report"), report.to_string()).unwrap();
    fs::write(dir.join("DRR016127.fastq.gz"), data).unwrap();
    temp
}

// Leave ENA available for fallback but make its probe fail.
fn prefer_ddbj(flags: &[&str]) -> tempfile::TempDir {
    let tmp = setup(false);
    for flag in flags.iter().copied().chain(["ignore-ena"]) {
        fs::write(tmp.path().join(flag), "").unwrap();
    }
    tmp
}

fn run(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .env("MINTX_CURL", dir.join("curl"))
        .env("MINTX_VDB_LIBRARY", dir.join("unavailable"))
        .env("PATH", dir)
        .args(args)
        .args(["--sra-cache", "cache"])
        .output()
        .unwrap()
}

fn quant(dir: &Path, source: &str) -> Output {
    run(
        dir,
        &[
            "quant",
            "-i",
            RUN,
            "--read-source",
            source,
            "--transcripts",
            "tx.fa",
            "-o",
            "out",
        ],
    )
}

fn log(dir: &Path, name: &str) -> String {
    fs::read_to_string(dir.join(name)).unwrap()
}

fn success(out: Output) -> String {
    assert!(out.status.success(), "{out:?}");
    String::from_utf8(out.stderr).unwrap()
}

fn compare_local_quant(dir: &Path) {
    let args = [
        "quant",
        "-i",
        "1.fq",
        "--transcripts",
        "tx.fa",
        "-o",
        "local",
    ];
    success(run(dir, &args));
    assert_eq!(log(dir, "out"), log(dir, "local"));
}

#[test]
fn pinned_pair_matches_local_assembly_and_auto_quant_reuses_both_offline() {
    let tmp = setup(true);
    let dir = tmp.path();
    success(run(
        dir,
        &[
            "assemble",
            "-1",
            "1.fq",
            "-2",
            "2.fq",
            "-o",
            "local",
            "--quant-out",
            "local.tsv",
        ],
    ));
    success(run(
        dir,
        &[
            "assemble",
            "-i",
            "drr016127",
            "--read-source",
            "ddbj",
            "-o",
            "result",
            "--quant-out",
            "result.tsv",
        ],
    ));
    assert!(log(dir, "local").starts_with('>'));
    assert_eq!(log(dir, "result"), log(dir, "local"));
    assert_eq!(log(dir, "result.tsv"), log(dir, "local.tsv"));
    let requests = log(dir, "log");
    assert!(
        !requests.contains("library_layout")
            && !requests.contains("ncbi.")
            && !requests.contains("Range:")
    );
    assert_eq!(requests.matches("ddbj.nig.ac.jp/").count(), 4);
    assert_eq!(requests.matches("--max-filesize 1099511627776 ").count(), 2);
    assert_eq!(requests.matches("taxonomy/rest").count(), 1);
    fs::write(
        dir.join("curl"),
        "#!/bin/sh\necho unexpected >> log\nexit 1\n",
    )
    .unwrap();
    success(run(
        dir,
        &[
            "quant",
            "-i",
            RUN,
            "--transcripts",
            "local",
            "-o",
            "offline",
        ],
    ));
    assert_eq!(log(dir, "offline"), log(dir, "local.tsv"));
    assert_eq!(log(dir, "log"), requests);
    let second = dir.join(CACHE).join("DRR016127_2.fastq.bz2");
    let mut bytes = fs::read(&second).unwrap();
    bytes[5] ^= 1;
    fs::write(second, bytes).unwrap();
    assert!(!quant(dir, "ddbj").status.success());
    assert!(log(dir, "log").contains("unexpected"));
}

#[test]
fn full_bzip_validation_rejects_corruption_truncation_and_trailing_junk() {
    let tmp = setup(false);
    let dir = tmp.path();
    let path = dir.join(FILE);
    let data = fs::read(&path).unwrap();
    let mut corrupt = data.clone();
    corrupt[10] ^= 1; // first block CRC
    for suffix in [
        &corrupt[..],
        &data[..data.len() - 1],
        b"garbage",
        &bz2(b"")[..2],
    ] {
        let mut broken = data.clone();
        broken.extend_from_slice(suffix);
        fs::write(&path, broken).unwrap();
        let out = run(
            dir,
            &[
                "assemble",
                "-i",
                RUN,
                "--read-source",
                "ddbj",
                "--max-reads",
                "1",
                "-o",
                "out",
            ],
        );
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("bzip2"),
            "{out:?}"
        );
        assert!(!dir.join(CACHE).join("fastq.verified.json").exists());
        assert!(!dir.join(CACHE).join(FILE).exists());
    }
    fs::write(path, data.repeat(2)).unwrap();
    assert!(success(quant(dir, "ddbj")).contains("of 16 fragments"));
}

#[test]
fn auto_probes_latency_and_body_rate_and_ignores_full_responses() {
    for (flag, winner) in [
        ("slow-ena", "ddbj"),
        ("drip-ddbj", "ena"),
        ("ignore-ena", "ddbj"),
    ] {
        let tmp = setup(false);
        let dir = tmp.path();
        fs::write(dir.join(flag), "").unwrap();
        let stderr = success(quant(dir, "auto"));
        let requests = log(dir, "log");
        assert_eq!(requests.matches("Range: bytes=0-").count(), 2);
        assert!(
            requests.contains("--max-time 3 --max-filesize 65536 --header Range: bytes=0-65535")
        );
        if flag == "ignore-ena" {
            assert!(stderr.contains("range probe returned 200"), "{stderr}");
        }
        assert!(log(dir, "transfers").starts_with(winner), "{stderr}");
        assert!(stderr.contains("range estimate"));
        assert!(!requests.contains("locate.ncbi"));
        compare_local_quant(dir);
        success(quant(dir, "auto"));
        assert_eq!(log(dir, "log"), requests);
    }
}

#[test]
fn interrupted_download_switches_to_unprobeable_source_and_keeps_bound_checkpoint() {
    for change in [
        "none",
        "changed",
        "legacy",
        "no-checkpoint",
        "directory",
        "corrupt",
    ] {
        let tmp = prefer_ddbj(&["interrupt"]);
        let dir = tmp.path();
        let err = success(quant(dir, "auto"));
        assert!(
            err.contains("switching") && err.contains("choosing ENA"),
            "{err}"
        );
        let partial = dir.join(CACHE).join(format!(".{FILE}.part"));
        let checkpoint = partial.with_extension("part.resume");
        assert!(checkpoint.exists());
        assert_eq!(
            fs::read(&partial).unwrap(),
            fs::read(dir.join(FILE)).unwrap()[..20]
        );
        assert!(!dir.join(CACHE).join("fastq.verified.json").exists());
        assert!(dir.join("cache/ena/DRR016127/filereport.json").exists());
        let requests = log(dir, "log");
        success(quant(dir, "auto"));
        assert_eq!(log(dir, "log"), requests);
        fs::remove_file(dir.join("interrupt")).unwrap();
        fs::write(dir.join("transfers"), "").unwrap();
        match change {
            "changed" | "legacy" => fs::write(dir.join(change), "").unwrap(),
            "no-checkpoint" => fs::remove_file(&checkpoint).unwrap(),
            "corrupt" => fs::write(&partial, [42; 20]).unwrap(),
            "directory" => fs::write(
                dir.join("entry"),
                log(dir, "entry").replace("DRX014496", "DRX014497"),
            )
            .unwrap(),
            _ => (),
        }
        success(quant(dir, "ddbj"));
        let expected = match change {
            "none" => "ddbj suffix\n".to_owned(),
            "changed" | "legacy" => format!("ddbj suffix\nddbj full {FILE}\n"),
            _ => format!("ddbj full {FILE}\n"),
        };
        assert_eq!(log(dir, "transfers"), expected, "{change}");
        assert_eq!(
            fs::read(dir.join(CACHE).join(FILE)).unwrap(),
            fs::read(dir.join(FILE)).unwrap()
        );
        assert!(!checkpoint.exists() && !partial.exists());
    }
}

#[test]
fn rollback_preserves_concurrent_appends_and_stops_auto() {
    for failure in ["overrun", "interrupt"] {
        let tmp = prefer_ddbj(&["append", "weak", failure]);
        let dir = tmp.path();
        let out = quant(dir, "auto");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains("partial size changed"),
            "{failure}: {err}"
        );
        let part = dir.join(CACHE).join(format!(".{FILE}.part"));
        assert!(fs::read(part).unwrap().starts_with(b"keep"));
        assert_eq!(log(dir, "transfers"), format!("ddbj full {FILE}\n"));
        assert!(!dir.join("out").exists());
    }
}

#[test]
fn failed_suffix_cannot_hide_a_same_length_prefix_overwrite() {
    let tmp = prefer_ddbj(&["interrupt", "overwrite"]);
    let dir = tmp.path();
    let out = quant(dir, "auto");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "{err}");
    assert!(err.contains("changed") && err.contains(".part"), "{err}");
    let transfers = log(dir, "transfers");
    assert!(transfers.contains("ddbj suffix") && !transfers.contains("ena"));
    assert_eq!(
        log(&dir.join(CACHE), &format!(".{FILE}.part")),
        "01234567890123456789"
    );
    assert!(!dir.join("out").exists());
}

#[test]
fn local_changes_are_fatal_even_if_the_provider_fails() {
    let tmp = prefer_ddbj(&["mutate"]);
    let dir = tmp.path();
    let out = quant(dir, "auto");
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("cached file changed"),
        "{out:?}"
    );
    assert!(!log(dir, "transfers").contains("ena"));
    let marker = dir.join(CACHE).join("fastq.verified.json");
    assert_eq!(fs::read(&marker).unwrap(), b"keep");
    fs::remove_file(&marker).unwrap();
    symlink(dir.join("1.fq"), &marker).unwrap();
    let before = log(dir, "log");
    assert!(!quant(dir, "auto").status.success());
    assert_eq!(log(dir, "log"), before);
    fs::remove_file(&marker).unwrap();
    let lock = fs::File::open(dir.join(CACHE).join(".lock")).unwrap();
    lock.try_lock().unwrap();
    assert!(!quant(dir, "auto").status.success());
    assert_eq!(log(dir, "log"), before);
}

#[test]
fn unexpected_checkpoint_survives_failed_successful_and_interrupted_transfers() {
    for (when, flag) in [
        ("full", "fail"),
        ("full", "complete"),
        ("full", "interrupt"),
        ("suffix", "fail"),
        ("suffix", "complete"),
    ] {
        let tmp = prefer_ddbj(&[flag, &format!("inject-{when}")]);
        let dir = tmp.path();
        let out = quant(dir, "auto");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{when} {flag}: {err}");
        assert!(
            err.contains("cached file changed") && err.contains(".part.resume"),
            "{err}"
        );
        assert!(!log(dir, "transfers").contains("ena"));
        let cache = dir.join(CACHE);
        assert_eq!(log(&cache, &format!(".{FILE}.part.resume")), "keep");
        assert!(!cache.join(FILE).exists());
    }
}

#[test]
fn taxonomy_cannot_replace_the_verified_payload_marker_or_lock() {
    for name in [FILE, "fastq.verified.json", ".lock"] {
        let tmp = setup(false);
        let dir = tmp.path();
        fs::write(dir.join("replace"), name).unwrap();
        let out = quant(dir, "ddbj");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "{name}: {err}");
        assert!(
            err.contains("cached file changed") || err.contains("cache lock replaced"),
            "{err}"
        );
        assert!(err.contains(name) && !dir.join("out").exists(), "{err}");
    }
}

#[test]
fn auto_switches_when_a_fast_probe_is_followed_by_a_trickle() {
    let tmp = prefer_ddbj(&["trickle"]);
    let dir = tmp.path();
    let err = success(quant(dir, "auto"));
    assert!(
        err.contains("slow transfer") && err.contains("switching"),
        "{err}"
    );
    let transfers = log(dir, "transfers");
    assert!(transfers.starts_with("ddbj full") && transfers.contains("ena full"));
    assert_eq!(transfers.matches("ddbj retry").count(), 2, "{transfers}");
    let cache = dir.join(CACHE);
    let prefix = fs::read(cache.join(format!(".{FILE}.part"))).unwrap();
    assert!((1..20).contains(&prefix.len()));
    assert!(fs::read(dir.join(FILE)).unwrap().starts_with(&prefix));
    assert!(cache.join(format!(".{FILE}.part.resume")).exists());
    assert!(!cache.join("fastq.verified.json").exists());
}

#[test]
fn weak_etag_never_allows_a_suffix_or_an_unverified_prefix() {
    let tmp = prefer_ddbj(&["weak", "interrupt"]);
    let dir = tmp.path();
    let stderr = success(quant(dir, "auto"));
    assert!(stderr.contains("switching"), "{stderr}");
    let transfers = log(dir, "transfers");
    assert_eq!(transfers.matches("ddbj full").count(), 3);
    assert!(!transfers.contains("suffix"));
    let partial = dir.join(CACHE).join(format!(".{FILE}.part"));
    assert!(!partial.with_extension("part.resume").exists());
    assert_eq!(fs::metadata(partial).unwrap().len(), 0);
}

#[test]
fn damaged_second_mate_switches_whole_library_without_publishing_a_pair() {
    let tmp = setup(true);
    let dir = tmp.path();
    fs::write(dir.join("ignore-ena"), "").unwrap();
    fs::write(dir.join("DRR016127_2.fastq.bz2"), b"not a bz2 stream").unwrap();
    let err = success(quant(dir, "auto"));
    assert!(
        err.contains("bzip2") && err.contains("choosing ENA"),
        "{err}"
    );
    let cache = dir.join(CACHE);
    assert!(cache.join("DRR016127_1.fastq.bz2").exists());
    assert!(!cache.join("DRR016127_2.fastq.bz2").exists());
    assert!(!cache.join("fastq.verified.json").exists());
    compare_local_quant(dir);
}
