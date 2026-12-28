//! Competing read sources and an interrupted DRA pair larger than the probe budget.
#![cfg(unix)]

use std::{
    fs,
    io::Write,
    os::unix::fs::{symlink, DirBuilderExt, PermissionsExt},
    path::Path,
    process::{Command, Output},
};

use serde_json::json;

const RUN: &str = "DRR016127";
const BASE: &str =
    "https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA001/DRA001688/DRX014496/";
const CACHE: &str = "cache/ddbj/DRR016127";
const FIRST: &str = "DRR016127_1.fastq.bz2";
const SECOND: &str = "DRR016127_2.fastq.bz2";
const CURL: &str = r#"#!/bin/sh
set -eu
for url do :; done
echo "$*" >> requests
case "$url" in
  https://ddbj.nig.ac.jp/search/api/entries/sra-run/DRR016127) /bin/cat entry; exit ;;
  https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA001/DRA001688/DRX01449[67]/) /bin/cat index; exit ;;
  https://locate.ncbi.nlm.nih.gov/*) /bin/cat locate; exit ;;
  https://www.ebi.ac.uk/ena/portal/api/filereport*library_layout*)
    if test -e report; then /bin/cat report; exit; fi
    test -e retry || exit 22
    echo '[{"run_accession":"DRR016127","library_layout":"SINGLE","fastq_bytes":"811480793","fastq_md5":"d41d8cd98f00b204e9800998ecf8427e","fastq_ftp":"ftp.sra.ebi.ac.uk/vol1/fastq/DRR016/DRR016127/DRR016127.fastq.gz"}]'; exit ;;
  https://ftp.sra.ebi.ac.uk/vol1/fastq/DRR016/DRR016127/*.fastq.gz)
    if test -e report; then
      case "$*" in
        *"--continue-at 0 "*) /bin/cat "${url##*/}"; exit ;;
        *"Range: "*) printf 'HTTP/1.1 400 Bad Request\r\n\r\n'; exit ;;
        *) exit 22 ;;
      esac
    fi
    printf 'HTTP/1.1 200 OK\r\nContent-Length: 811480793\r\n\r\n'
    exec /bin/sleep 30 ;;
  https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA001/DRA001688/DRX01449[67]/*.fastq.bz2) file=${url##*/} ;;
  *) exit 22 ;;
esac
size=$(( $(/usr/bin/wc -c < "$file") + 0 ))
tag='"original"'
case "$*" in
  *"--continue-at 0 "*)
    echo "$file" >> full
    length="Content-Length: $size"
    if test "$file" = DRR016127_1.fastq.bz2; then
      if test -e chunked; then length='Transfer-Encoding: chunked'; fi
      if test -e chmod; then
        /bin/chmod 000 "cache/ddbj/DRR016127/.$file.part"
        if test -e fail; then printf 'HTTP/1.1 404 Not Found\r\n\r\n'; exit; fi
      fi
      if test -e redirect; then /bin/ln -s cache/ena/DRR016127 result; fi
      if test -e lock; then
        /bin/mv cache/DRR016127/.lock held
        printf keep > cache/DRR016127/.lock
      fi
      if test -e marker; then printf keep > cache/DRR016127/DRR016127.sra.verified; fi
      if test -e fail; then exit 22; fi
    fi
    printf 'HTTP/1.1 200 OK\r\n%s\r\nETag: %s\r\n\r\n' "$length" "$tag"
    if test "$file" = DRR016127_2.fastq.bz2 && ! test -e retry; then
      /bin/dd if="$file" bs=20 count=1 2>/dev/null
      exit 18
    fi
    /bin/cat "$file" ;;
  *"--continue-at 20 "*"If-Range: "*)
    test -e retry || exit 22
    printf 'HTTP/1.1 206 Partial\r\nContent-Range: bytes 20-%s/%s\r\nETag: %s\r\n\r\n' "$((size-1))" "$size" "$tag"
    /bin/cat suffix ;;
  *"Range: bytes=0-"*)
    case "$*" in
      *"--max-filesize 65536 --header Range: bytes=0-65535 "*) count=65536 ;;
      *"--max-filesize 1 --header Range: bytes=0-0 "*) count=1 ;;
      *) exit 22 ;;
    esac
    if test -e changed; then tag='"new"'; fi
    if test -e weak; then tag='W/"original"'; fi
    if test -e resized; then size=$((size+1)); fi
    if test -e replace; then printf keep > cache/ddbj/DRR016127/.mate1.verified.json; fi
    printf 'HTTP/1.1 206 Partial\r\nContent-Length: %s\r\nContent-Range: bytes 0-%s/%s\r\nETag: %s\r\n\r\n' "$count" "$((count-1))" "$size" "$tag"
    /bin/dd if="$file" bs="$count" count=1 2>/dev/null ;;
  *) exit 22 ;;
esac
"#;

fn run(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .env("MINTX_CURL", dir.join("curl"))
        .env("MINTX_VDB_LIBRARY", dir.join("test-vdb"))
        .env("PATH", dir)
        .args(args)
        .args(["--sra-cache", "cache"])
        .output()
        .unwrap()
}

fn quant(dir: &Path, source: &str) -> Output {
    let args = [
        "quant",
        "-i",
        RUN,
        "--read-source",
        source,
        "--transcripts",
        "tx.fa",
        "-o",
        "out",
    ];
    run(dir, &args)
}

fn setup(dir: &Path) {
    fs::write(dir.join("curl"), CURL).unwrap();
    fs::set_permissions(dir.join("curl"), fs::Permissions::from_mode(0o700)).unwrap();
    let entry = json!({"identifier":RUN, "type":"sra-run", "status":"public",
    "accessibility":"public-access", "distribution":[
        {"type":"DataDownload", "encodingFormat":"FASTQ", "contentUrl":BASE}
    ]});
    fs::write(dir.join("entry"), entry.to_string()).unwrap();
    fs::write(
        dir.join("index"),
        format!(r#"<a href="{FIRST}">1</a><a href="{SECOND}">2</a>"#),
    )
    .unwrap();
    let seq = "ACGT".repeat(32);
    fs::write(dir.join("tx.fa"), format!(">tx\n{seq}\n")).unwrap();
    for (i, name) in [FIRST, SECOND].into_iter().enumerate() {
        let mut encoder = bzip2::write::BzEncoder::new(Vec::new(), bzip2::Compression::fast());
        writeln!(
            encoder,
            "@pair/{}\n{seq}\n+\n{}",
            i + 1,
            "I".repeat(seq.len())
        )
        .unwrap();
        let bytes = encoder.finish().unwrap().repeat(1024);
        assert!(bytes.len() > 65536);
        fs::write(dir.join(name), &bytes).unwrap();
        if name == SECOND {
            fs::write(dir.join("suffix"), &bytes[20..]).unwrap();
        }
    }
}

fn interrupted(dir: &Path) -> usize {
    setup(dir);
    let out = quant(dir, "auto");
    assert!(!out.status.success(), "{out:?}");
    let cache = dir.join(CACHE);
    assert!(cache.join(".mate1.verified.json").exists());
    assert!(cache.join(format!(".{SECOND}.part.resume")).exists());
    assert!(!cache.join("fastq.verified.json").exists());
    assert!(!dir.join("out").exists());
    fs::write(dir.join("retry"), "").unwrap();
    fs::write(dir.join("full"), "").unwrap();
    fs::metadata(cache.join(FIRST)).unwrap().len() as usize
}

#[test]
fn retry_counts_only_reconfirmed_mates_and_never_publishes_an_incomplete_pair() {
    for change in [
        "auto", "pinned", "changed", "weak", "resized", "moved", "corrupt", "missing", "chunked",
    ] {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path();
        let cache = dir.join(CACHE);
        if change == "chunked" {
            fs::write(dir.join(change), "").unwrap();
        }
        let len = interrupted(dir);
        match change {
            "moved" => {
                let entry = log(dir, "entry");
                fs::write(dir.join("entry"), entry.replace("DRX014496", "DRX014497")).unwrap();
            }
            "corrupt" => fs::write(cache.join(FIRST), vec![0; len]).unwrap(),
            "missing" => fs::remove_file(cache.join(".mate1.verified.json")).unwrap(),
            _ => fs::write(dir.join(change), "").unwrap(),
        }
        let source = if change == "pinned" { "ddbj" } else { "auto" };
        let out = quant(dir, source);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{change}: {err}");
        let full = log(dir, "full");
        let reuse = matches!(change, "auto" | "pinned" | "chunked");
        assert_eq!(full.contains(FIRST), !reuse, "{change}: {err}");
        assert_eq!(full.contains(SECOND), change == "moved", "{change}: {err}");
        assert_eq!(err.contains("reusing verified DDBJ mate"), reuse, "{err}");
        if matches!(change, "auto" | "chunked") {
            assert!(
                err.contains(&format!("{} partial bytes", len + 20)),
                "{err}"
            );
            assert!(
                err.contains("range estimate") && err.contains("range probe returned 200"),
                "{err}"
            );
        } else if change == "moved" {
            assert!(err.contains(", 0 partial bytes"), "{err}");
        }
        assert!(!cache.join(".mate1.verified.json").exists());
        assert!(cache.join("fastq.verified.json").exists());
        for name in [FIRST, SECOND] {
            assert!(
                fs::read(cache.join(name)).unwrap() == fs::read(dir.join(name)).unwrap(),
                "{change}: {name}"
            );
        }
        let before = fs::read(dir.join("requests")).unwrap();
        assert!(quant(dir, "auto").status.success());
        assert_eq!(fs::read(dir.join("requests")).unwrap(), before);
    }
}

#[test]
fn changed_mate_record_during_probe_stops_before_either_transfer() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    interrupted(dir);
    fs::write(dir.join("replace"), "").unwrap();
    let out = quant(dir, "auto");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && err.contains("cached file changed"),
        "{err}"
    );
    let cache = dir.join(CACHE);
    assert_eq!(
        fs::read(cache.join(".mate1.verified.json")).unwrap(),
        b"keep"
    );
    assert!(!cache.join("fastq.verified.json").exists());
    assert!(fs::read(dir.join("full")).unwrap().is_empty());
}

fn serve_ena(dir: &Path, destination: &Path, paired: bool) -> String {
    let mut names = Vec::new();
    let mut sizes = Vec::new();
    let mut hashes = Vec::new();
    let files = if paired { 2 } else { 1 };
    for i in 1..=files {
        let name = if paired {
            format!("{RUN}_{i}.fastq.gz")
        } else {
            format!("{RUN}.fastq.gz")
        };
        let mut writer = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        writeln!(
            writer,
            "@seq/{i}\n{}\n+\n{}",
            "ACGT".repeat(31),
            "I".repeat(124)
        )
        .unwrap();
        let data = writer.finish().unwrap();
        fs::write(destination.join(&name), &data).unwrap();
        names.push(format!("ftp.sra.ebi.ac.uk/vol1/fastq/DRR016/{RUN}/{name}"));
        sizes.push(data.len().to_string());
        hashes.push(format!("{:x}", md5::compute(data)));
    }
    let report = json!([{
        "run_accession":RUN, "library_layout":if paired { "PAIRED" } else { "SINGLE" },
        "fastq_ftp":names.join(";"), "fastq_bytes":sizes.join(";"), "fastq_md5":hashes.join(";")
    }])
    .to_string();
    fs::write(dir.join("report"), &report).unwrap();
    report
}

fn serve_sra(dir: &Path) -> String {
    let cc = Command::new("cc")
        .args(["-shared", "-fPIC", "tests/fixtures/vdb.c", "-o"])
        .arg(dir.join("test-vdb"))
        .output()
        .unwrap();
    assert!(cc.status.success(), "{cc:?}");
    fs::write(
        dir.join("bases"),
        format!("{}NN{}", "ACGT".repeat(31), "ACGT".repeat(31)),
    )
    .unwrap();
    let md5 = format!("{:x}", md5::compute("abcdef"));
    let locate = json!({"result":[{"bundle":RUN, "status":200, "files":[{
        "accession":RUN,"type":"sra","size":6,"md5":md5,
        "locations":[{"link":"https://sra.ncbi.nlm.nih.gov/DRR016127"}]
    }]}]});
    fs::write(dir.join("locate"), locate.to_string()).unwrap();
    format!("6 {md5}\n")
}

fn private_dir(path: &Path) {
    fs::DirBuilder::new()
        .recursive(true)
        .mode(0o700)
        .create(path)
        .unwrap();
}

#[test]
fn fresh_metadata_repairs_verified_libraries_without_probes_or_transfers() {
    for source in ["ENA", "SRA"] {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path();
        setup(dir);
        // The payload server for this source refuses probes. DDBJ offers a
        // working range probe and a full pair if MinTx mistakenly downloads.
        let cache = dir.join(if source == "ENA" {
            "cache/ena/DRR016127"
        } else {
            "cache/DRR016127"
        });
        private_dir(&cache);
        let (marker, expected) = if source == "ENA" {
            (cache.join("filereport.json"), serve_ena(dir, &cache, true))
        } else {
            fs::write(cache.join("DRR016127.sra"), "abcdef").unwrap();
            (cache.join("DRR016127.sra.verified"), serve_sra(dir))
        };
        for invalid in [false, true] {
            if invalid {
                fs::write(&marker, "stale").unwrap();
            }
            fs::write(dir.join("requests"), "").unwrap();
            let out = quant(dir, "auto");
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                out.status.success() && err.contains(&format!("choosing {source}")),
                "{err}"
            );
            assert_eq!(fs::read_to_string(&marker).unwrap(), expected);
            let requests = log(dir, "requests");
            assert!(requests.contains("DRX014496/"), "{requests}");
            assert!(
                !requests.contains("Range:") && !requests.contains("--continue-at"),
                "{requests}"
            );
            assert!(quant(dir, "auto").status.success());
            assert_eq!(log(dir, "requests"), requests);
        }
    }
}

fn log(dir: &Path, name: &str) -> String {
    fs::read_to_string(dir.join(name)).unwrap()
}

#[test]
fn unprobeable_fallback_can_reject_resume_and_serve_a_full_get() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    setup(dir);
    serve_ena(dir, dir, false);
    fs::write(dir.join("fail"), "").unwrap();
    let cache = dir.join("cache/ena/DRR016127");
    private_dir(&cache);
    let name = "DRR016127.fastq.gz";
    let data = fs::read(dir.join(name)).unwrap();
    let part = cache.join(format!(
        ".{name}.{}-{:x}.part",
        data.len(),
        md5::compute(&data)
    ));
    fs::write(&part, &data[..3]).unwrap();
    let out = quant(dir, "auto");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        out.status.success() && err.contains("DDBJ failed, switching"),
        "{err}"
    );
    let calls = log(dir, "requests");
    assert_eq!(calls.matches("Range: bytes=3-").count(), 1);
    assert_eq!(calls.matches(name).count(), 3);
    assert!(!part.exists());
    assert_eq!(fs::read(cache.join(name)).unwrap(), data);
}

#[test]
fn offline_ena_hit_cannot_create_directories_in_an_unused_cache() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    setup(dir);
    serve_ena(dir, dir, false);
    assert!(quant(dir, "ena").status.success());
    let before = log(dir, "requests");
    symlink("cache", dir.join("alias")).unwrap();
    for root in ["cache", "new/../alias", "alias"] {
        if root == "alias" {
            fs::create_dir_all(dir.join(CACHE)).unwrap();
        }
        let path = format!("{root}/ddbj/{RUN}/.lock/../../../../result");
        let out = run(
            dir,
            &["quant", "-i", RUN, "--transcripts", "tx.fa", "-o", &path],
        );
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains("overlaps run cache"),
            "{err}"
        );
        assert!(!dir.join(CACHE).join(".lock").exists());
        assert_eq!(dir.join("cache/ddbj").exists(), root == "alias");
        assert!(!dir.join("result").exists());
    }
    // A missing directory followed by ".." can expose a shared ancestor.
    let out = run(
        dir,
        &[
            "quant",
            "-i",
            RUN,
            "--transcripts",
            "tx.fa",
            "-o",
            "new/../alias/../result",
        ],
    );
    assert!(out.status.success(), "{out:?}");
    assert_eq!(
        fs::read(dir.join("out")).unwrap(),
        fs::read(dir.join("result")).unwrap()
    );
    assert!(quant(dir, "auto").status.success());
    assert_eq!(log(dir, "requests"), before);
}

#[test]
fn malformed_ncbi_link_does_not_turn_a_remote_failure_into_a_curl_setup_error() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    setup(dir);
    serve_sra(dir);
    let mut locate: serde_json::Value = serde_json::from_str(&log(dir, "locate")).unwrap();
    locate["result"][0]["files"][0]["locations"][0]["link"] =
        json!("https://sra.ncbi.nlm.nih.gov/DRR\u{0}016127");
    fs::write(dir.join("locate"), locate.to_string()).unwrap();
    fs::write(dir.join("retry"), "").unwrap();
    let out = quant(dir, "auto");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{err}");
    assert!(
        err.contains("SRA unavailable")
            && err.contains("no supported public download location")
            && err.contains("choosing DDBJ"),
        "{err}"
    );
    let requests = log(dir, "requests");
    assert!(requests.contains("locate.ncbi") && !requests.contains("sra.ncbi"));
    assert_eq!(requests.matches("Range: bytes=0-").count(), 2);
}

#[test]
fn late_output_alias_cannot_overwrite_an_unselected_cache() {
    for command in ["assemble", "quant"] {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path();
        setup(dir);
        fs::write(dir.join("redirect"), "").unwrap();
        fs::write(dir.join("retry"), "").unwrap();
        let mut args = vec![command, "-i", RUN, "-o", "result/.lock"];
        if command == "quant" {
            args.extend(["--transcripts", "tx.fa"]);
        }
        let out = run(dir, &args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains("choosing DDBJ"), "{err}");
        assert!(dir.join("result").is_symlink());
        assert!(!out.status.success() && err.contains("run cache"), "{err}");
        assert_eq!(log(dir, "cache/ena/DRR016127/.lock"), "");
    }
}

#[test]
fn active_and_idle_caches_are_checked_before_switching_and_returning() {
    for (change, path, reason) in [
        ("lock", ".lock", "cache lock replaced"),
        ("marker", "DRR016127.sra.verified", "cached file changed"),
        ("chmod", ".part", "partial permissions"),
    ] {
        for fail in [true, false] {
            let tmp = tempfile::tempdir().unwrap();
            let dir = tmp.path();
            setup(dir);
            serve_sra(dir);
            serve_ena(dir, dir, false);
            // DDBJ wins the probe. ENA could serve a full transfer on failure.
            fs::write(dir.join("retry"), "").unwrap();
            fs::write(dir.join(change), "").unwrap();
            if fail {
                fs::write(dir.join("fail"), "").unwrap();
            }
            let out = quant(dir, "auto");
            let err = String::from_utf8_lossy(&out.stderr);
            assert_eq!(log(dir, "requests").matches("Range: bytes=0-").count(), 3);
            assert!(err.contains("choosing DDBJ"), "{err}");
            assert!(!out.status.success() && err.contains(reason), "{err}");
            assert!(!err.contains("switching") && !dir.join("out").exists());
            if change == "chmod" {
                assert!(err.contains(path), "{err}");
                assert_eq!(log(dir, "requests").matches("--continue-at").count(), 1);
            } else {
                assert_eq!(log(dir, &format!("cache/{RUN}/{path}")), "keep");
            }
        }
    }
}

#[test]
fn unavailable_ddbj_cannot_hide_an_unsafe_partial_or_checkpoint() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    setup(dir);
    serve_ena(dir, dir, false);
    fs::write(dir.join("entry"), "{}").unwrap();
    assert!(!quant(dir, "ddbj").status.success());
    let before = log(dir, "requests");
    for suffix in ["part", "part.resume"] {
        let path = dir.join(CACHE).join(format!(".{RUN}.fastq.bz2.{suffix}"));
        symlink(dir.join("tx.fa"), &path).unwrap();
        let out = quant(dir, "auto");
        assert!(!out.status.success(), "unexpected fallback for {suffix}");
        assert!(String::from_utf8_lossy(&out.stderr).contains("not a regular cache file"));
        assert_eq!(log(dir, "requests"), before);
        fs::remove_file(path).unwrap();
    }
}

#[test]
fn invalid_lookup_and_oversized_listing_stop_pinned_requests_but_auto_can_use_ena() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    setup(dir);
    serve_ena(dir, dir, false);
    let args = [
        "assemble",
        "-i",
        RUN,
        "--read-source",
        "ddbj",
        "--sra-lite",
        "-o",
        "out",
    ];
    let lite = run(dir, &args);
    assert!(
        !lite.status.success()
            && String::from_utf8_lossy(&lite.stderr).contains("--sra-lite cannot be combined")
    );
    assert!(!dir.join("requests").exists());
    let entry = log(dir, "entry");
    for invalid in [
        entry.replace("public-access", "controlled-access"),
        format!("{entry}{}", " ".repeat(1 << 20)),
        entry.replace(BASE, "https://untrusted.invalid/"),
        format!("HTTP/1.1 302 Found\r\nLocation: https://untrusted.invalid/\r\n\r\nHTTP/1.1 200 OK\r\n\r\n{entry}"),
    ] {
        fs::write(dir.join("entry"), invalid).unwrap();
        assert!(!quant(dir, "ddbj").status.success());
    }
    assert_eq!(log(dir, "requests").lines().count(), 4);
    assert!(log(dir, "requests")
        .lines()
        .all(|l| l.ends_with("/search/api/entries/sra-run/DRR016127")));
    fs::write(dir.join("entry"), entry).unwrap();
    let index = log(dir, "index");
    fs::write(dir.join("index"), format!("{index}{}", " ".repeat(2 << 20))).unwrap();
    assert!(!quant(dir, "ddbj").status.success());
    assert!(!dir.join("full").exists());
    assert!(!log(dir, "requests").contains("ebi.ac.uk"));
    let out = quant(dir, "auto");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{err}");
    assert!(
        err.contains("DDBJ unavailable") && err.contains("choosing ENA"),
        "{err}"
    );
}
