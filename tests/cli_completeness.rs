use flate2::{write::GzEncoder, Compression};
use mintx_v3::genetic_code::GeneticCode;
use std::{
    fs,
    io::{Read, Write},
    path::{Path, PathBuf},
    process::Command,
};

const ALPHABET: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
const A: &str = "MKVATLYDLRMPVGWEYHQSTFAGNIEKRHCPFKDYASTIGMELQV";
const B: &str = "MSDIYNCAPLVTARFGESHHLMCAIPKLNVFTDEQWACVRFLSKGG";
const C: &str = "MNDYEVHITQAGSLRFFETYSKCKPTLADIQGVEFLWMSSQYAPFR";
const D: &str = "MTFGRISHLSTENPIAQLPWIMRDFGYCTHEALSFPDKNCGEKFRH";

fn dna(aa: &str) -> String {
    let code = GeneticCode::Standard;
    let mut dna = Vec::new();
    for residue in aa.bytes() {
        let triplet = (0..64)
            .map(|n| [n / 16, n / 4 % 4, n % 4].map(|i| b"TCAG"[i]))
            .find(|c| code.translate(c) == Some(residue))
            .unwrap();
        dna.extend(triplet);
    }
    String::from_utf8(dna).unwrap()
}

fn hmm(name: &str, aa: &str) -> String {
    let mut text=format!("HMMER3/f\nNAME  {name}\nLENG  {}\nALPH  amino\nHMM  A C D E F G H I K L M N P Q R S T V W Y\n",aa.len());
    for (i, residue) in aa.bytes().enumerate() {
        text.push_str(&(i + 1).to_string());
        for &c in ALPHABET {
            text.push_str(if c == residue { " 0.01" } else { " 7.56" });
        }
        text.push('\n');
    }
    text.push_str("//\n");
    text
}

fn lineage(dir: &Path, modern: bool) -> PathBuf {
    let path = dir.join("source");
    fs::create_dir_all(path.join("hmms")).unwrap();
    let version = if modern { "12.2" } else { "12" };
    fs::write(path.join("dataset.cfg"),format!("name=toy_odb{version}\ncreation_date=2026-01-21\nnumber_of_BUSCOs=4\nOrthoDB_version={version}\n")).unwrap();
    let mut ancestral = String::new();
    let mut scores = String::new();
    let mut lengths = String::new();
    for (i, aa) in [A, B, C, D].into_iter().enumerate() {
        let id = format!("{i}at99");
        fs::write(path.join(format!("hmms/{id}.hmm")), hmm(&i.to_string(), aa)).unwrap();
        ancestral.push_str(&format!(">{id}\n{aa}\n"));
        scores.push_str(&format!("{id} 99999\n"));
        if modern {
            lengths.push_str(&format!("{id} {} 2.0\n", aa.len()));
        } else {
            lengths.push_str(&format!("{id} 0 2.0 {}\n", aa.len()));
        }
    }
    fs::write(path.join("ancestral"), ancestral).unwrap();
    fs::write(path.join("ancestral_variants"), format!(">0at99_0\n{A}\n")).unwrap();
    fs::write(path.join("lengths_cutoff"), lengths).unwrap();
    fs::write(path.join("scores_cutoff"), scores).unwrap();
    path
}

fn command(dir: &Path) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mintx"));
    c.current_dir(dir)
        .env("MINTX_DB_DIR", dir.join("db"))
        .env("PATH", dir);
    c
}
fn run(dir: &Path, args: &[&str], ok: bool) -> String {
    let result = command(dir)
        .args(args)
        .arg("--no-auto-download-db")
        .output()
        .unwrap();
    let err = String::from_utf8(result.stderr).unwrap();
    assert_eq!(result.status.success(), ok, "{args:?}: {err}");
    err
}
fn read(dir: &Path, path: &str) -> String {
    let mut s = String::new();
    mintx_io::open_text(&dir.join(path))
        .unwrap()
        .read_to_string(&mut s)
        .unwrap();
    s
}
fn gzip(path: &Path, contents: &str) {
    let mut gz = GzEncoder::new(fs::File::create(path).unwrap(), Compression::fast());
    gz.write_all(contents.as_bytes()).unwrap();
    gz.finish().unwrap();
}

#[test]
fn six_frames_distinct_copies_and_independent_subset() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    lineage(dir, true);
    let rev = String::from_utf8(
        dna(A)
            .bytes()
            .rev()
            .map(mintx_kmer::complement_base)
            .collect(),
    )
    .unwrap();
    let reps = format!(">reverse description\nC{rev}CC\n>b\nT{}\n", dna(B));
    let input = format!(
        ">two_orfs\n{}TAA{}\n{reps}>part1\n{}\n>part2\n{}\n>repeat\n{}\n",
        dna(A),
        dna(A),
        dna(&C[..25]),
        dna(&C[21..]),
        "ACG".repeat(100)
    );
    gzip(&dir.join("full.fa.gz"), &input);
    gzip(&dir.join("rep.fa.gz"), &reps);
    let args = [
        "completeness",
        "-i",
        "full.fa.gz",
        "--lineage",
        "source",
        "--representatives",
        "rep.fa.gz",
        "-o",
        "sum.gz",
        "--marker-out",
        "calls.gz",
        "-t",
        "4",
    ];
    run(dir, &args, true);
    let calls = read(dir, "calls.gz");
    let summary = read(dir, "sum.gz");
    let mut single = args;
    single[12] = "1";
    run(dir, &single, true);
    assert_eq!(read(dir, "calls.gz"), calls);
    assert_eq!(read(dir, "sum.gz"), summary);
    let rows: Vec<Vec<_>> = calls
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), 4);
    assert_eq!(&rows[0][..3], ["0at99", "D", "reverse;two_orfs"]);
    assert_eq!(rows.iter().map(|r| r[1]).collect::<String>(), "DSFM");
    assert_eq!(rows.iter().map(|r| r[5]).collect::<String>(), "SSMM");
    let lines: Vec<Vec<_>> = summary.lines().map(|s| s.split('\t').collect()).collect();
    assert_eq!(&lines[1][7..13], ["4", "2", "1", "1", "1", "1"]);
    assert_eq!(lines[2][18], "0");
    assert_eq!(lines[2][19], "1");
    let ds = lines[0].iter().position(|s| *s == "D_to_S").unwrap();
    assert_eq!(lines[2][ds], "1");
    run(
        dir,
        &[
            "completeness",
            "--lineage",
            "source",
            "-i",
            "rep.fa.gz",
            "-o",
            "sum",
            "--marker-out",
            "calls",
        ],
        true,
    );
    let independent = read(dir, "calls");
    for (i, line) in independent.lines().skip(1).enumerate() {
        assert_eq!(&line.split('\t').collect::<Vec<_>>()[1..5], &rows[i][5..9]);
    }
}

#[test]
fn reject_bad_inputs_before_publishing() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    lineage(dir, false);
    fs::write(dir.join("summary"), "previous").unwrap();
    let args = [
        "completeness",
        "-i",
        "all",
        "--lineage",
        "source",
        "--representatives",
        "some",
        "-o",
        "summary",
    ];
    for (all, some, error) in [
        (">x\nACG\n", ">y\nACG\n", "absent"),
        (">x\nACG\n", ">x\nACA\n", "differs"),
        (">x\nACG\n>x\nACG\n", ">x\nACG\n", "duplicate transcript"),
        (
            ">x\nACG\n",
            ">x\nACG\n>x\nACG\n",
            "duplicate representative",
        ),
        (">x\nAZZ\n", ">x\nACG\n", "invalid nucleotide"),
        ("@x\nACG\n+\n!!!\n", ">x\nACG\n", "FASTA"),
        (">\nACG\n", ">x\nACG\n", "invalid FASTA ID"),
    ] {
        fs::write(dir.join("all"), all).unwrap();
        fs::write(dir.join("some"), some).unwrap();
        let err = run(dir, &args, false);
        assert!(err.contains(error), "{err}");
        assert_eq!(read(dir, "summary"), "previous");
    }
    for (flag, value, message) in [
        ("--marker-out", "./summary", "aliases"),
        ("--max-memory", "1", "budget"),
        ("--genetic-code", "7", "NCBI"),
        ("-t", "0", "zero"),
    ] {
        let mut options = args.to_vec();
        options.extend([flag, value]);
        let err = run(dir, &options, false);
        assert!(err.contains(message), "{err}");
    }
}

fn archive(dir: &Path, with_link: bool) -> PathBuf {
    let path = dir.join("lineage.tar.gz");
    let gz = GzEncoder::new(fs::File::create(&path).unwrap(), Compression::fast());
    let mut tar = tar::Builder::new(gz);
    tar.append_dir_all("toy_odb12", dir.join("source")).unwrap();
    if with_link {
        let mut header = tar::Header::new_gnu();
        header.set_entry_type(tar::EntryType::Symlink);
        header.set_size(0);
        tar.append_link(&mut header, "link", "../escape").unwrap();
    }
    tar.into_inner().unwrap().finish().unwrap();
    path
}

#[test]
fn legacy_archive_cache_reuse_corruption_and_validation() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = lineage(dir, false);
    let ensure = [
        "db",
        "ensure",
        "completeness",
        "--lineage",
        "lineage.tar.gz",
    ];
    archive(dir, false);
    assert!(run(dir, &ensure, true).contains("installed toy_odb12 "));
    assert!(!run(dir, &ensure, true).contains("installed"));
    let cache = dir
        .join("db/completeness")
        .join(mintx_v3::completeness::FORMAT);
    let path = fs::read_dir(cache).unwrap().next().unwrap().unwrap().path();
    let bytes = fs::read(&path).unwrap();
    let mut bad = bytes.clone();
    bad[2] ^= 1;
    fs::write(&path, bad).unwrap();
    assert!(run(dir, &ensure, true).contains("checksum"));
    assert_eq!(fs::read(&path).unwrap(), bytes);
    archive(dir, true);
    assert!(run(dir, &ensure, false).contains("archive entry"));
    assert!(!dir.join("escape").exists());
    archive(dir, false);
    let mut data = fs::read(dir.join("lineage.tar.gz")).unwrap();
    data.truncate(data.len() - 5);
    fs::write(dir.join("lineage.tar.gz"), data).unwrap();
    run(dir, &ensure, false);
    let mut local = ensure;
    local[4] = "source";
    run(dir, &local, true);
    fs::write(src.join("hmms/0at99.hmm"), hmm("other", A)).unwrap();
    assert!(run(dir, &local, false).contains("NAME"));
    fs::write(src.join("hmms/0at99.hmm"), hmm("0", A)).unwrap();
    fs::write(src.join("lengths_cutoff"), "0at99 2 4\n").unwrap();
    assert!(run(dir, &local, false).contains("cutoff count"));
    local[4] = "toy_odb12";
    assert!(run(dir, &local, false).contains("--no-auto-download-db"));
    local[4] = "../unknown_odb12";
    assert!(run(dir, &local, false).contains("versioned lineage"));
}

#[cfg(unix)]
#[test]
fn named_lineage_checks_download_then_reuses_locked_cache() {
    use std::os::unix::fs::PermissionsExt;
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    lineage(dir, false);
    let file = archive(dir, false);
    let curl = dir.join("curl");
    // PATH contains only this stub. No network, including on failure.
    fs::write(&curl,r#"#!/bin/sh
while [ "$1" != "-o" ]; do shift || exit 1; done
echo "$3" >> requests
case "$3" in
  https://busco-data.ezlab.org/v5/data/file_versions.tsv) /bin/cp versions "$2";;
  https://busco-data.ezlab.org/v5/data/lineages/toy_odb12.2026-01-21.tar.gz) /bin/cp lineage.tar.gz "$2";;
  *) exit 1;;
esac
"#).unwrap();
    fs::set_permissions(curl, fs::Permissions::from_mode(0o700)).unwrap();
    let args = ["db", "ensure", "completeness", "--lineage", "toy_odb12"];
    let versions = |hash: &str| {
        fs::write(
            dir.join("versions"),
            format!("toy_odb12\t2026-01-21\t{hash}\tEukaryota\tlineages\n"),
        )
        .unwrap()
    };
    versions(&"0".repeat(32));
    let result = command(dir).args(args).output().unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("MD5 mismatch"));
    run(dir, &args, false);
    versions(&format!("{:x}", md5::compute(fs::read(file).unwrap())));
    let mut jobs: Vec<_> = (0..3)
        .map(|_| {
            command(dir)
                .args(args)
                .stderr(std::process::Stdio::piped())
                .spawn()
                .unwrap()
        })
        .collect();
    for child in jobs.drain(..) {
        let result = child.wait_with_output().unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    run(dir, &args, true);
    assert!(command(dir).args(args).output().unwrap().status.success());
    assert_eq!(read(dir, "requests").lines().count(), 4);
}

#[test]
fn genetic_code_and_frameshift_alignment() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = lineage(dir, true);
    let recoded = A.replace(['L', 'P', 'S', 'K'], "W");
    fs::write(src.join("hmms/0at99.hmm"), hmm("0", &recoded)).unwrap();
    let seq = dna(&recoded)
        .as_bytes()
        .chunks_exact(3)
        .map(|c| {
            if c == b"TGG" {
                "TGA"
            } else {
                std::str::from_utf8(c).unwrap()
            }
        })
        .collect::<String>();
    let mut shifted = dna(B);
    shifted.insert(66, 'A');
    fs::write(
        dir.join("input"),
        format!(">recode\n{seq}\n>shift\n{shifted}\n"),
    )
    .unwrap();
    let mut args = [
        "completeness",
        "-i",
        "input",
        "--lineage",
        "source",
        "--marker-out",
        "hits",
        "-o",
        "sum",
        "--genetic-code",
        "1",
    ];
    run(dir, &args, true);
    assert!(read(dir, "hits")
        .lines()
        .nth(1)
        .unwrap()
        .starts_with("0at99\tM\t"));
    args[10] = "4";
    run(dir, &args, true);
    let hits = read(dir, "hits");
    assert!(hits.contains("0at99\tS\trecode\t1.00000"), "{hits}");
    assert!(hits.contains("1at99\tS\tshift\t"), "{hits}");
}

#[test]
fn retained_hits_can_be_relabeled_and_reclassified() {
    use mintx_v3::completeness::{Builder, Evidence, Transcript};
    let mut builder = Builder::default();
    for (path, text) in [
        (
            "dataset.cfg",
            "name=single_odb12.2\ncreation_date=2026-05-01\nnumber_of_BUSCOs=1\n".to_owned(),
        ),
        ("lengths_cutoff", format!("m {} 1\n", A.len())),
        ("scores_cutoff", "m 7000\n".to_owned()),
        ("hmms/m.hmm", hmm("m", A)),
        ("ancestral", format!(">m\n{A}\n")),
    ] {
        builder.add(path, text).unwrap();
    }
    let index = builder.build(Default::default()).unwrap();
    let mut evidence = Evidence::new(&index, GeneticCode::Standard);
    let full = dna(A);
    // Internal substitutions retain a continuous hit but it loses the
    // relative copy comparison when the exact protein is present.
    let mut weak = A.as_bytes().to_vec();
    for i in (7..40).step_by(4) {
        weak[i] = b'G';
    }
    let second = dna(std::str::from_utf8(&weak).unwrap());
    let partial = dna(&A[..25]);
    let tx = [("exact", &full), ("weak", &second), ("part", &partial)].map(|(id, s)| Transcript {
        id,
        sequence: s.as_bytes(),
        representative: false,
    });
    evidence.extend(&tx, 2, Default::default()).unwrap();
    let weak_hit = &evidence.record("weak").unwrap().hits[0];
    assert!(weak_hit.complete);
    assert_eq!(evidence.calls(false)[0].status, 'S');
    assert_eq!(evidence.calls(true)[0].status, 'M');
    evidence.label("part", true).unwrap();
    assert_eq!(evidence.calls(true)[0].status, 'F');
    evidence.label("weak", true).unwrap();
    assert_eq!(evidence.calls(true)[0].status, 'S');
    assert_eq!(evidence.calls(true)[0].hits[0].0, "weak");
    assert!(evidence.label("unknown", true).is_err());
}

#[test]
fn variant_seeds_recover_substitutions_and_simple_repeats_are_masked() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = lineage(dir, true);
    let mut variant = A.as_bytes().to_vec();
    for i in (4..variant.len()).step_by(5) {
        variant[i] = if variant[i] == b'V' { b'A' } else { b'V' };
    }
    let variant = std::str::from_utf8(&variant).unwrap();
    let repeat = "ACDE".repeat(12);
    fs::write(src.join("hmms/1at99.hmm"), hmm("1", &repeat)).unwrap();
    fs::write(
        dir.join("input"),
        format!(">alternate\n{}\n>simple\n{}\n", dna(variant), dna(&repeat)),
    )
    .unwrap();
    let args = [
        "completeness",
        "--lineage",
        "source",
        "-i",
        "input",
        "-o",
        "summary",
        "--marker-out",
        "calls",
    ];
    run(dir, &args, true);
    assert!(read(dir, "calls").contains("0at99\tM\t"));
    fs::write(
        src.join("ancestral_variants"),
        format!(">0at99_1\n{variant}\n"),
    )
    .unwrap();
    run(dir, &args, true);
    let calls = read(dir, "calls");
    assert!(calls.contains("0at99\tS\talternate"), "{calls}");
    assert!(calls.contains("1at99\tM\t"), "{calls}");
}
