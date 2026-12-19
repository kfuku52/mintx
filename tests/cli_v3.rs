use std::fs;
use std::path::Path;
use std::process::{Command, Output};

use mintx_io::{Reader, Record};

fn assemble(dir: &Path, flags: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "assemble",
            "--engine",
            "v3",
            "-1",
            "reads.fa",
            "-o",
            "out.fa",
            "--report",
            "report.tsv",
        ])
        .args(flags)
        .output()
        .unwrap()
}

fn reverse(seq: &str) -> String {
    let mut rec = Record {
        id: String::new(),
        seq: seq.as_bytes().to_vec(),
        qual: None,
    };
    rec.reverse_complement_in_place();
    String::from_utf8(rec.seq).unwrap()
}

const FRAGMENT: &str = concat!(
    "GCATTCTAAGCGAGACCGCGAAGGAATCGGAGCGGCTGAGAAGTCACCTACTCTC",
    "TGAAGCTCCTAGGTTGCGCTATCATGACGTCACAGAGTACGCATGAGTGATTGAT",
    "ATGGCTGCATGCGGCAATGAGCAGAGATTGCAGCCGCACTAACCCAAGTCCCTGA",
    "CTTGTGACGAAATACACTCGACGCA",
);

#[test]
fn v3_auto_k_outputs_the_paired_transcript_and_its_graph_path() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let left = &FRAGMENT[..100];
    let right = reverse(&FRAGMENT[90..]);
    for (name, mate, bases) in [("reads.fa", 1, left), ("mates.fa", 2, &right)] {
        let reads = (0..3)
            .map(|i| format!(">r{i}/{mate} note\n{bases}\n"))
            .collect::<String>();
        fs::write(dir.join(name), reads).unwrap();
    }
    let flags = [
        "-2",
        "mates.fa",
        "--check-pair-ids",
        "--gfa",
        "graphs/out.gfa",
        "--component-confidence",
        "confidence.tsv",
        "-l",
        "180",
    ];
    let result = assemble(dir, &flags);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let read = |name: &str| fs::read_to_string(dir.join(name)).unwrap();
    let report = read("report.tsv");
    for value in [
        "engine\tv3",
        "k\t25",
        "input_records\t6",
        "merged_pairs\t0",
        "fragment_bridges\t1",
        "output_records\t1",
    ] {
        assert!(report.lines().any(|s| s == value), "{report}");
    }
    let mut reader = Reader::from_path(&dir.join("out.fa")).unwrap();
    let rec = reader.next_record().unwrap().unwrap();
    assert_eq!(rec.id, "tx1");
    assert!(rec.seq == FRAGMENT.as_bytes() || rec.seq == reverse(FRAGMENT).as_bytes());
    assert!(reader.next_record().unwrap().is_none());
    assert!(read("confidence.tsv").contains("tx1\t190\t2\t1\t"));
    let gfa = read("graphs/out.gfa");
    assert!(gfa
        .lines()
        .any(|s| s.starts_with("L\t") && s.ends_with("\t10M")));
    assert!(gfa
        .lines()
        .any(|s| s.starts_with("P\ttx1\t") && s.ends_with("\t10M")));
    let fasta = read("out.fa");
    assert!(assemble(dir, &flags).status.success());
    assert_eq!(read("graphs/out.gfa"), gfa);
    assert_eq!(read("out.fa"), fasta);
}

#[test]
fn v3_single_end_honors_explicit_k_and_length_cutoff() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(
        dir.join("reads.fa"),
        format!(">a\n{FRAGMENT}\n>b\n{FRAGMENT}\n"),
    )
    .unwrap();
    for (len, keep) in [("190", true), ("191", false)] {
        let result = assemble(dir, &["-k", "21", "--min-len", len]);
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
        assert!(report.contains("\nk\t21\n"));
        assert_eq!(!fs::read(dir.join("out.fa")).unwrap().is_empty(), keep);
    }
}

#[test]
fn v3_rejects_mismatched_inputs_and_unsupported_options_before_publication() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("reads.fa"), ">a/1\nACGT\n>b/1\nTGCA\n").unwrap();
    fs::write(dir.join("wrong.fa"), ">a/2\nACGT\n>c/2\nTGCA\n").unwrap();
    fs::write(dir.join("short.fa"), ">a/2\nACGT\n").unwrap();
    fs::write(dir.join("out.fa"), "previous").unwrap();
    for (flags, msg) in [
        (vec!["-2", "wrong.fa"], "mate ID mismatch at pair 2"),
        (vec!["-2", "short.fa"], "different record counts at pair 2"),
        (vec!["--k", "24"], "v3 k must be"),
        (vec!["--min-len", "0"], "length must be positive"),
        (vec!["--v2-balanced"], "--v2-balanced is not supported"),
        (vec!["-m", "4"], "--min-count is not supported"),
    ] {
        let result = assemble(dir, &flags);
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && stderr.contains(msg),
            "{flags:?} {stderr}"
        );
        assert_eq!(fs::read(dir.join("out.fa")).unwrap(), b"previous");
        assert!(!dir.join("report.tsv").exists());
    }
}
