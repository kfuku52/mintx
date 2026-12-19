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
fn v3_terminal_correction_leaves_exact_gfa_overlaps() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mut left = FRAGMENT[..100].to_owned();
    let terminal = if left.ends_with('T') { "A" } else { "T" };
    left.replace_range(99.., terminal);
    // Only the first left read extends into the region shared with R2.
    let shorter = &FRAGMENT[..78];
    let right = reverse(&FRAGMENT[84..]);
    fs::write(
        dir.join("reads.fa"),
        format!(">a/1\n{left}\n>b/1\n{shorter}\n>c/1\n{shorter}\n"),
    )
    .unwrap();
    fs::write(
        dir.join("mates.fa"),
        format!(">a/2\n{right}\n>b/2\n{right}\n>c/2\n{right}\n"),
    )
    .unwrap();
    let result = assemble(
        dir,
        &[
            "-2",
            "mates.fa",
            "--min-len",
            "190",
            "-k",
            "25",
            "--gfa",
            "graph.gfa",
        ],
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
    for value in ["trimmed_bases\t1", "trimmed_ends\t1", "fragment_bridges\t1"] {
        assert!(report.lines().any(|s| s == value), "{report}");
    }
    let mut reader = Reader::from_path(&dir.join("out.fa")).unwrap();
    let rec = reader.next_record().unwrap().unwrap();
    assert!(rec.seq == FRAGMENT.as_bytes() || rec.seq == reverse(FRAGMENT).as_bytes());
    assert!(reader.next_record().unwrap().is_none());
    let gfa = fs::read_to_string(dir.join("graph.gfa")).unwrap();
    for kind in ["L\t", "P\ttx1\t"] {
        assert!(
            gfa.lines()
                .any(|s| s.starts_with(kind) && s.ends_with("\t15M")),
            "{gfa}"
        );
    }
}

#[test]
fn v3_short_contigs_respect_the_explicit_minimum() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(
        dir.join("reads.fa"),
        format!(">a\n{FRAGMENT}\n>b\n{FRAGMENT}\n"),
    )
    .unwrap();
    for (args, minimum, expected) in [
        (&[][..], 150, true),
        (&["--min-len", "200"][..], 200, false),
    ] {
        assert!(assemble(dir, args).status.success());
        let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
        assert!(report.lines().any(|s| s == format!("min_len\t{minimum}")));
        let output = fs::read_to_string(dir.join("out.fa")).unwrap();
        assert_eq!(output.starts_with('>'), expected);
    }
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
        (vec!["--v3-threads", "0"], "thread count must be positive"),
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

#[test]
fn v3_batch_boundaries_leave_paths_and_evidence_unchanged() {
    use std::io::Write;
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let reads = dir.join("reads.fa");
    let left = &FRAGMENT[..100];
    let right = reverse(&FRAGMENT[90..]);
    let mut r1 = String::new();
    let mut r2 = String::new();
    for i in 0..4099 {
        r1.push_str(&format!(">r{i}/1\n{left}\n"));
        r2.push_str(&format!(">r{i}/2\n{right}\n"));
    }
    fs::write(&reads, r1).unwrap();
    fs::write(dir.join("r2.fa"), r2).unwrap();
    let run = |workers| {
        assemble(
            dir,
            &[
                "-2",
                "r2.fa",
                "--gfa",
                "paths.gfa",
                "-l",
                "180",
                "--component-confidence",
                "details.tsv",
                "--v3-threads",
                workers,
            ],
        )
    };
    let mut expected = None;
    for workers in ["1", "2", "4", "6"] {
        let output = run(workers);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let files = ["out.fa", "paths.gfa", "details.tsv"].map(|p| fs::read(dir.join(p)).unwrap());
        assert!(files.iter().all(|file| !file.is_empty()));
        if let Some(previous) = &expected {
            assert_eq!(previous, &files);
        }
        expected = Some(files);
    }
    let mut extra = fs::OpenOptions::new().append(true).open(reads).unwrap();
    writeln!(extra, ">unmatched/1\n{left}").unwrap();
    let output = run("4");
    assert!(!output.status.success());
    assert!(
        String::from_utf8_lossy(&output.stderr).contains("different record counts at pair 4100")
    );
    let files = ["out.fa", "paths.gfa", "details.tsv"].map(|p| fs::read(dir.join(p)).unwrap());
    assert_eq!(files, expected.unwrap());
}
