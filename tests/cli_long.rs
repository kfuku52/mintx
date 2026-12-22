use std::fs;
use std::path::Path;
use std::process::{Command, Output};

fn assemble(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "assemble", "-1", "short.fa", "-o", "out.fa", "--report", "report",
        ])
        .args(args)
        .output()
        .unwrap()
}

fn dna(state: &mut u64, n: usize) -> String {
    (0..n)
        .map(|_| {
            *state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(*state >> 62) as usize] as char
        })
        .collect()
}

fn rc(s: &str) -> String {
    String::from_utf8(mintx_kmer::reverse_complement_sequence(s.as_bytes())).unwrap()
}

fn short(dir: &Path, seqs: &[String]) {
    let mut reads = String::new();
    for (i, seq) in seqs.iter().enumerate() {
        for j in (0..seq.len() - 100).step_by(11).chain([seq.len() - 100]) {
            reads.push_str(&format!(">{i}-{j}\n{}\n", &seq[j..j + 100]));
        }
    }
    fs::write(dir.join("short.fa"), reads).unwrap();
}

#[test]
fn spanning_support_is_strand_independent_and_separate_from_quantification() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let seq = dna(&mut 51, 2000);
    short(dir, std::slice::from_ref(&seq));
    let run = assemble(dir, &["--quant-out", "quant"]);
    assert!(run.status.success(), "{:?}", run);
    let original = fs::read(dir.join("out.fa")).unwrap();
    let quant = fs::read(dir.join("quant")).unwrap();
    let mut insertion = seq.clone();
    insertion.insert(1000, 'G');
    fs::write(
        dir.join("l.fa"),
        format!(
            ">a\n{seq}\n>b\n{}\n>c\n{}\n>d\n{insertion}\n",
            rc(&seq),
            &seq[..700]
        ),
    )
    .unwrap();
    for threads in ["1", "4"] {
        let run = assemble(
            dir,
            &[
                "--long",
                "l.fa",
                "--long-platform",
                "pacbio",
                "--long-evidence",
                "evidence",
                "--quant-out",
                "quant",
                "-t",
                threads,
            ],
        );
        assert!(run.status.success(), "{:?}", run);
        assert_eq!(original, fs::read(dir.join("out.fa")).unwrap());
        assert_eq!(quant, fs::read(dir.join("quant")).unwrap());
        assert_eq!(
            fs::read_to_string(dir.join("evidence")).unwrap(),
            "transcript\tspanning_reads\tadded\ntx1\t3\tfalse\n"
        );
        let report = fs::read_to_string(dir.join("report")).unwrap();
        assert!(report.contains("long_records\t4\n"));
        assert!(report.contains("long_spanning\t3\n"));
    }
}

#[test]
fn invalid_long_libraries_do_not_publish_outputs() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    short(dir, &[dna(&mut 13, 530)]);
    fs::write(dir.join("l.fa"), ">x\nACGT\n").unwrap();
    fs::write(dir.join("bad.fq"), "@a\nTTT\n+\nI\n").unwrap();
    fs::write(dir.join("empty"), "").unwrap();
    fs::write(dir.join("out.fa"), "keep").unwrap();
    for args in [
        vec!["--long", "bad.fq"],
        vec!["--long", "empty"],
        vec!["--long-platform", "pacbio"],
        vec!["--long", "l.fa", "--long-platform", "bad"],
        vec!["--long-evidence", "new"],
        vec!["--long", "out.fa"],
        vec!["--long", "l.fa", "--long-evidence", "l.fa"],
        vec!["--long", "l.fa", "--long-evidence", "report"],
        vec!["--long", "l.fa", "--max-memory", "1"],
    ] {
        let run = assemble(dir, &args);
        assert!(!run.status.success(), "{args:?}");
        assert_eq!(fs::read(dir.join("out.fa")).unwrap(), b"keep");
        assert!(!dir.join("report").exists());
        assert!(!dir.join("new").exists());
    }
}
