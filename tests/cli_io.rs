use std::fs;
use std::process::Command;

#[test]
fn assembly_rejects_colliding_outputs_before_writing() {
    let dir = tempfile::tempdir().unwrap();
    let reads = b">r\nACGTACGTACGTACGT\n";
    fs::write(dir.path().join("input.fa"), reads).unwrap();
    fs::hard_link(dir.path().join("input.fa"), dir.path().join("alias.fa")).unwrap();
    let mut paths = vec![
        ("input.fa", "report"),
        ("alias.fa", "report"),
        ("out.fa", "./out.fa"),
    ];
    if dir.path().join("INPUT.FA").exists() {
        paths.push(("out.fa", "OUT.FA"));
    }
    fs::write(dir.path().join("é.probe"), []).unwrap();
    if dir.path().join("e\u{301}.probe").exists() {
        paths.push(("é.fa", "e\u{301}.fa"));
    }
    for (out, report) in paths {
        let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir.path())
            .args(["assemble", "-1", "input.fa", "-o", out, "--report", report])
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains("aliases"));
        assert_eq!(fs::read(dir.path().join("input.fa")).unwrap(), reads);
        assert!(!dir.path().join("out.fa").exists());
    }
}

#[test]
fn malformed_paired_input_preserves_outputs_and_scratch_files() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(dir.path().join("out.fa"), b"previous output").unwrap();
    fs::write(dir.path().join("left"), b"@broken/1\nACGA\n+\n!!!\n").unwrap();
    fs::write(dir.path().join("right"), b"@other/2\nACGA\n+\n!!!!\n").unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir.path())
        .args([
            "assemble",
            "-1",
            "left",
            "-2",
            "right",
            "-o",
            "out.fa",
            "--fragment-storage",
            "disk",
            "--scratch-dir",
            ".",
        ])
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr)
        .contains("unexpected EOF in FASTQ quality for broken/1"));
    assert_eq!(
        fs::read(dir.path().join("out.fa")).unwrap(),
        b"previous output"
    );
    assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 3);
}

#[test]
fn failed_simulation_preserves_the_committed_generation() {
    let dir = tempfile::tempdir().unwrap();
    let run = |extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir.path())
            .args([
                "simulate",
                "-o",
                "sample",
                "--atomic-generation",
                "--transcripts",
                "1",
                "--fragments",
                "2",
            ])
            .args(extra)
            .output()
            .unwrap()
    };
    assert!(run(&[]).status.success());
    let pointer = dir.path().join("sample.current");
    let first = fs::read_to_string(&pointer).unwrap();
    let reads = dir.path().join(first.trim()).join("sample_1.fq");
    let saved = fs::read(&reads).unwrap();
    assert!(!saved.is_empty());
    assert!(!run(&["--frag-mean", "10000"]).status.success());
    assert_eq!(fs::read_to_string(&pointer).unwrap(), first);
    assert!(run(&["--seed", "17"]).status.success());
    assert_ne!(fs::read_to_string(&pointer).unwrap(), first);
    assert_eq!(fs::read(&reads).unwrap(), saved);
}

#[test]
fn previously_cached_swissprot_requires_a_valid_gzip_trailer() {
    let dir = tempfile::tempdir().unwrap();
    let cache = dir.path().join("swissprot/current");
    fs::create_dir_all(&cache).unwrap();
    let path = cache.join("uniprot_sprot.fasta.gz");
    use flate2::{write::GzEncoder, Compression};
    use std::io::Write;
    let mut gzip = GzEncoder::new(Vec::new(), Compression::default());
    gzip.write_all(b">test\nM\n").unwrap();
    let mut bytes = gzip.finish().unwrap();
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir.path())
            .args([
                "db",
                "ensure",
                "swissprot",
                "--db-dir",
                ".",
                "--no-auto-download-db",
            ])
            .output()
            .unwrap()
    };
    fs::write(&path, &bytes).unwrap();
    assert!(run().status.success());
    assert!(cache.join("gzip-verified-v1").is_file());
    bytes.pop();
    fs::write(&path, bytes).unwrap();
    assert!(!run().status.success());
}

#[test]
fn swissprot_uses_one_table_for_primary_and_candidate_transcripts() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("query.fa"), ">tx\nATGGCATAATAGGCTGCA\n").unwrap();
    fs::write(dir.join("other.fa"), ">rev\nTGCAGCCTATTATGCCAT\n").unwrap();
    fs::write(dir.join("db.fa"), ">sp|P1|TEST Protein\nMAQQAA\n").unwrap();
    let run = |id| {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .args([
                "swissprot",
                "annotate",
                "--mode",
                "sketch",
                "--query",
                "query.fa",
                "--candidate-fasta",
                "other=other.fa",
                "--swissprot-fasta",
                "db.fa",
                "--evidence-out",
                "hits.tsv",
                "--genetic-code",
                id,
                "--no-auto-download-db",
            ])
            .output()
            .unwrap()
    };
    for id in ["1", "6"] {
        let out = run(id);
        assert!(out.status.success(), "{out:?}");
        for (path, name) in [("hits.tsv", "tx"), ("other.fa.swissprot.tsv", "rev")] {
            let hits = fs::read_to_string(dir.join(path)).unwrap();
            if id == "1" {
                assert!(hits.is_empty());
            } else {
                assert!(hits.starts_with(&format!("{name}\tsp|P1|TEST\t")));
            }
        }
    }
    assert!(!run("17").status.success());
}
