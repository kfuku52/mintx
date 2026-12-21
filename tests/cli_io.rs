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
    for engine in ["legacy", "v2", "v3"] {
        for &(out, report) in &paths {
            let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
                .current_dir(dir.path())
                .args([
                    "assemble", "--engine", engine, "-1", "input.fa", "-o", out, "--report", report,
                ])
                .output()
                .unwrap();
            assert!(!result.status.success());
            assert!(String::from_utf8_lossy(&result.stderr).contains("aliases"));
            assert_eq!(fs::read(dir.path().join("input.fa")).unwrap(), reads);
            assert!(!dir.path().join("out.fa").exists());
        }
    }
}

#[test]
fn counting_failure_removes_only_its_own_files() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(dir.path().join("bucket_00000.bin"), b"keep").unwrap();
    fs::write(dir.path().join("bad.fq"), b"@read\nACGT\n+\n!\n").unwrap();
    for (engine, options) in [
        ("legacy", &["--counter", "bucket", "--buckets", "4"][..]),
        ("v2", &["--v2-buckets", "4"][..]),
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir.path())
            .args([
                "assemble",
                "--engine",
                engine,
                "-1",
                "bad.fq",
                "-o",
                "out.fa",
                "--work-dir",
                ".",
            ])
            .args(options)
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains("FASTQ quality"));
        assert_eq!(
            fs::read(dir.path().join("bucket_00000.bin")).unwrap(),
            b"keep"
        );
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 2);
    }
}

#[cfg(unix)]
#[test]
fn v2_external_count_matches_in_memory_count_under_a_small_file_limit() {
    let dir = tempfile::tempdir().unwrap();
    let mut state = 17_u32;
    let mut reads = b">one\n".to_vec();
    for _ in 0..512 {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        reads.push(b"ACGT"[(state % 4) as usize]);
    }
    reads.push(b'\n');
    fs::write(dir.path().join("in.fa"), reads).unwrap();
    let mut reference = Vec::new();
    for (name, buckets, max_records) in [
        ("reference", Some("1"), "1024"),
        ("explicit", Some("4"), "1"),
        ("automatic", None, "1"),
    ] {
        let mut cmd = Command::new("sh");
        cmd.current_dir(dir.path()).args([
            "-c",
            "ulimit -n 64 && exec \"$@\"",
            "mintx-test",
            env!("CARGO_BIN_EXE_mintx"),
            "assemble",
            "--engine",
            "v2",
            "-1",
            "in.fa",
            "-o",
            name,
            "--v2-k",
            "15",
            "--v2-min-count",
            "1",
            "--v2-rescue-min-count",
            "1",
            "--v2-min-len",
            "30",
            "--v2-threads",
            "4",
            "--max-bucket-kmers",
            max_records,
        ]);
        if let Some(buckets) = buckets {
            cmd.args(["--v2-buckets", buckets]);
        }
        let output = cmd.output().unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let fasta = fs::read(dir.path().join(name)).unwrap();
        assert!(fasta.starts_with(b">"));
        if name == "reference" {
            reference = fasta;
        } else {
            assert_eq!(fasta, reference);
        }
    }
}

#[test]
fn strict_pair_check_identifies_the_first_swapped_mate_before_output() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(dir.path().join("l.fa"), b">a/1\nACGT\n>b/1\nACGT\n").unwrap();
    fs::write(dir.path().join("r.fa"), b">a/2\nACGT\n>c/2\nACGT\n").unwrap();
    fs::write(dir.path().join("out.fa"), b"previous output").unwrap();
    for counter in ["memory", "bucket"] {
        let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir.path())
            .args([
                "assemble",
                "--engine",
                "legacy",
                "-1",
                "l.fa",
                "-2",
                "r.fa",
                "-o",
                "out.fa",
                "--counter",
                counter,
                "--buckets",
                "4",
                "--check-pair-ids",
            ])
            .output()
            .unwrap();
        assert!(!result.status.success());
        let message = String::from_utf8_lossy(&result.stderr);
        assert!(message.contains("record 2") && message.contains("b/1") && message.contains("c/2"));
        assert_eq!(
            fs::read(dir.path().join("out.fa")).unwrap(),
            b"previous output"
        );
    }
}

#[test]
fn strict_count_preserves_reader_diagnostics_and_nonstandard_whitespace() {
    let dir = tempfile::tempdir().unwrap();
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir.path())
            .args([
                "assemble",
                "--engine",
                "legacy",
                "-1",
                "left",
                "-2",
                "right",
                "-o",
                "out.fa",
                "--check-pair-ids",
                "--counter",
                "bucket",
                "--buckets",
                "4",
                "--profile-only",
                "--report",
                "stats",
            ])
            .output()
            .unwrap()
    };
    // The ID validator treats indented FASTA headings as sequence lines.
    // The legacy counter recognizes two records in each file.
    fs::write(dir.path().join("left"), b">p/1\nacgt\n  >left-only\nacgt\n").unwrap();
    fs::write(
        dir.path().join("right"),
        b">p/2\nacgt\n  >right-only\nacgt\n",
    )
    .unwrap();
    let result = run();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(String::from_utf8_lossy(&result.stderr).contains("reads=4"));
    // The ID reader trims a padded FASTQ sequence. The historical counter
    // checks its original length against the quality, which must still fail.
    for name in ["left", "right"] {
        fs::write(dir.path().join(name), b"@p\n ACGA\n+\n!!!!\n").unwrap();
    }
    let result = run();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("EOF"));

    // The strict reader diagnoses the incomplete record before comparing IDs.
    fs::write(dir.path().join("left"), b"@broken/1\nACGA\n+\n!!!\n").unwrap();
    fs::write(dir.path().join("right"), b"@other/2\nACGA\n+\n!!!!\n").unwrap();
    let result = run();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr)
        .contains("unexpected EOF in FASTQ quality for broken/1"));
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
