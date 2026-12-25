//! Input round trips. No network access, SRA Toolkit or samtools required.
use std::{
    fs,
    io::{Read, Write},
    path::Path,
    process::{Command, Output, Stdio},
};

const INSERT: &str = concat!(
    "GGGTCGGATCCATCGGGATGGTACAAGGCGACATACTAACTTCCATCGAGCAATCCGCTTGTGA",
    "ACGTTCTAAGCGAGACCGCGAAGGAATCGGAGCGGCTGAGAAGTCACCTACTCTCTGAAGCTCC",
    "TAGGTTGCGCTATCATGACGTCACAGAGTACGCATGAGTGATTGATATGGCTGCATGCGGCAAT",
);

fn record(name: &str, seq: &str) -> String {
    format!("@{name}\n{seq}\n+\n{}\n", "I".repeat(seq.len()))
}

fn setup() -> tempfile::TempDir {
    let tmp = tempfile::tempdir().unwrap();
    let mut mate = mintx_io::Record {
        id: String::new(),
        seq: INSERT.as_bytes()[68..].to_vec(),
        qual: None,
    };
    mate.reverse_complement_in_place();
    let mate = String::from_utf8(mate.seq).unwrap();
    let (mut left, mut right, mut both) = (String::new(), String::new(), String::new());
    for i in 1..=8 {
        let a = record(&format!("{i}/1"), &INSERT[..124]);
        let b = record(&format!("{i}/2"), &mate);
        left.push_str(&a);
        right.push_str(&b);
        both.push_str(&a);
        both.push_str(&b);
    }
    for (file, data) in [("1.fq", left), ("2.fq", right), ("pairs.fq", both)] {
        fs::write(tmp.path().join(file), data).unwrap();
    }
    tmp
}

fn mintx(dir: &Path, args: &[&str]) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_mintx"));
    cmd.current_dir(dir)
        .env("PATH", dir)
        .env("MINTX_VDB_LIBRARY", dir.join("test-vdb"))
        .args(args);
    cmd
}

fn ok(run: Output) {
    assert!(run.status.success(), "{run:?}");
}

fn same(dir: &Path, a: &str, b: &str) {
    let bytes = fs::read(dir.join(a)).unwrap();
    assert!(!bytes.is_empty());
    assert_eq!(bytes, fs::read(dir.join(b)).unwrap());
}

fn check_fragments(out: Output, n: usize) {
    assert!(
        String::from_utf8_lossy(&out.stderr).contains(&format!("of {n} fragments")),
        "{out:?}"
    );
    ok(out);
}

fn gzip(dir: &Path, name: &str, bytes: &[u8]) {
    let file = fs::File::create(dir.join(name)).unwrap();
    let mut out = flate2::write::GzEncoder::new(file, flate2::Compression::fast());
    out.write_all(bytes).unwrap();
    out.finish().unwrap();
}

fn gunzip(dir: &Path, name: &str) -> String {
    let file = fs::File::open(dir.join(name)).unwrap();
    let mut text = String::new();
    flate2::read::MultiGzDecoder::new(file)
        .read_to_string(&mut text)
        .unwrap();
    text
}

fn reference(dir: &Path) {
    ok(mintx(
        dir,
        &[
            "assemble",
            "-1",
            "1.fq",
            "-2",
            "2.fq",
            "-o",
            "ref.fa",
            "--quant-out",
            "ref.tsv",
        ],
    )
    .output()
    .unwrap());
}

#[test]
fn interleaved_replays_and_checks_stdin_mates() {
    let tmp = setup();
    let dir = tmp.path();
    reference(dir);
    ok(mintx(
        dir,
        &[
            "assemble",
            "--input",
            "pairs.fq",
            "--interleaved",
            "--report",
            "report.tsv",
            "-o",
            "tx.fa",
            "--quant-out",
            "counts",
        ],
    )
    .output()
    .unwrap());
    same(dir, "ref.fa", "tx.fa");
    same(dir, "ref.tsv", "counts");
    assert!(fs::read_to_string(dir.join("report.tsv"))
        .unwrap()
        .contains("orf_branch_paths\t0\n"));
    ok(mintx(
        dir,
        &[
            "quant",
            "--transcripts",
            "ref.fa",
            "-i",
            "-",
            "--interleaved",
            "-o",
            "stream",
        ],
    )
    .stdin(fs::File::open(dir.join("pairs.fq")).unwrap())
    .output()
    .unwrap());
    same(dir, "ref.tsv", "stream");
    for bad in [
        "@x/1\nC\n+\nI\n",
        ">x/1\nA\n>y/2\nC\n",
        ">x/2\nA\n>x/1\nC\n",
    ] {
        fs::write(dir.join("bad"), bad).unwrap();
        let result = mintx(
            dir,
            &["assemble", "-i", "bad", "--interleaved", "-o", "tx.fa"],
        )
        .output()
        .unwrap();
        assert!(!result.status.success());
        same(dir, "ref.fa", "tx.fa");
    }
    let result = mintx(
        dir,
        &[
            "assemble",
            "-i",
            "-",
            "-o",
            "tx.fa",
            "--quant-out",
            "counts",
        ],
    )
    .stdin(Stdio::null())
    .output()
    .unwrap();
    assert!(String::from_utf8_lossy(&result.stderr).contains("second pass"));
}

#[test]
fn paired_prefix_matches_manual_cut_and_gzip_results_are_reusable() {
    let tmp = setup();
    let dir = tmp.path();
    // The ninth pair is malformed. Neither an exact cap nor a spare read
    // should start parsing it, even while sampling for correction.
    let pairs = fs::read_to_string(dir.join("pairs.fq")).unwrap();
    gzip(dir, "extra.fq.gz", format!("{pairs}@broken\n").as_bytes());
    let files = [
        ("-o", "tx.fa"),
        ("--quant-out", "counts"),
        ("--representatives", "reps"),
        ("--representative-map", "map"),
        ("--representative-quant", "totals"),
        ("--gfa", "graph"),
        ("--component-confidence", "depth"),
        ("--filtered", "filtered"),
        ("--report", "report"),
    ];
    for (input, suffix) in [
        (&["-1", "1.fq", "-2", "2.fq"][..], ""),
        (
            &["-i", "extra.fq.gz", "--interleaved", "--max-reads", "17"][..],
            ".gz",
        ),
    ] {
        let mut cmd = mintx(dir, &["assemble", "--correction", "on"]);
        cmd.args(["--fragment-storage", "disk"]).args(input);
        for (flag, name) in files {
            cmd.arg(flag).arg(format!("{name}{suffix}"));
        }
        ok(cmd.output().unwrap());
    }
    for (_, name) in files {
        let plain = fs::read_to_string(dir.join(name)).unwrap();
        let decoded = gunzip(dir, &format!("{name}.gz"));
        if name == "report" {
            let stable = |s: &str| {
                s.lines()
                    .filter(|line| !line.contains("_ms\t"))
                    .collect::<Vec<_>>()
                    .join("\n")
            };
            assert_eq!(stable(&plain), stable(&decoded));
            assert!(decoded.contains("input_records\t16\n"));
        } else {
            assert_eq!(plain, decoded, "{name}");
        }
    }
    assert!(gunzip(dir, "tx.fa.gz").starts_with(">tx1 "));
    ok(mintx(dir, &["quant", "--transcripts", "tx.fa.gz"])
        .args(["-i", "extra.fq.gz", "--interleaved"])
        .args(["--max-reads", "16", "--representative-map", "map.gz"])
        .args(["--representative-quant", "groups.gz"])
        .args(["-o", "replay.GZ"])
        .output()
        .unwrap());
    assert_eq!(gunzip(dir, "replay.GZ"), gunzip(dir, "counts.gz"));
    assert_eq!(gunzip(dir, "groups.gz"), gunzip(dir, "totals.gz"));
    for support in ["replay.GZ", "depth.gz"] {
        ok(mintx(dir, &["select", "--transcripts", "tx.fa.gz"])
            .args(["--support", support])
            .args(["-o", "selected.gz", "--ranking", "rank.gz"])
            .output()
            .unwrap());
        assert_eq!(gunzip(dir, "selected.gz"), gunzip(dir, "tx.fa.gz"));
        assert!(gunzip(dir, "rank.gz").contains("\n1\ttx1\t"));
    }
    let old = fs::read(dir.join("replay.GZ")).unwrap();
    let bad = mintx(dir, &["quant", "--transcripts", "tx.fa.gz"])
        .args(["-i", "extra.fq.gz", "--interleaved"])
        .args(["-o", "replay.GZ"])
        .output()
        .unwrap();
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("broken"));
    assert_eq!(fs::read(dir.join("replay.GZ")).unwrap(), old);
}

#[test]
fn paired_gzip_base_budget_matches_a_manual_prefix_before_trimming() {
    let tmp = setup();
    let dir = tmp.path();
    // Eight 248-base pairs, then a 97-base pair before quality trimming.
    // A 2080-base budget leaves 96 bases. Stop even though pair ten would fit.
    for (side, length) in [(1, 63), (2, 34)] {
        let mut reads = fs::read_to_string(dir.join(format!("{side}.fq"))).unwrap();
        reads.push_str(
            &record(&format!("9/{side}"), &INSERT[..length]).replace("IIIIIIII\n", "!!!!!!!!\n"),
        );
        fs::write(dir.join(format!("manual{side}")), &reads).unwrap();
        reads.push_str(&record(&format!("10/{side}"), &INSERT[..15]));
        reads.push_str("@bad\n");
        gzip(dir, &format!("{side}.fq.gz"), reads.as_bytes());
    }
    let mut assemble = mintx(dir, &["assemble", "--trim-quality", "--correction", "on"]);
    assemble.args(["--quant-out", "counts", "-o", "tx"]);
    check_fragments(
        assemble
            .args(["-1", "manual1", "-2", "manual2"])
            .output()
            .unwrap(),
        9,
    );
    for (budget, n) in [("2080", 8), ("2081", 9), ("2111", 10)] {
        let args = [
            "-1",
            "1.fq.gz",
            "-2",
            "2.fq.gz",
            "--max-bases",
            budget,
            "--trim-quality",
        ];
        let out = mintx(dir, &["assemble", "--correction", "on"])
            .args(args)
            .args(["-o", "limited", "--quant-out", "integrated"])
            .output()
            .unwrap();
        check_fragments(out, n);
        let out = mintx(dir, &["quant", "--transcripts", "limited"])
            .args(args)
            .args(["-o", "standalone"])
            .output()
            .unwrap();
        check_fragments(out, n);
        same(dir, "standalone", "integrated");
        if n == 9 {
            same(dir, "tx", "limited");
            same(dir, "counts", "integrated");
        }
    }
}

#[test]
fn paired_gzip_trims_after_sampling_and_checks_the_first_uncapped_mate() {
    let tmp = setup();
    let dir = tmp.path();
    fs::write(dir.join("tx.fa"), format!(">tx\n{INSERT}\n")).unwrap();
    // Establish separate mates with a full sample of unplaceable pairs.
    // The subsequent pairs span a batch boundary and only map after trimming.
    let mut data = (record("s/1", "A") + &record("s/2", "C")).repeat(4096);
    let mate = mintx_kmer::reverse_complement_sequence(&INSERT.as_bytes()[112..]);
    let tail = format!(
        "@p/1\n{}NNNNNNNNNN\n+\n{}!!!!!!!!!!\n{}",
        &INSERT[..80],
        "I".repeat(80),
        record("p/2", std::str::from_utf8(&mate).unwrap())
    );
    data.push_str(&tail.repeat(1030));
    data.push_str(&record("bad/1", "A"));
    data.push_str(&record("other/2", "C"));
    gzip(dir, "mixed.fq.gz", data.as_bytes());
    let run = |args: &[&str]| {
        mintx(
            dir,
            &[
                "quant",
                "-i",
                "mixed.fq.gz",
                "--interleaved",
                "--trim-quality",
            ],
        )
        .args(["--transcripts", "tx.fa", "-o", "table.gz"])
        .args(args)
        .output()
        .unwrap()
    };
    let bases = (4096 * 2 + 1030 * (90 + mate.len())).to_string();
    for limit in [["--max-reads", "10253"], ["--max-bases", &bases]] {
        let out = run(&limit);
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("1030 of 5126 fragments assigned"),
            "{out:?}"
        );
        ok(out);
    }
    let saved = gunzip(dir, "table.gz");
    let bad = run(&[]);
    assert!(!bad.status.success());
    assert!(
        String::from_utf8_lossy(&bad.stderr).contains("mate ID mismatch at pair 5127"),
        "{bad:?}"
    );
    assert_eq!(gunzip(dir, "table.gz"), saved);
}

#[test]
fn single_end_limit_counts_before_filtering_and_continues_beyond_sampling() {
    let tmp = setup();
    let dir = tmp.path();
    fs::write(dir.join("tx.fa"), format!(">tx\n{INSERT}\n")).unwrap();
    let read = record("good", INSERT);
    let data = format!("{}{}", record("short", "AC"), read.repeat(4));
    fs::write(dir.join("single"), &data).unwrap();
    for (flags, fragments) in [
        (&["--max-reads", "1"][..], 1),
        (&["--max-reads", "3"], 3),
        (&["--max-reads", "5"], 5),
        (&["--max-reads", "10"], 5),
        (&["--max-bases", "193"], 1),
        (&["--max-bases", "194"], 2),
        (&["--max-bases", "15000000000"], 5),
        (&[], 5),
    ] {
        let mut cmd = mintx(dir, &["quant", "-i", "single"]);
        cmd.args(["--transcripts", "tx.fa", "-o", "q"]);
        let out = cmd.args(flags).output().unwrap();
        let expected = format!("{} of {fragments} fragments assigned", fragments - 1);
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(&expected),
            "{out:?}"
        );
        ok(out);
    }
    let prefix = format!("{}{}", record("tiny", "AC").repeat(8192), read.repeat(5));
    fs::write(dir.join("manual"), &prefix).unwrap();
    fs::write(dir.join("tail"), format!("{prefix}@bad\n")).unwrap();
    let run = |path: &str, output: &str, flags: &[&str]| {
        ok(mintx(dir, &["assemble", "-i", path])
            .args(["-o", output, "--correction", "off"])
            .args(["--report", "report"])
            .args(flags)
            .output()
            .unwrap());
        assert!(fs::read_to_string(dir.join("report"))
            .unwrap()
            .contains("input_records\t8197\n"));
    };
    run("manual", "expected", &[]);
    run("tail", "limited", &["--max-reads", "8197"]);
    same(dir, "expected", "limited");
    run("tail", "by_bases", &["--max-bases", "17344"]);
    same(dir, "expected", "by_bases");
}

#[test]
fn independent_limits_replay_the_prefix_and_unread_stdin_suffix() {
    let tmp = setup();
    let dir = tmp.path();
    reference(dir);
    fs::create_dir(dir.join("scratch")).unwrap();
    // More than one stdin buffer. The unlimited second pass must continue
    // from the original reader after replaying the recorded prefix.
    let pairs = fs::read(dir.join("pairs.fq")).unwrap().repeat(4);
    fs::write(dir.join("all"), &pairs).unwrap();
    for (flags, assembly_reads, quant_pairs) in [
        (
            ["--max-reads", "17", "--quant-max-reads", "unlimited"],
            16,
            32,
        ),
        (
            ["--max-reads", "16", "--assembly-max-reads", "unlimited"],
            64,
            8,
        ),
        (
            ["--assembly-max-reads", "16", "--quant-max-reads", "25"],
            16,
            12,
        ),
        // 2231 is one base short of nine pairs. Replay must include the
        // rejected ninth pair as well as the unread suffix.
        (
            ["--max-bases", "2231", "--quant-max-bases", "unlimited"],
            16,
            32,
        ),
        (
            ["--max-reads", "16", "--assembly-max-bases", "unlimited"],
            64,
            8,
        ),
        (["--max-bases", "1984", "--assembly-max-reads", "24"], 24, 8),
        (
            ["--max-reads", "24", "--assembly-max-bases", "1985"],
            16,
            12,
        ),
        (["--max-reads", "16", "--quant-max-bases", "2976"], 16, 12),
        (["--max-bases", "1985", "--quant-max-reads", "24"], 16, 12),
    ] {
        let out = mintx(dir, &["assemble", "-i", "-"])
            .args(["--interleaved", "--scratch-dir", "scratch"])
            .args(["-o", "tx", "--report", "report"])
            .args(["--quant-out", "counts"])
            .args(flags)
            .stdin(fs::File::open(dir.join("all")).unwrap())
            .output()
            .unwrap();
        check_fragments(out, quant_pairs);
        same(dir, "ref.fa", "tx");
        let report = fs::read_to_string(dir.join("report")).unwrap();
        assert!(
            report.contains(&format!("input_records\t{assembly_reads}\n")),
            "{report}"
        );
        let table = fs::read_to_string(dir.join("counts")).unwrap();
        assert!(
            table.contains(&format!("\t{quant_pairs}.000000\t{quant_pairs}\t0\n")),
            "{table}"
        );
        assert_eq!(fs::read_dir(dir.join("scratch")).unwrap().count(), 0);
    }

    // The group table alone requests integrated quantification. A spare
    // read in the assembly budget must not touch either invalid mate.
    for side in ["1", "2"] {
        let path = dir.join(format!("{side}.fq"));
        fs::OpenOptions::new()
            .append(true)
            .open(path)
            .unwrap()
            .write_all(b"@broken\n")
            .unwrap();
    }
    for flags in [
        ["--max-reads", "17", "--quant-max-reads", "9"],
        ["--max-bases", "1984", "--quant-max-bases", "992"],
    ] {
        ok(mintx(dir, &["assemble", "-1", "1.fq", "-2", "-"])
            .args(flags)
            .args(["--representatives", "reps"])
            .args(["--representative-quant", "group.gz"])
            .args(["-o", "tx"])
            .stdin(fs::File::open(dir.join("2.fq")).unwrap())
            .output()
            .unwrap());
        same(dir, "ref.fa", "tx");
        assert!(gunzip(dir, "group.gz").contains("\t4.000000\t"));
    }
}

#[test]
fn longer_quant_pass_reports_bad_stdin_tail_and_keeps_published_assembly() {
    let tmp = setup();
    let dir = tmp.path();
    reference(dir);
    let pairs = dir.join("pairs.fq");
    fs::OpenOptions::new()
        .append(true)
        .open(&pairs)
        .unwrap()
        .write_all(b"@bad\n")
        .unwrap();
    fs::write(dir.join("previous.gz"), b"keep").unwrap();
    let out = mintx(dir, &["assemble", "-i", "-"])
        .args(["--interleaved", "--assembly-max-reads", "16"])
        .args(["--quant-out", "previous.gz"])
        .args(["-o", "tx.gz"])
        .stdin(fs::File::open(pairs).unwrap())
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("unexpected EOF in FASTQ sequence for bad")
    );
    assert_eq!(
        gunzip(dir, "tx.gz"),
        fs::read_to_string(dir.join("ref.fa")).unwrap()
    );
    assert_eq!(fs::read(dir.join("previous.gz")).unwrap(), b"keep");
}

#[test]
fn hybrid_limits_leave_long_reads_intact_and_replay_a_pending_fasta_header() {
    let tmp = setup();
    let dir = tmp.path();
    let fasta: String = (0..12).map(|i| format!(">r{i}\r\n{INSERT}\r\n")).collect();
    fs::write(dir.join("all.fa"), fasta).unwrap();
    ok(mintx(dir, &["assemble", "-i", "-"])
        .args(["--max-reads", "6", "--quant-max-reads", "unlimited"])
        .args(["--long", "all.fa", "--long-evidence", "evidence.gz"])
        .args(["--report", "report.gz"])
        .args(["--quant-out", "counts.gz"])
        .args(["-o", "hybrid.gz"])
        .stdin(fs::File::open(dir.join("all.fa")).unwrap())
        .output()
        .unwrap());
    let report = gunzip(dir, "report.gz");
    assert!(report.contains("input_records\t6\n"));
    assert!(report.contains("long_records\t12\n"));
    assert!(gunzip(dir, "counts.gz").contains("\t12.000000\t12\t0\n"));
    assert!(gunzip(dir, "evidence.gz").contains("tx1"));
    ok(mintx(dir, &["long-quant", "--long", "all.fa"])
        .args(["--transcripts", "hybrid.gz"])
        .args(["-o", "long.gz"])
        .output()
        .unwrap());
    assert!(gunzip(dir, "long.gz").contains("tx1"));
}

#[test]
fn read_limits_require_positive_counts_and_applicable_phases() {
    let tmp = setup();
    let dir = tmp.path();
    for flags in [
        &["-i", "1.fq", "--max-reads", "0"][..],
        &["-i", "1.fq", "--max-reads", "unlimited"],
        &["-i", "1.fq", "--assembly-max-reads", "0"],
        &["-i", "1.fq", "--quant-max-reads", "unlimited"],
        &["-i", "1.fq", "--quant-out", "q", "--quant-max-reads", "0"],
        &["--long", "1.fq", "--max-reads", "2"],
        &["--long", "1.fq", "--assembly-max-reads", "unlimited"],
        &["--long", "1.fq", "--max-bases", "10"],
        &["--long", "1.fq", "--assembly-max-bases", "unlimited"],
        &["-i", "1.fq", "--max-bases", "0"],
        &["-i", "1.fq", "--assembly-max-bases", "0"],
        &["-i", "1.fq", "--quant-max-bases", "unlimited"],
        &["-i", "1.fq", "--quant-out", "q", "--quant-max-bases", "0"],
        &["-i", "1.fq", "--max-bases=10", "--max-reads=2"],
        &[
            "-i",
            "1.fq",
            "--assembly-max-bases=unlimited",
            "--assembly-max-reads=2",
        ],
        &[
            "-i",
            "1.fq",
            "--quant-out=q",
            "--quant-max-bases=10",
            "--quant-max-reads=unlimited",
        ],
    ] {
        let out = mintx(dir, &["assemble", "-o", "tx"])
            .args(flags)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(2), "{out:?}");
    }
    for flags in [
        &["--max-bases=0"][..],
        &["--max-bases=unlimited"],
        &["--max-bases=18446744073709551616"],
        &["--max-reads=1", "--max-bases=2"],
        &["--quant-max-bases=1"],
    ] {
        let out = mintx(
            dir,
            &["quant", "-i", "1.fq", "--transcripts", "tx", "-o", "q"],
        )
        .args(flags)
        .output()
        .unwrap();
        assert_eq!(out.status.code(), Some(2), "{out:?}");
    }
    for limit in [["--max-reads", "1"], ["--max-bases", "247"]] {
        let out = mintx(dir, &["assemble", "-1", "1.fq", "-2", "2.fq"])
            .args(limit)
            .args(["-o", "tx"])
            .output()
            .unwrap();
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("no reads"));
        assert!(!dir.join("tx").exists());
    }
}

#[cfg(unix)]
mod sra {
    use super::*;
    use std::os::unix::fs::{symlink, PermissionsExt};
    fn tool(dir: &Path, name: &str, script: &str) {
        let path = dir.join(name);
        fs::write(&path, format!("#!/bin/sh\nset -eu\n{script}\n")).unwrap();
        fs::set_permissions(&path, fs::Permissions::from_mode(0o700)).unwrap();
    }

    fn library(dir: &Path) {
        build_library(dir, false);
    }

    fn build_library(dir: &Path, config: bool) {
        let reads = fs::read_to_string(dir.join("pairs.fq")).unwrap();
        let mut seqs = reads.lines().skip(1).step_by(4);
        let bases = format!("{}NN{}", seqs.next().unwrap(), seqs.next().unwrap());
        fs::write(dir.join("bases"), bases).unwrap();
        let mut cc = Command::new("cc");
        if config {
            cc.arg("-DTEST_SCHEMA_CONFIG");
        }
        ok(cc
            .args(["-shared", "-fPIC", "tests/fixtures/vdb.c", "-o"])
            .arg(dir.join("test-vdb"))
            .output()
            .unwrap());
    }

    #[test]
    fn schema_parser_is_scoped_to_setup_and_retries_only_before_reading() {
        let tmp = setup();
        let dir = tmp.path();
        reference(dir);
        build_library(dir, true);
        let run = |mode: &str, explicit: bool, expected: &str| {
            fs::write(dir.join("local.sra"), mode).unwrap();
            fs::write(dir.join("parsers"), "").unwrap();
            let mut cmd = mintx(
                dir,
                &[
                    "assemble",
                    "-i",
                    "local.sra",
                    "-o",
                    "tx.fa",
                    "--quant-out",
                    "counts",
                ],
            );
            if explicit {
                cmd.env("VDB_SCHEMA", "2");
            } else {
                cmd.env_remove("VDB_SCHEMA");
            }
            let out = cmd.output().unwrap();
            assert_eq!(
                fs::read_to_string(dir.join("parsers")).unwrap(),
                expected,
                "{out:?}"
            );
            out
        };
        // Assembly and quantification each open the library once.
        for (mode, explicit, expected) in [
            ("flat", false, "11"),
            ("v2", false, "1212"),
            ("flat", true, "22"),
        ] {
            ok(run(mode, explicit, expected));
            same(dir, "ref.fa", "tx.fa");
            same(dir, "ref.tsv", "counts");
        }
        let failed = run("late", false, "1");
        assert!(!failed.status.success());
        assert!(String::from_utf8_lossy(&failed.stderr).contains("SRA spot 49"));
    }

    #[test]
    fn vdb_spots_skip_technical_reads_and_preserve_existing_output_on_errors() {
        let tmp = setup();
        let dir = tmp.path();
        reference(dir);
        library(dir);
        let args = [
            "assemble",
            "-i",
            "local.sra",
            "-o",
            "tx.fa",
            "--report",
            "report",
            "--quant-out",
            "counts",
        ];
        let run = |mode: &str| {
            fs::write(dir.join("local.sra"), mode).unwrap();
            mintx(dir, &args).output().unwrap()
        };
        for mode in ["flat", "database"] {
            ok(run(mode));
            same(dir, "ref.fa", "tx.fa");
            same(dir, "ref.tsv", "counts");
        }
        ok(run("mixed"));
        let report = fs::read_to_string(dir.join("report")).unwrap();
        for expected in ["input_records\t17", "input_pairs\t8", "input_singletons\t1"] {
            assert!(report.contains(expected), "{report}");
        }
        fs::write(dir.join("tx.fa"), "original").unwrap();
        for (mode, error) in [
            ("late", "SRA spot 49"),
            ("load_error", "SRA spot 44"),
            ("empty_block", "invalid VDB blob range"),
            ("short", "READ and QUALITY"),
            ("width", "cell layout"),
            ("three", "more than two"),
        ] {
            let out = run(mode);
            assert!(
                !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(error),
                "{out:?}"
            );
            assert_eq!(fs::read_to_string(dir.join("tx.fa")).unwrap(), "original");
        }
        fs::write(dir.join("local.sralite"), "flat").unwrap();
        let mut lite = args;
        lite[2] = "local.sralite";
        ok(mintx(dir, &lite).output().unwrap());
        same(dir, "ref.fa", "tx.fa");
        assert!(!mintx(dir, &lite)
            .arg("--trim-quality")
            .output()
            .unwrap()
            .status
            .success());
    }

    #[test]
    fn archive_limits_count_biological_segments_and_stop_at_the_first_pair_that_wont_fit() {
        let tmp = setup();
        let dir = tmp.path();
        library(dir);
        for path in ["local.sra", "local.sralite"] {
            fs::write(dir.join(path), "prefix").unwrap();
            // Pair, technical-only spot, three pairs, singleton, pair, singleton.
            for (flag, limit, pairs, singles) in [
                ("--max-reads", "8", 4, 0),
                ("--max-reads", "9", 4, 1),
                ("--max-reads", "10", 4, 1),
                ("--max-reads", "12", 5, 2),
                ("--max-reads", "50", 5, 2),
                ("--max-bases", "992", 4, 0),
                ("--max-bases", "1116", 4, 1),
                // 124 spare bases would fit the last singleton, but not the pair.
                ("--max-bases", "1240", 4, 1),
                ("--max-bases", "1364", 5, 1),
                ("--max-bases", "15000000000", 5, 2),
            ] {
                let out = mintx(dir, &["assemble", "-i", path])
                    .args([flag, limit])
                    .args(["-o", "tx.gz", "--report", "report"])
                    .args(["--quant-out", "counts.gz"])
                    .output()
                    .unwrap();
                check_fragments(out, pairs + singles);
                let report = fs::read_to_string(dir.join("report")).unwrap();
                for (key, expected) in [
                    ("input_pairs", pairs),
                    ("input_singletons", singles),
                    ("input_records", pairs * 2 + singles),
                ] {
                    assert!(report.contains(&format!("{key}\t{expected}\n")), "{report}");
                }
            }
            // The final spot fails even on a metadata read.
            fs::write(dir.join(path), "late").unwrap();
            let out = mintx(dir, &["assemble", "-i", path])
                .args(["--max-reads", "8", "--quant-max-reads", "14"])
                .args([
                    "-o",
                    "tx.gz",
                    "--report",
                    "report",
                    "--quant-out",
                    "integrated.gz",
                ])
                .output()
                .unwrap();
            check_fragments(out, 7);
            assert!(fs::read_to_string(dir.join("report"))
                .unwrap()
                .contains("input_records\t8\n"));
            let args = [
                "quant",
                "-i",
                path,
                "--transcripts",
                "tx.gz",
                "-o",
                "counts.gz",
            ];
            for limit in [["--max-reads", "14"], ["--max-bases", "1736"]] {
                check_fragments(mintx(dir, &args).args(limit).output().unwrap(), 7);
                assert_eq!(gunzip(dir, "integrated.gz"), gunzip(dir, "counts.gz"));
            }
            let saved = gunzip(dir, "counts.gz");
            let bad = mintx(dir, &args).output().unwrap();
            assert!(!bad.status.success());
            assert!(String::from_utf8_lossy(&bad.stderr).contains("SRA spot 49"));
            assert_eq!(gunzip(dir, "counts.gz"), saved);
        }
    }

    #[test]
    fn mixed_sra_batches_keep_whole_spots_across_independent_limits() {
        let tmp = setup();
        let dir = tmp.path();
        library(dir);
        fs::write(dir.join("local.sra"), "many").unwrap();
        // Each six spots contribute four pairs, one singleton and one
        // technical spot. A spare read cannot admit the next pair.
        let run = mintx(dir, &["assemble", "-i", "local.sra", "--correction", "off"])
            .args(["--max-reads", "9001", "--quant-max-bases", "1227600"])
            .args(["-o", "tx.gz", "--report", "report", "--quant-out", "fit.gz"])
            .output()
            .unwrap();
        check_fragments(run, 5500);
        let report = fs::read_to_string(dir.join("report")).unwrap();
        for line in [
            "input_pairs\t4000",
            "input_singletons\t1000",
            "input_records\t9000",
        ] {
            assert!(report.lines().any(|s| s == line), "{report}");
        }
        // Quantification includes 1100 complete groups at 124 bases/read.
        let replay = mintx(dir, &["quant", "-i", "local.sra", "--transcripts", "tx.gz"])
            .args(["--max-reads", "9900", "-o", "standalone.gz", "-t", "1"])
            .output()
            .unwrap();
        check_fragments(replay, 5500);
        assert_eq!(gunzip(dir, "fit.gz"), gunzip(dir, "standalone.gz"));
    }

    #[test]
    fn long_sequences_skip_quality_blocks_and_reject_paired_spots() {
        let tmp = setup();
        let dir = tmp.path();
        reference(dir);
        library(dir);
        let run = |input: &str, output: &str| {
            mintx(
                dir,
                &[
                    "long-quant",
                    "--transcripts",
                    "ref.fa",
                    "--long",
                    input,
                    "--long-platform",
                    "pacbio",
                    "-o",
                    output,
                ],
            )
            .output()
            .unwrap()
        };
        ok(run("1.fq", "expected.tsv"));
        // The fixture rejects any request for the QUALITY block in long mode.
        fs::write(dir.join("long.sra"), "long").unwrap();
        ok(run("long.sra", "actual.tsv"));
        same(dir, "expected.tsv", "actual.tsv");
        fs::write(dir.join("long.sra"), "flat").unwrap();
        let paired = run("long.sra", "actual.tsv");
        assert!(!paired.status.success());
        assert!(String::from_utf8_lossy(&paired.stderr).contains("found paired reads"));
        same(dir, "expected.tsv", "actual.tsv");
    }

    #[test]
    fn unavailable_vdb_does_not_affect_fastx_or_invoke_an_external_converter() {
        let tmp = setup();
        let dir = tmp.path();
        reference(dir);
        tool(dir, "fasterq-dump", "echo unexpected > invoked");
        fs::write(dir.join("local.sra"), "fixture").unwrap();
        let result = mintx(dir, &["assemble", "-i", "local.sra", "-o", "tx.fa"])
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains("MINTX_VDB_LIBRARY"));
        tool(dir, "curl", "echo unexpected > invoked");
        let run = mintx(
            dir,
            &[
                "assemble",
                "-i",
                "SRR123456",
                "--sra-cache",
                "cache",
                "-o",
                "tx.fa",
            ],
        )
        .output()
        .unwrap();
        assert!(
            !run.status.success()
                && String::from_utf8_lossy(&run.stderr).contains("MINTX_VDB_LIBRARY")
        );
        assert!(!dir.join("invoked").exists() && !dir.join("tx.fa").exists());
    }

    // The simulated server serves 'abcdef', disconnecting midway once.
    const CURL: &str = r#"
        case "$*" in
          *locate.ncbi.nlm.nih.gov*)
            echo lookup >> log
            echo '{"result":[{"bundle":"SRR123456","status":200,"files":[{"accession":"SRR123456","type":"sra","size":6,"md5":"e80b5017098950fc58aad83c8c14978e","locations":[{"link":"https://sra.ncbi.nlm.nih.gov/data"}]}]}]}'
            ;;
          *"--continue-at 0 "*)
            echo full >> log
            if [ -e interrupt ]; then
              /bin/rm interrupt
              printf abc
              exit 18
            fi
            printf abcdef
            ;;
          *"--continue-at 3 "*)
            echo resume >> log
            printf def
            ;;
          *) exit 1 ;;
        esac
    "#;

    #[test]
    fn resumes_revalidates_offline_and_repairs_corruption() {
        let tmp = setup();
        let dir = tmp.path();
        tool(dir, "curl", CURL);
        library(dir);
        fs::write(dir.join("interrupt"), "").unwrap();
        let args = [
            "assemble",
            "-i",
            "SRR123456",
            "--sra-cache",
            "cache",
            "-o",
            "tx.fa",
        ];
        let run = || mintx(dir, &args).output().unwrap();
        ok(run());
        let cache = dir.join("cache/SRR123456");
        let completed = cache.join("SRR123456.sra");
        assert_eq!(fs::read(&completed).unwrap(), b"abcdef");
        assert_eq!(
            fs::read_to_string(dir.join("log")).unwrap(),
            "lookup\nfull\nresume\n"
        );
        fs::remove_file(dir.join("curl")).unwrap();
        ok(run());
        let lock = fs::File::open(cache.join(".lock")).unwrap();
        lock.try_lock().unwrap();
        assert!(!run().status.success());
        drop(lock);
        fs::write(&completed, b"badbad").unwrap();
        assert!(!run().status.success());
        tool(dir, "curl", CURL);
        ok(run());
        assert_eq!(fs::read(&completed).unwrap(), b"abcdef");
        let lite = mintx(dir, &args).arg("--sra-lite").output().unwrap();
        assert!(
            !lite.status.success() && String::from_utf8_lossy(&lite.stderr).contains("SRA Lite")
        );
        assert!(!cache.join("SRR123456.sralite").exists());
    }

    #[test]
    fn restart_uses_old_partial_and_rejects_links_or_incompatible_options() {
        let tmp = setup();
        let dir = tmp.path();
        tool(dir, "curl", CURL);
        library(dir);
        let cache = dir.join("cache/SRR123456");
        let args = [
            "assemble",
            "-i",
            "SRR123456",
            "--sra-cache",
            "cache",
            "-o",
            "tx.fa",
        ];
        for extra in [
            &["--sra-lite", "--trim-quality"][..],
            &["--interleaved"],
            &["-2", "2.fq"],
        ] {
            assert!(!mintx(dir, &args)
                .args(extra)
                .output()
                .unwrap()
                .status
                .success());
        }
        assert!(!dir.join("log").exists());
        fs::create_dir_all(&cache).unwrap();
        fs::set_permissions(&cache, fs::Permissions::from_mode(0o700)).unwrap();
        let partial = cache.join(".SRR123456.sra.6-e80b5017098950fc58aad83c8c14978e.part");
        symlink(dir.join("1.fq"), &partial).unwrap();
        assert!(!mintx(dir, &args).output().unwrap().status.success());
        assert!(!dir.join("tx.fa").exists());
        fs::remove_file(&partial).unwrap();
        fs::write(&partial, "abc").unwrap();
        ok(mintx(dir, &args).output().unwrap());
        assert_eq!(
            fs::read_to_string(dir.join("log")).unwrap(),
            "lookup\nlookup\nresume\n"
        );
        assert!(!partial.exists());
        assert_eq!(fs::read(cache.join("SRR123456.sra")).unwrap(), b"abcdef");
    }
}
