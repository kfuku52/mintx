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
        .env("MINTX_CURL", dir.join("curl"))
        .env("XDG_CACHE_HOME", dir)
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

fn check_read_error(dir: &Path, input: &[&str], position: &str, reason: &str) {
    fs::write(dir.join("out.fa"), b"keep").unwrap();
    let out = mintx(dir, &["assemble"])
        .args(input)
        .args(["-o", "out.fa"])
        .output()
        .unwrap();
    assert!(!out.status.success(), "{out:?}");
    assert_eq!(fs::read(dir.join("out.fa")).unwrap(), b"keep");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains(position) && err.contains(reason),
        "{input:?}: {err}"
    );
}

#[test]
fn malformed_fastx_reports_single_and_long_read_numbers() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(dir.join("reads"), b">a\nAC\n>b\nGT\n@bad\nAC\n+\nI\n").unwrap();
    for flag in ["-i", "--long"] {
        check_read_error(
            dir,
            &[flag, "reads"],
            "read 3",
            "unexpected EOF in FASTQ quality for bad",
        );
    }
}

#[test]
fn malformed_fastx_reports_the_failing_mate_and_pair() {
    let tmp = setup();
    let dir = tmp.path();
    let first = record("1/1", "AC");
    let second = record("1/2", "GT");
    let bad = "@bad\nAC\n+\nIII\n";
    let reason = "FASTQ sequence/quality length mismatch for bad: 2 != 3";
    fs::write(dir.join("left.fq"), format!("{first}{bad}")).unwrap();
    check_read_error(
        dir,
        &["-1", "left.fq", "-2", "2.fq"],
        "first mate of pair 2",
        reason,
    );

    // The first gzip member is intact. Decoding the next header fails on R2.
    gzip(dir, "right.fq.gz", second.as_bytes());
    fs::OpenOptions::new()
        .append(true)
        .open(dir.join("right.fq.gz"))
        .unwrap()
        .write_all(b"not a gzip member")
        .unwrap();
    check_read_error(
        dir,
        &["-1", "1.fq", "-2", "right.fq.gz"],
        "second mate of pair 2",
        "invalid gzip header",
    );

    fs::write(dir.join("pairs.fq"), format!("{first}{second}{first}{bad}")).unwrap();
    check_read_error(
        dir,
        &["-i", "pairs.fq", "--interleaved"],
        "second mate of pair 2",
        reason,
    );
}

#[test]
fn paired_fastx_rejects_missing_mate_ids() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    for (prefix, quality) in [('@', "+\nII\n"), ('>', "")] {
        let read = |id: &str| format!("{prefix}{id}\nAC\n{quality}");
        let first = read("ok 1:N:0:1");
        let second = read("ok 2:N:0:1");
        for (left, right) in [("", ""), (" \t ", " \t "), ("/1", "/2")] {
            let left = read(left);
            let right = read(right);
            fs::write(dir.join("pairs"), format!("{first}{second}{left}{right}")).unwrap();
            check_read_error(
                dir,
                &["-i", "pairs", "--interleaved"],
                "pair 2",
                "missing mate ID",
            );

            fs::write(dir.join("left"), format!("{first}{left}")).unwrap();
            fs::write(dir.join("right"), format!("{second}{right}")).unwrap();
            check_read_error(
                dir,
                &["-1", "left", "-2", "right"],
                "pair 2",
                "missing mate ID",
            );
        }
    }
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
            "--no-default-outputs",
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
    let mut assemble = mintx(
        dir,
        &[
            "assemble",
            "--no-default-outputs",
            "--trim-quality",
            "--correction",
            "on",
        ],
    );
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
        let out = mintx(
            dir,
            &["assemble", "--no-default-outputs", "--correction", "on"],
        )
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
        let out = mintx(dir, &["assemble", "--no-default-outputs", "-i", "-"])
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
        ok(mintx(
            dir,
            &["assemble", "--no-default-outputs", "-1", "1.fq", "-2", "-"],
        )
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
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("first mate of pair 9"), "{err}");
    assert!(
        err.contains("unexpected EOF in FASTQ sequence for bad"),
        "{err}"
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

fn check_preflight_error(args: &[&str], flags: &[&str], message: &str) {
    check_preflight_error_with_output(args, flags, "out", message);
}

fn check_preflight_error_with_output(args: &[&str], flags: &[&str], output: &str, message: &str) {
    let tmp = setup();
    let dir = tmp.path();
    fs::create_dir(dir.join("scratch")).unwrap();
    let catalog = format!(">tx\n{INSERT}\n");
    fs::write(dir.join("tx.fa"), &catalog).unwrap();
    fs::hard_link(dir.join("tx.fa"), dir.join("alias")).unwrap();
    fs::write(dir.join("out"), b"keep").unwrap();
    fs::write(dir.join("groups.tsv"), b"keep groups").unwrap();
    let out = mintx(dir, args)
        .args(flags)
        .args(["--sra-cache", "cache", "-o", output])
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "{args:?} {flags:?}: {out:?}");
    assert!(err.contains(message), "{args:?} {flags:?}: {err}");
    assert!(
        !err.contains("MINTX_CURL") && !err.contains("MINTX_VDB_LIBRARY"),
        "{err}"
    );
    assert!(!dir.join("cache").exists(), "{args:?} {flags:?}");
    assert!(!dir.join("db").exists(), "{args:?} {flags:?}");
    assert_eq!(fs::read(dir.join("tx.fa")).unwrap(), catalog.as_bytes());
    assert_eq!(fs::read(dir.join("alias")).unwrap(), catalog.as_bytes());
    assert_eq!(fs::read(dir.join("out")).unwrap(), b"keep");
    assert_eq!(fs::read(dir.join("groups.tsv")).unwrap(), b"keep groups");
}

#[test]
fn hybrid_checks_long_paths_before_public_short_reads() {
    let short = &["assemble", "-i", "ERR42", "--read-source", "ena"];
    for path in ["missing.fa", "./SRR12", "scratch"] {
        check_preflight_error(short, &["--long", path], &format!("--long {path}"));
    }
    check_preflight_error(
        short,
        &["--long", "missing.fa", "--report", "out"],
        "report path out aliases output out",
    );
}

#[test]
fn hybrid_checks_short_paths_before_public_long_reads() {
    let long = &["assemble", "--long", "SRR12"];
    check_preflight_error(long, &["-i", "missing.fa"], "-i missing.fa");
    check_preflight_error(long, &["-1", "./ERR43", "-2", "2.fq"], "-1 ./ERR43");
    check_preflight_error(long, &["-i", "scratch"], "scratch is a directory");
    for path in ["missing.fq", "ERR43", "scratch"] {
        check_preflight_error(long, &["-1", "1.fq", "-2", path], &format!("-2 {path}"));
    }
}

#[test]
fn hybrid_read_aliases_precede_public_read_resolution() {
    check_preflight_error(
        &["assemble", "-i", "ERR42", "--read-source", "ena"],
        &["--long", "tx.fa", "--report", "alias"],
        "report path alias aliases long tx.fa",
    );
    let long = &["assemble", "--long", "SRR12"];
    check_preflight_error_with_output(long, &["-i", "tx.fa"], "alias", "aliases left tx.fa");
    check_preflight_error(
        long,
        &["-1", "1.fq", "-2", "tx.fa", "--filtered", "alias"],
        "filtered path alias aliases right tx.fa",
    );
}

#[test]
fn lineage_conflicts_precede_public_read_resolution() {
    let args = &[
        "assemble",
        "-i",
        "ERR42",
        "--read-source",
        "ena",
        "--db-dir",
        "db",
    ];
    check_preflight_error(
        args,
        &[
            "--lineage",
            "scratch",
            "--completeness-out",
            "scratch/results",
        ],
        "overlaps lineage scratch",
    );
    check_preflight_error(
        args,
        &["--lineage", "toy_odb12", "--completeness-out", "db/locks/x"],
        "overlaps locks db/locks",
    );
    check_preflight_error(
        &["assemble", "--long", "ERR42", "--db-dir", "db"],
        &[
            "--lineage",
            "toy_odb12",
            "--completeness-out",
            "summary",
            "--report",
            "db/completeness/x",
        ],
        "overlaps index db/completeness",
    );
}

#[test]
fn annotation_conflicts_precede_public_read_resolution() {
    let args = &[
        "assemble",
        "-i",
        "ERR42",
        "--read-source",
        "ena",
        "--annotation-out",
        "hits",
    ];
    check_preflight_error(
        args,
        &["--swissprot-fasta", "tx.fa", "--report", "alias"],
        "report path alias aliases Swiss-Prot FASTA tx.fa",
    );
    check_preflight_error(
        args,
        &[
            "--swissprot-fasta",
            "tx.fa",
            "--report",
            "uniprot_sprot.dmnd",
        ],
        "aliases DIAMOND database",
    );
    check_preflight_error(
        args,
        &[
            "--annotation-mode",
            "native",
            "--db-dir",
            "db",
            "--report",
            "db/swissprot/x",
        ],
        "overlaps Swiss-Prot cache db/swissprot",
    );
}

#[test]
fn invalid_short_assembly_options_precede_read_resolution() {
    let args = &["assemble", "-i", "ERR42", "--read-source", "ena"];
    check_preflight_error(args, &["-t", "0"], "v3 thread count must be positive");
    check_preflight_error(
        args,
        &["-l", "0"],
        "minimum transcript length must be positive",
    );
    let k_error = "v3 k must be 0 (automatic) or odd between 15 and 31";
    for k in ["13", "24", "33"] {
        check_preflight_error(args, &["--k", k], k_error);
    }
    check_preflight_error(args, &["--long", "SRR43", "--k", "24"], k_error);
    check_preflight_error(args, &["--k", "24", "--scratch-dir", "missing"], k_error);
    check_preflight_error(args, &["--k", "24", "--report", "out"], k_error);
}

#[test]
fn invalid_long_assembly_options_precede_read_resolution() {
    let args = &["assemble", "--long", "ERR42"];
    let message = "minimum length and thread count must be positive";
    check_preflight_error(args, &["--threads", "0"], message);
    check_preflight_error(args, &["--min-len", "0"], message);
    check_preflight_error(args, &["--min-len", "0", "--report", "out"], message);
}

#[test]
fn invalid_short_assembly_outputs_precede_read_resolution() {
    let args = &["assemble", "-i", "ERR42", "--read-source", "ena"];
    check_preflight_error(
        args,
        &["--report", "./out"],
        "report path ./out aliases output out",
    );
    check_preflight_error_with_output(args, &[], "scratch", "output path scratch is a directory");
    for flag in [
        "--representatives",
        "--quant-out",
        "--gfa",
        "--component-confidence",
        "--filtered",
    ] {
        check_preflight_error(args, &[flag, "out"], "aliases output out");
    }
    for flag in ["--representative-map", "--representative-quant"] {
        check_preflight_error(
            args,
            &["--representatives", "groups.tsv", flag, "./groups.tsv"],
            "aliases representatives groups.tsv",
        );
    }
    check_preflight_error(
        args,
        &[
            "--quant-out",
            "groups.tsv",
            "--bootstraps",
            "1",
            "--bootstrap-out",
            "./groups.tsv",
        ],
        "bootstrap-out path ./groups.tsv aliases quant-out groups.tsv",
    );
}

#[test]
fn invalid_long_assembly_outputs_precede_read_resolution() {
    let long = &["assemble", "--long", "SRR12"];
    check_preflight_error(
        long,
        &["--report", "out"],
        "report path out aliases output out",
    );
    check_preflight_error(
        long,
        &["--long-evidence", "scratch"],
        "long-evidence path scratch is a directory",
    );
    let hybrid = &[
        "assemble",
        "-i",
        "ERR42",
        "--read-source",
        "ena",
        "--long",
        "SRR12",
    ];
    for flag in ["--long-resolved", "--long-combined"] {
        check_preflight_error(
            hybrid,
            &["--long-evidence", "groups.tsv", flag, "./groups.tsv"],
            "aliases long-evidence groups.tsv",
        );
    }
}

#[test]
fn invalid_annotation_and_completeness_outputs_precede_read_resolution() {
    let args = &[
        "assemble",
        "-i",
        "ERR42",
        "--read-source",
        "ena",
        "--no-auto-download-db",
    ];
    check_preflight_error(
        args,
        &["--annotation-out", "./out"],
        "annotation-out path ./out aliases output out",
    );
    check_preflight_error(
        args,
        &[
            "--lineage",
            "scratch",
            "--completeness-out",
            "groups.tsv",
            "--marker-out",
            "./groups.tsv",
        ],
        "marker-out path ./groups.tsv aliases completeness-out groups.tsv",
    );
}

#[test]
fn lineage_preflight_preserves_output_and_flag_errors() {
    let args = &["assemble", "-i", "ERR42", "--read-source", "ena"];
    check_preflight_error(
        args,
        &["--lineage", "missing.tar.gz", "--completeness-out", "./out"],
        "completeness-out path ./out aliases output out",
    );
    check_preflight_error(
        args,
        &["--lineage=missing", "--completeness-out=old", "--sra-lite"],
        "--sra-lite cannot be combined with --read-source ena",
    );
}

#[test]
fn invalid_quant_threads_precede_read_resolution() {
    let flags = &["--transcripts", "dummy.fa", "-t", "0"];
    let message = "thread count must be positive";
    check_preflight_error(
        &["quant", "-i", "ERR42", "--read-source", "ena"],
        flags,
        message,
    );
    check_preflight_error(&["long-quant", "--long", "ERR42"], flags, message);
}

#[test]
fn invalid_scratch_options_precede_read_resolution() {
    let assemble = &["assemble", "-i", "ERR42", "--read-source", "ena"];
    let quant = &["quant", "-i", "ERR42", "--read-source", "ena"];
    for path in ["missing", "1.fq"] {
        let message = format!("--scratch-dir {path}");
        check_preflight_error(assemble, &["--scratch-dir", path], &message);
        check_preflight_error(
            quant,
            &["--transcripts", "tx.fa", "--scratch-dir", path],
            &message,
        );
    }
    check_preflight_error(
        assemble,
        &["--fragment-storage", "memory", "--scratch-dir", "scratch"],
        "--scratch-dir is incompatible with --fragment-storage memory",
    );
    check_preflight_error(
        assemble,
        &["--long", "SRR43", "--scratch-dir", "missing"],
        "--scratch-dir missing",
    );
}

#[test]
fn invalid_catalog_inputs_precede_read_resolution() {
    let quant = &["quant", "-i", "ERR42", "--read-source", "ena"];
    for path in ["missing", "scratch"] {
        let flags = &["--transcripts", path];
        let message = format!("--transcripts {path}");
        check_preflight_error(quant, flags, &message);
        check_preflight_error(&["long-quant", "--long", "ERR42"], flags, &message);
        check_preflight_error(
            quant,
            &[
                "--transcripts",
                "tx.fa",
                "--representative-map",
                path,
                "--representative-quant",
                "groups.tsv",
            ],
            &format!("--representative-map {path}"),
        );
    }
}

#[test]
fn invalid_quant_primary_outputs_precede_read_resolution() {
    let quant = &["quant", "-i", "ERR42", "--read-source", "ena"];
    let long = &["long-quant", "--long", "SRR42"];
    for args in [quant.as_slice(), long.as_slice()] {
        let flags = &["--transcripts", "tx.fa"];
        check_preflight_error_with_output(args, flags, "tx.fa", "aliases transcripts tx.fa");
        check_preflight_error_with_output(
            args,
            flags,
            "scratch",
            "output path scratch is a directory",
        );
    }
}

#[test]
fn invalid_quant_optional_outputs_precede_read_resolution() {
    let quant = &[
        "quant",
        "-i",
        "ERR42",
        "--read-source",
        "ena",
        "--transcripts",
        "tx.fa",
    ];
    check_preflight_error(
        quant,
        &["--bootstraps", "1", "--bootstrap-out", "out"],
        "bootstrap-out path out aliases output out",
    );
    check_preflight_error(
        quant,
        &[
            "--representative-map",
            "groups.tsv",
            "--representative-quant",
            "./groups.tsv",
        ],
        "aliases representative-map groups.tsv",
    );
}

#[test]
fn invalid_long_quant_optional_outputs_precede_read_resolution() {
    let long = &["long-quant", "--long", "SRR42", "--transcripts", "tx.fa"];
    check_preflight_error(long, &["--supported", "./out"], "aliases output out");
    check_preflight_error(
        long,
        &["--retained", "tx.fa"],
        "retained path tx.fa aliases transcripts tx.fa",
    );
    check_preflight_error(
        long,
        &["--coding-rescue", "scratch"],
        "coding-rescue path scratch is a directory",
    );
    for flag in ["--representative-map", "--representative-quant"] {
        check_preflight_error(
            long,
            &["--representatives", "groups.tsv", flag, "groups.tsv"],
            "aliases representatives groups.tsv",
        );
    }
}

#[test]
fn explicit_zero_k_matches_automatic_selection() {
    let tmp = setup();
    let dir = tmp.path();
    reference(dir);
    ok(mintx(dir, &["assemble", "-1", "1.fq", "-2", "2.fq"])
        .args(["--k", "0", "-o", "auto.fa"])
        .output()
        .unwrap());
    same(dir, "ref.fa", "auto.fa");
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
        let out = mintx(dir, &["assemble", "--no-default-outputs", "-o", "tx"])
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
                    "--no-default-outputs",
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
            "--no-default-outputs",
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
        lite[3] = "local.sralite";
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
                let out = mintx(dir, &["assemble", "--no-default-outputs", "-i", path])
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
            let out = mintx(dir, &["assemble", "--no-default-outputs", "-i", path])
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
                "--read-source",
                "sra",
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

    // Each endpoint serves a local fixture. Log every request, including unexpected ones.
    const RUN_CURL: &str = r#"
        for url do :; done
        echo "$url" >> requests
        case "$url" in
          https://locate.ncbi.nlm.nih.gov/*)
            run=${url#*acc=}
            /bin/cat "${run%%&*}.locate" ;;
          https://sra.ncbi.nlm.nih.gov/*)
            /bin/cat "${url##*/}.data" ;;
          "https://www.ebi.ac.uk/ena/portal/api/filereport?accession="*"&result=read_run&fields=run_accession,tax_id&format=json")
            run=${url#*accession=}
            /bin/cat "${run%%&*}.report" ;;
          https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/*)
            /bin/cat "${url##*/}.taxon" ;;
          *) exit 1 ;;
        esac
    "#;

    fn serve_run(dir: &Path, run: &str, data: &str, tax_id: &str, code: &str) {
        use serde_json::json;
        let files = [false, true].map(|lite| {
            json!({
                "accession": run, "type": "sra", "noqual": lite,
                "size": data.len(), "md5": format!("{:x}", md5::compute(data)),
                "locations": [{"link": format!("https://sra.ncbi.nlm.nih.gov/{run}")}]
            })
        });
        let locate = json!({"result": [{"bundle": run, "status": 200, "files": files}]});
        let report = json!([{"run_accession": run, "tax_id": tax_id}]);
        let taxon = json!({"taxId": tax_id, "geneticCode": code,
                           "mitochondrialGeneticCode": "2", "plastIdGeneticCode": "11"});
        fs::write(dir.join(format!("{run}.locate")), locate.to_string()).unwrap();
        fs::write(dir.join(format!("{run}.data")), data).unwrap();
        fs::write(dir.join(format!("{run}.report")), report.to_string()).unwrap();
        fs::write(dir.join(format!("{tax_id}.taxon")), taxon.to_string()).unwrap();
    }

    fn public_runs() -> tempfile::TempDir {
        let tmp = setup();
        let dir = tmp.path();
        library(dir);
        tool(dir, "curl", RUN_CURL);
        serve_run(dir, "SRR123456", "abcdef", "5911", "6");
        tmp
    }

    fn assemble(dir: &Path, input: &str, flags: &[&str]) -> Output {
        mintx(
            dir,
            &[
                "assemble",
                "--no-default-outputs",
                "-i",
                input,
                "-o",
                "tx.fa",
                "--report",
                "run.tsv",
            ],
        )
        .env("XDG_CACHE_HOME", dir)
        .args(flags)
        .output()
        .unwrap()
    }

    fn check_code(dir: &Path, out: Output, code: u8, starts: &str) {
        ok(out);
        let report = fs::read_to_string(dir.join("run.tsv")).unwrap();
        assert!(
            report.contains(&format!("genetic_code\t{code}\n")),
            "{report}"
        );
        assert!(
            report.contains(&format!("orf_starts\t{starts}\n")),
            "{report}"
        );
    }

    #[test]
    fn sra_and_lite_share_nuclear_code_and_reuse_it_offline() {
        let tmp = public_runs();
        let dir = tmp.path();
        let run = |flags: &[&str]| assemble(dir, "srr123456", flags);
        let first = run(&[]);
        assert!(String::from_utf8_lossy(&first.stderr).contains("SRR123456 ENA taxon 5911"));
        check_code(dir, first, 6, "table");
        check_code(dir, run(&["--sra-lite", "--extend-orfs"]), 6, "table");
        let requests = fs::read_to_string(dir.join("requests")).unwrap();
        assert_eq!(requests.matches("locate.ncbi").count(), 2);
        assert_eq!(requests.matches("www.ebi.ac.uk").count(), 3);
        assert_eq!(requests.matches("library_layout,fastq_ftp").count(), 1);
        assert_eq!(requests.matches("ddbj.nig.ac.jp/search").count(), 1);
        tool(dir, "curl", "echo unexpected >> requests; exit 1");
        check_code(dir, run(&["--genetic-code", "1"]), 1, "atg");
        check_code(dir, run(&["--sra-lite", "--orf-starts", "atg"]), 6, "atg");
        check_code(dir, run(&[]), 6, "table");
        assert_eq!(fs::read_to_string(dir.join("requests")).unwrap(), requests);
    }

    #[test]
    fn quant_download_of_lite_populates_metadata_for_assembly() {
        let tmp = public_runs();
        let dir = tmp.path();
        reference(dir);
        ok(mintx(
            dir,
            &[
                "quant",
                "-i",
                "SRR123456",
                "--sra-lite",
                "--sra-cache",
                "cache",
            ],
        )
        .args(["--transcripts", "ref.fa", "-o", "abundance.tsv"])
        .output()
        .unwrap());
        tool(dir, "curl", "echo unexpected > invoked; exit 1");
        check_code(
            dir,
            assemble(dir, "SRR123456", &["--sra-lite", "--sra-cache", "cache"]),
            6,
            "table",
        );
        assert!(!dir.join("invoked").exists());
    }

    #[test]
    fn long_quant_uses_ena_for_rescue_and_representatives_with_explicit_override() {
        let tmp = public_runs();
        let dir = tmp.path();
        serve_run(dir, "ERR42", "long", "5911", "6");
        let orf = format!("ATGTAATAG{}TGA", "GCT".repeat(97));
        fs::write(dir.join("catalog"), format!(">candidate\n{orf}\n")).unwrap();
        let run = |extra: &[&str], aa: usize| {
            ok(mintx(
                dir,
                &[
                    "long-quant",
                    "--long",
                    "ERR42",
                    "--transcripts",
                    "catalog",
                    "-o",
                    "counts",
                    "--representatives",
                    "rep",
                    "--representative-map",
                    "map",
                    "--coding-rescue",
                    "rescued.gz",
                ],
            )
            .env("XDG_CACHE_HOME", dir)
            .args(extra)
            .output()
            .unwrap());
            let map = fs::read_to_string(dir.join("map")).unwrap();
            assert!(
                map.ends_with(&format!("candidate\tcandidate\t303\t{aa}\n")),
                "{map}"
            );
            assert_eq!(gunzip(dir, "rescued.gz").contains(">candidate "), aa == 100);
        };
        run(&[], 100);
        tool(dir, "curl", "echo unexpected > invoked; exit 1");
        run(&["--genetic-code", "1"], 0);
        run(&[], 100);
        assert!(!dir.join("invoked").exists());
    }

    #[test]
    fn completeness_uses_run_code_even_with_no_orf_pass() {
        let tmp = public_runs();
        let dir = tmp.path();
        serve_run(dir, "ERR42", "long", "5911", "6");
        serve_run(dir, "DRR42", "abcdef", "3702", "1");
        let src = dir.join("source");
        fs::create_dir_all(src.join("hmms")).unwrap();
        fs::write(
            src.join("dataset.cfg"),
            "name=toy_odb12\ncreation_date=2026-01-01\nnumber_of_BUSCOs=1\n",
        )
        .unwrap();
        fs::write(src.join("scores_cutoff"), "m 50\n").unwrap();
        let protein = "MKVQTLYDLRMPVGWEYHQSTFAGNIEQRHCPFQDYASTIGMELQV";
        fs::write(src.join("ancestral"), format!(">m\n{protein}\n")).unwrap();
        let mut hmm = format!(
            "HMMER3/f\nNAME m\nLENG {}\nALPH amino\nHMM A C D E F G H I K L M N P Q R S T V W Y\n",
            protein.len()
        );
        let mut insert = String::new();
        for (i, aa) in protein.bytes().enumerate() {
            hmm.push_str(&(i + 1).to_string());
            for &c in b"ACDEFGHIKLMNPQRSTVWY" {
                hmm.push_str(if c == aa { " 0.01" } else { " 7.56" });
            }
            hmm.push('\n');
            let codon = (0..64)
                .map(|n| [n / 16, n / 4 % 4, n % 4].map(|j| b"TCAG"[j]))
                .find(|c| mintx_v3::genetic_code::GeneticCode::Ciliate.translate(c) == Some(aa))
                .unwrap();
            insert.push_str(std::str::from_utf8(&codon).unwrap());
        }
        fs::write(src.join("hmms/m.hmm"), format!("{hmm}//\n")).unwrap();
        let seq = format!("{}{}", &INSERT[..80], insert);
        fs::write(dir.join("short"), format!(">x\n{seq}\n>y\n{seq}\n")).unwrap();
        let hybrid = |input, extra: &[&str]| {
            let mut flags = vec![
                "--long",
                "ERR42",
                "--lineage",
                "source",
                "--no-auto-download-db",
                "--completeness-out",
                "summary",
                "--marker-out",
                "markers",
            ];
            flags.extend(extra);
            assemble(dir, input, &flags)
        };
        let result = || {
            let summary = fs::read_to_string(dir.join("summary")).unwrap();
            let fields: Vec<_> = summary.lines().nth(1).unwrap().split('\t').collect();
            (
                fields[5].parse::<u8>().unwrap(),
                fields[8].parse::<usize>().unwrap(),
            )
        };
        ok(hybrid("short", &[]));
        assert_eq!(result(), (6, 1));
        ok(hybrid("short", &["--genetic-code", "1"]));
        assert_eq!(result(), (1, 0));
        let conflict = hybrid("DRR42", &[]);
        assert!(
            !conflict.status.success()
                && String::from_utf8_lossy(&conflict.stderr).contains("conflicting genetic codes"),
            "{conflict:?}"
        );
        ok(hybrid("DRR42", &["--genetic-code", "11"]));
        assert_eq!(result().0, 11);
        ok(assemble(
            dir,
            "SRR123456",
            &[
                "--no-orf-branches",
                "--lineage",
                "source",
                "--no-auto-download-db",
                "--completeness-out",
                "summary",
            ],
        ));
        assert_eq!(result().0, 6);
    }

    #[test]
    fn hybrid_rechecks_long_marker_alias_after_short_transfer() {
        for fail in [false, true] {
            let tmp = public_runs();
            let dir = tmp.path();
            serve_run(dir, "ERR42", "long", "5911", "6");
            serve_run(dir, "DRR016127", "abcdef", "5911", "6");
            serve_fastq(dir, false);
            let marker = "mintx/sra/ERR42/ERR42.sra.verified";
            // Both probes fail, so ENA goes first and SRA remains available.
            let script = format!(
                r#"
                case "$*" in
                  *"Range: bytes=0-"*) exit 22 ;;
                  *"--continue-at 0 "*.fastq.gz)
                    /bin/ln {marker} run.tsv
                    if {fail}; then exit 22; fi ;;
                esac
                case "$*" in
                  *library_layout*|*.fastq.gz) {ENA_CURL} ;;
                  *) {RUN_CURL} ;;
                esac"#
            );
            tool(dir, "curl", &script);
            let out = assemble(dir, "DRR016127", &["--long", "ERR42"]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(!out.status.success() && err.contains("run cache"), "{err}");
            assert!(
                !err.contains("switching") && !dir.join("tx.fa").exists(),
                "{err}"
            );
            same(dir, marker, "run.tsv");
            assert_eq!(
                fs::read_to_string(dir.join(marker)).unwrap(),
                format!("4 {:x}\n", md5::compute("long"))
            );
        }
    }

    #[test]
    fn hybrid_uses_long_run_code_for_representatives_and_requires_a_choice_on_conflict() {
        let tmp = public_runs();
        let dir = tmp.path();
        serve_run(dir, "ERR42", "long", "5911", "6");
        serve_run(dir, "DRR186133", "abcdef", "3702", "1");
        // A complete 100-aa ORF only under code 6. Avoid repeated k-mers in the insert.
        let bases = format!("{INSERT}{}", INSERT.chars().rev().collect::<String>());
        let orf = format!("ATGTAATAG{}TGA", bases[..291].replace("TGA", "TGC"));
        fs::write(dir.join("short.fa"), format!(">a\n{orf}\n>b\n{orf}\n")).unwrap();
        let hybrid = |short: &str, extra: &[&str]| {
            let mut flags = vec![
                "--long",
                "ERR42",
                "--representatives",
                "reps.fa",
                "--representative-map",
                "map.tsv",
            ];
            flags.extend_from_slice(extra);
            assemble(dir, short, &flags)
        };
        let map = || fs::read_to_string(dir.join("map.tsv")).unwrap();
        check_code(dir, hybrid("short.fa", &[]), 6, "table");
        assert!(map().ends_with("\t100\n"), "{}", map());
        check_code(dir, hybrid("short.fa", &["--genetic-code", "1"]), 1, "atg");
        assert!(map().ends_with("\t0\n"), "{}", map());
        check_code(dir, hybrid("SRR123456", &[]), 6, "table");

        // An override on the first download must not replace the ENA code in the cache.
        check_code(
            dir,
            hybrid("DRR186133", &["--genetic-code", "11"]),
            11,
            "table",
        );
        tool(dir, "curl", "echo unexpected > invoked; exit 1");
        check_code(dir, assemble(dir, "DRR186133", &[]), 1, "atg");
        let conflict = hybrid("DRR186133", &[]);
        let error = String::from_utf8_lossy(&conflict.stderr);
        assert!(
            !conflict.status.success()
                && error.contains("conflicting genetic codes")
                && error.contains("--genetic-code"),
            "{error}"
        );
        ok(assemble(dir, "DRR186133", &["--long", "ERR42"]));
        assert!(!dir.join("invoked").exists());
    }

    fn check_fallback(dir: &Path, out: Output) {
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            stderr.contains("warning: no ENA genetic code for SRR123456"),
            "{stderr}"
        );
        check_code(dir, out, 1, "atg");
    }

    #[test]
    fn invalid_ena_responses_never_install_a_default_or_partial_entry() {
        let tmp = public_runs();
        let dir = tmp.path();
        let report = dir.join("SRR123456.report");
        let taxon = dir.join("5911.taxon");
        let valid = fs::read(&report).unwrap();
        let check = |cache: &str| {
            check_fallback(dir, assemble(dir, "SRR123456", &["--sra-cache", cache]));
            assert!(!dir.join(cache).join("SRR123456/ena-taxonomy.json").exists());
        };
        fs::remove_file(&report).unwrap();
        check("missing");
        for (cache, response) in [
            ("empty", "[]"),
            (
                "wrong-run",
                r#"[{"run_accession":"SRR12345","tax_id":"5911"}]"#,
            ),
            (
                "ambiguous",
                r#"[{"run_accession":"SRR123456","tax_id":"5911"},{"run_accession":"SRR123456","tax_id":"3702"}]"#,
            ),
            (
                "invalid-id",
                r#"[{"run_accession":"SRR123456","tax_id":"5911/other"}]"#,
            ),
            ("zero", r#"[{"run_accession":"SRR123456","tax_id":0}]"#),
        ] {
            fs::write(&report, response).unwrap();
            check(cache);
        }
        assert!(!fs::read_to_string(dir.join("requests"))
            .unwrap()
            .contains("/taxonomy/"));
        fs::write(report, valid).unwrap();
        for (cache, response) in [
            ("malformed", "{"),
            ("wrong-taxon", r#"{"taxId":"3702","geneticCode":"6"}"#),
            (
                "organelles",
                r#"{"taxId":"5911","mitochondrialGeneticCode":"6","plastIdGeneticCode":"11"}"#,
            ),
            ("unsupported", r#"{"taxId":"5911","geneticCode":"8"}"#),
        ] {
            fs::write(&taxon, response).unwrap();
            check(cache);
        }
        let oversized = format!(
            r#"{{"taxId":"5911","geneticCode":"6"}}{}"#,
            " ".repeat(70000)
        );
        fs::write(&taxon, oversized).unwrap();
        check("oversized");

        // Repair the server. A verified archive still stays offline without metadata.
        fs::write(taxon, r#"{"taxId":5911,"geneticCode":6}"#).unwrap();
        fs::remove_file(dir.join("requests")).unwrap();
        check("missing");
        assert!(!dir.join("requests").exists());
        // Downloading the other format can now fill the shared cache.
        check_code(
            dir,
            assemble(dir, "SRR123456", &["--sra-cache", "missing", "--sra-lite"]),
            6,
            "table",
        );
        check_code(
            dir,
            assemble(dir, "SRR123456", &["--sra-cache", "missing"]),
            6,
            "table",
        );
    }

    #[test]
    fn invalid_or_linked_metadata_is_not_trusted_on_archive_reuse() {
        let tmp = public_runs();
        let dir = tmp.path();
        let run = || assemble(dir, "SRR123456", &[]);
        check_code(dir, run(), 6, "table");
        let path = dir.join("mintx/sra/SRR123456/ena-taxonomy.json");
        let target = dir.join("other.json");
        fs::rename(&path, &target).unwrap();
        tool(dir, "curl", "echo unexpected > invoked; exit 1");
        for bad in [
            "{",
            r#"{"run_accession":"ERR42","tax_id":5911,"geneticCode":6}"#,
            r#"{"run_accession":"SRR123456","tax_id":5911,"geneticCode":8}"#,
            r#"{"run_accession":"SRR123456","tax_id":0,"geneticCode":6}"#,
        ] {
            fs::write(&path, bad).unwrap();
            check_fallback(dir, run());
        }
        fs::remove_file(&path).unwrap();
        symlink(&target, &path).unwrap();
        check_fallback(dir, run());
        assert!(!dir.join("invoked").exists());
        assert!(path.is_symlink());
    }

    #[test]
    fn hybrid_checks_local_run_links_before_public_long_reads() {
        let tmp = setup();
        let dir = tmp.path();
        symlink("prefetch", dir.join("ERR43")).unwrap();
        fs::write(dir.join("tx.fa"), b"keep").unwrap();
        let check = |expected: &str| {
            let out = assemble(dir, "ERR43", &["--long", "SRR12", "--sra-lite"]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(!out.status.success() && err.contains(expected), "{err}");
            assert!(!err.contains("MINTX_VDB_LIBRARY"), "{err}");
            assert!(!dir.join("mintx/sra").exists());
            assert_eq!(fs::read(dir.join("tx.fa")).unwrap(), b"keep");
        };
        check("failed to inspect local input ERR43");
        fs::create_dir(dir.join("prefetch")).unwrap();
        check("missing ERR43/ERR43.sralite");
    }

    #[test]
    fn hybrid_resolves_ena_with_a_local_long_read_link_and_cache_override() {
        let tmp = setup();
        let dir = tmp.path();
        serve_fastq(dir, true);
        fs::create_dir(dir.join("DRR016127")).unwrap();
        symlink("1.fq", dir.join("SRR12")).unwrap();
        ok(assemble(
            dir,
            "DRR016127",
            &[
                "--long",
                "SRR12",
                "--read-source",
                "ena",
                "--sra-cache",
                "cache",
            ],
        ));
        assert!(dir.join("cache/ena/DRR016127").is_dir());
        assert!(!dir.join("cache/SRR12").exists());
    }

    #[test]
    fn accession_symlink_errors_stay_local() {
        for target in ["missing", "ERR42"] {
            let tmp = tempfile::tempdir().unwrap();
            let dir = tmp.path();
            symlink(target, dir.join("ERR42")).unwrap();
            check_local_failure(dir, &[], "failed to inspect local input ERR42");
        }
    }

    fn check_no_download(dir: &Path, args: &[&str], expected: &str) {
        let out = mintx(dir, &["assemble", "--sra-cache", "cache", "-o", "out.fa"])
            .args(args)
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!dir.join("invoked").exists(), "{args:?}: {err}");
        assert!(!dir.join("cache").exists(), "{args:?}: {err}");
        assert!(!dir.join("out.fa").exists());
        assert!(
            !out.status.success() && err.contains(expected),
            "{args:?}: {err}"
        );
    }

    #[test]
    fn incompatible_assembly_flags_precede_public_read_resolution() {
        let tmp = setup();
        let dir = tmp.path();
        library(dir);
        tool(dir, "curl", "echo attempted > invoked; exit 1");
        for flag in [
            "--orf-branches",
            "--extend-orfs",
            "--prune-shallow-fragments",
        ] {
            check_no_download(
                dir,
                &[
                    "-i",
                    "ERR42",
                    "--read-source",
                    "ena",
                    "--organism",
                    "prokaryote",
                    flag,
                ],
                &format!("{flag} requires --organism eukaryote"),
            );
        }
        check_no_download(
            dir,
            &[
                "-i",
                "ERR42",
                "--read-source",
                "ena",
                "--prune-shallow-fragments",
                "--keep-short-fragments",
            ],
            "--prune-shallow-fragments is incompatible with --keep-short-fragments",
        );
        for platform in ["pacbio", "ont-cdna", "auto"] {
            check_no_download(
                dir,
                &[
                    "--long",
                    "SRR12",
                    "--long-platform",
                    platform,
                    "--long-polish",
                    "on",
                ],
                "--long-polish requires --long-platform ont-drna",
            );
        }
    }

    #[test]
    fn invalid_local_layout_precedes_public_long_read_resolution() {
        let tmp = setup();
        let dir = tmp.path();
        library(dir);
        tool(dir, "curl", "echo attempted > invoked; exit 1");
        for file in ["local.bam", "local.sra", "local.SRALITE"] {
            fs::write(dir.join(file), b"unread").unwrap();
        }
        for (short, expected) in [
            (&["-i", "local.bam", "--interleaved"][..], "own layout"),
            (&["-1", "local.sra", "-2", "2.fq"], "own layout"),
            (&["-1", "1.fq", "-2", "local.bam"], "use -i alone"),
            (&["-1", "-", "-2", "-"], "only one input can use stdin"),
            (
                &["-i", "local.SRALITE", "--trim-quality"],
                "unavailable in SRA Lite",
            ),
        ] {
            for flags in [&[][..], &["--no-default-outputs"]] {
                let args = [short, &["--long", "SRR12"], flags].concat();
                check_no_download(dir, &args, expected);
            }
        }
    }

    #[test]
    fn local_replay_requirements_precede_public_read_resolution() {
        let tmp = setup();
        let dir = tmp.path();
        library(dir);
        tool(dir, "curl", "echo attempted > invoked; exit 1");
        ok(Command::new("mkfifo")
            .current_dir(dir)
            .args(["short.bam", "short.sra", "long.fq"])
            .output()
            .unwrap());
        for archive in ["short.bam", "short.sra"] {
            check_no_download(
                dir,
                &["-i", archive, "--long", "SRR12"],
                "quantification needs a regular BAM or SRA file",
            );
        }
        for long in ["-", "long.fq"] {
            check_no_download(
                dir,
                &[
                    "-i",
                    "ERR42",
                    "--read-source",
                    "ena",
                    "--long",
                    long,
                    "--long-combined",
                    "combined.fa",
                ],
                "--long-combined needs a regular file",
            );
        }
    }

    #[test]
    fn accession_fifo_stays_local() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path();
        ok(Command::new("mkfifo")
            .arg(dir.join("ERR42"))
            .output()
            .unwrap());
        check_local_failure(dir, &["--report", "out"], "aliases output");
        // This conflict requires read resolution but still stops before opening the FIFO.
        check_local_failure(
            dir,
            &["--annotation-out", "hits.tsv", "--swissprot-fasta", "out"],
            "output path out aliases Swiss-Prot FASTA out",
        );
        // A FIFO and stdin are valid mates. Neither should be opened before VDB.
        let out = assemble(dir, "ERR42", &["-2", "-", "--long", "SRR12"]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains("MINTX_VDB_LIBRARY"),
            "{err}"
        );
    }

    #[test]
    fn special_assembly_outputs_precede_read_resolution() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path();
        ok(Command::new("mkfifo")
            .arg(dir.join("pipe"))
            .output()
            .unwrap());
        check_local_failure(
            dir,
            &["--report", "pipe"],
            "report path pipe is not a regular file",
        );
    }

    #[test]
    fn invalid_lineages_precede_public_read_resolution() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path();
        fs::write(dir.join("old"), b"keep groups").unwrap();
        symlink("missing", dir.join("broken_odb12")).unwrap();
        symlink("loop", dir.join("loop")).unwrap();
        ok(Command::new("mkfifo")
            .arg(dir.join("pipe"))
            .output()
            .unwrap());
        symlink("pipe", dir.join("pipe_odb12")).unwrap();
        for path in [
            "missing.tar.gz",
            "./absent_odb12",
            "broken_odb12",
            "loop",
            "pipe",
            "pipe_odb12",
        ] {
            check_local_failure(dir, &["--lineage", path, "--completeness-out", "old"], path);
            assert_eq!(fs::read(dir.join("old")).unwrap(), b"keep groups");
        }
    }

    #[test]
    fn lineage_preflight_defers_content_and_database_checks() {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path();
        fs::create_dir(dir.join("source")).unwrap();
        fs::write(dir.join("archive"), b"unread").unwrap();
        symlink("source", dir.join("linked_odb12")).unwrap();
        symlink("archive", dir.join("linked.tar.gz")).unwrap();
        for path in [
            "source",
            "archive",
            "linked_odb12",
            "linked.tar.gz",
            "absent_odb12",
            "absent_odb12.2",
        ] {
            let out = mintx(dir, &["assemble", "--long", "ERR42", "-o", "out"])
                .args(["--lineage", path, "--completeness-out", "summary"])
                .args(["--db-dir", "db", "--no-auto-download-db"])
                .output()
                .unwrap();
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                !out.status.success() && err.contains("MINTX_VDB_LIBRARY"),
                "{path}: {err}"
            );
            assert!(!dir.join("db").exists());
        }
    }

    fn check_local_failure(dir: &Path, flags: &[&str], expected: &str) {
        use std::time::{Duration, Instant};

        tool(dir, "curl", "echo unexpected > invoked; exit 1");
        fs::write(dir.join("out"), b"keep").unwrap();
        for input in [
            &["-i", "ERR42", "--read-source", "ena"][..],
            &["--long", "ERR42"],
        ] {
            let mut child = mintx(dir, &["assemble"])
                .args(input)
                .args(["--sra-cache", "cache", "-o", "out"])
                .args(flags)
                .stdin(Stdio::null())
                .stdout(Stdio::piped())
                .stderr(Stdio::piped())
                .spawn()
                .unwrap();
            // A preflight regression must not hang the test opening a FIFO.
            let start = Instant::now();
            while child.try_wait().unwrap().is_none() {
                if start.elapsed() > Duration::from_secs(10) {
                    child.kill().unwrap();
                    child.wait().unwrap();
                    panic!("assemble blocked on {input:?} {flags:?}");
                }
                std::thread::sleep(Duration::from_millis(10));
            }
            let out = child.wait_with_output().unwrap();
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(!out.status.success() && err.contains(expected), "{out:?}");
            assert!(!err.contains("MINTX_VDB_LIBRARY"), "{err}");
            assert!(!dir.join("invoked").exists());
            assert!(!dir.join("cache").exists());
            assert_eq!(fs::read(dir.join("out")).unwrap(), b"keep");
        }
    }

    #[test]
    fn accession_files_and_links_stay_local() {
        let tmp = setup();
        let dir = tmp.path();
        reference(dir);
        fs::rename(dir.join("1.fq"), dir.join("ERR42")).unwrap();
        symlink("ERR42", dir.join("SRR43")).unwrap();
        for (input, counts) in [("ERR42", "file.tsv"), ("SRR43", "link.tsv")] {
            ok(assemble(
                dir,
                input,
                &["-2", "2.fq", "--sra-cache", "cache"],
            ));
            same(dir, "ref.fa", "tx.fa");
            ok(mintx(dir, &["long-quant", "--long", input])
                .args([
                    "--transcripts",
                    "ref.fa",
                    "--sra-cache",
                    "cache",
                    "-o",
                    counts,
                ])
                .output()
                .unwrap());
        }
        same(dir, "file.tsv", "link.tsv");
        assert!(!dir.join("cache").exists());
    }

    #[test]
    fn accession_directory_yields_to_explicit_cache() {
        let tmp = setup();
        let dir = tmp.path();
        reference(dir);
        serve_fastq(dir, true);
        fs::create_dir(dir.join("prefetch")).unwrap();
        symlink("prefetch", dir.join("DRR016127")).unwrap();
        let out = assemble(dir, "DRR016127", &["--read-source", "ena"]);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("missing DRR016127/DRR016127.sra"));
        assert!(!dir.join("requests").exists());
        assert!(!dir.join("mintx/sra").exists());
        ok(assemble(
            dir,
            "DRR016127",
            &["--read-source", "ena", "--sra-cache", "cache"],
        ));
        same(dir, "ref.fa", "tx.fa");
        assert!(dir.join("cache/ena/DRR016127").is_dir());
    }

    #[test]
    fn local_inputs_neither_use_run_metadata_nor_contact_ena() {
        let tmp = public_runs();
        let dir = tmp.path();
        check_code(dir, assemble(dir, "SRR123456", &[]), 6, "table");
        tool(dir, "curl", "echo unexpected > invoked; exit 1");
        fs::copy(dir.join("pairs.fq"), dir.join("SRR123456")).unwrap();
        fs::create_dir(dir.join("ERR42")).unwrap();
        fs::write(dir.join("ERR42/ERR42.sralite"), "flat").unwrap();
        for (path, flags) in [
            ("mintx/sra/SRR123456/SRR123456.sra", &[][..]),
            ("SRR123456", &["--interleaved"]),
            ("ERR42", &["--sra-lite"]),
            ("1.fq", &["-2", "2.fq"]),
        ] {
            let out = assemble(dir, path, flags);
            assert!(!String::from_utf8_lossy(&out.stderr).contains("ENA"));
            check_code(dir, out, 1, "atg");
        }
        assert!(!dir.join("invoked").exists());
    }

    const ENA_CURL: &str = r#"
        for url do :; done
        echo "$url" >> requests
        case "$url" in
          "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=DRR016127&result=read_run&fields=run_accession,library_layout,fastq_ftp,fastq_md5,fastq_bytes,tax_id&format=json")
            /bin/cat report.json ;;
          https://ftp.sra.ebi.ac.uk/vol1/fastq/DRR016/DRR016127/*)
            case "$*" in
              *"--continue-at 3 "*)
                if [ -e deny ]; then exit 33; fi
                /bin/cat suffix ;;
              *"--continue-at 0 "*) /bin/cat "${url##*/}" ;;
              *) exit 1 ;;
            esac ;;
          https://www.ebi.ac.uk/ena/taxonomy/rest/tax-id/5911)
            echo '{"taxId":5911,"geneticCode":6}' ;;
          *) exit 1 ;;
        esac
    "#;

    fn serve_fastq(dir: &Path, paired: bool) {
        tool(dir, "curl", ENA_CURL);
        let mut paths = Vec::new();
        let mut hashes = Vec::new();
        let mut sizes = Vec::new();
        // Put mate 2 first to catch positional assignment of names or digests.
        let files: &[(u8, &str)] = if paired {
            &[(2, "_2"), (1, "_1")]
        } else {
            &[(1, "")]
        };
        for (i, suffix) in files {
            let name = format!("DRR016127{suffix}.fastq.gz");
            gzip(dir, &name, &fs::read(dir.join(format!("{i}.fq"))).unwrap());
            let data = fs::read(dir.join(&name)).unwrap();
            paths.push(format!(
                "ftp.sra.ebi.ac.uk/vol1/fastq/DRR016/DRR016127/{name}"
            ));
            hashes.push(format!("{:x}", md5::compute(&data)));
            sizes.push(data.len().to_string());
        }
        let mut report = serde_json::json!([{
            "run_accession": "DRR016127",
            "library_layout": if paired { "PAIRED" } else { "SINGLE" },
            "fastq_ftp": paths.join(";"), "fastq_md5": hashes.join(";"), "fastq_bytes": sizes.join(";")
        }]);
        if paired {
            report[0]["tax_id"] = "5911".into();
        }
        fs::write(dir.join("report.json"), report.to_string()).unwrap();
    }

    #[test]
    fn ena_publication_rejects_late_payload_and_report_links_and_fifos() {
        use std::os::unix::fs::{FileTypeExt, MetadataExt};

        let first = "DRR016127_1.fastq.gz";
        let second = "DRR016127_2.fastq.gz";
        let marker = "filereport.json";
        for (request, name, other) in [
            (first, first, marker),
            (first, marker, first),
            (first, second, first),
            (second, first, second),
        ] {
            for create in ["/usr/bin/mkfifo", "/bin/ln -s missing", "/bin/ln 1.fq"] {
                let tmp = setup();
                let dir = tmp.path();
                serve_fastq(dir, true);
                let cache = "mintx/sra/ena/DRR016127";
                let script = format!(
                    r#"
                    case "$*" in
                      */{request})
                        printf old > {cache}/{other}
                        {create} entry
                        /bin/mv entry {cache}/{name} ;;
                    esac
                    {ENA_CURL}"#
                );
                tool(dir, "curl", &script);
                let run = || assemble(dir, "DRR016127", &["--read-source", "ena"]);
                let out = run();
                let err = String::from_utf8_lossy(&out.stderr);
                assert!(
                    !out.status.success() && err.contains("cache file") && err.contains(name),
                    "{err}"
                );
                let path = dir.join(cache).join(name);
                let meta = path.symlink_metadata().unwrap();
                match create {
                    "/usr/bin/mkfifo" => assert!(meta.file_type().is_fifo()),
                    "/bin/ln -s missing" => {
                        assert_eq!(fs::read_link(&path).unwrap(), Path::new("missing"))
                    }
                    _ => assert_eq!(meta.ino(), dir.join("1.fq").metadata().unwrap().ino()),
                }
                assert_eq!(fs::read(dir.join(cache).join(other)).unwrap(), b"old");

                // The completed partial should install without requesting it again.
                fs::remove_file(path).unwrap();
                ok(run());
                same(dir, request, &format!("{cache}/{request}"));
                let requests = fs::read_to_string(dir.join("requests")).unwrap();
                assert_eq!(requests.matches(request).count(), 1);
            }
        }
    }

    #[test]
    fn ena_publication_rejects_new_plain_files() {
        check_pending_files(None, r#"printf edited > "$path""#, Some("edited"));
    }

    #[test]
    fn ena_publication_rejects_edits_to_stale_files() {
        let edit = r#"
            printf edited > "$path"
            /usr/bin/touch -m -t 200001010000 "$path"
        "#;
        check_pending_files(Some("broken"), edit, Some("edited"));
    }

    #[test]
    fn ena_publication_rejects_replaced_stale_files() {
        let replace = r#"
            printf edited > replacement
            /usr/bin/touch -m -r "$path" replacement
            /bin/mv replacement "$path"
        "#;
        check_pending_files(Some("broken"), replace, Some("edited"));
    }

    #[test]
    fn ena_publication_rejects_deleted_stale_files() {
        check_pending_files(Some("broken"), r#"/bin/rm "$path""#, None);
    }

    const ENA_PAIR: [&str; 2] = ["DRR016127_1.fastq.gz", "DRR016127_2.fastq.gz"];
    const ENA_RUN_DIR: &str = "mintx/sra/ena/DRR016127";

    fn placeholder_pair() -> tempfile::TempDir {
        use std::os::unix::fs::DirBuilderExt;

        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path();
        fs::DirBuilder::new()
            .recursive(true)
            .mode(0o700)
            .create(dir.join(ENA_RUN_DIR))
            .unwrap();
        let [first, second] = ENA_PAIR;
        fs::write(dir.join(first), "first!").unwrap();
        fs::write(dir.join(second), "second").unwrap();
        let root = "ftp.sra.ebi.ac.uk/vol1/fastq/DRR016/DRR016127";
        let report = serde_json::json!([{
            "run_accession": "DRR016127", "library_layout": "PAIRED",
            "fastq_ftp": format!("{root}/{first};{root}/{second}"),
            "fastq_md5": format!("{:x};{:x}", md5::compute("first!"), md5::compute("second")),
            "fastq_bytes": "6;6"
        }]);
        fs::write(dir.join("report.json"), report.to_string()).unwrap();
        tmp
    }

    fn check_pending_files(before: Option<&str>, change: &str, after: Option<&str>) {
        let [first, second] = ENA_PAIR;
        let marker = "filereport.json";
        for (request, target) in [
            (first, first),
            (first, second),
            (first, marker),
            (second, second),
            (second, marker),
        ] {
            let tmp = placeholder_pair();
            let dir = tmp.path();
            let run_dir = dir.join(ENA_RUN_DIR);
            if let Some(old) = before {
                for name in [first, second, marker] {
                    fs::write(run_dir.join(name), old).unwrap();
                }
            }
            let script = format!(
                r#"
                case "$*" in
                  */{request})
                    path={ENA_RUN_DIR}/{target}
                    {change} ;;
                esac
                {ENA_CURL}"#
            );
            tool(dir, "curl", &script);
            let out = assemble(dir, "DRR016127", &["--read-source", "ena"]);
            let err = String::from_utf8_lossy(&out.stderr);
            let expected = format!("cached file changed: {}", run_dir.join(target).display());
            assert!(!out.status.success() && err.contains(&expected), "{err}");
            let requests = fs::read_to_string(dir.join("requests")).unwrap();
            assert!(requests.lines().last().unwrap().ends_with(request));
            for name in [first, second, marker] {
                let contents = if name == target {
                    after
                } else if name == first && request == second {
                    Some("first!")
                } else {
                    before
                };
                let path = run_dir.join(name);
                match contents {
                    Some(bytes) => assert_eq!(fs::read_to_string(path).unwrap(), bytes),
                    None => assert!(!path.try_exists().unwrap()),
                }
            }
        }
    }

    #[test]
    fn ena_publication_repairs_stale_files_then_only_the_marker() {
        let tmp = placeholder_pair();
        let dir = tmp.path();
        tool(dir, "curl", ENA_CURL);
        let cache = dir.join(ENA_RUN_DIR);
        for name in ENA_PAIR {
            fs::write(cache.join(name), "broken").unwrap();
        }
        let marker = cache.join("filereport.json");
        let report = fs::read(dir.join("report.json")).unwrap();
        for attempt in 1..=2 {
            fs::write(&marker, "broken").unwrap();
            // The placeholder bytes are unreadable as gzip. Check installation directly.
            let out = assemble(dir, "DRR016127", &["--read-source", "ena"]);
            assert_eq!(fs::read(&marker).unwrap(), report, "{out:?}");
            let requests = fs::read_to_string(dir.join("requests")).unwrap();
            assert_eq!(requests.matches("filereport?").count(), attempt);
            for name in ENA_PAIR {
                same(dir, name, &format!("{ENA_RUN_DIR}/{name}"));
                assert_eq!(requests.matches(name).count(), 1);
            }
        }
    }

    #[test]
    fn ena_publication_rejects_same_size_replacement() {
        let swap = r#"
            /usr/bin/touch -m -r "$first" replacement
            /bin/mv replacement "$first"
        "#;
        for cached in [false, true] {
            check_first_mate_during_second_request(cached, Some(swap));
        }
    }

    #[test]
    fn ena_publication_rejects_same_size_overwrite() {
        // Force a distinct mtime even on filesystems with coarse timestamps.
        let overwrite = r#"
            /bin/cat replacement > "$first"
            /usr/bin/touch -m -t 200001010000 "$first"
        "#;
        for cached in [false, true] {
            check_first_mate_during_second_request(cached, Some(overwrite));
        }
    }

    #[test]
    fn ena_publication_allows_reading_first_mate() {
        for cached in [false, true] {
            check_first_mate_during_second_request(cached, None);
        }
    }

    fn check_first_mate_during_second_request(cached: bool, change: Option<&str>) {
        use std::os::unix::fs::DirBuilderExt;

        let tmp = setup();
        let dir = tmp.path();
        serve_fastq(dir, true);
        let first = "DRR016127_1.fastq.gz";
        let second = "DRR016127_2.fastq.gz";
        let cache = "mintx/sra/ena/DRR016127";
        let run_dir = dir.join(cache);
        if cached {
            fs::DirBuilder::new()
                .recursive(true)
                .mode(0o700)
                .create(&run_dir)
                .unwrap();
            fs::copy(dir.join(first), run_dir.join(first)).unwrap();
        }
        let mut replacement = fs::read(dir.join(first)).unwrap();
        replacement[0] ^= 1;
        fs::write(dir.join("replacement"), &replacement).unwrap();
        let script = format!(
            r#"
            case "$*" in
              */{second})
                first={cache}/{first}
                /bin/cat "$first" > observed
                {} ;;
            esac
            {ENA_CURL}"#,
            change.unwrap_or_default()
        );
        tool(dir, "curl", &script);
        let run = || assemble(dir, "DRR016127", &["--read-source", "ena"]);
        let out = run();
        same(dir, first, "observed");
        let requests = || fs::read_to_string(dir.join("requests")).unwrap();
        assert_eq!(requests().matches(first).count(), usize::from(!cached));
        if change.is_some() {
            let err = String::from_utf8_lossy(&out.stderr);
            let expected = format!("cached file changed: {}", run_dir.join(first).display());
            assert!(!out.status.success() && err.contains(&expected), "{err}");
            assert_eq!(fs::read(run_dir.join(first)).unwrap(), replacement);
            assert!(!run_dir.join(second).exists());
            assert!(!run_dir.join("filereport.json").exists());

            // Repair the first mate and reuse the completed second partial.
            tool(dir, "curl", ENA_CURL);
            ok(run());
        } else {
            ok(out);
        }
        assert_eq!(requests().matches(second).count(), 1);
        same(dir, first, &format!("{cache}/{first}"));
        same(dir, second, &format!("{cache}/{second}"));
        same(dir, "report.json", &format!("{cache}/filereport.json"));
    }

    #[test]
    fn sra_publication_rechecks_lock_archive_and_marker() {
        let tmp = public_runs();
        let dir = tmp.path();
        let archive = "SRR123456.sra";
        let marker = "SRR123456.sra.verified";
        for (root, change, expected) in [
            (
                "moved",
                "/bin/mv .lock held; : > .lock",
                "cache lock replaced",
            ),
            ("removed", "/bin/rm .lock", "failed to recheck cache lock"),
            ("linked", "/bin/ln .lock held", "linked cache lock"),
            ("chmod", "/bin/chmod 000 .lock", "cached file changed"),
            ("archive", "/bin/ln -s missing SRR123456.sra", archive),
            (
                "marker",
                "/bin/ln -s missing SRR123456.sra.verified",
                marker,
            ),
        ] {
            let script = format!(
                r#"
                case "$*" in
                  *"--continue-at "*) (cd {root}/SRR123456; {change}) ;;
                esac
                {RUN_CURL}"#
            );
            tool(dir, "curl", &script);
            let out = assemble(
                dir,
                "SRR123456",
                &["--sra-cache", root, "--read-source", "sra"],
            );
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(!out.status.success() && err.contains(expected), "{err}");
            let cache = dir.join(root).join("SRR123456");
            for (kind, name) in [("archive", archive), ("marker", marker)] {
                let path = cache.join(name);
                assert_eq!(path.is_symlink(), root == kind);
                assert!(!path.exists());
            }
        }
    }

    #[test]
    fn cache_directories_are_rechecked_before_publication_and_fallback() {
        for (request, path, change) in [
            ("ddbj.nig.ac.jp", "ddbj/DRR016127", "link"),
            ("ddbj.nig.ac.jp", "ddbj", "public"),
            ("--continue-at", "ena", "link"),
            ("--continue-at", "ena/DRR016127", "public"),
            ("--continue-at", "ena/DRR016127", "replace"),
        ] {
            let tmp = setup();
            let dir = tmp.path();
            serve_fastq(dir, false);
            let script = format!(
                r#"
                case "$*" in
                  *"{request}"*)
                    p="$PWD/mintx/sra/{path}"
                    case {change} in
                      link) /bin/mv "$p" moved; /bin/ln -s "$PWD/moved" "$p" ;;
                      public) /bin/chmod 755 "$p" ;;
                      replace)
                        /bin/mv "$p" moved
                        /bin/mkdir -m 700 "$p"
                        /bin/mv moved/.*part moved/.lock "$p/" ;;
                    esac ;;
                esac
                {ENA_CURL}"#
            );
            tool(dir, "curl", &script);
            let out = assemble(dir, "DRR016127", &[]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                !out.status.success() && err.contains("directory") && err.contains(path),
                "{path} {change}: {err}"
            );
            assert!(!err.contains("switching"), "{err}");
            assert_eq!(
                err.contains("choosing ENA"),
                request == "--continue-at",
                "{err}"
            );
            let cache = dir.join(ENA_RUN_DIR);
            assert!(!cache.join("DRR016127.fastq.gz").exists());
            assert!(!cache.join("filereport.json").exists());
            assert!(!dir.join("tx.fa").exists());
        }
    }

    #[test]
    fn ena_publication_rechecks_lock_and_report_on_marker_only_repair() {
        let tmp = setup();
        let dir = tmp.path();
        serve_fastq(dir, false);
        let run = || assemble(dir, "DRR016127", &["--read-source", "ena"]);
        ok(run());
        let cache = dir.join("mintx/sra/ena/DRR016127");
        let marker = cache.join("filereport.json");
        fs::write(&marker, "old").unwrap();
        let reject = |change: &str, expected: &str| {
            let script = format!("(cd mintx/sra/ena/DRR016127; {change})\n{ENA_CURL}");
            tool(dir, "curl", &script);
            let out = run();
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(!out.status.success() && err.contains(expected), "{err}");
            assert_eq!(fs::read(&marker).unwrap(), b"old");
        };
        reject(
            "/bin/mv .lock held; printf keep > .lock",
            "cache lock replaced",
        );
        assert_eq!(fs::read(cache.join(".lock")).unwrap(), b"keep");
        reject(
            "/bin/mv filereport.json saved; /bin/ln -s saved filereport.json",
            "not a regular cache file",
        );
        assert!(marker.is_symlink());
    }

    #[test]
    fn valid_local_inputs_reach_mocked_read_resolution() {
        let tmp = setup();
        let dir = tmp.path();
        serve_fastq(dir, true);
        fs::write(dir.join("catalog"), format!(">tx\n{INSERT}\n")).unwrap();
        symlink("catalog", dir.join("tx.fa")).unwrap();
        symlink(".", dir.join("scratch")).unwrap();
        let header = mintx_v3::representatives::MAP_HEADER;
        let map = format!("{header}\ntx\ttx\t{}\t0\n", INSERT.len());
        fs::write(dir.join("map"), map).unwrap();
        let out = mintx(dir, &["quant", "-i", "DRR016127", "--read-source", "ena"])
            .args(["--scratch-dir", "scratch", "--transcripts", "tx.fa"])
            .args(["--representative-map", "map"])
            .args(["--representative-quant", "groups", "-o", "out"])
            .output()
            .unwrap();
        check_fragments(out, 8);
        assert!(dir.join("requests").exists());
    }

    #[test]
    fn auto_without_vdb_assembles_both_ena_mates_and_quantifies_offline() {
        let tmp = setup();
        let dir = tmp.path();
        reference(dir);
        serve_fastq(dir, true);
        let first = assemble(
            dir,
            "drr016127",
            &["--trim-quality", "--quant-out", "counts"],
        );
        check_code(dir, first, 6, "table");
        same(dir, "tx.fa", "ref.fa");
        same(dir, "counts", "ref.tsv");
        let requests = fs::read_to_string(dir.join("requests")).unwrap();
        assert_eq!(requests.lines().count(), 5);
        assert_eq!(requests.matches("ddbj.nig.ac.jp/search").count(), 1);
        assert!(requests.lines().nth(2).unwrap().ends_with("_1.fastq.gz"));
        let cache = dir.join("mintx/sra/ena/DRR016127");
        for name in ["DRR016127_1.fastq.gz", "DRR016127_2.fastq.gz"] {
            assert_eq!(
                fs::read(cache.join(name)).unwrap(),
                fs::read(dir.join(name)).unwrap()
            );
        }
        tool(dir, "curl", "echo unexpected >> requests; exit 1");
        let quant = |args: &[&str]| {
            mintx(
                dir,
                &["quant", "-i", "DRR016127", "--transcripts", "ref.fa"],
            )
            .args(["--trim-quality", "-o", "q"])
            .args(args)
            .output()
            .unwrap()
        };
        check_fragments(quant(&[]), 8);
        same(dir, "q", "ref.tsv");
        check_fragments(quant(&["--max-reads", "7"]), 3);
        check_code(dir, assemble(dir, "DRR016127", &[]), 6, "table");
        let lock = fs::File::open(cache.join(".lock")).unwrap();
        lock.try_lock().unwrap();
        assert!(!quant(&[]).status.success());
        drop(lock);
        assert_eq!(fs::read_to_string(dir.join("requests")).unwrap(), requests);

        // Even intact FASTQs cannot be reused from a mismatched report.
        let marker = cache.join("filereport.json");
        let saved = fs::read_to_string(&marker).unwrap();
        fs::write(&marker, saved.replace("DRR016127", "DRR016128")).unwrap();
        assert!(!quant(&[]).status.success());
        fs::write(marker, saved).unwrap();

        // A same-size mutation must invalidate the hit. Repair just that mate.
        let mate = cache.join("DRR016127_2.fastq.gz");
        let mut data = fs::read(&mate).unwrap();
        data[0] ^= 1;
        fs::write(&mate, data).unwrap();
        assert!(!quant(&[]).status.success());
        tool(dir, "curl", ENA_CURL);
        check_fragments(quant(&[]), 8);
        same(dir, "q", "ref.tsv");
        let log = fs::read_to_string(dir.join("requests")).unwrap();
        assert_eq!(log.matches("_1.fastq.gz").count(), 1);
        assert_eq!(log.matches("_2.fastq.gz").count(), 2);
    }

    #[test]
    fn interruption_cannot_save_a_checkpoint_through_a_replaced_directory_or_lock() {
        for swap in [
            "/bin/mv \"$cache\" moved; /bin/ln -s \"$PWD/moved\" \"$cache\"",
            "/bin/mv \"$cache/.lock\" old; : > \"$cache/.lock\"",
        ] {
            let tmp = setup();
            let dir = tmp.path();
            serve_fastq(dir, false);
            tool(
                dir,
                "curl",
                &format!(
                    r#"
                case "$*" in
                  *"--continue-at 0 "*)
                    cache={ENA_RUN_DIR}
                    {swap}
                    printf abc
                    exit 18 ;;
                  *"--continue-at "*) exit 22 ;;
                  *) {ENA_CURL} ;;
                esac"#
                ),
            );
            let out = assemble(dir, "DRR016127", &["--read-source", "ena"]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(!out.status.success() && err.contains("cache"), "{err}");
            for file in fs::read_dir(dir.join(ENA_RUN_DIR)).unwrap() {
                let path = file.unwrap().path();
                assert_ne!(
                    path.extension().and_then(|s| s.to_str()),
                    Some("resume"),
                    "{path:?}"
                );
            }
        }
    }

    #[test]
    fn taxonomy_publication_respects_the_original_directory_lock_and_destination() {
        for change in [
            "printf keep > \"$cache/ena-taxonomy.json\"",
            "/bin/mv \"$cache\" moved; /bin/ln -s \"$PWD/moved\" \"$cache\"",
            "/bin/mv \"$cache/.lock\" old; : > \"$cache/.lock\"",
        ] {
            let tmp = setup();
            let dir = tmp.path();
            serve_fastq(dir, true);
            tool(
                dir,
                "curl",
                &format!(
                    r#"
                case "$*" in
                  *"/taxonomy/rest/"*)
                    cache={ENA_RUN_DIR}
                    {change} ;;
                esac
                {ENA_CURL}"#
                ),
            );
            let out = assemble(dir, "DRR016127", &["--read-source", "ena"]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                !out.status.success() && err.contains("cache"),
                "{change}: {err}"
            );
            let path = dir.join(ENA_RUN_DIR).join("ena-taxonomy.json");
            if change.starts_with("printf") {
                assert_eq!(fs::read(path).unwrap(), b"keep");
            } else {
                assert!(!path.exists(), "{change}");
            }
        }
    }

    #[test]
    fn local_curl_errors_stop_auto_during_lookup_probe_and_transfer() {
        let tmp = public_runs();
        let dir = tmp.path();
        serve_fastq(dir, false);
        serve_run(dir, "DRR016127", "abcdef", "5911", "6");
        for code in [
            "2", "4", "23", "26", "27", "48", "58", "77", "82", "126", "127", "signal",
        ] {
            let expected = if code == "signal" {
                "signal: 15".to_owned()
            } else {
                format!("exit status: {code}")
            };
            for (phase, fail) in [
                ("lookup", r#"*"library_layout"*) fail ;;"#),
                ("probe", r#"*"Range: bytes=0-"*ftp.sra.ebi.ac.uk*) fail ;;"#),
                (
                    "headers",
                    r#"*"--continue-at "*ftp.sra.ebi.ac.uk*) fail ;;"#,
                ),
                (
                    "body",
                    r#"*"--continue-at "*ftp.sra.ebi.ac.uk*) printf 'HTTP/1.1 200 OK\r\n\r\nabcdef'; fail ;;"#,
                ),
            ] {
                tool(
                    dir,
                    "curl",
                    &format!(
                        r#"
                    fail() {{
                      if [ "{code}" = signal ]; then kill -TERM $$; fi
                      exit {code}
                    }}
                    case "$*" in
                      {fail}
                      *"Range: bytes=0-"*) exit 22 ;;
                      *"--continue-at "*sra.ncbi.nlm.nih.gov*) echo switched > fallback; exit 22 ;;
                      *"locate.ncbi.nlm.nih.gov"*) {RUN_CURL} ;;
                      *) {ENA_CURL} ;;
                    esac"#
                    ),
                );
                let out = assemble(
                    dir,
                    "DRR016127",
                    &["--sra-cache", &format!("{phase}-{code}")],
                );
                let err = String::from_utf8_lossy(&out.stderr);
                assert!(
                    !out.status.success() && err.contains("MINTX_CURL") && err.contains(&expected),
                    "{phase}: {err}"
                );
                assert!(
                    !dir.join("fallback").exists() && !err.contains("switching"),
                    "{phase}: {err}"
                );
            }
        }
    }

    #[test]
    fn probes_cannot_create_ena_or_sra_partials_or_checkpoints() {
        let tmp = public_runs();
        let dir = tmp.path();
        let run = "DRR016127";
        serve_fastq(dir, true);
        serve_run(dir, run, "abcdef", "5911", "6");
        for (cache, name, data) in [
            (
                ENA_RUN_DIR,
                ENA_PAIR[1],
                fs::read(dir.join(ENA_PAIR[1])).unwrap(),
            ),
            ("mintx/sra/DRR016127", "DRR016127.sra", b"abcdef".to_vec()),
        ] {
            for suffix in ["part", "part.resume"] {
                let path = format!(
                    "{cache}/.{name}.{}-{:x}.{suffix}",
                    data.len(),
                    md5::compute(&data)
                );
                let script = format!(
                    r#"
                    case "$*" in
                      *"Range: bytes=0-"*sra.ncbi.nlm.nih.gov/*)
                        printf keep > "{path}"
                        exit 22 ;;
                      *"Range: bytes=0-"*) exit 22 ;;
                      *"--continue-at "*) echo started > transfer; exit 22 ;;
                      *"locate.ncbi.nlm.nih.gov"*) {RUN_CURL} ;;
                      *) {ENA_CURL} ;;
                    esac"#
                );
                tool(dir, "curl", &script);
                let out = assemble(dir, run, &[]);
                let err = String::from_utf8_lossy(&out.stderr);
                assert!(!out.status.success(), "{err}");
                assert!(
                    err.contains("cached file changed") && err.contains(&path),
                    "{err}"
                );
                assert_eq!(fs::read(dir.join(&path)).unwrap(), b"keep");
                assert!(!dir.join("transfer").exists());
                fs::remove_file(dir.join(path)).unwrap();
            }
        }
    }

    #[test]
    fn auto_with_vdb_protects_all_caches_probes_sra_and_keeps_ena_eligible() {
        let tmp = public_runs();
        let dir = tmp.path();
        serve_fastq(dir, true);
        serve_run(dir, "DRR016127", "abcdef", "5911", "6");
        let script = format!(
            r#"
            case "$*" in
              *"Range: bytes=0-5 "*sra.ncbi.nlm.nih.gov/DRR016127)
                echo probe-sra >> requests
                printf 'HTTP/1.1 206 Partial\r\nContent-Range: bytes 0-5/6\r\n\r\nabcdef' ;;
              *"Range: bytes=0-"*ftp.sra.ebi.ac.uk*)
                echo probe-ena >> requests
                exit 22 ;;
              *"locate.ncbi.nlm.nih.gov"*|*"sra.ncbi.nlm.nih.gov"*|*"fields=run_accession,tax_id"*)
                {RUN_CURL} ;;
              *) {ENA_CURL} ;;
            esac"#
        );
        tool(dir, "curl", &script);
        let public = |flags: &[&str]| assemble(dir, "DRR016127", flags);
        for path in [
            "mintx/sra/DRR016127/log",
            "mintx/sra/ddbj/DRR016127/log",
            "mintx/sra/ena/DRR016127/log",
        ] {
            let out = mintx(
                dir,
                &[
                    "assemble",
                    "-i",
                    "DRR016127",
                    "--long",
                    "SRR123456",
                    "-o",
                    path,
                ],
            )
            .output()
            .unwrap();
            assert!(
                !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("run cache"),
                "{out:?}"
            );
            assert!(!dir.join("requests").exists());
        }
        let out = public(&[]);
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("choosing SRA"),
            "{out:?}"
        );
        check_code(dir, out, 6, "table");
        let requests = fs::read_to_string(dir.join("requests")).unwrap();
        assert!(requests.contains("probe-sra") && requests.contains("probe-ena"));
        assert!(!requests.contains(".fastq.gz"));
        fs::write(dir.join("requests"), "").unwrap();
        check_code(dir, public(&["--read-source", "ena"]), 6, "table");
        let requests = fs::read_to_string(dir.join("requests")).unwrap();
        assert!(
            !requests.contains("probe-")
                && !requests.contains("ncbi.")
                && !requests.contains("ddbj.")
        );
        fs::remove_file(dir.join("mintx/sra/DRR016127/DRR016127.sra")).unwrap();
        tool(dir, "curl", "echo unexpected >> requests; exit 1");
        check_code(dir, public(&[]), 6, "table");
        assert_eq!(fs::read_to_string(dir.join("requests")).unwrap(), requests);
    }

    #[test]
    fn explicit_ena_bypasses_vdb_and_resumes_single_end_or_restarts_if_denied() {
        let tmp = setup();
        let dir = tmp.path();
        library(dir);
        let singles: String = (1..=8).map(|i| record(&i.to_string(), INSERT)).collect();
        fs::write(dir.join("1.fq"), singles).unwrap();
        serve_fastq(dir, false);
        ok(assemble(dir, "1.fq", &[]));
        fs::rename(dir.join("tx.fa"), dir.join("single.fa")).unwrap();
        let name = "DRR016127.fastq.gz";
        let data = fs::read(dir.join(name)).unwrap();
        fs::write(dir.join("suffix"), &data[3..]).unwrap();
        for (root, attempts) in [("resume", 1), ("deny", 2)] {
            let cache = dir.join(root).join("ena/DRR016127");
            fs::create_dir_all(&cache).unwrap();
            for path in [cache.as_path(), cache.parent().unwrap()] {
                fs::set_permissions(path, fs::Permissions::from_mode(0o700)).unwrap();
            }
            let partial = cache.join(format!(
                ".{name}.{}-{:x}.part",
                data.len(),
                md5::compute(&data)
            ));
            fs::write(&partial, &data[..3]).unwrap();
            ok(assemble(
                dir,
                "DRR016127",
                &["--sra-cache", root, "--read-source", "ena"],
            ));
            same(dir, "single.fa", "tx.fa");
            assert!(!partial.exists());
            assert_eq!(fs::read(cache.join(name)).unwrap(), data);
            let log = fs::read_to_string(dir.join("requests")).unwrap();
            assert_eq!(log.matches(name).count(), attempts);
            assert_eq!(log.lines().count(), attempts + 1);
            fs::remove_file(dir.join("requests")).unwrap();
        }
    }

    #[test]
    fn ena_keeps_checked_bytes_through_disconnect_short_range_and_throttling() {
        let tmp = setup();
        let dir = tmp.path();
        serve_fastq(dir, false);
        let name = "DRR016127.fastq.gz";
        let bytes = fs::read(dir.join(name)).unwrap();
        for (part, data) in [
            ("begin", &bytes[..9]),
            ("middle", &bytes[9..15]),
            ("end", &bytes[15..]),
        ] {
            fs::write(dir.join(part), data).unwrap();
        }
        tool(
            dir,
            "curl",
            &format!(
                r#"
            for url do :; done
            case "$url" in
              https://www.ebi.ac.uk/*) /bin/cat report.json; exit ;;
              https://ftp.sra.ebi.ac.uk/*) ;;
              *) exit 1 ;;
            esac
            echo "$*" >> requests
            case "$*" in
              *"--continue-at 0 "*)
                printf 'HTTP/2 200\r\nContent-Length: {size}\r\nETag: "v1"\r\n\r\n'
                /bin/cat begin
                exit 18 ;;
              *"Range: bytes=9-{last}"*)
                printf 'HTTP/2 206\r\nContent-Range: bytes 9-{last}/{size}\r\nETag: "v1"\r\n\r\n'
                /bin/cat middle ;;
              *"Range: bytes=15-{last}"*)
                if [ ! -f throttled ]; then
                    echo yes > throttled
                    printf 'HTTP/2 429\r\n\r\nnot file data'
                else
                    printf 'HTTP/2 206\r\nContent-Range: bytes 15-{last}/{size}\r\nETag: "v1"\r\n\r\n'
                    /bin/cat end
                fi ;;
              *) exit 1 ;;
            esac
        "#,
                size = bytes.len(),
                last = bytes.len() - 1
            ),
        );
        ok(assemble(dir, "DRR016127", &["--read-source", "ena"]));
        let requests = fs::read_to_string(dir.join("requests")).unwrap();
        assert_eq!(requests.lines().count(), 4);
        assert_eq!(requests.matches("Accept-Encoding: identity").count(), 4);
        assert_eq!(requests.matches("If-Range: \"v1\"").count(), 3);
        assert_eq!(requests.matches("Range: bytes=15-").count(), 2);
        assert_eq!(
            fs::read(dir.join("mintx/sra/ena/DRR016127").join(name)).unwrap(),
            bytes
        );
    }

    #[test]
    fn ena_rejects_incompatible_options_invalid_reports_and_mismatched_reads() {
        let tmp = setup();
        let dir = tmp.path();
        serve_fastq(dir, true);
        let run = |args: &[&str]| assemble(dir, "DRR016127", args);
        for args in [
            &["--interleaved"][..],
            &["-2", "2.fq"],
            &["--sra-lite"],
            &["--read-source", "ena", "--sra-lite"],
        ] {
            assert!(!run(args).status.success());
        }
        let long = mintx(dir, &["assemble", "--long", "DRR016127", "-o", "tx.fa"])
            .output()
            .unwrap();
        assert!(!long.status.success());
        assert!(String::from_utf8_lossy(&long.stderr).contains("MINTX_VDB_LIBRARY"));
        let relative = mintx(dir, &["assemble", "-i", "DRR016127", "-o", "tx.fa"])
            .env("MINTX_CURL", "curl")
            .output()
            .unwrap();
        assert!(!relative.status.success());
        assert!(
            String::from_utf8_lossy(&relative.stderr).contains("absolute path"),
            "{relative:?}"
        );
        assert!(!dir.join("requests").exists());

        let mut oversized = fs::read(dir.join("report.json")).unwrap();
        oversized.resize(65537, b' ');
        for bytes in [b"[]".to_vec(), oversized] {
            fs::write(dir.join("report.json"), bytes).unwrap();
            assert!(!run(&[]).status.success());
        }
        assert!(!dir.join("mintx/sra/ena/DRR016127/filereport.json").exists());
        assert!(!dir.join("tx.fa").exists());
        let bad = fs::read_to_string(dir.join("2.fq"))
            .unwrap()
            .replace("@1/2", "@wrong/2");
        fs::write(dir.join("2.fq"), bad).unwrap();
        serve_fastq(dir, true);
        let result = run(&[]);
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains("mate ID mismatch"));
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
            "--no-default-outputs",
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
