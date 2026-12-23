//! Input round trips. No network access, SRA Toolkit or samtools required.
use std::{
    fs,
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
