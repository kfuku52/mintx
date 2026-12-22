use std::fs;
use std::path::Path;
use std::process::{Command, Output};

const FASTA: &str = ">a old header\nAAAAA\n>b\nCCCC\n>c\nGG\n";
const DEPTH: &str = "transcript\tlength\tsegments\tfragment_bridges\tmean_depth\n";
const COUNTS: &str =
    "Name\tLength\tEffectiveLength\tTPM\tNumReads\tUniqueFragments\tAmbiguousFragments\n";

fn select(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "select",
            "--transcripts",
            "all.fa",
            "--support",
            "support.tsv",
            "-o",
            "subset.fa",
        ])
        .args(args)
        .output()
        .unwrap()
}

#[test]
fn rank_by_count_not_tpm_stop_at_first_overflow_and_preserve_catalog() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let counts =
        format!("{COUNTS}c\t2\t1\t1000\t1\t1\t0\nb\t4\t3\t500\t3.5\t3\t1\na\t5\t4\t400\t1\t1\t0\n");
    fs::write(d.join("all.fa"), FASTA).unwrap();
    fs::write(d.join("support.tsv"), &counts).unwrap();
    let out = select(d, &["--max-bases", "6", "--ranking", "rank.tsv"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(fs::read_to_string(d.join("all.fa")).unwrap(), FASTA);
    assert_eq!(fs::read_to_string(d.join("support.tsv")).unwrap(), counts);
    assert_eq!(
        fs::read_to_string(d.join("subset.fa")).unwrap(),
        ">b len=4\nCCCC\n"
    );
    assert_eq!(fs::read_to_string(d.join("rank.tsv")).unwrap(),
        "rank\ttranscript\tlength\tNumReads\tselected\n1\tb\t4\t3.500000\ttrue\n2\ta\t5\t1.000000\tfalse\n3\tc\t2\t1.000000\tfalse\n");
}

#[test]
fn depth_order_accepts_exact_and_combined_limits() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("all.fa"), FASTA).unwrap();
    fs::write(
        d.join("support.tsv"),
        format!("{DEPTH}a\t5\t1\t0\t0\nb\t4\t1\t0\t3\nc\t2\t1\t0\t9\n"),
    )
    .unwrap();
    for (args, expected) in [
        (vec!["--max-bases", "1"], ""),
        (vec!["--max-records", "0"], ""),
        (
            vec!["--max-bases", "6", "--max-records", "1"],
            ">c len=2\nGG\n",
        ),
        (vec!["--max-bases", "6"], ">c len=2\nGG\n>b len=4\nCCCC\n"),
        (vec![], ">c len=2\nGG\n>b len=4\nCCCC\n>a len=5\nAAAAA\n"),
    ] {
        assert!(select(d, &args).status.success());
        assert_eq!(fs::read_to_string(d.join("subset.fa")).unwrap(), expected);
    }
}

#[test]
fn reject_bad_evidence_mismatched_catalogs_and_path_aliases_before_writing() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("all.fa"), ">a\nAAA\n").unwrap();
    fs::write(d.join("subset.fa"), "old\n").unwrap();
    let row = "a\t3\t1\t0\t1\n";
    for support in [
        row.to_string(),
        format!("{DEPTH}{row}{row}"),
        format!("{DEPTH}b\t3\t1\t0\t3\n"),
        format!("{DEPTH}{row}b\t3\t1\t0\t3\n"),
        format!("{DEPTH}a\t4\t1\t0\t2\n"),
        format!("{DEPTH}a\t3"),
        format!("{DEPTH}a\t3\t1\t0\tNaN"),
        format!("{DEPTH}a\t3\t1\t0\tinf"),
        format!("{DEPTH}a\t3\t1\t0\t-2"),
    ] {
        fs::write(d.join("support.tsv"), support).unwrap();
        assert!(!select(d, &["--ranking", "rank.tsv"]).status.success());
    }
    fs::write(d.join("support.tsv"), format!("{DEPTH}{row}")).unwrap();
    for path in ["all.fa", "support.tsv", "./subset.fa"] {
        assert!(!select(d, &["--ranking", path]).status.success());
    }
    for invalid in [">a\nAAA\n>a\nCCC\n", "@a\nAAA\n+\nIII\n"] {
        fs::write(d.join("all.fa"), invalid).unwrap();
        assert!(!select(d, &[]).status.success());
    }
    assert!(!d.join("rank.tsv").exists());
    assert_eq!(fs::read_to_string(d.join("subset.fa")).unwrap(), "old\n");
}

#[test]
fn optional_fragment_evidence_keeps_ambiguous_zero_estimates_and_excludes_no_hits() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("all.fa"), FASTA).unwrap();
    let rows = format!("{COUNTS}a\t5\t1\t0\t0\t0\t0\nb\t4\t1\t0\t0\t0\t2\nc\t2\t1\t1\t1\t1\t0\n");
    fs::write(d.join("support.tsv"), &rows).unwrap();
    let args = ["--require-fragment-support", "--ranking", "rank.tsv"];
    let result = select(d, &args);
    assert!(result.status.success(), "{result:?}");
    assert_eq!(
        fs::read_to_string(d.join("subset.fa")).unwrap(),
        ">c len=2\nGG\n>b len=4\nCCCC\n"
    );
    let rank = fs::read_to_string(d.join("rank.tsv")).unwrap();
    assert!(rank.contains("2\tb\t4\t0.000000\ttrue\ttrue\n3\ta\t5\t0.000000\tfalse\tfalse\n"));
    for invalid in [
        rows.replace("\t2\nc", "\t-2\nc"),
        rows.replace("\t1\t0\n", "\t0\t0\n"),
        DEPTH.to_owned(),
    ] {
        fs::write(d.join("support.tsv"), invalid).unwrap();
        assert!(!select(d, &args).status.success());
        assert_eq!(fs::read_to_string(d.join("rank.tsv")).unwrap(), rank);
    }
}
