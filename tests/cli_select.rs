use std::fs;
use std::io::{Read, Write};
use std::path::Path;
use std::process::{Command, Output};

const FASTA: &str = ">a old header\nAAAAA\n>b\nCCCC\n>c\nGG\n";
const DEPTH: &str = "transcript\tlength\tsegments\tfragment_bridges\tmean_depth\n";
const COUNTS: &str =
    "Name\tLength\tEffectiveLength\tTPM\tNumReads\tUniqueFragments\tAmbiguousFragments\n";
const MAP: &str = "transcript\trepresentative\tlength\torf_aa\n";
const CODING: &[&str] = &["--coding-map", "map.tsv", "--ranking", "rank.tsv"];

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

fn catalog(dir: &Path, rows: &[(&str, &str, usize, usize, &str)]) {
    let mut fasta = String::new();
    let mut support = DEPTH.to_owned();
    let mut map = MAP.to_owned();
    for &(id, _, length, _, _) in rows {
        fasta.push_str(&format!(">{id} old header\n{}\n", "A".repeat(length)));
    }
    for &(id, rep, length, aa, depth) in rows.iter().rev() {
        support.push_str(&format!("{id}\t{length}\t1\t0\t{depth}\n"));
        map.push_str(&format!("{id}\t{rep}\t{length}\t{aa}\n"));
    }
    fs::write(dir.join("all.fa"), fasta).unwrap();
    fs::write(dir.join("support.tsv"), support).unwrap();
    fs::write(dir.join("map.tsv"), map).unwrap();
}

fn ids(path: &Path) -> Vec<String> {
    let mut reader = mintx_io::Reader::from_path(path).unwrap();
    let mut ids = Vec::new();
    while let Some(record) = reader.next_record().unwrap() {
        ids.push(record.id);
    }
    ids
}

#[test]
fn coding_keeps_multiple_members_at_inclusive_thresholds_and_explains_every_row() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    catalog(
        d,
        &[
            ("changed", "rep", 840, 100, "8"),
            ("longer", "rep", 882, 150, "8"),
            ("shorter", "rep", 800, 150, "8"),
            ("near_long", "rep", 881, 150, "8"),
            ("near_short", "rep", 801, 150, "8"),
            ("rep", "rep", 840, 150, "12"),
            ("short_orf", "rep", 840, 99, "100"),
            ("shallow", "rep", 840, 101, "7.999999"),
            ("small_ratio", "big", 630, 100, "8"),
            ("big", "big", 630, 151, "12"),
            ("orf", "orf", 303, 100, "0"),
            ("zero", "orf", 400, 101, "0"),
            ("length", "length", 500, 0, "0"),
            ("depth", "depth", 3, 0, "10"),
            ("weak", "weak", 499, 99, "9.999999"),
            ("independent", "weak", 499, 100, "7"),
        ],
    );
    let out = select(d, CODING);
    assert!(out.status.success(), "{out:?}");
    assert_eq!(
        ids(&d.join("subset.fa")),
        [
            "rep",
            "big",
            "depth",
            "changed",
            "longer",
            "shorter",
            "independent",
            "orf",
            "length"
        ]
    );
    assert_eq!(
        fs::read_to_string(d.join("rank.tsv")).unwrap(),
        "\
        rank\ttranscript\tlength\tmean_depth\tselected\teligible\treason\n\
        1\trep\t840\t12.000000\ttrue\ttrue\trepresentative_orf\n\
        2\tbig\t630\t12.000000\ttrue\ttrue\trepresentative_orf\n\
        3\tdepth\t3\t10.000000\ttrue\ttrue\trepresentative_depth\n\
        4\tchanged\t840\t8.000000\ttrue\ttrue\tmember_different_orf\n\
        5\tlonger\t882\t8.000000\ttrue\ttrue\tmember_length_difference\n\
        6\tshorter\t800\t8.000000\ttrue\ttrue\tmember_length_difference\n\
        7\tindependent\t499\t7.000000\ttrue\ttrue\tmember_different_orf\n\
        8\torf\t303\t0.000000\ttrue\ttrue\trepresentative_orf\n\
        9\tlength\t500\t0.000000\ttrue\ttrue\trepresentative_length\n\
        10\tshort_orf\t840\t100.000000\tfalse\tfalse\tmember_short_orf\n\
        11\tweak\t499\t9.999999\tfalse\tfalse\trepresentative_below_thresholds\n\
        12\tnear_long\t881\t8.000000\tfalse\tfalse\tmember_same_orf_similar_length\n\
        13\tnear_short\t801\t8.000000\tfalse\tfalse\tmember_same_orf_similar_length\n\
        14\tsmall_ratio\t630\t8.000000\tfalse\tfalse\tmember_orf_below_two_thirds\n\
        15\tshallow\t840\t7.999999\tfalse\tfalse\tmember_depth_below_two_thirds\n\
        16\tzero\t400\t0.000000\tfalse\tfalse\tmember_zero_depth\n"
    );
}

#[test]
fn coding_compares_depths_without_overflow_or_losing_decimal_ties() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    catalog(
        d,
        &[
            ("large", "large", 500, 150, "1.5e308"),
            ("equal", "large", 500, 100, "1e308"),
            ("below", "large", 500, 100, "9e307"),
            ("high", "high", 500, 150, "1.2e308"),
            ("boundary", "high", 500, 100, "8e307"),
            ("just_below", "high", 500, 100, "7.999999999999999e307"),
            ("nine", "nine", 500, 150, "9e307"),
            ("six", "nine", 500, 100, "6e307"),
            ("decimal", "decimal", 500, 150, "1.221000"),
            ("tie", "decimal", 500, 100, "0.814000"),
            ("less", "decimal", 500, 100, "0.813999"),
        ],
    );
    let out = select(d, &["--coding-map", "map.tsv"]);
    assert!(out.status.success(), "{out:?}");
    assert_eq!(
        ids(&d.join("subset.fa")),
        ["large", "high", "equal", "nine", "boundary", "six", "decimal", "tie"]
    );
}

#[test]
fn coding_gzip_caps_stop_the_prefix_without_changing_eligibility() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    catalog(
        d,
        &[
            ("first", "first", 4, 0, "12"),
            ("next", "next", 5, 0, "11"),
            ("fits", "fits", 2, 0, "10"),
            ("weak", "weak", 3, 0, "9"),
        ],
    );
    for file in ["all.fa", "support.tsv", "map.tsv"] {
        let dest = fs::File::create(d.join(format!("{file}.gz"))).unwrap();
        let mut gz = flate2::write::GzEncoder::new(dest, flate2::Compression::fast());
        gz.write_all(&fs::read(d.join(file)).unwrap()).unwrap();
        gz.finish().unwrap();
    }
    for (bases, records, reason) in [("6", "3", "max_bases"), ("9", "1", "max_records")] {
        let out = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(d)
            .args([
                "select",
                "--transcripts",
                "all.fa.gz",
                "--support",
                "support.tsv.gz",
                "--coding-map",
                "map.tsv.gz",
                "-o",
                "subset.fa.gz",
                "--ranking",
                "rank.gz",
                "--max-bases",
                bases,
                "--max-records",
                records,
            ])
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
        assert_eq!(ids(&d.join("subset.fa.gz")), ["first"]);
        let mut rank = String::new();
        mintx_io::open_text(&d.join("rank.gz"))
            .unwrap()
            .read_to_string(&mut rank)
            .unwrap();
        assert!(
            rank.contains(&format!(
                "2\tnext\t5\t11.000000\tfalse\ttrue\t{reason}\n\
             3\tfits\t2\t10.000000\tfalse\ttrue\t{reason}\n\
             4\tweak\t3\t9.000000\tfalse\tfalse\trepresentative_below_thresholds\n"
            )),
            "{rank}"
        );
    }
}

#[test]
fn coding_rejects_bad_maps_and_path_collisions_before_output() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("all.fa"), FASTA).unwrap();
    fs::write(
        d.join("support.tsv"),
        format!("{DEPTH}a\t5\t1\t0\t12\nb\t4\t1\t0\t11\nc\t2\t1\t0\t10\n"),
    )
    .unwrap();
    fs::write(d.join("subset.fa"), "old fasta").unwrap();
    fs::write(d.join("rank.tsv"), "old rank").unwrap();
    let map = format!("{MAP}a\ta\t5\t0\nb\ta\t4\t0\nc\tc\t2\t0\n");
    let reject = |args: &[&str]| {
        let out = select(d, args);
        assert!(!out.status.success(), "{args:?}");
        assert_eq!(
            fs::read_to_string(d.join("subset.fa")).unwrap(),
            "old fasta"
        );
        assert_eq!(fs::read_to_string(d.join("rank.tsv")).unwrap(), "old rank");
    };
    reject(CODING);
    for bad in [
        map.replace("orf_aa", "orf"),
        map.replace("a\ta\t5\t0", "a\ta\t5"),
        map.replace("a\ta\t5\t0", "a\ta\t5\t0\textra"),
        map.replace("c\tc\t2\t0\n", ""),
        format!("{map}c\tc\t2\t0\n"),
        format!("{map}d\td\t2\t0\n"),
        map.replace("b\ta", "b\tx"),
        map.replace("b\ta", "b\t"),
        map.replace("a\ta", "a\tc"),
        map.replace("a\ta", "a\tb"),
        map.replace("b\ta\t4", "b\ta\t5"),
        map.replace("b\ta\t4", "b\ta\tbad"),
        map.replace("b\ta\t4\t0", "b\ta\t4\t-1"),
        map.replace("b\ta\t4\t0", "b\ta\t4\t2"),
        map.replace("a\ta\t5\t0", &format!("a\ta\t5\t{}", usize::MAX)),
    ] {
        fs::write(d.join("map.tsv"), bad).unwrap();
        reject(CODING);
    }
    fs::write(d.join("map.tsv"), &map).unwrap();
    fs::hard_link(d.join("map.tsv"), d.join("alias")).unwrap();
    for path in ["./map.tsv", "alias", "subset.fa", "all.fa", "support.tsv"] {
        reject(&["--coding-map", "map.tsv", "--ranking", path]);
    }
    assert_eq!(fs::read_to_string(d.join("map.tsv")).unwrap(), map);
    fs::write(d.join("subset.fa"), &map).unwrap();
    let out = select(d, &["--coding-map", "./subset.fa", "--ranking", "rank.tsv"]);
    assert!(!out.status.success());
    assert_eq!(fs::read_to_string(d.join("subset.fa")).unwrap(), map);
    assert_eq!(fs::read_to_string(d.join("rank.tsv")).unwrap(), "old rank");
}

#[test]
fn coding_requires_matching_confidence_and_leaves_legacy_depth_ranking_unchanged() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    catalog(d, &[("a", "a", 5, 0, "9")]);
    let row = "a\t5\t1\t0\t9\n";
    let confidence = format!("{DEPTH}{row}");
    let legacy = select(d, &["--ranking", "rank.tsv"]);
    assert!(legacy.status.success(), "{legacy:?}");
    let rank = "rank\ttranscript\tlength\tmean_depth\tselected\n1\ta\t5\t9.000000\ttrue\n";
    assert_eq!(fs::read_to_string(d.join("rank.tsv")).unwrap(), rank);
    assert_eq!(ids(&d.join("subset.fa")), ["a"]);
    let long = "Name\tLength\tCPM\tNumReads\tUniqueReads\tAmbiguousReads\tOverhangReads\n";
    assert!(
        !select(d, &[CODING, &["--require-fragment-support"]].concat())
            .status
            .success()
    );
    for bad in [
        format!("{COUNTS}a\t5\t1\t0\t9\t9\t0\n"),
        format!("{long}a\t5\t1\t9\t9\t0\t0\n"),
        format!("{confidence}{row}"),
        format!("{confidence}x\t5\t1\t0\t0\n"),
        DEPTH.to_owned(),
        format!("{DEPTH}a\t4\t1\t0\t9\n"),
        format!("{DEPTH}a\t5\tx\t0\t9\n"),
        format!("{DEPTH}a\t5\t1\t-1\t9\n"),
        format!("{DEPTH}a\t5\t1\t1\t9\n"),
        format!("{DEPTH}a\t5\t1\t0\t1e309\n"),
        format!("{DEPTH}a\t5\t1\t0\tNaN\n"),
        format!("{DEPTH}a\t5\t1\t0\t-0.1\n"),
    ] {
        fs::write(d.join("support.tsv"), &bad).unwrap();
        assert!(!select(d, CODING).status.success(), "{bad}");
    }
    assert_eq!(fs::read_to_string(d.join("rank.tsv")).unwrap(), rank);
    assert_eq!(ids(&d.join("subset.fa")), ["a"]);
}
