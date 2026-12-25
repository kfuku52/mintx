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
const EXPLICIT_PROTEIN: &[&str] = &[
    "--protein-filter",
    "--coding-map",
    "map.tsv",
    "--ranking",
    "rank.tsv",
];
const LEGACY_CODING: &[&str] = &[
    "--no-protein-filter",
    "--coding-map",
    "map.tsv",
    "--ranking",
    "rank.tsv",
];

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
fn legacy_coding_keeps_multiple_members_at_inclusive_thresholds_and_explains_every_row() {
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
    let out = select(d, LEGACY_CODING);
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
    let out = select(d, &["--coding-map", "map.tsv", "--no-protein-filter"]);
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
                "--no-protein-filter",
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
        for extra in [&[][..], &["--no-protein-filter"]] {
            let out = select(d, &[args, extra].concat());
            assert!(!out.status.success(), "{args:?} {extra:?}");
            assert_eq!(
                fs::read_to_string(d.join("subset.fa")).unwrap(),
                "old fasta"
            );
            assert_eq!(fs::read_to_string(d.join("rank.tsv")).unwrap(), "old rank");
        }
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
    let args = ["--coding-map", "./subset.fa", "--ranking", "rank.tsv"];
    for extra in [&[][..], &["--no-protein-filter"]] {
        let out = select(d, &[extra, &args].concat());
        assert!(!out.status.success());
        assert_eq!(fs::read_to_string(d.join("subset.fa")).unwrap(), map);
        assert_eq!(fs::read_to_string(d.join("rank.tsv")).unwrap(), "old rank");
    }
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
        assert!(!select(d, LEGACY_CODING).status.success(), "{bad}");
    }
    assert_eq!(fs::read_to_string(d.join("rank.tsv")).unwrap(), rank);
    assert_eq!(ids(&d.join("subset.fa")), ["a"]);
}

fn sequences(dir: &Path, rows: &[(&str, &str, &str, usize, &str)]) {
    let mut fasta = String::new();
    let mut metadata = Vec::new();
    for &(id, rep, seq, aa, depth) in rows {
        fasta.push_str(&format!(">{id}\n{seq}\n"));
        metadata.push((id, rep, seq.len(), aa, depth));
    }
    catalog(dir, &metadata);
    fs::write(dir.join("all.fa"), fasta).unwrap();
}

fn coding(codon: &str, aa: usize) -> String {
    format!("ATG{}TAA", codon.repeat(aa - 1))
}

fn protein_rank(dir: &Path, extra: &[&str]) -> String {
    let run = |mode: &[&str]| {
        let out = select(dir, &[mode, extra].concat());
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        (
            fs::read(dir.join("subset.fa")).unwrap(),
            fs::read_to_string(dir.join("rank.tsv")).unwrap(),
        )
    };
    let explicit = run(EXPLICIT_PROTEIN);
    fs::remove_file(dir.join("subset.fa")).unwrap();
    fs::remove_file(dir.join("rank.tsv")).unwrap();
    let default = run(CODING);
    assert_eq!(default, explicit);
    default.1
}

#[test]
fn coding_filters_by_default_without_ranking_and_plain_select_keeps_all_records() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    sequences(
        d,
        &[
            ("a", "a", &coding("GCT", 100), 100, "12"),
            ("b", "b", &coding("GCC", 100), 100, "9"),
            ("weak", "weak", "AAA", 0, "1"),
        ],
    );
    let run = |args: &[&str]| {
        let out = select(d, args);
        assert!(out.status.success(), "{args:?} {out:?}");
        assert!(!d.join("rank.tsv").exists());
        ids(&d.join("subset.fa"))
    };
    assert_eq!(run(&[]), ["a", "b", "weak"]);
    assert_eq!(
        run(&["--coding-map", "map.tsv", "--no-protein-filter"]),
        ["a", "b"]
    );
    assert_eq!(run(&["--coding-map", "map.tsv"]), ["a"]);
}

#[test]
fn proteins_use_direct_witnesses_and_only_exact_matches_across_groups() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let rep = coding("GCT", 100);
    let variant = |n| {
        format!(
            "ATG{}{}TAA{}",
            "GCT".repeat(99 - n),
            "GGT".repeat(n),
            "N".repeat(20)
        )
    };
    sequences(
        d,
        &[
            ("weak", "weak", &rep, 100, "11"),
            (
                "syn",
                "rep",
                &format!("{}{}", coding("GCC", 100), "C".repeat(20)),
                100,
                "20",
            ),
            ("long", "rep", &coding("GCT", 110), 110, "18"),
            ("near", "rep", &variant(5), 100, "15"),
            ("far", "rep", &variant(6), 100, "14"),
            ("rep", "rep", &rep, 100, "12"),
            ("tie", "tie", &rep, 100, "12"),
            ("other", "other", &variant(4), 100, "12"),
            ("alt", "rep", &coding("GAC", 101), 101, "8"),
            ("same", "rep", &rep, 100, "30"),
        ],
    );
    let rank = protein_rank(d, &[]);
    // "far" is 99% similar to the discarded "near", but only 94% to the retained rep.
    assert_eq!(ids(&d.join("subset.fa")), ["far", "rep", "other", "alt"]);
    assert_eq!(
        rank,
        "\
        rank\ttranscript\tlength\tmean_depth\tselected\teligible\treason\tprotein_witness\n\
        1\tfar\t323\t14.000000\ttrue\ttrue\tmember_length_difference\t\n\
        2\trep\t303\t12.000000\ttrue\ttrue\trepresentative_orf\t\n\
        3\tother\t323\t12.000000\ttrue\ttrue\trepresentative_orf\t\n\
        4\talt\t306\t8.000000\ttrue\ttrue\tmember_different_orf\t\n\
        5\tsame\t303\t30.000000\tfalse\tfalse\tmember_same_orf_similar_length\t\n\
        6\tsyn\t323\t20.000000\tfalse\tfalse\tprotein_identical\trep\n\
        7\tlong\t333\t18.000000\tfalse\tfalse\tprotein_contained\trep\n\
        8\tnear\t323\t15.000000\tfalse\tfalse\tprotein_similar\trep\n\
        9\ttie\t303\t12.000000\tfalse\tfalse\tprotein_identical\trep\n\
        10\tweak\t303\t11.000000\tfalse\tfalse\tprotein_identical\trep\n"
    );
    for (flag, cap, reason) in [
        ("--max-records", "2", "max_records"),
        ("--max-bases", "626", "max_bases"),
    ] {
        let rank = protein_rank(d, &[flag, cap]);
        assert_eq!(ids(&d.join("subset.fa")), ["far", "rep"]);
        assert!(rank.contains(&format!(
            "3\tother\t323\t12.000000\tfalse\ttrue\t{reason}\t\n"
        )));
    }
}

#[test]
fn protein_translation_matches_assembly_starts_stops_and_strand_ties() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let reverse =
        |s: &str| String::from_utf8(mintx_kmer::reverse_complement_sequence(s.as_bytes())).unwrap();
    let ciliate = reverse(&format!("ATGTAATAG{}TGA", "GCT".repeat(97)));
    let synonymous = format!("ATGCAACAG{}TGA", "GCC".repeat(97));
    sequences(
        d,
        &[
            ("rev", "rev", &ciliate, 100, "5"),
            ("syn", "syn", &synonymous, 100, "4"),
        ],
    );
    for mode in [CODING, EXPLICIT_PROTEIN] {
        let out = select(d, mode);
        assert!(!out.status.success());
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(
            error.contains("orf_aa mismatch for rev")
                && error.contains("--genetic-code 1 --orf-starts atg"),
            "{error}"
        );
        assert!(!d.join("rank.tsv").exists() && !d.join("subset.fa").exists());
    }
    assert!(protein_rank(d, &["--genetic-code", "6"]).contains("protein_identical\trev\n"));

    let canonical = coding("GCT", 100);
    let both = format!("CTG{}NNN{}", &canonical[3..], reverse(&coding("GGT", 100)));
    sequences(
        d,
        &[
            ("both", "both", &both, 100, "3"),
            ("atg", "atg", &canonical, 100, "3"),
        ],
    );
    assert!(protein_rank(d, &["--orf-starts", "table"]).contains("protein_identical\tboth\n"));
    assert!(protein_rank(d, &["--genetic-code", "11"]).contains("protein_identical\tboth\n"));
    protein_rank(d, &["--genetic-code", "11", "--orf-starts", "atg"]);
    assert_eq!(ids(&d.join("subset.fa")), ["both", "atg"]);

    let dual = format!("ATG{}TGAGCTTGA", "GCT".repeat(99));
    sequences(
        d,
        &[
            ("dual", "dual", &dual, 102, "2"),
            ("trp", "trp", &dual.replace("TGAGCT", "TGGGCT"), 102, "1"),
        ],
    );
    assert!(protein_rank(d, &["--genetic-code", "27"]).contains("protein_identical\tdual\n"));
}

#[test]
fn select_inherits_both_translation_settings_from_the_matching_assembly() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    // GTG is an earlier table start, and the TGA after ATG is Trp in code 4.
    let mut tx = String::from("ACCGAACACTATTGTCGCACTTACCAATCCTAAGTGATGTGA");
    let mut state = 77u64;
    for i in 0..324 {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        let choices = if i % 3 == 0 { 3 } else { 4 }; // No stop codons.
        tx.push(b"ACGT"[(state >> 32) as usize % choices] as char);
    }
    tx.push_str("TAAGCAGGACCCTTCGATACGCGGACCACTTCC");
    let mut reads = String::new();
    for i in (0..=tx.len() - 100).step_by(5) {
        reads.push_str(&format!(">{i}\n{}\n", &tx[i..i + 100]));
    }
    fs::write(d.join("reads.fa"), reads).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(d)
        .args(["assemble", "-1", "reads.fa", "-o", "all.fa"])
        .args(["--threads", "1", "--representatives", "reps.fa"])
        .args(["--representative-map", "map.tsv"])
        .args(["--component-confidence", "support.tsv"])
        .args(["--report", "report.tsv.gz"])
        .args(["--genetic-code", "4", "--orf-starts", "atg"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(fs::read_to_string(d.join("map.tsv"))
        .unwrap()
        .ends_with("\t110\n"));
    // Without the report, the defaults and code 4's table starts both disagree.
    for args in [CODING.to_vec(), [CODING, &["--genetic-code", "4"]].concat()] {
        let out = select(d, &args);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("orf_aa mismatch"));
    }
    let rank = protein_rank(d, &["--genetic-code", "4", "--orf-starts", "atg"]);
    let fasta = fs::read(d.join("subset.fa")).unwrap();
    assert!(!fasta.is_empty());
    assert_eq!(
        protein_rank(d, &["--assembly-report", "report.tsv.gz"]),
        rank
    );
    assert_eq!(fs::read(d.join("subset.fa")).unwrap(), fasta);
}

#[test]
fn assembly_report_validates_settings_totals_and_paths_before_writes() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    catalog(d, &[("a", "a", 5, 0, "10"), ("b", "a", 4, 0, "0")]);
    let inherit = ["--assembly-report", "report.tsv"];
    let args = [CODING, &inherit].concat();
    let report = "engine\tv3\ngenetic_code\t6\norf_starts\ttable\n";
    let path = d.join("report.tsv");
    fs::write(d.join("subset.fa"), "old").unwrap();
    fs::write(d.join("rank.tsv"), "old rank").unwrap();
    let reject = |args: &[&str], message: &str| {
        let out = select(d, args);
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && error.contains(message),
            "{args:?} {error}"
        );
        assert_eq!(fs::read_to_string(d.join("subset.fa")).unwrap(), "old");
        assert_eq!(fs::read_to_string(d.join("rank.tsv")).unwrap(), "old rank");
    };
    reject(&args, "report.tsv");
    let bad_report = |text: &str, message: &str| {
        fs::write(&path, text).unwrap();
        reject(&args, message);
    };
    bad_report(&report.replace("engine\tv3\n", ""), "missing engine");
    bad_report(&report.replace("v3", "v2"), "engine v3");
    bad_report("engine\tv3\norf_starts\tatg\n", "missing genetic_code");
    bad_report("engine\tv3\ngenetic_code\t6\n", "missing orf_starts");
    bad_report(&report.replace('6', "7"), "invalid genetic_code");
    bad_report(&report.replace("table", "other"), "invalid orf_starts");
    bad_report(&report.replace("table", ""), "orf_starts");
    for (row, message) in [
        ("engine\tv3", "duplicate engine"),
        ("genetic_code\t6", "duplicate genetic_code"),
        ("orf_starts\tatg", "duplicate orf_starts"),
        ("output_records\t1", "output_records mismatch"),
        ("output_bases\t5", "output_bases mismatch"),
        ("output_records\tx", "invalid output_records"),
        ("output_records\t+2", "invalid output_records"),
        ("output_bases\t-1", "invalid output_bases"),
        ("output_bases\t9\noutput_bases\t9", "duplicate output_bases"),
        ("broken", "tab-separated"),
        ("genetic_code \t1", "invalid key"),
        ("output_records\t2\textra", "tab-separated"),
    ] {
        bad_report(&format!("{report}{row}\n"), message);
    }
    fs::write(&path, report).unwrap();
    fs::hard_link(&path, d.join("alias")).unwrap();
    let alias = ["--coding-map", "map.tsv", "--ranking", "alias"];
    reject(&[&alias[..], &inherit].concat(), "aliases");
    assert_eq!(fs::read_to_string(d.join("alias")).unwrap(), report);
    reject(
        &[CODING, &["--assembly-report", "./subset.fa"]].concat(),
        "aliases",
    );
    for flag in [&["--genetic-code", "6"], &["--orf-starts", "atg"]] {
        reject(&[&args[..], flag].concat(), "cannot be used with");
    }
    // Even without totals, translation must still match every map entry.
    catalog(d, &[("a", "a", 5, 0, "10"), ("b", "a", 4, 1, "0")]);
    reject(&args, "orf_aa mismatch for b");
    catalog(d, &[("a", "a", 5, 0, "10"), ("b", "a", 4, 0, "0")]);
    let capped = [&inherit[..], &["--max-records", "1"]].concat();
    let rank = protein_rank(d, &capped);
    fs::write(
        &path,
        format!("{report}output_records\t2\noutput_bases\t9\n"),
    )
    .unwrap();
    assert_eq!(protein_rank(d, &capped), rank);
}

#[test]
fn assembly_report_help_describes_the_source_and_translation_options() {
    let out = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .args(["select", "--help"])
        .output()
        .unwrap();
    assert!(out.status.success());
    let help = String::from_utf8(out.stdout).unwrap();
    let (_, description) = help.split_once("--assembly-report <PATH>").unwrap();
    let option = description.split("\n\n").next().unwrap();
    for part in [
        "assemble --report",
        "--coding-map",
        "--genetic-code",
        "--orf-starts",
    ] {
        assert!(option.contains(part), "{option}");
    }
    for part in [
        "--recovery <balanced|sensitive>",
        "splice proxy",
        "RNA recall",
    ] {
        assert!(help.contains(part), "{part}");
    }
}

#[test]
fn partial_protection_requires_a_single_open_frame_on_either_strand() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let open = "GCT".repeat(100);
    let interrupted = format!("{}N{}", "GCT".repeat(60), "GCT".repeat(60));
    sequences(
        d,
        &[
            (
                "terminal",
                "terminal",
                &format!("ATG{}", "GCT".repeat(99)),
                0,
                "5",
            ),
            ("reverse", "reverse", &"TAA".repeat(100), 0, "5"),
            (
                "enough",
                "enough",
                &format!("{}{open}", "N".repeat(33)),
                0,
                "5",
            ),
            ("short", "short", &open[..299], 0, "5"),
            ("shallow", "shallow", &open, 0, "4.999999"),
            (
                "little",
                "little",
                &format!("{}{open}", "N".repeat(34)),
                0,
                "5",
            ),
            ("split", "split", &interrupted, 0, "5"),
            ("member", "terminal", &open, 0, "12"),
            ("dual", "dual", &format!("TTA{}", "TGA".repeat(99)), 0, "5"),
        ],
    );
    assert!(select(d, LEGACY_CODING).status.success());
    assert_eq!(fs::read(d.join("subset.fa")).unwrap(), b"");
    let rank = protein_rank(d, &[]);
    assert_eq!(rank.matches("representative_partial_orf").count(), 3);
    assert_eq!(ids(&d.join("subset.fa")), ["terminal", "reverse", "enough"]);
    protein_rank(d, &["--genetic-code", "27"]);
    assert_eq!(
        ids(&d.join("subset.fa")),
        ["terminal", "reverse", "enough", "dual"]
    );
}

#[test]
fn rust_protein_options_still_match_the_cli_without_recovery() {
    use mintx_v3::representatives::OrfStarts;
    use mintx_v3::select::{select_with_options, Filter, ProteinFilter};

    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    sequences(
        d,
        &[
            ("deep", "deep", "NNN", 0, "10"),
            ("open", "open", &"GCT".repeat(80), 0, "5"),
            ("rep", "rep", &coding("GCT", 100), 100, "8"),
            ("long", "rep", &coding("GCT", 102), 102, "1"),
        ],
    );
    let rank = protein_rank(d, &[]);
    let stats = select_with_options(
        &d.join("all.fa"),
        &d.join("support.tsv"),
        &d.join("rust.fa"),
        Some(&d.join("rust.tsv")),
        (None, None),
        Filter::Coding(&d.join("map.tsv")),
        Some(ProteinFilter {
            code: Default::default(),
            starts: OrfStarts::Atg,
            fragment_counts: None,
        }),
    )
    .unwrap();
    assert_eq!(stats, (2, 306));
    assert_eq!(fs::read_to_string(d.join("rust.tsv")).unwrap(), rank);
    assert_eq!(
        fs::read(d.join("rust.fa")).unwrap(),
        fs::read(d.join("subset.fa")).unwrap()
    );
}

#[test]
fn recovery_checks_uninterrupted_frames_depth_and_coverage_before_pruning() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let padded = |aa, len| format!("{}{}", "GCT".repeat(aa), "N".repeat(len - 3 * aa));
    let stops = format!("{}TAATTA{}", "GCT".repeat(39), "GCT".repeat(39));
    sequences(
        d,
        &[
            ("deep79", "deep79", &padded(79, 499), 0, "10"),
            ("deep80", "deep80", &padded(80, 499), 0, "10"),
            ("stops", "stops", &stops, 0, "10"),
            (
                "split",
                "split",
                &format!("{}N{}", "GCT".repeat(60), "GCT".repeat(60)),
                0,
                "10",
            ),
            ("long99", "long99", &padded(99, 500), 0, "1"),
            ("long100", "long100", &padded(100, 500), 0, "1"),
            ("partial", "partial", &padded(100, 333), 0, "5"),
            ("short", "short", &"GCT".repeat(79), 0, "5"),
            // Only reverse frame 1 has all 80 codons.
            ("rev", "rev", &format!("N{}N", "TAA".repeat(80)), 0, "5"),
            ("member", "rev", &"GCT".repeat(80), 0, "10"),
            ("exact98", "exact98", &padded(98, 300), 0, "5"),
            ("below98", "below98", &padded(98, 301), 0, "5"),
            ("below5", "below5", &"GCT".repeat(80), 0, "4.999999"),
            ("shallow119", "shallow119", &"GCT".repeat(119), 0, "4"),
            ("shallow120", "shallow120", &"GCT".repeat(120), 0, "4"),
            ("below4", "below4", &"GCT".repeat(120), 0, "3.999999"),
        ],
    );
    let original = [
        "deep79", "deep80", "stops", "split", "partial", "long99", "long100",
    ];
    protein_rank(d, &[]);
    assert_eq!(ids(&d.join("subset.fa")), original);
    let balanced = protein_rank(d, &["--recovery", "balanced"]);
    assert_eq!(
        ids(&d.join("subset.fa")),
        ["deep80", "partial", "rev", "exact98", "long100"]
    );
    assert_eq!(balanced.matches("representative_short_open_run").count(), 4);
    assert_eq!(balanced.matches("recovered_partial_orf").count(), 2);
    let sensitive = protein_rank(d, &["--recovery", "sensitive"]);
    assert_eq!(
        ids(&d.join("subset.fa")),
        [
            "deep79",
            "deep80",
            "stops",
            "split",
            "partial",
            "rev",
            "exact98",
            "shallow120",
            "long99",
            "long100"
        ]
    );
    assert_eq!(sensitive.matches("recovered_partial_orf").count(), 3);
}

#[test]
fn recovery_counts_gate_new_partials_and_raise_the_long_run_minimum() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let long = |aa| format!("{}{}", "GCT".repeat(aa), "N".repeat(500 - 3 * aa));
    sequences(
        d,
        &[
            ("a", "a", &long(119), 0, "3"),
            ("b", "b", &long(120), 0, "3"),
            ("old", "old", &"GCT".repeat(100), 0, "5"),
            ("unique", "unique", &"GCT".repeat(80), 0, "5"),
            ("shared", "shared", &"GCT".repeat(80), 0, "5"),
            ("weak", "weak", &"GCT".repeat(120), 0, "4"),
        ],
    );
    fs::write(
        d.join("counts"),
        format!(
            "{COUNTS}\
        a\t500\t1\t1\t1\t1\t0\nb\t500\t1\t1\t1\t0\t1\n\
        old\t300\t1\t1\t1\t0\t1\nunique\t240\t1\t1\t1\t1\t0\n\
        shared\t240\t1\t1\t1\t0\t1\nweak\t360\t1\t1\t1\t0\t1\n"
        ),
    )
    .unwrap();
    for (mode, expected) in [
        ("balanced", vec!["old", "unique", "b"]),
        ("sensitive", vec!["old", "unique", "a", "b"]),
    ] {
        protein_rank(d, &["--fragment-counts", "counts", "--recovery", mode]);
        assert_eq!(ids(&d.join("subset.fa")), expected);
    }
}

#[test]
fn balanced_requires_one_exact_in_frame_event_before_ranking_and_caps() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let rep = coding("GCT", 100);
    let insert = |pos, gap: &str| format!("{}{gap}{}", &rep[..pos], &rep[pos..]);
    let left = insert(24, "AAAAAA");
    let mut twice = left.clone();
    twice.insert_str(60, "CCCCCC");
    let right = String::from_utf8(mintx_kmer::reverse_complement_sequence(
        insert(279, "CCCCCC").as_bytes(),
    ))
    .unwrap();
    let ambiguous = |aa| format!("N{}", coding("CCC", aa));
    sequences(
        d,
        &[
            ("rep", "rep", &rep, 100, "8"),
            ("left", "rep", &left, 102, "12"),
            ("right", "rep", &right, 102, "1"),
            ("repeat", "rep", &coding("GCT", 102), 102, "6"),
            ("left23", "rep", &insert(23, "AAAAAA"), 102, "2"),
            ("right23", "rep", &insert(280, "AAAAAA"), 102, "2"),
            ("three", "rep", &insert(24, "AAA"), 101, "2"),
            ("twice", "rep", &twice, 104, "2"),
            ("copy", "copy", &rep, 100, "7"),
            ("ambig", "ambig", &ambiguous(100), 100, "3"),
            ("shared_n", "ambig", &ambiguous(102), 102, "2"),
        ],
    );
    let original = protein_rank(d, &[]);
    assert!(original.contains("left\t309\t12.000000\tfalse\tfalse\tprotein_similar\trep\n"));
    let rank = protein_rank(d, &["--recovery", "balanced"]);
    assert_eq!(rank.lines().next(), original.lines().next());
    assert_eq!(
        ids(&d.join("subset.fa")),
        ["left", "rep", "repeat", "ambig", "right"]
    );
    assert!(rank.contains("1\tleft\t309\t12.000000\ttrue\ttrue\trecovered_in_frame_indel\t\n"));
    assert!(rank.contains("copy\t303\t7.000000\tfalse\tfalse\tprotein_identical\trep\n"));
    for (flag, limit, reason) in [
        ("--max-bases", "309", "max_bases"),
        ("--max-records", "1", "max_records"),
    ] {
        let rank = protein_rank(d, &["--recovery", "balanced", flag, limit]);
        assert_eq!(ids(&d.join("subset.fa")), ["left"]);
        assert!(rank.contains(&format!("2\trep\t303\t8.000000\tfalse\ttrue\t{reason}\t\n")));
    }
}

#[test]
fn recovery_uses_the_longest_original_group_survivor_then_depth_then_fasta_order() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    // Both flanks match, but this six-base insertion shortens the ORF by ten aa.
    let mut premature_stop = coding("GGT", 110);
    premature_stop.insert_str(300, "TAAAAA");
    sequences(
        d,
        &[
            ("rep", "rep", &coding("GCT", 100), 100, "12"),
            ("weak", "rep", &coding("CCC", 110), 110, "8"),
            ("best", "rep", &coding("GGT", 110), 110, "9"),
            ("tie", "rep", &coding("CAG", 110), 110, "9"),
            ("from_rep", "rep", &coding("GCT", 102), 102, "1"),
            ("from_weak", "rep", &coding("CCC", 108), 108, "1"),
            ("deletion", "rep", &coding("GGT", 108), 108, "1"),
            ("wrong_gap", "rep", &premature_stop, 100, "1"),
            ("from_tie", "rep", &coding("CAG", 108), 108, "1"),
            ("other", "other", &"GGT".repeat(100), 0, "8"),
            ("orphan", "other", &coding("GGT", 112), 112, "1"),
        ],
    );
    protein_rank(d, &["--recovery", "balanced"]);
    assert_eq!(
        ids(&d.join("subset.fa")),
        ["rep", "best", "tie", "weak", "other", "deletion"]
    );
}

#[test]
fn recovery_counts_replace_the_low_depth_gate_and_ignore_the_group_peak() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let alt = |aa| coding("GCT", aa).replacen("ATG", "GTG", 1);
    // These insertions exceed the sensitive architecture length tolerance.
    sequences(
        d,
        &[
            ("rep", "rep", &alt(100), 100, "10"),
            ("high", "rep", &alt(130), 130, "10"),
            ("shared", "rep", &alt(131), 131, "10"),
            ("zero", "rep", &alt(132), 132, "0"),
            ("low", "rep", &alt(133), 133, "9.999999"),
        ],
    );
    fs::write(
        d.join("report"),
        "engine\tv3\ngenetic_code\t11\norf_starts\ttable\n",
    )
    .unwrap();
    let run = |mode, extra: &[&str]| {
        let args = [&["--recovery", mode][..], extra].concat();
        let report = &["--assembly-report", "report"];
        let explicit = &["--genetic-code", "11", "--orf-starts", "table"];
        let rank = protein_rank(d, &[&args[..], report].concat());
        assert_eq!(rank, protein_rank(d, &[&args[..], explicit].concat()));
        ids(&d.join("subset.fa"))
    };
    assert_eq!(run("balanced", &[]), ["rep", "low"]);
    assert_eq!(run("sensitive", &[]), ["rep", "high", "shared", "low"]);
    for unique in [0, 1] {
        fs::write(
            d.join("counts"),
            format!(
                "{COUNTS}\
            rep\t303\t1\t1\t100\t{unique}\t100\nhigh\t393\t1\t1\t1\t1\t0\n\
            shared\t396\t1\t1\t1\t0\t1\nzero\t399\t1\t1\t1\t1\t0\nlow\t402\t1\t1\t1\t1\t0\n"
            ),
        )
        .unwrap();
        let args = &["--fragment-counts", "counts"];
        let expected = if unique == 1 {
            vec!["rep", "high", "low"]
        } else {
            vec!["rep"]
        };
        assert_eq!(run("balanced", args), expected);
        assert_eq!(run("sensitive", args), ["rep", "high", "low"]);
    }
}

#[test]
fn sensitive_checks_architecture_without_chaining_and_collapses_proteins_globally() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let padded = |codon, aa, len| {
        let seq = coding(codon, aa);
        format!("{seq}{}", "N".repeat(len - seq.len()))
    };
    // 600/750 nt, 102/153 aa and 306/612 coding bases are exact cutoffs.
    sequences(
        d,
        &[
            ("a", "a", &padded("GCT", 153, 750), 153, "15"),
            ("b", "b", &padded("GGT", 153, 750), 153, "12"),
            ("weaker", "a", &padded("CCC", 102, 600), 102, "1"),
            ("first", "b", &padded("CCT", 102, 600), 102, "2"),
            ("later", "a", &padded("CCG", 102, 612), 102, "2"),
            ("half", "a", &padded("CAG", 102, 612), 102, "1"),
            ("short_nt", "a", &padded("AAA", 102, 599), 102, "1"),
            ("short_aa", "a", &padded("TTC", 101, 600), 101, "1"),
            ("sparse", "a", &padded("GAC", 102, 613), 102, "1"),
            ("original", "original", &coding("AGC", 102), 102, "1"),
            ("duplicate", "a", &padded("AGT", 102, 600), 102, "9"),
        ],
    );
    let original = protein_rank(d, &[]);
    assert_eq!(ids(&d.join("subset.fa")), ["a", "b", "original"]);
    assert_eq!(protein_rank(d, &["--recovery", "balanced"]), original);
    let rank = protein_rank(d, &["--recovery", "sensitive"]);
    assert_eq!(
        ids(&d.join("subset.fa")),
        ["a", "b", "first", "half", "original"]
    );
    assert_eq!(rank.matches("recovered_coding_architecture").count(), 2);
    assert!(rank.lines().all(|row| row.split('\t').count() == 8));
}

#[test]
fn fragment_counts_choose_first_protein_and_gate_additions_against_eligible_peak() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let variant = |n: usize| format!("ATG{}GGT{}TAA", "GCT".repeat(50), "GCT".repeat(n - 52));
    sequences(
        d,
        &[
            ("rep", "rep", &coding("GCT", 100), 100, "12"),
            ("long", "rep", &variant(120), 120, "10"),
            ("part", "rep", &variant(105), 105, "10"),
            ("quarter", "rep", &coding("GGT", 101), 101, "9"),
            ("low", "rep", &coding("CCC", 108), 108, "8"),
            ("shared", "rep", &coding("GAC", 107), 107, "8"),
            ("excluded", "rep", &coding("AGC", 100), 100, "12"),
        ],
    );
    let rows = format!(
        "{COUNTS}\
        excluded\t303\t200\t100\t60\t60\t0\n\
        shared\t324\t222\t10\t9\t0\t9\n\
        low\t327\t300\t10\t2.999999\t1\t2\n\
        quarter\t306\t250\t10\t3\t1\t2\n\
        part\t318\t250\t10\t5\t1\t4\n\
        long\t363\t255\t10\t8\t1\t7\n\
        rep\t303\t200\t10\t12\t1\t11\n"
    );
    assert!(protein_rank(d, &[]).contains("protein_similar\trep\n"));
    fs::write(
        d.join("report"),
        "engine\tv3\ngenetic_code\t1\norf_starts\tatg\n",
    )
    .unwrap();
    // 120^4 * 9 beats 100^4 * 13. A supported length variant survives the
    // longer-denominator LCS test, but an exact substring still collapses.
    for unique in [true, false] {
        let counts = if unique {
            rows.clone()
        } else {
            rows.replace("8\t1\t7", "8\t0\t8")
        };
        let file = fs::File::create(d.join("counts.gz")).unwrap();
        let mut gz = flate2::write::GzEncoder::new(file, flate2::Compression::fast());
        gz.write_all(counts.as_bytes()).unwrap();
        gz.finish().unwrap();
        let rank = protein_rank(d, &["--fragment-counts", "counts.gz"]);
        if unique {
            assert_eq!(ids(&d.join("subset.fa")), ["rep", "long", "quarter"]);
        } else {
            assert_eq!(ids(&d.join("subset.fa")), ["long", "quarter"]);
            assert!(rank.contains("protein_similar\tlong\n"));
        }
        assert!(rank.contains("protein_contained\tlong\n"));
        assert!(rank.contains("member_low_fragment_count\t\n"));
        assert!(rank.contains("member_no_unique_fragments\t\n"));
        assert!(rank.contains("member_same_orf_similar_length\t\n"));
        let inherited = [
            "--fragment-counts",
            "counts.gz",
            "--assembly-report",
            "report",
        ];
        assert_eq!(protein_rank(d, &inherited), rank);
    }
}

#[test]
fn fitted_priority_uses_only_explicit_counts_and_stays_ordered_for_large_finite_counts() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let seq = coding("GCT", 100);
    sequences(
        d,
        &[("a", "a", &seq, 100, "12"), ("b", "b", &seq, 100, "9")],
    );
    fs::write(
        d.join("quant.tsv"),
        format!("{COUNTS}a\t303\t1\t1\t1e308\t1\t0\nb\t303\t1\t1\t1.1e308\t1\t0\n"),
    )
    .unwrap();
    let rank = protein_rank(d, &[]);
    assert_eq!(ids(&d.join("subset.fa")), ["a"]);
    assert!(rank.contains("protein_identical\ta\n"));
    let rank = protein_rank(d, &["--fragment-counts", "quant.tsv"]);
    assert_eq!(ids(&d.join("subset.fa")), ["b"]);
    assert!(rank.contains("protein_identical\tb\n"));
}

#[test]
fn protein_options_require_a_map_and_reject_conflicts_before_writes() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    catalog(d, &[("a", "a", 5, 0, "10")]);
    fs::write(d.join("counts"), format!("{COUNTS}a\t5\t1\t0\t0\t0\t1\n")).unwrap();
    let reject = |args: &[&str]| {
        let out = select(d, args);
        assert_eq!(out.status.code(), Some(2), "{args:?} {out:?}");
        assert!(!d.join("rank.tsv").exists() && !d.join("subset.fa").exists());
    };
    reject(&["--no-protein-filter"]);
    reject(&[CODING, &["--recovery", "unknown"]].concat());
    for flag in [
        &["--protein-filter"][..],
        &["--recovery", "balanced"],
        &["--recovery", "sensitive"],
        &["--genetic-code", "6"],
        &["--orf-starts", "table"],
        &["--assembly-report", "report.tsv"],
        &["--fragment-counts", "counts"],
    ] {
        reject(flag);
        reject(&[LEGACY_CODING, flag].concat());
    }
    for mode in [CODING, EXPLICIT_PROTEIN, LEGACY_CODING] {
        reject(&[mode, &["--require-fragment-support"]].concat());
    }
}

#[test]
fn protein_full_inputs_are_validated_before_writes() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    catalog(d, &[("a", "a", 5, 0, "10"), ("b", "a", 4, 0, "0")]);
    let counts = format!("{COUNTS}a\t5\t1\t0\t0\t0\t1\nb\t4\t1\t1\t1\t1\t0\n");
    let quant = ["--fragment-counts", "counts"];
    let reject = |args: &[&str]| {
        for extra in [&[][..], &["--protein-filter"]] {
            let out = select(d, &[args, extra].concat());
            assert!(!out.status.success(), "{args:?} {extra:?}");
            assert_eq!(fs::read_to_string(d.join("subset.fa")).unwrap(), "old");
            assert_eq!(fs::read_to_string(d.join("rank.tsv")).unwrap(), "old rank");
        }
    };
    fs::write(d.join("subset.fa"), "old").unwrap();
    fs::write(d.join("rank.tsv"), "old rank").unwrap();
    fs::write(d.join("counts"), &counts).unwrap();
    fs::hard_link(d.join("counts"), d.join("alias")).unwrap();
    reject(&[
        "--coding-map",
        "map.tsv",
        "--fragment-counts",
        "counts",
        "--ranking",
        "alias",
    ]);
    fs::hard_link(d.join("subset.fa"), d.join("out_alias")).unwrap();
    for mode in [CODING, EXPLICIT_PROTEIN] {
        let alias = select(d, &[mode, &["--fragment-counts", "out_alias"]].concat());
        assert!(
            !alias.status.success() && String::from_utf8_lossy(&alias.stderr).contains("aliases")
        );
    }
    assert_eq!(fs::read_to_string(d.join("counts")).unwrap(), counts);
    let args = [CODING, &quant].concat();
    let prefix = format!("{COUNTS}a\t5\t1\t0\t0\t0\t1\n");
    for row in [
        "",
        "a\t5\t1\t0\t0\t0\t0",
        "x\t4\t1\t1\t1\t1\t0",
        "b\t5\t1\t1\t1\t1\t0",
        "b\t4\t1\t0\t1\t1",
        "b\t4\tNaN\t1\t1\t1\t0",
        "b\t4\t0\t1\t1\t1\t0",
        "b\t4\t1\t-1\t1\t1\t0",
        "b\t4\t1\t1\tinf\t1\t0",
        "b\t4\t1\t1\t1\t-1\t0",
        "b\t4\t1\t1\t1\t1\tx",
        "b\t4\t1\t1\t1\t0\t0",
        "b\t4\t1\t0\t0\t1\t0",
    ] {
        fs::write(d.join("counts"), format!("{prefix}{row}")).unwrap();
        reject(&args);
    }
    fs::write(d.join("counts"), DEPTH).unwrap();
    reject(&args);
    fs::write(d.join("counts"), &counts).unwrap();
    fs::write(d.join("support.tsv"), counts).unwrap();
    reject(CODING);
    // Check the saved ORF length even for an ineligible member.
    catalog(d, &[("a", "a", 5, 0, "10"), ("b", "a", 4, 1, "0")]);
    reject(&args);
}
