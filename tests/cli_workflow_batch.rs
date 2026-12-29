//! Local batches, replay and common-catalog quantification.
mod workflow_support;

use serde_json::json;
use std::fs;
use workflow_support::*;

#[test]
fn batch_failure_repair_validation_replay_and_escaping() {
    let tmp = fixture();
    let d = tmp.path();
    let mut m = data(d, "a.json");
    m["sample"] = json!("<script>&'\"");
    write(d, "a.json", m);
    let args = ["--manifest", "missing.json", "--manifest", "a.json"];
    let err = batch(d, &args, false);
    assert!(err.contains("1 of 2"));
    let status = data(d, "batch/status.json");
    assert_eq!(status[0]["state"], "failed");
    assert_eq!(status[1]["state"], "completed");
    let report = get(d, "batch/report.html");
    for field in [
        "&lt;script&gt;&amp;&#39;&quot;",
        "missing.json",
        "before",
        "after",
        "Marker completeness",
        "peak_rss_bytes",
        "Abundance distribution",
    ] {
        assert!(report.contains(field), "{field}");
    }
    assert!(!report.contains("<script>"));
    let resume = [
        "--manifest",
        "missing.json",
        "--manifest",
        "a.json",
        "--resume",
    ];
    fs::copy(d.join("b.json"), d.join("missing.json")).unwrap();
    batch(d, &resume, true);
    assert_eq!(data(d, "batch/status.json")[1]["state"], "verified");
    let plan = data(d, "batch/0002.replay.json");
    assert_eq!(plan["job"]["provenance"]["manifest"]["taxid"], 42);
    assert_eq!(plan["job"]["inputs_sha256"].as_object().unwrap().len(), 2);
    cli(
        d,
        &[
            "replay",
            "--manifest",
            "batch/0002.replay.json",
            "-o",
            "again",
        ],
        true,
    );
    assert_eq!(
        get(d, "batch/0002/assembly/full.fa"),
        get(d, "again/assembly/full.fa")
    );
    fs::write(d.join("a.fq"), "changed").unwrap();
    assert!(batch(d, &resume, false).contains("stale"));
    assert_eq!(data(d, "batch/status.json")[0]["state"], "verified");
    cli(
        d,
        &[
            "replay",
            "--manifest",
            "batch/0002.replay.json",
            "-o",
            "stale",
        ],
        false,
    );
    assert!(!d.join("stale").exists());
    assert!(batch(d, &["--manifest", "missing.json", "--resume"], false).contains("stale batch"));
}

#[test]
fn interrupted_stages_and_damaged_outputs() {
    let tmp = fixture();
    let d = tmp.path();
    batch(d, &["--manifest", "a.json"], true);
    let original = get(d, "batch/0001/assembly/stage.json");
    for f in ["batch/0001/summary.json", "batch/0001.replay.json"] {
        fs::remove_file(d.join(f)).unwrap()
    }
    fs::remove_dir_all(d.join("batch/0001/markers")).unwrap();
    batch(d, &["--manifest", "a.json", "--resume"], true);
    assert_eq!(data(d, "batch/status.json")[0]["state"], "resumed");
    assert_eq!(original, get(d, "batch/0001/assembly/stage.json"));
    fs::write(d.join("batch/0001/assembly/full.fa"), ">changed\nACTG\n").unwrap();
    assert!(batch(d, &["--manifest", "a.json", "--resume"], false).contains("checkpoint"));
    cli(
        d,
        &["products", "--sample", "batch/0001", "-o", "bad"],
        false,
    );
    assert!(!d.join("bad").exists());
}

#[test]
fn replay_binds_taxonomy_and_does_not_replace_unrelated_files() {
    let tmp = fixture();
    let d = tmp.path();
    fs::write(
        d.join("nodes.dmp"),
        "1|1|no rank||0|0|1|0|\n2759|1|domain||0|0|1|0|\n42|2759|species||0|0|0|1|\n",
    )
    .unwrap();
    fs::write(d.join("names.dmp"), "42|Demo plant||scientific name|\n").unwrap();
    let args = [
        "run",
        "--manifest",
        "a.json",
        "--taxdump",
        ".",
        "-t",
        "1",
        "-o",
        "local",
    ];
    cli(d, &args, true);
    let replay = [
        "replay",
        "--manifest",
        "local/0001.replay.json",
        "-o",
        "again",
    ];
    cli(d, &replay, true);
    let mut resume = args.to_vec();
    resume.push("--resume");
    fs::write(d.join("local/report.html"), "other content").unwrap();
    cli(d, &resume, false);
    assert_eq!(get(d, "local/report.html"), "other content");
    fs::write(d.join("names.dmp"), "42|Another name||scientific name|\n").unwrap();
    let mut stale = replay;
    stale[4] = "stale";
    assert!(cli(d, &stale, false).contains("stale replay field"));
    assert!(!d.join("stale").exists());
    let mut edited = data(d, "local/0001.replay.json");
    edited["job"]["options"]["threads"] = json!(3);
    write(d, "edited.json", edited);
    assert!(cli(
        d,
        &["replay", "--manifest", "edited.json", "-o", "bad"],
        false
    )
    .contains("checksum"));
}

#[test]
fn matrix_is_catalog_aligned_and_length_adjusted() {
    let tmp = fixture();
    let d = tmp.path();
    let args = [
        "quant",
        "--transcripts",
        "catalog.fa",
        "--taxid",
        "42",
        "--manifest",
        "b.json",
        "--manifest",
        "a.json",
        "--condition",
        "x",
        "--condition",
        "y",
        "-o",
        "fit",
    ];
    cli(d, &args, true);
    let record = data(d, "fit/quant.json");
    assert_eq!(record["taxid"], 42);
    assert_eq!(record["samples"][0]["sample"], "b");
    assert_eq!(record["samples"][1]["condition"], "y");
    assert_eq!(record["samples"][1]["file"], "0002.tsv");
    assert_eq!(
        record["samples"][0]["runs"][0]["replay_sha256"]
            .as_str()
            .unwrap()
            .len(),
        64
    );
    let mut columns = vec![];
    for mat in [
        "counts",
        "integer_counts",
        "tpm",
        "effective_length",
        "length_scaled",
        "length_scaled_integer",
    ] {
        let t = get(d, &format!("fit/{mat}.tsv"));
        let mut lines = t.lines();
        assert_eq!(lines.next(), Some("transcript\tb\ta"));
        let mut vals = vec![];
        for tx in ["t2", "t1"] {
            let row: Vec<_> = lines.next().unwrap().split('\t').collect();
            assert_eq!(row[0], tx);
            if mat.contains("integer") {
                row[1].parse::<u64>().unwrap();
            }
            vals.push(row[1].parse::<f64>().unwrap());
        }
        assert!(lines.next().is_none());
        columns.push(vals);
    }
    assert_eq!(columns[2].iter().sum::<f64>(), 1e6);
    assert!(columns[3][0] > 0. && columns[0][0] > 0.);
    assert_eq!(columns[0], columns[4]);
    assert!(get(d, "fit/samples.tsv").contains("b\t42\tx\t"));
    cli(d, &args, false);
    let mut bad = args;
    bad[14] = "reject";
    sample(d, "b", 41, "b.fq");
    assert!(cli(d, &bad, false).contains("mixed species"));
    sample(d, "b", 42, "a.fq");
    assert!(cli(d, &bad, false).contains("duplicate read"));
    sample(d, "b", 42, "absent.fq");
    cli(d, &bad, false);
    sample(d, "b", 42, "b.fq");
    fs::write(d.join("catalog.fa"), ">tx\nACG\n>tx\nCGT\n").unwrap();
    assert!(cli(d, &bad, false).contains("duplicate"));
    assert!(!d.join("reject").exists());
}

#[test]
fn reserved_taxdump_paths_are_protected_before_batch_creation() {
    let tmp = fixture();
    let d = tmp.path();
    fs::create_dir(d.join("tax")).unwrap();
    fs::write(
        d.join("tax/nodes.dmp"),
        "1|1|no rank||0|0|1|0|\n2759|1|domain||0|0|1|0|\n42|2759|species||0|0|0|1|\n",
    )
    .unwrap();
    fs::write(d.join("tax/names.dmp"), "42|Demo plant||scientific name|\n").unwrap();
    let paths = [
        "tax/merged.dmp",
        "tax/../tax/merged.dmp",
        #[cfg(unix)]
        "alias/merged.dmp",
    ];
    #[cfg(unix)]
    std::os::unix::fs::symlink("tax", d.join("alias")).unwrap();
    for path in paths {
        cli(
            d,
            &[
                "run",
                "--manifest",
                "a.json",
                "--taxdump",
                "tax",
                "-o",
                path,
            ],
            false,
        );
        assert!(!d.join("tax/merged.dmp").exists());
    }
}

#[test]
fn checkpoint_never_overwrites_later_inputs_or_lookalike_reports() {
    for (path, bytes) in [
        ("status.json", "[]"),
        (
            "report.html",
            "<!doctype html><html lang=en><meta charset=utf-8><title>MinTx batch</title>\nother",
        ),
    ] {
        for local in [true, false] {
            let tmp = fixture();
            let d = tmp.path();
            let args = ["--manifest", "a.json", "--manifest", "b.json"];
            batch(d, &args, true);
            let name = format!("batch/{path}");
            fs::write(d.join(&name), bytes).unwrap();
            if local {
                sample(d, "b", 42, &name);
            }
            let mut resume = args.to_vec();
            resume.push("--resume");
            batch(d, &resume, false);
            assert_eq!(get(d, &name), bytes);
        }
    }
    let tmp = fixture();
    let d = tmp.path();
    sample(d, "b", 42, "batch/status.json");
    batch(d, &["--manifest", "a.json", "--manifest", "b.json"], false);
    assert!(!d.join("batch/status.json").exists());
}

#[test]
fn cache_creation_cannot_take_batch_or_reserved_paths() {
    let tmp = fixture();
    let d = tmp.path();
    write(
        d,
        "selected.json",
        json!([
            {"run":"ERR123456","taxid":42,"layout":"SE"},
            {"run":"ERR123457","taxid":42,"layout":"SE","left":d.join("a.fq")}
        ]),
    );
    let err = batch(
        d,
        &[
            "--selection",
            "selected.json",
            "--sra-cache",
            "batch/report.html",
        ],
        false,
    );
    assert!(err.contains("overlaps batch input"), "{err}");
    let status = data(d, "batch/status.json");
    assert_eq!(status[0]["state"], "failed");
    assert_eq!(status[1]["state"], "completed");
    assert!(d.join("batch/report.html").is_file());

    let err = cli(
        d,
        &[
            "run",
            "--selection",
            "selected.json",
            "--sra-cache",
            "merged.dmp/../cache",
            "--taxdump",
            ".",
            "-o",
            "second",
        ],
        false,
    );
    assert!(err.contains("overlaps batch input"), "{err}");
    assert!(!d.join("merged.dmp").exists());
    assert!(!d.join("cache").exists());
}

#[test]
fn input_aliases_to_owned_checkpoints_are_preserved() {
    let tmp = fixture();
    let d = tmp.path();
    let args = ["--manifest", "a.json", "--manifest", "b.json"];
    batch(d, &args, true);
    let before = get(d, "batch/status.json");
    let alias = d.join("outside");
    fs::hard_link(d.join("batch/status.json"), &alias).unwrap();
    sample(d, "b", 42, "outside");
    let mut resume = args.to_vec();
    resume.push("--resume");
    let err = batch(d, &resume, false);
    assert!(err.contains("aliases batch input"), "{err}");
    assert!(same_file::is_same_file(alias, d.join("batch/status.json")).unwrap());
    assert_eq!(get(d, "batch/status.json"), before);
}

#[test]
fn review_invalid_selection_is_per_item_on_run_and_resume() {
    let tmp = fixture();
    let d = tmp.path();
    write(
        d,
        "selection.json",
        json!([
            {"run":"ERR123451","taxid":42,"layout":"PE","left":d.join("b.fq")},
            {"run":"ERR123452","taxid":0,"layout":"SE"},
            {"run":"bad","taxid":42,"layout":"SE"},
            {"run":"ERR123453","taxid":42,"layout":"invalid"},
            {"run":"ERR123454","taxid":42,"layout":"SE","left":d.join("a.fq")}
        ]),
    );
    let mut args = vec!["--selection", "selection.json"];
    for expected in ["completed", "verified"] {
        let err = batch(d, &args, false);
        assert!(err.contains("4 of 5"), "{err}");
        let status = data(d, "batch/status.json");
        for i in 0..4 {
            assert_eq!(status[i]["state"], "failed");
            assert!(status[i]["error"].is_string());
        }
        assert_eq!(status[4]["state"], expected);
        let report = get(d, "batch/report.html");
        assert!(report.contains("ERR123451") && report.contains("ERR123454"));
        args.push("--resume");
    }
}

#[cfg(unix)]
#[test]
fn review_missing_lineage_index_under_symlink_is_reserved() {
    let tmp = fixture();
    let d = tmp.path();
    fs::create_dir(d.join("db")).unwrap();
    let cache = "external/mintx-completeness-v2";
    fs::create_dir_all(d.join(cache)).unwrap();
    std::os::unix::fs::symlink("../external", d.join("db/completeness")).unwrap();
    let path = format!("{cache}/toy_odb12.idx");
    let args = [
        "run",
        "--manifest",
        "a.json",
        "--organism",
        "eukaryote",
        "--genetic-code",
        "1",
        "--db-dir",
        "db",
        "--lineage",
        "toy_odb12",
        "-o",
        &path,
    ];
    let err = cli(d, &args, false);
    assert!(!d.join(&path).exists(), "{err}");
}

#[test]
fn unsafe_network_paths_are_job_errors() {
    let tmp = fixture();
    let d = tmp.path();
    sample(d, "a", 42, r"\\server\share\file.fq");
    let err = batch(d, &["--manifest", "a.json", "--manifest", "b.json"], false);
    assert!(
        err.contains("network paths") && err.contains("1 of 2"),
        "{err}"
    );
    assert_eq!(data(d, "batch/status.json")[1]["state"], "completed");
}

#[test]
fn stale_replay_with_identical_replacement_does_not_publish() {
    let tmp = fixture();
    let d = tmp.path();
    batch(d, &["--manifest", "a.json"], true);
    fs::copy(d.join("a.fq"), d.join("copy")).unwrap();
    fs::rename(d.join("copy"), d.join("a.fq")).unwrap();
    let err = cli(
        d,
        &[
            "replay",
            "--manifest",
            "batch/0001.replay.json",
            "-o",
            "repeat",
        ],
        false,
    );
    assert!(!d.join("repeat").exists(), "{err}");
}

#[test]
fn changed_status_cannot_hide_a_failed_job_in_a_new_report() {
    let tmp = fixture();
    let d = tmp.path();
    batch(
        d,
        &["--manifest", "a.json", "--manifest", "missing.json"],
        false,
    );
    let mut status = data(d, "batch/status.json");
    status.as_array_mut().unwrap().pop();
    write(d, "batch/status.json", status);
    let err = cli(d, &["report", "--batch", "batch", "-o", "changed"], false);
    assert!(err.contains("status"), "{err}");
    assert!(!d.join("changed").exists());
}

#[test]
fn malformed_fields_do_not_redefine_a_run_or_block_the_next_job() {
    let tmp = fixture();
    let d = tmp.path();
    let left = serde_json::to_string(&d.join("a.fq")).unwrap();
    let invalid = format!(
        r#"[{{"run":"ERR1","taxid":42,"taxid":43,"layout":"SE","left":{left}}},
        ["ERR2",42,"SE",{left},null,123],
        {{"run":"ERR3","taxid":42,"layout":"SE","left":{left},"bases":0}},
        {{"run":"ERR4","taxid":42,"layout":"SE","left":{left}}}]"#
    );
    fs::write(d.join("select.json"), invalid).unwrap();
    let err = batch(d, &["--selection", "select.json"], false);
    assert!(
        err.contains("3 of 4") && err.contains("duplicate selection field"),
        "{err}"
    );
    assert_eq!(data(d, "batch/status.json")[3]["state"], "completed");
}

#[test]
fn quant_requires_one_column_per_distinct_sample_and_design_label() {
    let tmp = fixture();
    let d = tmp.path();
    let mut args = vec![
        "quant",
        "--transcripts",
        "catalog.fa",
        "--taxid",
        "42",
        "--manifest",
        "a.json",
        "--manifest",
        "b.json",
        "-o",
        "matrices",
    ];
    let mut b = data(d, "b.json");
    b["sample"] = json!("a");
    write(d, "b.json", b);
    assert!(cli(d, &args, false).contains("duplicate"));
    sample(d, "b", 42, "b.fq");
    args.extend(["--condition", "one"]);
    assert!(cli(d, &args, false).contains("condition"));
    args.extend(["--condition", "two\tcolumns"]);
    assert!(cli(d, &args, false).contains("label"));
    assert!(!d.join("matrices").exists());
}

#[test]
fn a_duplicate_input_fails_in_place_without_blocking_later_jobs() {
    let tmp = fixture();
    let d = tmp.path();
    let mut args = vec![
        "--manifest",
        "a.json",
        "--manifest",
        "./a.json",
        "--manifest",
        "b.json",
    ];
    for state in ["completed", "verified"] {
        assert!(batch(d, &args, false).contains("duplicate manifest"));
        let report = data(d, "batch/status.json");
        assert_eq!(report[0]["state"], state);
        assert_eq!(report[1]["state"], "failed");
        assert_eq!(report[2]["state"], state);
        args.push("--resume");
    }
}

#[test]
fn report_rejects_a_replaced_summary() {
    let tmp = fixture();
    let d = tmp.path();
    batch(d, &["--manifest", "a.json"], true);
    let path = "batch/0001/summary.json";
    let mut changed = data(d, path);
    changed["assembly"]["report"]["output_records"] = json!(9001);
    write(d, path, changed);
    let error = cli(d, &["report", "--batch", "batch", "-o", "new"], false);
    assert!(error.contains("changed batch summary"), "{error}");
    assert!(!d.join("new").exists());
}
