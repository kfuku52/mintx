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

#[test]
fn adjacent_se_mates_across_libraries() {
    use catalog::*;
    for (left, right) in [("/1", "/2"), (" 2:N:0:AC", " 1:N:0:AC")] {
        for capped in [false, true] {
            let t = mixed();
            let d = t.path();
            let mut plan = data(d, "plan.json");
            let template = sequence();
            let record = |label, offset| {
                format!(
                    "@spot{label}\n{}\n+\n{}\n",
                    &template[offset..offset + 100],
                    "I".repeat(100)
                )
            };
            let mut first = get(d, "a.fq") + &record(left, 0);
            let second = record(right, 100) + &get(d, "root.fq");
            let mut leaf = library("leaf", "leaf", "SE", json!([se_run("a.fq")]));
            if capped {
                leaf["input_bases"] = json!(100 * first.lines().count() / 4);
                first += &record(left, 200).replace("@spot", "@tail");
            }
            fs::write(d.join("a.fq"), first).unwrap();
            fs::write(d.join("root.fq"), &second).unwrap();
            plan["libraries"] = json!([leaf, plan["libraries"][2]]);
            write(d, "plan.json", plan);
            let err = run(d, &[], false);
            assert!(err.contains("paired FASTQ"), "{err}");
            assert!(!d.join("out").exists());
            fs::write(d.join("root.fq"), second.replace("@spot", "@other")).unwrap();
            run(d, &["--quant"], true);
        }
    }
}

#[cfg(unix)]
#[test]
fn interrupted_ddbj_repair_cannot_revive_legacy_receipt() {
    use catalog::*;
    use sha2::{Digest, Sha256};
    use std::os::unix::fs::DirBuilderExt;
    let tmp = public();
    let d = tmp.path();
    mock(d);
    let dir = d.join(DDBJ);
    fs::DirBuilder::new()
        .recursive(true)
        .mode(0o700)
        .create(&dir)
        .unwrap();
    let payload = format!("{RUN}.fastq.bz2");
    let bytes = fs::read(d.join("reads.bz2")).unwrap();
    let marker = "fastq.verified.json";
    write(
        &dir,
        marker,
        json!([[
            payload,
            bytes.len(),
            format!("{:x}", Sha256::digest(&bytes))
        ]]),
    );
    let taxon = json!({"run_accession":RUN,"tax_id":42,"geneticCode":1});
    write(&dir, "ena-taxonomy.json", taxon.clone());
    let legacy = get(&dir, marker);
    fs::write(dir.join(&payload), &bytes).unwrap();
    fs::remove_file(dir.join(&payload)).unwrap();

    let mut offer = fresh_ena(d);
    fs::remove_file(d.join(format!("cache/ena/{RUN}/{RUN}.fastq.gz"))).unwrap();
    offer[0]["sample_accession"] = json!("SAMD7");
    write(d, "offer", offer);
    write(d, "inject", json!({"run_accession":RUN,"tax_id":43}));
    let err = run(d, DOWNLOAD, false);
    assert!(err.contains("workflow-taxon.json"), "{err}");
    assert_eq!(get(d, "transfers"), "full\n");
    assert_eq!(get(&dir, marker), legacy);
    assert_eq!(data(&dir, "ena-taxonomy.json"), taxon);
    assert!(!dir.join(&payload).exists());
    assert!(!d.join("out").exists());
    fs::remove_file(d.join(format!("cache/ena/{RUN}/workflow-taxon.json"))).unwrap();
    fs::remove_file(d.join("inject")).unwrap();

    let requests = get(d, "requests");
    let mut plan = data(d, "plan.json");
    let peer = "ERR123456";
    ena(d, peer);
    let report = format!("cache/ena/{peer}/filereport.json");
    let mut row = data(d, &report);
    row[0]["secondary_sample_accession"] = json!("SAMD8");
    write(d, &report, row.clone());
    plan["libraries"][2]["runs"]
        .as_array_mut()
        .unwrap()
        .push(json!({"id":peer,"taxid":42,"source":"accession"}));
    write(d, "plan.json", plan);
    run(d, CACHE, false);
    assert!(!d.join("out").exists());
    assert_eq!(get(d, "requests"), requests);
    assert!(run(d, DOWNLOAD, false).contains("sample_accession"));
    assert_eq!(get(&dir, marker), legacy);
    row[0]["secondary_sample_accession"] = json!("SAMD7");
    write(d, &report, row);
    run(d, DOWNLOAD, true);
    assert_eq!(
        data(&dir, "workflow-identity.json")["sample_accession"],
        "SAMD7"
    );
    assert_eq!(fs::read(dir.join(&payload)).unwrap(), bytes);
    run(d, RESUME, true);
    fs::remove_file(dir.join(&payload)).unwrap();
    products(d, "models", true);
}

#[cfg(unix)]
mod catalog_acquisition {
    use super::*;
    use catalog::*;
    use sha2::{Digest, Sha256};

    #[test]
    fn repair_keeps_ena_run_evidence_when_code_is_ambiguous() {
        interrupted_repair(false);
    }

    #[test]
    fn repair_keeps_ena_run_evidence_when_tax_id_is_missing() {
        interrupted_repair(true);
    }

    fn interrupted_repair(missing_id: bool) {
        let t = public();
        let d = t.path();
        mock(d);
        let dir = d.join(DDBJ);
        let report = |id| json!([{"run_accession":RUN,"tax_id":42,"sample_accession":id}]);
        let mut expected =
            json!({"run_accession":RUN,"library_layout":"SINGLE","sample_accession":"SAMD7"});
        if missing_id {
            write(d, "taxon", json!([expected]));
            assert!(run(d, DOWNLOAD, false).contains("missing provider TaxID"));
            assert!(!get(d, "requests").contains("/tax-id/"));
        } else {
            expected["tax_id"] = json!(42);
            write(d, "taxon", report("SAMD7"));
            fs::write(
                d.join("code"),
                r#"{"taxId":42,"geneticCode":6,"geneticCode":1}"#,
            )
            .unwrap();
            assert!(run(d, DOWNLOAD, false).contains("duplicate provider field"));
            fs::remove_file(d.join("code")).unwrap();
        }
        let marker = get(&dir, "fastq.verified.json");
        let identity = || get(&dir, "workflow-identity.json");
        expected["experiment_accession"] = json!("DRX014496");
        let pin = identity();
        assert_eq!(pin, expected.to_string());
        write(d, "taxon", report("SAMD8"));
        assert!(run(d, DOWNLOAD, false).contains("sample_accession"));
        assert_eq!(identity(), pin);
        assert!(!dir.join("workflow-taxon.json").exists());
        assert!(!dir.join("ena-taxonomy.json").exists());
        assert!(!d.join("out").exists());
        let requests = get(d, "requests");
        assert!(run(d, CACHE, false).contains("missing provider TaxID"));
        assert_eq!(requests, get(d, "requests"));
        write(d, "taxon", report("SAMD7"));
        run(d, DOWNLOAD, true);
        assert_eq!(get(&dir, "fastq.verified.json"), marker);
        expected["tax_id"] = json!(42);
        assert_eq!(identity(), expected.to_string());
        assert_eq!(get(d, "transfers"), "full\n");
        let requests = get(d, "requests");
        run(d, RESUME, true);
        fs::remove_file(dir.join(format!("{RUN}.fastq.bz2"))).unwrap();
        products(d, "repaired", true);
        assert_eq!(get(d, "requests"), requests);
    }

    #[test]
    fn catalog_checks_optional_platform_on_offline_hits() {
        let t = public();
        let d = t.path();
        mock(d);
        ena(d, RUN);
        let mut row = data(d, REPORT);
        for platform in ["OXFORD_NANOPORE", "pacbio_smrt"] {
            row[0]["instrument_platform"] = json!(platform);
            write(d, REPORT, row.clone());
            for args in [CACHE, DOWNLOAD] {
                assert!(run(d, args, false).contains("instrument_platform"));
                assert!(!d.join("out").exists());
                assert_eq!(data(d, REPORT), row);
            }
        }
        row[0]["instrument_platform"] = json!("illumina");
        write(d, REPORT, row);
        // Two technical runs need not use the same short-read platform.
        let peer = "ERR123456";
        ena(d, peer);
        let report = format!("cache/ena/{peer}/filereport.json");
        let mut row = data(d, &report);
        row[0]["instrument_platform"] = json!("DNBSEQ");
        write(d, &report, row);
        let mut plan = data(d, "plan.json");
        plan["libraries"][2]["runs"]
            .as_array_mut()
            .unwrap()
            .push(json!({"id":peer,"source":"accession","taxid":42}));
        write(d, "plan.json", plan);
        run(d, CACHE, true);
        run(d, RESUME, true);
        assert!(!d.join("requests").exists());
    }

    #[test]
    fn catalog_requests_platform_on_discovery_and_repair() {
        let t = public();
        let d = t.path();
        mock(d);
        let mut offer = inventory(false);
        offer[0]["instrument_platform"] = json!("PACBIO_SMRT");
        write(d, "offer", offer);
        assert!(run(d, DOWNLOAD, false).contains("instrument_platform"));
        assert!(!d.join("transfers").exists());
        assert!(!d.join(REPORT).exists());
        fs::remove_file(d.join("offer")).unwrap();
        let report = |platform| {
            json!([{"run_accession":RUN,"tax_id":42,
            "instrument_platform":platform}])
        };
        write(d, "taxon", report("OXFORD_NANOPORE"));
        assert!(run(d, DOWNLOAD, false).contains("instrument_platform"));
        let dir = d.join(DDBJ);
        assert!(!dir.join("workflow-taxon.json").exists());
        assert!(!d.join("out").exists());
        write(d, "taxon", report("dnbseq"));
        run(d, DOWNLOAD, true);
        assert_eq!(get(d, "transfers"), "full\n");
        let calls = get(d, "requests");
        for url in calls.lines().filter(|s| s.contains("filereport")) {
            assert!(url.contains(",instrument_platform"), "{url}");
        }
        let mut record = data(&dir, "workflow-identity.json");
        assert_eq!(record["instrument_platform"], "DNBSEQ");
        fs::remove_file(dir.join(format!("{RUN}.fastq.bz2"))).unwrap();
        products(d, "accepted", true);
        record["instrument_platform"] = json!("PACBIO_SMRT");
        write(&dir, "workflow-identity.json", record);
        assert!(fallback(d, "out", "rejected", false).contains("instrument_platform"));
        assert!(!d.join("rejected").exists());
        assert_eq!(get(d, "requests"), calls);
    }

    fn ncbi(d: &std::path::Path) {
        build_vdb(d);
        archive_pair(d);
        fs::remove_file(d.join("entry")).unwrap();
        let mut plan = data(d, "plan.json");
        plan["libraries"][2]["layout"] = json!("PE");
        write(d, "plan.json", plan);
        let mut file = ncbi_file();
        file["taxid"] = json!("42");
        write(
            d,
            "locate",
            json!({"result":[{"bundle":RUN,"status":200,"files":[file]}]}),
        );
        let wrapper = get(d, "no-network").replace(
            "case \"$url\" in",
            r#"case "$url" in
  https://a.ncbi.nlm.nih.gov/DRR016127)
    echo full >> transfers
    printf 'abcdef' ;;"#,
        );
        fs::write(d.join("no-network"), wrapper).unwrap();
    }

    fn interrupted_taxon(archive: bool) {
        let t = public();
        let d = t.path();
        mock(d);
        let (dir, marker, payload) = if archive {
            ncbi(d);
            (
                d.join("cache").join(RUN),
                "DRR016127.sra.verified",
                "DRR016127.sra",
            )
        } else {
            let mut entry = data(d, "entry");
            entry["taxId"] = json!(42);
            entry["library_strategy"] = json!("RNA-Seq");
            entry["library_source"] = json!("transcriptomic");
            entry["secondary_sample_accession"] = json!("samd7");
            write(d, "entry", entry);
            (d.join(DDBJ), "fastq.verified.json", "DRR016127.fastq.bz2")
        };
        let err = run(d, DOWNLOAD, false);
        assert!(err.contains("missing provider TaxID"), "{err}");
        let receipt = get(&dir, marker);
        let identity = "workflow-identity.json";
        let pin = get(&dir, identity);
        let requests = get(d, "requests");
        assert!(run(d, CACHE, false).contains("missing provider TaxID"));
        let original = data(d, "plan.json");
        let mut other = original.clone();
        other["taxid"] = json!(43);
        for library in other["libraries"].as_array_mut().unwrap() {
            library["taxid"] = json!(43);
            for run in library["runs"].as_array_mut().unwrap() {
                run["taxid"] = json!(43);
            }
        }
        write(d, "plan.json", other);
        write(d, "taxon", json!([{"run_accession":RUN,"tax_id":43}]));
        let err = run(d, DOWNLOAD, false);
        assert!(err.contains("provider TaxID 42"), "{err}");
        assert!(run(d, CACHE, false).contains("provider TaxID 42"));
        assert_eq!(get(d, "requests"), requests);
        assert!(!d.join("out").exists());
        assert!(!dir.join("workflow-taxon.json").exists());
        assert_eq!(get(&dir, marker), receipt);
        assert_eq!(get(&dir, identity), pin);
        let evidence = data(&dir, identity);
        assert_eq!(evidence["tax_id"], 42);
        if !archive {
            assert_eq!(evidence["sample_accession"], "SAMD7");
            assert_eq!(evidence["library_strategy"], "RNA-SEQ");
            assert_eq!(evidence["library_source"], "TRANSCRIPTOMIC");
        }

        write(d, "plan.json", original);
        assert!(run(d, DOWNLOAD, false).contains("provider TaxID 43"));
        assert!(!dir.join("workflow-taxon.json").exists());
        assert_eq!(get(&dir, identity), pin);
        write(d, "taxon", json!([{"run_accession":RUN,"tax_id":42}]));
        run(d, DOWNLOAD, true);
        assert_eq!(data(&dir, "workflow-taxon.json")["tax_id"], 42);
        assert_eq!(get(&dir, marker), receipt);
        assert_eq!(get(&dir, identity), pin);
        let requests = get(d, "requests");
        run(d, RESUME, true);
        fs::remove_file(dir.join(payload)).unwrap();
        products(d, "models", true);
        let mut changed = evidence;
        changed["tax_id"] = json!(43);
        write(&dir, identity, changed);
        products(d, "stale", false);
        assert_eq!(get(d, "requests"), requests);
        assert_eq!(get(d, "transfers"), "full\n");
    }

    #[test]
    fn interrupted_ddbj_taxon() {
        interrupted_taxon(false);
    }

    #[test]
    fn interrupted_ncbi_taxon() {
        interrupted_taxon(true);
    }

    fn replace_decoder(public_archive: bool) {
        let t = public();
        let d = t.path();
        mock(d);
        if public_archive {
            ncbi(d);
        } else {
            build_vdb(d);
            archive_pair(d);
            let mut plan = data(d, "plan.json");
            plan["libraries"][1] = archive(d, "flower");
            write(d, "plan.json", plan);
        }
        write(d, "taxon", json!([{"run_accession":RUN,"tax_id":42}]));
        let image = d.join("test-vdb");
        let replacement = d.join("replacement");
        let source = d.join("alternate.c");
        fs::write(
            &source,
            fs::read_to_string("tests/fixtures/vdb.c").unwrap() + "\nint alternate = 1;\n",
        )
        .unwrap();
        fs::rename(&image, &replacement).unwrap();
        compile_vdb(d, &source);
        let digest = |p| format!("{:x}", Sha256::digest(fs::read(p).unwrap()));
        let expected = digest(&replacement);
        assert_ne!(digest(&image), expected);
        let request = if public_archive {
            "/bin/cat locate"
        } else {
            "/bin/cat entry"
        };
        let wrapper = get(d, "no-network").replace(
            request,
            &format!("if [ -f replacement ]; then /bin/mv replacement test-vdb; fi\n    {request}"),
        );
        fs::write(d.join("no-network"), wrapper).unwrap();
        let err = run(d, DOWNLOAD, false);
        assert!(err.contains("test-vdb"), "{err}");
        assert_eq!(digest(&image), expected);
        assert!(!d.join("out").exists());
        run(d, DOWNLOAD, true);
        let saved = data(d, "out/run.json");
        assert_eq!(
            saved["vdb"]["library_path"],
            json!(image.canonicalize().unwrap())
        );
        assert_eq!(saved["input_sha256"][image.to_str().unwrap()], expected);
        let calls = get(d, "requests");
        run(d, RESUME, true);
        products(d, "models", true);
        assert_eq!(get(d, "requests"), calls);
        assert_eq!(get(d, "transfers"), "full\n");
    }

    #[test]
    fn decoder_replaced_during_acquisition() {
        replace_decoder(false);
    }

    #[test]
    fn decoder_replaced_while_discovering_public_archive() {
        replace_decoder(true);
    }

    #[test]
    fn scratch_alias_rejected_before_provider_work() {
        use std::os::unix::fs::symlink;
        let t = public();
        let d = t.path();
        mock(d);
        build_vdb(d);
        write(d, "taxon", json!([{"run_accession":RUN,"tax_id":42}]));
        fs::create_dir(d.join("cache")).unwrap();
        symlink("cache", d.join("scratch")).unwrap();
        let args = [
            "--sra-cache",
            "cache",
            "--download",
            "--scratch-dir",
            "scratch",
        ];
        let err = run(d, &args, false);
        assert!(err.contains("overlaps"), "{err}");
        assert!(!d.join("requests").exists());
        assert!(!d.join("out").exists());
        assert_eq!(fs::read_dir(d.join("cache")).unwrap().count(), 0);

        fs::remove_file(d.join("scratch")).unwrap();
        fs::create_dir(d.join("spill")).unwrap();
        symlink("spill", d.join("scratch")).unwrap();
        let mut nested = vec!["coassemble", "--plan", "plan.json", "-o", "spill/out"];
        nested.extend(args);
        assert!(cli(d, &nested, false).contains("overlaps"));
        assert!(!d.join("requests").exists());
        assert!(!d.join("spill/out").exists());
        run(d, &args, true);
        let saved = data(d, "out/run.json");
        assert_eq!(
            saved["scratch_path"],
            json!(d.join("spill").canonicalize().unwrap())
        );
        assert!(saved.get("vdb").is_none());
        fs::remove_file(d.join("test-vdb")).unwrap();
        let calls = get(d, "requests");
        let mut resume = args.to_vec();
        resume.push("--resume");
        run(d, &resume, true);
        assert_eq!(calls, get(d, "requests"));
    }
}

#[cfg(unix)]
#[test]
fn ordinary_fallback_checks_each_surviving_archive_after_partial_retirement() {
    use catalog::*;
    use std::os::unix::fs::symlink;
    let tmp = fixture();
    let d = tmp.path();
    build_vdb(d);
    let bases = archive_pair(d);
    fs::write(d.join("inserts"), "mixed").unwrap();
    symlink("inserts", d.join("reads.sralite")).unwrap();
    fs::write(d.join("peer.sra"), "mixed").unwrap();
    fs::write(d.join("long.sra"), "long").unwrap();
    write(
        d,
        "hybrid.json",
        json!({"sample":"both","library_type":"bulk-rna","taxid":42,
        "short":{"library":"S","layout":"PE","runs":[{"id":"A","left":"peer.sra"},{"id":"B","left":"reads.sralite"}]},
        "long":{"library":"L","platform":"ont-drna","runs":[{"id":"C","path":"long.sra"}]}}),
    );
    batch(d, &["--manifest", "hybrid.json", "-l", "75"], true);
    let root = "batch/0001";
    fs::remove_file(d.join("peer.sra")).unwrap();
    fs::remove_file(d.join("reads.sralite")).unwrap();
    let other_decoder = || {
        std::process::Command::new(env!("CARGO_BIN_EXE_mintx"))
            .args([
                "workflow",
                "products",
                "--sample",
                root,
                "--complete-fallback",
                "-o",
                "other-decoder",
            ])
            .env("MINTX_VDB_LIBRARY", d.join("missing-vdb"))
            .env("MINTX_CURL", d.join("no-network"))
            .current_dir(d)
            .output()
            .unwrap()
    };
    let failed = other_decoder();
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("changed VDB library override"));
    assert!(!d.join("other-decoder").exists());
    for (id, retire, out) in [
        ("B", "inserts", "short-export"),
        ("C", "long.sra", "long-export"),
    ] {
        let mut changed = bases.clone().into_bytes();
        changed[0] = b'C';
        fs::write(d.join("bases"), changed).unwrap();
        let err = fallback(d, root, out, false);
        assert!(
            err.contains(&format!("decoded reads changed for run {id}")),
            "{err}"
        );
        assert!(!d.join(out).exists());
        fs::write(d.join("bases"), &bases).unwrap();
        fallback(d, root, out, true);
        fs::remove_file(d.join(retire)).unwrap();
    }
    fs::remove_file(d.join("bases")).unwrap();
    fallback(d, root, "retired", true);
    let retired = other_decoder();
    assert!(retired.status.success(), "{retired:?}");
}
