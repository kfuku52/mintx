use super::*;

const DB: [&str; 4] = ["--db-dir", "db", "--lineage", "toy_odb12"];

fn assess(d: &Path, extra: &[&str], ok: bool) -> String {
    let mut args = vec!["postprocess", "--catalog", "out", "-o", "assessment"];
    args.extend(DB);
    args.extend(extra);
    cli(d, &args, ok)
}

#[test]
fn raw_deleted_marker_retry_selection_and_bound_annotation() {
    let tmp = mixed();
    let d = tmp.path();
    lineage(d);
    run(d, &[], true);
    let before = get(d, "out/summary.json");
    let assembly = get(d, "out/assembly/stage.json");
    products(d, "first", true);
    for name in ["a.fq", "b.fq", "1.fq", "2.fq", "root.fq"] {
        fs::remove_file(d.join(name)).unwrap();
    }
    run(d, &["--resume"], false);
    products(d, "second", true);
    assert_eq!(get(d, "first/counts.json"), get(d, "second/counts.json"));
    let marker = |extra: &[&str], ok| assess(d, extra, ok);
    marker(&[], true);
    assert!(get(d, "assessment/markers/completeness.tsv").contains("representatives"));
    let receipt = get(d, "assessment/markers/stage.json");
    fs::remove_file(d.join("assessment/summary.json")).unwrap();
    marker(&["--resume"], true);
    marker(&["--resume"], true);
    assert_eq!(get(d, "assessment/markers/stage.json"), receipt);
    marker(&["--resume", "-t", "1"], false);
    let calls = "assessment/markers/markers.tsv";
    let good = get(d, calls);
    fs::write(d.join(calls), "broken").unwrap();
    marker(&["--resume"], false);
    assert_eq!(get(d, calls), "broken");
    fs::write(d.join(calls), good).unwrap();
    marker(&["--resume"], true);
    fs::write(d.join("db/toy_odb12/scores_cutoff"), "0at99 11\n").unwrap();
    marker(&["--resume"], false);
    assert_eq!(get(d, "assessment/markers/stage.json"), receipt);

    let tx = hits(d);
    let annotate = |out: &str, ok| annotate(d, out, ok);
    let binding = get(d, "hits.tsv.json");
    for field in [
        r#""catalog_sha256":"wrong""#,
        r#""hits_sha256":"bad""#,
        r#""genetic_code":2"#,
    ] {
        fs::write(
            d.join("hits.tsv.json"),
            binding.replacen('{', &format!("{{{field},"), 1),
        )
        .unwrap();
        let err = annotate("ann", false);
        assert!(err.contains("duplicate"), "{err}");
        assert!(!d.join("ann").exists());
    }
    fs::write(d.join("hits.tsv.json"), binding).unwrap();
    annotate("ann", true);
    assert!(get(d, "ann/annotations.tsv").contains(&format!("{tx}\ttoy\t1\tP1")));
    fs::write(d.join("hits.tsv"), "").unwrap();
    annotate("wrong", false);
    assert_eq!(before, get(d, "out/summary.json"));
    assert_eq!(assembly, get(d, "out/assembly/stage.json"));
    for file in [
        "out/products/cds.fa",
        "out/assembly/representatives.fa",
        "out/assembly/report.tsv",
        "out/products/stage.json",
        "out/markers/stage.json",
    ] {
        let old = fs::read(d.join(file)).unwrap();
        fs::write(d.join(file), "corrupt").unwrap();
        products(d, "bad", false);
        fs::write(d.join(file), old).unwrap();
    }
    products(d, "repaired", true);
    fs::write(d.join("out/products/extra"), "foreign").unwrap();
    products(d, "foreign", false);
    fs::remove_file(d.join("out/products/extra")).unwrap();
    let mut summary = data(d, "out/summary.json");
    summary["assembly"]["libraries"][0]["sample"] = json!("other");
    write(d, "out/summary.json", summary);
    products(d, "bad", false);
}

#[test]
fn retained_input_and_database_changes_are_not_a_deletion() {
    let tmp = mixed();
    let d = tmp.path();
    lineage(d);
    let args = ["--db-dir", "db", "--lineage", "toy_odb12", "--gzip"];
    run(d, &args, true);
    let before = get(d, "out/summary.json");
    fs::remove_file(d.join("a.fq")).unwrap();
    products(d, "gzip", true);
    let b = get(d, "b.fq");
    fs::write(d.join("b.fq"), b.replacen("@r", "@q", 1)).unwrap();
    products(d, "stale", false);
    fs::remove_file(d.join("b.fq")).unwrap();
    products(d, "deleted", true);
    fs::write(d.join("db/toy_odb12/scores_cutoff"), "0at99 20\n").unwrap();
    products(d, "wrong", false);
    assert_eq!(before, get(d, "out/summary.json"));
}

fn ordinary(d: &Path) {
    let mut args = vec!["--manifest", "a.json"];
    args.extend(DB);
    batch(d, &args, true);
}

#[test]
fn retired_ordinary_sample_still_protects_its_lineage() {
    let t = fixture();
    let d = t.path();
    lineage(d);
    ordinary(d);
    fs::remove_file(d.join("a.fq")).unwrap();
    let export = |out: &str, ok| fallback(d, "batch/0001", out, ok);
    export("db/toy_odb12/extra", false);
    assert!(!d.join("db/toy_odb12/extra").exists());
    let index = "db/completeness/mintx-completeness-v2/toy_odb12.idx";
    let path = d.join(index);
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(&path, "corrupt shadow").unwrap();
    export("models", false);
    assert!(!d.join("models").exists());
    fs::remove_file(&path).unwrap();
    export(index, false);
    assert!(!path.exists());
    export("models", true);
    fs::write(d.join("db/toy_odb12/scores_cutoff"), "0at99 20\n").unwrap();
    export("changed", false);
    assert!(!d.join("changed").exists());
}

#[test]
fn cached_lineage_still_reserves_unpacked_path_for_both_catalogs() {
    use mintx_v3::completeness::{Builder, FORMAT};
    use sha2::{Digest, Sha256};
    let t = mixed();
    let d = t.path();
    lineage(d);
    let unpacked = "db/toy_odb12";
    let src = d.join(unpacked);
    let mut builder = Builder::default();
    for file in [
        "dataset.cfg",
        "ancestral",
        "scores_cutoff",
        "hmms/0at99.hmm",
    ] {
        builder.add(file, get(&src, file)).unwrap();
    }
    let mut bytes = "a".repeat(64).into_bytes();
    builder
        .build(Default::default())
        .unwrap()
        .write(&mut bytes)
        .unwrap();
    let sum = Sha256::new()
        .chain_update(b"toy_odb12")
        .chain_update(&bytes)
        .finalize();
    bytes.extend_from_slice(&sum);
    let cache = d.join("db/completeness").join(FORMAT);
    fs::create_dir_all(&cache).unwrap();
    let index = cache.join("toy_odb12.idx");
    fs::write(&index, bytes).unwrap();
    fs::rename(&src, d.join("source")).unwrap();
    run(d, &DB, true);
    ordinary(d);
    fs::remove_file(d.join("a.fq")).unwrap();
    let export = |root: &str, out: &str, ok| fallback(d, root, out, ok);
    for root in ["batch/0001", "out"] {
        export(root, unpacked, false);
        assert!(!src.exists());
    }
    // Discovery stopped at the index. An unused lower-priority directory
    // appearing later does not change the selected resource.
    fs::rename(d.join("source"), &src).unwrap();
    for (root, out) in [("batch/0001", "single"), ("out", "joint")] {
        export(root, "db/toy_odb12/extra", false);
        export(root, out, true);
    }
    fs::write(index, "damaged").unwrap();
    for root in ["batch/0001", "out"] {
        export(root, "changed", false);
        assert!(!d.join("changed").exists());
    }
}

#[cfg(unix)]
#[test]
fn archive_and_complete_fastq_conversion_cannot_share_catalog() {
    let t = mixed();
    let d = t.path();
    build_vdb(d);
    let (left, right) = converted_spots(d);
    let mut plan = data(d, "plan.json");
    plan["libraries"]
        .as_array_mut()
        .unwrap()
        .insert(1, archive(d, "mixed"));
    reject_both_orders(d, &mut plan, &["--quant"], "duplicate");
    let paired = plan["libraries"][2].clone();
    fs::write(d.join("P"), interleave(left, right.clone())).unwrap();
    plan["libraries"][2]["runs"][0] =
        json!({"source":"fastq","taxid":42,"id":"pe","left":"P","interleaved":true});
    reject_both_orders(d, &mut plan, &[], "duplicate");

    plan["libraries"][1] = archive(d, "pairs");
    plan["libraries"][1]["input_bases"] = json!(248);
    plan["libraries"].as_array_mut().unwrap().remove(2);
    // An entire mate stream also cannot be reassigned to an SE library.
    for side in ["1.fq", "2.fq"] {
        plan["libraries"][2]["runs"][0]["left"] = json!(side);
        reject_both_orders(d, &mut plan, &[], "duplicate");
    }
    plan["libraries"][2] = paired;
    reject_both_orders(d, &mut plan, &["--quant"], "duplicate");
    write(d, "plan.json", plan);
    // Same bases but distinct per-base quality evidence.
    fs::write(d.join("2.fq"), right.replacen("III", "IJI", 1)).unwrap();
    run(d, &["--quant"], true);
    run(d, &["--quant", "--resume"], true);
}

#[cfg(unix)]
#[test]
fn lite_never_fetches_per_base_scores_even_for_duplicate_checks() {
    let t = mixed();
    let d = t.path();
    build_vdb(d);
    let bases = archive_pair(d);
    let mut plan = data(d, "plan.json");
    // Fixture modes starting with 'long' return singleton spots and fail QUALITY reads.
    fs::write(d.join("a.sralite"), "long1").unwrap();
    fs::write(d.join("b.sralite"), "long2").unwrap();
    let root = &mut plan["libraries"][2];
    root["runs"] = json!([
        {"source":"sra","left":"a.sralite","id":"one","taxid":42},
        {"source":"sra","left":"b.sralite","id":"two","taxid":42}
    ]);
    write(d, "plan.json", plan.clone());
    let err = run(d, &[], false);
    assert!(err.contains("duplicate"), "{err}");
    let converted = (42..50)
        .map(|id| format!("@spot{id}\n{}\n+\n{}\n", &bases[..124], "?".repeat(124)))
        .collect::<String>();
    fs::write(d.join("copy.fq"), converted).unwrap();
    plan["libraries"][2]["runs"][1] =
        json!({"id":"copy","taxid":42,"source":"fastq","left":"copy.fq"});
    for _ in 0..2 {
        write(d, "plan.json", plan.clone());
        let err = run(d, &[], false);
        assert!(err.contains("duplicate"), "{err}");
        plan["libraries"][2]["runs"]
            .as_array_mut()
            .unwrap()
            .reverse();
    }
    plan["libraries"][2]["runs"].as_array_mut().unwrap().pop();
    plan["libraries"][2]["trim"] = json!("auto");
    write(d, "plan.json", plan);
    run(d, &["--quant"], true);
    let saved = data(d, "out/summary.json");
    let run_qc = &saved["assembly"]["libraries"][2]["runs"][0];
    assert_eq!(run_qc["quality_mode"], "lite_per_read");
    assert_eq!(run_qc["quality_trim"], false);
    assert_eq!(run_qc["singletons"], 8);
    run(d, &["--quant", "--resume"], true);
    fs::remove_file(d.join("a.sralite")).unwrap();
    products(d, "models", true);
}

#[cfg(unix)]
#[test]
fn decoded_archive_must_match_validation_before_assembly_commit() {
    for quant in [false, true] {
        let t = mixed();
        let d = t.path();
        // The second archive decodes to a duplicate only AFTER validation.
        // Changing a technical base restores stable decoding for the retry.
        drift_vdb(
            d,
            r#"!strcmp(mode, "longdrift") && drift_pass++ > 0"#,
            r#"!strcmp(mode, "first") || (!strcmp(mode, "second") && drift_pass++ > 0 && bases[124]=='N')"#,
        );
        let mut bases = archive_pair(d);
        bases.replace_range(3..4, "C");
        fs::write(d.join("bases"), &bases).unwrap();
        let mut plan = data(d, "plan.json");
        plan["libraries"][1] = archive(d, "first");
        plan["libraries"][2] = archive(d, "second");
        write(d, "plan.json", plan);
        let mut args = Vec::new();
        if quant {
            args.push("--quant");
        }
        let err = run(d, &args, false);
        assert!(err.contains("decoded archive reads changed"), "{err}");
        assert!(!d.join("out/assembly").exists());
        assert!(!d.join("out/summary.json").exists());
        let request = get(d, "out/run.json");
        args.push("--resume");
        run(d, &args, false);
        assert!(!d.join("out/assembly").exists());
        bases.replace_range(124..125, "C");
        fs::write(d.join("bases"), &bases).unwrap();
        run(d, &args, true);
        run(d, &args, true);
        assert_eq!(request, get(d, "out/run.json"));
        fs::remove_file(d.join("bases")).unwrap();
        fs::remove_file(d.join("first.sra")).unwrap();
        fs::remove_file(d.join("second.sra")).unwrap();
        products(d, "models", true);
    }
}

#[test]
fn contradictory_checkpoint_keys_block_resume_and_raw_deleted_reuse() {
    let t = mixed();
    let d = t.path();
    lineage(d);
    run(d, &["--quant"], true);
    let marker = |ok| assess(d, &[], ok);
    for (file, key) in [
        ("out/run.json", "orientation"),
        ("out/assembly/stage.json", "previous"),
        ("out/products/stage.json", "sha256"),
        ("out/summary.json", "sample"),
        ("out/summary.json", "checkpoints_sha256"),
    ] {
        let saved = get(d, file);
        let modified = saved.replacen(
            &format!(r#""{key}":"#),
            &format!(r#""{key}":"contradiction","{key}":"#),
            1,
        );
        assert_ne!(saved, modified);
        fs::write(d.join(file), &modified).unwrap();
        let err = run(d, &["--quant", "--resume"], false);
        assert!(err.contains("duplicate"), "{file}: {err}");
        products(d, "models", false);
        marker(false);
        assert!(!d.join("assessment").exists());
        assert_eq!(modified, get(d, file));
        fs::write(d.join(file), saved).unwrap();
    }
    run(d, &["--quant", "--resume"], true);
    fs::remove_file(d.join("root.fq")).unwrap();
    let checkpoint = "out/quant/stage.json";
    let saved = get(d, checkpoint);
    fs::write(
        d.join(checkpoint),
        saved.replacen(r#""sha256":"#, r#""sha\u003256":"bad","sha256":"#, 1),
    )
    .unwrap();
    products(d, "models", false);
    marker(false);
    fs::write(d.join(checkpoint), saved).unwrap();
    products(d, "models", true);
    marker(true);
    let summary = get(d, "assessment/summary.json");
    let checkpoint = "assessment/markers/stage.json";
    let saved = get(d, checkpoint);
    fs::write(
        d.join(checkpoint),
        saved.replacen(r#""previous":"#, r#""previous":"bad","previous":"#, 1),
    )
    .unwrap();
    let resume = |ok| assess(d, &["--resume"], ok);
    assert!(resume(false).contains("duplicate"));
    assert_eq!(summary, get(d, "assessment/summary.json"));
    fs::write(d.join(checkpoint), saved).unwrap();
    resume(true);
}

#[cfg(unix)]
fn drift_vdb(d: &Path, pattern: &str, change: &str) {
    let fixture = fs::read_to_string("tests/fixtures/vdb.c").unwrap();
    assert!(fixture.contains(pattern));
    let source = d.join("drift.c");
    fs::write(&source, fixture.replace(pattern, change)).unwrap();
    compile_vdb(d, &source);
}

#[cfg(unix)]
#[test]
fn transient_fastq_alias_cannot_change_assembly_or_excluded_quant_reads() {
    use std::os::unix::fs::symlink;
    for pass in [1, 3, 5] {
        let mut args = vec![];
        if pass == 5 {
            args.push("--quant");
        }
        let t = mixed();
        let d = t.path();
        archive_pair(d);
        drift_vdb(
            d,
            "mode[n] = 0;",
            &format!(
                r#"mode[n] = 0;
            if (++drift_pass == {pass}) rename("switch", "link");
            if (drift_pass == {pass}+1) rename("restore", "link");"#
            ),
        );
        let mut p = data(d, "plan.json");
        p["libraries"][1] = archive(d, "pairs");
        p["libraries"]
            .as_array_mut()
            .unwrap()
            .push(archive(d, "prefix"));
        p["libraries"][2]["runs"][0]["left"] = json!("link");
        symlink("root.fq", d.join("link")).unwrap();
        symlink("root.fq", d.join("restore")).unwrap();
        if pass != 3 {
            p["libraries"][2]["input_bases"] = json!(100);
            fs::write(
                d.join("tail"),
                get(d, "root.fq").replace("@root503", "@other"),
            )
            .unwrap();
        }
        symlink(if pass == 3 { "b.fq" } else { "tail" }, d.join("switch")).unwrap();
        write(d, "plan.json", p);
        let err = run(d, &args, false);
        if pass == 1 {
            assert!(!d.join("out").exists(), "{err}");
        } else {
            assert!(err.contains("decoded FASTQ reads changed"), "{err}");
        }
        assert_eq!(d.join("out/assembly").exists(), pass == 5);
        assert!(!d.join("out/quant").exists());
        assert!(!d.join("out/summary.json").exists());
        if d.join("restore").exists() {
            fs::rename(d.join("restore"), d.join("link")).unwrap();
        }
        if pass == 1 {
            run(d, &args, true);
        }
        args.push("--resume");
        run(d, &args, true);
        run(d, &args, true);
    }
}

#[cfg(unix)]
#[test]
fn excluded_archive_spots_stay_pinned_during_quant_and_resume() {
    let t = mixed();
    let d = t.path();
    // Change only the final biological singleton on the quantification pass.
    drift_vdb(
        d,
        "if (n != expected) return 2;",
        r#"
        if (n != expected) return 2;
        if (orphans && ++drift_pass == 3 && orphan_spots[0][124]=='N')
            orphan_spots[179][126] = 'N';"#,
    );
    let mut bases = archive_pair(d).repeat(180);
    fs::write(d.join("bases"), &bases).unwrap();
    fs::write(d.join("local.sra"), "orphans").unwrap();
    let mut plan = data(d, "plan.json");
    plan["libraries"][1]["input_bases"] = json!(248);
    plan["libraries"][1]["runs"] =
        json!([{"id":"arc","taxid":42,"source":"sra","left":"local.sra"}]);
    write(d, "plan.json", plan);
    let retry = ["--quant", "--resume"];
    let err = run(d, &["--quant"], false);
    assert!(err.contains("decoded archive reads changed"), "{err}");
    let assembly = get(d, "out/assembly/stage.json");
    assert!(!d.join("out/quant").exists());
    assert!(!d.join("out/summary.json").exists());
    bases.replace_range(124..125, "C");
    fs::write(d.join("bases"), &bases).unwrap();
    run(d, &retry, true);
    assert_eq!(assembly, get(d, "out/assembly/stage.json"));
    let summary = get(d, "out/summary.json");
    let mut changed = bases.clone();
    let offset = 179 * 250 + 126;
    changed.replace_range(offset..offset + 1, "N");
    fs::write(d.join("bases"), changed).unwrap();
    products(d, "excluded", false);
    let err = run(d, &retry, false);
    assert!(err.contains("decoded archive reads changed"), "{err}");
    fs::write(d.join("bases"), bases).unwrap();
    run(d, &retry, true);
    assert_eq!(summary, get(d, "out/summary.json"));
}

#[cfg(unix)]
#[test]
fn retired_archive_alias_does_not_retire_target_or_vdb_library() {
    for target in ["original.sra", "original"] {
        let t = mixed();
        let d = t.path();
        build_vdb(d);
        let bases = archive_pair(d);
        let file = d.join(target);
        let alias = d.join("alias.sra");
        fs::write(&file, "pairs").unwrap();
        std::os::unix::fs::symlink(&file, &alias).unwrap();
        let mut plan = data(d, "plan.json");
        plan["libraries"][1]["runs"] =
            json!([{"id":"arc","taxid":42,"source":"sra","left":"alias.sra"}]);
        write(d, "plan.json", plan);
        run(d, &[], true);
        let saved = get(d, "out/summary.json");
        fs::remove_file(alias).unwrap();
        fs::write(d.join("bases"), bases.replace("ATG", "ATT")).unwrap();
        products(d, "retired", false);
        archive_pair(d);
        products(d, "retired", true);
        fs::write(&file, "changed").unwrap();
        products(d, "retry", false);
        fs::remove_file(file).unwrap();
        products(d, "retry", true);
        products(d, target, false);
        fs::remove_file(d.join("test-vdb")).unwrap();
        products(d, "missing-library", false);
        assert_eq!(saved, get(d, "out/summary.json"));
    }
}

#[cfg(unix)]
fn replay_archive(tool: &str) {
    let t = mixed();
    let d = t.path();
    let (archive, bases) = saved_archive(d, tool == "assessment");
    let before = get(d, "out/summary.json");
    lineage(d);
    hits(d);
    let check = |ok| match tool {
        "models" => fallback(d, "out", tool, ok),
        "assessment" => assess(d, &[], ok),
        _ => annotate(d, tool, ok),
    };
    fs::write(d.join("bases"), bases.replacen("ATG", "ATT", 1)).unwrap();
    let err = check(false);
    assert!(err.contains("decoded archive reads changed"), "{err}");
    assert!(!d.join(tool).exists());
    fs::write(d.join("bases"), bases).unwrap();
    check(true);
    fs::remove_file(d.join(archive)).unwrap();
    fs::remove_file(d.join("bases")).unwrap();
    products(d, "retired", true);
    assert_eq!(before, get(d, "out/summary.json"));
    assert!(!d.join("remote-request").exists());
}

#[cfg(unix)]
#[test]
fn retained_archive_products() {
    replay_archive("models");
}

#[cfg(unix)]
#[test]
fn retained_archive_annotation() {
    replay_archive("ann");
}

#[cfg(unix)]
#[test]
fn retained_archive_markers() {
    replay_archive("assessment");
}
