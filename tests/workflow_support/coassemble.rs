use super::*;

#[test]
fn complementary_fastq_files_cannot_be_se_libraries() {
    let t = mixed();
    let d = t.path();
    let mut p = data(d, "plan.json");
    for (i, name) in [(1, "flower"), (2, "root")] {
        p["libraries"][i] = library(
            name,
            name,
            "SE",
            json!([{"source":"fastq","id":name,"taxid":42,"left":format!("{i}.fq")}]),
        );
    }
    for i in [0, 1, 2] {
        if i != 0 {
            let f = format!("{i}.fq");
            let text = get(d, &f).replace(&format!("/{i}\n"), &format!(" {i}:N:0:A\n"));
            fs::write(d.join(f), text).unwrap();
        }
        reject_both_orders(d, &mut p, &[], "complementary");
    }
    // Same IDs with different inserts and no opposing labels.
    fs::write(d.join("2.fq"), get(d, "2.fq").replace(" 2:", " 1:")).unwrap();
    run(d, &["--quant"], true);
}

#[test]
fn ambiguous_provider_receipts_cannot_supply_metadata() {
    let t = public();
    let d = t.path();
    ena(d, RUN);
    let report = get(d, REPORT);
    for field in [
        r#""tax_id":43"#,
        r#""run_accession":"DRR456""#,
        r#""library_layout":"PAIRED""#,
        r#""fastq_bytes":"1""#,
    ] {
        fs::write(
            d.join(REPORT),
            report.replacen('{', &format!("{{{field},"), 1),
        )
        .unwrap();
        run(d, CACHE, false);
        assert!(!d.join("out").exists());
    }
    fs::write(d.join(REPORT), report).unwrap();
    let receipt = d.join("cache/ena").join(RUN).join("workflow-taxon.json");
    fs::write(
        &receipt,
        r#"{"run_accession":"DRR016127","tax_id":43,"tax_id":42}"#,
    )
    .unwrap();
    run(d, CACHE, false);
    fs::remove_file(receipt).unwrap();
    run(d, CACHE, true);
}

#[test]
fn nonlocal_saved_paths_rejected_before_resolution() {
    let t = public();
    let d = t.path();
    ena(d, RUN);
    run(d, CACHE, true);
    let plan = data(d, "out/run.json");
    let summary = data(d, "out/summary.json");
    let network = r"\\invalid\remote\run";
    let mut changed = plan.clone();
    changed["resolved"][2]["runs"][0]["left"] = json!(network);
    write(d, "out/run.json", changed);
    assert!(run(d, RESUME, false).contains("network paths"));
    for key in [
        "files",
        "sra_cache",
        "absent_inputs",
        "taxonomy",
        "db_dir",
        "taxdump",
    ] {
        let mut edited = summary.clone();
        let p = &mut edited["provenance"];
        match key {
            "files" => p[key][network] = json!({}),
            "absent_inputs" => p[key] = json!([network]),
            "taxonomy" => p[key]["selected"] = json!({"path":network}),
            _ => p[key] = json!(network),
        }
        write(d, "out/run.json", p.clone());
        write(d, "out/summary.json", edited);
        let err = cli(
            d,
            &[
                "products",
                "--sample",
                "out",
                "--complete-fallback",
                "-o",
                "bad",
            ],
            false,
        );
        assert!(err.contains("network paths"), "{key}: {err}");
        assert!(!d.join("bad").exists());
    }
    write(d, "out/run.json", plan);
    write(d, "out/summary.json", summary);
    run(d, RESUME, true);
}

#[cfg(unix)]
#[test]
fn retry_missing_taxon_without_redownloading_and_skip_unverified_ena_offline() {
    let t = public();
    let d = t.path();
    mock(d);
    let cached = d.join(DDBJ);
    let receipt = cached.join("fastq.verified.json");
    run(d, DOWNLOAD, false);
    let marker = fs::read(&receipt).unwrap();
    assert!(!cached.join("workflow-taxon.json").exists());
    assert!(!d.join("out").exists());
    let first = get(d, "requests");
    run(d, CACHE, false);
    assert_eq!(get(d, "requests"), first);
    fs::write(
        d.join("taxon"),
        r#"[{"run_accession":"DRR016127","tax_id":43,"tax_id":42}]"#,
    )
    .unwrap();
    assert!(run(d, DOWNLOAD, false).contains("duplicate provider field"));
    assert!(!cached.join("workflow-taxon.json").exists());
    assert_eq!(fs::read(&receipt).unwrap(), marker);
    let pin = get(&cached, "workflow-identity.json");
    write(
        d,
        "taxon",
        json!([{"run_accession":RUN,"tax_id":42,"library_layout":"PAIRED"}]),
    );
    assert!(run(d, DOWNLOAD, false).contains("layout"));
    assert_eq!(get(&cached, "workflow-identity.json"), pin);
    assert!(!cached.join("workflow-taxon.json").exists());
    write(d, "taxon", json!([{"run_accession":RUN,"tax_id":42}]));
    run(d, DOWNLOAD, true);
    assert_eq!(data(&cached, "workflow-taxon.json")["tax_id"], 42);
    assert_eq!(get(d, "transfers"), "full\n");
    assert_eq!(fs::read(&receipt).unwrap(), marker);
    let calls = get(d, "requests");
    let interrupted = d
        .join("cache/ena")
        .join(RUN)
        .join(format!("{RUN}_1.fastq.gz"));
    fs::write(&interrupted, "incomplete").unwrap();
    cli(
        d,
        &[
            "coassemble",
            "--sra-cache",
            "cache",
            "--plan",
            "plan.json",
            "-o",
            "second",
        ],
        true,
    );
    assert_eq!(fs::read(interrupted).unwrap(), b"incomplete");
    let left = data(d, "second/run.json")["resolved"][2]["runs"][0]["left"].clone();
    assert!(left.as_str().unwrap().ends_with("DRR016127.fastq.bz2"));
    run(d, RESUME, true);
    // A new full ENA cache cannot replace a pinned, damaged DDBJ entry.
    ena(d, RUN);
    fs::write(cached.join("DRR016127.fastq.bz2"), "broken").unwrap();
    let err = run(d, RESUME, false);
    assert!(err.contains("unverified public reads"), "{err}");
    assert_eq!(get(d, "requests"), calls);
    assert_eq!(get(d, "transfers"), "full\n");
}

#[cfg(unix)]
#[test]
fn conflicting_paired_ena_offer_cannot_be_discarded_by_single_ddbj() {
    let t = public();
    let d = t.path();
    mock(d);
    let mut offer = inventory(true);
    offer[0]["library_layout"] = json!("PAIRED");
    write(d, "offer", offer);
    let err = run(d, DOWNLOAD, false);
    assert!(err.contains("layout"), "{err}");
    assert!(!d.join("out").exists());
    // Correct the offer. Even if ENA transfer fails, a compatible
    // DDBJ payload can now be used with the taxon from that offer.
    write(d, "offer", inventory(false));
    run(d, DOWNLOAD, true);
    assert_eq!(get(d, "transfers"), "full\n");
    assert_eq!(data(&d.join(DDBJ), "workflow-taxon.json")["tax_id"], 42);
    run(d, RESUME, true);
}

#[cfg(unix)]
#[test]
fn fresh_unusable_ena_layout_still_constrains_fallback() {
    let t = public();
    let d = t.path();
    mock(d);
    write(d, "taxon", json!([{"run_accession":RUN,"tax_id":42}]));
    let prefix = format!("ftp.sra.ebi.ac.uk/vol1/fastq/DRR016/{RUN}/{RUN}");
    let md5 = "e80b5017098950fc58aad83c8c14978e";
    for paths in [
        format!("{prefix}_1.fastq.gz;{prefix}_2.fastq.gz;{prefix}.fastq.gz"),
        String::new(),
    ] {
        write(
            d,
            "offer",
            json!([{"run_accession":RUN,"library_layout":"PAIRED",
            "fastq_ftp":paths,"fastq_bytes":"6;6;6","fastq_md5":format!("{md5};{md5};{md5}")}]),
        );
        let err = run(d, DOWNLOAD, false);
        assert!(err.contains("layout"), "{err}");
        assert!(!d.join("transfers").exists());
        assert!(!d.join("out").exists());
    }
    write(
        d,
        "offer",
        json!([{"run_accession":RUN,"library_layout":"SINGLE"}]),
    );
    run(d, DOWNLOAD, true);
}

#[cfg(unix)]
#[test]
fn fresh_losing_ddbj_layout_is_checked_before_ena_repair() {
    let t = public();
    let d = t.path();
    mock(d);
    fresh_ena(d);
    fs::write(
        d.join("listing"),
        format!(r#"<a href="{RUN}_1.fastq.bz2">one</a><a href="{RUN}_2.fastq.bz2">two</a>"#),
    )
    .unwrap();
    let err = run(d, DOWNLOAD, false);
    assert!(err.contains("layout"), "{err}");
    assert!(!d.join(REPORT).exists());
    let link = format!(r#"<a href="{RUN}.fastq.bz2">one</a>"#);
    fs::write(d.join("listing"), link.repeat(2)).unwrap();
    assert!(run(d, DOWNLOAD, false).contains("ambiguous DDBJ"));
    assert!(!d.join(REPORT).exists() && !d.join("transfers").exists());
    fs::write(d.join("listing"), link.replace(RUN, "DRR0161271")).unwrap();
    run(d, DOWNLOAD, true);
}

#[cfg(unix)]
#[test]
fn fresh_code_duplicate_taxon() {
    ambiguous_code(r#"{"taxId":43,"taxId":42,"geneticCode":1}"#);
}

#[cfg(unix)]
#[test]
fn fresh_code_duplicate_code() {
    ambiguous_code(r#"{"taxId":42,"geneticCode":6,"geneticCode":1}"#);
}

#[cfg(unix)]
fn ambiguous_code(response: &str) {
    let t = public();
    let d = t.path();
    mock(d);
    write(d, "taxon", json!([{"run_accession":RUN,"tax_id":42}]));
    fs::write(d.join("code"), response).unwrap();
    let err = run(d, DOWNLOAD, false);
    assert!(err.contains("duplicate provider field"), "{err}");
    let dir = d.join(DDBJ);
    assert!(!dir.join("ena-taxonomy.json").exists());
    assert!(!dir.join("workflow-taxon.json").exists());
    run(d, CACHE, false);
    fs::remove_file(d.join("code")).unwrap();
    run(d, DOWNLOAD, true);
    assert_eq!(get(d, "transfers"), "full\n");
}

#[cfg(unix)]
#[test]
fn fresh_conflict_never_publishes_reusable_ddbj() {
    use std::os::unix::fs::PermissionsExt;
    let t = public();
    let d = t.path();
    mock(d);
    let dir = d.join(DDBJ);
    fs::create_dir_all(&dir).unwrap();
    for path in [dir.as_path(), dir.parent().unwrap()] {
        fs::set_permissions(path, fs::Permissions::from_mode(0o700)).unwrap();
    }
    let old = json!({"run_accession":RUN,"tax_id":42});
    write(&dir, "workflow-taxon.json", old.clone());
    let mut offer = fresh_ena(d);
    fs::remove_file(
        d.join("cache/ena")
            .join(RUN)
            .join(format!("{RUN}.fastq.gz")),
    )
    .unwrap();
    offer[0]["tax_id"] = json!(43);
    write(d, "offer", offer.clone());
    run(d, DOWNLOAD, false);
    run(d, CACHE, false);
    assert_eq!(data(&dir, "workflow-taxon.json"), old);
    assert!(!dir.join("fastq.verified.json").exists());
    assert!(!d.join("transfers").exists());
    offer[0]["tax_id"] = json!(42);
    write(d, "offer", offer);
    run(d, DOWNLOAD, true);
    run(d, RESUME, true);
}

#[cfg(unix)]
#[test]
fn fresh_ncbi_duplicate_nested_accession_prevents_fallback() {
    let t = public();
    let d = t.path();
    mock(d);
    build_vdb(d);
    fresh_ena(d);
    fs::write(d.join("locate"),r#"{"result":[{"bundle":"DRR016127","status":200,"files":[{"accession":"DRR123","accession":"DRR016127","type":"sra","size":6,"md5":"e80b5017098950fc58aad83c8c14978e","locations":[{"link":"https://a.ncbi.nlm.nih.gov/DRR016127"}]}]}]}"#).unwrap();
    let err = run(d, DOWNLOAD, false);
    assert!(err.contains("duplicate provider field"), "{err}");
    assert!(!d.join(REPORT).exists());
}

#[cfg(unix)]
#[test]
fn unused_provider_must_be_private_and_real_even_on_resume() {
    use std::os::unix::fs::{symlink, PermissionsExt};
    let t = public();
    let d = t.path();
    ena(d, RUN);
    let mut report = data(d, REPORT);
    report[0]["tax_id"] = Value::Null;
    write(d, REPORT, report);
    let dir = d.join(DDBJ);
    let parent = dir.parent().unwrap();
    let external = d.join("elsewhere");
    fs::create_dir(parent).unwrap();
    fs::create_dir(&external).unwrap();
    let mode = |p: &Path, m| fs::set_permissions(p, fs::Permissions::from_mode(m)).unwrap();
    mode(parent, 0o700);
    mode(&external, 0o700);
    write(
        &external,
        "workflow-taxon.json",
        json!({"run_accession":RUN,"tax_id":42}),
    );
    symlink(&external, &dir).unwrap();
    run(d, CACHE, false);
    fs::remove_file(&dir).unwrap();
    fs::rename(&external, &dir).unwrap();
    for path in [parent, dir.as_path()] {
        mode(path, 0o755);
        run(d, CACHE, false);
        mode(path, 0o700);
    }
    run(d, CACHE, true);
    mode(&dir, 0o755);
    run(d, RESUME, false);
    products(d, "unsafe", false);
    mode(&dir, 0o700);
    products(d, "safe", true);
}

#[cfg(unix)]
#[test]
fn stale_evidence_is_not_replaced_before_comparison() {
    let t = public();
    let d = t.path();
    mock(d);
    let original = fresh_ena(d);
    let mut bad = original.clone();
    bad[0]["tax_id"] = json!(43);
    bad[0]["fastq_md5"] = json!("e80b5017098950fc58aad83c8c14978e");
    write(d, REPORT, bad.clone());
    run(d, DOWNLOAD, false);
    assert_eq!(data(d, REPORT), bad);
    fs::remove_file(d.join(REPORT)).unwrap();
    let dir = d.join("cache/ena").join(RUN);
    let bad_code = json!({"run_accession":RUN,"tax_id":43,"geneticCode":6});
    write(&dir, "ena-taxonomy.json", bad_code.clone());
    run(d, DOWNLOAD, false);
    assert_eq!(data(&dir, "ena-taxonomy.json"), bad_code);
    fs::remove_file(dir.join("ena-taxonomy.json")).unwrap();
    run(d, DOWNLOAD, true);
}

#[cfg(unix)]
#[test]
fn cached_code_cannot_override_run_evidence_or_vice_versa() {
    let t = public();
    let d = t.path();
    mock(d);
    ena(d, RUN);
    let dir = d.join("cache/ena").join(RUN);
    let valid = json!({"run_accession":RUN,"tax_id":42,"geneticCode":1});
    write(&dir, "ena-taxonomy.json", valid.clone());
    let bad = json!({"run_accession":RUN,"tax_id":43});
    write(&dir, "workflow-taxon.json", bad.clone());
    for mode in [CACHE, DOWNLOAD] {
        run(d, mode, false);
        assert_eq!(data(&dir, "ena-taxonomy.json"), valid);
        assert_eq!(data(&dir, "workflow-taxon.json"), bad);
    }
    fs::remove_file(dir.join("workflow-taxon.json")).unwrap();
    let other = d.join(DDBJ);
    fs::create_dir_all(&other).unwrap();
    use std::os::unix::fs::PermissionsExt;
    for p in [other.as_path(), other.parent().unwrap()] {
        fs::set_permissions(p, fs::Permissions::from_mode(0o700)).unwrap();
    }
    write(
        &other,
        "fastq.verified.json",
        json!([
            [format!("{RUN}_1.fastq.bz2"), 1, "a"],
            [format!("{RUN}_2.fastq.bz2"), 1, "b"]
        ]),
    );
    assert!(run(d, CACHE, false).contains("layout"));
    fs::remove_file(other.join("fastq.verified.json")).unwrap();
    run(d, CACHE, true);
    assert!(!d.join("requests").exists());
}

#[cfg(unix)]
#[test]
fn fresh_ena_ambiguity_cannot_publish_or_repair_a_receipt() {
    let t = public();
    let d = t.path();
    mock(d);
    let offer = fresh_ena(d);
    for field in [
        r#""run_accession":"DRR456""#,
        r#""tax_id":43"#,
        r#""library_layout":"PAIRED""#,
    ] {
        fs::write(
            d.join("offer"),
            offer.to_string().replacen('{', &format!("{{{field},"), 1),
        )
        .unwrap();
        assert!(run(d, DOWNLOAD, false).contains("duplicate provider field"));
        assert!(!d.join(REPORT).exists());
    }
    write(d, "offer", offer);
    for code in [
        r#"{"taxId":43,"taxId":42,"geneticCode":1}"#,
        r#"{"taxId":42,"geneticCode":6}"#,
    ] {
        fs::write(d.join("code"), code).unwrap();
        run(d, DOWNLOAD, false);
        run(d, CACHE, false);
        assert!(!d.join(REPORT).exists());
    }
    fs::remove_file(d.join("code")).unwrap();
    run(d, DOWNLOAD, true);
    assert!(!d.join("transfers").exists());
}

#[cfg(unix)]
#[test]
fn changed_evidence_during_transfer_blocks_receipt() {
    let t = public();
    let d = t.path();
    mock(d);
    let bad = json!({"run_accession":RUN,"tax_id":43});
    write(d, "inject", bad.clone());
    run(d, DOWNLOAD, false);
    let dir = d.join("cache/ena").join(RUN);
    assert_eq!(data(&dir, "workflow-taxon.json"), bad);
    assert!(!d.join(DDBJ).join("fastq.verified.json").exists());
    run(d, CACHE, false);
    fs::remove_file(dir.join("workflow-taxon.json")).unwrap();
    fs::remove_file(d.join("inject")).unwrap();
    write(d, "taxon", json!([{"run_accession":RUN,"tax_id":42}]));
    run(d, DOWNLOAD, true);
}

#[cfg(unix)]
#[test]
fn contradictory_ncbi_archive_records_block_ena_repair() {
    ncbi_ambiguity(false);
}

#[cfg(unix)]
#[test]
fn contradictory_ncbi_results_block_ena_repair() {
    ncbi_ambiguity(true);
}

#[cfg(unix)]
fn ddbj_entry_conflict(change: impl FnOnce(&mut Value), reason: &str) {
    let t = public();
    let d = t.path();
    mock(d);
    fresh_ena(d);
    let good = data(d, "entry");
    let mut bad = good.clone();
    change(&mut bad);
    write(d, "entry", bad);
    let err = run(d, DOWNLOAD, false);
    assert!(err.contains(reason), "{err}");
    for f in [
        REPORT,
        "transfers",
        "out",
        "cache/ddbj/DRR016127/fastq.verified.json",
    ] {
        assert!(!d.join(f).exists(), "{f}");
    }
    write(d, "entry", good);
    run(d, DOWNLOAD, true);
    assert!(d.join(REPORT).is_file());
    run(d, RESUME, true);
}

#[cfg(unix)]
#[test]
fn ambiguous_ddbj_experiments_block_ena_repair() {
    ddbj_entry_conflict(
        |row| {
            let mut other = row["distribution"][0].clone();
            other["contentUrl"] = json!(other["contentUrl"]
                .as_str()
                .unwrap()
                .replace("DRX014496", "DRX014497"));
            row["distribution"].as_array_mut().unwrap().push(other);
        },
        "ambiguous DDBJ",
    );
}

#[cfg(unix)]
#[test]
fn contradictory_ddbj_fields_block_ena_repair() {
    for (field, value) in [
        ("taxId", json!(43)),
        ("tax_id", json!("43")),
        ("library_layout", json!("PAIRED")),
        ("geneticCode", json!(6)),
        ("accession", json!("DRR123")),
    ] {
        ddbj_entry_conflict(|row| row[field] = value, "provider identity");
    }
}

#[cfg(unix)]
#[test]
fn single_ena_with_listed_pairs_blocks_transfer_and_offline_ddbj() {
    reject_inventory(true);
}

#[cfg(unix)]
#[test]
fn single_ena_with_two_checksums_blocks_transfer() {
    reject_inventory(false);
}

#[cfg(unix)]
fn reject_inventory(pairs: bool) {
    let t = public();
    let d = t.path();
    mock(d);
    let mut bad = inventory(pairs);
    if !pairs {
        bad[0]["fastq_bytes"] = json!("6;7");
        bad[0]["fastq_md5"] =
            json!("e80b5017098950fc58aad83c8c14978e;ffffffffffffffffffffffffffffffff");
    }
    write(d, "offer", bad.clone());
    let err = run(d, DOWNLOAD, false);
    assert!(err.contains("layout"), "{err}");
    let dir = d.join(DDBJ);
    assert!(!d.join("transfers").exists());
    assert!(!dir.join("workflow-taxon.json").exists());
    assert!(!dir.join("fastq.verified.json").exists());
    // A genuinely unavailable ENA payload still allows fallback.
    write(
        d,
        "offer",
        json!([{"run_accession":RUN,"library_layout":"SINGLE","fastq_ftp":""}]),
    );
    run(d, DOWNLOAD, false);
    let receipt = fs::read(dir.join("fastq.verified.json")).unwrap();
    write(d, REPORT, bad.clone());
    let calls = get(d, "requests");
    for mode in [CACHE, DOWNLOAD] {
        let err = run(d, mode, false);
        assert!(err.contains("layout"), "{err}");
        assert!(!d.join("out").exists());
        assert_eq!(data(d, REPORT), bad);
        assert_eq!(fs::read(dir.join("fastq.verified.json")).unwrap(), receipt);
        assert!(!dir.join("workflow-taxon.json").exists());
    }
    assert_eq!(get(d, "requests"), calls);
    fs::remove_file(d.join(REPORT)).unwrap();
    write(d, "taxon", json!([{"run_accession":RUN,"tax_id":42}]));
    run(d, DOWNLOAD, true);
    run(d, RESUME, true);
    assert_eq!(get(d, "transfers"), "full\n");
}

#[cfg(unix)]
#[test]
fn cached_code_does_not_erase_observed_run_taxon_on_fallback() {
    let t = public();
    let d = t.path();
    mock(d);
    fresh_ena(d);
    let dir = d.join("cache/ena").join(RUN);
    let code = json!({"run_accession":RUN,"tax_id":42,"geneticCode":1,"extra":"keep"});
    write(&dir, "ena-taxonomy.json", code.clone());
    fs::remove_file(dir.join(format!("{RUN}.fastq.gz"))).unwrap();
    run(d, DOWNLOAD, true);
    assert_eq!(data(&d.join(DDBJ), "workflow-taxon.json")["tax_id"], 42);
    assert_eq!(data(&dir, "ena-taxonomy.json"), code);
    assert!(!get(d, "requests").contains("/tax-id/"));
    run(d, RESUME, true);
}

#[cfg(unix)]
#[test]
fn refresh_preserves_taxon_before_replacing_the_report() {
    let t = public();
    let d = t.path();
    mock(d);
    let mut offer = fresh_ena(d);
    let dir = d.join("cache/ena").join(RUN);
    let code = json!({"run_accession":RUN,"tax_id":42,"geneticCode":1,"extra":"keep"});
    write(&dir, "ena-taxonomy.json", code.clone());
    let mut stale = offer.clone();
    stale[0]["fastq_bytes"] = json!("123");
    write(d, REPORT, stale);
    offer[0]["tax_id"] = json!("");
    write(d, "offer", offer.clone());
    run(d, DOWNLOAD, true);
    assert_eq!(data(d, REPORT), offer);
    assert_eq!(data(&dir, "workflow-taxon.json")["tax_id"], 42);
    assert_eq!(data(&dir, "ena-taxonomy.json"), code);
    assert!(!d.join("transfers").exists());
    run(d, RESUME, true);
}
