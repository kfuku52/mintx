//! All data, including public-provider receipts, are local and synthetic.
#[allow(dead_code)]
mod workflow_support;
use serde_json::{json, Value};
use std::{fs, io::Write, path::Path};
use workflow_support::{catalog::*, *};

#[test]
fn one_catalog_se_pe_se_and_independent_replay() {
    let tmp = mixed();
    let d = tmp.path();
    run(d, &["--quant", "--gzip"], true);
    let s = data(d, "out/summary.json");
    let libs = &s["assembly"]["libraries"];
    assert_eq!(libs[0]["runs"][0]["run"], "L2");
    assert_eq!(libs[0]["retained_fragments"], 1000);
    assert_eq!(libs[0]["runs"][1]["usage"]["limit_bases"], 50050);
    let pe = &libs[1]["runs"][0];
    assert_eq!(pe["sampled_fragments"], 399);
    assert_eq!(pe["usage"]["retained_pairs"], 399);
    assert_eq!(pe["usage"]["excluded_fragments"], 1);
    assert_eq!(pe["before"]["bases"], 79800);
    assert_eq!(libs[2]["retained_reads"], 504);
    assert_eq!(s["assembly"]["report"]["input_records"], 2302);
    assert_eq!(s["assembly"]["report"]["output_records"], 1);
    assert_eq!(s["provenance"]["resolved"].as_array().unwrap().len(), 3);
    for i in 0..3 {
        let q = &s["quantification"][i];
        assert_eq!(q["fit"]["fragments"], libs[i]["retained_fragments"]);
        assert_eq!(q["sample"], libs[i]["sample"]);
        assert!(q["fit"]["assigned"].as_u64().unwrap() > 0);
        assert!(d
            .join("out/quant")
            .join(q["groups"].as_str().unwrap())
            .is_file());
    }
    for changed in [
        &["--resume", "--gzip"][..],
        &["--resume", "--quant", "--gzip", "-k", "31"],
    ] {
        run(d, changed, false);
    }
    let before = get(d, "out/assembly/stage.json");
    fs::remove_file(d.join("out/summary.json")).unwrap();
    fs::remove_dir_all(d.join("out/markers")).unwrap();
    fs::remove_dir_all(d.join("out/quant")).unwrap();
    run(d, &["--resume", "--quant", "--gzip"], true);
    assert_eq!(get(d, "out/assembly/stage.json"), before);
    run(d, &["--resume", "--quant", "--gzip"], true);
    fs::write(d.join("out/quant/0001.groups.tsv.gz"), "bad").unwrap();
    run(d, &["--resume", "--quant", "--gzip"], false);
    assert_eq!(get(d, "out/quant/0001.groups.tsv.gz"), "bad");
}

#[test]
fn strict_declarations_and_mate_validation() {
    let tmp = mixed();
    let d = tmp.path();
    let original = data(d, "plan.json");
    fs::hard_link(d.join("a.fq"), d.join("alias.fq")).unwrap();
    for (pointer, bad) in [
        ("/libraries/2/taxid", json!(43)),
        ("/libraries/1/runs/0/taxid", json!(43)),
        ("/libraries/2/sample", json!("s-leaf")),
        ("/libraries/2/library", json!("Leaf")),
        ("/libraries/2/runs/0/id", json!("l1")),
        ("/libraries/0/tissue", json!("")),
        ("/libraries/2/runs/0/left", json!("alias.fq")),
        ("/libraries/0/layout", json!("PE")),
        ("/libraries/1/runs/0/right", json!("1.fq")),
        ("/libraries/1/trim", json!("yes")),
        ("/libraries/2/orientation", json!("rf")),
        ("/libraries/2/runs/0/source", json!("sra")),
        ("/libraries/2/runs", json!([])),
        ("/libraries/0", json!([])),
    ] {
        let mut plan = original.clone();
        *plan.pointer_mut(pointer).unwrap() = bad;
        write(d, "plan.json", plan);
        run(d, &[], false);
        assert!(!d.join("out").exists());
    }
    for p in [
        original.to_string().replacen('{', "{\"schema\":1,", 1),
        original
            .to_string()
            .replace("\"trim\":", "\"extra\":0,\"trim\":"),
        original
            .to_string()
            .replace("\"orientation\":\"reverse\",", ""),
    ] {
        fs::write(d.join("plan.json"), p).unwrap();
        run(d, &[], false);
    }
    for (i, (left, right)) in [
        ("2.fq", "1.fq"),
        ("1.fq", "root.fq"),
        ("1.fq", "short.fq"),
        ("1.fq", "bad.fq"),
    ]
    .iter()
    .enumerate()
    {
        let r = get(d, "2.fq");
        fs::write(d.join("short.fq"), r.split("@p399").next().unwrap()).unwrap();
        fs::write(d.join("bad.fq"), r.replace("@p399/2", "@p400/2")).unwrap();
        let mut p = original.clone();
        p["libraries"][1]["runs"][0]["left"] = json!(left);
        p["libraries"][1]["runs"][0]["right"] = json!(right);
        write(d, "plan.json", p);
        let output = format!("bad{i}");
        cli(
            d,
            &["coassemble", "--plan", "plan.json", "-o", &output],
            false,
        );
        assert!(!d.join(output).join("assembly").exists());
    }
}

#[test]
fn verified_offline_mixed_cache_and_pinned_retry() {
    let tmp = mixed();
    let d = tmp.path();
    let mut plan = data(d, "plan.json");
    for id in ["SRR101", "ERR102", "DRR103"] {
        ena(d, id);
        plan["libraries"][2]["runs"]
            .as_array_mut()
            .unwrap()
            .push(json!({"id":id,"taxid":42,"source":"accession"}));
    }
    write(d, "plan.json", plan);
    run(d, &[], false);
    let cache = ["--sra-cache", "cache"];
    let marker = "cache/ena/ERR102/filereport.json";
    let saved = data(d, marker);
    for bad in [json!(43), Value::Null] {
        let mut receipt = saved.clone();
        receipt[0]["tax_id"] = bad;
        write(d, marker, receipt);
        run(d, &cache, false);
    }
    write(d, marker, saved);
    run(d, &cache, true);
    let s = data(d, "out/summary.json");
    assert_eq!(
        s["assembly"]["libraries"][2]["runs"]
            .as_array()
            .unwrap()
            .len(),
        4
    );
    run(d, &["--sra-cache", "cache", "--resume"], true);
    fs::write(d.join("cache/ena/DRR103/DRR103.fastq.gz"), "damaged").unwrap();
    run(
        d,
        &["--sra-cache", "cache", "--resume", "--download"],
        false,
    );
    assert_eq!(s, data(d, "out/summary.json"));
    products(d, "damaged", false);
    let payload = d.join("cache/ena/DRR103/DRR103.fastq.gz");
    fs::remove_file(&payload).unwrap();
    products(d, "retired", true);
    assert!(!payload.exists());
    write(
        d,
        "cache/ena/DRR103/workflow-taxon.json",
        json!({"run_accession":"DRR103","tax_id":43}),
    );
    products(d, "conflict", false);
}

#[test]
fn compressed_duplicates_are_rejected_even_with_different_budgets() {
    let t = mixed();
    let d = t.path();
    let raw = get(d, "b.fq");
    let mut gz = flate2::write::GzEncoder::new(vec![], flate2::Compression::fast());
    gz.write_all(raw.as_bytes()).unwrap();
    fs::write(d.join("copy.fq.gz"), gz.finish().unwrap()).unwrap();
    let mut bz = bzip2::write::BzEncoder::new(vec![], bzip2::Compression::fast());
    bz.write_all(raw.as_bytes()).unwrap();
    fs::write(d.join("copy.fq.bz2"), bz.finish().unwrap()).unwrap();
    let mut plan = data(d, "plan.json");
    let mut paired = plan.clone();
    // Remove the original SE declaration before testing within a pair.
    paired["libraries"][0]["runs"].as_array_mut().unwrap().pop();
    for input in ["copy.fq.gz", "copy.fq.bz2"] {
        plan["libraries"][2]["runs"][0]["left"] = json!(input);
        reject_both_orders(d, &mut plan, &[], "duplicate");
        for (left, right) in [("b.fq", input), (input, "b.fq")] {
            paired["libraries"][1]["runs"][0] =
                json!({"id":"F","taxid":42,"source":"fastq","left":left,"right":right});
            reject_both_orders(d, &mut paired, &[], "duplicate");
        }
    }
}

#[test]
fn split_pairs_cannot_reenter_as_interleaved() {
    let t = mixed();
    let d = t.path();
    let copy = interleave(get(d, "1.fq"), get(d, "2.fq"));
    fs::write(d.join("copy.fq"), copy).unwrap();
    let mut plan = data(d, "plan.json");
    plan["libraries"][2] = library(
        "root",
        "root",
        "PE",
        json!([{"source":"fastq","left":"copy.fq","interleaved":true,"taxid":42,"id":"copy"}]),
    );
    reject_both_orders(d, &mut plan, &["--quant"], "duplicate");
}

#[test]
fn budget_must_admit_each_run_and_sra_must_reach_vdb() {
    let tmp = mixed();
    let d = tmp.path();
    let mut p = data(d, "plan.json");
    p["libraries"][0]["input_bases"] = json!(199);
    write(d, "plan.json", p.clone());
    run(d, &[], false);
    assert!(!d.join("out/assembly").exists());
    p["libraries"][0]["input_bases"] = json!(0);
    fs::write(d.join("local.sra"), "no archive").unwrap();
    p["libraries"][2]["runs"][0] = json!({"id":"R","source":"sra","taxid":42,"left":"local.sra"});
    write(d, "plan.json", p);
    assert!(cli(
        d,
        &["coassemble", "--plan", "plan.json", "-o", "vdb"],
        false
    )
    .contains("VDB"));
    assert!(!d.join("vdb").exists());
}

#[cfg(unix)]
#[test]
fn mixed_sra_spots_and_changed_decoded_inserts() {
    let tmp = mixed();
    let d = tmp.path();
    build_vdb(d);
    let bases = archive_pair(d);
    fs::write(d.join("local.sra"), "mixed").unwrap();
    let mut p = data(d, "plan.json");
    p["libraries"][1]["input_bases"] = json!(0);
    p["libraries"][1]["runs"]
        .as_array_mut()
        .unwrap()
        .push(json!({"source":"sra","id":"local","left":"local.sra","taxid":42}));
    write(d, "plan.json", p);
    run(d, &["--quant"], true);
    let s = data(d, "out/summary.json");
    let archive = &s["assembly"]["libraries"][1]["runs"][1];
    assert_eq!(archive["source"], "sra");
    assert_eq!(archive["pairs"], 8);
    assert_eq!(archive["singletons"], 1);
    assert_eq!(s["quantification"][1]["fit"]["fragments"], 409);
    assert_eq!(s["provenance"]["vdb"]["remote_access"], false);
    run(d, &["--quant", "--resume"], true);
    fs::write(d.join("bases"), bases.replacen("ATG", "ATT", 1)).unwrap();
    assert!(run(d, &["--quant", "--resume"], false).contains("decoded archive reads changed"));
    assert_eq!(s, data(d, "out/summary.json"));
    assert!(!d.join("remote-request").exists());
}

#[test]
fn late_pair_in_interleaved_library_has_both_mates_and_correct_orientation() {
    use sha2::{Digest, Sha256};
    let tmp = mixed();
    let d = tmp.path();
    let mut plan = data(d, "plan.json");
    let left = get(d, "1.fq");
    let right = get(d, "2.fq");
    let first = |fq: &str| fq.lines().take(4).collect::<Vec<_>>().join("\n");
    fs::write(d.join("pair.fq"), interleave(first(&left), first(&right))).unwrap();
    let mut leaf = plan["libraries"][0].clone();
    leaf["input_bases"] = json!(0);
    fs::write(d.join("a.fq"), get(d, "a.fq").repeat(10)).unwrap();
    plan["libraries"][0] = leaf;
    let flower = &mut plan["libraries"][1];
    flower["trim"] = json!("off");
    flower["runs"] =
        json!([{"source":"fastq","id":"p","taxid":42,"left":"pair.fq","interleaved":true}]);
    write(d, "plan.json", plan);
    run(d, &["--quant"], true);
    let mut hash = Sha256::new();
    hash.update([1]);
    for fq in [&right, &left] {
        hash.update(100u64.to_le_bytes());
        hash.update(fq.lines().nth(1).unwrap());
        hash.update([b'I'; 100]);
    }
    let s = data(d, "out/summary.json");
    assert_eq!(
        s["assembly"]["libraries"][1]["runs"][0]["replay_sha256"],
        format!("{:x}", hash.finalize())
    );
    assert_eq!(s["assembly"]["report"]["input_records"], 11090);
    assert_eq!(s["quantification"][1]["fit"]["fragments"], 1);
}

#[test]
fn repeated_sample_keeps_protocols_separate_and_plan_edits_fail() {
    let tmp = mixed();
    let d = tmp.path();
    let mut plan = data(d, "plan.json");
    plan["libraries"][1]["sample"] = json!("s-leaf");
    plan["libraries"][1]["tissue"] = json!("leaf");
    write(d, "plan.json", plan.clone());
    run(d, &["--quant"], true);
    let saved = data(d, "out/summary.json");
    let fits = &saved["quantification"];
    assert_eq!(fits[0]["sample"], fits[1]["sample"]);
    assert_ne!(fits[0]["groups"], fits[1]["groups"]);
    plan["libraries"][1]["orientation"] = json!("forward");
    write(d, "plan.json", plan);
    run(d, &["--quant", "--resume"], false);
    products(d, "bad", false);
    assert_eq!(saved, data(d, "out/summary.json"));
}

#[path = "workflow_support/products.rs"]
mod saved_products;

#[path = "workflow_support/coassemble.rs"]
mod providers;

#[test]
fn interleaved_libraries_cannot_share_one_mate_stream() {
    let t = mixed();
    let d = t.path();
    let mut p = data(d, "plan.json");
    for (i, id) in [(1, "flower"), (2, "root")] {
        p["libraries"][i] = library(
            id,
            id,
            "PE",
            json!([{
                "source":"fastq","left":format!("{id}.pairs"),"interleaved":true,"taxid":42,"id":id
            }]),
        );
    }
    let left = get(d, "1.fq");
    let right = get(d, "2.fq");
    fs::write(
        d.join("flower.pairs"),
        interleave(left.clone(), right.clone()),
    )
    .unwrap();
    let change = |s: &str| s.replace('A', "G");
    for (l, r) in [
        (left.clone(), change(&right)),
        (change(&left), right.clone()),
    ] {
        fs::write(d.join("root.pairs"), interleave(l, r)).unwrap();
        reject_both_orders(d, &mut p, &["--quant"], "duplicate");
    }
    fs::write(
        d.join("root.pairs"),
        interleave(change(&left), change(&right)),
    )
    .unwrap();
    run(d, &["--quant"], true);
}

#[cfg(unix)]
#[test]
fn byte_distinct_sra_with_same_decoded_spots_is_duplicate() {
    let t = mixed();
    let d = t.path();
    build_vdb(d);
    fs::write(d.join("bases"), &sequence()[..250]).unwrap();
    let mut p = data(d, "plan.json");
    p["libraries"][1] = archive(d, "flower");
    p["libraries"][2] = archive(d, "root");
    for budget in [496, 0] {
        p["libraries"][1]["input_bases"] = json!(budget);
        write(d, "plan.json", p.clone());
        let err = run(d, &["--quant"], false);
        assert!(err.contains("duplicate"), "{err}");
        assert!(!d.join("out/assembly").exists());
    }
    p["libraries"][2]["input_bases"] = json!(248);
    write(d, "plan.json", p.clone());
    fs::write(d.join("root.sra"), "late").unwrap();
    let err = run(d, &["--quant"], false);
    assert!(err.contains("SRA spot 49"), "{err}");
    assert!(!d.join("out/assembly").exists());
    fs::write(d.join("root.sra"), "mixed").unwrap();
    assert!(run(d, &["--quant"], false).contains("duplicate"));
    assert!(!d.join("out/assembly").exists());
    fs::write(d.join("root.sra"), "prefix").unwrap();
    run(d, &["--quant"], true);
    assert!(!d.join("remote-request").exists());
}

#[test]
fn paired_duplicates_ignore_mate_label_convention() {
    let t = mixed();
    let d = t.path();
    let mut plan = data(d, "plan.json");
    plan["libraries"][2] = library(
        "root",
        "root",
        "PE",
        json!([{"id":"copy","taxid":42,"source":"fastq","left":"L","right":"R"}]),
    );
    let left = get(d, "1.fq").replace("/1\n", " 1:N:0:A\n");
    let right = get(d, "2.fq").replace("/2\n", " 2:N:0:A\n");
    for (l, r) in [
        (left.clone(), right.clone()),
        (left.clone(), right.replace("III", "HHH")),
        (left.replace("III", "HHH"), right.clone()),
    ] {
        fs::write(d.join("L"), l).unwrap();
        fs::write(d.join("R"), r).unwrap();
        reject_both_orders(d, &mut plan, &[], "duplicate");
    }
    fs::write(d.join("L"), left.replace("@p", "@other")).unwrap();
    fs::write(d.join("R"), right.replace("@p", "@other")).unwrap();
    run(d, &["--quant"], true);
}

#[test]
fn complementary_mates_across_technical_runs() {
    let t = mixed();
    let d = t.path();
    let mut p = data(d, "plan.json");
    let records = |side| {
        get(d, &format!("{side}.fq"))
            .lines()
            .take(8)
            .map(|line| format!("{line}\n"))
            .collect::<String>()
    };
    let left = records(1);
    let right = records(2);
    fs::write(d.join("L"), left).unwrap();
    p["libraries"][1] = library("flower", "flower", "SE", json!([se_run("L")]));
    p["libraries"][2]["runs"] = json!([se_run("R0"), se_run("R1")]);
    for r in [right.clone(), right.replace("/2\n", " 2:N:0:A\n")] {
        let (a, b) = r.split_at(r.find("@p1").unwrap());
        fs::write(d.join("R0"), a).unwrap();
        fs::write(d.join("R1"), b).unwrap();
        reject_both_orders(d, &mut p, &[], "complementary");
    }
    fs::write(d.join("R1"), get(d, "R1").replace("@p1", "@other")).unwrap();
    run(d, &["--quant"], true);
}

#[test]
fn duplicate_run_budget_prefixes() {
    let t = mixed();
    let d = t.path();
    fs::write(d.join("a.fq"), get(d, "b.fq").repeat(2)).unwrap();
    let mut p = data(d, "plan.json");
    for _ in 0..2 {
        write(d, "plan.json", p.clone());
        let err = run(d, &[], false);
        assert!(err.contains("duplicate"), "{err}");
        assert!(!d.join("out").exists());
        p["libraries"][0]["runs"].as_array_mut().unwrap().reverse();
    }
}

#[test]
fn joined_library_cannot_reenter_as_a_run() {
    let t = mixed();
    let d = t.path();
    let mut p = data(d, "plan.json");
    p["libraries"].as_array_mut().unwrap().swap(0, 1);
    p["libraries"][1]["input_bases"] = json!(0);
    fs::write(d.join("root.fq"), get(d, "a.fq") + &get(d, "b.fq")).unwrap();
    reject_both_orders(d, &mut p, &[], "duplicate");
    // Only the concatenated admitted reads agree. Neither complete run,
    // complete library nor individual run prefix is duplicated.
    p["libraries"][1]["input_bases"] = json!(100101);
    let prefix = |path| {
        get(d, path)
            .lines()
            .take(2000)
            .map(|s| format!("{s}\n"))
            .collect::<String>()
    };
    fs::write(d.join("root.fq"), prefix("a.fq") + &prefix("b.fq")).unwrap();
    reject_both_orders(d, &mut p, &[], "duplicate");
}

#[cfg(unix)]
#[test]
fn mixed_archive_rejects_each_complete_conversion() {
    let t = mixed();
    let d = t.path();
    build_vdb(d);
    let (left, right) = converted_spots(d);
    let mut p = data(d, "plan.json");
    p["libraries"][2] = archive(d, "mixed");
    reject_both_orders(d, &mut p, &[], "duplicate");
    fs::write(d.join("joined"), interleave(left, right)).unwrap();
    let mut pe = se_run("joined");
    pe["interleaved"] = json!(true);
    p["libraries"][1]["runs"] = json!([pe]);
    reject_both_orders(d, &mut p, &[], "duplicate");
    for file in ["root.fq", "1.fq", "2.fq"] {
        p["libraries"][1] = library("flower", "flower", "SE", json!([se_run(file)]));
        reject_both_orders(d, &mut p, &[], "duplicate");
    }
    fs::write(d.join("2.fq"), get(d, "2.fq").replacen("III", "IJI", 1)).unwrap();
    run(d, &["--quant"], true);
    run(d, &["--quant", "--resume"], true);
}

#[test]
fn one_run_cannot_repeat_or_complement_its_own_library() {
    for mates in [false, true] {
        technical_copies(mates, false);
    }
}

#[test]
fn differently_split_copies_in_one_library() {
    technical_copies(false, true);
}

#[test]
fn differently_split_mates_in_one_library() {
    technical_copies(true, true);
}

#[cfg(unix)]
#[test]
fn singleton_spots_cannot_reenter_as_pairs() {
    let t = mixed();
    let d = t.path();
    build_vdb(d);
    let bases = archive_pair(d);
    // VDB prefix rows 42..49, skipping technical row 43. Singletons at
    // 47 and 49 shift the final biological pair across FASTQ boundaries.
    let mut fq = String::new();
    for (i, end) in b"LRLRLRLRLLRL".iter().enumerate() {
        let seq = if *end == b'L' {
            &bases[..124]
        } else {
            &bases[126..]
        };
        fq += &format!("@p{}/{}\n{seq}\n+\n{}\n", i / 2, 1 + i % 2, "I".repeat(124));
    }
    let mut p = data(d, "plan.json");
    p["libraries"][2] = archive(d, "prefix");
    let mut pe = se_run("joined");
    pe["interleaved"] = json!(true);
    p["libraries"][1]["runs"] = json!([pe]);
    fs::write(d.join("joined"), &fq).unwrap();
    reject_both_orders(d, &mut p, &[], "duplicate");
    fs::write(d.join("joined"), fq.replacen("III", "IJI", 1)).unwrap();
    run(d, &["--quant"], true);
}

#[cfg(unix)]
#[test]
fn archive_cannot_reenter_as_unsuffixed_alternating_singles() {
    let t = mixed();
    let d = t.path();
    build_vdb(d);
    let (left, right) = converted_spots(d);
    let alternating = interleave(left, right)
        .replace("/1\n", "\n")
        .replace("/2\n", "\n");
    let mut p = data(d, "plan.json");
    p["libraries"][1] = archive(d, "pairs");
    fs::write(d.join("root.fq"), &alternating).unwrap();
    reject_both_orders(d, &mut p, &[], "duplicate");
    fs::write(d.join("root.fq"), alternating.replacen("III", "IJI", 1)).unwrap();
    run(d, &["--quant"], true);
}

#[cfg(unix)]
#[test]
fn mixed_joins_respect_named_and_scored_segments() {
    for change_name in [true, false] {
        mixed_evidence(change_name);
    }
}

#[test]
fn capped_join_resumes_hashing_after_each_run_boundary() {
    let tmp = mixed();
    let d = tmp.path();
    let mut p = data(d, "plan.json");
    p["libraries"][0]["runs"] = json!([se_run("A"), se_run("B"), se_run("C")]);
    p["libraries"][0]["input_bases"] = json!(25); // shares 9, 8, 8
    let record = |id, label| format!("@{id}/{label}\nACGT\n+\nIIII\n");
    let block = |ids: &str, label| ids.chars().map(|id| record(id, label)).collect::<String>();
    write(d, "plan.json", p);
    for runs in [
        ["abx", "cd", "efy"],
        ["ab", "cdx", "ef"],
        ["ab", "cd", "efx"],
    ] {
        for (name, ids) in ["A", "B", "C"].into_iter().zip(runs) {
            fs::write(d.join(name), block(ids, 1)).unwrap();
        }
        for (label, reason) in [(1, "duplicate"), (2, "complementary")] {
            fs::write(d.join("root.fq"), block("abcdef", label)).unwrap();
            let err = cli(
                d,
                &["coassemble", "--plan", "plan.json", "-o", "out", "-t", "4"],
                false,
            );
            assert!(err.contains(reason), "{err}");
            assert!(!d.join("out").exists());
        }
    }
}

#[test]
fn fastq_batches_keep_plan_order_and_retry_after_late_failures() {
    let tmp = mixed();
    let d = tmp.path();
    let mut p = data(d, "plan.json");
    let root = get(d, "root.fq");
    for i in 3..9 {
        let id = format!("extra{i}");
        fs::write(d.join(&id), root.replace("@root", &format!("@{id}"))).unwrap();
        let mut lib = library(&id, &id, "SE", json!([se_run(&id)]));
        lib["input_bases"] = json!(150);
        p["libraries"].as_array_mut().unwrap().push(lib);
    }
    write(d, "plan.json", p);
    let parallel = [
        "coassemble",
        "--plan",
        "plan.json",
        "-t",
        "4",
        "-o",
        "parallel",
        "--quant",
    ];
    let later = get(d, "extra6");
    let earlier = get(d, "extra5");
    let last = get(d, "extra8");
    // Earlier read error beats a later duplicate. The invalid score is
    // beyond the admitted prefix and must still abort before publication.
    fs::write(d.join("extra6"), &root).unwrap();
    fs::write(d.join("extra5"), format!("{earlier}@bad\nA\n+\n \n")).unwrap();
    let err = cli(d, &parallel, false);
    assert!(
        err.contains("validate run extra5") && err.contains("invalid Phred"),
        "{err}"
    );
    assert!(!d.join("parallel").exists());
    fs::write(d.join("extra5"), earlier).unwrap();
    let err = cli(d, &parallel, false);
    assert!(err.contains("duplicate read file content"), "{err}");
    assert!(!d.join("parallel").exists());
    fs::write(d.join("extra6"), later).unwrap();
    fs::write(d.join("extra8"), root.replace("\n+", "\n+copy")).unwrap();
    let err = cli(d, &parallel, false);
    assert!(err.contains("duplicate decoded read stream"), "{err}");
    assert!(!d.join("parallel").exists());

    fs::write(d.join("extra8"), last).unwrap();
    cli(d, &parallel, true);
    run(d, &["--quant"], true);
    let a = data(d, "out/summary.json");
    let b = data(d, "parallel/summary.json");
    assert_eq!(a["provenance"]["resolved"], b["provenance"]["resolved"]);
    assert_eq!(a["assembly"]["libraries"], b["assembly"]["libraries"]);
    assert_eq!(a["quantification"], b["quantification"]);
    for q in a["quantification"].as_array().unwrap() {
        for table in ["transcripts", "groups"] {
            let name = q[table].as_str().unwrap();
            assert_eq!(
                get(d, &format!("out/quant/{name}")),
                get(d, &format!("parallel/quant/{name}"))
            );
        }
    }
}
