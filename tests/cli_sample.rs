//! Offline, synthetic bulk RNA libraries through the public CLI.
use serde_json::{json, Value};
use std::{fs, path::Path, process::Command};

fn invoke(dir: &Path, name: &str, extra: &[&str], expected: bool) -> String {
    with_dump(dir, name, ".", extra, expected)
}

fn with_dump(dir: &Path, name: &str, dump: &str, extra: &[&str], expected: bool) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .env("PATH", dir)
        .args([
            "sample",
            "--manifest",
            "sample.json",
            "-o",
            name,
            "--taxdump",
            dump,
            "-t",
            "1",
        ])
        .args(extra)
        .output()
        .unwrap();
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert_eq!(
        out.status.code(),
        Some(if expected { 0 } else { 1 }),
        "{stderr}"
    );
    stderr
}

fn summary(dir: &Path, name: &str) -> Value {
    serde_json::from_slice(&fs::read(dir.join(name).join("summary.json")).unwrap()).unwrap()
}

fn dna(mut seed: u32, n: usize) -> String {
    (0..n)
        .map(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            b"ACGT"[(seed >> 30) as usize] as char
        })
        .collect()
}

fn library() -> tempfile::TempDir {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut seed = 123u32;
    let mut base = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        b"ACGT"[(seed >> 30) as usize] as char
    };
    let mut seq: String = (0..80).map(|_| base()).collect();
    seq.push_str("GTG");
    for _ in 0..130 {
        loop {
            let codon: String = (0..3).map(|_| base()).collect();
            if !matches!(codon.as_str(), "TAA" | "TAG" | "TGA" | "ATG") {
                seq.push_str(&codon);
                break;
            }
        }
    }
    seq.push_str("TAA");
    seq.extend((0..80).map(|_| base()));
    fs::write(
        d.join("control.fa"),
        format!(">control\n{}\n", &seq[100..181]),
    )
    .unwrap();
    for (name, tail) in [("z", "AGATCGGAAGAGC"), ("a", "GGGGGGGGGG")] {
        let mut reads = String::new();
        for start in 0..=seq.len() - 120 {
            let (suffix, q) = if start % 3 == 0 {
                (tail, "I".repeat(tail.len()))
            } else if start % 3 == 1 {
                ("ACGT", "!!!!".to_string())
            } else {
                ("", "".into())
            };
            reads += &format!(
                "@r{start}\n{}{suffix}\n+\n{}{q}\n",
                &seq[start..start + 120],
                "I".repeat(120)
            );
        }
        reads += "@short\nNNNNNN\n+\nIIIIII\n";
        fs::write(d.join(name), reads).unwrap();
    }
    fs::write(d.join("sample.json"),json!({"sample":"sample1","library":"A","library_type":"bulk-rna","layout":"SE","taxid":990,
        "runs":[{"id":"Z","left":"z"},{"id":"A","left":"a"}]}).to_string()).unwrap();
    fs::write(d.join("merged.dmp"), "990 | 991 |\n991 | 993 |\n").unwrap();
    fs::write(d.join("nodes.dmp"),"1|1|no rank||0|0|1|0|\n2|1|domain||0|0|11|0|\n992|2|species||0|0|11|1|\n993|992|strain||0|0|0|1|\n").unwrap();
    fs::write(
        d.join("names.dmp"),
        "992 | Sample species | | scientific name |\n",
    )
    .unwrap();
    tmp
}

fn prepare_dump(d: &Path, output: &str, success: bool) -> String {
    let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("scripts/prepare_sample_taxdump.py");
    let result = Command::new("python3")
        .arg("-B")
        .arg(script)
        .current_dir(d)
        .args(["--taxdump", ".", "--taxids", "ids", "-o", output])
        .output()
        .unwrap();
    let error = String::from_utf8(result.stderr).unwrap();
    assert_eq!(result.status.success(), success, "{error}");
    error
}

fn offline_lineage(d: &Path, name: &str) {
    let root = d.join(name);
    fs::create_dir_all(root.join("hmms")).unwrap();
    fs::write(
        root.join("dataset.cfg"),
        format!("name={name}\ncreation_date=2026-01-01\nnumber_of_BUSCOs=1\n"),
    )
    .unwrap();
    fs::write(root.join("ancestral"), ">0at99\nMKIWTYLEVHPQCPDSKTAF\n").unwrap();
    fs::write(root.join("scores_cutoff"), "0at99 10\n").unwrap();
    let mut hmm = String::from(
        "HMMER3/f\nNAME 0\nLENG 20\nALPH amino\nHMM A C D E F G H I K L M N P Q R S T V W Y\n",
    );
    for i in 1..=20 {
        hmm += &format!("{i} 0.01{}\n", " 7.56".repeat(19));
    }
    fs::write(root.join("hmms/0at99.hmm"), hmm + "//\n").unwrap();
}

#[test]
fn compact_taxdump_preserves_ancestry_marker_policies_and_seals() {
    use sha2::{Digest, Sha256};
    let tmp = library();
    let d = tmp.path();
    fs::write(d.join("ids"), "990\n997\n991\n990\n").unwrap();
    fs::write(
        d.join("merged.dmp"),
        "990 |\t991 |\r\n991 |\u{2003}993 |\n999 | 998 |\n",
    )
    .unwrap();
    let nodes = fs::read_to_string(d.join("nodes.dmp")).unwrap();
    fs::write(
        d.join("nodes.dmp"),
        nodes + "997|2|species||0|0|11|0|more|\n998|2|species||0|0|11|0|\n",
    )
    .unwrap();
    fs::write(d.join("names.dmp"), "1|root||scientific name|\n2|Bacteria||scientific name|\n992|Sample species||scientific name|\n992|Old name||synonym|\n993|Strain α||scientific name|\n998|Unrelated||scientific name|\n").unwrap();
    prepare_dump(d, "compact", true);
    let log: Value =
        serde_json::from_slice(&fs::read(d.join("compact/provenance.json")).unwrap()).unwrap();
    assert_eq!(log["resolved"], json!({"990":993,"991":993,"997":997}));
    assert_eq!(log["requested_count"], 3);
    assert_eq!(log["resolved_count"], 2);
    assert_eq!(log["outputs"]["nodes.dmp"]["rows"], 5);
    assert_eq!(log["outputs"]["names.dmp"]["rows"], 4);
    assert_eq!(log["outputs"]["merged.dmp"]["rows"], 2);
    for (key, dir) in [("inputs", "."), ("outputs", "compact")] {
        for (name, meta) in log[key].as_object().unwrap() {
            let path = if name == "taxids" { "ids" } else { name };
            let raw = fs::read(d.join(dir).join(path)).unwrap();
            assert_eq!(meta["bytes"], raw.len());
            assert_eq!(meta["rows"], raw.split_inclusive(|&b| b == b'\n').count());
            assert_eq!(meta["sha256"], format!("{:x}", Sha256::digest(raw)));
        }
    }
    for name in ["bacteria_odb12", "sample_species_odb12", "custom_odb12"] {
        offline_lineage(d, name);
    }
    fs::write(d.join("mapping"), "992\tcustom_odb12\n").unwrap();
    for (flags, lineage) in [
        (["--lineage-mode", "broad"], "bacteria_odb12"),
        (["--lineage-mode", "specific"], "sample_species_odb12"),
        (["--lineage-map", "mapping"], "custom_odb12"),
    ] {
        let mut args = vec!["--db-dir", ".", "--require-markers"];
        args.extend(flags);
        let full = format!("full-{lineage}");
        let small = format!("small-{lineage}");
        invoke(d, &full, &args, true);
        with_dump(d, &small, "compact", &args, true);
        let a = summary(d, &full);
        let b = summary(d, &small);
        let mut taxonomy = a["provenance"]["taxonomy"].clone();
        assert_eq!(taxonomy["selected"]["name"], lineage);
        assert_eq!(taxonomy["genetic_code"], 11);
        for file in ["nodes.dmp", "names.dmp", "merged.dmp"] {
            assert_eq!(
                taxonomy["snapshot_sha256"][file],
                log["inputs"][file]["sha256"]
            );
            taxonomy["snapshot_sha256"][file] = log["outputs"][file]["sha256"].clone();
        }
        assert_eq!(taxonomy, b["provenance"]["taxonomy"]);
        assert_eq!(a["assembly"]["runs"], b["assembly"]["runs"]);
        for key in ["products", "quantification", "markers"] {
            assert_eq!(a[key], b[key]);
        }
        for stage in ["assembly", "quant", "products", "markers"] {
            let outputs = &a["stages"][stage]["outputs"];
            for (name, meta) in outputs.as_object().unwrap() {
                if name != "report.tsv" {
                    assert_eq!(meta, &b["stages"][stage]["outputs"][name]);
                }
            }
        }
        args.push("--resume");
        with_dump(d, &small, "compact", &args, true);
        assert!(invoke(d, &small, &args, false).contains("stale sample"));
    }
    let names = d.join("compact/names.dmp");
    fs::write(
        &names,
        fs::read_to_string(&names).unwrap() + "992|extra||synonym|\n",
    )
    .unwrap();
    assert!(with_dump(
        d,
        "small-bacteria_odb12",
        "compact",
        &["--db-dir", ".", "--require-markers", "--resume"],
        false
    )
    .contains("stale sample"));
}

#[test]
fn compact_taxdump_fails_closed_and_preserves_destinations() {
    let tmp = library();
    let d = tmp.path();
    fs::write(d.join("ids"), "990\n").unwrap();
    fs::create_dir(d.join("existing")).unwrap();
    fs::write(d.join("existing/nodes.dmp"), "keep").unwrap();
    for name in [".", "nodes.dmp", "existing"] {
        assert!(prepare_dump(d, name, false).contains("already exists"));
    }
    assert_eq!(
        fs::read_to_string(d.join("existing/nodes.dmp")).unwrap(),
        "keep"
    );
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink("missing", d.join("link")).unwrap();
        assert!(prepare_dump(d, "link", false).contains("already exists"));
        assert!(!d.join("missing").exists());
    }
    for (file, text, error) in [
        ("ids", "", "empty"),
        ("ids", "-1", "invalid taxid"),
        ("ids", "0", "invalid taxid"),
        ("ids", "990\x1c", "invalid taxid"),
        ("ids", "4294967296", "invalid taxid"),
        ("ids", "990\n555", "cannot resolve"),
        ("merged.dmp", "990|991|\n991|990|", "cycle"),
        ("merged.dmp", "990|991|\n990|993|", "duplicate"),
        ("merged.dmp", "990|\x1d993|", "invalid taxid"),
        ("nodes.dmp", "993|0|strain||0|0|0|1|", "parent"),
        ("nodes.dmp", "993|1|strain||0|0|0|1|", "missing"),
        (
            "nodes.dmp",
            "1|1|root||0|0|1|0|\n993|\x1f1|strain||0|0|0|1|",
            "invalid parent",
        ),
        (
            "nodes.dmp",
            "1|1|root||0|0|1|0|\n993|1|strain||0|0|0|1\x1e|",
            "inheritance",
        ),
        ("nodes.dmp", "993|1|strain||0|0|0|2|", "inheritance"),
        ("nodes.dmp", "993|1|strain||0|0|x|1|", "nuclear code"),
        (
            "nodes.dmp",
            "993|1|strain||0|0|0|1|\n1|993|root||0|0|1|0|",
            "root",
        ),
        (
            "nodes.dmp",
            "993|992|strain||0|0|0|1|\n992|993|species||0|0|11|0|",
            "cycle",
        ),
        (
            "names.dmp",
            "992|X||scientific name|\n992|Y||scientific name|",
            "duplicate",
        ),
    ] {
        let path = d.join(file);
        let original = fs::read(&path).unwrap();
        fs::write(&path, text).unwrap();
        let err = prepare_dump(d, "bad", false);
        assert!(err.contains(error), "{err}");
        assert!(!d.join("bad").exists());
        assert_eq!(fs::read_to_string(&path).unwrap(), text);
        fs::write(path, original).unwrap();
    }
    fs::remove_file(d.join("merged.dmp")).unwrap();
    fs::write(d.join("ids"), "993").unwrap();
    assert!(prepare_dump(d, "merged.dmp", false).contains("optional"));
    prepare_dump(d, "compact", true);
    assert!(!d.join("compact/merged.dmp").exists());
}

#[test]
fn compact_taxdump_reserves_absent_merged_file_through_directory_alias() {
    let tmp = library();
    let d = tmp.path();
    let full = d.join("full");
    fs::create_dir(&full).unwrap();
    for name in ["nodes.dmp", "names.dmp"] {
        fs::rename(d.join(name), full.join(name)).unwrap();
    }
    fs::write(full.join("ids"), "993\n").unwrap();
    let manifest = fs::read_to_string(d.join("sample.json")).unwrap();
    fs::write(d.join("sample.json"), manifest.replace("990", "993")).unwrap();
    with_dump(d, "run", "full", &[], true);

    // Exercise a case alias where available and a symlink on case-sensitive Unix.
    #[cfg(unix)]
    if !d.join("FULL").exists() {
        std::os::unix::fs::symlink("full", d.join("FULL")).unwrap();
    }
    let output = if d.join("FULL").exists() {
        "../FULL/merged.dmp"
    } else {
        "../full/merged.dmp"
    };
    assert!(prepare_dump(&full, output, false).contains("optional"));
    assert!(!full.join("merged.dmp").exists());
    with_dump(d, "run", "full", &["--resume"], true);
    with_dump(d, "fresh", "full", &[], true);
}

#[test]
fn streamed_assembly_and_quant_reject_malformed_qualities_before_publication() {
    use mintx_io::{reads::Reads, Record};
    use mintx_v3::{assemble_stream, quant::quantify_stream, Config, Library};

    let tmp = library();
    let d = tmp.path();
    let left = d.join("a");
    let out = d.join("assembled.fa");
    let mut config = Config::new(&left, &out);
    config.report = Some(d.join("report.tsv"));
    let fasta = d.join("catalog.fa");
    let map = d.join("map.tsv");
    let tx = d.join("transcripts.tsv");
    let groups = d.join("groups.tsv");
    fs::write(&fasta, format!(">t\n{}\n", dna(123, 40))).unwrap();
    fs::write(
        &map,
        format!("{}\nt\tt\t40\t0\n", mintx_v3::representatives::MAP_HEADER),
    )
    .unwrap();
    for (paired, bad) in [(false, 1), (true, 1), (true, 2)] {
        for len in [1, 41] {
            let stream = || {
                let mut sent = false;
                Reads::from_fragments(move |fragment| {
                    if sent {
                        return Ok(false);
                    }
                    sent = true;
                    let mate = |i| Record {
                        id: format!("read/{i}"),
                        seq: dna(123, 40).into_bytes(),
                        qual: Some(vec![b'I'; if i == bad { len } else { 40 }]),
                    };
                    fragment.left = mate(1);
                    fragment.right = paired.then(|| mate(2));
                    Ok(true)
                })
            };
            let assembly = assemble_stream(&config, stream()).err().unwrap();
            let quant = quantify_stream(
                &fasta,
                Library::new(&left, None),
                stream(),
                &tx,
                1,
                &map,
                &groups,
            )
            .err()
            .unwrap();
            for error in [assembly, quant] {
                assert!(
                    format!("{error:#}")
                        .contains(&format!("mate {bad} has 40 bases and {len} quality scores")),
                    "{error:#}"
                );
            }
            for path in [&out, config.report.as_ref().unwrap(), &tx, &groups] {
                assert!(!path.exists());
            }
        }
    }
}

#[test]
fn sample_counts_shared_fragments_once_and_keeps_unsupported_targets() {
    let tmp = library();
    let d = tmp.path();
    let prefix = dna(789, 180);
    let mut reads = String::new();
    // Two equal-length targets with ten unique reads apiece. Another
    // twenty reads match both equally, so an equal split is a fixed point.
    for seed in [924, 72] {
        let seq = format!("{prefix}{}", dna(seed, 240));
        reads += &format!("@r\n{seq}\n+\n{}\n", "I".repeat(seq.len())).repeat(10);
    }
    reads += &format!("@shared\n{}\n+\n{}\n", &prefix[30..150], "I".repeat(120)).repeat(20);
    // 24-mers support assembly with k=19 but have no 25-base placement seed.
    let third = dna(9876, 240);
    for start in 0..=216 {
        reads += &format!(
            "@short\n{}\n+\n{}\n",
            &third[start..start + 24],
            "I".repeat(24)
        )
        .repeat(3);
    }
    let q = sample_fit(d, &reads, "19");
    assert_eq!(q["fragments"], 691);
    assert_eq!(q["assigned"], 40);
    assert_eq!(q["unique"], 20);
    assert_eq!(q["ambiguous"], 20);
    assert_eq!(q["unassigned"], 651);
    assert_eq!(q["assignment_fraction"], 40.0 / 691.0);
    assert_eq!(q["unique_fraction"], 20.0 / 691.0);
    assert_eq!(q["unique_fraction_of_assigned"], 0.5);
    assert_eq!(q["transcripts"], 3);
    assert_eq!(q["groups"], 3);
    assert_eq!(q["zero_tpm"], 1);
    assert_eq!(q["zero_group_tpm"], 1);
    assert_eq!(q["iterations"], 2);
    assert_eq!(q["converged"], true);
    assert_eq!(
        q["bias"]["neutral_reason"],
        "too few unambiguous fragments or distinct starts"
    );
    for key in ["end1_strength", "end2_strength", "gc_strength"] {
        assert_eq!(q["bias"][key], 0.0);
    }
    let table = fs::read_to_string(d.join("out/quant/transcripts.tsv")).unwrap();
    let mut rows: Vec<_> = table
        .lines()
        .skip(1)
        .map(|row| row.split('\t').skip(3).collect::<Vec<_>>())
        .collect();
    rows.sort();
    assert_eq!(rows[0], ["0.000000", "0.000000", "0", "0"]);
    for row in &rows[1..] {
        assert_eq!(row, &["500000.000000", "20.000000", "10", "20"]);
    }
}

#[test]
fn sample_reports_null_conditional_fraction_when_nothing_is_assigned() {
    let tmp = library();
    let seq = dna(9876, 240);
    let mut reads = String::new();
    for start in 0..=216 {
        reads += &format!(
            "@short\n{}\n+\n{}\n",
            &seq[start..start + 24],
            "I".repeat(24)
        )
        .repeat(3);
    }
    let q = sample_fit(tmp.path(), &reads, "19");
    assert_eq!(q["fragments"], 651);
    assert_eq!(q["assigned"], 0);
    assert_eq!(q["assignment_fraction"], 0.0);
    assert_eq!(q["unique_fraction"], 0.0);
    assert!(q.get("unique_fraction_of_assigned").unwrap().is_null());
}

#[test]
fn sample_reports_applied_sequence_and_gc_strengths() {
    let tmp = library();
    let d = tmp.path();
    let mut reads = String::new();
    for i in 0..5 {
        let seq = dna(302015 * i + 497, 640);
        for start in (0..=550).step_by(2) {
            let window = &seq[start..start + 90];
            let gc = window.bytes().filter(|b| matches!(b, b'G' | b'C')).count();
            let copies = (if window.starts_with('G') { 6 } else { 1 })
                * (if window.ends_with('A') { 3 } else { 1 })
                * (if gc >= 45 { 2 } else { 1 });
            reads += &format!("@r\n{window}\n+\n{}\n", "I".repeat(90)).repeat(copies);
        }
    }
    let q = sample_fit(d, &reads, "25");
    assert_eq!(q["unique"], 7342);
    assert_eq!(q["ambiguous"], 0);
    assert_eq!(q["iterations"], 0);
    assert_eq!(q["converged"], true);
    assert_eq!(q["bias"]["mode"], "auto");
    assert_eq!(q["bias"]["neutral_reason"], Value::Null);
    for (key, strength) in [
        ("end1_strength", 1.),
        ("end2_strength", 0.851466),
        ("gc_strength", 0.916503),
    ] {
        assert!(
            (q["bias"][key].as_f64().unwrap() - strength).abs() < 0.0000005,
            "{q}"
        );
    }
}

// Compare the integrated report and both tables with a separate fixed-catalog
// fit. Disabling sample trimming keeps the two read streams identical.
fn sample_fit(d: &Path, reads: &str, k: &str) -> Value {
    fs::write(d.join("a"), reads).unwrap();
    fs::write(
        d.join("sample.json"),
        json!({"sample":"S","library":"A","library_type":"bulk-rna","layout":"SE","taxid":990,
        "runs":[{"id":"A","left":"a"}]})
        .to_string(),
    )
    .unwrap();
    invoke(d, "out", &["--trim", "off", "-k", k], true);
    let q = summary(d, "out")["quantification"].clone();
    let fit = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(d)
        .env("PATH", d)
        .args([
            "quant",
            "--transcripts",
            "out/assembly/full.fa",
            "-1",
            "a",
            "-t",
            "1",
            "--representative-map",
            "out/assembly/map.tsv",
            "--representative-quant",
            "groups.tsv",
            "--seq-bias",
            "--gc-bias",
            "-o",
            "transcripts.tsv",
        ])
        .output()
        .unwrap();
    let log = String::from_utf8(fit.stderr).unwrap();
    assert!(fit.status.success(), "{log}");
    assert!(
        log.contains(&format!(
            "{} of {} fragments assigned, {} EM iterations",
            q["assigned"], q["fragments"], q["iterations"]
        )),
        "{log}"
    );
    assert_eq!(
        q["converged"],
        !log.contains("EM reached its iteration limit")
    );
    if q["bias"]["neutral_reason"].is_null() {
        let strength = |key: &str| q["bias"][key].as_f64().unwrap();
        assert!(
            log.contains(&format!(
                "applied bias strengths: sequence end 1={:.6}, sequence end 2={:.6}, GC={:.6}",
                strength("end1_strength"),
                strength("end2_strength"),
                strength("gc_strength")
            )),
            "{log}"
        );
    }
    for table in ["transcripts.tsv", "groups.tsv"] {
        assert_eq!(
            fs::read(d.join("out/quant").join(table)).unwrap(),
            fs::read(d.join(table)).unwrap()
        );
    }
    q
}

#[test]
fn combined_qc_coding_quantification_and_resume() {
    let tmp = library();
    let d = tmp.path();
    let args = ["--contaminants", "control.fa"];
    invoke(d, "out", &args, true);
    let data = summary(d, "out");
    assert_eq!(data["provenance"]["short_study"], mintx_v3::SHORT_STUDY);
    assert_eq!(data["provenance"]["fragment_clipping"], "post_overlap_v1");
    let tax = &data["provenance"]["taxonomy"];
    assert_eq!(tax["merged_from"], json!([990, 991]));
    assert_eq!(tax["taxid"], 993);
    assert_eq!(tax["species"], "Sample species");
    assert_eq!(tax["genetic_code"], 11);
    assert_eq!(tax["organism"], "prokaryote");
    assert_eq!(tax["candidates"][0], "bacteria_odb12.2");
    assert_eq!(data["markers"]["status"], "unavailable");
    let report = &data["assembly"]["report"];
    for key in [
        "correction",
        "deep_support",
        "keep_short_fragments",
        "prune_shallow_fragments",
    ] {
        assert!(report[key].is_boolean(), "{key}");
    }
    assert_eq!(report["correction"], false);
    assert_eq!(report["genetic_code"], 11);
    assert_eq!(report["orf_starts"], "table");
    let qc = &data["assembly"]["runs"];
    assert_eq!(qc[0]["run"], "A");
    assert_eq!(qc[0]["before"]["short_lt_25"], 1);
    assert_eq!(qc[0]["before"]["reads_with_n"], 1);
    assert_eq!(qc[0]["after"]["reads_with_n"], 0);
    assert!(qc[0]["poly_g_bases"].as_u64().unwrap() > 0);
    assert!(qc[1]["adapter_bases"].as_u64().unwrap() > 0);
    assert!(qc[1]["quality_bases"].as_u64().unwrap() > 0);
    let q = &data["quantification"];
    assert_eq!(
        q["fragments"],
        qc[0]["after"]["reads"].as_u64().unwrap() * 2
    );
    assert_eq!(
        q["assigned"],
        q["unique"].as_u64().unwrap() + q["ambiguous"].as_u64().unwrap()
    );
    assert!(q["unique"].as_u64().unwrap() > 100);
    assert_eq!(q["bias"]["mode"], "auto");
    assert_eq!(q["strandedness"]["call"], "insufficient");
    assert_eq!(data["products"]["contamination"]["flagged"], 1);
    assert_eq!(data["products"]["complete"], 1);
    let read = |name: &str| fs::read_to_string(d.join("out").join(name)).unwrap();
    let protein = read("products/proteins.fa");
    assert!(protein.lines().nth(1).unwrap().starts_with('M'));
    assert!(protein.contains("code=11 starts=table"));
    assert!(!read("assembly/graph.gfa").is_empty());
    let original = read("assembly/stage.json");
    let resume = ["--contaminants", "control.fa", "--resume"];
    let lock = fs::File::open(d.join("out/run.json")).unwrap();
    lock.try_lock().unwrap();
    assert!(invoke(d, "out", &resume, false).contains("sample already in use"));
    drop(lock);
    let log = invoke(d, "out", &resume, true);
    assert!(log.contains("verified quant"));
    assert_eq!(data, summary(d, "out"));
    let plan = read("run.json");
    let mut old: Value = serde_json::from_str(&plan).unwrap();
    old.as_object_mut().unwrap().remove("fragment_clipping");
    fs::write(d.join("out/run.json"), old.to_string()).unwrap();
    assert!(invoke(d, "out", &resume, false).contains("stale sample"));
    assert_eq!(data, summary(d, "out"));
    fs::write(d.join("out/run.json"), plan).unwrap();
    // A killed process can leave an unsealed work directory behind.
    fs::create_dir(d.join("out/.in-progress-aborted")).unwrap();
    for p in ["summary.json", "quant", "markers"] {
        fs::rename(d.join("out").join(p), d.join(p)).unwrap();
    }
    let log = invoke(d, "out", &resume, true);
    assert!(log.contains("verified products") && log.contains("running quant"));
    assert_eq!(read("assembly/stage.json"), original);
    assert_eq!(summary(d, "out")["quantification"], *q);
    assert!(invoke(d, "out", &args, false).contains("new output directory"));
    assert!(invoke(
        d,
        "out",
        &["--resume", "--trim", "off", "--contaminants", "control.fa"],
        false
    )
    .contains("stale"));
    fs::write(d.join("out/products/orfs.tsv"), "replaced").unwrap();
    assert!(invoke(d, "out", &resume, false).contains("damaged checkpoint"));
    assert_eq!(read("products/orfs.tsv"), "replaced");
    let mut raw = fs::read(d.join("a")).unwrap();
    raw[1] = b'X';
    fs::write(d.join("a"), raw).unwrap();
    assert!(invoke(d, "out", &resume, false).contains("stale sample"));
}

#[test]
fn compressed_products_replay_and_match_plain_outputs() {
    use sha2::{Digest, Sha256};
    use std::io::Read;

    let tmp = library();
    let d = tmp.path();
    invoke(d, "plain", &["--contaminants", "control.fa"], true);
    let args = ["--gzip", "--contaminants", "control.fa"];
    invoke(d, "gz", &args, true);
    let plain = summary(d, "plain");
    let gz = summary(d, "gz");
    assert_eq!(gz["provenance"]["gzip"], true);
    assert_eq!(plain["provenance"]["gzip"], false);
    for field in ["products", "markers", "quantification"] {
        assert_eq!(plain[field], gz[field]);
    }
    assert_eq!(plain["assembly"]["runs"], gz["assembly"]["runs"]);
    let mut count = 0;
    for stage in ["assembly", "products", "quant", "markers"] {
        let files = &gz["stages"][stage]["outputs"];
        let root = d.join("gz").join(stage);
        let seal: Value =
            serde_json::from_slice(&fs::read(root.join("stage.json")).unwrap()).unwrap();
        assert_eq!(seal["body"]["outputs"], *files);
        for (name, metadata) in files.as_object().unwrap() {
            count += 1;
            let base = name.strip_suffix(".gz").unwrap();
            assert!(!root.join(base).exists());
            let encoded = fs::read(root.join(name)).unwrap();
            assert!(encoded.starts_with(&[31, 139]));
            assert_eq!(metadata["bytes"], encoded.len());
            assert_eq!(
                metadata["sha256"],
                format!("{:x}", Sha256::digest(&encoded))
            );
            let mut decoded = String::new();
            flate2::read::MultiGzDecoder::new(&encoded[..])
                .read_to_string(&mut decoded)
                .unwrap();
            let original = fs::read_to_string(d.join("plain").join(stage).join(base)).unwrap();
            if base == "report.tsv" {
                let stable = |rows: &str| {
                    rows.lines()
                        .filter(|row| !row.contains("_ms\t"))
                        .collect::<Vec<_>>()
                        .join("\n")
                };
                assert_eq!(stable(&original), stable(&decoded));
            } else {
                assert_eq!(original, decoded, "{stage}/{base}");
            }
        }
    }
    assert_eq!(count, 13);
    let resume = ["--gzip", "--contaminants", "control.fa", "--resume"];
    invoke(d, "gz", &resume, true);
    assert_eq!(summary(d, "gz"), gz);
    assert!(invoke(
        d,
        "gz",
        &["--contaminants", "control.fa", "--resume"],
        false
    )
    .contains("stale sample"));
    // Simulate a stop after assembly and replay all compressed inputs.
    for path in ["products", "markers", "quant", "summary.json"] {
        fs::rename(d.join("gz").join(path), d.join(path)).unwrap();
    }
    let log = invoke(d, "gz", &resume, true);
    assert!(log.contains("verified assembly") && log.contains("running products"));
    let rebuilt = summary(d, "gz");
    for key in ["products", "quantification", "markers"] {
        assert_eq!(rebuilt[key], gz[key]);
    }
    for sibling in [
        "assembly/full.fa",
        "markers/markers.tsv",
        "markers/completeness.tsv.gz",
    ] {
        let file = d.join("gz").join(sibling);
        fs::write(&file, "unrelated").unwrap();
        assert!(invoke(d, "gz", &resume, false).contains("unexpected stage output"));
        assert_eq!(fs::read_to_string(&file).unwrap(), "unrelated");
        fs::remove_file(file).unwrap();
    }
    let damaged = d.join("gz/quant/transcripts.tsv.gz");
    fs::write(&damaged, b"truncated").unwrap();
    assert!(invoke(d, "gz", &resume, false).contains("damaged checkpoint"));
    assert_eq!(fs::read(damaged).unwrap(), b"truncated");
    assert_eq!(summary(d, "gz"), rebuilt);
}

#[test]
fn production_marker_requirement_and_invalid_scratch_fail_before_output() {
    let tmp = library();
    let d = tmp.path();
    fs::create_dir(d.join("db")).unwrap();
    for flags in [
        &["--require-markers"][..],
        &["--require-markers", "--db-dir", "db"],
    ] {
        assert!(invoke(d, "out", flags, false).contains("matching offline lineage"));
        assert!(!d.join("out").exists());
    }
    for path in ["a", "missing"] {
        assert!(
            invoke(d, "out", &["--scratch-dir", path], false).contains("invalid scratch directory")
        );
        assert!(!d.join("out").exists());
    }
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
#[test]
fn sample_budget_controls_scratch_and_is_part_of_resume_contract() {
    use std::os::unix::fs::symlink;

    let tmp = library();
    let d = tmp.path();
    let physical = d.join("spills");
    fs::create_dir(&physical).unwrap();
    symlink(&physical, d.join("scratch")).unwrap();
    // Repeated visits to one edge make enough encoded runs to fill a
    // disk block while keeping the graph and fixture small.
    let mut reads = fs::read_to_string(d.join("z")).unwrap();
    reads += &format!("@repeat\n{}\n+\n{}\n", "C".repeat(128), "I".repeat(128)).repeat(3200);
    fs::write(d.join("z"), reads).unwrap();
    assert!(
        invoke(d, "out", &["--max-memory", "1"], false).contains("--max-memory budget exhausted")
    );
    assert!(!d.join("out").exists());
    invoke(
        d,
        "out",
        &["--max-memory", "96M", "--scratch-dir", "scratch"],
        true,
    );
    let data = summary(d, "out");
    assert_eq!(data["provenance"]["scratch_dir"], "scratch");
    assert_eq!(
        data["provenance"]["scratch_path"],
        json!(physical.canonicalize().unwrap())
    );
    assert_eq!(data["provenance"]["max_memory_bytes"], 96 << 20);
    let report = &data["assembly"]["report"];
    assert_eq!(report["max_memory_bytes"], 96 << 20);
    assert!(report["fragment_scratch_bytes"].as_u64().unwrap() > 0);
    assert_eq!(report["fragment_storage"], "disk");
    assert_eq!(fs::read_dir(d.join("scratch")).unwrap().count(), 0);
    invoke(d, "unlimited", &[], true);
    assert_eq!(
        summary(d, "unlimited")["quantification"],
        data["quantification"]
    );
    for path in [
        "assembly/full.fa",
        "assembly/map.tsv",
        "quant/transcripts.tsv",
        "quant/groups.tsv",
    ] {
        assert_eq!(
            fs::read(d.join("out").join(path)).unwrap(),
            fs::read(d.join("unlimited").join(path)).unwrap()
        );
    }
    invoke(
        d,
        "out",
        &[
            "--max-memory",
            "96MiB",
            "--scratch-dir",
            "scratch",
            "--resume",
        ],
        true,
    );
    for (limit, scratch) in [("128M", "scratch"), ("96M", ".")] {
        let log = invoke(
            d,
            "out",
            &["--max-memory", limit, "--scratch-dir", scratch, "--resume"],
            false,
        );
        assert!(log.contains("stale sample"), "{log}");
    }
    let replacement = d.join("replacement");
    fs::create_dir(&replacement).unwrap();
    fs::remove_file(d.join("scratch")).unwrap();
    symlink(&replacement, d.join("scratch")).unwrap();
    let resume = [
        "--max-memory",
        "96M",
        "--scratch-dir",
        "scratch",
        "--resume",
    ];
    let error = invoke(d, "out", &resume, false);
    assert!(error.contains("stale sample"), "{error}");
    assert_eq!(fs::read_dir(&replacement).unwrap().count(), 0);
    assert_eq!(summary(d, "out"), data);
    // Interrupt after products, before the second scratch-using stage.
    for file in ["summary.json", "markers", "quant"] {
        fs::rename(d.join("out").join(file), d.join(file)).unwrap();
    }
    let error = invoke(d, "out", &resume, false);
    assert!(
        error.contains("stale sample") && !error.contains("running quant"),
        "{error}"
    );
    assert!(!d.join("out/quant").exists());
    assert_eq!(fs::read_dir(replacement).unwrap().count(), 0);
    fs::remove_file(d.join("scratch")).unwrap();
    symlink(&physical, d.join("scratch")).unwrap();
    let log = invoke(d, "out", &resume, true);
    assert!(
        log.contains("verified products") && log.contains("running quant"),
        "{log}"
    );
    assert_eq!(summary(d, "out")["quantification"], data["quantification"]);
    // Budget check runs against the named cache before fingerprinting or decoding it.
    let cache = d
        .join("db/completeness")
        .join(mintx_v3::completeness::FORMAT);
    fs::create_dir_all(&cache).unwrap();
    fs::File::create(cache.join("bacteria_odb12.2.idx"))
        .unwrap()
        .set_len(128 << 20)
        .unwrap();
    let error = invoke(
        d,
        "large",
        &["--max-memory", "96M", "--db-dir", "db", "--require-markers"],
        false,
    );
    assert!(
        error.contains("budget exhausted loading completeness index"),
        "{error}"
    );
    assert!(!d.join("large").exists());
}

#[test]
fn unavailable_markers_reject_reserved_tables_on_resume() {
    let tmp = library();
    let d = tmp.path();
    invoke(d, "out", &[], true);
    let original = summary(d, "out");
    assert_eq!(original["markers"]["status"], "unavailable");
    for name in [
        "markers.tsv",
        "completeness.tsv",
        "markers.tsv.gz",
        "completeness.tsv.gz",
    ] {
        let path = d.join("out/markers").join(name);
        fs::write(&path, "unrelated results").unwrap();
        let error = invoke(d, "out", &["--resume"], false);
        assert!(
            error.contains("unexpected stage output") && error.contains(name),
            "{error}"
        );
        assert_eq!(fs::read_to_string(&path).unwrap(), "unrelated results");
        assert_eq!(summary(d, "out"), original);
        fs::remove_file(path).unwrap();
    }
    invoke(d, "out", &["--resume"], true);
}

#[test]
fn absent_optional_taxdump_input_is_reserved_before_creating_output() {
    let tmp = library();
    let d = tmp.path();
    fs::remove_file(d.join("merged.dmp")).unwrap();
    let manifest = fs::read_to_string(d.join("sample.json")).unwrap();
    fs::write(d.join("sample.json"), manifest.replace("990", "993")).unwrap();
    for path in ["merged.dmp", "./merged.dmp"] {
        let error = invoke(d, path, &[], false);
        assert!(error.contains("overlaps taxdump file"), "{error}");
        assert!(!d.join(path).exists());
    }
    invoke(d, "out", &[], true);
    invoke(d, "out", &["--resume"], true);
    fs::write(d.join("merged.dmp"), "").unwrap();
    assert!(invoke(d, "out", &["--resume"], false).contains("stale sample"));
}

#[cfg(unix)]
#[test]
fn sample_checks_symlink_targets_and_records_the_resolved_path() {
    use std::os::unix::fs::symlink;

    let tmp = library();
    let d = tmp.path();
    let target = d.join("reads-葉.fq");
    let link = d.join("a");
    fs::rename(&link, d.join("original")).unwrap();
    symlink("reads-葉.fq", &link).unwrap();
    let error = invoke(d, "out", &[], false);
    assert!(error.contains("run A input"), "{error}");
    assert!(!d.join("out").exists());
    fs::rename(d.join("original"), &target).unwrap();
    invoke(d, "out", &[], true);
    assert_eq!(
        summary(d, "out")["provenance"]["files"]["a"]["path"],
        json!(target.canonicalize().unwrap())
    );
    invoke(d, "out", &["--resume"], true);
}

// Linux accepts arbitrary non-NUL bytes in filenames. On macOS even
// attempting the rename can fail at the sandbox boundary before APFS.
#[cfg(target_os = "linux")]
#[test]
fn non_utf8_canonical_input_fails_without_panicking_or_creating_output() {
    use std::os::unix::{ffi::OsStrExt, fs::symlink};

    let tmp = library();
    let d = tmp.path();
    let raw = d.join(std::ffi::OsStr::from_bytes(b"reads-\xff.fq"));
    let link = d.join("a");
    fs::rename(&link, &raw).unwrap();
    symlink(&raw, &link).unwrap();
    let error = invoke(d, "out", &[], false);
    assert!(
        error.contains("non-UTF8 canonical input path") && !error.contains("panicked"),
        "{error}"
    );
    assert!(!d.join("out").exists());
}

#[cfg(unix)]
#[test]
fn non_utf8_cli_argument_fails_without_panicking_or_creating_output() {
    use std::os::unix::ffi::OsStrExt;

    let tmp = library();
    let d = tmp.path();
    let bad_path = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(d)
        .args([
            "sample",
            "--manifest",
            "sample.json",
            "-o",
            "out",
            "--db-dir",
        ])
        .arg(std::ffi::OsStr::from_bytes(b"db-\xff"))
        .output()
        .unwrap();
    assert_eq!(bad_path.status.code(), Some(1));
    let log = String::from_utf8(bad_path.stderr).unwrap();
    assert!(log.contains("non-UTF8 sample input path"), "{log}");
    assert!(!d.join("out").exists());
}

#[test]
fn invalid_manifest_or_taxonomy_cannot_create_a_catalog() {
    let tmp = library();
    let d = tmp.path();
    let original = fs::read_to_string(d.join("sample.json")).unwrap();
    for (from, to, message) in [
        ("bulk-rna", "umi", "unsupported library"),
        ("SE", "PE", "incompatible layout"),
        ("\"Z\"", "\"A\"", "duplicate run"),
        ("\"z\"", "\"a\"", "repeated input"),
    ] {
        fs::write(d.join("sample.json"), original.replace(from, to)).unwrap();
        assert!(invoke(d, "bad", &[], false).contains(message));
    }
    fs::write(d.join("sample.json"), original).unwrap();
    fs::write(
        d.join("nodes.dmp"),
        "993|1|species||0|0|8|0|\n1|1|no rank||0|0|1|0|\n",
    )
    .unwrap();
    assert!(invoke(d, "bad", &[], false).contains("unsupported nuclear code 8"));
    fs::write(d.join("merged.dmp"), "990|991|\n991|990|\n").unwrap();
    assert!(invoke(d, "bad", &[], false).contains("cycle"));
    assert!(!d.join("bad").exists());
}

#[test]
fn a_short_first_mate_does_not_hide_invalid_late_qualities() {
    let tmp = library();
    let d = tmp.path();
    fs::write(
        d.join("sample.json"),
        json!({
            "sample":"s", "library":"L", "library_type":"bulk-rna", "layout":"PE", "taxid":990,
            "runs":[{"id":"r","left":"pairs","interleaved":true}]
        })
        .to_string(),
    )
    .unwrap();
    for (name, score, trim) in [("flat", "?", "auto"), ("full", "I", "on")] {
        let mut text = String::new();
        for i in 0..1024 {
            for mate in 1..=2 {
                text += &format!("@{i}/{mate}\nACGTACGTACGTACGT\n+\n{}\n", score.repeat(16));
            }
        }
        text += "@last/1\nACGTACGTACGTAC\n+\nIIIIIIIIIIIIII\n";
        text += "@last/2\nACGTACGTACGTACGT\n+\nIIIIIII IIIIIIII\n";
        fs::write(d.join("pairs"), text).unwrap();
        let err = invoke(d, name, &["--trim", trim], false);
        assert!(err.contains("invalid Phred+33"), "{err}");
        assert!(!d.join(name).join("assembly").exists());
    }
}

#[test]
fn synthetic_quality_and_late_mate_errors_fail_closed() {
    let tmp = library();
    let d = tmp.path();
    let mut text = String::new();
    for i in 0..1030 {
        for mate in 1..=2 {
            let id = if i == 1029 && mate == 2 { 0 } else { i };
            text += &format!("@{id}/{mate}\nACGTCACGTCGACACGTCAC\n+\n????????????????????\n");
        }
    }
    fs::write(d.join("pairs"), text).unwrap();
    fs::write(
        d.join("sample.json"),
        json!({"sample":"sample","library":"L","library_type":"bulk-rna","layout":"PE",
        "taxid":990,"runs":[{"id":"r","left":"pairs","interleaved":true}]})
        .to_string(),
    )
    .unwrap();
    assert!(invoke(d, "bad", &["--trim", "on"], false).contains("per-base qualities"));
    assert!(invoke(d, "late", &[], false).contains("mate ID mismatch"));
    assert!(!d.join("late/assembly").exists());
    assert!(!d.join("late/summary.json").exists());
}

#[test]
fn mate_labels_are_checked_before_fastq_descriptions_are_discarded() {
    let tmp = library();
    let d = tmp.path();
    let template = fs::read_to_string(d.join("a")).unwrap();
    let lines: Vec<_> = template.lines().collect();
    let (records, trailing) = lines.as_chunks::<4>();
    assert!(trailing.is_empty());
    for interleaved in [true, false] {
        let run = if interleaved {
            json!({"id":"r","left":"left","interleaved":true})
        } else {
            json!({"id":"r","left":"left","right":"right"})
        };
        fs::write(
            d.join("sample.json"),
            json!({
                "sample":"sample","library":"L","library_type":"bulk-rna","layout":"PE",
                "taxid":990,"runs":[run]
            })
            .to_string(),
        )
        .unwrap();
        for (name, a, b) in [
            ("reversed", " 2:N:0:1", " 1:N:0:1"),
            ("duplicate", " 1:Y:0:AC", " 1:N:0:AC"),
            ("conflict", "/1 1:N:0:1", "/2 1:N:0:1"),
            ("slash", "/2", "/1"),
            ("valid", " 1:N:0:AC", " 2:N:0:AC"),
        ] {
            let (mut left, mut right) = (String::new(), String::new());
            for entry in records {
                let seq = entry[1];
                let rc = mintx_kmer::reverse_complement_sequence(seq.as_bytes());
                let mate = std::str::from_utf8(&rc).unwrap();
                // Exercise the buffered and wrapped parsers, including an
                // error on R2 when R1 has a valid CASAVA field.
                left += &format!("{}{a}\n{seq}\n+\n{}\n", entry[0], entry[3]);
                let r = format!(
                    "{}{b}\n{}\n{}\n+\n{}\n",
                    entry[0],
                    &mate[..2],
                    &mate[2..],
                    entry[3]
                );
                if interleaved {
                    left += &r;
                } else {
                    right += &r;
                }
            }
            fs::write(d.join("left"), left).unwrap();
            fs::write(d.join("right"), right).unwrap();
            let out = format!("{name}-{interleaved}");
            let log = invoke(d, &out, &[], name == "valid");
            if name != "valid" {
                assert!(log.contains("mate label"), "{log}");
                assert!(!d.join(out).join("assembly").exists());
            }
        }
    }
}

#[test]
fn absent_automatic_lineages_cannot_become_sample_directories() {
    let tmp = library();
    let d = tmp.path();
    let cache = format!("db/completeness/{}", mintx_v3::completeness::FORMAT);
    fs::create_dir_all(d.join(&cache)).unwrap();
    for name in [
        "db/bacteria_odb12.2",
        "db/bacteria_odb12",
        &format!("{cache}/bacteria_odb12.2.idx"),
    ] {
        for resume in [false, true] {
            let mut args = vec!["--db-dir", "db"];
            if resume {
                args.push("--resume");
            }
            let error = invoke(d, name, &args, false);
            assert!(error.contains("overlaps lineage"), "{error}");
            assert!(!d.join(name).exists());
        }
    }
    invoke(d, "out", &["--db-dir", "db"], true);
    invoke(d, "out", &["--db-dir", "db", "--resume"], true);
    assert_eq!(summary(d, "out")["markers"]["status"], "unavailable");
}

#[test]
fn complete_cds_interval_round_trip_handles_nonstandard_starts_stops_and_ties() {
    use mintx_kmer::reverse_complement_sequence;
    use mintx_v3::representatives::{complete_orf, GeneticCode, OrfStarts};
    let cds = format!("GTG{}TAA", "GCC".repeat(99));
    let seq = format!("NN{cds}NNNNN");
    let code = GeneticCode::Bacterial;
    assert!(complete_orf(seq.as_bytes(), code, OrfStarts::Atg).is_none());
    let reverse = reverse_complement_sequence(seq.as_bytes());
    let orf = complete_orf(&reverse, code, OrfStarts::Table).unwrap();
    assert!(orf.reverse && !orf.strand_tie);
    assert_eq!(orf.interval, 5..5 + cds.len());
    assert_eq!(
        reverse_complement_sequence(&reverse[orf.interval]),
        cds.as_bytes()
    );
    let both = [seq.as_bytes(), &reverse].concat();
    let tie = complete_orf(&both, code, OrfStarts::Table).unwrap();
    assert!(tie.strand_tie && !tie.reverse);
    let ciliate = format!("ATG{}TAG{}TGA", "GCA".repeat(58), "GCA".repeat(42));
    assert!(complete_orf(ciliate.as_bytes(), GeneticCode::Standard, OrfStarts::Atg).is_none());
    let orf = complete_orf(ciliate.as_bytes(), GeneticCode::Ciliate, OrfStarts::Atg).unwrap();
    assert_eq!(orf.interval, 0..ciliate.len());
    assert_eq!(GeneticCode::Ciliate.translate(b"TAG"), Some(b'Q'));
}

fn plant(dir: &Path, platform: &str) -> Value {
    fs::write(dir.join("nodes.dmp"),
        "1|1|no rank||0|0|1|0|\n2759|1|domain||0|0|1|0|\n33090|2759|clade||0|0|0|1|\n3702|33090|species||0|0|0|1|\n").unwrap();
    fs::write(
        dir.join("names.dmp"),
        "3702|Arabidopsis thaliana||scientific name|\n33090|Viridiplantae||scientific name|\n",
    )
    .unwrap();
    json!({"sample":"leaf","library_type":"bulk-rna","taxid":3702,
        "long":{"library":"L","platform":platform,"runs":[{"id":"B","path":"b.fa"},{"id":"A","path":"a.fq.gz"}]}})
}

fn decoded(dir: &Path, name: &str) -> String {
    use std::io::Read;
    let mut text = String::new();
    mintx_io::open_text(&dir.join(name))
        .unwrap()
        .read_to_string(&mut text)
        .unwrap();
    text
}

#[test]
fn long_sample_matches_standalone_consensus_quantification_and_products() {
    use std::io::Write;
    for platform in ["pacbio", "ont-cdna", "ont-drna", "auto"] {
        let tmp = tempfile::tempdir().unwrap();
        let d = tmp.path();
        let manifest = plant(d, platform);
        fs::write(d.join("sample.json"), manifest.to_string()).unwrap();
        let mut coding = dna(97, 1500);
        for i in (0..coding.len()).step_by(3) {
            if matches!(&coding[i..i + 3], "TAA" | "TGA" | "TAG") {
                coding.replace_range(i..i + 3, "TTT");
            }
        }
        let truth = format!("CCCATG{coding}TAAAGATCGGAAGAGCGGGGGGGGGGCCC");
        fs::write(
            d.join("control.fa"),
            format!(">control\n{}\n", &truth[100..200]),
        )
        .unwrap();
        let mut draft = truth.clone();
        if platform == "pacbio" {
            draft.push_str(&"A".repeat(32));
        }
        let mut other = String::new();
        if platform == "ont-drna" {
            draft.replace_range(600..601, "N");
            for i in 0..4 {
                other += &format!(">v{i}\n{}\n", &truth[300 + i..1300]);
            }
        }
        let a = format!("@a\n{draft}\n+\n{}\n", "!".repeat(draft.len()));
        let b = format!(">b\n{draft}\n{other}");
        let mut writer = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        writer.write_all(a.as_bytes()).unwrap();
        fs::write(d.join("a.fq.gz"), writer.finish().unwrap()).unwrap();
        fs::write(d.join("b.fa"), &b).unwrap();
        fs::write(d.join("all"), format!("{a}{b}")).unwrap();
        let cli = |args: &[&str]| {
            let out = Command::new(env!("CARGO_BIN_EXE_mintx"))
                .current_dir(d)
                .env("PATH", d)
                .args(args)
                .args(["--long", "all", "--long-platform", platform, "-t", "1"])
                .output()
                .unwrap();
            assert!(out.status.success(), "{out:?}");
        };
        cli(&[
            "assemble",
            "-o",
            "full.fa",
            "--long-evidence",
            "long-evidence.tsv",
            "--report",
            "report.tsv",
        ]);
        cli(&[
            "long-quant",
            "--transcripts",
            "full.fa",
            "-o",
            "transcripts.tsv",
            "--representatives",
            "representatives.fa",
            "--representative-map",
            "map.tsv",
            "--representative-quant",
            "groups.tsv",
        ]);
        let flags = [
            "--gzip",
            "--contaminants",
            "control.fa",
            "--scratch-dir",
            ".",
        ];
        invoke(d, "out", &flags, true);
        let out = d.join("out");
        for (stage, names) in [
            (
                "assembly",
                &["full.fa", "long-evidence.tsv", "report.tsv"][..],
            ),
            (
                "long-quant",
                &[
                    "transcripts.tsv",
                    "representatives.fa",
                    "map.tsv",
                    "groups.tsv",
                ][..],
            ),
        ] {
            for name in names {
                assert_eq!(
                    decoded(&out, &format!("{stage}/{name}.gz")),
                    decoded(d, name),
                    "{platform} {name}"
                );
            }
        }
        let s = summary(d, "out");
        let plan = &s["provenance"];
        assert_eq!(plan["mode"], "long");
        assert_eq!(plan["taxonomy"]["species"], "Arabidopsis thaliana");
        assert_eq!(plan["taxonomy"]["genetic_code"], 1);
        assert_eq!(
            plan["long_policy"]["assembly"]["polish"],
            platform == "ont-drna"
        );
        assert_eq!(
            plan["long_policy"]["assembly"]["trim_polya"],
            platform == "pacbio"
        );
        assert_eq!(plan["long_policy"]["quantification"]["trim_polya"], false);
        let assembly = &s["assembly"];
        let runs = &assembly["long_runs"];
        assert_eq!(runs[0]["run"], "A");
        assert_eq!(runs[0]["source"], "fastq");
        assert_eq!(runs[1]["source"], "fasta");
        assert_eq!(runs[0]["bases"], draft.len());
        use sha2::{Digest, Sha256};
        let hash = Sha256::new()
            .chain_update((draft.len() as u64).to_le_bytes())
            .chain_update(draft.as_bytes())
            .finalize();
        assert_eq!(runs[0]["replay_sha256"], format!("{hash:x}"));
        assert_eq!(
            runs[0]["reads_with_ambiguity"],
            u64::from(draft.contains('N'))
        );
        assert_eq!(runs[1]["replay_sha256"].as_str().unwrap().len(), 64);
        assert_eq!(assembly["report"]["long_platform"], platform);
        assert!(assembly.get("runs").is_none() && assembly["report"].get("k").is_none());
        assert!(s.get("quantification").is_none() && !out.join("quant").exists());
        assert!(!out.join("assembly/graph.gfa.gz").exists());
        assert_eq!(
            s["long_quantification"]["reads"],
            assembly["report"]["long_records"]
        );
        assert_eq!(s["long_quantification"]["groups"], 1);
        assert_eq!(s["products"]["contamination"]["flagged"], 1);
        assert_eq!(s["products"]["complete"], 1);
        assert!(decoded(&out, "products/cds.fa.gz").contains(&format!("ATG{coding}TAA")));
        assert!(decoded(&out, "products/proteins.fa.gz").contains("\nM"));
        assert_eq!(s["markers"]["status"], "unavailable");
        if platform == "pacbio" {
            assert_eq!(assembly["report"]["long_trimmed_bases"], 64);
        }
        if platform == "ont-drna" {
            assert_eq!(assembly["report"]["long_polished_records"], 1);
            assert_eq!(assembly["long_passes"], 3);
        }
        let log = invoke(d, "out", &[&flags[..], &["--resume"]].concat(), true);
        assert!(log.contains("verified long-quant") && !log.contains("running "));
        assert_eq!(summary(d, "out"), s);
    }
}

#[test]
fn long_only_validates_stage_order_inputs_and_sealed_outputs() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut manifest = plant(d, "ont-cdna");
    manifest["long"]["runs"] = json!([{"id":"r","path":"b.fa"}]);
    fs::write(d.join("sample.json"), manifest.to_string()).unwrap();
    fs::write(d.join("b.fa"), format!(">r\n{}\n", dna(4, 700)).repeat(3)).unwrap();
    for args in [
        &["--require-markers"][..],
        &["--trim", "on"],
        &["-k", "21"],
        &["--max-memory", "1"],
    ] {
        invoke(d, "bad", args, false);
        assert!(!d.join("bad").exists());
    }
    invoke(d, "out", &[], true);
    let out = d.join("out");
    let saved = summary(d, "out");
    fs::remove_file(out.join("summary.json")).unwrap();
    fs::rename(out.join("long-quant"), out.join(".in-progress-abandoned")).unwrap();
    assert!(invoke(d, "out", &["--resume"], false).contains("out-of-order"));
    for stage in ["products", "markers"] {
        fs::rename(out.join(stage), d.join(stage)).unwrap();
    }
    let log = invoke(d, "out", &["--resume"], true);
    assert!(log.contains("verified assembly") && log.contains("running long-quant"));
    assert!(out.join(".in-progress-abandoned/stage.json").exists());
    assert_eq!(
        summary(d, "out")["long_quantification"],
        saved["long_quantification"]
    );
    assert!(invoke(d, "out", &["--resume", "--gzip"], false).contains("stale sample"));
    for path in ["assembly/graph.gfa", "long-quant/groups.tsv.gz", "quant"] {
        let stale = out.join(path);
        fs::write(&stale, "user").unwrap();
        invoke(d, "out", &["--resume"], false);
        assert_eq!(fs::read_to_string(&stale).unwrap(), "user");
        fs::remove_file(stale).unwrap();
    }
    for path in [
        "long-quant/groups.tsv",
        "long-quant/representatives.fa",
        "assembly/long-evidence.tsv",
    ] {
        let file = out.join(path);
        let original = fs::read(&file).unwrap();
        fs::write(&file, "damaged").unwrap();
        assert!(invoke(d, "out", &["--resume"], false).contains("damaged checkpoint"));
        assert_eq!(fs::read_to_string(&file).unwrap(), "damaged");
        fs::write(file, original).unwrap();
    }
    fs::write(d.join("b.fa"), format!(">r\n{}\n", dna(8, 700)).repeat(3)).unwrap();
    assert!(invoke(d, "out", &["--resume"], false).contains("stale sample"));
}

#[test]
#[cfg(any(unix, windows))]
fn completed_resume_checks_long_input_identity_without_reading_bases() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut manifest = plant(d, "pacbio");
    manifest["long"]["runs"] = json!([{"id":"r","path":"b.fa"}]);
    fs::write(d.join("sample.json"), manifest.to_string()).unwrap();
    let path = d.join("b.fa");
    fs::write(&path, format!(">r\n{}\n", dna(4, 700)).repeat(3)).unwrap();
    // On relatime mounts, a future mtime keeps subsequent reads observable.
    #[cfg(unix)]
    fs::File::options()
        .write(true)
        .open(&path)
        .unwrap()
        .set_modified(std::time::SystemTime::now() + std::time::Duration::from_secs(3600))
        .unwrap();
    invoke(d, "out", &[], true);
    let saved = summary(d, "out");
    let stamp = &saved["provenance"]["files"]["b.fa"];
    assert!(stamp["identity"].is_array());
    #[cfg(unix)]
    let last_read = path.metadata().unwrap().accessed().unwrap();
    // A mandatory Windows byte-range lock permits querying file information
    // but prevents even a single fingerprinting pass through a new handle.
    #[cfg(windows)]
    let _locked = {
        use sha2::{Digest, Sha256};
        let fallback = stamp["identity"][2] == 0;
        if fallback {
            assert_eq!(
                stamp["sha256"],
                format!("{:x}", Sha256::digest(fs::read(&path).unwrap()))
            );
        } else {
            assert!(stamp.get("sha256").is_none());
        }
        let file = fs::File::open(&path).unwrap();
        file.lock().unwrap();
        assert!(fs::read(&path).is_err());
        if fallback {
            // Without ChangeTime the external read lock must block the
            // required digest. Resume succeeds once the input is readable.
            assert!(invoke(d, "out", &["--resume"], false).contains("b.fa"));
            None
        } else {
            Some(file)
        }
    };
    #[cfg(unix)]
    assert!(stamp.get("sha256").is_none());
    let log = invoke(d, "out", &["--resume"], true);
    assert!(log.contains("verified long-quant") && !log.contains("running "));
    #[cfg(unix)]
    assert_eq!(path.metadata().unwrap().accessed().unwrap(), last_read);
    assert_eq!(summary(d, "out"), saved);
}

#[test]
fn long_reads_cannot_double_as_the_contaminant_panel() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut manifest = plant(d, "pacbio");
    manifest["long"]["runs"] = json!([{"id":"r","path":"b.fa"}]);
    fs::write(d.join("sample.json"), manifest.to_string()).unwrap();
    let reads = format!(">r\n{}\n", dna(4, 700)).repeat(3);
    fs::write(d.join("b.fa"), &reads).unwrap();
    fs::hard_link(d.join("b.fa"), d.join("hard.fa")).unwrap();
    #[cfg(unix)]
    std::os::unix::fs::symlink("b.fa", d.join("link.fa")).unwrap();
    for panel in [
        "b.fa",
        "hard.fa",
        #[cfg(unix)]
        "link.fa",
    ] {
        let log = invoke(d, "bad", &["--contaminants", panel], false);
        assert!(log.contains("repeated input"), "{log}");
        assert!(!d.join("bad").exists());
        assert_eq!(fs::read_to_string(d.join(panel)).unwrap(), reads);
    }
}

#[test]
fn network_run_paths_fail_before_file_lookup_or_vdb_loading() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut base = plant(d, "pacbio");
    base["long"]["runs"] = json!([{"id":"L1","path":"b.fa"}]);
    fs::write(d.join("b.fa"), ">r\nACGT\n").unwrap();
    fs::write(d.join("s.fq"), "@s\nACGT\n+\nIIII\n").unwrap();
    for path in [
        "//server/share/reads.fa",
        r"\\server\share\reads.fq",
        r"\\?\UNC\server\share\reads.sra",
        r"\\?\unc\server\share\reads.sralite",
        r"\/server/share/reads.fq",
        r"\\.\UNC\server\share\reads.fq",
    ] {
        let mut long = base.clone();
        long["long"]["runs"][0]["path"] = json!(path);
        let mut hybrid = long.clone();
        hybrid["short"] = json!({"library":"S","layout":"SE","runs":[{"id":"S1","left":"s.fq"}]});
        let mut paired = base.clone();
        paired["short"] =
            json!({"library":"S","layout":"PE","runs":[{"id":"P1","left":"s.fq","right":path}]});
        let short = json!({"sample":"leaf","taxid":3702,"library_type":"bulk-rna",
            "library":"S","layout":"SE","runs":[{"id":"S1","left":path}]});
        for (m, id) in [(short, "S1"), (long, "L1"), (hybrid, "L1"), (paired, "P1")] {
            fs::write(d.join("sample.json"), m.to_string()).unwrap();
            for args in [&[][..], &["--resume"]] {
                let log = invoke(d, "bad", args, false);
                assert!(
                    log.contains(&format!("expected a local file path for run {id}")),
                    "{log}"
                );
                assert!(log.contains("network paths are unsupported"), "{log}");
                assert!(!d.join("bad").exists());
            }
        }
    }
}

#[test]
fn long_declarations_and_each_run_fail_closed() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let manifest = plant(d, "pacbio");
    let data = format!(">a\n{}\n", dna(1, 500)).repeat(2);
    fs::write(d.join("b.fa"), &data).unwrap();
    fs::hard_link(d.join("b.fa"), d.join("alias")).unwrap();
    fs::write(d.join("SRR123"), &data).unwrap();
    let write = |m: &Value| fs::write(d.join("sample.json"), m.to_string()).unwrap();
    let mut one = manifest.clone();
    one["long"]["runs"] = json!([{"id":"a","path":"b.fa"}]);
    for (key, value) in [
        ("/long", json!(["L", "pacbio", [{"id":"x","path":"b.fa"}]])),
        ("/long/runs", json!([["x", "b.fa"]])),
        ("/long/platform", json!("ont")),
        ("/long/platform", Value::Null),
        ("/long/library", json!(" ")),
        ("/library_type", json!("single-cell")),
        ("/long/runs", json!([])),
        ("/long/runs/0/path", json!("-")),
        ("/long/runs/0/path", json!("SRR123")),
        (
            "/long/runs/0/path",
            json!("https://example.invalid/reads.fa"),
        ),
        (
            "/long/runs",
            json!([{"id":"x","path":"b.fa","right":"b.fa"}]),
        ),
        (
            "/long/runs",
            json!([{"id":"x","path":"b.fa","interleaved":false}]),
        ),
        (
            "/long/runs",
            json!([{"id":"x","path":"b.fa"},{"id":"x","path":"alias"}]),
        ),
        (
            "/long/runs",
            json!([{"id":"x","path":"b.fa"},{"id":"y","path":"alias"}]),
        ),
    ] {
        let mut invalid = one.clone();
        *invalid.pointer_mut(key).unwrap() = value;
        write(&invalid);
        invoke(d, "bad", &[], false);
        assert!(!d.join("bad").exists(), "{invalid}");
    }
    for extra in [
        json!({"library":"S","layout":"SE","runs":[{"id":"q","left":"alias"}]}),
        json!({"short":{"library":"S","layout":"SE","runs":[{"id":"q","left":"alias"}]}}),
        json!({"short":null}),
        json!({"platform":"pacbio"}),
        json!({"layout":"PE"}),
        json!({"short":{"library":"L","layout":"SE","runs":[{"id":"q","left":"alias"}]}}),
        json!({"short":{"sample":"other","library":"S","layout":"SE","runs":[{"id":"q","left":"b.fa"}]}}),
    ] {
        let mut invalid = one.clone();
        invalid
            .as_object_mut()
            .unwrap()
            .extend(extra.as_object().unwrap().clone());
        write(&invalid);
        invoke(d, "bad", &[], false);
        assert!(!d.join("bad").exists(), "{invalid}");
    }
    for key in ["long", "platform", "path"] {
        let field = format!("\"{key}\":");
        let invalid = one
            .to_string()
            .replace(&field, &format!("{field}null,{field}"));
        fs::write(d.join("sample.json"), invalid).unwrap();
        invoke(d, "bad", &[], false);
        assert!(!d.join("bad").exists());
    }
    let mut two = manifest;
    two["long"]["runs"][1] = json!({"id":"z","path":"z"});
    write(&two);
    for (i, malformed) in [
        "\n",
        ">empty\n",
        ">x\nAC*T\n",
        ">\nACTG\n",
        "@q\nAC\n+\nI\n",
        "@q\nACC\n+\nI I\n",
        "@q/1\nAC\n+\nII\n@q/2\nAC\n+\nII\n",
        ">q/1\nAC\n>q/2\nAC\n",
    ]
    .iter()
    .enumerate()
    {
        fs::write(d.join("z"), malformed).unwrap();
        let name = format!("invalid-{i}");
        let log = invoke(d, &name, &[], false);
        assert!(log.contains("long run"), "{log}");
        assert!(!d.join(&name).join("assembly").exists());
        assert!(!d.join(&name).join("summary.json").exists());
    }
}
