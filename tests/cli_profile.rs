//! Opt-in short-read diagnostics through both CLI workflows, entirely offline.
use mintx_kmer::reverse_complement_sequence;
use serde_json::{json, Value};
use std::{fs, io::Read, path::Path, process::Command};

fn invoke(dir: &Path, args: &[&str], success: bool) -> String {
    let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .env("PATH", dir)
        .env("MINTX_VDB_LIBRARY", dir.join("test-vdb"))
        .args(args)
        .output()
        .unwrap();
    let log = String::from_utf8(result.stderr).unwrap();
    assert_eq!(result.status.success(), success, "{args:?}\n{log}");
    assert!(!log.contains("panicked"), "{log}");
    log
}

// One segregating site in a tiled library. The alternative and reference
// are present on both mates of every overlapping insert. No truth in IDs.
fn library() -> tempfile::TempDir {
    tiled(&[240])
}

fn tiled(positions: &[usize]) -> tempfile::TempDir {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let mut seed = 193u32;
    let seq: String = (0..480)
        .map(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            b"ACGT"[(seed >> 30) as usize] as char
        })
        .collect();
    let (mut left, mut right, mut interleaved) = (String::new(), String::new(), String::new());
    for i in 0..=320 {
        let mut insert = seq.as_bytes()[i..i + 160].to_vec();
        for &pos in positions {
            if (i..i + 160).contains(&pos) && i % 2 == 0 {
                let base = &mut insert[pos - i];
                *base = if *base == b'A' { b'C' } else { b'A' };
            }
        }
        let r1 = std::str::from_utf8(&insert[..100]).unwrap();
        let r2 = String::from_utf8(reverse_complement_sequence(&insert[60..])).unwrap();
        let q = "I".repeat(100);
        let a = format!("@r{i}/1\n{r1}\n+\n{q}\n");
        let b = format!("@r{i}/2\n{r2}\n+\n{q}\n");
        left += &a;
        right += &b;
        interleaved += &a.replace("@r", "@pool_ploidy_8_");
        interleaved += &b.replace("@r", "@pool_ploidy_8_");
    }
    fs::write(d.join("a.fq"), left).unwrap();
    fs::write(d.join("b.fq"), right).unwrap();
    fs::write(d.join("pool_8.fq"), interleaved).unwrap();
    fs::write(d.join("control.fa"), format!(">c\n{seq}\n")).unwrap();
    let manifest = json!({"sample":"unknown","library":"leaf","library_type":"bulk-rna",
        "layout":"PE","taxid":3702,"runs":[{"id":"lane","left":"a.fq","right":"b.fq"}]});
    fs::write(d.join("sample.json"), manifest.to_string()).unwrap();
    dir
}

fn read(dir: &Path, name: &str) -> Vec<u8> {
    let mut bytes = Vec::new();
    mintx_io::open_text(&dir.join(name))
        .unwrap()
        .read_to_end(&mut bytes)
        .unwrap();
    bytes
}

fn report(d: &Path, name: &str) -> Value {
    let doc: Value = serde_json::from_slice(&read(d, name)).unwrap();
    assert_eq!(doc["schema"], 1);
    assert_eq!(doc["kind"], "mintx.short_read_profile");
    assert!(doc["evidence"]["conditional_dosage"].is_object());
    let nearby = &doc["evidence"]["nearby_variation"];
    assert_eq!(nearby.as_object().unwrap().len(), 8);
    let callable = doc["evidence"]["phase"]["windows"]["callable"]
        .as_u64()
        .unwrap();
    assert_eq!(nearby["central_positions"], 7 * callable);
    let metrics = doc["metrics"].as_object().unwrap();
    for key in [
        "expressed_heterozygosity_proxy",
        "expressed_pi",
        "snp_density",
        "maf_median",
        "biallelic_multiple_template_fraction",
        "mate_center_disagreement",
        "mate_error_proxy",
        "phred_expected_error",
        "phred_expected_error_q20",
        "local_phased_haplotypes",
        "expression_dynamic_range",
        "coverage_median",
        "callable_coverage_median",
        "repeat_position_fraction",
        "paralog_homeolog_shared_fraction",
        "alternative_splicing_gap_fraction",
        "allelic_imbalance",
        "ploidy_multiallelic_fraction",
        "pooling_low_maf_fraction",
        "inferred_ploidy",
        "inferred_pooling",
        "degradation_3prime_share",
        "adapter_contamination_fraction",
        "duplicate_fragment_fraction",
        "strandedness_sense_fraction",
    ] {
        assert!(metrics.contains_key(key), "missing {key}");
    }
    for (key, m) in metrics {
        for field in ["unit", "scope", "uncertainty", "denominator_unit"] {
            assert!(
                m[field].as_str().is_some_and(|s| !s.is_empty()),
                "{key} {field}"
            );
        }
        let n = m["denominator"].as_u64().unwrap();
        assert!(m.get("missing_reason").is_some() && m.get("value").is_some());
        if m["value"].is_null() {
            assert!(
                m["missing_reason"].as_str().is_some_and(|s| !s.is_empty()),
                "{key}"
            );
        } else {
            let v = m["value"].as_f64().unwrap();
            assert!(
                n > 0 && v.is_finite() && v >= 0. && m["missing_reason"].is_null(),
                "{key}"
            );
            if m["unit"] == "fraction" {
                assert!(v <= 1., "{key}");
            }
            if let Some(count) = m["numerator"].as_u64() {
                assert_eq!(count as f64 / n as f64, v, "{key}");
            }
        }
    }
    assert!(metrics["inferred_ploidy"]["value"].is_null());
    assert!(metrics["inferred_pooling"]["value"].is_null());
    let reads = &doc["evidence"]["reads"];
    let retained = &metrics["phred_expected_error_q20"];
    let n = reads["scored_bases"].as_u64().unwrap() - reads["low_quality_bases"].as_u64().unwrap();
    assert_eq!(retained["denominator"], n);
    assert_eq!(retained["denominator_unit"], "retained_scored_bases");
    assert_eq!(retained["scope"], "raw_short_read_prefix");
    assert_eq!(retained["unit"], "errors_per_base");
    assert!(retained["numerator"].is_null());
    if n == 0 {
        assert!(retained["value"].is_null());
        assert_eq!(retained["missing_reason"], "no_retained_base_qualities");
        assert_eq!(retained["uncertainty"], "no_evidence");
    } else {
        assert!(retained["value"].as_f64().unwrap() <= 0.01);
        assert_eq!(
            retained["uncertainty"],
            if n < 30 {
                "limited_support"
            } else {
                "descriptive_only"
            }
        );
    }
    let sites = &doc["evidence"]["sites"];
    let n = sites["windows"]["callable"].as_u64().unwrap();
    assert_eq!(
        n,
        ["monomorphic", "biallelic", "multiallelic"]
            .iter()
            .map(|&k| sites[k].as_u64().unwrap())
            .sum::<u64>()
    );
    assert_eq!(metrics["expressed_pi"]["denominator"], n);
    assert_eq!(metrics["snp_density"]["denominator"], n);
    assert_eq!(metrics["maf_median"]["denominator"], sites["biallelic"]);
    let mut total_pi = 0.;
    let mut total_sites = 0;
    for k in [
        "expressed_pi_depth_8_19",
        "expressed_pi_depth_20_49",
        "expressed_pi_depth_ge_50",
    ] {
        let count = metrics[k]["denominator"].as_u64().unwrap();
        total_sites += count;
        total_pi += metrics[k]["value"].as_f64().unwrap_or_default() * count as f64;
    }
    assert_eq!(total_sites, n);
    if n > 0 {
        assert!(
            (total_pi / n as f64 - metrics["expressed_pi"]["value"].as_f64().unwrap()).abs()
                < 1e-12
        );
    }
    doc
}

fn assemble(d: &Path, name: &str, extra: &[&str]) {
    let mut args = vec![
        "assemble", "-1", "a.fq", "-2", "b.fq", "-o", name, "-t", "1",
    ];
    args.extend_from_slice(extra);
    invoke(d, &args, true);
}

fn sample(d: &Path, name: &str, extra: &[&str], success: bool) -> String {
    let mut args = vec![
        "sample",
        "--manifest",
        "sample.json",
        "--organism",
        "eukaryote",
        "--genetic-code",
        "1",
        "-t",
        "1",
        "-o",
        name,
    ];
    args.extend_from_slice(extra);
    invoke(d, &args, success)
}

#[test]
fn profiling_leaves_defaults_unchanged_and_is_label_and_layout_independent() {
    let dir = library();
    let d = dir.path();
    assemble(d, "base/out.fa", &[]);
    assemble(d, "on/out.fa", &["--profile-out", "on/raw.json"]);
    let paths = fs::read_dir(d.join("base"))
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    assert_eq!(paths.len(), 7);
    assert_eq!(fs::read_dir(d.join("on")).unwrap().count(), 8);
    for file in paths {
        let name = file.file_name().into_string().unwrap();
        let stable = |dir| {
            let bytes = read(d, &format!("{dir}/{name}"));
            if name != "out.report.tsv" {
                return bytes;
            }
            bytes
                .split_inclusive(|&x| x == b'\n')
                .filter(|l| !l.split(|&x| x == b'\t').next().unwrap().ends_with(b"_ms"))
                .flatten()
                .copied()
                .collect()
        };
        assert_eq!(stable("on"), stable("base"), "{name}");
    }
    let doc = report(d, "on/raw.json");
    let sites = &doc["evidence"]["sites"];
    assert_eq!(sites["biallelic"], 1);
    assert_eq!(doc["evidence"]["nearby_variation"]["variable_fraction"], 0.);
    assert!(sites["monomorphic"].as_u64().unwrap() > 200);
    assert_eq!(doc["evidence"]["reads"]["pairs"], 321);
    assert_eq!(doc["metrics"]["maf_median"]["value"], 0.5);
    assert_eq!(doc["metrics"]["mate_center_disagreement"]["value"], 0.);
    assert_eq!(
        doc["metrics"]["expressed_heterozygosity_proxy"]["missing_reason"],
        "unknown_number_of_individuals"
    );
    invoke(
        d,
        &[
            "assemble",
            "--interleaved",
            "-i",
            "pool_8.fq",
            "-o",
            "explicit/tx.fa.gz",
            "--no-default-outputs",
            "-t",
            "2",
            "--profile-out",
            "explicit/side.json.gz",
        ],
        true,
    );
    assert_eq!(fs::read_dir(d.join("explicit")).unwrap().count(), 2);
    assert_eq!(read(d, "explicit/side.json.gz"), read(d, "on/raw.json"));
}

#[test]
fn close_substitutions_add_only_blind_evidence() {
    let dir = tiled(&[240, 246]);
    let d = dir.path();
    let combined = [
        "--no-default-outputs",
        "--profile-out",
        "raw.json",
        "--phased-out",
        "alt.fa",
    ];
    assemble(d, "main.fa", &combined);
    let bytes = read(d, "raw.json");
    let doc = report(d, "raw.json");
    let nearby = &doc["evidence"]["nearby_variation"];
    // Seven centers per change, with one shared window and 46 votes per word.
    assert_eq!(nearby["window_count"], 13);
    assert_eq!(nearby["variable_positions"], 14);
    assert!((nearby["pair_difference_sum"].as_f64().unwrap() - 14. * 46. / 91.).abs() < 1e-12);
    assert_eq!(doc["metrics"]["biallelic_site_fraction"]["value"], 0.);
    assert_eq!(doc["metrics"]["expressed_pi"]["value"], 0.);
    assert_eq!(nearby["biallelic_plus_nearby"], nearby["variable_fraction"]);
    assert_eq!(nearby["pi_plus_nearby"], nearby["pi_contribution"]);
    assemble(
        d,
        "profile.fa",
        &["--no-default-outputs", "--profile-out", "again.json"],
    );
    assert_eq!(read(d, "again.json"), bytes);
    assert_eq!(read(d, "main.fa"), read(d, "profile.fa"));
    let alt = read(d, "alt.fa");
    for (donors, ploidy, reason) in [
        ("1", "2", Value::Null),
        ("1", "1", json!("declared_haploid")),
        ("2", "2", json!("pooled_individuals")),
    ] {
        let mut args = combined.to_vec();
        args.extend(["--profile-individuals", donors, "--profile-ploidy", ploidy]);
        assemble(d, "declared.fa", &args);
        let other = report(d, "raw.json");
        assert_eq!(other["evidence"], doc["evidence"]);
        let proxy = &other["metrics"]["expressed_heterozygosity_proxy"];
        assert_eq!(proxy["missing_reason"], reason);
        assert_eq!(
            proxy["value"],
            if reason.is_null() {
                json!(0.)
            } else {
                Value::Null
            }
        );
        assert_eq!(read(d, "declared.fa"), read(d, "main.fa"));
        assert_eq!(read(d, "alt.fa"), alt);
    }
}

#[test]
fn metadata_is_separate_from_raw_measures_and_correction() {
    let dir = library();
    let d = dir.path();
    assemble(
        d,
        "one.fa",
        &[
            "--no-default-outputs",
            "--profile-out",
            "one.json",
            "--correction",
            "on",
            "--profile-individuals",
            "1",
            "--profile-ploidy",
            "2",
            "--profile-strand",
            "sense",
        ],
    );
    assemble(
        d,
        "pool.fa",
        &[
            "--no-default-outputs",
            "--profile-out",
            "pool.json",
            "--correction",
            "off",
            "--profile-individuals",
            "6",
            "--profile-ploidy",
            "4",
            "--profile-strand",
            "antisense",
        ],
    );
    let a = report(d, "one.json");
    let b = report(d, "pool.json");
    assert_eq!(
        a["supplied"],
        json!({"individuals":1,"ploidy":2,"strand":"sense","paired":true})
    );
    assert_eq!(b["supplied"]["individuals"], 6);
    for group in [
        "reads",
        "sites",
        "phase",
        "spectrum_fit",
        "conditional_dosage",
        "nearby_variation",
    ] {
        assert_eq!(a["evidence"][group], b["evidence"][group]);
    }
    assert_eq!(a["metrics"]["expressed_pi"], b["metrics"]["expressed_pi"]);
    assert!(
        a["metrics"]["expressed_heterozygosity_proxy"]["value"]
            .as_f64()
            .unwrap()
            > 0.
    );
    assert_eq!(
        b["metrics"]["expressed_heterozygosity_proxy"]["missing_reason"],
        "pooled_individuals"
    );
}

#[test]
fn conditional_contributions_survive_mate_swap_reversal_and_phasing() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    let mut seed = 82371u32;
    // Both mates see the same physical insert. Vary its start within
    // each locus, keeping one vote per fragment for the isolated SNP.
    let mut pairs = Vec::new();
    for _ in 0..40 {
        let seq: Vec<_> = (0..240)
            .map(|_| {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                b"ACGT"[(seed >> 30) as usize]
            })
            .collect();
        for start in 0..60 {
            let mut insert = seq[start..start + 160].to_vec();
            if start % 3 == 0 {
                let base = &mut insert[110 - start];
                *base = if *base == b'A' { b'C' } else { b'A' };
            }
            pairs.push([
                insert[..100].to_vec(),
                reverse_complement_sequence(&insert[60..]),
            ]);
        }
    }
    let write = |swap: bool, reverse: bool| {
        for (mate, name) in ["a.fq", "b.fq"].iter().enumerate() {
            let mut fastq = String::new();
            for (i, pair) in pairs.iter().enumerate() {
                let seq = &pair[mate ^ usize::from(swap)];
                let seq = if reverse {
                    reverse_complement_sequence(seq)
                } else {
                    seq.clone()
                };
                fastq += &format!(
                    "@r{i}/{}\n{}\n+\n{}\n",
                    mate + 1,
                    String::from_utf8(seq).unwrap(),
                    "I".repeat(100)
                );
            }
            fs::write(d.join(name), fastq).unwrap();
        }
    };
    write(false, false);
    assemble(
        d,
        "profile.fa",
        &["--no-default-outputs", "--profile-out", "p.json"],
    );
    assemble(
        d,
        "phase.fa",
        &["--no-default-outputs", "--phased-out", "a.fa.gz"],
    );
    assemble(
        d,
        "both.fa",
        &[
            "--no-default-outputs",
            "--profile-out",
            "q.json",
            "--phased-out",
            "b.fa.gz",
        ],
    );
    assert!(!read(d, "a.fa.gz").is_empty());
    assert_eq!(
        fs::read(d.join("a.fa.gz")).unwrap(),
        fs::read(d.join("b.fa.gz")).unwrap()
    );
    assert_eq!(read(d, "profile.fa"), read(d, "both.fa"));
    assert_eq!(read(d, "phase.fa"), read(d, "both.fa"));
    assert_eq!(read(d, "p.json"), read(d, "q.json"));
    let doc = report(d, "p.json");
    let fit = &doc["evidence"]["conditional_dosage"];
    assert_eq!(fit["two_parent_ratio"], "2:1");
    assert_eq!(fit["replicated_by_depth"], json!([0, 40]));
    for (swap, reverse) in [(true, false), (false, true), (true, true)] {
        write(swap, reverse);
        assemble(
            d,
            "again.fa",
            &[
                "--no-default-outputs",
                "--profile-out",
                "again.json",
                "--profile-individuals",
                "3",
                "--profile-ploidy",
                "2",
            ],
        );
        let other = report(d, "again.json");
        assert_eq!(&other["evidence"]["conditional_dosage"], fit);
        assert_eq!(
            other["metrics"]["expressed_heterozygosity_proxy"]["missing_reason"],
            "pooled_individuals"
        );
        for key in ["inferred_pooling", "inferred_ploidy"] {
            assert!(other["metrics"][key]["value"].is_null());
            assert_eq!(other["metrics"][key], doc["metrics"][key]);
        }
    }
}

#[test]
fn limits_preserve_pairs_and_sparse_evidence_is_null() {
    let dir = library();
    let d = dir.path();
    assemble(
        d,
        "tiny.fa",
        &[
            "--no-default-outputs",
            "--profile-out",
            "tiny.json",
            "--max-reads",
            "41",
            "--assembly-max-bases",
            "999",
        ],
    );
    let tiny = report(d, "tiny.json");
    assert!(tiny["evidence"]["nearby_variation"]["pi_contribution"].is_null());
    let conditional = &tiny["evidence"]["conditional_dosage"];
    assert_eq!(conditional["replicated_by_depth"], json!([0, 0]));
    assert_eq!(conditional["abstention"], "too_few_replicated_contexts");
    assert!(conditional["two_parent_ratio"].is_null());
    assert_eq!(tiny["evidence"]["reads"]["pairs"], 4);
    assert_eq!(tiny["evidence"]["reads"]["bases"], 800);
    assert_eq!(
        tiny["metrics"]["expressed_pi"]["missing_reason"],
        "no_callable_contexts"
    );
    assert!(tiny["metrics"]["snp_density"]["value"].is_null());
    assemble(
        d,
        "cap.fa",
        &[
            "--no-default-outputs",
            "--profile-out",
            "cap.json",
            "--profile-max-fragments",
            "8",
        ],
    );
    let cap = report(d, "cap.json");
    assert_eq!(cap["evidence"]["reads"]["fragment_limit_reached"], true);
    assert_eq!(cap["evidence"]["reads"]["pairs"], 8);
    assert!(!read(d, "cap.fa").is_empty());
    invoke(
        d,
        &[
            "assemble",
            "-i",
            "control.fa",
            "-t",
            "1",
            "-o",
            "se.fa",
            "--no-default-outputs",
            "--profile-out",
            "se.json",
        ],
        true,
    );
    let single = report(d, "se.json");
    assert_eq!(single["supplied"]["paired"], false);
    assert_eq!(single["evidence"]["reads"]["scored_bases"], 0);
    for key in [
        "mate_center_disagreement",
        "phred_expected_error",
        "phred_expected_error_q20",
        "expressed_pi",
        "local_phased_haplotypes",
    ] {
        assert!(single["metrics"][key]["value"].is_null());
    }
}

#[test]
fn invalid_profile_requests_are_rejected_before_assembly() {
    let dir = library();
    let d = dir.path();
    let original = read(d, "a.fq");
    fs::hard_link(d.join("a.fq"), d.join("alias")).unwrap();
    fs::write(d.join("test.bam"), "invalid").unwrap();
    fs::create_dir(d.join("directory")).unwrap();
    #[cfg(unix)]
    std::os::unix::fs::symlink("b.fq", d.join("link")).unwrap();
    for file in [
        "a.fq",
        "b.fq",
        "alias",
        "tx.fa",
        "directory",
        "tx.fa/child",
        "-",
        "extra/../tx.quant.tsv",
        "tx.report.tsv",
        "tx.representatives.fa",
        #[cfg(unix)]
        "link",
    ] {
        let log = invoke(
            d,
            &[
                "assemble",
                "-1",
                "a.fq",
                "-2",
                "b.fq",
                "-o",
                "tx.fa",
                "--profile-out",
                file,
            ],
            false,
        );
        assert!(log.contains("profile-out"), "{file}: {log}");
        assert!(!d.join("tx.fa").exists());
    }
    for args in [
        vec!["-i", "a.fq", "--profile-out", "bad", "--report", "bad"],
        vec![
            "-i",
            "a.fq",
            "--profile-max-fragments",
            "0",
            "--profile-out",
            "bad",
        ],
        vec![
            "-i",
            "a.fq",
            "--profile-max-fragments",
            "100001",
            "--profile-out",
            "bad",
        ],
        vec!["-i", "a.fq", "--profile-individuals", "2"],
        vec![
            "-i",
            "a.fq",
            "--profile-ploidy",
            "0",
            "--profile-out",
            "bad",
        ],
        vec!["-i", "-", "--profile-out", "bad"],
        vec!["-i", "test.bam", "--profile-out", "bad"],
        vec!["--long", "control.fa", "--profile-out", "bad"],
        vec![
            "-1",
            "a.fq",
            "-2",
            "b.fq",
            "--long",
            "control.fa",
            "--profile-out",
            "control.fa",
        ],
    ] {
        let mut all = vec!["assemble", "-o", "tx.fa"];
        all.extend(args);
        invoke(d, &all, false);
        assert!(!d.join("tx.fa").exists() && !d.join("bad").exists());
    }
    assert_eq!(read(d, "a.fq"), original);
}

#[test]
fn sample_can_add_a_profile_on_completed_resume_without_mutating_saved_data() {
    let dir = library();
    let d = dir.path();
    let normal = ["--gzip", "--contaminants", "control.fa"];
    sample(d, "run", &normal, true);
    let plan = read(d, "run/run.json");
    let summary = read(d, "run/summary.json");
    let stage = read(d, "run/assembly/stage.json");
    let sidecar = [
        "--gzip",
        "--contaminants",
        "control.fa",
        "--resume",
        "--profile-out",
        "side.json",
    ];
    for _ in 0..2 {
        let log = sample(d, "run", &sidecar, true);
        assert!(log.contains("verified assembly") && !log.contains("running "));
        let doc = report(d, "side.json");
        assert_eq!(doc["evidence"]["reads"]["pairs"], 321);
        assert!(
            doc["metrics"]["sample_screen_flagged_fraction"]["value"]
                .as_f64()
                .unwrap()
                > 0.
        );
        assert_eq!(read(d, "run/run.json"), plan);
        assert_eq!(read(d, "run/assembly/stage.json"), stage);
        assert_eq!(read(d, "run/summary.json"), summary);
    }
    assemble(
        d,
        "standalone.fa",
        &["--no-default-outputs", "--profile-out", "standalone.json"],
    );
    let standalone = report(d, "standalone.json");
    let resumed = report(d, "side.json");
    for key in [
        "reads",
        "phase",
        "sites",
        "spectrum_fit",
        "conditional_dosage",
        "nearby_variation",
    ] {
        assert_eq!(standalone["evidence"][key], resumed["evidence"][key]);
    }
    // An earlier schema-1 report and even equivalent JSON with different
    // whitespace must both fail the exact comparison and remain untouched.
    let mut earlier = resumed.clone();
    earlier["metrics"]
        .as_object_mut()
        .unwrap()
        .remove("phred_expected_error_q20")
        .unwrap();
    let mut old_bytes = serde_json::to_vec_pretty(&earlier).unwrap();
    old_bytes.push(b'\n');
    let mut before_dosage = resumed.clone();
    before_dosage["evidence"]
        .as_object_mut()
        .unwrap()
        .remove("conditional_dosage")
        .unwrap();
    let mut prior_bytes = serde_json::to_vec_pretty(&before_dosage).unwrap();
    prior_bytes.push(b'\n');
    let mut before_nearby = resumed.clone();
    before_nearby["evidence"]
        .as_object_mut()
        .unwrap()
        .remove("nearby_variation")
        .unwrap();
    let mut before_bytes = serde_json::to_vec_pretty(&before_nearby).unwrap();
    before_bytes.push(b'\n');
    let mut extra_space = read(d, "side.json");
    extra_space.push(b' ');
    for bytes in [old_bytes, prior_bytes, before_bytes, extra_space] {
        fs::write(d.join("side.json"), &bytes).unwrap();
        assert!(sample(d, "run", &sidecar, false).contains("existing --profile-out differs"));
        assert_eq!(read(d, "side.json"), bytes);
    }
    fs::write(d.join("side.json"), b"damaged").unwrap();
    assert!(sample(d, "run", &sidecar, false).contains("existing --profile-out differs"));
    assert_eq!(read(d, "side.json"), b"damaged");
    sample(
        d,
        "run",
        &["--gzip", "--contaminants", "control.fa", "--resume"],
        true,
    );
    assert_eq!(read(d, "run/summary.json"), summary);
    // Profile publication must still respect checkpoint validation.
    fs::write(d.join("run/summary.json"), b"{}").unwrap();
    let log = sample(
        d,
        "run",
        &[
            "--gzip",
            "--contaminants",
            "control.fa",
            "--resume",
            "--profile-out",
            "untrusted.json",
        ],
        false,
    );
    assert!(log.contains("damaged summary"), "{log}");
    assert!(!d.join("untrusted.json").exists());
}

#[test]
fn sample_reads_raw_runs_before_trimming_and_guards_its_inputs_and_state() {
    let dir = library();
    let d = dir.path();
    let adapter = "AGATCGGAAGAGC";
    let q = "I".repeat(adapter.len());
    let retained = fs::read_to_string(d.join("pool_8.fq"))
        .unwrap()
        .lines()
        .take(8)
        .collect::<Vec<_>>()
        .join("\n");
    fs::write(
        d.join("short.fq"),
        format!("@x/1\n{adapter}\n+\n{q}\n@x/2\n{adapter}\n+\n{q}\n{retained}\n"),
    )
    .unwrap();
    let mut manifest: Value = serde_json::from_slice(&read(d, "sample.json")).unwrap();
    manifest["runs"]
        .as_array_mut()
        .unwrap()
        .push(json!({"id":"first","left":"short.fq","interleaved":true}));
    fs::write(d.join("sample.json"), manifest.to_string()).unwrap();
    fs::hard_link(d.join("a.fq"), d.join("alias")).unwrap();
    for path in [
        "run",
        "run/run.json",
        "run/assembly/full.fa",
        "sample.json",
        "b.fq",
        "alias",
        "short.fq",
        "-",
    ] {
        let log = sample(d, "run", &["--profile-out", path], false);
        assert!(log.contains("profile-out"), "{path}: {log}");
        assert!(!d.join("run").exists());
    }
    sample(d, "run", &["--profile-out", "profile.json"], true);
    let doc = report(d, "profile.json");
    assert_eq!(doc["evidence"]["reads"]["runs_opened"], 2);
    assert_eq!(doc["evidence"]["reads"]["pairs"], 323);
    assert_eq!(
        doc["metrics"]["duplicate_fragment_fraction"]["numerator"],
        1
    );
    assert_eq!(
        doc["metrics"]["adapter_contamination_fraction"]["numerator"],
        1
    );
    let summary: Value = serde_json::from_slice(&read(d, "run/summary.json")).unwrap();
    assert_eq!(summary["assembly"]["retained_fragments"], 322);
    assert!(summary["provenance"].get("profile").is_none());
    sample(d, "run", &["--resume"], true);
    sample(
        d,
        "run",
        &["--resume", "--profile-out", "run/summary.json"],
        false,
    );
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink("run", d.join("to-run")).unwrap();
        sample(
            d,
            "run",
            &["--resume", "--profile-out", "to-run/extra"],
            false,
        );
        assert!(!d.join("run/extra").exists());
    }
    let long = json!({"sample":"x","library_type":"bulk-rna","taxid":3702,
        "long":{"library":"L","platform":"pacbio","runs":[{"id":"long","path":"control.fa"}]}});
    fs::write(d.join("sample.json"), long.to_string()).unwrap();
    assert!(sample(d, "long", &["--profile-out", "long.json"], false)
        .contains("requires a short-read library"));
    assert!(!d.join("long").exists() && !d.join("long.json").exists());
}

#[test]
fn hybrid_does_not_count_long_inserts_as_short_read_evidence() {
    let dir = library();
    let d = dir.path();
    assemble(
        d,
        "hybrid.fa",
        &[
            "--long",
            "control.fa",
            "--long-platform",
            "pacbio",
            "--profile-out",
            "hybrid.json",
            "--no-default-outputs",
        ],
    );
    let hybrid = report(d, "hybrid.json");
    let manifest = json!({
        "sample":"plant","library_type":"bulk-rna","taxid":3702,
        "short":{"library":"S","layout":"PE","runs":[{"id":"a","left":"a.fq","right":"b.fq"}]},
        "long":{"library":"L","platform":"pacbio","runs":[{"id":"b","path":"control.fa"}]}
    });
    fs::write(d.join("sample.json"), manifest.to_string()).unwrap();
    sample(d, "run", &["--profile-out", "control.fa"], false);
    assert!(!d.join("run").exists());
    sample(d, "run", &["--profile-out", "both.json"], true);
    let both = report(d, "both.json");
    assert_eq!(both["evidence"]["reads"]["fragments"], 321);
    assert_eq!(both["evidence"]["reads"]["bases"], 64200);
    for key in ["reads", "sites", "phase"] {
        assert_eq!(hybrid["evidence"][key], both["evidence"][key]);
    }
}

#[cfg(unix)]
#[test]
fn sample_replay_respects_archive_spots_and_unavailable_lite_scores() {
    let dir = library();
    let d = dir.path();
    let compiled = Command::new("cc")
        .args(["-shared", "-fPIC", "tests/fixtures/vdb.c", "-o"])
        .arg(d.join("test-vdb"))
        .output()
        .unwrap();
    assert!(
        compiled.status.success(),
        "{}",
        String::from_utf8_lossy(&compiled.stderr)
    );
    // Two biological segments separated by two technical bases. The full
    // archive contains an extra singleton. Lite fails if QUALITY is read.
    let fasta = fs::read_to_string(d.join("control.fa")).unwrap();
    let seq = fasta.lines().nth(1).unwrap().as_bytes();
    let bases = [
        &seq[..124],
        b"NN",
        &reverse_complement_sequence(&seq[68..192]),
    ]
    .concat();
    fs::write(d.join("bases"), bases).unwrap();
    fs::write(d.join("full.sra"), "mixed").unwrap();
    fs::write(d.join("lite.sralite"), "short").unwrap();
    let mut manifest: Value = serde_json::from_slice(&read(d, "sample.json")).unwrap();
    manifest["runs"] = json!([{"id":"b","left":"lite.sralite"},{"id":"a","left":"full.sra"}]);
    fs::write(d.join("sample.json"), manifest.to_string()).unwrap();
    sample(d, "run", &["--profile-out", "mixed.json"], true);
    let doc = report(d, "mixed.json");
    let r = &doc["evidence"]["reads"];
    assert_eq!(r["fragments"], 17);
    assert_eq!(r["pairs"], 16);
    assert_eq!(r["bases"], 33 * 124);
    assert_eq!(r["scored_bases"], 17 * 124);
    assert_eq!(r["unscored_bases"], 16 * 124);
    assert_eq!(
        doc["metrics"]["duplicate_fragment_fraction"]["numerator"],
        15
    );
    assert!(!d.join("remote-request").exists());
}
