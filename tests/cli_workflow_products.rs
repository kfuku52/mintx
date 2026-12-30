#[allow(dead_code)]
mod workflow_support;
use serde_json::json;
use sha2::{Digest, Sha256};
use std::{fs, path::Path};
use workflow_support::*;

fn artifact(d: &Path, name: &str, text: &str) {
    let (stage, file) = name.split_once('/').unwrap();
    fs::create_dir_all(d.join(stage)).unwrap();
    fs::write(d.join(name), text).unwrap();
    let mut summary = data(d, "summary.json");
    summary["stages"][stage]["outputs"][file]["sha256"] =
        json!(format!("{:x}", Sha256::digest(text)));
    write(d, "summary.json", summary);
}

// Seal the hand-built short sample, including the unused stage files.
// Even deliberately inconsistent sequences get valid checkpoints so
// those tests still reach the biological consistency checks.
fn seal_fixture(d: &Path) {
    let digest =
        |v: &serde_json::Value| format!("{:x}", Sha256::digest(serde_json::to_vec(v).unwrap()));
    let plan = data(d, "run.json");
    let mut previous = digest(&plan);
    let mut summary = json!({"schema":1,"provenance":plan,
        "resources":{"stage_total_us":0,"peak_rss_bytes":null}});
    for (stage, key, names) in [
        (
            "assembly",
            "assembly",
            "full.fa report.tsv representatives.fa map.tsv graph.gfa filtered.fa confidence.tsv",
        ),
        (
            "products",
            "products",
            "orfs.tsv cds.fa proteins.fa contamination.tsv",
        ),
        ("quant", "quantification", "transcripts.tsv groups.tsv"),
        ("markers", "markers", ""),
    ] {
        let dir = d.join(stage);
        fs::create_dir_all(&dir).unwrap();
        let mut files = json!({});
        for name in names.split_whitespace() {
            if !dir.join(name).exists() {
                fs::write(dir.join(name), []).unwrap();
            }
            let bytes = fs::read(dir.join(name)).unwrap();
            files[name] =
                json!({"sha256":format!("{:x}",Sha256::digest(&bytes)),"bytes":bytes.len()});
        }
        let mut body = json!({"name":stage,"previous":previous,"outputs":files,"elapsed_us":0,
                                "process_peak_rss_bytes":null});
        summary["stages"][stage] = body.clone();
        summary[key] = json!({});
        body["result"] = json!({});
        previous = digest(&body);
        write(&dir, "stage.json", json!({"sha256":previous,"body":body}));
    }
    summary["validation"] = json!({"catalog_map":"matched","read_replay":"matched",
        "quantification_totals":"matched","checkpoints_sha256":previous});
    write(d, "summary.json", summary);
}

fn coding(n: usize) -> (String, String, String) {
    let cds = format!("ATG{}TAA", "CCC".repeat(n - 1));
    let protein = format!("M{}", "P".repeat(n - 1));
    (format!("GGC{cds}ACTAC"), cds, protein)
}

// Catalog order deliberately differs from coding file order. Include
// forward references, a longer nonselected member and an exact alternate tie.
fn fixture_catalog(parent: &Path) {
    let d = &parent.join("sample");
    fs::create_dir(d).unwrap();
    // Reuse an actual sample plan with its manifest and input inventory.
    batch(
        parent,
        &["--manifest", "a.json", "--orf-starts", "atg"],
        true,
    );
    let plan = data(parent, "batch/0001/run.json");
    write(d, "run.json", plan.clone());
    write(
        d,
        "summary.json",
        json!({"schema":1,"validation":{"catalog_map":"matched"},"provenance":plan}),
    );
    let mut map = String::from("transcript\trepresentative\tlength\torf_aa\n");
    let mut orfs = String::from(
        "transcript\tstrand\tstart\tend\tcompleteness\tgenetic_code\torf_starts\taa\tuncertainty\n",
    );
    let (mut full, mut cds, mut protein) = (String::new(), String::new(), String::new());
    for (id, base, n) in [
        ("z", "old", 120),
        ("a", "old", 120),
        ("other", "kept", 190),
        ("kept", "kept", 100),
        ("old", "old", 0),
        ("edge", "edge", 0),
        ("none", "none", 0),
        ("shorter", "old", 110),
    ] {
        let seq = if n == 0 {
            orfs += &format!("{id}\t.\t.\t.\tuncalled\t1\tatg\t0\tno_complete_orf_ge100aa\n");
            if id == "none" {
                "NRY".repeat(20)
            } else {
                format!("ATG{}", "CCC".repeat(80))
            }
        } else {
            let (seq, dna, aa) = coding(n);
            cds = format!(">{id}\n{dna}\n{cds}");
            protein += &format!(">{id}\n{aa}\n");
            let (strand, lo, seq) = if id == "a" {
                (
                    "-",
                    6,
                    String::from_utf8(mintx_kmer::reverse_complement_sequence(seq.as_bytes()))
                        .unwrap(),
                )
            } else {
                ("+", 4, seq)
            };
            orfs += &format!(
                "{id}\t{strand}\t{lo}\t{}\tcomplete\t1\tatg\t{n}\tpredicted\n",
                lo + dna.len() - 1
            );
            seq
        };
        full += &format!(">{id}\n{seq}\n");
        map += &format!("{id}\t{base}\t{}\t{n}\n", seq.len());
    }
    for (name, text) in [
        ("assembly/full.fa", full),
        ("assembly/map.tsv", map),
        ("products/cds.fa", cds),
        ("products/proteins.fa", protein),
        ("products/orfs.tsv", orfs),
    ] {
        artifact(d, name, &text);
    }
}

fn export(d: &Path, output: &str, ok: bool) {
    seal_fixture(&d.join("sample"));
    cli(
        d,
        &[
            "products",
            "--sample",
            "sample",
            "--prefix",
            "plant",
            "--complete-fallback",
            "-o",
            output,
        ],
        ok,
    );
}

#[test]
fn within_group_fallback_preserves_utr_coordinates_and_baseline() {
    let t = fixture();
    let d = t.path();
    fixture_catalog(d);
    export(d, "result", true);
    let groups = get(d, "result/groups.tsv");
    for row in [
        "old\told\ta\tplant_a\talternate_complete\t4\t3\t1",
        "kept\tkept\tkept\tplant_kept\tbaseline_complete",
        "edge\tedge\t.\t.\tpartial_only",
        "none\tnone\t.\t.\tno_complete",
    ] {
        assert!(groups.contains(row), "{groups}");
    }
    let map = get(d, "result/mapping.tsv");
    assert!(map.contains("plant_a\ta\told\t-\t6\t368\told\ta\tselected\t."));
    assert!(map.contains("old\ta\tcomplete_nonselected"));
    assert!(map.contains("old\ta\tpartial_nonselected\tplant_old"));
    assert!(map.contains("none\t.\tuncalled_nonselected"));
    let (a, b, c) = coding(120);
    let (x, y, z) = coding(100);
    for (name, first, second) in [("cdna", a, x), ("cds", b, y), ("proteins", c, z)] {
        let reps = get(d, &format!("result/representatives.{name}.fa"));
        assert_eq!(reps, format!(">plant_a\n{first}\n>plant_kept\n{second}\n"));
        let all = get(d, &format!("result/isoforms.{name}.fa"));
        let ids: Vec<_> = all.lines().filter(|s| s.starts_with('>')).collect();
        assert_eq!(
            ids,
            [
                ">plant_z",
                ">plant_a",
                ">plant_other",
                ">plant_kept",
                ">plant_shorter"
            ]
        );
        assert!(all.contains(&format!(">plant_a\n{first}\n")));
    }
    cli(
        d,
        &["products", "--sample", "sample", "-o", "baseline"],
        true,
    );
    assert_eq!(
        get(d, "baseline/representatives.cds.fa"),
        format!(">kept\n{}\n", coding(100).1)
    );
    assert!(!d.join("baseline/groups.tsv").exists());
    cli(
        d,
        &[
            "products",
            "--sample",
            "sample",
            "--complete-fallback",
            "--cds-only",
            "-o",
            "bad",
        ],
        false,
    );
    export(d, "result", false);
    assert_eq!(groups, get(d, "result/groups.tsv"));
}

#[test]
fn resealed_inconsistent_sequences_and_membership_fail_before_publication() {
    let tmp = fixture();
    let d = tmp.path();
    fixture_catalog(d);
    let sample = &d.join("sample");
    for (file, before, after) in [
        ("products/cds.fa", "TAA", "TAG"),
        ("products/proteins.fa", "MPP", "MLP"),
        ("products/orfs.tsv", "-\t6\t368", "+\t6\t368"),
        ("products/orfs.tsv", "-\t6\t368", "-\t7\t369"),
        ("assembly/map.tsv", "old\told", "old\tother"),
        ("assembly/full.fa", "ATGCCC", "ATGACC"),
        ("assembly/full.fa", "NRY", "NRX"),
        ("products/cds.fa", ">a\n", ">z\n"),
    ] {
        let saved = get(sample, file);
        let changed = saved.replacen(before, after, 1);
        assert_ne!(saved, changed);
        artifact(sample, file, &changed);
        export(d, "out", false);
        assert!(!d.join("out").exists());
        artifact(sample, file, &saved);
    }
    export(d, "out", true);
}

#[test]
fn entirely_uncalled_catalog_keeps_groups_and_empty_coding_sets() {
    let tmp = fixture();
    let d = tmp.path();
    fixture_catalog(d);
    let sample = &d.join("sample");
    artifact(sample, "assembly/full.fa", ">only\nNNNNNNNNN\n");
    artifact(
        sample,
        "assembly/map.tsv",
        "transcript\trepresentative\tlength\torf_aa\nonly\tonly\t9\t0\n",
    );
    artifact(
        sample,
        "products/orfs.tsv",
        concat!(
        "transcript\tstrand\tstart\tend\tcompleteness\tgenetic_code\torf_starts\taa\tuncertainty\n",
        "only\t.\t.\t.\tuncalled\t1\tatg\t0\tno_complete_orf_ge100aa\n"),
    );
    artifact(sample, "products/cds.fa", "");
    artifact(sample, "products/proteins.fa", "");
    export(d, "empty", true);
    assert_eq!(data(d, "empty/counts.json")["exported"], 0);
    assert!(get(d, "empty/groups.tsv").contains("only\tonly\t.\t.\tno_complete"));
    for set in ["representatives", "isoforms"] {
        for kind in ["cdna", "cds", "proteins"] {
            assert!(get(d, &format!("empty/{set}.{kind}.fa")).is_empty());
        }
    }
}

#[test]
fn finished_sample_rejects_summary_only_group_reassignment_and_allows_clean_retry() {
    let t = fixture();
    let d = t.path();
    // Two independent transcripts with self-mapped representatives.
    let raw = get(d, "a.fq");
    let mut second = String::new();
    for (i, line) in raw.lines().enumerate() {
        match i % 4 {
            0 => second += &line.replace("@r", "@x"),
            1 => second.extend(line.chars().map(|c| match c {
                'A' => 'C',
                'C' => 'T',
                'T' => 'G',
                _ => 'A',
            })),
            _ => second += line,
        }
        second.push('\n');
    }
    fs::write(d.join("a.fq"), raw + &second).unwrap();
    batch(d, &["--manifest", "a.json"], true);
    let root = d.join("batch/0001");
    let summary = get(&root, "summary.json");
    let map = get(&root, "assembly/map.tsv");
    let mut representatives = map.lines().skip(1).filter_map(|line| {
        let (a, b) = line.split_once('\t')?;
        (b.split('\t').next()? == a).then_some(a)
    });
    let first = representatives.next().unwrap();
    let other = representatives.next().unwrap();
    let changed = map.replacen(
        &format!("\n{first}\t{first}\t"),
        &format!("\n{first}\t{other}\t"),
        1,
    );
    assert_ne!(changed, map);
    let fallback = |out: &str, ok| {
        cli(
            d,
            &[
                "products",
                "--sample",
                "batch/0001",
                "--complete-fallback",
                "-o",
                out,
            ],
            ok,
        )
    };
    fs::remove_file(d.join("a.fq")).unwrap();
    fallback("valid", true);
    artifact(&root, "assembly/map.tsv", &changed);
    let err = fallback("retry", false);
    assert!(err.contains("checkpoint"), "{err}");
    assert!(!d.join("retry").exists());
    fs::write(root.join("assembly/map.tsv"), map).unwrap();
    fs::write(root.join("summary.json"), summary).unwrap();
    fallback("retry", true);
    assert_eq!(get(d, "valid/groups.tsv"), get(d, "retry/groups.tsv"));
}

fn long_manifest() -> serde_json::Value {
    json!({"sample":"leaf","taxid":42,"library_type":"bulk-rna",
        "long":{"library":"L","platform":"auto","runs":[{"id":"cell","path":"long.fa"}]}})
}

#[test]
fn compressed_long_and_hybrid_fallback_use_the_committed_group_stage() {
    let t = fixture();
    let d = t.path();
    let seq = sequence();
    fs::write(d.join("long.fa"), format!(">l1\n{seq}\n>l2\n{seq}\n")).unwrap();
    let mut m = long_manifest();
    write(d, "long.json", m.clone());
    m["short"] = json!({"library":"S","layout":"SE","runs":[{"id":"r","left":"b.fq"}]});
    write(d, "hybrid.json", m);
    batch(
        d,
        &[
            "--manifest",
            "long.json",
            "--manifest",
            "hybrid.json",
            "--gzip",
        ],
        true,
    );
    for key in ["0001", "0002"] {
        let root = format!("batch/{key}");
        let args = [
            "products",
            "--sample",
            &root,
            "--complete-fallback",
            "-o",
            key,
        ];
        let stage = d.join(&root).join("long-quant/stage.json");
        let saved = fs::read(&stage).unwrap();
        fs::remove_file(&stage).unwrap();
        cli(d, &args, false);
        assert!(!d.join(key).exists());
        fs::write(&stage, saved).unwrap();
        cli(d, &args, true);
        assert!(get(d, &format!("{key}/representatives.cds.fa")).contains(&seq));
    }
}

#[test]
fn fallback_cannot_publish_inside_ordinary_sample_or_over_retired_reads() {
    let t = fixture();
    let d = t.path();
    batch(d, &["--manifest", "a.json"], true);
    fs::remove_file(d.join("a.fq")).unwrap();
    let root = d.join("batch/0001");
    let summary = get(&root, "summary.json");
    for out in ["batch/0001/products/models", "batch/0001/new", "a.fq"] {
        cli(
            d,
            &[
                "products",
                "--sample",
                "batch/0001",
                "--complete-fallback",
                "-o",
                out,
            ],
            false,
        );
        assert!(!d.join(out).exists());
        assert_eq!(get(&root, "summary.json"), summary);
    }
    cli(
        d,
        &[
            "products",
            "--sample",
            "batch/0001",
            "--complete-fallback",
            "-o",
            "models",
        ],
        true,
    );
}

fn taxdump(d: &Path) {
    fs::create_dir(d.join("taxdump")).unwrap();
    fs::write(
        d.join("taxdump/nodes.dmp"),
        "1|1|no rank||0|0|1|0|\n2759|1|domain||0|0|1|0|\n42|2759|species||0|0|0|1|\n",
    )
    .unwrap();
    fs::write(
        d.join("taxdump/names.dmp"),
        "42|Demo plant||scientific name|\n",
    )
    .unwrap();
}

#[cfg(unix)]
#[test]
fn retargeted_relative_taxdump_cannot_detach_the_absent_merged_path() {
    use std::os::unix::fs::symlink;
    let t = fixture();
    let d = t.path();
    taxdump(d);
    let link = d.join("requested");
    symlink("taxdump", &link).unwrap();
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(d)
        .args([
            "sample",
            "--manifest",
            "a.json",
            "--taxdump",
            "requested",
            "-t",
            "1",
            "-o",
            "sample",
        ])
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    fs::remove_file(d.join("a.fq")).unwrap();
    fs::remove_file(&link).unwrap();
    fs::create_dir(d.join("empty")).unwrap();
    symlink("empty", &link).unwrap();
    let export = |out: &str, ok| {
        cli(
            d,
            &[
                "products",
                "--sample",
                "sample",
                "--complete-fallback",
                "-o",
                out,
            ],
            ok,
        )
    };
    for out in ["taxdump/merged.dmp", "models"] {
        export(out, false);
        assert!(!d.join(out).exists());
    }
    fs::remove_file(&link).unwrap();
    symlink("taxdump", &link).unwrap();
    export("models", true);
}

#[test]
fn fallback_reserves_absent_ordinary_taxdump_files() {
    let t = fixture();
    let d = t.path();
    taxdump(d);
    fs::create_dir(d.join("db")).unwrap();
    batch(
        d,
        &[
            "--manifest",
            "a.json",
            "--taxdump",
            "taxdump",
            "--db-dir",
            "db",
        ],
        true,
    );
    fs::remove_file(d.join("a.fq")).unwrap();
    let summary = get(d, "batch/0001/summary.json");
    let export = |out: &str, ok| {
        cli(
            d,
            &[
                "products",
                "--sample",
                "batch/0001",
                "--complete-fallback",
                "-o",
                out,
            ],
            ok,
        )
    };
    #[cfg(unix)]
    std::os::unix::fs::symlink("taxdump", d.join("alias")).unwrap();
    for out in [
        "taxdump/merged.dmp",
        "taxdump/../taxdump/merged.dmp",
        #[cfg(unix)]
        "alias/merged.dmp",
    ] {
        export(out, false);
        assert!(!d.join("taxdump/merged.dmp").exists());
        assert_eq!(get(d, "batch/0001/summary.json"), summary);
    }
    fs::write(d.join("taxdump/merged.dmp"), "44|42|\n").unwrap();
    export("models", false);
    assert!(!d.join("models").exists());
    fs::remove_file(d.join("taxdump/merged.dmp")).unwrap();
    let tax = data(d, "batch/0001/run.json")["taxonomy"].clone();
    assert!(tax["selected"].is_null());
    assert_eq!(
        tax["candidates"],
        json!(["eukaryota_odb12.2", "eukaryota_odb12"])
    );
    for dir in ["db/eukaryota_odb12.2", "db/eukaryota_odb12"] {
        export(dir, false);
        assert!(!d.join(dir).exists());
        fs::create_dir(d.join(dir)).unwrap();
        export("models", false);
        assert!(!d.join("models").exists());
        fs::remove_dir(d.join(dir)).unwrap();
    }
    export("models", true);
}

#[test]
fn fallback_rejects_unsealed_stage_entries_in_ordinary_sample() {
    let t = fixture();
    let d = t.path();
    batch(d, &["--manifest", "a.json"], true);
    let args = [
        "products",
        "--sample",
        "batch/0001",
        "--complete-fallback",
        "-o",
        "models",
    ];
    let extra = d.join("batch/0001/assembly/extra.fa");
    fs::write(&extra, "foreign").unwrap();
    cli(d, &args, false);
    assert_eq!(fs::read_to_string(&extra).unwrap(), "foreign");
    assert!(!d.join("models").exists());
    fs::remove_file(extra).unwrap();
    cli(d, &args, true);
}

#[test]
fn fallback_rejects_changed_retained_sample_input() {
    let t = fixture();
    let d = t.path();
    batch(d, &["--manifest", "a.json"], true);
    fs::write(d.join("a.fq"), "replaced").unwrap();
    let args = [
        "products",
        "--sample",
        "batch/0001",
        "--complete-fallback",
        "-o",
        "models",
    ];
    cli(d, &args, false);
    assert!(!d.join("models").exists());
    fs::remove_file(d.join("a.fq")).unwrap();
    cli(d, &args, true);
}

#[test]
fn long_sample_preserves_iupac_utrs_in_both_orientations() {
    let cds = sequence();
    let rc = String::from_utf8(mintx_kmer::reverse_complement_sequence(cds.as_bytes())).unwrap();
    let cdna = format!("ACRYKMBDHVSWN{cds}TGC");
    for (strand, input) in [("+", cdna.clone()), ("-", format!("GCA{rc}NWSBDHVKMRYGT"))] {
        let tmp = fixture();
        let d = tmp.path();
        fs::write(d.join("long.fa"), format!(">l1\n{input}\n>l2\n{input}\n")).unwrap();
        write(d, "long.json", long_manifest());
        batch(d, &["--manifest", "long.json"], true);
        let calls = get(d, "batch/0001/products/orfs.tsv");
        assert!(calls.contains(&format!("\t{strand}\t")), "{calls}");
        let bases = |path: &str| get(d, path).lines().skip(1).collect::<String>();
        assert_eq!(bases("batch/0001/assembly/full.fa"), input);
        fs::remove_file(d.join("long.fa")).unwrap();
        cli(
            d,
            &[
                "products",
                "--sample",
                "batch/0001",
                "--complete-fallback",
                "-o",
                "out",
            ],
            true,
        );
        for kind in ["representatives", "isoforms"] {
            let seq = |key| bases(&format!("out/{kind}.{key}.fa"));
            assert_eq!(seq("cdna"), cdna);
            assert_eq!(seq("cds"), cds);
            assert_eq!(seq("proteins"), bases("batch/0001/products/proteins.fa"));
        }
    }
}
