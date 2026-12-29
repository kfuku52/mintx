//! Offline saturation, products, transcript QC and re-annotation.
mod workflow_support;

use serde_json::json;
use std::{fs, path::Path};
use workflow_support::*;

fn lineage(d: &Path) {
    let root = d.join("toy_odb12");
    fs::create_dir_all(root.join("hmms")).unwrap();
    fs::write(
        root.join("dataset.cfg"),
        "name=toy_odb12\ncreation_date=2026-01-01\nnumber_of_BUSCOs=1\n",
    )
    .unwrap();
    fs::write(root.join("ancestral"), ">0at99\nMKIWTYLEVHPQCPDSKTAF\n").unwrap();
    fs::write(root.join("scores_cutoff"), "0at99 10\n").unwrap();
    let mut hmm =
        "HMMER3/f\nNAME 0\nLENG 20\nALPH amino\nHMM A C D E F G H I K L M N P Q R S T V W Y\n"
            .to_string();
    for i in 1..=20 {
        hmm += &format!("{i} 0.01{}\n", " 7.56".repeat(19))
    }
    fs::write(root.join("hmms/0at99.hmm"), hmm + "//\n").unwrap();
}

#[test]
fn estimates_and_real_nested_assemblies() {
    let tmp = fixture();
    let d = tmp.path();
    lineage(d);
    let est = cli(d, &["run", "--manifest", "a.json", "--estimate-only"], true);
    assert!(
        est.contains("scratch_MiB")
            && est.contains("memory_MiB")
            && est.contains("seconds")
            && est.contains("warning")
    );
    let args = [
        "saturation",
        "--manifest",
        "a.json",
        "--depths",
        "450,900",
        "--lineage",
        "toy_odb12",
        "-t",
        "1",
        "-o",
        "series",
    ];
    cli(d, &args, true);
    let table = get(d, "series/curve.tsv");
    for (n, row) in [450, 900].iter().zip(table.lines().skip(1)) {
        let r: Vec<_> = row.split('\t').collect();
        assert_eq!(r[1], n.to_string());
        assert_eq!(r[2], (100 * n).to_string());
        let fa = get(d, &format!("series/{n}.fa"));
        assert!(!fa.is_empty());
        assert_eq!(r[3], fa.matches('>').count().to_string());
        assert!(r[5].parse::<f64>().unwrap() >= 0.);
    }
    assert_eq!(table.lines().count(), 3);
    cli(
        d,
        &[
            "saturation",
            "--manifest",
            "a.json",
            "--depths",
            "700,450",
            "-o",
            "reject",
        ],
        false,
    );
    cli(
        d,
        &[
            "saturation",
            "--manifest",
            "b.json",
            "--depths",
            "600,700",
            "-o",
            "reject",
        ],
        false,
    );
    assert!(!d.join("reject").exists());
}

#[test]
fn compressed_long_and_hybrid_map_and_partial_products() {
    let tmp = fixture();
    let d = tmp.path();
    let seq = sequence();
    let partial = &seq[..270];
    let other = partial.replace('A', "C").replace('T', "G");
    fs::write(
        d.join("long.fa"),
        format!(">l1\n{seq}\n>l2\n{seq}\n>p1\n{other}\n>p2\n{other}\n"),
    )
    .unwrap();
    let mut m = json!({"sample":"leaf","taxid":42,"library_type":"bulk-rna",
        "long":{"library":"L","platform":"auto","runs":[{"id":"cell","path":"long.fa"}]}});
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
        let sample = format!("batch/{key}");
        cli(
            d,
            &[
                "products", "--sample", &sample, "--prefix", "plant", "-o", key,
            ],
            true,
        );
        let only = format!("only-{key}");
        cli(
            d,
            &[
                "products",
                "--sample",
                &sample,
                "--prefix",
                "plant",
                "--cds-only",
                "-o",
                &only,
            ],
            true,
        );
        assert_eq!(fs::read_dir(d.join(&only)).unwrap().count(), 1);
        assert_eq!(
            get(d, &format!("{only}/representatives.cds.fa")),
            get(d, &format!("{key}/representatives.cds.fa"))
        );
        let counts = data(d, &format!("{key}/counts.json"));
        assert_eq!(
            counts["exported"].as_u64().unwrap()
                + counts["uncalled_representatives"].as_u64().unwrap(),
            counts["representatives"]
        );
        cli(
            d,
            &["qc", "--sample", &sample, "-o", &format!("qc{key}")],
            true,
        );
        assert!(get(d, &format!("qc{key}/screen.tsv")).contains("not_screened"));
    }
    assert_eq!(data(d, "0001/counts.json")["exported"], 1);
    assert_eq!(data(d, "0001/counts.json")["uncalled_representatives"], 1);
    let cds = get(d, "0001/representatives.cds.fa");
    let aa = get(d, "0001/representatives.proteins.fa");
    assert_eq!(cds.lines().next(), aa.lines().next());
    assert!(
        cds.starts_with(">plant_") && cds.contains(&seq) && aa.lines().nth(1).unwrap().len() == 200
    );
    assert!(get(d, "0001/mapping.tsv").contains("representative_uncalled"));
    assert!(get(d, "0001/partial.tsv").contains("\tboth\t"));
    assert!(get(d, "qc0001/confidence.tsv").contains("consensus_reads"));
    cli(
        d,
        &[
            "products",
            "--sample",
            "batch/0001",
            "--prefix",
            "bad name",
            "-o",
            "bad",
        ],
        false,
    );
}

// Recompute the inventory for malformed fixtures so failures exercise
// record validation after the stored-byte checksum has passed.
fn product(d: &Path, file: &str, bytes: &[u8]) {
    use sha2::{Digest, Sha256};
    let (stage, name) = file.split_once('/').unwrap();
    fs::create_dir_all(d.join(stage)).unwrap();
    fs::write(d.join(file), bytes).unwrap();
    let mut summary = data(d, "summary.json");
    summary["stages"][stage]["outputs"][name]["sha256"] =
        json!(format!("{:x}", Sha256::digest(bytes)));
    write(d, "summary.json", summary);
}

fn evidence_sample(d: &Path) {
    let plan = json!({"taxonomy":{"taxid":42,"genetic_code":1},"orf_starts":"atg","mode":"short"});
    write(d, "run.json", plan.clone());
    write(
        d,
        "summary.json",
        json!({
            "schema":1,"provenance":plan,"validation":{"catalog_map":"matched"}
        }),
    );
    for (file, text) in [
        ("assembly/full.fa", ">a\nATGAAATAA\n>b\nATGGGGTAA\n>c\nATGCCCTAA\n"),
        ("assembly/map.tsv", "transcript\trepresentative\tlength\torf_aa\na\tb\t9\t2\nb\tb\t9\t2\nc\tc\t9\t2\n"),
        ("products/orfs.tsv", concat!(
            "transcript\tstrand\tstart\tend\tcompleteness\tgenetic_code\torf_starts\taa\tuncertainty\n",
            "a\t+\t1\t9\tcomplete\t1\tatg\t2\tpredicted\nb\t+\t1\t9\tcomplete\t1\tatg\t2\tpredicted\nc\t+\t1\t9\tcomplete\t1\tatg\t2\ttie\n"
        )),
        ("products/cds.fa", ">c\nATGCCCTAA\n>a\nATGAAATAA\n>b\nATGGGGTAA\n"),
        ("products/proteins.fa", ">b\nMG\n>a\nMK\n>c\nMP\n"),
        ("assembly/confidence.tsv", "transcript\tlength\tsegments\tfragment_bridges\tmean_depth\r\na\t9\t1\t0\t0\r\nb\t9\t1\t0\t2\r\nc\t9\t1\t0\t5\r\n"),
        ("quant/transcripts.tsv", "Name\tLength\tEffectiveLength\tTPM\tNumReads\tUniqueFragments\tAmbiguousFragments\na\t9\t9\t0\t0\t0\t0\nb\t9\t9\t0.5\t1\t1\t0\nc\t9\t9\t1\t2\t2\t0\n"),
    ] {
        product(d, file, text.as_bytes());
    }
}

#[test]
fn reordered_coding_pairs_and_forward_references_preserve_catalog_order() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    evidence_sample(d);
    cli(d, &["products", "--sample", ".", "-o", "all"], true);
    cli(
        d,
        &["products", "--sample", ".", "--cds-only", "-o", "only"],
        true,
    );
    for dir in ["all", "only"] {
        assert_eq!(
            get(d, &format!("{dir}/representatives.cds.fa")),
            ">b\nATGGGGTAA\n>c\nATGCCCTAA\n"
        );
    }
    assert_eq!(
        get(d, "all/representatives.proteins.fa"),
        ">b\nMG\n>c\nMP\n"
    );
    cli(d, &["qc", "--sample", ".", "-o", "qc"], true);
    assert_eq!(
        get(d, "qc/confidence.tsv").split_once('\n').unwrap().1,
        concat!(
            "a\t2\tmean_depth\t0\t0\tTPM\t0\t0\tcomplete\tpredicted\t2\n",
            "b\t4\tmean_depth\t2\t1\tTPM\t0.5\t1\tcomplete\tpredicted\t2\n",
            "c\t5\tmean_depth\t5\t2\tTPM\t1\t2\tcomplete\ttie\t1\n"
        )
    );
    let reject = || {
        cli(
            d,
            &["products", "--sample", ".", "--cds-only", "-o", "bad"],
            false,
        );
        assert!(!d.join("bad").exists());
    };
    for (file, bad) in [
        ("products/proteins.fa", ">a\nMK\n>b\nMG\n"),
        ("products/proteins.fa", ">a\nM\n>b\nMG\n>c\nMP\n"),
        ("products/proteins.fa", ">a\nMK\n>b\nMG\n>c\nMP\n>a\nMK\n"),
        (
            "products/cds.fa",
            ">x\nATGAAATAA\n>c\nATGCCCTAA\n>a\nATGAAATAA\n>b\nATGGGGTAA\n",
        ),
    ] {
        let original = get(d, file);
        product(d, file, bad.as_bytes());
        reject();
        product(d, file, original.as_bytes());
    }
    let map = "assembly/map.tsv";
    product(d, map, get(d, map).replace("a\tb", "a\tx").as_bytes());
    reject();
}

#[test]
fn catalog_and_tables_must_end_together_with_matching_ids() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    evidence_sample(d);
    for (file, commands) in [
        ("assembly/confidence.tsv", &["qc"][..]),
        ("quant/transcripts.tsv", &["qc"]),
        ("assembly/map.tsv", &["products"]),
        ("products/orfs.tsv", &["products", "qc"]),
    ] {
        let original = get(d, file);
        let (prefix, last) = original.trim_end().rsplit_once('\n').unwrap();
        for bad in [
            prefix.to_owned(),
            format!("{original}{last}\n"),
            format!("{prefix}\n{}", last.replacen('c', "z", 1)),
            format!("{prefix}\n{last}\textra"),
            format!("{prefix}\n{last}\r"),
        ] {
            product(d, file, bad.as_bytes());
            for command in commands {
                let err = cli(d, &[command, "--sample", ".", "-o", "bad"], false);
                assert!(!err.contains("damaged sample product"), "{err}");
                assert!(!d.join("bad").exists());
            }
        }
        product(d, file, original.as_bytes());
    }
    let catalog = "assembly/full.fa";
    fs::write(d.join(catalog), ">a\nATG\n").unwrap();
    for command in ["qc", "products"] {
        assert!(cli(d, &[command, "--sample", ".", "-o", "bad"], false)
            .contains("damaged sample product"));
        assert!(!d.join("bad").exists());
    }
    product(d, catalog, b">a\nATGAAATAA\n>b\nATGGGGTAA\n>b\nATGCCCTAA\n");
    for command in ["qc", "products"] {
        assert!(cli(d, &[command, "--sample", ".", "-o", "bad"], false).contains("duplicate"));
        assert!(!d.join("bad").exists());
    }
}

fn bind(d: &Path, query: &str, code: u32) {
    use sha2::{Digest, Sha256};
    let sha = |name: &str| format!("{:x}", Sha256::digest(fs::read(d.join(name)).unwrap()));
    write(
        d,
        "hits.tsv.json",
        json!({"schema":1,"catalog_sha256":sha(query),
        "hits_sha256":sha("hits.tsv"),"genetic_code":code}),
    );
}

#[test]
fn screening_and_independent_reannotation() {
    let tmp = fixture();
    let d = tmp.path();
    batch(d, &["--manifest", "b.json"], true);
    let catalog = get(d, "batch/0001/assembly/full.fa");
    let tx = catalog
        .lines()
        .next()
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap()
        .trim_start_matches('>');
    let mut refs = String::new();
    let mut labels = "reference\ttaxid\tclass\n".to_string();
    for (i, class) in ["nuclear", "rRNA", "mitochondrial", "plastid"]
        .iter()
        .enumerate()
    {
        refs += &format!(">r{i}\n{}\n", sequence());
        labels += &format!("r{i}\t{}\t{class}\n", 42 + i);
    }
    refs += &format!(">duplicate_control\n{}\n", sequence());
    labels += "duplicate_control\t42\tnuclear\n";
    fs::write(d.join("refs.fa"), refs).unwrap();
    fs::write(d.join("labels.tsv"), &labels).unwrap();
    let mut qc = [
        "qc",
        "--sample",
        "batch/0001",
        "--references",
        "refs.fa",
        "--labels",
        "labels.tsv",
        "-o",
        "qc",
    ];
    cli(d, &qc, true);
    let flags = get(d, "qc/screen.tsv");
    let tied: Vec<_> = flags
        .lines()
        .skip(1)
        .filter(|line| line.split('\t').next() == Some(tx))
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .collect();
    assert_eq!(
        tied.iter().map(|r| r[1]).collect::<Vec<_>>(),
        ["42", "43", "44", "45"]
    );
    assert!(tied.iter().all(|r| r[3..6] == tied[0][3..6]));
    for text in [
        "possible_contaminant",
        "expected",
        "ambiguous",
        "rRNA",
        "mitochondrial",
        "plastid",
    ] {
        assert!(flags.contains(text))
    }
    let scores = get(d, "qc/confidence.tsv");
    assert!(
        scores.contains("mean_depth") && scores.contains("TPM") && scores.contains("orf_points")
    );
    fs::write(d.join("labels.tsv"), labels + "extra\t12\trRNA\n").unwrap();
    qc[8] = "bad";
    cli(d, &qc, false);
    let hit = |id: &str, acc: &str, score: u32| {
        format!(
            "{id}\tsp|{acc}|protein\t99\t100\t1\t0\t1\t300\t1\t100\t1e-30\t{score}\t1\tenzyme\n"
        )
    };
    let hits = hit(tx, "P001", 100) + &hit(tx, "P002", 98);
    fs::write(d.join("hits.tsv"), &hits).unwrap();
    fs::write(
        d.join("map.tsv"),
        "accession\tgo\tec\tpfam\tsource\nP001\tGO:0000123\t1.1.1.1\tPF00001;PF00002\tcurated-v1\n",
    )
    .unwrap();
    let mut args = [
        "annotate",
        "--sample",
        "batch/0001",
        "--hits",
        "hits.tsv",
        "--mapping",
        "map.tsv",
        "--source",
        "native-test",
        "-o",
        "ann",
    ];
    let query = "batch/0001/assembly/full.fa";
    // Local transcript IDs and lengths are insufficient to identify a search.
    let mut foreign = catalog.clone().into_bytes();
    let i = foreign.iter().position(|b| *b == b'\n').unwrap() + 1;
    foreign[i] = if foreign[i] == b'C' { b'A' } else { b'C' };
    fs::write(d.join("other.fa"), foreign).unwrap();
    cli(d, &args, false);
    bind(d, "other.fa", 1);
    assert!(cli(d, &args, false).contains("catalog"));
    bind(d, query, 6);
    assert!(cli(d, &args, false).contains("genetic code"));
    bind(d, query, 1);
    fs::write(d.join("hits.tsv"), hit(tx, "P001", 101)).unwrap();
    assert!(cli(d, &args, false).contains("hits"));
    fs::write(d.join("hits.tsv"), &hits).unwrap();
    assert!(!d.join("ann").exists());
    cli(d, &args, true);
    let tab = get(d, "ann/annotations.tsv");
    assert!(tab.contains(
        "ambiguous_top_hit\tinferred_uncertain\tGO:0000123\t1.1.1.1\tPF00001;PF00002\tcurated-v1"
    ));
    assert_eq!(get(d, "ann/alignments.tsv"), hits);
    cli(
        d,
        &[
            "report",
            "--batch",
            "batch",
            "--annotation",
            "ann",
            "-o",
            "report",
        ],
        true,
    );
    assert!(get(d, "report/report.html").contains("annotation rate 1/"));
    let original = data(d, "ann/annotation.json");
    for (field, bad) in [("mapped", 0), ("aligned", 0), ("genetic_code", 2)] {
        let mut edited = original.clone();
        edited[field] = json!(bad);
        write(d, "ann/annotation.json", edited);
        cli(
            d,
            &[
                "report",
                "--batch",
                "batch",
                "--annotation",
                "ann",
                "-o",
                "wrong",
            ],
            false,
        );
        assert!(!d.join("wrong").exists());
    }
    write(d, "ann/annotation.json", original);
    args[10] = "empty";
    fs::write(d.join("hits.tsv"), "").unwrap();
    bind(d, query, 1);
    cli(d, &args, true);
    assert!(get(d, "empty/annotations.tsv").contains("no_hit"));
    let len: usize = catalog
        .split('>')
        .nth(1)
        .unwrap()
        .lines()
        .skip(1)
        .map(str::len)
        .sum();
    let reverse = format!(
        "{tx}\tsp|P001|protein\t98\t100\t1\t1\t{}\t{}\t1\t100\t1e-30\t80\t-2\tenzyme\n",
        len - 1,
        len - 297
    );
    args[10] = "reverse";
    fs::write(d.join("hits.tsv"), &reverse).unwrap();
    bind(d, query, 1);
    cli(d, &args, true);
    assert_eq!(get(d, "reverse/alignments.tsv"), reverse);
    args[10] = "reject";
    fs::write(d.join("hits.tsv"), hit("unknown", "P001", 80)).unwrap();
    bind(d, query, 1);
    cli(d, &args, false);
    for bad in [
        format!("{tx}\tsp|P001|protein\t100\t1\t0\t0\t1\t600\t1\t1\t1e-30\t80\t1\tenzyme\n"),
        hit(tx, "P001", 80).replace("\t300\t", "\t299\t"),
        hit(tx, "P001", 80).replace("\t1\tenzyme", "\t2\tenzyme"),
        hit(tx, "P001", 80).replace("\t100\t1e-", "\t101\t1e-"),
        hit(tx, "P001", 80).replace("\t99\t", "\t50\t"),
        reverse.replace("\t-2\t", "\t-1\t"),
        reverse.replace("\t1\t1\t", "\t1\t0\t"),
    ] {
        fs::write(d.join("hits.tsv"), &bad).unwrap();
        bind(d, query, 1);
        cli(d, &args, false);
        assert!(!d.join("reject").exists());
    }
    fs::write(
        d.join("hits.tsv"),
        hit(tx, "P001", 80).replace("1e-30", "NaN"),
    )
    .unwrap();
    bind(d, query, 1);
    cli(d, &args, false);
    assert_eq!(catalog, get(d, "batch/0001/assembly/full.fa"));
    assert!(!d.join("reject").exists());
}

#[test]
fn native_search_binds_catalog_and_evidence_before_import() {
    let tmp = fixture();
    let d = tmp.path();
    batch(d, &["--manifest", "b.json", "--gzip"], true);
    let code: mintx_v3::genetic_code::GeneticCode = "1".parse().unwrap();
    let protein: String = sequence().as_bytes()[..600]
        .as_chunks::<3>()
        .0
        .iter()
        .map(|codon| code.translate(codon).unwrap() as char)
        .collect();
    fs::write(
        d.join("proteins.fa"),
        format!(
            ">sp|P001|test\n{protein}\n>sp|P002|near\n{}\n",
            &protein[..170]
        ),
    )
    .unwrap();
    fs::write(
        d.join("map.tsv"),
        "accession\tgo\tec\tpfam\tsource\nP001\tGO:0000001\t.\t.\tdemo\n",
    )
    .unwrap();
    let search = |hits: &str, extra: &[&str]| {
        std::process::Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(d)
            .env("MINTX_CURL", d.join("no-network"))
            .args([
                "swissprot",
                "annotate",
                "--mode",
                "native",
                "--query",
                "batch/0001/assembly/full.fa.gz",
                "--swissprot-fasta",
                "proteins.fa",
                "--no-auto-download-db",
                "--evidence-out",
                hits,
                "--bind-query",
                "--top-hit-min-bitscore-margin",
                "1000",
            ])
            .args(extra)
            .output()
            .unwrap()
    };
    let out = search("hits.tsv", &[]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(get(d, "hits.tsv").contains("P001"));
    let import = |hits: &str, dest: &str, ok| {
        cli(
            d,
            &[
                "annotate",
                "--sample",
                "batch/0001",
                "--hits",
                hits,
                "--source",
                "demo",
                "--mapping",
                "map.tsv",
                "-o",
                dest,
            ],
            ok,
        )
    };
    import("hits.tsv", "ann", true);
    let record = data(d, "ann/annotation.json");
    assert_eq!(record["mapped"], 1);
    assert_eq!(record["search"]["engine"], "native");
    let db = fs::read(d.join("proteins.fa")).unwrap();
    use sha2::Digest;
    assert_eq!(
        record["search"]["database_sha256"],
        format!("{:x}", sha2::Sha256::digest(db))
    );
    assert!(get(d, "hits.tsv").contains("P002"));
    let rows = get(d, "ann/annotations.tsv");
    assert!(
        rows.contains("ambiguous_top_hit\tinferred_uncertain"),
        "{rows}"
    );
    assert_eq!(
        record["hits_sha256"],
        data(d, "hits.tsv.json")["hits_sha256"]
    );
    let plain = fs::read(d.join("hits.tsv")).unwrap();
    assert_eq!(
        record["hits_sha256"],
        format!("{:x}", sha2::Sha256::digest(&plain))
    );
    let gz = "hits.tsv.gz";
    let sidecar = "hits.tsv.gz.json";
    let out = search(gz, &[]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let mut stored = fs::read(d.join(gz)).unwrap();
    assert!(stored.starts_with(b"\x1f\x8b"));
    let mut decoded = Vec::new();
    use std::io::Read;
    flate2::read::MultiGzDecoder::new(stored.as_slice())
        .read_to_end(&mut decoded)
        .unwrap();
    assert_eq!(decoded, plain);
    let receipt = data(d, sidecar);
    assert_eq!(
        receipt["hits_sha256"],
        format!("{:x}", sha2::Sha256::digest(&stored))
    );
    import(gz, "compressed", true);
    let compressed = data(d, "compressed/annotation.json");
    assert_eq!(compressed["search"], receipt);
    assert_eq!(compressed["hits_sha256"], receipt["hits_sha256"]);
    for name in ["alignments", "annotations"] {
        let bytes = fs::read(d.join(format!("compressed/{name}.tsv"))).unwrap();
        assert_eq!(bytes, fs::read(d.join(format!("ann/{name}.tsv"))).unwrap());
        assert_eq!(
            compressed[format!("{name}_sha256")],
            format!("{:x}", sha2::Sha256::digest(bytes))
        );
    }
    // Even a change to just the gzip timestamp invalidates the binding.
    stored[4] ^= 1;
    fs::write(d.join(gz), &stored).unwrap();
    assert!(import(gz, "changed", false).contains("hits checksum mismatch"));
    assert!(!d.join("changed").exists());
    fs::remove_file(d.join(sidecar)).unwrap();
    assert!(!search(gz, &[]).status.success());
    assert_eq!(fs::read(d.join(gz)).unwrap(), stored);
    assert!(!d.join(sidecar).exists());
    fs::remove_file(d.join(gz)).unwrap();
    fs::write(d.join(sidecar), "keep").unwrap();
    assert!(!search(gz, &[]).status.success());
    assert_eq!(get(d, sidecar), "keep");
    assert!(!d.join(gz).exists());
    fs::write(d.join("hits.tsv.json"), "unrelated").unwrap();
    fs::remove_file(d.join("hits.tsv")).unwrap();
    assert!(!search("hits.tsv", &[]).status.success());
    assert_eq!(get(d, "hits.tsv.json"), "unrelated");
    assert!(!d.join("hits.tsv").exists());

    let extra = [
        "--candidate-fasta",
        "other=catalog.fa",
        "--candidate-summary",
        "summary.tsv",
    ];
    for name in ["catalog.fa.swissprot.tsv", "summary.tsv"] {
        fs::write(d.join(name), "sentinel").unwrap();
        assert!(!search("new.tsv.gz", &extra).status.success());
        assert_eq!(get(d, name), "sentinel");
        assert!(!d.join("new.tsv.gz").exists());
        assert!(!d.join("new.tsv.gz.json").exists());
        fs::remove_file(d.join(name)).unwrap();
    }
    let result = search("new.tsv.gz", &extra);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert!(get(d, "summary.tsv").contains("catalog.fa.swissprot.tsv"));
    assert!(get(d, "catalog.fa.swissprot.tsv").contains("P001"));
}

#[test]
fn review_hsps_follow_translation_direction() {
    let tmp = fixture();
    let d = tmp.path();
    batch(d, &["--manifest", "a.json"], true);
    let query = "batch/0001/assembly/full.fa";
    let catalog = get(d, query);
    let mut record = catalog.split('>').nth(1).unwrap().lines();
    let id = record.next().unwrap().split_whitespace().next().unwrap();
    let n = record.map(str::len).sum::<usize>();
    assert!(n >= 600);
    fs::write(
        d.join("map.tsv"),
        "accession\tgo\tec\tpfam\tsource\nP001\tGO:0000123\t1.1.1.1\tPF00001\tcurated\n",
    )
    .unwrap();
    let mut results = vec![];
    for (frame, start, step) in [(1, 1, 1), (-1, n as i32, -1)] {
        for wrong in [true, false] {
            let out = format!("ann{frame}{wrong}");
            let mut hits = String::new();
            for i in [0, 1] {
                let q = start + step * i * 300;
                let s = 1 + 100 * if wrong { 1 - i } else { i };
                hits += &format!("{id}\tsp|P001|protein\t100\t100\t0\t0\t{q}\t{}\t{s}\t{}\t1e-30\t80\t{frame}\tenzyme\n",q+299*step,s+99);
            }
            fs::write(d.join("hits.tsv"), &hits).unwrap();
            bind(d, query, 1);
            cli(
                d,
                &[
                    "annotate",
                    "--sample",
                    "batch/0001",
                    "--hits",
                    "hits.tsv",
                    "--mapping",
                    "map.tsv",
                    "--source",
                    "test",
                    "-o",
                    &out,
                ],
                true,
            );
            assert_eq!(get(d, &format!("{out}/alignments.tsv")), hits);
            let tab = get(d, &format!("{out}/annotations.tsv"));
            results.push((wrong, tab));
        }
    }
    for (wrong, tab) in &results {
        let expected = if *wrong {
            "discordant_hsps\tinferred_uncertain"
        } else {
            "strong_unique\tinferred"
        };
        assert!(
            tab.contains(&format!("{expected}\tGO:0000123\t1.1.1.1\tPF00001")),
            "{results:?}"
        );
    }
}

#[cfg(unix)]
#[test]
fn late_engine_outputs_never_replace_staging_sentinels() {
    let tmp = fixture();
    let d = tmp.path();
    lineage(d);
    // Install the competing file synchronously as the first input opens.
    // Each process has one private staging directory.
    let hook = r#"
    static int injected;
    if (!injected++) {
        char name[128], path[512];
        FILE *target = fopen("target", "r");
        if (!target || !fgets(name, sizeof(name), target)) return 1;
        fclose(target);
        glob_t matches;
        if (glob(".mintx-in-progress-*", 0, NULL, &matches) || matches.gl_pathc != 1) return 1;
        snprintf(path, sizeof(path), "%s/%s",matches.gl_pathv[0],name);
        globfree(&matches);
        FILE *f = fopen(path, "wx");
        if (!f) return 1;
        fputs("keep",f);
        fclose(f);
    }
    "#;
    let c = fs::read_to_string("tests/fixtures/vdb.c")
        .unwrap()
        .replace(
            "#include <stdio.h>",
            "#include <stdio.h>\n#include <glob.h>",
        )
        .replace("mode[n] = 0;", &format!("mode[n] = 0;{hook}"));
    fs::write(d.join("test.c"), c).unwrap();
    assert!(std::process::Command::new("cc")
        .current_dir(d)
        .args(["-shared", "-fPIC", "test.c", "-o", "test-vdb"])
        .status()
        .unwrap()
        .success());
    let seq = sequence();
    let mut bases = seq.as_bytes()[..124].to_vec();
    bases.extend(b"NN");
    bases.extend(mintx_kmer::reverse_complement_sequence(
        &seq.as_bytes()[68..192],
    ));
    fs::write(d.join("bases"), bases).unwrap();
    fs::write(d.join("in.sra"), "mixed").unwrap();
    let mut m = data(d, "a.json");
    m["layout"] = json!("PE");
    m["runs"][0]["left"] = json!("in.sra");
    write(d, "in.json", m);
    for target in ["12.fa", "12.report.tsv", "12.markers.tsv", "0002.tsv"] {
        fs::write(d.join("target"), target).unwrap();
        let args = if target == "0002.tsv" {
            vec![
                "quant",
                "--transcripts",
                "catalog.fa",
                "--taxid",
                "42",
                "--manifest",
                "in.json",
                "--manifest",
                "b.json",
                "-t",
                "1",
                "-o",
                "out",
            ]
        } else {
            vec![
                "saturation",
                "--manifest",
                "in.json",
                "--depths",
                "7,12",
                "--lineage",
                "toy_odb12",
                "-l",
                "75",
                "-t",
                "1",
                "-o",
                "out",
            ]
        };
        let err = cli(d, &args, false);
        assert!(err.contains(target), "{err}");
        assert!(!d.join("out").exists());
        let dir = fs::read_dir(d)
            .unwrap()
            .flatten()
            .map(|e| e.path())
            .find(|p| {
                p.file_name()
                    .unwrap()
                    .to_string_lossy()
                    .starts_with(".mintx-in-progress-")
                    && p.join(target).is_file()
            })
            .unwrap();
        assert_eq!(fs::read(dir.join(target)).unwrap(), b"keep");
        fs::rename(dir, d.join(format!("saved-{target}"))).unwrap();
    }
}
