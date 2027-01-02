use std::fs;
use std::path::Path;
use std::process::{Command, Output};

use mintx_io::{Reader, Record};

fn assemble(dir: &Path, flags: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "assemble",
            "--no-default-outputs",
            "-1",
            "reads.fa",
            "-o",
            "out.fa",
            "--report",
            "report.tsv",
        ])
        .args(flags)
        .output()
        .unwrap()
}

fn reverse(seq: &str) -> String {
    let mut rec = Record {
        id: String::new(),
        seq: seq.as_bytes().to_vec(),
        qual: None,
    };
    rec.reverse_complement_in_place();
    String::from_utf8(rec.seq).unwrap()
}

const FRAGMENT: &str = concat!(
    "GCATTCTAAGCGAGACCGCGAAGGAATCGGAGCGGCTGAGAAGTCACCTACTCTC",
    "TGAAGCTCCTAGGTTGCGCTATCATGACGTCACAGAGTACGCATGAGTGATTGAT",
    "ATGGCTGCATGCGGCAATGAGCAGAGATTGCAGCCGCACTAACCCAAGTCCCTGA",
    "CTTGTGACGAAATACACTCGACGCA",
);

#[test]
fn v3_overlap_sampling_precedes_correction_and_parallel_batches() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mut noisy = FRAGMENT[..110].to_owned();
    noisy.replace_range(107..108, if &noisy[107..108] == "A" { "C" } else { "A" });
    let mut reads = String::new();
    let mut mates = String::new();
    let mate = reverse(&FRAGMENT[80..]);
    for i in 0..4101 {
        // Only the long, imperfect overlaps count toward the estimate.
        // The second batch and trailing partial batch contain short overlaps.
        let left = if i % 2048 < 1024 && i < 4096 {
            &noisy
        } else {
            &FRAGMENT[..94]
        };
        reads.push_str(&format!(">r{i}/1\n{left}\n"));
        mates.push_str(&format!(">r{i}/2\n{mate}\n"));
    }
    fs::write(dir.join("reads.fa"), reads).unwrap();
    fs::write(dir.join("mates.fa"), mates).unwrap();
    for (threads, correction) in [("1", "off"), ("2", "on"), ("4", "auto")] {
        let out = assemble(
            dir,
            &[
                "-2",
                "mates.fa",
                "-k",
                "25",
                "--threads",
                threads,
                "--correction",
                correction,
            ],
        );
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
        for entry in [
            if correction == "auto" {
                "correction_sample_fragments\t4101"
            } else {
                "correction_sample_fragments\t0"
            },
            "sample_pairs\t4096",
            "sample_overlap_pairs\t2048",
            "sample_overlap_bases\t61440",
            "sample_overlap_errors\t2048",
            "mate_overlap\tnoisy",
            "merged_pairs\t4101",
            "output_records\t1",
        ] {
            assert!(report.lines().any(|s| s == entry), "{report}");
        }
        let mut reader = Reader::from_path(&dir.join("out.fa")).unwrap();
        let seq = reader.next_record().unwrap().unwrap().seq;
        assert!(seq == FRAGMENT.as_bytes() || seq == reverse(FRAGMENT).as_bytes());
    }
}

#[test]
fn v3_learns_paired_adapters_and_clips_unmerged_mates_together() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let left = "ATCCTGGCACTACGCGTCTA";
    let right = "GTAGGGCCATGCTTATCGTT";
    let mut reads = String::new();
    let mut mates = String::new();
    // Both reads reach the far end of the same insert, at different
    // lengths. Only the overhangs agree across all these fragments.
    for i in 0..20 {
        let insert = &FRAGMENT[i..40 + 2 * i];
        reads.push_str(&format!(">r{i}/1\n{insert}{left}\n"));
        mates.push_str(&format!(">r{i}/2\n{}{right}\n", reverse(insert)));
    }
    // The opposite mate of each empty insert looks like a long supported
    // transcript. None of its bases should enter the graph or spectrum.
    for i in 20..24 {
        reads.push_str(&format!(">r{i}/1\n{left}\n"));
        mates.push_str(&format!(">r{i}/2\n{FRAGMENT}\n"));
    }
    fs::write(dir.join("reads.fa"), reads).unwrap();
    fs::write(dir.join("mates.fa"), mates).unwrap();
    for (threads, correction) in [("1", "off"), ("4", "on")] {
        let out = assemble(
            dir,
            &[
                "-2",
                "mates.fa",
                "-k",
                "25",
                "--threads",
                threads,
                "--correction",
                correction,
            ],
        );
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
        assert!(report.lines().any(|x| x == "output_records\t0"), "{report}");
        assert!(
            report.lines().any(|x| x == "sample_adapter_pairs\t20"),
            "{report}"
        );
        assert!(
            report.lines().any(|x| x == "adapter_clipped_pairs\t4"),
            "{report}"
        );
        assert!(
            report.lines().any(|x| x
                == format!(
                    "adapter_clipped_bases\t{}",
                    4 * (left.len() + FRAGMENT.len())
                )),
            "{report}"
        );
    }
}

fn fastq(name: &str, seq: &str) -> String {
    format!("@{name}\n{seq}\n+\n{}\n", "I".repeat(seq.len()))
}

fn joint_graph(layout: &str, runs: &[String], prefix: &str) -> serde_json::Value {
    use serde_json::json;
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let library = |id: &str, layout: &str, runs: &[String]| {
        let files: Vec<_> = runs.iter().enumerate().map(|(i, data)| {
            let name = format!("{id}{i}.fq");
            fs::write(dir.join(&name), data).unwrap();
            json!({"id":name, "taxid":42, "source":"fastq", "left":name, "interleaved":layout=="PE"})
        }).collect();
        json!({"sample":id, "tissue":id, "library":id, "library_type":"bulk-rna",
               "taxid":42, "layout":layout, "orientation":"forward", "trim":"off",
               "input_bases":0, "runs":files})
    };
    // A single nonoverlapping pair. Both ends are unique in this graph.
    let left = format!("{prefix}{}", dna(42, 100));
    let right = dna(33, 100);
    let pair = fastq("b/1", &left) + &fastq("b/2", &right);
    let control = fastq("c", &dna(78, 240)).repeat(5);
    let plan = json!({"schema":1,"species":"Synthetic plant","taxid":42,"libraries":[
        library("root", layout, runs), library("leaf","PE",&[pair]),
        library("flower","SE",&[control])
    ]});
    fs::write(dir.join("plan.json"), plan.to_string()).unwrap();
    let mut command = Command::new(env!("CARGO_BIN_EXE_mintx"));
    command.current_dir(dir).args([
        "workflow",
        "coassemble",
        "--plan",
        "plan.json",
        "--quant",
        "-o",
        "out",
    ]);
    let result = command.output().unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let summary: serde_json::Value =
        serde_json::from_slice(&fs::read(dir.join("out/summary.json")).unwrap()).unwrap();
    assert_eq!(summary["quantification"][1]["fit"]["fragments"], 1);
    let report = &summary["assembly"]["report"];
    assert_eq!(report["mate_overlap"], "per_library");
    let graph = fs::read_to_string(dir.join("out/assembly/graph.gfa")).unwrap();
    for seq in [left, right] {
        assert!(
            graph.contains(&seq) || graph.contains(&reverse(&seq)),
            "missing intact mate {seq}, clipped {} pairs and {} inline bases",
            report["adapter_clipped_pairs"],
            report["inline_clipped_bases"]
        );
    }
    // A partial catalog made with the pooled policy must not accept a
    // new quantification stage. Restore the original plan and retry.
    let run = dir.join("out/run.json");
    let original = fs::read(&run).unwrap();
    let mut old = summary["provenance"].clone();
    assert_eq!(old["fragment_clipping"], "per_library_post_overlap_v1");
    old["fragment_clipping"] = json!("post_overlap_v1");
    fs::remove_file(dir.join("out/summary.json")).unwrap();
    for name in ["markers", "quant"] {
        fs::remove_dir_all(dir.join("out").join(name)).unwrap();
    }
    fs::write(&run, old.to_string()).unwrap();
    let stale = command.arg("--resume").output().unwrap();
    assert!(!stale.status.success());
    assert!(String::from_utf8_lossy(&stale.stderr)
        .contains("stale coassembly setting: fragment_clipping"));
    assert!(!dir.join("out/quant").exists());
    fs::write(&run, original).unwrap();
    let retry = command.output().unwrap();
    assert!(
        retry.status.success(),
        "{}",
        String::from_utf8_lossy(&retry.stderr)
    );
    let resumed: serde_json::Value =
        serde_json::from_slice(&fs::read(dir.join("out/summary.json")).unwrap()).unwrap();
    assert_eq!(summary["assembly"], resumed["assembly"]);
    assert_eq!(summary["quantification"], resumed["quantification"]);
    assert_eq!(
        graph,
        fs::read_to_string(dir.join("out/assembly/graph.gfa")).unwrap()
    );
    report.clone()
}

#[test]
fn coassembly_adapter_shared_across_technical_runs_stops_at_next_library() {
    let left = "ATCCTGGCACTACGCGTCTA";
    let mut runs = [String::new(), String::new()];
    for i in 0..16 {
        let insert = &FRAGMENT[i..40 + i + i % 4];
        runs[i / 8] += &fastq(&format!("a{i}/1"), &format!("{insert}{left}"));
        runs[i / 8] += &fastq(
            &format!("a{i}/2"),
            &(reverse(insert) + "GTAGGGCCATGCTTATCGTT"),
        );
    }
    let report = joint_graph("PE", &runs, left);
    assert_eq!(report["sample_adapter_pairs"], 16);
    assert_eq!(report["merged_pairs"], 16);
    assert_eq!(report["adapter_clipped_pairs"], 0);
}

#[test]
fn joint_catalog_respects_each_producers_trim_off_setting() {
    // A second filter would drop the short singleton and the entire
    // pair whose first mate begins with this adapter.
    let adapter = "AGATCGGAAGAGC";
    let run = fastq("short", "ACGT") + &fastq("full", &format!("{FRAGMENT}{adapter}"));
    let report = joint_graph("SE", &[run], adapter);
    assert_eq!(report["input_records"], 9);
    assert_eq!(
        report["input_bases"],
        4 + FRAGMENT.len() + 2 * adapter.len() + 200 + 5 * 240
    );
    assert!(report.get("trim").is_none());
}

#[test]
fn coassembly_inline_barcode_does_not_clip_matching_r1_in_next_library() {
    let transcript = dna(71, 8192 + 53);
    let reads = (0..8192)
        .map(|i| fastq(&format!("a{i}"), &format!("GTAT{}", &transcript[i..i + 54])))
        .collect();
    let report = joint_graph("SE", &[reads], "GTAT");
    assert_eq!(report["inline_clipped_bases"], 8192 * 4);
}

#[allow(dead_code)]
mod workflow_support;

mod catalog_boundaries {
    use super::{fs, Path};
    use crate::workflow_support::{catalog::*, *};
    use serde_json::json;

    #[cfg(unix)]
    #[test]
    fn fallback_layout_survives_archive_publication() {
        use std::os::unix::fs::DirBuilderExt;
        let t = public();
        let d = t.path();
        build_vdb(d);
        archive_pair(d);
        mock(d);
        fs::remove_file(d.join("entry")).unwrap();
        let dir = &d.join("cache").join(RUN);
        fs::DirBuilder::new()
            .recursive(true)
            .mode(0o700)
            .create(dir)
            .unwrap();
        fs::write(dir.join(format!("{RUN}.sra")), "abcdef").unwrap();
        write(
            d,
            "offer",
            json!([{"run_accession":RUN,"library_layout":"SINGLE","tax_id":42,"fastq_ftp":""}]),
        );
        let full = ncbi_file();
        write(
            d,
            "locate",
            json!({"result":[{"bundle":RUN,"status":200,"files":[full]}]}),
        );
        let err = run(d, DOWNLOAD, false);
        assert!(err.contains("paired spot"), "{err}");
        let requests = get(d, "requests");
        let receipts = || {
            [
                "DRR016127.sra.verified",
                "workflow-taxon.json",
                "ena-taxonomy.json",
                "workflow-identity.json",
            ]
            .map(|name| get(dir, name))
        };
        let before = receipts();
        let mut p = data(d, "plan.json");
        p["libraries"][2]["layout"] = json!("PE");
        write(d, "other.json", p);
        let err = cli(
            d,
            &[
                "coassemble",
                "--plan",
                "other.json",
                "--sra-cache",
                "cache",
                "-o",
                "other",
            ],
            false,
        );
        assert!(err.contains("layout"), "{err}");
        assert!(!d.join("other").exists());
        assert_eq!(receipts(), before);
        assert_eq!(get(d, "requests"), requests);
        assert_eq!(
            data(dir, "workflow-identity.json")["library_layout"],
            "SINGLE"
        );
    }

    #[test]
    fn damaged_catalog_cannot_be_read_as_a_legacy_sample() {
        let t = mixed();
        let d = t.path();
        run(d, &[], true);
        fs::remove_file(d.join("a.fq")).unwrap();
        let original = data(d, "out/summary.json");
        let mut changed = original.clone();
        let p = changed["provenance"].as_object_mut().unwrap();
        p.remove("resolved");
        p.remove("mode");
        write(d, "out/run.json", changed["provenance"].clone());
        write(d, "out/summary.json", changed);
        let args = ["products", "--sample", "out", "-o", "legacy"];
        cli(d, &args, false);
        assert!(!d.join("legacy").exists());
        write(d, "out/run.json", original["provenance"].clone());
        write(d, "out/summary.json", original);
        cli(d, &args, true);
    }

    fn parts(d: &Path, names: &[&str], casava: bool, paired: bool) {
        let template = sequence();
        for (i, name) in names.iter().enumerate() {
            let mut text = String::new();
            for b in name.bytes() {
                let start = (b - b'A') as usize * 70;
                let side = if paired && i != 0 { 2 } else { 1 };
                let label = if casava {
                    format!(" {side}:N:0:AC")
                } else {
                    format!("/{side}")
                };
                let start = start + 20 * (side - 1);
                text += &format!(
                    "@spot{b}{label}\n{}\n+\n{}\n",
                    &template[start..start + 80],
                    "I".repeat(80)
                );
            }
            fs::write(d.join(name), text).unwrap();
        }
    }

    #[test]
    fn adjacent_se_mates_across_runs() {
        for casava in [false, true] {
            for (left, budget) in [("AB", 0), ("ABD", 320)] {
                let t = mixed();
                let d = t.path();
                let mut p = data(d, "plan.json");
                parts(d, &[left, "BCD"], casava, true);
                p["libraries"][2]["runs"] = json!([se_run(left), se_run("BCD")]);
                p["libraries"][2]["input_bases"] = json!(budget);
                write(d, "plan.json", p);
                let err = run(d, &[], false);
                assert!(err.contains("paired FASTQ"), "{err}");
                assert!(!d.join("out").exists());
                fs::write(d.join("BCD"), get(d, "BCD").replace("@spot66", "@other")).unwrap();
                run(d, &["--quant"], true);
            }
        }
    }

    #[test]
    fn whole_run_repeated_over_technical_boundaries() {
        let t = mixed();
        let d = t.path();
        let mut p = data(d, "plan.json");
        let ids = ["A", "BC", "AB", "C", "ABC"];
        parts(d, &ids, false, false);
        for names in [ids, ["ABC", "A", "BC", "AB", "C"]] {
            p["libraries"][2]["runs"] = names.iter().map(|id| se_run(id)).collect();
            write(d, "plan.json", p.clone());
            assert!(run(d, &["--quant"], false).contains("duplicate"));
            assert!(!d.join("out").exists());
        }
    }

    #[test]
    fn whole_labelled_library_opposed_by_other_se_libraries() {
        for casava in [false, true] {
            let t = mixed();
            let d = t.path();
            let mut p = data(d, "plan.json");
            parts(d, &["ABC", "A", "BC"], casava, true);
            for order in [["ABC", "A", "BC"], ["A", "BC", "ABC"], ["BC", "A", "ABC"]] {
                let libs = p["libraries"].as_array_mut().unwrap();
                libs.truncate(2);
                libs.extend(order.map(|name| library(name, name, "SE", json!([se_run(name)]))));
                write(d, "plan.json", p.clone());
                assert!(run(d, &[], false).contains("complementary"));
                assert!(!d.join("out").exists());
            }
        }
    }

    #[test]
    fn distinct_named_libraries_and_incidental_overlap_are_valid() {
        let t = mixed();
        let d = t.path();
        let mut p = data(d, "plan.json");
        parts(d, &["ABC", "A", "BC"], true, true);
        fs::write(d.join("BC"), get(d, "BC").replace("@spot67", "@other")).unwrap();
        let libs = p["libraries"].as_array_mut().unwrap();
        libs.extend(
            ["ABC", "A", "BC"].map(|name| library(name, name, "SE", json!([se_run(name)]))),
        );
        write(d, "plan.json", p);
        run(d, &["--quant"], true);
    }

    #[test]
    fn capped_whole_declarations_match_but_incidental_endpoints_do_not() {
        for mates in [false, true] {
            let t = mixed();
            let d = t.path();
            let mut p = data(d, "plan.json");
            let names = ["ABC", "A", "BC", "D"];
            parts(d, &names, true, mates);
            for name in names {
                let full = get(d, name)
                    + &format!(
                        "@extra{name}\n{}\n+\n{}\n",
                        "T".repeat(241),
                        "I".repeat(241)
                    );
                fs::write(d.join(name), full).unwrap();
            }
            let libs = p["libraries"].as_array_mut().unwrap();
            if mates {
                for name in names {
                    let mut l = library(name, name, "SE", json!([se_run(name)]));
                    l["input_bases"] = json!(240);
                    libs.push(l);
                }
            } else {
                libs[2]["runs"] = names.iter().map(|n| se_run(n)).collect();
                libs[2]["input_bases"] = json!(960);
            }
            write(d, "plan.json", p);
            let err = run(d, &[], false);
            assert!(
                err.contains(if mates { "complementary" } else { "duplicate" }),
                "{err}"
            );
            assert!(!d.join("out").exists());
            fs::write(d.join("ABC"), get(d, "ABC").replace("@spot66", "@other")).unwrap();
            run(d, &[], true);
        }
    }
}

#[test]
fn v3_gfa_records_both_visits_to_a_supported_repeat() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let repeated = "GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACGC";
    let seq = format!(
        "{}{repeated}TCAGATGACTCAATGCTGA{repeated}{}",
        &FRAGMENT[..120],
        &FRAGMENT[120..]
    );
    let reads = (0..3)
        .map(|i| format!(">r{i}\n{seq}\n"))
        .collect::<String>();
    fs::write(dir.join("reads.fa"), reads).unwrap();
    let out = assemble(dir, &["-k", "25", "--gfa", "graph.gfa"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
    assert!(report.contains("\ntandem_paths\t1\n"), "{report}");
    let gfa = fs::read_to_string(dir.join("graph.gfa")).unwrap();
    let path = gfa.lines().find(|s| s.starts_with("P\ttx1\t")).unwrap();
    let segments = path
        .split('\t')
        .nth(2)
        .unwrap()
        .split(',')
        .collect::<Vec<_>>();
    assert_eq!(segments.len(), 5);
    assert_eq!(segments[1], segments[3]);
    assert!(path.ends_with("\t25M,25M,25M,25M"));
    let mut reader = Reader::from_path(&dir.join("out.fa")).unwrap();
    let read = reader.next_record().unwrap().unwrap();
    assert!(read.seq == seq.as_bytes() || read.seq == reverse(&seq).as_bytes());
    assert!(reader.next_record().unwrap().is_none());
}

#[test]
fn v3_distinguishes_sequence_overlaps_from_fragment_bridges() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mut reads = String::new();
    for i in 0..3 {
        reads.push_str(&format!(
            ">a{i}\n{}\n>b{i}\n{}\n",
            &FRAGMENT[..110],
            &FRAGMENT[89..]
        ));
    }
    fs::write(dir.join("reads.fa"), reads).unwrap();
    let out = assemble(
        dir,
        &[
            "-k",
            "25",
            "--gfa",
            "graph.gfa",
            "--component-confidence",
            "confidence.tsv",
        ],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let read = |name: &str| fs::read_to_string(dir.join(name)).unwrap();
    let report = read("report.tsv");
    for entry in [
        "fragment_bridges\t0",
        "mate_overlap\tsingle",
        "sample_pairs\t0",
        "overlap_bridges\t1",
        "output_records\t1",
    ] {
        assert!(report.lines().any(|s| s == entry), "{report}");
    }
    assert!(read("confidence.tsv").contains("tx1\t190\t2\t0\t"));
    let gfa = read("graph.gfa");
    for prefix in ["L\t", "P\ttx1\t"] {
        assert!(gfa
            .lines()
            .any(|line| line.starts_with(prefix) && line.ends_with("\t21M")));
    }
    let mut reader = Reader::from_path(&dir.join("out.fa")).unwrap();
    let seq = reader.next_record().unwrap().unwrap().seq;
    assert!(seq == FRAGMENT.as_bytes() || seq == reverse(FRAGMENT).as_bytes());
    assert!(reader.next_record().unwrap().is_none());
}

#[test]
fn v3_auto_k_outputs_the_paired_transcript_and_its_graph_path() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let left = &FRAGMENT[..100];
    let right = reverse(&FRAGMENT[90..]);
    for (name, mate, bases) in [("reads.fa", 1, left), ("mates.fa", 2, &right)] {
        let reads = (0..3)
            .map(|i| format!(">r{i}/{mate} note\n{bases}\n"))
            .collect::<String>();
        fs::write(dir.join(name), reads).unwrap();
    }
    let flags = [
        "-2",
        "mates.fa",
        "--gfa",
        "graphs/out.gfa",
        "--component-confidence",
        "confidence.tsv",
        "-l",
        "180",
    ];
    let result = assemble(dir, &flags);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let read = |name: &str| fs::read_to_string(dir.join(name)).unwrap();
    let report = read("report.tsv");
    for value in [
        "engine\tv3",
        "k\t25",
        "input_records\t6",
        "mate_overlap\tstandard",
        "sample_pairs\t3",
        "merged_pairs\t0",
        "fragment_bridges\t1",
        "phased_paths\t0",
        "splice_paths\t0",
        "orf_branch_paths\t0",
        "output_records\t1",
    ] {
        assert!(report.lines().any(|s| s == value), "{report}");
    }
    let mut reader = Reader::from_path(&dir.join("out.fa")).unwrap();
    let rec = reader.next_record().unwrap().unwrap();
    assert_eq!(rec.id, "tx1");
    assert!(rec.seq == FRAGMENT.as_bytes() || rec.seq == reverse(FRAGMENT).as_bytes());
    assert!(reader.next_record().unwrap().is_none());
    assert!(read("confidence.tsv").contains("tx1\t190\t2\t1\t"));
    let gfa = read("graphs/out.gfa");
    assert!(gfa
        .lines()
        .any(|s| s.starts_with("L\t") && s.ends_with("\t10M")));
    assert!(gfa
        .lines()
        .any(|s| s.starts_with("P\ttx1\t") && s.ends_with("\t10M")));
    let fasta = read("out.fa");
    assert!(assemble(dir, &flags).status.success());
    assert_eq!(read("graphs/out.gfa"), gfa);
    assert_eq!(read("out.fa"), fasta);
}

#[test]
fn v3_suppresses_an_isolated_fragment_but_preserves_its_graph_segment() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let flags = [
        "-2",
        "mates.fa",
        "--gfa",
        "out.gfa",
        "--component-confidence",
        "confidence.tsv",
    ];
    // Tile a longer control so the 190-base segment is short relative
    // to this library. The control must remain in every output.
    let mut state = 9059_u64;
    let control: String = (0..450)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect();
    // Two merged inserts overlap in the middle of a 190-base segment.
    // Repeating the first insert confirms its left end.
    for starts in [&[0, 40][..], &[0, 40, 0][..]] {
        let mut left = String::new();
        let mut right = String::new();
        let inserts = (0..=300)
            .step_by(50)
            .map(|start| &control[start..start + 150])
            .chain(starts.iter().map(|&start| &FRAGMENT[start..start + 150]));
        for (i, insert) in inserts.enumerate() {
            left.push_str(&format!(">r{i}/1\n{}\n", &insert[..100]));
            right.push_str(&format!(">r{i}/2\n{}\n", reverse(&insert[50..])));
        }
        fs::write(dir.join("reads.fa"), left).unwrap();
        fs::write(dir.join("mates.fa"), right).unwrap();
        assert!(assemble(dir, &flags).status.success());
        let read = |name: &str| fs::read_to_string(dir.join(name)).unwrap();
        let report = read("report.tsv");
        let n = 1 + usize::from(starts.len() == 3);
        assert!(report.contains(&format!("merged_pairs\t{}\n", starts.len() + 7)));
        assert!(report.contains(&format!("output_records\t{n}\n")));
        assert!(report.contains("prune_shallow_fragments\tfalse\n"));
        assert!(read("out.fa").starts_with(">tx1 len=450\n"));
        assert_eq!(read("out.fa").matches('>').count(), n);
        assert_eq!(read("confidence.tsv").lines().count(), n + 1);
        let graph = read("out.gfa");
        assert!(graph.contains(FRAGMENT) || graph.contains(&reverse(FRAGMENT)));
        assert_eq!(graph.lines().filter(|s| s.starts_with("P\t")).count(), n);
        let mut prune = flags.to_vec();
        prune.push("--prune-shallow-fragments");
        assert!(assemble(dir, &prune).status.success());
        assert!(read("report.tsv").contains("prune_shallow_fragments\ttrue\n"));
        let mut keep = flags.to_vec();
        keep.push("--keep-short-fragments");
        assert!(assemble(dir, &keep).status.success());
        assert!(read("out.fa").contains(">tx2 len=190\n"));
        assert!(read("confidence.tsv").contains("tx2\t190\t1\t0\t"));
        assert!(read("out.gfa").contains("P\ttx2\t"));
        keep.extend(["--min-len", "191"]);
        assert!(assemble(dir, &keep).status.success());
        assert!(read("out.fa").starts_with(">tx1 len=450\n"));
        assert_eq!(read("out.fa").matches('>').count(), 1);
    }
}

#[test]
fn shallow_fragment_pruning_requires_eukaryotic_filtering_for_both_layouts() {
    let temp = tempfile::tempdir().unwrap();
    for flags in [
        vec!["--organism", "prokaryote"],
        vec!["--keep-short-fragments"],
        vec!["-2", "mates.fa", "--organism", "prokaryote"],
        vec!["-2", "mates.fa", "--keep-short-fragments"],
    ] {
        let mut args = vec!["--prune-shallow-fragments"];
        args.extend(flags);
        let out = assemble(temp.path(), &args);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr).contains("--prune-shallow-fragments"));
        assert!(!temp.path().join("out.fa").exists());
    }
}

#[test]
fn single_end_fragment_pruning_is_opt_in_and_preserves_the_long_control() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mut state = 9059_u64;
    let control: String = (0..600)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect();
    let mut input = String::new();
    for (i, read) in (0..=450)
        .step_by(50)
        .map(|start| &control[start..start + 150])
        .chain([&FRAGMENT[..150], &FRAGMENT[40..]])
        .enumerate()
    {
        input.push_str(&format!(">r{i}\n{read}\n"));
    }
    fs::write(dir.join("reads.fa"), input).unwrap();
    assert!(assemble(dir, &[]).status.success());
    let original = fs::read_to_string(dir.join("out.fa")).unwrap();
    assert!(original.contains(">tx2 len=190\n"));
    assert!(assemble(
        dir,
        &["--prune-shallow-fragments", "--filtered", "discard.fa"]
    )
    .status
    .success());
    let filtered = fs::read_to_string(dir.join("out.fa")).unwrap();
    assert_eq!(filtered, original.split(">tx2").next().unwrap());
    assert!(filtered.contains(">tx1 len=600\n"));
    assert!(fs::read_to_string(dir.join("discard.fa"))
        .unwrap()
        .contains("reason=singleton"));
    let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
    assert!(report.contains("mate_overlap\tsingle\n"));
    assert!(report.contains("prune_shallow_fragments\ttrue\n"));
}

#[test]
fn v3_terminal_correction_leaves_exact_gfa_overlaps() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mut left = FRAGMENT[..100].to_owned();
    let terminal = if left.ends_with('T') { "A" } else { "T" };
    left.replace_range(99.., terminal);
    // Only the first left read extends into the region shared with R2.
    let shorter = &FRAGMENT[..78];
    let right = reverse(&FRAGMENT[84..]);
    fs::write(
        dir.join("reads.fa"),
        format!(">a/1\n{left}\n>b/1\n{shorter}\n>c/1\n{shorter}\n"),
    )
    .unwrap();
    fs::write(
        dir.join("mates.fa"),
        format!(">a/2\n{right}\n>b/2\n{right}\n>c/2\n{right}\n"),
    )
    .unwrap();
    let result = assemble(
        dir,
        &[
            "-2",
            "mates.fa",
            "--min-len",
            "190",
            "-k",
            "25",
            "--gfa",
            "graph.gfa",
        ],
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
    for value in ["trimmed_bases\t1", "trimmed_ends\t1", "fragment_bridges\t1"] {
        assert!(report.lines().any(|s| s == value), "{report}");
    }
    let mut reader = Reader::from_path(&dir.join("out.fa")).unwrap();
    let rec = reader.next_record().unwrap().unwrap();
    assert!(rec.seq == FRAGMENT.as_bytes() || rec.seq == reverse(FRAGMENT).as_bytes());
    assert!(reader.next_record().unwrap().is_none());
    let gfa = fs::read_to_string(dir.join("graph.gfa")).unwrap();
    for kind in ["L\t", "P\ttx1\t"] {
        assert!(
            gfa.lines()
                .any(|s| s.starts_with(kind) && s.ends_with("\t15M")),
            "{gfa}"
        );
    }
}

#[test]
fn v3_short_contigs_respect_the_explicit_minimum() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(
        dir.join("reads.fa"),
        format!(">a\n{FRAGMENT}\n>b\n{FRAGMENT}\n"),
    )
    .unwrap();
    for (args, minimum, expected) in [
        (&[][..], 150, true),
        (&["--min-len", "200"][..], 200, false),
    ] {
        assert!(assemble(dir, args).status.success());
        let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
        assert!(report.lines().any(|s| s == format!("min_len\t{minimum}")));
        let output = fs::read_to_string(dir.join("out.fa")).unwrap();
        assert_eq!(output.starts_with('>'), expected);
    }
}

#[test]
fn v3_single_end_honors_explicit_k_and_length_cutoff() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(
        dir.join("reads.fa"),
        format!(">a\n{FRAGMENT}\n>b\n{FRAGMENT}\n"),
    )
    .unwrap();
    for (len, keep) in [("190", true), ("191", false)] {
        let result = assemble(dir, &["-k", "21", "--min-len", len]);
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
        assert!(report.contains("\nk\t21\n"));
        assert_eq!(!fs::read(dir.join("out.fa")).unwrap().is_empty(), keep);
    }
}

#[test]
fn v3_rejects_mismatched_inputs_and_unsupported_options_before_publication() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("reads.fa"), ">a/1\nACGT\n>b/1\nTGCA\n").unwrap();
    fs::write(dir.join("wrong.fa"), ">a/2\nACGT\n>c/2\nTGCA\n").unwrap();
    fs::write(dir.join("short.fa"), ">a/2\nACGT\n").unwrap();
    fs::write(dir.join("out.fa"), "previous").unwrap();
    for (flags, msg) in [
        (
            vec!["-2", "wrong.fa"],
            "mate ID mismatch at pair 2: b/1 and c/2",
        ),
        (vec!["-2", "short.fa"], "different record counts at pair 2"),
        (vec!["--k", "24"], "v3 k must be"),
        (vec!["--threads", "0"], "thread count must be positive"),
        (vec!["--correction", "bad"], "expected auto, on or off"),
        (vec!["--min-len", "0"], "length must be positive"),
        (vec!["--v2-balanced"], "unexpected argument '--v2-balanced'"),
        (vec!["-m", "4"], "unexpected argument '-m'"),
    ] {
        let result = assemble(dir, &flags);
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && stderr.contains(msg),
            "{flags:?} {stderr}"
        );
        assert_eq!(fs::read(dir.join("out.fa")).unwrap(), b"previous");
        assert!(!dir.join("report.tsv").exists());
    }
}

#[test]
fn v3_batch_boundaries_leave_paths_and_evidence_unchanged() {
    use std::io::Write;
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let reads = dir.join("reads.fa");
    let left = &FRAGMENT[..100];
    let right = reverse(&FRAGMENT[90..]);
    let mut r1 = String::new();
    let mut r2 = String::new();
    for i in 0..4099 {
        r1.push_str(&format!(">r{i}/1\n{left}\n"));
        r2.push_str(&format!(">r{i}/2\n{right}\n"));
    }
    fs::write(&reads, r1).unwrap();
    fs::write(dir.join("r2.fa"), r2).unwrap();
    let run = |workers| {
        assemble(
            dir,
            &[
                "-2",
                "r2.fa",
                "--gfa",
                "paths.gfa",
                "-l",
                "180",
                "--component-confidence",
                "details.tsv",
                "--threads",
                workers,
            ],
        )
    };
    let mut expected = None;
    for workers in ["1", "2", "4", "6", "8"] {
        let output = run(workers);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let files = ["out.fa", "paths.gfa", "details.tsv"].map(|p| fs::read(dir.join(p)).unwrap());
        assert!(files.iter().all(|file| !file.is_empty()));
        if let Some(previous) = &expected {
            assert_eq!(previous, &files);
        }
        expected = Some(files);
    }
    let mut extra = fs::OpenOptions::new().append(true).open(reads).unwrap();
    writeln!(extra, ">unmatched/1\n{left}").unwrap();
    let output = run("4");
    assert!(!output.status.success());
    assert!(
        String::from_utf8_lossy(&output.stderr).contains("different record counts at pair 4100")
    );
    // Forced correction samples just 4096 pairs. The error reaches the
    // pipeline with the spectrum lanes and graph input workers running.
    let output = assemble(dir, &["-2", "r2.fa", "-t", "8", "--correction", "on"]);
    assert!(!output.status.success());
    assert!(
        String::from_utf8_lossy(&output.stderr).contains("different record counts at pair 4100")
    );
    let files = ["out.fa", "paths.gfa", "details.tsv"].map(|p| fs::read(dir.join(p)).unwrap());
    assert_eq!(files, expected.unwrap());
}

#[test]
fn uncorrected_interleaved_batches_keep_quality_votes_and_reject_a_late_missing_mate() {
    use std::fmt::Write;

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let scratch = dir.join("scratch");
    fs::create_dir(&scratch).unwrap();
    // Cross the sampling boundary and finish with one pair in a new batch.
    // Alternate inserts that grow the left record with non-overlapping mates.
    let mut input = String::new();
    let right = reverse(&FRAGMENT[75..]);
    let mut noisy = FRAGMENT[..120].to_owned();
    noisy.replace_range(90..91, if &noisy[90..91] == "A" { "C" } else { "A" });
    for i in 0..7169 {
        let left = if i % 3 == 0 { &FRAGMENT[..70] } else { &noisy };
        writeln!(input, "@r{i}/1\n{left}\n+\n{}", "5".repeat(left.len())).unwrap();
        writeln!(input, "@r{i}/2\n{right}\n+\n{}", "I".repeat(right.len())).unwrap();
    }
    let run = |threads| {
        assemble(
            dir,
            &[
                "--interleaved",
                "--correction",
                "off",
                "-t",
                threads,
                "--fragment-storage",
                "disk",
                "--scratch-dir",
                "scratch",
            ],
        )
    };
    fs::write(dir.join("reads.fa"), &input).unwrap();
    let mut expected = None;
    for threads in ["1", "4", "6", "8", "8"] {
        let output = run(threads);
        assert!(output.status.success(), "{output:?}");
        let fasta = fs::read(dir.join("out.fa")).unwrap();
        assert!(!fasta.is_empty());
        let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
        assert!(report.contains("merged_pairs\t4779\n"), "{report}");
        let counts = report
            .lines()
            .filter(|s| !s.starts_with("threads\t") && !s.contains("_ms\t"))
            .map(str::to_owned)
            .collect::<Vec<_>>();
        let result = (fasta, counts);
        if let Some(previous) = &expected {
            assert_eq!(previous, &result);
        }
        expected = Some(result);
    }
    let saved = fs::read(dir.join("report.tsv")).unwrap();
    input.push_str("@extra/1\nACGT\n+\nIIII\n");
    fs::write(dir.join("reads.fa"), input).unwrap();
    let failed = run("8");
    assert!(!failed.status.success());
    assert!(
        String::from_utf8_lossy(&failed.stderr).contains("missing interleaved mate at pair 7170")
    );
    assert_eq!(fs::read(dir.join("out.fa")).unwrap(), expected.unwrap().0);
    assert_eq!(fs::read(dir.join("report.tsv")).unwrap(), saved);
    assert!(scratch.read_dir().unwrap().next().is_none());
}

#[test]
fn correction_is_configurable_and_preserves_explicit_k() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let seq = &FRAGMENT[..75];
    let mut variant = seq.to_owned();
    variant.replace_range(35..36, if &seq[35..36] == "A" { "G" } else { "A" });
    fs::write(
        dir.join("reads.fa"),
        format!(">a\n{seq}\n>b\n{seq}\n>c\n{variant}\n"),
    )
    .unwrap();
    for (mode, requested, k, edits) in [
        ("off", "0", 23, 0),
        ("auto", "0", 23, 0),
        ("on", "0", 25, 1),
        ("on", "21", 21, 1),
    ] {
        let output = assemble(dir, &["--correction", mode, "-k", requested, "-l", "55"]);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
        for value in [
            format!("k\t{k}"),
            format!("corrected_bases\t{edits}"),
            format!("corrected_reads\t{edits}"),
        ] {
            assert!(report.lines().any(|s| s == value), "{report}");
        }
        if edits == 1 {
            let fasta = fs::read_to_string(dir.join("out.fa")).unwrap();
            assert!(
                fasta.contains(seq) || fasta.contains(&reverse(seq)),
                "{fasta}"
            );
        }
    }
}

#[test]
fn v3_automatic_correction_is_deterministic_across_batches() {
    use std::fmt::Write;

    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mut input = String::new();
    // Abundant contexts are excluded from the noise estimate. The first
    // 8,192 fragments by themselves cannot distinguish clean and noisy data.
    for n in 0..8192 {
        writeln!(input, ">abundant{n}\n{}", &FRAGMENT[..75]).unwrap();
    }
    for n in 0..2000_u64 {
        let mut state = n;
        let seq: String = (0..75)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 62) as usize] as char
            })
            .collect();
        let mut error = seq.clone();
        error.replace_range(37..38, if &seq[37..38] == "A" { "C" } else { "A" });
        writeln!(
            input,
            ">a{n}\n{seq}\n>b{n}\n{}\n>c{n}\n{error}",
            reverse(&seq)
        )
        .unwrap();
    }
    fs::write(dir.join("reads.fa"), input).unwrap();
    let mut expected = None;
    for threads in ["1", "2", "4", "8"] {
        let result = assemble(
            dir,
            &[
                "--threads",
                threads,
                "-l",
                "55",
                "--gfa",
                "graph.gfa",
                "--component-confidence",
                "depth.tsv",
            ],
        );
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
        for stat in [
            "correction\ttrue",
            "corrected_bases\t2000",
            "corrected_reads\t2000",
            "input_records\t14192",
            "correction_sample_fragments\t14192",
        ] {
            assert!(report.lines().any(|s| s == stat), "{report}");
        }
        let files = ["out.fa", "graph.gfa", "depth.tsv"].map(|p| fs::read(dir.join(p)).unwrap());
        if let Some(previous) = expected {
            assert!(files == previous);
        }
        expected = Some(files);
    }
}

#[test]
fn representatives_keep_the_original_transcript_ids_and_main_assembly() {
    use std::fmt::Write;
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mut state = 856_u64;
    let seq: String = (0..390)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect();
    let shorter = format!("{}{}", &seq[..175], &seq[176..]);
    let mut input = String::new();
    for i in 0..8 {
        writeln!(input, ">a{i}\n{seq}\n>b{i}\n{shorter}").unwrap();
    }
    fs::write(dir.join("reads.fa"), input).unwrap();
    assert!(assemble(dir, &["-k", "25"]).status.success());
    let all = fs::read_to_string(dir.join("out.fa")).unwrap();
    assert_eq!(all.matches('>').count(), 2);
    assert!(!fs::read_to_string(dir.join("report.tsv"))
        .unwrap()
        .contains("representative_records"));
    let mut expected = None;
    for threads in ["1", "4"] {
        let out = assemble(
            dir,
            &[
                "-k",
                "25",
                "--threads",
                threads,
                "--representatives",
                "rep.fa",
                "--representative-map",
                "groups.tsv",
            ],
        );
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(fs::read_to_string(dir.join("out.fa")).unwrap(), all);
        let rep = fs::read_to_string(dir.join("rep.fa")).unwrap();
        let map = fs::read_to_string(dir.join("groups.tsv")).unwrap();
        assert_eq!(rep.matches('>').count(), 1);
        assert!(all.contains(&rep));
        let id = rep[1..].split_whitespace().next().unwrap();
        let mut rows = map.lines();
        assert_eq!(
            rows.next(),
            Some("transcript\trepresentative\tlength\torf_aa")
        );
        for i in 1..=2 {
            assert!(rows.next().unwrap().starts_with(&format!("tx{i}\t{id}\t")));
        }
        assert!(rows.next().is_none());
        assert!(fs::read_to_string(dir.join("report.tsv"))
            .unwrap()
            .contains("representative_records\t1\n"));
        let pair = (rep, map);
        if let Some(previous) = &expected {
            assert_eq!(previous, &pair);
        }
        expected = Some(pair);
    }
}

#[test]
fn distinct_grouping_only_splits_representatives_and_their_totals() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let missing = assemble(dir, &["--representative-grouping", "distinct"]);
    assert_eq!(missing.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&missing.stderr).contains("--representatives"));
    assert!(!dir.join("out.fa").exists());

    // Exclude T at codon starts so both internal alternatives preserve the ORF.
    let mut state = 856_u64;
    let mut coding = |n| {
        (0..n)
            .map(|i| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                let bases = if i % 3 == 0 { b"ACGG" } else { b"ACGT" };
                bases[(state >> 62) as usize] as char
            })
            .collect::<String>()
    };
    let left = coding(207);
    let right = coding(207);
    let mut path = || format!("ATG{left}{}{right}TAA", coding(120));
    let (a, b) = (path(), path());
    let reads = (0..8)
        .map(|i| format!(">a{i}\n{a}\n>b{i}\n{b}\n"))
        .collect::<String>();
    fs::write(dir.join("reads.fa"), reads).unwrap();

    let run = |flags: &[&str]| {
        let mut args = vec![
            "-k",
            "25",
            "--representatives",
            "rep.fa",
            "--representative-map",
            "map.tsv",
            "--representative-quant",
            "totals.tsv",
            "--quant-out",
            "quant.tsv",
        ];
        args.extend_from_slice(flags);
        let out = assemble(dir, &args);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        ["out.fa", "quant.tsv", "rep.fa", "map.tsv", "totals.tsv"]
            .map(|name| fs::read_to_string(dir.join(name)).unwrap())
    };
    let standard = run(&[]);
    assert_eq!(standard, run(&["--representative-grouping", "standard"]));
    assert_eq!(standard[2].matches('>').count(), 1);
    assert!(standard[4].contains("\t2\t16.000000\t1000000.000000\t"));
    let distinct = run(&["--representative-grouping", "distinct"]);
    assert_eq!(distinct[..2], standard[..2]);
    assert_eq!(distinct[2], distinct[0]);
    assert_eq!(
        distinct[3].lines().skip(1).collect::<Vec<_>>(),
        ["tx1\ttx1\t540\t179", "tx2\ttx2\t540\t179",]
    );
    assert_eq!(
        distinct[4]
            .matches("\t1\t8.000000\t500000.000000\t")
            .count(),
        2
    );
}

#[test]
fn reject_conflicting_representative_paths() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("reads.fa"), b"preserved").unwrap();
    fs::hard_link(dir.join("reads.fa"), dir.join("alias.fa")).unwrap();
    for flags in [
        &["--representatives", "./out.fa"][..],
        &[
            "--representatives",
            "rep.fa",
            "--representative-map",
            "rep.fa",
        ],
        &[
            "--representatives",
            "rep.fa",
            "--representative-map",
            "alias.fa",
        ],
        &["--representative-map", "groups.tsv"],
    ] {
        let result = assemble(dir, flags);
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains("representative"));
    }
    assert_eq!(fs::read(dir.join("reads.fa")).unwrap(), b"preserved");
    assert!(!dir.join("out.fa").exists() && !dir.join("rep.fa").exists());
}

fn mapped(dir: &Path, flags: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "representatives",
            "-i",
            "input.fa",
            "--gene-map",
            "genes.tsv",
            "-o",
            "rep.fa",
        ])
        .args(flags)
        .output()
        .unwrap()
}

#[test]
fn mapped_representatives_use_strand_and_preserve_full_sequences() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let cds = format!("ATG{}TAA", "GCT".repeat(99));
    let rev = reverse(&format!("CC{cds}G"));
    let input = format!(">z\n{rev}\n>longer\n{}\n>tx annotation\n{rev}\n>short\nAGCT\n>fallback\nAACGT\n>other\n{cds}\n","C".repeat(400));
    fs::write(dir.join("input.fa"), input).unwrap();
    fs::write(
        dir.join("genes.tsv"),
        "# comment\nz\tg\nlonger\tg\t+\ntx\tg\t-\nshort\th\nfallback\th\n",
    )
    .unwrap();
    for coding in [false, true] {
        let result = mapped(dir, if coding { &["--coding-only"] } else { &[] });
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        assert!(
            String::from_utf8_lossy(&result.stderr).contains("5 mapped transcripts (1 unmapped)")
        );
        let mut reader = Reader::from_path(&dir.join("rep.fa")).unwrap();
        let first = reader.next_record().unwrap().unwrap();
        assert_eq!(first.id, "tx");
        assert_eq!(first.seq, rev.as_bytes());
        if !coding {
            assert_eq!(reader.next_record().unwrap().unwrap().id, "fallback");
        }
        assert!(reader.next_record().unwrap().is_none());
    }
}

#[test]
fn mapped_ties_compare_oriented_coding_bases_before_identifiers() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let early = format!("ATG{}TAA", "GCT".repeat(99));
    let late = format!("ATG{}TAA", "GGT".repeat(99));
    let rc = reverse(&early);
    fs::write(
        dir.join("input.fa"),
        format!(">z1\n{rc}\n>a1\n{late}\n>a2\n{late}\n>z2\n{rc}\n>z3\nCCC\n>a3\nAAA\n"),
    )
    .unwrap();
    fs::write(
        dir.join("genes.tsv"),
        "z1\tg1\t-\na1\tg1\t+\na2\tg2\t+\nz2\tg2\t-\nz3\tg3\na3\tg3\n",
    )
    .unwrap();
    let output = mapped(dir, &[]);
    assert!(output.status.success(), "{output:?}");
    let mut reader = Reader::from_path(&dir.join("rep.fa")).unwrap();
    for (id, sequence) in [("z1", rc.as_str()), ("z2", rc.as_str()), ("a3", "AAA")] {
        let record = reader.next_record().unwrap().unwrap();
        assert_eq!(record.id, id);
        assert_eq!(record.seq, sequence.as_bytes());
    }
    assert!(reader.next_record().unwrap().is_none());
}

#[test]
fn malformed_gene_assignments_leave_existing_results_intact() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("rep.fa"), "old").unwrap();
    fs::write(dir.join("input.fa"), ">a\nACGT\n").unwrap();
    for bad in [
        "",
        "a",
        "b\tg",
        "a\t",
        "a\tg\t?",
        "a\tg\na\tg2",
        "a\tg\t+\tx",
    ] {
        fs::write(dir.join("genes.tsv"), bad).unwrap();
        assert!(!mapped(dir, &[]).status.success());
    }
    fs::write(dir.join("genes.tsv"), "a\tg").unwrap();
    for bad in [">a\nA\n>a\nC\n", "@a\nA\n+\nI\n", ">a\n"] {
        fs::write(dir.join("input.fa"), bad).unwrap();
        assert!(!mapped(dir, &[]).status.success());
    }
    assert_eq!(fs::read(dir.join("rep.fa")).unwrap(), b"old");
}

#[test]
fn paired_variant_audit_and_all_catalogs_follow_the_retained_walks() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mut state = 123_u64;
    let major = (0..800)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect::<String>();
    let mut minor = major.clone().into_bytes();
    for i in (400..430).step_by(6) {
        minor[i] = if minor[i] == b'A' { b'C' } else { b'A' };
    }
    let minor = String::from_utf8(minor).unwrap();
    let run = |[common, copies]: [usize; 2], threads, storage, extra: &[&str]| {
        let mut left = String::new();
        let mut right = String::new();
        for i in 0..common + copies {
            let seq = if i < common { &major } else { &minor };
            left.push_str(&format!(">r{i}/1\n{}\n", &seq[..480]));
            right.push_str(&format!(">r{i}/2\n{}\n", reverse(&seq[320..])));
        }
        fs::write(dir.join("reads.fa"), left).unwrap();
        fs::write(dir.join("mates.fa"), right).unwrap();
        let mut flags = vec![
            "-2",
            "mates.fa",
            "-k",
            "25",
            "--correction",
            "off",
            "--threads",
            threads,
            "--fragment-storage",
            storage,
            "--gfa",
            "graph",
            "--component-confidence",
            "conf",
            "--representatives",
            "rep",
            "--representative-map",
            "map",
            "--quant-out",
            "quant",
            "--representative-quant",
            "totals",
        ];
        flags.extend_from_slice(extra);
        let out = assemble(dir, &flags);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        ["out.fa", "graph", "conf", "rep", "map", "quant", "totals"]
            .map(|name| fs::read_to_string(dir.join(name)).unwrap())
    };
    let read = |name| fs::read_to_string(dir.join(name)).unwrap();
    let filtered = ["--filtered", "removed.fa"];
    let primary = run([7, 2], "1", "memory", &filtered);
    let audit = read("removed.fa");
    assert_eq!(primary, run([7, 2], "4", "disk", &filtered));
    assert_eq!(audit, read("removed.fa"));
    assert_eq!(primary, run([7, 2], "2", "auto", &[]));
    let [full, graph, confidence, rep, map, quant, totals] = primary;
    let sequence = |s: &str| s.lines().skip(1).collect::<String>();
    assert_eq!(full, rep);
    assert!([major.clone(), reverse(&major)].contains(&sequence(&full)));
    assert!([minor.clone(), reverse(&minor)].contains(&sequence(&audit)));
    assert!(audit.starts_with(">filtered_weak_variant_1 reason=weak_variant len=800\n"));
    let report = read("report.tsv");
    for field in [
        "filtered_weak_variant_records\t1",
        "filtered_weak_variant_bases\t800",
        "output_records\t1",
        "output_bases\t800",
        "representative_records\t1",
    ] {
        assert!(report.lines().any(|line| line == field), "{field}");
    }
    assert_eq!(graph.matches("\nP\t").count(), 1);
    assert!(graph.contains("\nP\ttx1\t"));
    for table in [&confidence, &map, &quant, &totals] {
        assert_eq!(table.lines().count(), 2);
        assert!(table.contains("\ntx1\t"));
    }
    assert!(map.contains("tx1\ttx1\t800\t"));
    assert!(quant.contains("\t9.000000\t9\t0\n"));
    assert!(totals.contains("\t1\t9.000000\t"));
    // A third independent fragment protects the alternative at this depth.
    assert_eq!(
        run([7, 3], "2", "memory", &filtered)[0]
            .matches('>')
            .count(),
        2
    );
    assert!(read("removed.fa").is_empty());
    assert_eq!(
        run([7, 2], "1", "disk", &["--keep-short-fragments"])[0]
            .matches('>')
            .count(),
        2
    );
    // With abundant support, keep both eukaryotic arms. The prokaryotic
    // check must use the depth in the differing region, not shared flanks.
    for (common, model, count) in [
        (319, "prokaryote", 2),
        (320, "prokaryote", 1),
        (320, "eukaryote", 2),
    ] {
        let result = run([common, 16], "2", "memory", &["--organism", model]);
        assert_eq!(result[0].matches('>').count(), count);
    }
}

#[test]
fn filtered_fasta_is_optional_and_does_not_change_primary_output() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let reads = format!(">a\n{FRAGMENT}\n>b\n{FRAGMENT}\n");
    fs::write(dir.join("reads.fa"), &reads).unwrap();
    let flags = ["--min-len", "500"];
    let first = assemble(dir, &flags);
    assert!(first.status.success(), "{:?}", first.stderr);
    let before = fs::read(dir.join("out.fa")).unwrap();
    let second = assemble(dir, &["--min-len", "500", "--filtered", "removed.fa"]);
    assert!(second.status.success(), "{:?}", second.stderr);
    assert_eq!(before, fs::read(dir.join("out.fa")).unwrap());
    let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
    let removed = fs::read_to_string(dir.join("removed.fa")).unwrap();
    assert!(report.contains("filtered_length_records\t1\n"));
    assert!(report.contains(&format!("filtered_length_bases\t{}\n", FRAGMENT.len())));
    assert!(removed.starts_with(">filtered_length_1 reason=length len="));
    let seq: String = removed.lines().skip(1).collect();
    assert!(seq == FRAGMENT || seq == reverse(FRAGMENT));
    for target in ["out.fa", "reads.fa", "report.tsv"] {
        assert!(!assemble(dir, &["--filtered", target]).status.success());
    }
    assert_eq!(fs::read_to_string(dir.join("reads.fa")).unwrap(), reads);
    fs::write(dir.join("reads.fa"), "@bad\nAC\n+\n!\n").unwrap();
    assert!(!assemble(dir, &["--filtered", "removed.fa"])
        .status
        .success());
    assert_eq!(fs::read_to_string(dir.join("removed.fa")).unwrap(), removed);
}

#[test]
fn v3_models_are_explicit_and_deep_votes_are_reported() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let reads: String = (0..300).map(|i| format!(">r{i}\n{FRAGMENT}\n")).collect();
    fs::write(dir.join("reads.fa"), reads).unwrap();
    assert!(assemble(dir, &[]).status.success());
    let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
    assert!(report.contains("organism\teukaryote\n"));
    assert!(report.contains("deep_support\tfalse\n"));
    assert!(report.contains("segments_ge255\t1\n"));
    assert!(
        assemble(dir, &["--organism", "prokaryote", "--high-depth", "on"])
            .status
            .success()
    );
    let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
    assert!(report.contains("organism\tprokaryote\n"));
    assert!(!report.contains("orf_branch_paths"));
    assert!(!report.contains("genetic_code"));
    assert!(report.contains("deep_support\ttrue\n"));
    assert!(report.contains("segments_saturated\t0\n"));
    assert!(!assemble(dir, &["--organism", "bogus"]).status.success());
}

#[test]
fn coding_options_are_independent_and_share_translation_settings() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(
        dir.join("reads.fa"),
        format!(">a\n{FRAGMENT}\n>b\n{FRAGMENT}\n"),
    )
    .unwrap();
    assert!(assemble(dir, &[]).status.success());
    let baseline = fs::read(dir.join("out.fa")).unwrap();
    let report = || fs::read_to_string(dir.join("report.tsv")).unwrap();
    assert!(!report().contains("orf_extensions"));
    for field in ["orf_branch_paths\t0", "genetic_code\t1", "orf_starts\tatg"] {
        assert!(report().lines().any(|line| line == field));
    }
    for flags in [
        &["--no-orf-branches"][..],
        &["--organism", "prokaryote", "--no-orf-branches"],
    ] {
        assert!(assemble(dir, flags).status.success());
        assert_eq!(fs::read(dir.join("out.fa")).unwrap(), baseline);
        let rows = report();
        assert!(!rows.contains("orf_") && !rows.contains("genetic_code"));
    }
    for flags in [
        &[][..],
        &["--extend-orfs"],
        &["--extend-orfs", "--no-orf-branches"],
        &["--no-orf-branches", "--representatives", "reps.fa"],
        &["--orf-branches"],
        &["--extend-orfs", "--orf-branches"],
        &["--extend-orfs", "--representatives", "reps.fa"],
        &[
            "--extend-orfs",
            "--orf-branches",
            "--representatives",
            "reps.fa",
        ],
    ] {
        let mut args = vec!["--genetic-code", "6", "--orf-starts", "atg"];
        args.extend_from_slice(flags);
        let out = assemble(dir, &args);
        assert!(out.status.success(), "{out:?}");
        assert_eq!(fs::read(dir.join("out.fa")).unwrap(), baseline);
        let rows = report();
        for (field, expected) in [
            ("orf_extensions\t0", flags.contains(&"--extend-orfs")),
            ("orf_branch_paths\t0", !flags.contains(&"--no-orf-branches")),
            ("genetic_code\t6", true),
            ("orf_starts\tatg", true),
        ] {
            assert_eq!(
                rows.lines().filter(|&line| line == field).count(),
                usize::from(expected)
            );
        }
    }
    for flags in [
        ["--orf-branches", "--no-orf-branches"],
        ["--no-orf-branches", "--orf-branches"],
    ] {
        let out = assemble(dir, &flags);
        assert_eq!(out.status.code(), Some(2));
        assert_eq!(fs::read(dir.join("out.fa")).unwrap(), baseline);
    }
    for flag in ["--extend-orfs", "--orf-branches"] {
        let out = assemble(dir, &[flag, "--organism", "prokaryote"]);
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr)
            .contains(&format!("{flag} requires --organism eukaryote")));
    }
}

#[test]
fn genetic_code_is_shared_by_mapped_and_graph_representatives() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let orf = format!("ATGTAATAG{}TGA", "GCT".repeat(97));
    fs::write(dir.join("mapped.fa"), format!(">tx\n{orf}\n")).unwrap();
    fs::write(dir.join("map.tsv"), "tx\tg\t+\n").unwrap();
    fs::write(
        dir.join("reads.fa"),
        format!(">r1\n{FRAGMENT}\n>r2\n{FRAGMENT}\n"),
    )
    .unwrap();
    let mut first = None;
    for id in (1..=6).chain(9..=16).chain(21..=33) {
        let code = id.to_string();
        let output = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .args([
                "representatives",
                "-i",
                "mapped.fa",
                "--gene-map",
                "map.tsv",
                "--coding-only",
                "--genetic-code",
                &code,
                "-o",
                "mapped-rep.fa",
            ])
            .output()
            .unwrap();
        assert!(output.status.success(), "{id}: {output:?}");
        // Internal TAA and TAG must be readable and TGA a possible stop.
        assert_eq!(
            fs::read_to_string(dir.join("mapped-rep.fa"))
                .unwrap()
                .starts_with(">tx "),
            matches!(id, 6 | 27..=30),
            "code {id}"
        );
        assert!(assemble(
            dir,
            &["--representatives", "reps.fa", "--genetic-code", &code]
        )
        .status
        .success());
        let output = fs::read(dir.join("out.fa")).unwrap();
        assert_eq!(first.get_or_insert_with(|| output.clone()), &output);
        assert!(fs::read_to_string(dir.join("report.tsv"))
            .unwrap()
            .contains(&format!("genetic_code\t{code}\n")));
    }
    assert!(assemble(dir, &["--genetic-code", "6"]).status.success());
    assert!(
        !assemble(dir, &["--no-orf-branches", "--genetic-code", "6"])
            .status
            .success()
    );
    assert!(
        !assemble(dir, &["--organism", "prokaryote", "--genetic-code", "1"])
            .status
            .success()
    );
    assert!(!assemble(
        dir,
        &["--representatives", "reps.fa", "--genetic-code", "99"]
    )
    .status
    .success());
}

#[test]
fn representative_starts_follow_the_selected_policy_on_both_strands() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let orf = format!("CTG{}TAA", "GCT".repeat(99));
    fs::write(
        dir.join("input.fa"),
        format!(">f\n{orf}\n>r\n{}\n", reverse(&orf)),
    )
    .unwrap();
    fs::write(dir.join("genes.tsv"), "f\tg1\t+\nr\tg2\t-\n").unwrap();
    for (flags, count) in [
        (vec![], 0),
        (vec!["--genetic-code", "1"], 0),
        (vec!["--orf-starts", "table"], 2),
        (vec!["--genetic-code", "11"], 2),
        (vec!["--genetic-code", "11", "--orf-starts", "atg"], 0),
        (vec!["--genetic-code", "2"], 0),
    ] {
        let mut args = vec!["--coding-only"];
        args.extend(flags);
        let out = mapped(dir, &args);
        assert!(out.status.success(), "{args:?} {out:?}");
        let reps = fs::read_to_string(dir.join("rep.fa")).unwrap();
        assert_eq!(reps.matches('>').count(), count, "{args:?}");
    }
    assert!(!mapped(dir, &["--orf-starts", "invalid"]).status.success());
    assert!(!mapped(dir, &["--genetic-code", "8"]).status.success());
    fs::write(
        dir.join("reads.fa"),
        format!(">r1\n{FRAGMENT}\n>r2\n{FRAGMENT}\n"),
    )
    .unwrap();
    assert!(assemble(dir, &["--orf-starts", "table"]).status.success());
    assert!(
        !assemble(dir, &["--no-orf-branches", "--orf-starts", "table"])
            .status
            .success()
    );
    assert!(assemble(
        dir,
        &["--representatives", "reps.fa", "--orf-starts", "table"]
    )
    .status
    .success());
    assert!(fs::read_to_string(dir.join("report.tsv"))
        .unwrap()
        .contains("orf_starts\ttable\n"));
}

#[test]
fn scratch_mode_checks_directory_and_leaves_no_files() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let scratch = dir.join("scratch");
    fs::create_dir(&scratch).unwrap();
    let mut reads = String::new();
    for i in 0..100 {
        reads.push_str(&format!(">r{i}\n{FRAGMENT}\n"));
    }
    fs::write(dir.join("reads.fa"), reads).unwrap();
    assert!(!assemble(dir, &["--scratch-dir", "missing"])
        .status
        .success());
    for mode in [false, true] {
        let mut flags = vec!["--threads", "4", "--correction", "off"];
        if mode {
            flags.extend(["--fragment-storage", "disk", "--scratch-dir", "scratch"]);
        }
        let result = assemble(dir, &flags);
        assert!(result.status.success(), "{:?}", result.stderr);
        let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
        let bytes = report
            .lines()
            .find_map(|line| line.strip_prefix("fragment_scratch_bytes\t"))
            .unwrap()
            .parse::<usize>()
            .unwrap();
        assert_eq!(bytes, 0); // no full block for this input
        if mode {
            assert_eq!(
                fs::read(dir.join("out.fa")).unwrap(),
                fs::read(dir.join("control.fa")).unwrap()
            );
        } else {
            fs::rename(dir.join("out.fa"), dir.join("control.fa")).unwrap();
        }
    }
    assert_eq!(scratch.read_dir().unwrap().count(), 0);
}

#[test]
fn adaptive_modes_default_to_auto_with_or_without_a_directory() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(
        dir.join("reads.fa"),
        format!(">r1\n{FRAGMENT}\n>r2\n{FRAGMENT}\n"),
    )
    .unwrap();
    // A path named "auto" must still denote the user's directory.
    fs::create_dir(dir.join("auto")).unwrap();
    for (flags, storage, depth) in [
        (vec![], "auto", "auto"),
        (
            vec!["--fragment-storage", "memory", "--high-depth", "off"],
            "memory",
            "off",
        ),
        (
            vec!["--fragment-storage", "disk", "--high-depth", "on"],
            "disk",
            "on",
        ),
        (vec!["--scratch-dir", "auto"], "auto", "auto"),
        (
            vec![
                "--scratch-dir",
                "auto",
                "--fragment-storage",
                "disk",
                "--high-depth",
                "on",
            ],
            "disk",
            "on",
        ),
        (
            vec![
                "--fragment-storage",
                "auto",
                "--scratch-dir",
                "auto",
                "--high-depth",
                "auto",
            ],
            "auto",
            "auto",
        ),
    ] {
        let output = assemble(dir, &flags);
        assert!(output.status.success(), "{flags:?}: {output:?}");
        let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
        assert!(report.contains(&format!("high_depth_mode\t{depth}\n")));
        assert!(report.contains(&format!("fragment_storage_mode\t{storage}\n")));
        assert!(report.contains("fragment_storage\tmemory\n"));
        assert!(report.contains("high_depth_incomplete_records\t0\n"));
        assert!(report.contains(&format!("deep_support\t{}\n", depth == "on")));
    }
    for flags in [
        vec!["--high-depth", "bad"],
        vec!["--high-depth"],
        vec!["--fragment-storage", "bad"],
        vec!["--fragment-storage", "memory", "--scratch-dir", "auto"],
        vec!["--fragment-storage", "auto", "--scratch-dir", "missing"],
        vec!["--scratch-dir", "missing"],
    ] {
        assert!(!assemble(dir, &flags).status.success(), "{flags:?}");
    }
}

#[test]
fn assembly_defaults_and_retired_flags() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(
        dir.join("reads.fa"),
        format!(">r1\n{FRAGMENT}\n>r2\n{FRAGMENT}\n"),
    )
    .unwrap();
    assert!(assemble(dir, &["-t", "1"]).status.success());
    let transcripts = fs::read(dir.join("out.fa")).unwrap();
    assert!(transcripts.starts_with(b">"));
    let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
    assert!(report.contains("engine\tv3\n") && report.contains("threads\t1\n"));
    assert!(report.contains("min_len\t150\n"));
    assert!(assemble(dir, &["--threads", "1", "--correction", "auto"])
        .status
        .success());
    assert_eq!(fs::read(dir.join("out.fa")).unwrap(), transcripts);
    for flag in [
        "--engine",
        "--check-pair-ids",
        "--work-dir",
        "--counter",
        "--v2-threads",
        "--component-paths",
        "--swissprot-guide",
        "--v3-threads",
        "--v3-correction",
        "--v3-keep-short-fragments",
        "--v3-filtered",
        "--v3-scratch",
        "--v3-deep-support",
        "--representative-set",
    ] {
        let result = assemble(dir, &[flag]);
        let message = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success()
                && message.contains("unexpected argument")
                && message.contains(flag),
            "{message}"
        );
    }
}

#[test]
fn only_current_assembly_options_are_registered() {
    let bin = env!("CARGO_BIN_EXE_mintx");
    let help = Command::new(bin)
        .args(["assemble", "--help"])
        .output()
        .unwrap();
    assert!(help.status.success());
    let text = String::from_utf8(help.stdout).unwrap();
    assert!(text.contains("-t, --threads") && text.contains("--high-depth"));
    assert!(text.contains("--orf-branches") && text.contains("--no-orf-branches"));
    assert!(text.contains("default for eukaryotic short reads without --long"));
    for retired in [
        "--engine",
        "--v3-",
        "--v2-",
        "--counter",
        "--check-pair-ids",
    ] {
        assert!(!text.contains(retired), "{text}");
    }
    for engine in ["legacy", "v2", "v3"] {
        let output = Command::new(bin)
            .args(["assemble", "--engine", engine, "--help"])
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(2));
        assert!(String::from_utf8_lossy(&output.stderr).contains("unexpected argument '--engine'"));
    }
    for subcommand in ["stitch", "high-k-unitigs"] {
        let output = Command::new(bin)
            .args([subcommand, "--help"])
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(2));
        assert!(String::from_utf8_lossy(&output.stderr).contains("unrecognized subcommand"));
    }
}

#[test]
fn rust_defaults_match_trim_off_and_auto_reports_preprocessing() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(
        dir.join("reads.fa"),
        format!(">r1\n{FRAGMENT}\n>r2\n{FRAGMENT}\n"),
    )
    .unwrap();

    let mut config = mintx_v3::Config::new(dir.join("reads.fa"), dir.join("library.fa"));
    config.report = Some(dir.join("library.tsv"));
    config.gfa = Some(dir.join("library.gfa"));
    config.confidence = Some(dir.join("library-confidence.tsv"));
    mintx_v3::assemble(&config).unwrap();

    let output = assemble(
        dir,
        &[
            "--gfa",
            "cli.gfa",
            "--component-confidence",
            "cli-confidence.tsv",
        ],
    );
    assert!(output.status.success(), "{output:?}");
    for (lib, cli) in [
        ("library.fa", "out.fa"),
        ("library.gfa", "cli.gfa"),
        ("library-confidence.tsv", "cli-confidence.tsv"),
    ] {
        assert_eq!(
            fs::read(dir.join(lib)).unwrap(),
            fs::read(dir.join(cli)).unwrap()
        );
    }
    let counts = |name: &str| {
        fs::read_to_string(dir.join(name))
            .unwrap()
            .lines()
            .filter(|line| !line.contains("_ms\t"))
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    let mut expected = counts("library.tsv");
    let after_input = expected
        .iter()
        .position(|s| s.starts_with("input_bases\t"))
        .unwrap()
        + 1;
    expected.splice(
        after_input..after_input,
        [
            "trim\tauto",
            "trim_quality_mode\tmissing_or_partial",
            "trim_unscored_reads\t2",
            "trim_adapter_bases\t0",
            "trim_poly_g_bases\t0",
            "quality_clipped_reads\t0",
            "quality_clipped_bases\t0",
            "trim_dropped_fragments\t0",
            "trim_retained_reads\t2",
            "trim_retained_bases\t380",
        ]
        .map(str::to_owned),
    );
    assert_eq!(expected, counts("report.tsv"));
    let output = assemble(
        dir,
        &[
            "--trim",
            "off",
            "--gfa",
            "cli.gfa",
            "--component-confidence",
            "cli-confidence.tsv",
        ],
    );
    assert!(output.status.success(), "{output:?}");
    assert_eq!(counts("library.tsv"), counts("report.tsv"));

    config.threads = 0;
    config.filtered = Some(dir.join("rejected.fa"));
    assert!(mintx_v3::assemble(&config).is_err());
    assert!(!dir.join("rejected.fa").exists());
}

#[test]
fn quant_pairs_once_across_strands_and_rejects_bad_catalogs_and_mates() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let run = |threads| {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .args([
                "quant",
                "--transcripts",
                "catalog.fa",
                "-1",
                "l.fa",
                "-2",
                "r.fa",
                "-o",
                "q.tsv",
                "-t",
                threads,
            ])
            .output()
            .unwrap()
    };
    let catalog = format!(
        ">a\n{FRAGMENT}\n>b\n{}\n>c\n{}\n",
        reverse(FRAGMENT),
        "A".repeat(100)
    );
    fs::write(dir.join("catalog.fa"), &catalog).unwrap();
    fs::write(
        dir.join("l.fa"),
        format!(
            ">read/1\n{}\n>noise/1\n{}\n",
            &FRAGMENT[..80],
            "N".repeat(80)
        ),
    )
    .unwrap();
    fs::write(
        dir.join("r.fa"),
        format!(
            ">read/2\n{}\n>noise/2\n{}\n",
            reverse(&FRAGMENT[110..]),
            "G".repeat(80)
        ),
    )
    .unwrap();
    let out = run("1");
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(String::from_utf8_lossy(&out.stderr).contains("1 of 2 fragments"));
    let table = fs::read_to_string(dir.join("q.tsv")).unwrap();
    let lines = table.lines().collect::<Vec<_>>();
    assert_eq!(lines.len(), 4);
    for line in &lines[1..3] {
        assert!(
            line.ends_with("\t1.000000\t500000.000000\t0.500000\t0\t1"),
            "{line}"
        );
    }
    assert!(lines[3].ends_with("\t0.000000\t0.000000\t0\t0"));
    assert!(run("4").status.success());
    assert_eq!(fs::read_to_string(dir.join("q.tsv")).unwrap(), table);
    fs::write(dir.join("catalog.fa"), catalog.replace(">b", ">a")).unwrap();
    assert!(!run("1").status.success());
    fs::write(dir.join("catalog.fa"), catalog).unwrap();
    fs::write(dir.join("r.fa"), ">wrong\nAAAA\n").unwrap();
    assert!(!run("4").status.success());
    assert_eq!(fs::read_to_string(dir.join("q.tsv")).unwrap(), table);
}

#[test]
fn single_end_barcode_matches_manual_clipping_in_assembly_and_quant() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    // Continue past the detection sample to test trimming on streamed reads too.
    const READS: usize = 8200;
    const INSERT: usize = 54; // Automatic k changes from 21 to 19 after clipping.
    let mut state = 71u64;
    let transcript: String = (0..READS + INSERT - 1)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect();
    let run = |tag: &str, tail: &str| {
        let mut reads = String::new();
        let quality = "5".repeat(tag.len() + INSERT) + &"!".repeat(tail.len());
        for start in 0..READS {
            let seq = &transcript[start..start + INSERT];
            reads.push_str(&format!("@r{start}\n{tag}{seq}{tail}\n+\n{quality}\n"));
        }
        fs::write(dir.join("reads.fa"), reads).unwrap();
        let mut flags = vec!["--correction", "off", "--quant-out", "quant.tsv"];
        if !tail.is_empty() {
            flags.push("--trim-quality");
        }
        let out = assemble(dir, &flags);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        let report = fs::read_to_string(dir.join("report.tsv")).unwrap();
        assert!(report.lines().any(|line| line == "k\t19"));
        assert!(report.contains(&format!("input_bases\t{}\n", READS * quality.len())));
        if !tail.is_empty() {
            assert!(report.contains(&format!("quality_clipped_reads\t{READS}\n")));
            assert!(report.contains(&format!("quality_clipped_bases\t{}\n", READS * tail.len())));
        }
        if tag.is_empty() {
            assert!(!report.contains("inline_clipped_bases"));
        } else {
            assert!(report.contains(&format!("inline_clipped_bases\t{}\n", READS * tag.len())));
        }
        let fasta = fs::read(dir.join("out.fa")).unwrap();
        let quant = fs::read_to_string(dir.join("quant.tsv")).unwrap();
        assert!(!fasta.is_empty() && quant.lines().count() > 1);
        (fasta, quant)
    };
    let plain = run("", "");
    assert_eq!(plain, run("GTAT", ""));
    assert_eq!(plain, run("GTAT", "GGGGGG"));
}

#[test]
fn quant_out_is_opt_in_and_replays_the_published_fasta() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(
        dir.join("reads.fa"),
        format!(">a\n{FRAGMENT}\n>b\n{}\n", reverse(FRAGMENT)),
    )
    .unwrap();
    assert!(assemble(dir, &[]).status.success());
    let raw = fs::read(dir.join("out.fa")).unwrap();
    assert!(!raw.is_empty());
    assert!(!assemble(dir, &["--quant-out", "out.fa"]).status.success());
    assert!(!assemble(dir, &["--quant-out", "reads.fa"]).status.success());
    assert!(assemble(dir, &["--quant-out", "integrated.tsv"])
        .status
        .success());
    assert_eq!(raw, fs::read(dir.join("out.fa")).unwrap());
    let run = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "quant",
            "--transcripts",
            "out.fa",
            "-1",
            "reads.fa",
            "-o",
            "standalone.tsv",
        ])
        .output()
        .unwrap();
    assert!(run.status.success());
    assert_eq!(
        fs::read(dir.join("integrated.tsv")).unwrap(),
        fs::read(dir.join("standalone.tsv")).unwrap()
    );
}

#[test]
fn representative_quant_is_optional_and_replays_the_same_fit() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let mintx = || {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_mintx"));
        cmd.current_dir(dir);
        cmd
    };
    let result = mintx()
        .args([
            "simulate",
            "-o",
            "sim",
            "--model",
            "isoform",
            "--genes",
            "8",
            "--fragments",
            "10000",
            "--seed",
            "321703",
        ])
        .output()
        .unwrap();
    assert!(result.status.success());
    let reads = ["-1", "sim_1.fq", "-2", "sim_2.fq"];
    let build = |flags: &[&str]| {
        mintx()
            .args(["assemble", "--no-default-outputs"])
            .args(reads)
            .args(["-o", "full.fa", "--representatives", "rep.fa"])
            .args(flags)
            .output()
            .unwrap()
    };
    let read = |file| fs::read_to_string(dir.join(file)).unwrap();
    assert!(build(&[]).status.success());
    let full = read("full.fa");
    let reps = read("rep.fa");
    assert!(build(&["--representative-quant", "alone.tsv", "-t", "1"])
        .status
        .success());
    assert_eq!(read("full.fa"), full);
    assert_eq!(read("rep.fa"), reps);
    assert!(build(&[
        "--representative-map",
        "map.tsv",
        "--quant-out",
        "tx.tsv",
        "--representative-quant",
        "both.tsv",
        "-t",
        "4"
    ])
    .status
    .success());
    assert_eq!(read("full.fa"), full);
    assert_eq!(read("rep.fa"), reps);
    let out = mintx()
        .arg("quant")
        .args(reads)
        .args([
            "--transcripts",
            "full.fa",
            "--representative-map",
            "map.tsv",
            "--representative-quant",
            "groups.tsv",
            "-o",
            "replay.tsv",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(read("tx.tsv"), read("replay.tsv"));
    let groups = read("groups.tsv");
    assert_eq!(groups, read("alone.tsv"));
    assert_eq!(groups, read("both.tsv"));
    let ids: Vec<_> = reps
        .lines()
        .filter_map(|l| l.strip_prefix('>'))
        .map(|s| s.split_whitespace().next().unwrap())
        .collect();
    let rows: Vec<_> = groups
        .lines()
        .skip(1)
        .map(|row| row.split('\t').collect::<Vec<_>>())
        .collect();
    assert_eq!(rows.iter().map(|r| r[0]).collect::<Vec<_>>(), ids);
    assert!(rows.iter().any(|r| r[2] != "1"));
    let n = rows
        .iter()
        .map(|r| r[2].parse::<usize>().unwrap())
        .sum::<usize>();
    assert_eq!(n, full.matches('>').count());
    let tx = read("tx.tsv");
    for (group_col, tx_col) in [(3, 4), (4, 3)] {
        let total: f64 = rows
            .iter()
            .map(|r| r[group_col].parse::<f64>().unwrap())
            .sum();
        let expected: f64 = tx
            .lines()
            .skip(1)
            .map(|r| r.split('\t').nth(tx_col).unwrap().parse::<f64>().unwrap())
            .sum();
        assert!((total - expected).abs() < 0.00002);
    }
}

#[test]
fn saved_map_groups_fractional_counts_once_and_includes_empty_groups() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let n = FRAGMENT.len();
    fs::write(
        dir.join("catalog.fa"),
        format!(
            ">a\n{FRAGMENT}\n>b\n{FRAGMENT}\n>c\n{FRAGMENT}\n>d\n{}\n",
            "A".repeat(n)
        ),
    )
    .unwrap();
    fs::write(dir.join("reads.fa"), format!(">read\n{FRAGMENT}\n")).unwrap();
    let header = "transcript\trepresentative\tlength\torf_aa\n";
    let map = format!("{header}d\td\t{n}\t0\nc\tb\t{n}\t0\na\ta\t{n}\t0\nb\tb\t{n}\t0\n");
    let run = |m: &str, flags: &[&str]| {
        fs::write(dir.join("map.tsv"), m).unwrap();
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .args([
                "quant",
                "--transcripts",
                "catalog.fa",
                "-1",
                "reads.fa",
                "-o",
                "tx.tsv",
            ])
            .args(flags)
            .output()
            .unwrap()
    };
    let flags = [
        "--representative-map",
        "map.tsv",
        "--representative-quant",
        "groups.tsv",
    ];
    let out = run(&map, &flags);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let expected = format!(
        "Name\tLength\tIsoforms\tNumReads\tTPM\tRepresentativeTPM\tRepresentativeFraction\n\
        a\t{n}\t1\t0.333333\t333333.333333\t333333.333333\t1.000000\n\
        b\t{n}\t2\t0.666667\t666666.666667\t333333.333333\t0.500000\n\
        d\t{n}\t1\t0.000000\t0.000000\t0.000000\t0.000000\n"
    );
    assert_eq!(
        fs::read_to_string(dir.join("groups.tsv")).unwrap(),
        expected
    );
    fs::write(dir.join("tx.tsv"), "keep").unwrap();
    for bad in [
        map.replace("c\tb", "c\tx"),
        map.replace("c\tb", "c\tc\tb"),
        map.replace("b\tb", "b\ta"),
        map.replace("b\tb", "b\tc"),
        map.replace(&format!("d\td\t{n}\t0\n"), ""),
        map.replace("d\td", "a\ta"),
        map.replace("orf_aa", "orf"),
        map.replace(&format!("a\ta\t{n}"), "a\ta\t1"),
    ] {
        assert!(!run(&bad, &flags).status.success(), "{bad}");
    }
    for bad in [
        &flags[..2],
        &flags[2..],
        &[
            "--representative-map",
            "map.tsv",
            "--representative-quant",
            "tx.tsv",
        ],
        &[
            "--representative-map",
            "map.tsv",
            "--representative-quant",
            "map.tsv",
        ],
    ] {
        assert!(!run(&map, bad).status.success());
    }
    assert_eq!(fs::read_to_string(dir.join("tx.tsv")).unwrap(), "keep");
    assert_eq!(
        fs::read_to_string(dir.join("groups.tsv")).unwrap(),
        expected
    );
}

#[test]
fn reject_invalid_group_outputs_and_retired_flags_before_writing() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let reads = format!(">one\n{FRAGMENT}\n>two\n{FRAGMENT}\n");
    fs::write(dir.join("reads.fa"), &reads).unwrap();
    for bad in [
        &["--representative-quant", "counts.tsv"][..],
        &[
            "--representatives",
            "rep.fa",
            "--representative-quant",
            "rep.fa",
        ],
        &[
            "--representatives",
            "rep.fa",
            "--representative-quant",
            "reads.fa",
        ],
        &[
            "--representatives",
            "rep.fa",
            "--quant-out",
            "q.tsv",
            "--representative-quant",
            "q.tsv",
        ],
        &[
            "--representatives",
            "rep.fa",
            "--representative-map",
            "m.tsv",
            "--representative-quant",
            "m.tsv",
        ],
        &["--refine"],
        &["--refine-report", "obsolete.tsv"],
    ] {
        assert!(!assemble(dir, bad).status.success(), "{bad:?}");
    }
    assert!(!dir.join("out.fa").exists());
    assert!(!dir.join("rep.fa").exists());
    assert_eq!(fs::read_to_string(dir.join("reads.fa")).unwrap(), reads);
}

#[test]
fn quality_trimming_matches_manual_pe_clipping_and_standalone_quant() {
    use flate2::{write::GzEncoder, Compression};
    use std::io::Write;
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mate = reverse(&FRAGMENT[70..]);
    let run = |threads: &str, tail: &str| {
        let mut left = String::new();
        let mut right = GzEncoder::new(Vec::new(), Compression::fast());
        for i in 0..8200 {
            left.push_str(&format!(
                "@r{i}/1\n{}\n+\n{}\n",
                &FRAGMENT[..110],
                "I".repeat(110)
            ));
            writeln!(
                right,
                "@r{i}/2\n{mate}{tail}\n+\n{}{}",
                "5".repeat(mate.len()),
                "!".repeat(tail.len())
            )
            .unwrap();
        }
        fs::write(d.join("reads.fa"), left).unwrap();
        fs::write(d.join("right.fq.gz"), right.finish().unwrap()).unwrap();
        let mut flags = vec![
            "-2",
            "right.fq.gz",
            "-t",
            threads,
            "--quant-out",
            "full.tsv",
        ];
        if !tail.is_empty() {
            flags.push("--trim-quality");
        }
        let output = assemble(d, &flags);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let report = fs::read_to_string(d.join("report.tsv")).unwrap();
        assert!(report.contains("input_records\t16400\n"));
        let quant = fs::read(d.join("full.tsv")).unwrap();
        let fasta = fs::read(d.join("out.fa")).unwrap();
        assert!(!fasta.is_empty());
        if !tail.is_empty() {
            assert!(report.contains("quality_clipped_reads\t8200\n"));
            assert!(report.contains(&format!("quality_clipped_bases\t{}\n", tail.len() * 8200)));
            let check = Command::new(env!("CARGO_BIN_EXE_mintx"))
                .current_dir(d)
                .args([
                    "quant",
                    "--transcripts",
                    "out.fa",
                    "-1",
                    "reads.fa",
                    "-2",
                    "right.fq.gz",
                    "--trim-quality",
                    "-o",
                    "standalone.tsv",
                    "-t",
                    threads,
                ])
                .output()
                .unwrap();
            assert!(
                check.status.success(),
                "{}",
                String::from_utf8_lossy(&check.stderr)
            );
            assert_eq!(quant, fs::read(d.join("standalone.tsv")).unwrap());
        }
        (fasta, quant)
    };
    let expected = run("1", "");
    for threads in ["1", "4"] {
        assert_eq!(run(threads, "TTTTTTTTTT"), expected);
    }
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
#[test]
fn rss_budget_uses_scratch_and_keeps_outputs_intact_on_failure() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let scratch = dir.join("scratch");
    fs::create_dir(&scratch).unwrap();
    fs::write(
        dir.join("reads.fa"),
        format!(">r\n{FRAGMENT}\n").repeat(2400),
    )
    .unwrap();
    let run = |opts: &[&str]| {
        let mut flags = vec!["--correction", "on", "--quant-out", "quant.tsv"];
        flags.extend_from_slice(opts);
        assemble(dir, &flags)
    };
    let plain = run(&["-t", "1"]);
    assert!(plain.status.success(), "{plain:?}");
    let previous = |name: &str| fs::read(dir.join(name)).unwrap();
    let fasta = previous("out.fa");
    let quant = previous("quant.tsv");
    assert!(!fasta.is_empty());
    let capped = run(&[
        "-t",
        "6",
        "--max-memory",
        "1GiB",
        "--scratch-dir",
        "scratch",
    ]);
    assert!(capped.status.success(), "{capped:?}");
    assert_eq!(previous("out.fa"), fasta);
    assert_eq!(previous("quant.tsv"), quant);
    let report = previous("report.tsv");
    let text = std::str::from_utf8(&report).unwrap();
    assert!(text.contains("max_memory_bytes\t1073741824\n"));
    for key in ["assembly_peak_rss_bytes", "correction_scratch_bytes"] {
        assert!(text
            .lines()
            .filter_map(|l| l.split_once('\t'))
            .any(|(k, v)| k == key && v.parse::<u64>().unwrap() > 0));
    }
    for limit in ["1", "0", "-2G", "3apples", "18446744073709551615T"] {
        let failed = run(&["--max-memory", limit, "--scratch-dir", "scratch"]);
        assert!(!failed.status.success());
        assert_eq!(previous("out.fa"), fasta);
        assert_eq!(previous("report.tsv"), report);
        assert_eq!(previous("quant.tsv"), quant);
        assert!(scratch.read_dir().unwrap().next().is_none());
    }
    let standalone = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "quant",
            "--transcripts",
            "out.fa",
            "-1",
            "reads.fa",
            "-o",
            "quant.tsv",
            "--max-memory",
            "1",
        ])
        .output()
        .unwrap();
    assert!(!standalone.status.success());
    assert!(String::from_utf8_lossy(&standalone.stderr).contains("--max-memory"));
    assert_eq!(previous("quant.tsv"), quant);
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
#[test]
fn quant_scratch_validation_precedes_publication() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("tx.fa"), format!(">tx\n{FRAGMENT}\n")).unwrap();
    fs::write(dir.join("counts.tsv"), "previous\n").unwrap();
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .args([
                "quant",
                "--transcripts",
                "tx.fa",
                "-i",
                "tx.fa",
                "-o",
                "counts.tsv",
                "--max-memory",
                "128MiB",
                "--scratch-dir",
                "tmp",
            ])
            .output()
            .unwrap()
    };
    let failed = run();
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("scratch directory"));
    assert_eq!(fs::read(dir.join("counts.tsv")).unwrap(), b"previous\n");
    fs::create_dir(dir.join("tmp")).unwrap();
    let ok = run();
    assert!(ok.status.success(), "{ok:?}");
    assert!(dir.join("tmp").read_dir().unwrap().next().is_none());
    assert!(fs::read_to_string(dir.join("counts.tsv"))
        .unwrap()
        .contains("tx\t"));
}

fn dna(mut state: u64, n: usize) -> String {
    (0..n)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect()
}

fn paired_catalogs(dir: &Path, threads: &str, storage: &str) -> [String; 7] {
    let output = assemble(
        dir,
        &[
            "-2",
            "mates.fa",
            "-k",
            "25",
            "--threads",
            threads,
            "--fragment-storage",
            storage,
            "--gfa",
            "graph",
            "--component-confidence",
            "conf",
            "--representatives",
            "rep",
            "--representative-map",
            "map",
            "--quant-out",
            "quant",
            "--representative-quant",
            "totals",
        ],
    );
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    ["out.fa", "graph", "conf", "rep", "map", "quant", "totals"]
        .map(|name| fs::read_to_string(dir.join(name)).unwrap())
}

#[test]
fn paired_flanks_phase_ten_paths_through_a_crowded_repeat() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    // Each transcript has a distinct combination of two long arms around
    // the same 50 bases. No arm dominates by depth. Vary fragment starts.
    let repeat = &dna(21, 240)[190..];
    let mut truth = Vec::new();
    let mut left = String::new();
    let mut right = String::new();
    for i in 0..10 {
        let seq = format!("{}{}{}", dna(i + 127, 105), repeat, dna(i + 821, 130));
        let rev = reverse(&seq);
        for j in 0..6 {
            let start = j % 3;
            left.push_str(&format!(">r{i}_{j}/1\n{}\n", &seq[start..180]));
            right.push_str(&format!(">r{i}_{j}/2\n{}\n", &rev[start..180]));
        }
        truth.push(seq.min(rev));
    }
    truth.sort();
    fs::write(dir.join("reads.fa"), left).unwrap();
    fs::write(dir.join("mates.fa"), right).unwrap();
    let read = |name| fs::read_to_string(dir.join(name)).unwrap();
    let catalogs = paired_catalogs(dir, "1", "memory");
    assert_eq!(catalogs, paired_catalogs(dir, "4", "disk"));
    let [full, graph, conf, rep, map, quant, totals] = catalogs;
    let mut observed = full
        .split('>')
        .skip(1)
        .map(|record| {
            let seq = record.lines().skip(1).collect::<String>();
            reverse(&seq).min(seq)
        })
        .collect::<Vec<_>>();
    observed.sort();
    assert_eq!(observed, truth);
    assert_eq!(full, rep);
    assert_eq!(graph.matches("\nP\t").count(), 10);
    let report = read("report.tsv");
    for field in [
        "output_records\t10",
        "output_bases\t2850",
        "representative_records\t10",
    ] {
        assert!(report.lines().any(|x| x == field), "{field}");
    }
    for table in [&conf, &map, &quant, &totals] {
        assert_eq!(table.lines().count(), 11);
    }
    for i in 1..=10 {
        assert!(map.contains(&format!("\ntx{i}\ttx{i}\t285\t")));
        assert!(graph.contains(&format!("\nP\ttx{i}\t")));
    }
    assert_eq!(quant.matches("\t6.000000\t6\t0\n").count(), 10);
    assert_eq!(totals.matches("\t1\t6.000000\t").count(), 10);
}

fn terminal_shift_pairs(mut emit: impl FnMut(usize, &str, &str)) -> (String, String, String) {
    let mut cds = dna(3001, 720).into_bytes();
    for codon in cds.as_chunks_mut::<3>().0 {
        if matches!(&*codon, b"TAA" | b"TAG" | b"TGA" | b"ATG") {
            codon[0] = b'C';
        }
    }
    cds[..3].copy_from_slice(b"ATG");
    cds[717..].copy_from_slice(b"TAA");
    let body = String::from_utf8(cds).unwrap() + &dna(21, 240);
    let full = body.clone() + &dna(821, 320);
    // The last syncmer of the abundant unit merges into another transcript.
    let other = dna(822, 150) + &full[body.len() - 25..];
    let mut id = 0;
    for (sequence, step) in [(&body[..810], 4), (full.as_str(), 20), (other.as_str(), 40)] {
        let end = sequence.len() - 170;
        for start in (0..end).step_by(step).chain([end]) {
            id += 1;
            let fragment = &sequence[start..start + 170];
            emit(id, &fragment[..100], &reverse(&fragment[70..]));
        }
    }
    (body, full, other)
}

#[test]
fn a_terminal_shift_keeps_the_other_transcript_and_updates_both_quant_tables() {
    let dir = tempfile::tempdir().unwrap();
    let (mut left, mut right) = (String::new(), String::new());
    let (body, full, other) = terminal_shift_pairs(|id, a, b| {
        left.push_str(&format!(">r{id}/1\n{a}\n"));
        right.push_str(&format!(">r{id}/2\n{b}\n"));
    });
    fs::write(dir.path().join("reads.fa"), left).unwrap();
    fs::write(dir.path().join("mates.fa"), right).unwrap();
    let keep = assemble(
        dir.path(),
        &[
            "-2",
            "mates.fa",
            "-k",
            "25",
            "--threads",
            "4",
            "--keep-short-fragments",
        ],
    );
    assert!(keep.status.success(), "{keep:?}");
    let mut untrimmed = Reader::from_path(&dir.path().join("out.fa")).unwrap();
    assert_eq!(
        untrimmed.next_record().unwrap().unwrap().seq,
        full.as_bytes()
    );

    let catalogs = paired_catalogs(dir.path(), "4", "disk");
    assert_eq!(catalogs, paired_catalogs(dir.path(), "4", "memory"));
    let [fasta, graph, conf, rep, map, quant, totals] = catalogs;
    assert_eq!(fasta, rep);
    let seqs: Vec<_> = fasta
        .split('>')
        .skip(1)
        .map(|record| record.lines().skip(1).collect::<String>())
        .collect();
    assert_eq!(seqs, [body, reverse(&other)]);
    assert_eq!(graph.matches("\nP\t").count(), 2);
    assert!(conf.contains("\ntx1\t960\t1\t0\t"));
    assert!(map.contains("\ntx1\ttx1\t960\t239\n"));
    for (name, len, reads) in [("tx1", 960, 201), ("tx2", 495, 20)] {
        assert!(quant.contains(&format!("\n{name}\t{len}\t")));
        assert!(quant.contains(&format!("\t{reads}.000000\t{reads}\t0\n")));
        assert!(totals.contains(&format!("\n{name}\t{len}\t1\t{reads}.000000\t")));
    }
}

#[test]
fn automatic_representatives_preserve_terminal_trimming_for_a_public_run() {
    use flate2::{write::GzEncoder, Compression};
    use std::io::Write;

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let cache = dir.join("cache/ena/SRR123456");
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(0o700);
    }
    builder.recursive(true).create(&cache).unwrap();
    let mut mates = [1, 2].map(|_| GzEncoder::new(Vec::new(), Compression::fast()));
    let quality = "I".repeat(100);
    let (body, full, _) = terminal_shift_pairs(|id, a, b| {
        writeln!(mates[0], "@r{id}/1\n{a}\n+\n{quality}").unwrap();
        writeln!(mates[1], "@r{id}/2\n{b}\n+\n{quality}").unwrap();
    });
    let [a, b] = mates.map(|mate| mate.finish().unwrap());
    fs::write(cache.join("SRR123456_1.fastq.gz"), &a).unwrap();
    fs::write(cache.join("SRR123456_2.fastq.gz"), &b).unwrap();
    let root = "ftp.sra.ebi.ac.uk/vol1/fastq/SRR123/SRR123456/SRR123456";
    let report = serde_json::json!([{
        "run_accession": "SRR123456", "library_layout": "PAIRED", "tax_id": 5911,
        "fastq_ftp": format!("{root}_1.fastq.gz;{root}_2.fastq.gz"),
        "fastq_md5": format!("{:x};{:x}", md5::compute(&a), md5::compute(&b)),
        "fastq_bytes": format!("{};{}", a.len(), b.len())
    }]);
    fs::write(cache.join("filereport.json"), report.to_string()).unwrap();
    fs::write(
        cache.join("ena-taxonomy.json"),
        r#"{"run_accession":"SRR123456","tax_id":5911,"geneticCode":6}"#,
    )
    .unwrap();

    let run = |name: &str, flags: &[&str], expected: &str| {
        let out = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .env("MINTX_CURL", dir.join("no-network"))
            .args([
                "assemble",
                "-1",
                "SRR123456",
                "--sra-cache",
                "cache",
                "--read-source",
                "ena",
                "-k",
                "25",
                "--no-orf-branches",
                "-o",
                name,
            ])
            .args(flags)
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            out.status.success() && stderr.contains("nuclear genetic code 6"),
            "{stderr}"
        );
        let path = dir.join(name);
        let mut reader = Reader::from_path(&path).unwrap();
        let first = reader.next_record().unwrap().unwrap();
        assert_eq!(first.seq.len(), expected.len(), "{name}");
        assert_eq!(first.seq, expected.as_bytes());
        fs::read(path).unwrap()
    };
    // The stop at 720 permits trimming at 960. Code 6 reads through to 1077.
    let original = run("old.fa", &["--no-default-outputs"], &body);
    assert_eq!(
        original,
        run("disabled.fa", &["--no-representatives"], &body)
    );
    let explicit = run("explicit.fa", &["--representatives", "chosen.fa"], &full);
    assert_eq!(
        explicit,
        run("override.fa", &["--genetic-code", "6"], &full)
    );
    assert_eq!(original, run("auto.fa", &[], &body));
    let report = fs::read_to_string(dir.join("auto.report.tsv")).unwrap();
    assert!(report.contains("genetic_code\t6\n") && report.contains("orf_starts\ttable\n"));
    let map = fs::read_to_string(dir.join("auto.representative-map.tsv")).unwrap();
    // The trimmed transcript has a 134-aa ORF under code 6, 239 under code 1.
    assert!(map.contains("\ntx1\ttx1\t960\t134\n"), "{map}");
}
