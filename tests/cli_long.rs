use std::fs;
use std::path::Path;
use std::process::{Command, Output};

fn with_budget<'a>(args: &[&'a str], budget: &'a str) -> Vec<&'a str> {
    let mut args = args.to_vec();
    if cfg!(any(target_os = "linux", target_os = "macos")) {
        args.extend(["--max-memory", budget]);
    }
    args
}

fn assemble(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "assemble",
            "--no-default-outputs",
            "-1",
            "short.fa",
            "-o",
            "out.fa",
            "--report",
            "report",
        ])
        .args(args)
        .output()
        .unwrap()
}

fn dna(state: &mut u64, n: usize) -> String {
    (0..n)
        .map(|_| {
            *state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(*state >> 62) as usize] as char
        })
        .collect()
}

fn rc(s: &str) -> String {
    String::from_utf8(mintx_kmer::reverse_complement_sequence(s.as_bytes())).unwrap()
}

fn short(dir: &Path, seqs: &[String]) {
    let mut reads = String::new();
    for (i, seq) in seqs.iter().enumerate() {
        for j in (0..seq.len() - 100).step_by(11).chain([seq.len() - 100]) {
            reads.push_str(&format!(">{i}-{j}\n{}\n", &seq[j..j + 100]));
        }
    }
    fs::write(dir.join("short.fa"), reads).unwrap();
}

#[test]
fn spanning_support_is_strand_independent_and_separate_from_quantification() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let seq = dna(&mut 51, 2000);
    short(dir, std::slice::from_ref(&seq));
    let run = assemble(dir, &["--quant-out", "quant"]);
    assert!(run.status.success(), "{:?}", run);
    let original = fs::read(dir.join("out.fa")).unwrap();
    let quant = fs::read(dir.join("quant")).unwrap();
    let mut insertion = seq.clone();
    insertion.insert(1000, 'G');
    fs::write(
        dir.join("l.fa"),
        format!(
            ">a\n{seq}\n>b\n{}\n>c\n{}\n>d\n{insertion}\n",
            rc(&seq),
            &seq[..700]
        ),
    )
    .unwrap();
    for threads in ["1", "4"] {
        let run = assemble(
            dir,
            &[
                "--long",
                "l.fa",
                "--long-platform",
                "pacbio",
                "--long-evidence",
                "evidence",
                "--quant-out",
                "quant",
                "-t",
                threads,
            ],
        );
        assert!(run.status.success(), "{:?}", run);
        assert_eq!(original, fs::read(dir.join("out.fa")).unwrap());
        assert_eq!(quant, fs::read(dir.join("quant")).unwrap());
        assert_eq!(
            fs::read_to_string(dir.join("evidence")).unwrap(),
            "transcript\tspanning_reads\tinternal_reads\tadded\ntx1\t3\t0\tfalse\n"
        );
        let report = fs::read_to_string(dir.join("report")).unwrap();
        assert!(report.contains("long_records\t4\n"));
        assert!(report.contains("long_spanning\t3\n"));
        assert!(!report.contains("orf_branch_paths"));
    }
    for flag in ["--no-orf-branches", "--orf-branches"] {
        let run = assemble(dir, &["--long", "l.fa", "--long-map-only", flag]);
        assert!(run.status.success(), "{run:?}");
        assert_eq!(original, fs::read(dir.join("out.fa")).unwrap());
        let report = fs::read_to_string(dir.join("report")).unwrap();
        assert_eq!(
            report.contains("orf_branch_paths\t0\n"),
            flag == "--orf-branches"
        );
    }
    assert!(!assemble(dir, &["--long", "l.fa", "--orf-starts", "table"])
        .status
        .success());
}

#[test]
fn invalid_long_libraries_do_not_publish_outputs() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    short(dir, &[dna(&mut 13, 530)]);
    fs::write(dir.join("l.fa"), ">x\nACGT\n").unwrap();
    fs::write(dir.join("bad.fq"), "@a\nTTT\n+\nI\n").unwrap();
    fs::write(dir.join("empty"), "").unwrap();
    fs::write(dir.join("out.fa"), "keep").unwrap();
    for args in [
        vec!["--long", "bad.fq"],
        vec!["--long", "empty"],
        vec!["--long-platform", "pacbio"],
        vec!["--long", "l.fa", "--long-platform", "bad"],
        vec!["--long-evidence", "new"],
        vec!["--long", "l.fa", "--long-resolved", "l.fa"],
        vec!["--long", "l.fa", "--long-resolved", "report"],
        vec![
            "--long",
            "l.fa",
            "--long-map-only",
            "--long-resolved",
            "new",
        ],
        vec!["--long", "out.fa"],
        vec!["--long", "l.fa", "--long-evidence", "l.fa"],
        vec!["--long", "l.fa", "--long-evidence", "report"],
        vec!["--long", "l.fa", "--max-memory", "1"],
    ] {
        let run = assemble(dir, &args);
        assert!(!run.status.success(), "{args:?}");
        assert_eq!(fs::read(dir.join("out.fa")).unwrap(), b"keep");
        assert!(!dir.join("report").exists());
        assert!(!dir.join("new").exists());
    }
}

fn library(dir: &Path) -> Vec<String> {
    let mut state = 187;
    let [left, middle, right, a, b, c, d] =
        [311, 870, 307, 200, 260, 170, 228].map(|n| dna(&mut state, n));
    let seqs: Vec<_> = [(&a, &c), (&a, &d), (&b, &c), (&b, &d)]
        .into_iter()
        .map(|(x, y)| format!("{left}{x}{middle}{y}{right}"))
        .collect();
    short(dir, &seqs);
    seqs
}

fn records(dir: &Path) -> Vec<String> {
    let mut r = mintx_io::Reader::from_path(&dir.join("out.fa")).unwrap();
    let mut result = Vec::new();
    while let Some(rec) = r.next_record().unwrap() {
        let seq = String::from_utf8(rec.seq).unwrap();
        result.push(rc(&seq).min(seq));
    }
    result
}

#[test]
fn links_distant_alternatives_only_with_repeated_molecule_support() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let seqs = library(dir);
    let run = assemble(dir, &["-k", "25"]);
    assert!(run.status.success(), "{run:?}");
    let original = records(dir);
    assert!(original.len() < seqs.len());
    let mut expected: Vec<_> = seqs.iter().map(|s| rc(s).min(s.clone())).collect();
    expected.sort();
    for (prefix, n, observe, expect) in [
        (0, 1, false, false),
        (0, 2, true, false),
        (0, 2, false, true),
        (120, 2, false, false),
        (120, 3, false, true),
    ] {
        let mut fasta = String::new();
        for (i, s) in seqs.iter().enumerate() {
            for j in 0..n {
                let read = &s[prefix..s.len() - prefix];
                let oriented = if j % 2 == 0 {
                    read.to_owned()
                } else {
                    rc(read)
                };
                fasta.push_str(&format!(">{i}.{j}\n{oriented}\n"));
            }
        }
        fs::write(dir.join("long.fa"), fasta).unwrap();
        let mut args = vec![
            "-k",
            "25",
            "--long",
            "long.fa",
            "--long-evidence",
            "votes",
            "--representatives",
            "reps.fa",
            "--gfa",
            "graph.gfa",
        ];
        if observe {
            args.push("--long-map-only");
        }
        let run = assemble(dir, &args);
        assert!(run.status.success(), "{run:?}");
        assert!(!fs::read_to_string(dir.join("report"))
            .unwrap()
            .contains("orf_branch_paths"));
        let mut result = records(dir);
        assert!(result.starts_with(&original));
        let support = fs::read_to_string(dir.join("votes")).unwrap();
        assert_eq!(support.lines().count(), result.len() + 1);
        if expect {
            result.sort();
            assert_eq!(result, expected, "prefix={prefix}");
            assert!(support.contains("\ttrue\n"));
        } else {
            assert_eq!(result, original);
        }
    }
}

#[test]
fn disconnected_molecules_cannot_join_loci() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let a = dna(&mut 1, 900);
    let b = dna(&mut 7, 900);
    short(dir, &[a.clone(), b.clone()]);
    fs::write(dir.join("l.fa"), format!(">c\n{a}{b}\n>d\n{a}{b}\n")).unwrap();
    let run = assemble(dir, &["--long", "l.fa"]);
    assert!(run.status.success(), "{run:?}");
    assert_eq!(records(dir).len(), 2);
    let report = fs::read_to_string(dir.join("report")).unwrap();
    assert!(report.contains("long_spanning\t0\n"));
    assert!(report.contains("long_paths_added\t0\n"));
}

#[test]
fn a_molecule_can_resolve_more_than_64_segments() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mut state = 195;
    let mut a = dna(&mut state, 250);
    let mut b = a.clone();
    let mut mix = a.clone();
    for i in 0..36 {
        let x = dna(&mut state, 150);
        let y = dna(&mut state, 150);
        let common = dna(&mut state, 350);
        a.push_str(&x);
        b.push_str(&y);
        mix.push_str(if i % 2 == 0 { &x } else { &y });
        for s in [&mut a, &mut b, &mut mix] {
            s.push_str(&common);
        }
    }
    short(dir, &[a, b]);
    let file = fs::File::create(dir.join("reads.fq.gz")).unwrap();
    let mut gz = flate2::write::GzEncoder::new(file, flate2::Compression::fast());
    use std::io::Write;
    for (i, seq) in [mix.clone(), rc(&mix)].iter().enumerate() {
        writeln!(gz, "@r{i}\n{seq}\n+\n{}", "I".repeat(seq.len())).unwrap();
    }
    gz.finish().unwrap();
    let run = assemble(
        dir,
        &with_budget(
            &[
                "--long",
                "reads.fq.gz",
                "--long-evidence",
                "evidence",
                "--component-confidence",
                "depth",
            ],
            "1G",
        ),
    );
    assert!(run.status.success(), "{run:?}");
    let target = rc(&mix).min(mix);
    let index = records(dir).iter().position(|seq| *seq == target).unwrap();
    assert!(fs::read_to_string(dir.join("evidence"))
        .unwrap()
        .contains(&format!("tx{}\t2\t0\ttrue", index + 1)));
    let depth = fs::read_to_string(dir.join("depth")).unwrap();
    assert!(
        depth
            .lines()
            .nth(index + 1)
            .unwrap()
            .split('\t')
            .nth(2)
            .unwrap()
            .parse::<usize>()
            .unwrap()
            > 64
    );
}

fn only(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "assemble",
            "--no-default-outputs",
            "--long",
            "long.fa",
            "-o",
            "out.fa",
            "--report",
            "report",
        ])
        .args(args)
        .output()
        .unwrap()
}

#[test]
fn consensus_corrects_errors_and_keeps_distant_alternatives_separate() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let seqs = library(dir);
    let mut data = String::new();
    for (i, seq) in seqs.iter().enumerate() {
        let mut noisy = seq.clone();
        noisy.remove(703);
        noisy.insert(1200, 'G');
        noisy.replace_range(210..211, "N");
        data.push_str(&format!(
            ">a{i}\n{noisy}\n>b{i}\n{}\n>c{i}\n{seq}\n",
            rc(seq)
        ));
    }
    data.push_str(&format!(">singleton\n{}\n", dna(&mut 15, 802)));
    fs::write(dir.join("long.fa"), data).unwrap();
    let mut expected: Vec<_> = seqs.iter().map(|s| rc(s).min(s.clone())).collect();
    expected.sort();
    let mut previous = None;
    for n in ["1", "4"] {
        let result = only(
            dir,
            &with_budget(
                &[
                    "--long-platform",
                    "pacbio",
                    "--long-evidence",
                    "support",
                    "-t",
                    n,
                ],
                "1G",
            ),
        );
        assert!(result.status.success(), "{result:?}");
        let mut actual = records(dir);
        actual.sort();
        assert_eq!(actual, expected);
        let support = fs::read_to_string(dir.join("support")).unwrap();
        assert_eq!(support.matches("\t3\t3\n").count(), 4);
        let now = (fs::read(dir.join("out.fa")).unwrap(), support);
        if let Some(old) = previous {
            assert_eq!(now, old);
        }
        previous = Some(now);
    }
}

#[test]
fn long_only_skips_singletons_and_rejects_inapplicable_graph_flags() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let seq = dna(&mut 2, 502);
    fs::write(
        dir.join("long.fa"),
        format!(">x\n{seq}\n>y\n{}\n", rc(&seq)),
    )
    .unwrap();
    let result = only(dir, &["--long-platform", "ont-drna"]);
    assert!(result.status.success(), "{result:?}");
    assert!(records(dir).is_empty());
    let result = only(dir, &["--long-platform", "ont-cdna"]);
    assert!(result.status.success());
    assert_eq!(records(dir).len(), 1);
    assert!(!fs::read_to_string(dir.join("report"))
        .unwrap()
        .contains("orf_branch_paths"));
    for args in [
        vec!["--orf-branches"],
        vec!["--no-orf-branches"],
        vec!["--extend-orfs"],
        vec!["--genetic-code", "1"],
        vec!["--orf-starts", "table"],
        vec!["-2", "long.fa"],
        vec!["--long-map-only"],
        vec!["--gfa", "out.gfa"],
        vec!["--quant-out", "quant"],
        vec!["--max-memory", "1"],
        vec!["--long-evidence", "long.fa"],
        vec!["-k", "21"],
    ] {
        assert!(!only(dir, &args).status.success(), "{args:?}");
        assert_eq!(records(dir).len(), 1);
    }
}

#[test]
fn resolved_catalog_keeps_low_support_and_unique_sequence() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let all = library(dir);
    let unique = dna(&mut 402, 740);
    let mut input = all.clone();
    input.push(unique.clone());
    short(dir, &input);
    let mut long = String::new();
    for i in [0, 3] {
        for j in 0..3 {
            long.push_str(&format!(">{i}.{j}\n{}\n", all[i]));
        }
    }
    let mut expected = vec![all[0].clone(), all[3].clone(), unique];
    let mut baseline = None;
    for supported in [false, true] {
        if supported {
            // Give each alternative a single vote. No deletion is allowed.
            for i in [1, 2] {
                long.push_str(&format!(">rare{i}\n{}\n", all[i]));
            }
        }
        fs::write(dir.join("long.fa"), &long).unwrap();
        let result = assemble(
            dir,
            &[
                "-k",
                "25",
                "--long",
                "long.fa",
                "--long-resolved",
                "resolved.fa",
            ],
        );
        assert!(result.status.success(), "{result:?}");
        let full = records(dir);
        if let Some(prev) = baseline {
            assert_eq!(prev, full);
        }
        baseline = Some(full.clone());
        let data = fs::read(dir.join("resolved.fa")).unwrap();
        if supported {
            assert_eq!(data, fs::read(dir.join("out.fa")).unwrap());
        } else {
            assert!(full.len() > expected.len());
            let mut reader = mintx_io::Reader::from_path(&dir.join("resolved.fa")).unwrap();
            let mut kept = Vec::new();
            while let Some(rec) = reader.next_record().unwrap() {
                let i = rec.id.trim_start_matches("tx").parse::<usize>().unwrap() - 1;
                let seq = String::from_utf8(rec.seq).unwrap();
                let seq = rc(&seq).min(seq);
                assert_eq!(seq, full[i]);
                kept.push(seq);
            }
            for s in &mut expected {
                *s = rc(s).min(s.clone());
            }
            expected.sort();
            kept.sort();
            assert_eq!(kept, expected);
        }
    }
}

#[test]
fn combined_catalog_retains_graph_ids_and_supplements_missing_inserts() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let graph = dna(&mut 31, 2432);
    let missing = dna(&mut 11334, 1500);
    short(dir, std::slice::from_ref(&graph));
    let mut similar = rc(&graph);
    similar.remove(78);
    let mut reads = String::new();
    for (i, s) in [
        similar.clone(),
        similar,
        missing.clone(),
        rc(&missing),
        dna(&mut 122, 1000),
    ]
    .iter()
    .enumerate()
    {
        reads.push_str(&format!(">r{i}\n{s}\n"));
    }
    fs::write(dir.join("long.fa"), reads).unwrap();
    let result = assemble(
        dir,
        &[
            "--long",
            "long.fa",
            "--long-platform",
            "pacbio",
            "--long-combined",
            "both.fa",
            "--long-resolved",
            "resolved.fa",
        ],
    );
    assert!(result.status.success(), "{result:?}");
    let main = fs::read(dir.join("out.fa")).unwrap();
    assert_eq!(main, fs::read(dir.join("resolved.fa")).unwrap());
    assert!(fs::read(dir.join("both.fa")).unwrap().starts_with(&main));
    let mut reader = mintx_io::Reader::from_path(&dir.join("both.fa")).unwrap();
    assert_eq!(reader.next_record().unwrap().unwrap().id, "tx1");
    let extra = reader.next_record().unwrap().unwrap();
    assert_eq!(extra.id, "lr1");
    assert_eq!(extra.seq, missing.as_bytes());
    assert!(reader.next_record().unwrap().is_none());
    let report = fs::read_to_string(dir.join("report")).unwrap();
    assert!(report.contains("long_combined_records\t2\n"));
    for args in [
        vec!["--long", "long.fa", "--long-combined", "long.fa"],
        vec!["--long", "long.fa", "--long-combined", "out.fa"],
        vec![
            "--long",
            "long.fa",
            "--long-combined",
            "both.fa",
            "--long-resolved",
            "both.fa",
        ],
        vec![
            "--long",
            "long.fa",
            "--long-combined",
            "both.fa",
            "--long-map-only",
        ],
    ] {
        assert!(!assemble(dir, &args).status.success());
    }
    assert_eq!(main, fs::read(dir.join("out.fa")).unwrap());
}

fn long_quant(dir: &Path, extra: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "long-quant",
            "--transcripts",
            "catalog.fa",
            "--long",
            "reads.fa",
            "--long-platform",
            "pacbio",
            "-o",
            "counts.tsv",
        ])
        .args(extra)
        .output()
        .unwrap()
}

#[test]
fn long_counts_are_conserved_and_overhangs_are_not_expression() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut rng = 528;
    let full = dna(&mut rng, 1700);
    let alt = dna(&mut rng, 1200);
    let other = dna(&mut rng, 1000);
    fs::write(
        d.join("catalog.fa"),
        format!(
            ">a\n{full}\n>b\n{}\n>short\n{}\n>c\n{alt}\n>other\n{other}\n",
            rc(&full),
            &full[200..1400]
        ),
    )
    .unwrap();
    fs::write(
        d.join("reads.fa"),
        format!(
            ">a\n{full}\n>b\n{}\n>c\n{}\n>truncated\n{}\n",
            rc(&full),
            &alt[40..],
            &other[..550]
        ),
    )
    .unwrap();
    let mut first = None;
    for t in ["1", "4"] {
        let result = long_quant(
            d,
            &with_budget(
                &[
                    "-t",
                    t,
                    "--supported",
                    "supported.fa",
                    "--retained",
                    "retained.fa",
                ],
                "1G",
            ),
        );
        assert!(result.status.success(), "{:?}", result);
        let counts = fs::read_to_string(d.join("counts.tsv")).unwrap();
        assert!(counts.contains("a\t1700\t333333.333333\t1.000000\t0\t2\t0\n"));
        assert!(counts.contains("b\t1700\t333333.333333\t1.000000\t0\t2\t0\n"));
        assert!(counts.contains("short\t1200\t0.000000\t0.000000\t0\t0\t2\n"));
        assert!(counts.contains("c\t1200\t333333.333333\t1.000000\t1\t0\t0\n"));
        let supported = fs::read_to_string(d.join("supported.fa")).unwrap();
        let retained = fs::read_to_string(d.join("retained.fa")).unwrap();
        assert_eq!(supported.matches('>').count(), 3);
        assert_eq!(retained.matches('>').count(), 4);
        assert!(!supported.contains(">other") && retained.contains(">other"));
        assert!(!retained.contains(">short"));
        let outputs = (counts, supported, retained);
        assert_eq!(first.get_or_insert_with(|| outputs.clone()), &outputs);
    }
    // A shorter alternative with its own whole read survives the filter.
    fs::write(
        d.join("reads.fa"),
        format!(">a\n{full}\n>b\n{full}\n>c\n{}\n", &full[200..1400]),
    )
    .unwrap();
    assert!(long_quant(d, &["--retained", "retained.fa"])
        .status
        .success());
    assert!(fs::read_to_string(d.join("retained.fa"))
        .unwrap()
        .contains(">short "));
}

#[test]
fn long_quant_rejects_inconsistent_inputs_before_output() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let seq = dna(&mut 71, 900);
    fs::write(d.join("reads.fa"), format!(">a\n{seq}\n")).unwrap();
    fs::write(d.join("catalog.fa"), format!(">a\n{seq}\n>b\n{seq}\n")).unwrap();
    fs::write(d.join("counts.tsv"), "old").unwrap();
    for opts in [
        &["--supported", "counts.tsv"],
        &["--retained", "reads.fa"],
        &["-t", "0"],
        &["--max-memory", "1K"],
    ] {
        assert!(!long_quant(d, opts).status.success());
    }
    fs::write(d.join("catalog.fa"), format!(">a\n{seq}\n>a\n{seq}\n")).unwrap();
    assert!(!long_quant(d, &[]).status.success());
    assert_eq!(fs::read_to_string(d.join("counts.tsv")).unwrap(), "old");
}

#[test]
fn clipped_reads_vote_in_template_coordinates_without_deleting_flanks() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut rng = 200;
    let truth = dna(&mut rng, 1800);
    let mut template = truth.clone();
    template.replace_range(920..921, "N");
    let sub = &truth[240..];
    let seqs = format!(">first\n{template}\n>second\n{sub}\n>third\n{}\n", rc(sub));
    fs::write(d.join("long.fa"), seqs).unwrap();
    let opts = ["--long-platform", "pacbio", "--long-overlap"];
    assert!(only(d, &opts).status.success());
    let out = fs::read_to_string(d.join("out.fa")).unwrap();
    assert_eq!(out.lines().skip(1).collect::<String>(), truth);
    let report = fs::read_to_string(d.join("report")).unwrap();
    assert!(report.contains("long_partial_voters\t2\n"));
    assert!(!assemble(d, &["--long", "long.fa", "--long-overlap"])
        .status
        .success());
}

#[test]
fn tail_trimming_is_optional_and_keeps_internal_runs() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let seq = format!(
        "CGGG{}{}{}CCCG",
        dna(&mut 311, 800),
        "A".repeat(32),
        dna(&mut 42, 900)
    );
    let input = format!(
        ">a\n{seq}{}\n>b\n{}{}\n>tail\n{}\n",
        "A".repeat(25),
        "T".repeat(25),
        rc(&seq),
        "A".repeat(100)
    );
    fs::write(d.join("long.fa"), input).unwrap();
    let run = only(d, &["--long-platform", "ont-cdna", "--long-trim-polya"]);
    assert!(run.status.success(), "{run:?}");
    let out = fs::read_to_string(d.join("out.fa")).unwrap();
    assert_eq!(out.lines().skip(1).collect::<String>(), seq);
    assert!(fs::read_to_string(d.join("report"))
        .unwrap()
        .contains("long_trimmed_bases\t150\n"));
    assert!(only(d, &["--long-platform", "ont-cdna"]).status.success());
    let original = fs::read_to_string(d.join("out.fa")).unwrap();
    assert_eq!(
        original.lines().skip(1).collect::<String>(),
        format!("{seq}{}", "A".repeat(25))
    );
}

#[test]
fn long_representatives_follow_read_counts_and_preserve_tied_mass() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut state = 529;
    let left = dna(&mut state, 900);
    let right = dna(&mut state, 1000);
    let major = format!("{left}{right}");
    let minor = format!("{left}{}{right}", dna(&mut state, 260));
    let separate = dna(&mut state, 1100);
    fs::write(
        d.join("catalog.fa"),
        format!(
            ">minor\n{minor}\n>major\n{major}\n>other\n{separate}\n>copy\n{}\n",
            rc(&separate)
        ),
    )
    .unwrap();
    fs::write(
        d.join("reads.fa"),
        format!(">1\n{major}\n>2\n{minor}\n>3\n{major}\n>4\n{separate}\n"),
    )
    .unwrap();
    assert!(!long_quant(d, &["--representative-map", "map"])
        .status
        .success());
    assert!(!long_quant(d, &["--representatives", "counts.tsv"])
        .status
        .success());
    assert!(long_quant(d, &[]).status.success());
    let counts = fs::read(d.join("counts.tsv")).unwrap();
    let result = long_quant(
        d,
        &[
            "--representatives",
            "reps.fa",
            "--representative-map",
            "map",
            "--representative-quant",
            "groups.tsv",
            "--genetic-code",
            "6",
        ],
    );
    assert!(result.status.success(), "{result:?}");
    assert_eq!(fs::read(d.join("counts.tsv")).unwrap(), counts);
    let reps = fs::read_to_string(d.join("reps.fa")).unwrap();
    assert_eq!(reps.matches('>').count(), 2);
    assert!(reps.contains(">major ") && reps.contains(">other "));
    let map = fs::read_to_string(d.join("map")).unwrap();
    assert!(map.contains("minor\tmajor\t2160\t"));
    assert!(map.contains("copy\tother\t1100\t"));
    assert_eq!(fs::read_to_string(d.join("groups.tsv")).unwrap(),
        "Name\tMembers\tCPM\tNumReads\nmajor\t2\t750000.000000\t3.000000\nother\t2\t250000.000000\t1.000000\n");
    // The full-catalog map can also be used with short-read quantification.
    fs::write(d.join("short.fa"), format!(">r\n{}\n", &major[..100])).unwrap();
    let short = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(d)
        .args([
            "quant",
            "--transcripts",
            "catalog.fa",
            "-1",
            "short.fa",
            "-o",
            "short.tsv",
            "--representative-map",
            "map",
            "--representative-quant",
            "short-group.tsv",
        ])
        .output()
        .unwrap();
    assert!(short.status.success(), "{short:?}");
}

#[test]
fn unassigned_long_reads_have_finite_zero_counts() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("catalog.fa"), format!(">x\n{}\n", dna(&mut 3, 1200))).unwrap();
    fs::write(d.join("reads.fa"), format!(">1\n{}\n", dna(&mut 78, 1200))).unwrap();
    let result = long_quant(
        d,
        &[
            "--representatives",
            "reps.fa",
            "--representative-quant",
            "totals",
            "--supported",
            "pass.fa",
        ],
    );
    assert!(result.status.success(), "{result:?}");
    assert_eq!(
        fs::read_to_string(d.join("totals")).unwrap().lines().nth(1),
        Some("x\t1\t0.000000\t0.000000")
    );
    assert!(fs::read(d.join("pass.fa")).unwrap().is_empty());
}

#[test]
fn coding_rescue_uses_complete_orfs_and_keeps_read_supported_noncoding_rna() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let observed = dna(&mut 8287, 210);
    let coding = format!("ATG{}TAA", "CCC".repeat(99));
    let truncated = format!("ATG{}", "CCC".repeat(120));
    fs::write(
        d.join("catalog.fa"),
        format!(">coding\n{coding}\n>short\n{observed}\n>truncated\n{truncated}\n"),
    )
    .unwrap();
    fs::write(d.join("reads.fa"), format!(">r\n{observed}\n")).unwrap();
    assert!(!long_quant(d, &["--genetic-code", "1"]).status.success());
    assert!(!long_quant(d, &["--coding-rescue", "catalog.fa"])
        .status
        .success());
    for (code, n) in [("1", 2), ("6", 1)] {
        let result = long_quant(d, &["--genetic-code", code, "--coding-rescue", "coding.fa"]);
        assert!(result.status.success(), "{result:?}");
        let fa = fs::read_to_string(d.join("coding.fa")).unwrap();
        assert_eq!(fa.matches('>').count(), n);
        assert!(!fa.contains(">truncated "));
        assert!(fa.contains(">short "));
    }
    let run = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(d)
        .args([
            "select",
            "--transcripts",
            "catalog.fa",
            "--support",
            "counts.tsv",
            "--require-fragment-support",
            "--ranking",
            "rank.tsv",
            "-o",
            "rank.fa",
        ])
        .output()
        .unwrap();
    assert!(run.status.success(), "{run:?}");
    let table = fs::read_to_string(d.join("rank.tsv")).unwrap();
    assert!(table.contains("1\tshort\t210\t1.000000\ttrue\ttrue"));
    assert_eq!(
        fs::read_to_string(d.join("rank.fa"))
            .unwrap()
            .matches('>')
            .count(),
        1
    );
}

#[test]
fn sorted_templates_keep_observed_ends_and_break_ties_by_input_order() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let truth = dna(&mut 708, 1800);
    let short = &truth[300..];
    let mut other = truth.clone();
    other.replace_range(130..131, "N");
    fs::write(
        d.join("long.fa"),
        format!(">s\n{short}\n>a\n{truth}\n>b\n{other}\n"),
    )
    .unwrap();
    let opts = ["--long-platform", "pacbio", "--long-overlap"];
    let unsorted = [opts.as_slice(), &["--long-sort", "off"]].concat();
    assert!(only(d, &unsorted).status.success());
    assert_eq!(records(d), vec![rc(short).min(short.to_owned())]);
    for threads in ["1", "4"] {
        let args = [opts.as_slice(), &["--long-sort", "-t", threads]].concat();
        let run = only(d, &args);
        assert!(run.status.success(), "{run:?}");
        assert_eq!(records(d), vec![rc(&truth).min(truth.clone())]);
        let report = fs::read_to_string(d.join("report")).unwrap();
        assert!(report.contains("long_sort\tlength\n"));
        assert!(report.contains("long_supported_reads\t3\n"));
    }
    assert!(!assemble(d, &["--long", "long.fa", "--long-sort"])
        .status
        .success());
}

#[test]
fn direct_rna_polishing_corrects_anchored_interiors_without_changing_membership() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let truth = dna(&mut 917, 1800);
    let mut draft = truth.clone();
    draft.replace_range(600..601, "N");
    draft.remove(857);
    draft.insert(1004, 'A');
    let mut data = format!(">a\n{draft}\n>b\n{draft}\n");
    for i in 0..4 {
        data.push_str(&format!(">q{i}\n{}\n", &truth[330 + i..1410]));
    }
    fs::write(d.join("long.fa"), &data).unwrap();
    let opts = ["--long-platform", "ont-drna", "--long-evidence", "ev"];
    let before = [opts.as_slice(), &["--long-polish", "off"]].concat();
    assert!(only(d, &before).status.success());
    let evidence = fs::read(d.join("ev")).unwrap();
    assert_eq!(records(d)[0], rc(&draft).min(draft.clone()));
    for threads in ["1", "4"] {
        let args = [opts.as_slice(), &["--long-polish", "-t", threads]].concat();
        let run = only(d, &args);
        assert!(run.status.success(), "{run:?}");
        assert_eq!(records(d)[0], rc(&truth).min(truth.clone()));
        assert_eq!(fs::read(d.join("ev")).unwrap(), evidence);
        let report = fs::read_to_string(d.join("report")).unwrap();
        assert!(report.contains("long_polished_records\t1\n"));
    }
    fs::write(
        d.join("long.fa"),
        format!(
            ">a\n{draft}\n>b\n{draft}\n>c\n{}\n>d\n{}\n>e\n{}\n",
            rc(&truth),
            rc(&truth),
            rc(&truth)
        ),
    )
    .unwrap();
    let run = only(d, &["--long-platform", "ont-drna", "--long-polish"]);
    assert!(run.status.success());
    assert_eq!(records(d)[0], rc(&draft).min(draft));
    let saved = fs::read(d.join("out.fa")).unwrap();
    assert!(!only(d, &["--long-platform", "pacbio", "--long-polish"])
        .status
        .success());
    assert!(!assemble(d, &["--long", "long.fa", "--long-polish"])
        .status
        .success());
    assert_eq!(fs::read(d.join("out.fa")).unwrap(), saved);
}

#[test]
fn sorted_overlaps_require_a_tail_and_an_unconfirmed_flank_to_clip() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut seed = 508;
    let core = dna(&mut seed, 1800);
    let extra = dna(&mut seed, 220);
    let marker = "A".repeat(26);
    let left = format!("{extra}{marker}{core}");
    let right = rc(&left);
    let natural = format!("{extra}{core}");
    let opts = [
        "--long-platform",
        "pacbio",
        "--long-overlap",
        "--long-sort",
        "--long-trim-polya",
    ];
    for (template, second, expected, clipped) in [
        (&left, &core, &core, 246),
        (&right, &core, &core, 246),
        (&natural, &core, &natural, 0),
        (&left, &left, &left, 0),
    ] {
        fs::write(
            d.join("long.fa"),
            format!(">a\n{core}\n>b\n{template}\n>c\n{second}\n"),
        )
        .unwrap();
        let run = only(d, &opts);
        assert!(run.status.success(), "{run:?}");
        assert_eq!(records(d), vec![rc(expected).min(expected.clone())]);
        let report = fs::read_to_string(d.join("report")).unwrap();
        assert!(
            report.contains(&format!("long_clipped_overhang_bases\t{clipped}\n")),
            "{report}"
        );
    }
    fs::write(d.join("long.fa"), format!(">a\n{core}\n>b\n{left}\n")).unwrap();
    let keep_tail = [&opts[..4], &["--long-trim-polya", "off"]].concat();
    assert!(only(d, &keep_tail).status.success());
    assert_eq!(records(d), vec![rc(&left).min(left)]);
}

#[test]
fn direct_rna_recovers_a_consistent_path_across_split_error_votes() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut truth = dna(&mut 104, 1800);
    truth.replace_range(890..891, "A");
    let mut first = truth.clone();
    first.replace_range(890..891, "C");
    let mut second = truth.clone();
    second.replace_range(890..891, "T");
    let data = format!(
        ">a\n{first}\n>b\n{second}\n>c\n{}\n>d\n{}\n",
        &truth[300..1410],
        &truth[310..1450]
    );
    fs::write(d.join("long.fa"), data).unwrap();
    let opts = [
        "--long-platform",
        "ont-drna",
        "--long-evidence",
        "evidence.tsv",
    ];
    let before = [opts.as_slice(), &["--long-polish", "off"]].concat();
    assert!(only(d, &before).status.success());
    let original = fs::read(d.join("evidence.tsv")).unwrap();
    assert_eq!(records(d)[0], rc(&first).min(first));
    let run = only(d, &opts);
    assert!(run.status.success(), "{run:?}");
    assert_eq!(records(d)[0], rc(&truth).min(truth));
    assert_eq!(fs::read(d.join("evidence.tsv")).unwrap(), original);
}

#[test]
fn standalone_presets_match_explicit_settings_and_can_be_disabled() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let core = dna(&mut 57, 1800);
    let tail = "A".repeat(30);
    fs::write(
        d.join("long.fa"),
        format!(">s\n{}\n>l\n{core}{tail}\n>r\n{core}{tail}\n", &core[300..]),
    )
    .unwrap();
    let flags = [
        "--long-overlap",
        "--long-trim-polya",
        "--long-sort",
        "--long-polish",
    ];
    let fields = [
        "long_partial_voters",
        "long_trimmed_bases",
        "long_sort",
        "long_polished_records",
    ];
    for (platform, enabled) in [
        ("auto", [false; 4]),
        ("ont-cdna", [false; 4]),
        ("ont-drna", [false, false, false, true]),
        ("pacbio", [true, true, true, false]),
    ] {
        let base = ["--long-platform", platform, "--long-evidence", "evidence"];
        let check = |args: &[&str], expected: [bool; 4]| {
            let result = only(d, args);
            assert!(result.status.success(), "{result:?}");
            let report = fs::read_to_string(d.join("report")).unwrap();
            for (field, active) in fields.iter().zip(expected) {
                assert_eq!(report.contains(&format!("{field}\t")), active, "{report}");
            }
            (
                fs::read(d.join("out.fa")).unwrap(),
                fs::read(d.join("evidence")).unwrap(),
            )
        };
        let implicit = check(&base, enabled);
        for value in ["auto", "explicit", "off"] {
            let mut args = base.to_vec();
            for (flag, active) in flags.iter().zip(enabled) {
                let v = match value {
                    "explicit" if active => "on",
                    "explicit" => "off",
                    other => other,
                };
                args.extend([*flag, v]);
            }
            if value == "off" {
                check(&args, [false; 4]);
            } else {
                assert_eq!(check(&args, enabled), implicit);
            }
        }
    }
    assert!(!only(d, &["--long-polish", "invalid"]).status.success());
}

#[test]
fn direct_rna_stdin_skips_automatic_but_rejects_forced_polishing() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let seq = dna(&mut 399, 850);
    fs::write(d.join("reads.fa"), format!(">one\n{seq}\n>two\n{seq}\n")).unwrap();
    let run = |args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(d)
            .args([
                "assemble",
                "--no-default-outputs",
                "--long",
                "-",
                "--long-platform",
                "ont-drna",
                "-o",
                "out.fa",
                "--report",
                "report",
            ])
            .args(args)
            .stdin(fs::File::open(d.join("reads.fa")).unwrap())
            .output()
            .unwrap()
    };
    let result = run(&[]);
    assert!(result.status.success(), "{result:?}");
    assert!(String::from_utf8_lossy(&result.stderr).contains("skipping automatic polishing"));
    assert!(!fs::read_to_string(d.join("report"))
        .unwrap()
        .contains("long_polished_records"));
    assert_eq!(records(d), vec![rc(&seq).min(seq)]);
    let saved = fs::read(d.join("out.fa")).unwrap();
    let forced = run(&["--long-polish"]);
    assert!(!forced.status.success());
    assert!(String::from_utf8_lossy(&forced.stderr).contains("regular input file"));
    assert_eq!(fs::read(d.join("out.fa")).unwrap(), saved);
}

#[test]
fn hybrid_sample_trims_short_runs_and_recovers_graph_paths_with_distinct_counts() {
    use serde_json::{json, Value};
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let seqs = library(d);
    let mut short = [String::new(), String::new()];
    let raw = fs::read_to_string(d.join("short.fa")).unwrap();
    let mut clipped = 0;
    for (i, s) in raw.lines().skip(1).step_by(2).enumerate() {
        short[i % 2] += &format!("@s{i}\n{s}AGATCGGAAGAGC\n+\n{}\n", "I".repeat(s.len() + 13));
        clipped += 13;
    }
    for (name, data) in ["a.fq", "b.fq"].iter().zip(short) {
        fs::write(d.join(name), data).unwrap();
    }
    let long = seqs
        .iter()
        .enumerate()
        .map(|(i, s)| format!(">m{i}\n{s}\n"))
        .collect::<String>();
    for name in ["c.fa", "d.fa"] {
        fs::write(d.join(name), &long).unwrap();
    }
    fs::write(d.join("all.fa"), long.repeat(2)).unwrap();
    let manifest = json!({"sample":"leaf","taxid":3702,"library_type":"bulk-rna",
        "short":{"library":"S","layout":"SE","runs":[{"id":"A","left":"a.fq"},{"id":"B","left":"b.fq"}]},
        "long":{"library":"L","platform":"pacbio","runs":[{"id":"C","path":"c.fa"},{"id":"D","path":"d.fa"}]}});
    fs::write(d.join("leaf.json"), manifest.to_string()).unwrap();
    let cli = |args: &[&str]| {
        let r = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(d)
            .env("PATH", d)
            .args(args)
            .output()
            .unwrap();
        assert!(r.status.success(), "{r:?}");
    };
    let sample = with_budget(
        &[
            "sample",
            "--manifest",
            "leaf.json",
            "--organism",
            "eukaryote",
            "--genetic-code",
            "1",
            "--trim",
            "on",
            "-k",
            "25",
            "-o",
            "out",
            "-t",
            "1",
            "--scratch-dir",
            ".",
        ],
        "512M",
    );
    cli(&sample);
    let s: Value = serde_json::from_slice(&fs::read(d.join("out/summary.json")).unwrap()).unwrap();
    let a = &s["assembly"];
    assert_eq!(s["provenance"]["mode"], "hybrid");
    assert_eq!(
        s["provenance"]["max_memory_bytes"],
        json!(cfg!(any(target_os = "linux", target_os = "macos")).then_some(512_u64 << 20))
    );
    assert_eq!(
        s["provenance"]["long_policy"]["assembly"]["trim_polya"],
        false
    );
    assert_eq!(
        a["runs"][0]["adapter_bases"].as_u64().unwrap()
            + a["runs"][1]["adapter_bases"].as_u64().unwrap(),
        clipped
    );
    assert_eq!(a["long_runs"].as_array().unwrap().len(), 2);
    assert_eq!(a["report"]["long_spanning"], 8);
    assert!(a["report"]["long_paths_added"].as_u64().unwrap() > 0);
    assert!(a["report"].get("orf_branch_paths").is_none());
    assert_eq!(s["quantification"]["fragments"], clipped / 13);
    assert_eq!(s["long_quantification"]["assigned"], 8);
    assert!(s["long_quantification"].get("fragments").is_none());
    let r = assemble(
        d,
        &[
            "-k",
            "25",
            "-t",
            "1",
            "--long",
            "all.fa",
            "--long-platform",
            "pacbio",
            "--representatives",
            "reps.fa",
            "--representative-map",
            "map",
            "--long-evidence",
            "votes",
        ],
    );
    assert!(r.status.success(), "{r:?}");
    // Require scores only on the short side of the standalone hybrid.
    let raw_short =
        fs::read_to_string(d.join("a.fq")).unwrap() + &fs::read_to_string(d.join("b.fq")).unwrap();
    fs::write(d.join("combined.fq"), raw_short).unwrap();
    cli(&[
        "assemble",
        "-k",
        "25",
        "-i",
        "combined.fq",
        "--trim",
        "on",
        "--long",
        "all.fa",
        "--long-platform",
        "pacbio",
        "-o",
        "hybrid.fa",
    ]);
    let report = fs::read_to_string(d.join("hybrid.report.tsv")).unwrap();
    assert!(report.contains(&format!("trim_adapter_bases\t{clipped}\n")));
    for (clean, trimmed) in [
        ("out.fa", "hybrid.fa"),
        ("votes", "hybrid.long-evidence.tsv"),
    ] {
        assert_eq!(
            fs::read(d.join(clean)).unwrap(),
            fs::read(d.join(trimmed)).unwrap()
        );
    }
    cli(&[
        "quant",
        "--trim",
        "on",
        "-i",
        "combined.fq",
        "--transcripts",
        "hybrid.fa",
        "-o",
        "replay.tsv",
    ]);
    assert_eq!(
        fs::read(d.join("hybrid.quant.tsv")).unwrap(),
        fs::read(d.join("replay.tsv")).unwrap()
    );
    cli(&[
        "long-quant",
        "--transcripts",
        "out.fa",
        "--long",
        "all.fa",
        "--long-platform",
        "pacbio",
        "-o",
        "long.tsv",
    ]);
    for (name, path) in [
        ("out.fa", "assembly/full.fa"),
        ("votes", "assembly/long-evidence.tsv"),
        ("map", "assembly/map.tsv"),
        ("reps.fa", "assembly/representatives.fa"),
        ("long.tsv", "long-quant/transcripts.tsv"),
    ] {
        assert_eq!(
            fs::read_to_string(d.join(name)).unwrap(),
            fs::read_to_string(d.join("out").join(path)).unwrap(),
            "{path}"
        );
    }
    assert!(fs::read_to_string(d.join("out/quant/transcripts.tsv"))
        .unwrap()
        .lines()
        .next()
        .unwrap()
        .contains("TPM"));
    cli(&[&sample[..], &["--resume"]].concat());
    let before = fs::read(d.join("out/summary.json")).unwrap();
    fs::write(d.join("d.fa"), format!(">replacement\n{}\n", seqs[0])).unwrap();
    let r = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(d)
        .args(sample)
        .arg("--resume")
        .output()
        .unwrap();
    assert!(!r.status.success() && String::from_utf8_lossy(&r.stderr).contains("stale sample"));
    assert_eq!(fs::read(d.join("out/summary.json")).unwrap(), before);
}
