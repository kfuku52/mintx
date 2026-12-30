//! Real offline CLI, including truth known only to this test.
use mintx_io::Reader;
use mintx_kmer::{decode_base, encode_base, reverse_complement_sequence as rc};
use serde_json::{json, Value};
use std::{
    collections::{BTreeMap, HashSet},
    fs,
    io::{Read, Write},
    path::Path,
    process::Command,
};

fn run(dir: &Path, args: &[&str], success: bool) -> String {
    let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap();
    let log = String::from_utf8(result.stderr).unwrap();
    assert_eq!(result.status.success(), success, "{args:?}\n{log}");
    assert!(!log.contains("panicked"), "{log}");
    log
}

fn read(dir: &Path, name: &str) -> Vec<u8> {
    let mut bytes = Vec::new();
    mintx_io::open_text(&dir.join(name))
        .unwrap()
        .read_to_end(&mut bytes)
        .unwrap();
    bytes
}

fn records(dir: &Path, name: &str) -> Vec<Vec<u8>> {
    let mut input = Reader::from_path(&dir.join(name)).unwrap();
    let mut result = Vec::new();
    while let Some(r) = input.next_record().unwrap() {
        result.push(r.seq);
    }
    result
}

fn phase_line(log: &str) -> &str {
    let mut lines = log.lines().filter(|s| s.starts_with("mintx phase: "));
    let line = lines.next().unwrap();
    assert!(lines.next().is_none());
    line
}

fn count(log: &str, field: &str) -> usize {
    phase_line(log)
        .split_whitespace()
        .filter_map(|s| s.split_once('='))
        .find(|(k, _)| *k == field)
        .unwrap()
        .1
        .parse()
        .unwrap()
}

fn truth(d: &Path, paired: bool) -> Vec<[Vec<u8>; 2]> {
    let mut seed = 9045u32;
    let mut next = || {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        seed as usize
    };
    let mut sources = Vec::new();
    let mut catalog = Vec::new();
    let mut weights = Vec::new();
    for i in 0..36 {
        let len = 485 + next() % 220;
        let a: Vec<_> = (0..len)
            .map(|_| decode_base((next() >> 30) as u8))
            .collect();
        let mut b = a.clone();
        let mut pos = 70 + next() % 45;
        while pos < len - 60 {
            b[pos] = decode_base(encode_base(a[pos]).unwrap() ^ 2);
            pos += 28 + next() % 45;
        }
        for (j, seq) in [&a, &b].iter().enumerate() {
            writeln!(catalog, ">g{i}_{j}").unwrap();
            catalog.extend_from_slice(seq);
            catalog.push(b'\n');
            let weight = (1 + i % 4) * if j == 0 { 1 + i % 3 } else { 1 };
            writeln!(weights, "g{i}_{j}\t{weight}").unwrap();
        }
        sources.push([a, b]);
    }
    fs::write(d.join("truth.fa"), catalog).unwrap();
    fs::write(d.join("weights.tsv"), weights).unwrap();
    run(
        d,
        &[
            "simulate",
            "-o",
            "reads",
            "--seed",
            "732",
            "--transcript-fasta",
            "truth.fa",
            "--expression-tsv",
            "weights.tsv",
            "--read-len",
            "100",
            "--fragments",
            if paired { "3000" } else { "4800" },
            "--frag-mean",
            if paired { "160" } else { "100" },
            "--error-rate",
            "0.003",
        ],
        true,
    );
    sources
}

// Find the source and orientation from the original assembly alone.
// Accept only placements matching one of the two known bases at every
// position. Test every changed record against that fixed projection.
fn project(before: &[u8], sources: &[[Vec<u8>; 2]]) -> Option<(usize, usize, bool)> {
    for (reverse, seq) in [(false, before.to_vec()), (true, rc(before))] {
        for (gene, [a, b]) in sources.iter().enumerate() {
            if a.len() < seq.len() {
                continue;
            }
            for start in 0..=a.len() - seq.len() {
                if seq
                    .iter()
                    .enumerate()
                    .all(|(i, &base)| base == a[start + i] || base == b[start + i])
                {
                    return Some((gene, start, reverse));
                }
            }
        }
    }
    None
}

fn verify(d: &Path, sources: &[[Vec<u8>; 2]], log: &str, paired: bool) {
    // Every altered 26-mer must have occurred on a single input end.
    let mut observed = HashSet::new();
    for mate in 1..=if paired { 2 } else { 1 } {
        for seq in records(d, &format!("reads_{mate}.fq")) {
            mintx_kmer::for_each_canonical_kmer(&seq, 26, |_, k| {
                observed.insert(k.bits);
            });
        }
    }
    let original = records(d, "on/tx.fa");
    let alternative = records(d, "on/repaired.fa.gz");
    let bytes = read(d, "on/repaired.fa.gz");
    let headers: Vec<_> = std::str::from_utf8(&bytes)
        .unwrap()
        .lines()
        .filter(|s| s.starts_with('>'))
        .collect();
    assert_eq!(headers.len(), original.len());
    assert_eq!(alternative.len(), original.len());
    let mut switches = [0; 2];
    let mut pairs = 0;
    let mut intact = [HashSet::new(), HashSet::new()];
    let (mut edits, mut changes) = (0, 0);
    for (i, (before, after)) in original.iter().zip(&alternative).enumerate() {
        assert_eq!(
            headers[i],
            format!(">tx{}.phased len={}", i + 1, before.len())
        );
        assert_eq!(before.len(), after.len());
        if before != after {
            mintx_kmer::for_each_canonical_kmer(after, 26, |j, k| {
                if before[j..j + 26] != after[j..j + 26] {
                    assert!(observed.contains(&k.bits));
                }
            });
            changes += 1;
            edits += before.iter().zip(after).filter(|(x, y)| x != y).count();
            let rev = rc(after);
            assert!(!alternative
                .iter()
                .enumerate()
                .any(|(j, s)| j != i && (s == after || s == &rev)));
        }
        let Some((gene, start, reverse)) = project(before, sources) else {
            assert_eq!(before, after);
            continue;
        };
        let [a, b] = &sources[gene];
        for (side, seq) in [before, after].into_iter().enumerate() {
            let seq = if reverse { rc(seq) } else { seq.clone() };
            let mut markers = Vec::new();
            for (k, &base) in seq.iter().enumerate() {
                let (x, y) = (a[start + k], b[start + k]);
                assert!(base == x || base == y);
                if x != y {
                    markers.push(usize::from(base == y));
                }
            }
            if side == 0 {
                pairs += markers.len().saturating_sub(1);
            }
            let discordant = markers.windows(2).filter(|v| v[0] != v[1]).count();
            switches[side] += discordant;
            if discordant == 0 && seq.len() * 10 >= 9 * a.len() && !markers.is_empty() {
                intact[side].insert((gene, markers[0]));
            }
            if side == 0 && discordant == 0 {
                assert_eq!(before, after);
            }
        }
    }
    assert_eq!(changes, count(log, "changed"));
    assert_eq!(edits, count(log, "substitutions"));
    assert!(edits >= changes && changes > 0 && changes < original.len());
    assert!(count(log, "eligible_sites") > 0 && count(log, "eligible_links") > 0);
    assert!(count(log, "repaired") >= changes);
    assert!(
        pairs >= 100 && switches[1] < switches[0],
        "{pairs} {switches:?}"
    );
    assert!(
        intact[1].is_superset(&intact[0]) && intact[1].len() > intact[0].len(),
        "{intact:?}"
    );
}

fn matches_products(d: &Path) {
    let stable = |p: &Path| {
        let bytes = fs::read(p).unwrap();
        if !p.ends_with("tx.report.tsv") {
            return bytes;
        }
        bytes
            .split_inclusive(|&b| b == b'\n')
            .filter(|row| !row.split(|&b| b == b'\t').next().unwrap().ends_with(b"_ms"))
            .flatten()
            .copied()
            .collect()
    };
    let files = fs::read_dir(d.join("base"))
        .unwrap()
        .map(|e| e.unwrap().file_name())
        .collect::<Vec<_>>();
    assert_eq!(files.len(), 10);
    assert_eq!(fs::read_dir(d.join("on")).unwrap().count(), files.len() + 1);
    for name in files {
        assert_eq!(
            stable(&d.join("base").join(&name)),
            stable(&d.join("on").join(&name)),
            "{name:?}"
        );
    }
}

#[test]
fn actual_assembly_improves_known_phase_without_changing_any_existing_product() {
    for paired in [false, true] {
        let dir = tempfile::tempdir().unwrap();
        let d = dir.path();
        let sources = truth(d, paired);
        let mut common = vec!["assemble", "-1", "reads_1.fq", "-t", "1"];
        if paired {
            common.extend(["-2", "reads_2.fq"]);
        }
        let mut base = common.clone();
        base.extend([
            "-o",
            "base/tx.fa",
            "--gfa",
            "base/graph.gfa",
            "--filtered",
            "base/filtered.fa",
            "--profile-out",
            "base/raw.json",
        ]);
        assert!(!run(d, &base, true).contains("mintx phase:"));
        let mut on = common.clone();
        on.extend([
            "-o",
            "on/tx.fa",
            "--gfa",
            "on/graph.gfa",
            "--filtered",
            "on/filtered.fa",
            "--profile-out",
            "on/raw.json",
            "--phased-out",
            "on/repaired.fa.gz",
        ]);
        let log = run(d, &on, true);
        matches_products(d);
        verify(d, &sources, &log, paired);
        // Check the exact same outputs with workers and with the streaming
        // fallback under an explicit RSS budget, including gzip bytes.
        for (threads, extra) in [("4", &[][..]), ("2", &["--max-memory", "512M"][..])] {
            let mut cmd = common.clone();
            let option = cmd.iter().position(|&s| s == "-t").unwrap();
            cmd[option + 1] = threads;
            cmd.extend([
                "-o",
                "parallel.fa",
                "--no-default-outputs",
                "--phased-out",
                "parallel.fa.gz",
                "--profile-out",
                "parallel.json",
            ]);
            cmd.extend_from_slice(extra);
            assert_eq!(phase_line(&run(d, &cmd, true)), phase_line(&log));
            for (a, b) in [
                ("parallel.fa", "on/tx.fa"),
                ("parallel.fa.gz", "on/repaired.fa.gz"),
                ("parallel.json", "on/raw.json"),
            ] {
                assert!(
                    fs::read(d.join(a)).unwrap() == fs::read(d.join(b)).unwrap(),
                    "{a}"
                );
            }
        }
        let profile: Value = serde_json::from_slice(&read(d, "on/raw.json")).unwrap();
        assert_eq!(profile["schema"], 1);
        assert_eq!(
            profile["evidence"]["spectrum_fit"]["fits"]
                .as_array()
                .unwrap()
                .len(),
            2
        );
        // Profile settings and the presence of optional outputs do not
        // condition the derived sequences.
        common.extend([
            "-o",
            "alone.fa.gz",
            "--no-default-outputs",
            "--phased-out",
            "other.fa",
        ]);
        assert_eq!(phase_line(&run(d, &common, true)), phase_line(&log));
        assert_eq!(read(d, "other.fa"), read(d, "on/repaired.fa.gz"));
        common.extend([
            "--profile-out",
            "tiny.json",
            "--profile-max-fragments",
            "2",
            "--profile-ploidy",
            "6",
            "--profile-individuals",
            "3",
        ]);
        assert_eq!(phase_line(&run(d, &common, true)), phase_line(&log));
        assert_eq!(read(d, "other.fa"), read(d, "on/repaired.fa.gz"));
        assert_eq!(read(d, "alone.fa.gz"), read(d, "base/tx.fa"));
    }
}

// Overlapping inward-facing mates with a genuine minor haplotype. The
// interleaved stream and the two-file library have identical fragments.
fn paired(d: &Path) {
    let mut seed = 193u32;
    let bases: Vec<_> = (0..480)
        .map(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            decode_base((seed >> 30) as u8)
        })
        .collect();
    let (mut left, mut right, mut both) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..=320 {
        let mut insert = bases[i..i + 160].to_vec();
        if i % 4 == 0 {
            for pos in [153, 201, 254] {
                if (i..i + 160).contains(&pos) {
                    let c = &mut insert[pos - i];
                    *c = decode_base(encode_base(*c).unwrap() ^ 2);
                }
            }
        }
        for (j, seq) in [insert[..100].to_vec(), rc(&insert[60..])]
            .iter()
            .enumerate()
        {
            let mut row = Vec::new();
            writeln!(row, "@r{i}/{}", j + 1).unwrap();
            row.extend_from_slice(seq);
            row.extend_from_slice(b"\n+\n");
            row.extend_from_slice(&[b'I'; 100]);
            row.push(b'\n');
            both.extend_from_slice(&row);
            if j == 0 {
                left.extend(row);
            } else {
                right.extend(row);
            }
        }
    }
    fs::write(d.join("a.fq"), left).unwrap();
    fs::write(d.join("b.fq"), right).unwrap();
    mintx_io::output::atomic(&d.join("both.fq.gz"), |out| Ok(out.write_all(&both)?)).unwrap();
    let manifest = json!({"sample":"s","library":"leaf","taxid":3702,"layout":"PE","library_type":"bulk-rna",
        "runs":[{"id":"lane","left":"a.fq","right":"b.fq"}]});
    fs::write(d.join("sample.json"), manifest.to_string()).unwrap();
}

#[test]
fn masked_tail_scores_only_change_the_raw_phred_metric_across_replay_modes() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    paired(d);
    let set_tail = |score: u8| {
        for name in ["a.fq", "b.fq"] {
            let mut data = read(d, name);
            for quality in data.split_mut(|&c| c == b'\n').skip(3).step_by(4) {
                quality[98..].fill(33 + score);
            }
            fs::write(d.join(name), data).unwrap();
        }
    };
    let assemble = |extra: &[&str]| {
        let mut args = vec![
            "assemble",
            "-1",
            "a.fq",
            "-2",
            "b.fq",
            "-t",
            "1",
            "-o",
            "main.fa",
            "--no-default-outputs",
        ];
        args.extend_from_slice(extra);
        run(d, &args, true)
    };
    let phase = |extra: &[&str]| {
        let log = assemble(&[&["--phased-out", "alt.fa"][..], extra].concat());
        (
            phase_line(&log).to_owned(),
            read(d, "main.fa"),
            read(d, "alt.fa"),
        )
    };
    let profile = ["--profile-out", "raw.json"];
    let report = |score: f64| {
        let mut doc: Value = serde_json::from_slice(&read(d, "raw.json")).unwrap();
        let metrics = doc["metrics"].as_object_mut().unwrap();
        let raw = metrics.remove("phred_expected_error").unwrap();
        let expected = (98. * 1e-4 + 2. * 10f64.powf(-score / 10.)) / 100.;
        assert!((raw["value"].as_f64().unwrap() - expected).abs() < 1e-12);
        assert_eq!(raw["denominator"], 321 * 200);
        let kept = &metrics["phred_expected_error_q20"];
        assert_eq!(kept["denominator"], 321 * 196);
        assert!((kept["value"].as_f64().unwrap() - 1e-4).abs() < 1e-12);
        doc
    };
    set_tail(19);
    let expected = phase(&profile);
    assert!(!expected.1.is_empty() && !expected.2.is_empty());
    assert!(expected.0.contains(" error_proxy=0.000100 "));
    let other = report(19.);
    set_tail(2);
    assert_eq!(phase(&profile), expected);
    assert_eq!(report(2.), other);
    assert_eq!(phase(&[]), expected);
    assert_eq!(
        phase(&[
            "--profile-out",
            "known.json",
            "--profile-individuals",
            "1",
            "--profile-ploidy",
            "2",
            "--profile-strand",
            "sense"
        ]),
        expected
    );
    assert_eq!(
        phase(&["--profile-out", "tiny.json", "--profile-max-fragments", "2"]),
        expected
    );
    let tiny: Value = serde_json::from_slice(&read(d, "tiny.json")).unwrap();
    assert_eq!(
        tiny["metrics"]["phred_expected_error_q20"]["denominator"],
        392
    );
    assert!(!assemble(&[]).contains("mintx phase:"));
    assert_eq!(read(d, "main.fa"), expected.1);
}

#[test]
fn separate_interleaved_and_whole_fragment_prefixes_use_assembly_limits() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    paired(d);
    let common = [
        "assemble",
        "--no-default-outputs",
        "-o",
        "orig.fa",
        "-t",
        "1",
        "--phased-out",
        "derived.fa",
    ];
    let invoke = |extra: &[&str]| run(d, &[&common[..], extra].concat(), true);
    let log = invoke(&["-1", "a.fq", "-2", "b.fq", "--max-memory", "512M"]);
    assert_eq!(count(&log, "fragments"), 321);
    let expected = read(d, "derived.fa");
    assert!(!expected.is_empty());
    let log = invoke(&[
        "-i",
        "both.fq.gz",
        "--interleaved",
        "--max-reads",
        "1",
        "--assembly-max-reads",
        "unlimited",
    ]);
    assert_eq!(count(&log, "fragments"), 321);
    assert_eq!(read(d, "derived.fa"), expected);
    let log = invoke(&["-1", "a.fq", "-2", "b.fq", "--max-reads", "31"]);
    assert_eq!(count(&log, "fragments"), 15);
    assert_eq!(count(&log, "bases"), 3000);
    let prefix = read(d, "derived.fa");
    let log = invoke(&[
        "-i",
        "both.fq.gz",
        "--interleaved",
        "--assembly-max-bases",
        "3099",
        "--max-reads",
        "1000",
    ]);
    assert_eq!(count(&log, "fragments"), 15);
    assert_eq!(read(d, "derived.fa"), prefix);
    let log = invoke(&[
        "-i",
        "a.fq",
        "--max-bases",
        "2500",
        "--assembly-max-reads",
        "80",
        "--quant-out",
        "q.tsv",
        "--quant-max-reads",
        "20",
        "--min-len",
        "2000",
    ]);
    assert_eq!(count(&log, "fragments"), 80);
    assert!(read(d, "derived.fa").is_empty());
}

#[test]
fn invalid_requests_fail_early_and_failed_replays_preserve_the_destination() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    paired(d);
    let input = read(d, "a.fq");
    fs::hard_link(d.join("a.fq"), d.join("alias")).unwrap();
    for args in [
        vec!["-i", "a.fq", "--phased-out", "alias"],
        vec!["-i", "a.fq", "--phased-out", "tx.fa"],
        vec!["-i", "a.fq", "--phased-out", "tx.quant.tsv"],
        vec![
            "-i",
            "a.fq",
            "--phased-out",
            "collision",
            "--profile-out",
            "collision",
        ],
        vec!["-i", "a.fq", "--phased-out", "graph", "--gfa", "graph"],
        vec!["-i", "a.fq", "--phased-out", "-"],
        vec!["-i", "-", "--phased-out", "bad"],
        vec!["-i", "data.bam", "--phased-out", "bad"],
        vec!["--long", "a.fq", "--phased-out", "bad"],
        vec!["--long", "a.fq", "-i", "b.fq", "--phased-out", "bad"],
        vec!["-i", "a.fq", "--max-memory", "8M", "--phased-out", "bad"],
    ] {
        let mut command = vec!["assemble", "-o", "tx.fa", "-t", "1"];
        command.extend(args);
        let log = run(d, &command, false);
        assert!(log.contains("phased-out"), "{command:?} {log}");
        assert!(!d.join("tx.fa").exists() && !d.join("bad").exists());
    }
    assert_eq!(read(d, "a.fq"), input);
    fs::write(d.join("sentinel"), b"previous").unwrap();
    let log = run(
        d,
        &[
            "assemble",
            "-1",
            "b.fq",
            "-2",
            "a.fq",
            "-o",
            "late.fa",
            "--no-default-outputs",
            "-t",
            "1",
            "--phased-out",
            "sentinel",
        ],
        false,
    );
    assert!(log.contains("mate"), "{log}");
    assert_eq!(read(d, "sentinel"), b"previous");
}

fn snapshot(root: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut tree = BTreeMap::new();
    for entry in fs::read_dir(root).unwrap() {
        let entry = entry.unwrap();
        let name = entry.file_name().into_string().unwrap();
        if entry.path().is_dir() {
            for (file, bytes) in snapshot(&entry.path()) {
                tree.insert(format!("{name}/{file}"), bytes);
            }
        } else {
            tree.insert(name, fs::read(entry.path()).unwrap());
        }
    }
    tree
}

#[test]
fn sample_derivation_is_external_and_resume_is_match_only() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    paired(d);
    let sample = |args: &[&str], success| {
        let mut cmd = vec![
            "sample",
            "--manifest",
            "sample.json",
            "-o",
            "run",
            "--organism",
            "eukaryote",
            "--genetic-code",
            "1",
            "-t",
            "1",
            "--gzip",
        ];
        cmd.extend_from_slice(args);
        run(d, &cmd, success)
    };
    for path in ["a.fq", "sample.json", "run/hidden", "new/missing.fa"] {
        assert!(sample(&["--phased-out", path], false).contains("phased-out"));
        assert!(!d.join("run").exists());
    }
    assert!(
        sample(&["--phased-out", "side", "--profile-out", "side"], false).contains("phased-out")
    );
    sample(&[], true);
    let original = snapshot(&d.join("run"));
    for _ in 0..2 {
        let log = sample(
            &[
                "--resume",
                "--phased-out",
                "derived.fa.gz",
                "--profile-out",
                "side.json",
            ],
            true,
        );
        assert!(log.contains("verified assembly") && !log.contains("running "));
        assert_eq!(count(&log, "fragments"), 321);
        assert_eq!(snapshot(&d.join("run")), original);
    }
    assert_eq!(
        records(d, "derived.fa.gz").len(),
        records(d, "run/assembly/full.fa.gz").len()
    );
    fs::write(d.join("other.fa"), b"previous").unwrap();
    let log = sample(
        &[
            "--resume",
            "--phased-out",
            "other.fa",
            "--profile-out",
            "new.json",
        ],
        false,
    );
    assert!(log.contains("existing --phased-out differs"), "{log}");
    assert!(!d.join("new.json").exists());
    assert_eq!(read(d, "other.fa"), b"previous");
    sample(&["--resume"], true);
    assert_eq!(snapshot(&d.join("run")), original);
    fs::write(d.join("run/summary.json"), b"{}").unwrap();
    assert!(
        sample(&["--resume", "--phased-out", "untrusted.fa"], false).contains("damaged summary")
    );
    assert!(!d.join("untrusted.fa").exists());
}

#[test]
fn parallel_sample_crosses_runs_and_checks_the_same_sidecar_on_resume() {
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    paired(d);
    let mut manifest: Value = serde_json::from_slice(&read(d, "sample.json")).unwrap();
    manifest["runs"].as_array_mut().unwrap().push(json!({
        "id": "other", "left": "both.fq.gz", "interleaved": true
    }));
    fs::write(d.join("sample.json"), manifest.to_string()).unwrap();
    let mut args = vec![
        "sample",
        "--manifest",
        "sample.json",
        "-o",
        "run",
        "--organism",
        "eukaryote",
        "--genetic-code",
        "1",
        "-t",
        "4",
        "--phased-out",
        "derived.fa.gz",
    ];
    let initial = run(d, &args, true);
    assert_eq!(count(&initial, "fragments"), 642);
    assert!(count(&initial, "placed") > 512);
    assert!(count(&initial, "candidates") > 0);
    let sealed = snapshot(&d.join("run"));
    let derived = fs::read(d.join("derived.fa.gz")).unwrap();
    args.extend(["--resume", "--profile-out", "profile.json"]);
    let resumed = run(d, &args, true);
    assert_eq!(phase_line(&resumed), phase_line(&initial));
    assert!(resumed.contains("verified assembly") && !resumed.contains("running "));
    assert_eq!(fs::read(d.join("derived.fa.gz")).unwrap(), derived);
    assert_eq!(snapshot(&d.join("run")), sealed);
}

#[test]
fn phase_selection_picks_an_existing_haplotype_and_updates_group_products() {
    let root = tempfile::tempdir().unwrap();
    let d = root.path();
    let mut state = 1u64;
    let mut draw = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize
    };
    let a: Vec<_> = (0..1000).map(|_| b"ACGT"[draw() % 4]).collect();
    let mut b = a.clone();
    for i in [53, 306, 406, 420, 468, 536, 635, 687, 747, 950] {
        b[i] = decode_base((encode_base(a[i]).unwrap() + 1) % 4);
    }
    let mut mates = [Vec::new(), Vec::new()];
    for i in 0..280 {
        let hap = [&a, &b][draw() % 2];
        let span = 160 + draw() % 131;
        let start = draw() % (1001 - span);
        let end = start + span;
        for (side, bases) in [hap[start..start + 100].to_vec(), rc(&hap[end - 100..end])]
            .iter()
            .enumerate()
        {
            writeln!(mates[side], ">r{i}/{}", side + 1).unwrap();
            mates[side].extend_from_slice(bases);
            mates[side].push(b'\n');
        }
    }
    fs::write(d.join("r1"), &mates[0]).unwrap();
    fs::write(d.join("r2"), &mates[1]).unwrap();
    for (prefix, mode, threads, storage) in [
        ("orig", "standard", "1", "memory"),
        ("light", "phase", "1", "memory"),
        ("repeat", "phase", "3", "disk"),
    ] {
        let log = run(
            d,
            &[
                "assemble",
                "-1",
                "r1",
                "-2",
                "r2",
                "-o",
                &format!("{prefix}.fa"),
                "--gfa",
                &format!("{prefix}.gfa"),
                "--representative-selection",
                mode,
                "-t",
                threads,
                "--fragment-storage",
                storage,
            ],
            true,
        );
        assert!(!log.contains("mintx phase:"));
    }
    for suffix in ["fa", "gfa", "quant.tsv", "component-confidence.tsv"] {
        assert_eq!(
            read(d, &format!("orig.{suffix}")),
            read(d, &format!("light.{suffix}"))
        );
    }
    for suffix in [
        "representatives.fa",
        "representative-map.tsv",
        "representative-quant.tsv",
    ] {
        assert_eq!(
            read(d, &format!("repeat.{suffix}")),
            read(d, &format!("light.{suffix}"))
        );
    }
    let original = records(d, "orig.representatives.fa");
    let selected = records(d, "light.representatives.fa");
    let matches_haplotype = |s: &[u8]| {
        [&a, &b]
            .iter()
            .any(|hap| hap.windows(s.len()).any(|part| part == s || part == rc(s)))
    };
    assert_eq!((original.len(), selected.len()), (1, 1));
    assert!(!matches_haplotype(&original[0]));
    assert!(matches_haplotype(&selected[0]));
    let full = records(d, "orig.fa");
    assert_eq!(full.len(), 3);
    assert_eq!(selected[0], full[1]);
    let map = String::from_utf8(read(d, "light.representative-map.tsv")).unwrap();
    assert_eq!(
        map.lines()
            .skip(1)
            .map(|r| r.split('\t').nth(1).unwrap())
            .collect::<Vec<_>>(),
        ["tx2"; 3]
    );
    let totals = String::from_utf8(read(d, "light.representative-quant.tsv")).unwrap();
    assert_eq!(totals.lines().count(), 2);
    assert!(totals
        .lines()
        .nth(1)
        .unwrap()
        .starts_with("tx2\t997\t3\t280.000000\t1000000.000000\t"));
}

#[test]
fn phase_selection_rejects_incompatible_modes_before_writing() {
    let root = tempfile::tempdir().unwrap();
    let d = root.path();
    fs::write(d.join("reads"), ">x\nACGT\n").unwrap();
    for (extra, expected) in [
        (
            ["--representative-grouping", "distinct"],
            "standard grouping",
        ),
        (["--long", "reads"], "short reads only"),
        (["--organism", "prokaryote"], "short reads only"),
    ] {
        let log = run(
            d,
            &[
                "assemble",
                "-i",
                "reads",
                "-o",
                "out.fa",
                "--representative-selection",
                "phase",
                extra[0],
                extra[1],
            ],
            false,
        );
        assert!(log.contains(expected), "{log}");
    }
    let log = run(
        d,
        &[
            "assemble",
            "-i",
            "reads",
            "-o",
            "out.fa",
            "--no-default-outputs",
            "--representative-selection",
            "phase",
        ],
        false,
    );
    assert!(log.contains("--representatives"), "{log}");
    assert_eq!(fs::read_dir(d).unwrap().count(), 1);
}
