use flate2::read::GzDecoder;
use mintx_kmer::reverse_complement_sequence;
use std::fmt::Write;
use std::fs;
use std::io::Read;
use std::path::Path;
use std::process::{Command, Output};

fn run(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn check(dir: &Path, args: &[&str]) -> Output {
    let result = run(dir, args);
    assert!(
        result.status.success(),
        "{args:?} {}",
        String::from_utf8_lossy(&result.stderr)
    );
    result
}

fn table(dir: &Path, path: &str) -> String {
    let bytes = fs::read(dir.join(path)).unwrap();
    if path.ends_with(".gz") {
        let mut text = String::new();
        GzDecoder::new(&bytes[..])
            .read_to_string(&mut text)
            .unwrap();
        text
    } else {
        String::from_utf8(bytes).unwrap()
    }
}

fn quant(dir: &Path, reads: &str, args: &[&str]) -> String {
    quant_with_stderr(dir, reads, args).0
}

fn quant_with_stderr(dir: &Path, reads: &str, args: &[&str]) -> (String, String) {
    let mut command = vec![
        "quant",
        "--transcripts",
        "cat.fa",
        "-1",
        reads,
        "-o",
        "fit.tsv",
    ];
    command.extend_from_slice(args);
    let result = check(dir, &command);
    (
        table(dir, "fit.tsv"),
        String::from_utf8(result.stderr).unwrap(),
    )
}

fn numbers(text: &str, col: usize) -> Vec<f64> {
    text.lines()
        .skip(1)
        .map(|l| l.split('\t').nth(col).unwrap().parse().unwrap())
        .collect()
}

fn dna(mut seed: u64, gc: u64, len: usize) -> String {
    (0..len)
        .map(|_| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let bases = if (seed >> 32) % 100 < gc {
                b"GC"
            } else {
                b"AT"
            };
            bases[(seed >> 63) as usize] as char
        })
        .collect()
}

fn reverse(seq: &str) -> String {
    String::from_utf8(reverse_complement_sequence(seq.as_bytes())).unwrap()
}

fn mutate(seq: &str, positions: &[usize]) -> String {
    let mut bytes = seq.as_bytes().to_vec();
    for &i in positions {
        bytes[i] = if bytes[i] == b'A' { b'T' } else { b'A' };
    }
    String::from_utf8(bytes).unwrap()
}

fn quality(len: usize, low: &[usize]) -> String {
    let mut q = vec![b'I'; len];
    for &i in low {
        q[i] = b'#';
    }
    String::from_utf8(q).unwrap()
}

#[test]
fn relative_tpm_recovers_start_and_gc_bias_without_flattening_expression() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    // Targets have different composition. The middle one includes windows
    // on both sides of the GC threshold. Store it on the opposite strand.
    let targets = [dna(19, 30, 800), dna(7, 50, 800), dna(41, 70, 800)];
    fs::write(
        d.join("cat.fa"),
        format!(
            ">a\n{}\n>b\n{}\n>c\n{}\n",
            targets[0],
            reverse(&targets[1]),
            targets[2]
        ),
    )
    .unwrap();
    for (seq, gc, paired) in [
        (true, false, false),
        (false, true, true),
        (true, true, true),
        (false, false, false),
    ] {
        let span = if paired { 185 } else { 90 };
        let truth = if seq || gc { [1, 1, 1] } else { [7, 2, 1] };
        let mut reads = String::new();
        for (i, t) in targets.iter().enumerate() {
            for start in 0..=t.len() - span {
                let window = &t[start..start + span];
                let mut copies = truth[i];
                if seq && window.starts_with('G') {
                    copies *= 7;
                }
                if gc && window.bytes().filter(|x| matches!(x, b'G' | b'C')).count() * 2 >= span {
                    copies *= 5;
                }
                let fragment = if paired {
                    format!(
                        ">f/1\n{}\n>f/2\n{}\n",
                        &window[..70],
                        reverse(&window[span - 70..])
                    )
                } else {
                    format!(">f\n{window}\n")
                };
                reads.push_str(&fragment.repeat(copies));
            }
        }
        fs::write(d.join("reads.fa"), reads).unwrap();
        let flags = if paired { &["--interleaved"][..] } else { &[] };
        let plain = quant(d, "reads.fa", &[flags, &["--no-bias"]].concat());
        let (auto, stderr) = quant_with_stderr(d, "reads.fa", flags);
        assert_eq!(
            auto.lines().next(),
            Some(
                "Name\tLength\tEffectiveLength\tTPM\tNumReads\tUniqueFragments\tAmbiguousFragments"
            )
        );
        assert!(!stderr.contains("warning"), "{stderr}");
        let both = quant(
            d,
            "reads.fa",
            &[flags, &["--seq-bias", "--gc-bias", "-t", "1"]].concat(),
        );
        assert_eq!(auto, both);
        let corrected = match (seq, gc) {
            (true, false) => quant(d, "reads.fa", &[flags, &["--seq-bias"]].concat()),
            (false, true) => quant(d, "reads.fa", &[flags, &["--gc-bias"]].concat()),
            _ => both,
        };
        let error = |fit: &str| {
            numbers(fit, 3)
                .iter()
                .zip(truth)
                .map(|(tpm, n)| (tpm / 1e6 - n as f64 / truth.iter().sum::<usize>() as f64).abs())
                .sum::<f64>()
        };
        assert_eq!(numbers(&plain, 4), numbers(&corrected, 4));
        assert_eq!(numbers(&plain, 4), numbers(&auto, 4));
        if seq || gc {
            for fit in [&corrected, &auto] {
                assert!(
                    error(&plain) > 0.08 && error(fit) < error(&plain) * 0.55,
                    "seq={seq} gc={gc}\n{plain}{fit}{stderr}"
                );
            }
        } else {
            assert!(error(&corrected) < 0.03, "{corrected}");
            assert_eq!(auto, plain);
        }
    }
}

#[test]
fn abundant_transcripts_alone_do_not_establish_a_library_preference() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut catalog = String::new();
    let (mut weak, mut local, mut shared) = (String::new(), String::new(), String::new());
    for i in 0..24 {
        let tx = dna(100 + i, 50, 640);
        writeln!(catalog, ">tx{i}\n{tx}").unwrap();
        // The two deep transcripts have the same strong preferences in
        // both libraries. Only the other transcripts distinguish them.
        let deep = i < 2;
        for start in (0..=550).step_by(if deep { 1 } else { 20 }) {
            let window = &tx[start..start + 90];
            let g = window.starts_with('G');
            let rich = window.bytes().filter(|b| matches!(b, b'G' | b'C')).count() >= 45;
            let copies = (if g { 4 } else { 1 })
                * (if window.ends_with('A') { 4 } else { 1 })
                * (if rich { 3 } else { 1 });
            let record = format!(">r\n{window}\n");
            local.push_str(&record.repeat(if deep { copies } else { 1 }));
            shared.push_str(&record.repeat(copies));
            weak.push_str(&record.repeat(1 + usize::from(g && start % 9 == 0)));
        }
    }
    fs::write(d.join("cat.fa"), catalog).unwrap();
    for (reads, supported) in [(weak, false), (local, false), (shared, true)] {
        fs::write(d.join("reads.fa"), reads).unwrap();
        let plain = quant(d, "reads.fa", &["--no-bias"]);
        let (auto, stderr) = quant_with_stderr(d, "reads.fa", &["-t", "1"]);
        assert!(!stderr.contains("warning"), "{stderr}");
        assert_eq!(
            auto,
            quant(d, "reads.fa", &["--seq-bias", "--gc-bias", "-t", "4"])
        );
        if supported {
            assert!(
                stderr.contains("sequence end 1=active, sequence end 2=active, GC=active"),
                "{stderr}"
            );
            assert_ne!(numbers(&auto, 2), numbers(&plain, 2));
            mintx_v3::quant::quantify(
                &d.join("cat.fa"),
                &d.join("reads.fa"),
                None,
                &d.join("rust.tsv"),
                1,
            )
            .unwrap();
            assert_eq!(plain, table(d, "rust.tsv"));
        } else {
            assert!(
                stderr.contains("sequence end 1=neutral, sequence end 2=neutral, GC=neutral"),
                "{stderr}"
            );
            assert_eq!(auto, plain);
        }
    }
}

#[test]
fn repeated_starts_in_a_gc_rich_coverage_peak_do_not_change_exposure() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut catalog = String::new();
    let mut reads = String::new();
    for (i, copies) in [25, 4, 2].into_iter().enumerate() {
        let tx = dna(10 + i as u64, 30, 640) + &dna(20 + i as u64, 70, 640);
        writeln!(catalog, ">tx{i}\n{tx}").unwrap();
        // Many distinct starts, but only a small part of the GC-rich half
        // is covered. A random read split will reproduce the same peak.
        for start in 960..1120 {
            reads.push_str(&format!(">r\n{}\n", &tx[start..start + 90]).repeat(copies));
        }
    }
    fs::write(d.join("cat.fa"), catalog).unwrap();
    fs::write(d.join("reads.fa"), reads).unwrap();
    let (plain, stderr) = quant_with_stderr(d, "reads.fa", &["--no-bias"]);
    assert!(!stderr.contains("warning"));
    assert_eq!(numbers(&plain, 4), [4000., 640., 320.]);
    for flags in [
        &["--gc-bias"][..],
        &["--seq-bias"],
        &["--seq-bias", "--gc-bias"],
        &[],
    ] {
        let (fit, stderr) = quant_with_stderr(d, "reads.fa", flags);
        assert_eq!(plain, fit);
        assert!(stderr.contains("uneven regional coverage"), "{stderr}");
        assert!(flags.iter().all(|flag| stderr.contains(flag)), "{stderr}");
    }
}

#[test]
fn shared_exons_do_not_turn_unique_mapping_into_gc_preference() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let shared = dna(13, 30, 600);
    let mut reads = String::new();
    let mut catalog = String::new();
    for i in 0..2 {
        let tx = dna(27 + i, 65, 600) + &shared;
        writeln!(catalog, ">tx{i}\n{tx}").unwrap();
        for start in 0..=tx.len() - 90 {
            writeln!(reads, ">r\n{}", &tx[start..start + 90]).unwrap();
        }
    }
    fs::write(d.join("cat.fa"), catalog).unwrap();
    fs::write(d.join("reads.fa"), reads).unwrap();
    let plain = quant(d, "reads.fa", &["--no-bias"]);
    assert_eq!(plain, quant(d, "reads.fa", &[]));
    assert!(numbers(&plain, 5).iter().all(|&n| n > 500.));
    assert!(numbers(&plain, 6).iter().all(|&n| n > 1000.));
    let (fit, stderr) = quant_with_stderr(d, "reads.fa", &["--gc-bias"]);
    assert_eq!(fit, plain);
    assert!(stderr.contains("too few unambiguous"), "{stderr}");
    assert!(!stderr.contains("--seq-bias"));
    assert!(stderr.contains("sequence end 1=off, sequence end 2=off, GC=neutral"));
}

#[test]
fn partial_fallback_names_only_unsupported_factors_and_keeps_the_first_end() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut reads = String::new();
    let mut catalog = String::new();
    for (seed, gc) in [(19, 30), (7, 50), (41, 70)] {
        let tx = dna(seed, gc, 800);
        writeln!(catalog, ">tx{seed}\n{tx}").unwrap();
        for start in 0..=tx.len() - 90 {
            let window = &tx[start..start + 90];
            let copies = if window.starts_with('G') { 7 } else { 1 };
            reads.push_str(&format!(">r\n{window}\n").repeat(copies));
        }
    }
    fs::write(d.join("cat.fa"), catalog).unwrap();
    fs::write(d.join("reads.fa"), reads).unwrap();
    let plain = quant(d, "reads.fa", &["--no-bias"]);
    let (fit, stderr) = quant_with_stderr(d, "reads.fa", &["--seq-bias", "--gc-bias", "-t", "4"]);
    assert!(stderr.contains("insufficient evidence"), "{stderr}");
    assert!(stderr.contains("--seq-bias (second end)") && stderr.contains("--gc-bias"));
    assert!(!stderr.contains("first end"));
    let (seq_only, stderr) = quant_with_stderr(d, "reads.fa", &["--seq-bias", "-t", "1"]);
    assert_eq!(fit, seq_only);
    assert!(stderr.contains("sequence end 1=active, sequence end 2=neutral, GC=off"));
    let (auto, stderr) = quant_with_stderr(d, "reads.fa", &[]);
    assert_eq!(fit, auto);
    assert!(stderr.contains("sequence end 1=active, sequence end 2=neutral, GC=neutral"));
    assert!(!stderr.contains("warning"), "{stderr}");
    assert_ne!(numbers(&plain, 2), numbers(&fit, 2));
    assert!(numbers(&fit, 3)
        .iter()
        .all(|t| (t / 1e6 - 1. / 3.).abs() < 0.02));
}

#[test]
fn phred_distinguishes_ties_and_can_favor_two_low_confidence_errors() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let read = dna(132, 50, 100);
    for errors in [&[11][..], &[11, 15][..]] {
        let a = mutate(&read, errors);
        let b = reverse(&mutate(&read, &[84]));
        fs::write(d.join("cat.fa"), format!(">a\n{a}\n>b\n{b}\n")).unwrap();
        fs::write(d.join("reads.fa"), format!(">r\n{read}\n")).unwrap();
        let baseline = quant(d, "reads.fa", &["--no-bias"]);
        assert_eq!(baseline, quant(d, "reads.fa", &[]));
        assert_eq!(
            baseline,
            quant(
                d,
                "reads.fa",
                &["--quality-aware", "--seq-bias", "--gc-bias"]
            )
        );
        let ordinary = numbers(&baseline, 4);
        assert_eq!(ordinary[0], if errors.len() == 1 { 0.5 } else { 0. });
        for (low, expected) in [(errors, 0), (&[84][..], 1)] {
            let mut q = quality(100, low);
            q.replace_range(96.., "5555");
            fs::write(
                d.join("reads.fq"),
                format!("@r\n{read}AAAAAAA\n+\n{q}!!!!!!!\n"),
            )
            .unwrap();
            let fit = quant(d, "reads.fq", &["--quality-aware", "--trim-quality"]);
            assert!(numbers(&fit, 4)[expected] > 0.999, "{fit}");
            assert_eq!(
                fit,
                quant(
                    d,
                    "reads.fq",
                    &["--quality-aware", "--trim-quality", "--no-bias"]
                )
            );
        }
    }
}

#[test]
fn bootstrap_em_resolves_slow_draws_without_changing_the_point_fit() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    // Near-equal effective lengths. Draws with one unique fragment for
    // the longest target are slow to separate from the shortest one.
    let shared = dna(18, 50, 100);
    let tails = [dna(19, 50, 300), dna(20, 50, 301), dna(21, 50, 303)];
    let mut catalog = String::new();
    for (i, tail) in tails.iter().enumerate() {
        writeln!(catalog, ">tx{i}\n{shared}{tail}").unwrap();
    }
    fs::write(d.join("cat.fa"), catalog).unwrap();
    let reads =
        format!(">r\n{shared}\n").repeat(99) + &format!(">u\n{}\n", &tails[2][203..]).repeat(2);
    fs::write(d.join("reads.fa"), reads).unwrap();
    let (plain, stderr) = quant_with_stderr(d, "reads.fa", &[]);
    assert!(!stderr.contains("warning"), "{stderr}");
    let (fit, stderr) = quant_with_stderr(
        d,
        "reads.fa",
        &["--bootstraps", "20", "--bootstrap-out", "draws.tsv"],
    );
    assert_eq!(fit, plain);
    assert!(!stderr.contains("warning"), "{stderr}");
    assert_eq!(numbers(&fit, 2), [301., 302., 304.]);
    let draws = table(d, "draws.tsv");
    assert_eq!(draws.lines().count(), 61);
    // Seed zero draws one unique fragment in replicates 5, 8, 14 and 20,
    // and more in all others. tx0 dominates tx1. For u unique fragments,
    // maximizing u log(y) + (101-u) log((101-y)/301 + y/304) puts
    // min(101, 304 u / 3) fragments on tx2, hence all 101 in every draw.
    for (i, x) in numbers(&draws, 2).as_chunks::<3>().0.iter().enumerate() {
        assert!((x.iter().sum::<f64>() - 101.).abs() < 2e-6);
        assert!(
            x[0] >= 0. && x[1] >= 0. && (x[2] - 101.).abs() < 1e-4,
            "replicate {}: {x:?}",
            i + 1
        );
    }
}

#[test]
fn unmerged_pairs_keep_reversed_r2_qualities_across_worker_batches() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let insert = dna(41, 50, 260);
    let (left, right) = (&insert[..90], reverse(&insert[170..]));
    fs::write(
        d.join("cat.fa"),
        format!(
            ">a\n{}\n>b\n{}\n",
            mutate(&insert, &[245]),
            mutate(&insert, &[183])
        ),
    )
    .unwrap();
    let record = format!(
        "@p/1\n{left}\n+\n{}\n@p/2\n{right}\n+\n{}\n",
        quality(90, &[]),
        quality(90, &[14])
    );
    fs::write(d.join("pairs.fq"), record.repeat(2100)).unwrap();
    let flags = ["--interleaved", "--quality-aware", "--max-memory", "128M"];
    let fit = quant(d, "pairs.fq", &[&flags[..], &["-t", "1"]].concat());
    assert_eq!(
        fit,
        quant(d, "pairs.fq", &[&flags[..], &["-t", "4"]].concat())
    );
    assert!(numbers(&fit, 4)[0] > 2099.99, "{fit}");
    assert_eq!(
        numbers(&quant(d, "pairs.fq", &["--interleaved"]), 4),
        [1050., 1050.]
    );
}

#[test]
fn weighted_bootstraps_are_reproducible_and_keep_zeros_and_main_fit() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let read = dna(18, 50, 100);
    fs::write(
        d.join("cat.fa"),
        format!(
            ">a\n{}\n>b\n{}\n>none\nNNNN\n",
            mutate(&read, &[13]),
            mutate(&read, &[85])
        ),
    )
    .unwrap();
    let mut reads = String::new();
    for site in [13, 85, 85, 13, 13, 13, 13, 85] {
        writeln!(reads, "@x\n{read}\n+\n{}", quality(100, &[site])).unwrap();
    }
    reads.push_str("@unassigned\nNNNN\n+\nIIII\n");
    fs::write(d.join("reads.fq"), reads).unwrap();
    let main = quant(d, "reads.fq", &["--quality-aware"]);
    assert!((numbers(&main, 4)[0] - 5.).abs() < 0.01);
    let boot = |seed, threads| {
        assert_eq!(
            main,
            quant(
                d,
                "reads.fq",
                &[
                    "--quality-aware",
                    "--bootstraps",
                    "10",
                    "--bootstrap-out",
                    "draws.gz",
                    "--bootstrap-seed",
                    seed,
                    "-t",
                    threads
                ]
            )
        );
        table(d, "draws.gz")
    };
    let draws = boot("0", "1");
    assert_eq!(draws, boot("0", "4"));
    assert_ne!(draws, boot("18446744073709551615", "4"));
    let mut lines = draws.lines();
    assert_eq!(lines.next(), Some("Replicate\tName\tNumReads\tTPM"));
    let mut varied = false;
    for rep in 1..=10 {
        let (mut count, mut tpm) = (0., 0.);
        for name in ["a", "b", "none"] {
            let row: Vec<_> = lines.next().unwrap().split('\t').collect();
            assert_eq!(row.len(), 4);
            assert_eq!(row[0], rep.to_string());
            assert_eq!(row[1], name);
            let n = row[2].parse::<f64>().unwrap();
            let rate = row[3].parse::<f64>().unwrap();
            if name == "none" {
                assert_eq!((n, rate), (0., 0.));
            }
            if name == "a" {
                varied |= (n - 5.).abs() > 0.9;
            }
            count += n;
            tpm += rate;
        }
        assert!((count - 8.).abs() < 1e-5 && (tpm - 1e6).abs() < 1e-5);
    }
    assert!(varied && lines.next().is_none());
    fs::write(d.join("reads.fa"), ">r\nNNNN\n").unwrap();
    quant(
        d,
        "reads.fa",
        &["--bootstraps", "2", "--bootstrap-out", "zero.tsv"],
    );
    let zero = table(d, "zero.tsv");
    assert_eq!(numbers(&zero, 2), [0.; 6]);
    assert_eq!(numbers(&zero, 3), [0.; 6]);
}

#[test]
fn integrated_fit_replays_with_all_options_and_does_not_change_the_graph() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut reads = String::new();
    for (seed, gc) in [(3, 35), (15, 65)] {
        let tx = dna(seed, gc, 540);
        for start in 0..=440 {
            let r = &tx[start..start + 100];
            let n = if r.starts_with('G') { 8 } else { 2 };
            reads.push_str(&format!("@r\n{r}\n+\n{}\n", "I".repeat(100)).repeat(n));
        }
    }
    fs::write(d.join("reads.fq"), reads).unwrap();
    let assembly = [
        "assemble",
        "--no-default-outputs",
        "-1",
        "reads.fq",
        "-o",
        "cat.fa",
        "--gfa",
        "graph.gfa",
        "--representatives",
        "reps.fa",
        "--representative-map",
        "map.tsv",
        "--correction",
        "off",
    ];
    let result = check(d, &assembly);
    assert!(!String::from_utf8_lossy(&result.stderr).contains("mintx quant:"));
    let catalog = table(d, "cat.fa");
    let graph = table(d, "graph.gfa");
    assert!(catalog.matches('>').count() >= 2);
    let features = [
        "--seq-bias",
        "--gc-bias",
        "--quality-aware",
        "--bootstraps",
        "4",
        "--bootstrap-seed",
        "712",
        "--bootstrap-out",
        "boot.tsv.gz",
        "--trim-quality",
    ];
    check(
        d,
        &[
            &assembly[..],
            &features,
            &[
                "--quant-out",
                "tx.gz",
                "--representative-quant",
                "groups.tsv",
                "--quant-max-reads",
                "2600",
                "-t",
                "4",
            ],
        ]
        .concat(),
    );
    assert_eq!(catalog, table(d, "cat.fa"));
    assert_eq!(graph, table(d, "graph.gfa"));
    let boot = table(d, "boot.tsv.gz");
    let replay = quant(
        d,
        "reads.fq",
        &[
            &features[..],
            &[
                "--representative-map",
                "map.tsv",
                "--representative-quant",
                "replay.tsv",
                "--max-reads",
                "2600",
                "-t",
                "1",
            ],
        ]
        .concat(),
    );
    assert_eq!(replay, table(d, "tx.gz"));
    assert_eq!(table(d, "groups.tsv"), table(d, "replay.tsv"));
    assert_eq!(boot, table(d, "boot.tsv.gz"));
    assert_eq!(boot.lines().count(), 1 + 4 * catalog.matches('>').count());
    let plain = quant(d, "reads.fq", &["--max-reads", "2600", "--no-bias"]);
    assert_ne!(numbers(&plain, 2), numbers(&replay, 2));

    let groups = table(d, "groups.tsv");
    for outputs in [
        &["--quant-out", "auto.tsv"][..],
        &["--representative-quant", "auto.groups"],
        &[
            "--quant-out",
            "auto.tsv",
            "--representative-quant",
            "auto.groups",
        ],
    ] {
        let result = check(
            d,
            &[
                &assembly[..],
                &features[2..],
                &["--quant-max-reads", "2600"],
                outputs,
            ]
            .concat(),
        );
        let stderr = String::from_utf8(result.stderr).unwrap();
        assert!(stderr.contains("sequence end 1=active"), "{stderr}");
        if outputs.contains(&"--quant-out") {
            assert_eq!(replay, table(d, "auto.tsv"));
        }
        if outputs.contains(&"--representative-quant") {
            assert_eq!(groups, table(d, "auto.groups"));
        }
        assert_eq!(boot, table(d, "boot.tsv.gz"));
    }
    check(
        d,
        &[
            &assembly[..],
            &[
                "--quant-max-reads",
                "2600",
                "--quant-out",
                "plain.tsv",
                "--no-bias",
            ],
        ]
        .concat(),
    );
    assert_eq!(plain, table(d, "plain.tsv"));
    assert_eq!(catalog, table(d, "cat.fa"));
    assert_eq!(graph, table(d, "graph.gfa"));
}

#[test]
fn saved_map_orf_boundaries_and_row_order_leave_quant_outputs_unchanged() {
    let fit = |rows: &str| {
        let tmp = tempfile::tempdir().unwrap();
        let d = tmp.path();
        let out = quant_with_saved_map(d, rows);
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        ["fit.tsv", "groups.tsv", "boot.tsv"].map(|name| fs::read(d.join(name)).unwrap())
    };
    assert_eq!(
        fit("anchor\tanchor\t300\t0\nmember\tanchor\t203\t0\n"),
        fit("member\tanchor\t203\t67\nanchor\tanchor\t300\t100\n")
    );
}

#[test]
fn invalid_map_orf_preserves_all_quant_outputs() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let outputs = ["fit.tsv", "groups.tsv", "boot.tsv"];
    for name in outputs {
        fs::write(d.join(name), name).unwrap();
    }
    for (member, anchor, id) in [
        ("68", "100", "member"),
        (&usize::MAX.to_string(), "100", "member"),
        ("-1", "100", "member"),
        ("x", "100", "member"),
        ("67", "101", "anchor"),
    ] {
        let rows = format!("member\tanchor\t203\t{member}\nanchor\tanchor\t300\t{anchor}\n");
        let out = quant_with_saved_map(d, &rows);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains("orf_aa") && err.contains(id),
            "{rows}{err}"
        );
        for name in outputs {
            assert_eq!(table(d, name), name);
        }
    }
}

fn quant_with_saved_map(d: &Path, rows: &str) -> Output {
    let member = dna(36, 50, 203);
    fs::write(
        d.join("cat.fa"),
        format!(">anchor\n{}\n>member\n{member}\n", dna(7, 50, 300)),
    )
    .unwrap();
    fs::write(d.join("reads.fa"), format!(">read\n{}\n", &member[..90])).unwrap();
    fs::write(
        d.join("map.tsv"),
        format!("transcript\trepresentative\tlength\torf_aa\n{rows}"),
    )
    .unwrap();
    run(
        d,
        &[
            "quant",
            "--transcripts",
            "cat.fa",
            "-1",
            "reads.fa",
            "-o",
            "fit.tsv",
            "--representative-map",
            "map.tsv",
            "--representative-quant",
            "groups.tsv",
            "--bootstraps",
            "2",
            "--bootstrap-out",
            "boot.tsv",
        ],
    )
}

#[test]
fn blank_transcript_ids_preserve_previous_quantification() {
    let seq = dna(36, 50, 1000);
    for (command, reads) in [("quant", "-1"), ("long-quant", "--long")] {
        let tmp = tempfile::tempdir().unwrap();
        let d = tmp.path();
        let args = [
            command,
            "--transcripts",
            "cat.fa",
            reads,
            "reads.fa",
            "-o",
            "fit.tsv",
        ];
        fs::write(d.join("reads.fa"), format!(">read\n{seq}\n")).unwrap();
        fs::write(d.join("cat.fa"), format!("> \ttx description\n{seq}\n")).unwrap();
        check(d, &args);
        let previous = table(d, "fit.tsv");
        assert!(previous.lines().nth(1).unwrap().starts_with("tx\t"));

        for header in ["", " \t ", "\u{2003}"] {
            fs::write(d.join("cat.fa"), format!(">{header}\n{seq}\n")).unwrap();
            let result = run(d, &args);
            let stderr = String::from_utf8_lossy(&result.stderr);
            assert!(
                !result.status.success()
                    && stderr.contains("expected nonempty transcript FASTA records"),
                "{command} {header:?}: {stderr}"
            );
            assert_eq!(table(d, "fit.tsv"), previous);
        }
    }
}

#[test]
fn invalid_options_and_aliases_fail_before_publication() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let input = format!(">x\n{}\n", dna(36, 50, 240));
    for name in ["cat.fa", "reads.fa"] {
        fs::write(d.join(name), &input).unwrap();
    }
    fs::hard_link(d.join("reads.fa"), d.join("alias")).unwrap();
    fs::write(d.join("fit.tsv"), "previous").unwrap();
    let cmd = [
        "quant",
        "--transcripts",
        "cat.fa",
        "-1",
        "reads.fa",
        "-o",
        "fit.tsv",
    ];
    for extra in [
        &["--bootstraps", "2"][..],
        &["--bootstrap-out", "out"],
        &["--bootstrap-seed", "1"],
        &["--bootstraps", "0", "--bootstrap-out", "out"],
        &["--bootstraps", "-1", "--bootstrap-out", "out"],
        &[
            "--bootstraps",
            "1",
            "--bootstrap-out",
            "out",
            "--bootstrap-seed",
            "18446744073709551616",
        ],
        &[
            "--bootstraps",
            "1",
            "--bootstrap-out",
            "out",
            "--max-memory",
            "1",
        ],
    ] {
        assert!(
            !run(d, &[&cmd[..], extra].concat()).status.success(),
            "{extra:?}"
        );
    }
    for path in [
        "cat.fa",
        "./reads.fa",
        "alias",
        "fit.tsv",
        "fit.tsv/sub",
        "missing/",
        ".",
        "-",
    ] {
        let args = [&cmd[..], &["--bootstraps", "2", "--bootstrap-out", path]].concat();
        assert!(!run(d, &args).status.success(), "{path}");
    }
    let assembly = [
        "assemble",
        "--no-default-outputs",
        "-1",
        "reads.fa",
        "-o",
        "cat.fa",
        "--report",
        "report",
    ];
    for extra in [
        &["--seq-bias"][..],
        &["--no-bias"],
        &["--quality-aware"],
        &["--gc-bias"],
        &["--bootstraps", "2", "--bootstrap-out", "out"],
    ] {
        let result = run(d, &[&assembly[..], extra].concat());
        assert_eq!(result.status.code(), Some(1), "{extra:?}");
        assert!(String::from_utf8_lossy(&result.stderr)
            .contains("--quant-out or --representative-quant"));
    }
    for limit in ["--quant-max-reads", "--quant-max-bases"] {
        let result = run(d, &[&assembly[..], &[limit, "1"]].concat());
        assert_eq!(result.status.code(), Some(2), "{limit}");
    }
    for positive in ["--seq-bias", "--gc-bias"] {
        for args in [
            [&cmd[..], &["--no-bias", positive]].concat(),
            [
                &assembly[..],
                &["--quant-out", "out", positive, "--no-bias"],
            ]
            .concat(),
        ] {
            let result = run(d, &args);
            let stderr = String::from_utf8(result.stderr).unwrap();
            assert!(
                !result.status.success()
                    && stderr.contains("--no-bias")
                    && stderr.contains(positive),
                "{stderr}"
            );
        }
    }
    for path in [
        "cat.fa", "reads.fa", "alias", "fit.tsv", "report", "reps.fa", "map", "groups",
    ] {
        let args = [
            &assembly[..],
            &[
                "--quant-out",
                "fit.tsv",
                "--representatives",
                "reps.fa",
                "--representative-map",
                "map",
                "--representative-quant",
                "groups",
                "--bootstraps",
                "1",
                "--bootstrap-out",
                path,
            ],
        ]
        .concat();
        let result = run(d, &args);
        assert!(
            !result.status.success() && String::from_utf8_lossy(&result.stderr).contains("aliases"),
            "{path}: {result:?}"
        );
    }
    assert_eq!(table(d, "cat.fa"), input);
    assert_eq!(table(d, "reads.fa"), input);
    assert_eq!(table(d, "fit.tsv"), "previous");
    assert!(!d.join("out").exists() && !d.join("report").exists());
}

#[test]
fn overlap_consensus_preserves_terminal_qualities_and_missing_mate_fallback() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let insert = dna(28, 54, 140);
    fs::write(
        d.join("cat.fa"),
        format!(
            ">a\n{}\n>b\n{}\n",
            mutate(&insert, &[7]),
            mutate(&insert, &[131])
        ),
    )
    .unwrap();
    let r2 = reverse(&insert[50..]);
    fs::write(
        d.join("left.fq"),
        format!("@p/1\n{}\n+\n{}\n", &insert[..90], quality(90, &[7])),
    )
    .unwrap();
    fs::write(
        d.join("right.fq"),
        format!("@p/2\n{r2}\n+\n{}\n", quality(90, &[])),
    )
    .unwrap();
    fs::write(d.join("right.fa"), format!(">p/2\n{r2}\n")).unwrap();
    let fit = quant(d, "left.fq", &["-2", "right.fq", "--quality-aware"]);
    assert!(numbers(&fit, 4)[0] > 0.999, "{fit}");
    let mixed = quant(d, "left.fq", &["-2", "right.fa", "--quality-aware"]);
    assert_eq!(numbers(&mixed, 4), [0.5, 0.5]);
    assert_eq!(mixed, quant(d, "left.fq", &["-2", "right.fa"]));
}

#[test]
fn trim_lite_like_scores_never_weight_placements_in_auto() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let read = dna(132, 50, 100);
    let other = mutate(&read, &[11]);
    fs::write(d.join("cat.fa"), format!(">a\n{read}\n>b\n{other}\n")).unwrap();
    fs::write(d.join("reads.fa"), format!(">r\n{read}\n")).unwrap();
    let baseline = quant(d, "reads.fa", &["--quality-aware"]);
    for score in ["?", "$"] {
        fs::write(
            d.join("reads.fq"),
            format!("@r\n{read}\n+\n{}\n", score.repeat(100)),
        )
        .unwrap();
        assert_eq!(baseline, quant(d, "reads.fq", &["--quality-aware"]));
        assert_ne!(
            baseline,
            quant(d, "reads.fq", &["--quality-aware", "--trim", "off"])
        );
    }
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
#[test]
fn trim_survives_correction_spill_and_quality_aware_replay_past_the_sample() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::create_dir(d.join("scratch")).unwrap();
    let insert = dna(42, 50, 190) + "C";
    let clean = format!("@r\n{insert}\n+\n{}\n", "5".repeat(insert.len()));
    // Cross the 8,192-record sample boundary with an extra short read
    // and a read needing all three clipping steps.
    let mut reads = clean.repeat(8192);
    reads.push_str("@drop\nACGT\n+\nIIII\n");
    writeln!(
        reads,
        "@last\n{insert}NNNNGGGGGGGGGGAGATCGGAAGAGC\n+\n{}!!!!{}",
        "5".repeat(insert.len()),
        "I".repeat(23)
    )
    .unwrap();
    fs::write(d.join("raw.fq"), reads).unwrap();
    fs::write(d.join("clean.fq"), clean.repeat(8193)).unwrap();
    for threads in ["1", "4"] {
        let flags = [
            "-t",
            threads,
            "--max-memory",
            "1G",
            "--scratch-dir",
            "scratch",
            "--quality-aware",
        ];
        let out = check(
            d,
            &[
                &[
                    "assemble",
                    "-i",
                    "raw.fq",
                    "--correction",
                    "on",
                    "--no-default-outputs",
                    "-o",
                    "cat.fa",
                    "--report",
                    "report",
                    "--quant-out",
                    "tx.tsv",
                ][..],
                &flags,
            ]
            .concat(),
        );
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(log.contains("8193 of 8194 fragments assigned"), "{log}");
        assert_eq!(
            log.matches("13 adapter, 10 polyG, 4 quality, 1 dropped fragments")
                .count(),
            2
        );
        let report = table(d, "report");
        assert!(report.lines().any(|s| s
            .strip_prefix("correction_scratch_bytes\t")
            .is_some_and(|v| v.parse::<u64>().unwrap() > 0)));
        let expected = quant(d, "clean.fq", &["--trim", "off", "--quality-aware"]);
        assert_eq!(table(d, "tx.tsv"), expected);
        assert_eq!(quant(d, "raw.fq", &flags), expected);
        assert_eq!(fs::read_dir(d.join("scratch")).unwrap().count(), 0);
    }
}
