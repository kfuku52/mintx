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

fn check(dir: &Path, args: &[&str]) {
    let result = run(dir, args);
    assert!(
        result.status.success(),
        "{args:?} {}",
        String::from_utf8_lossy(&result.stderr)
    );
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
    check(dir, &command);
    table(dir, "fit.tsv")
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
        let mut flags = Vec::new();
        if paired {
            flags.push("--interleaved");
        }
        let default = quant(d, "reads.fa", &flags);
        if seq || !gc {
            flags.push("--seq-bias");
        }
        if gc || !seq {
            flags.push("--gc-bias");
        }
        let corrected = quant(d, "reads.fa", &flags);
        let error = |fit: &str| {
            numbers(fit, 3)
                .iter()
                .zip(truth)
                .map(|(tpm, n)| (tpm / 1e6 - n as f64 / truth.iter().sum::<usize>() as f64).abs())
                .sum::<f64>()
        };
        assert_eq!(numbers(&default, 4), numbers(&corrected, 4));
        if seq || gc {
            assert!(
                error(&default) > 0.08 && error(&corrected) < error(&default) * 0.55,
                "{flags:?}\n{default}{corrected}"
            );
        } else {
            assert!(error(&corrected) < 0.03, "{corrected}");
        }
    }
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
        let baseline = quant(d, "reads.fa", &[]);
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
        }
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
    check(d, &assembly);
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
    let plain = quant(d, "reads.fq", &["--max-reads", "2600"]);
    assert_ne!(numbers(&plain, 2), numbers(&replay, 2));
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
        "assemble", "-1", "reads.fa", "-o", "cat.fa", "--report", "report",
    ];
    for extra in [
        &["--seq-bias"][..],
        &["--quality-aware"],
        &["--gc-bias"],
        &["--bootstraps", "2", "--bootstrap-out", "out"],
    ] {
        assert!(!run(d, &[&assembly[..], extra].concat()).status.success());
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
