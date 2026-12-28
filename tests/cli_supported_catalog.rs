use std::fs;
use std::io::Read;
use std::path::Path;
use std::process::{Command, Output};

fn dna(mut seed: u64, n: usize) -> String {
    (0..n)
        .map(|_| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(seed >> 62) as usize] as char
        })
        .collect()
}

fn reads(dir: &Path, parts: &[(&str, usize)], reverse: bool) {
    use std::fmt::Write;
    let mut text = String::new();
    for (i, &(seq, count)) in parts.iter().enumerate() {
        let seq = if reverse {
            String::from_utf8(mintx_kmer::reverse_complement_sequence(seq.as_bytes())).unwrap()
        } else {
            seq.to_owned()
        };
        for j in 0..count {
            writeln!(text, ">r{i}_{j}\n{seq}").unwrap();
        }
    }
    fs::write(dir.join("reads.fa"), text).unwrap();
}

fn assemble(dir: &Path, more: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "assemble",
            "--no-default-outputs",
            "-1",
            "reads.fa",
            "-k",
            "25",
            "--correction",
            "off",
            "--no-orf-branches",
            "-o",
            "full.fa",
            "--report",
            "report.tsv",
        ])
        .args(more)
        .output()
        .unwrap()
}

fn run(dir: &Path, threads: &str, extra: &[&str]) -> String {
    let mut args = vec![
        "--threads",
        threads,
        "--representatives",
        "rep.fa",
        "--representative-map",
        "map.tsv",
        "--component-confidence",
        "support.tsv",
        "--quant-out",
        "quant.tsv",
        "--representative-quant",
        "totals.tsv",
    ];
    args.extend_from_slice(extra);
    let result = assemble(dir, &args);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    fs::read_to_string(dir.join("report.tsv")).unwrap()
}

fn read(dir: &Path, name: &str) -> String {
    let mut value = String::new();
    mintx_io::open_text(&dir.join(name))
        .unwrap()
        .read_to_string(&mut value)
        .unwrap();
    value
}

#[test]
fn supported_keeps_indel_and_rescues_a_repeated_tip_without_renumbering() {
    // Two independent groups. One differs by a single internal base, the
    // other only in its final arm. Change only that arm's read evidence.
    let stem = dna(856, 180);
    let major = format!("{stem}{}", dna(234, 130));
    let tip = format!("{stem}{}", dna(932, 80));
    // A third, short arm creates a shared transition before the fork.
    let fork = format!("{}{}", &stem[..95], dna(365, 40));
    let a = dna(902, 390);
    let b = format!("{}{}", &a[..175], &a[176..]);
    for reverse in [false, true] {
        let temp = tempfile::tempdir().unwrap();
        let dir = temp.path();
        let outputs = || {
            [
                "full.fa",
                "rep.fa",
                "map.tsv",
                "support.tsv",
                "quant.tsv",
                "totals.tsv",
            ]
            .map(|name| read(dir, name))
        };
        for copies in [1, 2] {
            reads(
                dir,
                &[(&major, 2), (&tip, copies), (&a, 4), (&b, 3), (&fork, 2)],
                reverse,
            );
            let baseline = run(dir, "1", &[]);
            assert!(!baseline.contains("supported_"));
            let saved = outputs();
            let full = &saved[0];
            assert_eq!(full.matches('>').count(), 4);
            assert_eq!(saved[1].matches('>').count(), 2);
            assert!(saved[2].contains("tx3\ttx2\t260\t0\n"));
            assert!(saved[2].contains("tx4\ttx1\t389\t0\n"));
            let mut expected = full.clone();
            if copies == 1 {
                expected
                    .replace_range(full.find(">tx3 ").unwrap()..full.find(">tx4 ").unwrap(), "");
            }
            for (threads, path) in [("2", "nested/kept.fa.gz"), ("1", "kept.fa")] {
                let report = run(dir, threads, &["--supported-catalog", path]);
                assert_eq!(outputs(), saved);
                assert_eq!(read(dir, path), expected);
                assert!(report.contains(&format!("supported_records\t{}\n", 2 + copies)));
                assert!(report.contains(&format!("supported_rescued\t{copies}\n")));
                assert!(report.contains(&format!("supported_pruned\t{}\n", 2 - copies)));
            }
        }
    }
}

#[test]
fn complete_orf_and_long_novel_ends_survive_even_one_observation() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let coding = |seed, n| {
        dna(seed, n)
            .chars()
            .enumerate()
            .map(|(i, b)| if i % 3 == 0 && b == 'T' { 'G' } else { b })
            .collect::<String>()
    };
    let left = dna(856, 180);
    let major = format!("{left}{}", dna(234, 130));
    let minor = format!("{left}{}", dna(932, 80));
    // With just one shared segment even the short, singly observed end
    // from the pruning fixture must be protected.
    reads(dir, &[(&major, 2), (&minor, 1)], false);
    run(dir, "1", &["--supported-catalog", "kept.fa"]);
    assert_eq!(read(dir, "kept.fa").matches('>').count(), 2);
    assert_eq!(read(dir, "rep.fa").matches('>').count(), 1);
    let stem = coding(822, 240);
    let a = format!("ATG{stem}{}TAA", coding(166, 120));
    let b = format!("ATG{stem}{}TAA", coding(422, 81));
    for (major, minor, coding) in [
        (a, b, true),
        (
            format!("{left}{}", dna(234, 130)),
            format!("{left}{}", dna(932, 115)),
            false,
        ),
    ] {
        let fork = format!("{}{}", &major[..95], dna(365, 40));
        reads(dir, &[(&major, 2), (&minor, 1), (&fork, 2)], false);
        let report = run(dir, "1", &["--supported-catalog", "kept.fa"]);
        assert!(report.contains("supported_rescued\t1\n"));
        if coding {
            assert!(read(dir, "map.tsv").contains("tx2\ttx1\t327\t108\n"));
        }
        assert_eq!(read(dir, "kept.fa"), read(dir, "full.fa"));
    }
}

#[test]
fn empty_assembly_still_publishes_requested_subset() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    reads(dir, &[(&dna(42, 160), 4)], false);
    let output = assemble(
        dir,
        &[
            "--min-len",
            "500",
            "--representatives",
            "rep.fa",
            "--supported-catalog",
            "supported.fa",
        ],
    );
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(read(dir, "supported.fa"), "");
    assert!(read(dir, "report.tsv").contains("supported_records\t0\n"));
}

#[test]
fn supported_requires_representatives_and_preflights_paths() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    reads(dir, &[(&dna(42, 180), 3)], false);
    let input = read(dir, "reads.fa");
    fs::hard_link(dir.join("reads.fa"), dir.join("alias.fa")).unwrap();
    fs::write(dir.join("rep.fa"), "previous").unwrap();
    let missing = assemble(dir, &["--supported-catalog", "kept.fa"]);
    assert_eq!(missing.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&missing.stderr).contains("--representatives"));
    for name in [
        "alias.fa",
        "./full.fa",
        "rep.fa",
        "report.tsv",
        "map.tsv",
        "rep.fa/child",
    ] {
        let output = assemble(
            dir,
            &[
                "--representatives",
                "rep.fa",
                "--representative-map",
                "map.tsv",
                "--supported-catalog",
                name,
            ],
        );
        assert!(!output.status.success(), "{name}");
        assert_eq!(read(dir, "reads.fa"), input);
        assert_eq!(read(dir, "rep.fa"), "previous");
        for file in ["full.fa", "kept.fa", "report.tsv", "map.tsv"] {
            assert!(!dir.join(file).exists());
        }
    }
}

#[test]
fn library_uses_final_assessment_choices_and_validates_catalog_path() {
    use mintx_v3::completeness::Assessment;
    use mintx_v3::representatives::Choice;
    use mintx_v3::{assemble_with_catalogs, Config, Correction, RepresentativeOutput};

    // Simulate changing the selected marker within the group, with no database.
    struct Pick(usize);
    impl Assessment for Pick {
        fn inputs(&self) -> [(&str, Option<&Path>); 3] {
            [("input", None); 3]
        }
        fn outputs(&self) -> [(&str, Option<&Path>); 2] {
            [("output", None); 2]
        }
        fn evaluate(
            &self,
            _: &mut dyn Iterator<Item = &[u8]>,
            choices: Option<&mut [Choice]>,
        ) -> anyhow::Result<()> {
            let choices = choices.unwrap();
            assert_eq!(choices.len(), 2);
            for choice in choices {
                assert_eq!(choice.representative, 0);
                choice.representative = self.0;
            }
            Ok(())
        }
    }

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let left = dna(856, 180);
    let major = format!("{left}{}", dna(234, 130));
    let minor = format!("{left}{}", dna(932, 80));
    let fork = format!("{}{}", &left[..95], dna(365, 40));
    reads(dir, &[(&major, 2), (&minor, 1), (&fork, 2)], false);
    let mut cfg = Config::new(dir.join("reads.fa"), dir.join("full.fa"));
    cfg.k = 25;
    cfg.threads = 1;
    cfg.correction = Correction::Off;
    let supported = dir.join("supported.fa");
    let assemble = |config: &Config, index, path: &Path| {
        assemble_with_catalogs(
            config,
            Default::default(),
            None,
            None,
            Default::default(),
            Some(&Pick(index)),
            Default::default(),
            Some(path),
        )
    };
    assert!(assemble(&cfg, 1, &supported).is_err());
    cfg.representatives = Some(RepresentativeOutput {
        fasta: dir.join("rep.fa"),
        map: None,
    });
    assert!(assemble(&cfg, 1, &cfg.left).is_err());
    assert!(assemble(&cfg, 2, &supported).is_err());
    assert!(!supported.exists());
    assert!(!cfg.output.exists());
    let stats = assemble(&cfg, 1, &supported).unwrap();
    assert_eq!(stats.supported_records, Some(2));
    assert!(read(dir, "rep.fa").starts_with(">tx2 "));
    assert_eq!(read(dir, "supported.fa"), read(dir, "full.fa"));
}
