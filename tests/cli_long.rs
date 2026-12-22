use std::fs;
use std::path::Path;
use std::process::{Command, Output};

fn assemble(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "assemble", "-1", "short.fa", "-o", "out.fa", "--report", "report",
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
    }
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
        &[
            "--long",
            "reads.fq.gz",
            "--long-evidence",
            "evidence",
            "--max-memory",
            "1G",
            "--component-confidence",
            "depth",
        ],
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
