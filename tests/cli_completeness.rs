use flate2::{write::GzEncoder, Compression};
use mintx_v3::genetic_code::GeneticCode;
use std::{
    fs,
    io::{Read, Write},
    path::{Path, PathBuf},
    process::Command,
};

const ALPHABET: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";
const A: &str = "MKVATLYDLRMPVGWEYHQSTFAGNIEKRHCPFKDYASTIGMELQV";
const B: &str = "MSDIYNCAPLVTARFGESHHLMCAIPKLNVFTDEQWACVRFLSKGG";
const C: &str = "MNDYEVHITQAGSLRFFETYSKCKPTLADIQGVEFLWMSSQYAPFR";
const D: &str = "MTFGRISHLSTENPIAQLPWIMRDFGYCTHEALSFPDKNCGEKFRH";

fn dna(aa: &str) -> String {
    let code = GeneticCode::Standard;
    let mut dna = Vec::new();
    for residue in aa.bytes() {
        let triplet = (0..64)
            .map(|n| [n / 16, n / 4 % 4, n % 4].map(|i| b"TCAG"[i]))
            .find(|c| code.translate(c) == Some(residue))
            .unwrap();
        dna.extend(triplet);
    }
    String::from_utf8(dna).unwrap()
}

fn hmm(name: &str, aa: &str) -> String {
    let mut text=format!("HMMER3/f\nNAME  {name}\nLENG  {}\nALPH  amino\nHMM  A C D E F G H I K L M N P Q R S T V W Y\n",aa.len());
    for (i, residue) in aa.bytes().enumerate() {
        text.push_str(&(i + 1).to_string());
        for &c in ALPHABET {
            text.push_str(if c == residue { " 0.01" } else { " 7.56" });
        }
        text.push('\n');
    }
    text.push_str("//\n");
    text
}

fn lineage(dir: &Path, modern: bool) -> PathBuf {
    let path = dir.join("source");
    fs::create_dir_all(path.join("hmms")).unwrap();
    let version = if modern { "12.2" } else { "12" };
    fs::write(path.join("dataset.cfg"),format!("name=toy_odb{version}\ncreation_date=2026-01-21\nnumber_of_BUSCOs=4\nOrthoDB_version={version}\n")).unwrap();
    let mut ancestral = String::new();
    let mut lengths = String::new();
    for (i, aa) in [A, B, C, D].into_iter().enumerate() {
        let id = format!("{i}at99");
        fs::write(path.join(format!("hmms/{id}.hmm")), hmm(&i.to_string(), aa)).unwrap();
        ancestral.push_str(&format!(">{id}\n{aa}\n"));
        if modern {
            lengths.push_str(&format!("{id} {} 2.0\n", aa.len()));
        } else {
            lengths.push_str(&format!("{id} 0 2.0 {}\n", aa.len()));
        }
    }
    fs::write(path.join("ancestral"), ancestral).unwrap();
    fs::write(path.join("ancestral_variants"), format!(">0at99_0\n{A}\n")).unwrap();
    fs::write(path.join("lengths_cutoff"), lengths).unwrap();
    // Complete hits, including codon rescues, must survive impossible fragment floors.
    score_cutoffs(&path, ["99999"; 4]);
    path
}

fn score_cutoffs(path: &Path, cutoffs: [&str; 4]) {
    let scores = cutoffs
        .into_iter()
        .enumerate()
        .map(|(i, score)| format!("{i}at99 {score}\n"))
        .collect::<String>();
    fs::write(path.join("scores_cutoff"), scores).unwrap();
}

fn command(dir: &Path) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_mintx"));
    c.current_dir(dir)
        .env("MINTX_DB_DIR", dir.join("db"))
        .env("MINTX_CURL", dir.join("curl"))
        .env("PATH", dir);
    c
}
fn run(dir: &Path, args: &[&str], ok: bool) -> String {
    let result = command(dir)
        .args(args)
        .arg("--no-auto-download-db")
        .output()
        .unwrap();
    let err = String::from_utf8(result.stderr).unwrap();
    assert_eq!(result.status.success(), ok, "{args:?}: {err}");
    err
}
fn read(dir: &Path, path: &str) -> String {
    let mut s = String::new();
    mintx_io::open_text(&dir.join(path))
        .unwrap()
        .read_to_string(&mut s)
        .unwrap();
    s
}
fn gzip(path: &Path, contents: &str) {
    let mut gz = GzEncoder::new(fs::File::create(path).unwrap(), Compression::fast());
    gz.write_all(contents.as_bytes()).unwrap();
    gz.finish().unwrap();
}

#[test]
fn six_frames_distinct_copies_and_independent_subset() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = lineage(dir, true);
    score_cutoffs(&src, ["99999", "99999", "80", "99999"]);
    let rev = String::from_utf8(
        dna(A)
            .bytes()
            .rev()
            .map(mintx_kmer::complement_base)
            .collect(),
    )
    .unwrap();
    let reps = format!(">reverse description\nC{rev}CC\n>b\nT{}\n", dna(B));
    let input = format!(
        ">two_orfs\n{}TAA{}\n{reps}>part1\n{}\n>part2\n{}\n>repeat\n{}\n",
        dna(A),
        dna(A),
        dna(&C[..25]),
        dna(&C[21..]),
        "ACG".repeat(100)
    );
    gzip(&dir.join("full.fa.gz"), &input);
    gzip(&dir.join("rep.fa.gz"), &reps);
    let args = [
        "completeness",
        "-i",
        "full.fa.gz",
        "--lineage",
        "source",
        "--representatives",
        "rep.fa.gz",
        "-o",
        "sum.gz",
        "--marker-out",
        "calls.gz",
        "-t",
        "4",
    ];
    run(dir, &args, true);
    let calls = read(dir, "calls.gz");
    let summary = read(dir, "sum.gz");
    let mut single = args;
    single[12] = "1";
    run(dir, &single, true);
    assert_eq!(read(dir, "calls.gz"), calls);
    assert_eq!(read(dir, "sum.gz"), summary);
    let rows: Vec<Vec<_>> = calls
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), 4);
    assert_eq!(&rows[0][..3], ["0at99", "D", "reverse;two_orfs"]);
    assert_eq!(rows.iter().map(|r| r[1]).collect::<String>(), "DSFM");
    assert_eq!(rows.iter().map(|r| r[5]).collect::<String>(), "SSMM");
    let lines: Vec<Vec<_>> = summary.lines().map(|s| s.split('\t').collect()).collect();
    assert_eq!(&lines[1][7..13], ["4", "2", "1", "1", "1", "1"]);
    assert_eq!(lines[2][18], "0");
    assert_eq!(lines[2][19], "1");
    let ds = lines[0].iter().position(|s| *s == "D_to_S").unwrap();
    assert_eq!(lines[2][ds], "1");
    run(
        dir,
        &[
            "completeness",
            "--lineage",
            "source",
            "-i",
            "rep.fa.gz",
            "-o",
            "sum",
            "--marker-out",
            "calls",
        ],
        true,
    );
    let independent = read(dir, "calls");
    for (i, line) in independent.lines().skip(1).enumerate() {
        assert_eq!(&line.split('\t').collect::<Vec<_>>()[1..5], &rows[i][5..9]);
    }
}

fn weak_a() -> String {
    let mut variant = A.as_bytes().to_vec();
    for i in [6, 12, 29] {
        variant[i] = b'G';
    }
    dna(std::str::from_utf8(&variant).unwrap())
}

#[test]
fn copy_competition_uses_the_marker_floor_and_the_selected_set() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = lineage(dir, true);
    let variant = weak_a();
    let subset = format!(">b\n{variant}\n>a\n{variant}\n");
    fs::write(dir.join("subset"), &subset).unwrap();
    fs::write(dir.join("full"), format!(">best\n{}\n{subset}", dna(A))).unwrap();
    let args = [
        "completeness",
        "-i",
        "full",
        "--lineage",
        "source",
        "--representatives",
        "subset",
        "--marker-out",
        "hits",
        "-o",
        "summary",
    ];
    // The variants exceed 80% of the raw score but fall below 80% of
    // the signal above 28 bits. Both must survive in their own subset.
    score_cutoffs(&src, ["90"; 4]);
    run(dir, &args, true);
    let hits = read(dir, "hits");
    assert!(
        hits.contains(
            "0at99\tS\tbest\t1.00000\t199.875\tD\ta;b\t1.00000;1.00000\t164.625;164.625\t"
        ),
        "{hits}"
    );
    // A low marker floor limits the allowance for a common local match.
    score_cutoffs(&src, ["10"; 4]);
    run(dir, &args, true);
    let hits = read(dir, "hits");
    assert!(hits.contains("0at99\tD\tbest;a;b\t"), "{hits}");
}

#[test]
fn fragment_floors_are_profile_specific_and_survive_cache_reload() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = lineage(dir, true);
    let subset = format!(">weak\n{}\n>below\n{}\n", dna(&A[..23]), dna(&B[..25]));
    let input = format!(
        "{subset}>equal\n{}\n>strong\n{}\n>exact\n{}\n>copy\n{}\n>single\n{}\n",
        dna(&A[..24]),
        dna(&A[..25]),
        dna(C),
        dna(C),
        dna(D)
    );
    fs::write(dir.join("full"), input).unwrap();
    fs::write(dir.join("reps"), subset).unwrap();
    let args = [
        "completeness",
        "-i",
        "full",
        "--representatives",
        "reps",
        "--lineage",
        "source",
        "-o",
        "summary",
        "--marker-out",
        "hits",
    ];
    score_cutoffs(&src, ["80"; 4]);
    run(dir, &args, true);
    let before = read(dir, "hits");
    assert!(before.contains("0at99\tF\tstrong;equal;weak\t"), "{before}");
    assert!(before.contains("1at99\tF\tbelow\t0.54348\t110.125\tF\tbelow\t"));

    // 95 * 1.10 is exactly 836 eighths. 100.12 * 1.10 is just above 881.
    score_cutoffs(&src, ["95", "100.12", "99999", "99999"]);
    assert!(run(dir, &args, true).contains("installed"));
    let after = read(dir, "hits");
    let summary = read(dir, "summary");
    let rows: Vec<_> = after.lines().skip(1).collect();
    assert!(rows[0].starts_with("0at99\tF\tstrong;equal\t0.54348;0.52174\t109.125;104.500\tM\t"));
    assert!(rows[1].starts_with("1at99\tM\t\t\t\tM\t\t\t\t"));
    assert!(rows[2].starts_with("2at99\tD\tcopy;exact\t"));
    assert!(rows[3].starts_with("3at99\tS\tsingle\t"));
    assert!(after.lines().skip(3).eq(before.lines().skip(3)));
    assert!(rows
        .iter()
        .all(|row| row.ends_with("mintx-completeness-v4-estimate")));
    assert!(summary.contains("full\tmintx-completeness-v4-estimate\t"));
    assert!(summary.contains("representatives\tmintx-completeness-v4-estimate\t"));
    assert_eq!(mintx_v3::completeness::FORMAT, "mintx-completeness-v2");
    assert!(!run(dir, &args, true).contains("installed"));
    assert_eq!(read(dir, "hits"), after);
    assert_eq!(read(dir, "summary"), summary);
}

#[test]
fn short_orf_support_is_fragment_only_and_local_to_each_transcript() {
    use mintx_v3::completeness::{Builder, Evidence, Transcript};
    let protein = format!("{A}{}", std::str::from_utf8(ALPHABET).unwrap().repeat(12));
    let build = |cutoff: &str| {
        let mut builder = Builder::default();
        for (path, text) in [
            (
                "dataset.cfg",
                "name=single_odb12.2\ncreation_date=2026-05-01\nnumber_of_BUSCOs=1\n".to_owned(),
            ),
            ("lengths_cutoff", format!("m {} 1\n", protein.len())),
            ("scores_cutoff", format!("m {cutoff}\n")),
            ("hmms/m.hmm", hmm("m", &protein)),
            ("ancestral", format!(">m\n{protein}\n")),
        ] {
            builder.add(path, text).unwrap();
        }
        builder.build(Default::default()).unwrap()
    };
    // A scores 1599 eighth-bits, below 18% of the profile maximum.
    // The two cutoffs give floors of 1151 and 1152, bracketing 1599 - 448.
    let index = build("130.79");
    let part = dna(A);
    let full = dna(&protein);
    let both = format!("{part}TAA{full}");
    let padded = format!("{}{part}", "TGG".repeat(40));
    let split = format!("{}TAA{}", &part[..69], &part[69..]);
    let ambiguous = format!("NNN{part}");
    // Both ends are exact. The path still scores 210.125 bits, but
    // the middle third adds only 14.75 beyond the two best flanks.
    let mut weak = protein.as_bytes()[..66].to_vec();
    for i in (22..40).step_by(2) {
        weak[i] = b'W';
    }
    let weak = dna(std::str::from_utf8(&weak).unwrap());
    let tx = [
        ("part", &part),
        ("both", &both),
        ("full", &full),
        ("padded", &padded),
        ("split", &split),
        ("ambiguous", &ambiguous),
        ("weak", &weak),
    ]
    .map(|(id, seq)| Transcript {
        id,
        sequence: seq.as_bytes(),
        representative: id == "part",
    });
    let mut evidence = Evidence::new(&index, GeneticCode::Standard);
    evidence.extend(&tx, 1, Default::default()).unwrap();
    for id in ["padded", "split", "ambiguous", "weak"] {
        assert!(evidence.record(id).unwrap().hits.is_empty(), "{id}");
    }
    let subset = evidence.calls(true);
    assert_eq!(subset[0].status, 'F');
    let (id, hit) = subset[0].hits[0];
    assert_eq!((id, hit.score, hit.aligned), ("part", 1599, A.len()));
    assert_eq!(hit.coverage, A.len() as f64 / protein.len() as f64);
    assert_eq!(evidence.calls(false)[0].status, 'D');
    let full_hits = &evidence.record("full").unwrap().hits;
    assert_eq!(&evidence.record("both").unwrap().hits, full_hits);
    evidence.label("both", true).unwrap();
    assert_eq!(evidence.calls(true)[0].status, 'S');
    evidence.label("full", true).unwrap();
    assert_eq!(evidence.calls(true)[0].status, 'D');

    let stricter = build("130.80");
    let mut rescored = Evidence::new(&stricter, GeneticCode::Standard);
    rescored.extend(&tx, 4, Default::default()).unwrap();
    assert_eq!(rescored.calls(true)[0].status, 'M');
    assert_eq!(rescored.calls(false)[0].hits, evidence.calls(false)[0].hits);
}

fn short_orf_tie_profiles() -> (mintx_v3::completeness::Index, Vec<String>) {
    use mintx_v3::completeness::Builder;

    // Rotations and their reversals have the same composition and score.
    let mut prefixes = Vec::new();
    for split in [0, 12, 24, 36] {
        let prefix = format!("{}{}", &A[split..], &A[..split]);
        let reversed = prefix.chars().rev().collect();
        prefixes.extend([prefix, reversed]);
    }
    let tail = std::str::from_utf8(ALPHABET).unwrap().repeat(12);
    let mut builder = Builder::default();
    let mut lengths = String::new();
    let mut scores = String::new();
    let mut ancestors = String::new();
    for (i, prefix) in prefixes.iter().enumerate() {
        let id = format!("m{i}");
        let protein = format!("{prefix}{tail}");
        builder
            .add(&format!("hmms/{id}.hmm"), hmm(&id, &protein))
            .unwrap();
        lengths.push_str(&format!("{id} {} 1\n", protein.len()));
        scores.push_str(&format!("{id} 100\n"));
        ancestors.push_str(&format!(">{id}\n{protein}\n"));
    }
    for (path, text) in [
        (
            "dataset.cfg",
            "name=ties_odb12.2\ncreation_date=2026-05-01\nnumber_of_BUSCOs=8\n".to_owned(),
        ),
        ("lengths_cutoff", lengths),
        ("scores_cutoff", scores),
        ("ancestral", ancestors),
    ] {
        builder.add(path, text).unwrap();
    }
    let index = builder.build(Default::default()).unwrap();
    (index, prefixes.iter().map(|prefix| dna(prefix)).collect())
}

#[test]
fn short_orf_ties_between_markers_are_empty_on_both_strands() {
    use mintx_v3::completeness::{Evidence, Transcript};
    let (index, orfs) = short_orf_tie_profiles();
    let scan = |sequence: &str| {
        let mut evidence = Evidence::new(&index, GeneticCode::Standard);
        let tx = Transcript {
            id: "tx",
            sequence: sequence.as_bytes(),
            representative: true,
        };
        evidence.extend(&[tx], 1, Default::default()).unwrap();
        evidence.record("tx").unwrap().hits.clone()
    };
    let reverse = |seq: &str| {
        String::from_utf8(mintx_kmer::reverse_complement_sequence(seq.as_bytes())).unwrap()
    };
    for (i, orf) in orfs.iter().enumerate() {
        let hits = scan(orf);
        assert_eq!(hits.len(), 1);
        let hit = &hits[0];
        assert!(!hit.complete);
        assert_eq!((hit.marker, hit.score, hit.aligned), (i, 1599, A.len()));
    }
    // TAATTA stops both ORFs and is its own reverse complement.
    for (i, left) in orfs.iter().enumerate() {
        for (j, right) in orfs.iter().enumerate().skip(i + 1) {
            let pair = format!("{left}TAATTA{}", reverse(right));
            assert!(scan(&pair).is_empty(), "markers {i}, {j}");
            assert!(scan(&reverse(&pair)).is_empty(), "markers {j}, {i}");
        }
    }
}

#[test]
fn short_orf_ties_survive_repeats_until_a_strictly_better_score() {
    use mintx_v3::completeness::{Evidence, Hit, Transcript};
    let (index, orfs) = short_orf_tie_profiles();
    let (a, b) = (&orfs[0], &orfs[1]);
    // L -> F costs exactly the 77 eighth-bits earned from two more pairs (AC).
    let longer = dna(&format!("{}AC", A.replacen('L', "F", 1)));
    let stronger = format!("{a}{}", dna("A"));
    let stronger_b = format!("{b}{}", dna("A"));
    let weaker = dna(&A[..A.len() - 1]);
    // Eight extra pairs take marker 2 above the ordinary 18% gate.
    let ordinary = format!("{}{}", orfs[2], dna("ACDEFGHI"));
    let tie = format!("{a}TAA{b}");

    // Expected marker, score in eighth-bits and paired length.
    let stronger_hit = Some((0, 1628, 47));
    let longer_hit = Some((0, 1599, 48));
    let ordinary_hit = Some((2, 1885, 54));
    let cases = [
        ("repeat_first", format!("{tie}TAA{a}"), None),
        ("repeat_second", format!("{tie}TAA{b}"), None),
        ("more_pairs", format!("{tie}TAA{longer}"), None),
        ("unequal_lengths", format!("{b}TAA{longer}"), None),
        ("unequal_reversed", format!("{longer}TAA{b}"), None),
        (
            "tied_again",
            format!("{tie}TAA{stronger}TAA{stronger_b}"),
            None,
        ),
        ("weaker", format!("{tie}TAA{weaker}"), None),
        ("fresh", weaker, Some((0, 1568, 45))),
        ("stronger_last", format!("{tie}TAA{stronger}"), stronger_hit),
        (
            "stronger_first",
            format!("{stronger}TAA{b}TAA{a}"),
            stronger_hit,
        ),
        ("stronger", stronger, stronger_hit),
        (
            "ordinary_and_tie",
            format!("{tie}TAA{ordinary}"),
            ordinary_hit,
        ),
        ("ordinary", ordinary, ordinary_hit),
        ("longer_last", format!("{a}TAA{longer}"), longer_hit),
        ("longer_first", format!("{longer}TAA{a}"), longer_hit),
        ("longer", longer, longer_hit),
    ];
    let tx = cases.each_ref().map(|(id, seq, _)| Transcript {
        id,
        sequence: seq.as_bytes(),
        representative: true,
    });
    // Reuse one worker's scratch across tied and unambiguous transcripts.
    let mut evidence = Evidence::new(&index, GeneticCode::Standard);
    evidence.extend(&tx, 1, Default::default()).unwrap();
    for (id, _, expected) in cases {
        let expected = expected.map(|(marker, score, aligned)| Hit {
            marker,
            complete: false,
            score,
            aligned,
            coverage: aligned as f64 / (A.len() + 12 * ALPHABET.len()) as f64,
        });
        assert_eq!(
            evidence.record(id).unwrap().hits,
            expected.as_slice(),
            "{id}"
        );
    }
}

#[test]
fn reject_invalid_fragment_cutoffs_before_installing_index() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = lineage(dir, false);
    let args = ["db", "ensure", "completeness", "--lineage", "source"];
    for bad in [
        "",
        "1 2",
        "bad",
        "NaN",
        "inf",
        "0",
        "-1",
        "250000000",
        "1e308",
    ] {
        score_cutoffs(&src, ["80", bad, "80", "80"]);
        let err = run(dir, &args, false);
        assert!(
            err.contains("cutoff") && err.contains("1at99"),
            "{bad}: {err}"
        );
    }
    let cache = dir
        .join("db/completeness")
        .join(mintx_v3::completeness::FORMAT);
    assert_eq!(fs::read_dir(cache).unwrap().count(), 0);
}

#[test]
fn preflight_checks_fasta_paths_after_output_conflicts() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::create_dir(dir.join("folder")).unwrap();
    fs::write(dir.join("empty.fa"), "").unwrap();
    for (input, subset, message) in [
        ("missing.fa", "summary", "aliases representatives summary"),
        (
            "missing.fa",
            "empty.fa",
            "failed to inspect --input missing.fa",
        ),
        ("folder", "empty.fa", "--input folder is a directory"),
        (
            "empty.fa",
            "folder",
            "--representatives folder is a directory",
        ),
    ] {
        let args = [
            "completeness",
            "-i",
            input,
            "--representatives",
            subset,
            "--lineage",
            "toy_odb12",
            "-o",
            "summary",
        ];
        let err = run(dir, &args, false);
        assert!(err.contains(message), "{err}");
        assert!(!dir.join("db").exists());
        assert!(!dir.join("summary").exists());
    }
}

#[cfg(unix)]
#[test]
fn preflight_reports_missing_subset_without_opening_input_fifo() {
    use std::time::{Duration, Instant};

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    assert!(Command::new("mkfifo")
        .arg(dir.join("pipe"))
        .status()
        .unwrap()
        .success());
    let mut child = command(dir)
        .args([
            "completeness",
            "-i",
            "pipe",
            "--representatives",
            "missing.fa",
            "--lineage",
            "toy_odb12",
            "--no-auto-download-db",
            "-o",
            "summary",
        ])
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    // No writer. Bound the wait in case the CLI opens the FIFO too early.
    let start = Instant::now();
    while child.try_wait().unwrap().is_none() {
        if start.elapsed() > Duration::from_secs(10) {
            child.kill().unwrap();
            child.wait().unwrap();
            panic!("completeness blocked waiting for a FIFO writer");
        }
        std::thread::sleep(Duration::from_millis(10));
    }
    let output = child.wait_with_output().unwrap();
    let err = String::from_utf8(output.stderr).unwrap();
    assert!(!output.status.success());
    assert!(
        err.contains("failed to inspect --representatives missing.fa"),
        "{err}"
    );
    assert!(!dir.join("db").exists());
    assert!(!dir.join("summary").exists());
}

#[test]
fn reject_bad_inputs_before_publishing() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    lineage(dir, false);
    fs::write(dir.join("summary"), "previous").unwrap();
    let args = [
        "completeness",
        "-i",
        "all",
        "--lineage",
        "source",
        "--representatives",
        "some",
        "-o",
        "summary",
    ];
    for (all, some, error) in [
        (">x\nACG\n", ">y\nACG\n", "absent"),
        (">x\nACG\n", ">x\nACA\n", "differs"),
        (">x\nACG\n>x\nACG\n", ">x\nACG\n", "duplicate transcript"),
        (
            ">x\nACG\n",
            ">x\nACG\n>x\nACG\n",
            "duplicate representative",
        ),
        (">x\nAZZ\n", ">x\nACG\n", "invalid nucleotide"),
        ("@x\nACG\n+\n!!!\n", ">x\nACG\n", "FASTA"),
        (">\nACG\n", ">x\nACG\n", "invalid FASTA ID"),
    ] {
        fs::write(dir.join("all"), all).unwrap();
        fs::write(dir.join("some"), some).unwrap();
        let err = run(dir, &args, false);
        assert!(err.contains(error), "{err}");
        assert_eq!(read(dir, "summary"), "previous");
    }
    for (flag, value, message) in [
        ("--marker-out", "./summary", "aliases"),
        ("--max-memory", "1", "budget"),
        ("--genetic-code", "7", "NCBI"),
        ("-t", "0", "zero"),
    ] {
        let mut options = args.to_vec();
        options.extend([flag, value]);
        let err = run(dir, &options, false);
        assert!(err.contains(message), "{err}");
    }
}

fn archive(dir: &Path, with_link: bool) -> PathBuf {
    let path = dir.join("lineage.tar.gz");
    let gz = GzEncoder::new(fs::File::create(&path).unwrap(), Compression::fast());
    let mut tar = tar::Builder::new(gz);
    let cfg = read(dir, "source/dataset.cfg");
    let name = cfg.lines().find_map(|l| l.strip_prefix("name=")).unwrap();
    tar.append_dir_all(name, dir.join("source")).unwrap();
    if with_link {
        let mut header = tar::Header::new_gnu();
        header.set_entry_type(tar::EntryType::Symlink);
        header.set_size(0);
        tar.append_link(&mut header, "link", "../escape").unwrap();
    }
    tar.into_inner().unwrap().finish().unwrap();
    path
}

#[test]
fn legacy_archive_cache_reuse_corruption_and_validation() {
    use sha2::{Digest, Sha256};

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = lineage(dir, false);
    let ensure = [
        "db",
        "ensure",
        "completeness",
        "--lineage",
        "lineage.tar.gz",
    ];
    archive(dir, false);
    assert!(run(dir, &ensure, true).contains("installed toy_odb12 "));
    assert!(!run(dir, &ensure, true).contains("installed"));
    let cache = dir
        .join("db/completeness")
        .join(mintx_v3::completeness::FORMAT);
    let path = fs::read_dir(cache).unwrap().next().unwrap().unwrap().path();
    let bytes = fs::read(&path).unwrap();
    let source = format!(
        "{:x}",
        Sha256::digest(fs::read(dir.join("lineage.tar.gz")).unwrap())
    );
    let key = format!("local-{source}");
    let checksum = |data: &[u8]| {
        Sha256::new()
            .chain_update(&key)
            .chain_update(data)
            .finalize()
    };
    let (body, trailer) = bytes.split_at(bytes.len() - 32);
    assert_eq!(&body[..64], source.as_bytes());
    assert_eq!(trailer, &checksum(body)[..]);
    // Even a readable index in the old namespace must be left alone.
    let old = dir.join("db/completeness/mintx-completeness-v1");
    fs::create_dir_all(&old).unwrap();
    let old = old.join(path.file_name().unwrap());
    fs::rename(&path, &old).unwrap();
    assert!(run(dir, &ensure, true).contains("installed toy_odb12 "));
    assert_eq!(fs::read(&old).unwrap(), bytes);
    assert_eq!(fs::read(&path).unwrap(), bytes);
    let mut bad = bytes.clone();
    bad[2] ^= 1;
    fs::write(&path, bad).unwrap();
    assert!(run(dir, &ensure, true).contains("checksum"));
    assert_eq!(fs::read(&path).unwrap(), bytes);
    // A valid checksum cannot excuse a corrupt seed position or extra bytes.
    let mut invalid = body.to_vec();
    invalid[body.len() - 2..].copy_from_slice(&u16::MAX.to_le_bytes());
    for (mut payload, message) in [
        (invalid, "invalid seed entry"),
        ([body, &[0]].concat(), "invalid seed data size"),
    ] {
        payload.extend(checksum(&payload));
        fs::write(&path, payload).unwrap();
        assert!(run(dir, &ensure, true).contains(message));
        assert_eq!(fs::read(&path).unwrap(), bytes);
    }
    archive(dir, true);
    assert!(run(dir, &ensure, false).contains("archive entry"));
    assert!(!dir.join("escape").exists());
    archive(dir, false);
    let mut data = fs::read(dir.join("lineage.tar.gz")).unwrap();
    data.truncate(data.len() - 5);
    fs::write(dir.join("lineage.tar.gz"), data).unwrap();
    run(dir, &ensure, false);
    let mut local = ensure;
    local[4] = "source";
    run(dir, &local, true);
    fs::write(src.join("hmms/0at99.hmm"), hmm("other", A)).unwrap();
    assert!(run(dir, &local, false).contains("NAME"));
    fs::write(src.join("hmms/0at99.hmm"), hmm("0", A)).unwrap();
    fs::write(src.join("lengths_cutoff"), "0at99 2 4\n").unwrap();
    assert!(run(dir, &local, false).contains("cutoff count"));
    local[4] = "toy_odb12";
    assert!(run(dir, &local, false).contains("--no-auto-download-db"));
    local[4] = "../unknown_odb12";
    assert!(run(dir, &local, false).contains("versioned lineage"));
}

#[test]
fn legacy_odb12_accepts_release_12_1_without_changing_length_rules() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = lineage(dir, false);
    let ensure = ["db", "ensure", "completeness", "--lineage", "source"];
    let config = |name: &str, version: &str| {
        fs::write(
            src.join("dataset.cfg"),
            format!("name={name}\ncreation_date=2026-05-22\nnumber_of_BUSCOs=4\nOrthoDB_version={version}\n"),
        )
        .unwrap();
    };
    config("bacteria_odb12", "12.1");
    run(dir, &ensure, true);
    fs::remove_file(src.join("lengths_cutoff")).unwrap();
    assert!(run(dir, &ensure, true).contains("installed bacteria_odb12 "));
    for version in ["12.2", "12.10", "12.1.0", "", "12.1\nOrthoDB_version=12"] {
        config("bacteria_odb12", version);
        assert!(run(dir, &ensure, false).contains("OrthoDB_version"));
    }
    config("bacteria_odb12.2", "12.1");
    assert!(run(dir, &ensure, false).contains("inconsistent OrthoDB_version"));
    config("bacteria_odb12.2", "12.2");
    assert!(run(dir, &ensure, false).contains("missing lineage file lengths_cutoff"));
    config("bacteria_odb12", "12.1");
    let modern = (0..4)
        .map(|i| format!("{i}at99 40 2\n"))
        .collect::<String>();
    fs::write(src.join("lengths_cutoff"), modern).unwrap();
    assert!(run(dir, &ensure, false).contains("wrong lengths_cutoff format"));
}

#[cfg(unix)]
#[test]
fn local_lineage_symlink_takes_precedence_over_named_lookup() {
    use std::os::unix::fs::symlink;

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let link = dir.join("toy_odb12");
    let args = ["db", "ensure", "completeness", "--lineage", "toy_odb12"];
    symlink("source", &link).unwrap();
    let err = run(dir, &args, false);
    assert!(err.contains("local lineage toy_odb12"), "{err}");
    assert!(!err.contains("--no-auto-download-db"), "{err}");
    assert!(!dir.join("db").exists());
    assert_eq!(fs::read_link(&link).unwrap(), Path::new("source"));
    assert!(!dir.join("source").exists());

    // Once the target exists, the link and the directory share a local index.
    lineage(dir, false);
    assert!(run(dir, &args, true).contains("installed toy_odb12 "));
    let direct = ["db", "ensure", "completeness", "--lineage", "source"];
    assert!(!run(dir, &direct, true).contains("installed"));
}

#[cfg(unix)]
#[test]
fn cached_index_symlinks_are_rejected_before_locking() {
    use std::os::unix::fs::symlink;

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let cache = dir
        .join("db/completeness")
        .join(mintx_v3::completeness::FORMAT);
    fs::create_dir_all(&cache).unwrap();
    let index = cache.join("toy_odb12.idx");
    let target = dir.join("target");
    symlink(&target, &index).unwrap();
    let reject = || {
        let args = ["db", "ensure", "completeness", "--lineage", "toy_odb12"];
        let err = run(dir, &args, false);
        assert!(
            err.contains(&format!("expected regular index file {}", index.display())),
            "{err}"
        );
        assert!(!err.contains("--no-auto-download-db"), "{err}");
        assert!(!dir.join("db/locks").exists());
        assert_eq!(fs::read_link(&index).unwrap(), target);
        assert_eq!(fs::read_dir(&cache).unwrap().count(), 1);
    };
    reject();
    assert!(!target.exists());
    fs::write(&target, "keep").unwrap();
    reject();
    assert_eq!(fs::read(&target).unwrap(), b"keep");
}

#[test]
fn cached_index_over_budget_does_not_retry_or_download() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let cache = dir
        .join("db/completeness")
        .join(mintx_v3::completeness::FORMAT);
    fs::create_dir_all(&cache).unwrap();
    let path = cache.join("toy_odb12.idx");
    // Even though the file alone fits, the tables do not. Refuse this
    // sparse cache before checksum validation or any attempt to replace it.
    fs::File::create(&path).unwrap().set_len(48 << 20).unwrap();
    let result = command(dir)
        .args([
            "db",
            "ensure",
            "completeness",
            "--lineage",
            "toy_odb12",
            "--max-memory",
            "64M",
        ])
        .output()
        .unwrap();
    let err = String::from_utf8(result.stderr).unwrap();
    assert!(!result.status.success());
    assert!(
        err.contains("budget exhausted loading completeness index"),
        "{err}"
    );
    assert!(!dir.join("db/locks").exists());
    assert_eq!(fs::metadata(path).unwrap().len(), 48 << 20);
}

#[cfg(unix)]
#[test]
fn named_lineage_resumes_only_intact_prefixes_matching_the_version_table() {
    use sha2::{Digest, Sha256};
    use std::os::unix::fs::PermissionsExt;
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    lineage(dir, false);
    let data = fs::read(archive(dir, false)).unwrap();
    let curl = dir.join("curl");
    let cache = dir.join("db/completeness/mintx-completeness-v2");
    let part = cache.join(".toy_odb12.tar.gz.part");
    let index = cache.join("toy_odb12.idx");
    fs::write(dir.join("begin"), &data[..27]).unwrap();
    fs::write(dir.join("end"), &data[27..]).unwrap();
    fs::write(
        &curl,
        format!(
            r#"#!/bin/sh
set -eu
for url do :; done
case "$url" in
  */file_versions.tsv) /bin/cat versions; exit ;;
  */lineages/toy_odb12.*.tar.gz) ;;
  *) exit 1 ;;
esac
case "$*" in
  *"Range: bytes=27-{last}"*)
    echo range >> log
    if [ ! -e recover ]; then printf 'HTTP/2 403\r\n\r\n'; exit; fi
    printf 'HTTP/2 206\r\nContent-Range: bytes 27-{last}/{size}\r\n\r\n'
    /bin/cat end ;;
  *"--continue-at 0 "*)
    echo full >> log
    printf 'HTTP/2 200\r\nContent-Length: {size}\r\n\r\n'
    /bin/cat begin
    exit 18 ;;
  *) exit 1 ;;
esac
"#,
            last = data.len() - 1,
            size = data.len()
        ),
    )
    .unwrap();
    fs::set_permissions(&curl, fs::Permissions::from_mode(0o700)).unwrap();
    let args = ["db", "ensure", "completeness", "--lineage", "toy_odb12"];
    let interrupt = |date: &str| {
        fs::write(
            dir.join("versions"),
            format!("toy_odb12 {date} {:x} lineages\n", md5::compute(&data)),
        )
        .unwrap();
        let result = command(dir).args(args).output().unwrap();
        assert!(!result.status.success());
        assert_eq!(fs::read(&part).unwrap(), data[..27]);
        assert!(!index.exists());
    };
    interrupt("2026-01-20");
    interrupt("2026-01-21");
    fs::write(&part, [0u8; 27]).unwrap();
    interrupt("2026-01-21");
    run(dir, &args, false);
    assert_eq!(read(dir, "log"), "full\nrange\n".repeat(3));
    fs::write(dir.join("recover"), "").unwrap();
    let result = command(dir).args(args).output().unwrap();
    assert!(result.status.success(), "{result:?}");
    assert_eq!(read(dir, "log"), "full\nrange\n".repeat(3) + "range\n");
    assert!(!part.exists() && !part.with_extension("part.resume").exists());
    fs::remove_file(&curl).unwrap();
    let cached = run(dir, &args, true);
    assert!(cached.contains(&format!("{:x}", Sha256::digest(&data))));
    let mut bytes = fs::read(&index).unwrap();
    bytes[0] ^= 1;
    fs::write(index, bytes).unwrap();
    assert!(run(dir, &args, false).contains("checksum"));
}

#[cfg(unix)]
fn toy_download(dir: &Path, before_archive: &str) -> String {
    use std::os::unix::fs::PermissionsExt;
    lineage(dir, false);
    let file = archive(dir, false);
    let curl = dir.join("curl");
    // Only the explicitly selected stub may serve these requests.
    fs::write(
        &curl,
        format!(
            r#"#!/bin/sh
set -eu
for url do :; done
echo "$url" >> requests
case "$url" in
  https://busco-data.ezlab.org/v5/data/file_versions.tsv) /bin/cat versions;;
  https://busco-data.ezlab.org/v5/data/lineages/toy_odb12.2026-01-21.tar.gz)
    {before_archive}
    /bin/cat lineage.tar.gz;;
  *) exit 1;;
esac
"#
        ),
    )
    .unwrap();
    fs::set_permissions(curl, fs::Permissions::from_mode(0o700)).unwrap();
    format!("{:x}", md5::compute(fs::read(file).unwrap()))
}

#[cfg(unix)]
fn toy_versions(dir: &Path, hash: &str) {
    fs::write(
        dir.join("versions"),
        format!("toy_odb12\t2026-01-21\t{hash}\tEukaryota\tlineages\n"),
    )
    .unwrap();
}

#[cfg(unix)]
#[test]
fn named_lineage_checks_download_then_reuses_locked_cache() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let hash = toy_download(dir, "");
    let args = ["db", "ensure", "completeness", "--lineage", "toy_odb12"];
    toy_versions(dir, &"0".repeat(32));
    let result = command(dir).args(args).output().unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("MD5 mismatch"));
    run(dir, &args, false);
    toy_versions(dir, &hash);
    let mut jobs: Vec<_> = (0..3)
        .map(|_| {
            command(dir)
                .args(args)
                .stderr(std::process::Stdio::piped())
                .spawn()
                .unwrap()
        })
        .collect();
    for child in jobs.drain(..) {
        let result = child.wait_with_output().unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    // A valid hit must work even when acquiring the cache lock would fail.
    fs::write(dir.join("db/locks/completeness_toy_odb12.lock"), "legacy").unwrap();
    run(dir, &args, true);
    assert!(command(dir).args(args).output().unwrap().status.success());
    assert_eq!(read(dir, "requests").lines().count(), 4);
}

#[cfg(unix)]
fn toy_publication(dir: &Path, repair: bool, change: &str) -> (PathBuf, std::process::Output) {
    let cache = dir
        .join("db/completeness")
        .join(mintx_v3::completeness::FORMAT);
    let index = cache.join("toy_odb12.idx");
    if repair {
        fs::create_dir_all(&cache).unwrap();
        let mut file = fs::File::create(&index).unwrap();
        file.write_all(b"corrupt").unwrap();
        // Give in-place edits a distinct, exactly restorable mtime.
        file.set_modified(std::time::UNIX_EPOCH).unwrap();
    }
    // The archive request runs after the locked cache lookup, before installation.
    toy_versions(dir, &toy_download(dir, change));
    let result = command(dir)
        .env("index", &index)
        .args(["db", "ensure", "completeness", "--lineage", "toy_odb12"])
        .output()
        .unwrap();
    assert_eq!(read(dir, "requests").lines().count(), 2);
    // Only the destination may remain, even when the stub removed it.
    for entry in fs::read_dir(cache).unwrap() {
        assert_eq!(entry.unwrap().path(), index);
    }
    (index, result)
}

#[cfg(unix)]
fn reject_toy_publication(dir: &Path, repair: bool, change: &str, message: &str) -> PathBuf {
    let (index, result) = toy_publication(dir, repair, change);
    let err = String::from_utf8(result.stderr).unwrap();
    assert!(!result.status.success(), "{err}");
    assert!(err.contains(message) && !err.contains("installed"), "{err}");
    index
}

#[cfg(unix)]
#[test]
fn index_publication_rejects_late_symlink() {
    use std::os::unix::fs::symlink;

    for repair in [false, true] {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path();
        let target = dir.join("target");
        fs::write(&target, "keep").unwrap();
        symlink(&target, dir.join("incoming")).unwrap();
        let index = reject_toy_publication(
            dir,
            repair,
            r#"/bin/mv incoming "$index""#,
            "expected regular index file",
        );
        assert_eq!(fs::read_link(&index).unwrap(), target);
        assert_eq!(fs::read(target).unwrap(), b"keep");
    }
}

#[cfg(unix)]
#[test]
fn index_publication_rejects_late_fifo() {
    use std::os::unix::fs::FileTypeExt;

    let tmp = tempfile::tempdir().unwrap();
    let index = reject_toy_publication(
        tmp.path(),
        false,
        r#"/usr/bin/mkfifo "$index""#,
        "expected regular index file",
    );
    assert!(index.symlink_metadata().unwrap().file_type().is_fifo());
}

#[cfg(unix)]
#[test]
fn index_publication_preserves_late_regular_file_on_miss() {
    let tmp = tempfile::tempdir().unwrap();
    let index = reject_toy_publication(
        tmp.path(),
        false,
        r#"printf keep > "$index""#,
        "index appeared",
    );
    assert_eq!(fs::read(index).unwrap(), b"keep");
}

#[cfg(unix)]
#[test]
fn index_publication_preserves_same_size_replacement_on_repair() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    // Replace the inode without changing the file size.
    fs::write(dir.join("incoming"), b"updated").unwrap();
    let index = reject_toy_publication(
        dir,
        true,
        r#"/bin/mv incoming "$index""#,
        "index changed during build",
    );
    assert_eq!(fs::read(index).unwrap(), b"updated");
}

#[cfg(unix)]
#[test]
fn index_publication_preserves_same_size_overwrite_on_repair() {
    let tmp = tempfile::tempdir().unwrap();
    let index = reject_toy_publication(
        tmp.path(),
        true,
        r#"printf updated > "$index""#,
        "index changed during build",
    );
    assert_eq!(fs::read(&index).unwrap(), b"updated");
    assert_ne!(
        index.metadata().unwrap().modified().unwrap(),
        std::time::UNIX_EPOCH
    );
}

#[cfg(unix)]
#[test]
fn index_publication_preserves_overwrite_with_restored_mtime() {
    let tmp = tempfile::tempdir().unwrap();
    let index = reject_toy_publication(
        tmp.path(),
        true,
        r#"printf updated > "$index"
           TZ=UTC0 /usr/bin/touch -m -t 197001010000 "$index""#,
        "index changed during build",
    );
    assert_eq!(fs::read(&index).unwrap(), b"updated");
    assert_eq!(
        index.metadata().unwrap().modified().unwrap(),
        std::time::UNIX_EPOCH
    );
}

#[cfg(unix)]
#[test]
fn index_publication_respects_removal_on_repair() {
    let tmp = tempfile::tempdir().unwrap();
    let index = reject_toy_publication(
        tmp.path(),
        true,
        r#"/bin/rm "$index""#,
        "index changed during build",
    );
    assert_eq!(
        index.symlink_metadata().unwrap_err().kind(),
        std::io::ErrorKind::NotFound
    );
}

#[cfg(unix)]
#[test]
fn index_publication_preserves_resized_file_on_repair() {
    let tmp = tempfile::tempdir().unwrap();
    let index = reject_toy_publication(
        tmp.path(),
        true,
        r#"printf x >> "$index""#,
        "index changed during build",
    );
    assert_eq!(fs::read(index).unwrap(), b"corruptx");
}

#[cfg(unix)]
#[test]
fn index_publication_repairs_unchanged_corrupt_file() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let (_, result) = toy_publication(dir, true, "");
    let err = String::from_utf8(result.stderr).unwrap();
    assert!(result.status.success(), "{err}");
    assert!(
        err.contains("unusable completeness index") && err.contains("installed"),
        "{err}"
    );
    run(
        dir,
        &["db", "ensure", "completeness", "--lineage", "toy_odb12"],
        true,
    );
}

#[cfg(unix)]
#[test]
fn index_publication_rechecks_held_lock_before_repair() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let index = reject_toy_publication(
        dir,
        true,
        "lock=db/locks/completeness_toy_odb12.flock; /bin/mv $lock held; printf keep > $lock",
        "cache lock replaced",
    );
    assert_eq!(fs::read(index).unwrap(), b"corrupt");
    assert_eq!(read(dir, "db/locks/completeness_toy_odb12.flock"), "keep");
}

fn shifted_b() -> String {
    let mut shifted = dna(B);
    shifted.insert(66, 'A');
    shifted
}

#[test]
fn genetic_code_and_frameshift_alignment() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = lineage(dir, true);
    let recoded = A.replace(['L', 'P', 'S', 'K'], "W");
    fs::write(src.join("hmms/0at99.hmm"), hmm("0", &recoded)).unwrap();
    let seq = dna(&recoded)
        .as_bytes()
        .as_chunks::<3>()
        .0
        .iter()
        .map(|c| {
            if c == b"TGG" {
                "TGA"
            } else {
                std::str::from_utf8(c).unwrap()
            }
        })
        .collect::<String>();
    fs::write(
        dir.join("input"),
        format!(">recode\n{seq}\n>shift\n{}\n", shifted_b()),
    )
    .unwrap();
    let mut args = [
        "completeness",
        "-i",
        "input",
        "--lineage",
        "source",
        "--marker-out",
        "hits",
        "-o",
        "sum",
        "--genetic-code",
        "1",
    ];
    run(dir, &args, true);
    assert!(read(dir, "hits")
        .lines()
        .nth(1)
        .unwrap()
        .starts_with("0at99\tM\t"));
    args[10] = "4";
    run(dir, &args, true);
    let hits = read(dir, "hits");
    assert!(hits.contains("0at99\tS\trecode\t1.00000"), "{hits}");
    assert!(hits.contains("1at99\tS\tshift\t"), "{hits}");

    let mut orf = args.to_vec();
    orf.push("--no-codon-rescue");
    run(dir, &orf, true);
    let hits = read(dir, "hits");
    assert!(hits.contains("0at99\tS\trecode\t1.00000"), "{hits}");
    assert!(hits.contains("1at99\tM\t"), "{hits}");
    orf[10] = "1";
    run(dir, &orf, true);
    assert!(read(dir, "hits").contains("0at99\tM\t"));
}

#[test]
fn no_codon_rescue_preserves_plain_copies_and_subset_fragments() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    score_cutoffs(&lineage(dir, true), ["99999", "80", "99999", "99999"]);
    let reverse =
        String::from_utf8(mintx_kmer::reverse_complement_sequence(dna(B).as_bytes())).unwrap();
    let subset = format!(">shift\n{}\n", shifted_b());
    fs::write(dir.join("full"), format!(">plain\nC{reverse}CC\n{subset}")).unwrap();
    fs::write(dir.join("subset"), subset).unwrap();
    let mut args = vec![
        "completeness",
        "-i",
        "full",
        "--lineage",
        "source",
        "--representatives",
        "subset",
        "--marker-out",
        "hits",
        "-o",
        "sum",
    ];
    run(dir, &args, true);
    let rescued = read(dir, "hits");
    let original_summary = read(dir, "sum");
    assert!(rescued.contains(
        "1at99\tD\tplain;shift\t1.00000;1.00000\t199.875;187.875\tS\tshift\t1.00000\t187.875\t"
    ));

    args.extend(["--no-codon-rescue", "-t", "1"]);
    assert!(!run(dir, &args, true).contains("installed"));
    let calls = read(dir, "hits");
    let summary = read(dir, "sum");
    assert!(calls.contains("1at99\tS\tplain\t1.00000\t199.875\tF\tshift\t0.52174\t103.500\t"));
    assert_eq!(calls.lines().next(), rescued.lines().next());
    assert_eq!(summary.lines().next(), original_summary.lines().next());
    let estimator = "mintx-completeness-v4-orf-estimate";
    assert!(calls
        .lines()
        .skip(1)
        .all(|row| row.split('\t').next_back() == Some(estimator)));
    let rows: Vec<Vec<_>> = summary.lines().map(|s| s.split('\t').collect()).collect();
    assert_eq!(&rows[1][..2], ["full", estimator]);
    assert_eq!(&rows[2][..2], ["representatives", estimator]);
    assert_eq!(&rows[1][8..13], ["1", "1", "0", "0", "3"]);
    assert_eq!(&rows[2][8..13], ["0", "0", "0", "1", "3"]);
    assert_eq!(rows[2][18], "1");
    *args.last_mut().unwrap() = "4";
    run(dir, &args, true);
    assert_eq!(read(dir, "hits"), calls);
    assert_eq!(read(dir, "sum"), summary);
}

#[test]
fn long_insertion_requires_ordered_flanks_in_one_orf() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = dir.join("source");
    fs::create_dir_all(src.join("hmms")).unwrap();
    let profile = format!("{A}{B}{C}");
    fs::write(
        src.join("dataset.cfg"),
        "name=single_odb12.2\ncreation_date=2026-05-01\nnumber_of_BUSCOs=1\n",
    )
    .unwrap();
    fs::write(
        src.join("lengths_cutoff"),
        format!("m {} 1\n", profile.len()),
    )
    .unwrap();
    fs::write(src.join("scores_cutoff"), "m 90\n").unwrap();
    fs::write(src.join("hmms/m.hmm"), hmm("m", &profile)).unwrap();
    fs::write(src.join("ancestral"), format!(">m\n{profile}\n")).unwrap();

    let left = dna(&format!("{A}{B}"));
    let right = dna(C);
    let gap = dna(&"G".repeat(300));
    let negatives = format!(
        ">stop\n{left}TAA{gap}{right}\n>reverse_order\n{right}{gap}{left}\n\
         >unrelated\n{left}{gap}{}\n>left\n{left}\n>right\n{right}\n\
         >two_insertions\n{}{gap}{}{gap}{right}\n>too_far\n{left}{gap}{gap}{gap}{right}\n",
        dna(D),
        dna(A),
        dna(B)
    );
    fs::write(dir.join("reps"), &negatives).unwrap();
    fs::write(
        dir.join("full"),
        format!("{negatives}>intact\n{left}{gap}{right}\n"),
    )
    .unwrap();
    let args = [
        "completeness",
        "-i",
        "full",
        "--representatives",
        "reps",
        "--lineage",
        "source",
        "--marker-out",
        "hits",
        "-o",
        "sum",
    ];
    assert!(run(dir, &args, true).contains("installed"));
    let hits = read(dir, "hits");
    assert!(hits.contains("m\tS\tintact\t1.00000\t"), "{hits}");
    assert!(hits.contains("\tF\t"), "{hits}");
    assert!(!run(dir, &args, true).contains("installed"));
    assert_eq!(read(dir, "hits"), hits);

    // The long-insertion retry is entirely within one peptide.
    let mut orf = args.to_vec();
    orf.push("--no-codon-rescue");
    run(dir, &orf, true);
    assert!(read(dir, "hits").contains("m\tS\tintact\t1.00000\t"));
}

#[test]
fn retained_hits_can_be_relabeled_and_reclassified() {
    use mintx_v3::completeness::{Builder, Evidence, Transcript};
    let mut builder = Builder::default();
    for (path, text) in [
        (
            "dataset.cfg",
            "name=single_odb12.2\ncreation_date=2026-05-01\nnumber_of_BUSCOs=1\n".to_owned(),
        ),
        ("lengths_cutoff", format!("m {} 1\n", A.len())),
        ("scores_cutoff", "m 90\n".to_owned()),
        ("hmms/m.hmm", hmm("m", A)),
        ("ancestral", format!(">m\n{A}\n")),
    ] {
        builder.add(path, text).unwrap();
    }
    let index = builder.build(Default::default()).unwrap();
    let mut evidence = Evidence::new(&index, GeneticCode::Standard);
    let full = dna(A);
    // Internal substitutions retain a continuous hit but it loses the
    // relative copy comparison when the exact protein is present.
    let mut weak = A.as_bytes().to_vec();
    for i in (7..40).step_by(4) {
        weak[i] = b'G';
    }
    let second = dna(std::str::from_utf8(&weak).unwrap());
    let partial = dna(&A[..25]);
    let tx = [("exact", &full), ("weak", &second), ("part", &partial)].map(|(id, s)| Transcript {
        id,
        sequence: s.as_bytes(),
        representative: false,
    });
    evidence.extend(&tx, 2, Default::default()).unwrap();
    let weak_hit = &evidence.record("weak").unwrap().hits[0];
    assert!(weak_hit.complete);
    assert_eq!(evidence.calls(false)[0].status, 'S');
    assert_eq!(evidence.calls(true)[0].status, 'M');
    evidence.label("part", true).unwrap();
    assert_eq!(evidence.calls(true)[0].status, 'F');
    evidence.label("weak", true).unwrap();
    assert_eq!(evidence.calls(true)[0].status, 'S');
    assert_eq!(evidence.calls(true)[0].hits[0].0, "weak");
    assert!(evidence.label("unknown", true).is_err());
}

#[test]
fn variant_seeds_recover_substitutions_and_simple_repeats_are_masked() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = lineage(dir, true);
    let mut variant = A.as_bytes().to_vec();
    for i in (4..variant.len()).step_by(5) {
        variant[i] = if variant[i] == b'V' { b'A' } else { b'V' };
    }
    let variant = std::str::from_utf8(&variant).unwrap();
    let repeat = "ACDE".repeat(12);
    fs::write(src.join("hmms/1at99.hmm"), hmm("1", &repeat)).unwrap();
    fs::write(
        dir.join("input"),
        format!(">alternate\n{}\n>simple\n{}\n", dna(variant), dna(&repeat)),
    )
    .unwrap();
    let args = [
        "completeness",
        "--lineage",
        "source",
        "-i",
        "input",
        "-o",
        "summary",
        "--marker-out",
        "calls",
    ];
    run(dir, &args, true);
    assert!(read(dir, "calls").contains("0at99\tM\t"));
    fs::write(
        src.join("ancestral_variants"),
        format!(">0at99_1\n{variant}\n"),
    )
    .unwrap();
    run(dir, &args, true);
    let calls = read(dir, "calls");
    assert!(calls.contains("0at99\tS\talternate"), "{calls}");
    assert!(calls.contains("1at99\tM\t"), "{calls}");
}

#[test]
fn length_tables_by_release_in_directory_and_archive() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let minimum = (A.len() * 4).div_ceil(5);
    assert_ne!(A.len() * 4 % 5, 0);
    let mut shifted = dna(&C[..minimum]);
    shifted.insert(66, 'A');
    fs::write(
        dir.join("input"),
        format!(
            ">at\n{}\n>below\n{}\n>shifted\n{shifted}\n",
            dna(&A[..minimum]),
            dna(&B[..minimum - 1])
        ),
    )
    .unwrap();
    let check = |ok| {
        archive(dir, false);
        let mut calls = Vec::new();
        for source in ["source", "lineage.tar.gz"] {
            let err = run(
                dir,
                &[
                    "completeness",
                    "-i",
                    "input",
                    "--lineage",
                    source,
                    "-o",
                    "sum",
                    "--marker-out",
                    "hits",
                ],
                ok,
            );
            if ok {
                calls.push(read(dir, "hits"));
                assert!(read(dir, "sum").contains("-estimate"));
            } else {
                assert!(err.contains("length"), "{err}");
            }
        }
        if ok {
            assert_eq!(calls[0], calls[1]);
            assert!(calls[0].contains("0at99\tS\tat\t"), "{}", calls[0]);
            assert!(calls[0].contains("1at99\tF\tbelow\t"), "{}", calls[0]);
        }
    };
    for modern in [false, true] {
        let src = lineage(dir, modern);
        score_cutoffs(&src, ["99999", "100", "99999", "99999"]);
        check(true);
        fs::remove_file(src.join("lengths_cutoff")).unwrap();
        check(!modern);
        if !modern {
            let hits = read(dir, "hits");
            assert!(hits.contains("2at99\tS\tshifted\t"), "{hits}");
        }
        let wrong = (0..4)
            .map(|i| format!("{i}at99 40 -2\n"))
            .collect::<String>();
        fs::write(src.join("lengths_cutoff"), wrong).unwrap();
        check(false);
    }
}

fn alternative_reads(dir: &Path) {
    use std::fmt::Write;
    let mut seed = 856u64;
    let mut sequence = |n| {
        (0..n)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(seed >> 62) as usize] as char
            })
            .collect::<String>()
    };
    let shared = sequence(280);
    let plain = format!("{shared}{}", sequence(170));
    let marker = format!("{shared}{}", dna(A));
    let mut reads = String::new();
    for i in 0..8 {
        writeln!(reads, ">a{i}\n{plain}\n>b{i}\n{marker}").unwrap();
    }
    fs::write(dir.join("reads"), reads).unwrap();
}

const REPLAY: &[&str] = &[
    "completeness",
    "-i",
    "full.fa.gz",
    "--lineage",
    "source",
    "--representative-map",
    "groups.gz",
    "--representative-selection",
    "marker-aware",
    "--representatives-out",
    "reranked.fa.gz",
    "--representative-map-out",
    "reranked.tsv.gz",
    "-o",
    "replay.gz",
    "--marker-out",
    "replay-markers.gz",
];

#[test]
fn no_codon_rescue_uses_orf_evidence_for_replay_and_marker_aware_selection() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    score_cutoffs(&lineage(dir, true), ["99999", "80", "99999", "99999"]);
    let records = [
        ("old", "ACGT".repeat(10)),
        ("shift", shifted_b()),
        ("plain", dna(A)),
    ];
    let map = |winner: &str| {
        let mut text = format!("{}\n", mintx_v3::representatives::MAP_HEADER);
        for (id, seq) in &records {
            text.push_str(&format!("{id}\t{winner}\t{}\t0\n", seq.len()));
        }
        text
    };
    let fasta = records
        .each_ref()
        .map(|(id, seq)| format!(">{id}\n{seq}\n"));
    gzip(&dir.join("full.fa.gz"), &fasta.concat());
    gzip(&dir.join("groups.gz"), &map("old"));

    // With rescue both candidates gain one marker, so the first wins.
    // Without it only the intact candidate can gain a complete marker.
    for (selection, orf_only, winner, full, reps) in [
        ("marker-aware", false, 1, "SSMM", "MSMM"),
        ("marker-aware", true, 2, "SFMM", "SMMM"),
        ("standard", true, 0, "SFMM", "MMMM"),
    ] {
        let mut args = REPLAY.to_vec();
        args[8] = selection;
        if orf_only {
            args.push("--no-codon-rescue");
        }
        run(dir, &args, true);
        assert_eq!(read(dir, "reranked.fa.gz"), fasta[winner]);
        assert_eq!(read(dir, "reranked.tsv.gz"), map(records[winner].0));
        let calls = read(dir, "replay-markers.gz");
        for (column, expected) in [(1, full), (5, reps)] {
            let states: String = calls
                .lines()
                .skip(1)
                .map(|row| row.split('\t').nth(column).unwrap())
                .collect();
            assert_eq!(states, expected, "{calls}");
        }
    }
}

#[test]
fn assembly_rejects_cache_parents_before_reading_or_downloading() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    lineage(dir, true);
    fs::write(dir.join("bad"), "invalid FASTA").unwrap();
    for (input, conflict) in [
        (&["-i", "bad"][..], "sample.report.tsv"),
        (&["--long", "bad"], "sample.long-evidence.tsv"),
        (&["-i", "bad", "--long", "bad"], "sample.quant.tsv"),
        (
            &["-i", "ERR42", "--read-source", "ena", "--sra-cache", "runs"],
            "sample.report.tsv",
        ),
    ] {
        let cache = format!("{conflict}/../db");
        let mut args = vec![
            "assemble",
            "-o",
            "sample.fa",
            "--db-dir",
            &cache,
            "--lineage",
            "source",
            "--completeness-out",
            "summary",
        ];
        args.extend(input);
        let err = run(dir, &args, false);
        assert!(
            err.contains(conflict) && err.contains("must be a directory"),
            "{err}"
        );
        assert_eq!(fs::read_dir(dir).unwrap().count(), 2);
    }
}

#[test]
fn assembly_completeness_preserves_catalog_scope_with_default_outputs() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    alternative_reads(dir);
    lineage(dir, true);
    for (name, flags, subset) in [
        ("auto", &[][..], false),
        (
            "standard",
            &["--representative-selection", "standard"],
            false,
        ),
        (
            "named",
            &["--representatives", "named.representatives.fa"],
            true,
        ),
        (
            "aware",
            &["--representative-selection", "marker-aware"],
            true,
        ),
    ] {
        let full = format!("{name}.fa");
        let reps = format!("{name}.representatives.fa");
        let mut assemble = vec![
            "assemble",
            "-i",
            "reads",
            "-o",
            &full,
            "-k",
            "25",
            "--no-orf-branches",
            "--lineage",
            "source",
            "--completeness-out",
            "summary",
            "--marker-out",
            "markers",
        ];
        assemble.extend(flags);
        run(dir, &assemble, true);
        assert_eq!(read(dir, &full).matches('>').count(), 2);
        assert_eq!(read(dir, &reps).matches('>').count(), 1);
        assert!(dir
            .join(format!("{name}.representative-quant.tsv"))
            .is_file());
        let mut check = vec![
            "completeness",
            "-i",
            &full,
            "--lineage",
            "source",
            "-o",
            "check",
            "--marker-out",
            "check-markers",
        ];
        if subset {
            check.extend(["--representatives", &reps]);
        }
        run(dir, &check, true);
        assert_eq!(
            read(dir, "summary").lines().count(),
            2 + usize::from(subset)
        );
        assert_eq!(read(dir, "summary"), read(dir, "check"), "{name}");
        assert_eq!(read(dir, "markers"), read(dir, "check-markers"), "{name}");
    }
}

#[test]
fn assembly_reranks_before_publication_and_quantification() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    alternative_reads(dir);
    let base = [
        "assemble",
        "--no-default-outputs",
        "-i",
        "reads",
        "-k",
        "25",
        "-o",
        "full.fa.gz",
        "--no-orf-branches",
        "--representatives",
        "rep.gz",
        "--representative-map",
        "groups.gz",
        "--representative-quant",
        "totals.gz",
        "--quant-out",
        "quant.gz",
    ];
    let plain = command(dir).args(base).output().unwrap();
    assert!(plain.status.success(), "{plain:?}");
    assert!(!dir.join("db").exists());
    let files = || {
        ["full.fa.gz", "quant.gz", "rep.gz", "groups.gz", "totals.gz"]
            .map(|f| fs::read(dir.join(f)).unwrap())
    };
    let original = files();
    let src = lineage(dir, true);
    let assemble = |selection, threads| {
        let mut args = base.to_vec();
        args.extend([
            "--lineage",
            "source",
            "--completeness-out",
            "sum.gz",
            "--marker-out",
            "markers.gz",
            "--representative-selection",
            selection,
            "-t",
            threads,
        ]);
        run(dir, &args, true);
    };
    assemble("standard", "1");
    assert_eq!(files(), original);
    let groups = read(dir, "groups.gz");
    let totals = read(dir, "totals.gz");
    let old = read(dir, "rep.gz");
    let before = read(dir, "sum.gz");
    assert_eq!(groups.lines().count(), 3, "{groups}");
    assert_eq!(old.matches('>').count(), 1, "{groups}");
    assert_eq!(
        before.lines().nth(2).unwrap().split('\t').nth(8),
        Some("0"),
        "{before}"
    );
    let mut standard = REPLAY.to_vec();
    standard[8] = "standard";
    run(dir, &standard, true);
    assert_eq!(read(dir, "reranked.fa.gz"), old);
    assert_eq!(read(dir, "reranked.tsv.gz"), groups);
    assert_eq!(read(dir, "replay.gz"), before);
    assert_eq!(read(dir, "replay-markers.gz"), read(dir, "markers.gz"));
    run(dir, REPLAY, true);
    assemble("marker-aware", "4");
    run(
        dir,
        &[
            "assemble",
            "-i",
            "reads",
            "-k",
            "25",
            "-o",
            "auto.fa.gz",
            "--no-orf-branches",
            "--lineage",
            "source",
            "--completeness-out",
            "auto.sum.gz",
            "--representative-selection",
            "marker-aware",
        ],
        true,
    );
    for (explicit, inferred) in [
        ("full.fa.gz", "auto.fa.gz"),
        ("sum.gz", "auto.sum.gz"),
        ("rep.gz", "auto.representatives.fa.gz"),
        ("groups.gz", "auto.representative-map.tsv.gz"),
        ("quant.gz", "auto.quant.tsv.gz"),
        ("totals.gz", "auto.representative-quant.tsv.gz"),
    ] {
        assert_eq!(read(dir, explicit), read(dir, inferred), "{inferred}");
    }
    let after = read(dir, "sum.gz");
    assert_eq!(before.lines().nth(1), after.lines().nth(1));
    assert_eq!(
        after.lines().nth(2).unwrap().split('\t').nth(8),
        Some("1"),
        "{after}"
    );
    assert_eq!(original[..2], files()[..2]);
    for (assembled, replayed) in [
        ("sum.gz", "replay.gz"),
        ("markers.gz", "replay-markers.gz"),
        ("groups.gz", "reranked.tsv.gz"),
        ("rep.gz", "reranked.fa.gz"),
    ] {
        assert_eq!(read(dir, assembled), read(dir, replayed));
    }
    let new = read(dir, "rep.gz");
    assert_ne!(old, new);
    assert!(read(dir, "full.fa.gz").contains(&new));
    let winner = new[1..].split_whitespace().next().unwrap();
    let updated = read(dir, "groups.gz");
    for (a, b) in groups.lines().skip(1).zip(updated.lines().skip(1)) {
        let a: Vec<_> = a.split('\t').collect();
        let b: Vec<_> = b.split('\t').collect();
        assert_eq!(a[0], b[0]);
        assert_ne!(a[1], b[1]);
        assert_eq!(b[1], winner);
        assert_eq!(a[2..], b[2..]);
    }
    let new_totals = read(dir, "totals.gz");
    let row = |s: &str| {
        s.lines()
            .nth(1)
            .unwrap()
            .split('\t')
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    let total = row(&new_totals);
    assert_eq!(new_totals.lines().count(), 2);
    assert_eq!(total[0], winner);
    assert_eq!(total[2..5], row(&totals)[2..5]);
    assert_eq!(total[2], "2");
    assert!(total[3].parse::<f64>().unwrap() > 0.);
    let fit = command(dir)
        .args([
            "quant",
            "-i",
            "reads",
            "--transcripts",
            "full.fa.gz",
            "-o",
            "fit",
            "--representative-map",
            "groups.gz",
            "--representative-quant",
            "recount",
        ])
        .output()
        .unwrap();
    assert!(fit.status.success(), "{fit:?}");
    assert_eq!(read(dir, "recount"), new_totals);
    assert_eq!(read(dir, "fit"), read(dir, "quant.gz"));
    run(
        dir,
        &[
            "completeness",
            "-i",
            "full.fa.gz",
            "--representatives",
            "rep.gz",
            "--lineage",
            "source",
            "-o",
            "standalone",
            "--marker-out",
            "hits",
        ],
        true,
    );
    assert_eq!(read(dir, "standalone"), after);
    assert_eq!(read(dir, "hits"), read(dir, "markers.gz"));
    // Replace the only matching profile. A tie keeps every original byte.
    fs::write(src.join("hmms/0at99.hmm"), hmm("0", B)).unwrap();
    assemble("marker-aware", "2");
    assert_eq!(files(), original);
}

#[test]
fn replay_protects_last_copies_and_requires_new_credible_complete_support() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let src = lineage(dir, true);
    score_cutoffs(&src, ["99999", "99999", "99999", "80"]);
    let mut input = String::new();
    let mut rows = Vec::new();
    // Initially x and y both cover A. Choosing b frees one copy. Choosing c
    // would lose the last A, and bd would duplicate B. d is only a fragment.
    let mut weak = D.as_bytes().to_vec();
    for i in (7..40).step_by(4) {
        weak[i] = b'G';
    }
    let weak = dna(std::str::from_utf8(&weak).unwrap());
    let records = [
        ("x", "x", dna(A)),
        ("b", "x", dna(B).to_lowercase().replace('t', "u")),
        ("b2", "x", dna(B)),
        ("y", "y", dna(A)),
        ("c", "y", dna(C)),
        ("z", "z", "ACGT".repeat(10)),
        ("bd", "z", format!("{}TAA{}", dna(B), dna(D))),
        ("d", "z", dna(&D[..25])),
        ("weak", "z", weak),
    ];
    let mut expected = String::new();
    for (id, anchor, seq) in records {
        let record = format!(
            ">{id}  description\tand spaces\r\n{}\r\n{}\r\n",
            &seq[..17],
            &seq[17..]
        );
        input.push_str(&record);
        if matches!(id, "b" | "y" | "z") {
            expected.push_str(&record);
        }
        rows.push(format!("{id}\t{anchor}\t{}\t0\n", seq.len()));
    }
    gzip(&dir.join("full.fa.gz"), &input);
    rows.reverse();
    gzip(
        &dir.join("groups.gz"),
        &format!(
            "{}\n{}",
            mintx_v3::representatives::MAP_HEADER,
            rows.concat()
        ),
    );
    for t in ["1", "3"] {
        let mut args = REPLAY.to_vec();
        args.extend(["-t", t]);
        run(dir, &args, true);
        assert_eq!(read(dir, "reranked.fa.gz"), expected);
        let map = read(dir, "reranked.tsv.gz");
        for line in map.lines().skip(1) {
            let fields: Vec<_> = line.split('\t').collect();
            assert_eq!(
                fields[1],
                match fields[0] {
                    "x" | "b" | "b2" => "b",
                    "y" | "c" => "y",
                    _ => "z",
                }
            );
        }
        let calls = read(dir, "replay-markers.gz");
        assert_eq!(
            calls
                .lines()
                .skip(1)
                .map(|l| l.split('\t').nth(5).unwrap())
                .collect::<String>(),
            "SSMM"
        );
    }
}

fn check_competition(records: &[(&str, &str, &str)], winners: &[&str], statuses: &str) {
    let rows: Vec<_> = records
        .iter()
        .map(|&(id, anchor, seq)| (id, anchor, seq, 0))
        .collect();
    check_selection(&rows, "90", winners, statuses);
}

fn check_selection(
    records: &[(&str, &str, &str, usize)],
    cutoff: &str,
    winners: &[&str],
    statuses: &str,
) {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    score_cutoffs(&lineage(dir, true), [cutoff; 4]);
    let mut fasta = String::new();
    let mut map = format!("{}\n", mintx_v3::representatives::MAP_HEADER);
    for &(id, anchor, seq, orf) in records {
        fasta.push_str(&format!(">{id}\n{seq}\n"));
        map.push_str(&format!("{id}\t{anchor}\t{}\t{orf}\n", seq.len()));
    }
    gzip(&dir.join("full.fa.gz"), &fasta);
    gzip(&dir.join("groups.gz"), &map);
    run(dir, REPLAY, true);
    let calls = read(dir, "replay-markers.gz");
    let selected = read(dir, "reranked.fa.gz");
    assert_eq!(
        selected
            .lines()
            .filter_map(|l| l.strip_prefix('>'))
            .collect::<Vec<_>>(),
        winners,
        "{calls}"
    );
    assert_eq!(
        calls
            .lines()
            .skip(1)
            .map(|l| l.split('\t').nth(5).unwrap())
            .collect::<String>(),
        statuses,
        "{calls}"
    );
}

#[test]
fn replay_protects_only_a_strictly_longer_saved_orf_on_a_fragment_tie() {
    // Both hits score 1271 eighth-bits. Only the 37-residue hit is complete.
    let fragment = dna(&B[2..38]);
    let complete = dna(&B[7..44]);
    for (old, new, winner, statuses) in [
        (30, 29, "old", "MFMM"),
        (1, 0, "old", "MFMM"),
        (30, 30, "new", "MSMM"),
        (29, 30, "new", "MSMM"),
        (0, 0, "new", "MSMM"),
        (0, 1, "new", "MSMM"),
    ] {
        check_selection(
            &[
                ("old", "old", &fragment, old),
                ("new", "old", &complete, new),
            ],
            "90",
            &[winner],
            statuses,
        );
    }
    // A two-unit improvement still counts even though the old fragment
    // would easily compete at another locus. Reverse the scores to block it.
    check_selection(
        &[
            ("old", "old", &dna(&B[4..40]), 30),
            ("new", "old", &complete, 29),
        ],
        "90",
        &["new"],
        "MSMM",
    );
    check_selection(
        &[
            ("old", "old", &fragment, 30),
            ("new", "old", &dna(&B[9..]), 29),
        ],
        "90",
        &["old"],
        "MFMM",
    );
}

#[test]
fn replay_compares_surviving_external_fragments_to_the_incoming_raw_score() {
    // The anchor has the strongest fragment (1271), but improves to 1350.
    // The next fragment must be checked against the external threshold.
    let old = dna(&B[2..38]);
    let complete = dna(&B[6..45]); // 1350 eighth-bits
    let boundary = dna(&B[..31]); // 1080, exactly 80% of 1350
    let weak = dna(&B[..30]);
    // The two close cutoffs set the fragment floor to 1080 and 1081.
    for (other, cutoff, orf, winner, statuses) in [
        (&boundary, "122.72", 29, "old", "MFMM"),
        (&boundary, "122.73", 29, "new", "MSMM"),
        (&weak, "90", 29, "new", "MSMM"),
        (&boundary, "90", 30, "new", "MSMM"),
        (&boundary, "90", 31, "new", "MSMM"),
    ] {
        check_selection(
            &[
                ("old", "old", &old, 30),
                ("new", "old", &complete, orf),
                ("other", "other", other, 0),
                ("unused", "other", &old, 0),
            ],
            cutoff,
            &[winner, "other"],
            statuses,
        );
    }
}

#[test]
fn replay_updates_fragment_competition_after_each_switch_and_preserves_ties() {
    let empty = "ACGT".repeat(30);
    let fragment = dna(&B[..32]);
    let complete = dna(&B[6..45]);
    let a = dna(A);
    let best_b = dna(B);
    let a_fragment = format!("{a}TAA{fragment}");
    // Switching to A can remove the only competing fragment, introduce
    // one, or remove one of two tied fragments from distinct groups.
    for (first, replacement, third, winner, statuses) in [
        (&fragment, &a, &empty, "b", "SSMM"),
        (&empty, &a_fragment, &empty, "second", "SFMM"),
        (&fragment, &a, &fragment, "second", "SFMM"),
    ] {
        check_selection(
            &[
                ("first", "first", first, 0),
                ("a", "first", replacement, 0),
                // Loses the gain tie to a. Its score sets credibility, but
                // the external fragment competes against b's own score.
                ("best_b", "first", &best_b, 0),
                ("second", "second", &empty, 30),
                ("b", "second", &complete, 29),
                ("third", "third", third, 0),
            ],
            "90",
            &["a", winner, "third"],
            statuses,
        );
    }
}

#[test]
fn replay_counts_only_unambiguous_gains_and_keeps_catalog_tie_order() {
    let fragment = dna(&B[2..38]);
    let a = dna(A);
    let bc = format!("{}TAA{}", dna(&B[7..44]), dna(C));
    // C alone justifies switching to bc. The ambiguous B adds no advantage
    // over a, so either candidate wins when it appears first.
    let mut records = [
        ("old", "old", fragment.as_str(), 30),
        ("bc", "old", &bc, 0),
        ("a", "old", &a, 0),
    ];
    check_selection(&records, "90", &["bc"], "MSSM");
    records.swap(1, 2);
    check_selection(&records, "90", &["a"], "SMMM");

    // A provisional winner's fragment cannot discount a later candidate.
    // With no fragment on the anchor, both B and C count.
    check_selection(
        &[
            ("old", "old", &"ACGT".repeat(30), 30),
            ("a", "old", &format!("{a}TAA{fragment}"), 0),
            ("bc", "old", &bc, 0),
        ],
        "90",
        &["bc"],
        "MSSM",
    );
}

#[test]
fn replay_rejects_unmasking_or_replacing_a_filtered_copy() {
    let (a, weak, b) = (dna(A), weak_a(), dna(B));
    // Dropping the best A would expose two tied weak copies.
    check_competition(
        &[
            ("best", "best", &a),
            ("b", "best", &b),
            ("lo1", "lo1", &weak),
            ("lo2", "lo2", &weak),
        ],
        &["best", "lo1", "lo2"],
        "SMMM",
    );
    // Replacing either partner can create a tie without adding a raw copy.
    for (anchor, replacement) in [("best", &weak), ("lo", &a)] {
        check_competition(
            &[
                ("best", "best", &a),
                ("lo", "lo", &weak),
                ("ab", anchor, &format!("{replacement}TAA{b}")),
            ],
            &["best", "lo"],
            "SMMM",
        );
    }
}

#[test]
fn replay_allows_later_safe_equal_or_smaller_gains() {
    let (a, weak) = (dna(A), weak_a());
    let safe = format!("{a}TAA{}", dna(C));
    for unsafe_gain in [dna(B), format!("{}TAA{}", dna(B), dna(D))] {
        check_competition(
            &[
                ("best", "best", &a),
                ("unsafe", "best", &unsafe_gain),
                ("lo1", "lo1", &weak),
                ("lo2", "lo2", &weak),
                ("safe", "best", &safe),
            ],
            &["lo1", "lo2", "safe"],
            "SMSM",
        );
    }
}

#[test]
fn replay_updates_copy_competition_after_each_switch() {
    let (a, weak) = (dna(A), weak_a());
    // Gaining B turns A from D into S. Gaining C must not turn it back into D.
    check_competition(
        &[
            ("first", "first", &a),
            ("b", "first", &dna(B)),
            ("second", "second", &a),
            ("c", "second", &dna(C)),
            ("lo1", "lo1", &weak),
            ("lo2", "lo2", &weak),
        ],
        &["b", "second", "lo1", "lo2"],
        "SSMM",
    );
    // The same transition can happen with no change in raw A counts.
    // The new best masks the other weak A, but a near-full A would compete.
    let near = dna(&A[..A.len() - 1]);
    check_competition(
        &[
            ("lo1", "lo1", &weak),
            ("ab", "lo1", &format!("{a}TAA{}", dna(B))),
            ("lo2", "lo2", &weak),
            ("ac", "lo2", &format!("{near}TAA{}", dna(C))),
        ],
        &["ab", "lo2"],
        "SSMM",
    );
}

#[test]
fn preflight_checks_replay_map_before_creating_cache() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    gzip(&dir.join("full.fa.gz"), ">a\nACTG\n");
    fs::create_dir(dir.join("folder")).unwrap();
    #[cfg(unix)]
    std::os::unix::fs::symlink("missing.tsv", dir.join("dangling.tsv")).unwrap();
    for (map, message) in [
        (
            "missing.tsv",
            "failed to inspect --representative-map missing.tsv",
        ),
        ("folder", "--representative-map folder is a directory"),
        #[cfg(unix)]
        (
            "dangling.tsv",
            "failed to inspect --representative-map dangling.tsv",
        ),
    ] {
        let mut args = REPLAY.to_vec();
        args[4] = "toy_odb12";
        args[6] = map;
        let err = run(dir, &args, false);
        assert!(err.contains(message), "{err}");
        assert!(!err.contains("--no-auto-download-db"), "{err}");
        assert!(!dir.join("db").exists());
        assert!(!dir.join("replay.gz").exists());
    }
}

#[cfg(unix)]
#[test]
fn preflight_follows_symlinks_and_requires_regular_fasta_only_for_replay() {
    use std::os::unix::fs::symlink;

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    lineage(dir, false);
    gzip(&dir.join("input.gz"), ">a\nACTG\n");
    let header = mintx_v3::representatives::MAP_HEADER;
    gzip(&dir.join("map.gz"), &format!("{header}\na\ta\t4\t0\n"));
    symlink("input.gz", dir.join("full.fa.gz")).unwrap();
    symlink("map.gz", dir.join("groups.gz")).unwrap();
    let mut replay = REPLAY.to_vec();
    replay[2] = "/dev/null";
    let err = run(dir, &replay, false);
    assert!(
        err.contains("map replay requires a regular FASTA file"),
        "{err}"
    );
    let args = [
        "completeness",
        "-i",
        "/dev/null",
        "--lineage",
        "source",
        "-o",
        "summary",
    ];
    let err = run(dir, &args, false);
    assert!(err.contains("empty input FASTA"), "{err}");
    assert!(!dir.join("db").exists());
    run(dir, REPLAY, true);
    assert_eq!(read(dir, "reranked.fa.gz"), ">a\nACTG\n");
}

#[test]
fn replay_validates_the_entire_map_and_preserves_destinations() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    lineage(dir, false);
    let header = mintx_v3::representatives::MAP_HEADER;
    gzip(&dir.join("full.fa.gz"), ">a\nACTG\n>b\nGCAA\n");
    let outputs = [
        "replay.gz",
        "reranked.fa.gz",
        "reranked.tsv.gz",
        "replay-markers.gz",
    ];
    for name in outputs {
        gzip(&dir.join(name), "previous");
    }
    for (body, error) in [
        ("a\ta\t4\t0\n", "missing"),
        ("a\ta\t4\t0\na\ta\t4\t0\n", "duplicate"),
        ("a\ta\t4\t0\nb\ta\t5\t0\n", "length"),
        ("a\tb\t4\t0\nb\ta\t4\t0\n", "itself"),
        ("a\ta\t4\t0\nb\tc\t4\t0\n", "unknown"),
        ("a\ta\t4\t0\nc\ta\t4\t0\n", "unknown"),
        ("a\ta\t4\tx\n", "orf_aa"),
        ("a\ta\t4\t0\t0\n", "columns"),
    ] {
        gzip(&dir.join("groups.gz"), &format!("{header}\n{body}"));
        let err = run(dir, REPLAY, false);
        assert!(err.contains(error), "{err}");
        for name in outputs {
            assert_eq!(read(dir, name), "previous");
        }
    }
    gzip(&dir.join("groups.gz"), "invalid header\n");
    assert!(run(dir, REPLAY, false).contains("header"));
    let mut alias = REPLAY.to_vec();
    alias[12] = "./groups.gz";
    assert!(run(dir, &alias, false).contains("aliases"));
    let mut conflict = REPLAY.to_vec();
    conflict.extend(["--representatives", "other"]);
    assert!(run(dir, &conflict, false).contains("cannot be used"));
    let mut missing = REPLAY.to_vec();
    missing.drain(11..13);
    assert!(run(dir, &missing, false).contains("--representative-map-out"));
}

#[test]
fn assembly_validates_completeness_options_and_all_destinations() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    alternative_reads(dir);
    lineage(dir, true);
    fs::write(dir.join("full"), "previous").unwrap();
    let base = [
        "assemble",
        "--no-default-outputs",
        "-i",
        "reads",
        "-o",
        "full",
        "--no-orf-branches",
    ];
    let fail = |flags: &[&str], message: &str| {
        let out = command(dir).args(base).args(flags).output().unwrap();
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(
            !out.status.success() && err.contains(message),
            "{flags:?}: {err}"
        );
        assert_eq!(read(dir, "full"), "previous");
    };
    fail(&["--lineage", "source"], "--completeness-out");
    fail(&["--completeness-out", "sum"], "--lineage");
    fail(&["--marker-out", "markers"], "--completeness-out");
    fail(
        &["--representative-selection", "marker-aware"],
        "--representatives",
    );
    fail(
        &[
            "--representatives",
            "rep",
            "--representative-selection",
            "marker-aware",
        ],
        "--lineage",
    );
    fail(
        &[
            "--lineage",
            "absent_odb12",
            "--no-auto-download-db",
            "--completeness-out",
            "sum",
        ],
        "no valid cached",
    );
    let check = |extras: &[&str], message| {
        let mut args = vec![
            "--lineage",
            "source",
            "--no-auto-download-db",
            "--completeness-out",
            "sum",
        ];
        args.extend(extras);
        fail(&args, message);
    };
    check(&["--orf-starts", "table"], "--orf-starts");
    check(
        &["--no-codon-rescue"],
        "unexpected argument '--no-codon-rescue'",
    );
    check(&["--marker-out", "reads"], "aliases");
    check(&["--marker-out", "source/dataset.cfg"], "overlaps");
    check(
        &["--db-dir", "cache", "--marker-out", "cache/locks/foo"],
        "overlaps",
    );
    check(
        &["--representatives", "rep", "--representative-map", "./sum"],
        "aliases",
    );
    check(
        &[
            "--quant-out",
            "fit",
            "--bootstraps",
            "2",
            "--bootstrap-out",
            "sum",
        ],
        "aliases",
    );
    check(&["--long", "reads", "--long-evidence", "sum"], "aliases");
    check(&["--max-memory", "1"], "budget");
}

#[test]
fn short_hybrid_and_long_only_score_the_final_primary_catalog_without_orfs() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    alternative_reads(dir);
    lineage(dir, true);
    for input in [
        &["-i", "reads", "--no-orf-branches"][..],
        &[
            "-i",
            "reads",
            "--long",
            "reads",
            "--long-combined",
            "extra.gz",
        ],
        &["--long", "reads", "--long-platform", "ont-drna"],
    ] {
        let mut args = vec![
            "assemble",
            "--no-default-outputs",
            "-o",
            "full.fa.gz",
            "--lineage",
            "source",
            "--genetic-code",
            "4",
            "--completeness-out",
            "sum.gz",
            "--marker-out",
            "hits.gz",
        ];
        args.extend(input);
        run(dir, &args, true);
        run(
            dir,
            &[
                "completeness",
                "-i",
                "full.fa.gz",
                "--lineage",
                "source",
                "--genetic-code",
                "4",
                "-o",
                "check",
                "--marker-out",
                "check-hits",
            ],
            true,
        );
        let summary = read(dir, "sum.gz");
        assert_eq!(summary.lines().count(), 2);
        assert_eq!(summary, read(dir, "check"));
        assert_eq!(read(dir, "hits.gz"), read(dir, "check-hits"));
    }
}

#[test]
fn sample_selects_available_lineages_without_using_marker_scores_for_ranking() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::create_dir(dir.join("db")).unwrap();
    for name in [
        "eukaryota_odb12.2",
        "toy_odb12.2",
        "mapped_odb12.2",
        "archaea_odb12.2",
    ] {
        let p = lineage(dir, true);
        let cfg = p.join("dataset.cfg");
        fs::write(
            &cfg,
            fs::read_to_string(&cfg)
                .unwrap()
                .replace("toy_odb12.2", name),
        )
        .unwrap();
        if name == "eukaryota_odb12.2" {
            // Exercise the named offline cache, including its keyed checksum.
            use sha2::{Digest, Sha256};
            let mut builder = mintx_v3::completeness::Builder::default();
            for file in [
                "dataset.cfg",
                "ancestral",
                "ancestral_variants",
                "lengths_cutoff",
                "scores_cutoff",
                "hmms/0at99.hmm",
                "hmms/1at99.hmm",
                "hmms/2at99.hmm",
                "hmms/3at99.hmm",
            ] {
                builder.add(file, read(&p, file)).unwrap();
            }
            // This legal digest also parses as an integer. Keep leading zeros.
            let mut bytes = vec![b'0'; 64];
            builder
                .build(Default::default())
                .unwrap()
                .write(&mut bytes)
                .unwrap();
            let sha = Sha256::new()
                .chain_update(name)
                .chain_update(&bytes)
                .finalize();
            bytes.extend_from_slice(&sha);
            let cache = dir
                .join("db/completeness")
                .join(mintx_v3::completeness::FORMAT);
            fs::create_dir_all(&cache).unwrap();
            fs::write(cache.join(format!("{name}.idx")), bytes).unwrap();
            fs::rename(p, dir.join("archived-source")).unwrap();
        } else {
            fs::rename(p, dir.join("db").join(name)).unwrap();
        }
    }
    let seq = dna(&[A, B, C, D].concat());
    let reads = (0..8)
        .map(|i| format!("@{i}\n{seq}\n+\n{}\n", "I".repeat(seq.len())))
        .collect::<String>();
    fs::write(dir.join("reads.fq"), reads).unwrap();
    fs::write(
        dir.join("nodes.dmp"),
        concat!(
            "1|1|no rank||0|0|1|0|\n2759|1|domain||0|0|1|0|\n",
            "99|2759|species||0|0|6|0|\n2157|1|domain||0|0|11|0|\n"
        ),
    )
    .unwrap();
    fs::write(dir.join("names.dmp"), "99|Toy||scientific name|\n").unwrap();
    fs::write(dir.join("map.tsv"), "99\tmapped_odb12.2\n").unwrap();
    let library = |id| {
        fs::write(dir.join("sample.json"),serde_json::json!({"sample":"sample","library":"A","library_type":"bulk-rna","layout":"SE","taxid":id,
        "runs":[{"id":"R","left":"reads.fq"}]}).to_string()).unwrap()
    };
    library(99);
    let run = |name: &str, extra: &[&str]| {
        command(dir)
            .args([
                "sample",
                "--manifest",
                "sample.json",
                "--taxdump",
                ".",
                "--db-dir",
                "db",
                "-o",
                name,
            ])
            .args(extra)
            .output()
            .unwrap()
    };
    // A supplied DB is authoritative, even when an unrelated entry in
    // the working directory has the selected lineage's name.
    #[cfg(unix)]
    {
        use std::os::unix::fs::symlink;
        let link = dir.join("eukaryota_odb12.2");
        symlink("missing", &link).unwrap();
        let output = run("shadowed", &[]);
        assert!(output.status.success(), "{output:?}");
        assert!(dir.join("shadowed/markers/markers.tsv").is_file());
        fs::remove_file(link).unwrap();

        // The unpacked toy lineage and broad index are both usable. A
        // broken preferred cache entry must not silently fall back to them.
        let preferred = dir
            .join("db/completeness")
            .join(mintx_v3::completeness::FORMAT)
            .join("toy_odb12.2.idx");
        symlink("missing", &preferred).unwrap();
        let output = run("broken", &["--lineage-mode", "specific"]);
        assert!(!output.status.success());
        assert!(String::from_utf8_lossy(&output.stderr).contains("expected regular index file"));
        assert!(!dir.join("broken").exists());
        fs::remove_file(preferred).unwrap();

        symlink("missing", dir.join("db/broken_odb12")).unwrap();
        fs::write(dir.join("dangling.tsv"), "99\tbroken_odb12\n").unwrap();
        let output = run("bad-dir", &["--lineage-map", "dangling.tsv"]);
        assert!(!output.status.success());
        assert!(String::from_utf8_lossy(&output.stderr).contains("invalid lineage directory"));
        assert!(!dir.join("bad-dir").exists());
    }
    for (name, extra, expected) in [
        ("broad", vec![], "eukaryota_odb12.2"),
        ("eukaryota_odb12.2", vec![], "eukaryota_odb12.2"),
        (
            "specific",
            vec!["--lineage-mode", "specific"],
            "toy_odb12.2",
        ),
        ("mapped", vec!["--lineage-map", "map.tsv"], "mapped_odb12.2"),
        ("forced", vec!["--lineage", "toy_odb12.2"], "toy_odb12.2"),
        ("archaea", vec![], "archaea_odb12.2"),
    ] {
        if name == "archaea" {
            library(2157);
        }
        let output = run(name, &extra);
        assert!(output.status.success(), "{output:?}");
        let data: serde_json::Value =
            serde_json::from_str(&read(dir, &format!("{name}/summary.json"))).unwrap();
        for set in ["full", "representatives"] {
            let result = &data["markers"][set];
            assert_eq!(result["lineage"], expected);
            assert_eq!(
                result["genetic_code"],
                if name == "archaea" { 11 } else { 6 }
            );
            assert_eq!(result["n"], 4);
            assert_eq!(result["creation_date"], "2026-01-21");
            assert_eq!(result["source_sha256"].as_str().unwrap().len(), 64);
            if expected == "eukaryota_odb12.2" {
                assert_eq!(result["source_sha256"], "0".repeat(64));
            }
            for status in ["C", "S", "D", "F", "M"] {
                let count = result[status].as_u64().unwrap();
                assert_eq!(
                    result[format!("{status}_pct")].as_f64(),
                    Some(count as f64 * 25.0)
                );
            }
        }
        let calls = read(dir, &format!("{name}/markers/markers.tsv"));
        assert_eq!(calls.lines().count(), 5);
        assert!(
            calls.starts_with("marker_id\tfull_status") && calls.contains("representatives_status")
        );
        if name == "specific" {
            let digest = data["provenance"]["lineage_inventory_sha256"]
                .as_str()
                .unwrap();
            assert_eq!(digest.len(), 64);
            let resume = run(name, &["--lineage-mode", "specific", "--resume"]);
            assert!(resume.status.success(), "{resume:?}");
            assert!(String::from_utf8_lossy(&resume.stderr).contains("verified markers"));
            assert_eq!(calls, read(dir, "specific/markers/markers.tsv"));
            // Adding a recognized HMM must invalidate the completed sample.
            let hmms = dir.join("db/toy_odb12.2/hmms");
            fs::copy(hmms.join("0at99.hmm"), hmms.join("new.hmm")).unwrap();
            let stale = run(name, &["--lineage-mode", "specific", "--resume"]);
            assert!(!stale.status.success());
            assert!(String::from_utf8_lossy(&stale.stderr).contains("stale sample"));
            fs::remove_file(hmms.join("new.hmm")).unwrap();
        }
        if name != "archaea" {
            for file in ["map.tsv", "full.fa", "representatives.fa"] {
                assert_eq!(
                    read(dir, &format!("broad/assembly/{file}")),
                    read(dir, &format!("{name}/assembly/{file}"))
                );
            }
        }
    }
    library(99);
    for (plain, mode) in [("broad", "broad"), ("specific", "specific")] {
        let name = format!("{plain}-gzip");
        let mut flags = vec!["--gzip", "--require-markers", "--lineage-mode", mode];
        #[cfg(any(target_os = "macos", target_os = "linux"))]
        flags.extend(["--max-memory", "128MiB", "--scratch-dir", "."]);
        let output = run(&name, &flags);
        assert!(output.status.success(), "{output:?}");
        let report: serde_json::Value =
            serde_json::from_str(&read(dir, &format!("{name}/summary.json"))).unwrap();
        assert_eq!(report["provenance"]["require_markers"], true);
        assert_eq!(report["markers"]["status"], "assessed");
        for table in ["completeness.tsv", "markers.tsv"] {
            assert_eq!(
                read(dir, &format!("{plain}/markers/{table}")),
                read(dir, &format!("{name}/markers/{table}.gz"))
            );
            assert!(!dir.join(format!("{name}/markers/{table}")).exists());
        }
        flags.push("--resume");
        let result = run(&name, &flags);
        assert!(result.status.success(), "{result:?}");
        assert!(String::from_utf8_lossy(&result.stderr).contains("verified markers"));
        flags.retain(|flag| *flag != "--require-markers");
        let stale = run(&name, &flags);
        assert!(!stale.status.success());
        assert!(String::from_utf8_lossy(&stale.stderr).contains("stale sample"));
    }
    library(1234);
    fs::write(dir.join("exact.tsv"), "1234\tmapped_odb12.2\n").unwrap();
    let output = run(
        "unresolved",
        &[
            "--lineage-map",
            "exact.tsv",
            "--organism",
            "eukaryote",
            "--genetic-code",
            "6",
        ],
    );
    assert!(output.status.success(), "{output:?}");
    let data: serde_json::Value =
        serde_json::from_str(&read(dir, "unresolved/summary.json")).unwrap();
    assert_eq!(data["provenance"]["taxonomy"]["status"], "unavailable");
    assert_eq!(data["markers"]["full"]["lineage"], "mapped_odb12.2");
    assert_eq!(data["markers"]["representatives"]["genetic_code"], 6);
    library(2157);
    fs::write(dir.join("bad-map.tsv"), "0\ttoy_odb12.2\n").unwrap();
    let invalid = run("invalid", &["--lineage-map", "bad-map.tsv"]);
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("positive taxid"));
    assert!(!dir.join("db/locks").exists());
    let missing = run("absent", &["--lineage", "missing_odb12"]);
    assert!(!missing.status.success());
    assert!(String::from_utf8_lossy(&missing.stderr).contains("explicit lineage unavailable"));
}

#[test]
fn plant_sample_assesses_consensus_and_graph_representatives_with_offline_markers() {
    use serde_json::{json, Value};
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::create_dir(d.join("db")).unwrap();
    for name in ["eukaryota_odb12.2", "viridiplantae_odb12.2"] {
        let p = lineage(d, true);
        let cfg = p.join("dataset.cfg");
        fs::write(
            &cfg,
            fs::read_to_string(&cfg)
                .unwrap()
                .replace("toy_odb12.2", name),
        )
        .unwrap();
        fs::rename(p, d.join("db").join(name)).unwrap();
    }
    fs::write(d.join("nodes.dmp"),
        "1|1|no rank||0|0|1|0|\n2759|1|domain||0|0|1|0|\n33090|2759|clade||0|0|0|1|\n3702|33090|species||0|0|0|1|\n").unwrap();
    fs::write(
        d.join("names.dmp"),
        "3702|Arabidopsis thaliana||scientific name|\n33090|Viridiplantae||scientific name|\n",
    )
    .unwrap();
    // The native scanner retains one winning profile per ORF.
    let seq = [A, B, C, D].map(|aa| format!("{}TAA", dna(aa))).concat();
    fs::write(d.join("long.fa"), format!(">read\n{seq}\n").repeat(4)).unwrap();
    fs::write(
        d.join("short.fq"),
        format!("@q\n{seq}\n+\n{}\n", "I".repeat(seq.len())).repeat(8),
    )
    .unwrap();
    for hybrid in [false, true] {
        let mut m = json!({"sample":"leaf","taxid":3702,"library_type":"bulk-rna",
            "long":{"library":"L","platform":"ont-cdna","runs":[{"id":"r","path":"long.fa"}]}});
        if hybrid {
            m["short"] = json!({"library":"S","layout":"SE","runs":[{"id":"q","left":"short.fq"}]});
        }
        fs::write(d.join("sample.json"), m.to_string()).unwrap();
        for (mode, expected) in [
            ("broad", "eukaryota_odb12.2"),
            ("specific", "viridiplantae_odb12.2"),
        ] {
            let out = format!("{mode}-{hybrid}");
            let mut cmd = command(d);
            cmd.args([
                "sample",
                "--manifest",
                "sample.json",
                "--taxdump",
                ".",
                "--require-markers",
                "--gzip",
                "--db-dir",
                "db",
                "-o",
                &out,
            ]);
            if mode == "specific" {
                cmd.args(["--lineage-mode", "specific"]);
            }
            let run = cmd.output().unwrap();
            assert!(run.status.success(), "{run:?}");
            let s: Value = serde_json::from_str(&read(d, &format!("{out}/summary.json"))).unwrap();
            assert_eq!(
                s["markers"]["selection"],
                if hybrid { "standard" } else { "long-quant" }
            );
            for set in ["full", "representatives"] {
                let result = &s["markers"][set];
                assert_eq!(result["lineage"], expected);
                assert_eq!(result["genetic_code"], 1);
                assert_eq!(result["n"], 4);
                assert_eq!(result["C"], 4);
            }
            assert_eq!(
                read(d, &format!("{out}/markers/markers.tsv.gz"))
                    .lines()
                    .count(),
                5
            );
            let resume = cmd.arg("--resume").output().unwrap();
            assert!(resume.status.success(), "{resume:?}");
        }
    }
}
