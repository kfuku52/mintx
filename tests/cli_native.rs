use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::Command;

use flate2::{write::GzEncoder, Compression};

const PEPTIDE: &str = "ACDEFGHIKLMNPQRSTVWY";

fn dna(peptide: &str) -> String {
    let codons = [
        "GCT", "TGT", "GAT", "GAG", "TTC", "GGC", "CAT", "ATT", "AAA", "TTG", "ATG", "AAC", "CCT",
        "CAG", "CGA", "AGC", "ACA", "GTG", "TGG", "TAT",
    ];
    peptide
        .chars()
        .map(|aa| PEPTIDE.find(aa).map_or("NNN", |i| codons[i]))
        .collect()
}

fn reverse(nt: &str) -> String {
    nt.bytes()
        .rev()
        .map(|c| mintx_kmer::complement_base(c) as char)
        .collect()
}

fn run(dir: &Path, db: &str, extra: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args([
            "swissprot",
            "annotate",
            "--mode",
            "native",
            "--query",
            "tx.fa",
            "--swissprot-fasta",
            db,
            "--no-auto-download-db",
            "--diamond-bin",
            "missing-diamond",
            "--evidence-out",
            "out/hits.tsv",
        ])
        .args(extra)
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    fs::read_to_string(dir.join("out/hits.tsv")).unwrap()
}

#[test]
fn gapped_forward_and_reverse_full_statistics_and_summary() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mut db = GzEncoder::new(
        fs::File::create(dir.join("db.fa.gz")).unwrap(),
        Compression::fast(),
    );
    writeln!(db, ">sp|P1|TEST Example\tprotein\nPP{PEPTIDE}PP").unwrap();
    db.finish().unwrap();

    // Frame 2, trimmed flanks, three inserted glycines and Q -> E.
    let nt = format!("N{}TT", dna("XACDEFGHIKGGGLMNPERSTVWYX"));
    fs::write(dir.join("tx.fa"), format!(">forward description\n{nt}\n")).unwrap();
    fs::write(
        dir.join("other.fa"),
        format!(">rev\n{}\n>empty\nNNNNN\n", reverse(&nt)),
    )
    .unwrap();
    let primary = run(
        dir,
        "db.fa.gz",
        &["--candidate-fasta", "alt=other.fa", "--threads", "2"],
    );
    let candidate = fs::read_to_string(dir.join("other.fa.swissprot.tsv")).unwrap();
    for (output, name, start, end, frame) in [
        (&primary, "forward", "5", "73", "2"),
        (&candidate, "rev", "74", "6", "-2"),
    ] {
        assert_eq!(output.lines().count(), 1, "{output}");
        let fields: Vec<_> = output.trim_end().split('\t').collect();
        assert_eq!(fields.len(), 14);
        assert_eq!(
            fields[..10],
            [
                name,
                "sp|P1|TEST",
                "82.609",
                "23",
                "1",
                "1",
                start,
                end,
                "3",
                "22"
            ]
        );
        // Diagonal sum 116, E/Q scores 2 instead of 5, gap costs 11+3.
        // Raw score 99, 152 translated residues, 24 database residues.
        let e = fields[10].parse::<f64>().unwrap();
        let bits = fields[11].parse::<f64>().unwrap();
        assert!((e - 4.956015389e-10).abs() < 1e-16);
        assert!((bits - 42.7429903).abs() < 1e-6);
        assert_eq!(fields[12..], [frame, "sp|P1|TEST Example protein"]);
    }

    let summary = fs::read_to_string(dir.join("tx.fa.swissprot.candidates.tsv")).unwrap();
    let rows: Vec<_> = summary
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .collect();
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[1][..3], ["alt", "rev", "78"]);
    assert_eq!(rows[1][4..8], ["1", "P1", "P1", "sp|P1|TEST"]);
    assert_eq!(
        rows[1][13..],
        [
            "69",
            "0.884615",
            "20",
            "3",
            "22",
            "true",
            "-2",
            "true",
            "strong_unique"
        ]
    );
    assert_eq!(rows[2][21], "no_hit");
}

#[test]
fn top_five_distinct_subjects_and_all_frames_are_thread_independent() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let db: String = ["z", "d", "b", "a", "c", "a", "e"]
        .iter()
        .enumerate()
        .map(|(i, id)| format!(">{id} record {i}\n{PEPTIDE}\n"))
        .collect();
    fs::write(dir.join("db.fa"), db).unwrap();
    // TAA encodes Q in table 6. Force the same translation in each frame.
    let coding = format!("{}TAA{}", dna("ACDEFGHIKLMNP"), dna("RSTVWY"));
    let mut query = String::new();
    for offset in 0..3 {
        let nt = format!("{}{coding}", "N".repeat(offset));
        query.push_str(&format!(">f{offset}\n{nt}\n>r{offset}\n{}\n", reverse(&nt)));
    }
    fs::write(dir.join("tx.fa"), query).unwrap();
    let one = run(
        dir,
        "db.fa",
        &["--diamond-threads", "1", "--genetic-code", "6"],
    );
    let many = run(dir, "db.fa", &["--threads", "4", "--genetic-code", "6"]);
    assert_eq!(one, many);
    assert_eq!(one.lines().count(), 30);
    for (i, line) in one.lines().enumerate() {
        let fields: Vec<_> = line.split('\t').collect();
        let group = i / 5;
        let frame = [1, -1, 2, -2, 3, -3][group];
        assert_eq!(fields[0], ["f0", "r0", "f1", "r1", "f2", "r2"][group]);
        assert_eq!(fields[1], ["a", "b", "c", "d", "e"][i % 5]);
        let record = [3, 2, 4, 1, 6][i % 5];
        assert_eq!(fields[13], format!("{} record {record}", fields[1]));
        assert_eq!(fields[2..6], ["100.000", "20", "0", "0"]);
        assert_eq!(fields[12], frame.to_string());
        assert!(fields[10].parse::<f64>().unwrap() <= 1e-5);
    }
}

#[test]
fn ambiguity_is_not_an_identity_and_controls_do_not_seed_hits() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let repeat = "AGLTSRPK".repeat(60);
    fs::write(
        dir.join("db.fa"),
        format!(
            ">real\n{PEPTIDE}\n>repeat\n{repeat}\n>poly\n{}\n>short_repeat\nWWWWWWWWW\n",
            "K".repeat(500)
        ),
    )
    .unwrap();
    let controls = format!(
        ">unknown\n{}\n>repeat\n{}\n>homopolymer\n{}\n>shuffle\n{}\n>short\nAT\n>short_repeat\n{}\n",
        "N".repeat(1500),
        dna(&repeat),
        "A".repeat(1500),
        dna("YHCNGQPEMWTIVLDSKRAF"),
        dna("WWWWWWWWW")
    );
    fs::write(dir.join("tx.fa"), &controls).unwrap();
    assert_eq!(run(dir, "db.fa", &[]), "");
    let partial = dna("ACDEFGHIKXMNPQRSTVWY");
    fs::write(
        dir.join("tx.fa"),
        format!("{controls}>partial\n{partial}\n"),
    )
    .unwrap();
    let output = run(dir, "db.fa", &["--threads", "0"]);
    assert_eq!(output.lines().count(), 1, "{output}");
    let fields: Vec<_> = output.trim_end().split('\t').collect();
    assert_eq!(
        fields[..10],
        ["partial", "real", "95.000", "20", "1", "0", "1", "60", "1", "20"]
    );
}

#[test]
fn common_seeds_need_diagonal_support_and_significant_alignment() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    // Every word exceeds the posting limit. Nearby short subjects must not
    // overwrite one another's diagonal votes. The 12-aa prefix alone has
    // multiple matching seeds but misses the E-value cutoff in this database.
    let db: String = (0..1500)
        .map(|i| format!(">p{i:04}\n{PEPTIDE}\n"))
        .collect();
    fs::write(dir.join("db.fa"), db).unwrap();
    fs::write(
        dir.join("tx.fa"),
        format!(">short\n{}\n>full\n{}\n", dna(&PEPTIDE[..12]), dna(PEPTIDE)),
    )
    .unwrap();
    let output = run(dir, "db.fa", &[]);
    let subjects: Vec<_> = output
        .lines()
        .map(|line| {
            let mut fields = line.split('\t');
            assert_eq!(fields.next(), Some("full"));
            fields.next().unwrap()
        })
        .collect();
    assert_eq!(subjects, ["p0000", "p0001", "p0002", "p0003", "p0004"]);
}

#[test]
fn isolated_seed_support_cutoffs_include_the_last_posting() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let tail = "APVHSNQEILRGTDCMFKAYSQELDTRPNAVIHGMFSKPQRNLSIYCTDEAG";
    let short = dna(&format!("GFPIRKTXWCAWDFHKW{}", &tail[..8]));
    let long = dna(&format!("GFPIRKTXWCAWDFHKW{tail}"));
    fs::write(
        dir.join("tx.fa"),
        format!(">short\n{short}\n>long\n{long}\n"),
    )
    .unwrap();

    // Only the nine residues between Xs can seed. All subjects have the
    // same key and enough flanking matches to pass significance. The four
    // support positions score 3 in the controls and 4, 5, 6 in the tail.
    for count in [16, 17, 128, 129] {
        let mut db: String = (0..count - 3)
            .map(|i| format!(">d{i:03}\nGFPIRKTXWCGWDLHCWXAPVHSNQ\n"))
            .collect();
        for (id, word) in [
            ("four", "WCSWDLHCW"),
            ("five", "WCSWDLHGW"),
            ("six", "WCSWDLHAW"),
        ] {
            db.push_str(&format!(">{id}\nGFPIRKTX{word}XAPVHSNQ\n"));
        }
        fs::write(dir.join("db.fa"), db).unwrap();
        let output = run(dir, "db.fa", &["--threads", "2"]);
        let hits: Vec<_> = output
            .lines()
            .map(|line| {
                let mut fields = line.split('\t');
                (fields.next().unwrap(), fields.next().unwrap())
            })
            .collect();
        let mut expected = Vec::new();
        for query in ["short", "long"] {
            let ids: &[&str] = match count {
                16 => &["six", "five", "four", "d000", "d001"],
                129 if query == "short" => &[],
                129 => &["six"],
                _ => &["six", "five", "four"],
            };
            expected.extend(ids.iter().map(|&id| (query, id)));
        }
        assert_eq!(hits, expected, "{count} postings");
    }
}

#[test]
fn composition_bias_discounts_a_shuffle_but_keeps_short_and_gapped_matches() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    // Synthetic hydrophobic sequence. Stride 13 permutes all 160 residues.
    // Without composition adjustment the shuffle scores 141 raw (58.92 bits),
    // well above the shorter exact match's 98 raw (42.36 bits).
    let biased = "LFIIVVITILSAIILSISASVVGSGLIVSFIVSGTSLLAIVSFIIVLFVVVGAIISVTVFLFVGSGGVFFVVVIVIVFVI\
                  ILVSTVTAVIAALLSALLLFIIFFASTSILVFISTVVFVFSVVGLALTLSISLILVTIGSLVLLGTSIGLTFTLTFILGF";
    let shuffled: String = (0..biased.len())
        .map(|i| biased.as_bytes()[13 * i % biased.len()] as char)
        .collect();
    let inserted = format!("{}RRE{}", &biased[..80], &biased[80..]);
    let short = &PEPTIDE[..18];
    fs::write(
        dir.join("db.fa"),
        format!(">long\n{biased}\n>short\n{short}\n"),
    )
    .unwrap();
    fs::write(
        dir.join("tx.fa"),
        format!(
            ">shuffle\n{}\n>insertion\n{}\n>exact\n{}\n",
            dna(&shuffled),
            dna(&inserted),
            dna(short)
        ),
    )
    .unwrap();

    let output = run(dir, "db.fa", &[]);
    let hits: Vec<_> = output
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .collect();
    assert_eq!(hits.len(), 2, "{output}");
    assert_eq!(
        hits[0][..10],
        [
            "insertion",
            "long",
            "98.160",
            "163",
            "0",
            "1",
            "1",
            "489",
            "1",
            "160"
        ]
    );
    // M(0.3176 / 2) = 1.057706 gives a penalty of 0.176645 per pair.
    // The full gap cost gives floor(713 / 2 - 160 * 0.176645) - 14 = 314.
    assert_eq!(hits[0][10..12], ["2.763007e-33", "125.560899"]);
    assert_eq!(
        hits[1][..10],
        ["exact", "short", "100.000", "18", "0", "0", "1", "54", "1", "18"]
    );
    assert_eq!(hits[1][11], "42.357791");
}
