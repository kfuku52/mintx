//! Exercise the CLI with no tools on PATH or network access.
use flate2::{write::GzEncoder, Compression};
use std::{
    fs,
    io::{Read, Write},
    path::Path,
    process::Command,
};

const PROTEINS: &str = ">sp|P12345|TEST Synthetic protein\nACDEFGHIKLMNPQRSTVWY\n";
// TAA is glutamine in code 6. Both alternatives contain this coding segment.
const CODING: &str = "GCTTGTGATGAGTTCGGCCATATTAAATTGATGAACCCTTAACGAAGCACAGTGTGGTAT";
const SHORT: &str =
    "assemble --no-default-outputs -i reads.fa -o full.fa.gz -k 25 --no-orf-branches -t 2";
const NATIVE: &str = "--annotation-out results/hits.tsv --annotation-mode native \
                      --no-auto-download-db --genetic-code 6";
const LOCAL: &str = "--swissprot-fasta proteins.fa.gz";

fn cli(dir: &Path, args: &[&str]) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_mintx"));
    command
        .current_dir(dir)
        .env("PATH", "")
        .env("MINTX_DB_DIR", dir.join("default-db"))
        .env("MINTX_CURL", dir.join("transport"))
        .args(args.iter().flat_map(|s| s.split_ascii_whitespace()));
    command
}

fn run(dir: &Path, args: &[&str], ok: bool) -> String {
    let out = cli(dir, args).output().unwrap();
    let err = String::from_utf8(out.stderr).unwrap();
    assert_eq!(out.status.success(), ok, "{args:?}\n{err}");
    err
}

fn gzip(path: &Path, data: &[u8]) {
    let mut gz = GzEncoder::new(fs::File::create(path).unwrap(), Compression::fast());
    gz.write_all(data).unwrap();
    gz.finish().unwrap();
}

fn read(dir: &Path, name: &str) -> String {
    let mut s = String::new();
    mintx_io::open_text(&dir.join(name))
        .unwrap()
        .read_to_string(&mut s)
        .unwrap();
    s
}

fn fixture() -> tempfile::TempDir {
    let dir = tempfile::tempdir().unwrap();
    let mut seed = 856u64;
    let mut dna = |n| {
        (0..n)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(seed >> 62) as usize] as char
            })
            .collect::<String>()
    };
    let shared = format!("{}{CODING}{}", dna(110), dna(110));
    let a = format!("{shared}{}", dna(170));
    let b = format!("{shared}{}", dna(140));
    let reads: String = (0..8)
        .map(|i| format!(">a{i}\n{a}\n>b{i}\n{b}\n"))
        .collect();
    fs::write(dir.path().join("reads.fa"), reads).unwrap();
    gzip(&dir.path().join("proteins.fa.gz"), PROTEINS.as_bytes());
    dir
}

fn check_hits(dir: &Path, query: &str) {
    let hits = read(dir, "results/hits.tsv");
    let fasta = read(dir, query);
    let ids: Vec<_> = fasta
        .lines()
        .filter_map(|l| l.strip_prefix('>'))
        .map(|h| h.split_whitespace().next().unwrap())
        .collect();
    assert!(!ids.is_empty());
    assert_eq!(hits.lines().count(), ids.len(), "{hits}");
    for (row, id) in hits.lines().zip(ids) {
        let fields: Vec<_> = row.split('\t').collect();
        assert_eq!(fields.len(), 14);
        assert_eq!(&fields[..4], &[id, "sp|P12345|TEST", "100.000", "20"]);
    }
}

#[test]
fn native_annotation_gzip_round_trips_the_plain_tsv() {
    let tmp = fixture();
    let dir = tmp.path();
    run(dir, &[SHORT, NATIVE, LOCAL], true);
    check_hits(dir, "full.fa.gz");
    let plain = read(dir, "results/hits.tsv");

    for path in ["results/hits.tsv.gz", "results/hits.TSV.GZ"] {
        let flags = NATIVE.replace("results/hits.tsv", path);
        run(dir, &[SHORT, &flags, LOCAL], true);
        assert!(fs::read(dir.join(path)).unwrap().starts_with(b"\x1f\x8b"));
        assert_eq!(read(dir, path), plain);
    }
}

#[test]
fn native_search_only_narrows_for_explicit_representatives() {
    let tmp = fixture();
    let dir = tmp.path();
    run(
        dir,
        &[
            "assemble -i reads.fa -o auto.fa.gz -k 25 --no-orf-branches",
            NATIVE,
            LOCAL,
        ],
        true,
    );
    assert_eq!(read(dir, "auto.fa.gz").matches('>').count(), 2);
    assert_eq!(
        read(dir, "auto.representatives.fa.gz").matches('>').count(),
        1
    );
    assert!(dir.join("auto.representative-quant.tsv.gz").is_file());
    check_hits(dir, "auto.fa.gz");
    run(
        dir,
        &[
            "assemble -i reads.fa -o named.fa.gz -k 25 --no-orf-branches",
            "--representatives named.representatives.fa.gz",
            NATIVE,
            LOCAL,
        ],
        true,
    );
    assert_eq!(read(dir, "named.fa.gz"), read(dir, "auto.fa.gz"));
    assert_eq!(
        read(dir, "named.representatives.fa.gz"),
        read(dir, "auto.representatives.fa.gz")
    );
    assert!(dir.join("named.representative-quant.tsv.gz").is_file());
    check_hits(dir, "named.representatives.fa.gz");
    run(
        dir,
        &[
            "assemble -i reads.fa -o all.fa -k 25 --no-orf-branches --no-representatives",
            NATIVE,
            LOCAL,
        ],
        true,
    );
    assert_eq!(read(dir, "auto.fa.gz"), read(dir, "all.fa"));
    check_hits(dir, "all.fa");
}

#[test]
fn native_matches_standalone_on_final_representatives_without_changing_assembly() {
    let tmp = fixture();
    let dir = tmp.path();
    let reps = "--representatives rep.fa.gz --representative-map groups.tsv --quant-out quant.tsv";
    run(dir, &[SHORT, reps, "--genetic-code 6"], true);
    let files = || {
        ["full.fa.gz", "rep.fa.gz", "groups.tsv", "quant.tsv"]
            .map(|f| fs::read(dir.join(f)).unwrap())
    };
    let before = files();
    assert_eq!(read(dir, "full.fa.gz").matches('>').count(), 2);
    assert_eq!(read(dir, "rep.fa.gz").matches('>').count(), 1);
    assert!(!dir.join("results").exists());
    run(dir, &[SHORT, reps, NATIVE, LOCAL], true);
    assert_eq!(files(), before);
    check_hits(dir, "rep.fa.gz");
    run(
        dir,
        &[
            "swissprot annotate --mode native --query rep.fa.gz --genetic-code 6",
            "--threads 2 --evidence-out standalone.tsv --no-auto-download-db",
            "--candidate-fasta all=full.fa.gz --candidate-summary summary.tsv",
            LOCAL,
        ],
        true,
    );
    assert_eq!(read(dir, "results/hits.tsv"), read(dir, "standalone.tsv"));
    let summary = read(dir, "summary.tsv");
    assert_eq!(summary.lines().count(), 3);
    for row in summary.lines().skip(1) {
        assert_eq!(row.split('\t').nth(3), Some("full.fa.gz.swissprot.tsv"));
    }
    assert_eq!(read(dir, "full.fa.gz.swissprot.tsv").lines().count(), 2);
    assert!(!dir.join("default-db").exists());
}

const OFFLINE_ANNOTATE: &str = "swissprot annotate --db-dir db --no-auto-download-db";

#[test]
fn standalone_gzip_round_trips_evidence_and_candidate_summary() {
    let tmp = fixture();
    let dir = tmp.path();
    fs::write(dir.join("alt.fa"), format!(">alt\n{CODING}\n")).unwrap();
    let annotate = |outputs: &str| {
        run(
            dir,
            &[
                OFFLINE_ANNOTATE,
                "--mode native --query reads.fa --genetic-code 6 --candidate-fasta alt=alt.fa",
                LOCAL,
                outputs,
            ],
            true,
        );
    };
    annotate("--evidence-out hits.tsv --candidate-summary summary.tsv");
    let hits = read(dir, "hits.tsv");
    let summary = read(dir, "summary.tsv");
    assert!(hits.contains("sp|P12345|TEST"));
    assert!(summary.contains("\talt.fa.swissprot.tsv\t"));

    annotate("--evidence-out hits.tsv.gz");
    assert_eq!(read(dir, "hits.tsv.gz"), hits);
    assert_eq!(read(dir, "reads.fa.swissprot.candidates.tsv"), summary);

    annotate("--evidence-out hits.TSV.GZ --candidate-summary summary.tsv.gz");
    for (path, plain) in [("hits.TSV.GZ", hits), ("summary.tsv.gz", summary)] {
        assert!(fs::read(dir.join(path)).unwrap().starts_with(b"\x1f\x8b"));
        assert_eq!(read(dir, path), plain);
    }
}

#[cfg(unix)]
#[test]
fn candidate_summary_keeps_the_evidence_path_in_one_tsv_field() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let candidate = "new\tcolumn\rnext\nline.fa";
    for name in ["query.fa", "proteins.fa", candidate] {
        fs::write(dir.join(name), ">placeholder\nX\n").unwrap();
    }
    let out = cli(
        dir,
        &[
            OFFLINE_ANNOTATE,
            "--mode native --query query.fa --swissprot-fasta proteins.fa",
            "--candidate-summary summary.tsv --candidate-fasta",
        ],
    )
    .arg(format!("alt={candidate}"))
    .output()
    .unwrap();
    assert!(out.status.success(), "{out:?}");
    assert!(dir.join(format!("{candidate}.swissprot.tsv")).is_file());

    let summary = read(dir, "summary.tsv");
    let rows: Vec<_> = summary.lines().collect();
    assert_eq!(rows.len(), 2, "{summary:?}");
    let header: Vec<_> = rows[0].split('\t').collect();
    let fields: Vec<_> = rows[1].split('\t').collect();
    assert_eq!(header.len(), 22);
    assert_eq!(fields.len(), header.len());
    assert_eq!(header[3], "evidence_path");
    assert_eq!(fields[3], "new column next line.fa.swissprot.tsv");
}

#[test]
fn standalone_query_is_checked_before_cache_or_output_writes() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::create_dir(dir.join("query")).unwrap();
    fs::write(dir.join("output.tsv"), "previous").unwrap();
    let annotate = |mode: &str, query: &str, ok| {
        let outputs = "--evidence-out output.tsv --candidate-summary new/summary.tsv";
        let err = run(
            dir,
            &[OFFLINE_ANNOTATE, "--mode", mode, "--query", query, outputs],
            ok,
        );
        assert!(!dir.join("db").exists());
        assert!(!dir.join("new").exists());
        assert_eq!(read(dir, "output.tsv"), "previous");
        err
    };
    for mode in ["native", "sketch", "annotate"] {
        let err = annotate(mode, "query", false);
        assert!(
            err.contains("query FASTA query is not a regular file"),
            "{err}"
        );
    }
    let err = annotate("native", "missing.fa", false);
    assert!(
        err.contains("Swiss-Prot annotate mode requires an existing query FASTA at missing.fa"),
        "{err}"
    );
    annotate("off", "query", true);
    assert!(dir.join("query").is_dir());
}

#[cfg(unix)]
#[test]
fn standalone_query_rejects_pipes_and_reports_inspection_errors() {
    use std::os::unix::fs::{symlink, FileTypeExt};

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let pipe = dir.join("pipe");
    assert!(Command::new("mkfifo")
        .arg(&pipe)
        .status()
        .unwrap()
        .success());
    symlink("pipe", dir.join("link")).unwrap();
    symlink("loop", dir.join("loop")).unwrap();
    // Keep a writer present in case a regression opens the FIFO during preflight.
    let _guard = fs::OpenOptions::new()
        .read(true)
        .write(true)
        .open(&pipe)
        .unwrap();
    let native = "--mode native --evidence-out out/hits --query";
    for (query, message) in [
        ("pipe", "query FASTA pipe is not a regular file"),
        ("link", "query FASTA link is not a regular file"),
        ("loop", "failed to inspect Swiss-Prot query FASTA loop"),
    ] {
        let err = run(dir, &[OFFLINE_ANNOTATE, native, query], false);
        assert!(err.contains(message), "{err}");
        assert!(!dir.join("db").exists());
        assert!(!dir.join("out").exists());
    }
    assert!(pipe.symlink_metadata().unwrap().file_type().is_fifo());
    assert_eq!(fs::read_link(dir.join("link")).unwrap(), Path::new("pipe"));
}

#[cfg(unix)]
#[test]
fn standalone_query_rejection_precedes_diamond_and_staging() {
    let tmp = fixture();
    let dir = tmp.path();
    fs::create_dir(dir.join("query")).unwrap();
    executable(&dir.join("tool"), "echo invoked > called");
    let err = run(
        dir,
        &[
            OFFLINE_ANNOTATE,
            LOCAL,
            "--query query --diamond-bin ./tool --evidence-out out/hits",
        ],
        false,
    );
    assert!(
        err.contains("query FASTA query is not a regular file"),
        "{err}"
    );
    for path in ["called", "locks", "db", "out"] {
        assert!(!dir.join(path).exists(), "{path}");
    }
}

#[test]
fn standalone_query_accepts_empty_files_and_links_to_regular_files() {
    let tmp = fixture();
    let dir = tmp.path();
    fs::write(dir.join("empty.fa"), "").unwrap();
    let native = "--mode native --genetic-code 6 --query";
    run(dir, &[OFFLINE_ANNOTATE, LOCAL, native, "empty.fa"], true);
    assert_eq!(read(dir, "empty.fa.swissprot.tsv"), "");
    #[cfg(unix)]
    {
        fs::write(dir.join("coding.fa"), format!(">tx\n{CODING}\n")).unwrap();
        std::os::unix::fs::symlink("coding.fa", dir.join("link.fa")).unwrap();
        run(dir, &[OFFLINE_ANNOTATE, LOCAL, native, "link.fa"], true);
        assert!(read(dir, "link.fa.swissprot.tsv").starts_with("tx\tsp|P12345|TEST\t"));
    }
    assert!(!dir.join("db").exists());
}

#[test]
fn skipped_candidates_are_protected_before_cache_or_output_writes() {
    let tmp = fixture();
    let dir = tmp.path();
    fs::write(dir.join("empty.fa"), b"").unwrap();
    fs::hard_link(dir.join("empty.fa"), dir.join("alias")).unwrap();
    fs::hard_link(dir.join("empty.fa"), dir.join("alias.tsv.gz")).unwrap();
    fs::write(dir.join("valid.fa"), format!(">alt\n{CODING}\n")).unwrap();
    let valid = "--candidate-fasta good=valid.fa";
    for (candidate, flags) in [
        ("missing.fa", "--evidence-out ./missing.fa"),
        ("empty.fa", "--candidate-summary empty.fa"),
        ("empty.fa", "--evidence-out alias"),
        ("empty.fa", "--evidence-out alias.tsv.gz"),
        ("empty.fa", "--candidate-summary alias.tsv.gz"),
        ("missing.fa", "--candidate-summary missing.fa"),
        ("reads.fa.swissprot.tsv", ""),
        ("reads.fa.swissprot.candidates.tsv", valid),
        ("valid.fa.swissprot.tsv", valid),
    ] {
        let err = run(
            dir,
            &[
                "swissprot annotate --mode native --query reads.fa",
                "--swissprot-url proteins.fa.gz",
                &format!("--candidate-fasta skipped={candidate}"),
                flags,
            ],
            false,
        );
        assert!(err.contains("aliases candidate FASTA"), "{err}");
        assert!(!dir.join("default-db").exists());
        assert_eq!(fs::read(dir.join("empty.fa")).unwrap(), b"");
        assert_eq!(fs::read(dir.join("alias")).unwrap(), b"");
        assert_eq!(fs::read(dir.join("alias.tsv.gz")).unwrap(), b"");
        for path in [
            "missing.fa",
            "reads.fa.swissprot.tsv",
            "reads.fa.swissprot.candidates.tsv",
            "valid.fa.swissprot.tsv",
        ] {
            assert!(!dir.join(path).exists(), "{path}");
        }
    }
}

#[test]
fn skipped_candidates_warn_without_changing_valid_annotations() {
    let annotate = |extra: &str| {
        let tmp = fixture();
        let dir = tmp.path();
        fs::write(dir.join("empty.fa"), b"").unwrap();
        fs::write(dir.join("Alt.fa"), format!(">alt\n{CODING}\n")).unwrap();
        let err = run(
            dir,
            &[
                "swissprot annotate --mode native --query reads.fa --genetic-code 6",
                "--candidate-fasta Kept=Alt.fa --no-auto-download-db",
                LOCAL,
                extra,
            ],
            true,
        );
        assert!(err.contains("candidates=1"), "{err}");
        assert!(!dir.join("typo.fa").exists());
        assert_eq!(fs::read(dir.join("empty.fa")).unwrap(), b"");
        for path in ["typo.fa.swissprot.tsv", "empty.fa.swissprot.tsv"] {
            assert!(!dir.join(path).exists(), "{path}");
        }
        let outputs = [
            "reads.fa.swissprot.tsv",
            "Alt.fa.swissprot.tsv",
            "reads.fa.swissprot.candidates.tsv",
        ]
        .map(|path| read(dir, path));
        (err, outputs)
    };
    let (_, expected) = annotate("");
    let (err, actual) = annotate("--candidate-fasta lost=typo.fa --candidate-fasta blank=empty.fa");
    for spec in ["lost=typo.fa", "blank=empty.fa"] {
        assert!(
            err.lines()
                .any(|line| line.contains("skipping") && line.contains(spec)),
            "{err}"
        );
    }
    assert_eq!(actual, expected);
    assert!(actual[1].starts_with("alt\tsp|P12345|TEST\t"));
    assert_eq!(actual[2].lines().count(), 2);
    assert!(actual[2].contains("\nKept\talt\t"));
}

#[test]
fn local_mirrors_populate_a_shared_offline_cache_for_all_assembly_inputs() {
    let tmp = fixture();
    let dir = tmp.path();
    #[cfg(unix)]
    gzip(
        &dir.join("proteins@lab?release#1.fa.gz"),
        PROTEINS.as_bytes(),
    );
    for (cache, source) in [
        ("cache", "proteins.fa.gz"),
        ("mirror", "file://proteins.fa.gz"),
        #[cfg(unix)]
        ("local-name", "proteins@lab?release#1.fa.gz"),
        #[cfg(unix)]
        ("file-name", "file://proteins@lab?release#1.fa.gz"),
    ] {
        run(
            dir,
            &[
                "db ensure swissprot --db-dir",
                cache,
                "--swissprot-url",
                source,
            ],
            true,
        );
        assert_eq!(
            read(
                dir,
                &format!("{cache}/swissprot/current/uniprot_sprot.fasta.gz")
            ),
            PROTEINS
        );
        let manifest = read(dir, &format!("{cache}/swissprot/current/manifest.tsv"));
        assert!(manifest.contains(&format!("\nurl\t{source}\n")));
    }
    fs::remove_file(dir.join("proteins.fa.gz")).unwrap();
    for base in [
        &[SHORT][..],
        &[SHORT, "--long reads.fa --long-combined extra.fa"],
        &["assemble --long reads.fa -o full.fa.gz -t 2"],
    ] {
        run(dir, &[base, &[NATIVE, "--db-dir cache"]].concat(), true);
        check_hits(dir, "full.fa.gz");
    }
    assert!(!dir.join("default-db").exists());
}

#[test]
fn reject_unused_options_and_unavailable_sources() {
    let tmp = fixture();
    let dir = tmp.path();
    fs::write(dir.join("full.fa.gz"), "previous").unwrap();
    for (flags, message) in [
        ("--annotation-mode native", "--annotation-out"),
        (LOCAL, "--annotation-out"),
        ("--diamond-bin diamond", "--annotation-out"),
        ("--db-dir db", "--lineage"),
        ("--no-auto-download-db", "--annotation-out"),
        ("--annotation-out -", "--annotation-out"),
        (
            "--annotation-out hits --annotation-mode sketch",
            "invalid value",
        ),
        (
            "--annotation-out hits --annotation-mode native --diamond-bin tool",
            "--diamond-bin",
        ),
    ] {
        let err = run(dir, &[SHORT, flags], false);
        assert!(err.contains(message), "{err}");
        assert_eq!(fs::read(dir.join("full.fa.gz")).unwrap(), b"previous");
    }
    let err = run(dir, &[SHORT, NATIVE, "--db-dir missing"], false);
    assert!(err.contains("automatic DB download is disabled"), "{err}");
    let err = run(dir, &[SHORT, NATIVE, "--swissprot-fasta absent"], false);
    assert!(err.contains("absent"), "{err}");
    assert!(!dir.join("results/hits.tsv").exists());
}

#[test]
fn explicit_native_fasta_bypasses_a_corrupt_cache_and_never_falls_back() {
    let tmp = fixture();
    let dir = tmp.path();
    let cache = dir.join("db/swissprot/current");
    fs::create_dir_all(&cache).unwrap();
    fs::write(cache.join("uniprot_sprot.fasta.gz"), "invalid").unwrap();
    let flags = "--db-dir db --swissprot-fasta proteins.fa";
    fs::write(dir.join("proteins.fa"), PROTEINS).unwrap();
    run(dir, &[SHORT, NATIVE, flags], true);
    check_hits(dir, "full.fa.gz");
    let before = read(dir, "results/hits.tsv");
    let err = run(dir, &[SHORT, NATIVE, "--db-dir db"], false);
    assert!(err.contains("invalid cached Swiss-Prot"), "{err}");
    assert_eq!(read(dir, "results/hits.tsv"), before);
    fs::write(dir.join("proteins.fa"), "malformed").unwrap();
    let err = run(dir, &[SHORT, NATIVE, flags], false);
    assert!(err.contains("no protein records"), "{err}");
    assert_eq!(read(dir, "results/hits.tsv"), before);
}

#[test]
fn evidence_and_database_aliases_are_rejected_before_assembly_writes() {
    let tmp = fixture();
    let dir = tmp.path();
    fs::write(dir.join("full.fa.gz"), "previous").unwrap();
    fs::create_dir(dir.join("lineage")).unwrap();
    fs::hard_link(dir.join("proteins.fa.gz"), dir.join("alias")).unwrap();
    let fail = |flags: &[&str]| {
        let err = run(
            dir,
            &[&[SHORT, "--no-auto-download-db"][..], flags].concat(),
            false,
        );
        assert!(
            err.contains("aliases") || err.contains("overlaps"),
            "{flags:?}: {err}"
        );
        assert_eq!(fs::read(dir.join("full.fa.gz")).unwrap(), b"previous");
    };
    for flags in [
        "--annotation-out reads.fa",
        "--annotation-out proteins.fa.gz",
        "--annotation-out ./full.fa.gz",
        "--annotation-out alias",
        "--annotation-out ./rep --representatives rep",
        "--annotation-out groups --representatives rep --representative-map groups",
        "--annotation-out boots --quant-out q --bootstraps 2 --bootstrap-out boots",
        "--annotation-out long.fa --long long.fa",
        "--annotation-out support --long reads.fa --long-evidence support",
        "--annotation-out resolved --long reads.fa --long-resolved resolved",
        "--annotation-out combined --long reads.fa --long-combined combined",
        "--annotation-out lineage/data --lineage lineage --completeness-out sum",
        "--annotation-out sum --lineage lineage --completeness-out sum",
        "--annotation-out markers --lineage lineage --completeness-out sum --marker-out markers",
        "--annotation-out uniprot_sprot.dmnd",
        "--annotation-out tool --diamond-bin ./tool",
        "--annotation-out hits --filtered alias",
        "--annotation-out hits --gfa uniprot_sprot.dmnd",
        "--annotation-out hits --long uniprot_sprot.dmnd",
    ] {
        fail(&[LOCAL, flags]);
    }
    for path in [
        "db/swissprot/current/uniprot_sprot.fasta.gz",
        "db/swissprot/current/manifest.tsv",
        "db/swissprot/current/gzip-verified-v1",
        "db/locks/swissprot_current.flock",
    ] {
        fail(&["--annotation-out hits --db-dir db --report", path]);
    }
    assert!(!dir.join("db").exists());
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink("full.fa.gz", dir.join("symlink")).unwrap();
        fail(&["--annotation-out", "symlink"]);
        std::os::unix::fs::symlink("db/swissprot/current/manifest.tsv", dir.join("dangling"))
            .unwrap();
        fail(&["--annotation-out", "dangling", "--db-dir", "db"]);
    }
    let err = run(
        dir,
        &[
            "assemble --long reads.fa -o full.fa.gz --long-evidence long.tsv",
            "--annotation-out ./long.tsv --no-auto-download-db",
        ],
        false,
    );
    assert!(err.contains("aliases"), "{err}");
    assert_eq!(fs::read(dir.join("full.fa.gz")).unwrap(), b"previous");
}

#[test]
fn cached_run_supplies_the_translation_table_and_protects_resolved_reads() {
    let tmp = fixture();
    let dir = tmp.path();
    let cache = dir.join("sra/ena/ERR42");
    fs::create_dir_all(&cache).unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        for path in [&cache, &dir.join("sra/ena")] {
            fs::set_permissions(path, fs::Permissions::from_mode(0o700)).unwrap();
        }
    }
    let path = cache.join("ERR42.fastq.gz");
    let fastq: String = read(dir, "reads.fa")
        .lines()
        .filter(|line| !line.starts_with('>'))
        .enumerate()
        .map(|(i, seq)| format!("@r{i}\n{seq}\n+\n{}\n", "I".repeat(seq.len())))
        .collect();
    gzip(&path, fastq.as_bytes());
    let data = fs::read(&path).unwrap();
    let report = serde_json::json!([{
        "run_accession": "ERR42", "library_layout": "SINGLE", "tax_id": 5911,
        "fastq_ftp": "ftp.sra.ebi.ac.uk/vol1/fastq/ERR/ERR42/ERR42.fastq.gz",
        "fastq_md5": format!("{:x}", md5::compute(&data)), "fastq_bytes": data.len().to_string(),
    }]);
    fs::write(cache.join("filereport.json"), report.to_string()).unwrap();
    fs::write(
        cache.join("ena-taxonomy.json"),
        r#"{"run_accession":"ERR42","tax_id":5911,"geneticCode":6}"#,
    )
    .unwrap();
    let assemble = "assemble --no-default-outputs -i ERR42 --read-source ena --sra-cache sra --no-orf-branches \
                    --annotation-mode native --no-auto-download-db";
    let base = &format!("{assemble} -o full.fa.gz --annotation-out");
    let err = run(dir, &[base, "sra/ena/ERR42/filereport.json", LOCAL], false);
    assert!(err.contains("overlaps"), "{err}");
    assert!(!dir.join("full.fa.gz").exists());
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink(&path, dir.join("alias")).unwrap();
        let err = run(dir, &[base, "alias", LOCAL], false);
        assert!(err.contains("aliases"), "{err}");
        assert!(!dir.join("full.fa.gz").exists());
        assert_eq!(fs::read(&path).unwrap(), data);
    }
    let err = run(dir, &[base, "results/hits.tsv", LOCAL], true);
    assert!(err.contains("nuclear genetic code 6"), "{err}");
    check_hits(dir, "full.fa.gz");

    fs::create_dir(dir.join("ERR42")).unwrap();
    run(
        dir,
        &[
            assemble,
            "-o ERR42/tx.fa --annotation-out ERR42/hits.tsv",
            LOCAL,
        ],
        true,
    );
    assert_eq!(read(dir, "ERR42/tx.fa"), read(dir, "full.fa.gz"));
    assert_eq!(read(dir, "ERR42/hits.tsv"), read(dir, "results/hits.tsv"));
}

#[cfg(unix)]
fn executable(path: &Path, script: &str) {
    use std::os::unix::fs::PermissionsExt;
    fs::write(path, format!("#!/bin/sh\nset -eu\n{script}\n")).unwrap();
    fs::set_permissions(path, fs::Permissions::from_mode(0o700)).unwrap();
}

#[cfg(unix)]
#[test]
fn swissprot_manifest_redacts_https_without_changing_the_request() {
    let tmp = fixture();
    let dir = tmp.path();
    let url = concat!(
        "https://fake-user:fake-password@mirror.invalid:8443/db@2026/proteins.fa.gz",
        "?X-Amz-Signature=fake-signature&part=1#fake-fragment"
    );
    let public = "https://mirror.invalid:8443/db@2026/proteins.fa.gz";
    executable(
        &dir.join("transport"),
        r#"
        for url do :; done
        printf '%s' "$url" > request
        /bin/cat proteins.fa.gz
    "#,
    );
    let ensure = "db ensure swissprot --db-dir shared";
    run(dir, &[ensure, "--swissprot-url", url], true);
    assert_eq!(read(dir, "request"), url);

    let path = dir.join("shared/swissprot/current/manifest.tsv");
    let manifest = fs::read_to_string(&path).unwrap();
    assert!(manifest.contains(&format!("\nurl\t{public}\n")));
    assert!(!manifest.contains("fake-"));

    // Reusing an older cache must leave its existing manifest alone.
    let previous = manifest.replace(public, url);
    fs::write(&path, &previous).unwrap();
    run(dir, &[ensure, "--no-auto-download-db"], true);
    assert_eq!(fs::read_to_string(path).unwrap(), previous);
}

#[cfg(unix)]
#[test]
fn swissprot_resumes_after_process_exit_and_rejects_corruption_offline() {
    let tmp = fixture();
    let dir = tmp.path();
    let cache = dir.join("shared/swissprot/current");
    let fasta = cache.join("uniprot_sprot.fasta.gz");
    let partial = cache.join(".uniprot_sprot.fasta.gz.part");
    let marker = partial.with_extension("part.resume");
    let data = fs::read(dir.join("proteins.fa.gz")).unwrap();
    let ensure = "db ensure swissprot --db-dir shared";
    fs::write(dir.join("prefix"), &data[..11]).unwrap();
    fs::write(dir.join("suffix"), &data[11..]).unwrap();
    executable(
        &dir.join("transport"),
        &format!(
            r#"
        echo "$*" >> requests
        case "$*" in
          *"Range: bytes=11-{last}"*)
            if [ ! -f recover ]; then
                printf 'HTTP/2 403\r\n\r\n'
                exit
            fi
            printf 'HTTP/2 206\r\nContent-Range: bytes 11-{last}/{size}\r\nETag: "release"\r\n\r\n'
            /bin/cat suffix ;;
          *"--continue-at 0 "*)
            printf 'HTTP/1.1 302 Found\r\nLocation: https://example.invalid/file\r\n\r\n'
            printf 'HTTP/2 200\r\nContent-Length: {size}\r\nETag: "release"\r\n\r\n'
            if [ -f recover ]; then /bin/cat proteins.fa.gz; else /bin/cat prefix; exit 18; fi ;;
          *) exit 1 ;;
        esac
    "#,
            size = data.len(),
            last = data.len() - 1
        ),
    );
    run(dir, &[ensure], false);
    assert_eq!(fs::read(&partial).unwrap(), data[..11]);
    assert!(marker.is_file());
    assert!(!fasta.exists() && !cache.join("manifest.tsv").exists());
    run(dir, &[ensure, "--no-auto-download-db"], false);
    assert_eq!(read(dir, "requests").lines().count(), 2);
    // Simulate process death after writing bytes but before committing a new checkpoint.
    fs::OpenOptions::new()
        .append(true)
        .open(&partial)
        .unwrap()
        .write_all(b"junk")
        .unwrap();
    fs::write(dir.join("recover"), "").unwrap();
    run(dir, &[ensure], true);
    assert_eq!(fs::read(&fasta).unwrap(), data);
    assert!(!partial.exists() && !marker.exists());
    let requests = read(dir, "requests");
    assert_eq!(requests.lines().count(), 3);
    assert_eq!(requests.matches("If-Range: \"release\"").count(), 2);
    let mut bad = data.clone();
    let crc = bad.len() - 8;
    bad[crc] ^= 1;
    fs::write(&fasta, &bad).unwrap();
    run(dir, &[ensure, "--no-auto-download-db"], false);
    assert_eq!(read(dir, "requests"), requests);
    fs::write(dir.join("proteins.fa.gz"), &bad).unwrap();
    run(dir, &[ensure], false);
    assert!(!partial.exists() && !marker.exists());
    fs::write(dir.join("proteins.fa.gz"), &data).unwrap();
    run(dir, &[ensure], true);
    assert_eq!(fs::read(&fasta).unwrap(), data);
    run(dir, &[ensure, "--no-auto-download-db"], true);
    assert_eq!(read(dir, "requests").lines().count(), 5);
}

#[cfg(unix)]
#[test]
fn shared_https_override_and_local_lineage_use_the_same_database_directory() {
    let tmp = fixture();
    let dir = tmp.path();
    executable(
        &dir.join("transport"),
        r#"
        for url do :; done
        case "$url" in
          https://*/uniprot_sprot.fasta.gz) /bin/cat proteins.fa.gz ;;
          *) exit 1 ;;
        esac
    "#,
    );
    run(
        dir,
        &["db", "ensure", "swissprot", "--db-dir", "shared"],
        true,
    );
    fs::remove_file(dir.join("transport")).unwrap();
    let source = dir.join("lineage");
    fs::create_dir_all(source.join("hmms")).unwrap();
    fs::write(
        source.join("dataset.cfg"),
        "name=toy_odb12\ncreation_date=2026-01-21\nnumber_of_BUSCOs=1\n",
    )
    .unwrap();
    fs::write(source.join("ancestral"), ">1at99\nACDEFGHIKLMNPQRSTVWY\n").unwrap();
    fs::write(source.join("scores_cutoff"), "1at99 10\n").unwrap();
    let mut hmm = String::from(
        "HMMER3/f\nNAME 1\nLENG 20\nALPH amino\nHMM A C D E F G H I K L M N P Q R S T V W Y\n",
    );
    for n in 1..=20 {
        hmm.push_str(&format!(
            "{n}{} 0.01{}\n",
            " *".repeat(n - 1),
            " *".repeat(20 - n)
        ));
    }
    hmm.push_str("//\n");
    fs::write(source.join("hmms/1at99.hmm"), hmm).unwrap();
    run(
        dir,
        &[
            SHORT,
            NATIVE,
            "--db-dir shared --lineage lineage --completeness-out summary",
            "--representatives rep.fa --representative-selection marker-aware",
        ],
        true,
    );
    check_hits(dir, "rep.fa");
    assert!(read(dir, "summary").contains("representatives\t"));
    run(
        dir,
        &[
            "assemble -i reads.fa -o aware.fa -k 25 --no-orf-branches",
            NATIVE,
            "--db-dir shared --lineage lineage --completeness-out aware.tsv",
            "--representative-selection marker-aware",
        ],
        true,
    );
    assert_eq!(read(dir, "aware.tsv"), read(dir, "summary"));
    assert_eq!(read(dir, "aware.representatives.fa"), read(dir, "rep.fa"));
    assert_eq!(read(dir, "aware.fa").matches('>').count(), 2);
    assert_eq!(read(dir, "rep.fa").matches('>').count(), 1);
    check_hits(dir, "aware.fa");
    assert!(dir.join("shared/completeness").is_dir());
    assert!(!dir.join("default-db").exists());
}

#[test]
fn invalid_bitscore_margins_fail_before_cache_or_output_writes() {
    let tmp = fixture();
    let dir = tmp.path();
    #[cfg(unix)]
    executable(&dir.join("tool"), "echo invoked > called");
    fs::write(dir.join("hits"), "previous").unwrap();
    for value in ["NaN", "inf", "-inf", "1e999", "-0.01", "-1"] {
        let err = run(
            dir,
            &[
                "swissprot annotate --query reads.fa --diamond-bin ./tool",
                "--swissprot-url proteins.fa.gz --evidence-out hits",
                "--candidate-summary new/summary.tsv",
                "--top-hit-min-bitscore-margin",
                value,
            ],
            false,
        );
        assert!(err.contains("--top-hit-min-bitscore-margin"), "{err}");
        assert!(err.contains("finite and non-negative"), "{err}");
        assert!(!dir.join("default-db").exists());
        assert!(!dir.join("called").exists());
        assert!(!dir.join("new").exists());
        assert_eq!(read(dir, "hits"), "previous");
    }
}

const ENSURE_DIAMOND: &str = "db ensure swissprot --db-dir db --no-auto-download-db \
                              --diamond-db --diamond-bin ./tool";
const ENSURE_MIRROR: &str = "db ensure swissprot --db-dir db --swissprot-url mirror.gz";

#[cfg(unix)]
#[test]
fn swissprot_cache_checks_local_mirror_type_only_when_copying() {
    use std::os::unix::fs::symlink;

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let cache = dir.join("db/swissprot/current");
    let ensure = "db ensure swissprot --db-dir db --swissprot-url";
    let pipe = dir.join("pipe.gz");
    assert!(Command::new("mkfifo")
        .arg(&pipe)
        .status()
        .unwrap()
        .success());
    symlink("pipe.gz", dir.join("link.gz")).unwrap();
    // Keep a writer present so even a regressed copy cannot block opening the FIFO.
    let _guard = fs::OpenOptions::new()
        .read(true)
        .write(true)
        .open(&pipe)
        .unwrap();
    for (url, name) in [("pipe.gz", "pipe.gz"), ("file://link.gz", "link.gz")] {
        let err = run(dir, &[ensure, url], false);
        assert!(
            err.contains(&format!("{name} is not a regular file")),
            "{err}"
        );
        assert_eq!(fs::read_dir(&cache).unwrap().count(), 0);
    }

    let err = run(dir, &[ENSURE_MIRROR], false);
    assert!(
        err.contains("failed to copy local DB file mirror.gz"),
        "{err}"
    );
    gzip(&dir.join("regular.gz"), PROTEINS.as_bytes());
    symlink("regular.gz", dir.join("mirror.gz")).unwrap();
    assert!(run(dir, &[ENSURE_MIRROR], true).contains("downloaded=true"));
    assert_eq!(read(&cache, "uniprot_sprot.fasta.gz"), PROTEINS);

    // Neither a verified hit nor a stamp refresh needs the mirror.
    assert!(run(dir, &[ensure, "pipe.gz"], true).contains("downloaded=false"));
    let stamp = cache.join("gzip-verified-v1");
    fs::remove_file(&stamp).unwrap();
    assert!(run(dir, &[ensure, "file://link.gz"], true).contains("downloaded=false"));
    assert!(stamp.is_file());
}

#[test]
fn swissprot_cache_rejects_unsafe_metadata_before_download() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let cache = dir.join("db/swissprot/current");
    fs::create_dir_all(&cache).unwrap();
    gzip(&dir.join("mirror.gz"), PROTEINS.as_bytes());

    for name in ["manifest.tsv", "gzip-verified-v1"] {
        let path = cache.join(name);
        let reject = |command| {
            let err = run(dir, &[command], false);
            assert!(err.contains("cache file") && err.contains(name), "{err}");
            // Only the original entry remains, with no FASTA or sibling metadata.
            assert_eq!(fs::read_dir(&cache).unwrap().count(), 1);
        };

        fs::create_dir(&path).unwrap();
        let err = run(dir, &[ENSURE_MIRROR, "--no-auto-download-db"], false);
        assert!(err.contains("automatic DB download is disabled"), "{err}");
        reject("db ensure swissprot --db-dir db --swissprot-url missing.gz");
        reject(ENSURE_MIRROR);
        fs::remove_dir(&path).unwrap();

        #[cfg(unix)]
        {
            use std::os::unix::fs::{symlink, FileTypeExt, MetadataExt};

            let target = dir.join("target");
            fs::write(&target, "keep").unwrap();
            symlink(&target, &path).unwrap();
            executable(&dir.join("transport"), "echo called > called");
            reject("db ensure swissprot --db-dir db");
            assert!(!dir.join("called").exists());
            reject(ENSURE_MIRROR);
            assert_eq!(fs::read_link(&path).unwrap(), target);
            fs::remove_file(&path).unwrap();

            fs::hard_link(&target, &path).unwrap();
            reject(ENSURE_MIRROR);
            assert_eq!(path.symlink_metadata().unwrap().nlink(), 2);
            assert_eq!(fs::read(&target).unwrap(), b"keep");
            fs::remove_file(&path).unwrap();

            let fifo = Command::new("mkfifo").arg(&path).status().unwrap();
            assert!(fifo.success());
            reject(ENSURE_MIRROR);
            assert!(path.symlink_metadata().unwrap().file_type().is_fifo());
            fs::remove_file(&path).unwrap();
        }
    }
}

#[test]
fn swissprot_cache_rejects_install_over_local_mirror() {
    for name in ["manifest.tsv", "gzip-verified-v1"] {
        let tmp = tempfile::tempdir().unwrap();
        let dir = tmp.path();
        let cache = dir.join("db/swissprot/current");
        fs::create_dir_all(&cache).unwrap();
        let mirror = format!("db/swissprot/current/{name}");
        gzip(&dir.join(&mirror), PROTEINS.as_bytes());
        let original = fs::read(dir.join(&mirror)).unwrap();
        let reject = |url: &str| {
            let err = run(
                dir,
                &["db ensure swissprot --db-dir db --swissprot-url", url],
                false,
            );
            assert!(
                err.contains("aliases Swiss-Prot mirror") && err.contains(name),
                "{err}"
            );
            assert_eq!(fs::read(dir.join(&mirror)).unwrap(), original);
            // Neither the FASTA nor the other metadata file was published.
            assert_eq!(fs::read_dir(&cache).unwrap().count(), 1);
        };
        reject(&mirror);
        #[cfg(unix)]
        {
            std::os::unix::fs::symlink(&mirror, dir.join("mirror.gz")).unwrap();
            reject("file://mirror.gz");
        }
    }
}

#[test]
fn swissprot_cache_rejects_stamp_refresh_over_local_mirror() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let cache = dir.join("db/swissprot/current");
    fs::create_dir_all(&cache).unwrap();
    let fasta = cache.join("uniprot_sprot.fasta.gz");
    let stamp = cache.join("gzip-verified-v1");
    gzip(&fasta, PROTEINS.as_bytes());
    gzip(&stamp, b">mirror\nMADEUP\n");
    let cached = fs::read(&fasta).unwrap();
    let original = fs::read(&stamp).unwrap();
    let ensure = "db ensure swissprot --db-dir db --no-auto-download-db --swissprot-url";
    let url = "file://db/swissprot/current/gzip-verified-v1";
    let err = run(dir, &[ensure, url], false);
    assert!(
        err.contains("aliases Swiss-Prot mirror") && err.contains("gzip-verified-v1"),
        "{err}"
    );
    assert_eq!(fs::read(&stamp).unwrap(), original);
    assert_eq!(fs::read(&fasta).unwrap(), cached);
    assert!(!cache.join("manifest.tsv").exists());

    // A refresh does not write the manifest, and a verified hit writes neither file.
    fs::rename(&stamp, cache.join("manifest.tsv")).unwrap();
    assert!(
        run(dir, &[ensure, "db/swissprot/current/manifest.tsv"], true).contains("downloaded=false")
    );
    assert_eq!(fs::read(cache.join("manifest.tsv")).unwrap(), original);
    assert!(stamp.is_file());
    assert!(run(dir, &[ensure, url], true).contains("downloaded=false"));
}

#[test]
fn swissprot_offline_refresh_preserves_manifest_and_reuses_only_matching_stamp() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let cache = dir.join("db/swissprot/current");
    fs::create_dir_all(&cache).unwrap();
    let fasta = cache.join("uniprot_sprot.fasta.gz");
    let stamp = cache.join("gzip-verified-v1");
    let manifest = cache.join("manifest.tsv");
    gzip(&fasta, b">placeholder\nX\n");
    fs::write(&stamp, b"stale").unwrap();
    fs::write(&manifest, b"keep").unwrap();
    let ensure = "db ensure swissprot --db-dir db --no-auto-download-db";
    let original = fs::read(&fasta).unwrap();
    let log = run(dir, &[ensure], true);
    assert!(
        log.contains(&format!("bytes={} downloaded=false", original.len())),
        "{log}"
    );
    let verified = fs::read(&stamp).unwrap();
    assert_ne!(verified, b"stale");

    // A matching stamp still bypasses lock acquisition.
    let legacy = dir.join("db/locks/swissprot_current.lock");
    fs::write(&legacy, b"busy").unwrap();
    assert!(run(dir, &[ensure], true).contains("downloaded=false wait_ms=0"));
    fs::remove_file(legacy).unwrap();

    let mut bad = b"bad".to_vec();
    bad.resize(original.len(), 0);
    let mut replacement = fs::File::create(dir.join("replacement")).unwrap();
    replacement.write_all(&bad).unwrap();
    replacement.set_modified(std::time::UNIX_EPOCH).unwrap();
    drop(replacement);
    fs::rename(dir.join("replacement"), &fasta).unwrap();
    let err = run(dir, &[ensure], false);
    assert!(
        err.contains("invalid cached Swiss-Prot gzip FASTA"),
        "{err}"
    );
    assert_eq!(fs::read(&stamp).unwrap(), verified);
    assert_eq!(fs::read(&fasta).unwrap(), bad);
    assert_eq!(fs::read(&manifest).unwrap(), b"keep");
}

#[test]
fn swissprot_cache_replaces_plain_metadata_and_ignores_unused_manifest() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let cache = dir.join("db/swissprot/current");
    fs::create_dir_all(&cache).unwrap();
    let manifest = cache.join("manifest.tsv");
    let stamp = cache.join("gzip-verified-v1");
    fs::write(&manifest, "old manifest").unwrap();
    fs::write(&stamp, "old stamp").unwrap();
    gzip(&dir.join("mirror.gz"), PROTEINS.as_bytes());
    assert!(run(dir, &[ENSURE_MIRROR], true).contains("downloaded=true"));
    assert_eq!(read(&cache, "uniprot_sprot.fasta.gz"), PROTEINS);
    assert!(read(&cache, "manifest.tsv").contains("url\tmirror.gz\n"));
    assert_ne!(fs::read(&stamp).unwrap(), b"old stamp");

    fs::remove_file(dir.join("mirror.gz")).unwrap();
    fs::remove_file(&manifest).unwrap();
    fs::create_dir(&manifest).unwrap();
    assert!(run(dir, &[ENSURE_MIRROR], true).contains("downloaded=false"));
    fs::remove_file(&stamp).unwrap();
    assert!(run(dir, &[ENSURE_MIRROR], true).contains("downloaded=false"));
    assert!(manifest.is_dir() && stamp.is_file());
}

fn diamond_cache_fixture() -> (tempfile::TempDir, std::path::PathBuf) {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    gzip(&dir.join("mirror.gz"), PROTEINS.as_bytes());
    run(dir, &[ENSURE_MIRROR], true);
    let index = dir.join("db/swissprot/current/uniprot_sprot.dmnd");
    (tmp, index)
}

#[test]
fn diamond_cache_missing_fasta_preserves_index_and_metadata() {
    let (tmp, index) = diamond_cache_fixture();
    let dir = tmp.path();
    let cache = index.parent().unwrap();
    let fasta = cache.join("uniprot_sprot.fasta.gz");
    fs::write(&index, "old index").unwrap();
    fs::write(cache.join("manifest.tsv"), "old manifest").unwrap();
    fs::write(cache.join("gzip-verified-v1"), "old stamp").unwrap();
    fs::remove_file(&fasta).unwrap();

    let err = run(dir, &[ENSURE_DIAMOND], false);
    assert!(err.contains("automatic DB download is disabled"), "{err}");
    for flags in ["--diamond-db", ""] {
        let err = run(dir, &[ENSURE_MIRROR, flags], false);
        assert!(
            err.contains("FASTA is missing")
                && err.contains("uniprot_sprot.dmnd")
                && err.contains("--db-dir"),
            "{err}"
        );
        assert!(!fasta.exists());
        assert_eq!(fs::read(&index).unwrap(), b"old index");
        assert_eq!(read(cache, "manifest.tsv"), "old manifest");
        assert_eq!(read(cache, "gzip-verified-v1"), "old stamp");
    }
}

#[cfg(unix)]
#[test]
fn diamond_cache_missing_fasta_rejects_dangling_link_before_download() {
    let (tmp, index) = diamond_cache_fixture();
    let dir = tmp.path();
    let cache = index.parent().unwrap();
    let fasta = cache.join("uniprot_sprot.fasta.gz");
    fs::remove_file(&fasta).unwrap();
    std::os::unix::fs::symlink("missing.dmnd", &index).unwrap();
    let partial = cache.join(".uniprot_sprot.fasta.gz.part");
    let checkpoint = partial.with_extension("part.resume");
    fs::write(&partial, "prefix").unwrap();
    fs::write(&checkpoint, "checkpoint").unwrap();
    executable(&dir.join("transport"), "echo called > called");

    let err = run(dir, &["db ensure swissprot --db-dir db"], false);
    assert!(
        err.contains("uniprot_sprot.dmnd") && err.contains("link") && err.contains("--db-dir"),
        "{err}"
    );
    assert!(!dir.join("called").exists());
    assert!(!fasta.exists());
    assert_eq!(fs::read_link(&index).unwrap(), Path::new("missing.dmnd"));
    assert_eq!(fs::read(partial).unwrap(), b"prefix");
    assert_eq!(fs::read(checkpoint).unwrap(), b"checkpoint");
}

#[cfg(unix)]
#[test]
fn diamond_cache_missing_fasta_allows_rebuilding_a_plain_empty_index() {
    let (tmp, index) = diamond_cache_fixture();
    let dir = tmp.path();
    let cache = index.parent().unwrap();
    fs::remove_file(cache.join("uniprot_sprot.fasta.gz")).unwrap();
    fs::write(&index, "").unwrap();
    executable(
        &dir.join("tool"),
        r#"test "$1" = makedb
        while [ "$1" != --db ]; do shift; done
        printf rebuilt > "$2.dmnd""#,
    );
    let log = run(
        dir,
        &[ENSURE_MIRROR, "--diamond-db --diamond-bin ./tool"],
        true,
    );
    assert!(
        log.contains("downloaded=true") && log.contains("created=true"),
        "{log}"
    );
    assert_eq!(read(cache, "uniprot_sprot.fasta.gz"), PROTEINS);
    assert_eq!(fs::read(&index).unwrap(), b"rebuilt");
    assert!(run(dir, &[ENSURE_DIAMOND], true).contains("created=false"));
}

fn corrupt_cached_fasta(cache: &Path) {
    fs::write(cache.join("uniprot_sprot.fasta.gz"), "corrupt gzip").unwrap();
    fs::write(cache.join("manifest.tsv"), "old manifest").unwrap();
    fs::write(cache.join("gzip-verified-v1"), "old stamp").unwrap();
}

#[cfg(unix)]
fn transfer_with_change(dir: &Path, change: &str, ok: bool) -> String {
    executable(
        &dir.join("transport"),
        &format!("(cd db/swissprot/current; {change})\n/bin/cat mirror.gz"),
    );
    run(dir, &["db ensure swissprot --db-dir db"], ok)
}

#[cfg(unix)]
fn check_swissprot_transfer_edits(repair: bool) {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let cache = dir.join("db/swissprot/current");
    fs::create_dir_all(&cache).unwrap();
    gzip(&dir.join("mirror.gz"), b">placeholder\nX\n");
    let entries = [
        ("uniprot_sprot.fasta.gz", repair.then_some("broken")),
        ("manifest.tsv", Some("before")),
        ("gzip-verified-v1", Some("stale!")),
    ];
    for (name, original) in entries {
        if let Some(bytes) = original {
            fs::write(cache.join(name), bytes).unwrap();
        }
    }

    for (name, original) in entries {
        let reject = |action: &str, expected: Option<&str>| {
            let err = transfer_with_change(dir, &format!("{action} {name}"), false);
            assert!(
                err.contains("cache file changed") && err.contains(name),
                "{err}"
            );
            for (other, old) in entries {
                let path = cache.join(other);
                let contents = if other == name { expected } else { old };
                match contents {
                    Some(bytes) => assert_eq!(fs::read(path).unwrap(), bytes.as_bytes(), "{other}"),
                    None => assert!(!path.try_exists().unwrap(), "{other}"),
                }
            }
        };
        let path = cache.join(name);
        if let Some(bytes) = original {
            // Match size and mtime across the rename. The following in-place
            // edit then changes mtime from the epoch without a sleep.
            let replacement = cache.join("replacement");
            fs::write(&replacement, "edited").unwrap();
            assert_eq!(bytes.len(), "edited".len());
            for file in [&path, &replacement] {
                fs::File::options()
                    .write(true)
                    .open(file)
                    .unwrap()
                    .set_modified(std::time::UNIX_EPOCH)
                    .unwrap();
            }
            reject("/bin/mv replacement", Some("edited"));
            reject("printf update >", Some("update"));
            reject("/bin/rm", None);
        }
        reject("printf added >", Some("added"));
        if let Some(bytes) = original {
            fs::write(path, bytes).unwrap();
        } else {
            fs::remove_file(path).unwrap();
        }
    }

    let log = transfer_with_change(dir, ":", true);
    assert!(log.contains("downloaded=true"), "{log}");
    assert_eq!(read(&cache, "uniprot_sprot.fasta.gz"), ">placeholder\nX\n");
    assert!(read(&cache, "manifest.tsv").contains("resource\tswissprot\n"));

    // A valid new stamp allows reuse without taking the lock.
    fs::write(dir.join("db/locks/swissprot_current.lock"), "busy").unwrap();
    let offline = "db ensure swissprot --db-dir db --no-auto-download-db";
    assert!(run(dir, &[offline], true).contains("downloaded=false wait_ms=0"));
}

#[cfg(unix)]
#[test]
fn swissprot_rejects_transfer_edits_during_install() {
    check_swissprot_transfer_edits(false);
}

#[cfg(unix)]
#[test]
fn swissprot_rejects_transfer_edits_during_repair() {
    check_swissprot_transfer_edits(true);
}

#[cfg(unix)]
#[test]
fn swissprot_rechecks_index_after_transfer_for_install_and_repair() {
    for repair in [false, true] {
        let (tmp, index) = diamond_cache_fixture();
        let cache = index.parent().unwrap();
        let fasta = cache.join("uniprot_sprot.fasta.gz");
        corrupt_cached_fasta(cache);
        if !repair {
            fs::remove_file(&fasta).unwrap();
        }
        let reject = |change| {
            let err = transfer_with_change(tmp.path(), change, false);
            assert!(
                err.contains("uniprot_sprot.dmnd") && err.contains("--db-dir"),
                "{err}"
            );
            if repair {
                assert_eq!(fs::read(&fasta).unwrap(), b"corrupt gzip");
            } else {
                assert!(!fasta.exists());
            }
            assert_eq!(read(cache, "manifest.tsv"), "old manifest");
            assert_eq!(read(cache, "gzip-verified-v1"), "old stamp");
        };
        reject("printf keep > uniprot_sprot.dmnd");
        assert_eq!(fs::read(&index).unwrap(), b"keep");
        fs::remove_file(&index).unwrap();
        reject("/bin/ln -s missing uniprot_sprot.dmnd");
        assert_eq!(fs::read_link(&index).unwrap(), Path::new("missing"));
        fs::remove_file(&index).unwrap();

        let log = transfer_with_change(tmp.path(), ": > uniprot_sprot.dmnd", true);
        assert!(log.contains("downloaded=true"), "{log}");
        assert_eq!(read(cache, "uniprot_sprot.fasta.gz"), PROTEINS);
        assert_eq!(fs::read(&index).unwrap(), b"");
    }
}

#[cfg(unix)]
#[test]
fn swissprot_rechecks_all_destinations_before_publishing_manifest() {
    use std::os::unix::fs::MetadataExt;

    let originals = [
        ("uniprot_sprot.fasta.gz", "corrupt gzip"),
        ("manifest.tsv", "old manifest"),
        ("gzip-verified-v1", "old stamp"),
    ];
    for (name, _) in originals {
        let (tmp, index) = diamond_cache_fixture();
        let cache = index.parent().unwrap();
        let path = cache.join(name);
        let reject = |action: &str| {
            corrupt_cached_fasta(cache);
            fs::remove_file(&path).unwrap();
            let err = transfer_with_change(tmp.path(), &format!("{action} {name}"), false);
            assert!(err.contains("cache file") && err.contains(name), "{err}");
            for (other, old) in originals {
                if other != name {
                    assert_eq!(fs::read(cache.join(other)).unwrap(), old.as_bytes());
                }
            }
            assert_eq!(read(tmp.path(), "mirror.gz"), PROTEINS);
        };
        reject("/bin/ln -s ../../../mirror.gz");
        assert_eq!(
            fs::read_link(&path).unwrap(),
            Path::new("../../../mirror.gz")
        );
        fs::remove_file(&path).unwrap();
        reject("/bin/ln ../../../mirror.gz");
        assert_eq!(path.symlink_metadata().unwrap().nlink(), 2);
        fs::remove_file(&path).unwrap();
        reject("/bin/mkdir");
        assert!(path.is_dir());
    }
}

#[cfg(unix)]
#[test]
fn swissprot_rechecks_held_lock_after_transfer() {
    let (tmp, index) = diamond_cache_fixture();
    let cache = index.parent().unwrap();
    corrupt_cached_fasta(cache);
    let change = "cd ../../locks; /bin/mv swissprot_current.flock held; \
                  printf keep > swissprot_current.flock";
    let err = transfer_with_change(tmp.path(), change, false);
    assert!(
        err.contains("replaced") && err.contains("swissprot_current.flock"),
        "{err}"
    );
    assert_eq!(read(tmp.path(), "db/locks/swissprot_current.flock"), "keep");
    assert_eq!(
        fs::read(cache.join("uniprot_sprot.fasta.gz")).unwrap(),
        b"corrupt gzip"
    );
    assert_eq!(read(cache, "manifest.tsv"), "old manifest");
    assert_eq!(read(cache, "gzip-verified-v1"), "old stamp");
}

#[test]
fn diamond_cache_corrupt_fasta_allows_missing_or_plain_empty_index() {
    let (tmp, index) = diamond_cache_fixture();
    let dir = tmp.path();
    let cache = index.parent().unwrap();
    let repair = || {
        corrupt_cached_fasta(cache);
        let log = run(dir, &[ENSURE_MIRROR], true);
        assert!(
            log.contains("downloading again") && log.contains("downloaded=true"),
            "{log}"
        );
        assert_eq!(read(cache, "uniprot_sprot.fasta.gz"), PROTEINS);
        assert!(read(cache, "manifest.tsv").contains("url\tmirror.gz\n"));
        assert_ne!(read(cache, "gzip-verified-v1"), "old stamp");
    };

    repair();
    assert_eq!(
        index.symlink_metadata().unwrap_err().kind(),
        std::io::ErrorKind::NotFound
    );
    fs::write(&index, "").unwrap();
    repair();
    assert_eq!(fs::read(&index).unwrap(), b"");
}

#[cfg(unix)]
#[test]
fn diamond_cache_corrupt_fasta_rejects_unsafe_indexes_before_download() {
    use std::os::unix::fs::{symlink, FileTypeExt};

    let (tmp, index) = diamond_cache_fixture();
    let dir = tmp.path();
    let cache = index.parent().unwrap();
    let fasta = cache.join("uniprot_sprot.fasta.gz");
    let partial = cache.join(".uniprot_sprot.fasta.gz.part");
    let checkpoint = partial.with_extension("part.resume");
    corrupt_cached_fasta(cache);
    fs::write(&partial, "prefix").unwrap();
    fs::write(&checkpoint, "checkpoint").unwrap();
    executable(&dir.join("transport"), "echo called > called");
    executable(&dir.join("tool"), "echo called > called");

    let reject = |detail: &str| {
        for command in [
            ENSURE_MIRROR,
            "db ensure swissprot --db-dir db --diamond-db --diamond-bin ./tool",
        ] {
            let err = run(dir, &[command], false);
            assert!(
                err.contains("invalid cached Swiss-Prot gzip FASTA")
                    && err.contains("invalid gzip header")
                    && err.contains("uniprot_sprot.fasta.gz")
                    && err.contains("uniprot_sprot.dmnd")
                    && err.contains("--db-dir")
                    && err.contains(detail)
                    && !err.contains("downloading again"),
                "{err}"
            );
            assert!(!dir.join("called").exists());
            assert_eq!(fs::read(&fasta).unwrap(), b"corrupt gzip");
            assert_eq!(read(cache, "manifest.tsv"), "old manifest");
            assert_eq!(read(cache, "gzip-verified-v1"), "old stamp");
            assert_eq!(fs::read(&partial).unwrap(), b"prefix");
            assert_eq!(fs::read(&checkpoint).unwrap(), b"checkpoint");
        }
    };

    for target in ["missing.dmnd", "uniprot_sprot.dmnd"] {
        symlink(target, &index).unwrap();
        reject("failed to resolve DIAMOND index link");
        assert_eq!(fs::read_link(&index).unwrap(), Path::new(target));
        fs::remove_file(&index).unwrap();
    }
    let target = cache.join("shared.dmnd");
    fs::write(&target, "").unwrap();
    symlink(&target, &index).unwrap();
    reject("non-empty regular file");
    assert_eq!(fs::read(&target).unwrap(), b"");
    fs::write(&target, "old index").unwrap();
    reject("DIAMOND index");
    assert_eq!(fs::read_link(&index).unwrap(), target);
    fs::remove_file(&index).unwrap();
    fs::rename(&target, &index).unwrap();
    reject("DIAMOND index");
    assert_eq!(fs::read(&index).unwrap(), b"old index");
    fs::remove_file(&index).unwrap();

    fs::create_dir(&index).unwrap();
    reject("not a regular file");
    fs::remove_dir(&index).unwrap();
    let fifo = Command::new("mkfifo").arg(&index).status().unwrap();
    assert!(fifo.success());
    reject("not a regular file");
    assert!(index.symlink_metadata().unwrap().file_type().is_fifo());
}

#[cfg(unix)]
#[test]
fn diamond_cache_skips_repair_preflight_when_disabled_or_fasta_is_valid() {
    let (tmp, index) = diamond_cache_fixture();
    let dir = tmp.path();
    let cache = index.parent().unwrap();
    let fasta = cache.join("uniprot_sprot.fasta.gz");
    std::os::unix::fs::symlink("uniprot_sprot.dmnd", &index).unwrap();
    corrupt_cached_fasta(cache);
    let err = run(dir, &[ENSURE_MIRROR, "--no-auto-download-db"], false);
    assert!(
        err.contains("invalid cached Swiss-Prot gzip FASTA")
            && err.contains("invalid gzip header")
            && !err.contains("dmnd"),
        "{err}"
    );
    assert_eq!(fs::read(&fasta).unwrap(), b"corrupt gzip");
    assert_eq!(read(cache, "manifest.tsv"), "old manifest");
    assert_eq!(read(cache, "gzip-verified-v1"), "old stamp");

    gzip(&fasta, PROTEINS.as_bytes());
    assert!(run(dir, &[ENSURE_MIRROR], true).contains("downloaded=false"));
    let err = run(dir, &[ENSURE_DIAMOND], false);
    assert!(
        err.contains("downloaded=false") && err.contains("failed to resolve DIAMOND index link"),
        "{err}"
    );
}

#[test]
fn diamond_cache_rejects_directory_before_locking() {
    let (tmp, index) = diamond_cache_fixture();
    let dir = tmp.path();
    fs::create_dir(&index).unwrap();
    fs::write(index.join("keep"), "original").unwrap();
    let err = run(dir, &[ENSURE_DIAMOND], false);
    assert!(
        err.contains("uniprot_sprot.dmnd") && err.contains("regular file"),
        "{err}"
    );
    assert_eq!(read(&index, "keep"), "original");
    assert!(!dir
        .join("db/locks/swissprot_current_diamond.flock")
        .exists());
}

#[cfg(unix)]
#[test]
fn diamond_cache_preserves_special_files_and_reuses_only_valid_links() {
    use std::os::unix::fs::{symlink, FileTypeExt};

    let (tmp, index) = diamond_cache_fixture();
    let dir = tmp.path();
    executable(&dir.join("tool"), "echo called > called");
    assert!(Command::new("mkfifo")
        .arg(&index)
        .status()
        .unwrap()
        .success());
    run(dir, &[ENSURE_DIAMOND], false);
    assert!(index.symlink_metadata().unwrap().file_type().is_fifo());
    fs::remove_file(&index).unwrap();

    symlink("shared.dmnd", &index).unwrap();
    let target = index.with_file_name("shared.dmnd");
    run(dir, &[ENSURE_DIAMOND], false);
    assert_eq!(fs::read_link(&index).unwrap(), Path::new("shared.dmnd"));
    fs::write(&target, "").unwrap();
    run(dir, &[ENSURE_DIAMOND], false);
    assert_eq!(fs::read(&target).unwrap(), b"");
    fs::write(&target, "original").unwrap();
    assert!(run(dir, &[ENSURE_DIAMOND], true).contains("created=false"));
    assert_eq!(fs::read_link(&index).unwrap(), Path::new("shared.dmnd"));
    assert_eq!(fs::read(&index).unwrap(), b"original");
    assert!(!dir.join("called").exists());
}

#[cfg(unix)]
fn makedb_stub(dir: &Path, body: &str) {
    let args = r#"test "$1" = makedb
        while [ "$1" != --db ]; do shift; done"#;
    executable(&dir.join("tool"), &format!("{args}\n{body}"));
}

#[cfg(unix)]
#[test]
fn diamond_cache_rechecks_held_lock_before_publishing() {
    use std::os::unix::fs::MetadataExt;

    for (change, message) in [
        ("/bin/mv $lock held; : > $lock", "cache lock replaced"),
        ("/bin/rm $lock", "failed to recheck cache lock"),
        (
            "/bin/mv $lock held; /bin/ln -s held $lock",
            "symlink lock path",
        ),
        ("/bin/ln $lock alias", "linked cache lock"),
    ] {
        for empty in [false, true] {
            let (tmp, index) = diamond_cache_fixture();
            let original = empty.then(|| fs::File::create(&index).unwrap());
            makedb_stub(
                tmp.path(),
                &format!(
                    r#"printf staged > "$2.dmnd"
                    cd db/locks
                    lock=swissprot_current_diamond.flock
                    {change}"#
                ),
            );
            let err = run(tmp.path(), &[ENSURE_DIAMOND], false);
            assert!(
                err.contains(message) && err.contains("swissprot_current_diamond.flock"),
                "{err}"
            );
            if let Some(file) = original {
                let entry = index.symlink_metadata().unwrap();
                assert!(entry.is_file());
                assert_eq!(entry.ino(), file.metadata().unwrap().ino());
                assert_eq!(entry.len(), 0);
            } else {
                assert_eq!(
                    index.symlink_metadata().unwrap_err().kind(),
                    std::io::ErrorKind::NotFound
                );
            }
        }
    }
}

#[cfg(unix)]
#[test]
fn diamond_cache_reuses_late_index_after_lock_change() {
    let (tmp, index) = diamond_cache_fixture();
    let dir = tmp.path();
    makedb_stub(
        dir,
        r#"printf staged > "$2.dmnd"
        /bin/ln db/locks/swissprot_current_diamond.flock alias
        printf other > db/swissprot/current/uniprot_sprot.dmnd"#,
    );
    assert!(run(dir, &[ENSURE_DIAMOND], true).contains("created=false"));
    fs::remove_file(dir.join("tool")).unwrap();
    assert!(run(dir, &[ENSURE_DIAMOND], true).contains("created=false"));
    assert_eq!(fs::read(&index).unwrap(), b"other");
}

#[cfg(unix)]
#[test]
fn diamond_cache_publishes_only_nonempty_regular_makedb_output() {
    let (tmp, index) = diamond_cache_fixture();
    let dir = tmp.path();
    fs::write(&index, "").unwrap();
    for body in [
        r#"printf index > "$2.data"; /bin/ln -s "${2##*/}.data" "$2.dmnd""#,
        r#": > "$2.dmnd""#,
    ] {
        makedb_stub(dir, body);
        let err = run(dir, &[ENSURE_DIAMOND], false);
        assert!(
            err.contains("makedb") && err.contains("regular file"),
            "{err}"
        );
        assert!(index.symlink_metadata().unwrap().is_file());
        assert_eq!(fs::read(&index).unwrap(), b"");
    }
    assert_eq!(
        read(index.parent().unwrap(), "uniprot_sprot.fasta.gz"),
        PROTEINS
    );

    makedb_stub(dir, r#"printf index > "$2.dmnd""#);
    assert!(run(dir, &[ENSURE_DIAMOND], true).contains("created=true"));
    fs::remove_file(dir.join("tool")).unwrap();
    assert!(run(dir, &[ENSURE_DIAMOND], true).contains("created=false"));
    assert_eq!(fs::read(&index).unwrap(), b"index");
}

#[cfg(unix)]
fn diamond_rows_fixture() -> tempfile::TempDir {
    diamond_fixture(r#"/bin/cat "$query.tsv" > "$out""#)
}

#[cfg(unix)]
fn diamond_fixture(write_output: &str) -> tempfile::TempDir {
    let tmp = fixture();
    let dir = tmp.path();
    fs::write(dir.join("uniprot_sprot.dmnd"), "index").unwrap();
    for query in ["primary.fa", "alt.fa"] {
        fs::write(dir.join(query), format!(">q\n{CODING}\n")).unwrap();
    }
    let script = r#"
        mode=$1
        while [ "$#" -gt 0 ]; do
            case "$1" in
                --query) query=$2 ;;
                --out) out=$2 ;;
            esac
            shift
        done
        if [ "$mode" = blastx ] && [ -f blastp.tsv ]; then
            echo 'Error: Invalid genetic code id.' >&2
            exit 1
        fi
        if [ "$mode" = blastp ]; then query=blastp; fi
    "#;
    executable(&dir.join("tool"), &format!("{script}\n{write_output}"));
    tmp
}

#[cfg(unix)]
const DIAMOND_QUERY: &str = "swissprot annotate --query primary.fa --diamond-bin ./tool \
                             --no-auto-download-db --evidence-out hits";

#[cfg(unix)]
const DIAMOND_CANDIDATES: [&str; 3] = [
    DIAMOND_QUERY,
    LOCAL,
    "--genetic-code 6 --candidate-fasta alt=alt.fa --candidate-summary summary.tsv",
];

#[cfg(unix)]
fn assert_diamond_rejected(dir: &Path, message: &str, changed_by_tool: Option<&str>) {
    use std::time::{Duration, Instant};

    let outputs = ["hits", "alt.fa.swissprot.tsv", "summary.tsv"];
    for name in outputs {
        fs::write(dir.join(name), name).unwrap();
    }
    // A regression that opens the FIFO would otherwise wait forever for a writer.
    let mut child = cli(dir, &DIAMOND_CANDIDATES)
        .env("TMPDIR", dir)
        .stderr(std::process::Stdio::piped())
        .spawn()
        .unwrap();
    let start = Instant::now();
    while child.try_wait().unwrap().is_none() {
        if start.elapsed() > Duration::from_secs(10) {
            child.kill().unwrap();
            child.wait().unwrap();
            panic!("swissprot annotate hung waiting for evidence");
        }
        std::thread::sleep(Duration::from_millis(10));
    }
    let output = child.wait_with_output().unwrap();
    let err = String::from_utf8(output.stderr).unwrap();
    assert!(!output.status.success() && err.contains(message), "{err}");
    for name in outputs {
        if Some(name) != changed_by_tool {
            assert!(dir.join(name).symlink_metadata().unwrap().is_file());
            assert_eq!(read(dir, name), name);
        }
    }
}

#[cfg(unix)]
#[test]
fn diamond_rejects_nonregular_or_missing_staged_evidence() {
    for query in ["primary.fa", "alt.fa", "blastp"] {
        for (action, message) in [
            (r#"/bin/ln -s "$PWD/empty" "$out""#, "not a regular file"),
            (r#"/usr/bin/mkfifo "$out""#, "not a regular file"),
            (":", "failed to open"),
        ] {
            let tmp = diamond_fixture(&format!(
                r#"if [ "$query" = {query} ]; then {action}; else : > "$out"; fi"#
            ));
            let dir = tmp.path();
            fs::write(dir.join("empty"), "").unwrap();
            if query == "blastp" {
                fs::write(dir.join("blastp.tsv"), "").unwrap();
            }
            assert_diamond_rejected(dir, message, None);
        }
    }
}

#[cfg(unix)]
#[test]
fn diamond_rechecks_destinations_before_publishing_any_output() {
    use std::os::unix::fs::FileTypeExt;

    for changed in ["hits", "alt.fa.swissprot.tsv", "summary.tsv"] {
        let tmp = diamond_fixture(&format!(
            r#": > "$out"
            if [ "$query" = alt.fa ]; then
                /bin/mv {changed} saved
                /usr/bin/mkfifo {changed}
            fi"#
        ));
        let dir = tmp.path();
        assert_diamond_rejected(dir, "not a regular file", Some(changed));
        let entry = dir.join(changed).symlink_metadata().unwrap();
        assert!(entry.file_type().is_fifo());
        assert_eq!(read(dir, "saved"), changed);
    }

    let tmp = diamond_fixture(r#": > "$out"; /bin/ln -sf primary.fa summary.tsv"#);
    assert_diamond_rejected(tmp.path(), "aliases query FASTA", Some("summary.tsv"));
    assert!(tmp.path().join("summary.tsv").is_symlink());
}

#[cfg(unix)]
#[test]
fn diamond_accepts_empty_evidence_and_replaces_only_the_destination_link() {
    let tmp = diamond_fixture(r#": > "$out""#);
    let dir = tmp.path();
    fs::write(dir.join("target"), "previous").unwrap();
    std::os::unix::fs::symlink("target", dir.join("hits")).unwrap();
    run(dir, &DIAMOND_CANDIDATES, true);
    for name in ["hits", "alt.fa.swissprot.tsv"] {
        let meta = dir.join(name).symlink_metadata().unwrap();
        assert!(meta.is_file() && meta.len() == 0);
    }
    assert_eq!(read(dir, "target"), "previous");
    assert!(read(dir, "summary.tsv").ends_with("\tno_hit\n"));
}

#[cfg(unix)]
#[test]
fn diamond_invalid_ranking_fields_preserve_evidence_and_summary() {
    let tmp = diamond_rows_fixture();
    let dir = tmp.path();
    let good = "q\tA\t100\t20\t0\t0\t1\t60\t1\t20\t1e-20\t50\t1\tA\n";
    let outputs = ["hits", "alt.fa.swissprot.tsv", "summary.tsv"];
    for name in outputs {
        fs::write(dir.join(name), "previous").unwrap();
    }
    for (file, column, identity, score) in [
        ("primary.fa.tsv", "bitscore", "95", "NaN"),
        ("alt.fa.tsv", "pident", "inf", "49"),
        ("alt.fa.tsv", "pident", "101", "49"),
    ] {
        fs::write(dir.join("primary.fa.tsv"), good).unwrap();
        fs::write(dir.join("alt.fa.tsv"), good).unwrap();
        let rows =
            format!("{good}q\tB\t{identity}\t20\t0\t0\t1\t60\t1\t20\t1e-20\t{score}\t1\tB\n");
        fs::write(dir.join(file), rows).unwrap();
        let err = run(
            dir,
            &[
                DIAMOND_QUERY,
                LOCAL,
                "--candidate-fasta alt=alt.fa --candidate-summary summary.tsv",
            ],
            false,
        );
        assert!(err.contains("DIAMOND outfmt6 line 2"), "{err}");
        assert!(err.contains(column), "{err}");
        for name in outputs {
            assert_eq!(read(dir, name), "previous", "{name}");
        }
    }
}

#[cfg(unix)]
#[test]
fn diamond_checks_translated_scores_before_discarding_duplicate_subjects() {
    let tmp = diamond_rows_fixture();
    let dir = tmp.path();
    fs::write(dir.join("hits"), "previous").unwrap();
    let rows = "0:60:1:q\tA\t100\t20\t0\t0\t1\t20\t1\t20\t1e-20\t50\t0\tA\n\
                0:60:-1:q\tA\t90\t20\t0\t0\t1\t20\t1\t20\t1e-20\t-inf\t0\tA\n";
    fs::write(dir.join("blastp.tsv"), rows).unwrap();
    let args = [DIAMOND_QUERY, LOCAL, "--genetic-code 6"];
    let err = run(dir, &args, false);
    assert!(err.contains("line 2") && err.contains("bitscore"), "{err}");
    assert_eq!(read(dir, "hits"), "previous");

    fs::write(dir.join("blastp.tsv"), rows.replace("-inf", "45")).unwrap();
    run(dir, &args, true);
    assert_eq!(
        read(dir, "hits"),
        "q\tA\t100\t20\t0\t0\t1\t60\t1\t20\t1e-20\t50\t1\tA\n"
    );
}

#[cfg(unix)]
#[test]
fn diamond_zero_margin_allows_ties_and_identity_endpoints() {
    let tmp = diamond_rows_fixture();
    let dir = tmp.path();
    let rows = "q\tB\t0\t20\t0\t0\t1\t60\t1\t20\t1e-20\t50\t1\tB\n\
                q\tA\t100\t20\t0\t0\t1\t60\t1\t20\t1e-20\t50\t1\tA\n";
    fs::write(dir.join("primary.fa.tsv"), rows).unwrap();
    fs::write(dir.join("alt.fa.tsv"), rows).unwrap();
    for (margin, ambiguous) in [("", true), ("--top-hit-min-bitscore-margin=0", false)] {
        run(
            dir,
            &[
                DIAMOND_QUERY,
                LOCAL,
                "--candidate-fasta alt=alt.fa --candidate-summary summary.tsv",
                margin,
            ],
            true,
        );
        assert_eq!(read(dir, "hits"), rows);
        let summary = read(dir, "summary.tsv");
        let expected = format!("\tA\tA\t50.000000\t50.000000\t0.000000\t{ambiguous}\t");
        assert!(summary.contains(&expected), "{summary}");
    }
}

#[cfg(unix)]
#[test]
fn diamond_gzip_publishes_only_validated_annotation() {
    let tmp = diamond_rows_fixture();
    let dir = tmp.path();
    let args = [
        SHORT,
        LOCAL,
        "--diamond-bin ./tool --no-auto-download-db --annotation-out hits.tsv.gz",
    ];
    let rows = dir.join("full.fa.gz.tsv");
    let dest = dir.join("hits.tsv.gz");
    let hit = "tx1\tP1\t100\t20\t0\t0\t1\t60\t1\t20\t1e-20\t50\t1\tTest\n";
    fs::write(&rows, hit).unwrap();
    run(dir, &args, true);
    assert_eq!(read(dir, "hits.tsv.gz"), hit);
    let before = fs::read(&dest).unwrap();

    fs::write(&rows, format!("{hit}invalid\n")).unwrap();
    let err = run(dir, &args, false);
    assert!(err.contains("failed to parse"), "{err}");
    assert_eq!(fs::read(&dest).unwrap(), before);

    fs::write(&rows, "").unwrap();
    run(dir, &args, true);
    assert!(fs::read(&dest).unwrap().starts_with(b"\x1f\x8b"));
    assert_eq!(read(dir, "hits.tsv.gz"), "");
}

#[cfg(unix)]
#[test]
fn diamond_is_default_and_publishes_only_validated_evidence() {
    let tmp = fixture();
    let dir = tmp.path();
    executable(
        &dir.join("tool"),
        r#"
        mode=$1
        shift
        while [ "$#" -gt 0 ]; do
            case "$1" in
                --db) db=$2 ;;
                --threads) threads=$2 ;;
                --query-gencode) code=$2 ;;
                --query) query=$2 ;;
                --out) out=$2 ;;
            esac
            shift
        done
        test "$threads" = 2
        if [ "$mode" = makedb ]; then
            echo index > "$db.dmnd"
            exit 0
        fi
        test "$mode" = blastx
        test "$code" = 6
        test "$query" = rep.fa
        test -s "$query"
        if [ -e fail ]; then echo partial > "$out"; exit 1; fi
        if [ -e invalid ]; then echo invalid > "$out"; exit 0; fi
        if [ -e missing ]; then exit 0; fi
        printf 'tx1\tP1\t100\t20\t0\t0\t1\t60\t1\t20\t1e-20\t50\t1\tTest\n' > "$out"
    "#,
    );
    let diamond = "--diamond-bin ./tool --genetic-code 6 --no-auto-download-db";
    let args = [
        SHORT,
        LOCAL,
        diamond,
        "--representatives rep.fa --annotation-out hits",
    ];
    fs::write(dir.join("hits"), "previous").unwrap();
    for (file, message) in [
        ("fail", "diamond blastx failed"),
        ("invalid", "failed to parse"),
        ("missing", "failed to open"),
    ] {
        fs::write(dir.join(file), "").unwrap();
        let err = run(dir, &args, false);
        assert!(err.contains(message), "{err}");
        assert_eq!(read(dir, "hits"), "previous");
        fs::remove_file(dir.join(file)).unwrap();
    }
    run(dir, &args, true);
    assert!(read(dir, "hits").starts_with("tx1\tP1\t"));
    run(
        dir,
        &[
            "swissprot annotate --mode annotate --query rep.fa --evidence-out control",
            LOCAL,
            diamond,
            "--threads 2",
        ],
        true,
    );
    assert_eq!(read(dir, "hits"), read(dir, "control"));
}
