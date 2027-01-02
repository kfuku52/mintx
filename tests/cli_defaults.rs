//! The CLI expands a single output name. Explicit-only mode and the Rust
//! library remain available for callers that manage every file themselves.
use std::fs;
use std::io::Read;
use std::path::Path;
use std::process::{Command, Output};

const SHORT: &[&str] = &[
    "fa",
    "representatives.fa",
    "representative-map.tsv",
    "quant.tsv",
    "representative-quant.tsv",
    "component-confidence.tsv",
    "report.tsv",
];

fn fixture() -> tempfile::TempDir {
    let dir = tempfile::tempdir().unwrap();
    let mut state = 42u64;
    let insert: String = (0..480)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect();
    let reads: String = (1..=8).map(|i| format!(">r{i}\n{insert}\n")).collect();
    fs::write(dir.path().join("reads"), reads).unwrap();
    dir
}

fn command(dir: &Path, flags: &[&str]) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_mintx"));
    cmd.current_dir(dir)
        .env("MINTX_CURL", dir.join("no-transport"))
        .env("MINTX_DB_DIR", dir.join("db"))
        .arg("assemble")
        .args(flags);
    cmd
}

fn success(out: Output) -> String {
    let err = String::from_utf8(out.stderr).unwrap();
    assert!(out.status.success(), "{err}");
    err
}

fn run(dir: &Path, flags: &[&str]) -> String {
    success(command(dir, flags).output().unwrap())
}

fn text(dir: &Path, file: &str) -> String {
    let mut s = String::new();
    mintx_io::open_text(&dir.join(file))
        .unwrap()
        .read_to_string(&mut s)
        .unwrap();
    s
}

fn files(dir: &Path, expected: &[&str]) {
    let mut names = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect::<Vec<_>>();
    names.sort();
    let mut expected = expected.to_vec();
    expected.sort();
    assert_eq!(names, expected);
}

#[test]
fn short_defaults_equal_explicit_results_from_one_fit() {
    let temp = fixture();
    let d = temp.path();
    let err = run(d, &["-i", "reads", "-o", "a/sample.fa"]);
    assert_eq!(err.matches("fragments assigned").count(), 1);
    assert!(err.contains("of 8 fragments assigned"));
    assert!(text(d, "a/sample.fa").contains(">tx1"));
    let names: Vec<_> = SHORT
        .iter()
        .map(|suffix| format!("sample.{suffix}"))
        .collect();
    files(
        &d.join("a"),
        &names.iter().map(String::as_str).collect::<Vec<_>>(),
    );
    run(
        d,
        &[
            "-i",
            "reads",
            "-o",
            "b/sample.fa",
            "--no-default-outputs",
            "--representatives",
            "b/sample.representatives.fa",
            "--representative-map",
            "b/sample.representative-map.tsv",
            "--quant-out",
            "b/sample.quant.tsv",
            "--representative-quant",
            "b/sample.representative-quant.tsv",
            "--component-confidence",
            "b/sample.component-confidence.tsv",
            "--report",
            "b/sample.report.tsv",
        ],
    );
    for name in &names {
        let stable = |sub| {
            let bytes = fs::read(d.join(sub).join(name)).unwrap();
            if name == "sample.report.tsv" {
                return bytes
                    .split_inclusive(|b| *b == b'\n')
                    .filter(|line| {
                        !line
                            .split(|b| *b == b'\t')
                            .next()
                            .unwrap()
                            .ends_with(b"_ms")
                    })
                    .flatten()
                    .copied()
                    .collect();
            }
            bytes
        };
        assert_eq!(stable("a"), stable("b"), "{name}");
    }
    run(
        d,
        &["-i", "reads", "-o", "c/sample.fa", "--no-default-outputs"],
    );
    files(&d.join("c"), &["sample.fa"]);
    assert_eq!(text(d, "c/sample.fa"), text(d, "a/sample.fa"));
    let config = mintx_v3::Config::new("reads", "sample.fa");
    assert!(
        config.report.is_none()
            && config.representatives.is_none()
            && config.confidence.is_none()
            && config.quant_out.is_none()
            && config.representative_quant.is_none()
    );
}

#[test]
fn hybrid_defaults_follow_the_primary_name_and_each_override_is_independent() {
    let temp = fixture();
    let d = temp.path();
    let err = run(
        d,
        &[
            "-i",
            "reads",
            "--long",
            "reads",
            "-o",
            "out/library.v1.fa.gz",
            "--representatives",
            "out/custom.fa",
            "--quant-out",
            "out/counts",
            "--representative-grouping",
            "standard",
            "--supported-catalog",
            "out/support.fa",
            "--no-bias",
            "--quality-aware",
            "--bootstraps",
            "2",
            "--bootstrap-out",
            "out/boot.tsv",
            "--quant-max-reads",
            "5",
        ],
    );
    assert!(err.contains("of 5 fragments assigned"), "{err}");
    let compressed = [
        "library.v1.fa.gz",
        "library.v1.representative-map.tsv.gz",
        "library.v1.representative-quant.tsv.gz",
        "library.v1.component-confidence.tsv.gz",
        "library.v1.report.tsv.gz",
        "library.v1.long-evidence.tsv.gz",
    ];
    let plain = ["custom.fa", "counts", "boot.tsv", "support.fa"];
    files(&d.join("out"), &[&compressed[..], &plain[..]].concat());
    for name in compressed.into_iter().chain(plain) {
        let path = format!("out/{name}");
        assert_eq!(
            fs::read(d.join(&path)).unwrap().starts_with(&[0x1f, 0x8b]),
            name.ends_with(".gz")
        );
        assert!(!text(d, &path).is_empty());
    }
    let err = run(
        d,
        &[
            "-i",
            "reads",
            "--long",
            "reads",
            "-o",
            "off/run.fasta",
            "--no-long-evidence",
            "--no-representatives",
            "--no-report",
            "--no-component-confidence",
        ],
    );
    files(&d.join("off"), &["run.fasta", "run.quant.tsv"]);
    assert!(err.contains("of 8 fragments assigned"));
}

#[test]
fn only_applicable_outputs_and_options_in_long_mode() {
    let temp = fixture();
    let d = temp.path();
    run(d, &["--long", "reads", "-o", "long/all.fa"]);
    files(
        &d.join("long"),
        &["all.fa", "all.long-evidence.tsv", "all.report.tsv"],
    );
    run(
        d,
        &[
            "--long",
            "reads",
            "-o",
            "long/off.fa",
            "--no-report",
            "--no-long-evidence",
        ],
    );
    assert_eq!(text(d, "long/all.fa"), text(d, "long/off.fa"));
    files(
        &d.join("long"),
        &[
            "all.fa",
            "all.long-evidence.tsv",
            "all.report.tsv",
            "off.fa",
        ],
    );
    for flags in [
        &["--no-quant"][..],
        &["--no-representatives"],
        &["--no-component-confidence"],
        &["--no-bias"],
        &["--quality-aware"],
        &["--representative-map", "m"],
        &["--representative-selection", "standard"],
        &["--quant-max-reads", "1"],
        &["--trim", "on"],
        &["--trim", "off"],
        &["--trim", "auto"],
        &["--trim-quality"],
    ] {
        let out = command(d, &["--long", "reads", "-o", "bad.fa"])
            .args(flags)
            .output()
            .unwrap();
        assert!(!out.status.success(), "{flags:?}");
        assert!(!d.join("bad.fa").exists());
    }
}

#[test]
fn zero_transcripts_keep_headers_and_no_quant_avoids_the_second_pass() {
    let temp = fixture();
    let d = temp.path();
    run(d, &["-i", "reads", "-l", "10000", "-o", "empty.fa.gz"]);
    for suffix in SHORT {
        let contents = text(d, &format!("empty.{suffix}.gz"));
        if suffix.ends_with("fa") {
            assert!(contents.is_empty());
        } else if *suffix == "report.tsv" {
            assert!(contents.contains("output_records\t0\n"));
        } else {
            assert_eq!(contents.lines().count(), 1, "{suffix}");
        }
    }
    let err = run(d, &["-i", "reads", "-o", "out/tx", "--no-quant"]);
    assert!(!err.contains("mintx quant:"));
    files(
        &d.join("out"),
        &[
            "tx",
            "tx.representatives.fa",
            "tx.representative-map.tsv",
            "tx.report.tsv",
            "tx.component-confidence.tsv",
        ],
    );
}

#[test]
fn implicit_quant_replays_stdin_and_keeps_the_assembly_on_a_bad_tail() {
    let temp = fixture();
    let d = temp.path();
    fs::create_dir(d.join("scratch")).unwrap();
    let stdin = || fs::File::open(d.join("reads")).unwrap();
    let assemble = |name| {
        command(
            d,
            &[
                "-i",
                "-",
                "-o",
                name,
                "--assembly-max-reads",
                "4",
                "--scratch-dir",
                "scratch",
            ],
        )
        .stdin(stdin())
        .output()
        .unwrap()
    };
    let err = success(assemble("good.fa"));
    assert!(err.contains("of 8 fragments assigned"));
    assert!(text(d, "good.report.tsv").contains("input_records\t4\n"));
    assert!(text(d, "good.representative-quant.tsv").contains("8.000000"));
    files(&d.join("scratch"), &[]);
    fs::write(d.join("reads"), format!("{}@broken\n", text(d, "reads"))).unwrap();
    let out = assemble("bad.fa");
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("unexpected EOF"));
    assert_eq!(text(d, "bad.fa"), text(d, "good.fa"));
    assert!(d.join("bad.report.tsv").exists());
    assert!(!d.join("bad.quant.tsv").exists() && !d.join("bad.representative-quant.tsv").exists());
    files(&d.join("scratch"), &[]);
}

#[test]
fn conflicts_and_aliases_precede_reads_or_transfer() {
    let temp = fixture();
    let d = temp.path();
    for flags in [
        &["--no-report", "--report", "r"][..],
        &["--no-quant", "--quant-out", "q"],
        &["--no-quant", "--representative-quant", "q"],
        &["--no-quant", "--seq-bias"],
        &["--no-quant", "--quant-max-bases", "10"],
        &["--no-representatives", "--representative-quant", "q"],
        &["--no-representatives", "--supported-catalog", "s"],
        &["--no-representatives", "--representative-map", "m"],
        &["--no-component-confidence", "--component-confidence", "c"],
        &["--no-long-evidence"],
        &[
            "--long",
            "reads",
            "--no-long-evidence",
            "--long-evidence",
            "l",
        ],
        &["--no-default-outputs", "--representative-map", "m"],
        &["--no-default-outputs", "--quant-max-reads", "4"],
        &["--filtered", "./sample.quant.tsv"],
        &["--gfa", "sample.report.tsv/g"],
        &["--annotation-out", "sample.representative-map.tsv"],
        &[
            "--lineage",
            "missing",
            "--completeness-out",
            "sample.component-confidence.tsv",
        ],
    ] {
        let out = command(
            d,
            &[
                "-i",
                "ERR42",
                "--sra-cache",
                "cache",
                "--read-source",
                "ena",
                "-o",
                "sample.fa",
            ],
        )
        .args(flags)
        .output()
        .unwrap();
        assert!(!out.status.success(), "{flags:?}");
        files(d, &["reads"]);
    }
    fs::hard_link(d.join("reads"), d.join("sample.representatives.fa")).unwrap();
    let out = command(d, &["-i", "reads", "-o", "sample.fa"])
        .output()
        .unwrap();
    assert!(String::from_utf8_lossy(&out.stderr).contains("aliases"));
    assert!(!d.join("sample.fa").exists());
}

#[test]
fn only_explicit_paths_can_replace_files() {
    let temp = fixture();
    let d = temp.path();
    fs::write(d.join("tx.fa"), "original").unwrap();
    fs::write(d.join("tx.quant.tsv"), "keep").unwrap();
    for name in ["tx.fa", "missing/../tx.fa"] {
        let out = command(d, &["-i", "absent", "-o", name]).output().unwrap();
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("already exists"),
            "{out:?}"
        );
        assert_eq!(text(d, "tx.fa"), "original");
        assert_eq!(text(d, "tx.quant.tsv"), "keep");
        assert!(!d.join("missing").exists());
    }
    run(
        d,
        &["-i", "reads", "-o", "tx.fa", "--quant-out", "tx.quant.tsv"],
    );
    assert!(text(d, "tx.quant.tsv").starts_with("Name\t"));
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink("absent", d.join("dangling.report.tsv")).unwrap();
        let out = command(d, &["-i", "reads", "-o", "dangling.fa"])
            .output()
            .unwrap();
        assert!(!out.status.success());
        assert!(d.join("dangling.report.tsv").is_symlink());
        assert!(!d.join("dangling.fa").exists());
    }
}
