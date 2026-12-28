use std::fs;
use std::io::Write;
use std::process::Command;

use flate2::{write::GzEncoder, Compression};

#[test]
fn assembly_rejects_colliding_outputs_before_writing() {
    let dir = tempfile::tempdir().unwrap();
    let reads = b">r\nACGTACGTACGTACGT\n";
    fs::write(dir.path().join("input.fa"), reads).unwrap();
    fs::hard_link(dir.path().join("input.fa"), dir.path().join("alias.fa")).unwrap();
    let mut paths = vec![
        ("input.fa", "report"),
        ("alias.fa", "report"),
        ("new/../alias.fa", "report"),
        ("out.fa", "./out.fa"),
    ];
    if dir.path().join("INPUT.FA").exists() {
        paths.push(("out.fa", "OUT.FA"));
    }
    fs::write(dir.path().join("é.probe"), []).unwrap();
    if dir.path().join("e\u{301}.probe").exists() {
        paths.push(("é.fa", "e\u{301}.fa"));
    }
    for (out, report) in paths {
        let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir.path())
            .args(["assemble", "-1", "input.fa", "-o", out, "--report", report])
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains("aliases"));
        assert_eq!(fs::read(dir.path().join("input.fa")).unwrap(), reads);
        assert_eq!(fs::read(dir.path().join("alias.fa")).unwrap(), reads);
        assert!(!dir.path().join("new").exists());
        assert!(!dir.path().join("out.fa").exists());
    }
}

#[test]
fn assembly_checks_directory_syntax_before_replacing_the_report() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let report = dir.join("report");
    fs::write(dir.join("input.fa"), b">r\nACGTACGTACGTACGT\n").unwrap();
    fs::write(&report, b"previous report").unwrap();
    let run = |out: &str| {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .args([
                "assemble", "-i", "input.fa", "--report", "report", "-o", out,
            ])
            .output()
            .unwrap()
    };
    for out in [
        "missing/",
        "missing/.",
        "missing/child/..",
        #[cfg(windows)]
        "missing\\",
    ] {
        let result = run(out);
        assert!(!result.status.success(), "{result:?}");
        assert_eq!(fs::read(&report).unwrap(), b"previous report", "{out}");
        assert!(!dir.join("missing").exists(), "{out}");
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(
            stderr.contains(&format!("output path {out} is a directory")),
            "{stderr}"
        );
    }

    let name = if cfg!(unix) { "out.fa." } else { "out.fa" };
    let result = run(&format!("nested/./sub/../{name}"));
    assert!(result.status.success(), "{result:?}");
    assert!(dir.join("nested").join(name).is_file());
    assert_ne!(fs::read(&report).unwrap(), b"previous report");
}

fn assemble_with_report(dir: &std::path::Path, out: &str, report: &str) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args(["assemble", "-i", "input", "-o", out, "--report", report])
        .output()
        .unwrap()
}

#[test]
fn assembly_checks_parents_before_replacing_the_report() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("input"), b">r\nACGTACGTACGTACGT\n").unwrap();
    fs::write(dir.join("keep"), b"keep me").unwrap();
    fs::write(dir.join("report"), b"previous report").unwrap();
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink("keep", dir.join("link")).unwrap();
        std::os::unix::fs::symlink("absent", dir.join("dangling")).unwrap();
    }
    for out in [
        "part/../keep/../result",
        "part/../part",
        #[cfg(unix)]
        "part/../link/../result",
        #[cfg(unix)]
        "part/../dangling/../result",
        #[cfg(unix)]
        "dangling/result",
    ] {
        let result = assemble_with_report(dir, out, "report");
        assert!(!result.status.success(), "{out}");
        assert_eq!(
            fs::read(dir.join("report")).unwrap(),
            b"previous report",
            "{out}"
        );
        assert_eq!(fs::read(dir.join("keep")).unwrap(), b"keep me", "{out}");
        assert!(!dir.join("part").exists(), "{out}");
        assert!(!dir.join("result").exists(), "{out}");
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(
            stderr.contains(out) && stderr.contains("directory"),
            "{stderr}"
        );
    }
    #[cfg(unix)]
    {
        assert!(dir.join("link").is_symlink());
        assert!(dir.join("dangling").is_symlink());
        let result = assemble_with_report(dir, "part/../link", "report");
        assert!(result.status.success(), "{result:?}");
        assert!(dir.join("link").is_file());
        assert!(!dir.join("link").is_symlink());
        assert_eq!(fs::read(dir.join("keep")).unwrap(), b"keep me");
    }
}

#[test]
fn assembly_rejects_file_outputs_needed_as_directories_in_either_order() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("input"), b">r\nACGTACGTACGTACGT\n").unwrap();
    for (file, nested) in [
        ("part", "part/../result"),
        ("part", "part/sub/../../result"),
        ("part/sub", "part/sub/../../result"),
    ] {
        for (out, report) in [(file, nested), (nested, file)] {
            let result = assemble_with_report(dir, out, report);
            assert!(!result.status.success(), "{out} {report}");
            assert!(!dir.join("part").exists(), "{out} {report}");
            assert!(!dir.join("result").exists(), "{out} {report}");
            let stderr = String::from_utf8_lossy(&result.stderr);
            assert!(
                stderr.contains(&format!("output path {out} overlaps report {report}"))
                    || stderr.contains(&format!("report path {report} overlaps output {out}")),
                "{stderr}"
            );
        }
    }

    let result = assemble_with_report(dir, "part/report", "part/a/../result");
    assert!(result.status.success(), "{result:?}");
    assert!(dir.join("part/report").is_file());
    assert!(dir.join("part/result").is_file());

    let result = assemble_with_report(dir, "shared/child", "shared/../result");
    assert!(result.status.success(), "{result:?}");
    assert!(dir.join("shared/child").is_file());
    assert!(dir.join("result").is_file());
}

#[cfg(unix)]
#[test]
fn assembly_rejects_special_outputs_before_replacing_the_report() {
    use std::os::unix::fs::{symlink, FileTypeExt};

    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("input.fa"), b">r\nACGTACGTACGTACGT\n").unwrap();
    fs::write(dir.join("report"), b"previous report").unwrap();
    let pipe = dir.join("pipe");
    assert!(Command::new("mkfifo")
        .arg(&pipe)
        .status()
        .unwrap()
        .success());
    symlink("pipe", dir.join("link")).unwrap();

    // Assembly publishes the report before the primary FASTA.
    for out in ["pipe", "new/../link"] {
        let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .args([
                "assemble", "-1", "input.fa", "-o", out, "--report", "report",
            ])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(!result.status.success(), "{stderr}");
        assert!(
            stderr.contains(&format!("output path {out} is not a regular file")),
            "{stderr}"
        );
        assert_eq!(fs::read(dir.join("report")).unwrap(), b"previous report");
        assert!(pipe.symlink_metadata().unwrap().file_type().is_fifo());
        assert!(dir.join("link").is_symlink());
        assert!(!dir.join("new").exists());
    }
}

#[cfg(unix)]
#[test]
fn missing_parent_does_not_hide_a_directory_symlink() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let fasta = b">tx\nACGTACGTACGTACGTACGT\n";
    let map = b"tx\tg\n";
    fs::create_dir_all(dir.join("data/subdir")).unwrap();
    std::os::unix::fs::symlink("data/subdir", dir.join("link")).unwrap();
    fs::write(dir.join("input.fa"), fasta).unwrap();
    fs::write(dir.join("data/genes.tsv"), map).unwrap();
    let run = |out: &str| {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .args([
                "representatives",
                "-i",
                "input.fa",
                "--gene-map",
                "data/genes.tsv",
                "-o",
                out,
            ])
            .output()
            .unwrap()
    };
    // The second ".." must follow the symlink before moving up a directory.
    let result = run("new/../link/../genes.tsv");
    assert!(!result.status.success(), "{result:?}");
    assert!(String::from_utf8_lossy(&result.stderr).contains("aliases gene-map"));
    assert_eq!(fs::read(dir.join("data/genes.tsv")).unwrap(), map);
    assert!(!dir.join("new").exists());

    let result = run("new/../link/../selected.fa");
    assert!(result.status.success(), "{result:?}");
    assert_eq!(
        fs::read(dir.join("data/selected.fa")).unwrap(),
        b">tx len=20\nACGTACGTACGTACGTACGT\n"
    );
    assert_eq!(fs::read(dir.join("input.fa")).unwrap(), fasta);
    assert_eq!(fs::read(dir.join("data/genes.tsv")).unwrap(), map);
}

#[test]
fn public_run_cache_conflicts_precede_creation_and_transfer() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("tx.fa"), b">tx\nACGT\n").unwrap();
    fs::write(dir.join("out"), b"keep").unwrap();
    for args in [
        "assemble -i DRR016127 --sra-cache work/../cache -o work",
        "quant -i DRR016127 --transcripts tx.fa --sra-cache work/sub/../../cache -o work/sub",
        "assemble -i DRR016127 --long SRR12 --sra-cache work/../cache -o out --report work",
        "assemble -i DRR016127 --long SRR12 --sra-cache cache -o out --report cache/ddbj/DRR016127/log",
        "assemble -i DRR016127 --long SRR12 --sra-cache cache -o out --report cache/ddbj/DRR016127/.lock/../../../../report",
        "quant -i DRR016127 --transcripts tx.fa --sra-cache cache -o cache/ddbj/DRR016127/.lock/../../../../out",
        "assemble -i ERR42 --read-source ena --sra-cache cache -o cache/ena/ERR42/reads/../../../../result",
        "assemble -i ERR42 --read-source sra --sra-cache cache -o cache/ERR42/.lock/../../../result",
        "assemble -i DRR016127 --long SRR12 --sra-cache cache -o cache/ena/DRR016127/tx.fa",
        "assemble -i DRR016127 --read-source ddbj --sra-cache cache -o cache/ddbj/DRR016127/.lock",
        "quant -i DRR016127 --transcripts tx.fa --sra-cache cache -o cache/ddbj/DRR016127/q",
        "assemble -i ERR42 --read-source ena --sra-cache cache -o cache/ena/ERR42/.lock",
        "assemble -i err42 --read-source ena --sra-cache cache -o out --report cache/ena",
        "assemble -i ERR42 --read-source sra --sra-cache cache -o cache/ERR42/report",
        "assemble --long SRR12 --sra-cache cache -o out --long-evidence cache/SRR12/hits",
        "assemble -i ERR42 --long SRR12 --read-source ena --sra-cache cache \
         -o out --annotation-out cache/ena/ERR42/hits.tsv",
        "assemble -i ERR42 --long SRR12 --read-source ena --sra-cache cache \
         -o out --report cache/SRR12/report",
        "quant -i ERR42 --read-source ena --transcripts tx.fa --sra-cache cache -o cache",
        "quant -i err42 --read-source ena --transcripts tx.fa --sra-cache cache \
         -o cache/other/../ena/ERR42/fit.tsv",
        "quant -i ERR42 --transcripts tx.fa -o out --bootstraps 1 \
         --bootstrap-out xdg/mintx/sra/ena/ERR42/boot.tsv",
        "quant -i ERR42 --sra-lite --transcripts tx.fa -o xdg/mintx/sra/ERR42/.lock",
        "long-quant --long DRR7 --transcripts tx.fa -o out --supported xdg/mintx/sra/DRR7/tx.fa",
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .env("MINTX_CURL", dir.join("no-network"))
            .env("MINTX_VDB_LIBRARY", dir.join("no-vdb"))
            .env("XDG_CACHE_HOME", dir.join("xdg"))
            .args(args.split_ascii_whitespace())
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&result.stderr);
        assert!(!result.status.success(), "{args}");
        assert!(err.contains("overlaps run cache"), "{args}: {err}");
        assert!(!err.contains("MINTX_CURL"), "{args}: {err}");
        assert!(!dir.join("work").exists(), "{args}");
        assert!(!dir.join("cache").exists(), "{args}");
        assert!(!dir.join("xdg").exists(), "{args}");
        assert_eq!(fs::read(dir.join("out")).unwrap(), b"keep");
    }
}

#[cfg(unix)]
fn check_run_output_links(run: &str, args: &[&str]) {
    use std::os::unix::fs::{symlink, DirBuilderExt, PermissionsExt};

    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let protected = dir.join(run);
    fs::DirBuilder::new()
        .recursive(true)
        .mode(0o700)
        .create(protected.join("sub"))
        .unwrap();
    let archive = protected.join("ERR42.sra");
    if run == "ERR42" {
        fs::write(&archive, b"dummy archive").unwrap();
    }
    let curl = dir.join("curl");
    fs::write(&curl, "#!/bin/sh\n: > curl-called\nexit 1\n").unwrap();
    fs::set_permissions(&curl, fs::Permissions::from_mode(0o700)).unwrap();
    fs::write(dir.join("outside"), b"keep").unwrap();
    symlink(dir.join("outside"), protected.join("result")).unwrap();
    symlink(dir.join("absent"), protected.join("dangling")).unwrap();
    symlink(protected.join("sub"), dir.join("alias")).unwrap();

    for out in [
        format!("{run}/result"),
        format!("{run}/dangling"),
        "new/../alias/../result".to_owned(),
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .env("MINTX_CURL", &curl)
            .env("MINTX_VDB_LIBRARY", dir.join("no-vdb"))
            .env("XDG_CACHE_HOME", dir.join("xdg"))
            .args(["assemble", "-i", "ERR42", "-o", &out])
            .args(args)
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&result.stderr);
        assert!(!result.status.success(), "{out}");
        assert!(
            err.contains(&format!("output path {out} overlaps run cache {run}")),
            "{err}"
        );
        assert!(
            !err.contains("open SRA") && !err.contains("MINTX_VDB_LIBRARY"),
            "{err}"
        );
        assert!(!dir.join("curl-called").exists());
        assert!(!protected.join(".lock").exists());
        assert!(!dir.join("xdg").exists());
        assert!(!dir.join("new").exists());
        assert_eq!(
            fs::read_link(protected.join("result")).unwrap(),
            dir.join("outside")
        );
        assert_eq!(
            fs::read_link(protected.join("dangling")).unwrap(),
            dir.join("absent")
        );
        assert_eq!(fs::read(dir.join("outside")).unwrap(), b"keep");
        assert!(!dir.join("absent").exists());
        if run == "ERR42" {
            assert_eq!(fs::read(&archive).unwrap(), b"dummy archive");
        }
    }
}

#[cfg(unix)]
#[test]
fn cache_output_links_are_checked_before_transfer() {
    check_run_output_links("cache/ddbj/ERR42", &["--sra-cache", "cache"]);
    check_run_output_links(
        "cache/ena/ERR42",
        &["--read-source", "ena", "--sra-cache", "cache"],
    );
}

#[cfg(unix)]
#[test]
fn prefetch_output_links_are_checked_before_opening_the_archive() {
    check_run_output_links("ERR42", &[]);
}

#[cfg(unix)]
#[test]
fn directory_overlap_checks_output_links_and_their_targets() {
    use mintx_io::paths::validate_paths;
    use std::os::unix::fs::symlink;

    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let protected = dir.join("protected");
    fs::create_dir(&protected).unwrap();
    fs::write(protected.join("metadata"), b"original").unwrap();
    fs::write(dir.join("file"), b"keep").unwrap();
    symlink("../file", protected.join("result")).unwrap();
    symlink("protected/metadata", dir.join("inbound")).unwrap();
    symlink("protected/missing", dir.join("inbound-missing")).unwrap();
    symlink("file", dir.join("outside")).unwrap();
    symlink("absent", dir.join("dangling")).unwrap();
    symlink("..", protected.join("exit")).unwrap();
    for name in ["protected/result", "inbound", "inbound-missing"] {
        let path = dir.join(name);
        let output = [("output", Some(path.as_path()))];
        let err = validate_paths(&[("input", Some(&protected))], &output, None).unwrap_err();
        assert!(err.to_string().contains("overlaps input"), "{err}");
        let err = validate_paths(&[], &output, Some(("directory", &protected))).unwrap_err();
        assert!(err.to_string().contains("overlaps output"), "{err}");
    }
    for name in [
        "outside",
        "dangling",
        "protected/exit/outside",
        "protected/exit/dangling",
    ] {
        let path = dir.join(name);
        let output = [("output", Some(path.as_path()))];
        validate_paths(&[("input", Some(&protected))], &output, None).unwrap();
        validate_paths(&[], &output, Some(("directory", &protected))).unwrap();
    }
    assert_eq!(fs::read(protected.join("metadata")).unwrap(), b"original");
    assert!(!protected.join("missing").exists());
    assert_eq!(fs::read(dir.join("file")).unwrap(), b"keep");
    assert!(!dir.join("absent").exists());
}

fn seed_ena_cache(dir: &std::path::Path) -> (String, Vec<u8>) {
    let cache = dir.join("sra/ena/ERR42");
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(0o700);
    }
    builder.recursive(true).create(&cache).unwrap();
    let seq = "AGGCACGATAGTACTCCTGTAAAAGTGGGCAGATTGGCCCGATACTCCTACGGTTACAAGGCTATGAACTGCACTCAGAT";
    fs::write(dir.join("tx.fa"), format!(">tx\n{seq}\n")).unwrap();
    let mut gzip = GzEncoder::new(Vec::new(), Compression::fast());
    for i in 0..5 {
        writeln!(gzip, "@r{i}\n{seq}\n+\n{}", "I".repeat(seq.len())).unwrap();
    }
    let reads = gzip.finish().unwrap();
    fs::write(cache.join("ERR42.fastq.gz"), &reads).unwrap();
    let report = serde_json::json!([{
        "run_accession": "ERR42", "library_layout": "SINGLE",
        "fastq_ftp": "ftp.sra.ebi.ac.uk/vol1/fastq/ERR/ERR42/ERR42.fastq.gz",
        "fastq_md5": format!("{:x}", md5::compute(&reads)), "fastq_bytes": reads.len().to_string(),
    }])
    .to_string();
    fs::write(cache.join("filereport.json"), &report).unwrap();
    (report, reads)
}

#[test]
fn cached_run_report_is_protected_without_annotation() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let cache = dir.join("sra/ena/ERR42");
    let (report, reads) = seed_ena_cache(dir);
    let marker = "sra/ena/ERR42/filereport.json";
    fs::write(dir.join("old.fa"), b"previous assembly").unwrap();
    let run = |command: &str, args: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .env("MINTX_CURL", dir.join("no-network"))
            .env("MINTX_VDB_LIBRARY", dir.join("no-vdb"))
            .args([command, "-i", "ERR42"])
            .args(["--sra-cache", "sra", "--read-source", "ena"])
            .args(args)
            .output()
            .unwrap()
    };
    for (command, args) in [
        ("quant", ["--transcripts", "tx.fa", "-o", marker]),
        ("assemble", ["-o", "old.fa", "--report", marker]),
    ] {
        let result = run(command, &args);
        assert!(!result.status.success(), "{result:?}");
        assert!(
            String::from_utf8_lossy(&result.stderr).contains("overlaps run cache"),
            "{result:?}"
        );
        assert_eq!(fs::read_to_string(dir.join(marker)).unwrap(), report);
        assert_eq!(fs::read(dir.join("old.fa")).unwrap(), b"previous assembly");
        assert!(!cache.join(".lock").exists());
    }

    for out in ["sra/ena/ERR420/fit.tsv", "sra/ERR42/fit.tsv"] {
        let result = run("quant", &["--transcripts", "tx.fa", "-o", out]);
        assert!(result.status.success(), "{result:?}");
        assert!(dir.join(out).is_file());
    }
    // The accession itself can name an unrelated results directory.
    let result = run("assemble", &["-l", "40", "-o", "ERR42/assembly.fa"]);
    assert!(result.status.success(), "{result:?}");
    assert!(fs::read(dir.join("ERR42/assembly.fa"))
        .unwrap()
        .starts_with(b">"));
    let result = run("quant", &["--transcripts", "tx.fa", "-o", "ERR42/fit.tsv"]);
    assert!(result.status.success(), "{result:?}");
    assert!(fs::read_to_string(dir.join("ERR42/fit.tsv"))
        .unwrap()
        .contains("\ntx\t"));
    assert_eq!(fs::read_to_string(dir.join(marker)).unwrap(), report);
    assert_eq!(fs::read(cache.join("ERR42.fastq.gz")).unwrap(), reads);
}

#[test]
#[cfg(unix)]
fn offline_hit_keeps_an_output_parent_private_for_the_next_auto_miss() {
    use std::os::unix::fs::{symlink, PermissionsExt};

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let (report, _) = seed_ena_cache(dir);
    fs::write(dir.join("report"), &report).unwrap();
    let curl = dir.join("curl");
    fs::write(
        &curl,
        r#"#!/bin/sh
for url do :; done
echo "$url" >> requests
case "$url" in
  *library_layout*) /bin/cat report ;;
  *) exit 22 ;;
esac
"#,
    )
    .unwrap();
    fs::set_permissions(&curl, fs::Permissions::from_mode(0o700)).unwrap();
    let quant = |output: &str| {
        let result = Command::new("/bin/sh")
            .current_dir(dir)
            .env("MINTX_CURL", &curl)
            .env("MINTX_VDB_LIBRARY", dir.join("no-vdb"))
            .args([
                "-c",
                r#"umask 022 && exec "$@""#,
                "sh",
                env!("CARGO_BIN_EXE_mintx"),
            ])
            .args(["quant", "-i", "ERR42", "--transcripts", "tx.fa"])
            .args(["--sra-cache", "sra", "-o", output])
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        fs::read(dir.join(output)).unwrap()
    };
    let provider = dir.join("sra/ddbj");
    let mode = || fs::metadata(&provider).unwrap().permissions().mode() & 0o077;
    let counts = quant("outside.tsv");
    assert!(!provider.exists());
    symlink("sra", dir.join("alias")).unwrap();
    assert_eq!(quant("alias/ddbj/../shared.tsv"), counts);
    assert_eq!(mode(), 0);
    fs::remove_dir(&provider).unwrap();

    assert_eq!(quant("sra/ddbj/counts.tsv"), counts);
    assert!(!dir.join("requests").exists());
    assert!(!dir.join("sra/ddbj/ERR42").exists());
    let marker = dir.join("sra/ena/ERR42/filereport.json");
    fs::remove_file(&marker).unwrap();
    assert_eq!(quant("second.tsv"), counts);
    assert_eq!(fs::read_to_string(marker).unwrap(), report);
    assert_eq!(mode(), 0);
}

#[test]
fn offline_hit_protects_other_providers_hard_links_before_opening_any_cache() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    seed_ena_cache(dir);
    let cache = dir.join("sra/ena/ERR42");
    let unused = dir.join("sra/ddbj/ERR42");
    fs::create_dir_all(&unused).unwrap();
    let quant = |root: &str, output: &str| {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .env("MINTX_CURL", dir.join("no-network"))
            .env("MINTX_VDB_LIBRARY", dir.join("no-vdb"))
            .args(["quant", "-i", "ERR42", "--transcripts", "tx.fa"])
            .args(["--sra-cache", root, "-o", output])
            .output()
            .unwrap()
    };
    for name in [
        "fastq.verified.json",
        ".mate1.verified.json",
        ".ERR42.fastq.bz2.part.resume",
    ] {
        let entry = unused.join(name);
        let alias = dir.join("linked");
        fs::write(&entry, "keep").unwrap();
        fs::hard_link(&entry, &alias).unwrap();
        for (root, output) in [
            ("sra", "linked"),
            ("sra", "new/../linked"),
            ("work/../sra", "linked"),
        ] {
            let result = quant(root, output);
            let err = String::from_utf8_lossy(&result.stderr);
            assert!(
                !result.status.success() && err.contains("run cache"),
                "{name}: {err}"
            );
            assert!(!err.contains("MINTX_CURL") && !dir.join("new").exists());
            assert!(!cache.join(".lock").exists() && !unused.join(".lock").exists());
            assert_eq!(fs::read(&alias).unwrap(), b"keep");
            assert_eq!(fs::read(&entry).unwrap(), b"keep");
        }
        assert!(!dir.join("work").exists());
        fs::remove_file(alias).unwrap();
    }
    // Both paths may still use the same directory.
    let result = quant("work/../sra", "work/counts.tsv");
    assert!(result.status.success(), "{result:?}");
    assert!(dir.join("work/counts.tsv").is_file());
    assert!(!unused.join(".lock").exists());
}

#[test]
fn prefetch_outputs_are_checked_before_opening_the_archive() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::create_dir(dir.join("SRR42")).unwrap();
    fs::write(dir.join("SRR42/SRR42.sra"), b"unreadable archive").unwrap();
    fs::write(dir.join("SRR42/metadata"), b"original").unwrap();
    fs::write(dir.join("tx.fa"), b">tx\nACGT\n").unwrap();
    for args in [
        "assemble --long SRR42 --long-evidence",
        "assemble --long SRR42 -i ERR43 --read-source ena --report",
        "long-quant --long SRR42 --transcripts tx.fa --supported",
        "quant -i SRR42 --transcripts tx.fa --bootstraps 1 --bootstrap-out",
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .env("MINTX_CURL", dir.join("no-network"))
            .env("XDG_CACHE_HOME", dir.join("xdg"))
            .args(args.split_ascii_whitespace())
            .args(["SRR42/metadata", "-o", "result"])
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(
            String::from_utf8_lossy(&result.stderr).contains("overlaps run cache"),
            "{result:?}"
        );
        assert_eq!(fs::read(dir.join("SRR42/metadata")).unwrap(), b"original");
        assert!(!dir.join("result").exists());
        assert!(!dir.join("xdg").exists());
    }
}

#[test]
fn malformed_paired_input_preserves_outputs_and_scratch_files() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(dir.path().join("out.fa"), b"previous output").unwrap();
    fs::write(dir.path().join("left"), b"@broken/1\nACGA\n+\n!!!\n").unwrap();
    fs::write(dir.path().join("right"), b"@other/2\nACGA\n+\n!!!!\n").unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir.path())
        .args([
            "assemble",
            "-1",
            "left",
            "-2",
            "right",
            "-o",
            "out.fa",
            "--fragment-storage",
            "disk",
            "--scratch-dir",
            ".",
        ])
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr)
        .contains("unexpected EOF in FASTQ quality for broken/1"));
    assert_eq!(
        fs::read(dir.path().join("out.fa")).unwrap(),
        b"previous output"
    );
    assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 3);
}

fn simulate_nested(dir: &std::path::Path, extra: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .args(["simulate", "-o", "work/nested/sim"])
        .args(["--transcripts", "1", "--fragments", "2"])
        .args(extra)
        .output()
        .unwrap()
}

fn check_simulation_files(dir: &std::path::Path) {
    for name in ["sim.transcripts.fa", "sim_1.fq", "sim_2.fq"] {
        assert!(!fs::read(dir.join(name)).unwrap().is_empty(), "{name}");
    }
}

#[test]
fn simulation_creates_nested_parents_for_flat_outputs() {
    let dir = tempfile::tempdir().unwrap();
    let result = simulate_nested(dir.path(), &[]);
    assert!(result.status.success(), "{result:?}");
    let parent = dir.path().join("work/nested");
    check_simulation_files(&parent);
    assert_eq!(fs::read_dir(parent).unwrap().count(), 3);
}

#[test]
fn simulation_creates_nested_parents_for_generation_pointer() {
    let dir = tempfile::tempdir().unwrap();
    let result = simulate_nested(dir.path(), &["--atomic-generation"]);
    assert!(result.status.success(), "{result:?}");
    let parent = dir.path().join("work/nested");
    let generation = fs::read_to_string(parent.join("sim.current")).unwrap();
    check_simulation_files(&parent.join(generation.trim()));
    assert_eq!(fs::read_dir(parent).unwrap().count(), 2);
}

#[test]
fn simulation_preserves_a_regular_file_at_the_parent_path() {
    let dir = tempfile::tempdir().unwrap();
    fs::create_dir(dir.path().join("work")).unwrap();
    let parent = dir.path().join("work/nested");
    fs::write(&parent, b"keep me").unwrap();
    let result = simulate_nested(dir.path(), &[]);
    assert_eq!(result.status.code(), Some(1), "{result:?}");
    assert!(String::from_utf8_lossy(&result.stderr).contains("work/nested"));
    assert_eq!(fs::read(parent).unwrap(), b"keep me");
}

#[test]
fn simulation_skips_parent_creation_on_preflight_failure() {
    let dir = tempfile::tempdir().unwrap();
    fs::write(dir.path().join("bad.tsv"), b"tx\t-1\n").unwrap();
    for (option, value, error) in [
        ("--read-len", "0", "--read-len"),
        (
            "--transcript-fasta",
            "work/nested/sim.transcripts.fa",
            "aliases",
        ),
        ("--expression-tsv", "bad.tsv", "expression weight"),
    ] {
        let result = simulate_nested(dir.path(), &[option, value]);
        assert_eq!(result.status.code(), Some(1), "{result:?}");
        assert!(
            String::from_utf8_lossy(&result.stderr).contains(error),
            "{result:?}"
        );
        assert!(!dir.path().join("work").exists());
    }
}

#[test]
fn simulation_rejects_impossible_capacities_before_writing() {
    let dir = tempfile::tempdir().unwrap();
    let truth = dir.path().join("sample.transcripts.fa");
    let pointer = dir.path().join("sample.current");
    fs::write(&truth, b"previous truth").unwrap();
    fs::write(&pointer, b"previous generation").unwrap();
    let max = &usize::MAX.to_string();
    let reject = |model: &str, option: &str, extra: &[&str]| {
        let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir.path())
            .args(["simulate", "-o", "sample", "--model", model, option, max])
            .args(extra)
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert_eq!(result.status.code(), Some(1), "{option}: {stderr}");
        assert!(
            stderr.contains(option) && !stderr.contains("panicked"),
            "{stderr}"
        );
        assert_eq!(fs::read(&truth).unwrap(), b"previous truth");
        assert_eq!(fs::read(&pointer).unwrap(), b"previous generation");
        assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 2);
    };
    reject("random", "--transcripts", &[]);
    reject("random", "--len-max", &["--len-min", "0"]);
    reject("random", "--len-max", &["--len-min", max]);
    reject("random", "--read-len", &["--frag-mean", max]);
    reject("isoform", "--genes", &["--isoforms-per-gene", "2"]);
    reject("isoform", "--isoforms-per-gene", &["--genes", "1"]);
    reject("isoform", "--exons-per-gene", &[]);
    reject(
        "isoform",
        "--exon-len-max",
        &["--exon-len-min", "0", "--atomic-generation"],
    );
}

#[test]
fn simulation_ignores_unused_generation_options() {
    let run = |options: &[&str], extra: &[&str]| {
        let dir = tempfile::tempdir().unwrap();
        let fasta = format!(">tx\n{}\n", "ACGT".repeat(80));
        fs::write(dir.path().join("in.fa"), fasta).unwrap();
        let result = Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir.path())
            .args(["simulate", "-o", "sample"])
            .args(["--seed", "37", "--fragments", "2"])
            .args(options)
            .args(extra)
            .output()
            .unwrap();
        assert!(result.status.success(), "{result:?}");
        ["sample.transcripts.fa", "sample_1.fq", "sample_2.fq"]
            .map(|file| fs::read(dir.path().join(file)).unwrap())
    };
    let compare = |options: &[&str], ignored: &[&str]| {
        assert_eq!(run(options, &[]), run(options, ignored));
    };
    let max = &usize::MAX.to_string();
    let random = ["--transcripts", max, "--len-max", max];
    let isoform = ["--genes", max, "--exon-len-max", max];
    compare(&["--transcripts", "1"], &isoform);
    compare(&["--model", "isoform", "--genes", "1"], &random);
    compare(&["--transcript-fasta", "in.fa"], &random);
    compare(
        &["--transcript-fasta", "in.fa", "--model", "isoform"],
        &isoform,
    );
}

#[test]
fn failed_simulation_preserves_the_committed_generation() {
    let dir = tempfile::tempdir().unwrap();
    let run = |extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir.path())
            .args([
                "simulate",
                "-o",
                "sample",
                "--atomic-generation",
                "--transcripts",
                "1",
                "--fragments",
                "2",
            ])
            .args(extra)
            .output()
            .unwrap()
    };
    assert!(run(&[]).status.success());
    let pointer = dir.path().join("sample.current");
    let first = fs::read_to_string(&pointer).unwrap();
    let reads = dir.path().join(first.trim()).join("sample_1.fq");
    let saved = fs::read(&reads).unwrap();
    assert!(!saved.is_empty());
    assert!(!run(&["--frag-mean", "10000"]).status.success());
    assert_eq!(fs::read_to_string(&pointer).unwrap(), first);
    assert!(run(&["--seed", "17"]).status.success());
    assert_ne!(fs::read_to_string(&pointer).unwrap(), first);
    assert_eq!(fs::read(&reads).unwrap(), saved);
}

#[cfg(unix)]
#[test]
fn swissprot_mirror_on_ddbj_still_follows_https_redirects() {
    use std::os::unix::fs::PermissionsExt;

    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let mut gzip = GzEncoder::new(Vec::new(), Compression::default());
    gzip.write_all(b">test\nM\n").unwrap();
    let bytes = gzip.finish().unwrap();
    fs::write(dir.join("mirror.gz"), &bytes).unwrap();
    let curl = dir.join("curl");
    fs::write(
        &curl,
        r#"#!/bin/sh
echo "$*" > request
printf 'HTTP/1.1 302 Found\r\nLocation: https://mirror.invalid/file\r\n\r\n'
printf 'HTTP/2 200\r\n\r\n'
/bin/cat mirror.gz
"#,
    )
    .unwrap();
    fs::set_permissions(&curl, fs::Permissions::from_mode(0o700)).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .env("MINTX_CURL", curl)
        .args([
            "db",
            "ensure",
            "swissprot",
            "--db-dir",
            ".",
            "--swissprot-url",
            "https://ddbj.nig.ac.jp/mirror/proteins.fa.gz",
        ])
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    let request = fs::read_to_string(dir.join("request")).unwrap();
    assert!(request.contains("--max-redirs 5 "), "{request}");
    assert_eq!(
        fs::read(dir.join("swissprot/current/uniprot_sprot.fasta.gz")).unwrap(),
        bytes
    );
}

#[cfg(unix)]
#[test]
fn swissprot_release_label_cannot_select_the_ddbj_size_limit() {
    use std::os::unix::fs::PermissionsExt;

    let temp = tempfile::tempdir().unwrap();
    let curl = temp.path().join("curl");
    fs::write(&curl, "#!/bin/sh\necho \"$*\" > request\nexit 22\n").unwrap();
    fs::set_permissions(&curl, fs::Permissions::from_mode(0o700)).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(temp.path())
        .env("MINTX_CURL", curl)
        .args([
            "db",
            "ensure",
            "swissprot",
            "--db-dir",
            ".",
            "--swissprot-release",
            "release.fastq.bz2",
        ])
        .output()
        .unwrap();
    assert!(!out.status.success(), "{out:?}");
    let request = fs::read_to_string(temp.path().join("request")).unwrap();
    assert!(request.contains("--max-filesize 17179869184 "), "{request}");
}

#[test]
fn previously_cached_swissprot_requires_a_valid_gzip_trailer() {
    let dir = tempfile::tempdir().unwrap();
    let cache = dir.path().join("swissprot/current");
    fs::create_dir_all(&cache).unwrap();
    let path = cache.join("uniprot_sprot.fasta.gz");
    let mut gzip = GzEncoder::new(Vec::new(), Compression::default());
    gzip.write_all(b">test\nM\n").unwrap();
    let mut bytes = gzip.finish().unwrap();
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir.path())
            .args([
                "db",
                "ensure",
                "swissprot",
                "--db-dir",
                ".",
                "--no-auto-download-db",
            ])
            .output()
            .unwrap()
    };
    fs::write(&path, &bytes).unwrap();
    assert!(run().status.success());
    assert!(cache.join("gzip-verified-v1").is_file());
    bytes.pop();
    fs::write(&path, bytes).unwrap();
    assert!(!run().status.success());
}

#[test]
fn swissprot_uses_one_table_for_primary_and_candidate_transcripts() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("query.fa"), ">tx\nATGGCATAATAGGCTGCA\n").unwrap();
    fs::write(dir.join("other.fa"), ">rev\nTGCAGCCTATTATGCCAT\n").unwrap();
    fs::write(dir.join("db.fa"), ">sp|P1|TEST Protein\nMAQQAA\n").unwrap();
    let run = |id| {
        Command::new(env!("CARGO_BIN_EXE_mintx"))
            .current_dir(dir)
            .args([
                "swissprot",
                "annotate",
                "--mode",
                "sketch",
                "--query",
                "query.fa",
                "--candidate-fasta",
                "other=other.fa",
                "--swissprot-fasta",
                "db.fa",
                "--evidence-out",
                "hits.tsv",
                "--genetic-code",
                id,
                "--no-auto-download-db",
            ])
            .output()
            .unwrap()
    };
    for id in ["1", "6"] {
        let out = run(id);
        assert!(out.status.success(), "{out:?}");
        for (path, name) in [("hits.tsv", "tx"), ("other.fa.swissprot.tsv", "rev")] {
            let hits = fs::read_to_string(dir.join(path)).unwrap();
            if id == "1" {
                assert!(hits.is_empty());
            } else {
                assert!(hits.starts_with(&format!("{name}\tsp|P1|TEST\t")));
            }
        }
    }
    assert!(!run("17").status.success());
}
