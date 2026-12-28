//! A local curl wrapper can print a diagnostic before failing to execute curl.
#![cfg(unix)]

use std::{fs, os::unix::fs::PermissionsExt, path::Path, process::Command};

const CURL: &str = r#"#!/bin/sh
set -eu
for url do :; done
fail() {
    printf '%b' "$1"
    exit 127
}
case "$url" in
  *library_layout*)
    echo '[{"run_accession":"DRR016127","library_layout":"SINGLE","fastq_bytes":"10","fastq_md5":"781e5e245d69b566979b86e28d23f2c7","fastq_ftp":"ftp.sra.ebi.ac.uk/vol1/fastq/DRR016/DRR016127/DRR016127.fastq.gz"}]' ;;
  */search/api/entries/sra-run/DRR016127)
    echo '{"identifier":"DRR016127","type":"sra-run","status":"public","accessibility":"public-access","distribution":[{"type":"DataDownload","encodingFormat":"FASTQ","contentUrl":"https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA001/DRA001688/DRX014496/"}]}' ;;
  */DRX014496/) echo '<a href="DRR016127.fastq.bz2">reads</a>' ;;
  *.fastq.gz)
    case "$*" in *--continue-at*) echo fallback >> transfers ;; esac
    exit 22 ;;
  *.fastq.bz2)
    case "$*" in
      *"--continue-at 0 "*)
        echo full >> transfers
        printf 'HTTP/1.1 200 OK\r\nContent-Length: 10\r\nETag: "v1"\r\n\r\nBZh91'
        exit 18 ;;
      *"--continue-at 5 "*"If-Range: "*"v1"*)
        echo resume >> transfers
        test -f resume || exit 22
        fail "$(/bin/cat resume)" ;;
      *"Range: bytes=0-"*)
        if test -f inherited; then
          /bin/sleep 5 2>/dev/null &
          exit 127
        fi
        if test -f probe; then fail "$(/bin/cat probe)"; fi
        printf 'HTTP/1.1 206 Partial\r\nContent-Range: bytes 0-9/10\r\nETag: "v1"\r\n\r\nBZh91abcde' ;;
      *) exit 22 ;;
    esac ;;
  *) exit 22 ;;
esac
"#;

fn setup() -> tempfile::TempDir {
    let tmp = tempfile::tempdir().unwrap();
    let curl = tmp.path().join("curl");
    fs::write(&curl, CURL).unwrap();
    fs::set_permissions(curl, fs::Permissions::from_mode(0o700)).unwrap();
    tmp
}

fn failure(dir: &Path, source: &str) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_mintx"))
        .current_dir(dir)
        .env("MINTX_CURL", dir.join("curl"))
        .env("MINTX_VDB_LIBRARY", dir.join("no-vdb"))
        .env("PATH", dir)
        .args(["assemble", "-i", "DRR016127", "-o", "out"])
        .args(["--read-source", source, "--sra-cache", "cache"])
        .output()
        .unwrap();
    assert!(!out.status.success() && !dir.join("out").exists());
    String::from_utf8(out.stderr).unwrap()
}

fn assert_local(err: &str) {
    assert!(
        err.contains("MINTX_CURL") && err.contains("exit status: 127"),
        "{err}"
    );
    assert!(
        !err.contains("switching") && !err.contains("restarting"),
        "{err}"
    );
}

#[test]
fn probe_timeout_checks_wrapper_exit_when_another_process_keeps_stdout_open() {
    let tmp = setup();
    let dir = tmp.path();
    fs::write(dir.join("inherited"), "").unwrap();
    let err = failure(dir, "auto");
    assert_local(&err);
    assert!(!err.contains("choosing") && !dir.join("transfers").exists());
}

#[test]
fn diagnostic_stdout_on_probe_stops_before_transfers() {
    let tmp = setup();
    let dir = tmp.path();
    for message in [
        "missing curl",
        r"HTTP/1.1 200 OK\r\n\r\nmissing curl",
        r"HTTP/error\n",
        // The sample reaches the excess-byte guard before EOF.
        r"HTTP/1.1 206 Partial\r\nContent-Range: bytes 0-9/10\r\n\r\nmissing curl",
    ] {
        fs::write(dir.join("probe"), message).unwrap();
        let err = failure(dir, "auto");
        assert_local(&err);
        assert!(!err.contains("choosing") && !dir.join("transfers").exists());
    }
}

#[test]
fn diagnostic_stdout_on_resume_preserves_the_committed_prefix() {
    let tmp = setup();
    let dir = tmp.path();
    let cache = dir.join("cache/ddbj/DRR016127");
    let part = cache.join(".DRR016127.fastq.bz2.part");
    let checkpoint = part.with_extension("part.resume");
    let seed = failure(dir, "ddbj");
    assert!(seed.contains("exit status: 22"), "{seed}");
    let saved = fs::read(&checkpoint).unwrap();
    for source in ["auto", "ddbj"] {
        for message in [
            "missing curl",
            r"HTTP/1.1 400 Bad Request\r\n\r\n",
            r"HTTP/1.1 416 Range error\r\n\r\n",
            r"HTTP/1.1 501 Not Implemented\r\n\r\n",
            r#"HTTP/1.1 206 Partial\r\nContent-Range: bytes 5-9/10\r\nETag: "v1"\r\n\r\nmissing curl"#,
        ] {
            fs::write(dir.join("resume"), message).unwrap();
            fs::write(dir.join("transfers"), "").unwrap();
            let err = failure(dir, source);
            assert_local(&err);
            assert_eq!(
                fs::read_to_string(dir.join("transfers")).unwrap(),
                "resume\n"
            );
            assert_eq!(fs::read(&part).unwrap(), b"BZh91");
            assert_eq!(fs::read(&checkpoint).unwrap(), saved);
            assert!(!cache.join("fastq.verified.json").exists());
        }
    }
}
