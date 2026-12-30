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

#[allow(dead_code)]
mod workflow_support;

mod catalog_decoder {
    use super::{fs, Command, Path};
    use crate::workflow_support::{catalog::*, *};

    fn archived() -> tempfile::TempDir {
        let t = mixed();
        let d = t.path();
        archive_pair(d);
        let mut p = data(d, "plan.json");
        p["libraries"][1] = archive(d, "pairs");
        write(d, "plan.json", p);
        t
    }

    fn workflow(d: &Path) -> Command {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_mintx"));
        cmd.current_dir(d)
            .env_remove("MINTX_VDB_LIBRARY")
            .env_remove("VDB_SCHEMA")
            .env("MINTX_CURL", d.join("no-network"))
            .env("PATH", d)
            .arg("workflow");
        cmd
    }

    fn images(d: &Path) -> [std::path::PathBuf; 2] {
        let lib = d.join("install/lib");
        fs::create_dir_all(&lib).unwrap();
        if cfg!(target_os = "macos") {
            ["libncbi-vdb.3.dylib", "libncbi-vdb.dylib"]
        } else {
            ["libncbi-vdb.so.3", "libncbi-vdb.so"]
        }
        .map(|s| lib.join(s))
    }

    const JOINT: &[&str] = &["coassemble", "--plan", "plan.json", "-t", "1", "-o", "out"];
    const EXPORT: &[&str] = &[
        "products",
        "--sample",
        "out",
        "--complete-fallback",
        "-o",
        "models",
    ];

    fn invoke(d: &Path, image: Option<&Path>, args: &[&str], ok: bool) -> String {
        let mut cmd = workflow(d);
        if let Some(path) = image {
            cmd.env("MINTX_VDB_LIBRARY", path);
        }
        let output = cmd
            .env("CONDA_PREFIX", d.join("install"))
            .args(args)
            .output()
            .unwrap();
        let err = String::from_utf8(output.stderr).unwrap();
        assert_eq!(output.status.code(), Some(if ok { 0 } else { 1 }), "{err}");
        assert!(!d.join("loaded").exists(), "{args:?} {err}");
        err
    }

    #[test]
    fn missing_dependency_cannot_trigger_native_fallback() {
        let t = archived();
        let d = t.path();
        let [first, second] = images(d);
        let dep = d.join("needed.dylib");
        // Give the dependency its final install name on Darwin.
        for (name, body, output, link) in [
            (
                "needed.c",
                "int needed(void) { return 1; }".to_owned(),
                &dep,
                false,
            ),
            (
                "main.c",
                include_str!("fixtures/vdb.c").to_owned()
                    + "\nextern int needed(void); int use_dep(void) { return needed(); }",
                &first,
                true,
            ),
        ] {
            let src = d.join(name);
            fs::write(&src, body).unwrap();
            let mut cc = Command::new("cc");
            cc.args(["-shared", "-fPIC"]).arg(src).arg("-o").arg(output);
            if link {
                cc.arg(&dep);
            }
            let result = cc.output().unwrap();
            assert!(result.status.success(), "{result:?}");
        }
        traced_decoder(d);
        fs::rename(d.join("test-vdb"), &second).unwrap();
        invoke(d, Some(&first), JOINT, true);
        // Only the original job may discover VDB automatically.
        write(
            d,
            "sample.json",
            serde_json::json!({"sample":"S", "library":"L",
            "library_type":"bulk-rna", "taxid":42, "layout":"PE",
            "runs":[{"id":"P","left":"pairs.sra"}]}),
        );
        let job = [
            "run",
            "--manifest",
            "sample.json",
            "--organism",
            "eukaryote",
            "--genetic-code",
            "1",
            "-t",
            "1",
            "-l",
            "75",
            "-o",
        ];
        invoke(d, None, &[&job[..], &["ordinary"]].concat(), true);
        let recorded = data(d, "ordinary/0001/run.json");
        let canonical = first.canonicalize().unwrap();
        assert!(recorded["vdb"]["library_override"].is_null());
        assert_eq!(
            recorded["vdb"]["library_path"],
            serde_json::json!(canonical)
        );
        assert_eq!(
            data(d, "out/run.json")["vdb"]["library_override"],
            serde_json::json!(first)
        );
        let ordinary = [
            "products",
            "--sample",
            "ordinary/0001",
            "--complete-fallback",
            "-o",
            "more",
        ];
        let snapshot = || {
            ["run.json", "summary.json", "assembly/stage.json"].map(|n| get(d, &format!("out/{n}")))
        };
        let saved = snapshot();
        let resume = [JOINT, &["--resume"]].concat();
        fs::rename(&dep, d.join("away")).unwrap();
        let control = workflow(d)
            .env("CONDA_PREFIX", d.join("install"))
            .args(job)
            .arg("control")
            .output()
            .unwrap();
        assert_eq!(control.status.code(), Some(0), "{control:?}");
        assert_eq!(get(d, "loaded"), "loaded\n");
        assert_eq!(
            data(d, "control/0001/run.json")["vdb"]["library_path"],
            serde_json::json!(second.canonicalize().unwrap())
        );
        fs::remove_file(d.join("loaded")).unwrap();
        let reject = |image: Option<&Path>, args: &[&str]| {
            let err = invoke(d, image, args, false);
            // libloading can omit the platform's dependency diagnostic.
            let reason = if let Some(path) = image {
                assert!(
                    err.contains("SRA input requires libncbi-vdb"),
                    "{args:?}: {err}"
                );
                path.to_str().unwrap()
            } else {
                "MINTX_VDB_LIBRARY"
            };
            assert!(err.contains(reason), "{args:?} {image:?}: {err}");
        };
        for image in [None, Some(first.as_path())] {
            for args in [resume.as_slice(), EXPORT] {
                reject(image, args);
                assert_eq!(snapshot(), saved);
                assert!(!d.join("models").exists());
            }
        }
        reject(None, &ordinary);
        reject(Some(&canonical), &ordinary);
        assert!(!d.join("more").exists());
        fs::rename(d.join("away"), &dep).unwrap();
        invoke(d, Some(&canonical), &ordinary, true);
        assert_eq!(data(d, "ordinary/0001/run.json"), recorded);
        invoke(d, Some(&first), &resume, true);
        invoke(d, Some(&first), EXPORT, true);
        assert_eq!(snapshot(), saved);
    }

    #[test]
    fn invalid_versioned_image_cannot_select_an_unreplayable_catalog() {
        let t = archived();
        let d = t.path();
        let [invalid, image] = images(d);
        fs::write(&invalid, "invalid").unwrap();
        build_vdb(d);
        fs::rename(d.join("test-vdb"), &image).unwrap();
        assert!(invoke(d, None, JOINT, false).contains("MINTX_VDB_LIBRARY"));
        invoke(d, Some(&invalid), JOINT, false);
        assert!(!d.join("out").exists());
        invoke(d, Some(&image), JOINT, true);
        let saved = get(d, "out/summary.json");
        invoke(d, Some(&image), &[JOINT, &["--resume"]].concat(), true);
        invoke(d, Some(&image), EXPORT, true);
        assert_eq!(get(d, "out/summary.json"), saved);
    }

    #[test]
    fn linked_decoder_is_rejected_before_any_provider_or_native_work() {
        for (explicit, root) in [
            (false, "cache"),
            (true, "cache"),
            (true, "missing/../cache"),
            (true, "via"),
        ] {
            let t = public();
            let d = t.path();
            mock(d);
            ena(d, RUN);
            std::os::unix::fs::symlink("missing/../cache", d.join("via")).unwrap();
            let [image, _] = images(d);
            traced_decoder(d);
            fs::rename(d.join("test-vdb"), &image).unwrap();
            let path = d.join(format!("cache/ena/{RUN}/{RUN}.fastq.gz"));
            let original = d.join("payload");
            fs::rename(&path, &original).unwrap();
            fs::hard_link(&image, &path).unwrap();
            let before = fs::read(&path).unwrap();
            let selected = explicit.then_some(image.as_path());
            let cache = ["--sra-cache", root];
            let err = invoke(
                d,
                selected,
                &[JOINT, &cache, &["--download"]].concat(),
                false,
            );
            let reason = if root == "via" {
                "unresolved cache link"
            } else {
                "linked cache file"
            };
            assert!(err.contains(reason), "{err}");
            for name in ["out", "requests", "transfers", "missing"] {
                assert!(!d.join(name).exists());
            }
            assert!(!path.with_file_name(".lock").exists());
            assert_eq!(fs::read(&path).unwrap(), before);
            fs::remove_file(&path).unwrap();
            fs::rename(original, &path).unwrap();
            if root == "via" {
                fs::create_dir(d.join("missing")).unwrap();
            }
            invoke(d, None, &[JOINT, &cache].concat(), true);
            invoke(d, None, &[JOINT, &cache, &["--resume"]].concat(), true);
            assert_eq!(d.join("missing").exists(), root == "via");
            assert!(!d.join("requests").exists());
        }
    }

    #[test]
    fn later_cache_partial_cannot_alias_the_decoder() {
        let t = public();
        let d = t.path();
        mock(d);
        let mut plan = data(d, "plan.json");
        let peer = "ERR123456";
        plan["libraries"][2]["runs"]
            .as_array_mut()
            .unwrap()
            .push(serde_json::json!({"id":peer, "taxid":42, "source":"accession"}));
        write(d, "plan.json", plan);
        ena(d, peer);
        traced_decoder(d);
        let img = d.join("test-vdb");
        let dir = d.join("cache/ena").join(peer);
        let part = dir.join(format!(
            ".{peer}.fastq.gz.6-e80b5017098950fc58aad83c8c14978e.part"
        ));
        fs::hard_link(&img, &part).unwrap();
        let original = fs::read(&part).unwrap();
        let err = run(d, DOWNLOAD, false);
        for item in [
            "loaded",
            "requests",
            "transfers",
            "out",
            "cache/ena/DRR016127",
        ] {
            assert!(!d.join(item).exists(), "{item}: {err}");
        }
        assert_eq!(original, fs::read(&part).unwrap());
        fs::remove_file(&part).unwrap();
        // A hard link outside the run cache (e.g. a package manager) is safe.
        fs::hard_link(&img, d.join("package")).unwrap();
        write(
            d,
            "taxon",
            serde_json::json!([{"run_accession":RUN,"tax_id":42}]),
        );
        run(d, DOWNLOAD, true);
        assert_eq!(get(d, "loaded"), "loaded\n");
        let calls = get(d, "requests");
        run(d, RESUME, true);
        assert_eq!(get(d, "loaded"), "loaded\n");
        assert_eq!(get(d, "requests"), calls);
    }

    #[cfg(target_os = "macos")]
    #[test]
    fn dyld_cannot_substitute_an_absolute_catalog_override() {
        let t = archived();
        let d = t.path();
        let other = d.join("alternate");
        fs::create_dir(&other).unwrap();
        traced_decoder(&other);
        build_vdb(d);
        let reject = |args: &[&str]| {
            let output = workflow(d)
                .env("MINTX_VDB_LIBRARY", d.join("test-vdb"))
                .env("DYLD_LIBRARY_PATH", &other)
                .args(args)
                .output()
                .unwrap();
            let err = String::from_utf8(output.stderr).unwrap();
            assert_eq!(output.status.code(), Some(1), "{err}");
            assert!(err.contains("DYLD_LIBRARY_PATH"), "{err}");
            assert!(!d.join("loaded").exists());
        };
        let mut args = vec!["coassemble", "--plan", "plan.json", "-t", "1", "-o", "out"];
        reject(&args);
        assert!(!d.join("out").exists());
        run(d, &[], true);
        let saved = get(d, "out/summary.json");
        args.push("--resume");
        reject(&args);
        reject(&["products", "--sample", "out", "-o", "models"]);
        assert!(!d.join("models").exists());
        run(d, &["--resume"], true);
        products(d, "models", true);
        assert_eq!(get(d, "out/summary.json"), saved);
    }

    #[test]
    fn archive_resume_rejects_replacement_before_native_initialization() {
        let t = archived();
        let d = t.path();
        let dir = d.join("install");
        let image = dir.join("test-vdb");
        fs::create_dir(&dir).unwrap();
        build_vdb(&dir);
        let resume = [JOINT, &["--resume"]].concat();
        invoke(d, Some(&image), JOINT, true);
        let saved = get(d, "out/summary.json");
        let original = d.join("original");
        // Keep the original inode for the retry.
        fs::rename(&dir, &original).unwrap();
        fs::create_dir(&dir).unwrap();
        traced_decoder(&dir);
        invoke(d, Some(&image), &resume, false);
        assert_eq!(get(d, "out/summary.json"), saved);
        fs::rename(&dir, d.join("replacement")).unwrap();
        fs::rename(&original, &dir).unwrap();
        invoke(d, Some(&image), &resume, true);
        assert_eq!(get(d, "out/summary.json"), saved);
    }

    #[test]
    fn retained_archives_reject_new_discovery_root_before_loading() {
        let t = archived();
        let d = t.path();
        let [other, _] = images(d);
        traced_decoder(d);
        fs::rename(d.join("test-vdb"), &other).unwrap();
        let first = d.join("first");
        fs::create_dir(&first).unwrap();
        build_vdb(&first);
        let first = first.join("test-vdb");
        let result = workflow(d)
            .env("MINTX_VDB_LIBRARY", &first)
            .env("CONDA_PREFIX", d.join("first"))
            .args(JOINT)
            .output()
            .unwrap();
        assert!(result.status.success(), "{result:?}");
        assert!(!d.join("loaded").exists());
        let saved = get(d, "out/summary.json");
        let resume = [JOINT, &["--resume"]].concat();
        for path in [None, Some(other.as_path())] {
            invoke(d, path, EXPORT, false);
            assert!(!d.join("models").exists());
            invoke(d, path, &resume, false);
        }
        invoke(d, Some(&first), &resume, true);
        invoke(d, Some(&first), EXPORT, true);
        assert_eq!(get(d, "out/summary.json"), saved);
    }

    #[test]
    fn saved_digest_and_schema_are_checked_before_loading() {
        let t = archived();
        let d = t.path();
        traced_decoder(d);
        let image = d.join("test-vdb");
        let mut cmd = workflow(d);
        cmd.env("MINTX_VDB_LIBRARY", &image).args(JOINT);
        let loaded = d.join("loaded");
        assert!(cmd.output().unwrap().status.success());
        assert_eq!(get(d, "loaded"), "loaded\n");
        fs::remove_file(&loaded).unwrap();
        let path = "out/run.json";
        let saved = get(d, path);
        let summary = get(d, "out/summary.json");
        let reject = |cmd: &mut Command| {
            let result = cmd.output().unwrap();
            let err = String::from_utf8(result.stderr).unwrap();
            assert_eq!(result.status.code(), Some(1), "{err}");
            assert!(err.contains("VDB"), "{err}");
            assert!(!loaded.exists(), "{err}");
            assert_eq!(get(d, "out/summary.json"), summary);
        };
        let mut changed = data(d, path);
        changed["input_sha256"][image.to_str().unwrap()] = "0".repeat(64).into();
        write(d, path, changed.clone());
        reject(cmd.arg("--resume"));
        assert_eq!(data(d, path), changed);
        fs::write(d.join(path), &saved).unwrap();
        reject(cmd.env("VDB_SCHEMA", "2"));
        reject(
            workflow(d)
                .env("VDB_SCHEMA", "2")
                .env("MINTX_VDB_LIBRARY", &image)
                .args(EXPORT),
        );
        assert!(!d.join("models").exists());
        assert!(cmd
            .env_remove("VDB_SCHEMA")
            .output()
            .unwrap()
            .status
            .success());
        assert_eq!(get(d, "loaded"), "loaded\n");
        assert_eq!(get(d, path), saved);
        assert_eq!(get(d, "out/summary.json"), summary);
    }

    #[test]
    fn invalid_native_image_in_protected_locations_never_runs_its_constructor() {
        use std::os::unix::fs::symlink;
        let t = public();
        let d = t.path();
        mock(d);
        lineage(d);
        // Even an unusable library runs its constructor before symbol lookup.
        let source = d.join("incomplete.c");
        fs::write(
            &source,
            r#"#include <stdio.h>
__attribute__((constructor)) static void init(void) {
    FILE *f = fopen("loaded", "a");
    if (f) fclose(f);
}
"#,
        )
        .unwrap();
        compile_vdb(d, &source);
        let image = d.join("test-vdb");
        let bytes = fs::read(&image).unwrap();
        let mut cmd = workflow(d);
        cmd.args(["coassemble", "--plan", "plan.json", "-o", "out"])
            .args(DOWNLOAD);
        let reject = |cmd: &mut Command| {
            let result = cmd.output().unwrap();
            let err = String::from_utf8(result.stderr).unwrap();
            assert_eq!(result.status.code(), Some(1), "{err}");
            assert!(err.contains("VDB library"), "{err}");
            for item in ["loaded", "requests", "transfers", "out"] {
                assert!(!d.join(item).exists(), "{item}: {err}");
            }
        };
        let name = if cfg!(target_os = "macos") {
            "libncbi-vdb.dylib"
        } else {
            "libncbi-vdb.so"
        };
        let cache = d.join("cache/lib");
        fs::create_dir_all(&cache).unwrap();
        // An intermediate link can route a lookup through the cache.
        let install = d.join("install");
        fs::rename(&cache, &install).unwrap();
        fs::rename(&image, install.join(name)).unwrap();
        symlink(&install, &cache).unwrap();
        reject(
            cmd.env("CONDA_PREFIX", d.join("cache"))
                .env("MINTX_VDB_LIBRARY", cache.join(name)),
        );
        fs::remove_file(&cache).unwrap();
        fs::rename(install.join(name), &image).unwrap();
        fs::rename(&install, &cache).unwrap();
        symlink(&image, cache.join(name)).unwrap();
        reject(cmd.env("MINTX_VDB_LIBRARY", cache.join(name)));
        let alias = d.join("alias");
        symlink(cache.join(name), &alias).unwrap();
        reject(cmd.env("MINTX_VDB_LIBRARY", &alias));
        fs::remove_file(&alias).unwrap();
        fs::rename(&image, cache.join("real")).unwrap();
        symlink(cache.join("real"), &alias).unwrap();
        reject(cmd.env("MINTX_VDB_LIBRARY", &alias));
        fs::remove_file(&alias).unwrap();
        fs::rename(cache.join("real"), &image).unwrap();
        let spill = d.join("spill");
        fs::create_dir(&spill).unwrap();
        symlink(&spill, &alias).unwrap();
        let db = d.join("db/toy_odb12/decoder");
        fs::hard_link(&image, &db).unwrap();
        cmd.args([
            "--scratch-dir",
            "alias",
            "--db-dir",
            "db",
            "--lineage",
            "toy_odb12",
        ]);
        reject(cmd.env("MINTX_VDB_LIBRARY", &db));
        fs::rename(&db, spill.join("decoder")).unwrap();
        reject(cmd.env("MINTX_VDB_LIBRARY", spill.join("decoder")));
        fs::remove_file(spill.join("decoder")).unwrap();
        let hmm = d.join("db/toy_odb12/hmms/0at99.hmm");
        let saved = fs::read(&hmm).unwrap();
        fs::remove_file(&hmm).unwrap();
        fs::hard_link(&image, &hmm).unwrap();
        reject(cmd.env("MINTX_VDB_LIBRARY", &image));
        fs::remove_file(&hmm).unwrap();
        fs::write(hmm, saved).unwrap();
        assert_eq!(fs::read(&image).unwrap(), bytes);
        assert_eq!(fs::read_dir(&cache).unwrap().count(), 1);
        // A failed probe still permits FASTQ acquisition and replay.
        write(
            d,
            "taxon",
            serde_json::json!([{"run_accession":RUN,"tax_id":42}]),
        );
        let result = cmd.env("MINTX_VDB_LIBRARY", &image).output().unwrap();
        assert!(result.status.success(), "{result:?}");
        fs::remove_file(d.join("loaded")).unwrap();
        let calls = get(d, "requests");
        let result = cmd.arg("--resume").output().unwrap();
        assert!(result.status.success(), "{result:?}");
        assert!(!d.join("loaded").exists());
        assert_eq!(get(d, "requests"), calls);
        assert_eq!(get(d, "transfers"), "full\n");
    }
}
