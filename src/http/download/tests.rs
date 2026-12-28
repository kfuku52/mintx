use super::tests::{reads, reply, save_prefix};
use super::*;
use std::fs::OpenOptions;

fn watch<'a>(path: &Path, recheck: &'a dyn Fn() -> Result<()>) -> Result<RunGuard<'a>> {
    Ok(RunGuard {
        partial: regular_metadata(path)?,
        checkpoint: regular_metadata(&path.with_extension("part.resume"))?,
        recheck,
    })
}

#[test]
fn curl_io_failure_stops_auto_before_retry_or_switch() -> Result<()> {
    struct BrokenPipe;
    impl Read for BrokenPipe {
        fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
            Err(io::Error::from_raw_os_error(5))
        }
    }

    let dir = tempfile::tempdir()?;
    let path = dir.path().join("reads.part");
    let spec = Download {
        urls: &["source".into()],
        ..reads(6)
    };
    save_prefix(&path, &spec, b"abc", 6)?;
    let marker = path.with_extension("part.resume");
    let saved = fs::read(&marker)?;
    for before_body in [true, false] {
        let result = spec.transfer(
            &path,
            6,
            true,
            Some(watch(&path, &|| Ok(()))?),
            |_, range, _| {
                let mut pipe = crate::http::curl::HelperOutput(BrokenPipe);
                if before_body {
                    pipe.read_exact(&mut [0])?;
                }
                reply(range, pipe)
            },
            |_| panic!("retried local curl I/O failure"),
        );
        let err = result.err().context("accepted a failed helper")?;
        assert!(local_failure(&err) && !err.is::<Remote>(), "{err:#}");
        assert_eq!(fs::read(&path)?, b"abc");
        assert_eq!(fs::read(&marker)?, saved);
    }
    Ok(())
}

#[test]
fn auto_resume_stays_on_the_working_sra_mirror_across_ranges() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("reads.part");
    let size = WINDOW + 2;
    let md5 = format!("{:x}", md5::compute(vec![b'a'; size as usize]));
    let spec = Download {
        urls: &["missing".into(), "working".into()],
        md5: Some(&md5),
        ..reads(size)
    };
    save_prefix(&path, &spec, b"a", size)?;
    let mut requests = Vec::new();
    spec.transfer(
        &path,
        size,
        true,
        Some(watch(&path, &|| Ok(()))?),
        |url, range, _| {
            let r = range.context("expected a suffix")?;
            requests.push((url.to_owned(), r.start));
            if url == "missing" {
                let mut missing = reply(None, io::empty())?;
                *missing.status_mut() = 404.try_into()?;
                return Ok(missing);
            }
            reply(range, io::repeat(b'a').take(r.end - r.start + 1))
        },
        |_| panic!("delayed on a 404 or a successful range"),
    )?;
    assert_eq!(
        requests,
        [
            ("missing".into(), 1),
            ("working".into(), 1),
            ("working".into(), 1 + WINDOW / 2),
        ]
    );
    assert_eq!(digest(&path)?, md5);
    Ok(())
}

#[test]
fn rejected_ranges_allow_one_full_get_and_keep_its_checkpoint() -> Result<()> {
    for (status, edit) in [(400, false), (400, true), (501, false), (501, true)] {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.part");
        let marker = path.with_extension("part.resume");
        let spec = Download {
            urls: &["source".into()],
            ..reads(6)
        };
        save_prefix(&path, &spec, b"abc", 6)?;
        let mut calls = Vec::new();
        let result = spec.transfer(
            &path,
            6,
            true,
            Some(watch(&path, &|| Ok(()))?),
            |_, range, _| {
                calls.push(range.map(|r| r.start));
                if range.is_none() {
                    return reply(None, &b"abcd"[..]);
                }
                if edit {
                    fs::write(&path, "bad")?;
                }
                let mut denied = reply(None, &b"error"[..])?;
                *denied.status_mut() = status.try_into()?;
                Ok(denied)
            },
            |_| {},
        );
        let err = result.err().context("accepted an incomplete file")?;
        if edit {
            assert!(!err.is::<Remote>() && err.to_string().contains("partial changed"));
            assert_eq!(calls, [Some(3)]);
            assert_eq!(fs::read(&path)?, b"bad");
        } else {
            assert!(err.is::<Remote>());
            assert_eq!(calls, [Some(3), None, Some(4)]);
            assert_eq!(fs::read(&path)?, b"abcd");
            let (part, _) = Partial::open(&path, &spec, 6, None)?;
            assert_eq!(part.prefix.offset, 4);
        }
        assert!(marker.exists());
    }
    Ok(())
}

#[test]
fn edits_between_cache_preflight_and_restoration_are_fatal() -> Result<()> {
    for change_marker in [false, true] {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.part");
        let marker = path.with_extension("part.resume");
        let spec = Download {
            urls: &["source".into()],
            ..reads(10)
        };
        save_prefix(&path, &spec, b"abc", 10)?;
        let guard = watch(&path, &|| Ok(()))?;
        let changed = if change_marker { &marker } else { &path };
        OpenOptions::new()
            .append(true)
            .open(changed)?
            .write_all(b"keep")?;
        let partial = fs::read(&path)?;
        let checkpoint = fs::read(&marker)?;
        let err = Partial::open(&path, &spec, 10, Some(guard))
            .err()
            .context("accepted change since preflight")?;
        assert!(!err.is::<Remote>() && err.to_string().contains("cached file changed"));
        assert_eq!(fs::read(path)?, partial);
        assert_eq!(fs::read(marker)?, checkpoint);
    }
    Ok(())
}

#[cfg(unix)]
#[test]
fn interrupted_suffix_cannot_commit_a_checkpoint_for_a_changed_partial() -> Result<()> {
    for change in ["replace", "link", "append"] {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.part");
        let marker = path.with_extension("part.resume");
        let other = dir.path().join("other");
        let spec = Download {
            urls: &["source".into()],
            ..reads(6)
        };
        save_prefix(&path, &spec, b"abc", 6)?;
        let saved = fs::read(&marker)?;
        let result = spec.fetch_with(
            &path,
            |_, range, _| {
                assert_eq!(range.unwrap().start, 3);
                match change {
                    "replace" => {
                        fs::rename(&path, &other)?;
                        fs::write(&path, b"xxxx")?;
                    }
                    "link" => fs::hard_link(&path, &other)?,
                    _ => OpenOptions::new()
                        .append(true)
                        .open(&path)?
                        .write_all(b"x")?,
                }
                reply(range, &b"d"[..])
            },
            |_| panic!("local change must stop retries"),
        );
        assert!(!result.unwrap_err().is::<Remote>());
        assert_eq!(fs::read(&marker)?, saved, "{change}");
    }
    Ok(())
}

#[test]
fn in_place_edit_after_md5_reads_a_block_is_fatal_before_publication() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("reads.part");
    let spec = Download {
        urls: &["source".into()],
        md5: Some("e80b5017098950fc58aad83c8c14978e"),
        ..reads(6)
    };
    save_prefix(&path, &spec, b"abc", 6)?;
    let marker = path.with_extension("part.resume");
    let saved = fs::read(&marker)?;
    let hashing = std::cell::Cell::new(false);
    let recheck = || {
        // The first check of the full file precedes MD5. At the next
        // check its first byte has already contributed to the digest.
        if fs::metadata(&path)?.len() == 6 && hashing.replace(true) {
            let mut file = OpenOptions::new().write(true).open(&path)?;
            file.write_all(b"X")?;
            file.set_modified(std::time::UNIX_EPOCH)?;
        }
        Ok(())
    };
    let result = spec.transfer(
        &path,
        6,
        true,
        Some(watch(&path, &recheck)?),
        |_, range, _| reply(range, &b"def"[..]),
        |_| panic!("local change must stop retries"),
    );
    assert_eq!(fs::read(&path)?, b"Xbcdef");
    let error = result.err().context("accepted edited bytes")?;
    assert!(!error.is::<Remote>() && error.to_string().contains("cached file changed"));
    assert_eq!(fs::read(marker)?, saved);
    Ok(())
}

#[test]
fn checkpoint_recovery_never_discards_edits_while_hashing() -> Result<()> {
    for valid in [true, false] {
        for append in [true, false] {
            let dir = tempfile::tempdir()?;
            let path = dir.path().join("reads.part");
            let marker = path.with_extension("part.resume");
            let spec = Download {
                urls: &["source".into()],
                ..reads(10)
            };
            save_prefix(&path, &spec, if valid { b"abc" } else { b"bad" }, 10)?;
            fs::write(&path, b"abcTAIL")?;
            let checkpoint = fs::read(&marker)?;

            // The first lock check precedes opening the file. Inject the edit
            // at the next check, after hashing but before discarding any tail.
            let opened = std::cell::Cell::new(false);
            let recheck = || {
                if opened.replace(true) {
                    let mut file = OpenOptions::new().write(true).append(append).open(&path)?;
                    file.write_all(b"X")?;
                    file.set_modified(std::time::UNIX_EPOCH)?;
                }
                Ok(())
            };
            let err = Partial::open(&path, &spec, 10, Some(watch(&path, &recheck)?))
                .err()
                .context("restored a changing partial")?;
            assert!(!err.is::<Remote>() && err.to_string().contains("cached file changed"));
            let expected: &[u8] = if append { b"abcTAILX" } else { b"XbcTAIL" };
            assert_eq!(fs::read(&path)?, expected);
            assert_eq!(fs::read(&marker)?, checkpoint);
        }
    }
    Ok(())
}
