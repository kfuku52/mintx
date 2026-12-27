//! The caller holds the run or database lock. Commit a checksum of the
//! contiguous prefix and its identity together, after flushing the bytes.
//! Rehash once on reopen, never once per request.
use super::{
    agent, checked, remaining, request, strong, transient, transport_failure, Checked, Range,
    Reply, FILE_TIMEOUT, MAX_DATABASE_BYTES,
};
use anyhow::{bail, ensure, Context, Result};
use sha2::{Digest, Sha256};
use std::{
    fs::{self, File, OpenOptions},
    io::{self, Read, Seek, Write},
    path::{Path, PathBuf},
    thread,
    time::{Duration, Instant},
};
use tempfile::NamedTempFile;

const MIB: u64 = 1 << 20;
const WINDOW: u64 = 16 * MIB;
const BUFFER: usize = 256 << 10;
const MAX_FAILURES: usize = 32;
const MAX_STALLS: usize = 4;
// Index zero is a failed request that retained at least 1 MiB of new data.
const BACKOFF: [u64; 8] = [1, 1, 2, 4, 8, 16, 30, 30];

fn source_key(url: &str) -> String {
    format!("{:x}", Sha256::digest(url))
}

pub fn digest(path: &Path) -> Result<String> {
    md5_digest(&mut File::open(path)?)
}

fn md5_digest(file: &mut File) -> Result<String> {
    let mut md5 = md5::Context::new();
    io::copy(file, &mut md5)?;
    Ok(format!("{:x}", md5.finalize()))
}

pub struct Download<'a> {
    pub name: &'a str,
    pub urls: &'a [String],
    pub size: Option<u64>,
    pub md5: Option<&'a str>,
}

pub fn regular_size(path: &Path) -> Result<Option<u64>> {
    Ok(regular_metadata(path)?.map(|meta| meta.len()))
}

pub(crate) fn regular_metadata(path: &Path) -> Result<Option<fs::Metadata>> {
    let meta = match path.symlink_metadata() {
        Ok(m) => m,
        Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(e.into()),
    };
    ensure!(
        meta.is_file(),
        "not a regular cache file: {}",
        path.display()
    );
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        ensure!(meta.nlink() == 1, "linked cache file: {}", path.display());
    }
    Ok(Some(meta))
}

#[derive(Clone, Default)]
struct Prefix {
    offset: u64,
    total: Option<u64>,
    source: String,
    tag: Option<String>,
    hash: Sha256,
}

struct Partial {
    prefix: Prefix,
    file: File,
    marker: PathBuf,
    identity: String,
    digest_known: bool,
}

impl Partial {
    // The flag is set only when the entire file matched the current MD5.
    fn open(path: &Path, spec: &Download) -> Result<(Self, bool)> {
        let marker = path.with_extension("part.resume");
        let saved = regular_size(&marker)?;
        let length = regular_size(path)?;
        let mut options = OpenOptions::new();
        options.read(true).append(true).create_new(length.is_none());
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.mode(0o600);
        }
        let file = options.open(path)?;
        // Do not put signed mirror URLs in the checkpoint. Reads are already
        // keyed by size + MD5 and can continue on another approved mirror.
        let url = spec.size.is_none().then(|| &spec.urls[0]);
        let key = serde_json::to_vec(&(spec.name, spec.size, spec.md5, url))?;
        let mut partial = Self {
            file,
            marker,
            identity: format!("{:x}", Sha256::digest(key)),
            digest_known: spec.md5.is_some(),
            prefix: Prefix::default(),
        };
        let len = length.unwrap_or(0);
        if spec.size == Some(len) || (saved.is_none() && spec.size.is_some_and(|size| len < size)) {
            // Legacy reads have no checkpoint. A complete read may also have
            // reached disk just before a crash. Always verify its MD5 below.
            partial.hash_prefix(len, None)?;
            partial.prefix.total = spec.size;
            return Ok((partial, false));
        }
        let restored = match (spec.size, spec.md5, len) {
            (None, Some(expected), 1..=MAX_DATABASE_BYTES) => {
                let mut md5 = md5::Context::new();
                let restored = partial.restore(saved, len, spec, Some(&mut md5))?;
                // The last write can reach disk before the checkpoint. Continue
                // both hashes from its offset, retaining the prefix for a miss.
                let resume = partial.prefix.clone();
                partial.hash_prefix(len, Some(&mut md5))?;
                partial.check_complete(path, None)?;
                if format!("{:x}", md5.finalize()).eq_ignore_ascii_case(expected) {
                    return Ok((partial, true));
                }
                partial.prefix = resume;
                restored
            }
            _ => partial.restore(saved, len, spec, None)?,
        };
        if !restored {
            partial.reset()?;
        } else if len != partial.prefix.offset {
            partial.file.set_len(partial.prefix.offset)?;
        }
        Ok((partial, false))
    }

    fn hash_prefix(&mut self, len: u64, md5: Option<&mut md5::Context>) -> Result<()> {
        let mut bytes = (&self.file).take(len - self.prefix.offset);
        if let Some(md5) = md5 {
            let mut buffer = [0; 32 << 10];
            loop {
                let n = match bytes.read(&mut buffer) {
                    Ok(0) => break,
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                    result => result?,
                };
                self.prefix.hash.update(&buffer[..n]);
                md5.consume(&buffer[..n]);
            }
        } else {
            io::copy(&mut bytes, &mut self.prefix.hash)?;
        }
        ensure!(
            bytes.limit() == 0,
            "partial shortened while checking prefix"
        );
        self.prefix.offset = len;
        Ok(())
    }

    fn restore(
        &mut self,
        saved: Option<u64>,
        len: u64,
        spec: &Download,
        md5: Option<&mut md5::Context>,
    ) -> Result<bool> {
        if !matches!(saved, Some(33..=8192)) || len == 0 {
            return Ok(false);
        }
        let data = fs::read(&self.marker)?;
        let Some((checksum, fields)) = data.split_at_checked(32) else {
            return Ok(false);
        };
        type Record = (String, String, Option<String>, u64, u64);
        let Ok((id, source, tag, total, offset)) = serde_json::from_slice::<Record>(fields) else {
            return Ok(false);
        };
        if id != self.identity
            || total > spec.limit()
            || spec.size.is_some_and(|size| total != size)
            || (!self.digest_known && source != source_key(&spec.urls[0]))
            || offset == 0
            || offset >= total
            || offset > len
            || tag.as_deref().is_some_and(|s| !strong(s))
            || (!self.digest_known && tag.is_none())
        {
            return Ok(false);
        }
        self.hash_prefix(offset, md5)?;
        if self.prefix.hash.clone().chain_update(fields).finalize()[..] != *checksum {
            return Ok(false);
        }
        self.prefix.source = source;
        self.prefix.tag = tag;
        self.prefix.total = Some(total);
        Ok(true)
    }

    fn range(&self, source: &str, window: u64) -> Option<Range<'_>> {
        let start = self.prefix.offset;
        if start == 0 {
            return None;
        }
        let total = self.prefix.total?;
        Some(Range {
            start,
            end: start.saturating_add(window).min(total) - 1,
            total,
            tag: self
                .prefix
                .tag
                .as_deref()
                .filter(|_| self.prefix.source == source),
        })
    }

    fn resumable(&self) -> bool {
        self.prefix.total.is_some() && (self.digest_known || self.prefix.tag.is_some())
    }

    fn check_complete(&self, path: &Path, expected: Option<u64>) -> Result<()> {
        let len = self.prefix.offset;
        let written = self.file.metadata()?;
        let current = regular_metadata(path)?.context("partial size changed during download")?;
        ensure!(
            expected.is_none_or(|size| size == len) && written.len() == len && current.len() == len,
            "partial size changed during download"
        );
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            ensure!(
                written.dev() == current.dev() && written.ino() == current.ino(),
                "partial file replaced during download: {}",
                path.display()
            );
        }
        Ok(())
    }

    fn finish(self, path: &Path, expected: Option<u64>) -> Result<String> {
        self.file.sync_all()?;
        // The directory entry can change while hashing or syncing the open file.
        self.check_complete(path, expected)?;
        self.forget()?;
        Ok(format!("{:x}", self.prefix.hash.finalize()))
    }

    fn forget(&self) -> Result<()> {
        if regular_size(&self.marker)?.is_some() {
            fs::remove_file(&self.marker)?;
        }
        Ok(())
    }

    fn reset(&mut self) -> Result<()> {
        self.file.set_len(0)?;
        self.prefix = Prefix::default();
        self.forget()
    }

    fn save(&self) -> Result<()> {
        let p = &self.prefix;
        if p.offset == 0 || !self.resumable() {
            return self.forget();
        }
        let fields = serde_json::to_vec(&(&self.identity, &p.source, &p.tag, p.total, p.offset))?;
        let checksum = p.hash.clone().chain_update(&fields).finalize();
        self.file.sync_data()?;
        let mut tmp =
            NamedTempFile::new_in(self.marker.parent().context("missing cache directory")?)?;
        tmp.write_all(&checksum)?;
        tmp.write_all(&fields)?;
        tmp.as_file().sync_all()?;
        if regular_size(&self.marker)?.is_some() {
            tmp.persist(&self.marker)?;
        } else {
            tmp.persist_noclobber(&self.marker)?;
        }
        Ok(())
    }
}
enum Outcome {
    Complete,
    More,
    Interrupted(anyhow::Error),
    Transport(anyhow::Error),
    Restart,
}

impl Outcome {
    fn interrupted(error: anyhow::Error, before_body: bool) -> Self {
        if transport_failure(&error, before_body) {
            Self::Transport(error)
        } else {
            Self::Interrupted(error)
        }
    }
}

impl Partial {
    // A header failure never reaches this point. A short read can contribute
    // bytes, but an overrun invalidates the whole response. Disk errors are
    // fatal and never treated as a disconnected server.
    fn receive(
        &mut self,
        response: Checked,
        source: String,
        end: u64,
        deadline: Instant,
        buffer: &mut Vec<u8>,
    ) -> Result<Outcome> {
        let before = self.prefix.clone();
        let total = response.total;
        let mut body = response.body;
        self.prefix.total = total;
        self.prefix.tag = response.tag;
        self.prefix.source = source;
        let mut checkpoint = before.offset;
        loop {
            remaining(deadline)?;
            // Coalesce small TLS reads and probe for one byte beyond the
            // promised range. read_to_end leaves a short prefix on error.
            let left = end - self.prefix.offset;
            let limit = (left + 1).min(BUFFER as u64);
            buffer.clear();
            let read = body.by_ref().take(limit).read_to_end(buffer);
            let n = buffer.len() as u64;
            if n > left
                || (read.is_err() && n == left)
                || read.as_ref().is_err_and(|e| {
                    matches!(
                        e.kind(),
                        io::ErrorKind::InvalidData | io::ErrorKind::Unsupported
                    )
                })
            {
                self.file.set_len(before.offset)?;
                self.prefix = before;
                self.save()?;
                // A body-only helper may have ignored --continue-at.
                if response.body_only && self.prefix.offset > 0 && n > left {
                    return Ok(Outcome::Restart);
                }
                return Ok(Outcome::interrupted(
                    read.err()
                        .map(Into::into)
                        .unwrap_or_else(|| anyhow::anyhow!("excessive response body")),
                    false,
                ));
            }
            self.file.write_all(buffer)?;
            self.prefix.hash.update(&*buffer);
            self.prefix.offset += n;
            if read.is_ok() && n == limit {
                if self.resumable()
                    && self.prefix.offset < end
                    && (checkpoint == 0 || self.prefix.offset - checkpoint >= WINDOW)
                {
                    self.save()?;
                    checkpoint = self.prefix.offset;
                }
                continue;
            }
            if read.is_err() || (total.is_some() && self.prefix.offset != end) {
                let empty = self.prefix.offset == before.offset;
                if empty {
                    self.prefix = before;
                } else if self.resumable() {
                    self.save()?;
                } else {
                    self.reset()?;
                }
                return Ok(match read {
                    Err(e) => Outcome::interrupted(e.into(), empty),
                    Ok(_) => Outcome::Interrupted(anyhow::anyhow!("short HTTPS body")),
                });
            }
            if total.is_some_and(|t| end < t) {
                self.save()?;
                return Ok(Outcome::More);
            }
            return Ok(Outcome::Complete);
        }
    }
}

impl Download<'_> {
    fn limit(&self) -> u64 {
        self.size.unwrap_or(MAX_DATABASE_BYTES)
    }

    // The caller owns the cache lock and validates the file format before
    // publication. Return the SHA-256 of the compressed bytes for indexing.
    pub fn fetch(&self, path: &Path) -> Result<String> {
        ensure!(
            self.urls.iter().all(|url| url.starts_with("https://")),
            "expected an HTTPS URL"
        );
        let client = agent(FILE_TIMEOUT);
        self.fetch_with(
            path,
            |url, range, timeout| request(&client, url, range, self.limit(), timeout, true),
            thread::sleep,
        )
    }

    fn fetch_with(
        &self,
        path: &Path,
        mut send: impl FnMut(&str, Option<Range>, Duration) -> Result<Reply>,
        mut sleep: impl FnMut(Duration),
    ) -> Result<String> {
        let deadline = Instant::now() + FILE_TIMEOUT;
        ensure!(!self.urls.is_empty(), "no HTTPS download location");
        let (mut part, verified) = Partial::open(path, self)?;
        if verified {
            return part.finish(path, self.size);
        }
        let mut buffer = Vec::with_capacity(BUFFER);
        let mut high_water = part.prefix.offset;
        let mut window = WINDOW;
        let mut stalled = 0;
        let mut stall_limit = BACKOFF.len();
        let mut failures = 0;
        let mut mirrors = self.urls.iter().cycle().enumerate();
        let mut restarted = false;
        let name = self.name;

        loop {
            let start = part.prefix.offset;
            let (attempt, url) = mirrors.next().context("missing download location")?;
            let source = source_key(url);
            let mut permanent = false;
            let outcome = if Some(start) == self.size {
                // Legacy read partial completed before the previous process exited.
                Outcome::Complete
            } else {
                let range = part.range(&source, window);
                if attempt == 0 || start == 0 || stalled > 0 {
                    eprintln!("mintx: fetching {name} from byte {start}");
                }
                let response = send(url, range, remaining(deadline)?);
                let received = response.is_ok();
                match response.and_then(|reply| checked(reply, range, self.size, self.limit())) {
                    Ok(None) => Outcome::Restart,
                    Ok(Some(response)) => {
                        let end =
                            range.map_or(response.total.unwrap_or(self.limit()), |r| r.end + 1);
                        part.receive(response, source, end, deadline, &mut buffer)?
                    }
                    Err(e) => {
                        // Malformed headers still count against the normal stall limit.
                        permanent = (!received || e.is::<ureq::Error>()) && !transient(&e);
                        if permanent && self.urls.len() == 1 {
                            return Err(e);
                        }
                        Outcome::interrupted(e, !received)
                    }
                }
            };
            // Only a run of transport failures gets extra attempts.
            if stalled == 0 {
                stall_limit = BACKOFF.len();
            }
            if !matches!(outcome, Outcome::Transport(_)) {
                stall_limit = MAX_STALLS;
            }
            match outcome {
                Outcome::Complete => {
                    let valid = match self.md5 {
                        Some(expected) => {
                            part.check_complete(path, self.size)?;
                            part.file.rewind()?;
                            md5_digest(&mut part.file)?.eq_ignore_ascii_case(expected)
                        }
                        None => true,
                    };
                    if valid {
                        return part.finish(path, self.size);
                    }
                    part.reset()?;
                    ensure!(
                        !restarted && (start != 0 || self.size.is_some()),
                        "MD5 mismatch for {name}"
                    );
                    restarted = true;
                    eprintln!("mintx: MD5 mismatch for {name}, restarting");
                }
                Outcome::More => {
                    // Successful ranges consume neither the failure budget nor a delay.
                    window = (window * 2).min(WINDOW);
                    high_water = high_water.max(part.prefix.offset);
                    stalled = 0;
                    continue;
                }
                Outcome::Restart => {
                    part.reset()?;
                    ensure!(!restarted, "server repeatedly refused resume for {name}");
                    restarted = true;
                    eprintln!("mintx: server refused resume for {name}, restarting");
                }
                Outcome::Interrupted(e) | Outcome::Transport(e) => {
                    if start != 0 {
                        window = (window / 2).max(MIB);
                    }
                    eprintln!("mintx: interrupted download of {name}: {e:#}");
                }
            }
            failures += 1;
            stalled = if part.prefix.offset.saturating_sub(high_water) >= MIB {
                0
            } else {
                stalled + 1
            };
            high_water = high_water.max(part.prefix.offset);
            if stalled >= stall_limit {
                bail!("could not verify {name} after {stalled} consecutive attempts without retaining 1 MiB of new data. Rerun to resume");
            }
            if failures == MAX_FAILURES {
                bail!("could not verify {name} after {failures} failed requests. Rerun to resume");
            }
            if !permanent {
                sleep(Duration::from_secs(BACKOFF[stalled]).min(remaining(deadline)?));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ureq::http::Response;

    fn reply(range: Option<Range>, body: impl Read + 'static) -> Result<Reply> {
        let mut builder = Response::builder();
        if let Some(r) = range {
            builder = builder.status(206).header(
                "Content-Range",
                format!("bytes {}-{}/{}", r.start, r.end, r.total),
            );
        }
        Ok(builder.body(Box::new(body) as Box<dyn Read>)?)
    }

    fn reads(size: u64) -> Download<'static> {
        Download {
            name: "reads",
            urls: &[],
            size: Some(size),
            md5: Some("unused"),
        }
    }

    struct UnexpectedEof;

    impl Read for UnexpectedEof {
        fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
            Err(io::ErrorKind::UnexpectedEof.into())
        }
    }

    #[test]
    fn disconnect_then_resets_and_refusals_retry_the_exact_suffix() -> Result<()> {
        use io::ErrorKind::{ConnectionRefused, ConnectionReset};

        const SUFFIX: u64 = 512 << 10;
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.part");
        let mut data = b"abc".to_vec();
        data.resize(3 + SUFFIX as usize, b'd');
        let size = data.len() as u64;
        let spec = Download {
            urls: &["mirror".into()],
            md5: Some(&format!("{:x}", md5::compute(&data))),
            ..reads(size)
        };
        let disconnect = |kind: io::ErrorKind| Err(ureq::Error::Io(kind.into()).into());
        for before_headers in [true, false] {
            fs::write(&path, b"abc")?;
            Partial::open(&path, &spec)?.0.save()?;
            let mut calls = 0;
            let mut delays = Vec::new();
            spec.fetch_with(
                &path,
                |_, range, _| {
                    let r = range.unwrap();
                    assert_eq!((r.start, r.end, r.total), (3, size - 1, size));
                    assert_eq!(fs::read(&path)?, b"abc");
                    calls += 1;
                    match calls {
                        1 if before_headers => disconnect(io::ErrorKind::UnexpectedEof),
                        1 => reply(range, UnexpectedEof),
                        2 | 4 => disconnect(ConnectionReset),
                        3 | 5 => disconnect(ConnectionRefused),
                        6 => reply(range, io::repeat(b'd').take(SUFFIX)),
                        _ => panic!("unexpected retry"),
                    }
                },
                |delay| delays.push(delay.as_secs()),
            )?;
            assert_eq!(delays, [1, 2, 4, 8, 16]);
            assert_eq!(fs::read(&path)?, data);
            assert!(!path.with_extension("part.resume").exists());
        }
        Ok(())
    }

    #[test]
    fn clean_empty_body_and_eof_after_a_full_buffer_keep_the_four_stall_limit() -> Result<()> {
        let spec = Download {
            urls: &["mirror".into()],
            ..reads(MIB)
        };
        let truncated = io::repeat(0).take(BUFFER as u64).chain(UnexpectedEof);
        for response in [reply(None, io::empty())?, reply(None, truncated)?] {
            let dir = tempfile::tempdir()?;
            let mut first = Some(response);
            let mut calls = 0;
            let error = spec
                .fetch_with(
                    &dir.path().join("reads.part"),
                    |_, _, _| {
                        calls += 1;
                        first
                            .take()
                            .ok_or_else(|| ureq::Error::ConnectionFailed.into())
                    },
                    |_| {},
                )
                .unwrap_err();
            assert!(error.to_string().contains("4 consecutive attempts"));
            assert_eq!(calls, 4);
        }
        Ok(())
    }

    #[test]
    fn timeout_and_five_refusals_resume_from_the_verified_prefix() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.part");
        let spec = Download {
            urls: &["mirror".into()],
            md5: Some("e80b5017098950fc58aad83c8c14978e"),
            ..reads(6)
        };
        fs::write(&path, b"abc")?;
        Partial::open(&path, &spec)?.0.save()?;
        let mut calls = 0;
        let mut delays = Vec::new();
        spec.fetch_with(
            &path,
            |_, range, _| {
                assert_eq!(range.unwrap().start, 3);
                assert_eq!(fs::read(&path)?, b"abc");
                calls += 1;
                match calls {
                    1 => Err(io::Error::from(io::ErrorKind::TimedOut).into()),
                    2..=5 => Err(ureq::Error::Io(io::ErrorKind::ConnectionRefused.into()).into()),
                    6 => Err(io::Error::from(io::ErrorKind::ConnectionRefused).into()),
                    7 => reply(range, &b"def"[..]),
                    _ => panic!("unexpected retry"),
                }
            },
            |delay| delays.push(delay.as_secs()),
        )?;
        assert_eq!(calls, 7);
        assert_eq!(delays, [1, 2, 4, 8, 16, 30]);
        assert_eq!(fs::read(&path)?, b"abcdef");
        assert!(!path.with_extension("part.resume").exists());
        Ok(())
    }

    #[test]
    fn repeated_connection_refusal_caps_backoff_and_attempts() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let spec = Download {
            urls: &["mirror".into()],
            ..reads(6)
        };
        let mut calls = 0;
        let mut delays = Vec::new();
        let error = spec
            .fetch_with(
                &dir.path().join("reads.part"),
                |_, _, _| {
                    calls += 1;
                    Err(ureq::Error::Io(io::ErrorKind::ConnectionRefused.into()).into())
                },
                |delay| delays.push(delay.as_secs()),
            )
            .unwrap_err();
        assert!(error.to_string().contains("8 consecutive attempts"));
        assert_eq!(calls, 8);
        assert_eq!(delays, [1, 2, 4, 8, 16, 30, 30]);
        Ok(())
    }

    #[test]
    fn a_short_body_keeps_the_four_stall_limit_even_if_connections_then_fail() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let spec = Download {
            urls: &["mirror".into()],
            ..reads(6)
        };
        let mut calls = 0;
        let error = spec
            .fetch_with(
                &dir.path().join("reads.part"),
                |_, range, _| {
                    calls += 1;
                    if calls == 1 {
                        return reply(range, &b"abc"[..]);
                    }
                    assert_eq!(range.unwrap().start, 3);
                    Err(ureq::Error::ConnectionFailed.into())
                },
                |_| {},
            )
            .unwrap_err();
        assert!(error.to_string().contains("4 consecutive attempts"));
        assert_eq!(calls, 4);
        Ok(())
    }

    #[test]
    fn permanent_mirror_errors_do_not_delay_failover() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let spec = Download {
            urls: &["denied".into(), "missing".into(), "working".into()],
            md5: Some("e80b5017098950fc58aad83c8c14978e"),
            ..reads(6)
        };
        spec.fetch_with(
            &dir.path().join("reads.part"),
            |url, range, _| match url {
                "denied" => Err(ureq::Error::Io(io::ErrorKind::PermissionDenied.into()).into()),
                "missing" => Ok(Response::builder()
                    .status(404)
                    .body(Box::new(io::empty()) as Box<dyn Read>)?),
                _ => reply(range, &b"abcdef"[..]),
            },
            |_| panic!("waited after a permanent error"),
        )?;
        Ok(())
    }

    #[test]
    fn interrupted_download_resumes_past_four_requests_and_rotates_mirrors() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.part");
        let data = vec![b'a'; 5 * MIB as usize];
        let spec = Download {
            urls: &["first".into(), "second".into()],
            md5: Some(&format!("{:x}", md5::compute(&data))),
            ..reads(data.len() as u64)
        };
        let mut requests = 0;
        let mut transferred = 0;
        spec.fetch_with(
            &path,
            |url, range, _| {
                assert_eq!(url, spec.urls[requests % 2]);
                assert_eq!(range.map_or(0, |r| r.start), (requests / 2) as u64 * MIB);
                requests += 1;
                if url == "first" {
                    return Err(io::Error::from(io::ErrorKind::TimedOut).into());
                }
                transferred += MIB;
                reply(range, io::repeat(b'a').take(MIB))
            },
            |delay| assert_eq!(delay, Duration::from_secs(1)),
        )?;
        assert_eq!(requests, 10);
        assert_eq!(transferred, data.len() as u64);
        assert_eq!(fs::read(path)?, data);
        Ok(())
    }

    #[test]
    fn download_stops_after_four_stalls_even_across_a_restart() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.part");
        File::create(&path)?.set_len(2 * MIB)?;
        let spec = Download {
            urls: &["mirror".into()],
            ..reads(5 * MIB)
        };
        let mut requests = 0;
        let mut delays = Vec::new();
        let error = spec
            .fetch_with(
                &path,
                |_, range, _| {
                    requests += 1;
                    let n = match requests {
                        1 => 1,
                        2 => return reply(None, io::empty()), // server ignored Range
                        3 => {
                            assert!(range.is_none());
                            2 * MIB
                        }
                        4 => MIB - 1,
                        _ => panic!("retried after four stalls"),
                    };
                    reply(range, io::repeat(0).take(n))
                },
                |delay| delays.push(delay.as_secs()),
            )
            .unwrap_err();
        assert!(error.to_string().contains("4 consecutive attempts"));
        assert_eq!(requests, 4);
        assert_eq!(delays, [1, 2, 4]);
        assert_eq!(fs::metadata(path)?.len(), 3 * MIB - 1);
        Ok(())
    }

    #[test]
    fn download_caps_failures_even_with_progress_and_shrinks_ranges() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.part");
        let spec = Download {
            urls: &["mirror".into()],
            ..reads(80 * MIB)
        };
        let mut calls = 0usize;
        let error = spec
            .fetch_with(
                &path,
                |_, range, _| {
                    calls += 1;
                    if let Some(r) = range {
                        let expected = if calls <= 6 {
                            WINDOW >> (calls - 2)
                        } else if calls % 2 == 1 {
                            2 * MIB
                        } else {
                            MIB
                        };
                        assert_eq!(r.end - r.start + 1, expected);
                    }
                    // Lose the connection on every attempt. Once at 1 MiB,
                    // alternate completed ranges with 429s to keep making progress.
                    if range.is_some_and(|r| r.end - r.start + 1 == MIB) {
                        return reply(range, io::repeat(0).take(MIB));
                    }
                    if calls > 6 {
                        return Ok(Response::builder()
                            .status(429)
                            .body(Box::new(io::empty()) as Box<dyn Read>)?);
                    }
                    reply(range, io::repeat(0).take(MIB))
                },
                |_| {},
            )
            .unwrap_err();
        assert!(error.to_string().contains("32 failed requests"));
        assert_eq!(calls, 59);
        assert_eq!(fs::metadata(path)?.len(), 32 * MIB);
        Ok(())
    }

    #[test]
    fn invalid_headers_and_excess_bytes_never_extend_a_checked_prefix() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.part");
        let spec = Download {
            urls: &["one".into()],
            md5: Some("e80b5017098950fc58aad83c8c14978e"),
            ..reads(6)
        };
        for (header, value) in [
            ("Content-Range", "bytes 2-5/6"),
            ("Content-Range", "bytes 3-4/6"),
            ("Content-Range", "bytes 3-5/*"),
            ("Content-Range", "bytes 3-5/7"),
            ("Content-Range", "bytes 3-5/6, bytes 1-2/6"),
            ("Content-Encoding", "gzip"),
            ("Content-Length", "2"),
            ("Transfer-Encoding", "gzip"),
            ("Content-Length", "3"), // correct headers but too many bytes
        ] {
            let mut calls = 0;
            spec.fetch_with(
                &path,
                |_, range, _| {
                    calls += 1;
                    match calls {
                        1 => reply(None, &b"abc"[..]),
                        2 => {
                            assert_eq!(range.unwrap().start, 3);
                            let mut response = reply(range, &b"BAD!"[..])?;
                            response.headers_mut().insert(header, value.parse()?);
                            Ok(response)
                        }
                        3 => {
                            assert_eq!(range.unwrap().start, 3);
                            assert_eq!(fs::read(&path)?, b"abc");
                            reply(range, &b"def"[..])
                        }
                        _ => panic!("unexpected retry"),
                    }
                },
                |_| {},
            )?;
            assert_eq!(calls, 3);
            assert_eq!(fs::read(&path)?, b"abcdef");
            fs::remove_file(&path)?;
        }
        Ok(())
    }

    #[test]
    fn stale_range_or_digest_can_restart_only_once() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.part");
        let spec = Download {
            urls: &["one".into()],
            ..reads(6)
        };
        for status in [200, 206, 416] {
            let mut calls = 0;
            let result = spec.fetch_with(
                &path,
                |_, range, _| {
                    calls += 1;
                    if calls % 2 == 1 {
                        assert!(range.is_none());
                        return reply(None, &b"abc"[..]);
                    }
                    assert_eq!(range.unwrap().start, 3);
                    let mut response = reply(range, &b"def"[..])?;
                    *response.status_mut() = status.try_into()?;
                    Ok(response)
                },
                |_| {},
            );
            assert!(result.is_err());
            assert_eq!(calls, 4);
            assert_eq!(fs::metadata(&path)?.len(), 0);
            assert!(!path.with_extension("part.resume").exists());
        }
        Ok(())
    }

    #[test]
    fn complete_read_left_by_a_crash_needs_only_md5_even_with_an_old_marker() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.part");
        let spec = Download {
            urls: &["source".into()],
            md5: Some("e80b5017098950fc58aad83c8c14978e"),
            ..reads(6)
        };
        fs::write(&path, b"abcdef")?;
        fs::write(path.with_extension("part.resume"), b"obsolete")?;
        spec.fetch_with(
            &path,
            |_, _, _| panic!("refetched complete bytes"),
            |_| unreachable!(),
        )?;
        assert!(!path.with_extension("part.resume").exists());
        fs::write(&path, b"badbad")?;
        spec.fetch_with(
            &path,
            |_, range, _| {
                assert!(range.is_none());
                reply(None, &b"abcdef"[..])
            },
            |_| {},
        )?;
        assert_eq!(fs::read(path)?, b"abcdef");
        Ok(())
    }

    fn save_database_prefix(path: &Path, spec: &Download, bytes: &[u8], total: u64) -> Result<()> {
        let (mut part, verified) = Partial::open(path, spec)?;
        assert!(!verified);
        part.file.write_all(bytes)?;
        part.prefix.hash.update(bytes);
        part.prefix.offset = bytes.len() as u64;
        part.prefix.total = Some(total);
        part.prefix.source = source_key(&spec.urls[0]);
        part.save()
    }

    #[test]
    fn complete_database_left_by_a_crash_needs_only_the_current_md5() -> Result<()> {
        let bytes: Vec<_> = (0..=u8::MAX).cycle().take(BUFFER + 17).collect();
        let len = bytes.len() as u64;
        let md5 = format!("{:x}", md5::compute(&bytes)).to_ascii_uppercase();
        let sha = format!("{:x}", Sha256::digest(&bytes));
        let spec = Download {
            name: "db",
            urls: &["source".into()],
            size: None,
            md5: Some(&md5),
        };
        for saved in [
            None,
            Some((&bytes[..BUFFER / 2 + 7], len)),
            Some((b"old", len)),
            Some((bytes.as_slice(), len + 1)), // An intact checkpoint can have a stale total.
        ] {
            let dir = tempfile::tempdir()?;
            let path = dir.path().join("db.part");
            if let Some((prefix, total)) = saved {
                save_database_prefix(&path, &spec, prefix, total)?;
            }
            fs::write(&path, &bytes)?;
            let hash = spec.fetch_with(
                &path,
                |_, _, _| panic!("refetched complete bytes"),
                |_| panic!("unexpected retry"),
            )?;
            assert_eq!(hash, sha);
            assert_eq!(fs::read(&path)?, bytes);
            assert!(!path.with_extension("part.resume").exists());
        }
        Ok(())
    }

    #[test]
    fn corrupt_database_reuses_only_a_verified_prefix() -> Result<()> {
        let spec = Download {
            name: "db",
            urls: &["source".into()],
            size: None,
            md5: Some("e80b5017098950fc58aad83c8c14978e"),
        };
        for (saved, start) in [(None, None), (Some(b"abc"), Some(3)), (Some(b"old"), None)] {
            let dir = tempfile::tempdir()?;
            let path = dir.path().join("db.part");
            if let Some(prefix) = saved {
                save_database_prefix(&path, &spec, prefix, 6)?;
            }
            fs::write(&path, b"abcBAD")?;
            let mut calls = 0;
            let hash = spec.fetch_with(
                &path,
                |_, range, _| {
                    calls += 1;
                    assert_eq!(range.map(|r| r.start), start);
                    let offset = start.unwrap_or(0) as usize;
                    assert_eq!(fs::read(&path)?, &b"abcdef"[..offset]);
                    reply(range, &b"abcdef"[offset..])
                },
                |_| panic!("unexpected retry"),
            )?;
            assert_eq!(calls, 1);
            assert_eq!(hash, format!("{:x}", Sha256::digest(b"abcdef")));
            assert_eq!(fs::read(&path)?, b"abcdef");
            assert!(!path.with_extension("part.resume").exists());
        }
        Ok(())
    }

    #[test]
    fn database_checkpoint_survives_repeated_stalls_and_is_bound_to_source() -> Result<()> {
        struct Disconnect(PathBuf);
        impl Read for Disconnect {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                // The first buffer must be recoverable even while the GET is open.
                assert_eq!(fs::metadata(&self.0)?.len(), BUFFER as u64);
                assert!(self.0.with_extension("part.resume").is_file());
                Err(io::ErrorKind::ConnectionReset.into())
            }
        }

        for md5 in [None, Some("expected")] {
            let dir = tempfile::tempdir()?;
            let path = dir.path().join("db.part");
            let spec = Download {
                name: "db",
                urls: &["original".into()],
                size: None,
                md5,
            };
            let mut calls = 0;
            let result = spec.fetch_with(
                &path,
                |_, range, _| {
                    calls += 1;
                    if calls == 1 {
                        let body = io::repeat(3)
                            .take(BUFFER as u64)
                            .chain(Disconnect(path.clone()));
                        let mut res = reply(None, body)?;
                        res.headers_mut()
                            .insert("Content-Length", "1048576".parse()?);
                        if md5.is_none() {
                            res.headers_mut().insert("ETag", "\"v1\"".parse()?);
                        }
                        return Ok(res);
                    }
                    assert_eq!(range.unwrap().start, BUFFER as u64);
                    Err(ureq::Error::StatusCode(503).into())
                },
                |_| {},
            );
            assert!(result.is_err());
            assert_eq!(calls, 4);
            for url in ["original", "changed"] {
                let urls = [url.to_string()];
                let retry = Download {
                    urls: &urls,
                    ..spec
                };
                let result = retry.fetch_with(
                    &path,
                    |_, range, _| {
                        assert_eq!(
                            range.map(|r| r.start),
                            (url == "original").then_some(BUFFER as u64)
                        );
                        Err(ureq::Error::StatusCode(403).into())
                    },
                    |_| unreachable!(),
                );
                assert!(result.is_err());
            }
            assert_eq!(fs::metadata(&path)?.len(), 0);
        }
        Ok(())
    }

    #[test]
    fn completed_partial_returns_the_digest_of_the_received_bytes() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("db.part");
        let bytes = b"\x00\xff\x80\x01";
        let spec = Download {
            name: "db",
            urls: &["source".into()],
            size: None,
            md5: None,
        };
        let hash = spec.fetch_with(
            &path,
            |_, range, _| {
                assert!(range.is_none());
                reply(None, &bytes[..])
            },
            |_| panic!("unexpected retry"),
        )?;
        assert_eq!(fs::read(path)?, bytes);
        assert_eq!(hash, format!("{:x}", Sha256::digest(bytes)));
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn completed_partial_rejects_a_same_length_replacement() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("db.part");
        let moved = dir.path().join("moved");
        let bytes = b"\x00\xff\x80\x01";
        let replacement = b"\xfe\x00\x01\x02";
        let spec = Download {
            name: "db",
            urls: &["source".into()],
            size: None,
            md5: None,
        };
        let result = spec.fetch_with(
            &path,
            |_, range, _| {
                assert!(range.is_none());
                fs::rename(&path, &moved)?;
                fs::write(&path, replacement)?;
                reply(None, &bytes[..])
            },
            |_| panic!("unexpected retry"),
        );
        assert_eq!(fs::read(moved)?, bytes);
        assert_eq!(fs::read(&path)?, replacement);
        assert_eq!(
            result.unwrap_err().to_string(),
            format!("partial file replaced during download: {}", path.display())
        );
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn saving_partial_rejects_a_late_checkpoint_link() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.part");
        let marker = path.with_extension("part.resume");
        let target = dir.path().join("protected");
        fs::write(&target, b"keep")?;
        let spec = Download {
            urls: &["source".into()],
            ..reads(6)
        };
        let result = spec.fetch_with(
            &path,
            |_, range, _| {
                if range.is_some() {
                    return Err(ureq::Error::StatusCode(403).into());
                }
                std::os::unix::fs::symlink(&target, &marker)?;
                reply(None, &b"\x00\xff\x80"[..])
            },
            |_| {},
        );
        assert_eq!(
            result.unwrap_err().to_string(),
            format!("not a regular cache file: {}", marker.display())
        );
        assert_eq!(fs::read_link(marker)?, target);
        assert_eq!(fs::read(target)?, b"keep");
        assert_eq!(fs::read(path)?, b"\x00\xff\x80");
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn partial_and_checkpoint_must_not_follow_links() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("db.part");
        let target = dir.path().join("protected");
        fs::write(&target, b"keep")?;
        let spec = Download {
            name: "db",
            urls: &["source".into()],
            size: None,
            md5: None,
        };
        for link in [path.clone(), path.with_extension("part.resume")] {
            std::os::unix::fs::symlink(&target, &link)?;
            assert!(Partial::open(&path, &spec).is_err());
            fs::remove_file(&link)?;
            fs::hard_link(&target, &link)?;
            assert!(Partial::open(&path, &spec).is_err());
            fs::remove_file(&link)?;
        }
        assert_eq!(fs::read(target)?, b"keep");
        Ok(())
    }

    #[test]
    fn database_continuation_requires_reusable_identity() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("database.part");
        let spec = Download {
            name: "release",
            urls: &["url".into()],
            size: None,
            md5: None,
        };
        for tag in ["W/\"weak\"", "unquoted", "\"a\", \"b\"", "\"valid\""] {
            let mut calls = 0;
            let result = spec.fetch_with(
                &path,
                |_, range, _| {
                    calls += 1;
                    match calls {
                        1 => {
                            let mut res = reply(None, &b"abc"[..])?;
                            res.headers_mut().insert("Content-Length", "6".parse()?);
                            res.headers_mut().insert("ETag", tag.parse()?);
                            Ok(res)
                        }
                        2 if tag == "\"valid\"" => {
                            assert_eq!(range.unwrap().tag, Some(tag));
                            let mut res = reply(range, &b"def"[..])?;
                            res.headers_mut().insert("ETag", "\"changed\"".parse()?);
                            Ok(res)
                        }
                        _ => {
                            assert!(range.is_none());
                            assert_eq!(fs::metadata(&path)?.len(), 0);
                            reply(None, &b"new"[..])
                        }
                    }
                },
                |_| {},
            )?;
            assert_eq!(result, format!("{:x}", Sha256::digest(b"new")));
            assert_eq!(fs::read(&path)?, b"new");
        }
        Ok(())
    }
}
