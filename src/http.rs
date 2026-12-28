//! HTTPS for public data. Request the stored representation: checksums, byte
//! offsets and gzip readers all refer to the original, still-compressed bytes.
mod download;
mod probe;

pub(crate) use probe::{probe, Sample};

use std::{
    env,
    io::{self, Read},
    path::Path,
    thread,
    time::{Duration, Instant},
};

use anyhow::{bail, ensure, Context, Result};
use ureq::{
    http::{HeaderMap, Response},
    tls::TlsConfig,
    Agent,
};

pub(crate) use download::{check_unchanged, regular_metadata, Checkpoint, RunGuard};
pub use download::{digest, regular_size, Download};

const FILE_TIMEOUT: Duration = Duration::from_secs(86_400);
const MAX_DATABASE_BYTES: u64 = 16 << 30;
const AUTO_WINDOW: Duration = Duration::from_secs(8);
const AUTO_MIN_RATE: u64 = 1024;

// Only remote failures can justify trying another provider. Leave all
// local errors (including curl setup) outside that category.
#[derive(Debug)]
pub(crate) struct Remote;

impl std::fmt::Display for Remote {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("remote transfer failed")
    }
}

#[derive(Debug)]
pub(crate) struct CurlSetup;

impl std::fmt::Display for CurlSetup {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("start MINTX_CURL")
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Lookup,
    Database,
    File,
    AutoFile,
}

// Check progress on individual reads, before read_to_end can spend hours
// filling a single download buffer. Curl overrides may ignore --speed-limit.
struct ProgressReader {
    inner: Box<dyn Read>,
    start: Instant,
    bytes: u64,
}

impl Mode {
    // DRA lookups, samples and reads must stay on the validated DDBJ
    // paths. A user-supplied database mirror can share that host.
    fn redirects(self, url: &str) -> bool {
        self == Self::Database || !url.starts_with("https://ddbj.nig.ac.jp/")
    }

    fn idle_secs(self) -> u64 {
        if self == Self::AutoFile {
            AUTO_WINDOW.as_secs()
        } else {
            60
        }
    }

    fn monitor(self, inner: Box<dyn Read>) -> Box<dyn Read> {
        if self == Self::AutoFile {
            Box::new(ProgressReader {
                inner,
                start: Instant::now(),
                bytes: 0,
            })
        } else {
            inner
        }
    }
}

impl Read for ProgressReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let elapsed = self.start.elapsed();
        if elapsed >= AUTO_WINDOW {
            if (self.bytes as f64) < AUTO_MIN_RATE as f64 * elapsed.as_secs_f64() {
                return Err(io::Error::new(
                    io::ErrorKind::TimedOut,
                    "slow transfer (below 1 KiB/s)",
                ));
            }
            self.start = Instant::now();
            self.bytes = 0;
        }
        let n = self.inner.read(buf)?;
        self.bytes += n as u64;
        Ok(n)
    }
}

fn agent(timeout: Duration) -> Agent {
    #[expect(
        deprecated,
        reason = "rustls 0.23.48+ flags ring's lack of post-quantum algorithms. This build uses ring only."
    )]
    let provider = rustls::crypto::ring::default_provider();
    let tls = TlsConfig::builder()
        .unversioned_rustls_crypto_provider(provider.into())
        .build();
    Agent::config_builder()
        .tls_config(tls)
        .https_only(true)
        .max_redirects(5)
        .http_status_as_error(false)
        .timeout_global(Some(timeout))
        .timeout_resolve(Some(Duration::from_secs(20)))
        .timeout_connect(Some(Duration::from_secs(20)))
        .timeout_per_read(Some(Duration::from_secs(60)))
        .timeout_per_write(Some(Duration::from_secs(60)))
        .user_agent(concat!("mintx/", env!("CARGO_PKG_VERSION")))
        .build()
        .new_agent()
}

type Reply = Response<Body>;

enum Body {
    Reader(Box<dyn Read>),
    Curl(curl::Stream),
}

impl Read for Body {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::Reader(reader) => reader.read(buf),
            Self::Curl(stream) => stream.read(buf),
        }
    }
}

impl Body {
    // A rejected response won't reach the normal EOF status check.
    fn check_local(&mut self) -> io::Result<()> {
        if let Self::Curl(stream) = self {
            curl::check_local(stream)?;
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Debug)]
struct Range<'a> {
    start: u64,
    end: u64,
    total: u64,
    tag: Option<&'a str>,
}

impl Range<'_> {
    fn value(self) -> String {
        format!("bytes={}-{}", self.start, self.end)
    }
}

fn request(
    client: &Agent,
    url: &str,
    range: Option<Range>,
    limit: u64,
    timeout: Duration,
    mode: Mode,
) -> Result<Reply> {
    ensure!(url.starts_with("https://"), "expected an HTTPS URL");
    if let Some(path) = env::var_os("MINTX_CURL") {
        return curl::request(Path::new(&path), url, range, limit, timeout, mode);
    }
    let idle = mode.idle_secs();
    let mut request = client
        .get(url)
        .config()
        .max_redirects(if mode.redirects(url) { 5 } else { 0 })
        .timeout_resolve(Some(Duration::from_secs(idle.min(20)).min(timeout)))
        .timeout_connect(Some(Duration::from_secs(idle.min(20)).min(timeout)))
        .timeout_recv_response((mode == Mode::AutoFile).then_some(AUTO_WINDOW.min(timeout)))
        .timeout_per_read(Some(Duration::from_secs(idle).min(timeout)))
        .timeout_per_write(Some(Duration::from_secs(idle).min(timeout)))
        .timeout_global(Some(timeout))
        .build()
        .header("Accept-Encoding", "identity");
    if let Some(range) = range {
        request = request.header("Range", range.value());
        if let Some(tag) = range.tag {
            request = request.header("If-Range", tag);
        }
    }
    Ok(request
        .call()?
        .map(|body| Body::Reader(mode.monitor(Box::new(body.into_reader())))))
}

fn single<'a>(headers: &'a HeaderMap, key: &str) -> Result<Option<&'a str>> {
    let mut values = headers.get_all(key).iter();
    let value = values.next().map(|v| v.to_str()).transpose()?;
    ensure!(values.next().is_none(), "duplicate {key} header");
    Ok(value)
}

// Accept only a single quoted opaque tag safe to replay as an HTTP field.
fn strong(tag: &str) -> bool {
    tag.len() <= 1024
        && tag
            .strip_prefix('"')
            .and_then(|s| s.strip_suffix('"'))
            .is_some_and(|s| s.bytes().all(|b| b == b'!' || (b'#'..=b'~').contains(&b)))
}

struct Checked {
    total: Option<u64>,
    tag: Option<String>,
    body: Body,
    body_only: bool,
}

// None means a stale or ignored range. Never consume that body as a suffix.
fn checked(
    mut reply: Reply,
    range: Option<Range>,
    size: Option<u64>,
    limit: u64,
) -> Result<Option<Checked>> {
    let body_only = reply.extensions().get::<curl::BodyOnly>().is_some();
    let result = check_headers(&reply, range, size, limit, body_only);
    if !matches!(result, Ok(Some(_))) {
        reply.body_mut().check_local()?;
    }
    Ok(result?.map(|(total, tag)| Checked {
        total,
        tag,
        body: reply.into_body(),
        body_only,
    }))
}

type Identity = (Option<u64>, Option<String>);

fn check_headers(
    reply: &Reply,
    range: Option<Range>,
    size: Option<u64>,
    limit: u64,
    body_only: bool,
) -> Result<Option<Identity>> {
    let status = reply.status().as_u16();
    if range.is_some() && status == 416 {
        return Ok(None);
    }
    if status >= 400 {
        return Err(ureq::Error::StatusCode(status).into());
    }
    let headers = reply.headers();
    ensure!(
        single(headers, "content-encoding")?.is_none_or(|s| s.eq_ignore_ascii_case("identity")),
        "unexpected HTTPS content encoding"
    );
    // Only reads with a known size and MD5 can use a headerless suffix.
    // Without them, discard the response and request the whole file.
    let legacy = body_only && size.is_some();
    if range.is_some() && status == 200 && !legacy {
        return Ok(None);
    }
    let length = single(headers, "content-length")?
        .map(|s| {
            ensure!(
                s.bytes().all(|b| b.is_ascii_digit()),
                "invalid Content-Length"
            );
            Ok::<_, anyhow::Error>(s.parse::<u64>()?)
        })
        .transpose()?;
    if let Some(te) = single(headers, "transfer-encoding")? {
        ensure!(
            te.eq_ignore_ascii_case("chunked") && length.is_none(),
            "ambiguous transfer encoding"
        );
    }
    let tag = single(headers, "etag")?.filter(|s| strong(s));
    let content_range = single(headers, "content-range")?;
    let total = if let Some(r) = range {
        let expected = format!("bytes {}-{}/{}", r.start, r.end, r.total);
        if status == 206 && r.tag.is_some() && tag.is_some() && tag != r.tag {
            return Ok(None);
        }
        ensure!(
            legacy
                || (status == 206
                    && content_range == Some(&expected)
                    && length.is_none_or(|n| n == r.end - r.start + 1)),
            "expected Content-Range: {expected}"
        );
        if r.tag.is_some() && tag.is_none() {
            return Ok(None);
        }
        Some(r.total)
    } else {
        ensure!(
            status == 200 && content_range.is_none(),
            "expected a full HTTPS response, got {status}"
        );
        ensure!(
            length.is_none_or(|n| n <= limit && size.is_none_or(|s| n == s)),
            "unexpected response length (limit {limit})"
        );
        size.or(length)
    };
    Ok(Some((total, tag.map(str::to_owned))))
}

fn io_error(error: &anyhow::Error) -> Option<&io::Error> {
    match error.downcast_ref::<ureq::Error>() {
        Some(ureq::Error::Io(e)) => Some(e),
        _ => error.downcast_ref::<io::Error>(),
    }
}

pub(crate) fn local_failure(error: &anyhow::Error) -> bool {
    error.is::<CurlSetup>() || io_error(error).is_some_and(curl::local_error)
}

// An I/O EOF is a disconnect only before the first body byte.
fn transport_failure(error: &anyhow::Error, before_body: bool) -> bool {
    use io::ErrorKind::*;
    use ureq::Error::*;
    matches!(
        error.downcast_ref::<ureq::Error>(),
        Some(Timeout(_) | ConnectionFailed)
    ) || io_error(error).is_some_and(|e| match e.kind() {
        TimedOut | ConnectionRefused | ConnectionReset | ConnectionAborted | BrokenPipe => true,
        UnexpectedEof => before_body && !e.get_ref().is_some_and(|e| e.is::<curl::ResponseError>()),
        _ => false,
    })
}

fn transient(error: &anyhow::Error) -> bool {
    use ureq::Error::*;
    transport_failure(error, false)
        || io_error(error).is_some_and(|e| e.kind() == io::ErrorKind::UnexpectedEof)
        || matches!(
            error.downcast_ref::<ureq::Error>(),
            Some(StatusCode(408 | 429 | 500..=599) | Protocol(_) | HostNotFound)
        )
}

fn remaining(deadline: Instant) -> Result<Duration> {
    deadline
        .checked_duration_since(Instant::now())
        .filter(|d| !d.is_zero())
        .context("HTTPS download deadline exceeded")
}

pub fn get(url: &str, limit: u64, timeout: Duration) -> Result<Vec<u8>> {
    let client = agent(timeout);
    let deadline = Instant::now() + timeout;
    let fetch = || {
        let reply = request(
            &client,
            url,
            None,
            limit,
            remaining(deadline)?,
            Mode::Lookup,
        )?;
        let mut response = checked(reply, None, None, limit)?.context("expected full response")?;
        let mut bytes = Vec::new();
        let n = response
            .body
            .by_ref()
            .take(limit + 1)
            .read_to_end(&mut bytes)? as u64;
        if n > limit {
            response.body.check_local()?;
            bail!("response exceeds {limit} bytes");
        }
        if response.total.is_some_and(|length| length != n) {
            bail!(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated HTTPS response"
            ));
        }
        Ok(bytes)
    };
    for attempt in 0..3 {
        match fetch() {
            Err(e) if transient(&e) => {
                thread::sleep(Duration::from_secs(1 << attempt).min(remaining(deadline)?))
            }
            result => return result,
        }
    }
    fetch()
}

mod curl {
    //! Explicit curl override. Ask curl to include response headers, so the same
    //! checks apply before a single byte is committed. Old body-only helpers
    //! have no validator and cannot enable resumable Swiss-Prot downloads.
    use super::{Body, CurlSetup, Mode, Range, Reply, AUTO_MIN_RATE, AUTO_WINDOW};
    use anyhow::{ensure, Context, Result};
    use std::{
        io::{self, BufRead, BufReader, Read},
        path::Path,
        process::{Child, Command, ExitStatus, Stdio},
        time::Duration,
    };
    use ureq::http::Response;

    #[derive(Clone)]
    pub(super) struct BodyOnly;

    // Preserve the error origin through the Read interface. Local I/O and
    // resource failures must never be retried against another provider.
    #[derive(Debug)]
    pub(super) enum ResponseError {
        Exit(ExitStatus),
        Local(io::Error),
    }

    impl std::fmt::Display for ResponseError {
        fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            match self {
                Self::Exit(status) => write!(f, "MINTX_CURL failed ({status})"),
                Self::Local(e) => write!(f, "MINTX_CURL I/O failed: {e}"),
            }
        }
    }

    impl std::error::Error for ResponseError {}

    fn local_io(error: io::Error) -> io::Error {
        io::Error::other(ResponseError::Local(error))
    }

    pub(super) fn local_error(error: &io::Error) -> bool {
        error.get_ref().is_some_and(|e| e.is::<ResponseError>())
            && error.kind() == io::ErrorKind::Other
    }

    // Tag pipe errors before adding the deadline and transfer-rate checks.
    // A timeout from those checks still describes a remote transfer.
    pub(super) struct HelperOutput<R>(pub R);

    impl<R: Read> Read for HelperOutput<R> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            loop {
                match self.0.read(buf) {
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                    result => return result.map_err(local_io),
                }
            }
        }
    }

    // Honor the deadline even for a helper which ignores --max-time or
    // keeps its output open after returning a short body. The reader can
    // buffer at most two chunks beyond the consumer.
    struct Timed {
        chunks: std::sync::mpsc::Receiver<io::Result<Vec<u8>>>,
        current: io::Cursor<Vec<u8>>,
        deadline: std::time::Instant,
        idle: Duration,
        eof: bool,
    }

    impl Read for Timed {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            if self.eof || buf.is_empty() {
                return Ok(0);
            }
            if self.current.position() as usize == self.current.get_ref().len() {
                let wait = self
                    .deadline
                    .saturating_duration_since(std::time::Instant::now())
                    .min(self.idle);
                if wait.is_zero() {
                    return Err(io::ErrorKind::TimedOut.into());
                }
                let next = self
                    .chunks
                    .recv_timeout(wait)
                    .map_err(|_| io::ErrorKind::TimedOut)??;
                self.eof = next.is_empty();
                self.current = io::Cursor::new(next);
            }
            self.current.read(buf)
        }
    }

    pub(super) struct Pipe {
        child: Child,
        output: Box<dyn Read>,
        deadline: std::time::Instant,
    }

    impl Pipe {
        fn new(mut child: Child, timeout: Duration, mode: Mode) -> Self {
            let mut output = HelperOutput(child.stdout.take().unwrap());
            let deadline = std::time::Instant::now() + timeout;
            let output: Box<dyn Read> = if matches!(mode, Mode::File | Mode::Database) {
                Box::new(output)
            } else {
                let (tx, chunks) = std::sync::mpsc::sync_channel(1);
                std::thread::spawn(move || {
                    let mut buf = [0; 32 << 10];
                    loop {
                        let chunk = match output.read(&mut buf) {
                            Ok(n) => Ok(buf[..n].to_vec()),
                            Err(e) => Err(e),
                        };
                        let done = !chunk.as_ref().is_ok_and(|b| !b.is_empty());
                        if tx.send(chunk).is_err() || done {
                            break;
                        }
                    }
                });
                Box::new(Timed {
                    chunks,
                    current: io::Cursor::default(),
                    eof: false,
                    deadline,
                    idle: if mode == Mode::AutoFile {
                        AUTO_WINDOW
                    } else {
                        timeout
                    },
                })
            };
            Self {
                child,
                output: mode.monitor(output),
                deadline,
            }
        }

        // Even when rejecting the response, keep local failures distinct
        // from remote errors and from a child we cancel ourselves.
        fn wait_for_exit(&mut self, timeout: Duration) -> io::Result<Option<ExitStatus>> {
            let until = self.deadline.min(std::time::Instant::now() + timeout);
            loop {
                if let Some(status) = self.child.try_wait().map_err(local_io)? {
                    // Signals, setup, option, I/O, memory, certificate file
                    // and wrapper execution failures are local.
                    return match status.code() {
                        None | Some(2 | 4 | 23 | 26 | 27 | 48 | 58 | 77 | 82 | 126 | 127) => {
                            Err(io::Error::other(ResponseError::Exit(status)))
                        }
                        _ => Ok(Some(status)),
                    };
                }
                if std::time::Instant::now() >= until {
                    return Ok(None);
                }
                std::thread::sleep(Duration::from_millis(1));
            }
        }
    }

    impl Drop for Pipe {
        fn drop(&mut self) {
            // Also reap the child when headers are rejected or the size cap trips.
            let _ = self.child.kill();
            let _ = self.child.wait();
        }
    }

    impl Read for Pipe {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = match self.output.read(buf) {
                Ok(n) => n,
                Err(e) => {
                    // A descendant can keep stdout open past the deadline
                    // even though the wrapper already failed locally.
                    self.wait_for_exit(Duration::ZERO)?;
                    return Err(e);
                }
            };
            if n == 0 && !buf.is_empty() {
                let status = self
                    .wait_for_exit(Duration::from_secs(10))?
                    .ok_or(io::ErrorKind::TimedOut)?;
                if !status.success() {
                    let kind = match status.code() {
                        Some(7) => io::ErrorKind::ConnectionRefused,
                        Some(28) => io::ErrorKind::TimedOut,
                        Some(55 | 56) => io::ErrorKind::ConnectionAborted,
                        Some(52) => io::ErrorKind::UnexpectedEof,
                        Some(6 | 18 | 92) => {
                            return Err(io::Error::new(
                                io::ErrorKind::UnexpectedEof,
                                ResponseError::Exit(status),
                            ));
                        }
                        Some(33 | 36) => io::ErrorKind::Unsupported,
                        _ => io::ErrorKind::InvalidData,
                    };
                    return Err(io::Error::new(
                        kind,
                        format!("MINTX_CURL failed ({status})"),
                    ));
                }
            }
            Ok(n)
        }
    }

    pub(super) type Stream = io::Chain<io::Cursor<Vec<u8>>, BufReader<Pipe>>;

    pub(super) fn check_local(stream: &mut Stream) -> io::Result<()> {
        // A wrapper may still be exiting after writing a diagnostic. Keep the
        // pipe open but never drain a rejected body or wait out a full GET.
        let pipe = stream.get_mut().1.get_mut();
        pipe.wait_for_exit(Duration::from_millis(100))?;
        Ok(())
    }

    pub(super) fn request(
        path: &Path,
        url: &str,
        range: Option<Range>,
        limit: u64,
        timeout: Duration,
        mode: Mode,
    ) -> Result<Reply> {
        if !path.is_absolute() {
            return Err(anyhow::anyhow!("MINTX_CURL must be an absolute path").context(CurlSetup));
        }
        let redirects = mode.redirects(url);
        let idle = mode.idle_secs();
        let speed = if mode == Mode::AutoFile {
            AUTO_MIN_RATE
        } else {
            1
        };
        let connect = timeout.as_secs().clamp(1, idle.min(20));
        let mut command = Command::new(path);
        command
            .args([
                "-q",
                "--globoff",
                "-sSL",
                "--max-redirs",
                if redirects { "5" } else { "0" },
            ])
            .args(["--proto", "=https", "--proto-redir", "=https"])
            .args(["--include", "--suppress-connect-headers"])
            .args(["--header", "Accept-Encoding: identity"])
            .args([
                "--connect-timeout",
                &connect.to_string(),
                "--speed-limit",
                &speed.to_string(),
                "--speed-time",
                &idle.to_string(),
            ])
            .args(["--max-time", &timeout.as_secs().max(1).to_string()])
            .args(["--max-filesize", &limit.to_string()]);
        if mode != Mode::Lookup {
            command.args(["--continue-at", &range.map_or(0, |r| r.start).to_string()]);
        }
        if let Some(range) = range {
            command.args(["--header", &format!("Range: {}", range.value())]);
            if let Some(tag) = range.tag {
                command.args(["--header", &format!("If-Range: {tag}")]);
            }
        }
        let child = command
            .arg(url)
            .stdout(Stdio::piped())
            .spawn()
            .context(CurlSetup)?;
        let mut stream = BufReader::new(Pipe::new(child, timeout, mode));
        let mut prefix = Vec::new();
        if let Err(error) = stream.by_ref().take(5).read_to_end(&mut prefix) {
            // A short, interrupted legacy read can still contribute its prefix.
            if error.kind() == io::ErrorKind::Unsupported && range.is_some() {
                return Ok(Response::builder()
                    .status(416)
                    .body(Body::Reader(Box::new(io::empty())))?);
            }
            let error = anyhow::Error::from(error);
            if prefix.is_empty() || !super::transient(&error) {
                return Err(error);
            }
        }
        let http = prefix == b"HTTP/";
        let mut stream = io::Cursor::new(prefix).chain(stream);
        if !http {
            return Ok(Response::builder()
                .extension(BodyOnly)
                .body(Body::Curl(stream))?);
        }
        match headers(&mut stream, redirects) {
            Ok(reply) => Ok(reply.map(|()| Body::Curl(stream))),
            Err(e) => {
                check_local(&mut stream)?;
                Err(e)
            }
        }
    }

    // Redirect and informational header blocks precede the final response.
    fn headers(stream: &mut impl BufRead, redirects: bool) -> Result<Response<()>> {
        let mut input = stream.by_ref().take(64 << 10);
        loop {
            let mut line = String::new();
            input.read_line(&mut line)?;
            ensure!(line.starts_with("HTTP/"), "missing curl response status");
            let status = line
                .split_ascii_whitespace()
                .nth(1)
                .context("invalid curl status")?
                .parse::<u16>()?;
            let mut reply = Response::builder().status(status);
            loop {
                line.clear();
                input.read_line(&mut line)?;
                if line == "\r\n" || line == "\n" {
                    break;
                }
                ensure!(line.ends_with('\n'), "truncated or excessive curl headers");
                let (name, value) = line.split_once(':').context("invalid curl header")?;
                reply = reply.header(name, value.trim_ascii());
            }
            ensure!(
                redirects || !(300..400).contains(&status),
                "unexpected DDBJ redirect"
            );
            if !(100..200).contains(&status) && !(300..400).contains(&status) {
                return Ok(reply.body(())?);
            }
        }
    }
}
