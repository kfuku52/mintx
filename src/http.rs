//! HTTPS for public data. Request the stored representation: checksums, byte
//! offsets and gzip readers all refer to the original, still-compressed bytes.
mod download;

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

pub(crate) use download::regular_metadata;
pub use download::{digest, regular_size, Download};

const FILE_TIMEOUT: Duration = Duration::from_secs(86_400);
const MAX_DATABASE_BYTES: u64 = 16 << 30;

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

type Reply = Response<Box<dyn Read>>;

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
    file: bool,
) -> Result<Reply> {
    ensure!(url.starts_with("https://"), "expected an HTTPS URL");
    if let Some(path) = env::var_os("MINTX_CURL") {
        return curl::request(Path::new(&path), url, range, limit, timeout, file);
    }
    let mut request = client
        .get(url)
        .config()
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
        .map(|body| Box::new(body.into_reader()) as Box<dyn Read>))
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
    body: Box<dyn Read>,
    body_only: bool,
}

// None means a stale or ignored range. Never consume that body as a suffix.
fn checked(
    reply: Reply,
    range: Option<Range>,
    size: Option<u64>,
    limit: u64,
) -> Result<Option<Checked>> {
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
    let body_only = reply.extensions().get::<curl::BodyOnly>().is_some();
    if range.is_some() && status == 200 && !body_only {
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
        // Legacy body-only overrides can resume only digest-checked reads.
        let legacy = body_only && size.is_some();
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
    Ok(Some(Checked {
        total,
        tag: tag.map(str::to_owned),
        body: reply.into_body(),
        body_only,
    }))
}

fn io_error(error: &anyhow::Error) -> Option<&io::Error> {
    match error.downcast_ref::<ureq::Error>() {
        Some(ureq::Error::Io(e)) => Some(e),
        _ => error.downcast_ref::<io::Error>(),
    }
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
        let reply = request(&client, url, None, limit, remaining(deadline)?, false)?;
        let response = checked(reply, None, None, limit)?.context("expected full response")?;
        let mut bytes = Vec::new();
        let n = response.body.take(limit + 1).read_to_end(&mut bytes)? as u64;
        ensure!(n <= limit, "response exceeds {limit} bytes");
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
    use super::{Range, Reply};
    use anyhow::{ensure, Context, Result};
    use std::{
        io::{self, BufRead, BufReader, Read},
        path::Path,
        process::{Child, Command, Stdio},
        time::Duration,
    };
    use ureq::http::Response;

    #[derive(Clone)]
    pub(super) struct BodyOnly;

    // These retryable curl failures do not imply that the peer disconnected.
    #[derive(Debug)]
    pub(super) struct ResponseError(std::process::ExitStatus);

    impl std::fmt::Display for ResponseError {
        fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            write!(f, "MINTX_CURL failed ({})", self.0)
        }
    }

    impl std::error::Error for ResponseError {}

    struct Pipe(Child);

    impl Drop for Pipe {
        fn drop(&mut self) {
            // Also reap the child when headers are rejected or the size cap trips.
            let _ = self.0.kill();
            let _ = self.0.wait();
        }
    }

    impl Read for Pipe {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = self.0.stdout.as_mut().unwrap().read(buf)?;
            if n == 0 && !buf.is_empty() {
                let status = self.0.wait()?;
                if !status.success() {
                    let kind = match status.code() {
                        Some(7) => io::ErrorKind::ConnectionRefused,
                        Some(28) => io::ErrorKind::TimedOut,
                        Some(55 | 56) => io::ErrorKind::ConnectionAborted,
                        Some(52) => io::ErrorKind::UnexpectedEof,
                        Some(6 | 18 | 92) => {
                            return Err(io::Error::new(
                                io::ErrorKind::UnexpectedEof,
                                ResponseError(status),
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

    pub(super) fn request(
        path: &Path,
        url: &str,
        range: Option<Range>,
        limit: u64,
        timeout: Duration,
        file: bool,
    ) -> Result<Reply> {
        ensure!(path.is_absolute(), "MINTX_CURL must be an absolute path");
        let mut command = Command::new(path);
        command
            .args(["-q", "--globoff", "-sSL", "--max-redirs", "5"])
            .args(["--proto", "=https", "--proto-redir", "=https"])
            .args(["--include", "--suppress-connect-headers"])
            .args(["--header", "Accept-Encoding: identity"])
            .args([
                "--connect-timeout",
                "20",
                "--speed-limit",
                "1",
                "--speed-time",
                "60",
            ])
            .args(["--max-time", &timeout.as_secs().max(1).to_string()])
            .args(["--max-filesize", &limit.to_string()]);
        if file {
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
            .context("start MINTX_CURL")?;
        let mut stream = BufReader::new(Pipe(child));
        let mut prefix = Vec::new();
        if let Err(error) = stream.by_ref().take(5).read_to_end(&mut prefix) {
            // A short, interrupted legacy read can still contribute its prefix.
            if error.kind() == io::ErrorKind::Unsupported && range.is_some() {
                return Ok(Response::builder()
                    .status(416)
                    .body(Box::new(io::empty()) as Box<dyn Read>)?);
            }
            let error = anyhow::Error::from(error);
            if prefix.is_empty() || !super::transient(&error) {
                return Err(error);
            }
        }
        let http = prefix == b"HTTP/";
        let stream = io::Cursor::new(prefix).chain(stream);
        if !http {
            return Ok(Response::builder()
                .extension(BodyOnly)
                .body(Box::new(stream) as Box<dyn Read>)?);
        }
        headers(stream)
    }

    // Redirect and informational header blocks precede the final response.
    fn headers(mut stream: impl BufRead + 'static) -> Result<Reply> {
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
            if !(100..200).contains(&status) && !(300..400).contains(&status) {
                return Ok(reply.body(Box::new(stream) as Box<dyn Read>)?);
            }
        }
    }
}
