//! HTTPS for public data. Request the stored representation: checksums, byte
//! offsets and gzip readers all refer to the original, still-compressed bytes.
use std::{
    env,
    io::{self, Read, Write},
    path::{Path, PathBuf},
    process::{Command, Stdio},
    thread,
    time::Duration,
};

use anyhow::{ensure, Context, Result};
use ureq::{http::Response, tls::TlsConfig, Agent, Body};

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
        .timeout_global(Some(timeout))
        .timeout_resolve(Some(Duration::from_secs(20)))
        .timeout_connect(Some(Duration::from_secs(20)))
        .timeout_per_read(Some(Duration::from_secs(60)))
        .timeout_per_write(Some(Duration::from_secs(60)))
        .user_agent(concat!("mintx/", env!("CARGO_PKG_VERSION")))
        .build()
        .new_agent()
}

// Restart means the server did not honor Range. Never append its body.
#[derive(Debug, PartialEq)]
pub enum Transfer {
    Received,
    Restart,
}

fn copy_bounded(input: impl Read, output: &mut impl Write, limit: u64) -> Result<u64> {
    let n = io::copy(&mut input.take(limit.saturating_add(1)), output)?;
    ensure!(n <= limit, "response exceeds {limit} bytes");
    Ok(n)
}

fn receive(
    response: Result<Response<Body>, ureq::Error>,
    output: &mut impl Write,
    offset: u64,
    size: u64,
) -> Result<Transfer> {
    let response = match response {
        Err(ureq::Error::StatusCode(400 | 403 | 405 | 416 | 501)) if offset > 0 => {
            return Ok(Transfer::Restart);
        }
        other => other?,
    };
    let headers = response.headers();
    let length = response.body().content_length();
    if offset > 0 {
        let expected = format!("bytes {offset}-{}/{size}", size - 1);
        let mut ranges = headers.get_all("content-range").iter();
        if response.status() != 206
            || ranges.next().is_none_or(|v| v != expected.as_str())
            || ranges.next().is_some()
            || length.is_some_and(|n| n != size - offset)
        {
            return Ok(Transfer::Restart);
        }
    } else {
        ensure!(
            response.status() == 200 && !headers.contains_key("content-range"),
            "expected a full HTTPS response, got {}",
            response.status()
        );
        ensure!(
            length.is_none_or(|n| n <= size),
            "response exceeds {size} bytes"
        );
    }
    let received = copy_bounded(response.into_body().into_reader(), output, size - offset)?;
    if length.is_some_and(|expected| received < expected) {
        return Err(
            io::Error::new(io::ErrorKind::UnexpectedEof, "truncated HTTPS response").into(),
        );
    }
    Ok(Transfer::Received)
}

// Only an explicit, absolute executable may replace the built-in client.
// Pipe its output through the same byte limit, including for chunked replies.
fn curl(
    path: PathBuf,
    url: &str,
    output: &mut impl Write,
    size: u64,
    resume: Option<u64>,
    timeout: Duration,
) -> Result<Transfer> {
    ensure!(path.is_absolute(), "MINTX_CURL must be an absolute path");
    let mut command = Command::new(path);
    command
        .args(["-q", "--globoff", "-fsSL", "--max-redirs", "5"])
        .args(["--proto", "=https", "--proto-redir", "=https"])
        .args(["--header", "Accept-Encoding: identity"])
        .args([
            "--connect-timeout",
            "20",
            "--speed-limit",
            "1",
            "--speed-time",
            "60",
        ])
        .args(["--max-time", &timeout.as_secs().to_string()])
        .args(["--max-filesize", &size.to_string()]);
    if let Some(offset) = resume {
        command.args(["--continue-at", &offset.to_string()]);
    } else {
        command.args(["--retry", "3"]);
    }
    let mut child = command
        .arg(url)
        .stdout(Stdio::piped())
        .spawn()
        .context("start MINTX_CURL")?;
    let copied = copy_bounded(
        child.stdout.take().unwrap(),
        output,
        size - resume.unwrap_or(0),
    );
    let status = child.wait()?;
    if resume.unwrap_or(0) > 0 && matches!(status.code(), Some(22 | 33 | 36)) {
        return Ok(Transfer::Restart);
    }
    copied?;
    ensure!(status.success(), "MINTX_CURL failed ({status})");
    Ok(Transfer::Received)
}

fn transfer(
    url: &str,
    output: &mut impl Write,
    size: u64,
    resume: Option<u64>,
    timeout: Duration,
) -> Result<Transfer> {
    ensure!(url.starts_with("https://"), "expected an HTTPS URL");
    if let Some(path) = env::var_os("MINTX_CURL") {
        return curl(path.into(), url, output, size, resume, timeout);
    }
    let offset = resume.unwrap_or(0);
    let mut request = agent(timeout)
        .get(url)
        .header("Accept-Encoding", "identity");
    if offset > 0 {
        request = request.header("Range", format!("bytes={offset}-"));
    }
    receive(request.call(), output, offset, size)
}

// Archive retries rotate mirrors and resume partial files in accession.
pub fn append(url: &str, output: &mut impl Write, offset: u64, size: u64) -> Result<Transfer> {
    transfer(url, output, size, Some(offset), FILE_TIMEOUT)
}

fn transient(error: &anyhow::Error) -> bool {
    use ureq::Error::*;
    matches!(
        error.downcast_ref::<ureq::Error>(),
        Some(
            StatusCode(408 | 429 | 500..=599)
                | Io(_)
                | Timeout(_)
                | HostNotFound
                | ConnectionFailed
        )
    ) || matches!(
        error.downcast_ref::<io::Error>().map(io::Error::kind),
        Some(
            io::ErrorKind::UnexpectedEof
                | io::ErrorKind::ConnectionReset
                | io::ErrorKind::TimedOut
                | io::ErrorKind::ConnectionAborted
        )
    )
}

fn retry<T>(mut request: impl FnMut() -> Result<T>) -> Result<T> {
    for attempt in 0..3 {
        match request() {
            Err(e) if transient(&e) => thread::sleep(Duration::from_secs(1 << attempt)),
            result => return result,
        }
    }
    request()
}

pub fn get(url: &str, limit: u64, timeout: Duration) -> Result<Vec<u8>> {
    retry(|| {
        let mut bytes = Vec::new();
        transfer(url, &mut bytes, limit, None, timeout)?;
        Ok(bytes)
    })
}

/// Download a database file, replacing the destination only on success.
pub fn download_to_path(url: &str, path: &Path) -> Result<()> {
    let dir = path.parent().context("missing destination directory")?;
    retry(|| {
        let mut file = tempfile::NamedTempFile::new_in(dir)?;
        transfer(url, &mut file, MAX_DATABASE_BYTES, None, FILE_TIMEOUT)?;
        ensure!(
            file.as_file().metadata()?.len() > 0,
            "empty database download"
        );
        file.as_file().sync_all()?;
        file.persist(path)?;
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn https_only_with_explicit_provider_and_bounded_streams() {
        let client = agent(FILE_TIMEOUT);
        assert!(client.config().https_only());
        assert!(client
            .config()
            .tls_config()
            .unversioned_rustls_crypto_provider()
            .is_some());
        assert!(get("http://example.invalid", 3, FILE_TIMEOUT).is_err());
        let body = Body::builder().reader(io::repeat(0).take(128));
        let mut bytes = Vec::new();
        assert!(receive(Ok(Response::new(body)), &mut bytes, 0, 64).is_err());
        assert_eq!(bytes.len(), 65);
        let short = Body::builder().limit(8).data("abc");
        let error = receive(Ok(Response::new(short)), &mut Vec::new(), 0, 8).unwrap_err();
        assert!(transient(&error));
        let partial = Response::builder()
            .status(206)
            .body(Body::builder().data("abc"))
            .unwrap();
        assert!(receive(Ok(partial), &mut bytes, 0, 3).is_err());
    }

    #[test]
    fn resume_requires_the_exact_requested_range_before_writing() {
        let mut bytes = b"abc".to_vec();
        let partial = |range: &str, data: &str| {
            Response::builder()
                .status(206)
                .header("Content-Range", range)
                .body(Body::builder().data(data))
                .unwrap()
        };
        let exact = "bytes 3-5/6";
        let mut duplicate = partial(exact, "def");
        duplicate
            .headers_mut()
            .append("Content-Range", exact.parse().unwrap());
        for result in [
            Err(ureq::Error::StatusCode(416)),
            Ok(Response::new(Body::builder().data("abcdef"))),
            Ok(Response::builder()
                .status(206)
                .body(Body::builder().data("def"))
                .unwrap()),
            Ok(partial("bytes 2-5/6", "cdef")),
            Ok(partial("bytes 3-4/6", "de")),
            Ok(partial("bytes 3-5/7", "def")),
            Ok(partial(exact, "defg")),
            Ok(duplicate),
        ] {
            assert_eq!(
                receive(result, &mut bytes, 3, 6).unwrap(),
                Transfer::Restart
            );
            assert_eq!(bytes, b"abc");
        }
        assert!(receive(Err(ureq::Error::StatusCode(503)), &mut bytes, 3, 6).is_err());
        assert_eq!(
            receive(Ok(partial(exact, "def")), &mut bytes, 3, 6).unwrap(),
            Transfer::Received
        );
        assert_eq!(bytes, b"abcdef");
    }
}
