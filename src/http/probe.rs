//! Sample the first file of a library. Do not save or reuse these bytes.
use std::{
    io::{self, Read},
    time::{Duration, Instant},
};

use anyhow::{ensure, Context, Result};

use super::{agent, checked, request, single, Mode, Range, Reply};

const SAMPLE: u64 = 64 << 10;
const TIMEOUT: Duration = Duration::from_secs(3);

#[derive(Debug)]
pub(crate) struct Sample {
    pub latency: Duration,
    pub transfer: Duration,
    pub bytes: u64,
    pub total: u64,
    pub tag: Option<String>,
}

fn probe_size(reply: &Reply, size: Option<u64>) -> Result<u64> {
    // Reject ignored ranges before reading the body, including body-only helpers.
    ensure!(
        reply.status() == 206,
        "range probe returned {}",
        reply.status()
    );
    single(reply.headers(), "content-range")?
        .and_then(|s| s.rsplit_once('/'))
        .and_then(|(_, s)| s.parse::<u64>().ok())
        .filter(|&n| n > 0 && size.is_none_or(|size| size == n))
        .context("invalid probe size")
}

pub(crate) fn probe(url: &str, size: Option<u64>, measure: bool) -> Result<Sample> {
    // With just one provider, a saved first mate only needs its identity
    // checked. Never request the rest of that file to confirm its ETag.
    let limit = if measure {
        SAMPLE.min(size.unwrap_or(SAMPLE))
    } else {
        1
    };
    let mut range = Range {
        start: 0,
        end: limit - 1,
        total: 0,
        tag: None,
    };
    let client = agent(TIMEOUT);
    let start = Instant::now();
    let mut reply = request(&client, url, Some(range), limit, TIMEOUT, Mode::Lookup)?;
    let total = probe_size(&reply, size).or_else(|e| {
        reply.body_mut().check_local()?;
        Err(e)
    })?;
    range.total = total;
    let bytes = limit.min(total);
    range.end = bytes - 1;
    // Content-Range describes the whole file, but Content-Length and the
    // read cap apply to the sample alone. Read one extra byte to detect excess.
    let response = checked(reply, Some(range), size, limit)?.context("range ignored")?;
    let mut body = response.body;
    body.read_exact(&mut [0])?;
    let first = Instant::now();
    let n = io::copy(&mut body.by_ref().take(bytes), &mut io::sink())?;
    if n == bytes {
        body.check_local()?;
    }
    ensure!(n + 1 == bytes, "incorrect probe length");
    Ok(Sample {
        latency: first.duration_since(start),
        transfer: first.elapsed(),
        bytes,
        total,
        tag: response.tag,
    })
}
