//! Opt-in, raw-read-supported substitutions in a standalone copy of the
//! completed short-read catalog. Never change the graph or primary paths.
mod anchors;
mod evidence;
mod protect;
mod replay;
mod solve;

use crate::profile::{self, PhaseSurvey, Run};
use anchors::{Index, Mapper, Placement};
use anyhow::{ensure, Context, Result};
use evidence::Policy;
use mintx_io::{
    reads::{Fragment, ReadLimit},
    Reader, Record,
};
use mintx_v3::MemoryLimit;
use replay::{Cache, Pass};
use std::{
    io::Write,
    path::{Path, PathBuf},
};

const MAX_FRAGMENTS: usize = 2_000_000;
const MAX_BASES: usize = 300_000_000;
const MAX_RECORDS: usize = 131_072;
const MAX_CATALOG: usize = 24_000_000;
const MAX_RECORD: usize = 262_144;
const MAX_SITES: usize = 524_288;

#[derive(clap::Args, Debug, Default)]
#[command(next_help_heading = "Experimental short-read phasing")]
pub(crate) struct PhaseArgs {
    /// Write a standalone, locally phased FASTA[.gz] alongside the unchanged primary catalog. Keep outside sample directories.
    #[arg(long, value_name = "FASTA")]
    pub phased_out: Option<PathBuf>,
}

impl PhaseArgs {
    pub fn check(&self, short: bool, long: bool, memory: MemoryLimit) -> Result<()> {
        if let Some(path) = &self.phased_out {
            ensure!(
                short && !long,
                "--phased-out requires short reads alone (SE or inward-facing PE)"
            );
            ensure!(path != Path::new("-"), "--phased-out requires a file path");
            ensure!(
                memory.bytes().is_none_or(|b| b >= 64 << 20),
                "--phased-out needs --max-memory of at least 64 MiB for the raw profile and anchor tables"
            );
            memory.check("starting --phased-out")?;
        }
        Ok(())
    }
}

fn catalog(path: &Path, memory: MemoryLimit) -> Result<Vec<Record>> {
    let mut reader = Reader::from_path(path)?;
    let mut records = Vec::new();
    let mut bases = 0;
    while let Some(record) = reader.next_record()? {
        ensure!(
            record.id == format!("tx{}", records.len() + 1) && record.qual.is_none(),
            "unexpected --phased-out primary catalog record"
        );
        bases += record.seq.len();
        ensure!(
            records.len() < MAX_RECORDS && bases <= MAX_CATALOG && record.seq.len() <= MAX_RECORD,
            "--phased-out supports at most {MAX_RECORDS} records, {MAX_CATALOG} bases \
             and {MAX_RECORD} bases per record"
        );
        records.push(record);
        if records.len().is_multiple_of(128) {
            memory.check("loading --phased-out catalog")?;
        }
    }
    Ok(records)
}

#[derive(Default, Debug, PartialEq, Eq)]
struct Sample {
    fragments: usize,
    bases: usize,
    capped: bool,
    oversized: usize,
    adapters: usize,
    placed: usize,
    fingerprint: [u8; 32],
}

struct Replay<'a> {
    records: &'a [Record],
    index: &'a Index,
    runs: &'a [Run<'a>],
    threads: usize,
    limit: Option<ReadLimit>,
    memory: MemoryLimit,
}

impl Replay<'_> {
    fn read(
        &self,
        mut survey: Option<&mut PhaseSurvey>,
        mut visit: impl FnMut(&Fragment, &ring::digest::Context) -> Result<()>,
    ) -> Result<Sample> {
        let mut sample = Sample::default();
        let mut fragment = Fragment::default();
        let mut hash = ring::digest::Context::new(&ring::digest::SHA256);
        'runs: for run in self.runs {
            let mut input = run.open(self.limit)?;
            while input.next(&mut fragment)? {
                if sample.fragments.is_multiple_of(512) {
                    self.memory
                        .check("replaying raw fragments for --phased-out")?;
                }
                let reads = std::iter::once(&fragment.left).chain(&fragment.right);
                let n = reads.clone().map(|r| r.seq.len()).sum::<usize>();
                if n > MAX_BASES - sample.bases {
                    sample.capped = true;
                    break 'runs;
                }
                sample.bases += n;
                sample.fragments += 1;
                let mut oversized = false;
                let mut adapter = false;
                hash.update(&[u8::from(fragment.right.is_some())]);
                for r in reads {
                    hash.update(&(r.seq.len() as u64).to_le_bytes());
                    hash.update(&r.seq);
                    hash.update(&[u8::from(r.qual.is_some())]);
                    if let Some(q) = &r.qual {
                        hash.update(q);
                    }
                    oversized |= r.seq.len() > profile::MAX_READ;
                    if !oversized {
                        adapter |= crate::sample::adapter(&r.seq).is_some();
                    }
                }
                let handled = match &mut survey {
                    Some(s) => s.observe(&mut fragment, n)?,
                    None => false,
                };
                if !handled && !oversized {
                    profile::mask(&mut fragment)?;
                }
                if oversized {
                    sample.oversized += 1;
                } else if adapter {
                    sample.adapters += 1;
                } else {
                    visit(&fragment, &hash)?;
                }
                if sample.fragments == MAX_FRAGMENTS || sample.bases == MAX_BASES {
                    sample.capped = true;
                    break 'runs;
                }
            }
        }
        self.memory.check("finishing --phased-out replay")?;
        sample.fingerprint.copy_from_slice(hash.finish().as_ref());
        Ok(sample)
    }
}

pub(crate) fn derive(
    runs: &[Run<'_>],
    fasta: &Path,
    limit: Option<ReadLimit>,
    memory: MemoryLimit,
    threads: usize,
    reuse: Option<profile::Signals>,
) -> Result<Vec<u8>> {
    let mut records = catalog(fasta, memory)?;
    let index = Index::build(&records, memory)?;
    let replay = Replay {
        records: &records,
        index: &index,
        runs,
        threads,
        limit,
        memory,
    };
    let mut counts = Vec::new();
    let mut allocated = 0;
    for r in &records {
        counts.push(vec![[0; 4]; r.seq.len()]);
        allocated += r.seq.len();
        if allocated >= 1 << 19 || counts.len().is_multiple_of(64) {
            memory.check("allocating --phased-out pileup")?;
            allocated = 0;
        }
    }
    memory.check("starting --phased-out pileup")?;
    let mut cache = Cache::new();
    let mut pileup = |survey: Option<&mut PhaseSurvey>| {
        replay
            .scan(survey, Pass::Pileup(&mut cache), |tx, p| {
                p.pileup(&mut counts[tx])
            })
            .context("collecting --phased-out site evidence")
    };
    let (sample, raw) = match reuse {
        Some(signals) => (pileup(None)?, signals),
        None => {
            let mut survey = PhaseSurvey::default();
            (pileup(Some(&mut survey))?, survey.finish()?)
        }
    };
    let policy = Policy::from_raw(&raw);
    let mut markers = Vec::new();
    let mut candidates = 0;
    for (tx, rows) in counts.into_iter().enumerate() {
        let sites = evidence::sites(
            &records[tx].seq,
            &rows,
            &index.repeated[tx],
            policy,
            MAX_SITES - candidates,
            memory,
        )?;
        candidates += sites.len();
        markers.push(sites);
        if tx.is_multiple_of(64) {
            memory.check("selecting --phased-out sites")?;
        }
    }
    if candidates > 0 {
        let verify = replay
            .scan(None, Pass::Links(&cache), |tx, p| {
                evidence::observe(&records[tx].seq, &mut markers[tx], p)
            })
            .context("collecting --phased-out links")?;
        ensure!(sample == verify, replay::CHANGED);
    }
    drop(cache);
    drop(index);
    evidence::mark_unique(&mut markers, memory)?;
    let mut stats = solve::Stats::default();
    let plans = markers
        .into_iter()
        .map(|s| solve::propose(&s, policy, &mut stats))
        .collect();
    let (changed, substitutions, vetoed) = protect::apply(&mut records, plans, &mut stats, memory)?;
    let mut out = Vec::new();
    let count = records.len();
    for record in records {
        writeln!(out, ">{}.phased len={}", record.id, record.seq.len())?;
        for chunk in record.seq.chunks(80) {
            out.write_all(chunk)?;
            out.push(b'\n');
        }
    }
    memory.check("preparing --phased-out FASTA")?;
    let value = |x: Option<f64>| x.map_or_else(|| "unknown".to_string(), |v| format!("{v:.6}"));
    eprintln!(
        "mintx phase: fragments={} bases={} capped={} oversized={} adapters={} placed={} \
         raw_pi={} error_proxy={} biallelic={} replicated_snps={} prefix_eligible={} \
         unflagged_min={} min_starts={} candidates={candidates} \
         eligible_sites={} eligible_links={} contradicted={} repaired={} vetoed={vetoed} \
         records={count} changed={changed} substitutions={substitutions}",
        sample.fragments,
        sample.bases,
        sample.capped,
        sample.oversized,
        sample.adapters,
        sample.placed,
        value(raw.pi),
        value(raw.error),
        raw.biallelic,
        raw.replicated,
        raw.fragments,
        raw.unflagged_min,
        policy.starts,
        stats.eligible,
        stats.links,
        stats.contradicted,
        stats.repaired
    );
    Ok(out)
}

#[cfg(test)]
mod tests;
