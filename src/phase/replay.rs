//! Reuse complete placement decisions in input order. Each block ends at
//! an eligible fragment. Its digest also covers skipped raw observations.
#[path = "parallel.rs"]
mod parallel;

use super::{anchors::Location, Mapper, PhaseSurvey, Placement, Replay, Sample};
use anyhow::{ensure, Result};
use mintx_io::{reads::Fragment, Record};
use ring::digest::Digest;
use std::mem::size_of;

const BLOCK: usize = 512;
const CACHE_BYTES: usize = 24 << 20;
pub(super) const CHANGED: &str = "raw observations changed during --phased-out replay";

#[derive(Default)]
struct Decisions {
    counts: Vec<u8>,
    hits: Vec<Location>,
}

impl Decisions {
    fn record(
        &mut self,
        replay: &Replay<'_>,
        mapper: &mut Mapper,
        f: &Fragment,
        mut observe: impl FnMut(usize, Placement<'_>),
    ) -> usize {
        let n = mapper.visit(replay.index, replay.records, f, |tx, p| {
            self.hits.push(p.location(tx));
            observe(tx, p);
        });
        self.counts.push(n as u8);
        usize::from(n > 0)
    }

    fn apply(
        &self,
        records: &[Record],
        reads: &[Fragment],
        mapper: &mut Mapper,
        mut observe: impl FnMut(usize, Placement<'_>),
    ) -> Result<usize> {
        ensure!(self.counts.len() == reads.len(), CHANGED);
        let mut hits = self.hits.as_slice();
        let mut placed = 0;
        for (f, &n) in reads.iter().zip(&self.counts) {
            if n != 0 {
                let (current, rest) = hits.split_at(n as usize);
                mapper.revisit(records, f, current, &mut observe)?;
                hits = rest;
                placed += 1;
            }
        }
        Ok(placed)
    }
}

pub(super) struct Cache {
    blocks: Vec<(Digest, Decisions)>,
    remaining: usize,
}

impl Cache {
    pub fn new() -> Self {
        Self {
            blocks: Vec::new(),
            remaining: CACHE_BYTES,
        }
    }

    // Only retain a prefix. Never skip an expensive block and resume at
    // a later ordinal. A failed reservation just ends the cached prefix.
    fn store(&mut self, digest: Digest, decisions: &Decisions) {
        let cost = size_of::<(Digest, Decisions)>()
            + decisions.counts.len()
            + decisions.hits.len() * size_of::<Location>();
        let mut saved = Decisions::default();
        if cost > self.remaining
            || self.blocks.try_reserve(1).is_err()
            || saved
                .counts
                .try_reserve_exact(decisions.counts.len())
                .is_err()
            || saved.hits.try_reserve_exact(decisions.hits.len()).is_err()
        {
            self.remaining = 0;
            return;
        }
        saved.counts.extend_from_slice(&decisions.counts);
        saved.hits.extend_from_slice(&decisions.hits);
        self.blocks.push((digest, saved));
        self.remaining -= cost;
    }
}

pub(super) enum Pass<'a> {
    Pileup(&'a mut Cache),
    Links(&'a Cache),
}

// Only bounded, already-masked bases enter a block. IDs, quality strings
// and the raw reader's possibly oversized buffers stay with the reader.
#[derive(Default)]
struct Batch {
    reads: Vec<Fragment>,
    used: usize,
}

impl Batch {
    fn push(&mut self, f: &Fragment) {
        if self.used == self.reads.len() {
            self.reads.push(Fragment::default());
        }
        let dest = &mut self.reads[self.used];
        dest.left.seq.clone_from(&f.left.seq);
        match &f.right {
            Some(r) => dest.right.get_or_insert_default().seq.clone_from(&r.seq),
            None => dest.right = None,
        }
        self.used += 1;
    }
}

impl Replay<'_> {
    pub(super) fn scan(
        &self,
        survey: Option<&mut PhaseSurvey>,
        mut pass: Pass<'_>,
        mut observe: impl FnMut(usize, Placement<'_>),
    ) -> Result<Sample> {
        if self.records.is_empty() {
            // Still validate, fingerprint and survey the raw prefix.
            return self.read(survey, |_, _| Ok(()));
        }
        // With an explicit RSS budget retain the streaming mapper and
        // its original working set on both passes.
        if let Pass::Pileup(cache) = &mut pass {
            if self.memory.bytes().is_none() && self.threads > 1 {
                let workers = parallel::workers(self.threads);
                if workers > 0 {
                    return self.parallel(survey, cache, observe, workers);
                }
            }
        }
        let mut mapper = Mapper::default();
        let mut placed = 0;
        let mut batch = Batch::default();
        let mut decisions = Decisions::default();
        let mut block = 0;
        let mut sample = self.read(survey, |f, hash| {
            match &mut pass {
                Pass::Pileup(cache) if self.memory.bytes().is_none() && cache.remaining > 0 => {
                    placed += decisions.record(self, &mut mapper, f, &mut observe);
                    if decisions.counts.len() == BLOCK {
                        cache.store(hash.clone().finish(), &decisions);
                        decisions.counts.clear();
                        decisions.hits.clear();
                    }
                }
                Pass::Links(cache) if block < cache.blocks.len() => {
                    batch.push(f);
                    if batch.used == BLOCK {
                        let (digest, saved) = &cache.blocks[block];
                        ensure!(hash.clone().finish().as_ref() == digest.as_ref(), CHANGED);
                        placed +=
                            saved.apply(self.records, &batch.reads, &mut mapper, &mut observe)?;
                        block += 1;
                        batch.used = 0;
                    }
                }
                _ => {
                    let n = mapper.visit(self.index, self.records, f, &mut observe);
                    placed += usize::from(n > 0);
                }
            }
            Ok(())
        })?;
        if let Pass::Links(cache) = pass {
            ensure!(block == cache.blocks.len(), CHANGED);
        }
        sample.placed = placed;
        Ok(sample)
    }
}

#[cfg(test)]
#[path = "replay_tests.rs"]
mod tests;
