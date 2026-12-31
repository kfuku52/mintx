//! Workers retain the selected positions and terminal bases, so the ordered
//! graph builder can consume a batch without receiving the original reads.
use mintx_kmer::{
    encode_base, for_each_closed_syncmer, for_each_packed_closed_syncmer, ClosedSyncmerConfig,
    SeedOccurrence,
};

use super::STEP;

#[derive(Default)]
#[cfg_attr(test, derive(Debug, PartialEq))]
pub(crate) struct Prepared {
    pub(super) seeds: Vec<Seed>,
    pub(super) reads: Vec<Read>,
}

#[cfg_attr(test, derive(Debug, PartialEq))]
pub(super) struct Read {
    pub end: usize,
    pub prefix: u16,
    pub suffix: u16,
    pub last: bool,
}

#[cfg_attr(test, derive(Debug, PartialEq))]
pub(super) struct Seed {
    pub position: usize,
    oriented: u64,
}

impl Seed {
    // At k <= 31 the high bit is free for orientation.
    const REVERSE: u64 = 1 << 63;

    // Resolution consumes the canonical key in place. The edge writer
    // needs only the oriented ID and the original full-width position.
    pub fn resolve(&mut self, base: super::Handle) {
        self.oriented = u64::from(base.0) | self.strand() as u64;
    }

    pub fn handle(&self) -> super::Handle {
        super::Handle(self.oriented as u32)
    }

    pub fn key(&self) -> u64 {
        self.oriented & !Self::REVERSE
    }

    pub fn strand(&self) -> usize {
        (self.oriented >> 63) as usize
    }
}

impl Prepared {
    pub fn push(&mut self, seq: &[u8], k: usize, last: bool) {
        let start = self.seeds.len();
        let config = ClosedSyncmerConfig { k, s: k - STEP };
        for_each_closed_syncmer(seq, config, |s, f| self.seed(s, f));
        self.finish(seq, k, last, start);
    }

    pub fn push_packed(&mut self, bytes: &[u8], seq: &[u8], k: usize, last: bool) {
        const _: () = assert!(STEP == 8);
        let start = self.seeds.len();
        for_each_packed_closed_syncmer(bytes, seq.len(), k, |s, f| self.seed(s, f));
        self.finish(seq, k, last, start);
    }

    fn seed(&mut self, seed: SeedOccurrence, forward: bool) {
        self.seeds.push(Seed {
            position: seed.position,
            oriented: seed.key.bits() as u64 | if forward { 0 } else { Seed::REVERSE },
        });
    }

    fn finish(&mut self, seq: &[u8], k: usize, last: bool, start: usize) {
        let end = self.seeds.len();
        let (prefix, suffix) = if start == end {
            (1, 1)
        } else {
            let first = self.seeds[start].position;
            let last = self.seeds[end - 1].position;
            (tail(&seq[..first], true), tail(&seq[last + k..], false))
        };
        self.reads.push(Read {
            end,
            prefix,
            suffix,
            last,
        });
    }
}

fn tail(seq: &[u8], reverse: bool) -> u16 {
    let mut bases = 1_u16;
    for i in 0..seq.len().min(STEP - 1) {
        let idx = if reverse { seq.len() - 1 - i } else { i };
        let Some(code) = encode_base(seq[idx]) else {
            break;
        };
        let oriented = if reverse { code ^ 3 } else { code };
        bases = (bases << 2) | u16::from(oriented);
    }
    bases
}
