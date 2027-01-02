//! Short-read preprocessing in sequenced orientation, before core mate handling.
use crate::{
    reads::{Fragment, Reads},
    Record,
};
use anyhow::{ensure, Result};
use std::collections::VecDeque;

pub const ADAPTER: &[u8] = b"AGATCGGAAGAGC";
pub const NEXTERA: &[u8] = b"CTGTCTCTTATAC";

pub fn adapter(seq: &[u8]) -> Option<usize> {
    let mut i = 0;
    // Test 16 possible starts together (16 + 10 - 1 bytes). Both
    // motifs have TC at 3..5 and equal bytes at 1/5 and 7/8.
    // A positive block still needs the exact, ordered overlap check.
    while let Some(block) = seq[i..].first_chunk::<25>() {
        let mut any = false;
        for j in 0..16 {
            any |= (block[j + 3] == b'T')
                & (block[j + 4] == b'C')
                & (block[j + 1] == block[j + 5])
                & (block[j + 7] == block[j + 8]);
        }
        if any {
            if let Some(offset) = adapter_block(&seq[i..]) {
                return Some(i + offset);
            }
        }
        i += 16;
    }
    adapter_block(&seq[i..]).map(|p| p + i)
}

fn adapter_block(seq: &[u8]) -> Option<usize> {
    // Compare a fixed-width seed before checking the variable 10–13
    // base overlap. Most positions fail on the first machine word.
    seq.windows(10).take(16).enumerate().find_map(|(i, seed)| {
        let word = u64::from_le_bytes(seed[..8].try_into().unwrap());
        if word != u64::from_le_bytes(*b"AGATCGGA") && word != u64::from_le_bytes(*b"CTGTCTCT") {
            return None;
        }
        let tail = &seq[i..(i + 13).min(seq.len())];
        (ADAPTER.starts_with(tail) || NEXTERA.starts_with(tail)).then_some(i)
    })
}

fn poly_g(seq: &[u8]) -> usize {
    let n = seq.iter().rev().take_while(|&&b| b == b'G').count();
    if n >= 10 {
        n
    } else {
        0
    }
}

pub fn poor(q: &[u8]) -> bool {
    q.len() >= 4 && q[q.len() - 4..].iter().map(|&v| u16::from(v)).sum::<u16>() < 4 * (33 + 20)
}

pub fn valid_phred(q: &[u8]) -> bool {
    q.iter().fold(true, |ok, &v| ok & (33..=126).contains(&v))
}

/// Validate even scores that will later be discarded or ignored.
pub fn check_qualities(read: &Record, required: bool) -> Result<()> {
    if let Some(q) = &read.qual {
        ensure!(
            !q.is_empty() && valid_phred(q),
            "invalid Phred+33 qualities for {}",
            read.id
        );
    } else {
        ensure!(!required, "missing per-base qualities for read {}", read.id);
    }
    Ok(())
}

/// Quality evidence in a bounded prefix, excluding unscored reads.
#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub enum Scores {
    #[default]
    Missing,
    LiteLike,
    PerBase,
}

fn flat(q: &[u8]) -> bool {
    matches!(q.first(), Some(36 | 63)) && q.iter().all(|&v| v == q[0])
}

impl Scores {
    /// A prefix with no scores (e.g. BAM) cannot vouch for later flat
    /// Q3/Q30 scores. A Lite-like prefix masks the entire pass.
    pub fn mask(self, read: &mut Record) {
        if self == Self::LiteLike
            || (self == Self::Missing && read.qual.as_deref().is_some_and(flat))
        {
            read.qual = None;
        }
    }
}

/// Probe only fragments already admitted by this pass's raw budget. Missing
/// scores give no evidence either for or against synthetic Q3/Q30 scores.
pub fn probe(reads: &mut Reads, required: bool) -> Result<(VecDeque<Fragment>, Scores)> {
    probe_with(|f| reads.next_fragment_into(f), required)
}

/// Use a producer's admission rules and accounting for every prefix fragment.
pub fn probe_with(
    mut next: impl FnMut(&mut Fragment) -> Result<bool>,
    required: bool,
) -> Result<(VecDeque<Fragment>, Scores)> {
    let mut prefix = VecDeque::new();
    let mut scores = Scores::Missing;
    let mut bases = 0;
    while prefix.len() < 1024 && bases < 1_000_000 {
        let mut f = Fragment::default();
        if !next(&mut f)? {
            break;
        }
        for r in std::iter::once(&f.left).chain(&f.right) {
            check_qualities(r, required)?;
            bases += r.seq.len();
            if let Some(q) = &r.qual {
                if scores != Scores::PerBase {
                    scores = if flat(q) {
                        Scores::LiteLike
                    } else {
                        Scores::PerBase
                    };
                }
            }
        }
        prefix.push_back(f);
    }
    Ok((prefix, scores))
}

const MIN_LEN: usize = 15;

/// The legacy quality-only operation also uses this window and floor.
pub fn trim_quality_tail(read: &mut Record) -> usize {
    let Some(q) = &mut read.qual else { return 0 };
    let mut end = q.len();
    while end > MIN_LEN && poor(&q[..end]) {
        end -= 1;
    }
    let removed = q.len() - end;
    q.truncate(end);
    read.seq.truncate(end);
    removed
}

/// Reuse the pre-trim observations collected for sample QC.
#[derive(Clone, Copy, Default)]
pub struct Ends {
    pub adapter: Option<usize>,
    pub poly_g: usize,
}

#[derive(Default)]
pub struct Clipped {
    pub adapter: usize,
    pub poly_g: usize,
    pub quality: usize,
}

impl Ends {
    pub fn measure(seq: &[u8]) -> Self {
        Self {
            adapter: adapter(seq),
            poly_g: poly_g(seq),
        }
    }

    fn clip(&self, read: &mut Record) -> Clipped {
        let end = self.adapter.unwrap_or(read.seq.len());
        let adapter = read.seq.len() - end;
        let poly_g = if adapter == 0 {
            self.poly_g
        } else {
            poly_g(&read.seq[..end])
        };
        read.seq.truncate(end - poly_g);
        if let Some(q) = &mut read.qual {
            q.truncate(read.seq.len());
        }
        Clipped {
            adapter,
            poly_g,
            quality: trim_quality_tail(read),
        }
    }
}

/// Visit both mates even when the first is too short. Only a complete
/// passing fragment may enter the graph or the placement index.
pub fn prepare(
    f: &mut Fragment,
    enabled: bool,
    mut observe: impl FnMut(usize, &Record, Ends),
    mut count: impl FnMut(Clipped),
) -> bool {
    let mut keep = true;
    for (i, read) in std::iter::once(&mut f.left).chain(&mut f.right).enumerate() {
        let ends = Ends::measure(&read.seq);
        observe(i, read, ends);
        if enabled {
            count(ends.clip(read));
            keep &= read.seq.len() >= MIN_LEN;
        }
    }
    keep
}
