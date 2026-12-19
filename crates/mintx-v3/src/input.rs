use std::path::Path;

use anyhow::{ensure, Context, Result};
use mintx_io::{normalized_pair_id, Reader, Record};

use crate::graph::{Builder, Fragments, Graph};
use crate::overlap::Overlap;

#[derive(Default)]
pub(crate) struct InputStats {
    pub records: u64,
    pub bases: u64,
    pub merged: u64,
}

struct Fragment {
    left: Record,
    right: Option<Record>,
}

struct Input {
    left: Reader,
    right: Option<Reader>,
    index: u64,
}

impl Input {
    fn next(&mut self) -> Result<Option<Fragment>> {
        let left = self.left.next_record()?;
        let right = match &mut self.right {
            None => None,
            Some(reader) => {
                let mate = reader.next_record()?;
                ensure!(
                    left.is_some() == mate.is_some(),
                    "mate files have different record counts at pair {}",
                    self.index + 1
                );
                mate
            }
        };
        let Some(left) = left else { return Ok(None) };
        self.index += 1;
        if let Some(b) = &right {
            ensure!(
                normalized_pair_id(&left.id) == normalized_pair_id(&b.id),
                "mate ID mismatch at pair {}: {} and {}",
                self.index,
                left.id,
                b.id
            );
        }
        Ok(Some(Fragment { left, right }))
    }
}

fn automatic_k(sample: &[Fragment]) -> usize {
    let mut lengths = sample.iter().map(|f| f.left.seq.len()).collect::<Vec<_>>();
    let middle = lengths.len() / 2;
    let median = *lengths.select_nth_unstable(middle).1;
    ((median / 4) | 1).clamp(15, 31)
}

// Terminal poly(A) and reverse-strand poly(T) runs connect otherwise unrelated
// molecules. Keep a short anchor at the start of a tail. Leave internal runs
// untouched, including those spanning the interior of a long fragment.
fn trim_tail(seq: &[u8]) -> &[u8] {
    const RUN: usize = 13;
    const FLANK: usize = 16;
    let mut start = 0;
    let mut end = seq.len();
    for (i, window) in seq.windows(RUN).enumerate() {
        if i + RUN + FLANK >= seq.len() && window == [b'A'; RUN] {
            end = i + 3;
            break;
        }
        if i <= FLANK && window == [b'T'; RUN] {
            start = i + RUN - 3;
        }
    }
    &seq[start..end]
}

pub(crate) fn load(
    left: &Path,
    right: Option<&Path>,
    requested_k: usize,
) -> Result<(Graph, Fragments, InputStats)> {
    let mut input = Input {
        left: Reader::from_path(left)?,
        right: right.map(Reader::from_path).transpose()?,
        index: 0,
    };
    let mut sample = Vec::new();
    for _ in 0..256 {
        let Some(fragment) = input.next()? else { break };
        sample.push(fragment);
        if requested_k != 0 {
            break;
        }
    }
    ensure!(!sample.is_empty(), "input contains no reads");
    let k = if requested_k == 0 {
        automatic_k(&sample)
    } else {
        requested_k
    };
    let mut builder = Builder::new(k);
    let mut stats = InputStats::default();
    let mut overlap = Overlap::default();
    let mut sample = sample.into_iter();
    loop {
        let fragment = if let Some(first) = sample.next() {
            first
        } else {
            let Some(next) = input.next().context("reading RNA fragments")? else {
                break;
            };
            next
        };
        let Fragment {
            mut left,
            mut right,
        } = fragment;
        stats.records += 1;
        stats.bases += left.seq.len() as u64;
        if let Some(b) = &mut right {
            stats.records += 1;
            stats.bases += b.seq.len() as u64;
            b.reverse_complement_in_place();
            if overlap.merge(&mut left, b) {
                stats.merged += 1;
                right = None;
            }
        }
        builder.add_read(trim_tail(&left.seq))?;
        if let Some(b) = right {
            builder.add_read(trim_tail(&b.seq))?;
        }
        builder.fragments.finish_fragment();
    }
    let (graph, fragments) = builder.finish();
    Ok((graph, fragments, stats))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn poly_a_clipping_respects_the_fragment_orientation_and_interior() {
        assert_eq!(trim_tail(b"TTTTTTTTTTTTTAGCCGT"), b"TTTAGCCGT");
        assert_eq!(trim_tail(b"AGCCGTAAAAAAAAAAAAAC"), b"AGCCGTAAA");
        let inside = b"CTGACCAACAAAAAAAAAAAAACCTTGTTAACTCCTTTTGATAA";
        assert_eq!(trim_tail(inside), inside);
    }
}
