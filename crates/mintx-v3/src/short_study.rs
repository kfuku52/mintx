//! Bench experiment for paired cDNA with a residual template-switching tag.
//! Infer one end word from diverse starts. Clip after mate consensus so the
//! tag cannot seed a graph walk or contribute to the correction spectrum.
use std::collections::{HashMap, HashSet};

use mintx_io::reads::Fragment;
use mintx_kmer::reverse_complement_sequence;

const WIDTH: usize = 16;
const OFFSET: usize = 8;
const CONTEXT: usize = 12;
const SAMPLE: usize = 4096;
type Word = [u8; WIDTH];

pub(crate) struct Tag {
    prefix: Word,
    suffix: Vec<u8>,
}

fn starts(seq: &[u8]) -> impl Iterator<Item = &[u8]> {
    seq.windows(WIDTH).take(OFFSET + 1)
}

impl Tag {
    pub(crate) fn detect(sample: &[Fragment]) -> Option<Self> {
        // Count at most once per fragment. A shift into the terminal G run
        // must not become a second nomination of the same tag.
        let sample = sample.get(..SAMPLE)?;
        let mut counts = HashMap::<Word, usize>::new();
        for pair in sample {
            let mut seen = Vec::new();
            for read in [&pair.left, pair.right.as_ref()?] {
                for w in starts(&read.seq) {
                    if w.ends_with(b"GGG")
                        && w[WIDTH - 4] != b'G'
                        && b"ACGT".iter().all(|b| w.contains(b))
                        && w.iter().all(|b| b"ACGT".contains(b))
                        && !seen.contains(&w)
                    {
                        *counts.entry(w.try_into().unwrap()).or_default() += 1;
                        seen.push(w);
                    }
                }
            }
        }
        let (&prefix, &count) = counts.iter().max_by_key(|(_, n)| **n)?;
        if count < SAMPLE / 64 || counts.iter().any(|(w, &n)| *w != prefix && 2 * n > count) {
            return None;
        }

        // A highly expressed transcript can also recur near the read start.
        // Require diverse inserts on each mate and few internal occurrences.
        let mut contexts = [HashSet::new(), HashSet::new()];
        let mut internal = 0;
        for pair in sample {
            for (i, read) in [&pair.left, pair.right.as_ref()?].into_iter().enumerate() {
                let seq = &read.seq;
                if let Some(pos) = starts(seq).position(|w| w == prefix) {
                    let end = pos + WIDTH;
                    if let Some(next) = seq.get(end..end + CONTEXT) {
                        if next.iter().all(|b| b"ACGT".contains(b)) {
                            contexts[i].insert(next);
                        }
                    }
                }
                internal += usize::from(seq.windows(WIDTH).skip(OFFSET + 1).any(|w| w == prefix));
            }
        }
        if contexts.iter().any(|set| set.len() < 16) || 8 * internal > count {
            return None;
        }
        Some(Self {
            prefix,
            suffix: reverse_complement_sequence(&prefix),
        })
    }

    pub(crate) fn clip_range(&self, seq: &[u8]) -> std::ops::Range<usize> {
        // Mates have already been oriented. Never cut an internal occurrence
        // or leave a fragment shorter than the largest graph k.
        let left = starts(seq)
            .position(|w| w == self.prefix)
            .map_or(0, |i| i + WIDTH);
        let right = seq
            .windows(WIDTH)
            .rev()
            .take(OFFSET + 1)
            .position(|w| w == self.suffix)
            .map_or(0, |i| i + WIDTH);
        if seq.len() < left + right + 31 {
            return 0..seq.len();
        }
        left..seq.len() - right
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    impl Tag {
        fn clip<'a>(&self, seq: &'a [u8]) -> &'a [u8] {
            &seq[self.clip_range(seq)]
        }
    }

    const TAG: &[u8] = b"TCTGCATAACAGTGGG";

    fn reads(distinct: usize) -> Vec<Fragment> {
        let mut sample = Vec::new();
        for i in 0..SAMPLE {
            let mut f = Fragment::default();
            if i < 128 {
                f.left.seq.extend_from_slice(TAG);
            }
            for j in 0..40 {
                f.left
                    .seq
                    .push(b"ACGT"[((i % distinct) >> (2 * (j % 4))) & 3]);
            }
            f.right = Some(f.left.clone());
            sample.push(f);
        }
        sample
    }

    #[test]
    fn diverse_paired_ends_enable_strand_symmetric_clipping() {
        let tag = Tag::detect(&reads(64)).unwrap();
        let insert = b"CGTACTCTATCTTTGTATGTAAGCGGCACTTCTCTCG";
        let input = [b"TC", TAG, insert, &tag.suffix, b"A"].concat();
        assert_eq!(tag.clip(&input), insert);
        assert_eq!(
            tag.clip(&reverse_complement_sequence(&input)),
            reverse_complement_sequence(insert)
        );
        let internal = [&insert[..], TAG, insert].concat();
        assert_eq!(tag.clip(&internal), internal);
        let short = [TAG, &insert[..30]].concat();
        assert_eq!(tag.clip(&short), short);
    }

    #[test]
    fn no_detection_for_pileups_singles_or_one_sided_support() {
        assert!(Tag::detect(&reads(8)).is_none());
        let mut sample = reads(64);
        assert!(Tag::detect(&sample[1..]).is_none());
        sample[0].right = None;
        assert!(Tag::detect(&sample).is_none());
        for f in &mut sample {
            f.right = Some(Default::default());
        }
        assert!(Tag::detect(&sample).is_none());
    }

    #[test]
    fn reject_competition_and_internal_repeat() {
        let mut sample = reads(64);
        for f in &mut sample[128..256] {
            f.left.seq.splice(..0, b"ACGTATGCACATAGGG".iter().copied());
        }
        assert!(Tag::detect(&sample).is_none());
        let mut sample = reads(64);
        for f in &mut sample[128..256] {
            f.left.seq.extend_from_slice(TAG);
        }
        assert!(Tag::detect(&sample).is_none());
    }
}
