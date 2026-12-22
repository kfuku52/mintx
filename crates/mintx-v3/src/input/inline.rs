//! Detect an inline sample barcode left on a demultiplexed single-end
//! FASTQ. A common start alone can also be a real sequence motif.
use std::collections::HashMap;

use mintx_io::Record;
use mintx_kmer::encode_base;

use super::Fragment;

pub(super) const SAMPLE: usize = 8192;
const CONTEXT: usize = 19;
const MIN_INSERT: usize = 32;

#[derive(Default)]
pub(super) struct InlineTag {
    prefix: Vec<u8>,
    pub clipped: u64,
}

impl InlineTag {
    pub fn detect(sample: &[Fragment]) -> Option<Self> {
        if sample.len() != SAMPLE {
            return None;
        }
        let first = &sample[0].left.seq;
        let mut len = first.len().min(13);
        for f in sample {
            let r = &f.left;
            if f.right.is_some() || r.qual.is_none() || r.seq.len() < MIN_INSERT + 4 {
                return None;
            }
            while first[..len] != r.seq[..len] {
                if len <= 4 {
                    return None;
                }
                len -= 1;
            }
        }
        let prefix = &first[..len];
        if !(4..=12).contains(&len)
            || prefix.iter().any(|&b| encode_base(b).is_none())
            || prefix.iter().all(|&b| b == prefix[0])
            || sample.iter().any(|f| f.left.seq.len() < len + MIN_INSERT)
        {
            return None;
        }

        // Count each distinct insert start once. If it occurs inside
        // other inserts with contradictory preceding bases, discard that
        // context. A real fixed motif should agree with the upstream base.
        let mut starts = HashMap::new();
        for f in sample {
            let key = &f.left.seq[len..len + CONTEXT];
            if key.iter().all(|&b| encode_base(b).is_some()) {
                starts.insert(key, 0u8);
            }
        }
        if starts.len() < SAMPLE / 2 {
            return None;
        }
        for f in sample {
            for window in f.left.seq[len..].windows(CONTEXT + 1) {
                if let Some(base) = starts.get_mut(&window[1..]) {
                    if encode_base(window[0]).is_none() {
                        *base = b'N';
                    } else if *base == 0 {
                        *base = window[0];
                    } else if *base != window[0] {
                        *base = b'N';
                    }
                }
            }
        }
        let (mut total, mut conflicts) = (0, 0);
        for &base in starts.values() {
            if base != 0 && base != b'N' {
                total += 1;
                conflicts += usize::from(base != prefix[len - 1]);
            }
        }
        (total >= 128 && conflicts * 2 > total).then(|| Self {
            prefix: prefix.to_vec(),
            clipped: 0,
        })
    }

    pub fn clip(&mut self, read: &mut Record) {
        if self.prefix.is_empty() {
            return;
        }
        let len = self.prefix.len();
        // Stop at a library boundary. Sporadic matches in a concatenated
        // untagged library must not lose the first bases of their inserts.
        if read.qual.is_none() || !read.seq.starts_with(&self.prefix) {
            self.prefix.clear();
            return;
        }
        if read.seq.len() >= len + MIN_INSERT {
            read.seq.drain(..len);
            read.qual.as_mut().unwrap().drain(..len);
            self.clipped += len as u64;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // For each insert, also observe a read starting one base earlier.
    fn library(upstream: u8) -> Vec<Fragment> {
        let mut state = 17u64;
        let mut reads = Vec::new();
        for _ in 0..SAMPLE / 2 {
            let body: Vec<u8> = (0..36)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGT"[(state >> 62) as usize]
                })
                .collect();
            for insert in [body.clone(), [&[upstream], &body[..35]].concat()] {
                reads.push(Fragment {
                    left: Record {
                        id: String::new(),
                        seq: [b"AGTC".as_slice(), &insert].concat(),
                        qual: Some([b"!!!!".as_slice(), &[b'I'; 36]].concat()),
                    },
                    right: None,
                });
            }
        }
        reads
    }

    #[test]
    fn an_enriched_start_needs_independent_evidence_against_the_last_base() {
        let matching = library(b'C');
        assert!(InlineTag::detect(&matching).is_none());
        let mut reads = library(b'A');
        assert!(InlineTag::detect(&reads[..SAMPLE - 1]).is_none());
        assert!(InlineTag::detect(&reads).is_some());
        reads[0].left.seq[0] = b'C';
        assert!(InlineTag::detect(&reads).is_none());
        reads[0].left.seq[0] = b'A';
        reads[0].left.qual = None;
        assert!(InlineTag::detect(&reads).is_none());
        for f in &mut reads {
            f.left.seq[0] = b'R';
            f.left.qual = Some(vec![b'I'; 40]);
        }
        assert!(InlineTag::detect(&reads).is_none());
        assert!(InlineTag::detect(&library(b'Y')).is_none());
    }

    #[test]
    fn preserves_qualities_short_inserts_and_the_next_library() {
        let mut reads = library(b'G');
        let mut tag = InlineTag::detect(&reads).unwrap();
        let read = &mut reads[0].left;
        let insert = read.seq[4..].to_vec();
        tag.clip(read);
        assert_eq!(read.seq, insert);
        assert_eq!(read.qual.as_deref(), Some([b'I'; 36].as_slice()));
        let short = &mut reads[1].left;
        short.seq.truncate(35);
        short.qual.as_mut().unwrap().truncate(35);
        tag.clip(short);
        assert_eq!(short.seq.len(), 35);
        reads[2].left.seq[0] = b'T';
        tag.clip(&mut reads[2].left);
        tag.clip(&mut reads[3].left);
        assert_eq!(reads[3].left.seq.len(), 40);
        assert_eq!(tag.clipped, 4);
    }
}
