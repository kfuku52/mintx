//! Retain one batch between counting 19-mers and correcting reads. The input
//! reader has already normalized case and replaced U with T. Keep any read
//! with ambiguous bases verbatim, including the positions of all gaps.

use mintx_kmer::{decode_base, encode_base};

struct Read {
    len: usize,
    last: bool,
    packed: bool,
}

#[derive(Default)]
pub(super) struct Stored {
    bases: Vec<u8>,
    reads: Vec<Read>,
}

impl Stored {
    pub(super) fn push(&mut self, seq: &[u8], last: bool) {
        let start = self.bases.len();
        let packed = pack(seq, &mut self.bases).is_some();
        if !packed {
            self.bases.truncate(start);
            self.bases.extend_from_slice(seq);
        }
        self.reads.push(Read {
            len: seq.len(),
            last,
            packed,
        });
    }

    /// The spectrum pass and the correction pass see the same bases. Edits
    /// only affect the scratch buffer, reused across reads in this batch.
    pub(super) fn visit(&self, mut observe: impl FnMut(&mut [u8], bool)) {
        let mut seq = Vec::new();
        let mut rest = self.bases.as_slice();
        for &Read { len, last, packed } in &self.reads {
            let bytes = if packed { len.div_ceil(4) } else { len };
            let (head, tail) = rest.split_at(bytes);
            rest = tail;
            seq.clear();
            if packed {
                seq.reserve(bytes * 4);
                for &x in head {
                    seq.extend_from_slice(&[
                        decode_base(x),
                        decode_base(x >> 2),
                        decode_base(x >> 4),
                        decode_base(x >> 6),
                    ]);
                }
                seq.truncate(len);
            } else {
                seq.extend_from_slice(head);
            }
            observe(&mut seq, last);
        }
    }
}

/// Append four bases per byte, with the first base in the low bits. The
/// caller discards any partially encoded prefix on failure.
fn pack(seq: &[u8], dst: &mut Vec<u8>) -> Option<()> {
    dst.reserve(seq.len().div_ceil(4));
    let (blocks, tail) = seq.as_chunks::<4>();
    for &[a, b, c, d] in blocks {
        dst.push(
            encode_base(a)? | encode_base(b)? << 2 | encode_base(c)? << 4 | encode_base(d)? << 6,
        );
    }
    if !tail.is_empty() {
        let mut value = 0;
        for (i, &b) in tail.iter().enumerate() {
            value |= encode_base(b)? << (i * 2);
        }
        dst.push(value);
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_four_base_word_uses_one_byte_and_round_trips() {
        let mut batch = Stored::default();
        let mut reads = Vec::new();
        for &a in b"ACGT" {
            for &b in b"ACGT" {
                for &c in b"ACGT" {
                    for &d in b"ACGT" {
                        let seq = [a, b, c, d];
                        batch.push(&seq, true);
                        reads.push(seq);
                    }
                }
            }
        }
        assert_eq!(batch.bases.len(), 256);
        let mut expected = reads.into_iter();
        batch.visit(|seq, last| {
            assert!(last);
            assert_eq!(seq, expected.next().unwrap());
        });
        assert!(expected.next().is_none());
    }

    #[test]
    fn preserves_partial_bytes_ambiguous_reads_and_fragment_boundaries() {
        let mut batch = Stored::default();
        let mut reads = Vec::new();
        for n in 0..=13 {
            let seq = &b"TGCATGCATGCAT"[..n];
            batch.push(seq, false);
            reads.push((seq.to_vec(), false));
            let mut raw = seq.to_vec();
            raw.push(b'N');
            if n % 4 == 3 {
                raw.extend_from_slice(b"AGRY");
            }
            batch.push(&raw, true);
            reads.push((raw, true));
        }
        for _ in 0..2 {
            let mut expected = reads.iter();
            batch.visit(|seq, last| {
                let (bases, end) = expected.next().unwrap();
                assert_eq!(seq, bases.as_slice());
                assert_eq!(last, *end);
                seq.fill(b'T');
            });
            assert!(expected.next().is_none());
        }
    }
}
