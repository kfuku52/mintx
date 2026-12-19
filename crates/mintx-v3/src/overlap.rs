//! Overlapping mates describe the same fragment. Merge before counting so a
//! single short insert cannot cast two votes for an otherwise unsupported path.
use mintx_io::Record;

const MIN_OVERLAP: usize = 20;
const WORD_BASES: usize = 16;

#[derive(Default)]
pub(crate) struct Overlap {
    left: Vec<u64>,
    right: Vec<u64>,
}

#[derive(Debug, PartialEq, Eq)]
struct Alignment {
    left: usize,
    right: usize,
    len: usize,
}

// One bit per base within each nibble. AND + popcount counts exact matches
// between two windows, excluding ambiguous bases and padding on either side.
fn windows(seq: &[u8], words: &mut Vec<u64>) {
    words.resize(seq.len(), 0);
    let mut word = 0;
    for (&base, dest) in seq.iter().zip(words.iter_mut()).rev() {
        let nibble = match base {
            b'A' => 1,
            b'C' => 2,
            b'G' => 4,
            b'T' => 8,
            _ => 0,
        };
        word = (word << 4) | nibble;
        *dest = word;
    }
}

impl Overlap {
    fn alignment(&mut self, a: &[u8], b: &[u8]) -> Option<Alignment> {
        if a.len().min(b.len()) < MIN_OVERLAP {
            return None;
        }
        windows(a, &mut self.left);
        windows(b, &mut self.right);
        let mut best = None;
        let mut high = 0;
        let mut second = 0;
        // Both mates are already in fragment orientation. Negative offsets
        // also allow inserts shorter than either read, with flanking adapters.
        let first = MIN_OVERLAP as isize - b.len() as isize;
        for offset in first..=(a.len() - MIN_OVERLAP) as isize {
            let left = offset.max(0) as usize;
            let right = (-offset).max(0) as usize;
            let n = (a.len() - left).min(b.len() - right);
            let mut errors = 0;
            let max_errors = n / 20;
            for j in (0..n).step_by(WORD_BASES) {
                let common = self.left[left + j] & self.right[right + j];
                errors += (n - j).min(WORD_BASES) - common.count_ones() as usize;
                if errors > max_errors {
                    break;
                }
            }
            if errors > max_errors {
                continue;
            }
            let score = n - 6 * errors;
            if score > high {
                second = high;
                high = score;
                best = Some(Alignment {
                    left,
                    right,
                    len: n,
                });
            } else {
                second = second.max(score);
            }
        }
        // A short repeat can produce two equally convincing offsets. Keep
        // the separate read paths in that case.
        if second > 0 && high - second <= 10 {
            return None;
        }
        best
    }

    /// The right mate must be reverse-complemented, including its qualities.
    /// On success the left record holds the insert. On failure neither changes.
    pub(crate) fn merge(&mut self, a: &mut Record, b: &Record) -> bool {
        let Some(Alignment { left, right, len }) = self.alignment(&a.seq, &b.seq) else {
            return false;
        };
        for j in 0..len {
            let x = left + j;
            let y = right + j;
            let q1 = a.phred(x);
            let q2 = b.phred(y);
            // Ties in Phred are frequent on constant-quality inputs. Prefer
            // the observation further from a read boundary in that case.
            let inner1 = x.min(a.seq.len() - 1 - x);
            let inner2 = y.min(b.seq.len() - 1 - y);
            let other = a.seq[x] == b'N' || (b.seq[y] != b'N' && (q2, inner2) > (q1, inner1));
            if other {
                a.seq[x] = b.seq[y];
            }
            if let Some(q) = &mut a.qual {
                q[x] = 33 + if other { q2 } else { q1 };
            }
        }
        // Outer read boundaries delimit the insert. Everything past the
        // opposite boundary is read-through, not a terminal exon.
        a.seq.truncate(left + len);
        a.seq.extend_from_slice(&b.seq[right + len..]);
        if let Some(q) = &mut a.qual {
            q.truncate(left + len);
            if let Some(q2) = &b.qual {
                q.extend_from_slice(&q2[right + len..]);
            } else {
                q.resize(a.seq.len(), 33 + 40);
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(seq: &[u8], phred: u8) -> Record {
        Record {
            id: "fragment".into(),
            seq: seq.to_vec(),
            qual: Some(vec![33 + phred; seq.len()]),
        }
    }

    const INSERT: &[u8] = b"GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACGCATGTCCAGT";

    #[test]
    fn overlap_votes_once_and_respects_mate_quality() {
        let mut a = read(&INSERT[..39], 28);
        let b = read(&INSERT[14..], 35);
        a.seq[18] = b'A';
        assert_ne!(a.seq[18], b.seq[4]);
        assert!(Overlap::default().merge(&mut a, &b));
        assert_eq!(a.seq, INSERT);
        assert_eq!(a.qual.as_ref().unwrap().len(), INSERT.len());
        assert_eq!((a.phred(13), a.phred(14), a.phred(50)), (28, 35, 35));
    }

    #[test]
    fn clips_read_through_on_both_sides_of_short_inserts() {
        let mut a = read(&[INSERT, b"GTCAG"].concat(), 37);
        let b = read(&[b"TTCCAAGT".as_slice(), INSERT].concat(), 34);
        assert!(Overlap::default().merge(&mut a, &b));
        assert_eq!(a.seq, INSERT);
        assert_eq!(a.qual.unwrap(), vec![70; INSERT.len()]);
    }

    #[test]
    fn ambiguous_offsets_and_short_or_unknown_overlaps_do_not_merge() {
        for (a, b) in [
            (vec![b'A'; 45], vec![b'A'; 45]),
            (vec![b'N'; 45], vec![b'N'; 45]),
            (INSERT[..30].to_vec(), INSERT[11..].to_vec()),
        ] {
            let mut left = read(&a, 30);
            let before = left.clone();
            assert!(!Overlap::default().merge(&mut left, &read(&b, 30)));
            assert_eq!(left, before);
        }
    }

    #[test]
    fn packed_matches_equal_scalar_matches_at_every_offset() {
        let mut a = INSERT.to_vec();
        let mut b = INSERT[6..].to_vec();
        a[4] = b'N';
        b[9] = b'N';
        let mut x = Vec::new();
        let mut y = Vec::new();
        windows(&a, &mut x);
        windows(&b, &mut y);
        for (i, &word) in x.iter().enumerate() {
            for (j, &other) in y.iter().enumerate() {
                let exact = a[i..]
                    .iter()
                    .zip(&b[j..])
                    .take(WORD_BASES)
                    .filter(|(l, r)| l == r && **l != b'N')
                    .count();
                assert_eq!((word & other).count_ones() as usize, exact);
            }
        }
    }
}
