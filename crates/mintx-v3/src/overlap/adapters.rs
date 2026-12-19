//! Inserts shorter than both reads expose the library's two adapter
//! prefixes. Keep them in fragment orientation throughout.
use super::Alignment;

const PREFIX: usize = 20;
const MIN_WITNESSES: usize = 16;

#[derive(Clone, Copy, Eq, Ord, PartialEq, PartialOrd)]
pub(super) struct Adapters {
    left: [u8; PREFIX],
    right_rc: [u8; PREFIX],
}

impl Adapters {
    pub(super) fn from_overhangs(left: &[u8], right_rc: &[u8], hit: &Alignment) -> Option<Self> {
        Some(Self {
            left: *left[hit.left + hit.len..].first_chunk()?,
            right_rc: *right_rc[..hit.right].last_chunk()?,
        })
    }

    /// Demand a strict majority of all paired overhangs, including noisy
    /// ones. Different insert lengths help exclude a recurring transcript
    /// or many copies of a single short fragment.
    pub(super) fn infer(observations: &mut [(Self, usize)]) -> Option<(Self, usize)> {
        if observations.len() < MIN_WITNESSES {
            return None;
        }
        observations.sort_unstable();
        let group = observations
            .chunk_by(|a, b| a.0 == b.0)
            .find(|g| g.len() >= MIN_WITNESSES && 2 * g.len() > observations.len())?;
        if group.chunk_by(|a, b| a.1 == b.1).count() < 4 {
            return None;
        }
        let pair = group[0].0;
        for seq in [&pair.left, &pair.right_rc] {
            if !seq.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T'))
                || seq.windows(2).filter(|w| w[0] != w[1]).count() < PREFIX / 3
            {
                return None;
            }
        }
        Some((pair, group.len()))
    }

    /// One intact adapter can bound both reads, even when the other
    /// mate is too noisy to align. Look from each insert end inwards.
    pub(super) fn insert_length(&self, left: &[u8], right_rc: &[u8]) -> Option<usize> {
        let a = left.windows(PREFIX).position(|w| w == self.left);
        let b = right_rc
            .windows(PREFIX)
            .rev()
            .position(|w| w == self.right_rc);
        a.into_iter().chain(b).min()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const PAIR: Adapters = Adapters {
        left: *b"ATCCTGGCACTACGCGTCTA",
        right_rc: *b"AACGATAAGCATGGCCCTAC",
    };

    #[test]
    fn require_repeated_paired_overhangs_at_different_offsets() {
        let mut observed: Vec<_> = (0..16).map(|i| (PAIR, 40 + i % 4)).collect();
        assert!(Adapters::infer(&mut observed[..15]).is_none());
        assert_eq!(Adapters::infer(&mut observed).unwrap().1, 16);
        let mut other = PAIR;
        other.right_rc[0] = b'T';
        observed.extend((40..56).map(|len| (other, len)));
        assert!(Adapters::infer(&mut observed).is_none());
        observed.push((PAIR, 44));
        assert!(Adapters::infer(&mut observed) == Some((PAIR, 17)));
        let mut duplicates = [(PAIR, 93); 100];
        assert!(Adapters::infer(&mut duplicates).is_none());
    }

    #[test]
    fn ambiguous_or_homopolymer_overhangs_cannot_be_adapters() {
        let mut ambiguous = PAIR;
        ambiguous.left[5] = b'N';
        let mut poly = PAIR;
        poly.right_rc.fill(b'A');
        for pair in [ambiguous, poly] {
            let mut observed: Vec<_> = (30..50).map(|len| (pair, len)).collect();
            assert!(Adapters::infer(&mut observed).is_none());
        }
    }

    #[test]
    fn exact_prefix_on_either_mate_limits_both_from_their_outer_ends() {
        let left = b"CAGATCCTGGCACTACGCGTCTATT";
        let right = b"CAACGATAAGCATGGCCCTACCCCTA";
        assert_eq!(PAIR.insert_length(left, b""), Some(3));
        assert_eq!(PAIR.insert_length(b"", right), Some(5));
        assert_eq!(PAIR.insert_length(left, right), Some(3));
        assert_eq!(PAIR.insert_length(&left[4..], &right[2..]), None);
    }
}
