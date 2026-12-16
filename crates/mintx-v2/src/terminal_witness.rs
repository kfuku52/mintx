//! Resolve a disagreement between a read ending at the singleton and
//! longer reads. Keep the overhangs linked to their own mate placements.
use super::{Config, EndSide};

// Keep the outer two cycles of a lone spanning read out of the next
// exact overlap. Even a high reported quality can mask a terminal error.
const EDGE_TRIM: usize = 2;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Placement {
    quality: u8,
    span: usize,
}

// A single contiguous 2k match fixes the mate offset. The sampled mate
// screen alone allows separate matches at different offsets in a repeat.
pub(super) fn placement(
    mate: &[u8],
    transcript: &[u8],
    side: EndSide,
    overhang: &[u8],
    quality: &[u8],
    k: usize,
    max_fragment: usize,
) -> Option<Placement> {
    if quality.len() != overhang.len()
        || (quality.len() > 1 && quality.iter().any(|&b| b < 33 + 20))
        || overhang
            .iter()
            .any(|&b| mintx_kmer::encode_base(b).is_none())
    {
        return None;
    }
    let width = 2 * k;
    let start = mate.len().checked_sub(width)? / 2;
    let marker = &mate[start..start + width];
    let inward = match side {
        EndSide::Prefix => mate.len() - start,
        EndSide::Suffix => start + width,
    };
    let offset = overhang.len() + inward;
    let limit = max_fragment.checked_sub(offset)?;
    let len = transcript.len().min(limit.saturating_add(width));
    let region = match side {
        EndSide::Prefix => &transcript[..len],
        EndSide::Suffix => &transcript[transcript.len() - len..],
    };
    let mut hits = region
        .windows(width)
        .enumerate()
        .filter(|(_, window)| window[..8] == marker[..8] && window[8..] == marker[8..]);
    let (pos, _) = hits.next()?;
    if hits.next().is_some() {
        return None;
    }
    let distance = match side {
        EndSide::Prefix => pos,
        EndSide::Suffix => len - width - pos,
    };
    Some(Placement {
        quality: quality.last()?.saturating_sub(33).min(60),
        span: offset + distance,
    })
}

#[derive(Debug, Default, Clone)]
pub(super) struct Evidence {
    reads: Vec<(Placement, Vec<u8>)>,
    rejected: bool,
}

impl Evidence {
    pub(super) fn observe(
        &mut self,
        placement: Option<Placement>,
        mut tail: Vec<u8>,
        side: EndSide,
    ) {
        if self.rejected {
            return;
        }
        if let Some(hit) = placement.filter(|_| self.reads.len() < 3 && !tail.is_empty()) {
            if side == EndSide::Prefix {
                tail.reverse();
            }
            self.reads.push((hit, tail));
        } else {
            self.rejected = true;
            self.reads.clear();
        }
    }

    pub(super) fn resolve(
        &mut self,
        original: u8,
        parent_len: usize,
        config: &Config,
    ) -> Option<Vec<u8>> {
        if self.rejected
            || self.reads.len() < 2
            || config.terminal_extension_min_support != 1
            || config.terminal_extension_dominance > 1.0
        {
            return None;
        }
        self.reads.sort_unstable_by_key(|(_, tail)| tail.len());
        let (stop, old) = self.reads.first()?;
        let (through, tail) = self.reads.last()?;
        if old != &[original]
            || tail[0] == original
            || stop.span == through.span
            || tail.len() <= config.k + EDGE_TRIM
            || tail.len() - 1 > parent_len / 4
        {
            return None;
        }
        if self.reads.len() == 2 {
            // Only one pair continues. Do not break a quality tie.
            if through.quality < 30 || through.quality < stop.quality + 5 {
                return None;
            }
        } else {
            let (other, short) = &self.reads[1];
            // Require independent placements and agreement up to the last
            // base of the shorter witness. Only the longer read spans it.
            if other.span == through.span
                || other.span == stop.span
                || short.len() <= config.k / 3
                || short.len() >= tail.len()
                || !tail.starts_with(&short[..short.len() - 1])
            {
                return None;
            }
        }
        let (_, mut tail) = self.reads.pop()?;
        tail.truncate(tail.len() - EDGE_TRIM);
        Some(tail)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::low_k_thread_test_config;
    use mintx_kmer::reverse_complement_sequence;

    fn config() -> Config {
        let mut config = low_k_thread_test_config(&std::env::temp_dir());
        config.k = 21;
        config.terminal_extension_min_support = 1;
        config.terminal_extension_dominance = 1.0;
        config
    }

    #[test]
    fn central_mate_marker_must_be_unique_and_inside_the_complete_fragment() {
        let transcript = b"ATTGCTGAACCGAACCCTTGGGCTAACCCTTTAAGCCCTGGAGGGCTTGCCACTGGACTTCGAATCTGCCTACGGACTACAAGCGACCGTTTAGGAT";
        let mate = &transcript[10..68];
        let tail = b"ATTACA";
        let q = b"5IIIID";
        let span = 68 + tail.len();
        for flip in [false, true] {
            let orient = |x: &[u8]| {
                if flip {
                    reverse_complement_sequence(x)
                } else {
                    x.to_vec()
                }
            };
            let side = if flip {
                EndSide::Suffix
            } else {
                EndSide::Prefix
            };
            let check = |s: &[u8], qual: &[u8], limit| {
                placement(&orient(mate), &orient(s), side, tail, qual, 21, limit)
            };
            assert_eq!(
                check(transcript, q, span),
                Some(Placement { quality: 35, span })
            );
            assert!(check(transcript, q, span - 1).is_none());
            assert!(check(transcript, b"4IIIID", span).is_none());
            assert!(check(transcript, b"IIIIIID", span).is_none());
            assert!(check(&transcript.repeat(2), q, 500).is_none());
        }
    }

    #[test]
    fn quality_can_resolve_a_single_stop_but_not_a_tie() {
        let mut config = config();
        let seq = b"ATTACGGGCAAAATCATTGTGACG";
        let pair = |q, span, tail: &[u8], config: &Config, parent| {
            let mut e = Evidence::default();
            e.observe(
                Some(Placement {
                    quality: 25,
                    span: 150,
                }),
                vec![b'C'],
                EndSide::Suffix,
            );
            e.observe(
                Some(Placement { quality: q, span }),
                tail.to_vec(),
                EndSide::Suffix,
            );
            e.resolve(b'C', parent, config)
        };
        assert_eq!(pair(30, 151, seq, &config, 92).unwrap(), &seq[..22]);
        assert!(pair(29, 151, seq, &config, 92).is_none());
        assert!(pair(35, 150, seq, &config, 92).is_none());
        assert!(pair(35, 151, seq, &config, 91).is_none());
        assert!(pair(35, 151, &seq[..23], &config, 92).is_none());
        config.terminal_extension_dominance = 1.1;
        assert!(pair(35, 151, seq, &config, 92).is_none());
        config.terminal_extension_dominance = 1.0;
        config.terminal_extension_min_support = 2;
        assert!(pair(35, 151, seq, &config, 92).is_none());
    }

    #[test]
    fn continuing_pairs_must_agree_before_the_shorter_read_stops() {
        let tail = b"ATCTGACACTACGGCAACTTCCAT";
        let check = |other: &[u8], span, extra: bool, side| {
            let mut evidence = Evidence::default();
            for (s, n) in [
                (tail.as_slice(), 231),
                (b"C".as_slice(), 152),
                (other, span),
            ] {
                let mut v = s.to_vec();
                if side == EndSide::Prefix {
                    v.reverse();
                }
                evidence.observe(
                    Some(Placement {
                        quality: 30,
                        span: n,
                    }),
                    v,
                    side,
                );
            }
            if extra {
                evidence.observe(None, vec![], side);
            }
            evidence.resolve(b'C', 128, &config())
        };
        for side in [EndSide::Prefix, EndSide::Suffix] {
            assert_eq!(check(b"ATCTGACT", 173, false, side).unwrap(), &tail[..22]);
            assert!(check(b"ATGTGACT", 173, false, side).is_none());
            assert!(check(b"ATCTGAC", 173, false, side).is_none());
            assert!(check(b"ATCTGACT", 152, false, side).is_none());
            assert!(check(tail, 173, false, side).is_none());
            assert!(check(b"ATCTGACT", 173, true, side).is_none());
        }
    }
}
