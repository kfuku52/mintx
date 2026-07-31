use std::collections::VecDeque;

use crate::{ClosedSyncmerConfig, SeedKey};

/// Position and exact canonical key of a selected k-mer.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct SeedOccurrence {
    pub position: usize,
    pub key: SeedKey,
}

/// Select strand-invariant closed syncmers in linear time.
///
/// Each s-mer is canonicalized before applying a bijective 64-bit permutation.
/// The selector accepts a k-mer when a minimum-scoring s-mer occurs at either
/// closed endpoint.  Equal sequence-derived scores at both/interior positions
/// are all minima; accepting when either endpoint is minimal preserves reverse
/// complement invariance without position-dependent tie breaking.
pub fn closed_syncmer_seeds(seq: &[u8], config: ClosedSyncmerConfig) -> Vec<SeedOccurrence> {
    if config.validate().is_err() || seq.len() < config.k {
        return Vec::new();
    }
    let width = config.k - config.s + 1;
    let mut minima = VecDeque::<(usize, u64)>::with_capacity(width);
    let mut score_ring = vec![None; width];
    let mut invalid = 0_usize;
    let mut output = Vec::new();
    let s_mask = mintx_kmer::bit_mask(config.s);
    let k_mask = mintx_kmer::bit_mask(config.k);
    let mut s_forward = 0_u128;
    let mut s_reverse = 0_u128;
    let mut k_forward = 0_u128;
    let mut k_reverse = 0_u128;
    let mut valid = 0_usize;

    for (base_index, &raw_base) in seq.iter().enumerate() {
        if let Some(base) = mintx_kmer::encode_base(raw_base) {
            s_forward = ((s_forward << 2) | base as u128) & s_mask;
            s_reverse = (s_reverse >> 2) | (((base ^ 3) as u128) << (2 * (config.s - 1)));
            k_forward = ((k_forward << 2) | base as u128) & k_mask;
            k_reverse = (k_reverse >> 2) | (((base ^ 3) as u128) << (2 * (config.k - 1)));
            valid = valid.saturating_add(1);
        } else {
            s_forward = 0;
            s_reverse = 0;
            k_forward = 0;
            k_reverse = 0;
            valid = 0;
        }
        if base_index + 1 < config.s {
            continue;
        }

        let position = base_index + 1 - config.s;
        let score = (valid >= config.s).then(|| permute64(s_forward.min(s_reverse) as u64));
        let slot = position % width;
        if position >= width {
            let expired = position - width;
            if score_ring[slot].is_none() {
                invalid -= 1;
            }
            if minima
                .front()
                .is_some_and(|&(candidate, _)| candidate == expired)
            {
                minima.pop_front();
            }
        }
        score_ring[slot] = score;
        match score {
            Some(score) => {
                // Retain equal minima so expiry never makes selection depend on
                // an arbitrary left/right tie rule.
                while minima.back().is_some_and(|&(_, value)| value > score) {
                    minima.pop_back();
                }
                minima.push_back((position, score));
            }
            None => invalid += 1,
        }
        if position + 1 < width || invalid != 0 {
            continue;
        }

        let start = position + 1 - width;
        let left = score_ring[start % width].unwrap();
        let right = score.unwrap();
        let minimum = minima.front().map(|value| value.1).unwrap();
        if left != minimum && right != minimum {
            continue;
        }
        output.push(SeedOccurrence {
            position: start,
            key: SeedKey::exact(k_forward.min(k_reverse)),
        });
    }
    output
}

/// SplitMix64's finalizer is a permutation of u64, so unlike an ordinary hash
/// it introduces no score collisions between distinct canonical s-mers.
fn permute64(mut value: u64) -> u64 {
    // The odd Weyl offset prevents the all-A submer (encoded as zero) from
    // being a fixed minimum while preserving bijectivity.
    value = value.wrapping_add(0x9e37_79b9_7f4a_7c15);
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn closed_endpoints_are_selected() {
        let config = ClosedSyncmerConfig { k: 7, s: 3 };
        let seq = b"ACGTTGCAACGT";
        let selected = closed_syncmer_seeds(seq, config);
        assert!(!selected.is_empty());
        assert!(selected
            .iter()
            .all(|seed| seed.position + config.k <= seq.len()));
    }

    #[test]
    fn ambiguity_breaks_every_overlapping_seed() {
        let config = ClosedSyncmerConfig { k: 5, s: 2 };
        let selected = closed_syncmer_seeds(b"AACNAAA", config);
        assert!(selected.is_empty());
    }

    #[test]
    fn selection_and_keys_are_reverse_complement_invariant() {
        let config = ClosedSyncmerConfig { k: 11, s: 5 };
        // Property-style sweep over deterministic pseudo-random sequences.
        let mut state = 7_u64;
        for len in 11..80 {
            let mut seq = Vec::with_capacity(len);
            for _ in 0..len {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1);
                seq.push(b"ACGT"[((state >> 62) & 3) as usize]);
            }
            let reverse = mintx_kmer::reverse_complement_sequence(&seq);
            let mut forward = closed_syncmer_seeds(&seq, config)
                .into_iter()
                .map(|seed| (seed.position, seed.key))
                .collect::<Vec<_>>();
            let mut backward = closed_syncmer_seeds(&reverse, config)
                .into_iter()
                .map(|seed| (len - config.k - seed.position, seed.key))
                .collect::<Vec<_>>();
            forward.sort_unstable();
            backward.sort_unstable();
            assert_eq!(forward, backward);
        }
    }

    #[test]
    fn streaming_selector_matches_naive_definition() {
        let mut state = 29_u64;
        for config in [
            ClosedSyncmerConfig { k: 3, s: 1 },
            ClosedSyncmerConfig { k: 7, s: 3 },
            ClosedSyncmerConfig { k: 15, s: 6 },
        ] {
            for len in config.k..80 {
                let sequence = (0..len)
                    .map(|_| {
                        state = state
                            .wrapping_mul(2_862_933_555_777_941_757)
                            .wrapping_add(3_037_000_493);
                        if state.is_multiple_of(19) {
                            b'N'
                        } else {
                            b"ACGT"[((state >> 61) & 3) as usize]
                        }
                    })
                    .collect::<Vec<_>>();
                assert_eq!(
                    closed_syncmer_seeds(&sequence, config),
                    naive_seeds(&sequence, config)
                );
            }
        }
    }

    fn naive_seeds(seq: &[u8], config: ClosedSyncmerConfig) -> Vec<SeedOccurrence> {
        let mut output = Vec::new();
        for position in 0..=seq.len() - config.k {
            let window = &seq[position..position + config.k];
            let Some(bits) = mintx_kmer::encode_kmer(window) else {
                continue;
            };
            let scores = window
                .windows(config.s)
                .map(|submer| {
                    let bits = mintx_kmer::encode_kmer(submer).unwrap();
                    let canonical = mintx_kmer::canonical_bits(bits, config.s).bits;
                    permute64(canonical as u64)
                })
                .collect::<Vec<_>>();
            let minimum = *scores.iter().min().unwrap();
            if scores[0] == minimum || scores[scores.len() - 1] == minimum {
                output.push(SeedOccurrence {
                    position,
                    key: SeedKey::exact(mintx_kmer::canonical_bits(bits, config.k).bits),
                });
            }
        }
        output
    }
}
