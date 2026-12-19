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
    let mut seeds = Vec::new();
    for_each_closed_syncmer(seq, config, |seed, _| seeds.push(seed));
    seeds
}

/// Visit the same seeds as [`closed_syncmer_seeds`] in sequence order, including
/// the strand needed to connect consecutive seeds in a bidirected graph.
/// The second argument is true if the forward word is canonical (including
/// palindromes). An invalid configuration yields no seeds.
#[inline]
pub fn for_each_closed_syncmer(
    seq: &[u8],
    config: ClosedSyncmerConfig,
    mut visit: impl FnMut(SeedOccurrence, bool),
) {
    if seq.len() < config.k || config.validate().is_err() {
        return;
    }
    let offset = config.k - config.s;
    let s_mask = mintx_kmer::bit_mask(config.s);
    let k_mask = mintx_kmer::bit_mask(config.k);
    let mut forward = 0_u128;
    let mut reverse = 0_u128;
    let mut valid = 0;

    // At most k - s + 1 submers are live. Keep equal scores in order so
    // a minimum at the left endpoint is always at the front. The newly
    // appended score suffices to test the other endpoint, even on a tie.
    const CAPACITY: usize = mintx_kmer::MAX_K.next_power_of_two();
    let mut minima = [(0_usize, 0_u64); CAPACITY];
    let (mut head, mut tail) = (0, 0);
    for (i, &raw) in seq.iter().enumerate() {
        let Some(base) = mintx_kmer::encode_base(raw) else {
            valid = 0;
            head = 0;
            tail = 0;
            continue;
        };
        valid += 1;
        forward = ((forward << 2) | u128::from(base)) & k_mask;
        reverse = (reverse >> 2) | (u128::from(base ^ 3) << (2 * (config.k - 1)));
        if valid < config.s {
            continue;
        }
        // The most recent s bases are at opposite ends of the rolling words.
        let submer = (forward & s_mask).min(reverse >> (2 * offset));
        let score = permute64(submer as u64);
        if head != tail && i - minima[head % CAPACITY].0 > offset {
            head += 1;
        }
        while head != tail && minima[(tail - 1) % CAPACITY].1 > score {
            tail -= 1;
        }
        minima[tail % CAPACITY] = (i, score);
        tail += 1;
        if valid >= config.k {
            let (oldest, minimum) = minima[head % CAPACITY];
            if i - oldest == offset || score == minimum {
                visit(
                    SeedOccurrence {
                        position: i + 1 - config.k,
                        key: SeedKey::exact(forward.min(reverse)),
                    },
                    forward <= reverse,
                );
            }
        }
    }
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

    #[test]
    fn oriented_stream_matches_exact_windows_after_wrap_and_ambiguity() {
        let mut seq = b"ACGT".repeat(48);
        seq.extend_from_slice(b"NttttAAAAuUcCgG");
        seq.extend_from_slice(&[b'G'; 192]);
        let mut state = 101_u64;
        for i in 0..400 {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            seq.push(if i % 113 == 0 {
                b'N'
            } else {
                b"ACGT"[(state >> 62) as usize]
            });
        }
        for (k, s) in [(4, 1), (25, 17), (31, 23), (33, 32), (63, 1), (63, 32)] {
            let config = ClosedSyncmerConfig { k, s };
            let mut observed = Vec::new();
            for_each_closed_syncmer(&seq, config, |seed, forward| {
                let window = &seq[seed.position..seed.position + k];
                let bits = mintx_kmer::encode_kmer(window).unwrap();
                assert_eq!(forward, mintx_kmer::canonical_bits(bits, k).forward);
                observed.push(seed);
            });
            assert_eq!(observed, naive_seeds(&seq, config));
        }
    }

    #[test]
    fn callback_skips_invalid_and_short_inputs() {
        for (k, s) in [(0, 0), (3, 0), (4, 4), (64, 1), (51, 33), (7, 3)] {
            let config = ClosedSyncmerConfig { k, s };
            let seq = vec![b'A'; if k == 7 { 6 } else { 80 }];
            for_each_closed_syncmer(&seq, config, |_, _| panic!("unexpected seed"));
            assert!(closed_syncmer_seeds(&seq, config).is_empty());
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
