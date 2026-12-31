use std::ops::{BitAnd, BitOr, Shl, Shr};
use std::sync::OnceLock;

use anyhow::{bail, Result};

/// Configuration of the strand-invariant closed-syncmer selector.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct ClosedSyncmerConfig {
    /// Length of the exact canonical seed used to connect graph vertices.
    pub k: usize,
    /// Length of the canonical submer used to select closed syncmers.
    pub s: usize,
}

impl Default for ClosedSyncmerConfig {
    fn default() -> Self {
        Self { k: 31, s: 15 }
    }
}

impl ClosedSyncmerConfig {
    pub fn validate(self) -> Result<()> {
        crate::validate_k(self.k)?;
        if self.s == 0 || self.s >= self.k {
            bail!(
                "closed-syncmer s must be between 1 and k-1, got s={} and k={}",
                self.s,
                self.k
            );
        }
        if self.s > 32 {
            bail!(
                "closed-syncmer s must be at most 32 for collision-free submer scoring, got {}",
                self.s
            );
        }
        Ok(())
    }
}

/// An exact canonical 2-bit k-mer key, never a hash-only identity.
#[derive(Debug, Clone, Copy, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct SeedKey(u128);

impl SeedKey {
    /// Canonicalize a forward-or-reverse exact 2-bit k-mer.
    pub fn from_bits(bits: u128, k: usize) -> Result<Self> {
        crate::validate_k(k)?;
        if bits & !crate::bit_mask(k) != 0 {
            bail!("seed key contains bits outside k={k}");
        }
        Ok(Self(crate::canonical_bits(bits, k).bits))
    }

    pub fn bits(self) -> u128 {
        self.0
    }

    pub(crate) fn exact(bits: u128) -> Self {
        Self(bits)
    }
}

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
    let callback = |seed, forward| {
        visit(seed, forward);
        false
    };
    // Specialize complete scans only. Early exits in quantification keep
    // the same compact path for all configurations.
    match (config.k, config.s) {
        (11, 3) => scan_short(seq, &TRIMERS, callback),
        (13, 5) => scan_short(seq, &PENTAMERS, callback),
        _ => visit_closed_syncmers_until(seq, config, callback),
    }
}

/// Visit the same ordered seeds as [`for_each_closed_syncmer`], stopping
/// immediately after the first callback that returns true.
#[inline]
pub fn visit_closed_syncmers_until(
    seq: &[u8],
    config: ClosedSyncmerConfig,
    visit: impl FnMut(SeedOccurrence, bool) -> bool,
) {
    if seq.len() < config.k || config.validate().is_err() {
        return;
    }
    let s_mask = crate::bit_mask(config.s);
    let k_mask = crate::bit_mask(config.k);
    if config.k <= 32 {
        // Keep the block width constant for graph preparation (s = k - 8)
        // and quantification (k = 25, s = 11).
        match config.k - config.s {
            8 => scan::<_, 8>(seq, config, s_mask as u64, k_mask as u64, rank, visit),
            14 => scan::<_, 14>(seq, config, s_mask as u64, k_mask as u64, rank, visit),
            _ => scan::<_, 32>(seq, config, s_mask as u64, k_mask as u64, rank, visit),
        }
    } else {
        scan::<_, { crate::MAX_K }>(seq, config, s_mask, k_mask, rank, visit);
    }
}

#[inline]
fn rank<W: Ord + Into<u128>>(forward: W, reverse: W) -> u64 {
    permute64(forward.min(reverse).into() as u64)
}

// The two shortest long-read configurations have only 4^s possible
// submers. Store scores by forward word, including the reverse-complement
// comparison, and share the same ordered selector and tie handling.
static TRIMERS: OnceLock<[u64; 64]> = OnceLock::new();
static PENTAMERS: OnceLock<[u64; 1024]> = OnceLock::new();

#[inline]
fn scan_short<const N: usize>(
    seq: &[u8],
    table: &OnceLock<[u64; N]>,
    visit: impl FnMut(SeedOccurrence, bool) -> bool,
) {
    let s = N.ilog(4) as usize;
    let k = s + 8;
    let scores = table.get_or_init(|| {
        std::array::from_fn(|i| permute64(crate::canonical_bits(i as u128, s).bits as u64))
    });
    scan::<_, 8>(
        seq,
        ClosedSyncmerConfig { k, s },
        (N - 1) as u64,
        crate::bit_mask(k) as u64,
        |word, _| scores[word as usize],
        visit,
    );
}

#[inline]
fn scan<W, const SLOTS: usize>(
    seq: &[u8],
    config: ClosedSyncmerConfig,
    s_mask: W,
    k_mask: W,
    score: impl Fn(W, W) -> u64,
    mut visit: impl FnMut(SeedOccurrence, bool) -> bool,
) where
    W: Copy
        + Ord
        + From<u8>
        + TryFrom<u128, Error: std::fmt::Debug>
        + Into<u128>
        + BitAnd<Output = W>
        + BitOr<Output = W>
        + Shl<usize, Output = W>
        + Shr<usize, Output = W>,
{
    let offset = config.k - config.s;
    let mut scores = [0_u64; SLOTS];
    let mut suffix = [0_u64; SLOTS];
    let mut bases = seq.iter().enumerate();
    'run: while bases.len() >= config.k {
        // A run needs k valid calls before it can yield a seed. Pack
        // the first k - 1 once, then read all the initial submers from
        // that word and its reverse complement.
        let head = &seq[seq.len() - bases.len()..][..config.k - 1];
        let (blocks, tail) = head.as_chunks::<4>();
        let mut forward = W::from(0);
        let mut codes = 0;
        for block in blocks {
            let [a, b, c, d] = block.map(|base| crate::encode_base(base).unwrap_or(u8::MAX));
            codes |= a | b | c | d;
            forward = (forward << 8) | W::from(a << 6 | b << 4 | c << 2 | d);
        }
        for &base in tail {
            let x = crate::encode_base(base).unwrap_or(u8::MAX);
            codes |= x;
            forward = (forward << 2) | W::from(x);
        }
        if codes > 3 {
            // No full k-mer can end in this prefix. Resume just after
            // the last invalid call and keep any valid suffix.
            let last = head
                .iter()
                .rposition(|&b| crate::encode_base(b).is_none())
                .unwrap();
            bases.nth(last);
            continue;
        }
        bases.nth(head.len() - 1);
        // Use k here so the missing base occupies the low two bits.
        // The first rolling update shifts those out.
        let mut reverse = W::try_from(crate::reverse_complement_bits(forward.into(), config.k))
            .expect("the selected word width holds k bases");
        for (j, slot) in scores.iter_mut().enumerate() {
            if j == offset {
                break;
            }
            let f = (forward >> (2 * (offset - 1 - j))) & s_mask;
            let r = (reverse >> (2 * (j + 1))) & s_mask;
            *slot = score(f, r);
        }

        let mut words = bases
            .by_ref()
            .map_while(|(i, &raw)| {
                let base = crate::encode_base(raw)?;
                forward = (forward << 2) | W::from(base);
                reverse = (reverse >> 2) | (W::from(base ^ 3) << (2 * (config.k - 1)));
                Some((i, forward, reverse))
            })
            .map(|(i, f, r)| {
                // The newest s bases are at opposite ends of the rolling words.
                (i, f, r, score(f & s_mask, r >> (2 * offset)))
            });

        // The endpoints share an index in adjacent blocks. Compare them
        // with the previous block's suffix and the current block's prefix.
        loop {
            let mut minimum = u64::MAX;
            for x in (0..offset).rev() {
                minimum = minimum.min(scores[x]);
                suffix[x] = minimum;
            }
            let mut prefix = u64::MAX;
            // Three consecutive equal scores indicate a repeat. Keep the
            // direct callback loop for dense, predictable runs of ties.
            if SLOTS == 8 && (scores[0] != scores[1] || scores[1] != scores[2]) {
                // Graph and long-read scans see many unpredictable endpoint
                // decisions. Collect a block's winners before visiting them.
                let mut keys = [(W::from(0), W::from(0)); 8];
                let mut selected = 0u32;
                let mut start = 0;
                let mut ended = false;
                for j in 0..8 {
                    let Some((i, f, r, score)) = words.next() else {
                        ended = true;
                        break;
                    };
                    start = i + 1 - config.k - j;
                    keys[j] = (f & k_mask, r);
                    let winner = scores[j].min(score) <= suffix[j].min(prefix);
                    selected |= u32::from(winner) << j;
                    prefix = prefix.min(score);
                    scores[j] = score;
                }
                while selected != 0 {
                    let j = selected.trailing_zeros() as usize;
                    let (f, r) = keys[j];
                    if visit(
                        SeedOccurrence {
                            position: start + j,
                            key: SeedKey::exact(f.min(r).into()),
                        },
                        f <= r,
                    ) {
                        return;
                    }
                    selected &= selected - 1;
                }
                if ended {
                    continue 'run;
                }
                continue;
            }
            for j in 0..offset {
                let Some((i, forward, reverse, score)) = words.next() else {
                    continue 'run;
                };
                let selected = scores[j].min(score) <= suffix[j].min(prefix);
                prefix = prefix.min(score);
                scores[j] = score;
                if !selected {
                    continue;
                }
                let forward = forward & k_mask;
                if visit(
                    SeedOccurrence {
                        position: i + 1 - config.k,
                        key: SeedKey::exact(forward.min(reverse).into()),
                    },
                    forward <= reverse,
                ) {
                    return;
                }
            }
        }
    }
}

/// Visit the same seeds and orientations as [`for_each_closed_syncmer`] for
/// `s = k - 8` on an unambiguous sequence packed four bases per byte. Base
/// `i` occupies bits `2*(i%4)..2*(i%4)+2` of byte `i/4` in [`crate::encode_base`]
/// order. Bases beyond `len` are ignored. Out-of-range k (outside 9..=32)
/// or insufficient input yields no seeds.
pub fn for_each_packed_closed_syncmer(
    bytes: &[u8],
    len: usize,
    k: usize,
    mut visit: impl FnMut(SeedOccurrence, bool),
) {
    if !(9..=32).contains(&k) || len < k || bytes.len() < len.div_ceil(4) {
        return;
    }
    let count = len - k + 1;
    let mask = crate::bit_mask(k) as u64;
    let sub = mask >> 16;
    // Right-align the first k bases of each strand once per block.
    // All eight submers can then use shifts independent of k.
    let pair = |offset: usize| {
        let rest = &bytes[offset..];
        let raw = if let Some(word) = rest.first_chunk::<8>() {
            u64::from_le_bytes(*word)
        } else if let Some(last) = bytes.last_chunk::<8>() {
            // A block starts at least nine bases before the end of
            // the read, so even its second word has at least one byte.
            u64::from_le_bytes(*last) >> (8 * (8 - rest.len()))
        } else {
            let mut tail = [0; 8];
            tail[..rest.len()].copy_from_slice(rest);
            u64::from_le_bytes(tail)
        };
        const EVEN: u64 = 0x5555_5555_5555_5555;
        let x = raw.reverse_bits();
        let forward = ((x & EVEN) << 1) | ((x >> 1) & EVEN);
        (forward >> (64 - 2 * k), !raw)
    };
    let scores = |(f, r): (u64, u64)| -> [u64; 8] {
        let mut values = [0; 8];
        for (j, v) in values.iter_mut().enumerate() {
            let a = (f >> (16 - 2 * j)) & sub;
            let b = (r >> (2 * j)) & sub;
            *v = permute64(a.min(b));
        }
        values
    };
    let mut first = pair(0);
    let mut prev = scores(first);
    for start in (0..count).step_by(8) {
        let next = pair(start / 4 + 2);
        let new = scores(next);
        // Window j includes prev[j..] and new[..=j]. Ties at either
        // endpoint win, including in runs of identical submers.
        let mut suffix = prev;
        for j in (0..7).rev() {
            suffix[j] = suffix[j].min(suffix[j + 1]);
        }
        let mut prefix = u64::MAX;
        let mut selected = 0u32;
        for j in 0..8 {
            let winner = prev[j].min(new[j]) <= prefix.min(suffix[j]);
            selected |= u32::from(winner) << j;
            prefix = prefix.min(new[j]);
        }
        // Only reconstruct complete winning k-mers. The two words
        // agree on the k - 8 bases they have in common.
        if count - start < 8 {
            selected &= (1u32 << (count - start)) - 1;
        }
        while selected != 0 {
            let j = selected.trailing_zeros() as usize;
            let bits = 2 * j;
            let f = ((first.0 << bits) | (next.0 >> (16 - bits))) & mask;
            let r = ((first.1 >> bits) | (next.1 << (16 - bits))) & mask;
            visit(
                SeedOccurrence {
                    position: start + j,
                    key: SeedKey::exact(u128::from(f.min(r))),
                },
                f <= r,
            );
            selected &= selected - 1;
        }
        first = next;
        prev = new;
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
            let reverse = crate::reverse_complement_sequence(&seq);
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
    fn short_submer_tables_cover_both_strands_of_every_word() {
        for s in [3, 5] {
            let k = s + 8;
            let config = ClosedSyncmerConfig { k, s };
            let mut seq = Vec::new();
            for word in 0..1 << (2 * s) {
                for i in (0..s).rev() {
                    seq.push(crate::decode_base(((word >> (2 * i)) & 3) as u8));
                }
            }
            assert_eq!(
                closed_syncmer_seeds(&seq, config),
                naive_seeds(&seq, config)
            );
            let scores: &[u64] = if s == 3 {
                TRIMERS.get().unwrap()
            } else {
                PENTAMERS.get().unwrap()
            };
            assert_eq!(scores.len(), 1 << (2 * s));
            for (word, &value) in scores.iter().enumerate() {
                let bits = word as u128;
                assert_eq!(value, rank(bits, crate::reverse_complement_bits(bits, s)));
            }
        }
    }

    #[test]
    fn every_block_width_matches_naive_windows_across_an_ambiguity() {
        let mut sequence = b"ATGCAGACCGTTATTA".repeat(16);
        sequence[109] = b'N';
        sequence[184..207].fill(b'G');
        for k in [3, 17, 31, 32, 33, 63] {
            for s in 1..=32.min(k - 1) {
                let config = ClosedSyncmerConfig { k, s };
                assert_eq!(
                    closed_syncmer_seeds(&sequence, config),
                    naive_seeds(&sequence, config),
                    "k={k}, s={s}"
                );
            }
        }
    }

    #[test]
    fn restarts_during_warmup_and_partial_blocks_match_naive_windows() {
        let run = b"acGUAATcGTTGTaCg".repeat(12);
        for (k, s) in [
            // No complete four-base group, then each possible tail size.
            (3, 1),
            (4, 2),
            (5, 1),
            (6, 3),
            (7, 2),
            (8, 4),
            (9, 1),
            (11, 3),
            (13, 5),
            (15, 1),
            (25, 11),
            (25, 17),
            (31, 23),
            (32, 24),
            (33, 32),
            (63, 1),
            (63, 32),
        ] {
            let config = ClosedSyncmerConfig { k, s };
            let mut seq = Vec::new();
            // End a run after every possible partial s-mer, initial block,
            // and position in each of the next two blocks.
            for len in 0..=k + 2 * (k - s) {
                seq.push([b'N', 0xff, b'n', 0][len % 4]);
                seq.extend_from_slice(&run[..len]);
            }
            seq.extend_from_slice(b"NN");
            seq.extend_from_slice(&b"Au".repeat(k));

            let expected = naive_seeds(&seq, config);
            assert!(!expected.is_empty());
            assert_eq!(closed_syncmer_seeds(&seq, config), expected);
            for limit in [expected.len().div_ceil(2), expected.len() + 1] {
                let mut observed = Vec::new();
                visit_closed_syncmers_until(&seq, config, |seed, forward| {
                    let window = &seq[seed.position..seed.position + k];
                    let bits = crate::encode_kmer(window).unwrap();
                    assert_eq!(forward, crate::canonical_bits(bits, k).forward);
                    observed.push(seed);
                    observed.len() == limit
                });
                assert_eq!(
                    observed,
                    &expected[..limit.min(expected.len())],
                    "k={k}, s={s}, limit={limit}"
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
        for (k, s) in [
            (4, 1),
            (11, 3),
            (13, 5),
            (19, 11),
            (25, 17),
            (31, 23),
            (32, 31),
            (33, 32),
            (63, 1),
            (63, 32),
        ] {
            let config = ClosedSyncmerConfig { k, s };
            let mut observed = Vec::new();
            for_each_closed_syncmer(&seq, config, |seed, forward| {
                let window = &seq[seed.position..seed.position + k];
                let bits = crate::encode_kmer(window).unwrap();
                assert_eq!(forward, crate::canonical_bits(bits, k).forward);
                observed.push(seed);
            });
            assert_eq!(observed, naive_seeds(&seq, config));
        }
    }

    #[test]
    fn early_stop_delivers_only_the_requested_prefix_on_both_word_sizes() {
        let seq = b"ACGTTGCAAGTCTGGGAATC".repeat(8);
        for (k, s) in [(25, 11), (31, 23), (47, 11)] {
            let config = ClosedSyncmerConfig { k, s };
            let mut all = Vec::new();
            for_each_closed_syncmer(&seq, config, |s, strand| all.push((s, strand)));
            assert!(all.len() > 2);
            for limit in [1, 2, all.len(), all.len() + 1] {
                let mut prefix = Vec::new();
                visit_closed_syncmers_until(&seq, config, |s, strand| {
                    prefix.push((s, strand));
                    prefix.len() == limit
                });
                assert_eq!(prefix, &all[..limit.min(all.len())]);
            }
        }
    }

    #[test]
    fn packed_scans_ignore_padding_and_match_both_orientations_and_ties() {
        let mut state = 54_u64;
        let mixed = std::array::from_fn(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 56) as u8
        });
        for bytes in [mixed, [0; 24], [255; 24], [0b11100100; 24]] {
            for len in 0usize..=96 {
                let seq: Vec<_> = (0..len)
                    .map(|i| crate::decode_base(bytes[i / 4] >> (i % 4 * 2)))
                    .collect();
                for k in 9..=32 {
                    let config = ClosedSyncmerConfig { k, s: k - 8 };
                    let mut expected = Vec::new();
                    for_each_closed_syncmer(&seq, config, |s, f| expected.push((s, f)));
                    for data in [&bytes[..len.div_ceil(4)], &bytes[..]] {
                        let mut got = Vec::new();
                        for_each_packed_closed_syncmer(data, len, k, |s, f| got.push((s, f)));
                        assert_eq!(got, expected, "len={len} k={k}");
                    }
                }
            }
        }
        for (k, len) in [(8, 35), (33, 35), (25, 37), (usize::MAX, usize::MAX)] {
            for_each_packed_closed_syncmer(&[0; 9], len, k, |_, _| panic!("unexpected seed"));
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
            let Some(bits) = crate::encode_kmer(window) else {
                continue;
            };
            let scores = window
                .windows(config.s)
                .map(|submer| {
                    let bits = crate::encode_kmer(submer).unwrap();
                    let canonical = crate::canonical_bits(bits, config.s).bits;
                    permute64(canonical as u64)
                })
                .collect::<Vec<_>>();
            let minimum = *scores.iter().min().unwrap();
            if scores[0] == minimum || scores[scores.len() - 1] == minimum {
                output.push(SeedOccurrence {
                    position,
                    key: SeedKey::exact(crate::canonical_bits(bits, config.k).bits),
                });
            }
        }
        output
    }
}
