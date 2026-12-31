//! Exact k-mer encoding, canonical scanning and closed syncmer selection.

mod syncmer;

use anyhow::{bail, Result};

pub use syncmer::{
    closed_syncmer_seeds, for_each_closed_syncmer, for_each_packed_closed_syncmer,
    visit_closed_syncmers_until, ClosedSyncmerConfig, SeedKey, SeedOccurrence,
};

pub const MAX_K: usize = 63;

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct Canonical {
    pub bits: u128,
    pub forward: bool,
}

pub fn validate_k(k: usize) -> Result<()> {
    if !(3..=MAX_K).contains(&k) {
        bail!("k must be between 3 and {MAX_K}, got {k}");
    }
    Ok(())
}

// A table avoids a branch on the identity of each base in the read scans.
#[inline]
pub fn encode_base(base: u8) -> Option<u8> {
    const ENCODING: [u8; 256] = {
        let mut codes = [u8::MAX; 256];
        let mut i = 0;
        while i < 256 {
            codes[i] = match i as u8 {
                b'A' | b'a' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' | b'U' | b'u' => 3,
                _ => u8::MAX,
            };
            i += 1;
        }
        codes
    };
    let code = ENCODING[base as usize];
    (code != u8::MAX).then_some(code)
}

pub const fn decode_base(base: u8) -> u8 {
    b"ACGT"[(base & 3) as usize]
}

pub fn bit_mask(k: usize) -> u128 {
    (1_u128 << (2 * k)) - 1
}

#[inline]
pub fn reverse_complement_bits(mut bits: u128, k: usize) -> u128 {
    if k == 0 {
        return 0;
    }
    if k <= 64 {
        // Reverse all bits, restore each two-bit base's bit order, complement
        // A<->T / C<->G, then retain exactly the requested low-k input bases.
        // Graph traversal calls this for every candidate successor; a loop
        // over k used to repeat the same bit permutation at each lookup.
        const EVEN_BITS: u128 = 0x5555_5555_5555_5555_5555_5555_5555_5555;
        let reversed = bits.reverse_bits();
        let bases = ((reversed & EVEN_BITS) << 1) | ((reversed >> 1) & EVEN_BITS);
        return (!bases) >> (128 - 2 * k);
    }
    // Preserve the existing public function's behavior for lengths beyond
    // one encoded word, even though validated assembler k is at most 63.
    let mut reverse = 0_u128;
    for _ in 0..k {
        reverse = (reverse << 2) | ((bits as u8 & 3) ^ 3) as u128;
        bits >>= 2;
    }
    reverse
}

pub fn canonical_bits(bits: u128, k: usize) -> Canonical {
    let reverse = reverse_complement_bits(bits, k);
    if bits <= reverse {
        Canonical {
            bits,
            forward: true,
        }
    } else {
        Canonical {
            bits: reverse,
            forward: false,
        }
    }
}

pub fn encode_kmer(seq: &[u8]) -> Option<u128> {
    let mut bits = 0_u128;
    for &base in seq {
        bits = (bits << 2) | encode_base(base)? as u128;
    }
    Some(bits)
}

pub fn decode_kmer(mut bits: u128, k: usize) -> Vec<u8> {
    let mut seq = vec![b'A'; k];
    for index in (0..k).rev() {
        seq[index] = decode_base(bits as u8);
        bits >>= 2;
    }
    seq
}

/// Return the uppercase DNA complement, mapping non-canonical bases to N.
#[inline]
pub fn complement_base(base: u8) -> u8 {
    const COMPLEMENT: [u8; 256] = {
        let mut table = [b'N'; 256];
        let mut i = 0;
        while i < 256 {
            table[i] = match i as u8 {
                b'A' | b'a' => b'T',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'C',
                b'T' | b't' | b'U' | b'u' => b'A',
                _ => b'N',
            };
            i += 1;
        }
        table
    };
    COMPLEMENT[base as usize]
}

pub fn reverse_complement_sequence(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().copied().map(complement_base).collect()
}

// Use a single machine word per strand whenever the entire k-mer fits.
fn for_each_strand_pair(seq: &[u8], k: usize, mut visit: impl FnMut(usize, u128, u128)) {
    if k == 0 || seq.len() < k || k > MAX_K {
        return;
    }
    let shift = 2 * (k - 1);
    macro_rules! scan {
        ($word:ty) => {{
            let mask = bit_mask(k) as $word;
            let mut forward: $word = 0;
            let mut reverse: $word = 0;
            let mut valid = 0;
            for (index, &raw) in seq.iter().enumerate() {
                let Some(base) = encode_base(raw) else {
                    forward = 0;
                    reverse = 0;
                    valid = 0;
                    continue;
                };
                forward = ((forward << 2) | base as $word) & mask;
                reverse = (reverse >> 2) | (((base ^ 3) as $word) << shift);
                valid += 1;
                if valid >= k {
                    visit(index + 1 - k, forward as u128, reverse as u128);
                }
            }
        }};
    }
    if k <= 32 {
        scan!(u64);
    } else {
        scan!(u128);
    }
}

pub fn for_each_canonical_kmer<F>(seq: &[u8], k: usize, mut visit: F)
where
    F: FnMut(usize, Canonical),
{
    for_each_strand_pair(seq, k, |start, forward, reverse| {
        visit(
            start,
            Canonical {
                bits: forward.min(reverse),
                forward: forward <= reverse,
            },
        );
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reverse_complement_accepts_lowercase_and_rna() {
        for base in 0..=u8::MAX {
            assert_eq!(
                complement_base(base),
                encode_base(base).map_or(b'N', |x| decode_base(x ^ 3))
            );
        }
        assert_eq!(reverse_complement_sequence(b"aacgtnu"), b"ANACGTT");
    }

    #[test]
    fn word_reverse_complement_matches_scalar_for_every_width_and_high_bits() {
        fn reference(mut bits: u128, k: usize) -> u128 {
            let mut result = 0;
            for _ in 0..k {
                result = (result << 2) | ((bits & 3) ^ 3);
                bits >>= 2;
            }
            result
        }
        let mut state = 0x5a69_3f27_c813_4b1f_708d_e24b_52b9_168du128;
        for k in (0..=64).chain([65, 93, 129]) {
            for _ in 0..512 {
                state ^= state << 13;
                state ^= state >> 17;
                state ^= state << 43;
                for bits in [state, 0, u128::MAX] {
                    assert_eq!(
                        reverse_complement_bits(bits, k),
                        reference(bits, k),
                        "k={k}"
                    );
                    if (1..64).contains(&k) {
                        assert_eq!(
                            reverse_complement_bits(reverse_complement_bits(bits, k), k),
                            bits & bit_mask(k)
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn wide_kmer_roundtrip_and_canonicalization() {
        let seq = b"ACGTTGCAACGTTGCAACGTTGCAACGTTGCAACGTTGCAA";
        let bits = encode_kmer(seq).unwrap();
        assert_eq!(decode_kmer(bits, seq.len()), seq);
        let canonical = canonical_bits(bits, seq.len());
        let reverse = encode_kmer(&reverse_complement_sequence(seq)).unwrap();
        assert_eq!(canonical.bits, bits.min(reverse));
    }

    #[test]
    fn encoding_accepts_only_dna_and_rna_bases_in_either_case() {
        for raw in 0..=u8::MAX {
            let expected = match raw.to_ascii_uppercase() {
                b'U' => Some(3),
                base => b"ACGT".iter().position(|&b| b == base).map(|i| i as u8),
            };
            assert_eq!(encode_base(raw), expected, "byte {raw}");
        }
    }

    #[test]
    fn rolling_scan_resets_on_invalid_bases() {
        let mut found = Vec::new();
        for_each_canonical_kmer(b"AAANCCC", 3, |pos, kmer| found.push((pos, kmer.bits)));
        assert_eq!(found.len(), 2);
        assert_eq!(found[0].0, 0);
        assert_eq!(found[1].0, 4);
    }

    #[test]
    fn rolling_canonical_matches_direct_encoding() {
        let mut seq = b"acgUuTN".to_vec();
        // A 32-base palindrome exercises the full-width mask and tie rule.
        seq.extend_from_slice(b"TTTTTTTTTTTTTTTTAAAAAAAAAAAAAAAA");
        seq.extend_from_slice(b"ACGTTGCAACCTGATCGTAGGCTAACGTTGCAACCTGATCGTAGGCTA");
        seq.extend_from_slice(b"\xffn");
        seq.extend_from_slice(&reverse_complement_sequence(&seq));
        for k in 1..=MAX_K {
            let mut expected = Vec::new();
            for (start, window) in seq.windows(k).enumerate() {
                if let Some(bits) = encode_kmer(window) {
                    let reverse = encode_kmer(&reverse_complement_sequence(window)).unwrap();
                    expected.push((start, bits, reverse));
                }
            }
            let mut strands = Vec::new();
            for_each_strand_pair(&seq, k, |p, f, r| strands.push((p, f, r)));
            assert_eq!(strands, expected, "strand pair at k={k}");
            let mut found = Vec::new();
            for_each_canonical_kmer(&seq, k, |position, canonical| {
                found.push((position, canonical));
            });
            assert_eq!(found.len(), expected.len());
            for ((position, canonical), (start, bits, _)) in found.into_iter().zip(expected) {
                assert_eq!(position, start);
                assert_eq!(canonical, canonical_bits(bits, k));
            }
        }
        for k in [0, MAX_K + 1, usize::MAX] {
            for_each_canonical_kmer(&seq, k, |_, _| panic!("invalid k={k}"));
        }
    }
}
