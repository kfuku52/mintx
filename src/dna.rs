use anyhow::{bail, Result};

pub const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

#[inline]
pub fn enc_base(base: u8) -> Option<u64> {
    match base {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' | b'U' | b'u' => Some(3),
        _ => None,
    }
}

#[inline]
pub fn dec_base(bits: u64) -> u8 {
    BASES[(bits & 3) as usize]
}

pub fn encode_kmer(seq: &[u8]) -> Option<u64> {
    let mut code = 0_u64;
    for &base in seq {
        code = (code << 2) | enc_base(base)?;
    }
    Some(code)
}

pub fn decode_kmer(mut code: u64, k: usize) -> String {
    let mut out = vec![b'A'; k];
    for idx in (0..k).rev() {
        out[idx] = dec_base(code);
        code >>= 2;
    }
    String::from_utf8(out).expect("DNA alphabet is valid UTF-8")
}

pub fn validate_k(k: usize) -> Result<()> {
    if !(3..=31).contains(&k) {
        bail!("k must be in 3..=31 for the current u64 k-mer backend");
    }
    Ok(())
}

#[inline]
pub fn kmer_mask(k: usize) -> u64 {
    if k == 32 {
        u64::MAX
    } else {
        (1_u64 << (2 * k)) - 1
    }
}

#[inline]
pub fn successor(code: u64, k: usize, base: u64) -> u64 {
    ((code << 2) & kmer_mask(k)) | base
}

#[inline]
pub fn predecessor(code: u64, k: usize, base: u64) -> u64 {
    (base << (2 * (k - 1))) | (code >> 2)
}

pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|base| match base {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' | b'U' | b'u' => b'A',
            _ => b'N',
        })
        .collect()
}

pub fn n50(lengths: &mut [usize]) -> usize {
    if lengths.is_empty() {
        return 0;
    }
    lengths.sort_unstable_by(|a, b| b.cmp(a));
    let total: usize = lengths.iter().sum();
    let mut acc = 0;
    for &len in lengths.iter() {
        acc += len;
        if acc * 2 >= total {
            return len;
        }
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn encode_roundtrip() {
        let seq = b"ACGTAC";
        let code = encode_kmer(seq).unwrap();
        assert_eq!(decode_kmer(code, seq.len()), "ACGTAC");
    }

    #[test]
    fn encode_accepts_lowercase_and_u() {
        let mixed = encode_kmer(b"aCgTu").unwrap();
        let upper = encode_kmer(b"ACGTT").unwrap();
        assert_eq!(mixed, upper);
    }

    #[test]
    fn successor_shifts() {
        let code = encode_kmer(b"ACG").unwrap();
        assert_eq!(
            decode_kmer(successor(code, 3, enc_base(b'T').unwrap()), 3),
            "CGT"
        );
    }

    #[test]
    fn predecessor_shifts() {
        let code = encode_kmer(b"CGT").unwrap();
        assert_eq!(
            decode_kmer(predecessor(code, 3, enc_base(b'A').unwrap()), 3),
            "ACG"
        );
    }

    #[test]
    fn revcomp_works() {
        assert_eq!(revcomp(b"AACGTN"), b"NACGTT");
        assert_eq!(revcomp(b"aacgtnu"), b"ANACGTT");
    }
}
