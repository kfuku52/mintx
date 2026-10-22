pub fn for_each_canonical_kmer<F>(seq: &[u8], k: usize, mut visit: F)
where
    F: FnMut(usize, Canonical),
{
    if seq.len() < k || k > MAX_K {
        return;
    }
    let mask = bit_mask(k);
    let mut forward = 0_u128;
    let mut reverse = 0_u128;
    let mut valid = 0_usize;
    for (index, &base) in seq.iter().enumerate() {
        let Some(base) = encode_base(base) else {
            forward = 0;
            reverse = 0;
            valid = 0;
            continue;
        };
        forward = ((forward << 2) | base as u128) & mask;
        reverse = (reverse >> 2) | (((base ^ 3) as u128) << (2 * (k - 1)));
        valid += 1;
        if valid >= k {
            visit(
                index + 1 - k,
                if forward <= reverse {
                    Canonical {
                        bits: forward,
                        forward: true,
                    }
                } else {
                    Canonical {
                        bits: reverse,
                        forward: false,
                    }
                },
            );
        }
    }
}
