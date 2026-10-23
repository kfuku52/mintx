#[cfg(not(test))]
mod bench {
    #[allow(dead_code)]
    mod implementation {
        include!(concat!(env!("CARGO_MANIFEST_DIR"), "/src/lib.rs"));
    }
    use self::implementation::{
        bit_mask, canonical_bits, correct_isolated_substitutions, decode_base, encode_base,
        encode_kmer, ExactKmerSet, KmerCount, Spectrum,
    };
    use std::collections::BTreeSet;
    use std::hint::black_box;
    use std::time::Instant;

    fn baseline(
        seq: &[u8],
        solid: &ExactKmerSet,
        min_gain: usize,
        min_solid_windows: usize,
    ) -> (Vec<u8>, usize) {
        let k = solid.k();
        if seq.len() < k || min_gain == 0 || min_solid_windows == 0 {
            return (seq.to_vec(), 0);
        }
        let window_count = seq.len() - k + 1;
        let mask = bit_mask(k);
        let mut windows = vec![None; window_count];
        let mut forward = 0_u128;
        let mut reverse = 0_u128;
        let mut valid = 0_usize;
        for (index, &raw) in seq.iter().enumerate() {
            let Some(base) = encode_base(raw) else {
                forward = 0;
                reverse = 0;
                valid = 0;
                continue;
            };
            forward = ((forward << 2) | base as u128) & mask;
            reverse = (reverse >> 2) | (((base ^ 3) as u128) << (2 * (k - 1)));
            valid += 1;
            if valid >= k {
                windows[index + 1 - k] = Some((forward, reverse));
            }
        }
        let mut coverage_delta = vec![0_i32; seq.len() + 1];
        for (start, value) in windows.iter().enumerate() {
            if value.is_some_and(|(forward, reverse)| solid.contains(forward.min(reverse))) {
                coverage_delta[start] += 1;
                coverage_delta[start + k] -= 1;
            }
        }
        let mut active = 0_i32;
        for value in coverage_delta.iter_mut().take(seq.len()) {
            active += *value;
            *value = active.max(0);
        }
        let mut corrections = Vec::<(usize, u8)>::new();
        for position in 0..seq.len() {
            let original_score = coverage_delta[position] as usize;
            if original_score >= min_solid_windows {
                continue;
            }
            let Some(original) = encode_base(seq[position]) else {
                continue;
            };
            let first_start = position.saturating_add(1).saturating_sub(k);
            let last_start = position.min(window_count - 1);
            let mut ranked = [(0_usize, 0_u8); 3];
            let mut ranked_len = 0;
            for alternative in 0_u8..4 {
                if alternative == original {
                    continue;
                }
                let mut score = 0_usize;
                for (relative_start, value) in windows[first_start..=last_start].iter().enumerate()
                {
                    let start = first_start + relative_start;
                    let Some((window, reverse_window)) = *value else {
                        continue;
                    };
                    let offset = position - start;
                    let shift = 2 * (k - 1 - offset);
                    let substituted =
                        (window & !(3_u128 << shift)) | ((alternative as u128) << shift);
                    let reverse_shift = 2 * offset;
                    let reverse_substituted = (reverse_window & !(3_u128 << reverse_shift))
                        | (((alternative ^ 3) as u128) << reverse_shift);
                    score += usize::from(solid.contains(substituted.min(reverse_substituted)));
                }
                ranked[ranked_len] = (score, alternative);
                ranked_len += 1;
            }
            debug_assert_eq!(ranked_len, ranked.len());
            ranked.sort_unstable_by(|left, right| right.0.cmp(&left.0).then(left.1.cmp(&right.1)));
            let (best_score, best_base) = ranked[0];
            let runner_up = ranked[1].0;
            if best_score >= min_solid_windows
                && best_score >= original_score.saturating_add(min_gain)
                && best_score > runner_up
            {
                corrections.push((position, decode_base(best_base)));
            }
        }
        let mut corrected = seq.to_vec();
        for &(position, base) in &corrections {
            corrected[position] = base;
        }
        (corrected, corrections.len())
    }

    fn rng(state: &mut u64) -> u64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state
    }
    fn truth(state: &mut u64, len: usize) -> Vec<u8> {
        (0..len)
            .map(|_| b"ACGT"[(rng(state) % 4) as usize])
            .collect()
    }
    fn make_set(k: usize, truths: &[Vec<u8>], empty: bool) -> ExactKmerSet {
        let keys: BTreeSet<_> = if empty {
            BTreeSet::new()
        } else {
            truths
                .iter()
                .flat_map(|seq| seq.windows(k))
                .filter_map(encode_kmer)
                .map(|bits| canonical_bits(bits, k).bits)
                .collect()
        };
        let entries = keys
            .into_iter()
            .map(|bits| KmerCount {
                bits,
                count: 10,
                quality_sum: 400,
                anchor_count: 0,
            })
            .collect();
        ExactKmerSet::from_spectrum(
            &Spectrum {
                entries,
                ..Spectrum::default()
            },
            k,
        )
        .unwrap()
    }
    fn validate() {
        let mut state = 0x98de_2301_abc9_1234;
        let mut cases = 0;
        let mut corrections = 0;
        for k in [3, 5, 21, 31, 32, 33, 63] {
            let truths: Vec<_> = (0..64).map(|_| truth(&mut state, 160)).collect();
            for empty in [false, true] {
                let set = make_set(k, &truths, empty);
                for i in 0..640 {
                    let len = match i % 10 {
                        0 => 0,
                        1 => k - 1,
                        2 => k,
                        3 => k + 1,
                        _ => 150,
                    };
                    let mut seq = truths[i % truths.len()][..len].to_vec();
                    for _ in 0..(i % 9) {
                        if len > 0 {
                            let pos = (rng(&mut state) % (len as u64)) as usize;
                            seq[pos] = b"ACGTNacgtZ\xff"[(rng(&mut state) % 11) as usize];
                        }
                    }
                    for (gain, threshold) in [
                        (0, 1),
                        (1, 0),
                        (1, 1),
                        (1, 2),
                        (2, 2),
                        (2, k),
                        (k, k + 1),
                        (usize::MAX, 1),
                        (1, usize::MAX),
                    ] {
                        let expected = baseline(&seq, &set, gain, threshold);
                        let actual = correct_isolated_substitutions(&seq, &set, gain, threshold);
                        assert_eq!(
                        actual, expected,
                        "k={k},empty={empty},i={i},gain={gain},threshold={threshold},seq={seq:?}"
                    );
                        cases += 1;
                        corrections += actual.1;
                    }
                }
            }
        }
        let seq = truth(&mut state, 150);
        let set = make_set(21, &[seq.clone()], false);
        let mut mutated = seq.clone();
        for pos in [40, 110] {
            mutated[pos] = decode_base((encode_base(mutated[pos]).unwrap() + 1) % 4);
        }
        let result = correct_isolated_substitutions(&mutated, &set, 2, 2);
        assert_eq!(result, baseline(&mutated, &set, 2, 2));
        assert_eq!(result, (seq, 2));
        println!("{{\"cases\":{cases},\"total_corrections\":{corrections},\"explicit_multiple_corrections\":{}}}",result.1);
    }
    pub fn main() {
        let args: Vec<_> = std::env::args().collect();
        if args.get(1).map(String::as_str) == Some("validate") {
            validate();
            return;
        }
        let mode = &args[1];
        let k: usize = args[2].parse().unwrap();
        let errors: usize = args[3].parse().unwrap();
        let loops: usize = args[4].parse().unwrap();
        let mut state = 0x98de_2301_abc9_1234;
        let truths: Vec<_> = (0..256).map(|_| truth(&mut state, 150)).collect();
        let set = make_set(k, &truths, errors == 999);
        let mut reads = truths;
        if errors != 999 {
            for seq in &mut reads {
                for _ in 0..errors {
                    let pos = (rng(&mut state) % 150) as usize;
                    let b = encode_base(seq[pos]).unwrap();
                    seq[pos] = decode_base((b + 1 + (rng(&mut state) % 3) as u8) % 4);
                }
            }
        }
        let f: fn(&[u8], &ExactKmerSet, usize, usize) -> (Vec<u8>, usize) = if mode == "baseline" {
            baseline
        } else {
            correct_isolated_substitutions
        };
        let mut digest = 0_u64;
        for seq in &reads {
            black_box(f(black_box(seq), black_box(&set), 2, 2));
        }
        let started = Instant::now();
        for _ in 0..loops {
            for seq in &reads {
                let (seq, edits) = f(black_box(seq), black_box(&set), 2, 2);
                digest = digest.wrapping_add(edits as u64);
                for byte in seq {
                    digest = digest.wrapping_mul(31).wrapping_add(byte as u64);
                }
            }
        }
        let ns = started.elapsed().as_nanos();
        println!("{{\"mode\":\"{mode}\",\"k\":{k},\"errors\":{errors},\"loops\":{loops},\"reads\":{},\"ns\":{ns},\"digest\":{digest},\"table_bytes\":{}}}",reads.len()*loops,set.memory_bytes());
    }
}
#[cfg(not(test))]
fn main() {
    bench::main();
}
#[cfg(test)]
fn main() {}
