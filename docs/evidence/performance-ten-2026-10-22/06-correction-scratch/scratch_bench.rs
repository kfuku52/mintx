use mintx_kmer::{
    bit_mask, correct_isolated_substitutions_with_workspace, decode_base, encode_base,
    for_each_canonical_kmer, CorrectionWorkspace, ExactKmerSet, KmerCount, Spectrum,
};
use std::collections::BTreeSet;
use std::hint::black_box;
use std::time::Instant;
fn baseline_correct(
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
            for (relative_start, value) in windows[first_start..=last_start].iter().enumerate() {
                let start = first_start + relative_start;
                let Some((window, reverse_window)) = *value else {
                    continue;
                };
                let offset = position - start;
                let shift = 2 * (k - 1 - offset);
                let substituted = (window & !(3_u128 << shift)) | ((alternative as u128) << shift);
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

fn main() {
    let k = 27;
    let mut state = 0x9e3779b97f4a7c15_u64;
    let mut truth = vec![b'A'; 1200];
    for value in &mut truth {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        *value = decode_base(state as u8);
    }
    let mut keys = BTreeSet::new();
    for_each_canonical_kmer(&truth, k, |_, x| {
        keys.insert(x.bits);
    });
    let solid = ExactKmerSet::from_spectrum(
        &Spectrum {
            entries: keys
                .into_iter()
                .map(|bits| KmerCount {
                    bits,
                    count: 5,
                    quality_sum: 200,
                    anchor_count: 0,
                })
                .collect(),
            ..Spectrum::default()
        },
        k,
    )
    .unwrap();
    let mut reads = Vec::new();
    for i in 0..12000 {
        let len = match i % 20 {
            0 => 1000,
            1 => 151,
            2 => 12,
            _ => 101,
        };
        let start = (i * 31) % (truth.len() - len);
        let mut s = truth[start..start + len].to_vec();
        if i % 4 == 1 && len >= k {
            s[len / 2] = decode_base((encode_base(s[len / 2]).unwrap() + 1) & 3);
        }
        if i % 19 == 2 {
            s[len / 2] = b'N';
        }
        reads.push(s);
    }
    for i in 0..8 {
        for reuse in if i % 2 == 0 {
            [false, true]
        } else {
            [true, false]
        } {
            let mut workspace = CorrectionWorkspace::default();
            let started = Instant::now();
            let mut checksum = 0_u64;
            let mut edits = 0;
            for seq in &reads {
                let (corrected, n) = if reuse {
                    correct_isolated_substitutions_with_workspace(
                        black_box(seq),
                        black_box(&solid),
                        2,
                        2,
                        &mut workspace,
                    )
                } else {
                    baseline_correct(black_box(seq), black_box(&solid), 2, 2)
                };
                edits += n;
                for &base in &corrected {
                    checksum = checksum
                        .wrapping_mul(1099511628211)
                        .wrapping_add(base as u64);
                }
            }
            println!("{{\"iteration\":{},\"reuse\":{},\"elapsed_ns\":{},\"edits\":{},\"checksum\":{},\"reads\":{}}}",i,reuse,started.elapsed().as_nanos(),edits,checksum,reads.len());
        }
    }
}
