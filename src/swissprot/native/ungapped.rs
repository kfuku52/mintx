//! Rescue isolated seeds and extend qualifying seeds in both directions.

use super::{ScoreRow, SCORES, X_DROP};

pub(super) const BATCH: usize = 128;

// Independent of diagonal support. Each sum is in -16..=44, so signed
// bytes suffice, including when we add the four scores in pairs.
#[cfg(any(test, not(all(target_arch = "aarch64", target_feature = "neon"))))]
pub(super) fn rescue_scalar(rows: [&ScoreRow; 4], words: &[[u8; 8]], scores: &mut [i8]) {
    let [a, b, c, d] = rows;
    for (w, score) in words.iter().zip(scores) {
        *score = a[w[2] as usize] + b[w[4] as usize] + c[w[5] as usize] + d[w[7] as usize];
    }
}

#[cfg(not(all(target_arch = "aarch64", target_feature = "neon")))]
pub(super) use rescue_scalar as rescue_scores;

#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
#[inline]
pub(super) fn rescue_scores(rows: [&ScoreRow; 4], words: &[[u8; 8]], scores: &mut [i8]) {
    use std::arch::aarch64::*;

    // SAFETY: NEON is enabled for this target. Each lookup table loads 32
    // bytes from a 256-byte row. Each input block holds 16 x 8 bytes for
    // two 64-byte loads, and each output block holds one 16-byte store.
    unsafe {
        let [a, b, c, d] = rows.map(|row| vld1q_s8_x2(row.as_ptr()));
        for (block, out) in words
            .as_chunks::<16>()
            .0
            .iter()
            .zip(scores.as_chunks_mut::<16>().0)
        {
            // Interleaved loads put offsets i and i+4 in register i.
            // Unzip the even or odd lanes to select offsets 2, 4, 5, 7.
            let ptr = block.as_flattened().as_ptr();
            let x = vld4q_u8(ptr);
            let y = vld4q_u8(ptr.add(64));
            let p2 = vqtbl2q_s8(a, vuzp1q_u8(x.2, y.2));
            let p4 = vqtbl2q_s8(b, vuzp2q_u8(x.0, y.0));
            let p5 = vqtbl2q_s8(c, vuzp2q_u8(x.1, y.1));
            let p7 = vqtbl2q_s8(d, vuzp2q_u8(x.3, y.3));
            vst1q_s8(
                out.as_mut_ptr(),
                vaddq_s8(vaddq_s8(p2, p4), vaddq_s8(p5, p7)),
            );
        }
    }
}

// Ungapped X-drop in one direction. Cap work even on a huge exact match.
#[inline]
pub(super) fn extend<const BACKWARD: bool>(query: &[u8], subject: &[u8]) -> (i32, usize) {
    let len = query.len().min(subject.len()).min(512);
    let (mut sum, mut best, mut span) = (0, 0, 0);
    for i in 0..len {
        let q = query[if BACKWARD { query.len() - 1 - i } else { i }];
        let s = subject[if BACKWARD { subject.len() - 1 - i } else { i }];
        sum += i32::from(SCORES[q as usize][s as usize]);
        if best - sum >= X_DROP {
            break;
        }
        if sum > best {
            span = i + 1;
        }
        best = best.max(sum);
    }
    (best, span)
}

#[cfg(test)]
mod tests {
    use super::super::{encode, score, END};
    use super::*;

    #[test]
    fn rescue_batches_agree_with_scalar_scores_including_the_tail() {
        let mut words = [[0; 8]; BATCH];
        for (i, word) in words.iter_mut().enumerate() {
            for (j, aa) in word.iter_mut().enumerate() {
                *aa = ((i * (j + 1) + i / 5 + j * 7) % 20) as u8;
            }
        }
        for a in 0..20 {
            let query = [a, (a + 3) % 20, (a + 7) % 20, (a + 11) % 20];
            let rows = query.map(|i| &SCORES[i]);
            let mut scalar = [0; BATCH];
            rescue_scalar(rows, &words, &mut scalar);
            for count in [17usize, 31, 32, 33, BATCH - 1, BATCH] {
                let mut actual = [i8::MIN; BATCH];
                let len = count.next_multiple_of(16);
                rescue_scores(rows, &words[..len], &mut actual[..len]);
                for i in 0..count {
                    let expected: i32 = query
                        .into_iter()
                        .zip([2, 4, 5, 7])
                        .map(|(q, j)| score(q as u8, words[i][j]))
                        .sum();
                    assert_eq!(i32::from(actual[i]), expected);
                    assert_eq!(actual[i], scalar[i]);
                }
            }
        }
    }

    #[test]
    fn ungapped_extension_matches_explicit_separators_drops_and_ties() {
        fn reference(pairs: impl Iterator<Item = (u8, u8)>) -> (i32, usize) {
            let (mut sum, mut best, mut span) = (0, 0, 0);
            for (i, (q, s)) in pairs.take(512).enumerate() {
                if s == END {
                    break;
                }
                sum += score(q, s);
                if sum > best {
                    best = sum;
                    span = i + 1;
                } else if best - sum >= 18 {
                    break;
                }
            }
            (best, span)
        }
        let check = |q: &[u8], s: &[u8]| {
            let qf = q.iter().copied();
            let sf = s.iter().copied();
            assert_eq!(extend::<false>(q, s), reference(qf.clone().zip(sf.clone())));
            assert_eq!(extend::<true>(q, s), reference(qf.rev().zip(sf.rev())));
        };
        let q: Vec<_> = (0..24).cycle().take(600).collect();
        check(&q, &q);
        for n in [0, 1, 4, 17, 511, 512, 513, 599] {
            check(&q[..n], &q);
            check(&q, &q[..n]);
            let mut s = q.clone();
            s[n] = END;
            check(&q, &s);
        }
        // A/C is zero. Four W/D pairs and W/Q drop exactly 18.
        check(&encode(b"WAWWWWWWWW"), &encode(b"WCDDDDQWWW"));
        check(&encode(b"*XBZWWWWAA"), &encode(b"*XBZWWWWCC"));
    }
}
