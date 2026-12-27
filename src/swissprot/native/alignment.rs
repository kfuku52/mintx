//! Banded affine Smith-Waterman scoring and traceback.

use super::{score, Alignment, ScoreRow, EXTEND, OPEN, SCORES};

const RADIUS: usize = 48;
const WIDTH: usize = 2 * RADIUS + 1;
const REACH: usize = 4096;

#[inline]
fn score_row(
    previous: &[i32; WIDTH],
    vertical: &mut [i32; WIDTH + 1],
    row: &mut [i32; WIDTH],
    start: usize,
    residues: &[u8],
    scores: &ScoreRow,
) -> i32 {
    let end = start + residues.len();
    let mut high = 0;
    // Best score through the previous column after extension costs, but
    // before charging OPEN. This is the carry between groups of columns.
    let mut horizontal = 0;
    let mut k = start;

    // Compute four independent pair and vertical scores together.
    // Leave the right edge (no predecessor above) for the tail.
    const N: usize = 4;
    while k + N <= end && k + N < WIDTH {
        let letters = &residues[k - start..][..N];
        let mut base = [0; N];
        let mut up = [0; N];
        for t in 0..N {
            let pair = previous[k + t] + i32::from(scores[letters[t] as usize]);
            up[t] = vertical[k + t + 1].max(previous[k + t + 1] - OPEN) - EXTEND;
            base[t] = pair.max(up[t]).max(0);
        }
        vertical[k..k + N].copy_from_slice(&up);

        // A gap from lane r to t costs OPEN + (t - r) * EXTEND.
        // Prefix maxima of base[r] + r * EXTEND give all four left
        // scores in two steps, without a serial dependency per cell.
        let mut prefix = base;
        for (t, value) in prefix.iter_mut().enumerate() {
            *value += t as i32 * EXTEND;
        }
        for shift in [1, 2] {
            let old = prefix;
            for t in shift..N {
                prefix[t] = old[t].max(old[t - shift]);
            }
        }
        let carry = horizontal - EXTEND;
        for t in 0..N {
            let left = carry.max(prefix[t]) - OPEN - t as i32 * EXTEND;
            row[k + t] = base[t].max(left);
            high = high.max(base[t]);
        }
        horizontal = carry.max(prefix[N - 1]) - (N - 1) as i32 * EXTEND;
        k += N;
    }
    for (k, &b) in (k..end).zip(&residues[k - start..]) {
        let pair = previous[k] + i32::from(scores[b as usize]);
        let above = previous.get(k + 1).copied().unwrap_or(0);
        let up = vertical[k + 1].max(above - OPEN) - EXTEND;
        vertical[k] = up;
        let base = pair.max(up).max(0);
        row[k] = base.max(horizontal - OPEN - EXTEND);
        horizontal = (horizontal - EXTEND).max(base);
        high = high.max(base);
    }
    high
}

// Store the band scores themselves for traceback. At column k the previous
// row holds the diagonal predecessor at k and the cell above at k + 1.
// Even 2 * REACH copies of the highest scoring pair fit in i32.
pub(super) fn align(
    query: &[u8],
    mask: &[bool],
    subject: &[u8],
    q: usize,
    s: usize,
    trace: &mut Vec<i32>,
) -> Alignment {
    let lo = q.saturating_sub(REACH.min(s + RADIUS));
    let hi = query.len().min(q + REACH.min(subject.len() - s + RADIUS));
    let cells = (hi - lo) * WIDTH;
    if trace.len() < cells {
        trace.resize(cells, 0);
    }
    let mut previous = &[0; WIDTH];
    let mut vertical = [0; WIDTH + 1];
    let mut aln = Alignment::default();
    let first = |i: usize| s as isize + i as isize - q as isize - RADIUS as isize;
    for (i, row) in (lo..hi).zip(trace.as_chunks_mut::<WIDTH>().0) {
        let start = (-first(i)).max(0) as usize;
        let end = (subject.len() as isize - first(i)).min(WIDTH as isize) as usize;
        // The next row can start one column earlier. Clear its diagonal
        // predecessor even when reusing an old traceback buffer.
        if start > 0 {
            row[start - 1] = 0;
        }
        let scores = &SCORES[query[i] as usize];
        let residues = &subject[first(i).max(0) as usize..][..end - start];
        let high = score_row(previous, &mut vertical, row, start, residues, scores);
        previous = row;
        // A horizontal gap cannot improve on the best score in its row.
        // Keep the first winning row and resolve the column tie just once.
        if high > aln.score {
            aln.score = high;
            aln.q_end = i + 1;
        }
    }
    if aln.score == 0 {
        return aln;
    }

    let mut i = aln.q_end;
    let start = (-first(i - 1)).max(0) as usize;
    let row = &trace[(i - 1 - lo) * WIDTH..][..WIDTH];
    let mut column = start + row[start..].iter().position(|&h| h == aln.score).unwrap();
    let mut j = (first(i - 1) + column as isize) as usize + 1;
    aln.s_end = j;
    while i > lo && j > 0 {
        let index = (i - 1 - lo) * WIDTH + column;
        let h = trace[index];
        if h == 0 {
            break;
        }
        let diagonal = if i > lo + 1 && j > 1 {
            trace[index - WIDTH]
        } else {
            0
        };
        let pair = score(query[i - 1], subject[j - 1]);
        if h == diagonal + pair {
            i -= 1;
            j -= 1;
            if query[i] == subject[j] && query[i] < 20 {
                aln.identities += 1;
            } else {
                aln.mismatches += 1;
            }
            if mask[i] {
                aln.masked_score += pair.max(0);
            }
            aln.length += 1;
        } else {
            // Prefer a pair, then up, then left. Search nearest first since
            // the affine recurrence opens a gap on a tie with continuation.
            // Either search visits at most WIDTH - 1 cells.
            let opening = |n: usize| h + OPEN + n as i32 * EXTEND;
            let mut up = 1..(i - lo).min(WIDTH - column);
            if let Some(n) = up.find(|&n| trace[index - n * (WIDTH - 1)] == opening(n)) {
                i -= n;
                column += n;
                aln.length += n;
            } else {
                let n = (1..j.min(column + 1))
                    .find(|&n| trace[index - n] == opening(n))
                    .unwrap();
                j -= n;
                column -= n;
                aln.length += n;
            }
            aln.gap_opens += 1;
        }
    }
    aln.q_start = i;
    aln.s_start = j;
    aln
}

#[cfg(test)]
mod tests {
    use super::super::{encode, low_complexity, ENCODE, X};
    use super::*;

    // Independent scalar oracle for short inputs. Carry the winning path's
    // statistics forward in ordinary subject columns. This avoids using
    // either the band's storage layout or its traceback implementation.
    fn scalar_alignment(q: &[u8], mask: &[bool], s: &[u8], x: usize, y: usize) -> Alignment {
        fn gap(cell: &Alignment, previous: &Alignment) -> Alignment {
            let mut a = if previous.score > cell.score - OPEN {
                previous.clone()
            } else {
                let mut a = cell.clone();
                a.score -= OPEN;
                a.gap_opens += 1;
                a
            };
            a.score -= EXTEND;
            a.length += 1;
            a
        }
        let mut row = vec![Alignment::default(); s.len() + 1];
        let mut up = row.clone();
        let mut best = Alignment::default();
        for (i, &aa) in q.iter().enumerate() {
            let mut diagonal = Alignment::default();
            let mut left = Alignment::default();
            for (j, &bb) in s.iter().enumerate() {
                let above = std::mem::take(&mut row[j + 1]);
                if (i + y).abs_diff(j + x) > RADIUS {
                    up[j] = Alignment::default();
                    left = Alignment::default();
                    diagonal = above;
                    continue;
                }
                up[j] = gap(&above, &up[j]);
                left = gap(&row[j], &left);
                let mut h = diagonal;
                diagonal = above;
                if h.score == 0 {
                    h.q_start = i;
                    h.s_start = j;
                }
                h.score += score(aa, bb);
                h.length += 1;
                if aa == bb && aa < 20 {
                    h.identities += 1;
                } else {
                    h.mismatches += 1;
                }
                if mask[i] {
                    h.masked_score += score(aa, bb).max(0);
                }
                for alternative in [&up[j], &left] {
                    if alternative.score > h.score {
                        h = alternative.clone();
                    }
                }
                if h.score > 0 {
                    if h.score > best.score {
                        best = h.clone();
                        best.q_end = i + 1;
                        best.s_end = j + 1;
                    }
                    row[j + 1] = h;
                }
            }
        }
        best
    }

    #[test]
    fn band_scores_and_traceback_match_scalar_paths_on_reused_storage() {
        let mut trace = Vec::new();
        let mut state = 42u32;
        let mut next = |n: u32| {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            (state >> 8) % n
        };
        for trial in 0..100 {
            let len = 10 + next(180) as usize;
            let q: Vec<_> = (0..len).map(|_| next(24) as u8).collect();
            let mask: Vec<_> = (0..len).map(|_| next(3) == 0).collect();
            let mut s = q.clone();
            for aa in &mut s {
                if next(4) == 0 {
                    *aa = next(24) as u8;
                }
            }
            let at = next(len as u32) as usize;
            let gap = next(25) as usize;
            s.splice(
                at..(at + gap / 2).min(len),
                (0..gap).map(|_| next(20) as u8),
            );
            let x = next(len as u32) as usize;
            let y = next(s.len() as u32) as usize;
            trace.fill(i32::MAX);
            assert_eq!(
                align(&q, &mask, &s, x, y, &mut trace),
                scalar_alignment(&q, &mask, &s, x, y),
                "trial {trial}"
            );
        }
    }

    #[test]
    fn tied_gaps_prefer_up_and_opening_over_continuation() {
        // Both directions can achieve 34. Going left would shorten the
        // alignment to 12 columns, skipping the masked match at index 4.
        let q = encode(b"WWGGFPFGAWW");
        let s = encode(b"WWPFDGFGGGWW");
        let mut mask = vec![false; q.len()];
        mask[4] = true;
        let mut trace = Vec::new();
        let a = align(&q, &mask, &s, 5, 5, &mut trace);
        assert_eq!((a.score, a.masked_score, a.length), (34, 6, 13));

        // A longer up gap also scores 26 but starts at subject offset 2.
        let q = encode(b"WFWFFADW");
        let s = encode(b"WGWWWDW");
        let a = align(&q, &mask[..q.len()], &s, 3, 3, &mut trace);
        assert_eq!((a.score, a.masked_score, a.s_start), (26, 1, 0));
    }

    #[test]
    fn wide_scores_and_equal_maxima_keep_the_first_cell_in_row_order() {
        let mut trace = Vec::new();
        let q = vec![ENCODE[b'W' as usize]; 2 * REACH + 2];
        let a = align(
            &q,
            &vec![false; q.len()],
            &q,
            REACH + 1,
            REACH + 1,
            &mut trace,
        );
        assert_eq!(a.score, 11 * (2 * REACH) as i32);
        assert_eq!(
            (a.q_start, a.q_end, a.s_start, a.s_end),
            (1, 1 + 2 * REACH, 0, 2 * REACH)
        );
    }

    #[test]
    fn traceback_stops_at_zero_and_prefers_a_pair_to_an_equally_good_gap() {
        // A/C scores zero. Either central A can be skipped for the same
        // score, but taking the pair first in traceback aligns the masked A.
        let q = encode(b"AWWWAAWWW");
        let s = encode(b"CWWWAWWW");
        let mut mask = vec![false; q.len()];
        mask[5] = true;
        let a = align(&q, &mask, &s, 4, 4, &mut Vec::new());
        assert_eq!((a.score, a.masked_score, a.gap_opens), (58, 4, 1));
        assert_eq!((a.q_start, a.q_end, a.s_start, a.s_end), (1, 9, 1, 8));
    }

    #[test]
    fn traceback_follows_affine_gaps_in_both_directions() {
        let q = encode(b"ACDEFGHIKGGGLMNPQRSTVWYACDEFGHIK");
        let s = encode(b"ACDEFGHIKLMNPQRSTVWYAAAACDEFGHIK");
        let a = align(&q, &low_complexity(&q), &s, 12, 9, &mut Vec::new());
        assert_eq!(a.score, 116 + 53 - 2 * (11 + 3));
        assert_eq!(
            (a.identities, a.mismatches, a.gap_opens, a.length),
            (29, 0, 2, 35)
        );
        assert_eq!((a.q_start, a.q_end, a.s_start, a.s_end), (0, 32, 0, 32));
    }

    #[test]
    fn long_ambiguous_flanks_preserve_offsets_and_bound_trace_storage() {
        let mut q = vec![X; 100_000];
        let mut s = vec![X; 150_000];
        let core = encode(b"ACDEFGHIKLMNPQRSTVWY");
        q[80_000..80_020].copy_from_slice(&core);
        s[130_000..130_020].copy_from_slice(&core);
        let mask = low_complexity(&q);
        assert!(!mask[80_000..80_020].contains(&true));
        let mut trace = Vec::new();
        let a = align(&q, &mask, &s, 80_005, 130_005, &mut trace);
        assert_eq!(a.score, 116);
        assert_eq!((a.q_start, a.q_end), (80_000, 80_020));
        assert_eq!((a.s_start, a.s_end), (130_000, 130_020));
        assert!(trace.len() <= WIDTH * 2 * REACH);
    }
}
