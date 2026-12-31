//! Banded affine Smith-Waterman scoring and traceback.

use super::{score, Alignment, ScoreRow, EXTEND, OPEN, SCORES};

const RADIUS: usize = 48;
const WIDTH: usize = 2 * RADIUS + 1;
const REACH: usize = 4096;
const LANES: usize = 8;

#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
const NARROW_LIMIT: usize = (i16::MAX as usize - (LANES - 1) * EXTEND as usize) / 11;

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
    // Best score through the previous column after extension costs, but
    // before charging OPEN. This is the carry between groups of columns.
    let mut horizontal = 0;
    let mut k = start;

    // Compute eight independent pair and vertical scores together.
    // Leave the right edge (no predecessor above) for the tail.
    // Keep independent maxima until the end of the row.
    let mut peaks = [0; LANES];
    let stop = end.min(WIDTH - 1);
    while k + LANES <= stop {
        let letters = &residues[k - start..][..LANES];
        let mut base = [0; LANES];
        let mut up = [0; LANES];
        for t in 0..LANES {
            let pair = previous[k + t] + i32::from(scores[letters[t] as usize]);
            up[t] = vertical[k + t + 1].max(previous[k + t + 1] - OPEN) - EXTEND;
            base[t] = pair.max(up[t]).max(0);
        }
        vertical[k..k + LANES].copy_from_slice(&up);

        // A gap from lane r to t costs OPEN + (t - r) * EXTEND.
        // Prefix maxima of base[r] + r * EXTEND give all eight left
        // scores in three steps, without a serial dependency per cell.
        let mut prefix = base;
        for (t, value) in prefix.iter_mut().enumerate() {
            *value += t as i32 * EXTEND;
        }
        for shift in [1, 2, 4] {
            let old = prefix;
            for t in shift..LANES {
                prefix[t] = old[t].max(old[t - shift]);
            }
        }
        let carry = horizontal - EXTEND;
        for t in 0..LANES {
            let left = carry.max(prefix[t]) - OPEN - t as i32 * EXTEND;
            row[k + t] = base[t].max(left);
            peaks[t] = peaks[t].max(base[t]);
        }
        horizontal = carry.max(prefix[LANES - 1]) - (LANES - 1) as i32 * EXTEND;
        k += LANES;
    }
    let mut high = peaks.into_iter().max().unwrap();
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

#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
#[inline]
fn narrow_row(
    previous: &[i16; WIDTH],
    vertical: &mut [i16; WIDTH + 1],
    row: &mut [i16; WIDTH],
    start: usize,
    residues: &[u8],
    scores: &ScoreRow,
) -> i16 {
    use std::arch::aarch64::*;
    let end = start + residues.len();
    let stop = end.min(WIDTH - 1);
    let mut k = start;
    let mut high;
    let mut horizontal;
    // SAFETY: NEON is enabled for this target. All loads and stores
    // use slices of at least the vector width, including the shifted
    // vertical inputs. Encoded subject letters fit in the 32-byte table.
    unsafe {
        let table = vld1q_s8_x2(scores.as_ptr());
        let zero = vdupq_n_s16(0);
        let gap = vdupq_n_s16(OPEN as i16);
        let step = vdupq_n_s16(EXTEND as i16);
        let rel: [i16; LANES] = std::array::from_fn(|i| (i as i32 * EXTEND) as i16);
        let offsets = vld1q_s16(rel.as_ptr());
        let penalty = vaddq_s16(gap, offsets);
        let span = vdupq_n_s16((LANES as i32 * EXTEND) as i16);
        // The carry already includes the first extension penalty.
        let mut carry = vnegq_s16(step);
        let mut peak = zero;
        while k + LANES <= stop {
            let letters = vld1_u8(residues[k - start..][..LANES].as_ptr());
            let sub = vmovl_s8(vqtbl2_s8(table, letters));
            let diagonal = vld1q_s16(previous[k..][..LANES].as_ptr());
            let above = vld1q_s16(previous[k + 1..][..LANES].as_ptr());
            let old = vld1q_s16(vertical[k + 1..][..LANES].as_ptr());
            let up = vsubq_s16(vmaxq_s16(old, vsubq_s16(above, gap)), step);
            vst1q_s16(vertical[k..][..LANES].as_mut_ptr(), up);
            let base = vmaxq_s16(zero, vmaxq_s16(up, vaddq_s16(diagonal, sub)));
            peak = vmaxq_s16(peak, base);
            // Prefix maxima include the offset-adjusted carry into
            // this block. The next block starts eight extensions later.
            let mut prefix = vaddq_s16(base, offsets);
            prefix = vmaxq_s16(prefix, vextq_s16::<7>(zero, prefix));
            prefix = vmaxq_s16(prefix, vextq_s16::<6>(zero, prefix));
            prefix = vmaxq_s16(prefix, vextq_s16::<4>(zero, prefix));
            let best = vmaxq_s16(prefix, carry);
            let score = vmaxq_s16(base, vsubq_s16(best, penalty));
            vst1q_s16(row[k..][..LANES].as_mut_ptr(), score);
            carry = vsubq_s16(vdupq_laneq_s16::<7>(best), span);
            k += LANES;
        }
        high = vmaxvq_s16(peak);
        horizontal = vgetq_lane_s16::<0>(carry) + EXTEND as i16;
    }
    for (k, &b) in (k..end).zip(&residues[k - start..]) {
        let pair = previous[k] + i16::from(scores[b as usize]);
        let above = previous.get(k + 1).copied().unwrap_or(0);
        let up = vertical[k + 1].max(above - OPEN as i16) - EXTEND as i16;
        vertical[k] = up;
        let base = pair.max(up).max(0);
        row[k] = base.max(horizontal - (OPEN + EXTEND) as i16);
        horizontal = (horizontal - EXTEND as i16).max(base);
        high = high.max(base);
    }
    high
}

#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
const BYTE_LANES: usize = 16;
#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
const BYTE_LIMIT: i32 = i8::MAX as i32 - (BYTE_LANES as i32 - 1) * EXTEND;

// Same prefix scan as narrow_row, with saturating additions. Only rows
// with peaks at most BYTE_LIMIT are used for traceback. If an addition
// saturates, the peak before adding lane offsets already exceeds that
// limit and the entire result will be discarded.
#[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
#[inline]
fn byte_row(
    previous: &[i8; WIDTH],
    vertical: &mut [i8; WIDTH + 1],
    row: &mut [i8; WIDTH],
    start: usize,
    residues: &[u8],
    scores: &ScoreRow,
) -> i8 {
    use std::arch::aarch64::*;
    let end = start + residues.len();
    let stop = end.min(WIDTH - 1);
    let mut k = start;
    let mut high;
    let mut horizontal;
    // SAFETY: NEON is enabled for this target. All loads and stores
    // use slices of at least the vector width, including the shifted
    // vertical inputs. Encoded subject letters fit in the 32-byte table.
    unsafe {
        let table = vld1q_s8_x2(scores.as_ptr());
        let zero = vdupq_n_s8(0);
        let gap = vdupq_n_s8(OPEN as i8);
        let step = vdupq_n_s8(EXTEND as i8);
        let rel: [i8; BYTE_LANES] = std::array::from_fn(|i| (i as i32 * EXTEND) as i8);
        let offsets = vld1q_s8(rel.as_ptr());
        let penalty = vaddq_s8(gap, offsets);
        let span = vdupq_n_s8((BYTE_LANES as i32 * EXTEND) as i8);
        // The carry already includes the first extension penalty.
        let mut carry = vnegq_s8(step);
        let mut peak = zero;
        while k + BYTE_LANES <= stop {
            let letters = vld1q_u8(residues[k - start..][..BYTE_LANES].as_ptr());
            let sub = vqtbl2q_s8(table, letters);
            let diagonal = vld1q_s8(previous[k..][..BYTE_LANES].as_ptr());
            let above = vld1q_s8(previous[k + 1..][..BYTE_LANES].as_ptr());
            let old = vld1q_s8(vertical[k + 1..][..BYTE_LANES].as_ptr());
            let up = vsubq_s8(vmaxq_s8(old, vsubq_s8(above, gap)), step);
            vst1q_s8(vertical[k..][..BYTE_LANES].as_mut_ptr(), up);
            let base = vmaxq_s8(zero, vmaxq_s8(up, vqaddq_s8(diagonal, sub)));
            peak = vmaxq_s8(peak, base);

            let mut prefix = vqaddq_s8(base, offsets);
            prefix = vmaxq_s8(prefix, vextq_s8::<15>(zero, prefix));
            prefix = vmaxq_s8(prefix, vextq_s8::<14>(zero, prefix));
            prefix = vmaxq_s8(prefix, vextq_s8::<12>(zero, prefix));
            prefix = vmaxq_s8(prefix, vextq_s8::<8>(zero, prefix));
            let best = vmaxq_s8(prefix, carry);
            let score = vmaxq_s8(base, vsubq_s8(best, penalty));
            vst1q_s8(row[k..][..BYTE_LANES].as_mut_ptr(), score);
            carry = vsubq_s8(vdupq_laneq_s8::<15>(best), span);
            k += BYTE_LANES;
        }
        high = vmaxvq_s8(peak);
        horizontal = vgetq_lane_s8::<0>(carry) + EXTEND as i8;
    }
    for (k, &b) in (k..end).zip(&residues[k - start..]) {
        let pair = previous[k].saturating_add(scores[b as usize]);
        let above = previous.get(k + 1).copied().unwrap_or(0);
        let up = vertical[k + 1].max(above - OPEN as i8) - EXTEND as i8;
        vertical[k] = up;
        let base = pair.max(up).max(0);
        row[k] = base.max(horizontal - (OPEN + EXTEND) as i8);
        horizontal = (horizontal - EXTEND as i8).max(base);
        high = high.max(base);
    }
    high
}

// Reuse traceback storage independently for common short alignments
// and those needing the full score range.
#[derive(Default)]
pub(super) struct Trace {
    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    narrow: Vec<i16>,
    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    bytes: Vec<i8>,
    wide: Vec<i32>,
}

#[derive(Clone, Copy)]
struct Band<'a> {
    query: &'a [u8],
    mask: &'a [bool],
    subject: &'a [u8],
    q: usize,
    s: usize,
    lo: usize,
    hi: usize,
}

impl<'a> Band<'a> {
    fn new(query: &'a [u8], mask: &'a [bool], subject: &'a [u8], q: usize, s: usize) -> Self {
        let query_len = query.len();
        let subject_len = subject.len();
        let lo = q.saturating_sub(REACH.min(s + RADIUS));
        let hi = query_len.min(q + REACH.min(subject_len - s + RADIUS));
        Self {
            query,
            mask,
            subject,
            q,
            s,
            lo,
            hi,
        }
    }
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
    seed_score: i32,
    trace: &mut Trace,
) -> Alignment {
    let band = Band::new(query, mask, subject, q, s);

    #[cfg(not(all(target_arch = "aarch64", target_feature = "neon")))]
    let _ = seed_score;
    // At most one pair per row or subject letter, with a maximum
    // increment of 11. Leave headroom for the seven prefix offsets.
    // Vertical gap scores are bounded below by -OPEN - EXTEND.
    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    {
        let pairs = (band.hi - band.lo).min(subject.len());
        if pairs <= NARROW_LIMIT {
            // Try bytes on bands with room for a full row, leaving half
            // of the range for improvements over the ungapped seed.
            // Only the row peaks decide whether the result is exact.
            if pairs >= WIDTH && seed_score <= BYTE_LIMIT / 2 {
                if let Some(a) = traceback(band, &mut trace.bytes, byte_row, BYTE_LIMIT) {
                    return a;
                }
            }
            return traceback(band, &mut trace.narrow, narrow_row, i32::MAX).unwrap();
        }
    }
    traceback(band, &mut trace.wide, score_row, i32::MAX).unwrap()
}

// Every score width uses the same traceback and tie breaking.
// Keep vector constants local to each width instead of inlining all
// three scoring loops into the same caller.
#[cfg_attr(all(target_arch = "aarch64", target_feature = "neon"), inline(never))]
fn traceback<S: Copy + Default + Into<i32>>(
    band: Band<'_>,
    trace: &mut Vec<S>,
    score_row: impl Fn(&[S; WIDTH], &mut [S; WIDTH + 1], &mut [S; WIDTH], usize, &[u8], &ScoreRow) -> S,
    limit: i32,
) -> Option<Alignment> {
    let Band {
        query,
        mask,
        subject,
        q,
        s,
        lo,
        hi,
    } = band;
    let cells = (hi - lo) * WIDTH;
    if trace.len() < cells {
        trace.resize(cells, S::default());
    }
    let mut previous = &[S::default(); WIDTH];
    let mut vertical = [S::default(); WIDTH + 1];
    let mut aln = Alignment::default();
    let first = |i: usize| s as isize + i as isize - q as isize - RADIUS as isize;
    for (i, row) in (lo..hi).zip(trace.as_chunks_mut::<WIDTH>().0) {
        let start = (-first(i)).max(0) as usize;
        let end = (subject.len() as isize - first(i)).min(WIDTH as isize) as usize;
        // The next row can start one column earlier. Clear its diagonal
        // predecessor even when reusing an old traceback buffer.
        if start > 0 {
            row[start - 1] = S::default();
        }
        let scores = &SCORES[query[i] as usize];
        let residues = &subject[first(i).max(0) as usize..][..end - start];
        let high: i32 = score_row(previous, &mut vertical, row, start, residues, scores).into();
        previous = row;
        // A horizontal gap cannot improve on the best score in its row.
        // Keep the first winning row and resolve the column tie just once.
        if high > aln.score {
            if high > limit {
                return None;
            }
            aln.score = high;
            aln.q_end = i + 1;
        }
    }
    if aln.score == 0 {
        return Some(aln);
    }

    let mut i = aln.q_end;
    let start = (-first(i - 1)).max(0) as usize;
    let row = &trace[(i - 1 - lo) * WIDTH..][..WIDTH];
    let mut column = start
        + row[start..]
            .iter()
            .position(|&h| h.into() == aln.score)
            .unwrap();
    let mut j = (first(i - 1) + column as isize) as usize + 1;
    aln.s_end = j;
    while i > lo && j > 0 {
        let index = (i - 1 - lo) * WIDTH + column;
        let h: i32 = trace[index].into();
        if h == 0 {
            break;
        }
        let diagonal = if i > lo + 1 && j > 1 {
            trace[index - WIDTH].into()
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
            if let Some(n) = up.find(|&n| trace[index - n * (WIDTH - 1)].into() == opening(n)) {
                i -= n;
                column += n;
                aln.length += n;
            } else {
                let n = (1..j.min(column + 1))
                    .find(|&n| trace[index - n].into() == opening(n))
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
    Some(aln)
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
        let mut trace = Trace::default();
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
            trace.wide.fill(i32::MAX);
            #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
            {
                trace.narrow.fill(i16::MAX);
                trace.bytes.fill(i8::MAX);
            }
            let expected = scalar_alignment(&q, &mask, &s, x, y);
            assert_eq!(
                align(&q, &mask, &s, x, y, 0, &mut trace),
                expected,
                "trial {trial}"
            );
            // Exercise the portable scorer on NEON builds too.
            let band = Band::new(&q, &mask, &s, x, y);
            assert_eq!(
                traceback(band, &mut trace.wide, score_row, i32::MAX).unwrap(),
                expected,
                "wide trial {trial}"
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
        let mut trace = Trace::default();
        let a = align(&q, &mask, &s, 5, 5, 0, &mut trace);
        assert_eq!((a.score, a.masked_score, a.length), (34, 6, 13));

        // A longer up gap also scores 26 but starts at subject offset 2.
        let q = encode(b"WFWFFADW");
        let s = encode(b"WGWWWDW");
        let a = align(&q, &mask[..q.len()], &s, 3, 3, 0, &mut trace);
        assert_eq!((a.score, a.masked_score, a.s_start), (26, 1, 0));
    }

    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    #[test]
    fn maximum_scoring_pairs_cross_the_narrow_limit_without_saturation() {
        assert_eq!(SCORES.iter().flatten().copied().max(), Some(11));
        let mut trace = Trace::default();
        for len in [NARROW_LIMIT, NARROW_LIMIT + 1, NARROW_LIMIT - 1] {
            let query = vec![ENCODE[b'W' as usize]; len];
            let mask = vec![false; len];
            // Put the best diagonal in the last lane of its block.
            let x = len / 2 + LANES - 1;
            let y = len / 2;
            let a = align(&query, &mask, &query, x, y, 0, &mut trace);
            assert_eq!(a.score, 11 * len as i32);
            assert_eq!((a.q_start, a.q_end, a.s_start, a.s_end), (0, len, 0, len));
            assert_eq!(a.identities, len);
            assert_eq!(trace.narrow.len(), NARROW_LIMIT * WIDTH);
            if len == NARROW_LIMIT {
                assert!(trace.wide.is_empty());
            }
            if len > NARROW_LIMIT {
                assert_eq!(trace.wide.len(), len * WIDTH);
            }
        }
    }

    #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
    #[test]
    fn byte_scores_retry_only_above_the_exact_prefix_limit() {
        let (x, y) = (80 + BYTE_LANES - 1, 80);
        for (n, extra) in [(10, 0), (10, 2), (10, 3), (11, 0), (14, 0)] {
            let mut trace = Trace::default();
            let mut query = vec![X; 161];
            let mut subject = vec![X; 161];
            query[45..45 + n].fill(ENCODE[b'W' as usize]);
            subject[45..45 + n].fill(ENCODE[b'W' as usize]);
            if extra > 0 {
                query[45 + n] = ENCODE[b'I' as usize];
                subject[45 + n] = ENCODE[if extra == 2 { b'L' } else { b'V' } as usize];
            }
            let mask = vec![false; query.len()];
            let a = align(&query, &mask, &subject, x, y, 0, &mut trace);
            assert_eq!(a.score, n as i32 * 11 + extra);
            assert!(!trace.bytes.is_empty());
            assert_eq!(trace.narrow.is_empty(), a.score <= BYTE_LIMIT);
            assert_eq!(a, scalar_alignment(&query, &mask, &subject, x, y));
            let mut direct = Trace::default();
            assert_eq!(a, align(&query, &mask, &subject, x, y, 200, &mut direct));
            assert!(direct.bytes.is_empty());
        }
    }

    #[test]
    fn wide_scores_and_equal_maxima_keep_the_first_cell_in_row_order() {
        let mut trace = Trace::default();
        let q = vec![ENCODE[b'W' as usize]; 2 * REACH + 2];
        let a = align(
            &q,
            &vec![false; q.len()],
            &q,
            REACH + 1,
            REACH + 1,
            0,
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
        let a = align(&q, &mask, &s, 4, 4, 0, &mut Trace::default());
        assert_eq!((a.score, a.masked_score, a.gap_opens), (58, 4, 1));
        assert_eq!((a.q_start, a.q_end, a.s_start, a.s_end), (1, 9, 1, 8));
    }

    #[test]
    fn traceback_follows_affine_gaps_in_both_directions() {
        let q = encode(b"ACDEFGHIKGGGLMNPQRSTVWYACDEFGHIK");
        let s = encode(b"ACDEFGHIKLMNPQRSTVWYAAAACDEFGHIK");
        let a = align(&q, &low_complexity(&q), &s, 12, 9, 0, &mut Trace::default());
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
        let mut trace = Trace::default();
        let a = align(&q, &mask, &s, 80_005, 130_005, 0, &mut trace);
        assert_eq!(a.score, 116);
        assert_eq!((a.q_start, a.q_end), (80_000, 80_020));
        assert_eq!((a.s_start, a.s_end), (130_000, 130_020));
        assert!(trace.wide.len() <= WIDTH * 2 * REACH);
        #[cfg(all(target_arch = "aarch64", target_feature = "neon"))]
        assert!(trace.narrow.is_empty());
    }
}
