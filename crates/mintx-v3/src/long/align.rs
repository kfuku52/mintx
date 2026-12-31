//! Anchor-guided global edit alignments for nearly coextensive inserts.
//! Trace back only between exact matches. Refuse large unanchored gaps,
//! including stretches consistent with a separate exon.
use super::Platform;
use std::cmp::Ordering;

pub(super) const MAX_RUN: usize = 6;

// Accepted insertions fit beside the offset. A rejected traceback can still
// leave a longer insertion in the edit list, so keep that whole record boxed.
#[derive(Clone, Debug)]
pub(super) enum Change {
    Base(usize, u8),
    Inline(usize, u8, [u8; MAX_RUN]),
    Long(Box<(usize, Box<[u8]>)>),
}

// Compare the logical edits, including the exact slice (zeros are data).
#[derive(Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Edit<'a> {
    // Insert before offset. Insertion events precede votes at that base.
    Insert(usize, &'a [u8]),
    Base(usize, u8), // zero denotes a deletion
}

impl Change {
    // Keep the payload copy and fallback allocation out of the gap's stack frame.
    #[inline(never)]
    pub(super) fn insert(pos: usize, seq: &[u8]) -> Self {
        if seq.len() > MAX_RUN {
            return Self::Long(Box::new((pos, seq.into())));
        }
        let mut bases = [0; MAX_RUN];
        bases[..seq.len()].copy_from_slice(seq);
        Self::Inline(pos, seq.len() as u8, bases)
    }

    pub(super) fn view(&self) -> Edit<'_> {
        match self {
            Self::Base(pos, b) => Edit::Base(*pos, *b),
            Self::Inline(pos, len, bases) => Edit::Insert(*pos, &bases[..*len as usize]),
            Self::Long(record) => Edit::Insert(record.0, &record.1),
        }
    }

    pub(super) fn shifted(mut self, offset: usize) -> Self {
        let pos = match &mut self {
            Self::Base(pos, _) | Self::Inline(pos, ..) => pos,
            Self::Long(record) => &mut record.0,
        };
        *pos += offset;
        self
    }
}

impl PartialEq for Change {
    fn eq(&self, other: &Self) -> bool {
        self.view() == other.view()
    }
}

impl Eq for Change {}

impl Ord for Change {
    fn cmp(&self, other: &Self) -> Ordering {
        self.view().cmp(&other.view())
    }
}

impl PartialOrd for Change {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

pub(super) fn consensus(template: &[u8], changes: Vec<Change>, voters: usize) -> Vec<u8> {
    partial_consensus(template, changes, voters, &[])
}

pub(super) fn partial_consensus(
    template: &[u8],
    mut changes: Vec<Change>,
    voters: usize,
    partial: &[std::ops::Range<usize>],
) -> Vec<u8> {
    changes.sort_unstable();
    let mut result = Vec::with_capacity(template.len());
    let mut calls = Vec::new();
    let mut i = 0;
    while i < changes.len() {
        let mut j = i + 1;
        while j < changes.len() && changes[j] == changes[i] {
            j += 1;
        }
        // Missing flanks abstain. An insertion before the last base + 1
        // is also observable at the boundary of a covered interval.
        let missing = partial
            .iter()
            .filter(|range| match changes[i].view() {
                Edit::Base(pos, _) => !range.contains(&pos),
                Edit::Insert(pos, _) => pos < range.start || pos > range.end,
            })
            .count();
        if j - i > (voters - missing) / 2 {
            calls.push(&changes[i]);
        }
        i = j;
    }
    calls.sort_by_key(|event| match event.view() {
        Edit::Insert(i, _) => (i, 0),
        Edit::Base(i, _) => (i, 1),
    });
    let mut start = 0;
    for call in calls {
        match call.view() {
            Edit::Insert(pos, seq) => {
                result.extend_from_slice(&template[start..pos]);
                result.extend_from_slice(seq);
                start = pos;
            }
            Edit::Base(pos, base) => {
                result.extend_from_slice(&template[start..pos]);
                if base != 0 {
                    result.push(base);
                }
                start = pos + 1;
            }
        }
    }
    result.extend_from_slice(&template[start..]);
    result
}

#[derive(Default)]
pub(super) struct Aligner {
    trace: Vec<Trace>,
    // Only allocate on the first gap that needs a trace.
    matches: Option<Box<[u64; 256]>>,
    edits: Vec<Change>,
}

pub(super) struct Overlap {
    pub score: usize,
    pub range: std::ops::Range<usize>,
    pub edits: Vec<Change>,
}

// One bit per column. Only mismatches consult the diagonal mask.
// Up/down are vertical distance changes of +1/-1. The next strip
// needs both signs.
#[derive(Clone, Copy, Default)]
struct Trace {
    diagonal: u64,
    up: u64,
    down: u64,
    left: u64,
}

// Myers bit-vector recurrence for a strip of at most 64 columns. The
// horizontal differences of row zero are all +1. At column zero every
// vertical difference is +1. Later strips inherit the actual left edge.
fn strip(
    a: &[u8],
    b: &[u8],
    previous: Option<&[Trace]>,
    rows: &mut [Trace],
    matches: &mut [u64; 256],
) -> isize {
    for (j, &y) in b.iter().enumerate() {
        matches[y as usize] |= 1 << j;
    }
    let (mut plus, mut minus) = (!0u64, 0u64);
    for (i, (&x, row)) in a.iter().zip(rows).enumerate() {
        let (inc, dec) = previous.map_or((1, 0), |edge| (edge[i].up >> 63, edge[i].down >> 63));
        let equal = matches[x as usize];
        // A decreasing left edge carries into the low bit of the sum.
        let seeds = equal | dec;
        let propagate = ((seeds & plus).wrapping_add(plus) ^ plus) | seeds;
        let up = minus | !(propagate | plus);
        let down = plus & propagate;
        // A mismatch can take the diagonal iff the distance rose by
        // one across the previous horizontal and current vertical steps.
        let diagonal = (plus & !(up | down)) | (up & !(plus | minus));
        let vertical = equal | minus;
        let rise = (up << 1) | inc;
        let fall = (down << 1) | dec;
        plus = fall | !(vertical | rise);
        minus = rise & vertical;
        *row = Trace {
            diagonal,
            up,
            down,
            left: plus,
        };
    }
    // Clear just the bytes set by this strip. Even a one-column gap
    // otherwise needs a fresh 2 KiB table. Restore it before the caller
    // can reject a score or abandon traceback.
    for &y in b {
        matches[y as usize] = 0;
    }
    let valid = u64::MAX >> (64 - b.len());
    (plus & valid).count_ones() as isize - (minus & valid).count_ones() as isize
}

// Count equal bytes from either end. A differing word still contains
// a partial match. Explicit byte order keeps the bit scan portable.
fn matching_end<const BACK: bool>(a: &[u8], b: &[u8]) -> usize {
    let limit = a.len().min(b.len());
    let mut done = 0;
    while limit - done >= 8 {
        let word = |s: &[u8]| {
            let at = if BACK { s.len() - done - 8 } else { done };
            u64::from_le_bytes(*s[at..].first_chunk::<8>().unwrap())
        };
        let diff = word(a) ^ word(b);
        if diff != 0 {
            let same = if BACK {
                diff.leading_zeros()
            } else {
                diff.trailing_zeros()
            };
            return done + same as usize / 8;
        }
        done += 8;
    }
    let at = |s: &[u8], i: usize| if BACK { s[s.len() - 1 - i] } else { s[i] };
    while done < limit && at(a, done) == at(b, done) {
        done += 1;
    }
    done
}

impl Aligner {
    // The terminal anchors estimate how much sequence is missing from
    // each end. Try both flanks, then retry between well separated anchors
    // if the ends disagree (e.g. residual adapters).
    pub fn overlap(
        &mut self,
        target: &[u8],
        query: &[u8],
        anchors: &[(usize, usize)],
        k: usize,
        platform: Platform,
        clip: (usize, usize),
    ) -> Option<Overlap> {
        let &(a, b) = anchors.first()?;
        let &(x, y) = anchors.last()?;
        if x < a + k || y < b + k {
            return None;
        }
        let u = target.len() - x - k;
        let v = query.len() - y - k;
        for (prefix, suffix) in [(a.min(b), u.min(v)), (0, 0)] {
            let left = (a - prefix, b - prefix);
            let right = (u - suffix, v - suffix);
            let ct = left.0 + right.0;
            let cq = left.1 + right.1;
            if ct > clip.0 || cq > clip.1 {
                break;
            }
            let mut local = Vec::with_capacity(anchors.len());
            for &(i, j) in anchors {
                if i > x || j > y {
                    return None;
                }
                local.push((i.checked_sub(left.0)?, j.checked_sub(left.1)?));
            }
            let range = left.0..target.len() - right.0;
            if let Some((score, edits)) = self.align(
                &target[range.clone()],
                &query[left.1..query.len() - right.1],
                &local,
                k,
                platform,
            ) {
                return Some(Overlap {
                    score: score + ct + cq,
                    range,
                    edits,
                });
            }
        }
        None
    }

    // Coordinates are zero-based starts of exact matches in the template
    // and the oriented query. Overlapping anchors only contribute once.
    pub fn align(
        &mut self,
        template: &[u8],
        query: &[u8],
        anchors: &[(usize, usize)],
        k: usize,
        platform: Platform,
    ) -> Option<(usize, Vec<Change>)> {
        let limit = match platform {
            Platform::PacBio => 3,
            Platform::Auto => 12,
            Platform::OntCdna => 18,
            Platform::OntDrna => 22,
        };
        let budget = template.len().max(query.len()) * limit / 100;
        if template.len().abs_diff(query.len()) > budget {
            return None;
        }
        self.edits.clear();
        let (mut left, mut right, mut score, mut matches) = (0, 0, 0, 0);
        for &(a, b) in anchors {
            if a < left || b < right {
                continue;
            }
            let delta = self.gap(&template[left..a], &query[right..b], left, limit)?;
            score += delta;
            if score > budget {
                return None;
            }
            left = a + k;
            right = b + k;
            matches += 1;
        }
        if matches < 2 {
            return None;
        }
        score += self.gap(&template[left..], &query[right..], left, limit)?;
        if score > budget {
            return None;
        }
        Some((score, self.edits.clone()))
    }

    // Clip noisy molecules to runs of non-overlapping anchors. A rejected
    // gap breaks the run. Column votes are limited to accepted blocks. Also
    // return their outer span in query coordinates for local path support.
    pub(super) fn blocks(
        &mut self,
        template: &[u8],
        query: &[u8],
        anchors: &[(usize, usize)],
        k: usize,
    ) -> Option<(Vec<Overlap>, std::ops::Range<usize>)> {
        let mut blocks = Vec::new();
        let mut span = 0..0;
        let mut finish = |start: (usize, usize),
                          end: (usize, usize),
                          count: usize,
                          score: usize,
                          edits: &mut Vec<Change>| {
            let len = end.0 - start.0;
            if count >= 3 && len >= 90 && score * 4 <= len {
                if blocks.is_empty() {
                    span.start = start.1;
                }
                span.end = end.1;
                blocks.push(Overlap {
                    range: start.0..end.0,
                    score,
                    edits: std::mem::take(edits),
                });
            }
            edits.clear();
        };
        self.edits.clear();
        let (mut start, mut x, mut y, mut count, mut cost) = ((0, 0), 0, 0, 0, 0);
        for &(a, b) in anchors {
            if a < x || b < y {
                continue;
            }
            let mark = self.edits.len();
            let gap = if count == 0 {
                None
            } else {
                self.gap(&template[x..a], &query[y..b], x, 28)
            };
            if let Some(delta) = gap {
                cost += delta;
            } else {
                // Traceback can reject a long edit run after recording edits.
                self.edits.truncate(mark);
                finish(start, (x, y), count, cost, &mut self.edits);
                start = (a, b);
                cost = 0;
                count = 0;
            }
            x = a + k;
            y = b + k;
            count += 1;
        }
        finish(start, (x, y), count, cost, &mut self.edits);
        (!blocks.is_empty()).then_some((blocks, span))
    }

    // Validate only the short interval between two exact flanks.
    pub(super) fn small_patch(&mut self, original: &[u8], patch: &[u8]) -> bool {
        self.edits.clear();
        self.gap(original, patch, 0, 18)
            .is_some_and(|score| score <= 6)
    }

    fn gap(&mut self, a: &[u8], b: &[u8], start: usize, limit: usize) -> Option<usize> {
        if a == b {
            return Some(0);
        }
        let (n, m) = (a.len(), b.len());
        let size = n.max(m);
        if size > 384 || n.abs_diff(m) > 4 + (size / 12).min(12) {
            return None;
        }
        let band = 4 + size * (limit + 4) / 100;
        if n.abs_diff(m) > band {
            return None;
        }
        // Traceback always takes an exact diagonal before any tied edit.
        // Drop that suffix only after fixing the original limits and band.
        let suffix = matching_end::<true>(a, b);
        let (n, m) = (n - suffix, m - suffix);
        let (a, b) = (&a[..n], &b[..m]);
        // The last remaining bases differ. If one edit leaves identical
        // prefixes, it is the only possible last step of a unit-cost trace.
        // Stripping the suffix first keeps indels left-aligned in repeats.
        let prefix = matching_end::<false>(a, b);
        if n == m && prefix == n - 1 {
            self.edits.push(Change::Base(start + (n - 1), b[m - 1]));
            return Some(1);
        }
        if n == m + 1 && prefix == m {
            self.edits.push(Change::Base(start + m, 0));
            return Some(1);
        }
        if m == n + 1 && prefix == n {
            self.edits.push(Change::insert(start + n, &b[n..]));
            return Some(1);
        }
        // If only the ends of the remaining interval differ, two
        // substitutions are optimal and win any tie with a pair of gaps.
        if n == m && a[prefix + 1..n - 1] == b[prefix + 1..m - 1] {
            self.edits.push(Change::Base(start + (n - 1), b[n - 1]));
            self.edits.push(Change::Base(start + prefix, b[prefix]));
            return Some(2);
        }

        // Removing a shared prefix preserves the edit distance of every
        // pair of prefixes ending beyond it. Store just that rectangle.
        // Sum horizontal changes from D[n,prefix] = n - prefix.
        // Check the original band before emitting any edits.
        let height = n - prefix;
        let cells = height * (m - prefix).div_ceil(64);
        if self.trace.len() < cells {
            self.trace.resize(cells, Trace::default());
        }
        let matches = self.matches.get_or_insert_with(|| Box::new([0; 256]));
        let mut distance = height as isize;
        for (block, columns) in b[prefix..].chunks(64).enumerate() {
            let (done, rest) = self.trace.split_at_mut(block * height);
            let previous = (block != 0).then(|| &done[done.len() - height..]);
            distance += strip(
                &a[prefix..],
                columns,
                previous,
                &mut rest[..height],
                matches,
            );
        }
        let score = distance as usize;
        if score > band {
            return None;
        }
        let (mut i, mut j) = (n, m);
        let mut run = 0;
        let cell = |i: usize, j: usize| {
            let column = j - prefix - 1;
            let row = i - prefix - 1;
            (
                self.trace[column / 64 * height + row],
                1u64 << (column % 64),
            )
        };
        while i > prefix && j > prefix {
            // Exact diagonals win ties, even across the prefix boundary.
            if a[i - 1] == b[j - 1] {
                let matched = matching_end::<true>(&a[..i], &b[..j]);
                i -= matched;
                j -= matched;
                run = 0;
                continue;
            }
            let (row, bit) = cell(i, j);
            if row.diagonal & bit != 0 {
                i -= 1;
                j -= 1;
                self.edits.push(Change::Base(start + i, b[j]));
                run += 1;
            } else if row.up & bit != 0 {
                i -= 1;
                self.edits.push(Change::Base(start + i, 0));
                run += 1;
            } else {
                let end = j;
                while j > prefix {
                    let (row, bit) = cell(i, j);
                    if row.left & bit == 0 {
                        break;
                    }
                    j -= 1;
                }
                self.edits.push(Change::insert(start + i, &b[j..end]));
                run += end - j;
            }
            if run > MAX_RUN {
                return None;
            }
        }
        // The shorter remainder is now a prefix of the longer one, so
        // the distance is exactly the length difference. Keep sliding
        // through matching repeats. A mismatch can only shorten the
        // longer side. As in the matrix, group consecutive left steps.
        while i != j {
            if i > 0 && j > 0 && a[i - 1] == b[j - 1] {
                i -= 1;
                j -= 1;
                run = 0;
            } else if i > j {
                i -= 1;
                self.edits.push(Change::Base(start + i, 0));
                run += 1;
            } else {
                self.edits.push(Change::insert(start + i, &b[i..j]));
                run += j - i;
                j = i;
            }
            if run > MAX_RUN {
                return None;
            }
        }
        Some(score)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Full edit matrix, without a band, sentinels, row pruning or reused storage.
    // Trace ties in priority order, including edits emitted before a run fails.
    fn complete_gap<'a>(
        a: &[u8],
        b: &'a [u8],
        start: usize,
        limit: usize,
        edits: &mut Vec<Edit<'a>>,
    ) -> Option<usize> {
        if a == b {
            return Some(0);
        }
        let (mut i, mut j) = (a.len(), b.len());
        let size = i.max(j);
        if size > 384 || i.abs_diff(j) > 4 + (size / 12).min(12) {
            return None;
        }
        let mut d = vec![vec![0; j + 1]; i + 1];
        for (x, row) in d.iter_mut().enumerate() {
            row[0] = x;
        }
        for y in 1..=j {
            d[0][y] = y;
            for x in 1..=i {
                d[x][y] = (d[x - 1][y - 1] + usize::from(a[x - 1] != b[y - 1]))
                    .min(d[x - 1][y] + 1)
                    .min(d[x][y - 1] + 1);
            }
        }
        let score = d[i][j];
        if score > 4 + size * (limit + 4) / 100 {
            return None;
        }
        let mut run = 0;
        while (i, j) != (0, 0) {
            if i > 0 && j > 0 && a[i - 1] == b[j - 1] {
                i -= 1;
                j -= 1;
                run = 0;
            } else if i > 0 && j > 0 && d[i - 1][j - 1] < d[i][j] {
                i -= 1;
                j -= 1;
                edits.push(Edit::Base(start + i, b[j]));
                run += 1;
            } else if i > 0 && d[i - 1][j] < d[i][j] {
                i -= 1;
                edits.push(Edit::Base(start + i, 0));
                run += 1;
            } else {
                let end = j;
                while j > 0 && d[i][j - 1] < d[i][j] {
                    j -= 1;
                }
                edits.push(Edit::Insert(start + i, &b[j..end]));
                run += end - j;
            }
            if run > 6 {
                return None;
            }
        }
        Some(score)
    }

    fn check_gap(aligner: &mut Aligner, a: &[u8], b: &[u8], start: usize, limit: usize) {
        aligner.edits.clear();
        aligner.edits.push(Change::Base(0, b'N'));
        let mut expected = vec![Edit::Base(0, b'N')];
        let score = complete_gap(a, b, start, limit, &mut expected);
        let actual = aligner.gap(a, b, start, limit);
        let edits: Vec<_> = aligner.edits.iter().map(Change::view).collect();
        assert_eq!(
            (actual, edits),
            (score, expected),
            "start {start}, limit {limit}, a {a:?}, b {b:?}"
        );
    }

    #[test]
    fn insertions_preserve_bytes_lengths_and_full_offsets() {
        let bytes: Vec<_> = (0..=u8::MAX).cycle().take(65_537).collect();
        for seq in bytes[..256]
            .chunks(MAX_RUN)
            .chain([&bytes[..0], &bytes[1..8], &bytes])
        {
            let change = Change::insert(7, seq);
            let shifted = change.clone().shifted(usize::MAX - 7);
            assert_eq!(shifted.view(), Edit::Insert(usize::MAX, seq));
            assert_eq!(change.view(), Edit::Insert(7, seq));
        }
    }

    #[test]
    fn edits_order_by_kind_then_offset_then_exact_bytes() {
        let seqs: &[&[u8]] = &[
            b"",
            b"\0",
            b"\0\0",
            b"A",
            b"A\0",
            b"AAAAAA",
            b"AAAAAA\0",
            b"AAAAAAB",
            b"B",
            b"\xff",
        ];
        let mut edits = vec![
            Change::Base(0, 0),
            Change::insert(0, b"\xff"),
            Change::Base(0, 1),
        ];
        for &a in seqs.iter().rev() {
            let change = Change::insert(usize::MAX, a);
            for &b in seqs {
                let other = Change::insert(usize::MAX, b);
                assert_eq!(change == other, a == b);
                assert_eq!(change.cmp(&other), a.cmp(b));
            }
            edits.push(change);
        }
        edits.sort_unstable();
        assert_eq!(edits[0].view(), Edit::Insert(0, b"\xff"));
        for (i, &seq) in seqs.iter().enumerate() {
            assert_eq!(edits[i + 1].view(), Edit::Insert(usize::MAX, seq));
        }
        assert_eq!(
            edits[1 + seqs.len()..],
            [Change::Base(0, 0), Change::Base(0, 1)]
        );
    }

    #[test]
    fn rejected_insertions_keep_the_entire_ordered_trace() {
        let mut aligner = Aligner::default();
        let start = usize::MAX - 144;
        let a = [b'A'; 144];
        for len in [6, 7, 16] {
            let inserted = &b"\xff\0CC\0GTTCCGGTT\0C"[..len];
            let mut b = a.to_vec();
            b[112] = b'G';
            b.splice(30..30, inserted.iter().copied());
            aligner.edits.clear();
            assert_eq!(
                aligner.gap(&a, &b, start, 28),
                (len == 6).then_some(len + 1)
            );
            let edits: Vec<_> = aligner.edits.iter().map(Change::view).collect();
            assert_eq!(
                edits,
                [
                    Edit::Base(start + 112, b'G'),
                    Edit::Insert(start + 30, inserted)
                ]
            );
        }
    }

    #[test]
    fn exhaustive_short_gaps_match_ordered_trace() {
        // The high bit marks the end, so 1 encodes the empty string.
        let strings: Vec<Vec<u8>> = (1..128usize)
            .map(|bits| (0..bits.ilog2()).map(|i| b"AC"[(bits >> i) & 1]).collect())
            .collect();
        let mut aligner = Aligner::default();
        for a in &strings {
            for b in &strings {
                for limit in [3, 12, 18, 22, 28] {
                    check_gap(&mut aligner, a, b, 17, limit);
                }
            }
        }
    }

    #[test]
    fn reused_masks_forget_every_byte_after_rejected_strips() {
        let mut aligner = Aligner::default();
        let bytes = (0..=u8::MAX).collect::<Vec<_>>();
        let opposite: Vec<_> = bytes.iter().map(|&b| b ^ 128).collect();
        check_gap(&mut aligner, &opposite, &bytes, 0, 3);
        // Bring each previous column back on the other side. A residual
        // mask can turn a substitution into a match across strips or calls.
        for chunk in bytes.chunks(64).rev() {
            let mut query = chunk.to_vec();
            query[0] ^= 64;
            query[63] ^= 128;
            check_gap(&mut aligner, chunk, &query, 42, 12);
            check_gap(&mut aligner, &query, chunk, 42, 12);
        }
    }

    #[test]
    fn gap_boundaries_and_failed_traces_match_with_reused_storage() {
        let mut aligner = Aligner::default();
        for n in [385, 384, 4, 5, 0, 1, 383] {
            let a = vec![b'A'; n];
            check_gap(&mut aligner, &a, &a, 0, 3);
            check_gap(&mut aligner, &a, &vec![b'C'; n], 11, 28);
        }
        // At size 144 and limit 3 the band is 14, the length cutoff is 16.
        // Force paths along both edges, then cross the two cutoffs separately.
        for delta in [13, 14, 15, 16, 17] {
            let a = vec![b'A'; 144 - delta];
            let mut b = [b'A'; 144];
            for i in 0..delta {
                b[2 * i] = b'C';
            }
            for limit in [3, 28] {
                check_gap(&mut aligner, &a, &b, 42, limit);
                check_gap(&mut aligner, &b, &a, 42, limit);
                check_gap(&mut aligner, &[b'A'; 144], &b, 42, limit);
            }
        }
        // A trailing change is already recorded when the earlier run is traced.
        let a = [b'A'; 80];
        for run in [6, 7, 9] {
            let mut b = a.to_vec();
            b[60] = b'G';
            b.splice(30..30, vec![b'C'; run]);
            check_gap(&mut aligner, &a, &b, 7, 18);
            check_gap(&mut aligner, &b, &a, 7, 18);
            check_gap(&mut aligner, &a, &b[..a.len()], 7, 18);
        }
    }

    #[test]
    fn unit_edits_and_matching_words_cross_trace_boundaries() {
        let mut aligner = Aligner::default();
        let a: Vec<_> = (0..160).map(|i| (i % 7) as u8).collect();
        for pos in [0, 7, 8, 63, 64, 65, 127, 159] {
            let mut b = a.clone();
            b.insert(pos, 255);
            check_gap(&mut aligner, &a, &b, 13, 3);
            check_gap(&mut aligner, &b, &a, 13, 3);
            b.remove(pos + 1);
            check_gap(&mut aligner, &a, &b, 13, 3);
            b[159] = 254;
            check_gap(&mut aligner, &a, &b, 13, 3);
        }
    }

    #[test]
    fn matching_suffix_preserves_full_limits_and_leftmost_indels() {
        let mut aligner = Aligner::default();
        // One empty prefix. The original length allows six edits, including
        // a leading insertion or deletion among repeated identical bytes.
        for tail in [b'A', 0, u8::MAX] {
            let a = [tail; 378];
            let b = [tail; 385];
            for n in [384, 385, 379, 380] {
                check_gap(&mut aligner, &a, &b[..n], 7, 3);
                check_gap(&mut aligner, &b[..n], &a, 7, 3);
            }
        }
        // Keep the original budget when the remaining prefix alone would
        // reject these five mismatches. An oversized gap must still fail.
        let mut b = [b'A'; 385];
        b[..5].fill(b'C');
        for n in [385, 384, 15, 14, 5] {
            check_gap(&mut aligner, &[b'A'; 385][..n], &b[..n], 4, 3);
        }
    }

    #[test]
    fn traceback_can_move_edits_inside_a_shared_prefix() {
        let mut aligner = Aligner::default();
        // Both endpoint substitutions still have representable positions.
        check_gap(&mut aligner, b"ATA", b"CTG", usize::MAX - 2, 3);
        // The last substitution leaves a two-byte offset. Equal diagonals
        // move the extra repeat all the way back to just after the marker.
        for repeats in [3, 4, 31, 32, 33, 63, 64] {
            let mut a = vec![0];
            a.extend(b"AT".repeat(repeats));
            let mut b = a.clone();
            a.push(b'G');
            b.extend_from_slice(b"ATC");
            check_gap(&mut aligner, &a, &b, 9, 18);
            assert_eq!(
                aligner.edits.last().unwrap().view(),
                Edit::Insert(10, b"AT")
            );
            check_gap(&mut aligner, &b, &a, 9, 18);
            assert_eq!(aligner.edits.last().unwrap().view(), Edit::Base(10, 0));
        }
        // At the prefix boundary an insertion consumes every tied left
        // step. A preceding substitution still counts towards the run limit.
        let mut a = [b'A'; 96];
        a[95] = 0xff;
        for extra in [b"CAGGT".as_slice(), b"CAGGTT"] {
            let mut b = a[..95].to_vec();
            b.extend_from_slice(extra);
            b.push(0);
            check_gap(&mut aligner, &a, &b, 23, 3);
            check_gap(&mut aligner, &b, &a, 23, 3);
        }
    }

    #[test]
    fn asymmetric_gaps_at_length_and_score_guards_match_complete_trace() {
        let mut aligner = Aligner::default();
        let a: [u8; 385] = std::array::from_fn(|i| (i as u8).wrapping_mul(197));
        // Delete every other byte in the first 32, then keep all remaining bytes.
        let b: [u8; 369] = std::array::from_fn(|i| a[if i < 16 { 2 * i + 1 } else { i + 16 }]);
        // At 172 the budget is exactly 16, at 171 it is only 15.
        for (n, m) in [(384, 368), (172, 156), (384, 367), (171, 155), (385, 369)] {
            check_gap(&mut aligner, &a[..n], &b[..m], 11, 3);
            check_gap(&mut aligner, &b[..m], &a[..n], 11, 3);
        }
    }

    #[test]
    fn odd_slack_and_edits_on_both_edges_match_complete_trace() {
        let mut aligner = Aligner::default();
        // Budget 7, length difference 2. Force offset 4 (or -2 when
        // reversed) with four deletions, two insertions and one substitution.
        let mut a: [u8; 43] = std::array::from_fn(|i| i as u8 + 1);
        let mut b = [0; 41];
        b[..39].copy_from_slice(&a[4..]);
        b[20] = 0x80;
        b[40] = 0xff;
        for _ in 0..2 {
            for (x, y) in [(&a[..], &b[..]), (&b[..], &a[..])] {
                aligner.trace.fill(Trace {
                    diagonal: !0,
                    up: !0,
                    down: !0,
                    left: !0,
                });
                check_gap(&mut aligner, x, y, 42, 3);
                assert!(aligner.edits.len() > 1);
            }
            a.reverse();
            b.reverse();
        }
    }

    #[test]
    fn long_repeat_ties_and_late_rejections_match_complete_trace() {
        let mut aligner = Aligner::default();
        let mut a = [b'A'; 368];
        let mut b = [b'A'; 384];
        a[367] = 0;
        b[383] = 0xff;
        let start = usize::MAX - b.len();
        // Trace the substitution first. Tied indels move to the beginning,
        // where runs over six fail after appending the offending edits.
        for extra in [16, 1, 7, 6] {
            let longer = &b[16 - extra..];
            check_gap(&mut aligner, &a, longer, start, 3);
            assert_eq!(aligner.edits.len(), 3); // prior edit, substitution, insertion
            check_gap(&mut aligner, longer, &a, start, 3);
            assert_eq!(aligner.edits.len(), 2 + extra.min(7));
        }
    }

    #[test]
    fn trace_crosses_word_edges_in_both_directions() {
        let mut aligner = Aligner::default();
        for boundary in (64..384).step_by(64) {
            let a: Vec<_> = (0..boundary + 31).map(|i| (i * 73) as u8).collect();
            for len in [1, 6, 7] {
                let mut b = a.clone();
                b.splice(boundary - len / 2..boundary - len / 2, vec![0xff; len]);
                *b.last_mut().unwrap() ^= 1;
                check_gap(&mut aligner, &a, &b, 19, 28);
                check_gap(&mut aligner, &b, &a, 19, 28);
            }
        }
    }

    #[test]
    fn mixed_gaps_match_ordered_trace_across_stride_changes() {
        let mut aligner = Aligner::default();
        let mut state = 918u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };
        for case in 0..120 {
            let n = [384, next() % 32, next() % 385, 144, next() % 385, 12][case % 6];
            let alphabet = if case % 4 == 0 { b"AAAC" } else { b"ACGT" };
            let mut a = Vec::new();
            let mut b = Vec::new();
            for _ in 0..n {
                let x = alphabet[next() % 4];
                a.push(x);
                match next() % 24 {
                    0 => {}
                    1 => b.extend([x, b'G']),
                    2 | 3 => b.push(b"ACGT"[next() % 4]),
                    _ => b.push(x),
                }
            }
            let limit = [3, 12, 18, 22, 28][case % 5];
            check_gap(&mut aligner, &a, &b, case, limit);
            check_gap(&mut aligner, &b, &a, case, limit);
        }
    }

    #[test]
    fn banded_costs_and_traceback_match_complete_edit_distance() {
        fn distance(a: &[u8], b: &[u8]) -> usize {
            let mut row: Vec<_> = (0..=b.len()).collect();
            for (i, x) in a.iter().enumerate() {
                let mut prev = row[0];
                row[0] = i + 1;
                for (j, y) in b.iter().enumerate() {
                    let cost = (prev + usize::from(x != y)).min(1 + row[j].min(row[j + 1]));
                    prev = row[j + 1];
                    row[j + 1] = cost;
                }
            }
            row[b.len()]
        }
        // Reuse the same workspace for alternating small/large widths.
        let mut aligner = Aligner::default();
        let mut state = 1234u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize
        };
        for n in [0, 120, 3, 384, 23, 80, 7, 292, 26] {
            let a: Vec<_> = (0..n).map(|_| b"ACGT"[next() % 4]).collect();
            for step in [0, 3, 19, 34, 8] {
                let mut b = a.clone();
                if step > 0 {
                    for i in (0..n).step_by(step) {
                        b[i] = b"TGCA"[next() % 4];
                    }
                }
                for delta in 0..=3 {
                    let mut seq = b.clone();
                    seq.splice(n / 2..n / 2, vec![b'T'; delta]);
                    let exact = distance(&a, &seq);
                    for limit in [3, 22] {
                        aligner.edits.clear();
                        let cost = aligner.gap(&a, &seq, 0, limit);
                        if seq.len() > 384 {
                            assert_eq!(cost, None, "long unanchored gap");
                        } else if let Some(d) = cost {
                            assert_eq!(d, exact);
                            // Two identical observations outvote the template.
                            let votes = [aligner.edits.clone(), aligner.edits.clone()].concat();
                            assert_eq!(consensus(&a, votes, 3), seq);
                        } else {
                            // A separate rule rejects long runs of consecutive edits.
                            assert!(
                                exact > 4 + seq.len() * (limit + 4) / 100 || exact > 6,
                                "length {n}, delta {delta}, exact {exact}, limit {limit}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn coverage_includes_both_insertion_boundaries_but_excludes_the_end_base() {
        let mut changes = Vec::new();
        for _ in 0..2 {
            changes.extend([
                Change::insert(0, b"A\0").shifted(1),
                Change::insert(2, b"\xff\0").shifted(1),
                Change::Base(2, b'G').shifted(1),
            ]);
        }
        let partial = [1..3, 1..3];
        // Two votes suffice only for the base outside the covered range.
        assert_eq!(
            partial_consensus(b"ACGT", changes.clone(), 5, &partial),
            b"ACGG"
        );
        changes.push(Change::insert(1, b"A"));
        changes.push(Change::insert(3, b"\xff\0"));
        assert_eq!(
            partial_consensus(b"ACGT", changes, 5, &partial),
            b"ACG\xff\0G"
        );
    }

    #[test]
    fn missing_coverage_abstains_from_substitution_and_indel_votes() {
        let mut changes = Vec::new();
        for _ in 0..2 {
            changes.extend([
                Change::Base(1, b'G'),
                Change::Base(2, 0),
                Change::insert(3, b"C"),
            ]);
        }
        let partial = [4..7, 4..7];
        assert_eq!(
            partial_consensus(b"AAAAAAA", changes.clone(), 5, &partial),
            b"AGCAAAA"
        );
        assert_eq!(consensus(b"AAAAAAA", changes, 5), b"AAAAAAA");
    }

    #[test]
    fn traceback_round_trip_and_ties() {
        let mut align = Aligner::default();
        for (a, b) in [
            ("ACGCT", "TCATT"),
            ("TTAT", "ACTTAT"),
            ("ACCCAT", "AGT"),
            ("GC", ""),
            ("", "TAG"),
        ] {
            align.edits.clear();
            align.gap(a.as_bytes(), b.as_bytes(), 0, 18).unwrap();
            assert_eq!(
                consensus(a.as_bytes(), align.edits.clone(), 2),
                a.as_bytes()
            );
            assert_eq!(
                consensus(
                    a.as_bytes(),
                    [align.edits.clone(), align.edits.clone()].concat(),
                    3
                ),
                b.as_bytes()
            );
        }
    }
}
