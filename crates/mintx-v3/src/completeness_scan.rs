use super::{amino, index, Hit, Index, Marker};
use crate::genetic_code::{self, GeneticCode};
use std::cmp::Reverse;
use std::collections::VecDeque;

pub(super) struct Scratch<'a> {
    translation: [u8; 64],
    reverse: Vec<u8>,
    protein: Vec<u8>,
    candidates: Vec<(Hit, i32)>,
    search: Search<'a>,
}

#[derive(Default)]
struct Search<'a> {
    votes: Vec<(u16, i32, u16)>,
    shortlist: Vec<(Reverse<usize>, u16, i32)>,
    rows: Rows<'a>,
    fallback: FragmentFallback,
}

#[derive(Default)]
enum FragmentFallback {
    #[default]
    Empty,
    Unique(Hit),
    Tied(i32),
}

impl FragmentFallback {
    fn consider(&mut self, hit: Hit) {
        match self {
            // Only a strictly higher score can resolve a cross-marker tie.
            Self::Tied(score) if hit.score <= *score => {}
            Self::Unique(best) if hit.score < best.score => {}
            Self::Unique(best) if hit.score == best.score => {
                if hit.marker != best.marker {
                    *self = Self::Tied(hit.score);
                } else if hit.aligned > best.aligned {
                    *best = hit;
                }
            }
            _ => *self = Self::Unique(hit),
        }
    }
}

impl<'a> Scratch<'a> {
    pub fn new(code: GeneticCode) -> Self {
        // Use the internal translation (including dual-use codons), just
        // as GeneticCode::translate does. Encode stops separately from X.
        Self {
            translation: code
                .table()
                .amino
                .map(|c| if c == b'*' { 21 } else { amino(c) }),
            reverse: Vec::new(),
            protein: Vec::new(),
            candidates: Vec::new(),
            search: Search::default(),
        }
    }

    pub fn scan<const CODON_RESCUE: bool>(&mut self, index: &'a Index, dna: &[u8]) -> Vec<Hit> {
        let mut hits = Vec::new();
        self.reverse.clear();
        self.reverse
            .extend(dna.iter().rev().copied().map(mintx_kmer::complement_base));
        let translate =
            |triplet: &[u8]| genetic_code::index(triplet).map_or(20, |i| self.translation[i]);
        let candidates = &mut self.candidates;
        for dna in [dna, &self.reverse] {
            for offset in 0..3.min(dna.len()) {
                self.protein.clear();
                let mut origin = offset;
                let region = &dna[offset..];
                for triplet in region.as_chunks::<3>().0 {
                    let aa = translate(triplet);
                    if aa == 21 {
                        self.search.orf(index, &self.protein, origin, candidates);
                        origin += 3 * (1 + self.protein.len());
                        self.protein.clear();
                    } else {
                        self.protein.push(aa);
                    }
                }
                self.search.orf(index, &self.protein, origin, candidates);
            }
            candidates.sort_unstable_by_key(|(h, _)| (h.marker, !h.complete, -h.score));
            candidates.dedup_by_key(|(h, _)| h.marker);
            if !CODON_RESCUE {
                hits.extend(candidates.drain(..).map(|(hit, _)| hit));
                continue;
            }
            // Retry a partial, high-scoring match in a single continuous
            // nucleotide alignment. No hits or spans are added together.
            for (mut h, diag) in candidates.drain(..) {
                let marker = &index.markers[h.marker];
                if h.coverage < FULL_COVERAGE && dna.len() >= 3 * marker.minimum {
                    let band = (marker.matrix.len() as i32 / 5).clamp(48, 192) * 3;
                    let lo = (diag - band).max(0) as usize;
                    let hi = (diag + band + marker.matrix.len() as i32 * 3 + 3)
                        .min(dna.len() as i32) as usize;
                    self.protein.clear();
                    self.protein.extend(dna[lo..hi].windows(3).map(translate));
                    if let Ok(rescue) = self.search.rows.cached_align::<3>(
                        &self.protein,
                        marker,
                        h.marker,
                        diag - lo as i32,
                        band,
                    ) {
                        if rescue.score > h.score && (rescue.complete || !h.complete) {
                            h = rescue;
                        }
                    }
                }
                hits.push(h);
            }
        }
        hits.sort_unstable_by_key(|h| (h.marker, !h.complete, -h.score));
        hits.dedup_by_key(|h| h.marker);
        // Even a weak partial can seed a complete codon rescue. Apply the
        // calibrated floor only to fragments that survive both strands.
        hits.retain(|h| h.complete || h.score >= index.markers[h.marker].fragment_floor);
        // Keep the fallback out of ORF competition and both rescue passes.
        // It can only fill an otherwise empty transcript, in any subset.
        if let FragmentFallback::Unique(fragment) = std::mem::take(&mut self.search.fallback) {
            if hits.is_empty() {
                hits.push(fragment);
            }
        }
        hits
    }
}

const MAX_BAND: i32 = 384;
const DENSE_VOTES: usize = 10;
pub(super) const VOTE_SPAN: i32 = 32;
const FULL_COVERAGE: f64 = 0.93;
const MIN_PAIRS: usize = 20;
pub(super) const MIN_SCORE: i32 = 224;
const GAP_EXTEND: i32 = 7;

impl Marker {
    // An isolated ancestral word can be informative if both neighboring
    // words independently support its placement on the profile. Refine
    // the projected position by at most one vote span and still require
    // the ordinary ordered probes and a complete, floor-clearing path.
    fn supported_word(
        &self,
        aa: &[u8],
        query: usize,
        position: usize,
        radius: usize,
    ) -> Option<(i32, i32)> {
        use index::K;
        // Short profiles offer too little independent evidence outside
        // the context. Keep their existing clustered-vote requirement.
        if self.matrix.len() <= 2 * VOTE_SPAN as usize
            || aa.len() < self.required_pairs()
            || query < K
        {
            return None;
        }
        let context = aa.get(query - K..query + 2 * K)?;
        if context.iter().any(|&a| a >= 20) {
            return None;
        }
        let start = position.saturating_sub(radius + K);
        let end = (position + radius + 2 * K).min(self.matrix.len());
        let mut best = None;
        for (offset, profile) in self.matrix[start..end].windows(3 * K).enumerate() {
            if profile[K][context[K] as usize] <= 0
                || profile[2 * K - 1][context[2 * K - 1] as usize] <= 0
            {
                continue;
            }
            let score = |i| {
                profile[i..i + K]
                    .iter()
                    .zip(&context[i..])
                    .map(|(row, &a)| i32::from(row[a as usize]))
                    .sum::<i32>()
            };
            // Require one bit per residue on the seed and separately
            // across its flanks. Neither flank can have a net penalty.
            let seed = score(K);
            if seed < 8 * K as i32 {
                continue;
            }
            let left = score(0);
            let right = score(2 * K);
            if left > 0 && right > 0 && left + right >= 16 * K as i32 {
                best = best.max(Some((
                    seed + left + right,
                    query as i32 - (start + offset + K) as i32,
                )));
            }
        }
        best
    }

    fn required_pairs(&self) -> usize {
        self.minimum.min((self.matrix.len() * 4).div_ceil(5))
    }

    fn meets_cutoffs(&self, aligned: usize, score: i32) -> bool {
        aligned >= self.required_pairs() && score * 100 >= self.maximum * 36
    }

    fn needs_retry(&self, hit: &Hit) -> bool {
        !hit.complete || !self.meets_cutoffs(hit.aligned, hit.score)
    }

    // On a complete path the diagonal cannot exceed the number of
    // unpaired residues on either side.
    fn limits(&self, query: usize, diagonal: i32, band: i32) -> (i32, i32) {
        let required = self.required_pairs() as i32;
        (
            (diagonal - band).max(required - self.matrix.len() as i32),
            (diagonal + band).min(query as i32 - required),
        )
    }

    // The index projects ancestral positions linearly into match columns.
    // Extensions and insertions can put even a tight vote cluster off the
    // true path. Require two ordered, disjoint ungapped matches before
    // retrying. Only the subsequent alignment scores the hit.
    fn retry_band(&self, aa: &[u8], diagonal: i32, searched: Option<i32>) -> Option<(i32, i32)> {
        const WIDTH: usize = 2 * index::K;
        const PROBES: usize = 8;
        let length = self.matrix.len();
        let required = self.required_pairs();
        let band = (length as i32).min(MAX_BAND);
        if length < 2 * WIDTH || aa.len() < required.max(2 * WIDTH) {
            return None;
        }
        let (low, high) = self.limits(aa.len(), diagonal, band);
        if low > high || searched.is_some_and(|b| low >= diagonal - b && high <= diagonal + b) {
            return None;
        }
        // Sample the midpoint of each of eight equal ranges of starts.
        let mut first = None;
        for k in 0..PROBES {
            let row = (2 * k + 1) * (length - WIDTH) / (2 * PROBES);
            let mut lo = (row as i32 + low).max(0) as usize;
            if let Some((i, j)) = first {
                if row < i + WIDTH {
                    continue;
                }
                lo = lo.max(j + WIDTH);
            }
            let hi = ((row as i32 + high + WIDTH as i32).max(0) as usize).min(aa.len());
            if lo >= hi {
                continue;
            }
            let profile = &self.matrix[row..row + WIDTH];
            // A favorable first pair, then at least one bit per residue
            // on average. Charge four bits for X as in the full alignment.
            let found = aa[lo..hi].windows(WIDTH).position(|word| {
                profile[0].get(word[0] as usize).is_some_and(|&x| x > 0)
                    && profile
                        .iter()
                        .zip(word)
                        .map(|(scores, &residue)| {
                            i32::from(scores.get(residue as usize).copied().unwrap_or(-32))
                        })
                        .sum::<i32>()
                        >= WIDTH as i32 * 8
            });
            if let Some(offset) = found {
                if let Some((i, j)) = first {
                    // A pair entirely inside the original band gives no
                    // evidence that placement caused the failure.
                    let a = j as i32 - i as i32;
                    let b = (lo + offset) as i32 - row as i32;
                    if searched.is_some_and(|width| {
                        (a - diagonal).abs().max((b - diagonal).abs()) <= width
                    }) {
                        continue;
                    }
                    // Round outwards to include every feasible diagonal.
                    return Some(((low + high) / 2, (high - low + 1) / 2));
                }
                first = Some((row, lo + offset));
            }
        }
        None
    }
}

impl<'a> Search<'a> {
    fn orf(&mut self, index: &'a Index, aa: &[u8], origin: usize, hits: &mut Vec<(Hit, i32)>) {
        if aa.len() < 20 {
            return;
        }
        // Repetitive peptides can produce strong-looking diagonal votes
        // from the same few residues. Ignore ambiguous residues here.
        let mut classes = 0u32;
        for &residue in aa {
            if residue < 20 {
                classes |= 1 << residue;
            }
            if classes.count_ones() >= 5 {
                break;
            }
        }
        if classes.count_ones() < 5 {
            return;
        }
        self.votes.clear();
        let mut alternative = None;
        // Keep failed probes inside the rolling word iterator's loop.
        index::words(aa).for_each(|(pos, key)| {
            let seeds = match index.lookup(key) {
                None => return,
                Some(index::Match::Exact(seeds)) => seeds,
                Some(index::Match::Alternative(s)) => {
                    let id = usize::from(s.marker);
                    let m = &index.markers[id];
                    // A profile word has a known position. Test the
                    // neighboring words there without reprojection.
                    if aa.len() >= m.matrix.len() {
                        if let Some((score, diag)) =
                            m.supported_word(aa, pos, usize::from(s.position), 0)
                        {
                            alternative = alternative.max(Some((score, id, diag)));
                        }
                    }
                    return;
                }
            };
            // Variants sharing one query word must cast only one vote
            // per marker. Use their median projected profile position.
            for group in seeds.chunk_by(|a, b| a.marker == b.marker) {
                let seed = &group[group.len() / 2];
                self.votes.push((
                    seed.marker,
                    pos as i32 - i32::from(seed.position),
                    seed.position,
                ));
            }
        });
        if self.votes.is_empty() && alternative.is_none() {
            return;
        }
        self.votes.sort_unstable();
        // Vote on query minus profile position. Allow indels and the
        // approximate mapping of ancestral coordinates to model columns.
        let shortlist = &mut self.shortlist;
        shortlist.clear();
        for votes in self.votes.chunk_by(|a, b| a.0 == b.0) {
            let (marker, diagonal, position) = votes[0];
            let n = votes.len();
            if n >= 2 {
                let (mut left, mut best, mut diagonal) = (0, 0, 0);
                for right in 0..n {
                    while votes[right].1 - votes[left].1 > VOTE_SPAN {
                        left += 1;
                    }
                    let count = right + 1 - left;
                    if count > best {
                        best = count;
                        diagonal = votes[(left + right) / 2].1;
                    }
                }
                // Also consider split votes within twice the normal span.
                // Require at least a word's displacement to exclude runs
                // of overlapping words projecting to the same diagonal.
                // These rank behind regular candidates in the same top six.
                let spread = votes[n - 1].1 - votes[0].1;
                if best >= 3
                    || ((index::K as i32..=2 * VOTE_SPAN).contains(&spread)
                        && aa.len() >= index.markers[marker as usize].required_pairs())
                {
                    shortlist.push((Reverse(best), marker, diagonal));
                }
            } else if let Some((_, center)) = index.markers[marker as usize].supported_word(
                aa,
                (diagonal + i32::from(position)) as usize,
                usize::from(position),
                VOTE_SPAN as usize,
            ) {
                // Behind even split votes. Only the two-probe retry
                // can admit this candidate, never the initial alignment.
                shortlist.push((Reverse(0), marker, center));
            }
        }
        shortlist.sort_unstable();
        let mut best = None;
        for &(Reverse(votes), i, mut diag) in shortlist.iter().take(6) {
            let marker = &index.markers[i as usize];
            let band = if votes >= DENSE_VOTES {
                (marker.matrix.len() as i32 / 4).clamp(64, MAX_BAND)
            } else {
                36
            };
            let mut hit = None;
            if votes >= 3 {
                match self
                    .rows
                    .cached_align::<1>(aa, marker, i as usize, diag, band)
                {
                    Ok(h) => hit = Some(h),
                    Err(path) if votes >= DENSE_VOTES && aa.len() < marker.required_pairs() => {
                        if let Some(h) =
                            self.rows.fragment(aa, marker, i as usize, diag, band, path)
                        {
                            self.fallback.consider(h);
                        }
                    }
                    Err(_) => {}
                }
            }
            // A span-supported match must not block a stronger alignment
            // outside the original band. A retry cannot seed new fragments.
            if marker.matrix.len() > band as usize
                && band < MAX_BAND
                && hit.as_ref().is_none_or(|h| marker.needs_retry(h))
            {
                let retry = marker
                    .retry_band(aa, diag, (votes >= 3).then_some(band))
                    .and_then(|(center, width)| {
                        let h = self
                            .rows
                            .cached_align::<1>(aa, marker, i as usize, center, width)
                            .ok()?;
                        (h.complete
                            && h.score >= marker.fragment_floor
                            && hit.as_ref().is_none_or(|old| h.score > old.score))
                        .then_some((h, center))
                    });
                if let Some((h, center)) = retry {
                    hit = Some(h);
                    diag = center;
                }
            }
            // An extended ancestor can put a short domain much farther
            // than one profile length from the vote. Only retry clustered
            // seeds and require every column on one strong local path.
            let length = marker.matrix.len();
            if hit.is_none() && votes >= 3 && length <= 2 * VOTE_SPAN as usize && aa.len() >= length
            {
                hit = self
                    .rows
                    .cached_align::<1>(aa, marker, i as usize, diag, MAX_BAND)
                    .ok()
                    .filter(|h| {
                        h.aligned == length
                            && h.score * 2 >= marker.maximum
                            && h.score >= marker.fragment_floor
                    });
            }
            if let Some(h) = hit {
                if best
                    .as_ref()
                    .is_none_or(|(b, _): &(Hit, i32)| h.score > b.score)
                {
                    best = Some((h, diag));
                }
            }
        }
        if let Some((mut h, diag)) = best {
            // Retry only the winning partial in this stop-free peptide.
            // The original diagonal remains available for codon rescue.
            if let Some(rescue) = self.rows.insertion(aa, &index.markers[h.marker], &h, diag) {
                h = rescue;
            }
            hits.push((h, origin as i32 + 3 * diag));
        } else if let Some((_, id, diag)) = alternative {
            // At most one retry, only for a marker without exact votes.
            // Never displace a normal winner or start a fragment rescue.
            if !aa.contains(&20)
                && self
                    .votes
                    .binary_search_by_key(&(id as u16), |v| v.0)
                    .is_err()
            {
                if let Some(h) = self.rows.seedless(aa, &index.markers[id], id, diag) {
                    hits.push((h, origin as i32 + 3 * diag));
                }
            }
        }
    }
}

// Compare the low word alone and select the whole path, so neither
// match count nor frame changes can break a score tie.
#[derive(Clone, Copy, Debug)]
struct Cell(i64);

impl Cell {
    // Bias the score by 128 so even the lowest i8 emission from zero
    // cannot borrow from matches. Gap opens cost 56 and extensions 7.
    // At most u16::MAX rows contribute an i8 score and one match each.
    const ZERO: Self = Self(128);
    const MATCH: i64 = 1 << 32;
    const SHIFT: i64 = 1 << 48;

    fn score(self) -> i32 {
        self.0 as i32 - Self::ZERO.0 as i32
    }

    fn matches(self) -> u16 {
        (self.0 >> 32) as u16
    }

    fn shifts(self) -> u8 {
        (self.0 >> 48) as u8
    }

    fn better(self, other: Self) -> Self {
        if other.0 as u32 > self.0 as u32 {
            other
        } else {
            self
        }
    }

    fn gap(self, extend: Self) -> Self {
        Self(self.0 - 56).better(Self(extend.0 - i64::from(GAP_EXTEND)))
    }

    // Peptide retries can reuse the frame-shift field. The long-gap
    // path records pairs before the gap, the span check counts insertions.
    fn peptide_count(self) -> u16 {
        (self.0 >> 48) as u16
    }

    fn insertion(self, extend: Self) -> Self {
        let mut next = Self::ZERO.better(Self(extend.0 - 1));
        if self.peptide_count() == 0
            && usize::from(self.matches()) >= MIN_PAIRS
            && self.score() > MIN_SCORE
        {
            // Check before subtracting the open cost, which exceeds
            // the bias used for ordinary gaps and emissions.
            let prefix = i64::from(self.matches()) << 48;
            next = next.better(Self((self.0 - i64::from(MIN_SCORE)) | prefix));
        }
        next
    }

    fn try_shift(self, other: Self) -> Self {
        // The 96-point penalty is smaller than the score bias, so the
        // low word can be compared directly, just as in better().
        let candidate = Self(other.0 - 96 + Self::SHIFT);
        if (other.shifts() < 2) & (candidate.0 as u32 > self.0 as u32) {
            candidate
        } else {
            self
        }
    }
}

struct Alignment<'a> {
    marker: &'a Marker,
    params: (usize, usize, i32, i32),
    aa: Box<[u8]>,
    result: Result<Hit, Cell>,
}

#[derive(Default)]
struct Rows<'a> {
    previous: Vec<(Cell, Cell)>,
    current: Vec<(Cell, Cell)>,
    recent: [VecDeque<Alignment<'a>>; 16],
}

impl<'a> Rows<'a> {
    // A short ORF can fall just below 18% of a long profile's maximum.
    // Allow at most two local thresholds of shortfall and require at least
    // that much headroom above the marker floor, even on a dense cluster.
    fn fragment(
        &mut self,
        aa: &[u8],
        marker: &Marker,
        id: usize,
        diag: i32,
        band: i32,
        best: Cell,
    ) -> Option<Hit> {
        if aa.contains(&20) {
            return None;
        }
        let aligned = usize::from(best.matches());
        let score = best.score();
        if aligned < MIN_PAIRS
            || score < 8 * aligned as i32
            || score - 2 * MIN_SCORE < marker.fragment_floor
            || (score + 2 * MIN_SCORE) * 100 < marker.maximum * 18
        {
            return None;
        }
        // Bound each third's contribution to this same path by subtracting
        // independently optimal flanks. Keep their original band coordinates.
        let third = aa.len() / 3;
        let end = aa.len() - third;
        for (lo, hi) in [(0, third), (third, end), (end, aa.len())] {
            let left = self.best::<1, false>(&aa[..lo], &marker.matrix, diag, band);
            let right = self.best::<1, false>(&aa[hi..], &marker.matrix, diag - hi as i32, band);
            if score - left.score() - right.score() < MIN_SCORE {
                return None;
            }
        }
        Some(Hit {
            marker: id,
            complete: false,
            score,
            aligned,
            coverage: aligned as f64 / marker.matrix.len() as f64,
        })
    }

    fn seedless(&mut self, aa: &[u8], marker: &Marker, id: usize, diag: i32) -> Option<Hit> {
        let matrix = &marker.matrix;
        let n = matrix.len();
        let best = self.best::<1, false>(aa, matrix, diag, 36);
        if usize::from(best.matches()) != n
            || best.score() < marker.fragment_floor
            || best.score() * 2 < marker.maximum
        {
            return None;
        }
        // Bound the contribution of every overlapping quarter on this
        // path from below. Even independently optimal flanks must leave
        // at least half a bit per column. This rejects shuffled padding
        // and unsupported interiors even if every column was paired.
        for i in 0..7 {
            let start = i * n / 8;
            let end = (i + 2) * n / 8;
            let left = self.best::<1, false>(aa, &matrix[..start], diag, 36);
            let right = self.best::<1, false>(aa, &matrix[end..], diag + end as i32, 36);
            if best.score() - left.score() - right.score() < 4 * (end - start) as i32 {
                return None;
            }
        }
        Self::hit(best, marker, id).filter(|h| h.complete)
    }

    // Banded Smith-Waterman with affine gaps. STRIDE=1 walks residues.
    // STRIDE=3 walks overlapping codons, normally advancing three bases.
    // Only residue pairs on one local path count toward completeness.
    #[inline]
    fn best<const STRIDE: usize, const LONG: bool>(
        &mut self,
        aa: &[u8],
        matrix: &[[i8; 20]],
        diagonal: i32,
        band: i32,
    ) -> Cell {
        self.band::<STRIDE, LONG, false>(aa, matrix, diagonal, band)
    }

    fn band<const STRIDE: usize, const LONG: bool, const SPAN: bool>(
        &mut self,
        aa: &[u8],
        matrix: &[[i8; 20]],
        diagonal: i32,
        band: i32,
    ) -> Cell {
        debug_assert!(!LONG || STRIDE == 1);
        debug_assert!(!SPAN || (STRIDE == 1 && !LONG));
        let (left, right) = if SPAN {
            // Leave room for both unaligned ends on every diagonal.
            let last = aa.len() as i32 - matrix.len() as i32;
            (band.min(diagonal), band.min(last - diagonal))
        } else {
            (band, band)
        };
        let zero = Cell::ZERO;
        // Only rows whose band intersects the query can score.
        let first = ((-right - diagonal).max(0) as usize).div_ceil(STRIDE);
        let end_row = ((aa.len() as i32 + left - diagonal).max(0) as usize)
            .div_ceil(STRIDE)
            .min(matrix.len());
        if first >= end_row || aa.is_empty() || left + right < 0 {
            return zero;
        }

        // Store band-relative columns, with four zero predecessors on
        // the left and room for the band's next step on the right.
        let size = aa.len().min((left + right) as usize + 1) + 4 + STRIDE;
        self.previous.clear();
        self.previous.resize(size, (zero, zero));
        self.current.resize(size, (zero, zero));
        let mut best = zero;
        let mut center = diagonal + (first * STRIDE) as i32;
        let mut previous_start = (center - left).max(0) as usize;
        let mut scores = [0; 22];
        scores[20] = -32;
        scores[21] = -96;
        for row in &matrix[first..end_row] {
            // Known residues increment the pair count, X and stops do not.
            scores[..20].copy_from_slice(&row.map(|v| Cell::MATCH + i64::from(v)));
            let start = (center - left).max(0) as usize;
            let end = ((center + right + 1) as usize).min(aa.len());
            let width = end - start;
            let delta = start - previous_start;
            let above = self.previous[delta..delta + width + 4].array_windows::<5>();
            let (out, pad) = self.current[4..].split_at_mut(width);
            pad[..STRIDE].copy_from_slice(&[(zero, zero); STRIDE]);
            // A codon gap extends in the same frame three bases later.
            let (mut gap, mut next_gap, mut last_gap) = (zero, zero, zero);
            let mut insertion = zero;
            // Consecutive windows overlap. Carry the next unshifted
            // predecessor forward from the current window.
            let mut predecessor = self.previous[delta + 4 - STRIDE].0;
            for ((&residue, window), dest) in aa[start..end].iter().zip(above).zip(out) {
                let mut prev = predecessor;
                predecessor = window[5 - STRIDE].0;
                if STRIDE == 3 {
                    for skip in [2, 4] {
                        prev = prev.try_shift(window[4 - skip].0);
                    }
                }
                let (above, vertical) = window[4];
                let vertical = above.gap(vertical);
                let pair = Cell(prev.0 + scores[residue as usize]);
                let local = zero.better(pair).better(vertical);
                let mut cell = local.better(gap);
                if LONG {
                    cell = cell.better(insertion);
                    insertion = local.insertion(insertion);
                }
                // Reopening a winning horizontal gap always loses to
                // extending it, so the open candidate only needs local.
                gap = local.gap(gap);
                if SPAN && gap.peptide_count() < i16::MAX as u16 {
                    // Saturate well above any eligible path. With >= 3/4
                    // of at most 65535 columns paired, at most 16383 +
                    // 2 * MAX_BAND query positions can be insertions.
                    gap.0 += Cell::SHIFT;
                }
                if STRIDE == 3 {
                    (gap, next_gap, last_gap) = (next_gap, last_gap, gap);
                }
                // Only a pair can improve the running maximum. Gaps
                // lose points from an earlier cell, and ties keep the
                // first path in scan order.
                best = best.better(pair);
                *dest = (cell, vertical);
            }
            std::mem::swap(&mut self.previous, &mut self.current);
            previous_start = start;
            center += STRIDE as i32;
        }
        best
    }

    // Each worker retains at most 16 * 12 KiB of queries for one batch.
    // The bucket only narrows the search. Borrowing the immutable marker
    // keeps its identity (matrix and cutoffs) stable for the full comparison.
    fn cached_align<const STRIDE: usize>(
        &mut self,
        aa: &[u8],
        marker: &'a Marker,
        id: usize,
        diagonal: i32,
        band: i32,
    ) -> Result<Hit, Cell> {
        const BUCKET_BYTES: usize = 12 << 10;
        if aa.len() > BUCKET_BYTES {
            return self.align::<STRIDE>(aa, marker, id, diagonal, band);
        }
        let slot = (id ^ aa.len()) % self.recent.len();
        let params = (id, STRIDE, diagonal, band);
        let mut bytes = aa.len();
        for entry in self.recent[slot].iter().rev() {
            if std::ptr::eq(entry.marker, marker)
                && entry.params == params
                && entry.aa.as_ref() == aa
            {
                return entry.result.clone();
            }
            bytes += entry.aa.len();
        }
        let result = self.align::<STRIDE>(aa, marker, id, diagonal, band);
        let bucket = &mut self.recent[slot];
        while bucket.len() == 32 || bytes > BUCKET_BYTES {
            bytes -= bucket.pop_front().unwrap().aa.len();
        }
        bucket.push_back(Alignment {
            marker,
            params,
            aa: aa.into(),
            result: result.clone(),
        });
        result
    }

    // Return the rejected path too. The fragment fallback tests it in
    // exactly the same band, before checking the independent flanks.
    fn align<const STRIDE: usize>(
        &mut self,
        aa: &[u8],
        marker: &Marker,
        id: usize,
        diagonal: i32,
        band: i32,
    ) -> Result<Hit, Cell> {
        let best = self.best::<STRIDE, false>(aa, &marker.matrix, diagonal, band);
        let mut hit = Self::hit(best, marker, id).ok_or(best)?;
        if STRIDE == 1 && !hit.complete {
            hit.complete = self.supported_span(aa, marker, &hit, diagonal, band);
        }
        Ok(hit)
    }

    // Insertions can shorten the paired fraction and reduce the score
    // even on a nearly full-length peptide. Recheck only a strong partial
    // in one unambiguous ORF long enough for the uncapped length cutoff.
    fn supported_span(
        &mut self,
        aa: &[u8],
        marker: &Marker,
        hit: &Hit,
        diagonal: i32,
        band: i32,
    ) -> bool {
        let length = marker.matrix.len();
        if hit.aligned * 4 < length * 3
            || hit.score * 10 < marker.maximum * 3
            || hit.score < marker.fragment_floor
            || aa.len() < length.max(marker.minimum)
            || aa.contains(&20)
        {
            return false;
        }
        // Require the same score and pair count after clipping. A weaker
        // path or two fragments cannot substitute for the original hit.
        let path = self.band::<1, false, true>(aa, &marker.matrix, diagonal, band);
        let inserted = usize::from(path.peptide_count());
        // Discount only the linear insertion cost for this check. Keep
        // the original penalized score and true pair count for reporting
        // and copy competition.
        path.score() == hit.score
            && usize::from(path.matches()) == hit.aligned
            && (hit.aligned + inserted) as f64 / length as f64 >= FULL_COVERAGE
            && marker.meets_cutoffs(
                hit.aligned + inserted,
                hit.score + GAP_EXTEND * inserted as i32,
            )
    }

    fn insertion(&mut self, aa: &[u8], marker: &Marker, old: &Hit, diag: i32) -> Option<Hit> {
        // The second affine cost (224 + n-1) beats 56 + 7*(n-1)
        // only from 30 inserted residues. Both costs use eighth-bits.
        const MIN_GAP: usize = 30;
        let need = marker.required_pairs();
        // Revisit a length-sufficient path only when the marker floor
        // demoted an otherwise complete alignment.
        if (old.aligned >= need && (old.complete || !marker.meets_cutoffs(old.aligned, old.score)))
            || old.aligned * 2 < marker.matrix.len()
            || aa.len() < need + MIN_GAP
        {
            return None;
        }
        let (low, high) = marker.limits(aa.len(), diag, MAX_BAND);
        if high - low < MIN_GAP as i32 {
            return None;
        }
        let best = self.best::<1, true>(aa, &marker.matrix, (low + high) / 2, (high - low + 1) / 2);
        let prefix = usize::from(best.peptide_count());
        if prefix == 0 || usize::from(best.matches()) < prefix + MIN_PAIRS {
            return None;
        }
        // Require near-full support on this one path. A retry cannot
        // create a new fragment or seed another round of codon rescue.
        Self::hit(best, marker, old.marker).filter(|h| {
            h.complete
                && h.coverage >= FULL_COVERAGE
                && h.score >= marker.fragment_floor
                && h.score > old.score
        })
    }

    fn hit(best: Cell, marker: &Marker, id: usize) -> Option<Hit> {
        let length = marker.matrix.len();
        let aligned = usize::from(best.matches());
        let score = best.score();
        // Calibrate against the score attainable on this profile, with
        // an absolute 28-unit floor for short local alignments.
        if aligned < MIN_PAIRS || score < MIN_SCORE || score * 100 < marker.maximum * 18 {
            return None;
        }
        let coverage = aligned as f64 / length as f64;
        // A marginal, partial-length match should not bypass the marker's
        // fragment floor. Keep strong or near-full matches independent of it.
        let supported = score >= marker.fragment_floor
            || score * 2 >= marker.maximum
            || coverage >= FULL_COVERAGE;
        Some(Hit {
            marker: id,
            complete: supported && marker.meets_cutoffs(aligned, score),
            score,
            aligned,
            coverage,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reuse_requires_the_whole_query_and_alignment_context() {
        let mut row = [-32; 20];
        row[0] = 16;
        let marker = Marker::new("m".into(), vec![row; 48], 48, 1);
        let other = Marker::new("n".into(), vec![row; 48], 24, 1);
        let mut rows = Rows::default();
        let mut aa = [0; 30];
        let slot = aa.len() % rows.recent.len();
        let hit = rows.cached_align::<1>(&aa, &marker, 0, 0, 0).unwrap();
        assert!(!hit.complete);
        assert_eq!(hit.aligned, 30);
        assert_eq!(rows.cached_align::<1>(&aa, &marker, 0, 0, 0).unwrap(), hit);
        assert_eq!(rows.recent[slot].len(), 1);

        // Identical length and prefix, but a different last residue.
        aa[29] = 20;
        let tail = rows.cached_align::<1>(&aa, &marker, 0, 0, 0).unwrap();
        assert_eq!(tail.aligned, 29);
        assert!(
            rows.cached_align::<1>(&aa, &other, 0, 0, 0)
                .unwrap()
                .complete
        );
        assert_eq!(
            rows.cached_align::<1>(&aa, &marker, 16, 0, 0)
                .unwrap()
                .marker,
            16
        );

        let rejected = rows.cached_align::<1>(&aa, &marker, 0, 15, 0).unwrap_err();
        assert_eq!(rejected.matches(), 14);
        let again = rows.cached_align::<1>(&aa, &marker, 0, 15, 0).unwrap_err();
        assert_eq!(again.0, rejected.0);
        assert_eq!(
            rows.cached_align::<1>(&aa, &marker, 0, 15, 15).unwrap(),
            tail
        );
        let codons = rows.cached_align::<3>(&aa, &marker, 0, 0, 0).unwrap_err();
        assert_eq!(codons.matches(), 10);
        assert_eq!(rows.recent[slot].len(), 7);
    }

    #[test]
    fn reuse_is_bounded_and_long_queries_still_align() {
        let marker = Marker::new("m".into(), vec![[16; 20]; 32], 32, 1);
        let mut rows = Rows::default();
        // Equal scores in the same bucket still need distinct queries.
        for i in 0..40 {
            let mut aa = [0; 32];
            aa[0] = i % 20;
            aa[1] = i / 20;
            let h = rows.cached_align::<1>(&aa, &marker, 0, 0, 0).unwrap();
            assert_eq!(h.aligned, 32);
        }
        assert_eq!(rows.recent[0].len(), 32);
        for len in [6144, 6160, 12304] {
            let aa = vec![0; len];
            let h = rows.cached_align::<1>(&aa, &marker, 0, 0, 0).unwrap();
            assert!(h.complete);
        }
        assert_eq!(rows.recent[0].len(), 1);
        assert_eq!(rows.recent[0][0].aa.len(), 6160);
    }

    #[test]
    fn rejected_band_still_supplies_the_fragment_and_its_flank_checks() {
        let mut matrix = vec![[-32; 20]; 600];
        for row in &mut matrix {
            row[0] = 16;
        }
        let marker = Marker::new("m".into(), matrix, 500, 832);
        let mut rows = Rows::default();
        let diag = -300;
        let band = 150;
        let mut aa = vec![0; 100];
        // The first third needs 14 pairs. At 13, the whole path
        // still meets both fragment score bounds exactly.
        for weak in [0, 19, 20] {
            aa[..weak].fill(1);
            let path = rows.align::<1>(&aa, &marker, 7, diag, band).unwrap_err();
            let expected = reference(&aa, &marker.matrix, diag, band, 1);
            assert_eq!(
                (path.score(), path.matches()),
                (expected.score, expected.matches)
            );
            let hit = rows.fragment(&aa, &marker, 7, diag, band, path);
            if weak < 20 {
                let h = hit.unwrap();
                assert!(!h.complete);
                assert_eq!(
                    (h.marker, h.aligned, h.score),
                    (7, 100 - weak, expected.score)
                );
            } else {
                assert!(hit.is_none());
            }
        }
    }

    #[test]
    fn seedless_retry_needs_a_unique_word_and_support_throughout_one_path() {
        // Break every exact six-mer, with one favorable runner-up in
        // the middle. No ancestor contains residue 19.
        let ancestor: Vec<u8> = (0..96).map(|i| if i == 46 { 17 } else { i % 17 }).collect();
        let mut aa = ancestor.clone();
        for i in (3..aa.len()).step_by(6) {
            aa[i] = 19;
        }
        let score = 80 * 20 + 15 * 4 + 12;
        let make = |length, floor, copies| {
            let mut seeds = Vec::new();
            let mut markers = Vec::new();
            for id in 0..copies {
                index::Seed::append(&mut seeds, id, length, &ancestor[..length]);
                let matrix = ancestor[..length]
                    .iter()
                    .enumerate()
                    .map(|(i, &a)| {
                        let mut row = [-32; 20];
                        row[a as usize] = 20;
                        row[18] = 1;
                        row[19] = if i == 45 { 12 } else { 4 };
                        row
                    })
                    .collect();
                markers.push(Marker::new(format!("m{id}"), matrix, length, floor));
            }
            seeds.sort_unstable();
            Index::new("toy_odb12".into(), "2026-01-01".into(), markers, seeds).unwrap()
        };
        let scan = |index: &Index, aa: &[u8]| {
            let mut hits = Vec::new();
            Search::default().orf(index, aa, 0, &mut hits);
            hits
        };
        let index = make(96, 1, 1);
        let words: Vec<_> = index::words(&aa)
            .filter_map(|(_, key)| index.lookup(key))
            .collect();
        assert!(matches!(words.as_slice(), [index::Match::Alternative(_)]));
        let hits = scan(&index, &aa);
        assert_eq!(hits.len(), 1);
        assert!(hits[0].0.complete);
        assert_eq!((hits[0].0.aligned, hits[0].0.score), (96, score));
        let mut bytes = Vec::new();
        index.write(&mut bytes).unwrap();
        assert_eq!(scan(&Index::decode(&bytes).unwrap(), &aa), hits);
        assert!(scan(&make(96, score + 1, 1), &aa).is_empty());
        assert!(scan(&make(96, 1, 2), &aa).is_empty());
        assert!(scan(&make(64, 1, 1), &aa).is_empty());
        assert!(scan(&index, &aa[..95]).is_empty());
        assert!(scan(&index, &[&aa[..], &[20]].concat()).is_empty());
        // The anchor survives. Even a full path above half maximum
        // must not count a quarter with almost no evidence.
        for start in [0, 12, 60, 72] {
            let mut padded = aa.clone();
            padded[start..start + 24].fill(18);
            let m = &index.markers[0];
            let best = Rows::default().best::<1, false>(&padded, &m.matrix, 0, 36);
            assert_eq!(best.matches(), 96);
            assert!(best.score() * 2 >= m.maximum);
            assert!(scan(&index, &padded).is_empty());
        }
    }

    #[test]
    fn short_retry_requires_a_cluster_and_one_strong_full_path() {
        let domain: Vec<u8> = (0..27).map(|i| i % 15).collect();
        let votes = [
            15, 16, 17, 18, 19, 17, 16, 19, 18, 16, 17, 16, 18, 19, 15, 16, 15, 18,
        ];
        let scan = |paired: usize, distance: usize, words: usize, peak: i8, floor| {
            // Only the first word is in the domain. The strongest cluster
            // projects a distant part of this extended protein onto it.
            let mut query = domain[..paired].to_vec();
            query.splice(13..13, [19; 6]);
            query.extend(vec![18; distance]);
            query.extend(votes);
            let mut ancestor = vec![20; query.len()];
            ancestor[..6].copy_from_slice(&domain[..6]);
            let start = query.len() - votes.len();
            ancestor[start..start + words].copy_from_slice(&votes[..words]);
            let mut seeds = Vec::new();
            index::Seed::append(&mut seeds, 0, domain.len(), &ancestor);
            seeds.sort_unstable();
            seeds.dedup();
            let matrix = domain
                .iter()
                .map(|&residue| {
                    let mut row = [-32; 20];
                    row[residue as usize] = 16;
                    row[16] = peak;
                    row
                })
                .collect();
            let marker = Marker::new("m".into(), matrix, domain.len(), floor);
            let index =
                Index::new("toy_odb12".into(), "2026-01-01".into(), vec![marker], seeds).unwrap();
            let mut hits = Vec::new();
            Search::default().orf(&index, &query, 0, &mut hits);
            hits
        };
        let score = 27 * 16 - 56 - 5 * 7;
        let hits = scan(27, 150, 18, 24, score);
        assert_eq!(hits.len(), 1);
        assert!(hits[0].0.complete);
        assert_eq!((hits[0].0.aligned, hits[0].0.score), (27, score));
        assert!(scan(26, 150, 18, 24, 1).is_empty());
        assert!(scan(27, 150, 18, 26, 1).is_empty());
        assert!(scan(27, 150, 18, 24, score + 1).is_empty());
        assert!(scan(27, 150, 7, 24, 1).is_empty());
        assert!(scan(27, 600, 18, 24, 1).is_empty());
    }

    #[test]
    fn insertion_span_preserves_the_penalized_score_and_actual_pairs() {
        let score = 76 * 16 - 56 - 16 * 7;
        let mut matrix = vec![[-32; 20]; 100];
        for (i, row) in matrix.iter_mut().enumerate() {
            row[(i / 38).min(2)] = 16;
        }
        let mut marker = Marker::new("m".into(), matrix, 100, score);
        let mut rows = Rows::default();
        let peptide = |gap, tail| [vec![0; 38], vec![3; gap], vec![1; 38], vec![4; tail]].concat();
        let query = peptide(17, 24);
        let hit = rows.align::<1>(&query, &marker, 0, 0, 36).unwrap();
        assert!(hit.complete);
        assert_eq!((hit.score, hit.aligned, hit.coverage), (score, 76, 0.76));
        assert!(marker.needs_retry(&hit));
        // Unaligned padding cannot supply the missing span, and a clipped
        // tail leaves too little room for the missing columns.
        for bad in [peptide(16, 25), peptide(17, 23), peptide(0, 60)] {
            assert!(!rows.align::<1>(&bad, &marker, 0, 0, 36).unwrap().complete);
        }
        // The codon pass cannot claim peptide-only insertion support.
        let codons: Vec<_> = query.iter().flat_map(|&a| [a, 21, 21]).collect();
        let codon = rows.align::<3>(&codons, &marker, 0, 0, 108).unwrap();
        assert_eq!((codon.score, codon.aligned), (score, 76));
        assert!(!codon.complete);
        marker.fragment_floor += 1;
        assert!(!rows.align::<1>(&query, &marker, 0, 0, 36).unwrap().complete);
        marker.fragment_floor = 1;
        marker.minimum = query.len() + 1;
        assert!(!rows.align::<1>(&query, &marker, 0, 0, 36).unwrap().complete);
        marker.minimum = 100;
        let mut ambiguous = query;
        ambiguous[40] = 20;
        assert!(
            !rows
                .align::<1>(&ambiguous, &marker, 0, 0, 36)
                .unwrap()
                .complete
        );
    }

    #[test]
    fn span_can_offset_only_the_linear_insertion_cost() {
        let query = [vec![0; 45], vec![3; 16], vec![1; 45], vec![4; 10]].concat();
        for emission in [13, 14] {
            let mut matrix = vec![[-32; 20]; 100];
            for (i, row) in matrix.iter_mut().enumerate() {
                row[i / 45] = emission;
                row[5] = 32;
            }
            let marker = Marker::new("m".into(), matrix, 100, 1);
            let hit = Rows::default()
                .align::<1>(&query, &marker, 0, 0, 36)
                .unwrap();
            assert_eq!(hit.score, 90 * i32::from(emission) - 56 - 15 * 7);
            assert_eq!(hit.aligned, 90);
            assert!(hit.score * 100 < marker.maximum * 36);
            assert_eq!(hit.complete, emission == 14);
        }
    }

    #[test]
    fn below_floor_matches_require_strong_score_or_near_full_pairing() {
        let marker = Marker::new("m".into(), vec![[16; 20]; 100], 100, 750);
        let complete = |pairs, score| {
            let path = Cell(Cell::ZERO.0 + pairs * Cell::MATCH + score);
            Rows::hit(path, &marker, 0).unwrap().complete
        };
        assert!(!complete(92, 749));
        assert!(complete(92, 750));
        assert!(complete(93, 749));
        let strict = Marker::new("m".into(), vec![[16; 20]; 100], 100, i32::MAX);
        let path = Cell(Cell::ZERO.0 + 80 * Cell::MATCH + 800);
        assert!(Rows::hit(path, &strict, 0).unwrap().complete);
        assert!(!Rows::hit(Cell(path.0 - 1), &strict, 0).unwrap().complete);
    }

    #[test]
    fn sufficient_pairs_below_the_floor_can_still_seed_a_long_insertion() {
        let mut matrix = vec![[-32; 20]; 120];
        for (i, row) in matrix.iter_mut().enumerate() {
            row[usize::from(i >= 98)] = 16;
            row[3] = 32;
        }
        let query = [vec![0; 98], vec![2; 100], vec![1; 22]].concat();
        let score = 120 * 16 - 224 - 99;
        let mut marker = Marker::new("m".into(), matrix, 120, score);
        let mut rows = Rows::default();
        let partial = rows.align::<1>(&query, &marker, 0, 0, 120).unwrap();
        assert!(!partial.complete);
        assert!(marker.meets_cutoffs(partial.aligned, partial.score));
        let hit = rows.insertion(&query, &marker, &partial, 0).unwrap();
        assert_eq!((hit.aligned, hit.score), (120, score));
        marker.fragment_floor += 1;
        assert!(rows.insertion(&query, &marker, &partial, 0).is_none());
    }

    #[test]
    fn insertion_cost_counts_only_pairs_and_keeps_the_floor() {
        let mut matrix = vec![[-32; 20]; 120];
        for (i, row) in matrix.iter_mut().enumerate() {
            row[usize::from(i >= 60)] = 16;
        }
        let mut rows = Rows::default();
        for gap in [29, 30, 140] {
            let aa = [vec![0; 60], vec![2; gap], vec![1; 60]].concat();
            let path = rows.best::<1, true>(&aa, &matrix, 0, 160);
            let cost = (56 + 7 * (gap as i32 - 1)).min(224 + gap as i32 - 1);
            assert_eq!((path.matches(), path.score()), (120, 120 * 16 - cost));
            // Prefer the ordinary path on a tie.
            assert_eq!(path.peptide_count(), if gap == 29 { 0 } else { 60 });
        }

        let aa = [vec![0; 60], vec![2; 140], vec![1; 60]].concat();
        let score = 120 * 16 - 224 - 139;
        let mut marker = Marker::new("m".into(), matrix, 120, score);
        let old = rows.align::<1>(&aa, &marker, 0, 0, 160).unwrap();
        assert!(!old.complete);
        let hit = rows.insertion(&aa, &marker, &old, 0).unwrap();
        assert_eq!((hit.aligned, hit.score), (120, score));
        marker.fragment_floor += 1;
        assert!(rows.insertion(&aa, &marker, &old, 0).is_none());
    }

    #[test]
    fn short_conserved_tail_cannot_complete_an_insertion() {
        let mut matrix = vec![[-32; 20]; 100];
        for (i, row) in matrix.iter_mut().enumerate() {
            row[usize::from(i >= 74)] = 32;
        }
        let marker = Marker::new("m".into(), matrix, 100, 1);
        let mut rows = Rows::default();
        for tail in [19, 20] {
            let aa = [vec![0; 74], vec![2; 120], vec![1; tail]].concat();
            let old = rows.align::<1>(&aa, &marker, 0, 0, 140).unwrap();
            let path = rows.best::<1, true>(&aa, &marker.matrix, 0, 140);
            assert_eq!(usize::from(path.matches()), 74 + tail);
            assert_eq!(rows.insertion(&aa, &marker, &old, 0).is_some(), tail >= 20);
        }
    }

    #[test]
    fn displaced_seeds_require_independent_profile_support_and_a_complete_path() {
        // A long ancestral extension projects words near the beginning
        // of this protein far down the profile.
        let mut state = 42u32;
        let aa: Vec<_> = (0..160)
            .map(|_| {
                state = state.wrapping_mul(1664525).wrapping_add(1013904223);
                ((state >> 8) % 20) as u8
            })
            .collect();
        let matrix: Vec<_> = aa
            .iter()
            .map(|&residue| {
                let mut row = [-32; 20];
                row[residue as usize] = 16;
                row
            })
            .collect();
        let scan = |words: &[(usize, usize)], query: &[u8], floor| {
            let mut ancestor = vec![20; 3 * aa.len()];
            for &(start, end) in words {
                let offset = 2 * aa.len();
                ancestor[offset + start..offset + end].copy_from_slice(&aa[start..end]);
            }
            let mut seeds = Vec::new();
            index::Seed::append(&mut seeds, 0, aa.len(), &ancestor);
            seeds.sort_unstable();
            let marker = Marker::new("m".into(), matrix.clone(), 200, floor);
            let index = Index::new(
                "toy_odb12.2".into(),
                "2026-01-01".into(),
                vec![marker],
                seeds,
            )
            .unwrap();
            let mut hits = Vec::new();
            Search::default().orf(&index, query, 0, &mut hits);
            hits.into_iter().map(|(h, _)| h).collect::<Vec<_>>()
        };
        let dense = [(0, 48)];
        let sparse = [(0, 6), (72, 78)];
        let maximum = 16 * aa.len() as i32;
        // This single word projects to row 146. Its neighbors support
        // row 120, within one vote span of the approximate placement.
        let isolated = [(120, 126)];
        for words in [&dense[..], &sparse[..], &isolated[..]] {
            let hits = scan(words, &aa, maximum);
            assert_eq!(hits.len(), 1);
            assert!(hits[0].complete);
            assert_eq!((hits[0].aligned, hits[0].score), (aa.len(), maximum));
            assert!(scan(words, &aa, maximum + 1).is_empty());
            assert!(scan(words, &aa[..100], 1).is_empty());
            // The two anchors survive, but an unrelated tail cannot
            // complete a partial domain, even on a long enough ORF.
            let mut partial = aa.clone();
            partial[100..].fill(0);
            assert!(scan(words, &partial, 1).is_empty());
        }
        assert!(scan(&[(0, 6)], &aa, 1).is_empty());
        assert!(scan(&[(0, 7)], &aa, 1).is_empty());
        // Too far from the projected position, or an unrelated flank.
        assert!(scan(&[(72, 78)], &aa, 1).is_empty());
        let mut broken = aa.clone();
        broken[114..120].fill(20);
        assert!(scan(&isolated, &broken, 1).is_empty());
        let mut motif = vec![0; aa.len()];
        motif[114..132].copy_from_slice(&aa[114..132]);
        assert!(scan(&isolated, &motif, 1).is_empty());
    }

    #[test]
    fn retry_needs_ordered_profile_matches_within_the_feasible_band() {
        let mut matrix = vec![[-32; 20]; 140];
        // With 128 possible steps between window starts, probes begin
        // at rows 8, 24, 40, ... . Give just two probes positive evidence.
        for row in &mut matrix[40..52] {
            row[0] = 16;
        }
        for row in &mut matrix[56..68] {
            row[1] = 16;
        }
        let marker = Marker::new("m".into(), matrix, 140, 1);
        let mut aa = vec![20; 140];
        aa[40..52].fill(0);
        assert_eq!(marker.retry_band(&aa, 0, None), None);
        aa[56..68].fill(1);
        // At least 112 pairs must fit, leaving 28 unpaired on either side.
        assert_eq!(marker.retry_band(&aa, 0, None), Some((0, 28)));
        assert_eq!(marker.retry_band(&aa, 200, None), None);
        // Both anchors on the original diagonal are already accounted for.
        assert_eq!(marker.retry_band(&aa, 0, Some(10)), None);
        assert_eq!(marker.retry_band(&aa, 80, Some(10)), Some((0, 28)));
        aa[40..52].fill(1);
        aa[56..68].fill(0);
        assert_eq!(marker.retry_band(&aa, 0, None), None);
    }

    #[test]
    fn encoded_codons_match_internal_translation_for_every_code() {
        for id in 1..=33 {
            let Ok(code) = id.to_string().parse::<GeneticCode>() else {
                continue;
            };
            let scratch = Scratch::new(code);
            for (i, &actual) in scratch.translation.iter().enumerate() {
                let codon = [i / 16, i / 4 % 4, i % 4].map(|j| b"TCAG"[j]);
                let expected = match code.translate(&codon).unwrap() {
                    b'*' => 21,
                    residue => amino(residue),
                };
                assert_eq!(actual, expected);
            }
        }
    }

    #[derive(Clone, Copy, Debug, Default, PartialEq)]
    struct Path {
        score: i32,
        matches: u16,
        shifts: u8,
        inserted: u16,
    }

    impl Path {
        fn gap(self, extend: Self) -> Self {
            if extend.score - 7 > self.score - 56 {
                Self {
                    score: extend.score - 7,
                    ..extend
                }
            } else {
                Self {
                    score: self.score - 56,
                    ..self
                }
            }
        }
    }

    // Full grid, with separate local, vertical and horizontal paths at
    // every position. Keep the first path on every score tie.
    fn reference(aa: &[u8], matrix: &[[i8; 20]], diag: i32, band: i32, stride: usize) -> Path {
        reference_grid(aa, matrix, diag, band, stride, false)
    }
    fn reference_span(aa: &[u8], matrix: &[[i8; 20]], diag: i32, band: i32) -> Path {
        reference_grid(aa, matrix, diag, band, 1, true)
    }
    fn reference_grid(
        aa: &[u8],
        matrix: &[[i8; 20]],
        diag: i32,
        band: i32,
        stride: usize,
        clipped: bool,
    ) -> Path {
        let zero = Path::default();
        let mut grid = vec![vec![[zero; 3]; aa.len() + 4]; matrix.len() + 1];
        let mut best = zero;
        for (i, row) in matrix.iter().enumerate() {
            for (j, &residue) in aa.iter().enumerate() {
                if (j as i32 - (i * stride) as i32 - diag).abs() > band {
                    continue;
                }
                if clipped && (j < i || aa.len() - j < matrix.len() - i) {
                    continue;
                }
                let col = j + 4;
                let mut pair = grid[i][col - stride][0];
                if stride == 3 {
                    for skip in [2, 4] {
                        let mut shifted = grid[i][col - skip][0];
                        if shifted.shifts < 2 && shifted.score - 96 > pair.score {
                            shifted.shifts += 1;
                            shifted.score -= 96;
                            pair = shifted;
                        }
                    }
                }
                pair.score += match residue {
                    21 => -96,
                    20 => -32,
                    c => {
                        pair.matches += 1;
                        i32::from(row[c as usize])
                    }
                };
                let above = grid[i][col];
                let left = grid[i + 1][col - stride];
                let vertical = above[0].gap(above[1]);
                let mut horizontal = left[0].gap(left[2]);
                horizontal.inserted += 1;
                let mut local = zero;
                for candidate in [pair, vertical, horizontal] {
                    if candidate.score > local.score {
                        local = candidate;
                    }
                }
                if local.score > best.score {
                    best = local;
                }
                grid[i + 1][col] = [local, vertical, horizontal];
            }
        }
        best
    }

    #[test]
    fn moving_bands_match_full_grid_with_reused_rows() {
        let mut rows = Rows::default();
        let mut seed = 42u32;
        let mut next = |n| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            (seed >> 8) as usize % n
        };
        for _ in 0..400 {
            let aa: Vec<_> = (0..next(120)).map(|_| next(22) as u8).collect();
            let matrix: Vec<_> = (0..next(60))
                .map(|_| std::array::from_fn(|_| [-128, -96, -56, -32, 0, 7, 28, 56, 96][next(9)]))
                .collect();
            let diag = next(200) as i32 - 130;
            let band = next(50) as i32;
            for stride in [1, 3] {
                let cell = if stride == 1 {
                    rows.best::<1, false>(&aa, &matrix, diag, band)
                } else {
                    rows.best::<3, false>(&aa, &matrix, diag, band)
                };
                let expected = reference(&aa, &matrix, diag, band, stride);
                if stride == 1 {
                    let span = rows.band::<1, false, true>(&aa, &matrix, diag, band);
                    let span_expected = reference_span(&aa, &matrix, diag, band);
                    assert_eq!(
                        (span.score(), span.matches(), span.peptide_count()),
                        (
                            span_expected.score,
                            span_expected.matches,
                            span_expected.inserted
                        )
                    );
                }
                assert_eq!(
                    (cell.score(), cell.matches(), cell.shifts()),
                    (expected.score, expected.matches, expected.shifts),
                    "stride={stride} diag={diag} band={band}"
                );
            }
        }
    }

    #[test]
    fn ties_ignore_metadata_and_maximum_length_does_not_carry() {
        let first = Cell(Cell::ZERO.0 + 100 + Cell::MATCH);
        let second = Cell(Cell::ZERO.0 + 100 + Cell::SHIFT + 4 * Cell::MATCH);
        assert_eq!(first.better(second).0, first.0);
        assert_eq!(second.better(first).0, second.0);
        let extend = Cell(second.0 - 49);
        assert_eq!(first.gap(extend).0, first.0 - 56);
        assert_eq!(Cell::ZERO.try_shift(Cell::ZERO).0, Cell::ZERO.0);
        let tied = Cell(second.0 + 96);
        assert_eq!(first.try_shift(tied).0, first.0);
        let winning = Cell(tied.0 + 1);
        assert_eq!(first.try_shift(winning).0, second.0 + 1 + Cell::SHIFT);
        assert_eq!(first.try_shift(Cell(winning.0 + Cell::SHIFT)).0, first.0);

        let len = u16::MAX as usize;
        let mut rows = Rows::default();
        let best = rows.best::<1, false>(&vec![0; len], &vec![[127; 20]; len], 0, 1);
        assert_eq!(best.score(), 127 * len as i32);
        assert_eq!((best.matches(), best.shifts()), (u16::MAX, 0));
        assert!(rows.previous.len() < 16);
    }
}
