//! Overlapping mates describe the same fragment. Merge before counting so a
//! single short insert cannot cast two votes for an otherwise unsupported path.
use mintx_io::Record;

mod adapters;
use adapters::Adapters;

const MIN_OVERLAP: usize = 20;
const SHORT_OVERLAP: usize = 14;
const WORD_BASES: usize = 16;
pub(crate) const SAMPLE_PAIRS: usize = 4096;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Mode {
    Separate,
    Standard,
    Noisy,
}

#[derive(Default)]
pub(crate) struct Sample {
    pub pairs: usize,
    pub hits: usize,
    pub bases: usize,
    pub errors: usize,
    pub adapter_pairs: usize,
    adapters: Option<Adapters>,
    /// Clip in fragment orientation immediately after resolving the mates.
    pub clip_tails: bool,
    #[cfg(feature = "short-study")]
    pub terminal_tag: Option<crate::input::short_study::Tag>,
}

impl Sample {
    /// Measure disagreement between mates on conservative, unambiguous
    /// alignments, independently of read correction and Phred calibration.
    pub(crate) fn measure<'a>(pairs: impl Iterator<Item = (&'a Record, &'a Record)>) -> Self {
        let mut sample = Self::default();
        let mut overlap = Overlap::default();
        let mut overhangs = Vec::new();
        for (left, right) in pairs.take(SAMPLE_PAIRS) {
            sample.pairs += 1;
            let mut mate = right.clone();
            mate.reverse_complement_in_place();
            if let Some(hit) = overlap.alignment(&left.seq, &mate.seq, false) {
                sample.hits += 1;
                sample.bases += hit.len;
                sample.errors += hit.errors;
                if let Some(pair) = Adapters::from_overhangs(&left.seq, &mate.seq, &hit) {
                    overhangs.push((pair, hit.len));
                }
            }
        }
        if let Some((pair, count)) = Adapters::infer(&mut overhangs) {
            sample.adapters = Some(pair);
            sample.adapter_pairs = count;
        }
        sample
    }

    pub(crate) fn adapter_insert(&self, left: &[u8], right_rc: &[u8]) -> Option<usize> {
        self.adapters.as_ref()?.insert_length(left, right_rc)
    }

    pub(crate) fn mode(&self) -> Mode {
        if self.pairs < 1024 {
            return Mode::Standard;
        }
        // Chance matches between copies of repeats occur even in libraries
        // with no overlapping mates. Leave both reads intact in this regime.
        if self.hits * 256 < self.pairs {
            return Mode::Separate;
        }
        // Two observations of the same insert can each contribute noise.
        // Require frequent overlaps as well as >=0.6% disagreement.
        if self.hits * 8 >= self.pairs && self.errors * 1000 >= 6 * self.bases {
            Mode::Noisy
        } else {
            Mode::Standard
        }
    }
}

#[derive(Default)]
pub(crate) struct Overlap {
    left: Vec<u64>,
    right: Vec<u64>,
}

#[derive(Debug, PartialEq, Eq)]
struct Alignment {
    left: usize,
    right: usize,
    len: usize,
    errors: usize,
}

// One bit per base within each nibble. AND + popcount counts exact matches
// between two windows, excluding ambiguous bases and padding on either side.
fn windows(seq: &[u8], words: &mut Vec<u64>) {
    // Index by the full byte so packing needs no per-base range check.
    const NIBBLE: [u8; 256] = {
        let mut table = [0; 256];
        table[b'A' as usize] = 1;
        table[b'C' as usize] = 2;
        table[b'G' as usize] = 4;
        table[b'T' as usize] = 8;
        table
    };
    let nibble = |base: u8| NIBBLE[base as usize];
    words.resize(seq.len(), 0);
    let (prefix, pairs) = seq.as_rchunks::<2>();
    let (first, output) = words.as_rchunks_mut::<2>();
    let mut word = 0;
    // Build both windows from the same suffix so only one shift carries
    // over to the next pair. The later base is the high nibble of the pair.
    for (&[a, b], [left, right]) in pairs.iter().zip(output).rev() {
        let high = nibble(b);
        let pair = (high << 4) | nibble(a);
        *right = (word << 4) | u64::from(high);
        word = (word << 8) | u64::from(pair);
        *left = word;
    }
    if let [base] = prefix {
        first[0] = (word << 4) | u64::from(nibble(*base));
    }
}

const STANDARD_DIVISOR: usize = 20;
const NOISY_DIVISOR: usize = 14;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Scan {
    Continue,
    StopSide,
    Ambiguous,
}

// Screen one side in order of decreasing overlap. The first offset in
// each block bounds the mismatch budget for the rest. Score the survivors
// with their own exact bounds, preserving the order for early termination.
#[inline]
fn scan_offsets(
    words: &[u64],
    mate: &[u64],
    minimum: usize,
    divisor: usize,
    start: usize,
    mut visit: impl FnMut(usize, usize, usize) -> Scan,
) -> Scan {
    const BLOCK: usize = 16;
    const WIDE: usize = 7;
    // Seven mismatches require at least 7 * 14 bases at the first
    // offset. Even the last offset in that block has two whole words.
    const {
        assert!(BLOCK - 1 + 2 * WORD_BASES <= WIDE * NOISY_DIVISOR);
    }
    let first = mate[0];
    let second = mate[WORD_BASES];
    let end = words.len() + 1 - minimum;
    let full = words.len() + 1 - minimum.max(WORD_BASES);
    let (blocks, _) = words[start..full].as_chunks::<BLOCK>();
    for (g, block) in blocks.iter().enumerate() {
        let base = start + g * BLOCK;
        let limit = mate.len().min(words.len() - base) / divisor;
        let mut hits = block.map(|x| (x & first).count_ones());
        let checked = if limit >= WIDE {
            let extra = &words[base + WORD_BASES..][..BLOCK];
            for (score, &word) in hits.iter_mut().zip(extra) {
                *score += (word & second).count_ones();
            }
            2 * WORD_BASES
        } else {
            WORD_BASES
        };
        // Separate the fixed-width comparisons from the variable-cost
        // alignment so the compiler can vectorize across offsets.
        let mut mask = 0u32;
        for (i, &count) in hits.iter().enumerate() {
            mask |= u32::from(count as usize + limit >= checked) << i;
        }
        while mask != 0 {
            let i = mask.trailing_zeros() as usize;
            mask &= mask - 1;
            let decision = visit(base + i, checked - hits[i] as usize, checked);
            if decision != Scan::Continue {
                return decision;
            }
        }
    }
    // The remaining offsets also cover the two partial words allowed
    // in noisy mode. Padding contributes neither a hit nor a mismatch.
    let tail = start + blocks.len() * BLOCK;
    let limit = mate.len().min(words.len() - tail) / divisor;
    for (i, &word) in words[tail..end].iter().enumerate() {
        let offset = tail + i;
        let hits = (word & first).count_ones() as usize;
        let errors = (words.len() - offset).min(WORD_BASES) - hits;
        if errors <= limit {
            let decision = visit(offset, errors, WORD_BASES);
            if decision != Scan::Continue {
                return decision;
            }
        }
    }
    Scan::StopSide
}

impl Overlap {
    fn alignment(&mut self, a: &[u8], b: &[u8], noisy: bool) -> Option<Alignment> {
        if a.len().min(b.len()) < MIN_OVERLAP {
            return None;
        }
        windows(a, &mut self.left);
        windows(b, &mut self.right);
        let mut best = None;
        let mut high = 0;
        let mut second = 0;
        // Both mates are already in fragment orientation. Negative offsets
        // also allow inserts shorter than either read, with flanking adapters.
        let (minimum, divisor) = if noisy {
            (SHORT_OVERLAP, NOISY_DIVISOR)
        } else {
            (MIN_OVERLAP, STANDARD_DIVISOR)
        };
        // Visit longer overlaps first on each side. Only a unique
        // winner more than ten points ahead can be returned.
        let mut consider = |left: usize, right: usize, mut errors: usize, checked: usize| -> Scan {
            let n = (a.len() - left).min(b.len() - right);
            // Even a perfect match must be within ten points to
            // affect the call. Offset zero starts a new decreasing run.
            if n + 10 < high {
                return Scan::StopSide;
            }
            // Negative offsets imply read-through. Keep the conservative
            // threshold there even if ordinary overlaps are often noisy.
            let max_errors = if right == 0 {
                n / divisor
            } else {
                n / STANDARD_DIVISOR
            };
            if errors > max_errors {
                return Scan::Continue;
            }
            for j in (checked..n).step_by(WORD_BASES) {
                let common = self.left[left + j] & self.right[right + j];
                errors += (n - j).min(WORD_BASES) - common.count_ones() as usize;
                if errors > max_errors {
                    return Scan::Continue;
                }
            }
            if n < MIN_OVERLAP || errors > n / STANDARD_DIVISOR {
                let changes = a[left..left + n]
                    .windows(2)
                    .filter(|w| w[0] != w[1])
                    .count();
                if changes < n / 3 {
                    return Scan::Continue;
                }
            }
            let score = n - 6 * errors;
            if score > high {
                second = high;
                high = score;
                best = Some(Alignment {
                    left,
                    right,
                    len: n,
                    errors,
                });
            } else {
                second = second.max(score);
            }
            // No remaining alignment can beat this runner-up by more
            // than ten, even for a perfect match spanning the shorter read.
            if second + 10 >= a.len().min(b.len()) {
                return Scan::Ambiguous;
            }
            Scan::Continue
        };
        if scan_offsets(
            &self.right,
            &self.left,
            MIN_OVERLAP,
            STANDARD_DIVISOR,
            1,
            |i, errors, checked| consider(0, i, errors, checked),
        ) == Scan::Ambiguous
        {
            return None;
        }
        if scan_offsets(
            &self.left,
            &self.right,
            minimum,
            divisor,
            0,
            |i, errors, checked| consider(i, 0, errors, checked),
        ) == Scan::Ambiguous
        {
            return None;
        }
        // A short repeat can produce two equally convincing offsets. Keep
        // the separate read paths in that case.
        if second > 0 && high - second <= 10 {
            return None;
        }
        best
    }

    /// The right mate must be reverse-complemented, including its qualities.
    /// On success the left record holds the insert. On failure neither changes.
    pub(crate) fn merge(&mut self, a: &mut Record, b: &Record, mode: Mode) -> bool {
        if mode == Mode::Separate {
            return false;
        }
        let Some(Alignment {
            left, right, len, ..
        }) = self.alignment(&a.seq, &b.seq, mode == Mode::Noisy)
        else {
            return false;
        };
        for j in 0..len {
            let x = left + j;
            let y = right + j;
            let q1 = a.phred(x);
            let q2 = b.phred(y);
            // Ties in Phred are frequent on constant-quality inputs. Prefer
            // the observation further from a read boundary in that case.
            let inner1 = x.min(a.seq.len() - 1 - x);
            let inner2 = y.min(b.seq.len() - 1 - y);
            let other = a.seq[x] == b'N' || (b.seq[y] != b'N' && (q2, inner2) > (q1, inner1));
            if other {
                a.seq[x] = b.seq[y];
            }
            if let Some(q) = &mut a.qual {
                q[x] = 33 + if other { q2 } else { q1 };
            }
        }
        // Outer read boundaries delimit the insert. Everything past the
        // opposite boundary is read-through, not a terminal exon.
        a.seq.truncate(left + len);
        a.seq.extend_from_slice(&b.seq[right + len..]);
        if let Some(q) = &mut a.qual {
            q.truncate(left + len);
            if let Some(q2) = &b.qual {
                q.extend_from_slice(&q2[right + len..]);
            } else {
                q.resize(a.seq.len(), 33 + 40);
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(seq: &[u8], phred: u8) -> Record {
        Record {
            id: "fragment".into(),
            seq: seq.to_vec(),
            qual: Some(vec![33 + phred; seq.len()]),
        }
    }

    const INSERT: &[u8] = b"GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACGCATGTCCAGT";

    #[test]
    fn overlap_modes_require_both_frequency_and_disagreement() {
        let mut sample = Sample::default();
        assert_eq!(sample.mode(), Mode::Standard);
        sample.pairs = 1023;
        assert_eq!(sample.mode(), Mode::Standard);
        sample.pairs += 1;
        assert_eq!(sample.mode(), Mode::Separate);
        sample.hits = 4;
        sample.bases = 200;
        sample.errors = 4;
        assert_eq!(sample.mode(), Mode::Standard);
        sample.hits = 128;
        sample.bases = 5000;
        sample.errors = 29;
        assert_eq!(sample.mode(), Mode::Standard);
        sample.errors += 1;
        assert_eq!(sample.mode(), Mode::Noisy);
    }

    #[test]
    fn noisy_pairs_allow_short_overlaps_and_correct_disagreements() {
        let mut overlap = Overlap::default();
        for (offset, edits) in [(25, 1), (11, 2)] {
            let mut left = read(&INSERT[..39], 27);
            let right = read(&INSERT[offset..], 35);
            for base in &mut left.seq[offset..offset + edits] {
                *base = if *base == b'A' { b'C' } else { b'A' };
            }
            let before = left.clone();
            assert!(!overlap.merge(&mut left, &right, Mode::Standard));
            assert_eq!(left, before);
            assert!(overlap.merge(&mut left, &right, Mode::Noisy));
            assert_eq!(left.seq, INSERT);
            assert_eq!(left.qual.unwrap().len(), INSERT.len());
        }
    }

    #[test]
    fn noisy_policy_keeps_short_read_through_and_low_complexity_separate() {
        for (a, b) in [
            (&INSERT[..39], &INSERT[26..]), // only 13 bases
            (&INSERT[12..], &INSERT[..30]), // read-through, 18 bases
            (b"GCTAATGCGTTAAAAAAAAAAAAAA", b"AAAAAAAAAAAAAACTGGTCTAAC"),
        ] {
            let mut left = read(a, 30);
            assert!(!Overlap::default().merge(&mut left, &read(b, 30), Mode::Noisy));
        }
    }

    #[test]
    fn an_isolated_repeat_match_does_not_modify_either_mate() {
        let mut a = read(&INSERT[..39], 28);
        let b = read(&INSERT[14..], 35);
        let before = a.clone();
        assert!(!Overlap::default().merge(&mut a, &b, Mode::Separate));
        assert_eq!(a, before);
    }

    #[test]
    fn overlap_votes_once_and_respects_mate_quality() {
        let mut a = read(&INSERT[..39], 28);
        let b = read(&INSERT[14..], 35);
        a.seq[18] = b'A';
        assert_ne!(a.seq[18], b.seq[4]);
        assert!(Overlap::default().merge(&mut a, &b, Mode::Standard));
        assert_eq!(a.seq, INSERT);
        assert_eq!(a.qual.as_ref().unwrap().len(), INSERT.len());
        assert_eq!((a.phred(13), a.phred(14), a.phred(50)), (28, 35, 35));
    }

    #[test]
    fn clips_read_through_on_both_sides_of_short_inserts() {
        let mut a = read(&[INSERT, b"GTCAG"].concat(), 37);
        let b = read(&[b"TTCCAAGT".as_slice(), INSERT].concat(), 34);
        assert!(Overlap::default().merge(&mut a, &b, Mode::Standard));
        assert_eq!(a.seq, INSERT);
        assert_eq!(a.qual.unwrap(), vec![70; INSERT.len()]);
    }

    #[test]
    fn ambiguous_offsets_and_short_or_unknown_overlaps_do_not_merge() {
        for (a, b) in [
            (vec![b'A'; 45], vec![b'A'; 45]),
            (vec![b'N'; 45], vec![b'N'; 45]),
            (INSERT[..30].to_vec(), INSERT[11..].to_vec()),
        ] {
            let mut left = read(&a, 30);
            let before = left.clone();
            assert!(!Overlap::default().merge(&mut left, &read(&b, 30), Mode::Standard));
            assert_eq!(left, before);
        }
    }

    #[test]
    fn a_runner_up_exactly_ten_points_behind_still_blocks_merging() {
        // A perfect match at offset zero and a shorter, periodic match.
        // The shorter one need only be scored down to the ambiguity limit.
        for repeat in [b"GATCGGCATA".as_slice(), b"GATCGGCATAT"] {
            let read = repeat.repeat(5);
            let mate = [read.as_slice(), b"CCCCCCCCCCCC"].concat();
            let hit = Overlap::default().alignment(&read, &mate, false);
            assert_eq!(
                hit.map(|h| h.len),
                (repeat.len() > 10).then_some(read.len())
            );
        }
    }

    #[test]
    fn screened_offsets_match_exhaustive_scoring() {
        fn exhaustive(a: &[u8], b: &[u8], noisy: bool) -> Option<Alignment> {
            let mut hits = Vec::new();
            for left in 0..a.len() {
                for right in 0..if left == 0 { b.len() } else { 1 } {
                    let relaxed = noisy && right == 0;
                    let len = (a.len() - left).min(b.len() - right);
                    if len < if relaxed { SHORT_OVERLAP } else { MIN_OVERLAP } {
                        continue;
                    }
                    let seq = &a[left..left + len];
                    let errors = seq
                        .iter()
                        .zip(&b[right..])
                        .filter(|(x, y)| x != y || **x == b'N')
                        .count();
                    if errors > len / if relaxed { 14 } else { 20 } {
                        continue;
                    }
                    if (len < MIN_OVERLAP || errors > len / 20)
                        && seq.windows(2).filter(|w| w[0] != w[1]).count() < len / 3
                    {
                        continue;
                    }
                    hits.push((
                        len - 6 * errors,
                        Alignment {
                            left,
                            right,
                            len,
                            errors,
                        },
                    ));
                }
            }
            hits.sort_by_key(|h| h.0);
            let (score, best) = hits.pop()?;
            hits.last()
                .is_none_or(|other| score - other.0 > 10)
                .then_some(best)
        }

        let mut state = 37_u64;
        let seq: Vec<u8> = (0..700)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect();
        let mut overlap = Overlap::default();
        for (start, end, len) in [
            (5, 20_usize, 27),
            (20, 40, 20),
            // The final block can be full on just one side. Noisy
            // mode also permits two partial words after that block.
            (15, 31, 32),
            (16, 32, 33),
            (17, 35, 36),
            (16, 36, 35),
            (31, 51, 52),
            (32, 52, 53),
            (0, 97, 98),
            (0, 98, 99),
            (0, 139, 140),
            (0, 140, 141),
            (0, 150, 151),
            (17, 350, 320),
        ] {
            let a = &seq[..end];
            for offset in [
                start,
                15,
                16,
                17,
                end - 14,
                end - 15,
                end - 16,
                end - 20,
                end.saturating_sub(31),
                end.saturating_sub(32),
                end.saturating_sub(33),
                end.saturating_sub(97),
                end.saturating_sub(98),
                end.saturating_sub(99),
                end.saturating_sub(139),
                end.saturating_sub(140),
                end.saturating_sub(141),
            ] {
                let mut b = seq[offset..offset + len].to_vec();
                for changes in [0, 1, 6, 7, 11, 16] {
                    b[..changes].fill(b'N');
                    for noisy in [false, true] {
                        for (a, b) in [(a, b.as_slice()), (b.as_slice(), a)] {
                            assert_eq!(overlap.alignment(a, b, noisy), exhaustive(a, b, noisy));
                        }
                    }
                }
            }
        }

        // The two best scores can occur on either side of offset zero,
        // with ties exactly at the ambiguity cutoff. Test unequal ends.
        for period in [1, 3, 5, 9, 10, 11, 12, 21] {
            let mut repeat = seq[..period].repeat(210usize.div_ceil(period));
            for i in [0, 8, 41, 144] {
                repeat[i] = b'N';
                for shift in [0, 1, period - 1] {
                    let a = &repeat[..150];
                    let b = &repeat[shift..shift + 165];
                    for noisy in [false, true] {
                        for (a, b) in [(a, b), (b, a)] {
                            assert_eq!(overlap.alignment(a, b, noisy), exhaustive(a, b, noisy));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn paired_windows_match_scalar_packing_for_every_byte() {
        let mut seq = INSERT.to_vec();
        seq.extend(0..=u8::MAX);
        seq.push(b'T');
        let mut words = Vec::new();
        // Shift every byte through both positions of a pair, then reuse
        // the buffer for shorter inputs around a word boundary.
        for len in [seq.len(), seq.len() - 1, 17, 16, 15, 2, 1, 0] {
            windows(&seq[..len], &mut words);
            assert_eq!(words.len(), len);
            let mut word = 0_u64;
            for i in (0..len).rev() {
                let nibble = match seq[i] {
                    b'A' => 1,
                    b'C' => 2,
                    b'G' => 4,
                    b'T' => 8,
                    _ => 0,
                };
                word = (word << 4) | nibble;
                assert_eq!(words[i], word, "length {len}, offset {i}");
            }
        }
    }

    #[test]
    fn packed_matches_equal_scalar_matches_at_every_offset() {
        let mut a = INSERT.to_vec();
        let mut b = INSERT[6..].to_vec();
        a[4] = b'N';
        b[9] = b'N';
        let mut x = Vec::new();
        let mut y = Vec::new();
        windows(&a, &mut x);
        windows(&b, &mut y);
        for (i, &word) in x.iter().enumerate() {
            for (j, &other) in y.iter().enumerate() {
                let exact = a[i..]
                    .iter()
                    .zip(&b[j..])
                    .take(WORD_BASES)
                    .filter(|(l, r)| l == r && **l != b'N')
                    .count();
                assert_eq!((word & other).count_ones() as usize, exact);
            }
        }
    }
}
