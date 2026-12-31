//! Infer substitution noise independently of FASTQ quality calibration. For
//! noisy libraries, propose corrections at boundaries of singleton runs
//! or recover a missing anchor in a short read. Each pass scores all
//! proposals before changing the read. Both use the original spectrum.

use mintx_kmer::{decode_base, encode_base};

use super::spectrum::{Counter, Lookup, Spectrum, K};
use super::{packed_windows, Fragment};

fn windows<const N: usize>(seq: &[u8], mut visit: impl FnMut(usize, u64, u64)) {
    let mask = (1_u64 << (2 * N)) - 1;
    let (mut forward, mut reverse, mut length) = (0, 0, 0);
    for (i, &base) in seq.iter().enumerate() {
        let Some(code) = encode_base(base) else {
            length = 0;
            continue;
        };
        forward = ((forward << 2) | u64::from(code)) & mask;
        reverse = (reverse >> 2) | (u64::from(3 - code) << (2 * N - 2));
        length += 1;
        if length >= N {
            visit(i + 1 - N, forward, reverse);
        }
    }
}

#[derive(Default)]
pub(crate) struct Sample {
    pub fragments: usize,
    pub centers: usize,
    pub discordant: usize,
}

impl Sample {
    const MIN_CENTERS: usize = 10_000;

    /// Look for a single discordant base between identical 13-base flanks.
    /// Sample by flanks alone so the center base cannot affect inclusion.
    pub(super) fn measure(fragments: &[Fragment]) -> Self {
        let mut keys = Vec::new();
        for fragment in fragments {
            for record in std::iter::once(&fragment.left).chain(&fragment.right) {
                windows::<27>(&record.seq, |_, f, r| {
                    let flanks = |x: u64| ((x >> 28) << 26) | (x & ((1 << 26) - 1));
                    let (a, b) = (flanks(f), flanks(r));
                    let key = a.min(b);
                    if a == b || (key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 32) & 7 != 0 {
                        return;
                    }
                    let oriented = if a < b { f } else { r };
                    keys.push((key << 2) | ((oriented >> 26) & 3));
                });
            }
        }
        keys.sort_unstable();
        let mut sample = Self {
            fragments: fragments.len(),
            ..Self::default()
        };
        for group in keys.chunk_by(|a, b| a >> 2 == b >> 2) {
            // Single observations carry no information. Exclude abundant
            // repeats that can dominate a prefix of the input.
            if !(2..=64).contains(&group.len()) {
                continue;
            }
            let mut counts = [0; 4];
            for &key in group {
                counts[(key & 3) as usize] += 1;
            }
            sample.centers += group.len();
            if counts.contains(&(group.len() - 1)) {
                sample.discordant += 1;
            }
        }
        sample
    }

    /// Around one to three differences per thousand, changing the first
    /// few thousand fragments can flip the decision. Seek a larger sample
    /// in that range, subject to the same read and base limits.
    pub(super) fn settled(&self) -> bool {
        self.centers >= Self::MIN_CENTERS
            && (self.centers >= 100_000
                || self.discordant * 1000 < self.centers
                || self.discordant * 1000 >= self.centers * 3)
    }

    pub(super) fn noisy(&self) -> bool {
        // Allow a background of one disagreement per thousand observations.
        // A square-root margin makes the cutoff stricter for small samples.
        // Overlapping contexts make this a heuristic.
        let background = self.centers as f64 / 1000.0;
        self.centers >= Self::MIN_CENTERS
            && self.discordant as f64 > background + 3.0 * background.sqrt()
    }
}

impl Counter {
    pub fn observe(&mut self, seq: &[u8]) {
        windows::<K>(seq, |_, f, r| self.add(f.min(r)));
    }

    pub(super) fn observe_packed(&mut self, bytes: &[u8], len: usize) {
        packed_windows::<K>(bytes, len, |[f, r]| self.add(f.min(r)));
    }
}

#[derive(Clone, Copy, Default)]
struct Word {
    strands: [u64; 2],
    count: u8,
}

/// XOR by the same two bits changes the complementary base as well.
fn substitute([f, r]: [u64; 2], offset: usize, change: u8) -> [u64; 2] {
    let mask = u64::from(change);
    [
        f ^ (mask << (2 * (K - 1 - offset))),
        r ^ (mask << (2 * offset)),
    ]
}

impl Word {
    // Issue the three independent lookups together. Keep the XOR
    // order so the selected index also identifies the substitution.
    fn alternatives(self, spectrum: &Lookup<'_>, offset: usize) -> [u64; 3] {
        [1, 2, 3].map(|change| {
            let [a, b] = substitute(self.strands, offset, change);
            let key = a.min(b);
            if spectrum.prefetch_tables {
                spectrum.prefetch(key);
            }
            key
        })
    }

    fn restored(self, spectrum: &Lookup<'_>, offset: usize, change: u8) -> bool {
        let [f, r] = substitute(self.strands, offset, change);
        spectrum.count(f.min(r)) == 2
    }
}

// A boundary proposal requires this many consecutive singletons,
// truncated only at a read end.
const SUPPORT: usize = 3;

// Four sampled 19-mers fit in one load. Advancing by 4 * SUPPORT
// starts the next group on a byte boundary, even for odd strides.
fn sample_keys(bytes: &[u8], last: usize, mut visit: impl FnMut(u64)) {
    const GROUP: usize = 4 * SUPPORT;
    const MASK: u64 = (1 << (2 * K)) - 1;
    // With a group and one more start, we have eight bytes. The
    // final group has at most eight and may need zero padding.
    const {
        assert!(K + GROUP >= 29 && K + GROUP <= 32);
    }
    let strands = |data: [u8; 8]| {
        const EVEN: u64 = 0x5555_5555_5555_5555;
        let raw = u64::from_le_bytes(data);
        let x = raw.reverse_bits();
        // The first base occupies the low pair. Reverse the pairs
        // for the forward strand and complement in place for the other.
        (((x & EVEN) << 1) | ((x >> 1) & EVEN), !raw)
    };
    let mut sample = |(f, r): (u64, u64), i: usize| {
        let forward = (f >> (64 - 2 * (K + i))) & MASK;
        let reverse = (r >> (2 * i)) & MASK;
        visit(forward.min(reverse));
    };
    let mut first = 0;
    while last - first >= GROUP {
        let pair = strands(*bytes[first / 4..].first_chunk::<8>().unwrap());
        for i in 0..4 {
            sample(pair, i * SUPPORT);
        }
        first += GROUP;
    }
    // Include the rightmost window once, even off the sampling grid.
    let mut tail = [0; 8];
    let rest = &bytes[first / 4..];
    tail[..rest.len()].copy_from_slice(rest);
    let pair = strands(tail);
    for i in (0..last - first).step_by(SUPPORT) {
        sample(pair, i);
    }
    sample(pair, last - first);
}

/// Narrow correction to windows that can still contain a proposal.
/// Keep the cost of unsuccessful checks local to one replay batch.
#[derive(Default)]
pub(super) struct SupportCheck {
    checked: usize,
    skipped: usize,
}

impl SupportCheck {
    fn correction_range(
        &mut self,
        bytes: &[u8],
        len: usize,
        spectrum: &Lookup<'_>,
    ) -> Option<std::ops::Range<usize>> {
        // A paged replay must consume its prefetched counts in order.
        // For sparse libraries, stop checking when fewer than a third of
        // the first 32 (or subsequent) reads avoid the full pass.
        if !spectrum.prefetch_tables
            || len <= K
            || len >= Corrector::LOOKUP_BLOCK + K
            || (self.checked >= 32 && self.skipped * 3 < self.checked)
        {
            return Some(0..len);
        }

        // Every possible full run crosses one of these positions. Also
        // check the last word for shorter runs at the right boundary.
        // Any repeated word rules out the all-singleton anchor recovery.
        let last = len - K;
        let mut keys = [0; (Corrector::LOOKUP_BLOCK - 1).div_ceil(SUPPORT) + 1];
        let mut count = 0;
        sample_keys(bytes, last, |key| {
            spectrum.prefetch(key);
            keys[count] = key;
            count += 1;
        });
        let keys = &keys[..count];
        let weak = |&key| spectrum.count(key) != 2;
        self.checked += 1;
        let Some(first) = keys.iter().position(weak) else {
            self.skipped += 1;
            return None;
        };

        // Every proposal touches a run containing a weak sample. Keep
        // a repeated sample on each flank plus K bases so an edit cannot
        // change the outermost retained word. Those unchanged anchors
        // also preserve the second pass and prevent spurious recovery at
        // a shortened end. Align the start to both the grid and a byte.
        const GUARD: usize = K.div_ceil(SUPPORT) + 1;
        let start = first.saturating_sub(GUARD) / 4 * (4 * SUPPORT);
        // In short reads the margins occupy most of the samples.
        // A reverse search rarely avoids enough lookups to pay for it.
        let end = if keys.len() > 3 * GUARD {
            let final_weak = keys.iter().rposition(weak).unwrap();
            ((final_weak + GUARD) * SUPPORT).min(last) + K
        } else {
            len
        };
        Some(start..end)
    }
}

// A substitution at a singleton-run boundary needs support in up to
// three overlapping windows, fewer only at an end of the read.
#[derive(Clone, Copy, Default)]
struct Boundary {
    pos: usize,
    len: usize,
    keys: [[u64; 3]; SUPPORT],
}

impl Boundary {
    // Require exactly one replacement supported in every window.
    fn propose(&self, seq: &[u8], spectrum: &Lookup<'_>, edits: &mut Vec<(usize, u8)>) {
        let keys = &self.keys[..self.len];
        let mut choices = (1_u8..=3).filter(|&change| {
            keys.iter()
                .all(|q| spectrum.count(q[change as usize - 1]) == 2)
        });
        if let (Some(chosen), None) = (choices.next(), choices.next()) {
            let base =
                encode_base(seq[self.pos]).expect("observed word contains only concrete bases");
            edits.push((self.pos, decode_base(base ^ chosen)));
        }
    }
}

struct RepairProbe {
    pos: usize,
    window: usize,
    keys: [u64; 3],
}

#[derive(Default)]
pub(super) struct Corrector {
    words: Vec<Word>,
    edits: Vec<(usize, u8)>,
    original: Vec<u8>,
    queries: Vec<u64>,
    prefetched: Vec<u8>,
    probes: Vec<RepairProbe>,
}

impl Corrector {
    const LOOKUP_BLOCK: usize = 256;

    /// Gather only the first pass over original reads. Substitution
    /// candidates and edited reads must still query their own keys.
    pub(super) fn prefetch(&mut self, batch: &super::Stored, spectrum: &Spectrum) {
        debug_assert!(self.prefetched.is_empty());
        if !matches!(spectrum, Spectrum::Paged(_)) {
            return;
        }
        batch.visit(|seq, _| {
            if seq.len() > K {
                windows::<K>(seq, |_, f, r| {
                    let ordinal = self.queries.len();
                    self.queries.push((f.min(r) << 16) | ordinal as u64);
                    if ordinal == u16::MAX as usize {
                        spectrum.lookup_batch(&mut self.queries, &mut self.prefetched);
                        self.queries.clear();
                    }
                });
            }
        });
        spectrum.lookup_batch(&mut self.queries, &mut self.prefetched);
        self.queries.clear();
        self.prefetched.reverse();
    }

    // Give independent home slots time to arrive before following collision
    // chains. Keep the K-1 bases of context at each block boundary.
    fn resident_words(dest: &mut [Word], seq: &[u8], spectrum: &Lookup<'_>) {
        // Zero denotes a gap, and one and two are real counts.
        // Mark only the new or changed words for the second loop.
        const PENDING: u8 = u8::MAX;
        for (block, words) in dest.chunks_mut(Self::LOOKUP_BLOCK).enumerate() {
            let start = block * Self::LOOKUP_BLOCK;
            windows::<K>(&seq[start..start + words.len() + K - 1], |i, f, r| {
                if words[i].count != 0 && words[i].strands == [f, r] {
                    return;
                }
                spectrum.prefetch(f.min(r));
                words[i] = Word {
                    strands: [f, r],
                    count: PENDING,
                };
            });
            // Unvisited windows still have the zero gap marker.
            for word in words {
                if word.count == PENDING {
                    let [f, r] = word.strands;
                    word.count = spectrum.count(f.min(r)).max(1);
                }
            }
        }
    }

    fn proposals(
        &mut self,
        seq: &[u8],
        spectrum: &Lookup<'_>,
        changed: Option<std::ops::Range<usize>>,
    ) {
        self.edits.clear();
        let n = seq.len() + 1 - K;
        if let Some(changed) = changed {
            // A substitution cannot move a gap. Only windows intersecting
            // the changed interval can need another lookup. Keep the entire
            // boundary scan below, including unresolved conflicting edits.
            let start = changed.start.saturating_sub(K - 1);
            let end = seq.len().min(changed.end.saturating_add(K - 1));
            let seq = &seq[start..end];
            let words = &mut self.words[start..end - (K - 1)];
            if spectrum.prefetch_tables {
                Self::resident_words(words, seq, spectrum);
            } else {
                windows::<K>(seq, |i, f, r| {
                    let word = &mut words[i];
                    if word.strands != [f, r] {
                        *word = Word {
                            strands: [f, r],
                            count: spectrum.count(f.min(r)).max(1),
                        };
                    }
                });
            }
        } else {
            self.words.clear();
            self.words.resize(n, Word::default());
            if spectrum.prefetch_tables {
                Self::resident_words(&mut self.words, seq, spectrum);
            } else {
                windows::<K>(seq, |i, f, r| {
                    self.words[i] = Word {
                        strands: [f, r],
                        count: self
                            .prefetched
                            .pop()
                            .unwrap_or_else(|| spectrum.count(f.min(r)))
                            .max(1),
                    };
                });
            }
        }
        self.boundaries(seq, spectrum);
    }

    // A packed read contains no gaps. Fill every slot in the first
    // lookup block without clearing the scratch space or scanning the
    // decoded bases again. Any edit still uses the decoded sequence.
    fn packed_proposals(&mut self, seq: &[u8], data: &[u8], spectrum: &Lookup<'_>) {
        self.edits.clear();
        self.words.resize(seq.len() + 1 - K, Word::default());
        let mut dest = self.words.iter_mut();
        packed_windows::<K>(data, seq.len(), |[f, r]| {
            spectrum.prefetch(f.min(r));
            dest.next().unwrap().strands = [f, r];
        });
        debug_assert!(dest.next().is_none());
        let mut seen = 0;
        for word in &mut self.words {
            let [f, r] = word.strands;
            word.count = spectrum.count(f.min(r)).max(1);
            seen |= word.count;
        }
        // Only a mixture of singleton and repeated words has boundaries.
        if seen == 3 {
            self.boundaries(seq, spectrum);
        }
    }

    fn boundaries(&mut self, seq: &[u8], spectrum: &Lookup<'_>) {
        let n = self.words.len();
        // Let the preceding lookups reach the cache before reading
        // them. Preserve both the encounter order and conflicting
        // proposals, including two flanks targeting the same position.
        let mut batch = [Boundary::default(); 4];
        let mut used = 0;
        for i in 1..n {
            let (pos, start, end) = match (self.words[i - 1].count, self.words[i].count) {
                (2, 1) => (i + K - 1, i, n.min(i + SUPPORT)),
                (1, 2) => (i - 1, i.saturating_sub(SUPPORT), i),
                _ => continue,
            };
            let affected = &self.words[start..end];
            if affected.iter().any(|word| word.count != 1) {
                continue;
            }
            let probe = &mut batch[used];
            probe.pos = pos;
            probe.len = affected.len();
            for (j, word) in affected.iter().enumerate() {
                probe.keys[j] = word.alternatives(spectrum, pos - start - j);
            }
            used += 1;
            if used == batch.len() {
                for row in &batch {
                    row.propose(seq, spectrum, &mut self.edits);
                }
                used = 0;
            }
        }
        for row in &batch[..used] {
            row.propose(seq, spectrum, &mut self.edits);
        }
    }

    /// Two individually supported repairs can imply an unsupported
    /// combination. Check every word, including those spanning both edits.
    fn joint_support(&self, spectrum: &Lookup<'_>, edits: [(usize, u8); 2]) -> bool {
        edits[0].0 != edits[1].0
            && self.words.iter().enumerate().all(|(i, w)| {
                let mut strands = w.strands;
                for (pos, change) in edits {
                    if (i..i + K).contains(&pos) {
                        strands = substitute(strands, pos - i, change);
                    }
                }
                let [f, r] = strands;
                spectrum.count(f.min(r)) == 2
            })
    }

    /// Two substitutions can affect at most 2*K words. Only a read
    /// shorter than 3*K can lose all of its anchors this way.
    fn recover_anchor(&mut self, seq: &[u8], spectrum: &Lookup<'_>) {
        const RUN: usize = 8;
        let n = self.words.len();
        if n < RUN || seq.len() >= 3 * K || !self.words.iter().all(|w| w.count == 1) {
            return;
        }

        // Only windows containing the changed base can support it. Within
        // that interval every run of eight hits contains a sampled window.
        // Start a fresh stride at each position to avoid probing partial
        // intervals, and overlap the independent table lookups.
        self.probes.clear();
        for pos in RUN - 1..=seq.len() - RUN {
            let start = (pos + 1).saturating_sub(K);
            let end = n.min(pos + 1);
            for window in (start + RUN - 1..end).step_by(RUN) {
                let keys = self.words[window].alternatives(spectrum, pos - window);
                self.probes.push(RepairProbe { pos, window, keys });
            }
        }

        let mut edits = [(0, 0); 2];
        let mut count = 0;
        for &RepairProbe { pos, window, keys } in &self.probes {
            for (change, key) in (1..=3).zip(keys) {
                if spectrum.count(key) != 2 {
                    continue;
                }
                let start = (pos + 1).saturating_sub(K);
                let end = n.min(pos + 1);
                let hit = |j: usize| self.words[j].restored(spectrum, pos - j, change);
                let before = (start..window).rev().take_while(|&j| hit(j)).count();
                let after = (window + 1..end).take_while(|&j| hit(j)).count();
                let edit = (pos, change);
                if before + 1 + after < RUN || edits[..count].contains(&edit) {
                    continue;
                }
                if count == edits.len() {
                    return;
                }
                edits[count] = edit;
                count += 1;
            }
        }
        if count == 2 && !self.joint_support(spectrum, edits) {
            return;
        }
        for &(pos, change) in &edits[..count] {
            let base = encode_base(seq[pos]).expect("singleton words have concrete bases");
            self.edits.push((pos, decode_base(base ^ change)));
        }
    }

    fn resolve(&mut self, seq: &mut [u8]) -> std::ops::Range<usize> {
        let mut changed = seq.len()..0;
        self.edits.sort_unstable();
        self.edits.dedup();
        for (i, &(pos, base)) in self.edits.iter().enumerate() {
            if (i > 0 && self.edits[i - 1].0 == pos)
                || (i + 1 < self.edits.len() && self.edits[i + 1].0 == pos)
            {
                continue;
            }
            seq[pos] = base;
            changed.start = changed.start.min(pos);
            changed.end = pos + 1;
        }
        changed
    }

    #[cfg(test)]
    pub fn apply(&mut self, seq: &mut [u8], spectrum: &Lookup<'_>) -> usize {
        self.apply_stored(seq, spectrum, None)
    }

    pub(super) fn apply_checked(
        &mut self,
        seq: &mut [u8],
        spectrum: &Lookup<'_>,
        packed: Option<&[u8]>,
        check: &mut SupportCheck,
    ) -> usize {
        let Some(bytes) = packed else {
            return self.apply_stored(seq, spectrum, None);
        };
        let Some(range) = check.correction_range(bytes, seq.len(), spectrum) else {
            return 0;
        };
        let data = &bytes[range.start / 4..range.end.div_ceil(4)];
        self.apply_stored(&mut seq[range], spectrum, Some(data))
    }

    fn apply_stored(
        &mut self,
        seq: &mut [u8],
        spectrum: &Lookup<'_>,
        packed: Option<&[u8]>,
    ) -> usize {
        if seq.len() <= K {
            return 0;
        }
        if let Some(data) =
            packed.filter(|_| spectrum.prefetch_tables && seq.len() < Self::LOOKUP_BLOCK + K)
        {
            self.packed_proposals(seq, data, spectrum);
        } else {
            self.proposals(seq, spectrum, None);
        }
        if self.edits.is_empty() {
            self.recover_anchor(seq, spectrum);
        }
        if self.edits.is_empty() {
            return 0;
        }
        self.original.clear();
        self.original.extend_from_slice(seq);
        let changed = self.resolve(seq);
        if changed.is_empty() {
            return 0;
        }
        // One correction can expose a second weak boundary, particularly
        // near a read end. Revisit once and count only net changes.
        self.proposals(seq, spectrum, Some(changed));
        self.resolve(seq);
        self.original
            .iter()
            .zip(seq.iter())
            .filter(|(a, b)| a != b)
            .count()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mintx_io::Record;

    fn read(mut state: u64) -> Vec<u8> {
        (0..75)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                decode_base((state >> 62) as u8)
            })
            .collect()
    }

    fn fragment(seq: Vec<u8>) -> Fragment {
        Fragment {
            left: Record {
                id: String::new(),
                seq,
                qual: None,
            },
            right: None,
        }
    }

    fn observed_spectrum(reads: &[&[u8]]) -> Spectrum {
        let mut counter = Counter::new();
        for read in reads {
            counter.observe(read);
        }
        counter.finish()
    }

    fn alternative(b: u8, delta: u8) -> u8 {
        decode_base(encode_base(b).unwrap() ^ delta)
    }

    fn assert_proposals_eq(worker: &Corrector, reference: &Corrector) {
        assert_eq!(worker.edits, reference.edits);
        assert_eq!(worker.words.len(), reference.words.len());
        for (word, expected) in worker.words.iter().zip(&reference.words) {
            assert_eq!(word.strands, expected.strands);
            assert_eq!(word.count, expected.count);
        }
    }

    #[test]
    fn packed_windows_preserve_both_strands_through_partial_bytes() {
        fn check<const N: usize>() {
            let seq: Vec<_> = (0..9).flat_map(read).collect();
            for len in (0..=Corrector::LOOKUP_BLOCK + K).chain([seq.len()]) {
                let mut bytes: Vec<_> = seq[..len]
                    .chunks(4)
                    .map(|chunk| {
                        chunk.iter().enumerate().fold(0, |x, (i, &base)| {
                            x | (encode_base(base).unwrap() << (2 * i))
                        })
                    })
                    .collect();
                if !len.is_multiple_of(4) {
                    *bytes.last_mut().unwrap() |= u8::MAX << (2 * (len % 4));
                }
                let mut expected = Vec::new();
                windows::<N>(&seq[..len], |_, f, r| expected.push([f, r]));
                let mut found = Vec::new();
                packed_windows::<N>(&bytes, len, |key| found.push(key));
                assert_eq!(found, expected, "k={N} len={len}");
                if N == K && len >= K {
                    let last = len - K;
                    let mut samples = Vec::new();
                    sample_keys(&bytes, last, |key| samples.push(key));
                    let direct = (0..last)
                        .step_by(SUPPORT)
                        .chain(std::iter::once(last))
                        .map(|i| expected[i][0].min(expected[i][1]))
                        .collect::<Vec<_>>();
                    assert_eq!(samples, direct, "sample length {len}");
                }
            }
        }
        check::<K>();
        check::<10>(); // forward-only polishing
        check::<1>();
        check::<29>(); // largest word with room for three extra bases
    }

    #[test]
    fn sampled_support_covers_full_runs_and_both_truncated_ends() {
        // Realize every repeated/singleton pattern for two to nine words
        // by adding exactly one extra copy of each selected word.
        let mut counter = Counter::new();
        let mut examples = Vec::new();
        for n in 2..=9 {
            for mask in 0..1usize << n {
                let seq = read((1 << n) + mask as u64)[..K - 1 + n].to_vec();
                counter.observe(&seq);
                for (i, word) in seq.windows(K).enumerate() {
                    if mask & (1 << i) != 0 {
                        counter.observe(word);
                    }
                }
                examples.push((seq, mask));
            }
        }
        let spectrum = counter.finish();
        let mut lookup = spectrum.lookup();
        lookup.prefetch_tables = true;
        let mut worker = Corrector::default();
        for (seq, mask) in examples {
            let last = seq.len() - K;
            let mut stored = super::super::Stored::default();
            stored.push(&seq, true);
            stored.visit_with_packed(|bases, _, data| {
                let mut check = SupportCheck::default();
                let skipped = check
                    .correction_range(data.unwrap(), bases.len(), &lookup)
                    .is_none();
                let repeated = |i: usize| mask & (1 << i) != 0;
                let expected = repeated(last) && (0..last).step_by(3).all(repeated);
                assert_eq!(skipped, expected, "last={last}, mask={mask:b}");
                if skipped {
                    assert!(repeated(0) && repeated(last));
                    assert!((0..=last).all(|i| (i..=(i + 2).min(last)).any(repeated)));
                    assert_eq!(worker.apply(bases, &lookup), 0);
                    assert_eq!(bases, seq);
                }
            });
        }
    }

    #[test]
    fn trimming_supported_flanks_preserves_both_correction_passes() {
        let source: Vec<_> = (51..55).flat_map(read).collect();
        let spectrum = observed_spectrum(&[&source, &source]);
        let scalar = spectrum.lookup();
        let mut resident = spectrum.lookup();
        resident.prefetch_tables = true;
        let mut worker = Corrector::default();
        let mut reference = Corrector::default();
        let mut clipped = [false; 4];
        for len in [
            37,
            75,
            88,
            89,
            91,
            101,
            150,
            151,
            Corrector::LOOKUP_BLOCK + K - 1,
        ] {
            for i in 0..len {
                let mut seq = source[..len].to_vec();
                seq[i] = alternative(seq[i], 1);
                // Nearby errors can hide a boundary in the first pass.
                if i % 3 == 0 && i + K < len {
                    seq[i + K] = alternative(seq[i + K], 2);
                }
                let mut expected = seq.clone();
                let edits = reference.apply(&mut expected, &scalar);
                let mut batch = super::super::Stored::default();
                batch.push(&seq, true);
                batch.visit_with_packed(|bases, _, packed| {
                    let range = SupportCheck::default()
                        .correction_range(packed.unwrap(), len, &resident)
                        .unwrap();
                    assert!(range.start.is_multiple_of(4 * SUPPORT));
                    let actual = worker.apply_checked(
                        bases,
                        &resident,
                        packed,
                        &mut SupportCheck::default(),
                    );
                    assert_eq!(actual, edits, "len={len}, pos={i}");
                    assert_eq!(bases, expected, "len={len}, pos={i}");
                    if edits > 0 {
                        let sides = usize::from(range.start > 0) + 2 * usize::from(range.end < len);
                        clipped[sides] = true;
                    }
                });
            }
        }
        assert_eq!(clipped, [true; 4]);
    }

    #[test]
    fn support_checks_respect_storage_block_and_batch_limits() {
        let seq = read(71).repeat(4);
        let rare = read(92);
        let spectrum = observed_spectrum(&[&seq, &seq, &rare]);
        let mut lookup = spectrum.lookup();
        let skip = |check: &mut SupportCheck, seq: &[u8], spectrum: &Lookup<'_>| {
            let mut batch = super::super::Stored::default();
            batch.push(seq, true);
            let mut skipped = false;
            batch.visit_with_packed(|_, _, data| {
                skipped = check
                    .correction_range(data.unwrap(), seq.len(), spectrum)
                    .is_none();
            });
            skipped
        };
        let mut check = SupportCheck::default();
        assert!(!skip(&mut check, &seq[..75], &lookup));
        lookup.prefetch_tables = true;
        for len in K..=Corrector::LOOKUP_BLOCK + K {
            let supported = len > K && len < Corrector::LOOKUP_BLOCK + K;
            assert_eq!(skip(&mut check, &seq[..len], &lookup), supported);
        }
        let mut sparse = SupportCheck::default();
        for _ in 0..32 {
            assert!(!skip(&mut sparse, &rare, &lookup));
        }
        assert!(!skip(&mut sparse, &seq[..75], &lookup));
        assert!(skip(&mut SupportCheck::default(), &seq[..75], &lookup));
    }

    #[test]
    fn resident_blocks_match_scalar_windows_across_gaps_and_partial_tails() {
        let block = Corrector::LOOKUP_BLOCK;
        let mut seq: Vec<_> = (0..32).flat_map(read).collect();
        let mut counter = Counter::new();
        // Include absent, singleton and repeated words in every full block.
        windows::<K>(&seq, |i, f, r| {
            for _ in 0..(i / 11) % 3 {
                counter.add(f.min(r));
            }
        });
        let spectrum = counter.finish();
        let scalar = spectrum.lookup();
        assert!(!scalar.prefetch_tables);
        let mut hinted = spectrum.lookup();
        hinted.prefetch_tables = true;
        let mut reference = Corrector::default();
        let mut worker = Corrector::default();
        for gaps in [false, true] {
            if gaps {
                seq[0] = b'N';
                seq[block - 1] = b'?';
                seq[block + K - 2] = b'N';
                seq[2 * block..3 * block].fill(b'N');
            }
            for n in [
                4 * block + 7,
                2,
                17,
                82,
                132,
                block - 1,
                block,
                block + 1,
                2 * block + 3,
            ] {
                let bases = &seq[..n + K - 1];
                reference.proposals(bases, &scalar, None);
                worker.proposals(bases, &hinted, None);
                assert_eq!(worker.words.len(), n);
                assert_proposals_eq(&worker, &reference);
            }
        }
    }

    #[test]
    fn reused_resident_worker_matches_fresh_scalar_edits() {
        let source = read(2268);
        let mut damaged = source.clone();
        for i in [1, 10] {
            damaged[i] = alternative(damaged[i], 1);
        }
        let mut rival = source.clone();
        rival[35] = alternative(source[35], 2);
        let mut tied = source.clone();
        tied[35] = alternative(source[35], 1);
        let spectrum = observed_spectrum(&[&source, &source, &damaged, &rival, &rival, &tied]);
        let scalar = spectrum.lookup();
        let mut resident = spectrum.lookup();
        resident.prefetch_tables = true;
        let mut worker = Corrector::default();
        let mut packed_worker = Corrector::default();
        let mut check = |seq: &[u8]| {
            let mut expected = seq.to_vec();
            let mut fresh = Corrector::default();
            let edits = fresh.apply(&mut expected, &scalar);
            let mut actual = seq.to_vec();
            assert_eq!(worker.apply(&mut actual, &resident), edits);
            assert_eq!(actual, expected);
            let mut batch = super::super::Stored::default();
            batch.push(seq, true);
            batch.visit_with_packed(|bases, _, packed| {
                assert_eq!(packed_worker.apply_stored(bases, &resident, packed), edits);
                assert_eq!(bases, expected);
                if seq.len() > K {
                    assert_proposals_eq(&packed_worker, &fresh);
                }
            });
            if seq.len() > K {
                assert_proposals_eq(&worker, &fresh);
            }
            edits
        };

        let mut long = source.repeat(900);
        let block = Corrector::LOOKUP_BLOCK;
        long[block..2 * block].fill(0xff);
        long[2 * block + K - 1] = b'N';
        long[3 * block - 1] = b'?';
        long[4 * block..5 * block].fill(b'a');
        long[5 * block..6 * block].fill(b'u');
        long[u16::MAX as usize] = 0;
        for n in [
            long.len(),
            0,
            K,
            K + 1,
            block + K,
            K - 1,
            block + K - 2,
            block + K - 1,
        ] {
            check(&long[..n]);
        }
        let concrete = source.repeat(4);
        for len in K..=block + K {
            check(&concrete[..len]);
        }
        assert_eq!(check(&damaged), 2);
        assert_eq!(check(&tied), 0);
        check(&long);
    }

    #[test]
    fn noise_gate_requires_enough_repeated_contexts_and_disagreements() {
        let mut fragments = Vec::new();
        for n in 0..3000 {
            let seq = read(n);
            fragments.push(fragment(seq.clone()));
            fragments.push(fragment(seq));
        }
        let clean = Sample::measure(&fragments);
        assert!(clean.centers >= 10_000 && !clean.noisy());
        for f in fragments.iter_mut().step_by(2) {
            let b = &mut f.left.seq[37];
            *b = alternative(*b, 1);
        }
        assert!(!Sample::measure(&fragments[..100]).noisy());
        let noisy = Sample::measure(&fragments);
        assert!(noisy.noisy());
        for f in &mut fragments {
            f.left.reverse_complement_in_place();
        }
        let reversed = Sample::measure(&fragments);
        assert_eq!(noisy.centers, reversed.centers);
        assert_eq!(noisy.discordant, reversed.discordant);
    }

    #[test]
    fn moderate_noise_needs_more_evidence_than_a_few_excess_mismatches() {
        let sample = |centers, discordant| Sample {
            fragments: 8192,
            centers,
            discordant,
        };
        assert!(!sample(9_999, 70).noisy());
        assert!(!sample(10_000, 19).noisy());
        assert!(sample(10_000, 20).noisy());
        assert!(!sample(100_000, 130).noisy());
        assert!(sample(100_000, 131).noisy());
        assert!(sample(100_000, 150).noisy());
        assert!(!sample(100_000, 90).noisy());
    }

    #[test]
    fn only_moderate_disagreement_extends_an_informative_prefix() {
        let sample = |centers, discordant| Sample {
            fragments: 8192,
            centers,
            discordant,
        };
        assert!(!sample(9_999, 0).settled());
        assert!(sample(10_000, 9).settled());
        assert!(!sample(10_000, 10).settled());
        assert!(!sample(10_000, 29).settled());
        assert!(sample(10_000, 30).settled());
        assert!(sample(100_000, 150).settled());
        // A read/base limit can end sampling before the larger target.
        let capped = sample(50_000, 100);
        assert!(!capped.settled());
        assert!(capped.noisy());
    }

    #[test]
    fn a_singleton_at_either_end_or_interior_has_one_strand_invariant_edit() {
        let seq = read(818);
        for p in [0, 1, 18, 22, 49, 73, 74] {
            let mut error = seq.clone();
            error[p] = alternative(seq[p], 1);
            let spectrum = observed_spectrum(&[&seq, &seq, &error]);
            let spectrum = spectrum.lookup();
            let mut worker = Corrector::default();
            for reverse in [false, true] {
                let mut f = fragment(error.clone());
                if reverse {
                    f.left.reverse_complement_in_place();
                }
                assert_eq!(worker.apply(&mut f.left.seq, &spectrum), 1, "{p}");
                if reverse {
                    f.left.reverse_complement_in_place();
                }
                assert_eq!(f.left.seq, seq);
            }
        }
    }

    #[test]
    fn graph_replay_uses_the_corrected_bases_and_the_clipped_origin() {
        use crate::graph::Prepared;
        use crate::input::Stored;

        let seq = read(818);
        let mut error = seq.clone();
        error[22] = alternative(error[22], 1);
        let left = [b"TTTTTTTTTTTTT".as_slice(), &seq].concat();
        let right = [seq.as_slice(), b"AAAAAAAAAAAAA"].concat();
        let mut gap = read(501);
        gap[31] = b'N';
        let spectrum =
            observed_spectrum(&[&seq, &seq, &error, &left, &left, &right, &right, &gap, &gap]);
        let mut batch = Stored::default();
        batch.push(&error, false);
        batch.push(&left, true);
        batch.push(&right, false);
        batch.push(&gap, true);
        let k = 25;
        let (actual, counts) = batch.prepare(
            &mut Corrector::default(),
            &spectrum.lookup(),
            k,
            Prepared::default(),
            true,
        );
        assert_eq!((counts.corrected_reads, counts.corrected_bases), (1, 1));
        let mut expected = Prepared::default();
        expected.push(&seq, k, false);
        expected.push(&left[10..], k, true);
        expected.push(&right[..seq.len() + 3], k, false);
        expected.push(&gap, k, true);
        assert_eq!(actual, expected);
    }

    #[test]
    fn correcting_an_inner_base_exposes_a_second_error_near_the_read_end() {
        let seq = read(2268);
        let mut error = seq.clone();
        for i in [1, 10] {
            error[i] = alternative(seq[i], 1);
        }
        let spectrum = observed_spectrum(&[&seq, &seq, &error]);
        let mut spectrum = spectrum.lookup();
        let mut hinted = error.clone();
        let mut worker = Corrector::default();
        assert_eq!(worker.apply(&mut error, &spectrum), 2);
        assert_eq!(error, seq);
        spectrum.prefetch_tables = true;
        assert_eq!(worker.apply(&mut hinted, &spectrum), 2);
        assert_eq!(hinted, error);
    }

    #[test]
    fn full_and_partial_boundary_batches_preserve_proposals_and_gaps() {
        // Seed 0 steps directly to seed 1 and would introduce repeated windows.
        let mut original: Vec<_> = (11..17).flat_map(read).collect();
        original[150] = b'N';
        original[270] = b'N';
        let mut damaged = original.clone();
        let mut expected = Vec::new();
        // Terminal edits have one supporting flank. Interior edits
        // have two, and can straddle a batch boundary.
        for (j, i) in [0, 30, 60, 110, 190, 230, 310, 370, 449]
            .into_iter()
            .enumerate()
        {
            damaged[i] = alternative(original[i], 1);
            expected.push((i, original[i]));
            if i != 0 && i + 1 != original.len() {
                expected.push((i, original[i]));
            }
            let spectrum = observed_spectrum(&[&original, &original, &damaged]);
            let mut lookup = spectrum.lookup();
            for prefetch in [false, true] {
                lookup.prefetch_tables = prefetch;
                let mut worker = Corrector::default();
                worker.proposals(&damaged, &lookup, None);
                assert_eq!(worker.edits, expected);
                let mut actual = damaged.clone();
                assert_eq!(worker.apply(&mut actual, &lookup), j + 1);
                assert_eq!(actual, original);
                let mut fresh = Corrector::default();
                fresh.proposals(&original, &lookup, None);
                assert_proposals_eq(&worker, &fresh);
            }
        }
    }

    #[test]
    fn revisiting_edits_matches_a_fresh_scan_with_gaps_and_novel_words() {
        let mut original = read(203);
        original[35] = b'N';
        let spectrum = observed_spectrum(&[&original, &original]);
        let lookup = spectrum.lookup();
        let mut worker = Corrector::default();
        for positions in [&[0, 1][..], &[34, 36], &[55, 74]] {
            let mut changed = original.clone();
            for &i in positions {
                changed[i] = alternative(changed[i], 2);
            }
            worker.proposals(&original, &lookup, None);
            worker.proposals(&changed, &lookup, Some(positions[0]..positions[1] + 1));
            let mut fresh = Corrector::default();
            fresh.proposals(&changed, &lookup, None);
            assert_proposals_eq(&worker, &fresh);
            for count in 0..=2 {
                assert!(worker.words.iter().any(|w| w.count == count));
            }
        }
    }

    #[cfg(any(target_os = "linux", target_os = "macos"))]
    #[test]
    fn batched_counts_keep_read_order_and_requery_edited_windows() -> anyhow::Result<()> {
        use crate::scratch::Runs;
        let tmp = tempfile::tempdir()?;
        let dir = Some(tmp.path());
        let mut runs = Runs::new(dir)?;
        let mut counter = Counter::new();
        let mut stored = super::super::Stored::default();
        let mut expected = Vec::new();
        // More than 65,536 queries, with ambiguous and skipped windows.
        for i in 0..1300 {
            let seq = read(2268 + i);
            counter.observe(&seq);
            counter.observe(&seq);
            stored.push(&seq, true);
            expected.push(seq);
        }
        let seq = read(2268);
        let mut error = seq.clone();
        for i in [1, 10] {
            error[i] = alternative(seq[i], 1);
        }
        counter.observe(&error);
        stored.push(&error, true);
        expected.push(seq);
        for seq in [vec![b'A'; K], vec![b'N'; K + 7], read(9000)] {
            stored.push(&seq, true);
            expected.push(seq);
        }
        counter.spill(&mut runs)?;
        let spectrum = Spectrum::merge(runs, dir, "1B".parse().unwrap())?;
        assert!(matches!(spectrum, Spectrum::Paged(_)));
        let mut worker = Corrector::default();
        worker.prefetch(&stored, &spectrum);
        assert!(worker.prefetched.len() > 65536);
        let lookup = spectrum.lookup();
        let mut reads = expected.iter();
        let mut edits = 0;
        stored.visit(|seq, _| {
            edits += worker.apply(seq, &lookup);
            assert_eq!(seq, reads.next().unwrap());
        });
        assert!(reads.next().is_none() && worker.prefetched.is_empty());
        assert_eq!(edits, 2);
        spectrum.check()
    }

    #[test]
    fn short_reads_can_recover_without_any_intact_word_in_either_orientation() {
        for (length, positions) in [
            (35, &[17][..]),
            (40, &[4, 22]), // Only the second repair has eight words initially.
            (40, &[12, 27]),
            (50, &[17, 34]),
        ] {
            let seq = &read(136)[..length];
            let mut error = seq.to_vec();
            for &i in positions {
                error[i] = alternative(seq[i], 1);
            }
            let spectrum = observed_spectrum(&[seq, seq, &error]);
            let spectrum = spectrum.lookup();
            windows::<K>(&error, |_, f, r| assert_eq!(spectrum.count(f.min(r)), 1));
            for reverse in [false, true] {
                let mut record = fragment(error.clone()).left;
                if reverse {
                    record.reverse_complement_in_place();
                }
                let count = Corrector::default().apply(&mut record.seq, &spectrum);
                if reverse {
                    record.reverse_complement_in_place();
                }
                assert_eq!(count, positions.len());
                assert_eq!(record.seq, seq);
            }
        }
    }

    #[test]
    fn anchor_probes_cover_every_run_phase_and_both_edges_of_the_edit_interval() {
        let mut counter = Counter::new();
        let mut cases = Vec::new();
        // The changed position must be in every supporting word. Exercise
        // each end of that intersection for every start, including a run
        // one word short and a run long enough to hit multiple probes.
        for len in K + 7..3 * K {
            for run in [7, 8, 16] {
                let width = K - 1 + run;
                for start in 0..(len + 1).saturating_sub(width) {
                    for pos in [start + run - 1, start + K - 1] {
                        let mut seq = read(cases.len() as u64 + 305)[..len].to_vec();
                        let support = &seq[start..start + width];
                        counter.observe(support);
                        counter.observe(support);
                        let base = seq[pos];
                        seq[pos] = alternative(base, 1 + (cases.len() % 3) as u8);
                        counter.observe(&seq);
                        cases.push((seq, run, pos, base));
                    }
                }
            }
        }
        let spectrum = counter.finish();
        let mut lookup = spectrum.lookup();
        let mut worker = Corrector::default();
        for (seq, run, pos, base) in cases {
            for prefetch in [false, true] {
                lookup.prefetch_tables = prefetch;
                worker.proposals(&seq, &lookup, None);
                assert!(worker.words.iter().all(|word| word.count == 1));
                worker.recover_anchor(&seq, &lookup);
                if run < 8 {
                    assert!(worker.edits.is_empty());
                } else {
                    assert_eq!(worker.edits, [(pos, base)]);
                }
            }
        }
    }

    #[test]
    fn unanchored_short_reads_need_an_unambiguous_and_continuous_repair() {
        let unchanged = |observed: &[u8], support: &[&[u8]]| {
            let mut counter = Counter::new();
            for seq in support {
                counter.observe(seq);
                counter.observe(seq);
            }
            counter.observe(observed);
            let spectrum = counter.finish();
            let spectrum = spectrum.lookup();
            let mut result = observed.to_vec();
            assert_eq!(Corrector::default().apply(&mut result, &spectrum), 0);
            assert_eq!(result, observed);
        };
        let seq = &read(137)[..40];
        let mut error = seq.to_vec();
        for i in [12, 27] {
            error[i] = alternative(seq[i], 1);
        }
        // Either flank alone looks repairable, but the four words
        // containing both substitutions are absent from the spectrum.
        unchanged(&error, &[&seq[..27], &seq[13..]]);

        let seq = &seq[..35];
        let mut error = seq.to_vec();
        error[17] = alternative(seq[17], 1);
        unchanged(&error, &[&seq[..K + 6]]); // Only seven repeated words.
        let mut rival = seq.to_vec();
        rival[17] = alternative(seq[17], 2);
        unchanged(&error, &[seq, &rival]);
        error[17] = b'N';
        unchanged(&error, &[seq]);
    }

    #[test]
    fn ambiguity_conflicting_alternatives_and_repeated_alleles_are_preserved() {
        let seq = read(76);
        for mode in 0..3 {
            let mut error = seq.clone();
            error[35] = if mode == 0 {
                b'N'
            } else {
                alternative(seq[35], 1)
            };
            let mut counter = Counter::new();
            counter.observe(&seq);
            counter.observe(&seq);
            counter.observe(&error);
            if mode == 1 {
                let mut competitor = seq.clone();
                competitor[35] = alternative(seq[35], 2);
                counter.observe(&competitor);
                counter.observe(&competitor);
            } else if mode == 2 {
                counter.observe(&error);
            }
            let spectrum = counter.finish();
            let spectrum = spectrum.lookup();
            let mut observed = error.clone();
            assert_eq!(Corrector::default().apply(&mut observed, &spectrum), 0);
            assert_eq!(observed, error);
        }
    }
}
