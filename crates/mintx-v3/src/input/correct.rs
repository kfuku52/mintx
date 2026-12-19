//! Infer substitution noise independently of FASTQ quality calibration. For
//! noisy libraries, propose corrections at boundaries of singleton runs.
//! Each pass scores all proposals before changing the read. Both use the
//! same spectrum of original observations.

use mintx_kmer::{decode_base, encode_base};

use super::spectrum::{Spectrum, K};
use super::Fragment;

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

    pub(super) fn sufficient(&self) -> bool {
        self.centers >= 10_000
    }

    pub(super) fn noisy(&self) -> bool {
        self.sufficient() && self.discordant * 1000 >= self.centers * 3
    }
}

impl Spectrum {
    pub fn observe(&mut self, seq: &[u8]) {
        windows::<K>(seq, |_, f, r| self.add(f.min(r)));
    }
}

#[derive(Clone, Copy, Default)]
struct Word {
    forward: u64,
    reverse: u64,
    count: u8,
}

#[derive(Default)]
pub(super) struct Corrector {
    words: Vec<Word>,
    edits: Vec<(usize, u8)>,
    original: Vec<u8>,
}

impl Corrector {
    /// Propose a base only when there is a unique replacement supported
    /// by repeated 19-mers across the next three singleton windows (or
    /// through the end of the read). Never substitute an ambiguous base.
    fn propose(&mut self, seq: &[u8], spectrum: &Spectrum, pos: usize, left: usize, right: usize) {
        let affected = &self.words[left..right];
        if affected.iter().any(|w| w.count != 1) {
            return;
        }
        let mut choices = (1_u8..=3).filter(|&change| {
            affected.iter().enumerate().all(|(i, word)| {
                // XOR by the same two bits changes the complementary
                // base on the opposite strand as well.
                let offset = pos - (left + i);
                let f = word.forward ^ (u64::from(change) << (2 * (K - 1 - offset)));
                let r = word.reverse ^ (u64::from(change) << (2 * offset));
                spectrum.count(f.min(r)) == 2
            })
        });
        if let (Some(change), None) = (choices.next(), choices.next()) {
            let base = encode_base(seq[pos]).expect("observed word contains only concrete bases");
            self.edits.push((pos, decode_base(base ^ change)));
        }
    }

    fn proposals(&mut self, seq: &[u8], spectrum: &Spectrum) {
        self.words.clear();
        self.edits.clear();
        let n = seq.len() + 1 - K;
        self.words.resize(n, Word::default());
        windows::<K>(seq, |i, f, r| {
            self.words[i] = Word {
                forward: f,
                reverse: r,
                // A changed read can contain novel windows. Treat them as
                // weak evidence, reserving zero for ambiguous sequence.
                count: spectrum.count(f.min(r)).max(1),
            };
        });
        for i in 1..n {
            match (self.words[i - 1].count, self.words[i].count) {
                (2, 1) => self.propose(seq, spectrum, i + K - 1, i, n.min(i + 3)),
                (1, 2) => self.propose(seq, spectrum, i - 1, i.saturating_sub(3), i),
                _ => {}
            }
        }
    }

    fn resolve(&mut self, seq: &mut [u8]) {
        self.edits.sort_unstable();
        self.edits.dedup();
        for (i, &(pos, base)) in self.edits.iter().enumerate() {
            if (i > 0 && self.edits[i - 1].0 == pos)
                || (i + 1 < self.edits.len() && self.edits[i + 1].0 == pos)
            {
                continue;
            }
            seq[pos] = base;
        }
    }

    pub fn apply(&mut self, seq: &mut [u8], spectrum: &Spectrum) -> usize {
        if seq.len() <= K {
            return 0;
        }
        self.proposals(seq, spectrum);
        if self.edits.is_empty() {
            return 0;
        }
        self.original.clear();
        self.original.extend_from_slice(seq);
        self.resolve(seq);
        // One correction can expose a second weak boundary, particularly
        // near a read end. Revisit once and count only net changes.
        self.proposals(seq, spectrum);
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

    fn alternative(b: u8, delta: u8) -> u8 {
        decode_base(encode_base(b).unwrap() ^ delta)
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
    fn a_singleton_at_either_end_or_interior_has_one_strand_invariant_edit() {
        let seq = read(818);
        for p in [0, 1, 18, 22, 49, 73, 74] {
            let mut error = seq.clone();
            error[p] = alternative(seq[p], 1);
            let mut spectrum = Spectrum::new();
            spectrum.observe(&seq);
            spectrum.observe(&seq);
            spectrum.observe(&error);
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
    fn correcting_an_inner_base_exposes_a_second_error_near_the_read_end() {
        let seq = read(2268);
        let mut error = seq.clone();
        for i in [1, 10] {
            error[i] = alternative(seq[i], 1);
        }
        let mut spectrum = Spectrum::new();
        spectrum.observe(&seq);
        spectrum.observe(&seq);
        spectrum.observe(&error);
        let mut worker = Corrector::default();
        assert_eq!(worker.apply(&mut error, &spectrum), 2);
        assert_eq!(error, seq);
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
            let mut spectrum = Spectrum::new();
            spectrum.observe(&seq);
            spectrum.observe(&seq);
            spectrum.observe(&error);
            if mode == 1 {
                let mut competitor = seq.clone();
                competitor[35] = alternative(seq[35], 2);
                spectrum.observe(&competitor);
                spectrum.observe(&competitor);
            } else if mode == 2 {
                spectrum.observe(&error);
            }
            let mut observed = error.clone();
            assert_eq!(Corrector::default().apply(&mut observed, &spectrum), 0);
            assert_eq!(observed, error);
        }
    }
}
