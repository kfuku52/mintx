//! Correct short runs of nearby errors that individual column votes miss.
//! Reuse a dense, forward-only 10-mer table for one draft at a time.
use super::Aligner;
use crate::input::{packed_windows, Stored};

const K: usize = 10;
const KEYS: usize = 1 << (2 * K);
const MAX_STEPS: usize = 48;
const MAX_SHIFT: usize = 4;
const MAX_READS: usize = 128;

#[derive(Default)]
pub(super) struct Windows {
    reads: Stored,
    bases: usize,
}

impl Windows {
    pub(super) fn add(&mut self, read: &[u8], length: usize) {
        // Bound both many short matches and long, deep piles. No read can
        // be added twice for one draft, even if it has several blocks.
        if self.reads.read_count() < MAX_READS
            && self.bases + read.len() <= length.saturating_mul(48)
        {
            self.bases += read.len();
            self.reads.push(read, true);
        }
    }
}

#[derive(Default, Clone, Copy)]
struct Entry {
    count: u8,
    last_read: u8,
    draft_hits: u8,
}

pub(super) struct Spectrum {
    table: Vec<Entry>,
    // Each forward 10-mer fits in 20 bits.
    touched: Vec<u32>,
    aligner: Aligner,
}

fn keys(read: &[u8], mut visit: impl FnMut(usize, usize)) {
    let (mut key, mut len) = (0, 0);
    for (i, base) in read.iter().enumerate() {
        let bits = match base {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                len = 0;
                key = 0;
                continue;
            }
        };
        key = ((key << 2) | bits) & (KEYS - 1);
        len += 1;
        if len >= K {
            visit(i + 1 - K, key);
        }
    }
}

impl Spectrum {
    pub(super) fn new() -> Self {
        Self {
            table: vec![Entry::default(); KEYS],
            touched: Vec::new(),
            aligner: Aligner::default(),
        }
    }

    pub(super) fn revise(&mut self, seq: Vec<u8>, windows: Windows) -> Vec<u8> {
        if windows.reads.read_count() < 3 || seq.len() < 2 * K {
            return seq;
        }
        let mut used = 0;
        let mut id = 0u8;
        windows.reads.encoded(|read, len, packed, _| {
            id += 1;
            let mut add = |key: usize| {
                let entry = &mut self.table[key];
                // Record only the first visit for clearing. Always write
                // into the spare slot so a repeat needs no separate path.
                if used == self.touched.len() {
                    self.touched.push(0);
                }
                self.touched[used] = key as u32;
                used += usize::from(entry.count == 0);
                entry.count += u8::from(entry.last_read != id);
                entry.last_read = id;
            };
            // The local path model counts only forward words. Reads
            // containing gaps still need the restart logic in keys().
            if packed {
                packed_windows::<K, 1>(read, len, |[forward, _]| add(forward as usize));
            } else {
                keys(read, |_, key| add(key));
            }
        });
        let mut draft = vec![None; seq.len() - K + 1];
        keys(&seq, |i, key| {
            let entry = &mut self.table[key];
            if entry.count >= 2 {
                entry.draft_hits = entry.draft_hits.saturating_add(1);
                draft[i] = Some(key);
            }
        });
        let polished = self.walk(&seq, &draft);
        for &key in &self.touched[..used] {
            self.table[key as usize] = Entry::default();
        }
        polished
    }

    // A repeated word is one observation per read. Require a twofold
    // lead to branch away from the draft and a unique leader thereafter.
    fn successor(&self, key: usize, first_step: bool) -> Option<usize> {
        let first = (key << 2) & (KEYS - 1);
        let (mut winner, mut best, mut second) = (first, 0, 0);
        for (offset, entry) in self.table[first..first + 4].iter().enumerate() {
            let count = entry.count;
            if count > best {
                second = best;
                best = count;
                winner = first + offset;
            } else {
                second = second.max(count);
            }
        }
        (best >= 2 && best > second && (!first_step || best >= second.saturating_mul(2)))
            .then_some(winner)
    }

    fn walk(&mut self, seq: &[u8], draft: &[Option<usize>]) -> Vec<u8> {
        let mut output = Vec::with_capacity(seq.len());
        let (mut copied, mut i) = (0, 0);
        while i + K < draft.len() {
            let start = i;
            i += 1;
            let Some(mut key) = draft[start] else {
                continue;
            };
            if self.table[key].draft_hits != 1 {
                continue;
            }
            let mut path = [0; MAX_STEPS];
            let mut seen = [0; MAX_STEPS];
            for step in 1..=MAX_STEPS {
                let Some(next) = self.successor(key, step == 1) else {
                    break;
                };
                seen[step - 1] = key;
                if (step == 1 && draft[i] == Some(next)) || seen[..step].contains(&next) {
                    break;
                }
                key = next;
                path[step - 1] = b"ACGT"[key & 3];
                if step < K || self.table[key].draft_hits != 1 {
                    continue;
                }
                // Both flanking words must be unique in the draft. Rejoin
                // near the original coordinate without changing either end.
                let lo = (start + step - MAX_SHIFT).max(start + K);
                let hi = (start + step + MAX_SHIFT + 1).min(draft.len());
                if lo >= hi {
                    break;
                }
                let Some(pos) = draft[lo..hi].iter().position(|&v| v == Some(key)) else {
                    continue;
                };
                let end = pos + lo;
                let patch = &path[..step - K];
                if self.aligner.small_patch(&seq[start + K..end], patch) {
                    output.extend_from_slice(&seq[copied..start + K]);
                    output.extend_from_slice(patch);
                    copied = end;
                    i = end;
                }
                break;
            }
        }
        output.extend_from_slice(&seq[copied..]);
        output
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const LEFT: &[u8] = b"ACTAGGTCAATGCGTACTTCAGTT";
    const RIGHT: &[u8] = b"GACTCTCAATAGACGGTAGATACC";

    fn sequence(middle: &[u8]) -> Vec<u8> {
        [LEFT, middle, RIGHT].concat()
    }

    fn votes(reads: &[&[u8]]) -> Windows {
        let mut windows = Windows::default();
        for read in reads {
            windows.add(read, 100);
        }
        windows
    }

    #[test]
    fn repairs_local_indels_and_substitutions_with_exact_flanks() {
        let mut pool = Spectrum::new();
        let read = sequence(b"TA");
        for error in [b"".as_slice(), b"TT", b"TTAA", b"TCAC"] {
            let draft = sequence(error);
            assert_eq!(
                pool.revise(draft.clone(), votes(&[&read, &read, &draft])),
                read
            );
        }
    }

    #[test]
    fn packed_and_verbatim_windows_share_support_without_spanning_gaps() {
        let mut pool = Spectrum::new();
        let draft = sequence(b"C");
        let alt = sequence(b"T");
        let repeated = [alt.as_slice(), b"N", &alt].concat();
        let split = sequence(b"NT");
        assert_eq!(
            pool.revise(draft.clone(), votes(&[&repeated, &alt, &draft])),
            alt
        );
        assert_eq!(
            pool.revise(draft.clone(), votes(&[&repeated, &split, &draft])),
            draft
        );
    }

    #[test]
    fn competing_paths_repeats_and_unobserved_flanks_abstain() {
        let mut pool = Spectrum::new();
        let alt = sequence(b"T");
        let original = sequence(b"C");
        // One record with multiple copies does not outvote another allele.
        let repeat = alt.repeat(4);
        for evidence in [
            votes(&[&alt, &alt]),
            votes(&[&repeat, &original, LEFT]),
            votes(&[&alt, &alt, &original, &original]),
            votes(&[&alt, &alt, &alt, &original, &original]),
            votes(&[LEFT, LEFT, LEFT]),
        ] {
            assert_eq!(pool.revise(original.clone(), evidence), original);
        }
        let twice = original.repeat(2);
        assert_eq!(
            pool.revise(twice.clone(), votes(&[&alt, &alt, &alt])),
            twice
        );
        let exon = sequence(b"GTCACGTCGGTATA");
        assert_eq!(pool.revise(exon.clone(), votes(&[&alt, &alt, &alt])), exon);
        let many_edits = sequence(b"CCCCCCCC");
        let other = sequence(b"TATATATA");
        assert_eq!(
            pool.revise(many_edits.clone(), votes(&[&other, &other, &other])),
            many_edits
        );
    }

    #[test]
    fn counters_are_local_and_bounded() {
        let mut pool = Spectrum::new();
        let alt = sequence(b"T");
        let original = sequence(b"C");
        let mut deep = Windows::default();
        for _ in 0..1000 {
            deep.add(&alt, 1000);
        }
        assert_eq!(deep.reads.read_count(), MAX_READS);
        assert_eq!(pool.revise(original.clone(), deep), alt);
        assert_eq!(
            pool.revise(original.clone(), votes(&[LEFT, LEFT, LEFT])),
            original
        );
        assert!(pool
            .table
            .iter()
            .all(|entry| { entry.count == 0 && entry.last_read == 0 && entry.draft_hits == 0 }));
        let mut too_long = Windows::default();
        too_long.add(&alt.repeat(100), 10);
        assert_eq!(too_long.reads.read_count(), 0);
    }
}
