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
    pub(super) bases: usize,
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
    // Track the most recent read while counting. Once all reads have
    // been counted, two reserved values record draft occurrences.
    visit: u8,
}

impl Entry {
    const UNIQUE: u8 = {
        assert!(MAX_READS < (u8::MAX - 1) as usize);
        u8::MAX - 1
    };

    fn mark_draft(&mut self) {
        // First occurrence replaces a read id. Every subsequent one
        // leaves the repeated marker in place.
        self.visit = Self::UNIQUE + u8::from(self.visit >= Self::UNIQUE);
    }

    fn unique(self) -> bool {
        self.visit == Self::UNIQUE
    }
}

// Every valid key fits in 20 bits, leaving a sentinel for unsupported
// or ambiguous positions.
const ABSENT: u32 = u32::MAX;

pub(super) struct Spectrum {
    table: Vec<Entry>,
    // Each forward 10-mer fits in 20 bits.
    touched: Vec<u32>,
    aligner: Aligner,
}

fn keys(read: &[u8], mut visit: impl FnMut(usize, usize)) {
    let (mut key, mut len) = (0, 0);
    for (i, base) in read.iter().enumerate() {
        let bits = super::ALLELE_INDEX[*base as usize] as usize;
        if bits >= 4 {
            len = 0;
            key = 0;
            continue;
        }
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
        // The table never changes size. Give both scans its fixed extent.
        let table = self.table.first_chunk_mut::<KEYS>().unwrap();
        let mut used = 0usize;
        let mut id = 0u8;
        windows.reads.encoded(|read, len, packed, _| {
            id += 1;
            // At most one new key per base. Reserve a scratch slot when
            // all keys are present so a repeat can write unconditionally.
            let needed = used.saturating_add(len).min(KEYS + 1);
            if self.touched.len() < needed {
                self.touched.resize(needed, 0);
            }
            let mut add = |key: usize| {
                let entry = &mut table[key];
                if entry.visit != id {
                    self.touched[used] = key as u32;
                    used += usize::from(entry.count == 0);
                    entry.count += 1;
                    entry.visit = id;
                }
            };
            // The local path model counts only forward words. Reads
            // containing gaps still need the restart logic in keys().
            if packed {
                packed_windows::<K, 1>(read, len, |[forward, _]| add(forward as usize));
            } else {
                keys(read, |_, key| add(key));
            }
        });
        let mut draft = vec![ABSENT; seq.len() - K + 1];
        keys(&seq, |i, key| {
            let entry = &mut table[key];
            if entry.count >= 2 {
                entry.mark_draft();
                draft[i] = key as u32;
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

    fn departure(&self, key: usize, next: u32) -> Option<usize> {
        // A departure needs twice the support of every alternative,
        // including the next word in the draft when present.
        if next != ABSENT {
            let threshold = self.table[next as usize].count.saturating_mul(2);
            let first = (key << 2) & (KEYS - 1);
            if self.table[first..first + 4]
                .iter()
                .all(|e| e.count < threshold)
            {
                return None;
            }
        }
        let head = self.successor(key, true)?;
        (head != key && head as u32 != next).then_some(head)
    }

    fn walk(&mut self, seq: &[u8], draft: &[u32]) -> Vec<u8> {
        let mut output = Vec::with_capacity(seq.len());
        let (mut copied, mut i) = (0, 0);
        while i + K < draft.len() {
            let start = i;
            i += 1;
            let start_key = draft[start];
            if start_key == ABSENT || !self.table[start_key as usize].unique() {
                continue;
            }
            // The common case follows the draft. Only trace a path
            // after its first step actually leaves it.
            let Some(mut key) = self.departure(start_key as usize, draft[i]) else {
                continue;
            };
            let mut path = [0; MAX_STEPS];
            let mut seen = [0; MAX_STEPS];
            seen[0] = start_key as usize;
            path[0] = b"ACGT"[key & 3];
            for step in 2..=MAX_STEPS {
                let Some(next) = self.successor(key, false) else {
                    break;
                };
                seen[step - 1] = key;
                if seen[..step].contains(&next) {
                    break;
                }
                key = next;
                path[step - 1] = b"ACGT"[key & 3];
                if step < K || !self.table[key].unique() {
                    continue;
                }
                // Both flanking words must be unique in the draft. Rejoin
                // near the original coordinate without changing either end.
                let lo = (start + step - MAX_SHIFT).max(start + K);
                let hi = (start + step + MAX_SHIFT + 1).min(draft.len());
                if lo >= hi {
                    break;
                }
                let Some(pos) = draft[lo..hi].iter().position(|&v| v == key as u32) else {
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
    fn forward_keys_restart_at_every_non_dna_byte() {
        let mut input = vec![b'A'; K];
        for b in 0..=u8::MAX {
            input.push(b);
            input.extend([b'T'; K]);
        }
        let mut observed = Vec::new();
        keys(&input, |i, k| observed.push((i, k)));
        let expected: Vec<_> = input
            .windows(K)
            .enumerate()
            .filter_map(|(i, word)| {
                let key = word.iter().try_fold(0usize, |k, b| {
                    Some(4 * k + b"ACGT".iter().position(|x| x == b)?)
                })?;
                Some((i, key))
            })
            .collect();
        assert_eq!(observed, expected);
    }

    #[test]
    fn path_choices_match_direct_support_comparisons_including_ties() {
        let mut pool = Spectrum::new();
        let levels = [0, 1, 2, 3, 4, 5, 8, 63, 64, 65, 127, 128];
        // The first key has a self-loop. The second cannot return to
        // itself in one step.
        for key in [0, 5] {
            let first = key << 2;
            for mut pattern in 0..levels.len().pow(4) {
                let counts: [u8; 4] = std::array::from_fn(|i| {
                    let n = levels[pattern % levels.len()];
                    pattern /= levels.len();
                    pool.table[first + i].count = n;
                    n
                });
                let winner = |start| {
                    (0..4)
                        .find(|&i| {
                            let n = u16::from(counts[i]);
                            n >= 2
                                && counts.iter().enumerate().all(|(j, &other)| {
                                    i == j
                                        || if start {
                                            n >= 2 * u16::from(other)
                                        } else {
                                            n > u16::from(other)
                                        }
                                })
                        })
                        .map(|i| first + i)
                };
                assert_eq!(pool.successor(key, false), winner(false));
                let head = winner(true);
                for draft in (0..4)
                    .filter(|&i| counts[i] >= 2)
                    .map(|i| Some(first + i))
                    .chain([None])
                {
                    let expected = head.filter(|&v| v != key && Some(v) != draft);
                    let observed = pool.departure(key, draft.map_or(ABSENT, |v| v as u32));
                    assert_eq!(observed, expected, "{key} {counts:?} {draft:?}");
                }
            }
        }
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
            .all(|entry| { entry.count == 0 && entry.visit == 0 }));
        let mut too_long = Windows::default();
        too_long.add(&alt.repeat(100), 10);
        assert_eq!(too_long.reads.read_count(), 0);
    }
}
