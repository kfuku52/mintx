//! Validate short overlaps with pairs anchored on the two novel flanks.
use mintx_kmer::{canonical_bits, encode_kmer, reverse_complement_bits, Canonical};
use std::collections::HashMap;

pub(super) const MIN_OVERLAP: usize = 20;

// A terminal mismatch is directional. An ineligible source still competes
// as a prefix in the ordinary search, but its clipped suffix was never
// queried. Check those suffixes against both ends of the proposed repairs.
pub(super) fn retain_unique_repairs(
    seqs: &[&[u8]],
    repairs: &mut Vec<(usize, usize, usize)>,
    ordinary_min: usize,
    eligible: impl Fn(usize) -> bool,
) {
    repairs.retain(|&(i, j, n)| n < ordinary_min && eligible(i) && eligible(j ^ 1));
    if repairs.is_empty() {
        return;
    }
    // Ordinary parents have at least ordinary_min + min_novel bases. Every
    // overlap below ordinary_min still leaves the required novel flanks.
    let mut markers = HashMap::<&[u8], Vec<(usize, usize, &[u8])>>::new();
    for (id, &(i, j, _)) in repairs.iter().enumerate() {
        for target in [i ^ 1, j] {
            let prefix = &seqs[target][..ordinary_min - 1];
            for n in MIN_OVERLAP..=prefix.len() {
                markers
                    .entry(&prefix[n - MIN_OVERLAP..n])
                    .or_default()
                    .push((id, target, &prefix[..n]));
            }
        }
    }
    let mut unique = vec![true; repairs.len()];
    for (i, seq) in seqs.iter().enumerate() {
        if eligible(i) {
            continue;
        }
        let clipped = &seq[..seq.len() - 1];
        if let Some(matches) = markers.get(&clipped[clipped.len() - MIN_OVERLAP..]) {
            for &(id, target, prefix) in matches {
                if !unique[id] || !clipped.ends_with(prefix) {
                    continue;
                }
                // A shorter copy ending at exactly the same base of the
                // source spells a suffix of the proposed join. Keep checking
                // the reverse end, other offsets and every distinct flank.
                let (source, right, n) = repairs[id];
                unique[id] = target == right
                    && prefix.len() == n
                    && seq.len() < seqs[source].len()
                    && seqs[source].ends_with(seq);
            }
        }
    }
    let mut unique = unique.into_iter();
    repairs.retain(|_| unique.next().unwrap());
}

#[derive(Clone, Copy)]
pub(super) struct Anchor {
    id: usize,
    right: bool,
    forward: bool,
    // From the inner boundary of this flank through the entire marker.
    distance: usize,
}

pub(super) fn anchors(
    seqs: &[&[u8]],
    bridges: &[(usize, usize, usize)],
    k: usize,
    max_fragment: usize,
    mut insert: impl FnMut(u128, Anchor),
) {
    for (id, &(i, j, overlap)) in bridges.iter().enumerate() {
        let left = &seqs[i][..seqs[i].len() - overlap];
        let right = &seqs[j][overlap..];
        let limit = max_fragment.saturating_sub(overlap) / k;
        let chunks = left
            .rchunks_exact(k)
            .take(limit)
            .enumerate()
            .map(|(n, s)| (false, n, s))
            .chain(
                right
                    .chunks_exact(k)
                    .take(limit)
                    .enumerate()
                    .map(|(n, s)| (true, n, s)),
            );
        for (right, n, seq) in chunks {
            let Some(bits) = encode_kmer(seq) else {
                continue;
            };
            if bits == reverse_complement_bits(bits, k) {
                continue;
            }
            let key = canonical_bits(bits, k);
            insert(
                key.bits,
                Anchor {
                    id,
                    right,
                    forward: key.forward,
                    distance: (n + 1) * k,
                },
            );
        }
    }
}

#[derive(Clone, Copy, PartialEq)]
struct Hit {
    id: usize,
    right: bool,
    reach: usize,
}

#[derive(Default)]
pub(super) struct Pair {
    hits: [Option<Hit>; 2],
    counts: [usize; 2],
    ambiguous: bool,
}

impl Pair {
    pub(super) fn is_empty(&self) -> bool {
        self.hits == [None, None]
    }

    pub(super) fn observe(&mut self, mate: usize, pos: usize, key: Canonical, marker: Anchor) {
        // Both reads are indexed in their sequenced orientation. Inward
        // hits therefore run forward on the left and backward on the right.
        if (key.forward != marker.forward) != marker.right {
            return;
        }
        let hit = Hit {
            id: marker.id,
            right: marker.right,
            reach: marker.distance + pos,
        };
        let previous = self.hits[mate].get_or_insert(hit);
        if hit != *previous {
            self.ambiguous = true;
        }
        self.counts[mate] += 1;
    }

    pub(super) fn placement(self, min_hits: usize) -> Option<(usize, [usize; 2])> {
        if self.ambiguous || self.counts.iter().any(|&v| v < min_hits.max(2)) {
            return None;
        }
        let (a, b) = (self.hits[0]?, self.hits[1]?);
        if a.id != b.id || a.right == b.right {
            return None;
        }
        let (left, right) = if a.right { (b, a) } else { (a, b) };
        Some((left.id, [left.reach, right.reach]))
    }
}

#[derive(Default)]
pub(super) struct Support {
    first: Option<[usize; 2]>,
    varied: [bool; 2],
    pairs: u64,
}
impl Support {
    pub(super) fn add(&mut self, reach: [usize; 2], overlap: usize, max_fragment: usize) {
        if reach[0].saturating_add(overlap).saturating_add(reach[1]) > max_fragment {
            return;
        }
        let first = self.first.get_or_insert(reach);
        for i in 0..2 {
            self.varied[i] |= first[i] != reach[i];
        }
        self.pairs += 1;
    }

    pub(super) fn accepts(&self, minimum: u32) -> bool {
        self.pairs >= u64::from(minimum.max(2)) && self.varied == [true, true]
    }
}
