//! At low coverage, two observed ends can share exact sequence without
//! sharing a syncmer or a fragment. Require a unique match at both ends
//! and check that neither anchor is repeated inside another segment.
use std::collections::HashMap;

use mintx_kmer::{canonical_bits, encode_kmer, for_each_canonical_kmer, reverse_complement_bits};

use super::{Bridge, Bridges, Choices, Compact, Handle, Support, MIN_FLANK, STEP};

const ANCHOR: usize = 19;

struct Tip {
    end: Handle,
    // Up to 31 bases, oriented from the dead end into the segment.
    inward: u64,
    len: usize,
}

impl Tip {
    fn prefix(&self, n: usize) -> u64 {
        self.inward >> (2 * (self.len - n))
    }

    fn anchor(&self) -> u64 {
        canonical_bits(self.prefix(ANCHOR).into(), ANCHOR).bits as u64
    }

    fn partner(
        &self,
        tips: &[Self],
        index: &HashMap<u64, Option<usize>>,
    ) -> Option<(usize, usize)> {
        let outward = reverse_complement_bits(self.inward.into(), self.len) as u64;
        let mut best = None;
        for n in (ANCHOR..=self.len).rev() {
            let suffix = outward & ((1 << (2 * n)) - 1);
            let key = suffix >> (2 * (n - ANCHOR));
            let Some(&hit) = index.get(&key) else {
                continue;
            };
            // A non-unique prefix blocks even a longer match.
            let j = hit?;
            let other = &tips[j];
            if other.end == self.end || other.len < n || other.prefix(n) != suffix {
                continue;
            }
            if let Some((previous, _)) = best {
                if previous != j {
                    return None;
                }
            } else {
                best = Some((j, n));
            }
        }
        best
    }
}

impl Bridges {
    pub(super) fn join_sparse(&mut self, g: &Compact, support: &Support, blocked: &Choices) {
        let mut tips = Vec::new();
        let mut index = HashMap::new();
        let mut seq = Vec::new();
        for (i, segment) in g.segments.iter().enumerate() {
            let id = Handle::new(i);
            let span = g.span(id) as u64;
            // Very shallow ends have little independent support. At high
            // depth the absence of a spanning fragment is itself evidence
            // against joining the two ends.
            if support.fragments(id) < 2 || 2 * segment.mass < 3 * span || segment.mass > 6 * span {
                continue;
            }
            let len = (g.k + STEP - 1)
                .min(31)
                .min(segment.sequence.len().saturating_sub(MIN_FLANK));
            if len < ANCHOR {
                continue;
            }
            for end in [id, id.rev()] {
                let v = g.end(end);
                if !g.outgoing(v).is_empty() || g.outgoing(v.rev()).len() != 1 {
                    continue;
                }
                seq.clear();
                g.append_range(end.rev(), 0..len, &mut seq);
                let tip = Tip {
                    end,
                    inward: encode_kmer(&seq).unwrap() as u64,
                    len,
                };
                index
                    .entry(tip.prefix(ANCHOR))
                    .and_modify(|x| *x = None)
                    .or_insert(Some(tips.len()));
                tips.push(tip);
            }
        }
        let choices: Vec<_> = tips
            .iter()
            .map(|tip| {
                if blocked.contains_key(&tip.end) {
                    None
                } else {
                    tip.partner(&tips, &index)
                }
            })
            .collect();
        drop(index);
        let mut pairs = Vec::new();
        let mut counts = HashMap::new();
        for (i, &choice) in choices.iter().enumerate() {
            let Some((j, n)) = choice else {
                continue;
            };
            if i >= j || choices[j] != Some((i, n)) || tips[i].end.index() == tips[j].end.index() {
                continue;
            }
            counts.insert(tips[i].anchor(), 0_u8);
            counts.insert(tips[j].anchor(), 0_u8);
            pairs.push((&tips[i], &tips[j], n));
        }
        if pairs.is_empty() {
            return;
        }
        count_anchors(g, &mut counts);
        for (left, right, overlap) in pairs {
            if counts[&left.anchor()] == 2 && counts[&right.anchor()] == 2 {
                for (a, b) in [(left, right), (right, left)] {
                    self.links.insert(
                        a.end,
                        Bridge {
                            next: b.end.rev(),
                            overlap,
                            fragment: false,
                        },
                    );
                }
                self.overlap_only += 1;
            }
        }
    }
}

fn count_anchors(g: &Compact, counts: &mut HashMap<u64, u8>) {
    // Most windows cannot be anchors. Test a small bitmap before probing
    // the exact dictionary. A collision here only adds a lookup.
    let mut present = vec![false; 1 << 16];
    let slot = |key: u64| (key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 48) as usize;
    for &key in counts.keys() {
        present[slot(key)] = true;
    }
    for segment in &g.segments {
        for_each_canonical_kmer(&segment.sequence, ANCHOR, |_, word| {
            let key = word.bits as u64;
            if present[slot(key)] {
                if let Some(count) = counts.get_mut(&key) {
                    *count = count.saturating_add(1);
                }
            }
        });
    }
}
