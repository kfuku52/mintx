//! Look for a retained walk spelling the whole candidate in either orientation.
//! A shared segment locates the comparison. It never establishes redundancy.
#[cfg(test)]
#[path = "prokaryote.rs"]
mod prokaryote;

use super::{Extender, Handle, Reason, Transcript, MAX_BRANCHES, STEP};
use mintx_kmer::complement_base;
use std::cmp::Reverse;
use std::collections::HashMap;
use std::ops::Range;

#[derive(Clone, Copy)]
struct Placement {
    id: usize,
    offset: usize,
    segment: Handle,
}

impl Extender<'_> {
    // Use the same overlap lengths as spell(), including dead-end bridges.
    fn positions<'a>(&'a self, tx: &'a Transcript) -> impl Iterator<Item = (Handle, usize)> + 'a {
        let mut offset = 0;
        tx.path.iter().map(move |&h| {
            let start = offset;
            let overlap = self.bridges.next(h).map_or(self.graph.k, |b| b.overlap);
            offset += self.graph.segment(h).len() - overlap;
            (h, start)
        })
    }

    fn covering<'a>(
        &'a self,
        tx: &'a Transcript,
        region: Range<usize>,
    ) -> impl Iterator<Item = Handle> + 'a {
        self.positions(tx).filter_map(move |(h, start)| {
            (start < region.end && start + self.graph.segment(h).len() > region.start).then_some(h)
        })
    }

    fn redundancy(
        &self,
        paths: &[Transcript],
        query: Placement,
        hit: Placement,
        eukaryote: bool,
    ) -> Option<Reason> {
        let short = &paths[query.id];
        let long = &paths[hit.id];
        let reverse = query.segment != hit.segment;
        let n = short.sequence.len();
        let anchor = if reverse {
            n - query.offset - self.graph.segment(query.segment).len()
        } else {
            query.offset
        };
        let start = hit.offset.checked_sub(anchor)?;
        let window = long.sequence.get(start..start + n)?;
        let mut differences = window.iter().enumerate().filter_map(|(i, &base)| {
            let other = if reverse {
                complement_base(short.sequence[n - 1 - i])
            } else {
                short.sequence[i]
            };
            (base != other).then_some(i)
        });
        let Some(first) = differences.next() else {
            return Some(Reason::Contained);
        };
        // Protect different eukaryotic ends even with little arm support.
        // Don't realign around insertions, deletions or exons.
        if eukaryote && n != long.sequence.len() {
            return None;
        }
        let mut end = first + 1;
        let mut count = 1;
        for pos in differences {
            count += 1;
            if count > n / 100 || pos - first >= 2 * self.graph.k {
                return None;
            }
            end = pos + 1;
        }
        let region = if reverse {
            n - end..n - first
        } else {
            first..end
        };

        // Compare local arm depths, never whole transcript depth. Round
        // against removal and protect independently supported alternatives.
        let g = self.graph;
        let mut required = 0;
        for h in self.covering(short, region) {
            if g.span(h) > 3 * g.k + 2 * STEP {
                return None;
            }
            let ratio = match self.support.fragments(h) {
                0 => return None,
                1 => 2,
                // A cluster longer than one syncmer step needs to be
                // confined to segments observed by single fragments.
                _ if count > STEP => return None,
                2 => 3,
                _ if !eukaryote => 20,
                _ => return None,
            };
            let depth = g.segment(h).mass.div_ceil(g.span(h) as u64);
            required = required.max(depth * ratio);
        }
        let rival = self
            .covering(long, start + first..start + end)
            .map(|h| g.segment(h).mass / g.span(h) as u64)
            .min()?;
        (required > 0 && rival >= required).then_some(Reason::WeakVariant)
    }

    pub(super) fn remove_redundant_walks(
        &mut self,
        paths: &mut Vec<Transcript>,
        original: usize,
        eukaryote: bool,
    ) {
        let mut order = Vec::with_capacity(paths.len());
        let mut index = HashMap::<usize, Vec<Placement>>::new();
        for (id, tx) in paths.iter().enumerate() {
            // A protected short walk cannot contain an eligible walk.
            if tx.sequence.len() < 300 {
                continue;
            }
            let (segment, offset) = self
                .positions(tx)
                .max_by_key(|&(h, _)| self.graph.span(h))
                .unwrap();
            index.entry(segment.index()).or_default();
            order.push(Placement {
                id,
                offset,
                segment,
            });
        }
        order.sort_unstable_by_key(|p| {
            let t = &paths[p.id];
            (Reverse(t.sequence.len()), Reverse(t.mass), p.id)
        });
        let mut rejected = vec![None; paths.len()];
        for query in order {
            // Explicit rescues are witnesses only. Never chain removals
            // through a discarded walk, or compare all pairs at a hub.
            if query.id < original {
                rejected[query.id] = index[&query.segment.index()]
                    .iter()
                    .find_map(|&hit| self.redundancy(paths, query, hit, eukaryote));
                if rejected[query.id].is_some() {
                    continue;
                }
            }
            for (segment, offset) in self.positions(&paths[query.id]) {
                if let Some(hits) = index.get_mut(&segment.index()) {
                    if hits.len() < MAX_BRANCHES {
                        hits.push(Placement {
                            id: query.id,
                            segment,
                            offset,
                        });
                    }
                }
            }
        }
        let mut reasons = rejected.into_iter();
        paths.retain(|tx| {
            if let Some(reason) = reasons.next().unwrap() {
                self.audit.record(reason, &tx.sequence);
                return false;
            }
            true
        });
    }
}

#[cfg(test)]
mod tests {
    use super::super::*;
    use crate::graph::Builder;

    #[test]
    fn whole_walk_on_either_strand_needs_a_retained_witness() {
        let mut state = 919u64;
        let mut dna = |len| {
            (0..len)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGT"[(state >> 62) as usize]
                })
                .collect::<Vec<_>>()
        };
        let middle = dna(450);
        let mut builder = Builder::new(25);
        for _ in 0..2 {
            let read = [dna(170), middle.clone(), dna(210)].concat();
            builder.add_read(&read).unwrap();
            builder.fragments.finish_fragment();
        }
        let (graph, fragments) = builder.finish();
        let (g, _, _) = Compact::build(graph, fragments.tails);
        let n = g.segments.len();
        let mid = (0..n).map(Handle::new).max_by_key(|&h| g.span(h)).unwrap();
        let incoming = g.outgoing(g.end(mid.rev()));
        let left = incoming[0].rev();
        let other = incoming[1].rev();
        let right = g.outgoing(g.end(mid))[0];
        let mut audit = Audit::default();
        let mut walker = Extender {
            graph: &g,
            audit: &mut audit,
            support: Support::default(),
            bridges: Bridges::default(),
            on_path: vec![false; n],
            path: Vec::new(),
        };
        let mut make = |path: &[Handle]| {
            walker.path = path.to_vec();
            let (sequence, mass, bridges) = walker.spell();
            Transcript {
                sequence,
                mass,
                bridges,
                path: path.to_vec(),
            }
        };
        // The different entrance shares the longest segment, but not
        // the entire walk.
        let mut walks = vec![
            make(&[mid.rev()]),
            make(&[other, mid]),
            make(&[mid, right]),
            make(&[right.rev(), mid.rev(), left.rev()]),
            make(&[left, mid, right]),
        ];
        // On an exact tie, keep the earlier walk.
        walker.remove_redundant_walks(&mut walks, 5, true);
        assert_eq!(walks.len(), 2);
        assert_eq!(walks[0].path, [other, mid]);
        assert_eq!(walks[1].path, [right.rev(), mid.rev(), left.rev()]);
        let subwalk = Transcript {
            path: vec![mid],
            sequence: g.bases(g.segment(mid)).to_vec(),
            mass: g.segment(mid).mass,
            bridges: 0,
        };
        walks.push(subwalk);
        walker.remove_redundant_walks(&mut walks, 2, true);
        assert_eq!(walks.len(), 3);

        let mut links = links::Counter::new(n);
        for _ in 0..4 {
            links.add(key(mid, right));
        }
        links.add(key(left, right));
        for _ in 0..2 {
            links.add(key(other, right));
        }
        walker.support.links = links.finish();
        walker.support.segments = vec![SegmentVotes::default(); n];
        let votes = &mut walker.support.segments[mid.index()];
        votes.total = 10;
        votes.onward[mid.strand()] = 9;
        assert!(walker.open_end(&walks[0]));
        let subwalk = walks.pop().unwrap();
        assert!(!walker.open_end(&subwalk));
        walks[0].path[0] = left;
        assert!(!walker.open_end(&walks[0]));
        walks[0].path[0] = other;
        walker.support.segments[mid.index()].total = 11;
        assert!(!walker.open_end(&walks[0]));
    }
}
