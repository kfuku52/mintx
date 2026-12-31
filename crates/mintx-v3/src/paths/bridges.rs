//! Reciprocal overlaps between dead ends. Fragment evidence takes priority
//! over sequence alone, including when fragments suggest competing partners.
mod rescue;
mod sparse;

use std::collections::HashMap;

use super::{Support, MAX_BRANCHES};
use crate::compact::Compact;
use crate::graph::{Handle, STEP};

const MIN_EXACT: usize = 6;
const MIN_WITH_CLIP: usize = 2 * STEP;
const SHORT_CLIP_FRAGMENTS: u32 = 3;
const MIN_INDIRECT: usize = 2 * STEP;
const MAX_TIP_SPAN: usize = 300;
// Leave room for clipping at the opposite end. Longer cuts must also
// preserve the largest overlap the other end could have proposed.
const MIN_FLANK: usize = 10;

#[derive(Clone, Copy)]
struct Choice {
    next: Handle,
    overlap: usize,
    clip: usize,
}

type Choices = HashMap<Handle, Option<Choice>>;

fn propose(choices: &mut Choices, a: Handle, b: Handle, hit: Overlap) {
    for (x, next, clip) in [(a, b, hit.left), (b.rev(), a.rev(), hit.right)] {
        let choice = Choice {
            next,
            overlap: hit.shared,
            clip,
        };
        // Several neighboring pairs can nominate the same two tips.
        let candidate = choices.entry(x).or_insert(Some(choice));
        if candidate.is_some_and(|old| old.next != next) {
            *candidate = None;
        }
    }
}

fn tips(graph: &Compact, support: &Support, anchor: Handle, result: &mut Vec<Handle>) {
    result.clear();
    let arms = graph.outgoing(graph.end(anchor));
    if arms.is_empty() {
        if support.fragments(anchor) >= 2 {
            result.push(anchor);
        }
    } else if arms.len() <= MAX_BRANCHES {
        result.extend(arms.iter().copied().filter(|&tip| {
            support.fragments(tip) >= 2
                && graph.span(tip) <= MAX_TIP_SPAN
                && graph.outgoing(graph.end(tip)).is_empty()
        }));
    }
}

#[derive(Default)]
struct Flanks {
    left: Vec<u8>,
    right: Vec<u8>,
}

impl Flanks {
    fn load(&mut self, graph: &Compact, a: Handle, b: Handle) {
        let len = graph.segment(a).len();
        let shorter = len.min(graph.segment(b).len());
        let n = (graph.k + 2 * STEP).min(shorter.saturating_sub(MIN_FLANK));
        self.left.clear();
        self.right.clear();
        graph.append_range(a, len - n..len, &mut self.left);
        graph.append_range(b, 0..n, &mut self.right);
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Bridge {
    pub next: Handle,
    pub overlap: usize,
    pub fragment: bool,
}

#[derive(Default)]
pub(crate) struct Bridges {
    links: HashMap<Handle, Bridge>,
    pub overlap_only: usize,
    pub trimmed_ends: usize,
    pub trimmed_bases: usize,
}

impl Bridges {
    pub fn next(&self, edge: Handle) -> Option<Bridge> {
        self.links.get(&edge).copied()
    }

    pub fn len(&self) -> usize {
        self.links.len() / 2
    }

    fn candidates(
        graph: &Compact,
        support: &Support,
        range: std::ops::Range<usize>,
    ) -> anyhow::Result<[Choices; 5]> {
        let mut exact = HashMap::new();
        let mut tentative = HashMap::new();
        let mut indirect = Choices::new();
        let mut rescued = Choices::new();
        let mut extended = Choices::new();
        let mut flanks = Flanks::default();
        let (mut left, mut right) = (Vec::new(), Vec::new());
        // A segment can have thousands of partners. Remember orientations
        // that have outgoing arms but no eligible tip among them. Dead ends
        // must stay eligible for direct overlap, even at low support.
        let mut blocked = vec![[false; 2]; graph.segments.len()];
        for (i, (a, b, fragments)) in support.links.scan(range).enumerate() {
            if i > 0 && i % 65536 == 0 {
                support.links.release()?;
            }
            if a.index() == b.index()
                || blocked[a.index()][a.strand()]
                || blocked[b.index()][b.rev().strand()]
            {
                continue;
            }
            let left_internal = !graph.outgoing(graph.end(a)).is_empty();
            if left_internal || !graph.outgoing(graph.end(b.rev())).is_empty() {
                // A mate can land one segment before the break. Only use
                // exact, independently covered tips within one graph step.
                tips(graph, support, a, &mut left);
                if left.is_empty() {
                    blocked[a.index()][a.strand()] = left_internal;
                    continue;
                }
                tips(graph, support, b.rev(), &mut right);
                if right.is_empty() {
                    blocked[b.index()][b.rev().strand()] =
                        !graph.outgoing(graph.end(b.rev())).is_empty();
                    continue;
                }
                for &x in &left {
                    for &y in &right {
                        if x.index() == y.index()
                            || x.index() == b.index()
                            || y.index() == a.index()
                        {
                            continue;
                        }
                        flanks.load(graph, x, y.rev());
                        if let Some(hit) = exact_overlap(&flanks.left, &flanks.right, MIN_INDIRECT)
                        {
                            propose(&mut indirect, x, y.rev(), hit);
                        }
                    }
                }
                continue;
            }
            flanks.load(graph, a, b);
            let direct = overlap(&flanks.left, &flanks.right, fragments);
            if let Some(hit) = direct.filter(|hit| hit.left == 0 && hit.right == 0) {
                propose(&mut exact, a, b, hit);
                continue;
            }
            let ends = rescue::Ends::new(graph, a, b.rev());
            if let Some(hit) = direct.filter(|hit| ends.allows(hit)) {
                propose(&mut tentative, a, b, hit);
            } else {
                match ends.find(&flanks.left, &flanks.right, fragments) {
                    Some(rescue::Match::Short(hit)) => propose(&mut rescued, a, b, hit),
                    Some(rescue::Match::Extended(hit)) => propose(&mut extended, a, b, hit),
                    None => {}
                }
            }
        }

        Ok([exact, tentative, indirect, rescued, extended])
    }

    pub(super) fn build(
        graph: &mut Compact,
        support: &Support,
        threads: usize,
    ) -> anyhow::Result<Self> {
        let ranges = support.links.ranges(threads);
        let mut parts = crate::parallel::ordered(ranges.len(), |i| {
            Self::candidates(graph, support, ranges[i].clone())
        })?
        .into_iter();
        let mut proposals = parts.next().unwrap()?;
        // Resolve competing nominations at the same priority across all
        // partitions before considering any lower-priority evidence.
        for part in parts {
            for (dst, src) in proposals.iter_mut().zip(part?) {
                for (id, candidate) in src {
                    let old = dst.entry(id).or_insert(candidate);
                    if old.map(|c| c.next) != candidate.map(|c| c.next) {
                        *old = None;
                    }
                }
            }
        }
        let [mut exact, tentative, indirect, rescued, extended] = proposals;
        // An ambiguous match also blocks proposals of lower priority.
        // Resolve both directions before changing any bases.
        for mut proposals in [tentative, indirect, rescued, extended] {
            proposals.retain(|x, _| !exact.contains_key(x));
            exact.extend(proposals);
        }
        let mut bridges = Self::default();
        for (&x, &choice) in &exact {
            let Some(Choice {
                next,
                overlap,
                clip,
            }) = choice
            else {
                continue;
            };
            let Some(Some(back)) = exact.get(&next.rev()) else {
                continue;
            };
            if back.next != x.rev() {
                continue;
            }
            if clip > 0 {
                graph.clip_end(x, clip);
                bridges.trimmed_ends += 1;
                bridges.trimmed_bases += clip;
            }
            bridges.links.insert(
                x,
                Bridge {
                    next,
                    overlap,
                    fragment: true,
                },
            );
        }
        bridges.join_sparse(graph, support, &exact);
        Ok(bridges)
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Overlap {
    shared: usize,
    left: usize,
    right: usize,
}

fn exact_overlap(left: &[u8], right: &[u8], minimum: usize) -> Option<Overlap> {
    let max = left.len().min(right.len());
    // Most offsets fail a fixed-width comparison. The tail of the left
    // flank stays the same as the right prefix shrinks.
    let tail = minimum.min(4);
    for n in (minimum..=max).rev() {
        if left[left.len() - tail..] == right[n - tail..n] && left[left.len() - n..] == right[..n] {
            return Some(Overlap {
                shared: n,
                left: 0,
                right: 0,
            });
        }
    }
    None
}

fn overlap(left: &[u8], right: &[u8], fragments: u32) -> Option<Overlap> {
    if let Some(hit) = exact_overlap(left, right, MIN_EXACT) {
        return Some(hit);
    }
    let max = left.len().min(right.len());
    // A short match is less specific. Require additional fragments linking
    // these segments and keep at least STEP + 1 exact bases after clipping.
    let minimum = if fragments >= SHORT_CLIP_FRAGMENTS {
        STEP + 2
    } else {
        MIN_WITH_CLIP
    };
    for n in (minimum..=max).rev() {
        let a = &left[left.len() - n..];
        let b = &right[..n];
        // An accepted cut leaves more than STEP matching bases at the
        // opposite end. Skip offsets that cannot retain either end.
        if a[..STEP] != b[..STEP] && a[n - STEP..] != b[n - STEP..] {
            continue;
        }
        // All exact alignments were handled above. The disagreement
        // must be isolated and closer to one end than to the other.
        let i = a.iter().zip(b).position(|(x, y)| x != y)?;
        let (l, r) = (n - i, i + 1);
        let clip = l.min(r);
        if clip >= STEP || n - clip <= STEP || a[i + 1..] != b[i + 1..] {
            continue;
        }
        return Some(Overlap {
            shared: n - clip,
            left: if l < r { l } else { 0 },
            right: if r < l { r } else { 0 },
        });
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shorter_exact_overlap_precedes_a_longer_clipped_match() {
        assert_eq!(
            overlap(b"CCATCTGATGACATCT", b"ACATCTGATGACATCT", 3),
            Some(Overlap {
                shared: 6,
                left: 0,
                right: 0
            })
        );
    }

    #[test]
    fn mismatch_must_be_isolated_terminal_and_leave_a_long_exact_match() {
        let reference = b"ACATCTGATATGGATC";
        for (index, left, right) in [
            (0, 0, 1),
            (3, 0, 4),
            (6, 0, 7),
            (9, 7, 0),
            (13, 3, 0),
            (15, 1, 0),
        ] {
            let mut changed = *reference;
            changed[index] = if reference[index] == b'G' { b'A' } else { b'G' };
            assert_eq!(
                overlap(&changed, reference, 1),
                Some(Overlap {
                    shared: 16 - left - right,
                    left,
                    right
                })
            );
        }
        let mut changed = *reference;
        changed[7] = b'C';
        assert_eq!(overlap(&changed, reference, 3), None);
        changed[7] = reference[7];
        changed[0] = b'G';
        assert_eq!(overlap(&changed[..15], &reference[..15], 2), None);
        assert_eq!(overlap(&changed[..9], &reference[..9], 3), None);
        assert_eq!(
            overlap(&changed[..10], &reference[..10], 3),
            Some(Overlap {
                shared: 9,
                left: 0,
                right: 1
            })
        );
        changed[1] = b'T';
        assert_eq!(overlap(&changed, reference, 3), None);
    }
}
