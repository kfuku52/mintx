//! Reciprocal overlaps between dead ends. Fragment evidence takes priority
//! over sequence alone, including when fragments suggest competing partners.
mod sparse;

use std::collections::HashMap;

use super::{Support, MAX_BRANCHES};
use crate::compact::Compact;
use crate::graph::{Handle, STEP};

const MIN_EXACT: usize = 6;
const MIN_WITH_CLIP: usize = 2 * STEP;
const MIN_EXACT_CORE: usize = 12;
const SHORT_CLIP_FRAGMENTS: u32 = 3;
const MIN_INDIRECT: usize = 2 * STEP;
const MAX_TIP_SPAN: usize = 300;
// Leave enough sequence outside the overlap for a possible trim of up
// to STEP - 1 bases at the opposite end of the same segment.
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
        if support.fragments[anchor.index()] >= 2 {
            result.push(anchor);
        }
    } else if arms.len() <= MAX_BRANCHES {
        result.extend(arms.iter().copied().filter(|&tip| {
            support.fragments[tip.index()] >= 2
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
        let len = graph.segment(a).sequence.len();
        let shorter = len.min(graph.segment(b).sequence.len());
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

    pub(super) fn build(graph: &mut Compact, support: &Support) -> Self {
        let mut exact = HashMap::new();
        let mut tentative = HashMap::new();
        let mut indirect = Choices::new();
        let mut rescued = Choices::new();
        let mut flanks = Flanks::default();
        let (mut left, mut right) = (Vec::new(), Vec::new());
        for (&(a, b), &fragments) in &support.links {
            if a.index() == b.index() {
                continue;
            }
            if !graph.outgoing(graph.end(a)).is_empty()
                || !graph.outgoing(graph.end(b.rev())).is_empty()
            {
                // A mate can land one segment before the break. Only use
                // exact, independently covered tips within one graph step.
                tips(graph, support, a, &mut left);
                if left.is_empty() {
                    continue;
                }
                tips(graph, support, b.rev(), &mut right);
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
            let eligible = |hit: &Overlap| {
                (hit.left == 0 || graph.can_clip_end(a, hit.left))
                    && (hit.right == 0 || graph.can_clip_end(b.rev(), hit.right))
            };
            let Some(hit) = overlap(&flanks.left, &flanks.right, fragments).filter(eligible) else {
                if let Some(hit) = exact_core(&flanks.left, &flanks.right, eligible) {
                    propose(&mut rescued, a, b, hit);
                }
                continue;
            };
            let choices = if hit.left != 0 || hit.right != 0 {
                &mut tentative
            } else {
                &mut exact
            };
            propose(choices, a, b, hit);
        }

        // An ambiguous match also blocks proposals of lower priority.
        // Resolve both directions before changing any bases.
        for mut proposals in [tentative, indirect, rescued] {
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
        bridges
    }
}

#[derive(Debug, Eq, PartialEq)]
struct Overlap {
    shared: usize,
    left: usize,
    right: usize,
}

fn exact_overlap(left: &[u8], right: &[u8], minimum: usize) -> Option<Overlap> {
    let max = left.len().min(right.len());
    for n in (minimum..=max).rev() {
        if left[left.len() - n..] == right[..n] {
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

/// A weaker direct match can be used only when there is a single possible
/// alignment after trimming. Assign each disagreement to the nearer tip.
/// The bases retained between the two cuts must agree exactly.
fn exact_core(left: &[u8], right: &[u8], eligible: impl Fn(&Overlap) -> bool) -> Option<Overlap> {
    let mut result = None;
    'offset: for n in MIN_EXACT_CORE + 1..=left.len().min(right.len()) {
        let a = &left[left.len() - n..];
        let (mut l, mut r, mut errors) = (0, 0, 0);
        for (i, (x, y)) in a.iter().zip(right).enumerate() {
            if x == y {
                continue;
            }
            errors += 1;
            let (to_left, to_right) = (n - i, i + 1);
            if errors > 2 || to_left == to_right || to_left.min(to_right) >= STEP {
                continue 'offset;
            }
            if to_left < to_right {
                l = l.max(to_left);
            } else {
                r = to_right;
            }
        }
        if errors == 0 || l + r + MIN_EXACT_CORE > n {
            continue;
        }
        let hit = Overlap {
            shared: n - l - r,
            left: l,
            right: r,
        };
        if eligible(&hit) && result.replace(hit).is_some() {
            return None;
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mismatch_must_be_isolated_terminal_and_leave_a_long_exact_match() {
        let reference = b"ACATCTGATATGGATC";
        for (index, left, right) in [(0, 0, 1), (3, 0, 4), (13, 3, 0), (15, 1, 0)] {
            let mut changed = *reference;
            changed[index] = b'G';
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

    #[test]
    fn weaker_matches_need_one_offset_and_twelve_unchanged_bases() {
        let reference = b"ACATCTGATATGGATC";
        let mut changed = *reference;
        changed[0] = b'C';
        changed[13] = b'C';
        let hit = Overlap {
            shared: 12,
            left: 3,
            right: 1,
        };
        assert_eq!(exact_core(&changed, reference, |_| true), Some(hit));
        assert_eq!(exact_core(&changed, reference, |h| h.left < 3), None);
        changed[1] = b'G';
        assert_eq!(exact_core(&changed, reference, |_| true), None);
        changed[0] = reference[0];
        assert_eq!(exact_core(&changed, reference, |_| true), None);
        let long = b"ACATCTGATATGGATCTTTACC";
        let mut interior = *long;
        interior[7] = b'T';
        assert_eq!(exact_core(&interior, long, |_| true), None);
        assert_eq!(
            exact_core(b"AAAAAAAAAAAAAAAA", b"CAAAAAAAAAAAAAAA", |_| true),
            None
        );
    }
}
