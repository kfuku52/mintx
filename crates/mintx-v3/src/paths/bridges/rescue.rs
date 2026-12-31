//! Direct fragment links with one or two substitutions. Require a unique
//! alignment, and prefer short cuts before considering weaker evidence.
use super::{Compact, Handle, Overlap, MIN_FLANK, STEP};

const MIN_CORE: usize = 12;
const MIN_RETAINED: usize = 10;

#[derive(Debug, Eq, PartialEq)]
pub(super) enum Match {
    Short(Overlap),
    Extended(Overlap),
}

#[derive(Clone, Copy)]
struct End {
    weak: usize,
    limit: usize,
}

impl End {
    fn new(weak: usize, span: usize) -> Self {
        // Each cut removes less than half the span, so two cuts cannot
        // consume the entire segment.
        // The other end could use up to min(len - MIN_FLANK, k + 2 * STEP).
        let spare = MIN_FLANK.max(span.saturating_sub(2 * STEP));
        let limit = weak.min((span - 1) / 2).min(spare);
        Self { weak, limit }
    }

    fn near_drop(self, cut: usize) -> bool {
        // Called only on an eligible cut. The first singleton transition
        // after a coverage drop can span up to STEP bases.
        self.weak - cut < STEP
    }
}

pub(super) struct Ends {
    left: End,
    right: End,
}

impl Ends {
    pub(super) fn new(graph: &Compact, a: Handle, b: Handle) -> Self {
        let end = |h| End::new(graph.unconfirmed_end(h), graph.span(h));
        Self {
            left: end(a),
            right: end(b),
        }
    }

    pub(super) fn allows(&self, hit: &Overlap) -> bool {
        hit.left <= self.left.limit && hit.right <= self.right.limit
    }

    // Prefer cutting the side that has just lost independent coverage.
    // Fall back to the nearer tip only if the evidence is tied.
    fn cut_left(&self, l: usize, r: usize) -> Option<bool> {
        match (l <= self.left.limit, r <= self.right.limit) {
            (false, false) => None,
            (true, false) => Some(true),
            (false, true) => Some(false),
            (true, true) => {
                let left = self.left.near_drop(l);
                let right = self.right.near_drop(r);
                if left != right {
                    Some(left)
                } else {
                    (l != r).then_some(l < r)
                }
            }
        }
    }

    fn candidate(&self, n: usize, positions: &[usize], fragments: u32) -> Option<Match> {
        let (mut l, mut r) = (0, 0);
        let (mut alt_l, mut alt_r) = (0, 0);
        let mut tied = false;
        for &i in positions {
            let (a, b) = (n - i, i + 1);
            let cut_left = self.cut_left(a, b)?;
            if cut_left {
                alt_l = alt_l.max(a);
            } else {
                alt_r = b;
            }
            tied |= a == b;
            if a < b || (a == b && cut_left) {
                l = l.max(a);
            } else {
                r = b;
            }
        }

        // First establish an exact central match between terminal errors.
        // Opposite cuts chosen by depth can overlap, so also check the
        // actual interval retained before accepting a different assignment.
        let shared = n.checked_sub(l + r)?;
        let near = Overlap {
            left: l,
            right: r,
            shared,
        };
        let clip = l.max(r);
        if !tied && clip < STEP && shared >= MIN_CORE && self.allows(&near) {
            return Some(Match::Short(near));
        }
        let minimum = if fragments >= 2 && clip < STEP {
            MIN_RETAINED
        } else {
            MIN_CORE
        };
        if clip > 2 * STEP || shared < minimum {
            return None;
        }
        if alt_l + alt_r + MIN_RETAINED <= n {
            Some(Match::Extended(Overlap {
                left: alt_l,
                right: alt_r,
                shared: n - alt_l - alt_r,
            }))
        } else {
            self.allows(&near).then_some(Match::Extended(near))
        }
    }

    pub(super) fn find(&self, left: &[u8], right: &[u8], fragments: u32) -> Option<Match> {
        if self.left.limit == 0 && self.right.limit == 0 {
            return None;
        }
        let mut short = None;
        let mut extended = None;
        let mut ambiguous = false;
        'offset: for n in MIN_RETAINED + 1..=left.len().min(right.len()) {
            let mut positions = [0; 2];
            // Count a short prefix without branching on individual bases.
            // Only plausible offsets need the actual mismatch positions.
            let a = &left[left.len() - n..];
            let differences = a[..STEP]
                .iter()
                .zip(&right[..STEP])
                .filter(|(x, y)| x != y)
                .count();
            if differences > positions.len() {
                continue;
            }
            let mut count = 0;
            for (i, (x, y)) in a.iter().zip(right).enumerate() {
                if x != y {
                    if count == positions.len() {
                        continue 'offset;
                    }
                    positions[count] = i;
                    count += 1;
                }
            }
            if count == 0 {
                continue;
            }
            match self.candidate(n, &positions[..count], fragments) {
                Some(hit @ Match::Short(_)) => {
                    if short.replace(hit).is_some() {
                        return None;
                    }
                }
                Some(hit @ Match::Extended(_)) => ambiguous |= extended.replace(hit).is_some(),
                None => {}
            }
        }
        short.or(if ambiguous { None } else { extended })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ends(left: usize, right: usize) -> Ends {
        Ends {
            left: End::new(left, 120),
            right: End::new(right, 120),
        }
    }

    #[test]
    fn two_disagreements_in_the_first_step_can_share_one_cut() {
        let tips = ends(7, 7);
        let reference = b"ACATCTGATATGGA";
        assert_eq!(
            tips.find(b"CGATCTGATATGGA", reference, 1),
            Some(Match::Short(Overlap {
                left: 0,
                right: 2,
                shared: 12
            }))
        );
        assert_eq!(tips.find(b"CGTTCTGATATGGA", reference, 1), None);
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
        let tips = ends(7, 7);
        assert_eq!(tips.find(&changed, reference, 1), Some(Match::Short(hit)));
        assert_eq!(ends(2, 7).find(&changed, reference, 1), None);
        changed[1] = b'G';
        assert_eq!(tips.find(&changed, reference, 1), None);
        changed[0] = reference[0];
        assert_eq!(tips.find(&changed, reference, 1), None);
        let long = b"ACATCTGATATGGATCTTTACC";
        let mut interior = *long;
        interior[7] = b'T';
        assert_eq!(tips.find(&interior, long, 1), None);
        assert_eq!(tips.find(b"AAAAAAAAAAAAAAAA", b"CAAAAAAAAAAAAAAA", 1), None);
        assert_eq!(
            tips.find(b"AAAAAAAAAAAAA", b"CAAAAAAAAAAAA", 2),
            Some(Match::Short(Overlap {
                left: 0,
                right: 1,
                shared: 12
            }))
        );
        assert_eq!(tips.find(b"AAAAAAAAAAAA", b"CAAAAAAAAAAA", 2), None);
    }

    #[test]
    fn coverage_can_resolve_a_tie_or_overrule_the_nearer_cut() {
        let hit = Overlap {
            left: 16,
            right: 0,
            shared: 12,
        };
        assert_eq!(
            ends(17, 30).candidate(28, &[12], 1),
            Some(Match::Extended(hit))
        );
        assert_eq!(ends(30, 30).candidate(29, &[14], 1), None);
        assert_eq!(
            ends(30, 15).candidate(29, &[14], 1),
            Some(Match::Extended(Overlap {
                left: 0,
                right: 15,
                shared: 14
            }))
        );
        // Cutting the farther side here would leave only nine bases.
        assert_eq!(ends(22, 0).candidate(28, &[9], 1), None);
        assert_eq!(ends(0, 0).candidate(28, &[12], 1), None);
        assert_eq!(ends(3, 3).candidate(12, &[1], 1), None);
        assert_eq!(
            ends(3, 3).candidate(12, &[1], 2),
            Some(Match::Extended(Overlap {
                left: 0,
                right: 2,
                shared: 10
            }))
        );
    }

    #[test]
    fn either_orientation_removes_all_disagreements_or_declines_the_alignment() {
        for (left, right) in [(0, 30), (14, 7), (17, 30), (32, 32)] {
            let tips = ends(left, right);
            let reverse = ends(right, left);
            for n in 11..=47 {
                for first in 0..n {
                    for last in first..n {
                        let count = if first == last { 1 } else { 2 };
                        let positions = [first, last];
                        let opposite = [n - 1 - last, n - 1 - first];
                        let hit = tips.candidate(n, &positions[..count], 2);
                        let expected = hit.map(|m| {
                            let (h, short) = match m {
                                Match::Short(h) => (h, true),
                                Match::Extended(h) => (h, false),
                            };
                            assert!(tips.allows(&h) && h.shared >= MIN_RETAINED);
                            assert_eq!(h.left + h.right + h.shared, n);
                            for i in positions {
                                assert!(i < h.right || n - i <= h.left);
                            }
                            let flipped = Overlap {
                                left: h.right,
                                right: h.left,
                                ..h
                            };
                            if short {
                                Match::Short(flipped)
                            } else {
                                Match::Extended(flipped)
                            }
                        });
                        assert_eq!(reverse.candidate(n, &opposite[..count], 2), expected);
                    }
                }
            }
        }
    }

    #[test]
    fn both_clipped_ends_retain_the_maximum_opposite_overlap() {
        for span in 1..=96 {
            let end = End::new(80, span);
            assert!(2 * end.limit < span);
            for k in [15, 25, 31] {
                let len = span + k;
                assert!(len - end.limit >= (len - MIN_FLANK).min(k + 2 * STEP));
            }
        }
    }
}
