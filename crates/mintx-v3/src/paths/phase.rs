//! The first walk can cover every segment of two neighboring bubbles
//! without covering all observed combinations of their arms.
use std::collections::{HashMap, HashSet};

use super::{
    key, Extender, Handle, Transcript, MAX_BRANCHES, MAX_CONTEXT, MAX_CONTEXT_BASES, PHASE_BASES,
};

impl Extender<'_> {
    /// A rare transcript can be shallow at both sides of a repeat. Rescue
    /// a stopped walk only when its two flanks identify each other. They
    /// can meet at a vertex or surround a single short, shared segment.
    pub(super) fn paired_flanks(&self, at: Handle, next: Handle) -> bool {
        let g = self.graph;
        let v = g.end(at);
        if self.support.get(at, next) == 0 || !self.consistent(next, true) {
            return false;
        }
        let (left, right) = if g.outgoing(v).len() == 1 {
            // Entering the shared segment. Look through to the fork, but
            // leave the walk's normal scoring in charge of the next step.
            let end = g.end(next);
            let exits = g.outgoing(end);
            if g.span(next) > PHASE_BASES
                || g.outgoing(end.rev()) != [next.rev()]
                || !(2..=MAX_BRANCHES).contains(&exits.len())
            {
                return false;
            }
            let Some(&exit) = exits.iter().find(|&&x| self.support.get(at, x) > 0) else {
                return false;
            };
            if self.on_path[exit.index()]
                || exit.index() == next.index()
                || self.support.get(next, exit) == 0
            {
                return false;
            }
            (at, exit)
        } else if g.outgoing(v.rev()).len() == 1 {
            // Leaving the shared segment. A seed inside it lacks the
            // incoming flank, so it cannot resolve the pairing.
            let [.., entry, _] = self.path.as_slice() else {
                return false;
            };
            if g.span(at) > PHASE_BASES
                || g.outgoing(g.end(*entry)) != [at]
                || self.support.get(*entry, at) == 0
            {
                return false;
            }
            (*entry, next)
        } else {
            (at, next)
        };
        let incoming = g.outgoing(g.end(left).rev());
        let outgoing = g.outgoing(g.end(right.rev()).rev());
        let a = g.support(left.rev());
        let b = g.support(right);
        // Require sequence outside the endpoint seeds on each flank.
        // Overlapping seeds at consecutive forks can link different loci.
        left.index() != right.index()
            && g.span(left).min(g.span(right)) > g.k
            && (2..=MAX_BRANCHES).contains(&incoming.len())
            && (2..=MAX_BRANCHES).contains(&outgoing.len())
            // Apply the threefold weak-arm threshold between the flanks.
            && a.min(b) >= 2
            && a.max(b) <= a.min(b).saturating_mul(3)
            && self.support.get(left, right) >= 2
            && incoming
                .iter()
                .all(|&x| x == left.rev() || self.support.get(x.rev(), right) == 0)
            && outgoing
                .iter()
                .all(|&y| y == right || self.support.get(left, y) == 0)
    }

    /// Group paths by the segment between a merge and the next fork.
    /// Normalize its orientation so both strands vote for the same arms.
    fn phase_seeds(&self, paths: &[Transcript]) -> Vec<(u32, [Handle; 3])> {
        let g = self.graph;
        let mut observed = HashMap::<Handle, Vec<(Handle, Handle)>>::new();
        for tx in paths {
            for w in tx.path.windows(3) {
                let (a, mid, b) = if w[1].strand() == 0 {
                    (w[0], w[1], w[2])
                } else {
                    (w[2].rev(), w[1].rev(), w[0].rev())
                };
                if g.span(mid) > MAX_CONTEXT_BASES {
                    continue;
                }
                let left = g.end(mid.rev());
                let right = g.end(mid);
                // The shared segment must be the only route between the
                // two choices. A many-to-many junction needs separate proof.
                if !(2..=MAX_BRANCHES).contains(&g.outgoing(left).len())
                    || !(2..=MAX_BRANCHES).contains(&g.outgoing(right).len())
                    || g.outgoing(left.rev()).len() != 1
                    || g.outgoing(right.rev()).len() != 1
                {
                    continue;
                }
                let arms = observed.entry(mid).or_default();
                if !arms.contains(&(a, b)) {
                    arms.push((a, b));
                }
            }
        }

        let mut seeds = Vec::new();
        for (mid, arms) in observed {
            if arms.len() < 2 {
                continue;
            }
            let incoming = g.outgoing(g.end(mid.rev()));
            let outgoing = g.outgoing(g.end(mid));
            for &back in incoming {
                let a = back.rev();
                if !arms.iter().any(|&(x, _)| x == a) || self.support.get(a, mid) == 0 {
                    continue;
                }
                for &b in outgoing {
                    if a.index() == b.index()
                        || arms.contains(&(a, b))
                        || !arms.iter().any(|&(_, y)| y == b)
                    {
                        continue;
                    }
                    let votes = self.support.get(a, b);
                    // Pairs can span a longer shared exon even when neither
                    // read covers both forks. Require a simple two-by-two
                    // junction and extra evidence on both flanks.
                    if g.span(mid) > PHASE_BASES
                        && (incoming.len() != 2
                            || outgoing.len() != 2
                            || g.span(a).min(g.span(b)) <= g.k
                            || votes < 3
                            || self.support.get(a, mid) < 2
                            || self.support.get(mid, b) < 2)
                    {
                        continue;
                    }
                    if votes >= 2
                        && self.support.get(mid, b) > 0
                        && self.rejoins(back, incoming, 1)
                        && self.rejoins(b, outgoing, 1)
                    {
                        seeds.push((votes, [a, mid, b]));
                    }
                }
            }
        }
        seeds.sort_unstable();
        seeds
    }

    /// Extending a new combination can change the pairing at a nearby
    /// bubble. Require a witness across each nearby merge and fork.
    pub(super) fn witnessed(&self) -> bool {
        self.witnessed_with_outer_link(None)
    }

    /// Rephasing can independently verify one pair on a simple path.
    /// Every other merge and fork still needs its own direct link.
    pub(super) fn witnessed_with_outer_link(&self, verified: Option<(Handle, Handle)>) -> bool {
        let g = self.graph;
        for (i, &a) in self.path.iter().enumerate() {
            if g.outgoing(g.end(a).rev()).len() < 2 {
                continue;
            }
            let mut span = 0;
            for &b in self.path[i + 1..].iter().take(MAX_CONTEXT) {
                if span > PHASE_BASES {
                    break;
                }
                if g.outgoing(g.end(b.rev()).rev()).len() > 1
                    && verified != Some((a, b))
                    && self.support.get(a, b) == 0
                {
                    return false;
                }
                span += g.span(b);
            }
        }
        true
    }

    pub(super) fn add_phased_paths(&mut self, paths: &mut Vec<Transcript>, min_len: usize) {
        let mut used = HashSet::new();
        for (_, seed) in self.phase_seeds(paths).into_iter().rev() {
            if used.contains(&key(seed[0], seed[2])) {
                continue;
            }
            self.walk(&seed);
            if !self.witnessed() {
                continue;
            }
            if let Some(tx) = self.transcript(min_len) {
                used.extend(tx.path.windows(3).map(|w| key(w[0], w[2])));
                paths.push(tx);
            }
        }
    }
}
