//! The first walk can cover every segment of two neighboring bubbles
//! without covering all observed combinations of their arms.
use std::collections::{HashMap, HashSet};

use super::{key, Extender, Handle, Transcript, MAX_BRANCHES, MAX_CONTEXT, PHASE_BASES};

impl Extender<'_> {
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
                if g.span(mid) > PHASE_BASES {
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
                if g.outgoing(g.end(b.rev()).rev()).len() > 1 && self.support.get(a, b) == 0 {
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
