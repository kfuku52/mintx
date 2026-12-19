//! Remove local alternatives, not all low-count edges. An isolated chain of
//! singleton observations may be the only evidence for a weakly expressed exon.
use crate::graph::{Graph, Handle, STEP};

#[derive(Debug, Default)]
pub(crate) struct Pruned {
    pub low_fraction: usize,
    pub tips: usize,
    pub bubbles: usize,
    pub crossovers: usize,
}

#[derive(Clone, Copy)]
struct Arm {
    first: Handle,
    end: Handle,
    span: usize,
    mass: u64,
    peak: u32,
}

impl Arm {
    fn coverage(&self) -> f64 {
        self.mass as f64 / self.span as f64
    }
}

impl Graph {
    /// In very abundant transcripts even an error can be observed repeatedly.
    /// Compare a branch only to a competing extension at the same position.
    /// Preserve well-supported alternatives regardless of the depth ratio.
    fn prune_low_fraction(&mut self, forks: &[Handle]) -> usize {
        const RATIO: u32 = 20;
        const MAX_MINOR: u32 = 15;
        let mut weak = Vec::new();
        for &v in forks {
            let highest = self.outgoing(v).map(|e| self.count(e)).max().unwrap();
            let limit = MAX_MINOR.min(highest / RATIO);
            if limit != 0 {
                weak.extend(self.outgoing(v).filter(|&e| self.count(e) <= limit));
            }
        }
        // Decide from the original counts on both strands, then unlink each
        // transition once even if both endpoints nominated it.
        let mut removed = 0;
        for edge in weak {
            if self.count(edge) != 0 {
                self.remove(edge);
                removed += 1;
            }
        }
        removed
    }

    fn arm(&self, first: Handle, limit: usize) -> Arm {
        let mut edge = first;
        let mut span = 0;
        let mut mass = 0;
        let mut peak = 0;
        loop {
            let count = self.count(edge);
            let gap = self.gap(edge);
            span += gap;
            mass += gap as u64 * u64::from(count);
            peak = peak.max(count);
            let end = self.end(edge);
            if span >= limit || !self.linear(end) {
                return Arm {
                    first,
                    end,
                    span,
                    mass,
                    peak,
                };
            }
            edge = self.first(end);
        }
    }

    fn preferred_sequence(&self, mut edge: Handle, span: usize) -> Vec<u8> {
        let mut seq = Vec::with_capacity(span + STEP);
        while seq.len() < span {
            self.append(edge, &mut seq);
            let Some(next) = self.outgoing(self.end(edge)).max_by_key(|&e| self.count(e)) else {
                break;
            };
            edge = next;
        }
        seq.truncate(span);
        seq
    }

    fn similar(&self, a: Arm, b: Arm) -> bool {
        let x = self.preferred_sequence(a.first, a.span);
        let y = self.preferred_sequence(b.first, a.span);
        x.len() == y.len() && x.iter().zip(y).filter(|(p, q)| **p != *q).count() <= 1 + a.span / 25
    }

    fn weak_tip(&self, a: Arm, main: Arm) -> bool {
        let count = self.count(a.first);
        let other = self.count(main.first);
        // One substitution affects a full k-window and can create a short
        // fork. Longer competing ends need evidence of low depth or a close
        // sequence match to avoid trimming distinct transcript ends.
        let short = a.span <= self.k + STEP
            && count <= 2
            && (main.span >= a.span || other > count || self.first(main.end) != Handle::NONE);
        let shallow = a.span <= 2 * (self.k + STEP) && a.coverage() <= 1.5 && other >= 4;
        short || shallow || (other / 2 >= count && self.similar(a, main))
    }

    /// One extra base shifts all downstream comparisons. Compare the two
    /// arms up to their common end instead of extending the shorter one
    /// past the merge to make its length match.
    fn single_indel(&self, a: Arm, b: Arm) -> bool {
        if a.span.abs_diff(b.span) != 1 {
            return false;
        }
        let (a, b) = if a.span < b.span { (a, b) } else { (b, a) };
        let shorter = self.preferred_sequence(a.first, a.span);
        let longer = self.preferred_sequence(b.first, b.span);
        let same = shorter
            .iter()
            .zip(&longer)
            .take_while(|(x, y)| x == y)
            .count();
        shorter[same..] == longer[same + 1..]
    }

    fn minor_bubble(&self, a: Arm, b: Arm, limit: usize) -> bool {
        a.end == b.end
            && a.span.abs_diff(b.span) <= 2
            && b.span < limit
            && (b.coverage() >= a.coverage() * 3.0
                || (self.count(a.first) <= 2 && a.span <= self.k + 2 * STEP + 2))
            && (self.similar(a, b) || self.single_indel(a, b))
    }

    fn remove_arm(&mut self, arm: Arm) {
        let mut remaining = arm.span;
        let mut edge = arm.first;
        // A hairpin can meet an already removed mirror edge. Never continue
        // beyond the measured arm even if the junction becomes linear.
        while remaining > 0 && edge != Handle::NONE && self.count(edge) != 0 {
            let next = self.first(self.end(edge));
            remaining -= self.gap(edge);
            self.remove(edge);
            edge = next;
        }
    }

    pub fn simplify(&mut self) -> Pruned {
        let mut forks = self.states().filter(|&v| self.fork(v)).collect::<Vec<_>>();
        let mut stats = Pruned {
            low_fraction: self.prune_low_fraction(&forks),
            ..Pruned::default()
        };
        forks.retain(|&v| self.fork(v));
        let mut arms = Vec::new();
        let limit = 3 * self.k + 2 * STEP;
        // Pruning can expose new tips, but cannot create new forks. Revisit
        // the shrinking fork list, bounding work on highly repetitive hubs.
        for _ in 0..20 {
            let mut changed = false;
            for &v in &forks {
                if !self.fork(v) {
                    continue;
                }
                arms.clear();
                arms.extend(self.outgoing(v).map(|edge| self.arm(edge, limit)));
                arms.sort_by_key(|a| (self.count(a.first), a.mass, a.span));
                let main = arms[arms.len() - 1];
                for (i, &a) in arms[..arms.len() - 1].iter().enumerate() {
                    if a.span >= limit {
                        continue;
                    }
                    if self.first(a.end) == Handle::NONE {
                        if !self.weak_tip(a, main) {
                            continue;
                        }
                        stats.tips += 1;
                    } else if arms[i + 1..]
                        .iter()
                        .any(|&b| self.minor_bubble(a, b, limit))
                    {
                        stats.bubbles += 1;
                    } else if a.span <= self.k + 2 * STEP + 5
                        && a.peak == 1
                        && self.count(main.first) >= 6
                        && self.outgoing(a.end.rev()).any(|x| self.count(x) >= 6)
                    {
                        stats.crossovers += 1;
                    } else {
                        continue;
                    }
                    self.remove_arm(a);
                    changed = true;
                    break;
                }
            }
            if !changed {
                break;
            }
            forks.retain(|&v| self.fork(v));
        }
        stats
    }
}
