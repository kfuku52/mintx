//! Remove local alternatives, not all low-count edges. An isolated chain of
//! singleton observations may be the only evidence for a weakly expressed exon.
use crate::graph::{Graph, Handle, STEP};

#[derive(Debug, Default, Eq, PartialEq)]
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
    count: u32,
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
    fn prune_low_fraction(&mut self, forks: &[Handle]) -> anyhow::Result<usize> {
        const RATIO: u32 = 20;
        const MAX_MINOR: u32 = 15;
        let mut weak = Vec::new();
        for (i, &v) in forks.iter().enumerate() {
            if i % 1024 == 0 {
                self.checkpoint()?;
            }
            let highest = self.outgoing(v).map(|e| self.count(e)).max().unwrap();
            let limit = MAX_MINOR.min(highest / RATIO);
            if limit != 0 {
                weak.extend(self.outgoing(v).filter(|&e| self.count(e) <= limit));
            }
        }
        // Decide from the original counts on both strands, then unlink each
        // transition once even if both endpoints nominated it.
        let mut removed = 0;
        for (i, edge) in weak.into_iter().enumerate() {
            if i % 1024 == 0 {
                self.checkpoint()?;
            }
            if self.count(edge) != 0 {
                self.remove(edge);
                removed += 1;
            }
        }
        Ok(removed)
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
                    count: self.count(first),
                };
            }
            edge = self.first(end);
        }
    }
}

/// The graph only loses edges. An edit to a linear arm must first
/// touch its start or end. Remember the vertices read outside those arms
/// as well, so later passes can skip forks whose decision cannot change.
struct Fork {
    vertex: Handle,
    watch: Vec<Handle>,
}

impl Fork {
    fn new(vertex: Handle) -> Self {
        Self {
            vertex,
            watch: Vec::new(),
        }
    }

    fn unchanged(&self, edited: &[u8], pass: u8) -> bool {
        edited[self.vertex.index()] < pass - 1
            && self.watch.iter().all(|v| edited[v.index()] < pass - 1)
    }

    /// Starting with the given edge, require min_count on each continuation.
    /// Callers that only need bases can truncate the final edge.
    fn preferred_path(
        &mut self,
        g: &Graph,
        arm: Arm,
        span: usize,
        min_count: u32,
    ) -> (Vec<u8>, Handle) {
        let mut edge = arm.first;
        let mut seq = Vec::with_capacity(span + STEP);
        loop {
            g.append(edge, &mut seq);
            if seq.len() >= span {
                break;
            }
            let end = g.end(edge);
            // A shorter alternative can continue beyond its measured
            // arm. A later edit to that continuation can change the match.
            if seq.len() > arm.span {
                self.watch.push(end);
            }
            let Some(next) = g.outgoing(end).max_by_key(|&e| g.count(e)) else {
                break;
            };
            if g.count(next) < min_count {
                break;
            }
            edge = next;
        }
        (seq, edge)
    }

    fn preferred_sequence(&mut self, g: &Graph, arm: Arm, span: usize) -> Vec<u8> {
        let (mut seq, _) = self.preferred_path(g, arm, span, 1);
        seq.truncate(span);
        seq
    }

    fn similar(&mut self, g: &Graph, a: Arm, b: Arm) -> bool {
        let x = self.preferred_sequence(g, a, a.span);
        let y = self.preferred_sequence(g, b, a.span);
        x.len() == y.len() && x.iter().zip(y).filter(|(p, q)| **p != *q).count() <= 1 + a.span / 25
    }

    fn weak_tip(&mut self, g: &Graph, a: Arm, main: Arm) -> bool {
        let count = a.count;
        let other = main.count;
        // One substitution affects a full k-window and can create a short
        // fork. Longer competing ends need evidence of low depth or a close
        // sequence match to avoid trimming distinct transcript ends.
        let short = a.span <= g.k + STEP
            && count <= 2
            && (main.span >= a.span || other > count || g.first(main.end) != Handle::NONE);
        let shallow = a.span <= 2 * (g.k + STEP) && a.coverage() <= 1.5 && other >= 4;
        short || shallow || (other / 2 >= count && self.similar(g, a, main))
    }

    /// One extra base shifts all downstream comparisons. Compare the two
    /// arms up to their common end instead of extending the shorter one
    /// past the merge to make its length match.
    fn single_indel(&mut self, g: &Graph, a: Arm, b: Arm) -> bool {
        if a.span.abs_diff(b.span) != 1 {
            return false;
        }
        let (a, b) = if a.span < b.span { (a, b) } else { (b, a) };
        let shorter = self.preferred_sequence(g, a, a.span);
        let longer = self.preferred_sequence(g, b, b.span);
        let same = shorter
            .iter()
            .zip(&longer)
            .take_while(|(x, y)| x == y)
            .count();
        shorter[same..] == longer[same + 1..]
    }

    fn minor_bubble(&mut self, g: &Graph, a: Arm, b: Arm, limit: usize) -> bool {
        a.end == b.end
            && a.span.abs_diff(b.span) <= 2
            && b.span < limit
            && (b.coverage() >= a.coverage() * 3.0
                || (a.count <= 2 && a.span <= g.k + 2 * STEP + 2))
            && (self.similar(g, a, b) || self.single_indel(g, a, b))
    }

    /// A second fork can interrupt the main arm before a singleton
    /// substitution rejoins it. Require a supported path all the way to
    /// the same oriented vertex, without clipping the last edge.
    fn nested_bubble(&mut self, g: &Graph, a: Arm, main: Arm) -> bool {
        if a.peak != 1
            || a.span <= g.k
            || a.span > g.k + 2 * STEP + 5
            || main.span >= a.span
            || g.branch_support(main.first) < 2
        {
            return false;
        }
        let (y, last) = self.preferred_path(g, main, a.span, 2);
        if y.len() != a.span || g.end(last) != a.end || g.branch_support(last.rev()) < 2 {
            return false;
        }
        let x = self.preferred_sequence(g, a, a.span);
        let differences = x.iter().zip(&y).filter(|(p, q)| p != q).count();
        (1..=1 + a.span / 25).contains(&differences)
    }

    fn removable(&mut self, g: &Graph, arms: &mut Vec<Arm>, stats: &mut Pruned) -> Option<Arm> {
        let limit = 3 * g.k + 2 * STEP;
        arms.clear();
        arms.extend(g.outgoing(self.vertex).map(|edge| g.arm(edge, limit)));
        self.watch.clear();
        arms.sort_by_key(|a| (a.count, a.mass, a.span));
        let main = arms[arms.len() - 1];
        for (i, &a) in arms[..arms.len() - 1].iter().enumerate() {
            if a.span >= limit {
                continue;
            }
            if g.first(a.end) == Handle::NONE {
                if !self.weak_tip(g, a, main) {
                    continue;
                }
                stats.tips += 1;
            } else if arms[i + 1..]
                .iter()
                .any(|&b| self.minor_bubble(g, a, b, limit))
                || self.nested_bubble(g, a, main)
            {
                stats.bubbles += 1;
            } else if a.span <= g.k + 2 * STEP + 5
                && a.peak == 1
                && main.count >= 6
                && g.outgoing(a.end.rev()).any(|x| g.count(x) >= 6)
            {
                stats.crossovers += 1;
            } else {
                continue;
            }
            return Some(a);
        }
        // Only stable forks need a record. Removing an arm already
        // invalidates this fork by marking its start vertex.
        self.watch.extend(arms.iter().map(|a| a.end));
        None
    }
}

impl Graph {
    fn remove_arm(&mut self, arm: Arm, edited: &mut [u8], pass: u8) {
        let mut remaining = arm.span;
        let mut edge = arm.first;
        // A hairpin can meet an already removed mirror edge. Never continue
        // beyond the measured arm even if the junction becomes linear.
        while remaining > 0 && edge != Handle::NONE && self.count(edge) != 0 {
            let end = self.end(edge);
            edited[end.index()] = pass;
            let next = self.first(end);
            remaining -= self.gap(edge);
            self.remove(edge);
            edge = next;
        }
    }

    #[cfg(test)]
    pub fn simplify(&mut self) -> Pruned {
        self.simplify_parallel(1).unwrap()
    }

    pub fn simplify_parallel(&mut self, threads: usize) -> anyhow::Result<Pruned> {
        let parts = self.scan(threads, |graph, v, out| {
            for id in [v, v.rev()] {
                if graph.fork(id) {
                    out.push(id);
                }
            }
        })?;
        let forks = parts.into_iter().flatten().collect::<Vec<_>>();
        let mut stats = Pruned {
            low_fraction: self.prune_low_fraction(&forks)?,
            ..Pruned::default()
        };
        let mut active = Vec::new();
        for (i, v) in forks.into_iter().enumerate() {
            if i % 1024 == 0 {
                self.checkpoint()?;
            }
            if self.fork(v) {
                active.push(Fork::new(v));
            }
        }
        let mut forks = active;
        let mut arms = Vec::new();
        let mut edited = vec![0_u8; self.vertices()];
        // Keep the original vertex order and make edits immediately.
        // A fork can depend on changes both earlier in this pass and
        // later in the preceding pass. Pass one always visits every fork.
        for pass in 1..=20 {
            let mut changed = false;
            for (i, fork) in forks.iter_mut().enumerate() {
                if i % 1024 == 0 {
                    self.checkpoint()?;
                }
                if fork.unchanged(&edited, pass) || !self.fork(fork.vertex) {
                    continue;
                }
                if let Some(arm) = fork.removable(self, &mut arms, &mut stats) {
                    edited[fork.vertex.index()] = pass;
                    self.remove_arm(arm, &mut edited, pass);
                    changed = true;
                }
            }
            if !changed {
                break;
            }
            forks.retain(|f| edited[f.vertex.index()] != pass || self.fork(f.vertex));
        }
        Ok(stats)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Builder;

    const TEMPLATE: &[u8; 147] = b"TGGTATCGCCTTTAGCACGTAAATGTCATCAATAGACTCCGCCAGCTAG\
                                     GTGCACTCTAAGTCGGCTACCTCCCATTGACGCTCAGCAACATTCGCAT\
                                     AGGGCCTACGTATCATGACTCAGAGAGACCGGAACGGATATTACAACGA";

    #[test]
    fn preferred_path_stops_before_a_singleton_between_supported_ends() {
        let template = TEMPLATE;
        let mut builder = Builder::new(25);
        for read in [template.as_slice(), &template[..65], &template[80..]] {
            builder.add_read(read).unwrap();
        }
        let g = builder.finish().0;
        let starts = g
            .states()
            .filter(|&v| g.first(v) != Handle::NONE && g.first(v.rev()) == Handle::NONE)
            .collect::<Vec<_>>();
        assert_eq!(starts.len(), 2);
        for v in starts {
            let arm = g.arm(g.first(v), 1);
            assert_eq!(g.count(arm.first), 2);
            let mut fork = Fork::new(v);
            let (supported, last) = fork.preferred_path(&g, arm, 105, 2);
            assert_eq!(g.count(last), 2);
            assert_eq!(g.count(g.first(g.end(last))), 1);
            let ordinary = fork.preferred_sequence(&g, arm, 105);
            assert_eq!(ordinary.len(), 105);
            assert!(ordinary.starts_with(&supported));
        }
    }

    fn rescan(g: &mut Graph) -> Pruned {
        let forks = g.states().filter(|&v| g.fork(v)).collect::<Vec<_>>();
        let mut stats = Pruned {
            low_fraction: g.prune_low_fraction(&forks).unwrap(),
            ..Pruned::default()
        };
        let mut edits = vec![0; g.vertices()];
        let mut arms = Vec::new();
        for pass in 1..=20 {
            let mut changed = false;
            for &v in &forks {
                if !g.fork(v) {
                    continue;
                }
                if let Some(arm) = Fork::new(v).removable(g, &mut arms, &mut stats) {
                    g.remove_arm(arm, &mut edits, pass);
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        stats
    }

    #[test]
    fn nearby_substitutions_and_truncated_reads_match_full_rescans() {
        for k in (15..=31).step_by(2) {
            let graph = || {
                let mut builder = Builder::new(k);
                let template = TEMPLATE;
                for i in 0..18 {
                    let mut read = *template;
                    if i % 3 != 0 {
                        let j = 22 + i * 17 % 90;
                        read[j] = if read[j] == b'A' { b'T' } else { b'A' };
                    }
                    builder
                        .add_read(&read[i % 16..template.len() - i % 31])
                        .unwrap();
                }
                builder.finish().0
            };
            let (mut cached, mut full) = (graph(), graph());
            let expected = rescan(&mut full);
            assert!(expected.tips + expected.bubbles > 0, "k={k}, {expected:?}");
            assert_eq!(cached.simplify(), expected, "k={k}");
            for v in full.states() {
                assert!(cached.outgoing(v).eq(full.outgoing(v)), "k={k}, {v:?}");
            }
        }
    }
}
