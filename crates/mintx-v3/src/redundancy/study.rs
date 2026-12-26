//! Experimental only. Loaded by bench/v3_redundancy_study.py in private scratch.
use super::{Extender, Handle, Transcript, MAX_BRANCHES, STEP};
use std::collections::HashSet;

fn oriented(path: &[Handle], reverse: bool) -> Vec<Handle> {
    if reverse {
        path.iter().rev().map(|h| h.rev()).collect()
    } else {
        path.to_vec()
    }
}

impl Extender<'_> {
    // Caller has checked the entire ungapped window for exactly one mismatch.
    pub(super) fn weak_subwalk(
        &self,
        short: &Transcript,
        long: &Transcript,
        reverse: bool,
        start: usize,
    ) -> bool {
        let g = self.graph;
        let n = short.sequence.len();
        let extra = long.sequence.len() - n;
        if start != 0 && start != extra {
            return false;
        }

        // Walk from the common end. Reject repeats and bridges, including
        // sequence-only bridges not counted in Transcript::bridges.
        let a = oriented(&short.path, reverse ^ (start != 0));
        let b = oriented(&long.path, start != 0);
        for path in [&a, &b] {
            let mut seen = HashSet::new();
            if path
                .iter()
                .any(|&h| !seen.insert(h.index()) || self.bridges.next(h).is_some())
            {
                return false;
            }
        }

        // Replace exactly one compact arm between the same oriented flanks.
        // Do not realign exons, accept terminal forks or skip graph segments.
        let i = a.iter().zip(&b).take_while(|(x, y)| x == y).count();
        if i == 0 || i + 1 >= a.len() || i >= b.len() {
            return false;
        }
        let minor = a[i];
        let span = g.span(minor);
        if !(g.k + 1..=g.k + 2 * STEP).contains(&span)
            || g.segment(minor).mass > 2 * span as u64
            || !(1..=2).contains(&self.support.fragments(minor))
            || b.iter().any(|h| h.index() == minor.index())
        {
            return false;
        }
        let Some(width) = b[i..].iter().position(|&h| h == a[i + 1]) else {
            return false;
        };
        let end = i + width;
        let tail = &a[i + 1..];
        let junction = end + tail.len();
        if !(1..=MAX_BRANCHES).contains(&width)
            || junction >= b.len()
            || b[end..junction] != *tail
            || b[i..end].iter().map(|&h| g.span(h)).sum::<usize>() != span
        {
            return false;
        }

        // Local depth alone can reflect a shared exon. Require repeated
        // links across every rival junction and into the short extension.
        b[i..end]
            .iter()
            .all(|&h| g.segment(h).mass >= 8 * g.span(h) as u64)
            && b[i - 1..=end]
                .windows(2)
                .all(|w| self.support.get(w[0], w[1]) >= 4)
            && self.support.get(b[junction - 1], b[junction]) >= 2
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::*;
    use crate::graph::Builder;

    // A single substitution between two common segments. A second fork
    // near the end lets the major walk continue by a few more bases.
    fn check(len: usize, copies: usize, votes: u32, links: usize, extra: usize, remove: bool) {
        let mut state = 919u64;
        let major: Vec<_> = (0..len)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect();
        let variant = |i| {
            let mut seq = major.clone();
            seq[i] = if seq[i] == b'A' { b'C' } else { b'A' };
            seq
        };
        let minor = variant(230);
        let mut fork = major.clone();
        for b in &mut fork[len - extra..] {
            *b = mintx_kmer::complement_base(*b);
        }
        let mut builder = Builder::new(25);
        for (read, count) in [(&major, copies - 1), (&minor, 2), (&fork, 1)] {
            for _ in 0..count {
                builder.add_read(read).unwrap();
                builder.fragments.finish_fragment();
            }
        }
        let (graph, fragments) = builder.finish();
        let (g, _, _) = Compact::build(graph, fragments.tails);
        let n = g.segments.len();
        let weak = (0..n)
            .map(Handle::new)
            .find(|&h| g.span(h) > g.k && g.segment(h).mass == 2 * g.span(h) as u64)
            .unwrap();
        let weak = if g.outgoing(g.end(g.outgoing(g.end(weak))[0])).is_empty() {
            weak.rev()
        } else {
            weak
        };
        let left = g.outgoing(g.end(weak.rev()))[0].rev();
        let right = g.outgoing(g.end(weak))[0];
        let strong = *g
            .outgoing(g.end(left))
            .iter()
            .find(|&&h| h != weak)
            .unwrap();
        let last = *g
            .outgoing(g.end(right))
            .iter()
            .max_by_key(|&&h| g.segment(h).mass)
            .unwrap();
        assert_eq!(
            g.segment(strong).mass,
            copies as u64 * g.span(strong) as u64
        );
        assert_eq!(g.span(last) > 40, extra > 40);
        let mut counter = links::Counter::new(n);
        for (a, b, count) in [(left, strong, links), (strong, right, 4), (right, last, 2)] {
            for _ in 0..count {
                counter.add(key(a, b));
            }
        }
        let mut audit = Audit::default();
        let mut walker = Extender {
            graph: &g,
            audit: &mut audit,
            support: Support {
                segments: vec![SegmentVotes::default(); n],
                links: counter.finish(),
                ..Support::default()
            },
            bridges: Bridges::default(),
            on_path: vec![false; n],
            path: Vec::new(),
        };
        walker.support.segments[weak.index()].total = votes;
        for reverse_short in [false, true] {
            for reverse_long in [false, true] {
                let mut make = |path: &[Handle], reverse| {
                    walker.path = super::oriented(path, reverse);
                    let (sequence, mass, bridges) = walker.spell();
                    Transcript {
                        sequence,
                        mass,
                        bridges,
                        path: walker.path.clone(),
                    }
                };
                let short = make(&[left, weak, right], reverse_short);
                let long = make(&[left, strong, right, last], reverse_long);
                assert_eq!(short.sequence.len() < 500, len < 500);
                let mut tx = vec![short, long];
                walker.remove_redundant_walks(&mut tx, 0, true);
                assert_eq!(tx.len(), 2, "rescues are witnesses only");
                walker.remove_redundant_walks(&mut tx, 1, true);
                assert_eq!(tx.len(), if remove { 1 } else { 2 });
                assert!(tx
                    .last()
                    .unwrap()
                    .path
                    .iter()
                    .any(|h| h.index() == strong.index()));
            }
        }
    }

    #[test]
    fn short_extension_needs_local_depth_and_fragment_links_on_both_strands() {
        check(800, 8, 2, 4, 16, true);
        check(800, 7, 2, 4, 16, false);
        check(800, 8, 2, 3, 16, false);
        check(800, 8, 3, 4, 16, false);
        check(800, 8, 0, 4, 16, false);
    }

    #[test]
    fn preserve_short_rna_and_distinct_boundaries() {
        check(495, 8, 2, 4, 16, false);
        check(800, 8, 2, 4, 80, false);
    }
}
