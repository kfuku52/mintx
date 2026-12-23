//! Pair two arms of a shared run without introducing any new adjacency.
//! Evidence for each junction separately does not phase the two arms.
use std::borrow::Cow;
use std::collections::{BTreeMap, HashSet};

use super::{
    coding::complete_aa, key, Extender, Handle, Transcript, MAX_BRANCHES, MAX_CONTEXT,
    MAX_CONTEXT_BASES,
};
use crate::representatives::translated_span;
use crate::Config;

// Total number of steps away from the immediate flanks, across both sides.
const MAX_OUTER_STEPS: usize = 4;

struct Candidate {
    pair: (Handle, Handle),
    outer: bool,
    aa: usize,
    tx: Transcript,
}

struct Site<'a> {
    source: &'a Transcript,
    path: Cow<'a, [Handle]>,
    start: usize,
}

impl<'a> Site<'a> {
    fn new(source: &'a Transcript, pos: usize, mid: Handle) -> Self {
        let path = &source.path;
        if path[pos] == mid {
            Self {
                source,
                path: Cow::Borrowed(path),
                start: pos,
            }
        } else {
            Self {
                source,
                path: Cow::Owned(path.iter().rev().map(|h| h.rev()).collect()),
                start: path.len() - pos - 1,
            }
        }
    }
}

#[derive(Default)]
struct Winner {
    aa: usize,
    tx: Option<Transcript>,
}

impl Winner {
    fn consider(&mut self, aa: usize, tx: Transcript) {
        if aa > self.aa {
            self.aa = aa;
            self.tx = Some(tx);
        } else if aa == self.aa && self.tx.as_ref().is_some_and(|t| t.sequence != tx.sequence) {
            // Repeated observations of one spelling are not a tie.
            self.tx = None;
        }
    }
}

impl Extender<'_> {
    pub(super) fn rephase_orfs(&mut self, paths: &mut Vec<Transcript>, config: &Config) {
        let g = self.graph;
        let mut sites = Vec::new();
        for (id, tx) in paths.iter().enumerate() {
            if tx.path.len() < 2
                || tx
                    .path
                    .windows(2)
                    .any(|w| self.bridges.next(w[0]).is_some())
                || !simple(&tx.path, &mut self.on_path)
            {
                continue;
            }
            for (i, &h) in tx.path.iter().enumerate() {
                for mid in [h, h.rev()] {
                    if (2..=MAX_BRANCHES).contains(&g.outgoing(g.end(mid.rev())).len()) {
                        sites.push((mid, id, i));
                    }
                }
            }
        }
        sites.sort_unstable();
        let mut direct = BTreeMap::<_, Winner>::new();
        let mut outer = BTreeMap::<_, Winner>::new();
        for group in sites.chunk_by(|a, b| a.0 == b.0) {
            // Bound work at repeats independently of graph degree.
            if !(2..=2 * MAX_BRANCHES).contains(&group.len()) {
                continue;
            }
            let arms: Vec<_> = group
                .iter()
                .map(|&(mid, id, i)| Site::new(&paths[id], i, mid))
                .collect();
            for left in &arms {
                for right in &arms {
                    if let Some(candidate) = self.recombine(left, right, config) {
                        let best = if candidate.outer {
                            &mut outer
                        } else {
                            &mut direct
                        };
                        best.entry(candidate.pair)
                            .or_default()
                            .consider(candidate.aa, candidate.tx);
                    }
                }
            }
        }
        drop(sites);

        // Preserve the previous catalog and its order. A direct winner
        // can rule out an outer pairing but never seed a second switch.
        Self::append_novel(paths, direct);
        Self::append_novel(paths, outer);
    }

    fn append_novel(paths: &mut Vec<Transcript>, mut best: BTreeMap<(Handle, Handle), Winner>) {
        if best.is_empty() {
            return;
        }
        // A third path may already use the pair, even via a different
        // interior or on the opposite strand. Index only finalist arms.
        let starts: HashSet<_> = best.keys().flat_map(|&(a, b)| [a, b.rev()]).collect();
        for tx in paths.iter() {
            for (i, &a) in tx.path.iter().enumerate() {
                if starts.contains(&a) {
                    for &b in &tx.path[i + 1..] {
                        best.remove(&key(a, b));
                    }
                }
            }
        }
        // The ordered map fixes output order. Never reuse an addition as
        // the source of a second switch.
        let mut seen = HashSet::new();
        for tx in best.into_values().filter_map(|v| v.tx) {
            if seen.insert(tx.path.clone()) {
                paths.push(tx);
            }
        }
    }

    /// A fragment may skip a short flank in the gap between mates. Look
    /// outwards on the retained paths, requiring support for every step
    /// and one pair of anchors. Never sum votes over overlapping pairs.
    fn outer_link(&self, left: &[Handle], right: &[Handle], span: usize, discount: u32) -> bool {
        let g = self.graph;
        let anchor =
            |h| g.span(h) > g.k && g.support(h) >= 2 && !g.segment(h).repeated_starts_only();
        let mut left_span = span;
        for (i, &a) in left.iter().rev().take(MAX_OUTER_STEPS + 1).enumerate() {
            if i > 0 {
                let next = left[left.len() - i];
                left_span += g.span(next);
                if left_span > MAX_CONTEXT_BASES || self.support.get(a, next) < 2 {
                    break;
                }
            }
            if !anchor(a.rev()) {
                continue;
            }
            let mut between = left_span;
            for (j, &b) in right.iter().take(MAX_OUTER_STEPS + 1 - i).enumerate() {
                if j > 0 {
                    let prev = right[j - 1];
                    between += g.span(prev);
                    if between > MAX_CONTEXT_BASES || self.support.get(prev, b) < 2 {
                        break;
                    }
                }
                if i + j == 0 || !anchor(b) {
                    continue;
                }
                let votes = self.support.get(a, b);
                if votes >= 2
                    && votes
                        > discount
                            .max(g.discounted_starts(a.rev()))
                            .max(g.discounted_starts(b))
                {
                    return true;
                }
            }
        }
        false
    }

    fn recombine(
        &mut self,
        left: &Site<'_>,
        right: &Site<'_>,
        config: &Config,
    ) -> Option<Candidate> {
        let g = self.graph;
        let (x, i) = (&left.path, left.start);
        let (y, j) = (&right.path, right.start);
        if i == 0 || j + 1 == y.len() || (j > 0 && x[i - 1] == y[j - 1]) {
            return None;
        }
        // x: ... a [shared] ...   y: ... [shared] b ...
        // Use the entire common run, not an arbitrary matching subpath.
        let mut n = 0;
        let mut span = 0;
        while i + n < x.len() && j + n < y.len() && x[i + n] == y[j + n] {
            span += g.span(x[i + n]);
            n += 1;
            if n > MAX_CONTEXT || span > MAX_CONTEXT_BASES {
                return None;
            }
        }
        let a = x[i - 1];
        let b = *y.get(j + n)?;
        if a.index() >= b.index()
            || !(2..=MAX_BRANCHES).contains(&g.outgoing(g.end(y[j + n - 1])).len())
            || x[i..].contains(&b)
            || y[..j].contains(&a)
        {
            return None;
        }
        if g.support(a.rev()).min(g.support(b)) < 2
            || g.segment(a).repeated_starts_only()
            || g.segment(b).repeated_starts_only()
        {
            return None;
        }
        let votes = self.support.get(a, b);
        let discount = g.discounted_starts(a.rev()).max(g.discounted_starts(b));
        let outer = votes < 2;
        if outer {
            // A more distant pair may be shared between isoforms. Do not
            // challenge two directly witnessed source pairings with it.
            if (j > 0
                && self.support.get(y[j - 1], b) > 0
                && x.get(i + n).is_some_and(|&c| self.support.get(a, c) > 0))
                || !self.outer_link(&x[..i], &y[j + n..], span, discount)
            {
                return None;
            }
        } else if votes <= discount
            // Short flanks need links from the next segment out.
            || (g.span(a) <= g.k && (i < 2 || self.support.get(x[i - 2], b) < 2))
            || (g.span(b) <= g.k && self.support.get(a, *y.get(j + n + 1)?) < 2)
        {
            return None;
        }
        self.path.clear();
        self.path.extend_from_slice(&x[..i]);
        self.path.extend_from_slice(&y[j..]);
        if self.path[i - 1..=i + n]
            .windows(2)
            .any(|w| self.support.get(w[0], w[1]) < 2)
            || !simple(&self.path, &mut self.on_path)
            || !self.witnessed_with_outer_link(outer.then_some((a, b)))
        {
            return None;
        }
        let (sequence, mass, bridges) = self.spell();
        if sequence.len() < config.min_len || !self.supported((sequence.len() - g.k) as u64, mass) {
            return None;
        }
        let code = config.genetic_code;
        let starts = config.orf_starts.unwrap_or_else(|| code.default_starts());
        let (_, coding) = translated_span(&sequence, code, starts)?;
        let aa = coding.len() / 3;
        // The shared region includes its initial k-mer. Count at least k
        // translated bases unique to each retained side, excluding the stop.
        let start: usize = x[..i].iter().map(|&h| g.span(h)).sum();
        let end = start + g.k + span;
        if coding.start + g.k > start
            || coding.end < end + g.k
            || coding.len() < 2 * (sequence.len() - coding.len())
            || aa <= complete_aa(&left.source.sequence, config)
            || aa <= complete_aa(&right.source.sequence, config)
        {
            return None;
        }
        Some(Candidate {
            pair: (a, b),
            outer,
            aa,
            tx: Transcript {
                sequence,
                path: self.path.clone(),
                mass,
                bridges,
            },
        })
    }
}

fn simple(path: &[Handle], visited: &mut [bool]) -> bool {
    let unique = path
        .iter()
        .all(|h| !std::mem::replace(&mut visited[h.index()], true));
    for h in path {
        visited[h.index()] = false;
    }
    unique
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tied_rephasing_needs_a_strictly_better_winner() {
        let tx = |base| Transcript {
            sequence: vec![base],
            path: Vec::new(),
            mass: 0,
            bridges: 0,
        };
        let mut best = Winner::default();
        best.consider(110, tx(b'A'));
        best.consider(110, tx(b'A'));
        assert!(best.tx.is_some());
        best.consider(110, tx(b'T'));
        best.consider(110, tx(b'A'));
        best.consider(109, tx(b'C'));
        assert!(best.tx.is_none());
        best.consider(111, tx(b'G'));
        assert_eq!(best.tx.unwrap().sequence, b"G");
    }

    #[test]
    fn repeated_segments_on_either_strand_disqualify_only_that_path() {
        let mut visited = vec![false; 3];
        let [a, b, c] = [0, 1, 2].map(Handle::new);
        assert!(!simple(&[a, b, a.rev(), c], &mut visited));
        assert!(simple(&[a, b.rev(), c], &mut visited));
        assert!(!simple(&[c, b, c], &mut visited));
        assert_eq!(visited, [false; 3]);
    }
}
