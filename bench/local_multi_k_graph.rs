//! Directed, read-only edges. Exhaust the bounded search even after finding a path.
use super::{words, Dna, RIM};
use std::collections::{HashMap, HashSet};

const MAX_GAP: usize = 200;
const MAX_VISITS: usize = 4096;
const MAX_FORKS: usize = 8;

#[derive(Default)]
struct Node {
    out: u8,
    incoming: bool,
}

struct Graph {
    k: usize,
    mask: u64,
    nodes: HashMap<u64, Node>,
}

impl Graph {
    fn new(k: usize) -> Graph {
        Graph {
            k,
            mask: (1 << (2 * (k - 1))) - 1,
            nodes: HashMap::new(),
        }
    }
    fn add(&mut self, seq: &[u8]) {
        words(seq, self.k, |_, f, r| {
            for w in [f, r] {
                self.nodes.entry(w >> 2).or_default().out |= 1 << (w & 3);
                self.nodes.entry(w & self.mask).or_default().incoming = true;
            }
        });
    }
}

type Failure = &'static str;
#[derive(Default)]
struct Search {
    visits: usize,
    active: HashSet<u64>,
    path: Dna,
    found: Option<Dna>,
}

impl Search {
    fn walk(&mut self, graph: &Graph, u: u64, goal: u64, forks: usize) -> Result<(), Failure> {
        self.visits += 1;
        if self.visits > MAX_VISITS {
            return Err("complex");
        }
        if !self.active.insert(u) {
            return Err("cycle");
        }
        if u == goal {
            if self.found.replace(self.path.clone()).is_some() {
                return Err("multiple");
            }
        } else if self.path.len() < graph.k - 1 + 2 * RIM + MAX_GAP {
            let mask = graph.nodes[&u].out;
            let branches = forks + usize::from(mask.count_ones() > 1);
            if branches > MAX_FORKS {
                return Err("complex");
            }
            for b in 0..4 {
                if mask & (1 << b) != 0 {
                    self.path.push(b"ACGT"[b]);
                    self.walk(graph, ((u << 2) | b as u64) & graph.mask, goal, branches)?;
                    self.path.pop();
                }
            }
        }
        self.active.remove(&u);
        Ok(())
    }
}

fn pack(s: &[u8]) -> u64 {
    let mut x = None;
    words(s, s.len(), |_, f, _| x = Some(f));
    x.unwrap()
}

pub fn reconstruct<'a>(
    left: &[u8],
    right: &[u8],
    k: usize,
    reads: impl Iterator<Item = &'a Dna>,
) -> Result<Dna, Failure> {
    let n = k - 1;
    let cut = left.len() - RIM;
    let start = pack(&left[cut - n..cut]);
    let goal = pack(&right[RIM..RIM + n]);
    if start == goal {
        return Err("cycle");
    }
    let mut graph = Graph::new(k);
    for r in reads {
        graph.add(r);
    }
    if !graph.nodes.get(&start).is_some_and(|v| v.out != 0)
        || !graph.nodes.get(&goal).is_some_and(|v| v.incoming)
    {
        return Err("absent");
    }
    let mut search = Search::default();
    search.walk(&graph, start, goal, 0)?;
    let path = search.found.ok_or("disconnected")?;
    if path.len() < RIM + n {
        return Err("overlap");
    }
    let seq = [&left[..cut], &path, &right[RIM + n..]].concat();
    if !seq.starts_with(left) || !seq.ends_with(right) {
        return Err("discordant");
    }
    Ok(seq)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::random;

    #[test]
    fn exact_overlap_still_requires_observed_crossings() {
        let seq = random(400);
        let (a, b) = (&seq[..215], &seq[185..]);
        assert_eq!(reconstruct(a, b, 25, [].into_iter()), Err("absent"));
        assert_eq!(reconstruct(a, b, 25, [&seq].into_iter()), Ok(seq.clone()));
        assert_eq!(
            reconstruct(&seq[..220], &seq[180..], 25, [&seq].into_iter()),
            Err("overlap")
        );
    }

    #[test]
    fn bubble_and_parent_mismatch_are_not_resolved_by_choice_of_walk() {
        let seq = random(440);
        let mut other = seq.clone();
        other[210] = super::super::complement(other[210]);
        let (a, b) = (&seq[..200], &seq[240..]);
        assert_eq!(
            reconstruct(a, b, 23, [&seq, &other].into_iter()),
            Err("multiple")
        );
        assert_eq!(
            reconstruct(&seq[..212], b, 23, [&other].into_iter()),
            Err("discordant")
        );
    }

    #[test]
    fn cycles_and_exhaustion_reject() {
        let seq = vec![b'A'; 200];
        assert_eq!(
            reconstruct(&seq, &seq, 19, [&seq].into_iter()),
            Err("cycle")
        );
        let mut g = Graph::new(19);
        g.add(&seq);
        let mut s = Search::default();
        assert_eq!(s.walk(&g, 0, 2, 0), Err("cycle"));
        let mut s = Search {
            visits: MAX_VISITS,
            ..Default::default()
        };
        assert_eq!(s.walk(&g, 0, 2, 0), Err("complex"));
        g.add(b"AAAAAAAAAAAAAAAAAAC");
        assert_eq!(Search::default().walk(&g, 0, 2, MAX_FORKS), Err("complex"));
    }

    #[test]
    fn gap_bound_is_inclusive() {
        let seq = random(640);
        for gap in [200, 201] {
            let r = reconstruct(&seq[..200], &seq[200 + gap..], 27, [&seq].into_iter());
            assert_eq!(r.is_ok(), gap == 200);
        }
    }
}
