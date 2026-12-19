//! Seed the longest uncovered segments and extend in both directions. Shared
//! exons may be reused by distinct isoforms. Only the current path is acyclic.
use std::cmp::Reverse;
use std::collections::HashMap;

use crate::compact::{Compact, Translation};
use crate::graph::{Fragments, Handle, STEP};

const MAX_FRAGMENT_SEGMENTS: usize = 64;
const MAX_EXTENSION: usize = 512;
const MAX_BRANCHES: usize = 8;
const MAX_CONTEXT: usize = 20;
const MAX_CONTEXT_BASES: usize = 600;
const PHASE_BASES: usize = 180;
const REJOIN_STEPS: usize = 8;
const REJOIN_BASES: usize = 2_000;
const MIN_OVERLAP: usize = 6;

#[derive(Default)]
struct Support {
    links: HashMap<(Handle, Handle), u32>,
}

pub(crate) fn key(a: Handle, b: Handle) -> (Handle, Handle) {
    (a, b).min((b.rev(), a.rev()))
}

impl Support {
    fn build(reads: Fragments, translation: Translation) -> Self {
        let mut support = Self::default();
        let mut path = Vec::new();
        let mut mirrored = Vec::new();
        for steps in reads.iter() {
            path.clear();
            let mut fold = false;
            for segment in steps.iter().filter_map(|&x| translation.get(x)) {
                if !path.contains(&segment) {
                    fold |= path.contains(&segment.rev());
                    path.push(segment);
                    if path.len() > MAX_FRAGMENT_SEGMENTS {
                        break;
                    }
                }
            }
            // Dense repeats are not persuasive linking evidence. Bound both
            // runtime and the number of votes any one fragment can cast.
            if path.len() > MAX_FRAGMENT_SEGMENTS {
                continue;
            }
            mirrored.clear();
            for (i, &a) in path.iter().enumerate() {
                for &b in &path[i + 1..] {
                    let pair = key(a, b);
                    if fold {
                        mirrored.push(pair);
                    } else {
                        support.add(pair);
                    }
                }
            }
            if fold {
                mirrored.sort_unstable();
                mirrored.dedup();
                for &pair in &mirrored {
                    support.add(pair);
                }
            }
        }
        support
    }

    fn add(&mut self, pair: (Handle, Handle)) {
        let count = self.links.entry(pair).or_default();
        *count = count.saturating_add(1);
    }

    fn get(&self, a: Handle, b: Handle) -> u32 {
        self.links.get(&key(a, b)).copied().unwrap_or(0)
    }

    /// Close only dead ends with a co-observed continuation, an exact
    /// overlap, and no other viable partner at either end.
    fn bridges(&self, graph: &Compact) -> Bridges {
        let mut choices = HashMap::new();
        let mut left = Vec::new();
        let mut right = Vec::new();
        for &(a, b) in self.links.keys() {
            if a.index() == b.index()
                || !graph.outgoing(graph.end(a)).is_empty()
                || !graph.outgoing(graph.end(b.rev())).is_empty()
            {
                continue;
            }
            left.clear();
            right.clear();
            graph.append(a, 0, &mut left);
            graph.append(b, 0, &mut right);
            let max = (graph.k + 2 * STEP).min(left.len().min(right.len()).saturating_sub(10));
            let Some(n) = (MIN_OVERLAP..=max)
                .rev()
                .find(|&n| left[left.len() - n..] == right[..n])
            else {
                continue;
            };
            for (x, y) in [(a, b), (b.rev(), a.rev())] {
                choices
                    .entry(x)
                    .and_modify(|v| *v = None)
                    .or_insert(Some((y, n)));
            }
        }
        let mut bridges = Bridges::default();
        for (&x, &candidate) in &choices {
            if let Some((y, n)) = candidate {
                if choices.get(&y.rev()) == Some(&Some((x.rev(), n))) {
                    bridges.0.insert(x, (y, n));
                }
            }
        }
        bridges
    }
}

#[derive(Default)]
pub(crate) struct Bridges(HashMap<Handle, (Handle, usize)>);

impl Bridges {
    pub fn next(&self, edge: Handle) -> Option<(Handle, usize)> {
        self.0.get(&edge).copied()
    }

    pub fn len(&self) -> usize {
        self.0.len() / 2
    }
}

pub(crate) struct Transcript {
    pub sequence: Vec<u8>,
    pub path: Vec<Handle>,
    pub mass: u64,
    pub bridges: usize,
}

pub(crate) struct Assembly {
    pub transcripts: Vec<Transcript>,
    pub links: usize,
    pub bridges: Bridges,
}

struct Extender<'a> {
    graph: &'a Compact,
    support: Support,
    bridges: Bridges,
    on_path: Vec<bool>,
    path: Vec<Handle>,
}

impl Extender<'_> {
    /// More distant co-observations distinguish paths that share the last
    /// exon. Local depth breaks ties between equally witnessed extensions.
    fn score(&self, edge: Handle) -> (u64, u32, u64) {
        let mut support = 0;
        let mut distance = 0;
        for (i, &past) in self.path.iter().rev().take(MAX_CONTEXT).enumerate() {
            let weight = if i == 0 { 1 } else { 3 };
            support += u64::from(self.support.get(past, edge)) * weight;
            distance += self.graph.span(past);
            if distance > MAX_CONTEXT_BASES {
                break;
            }
        }
        (
            support,
            self.graph.support(edge),
            self.graph.segment(edge).mass,
        )
    }

    fn strongest_other(&self, edges: &[Handle], selected: Handle) -> u32 {
        edges
            .iter()
            .filter(|&&x| x != selected)
            .map(|&x| self.graph.support(x))
            .max()
            .unwrap_or(0)
    }

    /// Follow one dominant continuation per fork. Searching all possible
    /// paths here would allow a repeat to connect almost any two arms.
    fn route<'a>(&self, mut edge: Handle, nodes: &'a mut [Handle; REJOIN_STEPS]) -> &'a [Handle] {
        let g = self.graph;
        let start = g.end(edge.rev()).rev();
        let mut span = 0;
        let mut n = 0;
        while n < nodes.len() {
            let v = g.end(edge);
            span += g.span(edge);
            if span > REJOIN_BASES || v == start || nodes[..n].contains(&v) {
                break;
            }
            nodes[n] = v;
            n += 1;
            let outgoing = g.outgoing(v);
            if outgoing.len() > MAX_BRANCHES {
                break;
            }
            if let Some((next, _)) = self.bridges.next(edge) {
                edge = next;
            } else if let Some(&next) = outgoing
                .iter()
                .max_by_key(|&&x| (g.support(x), g.segment(x).mass))
            {
                edge = next;
            } else {
                break;
            }
        }
        &nodes[..n]
    }

    /// A weak arm that returns to the same oriented vertex as a stronger
    /// arm can represent an exon inclusion or skipping event.
    fn rejoins(&self, chosen: Handle, choices: &[Handle]) -> bool {
        let mut first = [Handle::NONE; REJOIN_STEPS];
        let mut second = [Handle::NONE; REJOIN_STEPS];
        let route = self.route(chosen, &mut first);
        choices.iter().copied().any(|other| {
            other != chosen
                && self.graph.support(other) >= self.graph.support(chosen)
                && self
                    .route(other, &mut second)
                    .iter()
                    .any(|v| route.contains(v))
        })
    }

    /// Check all nearby merges. A link to the nearest one alone cannot
    /// resolve an earlier ambiguous choice through shared sequence.
    fn consistent(&self, next: Handle, minor: bool) -> bool {
        let mut distance = 0;
        for &x in self.path.iter().rev() {
            if distance > PHASE_BASES {
                break;
            }
            let incoming = self.graph.outgoing(self.graph.end(x).rev());
            if incoming.len() > 1 {
                let alt = self.strongest_other(incoming, x.rev());
                if (minor || alt >= self.graph.support(x.rev())) && self.support.get(x, next) == 0 {
                    return false;
                }
            }
            distance += self.graph.span(x);
        }
        true
    }

    fn continuation(&self, at: Handle) -> Option<Handle> {
        if let Some((other, _)) = self.bridges.next(at) {
            return Some(other);
        }
        let v = self.graph.end(at);
        let outgoing = self.graph.outgoing(v);
        let incoming = self.graph.outgoing(v.rev());
        if outgoing.is_empty() || outgoing.len().max(incoming.len()) > MAX_BRANCHES {
            return None;
        }
        let best = if outgoing.len() == 1 {
            outgoing[0]
        } else {
            *outgoing.iter().max_by_key(|&&e| self.score(e))?
        };
        let other_left = self.strongest_other(incoming, at.rev());
        let other_right = self.strongest_other(outgoing, best);
        let left = self.graph.support(at.rev());
        let right = self.graph.support(best);
        let adjacent = self.support.get(at, best);
        // A single fragment at a many-to-many junction can assert an
        // otherwise unwitnessed pairing of two well-supported arms.
        if other_left > 0 && other_right > 0 && adjacent < 2 {
            return None;
        }
        let weak = |chosen: u32, other: u32| {
            (chosen <= 3 && other >= 3 * chosen) || (adjacent == 0 && other >= chosen)
        };
        if weak(left, other_left) && !self.rejoins(at.rev(), incoming) {
            return None;
        }
        if (weak(right, other_right)
            || (outgoing.len() > 1 && !self.consistent(best, other_right >= right)))
            && !self.rejoins(best, outgoing)
        {
            return None;
        }
        Some(best)
    }

    fn extend(&mut self, mut at: Handle) {
        for _ in 0..MAX_EXTENSION {
            let Some(next) = self.continuation(at) else {
                break;
            };
            if self.on_path[next.index()] {
                break;
            }
            self.path.push(next);
            self.on_path[next.index()] = true;
            at = next;
        }
    }

    fn assemble(mut self, min_len: usize) -> Assembly {
        let g = self.graph;
        let mut order = (0..g.segments.len()).map(Handle::new).collect::<Vec<_>>();
        order.sort_by_key(|&id| Reverse((g.span(id), g.segment(id).mass)));
        let mut covered = vec![false; order.len()];
        let mut transcripts = Vec::new();
        for id in order {
            if covered[id.index()] || g.span(id) < STEP {
                continue;
            }
            // A short singleton is a poor seed. It may still be incorporated
            // when a longer segment and fragment evidence lead through it.
            if g.span(id) < 60 && 2 * g.segment(id).mass < 3 * g.span(id) as u64 {
                continue;
            }
            self.path.clear();
            self.path.push(id.rev());
            self.on_path[id.index()] = true;
            self.extend(id.rev());
            self.path.reverse();
            for segment in &mut self.path {
                *segment = segment.rev();
            }
            self.extend(id);

            let mut sequence = Vec::new();
            let mut mass = 0;
            let mut bridges = 0;
            for (i, &x) in self.path.iter().enumerate() {
                let skip = if i == 0 {
                    0
                } else if let Some((next, n)) = self.bridges.next(self.path[i - 1]) {
                    debug_assert_eq!(next, x);
                    bridges += 1;
                    n
                } else {
                    g.k
                };
                g.append(x, skip, &mut sequence);
                covered[x.index()] = true;
                self.on_path[x.index()] = false;
                mass += g.segment(x).mass;
            }
            if sequence.len() >= min_len && 2 * mass >= 3 * (sequence.len() - g.k) as u64 {
                transcripts.push(Transcript {
                    sequence,
                    path: self.path.clone(),
                    mass,
                    bridges,
                });
            }
        }
        Assembly {
            transcripts,
            links: self.support.links.len(),
            bridges: self.bridges,
        }
    }
}

pub(crate) fn infer(
    graph: &Compact,
    translation: Translation,
    reads: Fragments,
    min_len: usize,
) -> Assembly {
    let support = Support::build(reads, translation);
    let bridges = support.bridges(graph);
    Extender {
        graph,
        support,
        bridges,
        on_path: vec![false; graph.segments.len()],
        path: Vec::new(),
    }
    .assemble(min_len)
}
