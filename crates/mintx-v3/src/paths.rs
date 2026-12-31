//! Seed the longest uncovered segments and extend in both directions. Shared
//! exons may be reused by distinct isoforms. Block cycles except for a
//! single traversal of a two-segment loop with support on both flanks.
mod bridges;
mod coding;
#[path = "fragment_recovery.rs"]
mod fragment_recovery;
mod links;
mod phase;
mod prefix;
#[path = "redundancy.rs"]
mod redundancy;
mod rephase;
mod splice;

#[path = "termination.rs"]
mod termination;
use std::cmp::Reverse;

use self::bridges::Bridges;
pub(crate) use self::links::Links;
use crate::compact::{Compact, Translation};
use crate::filters::{Audit, Reason};
use crate::graph::{Fragments, Handle, STEP};
use crate::HighDepth;

const MAX_FRAGMENT_SEGMENTS: usize = 64;
const MAX_EXTENSION: usize = 512;
const MAX_BRANCHES: usize = 8;
const MAX_DOMINANT_BRANCHES: usize = 64;
const MAX_CONTEXT: usize = 20;
const MAX_CONTEXT_BASES: usize = 600;
const PHASE_BASES: usize = 180;
const REJOIN_STEPS: usize = 8;
const REJOIN_BASES: usize = 2_000;

#[derive(Clone, Copy, Default)]
struct SegmentVotes {
    total: u32,
    // Fragments that continue past this segment, by outgoing strand.
    onward: [u32; 2],
}

impl SegmentVotes {
    fn extends(&self, strand: usize, mode: HighDepth, short: bool) -> bool {
        let count = self.onward[strand];
        // Once the denominator saturates the fraction is unknown.
        if self.total == u32::MAX {
            return false;
        }
        if self.total >= 255 {
            match mode {
                HighDepth::Off => return false,
                // Require nine continuing fragments per non-continuing
                // fragment at this end. The library size is irrelevant.
                HighDepth::Auto => return short && count >= self.total - self.total / 10,
                HighDepth::On => {}
            }
        }
        count >= 2 && count > self.total / 2
    }
}

#[derive(Default)]
struct Support {
    links: Links,
    segments: Vec<SegmentVotes>,
    high_depth: HighDepth,
    dense_fragments: usize,
}

pub(crate) fn key(a: Handle, b: Handle) -> (Handle, Handle) {
    // If the first handles tie, the second handles must also match.
    if a <= b.rev() {
        (a, b)
    } else {
        (b.rev(), a.rev())
    }
}

// Return true if any segment occurs in both orientations.
fn fragment_path(segments: impl Iterator<Item = Handle>, path: &mut Vec<Handle>) -> bool {
    path.clear();
    let mut fold = false;
    // A compacted segment can span several runs or translation words.
    // Consecutive equal handles cannot add a vote or a new orientation.
    let mut previous = Handle::NONE;
    let mut seen = [0_u64; 8];
    for segment in segments {
        if segment == previous {
            continue;
        }
        previous = segment;
        // A vacant bit rules out both orientations. Resolve collisions
        // exactly, keeping first occurrence order.
        let word = segment.index() / 64 % seen.len();
        let bit = 1_u64 << (segment.index() % 64);
        if seen[word] & bit != 0 {
            if path.contains(&segment) {
                continue;
            }
            fold = fold || path.contains(&segment.rev());
        }
        seen[word] |= bit;
        path.push(segment);
        if path.len() > MAX_FRAGMENT_SEGMENTS {
            break;
        }
    }
    fold
}

impl Support {
    fn build(
        reads: Fragments,
        translation: Translation,
        segments: usize,
        high_depth: HighDepth,
        memory: crate::MemoryLimit,
        threads: usize,
        dir: Option<&std::path::Path>,
    ) -> anyhow::Result<Self> {
        let mut support = Self {
            segments: vec![SegmentVotes::default(); segments],
            high_depth,
            ..Self::default()
        };
        let mut path = Vec::new();
        let mut mirrored = Vec::new();
        let mut runs = None;
        // Each distinct oriented handle occurs once per path. Mirrored
        // pairs are also deduplicated before they enter the counter.
        let votes = if memory.bytes().is_some() {
            reads.vote_bound()
        } else {
            u32::MAX
        };
        // Random lookups soon fault the mapped translation back in after
        // a release. Leave room for it and for the allocator to retain a
        // previous generation of link slots between spills.
        let mapped = translation.disk_bytes();
        let mut translated = translation.into_runs();
        let table_budget = if mapped != 0 && memory.bytes().is_some() {
            Some((memory.available()?.saturating_sub(mapped) / 2).max(2 << 20))
        } else {
            None
        };
        // One producer translates fragments. Avoid spawning counting
        // workers for small graphs with too few independent blocks.
        let workers = if memory.bytes().is_some() {
            // The producer must own every block at spill checkpoints.
            0
        } else {
            (threads - 1).min(4).min(segments / 32_768)
        };
        let mut links = links::Counter::new(segments)
            .for_budget(memory, table_budget)
            .populate(workers, |links| {
                reads.visit_batches(|batch| {
                    for (i, steps) in batch.runs().enumerate() {
                        if i % 256 == 0 && memory.bytes().is_some() {
                            // Apply every vote through the preceding
                            // fragment before measuring resident slots.
                            links.flush_local();
                            let pressure = memory.pressure(2 << 20)?;
                            let spill = i % 4096 == 0
                                && table_budget.is_some_and(|n| links.resident_bytes() >= n);
                            if pressure {
                                translated.release()?;
                            }
                            if spill || (pressure && memory.pressure(2 << 20)?) {
                                if runs.is_none() {
                                    runs = Some(links::Spill::new(segments, votes, dir)?);
                                }
                                links.spill(runs.as_mut().unwrap())?;
                            }
                            if spill || pressure {
                                memory.check("fragment links")?;
                            }
                        }
                        let segments = steps.flat_map(|(first, n)| translated.segments(first, n));
                        let fold = fragment_path(segments, &mut path);
                        // Dense repeats are not persuasive linking evidence. Bound both
                        // runtime and the number of votes any one fragment can cast.
                        if path.len() > MAX_FRAGMENT_SEGMENTS {
                            support.dense_fragments += 1;
                            continue;
                        }
                        for (i, &a) in path.iter().enumerate() {
                            if !fold || !path[..i].contains(&a.rev()) {
                                let votes = &mut support.segments[a.index()];
                                votes.total = votes.total.saturating_add(1);
                                // A fragment seen on both strands has no unambiguous
                                // exit direction. It still contributes to the total.
                                if !fold && path.len() > 1 {
                                    if i != 0 {
                                        let n = &mut votes.onward[a.rev().strand()];
                                        *n = n.saturating_add(1);
                                    }
                                    if i + 1 < path.len() {
                                        let n = &mut votes.onward[a.strand()];
                                        *n = n.saturating_add(1);
                                    }
                                }
                            }
                        }
                        if fold {
                            // Both orientations can propose the same canonical pair.
                            mirrored.clear();
                            for (i, &a) in path.iter().enumerate() {
                                mirrored.extend(path[i + 1..].iter().map(|&b| key(a, b)));
                            }
                            mirrored.sort_unstable();
                            mirrored.dedup();
                            for &pair in &mirrored {
                                links.add(pair);
                            }
                        } else {
                            links.add_path(&path);
                        }
                    }
                    Ok(())
                })
            })?;
        drop(translated);
        support.links = if let Some(mut runs) = runs {
            links.spill(&mut runs)?;
            drop(links);
            Links::merge(runs, dir)?
        } else {
            links.finish()
        };
        Ok(support)
    }

    // Auto only extends the short-walk continuation test. Keep the
    // conservative limit on weak tails and splice rescue.
    fn limit(&self) -> u32 {
        if self.high_depth == HighDepth::On {
            u32::MAX
        } else {
            255
        }
    }

    fn fragments(&self, id: Handle) -> u32 {
        self.segments[id.index()].total
    }

    fn get(&self, a: Handle, b: Handle) -> u32 {
        self.links.get(key(a, b))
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
    pub phased_paths: usize,
    pub splice_paths: usize,
    pub high_depth_segments: usize,
    pub deep_incomplete: usize,
    pub saturated_segments: usize,
    pub dense_fragments: usize,
    pub retry_paths: usize,
    pub orf_extensions: usize,
    pub orf_branch_paths: usize,
    pub links: Links,
    pub bridges: Bridges,
}

struct Extender<'a> {
    graph: &'a Compact,
    audit: &'a mut Audit,
    support: Support,
    bridges: Bridges,
    on_path: Vec<bool>,
    path: Vec<Handle>,
}

impl Extender<'_> {
    /// Prefer fragments that identify the incoming arm of an earlier
    /// merge. Fragments starting in a shared exon cannot distinguish the
    /// upstream alternatives, even when they give one exit high depth.
    fn score(&self, edge: Handle) -> (u64, u64, u32, u64) {
        let mut spanning = 0;
        let mut support = 0;
        let mut distance = 0;
        for (i, &past) in self.path.iter().rev().take(MAX_CONTEXT).enumerate() {
            let votes = u64::from(self.support.get(past, edge));
            if votes != 0 && self.graph.outgoing(self.graph.end(past).rev()).len() > 1 {
                spanning += votes;
            }
            let weight = if i == 0 { 1 } else { 3 };
            support += votes * weight;
            distance += self.graph.span(past);
            if distance > MAX_CONTEXT_BASES {
                break;
            }
        }
        (
            spanning,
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
            if let Some(bridge) = self.bridges.next(edge) {
                edge = bridge.next;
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

    /// Two arms that return to the same oriented vertex can represent
    /// exon inclusion and skipping. Only consider rivals meeting the
    /// caller's support threshold.
    fn rejoins(&self, chosen: Handle, choices: &[Handle], min_support: u32) -> bool {
        let mut first = [Handle::NONE; REJOIN_STEPS];
        let mut second = [Handle::NONE; REJOIN_STEPS];
        let route = self.route(chosen, &mut first);
        choices.iter().copied().any(|other| {
            other != chosen
                && self.graph.support(other) >= min_support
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
        if let Some(bridge) = self.bridges.next(at) {
            return Some(bridge.next);
        }
        let v = self.graph.end(at);
        let outgoing = self.graph.outgoing(v);
        let incoming = self.graph.outgoing(v.rev());
        let degree = outgoing.len().max(incoming.len());
        if outgoing.is_empty() || degree > MAX_DOMINANT_BRANCHES {
            return None;
        }
        if degree > MAX_BRANCHES {
            // Deep coverage can produce many recurrent error branches.
            // Check one dominant path without searching all arm pairs.
            let next = *outgoing.iter().max_by_key(|&&x| self.graph.support(x))?;
            let dominant =
                |edges: &[Handle], x| self.graph.support(x) / 4 >= self.strongest_other(edges, x);
            return (dominant(incoming, at.rev())
                && dominant(outgoing, next)
                && self.support.get(at, next) >= 2
                && self.consistent(next, false))
            .then_some(next);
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
        // At a simple fork, mates landing on opposite sides can confirm
        // a long minor arm without either mate covering its first edge.
        // A span greater than k leaves bases outside both endpoint seeds.
        let simple = other_left == 0 || other_right == 0;
        let weak = |arm, chosen: u32, other: u32| {
            (chosen <= 3
                && other >= 3 * chosen
                && !(simple && adjacent >= 4 && self.graph.span(arm) > self.graph.k))
                || (adjacent == 0 && other >= chosen)
        };
        let blocked = (weak(at.rev(), left, other_left) && !self.rejoins(at.rev(), incoming, left))
            || ((weak(best, right, other_right)
                || (outgoing.len() > 1 && !self.consistent(best, other_right >= right)))
                && !self.rejoins(best, outgoing, right));
        (!blocked || self.paired_flanks(at, best)).then_some(best)
    }

    /// A short repeated sequence can collapse into one segment R with a
    /// single intervening segment S. Resolve L-R-S-R-T in one step. There
    /// must be just one entrance L, one exit T and no other route through S.
    fn tandem(&self, repeated: Handle) -> Option<[Handle; 3]> {
        let g = self.graph;
        let outgoing = g.outgoing(g.end(repeated));
        if outgoing.len() != 2 || self.path.len() < 2 {
            return None;
        }
        let left = self.path[self.path.len() - 2];
        let incoming = g.outgoing(g.end(repeated.rev()));
        if incoming.len() != 2 || !incoming.contains(&left.rev()) {
            return None;
        }
        let spacer = incoming.iter().find(|&&h| h != left.rev())?.rev();
        if self.on_path[spacer.index()]
            || !outgoing.contains(&spacer)
            || g.outgoing(g.end(spacer)) != [repeated]
            || g.outgoing(g.end(spacer.rev())) != [repeated.rev()]
        {
            return None;
        }
        let right = *outgoing.iter().find(|&&h| h != spacer)?;
        if right.index() == spacer.index()
            || self.on_path[right.index()]
            || g.span(left).min(g.span(right)) < STEP
            || self.support.get(left, spacer) < 3
            || self.support.get(spacer, right) < 3
            || self.support.get(left, right) == 0
        {
            return None;
        }

        // With two copies, R has roughly twice the depth of S. Very weak
        // spacers can be errors. Three or more copies raise the S:R ratio
        // to at least 2/3 and can make S deeper than both flanking edges.
        let depth = |h| g.segment(h).mass as f64 / g.span(h) as f64;
        let copies = depth(repeated);
        let between = depth(spacer);
        let flank = f64::from(g.support(left.rev()).max(g.support(right)));
        (4.0 * between >= copies && 3.0 * between < 2.0 * copies && 2.0 * between <= 3.0 * flank)
            .then_some([spacer, repeated, right])
    }

    fn extend(&mut self, at: Handle) {
        self.extend_walk(at, false);
    }

    fn extend_walk(&mut self, mut at: Handle, recover: bool) {
        let mut remaining = MAX_EXTENSION;
        while remaining > 0 {
            remaining -= 1;
            if let Some([spacer, repeated, right]) = self.tandem(at) {
                self.path.extend_from_slice(&[spacer, repeated, right]);
                self.on_path[spacer.index()] = true;
                self.on_path[right.index()] = true;
                at = right;
                continue;
            }
            let Some(next) = self.continuation(at) else {
                if recover {
                    if let Some(added) = self.recover_junction(at, remaining + 1) {
                        remaining -= added - 1;
                        at = *self.path.last().unwrap();
                        continue;
                    }
                }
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

    fn isolated(&self, id: Handle) -> bool {
        [id, id.rev()].into_iter().all(|x| {
            let v = self.graph.end(x);
            self.graph.outgoing(v).is_empty() && self.graph.outgoing(v.rev()).len() == 1
        })
    }

    /// Short isolated contigs can come from a shallow overlap or a pile
    /// of copies of the same read. Neither needs a new graph traversal.
    fn weak_fragment(&self, id: Handle, limit: usize) -> bool {
        let g = self.graph;
        let segment = g.segment(id);
        if segment.len() >= limit {
            return false;
        }
        let votes = self.support.fragments(id);
        let a = g.support(id);
        let b = g.support(id.rev());
        let shallow = votes <= 4 && segment.mass < 2 * g.span(id) as u64 && a == 1 && b == 1;
        // Edge observations and fragment votes are different counts, so
        // matching the larger end count is only a proxy for a shared end.
        // A short complete molecule can generate the same end positions
        // at very high depth. More precise counts do not disambiguate it.
        let anchored = a != b && a.max(b) == votes;
        let pileup = (2..255).contains(&votes) && (segment.repeated_starts_only() || anchored);
        (shallow || pileup) && self.isolated(id)
    }

    /// A walk can stop at a fork or a gap between mates. For longer
    /// walks require low depth and either a majority continuing past one
    /// end or evidence of continuation at both ends.
    fn incomplete(&self, tx: &Transcript, short_limit: usize, mode: HighDepth) -> bool {
        let g = self.graph;
        let short = tx.sequence.len() < short_limit;
        let shallow = tx.mass < 4 * (tx.sequence.len() - g.k) as u64;
        if !short && !shallow {
            return false;
        }
        let mut open = 0;
        for end in [tx.path[0].rev(), *tx.path.last().unwrap()] {
            let votes = &self.support.segments[end.index()];
            if votes.extends(end.strand(), mode, short) {
                return true;
            }
            if shallow && (votes.onward[end.strand()] > 0 || !g.outgoing(g.end(end)).is_empty()) {
                open += 1;
            }
        }
        open == 2 || (short && open == 1)
    }

    // A shared end alone does not establish which arm continues. Require
    // links from inside this walk to the same outgoing segment.
    fn open_end(&self, tx: &Transcript) -> bool {
        let path = &tx.path;
        let n = path.len();
        if n < 2 {
            return false;
        }
        [(path[1].rev(), path[0].rev()), (path[n - 2], path[n - 1])]
            .into_iter()
            .any(|(previous, end)| {
                let votes = self.support.segments[end.index()];
                let onward = votes.onward[end.strand()];
                votes.total < self.support.limit()
                    && onward >= 4
                    && onward >= votes.total - votes.total / 10
                    && self
                        .graph
                        .outgoing(self.graph.end(end))
                        .iter()
                        .any(|&next| {
                            self.support.get(end, next) >= 4
                                && self.support.get(previous, next) >= 2
                        })
            })
    }

    /// A single-observation tail can mark a break if mates continue
    /// beyond the same end. A full syncmer step excludes a short
    /// overhang on its own. At depth two or more require two exits.
    fn weak_tail(&self, tx: &Transcript) -> bool {
        let g = self.graph;
        let span = (tx.sequence.len() - g.k) as u64;
        if tx.mass >= 4 * span {
            return false;
        }
        [tx.path[0].rev(), *tx.path.last().unwrap()]
            .into_iter()
            .any(|end| {
                let votes = &self.support.segments[end.index()];
                let onward = votes.onward[end.strand()];
                votes.total < self.support.limit()
                    && onward >= votes.total.div_ceil(3)
                    && (onward >= 2 || (onward == 1 && tx.mass < 2 * span))
                    && g.unconfirmed_end(end) >= STEP
            })
    }

    /// Classify very shallow paired-end walks after recording their segments
    /// for minor-arm recovery. Removing a walk must not create a new seed.
    fn partial_walk(&self, tx: &Transcript, short_limit: usize) -> Option<Reason> {
        let g = self.graph;
        if tx.mass >= 2 * (tx.sequence.len() - g.k) as u64 {
            return None;
        }
        if tx.sequence.len() < short_limit {
            // A pileup on just one side can hide an entire k-mer covered
            // once on the opposite side. Leave symmetric ends alone.
            let &[id] = tx.path.as_slice() else {
                return None;
            };
            if self.support.fragments(id) >= 255 || !self.isolated(id) {
                return None;
            }
            let weak = match (g.support(id), g.support(id.rev())) {
                (1, 1) => return None,
                (1, _) => id.rev(),
                (_, 1) => id,
                _ => return None,
            };
            return (g.unconfirmed_end(weak) >= g.k).then_some(Reason::Singleton);
        }
        for end in [tx.path[0].rev(), *tx.path.last().unwrap()] {
            if !g.outgoing(g.end(end)).is_empty() {
                return Some(Reason::Incomplete);
            }
            // Interior votes need not reach the final k-mer. On walks
            // crossing a segment boundary, check for a mate continuing
            // beyond that same unconfirmed end.
            let votes = &self.support.segments[end.index()];
            if tx.path.len() > 1
                && votes.total < self.support.limit()
                && votes.onward[end.strand()] > 0
                && g.unconfirmed_end(end) >= g.k
            {
                return Some(Reason::Tail);
            }
        }
        None
    }

    fn supported(&self, span: u64, mass: u64) -> bool {
        if 2 * mass >= 3 * span {
            return true;
        }
        // Two partially overlapping fragments can establish a weakly
        // expressed sequence without enough overlap to reach 1.5x depth.
        // Do not relax this cutoff for extensions through a branch.
        let [id] = self.path.as_slice() else {
            return false;
        };
        (3 * mass >= 4 * span || self.graph.segment(*id).supported_overlap)
            && self.support.fragments(*id) >= 2
            && self.isolated(*id)
    }

    /// One or two fragments can create a short crossover between otherwise
    /// separate transcripts. Only suppress it when the entire flanking
    /// sequence is already represented and neither fork rejoins. A link
    /// beyond an immediate neighbor gives additional phasing evidence.
    fn isolated_cross(&self, pos: usize, emitted: &[bool]) -> bool {
        let seed = self.path[pos];
        let left = &self.path[..pos];
        let right = &self.path[pos + 1..];
        if left.is_empty()
            || right.is_empty()
            || self.support.fragments(seed) > 2
            || left.iter().chain(right).any(|x| !emitted[x.index()])
        {
            return false;
        }
        if left
            .iter()
            .rev()
            .skip(1)
            .any(|&x| self.support.get(x, seed) > 0)
            || right.iter().skip(1).any(|&x| self.support.get(seed, x) > 0)
        {
            return false;
        }
        [seed, seed.rev()].into_iter().all(|x| {
            let choices = self.graph.outgoing(self.graph.end(x.rev()).rev());
            choices.len() > 1 && !self.rejoins(x, choices, 1)
        })
    }

    /// Start with an oriented segment or a phased group of segments.
    /// Mark the whole seed before extending to prevent a repeat on either side.
    fn walk(&mut self, seed: &[Handle]) -> usize {
        self.walk_from(seed, false)
    }

    fn walk_from(&mut self, seed: &[Handle], recover: bool) -> usize {
        self.path.clear();
        for &id in seed.iter().rev() {
            self.path.push(id.rev());
            self.on_path[id.index()] = true;
        }
        self.extend_walk(seed[0].rev(), recover);
        self.reverse_path();
        let end = self.path.len() - 1;
        self.extend_walk(self.path[end], recover);
        for id in &self.path {
            self.on_path[id.index()] = false;
        }
        end
    }

    fn reverse_path(&mut self) {
        self.path.reverse();
        for segment in &mut self.path {
            *segment = segment.rev();
        }
    }

    fn spell(&self) -> (Vec<u8>, u64, usize) {
        let g = self.graph;
        let mut sequence = Vec::new();
        let mut mass = 0;
        let mut bridges = 0;
        for (i, &x) in self.path.iter().enumerate() {
            let skip = if i == 0 {
                0
            } else if let Some(bridge) = self.bridges.next(self.path[i - 1]) {
                debug_assert_eq!(bridge.next, x);
                bridges += usize::from(bridge.fragment);
                bridge.overlap
            } else {
                g.k
            };
            g.append(x, skip, &mut sequence);
            // The repeated segment already aggregates both copies' reads.
            if i < 2 || self.path[i - 2] != x {
                mass += g.segment(x).mass;
            }
        }
        (sequence, mass, bridges)
    }

    fn transcript(&mut self, min_len: usize) -> Option<Transcript> {
        let g = self.graph;
        let (sequence, mass, bridges) = self.spell();
        if sequence.len() < min_len {
            self.audit.record(Reason::Length, &sequence);
            return None;
        }
        if !self.supported((sequence.len() - g.k) as u64, mass) {
            self.audit.record(Reason::Depth, &sequence);
            return None;
        }
        Some(Transcript {
            sequence,
            path: self.path.clone(),
            mass,
            bridges,
        })
    }

    fn shallow_seed(&self, id: Handle) -> bool {
        let span = self.graph.span(id);
        span < 60 && 2 * self.graph.segment(id).mass < 3 * span as u64
    }

    /// Multiple observations of the same fragment can look like support
    /// for a crossover between two unrelated sequences. Require disjoint
    /// endpoint k-mers, no rejoining arm on either side, and evidence from
    /// distinct starts on at least one competing arm.
    fn repeated_cross(&self, id: Handle) -> bool {
        let g = self.graph;
        if !g.segment(id).repeated_starts_only() || g.span(id) < g.k {
            return false;
        }
        let mut alternative = false;
        for arm in [id, id.rev()] {
            let choices = g.outgoing(g.end(arm.rev()).rev());
            if choices.len() < 2 || self.rejoins(arm, choices, 1) {
                return false;
            }
            alternative |= choices.iter().any(|&x| g.segment(x).supported_overlap);
        }
        alternative
    }

    /// Keep the part of a walk containing its seed. Leave the opposite
    /// side uncovered so a later walk can recover it independently.
    fn seed_walk(&mut self, id: Handle, recover: bool) -> Option<usize> {
        let pos = self.walk_from(&[id], recover);
        let mut start = 0;
        let mut end = self.path.len();
        for i in 1..end - 1 {
            if !self.repeated_cross(self.path[i]) {
                continue;
            }
            match i.cmp(&pos) {
                std::cmp::Ordering::Less => start = i + 1,
                std::cmp::Ordering::Equal => return None,
                std::cmp::Ordering::Greater => {
                    end = i;
                    break;
                }
            }
        }
        self.path.truncate(end);
        self.path.drain(..start);
        Some(pos - start)
    }

    /// Revisit a minor arm that stopped before an already assembled
    /// stem. Keep the first traversal and its coverage decisions intact.
    fn recover_minor_arms(
        &mut self,
        paths: &mut Vec<Transcript>,
        covered: &[bool],
        emitted: &mut [bool],
        min_len: usize,
    ) {
        let g = self.graph;
        for (i, &visited) in covered.iter().enumerate() {
            let id = Handle::new(i);
            if !visited
                || emitted[i]
                || g.span(id) < 2 * g.k
                || g.segment(id).repeated_starts_only()
            {
                continue;
            }
            for arm in [id, id.rev()] {
                let v = g.end(arm);
                let [stem] = *g.outgoing(v) else { continue };
                let incoming = g.outgoing(v.rev());
                if !emitted[stem.index()] || !(2..=MAX_BRANCHES).contains(&incoming.len()) {
                    continue;
                }
                // Four links already qualify in continuation(). Here
                // require more distinct fragments than edge observations,
                // so at least one pair must span the junction indirectly.
                let depth = g.support(arm.rev());
                if depth > 2 || self.strongest_other(incoming, arm.rev()) < 3 * depth {
                    continue;
                }
                let links = self.support.get(arm, stem);
                if !(2..4).contains(&links) || links <= depth {
                    continue;
                }
                self.walk(&[arm, stem]);
                if !self.witnessed() {
                    continue;
                }
                if let Some(tx) = self.transcript(min_len) {
                    for h in &tx.path {
                        emitted[h.index()] = true;
                    }
                    paths.push(tx);
                    break;
                }
            }
        }
    }

    fn assemble(
        mut self,
        paired_read_len: Option<usize>,
        config: &crate::Config,
        options: &crate::AssemblyOptions,
    ) -> anyhow::Result<Assembly> {
        let min_len = config.min_len;
        let eukaryote = config.organism == crate::Organism::Eukaryote;
        let recover = eukaryote && paired_read_len.is_some() && options.long.is_none();
        let prune = config.prune_shallow_fragments && eukaryote;
        // Single reads provide no estimate of insert length. On opt-in use
        // the same absolute cap as for pairs, retaining the graph-size cap
        // below. The extra depth-two tests rely on mate evidence.
        const MAX_SHORT: usize = 300;
        let fragment_limit = match paired_read_len {
            Some(len) => len.saturating_mul(3).min(MAX_SHORT),
            None if prune => MAX_SHORT,
            None => 0,
        };
        let g = self.graph;
        let mut order = (0..g.segments.len()).map(Handle::new).collect::<Vec<_>>();
        order.sort_by_key(|&id| Reverse((g.span(id), g.segment(id).mass)));
        // In a library of short transcripts even the best-supported paths
        // can be shorter than a typical insert. Only prune segments less
        // than half the length of the longest segment in this graph.
        let longest = order.first().map_or(0, |&id| g.segment(id).len());
        let walk_limit = (2 * fragment_limit).min(longest.div_ceil(2));
        let fragment_limit = fragment_limit.min(longest.div_ceil(2));
        let mut covered = vec![false; order.len()];
        let mut emitted = vec![false; order.len()];
        let mut transcripts = Vec::new();
        for id in order {
            if covered[id.index()] || g.span(id) < STEP {
                continue;
            }
            // A short singleton is a poor seed. It may still be incorporated
            // when a longer segment and fragment evidence lead through it.
            if self.shallow_seed(id) {
                continue;
            }
            let Some(seed_pos) = self.seed_walk(id, recover) else {
                continue;
            };
            for x in &self.path {
                covered[x.index()] = true;
            }
            if self.isolated_cross(seed_pos, &emitted) {
                continue;
            }
            // Isolated short transcription units can be complete in the
            // prokaryotic model. Still check length, depth and continuation.
            if eukaryote && self.path.len() == 1 && self.weak_fragment(id, fragment_limit) {
                self.audit.record(Reason::Singleton, g.bases(g.segment(id)));
                continue;
            }
            if let Some(t) = self.transcript(min_len) {
                for x in &self.path {
                    emitted[x.index()] = true;
                }
                transcripts.push(t);
            }
        }
        prefix::remove_supported_prefixes(&mut transcripts, &self.support, self.audit);
        let initial = transcripts.len();
        self.add_phased_paths(&mut transcripts, min_len);
        let phased = transcripts.len();
        for tx in &transcripts[initial..] {
            for id in &tx.path {
                emitted[id.index()] = true;
            }
        }
        if eukaryote {
            self.add_splice_paths(&mut transcripts, min_len, &mut emitted);
        }
        let splice_paths = transcripts.len() - phased;
        // Let the full set of walks inform phasing and splice recovery.
        // Only filter the original walks, keeping their relative order.
        let mut retry_paths = 0;
        let mut deep_incomplete = 0;
        if fragment_limit > 0 {
            emitted.fill(false);
            let mut index = 0;
            transcripts.retain(|tx| {
                let check = index < initial && tx.sequence.len() < walk_limit;
                index += 1;
                if check && self.incomplete(tx, fragment_limit, self.support.high_depth) {
                    if self.support.high_depth != HighDepth::Off
                        && !self.incomplete(tx, fragment_limit, HighDepth::Off)
                    {
                        deep_incomplete += 1;
                    }
                    self.audit.record(Reason::Incomplete, &tx.sequence);
                    return false;
                }
                // Beyond one more read length, a local exit says little
                // about whether the entire walk is a fragment.
                if check
                    && eukaryote
                    && options.long.is_none()
                    && paired_read_len
                        .is_some_and(|len| tx.sequence.len() < fragment_limit.saturating_add(len))
                    && tx.sequence.len() >= fragment_limit
                    && self.open_end(tx)
                {
                    self.audit.record(Reason::Incomplete, &tx.sequence);
                    return false;
                }
                // A weak tail does not invalidate the shared stem. Keep
                // its evidence for extending other branches below.
                for id in &tx.path {
                    emitted[id.index()] = true;
                }
                if check && tx.sequence.len() >= fragment_limit && self.weak_tail(tx) {
                    self.audit.record(Reason::Tail, &tx.sequence);
                    return false;
                }
                if check && prune && paired_read_len.is_some() {
                    if let Some(reason) = self.partial_walk(tx, fragment_limit) {
                        self.audit.record(reason, &tx.sequence);
                        return false;
                    }
                }
                true
            });
            let before_retry = transcripts.len();
            self.recover_minor_arms(
                &mut transcripts,
                &covered,
                &mut emitted,
                min_len.max(2 * fragment_limit),
            );
            retry_paths = transcripts.len() - before_retry;
        }
        let phased_paths = phased - initial;
        if let Some(read_len) = paired_read_len.filter(|_| options.long.is_none()) {
            let original = transcripts.len() - phased_paths - splice_paths - retry_paths;
            if eukaryote {
                emitted.fill(false);
                for tx in &transcripts {
                    for h in &tx.path {
                        emitted[h.index()] = true;
                    }
                }
                self.terminate(&mut transcripts[..original], &emitted, read_len, config);
            }
            self.remove_redundant_walks(&mut transcripts, original, eukaryote);
        }
        let orf_extensions = if options.extend_orfs {
            self.extend_orfs(&mut transcripts, config)
        } else {
            0
        };
        let before_branches = transcripts.len();
        if options.orf_branches {
            self.add_orf_branches(&mut transcripts, config);
            self.rephase_orfs(&mut transcripts, config);
        }
        let mut high_depth_segments = 0;
        let mut saturated_segments = 0;
        for votes in &self.support.segments {
            high_depth_segments += usize::from(votes.total >= 255);
            saturated_segments += usize::from(votes.total == u32::MAX);
        }
        self.support.links.check()?;
        Ok(Assembly {
            high_depth_segments,
            deep_incomplete,
            saturated_segments,
            dense_fragments: self.support.dense_fragments,
            retry_paths,
            orf_extensions,
            orf_branch_paths: transcripts.len() - before_branches,
            phased_paths,
            splice_paths,
            transcripts,
            links: self.support.links,
            bridges: self.bridges,
        })
    }
}

pub(crate) fn infer(
    graph: &mut Compact,
    translation: Translation,
    reads: Fragments,
    paired_read_len: Option<usize>,
    audit: &mut Audit,
    config: &crate::Config,
    options: &crate::AssemblyOptions,
) -> anyhow::Result<Assembly> {
    let memory = options.memory;
    let threads = config
        .threads
        .min(std::thread::available_parallelism().map_or(1, usize::from))
        .max(1);
    let (threads, _) = memory.plan(threads)?;
    let support = Support::build(
        reads,
        translation,
        graph.segments.len(),
        config.high_depth,
        memory,
        threads,
        config.scratch_dir.as_deref(),
    )?;
    memory.check("fragment links")?;
    let bridges = Bridges::build(graph, &support, threads)?;
    support.links.check()?;
    memory.check("fragment bridges")?;
    Extender {
        audit,
        graph,
        support,
        bridges,
        on_path: vec![false; graph.segments.len()],
        path: Vec::new(),
    }
    .assemble(paired_read_len, config, options)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn colliding_fragment_bits_preserve_strands_order_and_dense_cutoff() {
        let mut path = Vec::new();
        let [a, b, c] = [0, 512, 1024].map(Handle::new);
        assert!(!fragment_path(
            [a, a, b.rev(), b.rev(), a, c, b.rev()].into_iter(),
            &mut path
        ));
        assert_eq!(path, [a, b.rev(), c]);
        assert!(fragment_path(
            [c, b, b, b.rev(), b.rev(), c, b].into_iter(),
            &mut path
        ));
        assert_eq!(path, [c, b, b.rev()]);
        assert!(!fragment_path(
            (0..100).flat_map(|i| [Handle::new(i * 512); 3]),
            &mut path
        ));
        assert_eq!(path.len(), MAX_FRAGMENT_SEGMENTS + 1);
        for &x in &path {
            for y in [a, b, c, x.rev()] {
                assert_eq!(key(x, y), (x, y).min((y.rev(), x.rev())));
            }
        }
    }
}
