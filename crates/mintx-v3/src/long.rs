//! Evidence from a separate library of long RNA reads. Keep each molecule
//! intact. Pairwise votes cannot distinguish distant combinations of forks.
mod align;
mod denovo;
mod polish;
pub mod quant;
pub use denovo::{
    assemble, assemble_with_assessment, assemble_with_ends, assemble_with_options,
    ConsensusOptions, ConsensusOutput, ConsensusStats, EndOptions,
};

use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Write;
use std::path::PathBuf;

use anyhow::{ensure, Result};
use mintx_io::reads::Reads;
use mintx_kmer::{for_each_closed_syncmer, ClosedSyncmerConfig};

use crate::compact::Compact;
use crate::graph::Handle;
use crate::paths::{Assembly, Transcript};
use crate::MemoryLimit;

#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub enum Platform {
    #[default]
    Auto,
    PacBio,
    OntCdna,
    OntDrna,
}

impl std::str::FromStr for Platform {
    type Err = &'static str;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value {
            "auto" => Ok(Self::Auto),
            "pacbio" => Ok(Self::PacBio),
            "ont-cdna" => Ok(Self::OntCdna),
            "ont-drna" => Ok(Self::OntDrna),
            _ => Err("expected auto, pacbio, ont-cdna or ont-drna"),
        }
    }
}

impl Platform {
    pub fn name(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::PacBio => "pacbio",
            Self::OntCdna => "ont-cdna",
            Self::OntDrna => "ont-drna",
        }
    }

    /// Seed length used by consensus and long quantification.
    pub fn consensus_k(self) -> usize {
        denovo::seed_length(self)
    }

    /// Seed length used by hybrid graph projection.
    pub fn k(self) -> usize {
        match self {
            Self::PacBio => 21,
            Self::Auto | Self::OntCdna => 17,
            Self::OntDrna => 15,
        }
    }

    fn slack(self, distance: usize) -> usize {
        let divisor = match self {
            Self::PacBio => 25,
            Self::Auto => 10,
            Self::OntCdna => 8,
            Self::OntDrna => 6,
        };
        6 + distance / divisor
    }
}

#[derive(Debug)]
pub struct LongReads {
    pub path: PathBuf,
    pub platform: Platform,
    pub evidence: Option<PathBuf>,
    pub map_only: bool,
    pub resolved: Option<PathBuf>,
    pub combined: Option<PathBuf>,
}

#[derive(Clone, Copy, Default)]
struct Votes {
    spanning: usize,
    internal: usize,
}

#[derive(Default)]
pub(crate) struct Stats {
    platform: Platform,
    records: usize,
    excluded: u64,
    bases: usize,
    unique_seeds: usize,
    anchored: usize,
    spanning: usize,
    internal: usize,
    added: usize,
    counts: Vec<Votes>,
    resolved: Option<Vec<bool>>,
    supplement: Option<Vec<(Vec<u8>, usize)>>,
}

impl Stats {
    pub fn report(&self, out: &mut impl Write) -> Result<()> {
        writeln!(out, "long_platform\t{}", self.platform.name())?;
        writeln!(out, "long_seed_k\t{}", self.platform.k())?;
        writeln!(out, "long_records\t{}", self.records)?;
        if self.excluded > 0 {
            writeln!(out, "long_excluded_alignments\t{}", self.excluded)?;
        }
        writeln!(out, "long_bases\t{}", self.bases)?;
        writeln!(out, "long_unique_seeds\t{}", self.unique_seeds)?;
        writeln!(out, "long_anchored\t{}", self.anchored)?;
        writeln!(out, "long_spanning\t{}", self.spanning)?;
        writeln!(out, "long_internal\t{}", self.internal)?;
        writeln!(out, "long_paths_added\t{}", self.added)?;
        if let Some(records) = &self.supplement {
            writeln!(out, "long_supplement_records\t{}", records.len())?;
            writeln!(
                out,
                "long_combined_records\t{}",
                self.counts.len() + records.len()
            )?;
        }
        if let Some(mask) = &self.resolved {
            writeln!(
                out,
                "long_resolved_records\t{}",
                mask.iter().filter(|&&ok| ok).count()
            )?;
        }
        Ok(())
    }

    pub fn publish(&self, input: &LongReads, assembly: &Assembly) -> Result<()> {
        if let Some((path, extra)) = input.combined.as_ref().zip(self.supplement.as_ref()) {
            crate::output::atomic(path, |out| {
                for (i, tx) in assembly.transcripts.iter().enumerate() {
                    crate::output::fasta_record(out, format_args!("tx{}", i + 1), &tx.sequence)?;
                }
                for (i, (seq, reads)) in extra.iter().enumerate() {
                    crate::output::fasta_record(
                        out,
                        format_args!("lr{} cluster_reads={}", i + 1, reads),
                        seq,
                    )?;
                }
                Ok(())
            })?;
        }
        if let Some((path, mask)) = input.resolved.as_ref().zip(self.resolved.as_ref()) {
            crate::output::atomic(path, |out| {
                for (i, tx) in assembly.transcripts.iter().enumerate() {
                    if mask[i] {
                        crate::output::fasta_record(
                            out,
                            format_args!("tx{}", i + 1),
                            &tx.sequence,
                        )?;
                    }
                }
                Ok(())
            })?;
        }
        if let Some(file) = &input.evidence {
            crate::output::atomic(file, |out| {
                writeln!(out, "transcript\tspanning_reads\tinternal_reads\tadded")?;
                for (i, count) in self.counts.iter().enumerate() {
                    writeln!(
                        out,
                        "tx{}\t{}\t{}\t{}",
                        i + 1,
                        count.spanning,
                        count.internal,
                        i >= self.counts.len() - self.added
                    )?;
                }
                Ok(())
            })?;
        }
        Ok(())
    }
}

fn seeds(seq: &[u8], k: usize, mut visit: impl FnMut(u64, usize, bool)) {
    for_each_closed_syncmer(seq, ClosedSyncmerConfig { k, s: k - 8 }, |seed, forward| {
        visit(seed.key.bits() as u64, seed.position, forward)
    });
}

// Only packed sequence keys enter these tables. Give each table its
// own seed. Callers depend on posting order within a key, never on
// the iteration order of the keys themselves.
type SeedMap<T> = rustc_hash::FxHashMapSeed<u64, T>;

fn seed_map<T>(capacity: usize) -> SeedMap<T> {
    use std::hash::{BuildHasher, RandomState};
    let seed = RandomState::new().hash_one(0u8);
    let state = rustc_hash::FxSeededState::with_seed(seed as usize);
    SeedMap::with_capacity_and_hasher(capacity, state)
}

#[derive(Clone, Copy)]
struct Location {
    canonical: Handle,
    offset: u32,
}

struct Index<'a> {
    graph: &'a Compact,
    platform: Platform,
    locations: SeedMap<Location>,
}

#[derive(Clone, Copy)]
struct Hit {
    id: Handle,
    query: usize,
    offset: usize,
}

#[derive(Clone, Copy)]
struct Block {
    first: Hit,
    last: Hit,
}

// Both orientations of a molecule support the same transcript. No cycles
// are accepted, so in a valid spanning path the end handles are distinct.
fn canonical(mut path: Vec<Handle>) -> Vec<Handle> {
    let rev = path.iter().rev().map(|h| h.rev());
    if rev.cmp(path.iter().copied()).is_lt() {
        path.reverse();
        for id in &mut path {
            *id = id.rev();
        }
    }
    path
}

impl<'a> Index<'a> {
    fn build(graph: &'a Compact, platform: Platform, memory: MemoryLimit) -> Result<Self> {
        // Closed syncmers here sample roughly one base in four. Bound
        // the initial allocation for repetitive graphs and keep growing
        // on demand under an explicit memory limit.
        let capacity = if memory.bytes().is_some() {
            0
        } else {
            let bases: usize = graph.segments.iter().map(|s| s.len()).sum();
            (bases / 4).min(1 << 16)
        };
        let mut locations = seed_map(capacity);
        for (i, segment) in graph.segments.iter().enumerate() {
            if i % 2048 == 0 {
                memory.check("long-read index")?;
            }
            ensure!(
                u32::try_from(segment.len()).is_ok(),
                "segment too long for long-read indexing"
            );
            let id = Handle::new(i);
            seeds(
                graph.bases(segment),
                platform.k(),
                |key, offset, forward| {
                    locations
                        .entry(key)
                        .and_modify(|l: &mut Location| l.canonical = Handle::NONE)
                        .or_insert(Location {
                            canonical: if forward { id } else { id.rev() },
                            offset: offset as u32,
                        });
                },
            );
        }
        locations.retain(|_, l| l.canonical != Handle::NONE);
        memory.check("long-read index")?;
        Ok(Self {
            graph,
            platform,
            locations,
        })
    }

    fn blocks(&self, read: &[u8], blocks: &mut Vec<Block>) {
        blocks.clear();
        let k = self.platform.k();
        seeds(read, k, |key, query, forward| {
            let Some(loc) = self.locations.get(&key) else {
                return;
            };
            let id = if forward {
                loc.canonical
            } else {
                loc.canonical.rev()
            };
            let offset = if id.strand() == 0 {
                loc.offset as usize
            } else {
                self.graph.segment(id).len() - k - loc.offset as usize
            };
            let hit = Hit { id, query, offset };
            if let Some(block) = blocks.last_mut() {
                let prev = block.last;
                if prev.id == id && offset > prev.offset {
                    let step = query - prev.query;
                    if step <= 400
                        && step.abs_diff(offset - prev.offset) <= self.platform.slack(step)
                    {
                        block.last = hit;
                        return;
                    }
                }
            }
            blocks.push(Block {
                first: hit,
                last: hit,
            });
        });
        // An isolated match to a short repeat is not a branch observation.
        blocks.retain(|b| b.last.query - b.first.query >= 6);
    }

    fn project(&self, read: &[u8], blocks: &mut Vec<Block>) -> Projection {
        self.blocks(read, blocks);
        let Some(first) = blocks.first().map(|b| b.first) else {
            return Projection::Unanchored;
        };
        let last = blocks.last().unwrap().last;
        let k = self.platform.k();
        let g = self.graph;
        // Require both ends to be represented in both directions. A truncated
        // read can anchor without providing a vote for a whole isoform.
        let end_slack = (read.len() / 12).clamp(24, 100);
        let spanning = first.query <= end_slack
            && first.offset <= end_slack
            && read.len() - last.query - k <= end_slack
            && g.segment(last.id).len() - last.offset - k <= end_slack
            && (last.query - first.query + k) * 4 >= read.len() * 3;
        if !spanning && (blocks.len() < 2 || (last.query - first.query + k) * 2 < read.len()) {
            return Projection::Partial;
        }
        let mut path = vec![first.id];
        for pair in blocks.windows(2) {
            let a = pair[0].last;
            let b = pair[1].first;
            let distance = b.query - a.query;
            if a.id == b.id || distance > 400 {
                return Projection::Partial;
            }
            let mut search = Search {
                g,
                target: b,
                distance,
                slack: self.platform.slack(distance),
                remaining: 128,
                route: None,
            };
            let mut between = Vec::new();
            if !search.visit(a.id, g.segment(a.id).len() - a.offset, &mut between) {
                return Projection::Partial;
            }
            let Some(route) = search.route else {
                return Projection::Partial;
            };
            path.extend_from_slice(&route);
        }
        // Reject fold-backs and cycles without the quadratic all-pairs
        // expansion used for short fragments.
        let mut indices: Vec<_> = path.iter().map(|x| x.index()).collect();
        indices.sort_unstable();
        if indices.windows(2).any(|w| w[0] == w[1]) {
            return Projection::Partial;
        }
        if spanning {
            Projection::Spanning(canonical(path))
        } else if phases_forks(g, &path) {
            // An internal read can phase distant alternatives even when
            // it does not establish the exact start or end of the molecule.
            Projection::Internal(canonical(path))
        } else {
            Projection::Partial
        }
    }
}

// Search only the small unsupported interval between consecutive anchors.
// Multiple length-compatible routes or a depleted search budget abstain.
struct Search<'a> {
    g: &'a Compact,
    target: Hit,
    distance: usize,
    slack: usize,
    remaining: usize,
    route: Option<Vec<Handle>>,
}

impl Search<'_> {
    fn visit(&mut self, at: Handle, end: usize, route: &mut Vec<Handle>) -> bool {
        let Some(start) = end.checked_sub(self.g.k) else {
            return false;
        };
        if start > self.distance + self.slack {
            return true;
        }
        for &next in self.g.outgoing(self.g.end(at)) {
            if self.remaining == 0 || route.len() >= 8 {
                return false;
            }
            self.remaining -= 1;
            route.push(next);
            if next == self.target.id {
                if (start + self.target.offset).abs_diff(self.distance) <= self.slack {
                    if self.route.is_some() {
                        return false;
                    }
                    self.route = Some(route.clone());
                }
            } else if !self.visit(next, start + self.g.segment(next).len(), route) {
                return false;
            }
            route.pop();
        }
        true
    }
}

enum Projection {
    Unanchored,
    Partial,
    Spanning(Vec<Handle>),
    Internal(Vec<Handle>),
}

fn batch_full(bases: usize, records: usize) -> bool {
    bases >= 4 * 1024 * 1024 || records >= 4096
}

// Use base and record limits together. One unusually long insert can
// exceed the batch target and is still processed as a single molecule.
fn batches(
    reader: &mut Reads,
    memory: MemoryLimit,
    mut visit: impl FnMut(Vec<Vec<u8>>) -> Result<()>,
) -> Result<(usize, usize)> {
    let (mut records, mut total) = (0, 0);
    loop {
        let mut batch = Vec::new();
        let mut bases = 0;
        while !batch_full(bases, batch.len()) {
            let Some(seq) = reader.next_sequence()? else {
                break;
            };
            bases += seq.len();
            batch.push(seq);
        }
        if batch.is_empty() {
            break;
        }
        records += batch.len();
        total += bases;
        memory.check("long-read batch")?;
        visit(batch)?;
    }
    ensure!(records > 0, "empty long-read input");
    Ok((records, total))
}

pub(crate) fn map(
    input: &LongReads,
    graph: &Compact,
    assembly: &mut Assembly,
    min_len: usize,
    threads: usize,
    memory: MemoryLimit,
) -> Result<Stats> {
    let mut reader = Reads::long(&input.path)?;
    let mut stats = Stats {
        platform: input.platform,
        ..Stats::default()
    };
    let mut votes = BTreeMap::<Vec<Handle>, Votes>::new();
    let index = Index::build(graph, input.platform, memory)?;
    stats.unique_seeds = index.locations.len();
    (stats.records, stats.bases) = batches(&mut reader, memory, |batch| {
        let workers = threads.min(batch.len());
        let results = crate::parallel::ordered(workers, |worker| {
            let mut blocks = Vec::new();
            batch
                .iter()
                .skip(worker)
                .step_by(workers)
                .map(|seq| index.project(seq, &mut blocks))
                .collect::<Vec<_>>()
        })?;
        for result in results.into_iter().flatten() {
            if matches!(result, Projection::Unanchored) {
                continue;
            }
            stats.anchored += 1;
            if let Projection::Spanning(path) = result {
                stats.spanning += 1;
                votes.entry(path).or_default().spanning += 1;
            } else if let Projection::Internal(path) = result {
                stats.internal += 1;
                if let Some(path) = complete(graph, path) {
                    votes.entry(path).or_default().internal += 1;
                }
            }
        }
        memory.check("long-read projection")
    })?;
    stats.excluded = reader.counts.excluded;
    drop(index);
    for tx in &assembly.transcripts {
        stats.counts.push(
            votes
                .remove(&canonical(tx.path.clone()))
                .unwrap_or_default(),
        );
    }
    if !input.map_only {
        for (path, counts) in votes {
            if counts.spanning < 2 && counts.internal < 3 {
                continue;
            }
            if let Some(tx) = recover(graph, assembly, path, min_len) {
                stats.counts.push(counts);
                assembly.transcripts.push(tx);
                stats.added += 1;
            }
        }
    }
    if input.resolved.is_some() {
        stats.resolved = Some(resolve(assembly, &stats.counts));
    }
    if input.combined.is_some() {
        stats.supplement = Some(denovo::supplement(
            input, assembly, min_len, threads, memory,
        )?);
    }
    memory.check("long-read recovery")?;
    Ok(stats)
}

// A merge followed by a fork makes the association between arms
// informative. A lone fork can already be resolved from local evidence.
fn phases_forks(g: &Compact, path: &[Handle]) -> bool {
    let mut merged = false;
    for edge in path.windows(2) {
        let end = g.end(edge[0]);
        if merged && g.outgoing(end).len() > 1 {
            return true;
        }
        merged |= g.outgoing(end.rev()).len() > 1;
    }
    false
}

// Extend internal evidence only through forced, acyclic flanks. Do not
// interpolate another choice that the molecule did not cross.
fn complete(g: &Compact, mut path: Vec<Handle>) -> Option<Vec<Handle>> {
    let mut budget = 400;
    for _ in 0..2 {
        loop {
            let next = g.outgoing(g.end(*path.last()?));
            if next.is_empty() {
                break;
            }
            let [id] = next else { return None };
            if path.iter().any(|x| x.index() == id.index()) {
                return None;
            }
            budget = usize::checked_sub(budget, g.span(*id))?;
            path.push(*id);
        }
        path.reverse();
        for id in &mut path {
            *id = id.rev();
        }
    }
    Some(canonical(path))
}

fn recover(
    g: &Compact,
    assembly: &Assembly,
    path: Vec<Handle>,
    min_len: usize,
) -> Option<Transcript> {
    if !phases_forks(g, &path) {
        return None;
    }
    for end in [path[0].rev(), *path.last()?] {
        if !g.outgoing(g.end(end)).is_empty() || assembly.bridges.next(end).is_some() {
            return None;
        }
    }
    // Use only short-read graph bases. No joins across disconnected
    // components, no unobserved sequence and no speculative bridge.
    let mut sequence = Vec::new();
    let mut mass = 0;
    for (i, &id) in path.iter().enumerate() {
        g.append(id, if i == 0 { 0 } else { g.k }, &mut sequence);
        mass += g.segment(id).mass;
    }
    if sequence.len() < min_len || 2 * mass < 3 * (sequence.len() - g.k) as u64 {
        return None;
    }
    Some(Transcript {
        sequence,
        path,
        mass,
        bridges: 0,
    })
}

// A path with no long-read vote can be a recombination of two real
// alternatives. Require the same oriented endpoints and evidence for
// every local transition. Keep unsupported unique sequence and retain
// even a single vote for a low-abundance combination.
fn resolve(assembly: &Assembly, votes: &[Votes]) -> Vec<bool> {
    #[derive(Default)]
    struct Alternatives {
        paths: usize,
        transitions: HashSet<(Handle, Handle)>,
    }
    let mut groups = HashMap::new();
    let endpoints = |p: &[Handle]| (p[0], p[p.len() - 1]);
    for (tx, v) in assembly.transcripts.iter().zip(votes) {
        if v.spanning < 3 || tx.path.len() < 3 {
            continue;
        }
        let path = canonical(tx.path.clone());
        let group = groups
            .entry(endpoints(&path))
            .or_insert_with(Alternatives::default);
        group.paths += 1;
        group
            .transitions
            .extend(path.windows(2).map(|w| (w[0], w[1])));
    }
    assembly
        .transcripts
        .iter()
        .zip(votes)
        .map(|(tx, v)| {
            if v.spanning + v.internal > 0 || tx.path.len() < 3 || tx.bridges > 0 {
                return true;
            }
            let path = canonical(tx.path.clone());
            let Some(group) = groups.get(&endpoints(&path)) else {
                return true;
            };
            if group.paths < 2 {
                return true;
            }
            let mut visited = HashSet::new();
            if !path.iter().all(|id| visited.insert(id.index())) {
                return true;
            }
            !path
                .windows(2)
                .all(|w| group.transitions.contains(&(w[0], w[1])))
        })
        .collect()
}
