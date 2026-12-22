//! Evidence from a separate library of long RNA reads. Keep each molecule
//! intact. Pairwise votes cannot distinguish distant combinations of forks.
use std::collections::{BTreeMap, HashMap};
use std::io::Write;
use std::path::PathBuf;

use anyhow::{ensure, Result};
use mintx_io::Reader;
use mintx_kmer::{for_each_closed_syncmer, ClosedSyncmerConfig};

use crate::compact::Compact;
use crate::graph::Handle;
use crate::paths::Assembly;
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
    fn name(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::PacBio => "pacbio",
            Self::OntCdna => "ont-cdna",
            Self::OntDrna => "ont-drna",
        }
    }

    fn k(self) -> usize {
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
}

#[derive(Default)]
pub(crate) struct Stats {
    platform: Platform,
    records: usize,
    bases: usize,
    unique_seeds: usize,
    anchored: usize,
    spanning: usize,
    pub added: usize,
    pub counts: Vec<usize>,
}

impl Stats {
    pub fn report(&self, out: &mut impl Write) -> Result<()> {
        writeln!(out, "long_platform\t{}", self.platform.name())?;
        writeln!(out, "long_seed_k\t{}", self.platform.k())?;
        writeln!(out, "long_records\t{}", self.records)?;
        writeln!(out, "long_bases\t{}", self.bases)?;
        writeln!(out, "long_unique_seeds\t{}", self.unique_seeds)?;
        writeln!(out, "long_anchored\t{}", self.anchored)?;
        writeln!(out, "long_spanning\t{}", self.spanning)?;
        writeln!(out, "long_paths_added\t{}", self.added)?;
        Ok(())
    }

    pub fn publish(&self, input: &LongReads) -> Result<()> {
        if let Some(file) = &input.evidence {
            crate::output::atomic(file, |out| {
                writeln!(out, "transcript\tspanning_reads\tadded")?;
                for (i, count) in self.counts.iter().enumerate() {
                    writeln!(
                        out,
                        "tx{}\t{}\t{}",
                        i + 1,
                        count,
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

#[derive(Clone, Copy)]
struct Location {
    canonical: Handle,
    offset: u32,
}

struct Index<'a> {
    graph: &'a Compact,
    platform: Platform,
    locations: HashMap<u64, Location>,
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
        let mut locations = HashMap::new();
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
                    if step.abs_diff(offset - prev.offset) <= self.platform.slack(step) {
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
        if first.query > end_slack
            || first.offset > end_slack
            || read.len() - last.query - k > end_slack
            || g.segment(last.id).len() - last.offset - k > end_slack
            || (last.query - first.query + k) * 4 < read.len() * 3
        {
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
        Projection::Spanning(canonical(path))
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
}

pub(crate) fn map(
    input: &LongReads,
    graph: &Compact,
    assembly: &Assembly,
    threads: usize,
    memory: MemoryLimit,
) -> Result<Stats> {
    let mut reader = Reader::from_path(&input.path)?;
    let mut stats = Stats {
        platform: input.platform,
        ..Stats::default()
    };
    let mut votes = BTreeMap::<Vec<Handle>, usize>::new();
    let index = Index::build(graph, input.platform, memory)?;
    stats.unique_seeds = index.locations.len();
    loop {
        let mut batch = Vec::new();
        let mut bases = 0;
        while bases < 4 * 1024 * 1024 && batch.len() < 4096 {
            let Some(record) = reader.next_record()? else {
                break;
            };
            bases += record.seq.len();
            batch.push(record.seq);
        }
        if batch.is_empty() {
            break;
        }
        stats.records += batch.len();
        stats.bases += bases;
        memory.check("long-read batch")?;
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
                *votes.entry(path).or_default() += 1;
            }
        }
        memory.check("long-read projection")?;
    }
    ensure!(stats.records > 0, "empty long-read input");
    drop(index);
    for tx in &assembly.transcripts {
        stats.counts.push(
            votes
                .get(&canonical(tx.path.clone()))
                .copied()
                .unwrap_or_default(),
        );
    }
    Ok(stats)
}
