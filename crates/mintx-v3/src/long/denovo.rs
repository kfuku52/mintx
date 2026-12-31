//! Reference-free consensus of nearly coextensive long inserts. A fixed
//! template per cluster prevents merging two isoforms by a chain of partial
//! overlaps. Sequence for a singleton stays private until another read agrees.
use std::cmp::Reverse;
use std::collections::HashSet;
use std::io::Write;
use std::path::Path;

use crate::completeness::{validate_paths, Assessment};
use anyhow::{ensure, Result};
use mintx_io::reads::Reads;
use mintx_kmer::reverse_complement_sequence;
use rustc_hash::FxHashMap;

use super::align::{consensus, partial_consensus, Aligner, Change, Overlap};
use super::{seed_map, seeds, LongReads, Platform, SeedMap};
use crate::output::{atomic, fasta_record};
use crate::MemoryLimit;

pub(super) const MAX_VOTERS: usize = 31;
pub(super) const MAX_POSTINGS: usize = 24;

/// Optional handling of terminal variation in standalone long-read assembly.
#[derive(Default, Clone, Copy)]
pub struct EndOptions {
    pub trim_polya: bool,
    pub overlap: bool,
}

/// Resolved settings. The all-off default is also used by hybrid supplements.
/// Use `for_input` to start from the standalone chemistry defaults.
#[derive(Default, Clone, Copy)]
pub struct ConsensusOptions {
    pub ends: EndOptions,
    pub polish: bool,
    pub sort: bool,
}

fn can_reread(path: &Path) -> bool {
    path != Path::new("-") && path.is_file()
}

impl ConsensusOptions {
    /// Standalone presets never attempt a second pass over a stream.
    pub fn for_input(input: &LongReads) -> Self {
        let pacbio = input.platform == Platform::PacBio;
        let drna = input.platform == Platform::OntDrna;
        Self {
            ends: EndOptions {
                overlap: pacbio,
                trim_polya: pacbio,
            },
            sort: pacbio,
            polish: drna && can_reread(&input.path),
        }
    }
}

// A run of twelve at the very end, allowing one error per ten bases.
// Stop at the last matching base. Never trim internal runs or the opposite end.
pub(super) fn trim_tail(seq: &mut Vec<u8>) {
    fn tail(bases: impl Iterator<Item = u8>, base: u8) -> usize {
        let (mut length, mut errors) = (0, 0);
        for (i, b) in bases.enumerate() {
            if b != base {
                errors += 1;
                if errors > 1 + i / 10 {
                    break;
                }
            } else if i + 1 >= 12 && errors * 10 <= i + 1 {
                length = i + 1;
            }
        }
        length
    }
    let right = tail(seq.iter().rev().copied(), b'A');
    seq.truncate(seq.len() - right);
    let left = tail(seq.iter().copied(), b'T');
    if left > 0 {
        seq.drain(..left);
    }
}

// A long, unconfirmed extension plus an internal homopolymer can mark a
// second insert. Ignore terminal runs and allow for an adapter separating
// the tract from the last aligned base. All coordinates are on the draft.
fn internal_tail(flank: &[u8]) -> bool {
    flank
        .windows(12)
        .any(|w| w == [b'A'; 12] || w == [b'T'; 12])
}

struct Cluster {
    template: Vec<u8>,
    count: usize,
    changes: Vec<Change>,
    partial: Vec<std::ops::Range<usize>>,
}

#[derive(Clone, Copy)]
pub(super) struct Seed {
    // The canonical key uses 2*k bits (at most 42 from seed_length).
    // Store the strand below it, leaving the entire offset available.
    oriented_key: u64,
    pub(super) offset: usize,
}

impl Seed {
    fn new(key: u64, offset: usize, forward: bool) -> Self {
        debug_assert!(key <= u64::MAX >> 1);
        Self {
            oriented_key: (key << 1) | u64::from(forward),
            offset,
        }
    }

    pub(super) fn key(&self) -> u64 {
        self.oriented_key >> 1
    }

    pub(super) fn forward(&self) -> bool {
        self.oriented_key & 1 != 0
    }

    pub(super) fn oriented_key(&self) -> u64 {
        self.oriented_key
    }
}

pub(super) fn sketch(seq: &[u8], k: usize) -> Vec<Seed> {
    let mut result = Vec::new();
    sketch_into(seq, k, &mut result);
    result
}

// Reuse one allocation for successive reads in the same worker.
pub(super) fn sketch_into<'a>(seq: &[u8], k: usize, result: &'a mut Vec<Seed>) -> &'a [Seed] {
    result.clear();
    debug_assert!(k <= 31, "sketch keys need one spare bit for orientation");
    seeds(seq, k, |key, offset, forward| {
        // Thinning depends only on the canonical key, never its strand.
        let shift = if k >= 19 { 61 } else { 63 };
        let keep = key.wrapping_mul(0x9e3779b97f4a7c15) >> shift == 0;
        let seed = Seed::new(key, offset, forward);
        let len = result.len();
        // At half density the keep decision is unpredictable. When a
        // slot is available, append and advance the length by zero or one.
        // Test before appending when growth is possible or most seeds fail.
        if k >= 19 || len == result.capacity() {
            if keep {
                result.push(seed);
            }
        } else {
            result.push(seed);
            result.truncate(len + usize::from(keep));
        }
    });
    // The low strand bit only breaks ties within a canonical key. Discard
    // every occurrence of a repeated key, even across opposite strands.
    result.sort_unstable_by_key(Seed::oriented_key);
    // Leave the already unique prefix in place.
    let first_duplicate = result
        .windows(2)
        .position(|w| w[0].key() == w[1].key())
        .unwrap_or(result.len());
    let mut write = first_duplicate;
    for i in first_duplicate..result.len() {
        if (i == 0 || result[i - 1].key() != result[i].key())
            && (i + 1 == result.len() || result[i + 1].key() != result[i].key())
        {
            result[write] = result[i];
            write += 1;
        }
    }
    result.truncate(write);
    result
}

#[derive(Clone, Copy)]
pub(super) struct Posting {
    id: u32,
    /// Low bit is the orientation of the seed in the indexed sequence.
    position: u32,
}

impl Posting {
    pub(super) fn id(self) -> usize {
        self.id as usize
    }

    pub(super) fn offset(self) -> usize {
        (self.position >> 1) as usize
    }

    pub(super) fn forward(self) -> bool {
        self.position & 1 != 0
    }
}

// Keep up to two hits in the space of the Vec. A masked key must stay
// present so that later insertions cannot make it eligible again.
enum Postings {
    One(Posting),
    Two([Posting; 2]),
    Many(Vec<Posting>),
    Masked,
}

impl Postings {
    fn push(&mut self, hit: Posting) {
        match self {
            Self::One(first) => *self = Self::Two([*first, hit]),
            Self::Two([a, b]) => {
                let mut hits = Vec::with_capacity(4);
                hits.extend([*a, *b, hit]);
                *self = Self::Many(hits);
            }
            Self::Many(hits) if hits.len() < MAX_POSTINGS => hits.push(hit),
            Self::Many(_) => *self = Self::Masked,
            Self::Masked => {}
        }
    }
}

pub(super) struct SeedIndex {
    by_key: SeedMap<Postings>,
}

impl Default for SeedIndex {
    fn default() -> Self {
        Self {
            by_key: seed_map(0),
        }
    }
}

impl SeedIndex {
    pub(super) fn insert(&mut self, id: u32, seed: Seed) {
        let hit = Posting {
            id,
            position: 2 * seed.offset as u32 + u32::from(seed.forward()),
        };
        self.by_key
            .entry(seed.key())
            .and_modify(|list| list.push(hit))
            .or_insert(Postings::One(hit));
    }

    pub(super) fn get(&self, key: u64) -> &[Posting] {
        match self.by_key.get(&key) {
            Some(Postings::One(hit)) => std::slice::from_ref(hit),
            Some(Postings::Two(hits)) => hits,
            Some(Postings::Many(hits)) => hits,
            Some(Postings::Masked) | None => &[],
        }
    }
}

type CandidateKey = (usize, bool);
type Anchors = Vec<(usize, usize)>;

#[derive(Default)]
pub(super) struct Candidates {
    spare: [Anchors; 4],
    local: Vec<(CandidateKey, Anchors)>,
    by_key: FxHashMap<CandidateKey, Anchors>,
}

impl Candidates {
    // Recycle at most the four leading lists from this read.
    // Drop oversized buffers after unusually long or ambiguous reads.
    pub(super) fn clear(&mut self) {
        self.by_key.clear();
        if self.local.is_empty() {
            return;
        }
        // At most 64 KiB of anchor capacity survives in the four buffers
        // on a 64-bit target. The ranking vector has a separate bound.
        for (buffer, (_, mut anchors)) in self.spare.iter_mut().zip(self.local.drain(..)) {
            if anchors.capacity() <= 1024 {
                anchors.clear();
                *buffer = anchors;
            }
        }
        if self.local.capacity() > 256 {
            self.local = Vec::new();
        }
    }

    pub(super) fn push(&mut self, key: CandidateKey, anchor: (usize, usize)) {
        // Most reads revisit just a few keys. Use the ranking vector directly
        // until a fifth distinct key moves all lists to the map for this read.
        if self.by_key.is_empty() {
            if let Some((_, anchors)) = self.local.iter_mut().find(|(k, _)| *k == key) {
                anchors.push(anchor);
                return;
            }
            if self.local.len() < self.spare.len() {
                let mut list = std::mem::take(&mut self.spare[self.local.len()]);
                list.push(anchor);
                self.local.push((key, list));
                return;
            }
            self.by_key.extend(self.local.drain(..));
        }
        self.by_key.entry(key).or_default().push(anchor);
    }

    // Both consumers require at least two anchors and identical tie
    // ordering, but apply different cutoffs to the sorted list.
    pub(super) fn ranked(&mut self) -> &mut [(CandidateKey, Anchors)] {
        if self.local.is_empty() && self.by_key.is_empty() {
            return &mut [];
        }
        let supported = |(_, anchors): &(CandidateKey, Anchors)| anchors.len() >= 2;
        self.local.retain(supported);
        if !self.by_key.is_empty() {
            self.local.extend(
                std::mem::take(&mut self.by_key)
                    .into_iter()
                    .filter(supported),
            );
        }
        self.local
            .sort_unstable_by_key(|(key, anchors)| (Reverse(anchors.len()), *key));
        &mut self.local
    }
}

#[derive(Default)]
struct Groups {
    index: SeedIndex,
    candidates: Candidates,
    clusters: Vec<Cluster>,
    aligner: Aligner,
    overlap: bool,
}

impl Groups {
    fn push(
        &mut self,
        seq: Vec<u8>,
        sketch: Vec<Seed>,
        k: usize,
        platform: Platform,
    ) -> Result<()> {
        if sketch.len() < 2 {
            return Ok(());
        }
        if let Some((id, hit)) = self.closest(&seq, &sketch, k, platform) {
            let c = &mut self.clusters[id];
            if c.count < MAX_VOTERS {
                let offset = hit.range.start;
                if hit.range.len() != c.template.len() {
                    c.partial.push(hit.range);
                }
                c.changes
                    .extend(hit.edits.into_iter().map(|change| change.shifted(offset)));
            }
            c.count += 1;
        } else {
            self.insert(seq, sketch)?;
        }
        Ok(())
    }

    fn closest(
        &mut self,
        seq: &[u8],
        sketch: &[Seed],
        k: usize,
        platform: Platform,
    ) -> Option<(usize, Overlap)> {
        let candidates = &mut self.candidates;
        for seed in sketch {
            for hit in self.index.get(seed.key()) {
                let id = hit.id();
                let reverse = seed.forward() != hit.forward();
                if reverse && platform == Platform::OntDrna {
                    continue;
                }
                let a = hit.offset();
                let b = if reverse {
                    seq.len() - k - seed.offset
                } else {
                    seed.offset
                };
                let length = self.clusters[id].template.len();
                let tolerance = if self.overlap {
                    length.max(seq.len()) / 4
                } else {
                    (length / 20).clamp(10, 80)
                };
                if a.abs_diff(b) <= tolerance && length.abs_diff(seq.len()) <= tolerance {
                    candidates.push((id, reverse), (a, b));
                }
            }
        }
        let ranked = candidates.ranked();
        let mut best = None;
        let mut rc = None;
        for ((id, reverse), anchors) in ranked.iter_mut().take(4) {
            let (id, reverse) = (*id, *reverse);
            anchors.sort_unstable();
            let oriented = if reverse {
                rc.get_or_insert_with(|| reverse_complement_sequence(seq))
                    .as_slice()
            } else {
                seq
            };
            let template = &self.clusters[id].template;
            let matched = self
                .aligner
                .align(template, oriented, anchors, k, platform)
                .map(|(score, edits)| Overlap {
                    score,
                    range: 0..template.len(),
                    edits,
                })
                .or_else(|| {
                    if !self.overlap || anchors.len() < 3 {
                        return None;
                    }
                    self.aligner.overlap(
                        template,
                        oriented,
                        anchors,
                        k,
                        platform,
                        (template.len() / 4, oriented.len() / 4),
                    )
                });
            if let Some(hit) = matched {
                let score = hit.score;
                if best.as_ref().is_none_or(|(min, _, _)| score < *min) {
                    best = Some((score, id, hit));
                }
                if score == 0 {
                    break;
                }
            }
        }
        // Release oversized lists before the next memory check, including
        // after the last read or a run of reads without usable sketches.
        candidates.clear();
        best.map(|(_, id, edits)| (id, edits))
    }

    fn insert(&mut self, seq: Vec<u8>, sketch: Vec<Seed>) -> Result<()> {
        let cluster = u32::try_from(self.clusters.len())?;
        ensure!(
            seq.len() <= u32::MAX as usize / 2,
            "long read exceeds positional range"
        );
        for s in sketch {
            self.index.insert(cluster, s);
        }
        self.clusters.push(Cluster {
            template: seq,
            count: 1,
            changes: Vec::new(),
            partial: Vec::new(),
        });
        Ok(())
    }
}

#[derive(Default)]
pub struct ConsensusStats {
    pub input_records: usize,
    pub input_bases: usize,
    pub output_records: usize,
    pub output_bases: usize,
    pub supported_reads: usize,
    pub trimmed_bases: usize,
    pub polished_records: usize,
    pub clipped_overhang_bases: usize,
    pub partial_voters: usize,
}

/// Construct multi-read consensus transcripts without a short-read graph.
/// Input must already be split and adapter trimmed. Cluster sizes are
/// counts of compatible records, without library-size normalization.
pub fn assemble(
    input: &LongReads,
    output: &Path,
    report: Option<&Path>,
    min_len: usize,
    threads: usize,
    memory: MemoryLimit,
) -> Result<ConsensusStats> {
    assemble_with_options(
        input,
        output,
        report,
        min_len,
        threads,
        memory,
        ConsensusOptions::for_input(input),
    )
}

pub fn assemble_with_ends(
    input: &LongReads,
    output: &Path,
    report: Option<&Path>,
    min_len: usize,
    threads: usize,
    memory: MemoryLimit,
    ends: EndOptions,
) -> Result<ConsensusStats> {
    assemble_with_options(
        input,
        output,
        report,
        min_len,
        threads,
        memory,
        ConsensusOptions {
            ends,
            ..ConsensusOptions::for_input(input)
        },
    )
}

pub fn assemble_with_options(
    input: &LongReads,
    output: &Path,
    report: Option<&Path>,
    min_len: usize,
    threads: usize,
    memory: MemoryLimit,
    options: ConsensusOptions,
) -> Result<ConsensusStats> {
    assemble_with_assessment(
        input,
        ConsensusOutput {
            fasta: output,
            report,
            assessment: None,
        },
        min_len,
        threads,
        memory,
        options,
    )
}

/// Outputs for a long-only run, with optional final catalog assessment.
pub struct ConsensusOutput<'a> {
    pub fasta: &'a Path,
    pub report: Option<&'a Path>,
    pub assessment: Option<&'a dyn Assessment>,
}

/// Optionally score the final, polished consensus catalog.
pub fn assemble_with_assessment(
    input: &LongReads,
    destinations: ConsensusOutput<'_>,
    min_len: usize,
    threads: usize,
    memory: MemoryLimit,
    options: ConsensusOptions,
) -> Result<ConsensusStats> {
    let ConsensusOutput {
        fasta: output,
        report,
        assessment,
    } = destinations;
    let ends = options.ends;
    ensure!(
        !options.polish || input.platform == Platform::OntDrna,
        "--long-polish requires --long-platform ont-drna"
    );
    ensure!(
        !options.polish || can_reread(&input.path),
        "--long-polish requires a re-readable regular input file"
    );
    ensure!(
        input.resolved.is_none(),
        "--long-resolved requires short reads"
    );
    ensure!(
        input.combined.is_none(),
        "--long-combined requires short reads"
    );
    ensure!(!input.map_only, "--long-map-only requires short reads");
    ensure!(
        min_len > 0 && threads > 0,
        "minimum length and thread count must be positive"
    );
    validate_paths(
        &[("long", Some(&input.path))],
        &[
            ("output", Some(output)),
            ("report", report),
            ("long-evidence", input.evidence.as_deref()),
        ],
        assessment,
    )?;
    memory.check("long-read startup")?;
    let threads = threads.min(std::thread::available_parallelism().map_or(1, usize::from));
    let (mut stats, mut catalog, excluded_alignments) =
        build(input, min_len, threads, memory, options)?;
    if options.polish {
        // Re-index once so newly corrected anchors can recruit additional
        // evidence. Start each round with fresh counts from the raw reads.
        let original = catalog.clone();
        for _ in 0..2 {
            if super::polish::round(input, &mut catalog, &stats, min_len, threads, memory, ends)?
                == 0
            {
                break;
            }
        }
        stats.polished_records = catalog
            .iter()
            .zip(&original)
            .filter(|(a, b)| a != b)
            .count();
        stats.output_bases = catalog.iter().map(|(seq, _)| seq.len()).sum();
    }
    if let Some(assessment) = assessment {
        assessment.evaluate(&mut catalog.iter().map(|(seq, _)| seq.as_slice()), None)?;
    }
    let k = seed_length(input.platform);
    if let Some(file) = &input.evidence {
        atomic(file, |out| {
            writeln!(out, "transcript\tcluster_reads\tconsensus_reads")?;
            for (i, (_, count)) in catalog.iter().enumerate() {
                writeln!(out, "tx{}\t{count}\t{}", i + 1, (*count).min(MAX_VOTERS))?;
            }
            Ok(())
        })?;
    }
    if let Some(path) = report {
        atomic(path, |out| {
            writeln!(out, "engine\tlong-consensus")?;
            writeln!(out, "threads\t{threads}")?;
            writeln!(out, "long_platform\t{}", input.platform.name())?;
            writeln!(out, "long_seed_k\t{k}")?;
            writeln!(out, "long_records\t{}", stats.input_records)?;
            if excluded_alignments > 0 {
                writeln!(out, "long_excluded_alignments\t{}", excluded_alignments)?;
            }
            writeln!(out, "long_bases\t{}", stats.input_bases)?;
            writeln!(out, "long_supported_reads\t{}", stats.supported_reads)?;
            writeln!(out, "output_records\t{}", stats.output_records)?;
            writeln!(out, "output_bases\t{}", stats.output_bases)?;
            if options.sort {
                writeln!(out, "long_sort\tlength")?;
                if ends.overlap && ends.trim_polya {
                    writeln!(
                        out,
                        "long_clipped_overhang_bases\t{}",
                        stats.clipped_overhang_bases
                    )?;
                }
            }
            if options.polish {
                writeln!(out, "long_polished_records\t{}", stats.polished_records)?;
            }
            if ends.overlap {
                writeln!(out, "long_partial_voters\t{}", stats.partial_voters)?;
            }
            if ends.trim_polya {
                writeln!(out, "long_trimmed_bases\t{}", stats.trimmed_bases)?;
            }
            if let Some(limit) = memory.bytes() {
                writeln!(out, "max_memory_bytes\t{limit}")?;
                writeln!(
                    out,
                    "assembly_peak_rss_bytes\t{}",
                    crate::memory::peak_rss()?
                )?;
            }
            Ok(())
        })?;
    }
    atomic(output, |out| {
        for (i, (seq, _)) in catalog.iter().enumerate() {
            fasta_record(out, format_args!("tx{}", i + 1), seq)?;
        }
        Ok(())
    })?;
    Ok(stats)
}

pub(super) type Catalog = Vec<(Vec<u8>, usize)>;
pub(super) fn seed_length(platform: Platform) -> usize {
    match platform {
        Platform::PacBio => 21,
        Platform::Auto => 17,
        Platform::OntCdna => 13,
        Platform::OntDrna => 11,
    }
}

// A fixed window keeps ordering independent of thread count and RAM budget.
// Retain only raw bases until each small sketch batch is about to run.
fn template_batches(
    reader: &mut Reads,
    memory: MemoryLimit,
    sort: bool,
    mut visit: impl FnMut(Vec<Vec<u8>>) -> Result<()>,
) -> Result<(usize, usize)> {
    if !sort {
        return super::batches(reader, memory, visit);
    }
    let mut window = Vec::new();
    let mut size = 0;
    let mut flush = |window: &mut Vec<Vec<u8>>| -> Result<()> {
        window.sort_by_key(|seq| Reverse(seq.len()));
        let mut batch = Vec::new();
        let mut bases = 0;
        for seq in window.drain(..) {
            bases += seq.len();
            batch.push(seq);
            if super::batch_full(bases, batch.len()) {
                visit(std::mem::take(&mut batch))?;
                bases = 0;
            }
        }
        if !batch.is_empty() {
            visit(batch)?;
        }
        Ok(())
    };
    let totals = super::batches(reader, memory, |batch| {
        for seq in batch {
            size += seq.len();
            window.push(seq);
            if size >= 512 * 1024 * 1024 || window.len() == 131_072 {
                flush(&mut window)?;
                size = 0;
            }
        }
        Ok(())
    })?;
    flush(&mut window)?;
    Ok(totals)
}

fn build(
    input: &LongReads,
    min_len: usize,
    threads: usize,
    memory: MemoryLimit,
    options: ConsensusOptions,
) -> Result<(ConsensusStats, Catalog, u64)> {
    let ends = options.ends;
    let k = seed_length(input.platform);
    let mut stats = ConsensusStats::default();
    let mut reader = Reads::long(&input.path)?;
    let mut groups = Groups {
        overlap: ends.overlap,
        ..Groups::default()
    };
    (stats.input_records, stats.input_bases) =
        template_batches(&mut reader, memory, options.sort, |mut batch| {
            if ends.trim_polya {
                for seq in &mut batch {
                    let before = seq.len();
                    trim_tail(seq);
                    stats.trimmed_bases += before - seq.len();
                }
            }
            let workers = threads.min(batch.len());
            let width = batch.len().div_ceil(workers);
            let sketches = crate::parallel::ordered(workers, |i| {
                batch
                    .iter()
                    .skip(i * width)
                    .take(width)
                    .map(|seq| sketch(seq, k))
                    .collect::<Vec<_>>()
            })?;
            for (i, (seq, seeds)) in batch
                .into_iter()
                .zip(sketches.into_iter().flatten())
                .enumerate()
            {
                if i % 128 == 0 {
                    memory.check("long-read clustering")?;
                }
                groups.push(seq, seeds, k, input.platform)?;
            }
            memory.check("long-read clustering")
        })?;
    let excluded_alignments = reader.counts.excluded;
    drop(groups.index);
    let mut catalog = Vec::new();
    for c in groups.clusters.into_iter().filter(|c| c.count >= 2) {
        let voters = c.count.min(MAX_VOTERS);
        let mut seq = if c.partial.is_empty() {
            consensus(&c.template, c.changes, voters)
        } else {
            partial_consensus(&c.template, c.changes, voters, &c.partial)
        };
        // Longest-first can promote a concatenated molecule over every
        // shorter insert that supports only its core. A full-length voter
        // validates both flanks. With only partial voters, bound a long
        // overhang by the outermost covered position on each side.
        if options.sort && ends.trim_polya && c.partial.len() == voters - 1 {
            let left = c.partial.iter().map(|r| r.start).min().unwrap();
            let right = c.template.len() - c.partial.iter().map(|r| r.end).max().unwrap();
            // No edits can occur in uncovered flanks. Count from either end
            // of the consensus to allow for indels in the shared interval.
            let len = c.template.len();
            if right >= 100
                && internal_tail(&c.template[(len - right).saturating_sub(100)..len - 50])
            {
                seq.truncate(seq.len() - right);
                stats.clipped_overhang_bases += right;
            }
            if left >= 100 && internal_tail(&c.template[50..(left + 100).min(len)]) {
                seq.drain(..left);
                stats.clipped_overhang_bases += left;
            }
        }
        if seq.len() >= min_len {
            stats.output_bases += seq.len();
            stats.supported_reads += c.count;
            stats.partial_voters += c.partial.len();
            catalog.push((seq, c.count));
        }
    }
    stats.output_records = catalog.len();
    memory.check("long-read consensus")?;
    Ok((stats, catalog, excluded_alignments))
}

// Prefer existing graph paths over a close consensus. For new material
// give the cluster with the most reads first choice, with stable ties.
// Exact duplicates are also caught when every seed is repetitive.
pub(super) fn supplement(
    input: &LongReads,
    assembly: &crate::paths::Assembly,
    min_len: usize,
    threads: usize,
    memory: MemoryLimit,
) -> Result<Catalog> {
    let (_, mut consensus, _) =
        build(input, min_len, threads, memory, ConsensusOptions::default())?;
    consensus.sort_by_key(|(_, count)| Reverse(*count));
    let mut groups = Groups::default();
    let k = seed_length(Platform::PacBio);
    let mut seen = HashSet::new();
    for (i, tx) in assembly.transcripts.iter().enumerate() {
        if i % 512 == 0 {
            memory.check("catalog index")?;
        }
        seen.insert(tx.sequence.as_slice());
        groups.insert(tx.sequence.clone(), sketch(&tx.sequence, k))?;
    }
    let mut keep = Vec::new();
    for (i, (seq, _)) in consensus.iter().enumerate() {
        if i % 512 == 0 {
            memory.check("catalog comparison")?;
        }
        if seen.contains(seq.as_slice())
            || seen.contains(reverse_complement_sequence(seq).as_slice())
        {
            continue;
        }
        let seeds = sketch(seq, k);
        if groups.closest(seq, &seeds, k, Platform::PacBio).is_some() {
            continue;
        }
        groups.insert(seq.clone(), seeds)?;
        seen.insert(seq.as_slice());
        keep.push(i);
    }
    drop(seen);
    drop(groups);
    Ok(keep
        .into_iter()
        .map(|i| std::mem::take(&mut consensus[i]))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    #[test]
    fn seed_index_matches_ordered_lists_and_never_revives_masked_keys() {
        #[cfg(target_pointer_width = "64")]
        assert_eq!(
            std::mem::size_of::<Postings>(),
            std::mem::size_of::<Vec<Posting>>()
        );
        let mut index = SeedIndex::default();
        let mut expected = HashMap::<_, Vec<_>>::new();
        assert!(index.get(0).is_empty());
        for round in 0..=2 * MAX_POSTINGS {
            for key in 0..=257u64 {
                if round > (key as usize % (2 * MAX_POSTINGS + 1)) {
                    continue;
                }
                let id = u32::MAX - round as u32;
                let offset = u32::MAX as usize / 2 - key as usize;
                let forward = (round + key as usize) & 1 == 0;
                index.insert(id, Seed::new(key, offset, forward));
                let list = expected.entry(key).or_default();
                list.push((id as usize, offset, forward));
                let hits = index.get(key);
                if list.len() <= MAX_POSTINGS {
                    assert!(hits
                        .iter()
                        .map(|h| (h.id(), h.offset(), h.forward()))
                        .eq(list.iter().copied()));
                } else {
                    assert!(hits.is_empty());
                }
            }
        }
        assert!(matches!(index.by_key[&0], Postings::One(_)));
        assert!(matches!(index.by_key[&1], Postings::Two(_)));
        assert!(matches!(index.by_key[&2], Postings::Many(_)));
        assert!(matches!(
            index.by_key[&(MAX_POSTINGS as u64)],
            Postings::Masked
        ));
    }

    #[test]
    fn a_long_read_does_not_pin_oversized_anchor_buffers() {
        let mut candidates = Candidates::default();
        for i in 0..4096 {
            candidates.push((1, false), (i, i));
        }
        assert_eq!(candidates.ranked()[0].1.len(), 4096);
        candidates.clear();
        assert!(candidates.spare.iter().all(|list| list.capacity() <= 1024));
        candidates.push((1, false), (9, 9));
        assert!(candidates.ranked().is_empty());
    }

    #[test]
    fn ranked_lists_match_the_original_map_including_anchor_order() {
        let mut candidates = Candidates::default();
        for keys in [0usize, 1, 2, 3, 4, 5, 24, 257, 0, 2, 5, 1, 4] {
            candidates.clear();
            let mut map = HashMap::<_, Vec<_>>::new();
            // Revisit hot keys before and after the fifth key. Twin keys
            // differ only in strand. Leave one singleton among long ties.
            for pass in 0..32 {
                let width = if pass < 16 { keys.min(4) } else { keys };
                for j in 0..width {
                    if j == 2 && pass > 0 {
                        continue;
                    }
                    let cluster = match j / 2 {
                        0 => u32::MAX,
                        1 => 0,
                        2 => 1 << 31,
                        other => other as u32,
                    };
                    let reverse = j % 2 == 0;
                    let key = (cluster as usize, reverse);
                    let anchor = (pass % 7, usize::MAX - j);
                    candidates.push(key, anchor);
                    map.entry(key).or_default().push(anchor);
                }
            }
            let mut expected: Vec<_> = map.into_iter().filter(|(_, a)| a.len() >= 2).collect();
            expected.sort_unstable_by_key(|(key, a)| (Reverse(a.len()), *key));
            assert_eq!(candidates.ranked(), expected.as_slice());
        }
    }

    fn dna(n: usize) -> Vec<u8> {
        let mut state = 71u64;
        (0..n)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect()
    }

    #[test]
    fn seed_preserves_key_strand_and_full_width_offset() {
        #[cfg(target_pointer_width = "64")]
        assert_eq!(std::mem::size_of::<Seed>(), 16);
        for key in [0, 1, (1 << 42) - 1, 1 << 62, u64::MAX >> 1] {
            for offset in [0, 1, 17, usize::MAX / 2 + 1, usize::MAX] {
                for forward in [false, true] {
                    let s = Seed::new(key, offset, forward);
                    assert_eq!((s.key(), s.offset, s.forward()), (key, offset, forward));
                    assert_eq!(s.oriented_key(), (key << 1) | u64::from(forward));
                }
            }
        }
    }

    // Keep the old fields separate. Group the thinned tuples by canonical
    // key independently of the in-place compaction in sketch.
    fn tuple_sketch(seq: &[u8], k: usize) -> Vec<(u64, usize, bool)> {
        let mut tuples = Vec::new();
        seeds(seq, k, |key, offset, forward| {
            let shift = if k >= 19 { 61 } else { 63 };
            if key.wrapping_mul(0x9e3779b97f4a7c15) >> shift == 0 {
                tuples.push((key, offset, forward));
            }
        });
        tuples.sort_unstable_by_key(|t| t.0);
        tuples
            .chunk_by(|a, b| a.0 == b.0)
            .filter(|g| g.len() == 1)
            .map(|g| g[0])
            .collect()
    }

    #[test]
    fn sketches_match_ordered_tuples_for_all_platforms() {
        let seq = dna(8192);
        let rc = reverse_complement_sequence(&seq);
        let mirrored = [seq.as_slice(), b"N", &rc].concat();
        let long = dna(32 * 1024 + 513);
        let sparse = [vec![b'N'; 4096].as_slice(), &seq[..256]].concat();
        let mut mixed = Vec::new();
        for (byte, part) in (0..=u8::MAX).zip(seq.as_chunks::<32>().0) {
            mixed.push(byte);
            mixed.extend(part.iter().map(|&b| match b {
                b'T' => b'u',
                _ => b.to_ascii_lowercase(),
            }));
        }
        for (platform, k) in [
            (Platform::PacBio, 21),
            (Platform::Auto, 17),
            (Platform::OntCdna, 13),
            (Platform::OntDrna, 11),
        ] {
            assert_eq!(seed_length(platform), k);
            let mut scratch = Vec::new();
            let mut check = |read: &[u8]| {
                let tuple = |s: &Seed| (s.key(), s.offset, s.forward());
                let actual: Vec<_> = sketch_into(read, k, &mut scratch)
                    .iter()
                    .map(tuple)
                    .collect();
                assert_eq!(actual, tuple_sketch(read, k), "{platform:?}");
                assert!(sketch(read, k).iter().map(tuple).eq(actual.iter().copied()));
                actual
            };
            for read in [&seq[..0], &seq[..k - 1], &seq, &rc, &mixed, &sparse, &long] {
                check(read);
            }
            assert!(check(&[]).is_empty());
            assert!(check(&mirrored).is_empty());

            // Key zero always survives thinning. Isolate exact k-mers at
            // odd offsets and force both same- and cross-strand repeats.
            let mut read = vec![b'A'; k + 1];
            assert!(check(&read).is_empty());
            read[0] = b'N';
            assert_eq!(check(&read), [(0, 1, true)]);
            let reverse = vec![b'T'; k];
            assert_eq!(check(&reverse), [(0, 0, false)]);
            read.push(b'N');
            read.extend_from_slice(&reverse);
            assert!(check(&read).is_empty());
        }
    }

    #[test]
    fn exact_matches_respect_strand_and_minimum_support() {
        let seq = dna(620);
        let rc = reverse_complement_sequence(&seq);
        for platform in [
            Platform::PacBio,
            Platform::Auto,
            Platform::OntCdna,
            Platform::OntDrna,
        ] {
            let k = seed_length(platform);
            let mut groups = Groups::default();
            let seeds = sketch(&seq, k);
            groups.insert(seq.clone(), seeds.clone()).unwrap();
            assert!(groups.closest(&seq, &seeds[..1], k, platform).is_none());
            let (_, hit) = groups.closest(&seq, &seeds, k, platform).unwrap();
            assert_eq!(hit.score, 0);
            let reverse = groups.closest(&rc, &sketch(&rc, k), k, platform);
            assert_eq!(reverse.is_some(), platform != Platform::OntDrna);
        }
    }

    #[test]
    fn tied_partial_hits_keep_the_first_cluster_and_relative_edits() {
        let k = seed_length(Platform::PacBio);
        for len in [620, 1901, 8192] {
            let template = dna(len);
            let mut groups = Groups {
                overlap: true,
                ..Groups::default()
            };
            let range = len / 10..len - len / 12;
            let mut partial = template[range.clone()].to_vec();
            let pos = partial.len() / 2;
            partial[pos] = b'N';
            let rc = reverse_complement_sequence(&partial);
            for count in [0, 1, 4, 5, MAX_POSTINGS, MAX_POSTINGS + 1] {
                while groups.clusters.len() < count {
                    groups
                        .insert(template.clone(), sketch(&template, k))
                        .unwrap();
                }
                for query in [&partial, &rc] {
                    let result = groups.closest(query, &sketch(query, k), k, Platform::PacBio);
                    if count == 0 || count > MAX_POSTINGS {
                        assert!(result.is_none());
                        continue;
                    }
                    let (id, hit) = result.unwrap();
                    assert_eq!(id, 0);
                    assert_eq!(hit.score, len - partial.len() + 1);
                    assert_eq!(hit.range, range);
                    assert_eq!(hit.edits, [Change::Base(pos, b'N')]);
                }
            }
        }
    }

    #[test]
    fn tied_fifth_hit_is_not_tried_after_four_failures() {
        let k = seed_length(Platform::PacBio);
        let seq = dna(1900);
        let seeds = sketch(&seq, k);
        let mut groups = Groups::default();
        // The extension fits the admission tolerance but exceeds the
        // global alignment budget. Give all five templates the same anchors.
        let mut extended = seq.clone();
        extended.extend([b'A'; 75]);
        for _ in 0..4 {
            groups.insert(extended.clone(), seeds.clone()).unwrap();
        }
        groups.insert(seq.clone(), seeds.clone()).unwrap();
        assert!(groups.closest(&seq, &seeds, k, Platform::PacBio).is_none());
        groups.clusters[3].template = seq.clone();
        assert_eq!(
            groups.closest(&seq, &seeds, k, Platform::PacBio).unwrap().0,
            3
        );
    }
}
