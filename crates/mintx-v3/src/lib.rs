//! Sparse, fragment-supported assembly of short-read transcript isoforms.

mod compact;
mod filters;
pub mod genetic_code;
mod graph;
mod input;
mod output;
mod overlap;
mod paths;
pub mod representatives;
mod simplify;

use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

use anyhow::{ensure, Result};
use mintx_io::paths::validate_paths;

use compact::Compact;
use graph::STEP;
use input::InputStats;
use simplify::Pruned;

/// Substitution correction before sparse graph construction.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Correction {
    /// Estimate noise from bases surrounded by the same flanking sequence.
    #[default]
    Auto,
    On,
    Off,
}

impl std::str::FromStr for Correction {
    type Err = &'static str;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "auto" => Ok(Self::Auto),
            "on" => Ok(Self::On),
            "off" => Ok(Self::Off),
            _ => Err("expected auto, on or off"),
        }
    }
}

#[derive(Debug)]
pub struct Config {
    pub left: PathBuf,
    pub right: Option<PathBuf>,
    pub output: PathBuf,
    pub report: Option<PathBuf>,
    pub confidence: Option<PathBuf>,
    pub gfa: Option<PathBuf>,
    /// Zero selects an odd k from the median left read length.
    pub k: usize,
    pub min_len: usize,
}

/// Optional additional files. The main assembly always retains all isoforms.
pub struct RepresentativeOutput {
    pub fasta: PathBuf,
    pub map: Option<PathBuf>,
}

/// Library model for path inference. No taxonomic information is inferred.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Organism {
    #[default]
    Eukaryote,
    Prokaryote,
}

impl std::str::FromStr for Organism {
    type Err = &'static str;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "eukaryote" => Ok(Self::Eukaryote),
            "prokaryote" => Ok(Self::Prokaryote),
            _ => Err("expected eukaryote or prokaryote"),
        }
    }
}

/// Optional v3 settings. Default values preserve the ordinary assembly.
#[derive(Default)]
pub struct Options {
    pub organism: Organism,
    pub genetic_code: representatives::GeneticCode,
    pub deep_support: bool,
    pub filtered: Option<PathBuf>,
    pub scratch: Option<PathBuf>,
}

/// Select whether fragment edge runs use temporary storage.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FragmentStorage {
    #[default]
    Auto,
    Memory,
    Disk,
}

impl std::str::FromStr for FragmentStorage {
    type Err = &'static str;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "auto" => Ok(Self::Auto),
            "memory" => Ok(Self::Memory),
            "disk" => Ok(Self::Disk),
            _ => Err("expected auto, memory or disk"),
        }
    }
}

/// Decide how to use segment support counts at or above 255 votes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum HighDepth {
    #[default]
    Auto,
    On,
    Off,
}

impl std::str::FromStr for HighDepth {
    type Err = &'static str;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "auto" => Ok(Self::Auto),
            "on" => Ok(Self::On),
            "off" => Ok(Self::Off),
            _ => Err("expected auto, on or off"),
        }
    }
}

/// CLI defaults. The older Options entry points retain their explicit
/// boolean and directory semantics for existing Rust callers.
#[derive(Default)]
pub struct Settings {
    pub organism: Organism,
    pub genetic_code: representatives::GeneticCode,
    pub orf_starts: Option<representatives::OrfStarts>,
    pub high_depth: HighDepth,
    pub filtered: Option<PathBuf>,
    pub fragment_storage: FragmentStorage,
    pub scratch_dir: Option<PathBuf>,
}

impl Config {
    fn validate(
        &self,
        representatives: Option<&RepresentativeOutput>,
        options: &Settings,
    ) -> Result<()> {
        ensure!(
            self.k == 0 || (self.k % 2 == 1 && (15..=31).contains(&self.k)),
            "v3 k must be 0 (automatic) or odd between 15 and 31"
        );
        ensure!(
            self.min_len > 0,
            "minimum transcript length must be positive"
        );
        ensure!(
            options.fragment_storage != FragmentStorage::Memory || options.scratch_dir.is_none(),
            "--scratch-dir is incompatible with --fragment-storage memory"
        );
        validate_paths(
            &[("left", Some(&self.left)), ("right", self.right.as_deref())],
            &[
                ("output", Some(&self.output)),
                ("report", self.report.as_deref()),
                ("v3-filtered", options.filtered.as_deref()),
                ("component-confidence", self.confidence.as_deref()),
                ("gfa", self.gfa.as_deref()),
                (
                    "representatives",
                    representatives.map(|r| r.fasta.as_path()),
                ),
                (
                    "representative-map",
                    representatives.and_then(|r| r.map.as_deref()),
                ),
            ],
            None,
        )
    }
}

pub struct Stats {
    pub k: usize,
    pub threads: usize,
    pub vertices: usize,
    pub edges: usize,
    pub segments: usize,
    pub output_records: usize,
    pub output_bases: usize,
    pub representative_records: Option<usize>,
    pub total_ms: u128,
    organism: Organism,
    genetic_code: representatives::GeneticCode,
    orf_starts: representatives::OrfStarts,
    high_depth: HighDepth,
    deep_incomplete: usize,
    fragment_storage: FragmentStorage,
    keep_short_fragments: bool,
    high_depth_segments: usize,
    saturated_segments: usize,
    dense_fragments: usize,
    scratch_bytes: usize,
    retry_paths: usize,
    filtered: filters::Counts,
    input: InputStats,
    pruned: Pruned,
    completed_ends: usize,
    completed_bases: usize,
    links: usize,
    bridges: usize,
    overlap_bridges: usize,
    phased_paths: usize,
    splice_paths: usize,
    tandem_paths: usize,
    trimmed_ends: usize,
    trimmed_bases: usize,
    build_ms: u128,
    simplify_ms: u128,
    compact_ms: u128,
    inference_ms: u128,
}

impl Stats {
    fn report(&self, out: &mut impl Write, config: &Config) -> Result<()> {
        writeln!(out, "engine\tv3")?;
        writeln!(out, "k\t{}", self.k)?;
        writeln!(out, "threads\t{}", self.threads)?;
        writeln!(out, "syncmer_s\t{}", self.k - STEP)?;
        writeln!(out, "min_len\t{}", config.min_len)?;
        writeln!(out, "input_records\t{}", self.input.records)?;
        writeln!(out, "input_bases\t{}", self.input.bases)?;
        writeln!(out, "merged_pairs\t{}", self.input.merged)?;
        let sample = &self.input.overlap;
        let mode = match sample.mode() {
            _ if sample.pairs == 0 => "single",
            overlap::Mode::Separate => "separate",
            overlap::Mode::Standard => "standard",
            overlap::Mode::Noisy => "noisy",
        };
        writeln!(out, "mate_overlap\t{mode}")?;
        writeln!(out, "sample_pairs\t{}", sample.pairs)?;
        writeln!(out, "sample_overlap_pairs\t{}", sample.hits)?;
        writeln!(out, "sample_overlap_bases\t{}", sample.bases)?;
        writeln!(out, "sample_overlap_errors\t{}", sample.errors)?;
        writeln!(out, "sample_adapter_pairs\t{}", sample.adapter_pairs)?;
        writeln!(
            out,
            "adapter_clipped_pairs\t{}",
            self.input.adapter_clipped_pairs
        )?;
        writeln!(
            out,
            "adapter_clipped_bases\t{}",
            self.input.adapter_clipped_bases
        )?;
        writeln!(
            out,
            "correction_sample_fragments\t{}",
            self.input.sample.fragments
        )?;
        writeln!(out, "sample_centers\t{}", self.input.sample.centers)?;
        writeln!(out, "sample_discordant\t{}", self.input.sample.discordant)?;
        writeln!(out, "correction\t{}", self.input.correction)?;
        writeln!(out, "corrected_reads\t{}", self.input.corrected_reads)?;
        writeln!(out, "corrected_bases\t{}", self.input.corrected_bases)?;
        writeln!(out, "graph_nodes\t{}", self.vertices)?;
        writeln!(out, "observed_edges\t{}", self.edges)?;
        writeln!(out, "removed_low_fraction\t{}", self.pruned.low_fraction)?;
        writeln!(out, "removed_tips\t{}", self.pruned.tips)?;
        writeln!(out, "removed_bubbles\t{}", self.pruned.bubbles)?;
        writeln!(out, "removed_crossovers\t{}", self.pruned.crossovers)?;
        writeln!(out, "unitigs\t{}", self.segments)?;
        writeln!(out, "completed_ends\t{}", self.completed_ends)?;
        writeln!(out, "completed_bases\t{}", self.completed_bases)?;
        writeln!(out, "fragment_links\t{}", self.links)?;
        writeln!(out, "fragment_bridges\t{}", self.bridges)?;
        writeln!(out, "overlap_bridges\t{}", self.overlap_bridges)?;
        writeln!(out, "trimmed_ends\t{}", self.trimmed_ends)?;
        writeln!(out, "trimmed_bases\t{}", self.trimmed_bases)?;
        writeln!(out, "phased_paths\t{}", self.phased_paths)?;
        writeln!(out, "splice_paths\t{}", self.splice_paths)?;
        writeln!(out, "tandem_paths\t{}", self.tandem_paths)?;
        let organism = match self.organism {
            Organism::Eukaryote => "eukaryote",
            Organism::Prokaryote => "prokaryote",
        };
        writeln!(out, "organism\t{organism}")?;
        let depth = match self.high_depth {
            HighDepth::Auto => "auto",
            HighDepth::On => "on",
            HighDepth::Off => "off",
        };
        writeln!(out, "high_depth_mode\t{depth}")?;
        writeln!(
            out,
            "deep_support\t{}",
            self.high_depth == HighDepth::On || self.deep_incomplete > 0
        )?;
        writeln!(
            out,
            "high_depth_incomplete_records\t{}",
            self.deep_incomplete
        )?;
        let storage = match self.fragment_storage {
            FragmentStorage::Auto => "auto",
            FragmentStorage::Memory => "memory",
            FragmentStorage::Disk => "disk",
        };
        writeln!(out, "fragment_storage_mode\t{storage}")?;
        writeln!(
            out,
            "fragment_storage\t{}",
            if self.scratch_bytes > 0 {
                "disk"
            } else {
                "memory"
            }
        )?;
        writeln!(out, "keep_short_fragments\t{}", self.keep_short_fragments)?;
        writeln!(out, "segments_ge255\t{}", self.high_depth_segments)?;
        writeln!(out, "segments_saturated\t{}", self.saturated_segments)?;
        writeln!(out, "dense_fragments_skipped\t{}", self.dense_fragments)?;
        writeln!(out, "fragment_scratch_bytes\t{}", self.scratch_bytes)?;
        writeln!(out, "retry_paths\t{}", self.retry_paths)?;
        self.filtered.report(out)?;
        writeln!(out, "output_records\t{}", self.output_records)?;
        writeln!(out, "output_bases\t{}", self.output_bases)?;
        if let Some(count) = self.representative_records {
            writeln!(out, "genetic_code\t{}", self.genetic_code.number())?;
            let starts = match self.orf_starts {
                representatives::OrfStarts::Atg => "atg",
                representatives::OrfStarts::Table => "table",
            };
            writeln!(out, "orf_starts\t{starts}")?;
            writeln!(out, "representative_records\t{count}")?;
        }
        writeln!(out, "build_ms\t{}", self.build_ms)?;
        writeln!(out, "simplify_ms\t{}", self.simplify_ms)?;
        writeln!(out, "compact_ms\t{}", self.compact_ms)?;
        writeln!(out, "inference_ms\t{}", self.inference_ms)?;
        writeln!(out, "total_ms\t{}", self.total_ms)?;
        Ok(())
    }
}

/// Assemble paired (inward-facing) or single-end reads. The graph and all
/// fragment evidence are kept in memory. Input and output paths must differ.
pub fn run(config: Config) -> Result<Stats> {
    run_with_threads(config, DEFAULT_THREADS)
}

pub const DEFAULT_THREADS: usize = 4;

/// Limit the reader, preparation workers and graph writer together. Use one
/// thread to perform every step on the calling thread without queues.
pub fn run_with_threads(config: Config, threads: usize) -> Result<Stats> {
    run_with_correction(config, threads, Correction::Auto)
}

/// Set both the thread budget and read correction policy.
pub fn run_with_correction(
    config: Config,
    threads: usize,
    correction: Correction,
) -> Result<Stats> {
    run_with_options(config, threads, correction, false)
}

/// Set the thread budget, correction policy and paired-fragment retention.
/// Keeping short fragments bypasses both short paired-fragment filters.
/// The normal depth and minimum length checks still apply.
pub fn run_with_options(
    config: Config,
    threads: usize,
    correction: Correction,
    keep_short_fragments: bool,
) -> Result<Stats> {
    run_with_outputs(config, threads, correction, keep_short_fragments, None)
}

/// Assemble and optionally select representatives using the inferred paths.
pub fn run_with_outputs(
    config: Config,
    threads: usize,
    correction: Correction,
    keep_short_fragments: bool,
    representatives: Option<RepresentativeOutput>,
) -> Result<Stats> {
    assemble(
        config,
        threads,
        correction,
        keep_short_fragments,
        representatives,
        Options::default(),
    )
}

/// Assemble with optional diagnostics, preserving the existing entry points.
pub fn assemble(
    config: Config,
    threads: usize,
    correction: Correction,
    keep_short_fragments: bool,
    representatives: Option<RepresentativeOutput>,
    options: Options,
) -> Result<Stats> {
    let starts = options.genetic_code.default_starts();
    assemble_with_starts(
        config,
        threads,
        correction,
        keep_short_fragments,
        representatives,
        options,
        starts,
    )
}

/// Assemble with an explicit initiation policy for representative selection.
pub fn assemble_with_starts(
    config: Config,
    threads: usize,
    correction: Correction,
    keep_short_fragments: bool,
    representatives: Option<RepresentativeOutput>,
    options: Options,
    orf_starts: representatives::OrfStarts,
) -> Result<Stats> {
    assemble_configured(
        config,
        threads,
        correction,
        keep_short_fragments,
        representatives,
        Settings {
            organism: options.organism,
            genetic_code: options.genetic_code,
            orf_starts: Some(orf_starts),
            high_depth: if options.deep_support {
                HighDepth::On
            } else {
                HighDepth::Off
            },
            filtered: options.filtered,
            fragment_storage: if options.scratch.is_some() {
                FragmentStorage::Disk
            } else {
                FragmentStorage::Memory
            },
            scratch_dir: options.scratch,
        },
    )
}

/// Assemble with independent storage and high-depth policies.
pub fn assemble_configured(
    config: Config,
    threads: usize,
    correction: Correction,
    keep_short_fragments: bool,
    representatives: Option<RepresentativeOutput>,
    options: Settings,
) -> Result<Stats> {
    config.validate(representatives.as_ref(), &options)?;
    let orf_starts = options
        .orf_starts
        .unwrap_or_else(|| options.genetic_code.default_starts());
    let mut audit = filters::Audit::new(options.filtered.as_deref())?;
    ensure!(threads > 0, "v3 thread count must be positive");
    let threads = threads.min(std::thread::available_parallelism().map_or(1, usize::from));
    let start = Instant::now();
    let (mut graph, mut fragments, input) = input::load(
        &config.left,
        config.right.as_deref(),
        config.k,
        threads,
        correction,
        options.fragment_storage,
        options.scratch_dir.as_deref(),
    )?;
    let scratch_bytes = fragments.scratch_bytes();
    let k = graph.k;
    let vertices = graph.vertices();
    let edges = graph.edges();
    let build_ms = start.elapsed().as_millis();
    let stage = Instant::now();
    let pruned = graph.simplify();
    let simplify_ms = stage.elapsed().as_millis();
    let stage = Instant::now();
    let (mut graph, translation, (completed_ends, completed_bases)) =
        Compact::build(graph, std::mem::take(&mut fragments.tails));
    let compact_ms = stage.elapsed().as_millis();
    let stage = Instant::now();
    let paired_read_len = (config.right.is_some() && !keep_short_fragments)
        .then(|| (input.bases / input.records) as usize);
    let assembly = paths::infer(
        &mut graph,
        translation,
        fragments,
        config.min_len,
        paired_read_len,
        &mut audit,
        &options,
    )?;
    let filtered = audit.finish(options.filtered.as_deref())?;
    let inference_ms = stage.elapsed().as_millis();
    let selection = representatives.as_ref().map(|paths| {
        (
            paths,
            representatives::select(
                &graph,
                &assembly.transcripts,
                options.genetic_code,
                orf_starts,
            ),
        )
    });
    let stats = Stats {
        organism: options.organism,
        genetic_code: options.genetic_code,
        orf_starts,
        high_depth: options.high_depth,
        deep_incomplete: assembly.deep_incomplete,
        fragment_storage: options.fragment_storage,
        keep_short_fragments,
        high_depth_segments: assembly.high_depth_segments,
        saturated_segments: assembly.saturated_segments,
        dense_fragments: assembly.dense_fragments,
        retry_paths: assembly.retry_paths,
        filtered,
        scratch_bytes,
        representative_records: selection.as_ref().map(|(_, choices)| {
            choices
                .iter()
                .enumerate()
                .filter(|(i, choice)| *i == choice.representative)
                .count()
        }),
        k,
        threads,
        vertices,
        edges,
        segments: graph.segments.len(),
        output_records: assembly.transcripts.len(),
        output_bases: assembly
            .transcripts
            .iter()
            .map(|tx| tx.sequence.len())
            .sum(),
        total_ms: start.elapsed().as_millis(),
        input,
        pruned,
        completed_ends,
        completed_bases,
        links: assembly.links,
        bridges: assembly.bridges.len() - assembly.bridges.overlap_only,
        overlap_bridges: assembly.bridges.overlap_only,
        phased_paths: assembly.phased_paths,
        splice_paths: assembly.splice_paths,
        tandem_paths: assembly
            .transcripts
            .iter()
            .filter(|tx| tx.path.windows(3).any(|w| w[0] == w[2]))
            .count(),
        trimmed_ends: assembly.bridges.trimmed_ends,
        trimmed_bases: assembly.bridges.trimmed_bases,
        build_ms,
        simplify_ms,
        compact_ms,
        inference_ms,
    };
    output::publish(&config, &stats, &graph, &assembly, selection)?;
    Ok(stats)
}

#[cfg(test)]
mod tests;
