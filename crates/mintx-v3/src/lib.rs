//! Sparse, fragment-supported assembly of short-read transcript isoforms.

mod abundance;
mod compact;
pub mod completeness;
mod counting;
mod filters;
pub mod genetic_code;
mod graph;
mod input;
pub mod long;
mod memory;
mod scratch;
pub use memory::{peak_rss, MemoryLimit};
mod output;
mod overlap;
mod parallel;
mod paths;
pub mod quant;
pub mod representatives;
pub mod select;
mod simplify;
mod supported_catalog;
mod trim;
pub use trim::Trim;

use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{ensure, Result};
use completeness::{validate_paths, Assessment};
pub use mintx_io::reads::ReadLimit;

use compact::Compact;
use graph::STEP;
use input::InputStats;
use simplify::Pruned;

/// Whether this build enables experimental terminal tag detection for
/// eukaryotic pairs. Expose the dependency's effective Cargo feature.
pub const SHORT_STUDY: bool = cfg!(feature = "short-study");

/// A short-read library. Single-file BAM and SRA carry their own layout.
#[derive(Clone, Copy)]
pub struct Library<'a> {
    pub left: &'a Path,
    pub right: Option<&'a Path>,
    pub interleaved: bool,
    pub scratch: Option<&'a Path>,
}

impl<'a> Library<'a> {
    pub fn new(left: &'a Path, right: Option<&'a Path>) -> Self {
        Self {
            left,
            right,
            interleaved: false,
            scratch: None,
        }
    }
}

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

pub const DEFAULT_THREADS: usize = 4;
pub const DEFAULT_MIN_LEN: usize = 150;

/// All inputs, output paths and policies for one assembly.
#[derive(Debug)]
pub struct Config {
    pub left: PathBuf,
    pub right: Option<PathBuf>,
    pub output: PathBuf,
    pub report: Option<PathBuf>,
    /// Quantify the final FASTA in a separate read pass.
    pub quant_out: Option<PathBuf>,
    /// Sum full-catalog estimates according to the inferred representative map.
    pub representative_quant: Option<PathBuf>,
    pub confidence: Option<PathBuf>,
    pub gfa: Option<PathBuf>,
    /// Zero selects an odd k from the median left read length.
    pub k: usize,
    pub min_len: usize,
    pub threads: usize,
    pub correction: Correction,
    /// Trim low-quality FASTQ tails before estimating k and merging mates.
    pub trim_quality: bool,
    pub keep_short_fragments: bool,
    /// Enable short-path filtering for single-end eukaryotes or extra paired checks below depth two.
    pub prune_shallow_fragments: bool,
    pub organism: Organism,
    pub high_depth: HighDepth,
    pub filtered: Option<PathBuf>,
    pub fragment_storage: FragmentStorage,
    pub scratch_dir: Option<PathBuf>,
    pub representatives: Option<RepresentativeOutput>,
    pub genetic_code: representatives::GeneticCode,
    /// None uses the default initiation policy for the selected code.
    pub orf_starts: Option<representatives::OrfStarts>,
}

/// Optional additional files. The main assembly always retains all isoforms.
#[derive(Debug)]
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

impl Organism {
    /// Branch by default only for eukaryotic short reads without a long-read library.
    pub fn default_orf_branches(self, has_long_reads: bool) -> bool {
        self == Self::Eukaryote && !has_long_reads
    }

    /// Check inference policies before resolving a read library.
    pub fn validate_inference(
        self,
        prune_shallow_fragments: bool,
        keep_short_fragments: bool,
        extend_orfs: bool,
        orf_branches: bool,
    ) -> Result<()> {
        if prune_shallow_fragments {
            ensure!(
                self == Self::Eukaryote,
                "--prune-shallow-fragments requires --organism eukaryote"
            );
            ensure!(
                !keep_short_fragments,
                "--prune-shallow-fragments is incompatible with --keep-short-fragments"
            );
        }
        ensure!(
            !extend_orfs || self == Self::Eukaryote,
            "--extend-orfs requires --organism eukaryote"
        );
        ensure!(
            !orf_branches || self == Self::Eukaryote,
            "--orf-branches requires --organism eukaryote"
        );
        Ok(())
    }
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

impl Config {
    /// Start with core assembly defaults, no short-read preprocessing and no optional outputs.
    pub fn new(left: impl Into<PathBuf>, output: impl Into<PathBuf>) -> Self {
        Self {
            left: left.into(),
            right: None,
            output: output.into(),
            report: None,
            confidence: None,
            quant_out: None,
            representative_quant: None,
            gfa: None,
            k: 0,
            min_len: DEFAULT_MIN_LEN,
            threads: DEFAULT_THREADS,
            correction: Correction::default(),
            trim_quality: false,
            keep_short_fragments: false,
            prune_shallow_fragments: false,
            organism: Organism::default(),
            high_depth: HighDepth::default(),
            filtered: None,
            fragment_storage: FragmentStorage::default(),
            scratch_dir: None,
            representatives: None,
            genetic_code: representatives::GeneticCode::default(),
            orf_starts: None,
        }
    }

    /// Check short-read assembly lengths before resolving inputs.
    /// A k-mer length of zero requests automatic selection.
    pub fn validate_lengths(k: usize, min_len: usize) -> Result<()> {
        ensure!(
            k == 0 || (k % 2 == 1 && (15..=31).contains(&k)),
            "v3 k must be 0 (automatic) or odd between 15 and 31"
        );
        ensure!(min_len > 0, "minimum transcript length must be positive");
        Ok(())
    }

    fn validate(
        &self,
        options: &AssemblyOptions,
        features: quant::Features<'_>,
        assessment: Option<&dyn Assessment>,
        supported_catalog: Option<&Path>,
    ) -> Result<()> {
        let long = options.long;
        let representatives = self.representatives.as_ref();
        ensure!(
            supported_catalog.is_none() || representatives.is_some(),
            "--supported-catalog requires --representatives"
        );
        ensure!(self.threads > 0, "v3 thread count must be positive");
        self.organism.validate_inference(
            self.prune_shallow_fragments,
            self.keep_short_fragments,
            options.extend_orfs,
            options.orf_branches,
        )?;
        ensure!(
            self.orf_starts.is_none()
                || representatives.is_some()
                || options.extend_orfs
                || options.orf_branches,
            "--orf-starts requires --representatives, --extend-orfs or --orf-branches"
        );
        Self::validate_lengths(self.k, self.min_len)?;
        ensure!(
            self.fragment_storage != FragmentStorage::Memory || self.scratch_dir.is_none(),
            "--scratch-dir is incompatible with --fragment-storage memory"
        );
        ensure!(
            self.representative_quant.is_none() || representatives.is_some(),
            "--representative-quant requires --representatives"
        );
        ensure!(
            !features.enabled() || self.quant_out.is_some() || self.representative_quant.is_some(),
            "quantification options require --quant-out or --representative-quant"
        );
        features.validate()?;
        if self.quant_out.is_some() || self.representative_quant.is_some() {
            ensure!(
                !mintx_io::reads::is_archive(&self.left) || self.left.is_file(),
                "quantification needs a regular BAM or SRA file for a second pass"
            );
        }
        validate_paths(
            &[
                ("left", Some(&self.left)),
                ("right", self.right.as_deref()),
                ("long", long.map(|r| r.path.as_path())),
            ],
            &[
                ("output", Some(&self.output)),
                ("supported-catalog", supported_catalog),
                ("long-evidence", long.and_then(|r| r.evidence.as_deref())),
                ("long-resolved", long.and_then(|r| r.resolved.as_deref())),
                ("long-combined", long.and_then(|r| r.combined.as_deref())),
                ("report", self.report.as_deref()),
                ("quant-out", self.quant_out.as_deref()),
                ("bootstrap-out", features.bootstrap.map(|b| b.out)),
                ("representative-quant", self.representative_quant.as_deref()),
                ("filtered", self.filtered.as_deref()),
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
            assessment,
        )
    }
}

pub struct Stats {
    long: Option<long::Stats>,
    pub k: usize,
    pub threads: usize,
    pub vertices: usize,
    pub edges: usize,
    pub segments: usize,
    pub output_records: usize,
    pub output_bases: usize,
    pub representative_records: Option<usize>,
    /// Representatives and rescued alternatives, if requested.
    pub supported_records: Option<usize>,
    /// Number of paths extended using complete ORFs, if requested.
    pub orf_extensions: Option<usize>,
    /// Added paths from fork selection and rephasing, if enabled.
    pub orf_branch_paths: Option<usize>,
    pub total_ms: u128,
    /// Optional second pass, excluded from assembly timings.
    pub quantification: Option<quant::QuantStats>,
    organism: Organism,
    genetic_code: representatives::GeneticCode,
    orf_starts: representatives::OrfStarts,
    high_depth: HighDepth,
    deep_incomplete: usize,
    fragment_storage: FragmentStorage,
    keep_short_fragments: bool,
    prune_shallow_fragments: bool,
    high_depth_segments: usize,
    saturated_segments: usize,
    dense_fragments: usize,
    scratch_bytes: usize,
    translation_scratch_bytes: u64,
    link_scratch_bytes: u64,
    memory: MemoryLimit,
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
        let counts = &self.input.counts;
        writeln!(out, "input_records\t{}", counts.singles + counts.pairs * 2)?;
        writeln!(
            out,
            "input_bases\t{}",
            self.input
                .trim
                .as_ref()
                .map_or(self.input.bases, |t| t.raw_bases)
        )?;
        if let Some(trim) = &self.input.trim {
            trim.report(out)?;
            writeln!(out, "trim_retained_reads\t{}", self.input.records)?;
            writeln!(out, "trim_retained_bases\t{}", self.input.bases)?;
        }
        if mintx_io::reads::is_archive(&config.left) {
            writeln!(out, "input_pairs\t{}", self.input.counts.pairs)?;
            writeln!(out, "input_singletons\t{}", self.input.counts.singles)?;
            writeln!(out, "excluded_alignments\t{}", self.input.counts.excluded)?;
        }
        if config.trim_quality {
            writeln!(
                out,
                "quality_clipped_reads\t{}",
                self.input.quality_clipped_reads
            )?;
            writeln!(
                out,
                "quality_clipped_bases\t{}",
                self.input.quality_clipped_bases
            )?;
        }
        if self.input.inline_clipped_bases > 0 {
            writeln!(
                out,
                "inline_clipped_bases\t{}",
                self.input.inline_clipped_bases
            )?;
        }
        writeln!(out, "merged_pairs\t{}", self.input.merged)?;
        let sample = &self.input.overlap;
        let mode = match sample.mode() {
            _ if self.input.multiple_libraries => "per_library",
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
        writeln!(
            out,
            "prune_shallow_fragments\t{}",
            self.prune_shallow_fragments
        )?;
        writeln!(out, "segments_ge255\t{}", self.high_depth_segments)?;
        writeln!(out, "segments_saturated\t{}", self.saturated_segments)?;
        writeln!(out, "dense_fragments_skipped\t{}", self.dense_fragments)?;
        if let Some(bytes) = self.memory.bytes() {
            writeln!(out, "max_memory_bytes\t{bytes}")?;
            writeln!(out, "input_threads\t{}", self.input.input_threads)?;
            writeln!(out, "input_batch_fragments\t{}", self.input.batch_size)?;
            writeln!(out, "link_scratch_bytes\t{}", self.link_scratch_bytes)?;
            writeln!(
                out,
                "graph_scratch_bytes\t{}",
                self.input.graph_scratch_bytes
            )?;
            writeln!(
                out,
                "translation_scratch_bytes\t{}",
                self.translation_scratch_bytes
            )?;
            writeln!(out, "end_scratch_bytes\t{}", self.input.end_scratch_bytes)?;
            writeln!(
                out,
                "spectrum_scratch_bytes\t{}",
                self.input.spectrum_scratch_bytes
            )?;
            writeln!(out, "assembly_peak_rss_bytes\t{}", memory::peak_rss()?)?;
            writeln!(
                out,
                "correction_scratch_bytes\t{}",
                self.input.correction_scratch_bytes
            )?;
        }
        writeln!(out, "fragment_scratch_bytes\t{}", self.scratch_bytes)?;
        writeln!(out, "retry_paths\t{}", self.retry_paths)?;
        if let Some(stats) = &self.long {
            stats.report(out)?;
        }
        self.filtered.report(out)?;
        writeln!(out, "output_records\t{}", self.output_records)?;
        writeln!(out, "output_bases\t{}", self.output_bases)?;
        if let Some(count) = self.orf_extensions {
            writeln!(out, "orf_extensions\t{count}")?;
        }
        if let Some(count) = self.orf_branch_paths {
            writeln!(out, "orf_branch_paths\t{count}")?;
        }
        if self.orf_extensions.is_some()
            || self.orf_branch_paths.is_some()
            || self.representative_records.is_some()
        {
            writeln!(out, "genetic_code\t{}", self.genetic_code.number())?;
            let starts = match self.orf_starts {
                representatives::OrfStarts::Atg => "atg",
                representatives::OrfStarts::Table => "table",
            };
            writeln!(out, "orf_starts\t{starts}")?;
        }
        if let Some(count) = self.representative_records {
            writeln!(out, "representative_records\t{count}")?;
            if let Some(n) = self.supported_records {
                writeln!(out, "supported_records\t{n}")?;
                writeln!(out, "supported_rescued\t{}", n - count)?;
                writeln!(out, "supported_pruned\t{}", self.output_records - n)?;
            }
        }
        writeln!(out, "build_ms\t{}", self.build_ms)?;
        writeln!(out, "simplify_ms\t{}", self.simplify_ms)?;
        writeln!(out, "compact_ms\t{}", self.compact_ms)?;
        writeln!(out, "inference_ms\t{}", self.inference_ms)?;
        writeln!(out, "total_ms\t{}", self.total_ms)?;
        Ok(())
    }
}

/// Assemble inward-facing paired reads or single-end reads and publish the requested files.
///
/// ```no_run
/// let mut config = mintx_v3::Config::new("reads_1.fq.gz", "transcripts.fa");
/// config.right = Some("reads_2.fq.gz".into());
/// config.threads = 8;
/// let stats = mintx_v3::assemble(&config)?;
/// println!("{} transcripts", stats.output_records);
/// # Ok::<(), anyhow::Error>(())
/// ```
pub fn assemble(config: &Config) -> Result<Stats> {
    assemble_with_limit(config, MemoryLimit::default())
}

/// Assemble under a process RSS budget, including the optional quantification pass.
pub fn assemble_with_limit(config: &Config, memory: MemoryLimit) -> Result<Stats> {
    assemble_with_layout(config, memory, None, false)
}

/// Project a second, long-read library onto the short-read graph.
pub fn assemble_hybrid(
    config: &Config,
    memory: MemoryLimit,
    reads: &long::LongReads,
) -> Result<Stats> {
    assemble_with_layout(config, memory, Some(reads), false)
}

/// Assemble with an optional interleaved FASTX layout and optional long reads.
/// As in [`assemble`], ORF branching defaults on for short-read-only eukaryotes.
pub fn assemble_with_layout(
    config: &Config,
    memory: MemoryLimit,
    long: Option<&long::LongReads>,
    interleaved: bool,
) -> Result<Stats> {
    assemble_with_options(
        config,
        AssemblyOptions {
            memory,
            long,
            interleaved,
            orf_branches: config.organism.default_orf_branches(long.is_some()),
            ..Default::default()
        },
    )
}

/// Explicit run settings. Without an organism or layout, `Default` leaves both
/// ORF passes off. Use [`Organism::default_orf_branches`] for the CLI policy.
#[derive(Default)]
pub struct AssemblyOptions<'a> {
    pub memory: MemoryLimit,
    pub long: Option<&'a long::LongReads>,
    pub interleaved: bool,
    /// Extend stalled eukaryotic paths with fragment and coding evidence.
    pub extend_orfs: bool,
    /// Append supported isoforms at forks and across shared paths using ORF evidence.
    pub orf_branches: bool,
}

/// Assemble with optional path extension, layout, long reads and RSS limit.
pub fn assemble_with_options(config: &Config, options: AssemblyOptions<'_>) -> Result<Stats> {
    assemble_with_read_limits(config, options, None, None)
}

/// Set independent biological short-read limits for assembly and integrated
/// quantification. Each pass starts at the first fragment. None reads to EOF.
pub fn assemble_with_read_limits(
    config: &Config,
    options: AssemblyOptions<'_>,
    assembly_limit: Option<ReadLimit>,
    quant_limit: Option<ReadLimit>,
) -> Result<Stats> {
    assemble_with_quantification(
        config,
        options,
        assembly_limit,
        quant_limit,
        quant::Features::default(),
    )
}

/// Assemble and apply optional models only to the subsequent short-read fit.
pub fn assemble_with_quantification(
    config: &Config,
    options: AssemblyOptions<'_>,
    assembly_limit: Option<ReadLimit>,
    quant_limit: Option<ReadLimit>,
    features: quant::Features<'_>,
) -> Result<Stats> {
    assemble_with_assessment(config, options, assembly_limit, quant_limit, features, None)
}

/// Evaluate the final primary catalog after grouping and before publishing
/// representatives or attributing the full-catalog abundance estimates.
pub fn assemble_with_assessment(
    config: &Config,
    options: AssemblyOptions<'_>,
    assembly_limit: Option<ReadLimit>,
    quant_limit: Option<ReadLimit>,
    features: quant::Features<'_>,
    assessment: Option<&dyn Assessment>,
) -> Result<Stats> {
    assemble_with_grouping(
        config,
        options,
        assembly_limit,
        quant_limit,
        features,
        assessment,
        representatives::Grouping::Standard,
    )
}

/// Choose how to group the final catalog before optional marker-aware selection.
pub fn assemble_with_grouping(
    config: &Config,
    options: AssemblyOptions<'_>,
    assembly_limit: Option<ReadLimit>,
    quant_limit: Option<ReadLimit>,
    features: quant::Features<'_>,
    assessment: Option<&dyn Assessment>,
    grouping: representatives::Grouping,
) -> Result<Stats> {
    assemble_with_catalogs(
        config,
        options,
        assembly_limit,
        quant_limit,
        features,
        assessment,
        grouping,
        None,
    )
}

/// As with [assemble_with_grouping], optionally also publish an ordered subset
/// containing the final representatives and graph-supported alternatives.
#[allow(clippy::too_many_arguments)]
pub fn assemble_with_catalogs(
    config: &Config,
    options: AssemblyOptions<'_>,
    assembly_limit: Option<ReadLimit>,
    quant_limit: Option<ReadLimit>,
    features: quant::Features<'_>,
    assessment: Option<&dyn Assessment>,
    grouping: representatives::Grouping,
    supported_catalog: Option<&Path>,
) -> Result<Stats> {
    assemble_with_representative_code(
        config,
        options,
        assembly_limit,
        quant_limit,
        features,
        assessment,
        grouping,
        supported_catalog,
        config.genetic_code,
    )
}

/// Like [assemble_with_catalogs], but score and report representatives with
/// their own translation table. Path inference always uses [Config::genetic_code].
#[allow(clippy::too_many_arguments)]
pub fn assemble_with_representative_code(
    config: &Config,
    options: AssemblyOptions<'_>,
    assembly_limit: Option<ReadLimit>,
    quant_limit: Option<ReadLimit>,
    features: quant::Features<'_>,
    assessment: Option<&dyn Assessment>,
    grouping: representatives::Grouping,
    supported_catalog: Option<&Path>,
    representative_code: representatives::GeneticCode,
) -> Result<Stats> {
    assemble_with_representative_policy(
        config,
        options,
        assembly_limit,
        quant_limit,
        features,
        assessment,
        supported_catalog,
        representatives::Policy {
            grouping,
            code: representative_code,
            phase: false,
        },
    )
}

/// Like [assemble_with_representative_code], with optional short-read fragment linkage.
#[allow(clippy::too_many_arguments)]
pub fn assemble_with_representative_policy(
    config: &Config,
    options: AssemblyOptions<'_>,
    assembly_limit: Option<ReadLimit>,
    quant_limit: Option<ReadLimit>,
    features: quant::Features<'_>,
    assessment: Option<&dyn Assessment>,
    supported_catalog: Option<&Path>,
    policy: representatives::Policy,
) -> Result<Stats> {
    assemble_with_trim(
        config,
        options,
        assembly_limit,
        quant_limit,
        features,
        assessment,
        supported_catalog,
        policy,
        Trim::Off,
    )
}

/// Like [assemble_with_representative_policy], with the same short-read
/// preprocessing policy on the assembly and quantification passes.
#[allow(clippy::too_many_arguments)]
pub fn assemble_with_trim(
    config: &Config,
    options: AssemblyOptions<'_>,
    assembly_limit: Option<ReadLimit>,
    quant_limit: Option<ReadLimit>,
    features: quant::Features<'_>,
    assessment: Option<&dyn Assessment>,
    supported_catalog: Option<&Path>,
    policy: representatives::Policy,
    trim: Trim,
) -> Result<Stats> {
    assemble_core(
        config,
        options,
        input::AssemblyPass {
            limit: assembly_limit,
            trim,
            ..Default::default()
        },
        quant_limit,
        features,
        assessment,
        supported_catalog,
        policy,
    )
}

/// Assemble a fresh, preprocessed [`mintx_io::reads::Reads::from_fragments`]
/// stream, respecting its read or base budget. Omit synthetic qualities.
/// Leave `trim_quality` off and apply any quality trimming in the producer.
/// With `short-study`, eukaryotic streams require `keep_short_fragments`
/// off so both passes detect terminal tags. Replay the same fragments and
/// organism with [`quant::quantify_sample`].
pub fn assemble_stream(config: &Config, reads: mintx_io::reads::Reads) -> Result<Stats> {
    assemble_stream_with_limit(config, reads, MemoryLimit::default())
}

/// Like [`assemble_stream`], with the RSS and scratch policies of file input.
pub fn assemble_stream_with_limit(
    config: &Config,
    reads: mintx_io::reads::Reads,
    memory: MemoryLimit,
) -> Result<Stats> {
    assemble_stream_with_long(config, reads, None, memory)
}

/// Assemble the preprocessed short stream with optional graph projection
/// of a separate long library, using the same defaults as file input.
pub fn assemble_stream_with_long(
    config: &Config,
    reads: mintx_io::reads::Reads,
    long: Option<&long::LongReads>,
    memory: MemoryLimit,
) -> Result<Stats> {
    assemble_streams(config, vec![reads], long, memory)
}

/// Build one short-read graph from ordered, independently preprocessed
/// libraries. Each fresh producer follows the [`assemble_stream`] contract.
/// Replay each library separately with [`quant::quantify_sample`].
pub fn assemble_libraries(
    config: &Config,
    libraries: Vec<mintx_io::reads::Reads>,
    memory: MemoryLimit,
) -> Result<Stats> {
    assemble_streams(config, libraries, None, memory)
}

fn assemble_streams(
    config: &Config,
    streams: Vec<mintx_io::reads::Reads>,
    long: Option<&long::LongReads>,
    memory: MemoryLimit,
) -> Result<Stats> {
    ensure!(!streams.is_empty(), "expected at least one library");
    for reads in &streams {
        input::validate_sample_stream(reads)?;
    }
    ensure!(
        !config.trim_quality,
        "streamed assembly requires trim_quality=false, trim in the producer for both passes"
    );
    ensure!(
        !SHORT_STUDY || config.organism != Organism::Eukaryote || !config.keep_short_fragments,
        "short-study requires keep_short_fragments=false for eukaryotic streams to replay terminal tag clipping"
    );
    ensure!(
        config.quant_out.is_none() && config.representative_quant.is_none(),
        "streamed assembly requires separate quantification"
    );
    let options = AssemblyOptions {
        memory,
        long,
        orf_branches: config.organism.default_orf_branches(long.is_some()),
        ..Default::default()
    };
    assemble_core(
        config,
        options,
        input::AssemblyPass {
            streams,
            ..Default::default()
        },
        None,
        Default::default(),
        None,
        None,
        representatives::Policy {
            grouping: representatives::Grouping::Standard,
            code: config.genetic_code,
            phase: false,
        },
    )
}

#[allow(clippy::too_many_arguments)]
fn assemble_core(
    config: &Config,
    options: AssemblyOptions<'_>,
    pass: input::AssemblyPass,
    quant_limit: Option<ReadLimit>,
    features: quant::Features<'_>,
    assessment: Option<&dyn Assessment>,
    supported_catalog: Option<&Path>,
    policy: representatives::Policy,
) -> Result<Stats> {
    let representatives::Policy {
        grouping,
        code: representative_code,
        phase,
    } = policy;
    if phase {
        grouping.validate_phase(
            config.organism,
            options.long.is_some(),
            config.representatives.is_some(),
        )?;
    }
    ensure!(
        grouping == representatives::Grouping::Standard || config.representatives.is_some(),
        "--representative-grouping distinct requires --representatives"
    );
    let AssemblyOptions {
        memory,
        long,
        interleaved,
        extend_orfs,
        orf_branches,
    } = options;
    let library = Library {
        left: &config.left,
        right: config.right.as_deref(),
        interleaved,
        scratch: config.scratch_dir.as_deref(),
    };
    ensure!(
        !long.is_some_and(|r| r.path == Path::new("-")
            && (library.left == Path::new("-") || library.right == Some(Path::new("-")))),
        "only one input can use stdin"
    );
    config.validate(&options, features, assessment, supported_catalog)?;
    ensure!(
        !long.is_some_and(|r| r.map_only && (r.resolved.is_some() || r.combined.is_some())),
        "--long-map-only conflicts with --long-resolved and --long-combined"
    );
    if let Some(r) = long.filter(|r| r.combined.is_some()) {
        ensure!(
            r.path != Path::new("-") && r.path.is_file(),
            "--long-combined needs a regular file for a second long-read pass"
        );
    }
    memory.check("startup")?;
    let genetic_code = if config.representatives.is_some() {
        representative_code
    } else {
        config.genetic_code
    };
    let orf_starts = config
        .orf_starts
        .unwrap_or_else(|| genetic_code.default_starts());
    let mut audit = filters::Audit::new(config.filtered.as_deref())?;
    let threads = config
        .threads
        .min(std::thread::available_parallelism().map_or(1, usize::from));
    let start = Instant::now();
    let reuse_merged = pass.limit == quant_limit && !features.quality_aware;
    let (mut graph, mut fragments, mut input, replay) =
        input::load(config, library, threads, memory, pass, reuse_merged)?;
    memory.check("graph construction")?;
    let scratch_bytes = fragments.scratch_bytes();
    let k = graph.k;
    let vertices = graph.vertices();
    let edges = graph.edges();
    let build_ms = start.elapsed().as_millis();
    let stage = Instant::now();
    let (graph_threads, _) = memory.plan(threads)?;
    let pruned = graph.simplify_parallel(graph_threads)?;
    graph.checkpoint()?;
    let simplify_ms = stage.elapsed().as_millis();
    let stage = Instant::now();
    let (mut graph, translation, (completed_ends, completed_bases)) = Compact::build_with_limit(
        graph,
        &mut fragments,
        memory,
        graph_threads,
        library.scratch,
    )?;
    input.end_scratch_bytes = fragments.end_scratch_bytes;
    let translation_scratch_bytes = translation.disk_bytes();
    memory.check("graph compaction")?;
    let compact_ms = stage.elapsed().as_millis();
    let stage = Instant::now();
    let retained_pairs = input.counts.pairs - input.trim.as_ref().map_or(0, |t| t.dropped_pairs);
    let paired_read_len = (retained_pairs > 0 && !config.keep_short_fragments)
        .then(|| ((input.bases - input.quality_clipped_bases) / input.records) as usize);
    let mut assembly = paths::infer(
        &mut graph,
        translation,
        fragments,
        paired_read_len,
        &mut audit,
        config,
        &options,
    )?;
    let mut links = std::mem::take(&mut assembly.links);
    if phase {
        links = links.for_selection(memory, config.scratch_dir.as_deref())?;
    }
    let link_count = links.len();
    let link_scratch_bytes = links.disk_bytes();
    // Drop the existing index at the original boundary unless selection needs it.
    let phase_links = phase.then_some(links);
    memory.check("path inference")?;
    let long_stats = long
        .map(|r| long::map(r, &graph, &mut assembly, config.min_len, threads, memory))
        .transpose()?;
    let inference_ms = stage.elapsed().as_millis();
    let mut selection = config.representatives.as_ref().map(|_| {
        representatives::select(
            &graph,
            &assembly.transcripts,
            genetic_code,
            orf_starts,
            grouping,
            config.organism == Organism::Prokaryote && paired_read_len.is_some() && long.is_none(),
            phase_links.as_ref(),
        )
    });
    if let Some(index) = phase_links {
        // Spilled link lookups can report a deferred read error.
        index.check()?;
    }
    memory.check("representative selection")?;
    if let Some(assessment) = assessment {
        assessment.evaluate(
            &mut assembly.transcripts.iter().map(|tx| tx.sequence.as_slice()),
            selection.as_deref_mut(),
        )?;
    }
    let supported = if let Some((path, choices)) = supported_catalog.zip(selection.as_deref()) {
        let keep = supported_catalog::select(&graph, &assembly.transcripts, choices)?;
        memory.check("supported catalog")?;
        Some((path, keep))
    } else {
        None
    };
    let filtered = audit.finish()?;
    let mut stats = Stats {
        long: long_stats,
        memory,
        quantification: None,
        organism: config.organism,
        genetic_code,
        orf_starts,
        high_depth: config.high_depth,
        deep_incomplete: assembly.deep_incomplete,
        fragment_storage: config.fragment_storage,
        keep_short_fragments: config.keep_short_fragments,
        prune_shallow_fragments: config.prune_shallow_fragments,
        high_depth_segments: assembly.high_depth_segments,
        saturated_segments: assembly.saturated_segments,
        dense_fragments: assembly.dense_fragments,
        retry_paths: assembly.retry_paths,
        orf_extensions: extend_orfs.then_some(assembly.orf_extensions),
        orf_branch_paths: orf_branches.then_some(assembly.orf_branch_paths),
        filtered,
        scratch_bytes,
        translation_scratch_bytes,
        link_scratch_bytes,
        supported_records: supported
            .as_ref()
            .map(|(_, keep)| keep.iter().filter(|&&v| v).count()),
        representative_records: selection.as_ref().map(|choices| {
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
        links: link_count,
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
    if let Some((evidence, reads)) = stats.long.as_ref().zip(long) {
        evidence.publish(reads, &assembly)?;
    }
    output::publish(
        config,
        &stats,
        &graph,
        &assembly,
        selection.as_deref(),
        supported,
    )?;
    // Release the optional catalogs before the quantification pass.
    drop(stats.long.take());
    let groups = config
        .representative_quant
        .as_deref()
        .zip(selection.as_deref());
    if config.quant_out.is_some() || groups.is_some() {
        drop(assembly);
        drop(graph);
        stats.quantification = Some(
            quant::fit(
                &config.output,
                library,
                config.quant_out.as_deref(),
                quant::Settings {
                    options: quant::Options {
                        threads,
                        trim_quality: config.trim_quality,
                    },
                    features,
                    memory,
                    limit: quant_limit,
                },
                groups.map(|(out, choices)| (quant::Membership::Assembly(choices), out)),
                quant::Pass::Assembly(replay, stats.input.trim.as_ref()),
            )?
            .stats,
        );
    }
    Ok(stats)
}

#[cfg(test)]
mod tests;
