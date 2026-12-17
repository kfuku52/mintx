mod active_regions;
mod correction;
mod disputed;
mod fragment_validation;
mod local_repair;
mod overlap;
mod paired_bridge;
#[cfg(test)]
mod paired_bridge_tests;
mod phase_conflict;
mod terminal_witness;
mod threshold_diagnostics;
mod weak_tip_support;

use std::collections::{HashMap, HashSet};
use std::fs::{create_dir_all, remove_file, rename, File, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use active_regions::{
    audit_terminal_regions, write_active_region_rows, ActiveRegionOptions, ActiveRegionPatch,
    ActiveRegionStats, ACTIVE_REGION_SCHEMA_VERSION,
};
use anyhow::{bail, Context, Result};
use mintx_cdbg::{
    BidirectedGraph, GraphOptions, ObservedEdgeIndex, ObservedEdgePruneStats, PackedUnitigStore,
    UnitigGraph,
};
use mintx_evidence::{
    BcecAuditConfig, BcecAuditSummary, BcecClassStats, EvidenceHypergraph, PlacementIndex,
    ThreadGapOptions, ThreadGapStats, ThreadedRead,
};
use mintx_infer::{infer, ConfidenceTier, InferOptions, InferenceResult, Transcript};
use mintx_io::{normalized_pair_id, Reader, Record};
use mintx_kmer::{
    correct_isolated_substitutions, for_each_canonical_kmer, merge_spectra,
    reverse_complement_sequence, CountOptions, ExactBucketCounter, ExactKmerSet, KmerCount,
    Spectrum,
};
use mintx_store::{
    BuildStats as ReadStoreBuildStats, ClosedSyncmerConfig, PairStore, StoreBuilder, StoreConfig,
};

// Very long relative boundary extensions can be neighboring isoforms or
// organellar read-throughs even when one mate lands nearby.
const PAIRED_TERMINAL_MAX_RELATIVE_EXTENSION: f64 = 0.25;
const ACTIVE_REGION_MAX_TOTAL_CANDIDATE_PAIR_REFS: usize = 1_000_000;

/// Default number of buckets used by the balanced command-line profile.
///
/// Larger regular-file inputs benefit from smaller sort partitions. File
/// size is only a tuning hint; it never affects the keys or counts. Two
/// counters may have their bucket writers open together.
pub fn balanced_bucket_count(left: &Path, right: Option<&Path>, long_reads: &[PathBuf]) -> usize {
    const SMALL: usize = 64;
    const LARGE: usize = 256;
    const LARGE_INPUT_BYTES: u64 = 64 * 1024 * 1024;
    let budget = mintx_kmer::count_file_budget();
    if budget < LARGE {
        return SMALL.min(budget);
    }
    let paths = std::iter::once(left)
        .chain(right)
        .chain(long_reads.iter().map(PathBuf::as_path));
    let mut bytes = 0_u64;
    for path in paths {
        let Ok(metadata) = path.metadata() else {
            return SMALL;
        };
        if !metadata.is_file() {
            return SMALL;
        }
        bytes = bytes.saturating_add(metadata.len());
    }
    if bytes >= LARGE_INPUT_BYTES {
        LARGE
    } else {
        SMALL
    }
}

/// Resolve the CLI default while leaving explicitly requested bucket counts intact.
pub fn default_bucket_count(
    balanced: bool,
    left: &Path,
    right: Option<&Path>,
    long_reads: &[PathBuf],
) -> usize {
    if !balanced && mintx_kmer::count_file_budget() >= 16_384 {
        16_384
    } else {
        balanced_bucket_count(left, right, long_reads)
    }
}

#[derive(Debug, Clone)]
pub struct Config {
    pub left: PathBuf,
    pub right: Option<PathBuf>,
    pub long_reads: Vec<PathBuf>,
    pub output: PathBuf,
    pub report: Option<PathBuf>,
    pub confidence: Option<PathBuf>,
    pub tier_prefix: Option<PathBuf>,
    pub gfa: Option<PathBuf>,
    pub low_k_gfa: Option<PathBuf>,
    pub bcec_audit: Option<PathBuf>,
    pub bcec_insert_bin: usize,
    /// Optional queryable paired-read warehouse built during initial ingest.
    pub read_store: Option<PathBuf>,
    /// Optional assembly-native terminal witness sidecar queried from read_store.
    pub active_regions: Option<PathBuf>,
    /// Apply only certified active-region terminal patches to primary paths.
    pub apply_active_regions: bool,
    pub read_store_seed_k: usize,
    pub read_store_syncmer_s: usize,
    pub read_store_page_bytes: usize,
    pub read_store_max_read_len: usize,
    pub work_dir: PathBuf,
    pub k: usize,
    pub min_len: usize,
    pub min_count: u32,
    pub rescue_min_count: u32,
    pub rescue_min_mean_quality: u8,
    pub buckets: usize,
    pub threads: usize,
    pub max_bucket_records: usize,
    pub keep_temps: bool,
    pub revcomp_left: bool,
    pub revcomp_right: bool,
    pub max_pair_bridge_hops: usize,
    pub max_pair_bridge_bases: usize,
    pub max_pair_fragment_bases: usize,
    pub max_weak_tip_kmers: usize,
    pub observed_edges: bool,
    pub dominant_edge_min_support: u32,
    pub dominant_edge_ratio: f64,
    pub coverage_fallback_min: f32,
    pub coverage_fallback_ratio: f64,
    pub max_extension_unitigs: usize,
    pub max_path_variants: usize,
    pub whole_path_witness: bool,
    pub accumulated_low_k: usize,
    pub accumulated_min_unitig_coverage: f32,
    pub accumulated_max_novel_run: usize,
    pub multi_k_rescue: bool,
    pub multi_k_rescue_min_read_support: u32,
    pub multi_k_rescue_min_pair_support: u32,
    /// Minimum pair support required to run a low-k rescue candidate through
    /// terminal completion; zero keeps rescue candidates post-boundary.
    pub multi_k_boundary_min_pair_support: u32,
    pub adaptive_high_k: usize,
    pub adaptive_high_k_min_pair_support: u32,
    pub component_flow: bool,
    pub component_flow_min_coverage: f32,
    pub component_flow_max_paths: usize,
    pub component_flow_max_non_dominant: usize,
    pub component_flow_max_unsupported: usize,
    pub joint_path_cover: bool,
    pub joint_path_cover_min_unique_support: u32,
    pub fragment_competitive_prune: bool,
    pub fragment_prune_min_abundance: f64,
    pub reciprocal_overlap_stitch: bool,
    pub overlap_stitch_min_overlap: usize,
    pub overlap_stitch_max_overlap: usize,
    pub overlap_stitch_min_novel: usize,
    pub spectral_correction: bool,
    pub corrected_min_count: u32,
    pub correction_min_gain: usize,
    pub correction_min_solid_windows: usize,
    pub correction_max_weak_run: usize,
    pub correction_anchor_quality: u8,
    pub correction_rescue_mean_quality: u8,
    pub correction_rescue_min_anchor_count: u32,
    pub sparse_correction_recount: bool,
    pub adaptive_solid: bool,
    pub adaptive_solid_correction_rate: f64,
    pub adaptive_solid_min_count: u32,
    pub primary_min_confidence: f64,
    pub discovery_min_read_support: u32,
    pub discovery_min_pair_support: u32,
    pub terminal_extension_iterations: usize,
    pub terminal_extension_min_support: u32,
    pub terminal_extension_dominance: f64,
    pub terminal_extension_max_bases: usize,
    pub paired_terminal_extension_rounds: usize,
    pub paired_terminal_extension_min_mate_kmers: usize,
}

impl Config {
    pub fn validate(&self) -> Result<()> {
        self.validate_settings()?;
        validate_run_paths(
            self,
            &Default::default(),
            &Default::default(),
            &Default::default(),
            None,
        )
    }

    fn validate_settings(&self) -> Result<()> {
        mintx_kmer::validate_k(self.k)?;
        if self.adaptive_high_k > 0 {
            mintx_kmer::validate_k(self.adaptive_high_k)?;
        }
        if self.min_len < self.k {
            bail!("v2 minimum output length must be at least k");
        }
        if self.min_count == 0 || self.rescue_min_count == 0 {
            bail!("v2 k-mer count thresholds must be positive");
        }
        if self.buckets == 0 || self.max_bucket_records == 0 || self.threads == 0 {
            bail!("v2 bucket settings must be positive");
        }
        if self.bcec_audit.is_some() && self.bcec_insert_bin == 0 {
            bail!("v2 BCEC insert bin width must be positive");
        }
        if self.low_k_gfa.is_some() && (self.accumulated_low_k == 0 || !self.multi_k_rescue) {
            bail!("v2 low-k GFA output requires accumulated low k and multi-k rescue");
        }
        if self.active_regions.is_some() && self.read_store.is_none() {
            bail!("v2 active-region output requires a read store");
        }
        if self.apply_active_regions && self.active_regions.is_none() {
            bail!("v2 active-region patching requires active-region output");
        }
        if self.read_store.is_some() {
            if self.right.is_none() {
                bail!("v2 read store currently requires paired short-read input");
            }
            read_store_config(self)
                .validate()
                .context("invalid v2 read-store configuration")?;
        }
        if self.max_pair_bridge_bases == 0
            || self.max_pair_fragment_bases == 0
            || self.dominant_edge_min_support == 0
            || !self.dominant_edge_ratio.is_finite()
            || self.dominant_edge_ratio < 1.0
            || !self.coverage_fallback_min.is_finite()
            || self.coverage_fallback_min < 0.0
            || (self.coverage_fallback_min > 0.0
                && (!self.coverage_fallback_ratio.is_finite()
                    || self.coverage_fallback_ratio < 1.0))
            || self.max_extension_unitigs == 0
            || self.max_path_variants == 0
            || (self.accumulated_low_k > 0
                && (self.accumulated_low_k < 3
                    || self.accumulated_low_k >= self.k
                    || !self.accumulated_min_unitig_coverage.is_finite()
                    || self.accumulated_min_unitig_coverage <= 0.0
                    || self.accumulated_max_novel_run == 0))
            || (self.multi_k_rescue
                && (self.accumulated_low_k == 0
                    || (self.multi_k_rescue_min_read_support == 0
                        && self.multi_k_rescue_min_pair_support == 0)))
            || (self.adaptive_high_k > 0
                && (!self.spectral_correction
                    || self.adaptive_high_k <= self.k
                    || self.adaptive_high_k_min_pair_support == 0))
            || (self.component_flow
                && (!self.component_flow_min_coverage.is_finite()
                    || self.component_flow_min_coverage <= 0.0
                    || self.component_flow_max_paths == 0))
            || (self.joint_path_cover
                && (!self.component_flow || self.joint_path_cover_min_unique_support == 0))
            || (self.fragment_competitive_prune
                && (!(0.0..=1.0).contains(&self.fragment_prune_min_abundance)
                    || self.fragment_prune_min_abundance == 0.0))
            || (self.reciprocal_overlap_stitch
                && (self.overlap_stitch_min_overlap < self.k
                    || self.overlap_stitch_max_overlap < self.overlap_stitch_min_overlap
                    || self.overlap_stitch_min_novel == 0))
        {
            bail!("v2 phase-extension settings must be positive and ratio must be >= 1");
        }
        if self.spectral_correction
            && (self.corrected_min_count == 0
                || self.correction_min_gain == 0
                || self.correction_min_solid_windows == 0
                || self.correction_max_weak_run == 0
                || self.correction_anchor_quality == 0
                || self.correction_anchor_quality > 60
                || self.correction_rescue_mean_quality == 0
                || self.correction_rescue_mean_quality > 60)
        {
            bail!(
                "v2 spectral-correction settings must be positive and evidence qualities must be <= 60"
            );
        }
        if self.adaptive_solid
            && (!(0.0..=1.0).contains(&self.adaptive_solid_correction_rate)
                || self.adaptive_solid_min_count < self.min_count)
        {
            bail!(
                "v2 adaptive-solid correction rate must be in 0..=1 and its count must be >= min-count"
            );
        }
        if !(0.0..=1.0).contains(&self.primary_min_confidence) {
            bail!("v2 primary minimum confidence must be between 0 and 1");
        }
        if self.terminal_extension_min_support == 0
            || !self.terminal_extension_dominance.is_finite()
            || self.terminal_extension_dominance < 1.0
            || self.terminal_extension_max_bases == 0
            || (self.paired_terminal_extension_rounds > 0
                && (self.right.is_none() || self.paired_terminal_extension_min_mate_kmers == 0))
        {
            bail!("v2 terminal-extension settings must be positive and dominance must be >= 1");
        }
        Ok(())
    }
}

fn read_store_config(config: &Config) -> StoreConfig {
    StoreConfig {
        seeds: ClosedSyncmerConfig {
            k: config.read_store_seed_k,
            s: config.read_store_syncmer_s,
        },
        page_target_bytes: config.read_store_page_bytes,
        max_read_len: config.read_store_max_read_len,
        max_record_id_len: 4096,
        max_sort_records: config.max_bucket_records,
        merge_fan_in: 32,
        io_buffer_bytes: 64 * 1024,
    }
}

#[derive(Debug, Default, Clone)]
pub struct RunStats {
    pub input_records: u64,
    pub input_bases: u64,
    pub quality_bases: u64,
    pub kmer_observations: u64,
    pub retained_kmers: usize,
    pub solid_kmers_before_correction: usize,
    pub corrected_reads: u64,
    pub corrected_bases: u64,
    pub correction_mercy_reads: u64,
    pub adaptive_probe_corrected_reads: u64,
    pub adaptive_triggered: bool,
    pub correction_index_bytes: usize,
    pub anchor_supported_kmers: usize,
    pub low_count_anchor_rescued_kmers: usize,
    pub effective_min_count: u32,
    pub adaptive_filtered_kmers: usize,
    pub accumulated_low_kmers: usize,
    pub accumulated_low_unitigs: usize,
    pub accumulated_gap_runs: usize,
    pub accumulated_proposed_kmers: usize,
    pub multi_k_rescue_candidates: usize,
    pub multi_k_rescue_accepted: usize,
    pub multi_k_rescue_exact_duplicates: usize,
    pub multi_k_rescue_evidence_classes: usize,
    pub multi_k_boundary_candidates: usize,
    pub multi_k_boundary_accepted: usize,
    pub adaptive_high_kmers: usize,
    pub adaptive_high_unitigs: usize,
    pub adaptive_high_evidence_classes: usize,
    pub adaptive_high_candidates: usize,
    pub adaptive_high_pair_bridges: usize,
    pub adaptive_high_terminal_swaps: usize,
    pub adaptive_high_accepted: usize,
    pub adaptive_high_exact_duplicates: usize,
    pub overlap_stitch_candidates: usize,
    pub overlap_stitch_accepted: usize,
    pub overlap_stitch_canonical_duplicates: usize,
    pub graph_nodes: usize,
    pub graph_index_bytes: usize,
    pub weak_tip_candidates: usize,
    pub pruned_weak_tip_nodes: usize,
    pub observed_edge_index_bytes: usize,
    pub inferred_oriented_arcs: usize,
    pub observed_oriented_arcs: usize,
    pub pruned_unobserved_oriented_arcs: usize,
    pub unitigs: usize,
    pub packed_unitig_bytes: usize,
    pub placement_index_bytes: usize,
    pub evidence_classes: usize,
    pub output_records: usize,
    pub output_bases: usize,
    pub path_validated_records: usize,
    pub path_validated_bases: usize,
    pub terminal_extended_records: usize,
    pub terminal_extended_bases: usize,
    pub paired_terminal_extended_records: usize,
    pub paired_terminal_extended_bases: usize,
    pub paired_terminal_preserved_parent_records: usize,
    pub read_store_pairs: u64,
    pub read_store_pages: u64,
    pub read_store_distinct_seeds: u64,
    pub read_store_postings: u64,
    pub read_store_bytes: u64,
    pub active_region_terminal_regions: usize,
    pub active_region_queried_regions: usize,
    pub active_region_candidate_pairs: usize,
    pub active_region_candidate_pages: usize,
    pub active_region_exact_outward_pairs: usize,
    pub active_region_proper_mate_pairs: usize,
    pub active_region_ambiguous_pairs: usize,
    pub active_region_witnessed_regions: usize,
    pub active_region_certified_regions: usize,
    pub active_region_applied_patches: usize,
    pub active_region_extended_records: usize,
    pub active_region_extended_bases: usize,
    pub count_ms: u128,
    pub count_initial_ingest_ms: u128,
    pub count_initial_finish_ms: u128,
    pub count_low_correction_ingest_ms: u128,
    pub count_low_correction_finish_ms: u128,
    pub count_primary_correction_ingest_ms: u128,
    pub count_primary_correction_finish_ms: u128,
    pub count_other_ms: u128,
    pub graph_ms: u128,
    pub graph_accumulated_proposal_ms: u128,
    pub graph_primary_dbg_ms: u128,
    pub graph_weak_tip_ms: u128,
    pub graph_unitig_ms: u128,
    pub graph_other_ms: u128,
    pub observed_edge_ms: u128,
    pub evidence_ms: u128,
    /// Cumulative worker time spent updating the audit during evidence
    /// threading. This time is nested within `evidence_ms`.
    pub bcec_audit_observe_ms: u128,
    /// Wall time spent projecting, serializing, and atomically publishing the
    /// completed audit after evidence threading.
    pub bcec_audit_finalize_ms: u128,
    /// Audit observation plus finalization time. Observation is cumulative
    /// worker time when pair threading is parallel.
    pub bcec_audit_ms: u128,
    /// Time spent serializing raw pairs during initial count ingest.
    /// This is nested within `count_initial_ingest_ms`.
    pub read_store_observe_ms: u128,
    /// Time spent sorting postings and atomically publishing the store. This
    /// is nested within `count_ms`.
    pub read_store_finalize_ms: u128,
    pub read_store_ms: u128,
    pub active_region_ms: u128,
    pub active_region_apply_ms: u128,
    pub inference_ms: u128,
    pub terminal_extension_ms: u128,
    pub paired_terminal_extension_ms: u128,
    pub overlap_stitch_ms: u128,
    pub multi_k_rescue_ms: u128,
    pub adaptive_high_k_ms: u128,
    pub adaptive_high_merge_ms: u128,
    pub total_ms: u128,
}

pub fn run(config: Config) -> Result<RunStats> {
    run_with_local_repair(config, LocalRepairConfig::default())
}

/// Opt-in local diagnostics and graph repair. Keeping these options separate
/// preserves existing callers that construct `Config` directly.
#[derive(Debug, Default, Clone)]
pub struct LocalRepairConfig {
    pub audit: Option<PathBuf>,
    pub apply: bool,
    pub weak_tip_regions: Option<PathBuf>,
    /// Local proposal k; certification still uses the primary graph k.
    pub proposal_k: Option<usize>,
    /// Retained raw-pair payload bound; defaults to 128 MiB.
    pub max_candidate_bytes: Option<usize>,
}

/// Opt-in raw-fragment diagnostics for nominated sites in final candidates.
#[derive(Debug, Default, Clone)]
pub struct FragmentValidationConfig {
    pub audit: Option<PathBuf>,
    pub max_candidate_bytes: Option<usize>,
    pub max_alignment_cells: Option<u64>,
    pub max_context_index_bytes: Option<usize>,
    pub max_sites: Option<usize>,
    pub max_candidate_pair_refs: Option<usize>,
}

/// Resolve only exact internal gaps between primary unique read anchors.
/// These experimental options do not change the public `Config` shape.
#[derive(Debug, Default, Clone)]
pub struct ThreadGapConfig {
    pub resolve_primary: bool,
    pub max_walk_states: Option<usize>,
}

/// Reuse the graph-count correction model for primary short-read evidence.
/// Raw stores and final-fragment audits continue to use the original reads.
#[derive(Debug, Default, Clone)]
pub struct PrimaryEvidenceCorrectionConfig {
    pub apply: bool,
}

/// Resolve exact internal gaps only in low-k short-read rescue evidence.
/// The default view is raw; `RecoveryRefinementConfig::correct_low_k_evidence`
/// explicitly overlays the graph-count correction model before gap resolution.
#[derive(Debug, Default, Clone)]
pub struct LowKThreadGapConfig {
    pub resolve: bool,
    pub max_walk_states: Option<usize>,
}

/// Experimental recovery controls kept separate from the existing `Config`.
#[derive(Debug, Default, Clone)]
pub struct RecoveryRefinementConfig {
    /// Preserve observed branch context through nomination and flow admission.
    pub preserve_phase_origins: bool,
    /// Research-only retention of weak-tip nodes with additional raw pair/context evidence.
    /// Local support does not certify downstream path quality or a complete fragment.
    pub protect_fragment_supported_weak_tips: bool,
    /// Observe the same weak-tip support predicate without applying protection.
    pub weak_tip_audit: Option<PathBuf>,
    /// Thread low-k short reads with the same correction model used to count them.
    pub correct_low_k_evidence: bool,
}

#[derive(Clone, Copy)]
struct PrimaryEvidenceCorrectionModel<'a> {
    solid: &'a ExactKmerSet,
    min_gain: usize,
    min_solid_windows: usize,
    reverse_right_for_count: bool,
}

#[derive(Debug, Default, PartialEq, Eq)]
struct PrimaryEvidenceCorrectionRun {
    reads: u64,
    bases: u64,
    corrected_reads: u64,
    corrected_bases: u64,
}

impl PrimaryEvidenceCorrectionRun {
    fn merge(&mut self, other: Self) {
        self.reads = self.reads.saturating_add(other.reads);
        self.bases = self.bases.saturating_add(other.bases);
        self.corrected_reads = self.corrected_reads.saturating_add(other.corrected_reads);
        self.corrected_bases = self.corrected_bases.saturating_add(other.corrected_bases);
    }
}

#[derive(Debug, Default, PartialEq, Eq)]
struct ThreadGapRun {
    reads: usize,
    reads_with_resolved_gap: usize,
    reads_with_increased_span: usize,
    reads_with_decreased_span: usize,
    stats: ThreadGapStats,
}

impl ThreadGapRun {
    fn merge(&mut self, other: Self) {
        self.reads = self.reads.saturating_add(other.reads);
        self.reads_with_resolved_gap = self
            .reads_with_resolved_gap
            .saturating_add(other.reads_with_resolved_gap);
        self.reads_with_increased_span = self
            .reads_with_increased_span
            .saturating_add(other.reads_with_increased_span);
        self.reads_with_decreased_span = self
            .reads_with_decreased_span
            .saturating_add(other.reads_with_decreased_span);
        self.stats.merge(other.stats);
    }
}

#[derive(Default)]
struct FragmentValidationRun {
    stats: Option<fragment_validation::FragmentValidationStats>,
    audit_ms: u128,
}

#[derive(Debug, Default)]
struct LocalRepairRun {
    stats: local_repair::LocalRepairStats,
    applied: usize,
    audit_ms: u128,
    apply_ms: u128,
    weak_tip_regions: usize,
    weak_tip_snapshot_ms: u128,
}

pub fn run_with_local_repair(config: Config, repair: LocalRepairConfig) -> Result<RunStats> {
    run_with_refinements(config, repair, FragmentValidationConfig::default())
}

pub fn run_with_refinements(
    config: Config,
    repair: LocalRepairConfig,
    fragment_validation: FragmentValidationConfig,
) -> Result<RunStats> {
    run_with_threading_refinements(
        config,
        repair,
        fragment_validation,
        ThreadGapConfig::default(),
    )
}

/// Opt-in primary read-gap resolution. Existing run entrypoints remain unchanged.
pub fn run_with_threading_refinements(
    config: Config,
    repair: LocalRepairConfig,
    fragment_validation: FragmentValidationConfig,
    threading: ThreadGapConfig,
) -> Result<RunStats> {
    run_with_primary_evidence_refinements(
        config,
        repair,
        fragment_validation,
        threading,
        PrimaryEvidenceCorrectionConfig::default(),
    )
}

/// Experimental correction of the primary evidence view, independent of gap
/// resolution. Existing entrypoints retain raw evidence and their signatures.
pub fn run_with_primary_evidence_refinements(
    config: Config,
    repair: LocalRepairConfig,
    fragment_validation: FragmentValidationConfig,
    threading: ThreadGapConfig,
    primary_evidence: PrimaryEvidenceCorrectionConfig,
) -> Result<RunStats> {
    run_with_low_k_threading_refinements(
        config,
        repair,
        fragment_validation,
        threading,
        primary_evidence,
        LowKThreadGapConfig::default(),
    )
}

/// Independent opt-in exact low-k short-read gap resolution. Existing run
/// entrypoints keep legacy low-k threading and their public signatures.
pub fn run_with_low_k_threading_refinements(
    config: Config,
    repair: LocalRepairConfig,
    fragment_validation: FragmentValidationConfig,
    threading: ThreadGapConfig,
    primary_evidence: PrimaryEvidenceCorrectionConfig,
    low_k_threading: LowKThreadGapConfig,
) -> Result<RunStats> {
    run_with_recovery_refinements(
        config,
        repair,
        fragment_validation,
        threading,
        primary_evidence,
        low_k_threading,
        RecoveryRefinementConfig::default(),
    )
}

/// Opt-in context-preserving recovery. All earlier entrypoints retain their
/// signatures and default output behavior.
pub fn run_with_recovery_refinements(
    config: Config,
    repair: LocalRepairConfig,
    fragment_validation: FragmentValidationConfig,
    threading: ThreadGapConfig,
    primary_evidence: PrimaryEvidenceCorrectionConfig,
    low_k_threading: LowKThreadGapConfig,
    recovery: RecoveryRefinementConfig,
) -> Result<RunStats> {
    run_with_threshold_diagnostics(
        config,
        repair,
        fragment_validation,
        threading,
        primary_evidence,
        low_k_threading,
        recovery,
        None,
    )
}

/// Write an optional audit of sample-specific threshold estimates while
/// running the configured assembly.
#[allow(clippy::too_many_arguments)]
pub fn run_with_threshold_diagnostics(
    config: Config,
    repair: LocalRepairConfig,
    fragment_validation: FragmentValidationConfig,
    threading: ThreadGapConfig,
    primary_evidence: PrimaryEvidenceCorrectionConfig,
    low_k_threading: LowKThreadGapConfig,
    recovery: RecoveryRefinementConfig,
    threshold_audit: Option<&Path>,
) -> Result<RunStats> {
    run_with_options(
        config,
        repair,
        fragment_validation,
        threading,
        primary_evidence,
        low_k_threading,
        recovery,
        RunOptions {
            threshold_audit,
            ..RunOptions::default()
        },
    )
}

/// Optional controls for the full pipeline. Older entrypoints retain the
/// configured minimum overlap for every join.
#[derive(Clone, Copy, Debug, Default)]
pub struct RunOptions<'a> {
    pub threshold_audit: Option<&'a Path>,
    /// Allow short overlaps supported by independent flanking pairs. A terminal
    /// mismatch also needs reads spanning and supporting the replacement.
    pub paired_bridges: bool,
}

#[allow(clippy::too_many_arguments)]
pub fn run_with_options(
    config: Config,
    repair: LocalRepairConfig,
    fragment_validation: FragmentValidationConfig,
    threading: ThreadGapConfig,
    primary_evidence: PrimaryEvidenceCorrectionConfig,
    low_k_threading: LowKThreadGapConfig,
    recovery: RecoveryRefinementConfig,
    options: RunOptions<'_>,
) -> Result<RunStats> {
    let threshold_audit = options.threshold_audit;
    config.validate_settings()?;
    validate_run_paths(
        &config,
        &repair,
        &fragment_validation,
        &recovery,
        threshold_audit,
    )?;
    if threshold_audit.is_some() && config.right.is_none() {
        bail!("threshold audit requires paired reads");
    }
    validate_recovery_refinements(&config, &recovery)?;
    if recovery.preserve_phase_origins
        && (!config.whole_path_witness || !config.component_flow || config.max_path_variants < 2)
    {
        bail!("phase-origin preservation requires whole-path witnesses, component flow, and multiple path variants");
    }
    validate_local_repair_config(&config, &repair)?;
    validate_fragment_validation_config(&config, &fragment_validation)?;
    let thread_gap_options = validate_thread_gap_config(&threading)?;
    let low_k_thread_gap_options = validate_low_k_thread_gap_config(&config, &low_k_threading)?;
    if primary_evidence.apply && !config.spectral_correction {
        bail!("primary evidence correction requires the graph-count spectral correction model");
    }
    let mut thread_gap_run = ThreadGapRun::default();
    let mut low_k_thread_gap_run = ThreadGapRun::default();
    let mut primary_evidence_run = PrimaryEvidenceCorrectionRun::default();
    let mut low_k_evidence_run = PrimaryEvidenceCorrectionRun::default();
    let mut repair_run = LocalRepairRun::default();
    let mut fragment_run = FragmentValidationRun::default();
    let started = Instant::now();
    let count_started = Instant::now();
    let mut counter = ExactBucketCounter::new(CountOptions {
        k: config.k,
        buckets: config.buckets,
        max_records_in_memory: config.max_bucket_records,
        min_count: config.min_count,
        rescue_min_count: config.rescue_min_count,
        rescue_min_mean_quality: config.rescue_min_mean_quality,
        rescue_min_anchor_count: 0,
        work_dir: config.work_dir.clone(),
        keep_temps: config.keep_temps,
        threads: config.threads,
    })?;
    let mut accumulated_counter = if config.accumulated_low_k > 0 {
        Some(ExactBucketCounter::new(CountOptions {
            k: config.accumulated_low_k,
            buckets: config.buckets,
            max_records_in_memory: config.max_bucket_records,
            min_count: config.min_count,
            rescue_min_count: config.min_count,
            rescue_min_mean_quality: config.rescue_min_mean_quality,
            rescue_min_anchor_count: 0,
            work_dir: config.work_dir.join("accumulated-low-k"),
            keep_temps: config.keep_temps,
            threads: config.threads,
        })?)
    } else {
        None
    };
    let mut input_records = 0_u64;
    let mut input_bases = 0_u64;
    let mut quality_bases = 0_u64;
    let mut read_store_builder = config
        .read_store
        .as_ref()
        .map(|path| StoreBuilder::create(path, read_store_config(&config)))
        .transpose()?;
    let mut read_store_observe_ns = 0_u128;
    let count_initial_ingest_started = Instant::now();
    if let Some(builder) = read_store_builder.as_mut() {
        ingest_paired_paths_with_store(
            &config.left,
            config.right.as_ref().expect("validated paired read store"),
            config.revcomp_left,
            config.revcomp_right,
            &mut counter,
            accumulated_counter.as_mut(),
            &mut input_records,
            &mut input_bases,
            &mut quality_bases,
            builder,
            &mut read_store_observe_ns,
        )?;
    } else if let Some(low_counter) = accumulated_counter.as_mut().filter(|_| config.threads >= 2) {
        (input_records, input_bases, quality_bases) =
            ingest_initial_dual_counters(&config, &mut counter, low_counter)?;
    } else {
        ingest_path(
            &config.left,
            config.revcomp_left,
            &mut counter,
            accumulated_counter.as_mut(),
            &mut input_records,
            &mut input_bases,
            &mut quality_bases,
        )?;
        if let Some(right) = &config.right {
            ingest_path(
                right,
                config.revcomp_right,
                &mut counter,
                accumulated_counter.as_mut(),
                &mut input_records,
                &mut input_bases,
                &mut quality_bases,
            )?;
        }
    }
    for path in &config.long_reads {
        ingest_path(
            path,
            false,
            &mut counter,
            accumulated_counter.as_mut(),
            &mut input_records,
            &mut input_bases,
            &mut quality_bases,
        )?;
    }
    let count_initial_ingest_ms = count_initial_ingest_started.elapsed().as_millis();
    // Publish the raw store before correction or graph pruning. Its stable
    // input-order pair IDs and immutable records are then available to repair.
    let read_store_finalize_started = Instant::now();
    let read_store_build_stats: ReadStoreBuildStats = read_store_builder
        .map(StoreBuilder::finish)
        .transpose()?
        .unwrap_or_default();
    let read_store_finalize_ms = if config.read_store.is_some() {
        read_store_finalize_started.elapsed().as_millis()
    } else {
        0
    };
    let read_store_observe_ms = read_store_observe_ns / 1_000_000;
    let read_store_ms = read_store_observe_ms.saturating_add(read_store_finalize_ms);
    let count_initial_finish_started = Instant::now();
    let full_recount = config.spectral_correction && !config.sparse_correction_recount;
    let correct_low_k = config.multi_k_rescue && config.spectral_correction;
    let retry_threshold = (config.adaptive_solid
        && config.adaptive_solid_min_count > config.min_count)
        .then_some(config.adaptive_solid_min_count);
    let initial = finish_initial(counter, config.k, full_recount, retry_threshold)?;
    let accumulated = accumulated_counter
        .map(|low| {
            finish_initial(
                low,
                config.accumulated_low_k,
                config.multi_k_rescue && full_recount,
                None,
            )
        })
        .transpose()?;
    let count_initial_finish_ms = count_initial_finish_started.elapsed().as_millis();
    let mut solid_kmers_before_correction = initial.len();
    let mut temporary_bytes = initial.spectrum.temporary_bytes.saturating_add(
        accumulated
            .as_ref()
            .map_or(0, |a| a.spectrum.temporary_bytes),
    );
    let mut corrected_reads = 0_u64;
    let mut corrected_bases = 0_u64;
    let mut correction_mercy_reads = 0_u64;
    let mut correction_index_bytes = 0_usize;
    let mut correction_solid = None;
    let mut low_k_evidence_solid = None;
    let mut effective_min_count = config.min_count;
    let mut adaptive_filtered_kmers = 0_usize;
    let mut adaptive_probe_corrected_reads = 0_u64;
    let mut adaptive_triggered = false;
    let mut adaptive_high_spectrum = None;
    let mut count_low_correction_ingest_ms = 0_u128;
    let mut count_low_correction_finish_ms = 0_u128;
    let mut count_primary_correction_ingest_ms = 0_u128;
    let mut count_primary_correction_finish_ms = 0_u128;
    let accumulated_spectrum = if correct_low_k {
        let low_k = config.accumulated_low_k;
        let low_initial = accumulated.expect("validated low-k counter");
        let low_solid = correction_index(low_initial.keys, &low_initial.spectrum, low_k)?;
        let mut low_config = config.clone();
        low_config.k = low_k;
        low_config.work_dir = config.work_dir.join("multi-k-correction");
        // The rescue graph is deliberately conservative: it receives the same
        // two-anchor correction as a standalone low-k assembly, but does not
        // recursively create another accumulated graph.
        low_config.accumulated_low_k = 0;
        low_config.multi_k_rescue = false;
        low_config.adaptive_high_k = 0;
        let low_pass = run_correction_pass(
            &low_config,
            low_solid,
            config.min_count,
            recovery.correct_low_k_evidence,
            Vec::new(),
        )?;
        count_low_correction_ingest_ms = low_pass.ingest_ms;
        count_low_correction_finish_ms = low_pass.finish_ms;
        temporary_bytes = temporary_bytes.saturating_add(low_pass.spectrum.temporary_bytes);
        low_k_evidence_solid = low_pass.retained_solid;
        // A sparse pass excludes the original solid keys. The low-k graph
        // needs them alongside newly rescued entries, just like the primary.
        Some(if config.sparse_correction_recount {
            merge_spectra(low_initial.spectrum, low_pass.spectrum)
        } else {
            low_pass.spectrum
        })
    } else {
        accumulated.map(|a| a.spectrum)
    };
    // The low graph depends only on its own counts. Compact it while the
    // primary correction model is still just a set of keys. This avoids
    // retaining two full count arrays through graph construction.
    let graph_options = GraphOptions::default();
    let low_graph_started = Instant::now();
    let mut primary_buffer = Vec::new();
    let low_graph = if let Some(low_spectrum) = accumulated_spectrum {
        let low_kmers = low_spectrum.entries.len();
        let mut low_graph = BidirectedGraph::from_entries_with_threads(
            low_spectrum.entries,
            config.accumulated_low_k,
            graph_options,
            config.threads,
        )?;
        low_graph.prune_inferred_weak_tips(
            graph_options,
            config.max_weak_tip_kmers,
            &HashSet::new(),
        );
        let low_unitigs = UnitigGraph::build(&low_graph)?;
        if full_recount {
            primary_buffer = low_graph.into_count_buffer();
        }
        Some((low_kmers, low_unitigs))
    } else {
        None
    };
    let low_graph_time = low_graph_started.elapsed();
    let mut spectrum = initial.spectrum;
    if config.spectral_correction {
        let retry_keys = initial.retry_keys;
        let solid = correction_index(initial.keys, &spectrum, config.k)?;
        let retain_solid = config.observed_edges || primary_evidence.apply;
        let mut pass = run_correction_pass(
            &config,
            solid,
            config.min_count,
            retain_solid,
            primary_buffer,
        )?;
        count_primary_correction_ingest_ms =
            count_primary_correction_ingest_ms.saturating_add(pass.ingest_ms);
        count_primary_correction_finish_ms =
            count_primary_correction_finish_ms.saturating_add(pass.finish_ms);
        temporary_bytes = temporary_bytes.saturating_add(pass.spectrum.temporary_bytes);
        temporary_bytes = temporary_bytes.saturating_add(
            pass.adaptive_high_spectrum
                .as_ref()
                .map(|value| value.temporary_bytes)
                .unwrap_or(0),
        );
        adaptive_probe_corrected_reads = pass.corrected_reads;
        effective_min_count = choose_effective_min_count(
            config.min_count,
            config.adaptive_solid_min_count,
            config.adaptive_solid,
            config.adaptive_solid_correction_rate,
            adaptive_probe_corrected_reads,
            input_records,
        );
        adaptive_triggered = effective_min_count > config.min_count;
        if adaptive_triggered {
            // The retry replaces the previous pass and its model.
            let retry_buffer = std::mem::take(&mut pass.spectrum.entries);
            drop(pass);
            let (retry_solid, retained) = if config.sparse_correction_recount {
                spectrum
                    .entries
                    .retain(|entry| entry.count >= effective_min_count);
                (
                    ExactKmerSet::from_spectrum(&spectrum, config.k)?,
                    spectrum.entries.len(),
                )
            } else {
                let keys = retry_keys.expect("configured adaptive retry keys");
                let retained = keys.len();
                (keys.into_index(config.k)?, retained)
            };
            adaptive_filtered_kmers = solid_kmers_before_correction.saturating_sub(retained);
            solid_kmers_before_correction = retained;
            pass = run_correction_pass(
                &config,
                retry_solid,
                effective_min_count,
                retain_solid,
                retry_buffer,
            )?;
            count_primary_correction_ingest_ms =
                count_primary_correction_ingest_ms.saturating_add(pass.ingest_ms);
            count_primary_correction_finish_ms =
                count_primary_correction_finish_ms.saturating_add(pass.finish_ms);
            temporary_bytes = temporary_bytes.saturating_add(pass.spectrum.temporary_bytes);
            temporary_bytes = temporary_bytes.saturating_add(
                pass.adaptive_high_spectrum
                    .as_ref()
                    .map(|value| value.temporary_bytes)
                    .unwrap_or(0),
            );
        }
        corrected_reads = pass.corrected_reads;
        corrected_bases = pass.corrected_bases;
        correction_mercy_reads = pass.mercy_reads;
        correction_index_bytes = pass.index_bytes;
        adaptive_high_spectrum = pass.adaptive_high_spectrum.take();
        if config.sparse_correction_recount {
            spectrum = merge_spectra(spectrum, pass.spectrum);
        } else {
            spectrum = pass.spectrum;
        }
        correction_solid = pass.retained_solid;
    }
    // Preserve the existing phase breakdown even though graph work now
    // separates the two counting passes.
    let count_ms = (count_started.elapsed() - low_graph_time).as_millis();
    let count_other_ms = [
        count_initial_ingest_ms,
        count_initial_finish_ms,
        count_low_correction_ingest_ms,
        count_low_correction_finish_ms,
        count_primary_correction_ingest_ms,
        count_primary_correction_finish_ms,
    ]
    .into_iter()
    .fold(count_ms, |remaining, phase| remaining.saturating_sub(phase));
    let anchor_supported_kmers = spectrum
        .entries
        .iter()
        .filter(|entry| entry.anchor_count > 0)
        .count();
    let low_count_anchor_rescued_kmers = spectrum
        .entries
        .iter()
        .filter(|entry| entry.count < config.min_count && entry.anchor_count > 0)
        .count();

    let graph_started = Instant::now();
    let mut accumulated_stats = AccumulatedMultiKStats::default();
    let mut low_unitig_graph = None;
    let graph_accumulated_proposal_started = Instant::now();
    if let Some((low_kmers, low_graph)) = low_graph {
        let (proposals, gap_runs) =
            build_accumulated_low_k_proposals(&spectrum, &low_graph.store, &config)?;
        accumulated_stats = AccumulatedMultiKStats {
            low_kmers,
            low_unitigs: low_graph.store.len(),
            gap_runs,
            proposed_kmers: proposals.len(),
        };
        if config.multi_k_rescue {
            low_unitig_graph = Some(low_graph);
        }
        insert_novel_counts(&mut spectrum.entries, &proposals);
    }
    let graph_accumulated_proposal_ms =
        (graph_accumulated_proposal_started.elapsed() + low_graph_time).as_millis();
    let adaptive_high_started = Instant::now();
    let adaptive_high_build = adaptive_high_spectrum
        .take()
        .map(|spectrum| build_adaptive_high_k(&config, spectrum, config.adaptive_high_k))
        .transpose()?;
    let adaptive_high_k_ms = adaptive_high_started.elapsed().as_millis();
    let kmer_observations = spectrum.observations;
    let retained_kmers = spectrum.entries.len();
    let primary_entries = std::mem::take(&mut spectrum.entries);
    drop(spectrum);
    let graph_primary_dbg_started = Instant::now();
    let mut graph = BidirectedGraph::from_entries_with_threads(
        primary_entries,
        config.k,
        graph_options,
        config.threads,
    )?;
    let graph_primary_dbg_ms = graph_primary_dbg_started.elapsed().as_millis();
    if let Some(path) = &repair.weak_tip_regions {
        let snapshot_started = Instant::now();
        let snapshots =
            graph.snapshot_weak_tips(graph_options, config.max_weak_tip_kmers, 8 * 1024 * 1024)?;
        repair_run.weak_tip_regions = snapshots.len();
        write_atomic(path, "weak-tip-regions", true, |writer| {
            local_repair::write_weak_tip_snapshots(writer, &snapshots)
        })?;
        repair_run.weak_tip_snapshot_ms = snapshot_started.elapsed().as_millis();
    }
    let graph_weak_tip_started = Instant::now();
    let weak_tip_support_audit =
        if recovery.protect_fragment_supported_weak_tips || recovery.weak_tip_audit.is_some() {
            let mut store = PairStore::open(
                config
                    .read_store
                    .as_ref()
                    .expect("validated weak-tip store"),
            )?;
            let audit = weak_tip_support::audit_weak_tip_support(
                &graph,
                graph_options,
                config.max_weak_tip_kmers,
                &mut store,
                weak_tip_support::WeakTipSupportOptions {
                    max_context_bases: config.max_pair_fragment_bases,
                    max_fragment_bases: config.max_pair_fragment_bases,
                    min_base_quality: config.rescue_min_mean_quality.max(30),
                    revcomp_left: config.revcomp_left,
                    ..Default::default()
                },
            )?;
            if let Some(path) = &recovery.weak_tip_audit {
                write_atomic(path, "weak-tip-support", true, |writer| {
                    weak_tip_support::write_weak_tip_support_audit(writer, &audit)
                })?;
            }
            Some(audit)
        } else {
            None
        };
    let weak_tip_stats = if recovery.protect_fragment_supported_weak_tips {
        graph.prune_inferred_weak_tips(
            graph_options,
            config.max_weak_tip_kmers,
            &weak_tip_support_audit
                .as_ref()
                .expect("completed weak-tip audit")
                .protected_keys,
        )
    } else {
        graph.prune_inferred_weak_tips(graph_options, config.max_weak_tip_kmers, &HashSet::new())
    };
    let graph_weak_tip_ms = graph_weak_tip_started.elapsed().as_millis();
    // Release audit rows now. Keep the small applied-key set through optional
    // graph repair so newly appended endpoint aliases also receive the guard.
    let (weak_tip_support_stats, protected_weak_keys) = weak_tip_support_audit
        .map(|audit| {
            (
                Some(audit.stats),
                if recovery.protect_fragment_supported_weak_tips {
                    audit.protected_keys
                } else {
                    HashSet::new()
                },
            )
        })
        .unwrap_or_default();
    let mut observed_edge_index_bytes = 0;
    let mut observed_edge_stats = ObservedEdgePruneStats::default();
    let mut observed_edge_ms = 0;
    if config.observed_edges {
        let edge_started = Instant::now();
        let mut observed = ObservedEdgeIndex::new(&graph)?;
        ingest_observed_edges_path(
            &config.left,
            config.revcomp_left,
            correction_solid.as_ref(),
            &config,
            &mut observed,
        )?;
        if let Some(right) = &config.right {
            ingest_observed_edges_path(
                right,
                config.revcomp_right,
                correction_solid.as_ref(),
                &config,
                &mut observed,
            )?;
        }
        for path in &config.long_reads {
            ingest_observed_edges_path(path, false, None, &config, &mut observed)?;
        }
        observed_edge_index_bytes = observed.memory_bytes();
        observed_edge_stats = graph.retain_observed_edges(&observed.into_masks());
        observed_edge_ms = edge_started.elapsed().as_millis();
    }
    if !primary_evidence.apply {
        drop(correction_solid.take());
    }
    let graph_unitig_started = Instant::now();
    let mut unitig_graph = UnitigGraph::build(&graph)?;
    let graph_unitig_ms = graph_unitig_started.elapsed().as_millis();
    let graph_nodes = graph.nodes.len();
    let graph_index_bytes = graph.lookup_index_bytes();
    // The uncompacted DBG is not needed after unitig construction. Keeping it
    // alive through placement/inference used to stack the largest pipeline
    // representations at peak RSS.
    drop(graph);
    // Low-k inference is independent of the primary spectrum. Finish compacting
    // the primary graph first so count entries and the DBG do not remain live
    // throughout low-k candidate generation, selection, and abundance fitting.
    let multi_k_rescue_started = Instant::now();
    let low_k_evidence_index_bytes = low_k_evidence_solid
        .as_ref()
        .map_or(0, ExactKmerSet::memory_bytes);
    let low_k_evidence_model =
        low_k_evidence_solid
            .as_ref()
            .map(|solid| PrimaryEvidenceCorrectionModel {
                solid,
                min_gain: config.correction_min_gain,
                min_solid_windows: config.correction_min_solid_windows,
                reverse_right_for_count: config.revcomp_right,
            });
    let low_k_rescue = low_unitig_graph
        .as_ref()
        .map(|graph| {
            build_low_k_rescue(
                &config,
                graph,
                config.accumulated_low_k,
                low_k_thread_gap_options,
                &mut low_k_thread_gap_run,
                low_k_evidence_model,
                &mut low_k_evidence_run,
                RescueTerminalPolicy::LowKMerge,
            )
        })
        .transpose()?;
    if let (Some(path), Some(graph)) = (&config.low_k_gfa, low_unitig_graph.as_ref()) {
        write_gfa_atomic(path, graph, config.accumulated_low_k)?;
    }
    drop(low_unitig_graph);
    drop(low_k_evidence_solid);
    let multi_k_rescue_ms = multi_k_rescue_started.elapsed().as_millis();
    let graph_ms = (graph_started.elapsed() + low_graph_time).as_millis();
    let graph_other_ms = [
        graph_accumulated_proposal_ms,
        multi_k_rescue_ms,
        adaptive_high_k_ms,
        graph_primary_dbg_ms,
        graph_weak_tip_ms,
        observed_edge_ms,
        graph_unitig_ms,
    ]
    .into_iter()
    .fold(graph_ms, |remaining, phase| remaining.saturating_sub(phase));

    let evidence_started = Instant::now();
    let mut placement_index = PlacementIndex::build(&unitig_graph, config.k);
    let repair_started = Instant::now();
    if let Some(path) = &repair.audit {
        let mut store = PairStore::open(
            config
                .read_store
                .as_ref()
                .expect("validated local-repair store"),
        )?;
        let (rows, patches, stats) = local_repair::audit_terminal_bridges(
            &unitig_graph,
            &placement_index,
            &mut store,
            local_repair::LocalRepairOptions {
                primary_k: config.k,
                local_k: repair
                    .proposal_k
                    .unwrap_or(if config.accumulated_low_k > 0 {
                        config.accumulated_low_k
                    } else {
                        config.k
                    }),
                max_context_bases: config.max_pair_fragment_bases,
                max_bridge_bases: config
                    .terminal_extension_max_bases
                    .saturating_add(2 * config.k),
                max_fragment_bases: config.max_pair_fragment_bases,
                max_candidate_pairs: 1_000,
                max_candidate_pages: 256,
                max_total_candidate_pair_refs: ACTIVE_REGION_MAX_TOTAL_CANDIDATE_PAIR_REFS,
                max_total_candidate_bytes: repair.max_candidate_bytes.unwrap_or(128 * 1024 * 1024),
                max_seed_posting_scan_entries: 64_000,
                max_local_nodes: 10_000,
                max_local_walk_states: 20_000,
                max_targets: 8,
                min_pair_support: (config.terminal_extension_min_support as usize).max(3),
                min_transition_support: 2,
                min_start_bins: 2,
                start_bin_width: 16,
                min_mean_quality: config.rescue_min_mean_quality,
                revcomp_left: config.revcomp_left,
                revcomp_right: config.revcomp_right,
            },
        )?;
        write_atomic(path, "local-repair", true, |writer| {
            local_repair::write_local_repair_rows(writer, &rows, repair.apply)
        })?;
        repair_run.stats = stats;
        repair_run.audit_ms = repair_started.elapsed().as_millis();
        if repair.apply && !patches.is_empty() {
            let apply_started = Instant::now();
            repair_run.applied =
                local_repair::apply_terminal_bridges(&mut unitig_graph, config.k, &patches)?;
            // Rebuild all placements before the first read threading. Evidence
            // and inference therefore consume the actual repaired topology.
            drop(placement_index);
            placement_index = PlacementIndex::build(&unitig_graph, config.k);
            repair_run.apply_ms = apply_started.elapsed().as_millis();
        }
    }
    // A repair bridge repeats its endpoint k-mers in a new unitig. Project
    // retained keys only after topology changes so those aliases are guarded.
    let protected_weak_unitigs =
        unitigs_containing_keys(&unitig_graph, config.k, &protected_weak_keys);
    drop(protected_weak_keys);
    let repair_elapsed_ms = if repair.audit.is_some() {
        repair_started.elapsed().as_millis()
    } else {
        0
    };
    let mut evidence = EvidenceHypergraph::default();
    if threshold_audit.is_some() {
        evidence.enable_fragment_span_audit();
    }
    if config.bcec_audit.is_some() {
        evidence.enable_bcec_audit(BcecAuditConfig {
            insert_bin_width: config.bcec_insert_bin,
        });
    }
    evidence.capture_ambiguous_pair_links = config.component_flow && config.max_path_variants > 1;
    let primary_evidence_model = primary_evidence
        .apply
        .then(|| PrimaryEvidenceCorrectionModel {
            solid: correction_solid
                .as_ref()
                .expect("validated spectral correction retains the graph-count model"),
            min_gain: config.correction_min_gain,
            min_solid_windows: config.correction_min_solid_windows,
            reverse_right_for_count: config.revcomp_right,
        });
    if let Some(right) = &config.right {
        thread_pairs_with_store_models(
            &config.left,
            right,
            config.revcomp_left,
            config.revcomp_right,
            &placement_index,
            &unitig_graph,
            config.k,
            config.max_pair_bridge_hops,
            config.max_pair_bridge_bases,
            config.max_pair_fragment_bases,
            config.threads,
            &mut evidence,
            None,
            &mut 0,
            thread_gap_options,
            &mut thread_gap_run,
            primary_evidence_model,
            &mut primary_evidence_run,
        )?;
    } else {
        thread_single_path_models(
            &config.left,
            config.revcomp_left,
            &placement_index,
            &unitig_graph,
            false,
            &mut evidence,
            thread_gap_options,
            &mut thread_gap_run,
            primary_evidence_model,
            &mut primary_evidence_run,
        )?;
    }
    // Keep the immutable count model only through short-read replay. It is not
    // needed by long-read evidence, inference, or raw-fragment validation.
    drop(correction_solid);
    for path in &config.long_reads {
        thread_single_path(
            path,
            false,
            &placement_index,
            &unitig_graph,
            true,
            &mut evidence,
        )?;
    }
    let evidence_ms = evidence_started
        .elapsed()
        .as_millis()
        .saturating_sub(repair_elapsed_ms);

    let active_region_started = Instant::now();
    let (active_region_stats, active_region_patches) = if let Some(path) = &config.active_regions {
        let store_path = config
            .read_store
            .as_ref()
            .expect("validated active-region output has a read store");
        let mut store = PairStore::open(store_path)?;
        let (rows, patches, stats) = audit_terminal_regions(
            &unitig_graph,
            &placement_index,
            &mut store,
            ActiveRegionOptions {
                primary_k: config.k,
                seed_config: ClosedSyncmerConfig {
                    k: config.read_store_seed_k,
                    s: config.read_store_syncmer_s,
                },
                max_context_bases: config.max_pair_fragment_bases,
                max_fragment_bases: config.max_pair_fragment_bases,
                max_extension_bases: config.terminal_extension_max_bases.max(config.k),
                max_candidate_pairs: 100_000,
                max_candidate_pages: 4096,
                max_total_candidate_pair_refs: ACTIVE_REGION_MAX_TOTAL_CANDIDATE_PAIR_REFS,
                min_pair_support: (config.terminal_extension_min_support as usize).max(3),
                min_start_bins: 2,
                start_bin_width: 16,
                min_dominance: config.terminal_extension_dominance.max(3.0),
                min_mean_quality: config.rescue_min_mean_quality,
                revcomp_left: config.revcomp_left,
                revcomp_right: config.revcomp_right,
            },
        )?;
        write_active_regions_atomic(path, &rows, config.apply_active_regions)?;
        (stats, patches)
    } else {
        (ActiveRegionStats::default(), Vec::new())
    };
    let active_region_ms = if config.active_regions.is_some() {
        active_region_started.elapsed().as_millis()
    } else {
        0
    };
    let placement_index_bytes = placement_index.memory_bytes();
    let placement_unique_kmers = placement_index.unique_kmers();
    // All reads have been threaded; inference consumes the compact evidence
    // hypergraph rather than the k-mer-to-unitig placement table.
    drop(placement_index);
    let (bcec_audit_observe_ms, bcec_audit_finalize_ms) = if let Some(path) = &config.bcec_audit {
        let audit = evidence
            .take_bcec_audit()
            .expect("BCEC audit was enabled before pair threading");
        let observation_ms = audit.observation_ns() / 1_000_000;
        let finalize_started = Instant::now();
        let summary = audit.into_summary(&unitig_graph);
        write_bcec_audit(path, &summary)?;
        (observation_ms, finalize_started.elapsed().as_millis())
    } else {
        (0, 0)
    };
    let bcec_audit_ms = bcec_audit_observe_ms.saturating_add(bcec_audit_finalize_ms);

    let inference_started = Instant::now();
    let primary_infer_options = InferOptions {
        threads: config.threads,
        min_len: config.min_len,
        dominant_edge_min_support: config.dominant_edge_min_support,
        dominant_edge_ratio: config.dominant_edge_ratio,
        coverage_fallback_min: config.coverage_fallback_min,
        coverage_fallback_ratio: config.coverage_fallback_ratio,
        max_extension_unitigs: config.max_extension_unitigs,
        max_path_variants: config.max_path_variants,
        whole_path_witness: config.whole_path_witness,
        ambiguous_pair_max_hops: config.max_pair_bridge_hops,
        ambiguous_pair_max_bases: config.max_pair_bridge_bases,
        component_flow: config.component_flow,
        component_flow_min_coverage: config.component_flow_min_coverage,
        component_flow_max_paths: config.component_flow_max_paths,
        component_flow_max_non_dominant: config.component_flow_max_non_dominant,
        component_flow_max_unsupported: config.component_flow_max_unsupported,
        joint_path_cover: config.joint_path_cover,
        joint_path_cover_min_unique_support: config.joint_path_cover_min_unique_support,
        competitive_prune_min_abundance: config
            .fragment_competitive_prune
            .then_some(config.fragment_prune_min_abundance)
            .unwrap_or(0.0),
        ..InferOptions::default()
    };
    let mut inference = if recovery.preserve_phase_origins || !protected_weak_unitigs.is_empty() {
        mintx_infer::infer_with_recovery_guard(
            &unitig_graph,
            &evidence,
            config.k,
            primary_infer_options,
            recovery.preserve_phase_origins,
            &protected_weak_unitigs,
            config.max_pair_fragment_bases,
        )?
    } else {
        infer(&unitig_graph, &evidence, config.k, primary_infer_options)?
    };
    let multi_k_rescue_evidence_classes = low_k_rescue
        .as_ref()
        .map(|rescue| rescue.evidence_classes)
        .unwrap_or(0);
    let boundary_support = threshold_audit.and_then(|_| {
        low_k_rescue
            .as_ref()
            .map(|rescue| threshold_diagnostics::support_histogram(&rescue.inference.transcripts))
    });
    let (boundary_rescue, deferred_rescue) = low_k_rescue
        .map(|rescue| {
            partition_low_k_boundary_candidates(
                rescue.inference.transcripts,
                config.multi_k_boundary_min_pair_support,
            )
        })
        .unwrap_or_default();
    // Strong pair support lets selected path-validated low-k candidates use
    // the same raw-read and mate-geometry terminal completion as primary-k
    // candidates. Weak rescue candidates remain post-boundary: the real-RNA
    // screen found that extending them introduced split-locus chimeras.
    let boundary_merge_stats = merge_low_k_transcripts(&mut inference, boundary_rescue, &config);
    let active_region_apply_started = Instant::now();
    let active_region_apply_stats = if config.apply_active_regions {
        apply_active_region_patches(&mut inference, &active_region_patches)
    } else {
        ActiveRegionApplyStats::default()
    };
    let active_region_apply_ms = if config.apply_active_regions {
        active_region_apply_started.elapsed().as_millis()
    } else {
        0
    };
    let terminal_extension_started = Instant::now();
    let extension_stats = extend_transcript_terminals(
        &mut inference,
        &config,
        config.terminal_extension_iterations,
        config.terminal_extension_min_support,
        config.terminal_extension_dominance,
        config.terminal_extension_max_bases,
    )?;
    let terminal_extension_ms = terminal_extension_started.elapsed().as_millis();
    let paired_terminal_started = Instant::now();
    let (paired_extension_stats, alternatives) = if config.paired_terminal_extension_rounds > 0 {
        extend_transcript_terminals_paired(&mut inference, &config, &extension_stats.read_ends)?
    } else {
        (TerminalExtensionResult::default(), Vec::new())
    };
    drop(extension_stats.read_ends);
    let paired_terminal_extension_ms = paired_terminal_started.elapsed().as_millis();
    let deferred_merge_stats = merge_low_k_transcripts(&mut inference, deferred_rescue, &config);
    let multi_k_merge_stats = boundary_merge_stats.combined(deferred_merge_stats);
    let overlap_stitch_started = Instant::now();
    let overlap_stitch_stats = if config.reciprocal_overlap_stitch {
        stitch_reciprocal_overlaps(
            &mut inference,
            &config,
            &alternatives,
            &paired_extension_stats,
            options.paired_bridges,
        )?
    } else {
        OverlapStitchStats::default()
    };
    drop(paired_extension_stats.displaced);
    let overlap_stitch_ms = overlap_stitch_started.elapsed().as_millis();
    let adaptive_high_kmers = adaptive_high_build
        .as_ref()
        .map(|build| build.kmers)
        .unwrap_or(0);
    let adaptive_high_unitigs = adaptive_high_build
        .as_ref()
        .map(|build| build.unitigs)
        .unwrap_or(0);
    let adaptive_high_evidence_classes = adaptive_high_build
        .as_ref()
        .map(|build| build.evidence_classes)
        .unwrap_or(0);
    let adaptive_high_merge_started = Instant::now();
    let adaptive_high_merge_stats = adaptive_high_build
        .map(|build| merge_adaptive_high_k(&mut inference, build, &config))
        .unwrap_or_default();
    let adaptive_high_merge_ms = adaptive_high_merge_started.elapsed().as_millis();
    let inference_ms = inference_started.elapsed().as_millis();

    if let Some(path) = &fragment_validation.audit {
        let audit_started = Instant::now();
        let placements = PlacementIndex::build(&unitig_graph, config.k);
        let mut store = PairStore::open(
            config
                .read_store
                .as_ref()
                .expect("validated fragment store"),
        )?;
        let mut options = fragment_validation::FragmentValidationOptions {
            primary_k: config.k,
            flank_bases: 2 * config.k,
            nomination_stride: config.k,
            max_fragment_bases: config.max_pair_fragment_bases,
            min_pair_support: (config.terminal_extension_min_support as usize).max(3),
            min_mean_quality: config.rescue_min_mean_quality,
            revcomp_left: config.revcomp_left,
            revcomp_right: config.revcomp_right,
            ..Default::default()
        };
        if let Some(bytes) = fragment_validation.max_candidate_bytes {
            options.max_total_decoded_bytes = bytes;
        }
        if let Some(cells) = fragment_validation.max_alignment_cells {
            options.max_total_alignment_cells = usize::try_from(cells)
                .context("fragment alignment cell budget exceeds this platform")?;
        }
        if let Some(bytes) = fragment_validation.max_context_index_bytes {
            options.max_total_context_index_bytes = bytes;
        }
        if let Some(sites) = fragment_validation.max_sites {
            options.max_sites = sites;
        }
        if let Some(refs) = fragment_validation.max_candidate_pair_refs {
            options.max_total_candidate_pair_refs = refs;
        }
        let (rows, summary) = fragment_validation::audit_candidate_fragments(
            &unitig_graph,
            &placements,
            &mut store,
            &inference.transcripts,
            options,
        )?;
        write_atomic(path, "fragment-validation", true, |writer| {
            fragment_validation::write_fragment_validation_rows(writer, &rows)
        })?;
        fragment_run.stats = Some(summary);
        fragment_run.audit_ms = audit_started.elapsed().as_millis();
    }

    if let Some(path) = threshold_audit {
        let fragment_spans = evidence.take_fragment_span_audit();
        write_atomic(path, "threshold-audit", false, |writer| {
            threshold_diagnostics::write_rows(
                writer,
                fragment_spans.as_ref(),
                config.max_pair_fragment_bases,
                evidence.stats.uniquely_bridged_pairs,
                boundary_support.as_ref(),
                config.multi_k_boundary_min_pair_support,
            )
        })?;
    }
    let selected = select_primary(&inference.transcripts, &config, &unitig_graph, &evidence);
    write_fasta_atomic(&config.output, &inference, &selected)?;
    if let Some(path) = &config.confidence {
        write_confidence(path, &inference)?;
    }
    if let Some(prefix) = &config.tier_prefix {
        write_tier_fastas(prefix, &inference, &config)?;
    }
    if let Some(path) = &config.gfa {
        write_gfa(path, &unitig_graph, config.k)?;
    }

    let mut stats = RunStats {
        input_records,
        input_bases,
        quality_bases,
        kmer_observations,
        retained_kmers,
        solid_kmers_before_correction,
        corrected_reads,
        corrected_bases,
        correction_mercy_reads,
        adaptive_probe_corrected_reads,
        adaptive_triggered,
        correction_index_bytes,
        anchor_supported_kmers,
        low_count_anchor_rescued_kmers,
        effective_min_count,
        adaptive_filtered_kmers,
        accumulated_low_kmers: accumulated_stats.low_kmers,
        accumulated_low_unitigs: accumulated_stats.low_unitigs,
        accumulated_gap_runs: accumulated_stats.gap_runs,
        accumulated_proposed_kmers: accumulated_stats.proposed_kmers,
        multi_k_rescue_candidates: multi_k_merge_stats.candidates,
        multi_k_rescue_accepted: multi_k_merge_stats.accepted,
        multi_k_rescue_exact_duplicates: multi_k_merge_stats.exact_duplicates,
        multi_k_rescue_evidence_classes,
        multi_k_boundary_candidates: boundary_merge_stats.candidates,
        multi_k_boundary_accepted: boundary_merge_stats.accepted,
        adaptive_high_kmers,
        adaptive_high_unitigs,
        adaptive_high_evidence_classes,
        adaptive_high_candidates: adaptive_high_merge_stats.candidates,
        adaptive_high_pair_bridges: adaptive_high_merge_stats.pair_bridges,
        adaptive_high_terminal_swaps: adaptive_high_merge_stats.terminal_swaps,
        adaptive_high_accepted: adaptive_high_merge_stats.accepted,
        adaptive_high_exact_duplicates: adaptive_high_merge_stats.exact_duplicates,
        overlap_stitch_candidates: overlap_stitch_stats.candidates,
        overlap_stitch_accepted: overlap_stitch_stats.accepted,
        overlap_stitch_canonical_duplicates: overlap_stitch_stats.canonical_duplicates,
        graph_nodes,
        graph_index_bytes,
        weak_tip_candidates: weak_tip_stats.candidate_tips,
        pruned_weak_tip_nodes: weak_tip_stats.removed_nodes,
        observed_edge_index_bytes,
        inferred_oriented_arcs: observed_edge_stats.inferred_oriented_arcs,
        observed_oriented_arcs: observed_edge_stats.observed_oriented_arcs,
        pruned_unobserved_oriented_arcs: observed_edge_stats.pruned_oriented_arcs,
        unitigs: unitig_graph.store.len(),
        packed_unitig_bytes: unitig_graph.store.packed_bytes(),
        placement_index_bytes,
        evidence_classes: evidence.classes.len(),
        output_records: selected.iter().filter(|&&keep| keep).count(),
        output_bases: inference
            .transcripts
            .iter()
            .zip(&selected)
            .filter_map(|(t, &keep)| keep.then_some(t.sequence.len()))
            .sum(),
        path_validated_records: inference
            .transcripts
            .iter()
            .filter(|transcript| path_validated_candidate_passes(transcript, &config))
            .count(),
        path_validated_bases: inference
            .transcripts
            .iter()
            .filter(|transcript| path_validated_candidate_passes(transcript, &config))
            .map(|transcript| transcript.sequence.len())
            .sum(),
        terminal_extended_records: extension_stats.records,
        terminal_extended_bases: extension_stats.bases,
        paired_terminal_extended_records: paired_extension_stats.records,
        paired_terminal_extended_bases: paired_extension_stats.bases,
        paired_terminal_preserved_parent_records: paired_extension_stats.preserved_parents,
        read_store_pairs: read_store_build_stats.pairs,
        read_store_pages: read_store_build_stats.pages,
        read_store_distinct_seeds: read_store_build_stats.distinct_seeds,
        read_store_postings: read_store_build_stats.postings,
        read_store_bytes: read_store_build_stats.store_bytes,
        active_region_terminal_regions: active_region_stats.terminal_regions,
        active_region_queried_regions: active_region_stats.queried_regions,
        active_region_candidate_pairs: active_region_stats.candidate_pairs,
        active_region_candidate_pages: active_region_stats.candidate_pages,
        active_region_exact_outward_pairs: active_region_stats.exact_outward_pairs,
        active_region_proper_mate_pairs: active_region_stats.proper_mate_pairs,
        active_region_ambiguous_pairs: active_region_stats.ambiguous_pairs,
        active_region_witnessed_regions: active_region_stats.witnessed_regions,
        active_region_certified_regions: active_region_stats.certified_regions,
        active_region_applied_patches: active_region_apply_stats.patches,
        active_region_extended_records: active_region_apply_stats.records,
        active_region_extended_bases: active_region_apply_stats.bases,
        count_ms,
        count_initial_ingest_ms,
        count_initial_finish_ms,
        count_low_correction_ingest_ms,
        count_low_correction_finish_ms,
        count_primary_correction_ingest_ms,
        count_primary_correction_finish_ms,
        count_other_ms,
        graph_ms,
        graph_accumulated_proposal_ms,
        graph_primary_dbg_ms,
        graph_weak_tip_ms,
        graph_unitig_ms,
        graph_other_ms,
        observed_edge_ms,
        evidence_ms,
        bcec_audit_observe_ms,
        bcec_audit_finalize_ms,
        bcec_audit_ms,
        read_store_observe_ms,
        read_store_finalize_ms,
        read_store_ms,
        active_region_ms,
        active_region_apply_ms,
        inference_ms,
        terminal_extension_ms,
        paired_terminal_extension_ms,
        overlap_stitch_ms,
        multi_k_rescue_ms,
        adaptive_high_k_ms,
        adaptive_high_merge_ms,
        total_ms: started.elapsed().as_millis(),
    };
    if let Some(path) = &config.report {
        write_report(
            path,
            &config,
            &stats,
            &evidence,
            &inference,
            placement_unique_kmers,
            temporary_bytes,
            &repair,
            &repair_run,
            &fragment_validation,
            &fragment_run,
            thread_gap_options,
            &thread_gap_run,
            primary_evidence.apply.then_some(&primary_evidence_run),
            low_k_thread_gap_options,
            &low_k_thread_gap_run,
            recovery.preserve_phase_origins,
            recovery.protect_fragment_supported_weak_tips,
            weak_tip_support_stats.as_ref(),
            protected_weak_unitigs.len(),
            recovery
                .correct_low_k_evidence
                .then_some(&low_k_evidence_run),
            low_k_evidence_index_bytes,
            overlap_stitch_stats.paired_bridges,
        )?;
        stats.total_ms = started.elapsed().as_millis();
    }
    Ok(stats)
}

#[derive(Default, Debug, Clone, Copy)]
struct ReadExtensions {
    extended: bool,
    prefix_singleton: bool,
    suffix_singleton: bool,
}

#[derive(Debug, Default)]
struct TerminalExtensionResult {
    read_ends: Vec<ReadExtensions>,
    displaced: Vec<Vec<u8>>,
    first_cycle: terminal_witness::FirstCycleNoise,
    records: usize,
    bases: usize,
    preserved_parents: usize,
}

#[derive(Debug, Default, Clone, Copy)]
struct ActiveRegionApplyStats {
    patches: usize,
    records: usize,
    bases: usize,
}

#[derive(Debug, Default, Clone, Copy)]
struct AccumulatedMultiKStats {
    low_kmers: usize,
    low_unitigs: usize,
    gap_runs: usize,
    proposed_kmers: usize,
}

#[derive(Debug, Default)]
struct LowKRescueBuild {
    inference: InferenceResult,
    evidence_classes: usize,
}

#[derive(Debug, Default)]
struct AdaptiveHighKBuild {
    inference: InferenceResult,
    kmers: usize,
    unitigs: usize,
    evidence_classes: usize,
}

#[derive(Debug, Default, Clone, Copy)]
struct AdaptiveHighKMergeStats {
    candidates: usize,
    pair_bridges: usize,
    terminal_swaps: usize,
    accepted: usize,
    exact_duplicates: usize,
}

#[derive(Debug, Default, Clone, Copy)]
struct LowKRescueMergeStats {
    candidates: usize,
    accepted: usize,
    exact_duplicates: usize,
}

impl LowKRescueMergeStats {
    fn combined(self, other: Self) -> Self {
        Self {
            candidates: self.candidates.saturating_add(other.candidates),
            accepted: self.accepted.saturating_add(other.accepted),
            exact_duplicates: self.exact_duplicates.saturating_add(other.exact_duplicates),
        }
    }
}

#[derive(Debug, Default, Clone, Copy)]
struct OverlapStitchStats {
    paired_bridges: Option<usize>,
    candidates: usize,
    accepted: usize,
    canonical_duplicates: usize,
}

fn build_accumulated_low_k_proposals(
    primary: &Spectrum,
    low_unitigs: &PackedUnitigStore,
    config: &Config,
) -> Result<(Vec<KmerCount>, usize)> {
    let primary_set = ExactKmerSet::from_spectrum(primary, config.k)?;
    let scan = |ids| propose_primary_kmers_from_low_unitigs(&primary_set, low_unitigs, ids, config);
    // Both anchors must belong to the same unitig. Share the exact index,
    // keep short scans serial and use the caller for the first range.
    let len = low_unitigs.len();
    let workers = config.threads.min(len / 1024);
    let (mut proposals, gap_runs) = if workers <= 1 {
        scan(0..len)
    } else {
        let step = len.div_ceil(workers);
        std::thread::scope(|scope| -> Result<_> {
            let jobs: Vec<_> = (step..len)
                .step_by(step)
                .map(|start| scope.spawn(move || scan(start..(start + step).min(len))))
                .collect();
            let (mut proposals, mut runs) = scan(0..step);
            for job in jobs {
                let (more, count) = job
                    .join()
                    .map_err(|_| anyhow::anyhow!("low-k proposal worker panicked"))?;
                proposals.extend(more);
                runs += count;
            }
            Ok((proposals, runs))
        })?
    };
    drop(primary_set);
    proposals.sort_unstable_by_key(|entry| entry.bits);
    // All proposals share the same count and anchor support. Retain
    // the best quality when several unitigs propose the same key.
    proposals.dedup_by(|next, retained| {
        if next.bits != retained.bits {
            return false;
        }
        retained.quality_sum = retained.quality_sum.max(next.quality_sum);
        true
    });
    Ok((proposals, gap_runs))
}

// Both slices are sorted and unique. The exact primary membership test
// excludes shared keys. Shift each intervening range just once, starting
// at the high end, without allocating another full primary spectrum.
fn insert_novel_counts(entries: &mut Vec<KmerCount>, proposals: &[KmerCount]) {
    let mut end = entries.len();
    entries.reserve_exact(proposals.len());
    entries.extend_from_slice(proposals);
    for (i, proposal) in proposals.iter().enumerate().rev() {
        let start = entries[..end].partition_point(|entry| entry.bits < proposal.bits);
        debug_assert!(start == end || entries[start].bits != proposal.bits);
        entries.copy_within(start..end, start + i + 1);
        entries[start + i] = *proposal;
        end = start;
    }
}

#[derive(Debug, Clone, Copy)]
enum RescueTerminalPolicy {
    LowKMerge,
    All,
}

fn unitigs_containing_keys(graph: &UnitigGraph, k: usize, keys: &HashSet<u128>) -> HashSet<usize> {
    if keys.is_empty() {
        return HashSet::new();
    }
    (0..graph.store.len())
        .filter(|&id| {
            let mut found = false;
            for_each_canonical_kmer(&graph.store.sequence(id, true), k, |_, key| {
                found |= keys.contains(&key.bits);
            });
            found
        })
        .collect()
}

// Match the original per-iteration addition, including floating-point rounding.
// Unknown confidence contracts remain eligible rather than being pruned.
fn terminal_confidence_upper(confidence: f64, iterations: usize) -> Option<f64> {
    if !confidence.is_finite() || !(0.0..=1.0).contains(&confidence) {
        return None;
    }
    let mut upper = confidence;
    for _ in 0..iterations.min(64) {
        upper = (upper + 0.02).min(1.0);
        if upper == 1.0 {
            return Some(upper);
        }
    }
    Some(if iterations > 64 { 1.0 } else { upper })
}

// Ordinary terminal extension can only change sequence and confidence. Keep
// all vector slots so boundary partition, ordering and dedup remain intact.
fn low_k_terminal_may_merge(transcript: &Transcript, config: &Config, iterations: usize) -> bool {
    if transcript.unsupported_ambiguous_transitions != 0 {
        return false;
    }
    let low_support = (config.multi_k_rescue_min_read_support > 0
        && transcript.read_support >= config.multi_k_rescue_min_read_support)
        || (config.multi_k_rescue_min_pair_support > 0
            && transcript.pair_support >= config.multi_k_rescue_min_pair_support);
    if !low_support {
        return false;
    }
    let primary_support = transcript.tier == ConfidenceTier::High
        || (config.discovery_min_read_support == 0 && config.discovery_min_pair_support == 0)
        || (config.discovery_min_read_support > 0
            && transcript.read_support >= config.discovery_min_read_support)
        || (config.discovery_min_pair_support > 0
            && transcript.pair_support >= config.discovery_min_pair_support);
    if !primary_support {
        return false;
    }
    terminal_confidence_upper(transcript.confidence, iterations)
        .is_none_or(|upper| !(upper < config.primary_min_confidence))
}

fn build_low_k_rescue(
    config: &Config,
    graph: &UnitigGraph,
    k: usize,
    thread_gap_options: Option<ThreadGapOptions>,
    thread_gap_run: &mut ThreadGapRun,
    correction_model: Option<PrimaryEvidenceCorrectionModel<'_>>,
    correction_run: &mut PrimaryEvidenceCorrectionRun,
    terminal_policy: RescueTerminalPolicy,
) -> Result<LowKRescueBuild> {
    let evidence = thread_low_k_rescue_evidence_with_model(
        config,
        graph,
        k,
        thread_gap_options,
        thread_gap_run,
        correction_model,
        correction_run,
    )?;
    let evidence_classes = evidence.classes.len();
    let mut inference = infer(
        graph,
        &evidence,
        k,
        InferOptions {
            threads: config.threads,
            min_len: config.min_len,
            dominant_edge_min_support: config.dominant_edge_min_support,
            dominant_edge_ratio: config.dominant_edge_ratio,
            coverage_fallback_min: config.coverage_fallback_min,
            coverage_fallback_ratio: config.coverage_fallback_ratio,
            max_extension_unitigs: config.max_extension_unitigs,
            max_path_variants: config.max_path_variants,
            whole_path_witness: config.whole_path_witness,
            ambiguous_pair_max_hops: config.max_pair_bridge_hops,
            ambiguous_pair_max_bases: config.max_pair_bridge_bases,
            component_flow: config.component_flow,
            component_flow_min_coverage: config.component_flow_min_coverage,
            component_flow_max_paths: config.component_flow_max_paths,
            component_flow_max_non_dominant: config.component_flow_max_non_dominant,
            component_flow_max_unsupported: config.component_flow_max_unsupported,
            joint_path_cover: config.joint_path_cover,
            joint_path_cover_min_unique_support: config.joint_path_cover_min_unique_support,
            competitive_prune_min_abundance: config
                .fragment_competitive_prune
                .then_some(config.fragment_prune_min_abundance)
                .unwrap_or(0.0),
            ..InferOptions::default()
        },
    )?;
    let selected = matches!(terminal_policy, RescueTerminalPolicy::LowKMerge).then(|| {
        inference
            .transcripts
            .iter()
            .map(|transcript| {
                low_k_terminal_may_merge(transcript, config, config.terminal_extension_iterations)
            })
            .collect::<Vec<_>>()
    });
    let mut low_config = config.clone();
    low_config.k = k;
    extend_transcript_terminals_selected(
        &mut inference,
        &low_config,
        config.terminal_extension_iterations,
        config.terminal_extension_min_support,
        config.terminal_extension_dominance,
        config.terminal_extension_max_bases,
        selected.as_deref(),
    )?;
    Ok(LowKRescueBuild {
        inference,
        evidence_classes,
    })
}

#[cfg(test)]
fn thread_low_k_rescue_evidence(
    config: &Config,
    graph: &UnitigGraph,
    k: usize,
    thread_gap_options: Option<ThreadGapOptions>,
    thread_gap_run: &mut ThreadGapRun,
) -> Result<EvidenceHypergraph> {
    thread_low_k_rescue_evidence_with_model(
        config,
        graph,
        k,
        thread_gap_options,
        thread_gap_run,
        None,
        &mut PrimaryEvidenceCorrectionRun::default(),
    )
}

#[allow(clippy::too_many_arguments)]
fn thread_low_k_rescue_evidence_with_model(
    config: &Config,
    graph: &UnitigGraph,
    k: usize,
    thread_gap_options: Option<ThreadGapOptions>,
    thread_gap_run: &mut ThreadGapRun,
    correction_model: Option<PrimaryEvidenceCorrectionModel<'_>>,
    correction_run: &mut PrimaryEvidenceCorrectionRun,
) -> Result<EvidenceHypergraph> {
    let placement_index = PlacementIndex::build(graph, k);
    let mut evidence = EvidenceHypergraph::default();
    evidence.capture_ambiguous_pair_links = config.component_flow && config.max_path_variants > 1;
    if let Some(right) = &config.right {
        if thread_gap_options.is_some() || correction_model.is_some() {
            thread_pairs_with_store_models(
                &config.left,
                right,
                config.revcomp_left,
                config.revcomp_right,
                &placement_index,
                graph,
                k,
                config.max_pair_bridge_hops,
                config.max_pair_bridge_bases,
                config.max_pair_fragment_bases,
                config.threads,
                &mut evidence,
                None,
                &mut 0,
                thread_gap_options,
                thread_gap_run,
                correction_model,
                correction_run,
            )?;
        } else {
            thread_pairs(
                &config.left,
                right,
                config.revcomp_left,
                config.revcomp_right,
                &placement_index,
                graph,
                k,
                config.max_pair_bridge_hops,
                config.max_pair_bridge_bases,
                config.max_pair_fragment_bases,
                config.threads,
                &mut evidence,
            )?;
        }
    } else {
        thread_single_path_models(
            &config.left,
            config.revcomp_left,
            &placement_index,
            graph,
            false,
            &mut evidence,
            thread_gap_options,
            thread_gap_run,
            correction_model,
            correction_run,
        )?;
    }
    for path in &config.long_reads {
        thread_single_path(path, false, &placement_index, graph, true, &mut evidence)?;
    }
    // Low-k inference consumes compact evidence, so its placement table can
    // be released before candidate generation and terminal completion.
    drop(placement_index);
    Ok(evidence)
}

fn build_adaptive_high_k(
    config: &Config,
    spectrum: Spectrum,
    k: usize,
) -> Result<AdaptiveHighKBuild> {
    let kmers = spectrum.entries.len();
    let graph_options = GraphOptions::default();
    let mut graph = BidirectedGraph::from_entries_with_threads(
        spectrum.entries,
        k,
        graph_options,
        config.threads,
    )?;
    graph.prune_inferred_weak_tips(graph_options, config.max_weak_tip_kmers, &HashSet::new());
    let unitig_graph = UnitigGraph::build(&graph)?;
    let unitigs = unitig_graph.store.len();
    let rescue = build_low_k_rescue(
        config,
        &unitig_graph,
        k,
        None,
        &mut ThreadGapRun::default(),
        None,
        &mut PrimaryEvidenceCorrectionRun::default(),
        RescueTerminalPolicy::All,
    )?;
    Ok(AdaptiveHighKBuild {
        inference: rescue.inference,
        kmers,
        unitigs,
        evidence_classes: rescue.evidence_classes,
    })
}

fn merge_low_k_transcripts(
    primary: &mut InferenceResult,
    transcripts: Vec<Transcript>,
    config: &Config,
) -> LowKRescueMergeStats {
    let mut stats = LowKRescueMergeStats::default();
    if transcripts.is_empty() {
        return stats;
    }
    // The primary and rescue arrays own every sequence until selection
    // finishes. Borrow their bytes and remember only which records to move.
    let mut keep = Vec::with_capacity(transcripts.len());
    let mut seen = primary
        .transcripts
        .iter()
        .map(|transcript| transcript.sequence.as_slice())
        .collect::<HashSet<_>>();
    for transcript in &transcripts {
        if !primary_candidate_passes(transcript, config)
            || transcript.unsupported_ambiguous_transitions != 0
            || !((config.multi_k_rescue_min_read_support > 0
                && transcript.read_support >= config.multi_k_rescue_min_read_support)
                || (config.multi_k_rescue_min_pair_support > 0
                    && transcript.pair_support >= config.multi_k_rescue_min_pair_support))
        {
            keep.push(false);
            continue;
        }
        stats.candidates += 1;
        keep.push(seen.insert(transcript.sequence.as_slice()));
    }
    drop(seen);
    for (mut transcript, accept) in transcripts.into_iter().zip(keep) {
        if !accept {
            continue;
        }
        // Unitig identifiers belong to the already-released low-k graph and
        // must never be interpreted against the primary graph/GFA.
        transcript.path = Vec::new();
        primary.transcripts.push(transcript);
        stats.accepted += 1;
    }
    stats.exact_duplicates = stats.candidates - stats.accepted;
    stats
}

fn partition_low_k_boundary_candidates(
    transcripts: Vec<Transcript>,
    min_pair_support: u32,
) -> (Vec<Transcript>, Vec<Transcript>) {
    if min_pair_support == 0 {
        return (Vec::new(), transcripts);
    }
    transcripts
        .into_iter()
        .partition(|transcript| transcript.pair_support >= min_pair_support)
}

#[derive(Debug)]
struct KmerBloom {
    words: Vec<u64>,
    bit_mask: usize,
    k: usize,
}

impl KmerBloom {
    fn from_transcripts(transcripts: &[Transcript], config: &Config, k: usize) -> Self {
        let expected = transcripts
            .iter()
            .filter(|transcript| primary_candidate_passes(transcript, config))
            .map(|transcript| {
                transcript
                    .sequence
                    .len()
                    .saturating_sub(k)
                    .saturating_add(1)
            })
            .sum::<usize>()
            .max(64);
        let bit_count = expected.saturating_mul(12).next_power_of_two().max(1024);
        let mut bloom = Self {
            words: vec![0_u64; bit_count.div_ceil(64)],
            bit_mask: bit_count - 1,
            k,
        };
        for transcript in transcripts
            .iter()
            .filter(|transcript| primary_candidate_passes(transcript, config))
        {
            bloom.insert_sequence(&transcript.sequence);
        }
        bloom
    }

    fn insert_sequence(&mut self, sequence: &[u8]) {
        for_each_canonical_kmer(sequence, self.k, |_, canonical| {
            let (first, step) = bloom_hashes(canonical.bits);
            for round in 0..3_u64 {
                let bit = first.wrapping_add(round.wrapping_mul(step)) as usize & self.bit_mask;
                self.words[bit / 64] |= 1_u64 << (bit % 64);
            }
        });
    }

    fn contains(&self, bits: u128) -> bool {
        let (first, step) = bloom_hashes(bits);
        (0..3_u64).all(|round| {
            let bit = first.wrapping_add(round.wrapping_mul(step)) as usize & self.bit_mask;
            self.words[bit / 64] & (1_u64 << (bit % 64)) != 0
        })
    }
}

fn bloom_hashes(bits: u128) -> (u64, u64) {
    let folded = bits as u64 ^ mix_u64((bits >> 64) as u64);
    let first = mix_u64(folded);
    let step = mix_u64(folded ^ 0x9e37_79b9_7f4a_7c15) | 1;
    (first, step)
}

fn mix_u64(mut value: u64) -> u64 {
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

#[derive(Debug)]
struct PrimaryTerminalIndex {
    oriented: Vec<Vec<u8>>,
    prefixes: HashMap<u64, Vec<usize>>,
    suffixes: HashMap<u64, Vec<usize>>,
    anchor_length: usize,
}

impl PrimaryTerminalIndex {
    fn build(transcripts: &[Transcript], config: &Config) -> Self {
        let anchor_length = 31;
        let mut oriented = Vec::<Vec<u8>>::new();
        for transcript in transcripts
            .iter()
            .filter(|transcript| primary_candidate_passes(transcript, config))
        {
            if transcript.sequence.len() < 101 {
                continue;
            }
            oriented.push(transcript.sequence.clone());
            oriented.push(reverse_complement_sequence(&transcript.sequence));
        }
        let mut prefixes = HashMap::<u64, Vec<usize>>::new();
        let mut suffixes = HashMap::<u64, Vec<usize>>::new();
        for (index, sequence) in oriented.iter().enumerate() {
            prefixes
                .entry(hash_overlap_anchor(&sequence[..anchor_length]))
                .or_default()
                .push(index);
            suffixes
                .entry(hash_overlap_anchor(
                    &sequence[sequence.len() - anchor_length..],
                ))
                .or_default()
                .push(index);
        }
        Self {
            oriented,
            prefixes,
            suffixes,
            anchor_length,
        }
    }

    fn is_terminal_swap(&self, sequence: &[u8]) -> bool {
        if sequence.len() < 101 {
            return false;
        }
        for oriented in [sequence.to_vec(), reverse_complement_sequence(sequence)] {
            let prefix_hash = hash_overlap_anchor(&oriented[..self.anchor_length]);
            if self
                .prefixes
                .get(&prefix_hash)
                .is_some_and(|matches| self.same_end_passes(&oriented, matches, true))
            {
                return true;
            }
            let suffix_hash = hash_overlap_anchor(&oriented[oriented.len() - self.anchor_length..]);
            if self
                .suffixes
                .get(&suffix_hash)
                .is_some_and(|matches| self.same_end_passes(&oriented, matches, false))
            {
                return true;
            }
        }
        false
    }

    fn same_end_passes(&self, auxiliary: &[u8], matches: &[usize], prefix: bool) -> bool {
        if matches.len() > 64 {
            return false;
        }
        matches.iter().any(|&index| {
            let primary = &self.oriented[index];
            let overlap = if prefix {
                common_prefix_length(auxiliary, primary)
            } else {
                common_suffix_length(auxiliary, primary)
            };
            terminal_swap_passes(auxiliary.len(), primary.len(), overlap)
        })
    }
}

fn common_prefix_length(left: &[u8], right: &[u8]) -> usize {
    left.iter()
        .zip(right)
        .take_while(|(left, right)| left == right)
        .count()
}

fn common_suffix_length(left: &[u8], right: &[u8]) -> usize {
    left.iter()
        .rev()
        .zip(right.iter().rev())
        .take_while(|(left, right)| left == right)
        .count()
}

fn terminal_swap_passes(auxiliary_len: usize, primary_len: usize, overlap: usize) -> bool {
    let auxiliary_novel = auxiliary_len.saturating_sub(overlap);
    let primary_novel = primary_len.saturating_sub(overlap);
    overlap >= 100
        && (1..=40).contains(&auxiliary_novel)
        && (1..=100).contains(&primary_novel)
        && overlap.saturating_mul(10) >= auxiliary_len.saturating_mul(8)
        && overlap.saturating_mul(10) >= primary_len.saturating_mul(7)
}

fn adaptive_pair_bridge_passes(
    primary_windows: usize,
    represented_windows: usize,
    novel_contexts: usize,
    pair_support: u32,
    unsupported_transitions: usize,
    min_pair_support: u32,
) -> bool {
    primary_windows > 0
        && represented_windows.saturating_mul(100) >= primary_windows.saturating_mul(85)
        && novel_contexts >= 50
        && pair_support >= min_pair_support
        && unsupported_transitions <= 1
}

fn merge_adaptive_high_k(
    primary: &mut InferenceResult,
    build: AdaptiveHighKBuild,
    config: &Config,
) -> AdaptiveHighKMergeStats {
    let primary_surface = KmerBloom::from_transcripts(&primary.transcripts, config, config.k);
    let primary_context =
        KmerBloom::from_transcripts(&primary.transcripts, config, config.adaptive_high_k);
    let terminals = PrimaryTerminalIndex::build(&primary.transcripts, config);
    let mut seen = primary
        .transcripts
        .iter()
        .filter(|transcript| primary_candidate_passes(transcript, config))
        .map(|transcript| transcript.sequence.clone())
        .collect::<HashSet<_>>();
    let mut stats = AdaptiveHighKMergeStats::default();
    for mut transcript in build.inference.transcripts {
        if !primary_candidate_passes(&transcript, config) {
            continue;
        }
        let mut primary_windows = 0_usize;
        let mut represented_windows = 0_usize;
        for_each_canonical_kmer(&transcript.sequence, config.k, |_, canonical| {
            primary_windows += 1;
            represented_windows += usize::from(primary_surface.contains(canonical.bits));
        });
        let mut novel_contexts = 0_usize;
        for_each_canonical_kmer(
            &transcript.sequence,
            config.adaptive_high_k,
            |_, canonical| {
                novel_contexts += usize::from(!primary_context.contains(canonical.bits));
            },
        );
        let pair_bridge = adaptive_pair_bridge_passes(
            primary_windows,
            represented_windows,
            novel_contexts,
            transcript.pair_support,
            transcript.unsupported_ambiguous_transitions,
            config.adaptive_high_k_min_pair_support,
        );
        let terminal_swap = transcript.tier == ConfidenceTier::High
            && transcript.unsupported_ambiguous_transitions == 0
            && terminals.is_terminal_swap(&transcript.sequence);
        if !pair_bridge && !terminal_swap {
            continue;
        }
        stats.candidates += 1;
        stats.pair_bridges += usize::from(pair_bridge);
        stats.terminal_swaps += usize::from(terminal_swap);
        transcript.path.clear();
        canonicalize_transcript(&mut transcript);
        if !seen.insert(transcript.sequence.clone()) {
            stats.exact_duplicates += 1;
            continue;
        }
        primary.transcripts.push(transcript);
        stats.accepted += 1;
    }
    stats
}

fn stitch_reciprocal_overlaps(
    inference: &mut InferenceResult,
    config: &Config,
    alternatives: &[StitchAlternative],
    extension: &TerminalExtensionResult,
    paired_bridges: bool,
) -> Result<OverlapStitchStats> {
    let min_overlap = config.overlap_stitch_min_overlap;
    let max_overlap = config.overlap_stitch_max_overlap;
    let min_novel = config.overlap_stitch_min_novel;
    // Canonical copies of one sequence must not compete with each other.
    // Reuse the reverse complement for overlap lookup and keep the original
    // path orientation in sync with the sequence chosen for output.
    let mut parents = Vec::new();
    let mut reverse = Vec::new();
    for (index, transcript) in inference.transcripts.iter_mut().enumerate() {
        if primary_candidate_passes(transcript, config) {
            reverse.push(canonicalize_with_reverse(transcript));
            parents.push(index);
        }
    }
    let mut seen = HashSet::with_capacity(parents.len());
    // A rescue path can contain a second copy of the old boundary.
    // Reserve those sequences so a repair does not turn one transcript
    // into two or manufacture an extra overlap competitor.
    seen.extend(extension.displaced.iter().map(Vec::as_slice));
    let blocked = seen.len();
    let mut duplicates = vec![false; inference.transcripts.len()];
    let mut originals = Vec::with_capacity(parents.len());
    let mut sequences = Vec::with_capacity(2 * parents.len());
    for (&index, rc) in parents.iter().zip(&reverse) {
        let seq = inference.transcripts[index].sequence.as_slice();
        if !seen.insert(seq) {
            duplicates[index] = true;
            continue;
        }
        if seq.len() >= min_overlap.saturating_add(min_novel) {
            originals.push(index);
            sequences.push(seq);
            sequences.push(rc.as_slice());
        }
    }
    let canonical_duplicates = parents.len() - (seen.len() - blocked);
    let ordinary_parents = originals.len();
    let mut alternate_ends = Vec::with_capacity(alternatives.len());
    for alt in alternatives {
        let Ok(slot) = originals[..ordinary_parents].binary_search(&alt.parent) else {
            continue;
        };
        // Keep the ordinary parent in the competition. Ignore a proposal
        // if regular paired extension has already moved either boundary.
        let index = slot * 2;
        if sequences[index].len() != alt.original_len
            || seen.contains(alt.sequence.as_slice())
            || seen.contains(alt.reverse.as_slice())
        {
            continue;
        }
        let flipped = !alt
            .sequence
            .starts_with(&sequences[index][..alt.original_len - alt.replaced]);
        alternate_ends.push(overlap::AlternateEnd {
            source: index + usize::from(flipped),
            replaced: alt.replaced,
        });
        originals.push(alt.parent);
        sequences.push(&alt.sequence);
        sequences.push(&alt.reverse);
    }
    let mut stitched = Vec::new();
    let parent = |i: usize| &inference.transcripts[originals[i / 2]];
    let strong = |t: &Transcript| {
        t.unsupported_ambiguous_transitions == 0
            && t.non_dominant_transitions == 0
            && t.read_support > 0
            && t.pair_support >= config.discovery_min_pair_support.max(4)
    };
    let mut matches = overlap::joins_from::<false>(
        &sequences,
        &alternate_ends,
        min_overlap,
        max_overlap,
        min_novel,
        |_| true,
        |i| strong(parent(i)),
    );
    matches
        .disputed
        .retain(|&(i, j, _)| strong(parent(i)) && strong(parent(j)));
    let mut short = overlap::Matches::default();
    let search_bridges = paired_bridges
        && config.right.is_some()
        && config.long_reads.is_empty()
        && !config.revcomp_left
        && config.k >= paired_bridge::MIN_OVERLAP
        && config.k <= min_novel / 2
        && min_overlap > paired_bridge::MIN_OVERLAP
        && config.paired_terminal_extension_rounds > 0
        && config.fragment_competitive_prune
        && config.discovery_min_pair_support > 0;
    if search_bridges {
        // Count every competing ordinary partner before checking parental
        // support. Do not extend edited alternatives or displace a longer
        // match, an ambiguous end or an unresolved terminal disagreement.
        let ordinary = &sequences[..2 * ordinary_parents];
        let eligible = |i: usize| !matches.blocked[i] && strong(parent(i));
        short = overlap::joins_from::<true>(
            ordinary,
            &[],
            paired_bridge::MIN_OVERLAP,
            max_overlap,
            min_novel,
            eligible,
            |_| false,
        );
        short.exact.retain(|&(_, _, n)| n < min_overlap);
        short.prefixes.retain(|&(_, _, n)| n < min_overlap);
        paired_bridge::retain_unique_repairs(ordinary, &mut short.disputed, min_overlap, eligible);
    }
    let supported = disputed::supported(
        &sequences,
        matches.disputed,
        matches.nested,
        short,
        extension.first_cycle.noisy_mate(),
        config,
    )?;
    let bridge_count = search_bridges.then_some(supported.bridges.len() + supported.repaired);
    matches.exact.extend(supported.bridges);
    for (i, j, overlap, clip) in matches
        .exact
        .into_iter()
        .map(|(i, j, n)| (i, j, n, 0))
        .chain(supported.disputed.into_iter().map(|(i, j, n)| (i, j, n, 1)))
    {
        let left = &inference.transcripts[originals[i / 2]];
        let right = &inference.transcripts[originals[j / 2]];
        // Count competing partners before applying support requirements.
        // Dropping a weak alternative must not make a branch look unique.
        if !stitch_supported(left, right, config) {
            continue;
        }
        let mut sequence = Vec::with_capacity(sequences[i].len() + sequences[j].len() - overlap);
        sequence.extend_from_slice(&sequences[i][..sequences[i].len() - clip]);
        sequence.extend_from_slice(&sequences[j][overlap..]);
        let rc = reverse_complement_sequence(&sequence);
        stitched.push(stitched_transcript(sequence.min(rc), left, right));
    }
    stitched.sort_by(|a, b| a.sequence.cmp(&b.sequence));
    stitched.dedup_by(|a, b| a.sequence == b.sequence);
    let candidates = stitched.len();
    stitched.retain(|t| !seen.contains(t.sequence.as_slice()));
    let accepted = stitched.len();
    let mut keep = duplicates.into_iter();
    inference.transcripts.retain(|_| !keep.next().unwrap());
    inference.transcripts.extend(stitched);
    Ok(OverlapStitchStats {
        paired_bridges: bridge_count,
        candidates,
        accepted,
        canonical_duplicates,
    })
}

struct StitchAlternative {
    parent: usize,
    original_len: usize,
    replaced: usize,
    sequence: Vec<u8>,
    reverse: Vec<u8>,
}

#[derive(Clone, Copy, Debug)]
struct TerminalInset {
    parent: usize,
    bases: usize,
}

// A mate-supported correction may change one base inside the terminal
// k-mer. Everything after it, plus at least k new bases, must also agree
// with the other parent when the overlap is checked.
fn alternate_tail(
    sequence: &[u8],
    counts: &[[u32; 4]],
    inset: usize,
    config: &Config,
) -> Option<(Vec<u8>, usize)> {
    let tail = consensus_sequence(
        counts,
        config.terminal_extension_min_support.max(2),
        config.terminal_extension_dominance.max(3.0),
        false,
    );
    let added = tail.len().checked_sub(inset)?;
    if added < config.k || added > sequence.len() / 4 {
        return None;
    }
    let start = sequence.len() - inset;
    let mut differences = sequence[start..]
        .iter()
        .zip(&tail)
        .enumerate()
        .filter(|(_, (old, new))| old != new);
    let (offset, _) = differences.next()?;
    let replaced = inset - offset;
    if differences.next().is_some() || added + replaced > config.overlap_stitch_min_overlap {
        return None;
    }
    let mut result = Vec::with_capacity(sequence.len() + added);
    result.extend_from_slice(&sequence[..start]);
    result.extend_from_slice(&tail);
    Some((result, replaced))
}

// Index the last base and the rest of the terminal k-mer separately.
// Both queries share one read scan. Votes from the same pair at different
// offsets must never be combined to reach the support threshold.
fn inset_parents(inference: &InferenceResult, config: &Config) -> Vec<TerminalInset> {
    let mut ids = Vec::new();
    if !config.reciprocal_overlap_stitch
        || config.overlap_stitch_min_overlap <= config.k
        || config.terminal_extension_max_bases <= config.k
    {
        return ids;
    }
    let deeper = (config.k - 1)
        .min(config.terminal_extension_max_bases - config.k)
        .min(config.overlap_stitch_min_overlap - config.k);
    for (parent, record) in inference.transcripts.iter().enumerate() {
        if record.non_dominant_transitions != 0
            || record.unsupported_ambiguous_transitions != 0
            || record.pair_support < config.discovery_min_pair_support.max(2)
            || record.sequence.len() < config.k * 4
            || record.sequence.len()
                < config
                    .overlap_stitch_min_overlap
                    .saturating_add(config.overlap_stitch_min_novel)
            || !primary_candidate_passes(record, config)
        {
            continue;
        }
        ids.push(TerminalInset { parent, bases: 1 });
        if deeper > 1 {
            ids.push(TerminalInset {
                parent,
                bases: deeper,
            });
        }
    }
    ids
}

fn paired_stitch_alternatives(
    inference: &InferenceResult,
    ids: Vec<TerminalInset>,
    votes: Vec<EndConsensus>,
    config: &Config,
) -> Vec<StitchAlternative> {
    let mut alternatives = Vec::new();
    let mut votes = votes.into_iter();
    for group in ids.chunk_by(|a, b| a.parent == b.parent) {
        let parent = group[0].parent;
        let seq = &inference.transcripts[parent].sequence;
        let mut ends: [Option<(Vec<u8>, usize)>; 2] = [None, None];
        for (inset, vote) in group.iter().zip(&mut votes) {
            for (side, mut counts) in [vote.suffix, vote.prefix].into_iter().enumerate() {
                if counts.len() < config.k + inset.bases {
                    continue;
                }
                let reverse;
                let oriented = if side == 1 {
                    for bases in &mut counts {
                        bases.reverse();
                    }
                    reverse = reverse_complement_sequence(seq);
                    &reverse
                } else {
                    seq
                };
                let Some((sequence, replaced)) =
                    alternate_tail(oriented, &counts, inset.bases, config)
                else {
                    continue;
                };
                let proposal = &mut ends[side];
                // At most two anchors per end. A disagreement in their
                // shared sequence rules out a unique correction.
                if let Some((previous, _)) = proposal {
                    if !sequence.starts_with(previous) && !previous.starts_with(&sequence) {
                        *proposal = None;
                    }
                } else {
                    *proposal = Some((sequence, replaced));
                }
            }
        }
        for (sequence, replaced) in ends.into_iter().flatten() {
            let reverse = reverse_complement_sequence(&sequence);
            alternatives.push(StitchAlternative {
                parent,
                original_len: seq.len(),
                replaced,
                sequence,
                reverse,
            });
        }
    }
    alternatives
}

fn stitch_supported(left: &Transcript, right: &Transcript, config: &Config) -> bool {
    if left.unsupported_ambiguous_transitions != 0 || right.unsupported_ambiguous_transitions != 0 {
        return false;
    }
    if config.right.is_none() || config.discovery_min_pair_support == 0 {
        return true;
    }
    // Parent support is a conservative eligibility test. It does not
    // establish that a single fragment spans the entire overlap.
    let supported = |t: &Transcript| {
        t.pair_support > 0
            || t.long_support > 0
            || (config.discovery_min_read_support > 0
                && t.read_support >= config.discovery_min_read_support)
    };
    supported(left)
        && supported(right)
        && left.pair_support.max(right.pair_support) >= config.discovery_min_pair_support
}

fn stitched_transcript(sequence: Vec<u8>, left: &Transcript, right: &Transcript) -> Transcript {
    let tier = if left.tier == ConfidenceTier::High && right.tier == ConfidenceTier::High {
        ConfidenceTier::High
    } else {
        ConfidenceTier::Discovery
    };
    Transcript {
        path: Vec::new(),
        sequence,
        tier,
        confidence: left.confidence.min(right.confidence),
        read_support: left.read_support.max(right.read_support),
        pair_support: left.pair_support.max(right.pair_support),
        long_support: left.long_support.max(right.long_support),
        ambiguous_transitions: left
            .ambiguous_transitions
            .saturating_add(right.ambiguous_transitions),
        min_ambiguous_transition_support: match (
            left.min_ambiguous_transition_support,
            right.min_ambiguous_transition_support,
        ) {
            (0, value) | (value, 0) => value,
            (left, right) => left.min(right),
        },
        non_dominant_transitions: left
            .non_dominant_transitions
            .saturating_add(right.non_dominant_transitions),
        unsupported_ambiguous_transitions: left
            .unsupported_ambiguous_transitions
            .saturating_add(right.unsupported_ambiguous_transitions),
        abundance: left.abundance.max(right.abundance),
    }
}

fn apply_active_region_patches(
    inference: &mut InferenceResult,
    patches: &[ActiveRegionPatch],
) -> ActiveRegionApplyStats {
    let by_terminal = patches
        .iter()
        .map(|patch| (patch.unitig, patch))
        .collect::<HashMap<_, _>>();
    let mut used = HashSet::new();
    let mut stats = ActiveRegionApplyStats::default();
    for transcript in &mut inference.transcripts {
        let (Some(&first), Some(&last)) = (transcript.path.first(), transcript.path.last()) else {
            continue;
        };
        let prefix_patch = by_terminal.get(&first.reverse()).copied();
        let suffix_patch = by_terminal.get(&last).copied();
        if prefix_patch.is_none() && suffix_patch.is_none() {
            continue;
        }

        let prefix = prefix_patch
            .map(|patch| reverse_complement_sequence(&patch.extension))
            .unwrap_or_default();
        let suffix = suffix_patch
            .map(|patch| patch.extension.as_slice())
            .unwrap_or_default();
        let added = prefix.len().saturating_add(suffix.len());
        if added == 0 {
            continue;
        }
        let mut sequence = Vec::with_capacity(transcript.sequence.len().saturating_add(added));
        sequence.extend_from_slice(&prefix);
        sequence.extend_from_slice(&transcript.sequence);
        sequence.extend_from_slice(suffix);
        transcript.sequence = sequence;
        transcript.confidence = (transcript.confidence + 0.04).min(1.0);
        for patch in [prefix_patch, suffix_patch].into_iter().flatten() {
            transcript.pair_support = transcript
                .pair_support
                .max(u32::try_from(patch.pair_support).unwrap_or(u32::MAX));
            used.insert(patch.unitig);
        }
        stats.records += 1;
        stats.bases = stats.bases.saturating_add(added);
    }
    stats.patches = used.len();
    stats
}

fn canonicalize_transcript(transcript: &mut Transcript) {
    canonicalize_with_reverse(transcript);
}

fn canonicalize_with_reverse(transcript: &mut Transcript) -> Vec<u8> {
    let mut reverse = reverse_complement_sequence(&transcript.sequence);
    if reverse < transcript.sequence {
        std::mem::swap(&mut transcript.sequence, &mut reverse);
        transcript.path.reverse();
        for unitig in &mut transcript.path {
            *unitig = unitig.reverse();
        }
    }
    reverse
}

fn hash_overlap_anchor(sequence: &[u8]) -> u64 {
    sequence.iter().fold(0xcbf2_9ce4_8422_2325, |hash, &base| {
        (hash ^ base as u64).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

fn propose_primary_kmers_from_low_unitigs(
    primary: &ExactKmerSet,
    low_unitigs: &PackedUnitigStore,
    ids: std::ops::Range<usize>,
    config: &Config,
) -> (Vec<KmerCount>, usize) {
    let primary_k = primary.k();
    let mut proposals = Vec::<KmerCount>::new();
    let mut gap_runs = 0_usize;
    let count = config.min_count.max(1);
    let mut gap = Vec::new();
    for id in ids {
        let unitig = &low_unitigs.unitigs[id];
        if unitig.mean_coverage < config.accumulated_min_unitig_coverage
            || unitig.len < primary_k + 2
        {
            continue;
        }
        let sequence = low_unitigs.sequence(id, true);
        // Keep only the current run of absent keys between two exact
        // hits. A prefix, suffix or overlong run cannot contribute.
        gap.clear();
        let mut anchored = false;
        for_each_canonical_kmer(&sequence, primary_k, |_, canonical| {
            if primary.contains(canonical.bits) {
                if !gap.is_empty() {
                    gap_runs += 1;
                    let quality = unitig.mean_quality.round().clamp(0.0, 60.0) as u64;
                    proposals.extend(gap.drain(..).map(|bits| KmerCount {
                        bits,
                        count,
                        quality_sum: quality.saturating_mul(count as u64),
                        anchor_count: 1,
                    }));
                }
                anchored = true;
            } else if anchored {
                if gap.len() == config.accumulated_max_novel_run {
                    gap.clear();
                    anchored = false;
                } else {
                    gap.push(canonical.bits);
                }
            }
        });
    }
    (proposals, gap_runs)
}

#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash)]
enum EndSide {
    Prefix,
    Suffix,
}

#[derive(Debug, Clone, Copy)]
struct IndexedEnd {
    transcript: usize,
    side: EndSide,
    forward: bool,
    outward: bool,
}

#[derive(Clone, Copy)]
enum TerminalKeyView<'a> {
    PairedRead(&'a [ReadExtensions]),
    Canonical,
}

#[derive(Debug, Default)]
struct TerminalEndIndex {
    // Query IDs following the original records refer to these parents.
    inset: Vec<TerminalInset>,
    keys: TerminalEndKeys,
    offsets: Vec<usize>,
    present: Vec<u8>,
    ends: Vec<IndexedEnd>,
    slots: Vec<u32>,
    mask: usize,
}

#[derive(Debug)]
enum TerminalEndKeys {
    Narrow(Vec<u64>),
    Wide(Vec<u128>),
}

impl Default for TerminalEndKeys {
    fn default() -> Self {
        Self::Wide(Vec::new())
    }
}

impl TerminalEndKeys {
    fn len(&self) -> usize {
        match self {
            Self::Narrow(keys) => keys.len(),
            Self::Wide(keys) => keys.len(),
        }
    }

    fn push(&mut self, key: u128) {
        match self {
            Self::Narrow(keys) => keys.push(u64::try_from(key).unwrap()),
            Self::Wide(keys) => keys.push(key),
        }
    }

    fn bits(&self, index: usize) -> u128 {
        match self {
            Self::Narrow(keys) => keys[index] as u128,
            Self::Wide(keys) => keys[index],
        }
    }
}

fn terminal_query_sequence<'a>(
    inference: &'a InferenceResult,
    inset: &[TerminalInset],
    index: usize,
) -> &'a [u8] {
    let records = &inference.transcripts;
    if index < records.len() {
        return &records[index].sequence;
    }
    let query = inset[index - records.len()];
    let seq = &records[query.parent].sequence;
    &seq[query.bases..seq.len() - query.bases]
}

impl TerminalEndIndex {
    fn build_paired(
        inference: &InferenceResult,
        k: usize,
        inset: Vec<TerminalInset>,
        ends: &[ReadExtensions],
    ) -> Self {
        Self::build_for_keys(inference, k, None, TerminalKeyView::PairedRead(ends), inset)
    }

    fn build_selected(inference: &InferenceResult, k: usize, selected: Option<&[bool]>) -> Self {
        Self::build_for_keys(
            inference,
            k,
            selected,
            TerminalKeyView::Canonical,
            Vec::new(),
        )
    }

    fn build_for_keys(
        inference: &InferenceResult,
        k: usize,
        selected: Option<&[bool]>,
        view: TerminalKeyView<'_>,
        inset: Vec<TerminalInset>,
    ) -> Self {
        let targets = match selected {
            Some(mask) => {
                assert_eq!(mask.len(), inference.transcripts.len());
                mask.iter().filter(|&&keep| keep).count()
            }
            None => inference.transcripts.len(),
        };
        // Account for the extra singleton keys before allocating the sort
        // buffer. A single push beyond its original capacity would double it.
        let singleton = |transcript: usize| {
            let TerminalKeyView::PairedRead(ends) = view else {
                return None;
            };
            let index = transcript.checked_sub(inference.transcripts.len())?;
            let query = inset[index];
            if query.bases != 1 {
                return None;
            }
            ends.get(query.parent)
        };
        let extra = (0..inset.len())
            .filter_map(|i| singleton(inference.transcripts.len() + i))
            .map(|e| usize::from(e.prefix_singleton) + usize::from(e.suffix_singleton))
            .sum::<usize>();
        let mut raw = Vec::<(u128, IndexedEnd)>::with_capacity((targets + inset.len()) * 2 + extra);
        for transcript in 0..inference.transcripts.len() + inset.len() {
            let seq = terminal_query_sequence(inference, &inset, transcript);
            if selected.is_some_and(|mask| !mask[transcript]) || seq.len() < k {
                continue;
            }
            for (side, sequence) in [
                (EndSide::Prefix, &seq[..k]),
                (EndSide::Suffix, &seq[seq.len() - k..]),
            ] {
                let bits = mintx_kmer::encode_kmer(sequence).unwrap();
                let (key, forward) = match view {
                    TerminalKeyView::Canonical => {
                        let canonical = mintx_kmer::canonical_bits(bits, k);
                        (canonical.bits, canonical.forward)
                    }
                    TerminalKeyView::PairedRead(_) if side == EndSide::Suffix => {
                        (mintx_kmer::reverse_complement_bits(bits, k), false)
                    }
                    TerminalKeyView::PairedRead(_) => (bits, true),
                };
                let hit = IndexedEnd {
                    transcript,
                    side,
                    forward,
                    outward: false,
                };
                raw.push((key, hit));
                // Add the opposite orientation only for a one-base inset
                // at a singleton end. This uses the existing read pass.
                if singleton(transcript).is_some_and(|ends| match side {
                    EndSide::Prefix => ends.prefix_singleton,
                    EndSide::Suffix => ends.suffix_singleton,
                }) {
                    raw.push((
                        mintx_kmer::reverse_complement_bits(key, k),
                        IndexedEnd {
                            outward: true,
                            ..hit
                        },
                    ));
                }
            }
        }
        raw.sort_unstable_by_key(|value| value.0);
        let mut index = Self {
            inset,
            keys: if k <= 32 {
                TerminalEndKeys::Narrow(Vec::new())
            } else {
                TerminalEndKeys::Wide(Vec::new())
            },
            ..Self::default()
        };
        let mut offset = 0;
        while offset < raw.len() {
            let key = raw[offset].0;
            let start = index.ends.len();
            while offset < raw.len() && raw[offset].0 == key {
                index.ends.push(raw[offset].1);
                offset += 1;
            }
            index.keys.push(key);
            index.offsets.push(start);
        }
        index.offsets.push(index.ends.len());
        assert!(index.keys.len() < u32::MAX as usize);
        let mut capacity = 8_usize;
        while capacity.saturating_mul(7) / 10 < index.keys.len() {
            capacity = capacity
                .checked_mul(2)
                .expect("terminal index is too large");
        }
        index.slots.resize(capacity, 0);
        index.present.resize(capacity, 0);
        index.mask = capacity - 1;
        for key_index in 0..index.keys.len() {
            let hash = hash_terminal_bits(index.keys.bits(key_index));
            index.present[hash & index.mask] |= terminal_filter_bit(hash);
            let mut slot = hash & index.mask;
            while index.slots[slot] != 0 {
                slot = (slot + 1) & index.mask;
            }
            index.slots[slot] = u32::try_from(key_index + 1).unwrap();
        }
        index
    }

    // A path may have acquired its last base from one read even though
    // another read-supported path already ends in the same k-mer. Moving
    // just one copy can invalidate a reciprocal overlap of the group.
    fn shared_read_end(&self, inference: &InferenceResult, hit: IndexedEnd, k: usize) -> bool {
        let parent = self.inset[hit.transcript - inference.transcripts.len()].parent;
        let seq = &inference.transcripts[parent].sequence;
        let key = match hit.side {
            EndSide::Prefix => mintx_kmer::encode_kmer(&seq[..k]).unwrap(),
            EndSide::Suffix => mintx_kmer::reverse_complement_bits(
                mintx_kmer::encode_kmer(&seq[seq.len() - k..]).unwrap(),
                k,
            ),
        };
        self.get(key).iter().any(|other| {
            other.transcript != parent
                && inference
                    .transcripts
                    .get(other.transcript)
                    .is_some_and(|t| t.read_support > 0)
        })
    }

    fn get(&self, key: u128) -> &[IndexedEnd] {
        match &self.keys {
            TerminalEndKeys::Narrow(keys) => {
                let Ok(key) = u64::try_from(key) else {
                    return &[];
                };
                self.get_with_keys(keys, key)
            }
            TerminalEndKeys::Wide(keys) => self.get_with_keys(keys, key),
        }
    }

    fn get_with_keys<Key: Copy + Into<u128> + PartialEq>(
        &self,
        keys: &[Key],
        key: Key,
    ) -> &[IndexedEnd] {
        let hash = hash_terminal_bits(key.into());
        let mut slot = hash & self.mask;
        // Most read windows miss. Only probe the key table if some key
        // has this home slot and the same three high bits of the hash.
        if self.present[slot] & terminal_filter_bit(hash) == 0 {
            return &[];
        }
        loop {
            let encoded = self.slots[slot];
            if encoded == 0 {
                return &[];
            }
            let index = encoded as usize - 1;
            if keys[index] == key {
                return &self.ends[self.offsets[index]..self.offsets[index + 1]];
            }
            slot = (slot + 1) & self.mask;
        }
    }
}

fn terminal_filter_bit(hash: usize) -> u8 {
    1 << (hash >> (usize::BITS - 3))
}

fn hash_terminal_bits(bits: u128) -> usize {
    let mut value = bits as u64 ^ (bits >> 64) as u64;
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^= value >> 31;
    value as usize
}

#[derive(Debug, Default, Clone)]
struct EndConsensus {
    prefix_stops: u8,
    suffix_stops: u8,
    prefix: Vec<[u32; 4]>,
    suffix: Vec<[u32; 4]>,
}

fn extend_transcript_terminals(
    inference: &mut InferenceResult,
    config: &Config,
    iterations: usize,
    min_support: u32,
    min_dominance: f64,
    max_extension: usize,
) -> Result<TerminalExtensionResult> {
    extend_transcript_terminals_selected(
        inference,
        config,
        iterations,
        min_support,
        min_dominance,
        max_extension,
        None,
    )
}

fn extend_transcript_terminals_selected(
    inference: &mut InferenceResult,
    config: &Config,
    iterations: usize,
    min_support: u32,
    min_dominance: f64,
    max_extension: usize,
    selected: Option<&[bool]>,
) -> Result<TerminalExtensionResult> {
    let mut stats = TerminalExtensionResult::default();
    if iterations == 0 {
        return Ok(stats);
    }
    stats
        .read_ends
        .resize(inference.transcripts.len(), ReadExtensions::default());
    for _ in 0..iterations {
        let end_index = TerminalEndIndex::build_selected(inference, config.k, selected);
        let mut consensus = vec![EndConsensus::default(); inference.transcripts.len()];
        collect_unpaired_terminal_round(
            inference,
            config,
            &end_index,
            max_extension,
            &mut consensus,
        )?;
        let mut changed = false;
        for (index, (transcript, evidence)) in inference
            .transcripts
            .iter_mut()
            .zip(consensus.into_iter())
            .enumerate()
        {
            if selected.is_some_and(|mask| !mask[index]) {
                continue;
            }
            let prefix = consensus_sequence(&evidence.prefix, min_support, min_dominance, true);
            let suffix = consensus_sequence(&evidence.suffix, min_support, min_dominance, false);
            if prefix.is_empty() && suffix.is_empty() {
                continue;
            }
            let added = prefix.len() + suffix.len();
            let mut sequence = Vec::with_capacity(transcript.sequence.len() + added);
            sequence.extend_from_slice(&prefix);
            sequence.extend_from_slice(&transcript.sequence);
            sequence.extend_from_slice(&suffix);
            transcript.sequence = sequence;
            transcript.confidence = (transcript.confidence + 0.02).min(1.0);
            stats.bases += added;
            let ends = &mut stats.read_ends[index];
            if !ends.extended {
                stats.records += 1;
                ends.extended = true;
            }
            let single = |counts: &[[u32; 4]], added: usize| {
                // A truncated extension or a stopped consensus is not a
                // singleton at the outermost observed position.
                counts.len() == added
                    && added < max_extension
                    && counts[added - 1]
                        .iter()
                        .copied()
                        .map(u64::from)
                        .sum::<u64>()
                        == 1
            };
            if !prefix.is_empty() {
                ends.prefix_singleton = single(&evidence.prefix, prefix.len());
            }
            if !suffix.is_empty() {
                ends.suffix_singleton = single(&evidence.suffix, suffix.len());
            }
            changed = true;
        }
        if !changed {
            break;
        }
    }
    Ok(stats)
}

// The original allele must occur only as the very last base of one read.
// At least two other pairs have to agree from the proposed correction
// through a full k-mer beyond it. Only the one-base inset is used here.
fn confirmed_overhang(
    original: u8,
    counts: &[[u32; 4]],
    stops: u8,
    config: &Config,
) -> Option<Vec<u8>> {
    let k = config.k;
    let old = mintx_kmer::encode_base(original)? as usize;
    if counts.len() <= k || counts[0][old] != 1 || stops & (1 << old) == 0 {
        return None;
    }
    // Reject identical overhang lengths. The number of contributing pairs
    // never increases with distance from the anchor.
    let depth = |row: &[u32; 4]| row.iter().copied().map(u64::from).sum::<u64>();
    if depth(counts.last()?) >= depth(&counts[k]) {
        return None;
    }
    let mut tail = Vec::with_capacity(k + 1);
    for (offset, mut row) in counts[..=k].iter().copied().enumerate() {
        if offset == 0 {
            row[old] = 0;
        }
        let mut alleles = row.iter().enumerate().filter(|(_, n)| **n > 0);
        let (base, &votes) = alleles.next()?;
        if alleles.next().is_some()
            || votes < config.terminal_extension_min_support.max(2)
            || (offset == 0 && (votes as f64) < config.terminal_extension_dominance)
        {
            return None;
        }
        tail.push(mintx_kmer::decode_base(base as u8));
    }
    Some(tail)
}

fn repair_singleton_end(
    transcript: &Transcript,
    ends: ReadExtensions,
    direct: &EndConsensus,
    inset: &EndConsensus,
    witnesses: &mut [terminal_witness::Evidence; 2],
    noise: terminal_witness::FirstCycleNoise,
    config: &Config,
) -> Option<Vec<u8>> {
    // Inset nomination already requires a primary path without unsupported
    // or non-dominant transitions. Never rewrite graph sequence or override
    // an ordinary paired extension.
    if !direct.prefix.is_empty()
        || !direct.suffix.is_empty()
        || transcript.read_support == 0
        || transcript.pair_support < 4
        || transcript.long_support != 0
    {
        return None;
    }
    let seq = &transcript.sequence;
    let resolve = |single: bool,
                   base: u8,
                   counts: &[[u32; 4]],
                   stops,
                   evidence: &mut terminal_witness::Evidence| {
        if !single {
            return None;
        }
        let confirmed = confirmed_overhang(base, counts, stops, config);
        let extended = evidence.resolve(base, seq.len(), config, noise);
        match (confirmed, extended) {
            // A longer read may continue an existing repair only if it
            // reproduces the entire independently confirmed prefix.
            (Some(short), Some(long)) if long.starts_with(&short) => Some(long),
            (short, long) => short.or(long),
        }
    };
    let [left, right] = witnesses;
    let prefix = resolve(
        ends.prefix_singleton,
        seq[0],
        &inset.prefix,
        inset.prefix_stops,
        left,
    );
    let suffix = resolve(
        ends.suffix_singleton,
        seq[seq.len() - 1],
        &inset.suffix,
        inset.suffix_stops,
        right,
    );
    match (prefix, suffix) {
        (Some(mut tail), None) => {
            tail.reverse();
            tail.extend_from_slice(&seq[1..]);
            Some(tail)
        }
        (None, Some(tail)) => {
            let mut sequence = Vec::with_capacity(seq.len() + tail.len() - 1);
            sequence.extend_from_slice(&seq[..seq.len() - 1]);
            sequence.extend_from_slice(&tail);
            Some(sequence)
        }
        _ => None,
    }
}

fn extend_transcript_terminals_paired(
    inference: &mut InferenceResult,
    config: &Config,
    read_ends: &[ReadExtensions],
) -> Result<(TerminalExtensionResult, Vec<StitchAlternative>)> {
    let rounds = config.paired_terminal_extension_rounds;
    let min_support = config.terminal_extension_min_support;
    let min_dominance = config.terminal_extension_dominance;
    let max_extension = config.terminal_extension_max_bases;
    let min_mate_kmers = config.paired_terminal_extension_min_mate_kmers;
    let right_path = config
        .right
        .as_ref()
        .ok_or_else(|| anyhow::anyhow!("paired terminal extension requires mate-2 reads"))?;
    // A single round knows the total extension before materializing it.
    // Multiple rounds need only the original sequence and confidence to
    // undo a cumulative read-through. Paths and support never change here.
    let mut stats = TerminalExtensionResult::default();
    let mut parents = (rounds > 1).then(|| vec![None; inference.transcripts.len()]);
    let mut repairs = Vec::new();
    let mut alternatives = Vec::new();
    for round in 0..rounds {
        let original_count = inference.transcripts.len();
        let inset = if round == 0 {
            inset_parents(inference, config)
        } else {
            Vec::new()
        };
        let mut consensus = vec![EndConsensus::default(); original_count + inset.len()];
        let can_repair = !read_ends.is_empty()
            && config.long_reads.is_empty()
            && config.fragment_competitive_prune
            && config.discovery_min_pair_support > 0;
        let outward = if can_repair
            && !config.revcomp_left
            && config.k >= paired_bridge::MIN_OVERLAP
            && min_support == 1
        {
            read_ends
        } else {
            &[]
        };
        let end_index = TerminalEndIndex::build_paired(inference, config.k, inset, outward);
        let mut witnesses = collect_paired_terminal_round(
            inference,
            config,
            right_path,
            &end_index,
            max_extension,
            min_mate_kmers,
            &mut consensus,
        )?;
        if !end_index.inset.is_empty() {
            if can_repair {
                let noise = terminal_witness::FirstCycleNoise::estimate(
                    inference,
                    &end_index.inset,
                    &witnesses,
                    config.k,
                );
                stats.first_cycle = noise;
                for ((inset, votes), evidence) in end_index
                    .inset
                    .iter()
                    .zip(&consensus[original_count..])
                    .zip(&mut witnesses)
                {
                    if inset.bases != 1 {
                        continue;
                    }
                    let id = inset.parent;
                    if let Some(sequence) = repair_singleton_end(
                        &inference.transcripts[id],
                        read_ends[id],
                        &consensus[id],
                        votes,
                        evidence,
                        noise,
                        config,
                    ) {
                        repairs.push((id, sequence));
                    }
                }
            }
            alternatives = paired_stitch_alternatives(
                inference,
                end_index.inset,
                consensus.split_off(original_count),
                config,
            );
        }

        let mut changed = false;
        for (index, (transcript, evidence)) in inference
            .transcripts
            .iter_mut()
            .zip(consensus.into_iter())
            .enumerate()
        {
            let prefix = consensus_sequence(&evidence.prefix, min_support, min_dominance, true);
            let suffix = consensus_sequence(&evidence.suffix, min_support, min_dominance, false);
            if prefix.is_empty() && suffix.is_empty() {
                continue;
            }
            let added = prefix.len() + suffix.len();
            if parents.is_none()
                && !stats.accept_extension(transcript.sequence.len(), added, max_extension)
            {
                continue;
            }
            let mut sequence = Vec::with_capacity(transcript.sequence.len() + added);
            sequence.extend_from_slice(&prefix);
            sequence.extend_from_slice(&transcript.sequence);
            sequence.extend_from_slice(&suffix);
            let previous = std::mem::replace(&mut transcript.sequence, sequence);
            if let Some(parents) = &mut parents {
                parents[index].get_or_insert((previous, transcript.confidence));
            }
            transcript.confidence = (transcript.confidence + 0.03).min(1.0);
            changed = true;
        }
        if !changed {
            break;
        }
    }
    if let Some(parents) = parents {
        retain_bounded_paired_extensions(inference, parents, max_extension, &mut stats);
    }
    // A repair has no direct paired extension on either side. The
    // sequence therefore stays fixed through the ordinary rounds. Inset
    // nomination requires at least 4k original bases and a budget > k.
    // Longer repairs also check the relative bound before acceptance.
    for (id, sequence) in repairs {
        let parent = &mut inference.transcripts[id];
        let added = sequence.len() - parent.sequence.len();
        let old = std::mem::replace(&mut parent.sequence, sequence);
        let reverse = reverse_complement_sequence(&old);
        stats.displaced.push(old.min(reverse));
        stats.records += 1;
        stats.bases += added;
    }
    Ok((stats, alternatives))
}

impl TerminalExtensionResult {
    fn accept_extension(
        &mut self,
        parent_len: usize,
        added: usize,
        max_added_bases: usize,
    ) -> bool {
        let relative_cap =
            ((parent_len as f64) * PAIRED_TERMINAL_MAX_RELATIVE_EXTENSION).floor() as usize;
        if added > max_added_bases.min(relative_cap.max(1)) {
            self.preserved_parents += 1;
            return false;
        }
        self.records += 1;
        self.bases += added;
        true
    }
}

fn retain_bounded_paired_extensions(
    inference: &mut InferenceResult,
    parents: Vec<Option<(Vec<u8>, f64)>>,
    max_added_bases: usize,
    stats: &mut TerminalExtensionResult,
) {
    for (transcript, parent) in inference.transcripts.iter_mut().zip(parents) {
        let Some((sequence, confidence)) = parent else {
            continue;
        };
        let added = transcript.sequence.len() - sequence.len();
        if !stats.accept_extension(sequence.len(), added, max_added_bases) {
            transcript.sequence = sequence;
            transcript.confidence = confidence;
        }
    }
}

type TerminalObservation = (usize, EndSide, Vec<u8>);
type PairedObservation = (usize, EndSide, Vec<u8>, Option<terminal_witness::Proof>);

fn read_paired_terminal_records(
    left_path: &Path,
    right_path: &Path,
    mut visit: impl FnMut(Record, Record) -> Result<()>,
) -> Result<()> {
    let mut left_reader = Reader::from_path(left_path)?;
    let mut right_reader = Reader::from_path(right_path)?;
    let mut pair_index = 0_u64;
    loop {
        let (left, right) = match (left_reader.next_record()?, right_reader.next_record()?) {
            (None, None) => return Ok(()),
            (Some(left), Some(right)) => (left, right),
            _ => bail!("paired FASTQ files contain a different number of records"),
        };
        pair_index += 1;
        if normalized_pair_id(&left.id) != normalized_pair_id(&right.id) {
            bail!(
                "paired record IDs differ at pair {pair_index}: {} != {}",
                left.id,
                right.id
            );
        }
        visit(left, right)?;
    }
}

fn paired_terminal_pair_observations(
    mut left: Record,
    right: Record,
    inference: &InferenceResult,
    config: &Config,
    index: &TerminalEndIndex,
    max_extension: usize,
    min_mate_kmers: usize,
) -> Vec<PairedObservation> {
    if config.revcomp_left {
        left.reverse_complement_in_place();
    }
    let left_reverse = reverse_complement_sequence(&left.seq);
    let right_reverse = reverse_complement_sequence(&right.seq);
    let reads = [
        (left.seq.as_slice(), left_reverse.as_slice()),
        (right.seq.as_slice(), right_reverse.as_slice()),
    ];
    let mut observations = Vec::new();
    for (read, mate, source, quality) in [
        (
            reads[0],
            reads[1],
            terminal_witness::Mate::First,
            left.qual.as_deref(),
        ),
        (
            reads[1],
            reads[0],
            terminal_witness::Mate::Second,
            right.qual.as_deref(),
        ),
    ] {
        collect_paired_terminal_observations(
            read,
            mate,
            if config.revcomp_left {
                None
            } else {
                quality.map(|q| (source, q))
            },
            index,
            inference,
            config.k,
            max_extension,
            config.max_pair_fragment_bases,
            min_mate_kmers,
            &mut observations,
        );
    }
    observations
}

fn fold_terminal_observation(
    (transcript, side, overhang): TerminalObservation,
    consensus: &mut [EndConsensus],
) -> Vec<u8> {
    if let [base] = overhang.as_slice() {
        if let Some(code) = mintx_kmer::encode_base(*base) {
            let vote = &mut consensus[transcript];
            match side {
                EndSide::Prefix => vote.prefix_stops |= 1 << code,
                EndSide::Suffix => vote.suffix_stops |= 1 << code,
            }
        }
    }
    match side {
        EndSide::Prefix => add_consensus_bases(
            &mut consensus[transcript].prefix,
            overhang.iter().copied().rev(),
        ),
        EndSide::Suffix => {
            add_consensus_bases(&mut consensus[transcript].suffix, overhang.iter().copied())
        }
    }
    overhang
}

fn collect_paired_terminal_round(
    inference: &InferenceResult,
    config: &Config,
    right_path: &Path,
    index: &TerminalEndIndex,
    max_extension: usize,
    min_mate_kmers: usize,
    consensus: &mut [EndConsensus],
) -> Result<Vec<[terminal_witness::Evidence; 2]>> {
    let mut witnesses: Vec<[terminal_witness::Evidence; 2]> =
        vec![Default::default(); index.inset.len()];
    collect_observations_bounded(
        config.threads,
        |sink| {
            read_paired_terminal_records(&config.left, right_path, |left, right| {
                sink((left, right))
            })
        },
        |(left, right): &(Record, Record)| {
            left.seq
                .len()
                .saturating_add(right.seq.len())
                .saturating_mul(2)
                .saturating_add(left.id.len())
                .saturating_add(right.id.len())
        },
        |(left, right)| {
            paired_terminal_pair_observations(
                left,
                right,
                inference,
                config,
                index,
                max_extension,
                min_mate_kmers,
            )
        },
        |obs| obs.2.len(),
        |(id, side, tail, proof)| {
            let proof = match proof {
                Some(terminal_witness::Proof::Outward(hit)) => {
                    let inset = id - inference.transcripts.len();
                    witnesses[inset][usize::from(side == EndSide::Suffix)]
                        .observe_outward(hit, tail);
                    return;
                }
                Some(terminal_witness::Proof::Inward(placement)) => Some(placement),
                None => None,
            };
            let tail = fold_terminal_observation((id, side, tail), consensus);
            if let Some(inset) = id.checked_sub(inference.transcripts.len()) {
                if index.inset[inset].bases == 1 {
                    witnesses[inset][usize::from(side == EndSide::Suffix)]
                        .observe(proof, tail, side);
                }
            }
        },
    )?;
    Ok(witnesses)
}

fn collect_unpaired_terminal_round(
    inference: &InferenceResult,
    config: &Config,
    index: &TerminalEndIndex,
    max_extension: usize,
    consensus: &mut [EndConsensus],
) -> Result<()> {
    collect_terminal_observations_bounded(
        config.threads,
        |sink| {
            for source in std::iter::once(&config.left)
                .chain(config.right.iter())
                .chain(&config.long_reads)
            {
                let mut reader = Reader::from_path(source)?;
                while let Some(record) = reader.next_record()? {
                    sink(record.seq)?;
                }
            }
            Ok(())
        },
        Vec::len,
        |seq: Vec<u8>| terminal_read_observations(&seq, index, inference, config.k, max_extension),
        consensus,
    )
}

fn collect_terminal_observations_bounded<T: Send>(
    threads: usize,
    read: impl FnOnce(&mut dyn FnMut(T) -> Result<()>) -> Result<()> + Send,
    weight: impl Fn(&T) -> usize + Send,
    observe: impl Fn(T) -> Vec<TerminalObservation> + Copy + Send,
    consensus: &mut [EndConsensus],
) -> Result<()> {
    collect_observations_bounded(
        threads,
        read,
        weight,
        observe,
        |observation| observation.2.len(),
        |observation| {
            fold_terminal_observation(observation, consensus);
        },
    )
}

fn collect_observations_bounded<T: Send, U: Send>(
    threads: usize,
    read: impl FnOnce(&mut dyn FnMut(T) -> Result<()>) -> Result<()> + Send,
    weight: impl Fn(&T) -> usize + Send,
    observe: impl Fn(T) -> Vec<U> + Copy + Send,
    observation_size: impl Fn(&U) -> usize + Copy + Send,
    mut fold: impl FnMut(U) + Send,
) -> Result<()> {
    if threads <= 2 {
        return read(&mut |input| {
            for observation in observe(input) {
                fold(observation);
            }
            Ok(())
        });
    }

    const INPUTS_PER_BATCH: usize = 128;
    const INPUT_BATCH_BYTES: usize = 2 * 1024 * 1024;
    const OBSERVATIONS_PER_BATCH: usize = 512;
    const OUTPUT_BATCH_BYTES: usize = 512 * 1024;
    let worker_count = threads - 2;
    std::thread::scope(|scope| -> Result<()> {
        let (output, results) = std::sync::mpsc::sync_channel(worker_count);
        let mut inputs = Vec::with_capacity(worker_count);
        let mut workers = Vec::with_capacity(worker_count);
        for _ in 0..worker_count {
            let (sender, receiver) = std::sync::mpsc::sync_channel::<Vec<T>>(1);
            inputs.push(sender);
            let output = output.clone();
            workers.push(scope.spawn(move || -> Result<()> {
                let mut pending = Vec::new();
                let mut pending_bytes = 0_usize;
                for batch in receiver {
                    for input in batch {
                        for observation in observe(input) {
                            pending_bytes =
                                pending_bytes.saturating_add(observation_size(&observation));
                            pending.push(observation);
                            if pending.len() == OBSERVATIONS_PER_BATCH
                                || pending_bytes >= OUTPUT_BATCH_BYTES
                            {
                                output.send(std::mem::take(&mut pending)).map_err(|_| {
                                    anyhow::anyhow!("v2 terminal evidence result consumer stopped")
                                })?;
                                pending_bytes = 0;
                            }
                        }
                    }
                    if !pending.is_empty() {
                        output.send(std::mem::take(&mut pending)).map_err(|_| {
                            anyhow::anyhow!("v2 terminal evidence result consumer stopped")
                        })?;
                        pending_bytes = 0;
                    }
                }
                Ok(())
            }));
        }
        drop(output);
        let producer = scope.spawn(move || -> Result<()> {
            let mut target = 0;
            let mut bytes = 0_usize;
            let mut batch = Vec::with_capacity(INPUTS_PER_BATCH);
            read(&mut |input| {
                bytes = bytes.saturating_add(weight(&input));
                batch.push(input);
                if batch.len() == INPUTS_PER_BATCH || bytes >= INPUT_BATCH_BYTES {
                    inputs[target]
                        .send(std::mem::replace(
                            &mut batch,
                            Vec::with_capacity(INPUTS_PER_BATCH),
                        ))
                        .map_err(|_| anyhow::anyhow!("v2 terminal evidence worker stopped"))?;
                    target = (target + 1) % worker_count;
                    bytes = 0;
                }
                Ok(())
            })?;
            if !batch.is_empty() {
                inputs[target]
                    .send(batch)
                    .map_err(|_| anyhow::anyhow!("v2 terminal evidence worker stopped"))?;
            }
            Ok(())
        });
        // Read- or pair-local deduplication precedes the send; vote totals are integer
        // sums independent of the order in which workers finish their batches.
        for batch in results {
            for observation in batch {
                fold(observation);
            }
        }
        producer
            .join()
            .map_err(|_| anyhow::anyhow!("v2 terminal evidence reader panicked"))??;
        for worker in workers {
            worker
                .join()
                .map_err(|_| anyhow::anyhow!("v2 terminal evidence worker panicked"))??;
        }
        Ok(())
    })
}

#[allow(clippy::too_many_arguments)]
fn collect_paired_terminal_observations(
    (read, reverse_read): (&[u8], &[u8]),
    (mate, reverse_mate): (&[u8], &[u8]),
    quality: Option<(terminal_witness::Mate, &[u8])>,
    end_index: &TerminalEndIndex,
    inference: &InferenceResult,
    k: usize,
    max_extension: usize,
    max_fragment_bases: usize,
    min_mate_kmers: usize,
    observations: &mut Vec<PairedObservation>,
) {
    if read.len() < k || mate.len() < k {
        return;
    }
    let mask = mintx_kmer::bit_mask(k);
    let mut bits = 0_u128;
    let mut valid = 0_usize;
    for (end_position, &base) in read.iter().enumerate() {
        let Some(base) = mintx_kmer::encode_base(base) else {
            bits = 0;
            valid = 0;
            continue;
        };
        bits = ((bits << 2) | base as u128) & mask;
        valid += 1;
        if valid < k {
            continue;
        }
        let hits = end_index.get(bits);
        for hit in hits {
            if hit.outward {
                let Some((_, qual)) = quality else { continue };
                let end = end_position + 1;
                if hits.len() != 1 || read.len() - end > max_extension {
                    continue;
                }
                let Some(placement) = terminal_witness::overlapping_pair(
                    read,
                    (mate, reverse_mate),
                    qual,
                    end,
                    k,
                    max_fragment_bases,
                ) else {
                    continue;
                };
                if end_index.shared_read_end(inference, *hit, k)
                    || observations
                        .iter()
                        .any(|(id, s, _, _)| *id == hit.transcript && *s == hit.side)
                {
                    continue;
                }
                // Store bases from the disputed site outwards on either side.
                let tail = match hit.side {
                    EndSide::Prefix => read[end..]
                        .iter()
                        .map(|&b| mintx_kmer::decode_base(mintx_kmer::encode_base(b).unwrap() ^ 3))
                        .collect(),
                    EndSide::Suffix => read[end..].to_vec(),
                };
                observations.push((
                    hit.transcript,
                    hit.side,
                    tail,
                    Some(terminal_witness::Proof::Outward(placement)),
                ));
                continue;
            }
            // Prefixes use the forward read. Suffix keys were complemented
            // when indexed, so the same scan can also find reverse-read hits.
            let side = hit.side;
            let (extension_read, mate, position) = match side {
                EndSide::Prefix => (read, reverse_mate, end_position + 1 - k),
                EndSide::Suffix => (reverse_read, mate, read.len() - end_position - 1),
            };
            let transcript = terminal_query_sequence(inference, &end_index.inset, hit.transcript);
            let overhang = match side {
                EndSide::Suffix => {
                    let overlap = transcript.len().min(position + k).min(50);
                    if transcript[transcript.len() - overlap..]
                        != extension_read[position + k - overlap..position + k]
                    {
                        continue;
                    }
                    let end = extension_read.len().min(position + k + max_extension);
                    (end > position + k).then_some(&extension_read[position + k..end])
                }
                EndSide::Prefix => {
                    let overlap = transcript
                        .len()
                        .min(extension_read.len() - position)
                        .min(50);
                    if transcript[..overlap] != extension_read[position..position + overlap] {
                        continue;
                    }
                    let start = position.saturating_sub(max_extension);
                    (position > start).then_some(&extension_read[start..position])
                }
            };
            let Some(overhang) = overhang else {
                continue;
            };
            // Exact terminal agreement is much cheaper to establish than a
            // sampled mate search through the transcript.  Defer the mate
            // check until the read has supplied an actual extension.
            if !mate_maps_near_terminal(
                mate,
                transcript,
                side,
                k,
                max_fragment_bases,
                min_mate_kmers,
            ) {
                continue;
            }
            // A pair has one vote per inset end. Conflicting placements
            // within that pair supply no evidence for a changed base.
            if hit.transcript >= inference.transcripts.len() {
                if let Some(pos) = observations
                    .iter()
                    .position(|(id, s, _, _)| *id == hit.transcript && *s == side)
                {
                    // Inward evidence takes priority in either mate order.
                    let (_, _, previous, proof) = &mut observations[pos];
                    if matches!(proof, Some(terminal_witness::Proof::Outward(_))) {
                        observations.swap_remove(pos);
                    } else {
                        *proof = None;
                        if previous.as_slice() != overhang {
                            previous.clear();
                        }
                        continue;
                    }
                }
            }
            if !observations
                .iter()
                .any(|(transcript, observed_side, sequence, _)| {
                    *transcript == hit.transcript
                        && *observed_side == side
                        && sequence.as_slice() == overhang
                })
            {
                let proof = hit
                    .transcript
                    .checked_sub(inference.transcripts.len())
                    .filter(|&id| end_index.inset[id].bases == 1 && k >= paired_bridge::MIN_OVERLAP)
                    .and_then(|_| {
                        let (source, quality) = quality?;
                        terminal_witness::placement(
                            mate,
                            transcript,
                            side,
                            overhang,
                            (source, quality.get(..end_position + 1 - k)?),
                            k,
                            max_fragment_bases,
                        )
                    });
                observations.push((
                    hit.transcript,
                    side,
                    overhang.to_vec(),
                    proof.map(terminal_witness::Proof::Inward),
                ));
            }
        }
    }
}

fn mate_maps_near_terminal(
    mate: &[u8],
    transcript: &[u8],
    side: EndSide,
    k: usize,
    max_fragment_bases: usize,
    min_matches: usize,
) -> bool {
    if mate.len() < k || transcript.len() < k {
        return false;
    }
    let window_count = mate.len() - k + 1;
    let samples = window_count.min(8);
    // Only k-mer starts in the allowed terminal interval can supply a mate hit.
    let terminal = match side {
        EndSide::Prefix => {
            &transcript[..transcript.len().min(max_fragment_bases.saturating_add(k))]
        }
        EndSide::Suffix => {
            &transcript[transcript
                .len()
                .saturating_sub(k)
                .saturating_sub(max_fragment_bases)..]
        }
    };
    let mut matched = 0_usize;
    // samples <= window_count, so these offsets are already distinct.
    for index in 0..samples {
        if matched + (samples - index) < min_matches {
            return false;
        }
        let offset = index * (window_count - 1) / (samples - 1).max(1);
        let marker = &mate[offset..offset + k];
        // A fixed-width prefix lets the compiler reject most windows with
        // one word comparison. Matching prefixes still need an exact tail.
        let near_terminal = if k >= 8 {
            let (prefix, tail) = marker.split_at(8);
            terminal
                .windows(k)
                .any(|window| &window[..8] == prefix && &window[8..] == tail)
        } else {
            terminal.windows(k).any(|window| window == marker)
        };
        if near_terminal {
            matched += 1;
            if matched >= min_matches {
                return true;
            }
        }
    }
    false
}

fn terminal_read_observations(
    seq: &[u8],
    end_index: &TerminalEndIndex,
    inference: &InferenceResult,
    k: usize,
    max_extension: usize,
) -> Vec<TerminalObservation> {
    if seq.len() < k {
        return Vec::new();
    }
    let mut reverse = None;
    let mut observations = Vec::<(usize, EndSide, Vec<u8>)>::new();
    for_each_canonical_kmer(seq, k, |forward_position, key| {
        let hits = end_index.get(key.bits);
        if hits.is_empty() {
            return;
        }
        let palindrome = k % 2 == 0 && mintx_kmer::reverse_complement_bits(key.bits, k) == key.bits;
        let reverse_position = seq.len() - forward_position - k;
        for hit in hits {
            let same_strand = key.forward == hit.forward;
            for forward in [true, false] {
                if !palindrome && forward != same_strand {
                    continue;
                }
                let (oriented, position) = if forward {
                    (seq, forward_position)
                } else {
                    (
                        reverse
                            .get_or_insert_with(|| reverse_complement_sequence(seq))
                            .as_slice(),
                        reverse_position,
                    )
                };
                let transcript = &inference.transcripts[hit.transcript].sequence;
                let overhang = match hit.side {
                    EndSide::Suffix => {
                        let overlap = transcript.len().min(position + k).min(50);
                        if transcript[transcript.len() - overlap..]
                            != oriented[position + k - overlap..position + k]
                        {
                            continue;
                        }
                        let end = oriented.len().min(position + k + max_extension);
                        (end > position + k).then_some(&oriented[position + k..end])
                    }
                    EndSide::Prefix => {
                        let overlap = transcript.len().min(oriented.len() - position).min(50);
                        if transcript[..overlap] != oriented[position..position + overlap] {
                            continue;
                        }
                        let start = position.saturating_sub(max_extension);
                        (position > start).then_some(&oriented[start..position])
                    }
                };
                let Some(overhang) = overhang else {
                    continue;
                };
                if !observations.iter().any(|(transcript, side, sequence)| {
                    *transcript == hit.transcript
                        && *side == hit.side
                        && sequence.as_slice() == overhang
                }) {
                    observations.push((hit.transcript, hit.side, overhang.to_vec()));
                }
            }
        }
    });
    observations
}

fn add_consensus_bases(target: &mut Vec<[u32; 4]>, bases: impl Iterator<Item = u8>) {
    for (offset, base) in bases.enumerate() {
        let Some(code) = mintx_kmer::encode_base(base) else {
            break;
        };
        if target.len() == offset {
            target.push([0; 4]);
        }
        target[offset][code as usize] += 1;
    }
}

fn consensus_sequence(
    counts: &[[u32; 4]],
    min_support: u32,
    min_dominance: f64,
    reverse: bool,
) -> Vec<u8> {
    let mut sequence = Vec::new();
    for values in counts {
        let mut best = (0, values[0]);
        let mut second = 0;
        for (base, &votes) in values.iter().enumerate().skip(1) {
            if votes > best.1 {
                second = best.1;
                best = (base, votes);
            } else {
                second = second.max(votes);
            }
        }
        if best.1 < min_support || (second > 0 && best.1 as f64 / (second as f64) < min_dominance) {
            break;
        }
        sequence.push(mintx_kmer::decode_base(best.0 as u8));
    }
    if reverse {
        sequence.reverse();
    }
    sequence
}

struct CorrectionPass {
    retained_solid: Option<ExactKmerSet>,
    index_bytes: usize,
    spectrum: mintx_kmer::Spectrum,
    adaptive_high_spectrum: Option<mintx_kmer::Spectrum>,
    corrected_reads: u64,
    corrected_bases: u64,
    mercy_reads: u64,
    ingest_ms: u128,
    finish_ms: u128,
}

fn choose_effective_min_count(
    base_min_count: u32,
    adaptive_min_count: u32,
    enabled: bool,
    correction_rate_threshold: f64,
    corrected_reads: u64,
    input_records: u64,
) -> u32 {
    let correction_rate = corrected_reads as f64 / input_records.max(1) as f64;
    if enabled && correction_rate >= correction_rate_threshold {
        adaptive_min_count.max(base_min_count)
    } else {
        base_min_count
    }
}

// A full recount only needs the first pass for membership. Its spectrum
// retains the counters, while the keys live in compact, unordered arrays.
// Sparse recounts and uncorrected graphs need the original sorted entries.
struct InitialCounts {
    spectrum: Spectrum,
    keys: Option<CorrectionKeys>,
    retry_keys: Option<CorrectionKeys>,
}

impl InitialCounts {
    fn len(&self) -> usize {
        self.keys
            .as_ref()
            .map_or(self.spectrum.entries.len(), CorrectionKeys::len)
    }
}

fn finish_initial(
    counter: ExactBucketCounter,
    k: usize,
    keys_only: bool,
    retry_threshold: Option<u32>,
) -> Result<InitialCounts> {
    if !keys_only {
        return Ok(InitialCounts {
            spectrum: counter.finish()?,
            keys: None,
            retry_keys: None,
        });
    }
    // The same canonical key always maps to one bucket. Its count and
    // rescue evidence are final before choosing either membership set.
    let mut keys = CorrectionKeys::new(k);
    let mut retry_keys = retry_threshold.map(|_| CorrectionKeys::new(k));
    let totals = counter.finish_buckets(|entries| {
        keys.extend(entries.iter().map(|e| e.bits));
        if let (Some(threshold), Some(eligible)) = (retry_threshold, &mut retry_keys) {
            eligible.extend(
                entries
                    .iter()
                    .filter(|e| e.count >= threshold)
                    .map(|e| e.bits),
            );
        }
    })?;
    Ok(InitialCounts {
        spectrum: Spectrum {
            entries: vec![],
            observations: totals.observations,
            invalid_windows: totals.invalid_windows,
            temporary_bytes: totals.temporary_bytes,
        },
        keys: Some(keys),
        retry_keys,
    })
}

enum CorrectionKeys {
    Narrow(Vec<u64>),
    Wide(Vec<u128>),
}

fn correction_index(
    keys: Option<CorrectionKeys>,
    spectrum: &Spectrum,
    k: usize,
) -> Result<ExactKmerSet> {
    match keys {
        Some(keys) => keys.into_index(k),
        None => ExactKmerSet::from_spectrum(spectrum, k),
    }
}

impl CorrectionKeys {
    fn new(k: usize) -> Self {
        if k <= 32 {
            Self::Narrow(Vec::new())
        } else {
            Self::Wide(Vec::new())
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::Narrow(keys) => keys.len(),
            Self::Wide(keys) => keys.len(),
        }
    }

    fn extend(&mut self, entries: impl Iterator<Item = u128>) {
        match self {
            Self::Narrow(keys) => keys.extend(entries.map(|k| k as u64)),
            Self::Wide(keys) => keys.extend(entries),
        }
    }

    fn into_index(self, k: usize) -> Result<ExactKmerSet> {
        match self {
            Self::Narrow(keys) => ExactKmerSet::from_keys(keys.into_iter().map(u128::from), k),
            Self::Wide(keys) => ExactKmerSet::from_keys(keys.into_iter(), k),
        }
    }
}

fn run_correction_pass(
    config: &Config,
    solid: ExactKmerSet,
    min_count: u32,
    retain_solid: bool,
    buffer: Vec<KmerCount>,
) -> Result<CorrectionPass> {
    let solid = solid.with_substitution_filter();
    let mut counter = ExactBucketCounter::new(CountOptions {
        k: config.k,
        buckets: config.buckets,
        max_records_in_memory: config.max_bucket_records,
        min_count,
        rescue_min_count: config.corrected_min_count,
        rescue_min_mean_quality: config.correction_rescue_mean_quality,
        rescue_min_anchor_count: config.correction_rescue_min_anchor_count,
        work_dir: config.work_dir.clone(),
        keep_temps: config.keep_temps,
        threads: config.threads,
    })?;
    let mut adaptive_high_counter = if config.adaptive_high_k > 0 {
        Some(ExactBucketCounter::new(CountOptions {
            k: config.adaptive_high_k,
            buckets: config.buckets,
            max_records_in_memory: config.max_bucket_records,
            min_count,
            rescue_min_count: config.corrected_min_count,
            rescue_min_mean_quality: config.correction_rescue_mean_quality,
            rescue_min_anchor_count: 0,
            work_dir: config
                .work_dir
                .join(format!("adaptive-high-k-{}", config.adaptive_high_k)),
            keep_temps: config.keep_temps,
            threads: config.threads,
        })?)
    } else {
        None
    };
    let ingest_started = Instant::now();
    let mut paths = vec![(config.left.clone(), config.revcomp_left)];
    if let Some(right) = &config.right {
        paths.push((right.clone(), config.revcomp_right));
    }
    let correction_stats = correction::ingest_paths(
        &paths,
        config.threads,
        correction::CorrectionOptions {
            min_gain: config.correction_min_gain,
            min_solid_windows: config.correction_min_solid_windows,
            anchor_quality: config.correction_anchor_quality,
            max_weak_run: config.correction_max_weak_run,
        },
        &solid,
        &mut counter,
        config.sparse_correction_recount.then_some(&solid),
        adaptive_high_counter.as_mut(),
    )?;
    for path in &config.long_reads {
        if config.sparse_correction_recount {
            ingest_path_without_stats_excluding(path, false, &solid, &mut counter)?;
        } else {
            ingest_path_without_stats(path, false, &mut counter)?;
        }
        if let Some(high_counter) = adaptive_high_counter.as_mut() {
            ingest_path_without_stats(path, false, high_counter)?;
        }
    }
    let ingest_ms = ingest_started.elapsed().as_millis();
    let index_bytes = solid.memory_bytes();
    // Bucket merging no longer probes this model. Only later short-read
    // evidence and observed edges use the original correction keys.
    let retained_solid = retain_solid.then_some(solid);
    let finish_started = Instant::now();
    let spectrum = counter.finish_reusing(buffer)?;
    let adaptive_high_spectrum = adaptive_high_counter
        .map(ExactBucketCounter::finish)
        .transpose()?;
    let finish_ms = finish_started.elapsed().as_millis();
    Ok(CorrectionPass {
        retained_solid,
        index_bytes,
        spectrum,
        adaptive_high_spectrum,
        corrected_reads: correction_stats.corrected_reads,
        corrected_bases: correction_stats.corrected_bases,
        mercy_reads: correction_stats.anchored_reads,
        ingest_ms,
        finish_ms,
    })
}

/// Pass each batch to the two writers in the same order. With at least
/// three threads the reader can also decompress the next batch concurrently.
fn ingest_initial_dual_counters(
    config: &Config,
    primary: &mut ExactBucketCounter,
    low: &mut ExactBucketCounter,
) -> Result<(u64, u64, u64)> {
    use std::sync::mpsc;
    std::thread::scope(|scope| {
        let (sender, receiver) = mpsc::sync_channel::<Vec<Record>>(1);
        let worker = scope.spawn(move || -> Result<()> {
            for batch in receiver {
                for record in batch {
                    low.ingest(&record.seq, record.qual.as_deref())?;
                }
            }
            Ok(())
        });
        let dispatch = |batch: Vec<Record>| {
            for record in &batch {
                primary.ingest(&record.seq, record.qual.as_deref())?;
            }
            sender
                .send(batch)
                .map_err(|_| anyhow::anyhow!("v2 low-k count worker stopped"))
        };
        let read = if config.threads >= 3 {
            let (input, batches) = mpsc::sync_channel(1);
            let reader = scope.spawn(move || {
                read_initial_batches(config, |batch| {
                    input
                        .send(batch)
                        .map_err(|_| anyhow::anyhow!("v2 primary count worker stopped"))
                })
            });
            // An error drops the receiver before joining, releasing a
            // producer blocked on the bounded input queue.
            let consumed = batches.into_iter().try_for_each(dispatch);
            let totals = reader
                .join()
                .map_err(|_| anyhow::anyhow!("v2 count reader panicked"))?;
            consumed.and(totals)
        } else {
            read_initial_batches(config, dispatch)
        };
        drop(sender);
        // Prefer the original writer error to a downstream channel failure.
        worker
            .join()
            .map_err(|_| anyhow::anyhow!("v2 low-k count worker panicked"))??;
        read
    })
}

fn read_initial_batches(
    config: &Config,
    mut send: impl FnMut(Vec<Record>) -> Result<()>,
) -> Result<(u64, u64, u64)> {
    const BATCH_READS: usize = 256;
    const BATCH_BYTES: usize = 1024 * 1024;
    let (mut records, mut bases, mut quality_bases) = (0_u64, 0_u64, 0_u64);
    let mut batch = Vec::with_capacity(BATCH_READS);
    let mut bytes = 0_usize;
    let paths = std::iter::once((&config.left, config.revcomp_left)).chain(
        config
            .right
            .as_ref()
            .map(|path| (path, config.revcomp_right)),
    );
    for (path, reverse) in paths {
        let mut reader = Reader::from_path(path)?;
        while let Some(mut record) = reader.next_record()? {
            if reverse {
                record.reverse_complement_in_place();
            }
            let length = record.seq.len();
            records += 1;
            bases += length as u64;
            let quality_len = record.qual.as_ref().map_or(0, Vec::len);
            if record.qual.is_some() {
                quality_bases += length as u64;
            }

            bytes = bytes
                .saturating_add(length)
                .saturating_add(quality_len)
                .saturating_add(record.id.len());
            batch.push(record);
            if batch.len() == BATCH_READS || bytes >= BATCH_BYTES {
                send(std::mem::replace(
                    &mut batch,
                    Vec::with_capacity(BATCH_READS),
                ))?;
                bytes = 0;
            }
        }
    }
    if !batch.is_empty() {
        send(batch)?;
    }
    Ok((records, bases, quality_bases))
}

fn ingest_path(
    path: &Path,
    reverse: bool,
    counter: &mut ExactBucketCounter,
    mut accumulated_counter: Option<&mut ExactBucketCounter>,
    records: &mut u64,
    bases: &mut u64,
    quality_bases: &mut u64,
) -> Result<()> {
    let mut reader = Reader::from_path(path)?;
    while let Some(record) = reader.next_record()? {
        ingest_record(
            record,
            reverse,
            counter,
            accumulated_counter.as_deref_mut(),
            records,
            bases,
            quality_bases,
        )?;
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn ingest_record(
    mut record: Record,
    reverse: bool,
    counter: &mut ExactBucketCounter,
    accumulated_counter: Option<&mut ExactBucketCounter>,
    records: &mut u64,
    bases: &mut u64,
    quality_bases: &mut u64,
) -> Result<()> {
    if reverse {
        record.reverse_complement_in_place();
    }
    *records += 1;
    *bases += record.seq.len() as u64;
    if record.qual.is_some() {
        *quality_bases += record.seq.len() as u64;
    }
    counter.ingest(&record.seq, record.qual.as_deref())?;
    if let Some(counter) = accumulated_counter {
        counter.ingest(&record.seq, record.qual.as_deref())?;
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn ingest_paired_paths_with_store(
    left_path: &Path,
    right_path: &Path,
    reverse_left: bool,
    reverse_right: bool,
    counter: &mut ExactBucketCounter,
    mut accumulated_counter: Option<&mut ExactBucketCounter>,
    records: &mut u64,
    bases: &mut u64,
    quality_bases: &mut u64,
    builder: &mut StoreBuilder,
    store_observe_ns: &mut u128,
) -> Result<()> {
    let mut left_reader = Reader::from_path(left_path)?;
    let mut right_reader = Reader::from_path(right_path)?;
    let mut pair_index = 0;
    loop {
        let pair = (left_reader.next_record()?, right_reader.next_record()?);
        let (left, right) = match pair {
            (None, None) => break,
            (Some(left), Some(right)) => (left, right),
            _ => bail!("paired FASTQ files contain a different number of records"),
        };
        pair_index += 1;
        if normalized_pair_id(&left.id) != normalized_pair_id(&right.id) {
            bail!(
                "paired record IDs differ at pair {pair_index}: {} != {}",
                left.id,
                right.id
            );
        }
        let observed = Instant::now();
        builder.push_records(&left, &right)?;
        *store_observe_ns = store_observe_ns.saturating_add(observed.elapsed().as_nanos());
        for (record, reverse) in [(left, reverse_left), (right, reverse_right)] {
            ingest_record(
                record,
                reverse,
                counter,
                accumulated_counter.as_deref_mut(),
                records,
                bases,
                quality_bases,
            )?;
        }
    }
    Ok(())
}

fn ingest_path_without_stats(
    path: &Path,
    reverse: bool,
    counter: &mut ExactBucketCounter,
) -> Result<()> {
    let mut reader = Reader::from_path(path)?;
    while let Some(mut record) = reader.next_record()? {
        if reverse {
            record.reverse_complement_in_place();
        }
        counter.ingest(&record.seq, record.qual.as_deref())?;
    }
    Ok(())
}

fn ingest_path_without_stats_excluding(
    path: &Path,
    reverse: bool,
    solid: &ExactKmerSet,
    counter: &mut ExactBucketCounter,
) -> Result<()> {
    let mut reader = Reader::from_path(path)?;
    while let Some(mut record) = reader.next_record()? {
        if reverse {
            record.reverse_complement_in_place();
        }
        counter.ingest_excluding(&record.seq, record.qual.as_deref(), solid)?;
    }
    Ok(())
}

fn ingest_observed_edges_path(
    path: &Path,
    reverse: bool,
    solid: Option<&ExactKmerSet>,
    config: &Config,
    observed: &mut ObservedEdgeIndex<'_>,
) -> Result<()> {
    let mut reader = Reader::from_path(path)?;
    while let Some(mut record) = reader.next_record()? {
        if reverse {
            record.reverse_complement_in_place();
        }
        if let Some(solid) = solid {
            let (corrected, _) = correct_isolated_substitutions(
                &record.seq,
                solid,
                config.correction_min_gain,
                config.correction_min_solid_windows,
            );
            observed.ingest(&corrected);
        } else {
            observed.ingest(&record.seq);
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn thread_pairs(
    left_path: &Path,
    right_path: &Path,
    reverse_left: bool,
    reverse_right: bool,
    index: &PlacementIndex,
    graph: &UnitigGraph,
    k: usize,
    max_bridge_hops: usize,
    max_bridge_bases: usize,
    max_fragment_bases: usize,
    threads: usize,
    evidence: &mut EvidenceHypergraph,
) -> Result<()> {
    let mut unused_observe_ns = 0;
    thread_pairs_with_store(
        left_path,
        right_path,
        reverse_left,
        reverse_right,
        index,
        graph,
        k,
        max_bridge_hops,
        max_bridge_bases,
        max_fragment_bases,
        threads,
        evidence,
        None,
        &mut unused_observe_ns,
    )
}

#[allow(clippy::too_many_arguments)]
fn thread_pairs_with_store(
    left_path: &Path,
    right_path: &Path,
    reverse_left: bool,
    _reverse_right: bool,
    index: &PlacementIndex,
    graph: &UnitigGraph,
    k: usize,
    max_bridge_hops: usize,
    max_bridge_bases: usize,
    max_fragment_bases: usize,
    threads: usize,
    evidence: &mut EvidenceHypergraph,
    store_builder: Option<&mut StoreBuilder>,
    store_observe_ns: &mut u128,
) -> Result<()> {
    thread_pairs_with_store_refinements(
        left_path,
        right_path,
        reverse_left,
        _reverse_right,
        index,
        graph,
        k,
        max_bridge_hops,
        max_bridge_bases,
        max_fragment_bases,
        threads,
        evidence,
        store_builder,
        store_observe_ns,
        None,
        &mut ThreadGapRun::default(),
    )
}

#[allow(clippy::too_many_arguments)]
fn thread_pairs_with_store_refinements(
    left_path: &Path,
    right_path: &Path,
    reverse_left: bool,
    reverse_right: bool,
    index: &PlacementIndex,
    graph: &UnitigGraph,
    k: usize,
    max_bridge_hops: usize,
    max_bridge_bases: usize,
    max_fragment_bases: usize,
    threads: usize,
    evidence: &mut EvidenceHypergraph,
    store_builder: Option<&mut StoreBuilder>,
    store_observe_ns: &mut u128,
    thread_gap_options: Option<ThreadGapOptions>,
    thread_gap_run: &mut ThreadGapRun,
) -> Result<()> {
    thread_pairs_with_store_models(
        left_path,
        right_path,
        reverse_left,
        reverse_right,
        index,
        graph,
        k,
        max_bridge_hops,
        max_bridge_bases,
        max_fragment_bases,
        threads,
        evidence,
        store_builder,
        store_observe_ns,
        thread_gap_options,
        thread_gap_run,
        None,
        &mut PrimaryEvidenceCorrectionRun::default(),
    )
}

#[allow(clippy::too_many_arguments)]
fn thread_pairs_with_store_models(
    left_path: &Path,
    right_path: &Path,
    reverse_left: bool,
    _reverse_right: bool,
    index: &PlacementIndex,
    graph: &UnitigGraph,
    k: usize,
    max_bridge_hops: usize,
    max_bridge_bases: usize,
    max_fragment_bases: usize,
    threads: usize,
    evidence: &mut EvidenceHypergraph,
    mut store_builder: Option<&mut StoreBuilder>,
    store_observe_ns: &mut u128,
    thread_gap_options: Option<ThreadGapOptions>,
    thread_gap_run: &mut ThreadGapRun,
    correction_model: Option<PrimaryEvidenceCorrectionModel<'_>>,
    correction_run: &mut PrimaryEvidenceCorrectionRun,
) -> Result<()> {
    if threads <= 1 {
        return thread_pairs_serial_with_model(
            left_path,
            right_path,
            reverse_left,
            index,
            graph,
            k,
            max_bridge_hops,
            max_bridge_bases,
            max_fragment_bases,
            evidence,
            store_builder,
            store_observe_ns,
            thread_gap_options,
            thread_gap_run,
            correction_model,
            correction_run,
        );
    }
    let mut left_reader = Reader::from_path(left_path)?;
    let mut right_reader = Reader::from_path(right_path)?;
    let mut pair_index = 0_u64;
    const BATCH_PAIRS: usize = 2048;
    std::thread::scope(|scope| -> Result<()> {
        let capture_ambiguous_pair_links = evidence.capture_ambiguous_pair_links;
        let bcec_audit_config = evidence.bcec_audit_config();
        let audit_fragment_spans = evidence.fragment_span_audit_mut().is_some();
        let mut senders = Vec::with_capacity(threads);
        let mut workers = Vec::with_capacity(threads);
        for _ in 0..threads {
            let (sender, receiver) = std::sync::mpsc::sync_channel::<Vec<(Record, Record)>>(2);
            senders.push(sender);
            workers.push(
                scope.spawn(move || -> Result<(EvidenceHypergraph, ThreadGapRun, PrimaryEvidenceCorrectionRun)> {
                    let mut local = EvidenceHypergraph::default();
                    let mut local_gaps = ThreadGapRun::default();
                    let mut local_corrections = PrimaryEvidenceCorrectionRun::default();
                    local.capture_ambiguous_pair_links = capture_ambiguous_pair_links;
                    if let Some(config) = bcec_audit_config {
                        local.enable_bcec_audit(config);
                    }
                    if audit_fragment_spans {
                        local.enable_fragment_span_audit();
                    }
                    for batch in receiver {
                        for (mut left, mut right) in batch {
                            if reverse_left {
                                left.reverse_complement_in_place();
                            }
                            if let Some(model) = correction_model {
                                correct_primary_evidence_record(&mut left, model, false, &mut local_corrections);
                                correct_primary_evidence_record(&mut right, model, model.reverse_right_for_count, &mut local_corrections);
                            }
                            thread_pair_records(
                                left,
                                right,
                                index,
                                graph,
                                k,
                                max_bridge_hops,
                                max_bridge_bases,
                                max_fragment_bases,
                                &mut local,
                                thread_gap_options,
                                &mut local_gaps,
                            );
                        }
                    }
                    Ok((local, local_gaps, local_corrections))
                }),
            );
        }

        let mut batch = Vec::with_capacity(BATCH_PAIRS);
        let mut target = 0_usize;
        loop {
            let left = left_reader.next_record()?;
            let right = right_reader.next_record()?;
            match (left, right) {
                (None, None) => break,
                (Some(_), None) | (None, Some(_)) => {
                    bail!("paired FASTQ files contain a different number of records")
                }
                (Some(left), Some(right)) => {
                    pair_index += 1;
                    if normalized_pair_id(&left.id) != normalized_pair_id(&right.id) {
                        bail!(
                            "paired record IDs differ at pair {pair_index}: {} != {}",
                            left.id,
                            right.id
                        );
                    }
                    if let Some(builder) = store_builder.as_deref_mut() {
                        let store_started = Instant::now();
                        builder.push_records(&left, &right)?;
                        *store_observe_ns =
                            store_observe_ns.saturating_add(store_started.elapsed().as_nanos());
                    }
                    batch.push((left, right));
                    if batch.len() == BATCH_PAIRS {
                        let full = std::mem::replace(&mut batch, Vec::with_capacity(BATCH_PAIRS));
                        senders[target]
                            .send(full)
                            .map_err(|_| anyhow::anyhow!("v2 evidence worker stopped"))?;
                        target = (target + 1) % threads;
                    }
                }
            }
        }
        if !batch.is_empty() {
            senders[target]
                .send(batch)
                .map_err(|_| anyhow::anyhow!("v2 evidence worker stopped"))?;
        }
        drop(senders);
        for worker in workers {
            let (local, local_gaps, local_corrections) = match worker.join() {
                Ok(result) => result?,
                Err(_) => bail!("v2 evidence worker panicked"),
            };
            evidence.merge(local);
            thread_gap_run.merge(local_gaps);
            correction_run.merge(local_corrections);
        }
        Ok(())
    })
}

#[allow(clippy::too_many_arguments)]
fn thread_pairs_serial_with_model(
    left_path: &Path,
    right_path: &Path,
    reverse_left: bool,
    index: &PlacementIndex,
    graph: &UnitigGraph,
    k: usize,
    max_bridge_hops: usize,
    max_bridge_bases: usize,
    max_fragment_bases: usize,
    evidence: &mut EvidenceHypergraph,
    mut store_builder: Option<&mut StoreBuilder>,
    store_observe_ns: &mut u128,
    thread_gap_options: Option<ThreadGapOptions>,
    thread_gap_run: &mut ThreadGapRun,
    correction_model: Option<PrimaryEvidenceCorrectionModel<'_>>,
    correction_run: &mut PrimaryEvidenceCorrectionRun,
) -> Result<()> {
    let mut left_reader = Reader::from_path(left_path)?;
    let mut right_reader = Reader::from_path(right_path)?;
    let mut pair_index = 0_u64;
    loop {
        let left = left_reader.next_record()?;
        let right = right_reader.next_record()?;
        match (left, right) {
            (None, None) => break,
            (Some(_), None) | (None, Some(_)) => {
                bail!("paired FASTQ files contain a different number of records")
            }
            (Some(mut left), Some(mut right)) => {
                pair_index += 1;
                if normalized_pair_id(&left.id) != normalized_pair_id(&right.id) {
                    bail!(
                        "paired record IDs differ at pair {pair_index}: {} != {}",
                        left.id,
                        right.id
                    );
                }
                if let Some(builder) = store_builder.as_deref_mut() {
                    let store_started = Instant::now();
                    builder.push_records(&left, &right)?;
                    *store_observe_ns =
                        store_observe_ns.saturating_add(store_started.elapsed().as_nanos());
                }
                if reverse_left {
                    left.reverse_complement_in_place();
                }
                if let Some(model) = correction_model {
                    correct_primary_evidence_record(&mut left, model, false, correction_run);
                    correct_primary_evidence_record(
                        &mut right,
                        model,
                        model.reverse_right_for_count,
                        correction_run,
                    );
                }
                thread_pair_records(
                    left,
                    right,
                    index,
                    graph,
                    k,
                    max_bridge_hops,
                    max_bridge_bases,
                    max_fragment_bases,
                    evidence,
                    thread_gap_options,
                    thread_gap_run,
                );
            }
        }
    }
    Ok(())
}

fn correct_primary_evidence_record(
    record: &mut Record,
    model: PrimaryEvidenceCorrectionModel<'_>,
    reverse_for_count: bool,
    run: &mut PrimaryEvidenceCorrectionRun,
) {
    // Mirror the count pass's orientation, then restore the caller's read view.
    // Mate-2's fragment-orientation reversal still happens once in threading.
    if reverse_for_count {
        record.reverse_complement_in_place();
    }
    let (sequence, edits) = correct_isolated_substitutions(
        &record.seq,
        model.solid,
        model.min_gain,
        model.min_solid_windows,
    );
    record.seq = sequence;
    if reverse_for_count {
        record.reverse_complement_in_place();
    }
    run.reads = run.reads.saturating_add(1);
    run.bases = run.bases.saturating_add(record.seq.len() as u64);
    run.corrected_reads = run.corrected_reads.saturating_add(u64::from(edits > 0));
    run.corrected_bases = run.corrected_bases.saturating_add(edits as u64);
}

#[allow(clippy::too_many_arguments)]
fn thread_pair_records(
    left: Record,
    right: Record,
    index: &PlacementIndex,
    graph: &UnitigGraph,
    k: usize,
    max_bridge_hops: usize,
    max_bridge_bases: usize,
    max_fragment_bases: usize,
    evidence: &mut EvidenceHypergraph,
    thread_gap_options: Option<ThreadGapOptions>,
    thread_gap_run: &mut ThreadGapRun,
) {
    let left_path =
        thread_read_with_refinements(&left.seq, index, graph, thread_gap_options, thread_gap_run);
    // Mate 2 in an inward-facing paired-end library traverses the fragment in
    // the opposite direction. Canonical k-mers hide that fact during lookup,
    // so restore fragment orientation before recording pair links and
    // attempting a graph bridge.
    let right_path = reverse_threaded_read(
        thread_read_with_refinements(&right.seq, index, graph, thread_gap_options, thread_gap_run),
        graph,
        k,
    );
    if let Some(audit) = evidence.fragment_span_audit_mut() {
        audit.observe_calibration(&left_path, &right_path, &left.seq, &right.seq, graph);
    }
    evidence.add_pair(
        left_path,
        right_path,
        graph,
        k,
        max_bridge_hops,
        max_bridge_bases,
        max_fragment_bases,
    );
}

fn reverse_oriented_path(
    mut path: Vec<mintx_cdbg::OrientedUnitig>,
) -> Vec<mintx_cdbg::OrientedUnitig> {
    path.reverse();
    for unitig in &mut path {
        *unitig = unitig.reverse();
    }
    path
}

fn reverse_threaded_read(
    mut threaded: ThreadedRead,
    graph: &UnitigGraph,
    k: usize,
) -> ThreadedRead {
    let (Some(first), Some(last)) = (
        threaded.path.first().copied(),
        threaded.path.last().copied(),
    ) else {
        return threaded;
    };
    let first_len = graph.store.unitigs[first.id].len;
    let last_len = graph.store.unitigs[last.id].len;
    let old_first_unitig_offset = threaded.first_unitig_offset;
    let old_last_unitig_offset = threaded.last_unitig_offset;
    let old_first_read_offset = threaded.first_read_offset;
    let old_last_read_offset = threaded.last_read_offset;
    threaded.path = reverse_oriented_path(threaded.path);
    threaded.first_unitig_offset = last_len.saturating_sub(k + old_last_unitig_offset);
    threaded.last_unitig_offset = first_len.saturating_sub(k + old_first_unitig_offset);
    threaded.first_read_offset = threaded.read_len.saturating_sub(k + old_last_read_offset);
    threaded.last_read_offset = threaded.read_len.saturating_sub(k + old_first_read_offset);
    threaded
}

fn thread_single_path(
    path: &Path,
    reverse: bool,
    index: &PlacementIndex,
    graph: &UnitigGraph,
    long_read: bool,
    evidence: &mut EvidenceHypergraph,
) -> Result<()> {
    thread_single_path_refinements(
        path,
        reverse,
        index,
        graph,
        long_read,
        evidence,
        None,
        &mut ThreadGapRun::default(),
    )
}

fn thread_read_with_refinements(
    sequence: &[u8],
    index: &PlacementIndex,
    graph: &UnitigGraph,
    options: Option<ThreadGapOptions>,
    run: &mut ThreadGapRun,
) -> ThreadedRead {
    let Some(options) = options else {
        return index.thread_with_offsets(sequence, graph);
    };
    let result = index.thread_with_offsets_resolving_gaps(sequence, graph, options);
    run.reads = run.reads.saturating_add(1);
    run.reads_with_resolved_gap = run
        .reads_with_resolved_gap
        .saturating_add(usize::from(result.stats.resolved_gaps > 0));
    run.reads_with_increased_span = run.reads_with_increased_span.saturating_add(usize::from(
        result.stats.refined_read_bases > result.stats.legacy_read_bases,
    ));
    run.reads_with_decreased_span = run.reads_with_decreased_span.saturating_add(usize::from(
        result.stats.refined_read_bases < result.stats.legacy_read_bases,
    ));
    run.stats.merge(result.stats);
    result.threaded
}

#[allow(clippy::too_many_arguments)]
fn thread_single_path_refinements(
    path: &Path,
    reverse: bool,
    index: &PlacementIndex,
    graph: &UnitigGraph,
    long_read: bool,
    evidence: &mut EvidenceHypergraph,
    options: Option<ThreadGapOptions>,
    thread_gap_run: &mut ThreadGapRun,
) -> Result<()> {
    thread_single_path_models(
        path,
        reverse,
        index,
        graph,
        long_read,
        evidence,
        options,
        thread_gap_run,
        None,
        &mut PrimaryEvidenceCorrectionRun::default(),
    )
}

#[allow(clippy::too_many_arguments)]
fn thread_single_path_models(
    path: &Path,
    reverse: bool,
    index: &PlacementIndex,
    graph: &UnitigGraph,
    long_read: bool,
    evidence: &mut EvidenceHypergraph,
    options: Option<ThreadGapOptions>,
    thread_gap_run: &mut ThreadGapRun,
    correction_model: Option<PrimaryEvidenceCorrectionModel<'_>>,
    correction_run: &mut PrimaryEvidenceCorrectionRun,
) -> Result<()> {
    let mut reader = Reader::from_path(path)?;
    while let Some(mut record) = reader.next_record()? {
        if reverse {
            record.reverse_complement_in_place();
        }
        if let Some(model) = correction_model {
            correct_primary_evidence_record(&mut record, model, false, correction_run);
        }
        let path =
            thread_read_with_refinements(&record.seq, index, graph, options, thread_gap_run).path;
        if long_read {
            evidence.add_long_read(path);
        } else {
            evidence.add_read(path);
        }
    }
    Ok(())
}

fn primary_candidate_passes(transcript: &mintx_infer::Transcript, config: &Config) -> bool {
    if transcript.confidence < config.primary_min_confidence {
        return false;
    }
    if transcript.tier == ConfidenceTier::High {
        return true;
    }
    if config.discovery_min_read_support == 0 && config.discovery_min_pair_support == 0 {
        return true;
    }
    // Keep weakly supported multi-branch paths in the tier files. A seed
    // with fewer observations than non-dominant choices is a poor basis for
    // resolving an unsupported fork, even if it meets the global floor.
    if config.fragment_competitive_prune
        && config.right.is_some()
        && transcript.long_support == 0
        && transcript.unsupported_ambiguous_transitions > 0
        && (transcript
            .read_support
            .saturating_add(transcript.pair_support) as usize)
            < transcript.non_dominant_transitions
    {
        return false;
    }
    (config.discovery_min_read_support > 0
        && transcript.read_support >= config.discovery_min_read_support)
        || (config.discovery_min_pair_support > 0
            && transcript.pair_support >= config.discovery_min_pair_support)
}

fn path_validated_candidate_passes(transcript: &mintx_infer::Transcript, config: &Config) -> bool {
    primary_candidate_passes(transcript, config)
        && transcript.unsupported_ambiguous_transitions == 0
}

#[derive(Default)]
struct EndSupport {
    pairs: u32,
    unique: Option<(usize, EndSide)>,
}

impl EndSupport {
    fn observe(&mut self, index: usize, side: EndSide, pairs: u32) {
        if pairs > self.pairs {
            self.pairs = pairs;
            self.unique = Some((index, side));
        } else if pairs == self.pairs {
            self.unique = None;
        }
    }

    // Require more than the lookup k-mer and enough sequence after the
    // divergence to distinguish a competing path from a simple truncation.
    fn divergent_match<'a>(
        &self,
        transcripts: &'a [Transcript],
        seq: &[u8],
        side: EndSide,
        k: usize,
    ) -> Option<(usize, std::borrow::Cow<'a, [u8]>)> {
        use std::borrow::Cow;
        let (index, other_side) = self.unique?;
        let other = transcripts[index].sequence.as_slice();
        let oriented = if side == other_side {
            Cow::Borrowed(other)
        } else {
            Cow::Owned(reverse_complement_sequence(other))
        };
        let common = match side {
            EndSide::Prefix => common_prefix_length(seq, &oriented),
            EndSide::Suffix => common_suffix_length(seq, &oriented),
        };
        (common >= 2 * k && other.len() - common >= k).then_some((common, oriented))
    }
}

// An internal substitution or indel can stop both terminal matches even
// when the alternatives agree elsewhere. Require independent placements
// at the same resolution as the terminal matches.
fn share_anchor(a: &[u8], b: &[u8], span: usize) -> bool {
    let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    let anchors = short.windows(span).collect::<HashSet<_>>();
    long.windows(span).any(|window| anchors.contains(window))
}

fn select_primary(
    transcripts: &[Transcript],
    config: &Config,
    graph: &UnitigGraph,
    evidence: &EvidenceHypergraph,
) -> Vec<bool> {
    let mut selected = transcripts
        .iter()
        .map(|t| primary_candidate_passes(t, config))
        .collect::<Vec<_>>();
    if config.fragment_competitive_prune
        && config.right.is_some()
        && config.discovery_min_pair_support > 0
    {
        prune_competing_ends(transcripts, config, &mut selected);
        phase_conflict::prune(transcripts, config, graph, evidence, &mut selected);
    }
    selected
}

fn prune_competing_ends(transcripts: &[Transcript], config: &Config, selected: &mut [bool]) {
    let k = config.k;
    // Encode each end looking inward. Preserve the order for comparing
    // sequences and sort only for the strand-independent joint lookup.
    let ends = |seq: &[u8]| {
        let first = mintx_kmer::encode_kmer(&seq[..k]).unwrap();
        let last = mintx_kmer::encode_kmer(&seq[seq.len() - k..]).unwrap();
        [first, mintx_kmer::reverse_complement_bits(last, k)]
    };
    let joint = |[a, b]: [u128; 2]| [a.min(b), a.max(b)];
    let mut support = HashMap::<u128, EndSupport>::new();
    let mut joint_support = HashMap::<[u128; 2], u32>::new();
    let mut candidates = Vec::new();
    for (i, t) in transcripts.iter().enumerate() {
        if !selected[i]
            || t.tier == ConfidenceTier::High
            || t.long_support != 0
            || t.non_dominant_transitions == 0
            || t.unsupported_ambiguous_transitions == 0
            || t.sequence.len() < 2 * k
        {
            continue;
        }
        let observations = t.read_support.saturating_add(t.pair_support) as usize;
        let risk = t
            .non_dominant_transitions
            .saturating_add(t.unsupported_ambiguous_transitions);
        let marginal = observations < risk;
        if !marginal && (t.non_dominant_transitions < 2 || t.sequence.len() <= 4 * k) {
            continue;
        }
        let keys = ends(&t.sequence);
        if keys[0] == keys[1] {
            continue;
        }
        candidates.push((i, keys, marginal));
        joint_support.insert(joint(keys), 0);
        for key in keys {
            support.entry(key).or_default();
        }
    }
    if candidates.is_empty() {
        return;
    }
    // Only index queried ends. A rejected record can never serve as
    // evidence for excluding another one.
    for (i, t) in transcripts.iter().enumerate() {
        if selected[i]
            && t.unsupported_ambiguous_transitions == 0
            && t.pair_support >= config.discovery_min_pair_support.max(2)
            && t.sequence.len() >= 2 * k
        {
            let keys = ends(&t.sequence);
            if let Some(best) = joint_support.get_mut(&joint(keys)) {
                *best = (*best).max(t.pair_support);
            }
            for (key, side) in keys.into_iter().zip([EndSide::Prefix, EndSide::Suffix]) {
                if let Some(best) = support.get_mut(&key) {
                    best.observe(i, side, t.pair_support);
                }
            }
        }
    }
    for (i, keys, marginal) in candidates {
        let t = &transcripts[i];
        let [left, right] = keys.map(|key| &support[&key]);
        if left.pairs.min(right.pairs) <= t.pair_support {
            continue;
        }
        // A supported path with both ends can indicate alternative splicing.
        let shared = joint_support[&joint(keys)];
        if marginal {
            selected[i] = shared > t.pair_support;
        } else if shared == 0 {
            // For stronger seeds, require two distinct, unambiguous winners
            // whose matching stretches leave a gap inside this candidate.
            let seq = &t.sequence;
            if let (Some((a, first)), Some((b, second))) = (
                left.divergent_match(transcripts, seq, EndSide::Prefix, k),
                right.divergent_match(transcripts, seq, EndSide::Suffix, k),
            ) {
                selected[i] = a + b >= seq.len() || share_anchor(&first, &second, 2 * k);
            }
        }
    }
}

fn write_fasta_atomic(path: &Path, inference: &InferenceResult, selected: &[bool]) -> Result<()> {
    write_atomic(path, "fasta", false, |writer| {
        for (index, transcript) in inference.transcripts.iter().enumerate() {
            if !selected[index] {
                continue;
            }
            writeln!(
            writer,
            ">MinTx_v2_tx{} tier={} confidence={:.4} abundance={:.8} reads={} pairs={} long={} ambiguous_joins={} min_join_support={} non_dominant_joins={} unsupported_joins={}",
            index + 1,
            transcript.tier.as_str(),
            transcript.confidence,
            transcript.abundance,
            transcript.read_support,
            transcript.pair_support,
            transcript.long_support,
            transcript.ambiguous_transitions,
            transcript.min_ambiguous_transition_support,
            transcript.non_dominant_transitions,
            transcript.unsupported_ambiguous_transitions,
        )?;
            for chunk in transcript.sequence.chunks(80) {
                writer.write_all(chunk)?;
                writer.write_all(b"\n")?;
            }
        }
        Ok(())
    })
}

fn write_confidence(path: &Path, inference: &InferenceResult) -> Result<()> {
    ensure_parent(path)?;
    let mut writer = BufWriter::new(File::create(path)?);
    writeln!(
        writer,
        "transcript\ttier\tconfidence\tlength\tabundance\tread_support\tpair_support\tlong_support\tambiguous_transitions\tmin_ambiguous_transition_support\tnon_dominant_transitions\tunsupported_ambiguous_transitions\tunitigs"
    )?;
    for (index, transcript) in inference.transcripts.iter().enumerate() {
        writeln!(
            writer,
            "MinTx_v2_tx{}\t{}\t{:.8}\t{}\t{:.10}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            index + 1,
            transcript.tier.as_str(),
            transcript.confidence,
            transcript.sequence.len(),
            transcript.abundance,
            transcript.read_support,
            transcript.pair_support,
            transcript.long_support,
            transcript.ambiguous_transitions,
            transcript.min_ambiguous_transition_support,
            transcript.non_dominant_transitions,
            transcript.unsupported_ambiguous_transitions,
            transcript.path.len(),
        )?;
    }
    writer.flush()?;
    Ok(())
}

fn write_tier_fastas(prefix: &Path, inference: &InferenceResult, config: &Config) -> Result<()> {
    let paths = tier_output_paths(prefix);
    write_selected_fasta_atomic(&paths[0], inference, |_| true)?;
    for (tier, path) in [
        ConfidenceTier::High,
        ConfidenceTier::Discovery,
        ConfidenceTier::Fragment,
    ]
    .into_iter()
    .zip(&paths[1..4])
    {
        write_selected_fasta_atomic(&path, inference, |transcript| transcript.tier == tier)?;
    }
    write_selected_fasta_atomic(&paths[4], inference, |transcript| {
        path_validated_candidate_passes(transcript, config)
    })
}

fn write_selected_fasta_atomic(
    path: &Path,
    inference: &InferenceResult,
    predicate: impl Fn(&mintx_infer::Transcript) -> bool,
) -> Result<()> {
    write_atomic(path, "tier", false, |writer| {
        for (index, transcript) in inference.transcripts.iter().enumerate() {
            if !predicate(transcript) {
                continue;
            }
            writeln!(writer, ">MinTx_v2_tx{}", index + 1)?;
            for chunk in transcript.sequence.chunks(80) {
                writer.write_all(chunk)?;
                writer.write_all(b"\n")?;
            }
        }
        Ok(())
    })
}

fn write_gfa(path: &Path, graph: &UnitigGraph, k: usize) -> Result<()> {
    ensure_parent(path)?;
    let mut writer = BufWriter::new(File::create(path)?);
    graph.write_gfa(&mut writer, k)?;
    writer.flush()?;
    Ok(())
}

fn write_gfa_atomic(path: &Path, graph: &UnitigGraph, k: usize) -> Result<()> {
    write_atomic(path, "low-k-gfa", false, |writer| {
        graph.write_gfa(writer, k)
    })
}

fn write_active_regions_atomic(
    path: &Path,
    rows: &[active_regions::ActiveRegionRow],
    patch_application_enabled: bool,
) -> Result<()> {
    write_atomic(path, "active-regions", true, |writer| {
        write_active_region_rows(writer, rows, patch_application_enabled)
    })
}

fn write_atomic(
    path: &Path,
    suffix: &str,
    sync: bool,
    write_rows: impl FnOnce(&mut BufWriter<File>) -> Result<()>,
) -> Result<()> {
    ensure_parent(path)?;
    let (temporary, file) = create_new_temporary_file(path, suffix)?;
    let mut temporary_guard = TemporaryPathGuard::new(temporary);
    let mut writer = BufWriter::new(file);
    write_rows(&mut writer)?;
    writer.flush()?;
    if sync {
        writer.get_ref().sync_all()?;
    }
    drop(writer);
    rename(temporary_guard.path(), path)
        .with_context(|| format!("failed to publish {suffix} output {}", path.display()))?;
    temporary_guard.commit();
    Ok(())
}

fn write_bcec_audit(path: &Path, summary: &BcecAuditSummary) -> Result<()> {
    write_atomic(path, "bcec", false, |writer| {
        write_bcec_rows(writer, summary)
    })
}

fn write_bcec_rows(writer: &mut impl Write, summary: &BcecAuditSummary) -> Result<()> {
    writeln!(writer, "metric\tvalue")?;
    writeln!(writer, "audit_schema_version\t2")?;
    writeln!(writer, "audit_mode\tobservational")?;
    writeln!(writer, "assembly_semantics_changed\tfalse")?;
    writeln!(writer, "fragment_orientation\tassumed_inward")?;
    writeln!(writer, "endpoint_bin_widths\t8,16,32")?;
    writeln!(writer, "insert_bin_width\t{}", summary.insert_bin_width)?;
    writeln!(writer, "candidate_model_sufficiency_tested\tfalse")?;
    writeln!(writer, "branch_only_infer_lossless\tfalse")?;
    writeln!(writer, "bcec_projection_pair_link_preserving\ttrue")?;
    writeln!(writer, "bcec_projection_infer_lossless\tfalse")?;
    writeln!(writer, "bcec_observation_time_nested_in_evidence\ttrue")?;
    writeln!(
        writer,
        "bcec_observation_time_semantics\tcumulative_worker_time"
    )?;
    writeln!(
        writer,
        "wire_estimate_scope\tkey-and-count payload only; excludes table headers, indexes, allocator overhead, coverage tables, and reservoir payload"
    )?;
    writeln!(writer, "weak_kmer_reservoir_reason_measured\tfalse")?;
    writeln!(writer, "mapping_ambiguity_reason_measured\tfalse")?;
    writeln!(
        writer,
        "scope_limitations\taccepted paired fragments only; nonaccepted pairs require reservoir replay; weak/repeated-kmer reasons and candidate compatibility are not measured"
    )?;
    writeln!(writer, "input_pairs\t{}", summary.input_pairs)?;
    writeln!(
        writer,
        "input_sequence_bases\t{}",
        summary.input_sequence_bases
    )?;
    writeln!(writer, "accepted_pairs\t{}", summary.accepted_pairs)?;
    writeln!(
        writer,
        "accepted_pair_fraction\t{:.8}",
        summary.accepted_pairs as f64 / summary.input_pairs.max(1) as f64
    )?;
    writeln!(
        writer,
        "required_reservoir_pairs\t{}",
        summary.required_reservoir_pairs
    )?;
    writeln!(
        writer,
        "required_reservoir_pair_fraction\t{:.8}",
        summary.required_reservoir_pairs as f64 / summary.input_pairs.max(1) as f64
    )?;
    writeln!(
        writer,
        "required_reservoir_sequence_bases\t{}",
        summary.required_reservoir_sequence_bases
    )?;
    writeln!(
        writer,
        "pair_partition_complete\t{}",
        summary
            .accepted_pairs
            .saturating_add(summary.required_reservoir_pairs)
            == summary.input_pairs
    )?;
    writeln!(
        writer,
        "both_unthreaded_pairs\t{}",
        summary.both_unthreaded_pairs
    )?;
    writeln!(writer, "one_threaded_pairs\t{}", summary.one_threaded_pairs)?;
    writeln!(
        writer,
        "ambiguous_bridge_pairs\t{}",
        summary.ambiguous_bridge_pairs
    )?;
    writeln!(
        writer,
        "rejected_geometry_pairs\t{}",
        summary.rejected_geometry_pairs
    )?;
    writeln!(
        writer,
        "rejected_overlength_pairs\t{}",
        summary.rejected_overlength_pairs
    )?;
    writeln!(writer, "branchless_pairs\t{}", summary.branchless_pairs)?;
    writeln!(
        writer,
        "branchless_pair_fraction\t{:.8}",
        summary.branchless_pairs as f64 / summary.accepted_pairs.max(1) as f64
    )?;
    write_bcec_class_stats(writer, "exact_fragment", summary.exact_fragments)?;
    write_bcec_class_stats(writer, "full_path", summary.full_paths)?;
    write_bcec_class_stats(writer, "branch_signature", summary.branch_signatures)?;
    for bin in &summary.binned {
        let prefix = format!("bcec_endpoint_{}", bin.endpoint_bin_width);
        write_bcec_class_stats(writer, &prefix, bin.classes)?;
        writeln!(
            writer,
            "{prefix}_merged_exact_classes\t{}",
            bin.merged_exact_classes
        )?;
        writeln!(
            writer,
            "{prefix}_collision_classes\t{}",
            bin.collision_classes
        )?;
        writeln!(
            writer,
            "{prefix}_max_exact_classes_per_class\t{}",
            bin.max_exact_classes_per_class
        )?;
        writeln!(
            writer,
            "{prefix}_class_ratio_vs_exact\t{:.8}",
            bin.classes.classes as f64 / summary.exact_fragments.classes.max(1) as f64
        )?;
        writeln!(
            writer,
            "{prefix}_wire_ratio_vs_exact\t{:.8}",
            bin.classes.wire_bytes_estimate as f64
                / summary.exact_fragments.wire_bytes_estimate.max(1) as f64
        )?;
    }
    Ok(())
}

fn write_bcec_class_stats(
    writer: &mut impl Write,
    prefix: &str,
    stats: BcecClassStats,
) -> Result<()> {
    writeln!(writer, "{prefix}_classes\t{}", stats.classes)?;
    writeln!(writer, "{prefix}_fragments\t{}", stats.fragments)?;
    writeln!(
        writer,
        "{prefix}_singleton_classes\t{}",
        stats.singleton_classes
    )?;
    writeln!(
        writer,
        "{prefix}_multiplicity_p50\t{}",
        stats.multiplicity_p50
    )?;
    writeln!(
        writer,
        "{prefix}_multiplicity_p90\t{}",
        stats.multiplicity_p90
    )?;
    writeln!(
        writer,
        "{prefix}_multiplicity_p99\t{}",
        stats.multiplicity_p99
    )?;
    writeln!(
        writer,
        "{prefix}_max_multiplicity\t{}",
        stats.max_multiplicity
    )?;
    writeln!(
        writer,
        "{prefix}_wire_bytes_estimate\t{}",
        stats.wire_bytes_estimate
    )?;
    Ok(())
}

fn write_report(
    path: &Path,
    config: &Config,
    stats: &RunStats,
    evidence: &EvidenceHypergraph,
    inference: &InferenceResult,
    unique_index_kmers: usize,
    temporary_bytes: u64,
    repair: &LocalRepairConfig,
    repair_run: &LocalRepairRun,
    fragment_validation: &FragmentValidationConfig,
    fragment_run: &FragmentValidationRun,
    thread_gap_options: Option<ThreadGapOptions>,
    thread_gap_run: &ThreadGapRun,
    primary_evidence_run: Option<&PrimaryEvidenceCorrectionRun>,
    low_k_thread_gap_options: Option<ThreadGapOptions>,
    low_k_thread_gap_run: &ThreadGapRun,
    phase_origin_preservation: bool,
    weak_tip_protection: bool,
    weak_tip_support_stats: Option<&weak_tip_support::WeakTipSupportStats>,
    guarded_weak_unitigs: usize,
    low_k_evidence_run: Option<&PrimaryEvidenceCorrectionRun>,
    low_k_evidence_index_bytes: usize,
    paired_bridges: Option<usize>,
) -> Result<()> {
    ensure_parent(path)?;
    let mut writer = BufWriter::new(File::create(path)?);
    writeln!(writer, "engine\tv2")?;
    if let Some(correction) = low_k_evidence_run {
        writeln!(
            writer,
            "low_k_evidence_correction\tgraph_count_two_anchor_model"
        )?;
        writeln!(
            writer,
            "low_k_evidence_correction_scope\tlow_k_short_read_rescue_only"
        )?;
        writeln!(
            writer,
            "low_k_evidence_correction_k\t{}",
            config.accumulated_low_k
        )?;
        writeln!(
            writer,
            "low_k_evidence_correction_index_bytes\t{low_k_evidence_index_bytes}"
        )?;
        writeln!(
            writer,
            "low_k_evidence_correction_reads\t{}",
            correction.reads
        )?;
        writeln!(
            writer,
            "low_k_evidence_correction_bases\t{}",
            correction.bases
        )?;
        writeln!(
            writer,
            "low_k_evidence_corrected_reads\t{}",
            correction.corrected_reads
        )?;
        writeln!(
            writer,
            "low_k_evidence_corrected_bases\t{}",
            correction.corrected_bases
        )?;
        writeln!(
            writer,
            "low_k_evidence_correction_is_raw_fragment_certificate\tfalse"
        )?;
    }
    if phase_origin_preservation {
        writeln!(writer, "phase_origin_preservation\ttrue")?;
        writeln!(writer, "phase_origin_preservation_scope\tprimary_inference")?;
        writeln!(writer, "phase_origin_selection_scope\tpath_nomination_only")?;
        writeln!(
            writer,
            "phase_origin_coherence\tall_nearest_merge_fork_and_adjacent_informative_edges"
        )?;
        writeln!(
            writer,
            "phase_origin_max_pair_fragment_bases\t{}",
            config.max_pair_fragment_bases
        )?;
        writeln!(
            writer,
            "phase_origin_votes_are_raw_fragment_certificates\tfalse"
        )?;
    }
    if let Some(tips) = weak_tip_support_stats {
        writeln!(
            writer,
            "weak_tip_fragment_protection\t{weak_tip_protection}"
        )?;
        writeln!(
            writer,
            "weak_tip_support_scope\tlocal_raw_pair_retention_only"
        )?;
        writeln!(writer, "weak_tip_support_is_full_path_certificate\tfalse")?;
        if weak_tip_protection {
            writeln!(
                writer,
                "weak_tip_path_guard\tdirectly_supported_ambiguity_on_protected_unitigs"
            )?;
            writeln!(writer, "weak_tip_guarded_unitigs\t{guarded_weak_unitigs}")?;
        }
        writeln!(
            writer,
            "weak_tip_support_snapshot_regions\t{}",
            tips.snapshot_regions
        )?;
        writeln!(
            writer,
            "weak_tip_support_queried_regions\t{}",
            tips.queried_regions
        )?;
        writeln!(
            writer,
            "weak_tip_support_candidate_pair_refs\t{}",
            tips.candidate_pair_refs
        )?;
        writeln!(
            writer,
            "weak_tip_support_decoded_pages\t{}",
            tips.decoded_pages
        )?;
        writeln!(
            writer,
            "weak_tip_support_context_bases\t{}",
            tips.context_bases
        )?;
        writeln!(
            writer,
            "weak_tip_support_qualified_regions\t{}",
            tips.protected_regions
        )?;
        writeln!(
            writer,
            "weak_tip_support_qualified_keys\t{}",
            tips.protected_keys
        )?;
    }
    writeln!(writer, "k\t{}", config.k)?;
    writeln!(writer, "min_count\t{}", config.min_count)?;
    writeln!(writer, "effective_min_count\t{}", stats.effective_min_count)?;
    writeln!(writer, "buckets\t{}", config.buckets)?;
    writeln!(writer, "threads\t{}", config.threads)?;
    writeln!(writer, "bcec_audit\t{}", config.bcec_audit.is_some())?;
    writeln!(writer, "bcec_insert_bin\t{}", config.bcec_insert_bin)?;
    writeln!(writer, "read_store\t{}", config.read_store.is_some())?;
    writeln!(writer, "read_store_format_version\t1")?;
    writeln!(writer, "read_store_seed_k\t{}", config.read_store_seed_k)?;
    writeln!(
        writer,
        "read_store_syncmer_s\t{}",
        config.read_store_syncmer_s
    )?;
    writeln!(
        writer,
        "read_store_page_bytes\t{}",
        config.read_store_page_bytes
    )?;
    writeln!(
        writer,
        "read_store_max_read_len\t{}",
        config.read_store_max_read_len
    )?;
    writeln!(writer, "read_store_pairs\t{}", stats.read_store_pairs)?;
    writeln!(writer, "read_store_pages\t{}", stats.read_store_pages)?;
    writeln!(
        writer,
        "read_store_distinct_seeds\t{}",
        stats.read_store_distinct_seeds
    )?;
    writeln!(writer, "read_store_postings\t{}", stats.read_store_postings)?;
    writeln!(writer, "read_store_bytes\t{}", stats.read_store_bytes)?;
    writeln!(writer, "read_store_observe_nested_in_evidence\t{}", false)?;
    if config.read_store.is_some() {
        writeln!(writer, "read_store_build_phase\tinitial_count_ingest")?;
        writeln!(writer, "read_store_observe_nested_in_count\ttrue")?;
    }
    writeln!(
        writer,
        "active_regions\t{}",
        config.active_regions.is_some()
    )?;
    writeln!(
        writer,
        "apply_active_regions\t{}",
        config.apply_active_regions
    )?;
    writeln!(
        writer,
        "active_region_schema_version\t{}",
        ACTIVE_REGION_SCHEMA_VERSION
    )?;
    writeln!(
        writer,
        "active_region_terminal_regions\t{}",
        stats.active_region_terminal_regions
    )?;
    writeln!(
        writer,
        "active_region_queried_regions\t{}",
        stats.active_region_queried_regions
    )?;
    writeln!(
        writer,
        "active_region_candidate_pairs\t{}",
        stats.active_region_candidate_pairs
    )?;
    writeln!(
        writer,
        "active_region_candidate_pages\t{}",
        stats.active_region_candidate_pages
    )?;
    writeln!(
        writer,
        "active_region_candidate_pair_ref_budget\t{}",
        ACTIVE_REGION_MAX_TOTAL_CANDIDATE_PAIR_REFS
    )?;
    writeln!(
        writer,
        "active_region_exact_outward_pairs\t{}",
        stats.active_region_exact_outward_pairs
    )?;
    writeln!(
        writer,
        "active_region_proper_mate_pairs\t{}",
        stats.active_region_proper_mate_pairs
    )?;
    writeln!(
        writer,
        "active_region_ambiguous_pairs\t{}",
        stats.active_region_ambiguous_pairs
    )?;
    writeln!(
        writer,
        "active_region_witnessed_regions\t{}",
        stats.active_region_witnessed_regions
    )?;
    writeln!(
        writer,
        "active_region_certified_regions\t{}",
        stats.active_region_certified_regions
    )?;
    writeln!(
        writer,
        "active_region_applied_patches\t{}",
        stats.active_region_applied_patches
    )?;
    writeln!(
        writer,
        "active_region_extended_records\t{}",
        stats.active_region_extended_records
    )?;
    writeln!(
        writer,
        "active_region_extended_bases\t{}",
        stats.active_region_extended_bases
    )?;
    writeln!(writer, "rescue_min_count\t{}", config.rescue_min_count)?;
    writeln!(
        writer,
        "rescue_min_mean_quality\t{}",
        config.rescue_min_mean_quality
    )?;
    writeln!(writer, "input_records\t{}", stats.input_records)?;
    writeln!(writer, "input_bases\t{}", stats.input_bases)?;
    writeln!(writer, "quality_bases\t{}", stats.quality_bases)?;
    writeln!(writer, "kmer_observations\t{}", stats.kmer_observations)?;
    writeln!(writer, "retained_kmers\t{}", stats.retained_kmers)?;
    writeln!(
        writer,
        "solid_kmers_before_correction\t{}",
        stats.solid_kmers_before_correction
    )?;
    writeln!(
        writer,
        "spectral_correction\t{}",
        config.spectral_correction
    )?;
    writeln!(
        writer,
        "corrected_min_count\t{}",
        config.corrected_min_count
    )?;
    writeln!(
        writer,
        "correction_min_gain\t{}",
        config.correction_min_gain
    )?;
    writeln!(
        writer,
        "correction_min_solid_windows\t{}",
        config.correction_min_solid_windows
    )?;
    writeln!(
        writer,
        "correction_max_weak_run\t{}",
        config.correction_max_weak_run
    )?;
    writeln!(
        writer,
        "correction_anchor_quality\t{}",
        config.correction_anchor_quality
    )?;
    writeln!(
        writer,
        "correction_rescue_mean_quality\t{}",
        config.correction_rescue_mean_quality
    )?;
    writeln!(
        writer,
        "correction_rescue_min_anchor_count\t{}",
        config.correction_rescue_min_anchor_count
    )?;
    writeln!(
        writer,
        "sparse_correction_recount\t{}",
        config.sparse_correction_recount
    )?;
    writeln!(writer, "adaptive_solid\t{}", config.adaptive_solid)?;
    writeln!(
        writer,
        "adaptive_solid_correction_rate\t{}",
        config.adaptive_solid_correction_rate
    )?;
    writeln!(
        writer,
        "adaptive_solid_min_count\t{}",
        config.adaptive_solid_min_count
    )?;
    writeln!(
        writer,
        "adaptive_filtered_kmers\t{}",
        stats.adaptive_filtered_kmers
    )?;
    writeln!(writer, "corrected_reads\t{}", stats.corrected_reads)?;
    writeln!(
        writer,
        "adaptive_probe_corrected_reads\t{}",
        stats.adaptive_probe_corrected_reads
    )?;
    writeln!(
        writer,
        "adaptive_probe_correction_rate\t{:.8}",
        stats.adaptive_probe_corrected_reads as f64 / stats.input_records.max(1) as f64
    )?;
    writeln!(writer, "adaptive_triggered\t{}", stats.adaptive_triggered)?;
    writeln!(writer, "corrected_bases\t{}", stats.corrected_bases)?;
    writeln!(
        writer,
        "correction_mercy_reads\t{}",
        stats.correction_mercy_reads
    )?;
    writeln!(
        writer,
        "correction_index_bytes\t{}",
        stats.correction_index_bytes
    )?;
    writeln!(
        writer,
        "anchor_supported_kmers\t{}",
        stats.anchor_supported_kmers
    )?;
    writeln!(
        writer,
        "low_count_anchor_rescued_kmers\t{}",
        stats.low_count_anchor_rescued_kmers
    )?;
    writeln!(writer, "graph_nodes\t{}", stats.graph_nodes)?;
    writeln!(writer, "graph_index_bytes\t{}", stats.graph_index_bytes)?;
    writeln!(writer, "max_weak_tip_kmers\t{}", config.max_weak_tip_kmers)?;
    writeln!(writer, "weak_tip_candidates\t{}", stats.weak_tip_candidates)?;
    writeln!(
        writer,
        "pruned_weak_tip_nodes\t{}",
        stats.pruned_weak_tip_nodes
    )?;
    writeln!(writer, "observed_edges\t{}", config.observed_edges)?;
    writeln!(
        writer,
        "observed_edge_index_bytes\t{}",
        stats.observed_edge_index_bytes
    )?;
    writeln!(
        writer,
        "inferred_oriented_arcs\t{}",
        stats.inferred_oriented_arcs
    )?;
    writeln!(
        writer,
        "observed_oriented_arcs\t{}",
        stats.observed_oriented_arcs
    )?;
    writeln!(
        writer,
        "pruned_unobserved_oriented_arcs\t{}",
        stats.pruned_unobserved_oriented_arcs
    )?;
    writeln!(writer, "unitigs\t{}", stats.unitigs)?;
    writeln!(writer, "packed_unitig_bytes\t{}", stats.packed_unitig_bytes)?;
    writeln!(
        writer,
        "placement_index_bytes\t{}",
        stats.placement_index_bytes
    )?;
    writeln!(writer, "unique_index_kmers\t{unique_index_kmers}")?;
    writeln!(
        writer,
        "primary_min_confidence\t{}",
        config.primary_min_confidence
    )?;
    writeln!(
        writer,
        "discovery_min_read_support\t{}",
        config.discovery_min_read_support
    )?;
    writeln!(
        writer,
        "discovery_min_pair_support\t{}",
        config.discovery_min_pair_support
    )?;
    writeln!(
        writer,
        "max_pair_bridge_hops\t{}",
        config.max_pair_bridge_hops
    )?;
    writeln!(
        writer,
        "max_pair_bridge_bases\t{}",
        config.max_pair_bridge_bases
    )?;
    writeln!(
        writer,
        "max_pair_fragment_bases\t{}",
        config.max_pair_fragment_bases
    )?;
    writeln!(
        writer,
        "dominant_edge_min_support\t{}",
        config.dominant_edge_min_support
    )?;
    writeln!(
        writer,
        "dominant_edge_ratio\t{}",
        config.dominant_edge_ratio
    )?;
    writeln!(
        writer,
        "coverage_fallback_min\t{}",
        config.coverage_fallback_min
    )?;
    writeln!(
        writer,
        "coverage_fallback_ratio\t{}",
        config.coverage_fallback_ratio
    )?;
    writeln!(
        writer,
        "max_extension_unitigs\t{}",
        config.max_extension_unitigs
    )?;
    writeln!(writer, "max_path_variants\t{}", config.max_path_variants)?;
    writeln!(writer, "whole_path_witness\t{}", config.whole_path_witness)?;
    writeln!(writer, "accumulated_low_k\t{}", config.accumulated_low_k)?;
    writeln!(writer, "low_k_gfa\t{}", config.low_k_gfa.is_some())?;
    writeln!(
        writer,
        "low_k_gfa_k\t{}",
        if config.low_k_gfa.is_some() {
            config.accumulated_low_k
        } else {
            0
        }
    )?;
    writeln!(
        writer,
        "accumulated_min_unitig_coverage\t{}",
        config.accumulated_min_unitig_coverage
    )?;
    writeln!(
        writer,
        "accumulated_max_novel_run\t{}",
        config.accumulated_max_novel_run
    )?;
    writeln!(writer, "multi_k_rescue\t{}", config.multi_k_rescue)?;
    writeln!(
        writer,
        "multi_k_rescue_min_read_support\t{}",
        config.multi_k_rescue_min_read_support
    )?;
    writeln!(
        writer,
        "multi_k_rescue_min_pair_support\t{}",
        config.multi_k_rescue_min_pair_support
    )?;
    writeln!(
        writer,
        "multi_k_boundary_min_pair_support\t{}",
        config.multi_k_boundary_min_pair_support
    )?;
    writeln!(
        writer,
        "accumulated_low_kmers\t{}",
        stats.accumulated_low_kmers
    )?;
    writeln!(
        writer,
        "accumulated_low_unitigs\t{}",
        stats.accumulated_low_unitigs
    )?;
    writeln!(
        writer,
        "accumulated_gap_runs\t{}",
        stats.accumulated_gap_runs
    )?;
    writeln!(
        writer,
        "accumulated_proposed_kmers\t{}",
        stats.accumulated_proposed_kmers
    )?;
    writeln!(
        writer,
        "multi_k_rescue_evidence_classes\t{}",
        stats.multi_k_rescue_evidence_classes
    )?;
    writeln!(
        writer,
        "multi_k_rescue_candidates\t{}",
        stats.multi_k_rescue_candidates
    )?;
    writeln!(
        writer,
        "multi_k_rescue_accepted\t{}",
        stats.multi_k_rescue_accepted
    )?;
    writeln!(
        writer,
        "multi_k_rescue_exact_duplicates\t{}",
        stats.multi_k_rescue_exact_duplicates
    )?;
    writeln!(
        writer,
        "multi_k_boundary_candidates\t{}",
        stats.multi_k_boundary_candidates
    )?;
    writeln!(
        writer,
        "multi_k_boundary_accepted\t{}",
        stats.multi_k_boundary_accepted
    )?;
    writeln!(writer, "adaptive_high_k\t{}", config.adaptive_high_k)?;
    writeln!(
        writer,
        "adaptive_high_k_min_pair_support\t{}",
        config.adaptive_high_k_min_pair_support
    )?;
    writeln!(writer, "adaptive_high_kmers\t{}", stats.adaptive_high_kmers)?;
    writeln!(
        writer,
        "adaptive_high_unitigs\t{}",
        stats.adaptive_high_unitigs
    )?;
    writeln!(
        writer,
        "adaptive_high_evidence_classes\t{}",
        stats.adaptive_high_evidence_classes
    )?;
    writeln!(
        writer,
        "adaptive_high_candidates\t{}",
        stats.adaptive_high_candidates
    )?;
    writeln!(
        writer,
        "adaptive_high_pair_bridges\t{}",
        stats.adaptive_high_pair_bridges
    )?;
    writeln!(
        writer,
        "adaptive_high_terminal_swaps\t{}",
        stats.adaptive_high_terminal_swaps
    )?;
    writeln!(
        writer,
        "adaptive_high_accepted\t{}",
        stats.adaptive_high_accepted
    )?;
    writeln!(
        writer,
        "adaptive_high_exact_duplicates\t{}",
        stats.adaptive_high_exact_duplicates
    )?;
    writeln!(
        writer,
        "reciprocal_overlap_stitch\t{}",
        config.reciprocal_overlap_stitch
    )?;
    if let Some(n) = paired_bridges {
        writeln!(
            writer,
            "paired_bridge_min_overlap\t{}",
            paired_bridge::MIN_OVERLAP
        )?;
        writeln!(writer, "paired_bridge_supported\t{n}")?;
    }
    writeln!(
        writer,
        "overlap_stitch_min_overlap\t{}",
        config.overlap_stitch_min_overlap
    )?;
    writeln!(
        writer,
        "overlap_stitch_max_overlap\t{}",
        config.overlap_stitch_max_overlap
    )?;
    writeln!(
        writer,
        "overlap_stitch_min_novel\t{}",
        config.overlap_stitch_min_novel
    )?;
    writeln!(
        writer,
        "overlap_stitch_candidates\t{}",
        stats.overlap_stitch_candidates
    )?;
    writeln!(
        writer,
        "overlap_stitch_accepted\t{}",
        stats.overlap_stitch_accepted
    )?;
    writeln!(
        writer,
        "overlap_stitch_canonical_duplicates\t{}",
        stats.overlap_stitch_canonical_duplicates
    )?;
    writeln!(writer, "component_flow\t{}", config.component_flow)?;
    writeln!(
        writer,
        "component_flow_min_coverage\t{}",
        config.component_flow_min_coverage
    )?;
    writeln!(
        writer,
        "component_flow_max_paths\t{}",
        config.component_flow_max_paths
    )?;
    writeln!(
        writer,
        "component_flow_max_non_dominant\t{}",
        config.component_flow_max_non_dominant
    )?;
    writeln!(
        writer,
        "component_flow_max_unsupported\t{}",
        config.component_flow_max_unsupported
    )?;
    writeln!(writer, "joint_path_cover\t{}", config.joint_path_cover)?;
    writeln!(
        writer,
        "joint_path_cover_min_unique_support\t{}",
        config.joint_path_cover_min_unique_support
    )?;
    writeln!(
        writer,
        "fragment_competitive_prune\t{}",
        config.fragment_competitive_prune
    )?;
    writeln!(
        writer,
        "fragment_prune_min_abundance\t{}",
        config.fragment_prune_min_abundance
    )?;
    writeln!(writer, "evidence_classes\t{}", stats.evidence_classes)?;
    writeln!(writer, "threaded_reads\t{}", evidence.stats.threaded_reads)?;
    writeln!(
        writer,
        "unthreaded_reads\t{}",
        evidence.stats.unthreaded_reads
    )?;
    writeln!(writer, "threaded_pairs\t{}", evidence.stats.threaded_pairs)?;
    writeln!(
        writer,
        "uniquely_bridged_pairs\t{}",
        evidence.stats.uniquely_bridged_pairs
    )?;
    writeln!(
        writer,
        "ambiguous_pairs\t{}",
        evidence.stats.ambiguous_pairs
    )?;
    writeln!(
        writer,
        "ambiguous_pair_links\t{}",
        evidence.ambiguous_pair_links.len()
    )?;
    writeln!(
        writer,
        "bridged_internal_bases\t{}",
        evidence.stats.bridged_internal_bases
    )?;
    writeln!(
        writer,
        "max_bridged_internal_bases\t{}",
        evidence.stats.max_bridged_internal_bases
    )?;
    writeln!(
        writer,
        "rejected_fragment_geometry_pairs\t{}",
        evidence.stats.rejected_fragment_geometry_pairs
    )?;
    writeln!(
        writer,
        "rejected_overlength_fragment_pairs\t{}",
        evidence.stats.rejected_overlength_fragment_pairs
    )?;
    writeln!(
        writer,
        "max_estimated_fragment_span\t{}",
        evidence.stats.max_estimated_fragment_span
    )?;
    writeln!(
        writer,
        "threaded_long_reads\t{}",
        evidence.stats.threaded_long_reads
    )?;
    writeln!(
        writer,
        "safe_candidates\t{}",
        inference.stats.safe_candidates
    )?;
    writeln!(
        writer,
        "evidence_candidates\t{}",
        inference.stats.evidence_candidates
    )?;
    writeln!(
        writer,
        "ambiguous_pair_candidates\t{}",
        inference.stats.ambiguous_pair_candidates
    )?;
    writeln!(
        writer,
        "coverage_flow_candidates\t{}",
        inference.stats.coverage_flow_candidates
    )?;
    writeln!(
        writer,
        "flow_candidates\t{}",
        inference.stats.flow_candidates
    )?;
    writeln!(
        writer,
        "path_candidates\t{}",
        inference.stats.path_candidates
    )?;
    writeln!(
        writer,
        "equivalence_classes\t{}",
        inference.stats.equivalence_classes
    )?;
    writeln!(
        writer,
        "competitively_pruned_candidates\t{}",
        inference.stats.competitively_pruned_candidates
    )?;
    writeln!(
        writer,
        "witness_index_nodes\t{}",
        inference.stats.witness_index_nodes
    )?;
    writeln!(
        writer,
        "witness_index_bytes\t{}",
        inference.stats.witness_index_bytes
    )?;
    writeln!(writer, "phase_index_ms\t{}", inference.stats.phase_index_ms)?;
    writeln!(
        writer,
        "path_extension_ms\t{}",
        inference.stats.path_extension_ms
    )?;
    writeln!(writer, "path_dedup_ms\t{}", inference.stats.path_dedup_ms)?;
    writeln!(
        writer,
        "materialization_ms\t{}",
        inference.stats.materialization_ms
    )?;
    writeln!(writer, "abundance_ms\t{}", inference.stats.abundance_ms)?;
    writeln!(writer, "output_records\t{}", stats.output_records)?;
    writeln!(writer, "output_bases\t{}", stats.output_bases)?;
    writeln!(
        writer,
        "path_validated_records\t{}",
        stats.path_validated_records
    )?;
    writeln!(
        writer,
        "path_validated_bases\t{}",
        stats.path_validated_bases
    )?;
    writeln!(writer, "candidate_records\t{}", inference.transcripts.len())?;
    writeln!(
        writer,
        "terminal_extension_iterations\t{}",
        config.terminal_extension_iterations
    )?;
    writeln!(
        writer,
        "terminal_extended_records\t{}",
        stats.terminal_extended_records
    )?;
    writeln!(
        writer,
        "terminal_extended_bases\t{}",
        stats.terminal_extended_bases
    )?;
    writeln!(
        writer,
        "paired_terminal_extension_rounds\t{}",
        config.paired_terminal_extension_rounds
    )?;
    writeln!(
        writer,
        "paired_terminal_extension_min_mate_kmers\t{}",
        config.paired_terminal_extension_min_mate_kmers
    )?;
    writeln!(
        writer,
        "paired_terminal_extended_records\t{}",
        stats.paired_terminal_extended_records
    )?;
    writeln!(
        writer,
        "paired_terminal_extended_bases\t{}",
        stats.paired_terminal_extended_bases
    )?;
    writeln!(
        writer,
        "paired_terminal_preserved_parent_records\t{}",
        stats.paired_terminal_preserved_parent_records
    )?;
    writeln!(writer, "temporary_bytes\t{temporary_bytes}")?;
    writeln!(writer, "count_ms\t{}", stats.count_ms)?;
    writeln!(
        writer,
        "count_initial_ingest_ms\t{}",
        stats.count_initial_ingest_ms
    )?;
    writeln!(
        writer,
        "count_initial_finish_ms\t{}",
        stats.count_initial_finish_ms
    )?;
    writeln!(
        writer,
        "count_low_correction_ingest_ms\t{}",
        stats.count_low_correction_ingest_ms
    )?;
    writeln!(
        writer,
        "count_low_correction_finish_ms\t{}",
        stats.count_low_correction_finish_ms
    )?;
    writeln!(
        writer,
        "count_primary_correction_ingest_ms\t{}",
        stats.count_primary_correction_ingest_ms
    )?;
    writeln!(
        writer,
        "count_primary_correction_finish_ms\t{}",
        stats.count_primary_correction_finish_ms
    )?;
    writeln!(writer, "count_other_ms\t{}", stats.count_other_ms)?;
    writeln!(writer, "graph_ms\t{}", stats.graph_ms)?;
    writeln!(
        writer,
        "graph_accumulated_proposal_ms\t{}",
        stats.graph_accumulated_proposal_ms
    )?;
    writeln!(
        writer,
        "graph_primary_dbg_ms\t{}",
        stats.graph_primary_dbg_ms
    )?;
    writeln!(writer, "graph_weak_tip_ms\t{}", stats.graph_weak_tip_ms)?;
    writeln!(writer, "observed_edge_ms\t{}", stats.observed_edge_ms)?;
    writeln!(writer, "graph_unitig_ms\t{}", stats.graph_unitig_ms)?;
    writeln!(writer, "graph_other_ms\t{}", stats.graph_other_ms)?;
    writeln!(writer, "evidence_ms\t{}", stats.evidence_ms)?;
    writeln!(
        writer,
        "bcec_audit_observe_ms\t{}",
        stats.bcec_audit_observe_ms
    )?;
    writeln!(
        writer,
        "bcec_audit_finalize_ms\t{}",
        stats.bcec_audit_finalize_ms
    )?;
    writeln!(writer, "bcec_audit_ms\t{}", stats.bcec_audit_ms)?;
    writeln!(
        writer,
        "bcec_audit_observe_nested_in_evidence\t{}",
        config.bcec_audit.is_some()
    )?;
    writeln!(
        writer,
        "bcec_audit_observe_timing\t{}",
        if config.bcec_audit.is_some() {
            "cumulative_worker_time"
        } else {
            "disabled"
        }
    )?;
    writeln!(
        writer,
        "read_store_observe_ms\t{}",
        stats.read_store_observe_ms
    )?;
    writeln!(
        writer,
        "read_store_finalize_ms\t{}",
        stats.read_store_finalize_ms
    )?;
    writeln!(writer, "read_store_ms\t{}", stats.read_store_ms)?;
    writeln!(writer, "active_region_ms\t{}", stats.active_region_ms)?;
    writeln!(
        writer,
        "active_region_apply_ms\t{}",
        stats.active_region_apply_ms
    )?;
    writeln!(writer, "inference_ms\t{}", stats.inference_ms)?;
    writeln!(
        writer,
        "terminal_extension_ms\t{}",
        stats.terminal_extension_ms
    )?;
    writeln!(
        writer,
        "paired_terminal_extension_ms\t{}",
        stats.paired_terminal_extension_ms
    )?;
    writeln!(writer, "overlap_stitch_ms\t{}", stats.overlap_stitch_ms)?;
    writeln!(writer, "multi_k_rescue_ms\t{}", stats.multi_k_rescue_ms)?;
    writeln!(writer, "adaptive_high_k_ms\t{}", stats.adaptive_high_k_ms)?;
    writeln!(
        writer,
        "adaptive_high_merge_ms\t{}",
        stats.adaptive_high_merge_ms
    )?;
    writeln!(writer, "total_ms\t{}", stats.total_ms)?;
    if repair.audit.is_some() {
        let local = &repair_run.stats;
        writeln!(
            writer,
            "local_repair_proposal_k\t{}",
            repair
                .proposal_k
                .unwrap_or(if config.accumulated_low_k > 0 {
                    config.accumulated_low_k
                } else {
                    config.k
                })
        )?;
        writeln!(
            writer,
            "local_repair_max_candidate_bytes\t{}",
            repair.max_candidate_bytes.unwrap_or(128 * 1024 * 1024)
        )?;
        writeln!(
            writer,
            "local_repair_schema_version\t{}",
            local_repair::LOCAL_REPAIR_SCHEMA_VERSION
        )?;
        writeln!(
            writer,
            "local_repair_mode\t{}",
            if repair.apply { "apply" } else { "audit" }
        )?;
        writeln!(writer, "local_repair_stage\tbefore_first_primary_threading")?;
        writeln!(
            writer,
            "local_repair_terminal_regions\t{}",
            local.terminal_regions
        )?;
        writeln!(
            writer,
            "local_repair_unique_context_regions\t{}",
            local.unique_context_regions
        )?;
        writeln!(
            writer,
            "local_repair_queried_regions\t{}",
            local.queried_regions
        )?;
        writeln!(
            writer,
            "local_repair_candidate_pair_refs\t{}",
            local.candidate_pair_refs
        )?;
        writeln!(
            writer,
            "local_repair_retained_candidate_bytes\t{}",
            local.retained_candidate_bytes
        )?;
        writeln!(
            writer,
            "local_repair_seed_posting_scan_upper_bound\t{}",
            local.seed_posting_scan_upper_bound
        )?;
        writeln!(
            writer,
            "local_repair_decoded_pages\t{}",
            local.decoded_pages
        )?;
        writeln!(writer, "local_repair_local_paths\t{}", local.local_paths)?;
        writeln!(
            writer,
            "local_repair_certified_bridges\t{}",
            local.certified_bridges
        )?;
        writeln!(
            writer,
            "local_repair_applied_bridges\t{}",
            repair_run.applied
        )?;
        writeln!(
            writer,
            "local_repair_budget_exceeded_regions\t{}",
            local.budget_exceeded_regions
        )?;
        writeln!(
            writer,
            "local_repair_ambiguous_regions\t{}",
            local.ambiguous_regions
        )?;
        writeln!(writer, "local_repair_audit_ms\t{}", repair_run.audit_ms)?;
        writeln!(writer, "local_repair_apply_ms\t{}", repair_run.apply_ms)?;
        writeln!(writer, "local_repair_timing_nested_in_evidence\tfalse")?;
    }
    if fragment_validation.audit.is_some() {
        writeln!(writer, "fragment_validation_mode\taudit")?;
        writeln!(
            writer,
            "fragment_validation_stage\tafter_final_candidate_sequence_changes"
        )?;
        writeln!(writer, "fragment_validation_ms\t{}", fragment_run.audit_ms)?;
        writeln!(
            writer,
            "fragment_validation_timing_nested_in_inference\tfalse"
        )?;
        fragment_validation::write_fragment_validation_summary(
            &mut writer,
            fragment_run
                .stats
                .as_ref()
                .expect("completed fragment audit"),
        )?;
    }
    if repair.weak_tip_regions.is_some() {
        writeln!(writer, "weak_tip_snapshot_max_bases\t{}", 8 * 1024 * 1024)?;
        writeln!(
            writer,
            "weak_tip_snapshot_scope\tprimary_pre_prune_only_count_filter_not_measured"
        )?;
        writeln!(
            writer,
            "weak_tip_snapshot_regions\t{}",
            repair_run.weak_tip_regions
        )?;
        writeln!(
            writer,
            "weak_tip_snapshot_ms\t{}",
            repair_run.weak_tip_snapshot_ms
        )?;
        writeln!(writer, "weak_tip_snapshot_nested_in_graph\ttrue")?;
    }
    if let Some(run) = primary_evidence_run {
        writeln!(
            writer,
            "primary_evidence_correction\tgraph_count_spectral_model"
        )?;
        writeln!(
            writer,
            "primary_evidence_correction_scope\tprimary_short_reads_only"
        )?;
        writeln!(
            writer,
            "primary_evidence_correction_input\traw_input_replay"
        )?;
        writeln!(
            writer,
            "primary_evidence_correction_output\tcorrected_read_view"
        )?;
        writeln!(
            writer,
            "primary_evidence_correction_raw_store_changed\tfalse"
        )?;
        writeln!(
            writer,
            "primary_evidence_correction_is_raw_fragment_certificate\tfalse"
        )?;
        writeln!(
            writer,
            "primary_evidence_correction_min_gain\t{}",
            config.correction_min_gain
        )?;
        writeln!(
            writer,
            "primary_evidence_correction_min_solid_windows\t{}",
            config.correction_min_solid_windows
        )?;
        writeln!(writer, "primary_evidence_correction_reads\t{}", run.reads)?;
        writeln!(writer, "primary_evidence_correction_bases\t{}", run.bases)?;
        writeln!(
            writer,
            "primary_evidence_correction_corrected_reads\t{}",
            run.corrected_reads
        )?;
        writeln!(
            writer,
            "primary_evidence_correction_corrected_bases\t{}",
            run.corrected_bases
        )?;
        if thread_gap_options.is_some() {
            writeln!(
                writer,
                "primary_evidence_correction_thread_gap_input\tcorrected_read_view"
            )?;
        }
    }
    if let Some(options) = thread_gap_options {
        writeln!(
            writer,
            "thread_gap_resolution\texact_internal_primary_read_gaps"
        )?;
        writeln!(writer, "thread_gap_scope\tprimary_short_read_evidence_only")?;
        writeln!(writer, "thread_gap_is_full_read_certificate\tfalse")?;
        writeln!(
            writer,
            "thread_gap_max_walk_states\t{}",
            options.max_walk_states
        )?;
        writeln!(
            writer,
            "thread_gap_max_gap_bases\t{}",
            options.max_gap_bases
        )?;
        writeln!(
            writer,
            "thread_gap_max_path_unitigs\t{}",
            options.max_path_unitigs
        )?;
        writeln!(writer, "thread_gap_reads\t{}", thread_gap_run.reads)?;
        writeln!(
            writer,
            "thread_gap_reads_with_resolved_gap\t{}",
            thread_gap_run.reads_with_resolved_gap
        )?;
        writeln!(
            writer,
            "thread_gap_reads_with_increased_span\t{}",
            thread_gap_run.reads_with_increased_span
        )?;
        writeln!(
            writer,
            "thread_gap_reads_with_decreased_span\t{}",
            thread_gap_run.reads_with_decreased_span
        )?;
        let stats = &thread_gap_run.stats;
        for (name, value) in [
            ("attempted_gaps", stats.attempted_gaps),
            ("resolved_gaps", stats.resolved_gaps),
            ("missing_gaps", stats.missing_gaps),
            ("ambiguous_gaps", stats.ambiguous_gaps),
            ("budget_exceeded_gaps", stats.budget_exceeded_gaps),
            ("coordinate_rejected_gaps", stats.coordinate_rejected_gaps),
            (
                "unphased_zero_progress_gaps",
                stats.unphased_zero_progress_gaps,
            ),
            ("zero_progress_states", stats.zero_progress_states),
            ("walk_states", stats.walk_states),
            ("recovered_unitigs", stats.recovered_unitigs),
            ("legacy_read_bases", stats.legacy_read_bases),
            ("refined_read_bases", stats.refined_read_bases),
        ] {
            writeln!(writer, "thread_gap_{name}\t{value}")?;
        }
    }
    if let Some(options) = low_k_thread_gap_options {
        writeln!(
            writer,
            "low_k_thread_gap_resolution\texact_internal_low_k_read_gaps"
        )?;
        writeln!(
            writer,
            "low_k_thread_gap_scope\tlow_k_short_read_rescue_evidence_only"
        )?;
        writeln!(writer, "low_k_thread_gap_input\traw_input_replay")?;
        writeln!(
            writer,
            "low_k_thread_gap_read_view\t{}",
            if low_k_evidence_run.is_some() {
                "graph_count_correction_overlay"
            } else {
                "raw_read_view"
            }
        )?;
        writeln!(writer, "low_k_thread_gap_k\t{}", config.accumulated_low_k)?;
        writeln!(
            writer,
            "low_k_thread_gap_graph_spectral_correction\t{}",
            config.spectral_correction
        )?;
        writeln!(writer, "low_k_thread_gap_is_full_read_certificate\tfalse")?;
        writeln!(
            writer,
            "low_k_thread_gap_is_raw_fragment_certificate\tfalse"
        )?;
        writeln!(
            writer,
            "low_k_thread_gap_max_walk_states\t{}",
            options.max_walk_states
        )?;
        writeln!(
            writer,
            "low_k_thread_gap_max_gap_bases\t{}",
            options.max_gap_bases
        )?;
        writeln!(
            writer,
            "low_k_thread_gap_max_path_unitigs\t{}",
            options.max_path_unitigs
        )?;
        writeln!(
            writer,
            "low_k_thread_gap_reads\t{}",
            low_k_thread_gap_run.reads
        )?;
        writeln!(
            writer,
            "low_k_thread_gap_reads_with_resolved_gap\t{}",
            low_k_thread_gap_run.reads_with_resolved_gap
        )?;
        writeln!(
            writer,
            "low_k_thread_gap_reads_with_increased_span\t{}",
            low_k_thread_gap_run.reads_with_increased_span
        )?;
        writeln!(
            writer,
            "low_k_thread_gap_reads_with_decreased_span\t{}",
            low_k_thread_gap_run.reads_with_decreased_span
        )?;
        let stats = &low_k_thread_gap_run.stats;
        for (name, value) in [
            ("attempted_gaps", stats.attempted_gaps),
            ("resolved_gaps", stats.resolved_gaps),
            ("missing_gaps", stats.missing_gaps),
            ("ambiguous_gaps", stats.ambiguous_gaps),
            ("budget_exceeded_gaps", stats.budget_exceeded_gaps),
            ("coordinate_rejected_gaps", stats.coordinate_rejected_gaps),
            (
                "unphased_zero_progress_gaps",
                stats.unphased_zero_progress_gaps,
            ),
            ("zero_progress_states", stats.zero_progress_states),
            ("walk_states", stats.walk_states),
            ("recovered_unitigs", stats.recovered_unitigs),
            ("legacy_read_bases", stats.legacy_read_bases),
            ("refined_read_bases", stats.refined_read_bases),
        ] {
            writeln!(writer, "low_k_thread_gap_{name}\t{value}")?;
        }
    }
    writer.flush()?;
    Ok(())
}

fn validate_thread_gap_config(config: &ThreadGapConfig) -> Result<Option<ThreadGapOptions>> {
    if config.max_walk_states.is_some() && !config.resolve_primary {
        bail!("thread-gap walk budget requires primary gap resolution");
    }
    if config.max_walk_states == Some(0) {
        bail!("thread-gap walk budget must be positive");
    }
    Ok(config.resolve_primary.then(|| ThreadGapOptions {
        max_walk_states: config
            .max_walk_states
            .unwrap_or(ThreadGapOptions::default().max_walk_states),
        ..ThreadGapOptions::default()
    }))
}

fn validate_low_k_thread_gap_config(
    config: &Config,
    threading: &LowKThreadGapConfig,
) -> Result<Option<ThreadGapOptions>> {
    if threading.max_walk_states.is_some() && !threading.resolve {
        bail!("low-k thread-gap walk budget requires low-k gap resolution");
    }
    if threading.max_walk_states == Some(0) {
        bail!("low-k thread-gap walk budget must be positive");
    }
    if threading.resolve && (!config.multi_k_rescue || config.accumulated_low_k == 0) {
        bail!("low-k gap resolution requires an accumulated low-k rescue graph");
    }
    Ok(threading.resolve.then(|| ThreadGapOptions {
        max_walk_states: threading
            .max_walk_states
            .unwrap_or(ThreadGapOptions::default().max_walk_states),
        ..ThreadGapOptions::default()
    }))
}

fn validate_recovery_refinements(
    config: &Config,
    recovery: &RecoveryRefinementConfig,
) -> Result<()> {
    if recovery.correct_low_k_evidence && (!config.multi_k_rescue || !config.spectral_correction) {
        bail!("low-k evidence correction requires enabled multi-k rescue and spectral correction");
    }
    if recovery.protect_fragment_supported_weak_tips || recovery.weak_tip_audit.is_some() {
        if config.read_store.is_none() || config.right.is_none() || config.max_weak_tip_kmers == 0 {
            bail!("weak-tip support requires a paired read store and enabled weak-tip pruning");
        }
        if config.max_pair_fragment_bases < 2 * config.k {
            bail!("weak-tip support requires a fragment/context bound of at least twice primary k");
        }
        if config.rescue_min_mean_quality > 60 {
            bail!("weak-tip support minimum base quality must be at most 60");
        }
    }
    Ok(())
}

fn validate_local_repair_config(config: &Config, repair: &LocalRepairConfig) -> Result<()> {
    if repair.proposal_k.is_some() || repair.max_candidate_bytes.is_some() {
        if repair.audit.is_none() {
            bail!("local graph repair proposal/budget options require an audit output");
        }
    }
    if let Some(k) = repair.proposal_k {
        mintx_kmer::validate_k(k)?;
        if k > config.k {
            bail!("local graph repair proposal k must not exceed primary k");
        }
    }
    if repair.max_candidate_bytes == Some(0) {
        bail!("local graph repair candidate byte budget must be positive");
    }
    if repair.apply && repair.audit.is_none() {
        bail!("local graph repair application requires an audit output");
    }
    if repair.audit.is_some() && (config.read_store.is_none() || config.right.is_none()) {
        bail!("local graph repair requires a paired read store");
    }
    Ok(())
}

fn validate_fragment_validation_config(
    config: &Config,
    fragment: &FragmentValidationConfig,
) -> Result<()> {
    if (fragment.max_candidate_bytes.is_some()
        || fragment.max_alignment_cells.is_some()
        || fragment.max_context_index_bytes.is_some()
        || fragment.max_sites.is_some()
        || fragment.max_candidate_pair_refs.is_some())
        && fragment.audit.is_none()
    {
        bail!("fragment validation budget options require an audit output");
    }
    if fragment.max_candidate_bytes == Some(0)
        || fragment.max_alignment_cells == Some(0)
        || fragment.max_context_index_bytes == Some(0)
        || fragment.max_sites == Some(0)
        || fragment.max_candidate_pair_refs == Some(0)
    {
        bail!("fragment validation budgets must be positive");
    }
    if let Some(cells) = fragment.max_alignment_cells {
        usize::try_from(cells).context("fragment alignment cell budget exceeds this platform")?;
    }
    if fragment.audit.is_some() && (config.read_store.is_none() || config.right.is_none()) {
        bail!("fragment validation requires a paired read store");
    }
    Ok(())
}

fn tier_output_paths(prefix: &Path) -> [PathBuf; 5] {
    [
        "all",
        ConfidenceTier::High.as_str(),
        ConfidenceTier::Discovery.as_str(),
        ConfidenceTier::Fragment.as_str(),
        "path-validated",
    ]
    .map(|tier| mintx_io::paths::append_suffix(prefix, &format!(".{tier}.fa")))
}

fn validate_run_paths(
    config: &Config,
    repair: &LocalRepairConfig,
    fragment: &FragmentValidationConfig,
    recovery: &RecoveryRefinementConfig,
    threshold_audit: Option<&Path>,
) -> Result<()> {
    let mut inputs = vec![
        ("left input", Some(config.left.as_path())),
        ("right input", config.right.as_deref()),
    ];
    inputs.extend(
        config
            .long_reads
            .iter()
            .map(|p| ("long-read input", Some(p.as_path()))),
    );
    let tiers = config.tier_prefix.as_deref().map(tier_output_paths);
    let mut outputs = vec![
        ("assembly output", Some(config.output.as_path())),
        ("report output", config.report.as_deref()),
        ("confidence output", config.confidence.as_deref()),
        ("GFA output", config.gfa.as_deref()),
        ("BCEC audit", config.bcec_audit.as_deref()),
        ("active-region output", config.active_regions.as_deref()),
        ("local-repair audit", repair.audit.as_deref()),
        ("weak-tip snapshot", repair.weak_tip_regions.as_deref()),
        ("fragment-validation audit", fragment.audit.as_deref()),
        ("weak-tip-support audit", recovery.weak_tip_audit.as_deref()),
        ("threshold audit", threshold_audit),
    ];
    if let Some(paths) = &tiers {
        outputs.extend(paths.iter().map(|p| ("tier output", Some(p.as_path()))));
    }
    outputs.push(("low-k GFA", config.low_k_gfa.as_deref()));
    mintx_io::paths::validate_paths(
        &inputs,
        &outputs,
        config.read_store.as_deref().map(|p| ("read store", p)),
    )
}

fn ensure_parent(path: &Path) -> Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            create_dir_all(parent)?;
        }
    }
    Ok(())
}

fn create_new_temporary_file(path: &Path, temporary_kind: &str) -> Result<(PathBuf, File)> {
    for attempt in 0..1024_u32 {
        let mut name = path.as_os_str().to_os_string();
        name.push(format!(
            ".tmp.{}.{temporary_kind}.{attempt}",
            std::process::id()
        ));
        let temporary = PathBuf::from(name);
        match OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&temporary)
        {
            Ok(file) => return Ok((temporary, file)),
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(error) => {
                return Err(error).with_context(|| {
                    format!(
                        "failed to create {temporary_kind} temporary file {}",
                        temporary.display()
                    )
                });
            }
        }
    }
    bail!(
        "failed to allocate a unique {temporary_kind} temporary file beside {}",
        path.display()
    )
}

struct TemporaryPathGuard {
    path: PathBuf,
    committed: bool,
}

impl TemporaryPathGuard {
    fn new(path: PathBuf) -> Self {
        Self {
            path,
            committed: false,
        }
    }

    fn path(&self) -> &Path {
        &self.path
    }

    fn commit(&mut self) {
        self.committed = true;
    }
}

impl Drop for TemporaryPathGuard {
    fn drop(&mut self) {
        if !self.committed {
            let _ = remove_file(&self.path);
        }
    }
}

#[cfg(test)]
mod low_terminal_mask_tests;

#[cfg(test)]
mod terminal_end_index_tests;

#[cfg(test)]
mod tests {
    use std::fs;

    use mintx_cdbg::{spectrum_from_counts, BidirectedGraph, GraphOptions, UnitigGraph};
    use mintx_infer::Transcript;

    use super::*;

    #[test]
    fn initial_correction_keys_preserve_membership_metadata_and_retry_counts() {
        let root = std::env::temp_dir().join(format!("mintx-initial-keys-{}", std::process::id()));
        let sequence = low_k_thread_dna(97, 471);
        for k in [3, 23, 27, 29, 32, 33, 63] {
            let count = |threads| {
                let mut counter = ExactBucketCounter::new(CountOptions {
                    k,
                    threads,
                    buckets: 7,
                    min_count: 3,
                    rescue_min_count: 2,
                    rescue_min_anchor_count: 1,
                    rescue_min_mean_quality: 50,
                    max_records_in_memory: if threads == 1 { 1000 } else { 17 },
                    work_dir: root.clone(),
                    ..Default::default()
                })
                .unwrap();
                for (i, window) in sequence.windows(k).take(20).enumerate() {
                    for _ in 0..[1, 2, 3, 5, 7][i % 5] {
                        counter
                            .ingest_window_evidence(window, &[55], Some(&[i % 2 == 0]))
                            .unwrap();
                    }
                }
                counter.ingest(&vec![b'N'; k], None).unwrap();
                counter
            };
            let full = count(1).finish().unwrap();
            assert!(full.entries.iter().any(|e| e.count < 5));
            assert!(full.entries.iter().any(|e| e.count >= 5));
            for threads in [1, 3] {
                for (keys_only, threshold) in [
                    (false, Some(5)),
                    (true, None),
                    (true, Some(5)),
                    (true, Some(u32::MAX)),
                ] {
                    let initial = finish_initial(count(threads), k, keys_only, threshold).unwrap();
                    assert_eq!(initial.len(), full.entries.len());
                    assert_eq!(initial.spectrum.observations, full.observations);
                    assert_eq!(initial.spectrum.invalid_windows, full.invalid_windows);
                    assert_eq!(initial.spectrum.temporary_bytes, full.temporary_bytes);
                    if !keys_only {
                        assert!(initial.keys.is_none() && initial.retry_keys.is_none());
                        assert_eq!(initial.spectrum.entries, full.entries);
                        continue;
                    }
                    assert_eq!(initial.spectrum.entries.capacity(), 0);
                    let keys = initial.keys.unwrap();
                    assert_eq!(matches!(&keys, CorrectionKeys::Narrow(_)), k <= 32);
                    let solid = keys.into_index(k).unwrap();
                    assert!(full.entries.iter().all(|entry| solid.contains(entry.bits)));
                    assert_eq!(initial.retry_keys.is_some(), threshold.is_some());
                    if let Some(threshold) = threshold {
                        let eligible = initial.retry_keys.unwrap();
                        assert_eq!(
                            eligible.len(),
                            full.entries.iter().filter(|e| e.count >= threshold).count()
                        );
                        let retry = eligible.into_index(k).unwrap();
                        for entry in &full.entries {
                            assert_eq!(retry.contains(entry.bits), entry.count >= threshold);
                        }
                    }
                }
            }
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn adaptive_retry_uses_the_same_eligible_keys_for_full_and_sparse_recounts() {
        let root = std::env::temp_dir().join(format!("mintx-initial-retry-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let common = String::from_utf8(low_k_thread_dna(90, 471)).unwrap();
        let rare = String::from_utf8(low_k_thread_dna(90, 812)).unwrap();
        for sparse in [false, true] {
            let mut config = low_k_thread_test_config(&root);
            config.threads = 4;
            config.spectral_correction = true;
            config.adaptive_solid = true;
            config.adaptive_solid_correction_rate = 0.0;
            config.sparse_correction_recount = sparse;
            let mut reads = String::new();
            for i in 0..10 {
                let read = if i < 7 { &common } else { &rare };
                reads.push_str(&format!("@r{i}\n{read}\n+\n{}\n", "I".repeat(read.len())));
            }
            fs::write(&config.left, reads).unwrap();
            let expected = common.len() + 1 - config.k;
            let stats = run(config).unwrap();
            assert!(stats.adaptive_triggered);
            assert_eq!(stats.effective_min_count, 5);
            assert_eq!(stats.solid_kmers_before_correction, expected);
            assert_eq!(stats.adaptive_filtered_kmers, expected);
            assert_eq!(stats.accumulated_low_kmers, 2 * (common.len() + 1 - 23));
        }
        fs::remove_dir_all(root).unwrap();
    }

    pub(super) fn low_k_thread_test_config(root: &Path) -> Config {
        Config {
            left: root.join("left.fq"),
            right: None,
            long_reads: Vec::new(),
            output: root.join("assembly.fa"),
            report: Some(root.join("report.tsv")),
            confidence: Some(root.join("confidence.tsv")),
            tier_prefix: Some(root.join("tier")),
            gfa: Some(root.join("graph.gfa")),
            low_k_gfa: None,
            bcec_audit: None,
            bcec_insert_bin: 16,
            read_store: None,
            active_regions: None,
            apply_active_regions: false,
            read_store_seed_k: 15,
            read_store_syncmer_s: 7,
            read_store_page_bytes: 32 * 1024,
            read_store_max_read_len: 1000,
            work_dir: root.join("work"),
            k: 27,
            min_len: 27,
            min_count: 3,
            rescue_min_count: 3,
            rescue_min_mean_quality: 30,
            buckets: 2,
            threads: 1,
            max_bucket_records: 1000,
            keep_temps: false,
            revcomp_left: false,
            revcomp_right: true,
            max_pair_bridge_hops: 16,
            max_pair_bridge_bases: 1000,
            max_pair_fragment_bases: 700,
            max_weak_tip_kmers: 0,
            observed_edges: false,
            dominant_edge_min_support: 2,
            dominant_edge_ratio: 1.5,
            coverage_fallback_min: 0.0,
            coverage_fallback_ratio: 2.0,
            max_extension_unitigs: 256,
            max_path_variants: 1,
            whole_path_witness: false,
            accumulated_low_k: 23,
            accumulated_min_unitig_coverage: 3.0,
            accumulated_max_novel_run: 16,
            multi_k_rescue: true,
            multi_k_rescue_min_read_support: 8,
            multi_k_rescue_min_pair_support: 4,
            multi_k_boundary_min_pair_support: 0,
            adaptive_high_k: 0,
            adaptive_high_k_min_pair_support: 4,
            component_flow: false,
            component_flow_min_coverage: 1.0,
            component_flow_max_paths: 64,
            component_flow_max_non_dominant: 6,
            component_flow_max_unsupported: 4,
            joint_path_cover: false,
            joint_path_cover_min_unique_support: 2,
            fragment_competitive_prune: false,
            fragment_prune_min_abundance: 1e-10,
            reciprocal_overlap_stitch: false,
            overlap_stitch_min_overlap: 100,
            overlap_stitch_max_overlap: 1000,
            overlap_stitch_min_novel: 100,
            spectral_correction: false,
            corrected_min_count: 3,
            correction_min_gain: 2,
            correction_min_solid_windows: 2,
            correction_max_weak_run: 64,
            correction_anchor_quality: 60,
            correction_rescue_mean_quality: 50,
            correction_rescue_min_anchor_count: 0,
            sparse_correction_recount: false,
            adaptive_solid: false,
            adaptive_solid_correction_rate: 0.2,
            adaptive_solid_min_count: 5,
            primary_min_confidence: 0.0,
            discovery_min_read_support: 0,
            discovery_min_pair_support: 0,
            terminal_extension_iterations: 0,
            terminal_extension_min_support: 2,
            terminal_extension_dominance: 3.0,
            terminal_extension_max_bases: 100,
            paired_terminal_extension_rounds: 0,
            paired_terminal_extension_min_mate_kmers: 2,
        }
    }

    #[test]
    fn dual_counter_pipeline_preserves_order_and_propagates_reader_errors() {
        let root = std::env::temp_dir().join(format!("mintx-dual-count-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let mut config = low_k_thread_test_config(&root);
        let right = root.join("right.fa");
        config.right = Some(right.clone());
        let mut fastq = String::new();
        for i in 0..1301 {
            let seq = if i % 3 == 0 {
                "ACNTACGGTCA"
            } else {
                "GTATACCAT"
            };
            let qual = char::from(33 + (i % 60) as u8)
                .to_string()
                .repeat(seq.len());
            fastq.push_str(&format!("@{i}\n{seq}\n+\n{qual}\n"));
        }
        fs::write(&config.left, &fastq).unwrap();
        fs::write(&right, ">r\nGGTCAACAGGAT\n".repeat(293)).unwrap();
        let counter = |work_dir: PathBuf, k| {
            ExactBucketCounter::new(CountOptions {
                k,
                work_dir,
                buckets: 1,
                keep_temps: true,
                ..Default::default()
            })
            .unwrap()
        };
        let mut reference = None;
        for threads in [1, 2, 3, 8] {
            config.threads = threads;
            let primary_dir = root.join(format!("primary-{threads}"));
            let low_dir = root.join(format!("low-{threads}"));
            let mut primary = counter(primary_dir.clone(), 7);
            let mut low = counter(low_dir.clone(), 5);
            let totals = if threads == 1 {
                let (mut records, mut bases, mut qualities) = (0, 0, 0);
                for (path, reverse) in [(&config.left, false), (&right, true)] {
                    ingest_path(
                        path,
                        reverse,
                        &mut primary,
                        Some(&mut low),
                        &mut records,
                        &mut bases,
                        &mut qualities,
                    )
                    .unwrap();
                }
                (records, bases, qualities)
            } else {
                ingest_initial_dual_counters(&config, &mut primary, &mut low).unwrap()
            };
            // A single retained bucket records the complete observation order.
            let finish = |counter: ExactBucketCounter, dir: PathBuf| {
                let spectrum = counter.finish().unwrap();
                let run = fs::read_dir(dir).unwrap().next().unwrap().unwrap().path();
                let bytes = fs::read(run.join("bucket-00000.obs")).unwrap();
                (
                    spectrum.entries,
                    spectrum.invalid_windows,
                    spectrum.observations,
                    bytes,
                )
            };
            let actual = (totals, finish(primary, primary_dir), finish(low, low_dir));
            if let Some(expected) = &reference {
                assert_eq!(&actual, expected, "threads={threads}");
            } else {
                reference = Some(actual);
            }
        }
        fastq.push_str("@broken\nAACCG\n+\nI\n");
        fs::write(&config.left, fastq).unwrap();
        for threads in [2, 3] {
            config.threads = threads;
            let error = ingest_initial_dual_counters(
                &config,
                &mut counter(root.clone(), 7),
                &mut counter(root.clone(), 5),
            )
            .unwrap_err();
            assert!(error.to_string().contains("quality"), "{error}");
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn weak_tip_recovery_requirements_fail_before_input_io() {
        let root =
            std::env::temp_dir().join(format!("mintx-weak-tip-invalid-{}", std::process::id()));
        let mut config = low_k_thread_test_config(&root);
        config.max_weak_tip_kmers = 16;
        let error = run_with_recovery_refinements(
            config,
            LocalRepairConfig::default(),
            FragmentValidationConfig::default(),
            ThreadGapConfig::default(),
            PrimaryEvidenceCorrectionConfig::default(),
            LowKThreadGapConfig::default(),
            RecoveryRefinementConfig {
                protect_fragment_supported_weak_tips: true,
                ..Default::default()
            },
        )
        .unwrap_err();
        assert!(error.to_string().contains("paired read store"), "{error}");
        assert!(!root.exists());
    }

    #[test]
    fn weak_tip_recovery_bounds_fail_before_input_io_for_audit_and_apply() {
        for audit_only in [false, true] {
            for invalid_quality in [false, true] {
                let root = std::env::temp_dir().join(format!(
                    "mintx-weak-tip-bounds-{}-{audit_only}-{invalid_quality}",
                    std::process::id()
                ));
                let mut config = low_k_thread_test_config(&root);
                config.right = Some(root.join("right.fq"));
                config.read_store = Some(root.join("read-store"));
                config.max_weak_tip_kmers = 16;
                if invalid_quality {
                    config.rescue_min_mean_quality = 61;
                } else {
                    config.max_pair_fragment_bases = 2 * config.k - 1;
                }
                let error = run_with_recovery_refinements(
                    config,
                    LocalRepairConfig::default(),
                    FragmentValidationConfig::default(),
                    ThreadGapConfig::default(),
                    PrimaryEvidenceCorrectionConfig::default(),
                    LowKThreadGapConfig::default(),
                    RecoveryRefinementConfig {
                        protect_fragment_supported_weak_tips: !audit_only,
                        weak_tip_audit: audit_only.then(|| root.join("audit.tsv")),
                        ..Default::default()
                    },
                )
                .unwrap_err();
                let expected = if invalid_quality {
                    "quality must be at most 60"
                } else {
                    "at least twice primary k"
                };
                assert!(error.to_string().contains(expected), "{error}");
                assert!(
                    !root.exists(),
                    "invalid recovery created files before rejection"
                );
            }
        }
    }

    #[test]
    fn weak_tip_recovery_bounds_accept_exact_limits_without_changing_default_validation() {
        let root = std::env::temp_dir().join("mintx-weak-tip-boundary-no-input");
        let mut config = low_k_thread_test_config(&root);
        config.right = Some(root.join("right.fq"));
        config.read_store = Some(root.join("read-store"));
        config.max_weak_tip_kmers = 16;
        config.max_pair_fragment_bases = 2 * config.k;
        for quality in [0, 30, 60] {
            config.rescue_min_mean_quality = quality;
            for audit_only in [false, true] {
                validate_recovery_refinements(
                    &config,
                    &RecoveryRefinementConfig {
                        protect_fragment_supported_weak_tips: !audit_only,
                        weak_tip_audit: audit_only.then(|| root.join("audit.tsv")),
                        ..Default::default()
                    },
                )
                .unwrap();
            }
        }
        config.max_pair_fragment_bases = 1;
        config.rescue_min_mean_quality = 93;
        validate_recovery_refinements(&config, &RecoveryRefinementConfig::default()).unwrap();
    }

    #[test]
    fn weak_tip_guard_projection_includes_certified_repair_endpoint_aliases() {
        let k = 27;
        let left = low_k_thread_dna(90, 471);
        let right = low_k_thread_dna(80, 812);
        let counts = left
            .windows(k)
            .chain(right.windows(k))
            .map(|word| (word, 5))
            .collect::<Vec<_>>();
        let spectrum = spectrum_from_counts(&counts, k);
        let mut graph = UnitigGraph::build(
            &BidirectedGraph::from_spectrum(&spectrum, k, GraphOptions::default()).unwrap(),
        )
        .unwrap();
        assert_eq!(graph.store.len(), 2);
        let oriented_sequence = |sequence: &[u8]| {
            (0..graph.store.len())
                .flat_map(|id| {
                    [false, true].map(move |forward| mintx_cdbg::OrientedUnitig { id, forward })
                })
                .find(|node| graph.store.sequence(node.id, node.forward) == sequence)
                .unwrap()
        };
        let from = oriented_sequence(&left);
        let to = oriented_sequence(&right);
        let mut protected = HashSet::new();
        for_each_canonical_kmer(&left[left.len() - k..], k, |_, key| {
            protected.insert(key.bits);
        });
        assert_eq!(
            unitigs_containing_keys(&graph, k, &protected),
            HashSet::from([from.id])
        );
        let mut sequence = left[left.len() - k..].to_vec();
        sequence.extend_from_slice(b"AAG");
        sequence.extend_from_slice(&right[..k]);
        local_repair::apply_terminal_bridges(
            &mut graph,
            k,
            &[local_repair::LocalBridge {
                from,
                to,
                sequence,
                pair_support: 3,
                min_transition_support: 2,
                mean_quality: 40.0,
            }],
        )
        .unwrap();
        assert_eq!(
            unitigs_containing_keys(&graph, k, &protected),
            HashSet::from([from.id, 2])
        );
        assert!(unitigs_containing_keys(&graph, k, &HashSet::new()).is_empty());
        let mut reverse_protected = HashSet::new();
        for_each_canonical_kmer(
            &reverse_complement_sequence(&left[left.len() - k..]),
            k,
            |_, key| {
                reverse_protected.insert(key.bits);
            },
        );
        assert_eq!(protected, reverse_protected);
        assert_eq!(
            unitigs_containing_keys(&graph, k, &reverse_protected),
            HashSet::from([from.id, 2])
        );
    }

    #[test]
    fn low_k_evidence_model_requires_both_graph_count_features() {
        let root = std::env::temp_dir().join("mintx-low-view-no-input");
        let mut config = low_k_thread_test_config(&root);
        let controls = RecoveryRefinementConfig {
            correct_low_k_evidence: true,
            ..Default::default()
        };
        for (multi_k, correction) in [(false, false), (false, true), (true, false)] {
            config.multi_k_rescue = multi_k;
            config.spectral_correction = correction;
            let error = validate_recovery_refinements(&config, &controls).unwrap_err();
            assert!(error
                .to_string()
                .contains("multi-k rescue and spectral correction"));
        }
        config.multi_k_rescue = true;
        config.spectral_correction = true;
        validate_recovery_refinements(&config, &controls).unwrap();
    }

    #[test]
    fn low_k_corrected_short_views_match_count_truth_in_both_orientations_and_workers() {
        let root =
            std::env::temp_dir().join(format!("mintx-low-view-model-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let truth = b"AACCGTTAGGCA";
        let counts = truth.windows(5).map(|word| (word, 5)).collect::<Vec<_>>();
        let spectrum = spectrum_from_counts(&counts, 5);
        let solid = ExactKmerSet::from_spectrum(&spectrum, 5).unwrap();
        let graph = UnitigGraph::build(
            &BidirectedGraph::from_spectrum(&spectrum, 5, GraphOptions::default()).unwrap(),
        )
        .unwrap();
        let fq = |mate: usize, seq: &str| {
            (0..4200)
                .map(|pair| format!("@pair{pair}/{mate}\n{seq}\n+\n?@ABCDEFGHIJ\n"))
                .collect::<String>()
        };
        let mut config = low_k_thread_test_config(&root);
        config.right = Some(root.join("right.fq"));
        config.long_reads = vec![root.join("long.fa")];
        fs::write(&config.long_reads[0], ">long\nAACCGTAAGGCA\n").unwrap();
        let mut expected_config = config.clone();
        expected_config.left = root.join("truth-left.fq");
        expected_config.right = Some(root.join("truth-right.fq"));
        fs::write(&expected_config.left, fq(1, "AACCGTTAGGCA")).unwrap();
        fs::write(
            expected_config.right.as_ref().unwrap(),
            fq(2, "TGCCTAACGGTT"),
        )
        .unwrap();
        let expected = thread_low_k_rescue_evidence(
            &expected_config,
            &graph,
            5,
            None,
            &mut ThreadGapRun::default(),
        )
        .unwrap();
        for reverse_left in [false, true] {
            config.revcomp_left = reverse_left;
            let raw_left = fq(
                1,
                if reverse_left {
                    "TGCCTTACGGTT"
                } else {
                    "AACCGTAAGGCA"
                },
            );
            let raw_right = fq(2, "TGCCTTACGGTT");
            fs::write(&config.left, &raw_left).unwrap();
            fs::write(config.right.as_ref().unwrap(), &raw_right).unwrap();
            for reverse_right in [false, true] {
                config.revcomp_right = reverse_right;
                for gaps in [None, Some(ThreadGapOptions::default())] {
                    for threads in [1, 3] {
                        config.threads = threads;
                        let mut corrected = PrimaryEvidenceCorrectionRun::default();
                        let observed = thread_low_k_rescue_evidence_with_model(
                            &config,
                            &graph,
                            5,
                            gaps,
                            &mut ThreadGapRun::default(),
                            Some(PrimaryEvidenceCorrectionModel {
                                solid: &solid,
                                min_gain: 2,
                                min_solid_windows: 2,
                                reverse_right_for_count: reverse_right,
                            }),
                            &mut corrected,
                        )
                        .unwrap();
                        assert_eq!(
                            corrected,
                            PrimaryEvidenceCorrectionRun {
                                reads: 8400,
                                bases: 100800,
                                corrected_reads: 8400,
                                corrected_bases: 8400,
                            }
                        );
                        assert_eq!(observed.stats, expected.stats);
                        assert_eq!(observed.pair_links, expected.pair_links);
                        assert_eq!(observed.classes.len(), expected.classes.len());
                        for class in &expected.classes {
                            let matched = observed
                                .classes
                                .iter()
                                .find(|other| other.path == class.path)
                                .unwrap();
                            assert_eq!(
                                (
                                    matched.read_support,
                                    matched.pair_support,
                                    matched.long_support
                                ),
                                (class.read_support, class.pair_support, class.long_support)
                            );
                        }
                        assert_eq!(fs::read_to_string(&config.left).unwrap(), raw_left);
                        assert_eq!(
                            fs::read_to_string(config.right.as_ref().unwrap()).unwrap(),
                            raw_right
                        );
                    }
                }
            }
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn weak_tip_audit_rejects_a_hard_link_to_input() {
        let root =
            std::env::temp_dir().join(format!("mintx-weak-tip-alias-{}", std::process::id()));
        std::fs::create_dir_all(&root).unwrap();
        let mut config = low_k_thread_test_config(&root);
        config.right = Some(root.join("right.fq"));
        config.read_store = Some(root.join("read-store"));
        config.max_weak_tip_kmers = 16;
        std::fs::write(&config.left, b"protected raw input").unwrap();
        let audit = root.join("audit.tsv");
        std::fs::hard_link(&config.left, &audit).unwrap();
        let error = validate_run_paths(
            &config,
            &LocalRepairConfig::default(),
            &FragmentValidationConfig::default(),
            &RecoveryRefinementConfig {
                weak_tip_audit: Some(audit),
                ..Default::default()
            },
            None,
        )
        .unwrap_err();
        assert!(error.to_string().contains("aliases left input"), "{error}");
        assert_eq!(std::fs::read(&config.left).unwrap(), b"protected raw input");
        std::fs::remove_dir_all(root).unwrap();
    }

    pub(super) fn low_k_thread_dna(len: usize, mut seed: u64) -> Vec<u8> {
        (0..len)
            .map(|_| {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                b"ACGT"[(seed & 3) as usize]
            })
            .collect()
    }

    fn low_k_thread_native_graph(sequences: &[Vec<u8>]) -> UnitigGraph {
        let counts = sequences
            .iter()
            .flat_map(|s| s.windows(23).map(|w| (w, 5)))
            .collect::<Vec<_>>();
        UnitigGraph::build(
            &BidirectedGraph::from_spectrum(
                &spectrum_from_counts(&counts, 23),
                23,
                GraphOptions::default(),
            )
            .unwrap(),
        )
        .unwrap()
    }

    fn low_k_thread_boundary_fixture() -> (Vec<u8>, UnitigGraph) {
        let sequence = low_k_thread_dna(100, 1313);
        let mut sequences = vec![sequence.clone()];
        for start in 27..33 {
            let mut branch = sequence[start..start + 23].to_vec();
            branch.push(if sequence[start + 23] == b'A' {
                b'C'
            } else {
                b'A'
            });
            branch.extend(low_k_thread_dna(12, start as u64 + 613));
            sequences.push(branch);
        }
        (sequence, low_k_thread_native_graph(&sequences))
    }

    fn low_k_thread_write_reads(path: &Path, reads: &[Vec<u8>], mate: usize) {
        let text = reads
            .iter()
            .enumerate()
            .map(|(i, s)| {
                format!(
                    "@pair{i}/{mate}\n{}\n+\n{}\n",
                    String::from_utf8_lossy(s),
                    "?".repeat(s.len())
                )
            })
            .collect::<String>();
        fs::write(path, text).unwrap();
    }

    fn low_k_thread_evidence_shape(
        e: &EvidenceHypergraph,
    ) -> Vec<(Vec<mintx_cdbg::OrientedUnitig>, u32, u32, u32)> {
        let mut classes = e
            .classes
            .iter()
            .map(|c| {
                (
                    c.path.clone(),
                    c.read_support,
                    c.pair_support,
                    c.long_support,
                )
            })
            .collect::<Vec<_>>();
        classes.sort_unstable();
        classes
    }

    #[test]
    fn low_k_thread_gap_configuration_is_rejected_before_input_io() {
        let root =
            std::env::temp_dir().join(format!("mintx-low-gap-invalid-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let config = low_k_thread_test_config(&root);
        assert!(
            validate_low_k_thread_gap_config(&config, &LowKThreadGapConfig::default())
                .unwrap()
                .is_none()
        );
        let options = validate_low_k_thread_gap_config(
            &config,
            &LowKThreadGapConfig {
                resolve: true,
                max_walk_states: Some(37),
            },
        )
        .unwrap()
        .unwrap();
        assert_eq!(options.max_walk_states, 37);
        assert_eq!(
            options.max_gap_bases,
            ThreadGapOptions::default().max_gap_bases
        );
        assert_eq!(
            options.max_path_unitigs,
            ThreadGapOptions::default().max_path_unitigs
        );
        let mut absent = config.clone();
        absent.multi_k_rescue = false;
        let mut absent_k = absent.clone();
        absent_k.accumulated_low_k = 0;
        for (cfg, options, message) in [
            (
                config.clone(),
                LowKThreadGapConfig {
                    max_walk_states: Some(1),
                    ..Default::default()
                },
                "requires low-k gap resolution",
            ),
            (
                config.clone(),
                LowKThreadGapConfig {
                    resolve: true,
                    max_walk_states: Some(0),
                },
                "must be positive",
            ),
            (
                absent,
                LowKThreadGapConfig {
                    resolve: true,
                    ..Default::default()
                },
                "requires an accumulated low-k rescue graph",
            ),
            (
                absent_k,
                LowKThreadGapConfig {
                    resolve: true,
                    ..Default::default()
                },
                "requires an accumulated low-k rescue graph",
            ),
        ] {
            let error = run_with_low_k_threading_refinements(
                cfg,
                Default::default(),
                Default::default(),
                Default::default(),
                Default::default(),
                options,
            )
            .unwrap_err();
            assert!(error.to_string().contains(message), "{error:#}");
            assert!(!root.exists());
        }
    }

    #[test]
    fn low_k_thread_gap_k23_fr_orientation_and_parallel_tail_match() {
        let root = std::env::temp_dir().join(format!("mintx-low-gap-pairs-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let (mut config, (sequence, graph)) = (
            low_k_thread_test_config(&root),
            low_k_thread_boundary_fixture(),
        );
        let index = PlacementIndex::build(&graph, 23);
        let resolved = index.thread_with_offsets_resolving_gaps(
            &sequence,
            &graph,
            ThreadGapOptions::default(),
        );
        assert_eq!(resolved.stats.refined_read_bases, sequence.len());
        assert!(resolved.stats.legacy_read_bases < sequence.len());
        assert!(resolved.stats.recovered_unitigs > 0);
        let spelled = graph.materialize_path(&resolved.threaded.path, 23).unwrap();
        let end = spelled.len()
            - graph.store.unitigs[resolved.threaded.path.last().unwrap().id].len
            + resolved.threaded.last_unitig_offset
            + 23;
        assert_eq!(
            &spelled[resolved.threaded.first_unitig_offset..end],
            sequence
        );
        let r2 = mintx_kmer::reverse_complement_sequence(&sequence);
        let reversed = reverse_threaded_read(
            index
                .thread_with_offsets_resolving_gaps(&r2, &graph, ThreadGapOptions::default())
                .threaded,
            &graph,
            23,
        );
        assert_eq!(reversed.path, resolved.threaded.path);
        assert_eq!(
            (
                reversed.first_read_offset,
                reversed.last_read_offset,
                reversed.first_unitig_offset,
                reversed.last_unitig_offset
            ),
            (
                resolved.threaded.first_read_offset,
                resolved.threaded.last_read_offset,
                resolved.threaded.first_unitig_offset,
                resolved.threaded.last_unitig_offset
            )
        );
        const PAIRS: usize = 2051;
        config.right = Some(root.join("right.fq"));
        config.revcomp_left = true;
        low_k_thread_write_reads(&config.left, &vec![r2.clone(); PAIRS], 1);
        low_k_thread_write_reads(config.right.as_ref().unwrap(), &vec![r2; PAIRS], 2);
        let mut results = Vec::new();
        for reverse_right in [false, true] {
            for threads in [1, 3] {
                config.revcomp_right = reverse_right;
                config.threads = threads;
                let mut run = ThreadGapRun::default();
                let evidence = thread_low_k_rescue_evidence(
                    &config,
                    &graph,
                    23,
                    Some(ThreadGapOptions::default()),
                    &mut run,
                )
                .unwrap();
                assert_eq!(run.reads, PAIRS * 2);
                assert_eq!(run.stats.refined_read_bases, PAIRS * 200);
                assert_eq!(run.stats.missing_gaps, 0);
                assert!(run.stats.recovered_unitigs >= PAIRS * 2);
                assert!(evidence
                    .classes
                    .iter()
                    .any(|c| c.path == resolved.threaded.path));
                let shape = low_k_thread_evidence_shape(&evidence);
                results.push((
                    run,
                    evidence.stats,
                    evidence.pair_links,
                    evidence.ambiguous_pair_links,
                    shape,
                ));
            }
        }
        for result in &results[1..] {
            assert_eq!(result, &results[0]);
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn low_k_thread_gap_raw_mismatch_does_not_receive_correction_overlay() {
        let root =
            std::env::temp_dir().join(format!("mintx-low-gap-mismatch-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let config = low_k_thread_test_config(&root);
        let sequence = low_k_thread_dna(100, 1617);
        let graph = low_k_thread_native_graph(&[sequence.clone()]);
        assert_eq!(graph.store.len(), 1);
        let mut raw = sequence.clone();
        raw[50] = if raw[50] == b'A' { b'C' } else { b'A' };
        low_k_thread_write_reads(&config.left, &[raw.clone()], 1);
        let mut run = ThreadGapRun::default();
        thread_low_k_rescue_evidence(
            &config,
            &graph,
            23,
            Some(ThreadGapOptions::default()),
            &mut run,
        )
        .unwrap();
        assert_eq!(run.reads, 1);
        assert_eq!(run.stats.missing_gaps, 1);
        assert_eq!(run.stats.legacy_read_bases, 100);
        assert_eq!(run.stats.refined_read_bases, 50);
        assert_eq!(run.reads_with_decreased_span, 1);
        assert_eq!(
            Reader::from_path(&config.left)
                .unwrap()
                .next_record()
                .unwrap()
                .unwrap()
                .seq,
            raw
        );
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn low_k_thread_gap_missing_connection_and_budget_add_no_join_votes() {
        let root =
            std::env::temp_dir().join(format!("mintx-low-gap-missing-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let config = low_k_thread_test_config(&root);
        let sequence = low_k_thread_dna(100, 1819);
        let graph = low_k_thread_native_graph(&[sequence[..50].to_vec(), sequence[50..].to_vec()]);
        assert_eq!(graph.store.len(), 2);
        let components = graph.weak_component_ids();
        assert_ne!(components[0], components[1]);
        low_k_thread_write_reads(&config.left, &[sequence], 1);
        let mut run = ThreadGapRun::default();
        let e = thread_low_k_rescue_evidence(
            &config,
            &graph,
            23,
            Some(ThreadGapOptions::default()),
            &mut run,
        )
        .unwrap();
        assert_eq!(run.stats.missing_gaps, 1);
        assert_eq!(run.stats.resolved_gaps, 0);
        assert!(e
            .classes
            .iter()
            .all(|c| c.path.len() == 1 && c.pair_support == 0));
        let (sequence, graph) = low_k_thread_boundary_fixture();
        low_k_thread_write_reads(&config.left, &[sequence], 1);
        let mut run = ThreadGapRun::default();
        let e = thread_low_k_rescue_evidence(
            &config,
            &graph,
            23,
            Some(ThreadGapOptions {
                max_walk_states: 1,
                ..Default::default()
            }),
            &mut run,
        )
        .unwrap();
        assert!(run.stats.budget_exceeded_gaps > 0);
        assert_eq!(run.stats.resolved_gaps, 0);
        assert_eq!(run.stats.recovered_unitigs, 0);
        assert!(e.classes.iter().all(|c| c.path.len() == 1));
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn low_k_thread_gap_preserves_ambiguous_fr_bridge_competition() {
        let root =
            std::env::temp_dir().join(format!("mintx-low-gap-ambiguous-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let mut config = low_k_thread_test_config(&root);
        let prefix = low_k_thread_dna(60, 2021);
        let suffix = low_k_thread_dna(60, 2223);
        let make = |seed| {
            let mut seq = prefix.clone();
            seq.extend(low_k_thread_dna(40, seed));
            seq.extend(&suffix);
            seq
        };
        let graph = low_k_thread_native_graph(&[make(2425), make(2627)]);
        config.right = Some(root.join("right.fq"));
        config.component_flow = true;
        config.max_path_variants = 2;
        low_k_thread_write_reads(&config.left, &[prefix[..45].to_vec()], 1);
        low_k_thread_write_reads(
            config.right.as_ref().unwrap(),
            &[mintx_kmer::reverse_complement_sequence(&suffix[15..])],
            2,
        );
        let mut off_run = ThreadGapRun::default();
        let old = thread_low_k_rescue_evidence(&config, &graph, 23, None, &mut off_run).unwrap();
        let mut run = ThreadGapRun::default();
        let new = thread_low_k_rescue_evidence(
            &config,
            &graph,
            23,
            Some(ThreadGapOptions::default()),
            &mut run,
        )
        .unwrap();
        assert_eq!(new.stats.ambiguous_pairs, 1);
        assert_eq!(new.stats.uniquely_bridged_pairs, 0);
        assert!(new.pair_links.is_empty());
        assert!(new.classes.iter().all(|c| c.pair_support == 0));
        assert_eq!(new.stats, old.stats);
        assert_eq!(new.ambiguous_pair_links, old.ambiguous_pair_links);
        assert_eq!(
            low_k_thread_evidence_shape(&new),
            low_k_thread_evidence_shape(&old)
        );
        assert_eq!(run.reads, 2);
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn low_k_thread_gap_single_short_read_keeps_long_read_legacy() {
        let root = std::env::temp_dir().join(format!("mintx-low-gap-long-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let mut config = low_k_thread_test_config(&root);
        let (sequence, graph) = low_k_thread_boundary_fixture();
        config.revcomp_left = true;
        low_k_thread_write_reads(
            &config.left,
            &[mintx_kmer::reverse_complement_sequence(&sequence)],
            1,
        );
        config.long_reads = vec![root.join("long.fq")];
        low_k_thread_write_reads(&config.long_reads[0], &[sequence.clone()], 1);
        let index = PlacementIndex::build(&graph, 23);
        let legacy = index.thread_with_offsets(&sequence, &graph);
        let exact = index.thread_with_offsets_resolving_gaps(
            &sequence,
            &graph,
            ThreadGapOptions::default(),
        );
        assert_ne!(legacy.path, exact.threaded.path);
        let mut run = ThreadGapRun::default();
        let e = thread_low_k_rescue_evidence(
            &config,
            &graph,
            23,
            Some(ThreadGapOptions::default()),
            &mut run,
        )
        .unwrap();
        assert_eq!(run.reads, 1);
        assert_eq!(run.stats.refined_read_bases, 100);
        assert_eq!(e.stats.threaded_long_reads, 1);
        assert_eq!(
            e.classes
                .iter()
                .find(|c| c.path == legacy.path)
                .unwrap()
                .long_support,
            1
        );
        assert_eq!(
            e.classes
                .iter()
                .find(|c| c.path == exact.threaded.path)
                .unwrap()
                .long_support,
            0
        );
        assert_eq!(
            e.classes
                .iter()
                .find(|c| c.path == exact.threaded.path)
                .unwrap()
                .read_support,
            1
        );
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn low_k_thread_gap_additive_api_preserves_disabled_outputs_and_separate_report_scope() {
        let root = std::env::temp_dir().join(format!("mintx-low-gap-smoke-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let mut config = low_k_thread_test_config(&root);
        let sequence = low_k_thread_dna(100, 1617);
        let mut wrong = sequence.clone();
        wrong[50] = if wrong[50] == b'A' { b'C' } else { b'A' };
        let mut reads = vec![sequence.clone(); 4];
        reads.extend([wrong.clone(), wrong]);
        low_k_thread_write_reads(&config.left, &reads, 1);
        config.spectral_correction = true;
        config.adaptive_high_k = 37;
        let make = |name: &str| {
            let mut cfg = config.clone();
            cfg.output = root.join(format!("{name}.fa"));
            cfg.report = Some(root.join(format!("{name}-report.tsv")));
            cfg.confidence = Some(root.join(format!("{name}-confidence.tsv")));
            cfg.tier_prefix = Some(root.join(format!("{name}-tier")));
            cfg.gfa = Some(root.join(format!("{name}.gfa")));
            cfg
        };
        let paths = |cfg: &Config| {
            let mut p = vec![
                cfg.output.clone(),
                cfg.confidence.clone().unwrap(),
                cfg.gfa.clone().unwrap(),
            ];
            p.extend(tier_output_paths(cfg.tier_prefix.as_ref().unwrap()));
            p
        };
        let old = make("old-api");
        let old_stats = run_with_primary_evidence_refinements(
            old.clone(),
            Default::default(),
            Default::default(),
            ThreadGapConfig {
                resolve_primary: true,
                ..Default::default()
            },
            PrimaryEvidenceCorrectionConfig { apply: true },
        )
        .unwrap();
        assert!(old_stats.output_records > 0);
        let baseline = paths(&old)
            .into_iter()
            .map(|p| fs::read(p).unwrap())
            .collect::<Vec<_>>();
        assert_eq!(baseline.len(), 8);
        for resolve in [false, true] {
            let cfg = make(if resolve { "low-on" } else { "low-off" });
            let stats = run_with_low_k_threading_refinements(
                cfg.clone(),
                Default::default(),
                Default::default(),
                ThreadGapConfig {
                    resolve_primary: true,
                    ..Default::default()
                },
                PrimaryEvidenceCorrectionConfig { apply: true },
                LowKThreadGapConfig {
                    resolve,
                    max_walk_states: resolve.then_some(20_000),
                },
            )
            .unwrap();
            assert_eq!(stats.output_records, old_stats.output_records);
            let observed = paths(&cfg)
                .into_iter()
                .map(|p| fs::read(p).unwrap())
                .collect::<Vec<_>>();
            assert_eq!(observed, baseline);
            let report = fs::read_to_string(cfg.report.unwrap()).unwrap();
            assert_eq!(report.contains("low_k_thread_gap_"), resolve);
            assert!(report.contains("primary_evidence_correction_corrected_reads\t2\n"));
            assert!(report.contains("thread_gap_reads\t6\n"));
            assert!(report.contains("thread_gap_missing_gaps\t0\n"));
            if resolve {
                for expected in [
                    "low_k_thread_gap_reads\t6\n",
                    "low_k_thread_gap_missing_gaps\t2\n",
                    "low_k_thread_gap_input\traw_input_replay\n",
                    "low_k_thread_gap_read_view\traw_read_view\n",
                    "low_k_thread_gap_scope\tlow_k_short_read_rescue_evidence_only\n",
                    "low_k_thread_gap_is_full_read_certificate\tfalse\n",
                    "low_k_thread_gap_is_raw_fragment_certificate\tfalse\n",
                    "low_k_thread_gap_k\t23\n",
                ] {
                    assert!(report.contains(expected), "{expected}");
                }
                for name in [
                    "attempted_gaps",
                    "resolved_gaps",
                    "missing_gaps",
                    "ambiguous_gaps",
                    "budget_exceeded_gaps",
                    "coordinate_rejected_gaps",
                    "zero_progress_states",
                    "unphased_zero_progress_gaps",
                    "walk_states",
                    "recovered_unitigs",
                    "legacy_read_bases",
                    "refined_read_bases",
                ] {
                    assert!(report.contains(&format!("low_k_thread_gap_{name}\t")));
                }
            }
            let mut keys = std::collections::BTreeSet::new();
            for line in report.lines() {
                assert!(keys.insert(line.split_once('\t').unwrap().0));
            }
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn primary_evidence_correction_restores_read_view_and_original_qualities() {
        let truth = b"AACCGTTAGGCA";
        let counts = truth
            .windows(5)
            .map(|window| (window, 5))
            .collect::<Vec<_>>();
        let solid = ExactKmerSet::from_spectrum(&spectrum_from_counts(&counts, 5), 5).unwrap();
        let model = PrimaryEvidenceCorrectionModel {
            solid: &solid,
            min_gain: 2,
            min_solid_windows: 2,
            reverse_right_for_count: true,
        };
        let mut wrong = truth.to_vec();
        wrong[6] = b'A';
        let qualities = (63..75).collect::<Vec<u8>>();
        for reverse_view in [false, true] {
            for reverse_for_count in [false, true] {
                let mut record = Record {
                    id: "physical-pair/2".to_string(),
                    seq: wrong.clone(),
                    qual: Some(qualities.clone()),
                };
                if reverse_view {
                    record.reverse_complement_in_place();
                }
                let original_quality = record.qual.clone();
                let mut expected = Record {
                    id: record.id.clone(),
                    seq: truth.to_vec(),
                    qual: Some(qualities.clone()),
                };
                if reverse_view {
                    expected.reverse_complement_in_place();
                }
                let mut run = PrimaryEvidenceCorrectionRun::default();
                correct_primary_evidence_record(&mut record, model, reverse_for_count, &mut run);
                assert_eq!(record.seq, expected.seq);
                assert_eq!(record.qual, original_quality);
                assert_eq!(record.id, "physical-pair/2");
                assert_eq!(
                    run,
                    PrimaryEvidenceCorrectionRun {
                        reads: 1,
                        bases: 12,
                        corrected_reads: 1,
                        corrected_bases: 1
                    }
                );
            }
        }
    }

    #[test]
    fn corrected_primary_pair_workers_match_truth_evidence_and_preserve_raw_store() {
        let root = std::env::temp_dir().join(format!("mintx-primary-model-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let truth = b"AACCGTTAGGCA";
        let counts = truth
            .windows(5)
            .map(|window| (window, 5))
            .collect::<Vec<_>>();
        let spectrum = spectrum_from_counts(&counts, 5);
        let solid = ExactKmerSet::from_spectrum(&spectrum, 5).unwrap();
        let graph = UnitigGraph::build(
            &BidirectedGraph::from_spectrum(&spectrum, 5, GraphOptions::default()).unwrap(),
        )
        .unwrap();
        let index = PlacementIndex::build(&graph, 5);
        let left = root.join("left.fq");
        let right = root.join("right.fq");
        let expected_left = root.join("expected-left.fq");
        let expected_right = root.join("expected-right.fq");
        let fq = |mate: usize, seq: &str| {
            (0..5000)
                .map(|pair| format!("@pair{pair}/{mate}\n{seq}\n+\n?@ABCDEFGHIJ\n"))
                .collect::<String>()
        };
        fs::write(&expected_left, fq(1, "AACCGTTAGGCA")).unwrap();
        fs::write(&expected_right, fq(2, "TGCCTAACGGTT")).unwrap();
        let mut expected = EvidenceHypergraph::default();
        expected.enable_bcec_audit(BcecAuditConfig::default());
        thread_pairs(
            &expected_left,
            &expected_right,
            false,
            true,
            &index,
            &graph,
            5,
            4,
            1000,
            700,
            1,
            &mut expected,
        )
        .unwrap();
        for reverse_left in [false, true] {
            fs::write(
                &left,
                fq(
                    1,
                    if reverse_left {
                        "TGCCTTACGGTT"
                    } else {
                        "AACCGTAAGGCA"
                    },
                ),
            )
            .unwrap();
            fs::write(&right, fq(2, "TGCCTTACGGTT")).unwrap();
            for reverse_right in [false, true] {
                for gaps in [None, Some(ThreadGapOptions::default())] {
                    let mut observed_runs = Vec::new();
                    for threads in [1, 3] {
                        let store_path = root.join(format!(
                            "store-{reverse_left}-{reverse_right}-{}-{threads}",
                            gaps.is_some()
                        ));
                        let mut builder = StoreBuilder::create(
                            &store_path,
                            StoreConfig {
                                page_target_bytes: 32 * 1024,
                                max_read_len: 64,
                                ..Default::default()
                            },
                        )
                        .unwrap();
                        let mut evidence = EvidenceHypergraph::default();
                        evidence.enable_bcec_audit(BcecAuditConfig::default());
                        let mut gap_run = ThreadGapRun::default();
                        let mut correction_run = PrimaryEvidenceCorrectionRun::default();
                        thread_pairs_with_store_models(
                            &left,
                            &right,
                            reverse_left,
                            reverse_right,
                            &index,
                            &graph,
                            5,
                            4,
                            1000,
                            700,
                            threads,
                            &mut evidence,
                            Some(&mut builder),
                            &mut 0,
                            gaps,
                            &mut gap_run,
                            Some(PrimaryEvidenceCorrectionModel {
                                solid: &solid,
                                min_gain: 2,
                                min_solid_windows: 2,
                                reverse_right_for_count: reverse_right,
                            }),
                            &mut correction_run,
                        )
                        .unwrap();
                        builder.finish().unwrap();
                        assert_eq!(
                            correction_run,
                            PrimaryEvidenceCorrectionRun {
                                reads: 10000,
                                bases: 120000,
                                corrected_reads: 10000,
                                corrected_bases: 10000
                            }
                        );
                        assert_eq!(evidence.stats, expected.stats);
                        assert_eq!(evidence.pair_links, expected.pair_links);
                        assert_eq!(evidence.ambiguous_pair_links, expected.ambiguous_pair_links);
                        assert_eq!(evidence.classes.len(), expected.classes.len());
                        for class in &expected.classes {
                            let other = evidence
                                .classes
                                .iter()
                                .find(|other| other.path == class.path)
                                .unwrap();
                            assert_eq!(
                                (class.read_support, class.pair_support, class.long_support),
                                (other.read_support, other.pair_support, other.long_support)
                            );
                        }
                        assert_eq!(
                            evidence.bcec_audit.as_ref().unwrap().summary(&graph),
                            expected.bcec_audit.as_ref().unwrap().summary(&graph)
                        );
                        let mut store = PairStore::open(store_path).unwrap();
                        let pairs = store
                            .fetch_pairs(&[
                                mintx_store::PairId(0),
                                mintx_store::PairId(2048),
                                mintx_store::PairId(4999),
                            ])
                            .unwrap();
                        for pair in pairs {
                            assert_eq!(
                                pair.left.seq,
                                if reverse_left {
                                    b"TGCCTTACGGTT"
                                } else {
                                    b"AACCGTAAGGCA"
                                }
                            );
                            assert_eq!(pair.right.seq, b"TGCCTTACGGTT");
                            assert_eq!(pair.left.qual, Some((63..75).collect()));
                            assert_eq!(pair.right.qual, Some((63..75).collect()));
                        }
                        observed_runs.push((gap_run, correction_run));
                    }
                    assert_eq!(observed_runs[0], observed_runs[1]);
                }
            }
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn primary_thread_gap_options_are_explicit_and_bounded() {
        assert!(validate_thread_gap_config(&ThreadGapConfig::default())
            .unwrap()
            .is_none());
        assert!(validate_thread_gap_config(&ThreadGapConfig {
            max_walk_states: Some(10),
            ..Default::default()
        })
        .unwrap_err()
        .to_string()
        .contains("requires primary gap resolution"));
        assert!(validate_thread_gap_config(&ThreadGapConfig {
            resolve_primary: true,
            max_walk_states: Some(0),
        })
        .unwrap_err()
        .to_string()
        .contains("must be positive"));
        let options = validate_thread_gap_config(&ThreadGapConfig {
            resolve_primary: true,
            max_walk_states: Some(37),
        })
        .unwrap()
        .unwrap();
        assert_eq!(options.max_walk_states, 37);
        assert_eq!(
            options.max_gap_bases,
            ThreadGapOptions::default().max_gap_bases
        );
        assert_eq!(
            options.max_path_unitigs,
            ThreadGapOptions::default().max_path_unitigs
        );
    }

    #[test]
    fn early_store_preserves_raw_pairs_and_serial_counting_under_both_rc_flags() {
        let root = std::env::temp_dir().join(format!("mintx-early-store-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let left = root.join("left.fq");
        let right = root.join("right.fq");
        fs::write(
            &left,
            b"@a/1\nAACNGTTAGGCA\n+\n!I?5+I?5+I?5\n@b/1\nGATTACCGTAAC\n+\n5555IIII!!!!\n",
        )
        .unwrap();
        fs::write(
            &right,
            b"@a/2\nTGCCTNACGGTT\n+\n5?I+5?I+5?I!\n@b/2\nGTTACGGTAATC\n+\n!!!!IIII5555\n",
        )
        .unwrap();
        let make_counter = |name: &str, k| {
            ExactBucketCounter::new(CountOptions {
                k,
                buckets: 2,
                max_records_in_memory: 3,
                min_count: 1,
                rescue_min_count: 1,
                rescue_min_mean_quality: 0,
                rescue_min_anchor_count: 0,
                work_dir: root.join(name),
                keep_temps: false,
                threads: 2,
            })
            .unwrap()
        };
        let mut serial = make_counter("serial", 5);
        let mut serial_low = make_counter("serial-low", 3);
        let mut serial_stats = (0, 0, 0);
        for path in [&left, &right] {
            ingest_path(
                path,
                true,
                &mut serial,
                Some(&mut serial_low),
                &mut serial_stats.0,
                &mut serial_stats.1,
                &mut serial_stats.2,
            )
            .unwrap();
        }
        let mut paired = make_counter("paired", 5);
        let mut paired_low = make_counter("paired-low", 3);
        let mut builder = StoreBuilder::create(
            root.join("store"),
            StoreConfig {
                seeds: ClosedSyncmerConfig { k: 5, s: 3 },
                page_target_bytes: 32 * 1024,
                max_read_len: 100,
                max_record_id_len: 64,
                ..StoreConfig::default()
            },
        )
        .unwrap();
        let mut paired_stats = (0, 0, 0);
        let mut store_ns = 0;
        ingest_paired_paths_with_store(
            &left,
            &right,
            true,
            true,
            &mut paired,
            Some(&mut paired_low),
            &mut paired_stats.0,
            &mut paired_stats.1,
            &mut paired_stats.2,
            &mut builder,
            &mut store_ns,
        )
        .unwrap();
        builder.finish().unwrap();
        assert_eq!(paired_stats, serial_stats);
        for (serial, paired) in [
            (serial.finish().unwrap(), paired.finish().unwrap()),
            (serial_low.finish().unwrap(), paired_low.finish().unwrap()),
        ] {
            assert_eq!(serial.entries, paired.entries);
            assert_eq!(serial.observations, paired.observations);
            assert_eq!(serial.invalid_windows, paired.invalid_windows);
        }
        let mut store = PairStore::open(root.join("store")).unwrap();
        let pairs = store
            .fetch_pairs(&[mintx_store::PairId(0), mintx_store::PairId(1)])
            .unwrap();
        let mut l = Reader::from_path(&left).unwrap();
        let mut r = Reader::from_path(&right).unwrap();
        for (index, pair) in pairs.iter().enumerate() {
            let left = l.next_record().unwrap().unwrap();
            let right = r.next_record().unwrap().unwrap();
            assert_eq!(pair.pair_id, mintx_store::PairId(index as u64));
            assert_eq!(pair.left.id, left.id);
            assert_eq!(pair.right.id, right.id);
            assert_eq!(pair.left.seq, left.seq);
            assert_eq!(pair.right.seq, right.seq);
            assert_eq!(pair.left.qual, left.qual);
            assert_eq!(pair.right.qual, right.qual);
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn end_to_end_single_transcript_smoke() {
        let root = std::env::temp_dir().join(format!("mintx-v2-test-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        let reads = root.join("reads.fq");
        fs::write(
            &reads,
            b"@r1\nAACCGTTAGGCA\n+\nIIIIIIIIIIII\n@r2\nAACCGTTAGGCA\n+\nIIIIIIIIIIII\n",
        )
        .unwrap();
        let output = root.join("assembly.fa");
        let report = root.join("report.tsv");
        let bcec_audit = root.join("bcec-audit.tsv");
        let low_k_gfa = root.join("low-k.gfa");
        let tier_prefix = root.join("tier");
        let config = Config {
            left: reads,
            right: None,
            long_reads: Vec::new(),
            output: output.clone(),
            report: Some(report.clone()),
            confidence: Some(root.join("confidence.tsv")),
            tier_prefix: Some(tier_prefix.clone()),
            gfa: Some(root.join("graph.gfa")),
            low_k_gfa: Some(low_k_gfa.clone()),
            bcec_audit: Some(bcec_audit.clone()),
            bcec_insert_bin: 16,
            read_store: None,
            active_regions: None,
            apply_active_regions: false,
            read_store_seed_k: 5,
            read_store_syncmer_s: 3,
            read_store_page_bytes: 4096,
            read_store_max_read_len: 100,
            work_dir: root.join("work"),
            k: 5,
            min_len: 5,
            min_count: 2,
            rescue_min_count: 2,
            rescue_min_mean_quality: 30,
            buckets: 2,
            threads: 1,
            max_bucket_records: 3,
            keep_temps: false,
            revcomp_left: false,
            revcomp_right: false,
            max_pair_bridge_hops: 4,
            max_pair_bridge_bases: 1000,
            max_pair_fragment_bases: 700,
            max_weak_tip_kmers: 0,
            observed_edges: false,
            dominant_edge_min_support: 2,
            dominant_edge_ratio: 1.5,
            coverage_fallback_min: 0.0,
            coverage_fallback_ratio: 2.0,
            max_extension_unitigs: 256,
            max_path_variants: 1,
            whole_path_witness: false,
            accumulated_low_k: 3,
            accumulated_min_unitig_coverage: 3.0,
            accumulated_max_novel_run: 16,
            multi_k_rescue: true,
            multi_k_rescue_min_read_support: 8,
            multi_k_rescue_min_pair_support: 4,
            multi_k_boundary_min_pair_support: 0,
            adaptive_high_k: 0,
            adaptive_high_k_min_pair_support: 4,
            component_flow: false,
            component_flow_min_coverage: 1.0,
            component_flow_max_paths: 64,
            component_flow_max_non_dominant: 6,
            component_flow_max_unsupported: 4,
            joint_path_cover: false,
            joint_path_cover_min_unique_support: 2,
            fragment_competitive_prune: false,
            fragment_prune_min_abundance: 1e-10,
            reciprocal_overlap_stitch: false,
            overlap_stitch_min_overlap: 100,
            overlap_stitch_max_overlap: 1000,
            overlap_stitch_min_novel: 100,
            spectral_correction: false,
            corrected_min_count: 2,
            correction_min_gain: 2,
            correction_min_solid_windows: 2,
            correction_max_weak_run: 64,
            correction_anchor_quality: 60,
            correction_rescue_mean_quality: 50,
            correction_rescue_min_anchor_count: 0,
            sparse_correction_recount: false,
            adaptive_solid: false,
            adaptive_solid_correction_rate: 0.2,
            adaptive_solid_min_count: 5,
            primary_min_confidence: 0.0,
            discovery_min_read_support: 8,
            discovery_min_pair_support: 2,
            terminal_extension_iterations: 1,
            terminal_extension_min_support: 2,
            terminal_extension_dominance: 3.0,
            terminal_extension_max_bases: 100,
            paired_terminal_extension_rounds: 0,
            paired_terminal_extension_min_mate_kmers: 2,
        };
        let mut missing_multi_k_rescue = config.clone();
        missing_multi_k_rescue.multi_k_rescue = false;
        assert!(missing_multi_k_rescue
            .validate()
            .unwrap_err()
            .to_string()
            .contains("low-k GFA output requires"));
        let mut missing_accumulated_low_k = config.clone();
        missing_accumulated_low_k.accumulated_low_k = 0;
        assert!(missing_accumulated_low_k
            .validate()
            .unwrap_err()
            .to_string()
            .contains("low-k GFA output requires"));
        let mut active_without_store = config.clone();
        active_without_store.active_regions = Some(root.join("active-without-store.tsv"));
        assert!(active_without_store
            .validate()
            .unwrap_err()
            .to_string()
            .contains("requires a read store"));
        let mut apply_without_audit = config.clone();
        apply_without_audit.apply_active_regions = true;
        assert!(apply_without_audit
            .validate()
            .unwrap_err()
            .to_string()
            .contains("requires active-region output"));
        let mut unpaired_store = config.clone();
        unpaired_store.read_store = Some(root.join("unpaired-store"));
        assert!(unpaired_store
            .validate()
            .unwrap_err()
            .to_string()
            .contains("requires paired"));
        let mut colliding_destinations = vec![
            config.left.clone(),
            config.output.clone(),
            config.report.clone().unwrap(),
            config.confidence.clone().unwrap(),
            config.gfa.clone().unwrap(),
            config.low_k_gfa.clone().unwrap(),
        ];
        colliding_destinations.extend(tier_output_paths(config.tier_prefix.as_ref().unwrap()));
        for collision in colliding_destinations {
            let mut invalid = config.clone();
            invalid.bcec_audit = Some(collision);
            assert!(invalid.validate().is_err());
        }
        let mut low_k_colliding_destinations = vec![
            config.left.clone(),
            config.output.clone(),
            config.report.clone().unwrap(),
            config.confidence.clone().unwrap(),
            config.gfa.clone().unwrap(),
            config.bcec_audit.clone().unwrap(),
        ];
        low_k_colliding_destinations
            .extend(tier_output_paths(config.tier_prefix.as_ref().unwrap()));
        for collision in low_k_colliding_destinations {
            let mut invalid = config.clone();
            invalid.low_k_gfa = Some(collision);
            assert!(invalid
                .validate()
                .unwrap_err()
                .to_string()
                .contains("low-k GFA path"));
        }
        let right = root.join("right.fq");
        let mut right_collision = config.clone();
        right_collision.right = Some(right.clone());
        right_collision.bcec_audit = Some(right);
        assert!(right_collision.validate().is_err());
        let mut low_k_right_collision = config.clone();
        low_k_right_collision.right = Some(root.join("low-k-right.fq"));
        low_k_right_collision.low_k_gfa = low_k_right_collision.right.clone();
        assert!(low_k_right_collision.validate().is_err());
        let mut sidecars = config.clone();
        sidecars.right = Some(root.join("store-right.fq"));
        sidecars.read_store = Some(root.join("read-store-validation"));
        sidecars.active_regions = Some(root.join("active-validation.tsv"));
        sidecars.read_store_page_bytes = 32 * 1024;
        sidecars.validate().unwrap();
        let mut store_output_collision = sidecars.clone();
        store_output_collision.read_store = Some(store_output_collision.output.clone());
        assert!(store_output_collision
            .validate()
            .unwrap_err()
            .to_string()
            .contains("read store path"));
        let mut active_store_collision = sidecars.clone();
        active_store_collision.active_regions = active_store_collision.read_store.clone();
        assert!(active_store_collision.validate().is_err());
        let mut active_inside_store = sidecars.clone();
        active_inside_store.active_regions = Some(
            active_inside_store
                .read_store
                .as_ref()
                .unwrap()
                .join("active.tsv"),
        );
        assert!(active_inside_store.validate().is_err());
        let long_read = root.join("long.fq");
        let mut long_collision = config.clone();
        long_collision.long_reads = vec![long_read.clone()];
        long_collision.bcec_audit = Some(long_read);
        assert!(long_collision.validate().is_err());
        let mut low_k_long_collision = config.clone();
        low_k_long_collision.long_reads = vec![root.join("low-k-long.fq")];
        low_k_long_collision.low_k_gfa = Some(low_k_long_collision.long_reads[0].clone());
        assert!(low_k_long_collision.validate().is_err());
        #[cfg(unix)]
        {
            use std::os::unix::fs::symlink;

            let alias = root.join("reads-alias.fq");
            symlink(&config.left, &alias).unwrap();
            let mut symlink_collision = config.clone();
            symlink_collision.bcec_audit = Some(alias);
            assert!(symlink_collision.validate().is_err());
            let mut low_k_symlink_collision = config.clone();
            low_k_symlink_collision.low_k_gfa = Some(root.join("reads-alias.fq"));
            assert!(low_k_symlink_collision.validate().is_err());
            let mut store_symlink_collision = sidecars.clone();
            store_symlink_collision.read_store = Some(root.join("reads-alias.fq"));
            assert!(store_symlink_collision.validate().is_err());
            let mut active_symlink_collision = sidecars.clone();
            active_symlink_collision.active_regions = Some(root.join("reads-alias.fq"));
            assert!(active_symlink_collision.validate().is_err());

            let hardlink_alias = root.join("reads-hardlink.fq");
            fs::hard_link(&config.left, &hardlink_alias).unwrap();
            let mut low_k_hardlink_collision = config.clone();
            low_k_hardlink_collision.low_k_gfa = Some(hardlink_alias);
            assert!(low_k_hardlink_collision.validate().is_err());
            let mut store_hardlink_collision = sidecars.clone();
            store_hardlink_collision.read_store = Some(root.join("reads-hardlink.fq"));
            assert!(store_hardlink_collision.validate().is_err());
            let mut active_hardlink_collision = sidecars.clone();
            active_hardlink_collision.active_regions = Some(root.join("reads-hardlink.fq"));
            assert!(active_hardlink_collision.validate().is_err());

            let nested = root.join("nested");
            fs::create_dir_all(&nested).unwrap();
            let directory_alias = root.join("nested-alias");
            symlink(&nested, &directory_alias).unwrap();
            let mut parent_alias_collision = config.clone();
            parent_alias_collision.bcec_audit = Some(directory_alias.join("..").join("reads.fq"));
            assert!(parent_alias_collision.validate().is_err());
            let mut store_parent_alias_collision = sidecars.clone();
            store_parent_alias_collision.read_store =
                Some(directory_alias.join("..").join("reads.fq"));
            assert!(store_parent_alias_collision.validate().is_err());
            let mut active_parent_alias_collision = sidecars.clone();
            active_parent_alias_collision.active_regions =
                Some(directory_alias.join("..").join("reads.fq"));
            assert!(active_parent_alias_collision.validate().is_err());
        }
        fs::write(&bcec_audit, b"stale audit\n").unwrap();
        let occupied_temporary = PathBuf::from(format!(
            "{}.tmp.{}.bcec.0",
            bcec_audit.display(),
            std::process::id()
        ));
        fs::write(&occupied_temporary, b"do not overwrite\n").unwrap();
        fs::write(&low_k_gfa, b"stale low-k GFA\n").unwrap();
        let occupied_low_k_temporary = PathBuf::from(format!(
            "{}.tmp.{}.low-k-gfa.0",
            low_k_gfa.display(),
            std::process::id()
        ));
        fs::write(&occupied_low_k_temporary, b"do not overwrite low-k\n").unwrap();
        let stats = run(config.clone()).unwrap();
        assert_eq!(stats.output_records, 1);
        assert!(stats.accumulated_low_kmers > 0);
        assert!(fs::read_to_string(output).unwrap().contains("AACCGTTAGGCA"));
        assert!(fs::read_to_string(low_k_gfa)
            .unwrap()
            .starts_with("H\tVN:Z:1.0\n"));
        let report_text = fs::read_to_string(report).unwrap();
        assert!(report_text.contains("engine\tv2"));
        assert!(report_text.contains("low_k_gfa\ttrue"));
        assert!(report_text.contains("low_k_gfa_k\t3"));
        for key in [
            "count_initial_ingest_ms",
            "count_initial_finish_ms",
            "count_low_correction_ingest_ms",
            "count_low_correction_finish_ms",
            "count_primary_correction_ingest_ms",
            "count_primary_correction_finish_ms",
            "count_other_ms",
            "graph_accumulated_proposal_ms",
            "graph_primary_dbg_ms",
            "graph_weak_tip_ms",
            "graph_unitig_ms",
            "graph_other_ms",
            "bcec_audit_observe_ms",
            "bcec_audit_finalize_ms",
            "bcec_audit_ms",
            "read_store_observe_ms",
            "read_store_finalize_ms",
            "read_store_ms",
            "active_region_ms",
            "active_region_apply_ms",
        ] {
            let prefix = format!("{key}\t");
            assert!(
                report_text.lines().any(|line| line.starts_with(&prefix)),
                "missing report timing {key}"
            );
        }
        assert_eq!(
            stats.count_ms,
            stats.count_initial_ingest_ms
                + stats.count_initial_finish_ms
                + stats.count_low_correction_ingest_ms
                + stats.count_low_correction_finish_ms
                + stats.count_primary_correction_ingest_ms
                + stats.count_primary_correction_finish_ms
                + stats.count_other_ms
        );
        assert_eq!(
            stats.graph_ms,
            stats.graph_accumulated_proposal_ms
                + stats.multi_k_rescue_ms
                + stats.adaptive_high_k_ms
                + stats.graph_primary_dbg_ms
                + stats.graph_weak_tip_ms
                + stats.observed_edge_ms
                + stats.graph_unitig_ms
                + stats.graph_other_ms
        );
        assert_eq!(
            stats.bcec_audit_ms,
            stats.bcec_audit_observe_ms + stats.bcec_audit_finalize_ms
        );
        assert!(PathBuf::from(format!("{}.all.fa", tier_prefix.display())).exists());
        let audit_text = fs::read_to_string(bcec_audit).unwrap();
        assert!(audit_text.contains("audit_mode\tobservational"));
        assert!(audit_text.contains("assembly_semantics_changed\tfalse"));
        assert!(audit_text.contains("bcec_projection_pair_link_preserving\ttrue"));
        assert!(audit_text.contains("bcec_projection_infer_lossless\tfalse"));
        assert_eq!(
            fs::read_to_string(occupied_temporary).unwrap(),
            "do not overwrite\n"
        );
        assert_eq!(
            fs::read_to_string(occupied_low_k_temporary).unwrap(),
            "do not overwrite low-k\n"
        );

        // Initial raw-pair capture must not change the ordinary graph or
        // inference. The separate repair API is explicitly opt-in.
        let right_reads = root.join("right-store.fq");
        fs::write(
            &right_reads,
            b"@r1\nAACCGTTAGGCA\n+\nIIIIIIIIIIII\n@r2\nAACCGTTAGGCA\n+\nIIIIIIIIIIII\n",
        )
        .unwrap();
        let mut store_off = config.clone();
        store_off.right = Some(right_reads);
        store_off.output = root.join("store-off.fa");
        store_off.report = None;
        store_off.confidence = Some(root.join("store-off-confidence.tsv"));
        store_off.tier_prefix = Some(root.join("store-off-tier"));
        store_off.gfa = Some(root.join("store-off.gfa"));
        store_off.low_k_gfa = None;
        store_off.bcec_audit = None;
        store_off.read_store = None;
        store_off.active_regions = None;
        let mut store_on = store_off.clone();
        store_on.output = root.join("store-on.fa");
        store_on.report = Some(root.join("store-on-report.tsv"));
        store_on.confidence = Some(root.join("store-on-confidence.tsv"));
        store_on.tier_prefix = Some(root.join("store-on-tier"));
        store_on.gfa = Some(root.join("store-on.gfa"));
        store_on.read_store = Some(root.join("paired-read-store"));
        store_on.active_regions = Some(root.join("active-regions.tsv"));
        store_on.read_store_page_bytes = 32 * 1024;

        let store_off_stats = run(store_off.clone()).unwrap();
        let store_on_stats = run(store_on.clone()).unwrap();
        assert_eq!(
            fs::read(&store_off.output).unwrap(),
            fs::read(&store_on.output).unwrap()
        );
        assert_eq!(
            fs::read(store_off.confidence.as_ref().unwrap()).unwrap(),
            fs::read(store_on.confidence.as_ref().unwrap()).unwrap()
        );
        assert_eq!(
            fs::read(store_off.gfa.as_ref().unwrap()).unwrap(),
            fs::read(store_on.gfa.as_ref().unwrap()).unwrap()
        );
        for (off, on) in tier_output_paths(store_off.tier_prefix.as_ref().unwrap())
            .into_iter()
            .zip(tier_output_paths(store_on.tier_prefix.as_ref().unwrap()))
        {
            assert_eq!(fs::read(off).unwrap(), fs::read(on).unwrap());
        }
        assert_eq!(store_on_stats.read_store_pairs, 2);
        assert!(store_on_stats.read_store_pages > 0);
        assert!(store_on_stats.read_store_distinct_seeds > 0);
        assert!(store_on_stats.read_store_bytes > 0);
        assert_eq!(
            store_on_stats.read_store_ms,
            store_on_stats.read_store_observe_ms + store_on_stats.read_store_finalize_ms
        );
        assert_eq!(
            store_off_stats.output_records,
            store_on_stats.output_records
        );
        assert_eq!(store_off_stats.output_bases, store_on_stats.output_bases);
        // The additive API keeps disabled outputs/reports unchanged; enabling
        // exact threading on a simple transcript must preserve its assembly.
        for resolve_primary in [false, true] {
            let name = if resolve_primary {
                "thread-gap-on"
            } else {
                "thread-gap-off"
            };
            let mut threading_config = store_off.clone();
            threading_config.output = root.join(format!("{name}.fa"));
            threading_config.report = Some(root.join(format!("{name}-report.tsv")));
            threading_config.confidence = Some(root.join(format!("{name}-confidence.tsv")));
            threading_config.tier_prefix = Some(root.join(format!("{name}-tier")));
            threading_config.gfa = Some(root.join(format!("{name}.gfa")));
            let threaded = run_with_threading_refinements(
                threading_config.clone(),
                Default::default(),
                Default::default(),
                ThreadGapConfig {
                    resolve_primary,
                    ..Default::default()
                },
            )
            .unwrap();
            assert_eq!(threaded.output_records, store_off_stats.output_records);
            for (old, new) in [
                (&store_off.output, &threading_config.output),
                (
                    store_off.confidence.as_ref().unwrap(),
                    threading_config.confidence.as_ref().unwrap(),
                ),
                (
                    store_off.gfa.as_ref().unwrap(),
                    threading_config.gfa.as_ref().unwrap(),
                ),
            ] {
                assert_eq!(fs::read(old).unwrap(), fs::read(new).unwrap());
            }
            for (old, new) in tier_output_paths(store_off.tier_prefix.as_ref().unwrap())
                .into_iter()
                .zip(tier_output_paths(
                    threading_config.tier_prefix.as_ref().unwrap(),
                ))
            {
                assert_eq!(fs::read(old).unwrap(), fs::read(new).unwrap());
            }
            let report = fs::read_to_string(threading_config.report.unwrap()).unwrap();
            assert_eq!(report.contains("thread_gap_"), resolve_primary);
            if resolve_primary {
                assert!(report.contains("thread_gap_reads\t4\n"));
                assert!(report.contains("thread_gap_is_full_read_certificate\tfalse\n"));
                assert!(report.contains("thread_gap_scope\tprimary_short_read_evidence_only\n"));
            }
            let mut keys = std::collections::BTreeSet::new();
            for line in report.lines() {
                let (key, _) = line.split_once('\t').unwrap();
                assert!(keys.insert(key), "duplicate report key: {key}");
            }
        }
        let mut correction_without_model = store_off.clone();
        correction_without_model.output = root.join("missing-correction-model.fa");
        assert!(run_with_primary_evidence_refinements(
            correction_without_model.clone(),
            Default::default(),
            Default::default(),
            Default::default(),
            PrimaryEvidenceCorrectionConfig { apply: true }
        )
        .unwrap_err()
        .to_string()
        .contains("requires the graph-count spectral correction model"));
        assert!(!correction_without_model.output.exists());
        let mut corrected_config = store_off.clone();
        corrected_config.spectral_correction = true;
        corrected_config.observed_edges = false;
        corrected_config.output = root.join("primary-corrected.fa");
        corrected_config.report = Some(root.join("primary-corrected-report.tsv"));
        corrected_config.gfa = Some(root.join("primary-corrected.gfa"));
        corrected_config.confidence = None;
        corrected_config.tier_prefix = None;
        corrected_config.read_store = Some(root.join("primary-corrected-raw-store"));
        corrected_config.read_store_page_bytes = 32 * 1024;
        run_with_primary_evidence_refinements(
            corrected_config.clone(),
            Default::default(),
            Default::default(),
            ThreadGapConfig {
                resolve_primary: true,
                ..Default::default()
            },
            PrimaryEvidenceCorrectionConfig { apply: true },
        )
        .unwrap();
        let report = fs::read_to_string(corrected_config.report.unwrap()).unwrap();
        assert!(report.contains("primary_evidence_correction_reads\t4\n"));
        assert!(report.contains("primary_evidence_correction_corrected_bases\t0\n"));
        assert!(report.contains("primary_evidence_correction_is_raw_fragment_certificate\tfalse\n"));
        assert!(
            report.contains("primary_evidence_correction_thread_gap_input\tcorrected_read_view\n")
        );
        let mut keys = std::collections::BTreeSet::new();
        for line in report.lines() {
            assert!(keys.insert(line.split_once('\t').unwrap().0));
        }
        let active_text = fs::read_to_string(store_on.active_regions.as_ref().unwrap()).unwrap();
        assert!(active_text.contains("# audit_mode=observational"));
        assert!(active_text.contains("# assembly_semantics_changed=false"));
        assert!(active_text.contains("region_id\tunitig_id\torientation"));
        let store_report = fs::read_to_string(store_on.report.as_ref().unwrap()).unwrap();
        assert!(store_report.contains("read_store\ttrue"));
        assert!(store_report.contains("active_regions\ttrue"));
        assert!(store_report.contains("active_region_schema_version\t1"));
        assert!(store_report.contains("read_store_build_phase\tinitial_count_ingest"));
        assert!(store_report.contains("read_store_observe_nested_in_evidence\tfalse"));
        let store = PairStore::open(store_on.read_store.as_ref().unwrap()).unwrap();
        assert_eq!(store.pair_count(), 2);
        assert!(validate_local_repair_config(
            &store_off,
            &LocalRepairConfig {
                audit: Some(root.join("requires-store.tsv")),
                ..Default::default()
            }
        )
        .unwrap_err()
        .to_string()
        .contains("paired read store"));
        assert!(validate_local_repair_config(
            &store_on,
            &LocalRepairConfig {
                apply: true,
                ..Default::default()
            }
        )
        .unwrap_err()
        .to_string()
        .contains("audit output"));
        for local in [
            LocalRepairConfig {
                audit: Some(root.join("bad-local-k.tsv")),
                proposal_k: Some(config.k + 1),
                ..Default::default()
            },
            LocalRepairConfig {
                audit: Some(root.join("bad-local-bytes.tsv")),
                max_candidate_bytes: Some(0),
                ..Default::default()
            },
            LocalRepairConfig {
                proposal_k: Some(config.k),
                ..Default::default()
            },
        ] {
            assert!(validate_local_repair_config(&store_on, &local).is_err());
        }
        assert!(validate_fragment_validation_config(
            &store_off,
            &FragmentValidationConfig {
                audit: Some(root.join("requires-fragment-store.tsv")),
                ..Default::default()
            }
        )
        .unwrap_err()
        .to_string()
        .contains("paired read store"));
        for fragment in [
            FragmentValidationConfig {
                max_alignment_cells: Some(10),
                ..Default::default()
            },
            FragmentValidationConfig {
                audit: Some(root.join("bad-fragment-budget.tsv")),
                max_candidate_bytes: Some(0),
                ..Default::default()
            },
            FragmentValidationConfig {
                max_context_index_bytes: Some(1024),
                ..Default::default()
            },
            FragmentValidationConfig {
                max_sites: Some(10),
                ..Default::default()
            },
            FragmentValidationConfig {
                max_candidate_pair_refs: Some(10),
                ..Default::default()
            },
            FragmentValidationConfig {
                audit: Some(root.join("bad-fragment-context-budget.tsv")),
                max_context_index_bytes: Some(0),
                ..Default::default()
            },
            FragmentValidationConfig {
                audit: Some(root.join("bad-fragment-sites-budget.tsv")),
                max_sites: Some(0),
                ..Default::default()
            },
            FragmentValidationConfig {
                audit: Some(root.join("bad-fragment-pair-budget.tsv")),
                max_candidate_pair_refs: Some(0),
                ..Default::default()
            },
        ] {
            assert!(validate_fragment_validation_config(&store_on, &fragment).is_err());
        }
        for path in [
            store_on.left.clone(),
            store_on.output.clone(),
            store_on.report.clone().unwrap(),
            store_on
                .read_store
                .as_ref()
                .unwrap()
                .join("fragment-inside.tsv"),
            tier_output_paths(store_on.tier_prefix.as_ref().unwrap())[0].clone(),
        ] {
            assert!(validate_run_paths(
                &store_on,
                &Default::default(),
                &FragmentValidationConfig {
                    audit: Some(path),
                    ..Default::default()
                },
                &Default::default(),
                None,
            )
            .is_err());
        }
        for path in [
            store_on.left.clone(),
            store_on.output.clone(),
            store_on.report.clone().unwrap(),
            store_on.gfa.clone().unwrap(),
            store_on.read_store.as_ref().unwrap().join("inside.tsv"),
            tier_output_paths(store_on.tier_prefix.as_ref().unwrap())[0].clone(),
        ] {
            assert!(validate_run_paths(
                &store_on,
                &LocalRepairConfig {
                    audit: Some(path),
                    ..Default::default()
                },
                &Default::default(),
                &Default::default(),
                None,
            )
            .is_err());
        }
        for apply in [false, true] {
            let name = if apply { "graph-apply" } else { "graph-audit" };
            let mut graph_config = store_off.clone();
            graph_config.output = root.join(format!("{name}.fa"));
            graph_config.report = Some(root.join(format!("{name}-report.tsv")));
            graph_config.gfa = Some(root.join(format!("{name}.gfa")));
            graph_config.confidence = None;
            graph_config.tier_prefix = None;
            graph_config.read_store = Some(root.join(format!("{name}-store")));
            graph_config.read_store_page_bytes = 32 * 1024;
            let local = LocalRepairConfig {
                audit: Some(root.join(format!("{name}.tsv"))),
                apply,
                weak_tip_regions: Some(root.join(format!("{name}-weak.tsv"))),
                ..Default::default()
            };
            let stats = run_with_local_repair(graph_config.clone(), local.clone()).unwrap();
            assert_eq!(stats.output_records, store_off_stats.output_records);
            assert_eq!(
                fs::read(&graph_config.output).unwrap(),
                fs::read(&store_off.output).unwrap()
            );
            assert_eq!(
                fs::read(graph_config.gfa.as_ref().unwrap()).unwrap(),
                fs::read(store_off.gfa.as_ref().unwrap()).unwrap()
            );
            assert!(fs::read_to_string(local.audit.unwrap())
                .unwrap()
                .contains("two_sided_raw_read_primary_graph_gap"));
            assert!(fs::read_to_string(graph_config.report.unwrap())
                .unwrap()
                .contains("local_repair_applied_bridges\t0"));
            assert!(fs::read_to_string(local.weak_tip_regions.unwrap())
                .unwrap()
                .contains("pre_weak_tip_pruning"));
        }
        let mut fragment_config = store_off.clone();
        fragment_config.output = root.join("fragment-audit.fa");
        fragment_config.report = Some(root.join("fragment-audit-report.tsv"));
        fragment_config.gfa = Some(root.join("fragment-audit.gfa"));
        fragment_config.confidence = None;
        fragment_config.tier_prefix = None;
        fragment_config.read_store = Some(root.join("fragment-audit-store"));
        fragment_config.read_store_page_bytes = 32 * 1024;
        let fragment_audit = root.join("fragment-audit.tsv");
        let fragment_stats = run_with_refinements(
            fragment_config.clone(),
            Default::default(),
            FragmentValidationConfig {
                audit: Some(fragment_audit.clone()),
                max_context_index_bytes: Some(16 * 1024 * 1024),
                max_sites: Some(10_000),
                max_candidate_pair_refs: Some(10_000),
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(
            fragment_stats.output_records,
            store_off_stats.output_records
        );
        assert_eq!(
            fs::read(&fragment_config.output).unwrap(),
            fs::read(&store_off.output).unwrap()
        );
        assert_eq!(
            fs::read(fragment_config.gfa.as_ref().unwrap()).unwrap(),
            fs::read(store_off.gfa.as_ref().unwrap()).unwrap()
        );
        let fragment_report = fs::read_to_string(fragment_config.report.as_ref().unwrap()).unwrap();
        assert!(fragment_report.contains("fragment_validation_scope\tnominated_sites_only"));
        assert!(fragment_report.contains("fragment_validation_assembly_semantics_changed\tfalse"));
        assert!(
            fragment_report.contains("fragment_validation_max_total_context_index_bytes\t16777216")
        );
        assert!(fragment_report.contains("fragment_validation_max_sites\t10000"));
        assert!(
            fragment_report.contains("fragment_validation_max_total_candidate_pair_refs\t10000")
        );
        let mut report_keys = std::collections::BTreeSet::new();
        for line in fragment_report.lines() {
            let (key, _) = line.split_once('\t').expect("key-value report row");
            assert!(report_keys.insert(key), "duplicate report key: {key}");
        }
        assert!(fragment_audit.is_file());
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn mate_two_path_is_oriented_into_the_fragment() {
        let raw = vec![
            mintx_cdbg::OrientedUnitig {
                id: 7,
                forward: false,
            },
            mintx_cdbg::OrientedUnitig {
                id: 3,
                forward: false,
            },
        ];
        assert_eq!(
            reverse_oriented_path(raw.clone()),
            vec![
                mintx_cdbg::OrientedUnitig {
                    id: 3,
                    forward: true,
                },
                mintx_cdbg::OrientedUnitig {
                    id: 7,
                    forward: true,
                },
            ]
        );
    }

    #[test]
    fn parallel_pair_threading_preserves_serial_evidence() {
        let root =
            std::env::temp_dir().join(format!("mintx-v2-pair-thread-test-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        let sequence = b"AACCGTTAGGCA";
        let counts = sequence
            .windows(5)
            .map(|window| (window, 5))
            .collect::<Vec<_>>();
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 5),
            5,
            GraphOptions::default(),
        )
        .unwrap();
        let graph = UnitigGraph::build(&graph).unwrap();
        let index = PlacementIndex::build(&graph, 5);
        let left = root.join("left.fq");
        let right = root.join("right.fq");
        let mut left_text = String::new();
        let mut right_text = String::new();
        // More than two batches makes each of the three workers contribute.
        for pair in 0..5000 {
            left_text.push_str(&format!("@r{pair}/1\nAACCGTTAGGCA\n+\nIIIIIIIIIIII\n"));
            right_text.push_str(&format!("@r{pair}/2\nTGCCTAACGGTT\n+\nIIIIIIIIIIII\n"));
        }
        fs::write(&left, left_text).unwrap();
        fs::write(&right, right_text).unwrap();
        let mut serial = EvidenceHypergraph::default();
        serial.enable_bcec_audit(BcecAuditConfig::default());
        thread_pairs(
            &left,
            &right,
            false,
            false,
            &index,
            &graph,
            5,
            4,
            1000,
            700,
            1,
            &mut serial,
        )
        .unwrap();
        let mut parallel = EvidenceHypergraph::default();
        parallel.enable_bcec_audit(BcecAuditConfig::default());
        thread_pairs(
            &left,
            &right,
            false,
            false,
            &index,
            &graph,
            5,
            4,
            1000,
            700,
            3,
            &mut parallel,
        )
        .unwrap();
        assert_eq!(serial.stats, parallel.stats);
        assert_eq!(serial.pair_links, parallel.pair_links);
        assert_eq!(serial.ambiguous_pair_links, parallel.ambiguous_pair_links);
        assert_eq!(serial.classes.len(), parallel.classes.len());
        for class in &serial.classes {
            let other = parallel
                .classes
                .iter()
                .find(|other| other.path == class.path)
                .unwrap();
            assert_eq!(class.read_support, other.read_support);
            assert_eq!(class.pair_support, other.pair_support);
            assert_eq!(class.long_support, other.long_support);
        }
        assert_eq!(
            serial.bcec_audit.as_ref().unwrap().summary(&graph),
            parallel.bcec_audit.as_ref().unwrap().summary(&graph)
        );
        for reverse_left in [false, true] {
            if reverse_left {
                fs::write(
                    &left,
                    fs::read_to_string(&right).unwrap().replace("/2\n", "/1\n"),
                )
                .unwrap();
            }
            for reverse_right in [false, true] {
                for options in [None, Some(ThreadGapOptions::default())] {
                    let mut refined_evidence = Vec::new();
                    let mut refined_stats = Vec::new();
                    for threads in [1, 3] {
                        let mut evidence = EvidenceHypergraph::default();
                        evidence.enable_bcec_audit(BcecAuditConfig::default());
                        let mut gaps = ThreadGapRun::default();
                        let mut observe_ns = 0;
                        thread_pairs_with_store_refinements(
                            &left,
                            &right,
                            reverse_left,
                            reverse_right,
                            &index,
                            &graph,
                            5,
                            4,
                            1000,
                            700,
                            threads,
                            &mut evidence,
                            None,
                            &mut observe_ns,
                            options,
                            &mut gaps,
                        )
                        .unwrap();
                        assert_eq!(observe_ns, 0);
                        assert_eq!(gaps.reads, if options.is_some() { 10000 } else { 0 });
                        assert_eq!(evidence.stats, serial.stats);
                        assert_eq!(evidence.pair_links, serial.pair_links);
                        assert_eq!(evidence.ambiguous_pair_links, serial.ambiguous_pair_links);
                        assert_eq!(evidence.classes.len(), serial.classes.len());
                        for class in &serial.classes {
                            let other = evidence
                                .classes
                                .iter()
                                .find(|other| other.path == class.path)
                                .unwrap();
                            assert_eq!(
                                (class.read_support, class.pair_support, class.long_support),
                                (other.read_support, other.pair_support, other.long_support)
                            );
                        }
                        assert_eq!(
                            evidence.bcec_audit.as_ref().unwrap().summary(&graph),
                            serial.bcec_audit.as_ref().unwrap().summary(&graph)
                        );
                        refined_evidence.push(evidence);
                        refined_stats.push(gaps);
                    }
                    assert_eq!(refined_stats[0], refined_stats[1]);
                    assert_eq!(refined_evidence[0].stats, refined_evidence[1].stats);
                }
            }
        }
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn adaptive_solid_uses_corrected_read_fraction_and_never_lowers_count() {
        assert_eq!(choose_effective_min_count(3, 5, true, 0.2, 19, 100), 3);
        assert_eq!(choose_effective_min_count(3, 5, true, 0.2, 20, 100), 5);
        assert_eq!(choose_effective_min_count(3, 5, false, 0.2, 80, 100), 3);
        assert_eq!(choose_effective_min_count(5, 3, true, 0.2, 80, 100), 5);
    }

    #[test]
    fn disjoint_proposals_preserve_sorted_counts_including_both_extremes() {
        let counts: Vec<_> = (0..10)
            .map(|i| KmerCount {
                bits: (i as u128) << 80,
                count: i + 1,
                quality_sum: 35 * (i as u64 + 1),
                anchor_count: i % 2,
            })
            .collect();
        for subset in 0..1_u32 << counts.len() {
            let (mut entries, proposals): (Vec<_>, Vec<_>) = counts
                .iter()
                .copied()
                .partition(|e| subset & (1 << (e.count - 1)) == 0);
            insert_novel_counts(&mut entries, &proposals);
            assert_eq!(entries, counts);
        }
    }

    #[test]
    fn low_k_proposals_match_internal_runs_and_keep_the_best_quality() {
        let sequence = b"AACCGTTAGGCA";
        let k = 5;
        let mut config = low_k_thread_test_config(std::path::Path::new("."));
        config.k = k;
        config.min_count = 3;
        config.accumulated_min_unitig_coverage = 3.0;
        let mut store = PackedUnitigStore::default();
        for quality in [20.0, 39.5, 25.0] {
            store.push(sequence, 0, 0, 10.0, quality, 10).unwrap();
        }
        let mut keys = Vec::new();
        for_each_canonical_kmer(sequence, k, |_, key| keys.push(key.bits));
        assert_eq!(keys.iter().collect::<HashSet<_>>().len(), keys.len());
        for mask in 0..1_usize << keys.len() {
            let present: Vec<_> = (0..keys.len()).filter(|i| mask & (1 << i) != 0).collect();
            let counts: Vec<_> = present.iter().map(|&i| (&sequence[i..i + k], 5)).collect();
            let primary = spectrum_from_counts(&counts, k);
            for limit in [0, 1, 2, usize::MAX] {
                config.accumulated_max_novel_run = limit;
                let mut expected = Vec::new();
                let mut runs = 0;
                for anchors in present.windows(2) {
                    let gap = &keys[anchors[0] + 1..anchors[1]];
                    if !gap.is_empty() && gap.len() <= limit {
                        runs += 1;
                        expected.extend_from_slice(gap);
                    }
                }
                expected.sort_unstable();
                let (proposals, actual_runs) =
                    build_accumulated_low_k_proposals(&primary, &store, &config).unwrap();
                assert_eq!(actual_runs, runs * 3);
                assert!(proposals.iter().map(|e| e.bits).eq(expected));
                assert!(proposals
                    .iter()
                    .all(|e| e.count == 3 && e.quality_sum == 120 && e.anchor_count == 1));
            }
        }
    }

    #[test]
    fn parallel_low_k_proposals_merge_duplicate_keys_across_uneven_ranges() {
        let mut config = low_k_thread_test_config(Path::new("."));
        config.k = 5;
        config.min_count = 3;
        config.accumulated_min_unitig_coverage = 3.0;
        config.accumulated_max_novel_run = 2;
        let seq = b"AACCGTTAGGCA";
        let counts: Vec<_> = seq
            .windows(config.k)
            .enumerate()
            .filter(|(i, _)| !matches!(i, 1 | 2 | 5))
            .map(|(_, window)| (window, 5))
            .collect();
        let primary = spectrum_from_counts(&counts, config.k);
        let mut store = PackedUnitigStore::default();
        // Only the last unitig has the best eligible quality. Short and
        // low-coverage unitigs must stay excluded at any partition size.
        for _ in 0..1024 {
            store.push(seq, 0, 0, 3.0, 20.0, 10).unwrap();
            store.push(seq, 0, 0, 2.0, 60.0, 10).unwrap();
            store.push(&seq[..6], 0, 0, 3.0, 60.0, 4).unwrap();
        }
        store.push(seq, 0, 0, 3.0, 40.0, 10).unwrap();
        config.threads = 1;
        let serial = build_accumulated_low_k_proposals(&primary, &store, &config).unwrap();
        assert_eq!(serial.1, 2 * 1025);
        assert_eq!(serial.0.len(), 3);
        assert!(serial.0.iter().all(|p| p.quality_sum == 120));
        for threads in [2, 3, 8] {
            config.threads = threads;
            assert_eq!(
                build_accumulated_low_k_proposals(&primary, &store, &config).unwrap(),
                serial
            );
        }
    }

    #[test]
    fn accumulated_low_k_proposes_only_internally_two_anchor_bounded_windows() {
        let sequence = b"AACCGTTAGGCA";
        let primary_k = 5;
        let low_k = 3;
        let mut low_unitigs = PackedUnitigStore::default();
        low_unitigs
            .push(sequence, 0, 0, 10.0, 40.0, sequence.len() - low_k + 1)
            .unwrap();

        let internal_gap = 3;
        let primary_counts = sequence
            .windows(primary_k)
            .enumerate()
            .filter(|(offset, _)| *offset != internal_gap)
            .map(|(_, window)| (window, 10))
            .collect::<Vec<_>>();
        let primary_spectrum = spectrum_from_counts(&primary_counts, primary_k);
        let mut config = low_k_thread_test_config(Path::new("."));
        config.k = primary_k;
        config.accumulated_min_unitig_coverage = 3.0;
        config.accumulated_max_novel_run = 2;
        config.min_count = 3;
        let (proposals, runs) =
            build_accumulated_low_k_proposals(&primary_spectrum, &low_unitigs, &config).unwrap();
        let missing = mintx_kmer::canonical_bits(
            mintx_kmer::encode_kmer(&sequence[internal_gap..internal_gap + primary_k]).unwrap(),
            primary_k,
        )
        .bits;
        assert_eq!(runs, 1);
        assert!(proposals.iter().any(|entry| entry.bits == missing));

        let terminal_counts = sequence
            .windows(primary_k)
            .skip(1)
            .map(|window| (window, 10))
            .collect::<Vec<_>>();
        let terminal_spectrum = spectrum_from_counts(&terminal_counts, primary_k);
        let (terminal_proposals, terminal_runs) =
            build_accumulated_low_k_proposals(&terminal_spectrum, &low_unitigs, &config).unwrap();
        assert_eq!(terminal_runs, 0);
        assert!(terminal_proposals.is_empty());
    }

    #[test]
    fn palindromic_terminal_seed_collects_both_read_orientations() {
        let inference = InferenceResult {
            transcripts: vec![Transcript {
                path: Vec::new(),
                sequence: b"ACGT".to_vec(),
                tier: ConfidenceTier::Discovery,
                confidence: 0.8,
                read_support: 2,
                pair_support: 0,
                long_support: 0,
                ambiguous_transitions: 0,
                min_ambiguous_transition_support: 0,
                non_dominant_transitions: 0,
                unsupported_ambiguous_transitions: 0,
                abundance: 1.0,
            }],
            ..InferenceResult::default()
        };
        let index = TerminalEndIndex::build_selected(&inference, 4, None);
        let root =
            std::env::temp_dir().join(format!("mintx-parallel-palindrome-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        let mut config = low_k_thread_test_config(&root);
        config.k = 4;
        fs::write(&config.left, "@r\nAAACGTCC\n+\nIIIIIIII\n".repeat(300)).unwrap();
        for threads in [1, 4] {
            config.threads = threads;
            let mut consensus = [EndConsensus::default()];
            collect_unpaired_terminal_round(&inference, &config, &index, 2, &mut consensus)
                .unwrap();
            assert_eq!(consensus[0].prefix, vec![[300, 0, 300, 0]; 2]);
            assert_eq!(consensus[0].suffix, vec![[0, 300, 0, 300]; 2]);
        }
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn parallel_paired_terminal_round_matches_serial_votes_and_input_errors() {
        let root =
            std::env::temp_dir().join(format!("mintx-parallel-terminal-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        let mut config = low_k_thread_test_config(&root);
        let right = root.join("right.fq");
        config.k = 5;
        config.max_pair_fragment_bases = 30;
        config.revcomp_left = false;
        let inference = InferenceResult {
            transcripts: vec![Transcript {
                path: Vec::new(),
                sequence: b"AACCGTTAGGCACTTGGATC".to_vec(),
                tier: ConfidenceTier::Discovery,
                confidence: 0.8,
                read_support: 2,
                pair_support: 1,
                long_support: 0,
                ambiguous_transitions: 0,
                min_ambiguous_transition_support: 0,
                non_dominant_transitions: 0,
                unsupported_ambiguous_transitions: 0,
                abundance: 1.0,
            }],
            ..InferenceResult::default()
        };
        let index = TerminalEndIndex::build_paired(&inference, config.k, Vec::new(), &[]);
        let left_sequence = String::from_utf8(reverse_complement_sequence(b"GGATCTTAA")).unwrap();
        let mut left_text = String::new();
        let mut right_text = String::new();
        for id in 0..300 {
            left_text.push_str(&format!("@p{id}/1\n{left_sequence}\n+\nIIIIIIIII\n"));
            right_text.push_str(&format!("@p{id}/2\nGCACTTGGAT\n+\nIIIIIIIIII\n"));
        }
        fs::write(&config.left, &left_text).unwrap();
        fs::write(&right, right_text).unwrap();
        let mut serial = [EndConsensus::default()];
        config.threads = 1;
        collect_paired_terminal_round(&inference, &config, &right, &index, 20, 2, &mut serial)
            .unwrap();
        assert_eq!(
            consensus_sequence(&serial[0].suffix, 300, 1.0, false),
            b"TTAA"
        );
        let mut parallel = [EndConsensus::default()];
        config.threads = 4;
        collect_paired_terminal_round(&inference, &config, &right, &index, 20, 2, &mut parallel)
            .unwrap();
        assert_eq!(parallel[0].prefix, serial[0].prefix);
        assert_eq!(parallel[0].suffix, serial[0].suffix);

        left_text.push_str("@extra/1\nAACCG\n+\nIIIII\n");
        fs::write(&config.left, left_text).unwrap();
        let mut partial = [EndConsensus::default()];
        assert_eq!(
            collect_paired_terminal_round(&inference, &config, &right, &index, 20, 2, &mut partial)
                .unwrap_err()
                .to_string(),
            "paired FASTQ files contain a different number of records"
        );
        let _ = fs::remove_dir_all(root);
    }

    pub(super) fn paired_stitch_parent() -> Transcript {
        Transcript {
            path: Vec::new(),
            sequence: b"AACCGTTAGGCACTTGGATC".to_vec(),
            tier: ConfidenceTier::High,
            confidence: 1.0,
            read_support: 0,
            pair_support: 2,
            long_support: 0,
            ambiguous_transitions: 0,
            min_ambiguous_transition_support: 0,
            non_dominant_transitions: 0,
            unsupported_ambiguous_transitions: 0,
            abundance: 1.0,
        }
    }

    fn paired_selection_config(k: usize) -> Config {
        let mut config = low_k_thread_test_config(&std::env::temp_dir());
        config.k = k;
        config.primary_min_confidence = 0.0;
        config.fragment_competitive_prune = true;
        config.right = Some(PathBuf::from("right.fq"));
        config.discovery_min_pair_support = 2;
        config.discovery_min_read_support = 8;
        config
    }

    #[test]
    fn competing_ends_of_stronger_seeds_must_diverge_and_leave_an_internal_gap() {
        let config = paired_selection_config(5);
        let mut tx = paired_stitch_parent();
        tx.tier = ConfidenceTier::Discovery;
        tx.sequence = b"AACCGTTAGGACACTGGTATC".to_vec();
        tx.read_support = 20;
        tx.ambiguous_transitions = 2;
        tx.non_dominant_transitions = 2;
        tx.unsupported_ambiguous_transitions = 1;
        let mut left = paired_stitch_parent();
        left.sequence = b"AACCGTTAGGCTAAA".to_vec();
        left.pair_support = 4;
        let mut right = paired_stitch_parent();
        right.sequence = b"GACTTCACTGGTATC".to_vec();
        right.pair_support = 3;
        let mut rows = vec![tx, left, right];
        let keep = |rows: &[Transcript]| {
            let mut selected = vec![true; rows.len()];
            prune_competing_ends(rows, &config, &mut selected);
            selected
        };
        for mask in 0..8 {
            let mut oriented = rows.clone();
            for (i, t) in oriented.iter_mut().enumerate() {
                if mask & (1 << i) != 0 {
                    t.sequence = reverse_complement_sequence(&t.sequence);
                }
            }
            assert_eq!(keep(&oriented), [false, true, true]);
            oriented.reverse();
            assert_eq!(keep(&oriented), [true, true, false]);
        }
        let mut related = rows.clone();
        let block = b"GGCAATAAGC";
        related[1].sequence.extend_from_slice(block);
        related[2].sequence = [block.as_slice(), &related[2].sequence].concat();
        assert!(keep(&related)[0]);
        related[2].sequence = reverse_complement_sequence(&related[2].sequence);
        assert!(keep(&related)[0]);
        let mut shared = paired_stitch_parent();
        shared.sequence = reverse_complement_sequence(&rows[0].sequence);
        rows.push(shared);
        assert!(keep(&rows)[0]); // even a weaker joint placement vetoes this screen
        rows[3] = rows[1].clone();
        rows[3].sequence[11] = b'A';
        assert!(keep(&rows)[0]); // tie for best prefix
        rows[3].pair_support -= 1;
        assert!(!keep(&rows)[0]);
        rows.pop();
        for alternative in [
            b"AACCGTTAGACTAAA".as_slice(), // anchor shorter than 2k
            b"AACCGTTAGGCTAA",             // less than k beyond the fork
            b"AACCGTTAGGATCAAT",
        ] {
            // the two matches touch
            let mut trial = rows.clone();
            trial[1].sequence = alternative.to_vec();
            assert!(keep(&trial)[0]);
        }
        rows[0].non_dominant_transitions = 1;
        assert!(keep(&rows)[0]);
    }

    #[test]
    fn long_fold_requires_a_reachable_unobserved_turn_and_an_intact_core() {
        use mintx_cdbg::OrientedUnitig;
        let k = 23;
        let config = paired_selection_config(k);
        let arm = low_k_thread_dna(160, 12457);
        let sequence = [
            arm.clone(),
            low_k_thread_dna(80, 945),
            reverse_complement_sequence(&arm),
        ]
        .concat();
        let graph = low_k_thread_native_graph(std::slice::from_ref(&sequence));
        let (a, x) = (0..graph.store.len())
            .flat_map(|id| [true, false].map(|forward| OrientedUnitig { id, forward }))
            .find_map(|a| {
                graph
                    .successors(a)
                    .iter()
                    .find(|&&x| {
                        graph.successors(x).contains(&a.reverse())
                            && graph.materialize_path(&[a, x, a.reverse()], k).unwrap() == sequence
                    })
                    .map(|&x| (a, x))
            })
            .expect("a long arm, a loop and the reverse arm");
        let mut tx = paired_stitch_parent();
        tx.tier = ConfidenceTier::Discovery;
        tx.non_dominant_transitions = 1;
        tx.ambiguous_transitions = 2;
        tx.pair_support = 50;
        let keep = |tx: &Transcript, cfg: &Config, ev: &EvidenceHypergraph| {
            select_primary(std::slice::from_ref(tx), cfg, &graph, ev)[0]
        };
        for loop_unitig in [x, x.reverse()] {
            tx.path = vec![a, loop_unitig, a.reverse()];
            tx.sequence = graph.materialize_path(&tx.path, k).unwrap();
            let mut ev = EvidenceHypergraph::default();
            ev.add_read(vec![a, loop_unitig]);
            ev.add_read(vec![loop_unitig, a.reverse()]);
            assert!(keep(&tx, &config, &ev));
            ev.capture_ambiguous_pair_links = true;
            assert!(!keep(&tx, &config, &ev));
            let mut cfg = config.clone();
            cfg.max_pair_bridge_hops = 1;
            assert!(keep(&tx, &cfg, &ev));
            cfg.max_pair_bridge_hops = 2;
            let inner = graph.store.unitigs[loop_unitig.id].len - k;
            cfg.max_pair_bridge_bases = inner;
            cfg.max_pair_fragment_bases = inner + k;
            assert!(!keep(&tx, &cfg, &ev));
            cfg.max_pair_bridge_bases -= 1;
            assert!(keep(&tx, &cfg, &ev));
            cfg.max_pair_bridge_bases += 1;
            cfg.max_pair_fragment_bases -= 1;
            assert!(keep(&tx, &cfg, &ev));
            cfg = config.clone();
            cfg.fragment_competitive_prune = false;
            assert!(keep(&tx, &cfg, &ev));
            tx.tier = ConfidenceTier::High;
            assert!(keep(&tx, &config, &ev));
            tx.tier = ConfidenceTier::Discovery;
            tx.long_support = 1;
            assert!(keep(&tx, &config, &ev));
            tx.long_support = 0;
            tx.non_dominant_transitions = 0;
            assert!(keep(&tx, &config, &ev));
            tx.non_dominant_transitions = 1;
            tx.sequence.extend_from_slice(b"ACG");
            assert!(!keep(&tx, &config, &ev));
            let original = tx.sequence[10];
            tx.sequence[10] = if original == b'C' { b'A' } else { b'C' };
            assert!(keep(&tx, &config, &ev));
            tx.sequence[10] = original;
            ev.pair_links.insert((a, a.reverse()), 1);
            assert!(keep(&tx, &config, &ev));
            ev.pair_links.clear();
            ev.ambiguous_pair_links.insert((a, a.reverse()), 1);
            assert!(keep(&tx, &config, &ev));
            ev.ambiguous_pair_links.clear();
            ev.add_read(tx.path.clone());
            assert!(keep(&tx, &config, &ev));
        }
    }

    #[test]
    fn fold_support_includes_outer_unitigs_but_counts_each_junction_once() {
        use mintx_cdbg::OrientedUnitig;
        let config = paired_selection_config(23);
        let arm = low_k_thread_dna(160, 12457);
        let sequence = [
            arm.clone(),
            low_k_thread_dna(80, 945),
            reverse_complement_sequence(&arm),
        ]
        .concat();
        // Split the arm at a fork. Neither unitig contributes 4k on its own.
        let mut branch = arm[..95].to_vec();
        branch.push(if arm[95] == b'C' { b'A' } else { b'C' });
        branch.extend(low_k_thread_dna(60, 639));
        let graph = low_k_thread_native_graph(&[sequence.clone(), branch]);
        let mut tx = paired_stitch_parent();
        tx.path = (0..graph.store.len())
            .flat_map(|id| [true, false].map(|forward| OrientedUnitig { id, forward }))
            .find_map(|a| {
                graph.successors(a).iter().find_map(|&b| {
                    graph.successors(b).iter().find_map(|&x| {
                        let path = vec![a, b, x, b.reverse(), a.reverse()];
                        graph
                            .materialize_path(&path, config.k)
                            .is_ok_and(|s| s == sequence)
                            .then_some(path)
                    })
                })
            })
            .unwrap();
        tx.sequence = sequence;
        tx.tier = ConfidenceTier::Discovery;
        tx.non_dominant_transitions = 1;
        let (a, b) = (tx.path[0], tx.path[1]);
        let mut ev = EvidenceHypergraph::default();
        ev.capture_ambiguous_pair_links = true;
        let keep = |t: &Transcript, e: &EvidenceHypergraph| {
            select_primary(std::slice::from_ref(t), &config, &graph, e)[0]
        };
        assert!(!keep(&tx, &ev));
        ev.ambiguous_pair_links.insert((b, a.reverse()), 1);
        assert!(keep(&tx, &ev));
        ev.ambiguous_pair_links.clear();
        let span = graph.store.unitigs[a.id].len + graph.store.unitigs[b.id].len - 2 * config.k;
        tx.sequence.resize(4 * span, b'A');
        assert!(!keep(&tx, &ev));
        tx.sequence.push(b'A');
        assert!(keep(&tx, &ev));
    }

    #[test]
    fn weak_paired_crossovers_require_disconnected_arms_and_one_unlinked_class() {
        use mintx_cdbg::OrientedUnitig;
        use mintx_evidence::EvidenceClass;
        let config = paired_selection_config(23);
        for (span, flank, bubble, shared_entry) in [
            (46, 130, false, false),
            (47, 92, false, false),
            (48, 130, false, false),
            (46, 91, false, false),
            (46, 130, true, false),
            (46, 130, false, true),
        ] {
            // A-X-B competes with A-D and E-B. In the bubble, D reaches E
            // through several more junctions on a longer splice path.
            let x = low_k_thread_dna(span, 112);
            let prefix = low_k_thread_dna(flank, 221);
            let suffix = low_k_thread_dna(130, 322);
            let change = |b| if b == b'G' { b'T' } else { b'G' };
            let mut left = prefix.clone();
            left.extend(&x[..23]);
            left.push(change(x[23]));
            left.extend(low_k_thread_dna(90, 456));
            let mut right = low_k_thread_dna(90, 920);
            if shared_entry {
                // A and E share their start but D never reaches E. In the
                // reverse test this becomes a common exit.
                right[..23].copy_from_slice(&prefix[..23]);
                right[23] = change(prefix[23]);
            }
            right.push(change(x[span - 24]));
            right.extend(&x[span - 23..]);
            right.extend(&suffix);
            let sequence = [prefix, x, suffix].concat();
            let graph = if bubble {
                left.extend(right);
                let mut variant = left.clone();
                for i in [flank + 70, flank + 150] {
                    variant[i] = change(variant[i]);
                }
                low_k_thread_native_graph(&[sequence.clone(), left, variant])
            } else {
                low_k_thread_native_graph(&[sequence.clone(), left, right])
            };
            let (a, x) = (0..graph.store.unitigs.len())
                .flat_map(|id| [true, false].map(|forward| OrientedUnitig { id, forward }))
                .filter(|&a| graph.predecessors(a).is_empty() && graph.successors(a).len() == 2)
                .find_map(|a| {
                    graph
                        .successors(a)
                        .iter()
                        .find(|u| graph.store.unitigs[u.id].len == span)
                        .map(|&x| (a, x))
                })
                .unwrap();
            let b = graph.successors(x)[0];
            let d = *graph.successors(a).iter().find(|&&u| u != x).unwrap();
            let e = *graph.predecessors(b).iter().find(|&&u| u != x).unwrap();
            let class = |path, pair_support| EvidenceClass {
                path,
                pair_support,
                read_support: 0,
                long_support: 0,
            };
            let mut tx = paired_stitch_parent();
            tx.sequence = sequence;
            tx.tier = ConfidenceTier::Discovery;
            tx.read_support = 10;
            tx.ambiguous_transitions = 2;
            tx.non_dominant_transitions = 2;
            let keep = |t: &Transcript, ev: &EvidenceHypergraph| {
                select_primary(std::slice::from_ref(t), &config, &graph, ev)[0]
            };
            let protected = bubble || shared_entry || span > 47 || flank < 92;
            for path in [vec![a, x, b], vec![b.reverse(), x.reverse(), a.reverse()]] {
                tx.path = path;
                let mut ev = EvidenceHypergraph::default();
                ev.classes.push(class(vec![d.reverse(), a.reverse()], 8));
                ev.classes.push(class(vec![e, b], 8));
                ev.classes.push(class(vec![a, x, b], 2));
                assert!(keep(&tx, &ev));
                ev.capture_ambiguous_pair_links = true;
                assert_eq!(keep(&tx, &ev), protected);
                tx.tier = ConfidenceTier::High;
                assert!(keep(&tx, &ev));
                tx.tier = ConfidenceTier::Discovery;
                tx.long_support = 1;
                assert!(keep(&tx, &ev));
                tx.long_support = 0;
                tx.non_dominant_transitions = 1;
                assert!(keep(&tx, &ev));
                tx.non_dominant_transitions = 2;
                ev.classes[2].pair_support = 3;
                assert!(keep(&tx, &ev));
                ev.classes[2].pair_support = 1;
                assert_eq!(keep(&tx, &ev), protected);
                ev.classes[2].read_support = 1;
                assert!(keep(&tx, &ev));
                ev.classes[2].read_support = 0;
                ev.classes.push(class(vec![x.reverse(), a.reverse()], 1));
                assert!(keep(&tx, &ev));
                ev.classes.pop();
                ev.classes[2].path = vec![x, b, a, x];
                assert!(keep(&tx, &ev));
                ev.classes[2].path = vec![a, x, b];
                ev.pair_links.insert((a, b), 1);
                assert!(keep(&tx, &ev));
                ev.pair_links.clear();
                ev.ambiguous_pair_links
                    .insert((b.reverse(), x.reverse()), 1);
                assert!(keep(&tx, &ev));
                ev.ambiguous_pair_links.clear();
                ev.classes[0].pair_support = 7;
                assert!(keep(&tx, &ev));
                ev.classes[0].path.extend([d.reverse(), a.reverse()]);
                assert!(keep(&tx, &ev));
            }
        }
    }

    #[test]
    fn unsupported_arms_require_multiple_forks_and_stronger_alternatives() {
        use mintx_cdbg::OrientedUnitig;
        use mintx_evidence::EvidenceClass;
        let config = paired_selection_config(23);
        for span in [24, 45, 46, 70] {
            // A -> X -> B with other paths A -> C and D -> B. The two
            // junction k-mers overlap in X when its length is less than 2k.
            let x = low_k_thread_dna(span, 112);
            let mut prefix = low_k_thread_dna(50, 221);
            prefix.push(b'A');
            let mut suffix = vec![b'C'];
            suffix.extend(low_k_thread_dna(50, 322));
            let change = |b| if b == b'G' { b'T' } else { b'G' };
            let mut alternate_left = prefix.clone();
            alternate_left.extend(&x[..23]);
            alternate_left.push(change(x[23]));
            alternate_left.extend(low_k_thread_dna(40, 456));
            let mut alternate_right = low_k_thread_dna(40, 920);
            alternate_right.push(change(x[span - 24]));
            alternate_right.extend(&x[span - 23..]);
            alternate_right.extend(&suffix);
            let sequence = [prefix, x, suffix].concat();
            let mut other_start = sequence.clone();
            other_start[20] = change(other_start[20]);
            let graph = low_k_thread_native_graph(&[
                sequence.clone(),
                alternate_left,
                alternate_right,
                other_start,
            ]);
            let a = (0..graph.store.unitigs.len())
                .flat_map(|id| [true, false].map(|forward| OrientedUnitig { id, forward }))
                .find(|&u| {
                    graph.successors(u).len() == 2
                        && graph.predecessors(u).len() == 2
                        && graph
                            .successors(u)
                            .iter()
                            .any(|&next| graph.successors(next).len() == 1)
                })
                .unwrap();
            let start = graph.predecessors(a)[0];
            let middle = *graph
                .successors(a)
                .iter()
                .find(|&&u| graph.successors(u).len() == 1)
                .unwrap();
            assert_eq!(graph.store.unitigs[middle.id].len, span);
            let b = graph.successors(middle)[0];
            let c = *graph.successors(a).iter().find(|&&u| u != middle).unwrap();
            let d = *graph
                .predecessors(b)
                .iter()
                .find(|&&u| u != middle)
                .unwrap();
            let class = |path, pair_support| EvidenceClass {
                path,
                pair_support,
                read_support: 0,
                long_support: 0,
            };
            let mut tx = paired_stitch_parent();
            tx.tier = ConfidenceTier::Discovery;
            tx.read_support = 8;
            tx.pair_support = 2;
            tx.sequence = sequence;
            tx.ambiguous_transitions = 2;
            tx.non_dominant_transitions = 2;
            tx.unsupported_ambiguous_transitions = 2;
            let keep = |t: &Transcript, ev: &EvidenceHypergraph| {
                select_primary(std::slice::from_ref(t), &config, &graph, ev)[0]
            };
            for path in [
                vec![start, a, middle, b],
                vec![b.reverse(), middle.reverse(), a.reverse(), start.reverse()],
            ] {
                tx.path = path;
                let mut ev = EvidenceHypergraph::default();
                ev.classes.push(class(vec![c.reverse(), a.reverse()], 10));
                ev.classes.push(class(vec![d, b], 8));
                assert!(keep(&tx, &ev)); // a tie does not overrule the seed
                ev.classes[0].pair_support = 11;
                assert!(!keep(&tx, &ev));
                tx.unsupported_ambiguous_transitions = 1;
                assert!(keep(&tx, &ev));
                tx.unsupported_ambiguous_transitions = 2;
                tx.long_support = 1;
                assert!(keep(&tx, &ev));
                tx.long_support = 0;
                tx.tier = ConfidenceTier::High;
                assert!(keep(&tx, &ev));
                tx.tier = ConfidenceTier::Discovery;
                ev.ambiguous_pair_links
                    .insert((middle.reverse(), a.reverse()), 1);
                assert!(keep(&tx, &ev));
                ev.ambiguous_pair_links.clear();
                // An ambiguous placement two steps away still reaches X.
                ev.ambiguous_pair_links.insert((start, middle), 1);
                assert!(keep(&tx, &ev));
                ev.ambiguous_pair_links.clear();
                ev.pair_links.insert((a, b), 1);
                assert_eq!(keep(&tx, &ev), span < 46);
                ev.pair_links.clear();
                ev.classes[1].pair_support = 7;
                assert_eq!(keep(&tx, &ev), span < 46);
                ev.classes.pop();
                assert_eq!(keep(&tx, &ev), span < 46);
                ev.classes.push(EvidenceClass {
                    read_support: 1,
                    ..class(vec![a, middle], 0)
                });
                assert!(keep(&tx, &ev));
            }
        }
    }

    #[test]
    fn unsupported_crossovers_require_two_unanimous_alternatives_and_no_link() {
        use mintx_cdbg::OrientedUnitig;
        use mintx_evidence::EvidenceClass;
        for span in [23, 46, 47] {
            // Two transcripts share either one junction k-mer or a short unitig.
            let middle = low_k_thread_dna(span, 128);
            let arm = |base, seed| {
                let mut seq = low_k_thread_dna(38, seed);
                seq.push(base);
                seq.extend(&middle);
                seq.push(base);
                seq.extend(low_k_thread_dna(37, seed + 1));
                seq
            };
            let graph = low_k_thread_native_graph(&[arm(b'A', 51), arm(b'C', 91)]);
            let first = (0..graph.store.unitigs.len())
                .flat_map(|id| [true, false].map(|forward| OrientedUnitig { id, forward }))
                .find(|&u| {
                    graph.successors(u).len() == if span == 23 { 2 } else { 1 }
                        && graph.predecessors(u).is_empty()
                })
                .unwrap();
            let mut path = vec![first];
            if span > 23 {
                let shared = graph.successors(first)[0];
                assert_eq!(graph.store.unitigs[shared.id].len, span);
                path.push(shared);
            }
            let exits = graph.successors(*path.last().unwrap());
            let last = exits[0];
            path.push(last);
            let other = *graph
                .predecessors(path[1])
                .iter()
                .find(|&&u| u != first)
                .unwrap();
            let mut left = path.clone();
            *left.last_mut().unwrap() = exits[1];
            let mut right = path.clone();
            right[0] = other;
            let mut evidence = EvidenceHypergraph::default();
            let paired = |path, pair_support| EvidenceClass {
                path,
                pair_support,
                read_support: 0,
                long_support: 0,
            };
            evidence
                .classes
                .push(paired(reverse_oriented_path(left), 8));
            evidence.classes.push(paired(right, 7));
            let mut tx = paired_stitch_parent();
            tx.tier = ConfidenceTier::Discovery;
            tx.ambiguous_transitions = 2;
            tx.unsupported_ambiguous_transitions = 1;
            tx.non_dominant_transitions = 1;
            tx.path = path.clone();
            tx.read_support = 8; // Still eligible when the pair threshold is disabled.
            let mut config = paired_selection_config(23);
            let keep = |t: &Transcript, ev: &EvidenceHypergraph, cfg: &Config| {
                select_primary(std::slice::from_ref(t), cfg, &graph, ev)[0]
            };
            assert!(keep(&tx, &evidence, &config));
            evidence.classes[1].pair_support += 1;
            assert_eq!(keep(&tx, &evidence, &config), span > 46);
            if span > 46 {
                continue;
            }
            tx.path = reverse_oriented_path(tx.path);
            assert!(!keep(&tx, &evidence, &config));
            tx.long_support = 1;
            assert!(keep(&tx, &evidence, &config));
            tx.long_support = 0;
            tx.tier = ConfidenceTier::High;
            assert!(keep(&tx, &evidence, &config));
            tx.tier = ConfidenceTier::Discovery;
            tx.unsupported_ambiguous_transitions = 0;
            assert!(keep(&tx, &evidence, &config));
            tx.unsupported_ambiguous_transitions = 1;
            config.discovery_min_pair_support = 0;
            assert!(keep(&tx, &evidence, &config));
            config.discovery_min_pair_support = 2;
            config.fragment_competitive_prune = false;
            assert!(keep(&tx, &evidence, &config));
            config.fragment_competitive_prune = true;
            config.right = None;
            assert!(keep(&tx, &evidence, &config));
            config.right = Some(PathBuf::from("right.fq"));
            evidence.pair_links.insert((first, last), 1);
            assert!(keep(&tx, &evidence, &config));
            evidence.pair_links.clear();
            evidence
                .ambiguous_pair_links
                .insert((last.reverse(), first.reverse()), 1);
            assert!(keep(&tx, &evidence, &config));
            evidence.ambiguous_pair_links.clear();
            evidence.add_read(path);
            assert!(keep(&tx, &evidence, &config));
        }
    }

    #[test]
    fn competing_paths_need_strictly_stronger_supported_evidence_at_both_ends() {
        let mut config = paired_selection_config(5);
        let graph = low_k_thread_native_graph(&[low_k_thread_dna(80, 71)]);
        let evidence = EvidenceHypergraph::default();
        let select = |tx: &[Transcript], cfg: &Config| select_primary(tx, cfg, &graph, &evidence);
        let mut weak = paired_stitch_parent();
        weak.tier = ConfidenceTier::Discovery;
        weak.read_support = 0;
        weak.ambiguous_transitions = 3;
        weak.non_dominant_transitions = 2;
        weak.unsupported_ambiguous_transitions = 1;
        let mut left = paired_stitch_parent();
        left.sequence = b"AACCGTTCATATGCCTTGAA".to_vec();
        left.pair_support = 3;
        let mut right = paired_stitch_parent();
        right.sequence = reverse_complement_sequence(b"GCAGCAATGACCTGTGGATC");
        right.pair_support = 3;
        let mut inputs = [weak, left, right];
        assert_eq!(select(&inputs, &config), [false, true, true]);
        assert_eq!(select(&inputs[..2], &config), [true, true]);
        let mut shared = paired_stitch_parent();
        shared.sequence = b"AACCGTTCCTGATGGATC".to_vec();
        for reverse in [false, true] {
            if reverse {
                shared.sequence = reverse_complement_sequence(&shared.sequence);
            }
            let mut candidates = inputs.to_vec();
            shared.pair_support = 2;
            candidates.push(shared.clone());
            assert!(!select(&candidates, &config)[0]);
            candidates[3].pair_support = 3;
            assert!(select(&candidates, &config)[0]);
            candidates[3].unsupported_ambiguous_transitions = 1;
            assert!(!select(&candidates, &config)[0]);
        }
        inputs[2].pair_support = 2;
        assert!(select(&inputs, &config)[0]);
        inputs[2].pair_support = 3;
        inputs[2].unsupported_ambiguous_transitions = 1;
        assert!(select(&inputs, &config)[0]);
        inputs[2].unsupported_ambiguous_transitions = 0;
        inputs[0].read_support = 1;
        assert!(select(&inputs, &config)[0]);
        inputs[0].read_support = 0;
        inputs[0].long_support = 1;
        assert!(select(&inputs, &config)[0]);
        inputs[0].long_support = 0;
        inputs[0].tier = ConfidenceTier::High;
        assert!(select(&inputs, &config)[0]);
        inputs[0].tier = ConfidenceTier::Discovery;
        config.fragment_competitive_prune = false;
        assert!(select(&inputs, &config)[0]);
        config.fragment_competitive_prune = true;
        config.right = None;
        assert!(select(&inputs, &config)[0]);
    }

    #[test]
    fn disputed_join_checks_distinct_read_placements_and_keeps_the_originals() {
        let root = std::env::temp_dir().join(format!("mintx-disputed-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let mut config = paired_inset_config(&root);
        config.fragment_competitive_prune = true;
        let mut a = paired_stitch_parent();
        a.read_support = 1;
        a.pair_support = 4;
        let mut b = a.clone();
        b.sequence = b"GCACTTGGATATTGCACCCATACGTG".to_vec();
        let canonical = |seq: &[u8]| seq.to_vec().min(reverse_complement_sequence(seq));
        let expected = canonical(b"AACCGTTAGGCACTTGGATATTGCACCCATACGTG");
        for threads in [1, 4] {
            config.threads = threads;
            for distinct in [false, true] {
                let mut left = String::new();
                let mut right = String::new();
                for j in 0..3 {
                    let offset = if distinct { j } else { 0 };
                    let bases = std::str::from_utf8(&b.sequence[5 - offset..15]).unwrap();
                    left.push_str(&format!(
                        "@p{j}/1\n{bases}\n+\n{}\n",
                        "I".repeat(bases.len())
                    ));
                    right.push_str(&format!("@p{j}/2\nAACCAACC\n+\nIIIIIIII\n"));
                }
                fs::write(&config.left, left).unwrap();
                fs::write(config.right.as_ref().unwrap(), right).unwrap();
                let mut result = InferenceResult {
                    transcripts: vec![a.clone(), b.clone()],
                    ..Default::default()
                };
                let stats = stitch_reciprocal_overlaps(
                    &mut result,
                    &config,
                    &[],
                    &Default::default(),
                    false,
                )
                .unwrap();
                assert_eq!(stats.accepted, usize::from(distinct));
                assert_eq!(result.transcripts[0].sequence, canonical(&a.sequence));
                assert_eq!(result.transcripts[1].sequence, canonical(&b.sequence));
                if distinct {
                    assert_eq!(result.transcripts[2].sequence, expected);
                }
            }
        }
        fs::remove_dir_all(root).unwrap();
    }

    fn paired_inset_config(root: &Path) -> Config {
        let mut config = low_k_thread_test_config(root);
        config.right = Some(root.join("mate.fq"));
        config.k = 5;
        config.revcomp_left = false;
        config.reciprocal_overlap_stitch = true;
        config.overlap_stitch_min_overlap = 10;
        config.overlap_stitch_max_overlap = 21;
        config.overlap_stitch_min_novel = 8;
        config.terminal_extension_max_bases = 20;
        config.terminal_extension_min_support = 1;
        config.terminal_extension_dominance = 1.0;
        config.discovery_min_pair_support = 2;
        config.max_pair_fragment_bases = 30;
        config.paired_terminal_extension_rounds = 1;
        config.paired_terminal_extension_min_mate_kmers = 2;
        config
    }

    #[test]
    fn singleton_repair_requires_a_stop_and_concordant_spanning_pairs() {
        let mut config = paired_inset_config(&std::env::temp_dir());
        let check = |tails: &[&[u8]], config: &Config| {
            let mut votes = [EndConsensus::default()];
            for tail in tails {
                fold_terminal_observation((0, EndSide::Suffix, tail.to_vec()), &mut votes);
            }
            confirmed_overhang(b'C', &votes[0].suffix, votes[0].suffix_stops, config)
        };
        let valid: &[&[u8]] = &[b"C", b"ATTGCA", b"ATTGCAT"];
        assert_eq!(check(valid, &config).unwrap(), b"ATTGCA");
        for invalid in [
            &[b"ATTGCA".as_slice(), b"ATTGCAT"][..],
            &[b"C", b"ATTGCA"],
            &[b"CT", b"ATTGCA", b"ATTGCAT"],
            &[b"C", b"C", b"ATTGCA", b"ATTGCAT"],
            &[b"C", b"ATTGCA", b"ATTGCA"],
            &[b"C", b"ATTGC", b"ATTGCAT"],
            &[b"C", b"ATTGCA", b"ATTGCAT", b"G"],
            &[b"C", b"ATTGCA", b"ATTGCAT", b"ATTGCT"],
        ] {
            assert!(check(invalid, &config).is_none(), "{invalid:?}");
        }
        config.terminal_extension_dominance = 2.1;
        assert!(check(valid, &config).is_none());
        config.terminal_extension_dominance = 1.0;
        config.terminal_extension_min_support = 3;
        assert!(check(valid, &config).is_none());
    }

    #[test]
    fn singleton_repair_tracks_read_ends_and_suppresses_old_rescue_copies() {
        let root = std::env::temp_dir().join(format!("mintx-repair-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let mut config = paired_inset_config(&root);
        config.fragment_competitive_prune = true;
        config.paired_terminal_extension_rounds = 2;
        let mut left = String::new();
        let mut right = String::new();
        for (i, strand) in [b"GCACTTGGATC".as_slice(), b"TGGATATTGCA", b"TGGATATTGCAT"]
            .into_iter()
            .enumerate()
        {
            let read = String::from_utf8(reverse_complement_sequence(strand)).unwrap();
            left.push_str(&format!("@r{i}/1\n{read}\n+\n{}\n", "I".repeat(read.len())));
            right.push_str(&format!("@r{i}/2\nGCACTTGGAT\n+\nIIIIIIIIII\n"));
        }
        fs::write(&config.left, left).unwrap();
        fs::write(config.right.as_ref().unwrap(), right).unwrap();
        for (threads, flip) in [(1, false), (4, true)] {
            config.threads = threads;
            let orient = |seq: &[u8]| {
                if flip {
                    reverse_complement_sequence(seq)
                } else {
                    seq.to_vec()
                }
            };
            let mut parent = paired_stitch_parent();
            parent.pair_support = 4;
            parent.read_support = 1;
            let old = parent.sequence.clone();
            let expected = b"AACCGTTAGGCACTTGGATATTGCA";
            parent.sequence = orient(b"AACCGTTAGGCACT");
            let mut result = InferenceResult {
                transcripts: vec![parent],
                ..Default::default()
            };
            let reads = extend_transcript_terminals(&mut result, &config, 1, 1, 1.0, 20).unwrap();
            assert_eq!(result.transcripts[0].sequence, orient(&old));
            assert_eq!(reads.read_ends[0].prefix_singleton, flip);
            assert_eq!(reads.read_ends[0].suffix_singleton, !flip);
            // The identical boundary in graph sequence must survive untouched.
            let (unchanged, _) = extend_transcript_terminals_paired(
                &mut result,
                &config,
                &[ReadExtensions::default()],
            )
            .unwrap();
            assert_eq!(unchanged.records, 0);
            assert_eq!(result.transcripts[0].sequence, orient(&old));
            let mut duplicate = result.transcripts[0].clone();
            duplicate.sequence = reverse_complement_sequence(&old);
            let (paired, alternatives) =
                extend_transcript_terminals_paired(&mut result, &config, &reads.read_ends).unwrap();
            assert_eq!((paired.records, paired.bases), (1, 5));
            assert_eq!(paired.displaced, vec![old]);
            assert_eq!(result.transcripts[0].sequence, orient(expected));
            result.transcripts.push(duplicate);
            let stitch =
                stitch_reciprocal_overlaps(&mut result, &config, &alternatives, &paired, false)
                    .unwrap();
            assert_eq!(stitch.canonical_duplicates, 1);
            assert_eq!(result.transcripts.len(), 1);
            assert_eq!(result.transcripts[0].sequence, expected);
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn paired_alternative_requires_consensus_and_keeps_both_parents() {
        let root = std::env::temp_dir().join(format!("mintx-paired-inset-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let config = paired_inset_config(&root);
        let parent = paired_stitch_parent();
        let mut partner = parent.clone();
        partner.sequence = b"GCACTTGGATATTGCACCCATACGTG".to_vec();
        let canonical = |s: &[u8]| s.to_vec().min(reverse_complement_sequence(s));
        let expected = canonical(b"AACCGTTAGGCACTTGGATATTGCACCCATACGTG");
        for flip in [false, true] {
            for (votes, opposing, ok) in [(1, 0, false), (2, 1, false), (3, 1, true), (2, 0, true)]
            {
                let mut a = String::new();
                let mut b = String::new();
                for i in 0..votes + opposing {
                    let strand = if i < votes {
                        b"TGGATATTGCA"
                    } else {
                        b"TGGATGTTGCA"
                    };
                    let read = String::from_utf8(reverse_complement_sequence(strand)).unwrap();
                    a.push_str(&format!("@r{i}/1\n{read}\n+\nIIIIIIIIIII\n"));
                    b.push_str(&format!("@r{i}/2\nGCACTTGGAT\n+\nIIIIIIIIII\n"));
                }
                fs::write(&config.left, a).unwrap();
                fs::write(config.right.as_ref().unwrap(), b).unwrap();
                let mut tx = parent.clone();
                if flip {
                    tx.sequence = reverse_complement_sequence(&tx.sequence);
                }
                let mut inference = InferenceResult {
                    transcripts: vec![tx.clone()],
                    ..Default::default()
                };
                let (_, alts) =
                    extend_transcript_terminals_paired(&mut inference, &config, &[]).unwrap();
                assert_eq!(inference.transcripts[0].sequence, tx.sequence);
                assert_eq!(
                    alts.len(),
                    usize::from(ok),
                    "flip={flip}, votes={votes}, opposing={opposing}"
                );
                inference.transcripts.push(partner.clone());
                let stats = stitch_reciprocal_overlaps(
                    &mut inference,
                    &config,
                    &alts,
                    &Default::default(),
                    false,
                )
                .unwrap();
                assert_eq!(stats.accepted, usize::from(ok));
                assert_eq!(
                    inference.transcripts[0].sequence,
                    canonical(&parent.sequence)
                );
                assert_eq!(
                    inference.transcripts[1].sequence,
                    canonical(&partner.sequence)
                );
                if ok {
                    assert_eq!(inference.transcripts[2].sequence, expected);
                }
            }
        }
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn a_deeper_paired_anchor_can_correct_either_strand_without_changing_its_parent() {
        let mut config = low_k_thread_test_config(&std::env::temp_dir());
        config.k = 5;
        config.right = Some(PathBuf::from("right.fq"));
        config.reciprocal_overlap_stitch = true;
        config.overlap_stitch_min_overlap = 10;
        config.overlap_stitch_max_overlap = 21;
        config.overlap_stitch_min_novel = 8;
        config.terminal_extension_max_bases = 20;
        config.terminal_extension_min_support = 1;
        config.terminal_extension_dominance = 1.0;
        config.discovery_min_pair_support = 2;
        config.revcomp_left = false;
        let dna = b"TAACCGTTAGGCACTTGGCTCATTGCAACCTGAGTACC";
        let read = reverse_complement_sequence(&dna[12..26]);
        let mate = &dna[5..17];
        let canonical = |s: &[u8]| s.to_vec().min(reverse_complement_sequence(s));
        for flip in [false, true] {
            let mut parent = paired_stitch_parent();
            parent.sequence.insert(0, dna[0]);
            if flip {
                parent.sequence = reverse_complement_sequence(&parent.sequence);
            }
            let mut inference = InferenceResult {
                transcripts: vec![parent.clone()],
                ..Default::default()
            };
            let inset = inset_parents(&inference, &config);
            assert_eq!(inset.len(), 2);
            let index = TerminalEndIndex::build_paired(&inference, config.k, inset, &[]);
            let mut votes = vec![EndConsensus::default(); 3];
            for _ in 0..2 {
                let mut observations = vec![];
                collect_paired_terminal_observations(
                    (&read, &dna[12..26]),
                    (mate, &reverse_complement_sequence(mate)),
                    None,
                    &index,
                    &inference,
                    config.k,
                    20,
                    30,
                    2,
                    &mut observations,
                );
                assert_eq!(observations.len(), 1);
                assert_eq!(observations[0].0, 2);
                let (id, side, tail, _) = observations.pop().unwrap();
                fold_terminal_observation((id, side, tail), &mut votes);
            }
            let proposals =
                paired_stitch_alternatives(&inference, index.inset, votes.split_off(1), &config);
            assert_eq!(proposals.len(), 1);
            assert_eq!(proposals[0].replaced, 3);
            let mut partner = paired_stitch_parent();
            partner.sequence = dna[8..].to_vec();
            inference.transcripts.push(partner);
            let stats = stitch_reciprocal_overlaps(
                &mut inference,
                &config,
                &proposals,
                &Default::default(),
                false,
            )
            .unwrap();
            assert_eq!(stats.accepted, 1);
            assert_eq!(
                inference.transcripts[0].sequence,
                canonical(&parent.sequence)
            );
            assert_eq!(inference.transcripts[2].sequence, canonical(dna));
        }
    }

    #[test]
    fn paired_insets_never_pool_votes_or_resolve_disagreeing_edits() {
        let mut config = low_k_thread_test_config(&std::env::temp_dir());
        config.k = 5;
        config.terminal_extension_min_support = 1;
        config.overlap_stitch_min_overlap = 10;
        let inference = InferenceResult {
            transcripts: vec![paired_stitch_parent()],
            ..Default::default()
        };
        let proposals = |support, deeper: &[u8]| {
            let ids = vec![
                TerminalInset {
                    parent: 0,
                    bases: 1,
                },
                TerminalInset {
                    parent: 0,
                    bases: 4,
                },
            ];
            let mut votes = vec![EndConsensus::default(); 2];
            for _ in 0..support {
                add_consensus_bases(&mut votes[0].suffix, b"AATTGC".iter().copied());
                add_consensus_bases(&mut votes[1].suffix, deeper.iter().copied());
            }
            paired_stitch_alternatives(&inference, ids, votes, &config)
        };
        assert!(proposals(1, b"GATAATTGC").is_empty());
        assert!(proposals(2, b"GCTCATTGC").is_empty());
        assert_eq!(proposals(2, b"GATAATTGC").len(), 1);
    }

    #[test]
    fn inset_consensus_allows_one_internal_edit_and_requires_extension_beyond_it() {
        let mut config = low_k_thread_test_config(&std::env::temp_dir());
        config.k = 5;
        config.overlap_stitch_min_overlap = 10;
        config.terminal_extension_min_support = 1;
        config.terminal_extension_dominance = 1.0;
        let parent = b"AACCGTTAGGCACTTGGATC";
        let propose = |bases: &[u8], votes| {
            let mut counts = Vec::new();
            for _ in 0..votes {
                add_consensus_bases(&mut counts, bases.iter().copied());
            }
            alternate_tail(parent, &counts, 4, &config)
        };
        // The last four bases are GATC. Only the A is disputed.
        let (result, replaced) = propose(b"GCTCATTGC", 2).unwrap();
        assert_eq!(result, b"AACCGTTAGGCACTTGGCTCATTGC");
        assert_eq!(replaced, 3);
        assert!(propose(b"GCTCATTGC", 1).is_none());
        assert!(propose(b"GCTCATTG", 2).is_none());
        assert!(propose(b"GATCATTGC", 2).is_none());
        assert!(propose(b"GCCAATTGC", 2).is_none());
    }

    #[test]
    fn paired_terminal_observation_requires_a_nearby_compatible_mate() {
        let sequence = b"AACCGTTAGGCACTTGGATC".to_vec();
        let inference = InferenceResult {
            transcripts: vec![mintx_infer::Transcript {
                path: Vec::new(),
                sequence: sequence.clone(),
                tier: ConfidenceTier::Discovery,
                confidence: 0.8,
                read_support: 2,
                pair_support: 1,
                long_support: 0,
                ambiguous_transitions: 0,
                min_ambiguous_transition_support: 0,
                non_dominant_transitions: 0,
                unsupported_ambiguous_transitions: 0,
                abundance: 1.0,
            }],
            ..InferenceResult::default()
        };
        let k = 5;
        let index = TerminalEndIndex::build_paired(&inference, k, Vec::new(), &[]);
        let reverse_read = b"GGATCTTAA";
        let read = reverse_complement_sequence(reverse_read);
        let mut accepted = Vec::new();
        collect_paired_terminal_observations(
            (&read, reverse_read),
            (b"GCACTTGGAT", b"ATCCAAGTGC"),
            None,
            &index,
            &inference,
            k,
            20,
            30,
            2,
            &mut accepted,
        );
        assert_eq!(accepted, vec![(0, EndSide::Suffix, b"TTAA".to_vec(), None)]);

        let mut rejected = Vec::new();
        collect_paired_terminal_observations(
            (&read, reverse_read),
            (b"TTTTTAAAAA", b"TTTTTAAAAA"),
            None,
            &index,
            &inference,
            k,
            20,
            30,
            2,
            &mut rejected,
        );
        assert!(rejected.is_empty());

        let read = b"TTAACCGTT";
        let reverse_mate = b"AACCGTTAG";
        let mut accepted = Vec::new();
        collect_paired_terminal_observations(
            (read, &reverse_complement_sequence(read)),
            (&reverse_complement_sequence(reverse_mate), reverse_mate),
            None,
            &index,
            &inference,
            k,
            20,
            30,
            2,
            &mut accepted,
        );
        assert_eq!(accepted, vec![(0, EndSide::Prefix, b"TT".to_vec(), None)]);
    }

    #[test]
    fn certified_active_patches_extend_only_matching_primary_path_ends() {
        fn transcript(path: Vec<mintx_cdbg::OrientedUnitig>, sequence: &[u8]) -> Transcript {
            Transcript {
                path,
                sequence: sequence.to_vec(),
                tier: ConfidenceTier::High,
                confidence: 0.8,
                read_support: 4,
                pair_support: 2,
                long_support: 0,
                ambiguous_transitions: 0,
                min_ambiguous_transition_support: 0,
                non_dominant_transitions: 0,
                unsupported_ambiguous_transitions: 0,
                abundance: 1.0,
            }
        }

        let left = mintx_cdbg::OrientedUnitig {
            id: 3,
            forward: true,
        };
        let right = mintx_cdbg::OrientedUnitig {
            id: 7,
            forward: true,
        };
        let untouched = transcript(Vec::new(), b"GGGG");
        let mut inference = InferenceResult {
            transcripts: vec![transcript(vec![left, right], b"AACCGG"), untouched.clone()],
            ..InferenceResult::default()
        };
        let patches = vec![
            ActiveRegionPatch {
                unitig: left.reverse(),
                extension: b"AGT".to_vec(),
                pair_support: 5,
            },
            ActiveRegionPatch {
                unitig: right,
                extension: b"CCA".to_vec(),
                pair_support: 7,
            },
        ];
        let stats = apply_active_region_patches(&mut inference, &patches);
        assert_eq!(stats.patches, 2);
        assert_eq!(stats.records, 1);
        assert_eq!(stats.bases, 6);
        assert_eq!(inference.transcripts[0].sequence, b"ACTAACCGGCCA");
        assert_eq!(inference.transcripts[0].pair_support, 7);
        assert_eq!(inference.transcripts[1].sequence, untouched.sequence);
    }

    #[test]
    fn paired_terminal_extension_restores_only_overextended_parents() {
        fn transcript(sequence: &[u8]) -> mintx_infer::Transcript {
            mintx_infer::Transcript {
                path: Vec::new(),
                sequence: sequence.to_vec(),
                tier: ConfidenceTier::Discovery,
                confidence: 0.8,
                read_support: 8,
                pair_support: 2,
                long_support: 0,
                ambiguous_transitions: 0,
                min_ambiguous_transition_support: 0,
                non_dominant_transitions: 0,
                unsupported_ambiguous_transitions: 0,
                abundance: 0.1,
            }
        }

        let short_parent = transcript(b"AACCGG");
        let long_parent = transcript(b"AACCGGTTAACCGGTTAACC");
        let mut inference = InferenceResult {
            transcripts: vec![
                transcript(b"AACCGGTTAA"),
                transcript(b"AACCGGTTAACCGGTTAACCGG"),
            ],
            ..InferenceResult::default()
        };
        inference.transcripts[0].confidence = 0.86;
        inference.transcripts[1].confidence = 0.83;
        let mut stats = TerminalExtensionResult::default();
        retain_bounded_paired_extensions(
            &mut inference,
            vec![
                Some((short_parent.sequence.clone(), short_parent.confidence)),
                Some((long_parent.sequence, long_parent.confidence)),
            ],
            100,
            &mut stats,
        );
        assert_eq!(inference.transcripts[0].confidence, short_parent.confidence);
        assert_eq!(inference.transcripts[1].confidence, 0.83);
        assert_eq!(stats.preserved_parents, 1);
        assert_eq!(stats.records, 1);
        assert_eq!(stats.bases, 2);
        assert_eq!(inference.transcripts[0].sequence, short_parent.sequence);
        assert_eq!(inference.transcripts[1].sequence, b"AACCGGTTAACCGGTTAACCGG");
    }

    #[test]
    fn primary_guard_preserves_high_tier_and_requires_discovery_evidence() {
        let root = std::env::temp_dir();
        let config = Config {
            left: root.join("left.fq"),
            right: None,
            long_reads: Vec::new(),
            output: root.join("out.fa"),
            report: None,
            confidence: None,
            tier_prefix: None,
            gfa: None,
            low_k_gfa: None,
            bcec_audit: None,
            bcec_insert_bin: 16,
            read_store: None,
            active_regions: None,
            apply_active_regions: false,
            read_store_seed_k: 21,
            read_store_syncmer_s: 11,
            read_store_page_bytes: 1_048_576,
            read_store_max_read_len: 100_000,
            work_dir: root.join("mintx-v2-primary-guard-test"),
            k: 31,
            min_len: 200,
            min_count: 3,
            rescue_min_count: 3,
            rescue_min_mean_quality: 30,
            buckets: 2,
            threads: 1,
            max_bucket_records: 100,
            keep_temps: false,
            revcomp_left: false,
            revcomp_right: false,
            max_pair_bridge_hops: 12,
            max_pair_bridge_bases: 1000,
            max_pair_fragment_bases: 700,
            max_weak_tip_kmers: 0,
            observed_edges: false,
            dominant_edge_min_support: 2,
            dominant_edge_ratio: 1.5,
            coverage_fallback_min: 0.0,
            coverage_fallback_ratio: 2.0,
            max_extension_unitigs: 256,
            max_path_variants: 1,
            whole_path_witness: false,
            accumulated_low_k: 0,
            accumulated_min_unitig_coverage: 3.0,
            accumulated_max_novel_run: 16,
            multi_k_rescue: false,
            multi_k_rescue_min_read_support: 8,
            multi_k_rescue_min_pair_support: 4,
            multi_k_boundary_min_pair_support: 0,
            adaptive_high_k: 0,
            adaptive_high_k_min_pair_support: 4,
            component_flow: false,
            component_flow_min_coverage: 1.0,
            component_flow_max_paths: 64,
            component_flow_max_non_dominant: 6,
            component_flow_max_unsupported: 4,
            joint_path_cover: false,
            joint_path_cover_min_unique_support: 2,
            fragment_competitive_prune: false,
            fragment_prune_min_abundance: 1e-10,
            reciprocal_overlap_stitch: false,
            overlap_stitch_min_overlap: 6,
            overlap_stitch_max_overlap: 30,
            overlap_stitch_min_novel: 6,
            spectral_correction: false,
            corrected_min_count: 2,
            correction_min_gain: 2,
            correction_min_solid_windows: 2,
            correction_max_weak_run: 64,
            correction_anchor_quality: 60,
            correction_rescue_mean_quality: 50,
            correction_rescue_min_anchor_count: 0,
            sparse_correction_recount: false,
            adaptive_solid: false,
            adaptive_solid_correction_rate: 0.2,
            adaptive_solid_min_count: 5,
            primary_min_confidence: 0.0,
            discovery_min_read_support: 8,
            discovery_min_pair_support: 2,
            terminal_extension_iterations: 1,
            terminal_extension_min_support: 2,
            terminal_extension_dominance: 3.0,
            terminal_extension_max_bases: 100,
            paired_terminal_extension_rounds: 0,
            paired_terminal_extension_min_mate_kmers: 2,
        };
        let mut transcript = mintx_infer::Transcript {
            path: Vec::new(),
            sequence: vec![b'A'; 200],
            tier: ConfidenceTier::High,
            confidence: 0.5,
            read_support: 0,
            pair_support: 0,
            long_support: 0,
            ambiguous_transitions: 0,
            min_ambiguous_transition_support: 0,
            non_dominant_transitions: 0,
            unsupported_ambiguous_transitions: 0,
            abundance: 0.0,
        };
        assert!(primary_candidate_passes(&transcript, &config));
        transcript.tier = ConfidenceTier::Discovery;
        assert!(!primary_candidate_passes(&transcript, &config));
        transcript.read_support = 8;
        assert!(primary_candidate_passes(&transcript, &config));
        assert!(path_validated_candidate_passes(&transcript, &config));
        transcript.unsupported_ambiguous_transitions = 1;
        assert!(primary_candidate_passes(&transcript, &config));
        assert!(!path_validated_candidate_passes(&transcript, &config));
        transcript.unsupported_ambiguous_transitions = 0;
        transcript.read_support = 0;
        transcript.pair_support = 2;
        assert!(primary_candidate_passes(&transcript, &config));

        let mut paired = config.clone();
        paired.right = Some(root.join("right.fq"));
        paired.fragment_competitive_prune = true;
        let mut weak = transcript.clone();
        weak.ambiguous_transitions = 3;
        weak.non_dominant_transitions = 3;
        weak.unsupported_ambiguous_transitions = 1;
        assert!(!primary_candidate_passes(&weak, &paired));
        assert!(primary_candidate_passes(&weak, &config));
        weak.read_support = 1;
        assert!(primary_candidate_passes(&weak, &paired));
        assert!(!stitch_supported(&weak, &transcript, &paired));
        weak.read_support = 0;
        weak.long_support = 1;
        assert!(primary_candidate_passes(&weak, &paired));
        weak.long_support = 0;
        weak.unsupported_ambiguous_transitions = 0;
        assert!(primary_candidate_passes(&weak, &paired));
        assert!(stitch_supported(&weak, &transcript, &paired));
        weak.pair_support = 0;
        assert!(!stitch_supported(&weak, &transcript, &paired));
        weak.read_support = 8;
        assert!(stitch_supported(&weak, &transcript, &paired));

        let mut left = transcript.clone();
        left.sequence = b"ACGATCCGTAGGCTAACGTT".to_vec();
        let mut right = transcript;
        right.sequence = b"AACGTTGGCATACCTGAACT".to_vec();
        let joined = b"ACGATCCGTAGGCTAACGTTGGCATACCTGAACT".to_vec();
        let expected = joined.clone().min(reverse_complement_sequence(&joined));
        let mut duplicate = left.clone();
        duplicate.sequence = reverse_complement_sequence(&left.sequence);
        let mut inference = InferenceResult {
            transcripts: vec![left, duplicate, right],
            ..InferenceResult::default()
        };
        let stats =
            stitch_reciprocal_overlaps(&mut inference, &config, &[], &Default::default(), false)
                .unwrap();
        assert_eq!(stats.canonical_duplicates, 1);
        assert_eq!(inference.transcripts.len(), 3);
        assert_eq!(stats.candidates, 1);
        assert_eq!(stats.accepted, 1);
        assert!(inference
            .transcripts
            .iter()
            .any(|transcript| transcript.sequence == expected));
    }

    #[test]
    fn terminal_consensus_preserves_ties_and_stops_at_weak_votes() {
        let counts = [[0, 2, 0, 0], [3, 0, 3, 0], [1, 0, 0, 0], [0, 0, 5, 0]];
        assert_eq!(consensus_sequence(&counts, 2, 1.0, false), b"CA");
        assert_eq!(consensus_sequence(&counts, 2, 1.0, true), b"AC");
        assert_eq!(consensus_sequence(&counts, 2, 1.1, false), b"C");
    }

    #[test]
    fn multi_k_rescue_requires_supported_safe_novel_sequences() {
        fn transcript(base: u8, reads: u32, pairs: u32, unsupported: usize) -> Transcript {
            Transcript {
                path: vec![mintx_cdbg::OrientedUnitig {
                    id: base as usize,
                    forward: true,
                }],
                sequence: vec![base; 200],
                tier: ConfidenceTier::Discovery,
                confidence: 0.8,
                read_support: reads,
                pair_support: pairs,
                long_support: 0,
                ambiguous_transitions: unsupported,
                min_ambiguous_transition_support: 0,
                non_dominant_transitions: 0,
                unsupported_ambiguous_transitions: unsupported,
                abundance: 0.1,
            }
        }

        let root = std::env::temp_dir();
        let config = Config {
            left: root.join("left.fq"),
            right: Some(root.join("right.fq")),
            long_reads: Vec::new(),
            output: root.join("out.fa"),
            report: None,
            confidence: None,
            tier_prefix: None,
            gfa: None,
            low_k_gfa: None,
            bcec_audit: None,
            bcec_insert_bin: 16,
            read_store: None,
            active_regions: None,
            apply_active_regions: false,
            read_store_seed_k: 21,
            read_store_syncmer_s: 11,
            read_store_page_bytes: 1_048_576,
            read_store_max_read_len: 100_000,
            work_dir: root.join("mintx-v2-multi-k-guard-test"),
            k: 31,
            min_len: 200,
            min_count: 3,
            rescue_min_count: 3,
            rescue_min_mean_quality: 30,
            buckets: 2,
            threads: 1,
            max_bucket_records: 100,
            keep_temps: false,
            revcomp_left: false,
            revcomp_right: false,
            max_pair_bridge_hops: 12,
            max_pair_bridge_bases: 1000,
            max_pair_fragment_bases: 700,
            max_weak_tip_kmers: 0,
            observed_edges: false,
            dominant_edge_min_support: 2,
            dominant_edge_ratio: 1.5,
            coverage_fallback_min: 0.0,
            coverage_fallback_ratio: 2.0,
            max_extension_unitigs: 256,
            max_path_variants: 1,
            whole_path_witness: false,
            accumulated_low_k: 23,
            accumulated_min_unitig_coverage: 3.0,
            accumulated_max_novel_run: 16,
            multi_k_rescue: true,
            multi_k_rescue_min_read_support: 8,
            multi_k_rescue_min_pair_support: 4,
            multi_k_boundary_min_pair_support: 0,
            adaptive_high_k: 0,
            adaptive_high_k_min_pair_support: 4,
            component_flow: false,
            component_flow_min_coverage: 1.0,
            component_flow_max_paths: 64,
            component_flow_max_non_dominant: 6,
            component_flow_max_unsupported: 4,
            joint_path_cover: false,
            joint_path_cover_min_unique_support: 2,
            fragment_competitive_prune: false,
            fragment_prune_min_abundance: 1e-10,
            reciprocal_overlap_stitch: false,
            overlap_stitch_min_overlap: 100,
            overlap_stitch_max_overlap: 1000,
            overlap_stitch_min_novel: 100,
            spectral_correction: false,
            corrected_min_count: 2,
            correction_min_gain: 2,
            correction_min_solid_windows: 2,
            correction_max_weak_run: 64,
            correction_anchor_quality: 60,
            correction_rescue_mean_quality: 50,
            correction_rescue_min_anchor_count: 0,
            sparse_correction_recount: false,
            adaptive_solid: false,
            adaptive_solid_correction_rate: 0.2,
            adaptive_solid_min_count: 5,
            primary_min_confidence: 0.0,
            discovery_min_read_support: 8,
            discovery_min_pair_support: 2,
            terminal_extension_iterations: 1,
            terminal_extension_min_support: 2,
            terminal_extension_dominance: 3.0,
            terminal_extension_max_bases: 100,
            paired_terminal_extension_rounds: 0,
            paired_terminal_extension_min_mate_kmers: 2,
        };
        let mut primary = InferenceResult {
            transcripts: vec![transcript(b'A', 20, 0, 0)],
            ..InferenceResult::default()
        };
        let rescue = LowKRescueBuild {
            inference: InferenceResult {
                transcripts: vec![
                    transcript(b'A', 8, 0, 0),
                    transcript(b'C', 8, 0, 0),
                    transcript(b'G', 7, 3, 0),
                    transcript(b'T', 100, 0, 1),
                ],
                ..InferenceResult::default()
            },
            evidence_classes: 4,
        };
        let stats = merge_low_k_transcripts(&mut primary, rescue.inference.transcripts, &config);
        assert_eq!(stats.candidates, 2);
        assert_eq!(stats.accepted, 1);
        assert_eq!(stats.exact_duplicates, 1);
        assert_eq!(primary.transcripts.len(), 2);
        assert!(primary.transcripts[1].path.is_empty());

        // An ineligible first copy cannot block a later eligible one.
        // Within the batch, keep the first passing record and its support.
        let second = vec![
            transcript(b'T', 10, 0, 1),
            transcript(b'T', 11, 0, 0),
            transcript(b'C', 12, 0, 0),
            transcript(b'G', 13, 0, 0),
            transcript(b'T', 14, 0, 0),
        ];
        let stats = merge_low_k_transcripts(&mut primary, second, &config);
        assert_eq!(stats.candidates, 4);
        assert_eq!(stats.exact_duplicates, 2);
        assert_eq!(stats.accepted, 2);
        let empty = merge_low_k_transcripts(&mut primary, Vec::new(), &config);
        assert_eq!(
            (empty.candidates, empty.exact_duplicates, empty.accepted),
            (0, 0, 0)
        );
        assert_eq!(
            primary
                .transcripts
                .iter()
                .map(|t| (t.sequence[0], t.read_support))
                .collect::<Vec<_>>(),
            [(b'A', 20), (b'C', 8), (b'T', 11), (b'G', 13)]
        );
        assert!(!primary.transcripts[0].path.is_empty());
        assert!(primary.transcripts[1..].iter().all(|t| t.path.is_empty()));
    }

    #[test]
    fn adaptive_high_k_bloom_preserves_every_inserted_window() {
        let mut bloom = KmerBloom {
            words: vec![0_u64; 16],
            bit_mask: 1023,
            k: 5,
        };
        let sequence = b"ACGTTGCAACCTGATCGTAC";
        bloom.insert_sequence(sequence);
        for_each_canonical_kmer(sequence, 5, |_, canonical| {
            assert!(bloom.contains(canonical.bits));
        });
    }

    #[test]
    fn low_k_boundary_partition_defers_weak_pair_candidates() {
        fn transcript(pair_support: u32) -> Transcript {
            Transcript {
                path: Vec::new(),
                sequence: vec![b'A'; 100],
                tier: ConfidenceTier::Discovery,
                confidence: 0.5,
                read_support: 8,
                pair_support,
                long_support: 0,
                ambiguous_transitions: 0,
                min_ambiguous_transition_support: 0,
                non_dominant_transitions: 0,
                unsupported_ambiguous_transitions: 0,
                abundance: 0.0,
            }
        }

        let (boundary, deferred) = partition_low_k_boundary_candidates(
            vec![transcript(4), transcript(20), transcript(40)],
            20,
        );
        assert_eq!(boundary.len(), 2);
        assert!(boundary.iter().all(|value| value.pair_support >= 20));
        assert_eq!(deferred.len(), 1);
        assert_eq!(deferred[0].pair_support, 4);

        let (boundary, deferred) = partition_low_k_boundary_candidates(vec![transcript(100)], 0);
        assert!(boundary.is_empty());
        assert_eq!(deferred.len(), 1);
    }

    #[test]
    fn adaptive_high_k_pair_bridge_requires_surface_context_pair_and_risk_gates() {
        assert!(adaptive_pair_bridge_passes(100, 85, 50, 4, 1, 4));
        assert!(!adaptive_pair_bridge_passes(100, 84, 50, 4, 1, 4));
        assert!(!adaptive_pair_bridge_passes(100, 85, 49, 4, 1, 4));
        assert!(!adaptive_pair_bridge_passes(100, 85, 50, 3, 1, 4));
        assert!(!adaptive_pair_bridge_passes(100, 85, 50, 4, 2, 4));
    }

    #[test]
    fn adaptive_high_k_terminal_swap_is_bounded_on_both_records() {
        assert!(terminal_swap_passes(130, 140, 120));
        assert!(!terminal_swap_passes(161, 140, 120));
        assert!(!terminal_swap_passes(130, 221, 120));
        assert!(!terminal_swap_passes(130, 140, 99));
    }

    fn mate_maps_near_terminal_reference(
        mate: &[u8],
        transcript: &[u8],
        side: EndSide,
        k: usize,
        max_fragment_bases: usize,
        min_matches: usize,
    ) -> bool {
        if mate.len() < k || transcript.len() < k {
            return false;
        }
        let window_count = mate.len() - k + 1;
        let samples = window_count.min(8);
        let mut offsets = (0..samples)
            .map(|index| {
                if samples == 1 {
                    0
                } else {
                    index * (window_count - 1) / (samples - 1)
                }
            })
            .collect::<Vec<_>>();
        offsets.dedup();
        let mut matched = 0_usize;
        for offset in offsets {
            let marker = &mate[offset..offset + k];
            let near_terminal = transcript.windows(k).enumerate().any(|(position, window)| {
                if window != marker {
                    return false;
                }
                match side {
                    EndSide::Prefix => position <= max_fragment_bases,
                    EndSide::Suffix => {
                        position
                            .saturating_add(k)
                            .saturating_add(max_fragment_bases)
                            >= transcript.len()
                    }
                }
            });
            if near_terminal {
                matched += 1;
                if matched >= min_matches {
                    return true;
                }
            }
        }
        false
    }

    #[test]
    fn bounded_terminal_mate_lookup_matches_frozen_full_scan() {
        let mut state = 71839_u64;
        for len in [0, 1, 3, 8, 27, 101, 701, 2048] {
            let mut transcript = (0..len)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGT"[(state >> 32) as usize & 3]
                })
                .collect::<Vec<_>>();
            // A repeating string exercises many distinct allowed and disallowed matches.
            for repetitive in [false, true] {
                if repetitive {
                    transcript.fill(b'A');
                }
                for k in [1, 3, 7, 8, 9, 27, 63] {
                    let mut mates = vec![Vec::new(), vec![b'N'; 101], vec![b'A'; 101]];
                    if k > 8 {
                        let mut same_prefix = vec![b'A'; k];
                        same_prefix[8] = b'C';
                        mates.push(same_prefix);
                    }
                    if len >= k {
                        for pos in [0, 1.min(len - k), (len - k) / 2, len - k] {
                            mates.push(transcript[pos..(pos + 101).min(len)].to_vec());
                        }
                    }
                    for mate in &mates {
                        for side in [EndSide::Prefix, EndSide::Suffix] {
                            for bound in [0, 1, 3, 26, 27, 100, 700, usize::MAX] {
                                for minimum in [0, 1, 2, 8, 9] {
                                    assert_eq!(
                                        mate_maps_near_terminal(mate, &transcript, side, k, bound, minimum),
                                        mate_maps_near_terminal_reference(mate, &transcript, side, k, bound, minimum),
                                        "len={len} k={k} bound={bound} minimum={minimum} side={side:?} repetitive={repetitive} mate={mate:?}"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
        // Hits exactly at the inclusive prefix/suffix start boundary and immediately outside it.
        for side in [EndSide::Prefix, EndSide::Suffix] {
            for k in [1, 3, 27] {
                for bound in [0, 1, 26, 700] {
                    let len = 2048_usize;
                    let allowed = match side {
                        EndSide::Prefix => bound,
                        EndSide::Suffix => len - k - bound,
                    };
                    let outside = match side {
                        EndSide::Prefix => allowed + 1,
                        EndSide::Suffix => allowed.saturating_sub(1),
                    };
                    for position in [allowed, outside] {
                        let mut transcript = vec![b'A'; len];
                        transcript[position..position + k].fill(b'C');
                        let mate = vec![b'C'; k];
                        assert_eq!(
                            mate_maps_near_terminal(&mate, &transcript, side, k, bound, 1),
                            mate_maps_near_terminal_reference(
                                &mate,
                                &transcript,
                                side,
                                k,
                                bound,
                                1
                            )
                        );
                    }
                }
            }
        }
    }
}
