mod active_regions;

use std::collections::{HashMap, HashSet};
use std::fs::{create_dir_all, remove_file, rename, File, OpenOptions};
use std::io::{BufWriter, Write};
use std::path::{Component, Path, PathBuf};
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
    ThreadedRead,
};
use mintx_infer::{infer, ConfidenceTier, InferOptions, InferenceResult, Transcript};
use mintx_io::{normalized_pair_id, Reader, Record};
use mintx_kmer::{
    correct_isolated_substitutions, for_each_canonical_kmer, merge_spectra,
    minimum_window_qualities, reverse_complement_sequence, two_anchor_window_evidence,
    CountOptions, ExactBucketCounter, ExactKmerSet, KmerCount, Spectrum,
};
use mintx_store::{
    BuildStats as ReadStoreBuildStats, ClosedSyncmerConfig, PairStore, StoreBuilder, StoreConfig,
};

// Very long relative boundary extensions can be neighboring isoforms or
// organellar read-throughs even when one mate lands nearby.
const PAIRED_TERMINAL_MAX_RELATIVE_EXTENSION: f64 = 0.25;
const ACTIVE_REGION_MAX_TOTAL_CANDIDATE_PAIR_REFS: usize = 1_000_000;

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
        validate_low_k_gfa_destination(self)?;
        validate_bcec_audit_destination(self)?;
        validate_read_store_destination(self)?;
        validate_active_regions_destination(self)?;
        if self.max_pair_bridge_bases == 0
            || self.max_pair_fragment_bases == 0
            || self.dominant_edge_min_support == 0
            || self.dominant_edge_ratio < 1.0
            || (self.coverage_fallback_min > 0.0 && self.coverage_fallback_ratio < 1.0)
            || self.max_extension_unitigs == 0
            || self.max_path_variants == 0
            || (self.accumulated_low_k > 0
                && (self.accumulated_low_k < 3
                    || self.accumulated_low_k >= self.k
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
                && (self.component_flow_min_coverage <= 0.0 || self.component_flow_max_paths == 0))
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
    /// Time spent serializing read-store observations in the primary evidence
    /// reader loop. This is nested within `evidence_ms`.
    pub read_store_observe_ms: u128,
    /// Time spent sorting postings and atomically publishing the store. This
    /// is nested within `evidence_ms`.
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
    config.validate()?;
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
    let count_initial_ingest_started = Instant::now();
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
    let count_initial_finish_started = Instant::now();
    let mut spectrum = counter.finish()?;
    let mut accumulated_spectrum = accumulated_counter
        .map(ExactBucketCounter::finish)
        .transpose()?;
    let count_initial_finish_ms = count_initial_finish_started.elapsed().as_millis();
    let mut solid_kmers_before_correction = spectrum.entries.len();
    let mut temporary_bytes = spectrum.temporary_bytes.saturating_add(
        accumulated_spectrum
            .as_ref()
            .map(|value| value.temporary_bytes)
            .unwrap_or(0),
    );
    let mut corrected_reads = 0_u64;
    let mut corrected_bases = 0_u64;
    let mut correction_mercy_reads = 0_u64;
    let mut correction_index_bytes = 0_usize;
    let mut correction_solid = None;
    let mut effective_min_count = config.min_count;
    let mut adaptive_filtered_kmers = 0_usize;
    let mut adaptive_probe_corrected_reads = 0_u64;
    let mut adaptive_triggered = false;
    let mut adaptive_high_spectrum = None;
    let mut count_low_correction_ingest_ms = 0_u128;
    let mut count_low_correction_finish_ms = 0_u128;
    let mut count_primary_correction_ingest_ms = 0_u128;
    let mut count_primary_correction_finish_ms = 0_u128;
    if config.multi_k_rescue && config.spectral_correction {
        let low_k = config.accumulated_low_k;
        let initial = accumulated_spectrum
            .as_ref()
            .expect("validated multi-k rescue has a low-k spectrum");
        let low_solid = ExactKmerSet::from_spectrum(initial, low_k)?;
        let mut low_config = config.clone();
        low_config.k = low_k;
        low_config.work_dir = config.work_dir.join("multi-k-correction");
        // The rescue graph is deliberately conservative: it receives the same
        // two-anchor correction as a standalone low-k assembly, but does not
        // recursively create another accumulated graph.
        low_config.accumulated_low_k = 0;
        low_config.multi_k_rescue = false;
        low_config.adaptive_high_k = 0;
        let low_pass = run_correction_pass(&low_config, &low_solid, config.min_count)?;
        count_low_correction_ingest_ms = low_pass.ingest_ms;
        count_low_correction_finish_ms = low_pass.finish_ms;
        temporary_bytes = temporary_bytes.saturating_add(low_pass.spectrum.temporary_bytes);
        accumulated_spectrum = Some(low_pass.spectrum);
    }
    if config.spectral_correction {
        let mut solid = ExactKmerSet::from_spectrum(&spectrum, config.k)?;
        let mut pass = run_correction_pass(&config, &solid, config.min_count)?;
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
            let before = spectrum.entries.len();
            spectrum
                .entries
                .retain(|entry| entry.count >= effective_min_count);
            adaptive_filtered_kmers = before.saturating_sub(spectrum.entries.len());
            solid_kmers_before_correction = spectrum.entries.len();
            solid = ExactKmerSet::from_spectrum(&spectrum, config.k)?;
            pass = run_correction_pass(&config, &solid, effective_min_count)?;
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
        correction_index_bytes = solid.memory_bytes();
        adaptive_high_spectrum = pass.adaptive_high_spectrum.take();
        if config.sparse_correction_recount {
            spectrum = merge_spectra(spectrum, pass.spectrum);
        } else {
            spectrum = pass.spectrum;
        }
        if config.observed_edges {
            correction_solid = Some(solid);
        }
    }
    let count_ms = count_started.elapsed().as_millis();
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
    let graph_options = GraphOptions::default();
    let mut accumulated_stats = AccumulatedMultiKStats::default();
    let mut low_unitig_graph = None;
    let graph_accumulated_proposal_started = Instant::now();
    if let Some(low_spectrum) = accumulated_spectrum {
        let (proposals, stats, low_graph) = build_accumulated_low_k_proposals(
            &spectrum,
            config.k,
            low_spectrum,
            config.accumulated_low_k,
            graph_options,
            config.max_weak_tip_kmers,
            config.accumulated_min_unitig_coverage,
            config.accumulated_max_novel_run,
            config.min_count,
            config.threads,
        )?;
        accumulated_stats = stats;
        if config.multi_k_rescue {
            low_unitig_graph = Some(low_graph);
        }
        spectrum = merge_spectra(spectrum, proposals);
    }
    let graph_accumulated_proposal_ms = graph_accumulated_proposal_started.elapsed().as_millis();
    let multi_k_rescue_started = Instant::now();
    let low_k_rescue = low_unitig_graph
        .as_ref()
        .map(|graph| build_low_k_rescue(&config, graph, config.accumulated_low_k))
        .transpose()?;
    if let (Some(path), Some(graph)) = (&config.low_k_gfa, low_unitig_graph.as_ref()) {
        write_gfa_atomic(path, graph, config.accumulated_low_k)?;
    }
    drop(low_unitig_graph);
    let multi_k_rescue_ms = multi_k_rescue_started.elapsed().as_millis();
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
    let graph_weak_tip_started = Instant::now();
    let weak_tip_stats = graph.prune_weak_tips(graph_options, config.max_weak_tip_kmers);
    let graph_weak_tip_ms = graph_weak_tip_started.elapsed().as_millis();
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
    drop(correction_solid);
    let graph_unitig_started = Instant::now();
    let unitig_graph = UnitigGraph::build(&graph)?;
    let graph_unitig_ms = graph_unitig_started.elapsed().as_millis();
    let graph_nodes = graph.nodes.len();
    let graph_index_bytes = graph.lookup_index_bytes();
    // The uncompacted DBG is not needed after unitig construction. Keeping it
    // alive through placement/inference used to stack the largest pipeline
    // representations at peak RSS.
    drop(graph);
    let graph_ms = graph_started.elapsed().as_millis();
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
    let placement_index = PlacementIndex::build(&unitig_graph, config.k);
    let mut evidence = EvidenceHypergraph::default();
    let mut read_store_builder = config
        .read_store
        .as_ref()
        .map(|path| StoreBuilder::create(path, read_store_config(&config)))
        .transpose()?;
    let mut read_store_observe_ns = 0_u128;
    if config.bcec_audit.is_some() {
        evidence.enable_bcec_audit(BcecAuditConfig {
            insert_bin_width: config.bcec_insert_bin,
        });
    }
    evidence.capture_ambiguous_pair_links = config.component_flow && config.max_path_variants > 1;
    if let Some(right) = &config.right {
        thread_pairs_with_store(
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
            read_store_builder.as_mut(),
            &mut read_store_observe_ns,
        )?;
    } else {
        thread_single_path(
            &config.left,
            config.revcomp_left,
            &placement_index,
            &unitig_graph,
            false,
            &mut evidence,
        )?;
    }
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
    let evidence_ms = evidence_started.elapsed().as_millis();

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
    let mut inference = infer(
        &unitig_graph,
        &evidence,
        config.k,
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
    let multi_k_rescue_evidence_classes = low_k_rescue
        .as_ref()
        .map(|rescue| rescue.evidence_classes)
        .unwrap_or(0);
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
    let paired_extension_stats = if config.paired_terminal_extension_rounds > 0 {
        extend_transcript_terminals_paired(
            &mut inference,
            &config,
            config.paired_terminal_extension_rounds,
            config.terminal_extension_min_support,
            config.terminal_extension_dominance,
            config.terminal_extension_max_bases,
            config.paired_terminal_extension_min_mate_kmers,
        )?
    } else {
        TerminalExtensionStats::default()
    };
    let paired_terminal_extension_ms = paired_terminal_started.elapsed().as_millis();
    let deferred_merge_stats = merge_low_k_transcripts(&mut inference, deferred_rescue, &config);
    let multi_k_merge_stats = boundary_merge_stats.combined(deferred_merge_stats);
    let overlap_stitch_started = Instant::now();
    let overlap_stitch_stats = if config.reciprocal_overlap_stitch {
        stitch_reciprocal_overlaps(
            &mut inference,
            &config,
            config.overlap_stitch_min_overlap,
            config.overlap_stitch_max_overlap,
            config.overlap_stitch_min_novel,
        )
    } else {
        OverlapStitchStats::default()
    };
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

    write_fasta_atomic(&config.output, &inference, &config)?;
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
        output_records: inference
            .transcripts
            .iter()
            .filter(|transcript| primary_candidate_passes(transcript, &config))
            .count(),
        output_bases: inference
            .transcripts
            .iter()
            .filter(|transcript| primary_candidate_passes(transcript, &config))
            .map(|transcript| transcript.sequence.len())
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
        )?;
        stats.total_ms = started.elapsed().as_millis();
    }
    Ok(stats)
}

#[derive(Debug, Default, Clone, Copy)]
struct TerminalExtensionStats {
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
    candidates: usize,
    accepted: usize,
    canonical_duplicates: usize,
}

#[derive(Debug)]
struct OrientedAssemblySequence {
    transcript: usize,
    sequence: Vec<u8>,
}

#[derive(Debug, Default, Clone, Copy)]
struct UniqueOverlapEdge {
    count: u16,
    target: usize,
    overlap: usize,
}

#[allow(clippy::too_many_arguments)]
fn build_accumulated_low_k_proposals(
    primary: &Spectrum,
    primary_k: usize,
    low_spectrum: Spectrum,
    low_k: usize,
    graph_options: GraphOptions,
    max_weak_tip_kmers: usize,
    min_unitig_coverage: f32,
    max_novel_run: usize,
    proposal_count: u32,
    threads: usize,
) -> Result<(Spectrum, AccumulatedMultiKStats, UnitigGraph)> {
    let low_kmers = low_spectrum.entries.len();
    let mut low_graph = BidirectedGraph::from_entries_with_threads(
        low_spectrum.entries,
        low_k,
        graph_options,
        threads,
    )?;
    low_graph.prune_weak_tips(graph_options, max_weak_tip_kmers);
    let low_unitigs = UnitigGraph::build(&low_graph)?;
    let primary_set = ExactKmerSet::from_spectrum(primary, primary_k)?;
    let (mut proposals, gap_runs) = propose_primary_kmers_from_low_unitigs(
        &primary_set,
        primary_k,
        &low_unitigs.store,
        min_unitig_coverage,
        max_novel_run,
        proposal_count,
    );
    proposals.sort_unstable_by_key(|entry| entry.bits);
    let mut unique = Vec::<KmerCount>::with_capacity(proposals.len());
    for proposal in proposals {
        if let Some(existing) = unique
            .last_mut()
            .filter(|entry| entry.bits == proposal.bits)
        {
            if proposal.count > existing.count {
                *existing = proposal;
            } else {
                existing.anchor_count = existing.anchor_count.max(proposal.anchor_count);
                existing.quality_sum = existing.quality_sum.max(proposal.quality_sum);
            }
        } else {
            unique.push(proposal);
        }
    }
    let stats = AccumulatedMultiKStats {
        low_kmers,
        low_unitigs: low_unitigs.store.len(),
        gap_runs,
        proposed_kmers: unique.len(),
    };
    Ok((
        Spectrum {
            entries: unique,
            ..Spectrum::default()
        },
        stats,
        low_unitigs,
    ))
}

fn build_low_k_rescue(config: &Config, graph: &UnitigGraph, k: usize) -> Result<LowKRescueBuild> {
    let placement_index = PlacementIndex::build(graph, k);
    let mut evidence = EvidenceHypergraph::default();
    evidence.capture_ambiguous_pair_links = config.component_flow && config.max_path_variants > 1;
    if let Some(right) = &config.right {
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
    } else {
        thread_single_path(
            &config.left,
            config.revcomp_left,
            &placement_index,
            graph,
            false,
            &mut evidence,
        )?;
    }
    for path in &config.long_reads {
        thread_single_path(path, false, &placement_index, graph, true, &mut evidence)?;
    }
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
    let mut low_config = config.clone();
    low_config.k = k;
    extend_transcript_terminals(
        &mut inference,
        &low_config,
        config.terminal_extension_iterations,
        config.terminal_extension_min_support,
        config.terminal_extension_dominance,
        config.terminal_extension_max_bases,
    )?;
    Ok(LowKRescueBuild {
        inference,
        evidence_classes,
    })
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
    graph.prune_weak_tips(graph_options, config.max_weak_tip_kmers);
    let unitig_graph = UnitigGraph::build(&graph)?;
    let unitigs = unitig_graph.store.len();
    let rescue = build_low_k_rescue(config, &unitig_graph, k)?;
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
    let mut seen = primary
        .transcripts
        .iter()
        .map(|transcript| transcript.sequence.clone())
        .collect::<HashSet<_>>();
    for mut transcript in transcripts {
        if !primary_candidate_passes(&transcript, config)
            || transcript.unsupported_ambiguous_transitions != 0
            || !((config.multi_k_rescue_min_read_support > 0
                && transcript.read_support >= config.multi_k_rescue_min_read_support)
                || (config.multi_k_rescue_min_pair_support > 0
                    && transcript.pair_support >= config.multi_k_rescue_min_pair_support))
        {
            continue;
        }
        stats.candidates += 1;
        if !seen.insert(transcript.sequence.clone()) {
            stats.exact_duplicates += 1;
            continue;
        }
        // Unitig identifiers belong to the already-released low-k graph and
        // must never be interpreted against the primary graph/GFA.
        transcript.path.clear();
        primary.transcripts.push(transcript);
        stats.accepted += 1;
    }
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
    min_overlap: usize,
    max_overlap: usize,
    min_novel: usize,
) -> OverlapStitchStats {
    let mut oriented = Vec::<OrientedAssemblySequence>::new();
    for (transcript, value) in inference.transcripts.iter().enumerate() {
        if !primary_candidate_passes(value, config) {
            continue;
        }
        oriented.push(OrientedAssemblySequence {
            transcript,
            sequence: value.sequence.clone(),
        });
        oriented.push(OrientedAssemblySequence {
            transcript,
            sequence: reverse_complement_sequence(&value.sequence),
        });
    }

    let mut prefixes = oriented
        .iter()
        .enumerate()
        .filter(|(_, value)| value.sequence.len() >= min_overlap)
        .map(|(orientation, value)| {
            (
                hash_overlap_anchor(&value.sequence[..min_overlap]),
                orientation,
            )
        })
        .collect::<Vec<_>>();
    prefixes.sort_unstable();
    let mut outgoing = vec![UniqueOverlapEdge::default(); oriented.len()];
    let mut incoming = vec![0_u16; oriented.len()];
    for (left_orientation, left) in oriented.iter().enumerate() {
        if left.sequence.len() < min_overlap.saturating_add(min_novel) {
            continue;
        }
        let anchor = &left.sequence[left.sequence.len() - min_overlap..];
        let hash = hash_overlap_anchor(anchor);
        let start = prefixes.partition_point(|entry| entry.0 < hash);
        let end = prefixes.partition_point(|entry| entry.0 <= hash);
        if end.saturating_sub(start) > 32 {
            continue;
        }
        for &(_, right_orientation) in &prefixes[start..end] {
            let right = &oriented[right_orientation];
            if left.transcript == right.transcript
                || right.sequence.len() < min_overlap
                || right.sequence[..min_overlap] != *anchor
            {
                continue;
            }
            let overlap =
                maximum_exact_overlap(&left.sequence, &right.sequence, min_overlap, max_overlap);
            if overlap == 0 || right.sequence.len().saturating_sub(overlap) < min_novel {
                continue;
            }
            let edge = &mut outgoing[left_orientation];
            edge.count = edge.count.saturating_add(1);
            if edge.count == 1 {
                edge.target = right_orientation;
                edge.overlap = overlap;
            }
            incoming[right_orientation] = incoming[right_orientation].saturating_add(1);
        }
    }

    let mut stitched = Vec::<Transcript>::new();
    for (left_orientation, edge) in outgoing.into_iter().enumerate() {
        if edge.count != 1 || incoming[edge.target] != 1 {
            continue;
        }
        let left = &oriented[left_orientation];
        let right = &oriented[edge.target];
        let mut sequence = Vec::with_capacity(
            left.sequence
                .len()
                .saturating_add(right.sequence.len().saturating_sub(edge.overlap)),
        );
        sequence.extend_from_slice(&left.sequence);
        sequence.extend_from_slice(&right.sequence[edge.overlap..]);
        let reverse = reverse_complement_sequence(&sequence);
        if reverse < sequence {
            sequence = reverse;
        }
        stitched.push(stitched_transcript(
            sequence,
            &inference.transcripts[left.transcript],
            &inference.transcripts[right.transcript],
        ));
    }
    stitched.sort_unstable_by(|left, right| left.sequence.cmp(&right.sequence));
    stitched.dedup_by(|left, right| left.sequence == right.sequence);
    let candidates = stitched.len();

    let mut seen = HashSet::<Vec<u8>>::new();
    let mut canonical_duplicates = 0_usize;
    let mut retained = Vec::with_capacity(inference.transcripts.len() + stitched.len());
    for mut transcript in std::mem::take(&mut inference.transcripts) {
        if primary_candidate_passes(&transcript, config) {
            canonicalize_transcript(&mut transcript);
            if !seen.insert(transcript.sequence.clone()) {
                canonical_duplicates += 1;
                continue;
            }
        }
        retained.push(transcript);
    }
    let mut accepted = 0_usize;
    for transcript in stitched {
        if seen.insert(transcript.sequence.clone()) {
            retained.push(transcript);
            accepted += 1;
        }
    }
    inference.transcripts = retained;
    OverlapStitchStats {
        candidates,
        accepted,
        canonical_duplicates,
    }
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
    let reverse = reverse_complement_sequence(&transcript.sequence);
    if reverse >= transcript.sequence {
        return;
    }
    transcript.sequence = reverse;
    transcript.path = transcript
        .path
        .iter()
        .rev()
        .map(|unitig| unitig.reverse())
        .collect();
}

fn maximum_exact_overlap(left: &[u8], right: &[u8], minimum: usize, maximum: usize) -> usize {
    let limit = left.len().min(right.len()).min(maximum);
    (minimum..=limit)
        .rev()
        .find(|&length| left[left.len() - length..] == right[..length])
        .unwrap_or(0)
}

fn hash_overlap_anchor(sequence: &[u8]) -> u64 {
    sequence.iter().fold(0xcbf2_9ce4_8422_2325, |hash, &base| {
        (hash ^ base as u64).wrapping_mul(0x0000_0100_0000_01b3)
    })
}

fn propose_primary_kmers_from_low_unitigs(
    primary: &ExactKmerSet,
    primary_k: usize,
    low_unitigs: &PackedUnitigStore,
    min_unitig_coverage: f32,
    max_novel_run: usize,
    proposal_count: u32,
) -> (Vec<KmerCount>, usize) {
    let mut proposals = Vec::<KmerCount>::new();
    let mut gap_runs = 0_usize;
    for id in 0..low_unitigs.len() {
        let unitig = &low_unitigs.unitigs[id];
        if unitig.mean_coverage < min_unitig_coverage || unitig.len < primary_k + 2 {
            continue;
        }
        let sequence = low_unitigs.sequence(id, true);
        let mut windows = Vec::<(u128, bool)>::new();
        mintx_kmer::for_each_canonical_kmer(&sequence, primary_k, |_, canonical| {
            windows.push((canonical.bits, primary.contains(canonical.bits)));
        });
        let mut offset = 0_usize;
        while offset < windows.len() {
            if windows[offset].1 {
                offset += 1;
                continue;
            }
            let start = offset;
            while offset < windows.len() && !windows[offset].1 {
                offset += 1;
            }
            let end = offset;
            if start == 0
                || end == windows.len()
                || end - start > max_novel_run
                || !windows[start - 1].1
                || !windows[end].1
            {
                continue;
            }
            gap_runs += 1;
            let count = proposal_count.max(1);
            let quality = unitig.mean_quality.round().clamp(0.0, 60.0) as u64;
            for &(bits, _) in &windows[start..end] {
                proposals.push(KmerCount {
                    bits,
                    count,
                    quality_sum: quality.saturating_mul(count as u64),
                    anchor_count: 1,
                });
            }
        }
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
}

#[derive(Debug, Default)]
struct TerminalEndIndex {
    keys: Vec<u128>,
    ranges: Vec<(usize, usize)>,
    ends: Vec<IndexedEnd>,
    slots: Vec<u32>,
    mask: usize,
}

impl TerminalEndIndex {
    fn build(inference: &InferenceResult, k: usize) -> Self {
        let mut raw = Vec::<(u128, IndexedEnd)>::with_capacity(inference.transcripts.len() * 2);
        for (transcript, value) in inference.transcripts.iter().enumerate() {
            if value.sequence.len() < k {
                continue;
            }
            raw.push((
                mintx_kmer::encode_kmer(&value.sequence[..k]).unwrap(),
                IndexedEnd {
                    transcript,
                    side: EndSide::Prefix,
                },
            ));
            raw.push((
                mintx_kmer::encode_kmer(&value.sequence[value.sequence.len() - k..]).unwrap(),
                IndexedEnd {
                    transcript,
                    side: EndSide::Suffix,
                },
            ));
        }
        raw.sort_unstable_by_key(|value| value.0);
        let mut index = Self::default();
        let mut offset = 0;
        while offset < raw.len() {
            let key = raw[offset].0;
            let start = index.ends.len();
            while offset < raw.len() && raw[offset].0 == key {
                index.ends.push(raw[offset].1);
                offset += 1;
            }
            index.keys.push(key);
            index.ranges.push((start, index.ends.len()));
        }
        assert!(index.keys.len() < u32::MAX as usize);
        let mut capacity = 8_usize;
        while capacity.saturating_mul(7) / 10 < index.keys.len() {
            capacity = capacity
                .checked_mul(2)
                .expect("terminal index is too large");
        }
        index.slots.resize(capacity, 0);
        index.mask = capacity - 1;
        for (key_index, &key) in index.keys.iter().enumerate() {
            let mut slot = hash_terminal_bits(key) & index.mask;
            while index.slots[slot] != 0 {
                slot = (slot + 1) & index.mask;
            }
            index.slots[slot] = u32::try_from(key_index + 1).unwrap();
        }
        index
    }

    fn get(&self, key: u128) -> &[IndexedEnd] {
        let mut slot = hash_terminal_bits(key) & self.mask;
        loop {
            let encoded = self.slots[slot];
            if encoded == 0 {
                return &[];
            }
            let index = encoded as usize - 1;
            if self.keys[index] == key {
                let (start, end) = self.ranges[index];
                return &self.ends[start..end];
            }
            slot = (slot + 1) & self.mask;
        }
    }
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
) -> Result<TerminalExtensionStats> {
    let mut stats = TerminalExtensionStats::default();
    let mut extended = HashSet::new();
    for _ in 0..iterations {
        let end_index = TerminalEndIndex::build(inference, config.k);
        let mut consensus = vec![EndConsensus::default(); inference.transcripts.len()];
        let mut paths = vec![config.left.clone()];
        if let Some(right) = &config.right {
            paths.push(right.clone());
        }
        paths.extend(config.long_reads.iter().cloned());
        for path in paths {
            let mut reader = Reader::from_path(&path)?;
            while let Some(record) = reader.next_record()? {
                collect_terminal_observations(
                    &record.seq,
                    &end_index,
                    inference,
                    config.k,
                    max_extension,
                    &mut consensus,
                );
            }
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
            let mut sequence = Vec::with_capacity(transcript.sequence.len() + added);
            sequence.extend_from_slice(&prefix);
            sequence.extend_from_slice(&transcript.sequence);
            sequence.extend_from_slice(&suffix);
            transcript.sequence = sequence;
            transcript.confidence = (transcript.confidence + 0.02).min(1.0);
            stats.bases += added;
            extended.insert(index);
            changed = true;
        }
        if !changed {
            break;
        }
    }
    stats.records = extended.len();
    Ok(stats)
}

#[allow(clippy::too_many_arguments)]
fn extend_transcript_terminals_paired(
    inference: &mut InferenceResult,
    config: &Config,
    rounds: usize,
    min_support: u32,
    min_dominance: f64,
    max_extension: usize,
    min_mate_kmers: usize,
) -> Result<TerminalExtensionStats> {
    let right_path = config
        .right
        .as_ref()
        .ok_or_else(|| anyhow::anyhow!("paired terminal extension requires mate-2 reads"))?;
    // Retain each original sequence until all rounds finish so an excessive
    // read-through can be reverted without emitting a redundant parent/child
    // ladder.
    let mut parent_hypotheses = vec![None; inference.transcripts.len()];
    for _ in 0..rounds {
        let end_index = TerminalEndIndex::build(inference, config.k);
        let mut consensus = vec![EndConsensus::default(); inference.transcripts.len()];
        let mut left_reader = Reader::from_path(&config.left)?;
        let mut right_reader = Reader::from_path(right_path)?;
        let mut pair_index = 0_u64;
        loop {
            let left = left_reader.next_record()?;
            let right = right_reader.next_record()?;
            let (mut left, right) = match (left, right) {
                (None, None) => break,
                (Some(_), None) | (None, Some(_)) => {
                    bail!("paired FASTQ files contain a different number of records")
                }
                (Some(left), Some(right)) => (left, right),
            };
            pair_index += 1;
            if normalized_pair_id(&left.id) != normalized_pair_id(&right.id) {
                bail!(
                    "paired record IDs differ at pair {pair_index}: {} != {}",
                    left.id,
                    right.id
                );
            }
            if config.revcomp_left {
                left.reverse_complement_in_place();
            }
            let left_reverse = reverse_complement_sequence(&left.seq);
            let right_reverse = reverse_complement_sequence(&right.seq);
            let orientations = [
                (left.seq.as_slice(), right_reverse.as_slice()),
                (right.seq.as_slice(), left_reverse.as_slice()),
            ];
            let mut observations = Vec::<(usize, EndSide, Vec<u8>)>::new();
            for (upstream, downstream) in orientations {
                collect_paired_terminal_observations(
                    upstream,
                    downstream,
                    EndSide::Prefix,
                    &end_index,
                    inference,
                    config.k,
                    max_extension,
                    config.max_pair_fragment_bases,
                    min_mate_kmers,
                    &mut observations,
                );
                collect_paired_terminal_observations(
                    downstream,
                    upstream,
                    EndSide::Suffix,
                    &end_index,
                    inference,
                    config.k,
                    max_extension,
                    config.max_pair_fragment_bases,
                    min_mate_kmers,
                    &mut observations,
                );
            }
            for (transcript, side, overhang) in observations {
                let target = match side {
                    EndSide::Prefix => &mut consensus[transcript].prefix,
                    EndSide::Suffix => &mut consensus[transcript].suffix,
                };
                match side {
                    EndSide::Prefix => add_consensus_bases(target, overhang.into_iter().rev()),
                    EndSide::Suffix => add_consensus_bases(target, overhang.into_iter()),
                }
            }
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
            // Retain only the original boundary hypothesis.  Intermediate
            // round-by-round ladders are highly redundant and are never needed
            // to protect the pre-extension reciprocal-coverage call.
            if parent_hypotheses[index].is_none() {
                parent_hypotheses[index] = Some(transcript.clone());
            }
            let added = prefix.len() + suffix.len();
            let mut sequence = Vec::with_capacity(transcript.sequence.len() + added);
            sequence.extend_from_slice(&prefix);
            sequence.extend_from_slice(&transcript.sequence);
            sequence.extend_from_slice(&suffix);
            transcript.sequence = sequence;
            transcript.confidence = (transcript.confidence + 0.03).min(1.0);
            changed = true;
        }
        if !changed {
            break;
        }
    }
    Ok(retain_bounded_paired_extensions(
        inference,
        parent_hypotheses,
        max_extension,
        PAIRED_TERMINAL_MAX_RELATIVE_EXTENSION,
    ))
}

fn retain_bounded_paired_extensions(
    inference: &mut InferenceResult,
    parents: Vec<Option<mintx_infer::Transcript>>,
    max_added_bases: usize,
    max_added_fraction: f64,
) -> TerminalExtensionStats {
    let mut stats = TerminalExtensionStats::default();
    for (transcript, parent) in inference.transcripts.iter_mut().zip(parents) {
        let Some(parent) = parent else {
            continue;
        };
        let added = transcript
            .sequence
            .len()
            .saturating_sub(parent.sequence.len());
        let relative_cap = ((parent.sequence.len() as f64) * max_added_fraction).floor() as usize;
        let cap = max_added_bases.min(relative_cap.max(1));
        if added > cap {
            *transcript = parent;
            stats.preserved_parents += 1;
        } else {
            stats.records += 1;
            stats.bases += added;
        }
    }
    stats
}

#[allow(clippy::too_many_arguments)]
fn collect_paired_terminal_observations(
    extension_read: &[u8],
    mate: &[u8],
    side: EndSide,
    end_index: &TerminalEndIndex,
    inference: &InferenceResult,
    k: usize,
    max_extension: usize,
    max_fragment_bases: usize,
    min_mate_kmers: usize,
    observations: &mut Vec<(usize, EndSide, Vec<u8>)>,
) {
    if extension_read.len() < k || mate.len() < k {
        return;
    }
    let mask = mintx_kmer::bit_mask(k);
    let mut bits = 0_u128;
    let mut valid = 0_usize;
    for (end_position, &base) in extension_read.iter().enumerate() {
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
        let position = end_position + 1 - k;
        for hit in end_index.get(bits).iter().filter(|hit| hit.side == side) {
            let transcript = &inference.transcripts[hit.transcript].sequence;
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
            if !observations
                .iter()
                .any(|(transcript, observed_side, sequence)| {
                    *transcript == hit.transcript
                        && *observed_side == side
                        && sequence.as_slice() == overhang
                })
            {
                observations.push((hit.transcript, side, overhang.to_vec()));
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

fn collect_terminal_observations(
    seq: &[u8],
    end_index: &TerminalEndIndex,
    inference: &InferenceResult,
    k: usize,
    max_extension: usize,
    consensus: &mut [EndConsensus],
) {
    let reverse = reverse_complement_sequence(seq);
    let mut observations = Vec::<(usize, EndSide, Vec<u8>)>::new();
    for oriented in [seq, reverse.as_slice()] {
        if oriented.len() < k {
            continue;
        }
        let mask = mintx_kmer::bit_mask(k);
        let mut bits = 0_u128;
        let mut valid = 0_usize;
        for (end_position, &base) in oriented.iter().enumerate() {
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
            let position = end_position + 1 - k;
            for hit in end_index.get(bits) {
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
    }
    for (index, side, overhang) in observations {
        let target = match side {
            EndSide::Prefix => &mut consensus[index].prefix,
            EndSide::Suffix => &mut consensus[index].suffix,
        };
        match side {
            EndSide::Prefix => add_consensus_bases(target, overhang.into_iter().rev()),
            EndSide::Suffix => add_consensus_bases(target, overhang.into_iter()),
        }
    }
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
        let mut ranked = values.iter().copied().enumerate().collect::<Vec<_>>();
        ranked.sort_unstable_by(|left, right| right.1.cmp(&left.1).then(left.0.cmp(&right.0)));
        let best = ranked[0];
        let second = ranked[1].1;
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

fn run_correction_pass(
    config: &Config,
    solid: &ExactKmerSet,
    min_count: u32,
) -> Result<CorrectionPass> {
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
    let mut corrected_reads = 0_u64;
    let mut corrected_bases = 0_u64;
    let mut mercy_reads = 0_u64;
    let ingest_started = Instant::now();
    ingest_corrected_path(
        &config.left,
        config.revcomp_left,
        solid,
        config,
        &mut counter,
        &mut corrected_reads,
        &mut corrected_bases,
        &mut mercy_reads,
        config.sparse_correction_recount.then_some(solid),
        adaptive_high_counter.as_mut(),
    )?;
    if let Some(right) = &config.right {
        ingest_corrected_path(
            right,
            config.revcomp_right,
            solid,
            config,
            &mut counter,
            &mut corrected_reads,
            &mut corrected_bases,
            &mut mercy_reads,
            config.sparse_correction_recount.then_some(solid),
            adaptive_high_counter.as_mut(),
        )?;
    }
    for path in &config.long_reads {
        if config.sparse_correction_recount {
            ingest_path_without_stats_excluding(path, false, solid, &mut counter)?;
        } else {
            ingest_path_without_stats(path, false, &mut counter)?;
        }
        if let Some(high_counter) = adaptive_high_counter.as_mut() {
            ingest_path_without_stats(path, false, high_counter)?;
        }
    }
    let ingest_ms = ingest_started.elapsed().as_millis();
    let finish_started = Instant::now();
    let spectrum = counter.finish()?;
    let adaptive_high_spectrum = adaptive_high_counter
        .map(ExactBucketCounter::finish)
        .transpose()?;
    let finish_ms = finish_started.elapsed().as_millis();
    Ok(CorrectionPass {
        spectrum,
        adaptive_high_spectrum,
        corrected_reads,
        corrected_bases,
        mercy_reads,
        ingest_ms,
        finish_ms,
    })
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
    while let Some(mut record) = reader.next_record()? {
        if reverse {
            record.reverse_complement_in_place();
        }
        *records += 1;
        *bases += record.seq.len() as u64;
        if record.qual.is_some() {
            *quality_bases += record.seq.len() as u64;
        }
        counter.ingest(&record.seq, record.qual.as_deref())?;
        if let Some(counter) = accumulated_counter.as_deref_mut() {
            counter.ingest(&record.seq, record.qual.as_deref())?;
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

fn ingest_corrected_path(
    path: &Path,
    reverse: bool,
    solid: &ExactKmerSet,
    config: &Config,
    counter: &mut ExactBucketCounter,
    corrected_reads: &mut u64,
    corrected_bases: &mut u64,
    anchored_reads: &mut u64,
    exclude: Option<&ExactKmerSet>,
    mut adaptive_high_counter: Option<&mut ExactBucketCounter>,
) -> Result<()> {
    let mut reader = Reader::from_path(path)?;
    while let Some(mut record) = reader.next_record()? {
        if reverse {
            record.reverse_complement_in_place();
        }
        let (corrected, edits) = correct_isolated_substitutions(
            &record.seq,
            solid,
            config.correction_min_gain,
            config.correction_min_solid_windows,
        );
        if edits > 0 {
            *corrected_reads += 1;
            *corrected_bases += edits as u64;
        }
        let original_window_qualities =
            minimum_window_qualities(&record.seq, record.qual.as_deref(), config.k)?;
        let (mut window_qualities, anchored_windows, rescued_windows) = two_anchor_window_evidence(
            &corrected,
            solid,
            config.correction_anchor_quality,
            config.correction_max_weak_run,
        );
        for (quality, original) in window_qualities.iter_mut().zip(original_window_qualities) {
            *quality = (*quality).max(original);
        }
        if rescued_windows > 0 {
            *anchored_reads += 1;
        }
        counter.ingest_window_evidence_excluding(
            &corrected,
            &window_qualities,
            Some(&anchored_windows),
            exclude,
        )?;
        if let Some(high_counter) = adaptive_high_counter.as_deref_mut() {
            high_counter.ingest(&corrected, record.qual.as_deref())?;
        }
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
    mut store_builder: Option<&mut StoreBuilder>,
    store_observe_ns: &mut u128,
) -> Result<()> {
    if threads <= 1 {
        return thread_pairs_serial(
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
        );
    }
    let mut left_reader = Reader::from_path(left_path)?;
    let mut right_reader = Reader::from_path(right_path)?;
    let mut pair_index = 0_u64;
    const BATCH_PAIRS: usize = 2048;
    std::thread::scope(|scope| -> Result<()> {
        let capture_ambiguous_pair_links = evidence.capture_ambiguous_pair_links;
        let bcec_audit_config = evidence.bcec_audit_config();
        let mut senders = Vec::with_capacity(threads);
        let mut workers = Vec::with_capacity(threads);
        for _ in 0..threads {
            let (sender, receiver) = std::sync::mpsc::sync_channel::<Vec<(Record, Record)>>(2);
            senders.push(sender);
            workers.push(scope.spawn(move || -> Result<EvidenceHypergraph> {
                let mut local = EvidenceHypergraph::default();
                local.capture_ambiguous_pair_links = capture_ambiguous_pair_links;
                if let Some(config) = bcec_audit_config {
                    local.enable_bcec_audit(config);
                }
                for batch in receiver {
                    for (mut left, right) in batch {
                        if reverse_left {
                            left.reverse_complement_in_place();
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
                        );
                    }
                }
                Ok(local)
            }));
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
            let local = match worker.join() {
                Ok(result) => result?,
                Err(_) => bail!("v2 evidence worker panicked"),
            };
            evidence.merge(local);
        }
        Ok(())
    })
}

#[allow(clippy::too_many_arguments)]
fn thread_pairs_serial(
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
            (Some(mut left), Some(right)) => {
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
                );
            }
        }
    }
    Ok(())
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
) {
    let left_path = index.thread_with_offsets(&left.seq, graph);
    // Mate 2 in an inward-facing paired-end library traverses the fragment in
    // the opposite direction. Canonical k-mers hide that fact during lookup,
    // so restore fragment orientation before recording pair links and
    // attempting a graph bridge.
    let right_path = reverse_threaded_read(index.thread_with_offsets(&right.seq, graph), graph, k);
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
    let mut reader = Reader::from_path(path)?;
    while let Some(mut record) = reader.next_record()? {
        if reverse {
            record.reverse_complement_in_place();
        }
        let path = index.thread(&record.seq, graph);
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
    (config.discovery_min_read_support > 0
        && transcript.read_support >= config.discovery_min_read_support)
        || (config.discovery_min_pair_support > 0
            && transcript.pair_support >= config.discovery_min_pair_support)
}

fn path_validated_candidate_passes(transcript: &mintx_infer::Transcript, config: &Config) -> bool {
    primary_candidate_passes(transcript, config)
        && transcript.unsupported_ambiguous_transitions == 0
}

fn write_fasta_atomic(path: &Path, inference: &InferenceResult, config: &Config) -> Result<()> {
    ensure_parent(path)?;
    let temporary = temporary_path(path);
    let mut writer = BufWriter::new(File::create(&temporary)?);
    for (index, transcript) in inference.transcripts.iter().enumerate() {
        if !primary_candidate_passes(transcript, config) {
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
    writer.flush()?;
    drop(writer);
    rename(&temporary, path).with_context(|| {
        format!(
            "failed to atomically replace {} with {}",
            path.display(),
            temporary.display()
        )
    })?;
    Ok(())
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
    ensure_parent(&path)?;
    let temporary = temporary_path(path);
    let mut writer = BufWriter::new(File::create(&temporary)?);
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
    writer.flush()?;
    drop(writer);
    rename(&temporary, path).with_context(|| {
        format!(
            "failed to atomically replace {} with {}",
            path.display(),
            temporary.display()
        )
    })?;
    Ok(())
}

fn write_gfa(path: &Path, graph: &UnitigGraph, k: usize) -> Result<()> {
    ensure_parent(path)?;
    let writer = BufWriter::new(File::create(path)?);
    graph.write_gfa(writer, k)
}

fn write_gfa_atomic(path: &Path, graph: &UnitigGraph, k: usize) -> Result<()> {
    ensure_parent(path)?;
    let (temporary, file) = create_new_temporary_file(path, "low-k-gfa", "low-k GFA")?;
    let mut temporary_guard = TemporaryPathGuard::new(temporary);
    let mut writer = BufWriter::new(file);
    graph.write_gfa(&mut writer, k)?;
    writer.flush()?;
    drop(writer);
    if let Err(error) = rename(temporary_guard.path(), path) {
        return Err(error).with_context(|| {
            format!(
                "failed to atomically replace {} with {}",
                path.display(),
                temporary_guard.path().display()
            )
        });
    }
    temporary_guard.commit();
    Ok(())
}

fn write_active_regions_atomic(
    path: &Path,
    rows: &[active_regions::ActiveRegionRow],
    patch_application_enabled: bool,
) -> Result<()> {
    ensure_parent(path)?;
    let (temporary, file) =
        create_new_temporary_file(path, "active-regions", "active-region audit")?;
    let mut temporary_guard = TemporaryPathGuard::new(temporary);
    let mut writer = BufWriter::new(file);
    write_active_region_rows(&mut writer, rows, patch_application_enabled)?;
    writer.flush()?;
    writer.get_ref().sync_all()?;
    drop(writer);
    if let Err(error) = rename(temporary_guard.path(), path) {
        return Err(error).with_context(|| {
            format!(
                "failed to atomically replace {} with {}",
                path.display(),
                temporary_guard.path().display()
            )
        });
    }
    temporary_guard.commit();
    Ok(())
}

fn write_bcec_audit(path: &Path, summary: &BcecAuditSummary) -> Result<()> {
    ensure_parent(path)?;
    let (temporary, file) = create_new_temporary_file(path, "bcec", "BCEC audit")?;
    let mut temporary_guard = TemporaryPathGuard::new(temporary);
    let mut writer = BufWriter::new(file);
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
    write_bcec_class_stats(&mut writer, "exact_fragment", summary.exact_fragments)?;
    write_bcec_class_stats(&mut writer, "full_path", summary.full_paths)?;
    write_bcec_class_stats(&mut writer, "branch_signature", summary.branch_signatures)?;
    for bin in &summary.binned {
        let prefix = format!("bcec_endpoint_{}", bin.endpoint_bin_width);
        write_bcec_class_stats(&mut writer, &prefix, bin.classes)?;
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
    writer.flush()?;
    drop(writer);
    if let Err(error) = rename(temporary_guard.path(), path) {
        return Err(error).with_context(|| {
            format!(
                "failed to atomically replace {} with {}",
                path.display(),
                temporary_guard.path().display()
            )
        });
    }
    temporary_guard.commit();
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
) -> Result<()> {
    ensure_parent(path)?;
    let mut writer = BufWriter::new(File::create(path)?);
    writeln!(writer, "engine\tv2")?;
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
    writeln!(
        writer,
        "read_store_observe_nested_in_evidence\t{}",
        config.read_store.is_some()
    )?;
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
    Ok(())
}

fn tier_output_paths(prefix: &Path) -> [PathBuf; 5] {
    [
        PathBuf::from(format!("{}.all.fa", prefix.display())),
        PathBuf::from(format!(
            "{}.{}.fa",
            prefix.display(),
            ConfidenceTier::High.as_str()
        )),
        PathBuf::from(format!(
            "{}.{}.fa",
            prefix.display(),
            ConfidenceTier::Discovery.as_str()
        )),
        PathBuf::from(format!(
            "{}.{}.fa",
            prefix.display(),
            ConfidenceTier::Fragment.as_str()
        )),
        PathBuf::from(format!("{}.path-validated.fa", prefix.display())),
    ]
}

fn validate_bcec_audit_destination(config: &Config) -> Result<()> {
    let Some(audit_path) = &config.bcec_audit else {
        return Ok(());
    };
    let mut protected = vec![
        ("left input".to_string(), config.left.clone()),
        ("assembly output".to_string(), config.output.clone()),
    ];
    if let Some(path) = &config.right {
        protected.push(("right input".to_string(), path.clone()));
    }
    for (index, path) in config.long_reads.iter().enumerate() {
        protected.push((format!("long-read input {}", index + 1), path.clone()));
    }
    for (label, path) in [
        ("report output", config.report.as_ref()),
        ("confidence output", config.confidence.as_ref()),
        ("GFA output", config.gfa.as_ref()),
        ("low-k GFA output", config.low_k_gfa.as_ref()),
        ("read store", config.read_store.as_ref()),
        ("active-region output", config.active_regions.as_ref()),
    ] {
        if let Some(path) = path {
            protected.push((label.to_string(), path.clone()));
        }
    }
    if let Some(prefix) = &config.tier_prefix {
        for (label, path) in [
            "tier all output",
            "tier high output",
            "tier discovery output",
            "tier fragment output",
            "tier path-validated output",
        ]
        .into_iter()
        .zip(tier_output_paths(prefix))
        {
            protected.push((label.to_string(), path));
        }
    }

    validate_destination_aliases(audit_path, "BCEC audit", protected)
}

fn validate_low_k_gfa_destination(config: &Config) -> Result<()> {
    let Some(low_k_gfa_path) = &config.low_k_gfa else {
        return Ok(());
    };
    let mut protected = vec![
        ("left input".to_string(), config.left.clone()),
        ("assembly output".to_string(), config.output.clone()),
    ];
    if let Some(path) = &config.right {
        protected.push(("right input".to_string(), path.clone()));
    }
    for (index, path) in config.long_reads.iter().enumerate() {
        protected.push((format!("long-read input {}", index + 1), path.clone()));
    }
    for (label, path) in [
        ("report output", config.report.as_ref()),
        ("confidence output", config.confidence.as_ref()),
        ("primary GFA output", config.gfa.as_ref()),
        ("BCEC audit output", config.bcec_audit.as_ref()),
        ("read store", config.read_store.as_ref()),
        ("active-region output", config.active_regions.as_ref()),
    ] {
        if let Some(path) = path {
            protected.push((label.to_string(), path.clone()));
        }
    }
    if let Some(prefix) = &config.tier_prefix {
        for (label, path) in [
            "tier all output",
            "tier high output",
            "tier discovery output",
            "tier fragment output",
            "tier path-validated output",
        ]
        .into_iter()
        .zip(tier_output_paths(prefix))
        {
            protected.push((label.to_string(), path));
        }
    }
    validate_destination_aliases(low_k_gfa_path, "low-k GFA", protected)
}

fn validate_read_store_destination(config: &Config) -> Result<()> {
    let Some(store_path) = &config.read_store else {
        return Ok(());
    };
    let mut protected = vec![
        ("left input".to_string(), config.left.clone()),
        ("assembly output".to_string(), config.output.clone()),
    ];
    if let Some(path) = &config.right {
        protected.push(("right input".to_string(), path.clone()));
    }
    for (index, path) in config.long_reads.iter().enumerate() {
        protected.push((format!("long-read input {}", index + 1), path.clone()));
    }
    for (label, path) in [
        ("report output", config.report.as_ref()),
        ("confidence output", config.confidence.as_ref()),
        ("primary GFA output", config.gfa.as_ref()),
        ("low-k GFA output", config.low_k_gfa.as_ref()),
        ("BCEC audit output", config.bcec_audit.as_ref()),
        ("active-region output", config.active_regions.as_ref()),
    ] {
        if let Some(path) = path {
            protected.push((label.to_string(), path.clone()));
        }
    }
    if let Some(prefix) = &config.tier_prefix {
        for (label, path) in [
            "tier all output",
            "tier high output",
            "tier discovery output",
            "tier fragment output",
            "tier path-validated output",
        ]
        .into_iter()
        .zip(tier_output_paths(prefix))
        {
            protected.push((label.to_string(), path));
        }
    }
    validate_directory_destination_aliases(store_path, "read store", protected)
}

fn validate_active_regions_destination(config: &Config) -> Result<()> {
    let Some(active_path) = &config.active_regions else {
        return Ok(());
    };
    let mut protected = vec![
        ("left input".to_string(), config.left.clone()),
        ("assembly output".to_string(), config.output.clone()),
    ];
    if let Some(path) = &config.right {
        protected.push(("right input".to_string(), path.clone()));
    }
    for (index, path) in config.long_reads.iter().enumerate() {
        protected.push((format!("long-read input {}", index + 1), path.clone()));
    }
    for (label, path) in [
        ("report output", config.report.as_ref()),
        ("confidence output", config.confidence.as_ref()),
        ("primary GFA output", config.gfa.as_ref()),
        ("low-k GFA output", config.low_k_gfa.as_ref()),
        ("BCEC audit output", config.bcec_audit.as_ref()),
        ("read store", config.read_store.as_ref()),
    ] {
        if let Some(path) = path {
            protected.push((label.to_string(), path.clone()));
        }
    }
    if let Some(prefix) = &config.tier_prefix {
        for (label, path) in [
            "tier all output",
            "tier high output",
            "tier discovery output",
            "tier fragment output",
            "tier path-validated output",
        ]
        .into_iter()
        .zip(tier_output_paths(prefix))
        {
            protected.push((label.to_string(), path));
        }
    }
    validate_destination_aliases(active_path, "active-region output", protected)
}

fn validate_destination_aliases(
    destination: &Path,
    destination_label: &str,
    protected: Vec<(String, PathBuf)>,
) -> Result<()> {
    let normalized_destination = normalize_alias_path(destination)?;
    for (label, protected_path) in protected {
        let normalized_protected = normalize_alias_path(&protected_path)?;
        if normalized_destination == normalized_protected
            || paths_refer_to_same_existing_file(destination, &protected_path)
        {
            bail!(
                "v2 {destination_label} path {} aliases {label} {}",
                destination.display(),
                protected_path.display()
            );
        }
    }
    Ok(())
}

fn validate_directory_destination_aliases(
    destination: &Path,
    destination_label: &str,
    protected: Vec<(String, PathBuf)>,
) -> Result<()> {
    let normalized_destination = normalize_alias_path(destination)?;
    for (label, protected_path) in protected {
        let normalized_protected = normalize_alias_path(&protected_path)?;
        if normalized_destination == normalized_protected
            || normalized_protected.starts_with(&normalized_destination)
            || normalized_destination.starts_with(&normalized_protected)
            || paths_refer_to_same_existing_file(destination, &protected_path)
        {
            bail!(
                "v2 {destination_label} path {} overlaps {label} {}",
                destination.display(),
                protected_path.display()
            );
        }
    }
    Ok(())
}

fn normalize_alias_path(path: &Path) -> Result<PathBuf> {
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .context("failed to resolve the current directory for output path validation")?
            .join(path)
    };

    let mut existing = absolute;
    let mut suffix = Vec::new();
    loop {
        match std::fs::canonicalize(&existing) {
            Ok(mut resolved) => {
                for component in suffix.iter().rev() {
                    resolved.push(component);
                }
                return Ok(lexically_normalize_path(&resolved));
            }
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
                let Some(name) = existing.file_name() else {
                    return Err(error).with_context(|| {
                        format!("failed to normalize output path {}", path.display())
                    });
                };
                suffix.push(name.to_os_string());
                if !existing.pop() {
                    return Err(error).with_context(|| {
                        format!("failed to normalize output path {}", path.display())
                    });
                }
            }
            Err(error) => {
                return Err(error).with_context(|| {
                    format!("failed to normalize output path {}", path.display())
                });
            }
        }
    }
}

fn lexically_normalize_path(path: &Path) -> PathBuf {
    let mut normalized = PathBuf::new();
    for component in path.components() {
        match component {
            Component::Prefix(prefix) => normalized.push(prefix.as_os_str()),
            Component::RootDir => normalized.push(component.as_os_str()),
            Component::CurDir => {}
            Component::ParentDir => {
                normalized.pop();
            }
            Component::Normal(value) => normalized.push(value),
        }
    }
    normalized
}

#[cfg(unix)]
fn paths_refer_to_same_existing_file(left: &Path, right: &Path) -> bool {
    use std::os::unix::fs::MetadataExt;

    let (Ok(left), Ok(right)) = (std::fs::metadata(left), std::fs::metadata(right)) else {
        return false;
    };
    left.dev() == right.dev() && left.ino() == right.ino()
}

#[cfg(not(unix))]
fn paths_refer_to_same_existing_file(_left: &Path, _right: &Path) -> bool {
    false
}

fn ensure_parent(path: &Path) -> Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            create_dir_all(parent)?;
        }
    }
    Ok(())
}

fn temporary_path(path: &Path) -> PathBuf {
    let mut name = path.as_os_str().to_os_string();
    name.push(format!(".tmp.{}", std::process::id()));
    PathBuf::from(name)
}

fn create_new_temporary_file(
    path: &Path,
    temporary_kind: &str,
    output_label: &str,
) -> Result<(PathBuf, File)> {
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
                        "failed to create {output_label} temporary file {}",
                        temporary.display()
                    )
                });
            }
        }
    }
    bail!(
        "failed to allocate a unique {output_label} temporary file beside {}",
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
mod tests {
    use std::fs;

    use mintx_cdbg::{spectrum_from_counts, BidirectedGraph, GraphOptions, UnitigGraph};
    use mintx_infer::Transcript;

    use super::*;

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

        // The opt-in warehouse is observed in the primary paired-reader loop,
        // but must not feed back into graph construction or inference.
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
        let active_text = fs::read_to_string(store_on.active_regions.as_ref().unwrap()).unwrap();
        assert!(active_text.contains("# audit_mode=observational"));
        assert!(active_text.contains("# assembly_semantics_changed=false"));
        assert!(active_text.contains("region_id\tunitig_id\torientation"));
        let store_report = fs::read_to_string(store_on.report.as_ref().unwrap()).unwrap();
        assert!(store_report.contains("read_store\ttrue"));
        assert!(store_report.contains("active_regions\ttrue"));
        assert!(store_report.contains("active_region_schema_version\t1"));
        let store = PairStore::open(store_on.read_store.as_ref().unwrap()).unwrap();
        assert_eq!(store.pair_count(), 2);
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
        for pair in 0..5 {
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
        let primary = ExactKmerSet::from_spectrum(&primary_spectrum, primary_k).unwrap();
        let (proposals, runs) =
            propose_primary_kmers_from_low_unitigs(&primary, primary_k, &low_unitigs, 3.0, 2, 3);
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
        let terminal = ExactKmerSet::from_spectrum(&terminal_spectrum, primary_k).unwrap();
        let (terminal_proposals, terminal_runs) =
            propose_primary_kmers_from_low_unitigs(&terminal, primary_k, &low_unitigs, 3.0, 2, 3);
        assert_eq!(terminal_runs, 0);
        assert!(terminal_proposals.is_empty());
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
        let index = TerminalEndIndex::build(&inference, k);
        let mut accepted = Vec::new();
        collect_paired_terminal_observations(
            b"GGATCTTAA",
            b"GCACTTGGAT",
            EndSide::Suffix,
            &index,
            &inference,
            k,
            20,
            30,
            2,
            &mut accepted,
        );
        assert_eq!(accepted, vec![(0, EndSide::Suffix, b"TTAA".to_vec())]);

        let mut rejected = Vec::new();
        collect_paired_terminal_observations(
            b"GGATCTTAA",
            b"TTTTTAAAAA",
            EndSide::Suffix,
            &index,
            &inference,
            k,
            20,
            30,
            2,
            &mut rejected,
        );
        assert!(rejected.is_empty());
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
        let stats = retain_bounded_paired_extensions(
            &mut inference,
            vec![Some(short_parent.clone()), Some(long_parent)],
            100,
            0.25,
        );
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

        let mut left = transcript.clone();
        left.sequence = b"ACGATCCGTAGGCTAACGTT".to_vec();
        let mut right = transcript;
        right.sequence = b"AACGTTGGCATACCTGAACT".to_vec();
        let joined = b"ACGATCCGTAGGCTAACGTTGGCATACCTGAACT".to_vec();
        let expected = joined.clone().min(reverse_complement_sequence(&joined));
        let mut inference = InferenceResult {
            transcripts: vec![left, right],
            ..InferenceResult::default()
        };
        let stats = stitch_reciprocal_overlaps(&mut inference, &config, 6, 30, 6);
        assert_eq!(stats.candidates, 1);
        assert_eq!(stats.accepted, 1);
        assert!(inference
            .transcripts
            .iter()
            .any(|transcript| transcript.sequence == expected));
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
}
