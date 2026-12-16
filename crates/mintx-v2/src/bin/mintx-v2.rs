use std::path::PathBuf;

use anyhow::Result;
use clap::Parser;

#[derive(Debug, Parser)]
#[command(about = "Standalone MinTx v2 transcriptome assembler")]
struct Args {
    /// Enable the real-RNA-validated balanced algorithm profile.
    #[arg(long)]
    balanced: bool,
    #[arg(short = '1', long)]
    left: PathBuf,
    #[arg(short = '2', long)]
    right: Option<PathBuf>,
    #[arg(long = "long-read")]
    long_reads: Vec<PathBuf>,
    #[arg(short, long)]
    output: PathBuf,
    #[arg(long)]
    report: Option<PathBuf>,
    #[arg(long)]
    confidence: Option<PathBuf>,
    #[arg(long)]
    tier_prefix: Option<PathBuf>,
    #[arg(long)]
    gfa: Option<PathBuf>,
    /// Optional GFA1 sidecar for the accumulated low-k graph used by multi-k rescue.
    #[arg(long)]
    low_k_gfa: Option<PathBuf>,
    /// Write an observational branch-context evidence-class audit TSV.
    #[arg(long)]
    bcec_audit: Option<PathBuf>,
    /// Insert-span bin width used by --bcec-audit.
    #[arg(long, default_value_t = 16)]
    bcec_insert_bin: usize,
    /// Build a queryable paired-read page store during the initial count scan.
    #[arg(long)]
    read_store: Option<PathBuf>,
    /// Write assembly-native terminal continuation witnesses queried from --read-store.
    #[arg(long, requires = "read_store")]
    active_regions: Option<PathBuf>,
    /// Apply only certified --active-regions terminal patches to primary paths.
    #[arg(long, requires = "active_regions")]
    apply_active_regions: bool,
    /// Audit bounded two-sided graph gaps using --read-store.
    #[arg(long, requires = "read_store")]
    local_repair: Option<PathBuf>,
    /// Apply certified --local-repair graph bridges before threading and inference.
    #[arg(long, requires = "local_repair")]
    apply_local_repair: bool,
    /// Local proposal k (default accumulated low-k); primary-k certification is retained.
    #[arg(long, requires = "local_repair")]
    local_repair_k: Option<usize>,
    /// Maximum retained raw candidate payload bytes (default 128 MiB).
    #[arg(long, requires = "local_repair")]
    local_repair_max_candidate_bytes: Option<usize>,
    /// Audit raw FR-fragment support at nominated sites in final candidates.
    #[arg(long, requires = "read_store")]
    fragment_validation: Option<PathBuf>,
    /// Retained raw payload byte bound for --fragment-validation.
    #[arg(long, requires = "fragment_validation")]
    fragment_validation_max_candidate_bytes: Option<usize>,
    /// Total alignment cell bound for --fragment-validation.
    #[arg(long, requires = "fragment_validation")]
    fragment_validation_max_alignment_cells: Option<u64>,
    /// Retained context seed index byte bound for --fragment-validation.
    #[arg(long, requires = "fragment_validation")]
    fragment_validation_max_context_index_bytes: Option<usize>,
    /// Nominated site bound for --fragment-validation.
    #[arg(long, requires = "fragment_validation")]
    fragment_validation_max_sites: Option<usize>,
    /// Total candidate pair association bound for --fragment-validation.
    #[arg(long, requires = "fragment_validation")]
    fragment_validation_max_candidate_pair_refs: Option<usize>,
    /// Snapshot bounded primary weak tips before pruning.
    #[arg(long)]
    weak_tip_regions: Option<PathBuf>,
    /// Write sample-specific fragment span and low-k boundary support diagnostics.
    #[arg(long)]
    threshold_audit: Option<PathBuf>,
    /// Canonical closed-syncmer seed length for --read-store.
    #[arg(long, default_value_t = 21)]
    read_store_seed_k: usize,
    /// Internal s-mer length used by the closed-syncmer selector.
    #[arg(long, default_value_t = 11)]
    read_store_syncmer_s: usize,
    /// Approximate uncompressed paired-read bytes per store page.
    #[arg(long, default_value_t = 1_048_576)]
    read_store_page_bytes: usize,
    /// Maximum accepted length of either mate in --read-store.
    #[arg(long, default_value_t = 100_000)]
    read_store_max_read_len: usize,
    #[arg(long, default_value = "work/mintx-v2")]
    work_dir: PathBuf,
    #[arg(short, long, default_value_t = 27)]
    k: usize,
    #[arg(long, default_value_t = 100)]
    min_len: usize,
    #[arg(long, default_value_t = 3)]
    min_count: u32,
    #[arg(long, default_value_t = 3)]
    rescue_min_count: u32,
    #[arg(long, default_value_t = 30)]
    rescue_min_mean_quality: u8,
    /// Override the exact-count bucket count selected by the profile and file limit.
    #[arg(long)]
    buckets: Option<usize>,
    #[arg(long, default_value_t = 1)]
    threads: usize,
    #[arg(long, default_value_t = 1_000_000)]
    max_bucket_records: usize,
    #[arg(long)]
    keep_temps: bool,
    #[arg(long)]
    revcomp_left: bool,
    /// Reverse-complement right reads before counting. Paired evidence
    /// automatically normalizes raw R2 to FR orientation.
    #[arg(long)]
    revcomp_right: bool,
    #[arg(long, default_value_t = 16)]
    max_pair_bridge_hops: usize,
    #[arg(long, default_value_t = 1000)]
    max_pair_bridge_bases: usize,
    #[arg(long, default_value_t = 700)]
    max_pair_fragment_bases: usize,
    #[arg(long, default_value_t = 16)]
    max_weak_tip_kmers: usize,
    #[arg(long)]
    observed_edges: bool,
    #[arg(long, default_value_t = 2)]
    dominant_edge_min_support: u32,
    #[arg(long, default_value_t = 1.5)]
    dominant_edge_ratio: f64,
    #[arg(long, default_value_t = 0.0)]
    coverage_fallback_min: f32,
    #[arg(long, default_value_t = 2.0)]
    coverage_fallback_ratio: f64,
    #[arg(long, default_value_t = 256)]
    max_extension_unitigs: usize,

    /// Experimentally resolve exact internal primary read gaps through shared graph k-mers.
    #[arg(long)]
    resolve_thread_gaps: bool,

    /// Maximum graph-walk states per read; requires --resolve-thread-gaps.
    #[arg(long)]
    thread_gap_max_states: Option<usize>,

    /// Resolve low-k short-read gaps in the raw view, or in the explicit correction overlay.
    #[arg(long)]
    resolve_low_k_thread_gaps: bool,

    /// Maximum graph-walk states per low-k read; requires --resolve-low-k-thread-gaps.
    #[arg(long)]
    low_k_thread_gap_max_states: Option<usize>,

    /// Reuse graph-count spectral corrections in primary short-read evidence (experimental).
    #[arg(long)]
    correct_primary_evidence: bool,
    /// Reuse the low-k graph-count model in short-read rescue evidence (experimental).
    #[arg(long)]
    correct_low_k_evidence: bool,
    /// Preserve compatible paired/long-read phase choices during path nomination (experimental).
    #[arg(long)]
    preserve_phase_origins: bool,

    /// Research only: retain weak tips with local raw support; downstream quality is unvalidated.
    #[arg(long, requires = "read_store", hide = true)]
    protect_fragment_supported_weak_tips: bool,

    /// Audit raw pair support before weak-tip pruning without applying protection.
    #[arg(long, requires = "read_store")]
    weak_tip_support_audit: Option<PathBuf>,
    #[arg(long, default_value_t = 1)]
    max_path_variants: usize,
    /// Preserve complete read/fragment witnesses while extending graph paths.
    #[arg(long)]
    whole_path_witness: bool,
    /// Lower k used for accumulated proposals and optional validated rescue; 0 disables.
    #[arg(long, default_value_t = 0)]
    accumulated_low_k: usize,
    #[arg(long, default_value_t = 3.0)]
    accumulated_min_unitig_coverage: f32,
    #[arg(long, default_value_t = 16)]
    accumulated_max_novel_run: usize,
    /// Infer a corrected low-k graph and admit only path-validated, well-supported novel sequences.
    #[arg(long)]
    multi_k_rescue: bool,
    #[arg(long, default_value_t = 8)]
    multi_k_rescue_min_read_support: u32,
    #[arg(long, default_value_t = 4)]
    multi_k_rescue_min_pair_support: u32,
    /// Minimum pair support for applying terminal completion to a low-k rescue; 0 disables.
    #[arg(long, default_value_t = 0)]
    multi_k_boundary_min_pair_support: u32,
    /// Build a higher-k graph from the already corrected primary reads and admit only adaptive completions; 0 disables.
    #[arg(long, default_value_t = 0)]
    adaptive_high_k: usize,
    #[arg(long, default_value_t = 4)]
    adaptive_high_k_min_pair_support: u32,
    /// Select a component-bounded, evidence-risk-filtered set of branch alternatives.
    #[arg(long)]
    component_flow: bool,
    #[arg(long, default_value_t = 1.0)]
    component_flow_min_coverage: f32,
    #[arg(long, default_value_t = 16_384)]
    component_flow_max_paths: usize,
    #[arg(long, default_value_t = 6)]
    component_flow_max_non_dominant: usize,
    #[arg(long, default_value_t = 4)]
    component_flow_max_unsupported: usize,
    /// Jointly select alternatives that explain baseline-uncovered fragment paths.
    #[arg(long)]
    joint_path_cover: bool,
    #[arg(long, default_value_t = 2)]
    joint_path_cover_min_unique_support: u32,
    /// Drop non-high-tier candidates receiving effectively zero fragment responsibility in EM.
    #[arg(long)]
    fragment_competitive_prune: bool,
    #[arg(long, default_value_t = 1e-10)]
    fragment_prune_min_abundance: f64,
    /// Join reciprocal-unique overlaps, allowing read-supported terminal corrections in paired mode.
    #[arg(long)]
    reciprocal_overlap_stitch: bool,
    /// Minimum exact overlap (default 100). Setting this explicitly also
    /// disables shorter pair-supported bridges in the balanced profile.
    #[arg(long)]
    overlap_stitch_min_overlap: Option<usize>,
    #[arg(long, default_value_t = 1000)]
    overlap_stitch_max_overlap: usize,
    #[arg(long, default_value_t = 100)]
    overlap_stitch_min_novel: usize,
    #[arg(long)]
    spectral_correction: bool,
    /// Disable the validated two-pass correction profile.
    #[arg(long, conflicts_with = "spectral_correction")]
    no_spectral_correction: bool,
    #[arg(long, default_value_t = 2)]
    corrected_min_count: u32,
    #[arg(long, default_value_t = 2)]
    correction_min_gain: usize,
    #[arg(long, default_value_t = 2)]
    correction_min_solid_windows: usize,
    #[arg(long, default_value_t = 64)]
    correction_max_weak_run: usize,
    /// Evidence score assigned to a weak k-mer window bracketed by solid anchors.
    #[arg(long, default_value_t = 30)]
    correction_anchor_quality: u8,
    /// Minimum mean evidence score used to retain a low-count corrected k-mer.
    #[arg(long, default_value_t = 30)]
    correction_rescue_mean_quality: u8,
    /// Minimum two-anchor observations required to rescue a low-count k-mer.
    #[arg(long, default_value_t = 0)]
    correction_rescue_min_anchor_count: u32,
    /// Recount only newly rescued k-mers during correction (experimental).
    #[arg(long)]
    sparse_correction_recount: bool,
    /// Disable error-load-adaptive filtering of low-quality count-3/4 k-mers.
    #[arg(long)]
    no_adaptive_solid: bool,
    #[arg(long, default_value_t = 0.2)]
    adaptive_solid_correction_rate: f64,
    #[arg(long, default_value_t = 5)]
    adaptive_solid_min_count: u32,
    #[arg(long, default_value_t = 0.0)]
    primary_min_confidence: f64,
    #[arg(long, default_value_t = 8)]
    discovery_min_read_support: u32,
    #[arg(long, default_value_t = 2)]
    discovery_min_pair_support: u32,
    #[arg(long, default_value_t = 1)]
    terminal_extension_iterations: usize,
    #[arg(long, default_value_t = 2)]
    terminal_extension_min_support: u32,
    #[arg(long, default_value_t = 3.0)]
    terminal_extension_dominance: f64,
    #[arg(long, default_value_t = 100)]
    terminal_extension_max_bases: usize,
    /// Additional mate-geometry-validated terminal extension rounds.
    #[arg(long, default_value_t = 0)]
    paired_terminal_extension_rounds: usize,
    #[arg(long, default_value_t = 2)]
    paired_terminal_extension_min_mate_kmers: usize,
}

fn main() -> Result<()> {
    let args = Args::parse();
    let balanced = args.balanced;
    let paired = args.right.is_some();
    let buckets = args.buckets.unwrap_or_else(|| {
        mintx_v2::default_bucket_count(
            balanced,
            &args.left,
            args.right.as_deref(),
            &args.long_reads,
        )
    });
    let stats = mintx_v2::run_with_options(
        mintx_v2::Config {
            left: args.left,
            right: args.right,
            long_reads: args.long_reads,
            output: args.output,
            report: args.report,
            confidence: args.confidence,
            tier_prefix: args.tier_prefix,
            gfa: args.gfa,
            low_k_gfa: args.low_k_gfa,
            bcec_audit: args.bcec_audit,
            bcec_insert_bin: args.bcec_insert_bin,
            read_store: args.read_store,
            active_regions: args.active_regions,
            apply_active_regions: args.apply_active_regions,
            read_store_seed_k: args.read_store_seed_k,
            read_store_syncmer_s: args.read_store_syncmer_s,
            read_store_page_bytes: args.read_store_page_bytes,
            read_store_max_read_len: args.read_store_max_read_len,
            work_dir: args.work_dir,
            k: args.k,
            min_len: args.min_len,
            min_count: args.min_count,
            rescue_min_count: args.rescue_min_count,
            rescue_min_mean_quality: args.rescue_min_mean_quality,
            buckets,
            threads: args.threads,
            max_bucket_records: args.max_bucket_records,
            keep_temps: args.keep_temps,
            revcomp_left: args.revcomp_left,
            revcomp_right: args.revcomp_right,
            max_pair_bridge_hops: args.max_pair_bridge_hops,
            max_pair_bridge_bases: args.max_pair_bridge_bases,
            max_pair_fragment_bases: args.max_pair_fragment_bases,
            max_weak_tip_kmers: args.max_weak_tip_kmers,
            observed_edges: args.observed_edges,
            dominant_edge_min_support: args.dominant_edge_min_support,
            dominant_edge_ratio: args.dominant_edge_ratio,
            coverage_fallback_min: args.coverage_fallback_min,
            coverage_fallback_ratio: args.coverage_fallback_ratio,
            max_extension_unitigs: args.max_extension_unitigs,
            max_path_variants: if balanced { 4 } else { args.max_path_variants },
            whole_path_witness: balanced || args.whole_path_witness,
            accumulated_low_k: if balanced { 23 } else { args.accumulated_low_k },
            accumulated_min_unitig_coverage: args.accumulated_min_unitig_coverage,
            accumulated_max_novel_run: args.accumulated_max_novel_run,
            multi_k_rescue: balanced || args.multi_k_rescue,
            multi_k_rescue_min_read_support: args.multi_k_rescue_min_read_support,
            multi_k_rescue_min_pair_support: args.multi_k_rescue_min_pair_support,
            multi_k_boundary_min_pair_support: if balanced {
                20
            } else {
                args.multi_k_boundary_min_pair_support
            },
            adaptive_high_k: args.adaptive_high_k,
            adaptive_high_k_min_pair_support: args.adaptive_high_k_min_pair_support,
            component_flow: balanced || args.component_flow,
            component_flow_min_coverage: args.component_flow_min_coverage,
            component_flow_max_paths: args.component_flow_max_paths,
            component_flow_max_non_dominant: args.component_flow_max_non_dominant,
            component_flow_max_unsupported: args.component_flow_max_unsupported,
            joint_path_cover: args.joint_path_cover,
            joint_path_cover_min_unique_support: args.joint_path_cover_min_unique_support,
            fragment_competitive_prune: balanced || args.fragment_competitive_prune,
            fragment_prune_min_abundance: args.fragment_prune_min_abundance,
            reciprocal_overlap_stitch: balanced || args.reciprocal_overlap_stitch,
            overlap_stitch_min_overlap: args.overlap_stitch_min_overlap.unwrap_or(100),
            overlap_stitch_max_overlap: args.overlap_stitch_max_overlap,
            overlap_stitch_min_novel: args.overlap_stitch_min_novel,
            spectral_correction: args.spectral_correction || !args.no_spectral_correction,
            corrected_min_count: args.corrected_min_count,
            correction_min_gain: args.correction_min_gain,
            correction_min_solid_windows: args.correction_min_solid_windows,
            correction_max_weak_run: args.correction_max_weak_run,
            correction_anchor_quality: args.correction_anchor_quality,
            correction_rescue_mean_quality: args.correction_rescue_mean_quality,
            correction_rescue_min_anchor_count: args.correction_rescue_min_anchor_count,
            sparse_correction_recount: args.sparse_correction_recount,
            adaptive_solid: !args.no_adaptive_solid,
            adaptive_solid_correction_rate: args.adaptive_solid_correction_rate,
            adaptive_solid_min_count: args.adaptive_solid_min_count,
            primary_min_confidence: args.primary_min_confidence,
            discovery_min_read_support: args.discovery_min_read_support,
            discovery_min_pair_support: args.discovery_min_pair_support,
            terminal_extension_iterations: if balanced {
                1
            } else {
                args.terminal_extension_iterations
            },
            terminal_extension_min_support: if balanced {
                1
            } else {
                args.terminal_extension_min_support
            },
            terminal_extension_dominance: if balanced {
                1.0
            } else {
                args.terminal_extension_dominance
            },
            terminal_extension_max_bases: args.terminal_extension_max_bases,
            paired_terminal_extension_rounds: if balanced && paired {
                1
            } else {
                args.paired_terminal_extension_rounds
            },
            paired_terminal_extension_min_mate_kmers: args.paired_terminal_extension_min_mate_kmers,
        },
        mintx_v2::LocalRepairConfig {
            audit: args.local_repair,
            apply: args.apply_local_repair,
            weak_tip_regions: args.weak_tip_regions,
            proposal_k: args.local_repair_k,
            max_candidate_bytes: args.local_repair_max_candidate_bytes,
        },
        mintx_v2::FragmentValidationConfig {
            audit: args.fragment_validation,
            max_candidate_bytes: args.fragment_validation_max_candidate_bytes,
            max_alignment_cells: args.fragment_validation_max_alignment_cells,
            max_context_index_bytes: args.fragment_validation_max_context_index_bytes,
            max_sites: args.fragment_validation_max_sites,
            max_candidate_pair_refs: args.fragment_validation_max_candidate_pair_refs,
        },
        mintx_v2::ThreadGapConfig {
            resolve_primary: args.resolve_thread_gaps,
            max_walk_states: args.thread_gap_max_states,
        },
        mintx_v2::PrimaryEvidenceCorrectionConfig {
            apply: args.correct_primary_evidence,
        },
        mintx_v2::LowKThreadGapConfig {
            resolve: args.resolve_low_k_thread_gaps,
            max_walk_states: args.low_k_thread_gap_max_states,
        },
        mintx_v2::RecoveryRefinementConfig {
            preserve_phase_origins: args.preserve_phase_origins,
            correct_low_k_evidence: args.correct_low_k_evidence,
            protect_fragment_supported_weak_tips: args.protect_fragment_supported_weak_tips,
            weak_tip_audit: args.weak_tip_support_audit,
        },
        mintx_v2::RunOptions {
            threshold_audit: args.threshold_audit.as_deref(),
            paired_bridges: balanced && args.overlap_stitch_min_overlap.is_none(),
        },
    )?;
    eprintln!(
        "MinTx v2: {} records, {} retained k-mers, {} unitigs, {} transcripts, {:.3}s",
        stats.input_records,
        stats.retained_kmers,
        stats.unitigs,
        stats.output_records,
        stats.total_ms as f64 / 1000.0,
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weak_tip_apply_is_hidden_but_audit_is_public() {
        use clap::CommandFactory;
        let mut command = Args::command();
        let help = command.render_long_help().to_string();
        assert!(!help.contains("--protect-fragment-supported-weak-tips"));
        assert!(help.contains("--weak-tip-support-audit"));
        assert!(command
            .get_arguments()
            .find(|arg| arg.get_id() == "protect_fragment_supported_weak_tips")
            .unwrap()
            .is_hide_set());
        let parsed = Args::try_parse_from([
            "mintx-v2",
            "-1",
            "reads.fq",
            "-2",
            "mates.fq",
            "-o",
            "out.fa",
            "--read-store",
            "store",
            "--protect-fragment-supported-weak-tips",
        ])
        .unwrap();
        assert!(parsed.protect_fragment_supported_weak_tips);
    }

    #[test]
    fn phase_origin_preservation_is_an_independent_opt_in() {
        let off = Args::try_parse_from(["mintx-v2", "-1", "reads.fq", "-o", "out.fa"]).unwrap();
        assert!(!off.preserve_phase_origins);
        let on = Args::try_parse_from([
            "mintx-v2",
            "--balanced",
            "-1",
            "reads.fq",
            "-o",
            "out.fa",
            "--preserve-phase-origins",
        ])
        .unwrap();
        assert!(on.preserve_phase_origins);
        assert!(!on.correct_primary_evidence);
        assert!(!on.resolve_thread_gaps);
    }

    #[test]
    fn weak_tip_protection_requires_a_store_and_keeps_other_recovery_off() {
        assert!(Args::try_parse_from([
            "mintx-v2",
            "-1",
            "reads.fq",
            "-o",
            "out.fa",
            "--protect-fragment-supported-weak-tips",
        ])
        .is_err());
        let on = Args::try_parse_from([
            "mintx-v2",
            "--balanced",
            "-1",
            "reads.fq",
            "-2",
            "mates.fq",
            "-o",
            "out.fa",
            "--read-store",
            "store",
            "--protect-fragment-supported-weak-tips",
            "--weak-tip-support-audit",
            "tips.tsv",
        ])
        .unwrap();
        assert!(on.protect_fragment_supported_weak_tips);
        assert_eq!(on.weak_tip_support_audit, Some(PathBuf::from("tips.tsv")));
        assert!(!on.preserve_phase_origins);
        assert!(!on.correct_primary_evidence);
    }

    #[test]
    fn low_k_evidence_correction_is_an_independent_opt_in() {
        let off = Args::try_parse_from(["mintx-v2", "-1", "reads.fq", "-o", "out.fa"]).unwrap();
        assert!(!off.correct_low_k_evidence);
        let on = Args::try_parse_from([
            "mintx-v2",
            "--balanced",
            "-1",
            "reads.fq",
            "-o",
            "out.fa",
            "--correct-low-k-evidence",
        ])
        .unwrap();
        assert!(on.correct_low_k_evidence);
        assert!(!on.correct_primary_evidence);
        assert!(!on.resolve_low_k_thread_gaps);
        assert!(!on.preserve_phase_origins);
    }

    #[test]
    fn low_k_thread_gap_cli_flags_are_independent_and_default_off() {
        let off = Args::try_parse_from(["mintx-v2", "-1", "reads.fq", "-o", "out.fa"]).unwrap();
        assert!(!off.resolve_low_k_thread_gaps);
        assert!(off.low_k_thread_gap_max_states.is_none());
        let on = Args::try_parse_from([
            "mintx-v2",
            "-1",
            "reads.fq",
            "-o",
            "out.fa",
            "--resolve-low-k-thread-gaps",
            "--low-k-thread-gap-max-states",
            "37",
        ])
        .unwrap();
        assert!(on.resolve_low_k_thread_gaps);
        assert_eq!(on.low_k_thread_gap_max_states, Some(37));
        assert!(!on.resolve_thread_gaps);
        assert!(!on.correct_primary_evidence);
    }
}
