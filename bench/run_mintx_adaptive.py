#!/usr/bin/env python3
"""Run a small MinTx public-read adaptive preset.

The wrapper first profiles k-mer retention with a cheap MinTx --profile-only
run, then chooses between the fast low-depth component setting and a higher
read-remap path-fill setting.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import subprocess
import time
from pathlib import Path


LOW_DEPTH_VARIANT = "low_depth_m2_l50_component"
PUBLIC_REMAP_VARIANT = "public_remap_k21_m1_l100_paths_fill"
PUBLIC_REMAP_LONG_VARIANT = "public_remap_k31_m1_l100_paths_fill"
DEGRADED_COMPONENT_VARIANT = "degraded_component_k25_m3_degraded_recall"
DEFAULT_PATH_APPROX_OVERLAP_COMPACT_SEED_K = 15
D16_DENSITY_PRESETS = {"d16-density", "d16-density-aggressive"}
D001624_DENSITY_PRESETS = {"d001624-density"}
D067136_DENSITY_PRESETS = {"d067136-density"}
PATH_COMPACT_PRESETS = D16_DENSITY_PRESETS | D001624_DENSITY_PRESETS | D067136_DENSITY_PRESETS
COMPONENT_COMPACT_PRESETS = {"d001237-density"}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--left", required=True)
    parser.add_argument("--right")
    parser.add_argument("--outdir", required=True)
    parser.add_argument(
        "--mintx-bin", default="mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument("--revcomp-left", action="store_true")
    parser.add_argument("--revcomp-right", action="store_true")
    parser.add_argument("--ratio-cutoff", type=float, default=0.06)
    parser.add_argument("--read-len-cutoff", type=float, default=70.0)
    parser.add_argument("--long-read-len-cutoff", type=float, default=95.0)
    parser.add_argument(
        "--selector-mode",
        choices=["public", "auto", "degraded"],
        default="public",
        help=(
            "public preserves the read-remap selector; auto can select the "
            "degraded-recall component preset from preflight k-mer retention; "
            "degraded forces that component preset"
        ),
    )
    parser.add_argument("--degraded-ratio-cutoff", type=float, default=0.15)
    parser.add_argument("--degraded-read-len-cutoff", type=float, default=95.0)
    parser.add_argument("--preflight-sample-records", type=int, default=512)
    parser.add_argument("--preflight-k", type=int, default=25)
    parser.add_argument("--preflight-min-count", type=int, default=2)
    parser.add_argument("--counter", choices=["memory", "bucket"], default="bucket")
    parser.add_argument("--minimizer-len", type=int, default=10)
    parser.add_argument("--buckets", type=int, default=64)
    parser.add_argument("--max-bucket-kmers", type=int, default=1_000_000)
    parser.add_argument("--split-buckets", type=int, default=16)
    parser.add_argument("--max-split-depth", type=int, default=8)
    parser.add_argument("--bucket-overflow", choices=["chunk", "split"], default="chunk")
    parser.add_argument("--merge-fan-in", type=int, default=64)
    parser.add_argument("--bridges", action="store_true")
    parser.add_argument("--pair-links", action="store_true")
    parser.add_argument("--components", action="store_true")
    parser.add_argument(
        "--low-depth-output",
        choices=["component", "paths"],
        default="component",
        help="for the low-depth variant, emit component paths for broad recall or paths only for compact output",
    )
    parser.add_argument(
        "--component-output-mode",
        choices=["ranked", "read-kmer-cover"],
        default="ranked",
    )
    parser.add_argument("--component-max-output-bases", type=int, default=0)
    parser.add_argument("--component-read-kmer-weight-cap", type=int, default=20)
    parser.add_argument("--component-read-kmer-cover-candidate-limit", type=int, default=0)
    parser.add_argument("--component-read-kmer-cover-record-penalty", type=int, default=0)
    parser.add_argument(
        "--component-read-kmer-cover-repeat-component-penalty-fraction",
        type=float,
        default=1.0,
    )
    parser.add_argument("--component-read-kmer-cover-total-weight", type=float, default=0.0)
    parser.add_argument("--component-read-kmer-cover-replacement-weight", type=float, default=0.0)
    parser.add_argument(
        "--component-read-kmer-cover-external-pair-bonus-weight",
        type=float,
        default=0.0,
    )
    parser.add_argument("--component-min-novel-kmer-fraction", type=float, default=0.0)
    parser.add_argument("--component-min-residual-coverage-fraction", type=float, default=0.0)
    parser.add_argument("--component-min-fit-abundance-fraction", type=float, default=0.0)
    parser.add_argument("--component-prune-low-fit-abundance-fraction", type=float, default=0.0)
    parser.add_argument("--component-prune-high-fit-residual-fraction", type=float, default=0.0)
    parser.add_argument("--component-prune-fit-soft-only", action="store_true")
    parser.add_argument(
        "--component-prune-exact-delete-preset",
        choices=["none", "guarded-isolated"],
        default="none",
    )
    parser.add_argument("--component-prune-exact-delete-min-deleted-bases", type=int, default=0)
    parser.add_argument("--component-prune-exact-delete-max-source-targets", type=int, default=0)
    parser.add_argument(
        "--component-prune-exact-delete-max-abundance-fraction-ratio",
        type=float,
        default=0.0,
    )
    parser.add_argument("--component-prune-exact-delete-max-target-unique-kmers", type=int, default=0)
    parser.add_argument("--component-prune-exact-delete-soft-normal-only", action="store_true")
    parser.add_argument("--component-stitch-overlap-bases", type=int, default=16)
    parser.add_argument("--component-contained-trim-bases", type=int, default=4)
    parser.add_argument("--component-near-duplicate-max-diffs", type=int, default=1)
    parser.add_argument("--component-approx-overlap-compact-min-overlap", type=int, default=0)
    parser.add_argument("--component-approx-overlap-compact-max-overlap", type=int, default=0)
    parser.add_argument("--component-approx-overlap-compact-min-identity", type=float, default=0.0)
    parser.add_argument("--component-approx-overlap-compact-seed-k", type=int, default=10)
    parser.add_argument("--component-approx-overlap-compact-max-prefix-hits", type=int, default=32)
    parser.add_argument("--component-approx-overlap-compact-max-iterations", type=int, default=1)
    parser.add_argument("--component-approx-overlap-compact-cross-component", action="store_true")
    parser.add_argument("--component-approx-overlap-compact-cross-min-pair-support", type=int, default=1)
    parser.add_argument("--component-approx-overlap-compact-preselect", action="store_true")
    parser.add_argument(
        "--component-terminal-trim-preset",
        choices=["manual", "off", "degraded-clean"],
        default="manual",
    )
    parser.add_argument("--component-terminal-trim-weak-kmers", action="store_true")
    parser.add_argument("--component-terminal-trim-scan-kmers", type=int, default=64)
    parser.add_argument("--component-terminal-trim-min-run", type=int, default=2)
    parser.add_argument("--component-terminal-trim-count-slack", type=int, default=0)
    parser.add_argument("--component-terminal-trim-max-bases", type=int, default=8)
    parser.add_argument(
        "--component-compact-preset",
        choices=["manual", "d001237-density"],
        default="manual",
    )
    parser.add_argument("--path-max-output-bases", type=int, default=0)
    parser.add_argument("--path-max-output-read-base-fraction", type=float, default=0.0)
    parser.add_argument("--path-compact-refill-passes", type=int, default=0)
    parser.add_argument("--path-min-novel-kmer-fraction", type=float, default=0.0)
    parser.add_argument(
        "--path-compact-preset",
        choices=[
            "manual",
            "d001624-density",
            "d067136-density",
            "d16-density",
            "d16-density-aggressive",
        ],
        default="manual",
    )
    parser.add_argument(
        "--path-mode",
        choices=[
            "auto",
            "greedy",
            "coverage",
            "bridge-length",
            "bridge-span",
            "adaptive",
            "confident",
            "safe",
        ],
        default="auto",
    )
    parser.add_argument("--min-path-bridge-support", type=int, default=0)
    parser.add_argument("--bridge-length-ratio-cutoff", type=float, default=0.14)
    parser.add_argument(
        "--path-output-mode",
        choices=[
            "ranked",
            "length-ranked",
            "read-kmer-cover",
            "support-read-kmer-cover",
            "bridge-read-kmer-cover",
        ],
        default="ranked",
    )
    parser.add_argument("--path-read-kmer-weight-cap", type=int, default=20)
    parser.add_argument("--path-read-kmer-cover-candidate-limit", type=int, default=0)
    parser.add_argument("--path-read-kmer-cover-record-penalty", type=int, default=0)
    parser.add_argument("--path-bridge-cover-tail-pure-graph-fill", action="store_true")
    parser.add_argument("--path-bridge-cover-tail-pure-graph-fill-max-len", type=int, default=0)
    parser.add_argument(
        "--path-bridge-cover-tail-pure-graph-fill-max-mean-cov",
        type=float,
        default=0.0,
    )
    parser.add_argument("--path-overlap-compact-min-overlap", type=int, default=0)
    parser.add_argument("--path-overlap-compact-max-overlap", type=int, default=31)
    parser.add_argument("--path-approx-overlap-compact-min-overlap", type=int, default=0)
    parser.add_argument("--path-approx-overlap-compact-max-overlap", type=int, default=0)
    parser.add_argument("--path-approx-overlap-compact-min-identity", type=float, default=0.0)
    parser.add_argument("--path-approx-overlap-compact-seed-k", type=int)
    parser.add_argument("--path-approx-overlap-compact-max-prefix-hits", type=int, default=32)
    parser.add_argument("--path-approx-overlap-compact-max-iterations", type=int, default=1)
    parser.add_argument(
        "--path-approx-overlap-compact-min-candidate-score-margin",
        type=int,
        default=0,
    )
    parser.add_argument("--path-approx-overlap-compact-revcomp", action="store_true")
    parser.add_argument("--path-approx-overlap-compact-revcomp-max-overlap", type=int, default=0)
    parser.add_argument(
        "--path-approx-overlap-compact-require-path-compatible-below-overlap",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-min-pair-support",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-pair-support-below-overlap",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-pair-reciprocal-best",
        action="store_true",
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-min-pair-dominance",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-min-source-bridge-support-sum",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum-min-graph-fill-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-risk-preset",
        choices=["none", "source-graph-low-evidence-v1", "source-graph-strict-low-evidence-v1"],
        default="none",
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-source-bridge-support-below-overlap",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-min-solid-junction-kmers",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-solid-junction-below-overlap",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-min-solid-junction-kmers",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-min-solid-junction-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--path-approx-overlap-candidates-tsv",
        help="Write MinTx approximate path-overlap candidate diagnostics to this TSV.",
    )
    parser.add_argument("--path-near-contained-identity", type=float, default=0.0)
    parser.add_argument("--path-near-contained-max-overhang", type=int, default=0)
    parser.add_argument("--path-near-contained-seed-k", type=int, default=15)
    parser.add_argument("--path-near-contained-max-len", type=int, default=0)
    parser.add_argument("--path-near-contained-forward-only", action="store_true")
    parser.add_argument("--path-prune-pure-graph-fill-max-len", type=int, default=0)
    parser.add_argument("--path-prune-pure-graph-fill-max-mean-cov", type=float, default=0.0)
    parser.add_argument(
        "--path-prune-pure-graph-fill-keep-min-bridge-support-sum",
        type=int,
        default=0,
    )
    parser.add_argument("--path-skip-pure-graph-fill-max-len", type=int, default=0)
    parser.add_argument("--path-skip-pure-graph-fill-max-mean-cov", type=float, default=0.0)
    parser.add_argument("--path-graph-fill-unbridged-endpoints", action="store_true")
    parser.add_argument("--path-graph-fill-after-bridge-cover", action="store_true")
    parser.add_argument("--path-graph-fill-reciprocal-best", action="store_true")
    parser.add_argument("--path-graph-fill-max-coverage-ratio", type=float, default=0.0)
    parser.add_argument("--path-graph-fill-min-pair-support", type=int, default=0)
    parser.add_argument("--path-graph-fill-pair-span-bonus", type=int, default=0)
    args = parser.parse_args()
    apply_component_compact_preset(args)
    apply_path_compact_preset(args)
    fill_path_compact_defaults(args)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    preflight_report = outdir / "mintx_adaptive.preflight.report.tsv"
    sample_reads, sample_read_bases = sample_input_read_stats(
        args.left, args.right, args.preflight_sample_records
    )
    sample_mean_read_len = sample_read_bases / sample_reads if sample_reads else 0.0
    needs_ratio = path_mode_auto_needs_ratio(args)
    needs_degraded_ratio = args.selector_mode == "auto"
    skip_preflight = args.selector_mode == "degraded" or (
        sample_mean_read_len >= args.long_read_len_cutoff
        and not needs_ratio
        and not needs_degraded_ratio
    )

    preflight_cmd: list[str] = []
    preflight_seconds = 0.0
    preflight_returncode = 0
    if skip_preflight:
        reads = sample_reads
        read_bases = sample_read_bases
        distinct = 0
        solid = 0
        ratio = 0.0
        mean_read_len = sample_mean_read_len
        write_decision_tsv(
            preflight_report,
            {
                "profile_only_skipped": "true",
                "sample_reads": str(sample_reads),
                "sample_read_bases": str(sample_read_bases),
                "sample_mean_read_len": f"{sample_mean_read_len:.12g}",
                "reads": str(reads),
                "read_bases": str(read_bases),
                "distinct_kmers": "0",
                "solid_kmers": "0",
            },
        )
    else:
        preflight_cmd = base_cmd(args, outdir / "mintx_adaptive-preflight-buckets")
        preflight_cmd.extend(
            [
                "-k",
                str(args.preflight_k),
                "-m",
                str(args.preflight_min_count),
                "-l",
                "50",
                "-o",
                str(outdir / "mintx_adaptive.preflight.unused.fa"),
                "--report",
                str(preflight_report),
                "--profile-only",
            ]
        )

        preflight_start = time.perf_counter()
        preflight = subprocess.run(preflight_cmd, text=True)
        preflight_seconds = time.perf_counter() - preflight_start
        preflight_returncode = preflight.returncode
        if preflight.returncode != 0:
            return preflight.returncode

        preflight_metrics = read_metric_tsv(preflight_report)
        distinct = int(preflight_metrics.get("distinct_kmers", "0") or "0")
        solid = int(preflight_metrics.get("solid_kmers", "0") or "0")
        reads = int(preflight_metrics.get("reads", "0") or "0")
        read_bases = int(preflight_metrics.get("read_bases", "0") or "0")
        ratio = solid / distinct if distinct else 0.0
        mean_read_len = read_bases / reads if reads else 0.0

    variant, reason = choose_variant(args, mean_read_len, ratio, skip_preflight)

    path_mode, path_mode_reason = resolve_path_mode(args, variant, ratio)
    min_path_bridge_support, min_path_bridge_support_reason = resolve_min_path_bridge_support(
        args, variant, path_mode
    )
    final_cmd = final_variant_cmd(args, outdir, variant, path_mode, min_path_bridge_support)
    final_start = time.perf_counter()
    final = subprocess.run(final_cmd, text=True)
    final_seconds = time.perf_counter() - final_start

    decision = {
        "adaptive_selector": selector_name(args.selector_mode),
        "adaptive_selector_mode": args.selector_mode,
        "adaptive_variant": variant,
        "adaptive_decision_reason": reason,
        "adaptive_ratio_cutoff": f"{args.ratio_cutoff:.12g}",
        "adaptive_read_len_cutoff": f"{args.read_len_cutoff:.12g}",
        "adaptive_long_read_len_cutoff": f"{args.long_read_len_cutoff:.12g}",
        "adaptive_degraded_ratio_cutoff": f"{args.degraded_ratio_cutoff:.12g}",
        "adaptive_degraded_read_len_cutoff": f"{args.degraded_read_len_cutoff:.12g}",
        "adaptive_revcomp_left": str(args.revcomp_left).lower(),
        "adaptive_revcomp_right": str(args.revcomp_right).lower(),
        "adaptive_preflight_k": str(args.preflight_k),
        "adaptive_preflight_min_count": str(args.preflight_min_count),
        "adaptive_preflight_sample_records": str(args.preflight_sample_records),
        "adaptive_preflight_skipped": str(skip_preflight).lower(),
        "adaptive_preflight_sample_reads": str(sample_reads),
        "adaptive_preflight_sample_read_bases": str(sample_read_bases),
        "adaptive_preflight_sample_mean_read_len": f"{sample_mean_read_len:.12g}",
        "adaptive_preflight_reads": str(reads),
        "adaptive_preflight_read_bases": str(read_bases),
        "adaptive_preflight_mean_read_len": f"{mean_read_len:.12g}",
        "adaptive_preflight_distinct_kmers": str(distinct),
        "adaptive_preflight_solid_kmers": str(solid),
        "adaptive_preflight_solid_distinct_ratio": f"{ratio:.12g}",
        "adaptive_low_depth_output": args.low_depth_output,
        "adaptive_component_compact_preset": args.component_compact_preset,
        "adaptive_component_output_mode": args.component_output_mode,
        "adaptive_component_max_output_bases": str(args.component_max_output_bases),
        "adaptive_component_read_kmer_weight_cap": str(args.component_read_kmer_weight_cap),
        "adaptive_component_read_kmer_cover_candidate_limit": str(
            args.component_read_kmer_cover_candidate_limit
        ),
        "adaptive_component_read_kmer_cover_record_penalty": str(
            args.component_read_kmer_cover_record_penalty
        ),
        "adaptive_component_read_kmer_cover_repeat_component_penalty_fraction": (
            f"{args.component_read_kmer_cover_repeat_component_penalty_fraction:.12g}"
        ),
        "adaptive_component_read_kmer_cover_total_weight": f"{args.component_read_kmer_cover_total_weight:.12g}",
        "adaptive_component_read_kmer_cover_replacement_weight": (
            f"{args.component_read_kmer_cover_replacement_weight:.12g}"
        ),
        "adaptive_component_read_kmer_cover_external_pair_bonus_weight": (
            f"{args.component_read_kmer_cover_external_pair_bonus_weight:.12g}"
        ),
        "adaptive_component_min_novel_kmer_fraction": f"{args.component_min_novel_kmer_fraction:.12g}",
        "adaptive_component_min_residual_coverage_fraction": (
            f"{args.component_min_residual_coverage_fraction:.12g}"
        ),
        "adaptive_component_min_fit_abundance_fraction": f"{args.component_min_fit_abundance_fraction:.12g}",
        "adaptive_component_prune_low_fit_abundance_fraction": f"{args.component_prune_low_fit_abundance_fraction:.12g}",
        "adaptive_component_prune_high_fit_residual_fraction": f"{args.component_prune_high_fit_residual_fraction:.12g}",
        "adaptive_component_prune_fit_soft_only": str(args.component_prune_fit_soft_only).lower(),
        "adaptive_component_prune_exact_delete_preset": args.component_prune_exact_delete_preset,
        "adaptive_component_prune_exact_delete_min_deleted_bases": str(
            args.component_prune_exact_delete_min_deleted_bases
        ),
        "adaptive_component_prune_exact_delete_max_source_targets": str(
            args.component_prune_exact_delete_max_source_targets
        ),
        "adaptive_component_prune_exact_delete_max_abundance_fraction_ratio": (
            f"{args.component_prune_exact_delete_max_abundance_fraction_ratio:.12g}"
        ),
        "adaptive_component_prune_exact_delete_max_target_unique_kmers": str(
            args.component_prune_exact_delete_max_target_unique_kmers
        ),
        "adaptive_component_prune_exact_delete_soft_normal_only": str(
            args.component_prune_exact_delete_soft_normal_only
        ).lower(),
        "adaptive_component_stitch_overlap_bases": str(args.component_stitch_overlap_bases),
        "adaptive_component_contained_trim_bases": str(args.component_contained_trim_bases),
        "adaptive_component_near_duplicate_max_diffs": str(args.component_near_duplicate_max_diffs),
        "adaptive_component_approx_overlap_compact_min_overlap": str(
            args.component_approx_overlap_compact_min_overlap
        ),
        "adaptive_component_approx_overlap_compact_max_overlap": str(
            args.component_approx_overlap_compact_max_overlap
        ),
        "adaptive_component_approx_overlap_compact_min_identity": (
            f"{args.component_approx_overlap_compact_min_identity:.12g}"
        ),
        "adaptive_component_approx_overlap_compact_seed_k": str(
            args.component_approx_overlap_compact_seed_k
        ),
        "adaptive_component_approx_overlap_compact_max_prefix_hits": str(
            args.component_approx_overlap_compact_max_prefix_hits
        ),
        "adaptive_component_approx_overlap_compact_max_iterations": str(
            args.component_approx_overlap_compact_max_iterations
        ),
        "adaptive_component_approx_overlap_compact_cross_component": str(
            args.component_approx_overlap_compact_cross_component
        ).lower(),
        "adaptive_component_approx_overlap_compact_cross_min_pair_support": str(
            args.component_approx_overlap_compact_cross_min_pair_support
        ),
        "adaptive_component_approx_overlap_compact_preselect": str(
            args.component_approx_overlap_compact_preselect
        ).lower(),
        "adaptive_component_terminal_trim_preset": args.component_terminal_trim_preset,
        "adaptive_component_terminal_trim_weak_kmers": str(
            args.component_terminal_trim_weak_kmers
        ).lower(),
        "adaptive_component_terminal_trim_scan_kmers": str(
            args.component_terminal_trim_scan_kmers
        ),
        "adaptive_component_terminal_trim_min_run": str(args.component_terminal_trim_min_run),
        "adaptive_component_terminal_trim_count_slack": str(
            args.component_terminal_trim_count_slack
        ),
        "adaptive_component_terminal_trim_max_bases": str(
            args.component_terminal_trim_max_bases
        ),
        "adaptive_path_max_output_bases": str(args.path_max_output_bases),
        "adaptive_path_max_output_read_base_fraction": f"{args.path_max_output_read_base_fraction:.12g}",
        "adaptive_path_compact_refill_passes": str(args.path_compact_refill_passes),
        "adaptive_path_min_novel_kmer_fraction": f"{args.path_min_novel_kmer_fraction:.12g}",
        "adaptive_path_compact_preset": args.path_compact_preset,
        "adaptive_path_mode_requested": args.path_mode,
        "adaptive_path_mode": path_mode,
        "adaptive_path_mode_reason": path_mode_reason,
        "adaptive_min_path_bridge_support": str(min_path_bridge_support),
        "adaptive_min_path_bridge_support_reason": min_path_bridge_support_reason,
        "adaptive_bridge_length_ratio_cutoff": f"{args.bridge_length_ratio_cutoff:.12g}",
        "adaptive_path_output_mode": args.path_output_mode,
        "adaptive_path_read_kmer_weight_cap": str(args.path_read_kmer_weight_cap),
        "adaptive_path_read_kmer_cover_candidate_limit": str(args.path_read_kmer_cover_candidate_limit),
        "adaptive_path_read_kmer_cover_record_penalty": str(args.path_read_kmer_cover_record_penalty),
        "adaptive_path_bridge_cover_tail_pure_graph_fill": str(
            args.path_bridge_cover_tail_pure_graph_fill
        ).lower(),
        "adaptive_path_bridge_cover_tail_pure_graph_fill_max_len": str(
            args.path_bridge_cover_tail_pure_graph_fill_max_len
        ),
        "adaptive_path_bridge_cover_tail_pure_graph_fill_max_mean_cov": (
            f"{args.path_bridge_cover_tail_pure_graph_fill_max_mean_cov:.12g}"
        ),
        "adaptive_path_overlap_compact_min_overlap": str(args.path_overlap_compact_min_overlap),
        "adaptive_path_overlap_compact_max_overlap": str(args.path_overlap_compact_max_overlap),
        "adaptive_path_approx_overlap_compact_min_overlap": str(
            args.path_approx_overlap_compact_min_overlap
        ),
        "adaptive_path_approx_overlap_compact_max_overlap": str(
            args.path_approx_overlap_compact_max_overlap
        ),
        "adaptive_path_approx_overlap_compact_min_identity": f"{args.path_approx_overlap_compact_min_identity:.12g}",
        "adaptive_path_approx_overlap_compact_seed_k": str(args.path_approx_overlap_compact_seed_k),
        "adaptive_path_approx_overlap_compact_max_prefix_hits": str(
            args.path_approx_overlap_compact_max_prefix_hits
        ),
        "adaptive_path_approx_overlap_compact_max_iterations": str(
            args.path_approx_overlap_compact_max_iterations
        ),
        "adaptive_path_approx_overlap_compact_revcomp": str(
            args.path_approx_overlap_compact_revcomp
        ).lower(),
        "adaptive_path_approx_overlap_compact_revcomp_max_overlap": str(
            args.path_approx_overlap_compact_revcomp_max_overlap
        ),
        "adaptive_path_approx_overlap_compact_require_path_compatible_below_overlap": str(
            args.path_approx_overlap_compact_require_path_compatible_below_overlap
        ),
        "adaptive_path_approx_overlap_compact_noncompatible_min_pair_support": str(
            args.path_approx_overlap_compact_noncompatible_min_pair_support
        ),
        "adaptive_path_approx_overlap_compact_noncompatible_pair_support_below_overlap": str(
            args.path_approx_overlap_compact_noncompatible_pair_support_below_overlap
        ),
        "adaptive_path_approx_overlap_compact_noncompatible_pair_reciprocal_best": str(
            args.path_approx_overlap_compact_noncompatible_pair_reciprocal_best
        ).lower(),
        "adaptive_path_approx_overlap_compact_noncompatible_min_pair_dominance": (
            f"{args.path_approx_overlap_compact_noncompatible_min_pair_dominance:.12g}"
        ),
        "adaptive_path_approx_overlap_compact_noncompatible_min_source_bridge_support_sum": str(
            args.path_approx_overlap_compact_noncompatible_min_source_bridge_support_sum
        ),
        "adaptive_path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum": str(
            args.path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum
        ),
        "adaptive_path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction": (
            f"{args.path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction:.12g}"
        ),
        "adaptive_path_approx_overlap_compact_noncompatible_risk_preset": (
            args.path_approx_overlap_compact_noncompatible_risk_preset
        ),
        "adaptive_path_approx_overlap_compact_noncompatible_source_bridge_support_below_overlap": str(
            args.path_approx_overlap_compact_noncompatible_source_bridge_support_below_overlap
        ),
        "adaptive_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers": str(
            args.path_approx_overlap_compact_noncompatible_min_solid_junction_kmers
        ),
        "adaptive_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap": str(
            args.path_approx_overlap_compact_noncompatible_solid_junction_below_overlap
        ),
        "adaptive_path_approx_overlap_compact_min_candidate_score_margin": str(
            args.path_approx_overlap_compact_min_candidate_score_margin
        ),
        "adaptive_path_approx_overlap_compact_min_solid_junction_kmers": str(
            args.path_approx_overlap_compact_min_solid_junction_kmers
        ),
        "adaptive_path_approx_overlap_compact_min_solid_junction_fraction": (
            f"{args.path_approx_overlap_compact_min_solid_junction_fraction:.12g}"
        ),
        "adaptive_path_approx_overlap_candidates_tsv": args.path_approx_overlap_candidates_tsv
        or "",
        "adaptive_path_near_contained_identity": f"{args.path_near_contained_identity:.12g}",
        "adaptive_path_near_contained_max_overhang": str(args.path_near_contained_max_overhang),
        "adaptive_path_near_contained_seed_k": str(args.path_near_contained_seed_k),
        "adaptive_path_near_contained_max_len": str(args.path_near_contained_max_len),
        "adaptive_path_near_contained_forward_only": str(
            args.path_near_contained_forward_only
        ).lower(),
        "adaptive_path_prune_pure_graph_fill_max_len": str(args.path_prune_pure_graph_fill_max_len),
        "adaptive_path_prune_pure_graph_fill_max_mean_cov": f"{args.path_prune_pure_graph_fill_max_mean_cov:.12g}",
        "adaptive_path_prune_pure_graph_fill_keep_min_bridge_support_sum": str(
            args.path_prune_pure_graph_fill_keep_min_bridge_support_sum
        ),
        "adaptive_path_skip_pure_graph_fill_max_len": str(args.path_skip_pure_graph_fill_max_len),
        "adaptive_path_skip_pure_graph_fill_max_mean_cov": f"{args.path_skip_pure_graph_fill_max_mean_cov:.12g}",
        "adaptive_path_graph_fill_unbridged_endpoints": str(
            args.path_graph_fill_unbridged_endpoints
        ).lower(),
        "adaptive_path_graph_fill_after_bridge_cover": str(
            args.path_graph_fill_after_bridge_cover
        ).lower(),
        "adaptive_path_graph_fill_reciprocal_best": str(
            args.path_graph_fill_reciprocal_best
        ).lower(),
        "adaptive_path_graph_fill_max_coverage_ratio": f"{args.path_graph_fill_max_coverage_ratio:.12g}",
        "adaptive_path_graph_fill_min_pair_support": str(args.path_graph_fill_min_pair_support),
        "adaptive_path_graph_fill_pair_span_bonus": str(args.path_graph_fill_pair_span_bonus),
        "adaptive_preflight_seconds": f"{preflight_seconds:.3f}",
        "adaptive_preflight_returncode": str(preflight_returncode),
        "adaptive_preflight_report": str(preflight_report),
        "adaptive_final_seconds": f"{final_seconds:.3f}",
        "adaptive_final_returncode": str(final.returncode),
        "adaptive_preflight_command": " ".join(preflight_cmd),
        "adaptive_final_command": " ".join(final_cmd),
    }
    write_decision_tsv(outdir / "mintx_adaptive.decision.tsv", decision)
    report = outdir / "mintx_adaptive.report.tsv"
    if report.exists():
        append_report_metrics(report, decision)

    return final.returncode


def path_mode_auto_needs_ratio(args: argparse.Namespace) -> bool:
    compact_output = (
        args.path_max_output_bases > 0
        or args.path_max_output_read_base_fraction > 0.0
        or args.path_min_novel_kmer_fraction > 0.0
    )
    ranked_output = args.path_output_mode in {
        "ranked",
        "length-ranked",
    }
    return args.path_mode == "auto" and compact_output and ranked_output


def selector_name(selector_mode: str) -> str:
    if selector_mode in {"auto", "degraded"}:
        return "transcriptome_degraded_kmin"
    return "public_solid_distinct_ratio"


def choose_variant(
    args: argparse.Namespace,
    mean_read_len: float,
    ratio: float,
    preflight_skipped: bool,
) -> tuple[str, str]:
    if args.selector_mode == "degraded":
        return DEGRADED_COMPONENT_VARIANT, "selector_mode_degraded"
    if (
        args.selector_mode == "auto"
        and mean_read_len >= args.degraded_read_len_cutoff
        and ratio >= args.degraded_ratio_cutoff
    ):
        return DEGRADED_COMPONENT_VARIANT, "degraded_ratio_ge_cutoff"
    if mean_read_len >= args.long_read_len_cutoff:
        reason = (
            "sample_mean_read_len_ge_long_cutoff"
            if preflight_skipped
            else "mean_read_len_ge_long_cutoff"
        )
        return PUBLIC_REMAP_LONG_VARIANT, reason
    if mean_read_len >= args.read_len_cutoff:
        return PUBLIC_REMAP_VARIANT, "mean_read_len_ge_cutoff"
    if ratio <= args.ratio_cutoff:
        return PUBLIC_REMAP_VARIANT, "solid_distinct_ratio_le_cutoff"
    return LOW_DEPTH_VARIANT, "short_read_and_ratio_gt_cutoff"


def apply_path_compact_preset(args: argparse.Namespace) -> None:
    if args.path_compact_preset == "manual":
        return
    if args.path_compact_preset not in PATH_COMPACT_PRESETS:
        raise ValueError(f"unknown path compact preset: {args.path_compact_preset}")
    if args.path_compact_preset in D001624_DENSITY_PRESETS:
        apply_d001624_density_preset(args)
        return
    if args.path_compact_preset in D067136_DENSITY_PRESETS:
        apply_d067136_density_preset(args)
        return

    aggressive = args.path_compact_preset == "d16-density-aggressive"
    if args.path_max_output_bases == 0:
        args.path_max_output_bases = 457_800
    if args.path_min_novel_kmer_fraction == 0.0:
        args.path_min_novel_kmer_fraction = 0.45
    if args.path_output_mode == "ranked":
        args.path_output_mode = "bridge-read-kmer-cover"
    if args.path_read_kmer_cover_candidate_limit == 0:
        args.path_read_kmer_cover_candidate_limit = 7_500
    if args.path_overlap_compact_min_overlap == 0:
        args.path_overlap_compact_min_overlap = 10
    if args.path_approx_overlap_compact_min_overlap == 0:
        args.path_approx_overlap_compact_min_overlap = 6 if aggressive else 10
    if args.path_approx_overlap_compact_max_overlap == 0:
        args.path_approx_overlap_compact_max_overlap = 80
    if args.path_approx_overlap_compact_min_identity == 0.0:
        args.path_approx_overlap_compact_min_identity = 0.90 if aggressive else 0.92
    if args.path_approx_overlap_compact_seed_k is None:
        args.path_approx_overlap_compact_seed_k = 6 if aggressive else 10
    if not args.path_approx_overlap_compact_revcomp:
        args.path_approx_overlap_compact_revcomp = True
    if args.path_approx_overlap_compact_revcomp_max_overlap == 0:
        args.path_approx_overlap_compact_revcomp_max_overlap = 120
    if not args.path_graph_fill_unbridged_endpoints:
        args.path_graph_fill_unbridged_endpoints = True
    if not args.path_graph_fill_reciprocal_best:
        args.path_graph_fill_reciprocal_best = True
    if args.path_graph_fill_max_coverage_ratio == 0.0:
        args.path_graph_fill_max_coverage_ratio = 3.0
    if args.path_bridge_cover_tail_pure_graph_fill_max_len == 0:
        args.path_bridge_cover_tail_pure_graph_fill_max_len = 125
    if args.path_bridge_cover_tail_pure_graph_fill_max_mean_cov == 0.0:
        args.path_bridge_cover_tail_pure_graph_fill_max_mean_cov = 1.1


def apply_component_compact_preset(args: argparse.Namespace) -> None:
    if args.component_compact_preset == "manual":
        return
    if args.component_compact_preset not in COMPONENT_COMPACT_PRESETS:
        raise ValueError(f"unknown component compact preset: {args.component_compact_preset}")
    if args.component_compact_preset == "d001237-density":
        apply_d001237_component_density_preset(args)


def apply_d001237_component_density_preset(args: argparse.Namespace) -> None:
    use_default_component_approx_overlap_seed = (
        args.component_approx_overlap_compact_min_overlap == 0
        and args.component_approx_overlap_compact_max_overlap == 0
        and args.component_approx_overlap_compact_min_identity == 0.0
        and args.component_approx_overlap_compact_seed_k == 10
    )
    args.low_depth_output = "component"
    if args.component_output_mode == "ranked":
        args.component_output_mode = "read-kmer-cover"
    if args.component_max_output_bases == 0:
        args.component_max_output_bases = 27_550
    if args.component_read_kmer_cover_candidate_limit == 0:
        args.component_read_kmer_cover_candidate_limit = 1_450
    if args.component_read_kmer_cover_record_penalty == 0:
        args.component_read_kmer_cover_record_penalty = 500
    if args.component_read_kmer_cover_total_weight == 0.0:
        args.component_read_kmer_cover_total_weight = 0.05
    if args.component_stitch_overlap_bases == 16:
        args.component_stitch_overlap_bases = 12
    if args.component_near_duplicate_max_diffs == 1:
        args.component_near_duplicate_max_diffs = 4
    if args.component_approx_overlap_compact_min_overlap == 0:
        args.component_approx_overlap_compact_min_overlap = 10
    if args.component_approx_overlap_compact_max_overlap == 0:
        args.component_approx_overlap_compact_max_overlap = 80
    if args.component_approx_overlap_compact_min_identity == 0.0:
        args.component_approx_overlap_compact_min_identity = 0.90
    if use_default_component_approx_overlap_seed:
        args.component_approx_overlap_compact_seed_k = 6


def apply_d001624_density_preset(args: argparse.Namespace) -> None:
    if args.path_max_output_bases == 0:
        args.path_max_output_bases = 79_750
    if args.path_compact_refill_passes == 0:
        args.path_compact_refill_passes = 6
    if not args.path_graph_fill_after_bridge_cover:
        args.path_graph_fill_after_bridge_cover = True
    if args.path_output_mode == "ranked":
        args.path_output_mode = "read-kmer-cover"
    if args.path_read_kmer_cover_candidate_limit == 0:
        args.path_read_kmer_cover_candidate_limit = 950
    if args.path_read_kmer_cover_record_penalty == 0:
        args.path_read_kmer_cover_record_penalty = 1_000
    if args.path_approx_overlap_compact_min_overlap == 0:
        args.path_approx_overlap_compact_min_overlap = 4
    if args.path_approx_overlap_compact_max_overlap == 0:
        args.path_approx_overlap_compact_max_overlap = 60
    if args.path_approx_overlap_compact_min_identity == 0.0:
        args.path_approx_overlap_compact_min_identity = 0.90
    if args.path_approx_overlap_compact_seed_k is None:
        args.path_approx_overlap_compact_seed_k = 4
    if args.path_approx_overlap_compact_require_path_compatible_below_overlap == 0:
        args.path_approx_overlap_compact_require_path_compatible_below_overlap = 10
    if not args.path_approx_overlap_compact_revcomp:
        args.path_approx_overlap_compact_revcomp = True
    if args.path_approx_overlap_compact_revcomp_max_overlap == 0:
        args.path_approx_overlap_compact_revcomp_max_overlap = 150
    if args.path_near_contained_identity == 0.0:
        args.path_near_contained_identity = 0.90


def apply_d067136_density_preset(args: argparse.Namespace) -> None:
    if args.path_max_output_bases == 0:
        args.path_max_output_bases = 285_000
    if args.path_output_mode == "ranked":
        args.path_output_mode = "read-kmer-cover"
    if args.path_read_kmer_cover_candidate_limit == 0:
        args.path_read_kmer_cover_candidate_limit = 7_500
    if args.path_read_kmer_cover_record_penalty == 0:
        args.path_read_kmer_cover_record_penalty = 700
    if args.path_graph_fill_max_coverage_ratio == 0.0:
        args.path_graph_fill_max_coverage_ratio = 4.0


def fill_path_compact_defaults(args: argparse.Namespace) -> None:
    if args.path_approx_overlap_compact_seed_k is None:
        args.path_approx_overlap_compact_seed_k = DEFAULT_PATH_APPROX_OVERLAP_COMPACT_SEED_K


def sample_input_read_stats(left: str, right: str | None, limit: int = 4096) -> tuple[int, int]:
    reads, bases = sample_sequence_file(Path(left), limit)
    if right:
        right_reads, right_bases = sample_sequence_file(Path(right), limit)
        reads += right_reads
        bases += right_bases
    return reads, bases


def sample_sequence_file(path: Path, limit: int) -> tuple[int, int]:
    reads = 0
    bases = 0
    with open_text_maybe_gzip(path) as handle:
        first = handle.readline()
        if not first:
            return 0, 0
        if first.startswith("@"):
            seq = handle.readline().strip()
            handle.readline()
            handle.readline()
            reads += 1
            bases += len(seq)
            while reads < limit:
                header = handle.readline()
                if not header:
                    break
                seq = handle.readline().strip()
                handle.readline()
                handle.readline()
                reads += 1
                bases += len(seq)
        elif first.startswith(">"):
            current = 0
            for line in handle:
                if line.startswith(">"):
                    reads += 1
                    bases += current
                    current = 0
                    if reads >= limit:
                        break
                else:
                    current += len(line.strip())
            if reads < limit and current:
                reads += 1
                bases += current
    return reads, bases


def open_text_maybe_gzip(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def base_cmd(args: argparse.Namespace, work_dir: Path) -> list[str]:
    return [
        args.mintx_bin,
        "assemble",
        "--engine", "legacy",
        "-1",
        args.left,
        *(["-2", args.right, "--check-pair-ids"] if args.right else []),
        "--counter",
        args.counter,
        "--minimizer-len",
        str(args.minimizer_len),
        "--buckets",
        str(args.buckets),
        "--max-bucket-kmers",
        str(args.max_bucket_kmers),
        "--split-buckets",
        str(args.split_buckets),
        "--max-split-depth",
        str(args.max_split_depth),
        "--bucket-overflow",
        args.bucket_overflow,
        "--merge-fan-in",
        str(args.merge_fan_in),
        "--work-dir",
        str(work_dir),
        *(["--revcomp-left"] if args.revcomp_left else []),
        *(["--revcomp-right"] if args.revcomp_right else []),
    ]


def final_variant_cmd(
    args: argparse.Namespace,
    outdir: Path,
    variant: str,
    path_mode: str,
    min_path_bridge_support: int,
) -> list[str]:
    cmd = base_cmd(args, outdir / "mintx_adaptive-buckets")
    if variant == PUBLIC_REMAP_VARIANT:
        cmd.extend(["-k", "21", "-m", "1", "-l", "100"])
    elif variant == PUBLIC_REMAP_LONG_VARIANT:
        cmd.extend(["-k", "31", "-m", "1", "-l", "100"])
    elif variant == LOW_DEPTH_VARIANT:
        cmd.extend(["-k", "25", "-m", "2", "-l", "50"])
    elif variant == DEGRADED_COMPONENT_VARIANT:
        cmd.extend(["-k", "25", "-m", "4", "-l", "150"])
    else:
        raise ValueError(f"unknown variant: {variant}")

    cmd.extend(
        [
            "-o",
            str(outdir / "mintx_adaptive.fa"),
            "--report",
            str(outdir / "mintx_adaptive.report.tsv"),
            *(["--bridges", str(outdir / "mintx_adaptive.bridges.tsv")] if args.bridges else []),
            *(
                ["--pair-links", str(outdir / "mintx_adaptive.pair_links.tsv")]
                if args.pair_links
                else []
            ),
            *(
                ["--components", str(outdir / "mintx_adaptive.components.tsv")]
                if args.components
                else []
            ),
            "--paths",
            str(outdir / "mintx_adaptive.paths.fa"),
            "--path-fill-graph",
            "--path-mode",
            path_mode,
            "--min-path-bridge-support",
            str(min_path_bridge_support),
        ]
    )
    if args.path_max_output_bases > 0:
        cmd.extend(["--path-max-output-bases", str(args.path_max_output_bases)])
    if args.path_max_output_read_base_fraction > 0.0:
        cmd.extend(
            [
                "--path-max-output-read-base-fraction",
                f"{args.path_max_output_read_base_fraction:.12g}",
            ]
        )
    if args.path_compact_refill_passes > 0:
        cmd.extend(["--path-compact-refill-passes", str(args.path_compact_refill_passes)])
    if args.path_min_novel_kmer_fraction > 0.0:
        cmd.extend(
            [
                "--path-min-novel-kmer-fraction",
                f"{args.path_min_novel_kmer_fraction:.12g}",
            ]
        )
    cmd.extend(
        [
            "--path-output-mode",
            args.path_output_mode,
            "--path-read-kmer-weight-cap",
            str(args.path_read_kmer_weight_cap),
            "--path-read-kmer-cover-candidate-limit",
            str(args.path_read_kmer_cover_candidate_limit),
            "--path-read-kmer-cover-record-penalty",
            str(args.path_read_kmer_cover_record_penalty),
            *(
                ["--path-bridge-cover-tail-pure-graph-fill"]
                if args.path_bridge_cover_tail_pure_graph_fill
                else []
            ),
            "--path-bridge-cover-tail-pure-graph-fill-max-len",
            str(args.path_bridge_cover_tail_pure_graph_fill_max_len),
            "--path-bridge-cover-tail-pure-graph-fill-max-mean-cov",
            f"{args.path_bridge_cover_tail_pure_graph_fill_max_mean_cov:.12g}",
            "--path-overlap-compact-min-overlap",
            str(args.path_overlap_compact_min_overlap),
            "--path-overlap-compact-max-overlap",
            str(args.path_overlap_compact_max_overlap),
            "--path-approx-overlap-compact-min-overlap",
            str(args.path_approx_overlap_compact_min_overlap),
            "--path-approx-overlap-compact-max-overlap",
            str(args.path_approx_overlap_compact_max_overlap),
            "--path-approx-overlap-compact-min-identity",
            f"{args.path_approx_overlap_compact_min_identity:.12g}",
            "--path-approx-overlap-compact-seed-k",
            str(args.path_approx_overlap_compact_seed_k),
            "--path-approx-overlap-compact-max-prefix-hits",
            str(args.path_approx_overlap_compact_max_prefix_hits),
            "--path-approx-overlap-compact-max-iterations",
            str(args.path_approx_overlap_compact_max_iterations),
            *(
                ["--path-approx-overlap-compact-revcomp"]
                if args.path_approx_overlap_compact_revcomp
                else []
            ),
            "--path-approx-overlap-compact-revcomp-max-overlap",
            str(args.path_approx_overlap_compact_revcomp_max_overlap),
            "--path-approx-overlap-compact-require-path-compatible-below-overlap",
            str(args.path_approx_overlap_compact_require_path_compatible_below_overlap),
            "--path-approx-overlap-compact-noncompatible-min-pair-support",
            str(args.path_approx_overlap_compact_noncompatible_min_pair_support),
            "--path-approx-overlap-compact-noncompatible-pair-support-below-overlap",
            str(args.path_approx_overlap_compact_noncompatible_pair_support_below_overlap),
            *(
                ["--path-approx-overlap-compact-noncompatible-pair-reciprocal-best"]
                if args.path_approx_overlap_compact_noncompatible_pair_reciprocal_best
                else []
            ),
            "--path-approx-overlap-compact-noncompatible-min-pair-dominance",
            f"{args.path_approx_overlap_compact_noncompatible_min_pair_dominance:.12g}",
            "--path-approx-overlap-compact-noncompatible-min-source-bridge-support-sum",
            str(args.path_approx_overlap_compact_noncompatible_min_source_bridge_support_sum),
            "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum",
            str(args.path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum),
            "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum-min-graph-fill-fraction",
            f"{args.path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction:.12g}",
            "--path-approx-overlap-compact-noncompatible-risk-preset",
            args.path_approx_overlap_compact_noncompatible_risk_preset,
            "--path-approx-overlap-compact-noncompatible-source-bridge-support-below-overlap",
            str(args.path_approx_overlap_compact_noncompatible_source_bridge_support_below_overlap),
            "--path-approx-overlap-compact-noncompatible-min-solid-junction-kmers",
            str(args.path_approx_overlap_compact_noncompatible_min_solid_junction_kmers),
            "--path-approx-overlap-compact-noncompatible-solid-junction-below-overlap",
            str(args.path_approx_overlap_compact_noncompatible_solid_junction_below_overlap),
            "--path-approx-overlap-compact-min-candidate-score-margin",
            str(args.path_approx_overlap_compact_min_candidate_score_margin),
            "--path-approx-overlap-compact-min-solid-junction-kmers",
            str(args.path_approx_overlap_compact_min_solid_junction_kmers),
            "--path-approx-overlap-compact-min-solid-junction-fraction",
            f"{args.path_approx_overlap_compact_min_solid_junction_fraction:.12g}",
            *(
                [
                    "--path-approx-overlap-candidates-tsv",
                    args.path_approx_overlap_candidates_tsv,
                ]
                if args.path_approx_overlap_candidates_tsv
                else []
            ),
            "--path-near-contained-identity",
            f"{args.path_near_contained_identity:.12g}",
            "--path-near-contained-max-overhang",
            str(args.path_near_contained_max_overhang),
            "--path-near-contained-seed-k",
            str(args.path_near_contained_seed_k),
            "--path-near-contained-max-len",
            str(args.path_near_contained_max_len),
            *(
                ["--path-near-contained-forward-only"]
                if args.path_near_contained_forward_only
                else []
            ),
            "--path-prune-pure-graph-fill-max-len",
            str(args.path_prune_pure_graph_fill_max_len),
            "--path-prune-pure-graph-fill-max-mean-cov",
            f"{args.path_prune_pure_graph_fill_max_mean_cov:.12g}",
            "--path-prune-pure-graph-fill-keep-min-bridge-support-sum",
            str(args.path_prune_pure_graph_fill_keep_min_bridge_support_sum),
            "--path-skip-pure-graph-fill-max-len",
            str(args.path_skip_pure_graph_fill_max_len),
            "--path-skip-pure-graph-fill-max-mean-cov",
            f"{args.path_skip_pure_graph_fill_max_mean_cov:.12g}",
            *(
                ["--path-graph-fill-unbridged-endpoints"]
                if args.path_graph_fill_unbridged_endpoints
                else []
            ),
            *(
                ["--path-graph-fill-after-bridge-cover"]
                if args.path_graph_fill_after_bridge_cover
                else []
            ),
            *(
                ["--path-graph-fill-reciprocal-best"]
                if args.path_graph_fill_reciprocal_best
                else []
            ),
            "--path-graph-fill-max-coverage-ratio",
            f"{args.path_graph_fill_max_coverage_ratio:.12g}",
            "--path-graph-fill-min-pair-support",
            str(args.path_graph_fill_min_pair_support),
            "--path-graph-fill-pair-span-bonus",
            str(args.path_graph_fill_pair_span_bonus),
            "--component-output-mode",
            args.component_output_mode,
            "--component-max-output-bases",
            str(args.component_max_output_bases),
            "--component-read-kmer-weight-cap",
            str(args.component_read_kmer_weight_cap),
            "--component-read-kmer-cover-candidate-limit",
            str(args.component_read_kmer_cover_candidate_limit),
            "--component-read-kmer-cover-record-penalty",
            str(args.component_read_kmer_cover_record_penalty),
            "--component-read-kmer-cover-repeat-component-penalty-fraction",
            f"{args.component_read_kmer_cover_repeat_component_penalty_fraction:.12g}",
            "--component-read-kmer-cover-total-weight",
            f"{args.component_read_kmer_cover_total_weight:.12g}",
            "--component-read-kmer-cover-replacement-weight",
            f"{args.component_read_kmer_cover_replacement_weight:.12g}",
            "--component-read-kmer-cover-external-pair-bonus-weight",
            f"{args.component_read_kmer_cover_external_pair_bonus_weight:.12g}",
            "--component-min-novel-kmer-fraction",
            f"{args.component_min_novel_kmer_fraction:.12g}",
            *component_extra_filter_command_args(args),
            "--component-prune-low-fit-abundance-fraction",
            f"{args.component_prune_low_fit_abundance_fraction:.12g}",
            "--component-prune-high-fit-residual-fraction",
            f"{args.component_prune_high_fit_residual_fraction:.12g}",
            *(["--component-prune-fit-soft-only"] if args.component_prune_fit_soft_only else []),
            "--component-prune-exact-delete-preset",
            args.component_prune_exact_delete_preset,
            "--component-prune-exact-delete-min-deleted-bases",
            str(args.component_prune_exact_delete_min_deleted_bases),
            "--component-prune-exact-delete-max-source-targets",
            str(args.component_prune_exact_delete_max_source_targets),
            "--component-prune-exact-delete-max-abundance-fraction-ratio",
            f"{args.component_prune_exact_delete_max_abundance_fraction_ratio:.12g}",
            "--component-prune-exact-delete-max-target-unique-kmers",
            str(args.component_prune_exact_delete_max_target_unique_kmers),
            *(
                ["--component-prune-exact-delete-soft-normal-only"]
                if args.component_prune_exact_delete_soft_normal_only
                else []
            ),
            "--component-stitch-overlap-bases",
            str(args.component_stitch_overlap_bases),
            "--component-contained-trim-bases",
            str(args.component_contained_trim_bases),
            "--component-near-duplicate-max-diffs",
            str(args.component_near_duplicate_max_diffs),
            "--component-approx-overlap-compact-min-overlap",
            str(args.component_approx_overlap_compact_min_overlap),
            "--component-approx-overlap-compact-max-overlap",
            str(args.component_approx_overlap_compact_max_overlap),
            "--component-approx-overlap-compact-min-identity",
            f"{args.component_approx_overlap_compact_min_identity:.12g}",
            "--component-approx-overlap-compact-seed-k",
            str(args.component_approx_overlap_compact_seed_k),
            "--component-approx-overlap-compact-max-prefix-hits",
            str(args.component_approx_overlap_compact_max_prefix_hits),
            "--component-approx-overlap-compact-max-iterations",
            str(args.component_approx_overlap_compact_max_iterations),
            *(
                ["--component-approx-overlap-compact-cross-component"]
                if args.component_approx_overlap_compact_cross_component
                else []
            ),
            "--component-approx-overlap-compact-cross-min-pair-support",
            str(args.component_approx_overlap_compact_cross_min_pair_support),
            *(
                ["--component-approx-overlap-compact-preselect"]
                if args.component_approx_overlap_compact_preselect
                else []
            ),
            *component_terminal_trim_command_args(args),
        ]
    )
    if variant == DEGRADED_COMPONENT_VARIANT:
        cmd.extend(
            [
                "--component-preset",
                "degraded-recall",
                "--component-paths",
                str(outdir / "mintx_adaptive.component_paths.fa"),
            ]
        )
    elif variant == LOW_DEPTH_VARIANT and args.low_depth_output == "component":
        cmd.extend(["--component-paths", str(outdir / "mintx_adaptive.component_paths.fa")])
    return cmd


def component_extra_filter_command_args(args: argparse.Namespace) -> list[str]:
    return [
        "--component-min-residual-coverage-fraction",
        f"{args.component_min_residual_coverage_fraction:.12g}",
        "--component-min-fit-abundance-fraction",
        f"{args.component_min_fit_abundance_fraction:.12g}",
    ]


def component_terminal_trim_command_args(args: argparse.Namespace) -> list[str]:
    cmd = [
        "--component-terminal-trim-preset",
        args.component_terminal_trim_preset,
    ]
    if args.component_terminal_trim_weak_kmers:
        cmd.append("--component-terminal-trim-weak-kmers")
    cmd.extend(
        [
            "--component-terminal-trim-scan-kmers",
            str(args.component_terminal_trim_scan_kmers),
            "--component-terminal-trim-min-run",
            str(args.component_terminal_trim_min_run),
            "--component-terminal-trim-count-slack",
            str(args.component_terminal_trim_count_slack),
            "--component-terminal-trim-max-bases",
            str(args.component_terminal_trim_max_bases),
        ]
    )
    return cmd


def resolve_path_mode(args: argparse.Namespace, variant: str, ratio: float) -> tuple[str, str]:
    if args.path_mode != "auto":
        return args.path_mode, "explicit"
    compact_output = (
        args.path_max_output_bases > 0
        or args.path_max_output_read_base_fraction > 0.0
        or args.path_min_novel_kmer_fraction > 0.0
    )
    if (
        variant == PUBLIC_REMAP_LONG_VARIANT
        and compact_output
        and args.path_output_mode in {"support-read-kmer-cover", "bridge-read-kmer-cover"}
    ):
        return "bridge-span", "long_compact_bridge_cover_requested"
    if (
        variant == PUBLIC_REMAP_LONG_VARIANT
        and compact_output
        and args.path_output_mode in {
            "ranked",
            "length-ranked",
        }
        and ratio >= args.bridge_length_ratio_cutoff
    ):
        if args.path_output_mode == "length-ranked":
            return "bridge-span", "long_compact_length_ranked_ratio_ge_cutoff"
        return "bridge-length", "long_compact_ranked_ratio_ge_cutoff"
    return "coverage", "auto_default_coverage"


def resolve_min_path_bridge_support(
    args: argparse.Namespace, variant: str, path_mode: str
) -> tuple[int, str]:
    if args.min_path_bridge_support > 0:
        return args.min_path_bridge_support, "explicit"
    compact_output = (
        args.path_max_output_bases > 0
        or args.path_max_output_read_base_fraction > 0.0
        or args.path_min_novel_kmer_fraction > 0.0
    )
    if (
        args.path_compact_preset in D16_DENSITY_PRESETS
        and variant == PUBLIC_REMAP_LONG_VARIANT
        and compact_output
    ):
        return 5, "d16_density_preset"
    if (
        variant == PUBLIC_REMAP_LONG_VARIANT
        and compact_output
        and path_mode in {"bridge-length", "bridge-span"}
        and args.path_output_mode in {
            "length-ranked",
            "support-read-kmer-cover",
            "bridge-read-kmer-cover",
        }
    ):
        return 4, "long_compact_bridge_ranked"
    return 2, "default"


def read_metric_tsv(path: Path) -> dict[str, str]:
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if header != ["metric", "value"]:
            return {}
        return {metric: value for metric, value in reader}


def write_decision_tsv(path: Path, metrics: dict[str, str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        writer.writerows(metrics.items())


def append_report_metrics(path: Path, metrics: dict[str, str]) -> None:
    with path.open("a", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerows(metrics.items())


if __name__ == "__main__":
    raise SystemExit(main())
