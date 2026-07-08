#!/usr/bin/env python3
"""Run the near-full terminal-walk probe/materializer replay panel."""

from __future__ import annotations

import argparse
import csv
import heapq
import math
import shutil
import shlex
import subprocess
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
PROBE_SCRIPT = SCRIPT_DIR / "probe_partial_terminal_walk_extensions.py"
MATERIALIZE_SCRIPT = SCRIPT_DIR / "materialize_partial_terminal_extensions.py"
EVALUATE_SCRIPT = SCRIPT_DIR / "evaluate_sim.py"
READ_OVERHANG_SCRIPT = SCRIPT_DIR / "materialize_candidate_residual_read_overhangs.py"

METRICS = {
    "full+contained_recall": "full_interval_or_truth_contained_recall",
    "partial/full_recall": "partial_or_full_transcript_recall",
    "mean_transcript_coverage": "mean_transcript_coverage",
    "records": "assembly_records",
    "uncontained": "uncontained_contigs",
    "chimeric_rate": "path_chimeric_rate",
}
COMPARISON_FIELDS = [
    "cycle",
    "cases",
    "full+contained_recall",
    "partial/full_recall",
    "mean_transcript_coverage",
    "records",
    "uncontained",
    "chimeric_rate",
]
INPUT_MANIFEST_FIELDS = [
    "label",
    "component_fasta",
    "left_reads",
    "left_read_records",
    "right_reads",
    "right_read_records",
    "truth_fasta",
    "truth_records",
]
TRANSCRIPT_DELTA_FIELDS = [
    "label",
    "transcript",
    "gene_id",
    "previous_status",
    "current_status",
    "status_delta",
    "previous_interval_coverage",
    "current_interval_coverage",
    "delta_interval_coverage",
    "previous_covered_bases",
    "current_covered_bases",
    "delta_covered_bases",
    "previous_largest_gap_bases",
    "current_largest_gap_bases",
    "delta_largest_gap_bases",
    "current_applied_candidates",
    "current_applied_stop_reasons",
    "current_hits",
]
CANDIDATE_DELTA_FIELDS = [
    "label",
    "impact_baseline",
    "candidate_id",
    "walk_stop_reason",
    "transcripts",
    "transcript_count",
    "terminal_record",
    "output_record_name",
    "terminal_side",
    "extension_bases",
    "gap_bases",
    "gap_remaining_bases",
    "read_support",
    "support_margin",
    "branch_points",
    "branch_min_count_ratio",
    "branch_max_second_count",
    "previous_statuses",
    "current_statuses",
    "previous_interval_coverages",
    "current_interval_coverages",
    "previous_covered_bases",
    "current_covered_bases",
    "previous_largest_gap_bases",
    "current_largest_gap_bases",
    "status_deltas",
    "effect_class",
    "full_plus_gain",
    "partial_or_full_gain",
    "mean_delta_interval_coverage",
    "total_delta_covered_bases",
    "total_largest_gap_reduction_bases",
    "covered_bases_per_extension_base",
    "gap_reduction_per_extension_base",
]
CANDIDATE_EFFECT_SUMMARY_FIELDS = [
    "effect_class",
    "candidate_rows",
    "full_plus_gain",
    "partial_or_full_gain",
    "total_delta_covered_bases",
    "total_largest_gap_reduction_bases",
]
CANDIDATE_RESIDUAL_SUMMARY_FIELDS = [
    "label",
    "candidate_id",
    "effect_class",
    "transcripts",
    "current_statuses",
    "terminal_record",
    "output_record_name",
    "next_stage_source_record",
    "terminal_side",
    "extension_bases",
    "gap_remaining_bases",
    "max_current_largest_gap_bases",
    "total_delta_covered_bases",
    "total_largest_gap_reduction_bases",
    "covered_bases_per_extension_base",
    "gap_reduction_per_extension_base",
    "next_stage_hint",
]
CANDIDATE_RESIDUAL_NEXT_STAGE_PLAN_FIELDS = [
    "label",
    "candidate_id",
    "plan_variant",
    "transcripts",
    "next_stage_hint",
    "tool",
    "component_fasta",
    "left_reads",
    "right_reads",
    "source_record",
    "side",
    "max_extension_bases",
    "out",
    "selected_out",
    "summary_out",
    "fasta_out",
    "replay_out",
    "command",
]
CANDIDATE_RESIDUAL_NEXT_STAGE_RUN_FIELDS = [
    "label",
    "candidate_id",
    "plan_variant",
    "tool",
    "source_record",
    "side",
    "returncode",
    "candidate_rows",
    "ready_rows",
    "derived_terminal_target_tail_rows",
    "selected_derived_terminal_target_tail_rows",
    "selected_terminal_target_tail_completion_rows",
    "selected_terminal_target_tail_completion_bases",
    "selected_rows",
    "replay_records",
    "out",
    "selected_out",
    "summary_out",
    "fasta_out",
    "replay_out",
]
CANDIDATE_RESIDUAL_NEIGHBORHOOD_FIELDS = [
    "label",
    "candidate_id",
    "transcript",
    "source_record",
    "terminal_side",
    "source_hit_start",
    "source_hit_end",
    "source_hit_orientation",
    "transcript_left_gap_bases",
    "transcript_right_gap_bases",
    "transcript_largest_gap_bases",
    "same_transcript_hit_records",
    "nearest_upstream_record",
    "nearest_upstream_gap_bases",
    "nearest_upstream_overlap_bases",
    "nearest_downstream_record",
    "nearest_downstream_gap_bases",
    "nearest_downstream_overlap_bases",
    "next_action_hint",
]
CANDIDATE_RESIDUAL_TERMINAL_KMER_SUPPORT_FIELDS = [
    "label",
    "candidate_id",
    "transcript",
    "source_record",
    "terminal_side",
    "k",
    "terminal_context",
    "option_bases",
    "read_kmer_counts",
    "assembly_kmer_counts",
    "truth_expected_base",
    "truth_expected_kmer",
    "truth_expected_read_count",
    "max_option_read_count",
    "supported_option_bases",
    "support_class",
]
CANDIDATE_RESIDUAL_TERMINAL_MATE_SUPPORT_FIELDS = [
    "label",
    "candidate_id",
    "transcript",
    "source_record",
    "terminal_side",
    "anchor_bases",
    "anchor_sequence",
    "mate_k",
    "truth_window_bases",
    "truth_window_sequence",
    "anchor_pair_count",
    "mate_read_count",
    "unique_mate_sequences",
    "truth_window_mate_pair_count",
    "truth_window_mate_kmer_hits",
    "max_mate_kmer_count",
    "top_mate_kmers",
    "support_class",
]
CANDIDATE_RESIDUAL_MISSING_WINDOW_ASSEMBLY_FIELDS = [
    "label",
    "candidate_id",
    "transcript",
    "source_record",
    "terminal_side",
    "missing_window_start",
    "missing_window_end",
    "missing_window_bases",
    "assembly_overlap_bases",
    "assembly_overlap_fraction",
    "overlap_records",
    "best_overlap_record",
    "best_overlap_bases",
    "nearest_record",
    "nearest_gap_bases",
    "support_class",
]
CANDIDATE_RESIDUAL_RECOVERY_DECISION_FIELDS = [
    "label",
    "candidate_id",
    "transcripts",
    "source_record",
    "terminal_side",
    "kmer_support_classes",
    "mate_support_class",
    "missing_window_assembly_support_class",
    "next_recovery_route",
    "blocked_reasons",
]
CANDIDATE_RESIDUAL_COMPONENT_RECOVERY_PLAN_FIELDS = [
    "label",
    "candidate_id",
    "transcripts",
    "next_recovery_route",
    "terminal_record",
    "source_record",
    "terminal_side",
    "component_fasta",
    "terminal_record_found",
    "terminal_record_path",
    "terminal_record_unitigs",
    "raw_component_seed",
    "recommended_recovery_stage",
    "blocked_reasons",
]
CANDIDATE_RESIDUAL_READ_OVERHANG_SUMMARY_FIELDS = [
    "label",
    "plan_rows",
    "eligible_rows",
    "applied_rows",
    "appended_records",
    "appended_bases",
    "unique_overhang_rows",
    "mate_source_supported_rows",
    "applied_transcripts",
    "full_plus_gain",
    "partial_or_full_gain",
    "total_delta_covered_bases",
    "total_largest_gap_reduction_bases",
    "risk_class_counts",
    "status_counts",
    "transcript_status_deltas",
]
CANDIDATE_RESIDUAL_READ_OVERHANG_PLAN_INPUT_FIELDS = [
    "label",
    "candidate_delta_rows",
    "candidate_delta_impact_baselines",
    "candidate_delta_effect_class_counts",
    "residual_rows",
    "residual_effect_class_counts",
    "component_recovery_plan_rows",
    "component_recovery_route_counts",
]
DIRECT_TERMINAL_PARTIAL_READ_OVERHANG_PLAN_FIELDS = [
    "label",
    "candidate_id",
    "transcripts",
    "source_record",
    "terminal_side",
    "interval_coverage",
    "partial_completion_action",
]
DIRECT_TERMINAL_PARTIAL_READ_OVERHANG_SUMMARY_FIELDS = [
    "label",
    "plan_rows",
    "eligible_rows",
    "applied_rows",
    "appended_records",
    "appended_bases",
    "unique_overhang_rows",
    "mate_source_supported_rows",
    "applied_transcripts",
    "full_plus_gain",
    "partial_or_full_gain",
    "total_delta_covered_bases",
    "total_largest_gap_reduction_bases",
    "risk_class_counts",
    "status_counts",
    "transcript_status_deltas",
    "direct_filter_effect_class_counts",
    "direct_filter_status_delta_counts",
    "direct_filter_delta_covered_bases",
    "direct_filter_largest_gap_reduction_bases",
    "direct_filter_max_post_largest_gap_bases",
]
DIRECT_TERMINAL_PARTIAL_NEAR_FULL_GAP_WORKLIST_FIELDS = [
    "label",
    "candidate_id",
    "transcript",
    "status",
    "partial_completion_class",
    "partial_missing_side",
    "source_record",
    "replay_record",
    "best_kmer_record",
    "interval_coverage",
    "covered_bases",
    "uncovered_bases",
    "left_gap_bases",
    "right_gap_bases",
    "largest_gap_bases",
    "direct_filter_effect_class",
    "direct_filter_delta_covered_bases",
    "direct_filter_largest_gap_reduction_bases",
    "next_stage_action",
]
DIRECT_TERMINAL_PARTIAL_GAP_BRIDGE_PLAN_FIELDS = [
    "label",
    "candidate_id",
    "transcripts",
    "source_record",
    "terminal_side",
    "interval_coverage",
    "partial_completion_action",
    "bridge_source",
    "largest_gap_bases",
]
DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_NEAR_FULL_FIELDS = [
    "label",
    "transcript",
    "status",
    "partial_completion_class",
    "partial_missing_side",
    "interval_coverage",
    "covered_bases",
    "uncovered_bases",
    "left_gap_bases",
    "right_gap_bases",
    "largest_gap_bases",
    "best_kmer_record",
    "terminal_kmer_extend_best_record",
    "hit_records",
    "next_stage_action",
]
RESIDUAL_PARTIAL_PRIORITY_WORKLIST_FIELDS = [
    "rank",
    "label",
    "transcript",
    "gene_id",
    "status",
    "partial_completion_class",
    "partial_completion_action",
    "partial_missing_side",
    "interval_coverage",
    "single_record_coverage",
    "kmer_coverage",
    "full_kmer",
    "truth_contained_in_assembly",
    "hit_contigs",
    "best_kmer_record",
    "best_kmer_record_transcript_fraction",
    "covered_bases",
    "uncovered_bases",
    "left_gap_bases",
    "right_gap_bases",
    "largest_gap_bases",
    "covered_intervals",
    "priority_class",
    "next_action_hint",
    "priority_score",
]
FULL_KMER_PARTIAL_BOUNDARY_DIAGNOSTIC_FIELDS = [
    "rank",
    "label",
    "transcript",
    "gene_id",
    "interval_coverage",
    "kmer_coverage",
    "hit_contigs",
    "best_kmer_record",
    "covered_bases",
    "uncovered_bases",
    "left_gap_bases",
    "right_gap_bases",
    "largest_gap_bases",
    "covered_intervals",
    "covered_interval_count",
    "internal_gap_count",
    "internal_gap_bases",
    "max_internal_gap_bases",
    "boundary_gap_bases",
    "diagnostic_class",
    "next_action_hint",
    "diagnostic_score",
]
FULL_KMER_INTERNAL_INTERVAL_STITCH_APPLIED_FIELDS = [
    "label",
    "transcript",
    "left_record",
    "left_start",
    "left_end",
    "left_orientation",
    "right_record",
    "right_start",
    "right_end",
    "right_orientation",
    "internal_gap_bases",
    "left_record_bases",
    "right_record_bases",
    "suffix_prefix_overlap_bases",
    "min_overlap_bases",
    "status",
    "replay_record",
    "stitched_bases",
    "stitched_sequence",
]
DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_CONTEXT_FIELDS = [
    "label",
    "transcript",
    "source_record",
    "terminal_kmer_extend_source",
    "interval_coverage",
    "left_gap_bases",
    "right_gap_bases",
    "largest_gap_bases",
    "source_hit_start",
    "source_hit_end",
    "source_hit_orientation",
    "hit_records",
    "nearest_upstream_record",
    "nearest_upstream_gap_bases",
    "nearest_upstream_overlap_bases",
    "nearest_downstream_record",
    "nearest_downstream_gap_bases",
    "nearest_downstream_overlap_bases",
    "mixed_context_class",
]
DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_STITCH_CANDIDATE_FIELDS = [
    "label",
    "candidate_id",
    "transcript",
    "source_record",
    "source_orientation",
    "source_length",
    "upstream_record",
    "upstream_orientation",
    "upstream_gap_bases",
    "upstream_overlap_bases",
    "upstream_length",
    "upstream_source_sequence_overlap_bases",
    "downstream_record",
    "downstream_orientation",
    "downstream_gap_bases",
    "downstream_overlap_bases",
    "downstream_length",
    "source_downstream_sequence_overlap_bases",
    "mixed_context_class",
    "stitch_action",
    "candidate_status",
]
DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_STITCH_APPLIED_FIELDS = [
    "label",
    "candidate_id",
    "transcript",
    "source_record",
    "upstream_record",
    "downstream_record",
    "upstream_source_sequence_overlap_bases",
    "source_downstream_sequence_overlap_bases",
    "candidate_status",
    "stitch_action",
    "status",
    "replay_record",
    "stitched_records",
    "stitched_bases",
]
DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_GAP_EVIDENCE_FIELDS = [
    "label",
    "candidate_id",
    "transcript",
    "gap_side",
    "left_record",
    "right_record",
    "gap_bases",
    "k",
    "left_record_kmers",
    "right_record_kmers",
    "single_read_link_support",
    "read_pair_link_support",
    "gap_bridge_evidence_class",
    "terminal_left_kmer",
    "terminal_right_kmer",
    "terminal_single_read_link_support",
    "terminal_read_pair_link_support",
    "terminal_gap_bridge_evidence_class",
]
DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_GAP_BRIDGE_APPLIED_FIELDS = [
    "label",
    "candidate_id",
    "transcript",
    "gap_side",
    "left_record",
    "right_record",
    "gap_bases",
    "terminal_left_kmer",
    "terminal_right_kmer",
    "selected_bridge_insert_bases",
    "selected_bridge_insert_sequence",
    "selected_bridge_support",
    "selected_read_names",
    "distinct_bridge_inserts",
    "selected_bridge_insert_gap_delta",
    "selected_bridge_insert_gap_fraction",
    "selected_bridge_mate_any_terminal_support",
    "selected_bridge_mate_left_terminal_support",
    "selected_bridge_mate_right_terminal_support",
    "selected_bridge_mate_both_terminal_support",
    "terminal_pair_any_support",
    "terminal_pair_same_read_support",
    "terminal_pair_split_mate_support",
    "terminal_pair_left_read1_right_read2_support",
    "terminal_pair_left_read2_right_read1_support",
    "terminal_pair_same_read_insert_bases",
    "selected_bridge_source",
    "selected_bridge_local_path_steps",
    "selected_bridge_local_path_min_edge_support",
    "selected_bridge_local_path_sequence",
    "selected_bridge_local_path_candidate_count",
    "selected_bridge_local_path_accepted_count",
    "selected_bridge_local_path_shorter_count",
    "selected_bridge_local_path_overrun_count",
    "selected_bridge_local_path_best_shorter_insert_bases",
    "selected_bridge_local_path_best_shorter_min_edge_support",
    "selected_bridge_local_path_best_overrun_insert_bases",
    "selected_bridge_local_path_best_overrun_min_edge_support",
    "selected_bridge_local_path_candidate_insert_bases",
    "selected_bridge_local_path_candidate_min_edge_supports",
    "selected_bridge_local_path_candidate_length_step_gcd",
    "selected_bridge_pair_span_library_median",
    "selected_bridge_pair_span_library_p10",
    "selected_bridge_pair_span_library_p90",
    "selected_bridge_local_path_candidate_pair_span_supports",
    "selected_bridge_local_path_candidate_pair_span_medians",
    "selected_bridge_local_path_candidate_pair_span_in_library_supports",
    "selected_bridge_local_path_best_pair_span_insert_bases",
    "selected_bridge_local_path_best_pair_span_support",
    "selected_bridge_local_path_best_pair_span_gap_delta",
    "selected_bridge_local_path_best_pair_span_gap_fraction",
    "selected_bridge_local_path_gap_closest_insert_bases",
    "selected_bridge_local_path_gap_closest_gap_delta",
    "selected_bridge_local_path_gap_closest_min_edge_support",
    "selected_bridge_local_path_gap_closest_pair_span_support",
    "selected_bridge_local_path_gap_closest_pair_span_median",
    "selected_bridge_local_path_gap_closest_pair_span_in_library_support",
    "selected_bridge_local_path_repeat_copy_conflict_class",
    "selected_bridge_local_path_repeat_copy_step_delta",
    "selected_bridge_local_path_repeat_copy_pair_span_support_margin",
    "selected_bridge_exact_source_count",
    "selected_bridge_exact_source_near_gap_count",
    "selected_bridge_exact_source_best_type",
    "selected_bridge_exact_source_best_name",
    "selected_bridge_exact_source_best_insert_bases",
    "selected_bridge_exact_source_best_gap_delta",
    "selected_bridge_exact_source_near_gap_insert_bases",
    "selected_bridge_exact_source_near_gap_names",
    "selected_bridge_fuzzy_source_max_flank_mismatches",
    "selected_bridge_fuzzy_source_count",
    "selected_bridge_fuzzy_source_near_gap_count",
    "selected_bridge_fuzzy_source_best_type",
    "selected_bridge_fuzzy_source_best_name",
    "selected_bridge_fuzzy_source_best_insert_bases",
    "selected_bridge_fuzzy_source_best_gap_delta",
    "selected_bridge_fuzzy_source_best_flank_mismatches",
    "selected_bridge_fuzzy_source_near_gap_insert_bases",
    "selected_bridge_fuzzy_source_near_gap_names",
    "selected_bridge_fuzzy_source_near_gap_flank_mismatches",
    "status",
    "replay_record",
    "stitched_bases",
]
DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_GAP_BRIDGE_PRIORITY_FIELDS = [
    "rank",
    "label",
    "candidate_id",
    "transcript",
    "gap_side",
    "left_record",
    "right_record",
    "gap_bases",
    "selected_bridge_insert_bases",
    "selected_bridge_insert_gap_delta",
    "selected_bridge_insert_gap_fraction",
    "selected_bridge_support",
    "distinct_bridge_inserts",
    "selected_bridge_mate_any_terminal_support",
    "selected_bridge_mate_left_terminal_support",
    "selected_bridge_mate_right_terminal_support",
    "selected_bridge_mate_both_terminal_support",
    "status",
    "priority_class",
    "next_action_hint",
    "priority_score",
]
FULL_KMER_INTERNAL_REPEAT_COPY_WORKLIST_FIELDS = [
    "rank",
    "label",
    "candidate_id",
    "transcript",
    "gap_side",
    "left_record",
    "right_record",
    "gap_bases",
    "repeat_copy_conflict_class",
    "repeat_copy_step_delta",
    "repeat_copy_pair_span_support_margin",
    "candidate_insert_bases",
    "candidate_pair_span_in_library_supports",
    "gap_closest_insert_bases",
    "gap_closest_gap_delta",
    "gap_closest_pair_span_in_library_support",
    "best_pair_span_insert_bases",
    "best_pair_span_gap_delta",
    "best_pair_span_support",
    "exact_source_near_gap_count",
    "status",
    "recommended_action",
    "priority_score",
]
FULL_KMER_INTERNAL_GAP_CLOSEST_PROBE_ARTIFACT_FIELDS = [
    "label",
    "candidate_id",
    "transcript",
    "replay_record",
    "record_delta_class",
    "artifact_class",
    "record_status",
    "record_length",
    "best_truth_kmer_transcript",
    "best_truth_kmer_coverage",
    "truth_kmer_precision",
    "uncontained_truth_kmer_supported",
    "gap_bases",
    "selected_bridge_insert_bases",
    "selected_bridge_insert_gap_delta",
    "selected_bridge_local_path_gap_closest_pair_span_in_library_support",
    "selected_bridge_local_path_best_pair_span_insert_bases",
    "selected_bridge_local_path_repeat_copy_conflict_class",
    "selected_bridge_local_path_repeat_copy_step_delta",
    "selected_bridge_local_path_repeat_copy_pair_span_support_margin",
    "selected_bridge_exact_source_near_gap_count",
    "selected_bridge_fuzzy_source_near_gap_count",
    "recommended_action",
]
FULL_KMER_INTERNAL_GAP_CLOSEST_SAFE_PROBE_FILTER_FIELDS = [
    "label",
    "replay_record",
    "candidate_id",
    "transcript",
    "filter_status",
    "artifact_class",
    "recommended_action",
]
FULL_KMER_INTERNAL_GAP_CLOSEST_SAFE_PROBE_SUMMARY_FIELDS = [
    "label",
    "raw_applied_records",
    "artifact_records",
    "blocked_records",
    "kept_probe_records",
    "blocked_actions",
    "kept_actions",
    "safe_gate_status",
    "safe_gate_reasons",
]
FULL_KMER_INTERNAL_GAP_CLOSEST_BLOCKED_EVIDENCE_FIELDS = [
    "rank",
    "label",
    "candidate_id",
    "transcript",
    "replay_record",
    "gap_bases",
    "gap_closest_insert_bases",
    "gap_delta",
    "best_pair_span_insert_bases",
    "repeat_copy_conflict_class",
    "repeat_copy_step_delta",
    "pair_span_support_margin",
    "gap_closest_in_library_support",
    "exact_near_gap_count",
    "fuzzy_near_gap_count",
    "artifact_class",
    "recommended_evidence",
    "priority_score",
]
FULL_KMER_INTERNAL_GAP_CLOSEST_PAIR_SPAN_OVERRIDE_FIELDS = [
    "label",
    "candidate_id",
    "transcript",
    "replay_record",
    "gap_bases",
    "candidate_insert_bases",
    "candidate_pair_span_in_library_supports",
    "candidate_pair_span_medians",
    "library_median",
    "gap_closest_insert_bases",
    "gap_closest_support",
    "gap_closest_median",
    "gap_closest_median_distance",
    "best_pair_span_insert_bases",
    "best_pair_span_support",
    "best_pair_span_median",
    "best_pair_span_median_distance",
    "support_deficit_to_tie",
    "support_deficit_to_win",
    "override_status",
]
DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_GAP_BRIDGE_PLAN_FIELDS = [
    "label",
    "candidate_id",
    "transcripts",
    "source_record",
    "terminal_side",
    "interval_coverage",
    "partial_completion_action",
    "bridge_source",
    "largest_gap_bases",
]
DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_GAP_BRIDGE_REJECT_FIELDS = [
    "label",
    "candidate_id",
    "transcripts",
    "source_record",
    "terminal_side",
    "interval_coverage",
    "bridge_source",
    "largest_gap_bases",
    "reject_reason",
]
CANDIDATE_RESIDUAL_READ_OVERHANG_ASSEMBLY_GATE_FIELDS = [
    "label",
    "gate_status",
    "reasons",
    "full_plus_delta",
    "partial_or_full_delta",
    "mean_coverage_delta",
    "uncontained_delta",
    "chimeric_rate_delta",
    "records_delta",
]
CANDIDATE_REJECT_SUMMARY_FIELDS = [
    "label",
    "source",
    "destination",
    "reject_candidate_ids",
    "input_rows",
    "output_rows",
    "rejected_rows",
]


@dataclass(frozen=True)
class Case:
    label: str
    component_fasta: Path
    reads_dir: Path
    truth_fasta: Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case",
        action="append",
        default=[],
        metavar="LABEL=COMPONENT_FASTA:READ_DIR:TRUTH_FASTA",
        help="panel case; repeat for multiple cases",
    )
    parser.add_argument("--terminal-targets", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--cycle-label", default="Cycle684")
    parser.add_argument("--probe-selection-preset", default="near-full-gap75")
    parser.add_argument("--materialization-preset", default="near-full-gap75-selected")
    parser.add_argument("--baseline-table", type=Path)
    parser.add_argument("--baseline-cycle")
    parser.add_argument("--previous-table", type=Path)
    parser.add_argument("--previous-cycle")
    parser.add_argument(
        "--previous-outdir",
        type=Path,
        help="optional prior runner output directory for transcript-level delta summaries",
    )
    parser.add_argument(
        "--candidate-impact-baseline-outdir",
        type=Path,
        help=(
            "optional output directory to use as the baseline for "
            "candidate_delta_summary.tsv; defaults to --previous-outdir"
        ),
    )
    parser.add_argument(
        "--expected-input-manifest",
        type=Path,
        help="optional input_manifest.tsv to require before running the replay",
    )
    parser.add_argument(
        "--reject-candidate-delta-table",
        type=Path,
        help=(
            "optional candidate_delta_summary.tsv whose matching candidate_id "
            "rows should be removed from each walk_selected.tsv before "
            "materialization"
        ),
    )
    parser.add_argument(
        "--reject-candidate-effect-class",
        action="append",
        default=[],
        help=(
            "effect_class to reject from --reject-candidate-delta-table; "
            "defaults to no_measured_effect when a reject table is provided"
        ),
    )
    parser.add_argument("--eval-k", type=int, default=25)
    parser.add_argument(
        "--terminal-kmer-support-k",
        action="append",
        default=[],
        type=int,
        help=(
            "k to use for candidate_residual_terminal_kmer_support.tsv; "
            "repeat to audit multiple lower-k contexts, defaults to --eval-k"
        ),
    )
    parser.add_argument("--terminal-mate-support-k", type=int, default=15)
    parser.add_argument("--terminal-mate-anchor-bases", type=int, default=50)
    parser.add_argument("--terminal-mate-truth-window-bases", type=int, default=150)
    parser.add_argument(
        "--run-candidate-residual-next-stage-plan",
        action="store_true",
        help=(
            "after writing candidate_residual_next_stage_plan.tsv, execute each "
            "planned residual next-stage command and summarize its outputs"
        ),
    )
    parser.add_argument(
        "--run-candidate-residual-read-overhang-replay",
        action="store_true",
        help="run gated residual read-overhang replay from component recovery plan rows",
    )
    parser.add_argument(
        "--candidate-residual-read-overhang-as-assembly",
        action="store_true",
        help="use the read-overhang replay FASTA/eval as the current assembly result",
    )
    parser.add_argument(
        "--candidate-residual-read-overhang-require-as-assembly-gate",
        action="store_true",
        help="fail before promotion when the read-overhang as-assembly gate fails",
    )
    parser.add_argument(
        "--candidate-residual-read-overhang-require-nonempty-plan",
        action="store_true",
        help="fail before read-overhang replay when the recovery plan has no rows",
    )
    parser.add_argument(
        "--candidate-residual-read-overhang-as-assembly-min-full-plus-delta",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--candidate-residual-read-overhang-as-assembly-min-partial-or-full-delta",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--candidate-residual-read-overhang-as-assembly-min-mean-coverage-delta",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--candidate-residual-read-overhang-as-assembly-max-uncontained-increase",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--candidate-residual-read-overhang-as-assembly-max-chimeric-rate-increase",
        type=float,
        default=0.0,
    )
    parser.add_argument("--candidate-residual-read-overhang-min-anchor-bases", type=int, default=10)
    parser.add_argument("--candidate-residual-read-overhang-min-added-bases", type=int, default=20)
    parser.add_argument("--candidate-residual-read-overhang-min-support", type=int, default=1)
    parser.add_argument("--candidate-residual-read-overhang-max-added-bases", type=int, default=120)
    parser.add_argument("--candidate-residual-read-overhang-mate-source-k", type=int, default=21)
    parser.add_argument(
        "--candidate-residual-read-overhang-require-mate-source-kmer-support",
        action="store_true",
    )
    parser.add_argument(
        "--candidate-residual-read-overhang-require-unique-overhang",
        action="store_true",
    )
    parser.add_argument(
        "--candidate-residual-read-overhang-min-support-margin",
        type=int,
        default=1,
    )
    parser.add_argument(
        "--run-direct-terminal-partial-read-overhang-replay",
        action="store_true",
        help="run direct read-overhang replay for high-coverage terminal partials",
    )
    parser.add_argument(
        "--direct-terminal-partial-read-overhang-as-assembly",
        action="store_true",
        help="use direct terminal-partial read-overhang replay as current assembly",
    )
    parser.add_argument(
        "--direct-terminal-partial-read-overhang-require-as-assembly-gate",
        action="store_true",
        help="fail before direct terminal-partial promotion when the gate fails",
    )
    parser.add_argument(
        "--direct-terminal-partial-read-overhang-require-all-case-gates",
        action="store_true",
        help="require every per-case direct terminal-partial gate row to pass",
    )
    parser.add_argument(
        "--direct-terminal-partial-read-overhang-filter-non-improving-transcripts",
        action="store_true",
        help="drop direct overhang replay records whose target transcript does not improve",
    )
    parser.add_argument(
        "--direct-terminal-partial-read-overhang-filter-mode",
        choices=["any-effect", "full-plus"],
        default="any-effect",
        help="transcript-effect threshold for direct overhang replay filtering",
    )
    parser.add_argument(
        "--direct-terminal-partial-read-overhang-filter-coverage-gain-max-post-gap",
        type=int,
        default=None,
        help=(
            "when using the full-plus direct filter, also keep coverage-gain "
            "rows whose target transcripts have no post-replay largest gap "
            "above this many bases"
        ),
    )
    parser.add_argument(
        "--direct-terminal-partial-near-full-gap-worklist-max-gap",
        type=int,
        default=180,
        help=(
            "maximum post-direct largest gap to report in "
            "direct_terminal_partial_near_full_gap_worklist.tsv"
        ),
    )
    parser.add_argument(
        "--run-direct-terminal-partial-gap-bridge-replay",
        action="store_true",
        help="run a second direct read-overhang replay from near-full gap worklist rows",
    )
    parser.add_argument(
        "--direct-terminal-partial-post-bridge-near-full-min-coverage",
        type=float,
        default=0.6,
        help="minimum coverage for post-bridge near-full residual worklist rows",
    )
    parser.add_argument(
        "--direct-terminal-partial-post-bridge-near-full-max-gap",
        type=int,
        default=None,
        help=(
            "maximum post-bridge largest gap to report for the final side-gap "
            "bridge stage; defaults to --direct-terminal-partial-near-full-gap-worklist-max-gap"
        ),
    )
    parser.add_argument(
        "--run-direct-terminal-partial-post-bridge-gap-bridge-replay",
        action="store_true",
        help=(
            "run an additional read-overhang replay for left/right rows from "
            "direct_terminal_partial_post_bridge_near_full_worklist.tsv"
        ),
    )
    parser.add_argument(
        "--direct-terminal-partial-post-bridge-gap-bridge-require-as-assembly-gate",
        action="store_true",
        help=(
            "fail before promoting the post-bridge gap-bridge replay when its "
            "as-assembly gate fails; by default failed post-bridge replay is "
            "kept as diagnostics and not promoted"
        ),
    )
    parser.add_argument(
        "--direct-terminal-partial-post-bridge-gap-bridge-allow-terminal-kmer-extend-sources",
        action="store_true",
        help=(
            "allow the post-bridge gap-bridge replay to use terminal_kmer_extend "
            "records as source records; disabled by default because this stage "
            "otherwise chains synthetic terminal extensions"
        ),
    )
    parser.add_argument(
        "--direct-terminal-partial-post-bridge-gap-bridge-min-nested-overhang-family-support",
        type=int,
        default=1,
        help=(
            "minimum selected support for post-bridge nested-overhang-family "
            "relaxation; this stage remains protected by the post-bridge gate"
        ),
    )
    parser.add_argument(
        "--run-direct-terminal-partial-post-bridge-mixed-stitch-replay",
        action="store_true",
        help=(
            "materialize sequence-overlap mixed sibling stitch candidates after "
            "the post-bridge stage and evaluate them behind the as-assembly gate"
        ),
    )
    parser.add_argument(
        "--direct-terminal-partial-post-bridge-mixed-stitch-require-as-assembly-gate",
        action="store_true",
        help=(
            "fail before promoting the mixed-stitch replay when its gate fails; "
            "by default failed mixed stitches remain diagnostic-only"
        ),
    )
    parser.add_argument(
        "--direct-terminal-partial-post-bridge-mixed-gap-evidence-k",
        type=int,
        default=21,
        help="k-mer size for read/pair support around mixed residual gap candidates",
    )
    parser.add_argument(
        "--run-direct-terminal-partial-post-bridge-mixed-gap-bridge-replay",
        action="store_true",
        help=(
            "materialize terminal-supported mixed residual gaps using bridge "
            "insert sequence observed on single reads"
        ),
    )
    parser.add_argument(
        "--direct-terminal-partial-post-bridge-mixed-gap-bridge-require-as-assembly-gate",
        action="store_true",
        help=(
            "fail before promoting the mixed-gap bridge replay when its gate "
            "fails; by default failed replay remains diagnostic-only"
        ),
    )
    parser.add_argument(
        "--direct-terminal-partial-post-bridge-mixed-gap-bridge-min-insert-gap-fraction",
        type=float,
        default=0.0,
        help=(
            "skip a terminal read-spanning mixed-gap bridge when the selected "
            "read insert is shorter than this fraction of the residual gap "
            "reported by the diagnostic row; 0 disables the pre-eval guard"
        ),
    )
    parser.add_argument(
        "--run-full-kmer-internal-interval-stitch-replay",
        action="store_true",
        help=(
            "materialize full-kmer partial internal-interval stitch candidates "
            "when adjacent hit records have direct sequence overlap"
        ),
    )
    parser.add_argument(
        "--full-kmer-internal-interval-stitch-as-assembly",
        action="store_true",
        help=(
            "promote the full-kmer internal-interval stitch replay when its "
            "gate passes and improves recall or coverage"
        ),
    )
    parser.add_argument(
        "--full-kmer-internal-interval-stitch-require-as-assembly-gate",
        action="store_true",
        help=(
            "fail before promoting the full-kmer internal-interval stitch replay "
            "when its as-assembly gate fails"
        ),
    )
    parser.add_argument(
        "--full-kmer-internal-interval-stitch-min-overlap",
        type=int,
        default=8,
        help=(
            "minimum direct suffix-prefix overlap required to apply a full-kmer "
            "internal-interval stitch"
        ),
    )
    parser.add_argument(
        "--run-full-kmer-internal-interval-gap-bridge-replay",
        action="store_true",
        help=(
            "materialize full-kmer internal-interval gaps when a single read "
            "spans both oriented terminal flank k-mers"
        ),
    )
    parser.add_argument(
        "--full-kmer-internal-interval-gap-bridge-as-assembly",
        action="store_true",
        help=(
            "promote the full-kmer internal-interval gap bridge replay when "
            "its gate passes and improves recall or coverage"
        ),
    )
    parser.add_argument(
        "--full-kmer-internal-interval-gap-bridge-require-as-assembly-gate",
        action="store_true",
        help=(
            "fail before promoting the full-kmer internal-interval gap bridge "
            "replay when its as-assembly gate fails"
        ),
    )
    parser.add_argument(
        "--full-kmer-internal-interval-gap-bridge-min-insert-gap-fraction",
        type=float,
        default=0.75,
        help=(
            "skip an internal read-spanning gap bridge when the selected read "
            "insert is shorter than this fraction of the transcript interval gap"
        ),
    )
    parser.add_argument(
        "--full-kmer-internal-interval-gap-bridge-use-local-path",
        action="store_true",
        help=(
            "try a pair-linked local de Bruijn path between the two terminal "
            "flank k-mers before rejecting a short single-read insert"
        ),
    )
    parser.add_argument(
        "--direct-terminal-partial-read-overhang-min-interval-coverage",
        type=float,
        default=0.8,
    )
    parser.add_argument(
        "--direct-terminal-partial-read-overhang-allow-terminal-kmer-extend-sources",
        action="store_true",
        help="allow direct terminal-partial plans to use terminal_kmer_extend records",
    )
    parser.add_argument(
        "--direct-terminal-partial-read-overhang-allow-nested-overhang-family",
        action="store_true",
        help=(
            "allow direct terminal-partial read-overhang replay when all competing "
            "overhangs are suffixes of the selected overhang"
        ),
    )
    parser.add_argument(
        "--direct-terminal-partial-read-overhang-min-nested-overhang-family-support",
        type=int,
        default=1,
        help="minimum selected support for direct nested-overhang-family relaxation",
    )
    parser.add_argument(
        "--direct-terminal-partial-read-overhang-nested-overhang-family-max-mismatches",
        type=int,
        default=0,
        help="maximum suffix-aligned mismatches for direct nested-overhang-family relaxation",
    )
    parser.add_argument(
        "--direct-terminal-partial-read-overhang-nested-overhang-family-top-support-only",
        action="store_true",
        help="only require top-support direct overhangs to match the nested family",
    )
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    cases = [parse_case(spec) for spec in args.case]
    if not cases:
        raise SystemExit("at least one --case is required")
    if not args.dry_run:
        validate_inputs(args.terminal_targets, cases)

    args.outdir.mkdir(parents=True, exist_ok=True)
    if not args.dry_run:
        input_rows = input_manifest_rows(cases)
        write_input_manifest(args.outdir / "input_manifest.tsv", input_rows)
        if args.expected_input_manifest:
            validate_expected_input_manifest(args.expected_input_manifest, input_rows)
    reject_ids_by_label = candidate_reject_ids_by_label(
        args.reject_candidate_delta_table,
        args.reject_candidate_effect_class,
    )
    commands = []
    reject_summary_rows = []
    for case in cases:
        paths = case_paths(args.outdir, case)
        materialize_paths = materialize_case_paths(paths, reject_ids_by_label, case.label)
        commands.append(
            build_probe_command(
                args.terminal_targets, case, paths, args.probe_selection_preset
            )
        )
        if reject_ids_by_label.get(case.label):
            commands.append(
                [
                    "# filter-selected-candidates",
                    str(paths["walk_selected"]),
                    str(materialize_paths["walk_selected"]),
                ]
            )
        commands.extend(
            [
                build_materialize_command(
                    case, materialize_paths, args.materialization_preset
                ),
                build_eval_command(case, paths, args.eval_k),
            ]
        )

    if args.dry_run:
        write_commands(args.outdir / "commands.sh", commands)
        return 0

    for case in cases:
        paths = case_paths(args.outdir, case)
        materialize_paths = materialize_case_paths(paths, reject_ids_by_label, case.label)
        command = build_probe_command(
            args.terminal_targets, case, paths, args.probe_selection_preset
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)
        reject_ids = reject_ids_by_label.get(case.label, set())
        if reject_ids:
            reject_summary_rows.append(
                filter_selected_candidates(
                    case.label,
                    paths["walk_selected"],
                    materialize_paths["walk_selected"],
                    reject_ids,
                )
            )
        command = build_materialize_command(
            case, materialize_paths, args.materialization_preset
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)
        command = build_eval_command(case, paths, args.eval_k)
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)

    if reject_summary_rows:
        write_tsv(
            args.outdir / "candidate_reject_summary.tsv",
            reject_summary_rows,
            CANDIDATE_REJECT_SUMMARY_FIELDS,
        )
    write_case_summary(args.outdir, cases)
    if args.previous_outdir:
        write_transcript_delta_summary(
            args.outdir / "transcript_delta_summary.tsv",
            cases,
            previous_outdir=args.previous_outdir,
            current_outdir=args.outdir,
        )
    candidate_impact_baseline = (
        args.candidate_impact_baseline_outdir or args.previous_outdir
    )
    if candidate_impact_baseline:
        write_candidate_delta_summary(
            args.outdir / "candidate_delta_summary.tsv",
            cases,
            baseline_outdir=candidate_impact_baseline,
            current_outdir=args.outdir,
        )
        write_candidate_effect_summary(
            args.outdir / "candidate_effect_summary.tsv",
            args.outdir / "candidate_delta_summary.tsv",
        )
        write_candidate_residual_summary(
            args.outdir / "candidate_residual_summary.tsv",
            args.outdir / "candidate_delta_summary.tsv",
        )
        write_candidate_residual_neighborhood_summary(
            args.outdir / "candidate_residual_neighborhood_summary.tsv",
            args.outdir / "candidate_residual_summary.tsv",
            cases,
            current_outdir=args.outdir,
        )
        write_candidate_residual_terminal_kmer_support_summary(
            args.outdir / "candidate_residual_terminal_kmer_support.tsv",
            args.outdir / "candidate_residual_summary.tsv",
            cases,
            current_outdir=args.outdir,
            ks=terminal_kmer_support_ks(args),
        )
        write_candidate_residual_terminal_mate_support_summary(
            args.outdir / "candidate_residual_terminal_mate_support.tsv",
            args.outdir / "candidate_residual_summary.tsv",
            cases,
            current_outdir=args.outdir,
            mate_k=args.terminal_mate_support_k,
            anchor_bases=args.terminal_mate_anchor_bases,
            truth_window_bases=args.terminal_mate_truth_window_bases,
        )
        write_candidate_residual_missing_window_assembly_summary(
            args.outdir / "candidate_residual_missing_window_assembly.tsv",
            args.outdir / "candidate_residual_summary.tsv",
            cases,
            current_outdir=args.outdir,
        )
        write_candidate_residual_recovery_decision_summary(
            args.outdir / "candidate_residual_recovery_decision.tsv",
            args.outdir / "candidate_residual_summary.tsv",
            args.outdir / "candidate_residual_terminal_kmer_support.tsv",
            args.outdir / "candidate_residual_terminal_mate_support.tsv",
            args.outdir / "candidate_residual_missing_window_assembly.tsv",
        )
        write_candidate_residual_component_recovery_plan(
            args.outdir / "candidate_residual_component_recovery_plan.tsv",
            args.outdir / "candidate_residual_summary.tsv",
            args.outdir / "candidate_residual_recovery_decision.tsv",
            cases,
        )
        write_candidate_residual_next_stage_plan(
            args.outdir / "candidate_residual_next_stage_plan.tsv",
            args.outdir / "candidate_residual_summary.tsv",
            cases,
            args.outdir,
        )
        if args.run_candidate_residual_next_stage_plan:
            run_candidate_residual_next_stage_plan(
                args.outdir / "candidate_residual_next_stage_plan.tsv",
                args.outdir / "candidate_residual_next_stage_run_summary.tsv",
            )
        if args.run_candidate_residual_read_overhang_replay:
            plan_input_rows = write_candidate_residual_read_overhang_plan_input_summary(
                args.outdir / "candidate_residual_read_overhang_plan_input_summary.tsv",
                args.outdir / "candidate_delta_summary.tsv",
                args.outdir / "candidate_residual_summary.tsv",
                args.outdir / "candidate_residual_component_recovery_plan.tsv",
                cases,
            )
            if (
                args.candidate_residual_read_overhang_require_nonempty_plan
                and int(plan_input_rows[-1]["component_recovery_plan_rows"]) == 0
            ):
                raise SystemExit(
                    "candidate residual read-overhang plan is empty; check "
                    "candidate-impact baseline and residual filters"
                )
            run_candidate_residual_read_overhang_replay(
                args.outdir / "candidate_residual_component_recovery_plan.tsv",
                cases,
                args.outdir,
                args.eval_k,
                args,
            )
            write_candidate_residual_read_overhang_summary(
                args.outdir / "candidate_residual_read_overhang_summary.tsv",
                cases,
                args.outdir,
            )
            gate_rows = write_candidate_residual_read_overhang_as_assembly_gate(
                args.outdir
                / "candidate_residual_read_overhang_as_assembly_gate.tsv",
                cases,
                args.outdir,
                args,
            )
            if (
                args.candidate_residual_read_overhang_require_as_assembly_gate
                and gate_rows[-1]["gate_status"] != "pass"
            ):
                raise SystemExit(
                    "candidate residual read-overhang as-assembly gate failed: "
                    + gate_rows[-1]["reasons"]
                )
            if args.candidate_residual_read_overhang_as_assembly:
                promote_candidate_residual_read_overhang_replay(cases, args.outdir)
                write_case_summary(args.outdir, cases)
        if args.run_direct_terminal_partial_read_overhang_replay:
            write_direct_terminal_partial_read_overhang_plans(cases, args.outdir, args)
            run_direct_terminal_partial_read_overhang_replay(
                cases,
                args.outdir,
                args.eval_k,
                args,
            )
            if args.direct_terminal_partial_read_overhang_filter_non_improving_transcripts:
                filter_direct_terminal_partial_read_overhang_replay(
                    cases,
                    args.outdir,
                    args.eval_k,
                    args.direct_terminal_partial_read_overhang_filter_mode,
                    args.direct_terminal_partial_read_overhang_filter_coverage_gain_max_post_gap,
                )
            write_direct_terminal_partial_read_overhang_summary(
                args.outdir / "direct_terminal_partial_read_overhang_summary.tsv",
                cases,
                args.outdir,
            )
            write_direct_terminal_partial_near_full_gap_worklist(
                args.outdir / "direct_terminal_partial_near_full_gap_worklist.tsv",
                cases,
                args.outdir,
                args.direct_terminal_partial_near_full_gap_worklist_max_gap,
            )
            gate_rows = write_direct_terminal_partial_read_overhang_as_assembly_gate(
                args.outdir
                / "direct_terminal_partial_read_overhang_as_assembly_gate.tsv",
                cases,
                args.outdir,
                args,
            )
            if (
                args.direct_terminal_partial_read_overhang_require_as_assembly_gate
                and direct_terminal_partial_read_overhang_gate_failed(gate_rows, args)
            ):
                raise SystemExit(
                    "direct terminal-partial read-overhang as-assembly gate failed: "
                    + direct_terminal_partial_read_overhang_gate_failure_reasons(
                        gate_rows, args
                    )
                )
            if (
                args.direct_terminal_partial_read_overhang_as_assembly
                and not args.run_direct_terminal_partial_gap_bridge_replay
            ):
                promote_direct_terminal_partial_read_overhang_replay(
                    cases, args.outdir
                )
                write_case_summary(args.outdir, cases)
            if args.run_direct_terminal_partial_gap_bridge_replay:
                write_direct_terminal_partial_gap_bridge_plans(cases, args.outdir)
                run_direct_terminal_partial_gap_bridge_replay(
                    cases,
                    args.outdir,
                    args.eval_k,
                    args,
                )
                bridge_gate_rows = write_direct_terminal_partial_gap_bridge_gate(
                    args.outdir / "direct_terminal_partial_gap_bridge_gate.tsv",
                    cases,
                    args.outdir,
                    args,
                )
                write_direct_terminal_partial_post_bridge_near_full_worklist(
                    args.outdir
                    / "direct_terminal_partial_post_bridge_near_full_worklist.tsv",
                    cases,
                    args.outdir,
                    post_bridge_near_full_max_gap(args),
                    args.direct_terminal_partial_post_bridge_near_full_min_coverage,
                )
                write_direct_terminal_partial_post_bridge_mixed_context(
                    args.outdir
                    / "direct_terminal_partial_post_bridge_mixed_context.tsv",
                    cases,
                    args.outdir,
                )
                write_direct_terminal_partial_post_bridge_mixed_stitch_candidates(
                    args.outdir
                    / "direct_terminal_partial_post_bridge_mixed_stitch_candidates.tsv",
                    cases,
                    args.outdir,
                )
                write_direct_terminal_partial_post_bridge_mixed_gap_evidence(
                    args.outdir
                    / "direct_terminal_partial_post_bridge_mixed_gap_evidence.tsv",
                    cases,
                    args.outdir,
                    args.direct_terminal_partial_post_bridge_mixed_gap_evidence_k,
                )
                if direct_terminal_partial_read_overhang_gate_failed(
                    bridge_gate_rows,
                    args,
                ):
                    raise SystemExit(
                        "direct terminal-partial gap-bridge gate failed: "
                        + direct_terminal_partial_read_overhang_gate_failure_reasons(
                            bridge_gate_rows,
                            args,
                        )
                    )
                if args.direct_terminal_partial_read_overhang_as_assembly:
                    promote_direct_terminal_partial_gap_bridge_replay(cases, args.outdir)
                    write_case_summary(args.outdir, cases)
                if args.run_direct_terminal_partial_post_bridge_gap_bridge_replay:
                    write_direct_terminal_partial_post_bridge_gap_bridge_plans(
                        cases,
                        args.outdir,
                        args,
                    )
                    run_direct_terminal_partial_post_bridge_gap_bridge_replay(
                        cases,
                        args.outdir,
                        args.eval_k,
                        args,
                    )
                    post_bridge_gate_rows = (
                        write_direct_terminal_partial_post_bridge_gap_bridge_gate(
                            args.outdir
                            / "direct_terminal_partial_post_bridge_gap_bridge_gate.tsv",
                            cases,
                            args.outdir,
                            args,
                        )
                    )
                    post_bridge_gate_failed = direct_terminal_partial_read_overhang_gate_failed(
                        post_bridge_gate_rows,
                        args,
                    )
                    if (
                        post_bridge_gate_failed
                        and args.direct_terminal_partial_post_bridge_gap_bridge_require_as_assembly_gate
                    ):
                        raise SystemExit(
                            "direct terminal-partial post-bridge gap-bridge gate failed: "
                            + direct_terminal_partial_read_overhang_gate_failure_reasons(
                                post_bridge_gate_rows,
                                args,
                            )
                        )
                    if (
                        args.direct_terminal_partial_read_overhang_as_assembly
                        and not post_bridge_gate_failed
                    ):
                        promote_direct_terminal_partial_post_bridge_gap_bridge_replay(
                            cases,
                            args.outdir,
                        )
                        write_case_summary(args.outdir, cases)
                if args.run_direct_terminal_partial_post_bridge_mixed_stitch_replay:
                    mixed_stitch_input = direct_terminal_partial_mixed_stitch_input_stage(
                        args
                    )
                    run_direct_terminal_partial_post_bridge_mixed_stitch_replay(
                        cases,
                        args.outdir,
                        args.eval_k,
                        mixed_stitch_input,
                    )
                    mixed_stitch_gate_rows = (
                        write_direct_terminal_partial_post_bridge_mixed_stitch_gate(
                            args.outdir
                            / "direct_terminal_partial_post_bridge_mixed_stitch_gate.tsv",
                            cases,
                            args.outdir,
                            args,
                            mixed_stitch_input,
                        )
                    )
                    mixed_stitch_gate_failed = direct_terminal_partial_read_overhang_gate_failed(
                        mixed_stitch_gate_rows,
                        args,
                    )
                    if (
                        mixed_stitch_gate_failed
                        and args.direct_terminal_partial_post_bridge_mixed_stitch_require_as_assembly_gate
                    ):
                        raise SystemExit(
                            "direct terminal-partial post-bridge mixed-stitch gate failed: "
                            + direct_terminal_partial_read_overhang_gate_failure_reasons(
                                mixed_stitch_gate_rows,
                                args,
                            )
                        )
                    if (
                        args.direct_terminal_partial_read_overhang_as_assembly
                        and direct_terminal_partial_post_bridge_mixed_stitch_promotable(
                            mixed_stitch_gate_rows,
                            args,
                        )
                    ):
                        promote_direct_terminal_partial_post_bridge_mixed_stitch_replay(
                            cases,
                            args.outdir,
                        )
                        write_case_summary(args.outdir, cases)
                if args.run_direct_terminal_partial_post_bridge_mixed_gap_bridge_replay:
                    mixed_gap_bridge_input = direct_terminal_partial_mixed_gap_bridge_input_stage(
                        args
                    )
                    run_direct_terminal_partial_post_bridge_mixed_gap_bridge_replay(
                        cases,
                        args.outdir,
                        args.eval_k,
                        mixed_gap_bridge_input,
                        args.direct_terminal_partial_post_bridge_mixed_gap_bridge_min_insert_gap_fraction,
                    )
                    mixed_gap_bridge_gate_rows = (
                        write_direct_terminal_partial_post_bridge_mixed_gap_bridge_gate(
                            args.outdir
                            / "direct_terminal_partial_post_bridge_mixed_gap_bridge_gate.tsv",
                            cases,
                            args.outdir,
                            args,
                            mixed_gap_bridge_input,
                        )
                    )
                    write_direct_terminal_partial_post_bridge_mixed_gap_bridge_priority(
                        args.outdir
                        / "direct_terminal_partial_post_bridge_mixed_gap_bridge_priority.tsv",
                        cases,
                        args.outdir,
                    )
                    mixed_gap_bridge_gate_failed = direct_terminal_partial_read_overhang_gate_failed(
                        mixed_gap_bridge_gate_rows,
                        args,
                    )
                    if (
                        mixed_gap_bridge_gate_failed
                        and args.direct_terminal_partial_post_bridge_mixed_gap_bridge_require_as_assembly_gate
                    ):
                        raise SystemExit(
                            "direct terminal-partial post-bridge mixed-gap bridge gate failed: "
                            + direct_terminal_partial_read_overhang_gate_failure_reasons(
                                mixed_gap_bridge_gate_rows,
                                args,
                            )
                        )
                    if (
                        args.direct_terminal_partial_read_overhang_as_assembly
                        and direct_terminal_partial_post_bridge_mixed_stitch_promotable(
                            mixed_gap_bridge_gate_rows,
                            args,
                        )
                    ):
                        promote_direct_terminal_partial_post_bridge_mixed_gap_bridge_replay(
                            cases,
                            args.outdir,
                        )
                        write_case_summary(args.outdir, cases)
    if args.run_full_kmer_internal_interval_stitch_replay:
        run_full_kmer_internal_interval_stitch_replay(
            cases,
            args.outdir,
            args.eval_k,
            args.full_kmer_internal_interval_stitch_min_overlap,
        )
        full_kmer_stitch_gate_rows = write_full_kmer_internal_interval_stitch_gate(
            args.outdir / "full_kmer_internal_interval_stitch_gate.tsv",
            cases,
            args.outdir,
            args,
        )
        full_kmer_stitch_gate_failed = direct_terminal_partial_read_overhang_gate_failed(
            full_kmer_stitch_gate_rows,
            args,
        )
        if (
            full_kmer_stitch_gate_failed
            and args.full_kmer_internal_interval_stitch_require_as_assembly_gate
        ):
            raise SystemExit(
                "full-kmer internal-interval stitch gate failed: "
                + direct_terminal_partial_read_overhang_gate_failure_reasons(
                    full_kmer_stitch_gate_rows,
                    args,
                )
            )
        if (
            args.full_kmer_internal_interval_stitch_as_assembly
            and direct_terminal_partial_post_bridge_mixed_stitch_promotable(
                full_kmer_stitch_gate_rows,
                args,
            )
        ):
            promote_full_kmer_internal_interval_stitch_replay(cases, args.outdir)
            write_case_summary(args.outdir, cases)
    if args.run_full_kmer_internal_interval_gap_bridge_replay:
        write_full_kmer_internal_interval_gap_bridge_evidence(
            args.outdir / "full_kmer_internal_interval_gap_bridge_evidence.tsv",
            cases,
            args.outdir,
            args.direct_terminal_partial_post_bridge_mixed_gap_evidence_k,
        )
        run_full_kmer_internal_interval_gap_bridge_replay(
            cases,
            args.outdir,
            args.eval_k,
            args.full_kmer_internal_interval_gap_bridge_min_insert_gap_fraction,
            args.full_kmer_internal_interval_gap_bridge_use_local_path,
        )
        full_kmer_gap_bridge_gate_rows = (
            write_full_kmer_internal_interval_gap_bridge_gate(
                args.outdir / "full_kmer_internal_interval_gap_bridge_gate.tsv",
                cases,
                args.outdir,
                args,
            )
        )
        full_kmer_gap_bridge_gate_failed = direct_terminal_partial_read_overhang_gate_failed(
            full_kmer_gap_bridge_gate_rows,
            args,
        )
        if (
            full_kmer_gap_bridge_gate_failed
            and args.full_kmer_internal_interval_gap_bridge_require_as_assembly_gate
        ):
            raise SystemExit(
                "full-kmer internal-interval gap bridge gate failed: "
                + direct_terminal_partial_read_overhang_gate_failure_reasons(
                    full_kmer_gap_bridge_gate_rows,
                    args,
                )
            )
        if (
            args.full_kmer_internal_interval_gap_bridge_as_assembly
            and direct_terminal_partial_post_bridge_mixed_stitch_promotable(
                full_kmer_gap_bridge_gate_rows,
                args,
            )
        ):
            promote_full_kmer_internal_interval_gap_bridge_replay(cases, args.outdir)
            write_case_summary(args.outdir, cases)
        run_full_kmer_internal_interval_gap_closest_probe(
            cases,
            args.outdir,
            args.eval_k,
            args.full_kmer_internal_interval_gap_bridge_min_insert_gap_fraction,
        )
        write_full_kmer_internal_interval_gap_closest_probe_gate(
            args.outdir / "full_kmer_internal_interval_gap_closest_probe_gate.tsv",
            cases,
            args.outdir,
            args,
        )
        write_full_kmer_internal_interval_gap_closest_probe_artifacts(
            args.outdir / "full_kmer_internal_interval_gap_closest_probe_artifacts.tsv",
            cases,
            args.outdir,
        )
        run_full_kmer_internal_interval_gap_closest_safe_probe(
            cases,
            args.outdir,
            args.eval_k,
            args.outdir
            / "full_kmer_internal_interval_gap_closest_probe_artifacts.tsv",
            args.outdir
            / "full_kmer_internal_interval_gap_closest_safe_probe_filter.tsv",
        )
        write_full_kmer_internal_interval_gap_closest_safe_probe_gate(
            args.outdir / "full_kmer_internal_interval_gap_closest_safe_probe_gate.tsv",
            cases,
            args.outdir,
            args,
        )
        write_full_kmer_internal_interval_gap_closest_safe_probe_summary(
            args.outdir / "full_kmer_internal_interval_gap_closest_safe_probe_summary.tsv",
            cases,
            args.outdir,
        )
        write_full_kmer_internal_interval_gap_closest_blocked_evidence_worklist(
            args.outdir
            / "full_kmer_internal_interval_gap_closest_blocked_evidence_worklist.tsv",
            args.outdir,
        )
        write_full_kmer_internal_interval_gap_closest_pair_span_override_audit(
            args.outdir
            / "full_kmer_internal_interval_gap_closest_pair_span_override_audit.tsv",
            cases,
            args.outdir,
        )
        write_full_kmer_internal_repeat_copy_worklist(
            args.outdir / "full_kmer_internal_repeat_copy_worklist.tsv",
            cases,
            args.outdir,
        )
    write_residual_partial_priority_worklist(
        args.outdir / "residual_partial_priority_worklist.tsv",
        cases,
        args.outdir,
    )
    write_full_kmer_partial_boundary_diagnostic(
        args.outdir / "full_kmer_partial_boundary_diagnostic.tsv",
        cases,
        args.outdir,
    )
    write_performance_comparison(
        args.outdir / "cycle_performance_comparison.tsv",
        args.cycle_label,
        cases,
        baseline_table=args.baseline_table,
        baseline_cycle=args.baseline_cycle,
        previous_table=args.previous_table,
        previous_cycle=args.previous_cycle,
    )
    cycle_path = args.outdir / f"{args.cycle_label.lower()}_performance_comparison.tsv"
    if cycle_path != args.outdir / "cycle_performance_comparison.tsv":
        cycle_path.write_text((args.outdir / "cycle_performance_comparison.tsv").read_text())
    return 0


def parse_case(spec: str) -> Case:
    if "=" not in spec:
        raise SystemExit(f"--case must be LABEL=COMPONENT_FASTA:READ_DIR:TRUTH_FASTA, got {spec!r}")
    label, rest = spec.split("=", 1)
    parts = rest.split(":")
    if not label or len(parts) != 3 or any(not part for part in parts):
        raise SystemExit(f"--case must be LABEL=COMPONENT_FASTA:READ_DIR:TRUTH_FASTA, got {spec!r}")
    return Case(label, Path(parts[0]), Path(parts[1]), Path(parts[2]))


def validate_inputs(terminal_targets: Path, cases: list[Case]) -> None:
    missing = [terminal_targets] if not terminal_targets.exists() else []
    for case in cases:
        missing.extend(
            path
            for path in [
                case.component_fasta,
                case.reads_dir / "reads_1.fq",
                case.reads_dir / "reads_2.fq",
                case.truth_fasta,
            ]
            if not path.exists()
        )
    if missing:
        raise SystemExit("missing required inputs: " + ", ".join(str(path) for path in missing))


def case_paths(outdir: Path, case: Case) -> dict[str, Path]:
    case_dir = outdir / case.label
    return {
        "dir": case_dir,
        "walk_candidates": case_dir / "walk_candidates.tsv",
        "walk_selected": case_dir / "walk_selected.tsv",
        "walk_selected_filtered": case_dir / "walk_selected.filtered.tsv",
        "walk_summary": case_dir / "walk_summary.tsv",
        "walk_extensions": case_dir / "walk_extensions.fa",
        "probe_union": case_dir / "mintx.probe_walk_gap75_union.fa",
        "materialized": case_dir / "mintx.materialized_walk_gap75.fa",
        "applied": case_dir / "applied.tsv",
        "applied_selected": case_dir / "applied_selected.tsv",
        "materialize_summary": case_dir / "materialize_summary.tsv",
        "eval": case_dir / "eval.tsv",
        "per_record": case_dir / "per_record.tsv",
        "per_transcript": case_dir / "per_transcript.tsv",
        "residual_read_overhang_plan": case_dir / "residual_read_overhang_plan.tsv",
        "residual_read_overhang": case_dir / "mintx.residual_read_overhang.fa",
        "residual_read_overhang_applied": case_dir / "residual_read_overhang_applied.tsv",
        "residual_read_overhang_summary": case_dir / "residual_read_overhang_summary.tsv",
        "residual_read_overhang_eval": case_dir / "residual_read_overhang_eval.tsv",
        "residual_read_overhang_per_record": case_dir
        / "residual_read_overhang_per_record.tsv",
        "residual_read_overhang_per_transcript": case_dir
        / "residual_read_overhang_per_transcript.tsv",
        "direct_terminal_partial_read_overhang_plan": case_dir
        / "direct_terminal_partial_read_overhang_plan.tsv",
        "direct_terminal_partial_read_overhang": case_dir
        / "mintx.direct_terminal_partial_read_overhang.fa",
        "direct_terminal_partial_read_overhang_applied": case_dir
        / "direct_terminal_partial_read_overhang_applied.tsv",
        "direct_terminal_partial_read_overhang_summary": case_dir
        / "direct_terminal_partial_read_overhang_summary.tsv",
        "direct_terminal_partial_read_overhang_audit": case_dir
        / "direct_terminal_partial_read_overhang_audit.tsv",
        "direct_terminal_partial_read_overhang_eval": case_dir
        / "direct_terminal_partial_read_overhang_eval.tsv",
        "direct_terminal_partial_read_overhang_per_record": case_dir
        / "direct_terminal_partial_read_overhang_per_record.tsv",
        "direct_terminal_partial_read_overhang_per_transcript": case_dir
        / "direct_terminal_partial_read_overhang_per_transcript.tsv",
        "direct_terminal_partial_gap_bridge_plan": case_dir
        / "direct_terminal_partial_gap_bridge_plan.tsv",
        "direct_terminal_partial_gap_bridge": case_dir
        / "mintx.direct_terminal_partial_gap_bridge.fa",
        "direct_terminal_partial_gap_bridge_applied": case_dir
        / "direct_terminal_partial_gap_bridge_applied.tsv",
        "direct_terminal_partial_gap_bridge_summary": case_dir
        / "direct_terminal_partial_gap_bridge_summary.tsv",
        "direct_terminal_partial_gap_bridge_audit": case_dir
        / "direct_terminal_partial_gap_bridge_audit.tsv",
        "direct_terminal_partial_gap_bridge_eval": case_dir
        / "direct_terminal_partial_gap_bridge_eval.tsv",
        "direct_terminal_partial_gap_bridge_per_record": case_dir
        / "direct_terminal_partial_gap_bridge_per_record.tsv",
        "direct_terminal_partial_gap_bridge_per_transcript": case_dir
        / "direct_terminal_partial_gap_bridge_per_transcript.tsv",
        "direct_terminal_partial_post_bridge_gap_bridge_plan": case_dir
        / "direct_terminal_partial_post_bridge_gap_bridge_plan.tsv",
        "direct_terminal_partial_post_bridge_gap_bridge_reject": case_dir
        / "direct_terminal_partial_post_bridge_gap_bridge_reject.tsv",
        "direct_terminal_partial_post_bridge_gap_bridge": case_dir
        / "mintx.direct_terminal_partial_post_bridge_gap_bridge.fa",
        "direct_terminal_partial_post_bridge_gap_bridge_applied": case_dir
        / "direct_terminal_partial_post_bridge_gap_bridge_applied.tsv",
        "direct_terminal_partial_post_bridge_gap_bridge_summary": case_dir
        / "direct_terminal_partial_post_bridge_gap_bridge_summary.tsv",
        "direct_terminal_partial_post_bridge_gap_bridge_audit": case_dir
        / "direct_terminal_partial_post_bridge_gap_bridge_audit.tsv",
        "direct_terminal_partial_post_bridge_gap_bridge_eval": case_dir
        / "direct_terminal_partial_post_bridge_gap_bridge_eval.tsv",
        "direct_terminal_partial_post_bridge_gap_bridge_per_record": case_dir
        / "direct_terminal_partial_post_bridge_gap_bridge_per_record.tsv",
        "direct_terminal_partial_post_bridge_gap_bridge_per_transcript": case_dir
        / "direct_terminal_partial_post_bridge_gap_bridge_per_transcript.tsv",
        "direct_terminal_partial_post_bridge_mixed_stitch": case_dir
        / "mintx.direct_terminal_partial_post_bridge_mixed_stitch.fa",
        "direct_terminal_partial_post_bridge_mixed_stitch_applied": case_dir
        / "direct_terminal_partial_post_bridge_mixed_stitch_applied.tsv",
        "direct_terminal_partial_post_bridge_mixed_stitch_eval": case_dir
        / "direct_terminal_partial_post_bridge_mixed_stitch_eval.tsv",
        "direct_terminal_partial_post_bridge_mixed_stitch_per_record": case_dir
        / "direct_terminal_partial_post_bridge_mixed_stitch_per_record.tsv",
        "direct_terminal_partial_post_bridge_mixed_stitch_per_transcript": case_dir
        / "direct_terminal_partial_post_bridge_mixed_stitch_per_transcript.tsv",
        "direct_terminal_partial_post_bridge_mixed_gap_bridge": case_dir
        / "mintx.direct_terminal_partial_post_bridge_mixed_gap_bridge.fa",
        "direct_terminal_partial_post_bridge_mixed_gap_bridge_applied": case_dir
        / "direct_terminal_partial_post_bridge_mixed_gap_bridge_applied.tsv",
        "direct_terminal_partial_post_bridge_mixed_gap_bridge_eval": case_dir
        / "direct_terminal_partial_post_bridge_mixed_gap_bridge_eval.tsv",
        "direct_terminal_partial_post_bridge_mixed_gap_bridge_per_record": case_dir
        / "direct_terminal_partial_post_bridge_mixed_gap_bridge_per_record.tsv",
        "direct_terminal_partial_post_bridge_mixed_gap_bridge_per_transcript": case_dir
        / "direct_terminal_partial_post_bridge_mixed_gap_bridge_per_transcript.tsv",
        "full_kmer_internal_interval_stitch": case_dir
        / "mintx.full_kmer_internal_interval_stitch.fa",
        "full_kmer_internal_interval_stitch_applied": case_dir
        / "full_kmer_internal_interval_stitch_applied.tsv",
        "full_kmer_internal_interval_stitch_eval": case_dir
        / "full_kmer_internal_interval_stitch_eval.tsv",
        "full_kmer_internal_interval_stitch_per_record": case_dir
        / "full_kmer_internal_interval_stitch_per_record.tsv",
        "full_kmer_internal_interval_stitch_per_transcript": case_dir
        / "full_kmer_internal_interval_stitch_per_transcript.tsv",
        "full_kmer_internal_interval_gap_bridge": case_dir
        / "mintx.full_kmer_internal_interval_gap_bridge.fa",
        "full_kmer_internal_interval_gap_bridge_applied": case_dir
        / "full_kmer_internal_interval_gap_bridge_applied.tsv",
        "full_kmer_internal_interval_gap_bridge_eval": case_dir
        / "full_kmer_internal_interval_gap_bridge_eval.tsv",
        "full_kmer_internal_interval_gap_bridge_per_record": case_dir
        / "full_kmer_internal_interval_gap_bridge_per_record.tsv",
        "full_kmer_internal_interval_gap_bridge_per_transcript": case_dir
        / "full_kmer_internal_interval_gap_bridge_per_transcript.tsv",
        "full_kmer_internal_interval_gap_closest_probe": case_dir
        / "mintx.full_kmer_internal_interval_gap_closest_probe.fa",
        "full_kmer_internal_interval_gap_closest_probe_applied": case_dir
        / "full_kmer_internal_interval_gap_closest_probe_applied.tsv",
        "full_kmer_internal_interval_gap_closest_probe_eval": case_dir
        / "full_kmer_internal_interval_gap_closest_probe_eval.tsv",
        "full_kmer_internal_interval_gap_closest_probe_per_record": case_dir
        / "full_kmer_internal_interval_gap_closest_probe_per_record.tsv",
        "full_kmer_internal_interval_gap_closest_probe_per_transcript": case_dir
        / "full_kmer_internal_interval_gap_closest_probe_per_transcript.tsv",
        "full_kmer_internal_interval_gap_closest_safe_probe": case_dir
        / "mintx.full_kmer_internal_interval_gap_closest_safe_probe.fa",
        "full_kmer_internal_interval_gap_closest_safe_probe_eval": case_dir
        / "full_kmer_internal_interval_gap_closest_safe_probe_eval.tsv",
        "full_kmer_internal_interval_gap_closest_safe_probe_per_record": case_dir
        / "full_kmer_internal_interval_gap_closest_safe_probe_per_record.tsv",
        "full_kmer_internal_interval_gap_closest_safe_probe_per_transcript": case_dir
        / "full_kmer_internal_interval_gap_closest_safe_probe_per_transcript.tsv",
    }


def materialize_case_paths(
    paths: dict[str, Path],
    reject_ids_by_label: dict[str, set[str]],
    label: str,
) -> dict[str, Path]:
    if not reject_ids_by_label.get(label):
        return paths
    out = dict(paths)
    out["walk_selected"] = paths["walk_selected_filtered"]
    return out


def build_probe_command(
    terminal_targets: Path,
    case: Case,
    paths: dict[str, Path],
    selection_preset: str,
) -> list[str]:
    return [
        sys.executable,
        str(PROBE_SCRIPT),
        "--selection-preset",
        selection_preset,
        "--terminal-targets",
        str(terminal_targets),
        "--component-fasta",
        str(case.component_fasta),
        "--label",
        case.label,
        "--left",
        str(case.reads_dir / "reads_1.fq"),
        "--right",
        str(case.reads_dir / "reads_2.fq"),
        "--out",
        str(paths["walk_candidates"]),
        "--selected-out",
        str(paths["walk_selected"]),
        "--summary-out",
        str(paths["walk_summary"]),
        "--fasta-out",
        str(paths["walk_extensions"]),
        "--union-fasta-out",
        str(paths["probe_union"]),
    ]


def build_materialize_command(
    case: Case, paths: dict[str, Path], materialization_preset: str
) -> list[str]:
    return [
        sys.executable,
        str(MATERIALIZE_SCRIPT),
        "--materialization-preset",
        materialization_preset,
        "--component-fasta",
        str(case.component_fasta),
        "--terminal-extensions",
        str(paths["walk_selected"]),
        "--out",
        str(paths["materialized"]),
        "--applied-out",
        str(paths["applied"]),
        "--selected-out",
        str(paths["applied_selected"]),
        "--summary-out",
        str(paths["materialize_summary"]),
    ]


def build_eval_command(case: Case, paths: dict[str, Path], eval_k: int) -> list[str]:
    return [
        sys.executable,
        str(EVALUATE_SCRIPT),
        "--truth",
        str(case.truth_fasta),
        "--assembly",
        str(paths["materialized"]),
        "--out",
        str(paths["eval"]),
        "--per-record-out",
        str(paths["per_record"]),
        "--per-transcript-out",
        str(paths["per_transcript"]),
        "-k",
        str(eval_k),
    ]


def build_eval_for_assembly_command(
    case: Case,
    assembly: Path,
    eval_out: Path,
    per_record_out: Path,
    per_transcript_out: Path,
    eval_k: int,
) -> list[str]:
    return [
        sys.executable,
        str(EVALUATE_SCRIPT),
        "--truth",
        str(case.truth_fasta),
        "--assembly",
        str(assembly),
        "--out",
        str(eval_out),
        "--per-record-out",
        str(per_record_out),
        "--per-transcript-out",
        str(per_transcript_out),
        "-k",
        str(eval_k),
    ]


def build_residual_read_overhang_command(
    case: Case,
    paths: dict[str, Path],
    args: argparse.Namespace,
) -> list[str]:
    command = [
        sys.executable,
        str(READ_OVERHANG_SCRIPT),
        "--plan",
        str(paths["residual_read_overhang_plan"]),
        "--assembly",
        str(paths["materialized"]),
        "--left",
        str(case.reads_dir / "reads_1.fq"),
        "--right",
        str(case.reads_dir / "reads_2.fq"),
        "--out",
        str(paths["residual_read_overhang"]),
        "--applied-out",
        str(paths["residual_read_overhang_applied"]),
        "--summary-out",
        str(paths["residual_read_overhang_summary"]),
        "--min-anchor-bases",
        str(args.candidate_residual_read_overhang_min_anchor_bases),
        "--min-added-bases",
        str(args.candidate_residual_read_overhang_min_added_bases),
        "--min-support",
        str(args.candidate_residual_read_overhang_min_support),
        "--max-added-bases",
        str(args.candidate_residual_read_overhang_max_added_bases),
        "--mate-source-k",
        str(args.candidate_residual_read_overhang_mate_source_k),
        "--min-support-margin",
        str(args.candidate_residual_read_overhang_min_support_margin),
    ]
    if args.candidate_residual_read_overhang_require_mate_source_kmer_support:
        command.append("--require-mate-source-kmer-support")
    if args.candidate_residual_read_overhang_require_unique_overhang:
        command.append("--require-unique-overhang")
    return command


def write_commands(path: Path, commands: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for command in commands:
            if command and command[0].startswith("#"):
                handle.write(" ".join(command) + "\n")
            else:
                handle.write(" ".join(shell_quote(part) for part in command) + "\n")


def shell_quote(value: str) -> str:
    if not value:
        return "''"
    if all(ch.isalnum() or ch in "./_-=:" for ch in value):
        return value
    return "'" + value.replace("'", "'\"'\"'") + "'"


def input_manifest_rows(cases: list[Case]) -> list[dict[str, str]]:
    rows = []
    for case in cases:
        left = case.reads_dir / "reads_1.fq"
        right = case.reads_dir / "reads_2.fq"
        rows.append(
            {
                "label": case.label,
                "component_fasta": str(case.component_fasta),
                "left_reads": str(left),
                "left_read_records": str(count_fastq_records(left)),
                "right_reads": str(right),
                "right_read_records": str(count_fastq_records(right)),
                "truth_fasta": str(case.truth_fasta),
                "truth_records": str(count_fasta_records(case.truth_fasta)),
            }
        )
    return rows


def candidate_reject_ids_by_label(
    path: Path | None,
    effect_classes: list[str],
) -> dict[str, set[str]]:
    if path is None:
        return {}
    reject_effect_classes = set(effect_classes or ["no_measured_effect"])
    out: dict[str, set[str]] = {}
    for row in read_tsv(path):
        if row.get("effect_class", "") not in reject_effect_classes:
            continue
        label = row.get("label", "")
        candidate_id = row.get("candidate_id", "")
        if label and candidate_id:
            out.setdefault(label, set()).add(candidate_id)
    return out


def filter_selected_candidates(
    label: str,
    source: Path,
    destination: Path,
    reject_candidate_ids: set[str],
) -> dict[str, str]:
    with source.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)
    filtered = [
        row for row in rows if row.get("candidate_id", "") not in reject_candidate_ids
    ]
    write_tsv(destination, filtered, fieldnames)
    return {
        "label": label,
        "source": str(source),
        "destination": str(destination),
        "reject_candidate_ids": ";".join(sorted(reject_candidate_ids)),
        "input_rows": str(len(rows)),
        "output_rows": str(len(filtered)),
        "rejected_rows": str(len(rows) - len(filtered)),
    }


def write_input_manifest(path: Path, rows: list[dict[str, str]]) -> None:
    write_tsv(path, rows, INPUT_MANIFEST_FIELDS)


def validate_expected_input_manifest(
    expected_path: Path, actual_rows: list[dict[str, str]]
) -> None:
    expected_rows = read_rows_by_label(expected_path, INPUT_MANIFEST_FIELDS)
    actual_by_label = {row["label"]: row for row in actual_rows}
    problems = []
    for label in sorted(set(expected_rows) - set(actual_by_label)):
        problems.append(f"{label}: missing current case")
    for label in sorted(set(actual_by_label) - set(expected_rows)):
        problems.append(f"{label}: unexpected current case")
    for label in sorted(set(expected_rows) & set(actual_by_label)):
        expected = expected_rows[label]
        actual = actual_by_label[label]
        for field in INPUT_MANIFEST_FIELDS:
            if expected.get(field, "") != actual.get(field, ""):
                problems.append(
                    f"{label}.{field}: expected {expected.get(field, '')!r}, "
                    f"got {actual.get(field, '')!r}"
                )
    if problems:
        raise SystemExit(
            f"{expected_path}: input manifest mismatch:\n" + "\n".join(problems)
        )


def read_rows_by_label(
    path: Path, required_fields: list[str]
) -> dict[str, dict[str, str]]:
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [
            field for field in required_fields if field not in (reader.fieldnames or [])
        ]
        if missing:
            raise SystemExit(
                f"{path}: missing required manifest fields: {', '.join(missing)}"
            )
        return {row["label"]: row for row in reader}


def count_fastq_records(path: Path) -> int:
    with path.open() as handle:
        return sum(1 for _ in handle) // 4


def count_fasta_records(path: Path) -> int:
    count = 0
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                count += 1
    return count


def read_fasta_by_name(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name = ""
    seq: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records[name] = "".join(seq)
                name = line[1:].split()[0]
                seq = []
            else:
                seq.append(line.upper())
    if name:
        records[name] = "".join(seq)
    return records


def read_fasta_records(path: Path) -> list[tuple[str, str]]:
    records = []
    header = ""
    seq: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    records.append((header, "".join(seq).upper()))
                header = line[1:]
                seq = []
            else:
                seq.append(line)
    if header:
        records.append((header, "".join(seq).upper()))
    return records


def write_fasta_records(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for header, seq in records:
            handle.write(f">{header}\n")
            for i in range(0, len(seq), 80):
                handle.write(seq[i : i + 80] + "\n")


def read_kmer_counts(paths: list[Path], k: int) -> Counter[str]:
    counts: Counter[str] = Counter()
    for path in paths:
        for sequence in fastq_sequences(path):
            add_sequence_kmers(counts, sequence, k)
            add_sequence_kmers(counts, reverse_complement(sequence), k)
    return counts


def fasta_kmer_counts(sequences, k: int) -> Counter[str]:
    counts: Counter[str] = Counter()
    for sequence in sequences:
        add_sequence_kmers(counts, sequence, k)
    return counts


def add_sequence_kmers(counts: Counter[str], sequence: str, k: int) -> None:
    if k <= 0:
        return
    sequence = sequence.upper()
    counts.update(sequence_kmers(sequence, k))


def sequence_kmers(sequence: str, k: int) -> list[str]:
    if k <= 0:
        return []
    sequence = sequence.upper()
    return [
        sequence[offset : offset + k]
        for offset in range(0, len(sequence) - k + 1)
        if set(sequence[offset : offset + k]) <= {"A", "C", "G", "T"}
    ]


def fastq_sequences(path: Path):
    with path.open() as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            sequence = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            yield sequence


def read_pair_sequences(left_path: Path, right_path: Path):
    for left, right in zip(fastq_sequences(left_path), fastq_sequences(right_path)):
        yield left, right


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1].upper()


def write_case_summary(outdir: Path, cases: list[Case]) -> None:
    rows = []
    for case in cases:
        paths = case_paths(outdir, case)
        materialize = read_single_tsv(paths["materialize_summary"])
        eval_metrics = read_metric_tsv(paths["eval"])
        rows.append(
            {
                "label": case.label,
                "selected_walk_rows": materialize.get("candidate_rows", "0"),
                "applied_walk_rows": materialize.get("applied_walk_rows", "0"),
                "records": eval_metrics.get("assembly_records", ""),
                "full+contained_recall": eval_metrics.get(
                    "full_interval_or_truth_contained_recall", ""
                ),
                "partial/full_recall": eval_metrics.get(
                    "partial_or_full_transcript_recall", ""
                ),
                "mean_transcript_coverage": eval_metrics.get(
                    "mean_transcript_coverage", ""
                ),
                "uncontained": eval_metrics.get("uncontained_contigs", ""),
                "chimeric_rate": eval_metrics.get("path_chimeric_rate", ""),
            }
        )
    write_tsv(outdir / "case_summary.tsv", rows, list(rows[0]))


def write_performance_comparison(
    path: Path,
    cycle_label: str,
    cases: list[Case],
    *,
    baseline_table: Path | None,
    baseline_cycle: str | None,
    previous_table: Path | None,
    previous_cycle: str | None,
) -> None:
    outdir = path.parent
    rows = []
    if baseline_table and baseline_cycle:
        rows.append(read_comparison_row(baseline_table, baseline_cycle))
    if previous_table and previous_cycle:
        rows.append(read_comparison_row(previous_table, previous_cycle))
    rows.append(current_comparison_row(outdir, cycle_label, cases))
    write_tsv(path, rows, COMPARISON_FIELDS)


def write_transcript_delta_summary(
    path: Path,
    cases: list[Case],
    *,
    previous_outdir: Path,
    current_outdir: Path,
) -> None:
    rows = []
    for case in cases:
        previous = read_transcripts(
            previous_outdir / case.label / "per_transcript.tsv"
        )
        current = read_transcripts(current_outdir / case.label / "per_transcript.tsv")
        applied = read_applied_candidates(
            current_outdir / case.label / "applied_selected.tsv"
        )
        for transcript in sorted(set(previous) | set(current)):
            prev = previous.get(transcript, {})
            cur = current.get(transcript, {})
            row = transcript_delta_row(
                case.label, transcript, prev, cur, applied.get(transcript, [])
            )
            if row_has_delta(row):
                rows.append(row)
    write_tsv(path, rows, TRANSCRIPT_DELTA_FIELDS)


def write_candidate_delta_summary(
    path: Path,
    cases: list[Case],
    *,
    baseline_outdir: Path,
    current_outdir: Path,
) -> None:
    rows = []
    for case in cases:
        baseline = read_transcripts(
            baseline_outdir / case.label / "per_transcript.tsv"
        )
        current = read_transcripts(current_outdir / case.label / "per_transcript.tsv")
        applied_rows = read_applied_rows(
            current_outdir / case.label / "applied_selected.tsv"
        )
        for applied in applied_rows:
            rows.append(
                candidate_delta_row(
                    case.label, baseline_outdir.name, applied, baseline, current
                )
            )
    write_tsv(path, rows, CANDIDATE_DELTA_FIELDS)


def write_candidate_effect_summary(path: Path, candidate_delta_path: Path) -> None:
    summary: dict[str, dict[str, int]] = {}
    for row in read_tsv(candidate_delta_path):
        effect_class = row.get("effect_class", "")
        bucket = summary.setdefault(
            effect_class,
            {
                "candidate_rows": 0,
                "full_plus_gain": 0,
                "partial_or_full_gain": 0,
                "total_delta_covered_bases": 0,
                "total_largest_gap_reduction_bases": 0,
            },
        )
        bucket["candidate_rows"] += 1
        bucket["full_plus_gain"] += int(row.get("full_plus_gain", "0") or "0")
        bucket["partial_or_full_gain"] += int(
            row.get("partial_or_full_gain", "0") or "0"
        )
        bucket["total_delta_covered_bases"] += int(
            row.get("total_delta_covered_bases", "0") or "0"
        )
        bucket["total_largest_gap_reduction_bases"] += int(
            row.get("total_largest_gap_reduction_bases", "0") or "0"
        )
    rows = []
    for effect_class, values in sorted(summary.items()):
        row = {"effect_class": effect_class}
        row.update({key: str(value) for key, value in values.items()})
        rows.append(row)
    write_tsv(path, rows, CANDIDATE_EFFECT_SUMMARY_FIELDS)


def write_candidate_residual_summary(path: Path, candidate_delta_path: Path) -> None:
    rows = [
        candidate_residual_summary_row(row)
        for row in read_tsv(candidate_delta_path)
        if candidate_has_residual_gap(row)
    ]
    write_tsv(path, rows, CANDIDATE_RESIDUAL_SUMMARY_FIELDS)


def write_candidate_residual_next_stage_plan(
    path: Path,
    residual_path: Path,
    cases: list[Case],
    current_outdir: Path,
) -> None:
    case_by_label = {case.label: case for case in cases}
    rows = []
    for row in read_tsv(residual_path):
        if row.get("label", "") not in case_by_label:
            continue
        rows.extend(
            candidate_residual_next_stage_plan_rows(
                row, case_by_label[row["label"]], current_outdir
            )
        )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_NEXT_STAGE_PLAN_FIELDS)


def write_candidate_residual_neighborhood_summary(
    path: Path,
    residual_path: Path,
    cases: list[Case],
    *,
    current_outdir: Path,
) -> None:
    case_by_label = {case.label: case for case in cases}
    rows = []
    for residual in read_tsv(residual_path):
        case = case_by_label.get(residual.get("label", ""))
        if case is None:
            continue
        transcripts = read_transcripts(
            current_outdir / case.label / "per_transcript.tsv"
        )
        for transcript in split_multi(residual.get("transcripts", "")):
            rows.append(
                candidate_residual_neighborhood_row(
                    residual,
                    transcript,
                    transcripts.get(transcript, {}),
                )
            )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_NEIGHBORHOOD_FIELDS)


def write_candidate_residual_terminal_kmer_support_summary(
    path: Path,
    residual_path: Path,
    cases: list[Case],
    *,
    current_outdir: Path,
    ks: list[int],
) -> None:
    case_by_label = {case.label: case for case in cases}
    rows = []
    for residual in read_tsv(residual_path):
        case = case_by_label.get(residual.get("label", ""))
        if case is None:
            continue
        paths = case_paths(current_outdir, case)
        assembly = read_fasta_by_name(paths["materialized"])
        truth = read_fasta_by_name(case.truth_fasta)
        transcripts = read_transcripts(paths["per_transcript"])
        source_sequence = assembly.get(residual.get("next_stage_source_record", ""), "")
        for k in ks:
            read_counts = read_kmer_counts(
                [case.reads_dir / "reads_1.fq", case.reads_dir / "reads_2.fq"], k
            )
            assembly_counts = fasta_kmer_counts(assembly.values(), k)
            for transcript in split_multi(residual.get("transcripts", "")):
                rows.append(
                    candidate_residual_terminal_kmer_support_row(
                        residual,
                        transcript,
                        source_sequence,
                        transcripts.get(transcript, {}),
                        truth.get(transcript, ""),
                        read_counts,
                        assembly_counts,
                        k,
                    )
                )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_TERMINAL_KMER_SUPPORT_FIELDS)


def write_candidate_residual_terminal_mate_support_summary(
    path: Path,
    residual_path: Path,
    cases: list[Case],
    *,
    current_outdir: Path,
    mate_k: int,
    anchor_bases: int,
    truth_window_bases: int,
) -> None:
    case_by_label = {case.label: case for case in cases}
    rows = []
    for residual in read_tsv(residual_path):
        case = case_by_label.get(residual.get("label", ""))
        if case is None:
            continue
        paths = case_paths(current_outdir, case)
        assembly = read_fasta_by_name(paths["materialized"])
        truth = read_fasta_by_name(case.truth_fasta)
        transcripts = read_transcripts(paths["per_transcript"])
        pairs = list(
            read_pair_sequences(
                case.reads_dir / "reads_1.fq", case.reads_dir / "reads_2.fq"
            )
        )
        source_sequence = assembly.get(residual.get("next_stage_source_record", ""), "")
        for transcript in split_multi(residual.get("transcripts", "")):
            rows.append(
                candidate_residual_terminal_mate_support_row(
                    residual,
                    transcript,
                    source_sequence,
                    transcripts.get(transcript, {}),
                    truth.get(transcript, ""),
                    pairs,
                    mate_k,
                    anchor_bases,
                    truth_window_bases,
                )
            )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_TERMINAL_MATE_SUPPORT_FIELDS)


def write_candidate_residual_missing_window_assembly_summary(
    path: Path,
    residual_path: Path,
    cases: list[Case],
    *,
    current_outdir: Path,
) -> None:
    case_by_label = {case.label: case for case in cases}
    rows = []
    for residual in read_tsv(residual_path):
        case = case_by_label.get(residual.get("label", ""))
        if case is None:
            continue
        transcripts = read_transcripts(
            current_outdir / case.label / "per_transcript.tsv"
        )
        for transcript in split_multi(residual.get("transcripts", "")):
            rows.append(
                candidate_residual_missing_window_assembly_row(
                    residual,
                    transcript,
                    transcripts.get(transcript, {}),
                )
            )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_MISSING_WINDOW_ASSEMBLY_FIELDS)


def write_candidate_residual_recovery_decision_summary(
    path: Path,
    residual_path: Path,
    kmer_support_path: Path,
    mate_support_path: Path,
    missing_window_assembly_path: Path,
) -> None:
    kmer_by_key = grouped_rows_by_residual_key(read_tsv(kmer_support_path))
    mate_by_key = first_row_by_residual_key(read_tsv(mate_support_path))
    assembly_by_key = first_row_by_residual_key(read_tsv(missing_window_assembly_path))
    rows = []
    for residual in read_tsv(residual_path):
        for transcript in split_multi(residual.get("transcripts", "")):
            key = residual_key(residual, transcript)
            rows.append(
                candidate_residual_recovery_decision_row(
                    residual,
                    transcript,
                    kmer_by_key.get(key, []),
                    mate_by_key.get(key, {}),
                    assembly_by_key.get(key, {}),
                )
            )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_RECOVERY_DECISION_FIELDS)


def write_candidate_residual_component_recovery_plan(
    path: Path,
    residual_path: Path,
    decision_path: Path,
    cases: list[Case],
) -> None:
    case_by_label = {case.label: case for case in cases}
    decision_by_key = first_row_by_residual_key(read_tsv(decision_path))
    rows = []
    for residual in read_tsv(residual_path):
        case = case_by_label.get(residual.get("label", ""))
        if case is None:
            continue
        component_headers = read_fasta_headers_by_name(case.component_fasta)
        for transcript in split_multi(residual.get("transcripts", "")):
            decision = decision_by_key.get(residual_key(residual, transcript), {})
            rows.append(
                candidate_residual_component_recovery_plan_row(
                    residual,
                    transcript,
                    decision,
                    case.component_fasta,
                    component_headers,
                )
            )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_COMPONENT_RECOVERY_PLAN_FIELDS)


def candidate_residual_component_recovery_plan_row(
    residual: dict[str, str],
    transcript: str,
    decision: dict[str, str],
    component_fasta: Path,
    component_headers: dict[str, str],
) -> dict[str, str]:
    terminal_record = residual.get("terminal_record", "")
    terminal_header = component_headers.get(terminal_record, "")
    terminal_path = header_attr(terminal_header, "path")
    route = decision.get("next_recovery_route", "")
    return {
        "label": residual.get("label", ""),
        "candidate_id": residual.get("candidate_id", ""),
        "transcripts": transcript,
        "next_recovery_route": route,
        "terminal_record": terminal_record,
        "source_record": residual.get("next_stage_source_record", ""),
        "terminal_side": residual.get("terminal_side", ""),
        "component_fasta": str(component_fasta),
        "terminal_record_found": str(bool(terminal_header)).lower(),
        "terminal_record_path": terminal_path,
        "terminal_record_unitigs": str(len(split_path_units(terminal_path))),
        "raw_component_seed": raw_component_seed(terminal_path, residual.get("terminal_side", "")),
        "recommended_recovery_stage": recommended_component_recovery_stage(route),
        "blocked_reasons": decision.get("blocked_reasons", ""),
    }


def read_fasta_headers_by_name(path: Path) -> dict[str, str]:
    headers = {}
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                header = line[1:]
                headers[header.split()[0]] = header
    return headers


def header_attr(header: str, key: str) -> str:
    for part in header.split():
        if part.startswith(f"{key}="):
            return part.split("=", 1)[1]
    return ""


def split_path_units(path: str) -> list[str]:
    return [part for part in path.split(",") if part] if path else []


def raw_component_seed(path: str, terminal_side: str) -> str:
    units = split_path_units(path)
    if not units:
        return ""
    unit = units[0] if terminal_side == "left" else units[-1]
    return f"{unit}:{terminal_side}"


def recommended_component_recovery_stage(route: str) -> str:
    if route != "raw_graph_or_component_recovery_required":
        return ""
    return "component_path_read_terminal_or_boundary_join_replay"


def candidate_residual_recovery_decision_row(
    residual: dict[str, str],
    transcript: str,
    kmer_rows: list[dict[str, str]],
    mate_row: dict[str, str],
    assembly_row: dict[str, str],
) -> dict[str, str]:
    kmer_classes = sorted({row.get("support_class", "") for row in kmer_rows if row})
    mate_class = mate_row.get("support_class", "")
    assembly_class = assembly_row.get("support_class", "")
    route, blocked_reasons = residual_recovery_route(
        kmer_classes, mate_class, assembly_class
    )
    return {
        "label": residual.get("label", ""),
        "candidate_id": residual.get("candidate_id", ""),
        "transcripts": transcript,
        "source_record": residual.get("next_stage_source_record", ""),
        "terminal_side": residual.get("terminal_side", ""),
        "kmer_support_classes": ";".join(kmer_classes),
        "mate_support_class": mate_class,
        "missing_window_assembly_support_class": assembly_class,
        "next_recovery_route": route,
        "blocked_reasons": ";".join(blocked_reasons),
    }


def residual_recovery_route(
    kmer_classes: list[str],
    mate_class: str,
    assembly_class: str,
) -> tuple[str, list[str]]:
    blocked = []
    if "truth_expected_kmer_read_supported" in kmer_classes:
        return "direct_terminal_kmer_extension_candidate", blocked
    blocked.append("no_direct_terminal_kmer_support")
    if mate_class == "truth_window_mate_supported":
        return "terminal_mate_recovery_candidate", blocked
    if mate_class:
        blocked.append(mate_class)
    if assembly_class in {
        "missing_window_fully_covered_by_other_records",
        "missing_window_partially_covered_by_other_records",
    }:
        return "assembly_missing_window_stitch_candidate", blocked
    if assembly_class:
        blocked.append(assembly_class)
    return "raw_graph_or_component_recovery_required", blocked


def grouped_rows_by_residual_key(
    rows: list[dict[str, str]],
) -> dict[tuple[str, str, str], list[dict[str, str]]]:
    grouped: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    for row in rows:
        grouped.setdefault(residual_key(row, row_transcript(row)), []).append(row)
    return grouped


def first_row_by_residual_key(
    rows: list[dict[str, str]],
) -> dict[tuple[str, str, str], dict[str, str]]:
    out = {}
    for row in rows:
        out.setdefault(residual_key(row, row_transcript(row)), row)
    return out


def row_transcript(row: dict[str, str]) -> str:
    return row.get("transcript", "") or row.get("transcripts", "")


def residual_key(row: dict[str, str], transcript: str) -> tuple[str, str, str]:
    return row.get("label", ""), row.get("candidate_id", ""), transcript


def candidate_residual_missing_window_assembly_row(
    residual: dict[str, str],
    transcript: str,
    transcript_row: dict[str, str],
) -> dict[str, str]:
    source_record = residual.get("next_stage_source_record", "")
    side = residual.get("terminal_side", "")
    hits = parse_transcript_hits(transcript_row.get("hits", ""))
    source_hits = [hit for hit in hits if hit["record"] == source_record]
    source_hit = source_hits[0] if source_hits else {}
    window_start, window_end = missing_window_bounds(source_hit, side, transcript_row)
    overlap_rows = []
    for hit in hits:
        if hit["record"] == source_record:
            continue
        overlap_rows.append(
            (
                hit,
                interval_overlap(
                    window_start, window_end, int(hit["start"]), int(hit["end"])
                ),
            )
        )
    overlap_rows = [(hit, bases) for hit, bases in overlap_rows if bases > 0]
    overlap_bases = covered_interval_bases(
        [
            (max(window_start, int(hit["start"])), min(window_end, int(hit["end"])))
            for hit, _bases in overlap_rows
        ]
    )
    best_hit, best_bases = best_overlap_hit(overlap_rows)
    nearest_hit, nearest_gap = nearest_window_hit_gap(
        hits, source_record, window_start, window_end
    )
    window_bases = max(window_end - window_start, 0)
    return {
        "label": residual.get("label", ""),
        "candidate_id": residual.get("candidate_id", ""),
        "transcript": transcript,
        "source_record": source_record,
        "terminal_side": side,
        "missing_window_start": str(window_start) if source_hit else "",
        "missing_window_end": str(window_end) if source_hit else "",
        "missing_window_bases": str(window_bases) if source_hit else "",
        "assembly_overlap_bases": str(overlap_bases),
        "assembly_overlap_fraction": ratio_string(overlap_bases, window_bases),
        "overlap_records": ";".join(hit["record"] for hit, _bases in overlap_rows),
        "best_overlap_record": best_hit.get("record", ""),
        "best_overlap_bases": str(best_bases) if best_hit else "",
        "nearest_record": nearest_hit.get("record", ""),
        "nearest_gap_bases": str(nearest_gap) if nearest_hit else "",
        "support_class": missing_window_assembly_support_class(
            source_hit, window_bases, overlap_bases, nearest_hit
        ),
    }


def missing_window_bounds(
    source_hit: dict[str, str], side: str, transcript_row: dict[str, str]
) -> tuple[int, int]:
    if not source_hit:
        return 0, 0
    if side == "left":
        source_start = int(source_hit["start"])
        left_gap = int_or_zero(transcript_row.get("left_gap_bases", ""))
        return max(source_start - left_gap, 0), source_start
    if side == "right":
        start = int(source_hit["end"])
        return start, start + int_or_zero(transcript_row.get("right_gap_bases", ""))
    return 0, 0


def interval_overlap(
    left_start: int, left_end: int, right_start: int, right_end: int
) -> int:
    return max(min(left_end, right_end) - max(left_start, right_start), 0)


def covered_interval_bases(intervals: list[tuple[int, int]]) -> int:
    merged: list[tuple[int, int]] = []
    for start, end in sorted(intervals):
        if start >= end:
            continue
        if not merged or start > merged[-1][1]:
            merged.append((start, end))
        else:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
    return sum(end - start for start, end in merged)


def best_overlap_hit(
    overlap_rows: list[tuple[dict[str, str], int]]
) -> tuple[dict[str, str], int]:
    if not overlap_rows:
        return {}, 0
    return max(overlap_rows, key=lambda item: (item[1], item[0]["record"]))


def nearest_window_hit_gap(
    hits: list[dict[str, str]],
    source_record: str,
    window_start: int,
    window_end: int,
) -> tuple[dict[str, str], int]:
    candidates = []
    for hit in hits:
        if hit["record"] == source_record:
            continue
        start = int(hit["start"])
        end = int(hit["end"])
        if end <= window_start:
            gap = window_start - end
        elif start >= window_end:
            gap = start - window_end
        else:
            gap = 0
        candidates.append((hit, gap))
    if not candidates:
        return {}, 0
    return min(candidates, key=lambda item: (item[1], item[0]["record"]))


def missing_window_assembly_support_class(
    source_hit: dict[str, str],
    window_bases: int,
    overlap_bases: int,
    nearest_hit: dict[str, str],
) -> str:
    if not source_hit:
        return "source_hit_missing"
    if window_bases <= 0:
        return "no_missing_window"
    if overlap_bases >= window_bases:
        return "missing_window_fully_covered_by_other_records"
    if overlap_bases > 0:
        return "missing_window_partially_covered_by_other_records"
    if nearest_hit:
        return "no_missing_window_overlap_nearest_record_only"
    return "no_missing_window_assembly_support"


def terminal_kmer_support_ks(args: argparse.Namespace) -> list[int]:
    ks = args.terminal_kmer_support_k or [args.eval_k]
    return sorted(set(ks))


def post_bridge_near_full_max_gap(args: argparse.Namespace) -> int:
    return (
        args.direct_terminal_partial_post_bridge_near_full_max_gap
        if args.direct_terminal_partial_post_bridge_near_full_max_gap is not None
        else args.direct_terminal_partial_near_full_gap_worklist_max_gap
    )


def candidate_residual_terminal_mate_support_row(
    residual: dict[str, str],
    transcript: str,
    source_sequence: str,
    transcript_row: dict[str, str],
    truth_sequence: str,
    pairs: list[tuple[str, str]],
    mate_k: int,
    anchor_bases: int,
    truth_window_bases: int,
) -> dict[str, str]:
    side = residual.get("terminal_side", "")
    anchor_sequence = terminal_anchor_sequence(source_sequence, side, anchor_bases)
    truth_window = truth_terminal_missing_window(
        transcript_row,
        residual.get("next_stage_source_record", ""),
        truth_sequence,
        side,
        truth_window_bases,
    )
    truth_kmers = set(sequence_kmers(truth_window, mate_k))
    anchor_pair_count = 0
    mate_read_count = 0
    truth_window_mate_pair_count = 0
    truth_window_mate_kmer_hits = 0
    mate_sequences: set[str] = set()
    mate_kmer_counts: Counter[str] = Counter()
    for left, right in pairs:
        anchored_mates = anchored_mate_sequences(left, right, anchor_sequence)
        if not anchored_mates:
            continue
        anchor_pair_count += 1
        pair_truth_hit = False
        pair_truth_hits = 0
        for mate in anchored_mates:
            mate_read_count += 1
            mate_sequences.add(mate)
            for sequence in (mate, reverse_complement(mate)):
                kmers = sequence_kmers(sequence, mate_k)
                mate_kmer_counts.update(kmers)
                hits = sum(1 for kmer in kmers if kmer in truth_kmers)
                pair_truth_hits += hits
                pair_truth_hit = pair_truth_hit or hits > 0
        if pair_truth_hit:
            truth_window_mate_pair_count += 1
            truth_window_mate_kmer_hits += pair_truth_hits
    max_mate_kmer_count = max(mate_kmer_counts.values(), default=0)
    return {
        "label": residual.get("label", ""),
        "candidate_id": residual.get("candidate_id", ""),
        "transcript": transcript,
        "source_record": residual.get("next_stage_source_record", ""),
        "terminal_side": side,
        "anchor_bases": str(anchor_bases),
        "anchor_sequence": anchor_sequence,
        "mate_k": str(mate_k),
        "truth_window_bases": str(len(truth_window)),
        "truth_window_sequence": truth_window,
        "anchor_pair_count": str(anchor_pair_count),
        "mate_read_count": str(mate_read_count),
        "unique_mate_sequences": str(len(mate_sequences)),
        "truth_window_mate_pair_count": str(truth_window_mate_pair_count),
        "truth_window_mate_kmer_hits": str(truth_window_mate_kmer_hits),
        "max_mate_kmer_count": str(max_mate_kmer_count),
        "top_mate_kmers": top_kmer_counts(mate_kmer_counts, 5),
        "support_class": terminal_mate_support_class(
            anchor_pair_count, truth_window_mate_pair_count, mate_kmer_counts
        ),
    }


def terminal_anchor_sequence(source_sequence: str, side: str, anchor_bases: int) -> str:
    if anchor_bases <= 0:
        return ""
    if side == "right":
        return source_sequence[-anchor_bases:]
    return source_sequence[:anchor_bases]


def anchored_mate_sequences(left: str, right: str, anchor_sequence: str) -> list[str]:
    if not anchor_sequence:
        return []
    mates = []
    if sequence_contains_or_rc(left, anchor_sequence):
        mates.append(right)
    if sequence_contains_or_rc(right, anchor_sequence):
        mates.append(left)
    return mates


def sequence_contains_or_rc(sequence: str, query: str) -> bool:
    return query in sequence or query in reverse_complement(sequence)


def truth_terminal_missing_window(
    transcript_row: dict[str, str],
    source_record: str,
    truth_sequence: str,
    side: str,
    window_bases: int,
) -> str:
    if not truth_sequence or window_bases <= 0:
        return ""
    hits = parse_transcript_hits(transcript_row.get("hits", ""))
    source_hits = [hit for hit in hits if hit["record"] == source_record]
    if not source_hits:
        return ""
    hit = source_hits[0]
    start = int(hit["start"])
    end = int(hit["end"])
    oriented_truth = truth_sequence
    oriented_start = start
    oriented_end = end
    if hit.get("orientation") == "-":
        oriented_truth = reverse_complement(truth_sequence)
        oriented_start = len(truth_sequence) - end
        oriented_end = len(truth_sequence) - start
    if side == "left":
        return oriented_truth[max(0, oriented_start - window_bases) : oriented_start]
    if side == "right":
        return oriented_truth[oriented_end : oriented_end + window_bases]
    return ""


def terminal_mate_support_class(
    anchor_pair_count: int,
    truth_window_mate_pair_count: int,
    mate_kmer_counts: Counter[str],
) -> str:
    if anchor_pair_count == 0:
        return "no_anchor_pairs"
    if truth_window_mate_pair_count > 0:
        return "truth_window_mate_supported"
    if mate_kmer_counts:
        return "anchored_mates_without_truth_window_support"
    return "anchor_pairs_without_mate_sequence"


def top_kmer_counts(counts: Counter[str], limit: int) -> str:
    return ";".join(
        f"{kmer}:{count}"
        for kmer, count in sorted(counts.items(), key=lambda item: (-item[1], item[0]))[
            :limit
        ]
    )


def candidate_residual_terminal_kmer_support_row(
    residual: dict[str, str],
    transcript: str,
    source_sequence: str,
    transcript_row: dict[str, str],
    truth_sequence: str,
    read_counts: Counter[str],
    assembly_counts: Counter[str],
    k: int,
) -> dict[str, str]:
    side = residual.get("terminal_side", "")
    context = terminal_context(source_sequence, side, k)
    option_kmers = terminal_option_kmers(context, side)
    option_bases = list(option_kmers)
    read_option_counts = {
        base: read_counts.get(kmer, 0) for base, kmer in option_kmers.items()
    }
    assembly_option_counts = {
        base: assembly_counts.get(kmer, 0) for base, kmer in option_kmers.items()
    }
    expected_kmer = truth_expected_terminal_kmer(
        transcript_row,
        residual.get("next_stage_source_record", ""),
        truth_sequence,
        side,
        k,
    )
    expected_base = truth_expected_base(expected_kmer, side)
    supported_bases = [base for base, count in read_option_counts.items() if count > 0]
    max_read_count = max(read_option_counts.values(), default=0)
    return {
        "label": residual.get("label", ""),
        "candidate_id": residual.get("candidate_id", ""),
        "transcript": transcript,
        "source_record": residual.get("next_stage_source_record", ""),
        "terminal_side": side,
        "k": str(k),
        "terminal_context": context,
        "option_bases": ";".join(option_bases),
        "read_kmer_counts": join_base_counts(read_option_counts),
        "assembly_kmer_counts": join_base_counts(assembly_option_counts),
        "truth_expected_base": expected_base,
        "truth_expected_kmer": expected_kmer,
        "truth_expected_read_count": str(read_counts.get(expected_kmer, 0))
        if expected_kmer
        else "",
        "max_option_read_count": str(max_read_count),
        "supported_option_bases": ";".join(supported_bases),
        "support_class": terminal_kmer_support_class(
            expected_kmer, max_read_count, read_counts
        ),
    }


def terminal_context(source_sequence: str, side: str, k: int) -> str:
    if k <= 1 or len(source_sequence) < k - 1:
        return ""
    return source_sequence[-(k - 1) :] if side == "right" else source_sequence[: k - 1]


def terminal_option_kmers(context: str, side: str) -> dict[str, str]:
    if not context:
        return {}
    return {
        base: context + base if side == "right" else base + context
        for base in "ACGT"
    }


def truth_expected_terminal_kmer(
    transcript_row: dict[str, str],
    source_record: str,
    truth_sequence: str,
    side: str,
    k: int,
) -> str:
    if not truth_sequence:
        return ""
    hits = parse_transcript_hits(transcript_row.get("hits", ""))
    source_hits = [hit for hit in hits if hit["record"] == source_record]
    if not source_hits:
        return ""
    hit = source_hits[0]
    start = int(hit["start"])
    end = int(hit["end"])
    oriented_truth = truth_sequence
    oriented_start = start
    oriented_end = end
    if hit.get("orientation") == "-":
        oriented_truth = reverse_complement(truth_sequence)
        oriented_start = len(truth_sequence) - end
        oriented_end = len(truth_sequence) - start
    if side == "left":
        if oriented_start <= 0 or oriented_start + k - 1 > len(oriented_truth):
            return ""
        return oriented_truth[oriented_start - 1 : oriented_start + k - 1]
    if side == "right":
        if oriented_end - k + 1 < 0 or oriented_end >= len(oriented_truth):
            return ""
        return oriented_truth[oriented_end - k + 1 : oriented_end + 1]
    return ""


def truth_expected_base(expected_kmer: str, side: str) -> str:
    if not expected_kmer:
        return ""
    return expected_kmer[-1] if side == "right" else expected_kmer[0]


def terminal_kmer_support_class(
    expected_kmer: str, max_read_count: int, read_counts: Counter[str]
) -> str:
    if not expected_kmer:
        return "no_truth_boundary"
    if read_counts.get(expected_kmer, 0) > 0:
        return "truth_expected_kmer_read_supported"
    if max_read_count > 0:
        return "alternative_next_kmer_read_supported"
    return "no_next_kmer_read_support"


def join_base_counts(counts: dict[str, int]) -> str:
    return ";".join(
        f"{base}:{counts.get(base, 0)}" for base in "ACGT" if base in counts
    )


def candidate_residual_neighborhood_row(
    residual: dict[str, str],
    transcript: str,
    transcript_row: dict[str, str],
) -> dict[str, str]:
    source_record = residual.get("next_stage_source_record", "")
    hits = parse_transcript_hits(transcript_row.get("hits", ""))
    source_hits = [hit for hit in hits if hit["record"] == source_record]
    source_hit = source_hits[0] if source_hits else {}
    source_start = int(source_hit.get("start", "0") or "0")
    source_end = int(source_hit.get("end", "0") or "0")
    upstream = nearest_upstream_hit(hits, source_record, source_start)
    downstream = nearest_downstream_hit(hits, source_record, source_end)
    return {
        "label": residual.get("label", ""),
        "candidate_id": residual.get("candidate_id", ""),
        "transcript": transcript,
        "source_record": source_record,
        "terminal_side": residual.get("terminal_side", ""),
        "source_hit_start": str(source_start) if source_hit else "",
        "source_hit_end": str(source_end) if source_hit else "",
        "source_hit_orientation": source_hit.get("orientation", ""),
        "transcript_left_gap_bases": transcript_row.get("left_gap_bases", ""),
        "transcript_right_gap_bases": transcript_row.get("right_gap_bases", ""),
        "transcript_largest_gap_bases": transcript_row.get("largest_gap_bases", ""),
        "same_transcript_hit_records": ";".join(hit["record"] for hit in hits),
        "nearest_upstream_record": upstream.get("record", ""),
        "nearest_upstream_gap_bases": upstream.get("gap_bases", ""),
        "nearest_upstream_overlap_bases": upstream.get("overlap_bases", ""),
        "nearest_downstream_record": downstream.get("record", ""),
        "nearest_downstream_gap_bases": downstream.get("gap_bases", ""),
        "nearest_downstream_overlap_bases": downstream.get("overlap_bases", ""),
        "next_action_hint": residual_neighborhood_action_hint(
            residual, transcript_row, upstream, downstream
        ),
    }


def parse_transcript_hits(value: str) -> list[dict[str, str]]:
    hits = []
    for item in split_multi(value):
        parts = item.rsplit(":", 2)
        if len(parts) != 3 or "-" not in parts[1]:
            continue
        start, end = parts[1].split("-", 1)
        hits.append(
            {
                "record": parts[0],
                "start": start,
                "end": end,
                "orientation": parts[2],
            }
        )
    return sorted(hits, key=lambda hit: (int(hit["start"]), int(hit["end"])))


def nearest_upstream_hit(
    hits: list[dict[str, str]], source_record: str, source_start: int
) -> dict[str, str]:
    candidates = [
        hit
        for hit in hits
        if hit["record"] != source_record and int(hit["start"]) < source_start
    ]
    if not candidates:
        return {}
    hit = max(candidates, key=lambda row: int(row["end"]))
    end = int(hit["end"])
    return {
        "record": hit["record"],
        "start": hit["start"],
        "end": hit["end"],
        "orientation": hit.get("orientation", ""),
        "gap_bases": str(max(source_start - end, 0)),
        "overlap_bases": str(max(end - source_start, 0)),
    }


def nearest_downstream_hit(
    hits: list[dict[str, str]], source_record: str, source_end: int
) -> dict[str, str]:
    candidates = [
        hit
        for hit in hits
        if hit["record"] != source_record and int(hit["end"]) > source_end
    ]
    if not candidates:
        return {}
    hit = min(candidates, key=lambda row: int(row["start"]))
    start = int(hit["start"])
    return {
        "record": hit["record"],
        "start": hit["start"],
        "end": hit["end"],
        "orientation": hit.get("orientation", ""),
        "gap_bases": str(max(start - source_end, 0)),
        "overlap_bases": str(max(source_end - start, 0)),
    }


def residual_neighborhood_action_hint(
    residual: dict[str, str],
    transcript_row: dict[str, str],
    upstream: dict[str, str],
    downstream: dict[str, str],
) -> str:
    side = residual.get("terminal_side", "")
    left_gap = int_or_zero(transcript_row.get("left_gap_bases", ""))
    right_gap = int_or_zero(transcript_row.get("right_gap_bases", ""))
    if side == "left" and left_gap > 0 and not upstream:
        return "terminal_left_gap_no_upstream_sibling"
    if side == "right" and right_gap > 0 and not downstream:
        return "terminal_right_gap_no_downstream_sibling"
    if downstream and int_or_zero(downstream.get("gap_bases", "")) > 0:
        return "downstream_sibling_gap_bridge_candidate"
    if upstream and int_or_zero(upstream.get("gap_bases", "")) > 0:
        return "upstream_sibling_gap_bridge_candidate"
    if upstream or downstream:
        return "overlapping_sibling_stitch_candidate"
    return "no_same_transcript_sibling"


def candidate_residual_next_stage_plan_rows(
    row: dict[str, str],
    case: Case,
    current_outdir: Path,
) -> list[dict[str, str]]:
    return [
        candidate_residual_next_stage_plan_row(
            row,
            case,
            current_outdir,
            "read_overlap_default",
            read_derived_target_tail=False,
        ),
        candidate_residual_next_stage_plan_row(
            row,
            case,
            current_outdir,
            "read_derived_target_tail",
            read_derived_target_tail=True,
        ),
    ]


def candidate_residual_next_stage_plan_row(
    row: dict[str, str],
    case: Case,
    current_outdir: Path,
    plan_variant: str,
    *,
    read_derived_target_tail: bool,
) -> dict[str, str]:
    paths = case_paths(current_outdir, case)
    source_record = row.get("next_stage_source_record", "")
    side = row.get("terminal_side", "")
    max_extension_bases = row.get("gap_remaining_bases", "")
    plan_dir = current_outdir / case.label / "residual_next_stage"
    stem = f"{row.get('candidate_id', 'candidate')}.{plan_variant}"
    out = plan_dir / f"{stem}.tsv"
    selected_out = plan_dir / f"{stem}.selected.tsv"
    summary_out = plan_dir / f"{stem}.summary.tsv"
    fasta_out = plan_dir / f"{stem}.fa"
    replay_out = (
        plan_dir / f"{stem}.replay.fa"
    )
    audit_out = plan_dir / f"{stem}.derived_target_audit.tsv"
    audit_summary_out = (
        plan_dir / f"{stem}.derived_target_audit.summary.tsv"
    )
    command = [
        sys.executable,
        str(SCRIPT_DIR / "materialize_terminal_read_overlap_extensions.py"),
        "--component-fasta",
        str(paths["materialized"]),
        "--left",
        str(case.reads_dir / "reads_1.fq"),
        "--right",
        str(case.reads_dir / "reads_2.fq"),
        "--label",
        case.label,
        "--source-record",
        source_record,
        "--side",
        side,
        "--max-extension-bases",
        max_extension_bases,
    ]
    if read_derived_target_tail:
        command.extend(
            [
                "--allow-terminal-target-tail-completion",
                "--derive-terminal-targets-from-read-kmers",
                "--max-terminal-target-tail-bases",
                max_extension_bases,
                "--max-unanchored-terminal-target-tail-bases",
                max_extension_bases,
                "--max-linear-unanchored-terminal-target-tail-bases",
                max_extension_bases,
                "--max-cap-stopped-unanchored-terminal-target-tail-bases",
                max_extension_bases,
                "--max-existing-extension-cap-stopped-unanchored-terminal-target-tail-bases",
                max_extension_bases,
                "--max-existing-extension-branch-stopped-unanchored-terminal-target-tail-bases",
                max_extension_bases,
                "--derived-terminal-target-audit-out",
                str(audit_out),
                "--derived-terminal-target-audit-summary-out",
                str(audit_summary_out),
            ]
        )
    command.extend(
        [
        "--out",
        str(out),
        "--selected-out",
        str(selected_out),
        "--summary-out",
        str(summary_out),
        "--fasta-out",
        str(fasta_out),
        "--replay-out",
        str(replay_out),
        ]
    )
    return {
        "label": row.get("label", ""),
        "candidate_id": row.get("candidate_id", ""),
        "plan_variant": plan_variant,
        "transcripts": row.get("transcripts", ""),
        "next_stage_hint": row.get("next_stage_hint", ""),
        "tool": "materialize_terminal_read_overlap_extensions.py",
        "component_fasta": str(paths["materialized"]),
        "left_reads": str(case.reads_dir / "reads_1.fq"),
        "right_reads": str(case.reads_dir / "reads_2.fq"),
        "source_record": source_record,
        "side": side,
        "max_extension_bases": max_extension_bases,
        "out": str(out),
        "selected_out": str(selected_out),
        "summary_out": str(summary_out),
        "fasta_out": str(fasta_out),
        "replay_out": str(replay_out),
        "command": " ".join(shell_quote(part) for part in command),
    }


def run_candidate_residual_next_stage_plan(plan_path: Path, summary_path: Path) -> None:
    rows = []
    for row in read_tsv(plan_path):
        command = shlex.split(row.get("command", ""))
        result = subprocess.run(command, check=True)
        rows.append(
            {
                "label": row.get("label", ""),
                "candidate_id": row.get("candidate_id", ""),
                "plan_variant": row.get("plan_variant", ""),
                "tool": row.get("tool", ""),
                "source_record": row.get("source_record", ""),
                "side": row.get("side", ""),
                "returncode": str(result.returncode),
                "candidate_rows": tool_summary_value(row, "candidate_rows"),
                "ready_rows": tool_summary_value(row, "ready_rows"),
                "derived_terminal_target_tail_rows": tool_summary_value(
                    row, "derived_terminal_target_tail_rows"
                ),
                "selected_derived_terminal_target_tail_rows": tool_summary_value(
                    row, "selected_derived_terminal_target_tail_rows"
                ),
                "selected_terminal_target_tail_completion_rows": tool_summary_value(
                    row, "selected_terminal_target_tail_completion_rows"
                ),
                "selected_terminal_target_tail_completion_bases": tool_summary_value(
                    row, "selected_terminal_target_tail_completion_bases"
                ),
                "selected_rows": str(
                    count_tsv_data_rows(Path(row.get("selected_out", "")))
                ),
                "replay_records": str(
                    count_fasta_records(Path(row.get("replay_out", "")))
                ),
                "out": row.get("out", ""),
                "selected_out": row.get("selected_out", ""),
                "summary_out": row.get("summary_out", ""),
                "fasta_out": row.get("fasta_out", ""),
                "replay_out": row.get("replay_out", ""),
            }
        )
    write_tsv(summary_path, rows, CANDIDATE_RESIDUAL_NEXT_STAGE_RUN_FIELDS)


def run_candidate_residual_read_overhang_replay(
    plan_path: Path,
    cases: list[Case],
    current_outdir: Path,
    eval_k: int,
    args: argparse.Namespace,
) -> None:
    plan_rows = read_tsv(plan_path)
    plan_fields = (
        list(plan_rows[0])
        if plan_rows
        else CANDIDATE_RESIDUAL_COMPONENT_RECOVERY_PLAN_FIELDS
    )
    for case in cases:
        paths = case_paths(current_outdir, case)
        case_rows = [row for row in plan_rows if row.get("label", "") == case.label]
        write_tsv(paths["residual_read_overhang_plan"], case_rows, plan_fields)
        command = build_residual_read_overhang_command(case, paths, args)
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)
        command = build_eval_for_assembly_command(
            case,
            paths["residual_read_overhang"],
            paths["residual_read_overhang_eval"],
            paths["residual_read_overhang_per_record"],
            paths["residual_read_overhang_per_transcript"],
            eval_k,
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)


def promote_candidate_residual_read_overhang_replay(
    cases: list[Case],
    current_outdir: Path,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        shutil.copyfile(paths["residual_read_overhang"], paths["materialized"])
        shutil.copyfile(paths["residual_read_overhang_eval"], paths["eval"])
        shutil.copyfile(paths["residual_read_overhang_per_record"], paths["per_record"])
        shutil.copyfile(
            paths["residual_read_overhang_per_transcript"],
            paths["per_transcript"],
        )


def write_direct_terminal_partial_read_overhang_plans(
    cases: list[Case],
    current_outdir: Path,
    args: argparse.Namespace,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        transcripts = read_transcripts(paths["per_transcript"])
        rows = direct_terminal_partial_read_overhang_plan_rows(
            case.label,
            transcripts,
            args.direct_terminal_partial_read_overhang_min_interval_coverage,
            allow_terminal_kmer_extend_sources=(
                args.direct_terminal_partial_read_overhang_allow_terminal_kmer_extend_sources
            ),
        )
        write_tsv(
            paths["direct_terminal_partial_read_overhang_plan"],
            rows,
            DIRECT_TERMINAL_PARTIAL_READ_OVERHANG_PLAN_FIELDS,
        )


def direct_terminal_partial_read_overhang_plan_rows(
    label: str,
    transcripts: dict[str, dict[str, str]],
    min_interval_coverage: float,
    *,
    allow_terminal_kmer_extend_sources: bool,
) -> list[dict[str, str]]:
    rows = []
    for transcript, row in sorted(transcripts.items()):
        if row.get("status", "") != "partial":
            continue
        action = row.get("partial_completion_action", "")
        if action not in {"extend_left", "extend_right"}:
            continue
        coverage = float(row.get("interval_coverage", "0") or "0")
        if coverage < min_interval_coverage:
            continue
        source = terminal_partial_source_record(row, action)
        if not source:
            continue
        if not allow_terminal_kmer_extend_sources and "|terminal_kmer_extend|" in source:
            continue
        rows.append(
            {
                "label": label,
                "candidate_id": f"direct_terminal_overhang_{transcript}",
                "transcripts": transcript,
                "source_record": source,
                "terminal_side": "left" if action == "extend_left" else "right",
                "interval_coverage": format_float(coverage),
                "partial_completion_action": action,
            }
        )
    return rows


def terminal_partial_source_record(row: dict[str, str], action: str) -> str:
    hits = parse_transcript_hits(row.get("hits", ""))
    if not hits:
        return ""
    if action == "extend_left":
        return min(hits, key=lambda hit: (int(hit["start"]), int(hit["end"]))).get(
            "record", ""
        )
    return max(hits, key=lambda hit: (int(hit["end"]), -int(hit["start"]))).get(
        "record", ""
    )


def run_direct_terminal_partial_read_overhang_replay(
    cases: list[Case],
    current_outdir: Path,
    eval_k: int,
    args: argparse.Namespace,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        command = build_direct_terminal_partial_read_overhang_command(
            case, paths, args
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)
        command = build_eval_for_assembly_command(
            case,
            paths["direct_terminal_partial_read_overhang"],
            paths["direct_terminal_partial_read_overhang_eval"],
            paths["direct_terminal_partial_read_overhang_per_record"],
            paths["direct_terminal_partial_read_overhang_per_transcript"],
            eval_k,
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)


def build_direct_terminal_partial_read_overhang_command(
    case: Case,
    paths: dict[str, Path],
    args: argparse.Namespace,
) -> list[str]:
    return [
        sys.executable,
        str(READ_OVERHANG_SCRIPT),
        "--plan",
        str(paths["direct_terminal_partial_read_overhang_plan"]),
        "--assembly",
        str(paths["materialized"]),
        "--left",
        str(case.reads_dir / "reads_1.fq"),
        "--right",
        str(case.reads_dir / "reads_2.fq"),
        "--out",
        str(paths["direct_terminal_partial_read_overhang"]),
        "--applied-out",
        str(paths["direct_terminal_partial_read_overhang_applied"]),
        "--summary-out",
        str(paths["direct_terminal_partial_read_overhang_summary"]),
        "--overhang-audit-out",
        str(paths["direct_terminal_partial_read_overhang_audit"]),
        "--replay-record-prefix",
        "direct_terminal_partial_read_overhang",
        "--min-anchor-bases",
        str(args.candidate_residual_read_overhang_min_anchor_bases),
        "--min-added-bases",
        str(args.candidate_residual_read_overhang_min_added_bases),
        "--min-support",
        str(args.candidate_residual_read_overhang_min_support),
        "--max-added-bases",
        str(args.candidate_residual_read_overhang_max_added_bases),
        "--mate-source-k",
        str(args.candidate_residual_read_overhang_mate_source_k),
        "--min-support-margin",
        str(args.candidate_residual_read_overhang_min_support_margin),
    ] + (
        ["--require-mate-source-kmer-support"]
        if args.candidate_residual_read_overhang_require_mate_source_kmer_support
        else []
    ) + (
        ["--require-unique-overhang"]
        if args.candidate_residual_read_overhang_require_unique_overhang
        else []
    ) + (
        ["--allow-nested-overhang-family"]
        if args.direct_terminal_partial_read_overhang_allow_nested_overhang_family
        else []
    ) + (
        [
            "--min-nested-overhang-family-support",
            str(
                args.direct_terminal_partial_read_overhang_min_nested_overhang_family_support
            ),
            "--nested-overhang-family-max-mismatches",
            str(
                args.direct_terminal_partial_read_overhang_nested_overhang_family_max_mismatches
            ),
        ]
        if args.direct_terminal_partial_read_overhang_allow_nested_overhang_family
        else []
    ) + (
        ["--nested-overhang-family-top-support-only"]
        if (
            args.direct_terminal_partial_read_overhang_allow_nested_overhang_family
            and args.direct_terminal_partial_read_overhang_nested_overhang_family_top_support_only
        )
        else []
    )


def build_read_overhang_command(
    case: Case,
    *,
    plan: Path,
    assembly: Path,
    out: Path,
    applied_out: Path,
    summary_out: Path,
    audit_out: Path,
    replay_record_prefix: str,
    args: argparse.Namespace,
    min_nested_overhang_family_support: int | None = None,
) -> list[str]:
    return [
        sys.executable,
        str(READ_OVERHANG_SCRIPT),
        "--plan",
        str(plan),
        "--assembly",
        str(assembly),
        "--left",
        str(case.reads_dir / "reads_1.fq"),
        "--right",
        str(case.reads_dir / "reads_2.fq"),
        "--out",
        str(out),
        "--applied-out",
        str(applied_out),
        "--summary-out",
        str(summary_out),
        "--overhang-audit-out",
        str(audit_out),
        "--replay-record-prefix",
        replay_record_prefix,
        "--min-anchor-bases",
        str(args.candidate_residual_read_overhang_min_anchor_bases),
        "--min-added-bases",
        str(args.candidate_residual_read_overhang_min_added_bases),
        "--min-support",
        str(args.candidate_residual_read_overhang_min_support),
        "--max-added-bases",
        str(args.candidate_residual_read_overhang_max_added_bases),
        "--mate-source-k",
        str(args.candidate_residual_read_overhang_mate_source_k),
        "--min-support-margin",
        str(args.candidate_residual_read_overhang_min_support_margin),
    ] + (
        ["--require-mate-source-kmer-support"]
        if args.candidate_residual_read_overhang_require_mate_source_kmer_support
        else []
    ) + (
        ["--require-unique-overhang"]
        if args.candidate_residual_read_overhang_require_unique_overhang
        else []
    ) + (
        ["--allow-nested-overhang-family"]
        if args.direct_terminal_partial_read_overhang_allow_nested_overhang_family
        else []
    ) + (
        [
            "--min-nested-overhang-family-support",
            str(
                min_nested_overhang_family_support
                if min_nested_overhang_family_support is not None
                else args.direct_terminal_partial_read_overhang_min_nested_overhang_family_support
            ),
            "--nested-overhang-family-max-mismatches",
            str(
                args.direct_terminal_partial_read_overhang_nested_overhang_family_max_mismatches
            ),
        ]
        if args.direct_terminal_partial_read_overhang_allow_nested_overhang_family
        else []
    ) + (
        ["--nested-overhang-family-top-support-only"]
        if (
            args.direct_terminal_partial_read_overhang_allow_nested_overhang_family
            and args.direct_terminal_partial_read_overhang_nested_overhang_family_top_support_only
        )
        else []
    )


def write_direct_terminal_partial_gap_bridge_plans(
    cases: list[Case],
    current_outdir: Path,
) -> None:
    worklist_rows = read_tsv(
        current_outdir / "direct_terminal_partial_near_full_gap_worklist.tsv"
    )
    for case in cases:
        paths = case_paths(current_outdir, case)
        rows = [
            direct_terminal_partial_gap_bridge_plan_row(row)
            for row in worklist_rows
            if row.get("label", "") == case.label
        ]
        write_tsv(
            paths["direct_terminal_partial_gap_bridge_plan"],
            rows,
            DIRECT_TERMINAL_PARTIAL_GAP_BRIDGE_PLAN_FIELDS,
        )


def direct_terminal_partial_gap_bridge_plan_row(row: dict[str, str]) -> dict[str, str]:
    side = row.get("partial_missing_side", "")
    return {
        "label": row.get("label", ""),
        "candidate_id": f"direct_gap_bridge_{row.get('transcript', '')}",
        "transcripts": row.get("transcript", ""),
        "source_record": row.get("best_kmer_record", "") or row.get("replay_record", ""),
        "terminal_side": side if side in {"left", "right"} else "",
        "interval_coverage": row.get("interval_coverage", ""),
        "partial_completion_action": (
            f"extend_{side}" if side in {"left", "right"} else "extend_residual_gap"
        ),
        "bridge_source": row.get("candidate_id", ""),
        "largest_gap_bases": row.get("largest_gap_bases", ""),
    }


def run_direct_terminal_partial_gap_bridge_replay(
    cases: list[Case],
    current_outdir: Path,
    eval_k: int,
    args: argparse.Namespace,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        command = build_direct_terminal_partial_gap_bridge_command(case, paths, args)
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)
        command = build_eval_for_assembly_command(
            case,
            paths["direct_terminal_partial_gap_bridge"],
            paths["direct_terminal_partial_gap_bridge_eval"],
            paths["direct_terminal_partial_gap_bridge_per_record"],
            paths["direct_terminal_partial_gap_bridge_per_transcript"],
            eval_k,
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)


def build_direct_terminal_partial_gap_bridge_command(
    case: Case,
    paths: dict[str, Path],
    args: argparse.Namespace,
) -> list[str]:
    return [
        sys.executable,
        str(READ_OVERHANG_SCRIPT),
        "--plan",
        str(paths["direct_terminal_partial_gap_bridge_plan"]),
        "--assembly",
        str(paths["direct_terminal_partial_read_overhang"]),
        "--left",
        str(case.reads_dir / "reads_1.fq"),
        "--right",
        str(case.reads_dir / "reads_2.fq"),
        "--out",
        str(paths["direct_terminal_partial_gap_bridge"]),
        "--applied-out",
        str(paths["direct_terminal_partial_gap_bridge_applied"]),
        "--summary-out",
        str(paths["direct_terminal_partial_gap_bridge_summary"]),
        "--overhang-audit-out",
        str(paths["direct_terminal_partial_gap_bridge_audit"]),
        "--replay-record-prefix",
        "direct_terminal_partial_gap_bridge",
        "--min-anchor-bases",
        str(args.candidate_residual_read_overhang_min_anchor_bases),
        "--min-added-bases",
        str(args.candidate_residual_read_overhang_min_added_bases),
        "--min-support",
        str(args.candidate_residual_read_overhang_min_support),
        "--max-added-bases",
        str(args.candidate_residual_read_overhang_max_added_bases),
        "--mate-source-k",
        str(args.candidate_residual_read_overhang_mate_source_k),
        "--min-support-margin",
        str(args.candidate_residual_read_overhang_min_support_margin),
    ] + (
        ["--require-mate-source-kmer-support"]
        if args.candidate_residual_read_overhang_require_mate_source_kmer_support
        else []
    ) + (
        ["--require-unique-overhang"]
        if args.candidate_residual_read_overhang_require_unique_overhang
        else []
    ) + (
        ["--allow-nested-overhang-family"]
        if args.direct_terminal_partial_read_overhang_allow_nested_overhang_family
        else []
    ) + (
        [
            "--min-nested-overhang-family-support",
            str(
                args.direct_terminal_partial_read_overhang_min_nested_overhang_family_support
            ),
            "--nested-overhang-family-max-mismatches",
            str(
                args.direct_terminal_partial_read_overhang_nested_overhang_family_max_mismatches
            ),
        ]
        if args.direct_terminal_partial_read_overhang_allow_nested_overhang_family
        else []
    ) + (
        ["--nested-overhang-family-top-support-only"]
        if (
            args.direct_terminal_partial_read_overhang_allow_nested_overhang_family
            and args.direct_terminal_partial_read_overhang_nested_overhang_family_top_support_only
        )
        else []
    )


def promote_direct_terminal_partial_gap_bridge_replay(
    cases: list[Case],
    current_outdir: Path,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        shutil.copyfile(paths["direct_terminal_partial_gap_bridge"], paths["materialized"])
        shutil.copyfile(paths["direct_terminal_partial_gap_bridge_eval"], paths["eval"])
        shutil.copyfile(
            paths["direct_terminal_partial_gap_bridge_per_record"],
            paths["per_record"],
        )
        shutil.copyfile(
            paths["direct_terminal_partial_gap_bridge_per_transcript"],
            paths["per_transcript"],
        )


def write_direct_terminal_partial_post_bridge_gap_bridge_plans(
    cases: list[Case],
    current_outdir: Path,
    args: argparse.Namespace,
) -> None:
    worklist_rows = read_tsv(
        current_outdir / "direct_terminal_partial_post_bridge_near_full_worklist.tsv"
    )
    for case in cases:
        paths = case_paths(current_outdir, case)
        rows = []
        rejects = []
        for row in worklist_rows:
            if row.get("label", "") != case.label:
                continue
            if row.get("partial_missing_side", "") not in {"left", "right"}:
                continue
            if (
                not args.direct_terminal_partial_post_bridge_gap_bridge_allow_terminal_kmer_extend_sources
                and terminal_kmer_extend_source(row.get("best_kmer_record", ""))
            ):
                rejects.append(
                    direct_terminal_partial_post_bridge_gap_bridge_reject_row(
                        row,
                        "terminal_kmer_extend_source_disallowed",
                    )
                )
                continue
            rows.append(direct_terminal_partial_post_bridge_gap_bridge_plan_row(row))
        write_tsv(
            paths["direct_terminal_partial_post_bridge_gap_bridge_plan"],
            rows,
            DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_GAP_BRIDGE_PLAN_FIELDS,
        )
        write_tsv(
            paths["direct_terminal_partial_post_bridge_gap_bridge_reject"],
            rejects,
            DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_GAP_BRIDGE_REJECT_FIELDS,
        )


def direct_terminal_partial_post_bridge_gap_bridge_plan_row(
    row: dict[str, str],
) -> dict[str, str]:
    side = row.get("partial_missing_side", "")
    return {
        "label": row.get("label", ""),
        "candidate_id": f"direct_post_bridge_gap_bridge_{row.get('transcript', '')}",
        "transcripts": row.get("transcript", ""),
        "source_record": row.get("best_kmer_record", ""),
        "terminal_side": side if side in {"left", "right"} else "",
        "interval_coverage": row.get("interval_coverage", ""),
        "partial_completion_action": (
            f"extend_{side}" if side in {"left", "right"} else "extend_residual_gap"
        ),
        "bridge_source": row.get("next_stage_action", ""),
        "largest_gap_bases": row.get("largest_gap_bases", ""),
    }


def direct_terminal_partial_post_bridge_gap_bridge_reject_row(
    row: dict[str, str],
    reason: str,
) -> dict[str, str]:
    side = row.get("partial_missing_side", "")
    return {
        "label": row.get("label", ""),
        "candidate_id": f"direct_post_bridge_gap_bridge_{row.get('transcript', '')}",
        "transcripts": row.get("transcript", ""),
        "source_record": row.get("best_kmer_record", ""),
        "terminal_side": side if side in {"left", "right"} else "",
        "interval_coverage": row.get("interval_coverage", ""),
        "bridge_source": row.get("next_stage_action", ""),
        "largest_gap_bases": row.get("largest_gap_bases", ""),
        "reject_reason": reason,
    }


def terminal_kmer_extend_source(record: str) -> bool:
    return "|terminal_kmer_extend|" in record


def run_direct_terminal_partial_post_bridge_gap_bridge_replay(
    cases: list[Case],
    current_outdir: Path,
    eval_k: int,
    args: argparse.Namespace,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        command = build_direct_terminal_partial_post_bridge_gap_bridge_command(
            case,
            paths,
            args,
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)
        command = build_eval_for_assembly_command(
            case,
            paths["direct_terminal_partial_post_bridge_gap_bridge"],
            paths["direct_terminal_partial_post_bridge_gap_bridge_eval"],
            paths["direct_terminal_partial_post_bridge_gap_bridge_per_record"],
            paths["direct_terminal_partial_post_bridge_gap_bridge_per_transcript"],
            eval_k,
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)


def build_direct_terminal_partial_post_bridge_gap_bridge_command(
    case: Case,
    paths: dict[str, Path],
    args: argparse.Namespace,
) -> list[str]:
    return build_read_overhang_command(
        case,
        plan=paths["direct_terminal_partial_post_bridge_gap_bridge_plan"],
        assembly=paths["direct_terminal_partial_gap_bridge"],
        out=paths["direct_terminal_partial_post_bridge_gap_bridge"],
        applied_out=paths["direct_terminal_partial_post_bridge_gap_bridge_applied"],
        summary_out=paths["direct_terminal_partial_post_bridge_gap_bridge_summary"],
        audit_out=paths["direct_terminal_partial_post_bridge_gap_bridge_audit"],
        replay_record_prefix="direct_terminal_partial_post_bridge_gap_bridge",
        args=args,
        min_nested_overhang_family_support=(
            args.direct_terminal_partial_post_bridge_gap_bridge_min_nested_overhang_family_support
        ),
    )


def promote_direct_terminal_partial_post_bridge_gap_bridge_replay(
    cases: list[Case],
    current_outdir: Path,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        shutil.copyfile(
            paths["direct_terminal_partial_post_bridge_gap_bridge"],
            paths["materialized"],
        )
        shutil.copyfile(
            paths["direct_terminal_partial_post_bridge_gap_bridge_eval"],
            paths["eval"],
        )
        shutil.copyfile(
            paths["direct_terminal_partial_post_bridge_gap_bridge_per_record"],
            paths["per_record"],
        )
        shutil.copyfile(
            paths["direct_terminal_partial_post_bridge_gap_bridge_per_transcript"],
            paths["per_transcript"],
        )


def promote_direct_terminal_partial_post_bridge_mixed_stitch_replay(
    cases: list[Case],
    current_outdir: Path,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        shutil.copyfile(
            paths["direct_terminal_partial_post_bridge_mixed_stitch"],
            paths["materialized"],
        )
        shutil.copyfile(
            paths["direct_terminal_partial_post_bridge_mixed_stitch_eval"],
            paths["eval"],
        )
        shutil.copyfile(
            paths["direct_terminal_partial_post_bridge_mixed_stitch_per_record"],
            paths["per_record"],
        )
        shutil.copyfile(
            paths["direct_terminal_partial_post_bridge_mixed_stitch_per_transcript"],
            paths["per_transcript"],
        )


def promote_direct_terminal_partial_post_bridge_mixed_gap_bridge_replay(
    cases: list[Case],
    current_outdir: Path,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        shutil.copyfile(
            paths["direct_terminal_partial_post_bridge_mixed_gap_bridge"],
            paths["materialized"],
        )
        shutil.copyfile(
            paths["direct_terminal_partial_post_bridge_mixed_gap_bridge_eval"],
            paths["eval"],
        )
        shutil.copyfile(
            paths["direct_terminal_partial_post_bridge_mixed_gap_bridge_per_record"],
            paths["per_record"],
        )
        shutil.copyfile(
            paths["direct_terminal_partial_post_bridge_mixed_gap_bridge_per_transcript"],
            paths["per_transcript"],
        )


def promote_full_kmer_internal_interval_stitch_replay(
    cases: list[Case],
    current_outdir: Path,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        shutil.copyfile(
            paths["full_kmer_internal_interval_stitch"],
            paths["materialized"],
        )
        shutil.copyfile(
            paths["full_kmer_internal_interval_stitch_eval"],
            paths["eval"],
        )
        shutil.copyfile(
            paths["full_kmer_internal_interval_stitch_per_record"],
            paths["per_record"],
        )
        shutil.copyfile(
            paths["full_kmer_internal_interval_stitch_per_transcript"],
            paths["per_transcript"],
        )


def promote_full_kmer_internal_interval_gap_bridge_replay(
    cases: list[Case],
    current_outdir: Path,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        shutil.copyfile(
            paths["full_kmer_internal_interval_gap_bridge"],
            paths["materialized"],
        )
        shutil.copyfile(
            paths["full_kmer_internal_interval_gap_bridge_eval"],
            paths["eval"],
        )
        shutil.copyfile(
            paths["full_kmer_internal_interval_gap_bridge_per_record"],
            paths["per_record"],
        )
        shutil.copyfile(
            paths["full_kmer_internal_interval_gap_bridge_per_transcript"],
            paths["per_transcript"],
        )


def promote_direct_terminal_partial_read_overhang_replay(
    cases: list[Case],
    current_outdir: Path,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        shutil.copyfile(
            paths["direct_terminal_partial_read_overhang"], paths["materialized"]
        )
        shutil.copyfile(paths["direct_terminal_partial_read_overhang_eval"], paths["eval"])
        shutil.copyfile(
            paths["direct_terminal_partial_read_overhang_per_record"],
            paths["per_record"],
        )
        shutil.copyfile(
            paths["direct_terminal_partial_read_overhang_per_transcript"],
            paths["per_transcript"],
        )


def filter_direct_terminal_partial_read_overhang_replay(
    cases: list[Case],
    current_outdir: Path,
    eval_k: int,
    filter_mode: str,
    coverage_gain_max_post_gap: int | None = None,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        filtered_rows = direct_terminal_partial_read_overhang_filtered_rows(
            paths,
            filter_mode,
            coverage_gain_max_post_gap,
        )
        write_tsv(
            paths["direct_terminal_partial_read_overhang_applied"],
            filtered_rows,
            list(filtered_rows[0].keys()) if filtered_rows else [],
        )
        rejected_records = rejected_replay_records(filtered_rows)
        records = [
            record
            for record in read_fasta_records(paths["direct_terminal_partial_read_overhang"])
            if fasta_record_name(record[0]) not in rejected_records
        ]
        write_fasta_records(paths["direct_terminal_partial_read_overhang"], records)
        command = build_eval_for_assembly_command(
            case,
            paths["direct_terminal_partial_read_overhang"],
            paths["direct_terminal_partial_read_overhang_eval"],
            paths["direct_terminal_partial_read_overhang_per_record"],
            paths["direct_terminal_partial_read_overhang_per_transcript"],
            eval_k,
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)


def direct_terminal_partial_read_overhang_filtered_rows(
    paths: dict[str, Path],
    filter_mode: str = "any-effect",
    coverage_gain_max_post_gap: int | None = None,
) -> list[dict[str, str]]:
    base_transcripts = read_transcripts(paths["per_transcript"])
    post_transcripts = read_transcripts(
        paths["direct_terminal_partial_read_overhang_per_transcript"]
    )
    rows = read_tsv(paths["direct_terminal_partial_read_overhang_applied"])
    filtered = []
    for row in rows:
        out = dict(row)
        effect = direct_overhang_row_transcript_effect(
            row,
            base_transcripts,
            post_transcripts,
        )
        out["direct_filter_effect_class"] = str(effect["effect_class"])
        out["direct_filter_status_delta"] = str(effect["status_delta"])
        out["direct_filter_delta_covered_bases"] = str(effect["delta_covered_bases"])
        out["direct_filter_largest_gap_reduction_bases"] = str(
            effect["largest_gap_reduction_bases"]
        )
        out["direct_filter_post_status_counts"] = str(effect["post_status_counts"])
        out["direct_filter_max_post_largest_gap_bases"] = str(
            effect["max_post_largest_gap_bases"]
        )
        if row.get("status", "") == "applied" and not direct_overhang_effect_passes_filter(
            effect,
            filter_mode,
            coverage_gain_max_post_gap,
        ):
            out["status"] = "filtered_no_transcript_effect"
        filtered.append(out)
    return filtered


def direct_overhang_row_transcript_effect(
    row: dict[str, str],
    base_transcripts: dict[str, dict[str, str]],
    post_transcripts: dict[str, dict[str, str]],
):
    status_delta_counts: Counter[str] = Counter()
    full_plus_gain = 0
    partial_or_full_gain = 0
    total_delta_covered_bases = 0
    total_largest_gap_reduction_bases = 0
    post_status_counts: Counter[str] = Counter()
    post_largest_gap_bases: list[int] = []
    for transcript in split_multi(row.get("transcripts", "")):
        baseline = base_transcripts.get(transcript, {})
        post = post_transcripts.get(transcript, {})
        if not baseline or not post:
            continue
        baseline_status = baseline.get("status", "")
        post_status = post.get("status", "")
        status_delta_counts[status_delta(baseline_status, post_status)] += 1
        post_status_counts[post_status] += 1
        post_largest_gap_bases.append(int_or_zero(post.get("largest_gap_bases", "")))
        if not_full_plus(baseline.get("status", "")) and is_full_plus(
            post.get("status", "")
        ):
            full_plus_gain += 1
        if not_partial_or_full(baseline.get("status", "")) and is_partial_or_full(
            post.get("status", "")
        ):
            partial_or_full_gain += 1
        covered_delta = int_or_zero(
            delta_int(
                baseline.get("covered_bases", ""),
                post.get("covered_bases", ""),
            )
        )
        total_delta_covered_bases += covered_delta
        gap_reduction = -int_or_zero(
            delta_int(
                baseline.get("largest_gap_bases", ""),
                post.get("largest_gap_bases", ""),
            )
        )
        total_largest_gap_reduction_bases += gap_reduction
    return {
        "effect_class": candidate_effect_class(
            full_plus_gain,
            partial_or_full_gain,
            total_delta_covered_bases,
            total_largest_gap_reduction_bases,
        ),
        "status_delta": counter_text(status_delta_counts),
        "full_plus_gain": full_plus_gain,
        "partial_or_full_gain": partial_or_full_gain,
        "delta_covered_bases": total_delta_covered_bases,
        "largest_gap_reduction_bases": total_largest_gap_reduction_bases,
        "post_status_counts": counter_text(post_status_counts),
        "max_post_largest_gap_bases": max(post_largest_gap_bases, default=0),
    }


def direct_overhang_effect_passes_filter(
    effect,
    filter_mode: str,
    coverage_gain_max_post_gap: int | None = None,
) -> bool:
    if filter_mode == "full-plus":
        if (
            coverage_gain_max_post_gap is not None
            and effect["effect_class"] == "coverage_gain"
            and int(effect["max_post_largest_gap_bases"]) <= coverage_gain_max_post_gap
        ):
            return True
        return int(effect["full_plus_gain"]) > 0
    return effect["effect_class"] != "no_measured_effect"


def rejected_replay_records(rows: list[dict[str, str]]) -> set[str]:
    return {
        row.get("replay_record", "")
        for row in rows
        if row.get("replay_record", "")
        and row.get("status", "") == "filtered_no_transcript_effect"
    }


def fasta_record_name(header: str) -> str:
    return header.split()[0] if header.split() else header


def safe_identifier(value: str) -> str:
    cleaned = "".join(
        char if char.isalnum() or char in "._-" else "_" for char in value
    )
    return cleaned.strip("_") or "unknown"


def write_direct_terminal_partial_read_overhang_summary(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
) -> None:
    rows = []
    totals = {
        "label": "total",
        "plan_rows": 0,
        "eligible_rows": 0,
        "applied_rows": 0,
        "appended_records": 0,
        "appended_bases": 0,
        "unique_overhang_rows": 0,
        "mate_source_supported_rows": 0,
        "applied_transcripts": 0,
        "full_plus_gain": 0,
        "partial_or_full_gain": 0,
        "total_delta_covered_bases": 0,
        "total_largest_gap_reduction_bases": 0,
        "direct_filter_delta_covered_bases": 0,
        "direct_filter_largest_gap_reduction_bases": 0,
    }
    risk_counts: Counter[str] = Counter()
    status_counts: Counter[str] = Counter()
    status_delta_counts: Counter[str] = Counter()
    filter_effect_counts: Counter[str] = Counter()
    filter_status_delta_counts: Counter[str] = Counter()
    max_post_largest_gap_bases = 0
    for case in cases:
        row = direct_terminal_partial_read_overhang_summary_row(
            case_paths(current_outdir, case)
        )
        rows.append(row)
        for field in totals:
            if field == "label":
                continue
            totals[field] += int(row.get(field, "0") or "0")
        risk_counts.update(parse_counter_text(row.get("risk_class_counts", "")))
        status_counts.update(parse_counter_text(row.get("status_counts", "")))
        status_delta_counts.update(
            parse_counter_text(row.get("transcript_status_deltas", ""))
        )
        filter_effect_counts.update(
            parse_counter_text(row.get("direct_filter_effect_class_counts", ""))
        )
        filter_status_delta_counts.update(
            parse_counter_text(row.get("direct_filter_status_delta_counts", ""))
        )
        max_post_largest_gap_bases = max(
            max_post_largest_gap_bases,
            int(row.get("direct_filter_max_post_largest_gap_bases", "0") or "0"),
        )
    total_row = {field: str(value) for field, value in totals.items()}
    total_row["risk_class_counts"] = counter_text(risk_counts)
    total_row["status_counts"] = counter_text(status_counts)
    total_row["transcript_status_deltas"] = counter_text(status_delta_counts)
    total_row["direct_filter_effect_class_counts"] = counter_text(filter_effect_counts)
    total_row["direct_filter_status_delta_counts"] = counter_text(
        filter_status_delta_counts
    )
    total_row["direct_filter_max_post_largest_gap_bases"] = str(
        max_post_largest_gap_bases
    )
    rows.append(total_row)
    write_tsv(path, rows, DIRECT_TERMINAL_PARTIAL_READ_OVERHANG_SUMMARY_FIELDS)


def direct_terminal_partial_read_overhang_summary_row(
    paths: dict[str, Path],
) -> dict[str, str]:
    summary = read_single_tsv(paths["direct_terminal_partial_read_overhang_summary"])
    applied = read_tsv(paths["direct_terminal_partial_read_overhang_applied"])
    transcript_effect = direct_terminal_partial_read_overhang_transcript_effect(
        paths,
        applied,
    )
    return {
        "label": paths["dir"].name,
        "plan_rows": summary.get("plan_rows", "0"),
        "eligible_rows": summary.get("eligible_rows", "0"),
        "applied_rows": str(sum(1 for row in applied if row.get("status") == "applied")),
        "appended_records": str(direct_applied_fasta_record_count(paths, applied)),
        "appended_bases": str(direct_applied_fasta_bases(paths, applied)),
        "unique_overhang_rows": summary.get("unique_overhang_rows", "0"),
        "mate_source_supported_rows": summary.get("mate_source_supported_rows", "0"),
        "applied_transcripts": str(transcript_effect["applied_transcripts"]),
        "full_plus_gain": str(transcript_effect["full_plus_gain"]),
        "partial_or_full_gain": str(transcript_effect["partial_or_full_gain"]),
        "total_delta_covered_bases": str(
            transcript_effect["total_delta_covered_bases"]
        ),
        "total_largest_gap_reduction_bases": str(
            transcript_effect["total_largest_gap_reduction_bases"]
        ),
        "risk_class_counts": summary.get("risk_class_counts", ""),
        "status_counts": counter_text(
            Counter(row.get("status", "") for row in applied)
        ),
        "transcript_status_deltas": counter_text(
            transcript_effect["status_delta_counts"]
        ),
        "direct_filter_effect_class_counts": counter_text(
            Counter(
                row.get("direct_filter_effect_class", "")
                for row in applied
                if row.get("direct_filter_effect_class", "")
            )
        ),
        "direct_filter_status_delta_counts": counter_text(
            parse_filter_status_delta_counts(applied)
        ),
        "direct_filter_delta_covered_bases": str(
            sum(
                int(row.get("direct_filter_delta_covered_bases", "0") or "0")
                for row in applied
            )
        ),
        "direct_filter_largest_gap_reduction_bases": str(
            sum(
                int(
                    row.get("direct_filter_largest_gap_reduction_bases", "0") or "0"
                )
                for row in applied
            )
        ),
        "direct_filter_max_post_largest_gap_bases": str(
            max(
                (
                    int(row.get("direct_filter_max_post_largest_gap_bases", "0") or "0")
                    for row in applied
                ),
                default=0,
            )
        ),
    }


def parse_filter_status_delta_counts(rows: list[dict[str, str]]) -> Counter[str]:
    counts: Counter[str] = Counter()
    for row in rows:
        counts.update(parse_counter_text(row.get("direct_filter_status_delta", "")))
    return counts


def write_direct_terminal_partial_near_full_gap_worklist(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    max_gap_bases: int,
) -> None:
    rows = []
    for case in cases:
        rows.extend(
            direct_terminal_partial_near_full_gap_worklist_rows(
                case_paths(current_outdir, case),
                max_gap_bases,
            )
        )
    write_tsv(path, rows, DIRECT_TERMINAL_PARTIAL_NEAR_FULL_GAP_WORKLIST_FIELDS)


def direct_terminal_partial_near_full_gap_worklist_rows(
    paths: dict[str, Path],
    max_gap_bases: int,
) -> list[dict[str, str]]:
    transcripts = read_transcripts(
        paths["direct_terminal_partial_read_overhang_per_transcript"]
    )
    rows = []
    for applied in read_tsv(paths["direct_terminal_partial_read_overhang_applied"]):
        if applied.get("status", "") != "applied":
            continue
        if applied.get("direct_filter_effect_class", "") != "coverage_gain":
            continue
        for transcript in split_multi(applied.get("transcripts", "")):
            transcript_row = transcripts.get(transcript, {})
            if not transcript_row:
                continue
            if is_full_plus(transcript_row.get("status", "")):
                continue
            largest_gap = int_or_zero(transcript_row.get("largest_gap_bases", ""))
            if largest_gap <= 0 or largest_gap > max_gap_bases:
                continue
            rows.append(
                direct_terminal_partial_near_full_gap_worklist_row(
                    paths,
                    applied,
                    transcript,
                    transcript_row,
                )
            )
    return rows


def direct_terminal_partial_near_full_gap_worklist_row(
    paths: dict[str, Path],
    applied: dict[str, str],
    transcript: str,
    transcript_row: dict[str, str],
) -> dict[str, str]:
    missing_side = transcript_row.get("partial_missing_side", "")
    return {
        "label": paths["dir"].name,
        "candidate_id": applied.get("candidate_id", ""),
        "transcript": transcript,
        "status": transcript_row.get("status", ""),
        "partial_completion_class": transcript_row.get("partial_completion_class", ""),
        "partial_missing_side": missing_side,
        "source_record": applied.get("source_record", ""),
        "replay_record": applied.get("replay_record", ""),
        "best_kmer_record": transcript_row.get("best_kmer_record", ""),
        "interval_coverage": transcript_row.get("interval_coverage", ""),
        "covered_bases": transcript_row.get("covered_bases", ""),
        "uncovered_bases": transcript_row.get("uncovered_bases", ""),
        "left_gap_bases": transcript_row.get("left_gap_bases", ""),
        "right_gap_bases": transcript_row.get("right_gap_bases", ""),
        "largest_gap_bases": transcript_row.get("largest_gap_bases", ""),
        "direct_filter_effect_class": applied.get("direct_filter_effect_class", ""),
        "direct_filter_delta_covered_bases": applied.get(
            "direct_filter_delta_covered_bases", ""
        ),
        "direct_filter_largest_gap_reduction_bases": applied.get(
            "direct_filter_largest_gap_reduction_bases", ""
        ),
        "next_stage_action": near_full_gap_next_stage_action(missing_side),
    }


def near_full_gap_next_stage_action(missing_side: str) -> str:
    if missing_side == "left":
        return "bridge_left_residual_gap"
    if missing_side == "right":
        return "bridge_right_residual_gap"
    if missing_side == "mixed":
        return "bridge_mixed_residual_gap"
    return "bridge_residual_gap"


def write_direct_terminal_partial_post_bridge_near_full_worklist(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    max_gap_bases: int,
    min_interval_coverage: float,
) -> None:
    rows = []
    for case in cases:
        rows.extend(
            direct_terminal_partial_post_bridge_near_full_rows(
                case_paths(current_outdir, case),
                max_gap_bases,
                min_interval_coverage,
            )
        )
    write_tsv(path, rows, DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_NEAR_FULL_FIELDS)


def write_residual_partial_priority_worklist(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
) -> list[dict[str, str]]:
    rows = []
    for case in cases:
        transcripts = read_transcripts(case_paths(current_outdir, case)["per_transcript"])
        for row in transcripts.values():
            if row.get("status", "") != "partial":
                continue
            rows.append(residual_partial_priority_row(case.label, row))
    rows.sort(
        key=lambda row: (
            -float(row["priority_score"] or "0"),
            row["label"],
            row["transcript"],
        )
    )
    for rank, row in enumerate(rows, start=1):
        row["rank"] = str(rank)
    write_tsv(path, rows, RESIDUAL_PARTIAL_PRIORITY_WORKLIST_FIELDS)
    return rows


def residual_partial_priority_row(label: str, row: dict[str, str]) -> dict[str, str]:
    interval_coverage = float_or_zero(row.get("interval_coverage", ""))
    kmer_coverage = float_or_zero(row.get("kmer_coverage", ""))
    largest_gap = int_or_zero(row.get("largest_gap_bases", ""))
    uncovered = int_or_zero(row.get("uncovered_bases", ""))
    hit_contigs = int_or_zero(row.get("hit_contigs", ""))
    full_kmer = row.get("full_kmer", "") == "1"
    contained = row.get("truth_contained_in_assembly", "") == "1"
    priority_class, next_action = residual_partial_priority_class(
        interval_coverage,
        kmer_coverage,
        largest_gap,
        hit_contigs,
        full_kmer,
        contained,
        row.get("partial_completion_action", ""),
    )
    priority_score = residual_partial_priority_score(
        priority_class,
        interval_coverage,
        kmer_coverage,
        largest_gap,
        uncovered,
        hit_contigs,
        full_kmer,
        contained,
    )
    return {
        "rank": "",
        "label": label,
        "transcript": row.get("transcript", ""),
        "gene_id": row.get("gene_id", ""),
        "status": row.get("status", ""),
        "partial_completion_class": row.get("partial_completion_class", ""),
        "partial_completion_action": row.get("partial_completion_action", ""),
        "partial_missing_side": row.get("partial_missing_side", ""),
        "interval_coverage": row.get("interval_coverage", ""),
        "single_record_coverage": row.get("single_record_coverage", ""),
        "kmer_coverage": row.get("kmer_coverage", ""),
        "full_kmer": row.get("full_kmer", ""),
        "truth_contained_in_assembly": row.get("truth_contained_in_assembly", ""),
        "hit_contigs": row.get("hit_contigs", ""),
        "best_kmer_record": row.get("best_kmer_record", ""),
        "best_kmer_record_transcript_fraction": row.get(
            "best_kmer_record_transcript_fraction", ""
        ),
        "covered_bases": row.get("covered_bases", ""),
        "uncovered_bases": row.get("uncovered_bases", ""),
        "left_gap_bases": row.get("left_gap_bases", ""),
        "right_gap_bases": row.get("right_gap_bases", ""),
        "largest_gap_bases": row.get("largest_gap_bases", ""),
        "covered_intervals": row.get("covered_intervals", ""),
        "priority_class": priority_class,
        "next_action_hint": next_action,
        "priority_score": format_float(priority_score),
    }


def residual_partial_priority_class(
    interval_coverage: float,
    kmer_coverage: float,
    largest_gap: int,
    hit_contigs: int,
    full_kmer: bool,
    contained: bool,
    partial_action: str,
) -> tuple[str, str]:
    if contained:
        return "contained_partial", "inspect_full_interval_split_or_eval_threshold"
    if full_kmer and largest_gap <= 200:
        return "full_kmer_small_gap", "target_interval_stitch_or_boundary_fix"
    if interval_coverage >= 0.9 and largest_gap <= 200:
        return "near_full_small_gap", "target_local_gap_bridge"
    if hit_contigs >= 2 and largest_gap <= 300:
        return "multi_contig_small_gap", "rank_pair_or_overlap_stitch"
    if partial_action in {"extend_left", "extend_right"} and largest_gap <= 300:
        return "terminal_extension_candidate", "probe_terminal_read_overhang"
    return "lower_priority_partial", "defer_until_high_priority_exhausted"


def residual_partial_priority_score(
    priority_class: str,
    interval_coverage: float,
    kmer_coverage: float,
    largest_gap: int,
    uncovered: int,
    hit_contigs: int,
    full_kmer: bool,
    contained: bool,
) -> float:
    class_weight = {
        "contained_partial": 120.0,
        "full_kmer_small_gap": 100.0,
        "near_full_small_gap": 80.0,
        "multi_contig_small_gap": 60.0,
        "terminal_extension_candidate": 40.0,
        "lower_priority_partial": 0.0,
    }.get(priority_class, 0.0)
    gap_penalty = min(largest_gap, 1000) / 25.0 if largest_gap > 0 else 0.0
    uncovered_penalty = min(uncovered, 1000) / 100.0 if uncovered > 0 else 0.0
    return (
        class_weight
        + interval_coverage * 20.0
        + kmer_coverage * 10.0
        + min(hit_contigs, 5) * 1.5
        + (5.0 if full_kmer else 0.0)
        + (5.0 if contained else 0.0)
        - gap_penalty
        - uncovered_penalty
    )


def write_full_kmer_partial_boundary_diagnostic(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
) -> list[dict[str, str]]:
    rows = []
    for case in cases:
        transcripts = read_transcripts(case_paths(current_outdir, case)["per_transcript"])
        for row in transcripts.values():
            if row.get("status", "") != "partial" or row.get("full_kmer", "") != "1":
                continue
            rows.append(full_kmer_partial_boundary_row(case.label, row))
    rows.sort(
        key=lambda row: (
            -float(row["diagnostic_score"] or "0"),
            row["label"],
            row["transcript"],
        )
    )
    for rank, row in enumerate(rows, start=1):
        row["rank"] = str(rank)
    write_tsv(path, rows, FULL_KMER_PARTIAL_BOUNDARY_DIAGNOSTIC_FIELDS)
    return rows


def full_kmer_partial_boundary_row(label: str, row: dict[str, str]) -> dict[str, str]:
    intervals = parse_covered_intervals(row.get("covered_intervals", ""))
    internal_gaps = covered_interval_internal_gaps(intervals)
    internal_gap_bases = sum(internal_gaps)
    max_internal_gap = max(internal_gaps, default=0)
    left_gap = int_or_zero(row.get("left_gap_bases", ""))
    right_gap = int_or_zero(row.get("right_gap_bases", ""))
    boundary_gap = left_gap + right_gap
    diagnostic_class, next_action = full_kmer_boundary_diagnostic_class(
        len(intervals),
        internal_gap_bases,
        boundary_gap,
        int_or_zero(row.get("hit_contigs", "")),
    )
    diagnostic_score = full_kmer_boundary_diagnostic_score(
        diagnostic_class,
        float_or_zero(row.get("interval_coverage", "")),
        int_or_zero(row.get("largest_gap_bases", "")),
        internal_gap_bases,
        boundary_gap,
        int_or_zero(row.get("hit_contigs", "")),
    )
    return {
        "rank": "",
        "label": label,
        "transcript": row.get("transcript", ""),
        "gene_id": row.get("gene_id", ""),
        "interval_coverage": row.get("interval_coverage", ""),
        "kmer_coverage": row.get("kmer_coverage", ""),
        "hit_contigs": row.get("hit_contigs", ""),
        "best_kmer_record": row.get("best_kmer_record", ""),
        "covered_bases": row.get("covered_bases", ""),
        "uncovered_bases": row.get("uncovered_bases", ""),
        "left_gap_bases": row.get("left_gap_bases", ""),
        "right_gap_bases": row.get("right_gap_bases", ""),
        "largest_gap_bases": row.get("largest_gap_bases", ""),
        "covered_intervals": row.get("covered_intervals", ""),
        "covered_interval_count": str(len(intervals)),
        "internal_gap_count": str(len(internal_gaps)),
        "internal_gap_bases": str(internal_gap_bases),
        "max_internal_gap_bases": str(max_internal_gap),
        "boundary_gap_bases": str(boundary_gap),
        "diagnostic_class": diagnostic_class,
        "next_action_hint": next_action,
        "diagnostic_score": format_float(diagnostic_score),
    }


def run_full_kmer_internal_interval_stitch_replay(
    cases: list[Case],
    current_outdir: Path,
    eval_k: int,
    min_overlap: int,
) -> None:
    for case in cases:
        paths = case_paths(current_outdir, case)
        materialize_full_kmer_internal_interval_stitch_case(
            case.label,
            paths["materialized"],
            paths["per_transcript"],
            paths["full_kmer_internal_interval_stitch"],
            paths["full_kmer_internal_interval_stitch_applied"],
            min_overlap,
        )
        command = build_eval_for_assembly_command(
            case,
            paths["full_kmer_internal_interval_stitch"],
            paths["full_kmer_internal_interval_stitch_eval"],
            paths["full_kmer_internal_interval_stitch_per_record"],
            paths["full_kmer_internal_interval_stitch_per_transcript"],
            eval_k,
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)


def materialize_full_kmer_internal_interval_stitch_case(
    label: str,
    assembly: Path,
    per_transcript: Path,
    out: Path,
    applied_out: Path,
    min_overlap: int,
) -> None:
    records = read_fasta_records(assembly)
    records_by_name = {fasta_record_name(header): seq for header, seq in records}
    transcripts = read_transcripts(per_transcript)
    appended = []
    applied_rows = []
    replay_index = 1
    for row in transcripts.values():
        applied = full_kmer_internal_interval_stitch_rows_for_transcript(
            label,
            row,
            records_by_name,
            min_overlap,
            replay_index,
        )
        applied_rows.extend(applied)
        for applied_row in applied:
            if applied_row["status"] != "applied":
                continue
            appended.append(
                (
                    full_kmer_internal_interval_stitch_header(applied_row),
                    applied_row["stitched_sequence"],
                )
            )
            replay_index += 1
    write_fasta_records(out, records + appended)
    write_tsv(
        applied_out,
        [
            {
                key: value
                for key, value in row.items()
                if key in FULL_KMER_INTERNAL_INTERVAL_STITCH_APPLIED_FIELDS
            }
            for row in applied_rows
        ],
        FULL_KMER_INTERNAL_INTERVAL_STITCH_APPLIED_FIELDS,
    )


def full_kmer_internal_interval_stitch_rows_for_transcript(
    label: str,
    row: dict[str, str],
    records_by_name: dict[str, str],
    min_overlap: int,
    replay_index: int,
) -> list[dict[str, str]]:
    if row.get("status", "") != "partial" or row.get("full_kmer", "") != "1":
        return []
    diagnostic = full_kmer_partial_boundary_row(label, row)
    if diagnostic.get("diagnostic_class", "") != "internal_interval_gap":
        return []
    parsed_hits = [
        hit
        for token in split_multi(row.get("hits", ""))
        if (hit := parse_transcript_hit(token))
    ]
    hits = sorted(
        parsed_hits,
        key=lambda hit: (hit["start"], hit["end"], hit["record"]),
    )
    rows = []
    for left, right in zip(hits, hits[1:]):
        internal_gap = max(right["start"] - left["end"] - 1, 0)
        if internal_gap <= 0:
            continue
        rows.append(
            full_kmer_internal_interval_stitch_row(
                label,
                row.get("transcript", ""),
                left,
                right,
                internal_gap,
                records_by_name,
                min_overlap,
                replay_index + len([item for item in rows if item["status"] == "applied"]),
            )
        )
    return rows


def parse_transcript_hit(token: str) -> dict[str, str | int] | None:
    parts = token.rsplit(":", 2)
    if len(parts) != 3:
        return None
    record, raw_interval, orientation = parts
    if "-" not in raw_interval or orientation not in {"+", "-"}:
        return None
    raw_start, raw_end = raw_interval.split("-", 1)
    if not raw_start.isdigit() or not raw_end.isdigit():
        return None
    start = int(raw_start)
    end = int(raw_end)
    if end < start:
        start, end = end, start
    return {
        "record": record,
        "start": start,
        "end": end,
        "orientation": orientation,
    }


def full_kmer_internal_interval_stitch_row(
    label: str,
    transcript: str,
    left: dict[str, str | int],
    right: dict[str, str | int],
    internal_gap: int,
    records_by_name: dict[str, str],
    min_overlap: int,
    replay_index: int,
) -> dict[str, str]:
    left_record = str(left["record"])
    right_record = str(right["record"])
    left_seq = oriented_stitch_sequence(
        records_by_name,
        left_record,
        str(left["orientation"]),
    )
    right_seq = oriented_stitch_sequence(
        records_by_name,
        right_record,
        str(right["orientation"]),
    )
    overlap = suffix_prefix_overlap(left_seq, right_seq)
    status = "internal_gap_without_sequence_overlap"
    replay_record = ""
    stitched = ""
    if not left_seq:
        status = "missing_left_record"
    elif not right_seq:
        status = "missing_right_record"
    elif overlap >= min_overlap:
        status = "applied"
        replay_record = f"full_kmer_internal_interval_stitch_{replay_index}"
        stitched = left_seq + right_seq[overlap:]
    return {
        "label": label,
        "transcript": transcript,
        "left_record": left_record,
        "left_start": str(left["start"]),
        "left_end": str(left["end"]),
        "left_orientation": str(left["orientation"]),
        "right_record": right_record,
        "right_start": str(right["start"]),
        "right_end": str(right["end"]),
        "right_orientation": str(right["orientation"]),
        "internal_gap_bases": str(internal_gap),
        "left_record_bases": str(len(left_seq)) if left_seq else "",
        "right_record_bases": str(len(right_seq)) if right_seq else "",
        "suffix_prefix_overlap_bases": str(overlap) if left_seq and right_seq else "",
        "min_overlap_bases": str(min_overlap),
        "status": status,
        "replay_record": replay_record,
        "stitched_bases": str(len(stitched)) if stitched else "",
        "stitched_sequence": stitched,
    }


def full_kmer_internal_interval_stitch_header(row: dict[str, str]) -> str:
    return (
        f"{row['replay_record']} transcript={row['transcript']} "
        f"left={row['left_record']} right={row['right_record']} "
        f"overlap={row['suffix_prefix_overlap_bases']}"
    )


def write_full_kmer_internal_interval_gap_bridge_evidence(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    k: int,
) -> list[dict[str, str]]:
    rows = []
    for case in cases:
        paths = case_paths(current_outdir, case)
        records = read_fasta_by_name(paths["materialized"])
        transcripts = read_transcripts(paths["per_transcript"])
        read_pairs = list(
            read_pair_sequences(
                case.reads_dir / "reads_1.fq",
                case.reads_dir / "reads_2.fq",
            )
        )
        for transcript_row in transcripts.values():
            for candidate in full_kmer_internal_interval_gap_bridge_candidates(
                case.label,
                transcript_row,
                records,
            ):
                rows.append(
                    full_kmer_internal_interval_gap_bridge_evidence_row(
                        candidate,
                        records,
                        read_pairs,
                        k,
                    )
                )
    write_tsv(
        path,
        rows,
        DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_GAP_EVIDENCE_FIELDS,
    )
    return rows


def full_kmer_internal_interval_gap_bridge_candidates(
    label: str,
    row: dict[str, str],
    records_by_name: dict[str, str],
) -> list[dict[str, str]]:
    candidates = []
    stitch_rows = full_kmer_internal_interval_stitch_rows_for_transcript(
        label,
        row,
        records_by_name,
        min_overlap=1,
        replay_index=1,
    )
    for stitch_row in stitch_rows:
        if stitch_row["status"] not in {
            "internal_gap_without_sequence_overlap",
            "applied",
        }:
            continue
        candidates.append(
            {
                "label": label,
                "candidate_id": full_kmer_internal_interval_gap_bridge_candidate_id(
                    stitch_row
                ),
                "transcript": stitch_row["transcript"],
                "gap_side": "internal_interval",
                "left_record": stitch_row["left_record"],
                "left_orientation": stitch_row["left_orientation"],
                "right_record": stitch_row["right_record"],
                "right_orientation": stitch_row["right_orientation"],
                "gap_bases": stitch_row["internal_gap_bases"],
            }
        )
    return candidates


def full_kmer_internal_interval_gap_bridge_candidate_id(row: dict[str, str]) -> str:
    return (
        "full_kmer_internal_gap_"
        + safe_identifier(row.get("transcript", ""))
        + "_"
        + safe_identifier(row.get("left_record", ""))
        + "_"
        + safe_identifier(row.get("right_record", ""))
    )


def full_kmer_internal_interval_gap_bridge_evidence_row(
    candidate: dict[str, str],
    records: dict[str, str],
    read_pairs: list[tuple[str, str]],
    k: int,
) -> dict[str, str]:
    left_seq = oriented_stitch_sequence(
        records,
        candidate.get("left_record", ""),
        candidate.get("left_orientation", ""),
    )
    right_seq = oriented_stitch_sequence(
        records,
        candidate.get("right_record", ""),
        candidate.get("right_orientation", ""),
    )
    return mixed_gap_evidence_row(
        candidate,
        candidate.get("gap_side", "internal_interval"),
        candidate.get("left_record", ""),
        candidate.get("right_record", ""),
        int_or_zero(candidate.get("gap_bases", "")),
        left_seq,
        right_seq,
        read_pairs,
        k,
    )


def run_full_kmer_internal_interval_gap_bridge_replay(
    cases: list[Case],
    current_outdir: Path,
    eval_k: int,
    min_insert_gap_fraction: float,
    use_local_path: bool,
) -> None:
    evidence_rows = read_tsv(
        current_outdir / "full_kmer_internal_interval_gap_bridge_evidence.tsv"
    )
    for case in cases:
        paths = case_paths(current_outdir, case)
        read_pairs = list(
            read_pair_sequences(
                case.reads_dir / "reads_1.fq",
                case.reads_dir / "reads_2.fq",
            )
        )
        reads = list(oriented_named_reads_from_pairs(read_pairs))
        materialize_full_kmer_internal_interval_gap_bridge_case(
            case.label,
            paths["materialized"],
            paths["full_kmer_internal_interval_gap_bridge"],
            paths["full_kmer_internal_interval_gap_bridge_applied"],
            evidence_rows,
            reads,
            read_pairs=read_pairs,
            min_insert_gap_fraction=min_insert_gap_fraction,
            use_local_path=use_local_path,
        )
        command = build_eval_for_assembly_command(
            case,
            paths["full_kmer_internal_interval_gap_bridge"],
            paths["full_kmer_internal_interval_gap_bridge_eval"],
            paths["full_kmer_internal_interval_gap_bridge_per_record"],
            paths["full_kmer_internal_interval_gap_bridge_per_transcript"],
            eval_k,
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)


def run_full_kmer_internal_interval_gap_closest_probe(
    cases: list[Case],
    current_outdir: Path,
    eval_k: int,
    min_insert_gap_fraction: float,
) -> None:
    evidence_rows = read_tsv(
        current_outdir / "full_kmer_internal_interval_gap_bridge_evidence.tsv"
    )
    for case in cases:
        paths = case_paths(current_outdir, case)
        read_pairs = list(
            read_pair_sequences(
                case.reads_dir / "reads_1.fq",
                case.reads_dir / "reads_2.fq",
            )
        )
        reads = list(oriented_named_reads_from_pairs(read_pairs))
        materialize_full_kmer_internal_interval_gap_bridge_case(
            case.label,
            paths["materialized"],
            paths["full_kmer_internal_interval_gap_closest_probe"],
            paths["full_kmer_internal_interval_gap_closest_probe_applied"],
            evidence_rows,
            reads,
            read_pairs=read_pairs,
            min_insert_gap_fraction=min_insert_gap_fraction,
            use_local_path=True,
            force_gap_closest_local_path=True,
            replay_prefix="full_kmer_internal_interval_gap_closest_probe",
        )
        command = build_eval_for_assembly_command(
            case,
            paths["full_kmer_internal_interval_gap_closest_probe"],
            paths["full_kmer_internal_interval_gap_closest_probe_eval"],
            paths["full_kmer_internal_interval_gap_closest_probe_per_record"],
            paths["full_kmer_internal_interval_gap_closest_probe_per_transcript"],
            eval_k,
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)


def run_full_kmer_internal_interval_gap_closest_safe_probe(
    cases: list[Case],
    current_outdir: Path,
    eval_k: int,
    artifacts_path: Path,
    filter_out: Path,
) -> None:
    artifacts = read_tsv(artifacts_path)
    filter_rows = []
    for case in cases:
        paths = case_paths(current_outdir, case)
        records = read_fasta_records(paths["full_kmer_internal_interval_gap_closest_probe"])
        filtered_records, rows = filter_gap_closest_probe_records(
            case.label,
            records,
            artifacts,
        )
        filter_rows.extend(rows)
        write_fasta_records(
            paths["full_kmer_internal_interval_gap_closest_safe_probe"],
            filtered_records,
        )
        command = build_eval_for_assembly_command(
            case,
            paths["full_kmer_internal_interval_gap_closest_safe_probe"],
            paths["full_kmer_internal_interval_gap_closest_safe_probe_eval"],
            paths["full_kmer_internal_interval_gap_closest_safe_probe_per_record"],
            paths["full_kmer_internal_interval_gap_closest_safe_probe_per_transcript"],
            eval_k,
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)
    write_tsv(filter_out, filter_rows, FULL_KMER_INTERNAL_GAP_CLOSEST_SAFE_PROBE_FILTER_FIELDS)


def filter_gap_closest_probe_records(
    label: str,
    records: list[tuple[str, str]],
    artifacts: list[dict[str, str]],
) -> tuple[list[tuple[str, str]], list[dict[str, str]]]:
    artifact_by_record = {
        row.get("replay_record", ""): row
        for row in artifacts
        if row.get("label", "") == label and row.get("replay_record", "")
    }
    rows = []
    kept = []
    for header, seq in records:
        record_name = fasta_record_name(header)
        artifact = artifact_by_record.get(record_name)
        if not artifact:
            kept.append((header, seq))
            continue
        action = artifact.get("recommended_action", "")
        filter_status = (
            "blocked"
            if action.startswith("block_until_")
            else "kept_for_safe_probe"
        )
        rows.append(
            {
                "label": label,
                "replay_record": record_name,
                "candidate_id": artifact.get("candidate_id", ""),
                "transcript": artifact.get("transcript", ""),
                "filter_status": filter_status,
                "artifact_class": artifact.get("artifact_class", ""),
                "recommended_action": action,
            }
        )
        if filter_status != "blocked":
            kept.append((header, seq))
    return kept, rows


def materialize_full_kmer_internal_interval_gap_bridge_case(
    label: str,
    assembly: Path,
    out: Path,
    applied_out: Path,
    evidence_rows: list[dict[str, str]],
    reads: list[tuple[str, str]],
    read_pairs: list[tuple[str, str]] | None = None,
    min_insert_gap_fraction: float = 0.75,
    use_local_path: bool = False,
    force_gap_closest_local_path: bool = False,
    replay_prefix: str = "full_kmer_internal_interval_gap_bridge",
) -> None:
    records = read_fasta_records(assembly)
    records_by_name = {fasta_record_name(header): seq for header, seq in records}
    appended = []
    applied_rows = []
    replay_index = 1
    for evidence in evidence_rows:
        if evidence.get("label", "") != label:
            continue
        result = materialize_mixed_gap_bridge_evidence(
            evidence,
            records_by_name,
            reads,
            replay_index,
            read_pairs=read_pairs,
            min_insert_gap_fraction=min_insert_gap_fraction,
            replay_prefix=replay_prefix,
            local_path_reads=reads if use_local_path else None,
            force_gap_closest_local_path=force_gap_closest_local_path,
        )
        applied_rows.append(result)
        if result["status"] == "applied":
            appended.append(
                (mixed_gap_bridge_header(result), result["stitched_sequence"])
            )
            replay_index += 1
    write_fasta_records(out, records + appended)
    write_tsv(
        applied_out,
        [
            {
                key: value
                for key, value in row.items()
                if key
                in DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_GAP_BRIDGE_APPLIED_FIELDS
            }
            for row in applied_rows
        ],
        DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_GAP_BRIDGE_APPLIED_FIELDS,
    )


def parse_covered_intervals(value: str) -> list[tuple[int, int]]:
    intervals = []
    for token in split_multi(value):
        if "-" not in token:
            continue
        start, end = token.split("-", 1)
        if not start.isdigit() or not end.isdigit():
            continue
        left = int(start)
        right = int(end)
        if right < left:
            left, right = right, left
        intervals.append((left, right))
    return sorted(intervals)


def covered_interval_internal_gaps(intervals: list[tuple[int, int]]) -> list[int]:
    gaps = []
    for previous, current in zip(intervals, intervals[1:]):
        gap = current[0] - previous[1] - 1
        if gap > 0:
            gaps.append(gap)
    return gaps


def full_kmer_boundary_diagnostic_class(
    interval_count: int,
    internal_gap_bases: int,
    boundary_gap_bases: int,
    hit_contigs: int,
) -> tuple[str, str]:
    if internal_gap_bases > 0 and boundary_gap_bases <= 20:
        return "internal_interval_gap", "stitch_internal_interval_boundary"
    if internal_gap_bases > 0:
        return "mixed_internal_and_terminal_gap", "split_internal_vs_terminal_fix"
    if boundary_gap_bases > 0 and hit_contigs <= 1:
        return "terminal_boundary_gap", "extend_terminal_boundary"
    if interval_count > 1:
        return "fragmented_no_gap_estimate", "inspect_interval_parser_or_overlap"
    return "single_interval_partial", "inspect_evaluation_threshold"


def full_kmer_boundary_diagnostic_score(
    diagnostic_class: str,
    interval_coverage: float,
    largest_gap: int,
    internal_gap_bases: int,
    boundary_gap_bases: int,
    hit_contigs: int,
) -> float:
    class_weight = {
        "internal_interval_gap": 100.0,
        "mixed_internal_and_terminal_gap": 80.0,
        "terminal_boundary_gap": 60.0,
        "fragmented_no_gap_estimate": 40.0,
        "single_interval_partial": 20.0,
    }.get(diagnostic_class, 0.0)
    return (
        class_weight
        + interval_coverage * 20.0
        + min(hit_contigs, 5) * 2.0
        - min(largest_gap, 1000) / 25.0
        - min(internal_gap_bases, 1000) / 100.0
        - min(boundary_gap_bases, 1000) / 150.0
    )


def direct_terminal_partial_post_bridge_near_full_rows(
    paths: dict[str, Path],
    max_gap_bases: int,
    min_interval_coverage: float,
) -> list[dict[str, str]]:
    rows = []
    transcripts = read_transcripts(paths["direct_terminal_partial_gap_bridge_per_transcript"])
    for transcript, row in sorted(transcripts.items()):
        if row.get("status", "") != "partial":
            continue
        coverage = float(row.get("interval_coverage", "0") or "0")
        if coverage < min_interval_coverage:
            continue
        largest_gap = int_or_zero(row.get("largest_gap_bases", ""))
        if largest_gap <= 0 or largest_gap > max_gap_bases:
            continue
        rows.append(
            direct_terminal_partial_post_bridge_near_full_row(
                paths["dir"].name,
                transcript,
                row,
            )
        )
    return rows


def direct_terminal_partial_post_bridge_near_full_row(
    label: str,
    transcript: str,
    row: dict[str, str],
) -> dict[str, str]:
    hits = parse_transcript_hits(row.get("hits", ""))
    hit_records = [hit.get("record", "") for hit in hits if hit.get("record", "")]
    best = row.get("best_kmer_record", "")
    missing_side = row.get("partial_missing_side", "")
    return {
        "label": label,
        "transcript": transcript,
        "status": row.get("status", ""),
        "partial_completion_class": row.get("partial_completion_class", ""),
        "partial_missing_side": missing_side,
        "interval_coverage": row.get("interval_coverage", ""),
        "covered_bases": row.get("covered_bases", ""),
        "uncovered_bases": row.get("uncovered_bases", ""),
        "left_gap_bases": row.get("left_gap_bases", ""),
        "right_gap_bases": row.get("right_gap_bases", ""),
        "largest_gap_bases": row.get("largest_gap_bases", ""),
        "best_kmer_record": best,
        "terminal_kmer_extend_best_record": str(
            "|terminal_kmer_extend|" in best
        ).lower(),
        "hit_records": ";".join(hit_records),
        "next_stage_action": near_full_gap_next_stage_action(missing_side),
    }


def write_direct_terminal_partial_post_bridge_mixed_context(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
) -> None:
    rows = []
    for case in cases:
        paths = case_paths(current_outdir, case)
        rows.extend(direct_terminal_partial_post_bridge_mixed_context_rows(paths))
    write_tsv(
        path,
        rows,
        DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_CONTEXT_FIELDS,
    )


def direct_terminal_partial_post_bridge_mixed_context_rows(
    paths: dict[str, Path],
) -> list[dict[str, str]]:
    rows = []
    transcripts = read_transcripts(
        paths["direct_terminal_partial_gap_bridge_per_transcript"]
    )
    for work in read_tsv(
        paths["dir"].parent / "direct_terminal_partial_post_bridge_near_full_worklist.tsv"
    ):
        if work.get("label", "") != paths["dir"].name:
            continue
        if work.get("partial_missing_side", "") != "mixed":
            continue
        transcript = work.get("transcript", "")
        transcript_row = transcripts.get(transcript, {})
        if not transcript_row:
            continue
        rows.append(
            direct_terminal_partial_post_bridge_mixed_context_row(
                work,
                transcript_row,
            )
        )
    return rows


def direct_terminal_partial_post_bridge_mixed_context_row(
    work: dict[str, str],
    transcript_row: dict[str, str],
) -> dict[str, str]:
    source_record = work.get("best_kmer_record", "")
    hits = parse_transcript_hits(transcript_row.get("hits", ""))
    source_hits = [hit for hit in hits if hit.get("record", "") == source_record]
    source_hit = source_hits[0] if source_hits else {}
    source_start = int(source_hit.get("start", "0") or "0")
    source_end = int(source_hit.get("end", "0") or "0")
    upstream = nearest_upstream_hit(hits, source_record, source_start)
    downstream = nearest_downstream_hit(hits, source_record, source_end)
    return {
        "label": work.get("label", ""),
        "transcript": work.get("transcript", ""),
        "source_record": source_record,
        "terminal_kmer_extend_source": str(
            terminal_kmer_extend_source(source_record)
        ).lower(),
        "interval_coverage": work.get("interval_coverage", ""),
        "left_gap_bases": work.get("left_gap_bases", ""),
        "right_gap_bases": work.get("right_gap_bases", ""),
        "largest_gap_bases": work.get("largest_gap_bases", ""),
        "source_hit_start": str(source_start) if source_hit else "",
        "source_hit_end": str(source_end) if source_hit else "",
        "source_hit_orientation": source_hit.get("orientation", ""),
        "hit_records": work.get("hit_records", ""),
        "nearest_upstream_record": upstream.get("record", ""),
        "nearest_upstream_gap_bases": upstream.get("gap_bases", ""),
        "nearest_upstream_overlap_bases": upstream.get("overlap_bases", ""),
        "nearest_downstream_record": downstream.get("record", ""),
        "nearest_downstream_gap_bases": downstream.get("gap_bases", ""),
        "nearest_downstream_overlap_bases": downstream.get("overlap_bases", ""),
        "mixed_context_class": post_bridge_mixed_context_class(
            upstream,
            downstream,
        ),
    }


def post_bridge_mixed_context_class(
    upstream: dict[str, str],
    downstream: dict[str, str],
) -> str:
    if upstream and downstream:
        if (
            int_or_zero(upstream.get("gap_bases", "")) == 0
            and int_or_zero(downstream.get("gap_bases", "")) == 0
        ):
            return "bounded_by_overlapping_siblings"
        return "bounded_by_gapped_siblings"
    if upstream:
        return "upstream_sibling_only"
    if downstream:
        return "downstream_sibling_only"
    return "no_same_transcript_sibling"


def write_direct_terminal_partial_post_bridge_mixed_stitch_candidates(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
) -> None:
    rows = []
    for case in cases:
        paths = case_paths(current_outdir, case)
        rows.extend(direct_terminal_partial_post_bridge_mixed_stitch_candidate_rows(paths))
    write_tsv(
        path,
        rows,
        DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_STITCH_CANDIDATE_FIELDS,
    )


def direct_terminal_partial_post_bridge_mixed_stitch_candidate_rows(
    paths: dict[str, Path],
) -> list[dict[str, str]]:
    records = read_fasta_by_name(paths["direct_terminal_partial_gap_bridge"])
    rows = []
    transcripts = read_transcripts(
        paths["direct_terminal_partial_gap_bridge_per_transcript"]
    )
    for work in read_tsv(
        paths["dir"].parent / "direct_terminal_partial_post_bridge_near_full_worklist.tsv"
    ):
        if work.get("label", "") != paths["dir"].name:
            continue
        if work.get("partial_missing_side", "") != "mixed":
            continue
        transcript = work.get("transcript", "")
        transcript_row = transcripts.get(transcript, {})
        if not transcript_row:
            continue
        rows.append(
            direct_terminal_partial_post_bridge_mixed_stitch_candidate_row(
                work,
                transcript_row,
                records,
            )
        )
    return rows


def direct_terminal_partial_post_bridge_mixed_stitch_candidate_row(
    work: dict[str, str],
    transcript_row: dict[str, str],
    records: dict[str, str],
) -> dict[str, str]:
    source_record = work.get("best_kmer_record", "")
    hits = parse_transcript_hits(transcript_row.get("hits", ""))
    source_hits = [hit for hit in hits if hit.get("record", "") == source_record]
    source_hit = source_hits[0] if source_hits else {}
    source_start = int(source_hit.get("start", "0") or "0")
    source_end = int(source_hit.get("end", "0") or "0")
    upstream = nearest_upstream_hit(hits, source_record, source_start)
    downstream = nearest_downstream_hit(hits, source_record, source_end)
    source_seq = oriented_stitch_sequence(
        records,
        source_record,
        source_hit.get("orientation", ""),
    )
    upstream_seq = oriented_stitch_sequence(
        records,
        upstream.get("record", ""),
        upstream.get("orientation", ""),
    )
    downstream_seq = oriented_stitch_sequence(
        records,
        downstream.get("record", ""),
        downstream.get("orientation", ""),
    )
    upstream_overlap = suffix_prefix_overlap(upstream_seq, source_seq)
    downstream_overlap = suffix_prefix_overlap(source_seq, downstream_seq)
    context_class = post_bridge_mixed_context_class(upstream, downstream)
    status, action = mixed_stitch_candidate_status_and_action(
        source_seq,
        upstream,
        upstream_seq,
        upstream_overlap,
        downstream,
        downstream_seq,
        downstream_overlap,
        context_class,
    )
    transcript = work.get("transcript", "")
    return {
        "label": work.get("label", ""),
        "candidate_id": f"direct_post_bridge_mixed_stitch_{transcript}",
        "transcript": transcript,
        "source_record": source_record,
        "source_orientation": source_hit.get("orientation", ""),
        "source_length": str(len(source_seq)) if source_seq else "",
        "upstream_record": upstream.get("record", ""),
        "upstream_orientation": upstream.get("orientation", ""),
        "upstream_gap_bases": upstream.get("gap_bases", ""),
        "upstream_overlap_bases": upstream.get("overlap_bases", ""),
        "upstream_length": str(len(upstream_seq)) if upstream_seq else "",
        "upstream_source_sequence_overlap_bases": str(upstream_overlap),
        "downstream_record": downstream.get("record", ""),
        "downstream_orientation": downstream.get("orientation", ""),
        "downstream_gap_bases": downstream.get("gap_bases", ""),
        "downstream_overlap_bases": downstream.get("overlap_bases", ""),
        "downstream_length": str(len(downstream_seq)) if downstream_seq else "",
        "source_downstream_sequence_overlap_bases": str(downstream_overlap),
        "mixed_context_class": context_class,
        "stitch_action": action,
        "candidate_status": status,
    }


def oriented_stitch_sequence(
    records: dict[str, str],
    record: str,
    orientation: str,
) -> str:
    sequence = records.get(record, "")
    if orientation == "-":
        return reverse_complement(sequence)
    return sequence


def suffix_prefix_overlap(left: str, right: str) -> int:
    if not left or not right:
        return 0
    max_overlap = min(len(left), len(right))
    for size in range(max_overlap, 0, -1):
        if left[-size:] == right[:size]:
            return size
    return 0


def mixed_stitch_candidate_status_and_action(
    source_seq: str,
    upstream: dict[str, str],
    upstream_seq: str,
    upstream_sequence_overlap: int,
    downstream: dict[str, str],
    downstream_seq: str,
    downstream_sequence_overlap: int,
    context_class: str,
) -> tuple[str, str]:
    if not source_seq:
        return "missing_source_sequence", "inspect_missing_source"
    if upstream and not upstream_seq:
        return "missing_upstream_sequence", "inspect_missing_neighbor"
    if downstream and not downstream_seq:
        return "missing_downstream_sequence", "inspect_missing_neighbor"
    upstream_context_overlap = int_or_zero(upstream.get("overlap_bases", ""))
    downstream_context_overlap = int_or_zero(downstream.get("overlap_bases", ""))
    upstream_context_gap = int_or_zero(upstream.get("gap_bases", ""))
    downstream_context_gap = int_or_zero(downstream.get("gap_bases", ""))
    has_supported_overlap = (
        upstream_context_overlap > 0
        and upstream_sequence_overlap > 0
        or downstream_context_overlap > 0
        and downstream_sequence_overlap > 0
    )
    has_context_gap = upstream_context_gap > 0 or downstream_context_gap > 0
    if context_class == "bounded_by_gapped_siblings" and has_supported_overlap:
        return "overlap_bound_with_residual_gap", "stitch_overlap_then_bridge_gap"
    if context_class == "bounded_by_overlapping_siblings" and has_supported_overlap:
        return "overlap_stitchable", "stitch_overlapping_siblings"
    if has_context_gap:
        return "gap_bound_without_sequence_overlap", "need_read_or_pair_gap_bridge"
    if upstream or downstream:
        return "neighbor_bound_without_sequence_overlap", "inspect_neighbor_bound"
    return "no_same_transcript_neighbor", "no_stitch_candidate"


def write_direct_terminal_partial_post_bridge_mixed_gap_evidence(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    k: int,
) -> None:
    candidates = read_tsv(
        current_outdir
        / "direct_terminal_partial_post_bridge_mixed_stitch_candidates.tsv"
    )
    rows = []
    for case in cases:
        paths = case_paths(current_outdir, case)
        records = read_fasta_by_name(paths["direct_terminal_partial_gap_bridge"])
        read_pairs = list(
            read_pair_sequences(
                case.reads_dir / "reads_1.fq",
                case.reads_dir / "reads_2.fq",
            )
        )
        for candidate in candidates:
            if candidate.get("label", "") != case.label:
                continue
            rows.extend(mixed_gap_evidence_rows(candidate, records, read_pairs, k))
    write_tsv(
        path,
        rows,
        DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_GAP_EVIDENCE_FIELDS,
    )


def mixed_gap_evidence_rows(
    candidate: dict[str, str],
    records: dict[str, str],
    read_pairs: list[tuple[str, str]],
    k: int,
) -> list[dict[str, str]]:
    rows = []
    source_record = candidate.get("source_record", "")
    source_seq = oriented_stitch_sequence(
        records,
        source_record,
        candidate.get("source_orientation", ""),
    )
    upstream_gap = int_or_zero(candidate.get("upstream_gap_bases", ""))
    if upstream_gap > 0 and candidate.get("upstream_record", ""):
        upstream_seq = oriented_stitch_sequence(
            records,
            candidate.get("upstream_record", ""),
            candidate.get("upstream_orientation", ""),
        )
        rows.append(
            mixed_gap_evidence_row(
                candidate,
                "upstream_source",
                candidate.get("upstream_record", ""),
                source_record,
                upstream_gap,
                upstream_seq,
                source_seq,
                read_pairs,
                k,
            )
        )
    downstream_gap = int_or_zero(candidate.get("downstream_gap_bases", ""))
    if downstream_gap > 0 and candidate.get("downstream_record", ""):
        downstream_seq = oriented_stitch_sequence(
            records,
            candidate.get("downstream_record", ""),
            candidate.get("downstream_orientation", ""),
        )
        rows.append(
            mixed_gap_evidence_row(
                candidate,
                "source_downstream",
                source_record,
                candidate.get("downstream_record", ""),
                downstream_gap,
                source_seq,
                downstream_seq,
                read_pairs,
                k,
            )
        )
    return rows


def mixed_gap_evidence_row(
    candidate: dict[str, str],
    gap_side: str,
    left_record: str,
    right_record: str,
    gap_bases: int,
    left_seq: str,
    right_seq: str,
    read_pairs: list[tuple[str, str]],
    k: int,
) -> dict[str, str]:
    left_kmers = sequence_kmers(left_seq, k)
    right_kmers = sequence_kmers(right_seq, k)
    single_support, pair_support = read_pair_kmer_link_support(
        read_pairs,
        left_kmers,
        right_kmers,
        k,
    )
    terminal_left = terminal_gap_left_kmer(left_seq, k)
    terminal_right = terminal_gap_right_kmer(right_seq, k)
    terminal_left_kmers = {terminal_left} if terminal_left else set()
    terminal_right_kmers = {terminal_right} if terminal_right else set()
    terminal_single_support, terminal_pair_support = read_pair_kmer_link_support(
        read_pairs,
        terminal_left_kmers,
        terminal_right_kmers,
        k,
    )
    return {
        "label": candidate.get("label", ""),
        "candidate_id": candidate.get("candidate_id", ""),
        "transcript": candidate.get("transcript", ""),
        "gap_side": gap_side,
        "left_record": left_record,
        "right_record": right_record,
        "gap_bases": str(gap_bases),
        "k": str(k),
        "left_record_kmers": str(len(left_kmers)),
        "right_record_kmers": str(len(right_kmers)),
        "single_read_link_support": str(single_support),
        "read_pair_link_support": str(pair_support),
        "gap_bridge_evidence_class": mixed_gap_evidence_class(
            single_support,
            pair_support,
        ),
        "terminal_left_kmer": terminal_left,
        "terminal_right_kmer": terminal_right,
        "terminal_single_read_link_support": str(terminal_single_support),
        "terminal_read_pair_link_support": str(terminal_pair_support),
        "terminal_gap_bridge_evidence_class": mixed_gap_evidence_class(
            terminal_single_support,
            terminal_pair_support,
        ),
    }


def read_pair_kmer_link_support(
    read_pairs: list[tuple[str, str]],
    left_kmers: set[str],
    right_kmers: set[str],
    k: int,
) -> tuple[int, int]:
    single_support = 0
    pair_support = 0
    for left_read, right_read in read_pairs:
        left_read_has_left = read_sequence_has_kmer(left_read, left_kmers, k)
        left_read_has_right = read_sequence_has_kmer(left_read, right_kmers, k)
        right_read_has_left = read_sequence_has_kmer(right_read, left_kmers, k)
        right_read_has_right = read_sequence_has_kmer(right_read, right_kmers, k)
        if (left_read_has_left and left_read_has_right) or (
            right_read_has_left and right_read_has_right
        ):
            single_support += 1
        if (left_read_has_left or right_read_has_left) and (
            left_read_has_right or right_read_has_right
        ):
            pair_support += 1
    return single_support, pair_support


def terminal_gap_left_kmer(sequence: str, k: int) -> str:
    if k <= 0 or len(sequence) < k:
        return ""
    kmer = sequence[-k:]
    return kmer if set(kmer) <= {"A", "C", "G", "T"} else ""


def terminal_gap_right_kmer(sequence: str, k: int) -> str:
    if k <= 0 or len(sequence) < k:
        return ""
    kmer = sequence[:k]
    return kmer if set(kmer) <= {"A", "C", "G", "T"} else ""


def sequence_kmers(sequence: str, k: int) -> set[str]:
    if k <= 0 or len(sequence) < k:
        return set()
    return {
        sequence[i : i + k]
        for i in range(len(sequence) - k + 1)
        if set(sequence[i : i + k]) <= {"A", "C", "G", "T"}
    }


def read_sequence_has_kmer(sequence: str, kmers: set[str], k: int) -> bool:
    if not kmers or k <= 0:
        return False
    return any(
        read_seq[i : i + k] in kmers
        for read_seq in (sequence, reverse_complement(sequence))
        for i in range(max(0, len(read_seq) - k + 1))
    )


def mixed_gap_evidence_class(single_support: int, pair_support: int) -> str:
    if single_support > 0:
        return "single_read_spans_gap"
    if pair_support > 0:
        return "paired_reads_bridge_gap"
    return "no_read_pair_gap_bridge"


def direct_terminal_partial_mixed_gap_bridge_input_stage(
    args: argparse.Namespace,
) -> str:
    if args.run_direct_terminal_partial_post_bridge_gap_bridge_replay:
        return "direct_terminal_partial_post_bridge_gap_bridge"
    return "direct_terminal_partial_gap_bridge"


def run_direct_terminal_partial_post_bridge_mixed_gap_bridge_replay(
    cases: list[Case],
    current_outdir: Path,
    eval_k: int,
    input_stage: str,
    min_insert_gap_fraction: float = 0.0,
) -> None:
    evidence_rows = read_tsv(
        current_outdir / "direct_terminal_partial_post_bridge_mixed_gap_evidence.tsv"
    )
    for case in cases:
        paths = case_paths(current_outdir, case)
        read_pairs = list(
            read_pair_sequences(
                case.reads_dir / "reads_1.fq",
                case.reads_dir / "reads_2.fq",
            )
        )
        reads = list(oriented_named_reads_from_pairs(read_pairs))
        materialize_direct_terminal_partial_post_bridge_mixed_gap_bridge_case(
            case.label,
            paths[input_stage],
            paths["direct_terminal_partial_post_bridge_mixed_gap_bridge"],
            paths["direct_terminal_partial_post_bridge_mixed_gap_bridge_applied"],
            evidence_rows,
            reads,
            read_pairs=read_pairs,
            min_insert_gap_fraction=min_insert_gap_fraction,
        )
        command = build_eval_for_assembly_command(
            case,
            paths["direct_terminal_partial_post_bridge_mixed_gap_bridge"],
            paths["direct_terminal_partial_post_bridge_mixed_gap_bridge_eval"],
            paths["direct_terminal_partial_post_bridge_mixed_gap_bridge_per_record"],
            paths[
                "direct_terminal_partial_post_bridge_mixed_gap_bridge_per_transcript"
            ],
            eval_k,
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)


def materialize_direct_terminal_partial_post_bridge_mixed_gap_bridge_case(
    label: str,
    assembly: Path,
    out: Path,
    applied_out: Path,
    evidence_rows: list[dict[str, str]],
    reads: list[tuple[str, str]],
    read_pairs: list[tuple[str, str]] | None = None,
    min_insert_gap_fraction: float = 0.0,
) -> None:
    records = read_fasta_records(assembly)
    records_by_name = {fasta_record_name(header): seq for header, seq in records}
    appended = []
    applied_rows = []
    replay_index = 1
    for evidence in evidence_rows:
        if evidence.get("label", "") != label:
            continue
        result = materialize_mixed_gap_bridge_evidence(
            evidence,
            records_by_name,
            reads,
            replay_index,
            read_pairs=read_pairs,
            min_insert_gap_fraction=min_insert_gap_fraction,
        )
        applied_rows.append(result)
        if result["status"] == "applied":
            appended.append(
                (mixed_gap_bridge_header(result), result["stitched_sequence"])
            )
            replay_index += 1
    write_fasta_records(out, records + appended)
    write_tsv(
        applied_out,
        [
            {
                key: value
                for key, value in row.items()
                if key
                in DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_GAP_BRIDGE_APPLIED_FIELDS
            }
            for row in applied_rows
        ],
        DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_GAP_BRIDGE_APPLIED_FIELDS,
    )


def materialize_mixed_gap_bridge_evidence(
    evidence: dict[str, str],
    records_by_name: dict[str, str],
    reads: list[tuple[str, str]],
    replay_index: int,
    read_pairs: list[tuple[str, str]] | None = None,
    min_insert_gap_fraction: float = 0.0,
    replay_prefix: str = "direct_terminal_partial_post_bridge_mixed_gap_bridge",
    local_path_reads: list[tuple[str, str]] | None = None,
    force_gap_closest_local_path: bool = False,
) -> dict[str, str]:
    evidence_class = evidence.get("terminal_gap_bridge_evidence_class", "")
    if evidence_class != "single_read_spans_gap" and not (
        local_path_reads and evidence_class == "paired_reads_bridge_gap"
    ):
        return mixed_gap_bridge_applied_row(
            evidence,
            "skipped_terminal_evidence",
            "",
            "",
            [],
            "",
        )
    left_seq = oriented_gap_left_sequence(
        records_by_name.get(evidence.get("left_record", ""), ""),
        evidence.get("terminal_left_kmer", ""),
    )
    right_seq = oriented_gap_right_sequence(
        records_by_name.get(evidence.get("right_record", ""), ""),
        evidence.get("terminal_right_kmer", ""),
    )
    if not left_seq:
        return mixed_gap_bridge_applied_row(evidence, "missing_left_record", "", "", [], "")
    if not right_seq:
        return mixed_gap_bridge_applied_row(evidence, "missing_right_record", "", "", [], "")
    inserts = mixed_gap_bridge_inserts_from_reads(
        reads,
        evidence.get("terminal_left_kmer", ""),
        evidence.get("terminal_right_kmer", ""),
    )
    bridge_source = "single_read_insert"
    local_path = None
    local_path_summary = None
    terminal_pair_geometry = terminal_pair_bridge_geometry(
        read_pairs or [],
        evidence.get("terminal_left_kmer", ""),
        evidence.get("terminal_right_kmer", ""),
    )
    exact_source_summary = bridge_exact_source_summary(
        records_by_name,
        reads,
        evidence.get("terminal_left_kmer", ""),
        evidence.get("terminal_right_kmer", ""),
        int_or_zero(evidence.get("gap_bases", "")),
    )
    fuzzy_source_summary = bridge_fuzzy_source_summary(
        records_by_name,
        reads,
        evidence.get("terminal_left_kmer", ""),
        evidence.get("terminal_right_kmer", ""),
        int_or_zero(evidence.get("gap_bases", "")),
        max_flank_mismatches=1,
    )
    if local_path_reads:
        min_local_insert_bases = 0
        max_local_insert_bases = 0
        gap_bases = int_or_zero(evidence.get("gap_bases", ""))
        if min_insert_gap_fraction > 0 and gap_bases > 0:
            min_local_insert_bases = math.ceil(gap_bases * min_insert_gap_fraction)
            max_local_insert_bases = gap_bases
        local_path, local_path_summary = local_path_bridge_search_between_kmers(
            local_path_reads,
            evidence.get("terminal_left_kmer", ""),
            evidence.get("terminal_right_kmer", ""),
            int_or_zero(evidence.get("k", "")),
            max_steps=int_or_zero(evidence.get("gap_bases", "")) + 100,
            min_insert_bases=min_local_insert_bases,
            max_insert_bases=max_local_insert_bases,
        )
        add_local_path_pair_span_summary(
            local_path_summary,
            left_seq,
            right_seq,
            read_pairs or [],
            records_by_name,
            gap_bases,
        )
        if force_gap_closest_local_path:
            gap_closest_insert = local_path_gap_closest_insert_sequence(
                local_path_summary,
                gap_bases,
            )
            if gap_closest_insert is not None:
                replay_record = f"{replay_prefix}_{replay_index}"
                seq = left_seq + gap_closest_insert + right_seq
                return mixed_gap_bridge_applied_row(
                    evidence,
                    "applied",
                    replay_record,
                    gap_closest_insert,
                    [],
                    seq,
                    bridge_source="gap_closest_local_path_probe",
                    local_path_summary=local_path_summary,
                    terminal_pair_geometry=terminal_pair_geometry,
                    exact_source_summary=exact_source_summary,
                    fuzzy_source_summary=fuzzy_source_summary,
                )
    if not inserts:
        if local_path:
            selected = str(local_path["insert_sequence"])
            read_names = []
            mate_terminal_support = {}
            bridge_source = "local_path_insert"
            gap_bases = int_or_zero(evidence.get("gap_bases", ""))
            if (
                min_insert_gap_fraction > 0
                and gap_bases > 0
                and len(selected) < gap_bases * min_insert_gap_fraction
            ):
                return mixed_gap_bridge_applied_row(
                    evidence,
                    "local_path_insert_shorter_than_gap",
                    "",
                    selected,
                    read_names,
                    "",
                    mate_terminal_support=mate_terminal_support,
                    bridge_source=bridge_source,
                    local_path=local_path,
                    local_path_summary=local_path_summary,
                    terminal_pair_geometry=terminal_pair_geometry,
                    exact_source_summary=exact_source_summary,
                    fuzzy_source_summary=fuzzy_source_summary,
                )
            replay_record = f"{replay_prefix}_{replay_index}"
            seq = left_seq + selected + right_seq
            return mixed_gap_bridge_applied_row(
                evidence,
                "applied",
                replay_record,
                selected,
                read_names,
                seq,
                mate_terminal_support=mate_terminal_support,
                bridge_source=bridge_source,
                local_path=local_path,
                local_path_summary=local_path_summary,
                terminal_pair_geometry=terminal_pair_geometry,
                exact_source_summary=exact_source_summary,
                fuzzy_source_summary=fuzzy_source_summary,
            )
        return mixed_gap_bridge_applied_row(
            evidence,
            "no_read_bridge_insert",
            "",
            "",
            [],
            "",
            local_path_summary=local_path_summary,
            exact_source_summary=exact_source_summary,
            fuzzy_source_summary=fuzzy_source_summary,
        )
    selected, read_names = max(
        inserts.items(),
        key=lambda item: (len(item[1]), -len(item[0]), item[0]),
    )
    mate_terminal_support = selected_bridge_mate_terminal_support(
        read_names,
        read_pairs or [],
        evidence.get("terminal_left_kmer", ""),
        evidence.get("terminal_right_kmer", ""),
    )
    if local_path and len(local_path["insert_sequence"]) > len(selected):
        selected = str(local_path["insert_sequence"])
        bridge_source = "local_path_insert"
        read_names = []
    gap_bases = int_or_zero(evidence.get("gap_bases", ""))
    if (
        min_insert_gap_fraction > 0
        and gap_bases > 0
        and len(selected) < gap_bases * min_insert_gap_fraction
    ):
        return mixed_gap_bridge_applied_row(
            evidence,
            "local_path_insert_shorter_than_gap"
            if bridge_source == "local_path_insert"
            else "bridge_insert_shorter_than_gap",
            "",
            selected,
            read_names,
            "",
            distinct_bridge_inserts=len(inserts),
            mate_terminal_support=mate_terminal_support,
            bridge_source=bridge_source,
            local_path=local_path,
            local_path_summary=local_path_summary,
            terminal_pair_geometry=terminal_pair_geometry,
            exact_source_summary=exact_source_summary,
            fuzzy_source_summary=fuzzy_source_summary,
        )
    replay_record = f"{replay_prefix}_{replay_index}"
    seq = left_seq + selected + right_seq
    return mixed_gap_bridge_applied_row(
        evidence,
        "applied",
        replay_record,
        selected,
        read_names,
        seq,
        distinct_bridge_inserts=len(inserts),
        mate_terminal_support=mate_terminal_support,
        bridge_source=bridge_source,
        local_path=local_path,
        local_path_summary=local_path_summary,
        terminal_pair_geometry=terminal_pair_geometry,
        exact_source_summary=exact_source_summary,
        fuzzy_source_summary=fuzzy_source_summary,
    )


def mixed_gap_bridge_inserts_from_reads(
    reads: list[tuple[str, str]],
    left_kmer: str,
    right_kmer: str,
) -> dict[str, list[str]]:
    if not left_kmer or not right_kmer:
        return {}
    inserts: dict[str, list[str]] = {}
    for name, seq in reads:
        insert = mixed_gap_bridge_insert_from_read(seq, left_kmer, right_kmer)
        if insert is not None:
            inserts.setdefault(insert, []).append(name)
    return inserts


def bridge_exact_source_summary(
    records_by_name: dict[str, str],
    reads: list[tuple[str, str]],
    left_kmer: str,
    right_kmer: str,
    gap_bases: int,
) -> dict[str, str | int | list[str] | list[int]]:
    summary: dict[str, str | int | list[str] | list[int]] = {
        "source_count": 0,
        "near_gap_count": 0,
        "best_type": "",
        "best_name": "",
        "best_insert_bases": "",
        "best_gap_delta": "",
        "near_gap_insert_bases": [],
        "near_gap_names": [],
    }
    if not left_kmer or not right_kmer:
        return summary
    sources: list[tuple[str, str, str]] = [
        ("record", name, sequence) for name, sequence in records_by_name.items()
    ]
    sources.extend(("read", name, sequence) for name, sequence in reads)
    near_window = max(5, int(gap_bases * 0.05)) if gap_bases > 0 else 0
    best_key = None
    for source_type, name, sequence in sources:
        insert = mixed_gap_bridge_insert_from_read_orientation(
            sequence,
            left_kmer,
            right_kmer,
        )
        if insert is None:
            continue
        insert_bases = len(insert)
        gap_delta = insert_bases - gap_bases if gap_bases > 0 else 0
        summary["source_count"] = int(summary["source_count"]) + 1
        key = (abs(gap_delta), source_type != "record", insert_bases, name)
        if best_key is None or key < best_key:
            best_key = key
            summary["best_type"] = source_type
            summary["best_name"] = name
            summary["best_insert_bases"] = insert_bases
            summary["best_gap_delta"] = gap_delta if gap_bases > 0 else ""
        if gap_bases > 0 and abs(gap_delta) <= near_window:
            summary["near_gap_count"] = int(summary["near_gap_count"]) + 1
            assert isinstance(summary["near_gap_insert_bases"], list)
            assert isinstance(summary["near_gap_names"], list)
            summary["near_gap_insert_bases"].append(insert_bases)
            summary["near_gap_names"].append(f"{source_type}:{name}")
    return summary


def bridge_fuzzy_source_summary(
    records_by_name: dict[str, str],
    reads: list[tuple[str, str]],
    left_kmer: str,
    right_kmer: str,
    gap_bases: int,
    max_flank_mismatches: int,
) -> dict[str, str | int | list[str] | list[int]]:
    summary: dict[str, str | int | list[str] | list[int]] = {
        "max_flank_mismatches": max_flank_mismatches,
        "source_count": 0,
        "near_gap_count": 0,
        "best_type": "",
        "best_name": "",
        "best_insert_bases": "",
        "best_gap_delta": "",
        "best_flank_mismatches": "",
        "near_gap_insert_bases": [],
        "near_gap_names": [],
        "near_gap_flank_mismatches": [],
    }
    if not left_kmer or not right_kmer:
        return summary
    sources: list[tuple[str, str, str]] = [
        ("record", name, sequence) for name, sequence in records_by_name.items()
    ]
    sources.extend(("read", name, sequence) for name, sequence in reads)
    near_window = max(5, int(gap_bases * 0.05)) if gap_bases > 0 else 0
    best_key = None
    for source_type, name, sequence in sources:
        candidates = fuzzy_bridge_insert_candidates(
            sequence,
            left_kmer,
            right_kmer,
            max_flank_mismatches,
        )
        if not candidates:
            continue
        for insert_bases, flank_mismatches in candidates:
            gap_delta = insert_bases - gap_bases if gap_bases > 0 else 0
            summary["source_count"] = int(summary["source_count"]) + 1
            key = (
                abs(gap_delta),
                flank_mismatches,
                source_type != "record",
                insert_bases,
                name,
            )
            if best_key is None or key < best_key:
                best_key = key
                summary["best_type"] = source_type
                summary["best_name"] = name
                summary["best_insert_bases"] = insert_bases
                summary["best_gap_delta"] = gap_delta if gap_bases > 0 else ""
                summary["best_flank_mismatches"] = flank_mismatches
            if gap_bases > 0 and abs(gap_delta) <= near_window:
                summary["near_gap_count"] = int(summary["near_gap_count"]) + 1
                assert isinstance(summary["near_gap_insert_bases"], list)
                assert isinstance(summary["near_gap_names"], list)
                assert isinstance(summary["near_gap_flank_mismatches"], list)
                summary["near_gap_insert_bases"].append(insert_bases)
                summary["near_gap_names"].append(f"{source_type}:{name}")
                summary["near_gap_flank_mismatches"].append(flank_mismatches)
    return summary


def fuzzy_bridge_insert_candidates(
    seq: str,
    left_kmer: str,
    right_kmer: str,
    max_flank_mismatches: int,
) -> list[tuple[int, int]]:
    candidates: list[tuple[int, int]] = []
    for oriented_seq in (seq, reverse_complement(seq)):
        left_hits = fuzzy_kmer_hits(oriented_seq, left_kmer, max_flank_mismatches)
        right_hits = fuzzy_kmer_hits(oriented_seq, right_kmer, max_flank_mismatches)
        for left_start, left_mismatches in left_hits:
            left_end = left_start + len(left_kmer)
            for right_start, right_mismatches in right_hits:
                if right_start < left_end:
                    continue
                candidates.append(
                    (right_start - left_end, left_mismatches + right_mismatches)
                )
    return sorted(set(candidates))


def fuzzy_kmer_hits(
    seq: str,
    kmer: str,
    max_mismatches: int,
) -> list[tuple[int, int]]:
    if not seq or not kmer or len(seq) < len(kmer):
        return []
    hits = []
    k = len(kmer)
    for index in range(len(seq) - k + 1):
        window = seq[index : index + k]
        mismatches = hamming_mismatches_at_most(window, kmer, max_mismatches)
        if mismatches is not None:
            hits.append((index, mismatches))
    return hits


def hamming_mismatches_at_most(left: str, right: str, max_mismatches: int) -> int | None:
    if len(left) != len(right):
        return None
    mismatches = 0
    for left_base, right_base in zip(left, right):
        if left_base != right_base:
            mismatches += 1
            if mismatches > max_mismatches:
                return None
    return mismatches


def selected_bridge_mate_terminal_support(
    read_names: list[str],
    read_pairs: list[tuple[str, str]],
    left_kmer: str,
    right_kmer: str,
) -> dict[str, int]:
    support = {"any": 0, "left": 0, "right": 0, "both": 0}
    if not read_pairs or not left_kmer or not right_kmer:
        return support
    seen = set()
    for read_name in read_names:
        parsed = parse_synthetic_read_name(read_name)
        if parsed is None:
            continue
        index, side = parsed
        if index < 1 or index > len(read_pairs):
            continue
        key = (index, side)
        if key in seen:
            continue
        seen.add(key)
        mate_side = 1 if side == 2 else 2
        mate_sequence = read_pairs[index - 1][mate_side - 1]
        has_left = sequence_contains_oriented_kmer(mate_sequence, left_kmer)
        has_right = sequence_contains_oriented_kmer(mate_sequence, right_kmer)
        if has_left:
            support["left"] += 1
        if has_right:
            support["right"] += 1
        if has_left and has_right:
            support["both"] += 1
        if has_left or has_right:
            support["any"] += 1
    return support


def terminal_pair_bridge_geometry(
    read_pairs: list[tuple[str, str]],
    left_kmer: str,
    right_kmer: str,
) -> dict[str, str | int | list[int]]:
    support = {
        "any": 0,
        "same_read": 0,
        "split_mate": 0,
        "left_read1_right_read2": 0,
        "left_read2_right_read1": 0,
        "same_read_insert_bases": [],
    }
    if not read_pairs or not left_kmer or not right_kmer:
        return support
    for read1, read2 in read_pairs:
        read1_left = sequence_contains_oriented_kmer(read1, left_kmer)
        read1_right = sequence_contains_oriented_kmer(read1, right_kmer)
        read2_left = sequence_contains_oriented_kmer(read2, left_kmer)
        read2_right = sequence_contains_oriented_kmer(read2, right_kmer)
        has_left = read1_left or read2_left
        has_right = read1_right or read2_right
        if not (has_left and has_right):
            continue
        support["any"] += 1
        read1_insert = mixed_gap_bridge_insert_from_read_orientation(
            read1, left_kmer, right_kmer
        )
        read2_insert = mixed_gap_bridge_insert_from_read_orientation(
            read2, left_kmer, right_kmer
        )
        if read1_insert is not None or read2_insert is not None:
            support["same_read"] += 1
            support["same_read_insert_bases"].extend(
                len(insert)
                for insert in (read1_insert, read2_insert)
                if insert is not None
            )
        if read1_left and read2_right and read1_insert is None:
            support["split_mate"] += 1
            support["left_read1_right_read2"] += 1
        if read2_left and read1_right and read2_insert is None:
            support["split_mate"] += 1
            support["left_read2_right_read1"] += 1
    return support


def local_path_bridge_between_kmers(
    reads: list[tuple[str, str]],
    left_kmer: str,
    right_kmer: str,
    k: int,
    max_steps: int,
    min_insert_bases: int = 0,
    max_insert_bases: int = 0,
) -> dict[str, str | int] | None:
    path, _summary = local_path_bridge_search_between_kmers(
        reads,
        left_kmer,
        right_kmer,
        k,
        max_steps,
        min_insert_bases=min_insert_bases,
        max_insert_bases=max_insert_bases,
    )
    return path


def local_path_bridge_search_between_kmers(
    reads: list[tuple[str, str]],
    left_kmer: str,
    right_kmer: str,
    k: int,
    max_steps: int,
    min_insert_bases: int = 0,
    max_insert_bases: int = 0,
) -> tuple[dict[str, str | int] | None, dict[str, str | int | list[int] | list[str]]]:
    summary = {
        "candidate_count": 0,
        "accepted_count": 0,
        "shorter_count": 0,
        "overrun_count": 0,
        "best_shorter_insert_bases": "",
        "best_shorter_min_edge_support": "",
        "best_overrun_insert_bases": "",
        "best_overrun_min_edge_support": "",
        "candidate_insert_bases": [],
        "candidate_min_edge_supports": [],
        "candidate_insert_sequences": [],
        "candidate_length_step_gcd": "",
    }
    if not left_kmer or not right_kmer or k <= 0 or len(left_kmer) != k:
        return None, summary
    if len(right_kmer) != k or max_steps <= 0:
        return None, summary
    edges: dict[str, Counter[str]] = {}
    for _name, sequence in reads:
        if len(sequence) <= k:
            continue
        for index in range(len(sequence) - k):
            source = sequence[index : index + k]
            target = sequence[index + 1 : index + 1 + k]
            if set(source + target) <= {"A", "C", "G", "T"}:
                edges.setdefault(source, Counter())[target] += 1
    queue: list[tuple[int, int, str, str]] = [(-10**9, 0, left_kmer, left_kmer)]
    seen = {(left_kmer, 0)}
    while queue:
        negative_support, steps, node, sequence = heapq.heappop(queue)
        if node == right_kmer and steps > 0:
            insert = sequence[len(left_kmer) : -len(right_kmer)]
            min_edge_support = -negative_support
            summary["candidate_count"] += 1
            summary["candidate_insert_bases"].append(len(insert))
            summary["candidate_min_edge_supports"].append(min_edge_support)
            summary["candidate_insert_sequences"].append(insert)
            summary["candidate_length_step_gcd"] = local_path_length_step_gcd(
                summary["candidate_insert_bases"]
            )
            if len(insert) < min_insert_bases:
                summary["shorter_count"] += 1
                update_local_path_best_rejected(
                    summary,
                    "best_shorter",
                    len(insert),
                    min_edge_support,
                )
            elif max_insert_bases > 0 and len(insert) > max_insert_bases:
                summary["overrun_count"] += 1
                update_local_path_best_rejected(
                    summary,
                    "best_overrun",
                    len(insert),
                    min_edge_support,
                )
            else:
                summary["accepted_count"] += 1
                return {
                    "steps": steps,
                    "min_edge_support": min_edge_support,
                    "sequence": sequence,
                    "insert_sequence": insert,
                }, summary
        if steps >= max_steps:
            continue
        for target, support in edges.get(node, Counter()).most_common():
            next_key = (target, steps + 1)
            if next_key in seen:
                continue
            seen.add(next_key)
            heapq.heappush(
                queue,
                (
                    -min(-negative_support, support),
                    steps + 1,
                    target,
                    sequence + target[-1],
                ),
            )
    return None, summary


def update_local_path_best_rejected(
    summary: dict[str, str | int | list[int]],
    prefix: str,
    insert_bases: int,
    min_edge_support: int,
) -> None:
    bases_key = f"{prefix}_insert_bases"
    support_key = f"{prefix}_min_edge_support"
    previous_bases = summary.get(bases_key, "")
    previous_support = summary.get(support_key, "")
    if previous_bases == "":
        replace = True
    elif prefix == "best_overrun":
        replace = (
            (min_edge_support, -insert_bases)
            > (int(previous_support), -int(previous_bases))
        )
    else:
        replace = (
            (min_edge_support, insert_bases)
            > (int(previous_support), int(previous_bases))
        )
    if replace:
        summary[bases_key] = insert_bases
        summary[support_key] = min_edge_support


def local_path_length_step_gcd(lengths: list[int]) -> str:
    unique_lengths = sorted(set(lengths))
    if len(unique_lengths) < 2:
        return ""
    step = 0
    for left, right in zip(unique_lengths, unique_lengths[1:]):
        step = math.gcd(step, right - left)
    return str(step) if step > 0 else ""


def add_local_path_pair_span_summary(
    summary: dict[str, str | int | list[int] | list[str]] | None,
    left_seq: str,
    right_seq: str,
    read_pairs: list[tuple[str, str]],
    records_by_name: dict[str, str],
    gap_bases: int = 0,
) -> None:
    if not summary:
        return
    insert_sequences = summary.get("candidate_insert_sequences", [])
    insert_bases = summary.get("candidate_insert_bases", [])
    min_edge_supports = summary.get("candidate_min_edge_supports", [])
    if not isinstance(insert_sequences, list) or not isinstance(insert_bases, list):
        return
    library_spans = paired_read_span_distribution(records_by_name, read_pairs)
    p10 = percentile_nearest(library_spans, 0.10)
    median = percentile_nearest(library_spans, 0.50)
    p90 = percentile_nearest(library_spans, 0.90)
    summary["pair_span_library_p10"] = p10
    summary["pair_span_library_median"] = median
    summary["pair_span_library_p90"] = p90
    support_counts = []
    span_medians = []
    in_library_counts = []
    for insert in insert_sequences:
        if not isinstance(insert, str):
            support_counts.append(0)
            span_medians.append("")
            in_library_counts.append(0)
            continue
        stitched = left_seq + insert + right_seq
        spans = gap_crossing_pair_spans(stitched, len(left_seq), read_pairs)
        support_counts.append(len(spans))
        span_medians.append(percentile_nearest(spans, 0.50))
        if p10 == "" or p90 == "":
            in_library_counts.append(0)
        else:
            in_library_counts.append(sum(1 for span in spans if int(p10) <= span <= int(p90)))
    summary["candidate_pair_span_supports"] = support_counts
    summary["candidate_pair_span_medians"] = span_medians
    summary["candidate_pair_span_in_library_supports"] = in_library_counts
    best_index = best_pair_span_candidate_index(
        insert_bases,
        in_library_counts,
        span_medians,
        median,
    )
    if best_index is not None:
        summary["best_pair_span_insert_bases"] = insert_bases[best_index]
        summary["best_pair_span_support"] = in_library_counts[best_index]
        if gap_bases > 0:
            summary["best_pair_span_gap_delta"] = insert_bases[best_index] - gap_bases
            summary["best_pair_span_gap_fraction"] = format_float(
                insert_bases[best_index] / gap_bases
            )
    gap_closest_index = gap_closest_candidate_index(insert_bases, gap_bases)
    if gap_closest_index is not None:
        closest_bases = insert_bases[gap_closest_index]
        summary["gap_closest_insert_bases"] = closest_bases
        summary["gap_closest_gap_delta"] = closest_bases - gap_bases
        if isinstance(min_edge_supports, list) and gap_closest_index < len(
            min_edge_supports
        ):
            summary["gap_closest_min_edge_support"] = min_edge_supports[
                gap_closest_index
            ]
        if gap_closest_index < len(support_counts):
            summary["gap_closest_pair_span_support"] = support_counts[
                gap_closest_index
            ]
        if gap_closest_index < len(span_medians):
            summary["gap_closest_pair_span_median"] = span_medians[gap_closest_index]
        if gap_closest_index < len(in_library_counts):
            summary["gap_closest_pair_span_in_library_support"] = in_library_counts[
                gap_closest_index
            ]
    add_local_path_repeat_copy_conflict_summary(summary)


def local_path_gap_closest_insert_sequence(
    summary: dict[str, str | int | list[int] | list[str]] | None,
    gap_bases: int,
) -> str | None:
    if not summary:
        return None
    insert_bases = summary.get("candidate_insert_bases", [])
    insert_sequences = summary.get("candidate_insert_sequences", [])
    if not isinstance(insert_bases, list) or not isinstance(insert_sequences, list):
        return None
    index = gap_closest_candidate_index(insert_bases, gap_bases)
    if index is None or index >= len(insert_sequences):
        return None
    sequence = insert_sequences[index]
    return sequence if isinstance(sequence, str) else None


def add_local_path_repeat_copy_conflict_summary(
    summary: dict[str, str | int | list[int] | list[str]],
) -> None:
    best_bases = int_or_none(summary.get("best_pair_span_insert_bases", ""))
    closest_bases = int_or_none(summary.get("gap_closest_insert_bases", ""))
    best_support = int_or_none(summary.get("best_pair_span_support", ""))
    closest_support = int_or_none(
        summary.get("gap_closest_pair_span_in_library_support", "")
    )
    step_gcd = int_or_none(summary.get("candidate_length_step_gcd", ""))
    if best_bases is None or closest_bases is None:
        return
    support_margin = ""
    if best_support is not None and closest_support is not None:
        support_margin = best_support - closest_support
        summary["repeat_copy_pair_span_support_margin"] = support_margin
    if step_gcd and step_gcd > 0:
        step_delta = closest_bases - best_bases
        if step_delta % step_gcd == 0:
            summary["repeat_copy_step_delta"] = step_delta // step_gcd
    if best_bases == closest_bases:
        summary["repeat_copy_conflict_class"] = "gap_closest_pair_span_agree"
    elif isinstance(support_margin, int) and support_margin > 0:
        summary["repeat_copy_conflict_class"] = (
            "pair_span_prefers_different_repeat_copy"
        )
    elif isinstance(support_margin, int) and support_margin == 0:
        summary["repeat_copy_conflict_class"] = "gap_closest_tied_pair_span"
    else:
        summary["repeat_copy_conflict_class"] = "gap_closest_prefers_different_copy"


def paired_read_span_distribution(
    records_by_name: dict[str, str],
    read_pairs: list[tuple[str, str]],
) -> list[int]:
    spans = []
    if not records_by_name or not read_pairs:
        return spans
    for read1, read2 in read_pairs:
        for sequence in records_by_name.values():
            read1_hit = exact_read_hit(sequence, read1)
            if read1_hit is None:
                continue
            read2_hit = exact_read_hit(sequence, read2)
            if read2_hit is None:
                continue
            if read1_hit[2] == "+" and read2_hit[2] == "-":
                spans.append(
                    max(read1_hit[1], read2_hit[1])
                    - min(read1_hit[0], read2_hit[0])
                )
                break
    return spans


def gap_crossing_pair_spans(
    sequence: str,
    left_bases: int,
    read_pairs: list[tuple[str, str]],
) -> list[int]:
    spans = []
    if not sequence or left_bases <= 0 or not read_pairs:
        return spans
    for read1, read2 in read_pairs:
        read1_hit = exact_read_hit(sequence, read1)
        if read1_hit is None:
            continue
        read2_hit = exact_read_hit(sequence, read2)
        if read2_hit is None:
            continue
        if (read1_hit[2], read2_hit[2]) != ("+", "-"):
            continue
        if not (
            min(read1_hit[0], read2_hit[0]) < left_bases
            and max(read1_hit[1], read2_hit[1]) > left_bases
        ):
            continue
        spans.append(max(read1_hit[1], read2_hit[1]) - min(read1_hit[0], read2_hit[0]))
    return spans


def exact_read_hit(sequence: str, read: str) -> tuple[int, int, str] | None:
    if not sequence or not read:
        return None
    start = sequence.find(read)
    if start >= 0:
        return start, start + len(read), "+"
    rc = reverse_complement(read)
    start = sequence.find(rc)
    if start >= 0:
        return start, start + len(read), "-"
    return None


def percentile_nearest(values: list[int], fraction: float) -> int | str:
    if not values:
        return ""
    ordered = sorted(values)
    index = round((len(ordered) - 1) * fraction)
    return ordered[index]


def best_pair_span_candidate_index(
    insert_bases: list[int],
    in_library_counts: list[int],
    span_medians: list[int | str],
    library_median: int | str,
) -> int | None:
    if not insert_bases or not in_library_counts:
        return None
    best_index = None
    best_key = None
    for index, support in enumerate(in_library_counts):
        median = span_medians[index] if index < len(span_medians) else ""
        median_distance = 10**9
        if median != "" and library_median != "":
            median_distance = abs(int(median) - int(library_median))
        key = (support, -median_distance, -abs(insert_bases[index]))
        if best_key is None or key > best_key:
            best_key = key
            best_index = index
    return best_index


def gap_closest_candidate_index(insert_bases: list[int], gap_bases: int) -> int | None:
    if not insert_bases or gap_bases <= 0:
        return None
    best_index = None
    best_key = None
    for index, bases in enumerate(insert_bases):
        key = (abs(bases - gap_bases), bases < gap_bases, bases)
        if best_key is None or key < best_key:
            best_key = key
            best_index = index
    return best_index


def parse_synthetic_read_name(read_name: str) -> tuple[int, int] | None:
    parts = read_name.split("/")
    if len(parts) < 2 or not parts[0].startswith("read"):
        return None
    raw_index = parts[0][4:]
    if not raw_index.isdigit() or parts[1] not in {"1", "2"}:
        return None
    return int(raw_index), int(parts[1])


def sequence_contains_oriented_kmer(sequence: str, kmer: str) -> bool:
    if not sequence or not kmer:
        return False
    return kmer in sequence or kmer in reverse_complement(sequence)


def oriented_gap_left_sequence(sequence: str, terminal_left_kmer: str) -> str:
    if not sequence or not terminal_left_kmer:
        return sequence
    if sequence.endswith(terminal_left_kmer):
        return sequence
    rc = reverse_complement(sequence)
    if rc.endswith(terminal_left_kmer):
        return rc
    return sequence


def oriented_gap_right_sequence(sequence: str, terminal_right_kmer: str) -> str:
    if not sequence or not terminal_right_kmer:
        return sequence
    if sequence.startswith(terminal_right_kmer):
        return sequence
    rc = reverse_complement(sequence)
    if rc.startswith(terminal_right_kmer):
        return rc
    return sequence


def mixed_gap_bridge_insert_from_read(
    seq: str,
    left_kmer: str,
    right_kmer: str,
) -> str | None:
    left_index = seq.find(left_kmer)
    if left_index < 0:
        return None
    right_index = seq.find(right_kmer, left_index + len(left_kmer))
    if right_index < 0:
        return None
    return seq[left_index + len(left_kmer) : right_index]


def mixed_gap_bridge_insert_from_read_orientation(
    seq: str,
    left_kmer: str,
    right_kmer: str,
) -> str | None:
    return mixed_gap_bridge_insert_from_read(
        seq,
        left_kmer,
        right_kmer,
    ) or mixed_gap_bridge_insert_from_read(
        reverse_complement(seq),
        left_kmer,
        right_kmer,
    )


def mixed_gap_bridge_applied_row(
    evidence: dict[str, str],
    status: str,
    replay_record: str,
    selected_insert: str,
    read_names: list[str],
    stitched_sequence: str,
    distinct_bridge_inserts: int = 0,
    mate_terminal_support: dict[str, int] | None = None,
    bridge_source: str = "single_read_insert",
    local_path: dict[str, str | int] | None = None,
    local_path_summary: dict[str, str | int | list[int] | list[str]] | None = None,
    terminal_pair_geometry: dict[str, str | int | list[int]] | None = None,
    exact_source_summary: dict[str, str | int | list[int] | list[str]] | None = None,
    fuzzy_source_summary: dict[str, str | int | list[int] | list[str]] | None = None,
) -> dict[str, str]:
    mate_terminal_support = mate_terminal_support or {}
    local_path = local_path or {}
    local_path_summary = local_path_summary or {}
    terminal_pair_geometry = terminal_pair_geometry or {}
    exact_source_summary = exact_source_summary or {}
    fuzzy_source_summary = fuzzy_source_summary or {}
    same_read_insert_bases = terminal_pair_geometry.get("same_read_insert_bases", [])
    if isinstance(same_read_insert_bases, list):
        same_read_insert_bases_text = ";".join(
            str(value) for value in sorted(same_read_insert_bases)
        )
    else:
        same_read_insert_bases_text = str(same_read_insert_bases)
    candidate_insert_bases_text = local_path_summary_list_text(
        local_path_summary.get("candidate_insert_bases", [])
    )
    candidate_min_edge_supports_text = local_path_summary_list_text(
        local_path_summary.get("candidate_min_edge_supports", [])
    )
    candidate_pair_span_supports_text = local_path_summary_list_text(
        local_path_summary.get("candidate_pair_span_supports", [])
    )
    candidate_pair_span_medians_text = local_path_summary_list_text(
        local_path_summary.get("candidate_pair_span_medians", [])
    )
    candidate_pair_span_in_library_supports_text = local_path_summary_list_text(
        local_path_summary.get("candidate_pair_span_in_library_supports", [])
    )
    near_gap_insert_bases_text = local_path_summary_list_text(
        exact_source_summary.get("near_gap_insert_bases", [])
    )
    near_gap_names_text = local_path_summary_list_text(
        exact_source_summary.get("near_gap_names", [])
    )
    fuzzy_near_gap_insert_bases_text = local_path_summary_list_text(
        fuzzy_source_summary.get("near_gap_insert_bases", [])
    )
    fuzzy_near_gap_names_text = local_path_summary_list_text(
        fuzzy_source_summary.get("near_gap_names", [])
    )
    fuzzy_near_gap_flank_mismatches_text = local_path_summary_list_text(
        fuzzy_source_summary.get("near_gap_flank_mismatches", [])
    )
    return {
        "label": evidence.get("label", ""),
        "candidate_id": evidence.get("candidate_id", ""),
        "transcript": evidence.get("transcript", ""),
        "gap_side": evidence.get("gap_side", ""),
        "left_record": evidence.get("left_record", ""),
        "right_record": evidence.get("right_record", ""),
        "gap_bases": evidence.get("gap_bases", ""),
        "terminal_left_kmer": evidence.get("terminal_left_kmer", ""),
        "terminal_right_kmer": evidence.get("terminal_right_kmer", ""),
        "selected_bridge_insert_bases": str(len(selected_insert))
        if selected_insert
        else "",
        "selected_bridge_insert_sequence": selected_insert,
        "selected_bridge_support": str(len(read_names)),
        "selected_read_names": ";".join(read_names),
        "distinct_bridge_inserts": str(distinct_bridge_inserts)
        if distinct_bridge_inserts
        else "",
        "selected_bridge_insert_gap_delta": bridge_insert_gap_delta(
            evidence.get("gap_bases", ""),
            selected_insert,
        ),
        "selected_bridge_insert_gap_fraction": bridge_insert_gap_fraction(
            evidence.get("gap_bases", ""),
            selected_insert,
        ),
        "selected_bridge_mate_any_terminal_support": str(
            mate_terminal_support.get("any", 0)
        ),
        "selected_bridge_mate_left_terminal_support": str(
            mate_terminal_support.get("left", 0)
        ),
        "selected_bridge_mate_right_terminal_support": str(
            mate_terminal_support.get("right", 0)
        ),
        "selected_bridge_mate_both_terminal_support": str(
            mate_terminal_support.get("both", 0)
        ),
        "terminal_pair_any_support": str(terminal_pair_geometry.get("any", "")),
        "terminal_pair_same_read_support": str(
            terminal_pair_geometry.get("same_read", "")
        ),
        "terminal_pair_split_mate_support": str(
            terminal_pair_geometry.get("split_mate", "")
        ),
        "terminal_pair_left_read1_right_read2_support": str(
            terminal_pair_geometry.get("left_read1_right_read2", "")
        ),
        "terminal_pair_left_read2_right_read1_support": str(
            terminal_pair_geometry.get("left_read2_right_read1", "")
        ),
        "terminal_pair_same_read_insert_bases": same_read_insert_bases_text,
        "selected_bridge_source": bridge_source,
        "selected_bridge_local_path_steps": str(local_path.get("steps", ""))
        if local_path
        else "",
        "selected_bridge_local_path_min_edge_support": str(
            local_path.get("min_edge_support", "")
        )
        if local_path
        else "",
        "selected_bridge_local_path_sequence": str(local_path.get("sequence", ""))
        if local_path
        else "",
        "selected_bridge_local_path_candidate_count": str(
            local_path_summary.get("candidate_count", "")
        ),
        "selected_bridge_local_path_accepted_count": str(
            local_path_summary.get("accepted_count", "")
        ),
        "selected_bridge_local_path_shorter_count": str(
            local_path_summary.get("shorter_count", "")
        ),
        "selected_bridge_local_path_overrun_count": str(
            local_path_summary.get("overrun_count", "")
        ),
        "selected_bridge_local_path_best_shorter_insert_bases": str(
            local_path_summary.get("best_shorter_insert_bases", "")
        ),
        "selected_bridge_local_path_best_shorter_min_edge_support": str(
            local_path_summary.get("best_shorter_min_edge_support", "")
        ),
        "selected_bridge_local_path_best_overrun_insert_bases": str(
            local_path_summary.get("best_overrun_insert_bases", "")
        ),
        "selected_bridge_local_path_best_overrun_min_edge_support": str(
            local_path_summary.get("best_overrun_min_edge_support", "")
        ),
        "selected_bridge_local_path_candidate_insert_bases": candidate_insert_bases_text,
        "selected_bridge_local_path_candidate_min_edge_supports": (
            candidate_min_edge_supports_text
        ),
        "selected_bridge_local_path_candidate_length_step_gcd": str(
            local_path_summary.get("candidate_length_step_gcd", "")
        ),
        "selected_bridge_pair_span_library_median": str(
            local_path_summary.get("pair_span_library_median", "")
        ),
        "selected_bridge_pair_span_library_p10": str(
            local_path_summary.get("pair_span_library_p10", "")
        ),
        "selected_bridge_pair_span_library_p90": str(
            local_path_summary.get("pair_span_library_p90", "")
        ),
        "selected_bridge_local_path_candidate_pair_span_supports": (
            candidate_pair_span_supports_text
        ),
        "selected_bridge_local_path_candidate_pair_span_medians": (
            candidate_pair_span_medians_text
        ),
        "selected_bridge_local_path_candidate_pair_span_in_library_supports": (
            candidate_pair_span_in_library_supports_text
        ),
        "selected_bridge_local_path_best_pair_span_insert_bases": str(
            local_path_summary.get("best_pair_span_insert_bases", "")
        ),
        "selected_bridge_local_path_best_pair_span_support": str(
            local_path_summary.get("best_pair_span_support", "")
        ),
        "selected_bridge_local_path_best_pair_span_gap_delta": str(
            local_path_summary.get("best_pair_span_gap_delta", "")
        ),
        "selected_bridge_local_path_best_pair_span_gap_fraction": str(
            local_path_summary.get("best_pair_span_gap_fraction", "")
        ),
        "selected_bridge_local_path_gap_closest_insert_bases": str(
            local_path_summary.get("gap_closest_insert_bases", "")
        ),
        "selected_bridge_local_path_gap_closest_gap_delta": str(
            local_path_summary.get("gap_closest_gap_delta", "")
        ),
        "selected_bridge_local_path_gap_closest_min_edge_support": str(
            local_path_summary.get("gap_closest_min_edge_support", "")
        ),
        "selected_bridge_local_path_gap_closest_pair_span_support": str(
            local_path_summary.get("gap_closest_pair_span_support", "")
        ),
        "selected_bridge_local_path_gap_closest_pair_span_median": str(
            local_path_summary.get("gap_closest_pair_span_median", "")
        ),
        "selected_bridge_local_path_gap_closest_pair_span_in_library_support": str(
            local_path_summary.get("gap_closest_pair_span_in_library_support", "")
        ),
        "selected_bridge_local_path_repeat_copy_conflict_class": str(
            local_path_summary.get("repeat_copy_conflict_class", "")
        ),
        "selected_bridge_local_path_repeat_copy_step_delta": str(
            local_path_summary.get("repeat_copy_step_delta", "")
        ),
        "selected_bridge_local_path_repeat_copy_pair_span_support_margin": str(
            local_path_summary.get("repeat_copy_pair_span_support_margin", "")
        ),
        "selected_bridge_exact_source_count": str(
            exact_source_summary.get("source_count", "")
        ),
        "selected_bridge_exact_source_near_gap_count": str(
            exact_source_summary.get("near_gap_count", "")
        ),
        "selected_bridge_exact_source_best_type": str(
            exact_source_summary.get("best_type", "")
        ),
        "selected_bridge_exact_source_best_name": str(
            exact_source_summary.get("best_name", "")
        ),
        "selected_bridge_exact_source_best_insert_bases": str(
            exact_source_summary.get("best_insert_bases", "")
        ),
        "selected_bridge_exact_source_best_gap_delta": str(
            exact_source_summary.get("best_gap_delta", "")
        ),
        "selected_bridge_exact_source_near_gap_insert_bases": (
            near_gap_insert_bases_text
        ),
        "selected_bridge_exact_source_near_gap_names": near_gap_names_text,
        "selected_bridge_fuzzy_source_max_flank_mismatches": str(
            fuzzy_source_summary.get("max_flank_mismatches", "")
        ),
        "selected_bridge_fuzzy_source_count": str(
            fuzzy_source_summary.get("source_count", "")
        ),
        "selected_bridge_fuzzy_source_near_gap_count": str(
            fuzzy_source_summary.get("near_gap_count", "")
        ),
        "selected_bridge_fuzzy_source_best_type": str(
            fuzzy_source_summary.get("best_type", "")
        ),
        "selected_bridge_fuzzy_source_best_name": str(
            fuzzy_source_summary.get("best_name", "")
        ),
        "selected_bridge_fuzzy_source_best_insert_bases": str(
            fuzzy_source_summary.get("best_insert_bases", "")
        ),
        "selected_bridge_fuzzy_source_best_gap_delta": str(
            fuzzy_source_summary.get("best_gap_delta", "")
        ),
        "selected_bridge_fuzzy_source_best_flank_mismatches": str(
            fuzzy_source_summary.get("best_flank_mismatches", "")
        ),
        "selected_bridge_fuzzy_source_near_gap_insert_bases": (
            fuzzy_near_gap_insert_bases_text
        ),
        "selected_bridge_fuzzy_source_near_gap_names": fuzzy_near_gap_names_text,
        "selected_bridge_fuzzy_source_near_gap_flank_mismatches": (
            fuzzy_near_gap_flank_mismatches_text
        ),
        "status": status,
        "replay_record": replay_record,
        "stitched_bases": str(len(stitched_sequence)) if stitched_sequence else "",
        "stitched_sequence": stitched_sequence,
    }


def local_path_summary_list_text(values: object) -> str:
    if isinstance(values, list):
        return ";".join(str(value) for value in values)
    return str(values)


def bridge_insert_gap_delta(gap_bases: str, selected_insert: str) -> str:
    gap = int_or_zero(gap_bases)
    if gap <= 0 or not selected_insert:
        return ""
    return str(len(selected_insert) - gap)


def bridge_insert_gap_fraction(gap_bases: str, selected_insert: str) -> str:
    gap = int_or_zero(gap_bases)
    if gap <= 0 or not selected_insert:
        return ""
    return format_float(len(selected_insert) / gap)


def mixed_gap_bridge_header(row: dict[str, str]) -> str:
    return (
        f"{row['replay_record']} candidate={row['candidate_id']} "
        f"gap_side={row['gap_side']} left={row['left_record']} "
        f"right={row['right_record']} support={row['selected_bridge_support']}"
    )


def write_direct_terminal_partial_post_bridge_mixed_gap_bridge_priority(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
) -> list[dict[str, str]]:
    rows = []
    for case in cases:
        applied = read_tsv(
            case_paths(current_outdir, case)[
                "direct_terminal_partial_post_bridge_mixed_gap_bridge_applied"
            ]
        )
        for row in applied:
            rows.append(mixed_gap_bridge_priority_row(row))
    rows.sort(
        key=lambda row: (
            -float(row["priority_score"] or "0"),
            row["label"],
            row["candidate_id"],
        )
    )
    for rank, row in enumerate(rows, start=1):
        row["rank"] = str(rank)
    write_tsv(
        path,
        rows,
        DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_GAP_BRIDGE_PRIORITY_FIELDS,
    )
    return rows


def mixed_gap_bridge_priority_row(row: dict[str, str]) -> dict[str, str]:
    insert_fraction = float_or_zero(row.get("selected_bridge_insert_gap_fraction", ""))
    mate_both = int_or_zero(row.get("selected_bridge_mate_both_terminal_support", ""))
    mate_any = int_or_zero(row.get("selected_bridge_mate_any_terminal_support", ""))
    support = int_or_zero(row.get("selected_bridge_support", ""))
    distinct = int_or_zero(row.get("distinct_bridge_inserts", ""))
    priority_class, next_action = mixed_gap_bridge_priority_class(
        row.get("status", ""),
        insert_fraction,
        mate_both,
        mate_any,
        support,
    )
    priority_score = mixed_gap_bridge_priority_score(
        priority_class,
        insert_fraction,
        mate_both,
        mate_any,
        support,
        distinct,
    )
    return {
        "rank": "",
        "label": row.get("label", ""),
        "candidate_id": row.get("candidate_id", ""),
        "transcript": row.get("transcript", ""),
        "gap_side": row.get("gap_side", ""),
        "left_record": row.get("left_record", ""),
        "right_record": row.get("right_record", ""),
        "gap_bases": row.get("gap_bases", ""),
        "selected_bridge_insert_bases": row.get("selected_bridge_insert_bases", ""),
        "selected_bridge_insert_gap_delta": row.get(
            "selected_bridge_insert_gap_delta", ""
        ),
        "selected_bridge_insert_gap_fraction": row.get(
            "selected_bridge_insert_gap_fraction", ""
        ),
        "selected_bridge_support": row.get("selected_bridge_support", ""),
        "distinct_bridge_inserts": row.get("distinct_bridge_inserts", ""),
        "selected_bridge_mate_any_terminal_support": row.get(
            "selected_bridge_mate_any_terminal_support", ""
        ),
        "selected_bridge_mate_left_terminal_support": row.get(
            "selected_bridge_mate_left_terminal_support", ""
        ),
        "selected_bridge_mate_right_terminal_support": row.get(
            "selected_bridge_mate_right_terminal_support", ""
        ),
        "selected_bridge_mate_both_terminal_support": row.get(
            "selected_bridge_mate_both_terminal_support", ""
        ),
        "status": row.get("status", ""),
        "priority_class": priority_class,
        "next_action_hint": next_action,
        "priority_score": format_float(priority_score),
    }


def mixed_gap_bridge_priority_class(
    status: str,
    insert_fraction: float,
    mate_both: int,
    mate_any: int,
    support: int,
) -> tuple[str, str]:
    if status in {"skipped_terminal_evidence", "no_read_bridge_insert"}:
        return "unsupported_terminal_bridge", "do_not_materialize_without_new_evidence"
    if insert_fraction >= 0.9 and support > 0:
        return "near_complete_insert", "evaluate_strict_bridge_materialization"
    if mate_both > 0:
        return "mate_both_terminal_supported", "try_pair_consensus_gap_completion"
    if status == "bridge_insert_shorter_than_gap" and mate_any > 0:
        return "short_insert_mate_one_side", "inspect_pair_context_but_do_not_append"
    if status == "bridge_insert_shorter_than_gap":
        return "short_insert_no_pair_completion", "deprioritize_for_full_conversion"
    if status == "applied":
        return "applied_low_priority", "keep_gate_required"
    return "other", "inspect_manually"


def mixed_gap_bridge_priority_score(
    priority_class: str,
    insert_fraction: float,
    mate_both: int,
    mate_any: int,
    support: int,
    distinct: int,
) -> float:
    class_weight = {
        "near_complete_insert": 100.0,
        "mate_both_terminal_supported": 80.0,
        "short_insert_mate_one_side": 30.0,
        "applied_low_priority": 20.0,
        "short_insert_no_pair_completion": 10.0,
        "unsupported_terminal_bridge": 0.0,
        "other": 0.0,
    }.get(priority_class, 0.0)
    consistency_bonus = 2.0 if distinct == 1 and support > 1 else 0.0
    return (
        class_weight
        + insert_fraction * 10.0
        + min(support, 10) * 0.2
        + min(mate_both, 10) * 2.0
        + min(mate_any, 10) * 0.5
        + consistency_bonus
    )


def float_or_zero(value: str) -> float:
    if value == "":
        return 0.0
    return float(value)


def oriented_named_reads(left_path: Path, right_path: Path):
    return oriented_named_reads_from_pairs(
        list(read_pair_sequences(left_path, right_path))
    )


def oriented_named_reads_from_pairs(read_pairs: list[tuple[str, str]]):
    for index, (left_sequence, right_sequence) in enumerate(read_pairs, start=1):
        for side, sequence in (("1", left_sequence), ("2", right_sequence)):
            name = f"read{index}/{side}"
            yield name, sequence
            yield name + "/rc", reverse_complement(sequence)


def direct_terminal_partial_mixed_stitch_input_stage(args: argparse.Namespace) -> str:
    if args.run_direct_terminal_partial_post_bridge_gap_bridge_replay:
        return "direct_terminal_partial_post_bridge_gap_bridge"
    return "direct_terminal_partial_gap_bridge"


def run_direct_terminal_partial_post_bridge_mixed_stitch_replay(
    cases: list[Case],
    current_outdir: Path,
    eval_k: int,
    input_stage: str,
) -> None:
    candidates = read_tsv(
        current_outdir
        / "direct_terminal_partial_post_bridge_mixed_stitch_candidates.tsv"
    )
    for case in cases:
        paths = case_paths(current_outdir, case)
        materialize_direct_terminal_partial_post_bridge_mixed_stitch_case(
            case.label,
            paths[input_stage],
            paths["direct_terminal_partial_post_bridge_mixed_stitch"],
            paths["direct_terminal_partial_post_bridge_mixed_stitch_applied"],
            candidates,
        )
        command = build_eval_for_assembly_command(
            case,
            paths["direct_terminal_partial_post_bridge_mixed_stitch"],
            paths["direct_terminal_partial_post_bridge_mixed_stitch_eval"],
            paths["direct_terminal_partial_post_bridge_mixed_stitch_per_record"],
            paths["direct_terminal_partial_post_bridge_mixed_stitch_per_transcript"],
            eval_k,
        )
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)


def materialize_direct_terminal_partial_post_bridge_mixed_stitch_case(
    label: str,
    assembly: Path,
    out: Path,
    applied_out: Path,
    candidates: list[dict[str, str]],
) -> None:
    records = read_fasta_records(assembly)
    records_by_name = {fasta_record_name(header): seq for header, seq in records}
    appended = []
    applied_rows = []
    replay_index = 1
    for candidate in candidates:
        if candidate.get("label", "") != label:
            continue
        result = materialize_mixed_stitch_candidate(
            candidate,
            records_by_name,
            replay_index,
        )
        applied_rows.append(result)
        if result["status"] == "applied":
            appended.append((mixed_stitch_header(result), result["stitched_sequence"]))
            replay_index += 1
    write_fasta_records(out, records + appended)
    write_tsv(
        applied_out,
        [
            {
                key: value
                for key, value in row.items()
                if key in DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_STITCH_APPLIED_FIELDS
            }
            for row in applied_rows
        ],
        DIRECT_TERMINAL_PARTIAL_POST_BRIDGE_MIXED_STITCH_APPLIED_FIELDS,
    )


def materialize_mixed_stitch_candidate(
    candidate: dict[str, str],
    records_by_name: dict[str, str],
    replay_index: int,
) -> dict[str, str]:
    status = candidate.get("candidate_status", "")
    if status not in {"overlap_stitchable", "overlap_bound_with_residual_gap"}:
        return mixed_stitch_applied_row(candidate, "skipped_candidate_status", "", "")
    source_record = candidate.get("source_record", "")
    source_seq = oriented_stitch_sequence(
        records_by_name,
        source_record,
        candidate.get("source_orientation", ""),
    )
    if not source_seq:
        return mixed_stitch_applied_row(candidate, "missing_source_record", "", "")
    seq = source_seq
    stitched_records = [source_record]
    upstream_record = candidate.get("upstream_record", "")
    upstream_overlap = int_or_zero(
        candidate.get("upstream_source_sequence_overlap_bases", "")
    )
    if upstream_record and upstream_overlap > 0:
        upstream_seq = oriented_stitch_sequence(
            records_by_name,
            upstream_record,
            candidate.get("upstream_orientation", ""),
        )
        if not upstream_seq:
            return mixed_stitch_applied_row(candidate, "missing_upstream_record", "", "")
        seq = upstream_seq + seq[upstream_overlap:]
        stitched_records.insert(0, upstream_record)
    downstream_record = candidate.get("downstream_record", "")
    downstream_overlap = int_or_zero(
        candidate.get("source_downstream_sequence_overlap_bases", "")
    )
    if downstream_record and downstream_overlap > 0:
        downstream_seq = oriented_stitch_sequence(
            records_by_name,
            downstream_record,
            candidate.get("downstream_orientation", ""),
        )
        if not downstream_seq:
            return mixed_stitch_applied_row(candidate, "missing_downstream_record", "", "")
        seq = seq + downstream_seq[downstream_overlap:]
        stitched_records.append(downstream_record)
    if len(stitched_records) < 2:
        return mixed_stitch_applied_row(candidate, "no_stitchable_neighbor", "", "")
    replay_record = f"direct_terminal_partial_post_bridge_mixed_stitch_{replay_index}"
    return mixed_stitch_applied_row(
        candidate,
        "applied",
        replay_record,
        ";".join(stitched_records),
        stitched_sequence=seq,
    )


def mixed_stitch_applied_row(
    candidate: dict[str, str],
    status: str,
    replay_record: str,
    stitched_records: str,
    stitched_sequence: str = "",
) -> dict[str, str]:
    return {
        "label": candidate.get("label", ""),
        "candidate_id": candidate.get("candidate_id", ""),
        "transcript": candidate.get("transcript", ""),
        "source_record": candidate.get("source_record", ""),
        "upstream_record": candidate.get("upstream_record", ""),
        "downstream_record": candidate.get("downstream_record", ""),
        "upstream_source_sequence_overlap_bases": candidate.get(
            "upstream_source_sequence_overlap_bases", ""
        ),
        "source_downstream_sequence_overlap_bases": candidate.get(
            "source_downstream_sequence_overlap_bases", ""
        ),
        "candidate_status": candidate.get("candidate_status", ""),
        "stitch_action": candidate.get("stitch_action", ""),
        "status": status,
        "replay_record": replay_record,
        "stitched_records": stitched_records,
        "stitched_bases": str(len(stitched_sequence)) if stitched_sequence else "",
        "stitched_sequence": stitched_sequence,
    }


def mixed_stitch_header(row: dict[str, str]) -> str:
    return (
        f"{row['replay_record']} candidate={row['candidate_id']} "
        f"source={row['source_record']} stitch_action={row['stitch_action']} "
        f"stitched_records={row['stitched_records']}"
    )


def direct_applied_fasta_record_count(
    paths: dict[str, Path],
    applied_rows: list[dict[str, str]],
) -> int:
    applied_record_names = {
        row.get("replay_record", "")
        for row in applied_rows
        if row.get("status", "") == "applied" and row.get("replay_record", "")
    }
    return sum(
        1
        for header, _seq in read_fasta_records(paths["direct_terminal_partial_read_overhang"])
        if fasta_record_name(header) in applied_record_names
    )


def direct_applied_fasta_bases(
    paths: dict[str, Path],
    applied_rows: list[dict[str, str]],
) -> int:
    applied_record_names = {
        row.get("replay_record", "")
        for row in applied_rows
        if row.get("status", "") == "applied" and row.get("replay_record", "")
    }
    return sum(
        len(seq)
        for header, seq in read_fasta_records(paths["direct_terminal_partial_read_overhang"])
        if fasta_record_name(header) in applied_record_names
    )


def direct_terminal_partial_read_overhang_transcript_effect(
    paths: dict[str, Path],
    applied_rows: list[dict[str, str]],
) -> dict[str, object]:
    base_transcripts = read_transcripts(paths["per_transcript"])
    post_transcripts = read_transcripts(
        paths["direct_terminal_partial_read_overhang_per_transcript"]
    )
    status_delta_counts: Counter[str] = Counter()
    applied_transcripts = 0
    full_plus_gain = 0
    partial_or_full_gain = 0
    total_delta_covered_bases = 0
    total_largest_gap_reduction_bases = 0
    for applied in applied_rows:
        if applied.get("status", "") != "applied":
            continue
        for transcript in split_multi(applied.get("transcripts", "")):
            baseline = base_transcripts.get(transcript, {})
            post = post_transcripts.get(transcript, {})
            if not baseline or not post:
                continue
            applied_transcripts += 1
            baseline_status = baseline.get("status", "")
            post_status = post.get("status", "")
            delta = status_delta(baseline_status, post_status)
            status_delta_counts[delta] += 1
            if not_full_plus(baseline_status) and is_full_plus(post_status):
                full_plus_gain += 1
            if not_partial_or_full(baseline_status) and is_partial_or_full(post_status):
                partial_or_full_gain += 1
            total_delta_covered_bases += int_or_zero(
                delta_int(
                    baseline.get("covered_bases", ""),
                    post.get("covered_bases", ""),
                )
            )
            total_largest_gap_reduction_bases -= int_or_zero(
                delta_int(
                    baseline.get("largest_gap_bases", ""),
                    post.get("largest_gap_bases", ""),
                )
            )
    return {
        "applied_transcripts": applied_transcripts,
        "full_plus_gain": full_plus_gain,
        "partial_or_full_gain": partial_or_full_gain,
        "total_delta_covered_bases": total_delta_covered_bases,
        "total_largest_gap_reduction_bases": total_largest_gap_reduction_bases,
        "status_delta_counts": status_delta_counts,
    }


def write_direct_terminal_partial_read_overhang_as_assembly_gate(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows = [
        candidate_residual_read_overhang_as_assembly_gate_row(
            case.label,
            read_metric_tsv(case_paths(current_outdir, case)["eval"]),
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "direct_terminal_partial_read_overhang_eval"
                ]
            ),
            args,
        )
        for case in cases
    ]
    base_avg = averaged_metrics(
        [read_metric_tsv(case_paths(current_outdir, case)["eval"]) for case in cases]
    )
    replay_avg = averaged_metrics(
        [
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "direct_terminal_partial_read_overhang_eval"
                ]
            )
            for case in cases
        ]
    )
    rows.append(
        candidate_residual_read_overhang_as_assembly_gate_row(
            "total",
            base_avg,
            replay_avg,
            args,
        )
    )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_READ_OVERHANG_ASSEMBLY_GATE_FIELDS)
    return rows


def write_direct_terminal_partial_gap_bridge_gate(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows = [
        candidate_residual_read_overhang_as_assembly_gate_row(
            case.label,
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "direct_terminal_partial_read_overhang_eval"
                ]
            ),
            read_metric_tsv(
                case_paths(current_outdir, case)["direct_terminal_partial_gap_bridge_eval"]
            ),
            args,
        )
        for case in cases
    ]
    base_avg = averaged_metrics(
        [
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "direct_terminal_partial_read_overhang_eval"
                ]
            )
            for case in cases
        ]
    )
    replay_avg = averaged_metrics(
        [
            read_metric_tsv(
                case_paths(current_outdir, case)["direct_terminal_partial_gap_bridge_eval"]
            )
            for case in cases
        ]
    )
    rows.append(
        candidate_residual_read_overhang_as_assembly_gate_row(
            "total",
            base_avg,
            replay_avg,
            args,
        )
    )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_READ_OVERHANG_ASSEMBLY_GATE_FIELDS)
    return rows


def write_direct_terminal_partial_post_bridge_gap_bridge_gate(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows = [
        candidate_residual_read_overhang_as_assembly_gate_row(
            case.label,
            read_metric_tsv(
                case_paths(current_outdir, case)["direct_terminal_partial_gap_bridge_eval"]
            ),
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "direct_terminal_partial_post_bridge_gap_bridge_eval"
                ]
            ),
            args,
        )
        for case in cases
    ]
    base_avg = averaged_metrics(
        [
            read_metric_tsv(
                case_paths(current_outdir, case)["direct_terminal_partial_gap_bridge_eval"]
            )
            for case in cases
        ]
    )
    replay_avg = averaged_metrics(
        [
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "direct_terminal_partial_post_bridge_gap_bridge_eval"
                ]
            )
            for case in cases
        ]
    )
    rows.append(
        candidate_residual_read_overhang_as_assembly_gate_row(
            "total",
            base_avg,
            replay_avg,
            args,
        )
    )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_READ_OVERHANG_ASSEMBLY_GATE_FIELDS)
    return rows


def write_direct_terminal_partial_post_bridge_mixed_stitch_gate(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    args: argparse.Namespace,
    input_stage: str,
) -> list[dict[str, str]]:
    input_eval_key = f"{input_stage}_eval"
    rows = [
        candidate_residual_read_overhang_as_assembly_gate_row(
            case.label,
            read_metric_tsv(case_paths(current_outdir, case)[input_eval_key]),
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "direct_terminal_partial_post_bridge_mixed_stitch_eval"
                ]
            ),
            args,
        )
        for case in cases
    ]
    base_avg = averaged_metrics(
        [
            read_metric_tsv(case_paths(current_outdir, case)[input_eval_key])
            for case in cases
        ]
    )
    replay_avg = averaged_metrics(
        [
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "direct_terminal_partial_post_bridge_mixed_stitch_eval"
                ]
            )
            for case in cases
        ]
    )
    rows.append(
        candidate_residual_read_overhang_as_assembly_gate_row(
            "total",
            base_avg,
            replay_avg,
            args,
        )
    )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_READ_OVERHANG_ASSEMBLY_GATE_FIELDS)
    return rows


def write_direct_terminal_partial_post_bridge_mixed_gap_bridge_gate(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    args: argparse.Namespace,
    input_stage: str,
) -> list[dict[str, str]]:
    input_eval_key = f"{input_stage}_eval"
    rows = [
        candidate_residual_read_overhang_as_assembly_gate_row(
            case.label,
            read_metric_tsv(case_paths(current_outdir, case)[input_eval_key]),
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "direct_terminal_partial_post_bridge_mixed_gap_bridge_eval"
                ]
            ),
            args,
        )
        for case in cases
    ]
    base_avg = averaged_metrics(
        [
            read_metric_tsv(case_paths(current_outdir, case)[input_eval_key])
            for case in cases
        ]
    )
    replay_avg = averaged_metrics(
        [
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "direct_terminal_partial_post_bridge_mixed_gap_bridge_eval"
                ]
            )
            for case in cases
        ]
    )
    rows.append(
        candidate_residual_read_overhang_as_assembly_gate_row(
            "total",
            base_avg,
            replay_avg,
            args,
        )
    )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_READ_OVERHANG_ASSEMBLY_GATE_FIELDS)
    return rows


def write_full_kmer_internal_interval_stitch_gate(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows = [
        candidate_residual_read_overhang_as_assembly_gate_row(
            case.label,
            read_metric_tsv(case_paths(current_outdir, case)["eval"]),
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "full_kmer_internal_interval_stitch_eval"
                ]
            ),
            args,
        )
        for case in cases
    ]
    base_avg = averaged_metrics(
        [read_metric_tsv(case_paths(current_outdir, case)["eval"]) for case in cases]
    )
    replay_avg = averaged_metrics(
        [
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "full_kmer_internal_interval_stitch_eval"
                ]
            )
            for case in cases
        ]
    )
    rows.append(
        candidate_residual_read_overhang_as_assembly_gate_row(
            "total",
            base_avg,
            replay_avg,
            args,
        )
    )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_READ_OVERHANG_ASSEMBLY_GATE_FIELDS)
    return rows


def write_full_kmer_internal_interval_gap_bridge_gate(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows = [
        candidate_residual_read_overhang_as_assembly_gate_row(
            case.label,
            read_metric_tsv(case_paths(current_outdir, case)["eval"]),
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "full_kmer_internal_interval_gap_bridge_eval"
                ]
            ),
            args,
        )
        for case in cases
    ]
    base_avg = averaged_metrics(
        [read_metric_tsv(case_paths(current_outdir, case)["eval"]) for case in cases]
    )
    replay_avg = averaged_metrics(
        [
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "full_kmer_internal_interval_gap_bridge_eval"
                ]
            )
            for case in cases
        ]
    )
    rows.append(
        candidate_residual_read_overhang_as_assembly_gate_row(
            "total",
            base_avg,
            replay_avg,
            args,
        )
    )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_READ_OVERHANG_ASSEMBLY_GATE_FIELDS)
    return rows


def write_full_kmer_internal_interval_gap_closest_probe_gate(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows = [
        candidate_residual_read_overhang_as_assembly_gate_row(
            case.label,
            read_metric_tsv(case_paths(current_outdir, case)["eval"]),
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "full_kmer_internal_interval_gap_closest_probe_eval"
                ]
            ),
            args,
        )
        for case in cases
    ]
    base_avg = averaged_metrics(
        [read_metric_tsv(case_paths(current_outdir, case)["eval"]) for case in cases]
    )
    replay_avg = averaged_metrics(
        [
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "full_kmer_internal_interval_gap_closest_probe_eval"
                ]
            )
            for case in cases
        ]
    )
    rows.append(
        candidate_residual_read_overhang_as_assembly_gate_row(
            "total",
            base_avg,
            replay_avg,
            args,
        )
    )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_READ_OVERHANG_ASSEMBLY_GATE_FIELDS)
    return rows


def write_full_kmer_internal_interval_gap_closest_safe_probe_gate(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows = [
        candidate_residual_read_overhang_as_assembly_gate_row(
            case.label,
            read_metric_tsv(case_paths(current_outdir, case)["eval"]),
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "full_kmer_internal_interval_gap_closest_safe_probe_eval"
                ]
            ),
            args,
        )
        for case in cases
    ]
    base_avg = averaged_metrics(
        [read_metric_tsv(case_paths(current_outdir, case)["eval"]) for case in cases]
    )
    replay_avg = averaged_metrics(
        [
            read_metric_tsv(
                case_paths(current_outdir, case)[
                    "full_kmer_internal_interval_gap_closest_safe_probe_eval"
                ]
            )
            for case in cases
        ]
    )
    rows.append(
        candidate_residual_read_overhang_as_assembly_gate_row(
            "total",
            base_avg,
            replay_avg,
            args,
        )
    )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_READ_OVERHANG_ASSEMBLY_GATE_FIELDS)
    return rows


def write_full_kmer_internal_interval_gap_closest_safe_probe_summary(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
) -> list[dict[str, str]]:
    artifacts = read_tsv(
        current_outdir / "full_kmer_internal_interval_gap_closest_probe_artifacts.tsv"
    )
    filters = read_tsv(
        current_outdir / "full_kmer_internal_interval_gap_closest_safe_probe_filter.tsv"
    )
    gate_rows = {
        row.get("label", ""): row
        for row in read_tsv(
            current_outdir / "full_kmer_internal_interval_gap_closest_safe_probe_gate.tsv"
        )
    }
    rows = [
        full_kmer_internal_interval_gap_closest_safe_probe_summary_row(
            case.label,
            artifacts,
            filters,
            gate_rows.get(case.label, {}),
        )
        for case in cases
    ]
    rows.append(
        full_kmer_internal_interval_gap_closest_safe_probe_summary_row(
            "total",
            artifacts,
            filters,
            gate_rows.get("total", {}),
        )
    )
    write_tsv(path, rows, FULL_KMER_INTERNAL_GAP_CLOSEST_SAFE_PROBE_SUMMARY_FIELDS)
    return rows


def write_full_kmer_internal_interval_gap_closest_blocked_evidence_worklist(
    path: Path,
    current_outdir: Path,
) -> list[dict[str, str]]:
    artifacts = read_tsv(
        current_outdir / "full_kmer_internal_interval_gap_closest_probe_artifacts.tsv"
    )
    filters_by_record = {
        (row.get("label", ""), row.get("replay_record", "")): row
        for row in read_tsv(
            current_outdir
            / "full_kmer_internal_interval_gap_closest_safe_probe_filter.tsv"
        )
        if row.get("filter_status", "") == "blocked"
    }
    rows = []
    for artifact in artifacts:
        key = (artifact.get("label", ""), artifact.get("replay_record", ""))
        if key not in filters_by_record:
            continue
        rows.append(gap_closest_blocked_evidence_worklist_row(artifact))
    rows.sort(key=lambda row: int(row["priority_score"]), reverse=True)
    for index, row in enumerate(rows, start=1):
        row["rank"] = str(index)
    write_tsv(path, rows, FULL_KMER_INTERNAL_GAP_CLOSEST_BLOCKED_EVIDENCE_FIELDS)
    return rows


def write_full_kmer_internal_interval_gap_closest_pair_span_override_audit(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
) -> list[dict[str, str]]:
    blocked = {
        (row.get("label", ""), row.get("replay_record", ""))
        for row in read_tsv(
            current_outdir
            / "full_kmer_internal_interval_gap_closest_safe_probe_filter.tsv"
        )
        if row.get("filter_status", "") == "blocked"
    }
    rows = []
    for case in cases:
        paths = case_paths(current_outdir, case)
        for applied in read_tsv(
            paths["full_kmer_internal_interval_gap_closest_probe_applied"]
        ):
            key = (case.label, applied.get("replay_record", ""))
            if key not in blocked:
                continue
            rows.append(
                gap_closest_pair_span_override_audit_row(case.label, applied)
            )
    write_tsv(path, rows, FULL_KMER_INTERNAL_GAP_CLOSEST_PAIR_SPAN_OVERRIDE_FIELDS)
    return rows


def gap_closest_pair_span_override_audit_row(
    label: str,
    applied: dict[str, str],
) -> dict[str, str]:
    insert_bases = parse_int_list(
        applied.get("selected_bridge_local_path_candidate_insert_bases", "")
    )
    supports = parse_int_list(
        applied.get(
            "selected_bridge_local_path_candidate_pair_span_in_library_supports", ""
        )
    )
    medians = parse_int_list(
        applied.get("selected_bridge_local_path_candidate_pair_span_medians", "")
    )
    library_median = int_or_none(applied.get("selected_bridge_pair_span_library_median", ""))
    gap_bases = int_or_zero(applied.get("gap_bases", ""))
    gap_index = gap_closest_candidate_index(insert_bases, gap_bases)
    best_index = best_pair_span_candidate_index(
        insert_bases,
        supports,
        medians,
        library_median if library_median is not None else "",
    )
    gap_support = list_int_get(supports, gap_index)
    best_support = list_int_get(supports, best_index)
    gap_median = list_int_get(medians, gap_index)
    best_median = list_int_get(medians, best_index)
    support_deficit_to_tie = max(0, best_support - gap_support)
    support_deficit_to_win = max(0, best_support - gap_support + 1)
    return {
        "label": label,
        "candidate_id": applied.get("candidate_id", ""),
        "transcript": applied.get("transcript", ""),
        "replay_record": applied.get("replay_record", ""),
        "gap_bases": applied.get("gap_bases", ""),
        "candidate_insert_bases": ";".join(str(value) for value in insert_bases),
        "candidate_pair_span_in_library_supports": ";".join(
            str(value) for value in supports
        ),
        "candidate_pair_span_medians": ";".join(str(value) for value in medians),
        "library_median": "" if library_median is None else str(library_median),
        "gap_closest_insert_bases": list_int_value(insert_bases, gap_index),
        "gap_closest_support": str(gap_support),
        "gap_closest_median": str(gap_median) if gap_median >= 0 else "",
        "gap_closest_median_distance": median_distance_text(gap_median, library_median),
        "best_pair_span_insert_bases": list_int_value(insert_bases, best_index),
        "best_pair_span_support": str(best_support),
        "best_pair_span_median": str(best_median) if best_median >= 0 else "",
        "best_pair_span_median_distance": median_distance_text(best_median, library_median),
        "support_deficit_to_tie": str(support_deficit_to_tie),
        "support_deficit_to_win": str(support_deficit_to_win),
        "override_status": gap_closest_pair_span_override_status(
            gap_support,
            best_support,
            gap_median,
            best_median,
            library_median,
        ),
    }


def parse_int_list(value: str) -> list[int]:
    out = []
    for item in split_multi(value):
        parsed = int_or_none(item)
        if parsed is not None:
            out.append(parsed)
    return out


def list_int_get(values: list[int], index: int | None) -> int:
    if index is None or index < 0 or index >= len(values):
        return -1
    return values[index]


def list_int_value(values: list[int], index: int | None) -> str:
    value = list_int_get(values, index)
    return "" if value < 0 else str(value)


def median_distance_text(median: int, library_median: int | None) -> str:
    if median < 0 or library_median is None:
        return ""
    return str(abs(median - library_median))


def gap_closest_pair_span_override_status(
    gap_support: int,
    best_support: int,
    gap_median: int,
    best_median: int,
    library_median: int | None,
) -> str:
    if gap_support < 0 or best_support < 0:
        return "missing_pair_span_candidates"
    if gap_support > best_support:
        return "gap_closest_support_wins"
    if gap_support == best_support:
        gap_distance = abs(gap_median - library_median) if gap_median >= 0 and library_median is not None else 10**9
        best_distance = abs(best_median - library_median) if best_median >= 0 and library_median is not None else 10**9
        return (
            "gap_closest_tie_breaks_by_median"
            if gap_distance < best_distance
            else "gap_closest_support_tied_not_better"
        )
    return "gap_closest_support_deficit"


def gap_closest_blocked_evidence_worklist_row(
    artifact: dict[str, str],
) -> dict[str, str]:
    exact_near_gap = int_or_zero(
        artifact.get("selected_bridge_exact_source_near_gap_count", "")
    )
    fuzzy_near_gap = int_or_zero(
        artifact.get("selected_bridge_fuzzy_source_near_gap_count", "")
    )
    repeat_conflict = artifact.get(
        "selected_bridge_local_path_repeat_copy_conflict_class", ""
    )
    support_margin = int_or_zero(
        artifact.get("selected_bridge_local_path_repeat_copy_pair_span_support_margin", "")
    )
    gap_delta = abs(int_or_zero(artifact.get("selected_bridge_insert_gap_delta", "")))
    artifact_penalty = 25 if artifact.get("artifact_class", "") else 0
    priority_score = (
        100
        + artifact_penalty
        + max(0, support_margin) * 5
        + gap_delta
        + (30 if exact_near_gap == 0 and fuzzy_near_gap == 0 else 0)
        + (20 if repeat_conflict else 0)
    )
    return {
        "rank": "",
        "label": artifact.get("label", ""),
        "candidate_id": artifact.get("candidate_id", ""),
        "transcript": artifact.get("transcript", ""),
        "replay_record": artifact.get("replay_record", ""),
        "gap_bases": artifact.get("gap_bases", ""),
        "gap_closest_insert_bases": artifact.get("selected_bridge_insert_bases", ""),
        "gap_delta": artifact.get("selected_bridge_insert_gap_delta", ""),
        "best_pair_span_insert_bases": artifact.get(
            "selected_bridge_local_path_best_pair_span_insert_bases", ""
        ),
        "repeat_copy_conflict_class": repeat_conflict,
        "repeat_copy_step_delta": artifact.get(
            "selected_bridge_local_path_repeat_copy_step_delta", ""
        ),
        "pair_span_support_margin": artifact.get(
            "selected_bridge_local_path_repeat_copy_pair_span_support_margin", ""
        ),
        "gap_closest_in_library_support": artifact.get(
            "selected_bridge_local_path_gap_closest_pair_span_in_library_support", ""
        ),
        "exact_near_gap_count": str(exact_near_gap),
        "fuzzy_near_gap_count": str(fuzzy_near_gap),
        "artifact_class": artifact.get("artifact_class", ""),
        "recommended_evidence": gap_closest_blocked_recommended_evidence(
            exact_near_gap,
            fuzzy_near_gap,
            repeat_conflict,
            support_margin,
        ),
        "priority_score": str(priority_score),
    }


def gap_closest_blocked_recommended_evidence(
    exact_near_gap: int,
    fuzzy_near_gap: int,
    repeat_conflict: str,
    support_margin: int,
) -> str:
    needs = []
    if exact_near_gap == 0 and fuzzy_near_gap == 0:
        needs.append("independent_near_gap_source")
    if repeat_conflict:
        if support_margin > 0:
            needs.append("repeat_copy_pair_span_override")
        else:
            needs.append("repeat_copy_tie_breaker")
    return ";".join(needs) if needs else "review_candidate_artifact"


def full_kmer_internal_interval_gap_closest_safe_probe_summary_row(
    label: str,
    artifacts: list[dict[str, str]],
    filters: list[dict[str, str]],
    gate: dict[str, str],
) -> dict[str, str]:
    selected_artifacts = [
        row
        for row in artifacts
        if label == "total" or row.get("label", "") == label
    ]
    selected_filters = [
        row
        for row in filters
        if label == "total" or row.get("label", "") == label
    ]
    blocked = [
        row for row in selected_filters if row.get("filter_status", "") == "blocked"
    ]
    kept = [
        row
        for row in selected_filters
        if row.get("filter_status", "") == "kept_for_safe_probe"
    ]
    return {
        "label": label,
        "raw_applied_records": str(len(selected_artifacts)),
        "artifact_records": str(
            sum(
                1
                for row in selected_artifacts
                if row.get("artifact_class", "") != "no_record_artifact"
            )
        ),
        "blocked_records": str(len(blocked)),
        "kept_probe_records": str(len(kept)),
        "blocked_actions": counter_text(
            Counter(row.get("recommended_action", "") for row in blocked)
        ),
        "kept_actions": counter_text(
            Counter(row.get("recommended_action", "") for row in kept)
        ),
        "safe_gate_status": gate.get("gate_status", ""),
        "safe_gate_reasons": gate.get("reasons", ""),
    }


def write_full_kmer_internal_interval_gap_closest_probe_artifacts(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
) -> list[dict[str, str]]:
    rows = []
    for case in cases:
        paths = case_paths(current_outdir, case)
        base_records = {row["record"]: row for row in read_tsv(paths["per_record"])}
        probe_records = {
            row["record"]: row
            for row in read_tsv(
                paths["full_kmer_internal_interval_gap_closest_probe_per_record"]
            )
        }
        for applied in read_tsv(
            paths["full_kmer_internal_interval_gap_closest_probe_applied"]
        ):
            if applied.get("status") != "applied":
                continue
            replay_record = applied.get("replay_record", "")
            record = probe_records.get(replay_record, {})
            rows.append(
                full_kmer_internal_interval_gap_closest_probe_artifact_row(
                    case.label,
                    applied,
                    replay_record,
                    record,
                    replay_record in base_records,
                )
            )
    write_tsv(path, rows, FULL_KMER_INTERNAL_GAP_CLOSEST_PROBE_ARTIFACT_FIELDS)
    return rows


def full_kmer_internal_interval_gap_closest_probe_artifact_row(
    label: str,
    applied: dict[str, str],
    replay_record: str,
    record: dict[str, str],
    existed_in_base: bool,
) -> dict[str, str]:
    record_status = record.get("status", "missing_eval_record")
    artifact_class = gap_closest_probe_artifact_class(record_status, record)
    record_delta_class = "existing_record" if existed_in_base else "new_record"
    recommended_action = gap_closest_probe_recommended_action(applied, artifact_class)
    return {
        "label": label,
        "candidate_id": applied.get("candidate_id", ""),
        "transcript": applied.get("transcript", ""),
        "replay_record": replay_record,
        "record_delta_class": record_delta_class,
        "artifact_class": artifact_class,
        "record_status": record_status,
        "record_length": record.get("length", ""),
        "best_truth_kmer_transcript": record.get("best_truth_kmer_transcript", ""),
        "best_truth_kmer_coverage": record.get("best_truth_kmer_coverage", ""),
        "truth_kmer_precision": record.get("truth_kmer_precision", ""),
        "uncontained_truth_kmer_supported": record.get(
            "uncontained_truth_kmer_supported", ""
        ),
        "gap_bases": applied.get("gap_bases", ""),
        "selected_bridge_insert_bases": applied.get("selected_bridge_insert_bases", ""),
        "selected_bridge_insert_gap_delta": applied.get(
            "selected_bridge_insert_gap_delta", ""
        ),
        "selected_bridge_local_path_gap_closest_pair_span_in_library_support": applied.get(
            "selected_bridge_local_path_gap_closest_pair_span_in_library_support",
            "",
        ),
        "selected_bridge_local_path_best_pair_span_insert_bases": applied.get(
            "selected_bridge_local_path_best_pair_span_insert_bases", ""
        ),
        "selected_bridge_local_path_repeat_copy_conflict_class": applied.get(
            "selected_bridge_local_path_repeat_copy_conflict_class", ""
        ),
        "selected_bridge_local_path_repeat_copy_step_delta": applied.get(
            "selected_bridge_local_path_repeat_copy_step_delta", ""
        ),
        "selected_bridge_local_path_repeat_copy_pair_span_support_margin": applied.get(
            "selected_bridge_local_path_repeat_copy_pair_span_support_margin", ""
        ),
        "selected_bridge_exact_source_near_gap_count": applied.get(
            "selected_bridge_exact_source_near_gap_count", ""
        ),
        "selected_bridge_fuzzy_source_near_gap_count": applied.get(
            "selected_bridge_fuzzy_source_near_gap_count", ""
        ),
        "recommended_action": recommended_action,
    }


def gap_closest_probe_artifact_class(
    record_status: str,
    record: dict[str, str],
) -> str:
    if record_status == "missing_eval_record":
        return "missing_eval_record"
    classes = []
    if record_status not in {"truth_contained", "truth_exact"}:
        classes.append(record_status or "unknown_status")
    if record.get("uncontained_truth_kmer_supported") == "1":
        classes.append("uncontained_truth_kmer_supported")
    return ";".join(classes) if classes else "no_record_artifact"


def gap_closest_probe_recommended_action(
    applied: dict[str, str],
    artifact_class: str,
) -> str:
    repeat_conflict = applied.get(
        "selected_bridge_local_path_repeat_copy_conflict_class", ""
    )
    exact_near_gap = int(applied.get("selected_bridge_exact_source_near_gap_count", "0") or 0)
    fuzzy_near_gap = int(applied.get("selected_bridge_fuzzy_source_near_gap_count", "0") or 0)
    if artifact_class != "no_record_artifact":
        if repeat_conflict and exact_near_gap == 0 and fuzzy_near_gap == 0:
            return "block_until_independent_near_gap_or_repeat_copy_evidence"
        return "block_until_candidate_improves_recall_without_artifact"
    if repeat_conflict:
        return "require_repeat_copy_evidence_before_promotion"
    return "eligible_for_broader_probe_gate"


def write_full_kmer_internal_repeat_copy_worklist(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for case in cases:
        applied_path = case_paths(current_outdir, case)[
            "full_kmer_internal_interval_gap_bridge_applied"
        ]
        if not applied_path.exists():
            continue
        for row in read_tsv(applied_path):
            worklist_row = full_kmer_internal_repeat_copy_worklist_row(row)
            if worklist_row is not None:
                rows.append(worklist_row)
    rows.sort(
        key=lambda row: (
            -int_or_zero(row["priority_score"]),
            row["label"],
            row["candidate_id"],
        )
    )
    for rank, row in enumerate(rows, start=1):
        row["rank"] = str(rank)
    write_tsv(path, rows, FULL_KMER_INTERNAL_REPEAT_COPY_WORKLIST_FIELDS)
    return rows


def full_kmer_internal_repeat_copy_worklist_row(
    row: dict[str, str],
) -> dict[str, str] | None:
    conflict_class = row.get(
        "selected_bridge_local_path_repeat_copy_conflict_class", ""
    )
    if not conflict_class:
        return None
    near_gap_exact = row.get("selected_bridge_exact_source_near_gap_count", "")
    support_margin = row.get(
        "selected_bridge_local_path_repeat_copy_pair_span_support_margin", ""
    )
    recommended_action = repeat_copy_recommended_action(
        conflict_class,
        row.get("status", ""),
        near_gap_exact,
    )
    return {
        "rank": "",
        "label": row.get("label", ""),
        "candidate_id": row.get("candidate_id", ""),
        "transcript": row.get("transcript", ""),
        "gap_side": row.get("gap_side", ""),
        "left_record": row.get("left_record", ""),
        "right_record": row.get("right_record", ""),
        "gap_bases": row.get("gap_bases", ""),
        "repeat_copy_conflict_class": conflict_class,
        "repeat_copy_step_delta": row.get(
            "selected_bridge_local_path_repeat_copy_step_delta", ""
        ),
        "repeat_copy_pair_span_support_margin": support_margin,
        "candidate_insert_bases": row.get(
            "selected_bridge_local_path_candidate_insert_bases", ""
        ),
        "candidate_pair_span_in_library_supports": row.get(
            "selected_bridge_local_path_candidate_pair_span_in_library_supports", ""
        ),
        "gap_closest_insert_bases": row.get(
            "selected_bridge_local_path_gap_closest_insert_bases", ""
        ),
        "gap_closest_gap_delta": row.get(
            "selected_bridge_local_path_gap_closest_gap_delta", ""
        ),
        "gap_closest_pair_span_in_library_support": row.get(
            "selected_bridge_local_path_gap_closest_pair_span_in_library_support", ""
        ),
        "best_pair_span_insert_bases": row.get(
            "selected_bridge_local_path_best_pair_span_insert_bases", ""
        ),
        "best_pair_span_gap_delta": row.get(
            "selected_bridge_local_path_best_pair_span_gap_delta", ""
        ),
        "best_pair_span_support": row.get(
            "selected_bridge_local_path_best_pair_span_support", ""
        ),
        "exact_source_near_gap_count": near_gap_exact,
        "status": row.get("status", ""),
        "recommended_action": recommended_action,
        "priority_score": str(
            repeat_copy_worklist_priority_score(
                conflict_class,
                support_margin,
                row.get("selected_bridge_local_path_repeat_copy_step_delta", ""),
                near_gap_exact,
            )
        ),
    }


def repeat_copy_recommended_action(
    conflict_class: str,
    status: str,
    exact_source_near_gap_count: str,
) -> str:
    if conflict_class == "gap_closest_pair_span_agree":
        return "probe_guarded_gap_closest_promotion"
    if conflict_class == "pair_span_prefers_different_repeat_copy":
        if int_or_zero(exact_source_near_gap_count) == 0:
            return "require_independent_repeat_copy_or_non_exact_bridge"
        return "inspect_near_gap_exact_sources_before_promotion"
    if conflict_class == "gap_closest_tied_pair_span":
        return "probe_tie_broken_gap_closest_promotion"
    if status.endswith("shorter_than_gap"):
        return "inspect_gap_closest_with_noise_accounting"
    return "inspect_repeat_copy_conflict"


def repeat_copy_worklist_priority_score(
    conflict_class: str,
    support_margin: str,
    step_delta: str,
    exact_source_near_gap_count: str,
) -> int:
    score = 10
    if conflict_class == "pair_span_prefers_different_repeat_copy":
        score += 80
    elif conflict_class == "gap_closest_tied_pair_span":
        score += 50
    elif conflict_class == "gap_closest_pair_span_agree":
        score += 40
    score += max(0, int_or_zero(support_margin)) * 3
    score += abs(int_or_zero(step_delta)) * 5
    if int_or_zero(exact_source_near_gap_count) == 0:
        score += 5
    return score


def direct_terminal_partial_read_overhang_gate_failed(
    gate_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> bool:
    if not gate_rows:
        return False
    if gate_rows[-1]["gate_status"] != "pass":
        return True
    if args.direct_terminal_partial_read_overhang_require_all_case_gates:
        return any(row["gate_status"] != "pass" for row in gate_rows[:-1])
    return False


def direct_terminal_partial_post_bridge_mixed_stitch_promotable(
    gate_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> bool:
    if direct_terminal_partial_read_overhang_gate_failed(gate_rows, args):
        return False
    if not gate_rows:
        return False
    total = gate_rows[-1]
    return (
        float(total.get("full_plus_delta", "0") or "0") > 0
        or float(total.get("partial_or_full_delta", "0") or "0") > 0
        or float(total.get("mean_coverage_delta", "0") or "0") > 0
    )


def direct_terminal_partial_read_overhang_gate_failure_reasons(
    gate_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> str:
    failed_rows = []
    if gate_rows and gate_rows[-1]["gate_status"] != "pass":
        failed_rows.append(gate_rows[-1])
    if args.direct_terminal_partial_read_overhang_require_all_case_gates:
        failed_rows.extend(row for row in gate_rows[:-1] if row["gate_status"] != "pass")
    return ";".join(
        f"{row['label']}:{row['reasons']}" if row.get("reasons", "") else row["label"]
        for row in failed_rows
    )


def write_candidate_residual_read_overhang_plan_input_summary(
    path: Path,
    candidate_delta_path: Path,
    residual_path: Path,
    component_recovery_plan_path: Path,
    cases: list[Case],
) -> list[dict[str, str]]:
    candidate_rows = read_tsv(candidate_delta_path)
    residual_rows = read_tsv(residual_path)
    plan_rows = read_tsv(component_recovery_plan_path)
    labels = [case.label for case in cases]
    rows = [
        candidate_residual_read_overhang_plan_input_row(
            label,
            [row for row in candidate_rows if row.get("label", "") == label],
            [row for row in residual_rows if row.get("label", "") == label],
            [row for row in plan_rows if row.get("label", "") == label],
        )
        for label in labels
    ]
    rows.append(
        candidate_residual_read_overhang_plan_input_row(
            "total",
            candidate_rows,
            residual_rows,
            plan_rows,
        )
    )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_READ_OVERHANG_PLAN_INPUT_FIELDS)
    return rows


def candidate_residual_read_overhang_plan_input_row(
    label: str,
    candidate_rows: list[dict[str, str]],
    residual_rows: list[dict[str, str]],
    plan_rows: list[dict[str, str]],
) -> dict[str, str]:
    return {
        "label": label,
        "candidate_delta_rows": str(len(candidate_rows)),
        "candidate_delta_impact_baselines": counter_text(
            Counter(
                row.get("impact_baseline", "")
                for row in candidate_rows
                if row.get("impact_baseline", "")
            )
        ),
        "candidate_delta_effect_class_counts": counter_text(
            Counter(row.get("effect_class", "") for row in candidate_rows)
        ),
        "residual_rows": str(len(residual_rows)),
        "residual_effect_class_counts": counter_text(
            Counter(row.get("effect_class", "") for row in residual_rows)
        ),
        "component_recovery_plan_rows": str(len(plan_rows)),
        "component_recovery_route_counts": counter_text(
            Counter(row.get("next_recovery_route", "") for row in plan_rows)
        ),
    }


def write_candidate_residual_read_overhang_summary(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
) -> None:
    rows = []
    baseline_by_key = read_candidate_delta_transcript_baseline(
        current_outdir / "candidate_delta_summary.tsv"
    )
    totals = {
        "label": "total",
        "plan_rows": 0,
        "eligible_rows": 0,
        "applied_rows": 0,
        "appended_records": 0,
        "appended_bases": 0,
        "unique_overhang_rows": 0,
        "mate_source_supported_rows": 0,
        "applied_transcripts": 0,
        "full_plus_gain": 0,
        "partial_or_full_gain": 0,
        "total_delta_covered_bases": 0,
        "total_largest_gap_reduction_bases": 0,
    }
    risk_counts: Counter[str] = Counter()
    status_counts: Counter[str] = Counter()
    status_delta_counts: Counter[str] = Counter()
    for case in cases:
        row = candidate_residual_read_overhang_summary_row(
            case_paths(current_outdir, case),
            baseline_by_key,
        )
        rows.append(row)
        for field in totals:
            if field == "label":
                continue
            totals[field] += int(row.get(field, "0") or "0")
        risk_counts.update(parse_counter_text(row.get("risk_class_counts", "")))
        status_counts.update(parse_counter_text(row.get("status_counts", "")))
        status_delta_counts.update(
            parse_counter_text(row.get("transcript_status_deltas", ""))
        )
    total_row = {field: str(value) for field, value in totals.items()}
    total_row["risk_class_counts"] = counter_text(risk_counts)
    total_row["status_counts"] = counter_text(status_counts)
    total_row["transcript_status_deltas"] = counter_text(status_delta_counts)
    rows.append(total_row)
    write_tsv(path, rows, CANDIDATE_RESIDUAL_READ_OVERHANG_SUMMARY_FIELDS)


def write_candidate_residual_read_overhang_as_assembly_gate(
    path: Path,
    cases: list[Case],
    current_outdir: Path,
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows = [
        candidate_residual_read_overhang_as_assembly_gate_row(
            case.label,
            read_metric_tsv(case_paths(current_outdir, case)["eval"]),
            read_metric_tsv(
                case_paths(current_outdir, case)["residual_read_overhang_eval"]
            ),
            args,
        )
        for case in cases
    ]
    base_avg = averaged_metrics(
        [read_metric_tsv(case_paths(current_outdir, case)["eval"]) for case in cases]
    )
    replay_avg = averaged_metrics(
        [
            read_metric_tsv(
                case_paths(current_outdir, case)["residual_read_overhang_eval"]
            )
            for case in cases
        ]
    )
    rows.append(
        candidate_residual_read_overhang_as_assembly_gate_row(
            "total",
            base_avg,
            replay_avg,
            args,
        )
    )
    write_tsv(path, rows, CANDIDATE_RESIDUAL_READ_OVERHANG_ASSEMBLY_GATE_FIELDS)
    return rows


def candidate_residual_read_overhang_as_assembly_gate_row(
    label: str,
    base_metrics: dict[str, str],
    replay_metrics: dict[str, str],
    args: argparse.Namespace,
) -> dict[str, str]:
    full_delta = metric_delta(
        base_metrics,
        replay_metrics,
        "full_interval_or_truth_contained_recall",
    )
    partial_delta = metric_delta(
        base_metrics,
        replay_metrics,
        "partial_or_full_transcript_recall",
    )
    coverage_delta = metric_delta(
        base_metrics,
        replay_metrics,
        "mean_transcript_coverage",
    )
    uncontained_delta = metric_delta(
        base_metrics,
        replay_metrics,
        "uncontained_contigs",
    )
    chimeric_delta = metric_delta(
        base_metrics,
        replay_metrics,
        "path_chimeric_rate",
    )
    records_delta = metric_delta(base_metrics, replay_metrics, "assembly_records")
    reasons = []
    if full_delta < args.candidate_residual_read_overhang_as_assembly_min_full_plus_delta:
        reasons.append("full_plus_delta_below_min")
    if (
        partial_delta
        < args.candidate_residual_read_overhang_as_assembly_min_partial_or_full_delta
    ):
        reasons.append("partial_or_full_delta_below_min")
    if (
        coverage_delta
        < args.candidate_residual_read_overhang_as_assembly_min_mean_coverage_delta
    ):
        reasons.append("mean_coverage_delta_below_min")
    if (
        uncontained_delta
        > args.candidate_residual_read_overhang_as_assembly_max_uncontained_increase
    ):
        reasons.append("uncontained_increase_above_max")
    if (
        chimeric_delta
        > args.candidate_residual_read_overhang_as_assembly_max_chimeric_rate_increase
    ):
        reasons.append("chimeric_rate_increase_above_max")
    return {
        "label": label,
        "gate_status": "fail" if reasons else "pass",
        "reasons": ";".join(reasons),
        "full_plus_delta": format_float(full_delta),
        "partial_or_full_delta": format_float(partial_delta),
        "mean_coverage_delta": format_float(coverage_delta),
        "uncontained_delta": format_float(uncontained_delta),
        "chimeric_rate_delta": format_float(chimeric_delta),
        "records_delta": format_float(records_delta),
    }


def metric_delta(
    base_metrics: dict[str, str],
    replay_metrics: dict[str, str],
    metric: str,
) -> float:
    return float(replay_metrics.get(metric, "0") or "0") - float(
        base_metrics.get(metric, "0") or "0"
    )


def averaged_metrics(metric_rows: list[dict[str, str]]) -> dict[str, str]:
    out = {}
    for metric in [
        "full_interval_or_truth_contained_recall",
        "partial_or_full_transcript_recall",
        "mean_transcript_coverage",
        "uncontained_contigs",
        "path_chimeric_rate",
        "assembly_records",
    ]:
        values = [float(row.get(metric, "0") or "0") for row in metric_rows]
        out[metric] = str(sum(values) / len(values)) if values else "0"
    return out


def format_float(value: float) -> str:
    return f"{value:.12g}"


def candidate_residual_read_overhang_summary_row(
    paths: dict[str, Path],
    baseline_by_key: dict[tuple[str, str, str], dict[str, str]],
) -> dict[str, str]:
    summary = read_single_tsv(paths["residual_read_overhang_summary"])
    applied_rows = read_tsv(paths["residual_read_overhang_applied"])
    status_counts = Counter(row.get("status", "") for row in applied_rows)
    transcript_effect = residual_read_overhang_transcript_effect(
        paths,
        applied_rows,
        baseline_by_key,
    )
    return {
        "label": paths["dir"].name,
        "plan_rows": summary.get("plan_rows", "0"),
        "eligible_rows": summary.get("eligible_rows", "0"),
        "applied_rows": summary.get("applied_rows", "0"),
        "appended_records": summary.get("appended_records", "0"),
        "appended_bases": summary.get("appended_bases", "0"),
        "unique_overhang_rows": summary.get("unique_overhang_rows", "0"),
        "mate_source_supported_rows": summary.get("mate_source_supported_rows", "0"),
        "applied_transcripts": str(transcript_effect["applied_transcripts"]),
        "full_plus_gain": str(transcript_effect["full_plus_gain"]),
        "partial_or_full_gain": str(transcript_effect["partial_or_full_gain"]),
        "total_delta_covered_bases": str(
            transcript_effect["total_delta_covered_bases"]
        ),
        "total_largest_gap_reduction_bases": str(
            transcript_effect["total_largest_gap_reduction_bases"]
        ),
        "risk_class_counts": summary.get("risk_class_counts", ""),
        "status_counts": counter_text(status_counts),
        "transcript_status_deltas": counter_text(
            transcript_effect["status_delta_counts"]
        ),
    }


def read_candidate_delta_transcript_baseline(
    path: Path,
) -> dict[tuple[str, str, str], dict[str, str]]:
    if not path.exists():
        return {}
    out = {}
    for row in read_tsv(path):
        transcripts = split_multi(row.get("transcripts", ""))
        statuses = split_multi(row.get("current_statuses", ""))
        covered = split_multi(row.get("current_covered_bases", ""))
        gaps = split_multi(row.get("current_largest_gap_bases", ""))
        for index, transcript in enumerate(transcripts):
            out[(row.get("label", ""), row.get("candidate_id", ""), transcript)] = {
                "status": list_get(statuses, index),
                "covered_bases": list_get(covered, index),
                "largest_gap_bases": list_get(gaps, index),
            }
    return out


def residual_read_overhang_transcript_effect(
    paths: dict[str, Path],
    applied_rows: list[dict[str, str]],
    baseline_by_key: dict[tuple[str, str, str], dict[str, str]],
) -> dict[str, object]:
    post_transcripts = read_transcripts(paths["residual_read_overhang_per_transcript"])
    status_delta_counts: Counter[str] = Counter()
    applied_transcripts = 0
    full_plus_gain = 0
    partial_or_full_gain = 0
    total_delta_covered_bases = 0
    total_largest_gap_reduction_bases = 0
    for applied in applied_rows:
        if applied.get("status", "") != "applied":
            continue
        label = applied.get("label", "")
        candidate_id = applied.get("candidate_id", "")
        for transcript in split_multi(applied.get("transcripts", "")):
            baseline = baseline_by_key.get((label, candidate_id, transcript), {})
            post = post_transcripts.get(transcript, {})
            if not post:
                continue
            applied_transcripts += 1
            baseline_status = baseline.get("status", "")
            post_status = post.get("status", "")
            delta = status_delta(baseline_status, post_status)
            status_delta_counts[delta] += 1
            if not_full_plus(baseline_status) and is_full_plus(post_status):
                full_plus_gain += 1
            if not_partial_or_full(baseline_status) and is_partial_or_full(post_status):
                partial_or_full_gain += 1
            total_delta_covered_bases += int_or_zero(
                delta_int(
                    baseline.get("covered_bases", ""),
                    post.get("covered_bases", ""),
                )
            )
            total_largest_gap_reduction_bases -= int_or_zero(
                delta_int(
                    baseline.get("largest_gap_bases", ""),
                    post.get("largest_gap_bases", ""),
                )
            )
    return {
        "applied_transcripts": applied_transcripts,
        "full_plus_gain": full_plus_gain,
        "partial_or_full_gain": partial_or_full_gain,
        "total_delta_covered_bases": total_delta_covered_bases,
        "total_largest_gap_reduction_bases": total_largest_gap_reduction_bases,
        "status_delta_counts": status_delta_counts,
    }


def list_get(values: list[str], index: int) -> str:
    return values[index] if index < len(values) else ""


def parse_counter_text(value: str) -> Counter[str]:
    counts: Counter[str] = Counter()
    for item in split_multi(value):
        if ":" not in item:
            continue
        key, raw_count = item.rsplit(":", 1)
        counts[key] += int(raw_count or "0")
    return counts


def counter_text(counter: Counter[str]) -> str:
    return ";".join(f"{key}:{counter[key]}" for key in sorted(counter) if key)


def tool_summary_value(row: dict[str, str], field: str) -> str:
    summary_path = Path(row.get("summary_out", ""))
    if not summary_path.exists():
        return ""
    return read_single_tsv(summary_path).get(field, "")


def count_tsv_data_rows(path: Path) -> int:
    if not path.exists():
        return 0
    with path.open() as handle:
        return max(sum(1 for _ in handle) - 1, 0)


def candidate_has_residual_gap(row: dict[str, str]) -> bool:
    if "partial" not in split_multi(row.get("current_statuses", "")):
        return False
    if max_int(split_multi(row.get("current_largest_gap_bases", ""))) <= 0:
        return False
    return int(row.get("total_delta_covered_bases", "0") or "0") > 0


def candidate_residual_summary_row(row: dict[str, str]) -> dict[str, str]:
    return {
        "label": row.get("label", ""),
        "candidate_id": row.get("candidate_id", ""),
        "effect_class": row.get("effect_class", ""),
        "transcripts": row.get("transcripts", ""),
        "current_statuses": row.get("current_statuses", ""),
        "terminal_record": row.get("terminal_record", ""),
        "output_record_name": row.get("output_record_name", ""),
        "next_stage_source_record": next_stage_source_record(row),
        "terminal_side": row.get("terminal_side", ""),
        "extension_bases": row.get("extension_bases", ""),
        "gap_remaining_bases": row.get("gap_remaining_bases", ""),
        "max_current_largest_gap_bases": str(
            max_int(split_multi(row.get("current_largest_gap_bases", "")))
        ),
        "total_delta_covered_bases": row.get("total_delta_covered_bases", ""),
        "total_largest_gap_reduction_bases": row.get(
            "total_largest_gap_reduction_bases", ""
        ),
        "covered_bases_per_extension_base": row.get(
            "covered_bases_per_extension_base", ""
        ),
        "gap_reduction_per_extension_base": row.get(
            "gap_reduction_per_extension_base", ""
        ),
        "next_stage_hint": "residual_gap_bridge_or_extend",
    }


def next_stage_source_record(row: dict[str, str]) -> str:
    return row.get("output_record_name", "") or row.get("terminal_record", "")


def max_int(values: list[str]) -> int:
    ints = [int(value) for value in values if value != ""]
    return max(ints, default=0)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_transcripts(path: Path) -> dict[str, dict[str, str]]:
    with path.open() as handle:
        return {row["transcript"]: row for row in csv.DictReader(handle, delimiter="\t")}


def transcript_delta_row(
    label: str,
    transcript: str,
    previous: dict[str, str],
    current: dict[str, str],
    applied_rows: list[dict[str, str]],
) -> dict[str, str]:
    return {
        "label": label,
        "transcript": transcript,
        "gene_id": current.get("gene_id", previous.get("gene_id", "")),
        "previous_status": previous.get("status", ""),
        "current_status": current.get("status", ""),
        "status_delta": status_delta(
            previous.get("status", ""), current.get("status", "")
        ),
        "previous_interval_coverage": previous.get("interval_coverage", ""),
        "current_interval_coverage": current.get("interval_coverage", ""),
        "delta_interval_coverage": delta_float(
            previous.get("interval_coverage", ""), current.get("interval_coverage", "")
        ),
        "previous_covered_bases": previous.get("covered_bases", ""),
        "current_covered_bases": current.get("covered_bases", ""),
        "delta_covered_bases": delta_int(
            previous.get("covered_bases", ""), current.get("covered_bases", "")
        ),
        "previous_largest_gap_bases": previous.get("largest_gap_bases", ""),
        "current_largest_gap_bases": current.get("largest_gap_bases", ""),
        "delta_largest_gap_bases": delta_int(
            previous.get("largest_gap_bases", ""), current.get("largest_gap_bases", "")
        ),
        "current_applied_candidates": ";".join(
            row.get("candidate_id", "") for row in applied_rows
        ),
        "current_applied_stop_reasons": ";".join(
            row.get("walk_stop_reason", "") for row in applied_rows
        ),
        "current_hits": current.get("hits", ""),
    }


def read_applied_candidates(path: Path) -> dict[str, list[dict[str, str]]]:
    out: dict[str, list[dict[str, str]]] = {}
    for row in read_applied_rows(path):
        for transcript in split_multi(row.get("transcripts", "")):
            out.setdefault(transcript, []).append(row)
    return out


def read_applied_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def candidate_delta_row(
    label: str,
    impact_baseline: str,
    applied: dict[str, str],
    baseline: dict[str, dict[str, str]],
    current: dict[str, dict[str, str]],
) -> dict[str, str]:
    transcripts = split_multi(applied.get("transcripts", ""))
    deltas = [
        transcript_delta_row(
            label,
            transcript,
            baseline.get(transcript, {}),
            current.get(transcript, {}),
            [applied],
        )
        for transcript in transcripts
    ]
    coverage_deltas = numeric_values(row["delta_interval_coverage"] for row in deltas)
    covered_base_deltas = integer_values(row["delta_covered_bases"] for row in deltas)
    largest_gap_deltas = integer_values(row["delta_largest_gap_bases"] for row in deltas)
    full_plus_gain = sum(
        not_full_plus(row["previous_status"]) and is_full_plus(row["current_status"])
        for row in deltas
    )
    partial_or_full_gain = sum(
        not_partial_or_full(row["previous_status"])
        and is_partial_or_full(row["current_status"])
        for row in deltas
    )
    total_delta_covered_bases = sum(covered_base_deltas)
    total_largest_gap_reduction_bases = -sum(largest_gap_deltas)
    extension_bases = int_or_zero(applied.get("extension_bases", ""))
    return {
        "label": label,
        "impact_baseline": impact_baseline,
        "candidate_id": applied.get("candidate_id", ""),
        "walk_stop_reason": applied.get("walk_stop_reason", ""),
        "transcripts": ";".join(transcripts),
        "transcript_count": str(len(transcripts)),
        "terminal_record": applied.get("terminal_record", ""),
        "output_record_name": applied.get("output_record_name", ""),
        "terminal_side": applied.get("terminal_side", ""),
        "extension_bases": applied.get("extension_bases", ""),
        "gap_bases": applied.get("gap_bases", ""),
        "gap_remaining_bases": applied.get("gap_remaining_bases", ""),
        "read_support": applied.get("read_support", ""),
        "support_margin": applied.get("support_margin", ""),
        "branch_points": applied.get("branch_points", ""),
        "branch_min_count_ratio": applied.get("branch_min_count_ratio", ""),
        "branch_max_second_count": applied.get("branch_max_second_count", ""),
        "previous_statuses": join_delta_values(deltas, "previous_status"),
        "current_statuses": join_delta_values(deltas, "current_status"),
        "previous_interval_coverages": join_delta_values(
            deltas, "previous_interval_coverage"
        ),
        "current_interval_coverages": join_delta_values(
            deltas, "current_interval_coverage"
        ),
        "previous_covered_bases": join_delta_values(deltas, "previous_covered_bases"),
        "current_covered_bases": join_delta_values(deltas, "current_covered_bases"),
        "previous_largest_gap_bases": join_delta_values(
            deltas, "previous_largest_gap_bases"
        ),
        "current_largest_gap_bases": join_delta_values(
            deltas, "current_largest_gap_bases"
        ),
        "status_deltas": ";".join(row["status_delta"] for row in deltas),
        "effect_class": candidate_effect_class(
            full_plus_gain,
            partial_or_full_gain,
            total_delta_covered_bases,
            total_largest_gap_reduction_bases,
        ),
        "full_plus_gain": str(full_plus_gain),
        "partial_or_full_gain": str(partial_or_full_gain),
        "mean_delta_interval_coverage": mean_string(coverage_deltas),
        "total_delta_covered_bases": str(total_delta_covered_bases),
        "total_largest_gap_reduction_bases": str(total_largest_gap_reduction_bases),
        "covered_bases_per_extension_base": ratio_string(
            total_delta_covered_bases, extension_bases
        ),
        "gap_reduction_per_extension_base": ratio_string(
            total_largest_gap_reduction_bases, extension_bases
        ),
    }


def join_delta_values(rows: list[dict[str, str]], field: str) -> str:
    return ";".join(row.get(field, "") for row in rows)


def int_or_zero(value: str) -> int:
    if value == "":
        return 0
    return int(value)


def int_or_none(value: object) -> int | None:
    try:
        if value == "":
            return None
        return int(value)
    except (TypeError, ValueError):
        return None


def ratio_string(numerator: int, denominator: int) -> str:
    if denominator <= 0:
        return ""
    return f"{numerator / denominator:.12g}"


def candidate_effect_class(
    full_plus_gain: int,
    partial_or_full_gain: int,
    total_delta_covered_bases: int,
    total_largest_gap_reduction_bases: int,
) -> str:
    if full_plus_gain:
        return "full_plus_gain"
    if partial_or_full_gain:
        return "partial_or_full_gain"
    if total_delta_covered_bases > 0 or total_largest_gap_reduction_bases > 0:
        return "coverage_gain"
    return "no_measured_effect"


def split_multi(value: str) -> list[str]:
    return [part for part in value.split(";") if part]


def is_full_plus(status: str) -> bool:
    return status in {"full", "contained"}


def not_full_plus(status: str) -> bool:
    return not is_full_plus(status)


def is_partial_or_full(status: str) -> bool:
    return status in {"partial", "full", "contained"}


def not_partial_or_full(status: str) -> bool:
    return not is_partial_or_full(status)


def numeric_values(values) -> list[float]:
    return [float(value) for value in values if value != ""]


def integer_values(values) -> list[int]:
    return [int(value) for value in values if value != ""]


def mean_string(values: list[float]) -> str:
    if not values:
        return ""
    return f"{sum(values) / len(values):.12g}"


def row_has_delta(row: dict[str, str]) -> bool:
    return (
        row["status_delta"] != "unchanged"
        or row["delta_interval_coverage"] not in {"", "0"}
        or row["delta_covered_bases"] not in {"", "0"}
        or row["delta_largest_gap_bases"] not in {"", "0"}
    )


def status_delta(previous: str, current: str) -> str:
    if previous == current:
        return "unchanged"
    if previous and current:
        return f"{previous}->{current}"
    return "added" if current else "removed"


def delta_float(previous: str, current: str) -> str:
    if previous == "" or current == "":
        return ""
    return f"{float(current) - float(previous):.12g}"


def delta_int(previous: str, current: str) -> str:
    if previous == "" or current == "":
        return ""
    return str(int(current) - int(previous))


def read_comparison_row(path: Path, cycle: str) -> dict[str, str]:
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("cycle") == cycle:
                return normalize_comparison_row(row)
    raise SystemExit(f"{path}: cycle {cycle!r} not found")


def normalize_comparison_row(row: dict[str, str]) -> dict[str, str]:
    return {
        "cycle": row["cycle"],
        "cases": row.get("cases", "4"),
        "full+contained_recall": row.get(
            "full+contained_recall", row.get("full_contained_recall", "")
        ),
        "partial/full_recall": row.get(
            "partial/full_recall", row.get("partial_full_recall", "")
        ),
        "mean_transcript_coverage": row["mean_transcript_coverage"],
        "records": row["records"],
        "uncontained": row["uncontained"],
        "chimeric_rate": row["chimeric_rate"],
    }


def current_comparison_row(outdir: Path, cycle_label: str, cases: list[Case]) -> dict[str, str]:
    values = {out_name: [] for out_name in METRICS}
    for case in cases:
        eval_metrics = read_metric_tsv(case_paths(outdir, case)["eval"])
        for out_name, metric_name in METRICS.items():
            values[out_name].append(float(eval_metrics[metric_name]))
    row = {"cycle": cycle_label, "cases": str(len(cases))}
    for out_name, numbers in values.items():
        row[out_name] = f"{sum(numbers) / len(numbers):.12g}"
    return row


def read_metric_tsv(path: Path) -> dict[str, str]:
    metrics = {}
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            metrics[row["metric"]] = row["value"]
    return metrics


def read_single_tsv(path: Path) -> dict[str, str]:
    with path.open() as handle:
        return next(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
