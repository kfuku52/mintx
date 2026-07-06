#!/usr/bin/env python3
"""Materialize read-overlap terminal extensions from all component records."""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

from materialize_terminal_pair_ladder_segments import (
    all_component_kmers,
    format_float,
    read_fasta,
    read_kmer_counts,
    read_pairs,
    reverse_complement,
    sequence_kmers,
    suffix_prefix_overlap,
)
from materialize_terminal_source_overlap_stitches import canonical_sequence, sequence_present
from probe_partial_terminal_walk_extensions import FastaRecord


OUTPUT_FIELDS = [
    "extension_id",
    "status",
    "materialization_ready",
    "selected",
    "materialize_reason",
    "label",
    "pass_index",
    "pass_min_overlap_bases",
    "source_record",
    "source_metadata_terminal_target_records",
    "terminal_side",
    "read_pair",
    "read_name",
    "read_orientation",
    "overlap_bases",
    "extension_bases",
    "extended_bases",
    "component_kmer_k",
    "component_kmers",
    "component_existing_kmers",
    "component_novel_kmers",
    "component_novel_pair_support_threshold",
    "component_novel_pair_guard_applies_to_all_novelty",
    "component_novel_pair_guard_applied",
    "effective_min_component_novel_pair_supported_kmers",
    "component_novel_pair_supported_kmers",
    "component_novel_pair_supported_fraction",
    "effective_min_component_novel_pair_supported_fraction",
    "component_novel_pair_support_count_backed",
    "count_backed_min_component_novel_pair_supported_kmers",
    "count_backed_min_component_novel_pair_supported_fraction",
    "min_component_novel_pair_support",
    "terminal_context_read_support_k",
    "terminal_context_kmers",
    "terminal_context_read_supported_kmers",
    "terminal_context_read_support_fraction",
    "terminal_context_read_support_bypass",
    "terminal_target_record",
    "terminal_target_orientation",
    "terminal_target_offset",
    "terminal_target_tail_bases",
    "terminal_target_context_kmers",
    "terminal_target_context_read_supported_kmers",
    "terminal_target_context_read_support_fraction",
    "terminal_target_protein_supported",
    "terminal_target_protein_gate",
    "terminal_target_protein_records",
    "terminal_target_protein_full_status_records",
    "terminal_target_protein_strong_unique_records",
    "terminal_target_protein_max_query_cover_fraction",
    "terminal_target_protein_source_matched",
    "terminal_target_protein_source_records",
    "terminal_target_derived_from_reads",
    "terminal_target_derived_tail_bases",
    "terminal_target_derived_stop_reason",
    "terminal_target_derived_min_kmer_count",
    "mate_source_kmer_k",
    "effective_min_mate_source_kmers",
    "mate_source_kmers",
    "source_run_mate_source_kmers",
    "chain_mate_source_kmers",
    "source_existing_terminal_read_overlap_extension",
    "effective_min_existing_extension_mate_source_kmers",
    "existing_extension_pair_supported_bypass",
    "existing_sequence_record",
    "existing_sequence_orientation",
    "existing_sequence_offset",
    "read_kmer_support_k",
    "read_kmers",
    "read_supported_kmers",
    "read_support_fraction",
    "materialized_record",
    "selection_reason",
    "extended_sequence",
]

DERIVED_TARGET_AUDIT_FIELDS = [
    "label",
    "pass_index",
    "pass_min_overlap_bases",
    "source_record",
    "source_bases",
    "source_metadata_terminal_side",
    "source_metadata_gap_remaining_bases",
    "source_metadata_terminal_target_records",
    "source_record_filter_selected",
    "source_metadata_seed_selected",
    "source_metadata_seed_probe",
    "source_metadata_seed_reject_reason",
    "terminal_side",
    "target_record_mode",
    "target_record",
    "target_records_for_source",
    "target_protein_supported",
    "target_protein_records",
    "target_protein_full_status_records",
    "target_protein_strong_unique_records",
    "target_protein_max_query_cover_fraction",
    "target_protein_source_matched",
    "target_protein_source_records",
    "tail_bases",
    "tail_sequence",
    "tail_stop_reason",
    "tail_steps",
    "context_kmers",
    "context_read_supported_kmers",
    "context_min_read_kmer_count",
    "min_required_tail_bases",
    "min_required_tail_kmer_count",
    "max_tail_bases",
    "target_emitted",
    "reject_reason",
]

DERIVED_TARGET_AUDIT_SUMMARY_FIELDS = [
    "label",
    "source_record",
    "source_bases",
    "source_metadata_terminal_side",
    "source_metadata_gap_remaining_bases",
    "first_pass_index",
    "last_pass_index",
    "pass_indices",
    "source_metadata_terminal_target_records",
    "target_records",
    "audit_rows",
    "emitted_rows",
    "rejected_rows",
    "no_target_record_rows",
    "short_tail_rows",
    "branch_rows",
    "missing_context_read_support_rows",
    "max_tail_bases",
    "max_context_read_supported_kmers",
    "max_context_min_read_kmer_count",
    "emitted_tail_sequences",
    "reject_reasons",
    "selected_rows",
    "selected_read_overlap_rows",
    "selected_target_tail_rows",
    "selected_extension_bases",
]

PROTEIN_METADATA_SOURCE_AUDIT_FIELDS = [
    "label",
    "source_record",
    "source_bases",
    "terminal_side",
    "preexisting_source_record_filter",
    "source_records_from_protein_supported_metadata",
    "source_metadata_terminal_side",
    "source_metadata_gap_remaining_bases",
    "min_protein_supported_metadata_source_gap_bases",
    "source_metadata_terminal_target_records",
    "protein_target_supported_records",
    "protein_source_matched_target_records",
    "protein_supported_target_records",
    "protein_supported",
    "protein_source_mismatch",
    "gap_filter_passed",
    "side_filter_passed",
    "seed_selected",
    "reject_reason",
]

PROMOTED_PROBE_SELECTION_SUMMARY_FIELDS = [
    "label",
    "source_record",
    "candidate_rows",
    "ready_rows",
    "selected_rows",
    "unselected_rows",
    "read_overlap_rows",
    "target_tail_rows",
    "ready_read_overlap_rows",
    "ready_target_tail_rows",
    "selected_read_overlap_rows",
    "selected_target_tail_rows",
    "unselected_reasons",
    "max_extension_bases",
    "max_component_novel_kmers",
    "max_component_novel_pair_supported_kmers",
    "max_component_novel_pair_supported_fraction",
    "max_chain_mate_source_kmers",
    "max_terminal_context_read_support_fraction",
]

PROMOTED_PROBE_GATE_DIAGNOSTIC_FIELDS = [
    "label",
    "source_record",
    "pass_index",
    "extension_id",
    "status",
    "materialization_ready",
    "selected",
    "materialize_reason",
    "candidate_gate_class",
    "terminal_side",
    "read_name",
    "terminal_target_record",
    "terminal_target_derived_from_reads",
    "extension_bases",
    "extended_bases",
    "component_kmers",
    "component_existing_kmers",
    "component_novel_kmers",
    "component_novel_pair_supported_kmers",
    "component_novel_pair_supported_fraction",
    "chain_mate_source_kmers",
    "terminal_context_read_support_fraction",
    "existing_sequence_record",
    "existing_sequence_orientation",
    "existing_sequence_offset",
    "final_replay_contains_extended_sequence",
    "final_replay_containing_record",
    "final_replay_containing_orientation",
    "final_replay_containing_offset",
    "exact_contained",
    "component_kmer_redundant",
    "kmer_redundant_not_exact_contained",
    "low_pair_support_novel_candidate",
]

PROMOTED_PROBE_CONFIRMATION_SUMMARY_FIELDS = [
    "label",
    "source_record",
    "terminal_side",
    "source_metadata_terminal_target_records",
    "confirmed_target_records",
    "confirmation_rows",
    "confirmation_bases",
    "max_extension_bases",
    "max_overlap_bases",
    "max_mate_source_kmers",
    "max_chain_mate_source_kmers",
    "min_read_support_fraction",
    "min_terminal_context_read_support_fraction",
    "confirmation_reads",
    "confirmation_reasons",
    "materialized_records",
    "replay_mutation",
    "confirmed_without_replay_mutation",
]

PROMOTED_PROBE_CONFIRMATION_STITCH_FIELDS = [
    "label",
    "stitch_id",
    "status",
    "materialization_ready",
    "selected",
    "reject_reason",
    "materialized_record",
    "source_record",
    "partner_record",
    "terminal_side",
    "stitch_order",
    "source_metadata_terminal_target_records",
    "partner_metadata_terminal_target_records",
    "confirmed_target_records",
    "shared_target_records",
    "overlap_bases",
    "source_bases",
    "partner_bases",
    "stitched_bases",
    "added_bases",
    "confirmation_bases",
    "confirmation_reads",
    "max_chain_mate_source_kmers",
    "min_read_support_fraction",
    "drop_source_record",
    "drop_partner_record",
    "dropped_part_records",
    "dropped_part_bases",
    "stitch_sequence",
]

PROTEIN_SOURCE_MATCHED_LINEAR_TAIL_WORKLIST_FIELDS = [
    "label",
    "worklist_reason",
    "worklist_candidate_id",
    "worklist_occurrences",
    "worklist_pass_indices",
    "worklist_pass_min_overlap_bases",
    "source_record",
    "source_metadata_terminal_target_records",
    "terminal_side",
    "terminal_target_record",
    "pass_index",
    "pass_min_overlap_bases",
    "materialize_reason",
    "selected",
    "terminal_target_tail_bases",
    "terminal_target_derived_stop_reason",
    "terminal_target_derived_min_kmer_count",
    "min_linear_unanchored_terminal_target_tail_kmer_count",
    "min_component_novel_pair_support",
    "min_protein_source_matched_linear_tail_novel_pair_support",
    "terminal_target_protein_records",
    "terminal_target_protein_full_status_records",
    "terminal_target_protein_strong_unique_records",
    "terminal_target_protein_max_query_cover_fraction",
    "terminal_target_protein_source_records",
    "protein_linear_tail_current_floor_blockers",
    "protein_linear_tail_relaxed_floor_blockers",
    "protein_linear_tail_relaxation_ready",
    "protein_linear_tail_review_status",
    "component_novel_kmers",
    "component_novel_pair_supported_kmers",
    "component_novel_pair_supported_fraction",
    "terminal_target_context_kmers",
    "terminal_target_context_read_supported_kmers",
    "terminal_target_context_read_support_fraction",
    "extended_bases",
    "extended_sequence",
]

SUMMARY_FIELDS = [
    "label",
    "input_records",
    "input_bases",
    "candidate_rows",
    "ready_rows",
    "selected_rows",
    "selected_absorption_rows",
    "dropped_source_records",
    "absorbed_source_records",
    "preserved_source_records",
    "output_records",
    "output_bases",
    "selected_extension_bases",
    "max_overlap_bases",
    "max_extension_bases_observed",
    "max_component_novel_kmers",
    "max_component_novel_pair_supported_kmers",
    "max_component_novel_pair_supported_fraction",
    "count_backed_component_novel_pair_supported_rows",
    "count_backed_terminal_context_read_support_rows",
    "selected_count_backed_terminal_context_read_support_rows",
    "max_terminal_context_read_support_fraction",
    "max_mate_source_kmers",
    "max_chain_mate_source_kmers",
    "selected_existing_terminal_extension_source_rows",
    "selected_existing_terminal_extension_source_bases",
    "selected_existing_terminal_extension_source_read_overlap_rows",
    "selected_existing_terminal_extension_source_target_tail_rows",
    "max_selected_existing_terminal_extension_source_pass_index",
    "passes",
    "overlap_pass_bases",
    "side",
    "min_overlap_bases",
    "min_extension_bases",
    "max_extension_bases",
    "component_kmer_k",
    "component_novel_pair_support_threshold",
    "min_selected_component_novel_pair_supported_kmers",
    "low_overlap_min_selected_component_novel_pair_supported_kmers",
    "min_selected_component_novel_pair_supported_fraction",
    "low_overlap_pair_support_max_overlap_bases",
    "low_overlap_min_selected_component_novel_pair_supported_fraction",
    "ultra_low_overlap_pair_support_max_overlap_bases",
    "ultra_low_overlap_min_selected_component_novel_pair_supported_kmers",
    "ultra_low_overlap_min_selected_component_novel_pair_supported_fraction",
    "count_backed_pair_support_max_overlap_bases",
    "count_backed_min_selected_component_novel_pair_supported_kmers",
    "count_backed_min_selected_component_novel_pair_supported_fraction",
    "min_selected_mate_source_kmers",
    "low_overlap_min_selected_mate_source_kmers",
    "ultra_low_overlap_min_selected_mate_source_kmers",
    "unanchored_min_selected_component_novel_pair_supported_fraction",
    "short_overlap_non_run_source_max_overlap_bases",
    "short_overlap_non_run_source_min_selected_component_novel_pair_supported_fraction",
    "component_novel_pair_guard_applies_to_all_novelty",
    "max_single_pair_component_novel_kmers",
    "mate_source_kmer_k",
    "min_chained_extension_mate_source_kmers",
    "min_existing_extension_mate_source_kmers",
    "allow_existing_extension_pair_supported_bypass",
    "min_existing_extension_pair_bypass_overlap_bases",
    "min_existing_extension_pair_bypass_component_novel_pair_supported_kmers",
    "min_existing_extension_pair_bypass_component_novel_pair_supported_fraction",
    "allow_zero_novel_terminal_extensions",
    "zero_novel_reject_existing_sequence",
    "allow_existing_sequence_source_absorption",
    "min_zero_novel_extension_overlap_bases",
    "min_zero_novel_extension_mate_source_kmers",
    "min_zero_novel_extension_read_kmer_support_fraction",
    "read_kmer_support_k",
    "min_read_kmer_support_fraction",
    "allow_count_backed_terminal_context_read_support",
    "min_terminal_context_read_kmer_support_fraction",
    "min_count_backed_terminal_context_mate_source_kmers",
    "max_selected_component_novel_kmers",
    "drop_source_records",
    "preserve_source_records",
    "preserve_short_overlap_source_records_max_overlap_bases",
    "source_record_filters",
    "source_metadata_record_specs",
    "source_metadata_overlay_rows",
    "source_metadata_overlay_matched_records",
    "source_metadata_overlay_targets",
    "source_records_from_target_metadata",
    "target_metadata_source_records",
    "source_records_from_protein_supported_metadata",
    "min_protein_supported_metadata_source_gap_bases",
    "protein_supported_metadata_source_records",
    "protein_supported_metadata_source_audit_out",
    "protein_supported_metadata_source_audit_rows",
    "protein_supported_metadata_source_audit_selected_rows",
    "protein_supported_metadata_source_audit_rejected_rows",
    "protein_supported_metadata_source_audit_gap_filter_failed_rows",
    "protein_supported_metadata_source_audit_side_filter_failed_rows",
    "protein_supported_metadata_source_audit_no_protein_rows",
    "protein_supported_metadata_source_audit_source_matched_rows",
    "protein_supported_metadata_source_audit_source_mismatch_rows",
    "audit_rejected_protein_supported_metadata_sources",
    "source_records_from_rejected_protein_supported_metadata_probes",
    "rejected_protein_supported_metadata_probe_source_records",
    "rejected_protein_supported_metadata_probe_audit_rows",
    "rejected_protein_supported_metadata_probe_emitted_rows",
    "rejected_protein_supported_metadata_probe_rejected_rows",
    "rejected_protein_supported_metadata_probe_promoted_source_records",
    "promoted_probe_source_selection_summary_out",
    "promoted_probe_source_selection_summary_sources",
    "promoted_probe_source_selection_summary_candidate_rows",
    "promoted_probe_source_selection_summary_ready_rows",
    "promoted_probe_source_selection_summary_selected_rows",
    "promoted_probe_source_selection_summary_unselected_rows",
    "promoted_probe_source_selection_summary_unselected_reasons",
    "promoted_probe_source_gate_diagnostic_out",
    "promoted_probe_source_gate_diagnostic_rows",
    "promoted_probe_source_gate_diagnostic_exact_contained_rows",
    "promoted_probe_source_gate_diagnostic_kmer_redundant_not_exact_rows",
    "promoted_probe_source_gate_diagnostic_low_pair_support_rows",
    "promoted_probe_source_gate_diagnostic_gate_classes",
    "promoted_probe_source_confirmation_summary_out",
    "promoted_probe_source_confirmation_summary_sources",
    "promoted_probe_source_confirmation_summary_rows",
    "promoted_probe_source_confirmation_summary_bases",
    "promoted_probe_source_confirmation_summary_confirmed_targets",
    "stitch_promoted_probe_confirmed_sources",
    "min_promoted_probe_confirmed_source_stitch_overlap_bases",
    "promoted_probe_source_stitch_summary_out",
    "promoted_probe_source_stitch_candidate_rows",
    "promoted_probe_source_stitch_ready_rows",
    "promoted_probe_source_stitch_selected_rows",
    "promoted_probe_source_stitch_bases",
    "promoted_probe_source_stitch_added_bases",
    "promoted_probe_source_stitch_confirmed_targets",
    "drop_promoted_probe_confirmed_source_stitch_parts",
    "promoted_probe_source_stitch_dropped_part_records",
    "promoted_probe_source_stitch_dropped_part_bases",
    "allow_promoted_probe_kmer_redundant_read_overlap_extensions",
    "confirm_promoted_probe_kmer_redundant_read_overlap_extensions",
    "selected_promoted_probe_kmer_redundant_read_overlap_rows",
    "selected_promoted_probe_kmer_redundant_read_overlap_bases",
    "selected_promoted_probe_kmer_redundant_read_overlap_confirmation_rows",
    "selected_promoted_probe_kmer_redundant_read_overlap_confirmation_bases",
    "chain_source_record_filters",
    "scan_nested_read_overlaps",
    "allow_terminal_target_tail_completion",
    "terminal_target_fasta",
    "max_terminal_target_tail_bases",
    "max_unanchored_terminal_target_tail_bases",
    "max_linear_unanchored_terminal_target_tail_bases",
    "min_linear_unanchored_terminal_target_tail_kmer_count",
    "allow_protein_source_matched_linear_tail_relaxed_floor",
    "min_protein_source_matched_linear_tail_novel_pair_support",
    "selected_protein_source_matched_linear_tail_relaxed_rows",
    "selected_protein_source_matched_linear_tail_relaxed_bases",
    "linear_unanchored_terminal_target_tail_rows",
    "selected_linear_unanchored_terminal_target_tail_rows",
    "rejected_linear_unanchored_terminal_target_tail_rows",
    "rejected_linear_unanchored_terminal_target_tail_low_count_rows",
    "max_linear_unanchored_terminal_target_tail_min_kmer_count",
    "protein_source_matched_linear_unanchored_terminal_target_tail_rows",
    "rejected_protein_source_matched_linear_unanchored_terminal_target_tail_rows",
    "rejected_protein_source_matched_linear_unanchored_terminal_target_tail_low_count_rows",
    "protein_source_matched_linear_unanchored_terminal_target_tail_sources",
    "protein_source_matched_linear_unanchored_terminal_target_tail_targets",
    "protein_source_matched_linear_tail_worklist_out",
    "protein_source_matched_linear_tail_worklist_rows",
    "protein_source_matched_linear_tail_worklist_raw_rows",
    "protein_source_matched_linear_tail_relaxation_ready_rows",
    "protein_source_matched_linear_tail_blocked_rows",
    "protein_source_matched_linear_tail_blocker_classes",
    "protein_source_matched_linear_tail_unique_sequences",
    "max_cap_stopped_unanchored_terminal_target_tail_bases",
    "max_existing_extension_cap_stopped_unanchored_terminal_target_tail_bases",
    "min_cap_stopped_unanchored_terminal_target_tail_kmer_count",
    "min_cap_stopped_unanchored_terminal_target_context_kmers",
    "max_existing_extension_branch_stopped_unanchored_terminal_target_tail_bases",
    "min_existing_extension_branch_stopped_unanchored_terminal_target_tail_kmer_count",
    "min_existing_extension_branch_stopped_unanchored_terminal_target_context_kmers",
    "terminal_target_tail_component_novel_pair_support_threshold",
    "min_terminal_target_tail_read_support_fraction",
    "min_terminal_target_tail_component_novel_pair_supported_kmers",
    "min_terminal_target_tail_component_novel_pair_supported_fraction",
    "min_terminal_target_tail_chain_mate_source_kmers",
    "terminal_target_protein_record_specs",
    "require_terminal_target_protein_support",
    "require_terminal_target_protein_source_match",
    "require_terminal_target_protein_full_status",
    "require_terminal_target_protein_strong_unique",
    "min_terminal_target_protein_top_query_cover_fraction",
    "terminal_target_protein_supported_targets",
    "derive_terminal_targets_from_read_kmers",
    "derived_terminal_target_record",
    "derived_terminal_target_record_mode",
    "max_branch_stopped_derived_terminal_target_tail_bases",
    "derived_terminal_target_records",
    "derived_terminal_target_sources",
    "derived_terminal_target_audit_out",
    "derived_terminal_target_audit_rows",
    "derived_terminal_target_audit_probe_rows",
    "derived_terminal_target_audit_probe_source_records",
    "derived_terminal_target_audit_emitted_rows",
    "derived_terminal_target_audit_branch_emitted_rows",
    "derived_terminal_target_audit_rejected_rows",
    "derived_terminal_target_audit_no_target_record_rows",
    "derived_terminal_target_audit_short_tail_rows",
    "derived_terminal_target_audit_branch_rows",
    "derived_terminal_target_audit_summary_out",
    "derived_terminal_target_audit_summary_rows",
    "derived_terminal_target_audit_summary_selected_sources",
    "derived_terminal_target_audit_summary_rejected_sources",
    "min_derived_terminal_target_tail_bases",
    "min_derived_terminal_target_tail_kmer_count",
    "derived_terminal_target_tail_rows",
    "selected_derived_terminal_target_tail_rows",
    "terminal_target_tail_candidate_rows",
    "terminal_target_tail_ready_rows",
    "terminal_target_tail_protein_supported_rows",
    "terminal_target_tail_protein_source_matched_rows",
    "selected_terminal_target_tail_completion_rows",
    "selected_terminal_target_tail_completion_bases",
    "selected_cap_stopped_unanchored_terminal_target_tail_rows",
    "selected_cap_stopped_unanchored_terminal_target_tail_bases",
    "selected_existing_extension_cap_stopped_unanchored_terminal_target_tail_rows",
    "selected_existing_extension_cap_stopped_unanchored_terminal_target_tail_bases",
    "selected_existing_extension_branch_stopped_unanchored_terminal_target_tail_rows",
    "selected_existing_extension_branch_stopped_unanchored_terminal_target_tail_bases",
    "component_fasta",
    "left_reads",
    "right_reads",
    "out",
    "selected_out",
    "fasta_out",
    "replay_out",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--label")
    parser.add_argument("--side", choices=["left", "right", "both"], default="left")
    parser.add_argument(
        "--source-record",
        action="append",
        default=[],
        help=(
            "only consider this component record as a terminal read-overlap "
            "source; repeatable"
        ),
    )
    parser.add_argument(
        "--source-metadata-records",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help=(
            "TSV records used to overlay transcript-like source metadata onto "
            "component FASTA records; rows are matched by output_id, record_id, "
            "record, materialized_record, source_record, or terminal_record"
        ),
    )
    parser.add_argument(
        "--source-records-from-target-metadata",
        action="store_true",
        help=(
            "seed --source-record filters from component records that have "
            "transcript-like metadata after FASTA headers and overlay TSVs are merged"
        ),
    )
    parser.add_argument(
        "--source-records-from-protein-supported-metadata",
        action="store_true",
        help=(
            "seed --source-record filters from component FASTA transcript-like "
            "metadata whose target IDs have terminal-target protein support"
        ),
    )
    parser.add_argument(
        "--min-protein-supported-metadata-source-gap-bases",
        type=int,
        default=0,
        help=(
            "when seeding --source-record filters from protein-supported "
            "metadata, require at least this FASTA-header gap_remaining_bases "
            "on a compatible terminal_side; 0 disables the gap filter"
        ),
    )
    parser.add_argument(
        "--protein-supported-metadata-source-audit-out",
        type=Path,
        help=(
            "write a TSV audit of protein-supported FASTA-metadata source "
            "seed candidates and their selection/rejection reasons"
        ),
    )
    parser.add_argument(
        "--audit-rejected-protein-supported-metadata-sources",
        action="store_true",
        help=(
            "add protein-supported metadata sources rejected by the source seed "
            "gap/side filters to the read-derived target audit only"
        ),
    )
    parser.add_argument(
        "--source-records-from-rejected-protein-supported-metadata-probes",
        action="store_true",
        help=(
            "promote rejected protein-supported metadata sources into "
            "--source-record filters only when their read-derived target probe "
            "has at least one emitted row and no rejected rows"
        ),
    )
    parser.add_argument(
        "--scan-nested-read-overlaps",
        action="store_true",
        help=(
            "also test read prefixes/suffixes that match an internal offset of "
            "the terminal overlap, allowing exact overlaps longer than "
            "--min-overlap-bases to be discovered"
        ),
    )
    parser.add_argument(
        "--chain-source-record-filters",
        action="store_true",
        help=(
            "when --source-record is set, allow materialized descendants of "
            "selected source records to be considered in later overlap passes"
        ),
    )
    parser.add_argument(
        "--allow-terminal-target-tail-completion",
        action="store_true",
        help=(
            "allow short source-to-terminal-target suffix/prefix completion "
            "candidates from --terminal-target-fasta when read support and "
            "component-novel pair support pass strict guards"
        ),
    )
    parser.add_argument(
        "--terminal-target-fasta",
        type=Path,
        help=(
            "FASTA of trusted terminal targets used only with "
            "--allow-terminal-target-tail-completion"
        ),
    )
    parser.add_argument(
        "--derive-terminal-targets-from-read-kmers",
        action="store_true",
        help=(
            "with --allow-terminal-target-tail-completion, derive short "
            "terminal target sequences from unique oriented read k-mer walks "
            "of the current source record instead of requiring a target FASTA"
        ),
    )
    parser.add_argument(
        "--derived-terminal-target-record",
        help=(
            "optional fixed target record ID to assign to read-derived "
            "terminal target sequences; when omitted, target IDs are inferred "
            "from source FASTA metadata fields such as transcript="
        ),
    )
    parser.add_argument(
        "--min-derived-terminal-target-tail-bases",
        type=int,
        default=1,
        help="minimum read-derived terminal tail bases required to emit a target",
    )
    parser.add_argument(
        "--min-derived-terminal-target-tail-kmer-count",
        type=int,
        default=1,
        help="minimum oriented read-kmer count for each derived tail step",
    )
    parser.add_argument(
        "--max-branch-stopped-derived-terminal-target-tail-bases",
        type=int,
        default=0,
        help=(
            "allow read-derived terminal targets that stop at a branch only when "
            "the accumulated tail has at most this many bases; 0 keeps branch "
            "stops rejected"
        ),
    )
    parser.add_argument(
        "--max-terminal-target-tail-bases",
        type=int,
        default=0,
        help=(
            "maximum target-derived terminal tail bases to append/prepend; "
            "0 disables target tail completion even when the mode is enabled"
        ),
    )
    parser.add_argument(
        "--max-unanchored-terminal-target-tail-bases",
        type=int,
        default=0,
        help=(
            "for read-derived terminal targets with no inherited mate/source "
            "anchor, reject tails longer than this many bases; 0 disables this "
            "extra short-tail guard"
        ),
    )
    parser.add_argument(
        "--max-linear-unanchored-terminal-target-tail-bases",
        type=int,
        default=0,
        help=(
            "larger cap for unanchored read-derived terminal target tails that "
            "stop linearly with no next read k-mer; 0 uses "
            "--max-unanchored-terminal-target-tail-bases"
        ),
    )
    parser.add_argument(
        "--min-linear-unanchored-terminal-target-tail-kmer-count",
        type=int,
        default=2,
        help=(
            "minimum per-step read-kmer count required before the linear "
            "unanchored terminal target tail cap can override the ordinary "
            "unanchored cap"
        ),
    )
    parser.add_argument(
        "--min-protein-source-matched-linear-tail-novel-pair-support",
        type=int,
        default=2,
        help=(
            "diagnostic minimum per-novel-k-mer read-pair support before a "
            "source-matched protein linear-tail worklist candidate is marked "
            "ready for a future relaxed tail-count selector"
        ),
    )
    parser.add_argument(
        "--allow-protein-source-matched-linear-tail-relaxed-floor",
        action="store_true",
        help=(
            "allow source-matched protein-supported linear unanchored terminal "
            "target tails to bypass the ordinary read-derived tail-count floor "
            "only when the Cycle423 relaxed-floor worklist blockers are absent"
        ),
    )
    parser.add_argument(
        "--max-cap-stopped-unanchored-terminal-target-tail-bases",
        type=int,
        default=0,
        help=(
            "larger cap for short unanchored read-derived terminal target tails "
            "that stop only because --max-terminal-target-tail-bases was reached; "
            "0 disables this override"
        ),
    )
    parser.add_argument(
        "--max-existing-extension-cap-stopped-unanchored-terminal-target-tail-bases",
        type=int,
        default=0,
        help=(
            "larger cap for cap-stopped unanchored read-derived terminal target "
            "tails only when the source record is already a materialized "
            "terminal_read_overlap_extension; 0 disables this recursive override"
        ),
    )
    parser.add_argument(
        "--max-existing-extension-branch-stopped-unanchored-terminal-target-tail-bases",
        type=int,
        default=0,
        help=(
            "larger cap for branch-stopped unanchored read-derived terminal "
            "target tails only when the source record is already a materialized "
            "terminal_read_overlap_extension; 0 disables this recursive override"
        ),
    )
    parser.add_argument(
        "--min-cap-stopped-unanchored-terminal-target-tail-kmer-count",
        type=int,
        default=0,
        help=(
            "minimum per-step read-kmer count required before the cap-stopped "
            "unanchored terminal target tail cap can override the ordinary "
            "unanchored cap; 0 disables this extra floor"
        ),
    )
    parser.add_argument(
        "--min-cap-stopped-unanchored-terminal-target-context-kmers",
        type=int,
        default=0,
        help=(
            "minimum number of read-supported tail-context k-mers required "
            "before the cap-stopped unanchored terminal target tail cap can "
            "override the ordinary unanchored cap; 0 disables this extra floor"
        ),
    )
    parser.add_argument(
        "--min-existing-extension-branch-stopped-unanchored-terminal-target-tail-kmer-count",
        type=int,
        default=1,
        help=(
            "minimum per-step read-kmer count required before the "
            "existing-extension branch-stopped unanchored terminal target tail "
            "cap can override the ordinary unanchored cap"
        ),
    )
    parser.add_argument(
        "--min-existing-extension-branch-stopped-unanchored-terminal-target-context-kmers",
        type=int,
        default=0,
        help=(
            "minimum number of read-supported tail-context k-mers required "
            "before the existing-extension branch-stopped unanchored terminal "
            "target tail cap can override the ordinary unanchored cap; 0 "
            "disables this extra floor"
        ),
    )
    parser.add_argument(
        "--min-terminal-target-tail-read-support-fraction",
        type=float,
        default=1.0,
        help="minimum read-kmer support fraction across the target tail context",
    )
    parser.add_argument(
        "--terminal-target-tail-component-novel-pair-support-threshold",
        type=int,
        default=1,
        help=(
            "distinct read pairs required for a target-tail component-novel "
            "k-mer to count as pair-supported"
        ),
    )
    parser.add_argument(
        "--min-terminal-target-tail-component-novel-pair-supported-kmers",
        type=int,
        default=0,
        help=(
            "minimum component-novel k-mers in a target tail candidate that "
            "must be supported by enough distinct read pairs"
        ),
    )
    parser.add_argument(
        "--min-terminal-target-tail-component-novel-pair-supported-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum fraction of component-novel target tail k-mers supported "
            "by enough distinct read pairs"
        ),
    )
    parser.add_argument(
        "--min-terminal-target-tail-chain-mate-source-kmers",
        type=int,
        default=0,
        help=(
            "minimum inherited or direct chain mate/source k-mers required "
            "before a target tail completion can be selected"
        ),
    )
    parser.add_argument(
        "--terminal-target-protein-records",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help=(
            "Swiss-Prot candidate records TSV used to gate terminal targets; "
            "target IDs are read from transcript/mate-chain transcript fields"
        ),
    )
    parser.add_argument(
        "--require-terminal-target-protein-support",
        action="store_true",
        help=(
            "require --terminal-target-protein-records evidence before selecting "
            "a terminal-target tail completion"
        ),
    )
    parser.add_argument(
        "--require-terminal-target-protein-source-match",
        action="store_true",
        help=(
            "when terminal-target protein support is required, only count protein "
            "records whose query/source record id matches the candidate source"
        ),
    )
    parser.add_argument(
        "--require-terminal-target-protein-full-status",
        action="store_true",
        help="only count protein records marked as full-status target evidence",
    )
    parser.add_argument(
        "--require-terminal-target-protein-strong-unique",
        action="store_true",
        help="only count protein records with protein_guidance_class=strong_unique",
    )
    parser.add_argument(
        "--min-terminal-target-protein-top-query-cover-fraction",
        type=float,
        default=0.0,
        help="minimum top query cover fraction for target protein evidence",
    )
    parser.add_argument("--min-overlap-bases", type=int, default=40)
    parser.add_argument(
        "--overlap-pass-bases",
        action="append",
        type=int,
        default=[],
        help=(
            "run sequential terminal-overlap passes with this overlap length; "
            "may be repeated. Defaults to one pass using --min-overlap-bases."
        ),
    )
    parser.add_argument("--min-extension-bases", type=int, default=1)
    parser.add_argument("--max-extension-bases", type=int, default=80)
    parser.add_argument("--component-kmer-k", type=int, default=25)
    parser.add_argument(
        "--component-novel-pair-support-threshold",
        type=int,
        default=2,
        help="distinct read pairs required for a component-novel k-mer to count as pair-supported",
    )
    parser.add_argument(
        "--min-selected-component-novel-pair-supported-kmers",
        type=int,
        default=0,
        help=(
            "minimum pair-supported component-novel k-mers required before selection; "
            "0 disables this guard"
        ),
    )
    parser.add_argument(
        "--min-selected-component-novel-pair-supported-fraction",
        type=float,
        default=0.0,
        help=(
            "minimum fraction of component-novel k-mers supported by distinct read pairs; "
            "0 disables this guard"
        ),
    )
    parser.add_argument(
        "--low-overlap-pair-support-max-overlap-bases",
        type=int,
        default=0,
        help=(
            "apply low-overlap pair-supported novel guards only "
            "to passes at or below this overlap length; 0 disables it"
        ),
    )
    parser.add_argument(
        "--low-overlap-min-selected-component-novel-pair-supported-kmers",
        type=int,
        default=0,
        help=(
            "stronger minimum pair-supported component-novel k-mer count for "
            "low-overlap passes; 0 disables it"
        ),
    )
    parser.add_argument(
        "--low-overlap-min-selected-component-novel-pair-supported-fraction",
        type=float,
        default=0.0,
        help=(
            "stronger minimum pair-supported component-novel fraction for "
            "low-overlap passes; 0 disables it"
        ),
    )
    parser.add_argument(
        "--ultra-low-overlap-pair-support-max-overlap-bases",
        type=int,
        default=0,
        help=(
            "apply a second, stricter pair-supported novel guard tier only "
            "to passes at or below this overlap length; 0 disables it"
        ),
    )
    parser.add_argument(
        "--ultra-low-overlap-min-selected-component-novel-pair-supported-kmers",
        type=int,
        default=0,
        help=(
            "second-tier minimum pair-supported component-novel k-mer count "
            "for ultra-short overlap passes; 0 disables it"
        ),
    )
    parser.add_argument(
        "--ultra-low-overlap-min-selected-component-novel-pair-supported-fraction",
        type=float,
        default=0.0,
        help=(
            "second-tier minimum pair-supported component-novel fraction for "
            "ultra-short overlap passes; 0 disables it"
        ),
    )
    parser.add_argument(
        "--count-backed-pair-support-max-overlap-bases",
        type=int,
        default=0,
        help=(
            "allow short-overlap component-novel pair-support fraction failures "
            "to pass when enough absolute component-novel k-mers are independently "
            "pair-supported; 0 disables this opt-in bypass"
        ),
    )
    parser.add_argument(
        "--count-backed-min-selected-component-novel-pair-supported-kmers",
        type=int,
        default=0,
        help=(
            "minimum pair-supported component-novel k-mers required by "
            "--count-backed-pair-support-max-overlap-bases"
        ),
    )
    parser.add_argument(
        "--count-backed-min-selected-component-novel-pair-supported-fraction",
        type=float,
        default=0.0,
        help=(
            "minimum pair-supported component-novel fraction required by "
            "--count-backed-pair-support-max-overlap-bases"
        ),
    )
    parser.add_argument(
        "--max-single-pair-component-novel-kmers",
        type=int,
        default=0,
        help=(
            "allow candidates with at most this many component-novel k-mers to bypass "
            "--min-selected-component-novel-pair-supported-kmers"
        ),
    )
    parser.add_argument(
        "--component-novel-pair-guard-applies-to-all-novelty",
        action="store_true",
        help=(
            "apply component-novel pair-count and fraction guards to every "
            "candidate with component-novel k-mers, disabling the small-novel "
            "--max-single-pair-component-novel-kmers bypass"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-source-kmers",
        type=int,
        default=0,
        help=(
            "minimum k-mers shared between the selected read's mate and the "
            "source record; 0 disables this guard"
        ),
    )
    parser.add_argument(
        "--low-overlap-min-selected-mate-source-kmers",
        type=int,
        default=0,
        help=(
            "stronger mate-source k-mer floor for low-overlap passes; "
            "0 disables it"
        ),
    )
    parser.add_argument(
        "--ultra-low-overlap-min-selected-mate-source-kmers",
        type=int,
        default=0,
        help=(
            "second-tier mate-source k-mer floor for ultra-short overlap passes; "
            "0 disables it"
        ),
    )
    parser.add_argument(
        "--unanchored-min-selected-component-novel-pair-supported-fraction",
        type=float,
        default=0.0,
        help=(
            "minimum pair-supported component-novel fraction for candidates "
            "with no selected-read mate/source anchor and no inherited run "
            "chain mate/source anchor; 0 disables it"
        ),
    )
    parser.add_argument(
        "--short-overlap-non-run-source-max-overlap-bases",
        type=int,
        default=0,
        help=(
            "apply the non-run-source short-overlap pair-supported fraction "
            "guard to candidates at or below this overlap length; 0 disables it"
        ),
    )
    parser.add_argument(
        "--short-overlap-non-run-source-min-selected-component-novel-pair-supported-fraction",
        type=float,
        default=0.0,
        help=(
            "minimum pair-supported component-novel fraction for short-overlap "
            "candidates whose source was not materialized earlier in this run; "
            "0 disables it"
        ),
    )
    parser.add_argument("--mate-source-kmer-k", type=int, default=25)
    parser.add_argument(
        "--min-chained-extension-mate-source-kmers",
        type=int,
        default=0,
        help=(
            "for extensions of records materialized earlier in this run, require "
            "at least this many read-mate k-mers to anchor either the new read "
            "pair or the inherited extension chain to its source"
        ),
    )
    parser.add_argument(
        "--min-existing-extension-mate-source-kmers",
        type=int,
        default=0,
        help=(
            "for source records that are already terminal_read_overlap_extension "
            "materializations from a previous replay, require the selected read "
            "pair's mate to share at least this many k-mers with the source"
        ),
    )
    parser.add_argument(
        "--allow-existing-extension-pair-supported-bypass",
        action="store_true",
        help=(
            "allow an existing terminal_read_overlap_extension source to bypass "
            "--min-existing-extension-mate-source-kmers when the overlap is long "
            "enough and component-novel k-mers are strongly read-pair supported"
        ),
    )
    parser.add_argument(
        "--min-existing-extension-pair-bypass-overlap-bases",
        type=int,
        default=0,
        help=(
            "minimum overlap required by "
            "--allow-existing-extension-pair-supported-bypass"
        ),
    )
    parser.add_argument(
        "--min-existing-extension-pair-bypass-component-novel-pair-supported-kmers",
        type=int,
        default=0,
        help=(
            "minimum pair-supported component-novel k-mers required by "
            "--allow-existing-extension-pair-supported-bypass"
        ),
    )
    parser.add_argument(
        "--min-existing-extension-pair-bypass-component-novel-pair-supported-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum pair-supported component-novel fraction required by "
            "--allow-existing-extension-pair-supported-bypass"
        ),
    )
    parser.add_argument(
        "--allow-zero-novel-terminal-extensions",
        action="store_true",
        help=(
            "allow terminal read-overlap extensions with zero component-novel "
            "k-mers when they are strongly anchored by the selected read's mate "
            "and have full read-kmer support"
        ),
    )
    parser.add_argument(
        "--zero-novel-reject-existing-sequence",
        action="store_true",
        help=(
            "for --allow-zero-novel-terminal-extensions, reject candidates whose "
            "full extended sequence is already present in another component record"
        ),
    )
    parser.add_argument(
        "--allow-existing-sequence-source-absorption",
        action="store_true",
        help=(
            "select zero-novel terminal extensions whose extended sequence is already "
            "present in another component record, dropping only the source record "
            "instead of appending a duplicate materialized record"
        ),
    )
    parser.add_argument(
        "--allow-promoted-probe-kmer-redundant-read-overlap-extensions",
        action="store_true",
        help=(
            "allow zero-novel read-overlap extensions only for source records "
            "promoted by rejected protein-supported metadata probes; uses the "
            "--min-zero-novel-extension-* evidence thresholds without enabling "
            "global zero-novel terminal extension selection"
        ),
    )
    parser.add_argument(
        "--confirm-promoted-probe-kmer-redundant-read-overlap-extensions",
        action="store_true",
        help=(
            "with --allow-promoted-probe-kmer-redundant-read-overlap-extensions, "
            "select the source-scoped zero-novel read-overlap as confirmation "
            "evidence only, without dropping the source record or appending a "
            "materialized replay record"
        ),
    )
    parser.add_argument(
        "--min-zero-novel-extension-overlap-bases",
        type=int,
        default=0,
        help=(
            "minimum terminal overlap for --allow-zero-novel-terminal-extensions; "
            "0 falls back to the active pass overlap"
        ),
    )
    parser.add_argument(
        "--min-zero-novel-extension-mate-source-kmers",
        type=int,
        default=0,
        help=(
            "minimum selected-read mate/source k-mers required for "
            "--allow-zero-novel-terminal-extensions"
        ),
    )
    parser.add_argument(
        "--min-zero-novel-extension-read-kmer-support-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum read-kmer support fraction required for "
            "--allow-zero-novel-terminal-extensions"
        ),
    )
    parser.add_argument("--read-kmer-support-k", type=int, default=25)
    parser.add_argument("--min-read-kmer-support-fraction", type=float, default=1.0)
    parser.add_argument(
        "--allow-count-backed-terminal-context-read-support",
        action="store_true",
        help=(
            "allow count-backed component-novel terminal-overlap candidates to "
            "bypass the full-record read-support fraction gate when the terminal "
            "extension context k-mers pass --min-terminal-context-read-kmer-support-fraction"
        ),
    )
    parser.add_argument(
        "--min-terminal-context-read-kmer-support-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum read-kmer support fraction across extension plus terminal "
            "flank k-mers for --allow-count-backed-terminal-context-read-support"
        ),
    )
    parser.add_argument(
        "--min-count-backed-terminal-context-mate-source-kmers",
        type=int,
        default=0,
        help=(
            "minimum selected-read mate/source k-mers required before a "
            "count-backed terminal-context read-support bypass is allowed; "
            "0 disables this paired-end anchor"
        ),
    )
    parser.add_argument("--max-selected-component-novel-kmers", type=int, default=80)
    parser.add_argument(
        "--drop-source-records",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="replace selected source records in the replay FASTA",
    )
    parser.add_argument(
        "--preserve-source-record",
        action="append",
        default=[],
        help=(
            "with --drop-source-records, keep this selected source in the replay; "
            "repeatable for delta-guarded absorption/extension audits"
        ),
    )
    parser.add_argument(
        "--preserve-short-overlap-source-records-max-overlap-bases",
        type=int,
        default=0,
        help=(
            "when replacing selected sources, retain source records for selected "
            "extensions whose terminal overlap is at or below this length; 0 disables "
            "this short-overlap isoform-retention guard"
        ),
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--selected-out", type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--derived-terminal-target-audit-out", type=Path)
    parser.add_argument("--derived-terminal-target-audit-summary-out", type=Path)
    parser.add_argument("--promoted-probe-source-selection-summary-out", type=Path)
    parser.add_argument("--promoted-probe-source-gate-diagnostic-out", type=Path)
    parser.add_argument("--promoted-probe-source-confirmation-summary-out", type=Path)
    parser.add_argument("--promoted-probe-source-stitch-summary-out", type=Path)
    parser.add_argument("--protein-source-matched-linear-tail-worklist-out", type=Path)
    parser.add_argument(
        "--stitch-promoted-probe-confirmed-sources",
        action="store_true",
        help=(
            "append exact suffix/prefix stitches from non-materializing promoted "
            "probe confirmations to same-target replay records"
        ),
    )
    parser.add_argument(
        "--min-promoted-probe-confirmed-source-stitch-overlap-bases",
        type=int,
        default=80,
        help=(
            "minimum exact source/partner overlap required by "
            "--stitch-promoted-probe-confirmed-sources"
        ),
    )
    parser.add_argument(
        "--drop-promoted-probe-confirmed-source-stitch-parts",
        action="store_true",
        help=(
            "when a promoted confirmed-source stitch is selected, remove its "
            "exact-contained source and partner records from the replay"
        ),
    )
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("--replay-out", type=Path)
    args = parser.parse_args()
    validate_args(parser, args)

    components = read_fasta(args.component_fasta)
    components, source_metadata_overlay_summary = apply_source_metadata_overlays(
        components,
        args.source_metadata_records or [],
    )
    args.source_metadata_overlay_summary = source_metadata_overlay_summary
    if args.source_records_from_target_metadata:
        inferred_source_records = target_metadata_source_records(components, args)
        args.source_record = sorted(
            set(args.source_record or []) | set(inferred_source_records)
        )
    terminal_targets = read_fasta(args.terminal_target_fasta) if args.terminal_target_fasta else []
    terminal_target_protein_support = build_terminal_target_protein_support(args)
    protein_metadata_source_audit_rows = (
        protein_supported_metadata_source_audit_rows(
            components,
            terminal_target_protein_support,
            args,
        )
        if (
            args.source_records_from_protein_supported_metadata
            or args.protein_supported_metadata_source_audit_out
        )
        else []
    )
    if args.source_records_from_protein_supported_metadata:
        inferred_source_records = selected_protein_supported_metadata_source_records(
            protein_metadata_source_audit_rows
        )
        args.source_record = sorted(
            set(args.source_record or []) | set(inferred_source_records)
        )
    pairs = read_pairs(args.left, args.right)
    oriented_target_read_support = (
        oriented_read_kmer_counts(pairs, args.read_kmer_support_k)
        if args.derive_terminal_targets_from_read_kmers
        else Counter()
    )
    rejected_probe_audit_rows: list[dict[str, str]] = []
    rejected_probe_source_records: list[str] = []
    rejected_probe_promoted_source_records: list[str] = []
    if args.source_records_from_rejected_protein_supported_metadata_probes:
        rejected_probe_audit_rows = derived_terminal_target_audit_rows(
            components,
            terminal_target_protein_support,
            oriented_target_read_support,
            args,
        )
        rejected_probe_source_records = rejected_probe_source_records_from_audit(
            rejected_probe_audit_rows
        )
        rejected_probe_promoted_source_records = (
            promotable_rejected_probe_source_records(rejected_probe_audit_rows)
        )
        args.source_record = sorted(
            set(args.source_record or [])
            | set(rejected_probe_promoted_source_records)
        )
    args.rejected_protein_supported_metadata_probe_source_records = (
        rejected_probe_source_records
    )
    args.rejected_protein_supported_metadata_probe_promoted_source_records = (
        rejected_probe_promoted_source_records
    )
    args.rejected_protein_supported_metadata_probe_audit_rows = (
        rejected_probe_audit_rows
    )
    read_support = read_kmer_counts(pairs, args.read_kmer_support_k)
    component_novel_pair_support = read_kmer_pair_counts(pairs, args.component_kmer_k)
    pass_bases = overlap_pass_bases(args)
    rows, selected, replay_records, derived_target_audit_rows = materialize_passes(
        components,
        terminal_targets,
        terminal_target_protein_support,
        oriented_target_read_support,
        pairs,
        read_support,
        component_novel_pair_support,
        pass_bases,
        args,
    )
    promoted_probe_selection_summary_rows = (
        promoted_probe_source_selection_summary_rows(rows, selected, args)
    )
    promoted_probe_confirmation_summary_rows = (
        promoted_probe_source_confirmation_summary_rows(selected, args)
    )
    promoted_probe_stitch_rows = promoted_probe_source_confirmation_stitch_rows(
        selected,
        replay_records,
        args,
    )
    promoted_probe_stitch_records = promoted_probe_confirmation_stitch_records(
        promoted_probe_stitch_rows
    )
    promoted_probe_stitch_dropped_part_records = (
        promoted_probe_confirmation_stitch_part_records_to_drop(
            promoted_probe_stitch_rows
        )
    )
    if promoted_probe_stitch_dropped_part_records:
        replay_records = [
            record
            for record in replay_records
            if record.name not in promoted_probe_stitch_dropped_part_records
        ]
    replay_records = replay_records + promoted_probe_stitch_records
    promoted_probe_gate_diagnostic_rows = promoted_probe_source_gate_diagnostic_rows(
        rows,
        replay_records,
        args,
    )

    write_tsv(args.out, rows, OUTPUT_FIELDS)
    if args.selected_out:
        write_tsv(args.selected_out, selected, OUTPUT_FIELDS)
    if args.protein_supported_metadata_source_audit_out:
        write_tsv(
            args.protein_supported_metadata_source_audit_out,
            protein_metadata_source_audit_rows,
            PROTEIN_METADATA_SOURCE_AUDIT_FIELDS,
        )
    if args.derived_terminal_target_audit_out:
        write_tsv(
            args.derived_terminal_target_audit_out,
            derived_target_audit_rows,
            DERIVED_TARGET_AUDIT_FIELDS,
        )
    derived_target_audit_summary_rows = derived_terminal_target_audit_summary_rows(
        derived_target_audit_rows,
        selected,
    )
    if args.derived_terminal_target_audit_summary_out:
        write_tsv(
            args.derived_terminal_target_audit_summary_out,
            derived_target_audit_summary_rows,
            DERIVED_TARGET_AUDIT_SUMMARY_FIELDS,
        )
    if args.promoted_probe_source_selection_summary_out:
        write_tsv(
            args.promoted_probe_source_selection_summary_out,
            promoted_probe_selection_summary_rows,
            PROMOTED_PROBE_SELECTION_SUMMARY_FIELDS,
        )
    if args.promoted_probe_source_gate_diagnostic_out:
        write_tsv(
            args.promoted_probe_source_gate_diagnostic_out,
            promoted_probe_gate_diagnostic_rows,
            PROMOTED_PROBE_GATE_DIAGNOSTIC_FIELDS,
        )
    if args.promoted_probe_source_confirmation_summary_out:
        write_tsv(
            args.promoted_probe_source_confirmation_summary_out,
            promoted_probe_confirmation_summary_rows,
            PROMOTED_PROBE_CONFIRMATION_SUMMARY_FIELDS,
        )
    if args.promoted_probe_source_stitch_summary_out:
        write_tsv(
            args.promoted_probe_source_stitch_summary_out,
            promoted_probe_stitch_rows,
            PROMOTED_PROBE_CONFIRMATION_STITCH_FIELDS,
        )
    protein_linear_tail_worklist_rows = protein_source_matched_linear_tail_worklist_rows(
        rows,
        args,
    )
    if args.protein_source_matched_linear_tail_worklist_out:
        write_tsv(
            args.protein_source_matched_linear_tail_worklist_out,
            protein_linear_tail_worklist_rows,
            PROTEIN_SOURCE_MATCHED_LINEAR_TAIL_WORKLIST_FIELDS,
        )
    if args.fasta_out:
        write_fasta_records(
            args.fasta_out,
            materialized_records(selected) + promoted_probe_stitch_records,
        )
    if args.replay_out:
        write_fasta_records(args.replay_out, replay_records)
    write_tsv(
        args.summary_out,
        [
            summary_row(
                components,
                rows,
                selected,
                replay_records,
                pass_bases,
                terminal_target_protein_support,
                protein_metadata_source_audit_rows,
                promoted_probe_selection_summary_rows,
                promoted_probe_gate_diagnostic_rows,
                promoted_probe_confirmation_summary_rows,
                promoted_probe_stitch_rows,
                derived_target_audit_rows,
                derived_target_audit_summary_rows,
                args,
            )
        ],
        SUMMARY_FIELDS,
    )
    return 0


def validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if args.min_overlap_bases <= 0:
        parser.error("--min-overlap-bases must be positive")
    for pass_bases in args.overlap_pass_bases:
        if pass_bases <= 0:
            parser.error("--overlap-pass-bases must be positive")
    if args.min_extension_bases <= 0:
        parser.error("--min-extension-bases must be positive")
    if args.max_extension_bases < args.min_extension_bases:
        parser.error("--max-extension-bases must be at least --min-extension-bases")
    if args.component_kmer_k <= 0:
        parser.error("--component-kmer-k must be positive")
    if args.component_novel_pair_support_threshold <= 0:
        parser.error("--component-novel-pair-support-threshold must be positive")
    if args.min_selected_component_novel_pair_supported_kmers < 0:
        parser.error("--min-selected-component-novel-pair-supported-kmers must be non-negative")
    if not 0 <= args.min_selected_component_novel_pair_supported_fraction <= 1:
        parser.error(
            "--min-selected-component-novel-pair-supported-fraction must be in [0, 1]"
        )
    if args.low_overlap_pair_support_max_overlap_bases < 0:
        parser.error("--low-overlap-pair-support-max-overlap-bases must be non-negative")
    if args.low_overlap_min_selected_component_novel_pair_supported_kmers < 0:
        parser.error(
            "--low-overlap-min-selected-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not 0 <= args.low_overlap_min_selected_component_novel_pair_supported_fraction <= 1:
        parser.error(
            "--low-overlap-min-selected-component-novel-pair-supported-fraction must be in [0, 1]"
        )
    if args.ultra_low_overlap_pair_support_max_overlap_bases < 0:
        parser.error("--ultra-low-overlap-pair-support-max-overlap-bases must be non-negative")
    if args.ultra_low_overlap_min_selected_component_novel_pair_supported_kmers < 0:
        parser.error(
            "--ultra-low-overlap-min-selected-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not 0 <= args.ultra_low_overlap_min_selected_component_novel_pair_supported_fraction <= 1:
        parser.error(
            "--ultra-low-overlap-min-selected-component-novel-pair-supported-fraction "
            "must be in [0, 1]"
        )
    if args.count_backed_pair_support_max_overlap_bases < 0:
        parser.error("--count-backed-pair-support-max-overlap-bases must be non-negative")
    if args.count_backed_min_selected_component_novel_pair_supported_kmers < 0:
        parser.error(
            "--count-backed-min-selected-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.count_backed_min_selected_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--count-backed-min-selected-component-novel-pair-supported-fraction "
            "must be in [0, 1]"
        )
    if args.max_single_pair_component_novel_kmers < 0:
        parser.error("--max-single-pair-component-novel-kmers must be non-negative")
    if args.min_selected_mate_source_kmers < 0:
        parser.error("--min-selected-mate-source-kmers must be non-negative")
    if args.low_overlap_min_selected_mate_source_kmers < 0:
        parser.error("--low-overlap-min-selected-mate-source-kmers must be non-negative")
    if args.ultra_low_overlap_min_selected_mate_source_kmers < 0:
        parser.error(
            "--ultra-low-overlap-min-selected-mate-source-kmers must be non-negative"
        )
    if not 0 <= args.unanchored_min_selected_component_novel_pair_supported_fraction <= 1:
        parser.error(
            "--unanchored-min-selected-component-novel-pair-supported-fraction "
            "must be in [0, 1]"
        )
    if args.short_overlap_non_run_source_max_overlap_bases < 0:
        parser.error(
            "--short-overlap-non-run-source-max-overlap-bases must be non-negative"
        )
    if not (
        0
        <= args.short_overlap_non_run_source_min_selected_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--short-overlap-non-run-source-min-selected-component-novel-pair-supported-fraction "
            "must be in [0, 1]"
        )
    if args.mate_source_kmer_k <= 0:
        parser.error("--mate-source-kmer-k must be positive")
    if args.min_chained_extension_mate_source_kmers < 0:
        parser.error("--min-chained-extension-mate-source-kmers must be non-negative")
    if args.min_existing_extension_mate_source_kmers < 0:
        parser.error("--min-existing-extension-mate-source-kmers must be non-negative")
    if args.min_existing_extension_pair_bypass_overlap_bases < 0:
        parser.error(
            "--min-existing-extension-pair-bypass-overlap-bases must be non-negative"
        )
    if args.min_existing_extension_pair_bypass_component_novel_pair_supported_kmers < 0:
        parser.error(
            "--min-existing-extension-pair-bypass-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_existing_extension_pair_bypass_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-existing-extension-pair-bypass-component-novel-pair-supported-fraction "
            "must be in [0, 1]"
        )
    if args.min_zero_novel_extension_overlap_bases < 0:
        parser.error("--min-zero-novel-extension-overlap-bases must be non-negative")
    if args.min_zero_novel_extension_mate_source_kmers < 0:
        parser.error("--min-zero-novel-extension-mate-source-kmers must be non-negative")
    if not 0 <= args.min_zero_novel_extension_read_kmer_support_fraction <= 1:
        parser.error(
            "--min-zero-novel-extension-read-kmer-support-fraction must be in [0, 1]"
        )
    if args.read_kmer_support_k <= 0:
        parser.error("--read-kmer-support-k must be positive")
    if not 0 <= args.min_read_kmer_support_fraction <= 1:
        parser.error("--min-read-kmer-support-fraction must be in [0, 1]")
    if not 0 <= args.min_terminal_context_read_kmer_support_fraction <= 1:
        parser.error(
            "--min-terminal-context-read-kmer-support-fraction must be in [0, 1]"
        )
    if args.min_count_backed_terminal_context_mate_source_kmers < 0:
        parser.error(
            "--min-count-backed-terminal-context-mate-source-kmers must be non-negative"
        )
    if args.max_selected_component_novel_kmers < 0:
        parser.error("--max-selected-component-novel-kmers must be non-negative")
    if args.preserve_short_overlap_source_records_max_overlap_bases < 0:
        parser.error(
            "--preserve-short-overlap-source-records-max-overlap-bases must be non-negative"
        )
    if args.min_protein_supported_metadata_source_gap_bases < 0:
        parser.error(
            "--min-protein-supported-metadata-source-gap-bases must be non-negative"
        )
    if (
        args.source_records_from_protein_supported_metadata
        and not args.terminal_target_protein_records
    ):
        parser.error(
            "--source-records-from-protein-supported-metadata requires "
            "--terminal-target-protein-records"
        )
    if (
        args.allow_terminal_target_tail_completion
        and not args.terminal_target_fasta
        and not args.derive_terminal_targets_from_read_kmers
    ):
        parser.error(
            "--allow-terminal-target-tail-completion requires --terminal-target-fasta "
            "or --derive-terminal-targets-from-read-kmers"
        )
    if args.derive_terminal_targets_from_read_kmers:
        if not args.allow_terminal_target_tail_completion:
            parser.error(
                "--derive-terminal-targets-from-read-kmers requires "
                "--allow-terminal-target-tail-completion"
            )
        if args.side == "both":
            parser.error(
                "--derive-terminal-targets-from-read-kmers requires --side left or right"
            )
    if args.min_derived_terminal_target_tail_bases < 0:
        parser.error("--min-derived-terminal-target-tail-bases must be non-negative")
    if args.min_derived_terminal_target_tail_kmer_count <= 0:
        parser.error("--min-derived-terminal-target-tail-kmer-count must be positive")
    if args.max_branch_stopped_derived_terminal_target_tail_bases < 0:
        parser.error(
            "--max-branch-stopped-derived-terminal-target-tail-bases must be "
            "non-negative"
        )
    if args.max_terminal_target_tail_bases < 0:
        parser.error("--max-terminal-target-tail-bases must be non-negative")
    if args.max_unanchored_terminal_target_tail_bases < 0:
        parser.error(
            "--max-unanchored-terminal-target-tail-bases must be non-negative"
        )
    if args.max_linear_unanchored_terminal_target_tail_bases < 0:
        parser.error(
            "--max-linear-unanchored-terminal-target-tail-bases must be non-negative"
        )
    if args.min_linear_unanchored_terminal_target_tail_kmer_count < 0:
        parser.error(
            "--min-linear-unanchored-terminal-target-tail-kmer-count must be "
            "non-negative"
        )
    if args.min_protein_source_matched_linear_tail_novel_pair_support < 0:
        parser.error(
            "--min-protein-source-matched-linear-tail-novel-pair-support must be "
            "non-negative"
        )
    if args.max_cap_stopped_unanchored_terminal_target_tail_bases < 0:
        parser.error(
            "--max-cap-stopped-unanchored-terminal-target-tail-bases must be "
            "non-negative"
        )
    if (
        args.max_existing_extension_cap_stopped_unanchored_terminal_target_tail_bases
        < 0
    ):
        parser.error(
            "--max-existing-extension-cap-stopped-unanchored-terminal-target-tail-bases "
            "must be non-negative"
        )
    if (
        args.max_existing_extension_branch_stopped_unanchored_terminal_target_tail_bases
        < 0
    ):
        parser.error(
            "--max-existing-extension-branch-stopped-unanchored-terminal-target-tail-bases "
            "must be non-negative"
        )
    if args.min_cap_stopped_unanchored_terminal_target_tail_kmer_count < 0:
        parser.error(
            "--min-cap-stopped-unanchored-terminal-target-tail-kmer-count must be "
            "non-negative"
        )
    if args.min_cap_stopped_unanchored_terminal_target_context_kmers < 0:
        parser.error(
            "--min-cap-stopped-unanchored-terminal-target-context-kmers must be "
            "non-negative"
        )
    if (
        args.min_existing_extension_branch_stopped_unanchored_terminal_target_tail_kmer_count
        < 0
    ):
        parser.error(
            "--min-existing-extension-branch-stopped-unanchored-terminal-target-tail-kmer-count "
            "must be non-negative"
        )
    if (
        args.min_existing_extension_branch_stopped_unanchored_terminal_target_context_kmers
        < 0
    ):
        parser.error(
            "--min-existing-extension-branch-stopped-unanchored-terminal-target-context-kmers "
            "must be non-negative"
        )
    if not 0 <= args.min_terminal_target_tail_read_support_fraction <= 1:
        parser.error(
            "--min-terminal-target-tail-read-support-fraction must be in [0, 1]"
        )
    if args.terminal_target_tail_component_novel_pair_support_threshold <= 0:
        parser.error(
            "--terminal-target-tail-component-novel-pair-support-threshold "
            "must be positive"
        )
    if args.min_terminal_target_tail_component_novel_pair_supported_kmers < 0:
        parser.error(
            "--min-terminal-target-tail-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_terminal_target_tail_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-terminal-target-tail-component-novel-pair-supported-fraction "
            "must be in [0, 1]"
        )
    if args.min_terminal_target_tail_chain_mate_source_kmers < 0:
        parser.error(
            "--min-terminal-target-tail-chain-mate-source-kmers must be non-negative"
        )
    for spec in args.terminal_target_protein_records:
        if "=" not in spec:
            parser.error("--terminal-target-protein-records entries must be LABEL=PATH")
        label, path = spec.split("=", 1)
        if not label or not path:
            parser.error("--terminal-target-protein-records entries must be LABEL=PATH")
    if (
        args.require_terminal_target_protein_support
        and not args.terminal_target_protein_records
    ):
        parser.error(
            "--require-terminal-target-protein-support requires "
            "--terminal-target-protein-records"
        )
    if (
        args.require_terminal_target_protein_source_match
        and not args.terminal_target_protein_records
    ):
        parser.error(
            "--require-terminal-target-protein-source-match requires "
            "--terminal-target-protein-records"
        )
    if not 0 <= args.min_terminal_target_protein_top_query_cover_fraction <= 1:
        parser.error(
            "--min-terminal-target-protein-top-query-cover-fraction must be in [0, 1]"
        )
    if args.audit_rejected_protein_supported_metadata_sources:
        if not args.derive_terminal_targets_from_read_kmers:
            parser.error(
                "--audit-rejected-protein-supported-metadata-sources requires "
                "--derive-terminal-targets-from-read-kmers"
            )
        if not args.source_records_from_protein_supported_metadata:
            parser.error(
                "--audit-rejected-protein-supported-metadata-sources requires "
                "--source-records-from-protein-supported-metadata"
            )
    if args.source_records_from_rejected_protein_supported_metadata_probes:
        if not args.audit_rejected_protein_supported_metadata_sources:
            parser.error(
                "--source-records-from-rejected-protein-supported-metadata-probes "
                "requires --audit-rejected-protein-supported-metadata-sources"
            )
    if (
        args.allow_promoted_probe_kmer_redundant_read_overlap_extensions
        and not args.source_records_from_rejected_protein_supported_metadata_probes
    ):
        parser.error(
            "--allow-promoted-probe-kmer-redundant-read-overlap-extensions "
            "requires --source-records-from-rejected-protein-supported-metadata-probes"
        )
    if (
        args.confirm_promoted_probe_kmer_redundant_read_overlap_extensions
        and not args.allow_promoted_probe_kmer_redundant_read_overlap_extensions
    ):
        parser.error(
            "--confirm-promoted-probe-kmer-redundant-read-overlap-extensions "
            "requires --allow-promoted-probe-kmer-redundant-read-overlap-extensions"
        )
    if args.min_promoted_probe_confirmed_source_stitch_overlap_bases <= 0:
        parser.error(
            "--min-promoted-probe-confirmed-source-stitch-overlap-bases "
            "must be positive"
        )
    if (
        args.stitch_promoted_probe_confirmed_sources
        and not args.confirm_promoted_probe_kmer_redundant_read_overlap_extensions
    ):
        parser.error(
            "--stitch-promoted-probe-confirmed-sources requires "
            "--confirm-promoted-probe-kmer-redundant-read-overlap-extensions"
        )
    if (
        args.drop_promoted_probe_confirmed_source_stitch_parts
        and not args.stitch_promoted_probe_confirmed_sources
    ):
        parser.error(
            "--drop-promoted-probe-confirmed-source-stitch-parts requires "
            "--stitch-promoted-probe-confirmed-sources"
        )


def overlap_pass_bases(args: argparse.Namespace) -> list[int]:
    return args.overlap_pass_bases or [args.min_overlap_bases]


def build_terminal_target_protein_support(
    args: argparse.Namespace,
) -> dict[str, dict[str, str]]:
    by_target: dict[str, dict[str, object]] = {}
    for spec in args.terminal_target_protein_records or []:
        label, raw_path = spec.split("=", 1)
        for row in read_tsv(Path(raw_path)):
            if not terminal_target_protein_row_passes(row, args):
                continue
            for target in terminal_target_ids_from_protein_row(row):
                support = by_target.setdefault(
                    target,
                    {
                        "records": 0,
                        "full_status_records": 0,
                        "strong_unique_records": 0,
                        "max_query_cover_fraction": 0.0,
                        "labels": set(),
                        "source_records": set(),
                    },
                )
                support["records"] = int(support["records"]) + 1
                if terminal_target_protein_full_status(row):
                    support["full_status_records"] = int(
                        support["full_status_records"]
                    ) + 1
                if row.get("protein_guidance_class", "") == "strong_unique":
                    support["strong_unique_records"] = int(
                        support["strong_unique_records"]
                    ) + 1
                support["max_query_cover_fraction"] = max(
                    float(support["max_query_cover_fraction"]),
                    parse_float(row.get("top_query_cover_fraction", "0")),
                )
                labels = support["labels"]
                if isinstance(labels, set):
                    labels.add(label)
                source_records = support["source_records"]
                if isinstance(source_records, set):
                    source_records.update(terminal_target_protein_source_ids(row))

    out: dict[str, dict[str, str]] = {}
    for target, support in by_target.items():
        labels = support.get("labels", set())
        out[target] = {
            "supported": "true",
            "records": str(support["records"]),
            "full_status_records": str(support["full_status_records"]),
            "strong_unique_records": str(support["strong_unique_records"]),
            "max_query_cover_fraction": format_float(
                float(support["max_query_cover_fraction"])
            ),
            "labels": ";".join(sorted(labels)) if isinstance(labels, set) else "",
            "source_records": ";".join(
                sorted(support.get("source_records", set()))
            )
            if isinstance(support.get("source_records", set()), set)
            else "",
        }
    return out


def terminal_target_protein_row_passes(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    if parse_int(row.get("hits", "0")) <= 0:
        return False
    if (
        parse_float(row.get("top_query_cover_fraction", "0"))
        < args.min_terminal_target_protein_top_query_cover_fraction
    ):
        return False
    if (
        args.require_terminal_target_protein_full_status
        and not terminal_target_protein_full_status(row)
    ):
        return False
    if (
        args.require_terminal_target_protein_strong_unique
        and row.get("protein_guidance_class", "") != "strong_unique"
    ):
        return False
    return bool(terminal_target_ids_from_protein_row(row))


def terminal_target_protein_full_status(row: dict[str, str]) -> bool:
    for field in (
        "mate_chain_full_status",
        "full_status",
        "bridge_swissprot_full_status_protein_supported",
        "protein_fallback_eligible",
    ):
        if parse_bool(row.get(field, "")):
            return True
    statuses = row.get("mate_chain_target_statuses", "")
    return "full" in split_multi_value(statuses)


def terminal_target_ids_from_protein_row(row: dict[str, str]) -> set[str]:
    ids: set[str] = set()
    for field in (
        "transcript",
        "transcripts",
        "mate_chain_transcripts",
        "target_transcript",
        "truth_best_truth_kmer_transcript",
    ):
        ids.update(split_multi_value(row.get(field, "")))
    return {
        value
        for value in ids
        if value and value.lower() not in {"unknown", "none"}
    }


def terminal_target_protein_source_ids(row: dict[str, str]) -> set[str]:
    ids: set[str] = set()
    for field in (
        "query_id",
        "record_id",
        "output_id",
        "source_record",
        "materialized_record",
        "terminal_record",
        "candidate_record",
        "candidate_id",
        "terminal_source",
        "source_id",
    ):
        ids.update(split_multi_value(row.get(field, "")))
    return {
        value
        for value in ids
        if value and value.lower() not in {"unknown", "none"}
    }


def source_record_match_ids(record: FastaRecord) -> set[str]:
    metadata = fasta_header_metadata(record.header)
    ids = {record.name}
    for field in (
        "record_id",
        "output_id",
        "source_record",
        "materialized_record",
        "terminal_record",
        "candidate_record",
        "candidate_id",
    ):
        ids.update(split_multi_value(metadata.get(field, "")))
    return {
        value
        for value in ids
        if value and value.lower() not in {"unknown", "none"}
    }


def terminal_target_protein_support_for_record(
    support_by_target: dict[str, dict[str, str]],
    target: str,
    record: FastaRecord,
    args: argparse.Namespace,
) -> dict[str, str]:
    support = dict(support_by_target.get(target, {}))
    source_records = split_multi_value(support.get("source_records", ""))
    source_matched = bool(source_records & source_record_match_ids(record))
    support["source_matched"] = str(source_matched).lower()
    if args.require_terminal_target_protein_source_match and not source_matched:
        support["supported"] = "false"
        support["records"] = "0"
        support["full_status_records"] = "0"
        support["strong_unique_records"] = "0"
        support["max_query_cover_fraction"] = "0"
    return support


def apply_source_metadata_overlays(
    records: list[FastaRecord],
    specs: list[str],
) -> tuple[list[FastaRecord], dict[str, str]]:
    overlays, row_count = read_source_metadata_overlays(specs)
    matched_records = 0
    targets: set[str] = set()
    out: list[FastaRecord] = []
    for record in records:
        metadata = fasta_header_metadata(record.header)
        lookup_keys = {record.name}
        lookup_keys.update(
            value
            for field in (
                "record_id",
                "output_id",
                "materialized_record",
                "source_record",
                "terminal_record",
            )
            for value in split_multi_value(metadata.get(field, ""))
        )
        merged = merged_source_metadata_overlay(lookup_keys, overlays)
        if not merged:
            out.append(record)
            continue
        matched_records += 1
        targets.update(split_multi_value(merged.get("transcripts", "")))
        out.append(
            FastaRecord(
                header=append_missing_source_metadata(record.header, merged),
                seq=record.seq,
            )
        )
    return out, {
        "rows": str(row_count),
        "matched_records": str(matched_records),
        "targets": ";".join(sorted(targets)),
    }


def read_source_metadata_overlays(
    specs: list[str],
) -> tuple[dict[str, dict[str, set[str]]], int]:
    overlays: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    row_count = 0
    for spec in specs:
        _label, path = parse_labeled_path(spec)
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                row_count += 1
                metadata = source_metadata_overlay_from_row(row)
                if not metadata:
                    continue
                for key in source_metadata_overlay_row_keys(row):
                    for field, values in metadata.items():
                        overlays[key][field].update(values)
    return overlays, row_count


def source_metadata_overlay_from_row(row: dict[str, str]) -> dict[str, set[str]]:
    targets: set[str] = set()
    for field in (
        "transcript",
        "transcripts",
        "target_transcript",
        "mate_chain_transcripts",
        "truth_best_truth_kmer_transcript",
        "best_truth_kmer_transcript",
    ):
        targets.update(split_multi_value(row.get(field, "")))
    metadata: dict[str, set[str]] = {}
    if targets:
        metadata["transcripts"] = {
            value
            for value in targets
            if value and value.lower() not in {"unknown", "none"}
        }

    terminal_side = first_present_value(
        row,
        (
            "terminal_side",
            "source_metadata_terminal_side",
        ),
    )
    if not terminal_side:
        terminal_side = read_terminal_side_to_terminal_side(
            row.get("read_terminal_side", "")
        )
    if terminal_side:
        metadata["terminal_side"] = {terminal_side}

    gap_remaining = first_present_value(
        row,
        (
            "gap_remaining_bases",
            "source_metadata_gap_remaining_bases",
        ),
    )
    if gap_remaining:
        metadata["gap_remaining_bases"] = {gap_remaining}
    return metadata


def source_metadata_overlay_row_keys(row: dict[str, str]) -> set[str]:
    keys: set[str] = set()
    for field in (
        "output_id",
        "record_id",
        "record",
        "materialized_record",
        "source_record",
        "terminal_record",
    ):
        keys.update(split_multi_value(row.get(field, "")))
    return {key for key in keys if key}


def merged_source_metadata_overlay(
    lookup_keys: set[str],
    overlays: dict[str, dict[str, set[str]]],
) -> dict[str, str]:
    merged: dict[str, set[str]] = defaultdict(set)
    for key in lookup_keys:
        for field, values in overlays.get(key, {}).items():
            merged[field].update(values)
    return {
        field: ";".join(sorted(values))
        for field, values in merged.items()
        if values
    }


def append_missing_source_metadata(header: str, metadata: dict[str, str]) -> str:
    existing = fasta_header_metadata(header)
    additions: list[str] = []
    for field in ("transcripts", "terminal_side", "gap_remaining_bases"):
        value = metadata.get(field, "")
        if not value or existing.get(field, ""):
            continue
        additions.append(f"{field}={sanitize_metadata_value(value)}")
    if not additions:
        return header
    return f"{header} {' '.join(additions)}"


def read_terminal_side_to_terminal_side(value: str) -> str:
    if value == "prefix":
        return "left"
    if value == "suffix":
        return "right"
    return value if value in {"left", "right"} else ""


def first_present_value(row: dict[str, str], fields: tuple[str, ...]) -> str:
    for field in fields:
        value = row.get(field, "")
        if value:
            return value
    return ""


def sanitize_metadata_value(value: str) -> str:
    return value.replace(" ", "_")


def parse_labeled_path(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
    else:
        raw_path = spec
        label = Path(raw_path).stem
    if not raw_path:
        raise SystemExit(f"empty metadata TSV path in {spec!r}")
    return label, Path(raw_path)


def target_metadata_source_records(
    records: list[FastaRecord],
    args: argparse.Namespace,
) -> list[str]:
    return [
        record.name
        for record in records
        if source_metadata_terminal_target_records(record)
        and source_metadata_gap_filter_passes(record, args)
    ]


def split_multi_value(raw: str) -> set[str]:
    values: set[str] = set()
    normalized = raw.replace(",", ";").replace("|", ";")
    for value in normalized.split(";"):
        value = value.strip()
        if value:
            values.add(value)
    return values


def oriented_read_kmer_counts(pairs, k: int) -> Counter[str]:
    counts: Counter[str] = Counter()
    for pair in pairs:
        for read in (pair.left, pair.right):
            for sequence in (read.seq.upper(), reverse_complement(read.seq.upper())):
                for offset in range(0, len(sequence) - k + 1):
                    counts[sequence[offset : offset + k]] += 1
    return counts


def read_derived_terminal_target(
    record: FastaRecord,
    source_sequence: str,
    target_record: str,
    counts: Counter[str],
    args: argparse.Namespace,
) -> FastaRecord | None:
    info = read_derived_terminal_target_info(source_sequence, counts, args)
    if not info["target_emitted"]:
        return None
    tail = str(info["tail_sequence"])
    target_sequence = source_sequence + tail if args.side == "right" else tail + source_sequence
    header = (
        f"{target_record}"
        f" source_record={record.name}"
        f" terminal_side={args.side}"
        f" tail_bases={info['tail_bases']}"
        f" terminal_target_tail_from_reads=true"
        f" read_derived_stop_reason={info['tail_stop_reason']}"
        f" read_derived_min_kmer_count={info['context_min_read_kmer_count']}"
    )
    return FastaRecord(header=header, seq=target_sequence)


def read_derived_terminal_target_info(
    source_sequence: str,
    counts: Counter[str],
    args: argparse.Namespace,
) -> dict[str, object]:
    tail, stop_reason, steps = read_derived_terminal_tail(
        source_sequence,
        counts,
        args,
    )
    context_kmers = read_derived_tail_context_kmers(source_sequence, tail, args)
    context_supported = sum(1 for kmer in context_kmers if counts.get(kmer, 0) > 0)
    min_count = min((counts.get(kmer, 0) for kmer in context_kmers), default=0)
    reject_reason = ""
    if len(tail) < args.min_derived_terminal_target_tail_bases:
        reject_reason = "short_tail"
    elif stop_reason == "branch":
        if (
            args.max_branch_stopped_derived_terminal_target_tail_bases > 0
            and len(tail)
            <= args.max_branch_stopped_derived_terminal_target_tail_bases
            and context_kmers
            and context_supported == len(context_kmers)
        ):
            reject_reason = "emitted_branch"
        else:
            reject_reason = "branch"
    elif not context_kmers:
        reject_reason = "no_context_kmers"
    elif context_supported < len(context_kmers):
        reject_reason = "missing_context_read_support"
    else:
        reject_reason = "emitted"
    return {
        "tail_sequence": tail,
        "tail_bases": len(tail),
        "tail_stop_reason": stop_reason,
        "tail_steps": steps,
        "context_kmers": len(context_kmers),
        "context_read_supported_kmers": context_supported,
        "context_min_read_kmer_count": min_count,
        "target_emitted": reject_reason in {"emitted", "emitted_branch"},
        "reject_reason": reject_reason,
    }


def derived_terminal_target_records_for_source(
    record: FastaRecord,
    terminal_target_protein_support: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> list[str]:
    explicit_targets = sorted(
        split_multi_value(args.derived_terminal_target_record or "")
    )
    if explicit_targets:
        return explicit_targets

    targets = source_metadata_terminal_target_records(record)
    if args.require_terminal_target_protein_support:
        targets = [
            target
            for target in targets
            if parse_bool(
                terminal_target_protein_support_for_record(
                    terminal_target_protein_support,
                    target,
                    record,
                    args,
                ).get(
                    "supported",
                    "false",
                )
            )
        ]
    return targets


def source_metadata_terminal_target_records(record: FastaRecord) -> list[str]:
    metadata = fasta_header_metadata(record.header)
    values: set[str] = set()
    for field in (
        "transcript",
        "transcripts",
        "target_transcript",
        "mate_chain_transcripts",
        "truth_best_truth_kmer_transcript",
    ):
        values.update(split_multi_value(metadata.get(field, "")))
    return sorted(
        value
        for value in values
        if value and value.lower() not in {"unknown", "none"}
    )


def protein_supported_metadata_source_records(
    records: list[FastaRecord],
    terminal_target_protein_support: dict[str, dict[str, str]],
    args: argparse.Namespace | None = None,
) -> list[str]:
    source_records: list[str] = []
    for record in records:
        if args is not None and not source_metadata_gap_filter_passes(record, args):
            continue
        if any(
            parse_bool(
                (
                    terminal_target_protein_support_for_record(
                        terminal_target_protein_support,
                        target,
                        record,
                        args,
                    )
                    if args is not None
                    else terminal_target_protein_support.get(target, {})
                ).get(
                    "supported",
                    "false",
                )
            )
            for target in source_metadata_terminal_target_records(record)
        ):
            source_records.append(record.name)
    return source_records


def selected_protein_supported_metadata_source_records(
    audit_rows: list[dict[str, str]],
) -> list[str]:
    return [
        row["source_record"]
        for row in audit_rows
        if row.get("seed_selected") == "true"
    ]


def protein_supported_metadata_source_audit_rows(
    records: list[FastaRecord],
    terminal_target_protein_support: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    preexisting_source_records = set(args.source_record or [])
    for record in records:
        target_records = source_metadata_terminal_target_records(record)
        if not target_records:
            continue
        target_level_protein_supported_targets = [
            target
            for target in target_records
            if parse_bool(
                terminal_target_protein_support.get(target, {}).get(
                    "supported",
                    "false",
                )
            )
        ]
        target_support_for_record = {
            target: terminal_target_protein_support_for_record(
                terminal_target_protein_support,
                target,
                record,
                args,
            )
            for target in target_records
        }
        protein_source_matched_targets = [
            target
            for target, support in target_support_for_record.items()
            if support.get("source_matched") == "true"
        ]
        protein_supported_targets = [
            target
            for target in target_records
            if parse_bool(
                target_support_for_record[target].get(
                    "supported",
                    "false",
                )
            )
        ]
        protein_source_mismatch = (
            args.require_terminal_target_protein_source_match
            and bool(target_level_protein_supported_targets)
            and not bool(protein_supported_targets)
        )
        gap_filter_passed, side_filter_passed = source_metadata_gap_filter_status(
            record,
            args,
        )
        seed_selected = (
            args.source_records_from_protein_supported_metadata
            and bool(protein_supported_targets)
            and gap_filter_passed
            and side_filter_passed
        )
        reject_reason = protein_supported_metadata_source_reject_reason(
            bool(protein_supported_targets),
            protein_source_mismatch,
            gap_filter_passed,
            side_filter_passed,
            seed_selected,
            args,
        )
        rows.append(
            {
                "label": args.label or "",
                "source_record": record.name,
                "source_bases": str(len(record.seq)),
                "terminal_side": args.side,
                "preexisting_source_record_filter": str(
                    record.name in preexisting_source_records
                ).lower(),
                "source_records_from_protein_supported_metadata": str(
                    args.source_records_from_protein_supported_metadata
                ).lower(),
                "source_metadata_terminal_side": source_metadata_terminal_side(record),
                "source_metadata_gap_remaining_bases": str(
                    source_metadata_gap_remaining_bases(record)
                ),
                "min_protein_supported_metadata_source_gap_bases": str(
                    args.min_protein_supported_metadata_source_gap_bases
                ),
                "source_metadata_terminal_target_records": ";".join(target_records),
                "protein_target_supported_records": ";".join(
                    target_level_protein_supported_targets
                ),
                "protein_source_matched_target_records": ";".join(
                    protein_source_matched_targets
                ),
                "protein_supported_target_records": ";".join(protein_supported_targets),
                "protein_supported": str(bool(protein_supported_targets)).lower(),
                "protein_source_mismatch": str(protein_source_mismatch).lower(),
                "gap_filter_passed": str(gap_filter_passed).lower(),
                "side_filter_passed": str(side_filter_passed).lower(),
                "seed_selected": str(seed_selected).lower(),
                "reject_reason": reject_reason,
            }
        )
    return rows


def protein_supported_metadata_source_reject_reason(
    protein_supported: bool,
    protein_source_mismatch: bool,
    gap_filter_passed: bool,
    side_filter_passed: bool,
    seed_selected: bool,
    args: argparse.Namespace,
) -> str:
    if seed_selected:
        return "selected"
    if not args.source_records_from_protein_supported_metadata:
        return "seeding_disabled"
    if not protein_supported:
        if protein_source_mismatch:
            return "protein_source_mismatch"
        return "no_protein_supported_target"
    if not gap_filter_passed:
        return "gap_below_min"
    if not side_filter_passed:
        return "terminal_side_mismatch"
    return "not_selected"


def source_metadata_gap_filter_passes(
    record: FastaRecord,
    args: argparse.Namespace,
) -> bool:
    return all(source_metadata_gap_filter_status(record, args))


def source_metadata_gap_filter_status(
    record: FastaRecord,
    args: argparse.Namespace,
) -> tuple[bool, bool]:
    min_gap = args.min_protein_supported_metadata_source_gap_bases
    if min_gap <= 0:
        return True, True
    gap = source_metadata_gap_remaining_bases(record)
    gap_filter_passed = gap >= min_gap
    terminal_side = source_metadata_terminal_side(record)
    side_filter_passed = (
        args.side == "both" or not terminal_side or terminal_side == args.side
    )
    return gap_filter_passed, side_filter_passed


def source_metadata_terminal_side(record: FastaRecord) -> str:
    return fasta_header_metadata(record.header).get("terminal_side", "")


def source_metadata_gap_remaining_bases(record: FastaRecord) -> int:
    return parse_int(
        fasta_header_metadata(record.header).get("gap_remaining_bases", "0")
    )


def derived_terminal_target_audit_rows(
    records: list[FastaRecord],
    terminal_target_protein_support: dict[str, dict[str, str]],
    counts: Counter[str],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    if not args.derive_terminal_targets_from_read_kmers:
        return []
    rows: list[dict[str, str]] = []
    source_records = set(args.source_record or [])
    seed_audit_by_source = {
        row["source_record"]: row
        for row in protein_supported_metadata_source_audit_rows(
            records,
            terminal_target_protein_support,
            args,
        )
    }
    probe_source_records = rejected_protein_supported_metadata_probe_source_records(
        seed_audit_by_source,
        args,
    )
    audit_source_records = source_records | (
        probe_source_records - source_records
        if args.audit_rejected_protein_supported_metadata_sources
        else set()
    )
    for record in records:
        if audit_source_records and record.name not in audit_source_records:
            continue
        source_sequence = record.seq.upper()
        if len(source_sequence) < args.min_overlap_bases:
            continue
        seed_audit = seed_audit_by_source.get(record.name, {})
        target_records = derived_terminal_target_records_for_source(
            record,
            terminal_target_protein_support,
            args,
        )
        target_records_joined = ";".join(target_records)
        if not target_records:
            rows.append(
                derived_terminal_target_audit_row(
                    record,
                    "",
                    target_records_joined,
                    None,
                    terminal_target_protein_support,
                    seed_audit,
                    record.name in source_records,
                    record.name in probe_source_records,
                    args,
                )
            )
            continue
        for target_record in target_records:
            info = read_derived_terminal_target_info(
                source_sequence,
                counts,
                args,
            )
            rows.append(
                derived_terminal_target_audit_row(
                    record,
                    target_record,
                    target_records_joined,
                    info,
                    terminal_target_protein_support,
                    seed_audit,
                    record.name in source_records,
                    record.name in probe_source_records,
                    args,
                )
            )
    return rows


def rejected_protein_supported_metadata_probe_source_records(
    seed_audit_by_source: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> set[str]:
    if not (
        args.audit_rejected_protein_supported_metadata_sources
        or args.source_records_from_rejected_protein_supported_metadata_probes
    ):
        return set()
    return {
        source
        for source, row in seed_audit_by_source.items()
        if row.get("protein_supported") == "true"
        and row.get("seed_selected") != "true"
    }


def rejected_probe_source_records_from_audit(
    audit_rows: list[dict[str, str]],
) -> list[str]:
    return sorted(
        {
            row.get("source_record", "")
            for row in audit_rows
            if row.get("source_metadata_seed_probe") == "true"
            and row.get("source_record", "")
        }
    )


def promotable_rejected_probe_source_records(
    audit_rows: list[dict[str, str]],
) -> list[str]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in audit_rows:
        if row.get("source_metadata_seed_probe") == "true":
            grouped[row.get("source_record", "")].append(row)
    promoted: list[str] = []
    for source, rows in grouped.items():
        if not source:
            continue
        emitted_rows = sum(row.get("target_emitted") == "true" for row in rows)
        rejected_rows = sum(row.get("target_emitted") != "true" for row in rows)
        if emitted_rows > 0 and rejected_rows == 0:
            promoted.append(source)
    return sorted(promoted)


def derived_terminal_target_audit_row(
    record: FastaRecord,
    target_record: str,
    target_records_for_source: str,
    info: dict[str, object] | None,
    terminal_target_protein_support: dict[str, dict[str, str]],
    seed_audit: dict[str, str],
    source_record_filter_selected: bool,
    source_metadata_seed_probe: bool,
    args: argparse.Namespace,
) -> dict[str, str]:
    source_targets = ";".join(source_metadata_terminal_target_records(record))
    target_support = terminal_target_protein_support_for_record(
        terminal_target_protein_support,
        target_record,
        record,
        args,
    )
    target_emitted = bool(info and info.get("target_emitted"))
    reject_reason = str(info.get("reject_reason", "")) if info else "no_target_record"
    return {
        "label": args.label or "",
        "pass_index": "",
        "pass_min_overlap_bases": "",
        "source_record": record.name,
        "source_bases": str(len(record.seq)),
        "source_metadata_terminal_side": source_metadata_terminal_side(record),
        "source_metadata_gap_remaining_bases": str(
            source_metadata_gap_remaining_bases(record)
        ),
        "source_metadata_terminal_target_records": source_targets,
        "source_record_filter_selected": str(source_record_filter_selected).lower(),
        "source_metadata_seed_selected": seed_audit.get("seed_selected", ""),
        "source_metadata_seed_probe": str(source_metadata_seed_probe).lower(),
        "source_metadata_seed_reject_reason": seed_audit.get("reject_reason", ""),
        "terminal_side": args.side,
        "target_record_mode": (
            "explicit" if args.derived_terminal_target_record else "source_metadata"
        ),
        "target_record": target_record,
        "target_records_for_source": target_records_for_source,
        "target_protein_supported": str(
            parse_bool(target_support.get("supported", "false"))
        ).lower(),
        "target_protein_records": target_support.get("records", "0"),
        "target_protein_full_status_records": target_support.get(
            "full_status_records",
            "0",
        ),
        "target_protein_strong_unique_records": target_support.get(
            "strong_unique_records",
            "0",
        ),
        "target_protein_max_query_cover_fraction": target_support.get(
            "max_query_cover_fraction",
            "0",
        ),
        "target_protein_source_matched": target_support.get("source_matched", "false"),
        "target_protein_source_records": target_support.get("source_records", ""),
        "tail_bases": str(info.get("tail_bases", 0)) if info else "0",
        "tail_sequence": str(info.get("tail_sequence", "")) if info else "",
        "tail_stop_reason": str(info.get("tail_stop_reason", "")) if info else "",
        "tail_steps": str(info.get("tail_steps", 0)) if info else "0",
        "context_kmers": str(info.get("context_kmers", 0)) if info else "0",
        "context_read_supported_kmers": (
            str(info.get("context_read_supported_kmers", 0)) if info else "0"
        ),
        "context_min_read_kmer_count": (
            str(info.get("context_min_read_kmer_count", 0)) if info else "0"
        ),
        "min_required_tail_bases": str(args.min_derived_terminal_target_tail_bases),
        "min_required_tail_kmer_count": str(
            args.min_derived_terminal_target_tail_kmer_count
        ),
        "max_tail_bases": str(args.max_terminal_target_tail_bases),
        "target_emitted": str(target_emitted).lower(),
        "reject_reason": reject_reason,
    }


def derived_terminal_target_audit_summary_rows(
    audit_rows: list[dict[str, str]],
    selected_rows: list[dict[str, str]],
) -> list[dict[str, str]]:
    selected_by_source: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in selected_rows:
        selected_by_source[row.get("source_record", "")].append(row)

    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in audit_rows:
        grouped[row.get("source_record", "")].append(row)

    summaries: list[dict[str, str]] = []
    for source in sorted(grouped):
        rows = grouped[source]
        selected = selected_by_source.get(source, [])
        pass_indices = sorted({parse_int(row.get("pass_index", "0")) for row in rows})
        target_records = sorted(
            {
                row.get("target_record", "")
                for row in rows
                if row.get("target_record", "")
            }
        )
        emitted_tail_sequences = sorted(
            {
                row.get("tail_sequence", "")
                for row in rows
                if row.get("target_emitted") == "true"
                and row.get("tail_sequence", "")
            }
        )
        reject_reasons = sorted(
            {
                row.get("reject_reason", "")
                for row in rows
                if row.get("target_emitted") != "true"
                and row.get("reject_reason", "")
            }
        )
        selected_target_tail_rows = [
            row
            for row in selected
            if terminal_target_tail_completion_selection(row)
        ]
        selected_read_overlap_rows = [
            row
            for row in selected
            if row.get("materialize_reason") == "read_overlap_terminal_extension"
        ]
        summaries.append(
            {
                "label": rows[0].get("label", "") if rows else "",
                "source_record": source,
                "source_bases": rows[0].get("source_bases", "0") if rows else "0",
                "source_metadata_terminal_side": rows[0].get(
                    "source_metadata_terminal_side",
                    "",
                )
                if rows
                else "",
                "source_metadata_gap_remaining_bases": rows[0].get(
                    "source_metadata_gap_remaining_bases",
                    "0",
                )
                if rows
                else "0",
                "first_pass_index": str(pass_indices[0]) if pass_indices else "0",
                "last_pass_index": str(pass_indices[-1]) if pass_indices else "0",
                "pass_indices": ";".join(str(value) for value in pass_indices),
                "source_metadata_terminal_target_records": rows[0].get(
                    "source_metadata_terminal_target_records",
                    "",
                )
                if rows
                else "",
                "target_records": ";".join(target_records),
                "audit_rows": str(len(rows)),
                "emitted_rows": str(
                    sum(row.get("target_emitted") == "true" for row in rows)
                ),
                "rejected_rows": str(
                    sum(row.get("target_emitted") != "true" for row in rows)
                ),
                "no_target_record_rows": str(
                    sum(row.get("reject_reason") == "no_target_record" for row in rows)
                ),
                "short_tail_rows": str(
                    sum(row.get("reject_reason") == "short_tail" for row in rows)
                ),
                "branch_rows": str(
                    sum(row.get("reject_reason") == "branch" for row in rows)
                ),
                "missing_context_read_support_rows": str(
                    sum(
                        row.get("reject_reason") == "missing_context_read_support"
                        for row in rows
                    )
                ),
                "max_tail_bases": str(
                    max(
                        (parse_int(row.get("tail_bases", "0")) for row in rows),
                        default=0,
                    )
                ),
                "max_context_read_supported_kmers": str(
                    max(
                        (
                            parse_int(row.get("context_read_supported_kmers", "0"))
                            for row in rows
                        ),
                        default=0,
                    )
                ),
                "max_context_min_read_kmer_count": str(
                    max(
                        (
                            parse_int(row.get("context_min_read_kmer_count", "0"))
                            for row in rows
                        ),
                        default=0,
                    )
                ),
                "emitted_tail_sequences": ";".join(emitted_tail_sequences),
                "reject_reasons": ";".join(reject_reasons),
                "selected_rows": str(len(selected)),
                "selected_read_overlap_rows": str(len(selected_read_overlap_rows)),
                "selected_target_tail_rows": str(len(selected_target_tail_rows)),
                "selected_extension_bases": str(
                    sum(parse_int(row.get("extension_bases", "0")) for row in selected)
                ),
            }
        )
    return summaries


def promoted_probe_source_selection_summary_rows(
    rows: list[dict[str, str]],
    selected_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    promoted_sources = sorted(
        getattr(
            args,
            "rejected_protein_supported_metadata_probe_promoted_source_records",
            [],
        )
    )
    if not promoted_sources:
        return []

    selected_by_source: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in selected_rows:
        selected_by_source[row.get("source_record", "")].append(row)

    rows_by_source: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        if row.get("source_record", "") in promoted_sources:
            rows_by_source[row.get("source_record", "")].append(row)

    summaries: list[dict[str, str]] = []
    for source in promoted_sources:
        source_rows = rows_by_source.get(source, [])
        selected = selected_by_source.get(source, [])
        unselected = [row for row in source_rows if row.get("selected") != "true"]
        reason_counts = Counter(
            row.get("materialize_reason", "") for row in unselected
        )
        reason_summary = ";".join(
            f"{reason}:{reason_counts[reason]}"
            for reason in sorted(reason_counts)
            if reason
        )
        read_overlap_rows = [
            row
            for row in source_rows
            if row.get("status") == "terminal_read_overlap_extension_candidate"
        ]
        target_tail_rows = [
            row
            for row in source_rows
            if row.get("status") == "terminal_target_tail_completion_candidate"
        ]
        ready_rows = [
            row for row in source_rows if row.get("materialization_ready") == "true"
        ]
        ready_read_overlap_rows = [
            row
            for row in read_overlap_rows
            if row.get("materialization_ready") == "true"
        ]
        ready_target_tail_rows = [
            row
            for row in target_tail_rows
            if row.get("materialization_ready") == "true"
        ]
        selected_read_overlap_rows = [
            row
            for row in selected
            if row.get("materialize_reason") == "read_overlap_terminal_extension"
        ]
        selected_target_tail_rows = [
            row
            for row in selected
            if terminal_target_tail_completion_selection(row)
        ]
        summaries.append(
            {
                "label": args.label or "",
                "source_record": source,
                "candidate_rows": str(len(source_rows)),
                "ready_rows": str(len(ready_rows)),
                "selected_rows": str(len(selected)),
                "unselected_rows": str(len(unselected)),
                "read_overlap_rows": str(len(read_overlap_rows)),
                "target_tail_rows": str(len(target_tail_rows)),
                "ready_read_overlap_rows": str(len(ready_read_overlap_rows)),
                "ready_target_tail_rows": str(len(ready_target_tail_rows)),
                "selected_read_overlap_rows": str(len(selected_read_overlap_rows)),
                "selected_target_tail_rows": str(len(selected_target_tail_rows)),
                "unselected_reasons": reason_summary,
                "max_extension_bases": str(
                    max(
                        (
                            parse_int(row.get("extension_bases", "0"))
                            for row in source_rows
                        ),
                        default=0,
                    )
                ),
                "max_component_novel_kmers": str(
                    max(
                        (
                            parse_int(row.get("component_novel_kmers", "0"))
                            for row in source_rows
                        ),
                        default=0,
                    )
                ),
                "max_component_novel_pair_supported_kmers": str(
                    max(
                        (
                            parse_int(
                                row.get(
                                    "component_novel_pair_supported_kmers",
                                    "0",
                                )
                            )
                            for row in source_rows
                        ),
                        default=0,
                    )
                ),
                "max_component_novel_pair_supported_fraction": format_float(
                    max(
                        (
                            parse_float(
                                row.get(
                                    "component_novel_pair_supported_fraction",
                                    "0",
                                )
                            )
                            for row in source_rows
                        ),
                        default=0.0,
                    )
                ),
                "max_chain_mate_source_kmers": str(
                    max(
                        (
                            parse_int(row.get("chain_mate_source_kmers", "0"))
                            for row in source_rows
                        ),
                        default=0,
                    )
                ),
                "max_terminal_context_read_support_fraction": format_float(
                    max(
                        (
                            parse_float(
                                row.get(
                                    "terminal_context_read_support_fraction",
                                    "0",
                                )
                            )
                            for row in source_rows
                        ),
                        default=0.0,
                    )
                ),
            }
        )
    return summaries


def promoted_probe_source_confirmation_summary_rows(
    selected_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    confirmation_rows = [
        row
        for row in selected_rows
        if promoted_probe_kmer_redundant_read_overlap_confirmation(row)
    ]
    if not confirmation_rows:
        return []

    rows_by_source: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in confirmation_rows:
        rows_by_source[row.get("source_record", "")].append(row)

    summaries: list[dict[str, str]] = []
    for source in sorted(rows_by_source):
        rows = rows_by_source[source]
        source_targets = sorted(
            {
                target
                for row in rows
                for target in split_multi_value(
                    row.get("source_metadata_terminal_target_records", "")
                )
            }
        )
        confirmed_targets = sorted(
            {
                target
                for row in rows
                for target in (
                    split_multi_value(
                        row.get("source_metadata_terminal_target_records", "")
                    )
                    | split_multi_value(row.get("terminal_target_record", ""))
                )
            }
        )
        reason_counts = Counter(
            row.get("materialize_reason", "") for row in rows
        )
        materialized_records = sorted(
            {
                row.get("materialized_record", "")
                for row in rows
                if row.get("materialized_record", "")
            }
        )
        replay_mutation = bool(materialized_records)
        summaries.append(
            {
                "label": args.label or "",
                "source_record": source,
                "terminal_side": ";".join(
                    sorted(
                        {
                            row.get("terminal_side", "")
                            for row in rows
                            if row.get("terminal_side", "")
                        }
                    )
                ),
                "source_metadata_terminal_target_records": ";".join(source_targets),
                "confirmed_target_records": ";".join(confirmed_targets),
                "confirmation_rows": str(len(rows)),
                "confirmation_bases": str(
                    sum(parse_int(row.get("extension_bases", "0")) for row in rows)
                ),
                "max_extension_bases": str(
                    max(
                        (
                            parse_int(row.get("extension_bases", "0"))
                            for row in rows
                        ),
                        default=0,
                    )
                ),
                "max_overlap_bases": str(
                    max(
                        (
                            parse_int(row.get("overlap_bases", "0"))
                            for row in rows
                        ),
                        default=0,
                    )
                ),
                "max_mate_source_kmers": str(
                    max(
                        (
                            parse_int(row.get("mate_source_kmers", "0"))
                            for row in rows
                        ),
                        default=0,
                    )
                ),
                "max_chain_mate_source_kmers": str(
                    max(
                        (
                            parse_int(row.get("chain_mate_source_kmers", "0"))
                            for row in rows
                        ),
                        default=0,
                    )
                ),
                "min_read_support_fraction": format_float(
                    min(
                        (
                            parse_float(row.get("read_support_fraction", "0"))
                            for row in rows
                        ),
                        default=0.0,
                    )
                ),
                "min_terminal_context_read_support_fraction": format_float(
                    min(
                        (
                            parse_float(
                                row.get(
                                    "terminal_context_read_support_fraction",
                                    "0",
                                )
                            )
                            for row in rows
                        ),
                        default=0.0,
                    )
                ),
                "confirmation_reads": ";".join(
                    sorted(
                        {
                            row.get("read_name", "")
                            for row in rows
                            if row.get("read_name", "")
                        }
                    )
                ),
                "confirmation_reasons": ";".join(
                    f"{reason}:{reason_counts[reason]}"
                    for reason in sorted(reason_counts)
                    if reason
                ),
                "materialized_records": ";".join(materialized_records),
                "replay_mutation": str(replay_mutation).lower(),
                "confirmed_without_replay_mutation": str(
                    not replay_mutation
                ).lower(),
            }
        )
    return summaries


def promoted_probe_source_confirmation_stitch_rows(
    selected_rows: list[dict[str, str]],
    replay_records: list[FastaRecord],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    if not args.stitch_promoted_probe_confirmed_sources:
        return []

    confirmation_rows = [
        row
        for row in selected_rows
        if promoted_probe_kmer_redundant_read_overlap_confirmation(row)
    ]
    if not confirmation_rows:
        return []

    replay_by_name = {record.name: record for record in replay_records}
    existing_sequences = {record.seq.upper() for record in replay_records}
    selected_sequences: set[str] = set()
    used_names = {record.name for record in replay_records}
    stitch_rows: list[dict[str, str]] = []
    next_stitch_index = 1
    min_overlap = args.min_promoted_probe_confirmed_source_stitch_overlap_bases

    for confirmation in sorted(
        confirmation_rows,
        key=lambda row: (
            row.get("source_record", ""),
            row.get("terminal_side", ""),
            row.get("read_name", ""),
        ),
    ):
        source_name = confirmation.get("source_record", "")
        source_record = replay_by_name.get(source_name)
        if source_record is None:
            stitch_rows.append(
                promoted_probe_confirmation_stitch_report_row(
                    confirmation,
                    None,
                    "",
                    "",
                    "",
                    "",
                    0,
                    "",
                    "false",
                    "missing_source_record",
                    args,
                )
            )
            continue

        confirmed_targets = confirmed_target_records_for_confirmation(
            confirmation,
            source_record,
        )
        candidates: list[dict[str, str]] = []
        for partner_record in replay_records:
            if partner_record.name == source_record.name:
                continue
            partner_targets = set(source_metadata_terminal_target_records(partner_record))
            shared_targets = sorted(confirmed_targets & partner_targets)
            if not shared_targets:
                continue
            candidate = promoted_probe_confirmation_stitch_candidate_row(
                confirmation,
                source_record,
                partner_record,
                confirmed_targets,
                shared_targets,
                min_overlap,
                existing_sequences,
                args,
            )
            candidates.append(candidate)

        ready_candidates = [
            row for row in candidates if row.get("materialization_ready") == "true"
        ]
        selected_row: dict[str, str] | None = None
        if ready_candidates:
            selected_row = sorted(
                ready_candidates,
                key=lambda row: (
                    -parse_int(row.get("stitched_bases", "0")),
                    -parse_int(row.get("overlap_bases", "0")),
                    row.get("partner_record", ""),
                ),
            )[0]
            if selected_row.get("stitch_sequence", "") in selected_sequences:
                selected_row["materialization_ready"] = "false"
                selected_row["reject_reason"] = "duplicate_selected_stitch_sequence"
                selected_row = None

        for row in candidates:
            if row is selected_row:
                row["selected"] = "true"
                row["materialized_record"] = next_promoted_probe_stitch_name(
                    used_names,
                    next_stitch_index,
                )
                if args.drop_promoted_probe_confirmed_source_stitch_parts:
                    row["drop_source_record"] = "true"
                    row["drop_partner_record"] = "true"
                    row["dropped_part_records"] = "2"
                    row["dropped_part_bases"] = str(
                        parse_int(row.get("source_bases", "0"))
                        + parse_int(row.get("partner_bases", "0"))
                    )
                used_names.add(row["materialized_record"])
                selected_sequences.add(row.get("stitch_sequence", ""))
                next_stitch_index += 1
            elif row.get("materialization_ready") == "true":
                row["materialization_ready"] = "false"
                row["reject_reason"] = "lower_rank_same_source_confirmation"
            stitch_rows.append(row)

    for index, row in enumerate(stitch_rows, start=1):
        row["stitch_id"] = f"promoted_probe_confirmed_source_stitch_candidate_{index}"
    return stitch_rows


def confirmed_target_records_for_confirmation(
    confirmation: dict[str, str],
    source_record: FastaRecord,
) -> set[str]:
    targets = (
        split_multi_value(confirmation.get("source_metadata_terminal_target_records", ""))
        | split_multi_value(confirmation.get("terminal_target_record", ""))
        | set(source_metadata_terminal_target_records(source_record))
    )
    return {target for target in targets if target}


def promoted_probe_confirmation_stitch_candidate_row(
    confirmation: dict[str, str],
    source_record: FastaRecord,
    partner_record: FastaRecord,
    confirmed_targets: set[str],
    shared_targets: list[str],
    min_overlap: int,
    existing_sequences: set[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    side = confirmation.get("terminal_side", "")
    source_sequence = source_record.seq.upper()
    partner_sequence = partner_record.seq.upper()
    if side == "left":
        overlap = suffix_prefix_overlap(partner_sequence, source_sequence, 1)
        stitch_order = "partner_then_source"
        stitch_sequence = partner_sequence + source_sequence[overlap:]
        added_bases = len(partner_sequence) - overlap
    else:
        overlap = suffix_prefix_overlap(source_sequence, partner_sequence, 1)
        stitch_order = "source_then_partner"
        stitch_sequence = source_sequence + partner_sequence[overlap:]
        added_bases = len(partner_sequence) - overlap

    ready = True
    reject_reason = ""
    if overlap < min_overlap:
        ready = False
        reject_reason = "short_overlap"
    elif len(stitch_sequence) <= max(len(source_sequence), len(partner_sequence)):
        ready = False
        reject_reason = "not_longer_than_parts"
    elif stitch_sequence in existing_sequences:
        ready = False
        reject_reason = "duplicate_replay_sequence"

    return promoted_probe_confirmation_stitch_report_row(
        confirmation,
        source_record,
        partner_record.name,
        ";".join(source_metadata_terminal_target_records(partner_record)),
        ";".join(sorted(confirmed_targets)),
        ";".join(shared_targets),
        overlap,
        stitch_order,
        str(ready).lower(),
        reject_reason,
        args,
        stitched_sequence=stitch_sequence,
        added_bases=added_bases,
        partner_bases=len(partner_sequence),
    )


def promoted_probe_confirmation_stitch_report_row(
    confirmation: dict[str, str],
    source_record: FastaRecord | None,
    partner_record: str,
    partner_targets: str,
    confirmed_targets: str,
    shared_targets: str,
    overlap_bases: int,
    stitch_order: str,
    ready: str,
    reject_reason: str,
    args: argparse.Namespace,
    *,
    stitched_sequence: str = "",
    added_bases: int = 0,
    partner_bases: int = 0,
) -> dict[str, str]:
    source_targets = (
        ";".join(source_metadata_terminal_target_records(source_record))
        if source_record is not None
        else confirmation.get("source_metadata_terminal_target_records", "")
    )
    return {
        "label": args.label or "",
        "stitch_id": "",
        "status": "promoted_probe_confirmed_source_stitch_candidate",
        "materialization_ready": ready,
        "selected": "false",
        "reject_reason": reject_reason,
        "materialized_record": "",
        "source_record": confirmation.get("source_record", ""),
        "partner_record": partner_record,
        "terminal_side": confirmation.get("terminal_side", ""),
        "stitch_order": stitch_order,
        "source_metadata_terminal_target_records": source_targets,
        "partner_metadata_terminal_target_records": partner_targets,
        "confirmed_target_records": confirmed_targets,
        "shared_target_records": shared_targets,
        "overlap_bases": str(overlap_bases),
        "source_bases": str(len(source_record.seq)) if source_record is not None else "0",
        "partner_bases": str(partner_bases),
        "stitched_bases": str(len(stitched_sequence)),
        "added_bases": str(added_bases),
        "confirmation_bases": confirmation.get("extension_bases", ""),
        "confirmation_reads": confirmation.get("read_name", ""),
        "max_chain_mate_source_kmers": confirmation.get("chain_mate_source_kmers", ""),
        "min_read_support_fraction": confirmation.get("read_support_fraction", ""),
        "drop_source_record": "false",
        "drop_partner_record": "false",
        "dropped_part_records": "0",
        "dropped_part_bases": "0",
        "stitch_sequence": stitched_sequence,
    }


def next_promoted_probe_stitch_name(used: set[str], start_index: int) -> str:
    index = start_index
    while True:
        name = f"promoted_probe_confirmed_source_stitch_{index}"
        if name not in used:
            return name
        index += 1


def promoted_probe_confirmation_stitch_records(
    rows: list[dict[str, str]],
) -> list[FastaRecord]:
    return [
        FastaRecord(
            header=promoted_probe_confirmation_stitch_header(row),
            seq=row.get("stitch_sequence", ""),
        )
        for row in rows
        if row.get("selected") == "true" and row.get("stitch_sequence", "")
    ]


def promoted_probe_confirmation_stitch_part_records_to_drop(
    rows: list[dict[str, str]],
) -> dict[str, int]:
    dropped: dict[str, int] = {}
    for row in rows:
        if row.get("selected") != "true":
            continue
        if row.get("drop_source_record") == "true":
            source = row.get("source_record", "")
            if source:
                dropped[source] = parse_int(row.get("source_bases", "0"))
        if row.get("drop_partner_record") == "true":
            partner = row.get("partner_record", "")
            if partner:
                dropped[partner] = parse_int(row.get("partner_bases", "0"))
    return dropped


def promoted_probe_confirmation_stitch_header(row: dict[str, str]) -> str:
    targets = row.get("shared_target_records", "") or row.get(
        "confirmed_target_records",
        "",
    )
    target_part = f" transcripts={targets}" if targets else ""
    return (
        f"{row['materialized_record']}"
        f" source={row['source_record']}"
        f" partner={row['partner_record']}"
        f"{target_part}"
        f" side={row['terminal_side']}"
        f" stitch_order={row['stitch_order']}"
        f" overlap_bases={row['overlap_bases']}"
        f" added_bases={row['added_bases']}"
        f" len={row['stitched_bases']}"
        f" materialized_promoted_probe_confirmed_source_stitch=true"
    )


def promoted_probe_source_gate_diagnostic_rows(
    rows: list[dict[str, str]],
    replay_records: list[FastaRecord],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    promoted_sources = set(
        getattr(
            args,
            "rejected_protein_supported_metadata_probe_promoted_source_records",
            [],
        )
    )
    if not promoted_sources:
        return []

    diagnostics: list[dict[str, str]] = []
    for row in rows:
        source = row.get("source_record", "")
        if source not in promoted_sources:
            continue

        replay_match = sequence_match(
            row.get("extended_sequence", ""),
            replay_records,
            exclude=source,
        )
        if replay_match is None:
            replay_record = ""
            replay_orientation = ""
            replay_offset = ""
        else:
            replay_record, replay_orientation, replay_offset_int = replay_match
            replay_offset = str(replay_offset_int)

        exact_contained = bool(row.get("existing_sequence_record", "")) or (
            replay_match is not None
        )
        component_novel_kmers = parse_int(row.get("component_novel_kmers", "0"))
        component_pair_supported = parse_int(
            row.get("component_novel_pair_supported_kmers", "0")
        )
        materialize_reason = row.get("materialize_reason", "")
        component_kmer_redundant = component_novel_kmers == 0
        kmer_redundant_not_exact = component_kmer_redundant and not exact_contained
        low_pair_support_novel = (
            materialize_reason == "component_novel_pair_support_fraction"
            or (component_novel_kmers > 0 and component_pair_supported == 0)
        )
        if materialize_reason in {
            "promoted_probe_kmer_redundant_read_overlap_extension",
            "promoted_probe_kmer_redundant_read_overlap_confirmation",
        }:
            gate_class = materialize_reason
        elif exact_contained:
            gate_class = "exact_contained"
        elif materialize_reason == "short_extension":
            gate_class = "short_extension"
        elif kmer_redundant_not_exact:
            gate_class = "kmer_redundant_not_exact_contained"
        elif low_pair_support_novel:
            gate_class = "low_pair_support_novel"
        else:
            gate_class = materialize_reason or "unknown"

        diagnostics.append(
            {
                "label": args.label or "",
                "source_record": source,
                "pass_index": row.get("pass_index", ""),
                "extension_id": row.get("extension_id", ""),
                "status": row.get("status", ""),
                "materialization_ready": row.get("materialization_ready", ""),
                "selected": row.get("selected", ""),
                "materialize_reason": materialize_reason,
                "candidate_gate_class": gate_class,
                "terminal_side": row.get("terminal_side", ""),
                "read_name": row.get("read_name", ""),
                "terminal_target_record": row.get("terminal_target_record", ""),
                "terminal_target_derived_from_reads": row.get(
                    "terminal_target_derived_from_reads",
                    "",
                ),
                "extension_bases": row.get("extension_bases", ""),
                "extended_bases": row.get("extended_bases", ""),
                "component_kmers": row.get("component_kmers", ""),
                "component_existing_kmers": row.get("component_existing_kmers", ""),
                "component_novel_kmers": row.get("component_novel_kmers", ""),
                "component_novel_pair_supported_kmers": row.get(
                    "component_novel_pair_supported_kmers",
                    "",
                ),
                "component_novel_pair_supported_fraction": row.get(
                    "component_novel_pair_supported_fraction",
                    "",
                ),
                "chain_mate_source_kmers": row.get("chain_mate_source_kmers", ""),
                "terminal_context_read_support_fraction": row.get(
                    "terminal_context_read_support_fraction",
                    "",
                ),
                "existing_sequence_record": row.get("existing_sequence_record", ""),
                "existing_sequence_orientation": row.get(
                    "existing_sequence_orientation",
                    "",
                ),
                "existing_sequence_offset": row.get("existing_sequence_offset", ""),
                "final_replay_contains_extended_sequence": str(
                    replay_match is not None
                ).lower(),
                "final_replay_containing_record": replay_record,
                "final_replay_containing_orientation": replay_orientation,
                "final_replay_containing_offset": replay_offset,
                "exact_contained": str(exact_contained).lower(),
                "component_kmer_redundant": str(component_kmer_redundant).lower(),
                "kmer_redundant_not_exact_contained": str(
                    kmer_redundant_not_exact
                ).lower(),
                "low_pair_support_novel_candidate": str(
                    low_pair_support_novel
                ).lower(),
            }
        )
    return diagnostics


def read_derived_terminal_tail(
    source_sequence: str,
    counts: Counter[str],
    args: argparse.Namespace,
) -> tuple[str, str, int]:
    k = args.read_kmer_support_k
    source_kmers = {
        source_sequence[offset : offset + k]
        for offset in range(0, len(source_sequence) - k + 1)
    }
    context = (
        source_sequence[-(k - 1) :]
        if args.side == "right"
        else source_sequence[: k - 1]
    )
    tail = ""
    for step in range(args.max_terminal_target_tail_bases):
        options: list[tuple[str, int]] = []
        for base in "ACGT":
            if args.side == "right":
                kmer = context[-(k - 1) :] + base
            else:
                kmer = base + context[: k - 1]
            if kmer in source_kmers:
                continue
            count = counts.get(kmer, 0)
            if count >= args.min_derived_terminal_target_tail_kmer_count:
                options.append((base, count))
        if not options:
            return tail, "no_next_kmer", step
        if len(options) > 1:
            return tail, "branch", step
        base = options[0][0]
        if args.side == "right":
            tail += base
            context += base
        else:
            tail = base + tail
            context = base + context
    return tail, "max_tail_bases", args.max_terminal_target_tail_bases


def read_derived_tail_context_kmers(
    source_sequence: str,
    tail: str,
    args: argparse.Namespace,
) -> list[str]:
    if not tail:
        return []
    k = args.read_kmer_support_k
    flank = k - 1
    context = (
        source_sequence[-flank:] + tail
        if args.side == "right"
        else tail + source_sequence[:flank]
    )
    return [context[offset : offset + k] for offset in range(len(context) - k + 1)]


def materialize_passes(
    components: list[FastaRecord],
    terminal_targets: list[FastaRecord],
    terminal_target_protein_support: dict[str, dict[str, str]],
    oriented_target_read_support: Counter[str],
    pairs,
    read_support,
    component_novel_pair_support,
    pass_bases: list[int],
    args: argparse.Namespace,
) -> tuple[
    list[dict[str, str]],
    list[dict[str, str]],
    list[FastaRecord],
    list[dict[str, str]],
]:
    active_components = list(components)
    rows: list[dict[str, str]] = []
    selected: list[dict[str, str]] = []
    derived_target_audit_rows: list[dict[str, str]] = []
    used_names = {record.name for record in active_components}
    source_run_mate_source_kmers: dict[str, int] = {}
    chained_source_records = set(args.source_record or [])
    confirmed_source_records: set[str] = set()
    next_candidate_index = 1
    pair_by_id = {pair.pair_id: pair for pair in pairs}

    for pass_index, min_overlap in enumerate(pass_bases, start=1):
        pass_args = argparse.Namespace(**vars(args))
        pass_args.min_overlap_bases = min_overlap
        if args.chain_source_record_filters and chained_source_records:
            pass_args.source_record = sorted(
                chained_source_records - confirmed_source_records
            )
        elif args.source_record:
            pass_args.source_record = [
                source
                for source in args.source_record
                if source not in confirmed_source_records
            ]
        component_kmers = all_component_kmers(active_components, pass_args.component_kmer_k)
        pass_audit_rows = derived_terminal_target_audit_rows(
            active_components,
            terminal_target_protein_support,
            oriented_target_read_support,
            pass_args,
        )
        for row in pass_audit_rows:
            row["pass_index"] = str(pass_index)
            row["pass_min_overlap_bases"] = str(min_overlap)
        derived_target_audit_rows.extend(pass_audit_rows)
        prefix_index, suffix_index = read_terminal_indexes(pairs, min_overlap)
        pass_rows = extension_rows(
            active_components,
            terminal_targets,
            terminal_target_protein_support,
            oriented_target_read_support,
            prefix_index,
            suffix_index,
            component_kmers,
            read_support,
            component_novel_pair_support,
            pair_by_id,
            source_run_mate_source_kmers,
            pass_args,
        )
        pass_rows.sort(key=extension_sort_key)
        for row in pass_rows:
            row["pass_index"] = str(pass_index)
            row["pass_min_overlap_bases"] = str(min_overlap)
            row["extension_id"] = (
                f"terminal_read_overlap_extension_candidate_{next_candidate_index}"
            )
            next_candidate_index += 1

        pass_selected = selected_rows(pass_rows, active_components)
        next_materialized_index = (
            sum(not nonmaterializing_selection(row) for row in selected) + 1
        )
        for row in pass_selected:
            name = ""
            if not nonmaterializing_selection(row):
                name = next_materialized_name(used_names, next_materialized_index)
            row["selected"] = "true"
            row["materialized_record"] = name
            row["selection_reason"] = (
                f"pass={row['pass_index']};"
                f"pass_min_overlap_bases={row['pass_min_overlap_bases']};"
                f"source={row['source_record']};"
                f"side={row['terminal_side']};"
                f"read={row['read_name']};"
                f"overlap_bases={row['overlap_bases']};"
                f"extension_bases={row['extension_bases']};"
                f"component_novel_pair_supported_kmers="
                f"{row['component_novel_pair_supported_kmers']};"
                f"component_novel_pair_supported_fraction="
                f"{row['component_novel_pair_supported_fraction']};"
                f"chain_mate_source_kmers={row['chain_mate_source_kmers']};"
                f"existing_extension_pair_supported_bypass="
                f"{row['existing_extension_pair_supported_bypass']};"
                f"existing_sequence_record={row['existing_sequence_record']};"
                f"read_support_fraction={row['read_support_fraction']}"
            )
            if promoted_probe_kmer_redundant_read_overlap_confirmation(row):
                confirmed_source_records.add(row.get("source_record", ""))
                if args.chain_source_record_filters:
                    chained_source_records.discard(row.get("source_record", ""))
            if name:
                used_names.add(name)
                source_run_mate_source_kmers[name] = parse_int(
                    row.get("chain_mate_source_kmers", "0")
                )
                if (
                    args.chain_source_record_filters
                    and row.get("source_record", "") in chained_source_records
                ):
                    chained_source_records.add(name)
                next_materialized_index += 1

        drops = source_records_to_drop(pass_selected, args)
        retained = (
            [record for record in active_components if record.name not in drops]
            if args.drop_source_records
            else active_components
        )
        active_components = retained + materialized_records(pass_selected)
        rows.extend(pass_rows)
        selected.extend(pass_selected)

    return rows, selected, active_components, derived_target_audit_rows


def read_kmer_pair_counts(pairs, k: int) -> dict[str, int]:
    pair_ids_by_kmer: dict[str, set[str]] = defaultdict(set)
    for pair in pairs:
        for read in (pair.left, pair.right):
            for kmer in sequence_kmers(read.seq, k):
                pair_ids_by_kmer[kmer].add(pair.pair_id)
    return {kmer: len(pair_ids) for kmer, pair_ids in pair_ids_by_kmer.items()}


def read_terminal_indexes(pairs, min_overlap: int):
    prefix: dict[str, list[tuple[str, str, str, str]]] = defaultdict(list)
    suffix: dict[str, list[tuple[str, str, str, str]]] = defaultdict(list)
    for pair in pairs:
        for read in (pair.left, pair.right):
            for orientation, sequence in [("+", read.seq), ("-", reverse_complement(read.seq))]:
                if len(sequence) < min_overlap:
                    continue
                item = (pair.pair_id, read.name, orientation, sequence)
                prefix[sequence[:min_overlap]].append(item)
                suffix[sequence[-min_overlap:]].append(item)
    return prefix, suffix


def extension_rows(
    components: list[FastaRecord],
    terminal_targets: list[FastaRecord],
    terminal_target_protein_support: dict[str, dict[str, str]],
    oriented_target_read_support: Counter[str],
    prefix_index,
    suffix_index,
    component_kmers: set[str],
    read_support,
    component_novel_pair_support,
    pair_by_id,
    source_run_mate_source_kmers: dict[str, int],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    source_records = set(args.source_record or [])
    max_prefix_read_bases = max_indexed_read_bases(prefix_index)
    max_suffix_read_bases = max_indexed_read_bases(suffix_index)
    for record in components:
        if source_records and record.name not in source_records:
            continue
        sequence = record.seq.upper()
        if len(sequence) < args.min_overlap_bases:
            continue
        if args.side in {"right", "both"}:
            for read in terminal_overlap_reads(
                sequence,
                "right",
                prefix_index,
                args.min_overlap_bases,
                max_prefix_read_bases,
                args.scan_nested_read_overlaps,
            ):
                rows.append(
                    extension_row(
                        record,
                        "right",
                        read,
                        sequence,
                        components,
                        component_kmers,
                        read_support,
                        component_novel_pair_support,
                        pair_by_id,
                        source_run_mate_source_kmers,
                        args,
                    )
                )
        if args.side in {"left", "both"}:
            for read in terminal_overlap_reads(
                sequence,
                "left",
                suffix_index,
                args.min_overlap_bases,
                max_suffix_read_bases,
                args.scan_nested_read_overlaps,
            ):
                rows.append(
                    extension_row(
                        record,
                        "left",
                        read,
                        sequence,
                        components,
                        component_kmers,
                        read_support,
                        component_novel_pair_support,
                        pair_by_id,
                        source_run_mate_source_kmers,
                        args,
                    )
                )
        active_terminal_targets = list(terminal_targets)
        if args.derive_terminal_targets_from_read_kmers:
            for target_record in derived_terminal_target_records_for_source(
                record,
                terminal_target_protein_support,
                args,
            ):
                derived = read_derived_terminal_target(
                    record,
                    sequence,
                    target_record,
                    oriented_target_read_support,
                    args,
                )
                if derived is not None:
                    active_terminal_targets.append(derived)
        if args.allow_terminal_target_tail_completion and active_terminal_targets:
            rows.extend(
                terminal_target_tail_rows(
                    record,
                    sequence,
                    components,
                    active_terminal_targets,
                    terminal_target_protein_support,
                    component_kmers,
                    read_support,
                    component_novel_pair_support,
                    source_run_mate_source_kmers,
                    args,
                )
            )
    return [row for row in rows if row["materialize_reason"] != "no_overlap"]


def max_indexed_read_bases(index) -> int:
    return max((len(item[3]) for values in index.values() for item in values), default=0)


def terminal_overlap_reads(
    sequence: str,
    side: str,
    index,
    min_overlap: int,
    max_read_bases: int,
    scan_nested: bool,
) -> list[tuple[str, str, str, str]]:
    keys: list[str] = []
    if side == "right":
        keys.append(sequence[-min_overlap:])
        if scan_nested:
            max_overlap = min(len(sequence), max_read_bases)
            keys.extend(
                sequence[-overlap : -overlap + min_overlap]
                for overlap in range(min_overlap + 1, max_overlap + 1)
            )
    else:
        keys.append(sequence[:min_overlap])
        if scan_nested:
            max_overlap = min(len(sequence), max_read_bases)
            keys.extend(
                sequence[overlap - min_overlap : overlap]
                for overlap in range(min_overlap + 1, max_overlap + 1)
            )

    out: list[tuple[str, str, str, str]] = []
    seen: set[tuple[str, str, str]] = set()
    for key in keys:
        for item in index.get(key, []):
            item_key = (item[0], item[1], item[2])
            if item_key in seen:
                continue
            seen.add(item_key)
            out.append(item)
    return out


def terminal_target_tail_rows(
    record: FastaRecord,
    source_sequence: str,
    components: list[FastaRecord],
    terminal_targets: list[FastaRecord],
    terminal_target_protein_support: dict[str, dict[str, str]],
    component_kmers: set[str],
    read_support,
    component_novel_pair_support,
    source_run_mate_source_kmers: dict[str, int],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    sides = ["left", "right"] if args.side == "both" else [args.side]
    source_reverse = reverse_complement(source_sequence)
    for target in terminal_targets:
        target_sequence = target.seq.upper()
        for orientation, query in [("+", source_sequence), ("-", source_reverse)]:
            for offset in all_occurrences(target_sequence, query):
                for side in sides:
                    tail = terminal_target_tail(
                        target_sequence,
                        offset,
                        len(source_sequence),
                        orientation,
                        side,
                    )
                    if not tail:
                        continue
                    rows.append(
                        terminal_target_tail_row(
                            record,
                            side,
                            source_sequence,
                            target,
                            terminal_target_protein_support_for_record(
                                terminal_target_protein_support,
                                target.name,
                                record,
                                args,
                            ),
                            orientation,
                            offset,
                            tail,
                            components,
                            component_kmers,
                            read_support,
                            component_novel_pair_support,
                            source_run_mate_source_kmers,
                            args,
                        )
                    )
    return rows


def all_occurrences(haystack: str, needle: str) -> list[int]:
    if not needle:
        return []
    offsets: list[int] = []
    start = 0
    while True:
        offset = haystack.find(needle, start)
        if offset < 0:
            return offsets
        offsets.append(offset)
        start = offset + 1


def terminal_target_tail(
    target_sequence: str,
    offset: int,
    source_bases: int,
    orientation: str,
    side: str,
) -> str:
    if orientation == "+":
        if side == "right":
            return target_sequence[offset + source_bases :]
        return target_sequence[:offset]
    if side == "right":
        return reverse_complement(target_sequence[:offset])
    return reverse_complement(target_sequence[offset + source_bases :])


def terminal_target_tail_row(
    record: FastaRecord,
    side: str,
    source_sequence: str,
    target: FastaRecord,
    target_protein_support: dict[str, str],
    target_orientation: str,
    target_offset: int,
    tail: str,
    components: list[FastaRecord],
    component_kmers: set[str],
    read_support,
    component_novel_pair_support,
    source_run_mate_source_kmers: dict[str, int],
    args: argparse.Namespace,
) -> dict[str, str]:
    target_metadata = fasta_header_metadata(target.header)
    extended = source_sequence + tail if side == "right" else tail + source_sequence
    kmers = sequence_kmers(extended, args.component_kmer_k)
    existing = len(kmers & component_kmers)
    novel_kmers = kmers - component_kmers
    novel = len(novel_kmers)
    novel_pair_support_counts = [
        component_novel_pair_support.get(kmer, 0) for kmer in novel_kmers
    ]
    novel_pair_supported = sum(
        count >= args.terminal_target_tail_component_novel_pair_support_threshold
        for count in novel_pair_support_counts
    )
    novel_pair_supported_fraction = novel_pair_supported / novel if novel else 0.0
    read_kmers = sequence_kmers(extended, args.read_kmer_support_k)
    read_supported = sum(1 for kmer in read_kmers if read_support.get(kmer, 0) > 0)
    read_support_fraction = read_supported / len(read_kmers) if read_kmers else 0.0
    context = terminal_target_tail_context(
        source_sequence,
        side,
        tail,
        args.read_kmer_support_k,
    )
    context_kmers = sequence_kmers(context, args.read_kmer_support_k)
    context_supported = sum(
        1 for kmer in context_kmers if read_support.get(kmer, 0) > 0
    )
    context_support_fraction = (
        context_supported / len(context_kmers) if context_kmers else 0.0
    )
    source_run_mate_source = source_run_mate_source_kmers.get(record.name, 0)
    chain_mate_source = source_run_mate_source
    protein_supported = parse_bool(target_protein_support.get("supported", "false"))
    protein_gate = "pass" if protein_supported else "missing"
    target_derived_from_reads = parse_bool(
        target_metadata.get("terminal_target_tail_from_reads", "false")
    )
    existing_sequence_match = sequence_match(extended, components, exclude=record.name)
    existing_record = ""
    existing_orientation = ""
    existing_offset = ""
    if existing_sequence_match is not None:
        existing_record, existing_orientation, existing_offset_int = existing_sequence_match
        existing_offset = str(existing_offset_int)
    source_existing_terminal_extension = existing_terminal_read_overlap_extension(
        record.name
    )
    unanchored_tail_cap = args.max_unanchored_terminal_target_tail_bases
    read_derived_stop_reason = target_metadata.get("read_derived_stop_reason", "")
    read_derived_min_kmer_count = parse_int(
        target_metadata.get("read_derived_min_kmer_count", "0")
    )
    min_novel_pair_support = (
        min(novel_pair_support_counts) if novel_pair_support_counts else 0
    )
    protein_linear_tail_relaxed_floor = (
        protein_source_matched_linear_tail_relaxed_floor_applies(
            {
                "terminal_target_protein_source_matched": target_protein_support.get(
                    "source_matched",
                    "false",
                ),
                "terminal_target_derived_from_reads": str(
                    target_derived_from_reads
                ).lower(),
                "terminal_target_derived_stop_reason": read_derived_stop_reason,
                "chain_mate_source_kmers": str(chain_mate_source),
                "terminal_target_tail_bases": str(len(tail)),
                "terminal_target_derived_min_kmer_count": str(
                    read_derived_min_kmer_count
                ),
                "min_component_novel_pair_support": str(min_novel_pair_support),
                "component_novel_pair_supported_fraction": format_float(
                    novel_pair_supported_fraction
                ),
                "terminal_target_context_read_support_fraction": format_float(
                    context_support_fraction
                ),
                "terminal_target_protein_full_status_records": target_protein_support.get(
                    "full_status_records",
                    "0",
                ),
                "terminal_target_protein_strong_unique_records": target_protein_support.get(
                    "strong_unique_records",
                    "0",
                ),
                "terminal_target_protein_max_query_cover_fraction": (
                    target_protein_support.get("max_query_cover_fraction", "0")
                ),
            },
            args,
        )
    )
    if target_derived_from_reads and chain_mate_source <= 0:
        if (
            args.max_linear_unanchored_terminal_target_tail_bases > 0
            and read_derived_stop_reason == "no_next_kmer"
            and read_derived_min_kmer_count
            >= args.min_linear_unanchored_terminal_target_tail_kmer_count
        ):
            unanchored_tail_cap = max(
                unanchored_tail_cap,
                args.max_linear_unanchored_terminal_target_tail_bases,
            )
        if protein_linear_tail_relaxed_floor:
            unanchored_tail_cap = max(
                unanchored_tail_cap,
                args.max_linear_unanchored_terminal_target_tail_bases,
            )
        if (
            args.max_cap_stopped_unanchored_terminal_target_tail_bases > 0
            and read_derived_stop_reason == "max_tail_bases"
            and read_derived_min_kmer_count
            >= args.min_cap_stopped_unanchored_terminal_target_tail_kmer_count
            and len(context_kmers)
            >= args.min_cap_stopped_unanchored_terminal_target_context_kmers
        ):
            unanchored_tail_cap = max(
                unanchored_tail_cap,
                args.max_cap_stopped_unanchored_terminal_target_tail_bases,
            )
        if (
            args.max_existing_extension_cap_stopped_unanchored_terminal_target_tail_bases
            > 0
            and source_existing_terminal_extension
            and read_derived_stop_reason == "max_tail_bases"
            and read_derived_min_kmer_count
            >= args.min_cap_stopped_unanchored_terminal_target_tail_kmer_count
            and len(context_kmers)
            >= args.min_cap_stopped_unanchored_terminal_target_context_kmers
        ):
            unanchored_tail_cap = max(
                unanchored_tail_cap,
                args.max_existing_extension_cap_stopped_unanchored_terminal_target_tail_bases,
            )
        if (
            args.max_existing_extension_branch_stopped_unanchored_terminal_target_tail_bases
            > 0
            and source_existing_terminal_extension
            and read_derived_stop_reason == "branch"
            and read_derived_min_kmer_count
            >= args.min_existing_extension_branch_stopped_unanchored_terminal_target_tail_kmer_count
            and len(context_kmers)
            >= args.min_existing_extension_branch_stopped_unanchored_terminal_target_context_kmers
        ):
            unanchored_tail_cap = max(
                unanchored_tail_cap,
                args.max_existing_extension_branch_stopped_unanchored_terminal_target_tail_bases,
            )

    ready = False
    reason = "unsupported_gate"
    if len(tail) > args.max_terminal_target_tail_bases:
        reason = "terminal_target_tail_too_long"
    elif len(tail) > args.max_extension_bases:
        reason = "long_extension"
    elif len(tail) < args.min_extension_bases:
        reason = "short_extension"
    elif novel <= 0:
        zero_novel_allowed = zero_novel_terminal_extension_allowed(
            len(source_sequence),
            chain_mate_source,
            read_support_fraction,
            args,
        )
        if args.zero_novel_reject_existing_sequence and existing_record:
            reason = "zero_novel_existing_sequence"
        elif zero_novel_allowed:
            ready = True
            reason = "zero_novel_terminal_target_tail_completion"
        else:
            reason = "no_component_novel_kmers"
    elif novel > args.max_selected_component_novel_kmers:
        reason = "component_novel_kmers_too_high"
    elif (
        novel_pair_supported
        < args.min_terminal_target_tail_component_novel_pair_supported_kmers
    ):
        reason = "terminal_target_tail_component_novel_pair_support"
    elif (
        novel_pair_supported_fraction
        < args.min_terminal_target_tail_component_novel_pair_supported_fraction
    ):
        reason = "terminal_target_tail_component_novel_pair_support_fraction"
    elif (
        context_support_fraction
        < args.min_terminal_target_tail_read_support_fraction
    ):
        reason = "terminal_target_tail_read_support"
    elif (
        target_derived_from_reads
        and unanchored_tail_cap > 0
        and chain_mate_source <= 0
        and len(tail) > unanchored_tail_cap
    ):
        reason = "unanchored_terminal_target_tail_too_long"
    elif (
        chain_mate_source
        < args.min_terminal_target_tail_chain_mate_source_kmers
    ):
        reason = "terminal_target_tail_chain_mate_source_anchor"
    elif args.require_terminal_target_protein_support and not protein_supported:
        reason = "terminal_target_protein_support"
    elif existing_record:
        reason = "existing_sequence"
    else:
        ready = True
        reason = (
            "protein_source_matched_linear_tail_relaxed_floor"
            if protein_linear_tail_relaxed_floor
            else "terminal_target_tail_completion"
        )

    return {
        "extension_id": "",
        "status": "terminal_target_tail_completion_candidate",
        "materialization_ready": str(ready).lower(),
        "selected": "false",
        "materialize_reason": reason,
        "label": args.label or "",
        "source_record": record.name,
        "source_metadata_terminal_target_records": ";".join(
            source_metadata_terminal_target_records(record)
        ),
        "terminal_side": side,
        "read_pair": "",
        "read_name": f"terminal_target:{target.name}",
        "read_orientation": target_orientation,
        "overlap_bases": str(len(source_sequence)),
        "extension_bases": str(len(tail)),
        "extended_bases": str(len(extended)),
        "component_kmer_k": str(args.component_kmer_k),
        "component_kmers": str(len(kmers)),
        "component_existing_kmers": str(existing),
        "component_novel_kmers": str(novel),
        "component_novel_pair_support_threshold": str(
            args.terminal_target_tail_component_novel_pair_support_threshold
        ),
        "component_novel_pair_guard_applies_to_all_novelty": str(
            args.component_novel_pair_guard_applies_to_all_novelty
        ).lower(),
        "component_novel_pair_guard_applied": str(novel > 0).lower(),
        "effective_min_component_novel_pair_supported_kmers": str(
            args.min_terminal_target_tail_component_novel_pair_supported_kmers
        ),
        "component_novel_pair_supported_kmers": str(novel_pair_supported),
        "component_novel_pair_supported_fraction": format_float(
            novel_pair_supported_fraction
        ),
        "effective_min_component_novel_pair_supported_fraction": format_float(
            args.min_terminal_target_tail_component_novel_pair_supported_fraction
        ),
        "component_novel_pair_support_count_backed": "false",
        "count_backed_min_component_novel_pair_supported_kmers": str(
            args.count_backed_min_selected_component_novel_pair_supported_kmers
        ),
        "count_backed_min_component_novel_pair_supported_fraction": format_float(
            args.count_backed_min_selected_component_novel_pair_supported_fraction
        ),
        "min_component_novel_pair_support": str(min_novel_pair_support),
        "terminal_context_read_support_k": str(args.read_kmer_support_k),
        "terminal_context_kmers": str(len(context_kmers)),
        "terminal_context_read_supported_kmers": str(context_supported),
        "terminal_context_read_support_fraction": format_float(
            context_support_fraction
        ),
        "terminal_context_read_support_bypass": "false",
        "terminal_target_record": target.name,
        "terminal_target_orientation": target_orientation,
        "terminal_target_offset": str(target_offset),
        "terminal_target_tail_bases": str(len(tail)),
        "terminal_target_context_kmers": str(len(context_kmers)),
        "terminal_target_context_read_supported_kmers": str(context_supported),
        "terminal_target_context_read_support_fraction": format_float(
            context_support_fraction
        ),
        "terminal_target_protein_supported": str(protein_supported).lower(),
        "terminal_target_protein_gate": protein_gate,
        "terminal_target_protein_records": target_protein_support.get("records", "0"),
        "terminal_target_protein_full_status_records": target_protein_support.get(
            "full_status_records", "0"
        ),
        "terminal_target_protein_strong_unique_records": target_protein_support.get(
            "strong_unique_records", "0"
        ),
        "terminal_target_protein_max_query_cover_fraction": target_protein_support.get(
            "max_query_cover_fraction", "0"
        ),
        "terminal_target_protein_source_matched": target_protein_support.get(
            "source_matched", "false"
        ),
        "terminal_target_protein_source_records": target_protein_support.get(
            "source_records", ""
        ),
        "terminal_target_derived_from_reads": str(target_derived_from_reads).lower(),
        "terminal_target_derived_tail_bases": target_metadata.get("tail_bases", "0"),
        "terminal_target_derived_stop_reason": target_metadata.get(
            "read_derived_stop_reason", ""
        ),
        "terminal_target_derived_min_kmer_count": target_metadata.get(
            "read_derived_min_kmer_count", "0"
        ),
        "mate_source_kmer_k": str(args.mate_source_kmer_k),
        "effective_min_mate_source_kmers": "0",
        "mate_source_kmers": "0",
        "source_run_mate_source_kmers": str(source_run_mate_source),
        "chain_mate_source_kmers": str(chain_mate_source),
        "source_existing_terminal_read_overlap_extension": str(
            source_existing_terminal_extension
        ).lower(),
        "effective_min_existing_extension_mate_source_kmers": str(
            args.min_existing_extension_mate_source_kmers
        ),
        "existing_extension_pair_supported_bypass": "false",
        "existing_sequence_record": existing_record,
        "existing_sequence_orientation": existing_orientation,
        "existing_sequence_offset": existing_offset,
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "read_kmers": str(len(read_kmers)),
        "read_supported_kmers": str(read_supported),
        "read_support_fraction": format_float(read_support_fraction),
        "materialized_record": "",
        "selection_reason": "",
        "extended_sequence": extended,
    }


def terminal_target_tail_context(
    source_sequence: str,
    side: str,
    tail: str,
    k: int,
) -> str:
    if k <= 0:
        return ""
    flank = max(0, k - 1)
    if side == "right":
        return source_sequence[-flank:] + tail
    return tail + source_sequence[:flank]


def extension_row(
    record: FastaRecord,
    side: str,
    read: tuple[str, str, str, str],
    source_sequence: str,
    components: list[FastaRecord],
    component_kmers: set[str],
    read_support,
    component_novel_pair_support,
    pair_by_id,
    source_run_mate_source_kmers: dict[str, int],
    args: argparse.Namespace,
) -> dict[str, str]:
    pair_id, read_name, orientation, read_sequence = read
    if side == "right":
        overlap = suffix_prefix_overlap(
            source_sequence,
            read_sequence,
            args.min_overlap_bases,
        )
        extended = source_sequence + read_sequence[overlap:] if overlap else ""
    else:
        overlap = suffix_prefix_overlap(
            read_sequence,
            source_sequence,
            args.min_overlap_bases,
        )
        extended = read_sequence + source_sequence[overlap:] if overlap else ""
    extension_bases = len(read_sequence) - overlap if overlap else 0

    row = {
        "extension_id": "",
        "status": "terminal_read_overlap_extension_candidate",
        "materialization_ready": "false",
        "selected": "false",
        "materialize_reason": "no_overlap",
        "label": args.label or "",
        "source_record": record.name,
        "source_metadata_terminal_target_records": ";".join(
            source_metadata_terminal_target_records(record)
        ),
        "terminal_side": side,
        "read_pair": pair_id,
        "read_name": read_name,
        "read_orientation": orientation,
        "overlap_bases": str(overlap),
        "extension_bases": str(extension_bases),
        "extended_bases": str(len(extended)),
        "component_kmer_k": str(args.component_kmer_k),
        "component_kmers": "0",
        "component_existing_kmers": "0",
        "component_novel_kmers": "0",
        "component_novel_pair_support_threshold": str(
            args.component_novel_pair_support_threshold
        ),
        "component_novel_pair_guard_applies_to_all_novelty": str(
            args.component_novel_pair_guard_applies_to_all_novelty
        ).lower(),
        "component_novel_pair_guard_applied": "false",
        "effective_min_component_novel_pair_supported_kmers": str(
            effective_min_pair_supported_kmers(args)
        ),
        "component_novel_pair_supported_kmers": "0",
        "component_novel_pair_supported_fraction": "0",
        "effective_min_component_novel_pair_supported_fraction": format_float(
            effective_min_pair_supported_fraction(args)
        ),
        "component_novel_pair_support_count_backed": "false",
        "count_backed_min_component_novel_pair_supported_kmers": str(
            args.count_backed_min_selected_component_novel_pair_supported_kmers
        ),
        "count_backed_min_component_novel_pair_supported_fraction": format_float(
            args.count_backed_min_selected_component_novel_pair_supported_fraction
        ),
        "min_component_novel_pair_support": "0",
        "terminal_context_read_support_k": str(args.read_kmer_support_k),
        "terminal_context_kmers": "0",
        "terminal_context_read_supported_kmers": "0",
        "terminal_context_read_support_fraction": "0",
        "terminal_context_read_support_bypass": "false",
        "terminal_target_record": "",
        "terminal_target_orientation": "",
        "terminal_target_offset": "",
        "terminal_target_tail_bases": "0",
        "terminal_target_context_kmers": "0",
        "terminal_target_context_read_supported_kmers": "0",
        "terminal_target_context_read_support_fraction": "0",
        "terminal_target_protein_supported": "false",
        "terminal_target_protein_gate": "",
        "terminal_target_protein_records": "0",
        "terminal_target_protein_full_status_records": "0",
        "terminal_target_protein_strong_unique_records": "0",
        "terminal_target_protein_max_query_cover_fraction": "0",
        "terminal_target_protein_source_matched": "false",
        "terminal_target_protein_source_records": "",
        "terminal_target_derived_from_reads": "false",
        "terminal_target_derived_tail_bases": "0",
        "terminal_target_derived_stop_reason": "",
        "terminal_target_derived_min_kmer_count": "0",
        "mate_source_kmer_k": str(args.mate_source_kmer_k),
        "effective_min_mate_source_kmers": str(effective_min_mate_source_kmers(args)),
        "mate_source_kmers": "0",
        "source_run_mate_source_kmers": str(
            source_run_mate_source_kmers.get(record.name, 0)
        ),
        "chain_mate_source_kmers": str(source_run_mate_source_kmers.get(record.name, 0)),
        "source_existing_terminal_read_overlap_extension": str(
            existing_terminal_read_overlap_extension(record.name)
        ).lower(),
        "effective_min_existing_extension_mate_source_kmers": str(
            args.min_existing_extension_mate_source_kmers
        ),
        "existing_extension_pair_supported_bypass": "false",
        "existing_sequence_record": "",
        "existing_sequence_orientation": "",
        "existing_sequence_offset": "",
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "read_kmers": "0",
        "read_supported_kmers": "0",
        "read_support_fraction": "0",
        "materialized_record": "",
        "selection_reason": "",
        "extended_sequence": extended,
    }
    if not overlap:
        return row

    kmers = sequence_kmers(extended, args.component_kmer_k)
    existing = len(kmers & component_kmers)
    novel_kmers = kmers - component_kmers
    novel = len(novel_kmers)
    novel_pair_support_counts = [
        component_novel_pair_support.get(kmer, 0) for kmer in novel_kmers
    ]
    novel_pair_supported = sum(
        count >= args.component_novel_pair_support_threshold
        for count in novel_pair_support_counts
    )
    novel_pair_supported_fraction = novel_pair_supported / novel if novel else 0.0
    pair_guard_applied = component_novel_pair_guard_applies(novel, args)
    effective_min_kmers = effective_min_pair_supported_kmers(args)
    min_novel_pair_support = min(novel_pair_support_counts) if novel_pair_support_counts else 0
    mate_source_kmers = count_mate_source_kmers(
        pair_by_id.get(pair_id),
        read_name,
        source_sequence,
        args.mate_source_kmer_k,
    )
    source_run_mate_source = source_run_mate_source_kmers.get(record.name, 0)
    chain_mate_source = max(source_run_mate_source, mate_source_kmers)
    effective_min_fraction = effective_min_pair_supported_fraction(
        args,
        overlap=overlap,
        chain_mate_source=chain_mate_source,
        source_run_mate_source=source_run_mate_source,
    )
    count_backed_support = count_backed_pair_support_allowed(
        overlap,
        novel,
        novel_pair_supported,
        novel_pair_supported_fraction,
        args,
    )
    effective_min_mate_source = effective_min_mate_source_kmers(args)
    read_kmers = sequence_kmers(extended, args.read_kmer_support_k)
    supported = sum(1 for kmer in read_kmers if read_support.get(kmer, 0) > 0)
    support_fraction = supported / len(read_kmers) if read_kmers else 0.0
    terminal_context = terminal_extension_context(
        source_sequence,
        side,
        read_sequence,
        overlap,
        args.read_kmer_support_k,
    )
    terminal_context_kmers = sequence_kmers(terminal_context, args.read_kmer_support_k)
    terminal_context_supported = sum(
        1 for kmer in terminal_context_kmers if read_support.get(kmer, 0) > 0
    )
    terminal_context_support_fraction = (
        terminal_context_supported / len(terminal_context_kmers)
        if terminal_context_kmers
        else 1.0
    )
    terminal_context_bypass = (
        count_backed_support
        and args.allow_count_backed_terminal_context_read_support
        and terminal_context_support_fraction
        >= args.min_terminal_context_read_kmer_support_fraction
        and mate_source_kmers
        >= args.min_count_backed_terminal_context_mate_source_kmers
    )
    existing_extension_pair_bypass = (
        existing_extension_pair_supported_bypass_allowed(
            record.name,
            overlap,
            novel,
            novel_pair_supported,
            novel_pair_supported_fraction,
            args,
        )
    )
    existing_sequence_match = sequence_match(extended, components, exclude=record.name)
    existing_record = ""
    existing_orientation = ""
    existing_offset = ""
    if existing_sequence_match is not None:
        existing_record, existing_orientation, existing_offset_int = existing_sequence_match
        existing_offset = str(existing_offset_int)
    row.update(
        {
            "component_kmers": str(len(kmers)),
            "component_existing_kmers": str(existing),
            "component_novel_kmers": str(novel),
            "component_novel_pair_guard_applied": str(pair_guard_applied).lower(),
            "effective_min_component_novel_pair_supported_kmers": str(
                effective_min_kmers
            ),
            "component_novel_pair_supported_kmers": str(novel_pair_supported),
            "component_novel_pair_supported_fraction": format_float(
                novel_pair_supported_fraction
            ),
            "effective_min_component_novel_pair_supported_fraction": format_float(
                effective_min_fraction
            ),
            "component_novel_pair_support_count_backed": str(
                count_backed_support
            ).lower(),
            "count_backed_min_component_novel_pair_supported_kmers": str(
                args.count_backed_min_selected_component_novel_pair_supported_kmers
            ),
            "count_backed_min_component_novel_pair_supported_fraction": format_float(
                args.count_backed_min_selected_component_novel_pair_supported_fraction
            ),
            "min_component_novel_pair_support": str(min_novel_pair_support),
            "terminal_context_read_support_k": str(args.read_kmer_support_k),
            "terminal_context_kmers": str(len(terminal_context_kmers)),
            "terminal_context_read_supported_kmers": str(terminal_context_supported),
            "terminal_context_read_support_fraction": format_float(
                terminal_context_support_fraction
            ),
            "terminal_context_read_support_bypass": str(
                terminal_context_bypass
            ).lower(),
            "effective_min_mate_source_kmers": str(effective_min_mate_source),
            "mate_source_kmers": str(mate_source_kmers),
            "source_run_mate_source_kmers": str(source_run_mate_source),
            "chain_mate_source_kmers": str(chain_mate_source),
            "source_existing_terminal_read_overlap_extension": str(
                existing_terminal_read_overlap_extension(record.name)
            ).lower(),
            "effective_min_existing_extension_mate_source_kmers": str(
                args.min_existing_extension_mate_source_kmers
            ),
            "existing_extension_pair_supported_bypass": str(
                existing_extension_pair_bypass
            ).lower(),
            "existing_sequence_record": existing_record,
            "existing_sequence_orientation": existing_orientation,
            "existing_sequence_offset": existing_offset,
            "read_kmers": str(len(read_kmers)),
            "read_supported_kmers": str(supported),
            "read_support_fraction": format_float(support_fraction),
        }
    )
    ready = False
    reason = "unsupported_gate"
    if extension_bases < args.min_extension_bases:
        reason = "short_extension"
    elif extension_bases > args.max_extension_bases:
        reason = "long_extension"
    elif novel <= 0:
        zero_novel_allowed = zero_novel_terminal_extension_allowed(
            overlap,
            mate_source_kmers,
            support_fraction,
            args,
        )
        promoted_probe_kmer_redundant_allowed = (
            promoted_probe_kmer_redundant_read_overlap_allowed(
                record.name,
                existing_record,
                overlap,
                mate_source_kmers,
                support_fraction,
                args,
            )
        )
        if promoted_probe_kmer_redundant_allowed:
            ready = True
            if args.confirm_promoted_probe_kmer_redundant_read_overlap_extensions:
                reason = "promoted_probe_kmer_redundant_read_overlap_confirmation"
            else:
                reason = "promoted_probe_kmer_redundant_read_overlap_extension"
        elif args.zero_novel_reject_existing_sequence and existing_record:
            if args.allow_existing_sequence_source_absorption and zero_novel_allowed:
                ready = True
                reason = "existing_sequence_source_absorption"
            else:
                reason = "zero_novel_existing_sequence"
        elif zero_novel_terminal_extension_allowed(
            overlap,
            mate_source_kmers,
            support_fraction,
            args,
        ):
            ready = True
            reason = "zero_novel_terminal_extension"
        else:
            reason = "no_component_novel_kmers"
    elif novel > args.max_selected_component_novel_kmers:
        reason = "component_novel_kmers_too_high"
    elif (
        effective_min_kmers
        and pair_guard_applied
        and novel_pair_supported < effective_min_kmers
        and not count_backed_support
    ):
        reason = "component_novel_pair_support"
    elif (
        effective_min_fraction
        and pair_guard_applied
        and novel_pair_supported_fraction < effective_min_fraction
        and not count_backed_support
    ):
        reason = "component_novel_pair_support_fraction"
    elif effective_min_mate_source and mate_source_kmers < effective_min_mate_source:
        reason = "mate_source_anchor"
    elif (
        support_fraction < args.min_read_kmer_support_fraction
        and not terminal_context_bypass
    ):
        reason = "read_support_fraction"
    elif (
        args.min_chained_extension_mate_source_kmers
        and record.name in source_run_mate_source_kmers
        and chain_mate_source < args.min_chained_extension_mate_source_kmers
    ):
        reason = "chained_extension_mate_source_anchor"
    elif (
        args.min_existing_extension_mate_source_kmers
        and existing_terminal_read_overlap_extension(record.name)
        and mate_source_kmers < args.min_existing_extension_mate_source_kmers
        and not existing_extension_pair_bypass
    ):
        reason = "existing_extension_mate_source_anchor"
    elif existing_record:
        reason = "existing_sequence"
    else:
        ready = True
        reason = "read_overlap_terminal_extension"
    row["materialization_ready"] = str(ready).lower()
    row["materialize_reason"] = reason
    return row


def component_novel_pair_guard_applies(novel: int, args: argparse.Namespace) -> bool:
    if novel <= 0:
        return False
    if args.component_novel_pair_guard_applies_to_all_novelty:
        return True
    return novel > args.max_single_pair_component_novel_kmers


def count_mate_source_kmers(pair, read_name: str, source_sequence: str, k: int) -> int:
    if pair is None:
        return 0
    if pair.left.name == read_name:
        mate_sequence = pair.right.seq
    elif pair.right.name == read_name:
        mate_sequence = pair.left.seq
    else:
        return 0
    source_kmers = sequence_kmers(source_sequence, k)
    mate_kmers = sequence_kmers(mate_sequence, k) | sequence_kmers(
        reverse_complement(mate_sequence),
        k,
    )
    return len(source_kmers & mate_kmers)


def existing_terminal_read_overlap_extension(record_name: str) -> bool:
    return record_name.startswith(
        "terminal_read_overlap_extension_"
    ) or record_name.startswith("terminal_overlap_stitch_")


def existing_extension_pair_supported_bypass_allowed(
    record_name: str,
    overlap: int,
    novel: int,
    novel_pair_supported: int,
    novel_pair_supported_fraction: float,
    args: argparse.Namespace,
) -> bool:
    if not args.allow_existing_extension_pair_supported_bypass:
        return False
    if not existing_terminal_read_overlap_extension(record_name):
        return False
    if overlap < args.min_existing_extension_pair_bypass_overlap_bases:
        return False
    if novel <= 0:
        return False
    if (
        novel_pair_supported
        < args.min_existing_extension_pair_bypass_component_novel_pair_supported_kmers
    ):
        return False
    return (
        novel_pair_supported_fraction
        >= args.min_existing_extension_pair_bypass_component_novel_pair_supported_fraction
    )


def count_backed_pair_support_allowed(
    overlap: int,
    novel: int,
    novel_pair_supported: int,
    novel_pair_supported_fraction: float,
    args: argparse.Namespace,
) -> bool:
    if not args.count_backed_pair_support_max_overlap_bases:
        return False
    if overlap > args.count_backed_pair_support_max_overlap_bases:
        return False
    if novel <= 0:
        return False
    if (
        novel_pair_supported
        < args.count_backed_min_selected_component_novel_pair_supported_kmers
    ):
        return False
    return (
        novel_pair_supported_fraction
        >= args.count_backed_min_selected_component_novel_pair_supported_fraction
    )


def terminal_extension_context(
    source_sequence: str,
    side: str,
    read_sequence: str,
    overlap: int,
    k: int,
) -> str:
    if k <= 0:
        return ""
    flank = max(0, k - 1)
    if side == "left":
        extension = read_sequence[: len(read_sequence) - overlap]
        return extension + source_sequence[:flank]
    extension = read_sequence[overlap:]
    return source_sequence[-flank:] + extension


def zero_novel_terminal_extension_allowed(
    overlap: int,
    mate_source_kmers: int,
    support_fraction: float,
    args: argparse.Namespace,
) -> bool:
    if not args.allow_zero_novel_terminal_extensions:
        return False
    return zero_novel_extension_evidence_allowed(
        overlap,
        mate_source_kmers,
        support_fraction,
        args,
    )


def zero_novel_extension_evidence_allowed(
    overlap: int,
    mate_source_kmers: int,
    support_fraction: float,
    args: argparse.Namespace,
) -> bool:
    min_overlap = args.min_zero_novel_extension_overlap_bases or args.min_overlap_bases
    if overlap < min_overlap:
        return False
    if mate_source_kmers < args.min_zero_novel_extension_mate_source_kmers:
        return False
    return support_fraction >= args.min_zero_novel_extension_read_kmer_support_fraction


def promoted_probe_kmer_redundant_read_overlap_allowed(
    source_record: str,
    existing_record: str,
    overlap: int,
    mate_source_kmers: int,
    support_fraction: float,
    args: argparse.Namespace,
) -> bool:
    if not args.allow_promoted_probe_kmer_redundant_read_overlap_extensions:
        return False
    if existing_record:
        return False
    promoted_sources = set(
        getattr(
            args,
            "rejected_protein_supported_metadata_probe_promoted_source_records",
            [],
        )
    )
    if source_record not in promoted_sources:
        return False
    return zero_novel_extension_evidence_allowed(
        overlap,
        mate_source_kmers,
        support_fraction,
        args,
    )


def effective_min_pair_supported_kmers(args: argparse.Namespace) -> int:
    value = args.min_selected_component_novel_pair_supported_kmers
    if (
        args.low_overlap_pair_support_max_overlap_bases
        and args.min_overlap_bases <= args.low_overlap_pair_support_max_overlap_bases
    ):
        value = max(
            value,
            args.low_overlap_min_selected_component_novel_pair_supported_kmers,
        )
    if (
        args.ultra_low_overlap_pair_support_max_overlap_bases
        and args.min_overlap_bases <= args.ultra_low_overlap_pair_support_max_overlap_bases
    ):
        value = max(
            value,
            args.ultra_low_overlap_min_selected_component_novel_pair_supported_kmers,
        )
    return value


def effective_min_pair_supported_fraction(
    args: argparse.Namespace,
    *,
    overlap: int | None = None,
    chain_mate_source: int | None = None,
    source_run_mate_source: int | None = None,
) -> float:
    value = args.min_selected_component_novel_pair_supported_fraction
    if (
        args.low_overlap_pair_support_max_overlap_bases
        and args.min_overlap_bases <= args.low_overlap_pair_support_max_overlap_bases
    ):
        value = max(
            value,
            args.low_overlap_min_selected_component_novel_pair_supported_fraction,
        )
    if (
        args.ultra_low_overlap_pair_support_max_overlap_bases
        and args.min_overlap_bases <= args.ultra_low_overlap_pair_support_max_overlap_bases
    ):
        value = max(
            value,
            args.ultra_low_overlap_min_selected_component_novel_pair_supported_fraction,
        )
    if chain_mate_source == 0:
        value = max(
            value,
            args.unanchored_min_selected_component_novel_pair_supported_fraction,
        )
    if (
        overlap is not None
        and source_run_mate_source == 0
        and args.short_overlap_non_run_source_max_overlap_bases
        and overlap <= args.short_overlap_non_run_source_max_overlap_bases
    ):
        value = max(
            value,
            args.short_overlap_non_run_source_min_selected_component_novel_pair_supported_fraction,
        )
    return value


def effective_min_mate_source_kmers(args: argparse.Namespace) -> int:
    value = args.min_selected_mate_source_kmers
    if (
        args.low_overlap_pair_support_max_overlap_bases
        and args.min_overlap_bases <= args.low_overlap_pair_support_max_overlap_bases
    ):
        value = max(value, args.low_overlap_min_selected_mate_source_kmers)
    if (
        args.ultra_low_overlap_pair_support_max_overlap_bases
        and args.min_overlap_bases <= args.ultra_low_overlap_pair_support_max_overlap_bases
    ):
        value = max(value, args.ultra_low_overlap_min_selected_mate_source_kmers)
    return value


def selected_rows(rows: list[dict[str, str]], components: list[FastaRecord]) -> list[dict[str, str]]:
    selected: list[dict[str, str]] = []
    used_sources: set[str] = set()
    used_reads: set[str] = set()
    used_sequences: set[str] = set()
    selected_records: list[FastaRecord] = []
    for row in sorted(
        [row for row in rows if row.get("materialization_ready") == "true"],
        key=extension_sort_key,
    ):
        source = row["source_record"]
        read_name = row["read_name"]
        sequence = row["extended_sequence"]
        sequence_key = canonical_sequence(sequence)
        if source in used_sources:
            row["materialize_reason"] = "duplicate_source_record"
            continue
        if read_name in used_reads:
            row["materialize_reason"] = "duplicate_read"
            continue
        if sequence_key in used_sequences:
            row["materialize_reason"] = "duplicate_extended_sequence"
            continue
        if sequence_present(sequence, selected_records):
            row["materialize_reason"] = "contained_in_selected_extension"
            continue
        selected.append(row)
        used_sources.add(source)
        used_reads.add(read_name)
        used_sequences.add(sequence_key)
        selected_records.append(
            FastaRecord(header=row.get("extension_id", "selected_extension"), seq=sequence)
        )
    return selected


def source_records_to_drop(
    selected: list[dict[str, str]], args: argparse.Namespace
) -> set[str]:
    if not args.drop_source_records:
        return set()
    return {
        row["source_record"]
        for row in selected
        if not promoted_probe_kmer_redundant_read_overlap_confirmation(row)
        and not preserve_selected_source_record(row, args)
    }


def preserve_selected_source_record(
    row: dict[str, str], args: argparse.Namespace
) -> bool:
    if row.get("source_record", "") in set(args.preserve_source_record or []):
        return True
    max_overlap = args.preserve_short_overlap_source_records_max_overlap_bases
    return bool(max_overlap and parse_int(row.get("overlap_bases", "0")) <= max_overlap)


def extension_sort_key(row: dict[str, str]) -> tuple[int, int, int, str, str, str]:
    return (
        -parse_int(row.get("extension_bases", "0")),
        -parse_int(row.get("overlap_bases", "0")),
        -parse_int(row.get("component_novel_kmers", "0")),
        row.get("source_record", ""),
        row.get("terminal_side", ""),
        row.get("read_name", ""),
    )


def materialized_records(rows: list[dict[str, str]]) -> list[FastaRecord]:
    return [
        FastaRecord(
            header=materialized_record_header(row),
            seq=row["extended_sequence"],
        )
        for row in rows
        if not nonmaterializing_selection(row)
    ]


def materialized_record_header(row: dict[str, str]) -> str:
    source_targets = row.get("source_metadata_terminal_target_records", "")
    source_target_part = f" transcripts={source_targets}" if source_targets else ""
    return (
        f"{row['materialized_record']}"
        f" source={row['source_record']}"
        f"{source_target_part}"
        f" side={row['terminal_side']}"
        f" read={row['read_name']}"
        f" read_orientation={row['read_orientation']}"
        f" overlap_bases={row['overlap_bases']}"
        f" extension_bases={row['extension_bases']}"
        f" len={len(row['extended_sequence'])}"
        f" materialized_terminal_read_overlap_extension=true"
    )


def existing_sequence_source_absorption(row: dict[str, str]) -> bool:
    return row.get("materialize_reason") == "existing_sequence_source_absorption"


def promoted_probe_kmer_redundant_read_overlap_confirmation(
    row: dict[str, str],
) -> bool:
    return (
        row.get("materialize_reason")
        == "promoted_probe_kmer_redundant_read_overlap_confirmation"
    )


def nonmaterializing_selection(row: dict[str, str]) -> bool:
    return existing_sequence_source_absorption(
        row
    ) or promoted_probe_kmer_redundant_read_overlap_confirmation(row)


def terminal_target_tail_completion_selection(row: dict[str, str]) -> bool:
    return row.get("materialize_reason") in {
        "protein_source_matched_linear_tail_relaxed_floor",
        "terminal_target_tail_completion",
        "zero_novel_terminal_target_tail_completion",
    }


def cap_stopped_unanchored_tail_override_applies(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    ordinary_cap = args.max_unanchored_terminal_target_tail_bases
    return (
        args.max_cap_stopped_unanchored_terminal_target_tail_bases > 0
        and row.get("terminal_target_derived_stop_reason") == "max_tail_bases"
        and parse_int(row.get("chain_mate_source_kmers", "0")) <= 0
        and parse_int(row.get("terminal_target_derived_min_kmer_count", "0"))
        >= args.min_cap_stopped_unanchored_terminal_target_tail_kmer_count
        and parse_int(row.get("terminal_target_context_kmers", "0"))
        >= args.min_cap_stopped_unanchored_terminal_target_context_kmers
        and parse_int(row.get("terminal_target_tail_bases", "0"))
        <= args.max_cap_stopped_unanchored_terminal_target_tail_bases
        and (
            ordinary_cap <= 0
            or parse_int(row.get("terminal_target_tail_bases", "0")) > ordinary_cap
        )
    )


def linear_unanchored_tail_override_candidate(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    ordinary_cap = args.max_unanchored_terminal_target_tail_bases
    return (
        args.max_linear_unanchored_terminal_target_tail_bases > 0
        and row.get("terminal_target_derived_from_reads") == "true"
        and row.get("terminal_target_derived_stop_reason") == "no_next_kmer"
        and parse_int(row.get("chain_mate_source_kmers", "0")) <= 0
        and parse_int(row.get("terminal_target_tail_bases", "0"))
        <= args.max_linear_unanchored_terminal_target_tail_bases
        and (
            ordinary_cap <= 0
            or parse_int(row.get("terminal_target_tail_bases", "0")) > ordinary_cap
        )
    )


def linear_unanchored_tail_override_applies(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        linear_unanchored_tail_override_candidate(row, args)
        and parse_int(row.get("terminal_target_derived_min_kmer_count", "0"))
        >= args.min_linear_unanchored_terminal_target_tail_kmer_count
    )


def protein_source_matched_linear_tail_relaxed_floor_applies(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        args.allow_protein_source_matched_linear_tail_relaxed_floor
        and row.get("terminal_target_protein_source_matched") == "true"
        and linear_unanchored_tail_override_candidate(row, args)
        and parse_int(row.get("terminal_target_derived_min_kmer_count", "0"))
        < args.min_linear_unanchored_terminal_target_tail_kmer_count
        and not protein_linear_tail_relaxed_floor_blockers(row, args)
    )


def protein_source_matched_linear_tail_worklist_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    grouped: dict[tuple[str, ...], list[dict[str, str]]] = defaultdict(list)
    for row in protein_source_matched_linear_tail_worklist_raw_rows(rows, args):
        grouped[protein_source_matched_linear_tail_worklist_key(row)].append(row)

    out: list[dict[str, str]] = []
    for index, group in enumerate(grouped.values(), start=1):
        merged = dict(group[0])
        merged["worklist_candidate_id"] = f"protein_linear_tail_candidate_{index}"
        merged["worklist_occurrences"] = str(len(group))
        merged["worklist_pass_indices"] = ";".join(
            str(value)
            for value in sorted(
                {
                    parse_int(row.get("pass_index", "0"))
                    for row in group
                    if row.get("pass_index", "")
                }
            )
        )
        merged["worklist_pass_min_overlap_bases"] = ";".join(
            str(value)
            for value in sorted(
                {
                    parse_int(row.get("pass_min_overlap_bases", "0"))
                    for row in group
                    if row.get("pass_min_overlap_bases", "")
                }
            )
        )
        out.append(merged)
    return out


def protein_source_matched_linear_tail_worklist_raw_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for row in rows:
        if row.get("terminal_target_protein_source_matched") != "true":
            continue
        if not linear_unanchored_tail_override_candidate(row, args):
            continue
        if row.get("selected") == "true":
            continue
        copy = dict(row)
        low_count = (
            parse_int(row.get("terminal_target_derived_min_kmer_count", "0"))
            < args.min_linear_unanchored_terminal_target_tail_kmer_count
        )
        copy["worklist_reason"] = (
            "linear_tail_low_count_floor" if low_count else "linear_tail_rejected"
        )
        copy["min_linear_unanchored_terminal_target_tail_kmer_count"] = str(
            args.min_linear_unanchored_terminal_target_tail_kmer_count
        )
        copy["min_component_novel_pair_support"] = row.get(
            "min_component_novel_pair_support",
            "0",
        )
        copy["min_protein_source_matched_linear_tail_novel_pair_support"] = str(
            args.min_protein_source_matched_linear_tail_novel_pair_support
        )
        current_blockers = protein_linear_tail_current_floor_blockers(row, args)
        relaxed_blockers = protein_linear_tail_relaxed_floor_blockers(row, args)
        relaxation_ready = not relaxed_blockers
        copy["protein_linear_tail_current_floor_blockers"] = ";".join(current_blockers)
        copy["protein_linear_tail_relaxed_floor_blockers"] = ";".join(relaxed_blockers)
        copy["protein_linear_tail_relaxation_ready"] = str(relaxation_ready).lower()
        copy["protein_linear_tail_review_status"] = (
            "relaxation_ready" if relaxation_ready else "blocked"
        )
        out.append(copy)
    return out


def protein_source_matched_linear_tail_worklist_key(row: dict[str, str]) -> tuple[str, ...]:
    return (
        row.get("source_record", ""),
        row.get("terminal_side", ""),
        row.get("terminal_target_record", ""),
        row.get("terminal_target_tail_bases", ""),
        row.get("terminal_target_derived_stop_reason", ""),
        row.get("terminal_target_derived_min_kmer_count", ""),
        canonical_sequence(row.get("extended_sequence", "")),
    )


def protein_linear_tail_current_floor_blockers(
    row: dict[str, str],
    args: argparse.Namespace,
) -> list[str]:
    blockers = []
    if (
        parse_int(row.get("terminal_target_derived_min_kmer_count", "0"))
        < args.min_linear_unanchored_terminal_target_tail_kmer_count
    ):
        blockers.append("tail_kmer_count_below_current_floor")
    blockers.extend(protein_linear_tail_relaxed_floor_blockers(row, args))
    return blockers


def protein_linear_tail_relaxed_floor_blockers(
    row: dict[str, str],
    args: argparse.Namespace,
) -> list[str]:
    blockers = []
    if (
        parse_int(row.get("min_component_novel_pair_support", "0"))
        < args.min_protein_source_matched_linear_tail_novel_pair_support
    ):
        blockers.append("novel_kmer_pair_support_below_relaxed_floor")
    if (
        parse_float(row.get("component_novel_pair_supported_fraction", "0"))
        < args.min_terminal_target_tail_component_novel_pair_supported_fraction
    ):
        blockers.append("component_novel_pair_fraction_below_floor")
    if (
        parse_float(row.get("terminal_target_context_read_support_fraction", "0"))
        < args.min_terminal_target_tail_read_support_fraction
    ):
        blockers.append("terminal_context_read_support_below_floor")
    if (
        args.require_terminal_target_protein_full_status
        and parse_int(row.get("terminal_target_protein_full_status_records", "0")) <= 0
    ):
        blockers.append("protein_full_status_missing")
    if (
        args.require_terminal_target_protein_strong_unique
        and parse_int(row.get("terminal_target_protein_strong_unique_records", "0")) <= 0
    ):
        blockers.append("protein_strong_unique_missing")
    if (
        parse_float(row.get("terminal_target_protein_max_query_cover_fraction", "0"))
        < args.min_terminal_target_protein_top_query_cover_fraction
    ):
        blockers.append("protein_query_cover_below_floor")
    return blockers


def existing_extension_cap_stopped_unanchored_tail_override_applies(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    ordinary_cap = args.max_unanchored_terminal_target_tail_bases
    return (
        args.max_existing_extension_cap_stopped_unanchored_terminal_target_tail_bases
        > 0
        and row.get("source_existing_terminal_read_overlap_extension") == "true"
        and row.get("terminal_target_derived_stop_reason") == "max_tail_bases"
        and parse_int(row.get("chain_mate_source_kmers", "0")) <= 0
        and parse_int(row.get("terminal_target_derived_min_kmer_count", "0"))
        >= args.min_cap_stopped_unanchored_terminal_target_tail_kmer_count
        and parse_int(row.get("terminal_target_context_kmers", "0"))
        >= args.min_cap_stopped_unanchored_terminal_target_context_kmers
        and parse_int(row.get("terminal_target_tail_bases", "0"))
        <= (
            args.max_existing_extension_cap_stopped_unanchored_terminal_target_tail_bases
        )
        and (
            ordinary_cap <= 0
            or parse_int(row.get("terminal_target_tail_bases", "0")) > ordinary_cap
        )
    )


def existing_extension_branch_stopped_unanchored_tail_override_applies(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    ordinary_cap = args.max_unanchored_terminal_target_tail_bases
    return (
        args.max_existing_extension_branch_stopped_unanchored_terminal_target_tail_bases
        > 0
        and row.get("source_existing_terminal_read_overlap_extension") == "true"
        and row.get("terminal_target_derived_stop_reason") == "branch"
        and parse_int(row.get("chain_mate_source_kmers", "0")) <= 0
        and parse_int(row.get("terminal_target_derived_min_kmer_count", "0"))
        >= args.min_existing_extension_branch_stopped_unanchored_terminal_target_tail_kmer_count
        and parse_int(row.get("terminal_target_context_kmers", "0"))
        >= args.min_existing_extension_branch_stopped_unanchored_terminal_target_context_kmers
        and parse_int(row.get("terminal_target_tail_bases", "0"))
        <= (
            args.max_existing_extension_branch_stopped_unanchored_terminal_target_tail_bases
        )
        and (
            ordinary_cap <= 0
            or parse_int(row.get("terminal_target_tail_bases", "0")) > ordinary_cap
        )
    )


def next_materialized_name(used: set[str], start_index: int) -> str:
    index = start_index
    while True:
        name = f"terminal_read_overlap_extension_{index}"
        if name not in used:
            return name
        index += 1


def summary_row(
    components: list[FastaRecord],
    rows: list[dict[str, str]],
    selected: list[dict[str, str]],
    replay_records: list[FastaRecord],
    pass_bases: list[int],
    terminal_target_protein_support: dict[str, dict[str, str]],
    protein_metadata_source_audit_rows: list[dict[str, str]],
    promoted_probe_selection_summary_rows: list[dict[str, str]],
    promoted_probe_gate_diagnostic_rows: list[dict[str, str]],
    promoted_probe_confirmation_summary_rows: list[dict[str, str]],
    promoted_probe_stitch_rows: list[dict[str, str]],
    derived_target_audit_rows: list[dict[str, str]],
    derived_target_audit_summary_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    selected_sources = {row["source_record"] for row in selected}
    drops = source_records_to_drop(selected, args)
    preserved_sources = selected_sources - drops if args.drop_source_records else set()
    selected_absorptions = [row for row in selected if existing_sequence_source_absorption(row)]
    terminal_target_rows = [
        row for row in rows if row.get("status") == "terminal_target_tail_completion_candidate"
    ]
    selected_terminal_target_rows = [
        row
        for row in selected
        if terminal_target_tail_completion_selection(row)
    ]
    derived_terminal_target_rows = [
        row
        for row in rows
        if row.get("terminal_target_derived_from_reads") == "true"
    ]
    selected_derived_terminal_target_rows = [
        row
        for row in selected_terminal_target_rows
        if row.get("terminal_target_derived_from_reads") == "true"
    ]
    selected_cap_stopped_unanchored_terminal_target_rows = [
        row
        for row in selected_derived_terminal_target_rows
        if cap_stopped_unanchored_tail_override_applies(row, args)
    ]
    linear_unanchored_terminal_target_rows = [
        row
        for row in derived_terminal_target_rows
        if linear_unanchored_tail_override_candidate(row, args)
    ]
    selected_linear_unanchored_terminal_target_rows = [
        row
        for row in selected_derived_terminal_target_rows
        if linear_unanchored_tail_override_applies(row, args)
    ]
    selected_protein_source_matched_linear_tail_relaxed_rows = [
        row
        for row in selected_derived_terminal_target_rows
        if row.get("materialize_reason")
        == "protein_source_matched_linear_tail_relaxed_floor"
    ]
    rejected_linear_unanchored_terminal_target_rows = [
        row
        for row in linear_unanchored_terminal_target_rows
        if row.get("selected") != "true"
    ]
    rejected_linear_unanchored_terminal_target_low_count_rows = [
        row
        for row in rejected_linear_unanchored_terminal_target_rows
        if parse_int(row.get("terminal_target_derived_min_kmer_count", "0"))
        < args.min_linear_unanchored_terminal_target_tail_kmer_count
    ]
    protein_source_matched_linear_unanchored_terminal_target_rows = [
        row
        for row in linear_unanchored_terminal_target_rows
        if row.get("terminal_target_protein_source_matched") == "true"
    ]
    rejected_protein_source_matched_linear_unanchored_terminal_target_rows = [
        row
        for row in protein_source_matched_linear_unanchored_terminal_target_rows
        if row.get("selected") != "true"
    ]
    rejected_protein_source_matched_linear_unanchored_terminal_target_low_count_rows = [
        row
        for row in rejected_protein_source_matched_linear_unanchored_terminal_target_rows
        if parse_int(row.get("terminal_target_derived_min_kmer_count", "0"))
        < args.min_linear_unanchored_terminal_target_tail_kmer_count
    ]
    protein_source_matched_linear_tail_worklist = (
        protein_source_matched_linear_tail_worklist_rows(rows, args)
    )
    protein_source_matched_linear_tail_worklist_raw = (
        protein_source_matched_linear_tail_worklist_raw_rows(rows, args)
    )
    protein_source_matched_linear_tail_relaxation_ready_rows = [
        row
        for row in protein_source_matched_linear_tail_worklist
        if row.get("protein_linear_tail_relaxation_ready") == "true"
    ]
    protein_source_matched_linear_tail_blocked_rows = [
        row
        for row in protein_source_matched_linear_tail_worklist
        if row.get("protein_linear_tail_relaxation_ready") != "true"
    ]
    protein_source_matched_linear_tail_blocker_classes = {
        blocker
        for row in protein_source_matched_linear_tail_worklist
        for blocker in split_multi_value(
            row.get("protein_linear_tail_relaxed_floor_blockers", "")
        )
    }
    protein_source_matched_linear_tail_unique_sequences = {
        canonical_sequence(row.get("extended_sequence", ""))
        for row in protein_source_matched_linear_tail_worklist
        if row.get("extended_sequence", "")
    }
    selected_existing_extension_cap_stopped_unanchored_terminal_target_rows = [
        row
        for row in selected_derived_terminal_target_rows
        if existing_extension_cap_stopped_unanchored_tail_override_applies(row, args)
    ]
    selected_existing_extension_branch_stopped_unanchored_terminal_target_rows = [
        row
        for row in selected_derived_terminal_target_rows
        if existing_extension_branch_stopped_unanchored_tail_override_applies(row, args)
    ]
    selected_existing_terminal_extension_source_rows = [
        row
        for row in selected
        if row.get("source_existing_terminal_read_overlap_extension") == "true"
    ]
    selected_promoted_probe_kmer_redundant_rows = [
        row
        for row in selected
        if row.get("materialize_reason")
        == "promoted_probe_kmer_redundant_read_overlap_extension"
    ]
    selected_promoted_probe_kmer_redundant_confirmation_rows = [
        row
        for row in selected
        if row.get("materialize_reason")
        == "promoted_probe_kmer_redundant_read_overlap_confirmation"
    ]
    promoted_probe_gate_class_counts = Counter(
        row.get("candidate_gate_class", "")
        for row in promoted_probe_gate_diagnostic_rows
        if row.get("candidate_gate_class", "")
    )
    promoted_probe_confirmation_targets = {
        target
        for row in promoted_probe_confirmation_summary_rows
        for target in split_multi_value(row.get("confirmed_target_records", ""))
    }
    selected_promoted_probe_stitch_rows = [
        row for row in promoted_probe_stitch_rows if row.get("selected") == "true"
    ]
    promoted_probe_stitch_targets = {
        target
        for row in selected_promoted_probe_stitch_rows
        for target in split_multi_value(row.get("shared_target_records", ""))
    }
    promoted_probe_stitch_dropped_part_records = (
        promoted_probe_confirmation_stitch_part_records_to_drop(
            promoted_probe_stitch_rows
        )
    )
    return {
        "label": args.label or "",
        "input_records": str(len(components)),
        "input_bases": str(sum(len(record.seq) for record in components)),
        "candidate_rows": str(len(rows)),
        "ready_rows": str(sum(row.get("materialization_ready") == "true" for row in rows)),
        "selected_rows": str(len(selected)),
        "selected_absorption_rows": str(len(selected_absorptions)),
        "dropped_source_records": str(len(drops)),
        "absorbed_source_records": str(
            sum(row.get("source_record", "") in drops for row in selected_absorptions)
        ),
        "preserved_source_records": str(len(preserved_sources)),
        "output_records": str(len(replay_records)),
        "output_bases": str(sum(len(record.seq) for record in replay_records)),
        "selected_extension_bases": str(
            sum(parse_int(row.get("extension_bases", "0")) for row in selected)
        ),
        "max_overlap_bases": str(max((parse_int(row.get("overlap_bases", "0")) for row in rows), default=0)),
        "max_extension_bases_observed": str(
            max((parse_int(row.get("extension_bases", "0")) for row in rows), default=0)
        ),
        "max_component_novel_kmers": str(
            max((parse_int(row.get("component_novel_kmers", "0")) for row in rows), default=0)
        ),
        "max_component_novel_pair_supported_kmers": str(
            max(
                (
                    parse_int(row.get("component_novel_pair_supported_kmers", "0"))
                    for row in rows
                ),
                default=0,
            )
        ),
        "max_component_novel_pair_supported_fraction": format_float(
            max(
                (
                    parse_float(row.get("component_novel_pair_supported_fraction", "0"))
                    for row in rows
                ),
                default=0.0,
            )
        ),
        "count_backed_component_novel_pair_supported_rows": str(
            sum(
                row.get("component_novel_pair_support_count_backed") == "true"
                for row in rows
            )
        ),
        "count_backed_terminal_context_read_support_rows": str(
            sum(
                row.get("terminal_context_read_support_bypass") == "true"
                for row in rows
            )
        ),
        "selected_count_backed_terminal_context_read_support_rows": str(
            sum(
                row.get("terminal_context_read_support_bypass") == "true"
                for row in selected
            )
        ),
        "max_terminal_context_read_support_fraction": format_float(
            max(
                (
                    parse_float(row.get("terminal_context_read_support_fraction", "0"))
                    for row in rows
                ),
                default=0.0,
            )
        ),
        "max_mate_source_kmers": str(
            max((parse_int(row.get("mate_source_kmers", "0")) for row in rows), default=0)
        ),
        "max_chain_mate_source_kmers": str(
            max(
                (parse_int(row.get("chain_mate_source_kmers", "0")) for row in rows),
                default=0,
            )
        ),
        "selected_existing_terminal_extension_source_rows": str(
            len(selected_existing_terminal_extension_source_rows)
        ),
        "selected_existing_terminal_extension_source_bases": str(
            sum(
                parse_int(row.get("extension_bases", "0"))
                for row in selected_existing_terminal_extension_source_rows
            )
        ),
        "selected_existing_terminal_extension_source_read_overlap_rows": str(
            sum(
                row.get("status") == "terminal_read_overlap_extension_candidate"
                for row in selected_existing_terminal_extension_source_rows
            )
        ),
        "selected_existing_terminal_extension_source_target_tail_rows": str(
            sum(
                terminal_target_tail_completion_selection(row)
                for row in selected_existing_terminal_extension_source_rows
            )
        ),
        "max_selected_existing_terminal_extension_source_pass_index": str(
            max(
                (
                    parse_int(row.get("pass_index", "0"))
                    for row in selected_existing_terminal_extension_source_rows
                ),
                default=0,
            )
        ),
        "passes": str(len(pass_bases)),
        "overlap_pass_bases": ";".join(str(value) for value in pass_bases),
        "side": args.side,
        "min_overlap_bases": str(min(pass_bases) if pass_bases else args.min_overlap_bases),
        "min_extension_bases": str(args.min_extension_bases),
        "max_extension_bases": str(args.max_extension_bases),
        "component_kmer_k": str(args.component_kmer_k),
        "component_novel_pair_support_threshold": str(
            args.component_novel_pair_support_threshold
        ),
        "min_selected_component_novel_pair_supported_kmers": str(
            args.min_selected_component_novel_pair_supported_kmers
        ),
        "low_overlap_min_selected_component_novel_pair_supported_kmers": str(
            args.low_overlap_min_selected_component_novel_pair_supported_kmers
        ),
        "min_selected_component_novel_pair_supported_fraction": format_float(
            args.min_selected_component_novel_pair_supported_fraction
        ),
        "low_overlap_pair_support_max_overlap_bases": str(
            args.low_overlap_pair_support_max_overlap_bases
        ),
        "low_overlap_min_selected_component_novel_pair_supported_fraction": format_float(
            args.low_overlap_min_selected_component_novel_pair_supported_fraction
        ),
        "ultra_low_overlap_pair_support_max_overlap_bases": str(
            args.ultra_low_overlap_pair_support_max_overlap_bases
        ),
        "ultra_low_overlap_min_selected_component_novel_pair_supported_kmers": str(
            args.ultra_low_overlap_min_selected_component_novel_pair_supported_kmers
        ),
        "ultra_low_overlap_min_selected_component_novel_pair_supported_fraction": format_float(
            args.ultra_low_overlap_min_selected_component_novel_pair_supported_fraction
        ),
        "count_backed_pair_support_max_overlap_bases": str(
            args.count_backed_pair_support_max_overlap_bases
        ),
        "count_backed_min_selected_component_novel_pair_supported_kmers": str(
            args.count_backed_min_selected_component_novel_pair_supported_kmers
        ),
        "count_backed_min_selected_component_novel_pair_supported_fraction": format_float(
            args.count_backed_min_selected_component_novel_pair_supported_fraction
        ),
        "min_selected_mate_source_kmers": str(args.min_selected_mate_source_kmers),
        "low_overlap_min_selected_mate_source_kmers": str(
            args.low_overlap_min_selected_mate_source_kmers
        ),
        "ultra_low_overlap_min_selected_mate_source_kmers": str(
            args.ultra_low_overlap_min_selected_mate_source_kmers
        ),
        "unanchored_min_selected_component_novel_pair_supported_fraction": format_float(
            args.unanchored_min_selected_component_novel_pair_supported_fraction
        ),
        "short_overlap_non_run_source_max_overlap_bases": str(
            args.short_overlap_non_run_source_max_overlap_bases
        ),
        "short_overlap_non_run_source_min_selected_component_novel_pair_supported_fraction": format_float(
            args.short_overlap_non_run_source_min_selected_component_novel_pair_supported_fraction
        ),
        "component_novel_pair_guard_applies_to_all_novelty": str(
            args.component_novel_pair_guard_applies_to_all_novelty
        ).lower(),
        "max_single_pair_component_novel_kmers": str(
            args.max_single_pair_component_novel_kmers
        ),
        "mate_source_kmer_k": str(args.mate_source_kmer_k),
        "min_chained_extension_mate_source_kmers": str(
            args.min_chained_extension_mate_source_kmers
        ),
        "min_existing_extension_mate_source_kmers": str(
            args.min_existing_extension_mate_source_kmers
        ),
        "allow_existing_extension_pair_supported_bypass": str(
            args.allow_existing_extension_pair_supported_bypass
        ).lower(),
        "min_existing_extension_pair_bypass_overlap_bases": str(
            args.min_existing_extension_pair_bypass_overlap_bases
        ),
        "min_existing_extension_pair_bypass_component_novel_pair_supported_kmers": str(
            args.min_existing_extension_pair_bypass_component_novel_pair_supported_kmers
        ),
        "min_existing_extension_pair_bypass_component_novel_pair_supported_fraction": format_float(
            args.min_existing_extension_pair_bypass_component_novel_pair_supported_fraction
        ),
        "allow_zero_novel_terminal_extensions": str(
            args.allow_zero_novel_terminal_extensions
        ).lower(),
        "zero_novel_reject_existing_sequence": str(
            args.zero_novel_reject_existing_sequence
        ).lower(),
        "allow_existing_sequence_source_absorption": str(
            args.allow_existing_sequence_source_absorption
        ).lower(),
        "min_zero_novel_extension_overlap_bases": str(
            args.min_zero_novel_extension_overlap_bases
        ),
        "min_zero_novel_extension_mate_source_kmers": str(
            args.min_zero_novel_extension_mate_source_kmers
        ),
        "min_zero_novel_extension_read_kmer_support_fraction": format_float(
            args.min_zero_novel_extension_read_kmer_support_fraction
        ),
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "min_read_kmer_support_fraction": format_float(args.min_read_kmer_support_fraction),
        "allow_count_backed_terminal_context_read_support": str(
            args.allow_count_backed_terminal_context_read_support
        ).lower(),
        "min_terminal_context_read_kmer_support_fraction": format_float(
            args.min_terminal_context_read_kmer_support_fraction
        ),
        "min_count_backed_terminal_context_mate_source_kmers": str(
            args.min_count_backed_terminal_context_mate_source_kmers
        ),
        "max_selected_component_novel_kmers": str(args.max_selected_component_novel_kmers),
        "drop_source_records": str(args.drop_source_records).lower(),
        "preserve_source_records": ";".join(args.preserve_source_record or []),
        "preserve_short_overlap_source_records_max_overlap_bases": str(
            args.preserve_short_overlap_source_records_max_overlap_bases
        ),
        "source_record_filters": ";".join(args.source_record or []),
        "source_metadata_record_specs": ";".join(args.source_metadata_records or []),
        "source_metadata_overlay_rows": getattr(
            args,
            "source_metadata_overlay_summary",
            {},
        ).get("rows", "0"),
        "source_metadata_overlay_matched_records": getattr(
            args,
            "source_metadata_overlay_summary",
            {},
        ).get("matched_records", "0"),
        "source_metadata_overlay_targets": getattr(
            args,
            "source_metadata_overlay_summary",
            {},
        ).get("targets", ""),
        "source_records_from_target_metadata": str(
            args.source_records_from_target_metadata
        ).lower(),
        "target_metadata_source_records": ";".join(
            target_metadata_source_records(components, args)
        ),
        "source_records_from_protein_supported_metadata": str(
            args.source_records_from_protein_supported_metadata
        ).lower(),
        "min_protein_supported_metadata_source_gap_bases": str(
            args.min_protein_supported_metadata_source_gap_bases
        ),
        "protein_supported_metadata_source_records": ";".join(
            protein_supported_metadata_source_records(
                components,
                terminal_target_protein_support,
                args,
            )
        ),
        "protein_supported_metadata_source_audit_out": str(
            args.protein_supported_metadata_source_audit_out or ""
        ),
        "protein_supported_metadata_source_audit_rows": str(
            len(protein_metadata_source_audit_rows)
        ),
        "protein_supported_metadata_source_audit_selected_rows": str(
            sum(
                row.get("seed_selected") == "true"
                for row in protein_metadata_source_audit_rows
            )
        ),
        "protein_supported_metadata_source_audit_rejected_rows": str(
            sum(
                row.get("seed_selected") != "true"
                for row in protein_metadata_source_audit_rows
            )
        ),
        "protein_supported_metadata_source_audit_gap_filter_failed_rows": str(
            sum(
                row.get("gap_filter_passed") != "true"
                for row in protein_metadata_source_audit_rows
            )
        ),
        "protein_supported_metadata_source_audit_side_filter_failed_rows": str(
            sum(
                row.get("side_filter_passed") != "true"
                for row in protein_metadata_source_audit_rows
            )
        ),
        "protein_supported_metadata_source_audit_no_protein_rows": str(
            sum(
                row.get("protein_supported") != "true"
                for row in protein_metadata_source_audit_rows
            )
        ),
        "protein_supported_metadata_source_audit_source_matched_rows": str(
            sum(
                bool(row.get("protein_source_matched_target_records", ""))
                for row in protein_metadata_source_audit_rows
            )
        ),
        "protein_supported_metadata_source_audit_source_mismatch_rows": str(
            sum(
                row.get("protein_source_mismatch") == "true"
                for row in protein_metadata_source_audit_rows
            )
        ),
        "audit_rejected_protein_supported_metadata_sources": str(
            args.audit_rejected_protein_supported_metadata_sources
        ).lower(),
        "source_records_from_rejected_protein_supported_metadata_probes": str(
            args.source_records_from_rejected_protein_supported_metadata_probes
        ).lower(),
        "rejected_protein_supported_metadata_probe_source_records": ";".join(
            getattr(
                args,
                "rejected_protein_supported_metadata_probe_source_records",
                [],
            )
        ),
        "rejected_protein_supported_metadata_probe_audit_rows": str(
            len(
                getattr(
                    args,
                    "rejected_protein_supported_metadata_probe_audit_rows",
                    [],
                )
            )
        ),
        "rejected_protein_supported_metadata_probe_emitted_rows": str(
            sum(
                row.get("target_emitted") == "true"
                for row in getattr(
                    args,
                    "rejected_protein_supported_metadata_probe_audit_rows",
                    [],
                )
            )
        ),
        "rejected_protein_supported_metadata_probe_rejected_rows": str(
            sum(
                row.get("target_emitted") != "true"
                for row in getattr(
                    args,
                    "rejected_protein_supported_metadata_probe_audit_rows",
                    [],
                )
            )
        ),
        "rejected_protein_supported_metadata_probe_promoted_source_records": ";".join(
            getattr(
                args,
                "rejected_protein_supported_metadata_probe_promoted_source_records",
                [],
            )
        ),
        "promoted_probe_source_selection_summary_out": str(
            args.promoted_probe_source_selection_summary_out or ""
        ),
        "promoted_probe_source_selection_summary_sources": str(
            len(promoted_probe_selection_summary_rows)
        ),
        "promoted_probe_source_selection_summary_candidate_rows": str(
            sum(
                parse_int(row.get("candidate_rows", "0"))
                for row in promoted_probe_selection_summary_rows
            )
        ),
        "promoted_probe_source_selection_summary_ready_rows": str(
            sum(
                parse_int(row.get("ready_rows", "0"))
                for row in promoted_probe_selection_summary_rows
            )
        ),
        "promoted_probe_source_selection_summary_selected_rows": str(
            sum(
                parse_int(row.get("selected_rows", "0"))
                for row in promoted_probe_selection_summary_rows
            )
        ),
        "promoted_probe_source_selection_summary_unselected_rows": str(
            sum(
                parse_int(row.get("unselected_rows", "0"))
                for row in promoted_probe_selection_summary_rows
            )
        ),
        "promoted_probe_source_selection_summary_unselected_reasons": ";".join(
            sorted(
                {
                    reason
                    for row in promoted_probe_selection_summary_rows
                    for reason in split_multi_value(
                        row.get("unselected_reasons", "")
                    )
                    if reason
                }
            )
        ),
        "promoted_probe_source_gate_diagnostic_out": str(
            args.promoted_probe_source_gate_diagnostic_out or ""
        ),
        "promoted_probe_source_gate_diagnostic_rows": str(
            len(promoted_probe_gate_diagnostic_rows)
        ),
        "promoted_probe_source_gate_diagnostic_exact_contained_rows": str(
            sum(
                row.get("exact_contained") == "true"
                for row in promoted_probe_gate_diagnostic_rows
            )
        ),
        "promoted_probe_source_gate_diagnostic_kmer_redundant_not_exact_rows": str(
            sum(
                row.get("candidate_gate_class")
                == "kmer_redundant_not_exact_contained"
                for row in promoted_probe_gate_diagnostic_rows
            )
        ),
        "promoted_probe_source_gate_diagnostic_low_pair_support_rows": str(
            sum(
                row.get("low_pair_support_novel_candidate") == "true"
                for row in promoted_probe_gate_diagnostic_rows
            )
        ),
        "promoted_probe_source_gate_diagnostic_gate_classes": ";".join(
            f"{gate_class}:{promoted_probe_gate_class_counts[gate_class]}"
            for gate_class in sorted(promoted_probe_gate_class_counts)
        ),
        "promoted_probe_source_confirmation_summary_out": str(
            args.promoted_probe_source_confirmation_summary_out or ""
        ),
        "promoted_probe_source_confirmation_summary_sources": str(
            len(promoted_probe_confirmation_summary_rows)
        ),
        "promoted_probe_source_confirmation_summary_rows": str(
            sum(
                parse_int(row.get("confirmation_rows", "0"))
                for row in promoted_probe_confirmation_summary_rows
            )
        ),
        "promoted_probe_source_confirmation_summary_bases": str(
            sum(
                parse_int(row.get("confirmation_bases", "0"))
                for row in promoted_probe_confirmation_summary_rows
            )
        ),
        "promoted_probe_source_confirmation_summary_confirmed_targets": str(
            len(promoted_probe_confirmation_targets)
        ),
        "stitch_promoted_probe_confirmed_sources": str(
            args.stitch_promoted_probe_confirmed_sources
        ).lower(),
        "min_promoted_probe_confirmed_source_stitch_overlap_bases": str(
            args.min_promoted_probe_confirmed_source_stitch_overlap_bases
        ),
        "promoted_probe_source_stitch_summary_out": str(
            args.promoted_probe_source_stitch_summary_out or ""
        ),
        "promoted_probe_source_stitch_candidate_rows": str(
            len(promoted_probe_stitch_rows)
        ),
        "promoted_probe_source_stitch_ready_rows": str(
            sum(
                row.get("materialization_ready") == "true"
                for row in promoted_probe_stitch_rows
            )
        ),
        "promoted_probe_source_stitch_selected_rows": str(
            len(selected_promoted_probe_stitch_rows)
        ),
        "promoted_probe_source_stitch_bases": str(
            sum(
                parse_int(row.get("stitched_bases", "0"))
                for row in selected_promoted_probe_stitch_rows
            )
        ),
        "promoted_probe_source_stitch_added_bases": str(
            sum(
                parse_int(row.get("added_bases", "0"))
                for row in selected_promoted_probe_stitch_rows
            )
        ),
        "promoted_probe_source_stitch_confirmed_targets": str(
            len(promoted_probe_stitch_targets)
        ),
        "drop_promoted_probe_confirmed_source_stitch_parts": str(
            args.drop_promoted_probe_confirmed_source_stitch_parts
        ).lower(),
        "promoted_probe_source_stitch_dropped_part_records": str(
            len(promoted_probe_stitch_dropped_part_records)
        ),
        "promoted_probe_source_stitch_dropped_part_bases": str(
            sum(promoted_probe_stitch_dropped_part_records.values())
        ),
        "allow_promoted_probe_kmer_redundant_read_overlap_extensions": str(
            args.allow_promoted_probe_kmer_redundant_read_overlap_extensions
        ).lower(),
        "confirm_promoted_probe_kmer_redundant_read_overlap_extensions": str(
            args.confirm_promoted_probe_kmer_redundant_read_overlap_extensions
        ).lower(),
        "selected_promoted_probe_kmer_redundant_read_overlap_rows": str(
            len(selected_promoted_probe_kmer_redundant_rows)
        ),
        "selected_promoted_probe_kmer_redundant_read_overlap_bases": str(
            sum(
                parse_int(row.get("extension_bases", "0"))
                for row in selected_promoted_probe_kmer_redundant_rows
            )
        ),
        "selected_promoted_probe_kmer_redundant_read_overlap_confirmation_rows": str(
            len(selected_promoted_probe_kmer_redundant_confirmation_rows)
        ),
        "selected_promoted_probe_kmer_redundant_read_overlap_confirmation_bases": str(
            sum(
                parse_int(row.get("extension_bases", "0"))
                for row in selected_promoted_probe_kmer_redundant_confirmation_rows
            )
        ),
        "chain_source_record_filters": str(args.chain_source_record_filters).lower(),
        "scan_nested_read_overlaps": str(args.scan_nested_read_overlaps).lower(),
        "allow_terminal_target_tail_completion": str(
            args.allow_terminal_target_tail_completion
        ).lower(),
        "terminal_target_fasta": str(args.terminal_target_fasta or ""),
        "max_terminal_target_tail_bases": str(args.max_terminal_target_tail_bases),
        "max_unanchored_terminal_target_tail_bases": str(
            args.max_unanchored_terminal_target_tail_bases
        ),
        "max_linear_unanchored_terminal_target_tail_bases": str(
            args.max_linear_unanchored_terminal_target_tail_bases
        ),
        "min_linear_unanchored_terminal_target_tail_kmer_count": str(
            args.min_linear_unanchored_terminal_target_tail_kmer_count
        ),
        "allow_protein_source_matched_linear_tail_relaxed_floor": str(
            args.allow_protein_source_matched_linear_tail_relaxed_floor
        ).lower(),
        "min_protein_source_matched_linear_tail_novel_pair_support": str(
            args.min_protein_source_matched_linear_tail_novel_pair_support
        ),
        "selected_protein_source_matched_linear_tail_relaxed_rows": str(
            len(selected_protein_source_matched_linear_tail_relaxed_rows)
        ),
        "selected_protein_source_matched_linear_tail_relaxed_bases": str(
            sum(
                parse_int(row.get("extension_bases", "0"))
                for row in selected_protein_source_matched_linear_tail_relaxed_rows
            )
        ),
        "linear_unanchored_terminal_target_tail_rows": str(
            len(linear_unanchored_terminal_target_rows)
        ),
        "selected_linear_unanchored_terminal_target_tail_rows": str(
            len(selected_linear_unanchored_terminal_target_rows)
        ),
        "rejected_linear_unanchored_terminal_target_tail_rows": str(
            len(rejected_linear_unanchored_terminal_target_rows)
        ),
        "rejected_linear_unanchored_terminal_target_tail_low_count_rows": str(
            len(rejected_linear_unanchored_terminal_target_low_count_rows)
        ),
        "max_linear_unanchored_terminal_target_tail_min_kmer_count": str(
            max(
                (
                    parse_int(row.get("terminal_target_derived_min_kmer_count", "0"))
                    for row in linear_unanchored_terminal_target_rows
                ),
                default=0,
            )
        ),
        "protein_source_matched_linear_unanchored_terminal_target_tail_rows": str(
            len(protein_source_matched_linear_unanchored_terminal_target_rows)
        ),
        "rejected_protein_source_matched_linear_unanchored_terminal_target_tail_rows": (
            str(len(rejected_protein_source_matched_linear_unanchored_terminal_target_rows))
        ),
        "rejected_protein_source_matched_linear_unanchored_terminal_target_tail_low_count_rows": (
            str(
                len(
                    rejected_protein_source_matched_linear_unanchored_terminal_target_low_count_rows
                )
            )
        ),
        "protein_source_matched_linear_unanchored_terminal_target_tail_sources": (
            ";".join(
                sorted(
                    {
                        row.get("source_record", "")
                        for row in protein_source_matched_linear_unanchored_terminal_target_rows
                        if row.get("source_record", "")
                    }
                )
            )
        ),
        "protein_source_matched_linear_unanchored_terminal_target_tail_targets": (
            ";".join(
                sorted(
                    {
                        row.get("terminal_target_record", "")
                        for row in protein_source_matched_linear_unanchored_terminal_target_rows
                        if row.get("terminal_target_record", "")
                    }
                )
            )
        ),
        "protein_source_matched_linear_tail_worklist_out": str(
            args.protein_source_matched_linear_tail_worklist_out or ""
        ),
        "protein_source_matched_linear_tail_worklist_rows": str(
            len(protein_source_matched_linear_tail_worklist)
        ),
        "protein_source_matched_linear_tail_worklist_raw_rows": str(
            len(protein_source_matched_linear_tail_worklist_raw)
        ),
        "protein_source_matched_linear_tail_relaxation_ready_rows": str(
            len(protein_source_matched_linear_tail_relaxation_ready_rows)
        ),
        "protein_source_matched_linear_tail_blocked_rows": str(
            len(protein_source_matched_linear_tail_blocked_rows)
        ),
        "protein_source_matched_linear_tail_blocker_classes": ";".join(
            sorted(protein_source_matched_linear_tail_blocker_classes)
        ),
        "protein_source_matched_linear_tail_unique_sequences": str(
            len(protein_source_matched_linear_tail_unique_sequences)
        ),
        "max_cap_stopped_unanchored_terminal_target_tail_bases": str(
            args.max_cap_stopped_unanchored_terminal_target_tail_bases
        ),
        "max_existing_extension_cap_stopped_unanchored_terminal_target_tail_bases": str(
            args.max_existing_extension_cap_stopped_unanchored_terminal_target_tail_bases
        ),
        "min_cap_stopped_unanchored_terminal_target_tail_kmer_count": str(
            args.min_cap_stopped_unanchored_terminal_target_tail_kmer_count
        ),
        "min_cap_stopped_unanchored_terminal_target_context_kmers": str(
            args.min_cap_stopped_unanchored_terminal_target_context_kmers
        ),
        "max_existing_extension_branch_stopped_unanchored_terminal_target_tail_bases": str(
            args.max_existing_extension_branch_stopped_unanchored_terminal_target_tail_bases
        ),
        "min_existing_extension_branch_stopped_unanchored_terminal_target_tail_kmer_count": str(
            args.min_existing_extension_branch_stopped_unanchored_terminal_target_tail_kmer_count
        ),
        "min_existing_extension_branch_stopped_unanchored_terminal_target_context_kmers": str(
            args.min_existing_extension_branch_stopped_unanchored_terminal_target_context_kmers
        ),
        "terminal_target_tail_component_novel_pair_support_threshold": str(
            args.terminal_target_tail_component_novel_pair_support_threshold
        ),
        "min_terminal_target_tail_read_support_fraction": format_float(
            args.min_terminal_target_tail_read_support_fraction
        ),
        "min_terminal_target_tail_component_novel_pair_supported_kmers": str(
            args.min_terminal_target_tail_component_novel_pair_supported_kmers
        ),
        "min_terminal_target_tail_component_novel_pair_supported_fraction": (
            format_float(
                args.min_terminal_target_tail_component_novel_pair_supported_fraction
            )
        ),
        "min_terminal_target_tail_chain_mate_source_kmers": str(
            args.min_terminal_target_tail_chain_mate_source_kmers
        ),
        "terminal_target_protein_record_specs": ";".join(
            args.terminal_target_protein_records or []
        ),
        "require_terminal_target_protein_support": str(
            args.require_terminal_target_protein_support
        ).lower(),
        "require_terminal_target_protein_source_match": str(
            args.require_terminal_target_protein_source_match
        ).lower(),
        "require_terminal_target_protein_full_status": str(
            args.require_terminal_target_protein_full_status
        ).lower(),
        "require_terminal_target_protein_strong_unique": str(
            args.require_terminal_target_protein_strong_unique
        ).lower(),
        "min_terminal_target_protein_top_query_cover_fraction": format_float(
            args.min_terminal_target_protein_top_query_cover_fraction
        ),
        "terminal_target_protein_supported_targets": str(
            len(terminal_target_protein_support)
        ),
        "derive_terminal_targets_from_read_kmers": str(
            args.derive_terminal_targets_from_read_kmers
        ).lower(),
        "derived_terminal_target_record": args.derived_terminal_target_record or "",
        "derived_terminal_target_record_mode": (
            "explicit" if args.derived_terminal_target_record else "source_metadata"
        ),
        "max_branch_stopped_derived_terminal_target_tail_bases": str(
            args.max_branch_stopped_derived_terminal_target_tail_bases
        ),
        "derived_terminal_target_records": ";".join(
            sorted(
                {
                    row.get("terminal_target_record", "")
                    for row in derived_terminal_target_rows
                    if row.get("terminal_target_record", "")
                }
            )
        ),
        "derived_terminal_target_sources": ";".join(
            sorted(
                {
                    row.get("source_record", "")
                    for row in derived_terminal_target_rows
                    if row.get("source_record", "")
                }
            )
        ),
        "derived_terminal_target_audit_out": str(
            args.derived_terminal_target_audit_out or ""
        ),
        "derived_terminal_target_audit_rows": str(len(derived_target_audit_rows)),
        "derived_terminal_target_audit_probe_rows": str(
            sum(
                row.get("source_metadata_seed_probe") == "true"
                for row in derived_target_audit_rows
            )
        ),
        "derived_terminal_target_audit_probe_source_records": ";".join(
            sorted(
                {
                    row.get("source_record", "")
                    for row in derived_target_audit_rows
                    if row.get("source_metadata_seed_probe") == "true"
                    and row.get("source_record", "")
                }
            )
        ),
        "derived_terminal_target_audit_emitted_rows": str(
            sum(
                row.get("target_emitted") == "true"
                for row in derived_target_audit_rows
            )
        ),
        "derived_terminal_target_audit_branch_emitted_rows": str(
            sum(
                row.get("target_emitted") == "true"
                and row.get("tail_stop_reason") == "branch"
                for row in derived_target_audit_rows
            )
        ),
        "derived_terminal_target_audit_rejected_rows": str(
            sum(
                row.get("target_emitted") != "true"
                for row in derived_target_audit_rows
            )
        ),
        "derived_terminal_target_audit_no_target_record_rows": str(
            sum(
                row.get("reject_reason") == "no_target_record"
                for row in derived_target_audit_rows
            )
        ),
        "derived_terminal_target_audit_short_tail_rows": str(
            sum(
                row.get("reject_reason") == "short_tail"
                for row in derived_target_audit_rows
            )
        ),
        "derived_terminal_target_audit_branch_rows": str(
            sum(
                row.get("reject_reason") == "branch"
                for row in derived_target_audit_rows
            )
        ),
        "derived_terminal_target_audit_summary_out": str(
            args.derived_terminal_target_audit_summary_out or ""
        ),
        "derived_terminal_target_audit_summary_rows": str(
            len(derived_target_audit_summary_rows)
        ),
        "derived_terminal_target_audit_summary_selected_sources": str(
            sum(
                parse_int(row.get("selected_rows", "0")) > 0
                for row in derived_target_audit_summary_rows
            )
        ),
        "derived_terminal_target_audit_summary_rejected_sources": str(
            sum(
                parse_int(row.get("rejected_rows", "0")) > 0
                for row in derived_target_audit_summary_rows
            )
        ),
        "min_derived_terminal_target_tail_bases": str(
            args.min_derived_terminal_target_tail_bases
        ),
        "min_derived_terminal_target_tail_kmer_count": str(
            args.min_derived_terminal_target_tail_kmer_count
        ),
        "derived_terminal_target_tail_rows": str(len(derived_terminal_target_rows)),
        "selected_derived_terminal_target_tail_rows": str(
            len(selected_derived_terminal_target_rows)
        ),
        "terminal_target_tail_candidate_rows": str(len(terminal_target_rows)),
        "terminal_target_tail_ready_rows": str(
            sum(
                row.get("materialization_ready") == "true"
                for row in terminal_target_rows
            )
        ),
        "terminal_target_tail_protein_supported_rows": str(
            sum(
                row.get("terminal_target_protein_supported") == "true"
                for row in terminal_target_rows
            )
        ),
        "terminal_target_tail_protein_source_matched_rows": str(
            sum(
                row.get("terminal_target_protein_source_matched") == "true"
                for row in terminal_target_rows
            )
        ),
        "selected_terminal_target_tail_completion_rows": str(
            len(selected_terminal_target_rows)
        ),
        "selected_terminal_target_tail_completion_bases": str(
            sum(
                parse_int(row.get("extension_bases", "0"))
                for row in selected_terminal_target_rows
            )
        ),
        "selected_cap_stopped_unanchored_terminal_target_tail_rows": str(
            len(selected_cap_stopped_unanchored_terminal_target_rows)
        ),
        "selected_cap_stopped_unanchored_terminal_target_tail_bases": str(
            sum(
                parse_int(row.get("extension_bases", "0"))
                for row in selected_cap_stopped_unanchored_terminal_target_rows
            )
        ),
        "selected_existing_extension_cap_stopped_unanchored_terminal_target_tail_rows": (
            str(
                len(
                    selected_existing_extension_cap_stopped_unanchored_terminal_target_rows
                )
            )
        ),
        "selected_existing_extension_cap_stopped_unanchored_terminal_target_tail_bases": str(
            sum(
                parse_int(row.get("extension_bases", "0"))
                for row in selected_existing_extension_cap_stopped_unanchored_terminal_target_rows
            )
        ),
        "selected_existing_extension_branch_stopped_unanchored_terminal_target_tail_rows": (
            str(
                len(
                    selected_existing_extension_branch_stopped_unanchored_terminal_target_rows
                )
            )
        ),
        "selected_existing_extension_branch_stopped_unanchored_terminal_target_tail_bases": str(
            sum(
                parse_int(row.get("extension_bases", "0"))
                for row in selected_existing_extension_branch_stopped_unanchored_terminal_target_rows
            )
        ),
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "out": str(args.out),
        "selected_out": str(args.selected_out or ""),
        "fasta_out": str(args.fasta_out or ""),
        "replay_out": str(args.replay_out or ""),
    }


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_fasta_records(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for offset in range(0, len(record.seq), 80):
                handle.write(record.seq[offset : offset + 80] + "\n")


def sequence_match(
    sequence: str,
    records: list[FastaRecord],
    *,
    exclude: str = "",
) -> tuple[str, str, int] | None:
    if not sequence:
        return None
    reverse = reverse_complement(sequence)
    for record in records:
        if record.name == exclude:
            continue
        haystack = record.seq.upper()
        offset = haystack.find(sequence)
        if offset >= 0:
            return record.name, "+", offset
        offset = haystack.find(reverse)
        if offset >= 0:
            return record.name, "-", offset
    return None


def fasta_header_metadata(header: str) -> dict[str, str]:
    metadata: dict[str, str] = {}
    for token in header.split()[1:]:
        if "=" not in token:
            continue
        key, value = token.split("=", 1)
        metadata[key] = value
    return metadata


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return 0


def parse_float(raw: str) -> float:
    try:
        return float(raw)
    except (TypeError, ValueError):
        return 0.0


def parse_bool(raw: str) -> bool:
    return raw.strip().lower() in {"1", "true", "yes", "y"}


if __name__ == "__main__":
    raise SystemExit(main())
