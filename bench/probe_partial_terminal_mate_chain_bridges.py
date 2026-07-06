#!/usr/bin/env python3
"""Probe read-graph bridges between terminal records and mate-chain records."""

from __future__ import annotations

import argparse
import csv
from collections import Counter, deque
from dataclasses import dataclass
from pathlib import Path

from probe_partial_terminal_walk_extensions import (
    FastaRecord,
    build_kmer_graph,
    read_fasta,
    read_fastx,
    reverse_complement,
    write_tsv,
)
from validate_partial_internal_local_walks import WalkPath, find_local_walk


BRIDGE_FIELDS = [
    "bridge_id",
    "status",
    "label",
    "gene_id",
    "transcripts",
    "guard_roles",
    "source_kind",
    "source_record",
    "source_component_record",
    "source_orientation",
    "source_bases",
    "source_terminal_pair_support",
    "source_terminal_exact_boundary_pair_support",
    "source_terminal_supported_window_count",
    "source_terminal_gap_bases",
    "source_terminal_anchor_bases",
    "source_mate_status",
    "source_mate_source_candidate_count",
    "source_mate_min_overlap_bases",
    "source_swissprot_protein_guidance_class",
    "source_swissprot_top_query_cover_fraction",
    "source_swissprot_top_bitscore",
    "source_swissprot_top_accession",
    "source_swissprot_mate_chain_full_status",
    "target_kind",
    "target_record",
    "target_component_record",
    "target_orientation",
    "target_bases",
    "target_terminal_pair_support",
    "target_terminal_exact_boundary_pair_support",
    "target_terminal_supported_window_count",
    "target_terminal_gap_bases",
    "target_terminal_anchor_bases",
    "target_mate_status",
    "target_mate_source_candidate_count",
    "target_mate_min_overlap_bases",
    "target_swissprot_protein_guidance_class",
    "target_swissprot_top_query_cover_fraction",
    "target_swissprot_top_bitscore",
    "target_swissprot_top_accession",
    "target_swissprot_mate_chain_full_status",
    "bridge_swissprot_protein_supported",
    "bridge_swissprot_full_status_protein_supported",
    "protein_fallback_eligible",
    "protein_fallback_gate",
    "source_target_seed_pair_support",
    "walk_k",
    "source_seed",
    "target_seed",
    "walk_extension_bases",
    "overlap_equivalent_bases",
    "gap_equivalent_bases",
    "paths_found",
    "path_min_edge_count",
    "states_visited",
    "carrier_avoidance_status",
    "carrier_avoidance_raw_paths_found",
    "carrier_avoidance_rejected_paths",
    "carrier_avoidance_accepted_paths",
    "bridged_bases",
    "bridge_sequence",
    "terminal_boundary_side",
    "terminal_record_offset",
    "terminal_record_occurrences",
    "terminal_boundary_extension_bases",
    "selected_trim_left_bases",
    "selected_trim_right_bases",
    "selected_read_kmer_trim_left_bases",
    "selected_read_kmer_trim_right_bases",
    "selected_read_unsupported_island_trim_left_bases",
    "selected_read_unsupported_island_trim_right_bases",
    "selected_read_kmer_support_k",
    "selected_read_kmers",
    "selected_read_supported_kmers",
    "selected_read_unsupported_kmers",
    "selected_read_support_fraction",
    "selected_read_unsupported_kmer_run_count",
    "selected_read_unsupported_kmer_run_offsets",
    "selected_read_unsupported_base_span_count",
    "selected_read_unsupported_base_spans",
    "selected_read_internal_unsupported_base_span_count",
    "selected_read_longest_unsupported_base_span_bases",
    "selected_read_supported_prefix_bases",
    "selected_read_supported_suffix_bases",
    "selected_terminal_extension_bases",
    "selected_terminal_extension_read_kmers",
    "selected_terminal_extension_read_supported_kmers",
    "selected_terminal_extension_read_unsupported_kmers",
    "selected_terminal_extension_read_support_fraction",
    "selected_terminal_extension_read_unsupported_base_spans",
    "selected_terminal_extension_read_supported_prefix_bases",
    "selected_terminal_extension_read_supported_suffix_bases",
    "selected_terminal_gap_closed_fraction",
    "selected_terminal_gap_overrun_bases",
    "selected_terminal_gap_remaining_bases",
    "selected_terminal_extension_carrier_duplicate",
    "selected_terminal_extension_best_carrier_record",
    "selected_terminal_extension_best_carrier_orientation",
    "selected_terminal_extension_best_carrier_source_offset",
    "selected_terminal_extension_best_carrier_match_bases",
    "selected_terminal_extension_best_carrier_match_fraction",
    "selected_terminal_extension_best_carrier_available_bases",
    "selected_component_kmer_k",
    "selected_component_kmers",
    "selected_component_existing_kmers",
    "selected_component_novel_kmers",
    "selected_component_novel_fraction",
    "selected_component_novel_pair_supported_kmers",
    "selected_component_novel_pair_supported_fraction",
    "selected_component_novel_source_pair_supported_kmers",
    "selected_component_novel_source_pair_supported_fraction",
    "selected_component_novel_single_source_pair_supported_kmers",
    "selected_component_novel_single_source_pair_supported_fraction",
    "selected_component_novel_target_pair_supported_kmers",
    "selected_component_novel_target_pair_supported_fraction",
    "selected_component_novel_dual_seed_pair_supported_kmers",
    "selected_component_novel_dual_seed_pair_supported_fraction",
    "selected_component_novel_target_pair_supported_base_spans",
    "selected_component_novel_target_pair_supported_prefix_bases",
    "selected_component_novel_target_pair_supported_suffix_bases",
    "selected_component_novel_dual_seed_pair_supported_base_spans",
    "selected_component_novel_dual_seed_pair_supported_prefix_bases",
    "selected_component_novel_dual_seed_pair_supported_suffix_bases",
    "fallback_alternate_walk_rows",
    "fallback_alternate_target_suffix_supported_rows",
    "fallback_alternate_dual_suffix_supported_rows",
    "fallback_alternate_best_target_pair_supported_fraction",
    "fallback_alternate_best_target_pair_supported_base_spans",
    "fallback_alternate_best_target_pair_supported_suffix_bases",
    "fallback_alternate_best_dual_seed_pair_supported_fraction",
    "fallback_alternate_best_dual_seed_pair_supported_base_spans",
    "fallback_alternate_best_dual_seed_pair_supported_suffix_bases",
    "fallback_alternate_best_component_novel_kmers",
    "fallback_alternate_best_walk_extension_bases",
    "fallback_alternate_best_gap_equivalent_bases",
    "selected_component_contained",
    "selected_component_containing_record_count",
    "selected_component_containing_records",
    "materialized_bases",
    "added_bases",
    "materialization_ready",
    "selected",
    "materialized_record",
    "selection_reason",
]

SUMMARY_FIELDS = [
    "label",
    "partial_to_full_selection_preset",
    "input_terminal_rows",
    "terminal_segments",
    "mate_segments",
    "candidate_pairs",
    "swissprot_bridge_evidence_rows",
    "swissprot_protein_supported_rows",
    "swissprot_full_status_protein_supported_rows",
    "swissprot_no_local_walk_full_status_protein_supported_rows",
    "swissprot_terminal_mate_full_status_protein_supported_rows",
    "protein_fallback_surface_rows",
    "protein_fallback_eligible_rows",
    "ready_bridge_rows",
    "selection_candidate_rows",
    "selection_pass_rows",
    "selected_bridge_rows",
    "selected_terminal_bridge_rows",
    "selected_source_anchored_zero_extension_stitch_rows",
    "selected_source_anchored_contained_terminal_extension_rows",
    "selected_low_novel_seed_pair_terminal_extension_rows",
    "selected_retained_terminal_target_zero_novel_bridge_rows",
    "selected_terminal_target_pair_supported_mate_bridge_rows",
    "selected_mate_terminal_zero_novel_extension_bridge_rows",
    "selected_singleton_mate_terminal_zero_novel_extension_bridge_rows",
    "selected_mate_terminal_pair_supported_extension_bridge_rows",
    "selected_short_gap_mate_terminal_pair_supported_extension_bridge_rows",
    "selected_low_novel_chained_mate_bridge_rows",
    "selected_zero_novel_terminal_mate_junction_bridge_rows",
    "selected_long_pair_supported_terminal_mate_gap_bridge_rows",
    "selected_long_terminal_mate_extension_bridge_rows",
    "selected_anchored_reverse_mate_zero_novel_terminal_extension_rows",
    "selected_paired_mate_chain_bridge_rows",
    "selected_zero_novel_mate_chain_order_bridge_rows",
    "selected_zero_novel_contained_mate_subpath_bridge_rows",
    "selected_zero_novel_contained_stitch_subpath_filtered_rows",
    "selected_high_sourcepair_paired_mate_chain_bridge_rows",
    "selected_seed_pair_mate_singleton_bridge_rows",
    "selected_low_novel_seed_pair_mate_singleton_bridge_rows",
    "selected_near_gap_pair_supported_mate_singleton_bridge_rows",
    "selected_tight_gap_pair_supported_mate_singleton_bridge_rows",
    "selected_terminal_boundary_extension_bases",
    "selected_added_bases",
    "selected_added_bases_filtered_rows",
    "selected_nonterminal_filtered_rows",
    "selected_terminal_source_filtered_rows",
    "selected_source_exact_boundary_pair_support_filtered_rows",
    "selected_target_mate_source_candidate_count_filtered_rows",
    "selected_target_mate_min_overlap_filtered_rows",
    "selected_source_target_seed_pair_support_filtered_rows",
    "selected_overlap_filtered_rows",
    "selected_gap_filtered_rows",
    "selected_terminal_boundary_filtered_rows",
    "selected_terminal_extension_bases_filtered_rows",
    "selected_terminal_gap_closed_filtered_rows",
    "selected_terminal_gap_overrun_filtered_rows",
    "selected_terminal_gap_remaining_filtered_rows",
    "selected_low_closure_high_novel_terminal_extension_filtered_rows",
    "selected_read_kmer_trim_required_filtered_rows",
    "selected_trim_filtered_rows",
    "selected_read_kmer_support_fraction_filtered_rows",
    "selected_read_kmer_unsupported_filtered_rows",
    "selected_read_internal_unsupported_filtered_rows",
    "selected_read_longest_unsupported_filtered_rows",
    "selected_terminal_extension_read_support_fraction_filtered_rows",
    "selected_terminal_extension_read_unsupported_filtered_rows",
    "selected_terminal_extension_carrier_duplicate_filtered_rows",
    "selected_paired_mate_chain_required_filtered_rows",
    "selected_zero_novel_mate_chain_order_required_filtered_rows",
    "selected_component_contained_filtered_rows",
    "selected_component_novel_required_filtered_rows",
    "selected_component_novel_min_filtered_rows",
    "selected_component_novel_fraction_filtered_rows",
    "selected_component_novel_pair_support_filtered_rows",
    "selected_component_novel_source_pair_support_filtered_rows",
    "selected_component_novel_filtered_rows",
    "selected_read_kmer_trimmed_rows",
    "selected_read_unsupported_island_trimmed_rows",
    "no_local_walk_rows",
    "ambiguous_rows",
    "state_limit_rows",
    "seed_too_short_rows",
    "fallback_local_walk_rows",
    "fallback_alternate_walk_rows",
    "fallback_alternate_target_suffix_supported_rows",
    "fallback_alternate_dual_suffix_supported_rows",
    "carrier_avoidance_candidate_rows",
    "carrier_avoidance_no_accepted_path_rows",
    "carrier_avoidance_accepted_path_rows",
    "carrier_avoidance_ambiguous_rows",
    "carrier_avoidance_rejected_paths",
    "dropped_component_records",
    "drop_selected_contained_terminal_records",
    "replay_records",
    "replay_bases",
    "walk_k",
    "min_edge_count",
    "ready_min_path_edge_count",
    "fallback_no_local_walk_k",
    "fallback_no_local_walk_min_source_target_seed_pair_support",
    "fallback_no_local_walk_min_source_exact_boundary_pair_support",
    "fallback_no_local_walk_max_terminal_gap_bases",
    "fallback_no_local_walk_min_chained_target_candidate_count",
    "fallback_no_local_walk_min_chained_target_overlap_bases",
    "fallback_no_local_walk_require_full_status_protein_support",
    "fallback_alternate_max_paths",
    "fallback_alternate_max_node_visits",
    "require_selected_terminal_bridge",
    "require_selected_terminal_source",
    "require_selected_terminal_boundary_extension",
    "require_selected_read_kmer_trim",
    "terminal_orientations",
    "terminal_record_filters",
    "selected_bridge_id_filters",
    "selected_bridge_id_filtered_rows",
    "min_selected_source_exact_boundary_pair_support",
    "min_selected_target_mate_source_candidate_count",
    "min_selected_target_mate_min_overlap_bases",
    "min_selected_source_target_seed_pair_support",
    "min_selected_overlap_equivalent_bases",
    "max_selected_gap_equivalent_bases",
    "min_selected_terminal_extension_bases",
    "min_selected_added_bases",
    "min_selected_terminal_gap_closed_fraction",
    "max_selected_terminal_gap_overrun_bases",
    "max_selected_terminal_gap_remaining_bases",
    "max_extension_bases",
    "mate_orientations",
    "require_safe",
    "scan_revcomp_reads",
    "selected_trim_left_bases",
    "selected_trim_right_bases",
    "selected_read_kmer_trim_k",
    "selected_read_kmer_trim_min_count",
    "selected_read_kmer_trim_ends",
    "selected_read_kmer_support_k",
    "selected_read_kmer_support_min_count",
    "min_selected_read_kmer_support_fraction",
    "max_selected_read_unsupported_kmers",
    "max_selected_read_internal_unsupported_base_spans",
    "max_selected_read_longest_unsupported_base_span_bases",
    "selected_read_unsupported_island_trim",
    "min_selected_terminal_extension_read_kmer_support_fraction",
    "max_selected_terminal_extension_read_unsupported_kmers",
    "avoid_selected_terminal_extension_carrier_duplicate",
    "carrier_avoidance_max_paths",
    "carrier_avoidance_max_node_visits",
    "reject_selected_terminal_extension_carrier_duplicate",
    "selected_component_kmer_k",
    "reject_selected_component_contained",
    "require_selected_component_novel_kmers",
    "min_selected_component_novel_kmers",
    "gapless_component_novel_max_gap_equivalent_bases",
    "gapless_min_selected_component_novel_kmers",
    "min_selected_component_novel_fraction",
    "min_selected_component_novel_pair_support",
    "min_selected_component_novel_pair_supported_kmers",
    "min_selected_component_novel_pair_supported_fraction",
    "min_selected_component_novel_source_pair_support",
    "min_selected_component_novel_source_pair_supported_kmers",
    "min_selected_component_novel_source_pair_supported_fraction",
    "min_selected_component_novel_target_pair_support",
    "allow_selected_source_anchored_zero_extension_stitch",
    "allow_selected_contained_terminal_boundary_extension",
    "allow_selected_low_novel_seed_pair_terminal_extension",
    "max_selected_low_novel_seed_pair_component_novel_kmers",
    "allow_selected_retained_terminal_target_zero_novel_bridge",
    "max_selected_retained_terminal_target_gap_bases",
    "min_selected_retained_terminal_target_exact_boundary_pair_support",
    "allow_selected_terminal_target_pair_supported_mate_bridge",
    "max_selected_terminal_target_pair_supported_mate_bridge_gap_bases",
    "max_selected_terminal_target_pair_supported_mate_bridge_component_novel_kmers",
    "min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_kmers",
    "min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_fraction",
    "min_selected_terminal_target_pair_supported_mate_bridge_target_exact_boundary_pair_support",
    "min_selected_terminal_target_pair_supported_mate_bridge_chained_source_overlap_bases",
    "allow_selected_mate_terminal_zero_novel_extension_bridge",
    "max_selected_mate_terminal_zero_novel_extension_gap_bases",
    "min_selected_mate_terminal_zero_novel_extension_bases",
    "min_selected_mate_terminal_zero_novel_extension_seed_pair_support",
    "min_selected_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support",
    "min_selected_mate_terminal_zero_novel_extension_chained_source_candidate_count",
    "min_selected_mate_terminal_zero_novel_extension_chained_overlap_bases",
    "allow_selected_singleton_mate_terminal_zero_novel_extension_bridge",
    "min_selected_singleton_mate_terminal_zero_novel_extension_seed_pair_support",
    "min_selected_singleton_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support",
    "min_selected_singleton_mate_terminal_zero_novel_extension_read_support_fraction",
    "max_selected_singleton_mate_terminal_zero_novel_extension_read_unsupported_kmers",
    "max_selected_singleton_mate_terminal_zero_novel_extension_read_internal_unsupported_base_spans",
    "max_selected_singleton_mate_terminal_zero_novel_extension_read_longest_unsupported_base_span_bases",
    "min_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_support_fraction",
    "max_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_unsupported_kmers",
    "allow_selected_mate_terminal_pair_supported_extension_bridge",
    "max_selected_mate_terminal_pair_supported_extension_gap_bases",
    "min_selected_mate_terminal_pair_supported_extension_bases",
    "min_selected_mate_terminal_pair_supported_extension_gap_closed_fraction",
    "min_selected_mate_terminal_pair_supported_extension_seed_pair_support",
    "min_selected_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support",
    "min_selected_mate_terminal_pair_supported_extension_chained_source_candidate_count",
    "min_selected_mate_terminal_pair_supported_extension_chained_source_overlap_bases",
    "max_selected_mate_terminal_pair_supported_extension_component_novel_kmers",
    "min_selected_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers",
    "min_selected_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction",
    "min_selected_mate_terminal_pair_supported_extension_read_support_fraction",
    "max_selected_mate_terminal_pair_supported_extension_read_unsupported_kmers",
    "max_selected_mate_terminal_pair_supported_extension_read_internal_unsupported_base_spans",
    "max_selected_mate_terminal_pair_supported_extension_read_longest_unsupported_base_span_bases",
    "min_selected_mate_terminal_pair_supported_extension_terminal_read_support_fraction",
    "max_selected_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers",
    "allow_selected_short_gap_mate_terminal_pair_supported_extension_bridge",
    "max_selected_short_gap_mate_terminal_pair_supported_extension_gap_bases",
    "min_selected_short_gap_mate_terminal_pair_supported_extension_bases",
    "max_selected_short_gap_mate_terminal_pair_supported_extension_bases",
    "min_selected_short_gap_mate_terminal_pair_supported_extension_gap_closed_fraction",
    "min_selected_short_gap_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support",
    "max_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_kmers",
    "min_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers",
    "min_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction",
    "min_selected_short_gap_mate_terminal_pair_supported_extension_read_support_fraction",
    "max_selected_short_gap_mate_terminal_pair_supported_extension_read_unsupported_kmers",
    "max_selected_short_gap_mate_terminal_pair_supported_extension_read_internal_unsupported_base_spans",
    "max_selected_short_gap_mate_terminal_pair_supported_extension_read_longest_unsupported_base_span_bases",
    "min_selected_short_gap_mate_terminal_pair_supported_extension_terminal_read_support_fraction",
    "max_selected_short_gap_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers",
    "allow_selected_low_novel_chained_mate_bridge",
    "max_selected_low_novel_chained_mate_bridge_gap_bases",
    "max_selected_low_novel_chained_mate_bridge_component_novel_kmers",
    "min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_kmers",
    "min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_fraction",
    "min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_kmers",
    "min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_fraction",
    "min_selected_low_novel_chained_mate_bridge_chained_source_candidate_count",
    "min_selected_low_novel_chained_mate_bridge_chained_overlap_bases",
    "allow_selected_zero_novel_terminal_mate_junction_bridge",
    "max_selected_zero_novel_terminal_mate_junction_gap_bases",
    "max_selected_zero_novel_terminal_mate_junction_terminal_source_gap_bases",
    "min_selected_zero_novel_terminal_mate_junction_source_exact_boundary_pair_support",
    "min_selected_zero_novel_terminal_mate_junction_target_exact_boundary_pair_support",
    "min_selected_zero_novel_terminal_mate_junction_source_target_seed_pair_support",
    "min_selected_zero_novel_terminal_mate_junction_chained_source_candidate_count",
    "min_selected_zero_novel_terminal_mate_junction_chained_overlap_bases",
    "allow_selected_long_pair_supported_terminal_mate_gap_bridge",
    "max_selected_long_pair_supported_terminal_mate_gap_bases",
    "min_selected_long_pair_supported_terminal_mate_source_exact_boundary_pair_support",
    "min_selected_long_pair_supported_terminal_mate_chained_target_candidate_count",
    "min_selected_long_pair_supported_terminal_mate_chained_target_overlap_bases",
    "min_selected_long_pair_supported_terminal_mate_component_novel_kmers",
    "max_selected_long_pair_supported_terminal_mate_component_novel_kmers",
    "min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_kmers",
    "min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_fraction",
    "min_selected_long_pair_supported_terminal_mate_read_support_fraction",
    "max_selected_long_pair_supported_terminal_mate_read_unsupported_kmers",
    "max_selected_long_pair_supported_terminal_mate_read_internal_unsupported_base_spans",
    "max_selected_long_pair_supported_terminal_mate_read_longest_unsupported_base_span_bases",
    "allow_selected_long_terminal_mate_extension_bridge",
    "min_selected_long_terminal_mate_extension_bases",
    "min_selected_long_terminal_mate_extension_gap_closed_fraction",
    "max_selected_long_terminal_mate_extension_gap_bases",
    "max_selected_long_terminal_mate_extension_component_novel_kmers",
    "min_selected_long_terminal_mate_extension_component_novel_pair_supported_fraction",
    "min_selected_long_terminal_mate_extension_component_novel_source_pair_supported_fraction",
    "min_selected_long_terminal_mate_extension_component_novel_target_pair_supported_fraction",
    "min_selected_long_terminal_mate_extension_component_novel_dual_seed_pair_supported_fraction",
    "reject_selected_reverse_mate_zero_novel_long_extension",
    "reject_selected_reverse_mate_zero_novel_terminal_bridge",
    "allow_selected_anchored_reverse_mate_zero_novel_terminal_extension",
    "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_bases",
    "max_selected_anchored_reverse_mate_zero_novel_terminal_extension_gap_bases",
    "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_source_exact_boundary_pair_support",
    "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_seed_pair_support",
    "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_candidate_count",
    "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_overlap_bases",
    "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_read_support_fraction",
    "max_selected_anchored_reverse_mate_zero_novel_terminal_extension_read_unsupported_kmers",
    "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_terminal_read_support_fraction",
    "max_selected_anchored_reverse_mate_zero_novel_terminal_extension_terminal_read_unsupported_kmers",
    "reject_selected_terminal_source_reverse_mate_unpaired_novel_bridge",
    "reject_selected_low_closure_high_novel_terminal_extension",
    "min_selected_low_closure_high_novel_terminal_gap_closed_fraction",
    "max_selected_low_closure_high_novel_terminal_component_novel_fraction",
    "min_selected_long_terminal_mate_extension_source_exact_boundary_pair_support",
    "min_selected_long_terminal_mate_extension_seed_pair_support",
    "min_selected_long_terminal_mate_extension_chained_target_candidate_count",
    "min_selected_long_terminal_mate_extension_chained_target_overlap_bases",
    "allow_selected_paired_mate_chain_bridge",
    "min_selected_paired_mate_chain_total_source_candidate_count",
    "min_selected_paired_mate_chain_max_overlap_bases",
    "max_selected_paired_mate_chain_gap_bases",
    "max_selected_paired_mate_chain_path_edge_count",
    "max_selected_paired_mate_chain_single_source_pair_supported_kmers",
    "min_selected_paired_mate_chain_component_novel_pair_supported_kmers",
    "min_selected_paired_mate_chain_component_novel_pair_supported_fraction",
    "require_selected_paired_mate_chain_bridge",
    "allow_selected_zero_novel_mate_chain_order_bridge",
    "require_selected_zero_novel_mate_chain_order_bridge",
    "max_selected_zero_novel_mate_chain_order_gap_bases",
    "min_selected_zero_novel_mate_chain_order_overlap_bases",
    "min_selected_zero_novel_mate_chain_order_chained_source_candidate_count",
    "min_selected_zero_novel_mate_chain_order_chained_overlap_bases",
    "allow_selected_zero_novel_contained_mate_subpath_bridge",
    "min_selected_zero_novel_contained_mate_subpath_gap_bases",
    "max_selected_zero_novel_contained_mate_subpath_gap_bases",
    "min_selected_zero_novel_contained_mate_subpath_bases",
    "min_selected_zero_novel_contained_mate_subpath_path_edge_count",
    "min_selected_zero_novel_contained_mate_subpath_containing_record_count",
    "reject_selected_zero_novel_contained_stitch_subpaths",
    "allow_selected_high_sourcepair_paired_mate_chain_bridge",
    "min_selected_high_sourcepair_paired_mate_chain_total_source_candidate_count",
    "min_selected_high_sourcepair_paired_mate_chain_min_overlap_bases",
    "max_selected_high_sourcepair_paired_mate_chain_component_novel_kmers",
    "min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_kmers",
    "min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_fraction",
    "min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_kmers",
    "min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_fraction",
    "allow_selected_seed_pair_mate_singleton_bridge",
    "min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers",
    "min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction",
    "allow_selected_low_novel_seed_pair_mate_singleton_bridge",
    "max_selected_low_novel_seed_pair_mate_singleton_component_novel_kmers",
    "min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_kmers",
    "min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_fraction",
    "min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers",
    "min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction",
    "allow_selected_near_gap_pair_supported_mate_singleton_bridge",
    "max_selected_near_gap_pair_supported_mate_singleton_gap_bases",
    "max_selected_near_gap_pair_supported_mate_singleton_component_novel_kmers",
    "min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers",
    "min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction",
    "allow_selected_tight_gap_pair_supported_mate_singleton_bridge",
    "max_selected_tight_gap_pair_supported_mate_singleton_gap_bases",
    "max_selected_tight_gap_pair_supported_mate_singleton_component_novel_kmers",
    "min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers",
    "min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction",
    "max_selected_component_novel_kmers",
    "swissprot_candidate_records",
    "swissprot_protein_classes",
    "swissprot_min_top_query_cover_fraction",
    "protein_fallback_min_source_target_seed_pair_support",
    "protein_fallback_min_terminal_exact_boundary_pair_support",
    "protein_fallback_max_terminal_gap_bases",
    "terminal_pair_windows",
    "component_fasta",
    "mate_chains",
    "left_reads",
    "right_reads",
    "out",
    "selected_out",
    "fasta_out",
    "drop_list_out",
    "replay_out",
]

PARTIAL_TO_FULL_SELECTION_PRESETS = {
    "degraded-terminal-mate-graph-retain-v1": {
        "terminal_orientations": "plus",
        "mate_orientations": "both",
        "require_safe": False,
        "require_selected_terminal_bridge": True,
        "min_selected_source_target_seed_pair_support": 1,
        "min_selected_read_kmer_support_fraction": 1.0,
        "max_selected_read_unsupported_kmers": 0,
        "selected_read_kmer_support_k": 25,
        "selected_read_kmer_support_min_count": 1,
        "selected_component_kmer_k": 25,
        "allow_selected_retained_terminal_target_zero_novel_bridge": True,
        "allow_selected_terminal_target_pair_supported_mate_bridge": True,
        "allow_selected_mate_terminal_zero_novel_extension_bridge": True,
        "allow_selected_mate_terminal_pair_supported_extension_bridge": True,
        "allow_selected_short_gap_mate_terminal_pair_supported_extension_bridge": True,
        "allow_selected_zero_novel_terminal_mate_junction_bridge": True,
        "allow_selected_paired_mate_chain_bridge": True,
        "allow_selected_zero_novel_mate_chain_order_bridge": True,
        "allow_selected_zero_novel_contained_mate_subpath_bridge": True,
        "reject_selected_reverse_mate_zero_novel_terminal_bridge": True,
        "reject_selected_terminal_source_reverse_mate_unpaired_novel_bridge": True,
        "drop_terminal_records": False,
        "drop_selected_contained_terminal_records": False,
    },
    "degraded-terminal-mate-contained-order-v1": {
        "terminal_orientations": "plus",
        "mate_orientations": "both",
        "require_safe": False,
        "require_selected_terminal_bridge": True,
        "min_selected_read_kmer_support_fraction": 1.0,
        "max_selected_read_unsupported_kmers": 0,
        "selected_read_kmer_support_k": 25,
        "selected_read_kmer_support_min_count": 1,
        "selected_component_kmer_k": 25,
        "allow_selected_zero_novel_mate_chain_order_bridge": True,
        "require_selected_zero_novel_mate_chain_order_bridge": True,
        "drop_terminal_records": False,
        "drop_selected_contained_terminal_records": False,
    },
    "degraded-terminal-mate-pair-supported-chain-v1": {
        "terminal_orientations": "plus",
        "mate_orientations": "both",
        "require_safe": False,
        "require_selected_terminal_bridge": True,
        "min_selected_read_kmer_support_fraction": 1.0,
        "max_selected_read_unsupported_kmers": 0,
        "selected_read_kmer_support_k": 25,
        "selected_read_kmer_support_min_count": 1,
        "selected_component_kmer_k": 25,
        "allow_selected_paired_mate_chain_bridge": True,
        "require_selected_paired_mate_chain_bridge": True,
        "max_selected_paired_mate_chain_gap_bases": 80,
        "max_selected_paired_mate_chain_path_edge_count": 2,
        "max_selected_paired_mate_chain_single_source_pair_supported_kmers": 0,
        "min_selected_paired_mate_chain_component_novel_pair_supported_kmers": 30,
        "min_selected_paired_mate_chain_component_novel_pair_supported_fraction": 0.5,
        "drop_terminal_records": False,
        "drop_selected_contained_terminal_records": False,
    },
    "degraded-terminal-mate-overlap-closed-pair-chain-v1": {
        "terminal_orientations": "plus",
        "mate_orientations": "both",
        "require_safe": False,
        "require_selected_terminal_bridge": True,
        "min_selected_read_kmer_support_fraction": 1.0,
        "max_selected_read_unsupported_kmers": 0,
        "selected_read_kmer_support_k": 25,
        "selected_read_kmer_support_min_count": 1,
        "selected_component_kmer_k": 25,
        "allow_selected_paired_mate_chain_bridge": True,
        "require_selected_paired_mate_chain_bridge": True,
        "max_selected_paired_mate_chain_gap_bases": 0,
        "max_selected_paired_mate_chain_path_edge_count": 2,
        "max_selected_paired_mate_chain_single_source_pair_supported_kmers": 0,
        "min_selected_paired_mate_chain_component_novel_pair_supported_kmers": 7,
        "min_selected_paired_mate_chain_component_novel_pair_supported_fraction": 0.3,
        "drop_terminal_records": False,
        "drop_selected_contained_terminal_records": False,
    },
}


@dataclass(frozen=True)
class Segment:
    kind: str
    record: str
    component_record: str
    seq: str
    terminal_sides: str
    label: str
    gene_id: str
    transcripts: str
    guard_roles: str
    terminal_pair_support: str = "0"
    terminal_exact_boundary_pair_support: str = "0"
    terminal_supported_window_count: str = "0"
    terminal_gap_bases: str = "0"
    terminal_anchor_bases: str = "0"
    mate_status: str = ""
    mate_source_candidate_count: str = "0"
    mate_min_overlap_bases: str = "0"
    swissprot_protein_guidance_class: str = ""
    swissprot_top_query_cover_fraction: str = "0"
    swissprot_top_bitscore: str = ""
    swissprot_top_accession: str = ""
    swissprot_mate_chain_full_status: str = ""


@dataclass(frozen=True)
class OrientedSegment:
    segment: Segment
    orientation: str
    seq: str


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--terminal-pair-windows", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--mate-chains", required=True, type=Path)
    parser.add_argument("--mate-chain-fasta", required=True, type=Path)
    parser.add_argument(
        "--swissprot-candidate-records",
        action="append",
        default=[],
        help=(
            "Swiss-Prot candidate calibration records TSV as LABEL=PATH or PATH; "
            "record_id rows are joined to mate-chain source/target records"
        ),
    )
    parser.add_argument(
        "--swissprot-protein-class",
        action="append",
        default=[],
        help=(
            "protein_guidance_class treated as protein-supported; repeatable. "
            "Defaults to strong_unique"
        ),
    )
    parser.add_argument(
        "--swissprot-min-top-query-cover-fraction",
        type=float,
        default=0.0,
        help="minimum top-query coverage for bridge protein-supported counters",
    )
    parser.add_argument(
        "--protein-fallback-min-source-target-seed-pair-support",
        type=int,
        default=1,
        help=(
            "minimum source-target read-pair seed support required before a "
            "Swiss-Prot full-status no-local-walk row is marked protein-fallback eligible"
        ),
    )
    parser.add_argument(
        "--protein-fallback-min-terminal-exact-boundary-pair-support",
        type=int,
        default=1,
        help=(
            "minimum terminal exact-boundary pair support required before a "
            "Swiss-Prot full-status no-local-walk row is marked protein-fallback eligible"
        ),
    )
    parser.add_argument(
        "--protein-fallback-max-terminal-gap-bases",
        type=int,
        default=200,
        help=(
            "maximum source terminal gap allowed before a Swiss-Prot "
            "full-status no-local-walk row is marked protein-fallback eligible"
        ),
    )
    parser.add_argument(
        "--partial-to-full-selection-preset",
        choices=["none", *PARTIAL_TO_FULL_SELECTION_PRESETS],
        default="none",
        help=(
            "apply a named partial-to-full terminal/mate bridge selection profile; "
            "explicit lower-level flags can still be used without a preset"
        ),
    )
    parser.add_argument("--label")
    parser.add_argument("--side", choices=["left", "right", "both"], default="both")
    parser.add_argument(
        "--terminal-record",
        action="append",
        default=[],
        help="only use terminal pair-window rows for this terminal record; repeatable",
    )
    parser.add_argument(
        "--selected-bridge-id",
        action="append",
        default=[],
        help=(
            "only materialize selected bridge candidate IDs; repeatable. All "
            "candidate rows are still written to --out for diagnostics"
        ),
    )
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--walk-k", type=int, default=17)
    parser.add_argument("--min-edge-count", type=int, default=1)
    parser.add_argument("--ready-min-path-edge-count", type=int, default=1)
    parser.add_argument(
        "--fallback-no-local-walk-k",
        type=int,
        default=None,
        help=(
            "optional smaller k used only to retry terminal-to-mate no-local-walk "
            "pairs that have strong seed-pair and terminal-boundary evidence"
        ),
    )
    parser.add_argument(
        "--fallback-no-local-walk-min-source-target-seed-pair-support",
        type=int,
        default=2,
        help="minimum original-k seed-pair support before the fallback walk is tried",
    )
    parser.add_argument(
        "--fallback-no-local-walk-min-source-exact-boundary-pair-support",
        type=int,
        default=2,
        help="minimum source terminal exact-boundary support before fallback walk",
    )
    parser.add_argument(
        "--fallback-no-local-walk-max-terminal-gap-bases",
        type=int,
        default=200,
        help="maximum source terminal gap for fallback no-local-walk retries",
    )
    parser.add_argument(
        "--fallback-no-local-walk-min-chained-target-candidate-count",
        type=int,
        default=3,
        help="minimum source-candidate count for chained mate fallback targets",
    )
    parser.add_argument(
        "--fallback-no-local-walk-min-chained-target-overlap-bases",
        type=int,
        default=50,
        help="minimum chained mate overlap for fallback no-local-walk targets",
    )
    parser.add_argument(
        "--fallback-no-local-walk-require-full-status-protein-support",
        action="store_true",
        help=(
            "only try the low-k no-local-walk fallback when either endpoint has "
            "Swiss-Prot-supported full-status mate-chain evidence"
        ),
    )
    parser.add_argument(
        "--fallback-alternate-max-paths",
        type=int,
        default=0,
        help=(
            "when positive, enumerate additional fallback local walks and report "
            "the best read-pair supported alternate path diagnostics"
        ),
    )
    parser.add_argument(
        "--fallback-alternate-max-node-visits",
        type=int,
        default=8,
        help=(
            "maximum alternate fallback path prefixes retained per graph node "
            "while collecting alternate path diagnostics"
        ),
    )
    parser.add_argument(
        "--require-selected-terminal-bridge",
        action="store_true",
        help="only select materialization rows that join a terminal segment to a mate segment",
    )
    parser.add_argument(
        "--require-selected-terminal-source",
        action="store_true",
        help="only select materialization rows whose source segment is a terminal record",
    )
    parser.add_argument(
        "--min-selected-source-exact-boundary-pair-support",
        type=int,
        help=(
            "minimum exact terminal-boundary pair support required on the source "
            "segment before a selected bridge can be materialized"
        ),
    )
    parser.add_argument(
        "--min-selected-target-mate-source-candidate-count",
        type=int,
        help=(
            "minimum number of mate-read source candidates required on the target "
            "mate segment before a selected bridge can be materialized"
        ),
    )
    parser.add_argument(
        "--min-selected-target-mate-min-overlap-bases",
        type=int,
        help=(
            "minimum reciprocal-best overlap inside the target mate chain required "
            "before a selected bridge can be materialized"
        ),
    )
    parser.add_argument(
        "--min-selected-source-target-seed-pair-support",
        type=int,
        help=(
            "minimum number of read pairs with one mate supporting the source "
            "walk seed and the other supporting the target walk seed before a "
            "selected bridge can be materialized"
        ),
    )
    parser.add_argument(
        "--require-selected-terminal-boundary-extension",
        action="store_true",
        help=(
            "only select terminal bridges whose emitted forward sequence moves the "
            "terminal boundary for the terminal side"
        ),
    )
    parser.add_argument(
        "--min-selected-overlap-equivalent-bases",
        type=int,
        default=0,
        help="minimum overlap-equivalent bases required before a ready bridge can be selected",
    )
    parser.add_argument(
        "--max-selected-gap-equivalent-bases",
        type=int,
        help="maximum gap-equivalent bases allowed before a ready bridge can be selected",
    )
    parser.add_argument(
        "--min-selected-terminal-extension-bases",
        type=int,
        help=(
            "minimum newly added terminal-extension bases required before a "
            "ready bridge can be selected"
        ),
    )
    parser.add_argument(
        "--min-selected-added-bases",
        type=int,
        help=(
            "minimum effective bases added by the materialized bridge before a "
            "ready bridge can be selected"
        ),
    )
    parser.add_argument(
        "--min-selected-terminal-gap-closed-fraction",
        type=float,
        help=(
            "minimum fraction of the source terminal gap closed by the selected "
            "terminal extension before a ready bridge can be selected"
        ),
    )
    parser.add_argument(
        "--max-selected-terminal-gap-overrun-bases",
        type=int,
        help=(
            "maximum bases by which the selected terminal extension may exceed "
            "the source terminal gap before a ready bridge can be selected"
        ),
    )
    parser.add_argument(
        "--max-selected-terminal-gap-remaining-bases",
        type=int,
        help=(
            "maximum source terminal gap bases allowed to remain after the "
            "selected terminal extension before a ready bridge can be selected"
        ),
    )
    parser.add_argument("--max-extension-bases", type=int, default=80)
    parser.add_argument(
        "--selected-trim-left-bases",
        type=int,
        default=0,
        help="trim this many bases from the left end of selected bridge materializations",
    )
    parser.add_argument(
        "--selected-trim-right-bases",
        type=int,
        default=0,
        help="trim this many bases from the right end of selected bridge materializations",
    )
    parser.add_argument(
        "--selected-read-kmer-trim-k",
        type=int,
        default=25,
        help="k-mer size for optional read-support end trimming of selected bridges",
    )
    parser.add_argument(
        "--selected-read-kmer-trim-min-count",
        type=int,
        default=0,
        help=(
            "when positive, trim selected bridge ends until the first/last "
            "canonical read k-mer has at least this count"
        ),
    )
    parser.add_argument(
        "--selected-read-kmer-trim-ends",
        choices=["left", "right", "both"],
        default="both",
        help="which selected bridge ends can be trimmed by read-kmer support",
    )
    parser.add_argument(
        "--require-selected-read-kmer-trim",
        action="store_true",
        help="only select rows where optional read-kmer trimming removes at least one base",
    )
    parser.add_argument(
        "--selected-read-kmer-support-k",
        type=int,
        default=25,
        help="k-mer size used to measure read support across selected bridge candidates",
    )
    parser.add_argument(
        "--selected-read-kmer-support-min-count",
        type=int,
        default=1,
        help="minimum canonical read k-mer count required to mark a selected bridge k-mer supported",
    )
    parser.add_argument(
        "--min-selected-read-kmer-support-fraction",
        type=float,
        help="minimum fraction of selected bridge k-mers that must be read-supported",
    )
    parser.add_argument(
        "--max-selected-read-unsupported-kmers",
        type=int,
        help="maximum read-unsupported k-mers allowed in a selected bridge candidate",
    )
    parser.add_argument(
        "--max-selected-read-internal-unsupported-base-spans",
        type=int,
        help=(
            "maximum internal base spans covered by read-unsupported k-mers "
            "allowed in a selected bridge candidate"
        ),
    )
    parser.add_argument(
        "--max-selected-read-longest-unsupported-base-span-bases",
        type=int,
        help=(
            "maximum length of any base span covered by read-unsupported k-mers "
            "allowed in a selected bridge candidate"
        ),
    )
    parser.add_argument(
        "--selected-read-unsupported-island-trim",
        choices=["none", "terminal-extension"],
        default="none",
        help=(
            "optionally trim selected bridges at the first read-unsupported "
            "island inside the newly added terminal-extension sequence"
        ),
    )
    parser.add_argument(
        "--min-selected-terminal-extension-read-kmer-support-fraction",
        type=float,
        help=(
            "minimum read-kmer support fraction across the newly added "
            "terminal-extension sequence after selected trimming"
        ),
    )
    parser.add_argument(
        "--max-selected-terminal-extension-read-unsupported-kmers",
        type=int,
        help=(
            "maximum read-unsupported k-mers allowed across the newly added "
            "terminal-extension sequence after selected trimming"
        ),
    )
    parser.add_argument(
        "--reject-selected-terminal-extension-carrier-duplicate",
        action="store_true",
        help=(
            "reject selected terminal extensions whose newly added terminal "
            "sequence is already present in an existing containing component branch"
        ),
    )
    parser.add_argument(
        "--avoid-selected-terminal-extension-carrier-duplicate",
        action="store_true",
        help=(
            "when the first local walk copies an existing carrier branch, enumerate "
            "alternate local walks and keep a unique non-carrier selected path"
        ),
    )
    parser.add_argument(
        "--carrier-avoidance-max-paths",
        type=int,
        default=24,
        help="maximum local-walk paths to enumerate while searching past carrier copies",
    )
    parser.add_argument(
        "--carrier-avoidance-max-node-visits",
        type=int,
        default=4,
        help=(
            "maximum alternate path prefixes retained per graph node during "
            "carrier-copy avoidance traversal"
        ),
    )
    parser.add_argument(
        "--selected-component-kmer-k",
        type=int,
        default=25,
        help="k-mer size used to measure selected bridge novelty versus component records",
    )
    parser.add_argument(
        "--reject-selected-component-contained",
        action="store_true",
        help="reject selected bridge candidates already contained in an input component record",
    )
    parser.add_argument(
        "--require-selected-component-novel-kmers",
        action="store_true",
        help="only select bridge candidates with at least one k-mer absent from input components",
    )
    parser.add_argument(
        "--min-selected-component-novel-kmers",
        type=int,
        help=(
            "minimum component-novel k-mers required in a selected bridge "
            "candidate"
        ),
    )
    parser.add_argument(
        "--gapless-component-novel-max-gap-equivalent-bases",
        type=int,
        help=(
            "when set, allow a separate component-novel k-mer floor for "
            "selected bridge candidates with gap-equivalent bases at or below "
            "this value"
        ),
    )
    parser.add_argument(
        "--gapless-min-selected-component-novel-kmers",
        type=int,
        help=(
            "component-novel k-mer floor used for gapless/near-gapless selected "
            "bridge candidates; requires "
            "--gapless-component-novel-max-gap-equivalent-bases"
        ),
    )
    parser.add_argument(
        "--min-selected-component-novel-fraction",
        type=float,
        help=(
            "minimum fraction of selected bridge k-mers absent from input "
            "components before a bridge can be selected"
        ),
    )
    parser.add_argument(
        "--min-selected-component-novel-pair-support",
        type=int,
        default=2,
        help=(
            "minimum distinct read pairs required for a component-novel k-mer "
            "to count as pair-supported"
        ),
    )
    parser.add_argument(
        "--min-selected-component-novel-pair-supported-kmers",
        type=int,
        help=(
            "minimum number of component-novel k-mers in a selected bridge "
            "that must have distinct read-pair support"
        ),
    )
    parser.add_argument(
        "--min-selected-component-novel-pair-supported-fraction",
        type=float,
        help=(
            "minimum fraction of component-novel k-mers in a selected bridge "
            "that must have distinct read-pair support"
        ),
    )
    parser.add_argument(
        "--min-selected-component-novel-source-pair-support",
        type=int,
        default=2,
        help=(
            "minimum distinct read pairs with one mate supporting the source "
            "walk seed and the other mate supporting a component-novel k-mer "
            "for that k-mer to count as source-pair-supported"
        ),
    )
    parser.add_argument(
        "--min-selected-component-novel-source-pair-supported-kmers",
        type=int,
        help=(
            "minimum number of component-novel k-mers in a selected bridge "
            "that must have source-anchored read-pair support"
        ),
    )
    parser.add_argument(
        "--min-selected-component-novel-source-pair-supported-fraction",
        type=float,
        help=(
            "minimum fraction of component-novel k-mers in a selected bridge "
            "that must have source-anchored read-pair support"
        ),
    )
    parser.add_argument(
        "--min-selected-component-novel-target-pair-support",
        type=int,
        default=2,
        help=(
            "minimum distinct read pairs with one mate supporting the target "
            "walk seed and the other mate supporting a component-novel k-mer "
            "for that k-mer to count as target-pair-supported"
        ),
    )
    parser.add_argument(
        "--allow-selected-source-anchored-zero-extension-stitch",
        action="store_true",
        help=(
            "allow a zero terminal-extension terminal-to-mate stitch to satisfy "
            "source-target seed, terminal-extension, and max component-novel "
            "selection gates when its component-novel sequence has the configured "
            "ordinary and source-anchored read-pair support"
        ),
    )
    parser.add_argument(
        "--allow-selected-contained-terminal-boundary-extension",
        action="store_true",
        help=(
            "for selected bridges whose terminal record is contained in the "
            "materialized sequence but has ambiguous terminal sides, use the "
            "longer contained prefix/suffix overhang as terminal-extension "
            "evidence"
        ),
    )
    parser.add_argument(
        "--allow-selected-low-novel-seed-pair-terminal-extension",
        action="store_true",
        help=(
            "allow a singleton target-mate terminal extension to bypass target "
            "mate chain-overlap and component-novel pair-support gates when it "
            "has source-target seed-pair support and only a very small number "
            "of component-novel k-mers; the whole bridge and terminal extension "
            "must have zero read-unsupported k-mers"
        ),
    )
    parser.add_argument(
        "--max-selected-low-novel-seed-pair-component-novel-kmers",
        type=int,
        default=1,
        help=(
            "maximum component-novel k-mers allowed by "
            "--allow-selected-low-novel-seed-pair-terminal-extension"
        ),
    )
    parser.add_argument(
        "--allow-selected-retained-terminal-target-zero-novel-bridge",
        action="store_true",
        help=(
            "allow a mate-to-terminal bridge with zero component-novel k-mers "
            "and perfect read-kmer support to bypass terminal-source and "
            "terminal-extension gates only when selected contained terminal "
            "records are retained in the replay"
        ),
    )
    parser.add_argument(
        "--max-selected-retained-terminal-target-gap-bases",
        type=int,
        default=1,
        help=(
            "maximum target terminal gap bases allowed by "
            "--allow-selected-retained-terminal-target-zero-novel-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-retained-terminal-target-exact-boundary-pair-support",
        type=int,
        default=1,
        help=(
            "minimum exact-boundary read-pair support required on the retained "
            "target terminal record"
        ),
    )
    parser.add_argument(
        "--allow-selected-terminal-target-pair-supported-mate-bridge",
        action="store_true",
        help=(
            "allow a mate-to-terminal bridge to bypass terminal-source and "
            "terminal-extension gates only when the terminal record is retained "
            "and all low-novel component-novel k-mers are read-pair supported"
        ),
    )
    parser.add_argument(
        "--max-selected-terminal-target-pair-supported-mate-bridge-gap-bases",
        type=int,
        default=30,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-terminal-target-pair-supported-mate-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-terminal-target-pair-supported-mate-bridge-component-novel-kmers",
        type=int,
        default=15,
        help=(
            "maximum component-novel k-mers allowed by "
            "--allow-selected-terminal-target-pair-supported-mate-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-terminal-target-pair-supported-mate-bridge-component-novel-pair-supported-kmers",
        type=int,
        default=9,
        help=(
            "minimum pair-supported component-novel k-mers required by "
            "--allow-selected-terminal-target-pair-supported-mate-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-terminal-target-pair-supported-mate-bridge-component-novel-pair-supported-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum pair-supported component-novel k-mer fraction required by "
            "--allow-selected-terminal-target-pair-supported-mate-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-terminal-target-pair-supported-mate-bridge-target-exact-boundary-pair-support",
        type=int,
        default=1,
        help=(
            "minimum exact-boundary pair support required on the retained target "
            "terminal record"
        ),
    )
    parser.add_argument(
        "--min-selected-terminal-target-pair-supported-mate-bridge-chained-source-overlap-bases",
        type=int,
        default=60,
        help=(
            "minimum source mate-chain overlap required when the source mate is "
            "already chained"
        ),
    )
    parser.add_argument(
        "--allow-selected-mate-terminal-zero-novel-extension-bridge",
        action="store_true",
        help=(
            "allow a mate-to-terminal bridge to bypass terminal-source and "
            "component-novel gates when it extends a terminal record using only "
            "existing component k-mers, exact terminal-boundary pair support, "
            "and a chained mate source"
        ),
    )
    parser.add_argument(
        "--max-selected-mate-terminal-zero-novel-extension-gap-bases",
        type=int,
        default=100,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-zero-novel-extension-bases",
        type=int,
        default=50,
        help=(
            "minimum terminal-extension bases required by "
            "--allow-selected-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-zero-novel-extension-seed-pair-support",
        type=int,
        default=2,
        help=(
            "minimum source-target seed-pair support required by "
            "--allow-selected-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-zero-novel-extension-target-exact-boundary-pair-support",
        type=int,
        default=2,
        help=(
            "minimum exact-boundary pair support on the terminal target "
            "required by --allow-selected-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-zero-novel-extension-chained-source-candidate-count",
        type=int,
        default=3,
        help=(
            "minimum source-candidate count on the chained mate source required "
            "by --allow-selected-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-zero-novel-extension-chained-overlap-bases",
        type=int,
        default=50,
        help=(
            "minimum chained mate overlap required by "
            "--allow-selected-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-singleton-mate-terminal-zero-novel-extension-bridge",
        action="store_true",
        help=(
            "allow a mate-to-terminal zero-novel extension to use a singleton "
            "mate source when the terminal target has strong exact-boundary "
            "pair support and the bridge has only a short read-unsupported "
            "island"
        ),
    )
    parser.add_argument(
        "--min-selected-singleton-mate-terminal-zero-novel-extension-seed-pair-support",
        type=int,
        default=1,
        help=(
            "minimum source-target seed-pair support required by "
            "--allow-selected-singleton-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-singleton-mate-terminal-zero-novel-extension-target-exact-boundary-pair-support",
        type=int,
        default=4,
        help=(
            "minimum target terminal exact-boundary pair support required by "
            "--allow-selected-singleton-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-singleton-mate-terminal-zero-novel-extension-read-support-fraction",
        type=float,
        default=0.98,
        help=(
            "minimum whole-bridge read-kmer support fraction required by "
            "--allow-selected-singleton-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-singleton-mate-terminal-zero-novel-extension-read-unsupported-kmers",
        type=int,
        default=9,
        help=(
            "maximum whole-bridge read-unsupported k-mers allowed by "
            "--allow-selected-singleton-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-singleton-mate-terminal-zero-novel-extension-read-internal-unsupported-base-spans",
        type=int,
        default=1,
        help=(
            "maximum whole-bridge internal unsupported base spans allowed by "
            "--allow-selected-singleton-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-singleton-mate-terminal-zero-novel-extension-read-longest-unsupported-base-span-bases",
        type=int,
        default=40,
        help=(
            "maximum whole-bridge longest unsupported base span allowed by "
            "--allow-selected-singleton-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-singleton-mate-terminal-zero-novel-extension-terminal-read-support-fraction",
        type=float,
        default=0.93,
        help=(
            "minimum terminal-extension read-kmer support fraction required by "
            "--allow-selected-singleton-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-singleton-mate-terminal-zero-novel-extension-terminal-read-unsupported-kmers",
        type=int,
        default=9,
        help=(
            "maximum terminal-extension read-unsupported k-mers allowed by "
            "--allow-selected-singleton-mate-terminal-zero-novel-extension-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-mate-terminal-pair-supported-extension-bridge",
        action="store_true",
        help=(
            "allow a mate-to-terminal extension bridge with component-novel "
            "sequence only when the terminal target has boundary-pair support, "
            "the mate source is unique or chained, and the novel k-mers are "
            "ordinary read-pair supported"
        ),
    )
    parser.add_argument(
        "--max-selected-mate-terminal-pair-supported-extension-gap-bases",
        type=int,
        default=80,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-pair-supported-extension-bases",
        type=int,
        default=120,
        help=(
            "minimum terminal-extension bases required by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-pair-supported-extension-gap-closed-fraction",
        type=float,
        default=0.1,
        help=(
            "minimum terminal gap-closed fraction required by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-pair-supported-extension-seed-pair-support",
        type=int,
        default=1,
        help=(
            "minimum source-target seed-pair support required by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-pair-supported-extension-target-exact-boundary-pair-support",
        type=int,
        default=2,
        help=(
            "minimum target terminal exact-boundary pair support required by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-pair-supported-extension-chained-source-candidate-count",
        type=int,
        default=3,
        help=(
            "minimum source-candidate count for a chained mate source required "
            "by --allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-pair-supported-extension-chained-source-overlap-bases",
        type=int,
        default=30,
        help=(
            "minimum chained mate-source overlap required by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-mate-terminal-pair-supported-extension-component-novel-kmers",
        type=int,
        default=180,
        help=(
            "maximum component-novel k-mers allowed by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-pair-supported-extension-component-novel-pair-supported-kmers",
        type=int,
        default=60,
        help=(
            "minimum ordinary pair-supported component-novel k-mers required "
            "by --allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-pair-supported-extension-component-novel-pair-supported-fraction",
        type=float,
        default=0.45,
        help=(
            "minimum ordinary pair-supported component-novel fraction required "
            "by --allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-pair-supported-extension-read-support-fraction",
        type=float,
        default=0.98,
        help=(
            "minimum whole-bridge read-kmer support fraction required by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-mate-terminal-pair-supported-extension-read-unsupported-kmers",
        type=int,
        default=4,
        help=(
            "maximum whole-bridge read-unsupported k-mers allowed by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-mate-terminal-pair-supported-extension-read-internal-unsupported-base-spans",
        type=int,
        default=1,
        help=(
            "maximum whole-bridge internal unsupported base spans allowed by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-mate-terminal-pair-supported-extension-read-longest-unsupported-base-span-bases",
        type=int,
        default=30,
        help=(
            "maximum whole-bridge longest unsupported base span allowed by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-mate-terminal-pair-supported-extension-terminal-read-support-fraction",
        type=float,
        default=0.96,
        help=(
            "minimum terminal-extension read-kmer support fraction required by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-mate-terminal-pair-supported-extension-terminal-read-unsupported-kmers",
        type=int,
        default=4,
        help=(
            "maximum terminal-extension read-unsupported k-mers allowed by "
            "--allow-selected-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge",
        action="store_true",
        help=(
            "allow a short-gap mate-to-terminal extension bridge without "
            "source-target seed-pair support only when the extension has "
            "complete terminal read support and strong ordinary read-pair "
            "support over component-novel k-mers"
        ),
    )
    parser.add_argument(
        "--max-selected-short-gap-mate-terminal-pair-supported-extension-gap-bases",
        type=int,
        default=5,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-short-gap-mate-terminal-pair-supported-extension-bases",
        type=int,
        default=70,
        help=(
            "minimum terminal-extension bases required by "
            "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-short-gap-mate-terminal-pair-supported-extension-bases",
        type=int,
        default=119,
        help=(
            "maximum terminal-extension bases allowed by "
            "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-short-gap-mate-terminal-pair-supported-extension-gap-closed-fraction",
        type=float,
        default=0.03,
        help=(
            "minimum terminal gap-closed fraction required by "
            "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-short-gap-mate-terminal-pair-supported-extension-target-exact-boundary-pair-support",
        type=int,
        default=2,
        help=(
            "minimum target terminal exact-boundary pair support required by "
            "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-short-gap-mate-terminal-pair-supported-extension-component-novel-kmers",
        type=int,
        default=90,
        help=(
            "maximum component-novel k-mers allowed by "
            "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-short-gap-mate-terminal-pair-supported-extension-component-novel-pair-supported-kmers",
        type=int,
        default=50,
        help=(
            "minimum ordinary pair-supported component-novel k-mers required "
            "by --allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-short-gap-mate-terminal-pair-supported-extension-component-novel-pair-supported-fraction",
        type=float,
        default=0.6,
        help=(
            "minimum ordinary pair-supported component-novel fraction required "
            "by --allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-short-gap-mate-terminal-pair-supported-extension-read-support-fraction",
        type=float,
        default=0.988,
        help=(
            "minimum whole-bridge read-kmer support fraction required by "
            "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-short-gap-mate-terminal-pair-supported-extension-read-unsupported-kmers",
        type=int,
        default=2,
        help=(
            "maximum whole-bridge read-unsupported k-mers allowed by "
            "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-short-gap-mate-terminal-pair-supported-extension-read-internal-unsupported-base-spans",
        type=int,
        default=1,
        help=(
            "maximum whole-bridge internal unsupported base spans allowed by "
            "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-short-gap-mate-terminal-pair-supported-extension-read-longest-unsupported-base-span-bases",
        type=int,
        default=28,
        help=(
            "maximum whole-bridge longest unsupported base span allowed by "
            "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-short-gap-mate-terminal-pair-supported-extension-terminal-read-support-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum terminal-extension read-kmer support fraction required by "
            "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-short-gap-mate-terminal-pair-supported-extension-terminal-read-unsupported-kmers",
        type=int,
        default=0,
        help=(
            "maximum terminal-extension read-unsupported k-mers allowed by "
            "--allow-selected-short-gap-mate-terminal-pair-supported-extension-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-low-novel-chained-mate-bridge",
        action="store_true",
        help=(
            "allow a low-novel mate-to-mate bridge to bypass terminal and "
            "source-target seed gates when one side is a chained mate, the "
            "other side is a singleton mate, and every component-novel k-mer "
            "has paired and source-paired read support"
        ),
    )
    parser.add_argument(
        "--max-selected-low-novel-chained-mate-bridge-gap-bases",
        type=int,
        default=20,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-low-novel-chained-mate-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-low-novel-chained-mate-bridge-component-novel-kmers",
        type=int,
        default=20,
        help=(
            "maximum component-novel k-mers allowed by "
            "--allow-selected-low-novel-chained-mate-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-low-novel-chained-mate-bridge-component-novel-pair-supported-kmers",
        type=int,
        default=10,
        help=(
            "minimum ordinary pair-supported component-novel k-mers required "
            "by --allow-selected-low-novel-chained-mate-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-low-novel-chained-mate-bridge-component-novel-pair-supported-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum ordinary pair-supported component-novel k-mer fraction "
            "required by --allow-selected-low-novel-chained-mate-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-low-novel-chained-mate-bridge-component-novel-source-pair-supported-kmers",
        type=int,
        default=10,
        help=(
            "minimum source-paired component-novel k-mers required by "
            "--allow-selected-low-novel-chained-mate-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-low-novel-chained-mate-bridge-component-novel-source-pair-supported-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum source-paired component-novel k-mer fraction required by "
            "--allow-selected-low-novel-chained-mate-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-low-novel-chained-mate-bridge-chained-source-candidate-count",
        type=int,
        default=2,
        help=(
            "minimum source-candidate count on the chained mate side required "
            "by --allow-selected-low-novel-chained-mate-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-low-novel-chained-mate-bridge-chained-overlap-bases",
        type=int,
        default=50,
        help=(
            "minimum chained mate overlap required by "
            "--allow-selected-low-novel-chained-mate-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-zero-novel-terminal-mate-junction-bridge",
        action="store_true",
        help=(
            "allow a zero-novel terminal/mate junction bridge to bypass "
            "terminal-extension and source-target seed gates when it uses only "
            "existing component k-mers, has no read-unsupported k-mers, and "
            "has terminal exact-boundary support plus either seed-pair or "
            "chained mate evidence"
        ),
    )
    parser.add_argument(
        "--max-selected-zero-novel-terminal-mate-junction-gap-bases",
        type=int,
        default=160,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-zero-novel-terminal-mate-junction-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-zero-novel-terminal-mate-junction-terminal-source-gap-bases",
        type=int,
        default=0,
        help=(
            "maximum gap-equivalent bases allowed when the terminal side is "
            "the bridge source for "
            "--allow-selected-zero-novel-terminal-mate-junction-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-zero-novel-terminal-mate-junction-source-exact-boundary-pair-support",
        type=int,
        default=3,
        help=(
            "minimum exact-boundary pair support required when the terminal "
            "side is the bridge source for "
            "--allow-selected-zero-novel-terminal-mate-junction-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-zero-novel-terminal-mate-junction-target-exact-boundary-pair-support",
        type=int,
        default=1,
        help=(
            "minimum exact-boundary pair support required when the terminal "
            "side is the bridge target for "
            "--allow-selected-zero-novel-terminal-mate-junction-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-zero-novel-terminal-mate-junction-source-target-seed-pair-support",
        type=int,
        default=2,
        help=(
            "minimum source-target seed-pair support that can qualify a "
            "mate-source to terminal-target zero-novel junction bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-zero-novel-terminal-mate-junction-chained-source-candidate-count",
        type=int,
        default=3,
        help=(
            "minimum source-candidate count on the chained mate source that "
            "can qualify a mate-source to terminal-target zero-novel junction "
            "bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-zero-novel-terminal-mate-junction-chained-overlap-bases",
        type=int,
        default=20,
        help=(
            "minimum chained mate overlap that can qualify a mate-source to "
            "terminal-target zero-novel junction bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-long-pair-supported-terminal-mate-gap-bridge",
        action="store_true",
        help=(
            "allow a plus-oriented long terminal-to-mate gap bridge with "
            "source exact-boundary support, a chained mate target, strong "
            "pair support across novel k-mers, and only one bounded "
            "read-unsupported island"
        ),
    )
    parser.add_argument(
        "--max-selected-long-pair-supported-terminal-mate-gap-bases",
        type=int,
        default=600,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-long-pair-supported-terminal-mate-gap-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-pair-supported-terminal-mate-source-exact-boundary-pair-support",
        type=int,
        default=1,
        help=(
            "minimum source terminal exact-boundary pair support required by "
            "--allow-selected-long-pair-supported-terminal-mate-gap-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-pair-supported-terminal-mate-chained-target-candidate-count",
        type=int,
        default=3,
        help=(
            "minimum chained target mate source-candidate count required by "
            "--allow-selected-long-pair-supported-terminal-mate-gap-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-pair-supported-terminal-mate-chained-target-overlap-bases",
        type=int,
        default=30,
        help=(
            "minimum chained target mate overlap required by "
            "--allow-selected-long-pair-supported-terminal-mate-gap-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-pair-supported-terminal-mate-component-novel-kmers",
        type=int,
        default=200,
        help=(
            "minimum selected component-novel k-mers required by "
            "--allow-selected-long-pair-supported-terminal-mate-gap-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-long-pair-supported-terminal-mate-component-novel-kmers",
        type=int,
        default=260,
        help=(
            "maximum selected component-novel k-mers allowed by "
            "--allow-selected-long-pair-supported-terminal-mate-gap-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-pair-supported-terminal-mate-component-novel-pair-supported-kmers",
        type=int,
        default=200,
        help=(
            "minimum pair-supported selected component-novel k-mers required by "
            "--allow-selected-long-pair-supported-terminal-mate-gap-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-pair-supported-terminal-mate-component-novel-pair-supported-fraction",
        type=float,
        default=0.95,
        help=(
            "minimum pair-supported fraction among selected component-novel k-mers "
            "required by --allow-selected-long-pair-supported-terminal-mate-gap-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-pair-supported-terminal-mate-read-support-fraction",
        type=float,
        default=0.989,
        help=(
            "minimum whole-bridge read-kmer support fraction required by "
            "--allow-selected-long-pair-supported-terminal-mate-gap-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-long-pair-supported-terminal-mate-read-unsupported-kmers",
        type=int,
        default=9,
        help=(
            "maximum whole-bridge read-unsupported k-mers allowed by "
            "--allow-selected-long-pair-supported-terminal-mate-gap-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-long-pair-supported-terminal-mate-read-internal-unsupported-base-spans",
        type=int,
        default=1,
        help=(
            "maximum internal read-unsupported base spans allowed by "
            "--allow-selected-long-pair-supported-terminal-mate-gap-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-long-pair-supported-terminal-mate-read-longest-unsupported-base-span-bases",
        type=int,
        default=35,
        help=(
            "maximum longest read-unsupported base span allowed by "
            "--allow-selected-long-pair-supported-terminal-mate-gap-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-long-terminal-mate-extension-bridge",
        action="store_true",
        help=(
            "allow a long terminal-to-mate extension bridge to bypass generic "
            "component-novel caps when the extension fully closes the terminal "
            "gap, has complete read support, and all component-novel k-mers "
            "are pair/source-pair supported"
        ),
    )
    parser.add_argument(
        "--min-selected-long-terminal-mate-extension-bases",
        type=int,
        default=100,
        help=(
            "minimum terminal-extension bases required by "
            "--allow-selected-long-terminal-mate-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-terminal-mate-extension-gap-closed-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum terminal gap-closed fraction required by "
            "--allow-selected-long-terminal-mate-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-long-terminal-mate-extension-gap-bases",
        type=int,
        default=160,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-long-terminal-mate-extension-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-long-terminal-mate-extension-component-novel-kmers",
        type=int,
        default=30,
        help=(
            "maximum component-novel k-mers allowed by "
            "--allow-selected-long-terminal-mate-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-terminal-mate-extension-component-novel-pair-supported-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum ordinary pair-supported component-novel fraction required "
            "by --allow-selected-long-terminal-mate-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-terminal-mate-extension-component-novel-source-pair-supported-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum source-pair-supported component-novel fraction required "
            "by --allow-selected-long-terminal-mate-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-terminal-mate-extension-component-novel-target-pair-supported-fraction",
        type=float,
        default=0.0,
        help=(
            "minimum target-pair-supported component-novel fraction required "
            "by --allow-selected-long-terminal-mate-extension-bridge; this is "
            "useful for low-k rescue paths that must be supported from both "
            "bridge ends"
        ),
    )
    parser.add_argument(
        "--min-selected-long-terminal-mate-extension-component-novel-dual-seed-pair-supported-fraction",
        type=float,
        default=0.0,
        help=(
            "minimum fraction of component-novel k-mers that must have both "
            "source-seed and target-seed paired support for "
            "--allow-selected-long-terminal-mate-extension-bridge"
        ),
    )
    parser.add_argument(
        "--reject-selected-reverse-mate-zero-novel-long-extension",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "reject long terminal-to-mate extensions that use a reverse-oriented "
            "mate target, introduce no component-novel k-mers, and are not "
            "component-contained; these k-mer-only path rearrangements are a "
            "high-risk orientation-expansion diagnostic"
        ),
    )
    parser.add_argument(
        "--reject-selected-reverse-mate-zero-novel-terminal-bridge",
        action="store_true",
        help=(
            "reject any selected terminal-to-mate bridge that uses a reverse-oriented "
            "mate target, introduces no component-novel k-mers, and is not already "
            "component-contained"
        ),
    )
    parser.add_argument(
        "--allow-selected-anchored-reverse-mate-zero-novel-terminal-extension",
        action="store_true",
        help=(
            "allow a narrow exception to "
            "--reject-selected-reverse-mate-zero-novel-terminal-bridge when the "
            "reverse mate target is chained and the bridge makes a fully "
            "read-supported terminal extension with strong boundary evidence"
        ),
    )
    parser.add_argument(
        "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-bases",
        type=int,
        default=120,
        help=(
            "minimum terminal-extension bases required by "
            "--allow-selected-anchored-reverse-mate-zero-novel-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-selected-anchored-reverse-mate-zero-novel-terminal-extension-gap-bases",
        type=int,
        default=80,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-anchored-reverse-mate-zero-novel-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-source-exact-boundary-pair-support",
        type=int,
        default=5,
        help=(
            "minimum source terminal exact-boundary pair support required by "
            "--allow-selected-anchored-reverse-mate-zero-novel-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-seed-pair-support",
        type=int,
        default=1,
        help=(
            "minimum source-target seed-pair support required by "
            "--allow-selected-anchored-reverse-mate-zero-novel-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-chained-target-candidate-count",
        type=int,
        default=2,
        help=(
            "minimum chained target mate source-candidate count required by "
            "--allow-selected-anchored-reverse-mate-zero-novel-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-chained-target-overlap-bases",
        type=int,
        default=50,
        help=(
            "minimum chained target mate overlap required by "
            "--allow-selected-anchored-reverse-mate-zero-novel-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-read-support-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum whole-bridge read-kmer support fraction required by "
            "--allow-selected-anchored-reverse-mate-zero-novel-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-selected-anchored-reverse-mate-zero-novel-terminal-extension-read-unsupported-kmers",
        type=int,
        default=0,
        help=(
            "maximum whole-bridge read-unsupported k-mers allowed by "
            "--allow-selected-anchored-reverse-mate-zero-novel-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-terminal-read-support-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum terminal-extension read-kmer support fraction required by "
            "--allow-selected-anchored-reverse-mate-zero-novel-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-selected-anchored-reverse-mate-zero-novel-terminal-extension-terminal-read-unsupported-kmers",
        type=int,
        default=0,
        help=(
            "maximum terminal-extension read-unsupported k-mers allowed by "
            "--allow-selected-anchored-reverse-mate-zero-novel-terminal-extension"
        ),
    )
    parser.add_argument(
        "--reject-selected-terminal-source-reverse-mate-unpaired-novel-bridge",
        action="store_true",
        help=(
            "reject selected terminal-source to reverse-mate bridges when they "
            "introduce component-novel k-mers but none of those novel k-mers has "
            "read-pair support"
        ),
    )
    parser.add_argument(
        "--reject-selected-low-closure-high-novel-terminal-extension",
        action="store_true",
        help=(
            "reject selected terminal-extension bridges that close only a small "
            "fraction of the remaining terminal gap while the materialized path "
            "is dominated by component-novel k-mers"
        ),
    )
    parser.add_argument(
        "--min-selected-low-closure-high-novel-terminal-gap-closed-fraction",
        type=float,
        default=0.15,
        help=(
            "terminal-gap closed fraction below which "
            "--reject-selected-low-closure-high-novel-terminal-extension can reject"
        ),
    )
    parser.add_argument(
        "--max-selected-low-closure-high-novel-terminal-component-novel-fraction",
        type=float,
        default=0.5,
        help=(
            "component-novel fraction above which "
            "--reject-selected-low-closure-high-novel-terminal-extension can reject"
        ),
    )
    parser.add_argument(
        "--min-selected-long-terminal-mate-extension-source-exact-boundary-pair-support",
        type=int,
        default=3,
        help=(
            "minimum source exact-boundary pair support required by "
            "--allow-selected-long-terminal-mate-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-terminal-mate-extension-seed-pair-support",
        type=int,
        default=1,
        help=(
            "minimum source-target seed-pair support required by "
            "--allow-selected-long-terminal-mate-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-terminal-mate-extension-chained-target-candidate-count",
        type=int,
        default=3,
        help=(
            "minimum source-candidate count for a chained mate target required "
            "by --allow-selected-long-terminal-mate-extension-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-long-terminal-mate-extension-chained-target-overlap-bases",
        type=int,
        default=50,
        help=(
            "minimum chained mate overlap required by "
            "--allow-selected-long-terminal-mate-extension-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-near-gap-pair-supported-mate-singleton-bridge",
        action="store_true",
        help=(
            "allow a mate-to-mate singleton bridge to bypass terminal and "
            "source-pair gates only when the source/target mates are unique "
            "singletons, the gap is near closed, and component-novel k-mers "
            "are strongly read-pair supported"
        ),
    )
    parser.add_argument(
        "--max-selected-near-gap-pair-supported-mate-singleton-gap-bases",
        type=int,
        default=1,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-near-gap-pair-supported-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-near-gap-pair-supported-mate-singleton-component-novel-kmers",
        type=int,
        default=150,
        help=(
            "maximum component-novel k-mers allowed by "
            "--allow-selected-near-gap-pair-supported-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-near-gap-pair-supported-mate-singleton-component-novel-pair-supported-kmers",
        type=int,
        default=60,
        help=(
            "minimum pair-supported component-novel k-mers required by "
            "--allow-selected-near-gap-pair-supported-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-near-gap-pair-supported-mate-singleton-component-novel-pair-supported-fraction",
        type=float,
        default=0.5,
        help=(
            "minimum pair-supported component-novel k-mer fraction required by "
            "--allow-selected-near-gap-pair-supported-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-tight-gap-pair-supported-mate-singleton-bridge",
        action="store_true",
        help=(
            "allow a mate-to-mate singleton bridge with a small positive gap "
            "to bypass terminal and source-pair gates only when the gap is "
            "tight and most component-novel k-mers are read-pair supported"
        ),
    )
    parser.add_argument(
        "--max-selected-tight-gap-pair-supported-mate-singleton-gap-bases",
        type=int,
        default=6,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-tight-gap-pair-supported-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-tight-gap-pair-supported-mate-singleton-component-novel-kmers",
        type=int,
        default=160,
        help=(
            "maximum component-novel k-mers allowed by "
            "--allow-selected-tight-gap-pair-supported-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-tight-gap-pair-supported-mate-singleton-component-novel-pair-supported-kmers",
        type=int,
        default=120,
        help=(
            "minimum pair-supported component-novel k-mers required by "
            "--allow-selected-tight-gap-pair-supported-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-tight-gap-pair-supported-mate-singleton-component-novel-pair-supported-fraction",
        type=float,
        default=0.9,
        help=(
            "minimum pair-supported component-novel k-mer fraction required by "
            "--allow-selected-tight-gap-pair-supported-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-paired-mate-chain-bridge",
        action="store_true",
        help=(
            "allow a mate-to-mate paired-read bridge to bypass terminal-source "
            "and terminal-extension gates when one mate side has chained "
            "overlap support and component-novel bases are source-pair supported"
        ),
    )
    parser.add_argument(
        "--require-selected-paired-mate-chain-bridge",
        action="store_true",
        help=(
            "require selected bridge rows to match the paired mate-chain "
            "family, filtering generic terminal or mate rows that only pass "
            "the broad selection gates"
        ),
    )
    parser.add_argument(
        "--max-selected-paired-mate-chain-gap-bases",
        type=int,
        default=-1,
        help=(
            "optional maximum gap-equivalent bases required by "
            "--allow-selected-paired-mate-chain-bridge; negative disables this "
            "extra gate"
        ),
    )
    parser.add_argument(
        "--max-selected-paired-mate-chain-path-edge-count",
        type=int,
        default=-1,
        help=(
            "optional maximum local-walk path edge count required by "
            "--allow-selected-paired-mate-chain-bridge; negative disables this "
            "extra gate"
        ),
    )
    parser.add_argument(
        "--max-selected-paired-mate-chain-single-source-pair-supported-kmers",
        type=int,
        default=-1,
        help=(
            "optional maximum component-novel k-mers supported by reads from "
            "only one source side for --allow-selected-paired-mate-chain-bridge; "
            "negative disables this extra gate"
        ),
    )
    parser.add_argument(
        "--min-selected-paired-mate-chain-component-novel-pair-supported-kmers",
        type=int,
        default=0,
        help=(
            "minimum pair-supported component-novel k-mers required by "
            "--allow-selected-paired-mate-chain-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-paired-mate-chain-component-novel-pair-supported-fraction",
        type=float,
        default=0.0,
        help=(
            "minimum pair-supported component-novel k-mer fraction required by "
            "--allow-selected-paired-mate-chain-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-zero-novel-mate-chain-order-bridge",
        action="store_true",
        help=(
            "allow a contained, zero-component-novel mate-chain ordering bridge "
            "to bypass terminal-source, terminal-extension, source-target seed, "
            "component-contained, and component-novel support gates"
        ),
    )
    parser.add_argument(
        "--require-selected-zero-novel-mate-chain-order-bridge",
        action="store_true",
        help=(
            "require selected bridge rows to match the zero-novel mate-chain "
            "ordering family, filtering generic mate-chain rows that only pass "
            "the broad selection gates"
        ),
    )
    parser.add_argument(
        "--max-selected-zero-novel-mate-chain-order-gap-bases",
        type=int,
        default=0,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-zero-novel-mate-chain-order-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-zero-novel-mate-chain-order-overlap-bases",
        type=int,
        default=1,
        help=(
            "minimum overlap-equivalent bases required by "
            "--allow-selected-zero-novel-mate-chain-order-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-zero-novel-mate-chain-order-chained-source-candidate-count",
        type=int,
        default=2,
        help=(
            "minimum source-candidate count required on the chained mate side "
            "by --allow-selected-zero-novel-mate-chain-order-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-zero-novel-mate-chain-order-chained-overlap-bases",
        type=int,
        default=20,
        help=(
            "minimum reciprocal-best overlap required on the chained mate side "
            "by --allow-selected-zero-novel-mate-chain-order-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-zero-novel-contained-mate-subpath-bridge",
        action="store_true",
        help=(
            "allow a mate-to-mate local-walk subpath to bypass terminal-source, "
            "terminal-extension, source-target seed, component-contained, and "
            "component-novel gates only when the emitted sequence has zero "
            "component-novel k-mers, is fully contained in existing component "
            "records, and is long enough to act as an isoform-compatible subpath"
        ),
    )
    parser.add_argument(
        "--min-selected-zero-novel-contained-mate-subpath-gap-bases",
        type=int,
        default=100,
        help=(
            "minimum gap-equivalent bases required by "
            "--allow-selected-zero-novel-contained-mate-subpath-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-zero-novel-contained-mate-subpath-gap-bases",
        type=int,
        default=260,
        help=(
            "maximum gap-equivalent bases allowed by "
            "--allow-selected-zero-novel-contained-mate-subpath-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-zero-novel-contained-mate-subpath-bases",
        type=int,
        default=240,
        help=(
            "minimum trimmed materialized bases required by "
            "--allow-selected-zero-novel-contained-mate-subpath-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-zero-novel-contained-mate-subpath-path-edge-count",
        type=int,
        default=3,
        help=(
            "minimum local-walk path edge count required by "
            "--allow-selected-zero-novel-contained-mate-subpath-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-zero-novel-contained-mate-subpath-containing-record-count",
        type=int,
        default=2,
        help=(
            "minimum existing component records that must contain the selected "
            "subpath sequence"
        ),
    )
    parser.add_argument(
        "--reject-selected-zero-novel-contained-stitch-subpaths",
        action="store_true",
        help=(
            "reject zero-novel contained mate subpaths already absorbed by an "
            "existing partial_terminal_bridge_stitch_* record"
        ),
    )
    parser.add_argument(
        "--min-selected-paired-mate-chain-total-source-candidate-count",
        type=int,
        default=3,
        help=(
            "minimum sum of source/target mate source-candidate counts required "
            "by --allow-selected-paired-mate-chain-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-paired-mate-chain-max-overlap-bases",
        type=int,
        default=20,
        help=(
            "minimum max(source,target) mate-chain overlap required by "
            "--allow-selected-paired-mate-chain-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-high-sourcepair-paired-mate-chain-bridge",
        action="store_true",
        help=(
            "allow a chained mate-to-mate bridge to bypass terminal gates when "
            "a high fraction of component-novel k-mers is tied back to the "
            "source by single-pair source-paired support"
        ),
    )
    parser.add_argument(
        "--min-selected-high-sourcepair-paired-mate-chain-total-source-candidate-count",
        type=int,
        default=5,
        help=(
            "minimum sum of source/target mate source-candidate counts required "
            "by --allow-selected-high-sourcepair-paired-mate-chain-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-high-sourcepair-paired-mate-chain-min-overlap-bases",
        type=int,
        default=30,
        help=(
            "minimum min(source,target) mate-chain overlap required by "
            "--allow-selected-high-sourcepair-paired-mate-chain-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-high-sourcepair-paired-mate-chain-component-novel-kmers",
        type=int,
        default=30,
        help=(
            "maximum component-novel k-mers allowed by "
            "--allow-selected-high-sourcepair-paired-mate-chain-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-high-sourcepair-paired-mate-chain-component-novel-pair-supported-kmers",
        type=int,
        default=6,
        help=(
            "minimum ordinary pair-supported component-novel k-mers required "
            "by --allow-selected-high-sourcepair-paired-mate-chain-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-high-sourcepair-paired-mate-chain-component-novel-pair-supported-fraction",
        type=float,
        default=0.2,
        help=(
            "minimum ordinary pair-supported component-novel k-mer fraction "
            "required by --allow-selected-high-sourcepair-paired-mate-chain-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-high-sourcepair-paired-mate-chain-single-source-pair-supported-kmers",
        type=int,
        default=20,
        help=(
            "minimum component-novel k-mers supported by at least one source-paired "
            "read pair required by --allow-selected-high-sourcepair-paired-mate-chain-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-high-sourcepair-paired-mate-chain-single-source-pair-supported-fraction",
        type=float,
        default=0.8,
        help=(
            "minimum component-novel k-mer fraction supported by at least one "
            "source-paired read pair required by "
            "--allow-selected-high-sourcepair-paired-mate-chain-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-seed-pair-mate-singleton-bridge",
        action="store_true",
        help=(
            "allow a mate-to-mate singleton bridge to bypass terminal gates "
            "when source-target seed-pair support and paired/source-paired "
            "component novelty support the bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-seed-pair-mate-singleton-component-novel-source-pair-supported-kmers",
        type=int,
        default=20,
        help=(
            "minimum source-paired component-novel k-mers required by "
            "--allow-selected-seed-pair-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-seed-pair-mate-singleton-component-novel-source-pair-supported-fraction",
        type=float,
        default=0.5,
        help=(
            "minimum source-paired component-novel k-mer fraction required by "
            "--allow-selected-seed-pair-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--allow-selected-low-novel-seed-pair-mate-singleton-bridge",
        action="store_true",
        help=(
            "allow a low-novel mate-to-mate singleton bridge to bypass terminal "
            "and global component-novel support gates only when every selected "
            "novel k-mer has paired and source-paired support"
        ),
    )
    parser.add_argument(
        "--max-selected-low-novel-seed-pair-mate-singleton-component-novel-kmers",
        type=int,
        default=15,
        help=(
            "maximum component-novel k-mers allowed by "
            "--allow-selected-low-novel-seed-pair-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-low-novel-seed-pair-mate-singleton-component-novel-pair-supported-kmers",
        type=int,
        default=10,
        help=(
            "minimum ordinary pair-supported component-novel k-mers required by "
            "--allow-selected-low-novel-seed-pair-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-low-novel-seed-pair-mate-singleton-component-novel-pair-supported-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum ordinary pair-supported component-novel k-mer fraction "
            "required by --allow-selected-low-novel-seed-pair-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-low-novel-seed-pair-mate-singleton-component-novel-source-pair-supported-kmers",
        type=int,
        default=10,
        help=(
            "minimum source-paired component-novel k-mers required by "
            "--allow-selected-low-novel-seed-pair-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--min-selected-low-novel-seed-pair-mate-singleton-component-novel-source-pair-supported-fraction",
        type=float,
        default=1.0,
        help=(
            "minimum source-paired component-novel k-mer fraction required by "
            "--allow-selected-low-novel-seed-pair-mate-singleton-bridge"
        ),
    )
    parser.add_argument(
        "--max-selected-component-novel-kmers",
        type=int,
        help="maximum component-novel k-mers allowed in a selected bridge candidate",
    )
    parser.add_argument("--max-states", type=int, default=200000)
    parser.add_argument("--max-paths", type=int, default=2)
    parser.add_argument(
        "--mate-orientations",
        choices=["plus", "both"],
        default="both",
        help="orientations to test for mate-chain records",
    )
    parser.add_argument(
        "--terminal-orientations",
        choices=["plus", "side-aware", "both"],
        default="plus",
        help=(
            "orientations to test for terminal records; side-aware tests left "
            "terminal records in reverse-complement coordinates and right "
            "terminal records in forward coordinates"
        ),
    )
    parser.add_argument(
        "--require-safe",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="require safe guard role on both source and target before materialization",
    )
    parser.add_argument(
        "--scan-revcomp-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="add observed and reverse-complement read orientations to the walk graph",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--selected-out", type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("--drop-list-out", type=Path)
    parser.add_argument("--replay-out", type=Path)
    parser.add_argument(
        "--drop-terminal-records",
        action="store_true",
        help=(
            "also drop terminal source/target records when writing replay FASTA; "
            "by default terminal records are retained because terminal-to-mate "
            "bridges can be isoform-specific extensions of a shared terminal fragment"
        ),
    )
    parser.add_argument(
        "--drop-selected-contained-terminal-records",
        action="store_true",
        help=(
            "drop a selected terminal source/target record only when the "
            "materialized bridge sequence fully contains that terminal record"
        ),
    )
    args = parser.parse_args()
    apply_partial_to_full_selection_preset(args)

    if args.walk_k <= 0:
        parser.error("--walk-k must be positive")
    if args.min_edge_count <= 0:
        parser.error("--min-edge-count must be positive")
    if args.ready_min_path_edge_count <= 0:
        parser.error("--ready-min-path-edge-count must be positive")
    if not 0 <= args.swissprot_min_top_query_cover_fraction <= 1:
        parser.error("--swissprot-min-top-query-cover-fraction must be between 0 and 1")
    if args.fallback_no_local_walk_k is not None:
        if args.fallback_no_local_walk_k <= 0:
            parser.error("--fallback-no-local-walk-k must be positive")
        if args.fallback_no_local_walk_k >= args.walk_k:
            parser.error("--fallback-no-local-walk-k must be smaller than --walk-k")
    if args.fallback_no_local_walk_min_source_target_seed_pair_support < 0:
        parser.error(
            "--fallback-no-local-walk-min-source-target-seed-pair-support "
            "must be non-negative"
        )
    if args.fallback_no_local_walk_min_source_exact_boundary_pair_support < 0:
        parser.error(
            "--fallback-no-local-walk-min-source-exact-boundary-pair-support "
            "must be non-negative"
        )
    if args.fallback_no_local_walk_max_terminal_gap_bases < 0:
        parser.error("--fallback-no-local-walk-max-terminal-gap-bases must be non-negative")
    if args.fallback_no_local_walk_min_chained_target_candidate_count < 0:
        parser.error(
            "--fallback-no-local-walk-min-chained-target-candidate-count "
            "must be non-negative"
        )
    if args.fallback_no_local_walk_min_chained_target_overlap_bases < 0:
        parser.error(
            "--fallback-no-local-walk-min-chained-target-overlap-bases "
            "must be non-negative"
        )
    if args.fallback_alternate_max_paths < 0:
        parser.error("--fallback-alternate-max-paths must be non-negative")
    if (
        args.fallback_alternate_max_paths > 0
        and args.fallback_alternate_max_node_visits <= 0
    ):
        parser.error(
            "--fallback-alternate-max-node-visits must be positive when "
            "--fallback-alternate-max-paths is enabled"
        )
    if args.min_selected_overlap_equivalent_bases < 0:
        parser.error("--min-selected-overlap-equivalent-bases must be non-negative")
    if (
        args.max_selected_gap_equivalent_bases is not None
        and args.max_selected_gap_equivalent_bases < 0
    ):
        parser.error("--max-selected-gap-equivalent-bases must be non-negative")
    if (
        args.min_selected_source_exact_boundary_pair_support is not None
        and args.min_selected_source_exact_boundary_pair_support < 0
    ):
        parser.error("--min-selected-source-exact-boundary-pair-support must be non-negative")
    if (
        args.min_selected_target_mate_source_candidate_count is not None
        and args.min_selected_target_mate_source_candidate_count < 0
    ):
        parser.error("--min-selected-target-mate-source-candidate-count must be non-negative")
    if (
        args.min_selected_target_mate_min_overlap_bases is not None
        and args.min_selected_target_mate_min_overlap_bases < 0
    ):
        parser.error("--min-selected-target-mate-min-overlap-bases must be non-negative")
    if (
        args.min_selected_source_target_seed_pair_support is not None
        and args.min_selected_source_target_seed_pair_support < 0
    ):
        parser.error("--min-selected-source-target-seed-pair-support must be non-negative")
    if (
        args.min_selected_terminal_extension_bases is not None
        and args.min_selected_terminal_extension_bases < 0
    ):
        parser.error("--min-selected-terminal-extension-bases must be non-negative")
    if args.min_selected_added_bases is not None and args.min_selected_added_bases < 0:
        parser.error("--min-selected-added-bases must be non-negative")
    anchored_reverse_checks = [
        (
            args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_bases,
            "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-bases",
        ),
        (
            args.max_selected_anchored_reverse_mate_zero_novel_terminal_extension_gap_bases,
            "--max-selected-anchored-reverse-mate-zero-novel-terminal-extension-gap-bases",
        ),
        (
            args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_source_exact_boundary_pair_support,
            "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-source-exact-boundary-pair-support",
        ),
        (
            args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_seed_pair_support,
            "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-seed-pair-support",
        ),
        (
            args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_candidate_count,
            "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-chained-target-candidate-count",
        ),
        (
            args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_overlap_bases,
            "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-chained-target-overlap-bases",
        ),
        (
            args.max_selected_anchored_reverse_mate_zero_novel_terminal_extension_read_unsupported_kmers,
            "--max-selected-anchored-reverse-mate-zero-novel-terminal-extension-read-unsupported-kmers",
        ),
        (
            args.max_selected_anchored_reverse_mate_zero_novel_terminal_extension_terminal_read_unsupported_kmers,
            "--max-selected-anchored-reverse-mate-zero-novel-terminal-extension-terminal-read-unsupported-kmers",
        ),
    ]
    for value, option in anchored_reverse_checks:
        if value < 0:
            parser.error(f"{option} must be non-negative")
    if not 0 <= args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_read_support_fraction <= 1:
        parser.error(
            "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-read-support-fraction must be within [0, 1]"
        )
    if not 0 <= args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_terminal_read_support_fraction <= 1:
        parser.error(
            "--min-selected-anchored-reverse-mate-zero-novel-terminal-extension-terminal-read-support-fraction must be within [0, 1]"
        )
    if (
        args.min_selected_terminal_gap_closed_fraction is not None
        and not 0 <= args.min_selected_terminal_gap_closed_fraction
    ):
        parser.error("--min-selected-terminal-gap-closed-fraction must be non-negative")
    if (
        args.max_selected_terminal_gap_overrun_bases is not None
        and args.max_selected_terminal_gap_overrun_bases < 0
    ):
        parser.error("--max-selected-terminal-gap-overrun-bases must be non-negative")
    if (
        args.max_selected_terminal_gap_remaining_bases is not None
        and args.max_selected_terminal_gap_remaining_bases < 0
    ):
        parser.error("--max-selected-terminal-gap-remaining-bases must be non-negative")
    if args.max_extension_bases <= 0:
        parser.error("--max-extension-bases must be positive")
    if args.selected_trim_left_bases < 0:
        parser.error("--selected-trim-left-bases must be non-negative")
    if args.selected_trim_right_bases < 0:
        parser.error("--selected-trim-right-bases must be non-negative")
    if args.selected_read_kmer_trim_k <= 0:
        parser.error("--selected-read-kmer-trim-k must be positive")
    if args.selected_read_kmer_trim_min_count < 0:
        parser.error("--selected-read-kmer-trim-min-count must be non-negative")
    if args.selected_read_kmer_support_k <= 0:
        parser.error("--selected-read-kmer-support-k must be positive")
    if args.selected_read_kmer_support_min_count < 0:
        parser.error("--selected-read-kmer-support-min-count must be non-negative")
    if (
        args.min_selected_read_kmer_support_fraction is not None
        and not 0 <= args.min_selected_read_kmer_support_fraction <= 1
    ):
        parser.error("--min-selected-read-kmer-support-fraction must be between 0 and 1")
    if (
        args.max_selected_read_unsupported_kmers is not None
        and args.max_selected_read_unsupported_kmers < 0
    ):
        parser.error("--max-selected-read-unsupported-kmers must be non-negative")
    if (
        args.max_selected_read_internal_unsupported_base_spans is not None
        and args.max_selected_read_internal_unsupported_base_spans < 0
    ):
        parser.error("--max-selected-read-internal-unsupported-base-spans must be non-negative")
    if (
        args.max_selected_read_longest_unsupported_base_span_bases is not None
        and args.max_selected_read_longest_unsupported_base_span_bases < 0
    ):
        parser.error(
            "--max-selected-read-longest-unsupported-base-span-bases must be non-negative"
        )
    if (
        args.min_selected_terminal_extension_read_kmer_support_fraction is not None
        and not 0 <= args.min_selected_terminal_extension_read_kmer_support_fraction <= 1
    ):
        parser.error(
            "--min-selected-terminal-extension-read-kmer-support-fraction must be between 0 and 1"
        )
    if (
        args.max_selected_terminal_extension_read_unsupported_kmers is not None
        and args.max_selected_terminal_extension_read_unsupported_kmers < 0
    ):
        parser.error(
            "--max-selected-terminal-extension-read-unsupported-kmers must be non-negative"
        )
    if args.selected_component_kmer_k <= 0:
        parser.error("--selected-component-kmer-k must be positive")
    if (
        args.min_selected_component_novel_kmers is not None
        and args.min_selected_component_novel_kmers < 0
    ):
        parser.error("--min-selected-component-novel-kmers must be non-negative")
    if (
        args.gapless_component_novel_max_gap_equivalent_bases is not None
        and args.gapless_component_novel_max_gap_equivalent_bases < 0
    ):
        parser.error("--gapless-component-novel-max-gap-equivalent-bases must be non-negative")
    if (
        args.gapless_min_selected_component_novel_kmers is not None
        and args.gapless_min_selected_component_novel_kmers < 0
    ):
        parser.error("--gapless-min-selected-component-novel-kmers must be non-negative")
    if (
        args.gapless_min_selected_component_novel_kmers is not None
        and args.gapless_component_novel_max_gap_equivalent_bases is None
    ):
        parser.error(
            "--gapless-min-selected-component-novel-kmers requires "
            "--gapless-component-novel-max-gap-equivalent-bases"
        )
    if (
        args.min_selected_component_novel_fraction is not None
        and not 0 <= args.min_selected_component_novel_fraction <= 1
    ):
        parser.error("--min-selected-component-novel-fraction must be between 0 and 1")
    if args.min_selected_component_novel_pair_support < 0:
        parser.error("--min-selected-component-novel-pair-support must be non-negative")
    if (
        args.min_selected_component_novel_pair_supported_kmers is not None
        and args.min_selected_component_novel_pair_supported_kmers < 0
    ):
        parser.error(
            "--min-selected-component-novel-pair-supported-kmers must be non-negative"
        )
    if (
        args.min_selected_component_novel_pair_supported_fraction is not None
        and not 0 <= args.min_selected_component_novel_pair_supported_fraction <= 1
    ):
        parser.error(
            "--min-selected-component-novel-pair-supported-fraction must be between 0 and 1"
        )
    if args.min_selected_component_novel_source_pair_support < 0:
        parser.error(
            "--min-selected-component-novel-source-pair-support must be non-negative"
        )
    if (
        args.min_selected_component_novel_source_pair_supported_kmers is not None
        and args.min_selected_component_novel_source_pair_supported_kmers < 0
    ):
        parser.error(
            "--min-selected-component-novel-source-pair-supported-kmers must be non-negative"
        )
    if (
        args.min_selected_component_novel_source_pair_supported_fraction is not None
        and not 0 <= args.min_selected_component_novel_source_pair_supported_fraction <= 1
    ):
        parser.error(
            "--min-selected-component-novel-source-pair-supported-fraction must be between 0 and 1"
        )
    if args.min_selected_component_novel_target_pair_support < 0:
        parser.error(
            "--min-selected-component-novel-target-pair-support must be non-negative"
        )
    if (
        args.max_selected_component_novel_kmers is not None
        and args.max_selected_component_novel_kmers < 0
    ):
        parser.error("--max-selected-component-novel-kmers must be non-negative")
    if args.max_selected_low_novel_seed_pair_component_novel_kmers < 0:
        parser.error(
            "--max-selected-low-novel-seed-pair-component-novel-kmers must be non-negative"
        )
    if args.max_selected_retained_terminal_target_gap_bases < 0:
        parser.error("--max-selected-retained-terminal-target-gap-bases must be non-negative")
    if args.min_selected_retained_terminal_target_exact_boundary_pair_support < 0:
        parser.error(
            "--min-selected-retained-terminal-target-exact-boundary-pair-support "
            "must be non-negative"
        )
    if args.max_selected_terminal_target_pair_supported_mate_bridge_gap_bases < 0:
        parser.error(
            "--max-selected-terminal-target-pair-supported-mate-bridge-gap-bases "
            "must be non-negative"
        )
    if args.max_selected_terminal_target_pair_supported_mate_bridge_component_novel_kmers < 0:
        parser.error(
            "--max-selected-terminal-target-pair-supported-mate-bridge-component-novel-kmers "
            "must be non-negative"
        )
    if (
        args.min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_kmers
        < 0
    ):
        parser.error(
            "--min-selected-terminal-target-pair-supported-mate-bridge-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-terminal-target-pair-supported-mate-bridge-component-novel-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if (
        args.min_selected_terminal_target_pair_supported_mate_bridge_target_exact_boundary_pair_support
        < 0
    ):
        parser.error(
            "--min-selected-terminal-target-pair-supported-mate-bridge-target-exact-boundary-pair-support "
            "must be non-negative"
        )
    if args.min_selected_terminal_target_pair_supported_mate_bridge_chained_source_overlap_bases < 0:
        parser.error(
            "--min-selected-terminal-target-pair-supported-mate-bridge-chained-source-overlap-bases "
            "must be non-negative"
        )
    if args.max_selected_mate_terminal_zero_novel_extension_gap_bases < 0:
        parser.error(
            "--max-selected-mate-terminal-zero-novel-extension-gap-bases "
            "must be non-negative"
        )
    if args.min_selected_mate_terminal_zero_novel_extension_bases < 0:
        parser.error(
            "--min-selected-mate-terminal-zero-novel-extension-bases "
            "must be non-negative"
        )
    if args.min_selected_mate_terminal_zero_novel_extension_seed_pair_support < 0:
        parser.error(
            "--min-selected-mate-terminal-zero-novel-extension-seed-pair-support "
            "must be non-negative"
        )
    if (
        args.min_selected_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support
        < 0
    ):
        parser.error(
            "--min-selected-mate-terminal-zero-novel-extension-target-exact-boundary-pair-support "
            "must be non-negative"
        )
    if (
        args.min_selected_mate_terminal_zero_novel_extension_chained_source_candidate_count
        < 0
    ):
        parser.error(
            "--min-selected-mate-terminal-zero-novel-extension-chained-source-candidate-count "
            "must be non-negative"
        )
    if args.min_selected_mate_terminal_zero_novel_extension_chained_overlap_bases < 0:
        parser.error(
            "--min-selected-mate-terminal-zero-novel-extension-chained-overlap-bases "
            "must be non-negative"
        )
    if (
        args.min_selected_singleton_mate_terminal_zero_novel_extension_seed_pair_support
        < 0
    ):
        parser.error(
            "--min-selected-singleton-mate-terminal-zero-novel-extension-seed-pair-support "
            "must be non-negative"
        )
    if (
        args.min_selected_singleton_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support
        < 0
    ):
        parser.error(
            "--min-selected-singleton-mate-terminal-zero-novel-extension-target-exact-boundary-pair-support "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_singleton_mate_terminal_zero_novel_extension_read_support_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-singleton-mate-terminal-zero-novel-extension-read-support-fraction "
            "must be between 0 and 1"
        )
    if (
        args.max_selected_singleton_mate_terminal_zero_novel_extension_read_unsupported_kmers
        < 0
    ):
        parser.error(
            "--max-selected-singleton-mate-terminal-zero-novel-extension-read-unsupported-kmers "
            "must be non-negative"
        )
    if (
        args.max_selected_singleton_mate_terminal_zero_novel_extension_read_internal_unsupported_base_spans
        < 0
    ):
        parser.error(
            "--max-selected-singleton-mate-terminal-zero-novel-extension-read-internal-unsupported-base-spans "
            "must be non-negative"
        )
    if (
        args.max_selected_singleton_mate_terminal_zero_novel_extension_read_longest_unsupported_base_span_bases
        < 0
    ):
        parser.error(
            "--max-selected-singleton-mate-terminal-zero-novel-extension-read-longest-unsupported-base-span-bases "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_support_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-singleton-mate-terminal-zero-novel-extension-terminal-read-support-fraction "
            "must be between 0 and 1"
        )
    if (
        args.max_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_unsupported_kmers
        < 0
    ):
        parser.error(
            "--max-selected-singleton-mate-terminal-zero-novel-extension-terminal-read-unsupported-kmers "
            "must be non-negative"
        )
    if args.max_selected_low_novel_chained_mate_bridge_gap_bases < 0:
        parser.error(
            "--max-selected-low-novel-chained-mate-bridge-gap-bases "
            "must be non-negative"
        )
    if args.max_selected_low_novel_chained_mate_bridge_component_novel_kmers < 0:
        parser.error(
            "--max-selected-low-novel-chained-mate-bridge-component-novel-kmers "
            "must be non-negative"
        )
    if (
        args.min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_kmers
        < 0
    ):
        parser.error(
            "--min-selected-low-novel-chained-mate-bridge-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-low-novel-chained-mate-bridge-component-novel-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if (
        args.min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_kmers
        < 0
    ):
        parser.error(
            "--min-selected-low-novel-chained-mate-bridge-component-novel-source-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-low-novel-chained-mate-bridge-component-novel-source-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if args.min_selected_low_novel_chained_mate_bridge_chained_source_candidate_count < 0:
        parser.error(
            "--min-selected-low-novel-chained-mate-bridge-chained-source-candidate-count "
            "must be non-negative"
        )
    if args.min_selected_low_novel_chained_mate_bridge_chained_overlap_bases < 0:
        parser.error(
            "--min-selected-low-novel-chained-mate-bridge-chained-overlap-bases "
            "must be non-negative"
        )
    if args.max_selected_zero_novel_terminal_mate_junction_gap_bases < 0:
        parser.error(
            "--max-selected-zero-novel-terminal-mate-junction-gap-bases "
            "must be non-negative"
        )
    if (
        args.max_selected_zero_novel_terminal_mate_junction_terminal_source_gap_bases
        < 0
    ):
        parser.error(
            "--max-selected-zero-novel-terminal-mate-junction-terminal-source-gap-bases "
            "must be non-negative"
        )
    if (
        args.min_selected_zero_novel_terminal_mate_junction_source_exact_boundary_pair_support
        < 0
    ):
        parser.error(
            "--min-selected-zero-novel-terminal-mate-junction-source-exact-boundary-pair-support "
            "must be non-negative"
        )
    if (
        args.min_selected_zero_novel_terminal_mate_junction_target_exact_boundary_pair_support
        < 0
    ):
        parser.error(
            "--min-selected-zero-novel-terminal-mate-junction-target-exact-boundary-pair-support "
            "must be non-negative"
        )
    if (
        args.min_selected_zero_novel_terminal_mate_junction_source_target_seed_pair_support
        < 0
    ):
        parser.error(
            "--min-selected-zero-novel-terminal-mate-junction-source-target-seed-pair-support "
            "must be non-negative"
        )
    if (
        args.min_selected_zero_novel_terminal_mate_junction_chained_source_candidate_count
        < 0
    ):
        parser.error(
            "--min-selected-zero-novel-terminal-mate-junction-chained-source-candidate-count "
            "must be non-negative"
        )
    if args.min_selected_zero_novel_terminal_mate_junction_chained_overlap_bases < 0:
        parser.error(
            "--min-selected-zero-novel-terminal-mate-junction-chained-overlap-bases "
            "must be non-negative"
        )
    if args.max_selected_long_pair_supported_terminal_mate_gap_bases < 0:
        parser.error(
            "--max-selected-long-pair-supported-terminal-mate-gap-bases "
            "must be non-negative"
        )
    if (
        args.min_selected_long_pair_supported_terminal_mate_source_exact_boundary_pair_support
        < 0
    ):
        parser.error(
            "--min-selected-long-pair-supported-terminal-mate-source-exact-boundary-pair-support "
            "must be non-negative"
        )
    if (
        args.min_selected_long_pair_supported_terminal_mate_chained_target_candidate_count
        < 0
    ):
        parser.error(
            "--min-selected-long-pair-supported-terminal-mate-chained-target-candidate-count "
            "must be non-negative"
        )
    if (
        args.min_selected_long_pair_supported_terminal_mate_chained_target_overlap_bases
        < 0
    ):
        parser.error(
            "--min-selected-long-pair-supported-terminal-mate-chained-target-overlap-bases "
            "must be non-negative"
        )
    if args.min_selected_long_pair_supported_terminal_mate_component_novel_kmers < 0:
        parser.error(
            "--min-selected-long-pair-supported-terminal-mate-component-novel-kmers "
            "must be non-negative"
        )
    if args.max_selected_long_pair_supported_terminal_mate_component_novel_kmers < 0:
        parser.error(
            "--max-selected-long-pair-supported-terminal-mate-component-novel-kmers "
            "must be non-negative"
        )
    if (
        args.min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_kmers
        < 0
    ):
        parser.error(
            "--min-selected-long-pair-supported-terminal-mate-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-long-pair-supported-terminal-mate-component-novel-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if not (
        0
        <= args.min_selected_long_pair_supported_terminal_mate_read_support_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-long-pair-supported-terminal-mate-read-support-fraction "
            "must be between 0 and 1"
        )
    if args.max_selected_long_pair_supported_terminal_mate_read_unsupported_kmers < 0:
        parser.error(
            "--max-selected-long-pair-supported-terminal-mate-read-unsupported-kmers "
            "must be non-negative"
        )
    if (
        args.max_selected_long_pair_supported_terminal_mate_read_internal_unsupported_base_spans
        < 0
    ):
        parser.error(
            "--max-selected-long-pair-supported-terminal-mate-read-internal-unsupported-base-spans "
            "must be non-negative"
        )
    if (
        args.max_selected_long_pair_supported_terminal_mate_read_longest_unsupported_base_span_bases
        < 0
    ):
        parser.error(
            "--max-selected-long-pair-supported-terminal-mate-read-longest-unsupported-base-span-bases "
            "must be non-negative"
        )
    if args.min_selected_long_terminal_mate_extension_bases < 0:
        parser.error(
            "--min-selected-long-terminal-mate-extension-bases must be non-negative"
        )
    if not (0 <= args.min_selected_long_terminal_mate_extension_gap_closed_fraction <= 1):
        parser.error(
            "--min-selected-long-terminal-mate-extension-gap-closed-fraction "
            "must be between 0 and 1"
        )
    if args.max_selected_long_terminal_mate_extension_gap_bases < 0:
        parser.error(
            "--max-selected-long-terminal-mate-extension-gap-bases must be non-negative"
        )
    if args.max_selected_long_terminal_mate_extension_component_novel_kmers < 0:
        parser.error(
            "--max-selected-long-terminal-mate-extension-component-novel-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_long_terminal_mate_extension_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-long-terminal-mate-extension-component-novel-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if not (
        0
        <= args.min_selected_long_terminal_mate_extension_component_novel_source_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-long-terminal-mate-extension-component-novel-source-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if not (
        0
        <= args.min_selected_long_terminal_mate_extension_component_novel_target_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-long-terminal-mate-extension-component-novel-target-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if not (
        0
        <= args.min_selected_long_terminal_mate_extension_component_novel_dual_seed_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-long-terminal-mate-extension-component-novel-dual-seed-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if not (
        0
        <= args.min_selected_low_closure_high_novel_terminal_gap_closed_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-low-closure-high-novel-terminal-gap-closed-fraction "
            "must be between 0 and 1"
        )
    if not (
        0
        <= args.max_selected_low_closure_high_novel_terminal_component_novel_fraction
        <= 1
    ):
        parser.error(
            "--max-selected-low-closure-high-novel-terminal-component-novel-fraction "
            "must be between 0 and 1"
        )
    if (
        args.min_selected_long_terminal_mate_extension_source_exact_boundary_pair_support
        < 0
    ):
        parser.error(
            "--min-selected-long-terminal-mate-extension-source-exact-boundary-pair-support "
            "must be non-negative"
        )
    if args.min_selected_long_terminal_mate_extension_seed_pair_support < 0:
        parser.error(
            "--min-selected-long-terminal-mate-extension-seed-pair-support "
            "must be non-negative"
        )
    if (
        args.min_selected_long_terminal_mate_extension_chained_target_candidate_count
        < 0
    ):
        parser.error(
            "--min-selected-long-terminal-mate-extension-chained-target-candidate-count "
            "must be non-negative"
        )
    if args.min_selected_long_terminal_mate_extension_chained_target_overlap_bases < 0:
        parser.error(
            "--min-selected-long-terminal-mate-extension-chained-target-overlap-bases "
            "must be non-negative"
        )
    if args.max_selected_near_gap_pair_supported_mate_singleton_gap_bases < 0:
        parser.error(
            "--max-selected-near-gap-pair-supported-mate-singleton-gap-bases "
            "must be non-negative"
        )
    if args.max_selected_near_gap_pair_supported_mate_singleton_component_novel_kmers < 0:
        parser.error(
            "--max-selected-near-gap-pair-supported-mate-singleton-component-novel-kmers "
            "must be non-negative"
        )
    if (
        args.min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers
        < 0
    ):
        parser.error(
            "--min-selected-near-gap-pair-supported-mate-singleton-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-near-gap-pair-supported-mate-singleton-component-novel-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if args.max_selected_tight_gap_pair_supported_mate_singleton_gap_bases < 0:
        parser.error(
            "--max-selected-tight-gap-pair-supported-mate-singleton-gap-bases "
            "must be non-negative"
        )
    if args.max_selected_tight_gap_pair_supported_mate_singleton_component_novel_kmers < 0:
        parser.error(
            "--max-selected-tight-gap-pair-supported-mate-singleton-component-novel-kmers "
            "must be non-negative"
        )
    if (
        args.min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers
        < 0
    ):
        parser.error(
            "--min-selected-tight-gap-pair-supported-mate-singleton-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-tight-gap-pair-supported-mate-singleton-component-novel-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if args.max_selected_zero_novel_mate_chain_order_gap_bases < 0:
        parser.error(
            "--max-selected-zero-novel-mate-chain-order-gap-bases must be non-negative"
        )
    if args.min_selected_zero_novel_mate_chain_order_overlap_bases < 0:
        parser.error(
            "--min-selected-zero-novel-mate-chain-order-overlap-bases must be non-negative"
        )
    if args.min_selected_zero_novel_mate_chain_order_chained_source_candidate_count < 0:
        parser.error(
            "--min-selected-zero-novel-mate-chain-order-chained-source-candidate-count "
            "must be non-negative"
        )
    if args.min_selected_zero_novel_mate_chain_order_chained_overlap_bases < 0:
        parser.error(
            "--min-selected-zero-novel-mate-chain-order-chained-overlap-bases "
            "must be non-negative"
        )
    if args.min_selected_zero_novel_contained_mate_subpath_gap_bases < 0:
        parser.error(
            "--min-selected-zero-novel-contained-mate-subpath-gap-bases "
            "must be non-negative"
        )
    if args.max_selected_zero_novel_contained_mate_subpath_gap_bases < 0:
        parser.error(
            "--max-selected-zero-novel-contained-mate-subpath-gap-bases "
            "must be non-negative"
        )
    if (
        args.max_selected_zero_novel_contained_mate_subpath_gap_bases
        < args.min_selected_zero_novel_contained_mate_subpath_gap_bases
    ):
        parser.error(
            "--max-selected-zero-novel-contained-mate-subpath-gap-bases must be "
            "greater than or equal to "
            "--min-selected-zero-novel-contained-mate-subpath-gap-bases"
        )
    if args.min_selected_zero_novel_contained_mate_subpath_bases < 0:
        parser.error(
            "--min-selected-zero-novel-contained-mate-subpath-bases "
            "must be non-negative"
        )
    if args.min_selected_zero_novel_contained_mate_subpath_path_edge_count < 0:
        parser.error(
            "--min-selected-zero-novel-contained-mate-subpath-path-edge-count "
            "must be non-negative"
        )
    if args.min_selected_zero_novel_contained_mate_subpath_containing_record_count < 0:
        parser.error(
            "--min-selected-zero-novel-contained-mate-subpath-containing-record-count "
            "must be non-negative"
        )
    if args.min_selected_paired_mate_chain_total_source_candidate_count < 0:
        parser.error(
            "--min-selected-paired-mate-chain-total-source-candidate-count "
            "must be non-negative"
        )
    if args.min_selected_paired_mate_chain_max_overlap_bases < 0:
        parser.error("--min-selected-paired-mate-chain-max-overlap-bases must be non-negative")
    if args.max_selected_paired_mate_chain_gap_bases < -1:
        parser.error("--max-selected-paired-mate-chain-gap-bases must be at least -1")
    if args.max_selected_paired_mate_chain_path_edge_count < -1:
        parser.error(
            "--max-selected-paired-mate-chain-path-edge-count must be at least -1"
        )
    if args.max_selected_paired_mate_chain_single_source_pair_supported_kmers < -1:
        parser.error(
            "--max-selected-paired-mate-chain-single-source-pair-supported-kmers "
            "must be at least -1"
        )
    if args.min_selected_paired_mate_chain_component_novel_pair_supported_kmers < 0:
        parser.error(
            "--min-selected-paired-mate-chain-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_paired_mate_chain_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-paired-mate-chain-component-novel-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if args.min_selected_high_sourcepair_paired_mate_chain_total_source_candidate_count < 0:
        parser.error(
            "--min-selected-high-sourcepair-paired-mate-chain-total-source-candidate-count "
            "must be non-negative"
        )
    if args.min_selected_high_sourcepair_paired_mate_chain_min_overlap_bases < 0:
        parser.error(
            "--min-selected-high-sourcepair-paired-mate-chain-min-overlap-bases "
            "must be non-negative"
        )
    if args.max_selected_high_sourcepair_paired_mate_chain_component_novel_kmers < 0:
        parser.error(
            "--max-selected-high-sourcepair-paired-mate-chain-component-novel-kmers "
            "must be non-negative"
        )
    if (
        args.min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_kmers
        < 0
    ):
        parser.error(
            "--min-selected-high-sourcepair-paired-mate-chain-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-high-sourcepair-paired-mate-chain-component-novel-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if (
        args.min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_kmers
        < 0
    ):
        parser.error(
            "--min-selected-high-sourcepair-paired-mate-chain-single-source-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-high-sourcepair-paired-mate-chain-single-source-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if (
        args.min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers
        < 0
    ):
        parser.error(
            "--min-selected-seed-pair-mate-singleton-component-novel-source-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-seed-pair-mate-singleton-component-novel-source-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if args.max_selected_low_novel_seed_pair_mate_singleton_component_novel_kmers < 0:
        parser.error(
            "--max-selected-low-novel-seed-pair-mate-singleton-component-novel-kmers "
            "must be non-negative"
        )
    if (
        args.min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_kmers
        < 0
    ):
        parser.error(
            "--min-selected-low-novel-seed-pair-mate-singleton-component-novel-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-low-novel-seed-pair-mate-singleton-component-novel-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if (
        args.min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers
        < 0
    ):
        parser.error(
            "--min-selected-low-novel-seed-pair-mate-singleton-component-novel-source-pair-supported-kmers "
            "must be non-negative"
        )
    if not (
        0
        <= args.min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction
        <= 1
    ):
        parser.error(
            "--min-selected-low-novel-seed-pair-mate-singleton-component-novel-source-pair-supported-fraction "
            "must be between 0 and 1"
        )
    if args.max_paths <= 0:
        parser.error("--max-paths must be positive")
    if args.carrier_avoidance_max_paths <= 0:
        parser.error("--carrier-avoidance-max-paths must be positive")
    if args.carrier_avoidance_max_node_visits <= 0:
        parser.error("--carrier-avoidance-max-node-visits must be positive")

    component_records = read_fasta(args.component_fasta)
    terminal_rows = filtered_terminal_rows(read_tsv(args.terminal_pair_windows), args)
    mate_rows = filtered_mate_rows(read_tsv(args.mate_chains), args)
    mate_fasta = {record.name: record for record in read_fasta(args.mate_chain_fasta)}
    swissprot_record_index = (
        read_swissprot_candidate_record_specs(args.swissprot_candidate_records)
        if args.swissprot_candidate_records
        else {}
    )
    terminal_segments = build_terminal_segments(
        terminal_rows,
        component_records,
        swissprot_record_index,
    )
    mate_segments = build_mate_segments(
        mate_rows,
        mate_fasta,
        component_records,
        args,
        swissprot_record_index,
    )
    left_reads = read_fastx(args.left)
    right_reads = read_fastx(args.right)
    reads = left_reads + right_reads
    read_pairs = list(zip(left_reads, right_reads, strict=False))
    graph = build_kmer_graph(reads, args.walk_k, args.min_edge_count, args.scan_revcomp_reads)
    fallback_graph = (
        build_kmer_graph(
            reads,
            args.fallback_no_local_walk_k,
            args.min_edge_count,
            args.scan_revcomp_reads,
        )
        if args.fallback_no_local_walk_k is not None
        else None
    )
    read_trim_counts = selected_read_kmer_trim_counts(reads, args)
    read_support_counts = selected_read_kmer_support_counts(reads, args)
    component_pair_kmer_sets = selected_component_read_pair_kmer_sets(read_pairs, args)
    component_pair_counts = selected_component_read_pair_counts_from_kmer_sets(
        component_pair_kmer_sets
    )
    component_evidence = build_component_selection_evidence(
        component_records,
        args,
        component_pair_counts,
        read_pairs,
        component_pair_kmer_sets,
    )

    rows = probe_pairs(
        terminal_segments + mate_segments,
        graph,
        fallback_graph,
        args,
        read_trim_counts,
        read_support_counts,
        component_evidence,
        read_pairs,
    )
    rows.sort(key=row_sort_key)
    for index, row in enumerate(rows, start=1):
        row["bridge_id"] = f"terminal_mate_bridge_candidate_{index}"
    annotate_bridge_selection_evidence(
        rows,
        args,
        read_trim_counts,
        read_support_counts,
        component_evidence,
    )
    if args.swissprot_candidate_records:
        annotate_swissprot_bridge_evidence(rows, swissprot_record_index, args)
    annotate_protein_fallback_evidence(rows, args)

    selected = select_materialization_rows(
        rows,
        args,
        {record.name for record in component_records},
        read_trim_counts,
    )
    materialized = materialized_records(selected)
    drops = dropped_component_records(
        selected,
        args.drop_terminal_records,
        args.drop_selected_contained_terminal_records,
    )
    write_tsv(args.out, rows, BRIDGE_FIELDS)
    if args.selected_out:
        write_tsv(args.selected_out, selected, BRIDGE_FIELDS)
    if args.fasta_out:
        write_fasta_records(args.fasta_out, materialized)
    if args.drop_list_out:
        write_drop_list(args.drop_list_out, drops)
    replay_records = replay_output_records(component_records, drops, materialized)
    if args.replay_out:
        write_fasta_records(args.replay_out, replay_records)
    write_tsv(
        args.summary_out,
        [
            summary_row(
                terminal_rows,
                terminal_segments,
                mate_segments,
                rows,
                selected,
                drops,
                replay_records if args.replay_out else [],
                read_trim_counts,
                args,
            )
        ],
        SUMMARY_FIELDS,
    )
    return 0


def apply_partial_to_full_selection_preset(args: argparse.Namespace) -> None:
    preset = getattr(args, "partial_to_full_selection_preset", "none")
    if preset == "none":
        return
    for key, value in PARTIAL_TO_FULL_SELECTION_PRESETS[preset].items():
        setattr(args, key, value)


def filtered_terminal_rows(rows: list[dict[str, str]], args: argparse.Namespace) -> list[dict[str, str]]:
    out = []
    terminal_records = set(args.terminal_record)
    for row in rows:
        if row.get("status") != "terminal_pair_window_candidate":
            continue
        if args.label and row.get("label", "") != args.label:
            continue
        if args.side != "both" and row.get("terminal_side", "") != args.side:
            continue
        if terminal_records and row.get("terminal_record", "") not in terminal_records:
            continue
        if row.get("record_orientation", "+") != "+":
            continue
        if args.require_safe and not has_role(row, "safe"):
            continue
        out.append(row)
    return out


def filtered_mate_rows(rows: list[dict[str, str]], args: argparse.Namespace) -> list[dict[str, str]]:
    out = []
    for row in rows:
        if row.get("status") not in {"chained", "unchained"}:
            continue
        if args.label and row.get("label", "") != args.label:
            continue
        if args.require_safe and not has_role(row, "safe"):
            continue
        out.append(row)
    return out


def read_swissprot_candidate_record_specs(
    specs: list[str],
) -> dict[str, dict[str, str] | None]:
    record_index: dict[str, dict[str, str] | None] = {}
    for spec in specs:
        _label, path = parse_input_spec(spec)
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                record_id = row.get("record_id", "")
                if not record_id:
                    continue
                if record_id in record_index:
                    record_index[record_id] = None
                else:
                    record_index[record_id] = row
    return record_index


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.stem, path


def annotate_swissprot_bridge_evidence(
    rows: list[dict[str, str]],
    record_index: dict[str, dict[str, str] | None],
    args: argparse.Namespace,
) -> None:
    for row in rows:
        for side in ("source", "target"):
            annotate_swissprot_bridge_endpoint(row, side, record_index)
        row["bridge_swissprot_protein_supported"] = str(
            endpoint_swissprot_supported(row, "source", args)
            or endpoint_swissprot_supported(row, "target", args)
        ).lower()
        row["bridge_swissprot_full_status_protein_supported"] = str(
            endpoint_full_status_swissprot_supported(row, "source", args)
            or endpoint_full_status_swissprot_supported(row, "target", args)
        ).lower()


def annotate_protein_fallback_evidence(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> None:
    for row in rows:
        gate = protein_fallback_gate(row, args)
        row["protein_fallback_gate"] = gate
        row["protein_fallback_eligible"] = str(gate == "eligible").lower()


def protein_fallback_gate(row: dict[str, str], args: argparse.Namespace) -> str:
    if row.get("status", "") != "no_local_walk":
        return "not_no_local_walk"
    if row.get("source_kind", "") != "terminal" or row.get("target_kind", "") != "mate":
        return "not_source_terminal_to_mate"
    if row.get("source_orientation", "") != "+" or row.get("target_orientation", "") != "+":
        return "non_plus_orientation"
    if not parse_bool(row.get("bridge_swissprot_full_status_protein_supported", "")):
        return "no_full_status_protein_support"
    if (
        parse_int(row.get("source_target_seed_pair_support", "0"))
        < args.protein_fallback_min_source_target_seed_pair_support
    ):
        return "low_source_target_seed_pair_support"
    if (
        parse_int(row.get("source_terminal_exact_boundary_pair_support", "0"))
        < args.protein_fallback_min_terminal_exact_boundary_pair_support
    ):
        return "low_terminal_exact_boundary_pair_support"
    if (
        parse_int(row.get("source_terminal_gap_bases", "0"))
        > args.protein_fallback_max_terminal_gap_bases
    ):
        return "terminal_gap_too_large"
    return "eligible"


def protein_fallback_surface_row(row: dict[str, str], args: argparse.Namespace) -> bool:
    return (
        row.get("status", "") == "no_local_walk"
        and row.get("source_kind", "") == "terminal"
        and row.get("target_kind", "") == "mate"
        and row.get("source_orientation", "") == "+"
        and row.get("target_orientation", "") == "+"
        and parse_bool(row.get("bridge_swissprot_full_status_protein_supported", ""))
    )


def annotate_swissprot_bridge_endpoint(
    row: dict[str, str],
    side: str,
    record_index: dict[str, dict[str, str] | None],
) -> None:
    prefix = f"{side}_swissprot_"
    annotation = record_index.get(row.get(f"{side}_record", ""))
    if annotation is None:
        for field in [
            "protein_guidance_class",
            "top_query_cover_fraction",
            "top_bitscore",
            "top_accession",
            "mate_chain_full_status",
        ]:
            row[f"{prefix}{field}"] = ""
        return
    row[f"{prefix}protein_guidance_class"] = annotation.get(
        "protein_guidance_class",
        "",
    )
    row[f"{prefix}top_query_cover_fraction"] = annotation.get(
        "top_query_cover_fraction",
        "",
    )
    row[f"{prefix}top_bitscore"] = annotation.get("top_bitscore", "")
    row[f"{prefix}top_accession"] = annotation.get("top_accession", "")
    row[f"{prefix}mate_chain_full_status"] = annotation.get(
        "mate_chain_full_status",
        "",
    )


def endpoint_swissprot_supported(
    row: dict[str, str],
    side: str,
    args: argparse.Namespace,
) -> bool:
    classes = set(args.swissprot_protein_class or ["strong_unique"])
    return (
        row.get(f"{side}_swissprot_protein_guidance_class", "") in classes
        and parse_float(row.get(f"{side}_swissprot_top_query_cover_fraction", "0"))
        >= args.swissprot_min_top_query_cover_fraction
    )


def endpoint_full_status_swissprot_supported(
    row: dict[str, str],
    side: str,
    args: argparse.Namespace,
) -> bool:
    return (
        endpoint_swissprot_supported(row, side, args)
        and row.get(f"{side}_swissprot_mate_chain_full_status", "").lower() == "true"
    )


def segment_swissprot_supported(segment: Segment, args: argparse.Namespace) -> bool:
    classes = set(args.swissprot_protein_class or ["strong_unique"])
    return (
        segment.swissprot_protein_guidance_class in classes
        and parse_float(segment.swissprot_top_query_cover_fraction)
        >= args.swissprot_min_top_query_cover_fraction
    )


def segment_full_status_swissprot_supported(
    segment: Segment,
    args: argparse.Namespace,
) -> bool:
    return (
        segment_swissprot_supported(segment, args)
        and segment.swissprot_mate_chain_full_status.lower() == "true"
    )


def build_terminal_segments(
    rows: list[dict[str, str]],
    component_records: list[FastaRecord],
    swissprot_records: dict[str, dict[str, str] | None] | None = None,
) -> list[Segment]:
    grouped: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    for row in rows:
        key = (row.get("label", ""), row.get("gene_id", ""), row.get("terminal_record", ""))
        grouped.setdefault(key, []).append(row)

    segments: list[Segment] = []
    for (label, gene_id, terminal_record), group in grouped.items():
        record = find_component_record(component_records, terminal_record)
        if record is None:
            continue
        segments.append(
            Segment(
                kind="terminal",
                record=terminal_record,
                component_record=record.name,
                seq=record.seq,
                terminal_sides=join_ordered(row.get("terminal_side", "") for row in group),
                label=label,
                gene_id=gene_id,
                transcripts=join_ordered(row.get("transcript", "") for row in group),
                guard_roles=join_roles(group),
                terminal_pair_support=max_group_value(group, "pair_support"),
                terminal_exact_boundary_pair_support=max_group_value(
                    group,
                    "exact_boundary_pair_support",
                ),
                terminal_supported_window_count=max_group_value(
                    group,
                    "supported_window_count",
                ),
                terminal_gap_bases=min_group_value(group, "gap_bases"),
                terminal_anchor_bases=max_group_value(group, "anchor_bases"),
                **segment_swissprot_fields(terminal_record, swissprot_records),
            )
        )
    return segments


def build_mate_segments(
    rows: list[dict[str, str]],
    mate_fasta: dict[str, FastaRecord],
    component_records: list[FastaRecord],
    args: argparse.Namespace,
    swissprot_records: dict[str, dict[str, str] | None] | None = None,
) -> list[Segment]:
    segments: list[Segment] = []
    for row in rows:
        output_id = row.get("output_id", "")
        fasta = mate_fasta.get(output_id)
        component = find_component_record(component_records, output_id)
        if fasta is None and component is None:
            continue
        seq = (component or fasta).seq
        component_record = component.name if component else output_id
        segments.append(
            Segment(
                kind="mate",
                record=output_id,
                component_record=component_record,
                seq=seq,
                terminal_sides="",
                label=row.get("label", ""),
                gene_id=row.get("gene_id", ""),
                transcripts=row.get("transcripts", ""),
                guard_roles=row.get("guard_roles", ""),
                mate_status=row.get("status", ""),
                mate_source_candidate_count=row.get("source_candidate_count", "0"),
                mate_min_overlap_bases=row.get("min_overlap_bases", "0"),
                **segment_swissprot_fields(output_id, swissprot_records),
            )
        )
    return segments


def segment_swissprot_fields(
    record_id: str,
    record_index: dict[str, dict[str, str] | None] | None,
) -> dict[str, str]:
    annotation = (record_index or {}).get(record_id)
    if annotation is None:
        return {}
    return {
        "swissprot_protein_guidance_class": annotation.get(
            "protein_guidance_class",
            "",
        ),
        "swissprot_top_query_cover_fraction": annotation.get(
            "top_query_cover_fraction",
            "0",
        ),
        "swissprot_top_bitscore": annotation.get("top_bitscore", ""),
        "swissprot_top_accession": annotation.get("top_accession", ""),
        "swissprot_mate_chain_full_status": annotation.get(
            "mate_chain_full_status",
            "",
        ),
    }


def probe_pairs(
    segments: list[Segment],
    graph: dict[str, dict[str, int]],
    fallback_graph: dict[str, dict[str, int]] | None,
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
    read_support_counts: Counter[str] | None = None,
    component_evidence: ComponentSelectionEvidence | None = None,
    read_pairs: list[tuple[str, str]] | None = None,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    oriented = oriented_segments(segments, args)
    for source in oriented:
        for target in oriented:
            if not eligible_pair(source, target):
                continue
            rows.append(
                probe_pair(
                    source,
                    target,
                    graph,
                    fallback_graph,
                    args,
                    read_trim_counts,
                    read_support_counts,
                    component_evidence,
                    read_pairs,
                )
            )
    return rows


def oriented_segments(
    segments: list[Segment],
    args: argparse.Namespace,
) -> list[OrientedSegment]:
    out: list[OrientedSegment] = []
    for segment in segments:
        for orientation in segment_orientations(segment, args):
            seq = segment.seq if orientation == "+" else reverse_complement(segment.seq)
            out.append(OrientedSegment(segment, orientation, seq))
    return out


def segment_orientations(segment: Segment, args: argparse.Namespace) -> list[str]:
    if segment.kind == "mate":
        return ["+", "-"] if args.mate_orientations == "both" else ["+"]
    if args.terminal_orientations == "both":
        return ["+", "-"]
    if args.terminal_orientations == "side-aware":
        sides = set(segment.terminal_sides.split(";"))
        out = []
        if "right" in sides:
            out.append("+")
        if "left" in sides:
            out.append("-")
        return out or ["+"]
    return ["+"]


def eligible_pair(source: OrientedSegment, target: OrientedSegment) -> bool:
    if source.segment.component_record == target.segment.component_record:
        return False
    if source.segment.label != target.segment.label:
        return False
    if source.segment.gene_id != target.segment.gene_id:
        return False
    if source.segment.kind == "terminal" and target.segment.kind == "terminal":
        return False
    return True


def source_target_seed_pair_support(
    source_seed: str,
    target_seed: str,
    read_pairs: list[tuple[str, str]],
    scan_revcomp: bool,
) -> int:
    if not source_seed or not target_seed:
        return 0
    return sum(
        (
            read_contains_seed(left, source_seed, scan_revcomp)
            and read_contains_seed(right, target_seed, scan_revcomp)
        )
        or (
            read_contains_seed(right, source_seed, scan_revcomp)
            and read_contains_seed(left, target_seed, scan_revcomp)
        )
        for left, right in read_pairs
    )


def read_contains_seed(read: str, seed: str, scan_revcomp: bool) -> bool:
    read = read.upper()
    seed = seed.upper()
    if seed in read:
        return True
    return scan_revcomp and reverse_complement(seed) in read


def probe_pair(
    source: OrientedSegment,
    target: OrientedSegment,
    graph: dict[str, dict[str, int]],
    fallback_graph: dict[str, dict[str, int]] | None,
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
    read_support_counts: Counter[str] | None = None,
    component_evidence: ComponentSelectionEvidence | None = None,
    read_pairs: list[tuple[str, str]] | None = None,
) -> dict[str, str]:
    if len(source.seq) < args.walk_k or len(target.seq) < args.walk_k:
        return result_row(source, target, "seed_too_short", "", "", None, args, read_pairs)
    source_seed = source.seq[-args.walk_k :]
    target_seed = target.seq[: args.walk_k]
    walk = find_local_walk(
        graph,
        source_seed,
        target_seed,
        args.max_extension_bases,
        args.max_states,
        args.max_paths,
    )
    if walk is None:
        fallback_row = fallback_no_local_walk_result_row(
            source,
            target,
            fallback_graph,
            source_seed,
            target_seed,
            args,
            read_trim_counts,
            read_support_counts,
            component_evidence,
            read_pairs,
        )
        if fallback_row is not None:
            return fallback_row
        return result_row(
            source,
            target,
            "no_local_walk",
            source_seed,
            target_seed,
            None,
            args,
            read_pairs,
        )
    if walk.state_limit_hit:
        return result_row(
            source,
            target,
            "state_limit",
            source_seed,
            target_seed,
            walk,
            args,
            read_pairs,
        )
    if walk.paths_found > 1:
        row = result_row(
            source,
            target,
            "ambiguous_local_walk",
            source_seed,
            target_seed,
            walk,
            args,
            read_pairs,
        )
        return carrier_avoiding_result_row(
            row,
            source,
            target,
            graph,
            args,
            source_seed,
            target_seed,
            read_trim_counts,
            read_support_counts,
            component_evidence,
            read_pairs,
        )
    status = "local_walk_bridge"
    row = result_row(
        source,
        target,
        status,
        source_seed,
        target_seed,
        walk,
        args,
        read_pairs,
    )
    return carrier_avoiding_result_row(
        row,
        source,
        target,
        graph,
        args,
        source_seed,
        target_seed,
        read_trim_counts,
        read_support_counts,
        component_evidence,
        read_pairs,
    )


def fallback_no_local_walk_result_row(
    source: OrientedSegment,
    target: OrientedSegment,
    fallback_graph: dict[str, dict[str, int]] | None,
    original_source_seed: str,
    original_target_seed: str,
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
    read_support_counts: Counter[str] | None,
    component_evidence: ComponentSelectionEvidence | None,
    read_pairs: list[tuple[str, str]] | None = None,
) -> dict[str, str] | None:
    fallback_k = getattr(args, "fallback_no_local_walk_k", None)
    if fallback_graph is None or fallback_k is None:
        return None
    if not fallback_no_local_walk_candidate_allowed(
        source,
        target,
        original_source_seed,
        original_target_seed,
        args,
        read_pairs,
    ):
        return None
    if len(source.seq) < fallback_k or len(target.seq) < fallback_k:
        return None
    source_seed = source.seq[-fallback_k:]
    target_seed = target.seq[:fallback_k]
    walk = find_local_walk(
        fallback_graph,
        source_seed,
        target_seed,
        args.max_extension_bases,
        args.max_states,
        args.max_paths,
    )
    if walk is None or walk.state_limit_hit or walk.paths_found != 1:
        return None
    row = result_row(
        source,
        target,
        "fallback_local_walk_bridge",
        source_seed,
        target_seed,
        walk,
        args,
        read_pairs,
        walk_k=fallback_k,
    )
    row = carrier_avoiding_result_row(
        row,
        source,
        target,
        fallback_graph,
        args,
        source_seed,
        target_seed,
        read_trim_counts,
        read_support_counts,
        component_evidence,
        read_pairs,
    )
    annotate_fallback_alternate_walk_evidence(
        row,
        source,
        target,
        fallback_graph,
        args,
        source_seed,
        target_seed,
        read_trim_counts,
        read_support_counts,
        component_evidence,
        read_pairs,
        fallback_k,
    )
    return row


def annotate_fallback_alternate_walk_evidence(
    row: dict[str, str],
    source: OrientedSegment,
    target: OrientedSegment,
    graph: dict[str, dict[str, int]],
    args: argparse.Namespace,
    source_seed: str,
    target_seed: str,
    read_trim_counts: Counter[str] | None,
    read_support_counts: Counter[str] | None,
    component_evidence: ComponentSelectionEvidence | None,
    read_pairs: list[tuple[str, str]] | None,
    walk_k: int,
) -> None:
    max_paths = getattr(args, "fallback_alternate_max_paths", 0)
    if max_paths <= 0 or read_support_counts is None or component_evidence is None:
        return

    walks = find_local_walk_candidates(
        graph,
        source_seed,
        target_seed,
        args.max_extension_bases,
        args.max_states,
        max_paths,
        getattr(args, "fallback_alternate_max_node_visits", 8),
    )
    current_sequence = row.get("bridge_sequence", "")
    candidates = [
        result_row(
            source,
            target,
            "fallback_local_walk_bridge",
            source_seed,
            target_seed,
            walk,
            args,
            read_pairs,
            walk_k=walk_k,
        )
        for walk in walks
        if not walk.state_limit_hit
    ]
    candidates = [
        candidate
        for candidate in candidates
        if candidate.get("bridge_sequence", "") != current_sequence
    ]
    if not candidates:
        return

    annotate_bridge_selection_evidence(
        candidates,
        args,
        read_trim_counts,
        read_support_counts,
        component_evidence,
    )
    row["fallback_alternate_walk_rows"] = str(len(candidates))
    row["fallback_alternate_target_suffix_supported_rows"] = str(
        sum(
            parse_int(
                candidate.get(
                    "selected_component_novel_target_pair_supported_suffix_bases",
                    "0",
                )
            )
            > 0
            for candidate in candidates
        )
    )
    row["fallback_alternate_dual_suffix_supported_rows"] = str(
        sum(
            parse_int(
                candidate.get(
                    "selected_component_novel_dual_seed_pair_supported_suffix_bases",
                    "0",
                )
            )
            > 0
            for candidate in candidates
        )
    )

    best = sorted(candidates, key=fallback_alternate_candidate_key)[0]
    row["fallback_alternate_best_target_pair_supported_fraction"] = best.get(
        "selected_component_novel_target_pair_supported_fraction",
        "0",
    )
    row["fallback_alternate_best_target_pair_supported_base_spans"] = best.get(
        "selected_component_novel_target_pair_supported_base_spans",
        "",
    )
    row["fallback_alternate_best_target_pair_supported_suffix_bases"] = best.get(
        "selected_component_novel_target_pair_supported_suffix_bases",
        "0",
    )
    row["fallback_alternate_best_dual_seed_pair_supported_fraction"] = best.get(
        "selected_component_novel_dual_seed_pair_supported_fraction",
        "0",
    )
    row["fallback_alternate_best_dual_seed_pair_supported_base_spans"] = best.get(
        "selected_component_novel_dual_seed_pair_supported_base_spans",
        "",
    )
    row["fallback_alternate_best_dual_seed_pair_supported_suffix_bases"] = best.get(
        "selected_component_novel_dual_seed_pair_supported_suffix_bases",
        "0",
    )
    row["fallback_alternate_best_component_novel_kmers"] = best.get(
        "selected_component_novel_kmers",
        "0",
    )
    row["fallback_alternate_best_walk_extension_bases"] = best.get(
        "walk_extension_bases",
        "0",
    )
    row["fallback_alternate_best_gap_equivalent_bases"] = best.get(
        "gap_equivalent_bases",
        "0",
    )


def fallback_alternate_candidate_key(row: dict[str, str]) -> tuple:
    return (
        -parse_int(
            row.get("selected_component_novel_dual_seed_pair_supported_suffix_bases", "0")
        ),
        -parse_float(
            row.get("selected_component_novel_dual_seed_pair_supported_fraction", "0")
        ),
        -parse_int(
            row.get("selected_component_novel_target_pair_supported_suffix_bases", "0")
        ),
        -parse_float(
            row.get("selected_component_novel_target_pair_supported_fraction", "0")
        ),
        -parse_int(row.get("path_min_edge_count", "0")),
        parse_int(row.get("selected_component_novel_kmers", "0")),
        parse_int(row.get("gap_equivalent_bases", "0")),
        parse_int(row.get("walk_extension_bases", "0")),
    )


def fallback_no_local_walk_candidate_allowed(
    source: OrientedSegment,
    target: OrientedSegment,
    source_seed: str,
    target_seed: str,
    args: argparse.Namespace,
    read_pairs: list[tuple[str, str]] | None = None,
) -> bool:
    if source.segment.kind != "terminal" or target.segment.kind != "mate":
        return False
    if source.orientation != "+" or target.orientation != "+":
        return False
    if getattr(args, "fallback_no_local_walk_require_full_status_protein_support", False):
        if not (
            segment_full_status_swissprot_supported(source.segment, args)
            or segment_full_status_swissprot_supported(target.segment, args)
        ):
            return False
    if (
        parse_int(source.segment.terminal_exact_boundary_pair_support)
        < args.fallback_no_local_walk_min_source_exact_boundary_pair_support
    ):
        return False
    if (
        parse_int(source.segment.terminal_gap_bases)
        > args.fallback_no_local_walk_max_terminal_gap_bases
    ):
        return False
    seed_support = source_target_seed_pair_support(
        source_seed,
        target_seed,
        read_pairs or [],
        getattr(args, "scan_revcomp_reads", True),
    )
    if seed_support < args.fallback_no_local_walk_min_source_target_seed_pair_support:
        return False
    if target.segment.mate_status == "unchained":
        return parse_int(target.segment.mate_source_candidate_count) == 1
    if target.segment.mate_status != "chained":
        return False
    if (
        parse_int(target.segment.mate_source_candidate_count)
        < args.fallback_no_local_walk_min_chained_target_candidate_count
    ):
        return False
    return (
        parse_int(target.segment.mate_min_overlap_bases)
        >= args.fallback_no_local_walk_min_chained_target_overlap_bases
    )


def result_row(
    source: OrientedSegment,
    target: OrientedSegment,
    status: str,
    source_seed: str,
    target_seed: str,
    walk,
    args: argparse.Namespace,
    read_pairs: list[tuple[str, str]] | None = None,
    walk_k: int | None = None,
) -> dict[str, str]:
    effective_walk_k = walk_k if walk_k is not None else args.walk_k
    extension = walk.extension_bases if walk else 0
    overlap_equivalent = max(0, effective_walk_k - extension) if walk else 0
    gap_equivalent = max(0, extension - effective_walk_k) if walk else 0
    sequence = (
        output_bridge_sequence(source, target, walk.sequence, effective_walk_k)
        if walk
        else ""
    )
    boundary = terminal_boundary_info(source, target, sequence)
    ready = (
        status in {"local_walk_bridge", "fallback_local_walk_bridge"}
        and walk is not None
        and walk.min_edge_count >= args.ready_min_path_edge_count
        and (not args.require_safe or both_safe(source.segment, target.segment))
    )
    return {
        "bridge_id": "",
        "status": status,
        "label": source.segment.label,
        "gene_id": source.segment.gene_id,
        "transcripts": join_ordered([source.segment.transcripts, target.segment.transcripts]),
        "guard_roles": join_ordered([source.segment.guard_roles, target.segment.guard_roles]),
        "source_kind": source.segment.kind,
        "source_record": source.segment.record,
        "source_component_record": source.segment.component_record,
        "source_orientation": source.orientation,
        "source_bases": str(len(source.seq)),
        "source_terminal_pair_support": source.segment.terminal_pair_support,
        "source_terminal_exact_boundary_pair_support": (
            source.segment.terminal_exact_boundary_pair_support
        ),
        "source_terminal_supported_window_count": (
            source.segment.terminal_supported_window_count
        ),
        "source_terminal_gap_bases": source.segment.terminal_gap_bases,
        "source_terminal_anchor_bases": source.segment.terminal_anchor_bases,
        "source_mate_status": source.segment.mate_status,
        "source_mate_source_candidate_count": source.segment.mate_source_candidate_count,
        "source_mate_min_overlap_bases": source.segment.mate_min_overlap_bases,
        "target_kind": target.segment.kind,
        "target_record": target.segment.record,
        "target_component_record": target.segment.component_record,
        "target_orientation": target.orientation,
        "target_bases": str(len(target.seq)),
        "target_terminal_pair_support": target.segment.terminal_pair_support,
        "target_terminal_exact_boundary_pair_support": (
            target.segment.terminal_exact_boundary_pair_support
        ),
        "target_terminal_supported_window_count": (
            target.segment.terminal_supported_window_count
        ),
        "target_terminal_gap_bases": target.segment.terminal_gap_bases,
        "target_terminal_anchor_bases": target.segment.terminal_anchor_bases,
        "target_mate_status": target.segment.mate_status,
        "target_mate_source_candidate_count": target.segment.mate_source_candidate_count,
        "target_mate_min_overlap_bases": target.segment.mate_min_overlap_bases,
        "source_target_seed_pair_support": str(
            source_target_seed_pair_support(
                source_seed,
                target_seed,
                read_pairs or [],
                getattr(args, "scan_revcomp_reads", True),
            )
        ),
        "walk_k": str(effective_walk_k),
        "source_seed": source_seed,
        "target_seed": target_seed,
        "walk_extension_bases": str(extension),
        "overlap_equivalent_bases": str(overlap_equivalent),
        "gap_equivalent_bases": str(gap_equivalent),
        "paths_found": str(walk.paths_found if walk else 0),
        "path_min_edge_count": str(walk.min_edge_count if walk else 0),
        "states_visited": str(walk.states_visited if walk else 0),
        "carrier_avoidance_status": "",
        "carrier_avoidance_raw_paths_found": "0",
        "carrier_avoidance_rejected_paths": "0",
        "carrier_avoidance_accepted_paths": "0",
        "bridged_bases": str(len(sequence)),
        "bridge_sequence": sequence,
        "terminal_boundary_side": boundary["terminal_boundary_side"],
        "terminal_record_offset": boundary["terminal_record_offset"],
        "terminal_record_occurrences": boundary["terminal_record_occurrences"],
        "terminal_boundary_extension_bases": boundary["terminal_boundary_extension_bases"],
        "selected_trim_left_bases": "0",
        "selected_trim_right_bases": "0",
        "selected_read_kmer_trim_left_bases": "0",
        "selected_read_kmer_trim_right_bases": "0",
        "selected_read_unsupported_island_trim_left_bases": "0",
        "selected_read_unsupported_island_trim_right_bases": "0",
        "selected_read_kmer_support_k": str(args.selected_read_kmer_support_k),
        "selected_read_kmers": "0",
        "selected_read_supported_kmers": "0",
        "selected_read_unsupported_kmers": "0",
        "selected_read_support_fraction": "0",
        "selected_read_unsupported_kmer_run_count": "0",
        "selected_read_unsupported_kmer_run_offsets": "",
        "selected_read_unsupported_base_span_count": "0",
        "selected_read_unsupported_base_spans": "",
        "selected_read_internal_unsupported_base_span_count": "0",
        "selected_read_longest_unsupported_base_span_bases": "0",
        "selected_read_supported_prefix_bases": "0",
        "selected_read_supported_suffix_bases": "0",
        "selected_terminal_extension_bases": "0",
        "selected_terminal_extension_read_kmers": "0",
        "selected_terminal_extension_read_supported_kmers": "0",
        "selected_terminal_extension_read_unsupported_kmers": "0",
        "selected_terminal_extension_read_support_fraction": "0",
        "selected_terminal_extension_read_unsupported_base_spans": "",
        "selected_terminal_extension_read_supported_prefix_bases": "0",
        "selected_terminal_extension_read_supported_suffix_bases": "0",
        "selected_terminal_gap_closed_fraction": "0",
        "selected_terminal_gap_overrun_bases": "0",
        "selected_terminal_gap_remaining_bases": "0",
        "selected_terminal_extension_carrier_duplicate": "false",
        "selected_terminal_extension_best_carrier_record": "",
        "selected_terminal_extension_best_carrier_orientation": "",
        "selected_terminal_extension_best_carrier_source_offset": "",
        "selected_terminal_extension_best_carrier_match_bases": "0",
        "selected_terminal_extension_best_carrier_match_fraction": "0",
        "selected_terminal_extension_best_carrier_available_bases": "0",
        "selected_component_kmer_k": str(args.selected_component_kmer_k),
        "selected_component_kmers": "0",
        "selected_component_existing_kmers": "0",
        "selected_component_novel_kmers": "0",
        "selected_component_novel_fraction": "0",
        "selected_component_novel_pair_supported_kmers": "0",
        "selected_component_novel_pair_supported_fraction": "0",
        "selected_component_novel_source_pair_supported_kmers": "0",
        "selected_component_novel_source_pair_supported_fraction": "0",
        "selected_component_novel_single_source_pair_supported_kmers": "0",
        "selected_component_novel_single_source_pair_supported_fraction": "0",
        "selected_component_novel_target_pair_supported_kmers": "0",
        "selected_component_novel_target_pair_supported_fraction": "0",
        "selected_component_novel_dual_seed_pair_supported_kmers": "0",
        "selected_component_novel_dual_seed_pair_supported_fraction": "0",
        "selected_component_novel_target_pair_supported_base_spans": "",
        "selected_component_novel_target_pair_supported_prefix_bases": "0",
        "selected_component_novel_target_pair_supported_suffix_bases": "0",
        "selected_component_novel_dual_seed_pair_supported_base_spans": "",
        "selected_component_novel_dual_seed_pair_supported_prefix_bases": "0",
        "selected_component_novel_dual_seed_pair_supported_suffix_bases": "0",
        "fallback_alternate_walk_rows": "0",
        "fallback_alternate_target_suffix_supported_rows": "0",
        "fallback_alternate_dual_suffix_supported_rows": "0",
        "fallback_alternate_best_target_pair_supported_fraction": "0",
        "fallback_alternate_best_target_pair_supported_base_spans": "",
        "fallback_alternate_best_target_pair_supported_suffix_bases": "0",
        "fallback_alternate_best_dual_seed_pair_supported_fraction": "0",
        "fallback_alternate_best_dual_seed_pair_supported_base_spans": "",
        "fallback_alternate_best_dual_seed_pair_supported_suffix_bases": "0",
        "fallback_alternate_best_component_novel_kmers": "0",
        "fallback_alternate_best_walk_extension_bases": "0",
        "fallback_alternate_best_gap_equivalent_bases": "0",
        "selected_component_contained": "false",
        "selected_component_containing_record_count": "0",
        "selected_component_containing_records": "",
        "materialized_bases": "",
        "added_bases": "0",
        "materialization_ready": "true" if ready else "false",
        "selected": "false",
        "materialized_record": "",
        "selection_reason": selection_reason(args) if ready else "",
    }


def carrier_avoiding_result_row(
    row: dict[str, str],
    source: OrientedSegment,
    target: OrientedSegment,
    graph: dict[str, dict[str, int]],
    args: argparse.Namespace,
    source_seed: str,
    target_seed: str,
    read_trim_counts: Counter[str] | None,
    read_support_counts: Counter[str] | None,
    component_evidence: ComponentSelectionEvidence | None,
    read_pairs: list[tuple[str, str]] | None = None,
) -> dict[str, str]:
    if (
        not getattr(args, "avoid_selected_terminal_extension_carrier_duplicate", False)
        or read_support_counts is None
        or component_evidence is None
        or row.get("status")
        not in {"local_walk_bridge", "fallback_local_walk_bridge", "ambiguous_local_walk"}
    ):
        return row

    annotate_bridge_selection_evidence(
        [row],
        args,
        read_trim_counts,
        read_support_counts,
        component_evidence,
    )
    if row.get("selected_terminal_extension_carrier_duplicate", "false") != "true":
        return row

    candidates = carrier_avoidance_candidate_rows(
        source,
        target,
        graph,
        args,
        source_seed,
        target_seed,
        read_trim_counts,
        read_support_counts,
        component_evidence,
    )
    duplicate_rows = [
        candidate
        for candidate in candidates
        if candidate.get("selected_terminal_extension_carrier_duplicate", "false") == "true"
    ]
    accepted_rows = [
        candidate
        for candidate in candidates
        if candidate.get("selected_terminal_extension_carrier_duplicate", "false") != "true"
        and selected_row_allowed(candidate, args, read_trim_counts)
    ]
    avoidance = {
        "carrier_avoidance_raw_paths_found": str(len(candidates)),
        "carrier_avoidance_rejected_paths": str(len(duplicate_rows)),
        "carrier_avoidance_accepted_paths": str(len(accepted_rows)),
    }
    if len(accepted_rows) == 1:
        accepted = accepted_rows[0]
        accepted.update(avoidance)
        accepted["carrier_avoidance_status"] = "accepted_nonduplicate_path"
        accepted["paths_found"] = "1"
        accepted["materialization_ready"] = (
            "true"
            if parse_int(accepted.get("path_min_edge_count", "0"))
            >= args.ready_min_path_edge_count
            and (not args.require_safe or both_safe(source.segment, target.segment))
            else "false"
        )
        accepted["selection_reason"] = (
            selection_reason(args)
            if accepted["materialization_ready"] == "true"
            else ""
        )
        return accepted
    if len(accepted_rows) > 1:
        ambiguous = accepted_rows[0]
        ambiguous.update(avoidance)
        ambiguous["carrier_avoidance_status"] = "ambiguous_nonduplicate_paths"
        ambiguous["status"] = "ambiguous_local_walk"
        ambiguous["paths_found"] = str(len(accepted_rows))
        ambiguous["materialization_ready"] = "false"
        ambiguous["selection_reason"] = ""
        return ambiguous

    row.update(avoidance)
    row["carrier_avoidance_status"] = "no_nonduplicate_path"
    row["status"] = "carrier_duplicate_local_walk"
    row["materialization_ready"] = "false"
    row["selection_reason"] = ""
    return row


def carrier_avoidance_candidate_rows(
    source: OrientedSegment,
    target: OrientedSegment,
    graph: dict[str, dict[str, int]],
    args: argparse.Namespace,
    source_seed: str,
    target_seed: str,
    read_trim_counts: Counter[str] | None,
    read_support_counts: Counter[str],
    component_evidence: ComponentSelectionEvidence,
    read_pairs: list[tuple[str, str]] | None = None,
) -> list[dict[str, str]]:
    walks = find_local_walk_candidates(
        graph,
        source_seed,
        target_seed,
        args.max_extension_bases,
        args.max_states,
        args.carrier_avoidance_max_paths,
        args.carrier_avoidance_max_node_visits,
    )
    rows = [
        result_row(
            source,
            target,
            "local_walk_bridge",
            source_seed,
            target_seed,
            walk,
            args,
            read_pairs,
        )
        for walk in walks
        if not walk.state_limit_hit
    ]
    annotate_bridge_selection_evidence(
        rows,
        args,
        read_trim_counts,
        read_support_counts,
        component_evidence,
    )
    return rows


def find_local_walk_candidates(
    graph: dict[str, dict[str, int]],
    start: str,
    target: str,
    max_extension: int,
    max_states: int,
    max_paths: int,
    max_node_visits: int,
) -> list[WalkPath]:
    queue = deque([(start, start, 0, 10**9)])
    found: list[tuple[str, int, int]] = []
    states = 0
    seen: set[tuple[str, str, int]] = {(start, start, 0)}
    queued_by_node: Counter[str] = Counter({start: 1})
    state_limit_hit = False
    while queue:
        node, sequence, extension, min_edge_count = queue.popleft()
        states += 1
        if states > max_states:
            state_limit_hit = True
            break
        if node == target and extension > 0:
            found.append((sequence, extension, min_edge_count))
            if len(found) >= max_paths:
                break
            continue
        if extension >= max_extension:
            continue
        for next_node, edge_count in sorted(
            graph.get(node, {}).items(),
            key=lambda item: (-item[1], item[0]),
        ):
            next_extension = extension + 1
            next_sequence = sequence + next_node[-1]
            key = (next_node, next_sequence, next_extension)
            if key in seen or queued_by_node[next_node] >= max_node_visits:
                continue
            seen.add(key)
            queued_by_node[next_node] += 1
            queue.append(
                (
                    next_node,
                    next_sequence,
                    next_extension,
                    min(min_edge_count, edge_count),
                )
            )
    found.sort(key=lambda item: (-item[2], item[1], item[0]))
    return [
        WalkPath(
            sequence=sequence,
            extension_bases=extension,
            min_edge_count=min_edge_count,
            states_visited=states,
            paths_found=len(found),
            state_limit_hit=state_limit_hit,
        )
        for sequence, extension, min_edge_count in found
    ]


def annotate_bridge_selection_evidence(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
    read_support_counts: Counter[str],
    component_evidence: ComponentSelectionEvidence,
) -> None:
    annotate_read_kmer_support_evidence(
        rows,
        args,
        read_trim_counts,
        read_support_counts,
    )
    annotate_read_unsupported_island_trim(
        rows,
        args,
        read_trim_counts,
        read_support_counts,
    )
    annotate_read_kmer_support_evidence(
        rows,
        args,
        read_trim_counts,
        read_support_counts,
    )
    annotate_terminal_extension_read_kmer_support_evidence(
        rows,
        args,
        read_trim_counts,
        read_support_counts,
    )
    annotate_terminal_gap_selection_evidence(rows)
    annotate_component_selection_evidence(
        rows,
        args,
        read_trim_counts,
        component_evidence,
    )
    annotate_selected_terminal_extension_carrier_evidence(
        rows,
        args,
        read_trim_counts,
        component_evidence,
    )


def bridge_sequence(source_seq: str, target_seq: str, walk_sequence: str, walk_k: int) -> str:
    return source_seq + walk_sequence[walk_k:] + target_seq[walk_k:]


def output_bridge_sequence(
    source: OrientedSegment,
    target: OrientedSegment,
    walk_sequence: str,
    walk_k: int,
) -> str:
    sequence = bridge_sequence(source.seq, target.seq, walk_sequence, walk_k)
    if terminal_output_orientation(source) == "-" or terminal_output_orientation(target) == "-":
        return reverse_complement(sequence)
    return sequence


def terminal_output_orientation(segment: OrientedSegment) -> str:
    return segment.orientation if segment.segment.kind == "terminal" else "+"


def terminal_boundary_info(
    source: OrientedSegment,
    target: OrientedSegment,
    sequence: str,
) -> dict[str, str]:
    terminal_segments = [
        oriented
        for oriented in (source, target)
        if oriented.segment.kind == "terminal"
    ]
    if len(terminal_segments) != 1 or not sequence:
        return empty_terminal_boundary_info()
    terminal = terminal_segments[0].segment
    sides = [side for side in terminal.terminal_sides.split(";") if side]
    side = sides[0] if len(sides) == 1 else ";".join(sides)
    offsets = sequence_offsets(sequence.upper(), terminal.seq.upper())
    if not offsets:
        return {
            "terminal_boundary_side": side,
            "terminal_record_offset": "-1",
            "terminal_record_occurrences": "0",
            "terminal_boundary_extension_bases": "0",
        }
    if side == "left":
        offset = max(offsets)
        extension_bases = offset
    elif side == "right":
        offset = min(offsets)
        extension_bases = len(sequence) - offset - len(terminal.seq)
    else:
        offset = min(offsets)
        extension_bases = 0
    return {
        "terminal_boundary_side": side,
        "terminal_record_offset": str(offset),
        "terminal_record_occurrences": str(len(offsets)),
        "terminal_boundary_extension_bases": str(max(0, extension_bases)),
    }


def empty_terminal_boundary_info() -> dict[str, str]:
    return {
        "terminal_boundary_side": "",
        "terminal_record_offset": "",
        "terminal_record_occurrences": "0",
        "terminal_boundary_extension_bases": "0",
    }


def sequence_offsets(sequence: str, needle: str) -> list[int]:
    if not needle:
        return []
    offsets: list[int] = []
    start = 0
    while True:
        idx = sequence.find(needle, start)
        if idx < 0:
            return offsets
        offsets.append(idx)
        start = idx + 1


def select_materialization_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
    existing_record_names: set[str] | None = None,
    read_trim_counts: Counter[str] | None = None,
) -> list[dict[str, str]]:
    selected: list[dict[str, str]] = []
    used_records: set[str] = set()
    used_output_names = set(existing_record_names or set())
    next_name_index = 1
    for row in sorted(
        [
            row
            for row in rows
            if row.get("materialization_ready") == "true"
            and selected_row_allowed(row, args, read_trim_counts)
        ],
        key=selection_sort_key,
    ):
        source = row.get("source_component_record", "")
        target = row.get("target_component_record", "")
        if source in used_records or target in used_records:
            continue
        row["selected"] = "true"
        trim = selected_trim_bases(row, args, read_trim_counts)
        row["selected_trim_left_bases"] = str(trim["left"])
        row["selected_trim_right_bases"] = str(trim["right"])
        row["selected_read_kmer_trim_left_bases"] = str(trim["read_left"])
        row["selected_read_kmer_trim_right_bases"] = str(trim["read_right"])
        row["selected_read_unsupported_island_trim_left_bases"] = str(
            trim["island_left"]
        )
        row["selected_read_unsupported_island_trim_right_bases"] = str(
            trim["island_right"]
        )
        row["selected_terminal_extension_bases"] = str(
            selected_terminal_extension_bases_for_selection(row, args, read_trim_counts)
        )
        materialized_sequence = trim_sequence_by_bases(row, trim)
        row["added_bases"] = str(
            selected_added_bases_for_selection(
                row,
                args,
                read_trim_counts,
                materialized_sequence,
            )
        )
        row["materialized_bases"] = str(len(materialized_sequence))
        output_name, next_name_index = next_materialized_record_name(
            used_output_names,
            next_name_index,
        )
        row["materialized_record"] = output_name
        selected.append(row)
        used_records.add(source)
        used_records.add(target)
        used_output_names.add(output_name)
    return selected


def selected_added_bases_for_selection(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
    materialized_sequence: str,
) -> int:
    terminal_extension_bases = parse_int(
        row.get("selected_terminal_extension_bases", "0")
    )
    if terminal_extension_bases > 0:
        return terminal_extension_bases
    if source_anchored_zero_extension_stitch_selection_allowed(
        row,
        args,
        read_trim_counts,
    ):
        source_bases = parse_int(row.get("source_bases", "0"))
        if source_bases > 0:
            return max(0, len(materialized_sequence) - source_bases)
    return terminal_extension_bases


def selected_added_bases_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    min_added_bases = getattr(args, "min_selected_added_bases", None)
    if min_added_bases is None:
        return True
    return (
        selected_added_bases_for_selection(
            row,
            args,
            read_trim_counts,
            trimmed_bridge_sequence(row, args, read_trim_counts),
        )
        >= min_added_bases
    )


def next_materialized_record_name(used_names: set[str], start_index: int) -> tuple[str, int]:
    index = start_index
    while True:
        candidate = f"partial_terminal_mate_bridge_{index}"
        index += 1
        if candidate not in used_names:
            return candidate, index


def selected_row_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not selected_bridge_id_filter_allowed(row, args):
        return False
    if (
        getattr(args, "require_selected_paired_mate_chain_bridge", False)
        and not paired_mate_chain_bridge_selection_allowed(
            row,
            args,
        )
    ):
        return False
    if (
        getattr(
            args,
            "require_selected_zero_novel_mate_chain_order_bridge",
            False,
        )
        and not zero_novel_mate_chain_order_bridge_selection_allowed(
            row,
            args,
        )
    ):
        return False
    if (
        args.require_selected_terminal_bridge
        and not terminal_bridge_row(row)
        and not low_novel_chained_mate_bridge_selection_allowed(row, args)
        and not paired_mate_chain_bridge_selection_allowed(row, args)
        and not high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args)
        and not seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        and not low_novel_seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        and not near_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        and not tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        and not zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        and not zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    ):
        return False
    if not terminal_source_selection_allowed(row, args):
        return False
    if not terminal_endpoint_evidence_selection_allowed(row, args):
        return False
    if (
        parse_int(row.get("overlap_equivalent_bases", "0"))
        < args.min_selected_overlap_equivalent_bases
    ):
        return False
    if (
        args.max_selected_gap_equivalent_bases is not None
        and parse_int(row.get("gap_equivalent_bases", "0"))
        > args.max_selected_gap_equivalent_bases
        and not zero_novel_contained_mate_subpath_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not long_terminal_mate_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
    ):
        return False
    if not terminal_boundary_selection_allowed(row, args, read_trim_counts):
        return False
    if not terminal_extension_bases_selection_allowed(row, args, read_trim_counts):
        return False
    if not terminal_gap_closed_fraction_selection_allowed(row, args):
        return False
    if not terminal_gap_overrun_selection_allowed(row, args):
        return False
    if not terminal_gap_remaining_selection_allowed(row, args):
        return False
    if low_closure_high_novel_terminal_extension_filtered(
        row,
        args,
        read_trim_counts,
    ):
        return False
    trim = selected_trim_bases(row, args, read_trim_counts)
    if (
        getattr(args, "require_selected_read_kmer_trim", False)
        and trim["read_left"] + trim["read_right"] <= 0
    ):
        return False
    if len(trimmed_bridge_sequence(row, args, read_trim_counts)) <= 0:
        return False
    if not selected_added_bases_selection_allowed(row, args, read_trim_counts):
        return False
    min_support_fraction = getattr(args, "min_selected_read_kmer_support_fraction", None)
    if (
        min_support_fraction is not None
        and parse_float(row.get("selected_read_support_fraction", "0")) < min_support_fraction
        and not mate_terminal_zero_novel_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_terminal_mate_junction_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
    ):
        return False
    max_unsupported = getattr(args, "max_selected_read_unsupported_kmers", None)
    if (
        max_unsupported is not None
        and parse_int(row.get("selected_read_unsupported_kmers", "0")) > max_unsupported
        and not mate_terminal_zero_novel_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_terminal_mate_junction_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
    ):
        return False
    max_internal_spans = getattr(
        args,
        "max_selected_read_internal_unsupported_base_spans",
        None,
    )
    if (
        max_internal_spans is not None
        and parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0"))
        > max_internal_spans
        and not mate_terminal_zero_novel_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_terminal_mate_junction_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
    ):
        return False
    max_longest_span = getattr(
        args,
        "max_selected_read_longest_unsupported_base_span_bases",
        None,
    )
    if (
        max_longest_span is not None
        and parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0"))
        > max_longest_span
        and not mate_terminal_zero_novel_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_terminal_mate_junction_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
    ):
        return False
    if not terminal_extension_read_support_fraction_selection_allowed(row, args):
        return False
    if not terminal_extension_read_unsupported_selection_allowed(row, args):
        return False
    if (
        getattr(args, "reject_selected_terminal_extension_carrier_duplicate", False)
        and row.get("selected_terminal_extension_carrier_duplicate", "false") == "true"
    ):
        return False
    if reverse_mate_zero_novel_terminal_bridge_rejected(row, args):
        return False
    if terminal_source_reverse_mate_unpaired_novel_bridge_rejected(row, args):
        return False
    if (
        getattr(args, "reject_selected_component_contained", False)
        and row.get("selected_component_contained", "false") == "true"
        and not zero_novel_mate_chain_order_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_contained_mate_subpath_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
    ):
        return False
    if (
        getattr(args, "require_selected_component_novel_kmers", False)
        and parse_int(row.get("selected_component_novel_kmers", "0")) <= 0
        and not mate_terminal_zero_novel_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_terminal_mate_junction_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not long_terminal_mate_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_mate_chain_order_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_contained_mate_subpath_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
    ):
        return False
    min_novel = effective_min_selected_component_novel_kmers(row, args)
    if (
        min_novel is not None
        and parse_int(row.get("selected_component_novel_kmers", "0")) < min_novel
        and not mate_terminal_zero_novel_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_terminal_mate_junction_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not long_terminal_mate_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_mate_chain_order_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_contained_mate_subpath_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
    ):
        return False
    min_novel_fraction = getattr(args, "min_selected_component_novel_fraction", None)
    if (
        min_novel_fraction is not None
        and parse_float(row.get("selected_component_novel_fraction", "0"))
        < min_novel_fraction
        and not mate_terminal_zero_novel_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_terminal_mate_junction_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not long_terminal_mate_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_mate_chain_order_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        and not zero_novel_contained_mate_subpath_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
    ):
        return False
    if not component_novel_pair_support_selection_allowed(row, args):
        return False
    if not component_novel_source_pair_support_selection_allowed(row, args):
        return False
    if not component_novel_max_selection_allowed(row, args, read_trim_counts):
        return False
    return True


def selected_bridge_id_filter_allowed(row: dict[str, str], args: argparse.Namespace) -> bool:
    selected_bridge_ids = set(getattr(args, "selected_bridge_id", []))
    return not selected_bridge_ids or row.get("bridge_id", "") in selected_bridge_ids


def materialized_records(rows: list[dict[str, str]]) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    for row in rows:
        sequence = selected_bridge_sequence(row)
        trim_left = parse_int(row.get("selected_trim_left_bases", "0"))
        trim_right = parse_int(row.get("selected_trim_right_bases", "0"))
        trim_note = ""
        if trim_left or trim_right:
            trim_note = (
                f" trim_left_bases={trim_left}"
                f" trim_right_bases={trim_right}"
            )
        island_left = parse_int(row.get("selected_read_unsupported_island_trim_left_bases", "0"))
        island_right = parse_int(row.get("selected_read_unsupported_island_trim_right_bases", "0"))
        island_note = ""
        if island_left or island_right:
            island_note = (
                f" island_trim_left_bases={island_left}"
                f" island_trim_right_bases={island_right}"
            )
        header = (
            f"{row['materialized_record']} len={len(sequence)}"
            f" materialized_partial_terminal_mate_bridge=true"
            f" label={row['label']}"
            f" gene_id={row['gene_id']}"
            f" source_record={row['source_component_record']}"
            f" source_orientation={row['source_orientation']}"
            f" target_record={row['target_component_record']}"
            f" target_orientation={row['target_orientation']}"
            f" walk_k={row['walk_k']}"
            f" walk_extension_bases={row['walk_extension_bases']}"
            f" overlap_equivalent_bases={row['overlap_equivalent_bases']}"
            f" path_min_edge_count={row['path_min_edge_count']}"
            f"{trim_note}{island_note}"
        )
        records.append(FastaRecord(header, sequence))
    return records


def selected_bridge_sequence(row: dict[str, str]) -> str:
    left = parse_int(row.get("selected_trim_left_bases", "0"))
    right = parse_int(row.get("selected_trim_right_bases", "0"))
    return trim_sequence(row.get("bridge_sequence", ""), left, right)


def trimmed_bridge_sequence(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> str:
    return trim_sequence_by_bases(row, selected_trim_bases(row, args, read_trim_counts))


def trim_sequence_by_bases(row: dict[str, str], trim: dict[str, int]) -> str:
    return trim_sequence(row.get("bridge_sequence", ""), trim["left"], trim["right"])


def selected_trim_bases(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> dict[str, int]:
    trim = selected_base_trim_bases(row, args, read_trim_counts)
    island_left = parse_int(row.get("selected_read_unsupported_island_trim_left_bases", "0"))
    island_right = parse_int(row.get("selected_read_unsupported_island_trim_right_bases", "0"))
    trim["left"] = max(trim["left"], island_left)
    trim["right"] = max(trim["right"], island_right)
    trim["island_left"] = island_left
    trim["island_right"] = island_right
    return trim


def selected_base_trim_bases(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> dict[str, int]:
    read_left, read_right = read_kmer_trim_bases(
        row.get("bridge_sequence", ""),
        getattr(args, "selected_read_kmer_trim_k", 25),
        getattr(args, "selected_read_kmer_trim_min_count", 0),
        getattr(args, "selected_read_kmer_trim_ends", "both"),
        read_trim_counts,
    )
    left = max(getattr(args, "selected_trim_left_bases", 0), read_left)
    right = max(getattr(args, "selected_trim_right_bases", 0), read_right)
    return {
        "left": left,
        "right": right,
        "read_left": read_left,
        "read_right": read_right,
        "island_left": 0,
        "island_right": 0,
    }


def read_kmer_trim_bases(
    sequence: str,
    k: int,
    min_count: int,
    ends: str,
    counts: Counter[str] | None,
) -> tuple[int, int]:
    if min_count <= 0 or counts is None or k <= 0 or len(sequence) < k:
        return 0, 0
    good_offsets = [
        offset
        for offset in range(0, len(sequence) - k + 1)
        if counts.get(canonical_kmer(sequence[offset : offset + k].upper()), 0)
        >= min_count
    ]
    if not good_offsets:
        if ends == "right":
            return 0, len(sequence)
        return len(sequence), 0
    left = min(good_offsets) if ends in {"left", "both"} else 0
    right = (
        len(sequence) - (max(good_offsets) + k)
        if ends in {"right", "both"}
        else 0
    )
    return left, max(0, right)


def trim_sequence(sequence: str, left: int, right: int) -> str:
    end = len(sequence) - right if right else len(sequence)
    if left < 0 or right < 0 or left >= end:
        return ""
    return sequence[left:end]


def selected_read_kmer_trim_counts(
    reads: list[str],
    args: argparse.Namespace,
) -> Counter[str] | None:
    min_count = getattr(args, "selected_read_kmer_trim_min_count", 0)
    if min_count <= 0:
        return None
    k = getattr(args, "selected_read_kmer_trim_k", 25)
    counts: Counter[str] = Counter()
    for read in reads:
        read = read.upper()
        for offset in range(0, len(read) - k + 1):
            counts[canonical_kmer(read[offset : offset + k])] += 1
    return counts


def selected_read_kmer_support_counts(
    reads: list[str],
    args: argparse.Namespace,
) -> Counter[str]:
    k = getattr(args, "selected_read_kmer_support_k", 25)
    counts: Counter[str] = Counter()
    for read in reads:
        read = read.upper()
        for offset in range(0, len(read) - k + 1):
            kmer = read[offset : offset + k]
            if "N" not in kmer:
                counts[canonical_kmer(kmer)] += 1
    return counts


def selected_component_read_pair_counts(
    read_pairs: list[tuple[str, str]],
    args: argparse.Namespace,
) -> Counter[str]:
    return selected_component_read_pair_counts_from_kmer_sets(
        selected_component_read_pair_kmer_sets(read_pairs, args)
    )


def selected_component_read_pair_kmer_sets(
    read_pairs: list[tuple[str, str]],
    args: argparse.Namespace,
) -> list[tuple[set[str], set[str]]]:
    k = getattr(args, "selected_component_kmer_k", 25)
    if k <= 0:
        return [(set(), set()) for _left, _right in read_pairs]
    return [
        (sequence_kmers(left, k), sequence_kmers(right, k))
        for left, right in read_pairs
    ]


def selected_component_read_pair_counts_from_kmer_sets(
    read_pair_kmer_sets: list[tuple[set[str], set[str]]],
) -> Counter[str]:
    counts: Counter[str] = Counter()
    for left_kmers, right_kmers in read_pair_kmer_sets:
        counts.update(left_kmers | right_kmers)
    return counts


def annotate_read_kmer_support_evidence(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
    read_support_counts: Counter[str],
) -> None:
    k = getattr(args, "selected_read_kmer_support_k", 25)
    min_count = getattr(args, "selected_read_kmer_support_min_count", 1)
    for row in rows:
        sequence = trimmed_bridge_sequence(row, args, read_trim_counts)
        row["selected_read_kmer_support_k"] = str(k)
        if not sequence:
            row.update(empty_read_kmer_support_profile())
            continue
        row.update(read_kmer_support_profile(sequence, k, min_count, read_support_counts))


def annotate_read_unsupported_island_trim(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
    read_support_counts: Counter[str],
) -> None:
    for row in rows:
        left, right = read_unsupported_island_trim_bases(
            row,
            args,
            read_trim_counts,
            read_support_counts,
        )
        row["selected_read_unsupported_island_trim_left_bases"] = str(left)
        row["selected_read_unsupported_island_trim_right_bases"] = str(right)


def read_unsupported_island_trim_bases(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
    read_support_counts: Counter[str],
) -> tuple[int, int]:
    if getattr(args, "selected_read_unsupported_island_trim", "none") != "terminal-extension":
        return 0, 0
    base_trim = selected_base_trim_bases(row, args, read_trim_counts)
    bounds = terminal_extension_bounds_and_side_for_trim(row, base_trim, args)
    if bounds is None:
        return 0, 0
    trimmed, extension_start, extension_end, side = bounds
    extension = trimmed[extension_start:extension_end]
    k = getattr(args, "selected_read_kmer_support_k", 25)
    min_count = getattr(args, "selected_read_kmer_support_min_count", 1)
    profile = read_kmer_support_profile(extension, k, min_count, read_support_counts)
    unsupported_spans = parse_spans(
        profile["selected_read_unsupported_base_spans"]
    )
    if not unsupported_spans:
        return 0, 0
    sequence = row.get("bridge_sequence", "")
    if side == "right":
        retained_extension_bases = unsupported_spans[0][0]
        cut_in_trimmed = extension_start + retained_extension_bases
        cut_in_original = base_trim["left"] + cut_in_trimmed
        return 0, max(0, len(sequence) - cut_in_original)
    if side == "left":
        retained_extension_start = unsupported_spans[-1][1]
        cut_in_trimmed = extension_start + retained_extension_start
        cut_in_original = base_trim["left"] + cut_in_trimmed
        return max(0, cut_in_original), 0
    return 0, 0


def annotate_terminal_extension_read_kmer_support_evidence(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
    read_support_counts: Counter[str],
) -> None:
    k = getattr(args, "selected_read_kmer_support_k", 25)
    min_count = getattr(args, "selected_read_kmer_support_min_count", 1)
    for row in rows:
        extension = terminal_extension_sequence(row, args, read_trim_counts)
        row["selected_terminal_extension_bases"] = str(len(extension))
        profile = (
            read_kmer_support_profile(extension, k, min_count, read_support_counts)
            if extension
            else empty_read_kmer_support_profile()
        )
        row["selected_terminal_extension_read_kmers"] = profile["selected_read_kmers"]
        row["selected_terminal_extension_read_supported_kmers"] = profile[
            "selected_read_supported_kmers"
        ]
        row["selected_terminal_extension_read_unsupported_kmers"] = profile[
            "selected_read_unsupported_kmers"
        ]
        row["selected_terminal_extension_read_support_fraction"] = profile[
            "selected_read_support_fraction"
        ]
        row["selected_terminal_extension_read_unsupported_base_spans"] = profile[
            "selected_read_unsupported_base_spans"
        ]
        row["selected_terminal_extension_read_supported_prefix_bases"] = profile[
            "selected_read_supported_prefix_bases"
        ]
        row["selected_terminal_extension_read_supported_suffix_bases"] = profile[
            "selected_read_supported_suffix_bases"
        ]


def annotate_terminal_gap_selection_evidence(rows: list[dict[str, str]]) -> None:
    for row in rows:
        extension_bases = parse_int(row.get("selected_terminal_extension_bases", "0"))
        gap_bases = terminal_gap_bases_for_selection(row)
        if gap_bases <= 0:
            closed_fraction = 1.0
        else:
            closed_fraction = min(extension_bases, gap_bases) / gap_bases
        row["selected_terminal_gap_closed_fraction"] = format_float(closed_fraction)
        row["selected_terminal_gap_overrun_bases"] = str(max(0, extension_bases - gap_bases))
        row["selected_terminal_gap_remaining_bases"] = str(max(0, gap_bases - extension_bases))


def terminal_gap_bases_for_selection(row: dict[str, str]) -> int:
    if row.get("source_kind", "") == "terminal":
        return parse_int(row.get("source_terminal_gap_bases", "0"))
    if row.get("target_kind", "") == "terminal":
        return parse_int(row.get("target_terminal_gap_bases", "0"))
    return 0


def terminal_extension_sequence(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
) -> str:
    bounds = terminal_extension_bounds_for_trim(
        row,
        selected_trim_bases(row, args, read_trim_counts),
        args,
    )
    if bounds is None:
        return ""
    trimmed, start, end = bounds
    return trimmed[start:end]


def terminal_extension_bounds_for_trim(
    row: dict[str, str],
    trim: dict[str, int],
    args: argparse.Namespace | None = None,
) -> tuple[str, int, int] | None:
    bounds = terminal_extension_bounds_and_side_for_trim(row, trim, args)
    if bounds is None:
        return None
    trimmed, start, end, _side = bounds
    return trimmed, start, end


def terminal_extension_bounds_and_side_for_trim(
    row: dict[str, str],
    trim: dict[str, int],
    args: argparse.Namespace | None = None,
) -> tuple[str, int, int, str] | None:
    sequence = row.get("bridge_sequence", "")
    trimmed = trim_sequence_by_bases(row, trim)
    if not trimmed:
        return None
    offset = parse_int(row.get("terminal_record_offset", "-1")) - trim["left"]
    terminal_bases = terminal_record_bases(row)
    if terminal_bases <= 0:
        return None
    side = row.get("terminal_boundary_side", "")
    sides = {part for part in side.split(";") if part in {"left", "right"}}
    if side == "right":
        start = offset + terminal_bases
        end = len(trimmed)
        chosen_side = "right"
    elif side == "left":
        start = 0
        end = offset
        chosen_side = "left"
    elif getattr(args, "allow_selected_contained_terminal_boundary_extension", False):
        if parse_int(row.get("terminal_record_occurrences", "0")) != 1:
            return None
        candidates: list[tuple[int, str, int, int]] = []
        prefix_end = offset
        suffix_start = offset + terminal_bases
        if "left" in sides and prefix_end > 0:
            candidates.append((prefix_end, "left", 0, prefix_end))
        if "right" in sides and suffix_start < len(trimmed):
            candidates.append((len(trimmed) - suffix_start, "right", suffix_start, len(trimmed)))
        if not candidates:
            return None
        _length, chosen_side, start, end = sorted(candidates, key=lambda item: (-item[0], item[1]))[0]
    else:
        return None
    if start < 0 or end < start or end > len(trimmed):
        return None
    if trim["left"] + len(trimmed) > len(sequence):
        return None
    return trimmed, start, end, chosen_side


def terminal_record_bases(row: dict[str, str]) -> int:
    if row.get("source_kind", "") == "terminal":
        return parse_int(row.get("source_bases", "0"))
    if row.get("target_kind", "") == "terminal":
        return parse_int(row.get("target_bases", "0"))
    return 0


def selected_terminal_extension_bases_for_selection(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
) -> int:
    if row.get("selected_terminal_extension_bases", "") != "":
        return parse_int(row.get("selected_terminal_extension_bases", "0"))
    extension = terminal_extension_sequence(row, args, read_trim_counts)
    if extension:
        return len(extension)
    return parse_int(row.get("terminal_boundary_extension_bases", "0"))


def empty_read_kmer_support_profile() -> dict[str, str]:
    return {
        "selected_read_kmers": "0",
        "selected_read_supported_kmers": "0",
        "selected_read_unsupported_kmers": "0",
        "selected_read_support_fraction": "0",
        "selected_read_unsupported_kmer_run_count": "0",
        "selected_read_unsupported_kmer_run_offsets": "",
        "selected_read_unsupported_base_span_count": "0",
        "selected_read_unsupported_base_spans": "",
        "selected_read_internal_unsupported_base_span_count": "0",
        "selected_read_longest_unsupported_base_span_bases": "0",
        "selected_read_supported_prefix_bases": "0",
        "selected_read_supported_suffix_bases": "0",
    }


def read_kmer_support_profile(
    sequence: str,
    k: int,
    min_count: int,
    counts: Counter[str],
) -> dict[str, str]:
    seq = sequence.upper()
    if k <= 0 or len(seq) < k:
        return empty_read_kmer_support_profile()
    kmers = sequence_kmers(seq, k)
    supported = sum(counts.get(kmer, 0) >= min_count for kmer in kmers)
    unsupported_offsets = read_unsupported_kmer_offsets(seq, k, min_count, counts)
    kmer_runs = contiguous_offset_runs(unsupported_offsets)
    base_spans = merge_spans(
        [(start, end + k - 1) for start, end in kmer_runs]
    )
    internal_spans = [
        (start, end)
        for start, end in base_spans
        if start > 0 and end < len(seq)
    ]
    longest_base_span = max((end - start for start, end in base_spans), default=0)
    supported_prefix = base_spans[0][0] if base_spans else len(seq)
    supported_suffix = len(seq) - base_spans[-1][1] if base_spans else len(seq)
    return {
        "selected_read_kmers": str(len(kmers)),
        "selected_read_supported_kmers": str(supported),
        "selected_read_unsupported_kmers": str(len(kmers) - supported),
        "selected_read_support_fraction": (
            f"{(supported / len(kmers)):.12g}" if kmers else "0"
        ),
        "selected_read_unsupported_kmer_run_count": str(len(kmer_runs)),
        "selected_read_unsupported_kmer_run_offsets": format_spans(kmer_runs),
        "selected_read_unsupported_base_span_count": str(len(base_spans)),
        "selected_read_unsupported_base_spans": format_spans(base_spans),
        "selected_read_internal_unsupported_base_span_count": str(len(internal_spans)),
        "selected_read_longest_unsupported_base_span_bases": str(longest_base_span),
        "selected_read_supported_prefix_bases": str(supported_prefix),
        "selected_read_supported_suffix_bases": str(max(0, supported_suffix)),
    }


def read_unsupported_kmer_offsets(
    sequence: str,
    k: int,
    min_count: int,
    counts: Counter[str],
) -> list[int]:
    return [
        offset
        for offset in range(0, len(sequence) - k + 1)
        if (
            "N" in sequence[offset : offset + k]
            or counts.get(canonical_kmer(sequence[offset : offset + k]), 0) < min_count
        )
    ]


def contiguous_offset_runs(offsets: list[int]) -> list[tuple[int, int]]:
    if not offsets:
        return []
    runs: list[tuple[int, int]] = []
    start = previous = offsets[0]
    for offset in offsets[1:]:
        if offset == previous + 1:
            previous = offset
            continue
        runs.append((start, previous + 1))
        start = previous = offset
    runs.append((start, previous + 1))
    return runs


def merge_spans(spans: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not spans:
        return []
    merged = [spans[0]]
    for start, end in spans[1:]:
        last_start, last_end = merged[-1]
        if start <= last_end:
            merged[-1] = (last_start, max(last_end, end))
        else:
            merged.append((start, end))
    return merged


def format_spans(spans: list[tuple[int, int]]) -> str:
    return ";".join(f"{start}:{end}" for start, end in spans)


def parse_spans(raw: str) -> list[tuple[int, int]]:
    spans: list[tuple[int, int]] = []
    for part in raw.split(";"):
        if not part:
            continue
        try:
            start_raw, end_raw = part.split(":", 1)
            spans.append((int(start_raw), int(end_raw)))
        except ValueError:
            continue
    return spans


@dataclass(frozen=True)
class ComponentSelectionEvidence:
    kmers: set[str]
    sequences: list[tuple[str, str, str]]
    read_pair_counts: Counter[str]
    read_pairs: list[tuple[str, str]]
    read_pair_kmer_sets: list[tuple[set[str], set[str]]]


def build_component_selection_evidence(
    records: list[FastaRecord],
    args: argparse.Namespace,
    read_pair_counts: Counter[str] | None = None,
    read_pairs: list[tuple[str, str]] | None = None,
    read_pair_kmer_sets: list[tuple[set[str], set[str]]] | None = None,
) -> ComponentSelectionEvidence:
    k = args.selected_component_kmer_k
    kmers: set[str] = set()
    sequences: list[tuple[str, str, str]] = []
    for record in records:
        seq = record.seq.upper()
        sequences.append((record.name, "+", seq))
        sequences.append((record.name, "-", reverse_complement(seq)))
        kmers.update(sequence_kmers(seq, k))
    return ComponentSelectionEvidence(
        kmers,
        sequences,
        read_pair_counts or Counter(),
        read_pairs or [],
        read_pair_kmer_sets or [],
    )


def annotate_component_selection_evidence(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
    evidence: ComponentSelectionEvidence,
) -> None:
    for row in rows:
        sequence = trimmed_bridge_sequence(row, args, read_trim_counts)
        row["selected_component_kmer_k"] = str(args.selected_component_kmer_k)
        if not sequence:
            row["selected_component_kmers"] = "0"
            row["selected_component_existing_kmers"] = "0"
            row["selected_component_novel_kmers"] = "0"
            row["selected_component_novel_fraction"] = "0"
            row["selected_component_novel_pair_supported_kmers"] = "0"
            row["selected_component_novel_pair_supported_fraction"] = "0"
            row["selected_component_novel_source_pair_supported_kmers"] = "0"
            row["selected_component_novel_source_pair_supported_fraction"] = "0"
            row["selected_component_novel_single_source_pair_supported_kmers"] = "0"
            row["selected_component_novel_single_source_pair_supported_fraction"] = "0"
            row["selected_component_novel_target_pair_supported_kmers"] = "0"
            row["selected_component_novel_target_pair_supported_fraction"] = "0"
            row["selected_component_novel_dual_seed_pair_supported_kmers"] = "0"
            row["selected_component_novel_dual_seed_pair_supported_fraction"] = "0"
            row["selected_component_novel_target_pair_supported_base_spans"] = ""
            row["selected_component_novel_target_pair_supported_prefix_bases"] = "0"
            row["selected_component_novel_target_pair_supported_suffix_bases"] = "0"
            row["selected_component_novel_dual_seed_pair_supported_base_spans"] = ""
            row["selected_component_novel_dual_seed_pair_supported_prefix_bases"] = "0"
            row["selected_component_novel_dual_seed_pair_supported_suffix_bases"] = "0"
            row["selected_component_contained"] = "false"
            row["selected_component_containing_record_count"] = "0"
            row["selected_component_containing_records"] = ""
            continue
        kmers = sequence_kmers(sequence, args.selected_component_kmer_k)
        novel_kmers = kmers - evidence.kmers
        existing = len(kmers) - len(novel_kmers)
        novel = len(novel_kmers)
        min_pair_support = getattr(args, "min_selected_component_novel_pair_support", 2)
        pair_supported = sum(
            evidence.read_pair_counts.get(kmer, 0) >= min_pair_support
            for kmer in novel_kmers
        )
        min_source_pair_support = getattr(
            args,
            "min_selected_component_novel_source_pair_support",
            2,
        )
        min_target_pair_support = getattr(
            args,
            "min_selected_component_novel_target_pair_support",
            min_source_pair_support,
        )
        source_pair_counts = component_novel_seed_pair_support_counts(
            row.get("source_seed", ""),
            novel_kmers,
            evidence,
            getattr(args, "scan_revcomp_reads", True),
        )
        target_pair_counts = component_novel_seed_pair_support_counts(
            row.get("target_seed", ""),
            novel_kmers,
            evidence,
            getattr(args, "scan_revcomp_reads", True),
        )
        source_pair_supported = sum(
            source_pair_counts.get(kmer, 0) >= min_source_pair_support
            for kmer in novel_kmers
        )
        target_pair_supported = sum(
            target_pair_counts.get(kmer, 0) >= min_target_pair_support
            for kmer in novel_kmers
        )
        dual_seed_pair_supported = sum(
            source_pair_counts.get(kmer, 0) >= min_source_pair_support
            and target_pair_counts.get(kmer, 0) >= min_target_pair_support
            for kmer in novel_kmers
        )
        target_supported_kmers = {
            kmer
            for kmer in novel_kmers
            if target_pair_counts.get(kmer, 0) >= min_target_pair_support
        }
        dual_supported_kmers = {
            kmer
            for kmer in novel_kmers
            if source_pair_counts.get(kmer, 0) >= min_source_pair_support
            and target_pair_counts.get(kmer, 0) >= min_target_pair_support
        }
        target_pair_profile = component_novel_supported_base_profile(
            sequence,
            args.selected_component_kmer_k,
            target_supported_kmers,
        )
        dual_seed_profile = component_novel_supported_base_profile(
            sequence,
            args.selected_component_kmer_k,
            dual_supported_kmers,
        )
        single_source_pair_supported = sum(
            source_pair_counts.get(kmer, 0) >= 1 for kmer in novel_kmers
        )
        containing_hits = component_containing_hits(sequence, evidence)
        row["selected_component_kmers"] = str(len(kmers))
        row["selected_component_existing_kmers"] = str(existing)
        row["selected_component_novel_kmers"] = str(novel)
        row["selected_component_novel_fraction"] = (
            f"{(novel / len(kmers)):.12g}" if kmers else "0"
        )
        row["selected_component_novel_pair_supported_kmers"] = str(pair_supported)
        row["selected_component_novel_pair_supported_fraction"] = (
            f"{(pair_supported / novel):.12g}" if novel else "1"
        )
        row["selected_component_novel_source_pair_supported_kmers"] = str(
            source_pair_supported
        )
        row["selected_component_novel_source_pair_supported_fraction"] = (
            f"{(source_pair_supported / novel):.12g}" if novel else "1"
        )
        row["selected_component_novel_single_source_pair_supported_kmers"] = str(
            single_source_pair_supported
        )
        row["selected_component_novel_single_source_pair_supported_fraction"] = (
            f"{(single_source_pair_supported / novel):.12g}" if novel else "1"
        )
        row["selected_component_novel_target_pair_supported_kmers"] = str(
            target_pair_supported
        )
        row["selected_component_novel_target_pair_supported_fraction"] = (
            f"{(target_pair_supported / novel):.12g}" if novel else "1"
        )
        row["selected_component_novel_dual_seed_pair_supported_kmers"] = str(
            dual_seed_pair_supported
        )
        row["selected_component_novel_dual_seed_pair_supported_fraction"] = (
            f"{(dual_seed_pair_supported / novel):.12g}" if novel else "1"
        )
        row["selected_component_novel_target_pair_supported_base_spans"] = (
            target_pair_profile["base_spans"]
        )
        row["selected_component_novel_target_pair_supported_prefix_bases"] = (
            target_pair_profile["prefix_bases"]
        )
        row["selected_component_novel_target_pair_supported_suffix_bases"] = (
            target_pair_profile["suffix_bases"]
        )
        row["selected_component_novel_dual_seed_pair_supported_base_spans"] = (
            dual_seed_profile["base_spans"]
        )
        row["selected_component_novel_dual_seed_pair_supported_prefix_bases"] = (
            dual_seed_profile["prefix_bases"]
        )
        row["selected_component_novel_dual_seed_pair_supported_suffix_bases"] = (
            dual_seed_profile["suffix_bases"]
        )
        row["selected_component_contained"] = "true" if containing_hits else "false"
        row["selected_component_containing_record_count"] = str(len(containing_hits))
        row["selected_component_containing_records"] = ";".join(containing_hits)


def component_novel_source_pair_supported_count(
    row: dict[str, str],
    novel_kmers: set[str],
    args: argparse.Namespace,
    evidence: ComponentSelectionEvidence,
    min_support: int | None = None,
) -> int:
    if not novel_kmers:
        return 0
    source_seed = row.get("source_seed", "")
    if not source_seed:
        return 0
    if min_support is None:
        min_support = getattr(args, "min_selected_component_novel_source_pair_support", 2)
    if min_support <= 0:
        return len(novel_kmers)
    counts = component_novel_seed_pair_support_counts(
        source_seed,
        novel_kmers,
        evidence,
        getattr(args, "scan_revcomp_reads", True),
    )
    return sum(count >= min_support for count in counts.values())


def component_novel_seed_pair_support_counts(
    seed: str,
    novel_kmers: set[str],
    evidence: ComponentSelectionEvidence,
    scan_revcomp: bool,
) -> Counter[str]:
    if not seed or not novel_kmers:
        return Counter()
    counts: Counter[str] = Counter()
    for (left, right), (left_kmers, right_kmers) in zip(
        evidence.read_pairs,
        evidence.read_pair_kmer_sets,
        strict=False,
    ):
        supported: set[str] = set()
        if read_contains_seed(left, seed, scan_revcomp):
            supported.update(right_kmers & novel_kmers)
        if read_contains_seed(right, seed, scan_revcomp):
            supported.update(left_kmers & novel_kmers)
        counts.update(supported)
    return counts


def component_novel_supported_base_profile(
    sequence: str,
    k: int,
    supported_kmers: set[str],
) -> dict[str, str]:
    seq = sequence.upper()
    if k <= 0 or len(seq) < k or not supported_kmers:
        return {
            "base_spans": "",
            "prefix_bases": "0",
            "suffix_bases": "0",
        }
    offsets = [
        offset
        for offset in range(0, len(seq) - k + 1)
        if canonical_kmer(seq[offset : offset + k]) in supported_kmers
    ]
    if not offsets:
        return {
            "base_spans": "",
            "prefix_bases": "0",
            "suffix_bases": "0",
        }
    kmer_runs = contiguous_offset_runs(offsets)
    base_spans = merge_spans([(start, end + k - 1) for start, end in kmer_runs])
    prefix = base_spans[0][1] if base_spans[0][0] == 0 else 0
    suffix = len(seq) - base_spans[-1][0] if base_spans[-1][1] == len(seq) else 0
    return {
        "base_spans": format_spans(base_spans),
        "prefix_bases": str(prefix),
        "suffix_bases": str(max(0, suffix)),
    }


def annotate_selected_terminal_extension_carrier_evidence(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
    evidence: ComponentSelectionEvidence,
) -> None:
    for row in rows:
        extension = terminal_extension_sequence(row, args, read_trim_counts)
        terminal_record = terminal_component_record(row)
        terminal_seq = oriented_component_sequence(
            terminal_record,
            terminal_orientation(row),
            evidence,
        )
        carriers = parse_containing_records(
            row.get("selected_component_containing_records", "")
        )
        terminal_offset = terminal_offset_in_trimmed_bridge(row, args, read_trim_counts)
        best = best_terminal_extension_carrier_match(
            terminal_seq,
            extension,
            row.get("terminal_boundary_side", ""),
            terminal_offset,
            carriers,
            evidence,
        )
        duplicate = bool(extension) and best["match_bases"] == len(extension)
        row["selected_terminal_extension_carrier_duplicate"] = (
            "true" if duplicate else "false"
        )
        row["selected_terminal_extension_best_carrier_record"] = best["record"]
        row["selected_terminal_extension_best_carrier_orientation"] = best["orientation"]
        row["selected_terminal_extension_best_carrier_source_offset"] = (
            str(best["source_offset"]) if best["source_offset"] >= 0 else ""
        )
        row["selected_terminal_extension_best_carrier_match_bases"] = str(
            best["match_bases"]
        )
        row["selected_terminal_extension_best_carrier_match_fraction"] = (
            f"{(best['match_bases'] / len(extension)):.12g}" if extension else "0"
        )
        row["selected_terminal_extension_best_carrier_available_bases"] = str(
            best["available_bases"]
        )


def terminal_component_record(row: dict[str, str]) -> str:
    if row.get("source_kind", "") == "terminal":
        return row.get("source_component_record", "")
    if row.get("target_kind", "") == "terminal":
        return row.get("target_component_record", "")
    return ""


def terminal_orientation(row: dict[str, str]) -> str:
    if row.get("source_kind", "") == "terminal":
        return row.get("source_orientation", "+")
    if row.get("target_kind", "") == "terminal":
        return row.get("target_orientation", "+")
    return "+"


def oriented_component_sequence(
    record: str,
    orientation: str,
    evidence: ComponentSelectionEvidence,
) -> str:
    for candidate_record, candidate_orientation, sequence in evidence.sequences:
        if candidate_record == record and candidate_orientation == orientation:
            return sequence
    return ""


def terminal_offset_in_trimmed_bridge(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
) -> int:
    bounds = terminal_extension_bounds_and_side_for_trim(
        row,
        selected_trim_bases(row, args, read_trim_counts),
        args,
    )
    if bounds is None:
        return -1
    _trimmed, extension_start, extension_end, side = bounds
    terminal_bases = terminal_record_bases(row)
    if terminal_bases <= 0:
        return -1
    if side == "right":
        return extension_start - terminal_bases
    if side == "left":
        return extension_end
    return -1


def best_terminal_extension_carrier_match(
    terminal_seq: str,
    extension: str,
    terminal_side: str,
    terminal_offset_in_bridge: int,
    carriers: list[tuple[str, str, int]],
    evidence: ComponentSelectionEvidence,
) -> dict[str, int | str]:
    best: dict[str, int | str] = {
        "record": "",
        "orientation": "",
        "source_offset": -1,
        "match_bases": 0,
        "available_bases": 0,
    }
    if not terminal_seq or not extension:
        return best
    for record, orientation, source_offset_hint in carriers:
        carrier_seq = oriented_component_sequence(record, orientation, evidence)
        if not carrier_seq:
            continue
        source_offset = -1
        if source_offset_hint >= 0 and terminal_offset_in_bridge >= 0:
            hinted_offset = source_offset_hint + terminal_offset_in_bridge
            if carrier_seq[hinted_offset : hinted_offset + len(terminal_seq)] == terminal_seq:
                source_offset = hinted_offset
        if source_offset < 0:
            source_offset = carrier_seq.find(terminal_seq)
        if source_offset < 0:
            continue
        carrier_ext = carrier_extension(
            carrier_seq,
            source_offset,
            len(terminal_seq),
            terminal_side,
        )
        match_bases = matching_extension_bases(extension, carrier_ext, terminal_side)
        if match_bases > int(best["match_bases"]):
            best = {
                "record": record,
                "orientation": orientation,
                "source_offset": source_offset,
                "match_bases": match_bases,
                "available_bases": len(carrier_ext),
            }
    return best


def carrier_extension(
    carrier_seq: str,
    source_offset: int,
    source_bases: int,
    terminal_side: str,
) -> str:
    if terminal_side == "right":
        return carrier_seq[source_offset + source_bases :]
    if terminal_side == "left":
        return carrier_seq[:source_offset]
    return ""


def matching_extension_bases(
    extension: str,
    carrier_extension_seq: str,
    terminal_side: str,
) -> int:
    if terminal_side == "right":
        count = 0
        for left, right in zip(extension, carrier_extension_seq):
            if left != right:
                break
            count += 1
        return count
    if terminal_side == "left":
        count = 0
        for left, right in zip(reversed(extension), reversed(carrier_extension_seq)):
            if left != right:
                break
            count += 1
        return count
    return 0


def parse_containing_records(raw: str) -> list[tuple[str, str, int]]:
    records = []
    for part in raw.split(";"):
        if not part:
            continue
        try:
            record, orientation, offset_raw = part.rsplit(":", 2)
        except ValueError:
            continue
        try:
            source_offset = int(float(offset_raw))
        except ValueError:
            source_offset = -1
        records.append((record, orientation, source_offset))
    return records


def component_containing_hits(
    sequence: str,
    evidence: ComponentSelectionEvidence,
) -> list[str]:
    hits: list[str] = []
    seen: set[str] = set()
    for record, orientation, component in evidence.sequences:
        offset = component.find(sequence)
        if offset < 0:
            continue
        hit = f"{record}:{orientation}:{offset}"
        if hit not in seen:
            seen.add(hit)
            hits.append(hit)
    return hits


def sequence_kmers(sequence: str, k: int) -> set[str]:
    seq = sequence.upper()
    if k <= 0 or len(seq) < k:
        return set()
    return {
        canonical_kmer(seq[offset : offset + k])
        for offset in range(0, len(seq) - k + 1)
        if "N" not in seq[offset : offset + k]
    }


def canonical_kmer(kmer: str) -> str:
    rc = reverse_complement(kmer)
    return kmer if kmer <= rc else rc


def dropped_component_records(
    rows: list[dict[str, str]],
    drop_terminal_records: bool,
    drop_selected_contained_terminal_records: bool = False,
) -> set[str]:
    drops: set[str] = set()
    for row in rows:
        if (
            drop_terminal_records
            or row.get("source_kind") != "terminal"
            or contained_terminal_record_drop_allowed(
                row,
                "source",
                drop_selected_contained_terminal_records,
            )
        ):
            drops.add(row.get("source_component_record", ""))
        if (
            drop_terminal_records
            or row.get("target_kind") != "terminal"
            or contained_terminal_record_drop_allowed(
                row,
                "target",
                drop_selected_contained_terminal_records,
            )
        ):
            drops.add(row.get("target_component_record", ""))
    return {record for record in drops if record}


def contained_terminal_record_drop_allowed(
    row: dict[str, str],
    side: str,
    enabled: bool,
) -> bool:
    return (
        enabled
        and row.get(f"{side}_kind", "") == "terminal"
        and parse_int(row.get("terminal_record_occurrences", "0")) > 0
    )


def replay_output_records(
    component_records: list[FastaRecord],
    drops: set[str],
    materialized: list[FastaRecord],
) -> list[FastaRecord]:
    return [record for record in component_records if record.name not in drops] + materialized


def summary_row(
    terminal_rows: list[dict[str, str]],
    terminal_segments: list[Segment],
    mate_segments: list[Segment],
    rows: list[dict[str, str]],
    selected: list[dict[str, str]],
    drops: set[str],
    replay_records: list[FastaRecord],
    read_trim_counts: Counter[str] | None,
    args: argparse.Namespace,
) -> dict[str, str]:
    counts = Counter(row.get("status", "") for row in rows)
    ready_rows = [row for row in rows if row.get("materialization_ready") == "true"]
    selection_pass_rows = [
        row for row in ready_rows if selected_row_allowed(row, args, read_trim_counts)
    ]
    return {
        "label": args.label or join_ordered(row.get("label", "") for row in terminal_rows),
        "partial_to_full_selection_preset": getattr(
            args,
            "partial_to_full_selection_preset",
            "none",
        ),
        "input_terminal_rows": str(len(terminal_rows)),
        "terminal_segments": str(len(terminal_segments)),
        "mate_segments": str(len(mate_segments)),
        "candidate_pairs": str(len(rows)),
        "swissprot_bridge_evidence_rows": str(
            sum(
                bool(
                    row.get("source_swissprot_protein_guidance_class", "")
                    or row.get("target_swissprot_protein_guidance_class", "")
                )
                for row in rows
            )
        ),
        "swissprot_protein_supported_rows": str(
            sum(parse_bool(row.get("bridge_swissprot_protein_supported", "")) for row in rows)
        ),
        "swissprot_full_status_protein_supported_rows": str(
            sum(
                parse_bool(
                    row.get("bridge_swissprot_full_status_protein_supported", "")
                )
                for row in rows
            )
        ),
        "swissprot_no_local_walk_full_status_protein_supported_rows": str(
            sum(
                row.get("status", "") == "no_local_walk"
                and parse_bool(
                    row.get("bridge_swissprot_full_status_protein_supported", "")
                )
                for row in rows
            )
        ),
        "swissprot_terminal_mate_full_status_protein_supported_rows": str(
            sum(
                terminal_bridge_row(row)
                and parse_bool(
                    row.get("bridge_swissprot_full_status_protein_supported", "")
                )
                for row in rows
            )
        ),
        "protein_fallback_surface_rows": str(
            sum(protein_fallback_surface_row(row, args) for row in rows)
        ),
        "protein_fallback_eligible_rows": str(
            sum(parse_bool(row.get("protein_fallback_eligible", "")) for row in rows)
        ),
        "ready_bridge_rows": str(
            len(ready_rows)
        ),
        "selection_candidate_rows": str(len(ready_rows)),
        "selection_pass_rows": str(len(selection_pass_rows)),
        "selected_bridge_rows": str(len(selected)),
        "selected_terminal_bridge_rows": str(sum(terminal_bridge_row(row) for row in selected)),
        "selected_source_anchored_zero_extension_stitch_rows": str(
            sum(
                source_anchored_zero_extension_stitch_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_source_anchored_contained_terminal_extension_rows": str(
            sum(
                source_anchored_contained_terminal_extension_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_low_novel_seed_pair_terminal_extension_rows": str(
            sum(
                low_novel_seed_pair_terminal_extension_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_retained_terminal_target_zero_novel_bridge_rows": str(
            sum(
                retained_terminal_target_zero_novel_bridge_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_terminal_target_pair_supported_mate_bridge_rows": str(
            sum(
                terminal_target_pair_supported_mate_bridge_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_mate_terminal_zero_novel_extension_bridge_rows": str(
            sum(
                mate_terminal_zero_novel_extension_bridge_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_singleton_mate_terminal_zero_novel_extension_bridge_rows": str(
            sum(
                singleton_mate_terminal_zero_novel_extension_bridge_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_mate_terminal_pair_supported_extension_bridge_rows": str(
            sum(
                mate_terminal_pair_supported_extension_bridge_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_short_gap_mate_terminal_pair_supported_extension_bridge_rows": str(
            sum(
                short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_low_novel_chained_mate_bridge_rows": str(
            sum(
                low_novel_chained_mate_bridge_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_zero_novel_terminal_mate_junction_bridge_rows": str(
            sum(
                zero_novel_terminal_mate_junction_bridge_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_long_pair_supported_terminal_mate_gap_bridge_rows": str(
            sum(
                long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_long_terminal_mate_extension_bridge_rows": str(
            sum(
                long_terminal_mate_extension_bridge_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_anchored_reverse_mate_zero_novel_terminal_extension_rows": str(
            sum(
                anchored_reverse_mate_zero_novel_terminal_extension_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in selected
            )
        ),
        "selected_paired_mate_chain_bridge_rows": str(
            sum(paired_mate_chain_bridge_selection_allowed(row, args) for row in selected)
        ),
        "selected_zero_novel_mate_chain_order_bridge_rows": str(
            sum(
                zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
                for row in selected
            )
        ),
        "selected_zero_novel_contained_mate_subpath_bridge_rows": str(
            sum(
                zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
                for row in selected
            )
        ),
        "selected_zero_novel_contained_stitch_subpath_filtered_rows": str(
            sum(
                zero_novel_contained_mate_subpath_stitch_subpath_filtered(row, args)
                for row in ready_rows
            )
        ),
        "selected_high_sourcepair_paired_mate_chain_bridge_rows": str(
            sum(
                high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args)
                for row in selected
            )
        ),
        "selected_seed_pair_mate_singleton_bridge_rows": str(
            sum(
                seed_pair_mate_singleton_bridge_selection_allowed(row, args)
                for row in selected
            )
        ),
        "selected_low_novel_seed_pair_mate_singleton_bridge_rows": str(
            sum(
                low_novel_seed_pair_mate_singleton_bridge_selection_allowed(row, args)
                for row in selected
            )
        ),
        "selected_near_gap_pair_supported_mate_singleton_bridge_rows": str(
            sum(
                near_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
                for row in selected
            )
        ),
        "selected_tight_gap_pair_supported_mate_singleton_bridge_rows": str(
            sum(
                tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
                for row in selected
            )
        ),
        "selected_terminal_boundary_extension_bases": str(
            sum(
                parse_int(row.get("selected_terminal_extension_bases", "0"))
                for row in selected
            )
        ),
        "selected_added_bases": str(
            sum(parse_int(row.get("added_bases", "0")) for row in selected)
        ),
        "selected_added_bases_filtered_rows": str(
            sum(
                getattr(args, "min_selected_added_bases", None) is not None
                and not selected_added_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in ready_rows
            )
        ),
        "selected_nonterminal_filtered_rows": str(
            sum(
                args.require_selected_terminal_bridge
                and not terminal_bridge_row(row)
                and not low_novel_chained_mate_bridge_selection_allowed(row, args)
                and not paired_mate_chain_bridge_selection_allowed(row, args)
                and not high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args)
                and not seed_pair_mate_singleton_bridge_selection_allowed(row, args)
                and not low_novel_seed_pair_mate_singleton_bridge_selection_allowed(
                    row,
                    args,
                )
                and not near_gap_pair_supported_mate_singleton_bridge_selection_allowed(
                    row,
                    args,
                )
                and not tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(
                    row,
                    args,
                )
                and not zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
                and not zero_novel_contained_mate_subpath_bridge_selection_allowed(
                    row,
                    args,
                )
                for row in ready_rows
            )
        ),
        "selected_terminal_source_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and args.require_selected_terminal_source
                and not terminal_source_selection_allowed(row, args)
                for row in ready_rows
            )
        ),
        "selected_source_exact_boundary_pair_support_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and args.min_selected_source_exact_boundary_pair_support is not None
                and not source_exact_boundary_pair_support_selection_allowed(row, args)
                for row in ready_rows
            )
        ),
        "selected_target_mate_source_candidate_count_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and source_exact_boundary_pair_support_selection_allowed(row, args)
                and args.min_selected_target_mate_source_candidate_count is not None
                and not target_mate_source_candidate_count_selection_allowed(row, args)
                for row in ready_rows
            )
        ),
        "selected_target_mate_min_overlap_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and source_exact_boundary_pair_support_selection_allowed(row, args)
                and target_mate_source_candidate_count_selection_allowed(row, args)
                and args.min_selected_target_mate_min_overlap_bases is not None
                and not target_mate_min_overlap_selection_allowed(row, args)
                for row in ready_rows
            )
        ),
        "selected_source_target_seed_pair_support_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and source_exact_boundary_pair_support_selection_allowed(row, args)
                and target_mate_source_candidate_count_selection_allowed(row, args)
                and target_mate_min_overlap_selection_allowed(row, args)
                and args.min_selected_source_target_seed_pair_support is not None
                and not source_target_seed_pair_support_selection_allowed(row, args)
                for row in ready_rows
            )
        ),
        "selected_overlap_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_endpoint_evidence_selection_allowed(row, args)
                and parse_int(row.get("overlap_equivalent_bases", "0"))
                < args.min_selected_overlap_equivalent_bases
                for row in ready_rows
            )
        ),
        "selected_gap_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and args.max_selected_gap_equivalent_bases is not None
                and parse_int(row.get("gap_equivalent_bases", "0"))
                > args.max_selected_gap_equivalent_bases
                for row in ready_rows
            )
        ),
        "selected_terminal_boundary_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and args.require_selected_terminal_boundary_extension
                and selected_terminal_extension_bases_for_selection(
                    row,
                    args,
                    read_trim_counts,
                )
                <= 0
                for row in ready_rows
            )
        ),
        "selected_terminal_extension_bases_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and getattr(args, "min_selected_terminal_extension_bases", None)
                is not None
                and selected_terminal_extension_bases_for_selection(
                    row,
                    args,
                    read_trim_counts,
                )
                < args.min_selected_terminal_extension_bases
                for row in ready_rows
            )
        ),
        "selected_terminal_gap_closed_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and getattr(args, "min_selected_terminal_gap_closed_fraction", None)
                is not None
                and not terminal_gap_closed_fraction_selection_allowed(row, args)
                for row in ready_rows
            )
        ),
        "selected_terminal_gap_overrun_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and terminal_gap_closed_fraction_selection_allowed(row, args)
                and getattr(args, "max_selected_terminal_gap_overrun_bases", None)
                is not None
                and not terminal_gap_overrun_selection_allowed(row, args)
                for row in ready_rows
            )
        ),
        "selected_terminal_gap_remaining_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and terminal_gap_closed_fraction_selection_allowed(row, args)
                and terminal_gap_overrun_selection_allowed(row, args)
                and getattr(args, "max_selected_terminal_gap_remaining_bases", None)
                is not None
                and not terminal_gap_remaining_selection_allowed(row, args)
                for row in ready_rows
            )
        ),
        "selected_low_closure_high_novel_terminal_extension_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and terminal_gap_geometry_selection_allowed(row, args)
                and low_closure_high_novel_terminal_extension_filtered(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in ready_rows
            )
        ),
        "selected_read_kmer_trim_required_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and terminal_gap_geometry_selection_allowed(row, args)
                and args.require_selected_read_kmer_trim
                and sum(
                    selected_trim_bases(row, args, read_trim_counts)[key]
                    for key in ("read_left", "read_right")
                )
                <= 0
                for row in ready_rows
            )
        ),
        "selected_trim_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and len(trimmed_bridge_sequence(row, args, read_trim_counts)) <= 0
                for row in ready_rows
            )
        ),
        "selected_read_kmer_support_fraction_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and getattr(args, "min_selected_read_kmer_support_fraction", None)
                is not None
                and parse_float(row.get("selected_read_support_fraction", "0"))
                < args.min_selected_read_kmer_support_fraction
                for row in ready_rows
            )
        ),
        "selected_read_kmer_unsupported_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and getattr(args, "max_selected_read_unsupported_kmers", None) is not None
                and parse_int(row.get("selected_read_unsupported_kmers", "0"))
                > args.max_selected_read_unsupported_kmers
                for row in ready_rows
            )
        ),
        "selected_read_internal_unsupported_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and read_kmer_unsupported_selection_allowed(row, args)
                and getattr(args, "max_selected_read_internal_unsupported_base_spans", None)
                is not None
                and parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0"))
                > args.max_selected_read_internal_unsupported_base_spans
                for row in ready_rows
            )
        ),
        "selected_read_longest_unsupported_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and read_kmer_unsupported_selection_allowed(row, args)
                and read_kmer_internal_unsupported_selection_allowed(row, args)
                and getattr(
                    args,
                    "max_selected_read_longest_unsupported_base_span_bases",
                    None,
                )
                is not None
                and parse_int(
                    row.get("selected_read_longest_unsupported_base_span_bases", "0")
                )
                > args.max_selected_read_longest_unsupported_base_span_bases
                for row in ready_rows
            )
        ),
        "selected_terminal_extension_read_support_fraction_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and read_kmer_unsupported_selection_allowed(row, args)
                and read_kmer_internal_unsupported_selection_allowed(row, args)
                and read_kmer_longest_unsupported_selection_allowed(row, args)
                and getattr(
                    args,
                    "min_selected_terminal_extension_read_kmer_support_fraction",
                    None,
                )
                is not None
                and parse_float(
                    row.get("selected_terminal_extension_read_support_fraction", "0")
                )
                < args.min_selected_terminal_extension_read_kmer_support_fraction
                for row in ready_rows
            )
        ),
        "selected_terminal_extension_read_unsupported_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and read_kmer_unsupported_selection_allowed(row, args)
                and read_kmer_internal_unsupported_selection_allowed(row, args)
                and read_kmer_longest_unsupported_selection_allowed(row, args)
                and terminal_extension_read_support_fraction_selection_allowed(row, args)
                and getattr(
                    args,
                    "max_selected_terminal_extension_read_unsupported_kmers",
                    None,
                )
                is not None
                and parse_int(
                    row.get("selected_terminal_extension_read_unsupported_kmers", "0")
                )
                > args.max_selected_terminal_extension_read_unsupported_kmers
                for row in ready_rows
            )
        ),
        "selected_terminal_extension_carrier_duplicate_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and read_kmer_unsupported_selection_allowed(row, args)
                and read_kmer_internal_unsupported_selection_allowed(row, args)
                and read_kmer_longest_unsupported_selection_allowed(row, args)
                and terminal_extension_read_support_fraction_selection_allowed(row, args)
                and terminal_extension_read_unsupported_selection_allowed(row, args)
                and getattr(
                    args,
                    "reject_selected_terminal_extension_carrier_duplicate",
                    False,
                )
                and row.get("selected_terminal_extension_carrier_duplicate", "false")
                == "true"
                for row in ready_rows
            )
        ),
        "selected_paired_mate_chain_required_filtered_rows": str(
            sum(
                getattr(args, "require_selected_paired_mate_chain_bridge", False)
                and not paired_mate_chain_bridge_selection_allowed(row, args)
                for row in ready_rows
            )
        ),
        "selected_zero_novel_mate_chain_order_required_filtered_rows": str(
            sum(
                getattr(
                    args,
                    "require_selected_zero_novel_mate_chain_order_bridge",
                    False,
                )
                and not zero_novel_mate_chain_order_bridge_selection_allowed(
                    row,
                    args,
                )
                for row in ready_rows
            )
        ),
        "selected_component_contained_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and read_kmer_unsupported_selection_allowed(row, args)
                and read_kmer_internal_unsupported_selection_allowed(row, args)
                and read_kmer_longest_unsupported_selection_allowed(row, args)
                and terminal_extension_read_support_fraction_selection_allowed(row, args)
                and terminal_extension_read_unsupported_selection_allowed(row, args)
                and terminal_extension_carrier_duplicate_selection_allowed(row, args)
                and args.reject_selected_component_contained
                and row.get("selected_component_contained", "false") == "true"
                for row in ready_rows
            )
        ),
        "selected_component_novel_required_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and read_kmer_unsupported_selection_allowed(row, args)
                and read_kmer_internal_unsupported_selection_allowed(row, args)
                and read_kmer_longest_unsupported_selection_allowed(row, args)
                and terminal_extension_read_support_fraction_selection_allowed(row, args)
                and terminal_extension_read_unsupported_selection_allowed(row, args)
                and terminal_extension_carrier_duplicate_selection_allowed(row, args)
                and component_contained_selection_allowed(row, args)
                and args.require_selected_component_novel_kmers
                and parse_int(row.get("selected_component_novel_kmers", "0")) <= 0
                for row in ready_rows
            )
        ),
        "selected_component_novel_min_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and read_kmer_unsupported_selection_allowed(row, args)
                and read_kmer_internal_unsupported_selection_allowed(row, args)
                and read_kmer_longest_unsupported_selection_allowed(row, args)
                and terminal_extension_read_support_fraction_selection_allowed(row, args)
                and terminal_extension_read_unsupported_selection_allowed(row, args)
                and terminal_extension_carrier_duplicate_selection_allowed(row, args)
                and component_contained_selection_allowed(row, args)
                and component_novel_required_selection_allowed(row, args)
                and effective_min_selected_component_novel_kmers(row, args) is not None
                and parse_int(row.get("selected_component_novel_kmers", "0"))
                < effective_min_selected_component_novel_kmers(row, args)
                for row in ready_rows
            )
        ),
        "selected_component_novel_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and read_kmer_unsupported_selection_allowed(row, args)
                and read_kmer_internal_unsupported_selection_allowed(row, args)
                and read_kmer_longest_unsupported_selection_allowed(row, args)
                and terminal_extension_read_support_fraction_selection_allowed(row, args)
                and terminal_extension_read_unsupported_selection_allowed(row, args)
                and terminal_extension_carrier_duplicate_selection_allowed(row, args)
                and component_contained_selection_allowed(row, args)
                and component_novel_required_selection_allowed(row, args)
                and component_novel_min_selection_allowed(row, args)
                and component_novel_fraction_selection_allowed(row, args)
                and component_novel_pair_support_selection_allowed(row, args)
                and component_novel_source_pair_support_selection_allowed(row, args)
                and not component_novel_max_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                for row in ready_rows
            )
        ),
        "selected_component_novel_fraction_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and read_kmer_unsupported_selection_allowed(row, args)
                and read_kmer_internal_unsupported_selection_allowed(row, args)
                and read_kmer_longest_unsupported_selection_allowed(row, args)
                and terminal_extension_read_support_fraction_selection_allowed(row, args)
                and terminal_extension_read_unsupported_selection_allowed(row, args)
                and terminal_extension_carrier_duplicate_selection_allowed(row, args)
                and component_contained_selection_allowed(row, args)
                and component_novel_required_selection_allowed(row, args)
                and component_novel_min_selection_allowed(row, args)
                and args.min_selected_component_novel_fraction is not None
                and parse_float(row.get("selected_component_novel_fraction", "0"))
                < args.min_selected_component_novel_fraction
                for row in ready_rows
            )
        ),
        "selected_component_novel_pair_support_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and read_kmer_unsupported_selection_allowed(row, args)
                and read_kmer_internal_unsupported_selection_allowed(row, args)
                and read_kmer_longest_unsupported_selection_allowed(row, args)
                and terminal_extension_read_support_fraction_selection_allowed(row, args)
                and terminal_extension_read_unsupported_selection_allowed(row, args)
                and terminal_extension_carrier_duplicate_selection_allowed(row, args)
                and component_contained_selection_allowed(row, args)
                and component_novel_required_selection_allowed(row, args)
                and component_novel_min_selection_allowed(row, args)
                and component_novel_fraction_selection_allowed(row, args)
                and (
                    getattr(
                        args,
                        "min_selected_component_novel_pair_supported_kmers",
                        None,
                    )
                    is not None
                    or getattr(
                        args,
                        "min_selected_component_novel_pair_supported_fraction",
                        None,
                    )
                    is not None
                )
                and not component_novel_pair_support_selection_allowed(row, args)
                for row in ready_rows
            )
        ),
        "selected_component_novel_source_pair_support_filtered_rows": str(
            sum(
                terminal_selection_base_allowed(row, args)
                and terminal_source_selection_allowed(row, args)
                and terminal_overlap_selection_allowed(row, args)
                and terminal_gap_selection_allowed(row, args)
                and terminal_boundary_selection_allowed(row, args, read_trim_counts)
                and terminal_extension_bases_selection_allowed(
                    row,
                    args,
                    read_trim_counts,
                )
                and read_kmer_trim_required_selection_allowed(row, args, read_trim_counts)
                and selected_trim_selection_allowed(row, args, read_trim_counts)
                and read_kmer_support_fraction_selection_allowed(row, args)
                and read_kmer_unsupported_selection_allowed(row, args)
                and read_kmer_internal_unsupported_selection_allowed(row, args)
                and read_kmer_longest_unsupported_selection_allowed(row, args)
                and terminal_extension_read_support_fraction_selection_allowed(row, args)
                and terminal_extension_read_unsupported_selection_allowed(row, args)
                and terminal_extension_carrier_duplicate_selection_allowed(row, args)
                and component_contained_selection_allowed(row, args)
                and component_novel_required_selection_allowed(row, args)
                and component_novel_min_selection_allowed(row, args)
                and component_novel_fraction_selection_allowed(row, args)
                and component_novel_pair_support_selection_allowed(row, args)
                and (
                    getattr(
                        args,
                        "min_selected_component_novel_source_pair_supported_kmers",
                        None,
                    )
                    is not None
                    or getattr(
                        args,
                        "min_selected_component_novel_source_pair_supported_fraction",
                        None,
                    )
                    is not None
                )
                and not component_novel_source_pair_support_selection_allowed(row, args)
                for row in ready_rows
            )
        ),
        "selected_read_kmer_trimmed_rows": str(
            sum(
                parse_int(row.get("selected_read_kmer_trim_left_bases", "0")) > 0
                or parse_int(row.get("selected_read_kmer_trim_right_bases", "0")) > 0
                for row in selected
            )
        ),
        "selected_read_unsupported_island_trimmed_rows": str(
            sum(
                parse_int(row.get("selected_read_unsupported_island_trim_left_bases", "0")) > 0
                or parse_int(
                    row.get("selected_read_unsupported_island_trim_right_bases", "0")
                )
                > 0
                for row in selected
            )
        ),
        "no_local_walk_rows": str(counts.get("no_local_walk", 0)),
        "ambiguous_rows": str(counts.get("ambiguous_local_walk", 0)),
        "state_limit_rows": str(counts.get("state_limit", 0)),
        "seed_too_short_rows": str(counts.get("seed_too_short", 0)),
        "fallback_local_walk_rows": str(counts.get("fallback_local_walk_bridge", 0)),
        "fallback_alternate_walk_rows": str(
            sum(parse_int(row.get("fallback_alternate_walk_rows", "0")) for row in rows)
        ),
        "fallback_alternate_target_suffix_supported_rows": str(
            sum(
                parse_int(
                    row.get("fallback_alternate_target_suffix_supported_rows", "0")
                )
                for row in rows
            )
        ),
        "fallback_alternate_dual_suffix_supported_rows": str(
            sum(
                parse_int(
                    row.get("fallback_alternate_dual_suffix_supported_rows", "0")
                )
                for row in rows
            )
        ),
        "carrier_avoidance_candidate_rows": str(
            sum(row.get("carrier_avoidance_status", "") != "" for row in rows)
        ),
        "carrier_avoidance_no_accepted_path_rows": str(
            sum(
                row.get("carrier_avoidance_status", "") == "no_nonduplicate_path"
                for row in rows
            )
        ),
        "carrier_avoidance_accepted_path_rows": str(
            sum(
                row.get("carrier_avoidance_status", "") == "accepted_nonduplicate_path"
                for row in rows
            )
        ),
        "carrier_avoidance_ambiguous_rows": str(
            sum(
                row.get("carrier_avoidance_status", "") == "ambiguous_nonduplicate_paths"
                for row in rows
            )
        ),
        "carrier_avoidance_rejected_paths": str(
            sum(parse_int(row.get("carrier_avoidance_rejected_paths", "0")) for row in rows)
        ),
        "dropped_component_records": str(len(drops)),
        "drop_selected_contained_terminal_records": str(
            args.drop_selected_contained_terminal_records
        ).lower(),
        "replay_records": str(len(replay_records) if replay_records else ""),
        "replay_bases": str(sum(len(record.seq) for record in replay_records)) if replay_records else "",
        "walk_k": str(args.walk_k),
        "min_edge_count": str(args.min_edge_count),
        "ready_min_path_edge_count": str(args.ready_min_path_edge_count),
        "fallback_no_local_walk_k": (
            ""
            if getattr(args, "fallback_no_local_walk_k", None) is None
            else str(getattr(args, "fallback_no_local_walk_k"))
        ),
        "fallback_no_local_walk_min_source_target_seed_pair_support": str(
            getattr(
                args,
                "fallback_no_local_walk_min_source_target_seed_pair_support",
                "",
            )
        ),
        "fallback_no_local_walk_min_source_exact_boundary_pair_support": str(
            getattr(
                args,
                "fallback_no_local_walk_min_source_exact_boundary_pair_support",
                "",
            )
        ),
        "fallback_no_local_walk_max_terminal_gap_bases": str(
            getattr(args, "fallback_no_local_walk_max_terminal_gap_bases", "")
        ),
        "fallback_no_local_walk_min_chained_target_candidate_count": str(
            getattr(
                args,
                "fallback_no_local_walk_min_chained_target_candidate_count",
                "",
            )
        ),
        "fallback_no_local_walk_min_chained_target_overlap_bases": str(
            getattr(
                args,
                "fallback_no_local_walk_min_chained_target_overlap_bases",
                "",
            )
        ),
        "fallback_no_local_walk_require_full_status_protein_support": str(
            getattr(
                args,
                "fallback_no_local_walk_require_full_status_protein_support",
                False,
            )
        ).lower(),
        "fallback_alternate_max_paths": str(
            getattr(args, "fallback_alternate_max_paths", "")
        ),
        "fallback_alternate_max_node_visits": str(
            getattr(args, "fallback_alternate_max_node_visits", "")
        ),
        "require_selected_terminal_bridge": (
            "true" if args.require_selected_terminal_bridge else "false"
        ),
        "require_selected_terminal_source": (
            "true" if args.require_selected_terminal_source else "false"
        ),
        "require_selected_terminal_boundary_extension": (
            "true" if args.require_selected_terminal_boundary_extension else "false"
        ),
        "require_selected_read_kmer_trim": (
            "true" if args.require_selected_read_kmer_trim else "false"
        ),
        "terminal_orientations": args.terminal_orientations,
        "terminal_record_filters": ";".join(args.terminal_record),
        "selected_bridge_id_filters": ";".join(
            getattr(args, "selected_bridge_id", [])
        ),
        "selected_bridge_id_filtered_rows": str(
            sum(not selected_bridge_id_filter_allowed(row, args) for row in ready_rows)
        ),
        "min_selected_source_exact_boundary_pair_support": (
            ""
            if args.min_selected_source_exact_boundary_pair_support is None
            else str(args.min_selected_source_exact_boundary_pair_support)
        ),
        "min_selected_target_mate_source_candidate_count": (
            ""
            if args.min_selected_target_mate_source_candidate_count is None
            else str(args.min_selected_target_mate_source_candidate_count)
        ),
        "min_selected_target_mate_min_overlap_bases": (
            ""
            if args.min_selected_target_mate_min_overlap_bases is None
            else str(args.min_selected_target_mate_min_overlap_bases)
        ),
        "min_selected_source_target_seed_pair_support": (
            ""
            if args.min_selected_source_target_seed_pair_support is None
            else str(args.min_selected_source_target_seed_pair_support)
        ),
        "min_selected_overlap_equivalent_bases": str(
            args.min_selected_overlap_equivalent_bases
        ),
        "max_selected_gap_equivalent_bases": (
            "" if args.max_selected_gap_equivalent_bases is None
            else str(args.max_selected_gap_equivalent_bases)
        ),
        "min_selected_terminal_extension_bases": (
            ""
            if args.min_selected_terminal_extension_bases is None
            else str(args.min_selected_terminal_extension_bases)
        ),
        "min_selected_added_bases": (
            ""
            if getattr(args, "min_selected_added_bases", None) is None
            else str(args.min_selected_added_bases)
        ),
        "min_selected_terminal_gap_closed_fraction": (
            ""
            if args.min_selected_terminal_gap_closed_fraction is None
            else format_float(args.min_selected_terminal_gap_closed_fraction)
        ),
        "max_selected_terminal_gap_overrun_bases": (
            ""
            if args.max_selected_terminal_gap_overrun_bases is None
            else str(args.max_selected_terminal_gap_overrun_bases)
        ),
        "max_selected_terminal_gap_remaining_bases": (
            ""
            if args.max_selected_terminal_gap_remaining_bases is None
            else str(args.max_selected_terminal_gap_remaining_bases)
        ),
        "max_extension_bases": str(args.max_extension_bases),
        "mate_orientations": args.mate_orientations,
        "require_safe": ("true" if args.require_safe else "false"),
        "scan_revcomp_reads": ("true" if args.scan_revcomp_reads else "false"),
        "selected_trim_left_bases": str(args.selected_trim_left_bases),
        "selected_trim_right_bases": str(args.selected_trim_right_bases),
        "selected_read_kmer_trim_k": str(args.selected_read_kmer_trim_k),
        "selected_read_kmer_trim_min_count": str(args.selected_read_kmer_trim_min_count),
        "selected_read_kmer_trim_ends": args.selected_read_kmer_trim_ends,
        "selected_read_kmer_support_k": str(args.selected_read_kmer_support_k),
        "selected_read_kmer_support_min_count": str(
            args.selected_read_kmer_support_min_count
        ),
        "min_selected_read_kmer_support_fraction": (
            ""
            if args.min_selected_read_kmer_support_fraction is None
            else str(args.min_selected_read_kmer_support_fraction)
        ),
        "max_selected_read_unsupported_kmers": (
            ""
            if args.max_selected_read_unsupported_kmers is None
            else str(args.max_selected_read_unsupported_kmers)
        ),
        "max_selected_read_internal_unsupported_base_spans": (
            ""
            if args.max_selected_read_internal_unsupported_base_spans is None
            else str(args.max_selected_read_internal_unsupported_base_spans)
        ),
        "max_selected_read_longest_unsupported_base_span_bases": (
            ""
            if args.max_selected_read_longest_unsupported_base_span_bases is None
            else str(args.max_selected_read_longest_unsupported_base_span_bases)
        ),
        "selected_read_unsupported_island_trim": args.selected_read_unsupported_island_trim,
        "min_selected_terminal_extension_read_kmer_support_fraction": (
            ""
            if args.min_selected_terminal_extension_read_kmer_support_fraction is None
            else str(args.min_selected_terminal_extension_read_kmer_support_fraction)
        ),
        "max_selected_terminal_extension_read_unsupported_kmers": (
            ""
            if args.max_selected_terminal_extension_read_unsupported_kmers is None
            else str(args.max_selected_terminal_extension_read_unsupported_kmers)
        ),
        "avoid_selected_terminal_extension_carrier_duplicate": (
            "true"
            if args.avoid_selected_terminal_extension_carrier_duplicate
            else "false"
        ),
        "carrier_avoidance_max_paths": str(args.carrier_avoidance_max_paths),
        "carrier_avoidance_max_node_visits": str(args.carrier_avoidance_max_node_visits),
        "reject_selected_terminal_extension_carrier_duplicate": (
            "true"
            if args.reject_selected_terminal_extension_carrier_duplicate
            else "false"
        ),
        "selected_component_kmer_k": str(args.selected_component_kmer_k),
        "reject_selected_component_contained": (
            "true" if args.reject_selected_component_contained else "false"
        ),
        "require_selected_component_novel_kmers": (
            "true" if args.require_selected_component_novel_kmers else "false"
        ),
        "min_selected_component_novel_kmers": (
            ""
            if args.min_selected_component_novel_kmers is None
            else str(args.min_selected_component_novel_kmers)
        ),
        "gapless_component_novel_max_gap_equivalent_bases": (
            ""
            if args.gapless_component_novel_max_gap_equivalent_bases is None
            else str(args.gapless_component_novel_max_gap_equivalent_bases)
        ),
        "gapless_min_selected_component_novel_kmers": (
            ""
            if args.gapless_min_selected_component_novel_kmers is None
            else str(args.gapless_min_selected_component_novel_kmers)
        ),
        "min_selected_component_novel_fraction": (
            ""
            if args.min_selected_component_novel_fraction is None
            else format_float(args.min_selected_component_novel_fraction)
        ),
        "min_selected_component_novel_pair_support": str(
            args.min_selected_component_novel_pair_support
        ),
        "min_selected_component_novel_pair_supported_kmers": (
            ""
            if args.min_selected_component_novel_pair_supported_kmers is None
            else str(args.min_selected_component_novel_pair_supported_kmers)
        ),
        "min_selected_component_novel_pair_supported_fraction": (
            ""
            if args.min_selected_component_novel_pair_supported_fraction is None
            else format_float(
                args.min_selected_component_novel_pair_supported_fraction
            )
        ),
        "min_selected_component_novel_source_pair_support": str(
            args.min_selected_component_novel_source_pair_support
        ),
        "min_selected_component_novel_source_pair_supported_kmers": (
            ""
            if args.min_selected_component_novel_source_pair_supported_kmers is None
            else str(args.min_selected_component_novel_source_pair_supported_kmers)
        ),
        "min_selected_component_novel_source_pair_supported_fraction": (
            ""
            if args.min_selected_component_novel_source_pair_supported_fraction is None
            else format_float(
                args.min_selected_component_novel_source_pair_supported_fraction
            )
        ),
        "min_selected_component_novel_target_pair_support": str(
            getattr(args, "min_selected_component_novel_target_pair_support", "")
        ),
        "allow_selected_source_anchored_zero_extension_stitch": str(
            args.allow_selected_source_anchored_zero_extension_stitch
        ).lower(),
        "allow_selected_contained_terminal_boundary_extension": str(
            args.allow_selected_contained_terminal_boundary_extension
        ).lower(),
        "allow_selected_low_novel_seed_pair_terminal_extension": str(
            args.allow_selected_low_novel_seed_pair_terminal_extension
        ).lower(),
        "max_selected_low_novel_seed_pair_component_novel_kmers": str(
            args.max_selected_low_novel_seed_pair_component_novel_kmers
        ),
        "allow_selected_retained_terminal_target_zero_novel_bridge": str(
            args.allow_selected_retained_terminal_target_zero_novel_bridge
        ).lower(),
        "max_selected_retained_terminal_target_gap_bases": str(
            args.max_selected_retained_terminal_target_gap_bases
        ),
        "min_selected_retained_terminal_target_exact_boundary_pair_support": str(
            args.min_selected_retained_terminal_target_exact_boundary_pair_support
        ),
        "allow_selected_terminal_target_pair_supported_mate_bridge": str(
            args.allow_selected_terminal_target_pair_supported_mate_bridge
        ).lower(),
        "max_selected_terminal_target_pair_supported_mate_bridge_gap_bases": str(
            args.max_selected_terminal_target_pair_supported_mate_bridge_gap_bases
        ),
        "max_selected_terminal_target_pair_supported_mate_bridge_component_novel_kmers": str(
            args.max_selected_terminal_target_pair_supported_mate_bridge_component_novel_kmers
        ),
        "min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_kmers": str(
            args.min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_kmers
        ),
        "min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_fraction": (
            format_float(
                args.min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_fraction
            )
        ),
        "min_selected_terminal_target_pair_supported_mate_bridge_target_exact_boundary_pair_support": str(
            args.min_selected_terminal_target_pair_supported_mate_bridge_target_exact_boundary_pair_support
        ),
        "min_selected_terminal_target_pair_supported_mate_bridge_chained_source_overlap_bases": str(
            args.min_selected_terminal_target_pair_supported_mate_bridge_chained_source_overlap_bases
        ),
        "allow_selected_mate_terminal_zero_novel_extension_bridge": str(
            args.allow_selected_mate_terminal_zero_novel_extension_bridge
        ).lower(),
        "max_selected_mate_terminal_zero_novel_extension_gap_bases": str(
            args.max_selected_mate_terminal_zero_novel_extension_gap_bases
        ),
        "min_selected_mate_terminal_zero_novel_extension_bases": str(
            args.min_selected_mate_terminal_zero_novel_extension_bases
        ),
        "min_selected_mate_terminal_zero_novel_extension_seed_pair_support": str(
            args.min_selected_mate_terminal_zero_novel_extension_seed_pair_support
        ),
        "min_selected_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support": str(
            args.min_selected_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support
        ),
        "min_selected_mate_terminal_zero_novel_extension_chained_source_candidate_count": str(
            args.min_selected_mate_terminal_zero_novel_extension_chained_source_candidate_count
        ),
        "min_selected_mate_terminal_zero_novel_extension_chained_overlap_bases": str(
            args.min_selected_mate_terminal_zero_novel_extension_chained_overlap_bases
        ),
        "allow_selected_singleton_mate_terminal_zero_novel_extension_bridge": str(
            args.allow_selected_singleton_mate_terminal_zero_novel_extension_bridge
        ).lower(),
        "min_selected_singleton_mate_terminal_zero_novel_extension_seed_pair_support": str(
            args.min_selected_singleton_mate_terminal_zero_novel_extension_seed_pair_support
        ),
        "min_selected_singleton_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support": str(
            args.min_selected_singleton_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support
        ),
        "min_selected_singleton_mate_terminal_zero_novel_extension_read_support_fraction": (
            format_float(
                args.min_selected_singleton_mate_terminal_zero_novel_extension_read_support_fraction
            )
        ),
        "max_selected_singleton_mate_terminal_zero_novel_extension_read_unsupported_kmers": str(
            args.max_selected_singleton_mate_terminal_zero_novel_extension_read_unsupported_kmers
        ),
        "max_selected_singleton_mate_terminal_zero_novel_extension_read_internal_unsupported_base_spans": str(
            args.max_selected_singleton_mate_terminal_zero_novel_extension_read_internal_unsupported_base_spans
        ),
        "max_selected_singleton_mate_terminal_zero_novel_extension_read_longest_unsupported_base_span_bases": str(
            args.max_selected_singleton_mate_terminal_zero_novel_extension_read_longest_unsupported_base_span_bases
        ),
        "min_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_support_fraction": (
            format_float(
                args.min_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_support_fraction
            )
        ),
        "max_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_unsupported_kmers": str(
            args.max_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_unsupported_kmers
        ),
        "allow_selected_mate_terminal_pair_supported_extension_bridge": str(
            args.allow_selected_mate_terminal_pair_supported_extension_bridge
        ).lower(),
        "max_selected_mate_terminal_pair_supported_extension_gap_bases": str(
            args.max_selected_mate_terminal_pair_supported_extension_gap_bases
        ),
        "min_selected_mate_terminal_pair_supported_extension_bases": str(
            args.min_selected_mate_terminal_pair_supported_extension_bases
        ),
        "min_selected_mate_terminal_pair_supported_extension_gap_closed_fraction": (
            format_float(
                args.min_selected_mate_terminal_pair_supported_extension_gap_closed_fraction
            )
        ),
        "min_selected_mate_terminal_pair_supported_extension_seed_pair_support": str(
            args.min_selected_mate_terminal_pair_supported_extension_seed_pair_support
        ),
        "min_selected_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support": str(
            args.min_selected_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support
        ),
        "min_selected_mate_terminal_pair_supported_extension_chained_source_candidate_count": str(
            args.min_selected_mate_terminal_pair_supported_extension_chained_source_candidate_count
        ),
        "min_selected_mate_terminal_pair_supported_extension_chained_source_overlap_bases": str(
            args.min_selected_mate_terminal_pair_supported_extension_chained_source_overlap_bases
        ),
        "max_selected_mate_terminal_pair_supported_extension_component_novel_kmers": str(
            args.max_selected_mate_terminal_pair_supported_extension_component_novel_kmers
        ),
        "min_selected_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers": str(
            args.min_selected_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers
        ),
        "min_selected_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction": (
            format_float(
                args.min_selected_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction
            )
        ),
        "min_selected_mate_terminal_pair_supported_extension_read_support_fraction": (
            format_float(
                args.min_selected_mate_terminal_pair_supported_extension_read_support_fraction
            )
        ),
        "max_selected_mate_terminal_pair_supported_extension_read_unsupported_kmers": str(
            args.max_selected_mate_terminal_pair_supported_extension_read_unsupported_kmers
        ),
        "max_selected_mate_terminal_pair_supported_extension_read_internal_unsupported_base_spans": str(
            args.max_selected_mate_terminal_pair_supported_extension_read_internal_unsupported_base_spans
        ),
        "max_selected_mate_terminal_pair_supported_extension_read_longest_unsupported_base_span_bases": str(
            args.max_selected_mate_terminal_pair_supported_extension_read_longest_unsupported_base_span_bases
        ),
        "min_selected_mate_terminal_pair_supported_extension_terminal_read_support_fraction": (
            format_float(
                args.min_selected_mate_terminal_pair_supported_extension_terminal_read_support_fraction
            )
        ),
        "max_selected_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers": str(
            args.max_selected_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers
        ),
        "allow_selected_short_gap_mate_terminal_pair_supported_extension_bridge": str(
            args.allow_selected_short_gap_mate_terminal_pair_supported_extension_bridge
        ).lower(),
        "max_selected_short_gap_mate_terminal_pair_supported_extension_gap_bases": str(
            args.max_selected_short_gap_mate_terminal_pair_supported_extension_gap_bases
        ),
        "min_selected_short_gap_mate_terminal_pair_supported_extension_bases": str(
            args.min_selected_short_gap_mate_terminal_pair_supported_extension_bases
        ),
        "max_selected_short_gap_mate_terminal_pair_supported_extension_bases": str(
            args.max_selected_short_gap_mate_terminal_pair_supported_extension_bases
        ),
        "min_selected_short_gap_mate_terminal_pair_supported_extension_gap_closed_fraction": (
            format_float(
                args.min_selected_short_gap_mate_terminal_pair_supported_extension_gap_closed_fraction
            )
        ),
        "min_selected_short_gap_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support": str(
            args.min_selected_short_gap_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support
        ),
        "max_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_kmers": str(
            args.max_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_kmers
        ),
        "min_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers": str(
            args.min_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers
        ),
        "min_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction": (
            format_float(
                args.min_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction
            )
        ),
        "min_selected_short_gap_mate_terminal_pair_supported_extension_read_support_fraction": (
            format_float(
                args.min_selected_short_gap_mate_terminal_pair_supported_extension_read_support_fraction
            )
        ),
        "max_selected_short_gap_mate_terminal_pair_supported_extension_read_unsupported_kmers": str(
            args.max_selected_short_gap_mate_terminal_pair_supported_extension_read_unsupported_kmers
        ),
        "max_selected_short_gap_mate_terminal_pair_supported_extension_read_internal_unsupported_base_spans": str(
            args.max_selected_short_gap_mate_terminal_pair_supported_extension_read_internal_unsupported_base_spans
        ),
        "max_selected_short_gap_mate_terminal_pair_supported_extension_read_longest_unsupported_base_span_bases": str(
            args.max_selected_short_gap_mate_terminal_pair_supported_extension_read_longest_unsupported_base_span_bases
        ),
        "min_selected_short_gap_mate_terminal_pair_supported_extension_terminal_read_support_fraction": (
            format_float(
                args.min_selected_short_gap_mate_terminal_pair_supported_extension_terminal_read_support_fraction
            )
        ),
        "max_selected_short_gap_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers": str(
            args.max_selected_short_gap_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers
        ),
        "allow_selected_low_novel_chained_mate_bridge": str(
            args.allow_selected_low_novel_chained_mate_bridge
        ).lower(),
        "max_selected_low_novel_chained_mate_bridge_gap_bases": str(
            args.max_selected_low_novel_chained_mate_bridge_gap_bases
        ),
        "max_selected_low_novel_chained_mate_bridge_component_novel_kmers": str(
            args.max_selected_low_novel_chained_mate_bridge_component_novel_kmers
        ),
        "min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_kmers": str(
            args.min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_kmers
        ),
        "min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_fraction": (
            format_float(
                args.min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_fraction
            )
        ),
        "min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_kmers": str(
            args.min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_kmers
        ),
        "min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_fraction": (
            format_float(
                args.min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_fraction
            )
        ),
        "min_selected_low_novel_chained_mate_bridge_chained_source_candidate_count": str(
            args.min_selected_low_novel_chained_mate_bridge_chained_source_candidate_count
        ),
        "min_selected_low_novel_chained_mate_bridge_chained_overlap_bases": str(
            args.min_selected_low_novel_chained_mate_bridge_chained_overlap_bases
        ),
        "allow_selected_zero_novel_terminal_mate_junction_bridge": str(
            args.allow_selected_zero_novel_terminal_mate_junction_bridge
        ).lower(),
        "max_selected_zero_novel_terminal_mate_junction_gap_bases": str(
            args.max_selected_zero_novel_terminal_mate_junction_gap_bases
        ),
        "max_selected_zero_novel_terminal_mate_junction_terminal_source_gap_bases": str(
            args.max_selected_zero_novel_terminal_mate_junction_terminal_source_gap_bases
        ),
        "min_selected_zero_novel_terminal_mate_junction_source_exact_boundary_pair_support": str(
            args.min_selected_zero_novel_terminal_mate_junction_source_exact_boundary_pair_support
        ),
        "min_selected_zero_novel_terminal_mate_junction_target_exact_boundary_pair_support": str(
            args.min_selected_zero_novel_terminal_mate_junction_target_exact_boundary_pair_support
        ),
        "min_selected_zero_novel_terminal_mate_junction_source_target_seed_pair_support": str(
            args.min_selected_zero_novel_terminal_mate_junction_source_target_seed_pair_support
        ),
        "min_selected_zero_novel_terminal_mate_junction_chained_source_candidate_count": str(
            args.min_selected_zero_novel_terminal_mate_junction_chained_source_candidate_count
        ),
        "min_selected_zero_novel_terminal_mate_junction_chained_overlap_bases": str(
            args.min_selected_zero_novel_terminal_mate_junction_chained_overlap_bases
        ),
        "allow_selected_long_pair_supported_terminal_mate_gap_bridge": str(
            getattr(args, "allow_selected_long_pair_supported_terminal_mate_gap_bridge", False)
        ).lower(),
        "max_selected_long_pair_supported_terminal_mate_gap_bases": str(
            getattr(args, "max_selected_long_pair_supported_terminal_mate_gap_bases", 600)
        ),
        "min_selected_long_pair_supported_terminal_mate_source_exact_boundary_pair_support": str(
            getattr(
                args,
                "min_selected_long_pair_supported_terminal_mate_source_exact_boundary_pair_support",
                1,
            )
        ),
        "min_selected_long_pair_supported_terminal_mate_chained_target_candidate_count": str(
            getattr(
                args,
                "min_selected_long_pair_supported_terminal_mate_chained_target_candidate_count",
                3,
            )
        ),
        "min_selected_long_pair_supported_terminal_mate_chained_target_overlap_bases": str(
            getattr(
                args,
                "min_selected_long_pair_supported_terminal_mate_chained_target_overlap_bases",
                30,
            )
        ),
        "min_selected_long_pair_supported_terminal_mate_component_novel_kmers": str(
            getattr(
                args,
                "min_selected_long_pair_supported_terminal_mate_component_novel_kmers",
                200,
            )
        ),
        "max_selected_long_pair_supported_terminal_mate_component_novel_kmers": str(
            getattr(
                args,
                "max_selected_long_pair_supported_terminal_mate_component_novel_kmers",
                260,
            )
        ),
        "min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_kmers": str(
            getattr(
                args,
                "min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_kmers",
                200,
            )
        ),
        "min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_fraction": format_float(
            getattr(
                args,
                "min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_fraction",
                0.95,
            )
        ),
        "min_selected_long_pair_supported_terminal_mate_read_support_fraction": format_float(
            getattr(
                args,
                "min_selected_long_pair_supported_terminal_mate_read_support_fraction",
                0.989,
            )
        ),
        "max_selected_long_pair_supported_terminal_mate_read_unsupported_kmers": str(
            getattr(
                args,
                "max_selected_long_pair_supported_terminal_mate_read_unsupported_kmers",
                9,
            )
        ),
        "max_selected_long_pair_supported_terminal_mate_read_internal_unsupported_base_spans": str(
            getattr(
                args,
                "max_selected_long_pair_supported_terminal_mate_read_internal_unsupported_base_spans",
                1,
            )
        ),
        "max_selected_long_pair_supported_terminal_mate_read_longest_unsupported_base_span_bases": str(
            getattr(
                args,
                "max_selected_long_pair_supported_terminal_mate_read_longest_unsupported_base_span_bases",
                35,
            )
        ),
        "allow_selected_long_terminal_mate_extension_bridge": str(
            getattr(args, "allow_selected_long_terminal_mate_extension_bridge", False)
        ).lower(),
        "min_selected_long_terminal_mate_extension_bases": str(
            getattr(args, "min_selected_long_terminal_mate_extension_bases", 100)
        ),
        "min_selected_long_terminal_mate_extension_gap_closed_fraction": format_float(
            getattr(
                args,
                "min_selected_long_terminal_mate_extension_gap_closed_fraction",
                1.0,
            )
        ),
        "max_selected_long_terminal_mate_extension_gap_bases": str(
            getattr(args, "max_selected_long_terminal_mate_extension_gap_bases", 160)
        ),
        "max_selected_long_terminal_mate_extension_component_novel_kmers": str(
            getattr(
                args,
                "max_selected_long_terminal_mate_extension_component_novel_kmers",
                30,
            )
        ),
        "min_selected_long_terminal_mate_extension_component_novel_pair_supported_fraction": format_float(
            getattr(
                args,
                "min_selected_long_terminal_mate_extension_component_novel_pair_supported_fraction",
                1.0,
            )
        ),
        "min_selected_long_terminal_mate_extension_component_novel_source_pair_supported_fraction": format_float(
            getattr(
                args,
                "min_selected_long_terminal_mate_extension_component_novel_source_pair_supported_fraction",
                1.0,
            )
        ),
        "min_selected_long_terminal_mate_extension_component_novel_target_pair_supported_fraction": format_float(
            getattr(
                args,
                "min_selected_long_terminal_mate_extension_component_novel_target_pair_supported_fraction",
                0.0,
            )
        ),
        "min_selected_long_terminal_mate_extension_component_novel_dual_seed_pair_supported_fraction": format_float(
            getattr(
                args,
                "min_selected_long_terminal_mate_extension_component_novel_dual_seed_pair_supported_fraction",
                0.0,
            )
        ),
        "reject_selected_reverse_mate_zero_novel_long_extension": str(
            getattr(args, "reject_selected_reverse_mate_zero_novel_long_extension", True)
        ).lower(),
        "reject_selected_reverse_mate_zero_novel_terminal_bridge": str(
            getattr(args, "reject_selected_reverse_mate_zero_novel_terminal_bridge", False)
        ).lower(),
        "allow_selected_anchored_reverse_mate_zero_novel_terminal_extension": str(
            getattr(
                args,
                "allow_selected_anchored_reverse_mate_zero_novel_terminal_extension",
                False,
            )
        ).lower(),
        "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_bases": str(
            args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_bases
        ),
        "max_selected_anchored_reverse_mate_zero_novel_terminal_extension_gap_bases": str(
            args.max_selected_anchored_reverse_mate_zero_novel_terminal_extension_gap_bases
        ),
        "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_source_exact_boundary_pair_support": str(
            args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_source_exact_boundary_pair_support
        ),
        "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_seed_pair_support": str(
            args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_seed_pair_support
        ),
        "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_candidate_count": str(
            args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_candidate_count
        ),
        "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_overlap_bases": str(
            args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_overlap_bases
        ),
        "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_read_support_fraction": format_float(
            args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_read_support_fraction
        ),
        "max_selected_anchored_reverse_mate_zero_novel_terminal_extension_read_unsupported_kmers": str(
            args.max_selected_anchored_reverse_mate_zero_novel_terminal_extension_read_unsupported_kmers
        ),
        "min_selected_anchored_reverse_mate_zero_novel_terminal_extension_terminal_read_support_fraction": format_float(
            args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_terminal_read_support_fraction
        ),
        "max_selected_anchored_reverse_mate_zero_novel_terminal_extension_terminal_read_unsupported_kmers": str(
            args.max_selected_anchored_reverse_mate_zero_novel_terminal_extension_terminal_read_unsupported_kmers
        ),
        "reject_selected_terminal_source_reverse_mate_unpaired_novel_bridge": str(
            getattr(
                args,
                "reject_selected_terminal_source_reverse_mate_unpaired_novel_bridge",
                False,
            )
        ).lower(),
        "reject_selected_low_closure_high_novel_terminal_extension": str(
            getattr(
                args,
                "reject_selected_low_closure_high_novel_terminal_extension",
                False,
            )
        ).lower(),
        "min_selected_low_closure_high_novel_terminal_gap_closed_fraction": (
            format_float(
                getattr(
                    args,
                    "min_selected_low_closure_high_novel_terminal_gap_closed_fraction",
                    0.15,
                )
            )
        ),
        "max_selected_low_closure_high_novel_terminal_component_novel_fraction": (
            format_float(
                getattr(
                    args,
                    "max_selected_low_closure_high_novel_terminal_component_novel_fraction",
                    0.5,
                )
            )
        ),
        "min_selected_long_terminal_mate_extension_source_exact_boundary_pair_support": str(
            getattr(
                args,
                "min_selected_long_terminal_mate_extension_source_exact_boundary_pair_support",
                3,
            )
        ),
        "min_selected_long_terminal_mate_extension_seed_pair_support": str(
            getattr(args, "min_selected_long_terminal_mate_extension_seed_pair_support", 1)
        ),
        "min_selected_long_terminal_mate_extension_chained_target_candidate_count": str(
            getattr(
                args,
                "min_selected_long_terminal_mate_extension_chained_target_candidate_count",
                3,
            )
        ),
        "min_selected_long_terminal_mate_extension_chained_target_overlap_bases": str(
            getattr(
                args,
                "min_selected_long_terminal_mate_extension_chained_target_overlap_bases",
                50,
            )
        ),
        "allow_selected_near_gap_pair_supported_mate_singleton_bridge": str(
            args.allow_selected_near_gap_pair_supported_mate_singleton_bridge
        ).lower(),
        "max_selected_near_gap_pair_supported_mate_singleton_gap_bases": str(
            args.max_selected_near_gap_pair_supported_mate_singleton_gap_bases
        ),
        "max_selected_near_gap_pair_supported_mate_singleton_component_novel_kmers": str(
            args.max_selected_near_gap_pair_supported_mate_singleton_component_novel_kmers
        ),
        "min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers": str(
            args.min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers
        ),
        "min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction": (
            format_float(
                args.min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction
            )
        ),
        "allow_selected_tight_gap_pair_supported_mate_singleton_bridge": str(
            args.allow_selected_tight_gap_pair_supported_mate_singleton_bridge
        ).lower(),
        "max_selected_tight_gap_pair_supported_mate_singleton_gap_bases": str(
            args.max_selected_tight_gap_pair_supported_mate_singleton_gap_bases
        ),
        "max_selected_tight_gap_pair_supported_mate_singleton_component_novel_kmers": str(
            args.max_selected_tight_gap_pair_supported_mate_singleton_component_novel_kmers
        ),
        "min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers": str(
            args.min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers
        ),
        "min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction": (
            format_float(
                args.min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction
            )
        ),
        "allow_selected_paired_mate_chain_bridge": str(
            args.allow_selected_paired_mate_chain_bridge
        ).lower(),
        "min_selected_paired_mate_chain_total_source_candidate_count": str(
            args.min_selected_paired_mate_chain_total_source_candidate_count
        ),
        "min_selected_paired_mate_chain_max_overlap_bases": str(
            args.min_selected_paired_mate_chain_max_overlap_bases
        ),
        "max_selected_paired_mate_chain_gap_bases": str(
            args.max_selected_paired_mate_chain_gap_bases
        ),
        "max_selected_paired_mate_chain_path_edge_count": str(
            args.max_selected_paired_mate_chain_path_edge_count
        ),
        "max_selected_paired_mate_chain_single_source_pair_supported_kmers": str(
            args.max_selected_paired_mate_chain_single_source_pair_supported_kmers
        ),
        "min_selected_paired_mate_chain_component_novel_pair_supported_kmers": str(
            args.min_selected_paired_mate_chain_component_novel_pair_supported_kmers
        ),
        "min_selected_paired_mate_chain_component_novel_pair_supported_fraction": (
            format_float(
                args.min_selected_paired_mate_chain_component_novel_pair_supported_fraction
            )
        ),
        "require_selected_paired_mate_chain_bridge": str(
            getattr(args, "require_selected_paired_mate_chain_bridge", False)
        ).lower(),
        "allow_selected_zero_novel_mate_chain_order_bridge": str(
            args.allow_selected_zero_novel_mate_chain_order_bridge
        ).lower(),
        "max_selected_zero_novel_mate_chain_order_gap_bases": str(
            args.max_selected_zero_novel_mate_chain_order_gap_bases
        ),
        "min_selected_zero_novel_mate_chain_order_overlap_bases": str(
            args.min_selected_zero_novel_mate_chain_order_overlap_bases
        ),
        "min_selected_zero_novel_mate_chain_order_chained_source_candidate_count": str(
            args.min_selected_zero_novel_mate_chain_order_chained_source_candidate_count
        ),
        "min_selected_zero_novel_mate_chain_order_chained_overlap_bases": str(
            args.min_selected_zero_novel_mate_chain_order_chained_overlap_bases
        ),
        "allow_selected_zero_novel_contained_mate_subpath_bridge": str(
            args.allow_selected_zero_novel_contained_mate_subpath_bridge
        ).lower(),
        "require_selected_zero_novel_mate_chain_order_bridge": str(
            getattr(
                args,
                "require_selected_zero_novel_mate_chain_order_bridge",
                False,
            )
        ).lower(),
        "min_selected_zero_novel_contained_mate_subpath_gap_bases": str(
            args.min_selected_zero_novel_contained_mate_subpath_gap_bases
        ),
        "max_selected_zero_novel_contained_mate_subpath_gap_bases": str(
            args.max_selected_zero_novel_contained_mate_subpath_gap_bases
        ),
        "min_selected_zero_novel_contained_mate_subpath_bases": str(
            args.min_selected_zero_novel_contained_mate_subpath_bases
        ),
        "min_selected_zero_novel_contained_mate_subpath_path_edge_count": str(
            args.min_selected_zero_novel_contained_mate_subpath_path_edge_count
        ),
        "min_selected_zero_novel_contained_mate_subpath_containing_record_count": str(
            args.min_selected_zero_novel_contained_mate_subpath_containing_record_count
        ),
        "reject_selected_zero_novel_contained_stitch_subpaths": str(
            args.reject_selected_zero_novel_contained_stitch_subpaths
        ).lower(),
        "allow_selected_high_sourcepair_paired_mate_chain_bridge": str(
            args.allow_selected_high_sourcepair_paired_mate_chain_bridge
        ).lower(),
        "min_selected_high_sourcepair_paired_mate_chain_total_source_candidate_count": str(
            args.min_selected_high_sourcepair_paired_mate_chain_total_source_candidate_count
        ),
        "min_selected_high_sourcepair_paired_mate_chain_min_overlap_bases": str(
            args.min_selected_high_sourcepair_paired_mate_chain_min_overlap_bases
        ),
        "max_selected_high_sourcepair_paired_mate_chain_component_novel_kmers": str(
            args.max_selected_high_sourcepair_paired_mate_chain_component_novel_kmers
        ),
        "min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_kmers": str(
            args.min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_kmers
        ),
        "min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_fraction": (
            format_float(
                args.min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_fraction
            )
        ),
        "min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_kmers": str(
            args.min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_kmers
        ),
        "min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_fraction": (
            format_float(
                args.min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_fraction
            )
        ),
        "allow_selected_seed_pair_mate_singleton_bridge": str(
            args.allow_selected_seed_pair_mate_singleton_bridge
        ).lower(),
        "min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers": str(
            args.min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers
        ),
        "min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction": (
            format_float(
                args.min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction
            )
        ),
        "allow_selected_low_novel_seed_pair_mate_singleton_bridge": str(
            args.allow_selected_low_novel_seed_pair_mate_singleton_bridge
        ).lower(),
        "max_selected_low_novel_seed_pair_mate_singleton_component_novel_kmers": str(
            args.max_selected_low_novel_seed_pair_mate_singleton_component_novel_kmers
        ),
        "min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_kmers": str(
            args.min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_kmers
        ),
        "min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_fraction": (
            format_float(
                args.min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_fraction
            )
        ),
        "min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers": str(
            args.min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers
        ),
        "min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction": (
            format_float(
                args.min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction
            )
        ),
        "max_selected_component_novel_kmers": (
            ""
            if args.max_selected_component_novel_kmers is None
            else str(args.max_selected_component_novel_kmers)
        ),
        "swissprot_candidate_records": ";".join(args.swissprot_candidate_records),
        "swissprot_protein_classes": ";".join(
            args.swissprot_protein_class or ["strong_unique"]
        ),
        "swissprot_min_top_query_cover_fraction": format_float(
            args.swissprot_min_top_query_cover_fraction
        ),
        "protein_fallback_min_source_target_seed_pair_support": str(
            args.protein_fallback_min_source_target_seed_pair_support
        ),
        "protein_fallback_min_terminal_exact_boundary_pair_support": str(
            args.protein_fallback_min_terminal_exact_boundary_pair_support
        ),
        "protein_fallback_max_terminal_gap_bases": str(
            args.protein_fallback_max_terminal_gap_bases
        ),
        "terminal_pair_windows": str(args.terminal_pair_windows),
        "component_fasta": str(args.component_fasta),
        "mate_chains": str(args.mate_chains),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "out": str(args.out),
        "selected_out": str(args.selected_out or ""),
        "fasta_out": str(args.fasta_out or ""),
        "drop_list_out": str(args.drop_list_out or ""),
        "replay_out": str(args.replay_out or ""),
    }


def terminal_selection_base_allowed(row: dict[str, str], args: argparse.Namespace) -> bool:
    return (
        not args.require_selected_terminal_bridge
        or terminal_bridge_row(row)
        or low_novel_chained_mate_bridge_selection_allowed(row, args)
        or paired_mate_chain_bridge_selection_allowed(row, args)
        or high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args)
        or seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or low_novel_seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or near_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    )


def terminal_source_selection_allowed(row: dict[str, str], args: argparse.Namespace) -> bool:
    return (
        not args.require_selected_terminal_source
        or row.get("source_kind", "") == "terminal"
        or retained_terminal_target_zero_novel_bridge_selection_allowed(row, args)
        or terminal_target_pair_supported_mate_bridge_selection_allowed(row, args)
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or low_novel_chained_mate_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args)
        or long_terminal_mate_extension_bridge_selection_allowed(row, args)
        or paired_mate_chain_bridge_selection_allowed(row, args)
        or high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args)
        or seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or low_novel_seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or near_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    )


def source_anchored_zero_extension_stitch_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(args, "allow_selected_source_anchored_zero_extension_stitch", False):
        return False
    if row.get("source_kind", "") != "terminal" or row.get("target_kind", "") != "mate":
        return False
    if not terminal_selection_base_allowed(row, args):
        return False
    if not terminal_source_selection_allowed(row, args):
        return False
    if not source_exact_boundary_pair_support_selection_allowed(row, args):
        return False
    if not target_mate_source_candidate_count_selection_allowed(row, args):
        return False
    if not target_mate_min_overlap_selection_allowed(row, args):
        return False
    if selected_terminal_extension_bases_for_selection(row, args, read_trim_counts) != 0:
        return False
    if parse_int(row.get("selected_component_novel_kmers", "0")) <= 0:
        return False
    return (
        component_novel_pair_support_selection_allowed(row, args)
        and component_novel_source_pair_support_selection_allowed(row, args)
    )


def source_anchored_contained_terminal_extension_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(args, "allow_selected_contained_terminal_boundary_extension", False):
        return False
    if not terminal_bridge_row(row):
        return False
    if not terminal_selection_base_allowed(row, args):
        return False
    if not terminal_source_selection_allowed(row, args):
        return False
    if not source_exact_boundary_pair_support_selection_allowed(row, args):
        return False
    if not target_mate_source_candidate_count_selection_allowed(row, args):
        return False
    if not target_mate_min_overlap_selection_allowed(row, args):
        return False
    if selected_terminal_extension_bases_for_selection(row, args, read_trim_counts) <= 0:
        return False
    if parse_int(row.get("selected_component_novel_kmers", "0")) <= 0:
        return False
    return (
        component_novel_pair_support_selection_allowed(row, args)
        and component_novel_source_pair_support_selection_allowed(row, args)
    )


def low_novel_seed_pair_terminal_extension_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(args, "allow_selected_low_novel_seed_pair_terminal_extension", False):
        return False
    if row.get("source_kind", "") != "terminal" or row.get("target_kind", "") != "mate":
        return False
    if row.get("target_mate_status", "") != "unchained":
        return False
    if parse_int(row.get("target_mate_source_candidate_count", "0")) != 1:
        return False
    if not terminal_selection_base_allowed(row, args):
        return False
    if not terminal_source_selection_allowed(row, args):
        return False
    if not source_exact_boundary_pair_support_selection_allowed(row, args):
        return False
    if not target_mate_source_candidate_count_selection_allowed(row, args):
        return False
    min_seed_pair_support = getattr(
        args,
        "min_selected_source_target_seed_pair_support",
        None,
    )
    if (
        min_seed_pair_support is not None
        and parse_int(row.get("source_target_seed_pair_support", "0"))
        < min_seed_pair_support
    ):
        return False
    extension_bases = selected_terminal_extension_bases_for_selection(
        row,
        args,
        read_trim_counts,
    )
    if extension_bases <= 0:
        return False
    min_extension_bases = getattr(args, "min_selected_terminal_extension_bases", None)
    if min_extension_bases is not None and extension_bases < min_extension_bases:
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) > 0:
        return False
    if (
        parse_int(row.get("selected_terminal_extension_read_unsupported_kmers", "0"))
        > 0
    ):
        return False
    max_novel = getattr(
        args,
        "max_selected_low_novel_seed_pair_component_novel_kmers",
        1,
    )
    return parse_int(row.get("selected_component_novel_kmers", "0")) <= max_novel


def retained_terminal_target_zero_novel_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(args, "allow_selected_retained_terminal_target_zero_novel_bridge", False):
        return False
    if getattr(args, "drop_selected_contained_terminal_records", False):
        return False
    if row.get("source_kind", "") != "mate" or row.get("target_kind", "") != "terminal":
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) <= 0:
        return False
    if parse_int(row.get("selected_terminal_extension_bases", "0")) != 0:
        return False
    if parse_int(row.get("selected_component_novel_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0")) != 0:
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if (
        parse_int(row.get("target_terminal_gap_bases", "0"))
        > args.max_selected_retained_terminal_target_gap_bases
    ):
        return False
    if (
        parse_int(row.get("target_terminal_exact_boundary_pair_support", "0"))
        < args.min_selected_retained_terminal_target_exact_boundary_pair_support
    ):
        return False
    min_seed_pair_support = getattr(
        args,
        "min_selected_source_target_seed_pair_support",
        None,
    )
    return (
        min_seed_pair_support is None
        or parse_int(row.get("source_target_seed_pair_support", "0"))
        >= min_seed_pair_support
    )


def terminal_target_pair_supported_mate_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(
        args,
        "allow_selected_terminal_target_pair_supported_mate_bridge",
        False,
    ):
        return False
    if getattr(args, "drop_terminal_records", False):
        return False
    if getattr(args, "drop_selected_contained_terminal_records", False):
        return False
    if row.get("source_kind", "") != "mate" or row.get("target_kind", "") != "terminal":
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 1:
        return False
    if parse_int(row.get("selected_terminal_extension_bases", "0")) != 0:
        return False
    if (
        parse_int(row.get("gap_equivalent_bases", "0"))
        > args.max_selected_terminal_target_pair_supported_mate_bridge_gap_bases
    ):
        return False
    if (
        parse_int(row.get("target_terminal_exact_boundary_pair_support", "0"))
        < args.min_selected_terminal_target_pair_supported_mate_bridge_target_exact_boundary_pair_support
    ):
        return False
    if row.get("source_mate_status", "") == "unchained":
        if parse_int(row.get("source_mate_source_candidate_count", "0")) != 1:
            return False
    elif row.get("source_mate_status", "") == "chained":
        if (
            parse_int(row.get("source_mate_min_overlap_bases", "0"))
            < args.min_selected_terminal_target_pair_supported_mate_bridge_chained_source_overlap_bases
        ):
            return False
    else:
        return False
    novel_kmers = parse_int(row.get("selected_component_novel_kmers", "0"))
    if novel_kmers <= 0:
        return False
    if (
        novel_kmers
        > args.max_selected_terminal_target_pair_supported_mate_bridge_component_novel_kmers
    ):
        return False
    if (
        parse_int(row.get("selected_component_novel_pair_supported_kmers", "0"))
        < args.min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_kmers
    ):
        return False
    if (
        parse_float(row.get("selected_component_novel_pair_supported_fraction", "0"))
        < args.min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_fraction
    ):
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0")) != 0:
        return False
    return parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0")) == 0


def mate_terminal_zero_novel_extension_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(
        args,
        "allow_selected_mate_terminal_zero_novel_extension_bridge",
        False,
    ) and not getattr(
        args,
        "allow_selected_singleton_mate_terminal_zero_novel_extension_bridge",
        False,
    ):
        return False
    if not mate_terminal_zero_novel_extension_bridge_base_allowed(
        row,
        args,
        read_trim_counts,
    ):
        return False
    if singleton_mate_terminal_zero_novel_extension_bridge_selection_allowed(
        row,
        args,
        read_trim_counts,
    ):
        return True
    if not getattr(
        args,
        "allow_selected_mate_terminal_zero_novel_extension_bridge",
        False,
    ):
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0")) != 0:
        return False
    if parse_int(row.get("selected_terminal_extension_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_float(row.get("selected_terminal_extension_read_support_fraction", "0")) < 1:
        return False
    if (
        parse_int(row.get("source_target_seed_pair_support", "0"))
        < args.min_selected_mate_terminal_zero_novel_extension_seed_pair_support
    ):
        return False
    if (
        parse_int(row.get("target_terminal_exact_boundary_pair_support", "0"))
        < args.min_selected_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support
    ):
        return False
    if row.get("source_mate_status", "") != "chained":
        return False
    if (
        parse_int(row.get("source_mate_source_candidate_count", "0"))
        < args.min_selected_mate_terminal_zero_novel_extension_chained_source_candidate_count
    ):
        return False
    return (
        parse_int(row.get("source_mate_min_overlap_bases", "0"))
        >= args.min_selected_mate_terminal_zero_novel_extension_chained_overlap_bases
    )


def mate_terminal_zero_novel_extension_bridge_base_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if row.get("source_kind", "") != "mate" or row.get("target_kind", "") != "terminal":
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 1:
        return False
    if parse_int(row.get("selected_component_novel_kmers", "0")) != 0:
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if (
        parse_int(row.get("gap_equivalent_bases", "0"))
        > args.max_selected_mate_terminal_zero_novel_extension_gap_bases
    ):
        return False
    if (
        selected_terminal_extension_bases_for_selection(row, args, read_trim_counts)
        < args.min_selected_mate_terminal_zero_novel_extension_bases
    ):
        return False
    return True


def singleton_mate_terminal_zero_novel_extension_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(
        args,
        "allow_selected_singleton_mate_terminal_zero_novel_extension_bridge",
        False,
    ):
        return False
    if not mate_terminal_zero_novel_extension_bridge_base_allowed(
        row,
        args,
        read_trim_counts,
    ):
        return False
    if row.get("target_orientation", "+") != "+":
        return False
    if row.get("source_mate_status", "") != "unchained":
        return False
    if parse_int(row.get("source_mate_source_candidate_count", "0")) != 1:
        return False
    if (
        parse_int(row.get("source_target_seed_pair_support", "0"))
        < args.min_selected_singleton_mate_terminal_zero_novel_extension_seed_pair_support
    ):
        return False
    if (
        parse_int(row.get("target_terminal_exact_boundary_pair_support", "0"))
        < args.min_selected_singleton_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support
    ):
        return False
    if (
        parse_float(row.get("selected_read_support_fraction", "0"))
        < args.min_selected_singleton_mate_terminal_zero_novel_extension_read_support_fraction
    ):
        return False
    if (
        parse_int(row.get("selected_read_unsupported_kmers", "0"))
        > args.max_selected_singleton_mate_terminal_zero_novel_extension_read_unsupported_kmers
    ):
        return False
    if (
        parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0"))
        > args.max_selected_singleton_mate_terminal_zero_novel_extension_read_internal_unsupported_base_spans
    ):
        return False
    if (
        parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0"))
        > args.max_selected_singleton_mate_terminal_zero_novel_extension_read_longest_unsupported_base_span_bases
    ):
        return False
    if (
        parse_float(row.get("selected_terminal_extension_read_support_fraction", "0"))
        < args.min_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_support_fraction
    ):
        return False
    return (
        parse_int(row.get("selected_terminal_extension_read_unsupported_kmers", "0"))
        <= args.max_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_unsupported_kmers
    )


def mate_terminal_pair_supported_extension_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(
        args,
        "allow_selected_mate_terminal_pair_supported_extension_bridge",
        False,
    ):
        return False
    if getattr(args, "drop_terminal_records", False):
        return False
    if getattr(args, "drop_selected_contained_terminal_records", False):
        return False
    if row.get("source_kind", "") != "mate" or row.get("target_kind", "") != "terminal":
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 1:
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if (
        parse_int(row.get("gap_equivalent_bases", "0"))
        > args.max_selected_mate_terminal_pair_supported_extension_gap_bases
    ):
        return False
    extension_bases = selected_terminal_extension_bases_for_selection(
        row,
        args,
        read_trim_counts,
    )
    if extension_bases < args.min_selected_mate_terminal_pair_supported_extension_bases:
        return False
    if (
        terminal_gap_closed_fraction_for_selection(row)
        < args.min_selected_mate_terminal_pair_supported_extension_gap_closed_fraction
    ):
        return False
    if (
        parse_int(row.get("source_target_seed_pair_support", "0"))
        < args.min_selected_mate_terminal_pair_supported_extension_seed_pair_support
    ):
        return False
    if (
        parse_int(row.get("target_terminal_exact_boundary_pair_support", "0"))
        < args.min_selected_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support
    ):
        return False
    if row.get("source_mate_status", "") == "unchained":
        if parse_int(row.get("source_mate_source_candidate_count", "0")) != 1:
            return False
    elif row.get("source_mate_status", "") == "chained":
        if (
            parse_int(row.get("source_mate_source_candidate_count", "0"))
            < args.min_selected_mate_terminal_pair_supported_extension_chained_source_candidate_count
        ):
            return False
        if (
            parse_int(row.get("source_mate_min_overlap_bases", "0"))
            < args.min_selected_mate_terminal_pair_supported_extension_chained_source_overlap_bases
        ):
            return False
    else:
        return False
    novel_kmers = parse_int(row.get("selected_component_novel_kmers", "0"))
    if novel_kmers <= 0:
        return False
    if (
        novel_kmers
        > args.max_selected_mate_terminal_pair_supported_extension_component_novel_kmers
    ):
        return False
    if (
        parse_int(row.get("selected_component_novel_pair_supported_kmers", "0"))
        < args.min_selected_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers
    ):
        return False
    if (
        parse_float(row.get("selected_component_novel_pair_supported_fraction", "0"))
        < args.min_selected_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction
    ):
        return False
    if (
        parse_float(row.get("selected_read_support_fraction", "0"))
        < args.min_selected_mate_terminal_pair_supported_extension_read_support_fraction
    ):
        return False
    if (
        parse_int(row.get("selected_read_unsupported_kmers", "0"))
        > args.max_selected_mate_terminal_pair_supported_extension_read_unsupported_kmers
    ):
        return False
    if (
        parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0"))
        > args.max_selected_mate_terminal_pair_supported_extension_read_internal_unsupported_base_spans
    ):
        return False
    if (
        parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0"))
        > args.max_selected_mate_terminal_pair_supported_extension_read_longest_unsupported_base_span_bases
    ):
        return False
    if (
        parse_float(row.get("selected_terminal_extension_read_support_fraction", "0"))
        < args.min_selected_mate_terminal_pair_supported_extension_terminal_read_support_fraction
    ):
        return False
    return (
        parse_int(row.get("selected_terminal_extension_read_unsupported_kmers", "0"))
        <= args.max_selected_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers
    )


def short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(
        args,
        "allow_selected_short_gap_mate_terminal_pair_supported_extension_bridge",
        False,
    ):
        return False
    if getattr(args, "drop_terminal_records", False):
        return False
    if getattr(args, "drop_selected_contained_terminal_records", False):
        return False
    if row.get("source_kind", "") != "mate" or row.get("target_kind", "") != "terminal":
        return False
    if row.get("target_orientation", "+") != "+":
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if row.get("source_mate_status", "") != "unchained":
        return False
    if parse_int(row.get("source_mate_source_candidate_count", "0")) != 1:
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 1:
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if (
        parse_int(row.get("gap_equivalent_bases", "0"))
        > args.max_selected_short_gap_mate_terminal_pair_supported_extension_gap_bases
    ):
        return False
    extension_bases = selected_terminal_extension_bases_for_selection(
        row,
        args,
        read_trim_counts,
    )
    if extension_bases < args.min_selected_short_gap_mate_terminal_pair_supported_extension_bases:
        return False
    if extension_bases > args.max_selected_short_gap_mate_terminal_pair_supported_extension_bases:
        return False
    if (
        terminal_gap_closed_fraction_for_selection(row)
        < args.min_selected_short_gap_mate_terminal_pair_supported_extension_gap_closed_fraction
    ):
        return False
    if (
        parse_int(row.get("target_terminal_exact_boundary_pair_support", "0"))
        < args.min_selected_short_gap_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support
    ):
        return False
    novel_kmers = parse_int(row.get("selected_component_novel_kmers", "0"))
    if novel_kmers <= 0:
        return False
    if (
        novel_kmers
        > args.max_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_kmers
    ):
        return False
    if (
        parse_int(row.get("selected_component_novel_pair_supported_kmers", "0"))
        < args.min_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers
    ):
        return False
    if (
        parse_float(row.get("selected_component_novel_pair_supported_fraction", "0"))
        < args.min_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction
    ):
        return False
    if (
        parse_float(row.get("selected_read_support_fraction", "0"))
        < args.min_selected_short_gap_mate_terminal_pair_supported_extension_read_support_fraction
    ):
        return False
    if (
        parse_int(row.get("selected_read_unsupported_kmers", "0"))
        > args.max_selected_short_gap_mate_terminal_pair_supported_extension_read_unsupported_kmers
    ):
        return False
    if (
        parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0"))
        > args.max_selected_short_gap_mate_terminal_pair_supported_extension_read_internal_unsupported_base_spans
    ):
        return False
    if (
        parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0"))
        > args.max_selected_short_gap_mate_terminal_pair_supported_extension_read_longest_unsupported_base_span_bases
    ):
        return False
    if (
        parse_float(row.get("selected_terminal_extension_read_support_fraction", "0"))
        < args.min_selected_short_gap_mate_terminal_pair_supported_extension_terminal_read_support_fraction
    ):
        return False
    return (
        parse_int(row.get("selected_terminal_extension_read_unsupported_kmers", "0"))
        <= args.max_selected_short_gap_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers
    )


def low_novel_chained_mate_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(args, "allow_selected_low_novel_chained_mate_bridge", False):
        return False
    if row.get("source_kind", "") != "mate" or row.get("target_kind", "") != "mate":
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 0:
        return False
    if parse_int(row.get("selected_terminal_extension_bases", "0")) != 0:
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0")) != 0:
        return False
    if (
        parse_int(row.get("gap_equivalent_bases", "0"))
        > args.max_selected_low_novel_chained_mate_bridge_gap_bases
    ):
        return False
    statuses = {row.get("source_mate_status", ""), row.get("target_mate_status", "")}
    if statuses != {"chained", "unchained"}:
        return False
    for side in ("source", "target"):
        status = row.get(f"{side}_mate_status", "")
        count = parse_int(row.get(f"{side}_mate_source_candidate_count", "0"))
        overlap = parse_int(row.get(f"{side}_mate_min_overlap_bases", "0"))
        if status == "chained":
            if (
                count
                < args.min_selected_low_novel_chained_mate_bridge_chained_source_candidate_count
            ):
                return False
            if overlap < args.min_selected_low_novel_chained_mate_bridge_chained_overlap_bases:
                return False
        elif count != 1:
            return False
    novel_kmers = parse_int(row.get("selected_component_novel_kmers", "0"))
    if novel_kmers <= 0:
        return False
    if novel_kmers > args.max_selected_low_novel_chained_mate_bridge_component_novel_kmers:
        return False
    if (
        parse_int(row.get("selected_component_novel_pair_supported_kmers", "0"))
        < args.min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_kmers
    ):
        return False
    if (
        parse_float(row.get("selected_component_novel_pair_supported_fraction", "0"))
        < args.min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_fraction
    ):
        return False
    if (
        parse_int(row.get("selected_component_novel_source_pair_supported_kmers", "0"))
        < args.min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_kmers
    ):
        return False
    return (
        parse_float(row.get("selected_component_novel_source_pair_supported_fraction", "0"))
        >= args.min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_fraction
    )


def zero_novel_terminal_mate_junction_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(
        args,
        "allow_selected_zero_novel_terminal_mate_junction_bridge",
        False,
    ):
        return False
    shape = {row.get("source_kind", ""), row.get("target_kind", "")}
    if shape != {"terminal", "mate"}:
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 1:
        return False
    if parse_int(row.get("selected_terminal_extension_bases", "0")) != 0:
        return False
    if parse_int(row.get("selected_component_novel_kmers", "0")) != 0:
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if parse_float(row.get("selected_read_support_fraction", "0")) < 1:
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0")) != 0:
        return False
    if parse_int(row.get("selected_terminal_extension_read_unsupported_kmers", "0")) != 0:
        return False
    gap_bases = parse_int(row.get("gap_equivalent_bases", "0"))
    if gap_bases > args.max_selected_zero_novel_terminal_mate_junction_gap_bases:
        return False
    if row.get("source_kind", "") == "terminal":
        if (
            gap_bases
            > args.max_selected_zero_novel_terminal_mate_junction_terminal_source_gap_bases
        ):
            return False
        if (
            parse_int(row.get("source_terminal_exact_boundary_pair_support", "0"))
            < args.min_selected_zero_novel_terminal_mate_junction_source_exact_boundary_pair_support
        ):
            return False
        if row.get("target_mate_status", "") != "unchained":
            return False
        return parse_int(row.get("target_mate_source_candidate_count", "0")) == 1
    if (
        parse_int(row.get("target_terminal_exact_boundary_pair_support", "0"))
        < args.min_selected_zero_novel_terminal_mate_junction_target_exact_boundary_pair_support
    ):
        return False
    if (
        parse_int(row.get("source_target_seed_pair_support", "0"))
        >= args.min_selected_zero_novel_terminal_mate_junction_source_target_seed_pair_support
    ):
        return row.get("source_mate_status", "") == "unchained" and (
            parse_int(row.get("source_mate_source_candidate_count", "0")) == 1
        )
    if row.get("source_mate_status", "") != "chained":
        return False
    if (
        parse_int(row.get("source_mate_source_candidate_count", "0"))
        < args.min_selected_zero_novel_terminal_mate_junction_chained_source_candidate_count
    ):
        return False
    return (
        parse_int(row.get("source_mate_min_overlap_bases", "0"))
        >= args.min_selected_zero_novel_terminal_mate_junction_chained_overlap_bases
    )


def long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(
        args,
        "allow_selected_long_pair_supported_terminal_mate_gap_bridge",
        False,
    ):
        return False
    if row.get("source_kind", "") != "terminal" or row.get("target_kind", "") != "mate":
        return False
    if row.get("source_orientation", "+") != "+":
        return False
    if row.get("target_orientation", "+") != "+":
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 1:
        return False
    if parse_int(row.get("selected_terminal_extension_bases", "0")) != 0:
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if (
        parse_int(row.get("gap_equivalent_bases", "0"))
        > getattr(args, "max_selected_long_pair_supported_terminal_mate_gap_bases", 600)
    ):
        return False
    if (
        parse_int(row.get("source_terminal_exact_boundary_pair_support", "0"))
        < getattr(
            args,
            "min_selected_long_pair_supported_terminal_mate_source_exact_boundary_pair_support",
            1,
        )
    ):
        return False
    if row.get("target_mate_status", "") != "chained":
        return False
    if (
        parse_int(row.get("target_mate_source_candidate_count", "0"))
        < getattr(
            args,
            "min_selected_long_pair_supported_terminal_mate_chained_target_candidate_count",
            3,
        )
    ):
        return False
    if (
        parse_int(row.get("target_mate_min_overlap_bases", "0"))
        < getattr(
            args,
            "min_selected_long_pair_supported_terminal_mate_chained_target_overlap_bases",
            30,
        )
    ):
        return False
    novel_kmers = parse_int(row.get("selected_component_novel_kmers", "0"))
    if (
        novel_kmers
        < getattr(
            args,
            "min_selected_long_pair_supported_terminal_mate_component_novel_kmers",
            200,
        )
    ):
        return False
    if (
        novel_kmers
        > getattr(
            args,
            "max_selected_long_pair_supported_terminal_mate_component_novel_kmers",
            260,
        )
    ):
        return False
    if (
        parse_int(row.get("selected_component_novel_pair_supported_kmers", "0"))
        < getattr(
            args,
            "min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_kmers",
            200,
        )
    ):
        return False
    if (
        parse_float(row.get("selected_component_novel_pair_supported_fraction", "0"))
        < getattr(
            args,
            "min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_fraction",
            0.95,
        )
    ):
        return False
    if (
        parse_float(row.get("selected_read_support_fraction", "0"))
        < getattr(
            args,
            "min_selected_long_pair_supported_terminal_mate_read_support_fraction",
            0.989,
        )
    ):
        return False
    if (
        parse_int(row.get("selected_read_unsupported_kmers", "0"))
        > getattr(
            args,
            "max_selected_long_pair_supported_terminal_mate_read_unsupported_kmers",
            9,
        )
    ):
        return False
    if (
        parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0"))
        > getattr(
            args,
            "max_selected_long_pair_supported_terminal_mate_read_internal_unsupported_base_spans",
            1,
        )
    ):
        return False
    if (
        parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0"))
        > getattr(
            args,
            "max_selected_long_pair_supported_terminal_mate_read_longest_unsupported_base_span_bases",
            35,
        )
    ):
        return False
    return parse_int(row.get("selected_terminal_extension_read_unsupported_kmers", "0")) == 0


def long_terminal_mate_extension_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(args, "allow_selected_long_terminal_mate_extension_bridge", False):
        return False
    if row.get("source_kind", "") != "terminal" or row.get("target_kind", "") != "mate":
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 1:
        return False
    extension_bases = selected_terminal_extension_bases_for_selection(
        row,
        args,
        read_trim_counts,
    )
    if extension_bases < getattr(
        args,
        "min_selected_long_terminal_mate_extension_bases",
        100,
    ):
        return False
    if terminal_gap_bases_for_selection(row) <= 0:
        return False
    if terminal_gap_closed_fraction_for_selection(row) < getattr(
        args,
        "min_selected_long_terminal_mate_extension_gap_closed_fraction",
        1.0,
    ):
        return False
    if parse_int(row.get("gap_equivalent_bases", "0")) > getattr(
        args,
        "max_selected_long_terminal_mate_extension_gap_bases",
        160,
    ):
        return False
    if (
        parse_int(row.get("source_terminal_exact_boundary_pair_support", "0"))
        < getattr(
            args,
            "min_selected_long_terminal_mate_extension_source_exact_boundary_pair_support",
            3,
        )
    ):
        return False
    if parse_int(row.get("source_target_seed_pair_support", "0")) < getattr(
        args,
        "min_selected_long_terminal_mate_extension_seed_pair_support",
        1,
    ):
        return False
    target_status = row.get("target_mate_status", "")
    target_count = parse_int(row.get("target_mate_source_candidate_count", "0"))
    target_overlap = parse_int(row.get("target_mate_min_overlap_bases", "0"))
    if target_status == "unchained":
        if target_count != 1:
            return False
    elif target_status == "chained":
        if target_count < getattr(
            args,
            "min_selected_long_terminal_mate_extension_chained_target_candidate_count",
            3,
        ):
            return False
        if target_overlap < getattr(
            args,
            "min_selected_long_terminal_mate_extension_chained_target_overlap_bases",
            50,
        ):
            return False
    else:
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if parse_float(row.get("selected_read_support_fraction", "0")) < 1:
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0")) != 0:
        return False
    if parse_float(row.get("selected_terminal_extension_read_support_fraction", "0")) < 1:
        return False
    if parse_int(row.get("selected_terminal_extension_read_unsupported_kmers", "0")) != 0:
        return False
    novel_kmers = parse_int(row.get("selected_component_novel_kmers", "0"))
    if novel_kmers > getattr(
        args,
        "max_selected_long_terminal_mate_extension_component_novel_kmers",
        30,
    ):
        return False
    if reverse_mate_zero_novel_long_extension_rejected(row, args):
        return False
    if novel_kmers <= 0:
        return True
    if parse_float(row.get("selected_component_novel_pair_supported_fraction", "0")) < getattr(
        args,
        "min_selected_long_terminal_mate_extension_component_novel_pair_supported_fraction",
        1.0,
    ):
        return False
    if parse_float(
        row.get("selected_component_novel_source_pair_supported_fraction", "0")
    ) < getattr(
        args,
        "min_selected_long_terminal_mate_extension_component_novel_source_pair_supported_fraction",
        1.0,
    ):
        return False
    if parse_float(
        row.get("selected_component_novel_target_pair_supported_fraction", "0")
    ) < getattr(
        args,
        "min_selected_long_terminal_mate_extension_component_novel_target_pair_supported_fraction",
        0.0,
    ):
        return False
    return parse_float(
        row.get("selected_component_novel_dual_seed_pair_supported_fraction", "0")
    ) >= getattr(
        args,
        "min_selected_long_terminal_mate_extension_component_novel_dual_seed_pair_supported_fraction",
        0.0,
    )


def reverse_mate_zero_novel_long_extension_rejected(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        getattr(args, "reject_selected_reverse_mate_zero_novel_long_extension", True)
        and row.get("source_kind", "") == "terminal"
        and row.get("target_kind", "") == "mate"
        and row.get("target_orientation", "+") == "-"
        and parse_int(row.get("selected_component_novel_kmers", "0")) == 0
        and row.get("selected_component_contained", "false") != "true"
    )


def reverse_mate_zero_novel_terminal_bridge_rejected(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        getattr(args, "reject_selected_reverse_mate_zero_novel_terminal_bridge", False)
        and row.get("source_kind", "") == "terminal"
        and row.get("target_kind", "") == "mate"
        and row.get("target_orientation", "+") == "-"
        and parse_int(row.get("selected_component_novel_kmers", "0")) == 0
        and row.get("selected_component_contained", "false") != "true"
        and not anchored_reverse_mate_zero_novel_terminal_extension_selection_allowed(
            row,
            args,
        )
    )


def anchored_reverse_mate_zero_novel_terminal_extension_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(
        args,
        "allow_selected_anchored_reverse_mate_zero_novel_terminal_extension",
        False,
    ):
        return False
    if row.get("source_kind", "") != "terminal" or row.get("target_kind", "") != "mate":
        return False
    if row.get("target_orientation", "+") != "-":
        return False
    if parse_int(row.get("selected_component_novel_kmers", "0")) != 0:
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if (
        selected_terminal_extension_bases_for_selection(row, args, read_trim_counts)
        < args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_bases
    ):
        return False
    if (
        parse_int(row.get("gap_equivalent_bases", "0"))
        > args.max_selected_anchored_reverse_mate_zero_novel_terminal_extension_gap_bases
    ):
        return False
    if (
        parse_int(row.get("source_terminal_exact_boundary_pair_support", "0"))
        < args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_source_exact_boundary_pair_support
    ):
        return False
    if (
        parse_int(row.get("source_target_seed_pair_support", "0"))
        < args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_seed_pair_support
    ):
        return False
    if row.get("target_mate_status", "") != "chained":
        return False
    if (
        parse_int(row.get("target_mate_source_candidate_count", "0"))
        < args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_candidate_count
    ):
        return False
    if (
        parse_int(row.get("target_mate_min_overlap_bases", "0"))
        < args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_overlap_bases
    ):
        return False
    if (
        parse_float(row.get("selected_read_support_fraction", "0"))
        < args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_read_support_fraction
    ):
        return False
    if (
        parse_int(row.get("selected_read_unsupported_kmers", "0"))
        > args.max_selected_anchored_reverse_mate_zero_novel_terminal_extension_read_unsupported_kmers
    ):
        return False
    if (
        parse_float(row.get("selected_terminal_extension_read_support_fraction", "0"))
        < args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_terminal_read_support_fraction
    ):
        return False
    return (
        parse_int(row.get("selected_terminal_extension_read_unsupported_kmers", "0"))
        <= args.max_selected_anchored_reverse_mate_zero_novel_terminal_extension_terminal_read_unsupported_kmers
    )


def terminal_source_reverse_mate_unpaired_novel_bridge_rejected(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        getattr(
            args,
            "reject_selected_terminal_source_reverse_mate_unpaired_novel_bridge",
            False,
        )
        and row.get("source_kind", "") == "terminal"
        and row.get("target_kind", "") == "mate"
        and row.get("target_orientation", "+") == "-"
        and parse_int(row.get("selected_component_novel_kmers", "0")) > 0
        and parse_int(row.get("selected_component_novel_pair_supported_kmers", "0")) <= 0
    )


def paired_mate_chain_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(args, "allow_selected_paired_mate_chain_bridge", False):
        return False
    if row.get("source_kind", "") != "mate" or row.get("target_kind", "") != "mate":
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 0:
        return False
    if parse_int(row.get("selected_terminal_extension_bases", "0")) != 0:
        return False
    if parse_int(row.get("selected_component_novel_kmers", "0")) <= 0:
        return False
    max_gap = getattr(args, "max_selected_paired_mate_chain_gap_bases", -1)
    if (
        max_gap >= 0
        and parse_int(row.get("gap_equivalent_bases", "0"))
        > max_gap
    ):
        return False
    max_path_edge_count = getattr(
        args,
        "max_selected_paired_mate_chain_path_edge_count",
        -1,
    )
    if (
        max_path_edge_count >= 0
        and parse_int(row.get("path_min_edge_count", "0")) > max_path_edge_count
    ):
        return False
    max_single_source_pair_supported = getattr(
        args,
        "max_selected_paired_mate_chain_single_source_pair_supported_kmers",
        -1,
    )
    if (
        max_single_source_pair_supported >= 0
        and parse_int(
            row.get("selected_component_novel_single_source_pair_supported_kmers", "0")
        )
        > max_single_source_pair_supported
    ):
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0")) != 0:
        return False
    source_count = parse_int(row.get("source_mate_source_candidate_count", "0"))
    target_count = parse_int(row.get("target_mate_source_candidate_count", "0"))
    if (
        source_count + target_count
        < args.min_selected_paired_mate_chain_total_source_candidate_count
    ):
        return False
    max_overlap = max(
        parse_int(row.get("source_mate_min_overlap_bases", "0")),
        parse_int(row.get("target_mate_min_overlap_bases", "0")),
    )
    if max_overlap < args.min_selected_paired_mate_chain_max_overlap_bases:
        return False
    if (
        parse_int(row.get("selected_component_novel_pair_supported_kmers", "0"))
        < getattr(
            args,
            "min_selected_paired_mate_chain_component_novel_pair_supported_kmers",
            0,
        )
    ):
        return False
    return (
        parse_float(row.get("selected_component_novel_pair_supported_fraction", "0"))
        >= getattr(
            args,
            "min_selected_paired_mate_chain_component_novel_pair_supported_fraction",
            0.0,
        )
    )


def zero_novel_mate_chain_order_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(args, "allow_selected_zero_novel_mate_chain_order_bridge", False):
        return False
    if row.get("source_kind", "") != "mate" or row.get("target_kind", "") != "mate":
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 0:
        return False
    if parse_int(row.get("selected_terminal_extension_bases", "0")) != 0:
        return False
    if parse_int(row.get("selected_component_novel_kmers", "0")) != 0:
        return False
    if row.get("selected_component_contained", "false") != "true":
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0")) != 0:
        return False
    if (
        parse_int(row.get("gap_equivalent_bases", "0"))
        > args.max_selected_zero_novel_mate_chain_order_gap_bases
    ):
        return False
    if (
        parse_int(row.get("overlap_equivalent_bases", "0"))
        < args.min_selected_zero_novel_mate_chain_order_overlap_bases
    ):
        return False
    statuses = {row.get("source_mate_status", ""), row.get("target_mate_status", "")}
    if statuses != {"chained", "unchained"}:
        return False
    for side in ("source", "target"):
        status = row.get(f"{side}_mate_status", "")
        count = parse_int(row.get(f"{side}_mate_source_candidate_count", "0"))
        overlap = parse_int(row.get(f"{side}_mate_min_overlap_bases", "0"))
        if status == "chained":
            if count < args.min_selected_zero_novel_mate_chain_order_chained_source_candidate_count:
                return False
            if overlap < args.min_selected_zero_novel_mate_chain_order_chained_overlap_bases:
                return False
        elif count != 1:
            return False
    return True


def zero_novel_contained_mate_subpath_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not zero_novel_contained_mate_subpath_base_selection_allowed(
        row,
        args,
        read_trim_counts,
    ):
        return False
    if zero_novel_contained_mate_subpath_stitch_subpath_filtered(
        row,
        args,
        read_trim_counts,
    ):
        return False
    return True


def zero_novel_contained_mate_subpath_base_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(args, "allow_selected_zero_novel_contained_mate_subpath_bridge", False):
        return False
    if row.get("source_kind", "") != "mate" or row.get("target_kind", "") != "mate":
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 0:
        return False
    if parse_int(row.get("selected_terminal_extension_bases", "0")) != 0:
        return False
    if parse_int(row.get("selected_component_novel_kmers", "0")) != 0:
        return False
    if row.get("selected_component_contained", "false") != "true":
        return False
    if (
        parse_int(row.get("selected_component_containing_record_count", "0"))
        < args.min_selected_zero_novel_contained_mate_subpath_containing_record_count
    ):
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0")) != 0:
        return False
    gap = parse_int(row.get("gap_equivalent_bases", "0"))
    if gap < args.min_selected_zero_novel_contained_mate_subpath_gap_bases:
        return False
    if gap > args.max_selected_zero_novel_contained_mate_subpath_gap_bases:
        return False
    if (
        parse_int(row.get("path_min_edge_count", "0"))
        < args.min_selected_zero_novel_contained_mate_subpath_path_edge_count
    ):
        return False
    if (
        len(trimmed_bridge_sequence(row, args, read_trim_counts))
        < args.min_selected_zero_novel_contained_mate_subpath_bases
    ):
        return False
    for side in ("source", "target"):
        if row.get(f"{side}_mate_status", "") not in {"chained", "unchained"}:
            return False
        if parse_int(row.get(f"{side}_mate_source_candidate_count", "0")) < 1:
            return False
    return True


def zero_novel_contained_mate_subpath_stitch_subpath_filtered(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(args, "reject_selected_zero_novel_contained_stitch_subpaths", False):
        return False
    if not zero_novel_contained_mate_subpath_base_selection_allowed(
        row,
        args,
        read_trim_counts,
    ):
        return False
    return any(
        record.startswith("partial_terminal_bridge_stitch_")
        for record, _orientation, _offset in parse_containing_records(
            row.get("selected_component_containing_records", "")
        )
    )


def high_sourcepair_paired_mate_chain_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(args, "allow_selected_high_sourcepair_paired_mate_chain_bridge", False):
        return False
    if row.get("source_kind", "") != "mate" or row.get("target_kind", "") != "mate":
        return False
    if row.get("source_mate_status", "") != "chained":
        return False
    if row.get("target_mate_status", "") != "chained":
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 0:
        return False
    if parse_int(row.get("selected_terminal_extension_bases", "0")) != 0:
        return False
    novel_kmers = parse_int(row.get("selected_component_novel_kmers", "0"))
    if novel_kmers <= 0:
        return False
    if (
        novel_kmers
        > args.max_selected_high_sourcepair_paired_mate_chain_component_novel_kmers
    ):
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0")) != 0:
        return False
    source_count = parse_int(row.get("source_mate_source_candidate_count", "0"))
    target_count = parse_int(row.get("target_mate_source_candidate_count", "0"))
    if (
        source_count + target_count
        < args.min_selected_high_sourcepair_paired_mate_chain_total_source_candidate_count
    ):
        return False
    min_overlap = min(
        parse_int(row.get("source_mate_min_overlap_bases", "0")),
        parse_int(row.get("target_mate_min_overlap_bases", "0")),
    )
    if min_overlap < args.min_selected_high_sourcepair_paired_mate_chain_min_overlap_bases:
        return False
    if (
        parse_int(row.get("selected_component_novel_pair_supported_kmers", "0"))
        < args.min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_kmers
    ):
        return False
    if (
        parse_float(row.get("selected_component_novel_pair_supported_fraction", "0"))
        < args.min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_fraction
    ):
        return False
    if (
        parse_int(
            row.get("selected_component_novel_single_source_pair_supported_kmers", "0")
        )
        < args.min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_kmers
    ):
        return False
    return (
        parse_float(
            row.get(
                "selected_component_novel_single_source_pair_supported_fraction",
                "0",
            )
        )
        >= args.min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_fraction
    )


def seed_pair_mate_singleton_bridge_shape_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if row.get("source_kind", "") != "mate" or row.get("target_kind", "") != "mate":
        return False
    if row.get("source_mate_status", "") != "unchained":
        return False
    if row.get("target_mate_status", "") != "unchained":
        return False
    if parse_int(row.get("source_mate_source_candidate_count", "0")) != 1:
        return False
    if parse_int(row.get("target_mate_source_candidate_count", "0")) != 1:
        return False
    min_seed_pair_support = getattr(
        args,
        "min_selected_source_target_seed_pair_support",
        None,
    )
    if (
        min_seed_pair_support is not None
        and parse_int(row.get("source_target_seed_pair_support", "0"))
        < min_seed_pair_support
    ):
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 0:
        return False
    if parse_int(row.get("selected_terminal_extension_bases", "0")) != 0:
        return False
    if parse_int(row.get("selected_component_novel_kmers", "0")) <= 0:
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0")) != 0:
        return False
    return True


def seed_pair_mate_singleton_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(args, "allow_selected_seed_pair_mate_singleton_bridge", False):
        return False
    if not seed_pair_mate_singleton_bridge_shape_allowed(row, args, read_trim_counts):
        return False
    min_pair_kmers = getattr(
        args,
        "min_selected_component_novel_pair_supported_kmers",
        None,
    )
    if (
        min_pair_kmers is not None
        and parse_int(row.get("selected_component_novel_pair_supported_kmers", "0"))
        < min_pair_kmers
    ):
        return False
    min_pair_fraction = getattr(
        args,
        "min_selected_component_novel_pair_supported_fraction",
        None,
    )
    if (
        min_pair_fraction is not None
        and parse_float(row.get("selected_component_novel_pair_supported_fraction", "0"))
        < min_pair_fraction
    ):
        return False
    return (
        parse_int(row.get("selected_component_novel_source_pair_supported_kmers", "0"))
        >= args.min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers
        and parse_float(
            row.get("selected_component_novel_source_pair_supported_fraction", "0")
        )
        >= args.min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction
    )


def low_novel_seed_pair_mate_singleton_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(
        args,
        "allow_selected_low_novel_seed_pair_mate_singleton_bridge",
        False,
    ):
        return False
    if not seed_pair_mate_singleton_bridge_shape_allowed(row, args, read_trim_counts):
        return False
    novel_kmers = parse_int(row.get("selected_component_novel_kmers", "0"))
    max_novel = getattr(
        args,
        "max_selected_low_novel_seed_pair_mate_singleton_component_novel_kmers",
        15,
    )
    if max_novel is not None and novel_kmers > max_novel:
        return False
    min_pair_kmers = getattr(
        args,
        "min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_kmers",
        10,
    )
    if (
        min_pair_kmers is not None
        and parse_int(row.get("selected_component_novel_pair_supported_kmers", "0"))
        < min_pair_kmers
    ):
        return False
    min_pair_fraction = getattr(
        args,
        "min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_fraction",
        1.0,
    )
    if (
        min_pair_fraction is not None
        and parse_float(row.get("selected_component_novel_pair_supported_fraction", "0"))
        < min_pair_fraction
    ):
        return False
    min_source_pair_kmers = getattr(
        args,
        "min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers",
        10,
    )
    if (
        min_source_pair_kmers is not None
        and parse_int(
            row.get("selected_component_novel_source_pair_supported_kmers", "0")
        )
        < min_source_pair_kmers
    ):
        return False
    min_source_pair_fraction = getattr(
        args,
        "min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction",
        1.0,
    )
    return (
        min_source_pair_fraction is None
        or parse_float(
            row.get("selected_component_novel_source_pair_supported_fraction", "0")
        )
        >= min_source_pair_fraction
    )


def pair_supported_mate_singleton_bridge_shape_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if row.get("source_kind", "") != "mate" or row.get("target_kind", "") != "mate":
        return False
    if row.get("source_mate_status", "") != "unchained":
        return False
    if row.get("target_mate_status", "") != "unchained":
        return False
    if parse_int(row.get("source_mate_source_candidate_count", "0")) != 1:
        return False
    if parse_int(row.get("target_mate_source_candidate_count", "0")) != 1:
        return False
    if row.get("source_component_record", "") == row.get("target_component_record", ""):
        return False
    if parse_int(row.get("terminal_record_occurrences", "0")) != 0:
        return False
    if parse_int(row.get("selected_terminal_extension_bases", "0")) != 0:
        return False
    if row.get("selected_component_contained", "false") == "true":
        return False
    if parse_int(row.get("selected_read_unsupported_kmers", "0")) != 0:
        return False
    if parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0")) != 0:
        return False
    return parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0")) == 0


def near_gap_pair_supported_mate_singleton_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(
        args,
        "allow_selected_near_gap_pair_supported_mate_singleton_bridge",
        False,
    ):
        return False
    if not pair_supported_mate_singleton_bridge_shape_allowed(
        row,
        args,
        read_trim_counts,
    ):
        return False
    if (
        parse_int(row.get("gap_equivalent_bases", "0"))
        > args.max_selected_near_gap_pair_supported_mate_singleton_gap_bases
    ):
        return False
    novel_kmers = parse_int(row.get("selected_component_novel_kmers", "0"))
    if novel_kmers <= 0:
        return False
    if (
        novel_kmers
        > args.max_selected_near_gap_pair_supported_mate_singleton_component_novel_kmers
    ):
        return False
    if (
        parse_int(row.get("selected_component_novel_pair_supported_kmers", "0"))
        < args.min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers
    ):
        return False
    if (
        parse_float(row.get("selected_component_novel_pair_supported_fraction", "0"))
        < args.min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction
    ):
        return False
    return True


def tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(
        args,
        "allow_selected_tight_gap_pair_supported_mate_singleton_bridge",
        False,
    ):
        return False
    if not pair_supported_mate_singleton_bridge_shape_allowed(
        row,
        args,
        read_trim_counts,
    ):
        return False
    if (
        parse_int(row.get("gap_equivalent_bases", "0"))
        > args.max_selected_tight_gap_pair_supported_mate_singleton_gap_bases
    ):
        return False
    novel_kmers = parse_int(row.get("selected_component_novel_kmers", "0"))
    if novel_kmers <= 0:
        return False
    if (
        novel_kmers
        > args.max_selected_tight_gap_pair_supported_mate_singleton_component_novel_kmers
    ):
        return False
    if (
        parse_int(row.get("selected_component_novel_pair_supported_kmers", "0"))
        < args.min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers
    ):
        return False
    return (
        parse_float(row.get("selected_component_novel_pair_supported_fraction", "0"))
        >= args.min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction
    )


def source_exact_boundary_pair_support_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    min_support = getattr(args, "min_selected_source_exact_boundary_pair_support", None)
    return (
        min_support is None
        or parse_int(row.get("source_terminal_exact_boundary_pair_support", "0"))
        >= min_support
        or retained_terminal_target_zero_novel_bridge_selection_allowed(row, args)
        or terminal_target_pair_supported_mate_bridge_selection_allowed(row, args)
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or low_novel_chained_mate_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args)
        or long_terminal_mate_extension_bridge_selection_allowed(row, args)
        or paired_mate_chain_bridge_selection_allowed(row, args)
        or high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args)
        or seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or low_novel_seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or near_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    )


def target_mate_source_candidate_count_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    min_count = getattr(args, "min_selected_target_mate_source_candidate_count", None)
    return (
        min_count is None
        or parse_int(row.get("target_mate_source_candidate_count", "0")) >= min_count
        or retained_terminal_target_zero_novel_bridge_selection_allowed(row, args)
        or terminal_target_pair_supported_mate_bridge_selection_allowed(row, args)
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or low_novel_chained_mate_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args)
        or long_terminal_mate_extension_bridge_selection_allowed(row, args)
        or paired_mate_chain_bridge_selection_allowed(row, args)
        or high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args)
        or seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or low_novel_seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or near_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    )


def target_mate_min_overlap_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    min_overlap = getattr(args, "min_selected_target_mate_min_overlap_bases", None)
    return (
        min_overlap is None
        or parse_int(row.get("target_mate_min_overlap_bases", "0")) >= min_overlap
        or low_novel_seed_pair_terminal_extension_selection_allowed(row, args)
        or retained_terminal_target_zero_novel_bridge_selection_allowed(row, args)
        or terminal_target_pair_supported_mate_bridge_selection_allowed(row, args)
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or low_novel_chained_mate_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args)
        or long_terminal_mate_extension_bridge_selection_allowed(row, args)
        or paired_mate_chain_bridge_selection_allowed(row, args)
        or high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args)
        or seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or low_novel_seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or near_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    )


def source_target_seed_pair_support_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    min_support = getattr(args, "min_selected_source_target_seed_pair_support", None)
    return (
        min_support is None
        or parse_int(row.get("source_target_seed_pair_support", "0")) >= min_support
        or source_anchored_zero_extension_stitch_selection_allowed(row, args)
        or source_anchored_contained_terminal_extension_selection_allowed(row, args)
        or retained_terminal_target_zero_novel_bridge_selection_allowed(row, args)
        or terminal_target_pair_supported_mate_bridge_selection_allowed(row, args)
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or low_novel_chained_mate_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args)
        or long_terminal_mate_extension_bridge_selection_allowed(row, args)
        or paired_mate_chain_bridge_selection_allowed(row, args)
        or high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args)
        or seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or low_novel_seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or near_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    )


def terminal_endpoint_evidence_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        source_exact_boundary_pair_support_selection_allowed(row, args)
        and target_mate_source_candidate_count_selection_allowed(row, args)
        and target_mate_min_overlap_selection_allowed(row, args)
        and source_target_seed_pair_support_selection_allowed(row, args)
    )


def terminal_overlap_selection_allowed(row: dict[str, str], args: argparse.Namespace) -> bool:
    return (
        terminal_endpoint_evidence_selection_allowed(row, args)
        and parse_int(row.get("overlap_equivalent_bases", "0"))
        >= args.min_selected_overlap_equivalent_bases
    )


def terminal_gap_selection_allowed(row: dict[str, str], args: argparse.Namespace) -> bool:
    return (
        args.max_selected_gap_equivalent_bases is None
        or parse_int(row.get("gap_equivalent_bases", "0"))
        <= args.max_selected_gap_equivalent_bases
    )


def terminal_boundary_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
) -> bool:
    return (
        not args.require_selected_terminal_boundary_extension
        or selected_terminal_extension_bases_for_selection(row, args, read_trim_counts) > 0
        or source_anchored_zero_extension_stitch_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or source_anchored_contained_terminal_extension_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or retained_terminal_target_zero_novel_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or terminal_target_pair_supported_mate_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or low_novel_chained_mate_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or long_terminal_mate_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or paired_mate_chain_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or high_sourcepair_paired_mate_chain_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or seed_pair_mate_singleton_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or low_novel_seed_pair_mate_singleton_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or near_gap_pair_supported_mate_singleton_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or zero_novel_mate_chain_order_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
    )


def terminal_extension_bases_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
) -> bool:
    min_bases = getattr(args, "min_selected_terminal_extension_bases", None)
    return (
        min_bases is None
        or selected_terminal_extension_bases_for_selection(row, args, read_trim_counts)
        >= min_bases
        or source_anchored_zero_extension_stitch_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or source_anchored_contained_terminal_extension_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or retained_terminal_target_zero_novel_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or terminal_target_pair_supported_mate_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or low_novel_chained_mate_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or long_terminal_mate_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or paired_mate_chain_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or high_sourcepair_paired_mate_chain_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or seed_pair_mate_singleton_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or low_novel_seed_pair_mate_singleton_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or near_gap_pair_supported_mate_singleton_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or zero_novel_mate_chain_order_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
    )


def terminal_gap_closed_fraction_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    min_fraction = getattr(args, "min_selected_terminal_gap_closed_fraction", None)
    return (
        min_fraction is None
        or terminal_gap_closed_fraction_for_selection(row) >= min_fraction
    )


def terminal_gap_overrun_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    max_overrun = getattr(args, "max_selected_terminal_gap_overrun_bases", None)
    return (
        max_overrun is None
        or terminal_gap_overrun_bases_for_selection(row) <= max_overrun
    )


def terminal_gap_remaining_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    max_remaining = getattr(args, "max_selected_terminal_gap_remaining_bases", None)
    return (
        max_remaining is None
        or terminal_gap_remaining_bases_for_selection(row) <= max_remaining
    )


def low_closure_high_novel_terminal_extension_filtered(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    if not getattr(
        args,
        "reject_selected_low_closure_high_novel_terminal_extension",
        False,
    ):
        return False
    if (
        selected_terminal_extension_bases_for_selection(row, args, read_trim_counts)
        <= 0
    ):
        return False
    if (
        row.get("source_kind", "") != "terminal"
        and row.get("target_kind", "") != "terminal"
    ):
        return False
    if (
        terminal_gap_closed_fraction_for_selection(row)
        >= args.min_selected_low_closure_high_novel_terminal_gap_closed_fraction
    ):
        return False
    return (
        parse_float(row.get("selected_component_novel_fraction", "0"))
        > args.max_selected_low_closure_high_novel_terminal_component_novel_fraction
    )


def terminal_gap_geometry_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        terminal_gap_closed_fraction_selection_allowed(row, args)
        and terminal_gap_overrun_selection_allowed(row, args)
        and terminal_gap_remaining_selection_allowed(row, args)
    )


def terminal_gap_closed_fraction_for_selection(row: dict[str, str]) -> float:
    if row.get("selected_terminal_gap_closed_fraction", "") != "":
        return parse_float(row.get("selected_terminal_gap_closed_fraction", "0"))
    gap_bases = terminal_gap_bases_for_selection(row)
    extension_bases = parse_int(row.get("selected_terminal_extension_bases", "0"))
    if gap_bases <= 0:
        return 1.0
    return min(extension_bases, gap_bases) / gap_bases


def terminal_gap_overrun_bases_for_selection(row: dict[str, str]) -> int:
    if row.get("selected_terminal_gap_overrun_bases", "") != "":
        return parse_int(row.get("selected_terminal_gap_overrun_bases", "0"))
    return max(
        0,
        parse_int(row.get("selected_terminal_extension_bases", "0"))
        - terminal_gap_bases_for_selection(row),
    )


def terminal_gap_remaining_bases_for_selection(row: dict[str, str]) -> int:
    if row.get("selected_terminal_gap_remaining_bases", "") != "":
        return parse_int(row.get("selected_terminal_gap_remaining_bases", "0"))
    return max(
        0,
        terminal_gap_bases_for_selection(row)
        - parse_int(row.get("selected_terminal_extension_bases", "0")),
    )


def read_kmer_trim_required_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
) -> bool:
    if not getattr(args, "require_selected_read_kmer_trim", False):
        return True
    trim = selected_trim_bases(row, args, read_trim_counts)
    return trim["read_left"] + trim["read_right"] > 0


def selected_trim_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None,
) -> bool:
    return len(trimmed_bridge_sequence(row, args, read_trim_counts)) > 0


def read_kmer_support_fraction_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    min_fraction = getattr(args, "min_selected_read_kmer_support_fraction", None)
    return (
        min_fraction is None
        or parse_float(row.get("selected_read_support_fraction", "0")) >= min_fraction
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args)
    )


def read_kmer_unsupported_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    max_unsupported = getattr(args, "max_selected_read_unsupported_kmers", None)
    return (
        max_unsupported is None
        or parse_int(row.get("selected_read_unsupported_kmers", "0")) <= max_unsupported
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args)
    )


def read_kmer_internal_unsupported_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    max_internal = getattr(
        args,
        "max_selected_read_internal_unsupported_base_spans",
        None,
    )
    return (
        max_internal is None
        or parse_int(row.get("selected_read_internal_unsupported_base_span_count", "0"))
        <= max_internal
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args)
    )


def read_kmer_longest_unsupported_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    max_longest = getattr(
        args,
        "max_selected_read_longest_unsupported_base_span_bases",
        None,
    )
    return (
        max_longest is None
        or parse_int(row.get("selected_read_longest_unsupported_base_span_bases", "0"))
        <= max_longest
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args)
    )


def terminal_extension_read_support_fraction_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    min_fraction = getattr(
        args,
        "min_selected_terminal_extension_read_kmer_support_fraction",
        None,
    )
    return (
        min_fraction is None
        or parse_float(row.get("selected_terminal_extension_read_support_fraction", "0"))
        >= min_fraction
        or source_anchored_zero_extension_stitch_selection_allowed(row, args)
        or retained_terminal_target_zero_novel_bridge_selection_allowed(row, args)
        or terminal_target_pair_supported_mate_bridge_selection_allowed(row, args)
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or low_novel_chained_mate_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args)
        or long_terminal_mate_extension_bridge_selection_allowed(row, args)
        or paired_mate_chain_bridge_selection_allowed(row, args)
        or high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args)
        or seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or low_novel_seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or near_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    )


def terminal_extension_read_unsupported_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    max_unsupported = getattr(
        args,
        "max_selected_terminal_extension_read_unsupported_kmers",
        None,
    )
    return (
        max_unsupported is None
        or parse_int(row.get("selected_terminal_extension_read_unsupported_kmers", "0"))
        <= max_unsupported
        or source_anchored_zero_extension_stitch_selection_allowed(row, args)
        or retained_terminal_target_zero_novel_bridge_selection_allowed(row, args)
        or terminal_target_pair_supported_mate_bridge_selection_allowed(row, args)
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or low_novel_chained_mate_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args)
        or long_terminal_mate_extension_bridge_selection_allowed(row, args)
        or paired_mate_chain_bridge_selection_allowed(row, args)
        or high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args)
        or seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or low_novel_seed_pair_mate_singleton_bridge_selection_allowed(row, args)
        or near_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args)
        or zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    )


def terminal_extension_carrier_duplicate_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        not getattr(args, "reject_selected_terminal_extension_carrier_duplicate", False)
        or row.get("selected_terminal_extension_carrier_duplicate", "false") != "true"
    )


def component_contained_selection_allowed(row: dict[str, str], args: argparse.Namespace) -> bool:
    return (
        not getattr(args, "reject_selected_component_contained", False)
        or row.get("selected_component_contained", "false") != "true"
        or zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    )


def component_novel_required_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        not getattr(args, "require_selected_component_novel_kmers", False)
        or parse_int(row.get("selected_component_novel_kmers", "0")) > 0
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_terminal_mate_extension_bridge_selection_allowed(row, args)
        or zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    )


def component_novel_min_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    min_novel = effective_min_selected_component_novel_kmers(row, args)
    return (
        min_novel is None
        or parse_int(row.get("selected_component_novel_kmers", "0")) >= min_novel
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_terminal_mate_extension_bridge_selection_allowed(row, args)
        or zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    )


def effective_min_selected_component_novel_kmers(
    row: dict[str, str],
    args: argparse.Namespace,
) -> int | None:
    min_novel = getattr(args, "min_selected_component_novel_kmers", None)
    gapless_max = getattr(args, "gapless_component_novel_max_gap_equivalent_bases", None)
    gapless_min = getattr(args, "gapless_min_selected_component_novel_kmers", None)
    if (
        gapless_max is not None
        and gapless_min is not None
        and parse_int(row.get("gap_equivalent_bases", "0")) <= gapless_max
    ):
        return gapless_min if min_novel is None else min(min_novel, gapless_min)
    return min_novel


def component_novel_fraction_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    min_fraction = getattr(args, "min_selected_component_novel_fraction", None)
    return (
        min_fraction is None
        or parse_float(row.get("selected_component_novel_fraction", "0")) >= min_fraction
        or mate_terminal_zero_novel_extension_bridge_selection_allowed(row, args)
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args)
        or zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        or long_terminal_mate_extension_bridge_selection_allowed(row, args)
        or zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(row, args)
    )


def component_novel_pair_support_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    min_kmers = getattr(args, "min_selected_component_novel_pair_supported_kmers", None)
    min_fraction = getattr(
        args,
        "min_selected_component_novel_pair_supported_fraction",
        None,
    )
    if min_kmers is None and min_fraction is None:
        return True
    if parse_int(row.get("selected_component_novel_kmers", "0")) <= 0:
        return True
    if low_novel_seed_pair_terminal_extension_selection_allowed(row, args):
        return True
    if long_terminal_mate_extension_bridge_selection_allowed(row, args):
        return True
    if long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args):
        return True
    if mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args):
        return True
    if short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args):
        return True
    if low_novel_chained_mate_bridge_selection_allowed(row, args):
        return True
    if high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args):
        return True
    if terminal_target_pair_supported_mate_bridge_selection_allowed(row, args):
        return True
    if low_novel_seed_pair_mate_singleton_bridge_selection_allowed(row, args):
        return True
    if near_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args):
        return True
    if tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args):
        return True
    return (
        (
            min_kmers is None
            or parse_int(row.get("selected_component_novel_pair_supported_kmers", "0"))
            >= min_kmers
        )
        and (
            min_fraction is None
            or parse_float(
                row.get("selected_component_novel_pair_supported_fraction", "0")
            )
            >= min_fraction
        )
    )


def component_novel_source_pair_support_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    min_kmers = getattr(
        args,
        "min_selected_component_novel_source_pair_supported_kmers",
        None,
    )
    min_fraction = getattr(
        args,
        "min_selected_component_novel_source_pair_supported_fraction",
        None,
    )
    if min_kmers is None and min_fraction is None:
        return True
    if parse_int(row.get("selected_component_novel_kmers", "0")) <= 0:
        return True
    if low_novel_seed_pair_terminal_extension_selection_allowed(row, args):
        return True
    if long_terminal_mate_extension_bridge_selection_allowed(row, args):
        return True
    if long_pair_supported_terminal_mate_gap_bridge_selection_allowed(row, args):
        return True
    if mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args):
        return True
    if short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(row, args):
        return True
    if low_novel_chained_mate_bridge_selection_allowed(row, args):
        return True
    if high_sourcepair_paired_mate_chain_bridge_selection_allowed(row, args):
        return True
    if seed_pair_mate_singleton_bridge_selection_allowed(row, args):
        return True
    if terminal_target_pair_supported_mate_bridge_selection_allowed(row, args):
        return True
    if low_novel_seed_pair_mate_singleton_bridge_selection_allowed(row, args):
        return True
    if near_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args):
        return True
    if tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(row, args):
        return True
    return (
        (
            min_kmers is None
            or parse_int(
                row.get("selected_component_novel_source_pair_supported_kmers", "0")
            )
            >= min_kmers
        )
        and (
            min_fraction is None
            or parse_float(
                row.get("selected_component_novel_source_pair_supported_fraction", "0")
            )
            >= min_fraction
        )
    )


def component_novel_max_selection_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
    read_trim_counts: Counter[str] | None = None,
) -> bool:
    max_novel = getattr(args, "max_selected_component_novel_kmers", None)
    return (
        max_novel is None
        or parse_int(row.get("selected_component_novel_kmers", "0")) <= max_novel
        or source_anchored_zero_extension_stitch_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or source_anchored_contained_terminal_extension_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or terminal_target_pair_supported_mate_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or short_gap_mate_terminal_pair_supported_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or long_terminal_mate_extension_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or low_novel_chained_mate_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or paired_mate_chain_bridge_selection_allowed(row, args, read_trim_counts)
        or high_sourcepair_paired_mate_chain_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or seed_pair_mate_singleton_bridge_selection_allowed(row, args, read_trim_counts)
        or low_novel_seed_pair_mate_singleton_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or near_gap_pair_supported_mate_singleton_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or tight_gap_pair_supported_mate_singleton_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or zero_novel_mate_chain_order_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
        or zero_novel_contained_mate_subpath_bridge_selection_allowed(
            row,
            args,
            read_trim_counts,
        )
    )


def terminal_bridge_row(row: dict[str, str]) -> bool:
    return "terminal" in {row.get("source_kind", ""), row.get("target_kind", "")}


def row_sort_key(row: dict[str, str]) -> tuple[int, int, int, int, int, int, str, str]:
    return (
        0 if row.get("materialization_ready") == "true" else 1,
        0 if "terminal" in {row.get("source_kind"), row.get("target_kind")} else 1,
        negative_orientation_count(row),
        -parse_int(row.get("path_min_edge_count", "0")),
        parse_int(row.get("gap_equivalent_bases", "0")),
        -parse_int(row.get("overlap_equivalent_bases", "0")),
        row.get("source_record", ""),
        row.get("target_record", ""),
    )


def selection_sort_key(row: dict[str, str]) -> tuple[int, int, int, int, int, str, str]:
    return (
        0 if "terminal" in {row.get("source_kind"), row.get("target_kind")} else 1,
        negative_orientation_count(row),
        -parse_int(row.get("path_min_edge_count", "0")),
        parse_int(row.get("gap_equivalent_bases", "0")),
        -parse_int(row.get("overlap_equivalent_bases", "0")),
        row.get("source_record", ""),
        row.get("target_record", ""),
    )


def negative_orientation_count(row: dict[str, str]) -> int:
    return int(row.get("source_orientation") == "-") + int(row.get("target_orientation") == "-")


def find_component_record(records: list[FastaRecord], wanted: str) -> FastaRecord | None:
    by_name = {record.name: record for record in records}
    if wanted in by_name:
        return by_name[wanted]
    suffix = "|" + wanted
    matches = [record for record in records if record.name.endswith(suffix)]
    if len(matches) == 1:
        return matches[0]
    matches = [record for record in records if record.name.endswith(wanted)]
    if len(matches) == 1:
        return matches[0]
    return None


def selection_reason(args: argparse.Namespace) -> str:
    safe = ";safe_rows>=1" if args.require_safe else ""
    boundary = (
        ";terminal_boundary_extension_bases>0"
        if args.require_selected_terminal_boundary_extension
        else ""
    )
    min_extension_bases = getattr(args, "min_selected_terminal_extension_bases", None)
    extension_bases = (
        f";terminal_extension_bases>={min_extension_bases}"
        if min_extension_bases is not None
        else ""
    )
    min_added_bases = getattr(args, "min_selected_added_bases", None)
    added_bases = (
        f";added_bases>={min_added_bases}"
        if min_added_bases is not None
        else ""
    )
    terminal_gap_filters = ""
    min_gap_closed = getattr(args, "min_selected_terminal_gap_closed_fraction", None)
    if min_gap_closed is not None:
        terminal_gap_filters += (
            f";terminal_gap_closed_fraction>={format_float(min_gap_closed)}"
        )
    max_gap_overrun = getattr(args, "max_selected_terminal_gap_overrun_bases", None)
    if max_gap_overrun is not None:
        terminal_gap_filters += f";terminal_gap_overrun_bases<={max_gap_overrun}"
    max_gap_remaining = getattr(args, "max_selected_terminal_gap_remaining_bases", None)
    if max_gap_remaining is not None:
        terminal_gap_filters += f";terminal_gap_remaining_bases<={max_gap_remaining}"
    trim = ""
    if args.selected_trim_left_bases or args.selected_trim_right_bases:
        trim = (
            f";trim_left_bases={args.selected_trim_left_bases}"
            f";trim_right_bases={args.selected_trim_right_bases}"
        )
    read_trim = ""
    if args.selected_read_kmer_trim_min_count > 0:
        read_trim = (
            f";read_kmer_trim_k={args.selected_read_kmer_trim_k}"
            f";read_kmer_trim_min_count={args.selected_read_kmer_trim_min_count}"
            f";read_kmer_trim_ends={args.selected_read_kmer_trim_ends}"
        )
    require_read_trim = (
        ";read_kmer_trim_required"
        if args.require_selected_read_kmer_trim
        else ""
    )
    endpoint_filters = ""
    min_source_pair = getattr(
        args,
        "min_selected_source_exact_boundary_pair_support",
        None,
    )
    if min_source_pair is not None:
        endpoint_filters += f";source_exact_boundary_pair_support>={min_source_pair}"
    min_target_count = getattr(
        args,
        "min_selected_target_mate_source_candidate_count",
        None,
    )
    if min_target_count is not None:
        endpoint_filters += f";target_mate_source_candidate_count>={min_target_count}"
    min_target_overlap = getattr(
        args,
        "min_selected_target_mate_min_overlap_bases",
        None,
    )
    if min_target_overlap is not None:
        endpoint_filters += f";target_mate_min_overlap_bases>={min_target_overlap}"
    min_seed_pair_support = getattr(
        args,
        "min_selected_source_target_seed_pair_support",
        None,
    )
    if min_seed_pair_support is not None:
        endpoint_filters += (
            f";source_target_seed_pair_support>={min_seed_pair_support}"
        )
    component_filters = ""
    if args.reject_selected_component_contained:
        component_filters += ";reject_component_contained"
    if args.require_selected_component_novel_kmers:
        component_filters += ";component_novel_kmers>0"
    min_novel = getattr(args, "min_selected_component_novel_kmers", None)
    if min_novel is not None:
        component_filters += f";component_novel_kmers>={min_novel}"
    gapless_max = getattr(args, "gapless_component_novel_max_gap_equivalent_bases", None)
    gapless_min = getattr(args, "gapless_min_selected_component_novel_kmers", None)
    if gapless_max is not None and gapless_min is not None:
        component_filters += (
            f";gapless_component_novel_kmers>={gapless_min}"
            f"@gap<={gapless_max}"
        )
    min_novel_fraction = getattr(args, "min_selected_component_novel_fraction", None)
    if min_novel_fraction is not None:
        component_filters += (
            f";component_novel_fraction>="
            f"{format_float(min_novel_fraction)}"
        )
    min_novel_pair_kmers = getattr(
        args,
        "min_selected_component_novel_pair_supported_kmers",
        None,
    )
    min_novel_pair_fraction = getattr(
        args,
        "min_selected_component_novel_pair_supported_fraction",
        None,
    )
    if min_novel_pair_kmers is not None:
        component_filters += (
            ";component_novel_pair_supported_kmers>="
            f"{min_novel_pair_kmers}"
        )
    if min_novel_pair_fraction is not None:
        component_filters += (
            ";component_novel_pair_supported_fraction>="
            f"{format_float(min_novel_pair_fraction)}"
        )
    if min_novel_pair_kmers is not None or min_novel_pair_fraction is not None:
        component_filters += (
            ";component_novel_pair_support>="
            f"{args.min_selected_component_novel_pair_support}"
        )
    min_source_pair_kmers = getattr(
        args,
        "min_selected_component_novel_source_pair_supported_kmers",
        None,
    )
    min_source_pair_fraction = getattr(
        args,
        "min_selected_component_novel_source_pair_supported_fraction",
        None,
    )
    if min_source_pair_kmers is not None:
        component_filters += (
            ";component_novel_source_pair_supported_kmers>="
            f"{min_source_pair_kmers}"
        )
    if min_source_pair_fraction is not None:
        component_filters += (
            ";component_novel_source_pair_supported_fraction>="
            f"{format_float(min_source_pair_fraction)}"
        )
    if min_source_pair_kmers is not None or min_source_pair_fraction is not None:
        component_filters += (
            ";component_novel_source_pair_support>="
            f"{args.min_selected_component_novel_source_pair_support}"
        )
    if getattr(args, "allow_selected_source_anchored_zero_extension_stitch", False):
        component_filters += ";allow_source_anchored_zero_extension_stitch"
    if getattr(args, "allow_selected_contained_terminal_boundary_extension", False):
        component_filters += ";allow_contained_terminal_boundary_extension"
    if getattr(args, "allow_selected_low_novel_seed_pair_terminal_extension", False):
        component_filters += (
            ";allow_low_novel_seed_pair_terminal_extension"
            f"<= {args.max_selected_low_novel_seed_pair_component_novel_kmers}"
        ).replace("<= ", "<=")
    if getattr(args, "allow_selected_retained_terminal_target_zero_novel_bridge", False):
        component_filters += (
            ";allow_retained_terminal_target_zero_novel_bridge"
            f";retained_terminal_target_gap<="
            f"{args.max_selected_retained_terminal_target_gap_bases}"
            ";retained_terminal_target_exact_boundary_pair_support>="
            f"{args.min_selected_retained_terminal_target_exact_boundary_pair_support}"
        )
    if getattr(args, "allow_selected_terminal_target_pair_supported_mate_bridge", False):
        component_filters += (
            ";allow_terminal_target_pair_supported_mate_bridge"
            ";terminal_target_pair_supported_mate_bridge_gap<="
            f"{args.max_selected_terminal_target_pair_supported_mate_bridge_gap_bases}"
            ";terminal_target_pair_supported_mate_bridge_component_novel_kmers<="
            f"{args.max_selected_terminal_target_pair_supported_mate_bridge_component_novel_kmers}"
            ";terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_kmers>="
            f"{args.min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_kmers}"
            ";terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_fraction>="
            f"{format_float(args.min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_fraction)}"
            ";terminal_target_pair_supported_mate_bridge_target_exact_boundary_pair_support>="
            f"{args.min_selected_terminal_target_pair_supported_mate_bridge_target_exact_boundary_pair_support}"
            ";terminal_target_pair_supported_mate_bridge_chained_source_overlap>="
            f"{args.min_selected_terminal_target_pair_supported_mate_bridge_chained_source_overlap_bases}"
        )
    if getattr(args, "allow_selected_mate_terminal_zero_novel_extension_bridge", False):
        component_filters += (
            ";allow_mate_terminal_zero_novel_extension_bridge"
            ";mate_terminal_zero_novel_extension_gap<="
            f"{args.max_selected_mate_terminal_zero_novel_extension_gap_bases}"
            ";mate_terminal_zero_novel_extension_bases>="
            f"{args.min_selected_mate_terminal_zero_novel_extension_bases}"
            ";mate_terminal_zero_novel_extension_seed_pair_support>="
            f"{args.min_selected_mate_terminal_zero_novel_extension_seed_pair_support}"
            ";mate_terminal_zero_novel_extension_target_exact_boundary_pair_support>="
            f"{args.min_selected_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support}"
            ";mate_terminal_zero_novel_extension_chained_source_candidate_count>="
            f"{args.min_selected_mate_terminal_zero_novel_extension_chained_source_candidate_count}"
            ";mate_terminal_zero_novel_extension_chained_overlap>="
            f"{args.min_selected_mate_terminal_zero_novel_extension_chained_overlap_bases}"
        )
    if getattr(
        args,
        "allow_selected_singleton_mate_terminal_zero_novel_extension_bridge",
        False,
    ):
        component_filters += (
            ";allow_singleton_mate_terminal_zero_novel_extension_bridge"
            ";singleton_mate_terminal_zero_novel_extension_seed_pair_support>="
            f"{args.min_selected_singleton_mate_terminal_zero_novel_extension_seed_pair_support}"
            ";singleton_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support>="
            f"{args.min_selected_singleton_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support}"
            ";singleton_mate_terminal_zero_novel_extension_read_support_fraction>="
            f"{format_float(args.min_selected_singleton_mate_terminal_zero_novel_extension_read_support_fraction)}"
            ";singleton_mate_terminal_zero_novel_extension_read_unsupported_kmers<="
            f"{args.max_selected_singleton_mate_terminal_zero_novel_extension_read_unsupported_kmers}"
            ";singleton_mate_terminal_zero_novel_extension_read_internal_unsupported_spans<="
            f"{args.max_selected_singleton_mate_terminal_zero_novel_extension_read_internal_unsupported_base_spans}"
            ";singleton_mate_terminal_zero_novel_extension_read_longest_unsupported_span<="
            f"{args.max_selected_singleton_mate_terminal_zero_novel_extension_read_longest_unsupported_base_span_bases}"
            ";singleton_mate_terminal_zero_novel_extension_terminal_read_support_fraction>="
            f"{format_float(args.min_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_support_fraction)}"
            ";singleton_mate_terminal_zero_novel_extension_terminal_read_unsupported_kmers<="
            f"{args.max_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_unsupported_kmers}"
        )
    if getattr(
        args,
        "allow_selected_mate_terminal_pair_supported_extension_bridge",
        False,
    ):
        component_filters += (
            ";allow_mate_terminal_pair_supported_extension_bridge"
            ";mate_terminal_pair_supported_extension_gap<="
            f"{args.max_selected_mate_terminal_pair_supported_extension_gap_bases}"
            ";mate_terminal_pair_supported_extension_bases>="
            f"{args.min_selected_mate_terminal_pair_supported_extension_bases}"
            ";mate_terminal_pair_supported_extension_gap_closed_fraction>="
            f"{format_float(args.min_selected_mate_terminal_pair_supported_extension_gap_closed_fraction)}"
            ";mate_terminal_pair_supported_extension_seed_pair_support>="
            f"{args.min_selected_mate_terminal_pair_supported_extension_seed_pair_support}"
            ";mate_terminal_pair_supported_extension_target_exact_boundary_pair_support>="
            f"{args.min_selected_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support}"
            ";mate_terminal_pair_supported_extension_chained_source_candidate_count>="
            f"{args.min_selected_mate_terminal_pair_supported_extension_chained_source_candidate_count}"
            ";mate_terminal_pair_supported_extension_chained_source_overlap>="
            f"{args.min_selected_mate_terminal_pair_supported_extension_chained_source_overlap_bases}"
            ";mate_terminal_pair_supported_extension_component_novel_kmers<="
            f"{args.max_selected_mate_terminal_pair_supported_extension_component_novel_kmers}"
            ";mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers>="
            f"{args.min_selected_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers}"
            ";mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction>="
            f"{format_float(args.min_selected_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction)}"
            ";mate_terminal_pair_supported_extension_read_support_fraction>="
            f"{format_float(args.min_selected_mate_terminal_pair_supported_extension_read_support_fraction)}"
            ";mate_terminal_pair_supported_extension_read_unsupported_kmers<="
            f"{args.max_selected_mate_terminal_pair_supported_extension_read_unsupported_kmers}"
            ";mate_terminal_pair_supported_extension_read_internal_unsupported_spans<="
            f"{args.max_selected_mate_terminal_pair_supported_extension_read_internal_unsupported_base_spans}"
            ";mate_terminal_pair_supported_extension_read_longest_unsupported_span<="
            f"{args.max_selected_mate_terminal_pair_supported_extension_read_longest_unsupported_base_span_bases}"
            ";mate_terminal_pair_supported_extension_terminal_read_support_fraction>="
            f"{format_float(args.min_selected_mate_terminal_pair_supported_extension_terminal_read_support_fraction)}"
            ";mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers<="
            f"{args.max_selected_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers}"
        )
    if getattr(
        args,
        "allow_selected_short_gap_mate_terminal_pair_supported_extension_bridge",
        False,
    ):
        component_filters += (
            ";allow_short_gap_mate_terminal_pair_supported_extension_bridge"
            ";short_gap_mate_terminal_pair_supported_extension_gap<="
            f"{args.max_selected_short_gap_mate_terminal_pair_supported_extension_gap_bases}"
            ";short_gap_mate_terminal_pair_supported_extension_bases>="
            f"{args.min_selected_short_gap_mate_terminal_pair_supported_extension_bases}"
            ";short_gap_mate_terminal_pair_supported_extension_bases<="
            f"{args.max_selected_short_gap_mate_terminal_pair_supported_extension_bases}"
            ";short_gap_mate_terminal_pair_supported_extension_gap_closed_fraction>="
            f"{format_float(args.min_selected_short_gap_mate_terminal_pair_supported_extension_gap_closed_fraction)}"
            ";short_gap_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support>="
            f"{args.min_selected_short_gap_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support}"
            ";short_gap_mate_terminal_pair_supported_extension_component_novel_kmers<="
            f"{args.max_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_kmers}"
            ";short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers>="
            f"{args.min_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers}"
            ";short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction>="
            f"{format_float(args.min_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction)}"
            ";short_gap_mate_terminal_pair_supported_extension_read_support_fraction>="
            f"{format_float(args.min_selected_short_gap_mate_terminal_pair_supported_extension_read_support_fraction)}"
            ";short_gap_mate_terminal_pair_supported_extension_read_unsupported_kmers<="
            f"{args.max_selected_short_gap_mate_terminal_pair_supported_extension_read_unsupported_kmers}"
            ";short_gap_mate_terminal_pair_supported_extension_read_internal_unsupported_spans<="
            f"{args.max_selected_short_gap_mate_terminal_pair_supported_extension_read_internal_unsupported_base_spans}"
            ";short_gap_mate_terminal_pair_supported_extension_read_longest_unsupported_span<="
            f"{args.max_selected_short_gap_mate_terminal_pair_supported_extension_read_longest_unsupported_base_span_bases}"
            ";short_gap_mate_terminal_pair_supported_extension_terminal_read_support_fraction>="
            f"{format_float(args.min_selected_short_gap_mate_terminal_pair_supported_extension_terminal_read_support_fraction)}"
            ";short_gap_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers<="
            f"{args.max_selected_short_gap_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers}"
        )
    if getattr(args, "allow_selected_low_novel_chained_mate_bridge", False):
        component_filters += (
            ";allow_low_novel_chained_mate_bridge"
            ";low_novel_chained_mate_bridge_gap<="
            f"{args.max_selected_low_novel_chained_mate_bridge_gap_bases}"
            ";low_novel_chained_mate_bridge_component_novel_kmers<="
            f"{args.max_selected_low_novel_chained_mate_bridge_component_novel_kmers}"
            ";low_novel_chained_mate_bridge_component_novel_pair_supported_kmers>="
            f"{args.min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_kmers}"
            ";low_novel_chained_mate_bridge_component_novel_pair_supported_fraction>="
            f"{format_float(args.min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_fraction)}"
            ";low_novel_chained_mate_bridge_component_novel_source_pair_supported_kmers>="
            f"{args.min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_kmers}"
            ";low_novel_chained_mate_bridge_component_novel_source_pair_supported_fraction>="
            f"{format_float(args.min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_fraction)}"
            ";low_novel_chained_mate_bridge_chained_source_candidate_count>="
            f"{args.min_selected_low_novel_chained_mate_bridge_chained_source_candidate_count}"
            ";low_novel_chained_mate_bridge_chained_overlap>="
            f"{args.min_selected_low_novel_chained_mate_bridge_chained_overlap_bases}"
        )
    if getattr(args, "allow_selected_zero_novel_terminal_mate_junction_bridge", False):
        component_filters += (
            ";allow_zero_novel_terminal_mate_junction_bridge"
            ";zero_novel_terminal_mate_junction_gap<="
            f"{args.max_selected_zero_novel_terminal_mate_junction_gap_bases}"
            ";zero_novel_terminal_mate_junction_terminal_source_gap<="
            f"{args.max_selected_zero_novel_terminal_mate_junction_terminal_source_gap_bases}"
            ";zero_novel_terminal_mate_junction_source_exact_boundary_pair_support>="
            f"{args.min_selected_zero_novel_terminal_mate_junction_source_exact_boundary_pair_support}"
            ";zero_novel_terminal_mate_junction_target_exact_boundary_pair_support>="
            f"{args.min_selected_zero_novel_terminal_mate_junction_target_exact_boundary_pair_support}"
            ";zero_novel_terminal_mate_junction_source_target_seed_pair_support>="
            f"{args.min_selected_zero_novel_terminal_mate_junction_source_target_seed_pair_support}"
            ";zero_novel_terminal_mate_junction_chained_source_candidate_count>="
            f"{args.min_selected_zero_novel_terminal_mate_junction_chained_source_candidate_count}"
            ";zero_novel_terminal_mate_junction_chained_overlap>="
            f"{args.min_selected_zero_novel_terminal_mate_junction_chained_overlap_bases}"
        )
    if getattr(args, "reject_selected_reverse_mate_zero_novel_terminal_bridge", False):
        component_filters += ";reject_reverse_mate_zero_novel_terminal_bridge"
    if getattr(
        args,
        "allow_selected_anchored_reverse_mate_zero_novel_terminal_extension",
        False,
    ):
        component_filters += (
            ";allow_anchored_reverse_mate_zero_novel_terminal_extension"
            ";anchored_reverse_mate_zero_novel_terminal_extension_bases>="
            f"{args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_bases}"
            ";anchored_reverse_mate_zero_novel_terminal_extension_gap<="
            f"{args.max_selected_anchored_reverse_mate_zero_novel_terminal_extension_gap_bases}"
            ";anchored_reverse_mate_zero_novel_terminal_extension_source_exact_boundary_pair_support>="
            f"{args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_source_exact_boundary_pair_support}"
            ";anchored_reverse_mate_zero_novel_terminal_extension_seed_pair_support>="
            f"{args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_seed_pair_support}"
            ";anchored_reverse_mate_zero_novel_terminal_extension_chained_target_overlap>="
            f"{args.min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_overlap_bases}"
        )
    if getattr(
        args,
        "reject_selected_terminal_source_reverse_mate_unpaired_novel_bridge",
        False,
    ):
        component_filters += ";reject_terminal_source_reverse_mate_unpaired_novel_bridge"
    if getattr(
        args,
        "reject_selected_low_closure_high_novel_terminal_extension",
        False,
    ):
        component_filters += (
            ";reject_low_closure_high_novel_terminal_extension"
            ";low_closure_high_novel_terminal_gap_closed_fraction<"
            f"{format_float(args.min_selected_low_closure_high_novel_terminal_gap_closed_fraction)}"
            ";low_closure_high_novel_terminal_component_novel_fraction>"
            f"{format_float(args.max_selected_low_closure_high_novel_terminal_component_novel_fraction)}"
        )
    if getattr(
        args,
        "allow_selected_long_pair_supported_terminal_mate_gap_bridge",
        False,
    ):
        component_filters += (
            ";allow_long_pair_supported_terminal_mate_gap_bridge"
            ";long_pair_supported_terminal_mate_gap<="
            f"{args.max_selected_long_pair_supported_terminal_mate_gap_bases}"
            ";long_pair_supported_terminal_mate_source_exact_boundary_pair_support>="
            f"{args.min_selected_long_pair_supported_terminal_mate_source_exact_boundary_pair_support}"
            ";long_pair_supported_terminal_mate_chained_target_candidate_count>="
            f"{args.min_selected_long_pair_supported_terminal_mate_chained_target_candidate_count}"
            ";long_pair_supported_terminal_mate_chained_target_overlap>="
            f"{args.min_selected_long_pair_supported_terminal_mate_chained_target_overlap_bases}"
            ";long_pair_supported_terminal_mate_component_novel_kmers>="
            f"{args.min_selected_long_pair_supported_terminal_mate_component_novel_kmers}"
            ";long_pair_supported_terminal_mate_component_novel_kmers<="
            f"{args.max_selected_long_pair_supported_terminal_mate_component_novel_kmers}"
            ";long_pair_supported_terminal_mate_component_novel_pair_supported_kmers>="
            f"{args.min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_kmers}"
            ";long_pair_supported_terminal_mate_component_novel_pair_supported_fraction>="
            f"{format_float(args.min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_fraction)}"
            ";long_pair_supported_terminal_mate_read_support_fraction>="
            f"{format_float(args.min_selected_long_pair_supported_terminal_mate_read_support_fraction)}"
            ";long_pair_supported_terminal_mate_read_unsupported_kmers<="
            f"{args.max_selected_long_pair_supported_terminal_mate_read_unsupported_kmers}"
            ";long_pair_supported_terminal_mate_read_internal_unsupported_spans<="
            f"{args.max_selected_long_pair_supported_terminal_mate_read_internal_unsupported_base_spans}"
            ";long_pair_supported_terminal_mate_read_longest_unsupported_span<="
            f"{args.max_selected_long_pair_supported_terminal_mate_read_longest_unsupported_base_span_bases}"
        )
    if getattr(args, "allow_selected_long_terminal_mate_extension_bridge", False):
        component_filters += (
            ";allow_long_terminal_mate_extension_bridge"
            ";long_terminal_mate_extension_bases>="
            f"{args.min_selected_long_terminal_mate_extension_bases}"
            ";long_terminal_mate_extension_gap_closed_fraction>="
            f"{format_float(args.min_selected_long_terminal_mate_extension_gap_closed_fraction)}"
            ";long_terminal_mate_extension_gap<="
            f"{args.max_selected_long_terminal_mate_extension_gap_bases}"
            ";long_terminal_mate_extension_component_novel<="
            f"{args.max_selected_long_terminal_mate_extension_component_novel_kmers}"
            ";long_terminal_mate_extension_pair_fraction>="
            f"{format_float(args.min_selected_long_terminal_mate_extension_component_novel_pair_supported_fraction)}"
            ";long_terminal_mate_extension_source_pair_fraction>="
            f"{format_float(args.min_selected_long_terminal_mate_extension_component_novel_source_pair_supported_fraction)}"
            ";long_terminal_mate_extension_target_pair_fraction>="
            f"{format_float(getattr(args, 'min_selected_long_terminal_mate_extension_component_novel_target_pair_supported_fraction', 0.0))}"
            ";long_terminal_mate_extension_dual_seed_pair_fraction>="
            f"{format_float(getattr(args, 'min_selected_long_terminal_mate_extension_component_novel_dual_seed_pair_supported_fraction', 0.0))}"
            + (
                ";reject_reverse_mate_zero_novel_long_extension"
                if getattr(args, "reject_selected_reverse_mate_zero_novel_long_extension", True)
                else ""
            )
            + ";long_terminal_mate_extension_source_exact_boundary_pair_support>="
            f"{args.min_selected_long_terminal_mate_extension_source_exact_boundary_pair_support}"
            ";long_terminal_mate_extension_seed_pair_support>="
            f"{args.min_selected_long_terminal_mate_extension_seed_pair_support}"
            ";long_terminal_mate_extension_chained_target_candidate_count>="
            f"{args.min_selected_long_terminal_mate_extension_chained_target_candidate_count}"
            ";long_terminal_mate_extension_chained_target_overlap>="
            f"{args.min_selected_long_terminal_mate_extension_chained_target_overlap_bases}"
        )
    if getattr(args, "allow_selected_near_gap_pair_supported_mate_singleton_bridge", False):
        component_filters += (
            ";allow_near_gap_pair_supported_mate_singleton_bridge"
            ";near_gap_pair_supported_mate_singleton_gap<="
            f"{args.max_selected_near_gap_pair_supported_mate_singleton_gap_bases}"
            ";near_gap_pair_supported_mate_singleton_component_novel_kmers<="
            f"{args.max_selected_near_gap_pair_supported_mate_singleton_component_novel_kmers}"
            ";near_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers>="
            f"{args.min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers}"
            ";near_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction>="
            f"{format_float(args.min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction)}"
        )
    if getattr(args, "allow_selected_tight_gap_pair_supported_mate_singleton_bridge", False):
        component_filters += (
            ";allow_tight_gap_pair_supported_mate_singleton_bridge"
            ";tight_gap_pair_supported_mate_singleton_gap<="
            f"{args.max_selected_tight_gap_pair_supported_mate_singleton_gap_bases}"
            ";tight_gap_pair_supported_mate_singleton_component_novel_kmers<="
            f"{args.max_selected_tight_gap_pair_supported_mate_singleton_component_novel_kmers}"
            ";tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers>="
            f"{args.min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers}"
            ";tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction>="
            f"{format_float(args.min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction)}"
        )
    if getattr(args, "allow_selected_paired_mate_chain_bridge", False):
        paired_mate_chain_extra_filters = ""
        if args.max_selected_paired_mate_chain_gap_bases >= 0:
            paired_mate_chain_extra_filters += (
                ";paired_mate_chain_gap<="
                f"{args.max_selected_paired_mate_chain_gap_bases}"
            )
        max_path_edge_count = getattr(
            args,
            "max_selected_paired_mate_chain_path_edge_count",
            -1,
        )
        if max_path_edge_count >= 0:
            paired_mate_chain_extra_filters += (
                ";paired_mate_chain_path_edge_count<="
                f"{max_path_edge_count}"
            )
        max_single_source_pair_supported = getattr(
            args,
            "max_selected_paired_mate_chain_single_source_pair_supported_kmers",
            -1,
        )
        if max_single_source_pair_supported >= 0:
            paired_mate_chain_extra_filters += (
                ";paired_mate_chain_single_source_pair_supported_kmers<="
                f"{max_single_source_pair_supported}"
            )
        if args.min_selected_paired_mate_chain_component_novel_pair_supported_kmers > 0:
            paired_mate_chain_extra_filters += (
                ";paired_mate_chain_component_novel_pair_supported_kmers>="
                f"{args.min_selected_paired_mate_chain_component_novel_pair_supported_kmers}"
            )
        if (
            args.min_selected_paired_mate_chain_component_novel_pair_supported_fraction
            > 0
        ):
            paired_mate_chain_extra_filters += (
                ";paired_mate_chain_component_novel_pair_supported_fraction>="
                f"{format_float(args.min_selected_paired_mate_chain_component_novel_pair_supported_fraction)}"
            )
        if getattr(args, "require_selected_paired_mate_chain_bridge", False):
            paired_mate_chain_extra_filters += ";require_paired_mate_chain_bridge"
        component_filters += (
            ";allow_paired_mate_chain_bridge"
            ";paired_mate_chain_total_source_candidate_count>="
            f"{args.min_selected_paired_mate_chain_total_source_candidate_count}"
            ";paired_mate_chain_max_overlap>="
            f"{args.min_selected_paired_mate_chain_max_overlap_bases}"
            f"{paired_mate_chain_extra_filters}"
        )
    if getattr(args, "allow_selected_zero_novel_mate_chain_order_bridge", False):
        require_filter = (
            ";require_zero_novel_mate_chain_order_bridge"
            if getattr(
                args,
                "require_selected_zero_novel_mate_chain_order_bridge",
                False,
            )
            else ""
        )
        component_filters += (
            ";allow_zero_novel_mate_chain_order_bridge"
            ";zero_novel_mate_chain_order_gap<="
            f"{args.max_selected_zero_novel_mate_chain_order_gap_bases}"
            ";zero_novel_mate_chain_order_overlap>="
            f"{args.min_selected_zero_novel_mate_chain_order_overlap_bases}"
            ";zero_novel_mate_chain_order_chained_source_candidate_count>="
            f"{args.min_selected_zero_novel_mate_chain_order_chained_source_candidate_count}"
            ";zero_novel_mate_chain_order_chained_overlap>="
            f"{args.min_selected_zero_novel_mate_chain_order_chained_overlap_bases}"
            f"{require_filter}"
        )
    if getattr(args, "allow_selected_zero_novel_contained_mate_subpath_bridge", False):
        stitch_filter = (
            ";reject_zero_novel_contained_stitch_subpaths"
            if getattr(args, "reject_selected_zero_novel_contained_stitch_subpaths", False)
            else ""
        )
        component_filters += (
            ";allow_zero_novel_contained_mate_subpath_bridge"
            ";zero_novel_contained_mate_subpath_gap>="
            f"{args.min_selected_zero_novel_contained_mate_subpath_gap_bases}"
            ";zero_novel_contained_mate_subpath_gap<="
            f"{args.max_selected_zero_novel_contained_mate_subpath_gap_bases}"
            ";zero_novel_contained_mate_subpath_bases>="
            f"{args.min_selected_zero_novel_contained_mate_subpath_bases}"
            ";zero_novel_contained_mate_subpath_path_edge_count>="
            f"{args.min_selected_zero_novel_contained_mate_subpath_path_edge_count}"
            ";zero_novel_contained_mate_subpath_containing_record_count>="
            f"{args.min_selected_zero_novel_contained_mate_subpath_containing_record_count}"
            f"{stitch_filter}"
        )
    if getattr(args, "allow_selected_high_sourcepair_paired_mate_chain_bridge", False):
        component_filters += (
            ";allow_high_sourcepair_paired_mate_chain_bridge"
            ";high_sourcepair_paired_mate_chain_total_source_candidate_count>="
            f"{args.min_selected_high_sourcepair_paired_mate_chain_total_source_candidate_count}"
            ";high_sourcepair_paired_mate_chain_min_overlap>="
            f"{args.min_selected_high_sourcepair_paired_mate_chain_min_overlap_bases}"
            ";high_sourcepair_paired_mate_chain_component_novel_kmers<="
            f"{args.max_selected_high_sourcepair_paired_mate_chain_component_novel_kmers}"
            ";high_sourcepair_paired_mate_chain_component_novel_pair_supported_kmers>="
            f"{args.min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_kmers}"
            ";high_sourcepair_paired_mate_chain_component_novel_pair_supported_fraction>="
            f"{format_float(args.min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_fraction)}"
            ";high_sourcepair_paired_mate_chain_single_source_pair_supported_kmers>="
            f"{args.min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_kmers}"
            ";high_sourcepair_paired_mate_chain_single_source_pair_supported_fraction>="
            f"{format_float(args.min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_fraction)}"
        )
    if getattr(args, "allow_selected_seed_pair_mate_singleton_bridge", False):
        component_filters += (
            ";allow_seed_pair_mate_singleton_bridge"
            ";seed_pair_mate_singleton_component_novel_source_pair_supported_kmers>="
            f"{args.min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers}"
            ";seed_pair_mate_singleton_component_novel_source_pair_supported_fraction>="
            f"{format_float(args.min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction)}"
        )
    if getattr(args, "allow_selected_low_novel_seed_pair_mate_singleton_bridge", False):
        component_filters += (
            ";allow_low_novel_seed_pair_mate_singleton_bridge"
            ";low_novel_seed_pair_mate_singleton_component_novel_kmers<="
            f"{args.max_selected_low_novel_seed_pair_mate_singleton_component_novel_kmers}"
            ";low_novel_seed_pair_mate_singleton_component_novel_pair_supported_kmers>="
            f"{args.min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_kmers}"
            ";low_novel_seed_pair_mate_singleton_component_novel_pair_supported_fraction>="
            f"{format_float(args.min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_fraction)}"
            ";low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers>="
            f"{args.min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers}"
            ";low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction>="
            f"{format_float(args.min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction)}"
        )
    if args.max_selected_component_novel_kmers is not None:
        component_filters += (
            f";component_novel_kmers<={args.max_selected_component_novel_kmers}"
        )
    read_support_filters = ""
    if args.min_selected_read_kmer_support_fraction is not None:
        read_support_filters += (
            f";read_kmer_support_fraction>={args.min_selected_read_kmer_support_fraction}"
        )
    if args.max_selected_read_unsupported_kmers is not None:
        read_support_filters += (
            f";read_unsupported_kmers<={args.max_selected_read_unsupported_kmers}"
        )
    if args.max_selected_read_internal_unsupported_base_spans is not None:
        read_support_filters += (
            ";read_internal_unsupported_base_spans<="
            f"{args.max_selected_read_internal_unsupported_base_spans}"
        )
    if args.max_selected_read_longest_unsupported_base_span_bases is not None:
        read_support_filters += (
            ";read_longest_unsupported_base_span_bases<="
            f"{args.max_selected_read_longest_unsupported_base_span_bases}"
        )
    if getattr(args, "selected_read_unsupported_island_trim", "none") != "none":
        read_support_filters += (
            f";read_unsupported_island_trim={args.selected_read_unsupported_island_trim}"
        )
    min_extension_fraction = getattr(
        args,
        "min_selected_terminal_extension_read_kmer_support_fraction",
        None,
    )
    if min_extension_fraction is not None:
        read_support_filters += (
            ";terminal_extension_read_kmer_support_fraction>="
            f"{min_extension_fraction}"
        )
    max_extension_unsupported = getattr(
        args,
        "max_selected_terminal_extension_read_unsupported_kmers",
        None,
    )
    if max_extension_unsupported is not None:
        read_support_filters += (
            ";terminal_extension_read_unsupported_kmers<="
            f"{max_extension_unsupported}"
        )
    if getattr(args, "avoid_selected_terminal_extension_carrier_duplicate", False):
        read_support_filters += ";avoid_terminal_extension_carrier_duplicate"
    if getattr(args, "reject_selected_terminal_extension_carrier_duplicate", False):
        read_support_filters += ";reject_terminal_extension_carrier_duplicate"
    fallback = ""
    if getattr(args, "fallback_no_local_walk_k", None) is not None:
        protein_support = (
            ";fallback_no_local_walk_full_status_protein_support"
            if getattr(
                args,
                "fallback_no_local_walk_require_full_status_protein_support",
                False,
            )
            else ""
        )
        fallback = (
            f";fallback_no_local_walk_k={args.fallback_no_local_walk_k}"
            ";fallback_no_local_walk_seed_pair_support>="
            f"{args.fallback_no_local_walk_min_source_target_seed_pair_support}"
            ";fallback_no_local_walk_source_exact_boundary_pair_support>="
            f"{args.fallback_no_local_walk_min_source_exact_boundary_pair_support}"
            ";fallback_no_local_walk_terminal_gap<="
            f"{args.fallback_no_local_walk_max_terminal_gap_bases}"
            ";fallback_no_local_walk_chained_target_candidate_count>="
            f"{args.fallback_no_local_walk_min_chained_target_candidate_count}"
            ";fallback_no_local_walk_chained_target_overlap>="
            f"{args.fallback_no_local_walk_min_chained_target_overlap_bases}"
            f"{protein_support}"
        )
    return (
        f"walk_k={args.walk_k};unique_local_walk{fallback};"
        f"path_min_edge_count>={args.ready_min_path_edge_count}"
        f"{safe}{boundary}{extension_bases}{added_bases}{terminal_gap_filters}"
        f"{trim}{read_trim}{require_read_trim};"
        f"non_overlapping_source_records{endpoint_filters}"
        f"{read_support_filters}{component_filters}"
    )


def both_safe(left: Segment, right: Segment) -> bool:
    return has_role_text(left.guard_roles, "safe") and has_role_text(right.guard_roles, "safe")


def has_role(row: dict[str, str], role: str) -> bool:
    return has_role_text(row.get("guard_roles", ""), role)


def has_role_text(text: str, role: str) -> bool:
    return role in text.split(";")


def join_roles(rows: list[dict[str, str]]) -> str:
    return join_ordered(
        role
        for row in rows
        for role in row.get("guard_roles", "").split(";")
        if role
    )


def join_ordered(values) -> str:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        for part in str(value).split(";"):
            if part and part not in seen:
                seen.add(part)
                out.append(part)
    return ";".join(out)


def max_group_value(rows: list[dict[str, str]], field: str) -> str:
    values = [parse_int(row.get(field, "0")) for row in rows]
    return str(max(values, default=0))


def min_group_value(rows: list[dict[str, str]], field: str) -> str:
    values = [parse_int(row.get(field, "0")) for row in rows if row.get(field, "") != ""]
    return str(min(values, default=0))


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
    return str(raw).strip().lower() in {"1", "true", "yes", "y"}


def format_float(value: float) -> str:
    return f"{value:.12g}"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_drop_list(path: Path, drops: set[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in sorted(drops):
            handle.write(record + "\n")


def write_fasta_records(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for offset in range(0, len(record.seq), 80):
                handle.write(record.seq[offset : offset + 80] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
