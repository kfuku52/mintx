use std::cell::OnceCell;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap, HashMap, HashSet};
use std::fs::{create_dir_all, File};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use clap::{Args, ValueEnum};
use flate2::read::MultiGzDecoder;

use crate::assembler;
use crate::dna;
use crate::fastx::FastxReader;

const CONTINUOUS_FULL_PROPER_MATE_ADDITIVE_MIN_FRACTIONAL_SUPPORT: u64 = 20_000_000;
const CONTINUOUS_FULL_PROPER_MATE_ADDITIVE_MAX_SOURCE_RECORDS: usize = 1;
const CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_EXTENSION_RAW_SUPPORT: u32 = 4;
const CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_CONTAINER_RAW_SUPPORT: u32 = 32;
const CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_CONTAINER_SUPPORT_RATIO: u32 = 8;
const CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_EXTENSION_SOURCE_RECORDS: usize = 1;
const CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_CONTAINER_SOURCE_RECORDS: usize = 2;
const CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_CONTAINER_FOREIGN_SOURCE_RECORDS: usize = 1;
const CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_SHARED_TERMINAL_BASES: usize = 100;
const CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_EXTENSION_BASES: usize = 50;
const CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_CONTAINER_REMAINDER_BASES: usize = 500;
const CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MAX_BRIDGE_EDGES: usize = 80;
const CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MAX_SINGLETON_EDGES: usize = 31;
const CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MIN_RAW_SUPPORT: u32 = 16;
const CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MIN_ANCHOR_BASES: usize = 800;
const CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MIN_ADDED_BASES: usize = 50;
const CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MAX_ADDED_BASES: usize = 200;
const CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MAX_SECONDARY_OVERHANG_BASES: usize = 16;
const CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES: usize = 50;
const CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_OVERLAP_BASES: usize = 140;
const CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MIN_SUPPORT: u32 = 1;
const CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MIN_KMER_COUNT: u32 = 2;
const CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ADDED_BASES: usize = 100;
const CONTINUOUS_FULL_FINAL_INCUMBENT_LONG_READ_OVERHANG_MIN_READ_LENGTHS: usize = 4;
const CONTINUOUS_FULL_FINAL_INCUMBENT_LONG_READ_OVERHANG_MAX_ADDED_BASES: usize = 300;
const CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ITERATIONS: usize = 4;
const FINAL_LONG_PREFIX_PHASED_OVERHANG_PREFIX_MIN_SUPPORT: u32 = 1;
const FINAL_LONG_PREFIX_PHASED_OVERHANG_SUFFIX_MIN_SUPPORT: u32 = 2;
const FINAL_LONG_PREFIX_PHASED_OVERHANG_MIN_MATE_SUPPORT: u32 = 1;
const FINAL_LONG_PREFIX_PHASED_OVERHANG_MAX_ADDED_BASES: usize = 100;
const FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_PREFIX_MIN_COMPATIBLE_SUPPORT: u32 = 3;
const FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_SUFFIX_MIN_COMPATIBLE_SUPPORT: u32 = 2;
const FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_SUFFIX_MIN_RAW_SUPPORT: u32 = 2;
const FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_MIN_MATE_SUPPORT: u32 = 1;
const FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_MAX_TOTAL_ADDED_BASES: usize = 15;
const FINAL_SELECTED_STRONG_PHASED_OVERHANG_MIN_RAW_SUPPORT: u32 = 2;
const FINAL_SELECTED_STRONG_PHASED_OVERHANG_MIN_COMPATIBLE_SUPPORT: u32 = 2;
const FINAL_SELECTED_STRONG_PHASED_OVERHANG_MIN_MATE_SUPPORT: u32 = 1;
const FINAL_SELECTED_STRONG_PHASED_OVERHANG_MAX_TOTAL_ADDED_BASES: usize = 15;
const FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MIN_UNIQUE_SUPPORT: u64 = 1;
const FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_REQUIRE_SAME_GENE_SOURCE_PATH: bool = true;
const FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MIN_RAW_SUPPORT: u32 = 1;
const FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MIN_COMPATIBLE_SUPPORT: u32 = 3;
const FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MIN_MATE_SUPPORT: u32 = 1;
const FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MAX_TOTAL_ADDED_BASES: usize = 100;
const FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MIN_RAW_SUPPORT: u32 = 1;
const FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MIN_COMPATIBLE_SUPPORT: u32 = 3;
const FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MIN_MATE_SUPPORT: u32 = 1;
const FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MAX_TOTAL_ADDED_BASES: usize = 15;
const FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MAX_ROUNDS: usize = 2;
const FINAL_SAME_PROVENANCE_NEAR_CONTAINMENT_MIN_OVERLAP_BASES: usize = 100;
const FINAL_SAME_PROVENANCE_NEAR_CONTAINMENT_MAX_ADDED_EACH_SIDE: usize = 4;
const FINAL_SAME_PROVENANCE_NEAR_CONTAINMENT_MIN_RECIPROCAL_OVERLAP_PERCENT: usize = 98;
const FINAL_CROSS_ISOFORM_INTERNAL_COMPLETION_MIN_RAW_SUPPORT: u32 = 40;
const FINAL_CROSS_ISOFORM_INTERNAL_COMPLETION_MAX_ADDED_BASES: usize = 25;
const FINAL_CROSS_ISOFORM_INTERNAL_COMPLETION_MIN_KMER_JACCARD_PERMILLE: usize = 985;
const FINAL_CROSS_ISOFORM_INTERNAL_COMPLETION_MAX_FINAL_GENE_RECORDS: usize = 2;
const FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_RAW_SUPPORT: u32 = 40;
const FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_ADDED_BASES: usize = 26;
const FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MAX_ADDED_READ_LENGTHS: usize = 5;
const FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_KMER_JACCARD_PERMILLE: usize = 900;
const FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MAX_NESTED_DELTA_BASES: usize = 31;
const FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_CORROBORATOR_SUPPORT_PERCENT: u64 = 100;
const FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MAX_FINAL_GENE_RECORDS: usize = 2;
const FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_RAW_SUPPORT: u32 = 100;
const FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_FAMILY_SUPPORT_PERCENT: u64 = 90;
const FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_EDGE_PAIR_SUPPORT: u64 = 10;
const FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_KMER_JACCARD_PERMILLE: usize = 980;
const FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_FINAL_GENE_RECORDS: usize = 4;
const FINAL_BRIDGE_RECTANGLE_COMPLETION_MAX_FINAL_GENE_RECORDS: usize = 12;
const FINAL_BRIDGE_RECTANGLE_COMPLETION_MAX_INCUMBENT_LENGTH_PERCENT: u64 = 50;
const FINAL_MISSING_GENE_RECTANGLE_COMPLETION_MIN_RAW_SUPPORT: u32 = 50;
const FINAL_MISSING_GENE_RECTANGLE_COMPLETION_MIN_EDGE_PAIR_SUPPORT: u64 = 10;
const FINAL_FOREIGN_SPLIT_RECTANGLE_MIN_RAW_SUPPORT: u32 = 150;
const FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MIN_RAW_PERCENT: u64 = 90;
const FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MIN_FRACTIONAL_PERCENT: u64 = 85;
const FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MIN_EDGE_RAW_PERCENT: u64 = 4;
const FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MAX_SOURCE_TARGET_JACCARD_PERMILLE: usize = 50;
const FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_FINAL_GENE_RECORDS: usize = 2;
const FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MIN_FAMILY_SUPPORT_PERCENT: u64 = 90;
const FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MIN_EDGE_PAIR_SUPPORT: u64 = 10;
const FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MIN_KMER_JACCARD_PERMILLE: usize = 975;
const FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MAX_INCUMBENT_LENGTH_PERCENT: u64 = 50;
const FINAL_FOREIGN_FAMILY_LEADER_MIN_RAW_SUPPORT: u32 = 100;
const FINAL_FOREIGN_FAMILY_LEADER_MIN_ADDED_BASES: usize = 1_000;
const FINAL_FOREIGN_FAMILY_LEADER_MAX_INCUMBENT_LENGTH_PERCENT: u64 = 50;
const FINAL_FOREIGN_FAMILY_LEADER_MAX_BRIDGE_RECORDS: usize = 2;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MIN_FRACTIONAL_SUPPORT: u64 =
    15_000_000;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MAX_FRACTIONAL_SUPPORT: u64 =
    CONTINUOUS_FULL_PROPER_MATE_ADDITIVE_MIN_FRACTIONAL_SUPPORT;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_SOURCE_RECORDS: usize = 1;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MAX_FOREIGN_SOURCES: usize = 0;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MAX_ADDED_BASES: usize = 31;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MIN_CORROBORATING_SUPPORT_PERCENT:
    u64 = 95;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MIN_CORROBORATING_CANDIDATES: usize =
    1;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MIN_CORROBORATING_SOURCE_PATHS:
    usize = 2;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_MIN_FRACTIONAL_SUPPORT: u64 = 30_000_000;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_SOURCE_RECORDS: usize = 2;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_MIN_CORROBORATING_SUPPORT_PERCENT: u64 = 95;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_MIN_CORROBORATING_CANDIDATES: usize = 2;
const CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_MIN_CORROBORATING_SOURCE_PATHS: usize = 2;

const DETAIL_FIELDS: &[&str] = &[
    "pack_id",
    "output_gene",
    "pack_record_count",
    "pack_records",
    "effective_pack_record_count",
    "effective_pack_records",
    "dropped_shared_records",
    "selected_pack_max_prior_kmer_jaccard",
    "record_pairs",
    "linked_record_pairs",
    "linked_record_pair_fraction",
    "total_pair_link_reads",
    "external_pair_link_reads",
    "internal_pair_link_fraction",
    "min_pair_link_reads",
    "max_pair_link_reads",
    "mean_pair_link_reads",
    "mean_record_anchor_reads",
    "min_record_anchor_reads",
    "group_unique_kmers_sum",
    "group_unique_kmers_min",
    "core_record_count",
    "core_records",
    "variable_record_count",
    "variable_records",
    "contained_record_pairs",
    "terminal_overlap_edges",
    "max_terminal_overlap_bases",
    "max_overlap_path_records",
    "overlap_path_fraction",
    "stitch_member_count",
    "selection_score",
    "score",
    "status",
];

const SUMMARY_FIELDS: &[&str] = &[
    "stitch_preset",
    "input_records",
    "output_records",
    "groups",
    "candidate_packs",
    "selected_packs",
    "groups_with_selected_packs",
    "duplicate_sequence_packs",
    "mean_selected_pack_records",
    "mean_selected_total_pair_link_reads",
    "mean_selected_min_pair_link_reads",
    "max_selected_union_records",
    "max_selected_max_size_packs",
    "max_selected_pack_kmer_jaccard",
    "selected_pack_kmer_jaccard_filtered",
    "stitch_selected_packs",
    "min_selected_pack_stitch_links",
    "min_selected_pack_stitch_overlap_edges",
    "stitched_pack_records",
    "stitched_pack_members",
    "selected_pack_stitch_overlap_filtered",
    "unique_kmer_sum_penalty",
    "min_pack_overlap_bases",
    "overlap_path_score_bonus",
    "containment_score_bonus",
    "external_link_penalty",
    "internal_link_fraction_bonus",
    "core_records_per_group",
    "core_record_score_bonus",
    "target_variable_records",
    "variable_target_penalty",
    "candidate_core_records_per_group",
    "candidate_core_min_fraction",
    "drop_selected_shared_records",
    "min_effective_pack_records",
    "selected_shared_records_dropped",
    "suppress_packed_source_records",
    "suppressed_source_records",
    "spacer_bases",
    "emit_exact_overlap_paths",
    "exact_path_min_overlap_bases",
    "min_exact_path_records",
    "max_exact_paths_per_group",
    "exact_overlap_path_records",
    "exact_overlap_path_members",
    "emit_read_thread_paths",
    "read_thread_anchor_bases",
    "observed_read_length",
    "read_thread_anchor_adaptive",
    "read_thread_min_support",
    "read_thread_max_connector_bases",
    "max_read_thread_paths_per_group",
    "read_thread_candidate_edges",
    "read_thread_supported_edges",
    "read_thread_short_overlap_edges",
    "read_thread_insertion_edges",
    "read_thread_path_records",
    "read_thread_path_members",
    "extend_materialized_path_terminals",
    "terminal_extension_max_bases",
    "terminal_extension_min_support",
    "terminal_extended_paths",
    "terminal_prefix_added_bases",
    "terminal_suffix_added_bases",
    "high_error_terminal_extension",
    "residual_select_materialized_paths",
    "max_materialized_paths_per_group",
    "materialized_paths_only",
    "residual_materialized_candidates",
    "residual_materialized_selected",
    "residual_materialized_suppressed",
    "residual_source_records_suppressed",
    "residual_pack_records_suppressed",
    "component_spanning_candidates_enabled",
    "component_spanning_min_count",
    "component_spanning_max_bridge_edges",
    "component_spanning_beam_width",
    "component_spanning_max_bridges_per_pair",
    "component_spanning_max_paths",
    "component_spanning_distinct_read_kmers",
    "component_spanning_solid_read_kmers",
    "component_spanning_endpoint_pairs",
    "component_spanning_bridge_records",
    "component_spanning_read_unitigs_enabled",
    "component_spanning_read_unitig_min_len",
    "component_spanning_read_unitigs",
    "component_spanning_singleton_terminal_walk",
    "component_spanning_singleton_terminal_max_edges",
    "component_spanning_singleton_terminal_max_bases",
    "component_spanning_singleton_terminal_extended_candidates",
    "component_spanning_singleton_terminal_prefix_bases",
    "component_spanning_singleton_terminal_suffix_bases",
    "component_spanning_terminal_source_rejoin",
    "component_spanning_terminal_source_rejoin_min_support_gain",
    "component_spanning_terminal_source_rejoined_candidates",
    "component_spanning_terminal_source_rejoin_prefix_bases",
    "component_spanning_terminal_source_rejoin_suffix_bases",
    "component_spanning_completed_paths",
    "component_spanning_productive_starts",
    "component_spanning_path_cap_rebalanced",
    "component_spanning_candidate_paths",
    "component_spanning_selection_requested",
    "component_spanning_selection_applied",
    "component_spanning_selection_min_read_length",
    "component_spanning_selection_candidate_min_kmer_count",
    "component_spanning_selection_incumbent_max_low_count_kmers",
    "component_spanning_selection_max_paths_per_group",
    "component_spanning_selection_incumbents",
    "component_spanning_selection_incumbents_filtered",
    "component_spanning_selection_candidates_filtered",
    "component_spanning_selection_groups",
    "component_spanning_selection_selected_incumbents",
    "component_spanning_selection_selected_candidates",
    "component_spanning_selection_missing_gene_family_min_kmer_count",
    "component_spanning_selection_missing_gene_family_min_raw_support",
    "component_spanning_selection_missing_gene_family_max_fractional_support_exclusive",
    "component_spanning_selection_missing_gene_family_min_candidates",
    "component_spanning_selection_missing_gene_family_max_foreign_sources",
    "component_spanning_selection_missing_gene_family_raw_leader_min_central_support_percent",
    "component_spanning_selection_missing_gene_family_structural_groups",
    "component_spanning_selection_missing_gene_family_eligible_groups",
    "component_spanning_selection_missing_gene_family_eligible_candidates",
    "component_spanning_selection_missing_gene_family_raw_leader_records",
    "component_spanning_selection_missing_gene_family_central_leader_records",
    "component_spanning_selection_missing_gene_family_selected_records",
    "component_spanning_selection_undercovered_gene_family_min_kmer_count",
    "component_spanning_selection_undercovered_gene_family_min_family_raw_support",
    "component_spanning_selection_undercovered_gene_family_min_selected_raw_support",
    "component_spanning_selection_undercovered_gene_family_max_fractional_support_exclusive",
    "component_spanning_selection_undercovered_gene_family_min_candidates",
    "component_spanning_selection_undercovered_gene_family_max_foreign_sources",
    "component_spanning_selection_undercovered_gene_family_native_source_records",
    "component_spanning_selection_undercovered_gene_family_min_novel_kmers",
    "component_spanning_selection_undercovered_gene_family_general_min_novel_kmers",
    "component_spanning_selection_undercovered_gene_family_moderate_max_bridge_records",
    "component_spanning_selection_undercovered_gene_family_moderate_min_read_unitig_records",
    "component_spanning_selection_undercovered_gene_family_structural_groups",
    "component_spanning_selection_undercovered_gene_family_eligible_groups",
    "component_spanning_selection_undercovered_gene_family_eligible_candidates",
    "component_spanning_selection_undercovered_gene_family_novel_leader_records",
    "component_spanning_selection_undercovered_gene_family_selected_records",
    "component_spanning_cross_group_rescue",
    "component_spanning_cross_group_rescue_min_explained_percent",
    "component_spanning_cross_group_rescue_max_low_count_kmers",
    "component_spanning_cross_group_rescue_min_candidate_bases",
    "component_spanning_cross_group_rescue_min_anchor_record_bases",
    "component_spanning_cross_group_rescue_candidates",
    "component_spanning_cross_group_rescue_explained_records",
    "component_spanning_cross_group_rescue_added_bases",
    "component_spanning_proper_mate_selection",
    "component_spanning_proper_mate_additive",
    "component_spanning_proper_mate_additive_min_fractional_support",
    "component_spanning_proper_mate_additive_max_source_records",
    "component_spanning_proper_mate_additive_filtered_candidates",
    "component_spanning_proper_mate_additive_records",
    "component_spanning_proper_mate_singleton_tip_variants",
    "component_spanning_proper_mate_singleton_tip_redundant_filtered_records",
    "component_spanning_proper_mate_singleton_tip_records",
    "component_spanning_proper_mate_second_order_singleton_rejoins",
    "component_spanning_proper_mate_second_order_min_extension_raw_support",
    "component_spanning_proper_mate_second_order_min_container_raw_support",
    "component_spanning_proper_mate_second_order_min_container_support_ratio",
    "component_spanning_proper_mate_second_order_extension_source_records",
    "component_spanning_proper_mate_second_order_container_source_records",
    "component_spanning_proper_mate_second_order_container_foreign_source_records",
    "component_spanning_proper_mate_second_order_min_shared_terminal_bases",
    "component_spanning_proper_mate_second_order_min_extension_bases",
    "component_spanning_proper_mate_second_order_min_container_remainder_bases",
    "component_spanning_proper_mate_second_order_max_bridge_edges",
    "component_spanning_proper_mate_second_order_max_singleton_edges",
    "component_spanning_proper_mate_second_order_extension_candidates",
    "component_spanning_proper_mate_second_order_eligible_pairs",
    "component_spanning_proper_mate_second_order_accepted_rejoins",
    "component_spanning_proper_mate_second_order_records",
    "component_spanning_proper_mate_second_order_redundant_filtered_records",
    "component_spanning_final_candidate_terminal_replacements",
    "component_spanning_final_candidate_terminal_min_raw_support",
    "component_spanning_final_candidate_terminal_min_anchor_bases",
    "component_spanning_final_candidate_terminal_min_added_bases",
    "component_spanning_final_candidate_terminal_max_added_bases",
    "component_spanning_final_candidate_terminal_max_secondary_overhang_bases",
    "component_spanning_final_candidate_terminal_eligible_candidates",
    "component_spanning_final_candidate_terminal_replaced_records",
    "component_spanning_final_candidate_terminal_redundant_filtered_records",
    "component_spanning_final_candidate_terminal_prefix_bases",
    "component_spanning_final_candidate_terminal_suffix_bases",
    "component_spanning_final_incumbent_read_overhangs",
    "component_spanning_final_incumbent_read_overhang_anchor_bases",
    "component_spanning_final_incumbent_read_overhang_max_overlap_bases",
    "component_spanning_final_incumbent_read_overhang_min_support",
    "component_spanning_final_incumbent_read_overhang_min_kmer_count",
    "component_spanning_final_incumbent_read_overhang_max_added_bases",
    "component_spanning_final_incumbent_read_overhang_max_iterations",
    "component_spanning_final_incumbent_short_mate_read_overhangs",
    "component_spanning_final_incumbent_long_read_overhangs",
    "component_spanning_final_incumbent_long_read_overhang_min_read_lengths",
    "component_spanning_final_incumbent_long_read_overhang_max_added_bases",
    "component_spanning_final_incumbent_read_overhang_min_record_bases",
    "component_spanning_final_incumbent_read_overhang_scan_passes",
    "component_spanning_final_incumbent_read_overhang_eligible_records",
    "component_spanning_final_incumbent_read_overhang_short_eligible_records",
    "component_spanning_final_incumbent_read_overhang_short_mate_activated_records",
    "component_spanning_final_incumbent_read_overhang_long_eligible_records",
    "component_spanning_final_incumbent_read_overhang_long_chain_records",
    "component_spanning_final_incumbent_read_overhang_long_chain_extra_prefix_bases",
    "component_spanning_final_incumbent_read_overhang_long_chain_extra_suffix_bases",
    "component_spanning_final_incumbent_read_overhang_extended_records",
    "component_spanning_final_incumbent_read_overhang_prefix_bases",
    "component_spanning_final_incumbent_read_overhang_suffix_bases",
    "component_spanning_proper_mate_singleton_tip_source1_short_ladders",
    "component_spanning_proper_mate_singleton_tip_source1_short_min_fractional_support",
    "component_spanning_proper_mate_singleton_tip_source1_short_max_fractional_support_exclusive",
    "component_spanning_proper_mate_singleton_tip_source1_short_source_records",
    "component_spanning_proper_mate_singleton_tip_source1_short_max_foreign_sources",
    "component_spanning_proper_mate_singleton_tip_source1_short_max_added_bases",
    "component_spanning_proper_mate_singleton_tip_source1_short_min_corroborating_support_percent",
    "component_spanning_proper_mate_singleton_tip_source1_short_min_corroborating_candidates",
    "component_spanning_proper_mate_singleton_tip_source1_short_min_corroborating_source_paths",
    "component_spanning_proper_mate_singleton_tip_source1_short_candidate_variants",
    "component_spanning_proper_mate_singleton_tip_source1_short_accepted_variants",
    "component_spanning_proper_mate_singleton_tip_source1_short_records",
    "component_spanning_proper_mate_singleton_tip_source2_ladders",
    "component_spanning_proper_mate_singleton_tip_source2_min_fractional_support",
    "component_spanning_proper_mate_singleton_tip_source2_source_records",
    "component_spanning_proper_mate_singleton_tip_source2_min_corroborating_support_percent",
    "component_spanning_proper_mate_singleton_tip_source2_min_corroborating_candidates",
    "component_spanning_proper_mate_singleton_tip_source2_min_corroborating_source_paths",
    "component_spanning_proper_mate_singleton_tip_source2_candidate_variants",
    "component_spanning_proper_mate_singleton_tip_source2_accepted_variants",
    "component_spanning_proper_mate_singleton_tip_source2_records",
    "component_spanning_final_incumbent_dominant_terminal_variants",
    "component_spanning_final_incumbent_dominant_terminal_min_bases",
    "component_spanning_final_incumbent_dominant_terminal_max_bases",
    "component_spanning_final_incumbent_dominant_terminal_short_opposite_min_k",
    "component_spanning_final_incumbent_dominant_terminal_short_opposite_max_bases",
    "component_spanning_final_incumbent_dominant_terminal_short_opposite_candidates",
    "component_spanning_final_incumbent_dominant_terminal_short_opposite_replaced_records",
    "component_spanning_final_incumbent_dominant_terminal_short_opposite_redundant_filtered_records",
    "component_spanning_final_incumbent_dominant_terminal_long_prefix_min_bases",
    "component_spanning_final_incumbent_dominant_terminal_long_prefix_max_bases",
    "component_spanning_final_incumbent_dominant_terminal_long_prefix_min_source_read_lengths",
    "component_spanning_final_incumbent_dominant_terminal_long_prefix_max_opposite_bases",
    "component_spanning_final_incumbent_dominant_terminal_long_prefix_candidates",
    "component_spanning_final_incumbent_dominant_terminal_long_prefix_replaced_records",
    "component_spanning_final_incumbent_dominant_terminal_long_prefix_redundant_filtered_records",
    "component_spanning_final_long_prefix_phased_overhang_anchor_bases",
    "component_spanning_final_long_prefix_phased_overhang_prefix_min_support",
    "component_spanning_final_long_prefix_phased_overhang_suffix_min_support",
    "component_spanning_final_long_prefix_phased_overhang_min_mate_support",
    "component_spanning_final_long_prefix_phased_overhang_max_added_bases",
    "component_spanning_final_long_prefix_phased_overhang_eligible_records",
    "component_spanning_final_long_prefix_phased_overhang_candidate_sides",
    "component_spanning_final_long_prefix_phased_overhang_replaced_records",
    "component_spanning_final_long_prefix_phased_overhang_redundant_filtered_records",
    "component_spanning_final_long_prefix_phased_overhang_prefix_bases",
    "component_spanning_final_long_prefix_phased_overhang_suffix_bases",
    "component_spanning_final_selected_two_sided_phased_overhang_anchor_bases",
    "component_spanning_final_selected_two_sided_phased_overhang_prefix_min_compatible_support",
    "component_spanning_final_selected_two_sided_phased_overhang_suffix_min_compatible_support",
    "component_spanning_final_selected_two_sided_phased_overhang_suffix_min_raw_support",
    "component_spanning_final_selected_two_sided_phased_overhang_min_mate_support",
    "component_spanning_final_selected_two_sided_phased_overhang_max_total_added_bases",
    "component_spanning_final_selected_two_sided_phased_overhang_eligible_records",
    "component_spanning_final_selected_two_sided_phased_overhang_candidate_records",
    "component_spanning_final_selected_two_sided_phased_overhang_replaced_records",
    "component_spanning_final_selected_two_sided_phased_overhang_redundant_filtered_records",
    "component_spanning_final_selected_two_sided_phased_overhang_prefix_bases",
    "component_spanning_final_selected_two_sided_phased_overhang_suffix_bases",
    "component_spanning_final_selected_strong_phased_overhang_min_raw_support",
    "component_spanning_final_selected_strong_phased_overhang_min_compatible_support",
    "component_spanning_final_selected_strong_phased_overhang_min_mate_support",
    "component_spanning_final_selected_strong_phased_overhang_max_total_added_bases",
    "component_spanning_final_selected_strong_phased_overhang_candidate_records",
    "component_spanning_final_selected_strong_phased_overhang_replaced_records",
    "component_spanning_final_selected_strong_phased_overhang_redundant_filtered_records",
    "component_spanning_final_selected_strong_phased_overhang_prefix_bases",
    "component_spanning_final_selected_strong_phased_overhang_suffix_bases",
    "component_spanning_final_proper_mate_unique_phased_overhang_min_unique_support",
    "component_spanning_final_proper_mate_unique_phased_overhang_require_same_gene_source_path",
    "component_spanning_final_proper_mate_unique_phased_overhang_min_raw_support",
    "component_spanning_final_proper_mate_unique_phased_overhang_min_compatible_support",
    "component_spanning_final_proper_mate_unique_phased_overhang_min_mate_support",
    "component_spanning_final_proper_mate_unique_phased_overhang_max_total_added_bases",
    "component_spanning_final_proper_mate_unique_phased_overhang_eligible_records",
    "component_spanning_final_proper_mate_unique_phased_overhang_candidate_records",
    "component_spanning_final_proper_mate_unique_phased_overhang_replaced_records",
    "component_spanning_final_proper_mate_unique_phased_overhang_redundant_filtered_records",
    "component_spanning_final_proper_mate_unique_phased_overhang_prefix_bases",
    "component_spanning_final_proper_mate_unique_phased_overhang_suffix_bases",
    "component_spanning_final_transformed_nested_phased_overhang_min_raw_support",
    "component_spanning_final_transformed_nested_phased_overhang_min_compatible_support",
    "component_spanning_final_transformed_nested_phased_overhang_min_mate_support",
    "component_spanning_final_transformed_nested_phased_overhang_max_total_added_bases",
    "component_spanning_final_transformed_nested_phased_overhang_eligible_records",
    "component_spanning_final_transformed_nested_phased_overhang_candidate_records",
    "component_spanning_final_transformed_nested_phased_overhang_replaced_records",
    "component_spanning_final_transformed_nested_phased_overhang_redundant_filtered_records",
    "component_spanning_final_transformed_nested_phased_overhang_prefix_bases",
    "component_spanning_final_transformed_nested_phased_overhang_suffix_bases",
    "component_spanning_final_transformed_nested_phased_overhang_max_rounds",
    "component_spanning_final_transformed_nested_phased_overhang_scan_passes",
    "component_spanning_final_transformed_nested_phased_overhang_second_round_candidate_records",
    "component_spanning_final_transformed_nested_phased_overhang_second_round_replaced_records",
    "component_spanning_final_transformed_nested_phased_overhang_second_round_redundant_filtered_records",
    "component_spanning_final_transformed_nested_phased_overhang_second_round_prefix_bases",
    "component_spanning_final_transformed_nested_phased_overhang_second_round_suffix_bases",
    "component_spanning_final_same_provenance_near_containment_min_overlap_bases",
    "component_spanning_final_same_provenance_near_containment_max_added_each_side",
    "component_spanning_final_same_provenance_near_containment_min_reciprocal_overlap_percent",
    "component_spanning_final_same_provenance_near_containment_candidate_records",
    "component_spanning_final_same_provenance_near_containment_added_records",
    "component_spanning_final_same_provenance_near_containment_novel_bases",
    "component_spanning_final_cross_isoform_internal_completion_min_raw_support",
    "component_spanning_final_cross_isoform_internal_completion_max_added_bases",
    "component_spanning_final_cross_isoform_internal_completion_min_kmer_jaccard_permille",
    "component_spanning_final_cross_isoform_internal_completion_max_final_gene_records",
    "component_spanning_final_cross_isoform_internal_completion_structural_candidates",
    "component_spanning_final_cross_isoform_internal_completion_family_dominated_candidates",
    "component_spanning_final_cross_isoform_internal_completion_eligible_candidates",
    "component_spanning_final_cross_isoform_internal_completion_added_records",
    "component_spanning_final_cross_isoform_internal_completion_added_bases",
    "component_spanning_final_cross_source_nested_internal_completion_min_raw_support",
    "component_spanning_final_cross_source_nested_internal_completion_min_added_bases",
    "component_spanning_final_cross_source_nested_internal_completion_max_added_read_lengths",
    "component_spanning_final_cross_source_nested_internal_completion_min_kmer_jaccard_permille",
    "component_spanning_final_cross_source_nested_internal_completion_max_nested_delta_bases",
    "component_spanning_final_cross_source_nested_internal_completion_min_corroborator_support_percent",
    "component_spanning_final_cross_source_nested_internal_completion_max_final_gene_records",
    "component_spanning_final_cross_source_nested_internal_completion_structural_candidates",
    "component_spanning_final_cross_source_nested_internal_completion_corroborated_candidates",
    "component_spanning_final_cross_source_nested_internal_completion_replaced_records",
    "component_spanning_final_cross_source_nested_internal_completion_added_bases",
    "component_spanning_final_bridge_rectangle_completion_min_raw_support",
    "component_spanning_final_bridge_rectangle_completion_min_family_support_percent",
    "component_spanning_final_bridge_rectangle_completion_min_edge_pair_support",
    "component_spanning_final_bridge_rectangle_completion_min_kmer_jaccard_permille",
    "component_spanning_final_bridge_rectangle_completion_min_final_gene_records",
    "component_spanning_final_bridge_rectangle_completion_max_final_gene_records",
    "component_spanning_final_bridge_rectangle_completion_max_incumbent_length_percent",
    "component_spanning_final_bridge_rectangle_completion_structural_families",
    "component_spanning_final_bridge_rectangle_completion_complete_rectangles",
    "component_spanning_final_bridge_rectangle_completion_missing_cell_candidates",
    "component_spanning_final_bridge_rectangle_completion_corroborated_candidates",
    "component_spanning_final_bridge_rectangle_completion_added_records",
    "component_spanning_final_bridge_rectangle_completion_added_bases",
    "component_spanning_final_missing_gene_rectangle_completion_min_raw_support",
    "component_spanning_final_missing_gene_rectangle_completion_min_edge_pair_support",
    "component_spanning_final_missing_gene_rectangle_completion_structural_groups",
    "component_spanning_final_missing_gene_rectangle_completion_complete_rectangles",
    "component_spanning_final_missing_gene_rectangle_completion_one_source_candidates",
    "component_spanning_final_missing_gene_rectangle_completion_corroborated_candidates",
    "component_spanning_final_missing_gene_rectangle_completion_added_records",
    "component_spanning_final_missing_gene_rectangle_completion_added_bases",
    "component_spanning_final_foreign_split_rectangle_min_raw_support",
    "component_spanning_final_foreign_split_rectangle_all_missing_min_raw_percent",
    "component_spanning_final_foreign_split_rectangle_all_missing_min_fractional_percent",
    "component_spanning_final_foreign_split_rectangle_all_missing_min_edge_raw_percent",
    "component_spanning_final_foreign_split_rectangle_all_missing_max_source_target_jaccard_permille",
    "component_spanning_final_foreign_split_rectangle_all_missing_final_gene_records",
    "component_spanning_final_foreign_split_rectangle_single_min_family_support_percent",
    "component_spanning_final_foreign_split_rectangle_single_min_edge_pair_support",
    "component_spanning_final_foreign_split_rectangle_single_min_kmer_jaccard_permille",
    "component_spanning_final_foreign_split_rectangle_single_max_incumbent_length_percent",
    "component_spanning_final_foreign_split_rectangle_structural_families",
    "component_spanning_final_foreign_split_rectangle_complete_rectangles",
    "component_spanning_final_foreign_split_rectangle_retained_source_families",
    "component_spanning_final_foreign_split_rectangle_all_missing_families",
    "component_spanning_final_foreign_split_rectangle_single_missing_candidates",
    "component_spanning_final_foreign_split_rectangle_corroborated_candidates",
    "component_spanning_final_foreign_split_rectangle_added_records",
    "component_spanning_final_foreign_split_rectangle_added_bases",
    "component_spanning_final_foreign_family_leader_min_raw_support",
    "component_spanning_final_foreign_family_leader_min_added_bases",
    "component_spanning_final_foreign_family_leader_max_incumbent_length_percent",
    "component_spanning_final_foreign_family_leader_max_bridge_records",
    "component_spanning_final_foreign_family_leader_structural_candidates",
    "component_spanning_final_foreign_family_leader_families",
    "component_spanning_final_foreign_family_leader_unique_pareto_leaders",
    "component_spanning_final_foreign_family_leader_retained_source_leaders",
    "component_spanning_final_foreign_family_leader_corroborated_candidates",
    "component_spanning_final_foreign_family_leader_added_records",
    "component_spanning_final_foreign_family_leader_added_bases",
    "component_spanning_final_incumbent_dominant_terminal_long_candidates",
    "component_spanning_final_incumbent_dominant_terminal_long_family_groups",
    "component_spanning_final_incumbent_dominant_terminal_long_family_filtered_candidates",
    "component_spanning_final_incumbent_dominant_terminal_long_family_records",
    "component_spanning_final_incumbent_dominant_terminal_records",
    "component_spanning_final_incumbent_dominant_terminal_redundant_filtered_records",
    "component_spanning_final_incumbent_dominant_terminal_prefix_bases",
    "component_spanning_final_incumbent_dominant_terminal_suffix_bases",
    "component_spanning_proper_mate_rank_mode",
    "component_spanning_proper_mate_fractional_scale",
    "component_spanning_proper_mate_mapped_pairs",
    "component_spanning_proper_mate_ambiguous_pairs",
    "component_spanning_proper_mate_equivalence_classes",
    "component_spanning_proper_mate_equivalence_class_pair_credits",
    "component_spanning_proper_mate_max_gene_candidates_per_pair",
    "component_spanning_proper_mate_min_span",
    "component_spanning_proper_mate_max_span",
    "component_spanning_proper_mate_min_support",
    "component_spanning_proper_mate_max_paths_per_group",
    "component_spanning_proper_mate_max_paths_per_fragment_pattern",
    "component_spanning_proper_mate_fragment_pattern_filtered_candidates",
    "component_spanning_proper_mate_fragment_pattern_subset_compaction",
    "component_spanning_proper_mate_fragment_pattern_subset_max_native_sources",
    "component_spanning_proper_mate_fragment_pattern_subset_filtered_candidates",
    "component_spanning_proper_mate_max_foreign_sources",
    "component_spanning_proper_mate_boundary_min_novel_kmers",
    "component_spanning_proper_mate_terminal_signature_anchor_bases",
    "component_spanning_proper_mate_max_paths_per_terminal_signature",
    "component_spanning_proper_mate_terminal_signature_filtered_candidates",
    "component_spanning_proper_mate_terminal_containment_min_support_ratio",
    "component_spanning_proper_mate_terminal_containment_filtered_candidates",
    "component_spanning_proper_mate_multi_terminal_containment_min_containers",
    "component_spanning_proper_mate_multi_terminal_containment_min_raw_support_percent",
    "component_spanning_proper_mate_multi_terminal_containment_min_fractional_support_percent",
    "component_spanning_proper_mate_multi_terminal_containment_filtered_candidates",
    "component_spanning_proper_mate_multi_internal_containment_min_containers",
    "component_spanning_proper_mate_multi_internal_containment_min_raw_support_percent",
    "component_spanning_proper_mate_multi_internal_containment_min_fractional_support_percent",
    "component_spanning_proper_mate_multi_internal_containment_filtered_candidates",
    "component_spanning_proper_mate_path_kmer_dominance_min_coverers",
    "component_spanning_proper_mate_path_kmer_dominance_min_raw_support_percent",
    "component_spanning_proper_mate_path_kmer_dominance_min_fractional_support_percent",
    "component_spanning_proper_mate_path_kmer_dominance_filtered_candidates",
    "component_spanning_proper_mate_fragment_equivalent_containment_min_coverers",
    "component_spanning_proper_mate_fragment_equivalent_containment_min_raw_support_percent",
    "component_spanning_proper_mate_fragment_equivalent_containment_min_fractional_support_percent",
    "component_spanning_proper_mate_fragment_equivalent_containment_max_coverer_added_bases",
    "component_spanning_proper_mate_fragment_equivalent_containment_max_residual_pair_support",
    "component_spanning_proper_mate_fragment_equivalent_containment_filtered_candidates",
    "component_spanning_proper_mate_fragment_equivalent_containment_residual_protected_candidates",
    "component_spanning_final_containment_min_coverers",
    "component_spanning_final_containment_max_coverer_added_bases",
    "component_spanning_final_containment_filtered_records",
    "component_spanning_final_path_kmer_containment_min_coverers",
    "component_spanning_final_path_kmer_containment_very_low_confidence_fractional_per_raw_percent",
    "component_spanning_final_path_kmer_containment_very_low_confidence_max_family_units",
    "component_spanning_final_path_kmer_containment_low_confidence_fractional_per_raw_percent",
    "component_spanning_final_path_kmer_containment_low_confidence_max_family_units",
    "component_spanning_final_path_kmer_containment_high_confidence_max_length_delta",
    "component_spanning_final_path_kmer_containment_backup_terminal_min_separation_bases",
    "component_spanning_final_path_kmer_containment_very_low_confidence_families",
    "component_spanning_final_path_kmer_containment_low_confidence_families",
    "component_spanning_final_path_kmer_containment_backup_records",
    "component_spanning_final_path_kmer_containment_terminal_signature_filtered_records",
    "component_spanning_final_path_kmer_containment_filtered_records",
    "component_spanning_final_fragment_pattern_min_residual_pair_support",
    "component_spanning_final_fragment_pattern_selection_mode",
    "component_spanning_final_fragment_pattern_likelihood_penalty_milli",
    "component_spanning_final_fragment_pattern_likelihood_min_single_cover_milli",
    "component_spanning_final_fragment_pattern_continuous_cover_reference_penalty_milli",
    "component_spanning_final_fragment_pattern_continuous_cover_max_added_bases",
    "component_spanning_final_fragment_pattern_continuous_cover_unconditional_max_added_bases",
    "component_spanning_final_fragment_pattern_continuous_cover_min_incompatible_support_percent",
    "component_spanning_final_fragment_pattern_select_materialized_paths",
    "component_spanning_final_fragment_pattern_protection_mode",
    "component_spanning_final_fragment_pattern_adaptive_source_path_min_families",
    "component_spanning_final_fragment_pattern_adaptive_source_path_min_rescue_members",
    "component_spanning_final_fragment_pattern_adaptive_source_path_max_protected_foreign_members",
    "component_spanning_final_fragment_pattern_adaptive_source_path_max_rescue_length_delta_bases",
    "component_spanning_final_fragment_pattern_protected_longest_proper_units",
    "component_spanning_final_fragment_pattern_protected_length_slack_bases",
    "component_spanning_final_fragment_pattern_protected_length_cluster_separation_bases",
    "component_spanning_final_source_path_representative_mode",
    "component_spanning_final_source_path_min_novel_kmers",
    "component_spanning_final_source_path_length_cluster_separation_bases",
    "component_spanning_final_source_path_groups",
    "component_spanning_final_source_path_retained_units",
    "component_spanning_final_source_path_filtered_records",
    "component_spanning_final_fragment_pattern_index_markers",
    "component_spanning_final_fragment_pattern_mapped_pairs",
    "component_spanning_final_fragment_pattern_equivalence_classes",
    "component_spanning_final_fragment_pattern_adaptive_source_path_genes",
    "component_spanning_final_fragment_pattern_adaptive_source_path_nonexpansion_fallback_genes",
    "component_spanning_final_fragment_pattern_retained_proper_units",
    "component_spanning_final_fragment_pattern_single_cover_rescued_units",
    "component_spanning_final_fragment_pattern_single_cover_rescued_records",
    "component_spanning_final_fragment_pattern_continuous_cover_reference_records",
    "component_spanning_final_fragment_pattern_continuous_cover_rescued_records",
    "component_spanning_final_fragment_pattern_continuous_cover_dominated_selected_records",
    "component_spanning_final_fragment_pattern_continuous_cover_foreign_source_protected_records",
    "component_spanning_final_fragment_pattern_continuous_cover_phased_protected_records",
    "component_spanning_final_fragment_pattern_continuous_cover_support_protected_records",
    "component_spanning_final_fragment_pattern_materialized_filtered_records",
    "component_spanning_final_fragment_pattern_filtered_records",
    "component_spanning_final_evidence_budget_min_genes",
    "component_spanning_final_evidence_budget_max_records_per_gene",
    "component_spanning_final_evidence_budget_support_factor_percent",
    "component_spanning_final_evidence_budget_target_records_per_gene_percent",
    "component_spanning_final_evidence_budget_applied",
    "component_spanning_final_evidence_budget_gene_count",
    "component_spanning_final_evidence_budget_median_top_support_twice",
    "component_spanning_final_evidence_budget_support_threshold",
    "component_spanning_final_evidence_budget_target_records",
    "component_spanning_final_evidence_budget_utility_cap_applied",
    "component_spanning_final_evidence_budget_utility_primary_units",
    "component_spanning_final_evidence_budget_utility_pool_units",
    "component_spanning_final_evidence_budget_utility_below_support_retained_units",
    "component_spanning_final_evidence_budget_utility_retained_units",
    "component_spanning_final_evidence_budget_utility_filtered_records",
    "component_spanning_final_evidence_budget_protected_units",
    "component_spanning_final_evidence_budget_retained_units",
    "component_spanning_final_evidence_budget_filtered_records",
    "component_spanning_final_cross_gene_singleton_containment_min_coverers",
    "component_spanning_final_cross_gene_singleton_containment_filtered_records",
    "component_spanning_proper_mate_index_markers",
    "component_spanning_proper_mate_supported_candidates",
    "component_spanning_proper_mate_groups",
    "component_spanning_proper_mate_selected_candidates",
];

#[derive(Clone, Copy, Debug, Eq, PartialEq, ValueEnum)]
pub enum StitchPreset {
    ContinuousFull,
    Manual,
    LegacyPack,
}

impl StitchPreset {
    fn name(self) -> &'static str {
        match self {
            Self::ContinuousFull => "continuous-full",
            Self::Manual => "manual",
            Self::LegacyPack => "legacy-pack",
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, ValueEnum)]
pub enum ProperMateRankMode {
    Raw,
    Fractional,
    Unique,
}

impl ProperMateRankMode {
    fn name(self) -> &'static str {
        match self {
            Self::Raw => "raw",
            Self::Fractional => "fractional",
            Self::Unique => "unique",
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, ValueEnum)]
pub enum FinalSourcePathRepresentativeMode {
    Evidence,
    Shortest,
    ShortestClusters,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, ValueEnum)]
pub enum FinalFragmentPatternSelectionMode {
    Greedy,
    Likelihood,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, ValueEnum)]
pub enum FinalFragmentPatternProtectionMode {
    Evidence,
    SourcePath,
    AdaptiveSourcePath,
}

impl FinalFragmentPatternSelectionMode {
    fn name(self) -> &'static str {
        match self {
            Self::Greedy => "greedy",
            Self::Likelihood => "likelihood",
        }
    }
}

impl FinalFragmentPatternProtectionMode {
    fn name(self) -> &'static str {
        match self {
            Self::Evidence => "evidence",
            Self::SourcePath => "source-path",
            Self::AdaptiveSourcePath => "adaptive-source-path",
        }
    }
}

impl FinalSourcePathRepresentativeMode {
    fn name(self) -> &'static str {
        match self {
            Self::Evidence => "evidence",
            Self::Shortest => "shortest",
            Self::ShortestClusters => "shortest-clusters",
        }
    }
}

#[derive(Args, Debug, Clone)]
pub struct StitchArgs {
    #[arg(long, value_enum, default_value_t = StitchPreset::ContinuousFull)]
    pub stitch_preset: StitchPreset,
    #[arg(long)]
    pub assembly: PathBuf,
    #[arg(long)]
    pub left: PathBuf,
    #[arg(long)]
    pub right: Option<PathBuf>,
    #[arg(long)]
    pub revcomp_left: bool,
    #[arg(long)]
    pub revcomp_right: bool,
    #[arg(long)]
    pub out: PathBuf,
    #[arg(long = "detail-out")]
    pub detail_out: PathBuf,
    #[arg(long = "summary-out")]
    pub summary_out: PathBuf,
    #[arg(short = 'k', default_value_t = 25)]
    pub k: usize,
    #[arg(long, default_value_t = 3)]
    pub min_anchor_kmers: u32,
    #[arg(long, default_value_t = 3)]
    pub min_pack_records: usize,
    #[arg(long, default_value_t = 4)]
    pub max_pack_records: usize,
    #[arg(long, default_value_t = 3)]
    pub max_packs_per_group: usize,
    #[arg(long, default_value_t = 0.5)]
    pub min_linked_pair_fraction: f64,
    #[arg(long, default_value_t = 1)]
    pub min_total_pair_link_reads: u64,
    #[arg(long, default_value_t = 0.8)]
    pub max_selected_jaccard: f64,
    #[arg(long, default_value_t = 0)]
    pub max_selected_union_records: usize,
    #[arg(long, default_value_t = 25)]
    pub min_pack_overlap_bases: usize,
    #[arg(long)]
    pub stitch_selected_packs: bool,
    #[arg(long, default_value_t = 1)]
    pub min_selected_pack_stitch_links: u64,
    #[arg(long, default_value_t = 0)]
    pub min_selected_pack_stitch_overlap_edges: usize,
    #[arg(long, default_value_t = 100)]
    pub spacer_bases: usize,
    #[arg(long)]
    pub emit_exact_overlap_paths: bool,
    #[arg(long, default_value_t = 0)]
    pub exact_path_min_overlap_bases: usize,
    #[arg(long, default_value_t = 2)]
    pub min_exact_path_records: usize,
    #[arg(long, default_value_t = 3)]
    pub max_exact_paths_per_group: usize,
    #[arg(long)]
    pub emit_read_thread_paths: bool,
    #[arg(long, default_value_t = 25)]
    pub read_thread_anchor_bases: usize,
    #[arg(long)]
    pub no_read_length_adaptive_anchor: bool,
    #[arg(long, default_value_t = 2)]
    pub read_thread_min_support: u32,
    #[arg(long, default_value_t = 100)]
    pub read_thread_max_connector_bases: usize,
    #[arg(long, default_value_t = 3)]
    pub max_read_thread_paths_per_group: usize,
    #[arg(long)]
    pub extend_materialized_path_terminals: bool,
    #[arg(long, default_value_t = 8)]
    pub terminal_extension_max_bases: usize,
    #[arg(long, default_value_t = 2)]
    pub terminal_extension_min_support: u32,
    /// Extend high-error transcript terminals by up to seven supported bases.
    #[arg(long)]
    pub high_error_terminal_extension: bool,
    #[arg(long)]
    pub residual_select_materialized_paths: bool,
    #[arg(long, default_value_t = 3)]
    pub max_materialized_paths_per_group: usize,
    #[arg(long)]
    pub materialized_paths_only: bool,
    /// Optional diagnostic FASTA of low-count, component-spanning path candidates.
    #[arg(long)]
    pub component_spanning_candidates_out: Option<PathBuf>,
    /// Keep the pre-Cycle903 continuous-full selector for long reads.
    #[arg(long)]
    pub no_component_spanning_selection: bool,
    /// Disable conservative completion of paths already explained by final records from multiple groups.
    #[arg(long)]
    pub no_component_spanning_cross_group_rescue: bool,
    /// Minimum read k-mer count used only by component-spanning candidate recovery.
    #[arg(long, default_value_t = 2)]
    pub component_spanning_min_count: u32,
    /// Maximum read-graph edges traversed between source endpoints.
    #[arg(long, default_value_t = 360)]
    pub component_spanning_max_bridge_edges: usize,
    /// Beam width for each source-endpoint read-graph traversal.
    #[arg(long, default_value_t = 128)]
    pub component_spanning_beam_width: usize,
    /// Maximum low-count bridge alternatives retained for an endpoint pair.
    #[arg(long, default_value_t = 4)]
    pub component_spanning_max_bridges_per_pair: usize,
    /// Maximum completed component-spanning paths inspected. Zero disables the cap.
    #[arg(long, default_value_t = 250_000)]
    pub component_spanning_max_paths: usize,
    /// Add compacted read-graph unitigs to component-spanning diagnostics.
    #[arg(long)]
    pub component_spanning_read_unitigs: bool,
    /// Minimum compacted read-graph unitig length for component-spanning diagnostics.
    #[arg(long, default_value_t = 80)]
    pub component_spanning_read_unitig_min_len: usize,
    /// Extend candidate terminals through a unique bounded singleton path.
    #[arg(long)]
    pub component_spanning_singleton_terminal_walk: bool,
    /// Maximum singleton edges used to reach a solid node or dead end.
    #[arg(long, default_value_t = 80)]
    pub component_spanning_singleton_terminal_max_edges: usize,
    /// Maximum bases added to either side of a component-spanning candidate.
    #[arg(long, default_value_t = 1600)]
    pub component_spanning_singleton_terminal_max_bases: usize,
    /// Replace a selected path with a better-supported exact-k rejoin to one unused same-gene source.
    #[arg(long)]
    pub component_spanning_terminal_source_rejoin: bool,
    /// Minimum proper-mate support gained before replacing a selected path with a terminal source rejoin.
    #[arg(long, default_value_t = 5)]
    pub component_spanning_terminal_source_rejoin_min_support_gain: u32,
    /// Add component-spanning candidates ranked by ordered proper-mate support.
    #[arg(long)]
    pub component_spanning_proper_mate_selection: bool,
    /// Preserve the compacted baseline and append proper-mate candidates after final compaction.
    #[arg(long)]
    pub component_spanning_proper_mate_additive: bool,
    /// Append a bounded singleton-to-solid terminal-tip variant after proper-mate selection.
    #[arg(long)]
    pub component_spanning_proper_mate_singleton_tip_variants: bool,
    /// Rejoin a retained cross-group candidate through a unique second-order singleton path.
    #[arg(long)]
    pub component_spanning_proper_mate_second_order_singleton_rejoins: bool,
    /// Replace a longest final record with a short foreign-free terminal container.
    #[arg(long)]
    pub component_spanning_final_candidate_terminal_replacements: bool,
    /// Iteratively extend a longest native incumbent from exact raw-read terminal overhangs.
    #[arg(long)]
    pub component_spanning_final_incumbent_read_overhangs: bool,
    /// Maximum sparse raw-read scans for incumbent overhang extension. Zero disables the stage.
    #[arg(
        long,
        default_value_t = CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ITERATIONS
    )]
    pub component_spanning_final_incumbent_read_overhang_max_iterations: usize,
    /// Admit short native incumbents only after paired-mate source corroboration.
    #[arg(long)]
    pub component_spanning_final_incumbent_short_mate_read_overhangs: bool,
    /// Allow exact overhang chains up to 300 bases for incumbents at least four reads long.
    #[arg(long)]
    pub component_spanning_final_incumbent_long_read_overhangs: bool,
    /// Rescue short one-source singleton-tip variants corroborated by another source path.
    #[arg(long)]
    pub component_spanning_proper_mate_singleton_tip_source1_short_ladders: bool,
    /// Rescue two-source singleton-tip variants only when a nested multi-path ladder corroborates them.
    #[arg(long)]
    pub component_spanning_proper_mate_singleton_tip_source2_ladders: bool,
    /// Append bounded dominant solid-k-mer terminal variants for final incumbents.
    #[arg(long)]
    pub component_spanning_final_incumbent_dominant_terminal_variants: bool,
    /// Minimum fractional proper-mate support for an additive candidate. Zero disables the gate.
    #[arg(long, default_value_t = 0)]
    pub component_spanning_proper_mate_additive_min_fractional_support: u64,
    /// Maximum native source records in an additive candidate. Zero disables the gate.
    #[arg(long, default_value_t = 0)]
    pub component_spanning_proper_mate_additive_max_source_records: usize,
    /// Proper-mate evidence used to rank candidates within one gene-like group.
    #[arg(long, value_enum, default_value_t = ProperMateRankMode::Raw)]
    pub component_spanning_proper_mate_rank_mode: ProperMateRankMode,
    /// Minimum start-to-start span for ordered proper-mate candidate support.
    #[arg(long, default_value_t = 180)]
    pub component_spanning_proper_mate_min_span: usize,
    /// Maximum start-to-start span for ordered proper-mate candidate support.
    #[arg(long, default_value_t = 340)]
    pub component_spanning_proper_mate_max_span: usize,
    /// Minimum ordered proper-mate pairs required to add a candidate.
    #[arg(long, default_value_t = 1)]
    pub component_spanning_proper_mate_min_support: u32,
    /// Maximum proper-mate candidates added per gene-like group.
    #[arg(long, default_value_t = 10)]
    pub component_spanning_proper_mate_max_paths_per_group: usize,
    /// Base representatives retained for one paired-fragment incidence pattern; noncontained sequences are additionally rescued. Zero disables pre-materialization compaction.
    #[arg(long, default_value_t = 1)]
    pub component_spanning_proper_mate_max_paths_per_fragment_pattern: usize,
    /// Remove a contained candidate when all of its paired-fragment classes also support one higher-ranked container.
    #[arg(long, default_value_t = true, action = clap::ArgAction::Set)]
    pub component_spanning_proper_mate_fragment_pattern_subset_compaction: bool,
    /// Maximum native source members in a subset-compaction query. Zero restricts compaction to read-graph-only paths.
    #[arg(long, default_value_t = 1)]
    pub component_spanning_proper_mate_fragment_pattern_subset_max_native_sources: usize,
    /// Maximum explicit source records from another gene-like group in a proper-mate path.
    #[arg(long, default_value_t = 2)]
    pub component_spanning_proper_mate_max_foreign_sources: usize,
    /// Minimum novel k-mers for a path at the foreign-source limit.
    #[arg(long, default_value_t = 1)]
    pub component_spanning_proper_mate_boundary_min_novel_kmers: usize,
    /// Bases at each end used to identify equivalent proper-mate terminal pairs.
    #[arg(long, default_value_t = 25)]
    pub component_spanning_proper_mate_terminal_signature_anchor_bases: usize,
    /// Maximum proper-mate paths retained for one terminal pair. Zero disables compaction.
    #[arg(long, default_value_t = 3)]
    pub component_spanning_proper_mate_max_paths_per_terminal_signature: usize,
    /// Remove a terminally contained proper-mate path when its container has this support ratio. Zero disables compaction.
    #[arg(long, default_value_t = 3)]
    pub component_spanning_proper_mate_terminal_containment_min_support_ratio: u64,
    /// Minimum independently selected terminal containers required for fractional dominance. Zero disables compaction.
    #[arg(long, default_value_t = 2)]
    pub component_spanning_proper_mate_multi_terminal_containment_min_containers: usize,
    /// Minimum raw support of each container as a percentage of the contained path.
    #[arg(long, default_value_t = 150)]
    pub component_spanning_proper_mate_multi_terminal_containment_min_raw_support_percent: u64,
    /// Minimum fractional support of each container as a percentage of the contained path.
    #[arg(long, default_value_t = 125)]
    pub component_spanning_proper_mate_multi_terminal_containment_min_fractional_support_percent:
        u64,
    /// Minimum independently selected internal containers required for fractional dominance. Zero disables compaction.
    #[arg(long, default_value_t = 3)]
    pub component_spanning_proper_mate_multi_internal_containment_min_containers: usize,
    /// Minimum raw support of each internal container as a percentage of the contained path.
    #[arg(long, default_value_t = 125)]
    pub component_spanning_proper_mate_multi_internal_containment_min_raw_support_percent: u64,
    /// Minimum fractional support of each internal container as a percentage of the contained path.
    #[arg(long, default_value_t = 125)]
    pub component_spanning_proper_mate_multi_internal_containment_min_fractional_support_percent:
        u64,
    /// Minimum retained candidates that must cover every path k-mer. Zero disables compaction.
    #[arg(long, default_value_t = 4)]
    pub component_spanning_proper_mate_path_kmer_dominance_min_coverers: usize,
    /// Minimum raw support of each path-k-mer coverer as a percentage of the query.
    #[arg(long, default_value_t = 116)]
    pub component_spanning_proper_mate_path_kmer_dominance_min_raw_support_percent: u64,
    /// Minimum fractional support of each path-k-mer coverer as a percentage of the query.
    #[arg(long, default_value_t = 100)]
    pub component_spanning_proper_mate_path_kmer_dominance_min_fractional_support_percent: u64,
    /// Minimum retained exact containers required for fragment-equivalent compaction. Zero disables compaction.
    #[arg(long, default_value_t = 4)]
    pub component_spanning_proper_mate_fragment_equivalent_containment_min_coverers: usize,
    /// Minimum raw support of each fragment-equivalent container as a percentage of the query.
    #[arg(long, default_value_t = 100)]
    pub component_spanning_proper_mate_fragment_equivalent_containment_min_raw_support_percent: u64,
    /// Minimum fractional support of each fragment-equivalent container as a percentage of the query.
    #[arg(long, default_value_t = 100)]
    pub component_spanning_proper_mate_fragment_equivalent_containment_min_fractional_support_percent:
        u64,
    /// Maximum extra bases in a fragment-equivalent container.
    #[arg(long, default_value_t = 250)]
    pub component_spanning_proper_mate_fragment_equivalent_containment_max_coverer_added_bases:
        usize,
    /// Maximum paired-fragment support unexplained by retained fragment-equivalent containers.
    #[arg(long, default_value_t = 0)]
    pub component_spanning_proper_mate_fragment_equivalent_containment_max_residual_pair_support:
        u64,
    /// Minimum retained exact containers required to compact one final-output unit. Zero disables compaction.
    #[arg(long, default_value_t = 4)]
    pub component_spanning_final_containment_min_coverers: usize,
    /// Maximum extra bases in each final-output container.
    #[arg(long, default_value_t = 200)]
    pub component_spanning_final_containment_max_coverer_added_bases: usize,
    /// Minimum retained paths that must each contain every query path k-mer. Zero disables compaction.
    #[arg(long, default_value_t = 1)]
    pub component_spanning_final_path_kmer_containment_min_coverers: usize,
    /// Fractional/raw proper-mate support percentage below which a family is very low confidence.
    #[arg(long, default_value_t = 1)]
    pub component_spanning_final_path_kmer_containment_very_low_confidence_fractional_per_raw_percent:
        u64,
    /// Maximum units retained from a very-low-confidence containment family.
    #[arg(long, default_value_t = 6)]
    pub component_spanning_final_path_kmer_containment_very_low_confidence_max_family_units: usize,
    /// Fractional/raw proper-mate support percentage below which a containment family is low confidence.
    #[arg(long, default_value_t = 10)]
    pub component_spanning_final_path_kmer_containment_low_confidence_fractional_per_raw_percent:
        u64,
    /// Maximum units retained from a low-confidence containment family.
    #[arg(long, default_value_t = 5)]
    pub component_spanning_final_path_kmer_containment_low_confidence_max_family_units: usize,
    /// Maximum bases shorter than the root for high-confidence family backups. Zero disables them.
    #[arg(long, default_value_t = 105)]
    pub component_spanning_final_path_kmer_containment_high_confidence_max_length_delta: usize,
    /// Minimum root-relative terminal-trim difference between retained family backups. Zero disables clustering.
    #[arg(long, default_value_t = 35)]
    pub component_spanning_final_path_kmer_containment_backup_terminal_min_separation_bases: usize,
    /// Minimum previously unexplained proper-pair credits required to retain another final path. Zero disables fragment-pattern selection.
    #[arg(long, default_value_t = 1)]
    pub component_spanning_final_fragment_pattern_min_residual_pair_support: u64,
    /// Joint final-path selector used after rescoring paired-read equivalence classes.
    #[arg(long, value_enum, default_value_t = FinalFragmentPatternSelectionMode::Likelihood)]
    pub component_spanning_final_fragment_pattern_selection_mode: FinalFragmentPatternSelectionMode,
    /// BIC candidate-count penalty multiplier in thousandths for likelihood selection.
    #[arg(long, default_value_t = 5000)]
    pub component_spanning_final_fragment_pattern_likelihood_penalty_milli: u64,
    /// Minimum thousandths of a removed unit's pair-class credits that one selected unit must explain. Zero disables single-cover rescue.
    #[arg(long, default_value_t = 1000)]
    pub component_spanning_final_fragment_pattern_likelihood_min_single_cover_milli: u64,
    /// Low-penalty selector whose final records define continuous-cover rescue candidates. Zero disables continuous-cover rescue.
    #[arg(long, default_value_t = 100)]
    pub component_spanning_final_fragment_pattern_continuous_cover_reference_penalty_milli: u64,
    /// Maximum extra bases in one selected continuous-sequence substitute. Zero disables continuous-cover rescue.
    #[arg(long, default_value_t = 500)]
    pub component_spanning_final_fragment_pattern_continuous_cover_max_added_bases: usize,
    /// Extra bases allowed without source-path or support guards.
    #[arg(long, default_value_t = 50)]
    pub component_spanning_final_fragment_pattern_continuous_cover_unconditional_max_added_bases:
        usize,
    /// Query/coverer proper-mate support percentage that protects incompatible source paths. Zero disables the support guard.
    #[arg(long, default_value_t = 92)]
    pub component_spanning_final_fragment_pattern_continuous_cover_min_incompatible_support_percent:
        u64,
    /// Include generated overlap and read-thread paths in guarded gene-local likelihood selection.
    #[arg(long, default_value_t = true, action = clap::ArgAction::Set)]
    pub component_spanning_final_fragment_pattern_select_materialized_paths: bool,
    /// Candidate family used to choose paths protected from likelihood pruning.
    #[arg(long, value_enum, default_value_t = FinalFragmentPatternProtectionMode::AdaptiveSourcePath)]
    pub component_spanning_final_fragment_pattern_protection_mode:
        FinalFragmentPatternProtectionMode,
    /// Minimum local source-path families required for an adaptive protected-path replacement.
    #[arg(long, default_value_t = 4)]
    pub component_spanning_final_fragment_pattern_adaptive_source_path_min_families: usize,
    /// Minimum members in an unprotected local source path eligible to replace a simple protected path. Zero disables it.
    #[arg(long, default_value_t = 4)]
    pub component_spanning_final_fragment_pattern_adaptive_source_path_min_rescue_members: usize,
    /// Maximum foreign source members allowed in adaptive base-protection candidates.
    #[arg(long, default_value_t = 1)]
    pub component_spanning_final_fragment_pattern_adaptive_source_path_max_protected_foreign_members:
        usize,
    /// Maximum bases that an adaptive local-source replacement may be shorter than the protected path.
    #[arg(long, default_value_t = 75)]
    pub component_spanning_final_fragment_pattern_adaptive_source_path_max_rescue_length_delta_bases:
        usize,
    /// Longest proper-mate path units protected per gene before final fragment-pattern selection.
    #[arg(long, default_value_t = 2)]
    pub component_spanning_final_fragment_pattern_protected_longest_proper_units: usize,
    /// Length slack within which protected final paths are ranked by rescored proper-pair evidence.
    #[arg(long, default_value_t = 35)]
    pub component_spanning_final_fragment_pattern_protected_length_slack_bases: usize,
    /// Adjacent final-path length gap that starts another protected terminal-length cluster. Zero disables cluster protection.
    #[arg(long, default_value_t = 0)]
    pub component_spanning_final_fragment_pattern_protected_length_cluster_separation_bases: usize,
    /// Representative priority within one ordered native-source path.
    #[arg(long, value_enum, default_value_t = FinalSourcePathRepresentativeMode::ShortestClusters)]
    pub component_spanning_final_source_path_representative_mode: FinalSourcePathRepresentativeMode,
    /// Minimum candidate-specific k-mers required to retain another final path with the same ordered native-source path. Zero disables source-path compaction.
    #[arg(long, default_value_t = 0)]
    pub component_spanning_final_source_path_min_novel_kmers: usize,
    /// Adjacent maximum-length gap that starts another protected source-path terminal-length cluster. Zero treats the path as one cluster.
    #[arg(long, default_value_t = 75)]
    pub component_spanning_final_source_path_length_cluster_separation_bases: usize,
    /// Minimum retained, equal-or-higher-confidence genes that must exactly contain a singleton gene. Zero disables compaction.
    #[arg(long, default_value_t = 1)]
    pub component_spanning_final_cross_gene_singleton_containment_min_coverers: usize,
    #[arg(
        long = "no-scan-revcomp-reads",
        action = clap::ArgAction::SetFalse,
        default_value_t = true
    )]
    pub scan_revcomp_reads: bool,
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct StitchOutputStats {
    pub records: usize,
    pub bases: usize,
    pub n50: usize,
    pub max_len: usize,
}

#[derive(Clone, Debug)]
struct Record {
    name: String,
    header: String,
    seq: Vec<u8>,
    gene: String,
    component: String,
    isoform: usize,
}

#[derive(Debug)]
struct Group {
    gene: String,
    records: Vec<usize>,
    support: Vec<u32>,
}

impl Group {
    #[inline]
    fn support(&self, left: usize, right: usize) -> u32 {
        self.support[left * self.records.len() + right]
    }

    #[inline]
    fn add_support(&mut self, left: usize, right: usize) {
        let n = self.records.len();
        self.support[left * n + right] += 1;
        self.support[right * n + left] += 1;
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct Shape {
    contained_pairs: usize,
    overlap_edges: usize,
    max_overlap: usize,
    longest_path: usize,
}

#[derive(Clone, Debug)]
struct Candidate {
    gene: String,
    records: Vec<usize>,
    pack_id: String,
    dropped_shared_records: String,
    selected_pack_jaccard: f64,
    record_pairs: usize,
    linked_pairs: usize,
    total_links: u64,
    external_links: u64,
    min_link: u64,
    max_link: u64,
    mean_link: f64,
    mean_anchor: f64,
    min_anchor: u32,
    unique_sum: usize,
    unique_min: usize,
    shape: Shape,
    score: u64,
    stitch_member_count: usize,
    status: String,
    detail_idx: Option<usize>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct OrientedRecord {
    local: usize,
    reverse: bool,
}

#[derive(Clone, Debug)]
struct ExactOverlapPath {
    nodes: Vec<OrientedRecord>,
    overlaps: Vec<usize>,
    seq: Vec<u8>,
    min_pair_support: u32,
    total_pair_support: u64,
    thread_edges: usize,
    min_thread_support: u32,
    total_thread_support: u64,
    connector_bases: usize,
}

#[derive(Clone, Debug)]
struct PathEdge {
    next: usize,
    overlap: usize,
    insertion: Vec<u8>,
    thread_support: u32,
}

#[derive(Clone, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
struct ReadThreadKey {
    group: usize,
    left_state: usize,
    right_state: usize,
    overlap: usize,
    insertion: Vec<u8>,
}

#[derive(Clone, Debug)]
struct ReadThreadBridge {
    left_state: usize,
    right_state: usize,
    overlap: usize,
    insertion: Vec<u8>,
    support: u32,
}

#[derive(Clone, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
struct TerminalBaseKey {
    group: usize,
    state: usize,
    prefix: bool,
    distance: usize,
    base: u8,
}

#[derive(Clone, Debug, Default)]
struct TerminalExtension {
    prefix: Vec<u8>,
    suffix: Vec<u8>,
    prefix_min_support: u32,
    suffix_min_support: u32,
}

#[derive(Clone, Debug)]
struct LowCountBridgeCandidate {
    left_state: usize,
    right_state: usize,
    seq: Vec<u8>,
    min_support: u32,
    support_sum: u64,
    graph_edges: usize,
}

#[derive(Clone, Debug)]
struct ComponentSpanningPath {
    component: String,
    seq: Vec<u8>,
    members: Vec<String>,
}

#[derive(Clone, Debug)]
struct FinalTerminalSourceRejoin {
    parent: usize,
    source: String,
    prefix: bool,
    added_bases: usize,
    path: ComponentSpanningPath,
}

#[derive(Clone, Debug)]
struct SpanningOrientedRecord {
    record: usize,
    reverse: bool,
    name: String,
    component: String,
    seq: Vec<u8>,
}

#[derive(Clone, Debug)]
struct BridgeBeamState {
    node: u64,
    added: Vec<u8>,
    min_support: u32,
    support_sum: u64,
    visited: Vec<u64>,
}

#[derive(Clone, Debug)]
struct VirtualSpanningRecord {
    name: String,
    component: String,
    seq: Vec<u8>,
}

#[derive(Clone, Debug)]
struct SpanningPathValue {
    score: (usize, usize),
    component: String,
    members: Vec<String>,
}

#[derive(Clone, Debug)]
struct ComponentSelectionCandidate {
    record: Record,
    incumbent: bool,
    kmers: HashSet<u64>,
}

#[derive(Clone, Debug)]
struct CrossGroupRescueProposal {
    candidate: usize,
    covered_bases: usize,
    low_count_kmers: usize,
    contained_records: Vec<usize>,
}

#[derive(Clone, Debug)]
struct CrossGroupRescueOrientedRecord {
    record: usize,
    seq: Vec<u8>,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct CandidateSequenceMarker {
    candidate: usize,
    position: usize,
}

#[derive(Clone, Debug)]
struct SingletonTerminalState {
    bases: Vec<u8>,
    node: u64,
    visited: Vec<u64>,
}

#[derive(Clone, Debug)]
struct SingletonTerminalBridge {
    bases: Vec<u8>,
    nodes: Vec<u64>,
}

#[derive(Clone, Debug)]
struct CanonicalTerminalState {
    bases: Vec<u8>,
    node: u64,
    visited: Vec<u64>,
    used_singleton: bool,
    branched: bool,
}

#[derive(Clone, Debug)]
struct CanonicalTerminalPath {
    bases: Vec<u8>,
    dead_end: bool,
}

#[derive(Clone, Debug)]
struct SingletonTipTerminalVariant {
    seq: Vec<u8>,
    prefix: bool,
    added_bases: usize,
}

#[derive(Clone, Debug)]
struct ProperMateSingletonTipLadderCandidate {
    candidate_index: usize,
    gene: String,
    source_path: String,
    support: u64,
    source_seq: Vec<u8>,
    terminal: SingletonTipTerminalVariant,
}

#[derive(Clone, Debug)]
struct ProperMateSecondOrderSingletonRejoin {
    extension_candidate: usize,
    container_candidate: usize,
    extension_raw_support: u32,
    container_raw_support: u32,
    seq: Vec<u8>,
    shared_terminal_bases: usize,
    extension_bases: usize,
    bridge_edges: usize,
    singleton_edges: usize,
}

#[derive(Clone, Debug)]
struct FinalCandidateTerminalReplacement {
    candidate_index: usize,
    record_index: usize,
    raw_support: u32,
    unique_support: u32,
    fractional_support: u64,
    seq: Vec<u8>,
    prefix_bases: usize,
    suffix_bases: usize,
}

#[derive(Clone, Copy, Debug)]
struct FinalReadOverhangTarget {
    record_index: usize,
    overlap: usize,
    reverse: bool,
}

#[derive(Debug, Default)]
struct FinalReadOverhangCandidates {
    prefix: BTreeMap<usize, HashMap<Vec<u8>, FinalReadOverhangEvidence>>,
    suffix: BTreeMap<usize, HashMap<Vec<u8>, FinalReadOverhangEvidence>>,
}

#[derive(Clone, Copy, Debug, Default)]
struct FinalReadOverhangEvidence {
    support: u32,
    mate_source_support: u32,
}

#[derive(Debug)]
struct FinalReadOverhangChoice {
    extension: Vec<u8>,
    raw_support: u32,
    support: u32,
    conflicts: u32,
    mate_source_support: u32,
}

struct FinalReadOverhangCollectionContext<'a> {
    records: &'a [Record],
    reverse_records: &'a [Vec<u8>],
    read_prefix_targets: &'a HashMap<u128, Vec<FinalReadOverhangTarget>>,
    read_suffix_targets: &'a HashMap<u128, Vec<FinalReadOverhangTarget>>,
    source_kmers: &'a [Option<HashSet<u64>>],
    k: usize,
}

struct FinalLongPrefixPhasedOverhangCollectionContext<'a> {
    targets: &'a HashMap<u128, FinalLongPrefixPhasedOverhangTargets>,
    records: &'a [Record],
    source_kmers: &'a [OnceCell<HashSet<u64>>],
    k: usize,
}

#[derive(Clone, Copy, Debug)]
struct FinalLongPrefixPhasedOverhangTarget {
    record_index: usize,
    reverse: bool,
}

#[derive(Debug, Default)]
struct FinalLongPrefixPhasedOverhangTargets {
    prefix: Vec<FinalLongPrefixPhasedOverhangTarget>,
    suffix: Vec<FinalLongPrefixPhasedOverhangTarget>,
}

struct FinalReadOverhangExtensionResult {
    records: Vec<Record>,
    eligible_records: usize,
    extended_records: usize,
    prefix_bases: usize,
    suffix_bases: usize,
    scan_passes: usize,
    short_eligible_records: usize,
    short_mate_activated_records: usize,
    long_eligible_records: usize,
    long_chain_records: usize,
    long_chain_extra_prefix_bases: usize,
    long_chain_extra_suffix_bases: usize,
}

struct FinalLongPrefixPhasedOverhangResult {
    records: Vec<Record>,
    eligible_records: usize,
    candidate_sides: usize,
    replaced_records: usize,
    redundant_filtered_records: usize,
    prefix_bases: usize,
    suffix_bases: usize,
    selected_two_sided_eligible_records: usize,
    selected_two_sided_candidate_records: usize,
    selected_two_sided_replaced_records: usize,
    selected_two_sided_redundant_filtered_records: usize,
    selected_two_sided_prefix_bases: usize,
    selected_two_sided_suffix_bases: usize,
    selected_strong_candidate_records: usize,
    selected_strong_replaced_records: usize,
    selected_strong_redundant_filtered_records: usize,
    selected_strong_prefix_bases: usize,
    selected_strong_suffix_bases: usize,
    proper_mate_unique_eligible_records: usize,
    proper_mate_unique_candidate_records: usize,
    proper_mate_unique_replaced_records: usize,
    proper_mate_unique_redundant_filtered_records: usize,
    proper_mate_unique_prefix_bases: usize,
    proper_mate_unique_suffix_bases: usize,
    transformed_nested_eligible_records: usize,
    transformed_nested_candidate_records: usize,
    transformed_nested_replaced_records: usize,
    transformed_nested_redundant_filtered_records: usize,
    transformed_nested_prefix_bases: usize,
    transformed_nested_suffix_bases: usize,
    transformed_nested_scan_passes: usize,
    transformed_nested_second_round_candidate_records: usize,
    transformed_nested_second_round_replaced_records: usize,
    transformed_nested_second_round_redundant_filtered_records: usize,
    transformed_nested_second_round_prefix_bases: usize,
    transformed_nested_second_round_suffix_bases: usize,
}

#[derive(Default)]
struct FinalSupportedPhasedOverhangApplyResult {
    replaced_indices: Vec<usize>,
    replaced_records: usize,
    redundant_filtered_records: usize,
    prefix_bases: usize,
    suffix_bases: usize,
}

type FinalSupportedPhasedOverhangProposal = (
    usize,
    Option<FinalReadOverhangChoice>,
    Option<FinalReadOverhangChoice>,
);

#[derive(Clone, Debug)]
struct CanonicalLongTerminalState {
    bases: Vec<u8>,
    node: u64,
    visited: Vec<u64>,
    branch_events: usize,
}

#[derive(Clone, Copy, Debug, Default)]
struct ComponentSpanningStats {
    distinct_read_kmers: usize,
    solid_read_kmers: usize,
    endpoint_pairs: usize,
    bridge_records: usize,
    read_unitigs: usize,
    singleton_terminal_extended_candidates: usize,
    singleton_terminal_prefix_bases: usize,
    singleton_terminal_suffix_bases: usize,
    terminal_source_rejoined_candidates: usize,
    terminal_source_rejoin_prefix_bases: usize,
    terminal_source_rejoin_suffix_bases: usize,
    completed_paths: usize,
    productive_starts: usize,
    path_cap_rebalanced: bool,
    candidate_paths: usize,
    selection_requested: bool,
    selection_applied: bool,
    selection_incumbents: usize,
    selection_incumbents_filtered: usize,
    selection_candidates_filtered: usize,
    selection_groups: usize,
    selection_selected_incumbents: usize,
    selection_selected_candidates: usize,
    selection_missing_gene_family_structural_groups: usize,
    selection_missing_gene_family_eligible_groups: usize,
    selection_missing_gene_family_eligible_candidates: usize,
    selection_missing_gene_family_raw_leader_records: usize,
    selection_missing_gene_family_central_leader_records: usize,
    selection_missing_gene_family_selected_records: usize,
    selection_undercovered_gene_family_structural_groups: usize,
    selection_undercovered_gene_family_eligible_groups: usize,
    selection_undercovered_gene_family_eligible_candidates: usize,
    selection_undercovered_gene_family_novel_leader_records: usize,
    selection_undercovered_gene_family_selected_records: usize,
    cross_group_rescue_candidates: usize,
    cross_group_rescue_explained_records: usize,
    cross_group_rescue_added_bases: usize,
    proper_mate_index_markers: usize,
    proper_mate_supported_candidates: usize,
    proper_mate_mapped_pairs: usize,
    proper_mate_ambiguous_pairs: usize,
    proper_mate_equivalence_classes: usize,
    proper_mate_equivalence_class_pair_credits: usize,
    proper_mate_max_gene_candidates_per_pair: usize,
    proper_mate_additive_filtered_candidates: usize,
    proper_mate_additive_records: usize,
    proper_mate_singleton_tip_redundant_filtered_records: usize,
    proper_mate_singleton_tip_records: usize,
    proper_mate_second_order_extension_candidates: usize,
    proper_mate_second_order_eligible_pairs: usize,
    proper_mate_second_order_accepted_rejoins: usize,
    proper_mate_second_order_records: usize,
    proper_mate_second_order_redundant_filtered_records: usize,
    final_candidate_terminal_eligible_candidates: usize,
    final_candidate_terminal_replaced_records: usize,
    final_candidate_terminal_redundant_filtered_records: usize,
    final_candidate_terminal_prefix_bases: usize,
    final_candidate_terminal_suffix_bases: usize,
    final_incumbent_read_overhang_eligible_records: usize,
    final_incumbent_read_overhang_extended_records: usize,
    final_incumbent_read_overhang_prefix_bases: usize,
    final_incumbent_read_overhang_suffix_bases: usize,
    final_incumbent_read_overhang_scan_passes: usize,
    final_incumbent_read_overhang_short_eligible_records: usize,
    final_incumbent_read_overhang_short_mate_activated_records: usize,
    final_incumbent_read_overhang_long_eligible_records: usize,
    final_incumbent_read_overhang_long_chain_records: usize,
    final_incumbent_read_overhang_long_chain_extra_prefix_bases: usize,
    final_incumbent_read_overhang_long_chain_extra_suffix_bases: usize,
    proper_mate_singleton_tip_source1_short_candidate_variants: usize,
    proper_mate_singleton_tip_source1_short_accepted_variants: usize,
    proper_mate_singleton_tip_source1_short_records: usize,
    proper_mate_singleton_tip_source2_candidate_variants: usize,
    proper_mate_singleton_tip_source2_accepted_variants: usize,
    proper_mate_singleton_tip_source2_records: usize,
    final_incumbent_dominant_terminal_records: usize,
    final_incumbent_dominant_terminal_long_candidates: usize,
    final_incumbent_dominant_terminal_long_family_groups: usize,
    final_incumbent_dominant_terminal_long_family_filtered_candidates: usize,
    final_incumbent_dominant_terminal_long_family_records: usize,
    final_incumbent_dominant_terminal_short_opposite_candidates: usize,
    final_incumbent_dominant_terminal_short_opposite_replaced_records: usize,
    final_incumbent_dominant_terminal_short_opposite_redundant_filtered_records: usize,
    final_incumbent_dominant_terminal_long_prefix_candidates: usize,
    final_incumbent_dominant_terminal_long_prefix_replaced_records: usize,
    final_incumbent_dominant_terminal_long_prefix_redundant_filtered_records: usize,
    final_long_prefix_phased_overhang_eligible_records: usize,
    final_long_prefix_phased_overhang_candidate_sides: usize,
    final_long_prefix_phased_overhang_replaced_records: usize,
    final_long_prefix_phased_overhang_redundant_filtered_records: usize,
    final_long_prefix_phased_overhang_prefix_bases: usize,
    final_long_prefix_phased_overhang_suffix_bases: usize,
    final_selected_two_sided_phased_overhang_eligible_records: usize,
    final_selected_two_sided_phased_overhang_candidate_records: usize,
    final_selected_two_sided_phased_overhang_replaced_records: usize,
    final_selected_two_sided_phased_overhang_redundant_filtered_records: usize,
    final_selected_two_sided_phased_overhang_prefix_bases: usize,
    final_selected_two_sided_phased_overhang_suffix_bases: usize,
    final_selected_strong_phased_overhang_candidate_records: usize,
    final_selected_strong_phased_overhang_replaced_records: usize,
    final_selected_strong_phased_overhang_redundant_filtered_records: usize,
    final_selected_strong_phased_overhang_prefix_bases: usize,
    final_selected_strong_phased_overhang_suffix_bases: usize,
    final_proper_mate_unique_phased_overhang_eligible_records: usize,
    final_proper_mate_unique_phased_overhang_candidate_records: usize,
    final_proper_mate_unique_phased_overhang_replaced_records: usize,
    final_proper_mate_unique_phased_overhang_redundant_filtered_records: usize,
    final_proper_mate_unique_phased_overhang_prefix_bases: usize,
    final_proper_mate_unique_phased_overhang_suffix_bases: usize,
    final_transformed_nested_phased_overhang_eligible_records: usize,
    final_transformed_nested_phased_overhang_candidate_records: usize,
    final_transformed_nested_phased_overhang_replaced_records: usize,
    final_transformed_nested_phased_overhang_redundant_filtered_records: usize,
    final_transformed_nested_phased_overhang_prefix_bases: usize,
    final_transformed_nested_phased_overhang_suffix_bases: usize,
    final_transformed_nested_phased_overhang_scan_passes: usize,
    final_transformed_nested_phased_overhang_second_round_candidate_records: usize,
    final_transformed_nested_phased_overhang_second_round_replaced_records: usize,
    final_transformed_nested_phased_overhang_second_round_redundant_filtered_records: usize,
    final_transformed_nested_phased_overhang_second_round_prefix_bases: usize,
    final_transformed_nested_phased_overhang_second_round_suffix_bases: usize,
    final_same_provenance_near_containment_candidate_records: usize,
    final_same_provenance_near_containment_added_records: usize,
    final_same_provenance_near_containment_novel_bases: usize,
    final_cross_isoform_internal_completion_structural_candidates: usize,
    final_cross_isoform_internal_completion_family_dominated_candidates: usize,
    final_cross_isoform_internal_completion_eligible_candidates: usize,
    final_cross_isoform_internal_completion_added_records: usize,
    final_cross_isoform_internal_completion_added_bases: usize,
    final_cross_source_nested_internal_completion_structural_candidates: usize,
    final_cross_source_nested_internal_completion_corroborated_candidates: usize,
    final_cross_source_nested_internal_completion_replaced_records: usize,
    final_cross_source_nested_internal_completion_added_bases: usize,
    final_bridge_rectangle_completion_structural_families: usize,
    final_bridge_rectangle_completion_complete_rectangles: usize,
    final_bridge_rectangle_completion_missing_cell_candidates: usize,
    final_bridge_rectangle_completion_corroborated_candidates: usize,
    final_bridge_rectangle_completion_added_records: usize,
    final_bridge_rectangle_completion_added_bases: usize,
    final_missing_gene_rectangle_completion_structural_groups: usize,
    final_missing_gene_rectangle_completion_complete_rectangles: usize,
    final_missing_gene_rectangle_completion_one_source_candidates: usize,
    final_missing_gene_rectangle_completion_corroborated_candidates: usize,
    final_missing_gene_rectangle_completion_added_records: usize,
    final_missing_gene_rectangle_completion_added_bases: usize,
    final_foreign_split_rectangle_structural_families: usize,
    final_foreign_split_rectangle_complete_rectangles: usize,
    final_foreign_split_rectangle_retained_source_families: usize,
    final_foreign_split_rectangle_all_missing_families: usize,
    final_foreign_split_rectangle_single_missing_candidates: usize,
    final_foreign_split_rectangle_corroborated_candidates: usize,
    final_foreign_split_rectangle_added_records: usize,
    final_foreign_split_rectangle_added_bases: usize,
    final_foreign_family_leader_structural_candidates: usize,
    final_foreign_family_leader_families: usize,
    final_foreign_family_leader_unique_pareto_leaders: usize,
    final_foreign_family_leader_retained_source_leaders: usize,
    final_foreign_family_leader_corroborated_candidates: usize,
    final_foreign_family_leader_added_records: usize,
    final_foreign_family_leader_added_bases: usize,
    final_incumbent_dominant_terminal_redundant_filtered_records: usize,
    final_incumbent_dominant_terminal_prefix_bases: usize,
    final_incumbent_dominant_terminal_suffix_bases: usize,
    proper_mate_fragment_pattern_filtered_candidates: usize,
    proper_mate_fragment_pattern_subset_filtered_candidates: usize,
    proper_mate_terminal_signature_filtered_candidates: usize,
    proper_mate_terminal_containment_filtered_candidates: usize,
    proper_mate_multi_terminal_containment_filtered_candidates: usize,
    proper_mate_multi_internal_containment_filtered_candidates: usize,
    proper_mate_path_kmer_dominance_filtered_candidates: usize,
    proper_mate_fragment_equivalent_containment_filtered_candidates: usize,
    proper_mate_fragment_equivalent_containment_residual_protected_candidates: usize,
    final_containment_filtered_records: usize,
    final_path_kmer_containment_very_low_confidence_families: usize,
    final_path_kmer_containment_low_confidence_families: usize,
    final_path_kmer_containment_backup_records: usize,
    final_path_kmer_containment_terminal_signature_filtered_records: usize,
    final_path_kmer_containment_filtered_records: usize,
    final_fragment_pattern_index_markers: usize,
    final_fragment_pattern_mapped_pairs: usize,
    final_fragment_pattern_equivalence_classes: usize,
    final_fragment_pattern_adaptive_source_path_genes: usize,
    final_fragment_pattern_adaptive_source_path_nonexpansion_fallback_genes: usize,
    final_fragment_pattern_retained_proper_units: usize,
    final_fragment_pattern_single_cover_rescued_units: usize,
    final_fragment_pattern_single_cover_rescued_records: usize,
    final_fragment_pattern_continuous_cover_reference_records: usize,
    final_fragment_pattern_continuous_cover_rescued_records: usize,
    final_fragment_pattern_continuous_cover_dominated_selected_records: usize,
    final_fragment_pattern_continuous_cover_foreign_source_protected_records: usize,
    final_fragment_pattern_continuous_cover_phased_protected_records: usize,
    final_fragment_pattern_continuous_cover_support_protected_records: usize,
    final_fragment_pattern_materialized_filtered_records: usize,
    final_fragment_pattern_filtered_records: usize,
    final_evidence_budget_applied: bool,
    final_evidence_budget_gene_count: usize,
    final_evidence_budget_median_top_support_twice: u64,
    final_evidence_budget_support_threshold: u64,
    final_evidence_budget_target_records: usize,
    final_evidence_budget_utility_cap_applied: bool,
    final_evidence_budget_utility_primary_units: usize,
    final_evidence_budget_utility_pool_units: usize,
    final_evidence_budget_utility_below_support_retained_units: usize,
    final_evidence_budget_utility_retained_units: usize,
    final_evidence_budget_utility_filtered_records: usize,
    final_evidence_budget_protected_units: usize,
    final_evidence_budget_retained_units: usize,
    final_evidence_budget_filtered_records: usize,
    final_source_path_groups: usize,
    final_source_path_retained_units: usize,
    final_source_path_filtered_records: usize,
    final_cross_gene_singleton_containment_filtered_records: usize,
    proper_mate_groups: usize,
    proper_mate_selected_candidates: usize,
}

const COMPONENT_SPANNING_SELECTION_MIN_READ_LENGTH: usize = 140;
const COMPONENT_SPANNING_SELECTION_CANDIDATE_MIN_KMER_COUNT: u32 = 5;
const COMPONENT_SPANNING_SELECTION_INCUMBENT_MAX_LOW_COUNT_KMERS: usize = 2;
const COMPONENT_SPANNING_SELECTION_MAX_PATHS_PER_GROUP: usize = 3;
const COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MIN_KMER_COUNT: u32 = 2;
const COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MIN_RAW_SUPPORT: u32 = 100;
const COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MIN_CANDIDATES: usize = 4;
const COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MAX_FOREIGN_SOURCES: usize = 0;
const COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_RAW_LEADER_MIN_CENTRAL_SUPPORT_PERCENT: u64 =
    110;
const COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_KMER_COUNT: u32 = 2;
const COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_FAMILY_RAW_SUPPORT: u32 = 90;
const COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_SELECTED_RAW_SUPPORT: u32 = 100;
const COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_CANDIDATES: usize = 4;
const COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MAX_FOREIGN_SOURCES: usize = 0;
const COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_NATIVE_SOURCE_RECORDS: usize = 1;
const COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_NOVEL_KMERS: usize = 500;
const COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_GENERAL_MIN_NOVEL_KMERS: usize = 1_000;
const COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MODERATE_MAX_BRIDGE_RECORDS: usize = 1;
const COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MODERATE_MIN_READ_UNITIG_RECORDS:
    usize = 2;
const COMPONENT_SPANNING_CROSS_GROUP_RESCUE_MIN_EXPLAINED_PERCENT: usize = 90;
const COMPONENT_SPANNING_CROSS_GROUP_RESCUE_MAX_LOW_COUNT_KMERS: usize = 25;
const COMPONENT_SPANNING_CROSS_GROUP_RESCUE_MIN_READ_LENGTHS: usize = 4;
const FINAL_EVIDENCE_BUDGET_MIN_GENES: usize = 30;
const FINAL_EVIDENCE_BUDGET_MAX_RECORDS_PER_GENE: usize = 4;
const FINAL_EVIDENCE_BUDGET_SUPPORT_FACTOR_PERCENT: u64 = 130;
const FINAL_EVIDENCE_BUDGET_TARGET_RECORDS_PER_GENE_PERCENT: usize = 117;

#[derive(Clone, Copy, Debug)]
struct EndpointRef {
    group: usize,
    state: usize,
}

#[derive(Debug)]
struct EndpointIndex {
    anchor: usize,
    prefix: HashMap<Vec<u8>, Vec<EndpointRef>>,
    suffix: HashMap<Vec<u8>, Vec<EndpointRef>>,
    oriented: Vec<Vec<Vec<u8>>>,
}

#[derive(Clone, Copy, Debug, Default)]
struct ReadAnchorStats {
    observed_read_length: usize,
    adaptive: bool,
}

pub fn run(args: StitchArgs) -> Result<()> {
    let output = args.out.clone();
    let detail = args.detail_out.clone();
    let summary = args.summary_out.clone();
    run_inner(args)?;
    println!("{}", output.display());
    println!("{}", detail.display());
    println!("{}", summary.display());
    Ok(())
}

pub(crate) fn run_continuous_full(
    assembly: &Path,
    left: &Path,
    right: Option<&Path>,
    out: &Path,
    detail_out: &Path,
    summary_out: &Path,
    k: usize,
    adaptive_read_anchor: bool,
    component_spanning_selection: bool,
    component_spanning_cross_group_rescue: bool,
    component_spanning_read_unitig_terminals: bool,
    component_spanning_proper_mate_additive: bool,
    component_spanning_proper_mate_singleton_tip_variants: bool,
    component_spanning_proper_mate_second_order_singleton_rejoins: bool,
    component_spanning_final_candidate_terminal_replacements: bool,
    component_spanning_final_incumbent_read_overhangs: bool,
    component_spanning_final_incumbent_read_overhang_max_iterations: usize,
    component_spanning_final_incumbent_short_mate_read_overhangs: bool,
    component_spanning_final_incumbent_long_read_overhangs: bool,
    component_spanning_proper_mate_singleton_tip_source1_short_ladders: bool,
    component_spanning_proper_mate_singleton_tip_source2_ladders: bool,
    component_spanning_final_incumbent_dominant_terminal_variants: bool,
    component_spanning_candidates_out: Option<&Path>,
    high_error_terminal_extension: bool,
    revcomp_left: bool,
    revcomp_right: bool,
) -> Result<StitchOutputStats> {
    run_inner(StitchArgs {
        stitch_preset: StitchPreset::ContinuousFull,
        assembly: assembly.to_path_buf(),
        left: left.to_path_buf(),
        right: right.map(Path::to_path_buf),
        revcomp_left,
        revcomp_right,
        out: out.to_path_buf(),
        detail_out: detail_out.to_path_buf(),
        summary_out: summary_out.to_path_buf(),
        k,
        min_anchor_kmers: 3,
        min_pack_records: 3,
        max_pack_records: 4,
        max_packs_per_group: 3,
        min_linked_pair_fraction: 0.5,
        min_total_pair_link_reads: 1,
        max_selected_jaccard: 0.8,
        max_selected_union_records: 0,
        min_pack_overlap_bases: 25,
        stitch_selected_packs: false,
        min_selected_pack_stitch_links: 1,
        min_selected_pack_stitch_overlap_edges: 0,
        spacer_bases: 100,
        emit_exact_overlap_paths: false,
        exact_path_min_overlap_bases: 0,
        min_exact_path_records: 2,
        max_exact_paths_per_group: 3,
        emit_read_thread_paths: false,
        read_thread_anchor_bases: 25,
        no_read_length_adaptive_anchor: !adaptive_read_anchor,
        read_thread_min_support: 2,
        read_thread_max_connector_bases: 100,
        max_read_thread_paths_per_group: 3,
        extend_materialized_path_terminals: false,
        terminal_extension_max_bases: 8,
        terminal_extension_min_support: 2,
        high_error_terminal_extension,
        residual_select_materialized_paths: false,
        max_materialized_paths_per_group: 3,
        materialized_paths_only: false,
        component_spanning_candidates_out: component_spanning_candidates_out.map(Path::to_path_buf),
        no_component_spanning_selection: !component_spanning_selection,
        no_component_spanning_cross_group_rescue: !component_spanning_cross_group_rescue,
        component_spanning_min_count: 2,
        component_spanning_max_bridge_edges: 360,
        component_spanning_beam_width: 128,
        component_spanning_max_bridges_per_pair: 4,
        component_spanning_max_paths: 250_000,
        component_spanning_read_unitigs: component_spanning_read_unitig_terminals,
        component_spanning_read_unitig_min_len: 80,
        component_spanning_singleton_terminal_walk: component_spanning_read_unitig_terminals,
        component_spanning_singleton_terminal_max_edges: 80,
        component_spanning_singleton_terminal_max_bases: 1600,
        component_spanning_terminal_source_rejoin: false,
        component_spanning_terminal_source_rejoin_min_support_gain: 5,
        component_spanning_proper_mate_selection: component_spanning_proper_mate_additive,
        component_spanning_proper_mate_additive,
        component_spanning_proper_mate_singleton_tip_variants,
        component_spanning_proper_mate_second_order_singleton_rejoins,
        component_spanning_final_candidate_terminal_replacements,
        component_spanning_final_incumbent_read_overhangs,
        component_spanning_final_incumbent_read_overhang_max_iterations,
        component_spanning_final_incumbent_short_mate_read_overhangs,
        component_spanning_final_incumbent_long_read_overhangs,
        component_spanning_proper_mate_singleton_tip_source1_short_ladders,
        component_spanning_proper_mate_singleton_tip_source2_ladders,
        component_spanning_final_incumbent_dominant_terminal_variants,
        component_spanning_proper_mate_additive_min_fractional_support:
            CONTINUOUS_FULL_PROPER_MATE_ADDITIVE_MIN_FRACTIONAL_SUPPORT,
        component_spanning_proper_mate_additive_max_source_records:
            CONTINUOUS_FULL_PROPER_MATE_ADDITIVE_MAX_SOURCE_RECORDS,
        component_spanning_proper_mate_rank_mode: ProperMateRankMode::Raw,
        component_spanning_proper_mate_min_span: 180,
        component_spanning_proper_mate_max_span: 340,
        component_spanning_proper_mate_min_support: 1,
        component_spanning_proper_mate_max_paths_per_group: 10,
        component_spanning_proper_mate_max_paths_per_fragment_pattern: 1,
        component_spanning_proper_mate_fragment_pattern_subset_compaction: true,
        component_spanning_proper_mate_fragment_pattern_subset_max_native_sources: 1,
        component_spanning_proper_mate_max_foreign_sources: 2,
        component_spanning_proper_mate_boundary_min_novel_kmers: 1,
        component_spanning_proper_mate_terminal_signature_anchor_bases: 25,
        component_spanning_proper_mate_max_paths_per_terminal_signature: 3,
        component_spanning_proper_mate_terminal_containment_min_support_ratio: 3,
        component_spanning_proper_mate_multi_terminal_containment_min_containers: 2,
        component_spanning_proper_mate_multi_terminal_containment_min_raw_support_percent: 150,
        component_spanning_proper_mate_multi_terminal_containment_min_fractional_support_percent:
            125,
        component_spanning_proper_mate_multi_internal_containment_min_containers: 3,
        component_spanning_proper_mate_multi_internal_containment_min_raw_support_percent: 125,
        component_spanning_proper_mate_multi_internal_containment_min_fractional_support_percent:
            125,
        component_spanning_proper_mate_path_kmer_dominance_min_coverers: 4,
        component_spanning_proper_mate_path_kmer_dominance_min_raw_support_percent: 116,
        component_spanning_proper_mate_path_kmer_dominance_min_fractional_support_percent: 100,
        component_spanning_proper_mate_fragment_equivalent_containment_min_coverers: 4,
        component_spanning_proper_mate_fragment_equivalent_containment_min_raw_support_percent:
            100,
        component_spanning_proper_mate_fragment_equivalent_containment_min_fractional_support_percent:
            100,
        component_spanning_proper_mate_fragment_equivalent_containment_max_coverer_added_bases:
            250,
        component_spanning_proper_mate_fragment_equivalent_containment_max_residual_pair_support:
            0,
        component_spanning_final_containment_min_coverers: 4,
        component_spanning_final_containment_max_coverer_added_bases: 200,
        component_spanning_final_path_kmer_containment_min_coverers: 1,
        component_spanning_final_path_kmer_containment_very_low_confidence_fractional_per_raw_percent:
            1,
        component_spanning_final_path_kmer_containment_very_low_confidence_max_family_units: 6,
        component_spanning_final_path_kmer_containment_low_confidence_fractional_per_raw_percent:
            10,
        component_spanning_final_path_kmer_containment_low_confidence_max_family_units: 5,
        component_spanning_final_path_kmer_containment_high_confidence_max_length_delta: 105,
        component_spanning_final_path_kmer_containment_backup_terminal_min_separation_bases: 35,
        component_spanning_final_fragment_pattern_min_residual_pair_support: 1,
        component_spanning_final_fragment_pattern_selection_mode:
            FinalFragmentPatternSelectionMode::Likelihood,
        component_spanning_final_fragment_pattern_likelihood_penalty_milli: 5000,
        component_spanning_final_fragment_pattern_likelihood_min_single_cover_milli: 1000,
        component_spanning_final_fragment_pattern_continuous_cover_reference_penalty_milli: 100,
        component_spanning_final_fragment_pattern_continuous_cover_max_added_bases: 500,
        component_spanning_final_fragment_pattern_continuous_cover_unconditional_max_added_bases:
            50,
        component_spanning_final_fragment_pattern_continuous_cover_min_incompatible_support_percent:
            92,
        component_spanning_final_fragment_pattern_select_materialized_paths: true,
        component_spanning_final_fragment_pattern_protection_mode:
            FinalFragmentPatternProtectionMode::AdaptiveSourcePath,
        component_spanning_final_fragment_pattern_adaptive_source_path_min_families: 4,
        component_spanning_final_fragment_pattern_adaptive_source_path_min_rescue_members: 4,
        component_spanning_final_fragment_pattern_adaptive_source_path_max_protected_foreign_members:
            1,
        component_spanning_final_fragment_pattern_adaptive_source_path_max_rescue_length_delta_bases:
            75,
        component_spanning_final_fragment_pattern_protected_longest_proper_units: 2,
        component_spanning_final_fragment_pattern_protected_length_slack_bases: 35,
        component_spanning_final_fragment_pattern_protected_length_cluster_separation_bases: 0,
        component_spanning_final_source_path_representative_mode:
            FinalSourcePathRepresentativeMode::ShortestClusters,
        component_spanning_final_source_path_min_novel_kmers: 0,
        component_spanning_final_source_path_length_cluster_separation_bases: 75,
        component_spanning_final_cross_gene_singleton_containment_min_coverers: 1,
        scan_revcomp_reads: true,
    })
}

fn run_inner(mut args: StitchArgs) -> Result<StitchOutputStats> {
    apply_stitch_preset(&mut args);
    let read_anchor_stats = apply_read_length_adaptive_anchor(&mut args)?;
    validate_args(&args)?;
    let records = read_fasta(&args.assembly)?;
    let mut groups = make_groups(&records);
    let mut record_group = vec![0_usize; records.len()];
    let mut record_local = vec![0_usize; records.len()];
    for (group_idx, group) in groups.iter().enumerate() {
        for (local_idx, &record_idx) in group.records.iter().enumerate() {
            record_group[record_idx] = group_idx;
            record_local[record_idx] = local_idx;
        }
    }
    let endpoint_index = if args.emit_read_thread_paths || args.extend_materialized_path_terminals {
        Some(build_endpoint_index(
            &records,
            &groups,
            args.read_thread_anchor_bases,
        )?)
    } else {
        None
    };

    let record_kmers: Vec<Vec<u64>> = records
        .iter()
        .map(|record| unique_kmers(&record.seq, args.k, false))
        .collect();
    let mut postings: HashMap<u64, Vec<usize>> = HashMap::new();
    for (record_idx, kmers) in record_kmers.iter().enumerate() {
        for &kmer in kmers {
            postings.entry(kmer).or_default().push(record_idx);
        }
    }
    let mut anchor_reads = vec![0_u32; records.len()];
    let mut read_thread_counts = HashMap::<ReadThreadKey, u32>::new();
    let mut terminal_base_counts = HashMap::<TerminalBaseKey, u32>::new();
    let mut component_read_kmer_counts = HashMap::<u64, u32>::new();
    let mut component_read_unitig_kmer_counts = HashMap::<u64, u32>::new();
    let component_spanning_selection_requested =
        args.stitch_preset == StitchPreset::ContinuousFull && !args.no_component_spanning_selection;
    let component_spanning_selection_applied = component_spanning_selection_requested
        && read_anchor_stats.observed_read_length >= COMPONENT_SPANNING_SELECTION_MIN_READ_LENGTH;
    let component_spanning_generation_enabled = args.component_spanning_candidates_out.is_some()
        || component_spanning_selection_applied
        || args.component_spanning_proper_mate_selection
        || (args.component_spanning_final_incumbent_read_overhangs
            && args.component_spanning_final_incumbent_read_overhang_max_iterations > 0);
    score_read_pairs(
        &args,
        &postings,
        &record_group,
        &record_local,
        &mut groups,
        &mut anchor_reads,
        endpoint_index.as_ref(),
        &mut read_thread_counts,
        &mut terminal_base_counts,
        &mut component_read_kmer_counts,
        &mut component_read_unitig_kmer_counts,
        component_spanning_generation_enabled,
    )?;
    if args.component_spanning_read_unitigs {
        collapse_oriented_kmer_counts(
            &component_read_unitig_kmer_counts,
            args.k,
            &mut component_read_kmer_counts,
        );
    }
    let mut component_spanning_singleton_kmers = HashSet::<u64>::new();
    let (component_spanning_candidates, mut component_spanning_stats) =
        if component_spanning_generation_enabled {
            let distinct_read_kmers = component_read_kmer_counts.len();
            if args.component_spanning_singleton_terminal_walk
                && args.component_spanning_proper_mate_selection
            {
                component_spanning_singleton_kmers.extend(
                    component_read_kmer_counts
                        .iter()
                        .filter_map(|(&kmer, &count)| (count == 1).then_some(kmer)),
                );
            }
            component_read_kmer_counts
                .retain(|_, count| *count >= args.component_spanning_min_count);
            let solid_read_kmers = component_read_kmer_counts.len();
            let (candidates, mut stats) = generate_component_spanning_candidates(
                &records,
                &component_read_kmer_counts,
                &component_read_unitig_kmer_counts,
                &args,
            );
            stats.distinct_read_kmers = distinct_read_kmers;
            stats.solid_read_kmers = solid_read_kmers;
            (candidates, stats)
        } else {
            (Vec::new(), ComponentSpanningStats::default())
        };
    component_spanning_stats.selection_requested = component_spanning_selection_requested;
    component_spanning_stats.selection_applied = component_spanning_selection_applied;
    let component_spanning_candidate_genes = if args.component_spanning_proper_mate_selection {
        component_spanning_candidates
            .iter()
            .map(|candidate| dominant_source_gene(&candidate.seq, &records))
            .collect::<Vec<_>>()
    } else {
        Vec::new()
    };
    let (
        component_spanning_proper_mate_support,
        component_spanning_proper_mate_equivalence_classes,
    ) = if args.component_spanning_proper_mate_selection {
        let (support, equivalence_classes, markers, multiplicity) =
            score_component_spanning_proper_mates(
                &args,
                &component_spanning_candidates,
                &component_spanning_candidate_genes,
                args.component_spanning_proper_mate_fragment_equivalent_containment_min_coverers
                    > 0,
            )?;
        component_spanning_stats.proper_mate_index_markers = markers;
        component_spanning_stats.proper_mate_supported_candidates = support
            .iter()
            .filter(|score| score.raw >= args.component_spanning_proper_mate_min_support)
            .count();
        component_spanning_stats.proper_mate_mapped_pairs = multiplicity.mapped_pairs;
        component_spanning_stats.proper_mate_ambiguous_pairs = multiplicity.ambiguous_pairs;
        component_spanning_stats.proper_mate_equivalence_classes = equivalence_classes.len();
        component_spanning_stats.proper_mate_equivalence_class_pair_credits = equivalence_classes
            .iter()
            .map(|class| class.count as usize)
            .sum();
        component_spanning_stats.proper_mate_max_gene_candidates_per_pair =
            multiplicity.max_gene_candidates_per_pair;
        (support, equivalence_classes)
    } else {
        (Vec::new(), Vec::new())
    };
    if let Some(path) = &args.component_spanning_candidates_out {
        write_component_spanning_candidates(
            path,
            &component_spanning_candidates,
            &component_spanning_proper_mate_support,
            &component_spanning_candidate_genes,
            &records,
            &component_read_kmer_counts,
            &component_spanning_singleton_kmers,
            args.k,
        )?;
    }
    let read_thread_candidate_edges = read_thread_counts.len();
    let read_thread_bridges = supported_read_thread_bridges(
        read_thread_counts,
        groups.len(),
        args.read_thread_min_support,
    );
    let read_thread_supported_edges: usize = read_thread_bridges.iter().map(Vec::len).sum();
    let read_thread_short_overlap_edges = read_thread_bridges
        .iter()
        .flatten()
        .filter(|edge| edge.overlap > 0)
        .count();
    let read_thread_insertion_edges = read_thread_bridges
        .iter()
        .flatten()
        .filter(|edge| !edge.insertion.is_empty())
        .count();

    let mut next_isoform = BTreeMap::<String, usize>::new();
    let mut seen_sequences = HashSet::<Vec<u8>>::new();
    for record in &records {
        next_isoform
            .entry(record.gene.clone())
            .and_modify(|value| *value = (*value).max(record.isoform + 1))
            .or_insert((record.isoform + 1).max(1));
        seen_sequences.insert(record.seq.clone());
    }

    let spacer = vec![b'N'; args.spacer_bases];
    let mut packed = Vec::<Record>::new();
    let mut details = Vec::<Candidate>::new();
    let mut candidate_count = 0_usize;
    let mut duplicate_packs = 0_usize;
    let mut stitched_pack_records = 0_usize;
    let mut stitched_pack_members = 0_usize;
    let mut stitch_overlap_filtered = 0_usize;
    let mut exact_overlap_path_records = 0_usize;
    let mut exact_overlap_path_members = 0_usize;
    let mut read_thread_path_records = 0_usize;
    let mut read_thread_path_members = 0_usize;
    let mut terminal_extended_paths = 0_usize;
    let mut terminal_prefix_added_bases = 0_usize;
    let mut terminal_suffix_added_bases = 0_usize;
    let mut selected_stats = Vec::<(usize, u64, u64, String)>::new();
    let exact_path_min_overlap = if args.exact_path_min_overlap_bases == 0 {
        args.k.saturating_sub(1).max(1)
    } else {
        args.exact_path_min_overlap_bases
    };

    for group in &groups {
        let group_idx = record_group[group.records[0]];
        let unique_counts = group_unique_counts(group, &record_kmers);
        let mut candidates = Vec::<Candidate>::new();
        let max_size = args.max_pack_records.min(group.records.len());
        for size in args.min_pack_records..=max_size {
            let mut combinations = Vec::new();
            generate_combinations(
                group.records.len(),
                size,
                0,
                &mut Vec::new(),
                &mut combinations,
            );
            for combo in combinations {
                let Some(mut candidate) = score_candidate(
                    group,
                    &records,
                    &anchor_reads,
                    &unique_counts,
                    combo,
                    args.min_pack_overlap_bases,
                ) else {
                    continue;
                };
                candidate_count += 1;
                let fraction = candidate.linked_pairs as f64 / candidate.record_pairs as f64;
                if fraction < args.min_linked_pair_fraction {
                    candidate.status = "linked_fraction_filtered".to_string();
                } else if candidate.total_links < args.min_total_pair_link_reads {
                    candidate.status = "pair_support_filtered".to_string();
                }
                candidate.detail_idx = Some(details.len());
                details.push(candidate.clone());
                if candidate.status == "ok" {
                    candidates.push(candidate);
                }
            }
        }

        candidates.sort_by(|left, right| candidate_order(left, right, group, &records));
        let mut selected = Vec::<usize>::new();
        for candidate_idx in 0..candidates.len() {
            let candidate_set = &candidates[candidate_idx].records;
            if selected.iter().any(|&prior_idx| {
                record_jaccard(candidate_set, &candidates[prior_idx].records)
                    > args.max_selected_jaccard
            }) {
                let mut filtered = candidates[candidate_idx].clone();
                filtered.status = "selection_jaccard_filtered".to_string();
                filtered.detail_idx = Some(details.len());
                details.push(filtered);
                continue;
            }
            if args.max_selected_union_records > 0 {
                let mut union = vec![false; group.records.len()];
                for &prior_idx in &selected {
                    for &record_idx in &candidates[prior_idx].records {
                        union[record_idx] = true;
                    }
                }
                for &record_idx in candidate_set {
                    union[record_idx] = true;
                }
                if union.iter().filter(|&&value| value).count() > args.max_selected_union_records {
                    let mut filtered = candidates[candidate_idx].clone();
                    filtered.status = "selection_union_filtered".to_string();
                    filtered.detail_idx = Some(details.len());
                    details.push(filtered);
                    continue;
                }
            }
            selected.push(candidate_idx);
            if selected.len() >= args.max_packs_per_group {
                break;
            }
        }
        annotate_selected_pack_jaccard(
            group,
            &selected,
            &mut candidates,
            &mut details,
            &record_kmers,
        );

        let mut stitch_rows = if args.stitch_selected_packs {
            stitch_candidates(
                group,
                &records,
                &selected,
                &mut candidates,
                &mut details,
                &args,
                &mut stitched_pack_members,
                &mut stitch_overlap_filtered,
            )
        } else {
            Vec::new()
        };
        stitched_pack_records += stitch_rows.iter().filter(|row| row.status == "ok").count();
        for &candidate_idx in &selected {
            if candidates[candidate_idx].status == "ok" {
                stitch_rows.push(candidates[candidate_idx].clone());
            }
        }

        for mut row in stitch_rows {
            if row.status != "ok" {
                continue;
            }
            let record_ids: Vec<usize> = row
                .records
                .iter()
                .map(|&local_idx| group.records[local_idx])
                .collect();
            let seq = join_records(&record_ids, &records, &spacer);
            if !seen_sequences.insert(seq.clone()) {
                duplicate_packs += 1;
                update_status(&mut row, &mut details, "duplicate_sequence");
                continue;
            }
            let isoform = *next_isoform.entry(group.gene.clone()).or_insert(1);
            *next_isoform.get_mut(&group.gene).expect("gene inserted") += 1;
            let pack_id = format!("{}_i{}", group.gene, isoform);
            row.pack_id = pack_id.clone();
            update_status(&mut row, &mut details, "selected");
            let names = record_names(&row.records, group, &records);
            let stitched = usize::from(row.stitch_member_count > 0);
            let header = format!(
                "{pack_id} pair_graph_isoform_pack=1 pair_graph_stitched_pack={stitched} \
                 pack_records={} pack_parts={names} original_pack_parts={names} \
                 stitch_member_count={} stitch_overlap_edges={} \
                 stitch_overlap_path_records={} pack_pair_score={} \
                 pack_total_pair_link_reads={}",
                row.records.len(),
                row.stitch_member_count,
                row.shape.overlap_edges,
                row.shape.longest_path,
                row.score,
                row.total_links,
            );
            selected_stats.push((
                row.records.len(),
                row.total_links,
                row.min_link,
                group.gene.clone(),
            ));
            packed.push(Record {
                name: pack_id.clone(),
                header,
                seq,
                gene: group.gene.clone(),
                component: records[group.records[0]].component.clone(),
                isoform,
            });
        }

        if args.emit_exact_overlap_paths {
            let source_canonical: HashSet<Vec<u8>> = records
                .iter()
                .chain(packed.iter())
                .map(|record| canonical_sequence(&record.seq))
                .collect();
            let paths = select_exact_overlap_paths(
                group,
                &records,
                exact_path_min_overlap,
                args.min_exact_path_records,
                args.max_exact_paths_per_group,
                &source_canonical,
            );
            for mut path in paths {
                let terminal = extend_materialized_path_terminals(
                    &mut path,
                    group_idx,
                    &terminal_base_counts,
                    args.extend_materialized_path_terminals,
                    args.terminal_extension_max_bases,
                    args.terminal_extension_min_support,
                );
                let canonical = canonical_sequence(&path.seq);
                if !seen_sequences.insert(canonical) {
                    continue;
                }
                let isoform = *next_isoform.entry(group.gene.clone()).or_insert(1);
                *next_isoform.get_mut(&group.gene).expect("gene inserted") += 1;
                let path_id = format!("{}_i{}", group.gene, isoform);
                let names = path
                    .nodes
                    .iter()
                    .map(|node| records[group.records[node.local]].name.as_str())
                    .collect::<Vec<_>>()
                    .join(",");
                let orientations = path
                    .nodes
                    .iter()
                    .map(|node| if node.reverse { "-" } else { "+" })
                    .collect::<Vec<_>>()
                    .join(",");
                let overlaps = path
                    .overlaps
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",");
                let header = format!(
                    "{path_id} exact_overlap_path=1 path_record_count={} \
                     path_records={names} path_orientations={orientations} \
                     path_overlaps={overlaps} path_min_pair_support={} \
                     path_total_pair_support={} terminal_prefix_bases={} \
                     terminal_suffix_bases={} terminal_prefix_min_support={} \
                     terminal_suffix_min_support={}",
                    path.nodes.len(),
                    path.min_pair_support,
                    path.total_pair_support,
                    terminal.prefix.len(),
                    terminal.suffix.len(),
                    terminal.prefix_min_support,
                    terminal.suffix_min_support,
                );
                record_terminal_extension_stats(
                    &terminal,
                    &mut terminal_extended_paths,
                    &mut terminal_prefix_added_bases,
                    &mut terminal_suffix_added_bases,
                );
                exact_overlap_path_records += 1;
                exact_overlap_path_members += path.nodes.len();
                packed.push(Record {
                    name: path_id,
                    header,
                    seq: path.seq,
                    gene: group.gene.clone(),
                    component: records[group.records[0]].component.clone(),
                    isoform,
                });
            }
        }

        if args.emit_read_thread_paths {
            let source_canonical: HashSet<Vec<u8>> = records
                .iter()
                .chain(packed.iter())
                .map(|record| canonical_sequence(&record.seq))
                .collect();
            let paths = select_read_thread_paths(
                group,
                &records,
                exact_path_min_overlap,
                args.min_exact_path_records,
                args.max_read_thread_paths_per_group,
                &source_canonical,
                &read_thread_bridges[group_idx],
            );
            for mut path in paths {
                let terminal = extend_materialized_path_terminals(
                    &mut path,
                    group_idx,
                    &terminal_base_counts,
                    args.extend_materialized_path_terminals,
                    args.terminal_extension_max_bases,
                    args.terminal_extension_min_support,
                );
                let canonical = canonical_sequence(&path.seq);
                if !seen_sequences.insert(canonical) {
                    continue;
                }
                let isoform = *next_isoform.entry(group.gene.clone()).or_insert(1);
                *next_isoform.get_mut(&group.gene).expect("gene inserted") += 1;
                let path_id = format!("{}_i{}", group.gene, isoform);
                let names = path
                    .nodes
                    .iter()
                    .map(|node| records[group.records[node.local]].name.as_str())
                    .collect::<Vec<_>>()
                    .join(",");
                let orientations = path
                    .nodes
                    .iter()
                    .map(|node| if node.reverse { "-" } else { "+" })
                    .collect::<Vec<_>>()
                    .join(",");
                let overlaps = path
                    .overlaps
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(",");
                let header = format!(
                    "{path_id} read_thread_path=1 path_record_count={} \
                     path_records={names} path_orientations={orientations} \
                     path_overlaps={overlaps} path_min_pair_support={} \
                     path_total_pair_support={} path_thread_edges={} \
                     path_min_thread_support={} path_total_thread_support={} \
                     path_connector_bases={} terminal_prefix_bases={} \
                     terminal_suffix_bases={} terminal_prefix_min_support={} \
                     terminal_suffix_min_support={}",
                    path.nodes.len(),
                    path.min_pair_support,
                    path.total_pair_support,
                    path.thread_edges,
                    path.min_thread_support,
                    path.total_thread_support,
                    path.connector_bases,
                    terminal.prefix.len(),
                    terminal.suffix.len(),
                    terminal.prefix_min_support,
                    terminal.suffix_min_support,
                );
                record_terminal_extension_stats(
                    &terminal,
                    &mut terminal_extended_paths,
                    &mut terminal_prefix_added_bases,
                    &mut terminal_suffix_added_bases,
                );
                read_thread_path_records += 1;
                read_thread_path_members += path.nodes.len();
                packed.push(Record {
                    name: path_id,
                    header,
                    seq: path.seq,
                    gene: group.gene.clone(),
                    component: records[group.records[0]].component.clone(),
                    isoform,
                });
            }
        }
    }

    let materialized_candidates = packed
        .iter()
        .filter(|record| is_materialized_path(record))
        .count();
    let selected_materialized = if args.residual_select_materialized_paths {
        residual_select_materialized_paths(&packed, args.k, args.max_materialized_paths_per_group)
    } else {
        packed
            .iter()
            .enumerate()
            .filter_map(|(index, record)| is_materialized_path(record).then_some(index))
            .collect()
    };
    let selected_groups: HashSet<&str> = selected_materialized
        .iter()
        .map(|&index| packed[index].gene.as_str())
        .collect();
    let retained_sources: Vec<&Record> = records
        .iter()
        .filter(|record| {
            !args.materialized_paths_only || !selected_groups.contains(record.gene.as_str())
        })
        .collect();
    let retained_packed: Vec<&Record> = packed
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            if is_materialized_path(record) {
                return selected_materialized.contains(&index).then_some(record);
            }
            (!args.materialized_paths_only || !selected_groups.contains(record.gene.as_str()))
                .then_some(record)
        })
        .collect();
    let suppressed_sources = records.len() - retained_sources.len();
    let suppressed_packs = packed
        .iter()
        .filter(|record| {
            !is_materialized_path(record)
                && args.materialized_paths_only
                && selected_groups.contains(record.gene.as_str())
        })
        .count();
    let current_records: Vec<Record> = retained_sources
        .iter()
        .copied()
        .chain(retained_packed.iter().copied())
        .cloned()
        .collect();
    let final_records = if component_spanning_selection_applied {
        select_component_spanning_output(
            current_records,
            &component_spanning_candidates,
            &records,
            &component_read_kmer_counts,
            &component_spanning_proper_mate_support,
            &component_spanning_candidate_genes,
            args.k,
            &mut component_spanning_stats,
        )
    } else {
        current_records
    };
    let final_records = if args.component_spanning_proper_mate_selection
        && !args.component_spanning_proper_mate_additive
    {
        add_component_spanning_proper_mate_candidates(
            final_records,
            &component_spanning_candidates,
            &component_spanning_proper_mate_support,
            &component_spanning_proper_mate_equivalence_classes,
            &component_spanning_candidate_genes,
            &records,
            &component_read_kmer_counts,
            &component_spanning_singleton_kmers,
            &args,
            &mut component_spanning_stats,
        )
    } else {
        final_records
    };
    let final_records = add_read_thread_long_terminal_variants(
        final_records,
        &component_read_kmer_counts,
        &component_spanning_singleton_kmers,
        &args,
    );
    let final_records = compact_bounded_final_containments(
        final_records,
        args.component_spanning_final_containment_min_coverers,
        args.component_spanning_final_containment_max_coverer_added_bases,
        &mut component_spanning_stats,
    );
    let final_records = compact_final_path_kmer_containments(
        final_records,
        args.component_spanning_final_path_kmer_containment_min_coverers,
        args.component_spanning_final_path_kmer_containment_very_low_confidence_fractional_per_raw_percent,
        args.component_spanning_final_path_kmer_containment_very_low_confidence_max_family_units,
        args.component_spanning_final_path_kmer_containment_low_confidence_fractional_per_raw_percent,
        args.component_spanning_final_path_kmer_containment_low_confidence_max_family_units,
        args.component_spanning_final_path_kmer_containment_high_confidence_max_length_delta,
        args.component_spanning_final_path_kmer_containment_backup_terminal_min_separation_bases,
        args.k,
        &mut component_spanning_stats,
    );
    let fragment_compaction =
        compact_final_fragment_patterns(final_records, &args, &mut component_spanning_stats)?;
    let mut final_records = compact_post_fragment_records(
        fragment_compaction.selected,
        &args,
        &mut component_spanning_stats,
    );
    if let Some(reference_records) = fragment_compaction.reference {
        let mut reference_stats = ComponentSpanningStats::default();
        let reference_records =
            compact_post_fragment_records(reference_records, &args, &mut reference_stats);
        final_records = rescue_final_continuous_cover_reference_records(
            final_records,
            reference_records,
            args.component_spanning_final_fragment_pattern_continuous_cover_max_added_bases,
            args.component_spanning_final_fragment_pattern_continuous_cover_unconditional_max_added_bases,
            args.component_spanning_final_fragment_pattern_continuous_cover_min_incompatible_support_percent,
            &mut component_spanning_stats,
        );
    }
    final_records = compact_final_evidence_budget(
        final_records,
        args.component_spanning_final_fragment_pattern_selection_mode
            == FinalFragmentPatternSelectionMode::Likelihood,
        args.k,
        &mut component_spanning_stats,
    );
    if args.component_spanning_proper_mate_selection && args.component_spanning_proper_mate_additive
    {
        let baseline = final_records;
        let (
            source1_short_accepted,
            source1_short_candidate_variants,
            source1_short_accepted_variants,
        ) = if args.component_spanning_proper_mate_singleton_tip_source1_short_ladders {
            collect_component_spanning_proper_mate_singleton_tip_source1_short_ladders(
                &component_spanning_candidates,
                &component_spanning_proper_mate_support,
                &component_spanning_candidate_genes,
                &records,
                &component_read_kmer_counts,
                &component_spanning_singleton_kmers,
                args.k,
            )
        } else {
            (HashMap::new(), 0, 0)
        };
        let (source2_accepted, source2_candidate_variants, source2_accepted_variants) =
            if args.component_spanning_proper_mate_singleton_tip_source2_ladders {
                collect_component_spanning_proper_mate_singleton_tip_source2_ladders(
                    &component_spanning_candidates,
                    &component_spanning_proper_mate_support,
                    &component_spanning_candidate_genes,
                    &records,
                    &component_read_kmer_counts,
                    &component_spanning_singleton_kmers,
                    args.k,
                )
            } else {
                (HashMap::new(), 0, 0)
            };
        let selected = add_component_spanning_proper_mate_candidates(
            baseline.clone(),
            &component_spanning_candidates,
            &component_spanning_proper_mate_support,
            &component_spanning_proper_mate_equivalence_classes,
            &component_spanning_candidate_genes,
            &records,
            &component_read_kmer_counts,
            &component_spanning_singleton_kmers,
            &args,
            &mut component_spanning_stats,
        );
        let source1_short_variants =
            if args.component_spanning_proper_mate_singleton_tip_source1_short_ladders {
                collect_raw_proper_mate_singleton_tip_ladder_variants(
                    &component_spanning_candidates,
                    &component_spanning_proper_mate_support,
                    &component_spanning_candidate_genes,
                    &records,
                    &source1_short_accepted,
                    &component_read_kmer_counts,
                    &component_spanning_singleton_kmers,
                    args.k,
                )
            } else {
                Vec::new()
            };
        let source2_variants = if args.component_spanning_proper_mate_singleton_tip_source2_ladders
        {
            collect_selected_proper_mate_singleton_tip_ladder_variants(
                &selected,
                &source2_accepted,
                &component_read_kmer_counts,
                &component_spanning_singleton_kmers,
                args.k,
            )
        } else {
            Vec::new()
        };
        let (combined, added, filtered) = preserve_additive_records(
            baseline,
            selected,
            args.component_spanning_proper_mate_additive_min_fractional_support,
            args.component_spanning_proper_mate_additive_max_source_records,
        );
        let (
            combined,
            singleton_tip_added,
            singleton_tip_redundant_filtered,
            source1_short_added,
            source2_added,
        ) = if args.component_spanning_proper_mate_singleton_tip_variants {
            append_selected_proper_mate_singleton_tip_variants(
                combined,
                &source1_short_variants,
                &source2_variants,
                &component_read_kmer_counts,
                &component_spanning_singleton_kmers,
                args.k,
            )
        } else {
            (combined, 0, 0, 0, 0)
        };
        component_spanning_stats.proper_mate_singleton_tip_records = singleton_tip_added;
        component_spanning_stats.proper_mate_singleton_tip_redundant_filtered_records =
            singleton_tip_redundant_filtered;
        component_spanning_stats.proper_mate_singleton_tip_source1_short_candidate_variants =
            source1_short_candidate_variants;
        component_spanning_stats.proper_mate_singleton_tip_source1_short_accepted_variants =
            source1_short_accepted_variants;
        component_spanning_stats.proper_mate_singleton_tip_source1_short_records =
            source1_short_added;
        component_spanning_stats.proper_mate_singleton_tip_source2_candidate_variants =
            source2_candidate_variants;
        component_spanning_stats.proper_mate_singleton_tip_source2_accepted_variants =
            source2_accepted_variants;
        component_spanning_stats.proper_mate_singleton_tip_source2_records = source2_added;
        final_records = combined;
        component_spanning_stats.proper_mate_additive_records = added + singleton_tip_added;
        component_spanning_stats.proper_mate_additive_filtered_candidates = filtered;
    }
    if args.component_spanning_final_incumbent_dominant_terminal_variants {
        let (completed, terminal_stats) = append_final_incumbent_dominant_terminal_variants(
            final_records,
            &component_read_kmer_counts,
            args.k,
        );
        final_records = completed;
        component_spanning_stats.final_incumbent_dominant_terminal_records = terminal_stats.records;
        component_spanning_stats.final_incumbent_dominant_terminal_long_candidates =
            terminal_stats.long_candidates;
        component_spanning_stats.final_incumbent_dominant_terminal_long_family_groups =
            terminal_stats.long_family_groups;
        component_spanning_stats
            .final_incumbent_dominant_terminal_long_family_filtered_candidates =
            terminal_stats.long_family_filtered_candidates;
        component_spanning_stats.final_incumbent_dominant_terminal_long_family_records =
            terminal_stats.long_family_records;
        component_spanning_stats.final_incumbent_dominant_terminal_redundant_filtered_records =
            terminal_stats.redundant_filtered_records;
        component_spanning_stats.final_incumbent_dominant_terminal_prefix_bases =
            terminal_stats.prefix_bases;
        component_spanning_stats.final_incumbent_dominant_terminal_suffix_bases =
            terminal_stats.suffix_bases;
    }
    if args.component_spanning_terminal_source_rejoin {
        let (rejoined, replaced, prefix_bases, suffix_bases) =
            apply_final_terminal_source_rejoins(final_records, &records, &args)?;
        final_records = rejoined;
        component_spanning_stats.terminal_source_rejoined_candidates = replaced;
        component_spanning_stats.terminal_source_rejoin_prefix_bases = prefix_bases;
        component_spanning_stats.terminal_source_rejoin_suffix_bases = suffix_bases;
    }
    if component_spanning_selection_applied && !args.no_component_spanning_cross_group_rescue {
        let (rescued, candidates, explained_records, added_bases) =
            add_cross_group_continuous_rescues(
                final_records,
                &component_spanning_candidates,
                None,
                &component_read_kmer_counts,
                args.k,
                read_anchor_stats
                    .observed_read_length
                    .saturating_mul(COMPONENT_SPANNING_CROSS_GROUP_RESCUE_MIN_READ_LENGTHS),
            );
        final_records = rescued;
        component_spanning_stats.cross_group_rescue_candidates = candidates;
        component_spanning_stats.cross_group_rescue_explained_records = explained_records;
        component_spanning_stats.cross_group_rescue_added_bases = added_bases;
    }
    if args.component_spanning_proper_mate_second_order_singleton_rejoins {
        let (rejoins, extension_candidates, eligible_pairs) =
            collect_component_spanning_proper_mate_second_order_singleton_rejoins(
                &final_records,
                &component_spanning_candidates,
                &component_spanning_proper_mate_support,
                &component_spanning_candidate_genes,
                &records,
                &component_read_kmer_counts,
                &component_spanning_singleton_kmers,
                args.k,
            );
        let accepted_rejoins = rejoins.len();
        let (rejoined, added, redundant_filtered) =
            append_component_spanning_proper_mate_second_order_singleton_rejoins(
                final_records,
                &rejoins,
            );
        final_records = rejoined;
        component_spanning_stats.proper_mate_second_order_extension_candidates =
            extension_candidates;
        component_spanning_stats.proper_mate_second_order_eligible_pairs = eligible_pairs;
        component_spanning_stats.proper_mate_second_order_accepted_rejoins = accepted_rejoins;
        component_spanning_stats.proper_mate_second_order_records = added;
        component_spanning_stats.proper_mate_second_order_redundant_filtered_records =
            redundant_filtered;
    }
    if args.component_spanning_final_candidate_terminal_replacements {
        let (replaced, eligible, records_replaced, redundant, prefix_bases, suffix_bases) =
            replace_final_candidate_terminal_containers(
                final_records,
                &component_spanning_candidates,
                &component_spanning_proper_mate_support,
                &component_spanning_candidate_genes,
                &records,
            );
        final_records = replaced;
        component_spanning_stats.final_candidate_terminal_eligible_candidates = eligible;
        component_spanning_stats.final_candidate_terminal_replaced_records = records_replaced;
        component_spanning_stats.final_candidate_terminal_redundant_filtered_records = redundant;
        component_spanning_stats.final_candidate_terminal_prefix_bases = prefix_bases;
        component_spanning_stats.final_candidate_terminal_suffix_bases = suffix_bases;
    }
    if args.component_spanning_final_incumbent_read_overhangs
        && args.component_spanning_final_incumbent_read_overhang_max_iterations > 0
    {
        let FinalReadOverhangExtensionResult {
            records: extended,
            eligible_records,
            extended_records,
            prefix_bases,
            suffix_bases,
            scan_passes,
            short_eligible_records,
            short_mate_activated_records,
            long_eligible_records,
            long_chain_records,
            long_chain_extra_prefix_bases,
            long_chain_extra_suffix_bases,
        } = extend_final_incumbent_read_overhangs(
            final_records,
            &args.left,
            args.right.as_deref(),
            args.revcomp_left,
            args.revcomp_right,
            read_anchor_stats.observed_read_length,
            args.k,
            &component_read_kmer_counts,
            args.component_spanning_final_incumbent_read_overhang_max_iterations,
            args.component_spanning_final_incumbent_short_mate_read_overhangs,
            args.component_spanning_final_incumbent_long_read_overhangs,
        )?;
        final_records = extended;
        component_spanning_stats.final_incumbent_read_overhang_eligible_records = eligible_records;
        component_spanning_stats.final_incumbent_read_overhang_extended_records = extended_records;
        component_spanning_stats.final_incumbent_read_overhang_prefix_bases = prefix_bases;
        component_spanning_stats.final_incumbent_read_overhang_suffix_bases = suffix_bases;
        component_spanning_stats.final_incumbent_read_overhang_scan_passes = scan_passes;
        component_spanning_stats.final_incumbent_read_overhang_short_eligible_records =
            short_eligible_records;
        component_spanning_stats.final_incumbent_read_overhang_short_mate_activated_records =
            short_mate_activated_records;
        component_spanning_stats.final_incumbent_read_overhang_long_eligible_records =
            long_eligible_records;
        component_spanning_stats.final_incumbent_read_overhang_long_chain_records =
            long_chain_records;
        component_spanning_stats.final_incumbent_read_overhang_long_chain_extra_prefix_bases =
            long_chain_extra_prefix_bases;
        component_spanning_stats.final_incumbent_read_overhang_long_chain_extra_suffix_bases =
            long_chain_extra_suffix_bases;
    }
    // Run this replacement after all rejection stages so the completed incumbent is not
    // mistaken for an extra unphased candidate by the earlier family filters.
    if args.component_spanning_final_incumbent_dominant_terminal_variants {
        let (completed, short_opposite_stats) =
            replace_final_incumbent_short_opposite_tip_completions(
                final_records,
                &component_read_kmer_counts,
                args.k,
            );
        final_records = completed;
        component_spanning_stats.final_incumbent_dominant_terminal_short_opposite_candidates =
            short_opposite_stats.candidates;
        component_spanning_stats
            .final_incumbent_dominant_terminal_short_opposite_replaced_records =
            short_opposite_stats.replaced_records;
        component_spanning_stats
            .final_incumbent_dominant_terminal_short_opposite_redundant_filtered_records =
            short_opposite_stats.redundant_filtered_records;
        component_spanning_stats.final_incumbent_dominant_terminal_records +=
            short_opposite_stats.replaced_records;
        component_spanning_stats.final_incumbent_dominant_terminal_redundant_filtered_records +=
            short_opposite_stats.redundant_filtered_records;
        component_spanning_stats.final_incumbent_dominant_terminal_prefix_bases +=
            short_opposite_stats.prefix_bases;
        component_spanning_stats.final_incumbent_dominant_terminal_suffix_bases +=
            short_opposite_stats.suffix_bases;

        let (completed, long_prefix_stats) = replace_final_incumbent_long_prefix_completions(
            final_records,
            &component_read_kmer_counts,
            read_anchor_stats.observed_read_length,
            args.k,
        );
        final_records = completed;
        component_spanning_stats.final_incumbent_dominant_terminal_long_prefix_candidates =
            long_prefix_stats.candidates;
        component_spanning_stats.final_incumbent_dominant_terminal_long_prefix_replaced_records =
            long_prefix_stats.replaced_records;
        component_spanning_stats
            .final_incumbent_dominant_terminal_long_prefix_redundant_filtered_records =
            long_prefix_stats.redundant_filtered_records;
        component_spanning_stats.final_incumbent_dominant_terminal_records +=
            long_prefix_stats.replaced_records;
        component_spanning_stats.final_incumbent_dominant_terminal_redundant_filtered_records +=
            long_prefix_stats.redundant_filtered_records;
        component_spanning_stats.final_incumbent_dominant_terminal_prefix_bases +=
            long_prefix_stats.prefix_bases;

        let FinalLongPrefixPhasedOverhangResult {
            records: extended,
            eligible_records,
            candidate_sides,
            replaced_records,
            redundant_filtered_records,
            prefix_bases,
            suffix_bases,
            selected_two_sided_eligible_records,
            selected_two_sided_candidate_records,
            selected_two_sided_replaced_records,
            selected_two_sided_redundant_filtered_records,
            selected_two_sided_prefix_bases,
            selected_two_sided_suffix_bases,
            selected_strong_candidate_records,
            selected_strong_replaced_records,
            selected_strong_redundant_filtered_records,
            selected_strong_prefix_bases,
            selected_strong_suffix_bases,
            proper_mate_unique_eligible_records,
            proper_mate_unique_candidate_records,
            proper_mate_unique_replaced_records,
            proper_mate_unique_redundant_filtered_records,
            proper_mate_unique_prefix_bases,
            proper_mate_unique_suffix_bases,
            transformed_nested_eligible_records,
            transformed_nested_candidate_records,
            transformed_nested_replaced_records,
            transformed_nested_redundant_filtered_records,
            transformed_nested_prefix_bases,
            transformed_nested_suffix_bases,
            transformed_nested_scan_passes,
            transformed_nested_second_round_candidate_records,
            transformed_nested_second_round_replaced_records,
            transformed_nested_second_round_redundant_filtered_records,
            transformed_nested_second_round_prefix_bases,
            transformed_nested_second_round_suffix_bases,
        } = extend_final_long_prefix_phased_overhangs(
            final_records,
            &args.left,
            args.right.as_deref(),
            args.revcomp_left,
            args.revcomp_right,
            args.k,
        )?;
        final_records = extended;
        component_spanning_stats.final_long_prefix_phased_overhang_eligible_records =
            eligible_records;
        component_spanning_stats.final_long_prefix_phased_overhang_candidate_sides =
            candidate_sides;
        component_spanning_stats.final_long_prefix_phased_overhang_replaced_records =
            replaced_records;
        component_spanning_stats.final_long_prefix_phased_overhang_redundant_filtered_records =
            redundant_filtered_records;
        component_spanning_stats.final_long_prefix_phased_overhang_prefix_bases = prefix_bases;
        component_spanning_stats.final_long_prefix_phased_overhang_suffix_bases = suffix_bases;
        component_spanning_stats.final_selected_two_sided_phased_overhang_eligible_records =
            selected_two_sided_eligible_records;
        component_spanning_stats.final_selected_two_sided_phased_overhang_candidate_records =
            selected_two_sided_candidate_records;
        component_spanning_stats.final_selected_two_sided_phased_overhang_replaced_records =
            selected_two_sided_replaced_records;
        component_spanning_stats
            .final_selected_two_sided_phased_overhang_redundant_filtered_records =
            selected_two_sided_redundant_filtered_records;
        component_spanning_stats.final_selected_two_sided_phased_overhang_prefix_bases =
            selected_two_sided_prefix_bases;
        component_spanning_stats.final_selected_two_sided_phased_overhang_suffix_bases =
            selected_two_sided_suffix_bases;
        component_spanning_stats.final_selected_strong_phased_overhang_candidate_records =
            selected_strong_candidate_records;
        component_spanning_stats.final_selected_strong_phased_overhang_replaced_records =
            selected_strong_replaced_records;
        component_spanning_stats.final_selected_strong_phased_overhang_redundant_filtered_records =
            selected_strong_redundant_filtered_records;
        component_spanning_stats.final_selected_strong_phased_overhang_prefix_bases =
            selected_strong_prefix_bases;
        component_spanning_stats.final_selected_strong_phased_overhang_suffix_bases =
            selected_strong_suffix_bases;
        component_spanning_stats.final_proper_mate_unique_phased_overhang_eligible_records =
            proper_mate_unique_eligible_records;
        component_spanning_stats.final_proper_mate_unique_phased_overhang_candidate_records =
            proper_mate_unique_candidate_records;
        component_spanning_stats.final_proper_mate_unique_phased_overhang_replaced_records =
            proper_mate_unique_replaced_records;
        component_spanning_stats
            .final_proper_mate_unique_phased_overhang_redundant_filtered_records =
            proper_mate_unique_redundant_filtered_records;
        component_spanning_stats.final_proper_mate_unique_phased_overhang_prefix_bases =
            proper_mate_unique_prefix_bases;
        component_spanning_stats.final_proper_mate_unique_phased_overhang_suffix_bases =
            proper_mate_unique_suffix_bases;
        component_spanning_stats.final_transformed_nested_phased_overhang_eligible_records =
            transformed_nested_eligible_records;
        component_spanning_stats.final_transformed_nested_phased_overhang_candidate_records =
            transformed_nested_candidate_records;
        component_spanning_stats.final_transformed_nested_phased_overhang_replaced_records =
            transformed_nested_replaced_records;
        component_spanning_stats
            .final_transformed_nested_phased_overhang_redundant_filtered_records =
            transformed_nested_redundant_filtered_records;
        component_spanning_stats.final_transformed_nested_phased_overhang_prefix_bases =
            transformed_nested_prefix_bases;
        component_spanning_stats.final_transformed_nested_phased_overhang_suffix_bases =
            transformed_nested_suffix_bases;
        component_spanning_stats.final_transformed_nested_phased_overhang_scan_passes =
            transformed_nested_scan_passes;
        component_spanning_stats
            .final_transformed_nested_phased_overhang_second_round_candidate_records =
            transformed_nested_second_round_candidate_records;
        component_spanning_stats
            .final_transformed_nested_phased_overhang_second_round_replaced_records =
            transformed_nested_second_round_replaced_records;
        component_spanning_stats
            .final_transformed_nested_phased_overhang_second_round_redundant_filtered_records =
            transformed_nested_second_round_redundant_filtered_records;
        component_spanning_stats
            .final_transformed_nested_phased_overhang_second_round_prefix_bases =
            transformed_nested_second_round_prefix_bases;
        component_spanning_stats
            .final_transformed_nested_phased_overhang_second_round_suffix_bases =
            transformed_nested_second_round_suffix_bases;

        let (completed, near_containment_stats) =
            append_final_same_provenance_near_containment_unions(final_records);
        final_records = completed;
        component_spanning_stats.final_same_provenance_near_containment_candidate_records =
            near_containment_stats.candidate_records;
        component_spanning_stats.final_same_provenance_near_containment_added_records =
            near_containment_stats.added_records;
        component_spanning_stats.final_same_provenance_near_containment_novel_bases =
            near_containment_stats.novel_bases;

        let (completed, internal_completion_stats) =
            append_final_cross_isoform_internal_completions(
                final_records,
                &component_spanning_candidates,
                &component_spanning_proper_mate_support,
                &component_spanning_candidate_genes,
                &records,
                args.k,
            );
        final_records = completed;
        component_spanning_stats.final_cross_isoform_internal_completion_structural_candidates =
            internal_completion_stats.structural_candidates;
        component_spanning_stats
            .final_cross_isoform_internal_completion_family_dominated_candidates =
            internal_completion_stats.family_dominated_candidates;
        component_spanning_stats.final_cross_isoform_internal_completion_eligible_candidates =
            internal_completion_stats.eligible_candidates;
        component_spanning_stats.final_cross_isoform_internal_completion_added_records =
            internal_completion_stats.added_records;
        component_spanning_stats.final_cross_isoform_internal_completion_added_bases =
            internal_completion_stats.added_bases;

        let (completed, nested_completion_stats) =
            replace_final_cross_source_nested_internal_completions(
                final_records,
                &component_spanning_candidates,
                &component_spanning_proper_mate_support,
                &component_spanning_candidate_genes,
                &records,
                read_anchor_stats.observed_read_length,
                args.k,
            );
        final_records = completed;
        component_spanning_stats
            .final_cross_source_nested_internal_completion_structural_candidates =
            nested_completion_stats.structural_candidates;
        component_spanning_stats
            .final_cross_source_nested_internal_completion_corroborated_candidates =
            nested_completion_stats.corroborated_candidates;
        component_spanning_stats.final_cross_source_nested_internal_completion_replaced_records =
            nested_completion_stats.replaced_records;
        component_spanning_stats.final_cross_source_nested_internal_completion_added_bases =
            nested_completion_stats.added_bases;

        let (completed, rectangle_completion_stats) = append_final_bridge_rectangle_completions(
            final_records,
            &component_spanning_candidates,
            &component_spanning_proper_mate_support,
            &component_spanning_proper_mate_equivalence_classes,
            &component_spanning_candidate_genes,
            &records,
            args.k,
        );
        final_records = completed;
        component_spanning_stats.final_bridge_rectangle_completion_structural_families =
            rectangle_completion_stats.structural_families;
        component_spanning_stats.final_bridge_rectangle_completion_complete_rectangles =
            rectangle_completion_stats.complete_rectangles;
        component_spanning_stats.final_bridge_rectangle_completion_missing_cell_candidates =
            rectangle_completion_stats.missing_cell_candidates;
        component_spanning_stats.final_bridge_rectangle_completion_corroborated_candidates =
            rectangle_completion_stats.corroborated_candidates;
        component_spanning_stats.final_bridge_rectangle_completion_added_records =
            rectangle_completion_stats.added_records;
        component_spanning_stats.final_bridge_rectangle_completion_added_bases =
            rectangle_completion_stats.added_bases;

        let (completed, missing_gene_rectangle_stats) =
            append_final_missing_gene_rectangle_completions(
                final_records,
                &component_spanning_candidates,
                &component_spanning_proper_mate_support,
                &component_spanning_proper_mate_equivalence_classes,
                &component_spanning_candidate_genes,
                &records,
            );
        final_records = completed;
        component_spanning_stats.final_missing_gene_rectangle_completion_structural_groups =
            missing_gene_rectangle_stats.structural_groups;
        component_spanning_stats.final_missing_gene_rectangle_completion_complete_rectangles =
            missing_gene_rectangle_stats.complete_rectangles;
        component_spanning_stats.final_missing_gene_rectangle_completion_one_source_candidates =
            missing_gene_rectangle_stats.one_source_candidates;
        component_spanning_stats.final_missing_gene_rectangle_completion_corroborated_candidates =
            missing_gene_rectangle_stats.corroborated_candidates;
        component_spanning_stats.final_missing_gene_rectangle_completion_added_records =
            missing_gene_rectangle_stats.added_records;
        component_spanning_stats.final_missing_gene_rectangle_completion_added_bases =
            missing_gene_rectangle_stats.added_bases;

        let (completed, foreign_split_rectangle_stats) =
            append_final_foreign_split_rectangle_completions(
                final_records,
                &component_spanning_candidates,
                &component_spanning_proper_mate_support,
                &component_spanning_proper_mate_equivalence_classes,
                &component_spanning_candidate_genes,
                &records,
                args.k,
            );
        final_records = completed;
        component_spanning_stats.final_foreign_split_rectangle_structural_families =
            foreign_split_rectangle_stats.structural_families;
        component_spanning_stats.final_foreign_split_rectangle_complete_rectangles =
            foreign_split_rectangle_stats.complete_rectangles;
        component_spanning_stats.final_foreign_split_rectangle_retained_source_families =
            foreign_split_rectangle_stats.retained_source_families;
        component_spanning_stats.final_foreign_split_rectangle_all_missing_families =
            foreign_split_rectangle_stats.all_missing_families;
        component_spanning_stats.final_foreign_split_rectangle_single_missing_candidates =
            foreign_split_rectangle_stats.single_missing_candidates;
        component_spanning_stats.final_foreign_split_rectangle_corroborated_candidates =
            foreign_split_rectangle_stats.corroborated_candidates;
        component_spanning_stats.final_foreign_split_rectangle_added_records =
            foreign_split_rectangle_stats.added_records;
        component_spanning_stats.final_foreign_split_rectangle_added_bases =
            foreign_split_rectangle_stats.added_bases;

        let (completed, foreign_family_leader_stats) =
            append_final_foreign_family_leader_completions(
                final_records,
                &component_spanning_candidates,
                &component_spanning_proper_mate_support,
                &component_spanning_candidate_genes,
                &records,
            );
        final_records = completed;
        component_spanning_stats.final_foreign_family_leader_structural_candidates =
            foreign_family_leader_stats.structural_candidates;
        component_spanning_stats.final_foreign_family_leader_families =
            foreign_family_leader_stats.families;
        component_spanning_stats.final_foreign_family_leader_unique_pareto_leaders =
            foreign_family_leader_stats.unique_pareto_leaders;
        component_spanning_stats.final_foreign_family_leader_retained_source_leaders =
            foreign_family_leader_stats.retained_source_leaders;
        component_spanning_stats.final_foreign_family_leader_corroborated_candidates =
            foreign_family_leader_stats.corroborated_candidates;
        component_spanning_stats.final_foreign_family_leader_added_records =
            foreign_family_leader_stats.added_records;
        component_spanning_stats.final_foreign_family_leader_added_bases =
            foreign_family_leader_stats.added_bases;
    }
    if component_spanning_selection_applied {
        let previously_added =
            component_spanning_stats.selection_undercovered_gene_family_selected_records;
        let (completed, undercovered_genes) = append_final_undercovered_gene_family_candidates(
            final_records,
            &component_spanning_candidates,
            &records,
            &component_read_kmer_counts,
            &component_spanning_proper_mate_support,
            &component_spanning_candidate_genes,
            args.k,
            &mut component_spanning_stats,
        );
        final_records = completed;
        if component_spanning_stats.selection_undercovered_gene_family_selected_records
            > previously_added
            && !args.no_component_spanning_cross_group_rescue
        {
            let (rescued, candidates, explained_records, added_bases) =
                add_cross_group_continuous_rescues(
                    final_records,
                    &component_spanning_candidates,
                    Some((&component_spanning_candidate_genes, &undercovered_genes)),
                    &component_read_kmer_counts,
                    args.k,
                    read_anchor_stats
                        .observed_read_length
                        .saturating_mul(COMPONENT_SPANNING_CROSS_GROUP_RESCUE_MIN_READ_LENGTHS),
                );
            final_records = rescued;
            component_spanning_stats.cross_group_rescue_candidates += candidates;
            component_spanning_stats.cross_group_rescue_explained_records += explained_records;
            component_spanning_stats.cross_group_rescue_added_bases += added_bases;
        }
    }
    let output_records = final_records.len();
    let output_stats = stitch_output_stats(final_records.iter());
    write_fasta(&args.out, final_records.iter())?;
    write_details(&args.detail_out, &details, &groups, &records)?;
    write_summary(
        &args.summary_out,
        &args,
        records.len(),
        output_records,
        groups.len(),
        candidate_count,
        &selected_stats,
        duplicate_packs,
        stitched_pack_records,
        stitched_pack_members,
        stitch_overlap_filtered,
        exact_overlap_path_records,
        exact_overlap_path_members,
        read_thread_candidate_edges,
        read_thread_supported_edges,
        read_thread_short_overlap_edges,
        read_thread_insertion_edges,
        read_thread_path_records,
        read_thread_path_members,
        read_anchor_stats,
        terminal_extended_paths,
        terminal_prefix_added_bases,
        terminal_suffix_added_bases,
        materialized_candidates,
        selected_materialized.len(),
        materialized_candidates - selected_materialized.len(),
        suppressed_sources,
        suppressed_packs,
        component_spanning_stats,
    )?;
    Ok(output_stats)
}

fn apply_read_length_adaptive_anchor(args: &mut StitchArgs) -> Result<ReadAnchorStats> {
    if args.stitch_preset != StitchPreset::ContinuousFull || !args.emit_read_thread_paths {
        return Ok(ReadAnchorStats::default());
    }
    let observed_read_length = first_read_length(&args.left)?;
    if args.no_read_length_adaptive_anchor {
        return Ok(ReadAnchorStats {
            observed_read_length,
            adaptive: false,
        });
    }
    let selected = continuous_full_read_thread_anchor(observed_read_length);
    let adaptive = selected != args.read_thread_anchor_bases;
    args.read_thread_anchor_bases = selected;
    Ok(ReadAnchorStats {
        observed_read_length,
        adaptive,
    })
}

fn continuous_full_read_thread_anchor(read_length: usize) -> usize {
    if read_length >= 140 {
        50
    } else {
        25
    }
}

fn stitch_output_stats<'a>(records: impl Iterator<Item = &'a Record>) -> StitchOutputStats {
    let mut lengths = records.map(|record| record.seq.len()).collect::<Vec<_>>();
    if lengths.is_empty() {
        return StitchOutputStats::default();
    }
    let bases = lengths.iter().sum();
    let max_len = lengths.iter().copied().max().unwrap_or(0);
    lengths.sort_unstable_by(|left, right| right.cmp(left));
    let mut cumulative = 0_usize;
    let mut n50 = 0_usize;
    for &length in &lengths {
        cumulative += length;
        if cumulative * 2 >= bases {
            n50 = length;
            break;
        }
    }
    StitchOutputStats {
        records: lengths.len(),
        bases,
        n50,
        max_len,
    }
}

fn apply_stitch_preset(args: &mut StitchArgs) {
    match args.stitch_preset {
        StitchPreset::ContinuousFull => {
            args.emit_exact_overlap_paths = true;
            args.exact_path_min_overlap_bases = 0;
            args.min_exact_path_records = 2;
            args.max_exact_paths_per_group = 3;
            args.emit_read_thread_paths = true;
            args.read_thread_anchor_bases = 25;
            args.read_thread_min_support = 2;
            args.read_thread_max_connector_bases = 100;
            args.max_read_thread_paths_per_group = 12;
            args.extend_materialized_path_terminals = true;
            args.terminal_extension_max_bases = if args.high_error_terminal_extension {
                7
            } else {
                4
            };
            args.terminal_extension_min_support = 1;
            args.residual_select_materialized_paths = true;
            args.max_materialized_paths_per_group = 3;
            args.materialized_paths_only = true;
        }
        StitchPreset::LegacyPack => {
            args.emit_exact_overlap_paths = false;
            args.emit_read_thread_paths = false;
            args.extend_materialized_path_terminals = false;
            args.residual_select_materialized_paths = false;
            args.materialized_paths_only = false;
        }
        StitchPreset::Manual => {}
    }
}

fn validate_args(args: &StitchArgs) -> Result<()> {
    dna::validate_k(args.k)?;
    if args.min_anchor_kmers == 0 {
        bail!("--min-anchor-kmers must be positive");
    }
    if args.min_pack_records < 2 || args.max_pack_records < args.min_pack_records {
        bail!("pack record bounds are invalid");
    }
    if args.max_packs_per_group == 0 {
        bail!("--max-packs-per-group must be positive");
    }
    if !(0.0..=1.0).contains(&args.min_linked_pair_fraction)
        || !(0.0..=1.0).contains(&args.max_selected_jaccard)
    {
        bail!("pair fractions must be in 0..=1");
    }
    if args.min_selected_pack_stitch_links == 0 || args.spacer_bases == 0 {
        bail!("stitch links and spacer bases must be positive");
    }
    if args.min_exact_path_records < 2 {
        bail!("--min-exact-path-records must be at least 2");
    }
    if args.read_thread_anchor_bases == 0 || args.read_thread_min_support == 0 {
        bail!("read-thread anchor and support must be positive");
    }
    if args.terminal_extension_min_support == 0 {
        bail!("--terminal-extension-min-support must be positive");
    }
    if args.component_spanning_min_count == 0
        || args.component_spanning_max_bridge_edges == 0
        || args.component_spanning_beam_width == 0
        || args.component_spanning_max_bridges_per_pair == 0
    {
        bail!("component-spanning count, edge, beam, and bridge limits must be positive");
    }
    if args.component_spanning_read_unitigs && args.component_spanning_read_unitig_min_len == 0 {
        bail!("--component-spanning-read-unitig-min-len must be greater than zero");
    }
    if args.component_spanning_singleton_terminal_walk
        && (args.component_spanning_singleton_terminal_max_edges == 0
            || args.component_spanning_singleton_terminal_max_bases == 0)
    {
        bail!("component-spanning singleton terminal limits must be positive");
    }
    if args.component_spanning_singleton_terminal_walk && !args.component_spanning_read_unitigs {
        bail!("--component-spanning-singleton-terminal-walk requires --component-spanning-read-unitigs");
    }
    if args.component_spanning_terminal_source_rejoin
        && !args.component_spanning_singleton_terminal_walk
    {
        bail!(
            "--component-spanning-terminal-source-rejoin requires \
             --component-spanning-singleton-terminal-walk"
        );
    }
    if args.component_spanning_terminal_source_rejoin
        && !args.component_spanning_proper_mate_selection
    {
        bail!(
            "--component-spanning-terminal-source-rejoin requires \
             --component-spanning-proper-mate-selection"
        );
    }
    if args.component_spanning_read_unitigs
        && args.component_spanning_candidates_out.is_none()
        && !args.component_spanning_proper_mate_selection
        && (args.stitch_preset != StitchPreset::ContinuousFull
            || args.no_component_spanning_selection)
    {
        bail!(
            "--component-spanning-read-unitigs requires --component-spanning-candidates-out or \
             active continuous-full selection or --component-spanning-proper-mate-selection"
        );
    }
    if args.component_spanning_proper_mate_selection && args.right.is_none() {
        bail!("--component-spanning-proper-mate-selection requires --right");
    }
    if args.component_spanning_proper_mate_additive
        && !args.component_spanning_proper_mate_selection
    {
        bail!(
            "--component-spanning-proper-mate-additive requires \
             --component-spanning-proper-mate-selection"
        );
    }
    if args.component_spanning_proper_mate_singleton_tip_variants
        && !args.component_spanning_proper_mate_additive
    {
        bail!(
            "--component-spanning-proper-mate-singleton-tip-variants requires \
             --component-spanning-proper-mate-additive"
        );
    }
    if args.component_spanning_proper_mate_singleton_tip_variants
        && !args.component_spanning_singleton_terminal_walk
    {
        bail!(
            "--component-spanning-proper-mate-singleton-tip-variants requires \
            --component-spanning-singleton-terminal-walk"
        );
    }
    if args.component_spanning_proper_mate_singleton_tip_source2_ladders
        && !args.component_spanning_proper_mate_singleton_tip_variants
    {
        bail!(
            "--component-spanning-proper-mate-singleton-tip-source2-ladders requires \
             --component-spanning-proper-mate-singleton-tip-variants"
        );
    }
    if args.component_spanning_proper_mate_singleton_tip_source1_short_ladders
        && !args.component_spanning_proper_mate_singleton_tip_variants
    {
        bail!(
            "--component-spanning-proper-mate-singleton-tip-source1-short-ladders requires \
             --component-spanning-proper-mate-singleton-tip-variants"
        );
    }
    if args.component_spanning_proper_mate_second_order_singleton_rejoins
        && !args.component_spanning_proper_mate_singleton_tip_variants
    {
        bail!(
            "--component-spanning-proper-mate-second-order-singleton-rejoins requires \
             --component-spanning-proper-mate-singleton-tip-variants"
        );
    }
    if args.component_spanning_final_candidate_terminal_replacements
        && !args.component_spanning_proper_mate_selection
    {
        bail!(
            "--component-spanning-final-candidate-terminal-replacements requires \
             --component-spanning-proper-mate-selection"
        );
    }
    if args.component_spanning_final_incumbent_dominant_terminal_variants
        && !args.component_spanning_singleton_terminal_walk
    {
        bail!(
            "--component-spanning-final-incumbent-dominant-terminal-variants requires \
             --component-spanning-singleton-terminal-walk"
        );
    }
    if args.component_spanning_proper_mate_min_span > args.component_spanning_proper_mate_max_span {
        bail!("component-spanning proper-mate minimum span must not exceed maximum span");
    }
    if args.component_spanning_proper_mate_min_support == 0
        || args.component_spanning_proper_mate_max_paths_per_group == 0
    {
        bail!("component-spanning proper-mate support and path limits must be positive");
    }
    if args.component_spanning_proper_mate_max_paths_per_terminal_signature > 0
        && args.component_spanning_proper_mate_terminal_signature_anchor_bases == 0
    {
        bail!("proper-mate terminal-signature anchor must be positive when compaction is enabled");
    }
    if args.component_spanning_proper_mate_multi_terminal_containment_min_containers > 0
        && (args
            .component_spanning_proper_mate_multi_terminal_containment_min_raw_support_percent
            == 0
            || args
                .component_spanning_proper_mate_multi_terminal_containment_min_fractional_support_percent
                == 0)
    {
        bail!("proper-mate multi-terminal containment support percentages must be positive");
    }
    if args.component_spanning_proper_mate_multi_internal_containment_min_containers > 0
        && (args
            .component_spanning_proper_mate_multi_internal_containment_min_raw_support_percent
            == 0
            || args
                .component_spanning_proper_mate_multi_internal_containment_min_fractional_support_percent
                == 0)
    {
        bail!("proper-mate multi-internal containment support percentages must be positive");
    }
    if args.component_spanning_proper_mate_path_kmer_dominance_min_coverers > 0
        && (args.component_spanning_proper_mate_path_kmer_dominance_min_raw_support_percent == 0
            || args
                .component_spanning_proper_mate_path_kmer_dominance_min_fractional_support_percent
                == 0)
    {
        bail!("proper-mate path-kmer dominance support percentages must be positive");
    }
    if args.component_spanning_proper_mate_fragment_equivalent_containment_min_coverers > 0
        && (args
            .component_spanning_proper_mate_fragment_equivalent_containment_min_raw_support_percent
            == 0
            || args
                .component_spanning_proper_mate_fragment_equivalent_containment_min_fractional_support_percent
                == 0)
    {
        bail!("proper-mate fragment-equivalent support percentages must be positive");
    }
    if args
        .component_spanning_final_path_kmer_containment_very_low_confidence_fractional_per_raw_percent
        > args
            .component_spanning_final_path_kmer_containment_low_confidence_fractional_per_raw_percent
    {
        bail!(
            "final path-kmer very-low-confidence percentage must not exceed the low-confidence percentage"
        );
    }
    if args.component_spanning_final_fragment_pattern_likelihood_min_single_cover_milli > 1000 {
        bail!("final fragment-pattern single-cover threshold must not exceed 1000");
    }
    Ok(())
}

fn make_groups(records: &[Record]) -> Vec<Group> {
    let mut grouped = BTreeMap::<String, Vec<usize>>::new();
    for (record_idx, record) in records.iter().enumerate() {
        grouped
            .entry(record.gene.clone())
            .or_default()
            .push(record_idx);
    }
    grouped
        .into_iter()
        .map(|(gene, mut group_records)| {
            group_records.sort_by(|&left, &right| records[left].name.cmp(&records[right].name));
            let n = group_records.len();
            Group {
                gene,
                records: group_records,
                support: vec![0; n * n],
            }
        })
        .collect()
}

fn build_endpoint_index(
    records: &[Record],
    groups: &[Group],
    anchor: usize,
) -> Result<EndpointIndex> {
    if anchor == 0 {
        bail!("--read-thread-anchor-bases must be positive");
    }
    let mut prefix = HashMap::<Vec<u8>, Vec<EndpointRef>>::new();
    let mut suffix = HashMap::<Vec<u8>, Vec<EndpointRef>>::new();
    let mut oriented = Vec::<Vec<Vec<u8>>>::with_capacity(groups.len());
    for (group_idx, group) in groups.iter().enumerate() {
        let mut group_oriented = Vec::with_capacity(group.records.len() * 2);
        for (local, &record_idx) in group.records.iter().enumerate() {
            let forward = records[record_idx].seq.clone();
            let reverse = dna::revcomp(&forward);
            for (reverse, sequence) in [(false, forward), (true, reverse)] {
                let state = local * 2 + usize::from(reverse);
                if sequence.len() >= anchor {
                    prefix
                        .entry(sequence[..anchor].to_vec())
                        .or_default()
                        .push(EndpointRef {
                            group: group_idx,
                            state,
                        });
                    suffix
                        .entry(sequence[sequence.len() - anchor..].to_vec())
                        .or_default()
                        .push(EndpointRef {
                            group: group_idx,
                            state,
                        });
                }
                group_oriented.push(sequence);
            }
        }
        oriented.push(group_oriented);
    }
    for postings in prefix.values_mut().chain(suffix.values_mut()) {
        postings.sort_by_key(|endpoint| (endpoint.group, endpoint.state));
    }
    Ok(EndpointIndex {
        anchor,
        prefix,
        suffix,
        oriented,
    })
}

fn supported_read_thread_bridges(
    counts: HashMap<ReadThreadKey, u32>,
    groups: usize,
    min_support: u32,
) -> Vec<Vec<ReadThreadBridge>> {
    let mut out = vec![Vec::new(); groups];
    for (key, support) in counts {
        if support < min_support {
            continue;
        }
        out[key.group].push(ReadThreadBridge {
            left_state: key.left_state,
            right_state: key.right_state,
            overlap: key.overlap,
            insertion: key.insertion,
            support,
        });
    }
    for bridges in &mut out {
        bridges.sort_by(|left, right| {
            left.left_state
                .cmp(&right.left_state)
                .then_with(|| left.right_state.cmp(&right.right_state))
                .then_with(|| right.support.cmp(&left.support))
                .then_with(|| right.overlap.cmp(&left.overlap))
                .then_with(|| left.insertion.cmp(&right.insertion))
        });
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn score_read_pairs(
    args: &StitchArgs,
    postings: &HashMap<u64, Vec<usize>>,
    record_group: &[usize],
    record_local: &[usize],
    groups: &mut [Group],
    anchor_reads: &mut [u32],
    endpoint_index: Option<&EndpointIndex>,
    read_thread_counts: &mut HashMap<ReadThreadKey, u32>,
    terminal_base_counts: &mut HashMap<TerminalBaseKey, u32>,
    component_read_kmer_counts: &mut HashMap<u64, u32>,
    component_read_unitig_kmer_counts: &mut HashMap<u64, u32>,
    collect_component_read_kmers: bool,
) -> Result<()> {
    let mut left_reader = FastxReader::from_path(&args.left)?;
    let mut right_reader = args
        .right
        .as_ref()
        .map(|path| FastxReader::from_path(path))
        .transpose()?;
    let mut left = Vec::new();
    let mut right = Vec::new();
    let mut scratch = HitScratch::new(anchor_reads.len());
    loop {
        if !left_reader.next_sequence_into(&mut left)? {
            break;
        }
        if let Some(reader) = right_reader.as_mut() {
            if !reader.next_sequence_into(&mut right)? {
                break;
            }
        } else {
            right.clear();
        }
        if collect_component_read_kmers {
            if args.component_spanning_read_unitigs {
                count_forward_kmers(&left, args.k, component_read_unitig_kmer_counts);
                count_reverse_kmers(&right, args.k, component_read_unitig_kmer_counts);
            } else {
                count_canonical_kmers(&left, args.k, component_read_kmer_counts);
                count_canonical_kmers(&right, args.k, component_read_kmer_counts);
            }
        }
        process_pair(
            &left,
            &right,
            false,
            args,
            postings,
            record_group,
            record_local,
            groups,
            anchor_reads,
            &mut scratch,
        );
        if args.scan_revcomp_reads {
            process_pair(
                &left,
                &right,
                true,
                args,
                postings,
                record_group,
                record_local,
                groups,
                anchor_reads,
                &mut scratch,
            );
        }
        if let Some(index) = endpoint_index {
            scratch.thread_keys.clear();
            scratch.terminal_base_keys.clear();
            let terminal_max = if args.extend_materialized_path_terminals {
                args.terminal_extension_max_bases
            } else {
                0
            };
            collect_read_thread_keys(
                &left,
                false,
                index,
                args.read_thread_max_connector_bases,
                &mut scratch.thread_keys,
                &mut scratch.suffix_endpoint_hits,
                &mut scratch.prefix_endpoint_hits,
                terminal_max,
                &mut scratch.terminal_base_keys,
            );
            collect_read_thread_keys(
                &right,
                false,
                index,
                args.read_thread_max_connector_bases,
                &mut scratch.thread_keys,
                &mut scratch.suffix_endpoint_hits,
                &mut scratch.prefix_endpoint_hits,
                terminal_max,
                &mut scratch.terminal_base_keys,
            );
            if args.scan_revcomp_reads {
                collect_read_thread_keys(
                    &left,
                    true,
                    index,
                    args.read_thread_max_connector_bases,
                    &mut scratch.thread_keys,
                    &mut scratch.suffix_endpoint_hits,
                    &mut scratch.prefix_endpoint_hits,
                    terminal_max,
                    &mut scratch.terminal_base_keys,
                );
                collect_read_thread_keys(
                    &right,
                    true,
                    index,
                    args.read_thread_max_connector_bases,
                    &mut scratch.thread_keys,
                    &mut scratch.suffix_endpoint_hits,
                    &mut scratch.prefix_endpoint_hits,
                    terminal_max,
                    &mut scratch.terminal_base_keys,
                );
            }
            scratch.thread_keys.sort_unstable();
            scratch.thread_keys.dedup();
            for key in scratch.thread_keys.drain(..) {
                *read_thread_counts.entry(key).or_default() += 1;
            }
            scratch.terminal_base_keys.sort_unstable();
            scratch.terminal_base_keys.dedup();
            for key in scratch.terminal_base_keys.drain(..) {
                *terminal_base_counts.entry(key).or_default() += 1;
            }
        }
    }
    Ok(())
}

struct HitScratch {
    counts: Vec<u32>,
    touched: Vec<usize>,
    kmers: Vec<u64>,
    left_hits: Vec<usize>,
    right_hits: Vec<usize>,
    pair_keys: Vec<(usize, usize, usize)>,
    seen_epoch: Vec<u32>,
    epoch: u32,
    thread_keys: Vec<ReadThreadKey>,
    suffix_endpoint_hits: Vec<(EndpointRef, usize)>,
    prefix_endpoint_hits: Vec<(EndpointRef, usize)>,
    terminal_base_keys: Vec<TerminalBaseKey>,
}

impl HitScratch {
    fn new(records: usize) -> Self {
        Self {
            counts: vec![0; records],
            touched: Vec::new(),
            kmers: Vec::new(),
            left_hits: Vec::new(),
            right_hits: Vec::new(),
            pair_keys: Vec::new(),
            seen_epoch: vec![0; records],
            epoch: 0,
            thread_keys: Vec::new(),
            suffix_endpoint_hits: Vec::new(),
            prefix_endpoint_hits: Vec::new(),
            terminal_base_keys: Vec::new(),
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn collect_read_thread_keys(
    sequence: &[u8],
    reverse: bool,
    index: &EndpointIndex,
    max_connector_bases: usize,
    keys: &mut Vec<ReadThreadKey>,
    suffix_hits: &mut Vec<(EndpointRef, usize)>,
    prefix_hits: &mut Vec<(EndpointRef, usize)>,
    terminal_max_bases: usize,
    terminal_keys: &mut Vec<TerminalBaseKey>,
) {
    let oriented_storage;
    let sequence = if reverse {
        oriented_storage = dna::revcomp(sequence);
        oriented_storage.as_slice()
    } else {
        sequence
    };
    if sequence.len() < index.anchor {
        return;
    }
    suffix_hits.clear();
    prefix_hits.clear();
    for position in 0..=sequence.len() - index.anchor {
        let marker = &sequence[position..position + index.anchor];
        if let Some(postings) = index.suffix.get(marker) {
            suffix_hits.extend(postings.iter().map(|&endpoint| (endpoint, position)));
        }
        if let Some(postings) = index.prefix.get(marker) {
            prefix_hits.extend(postings.iter().map(|&endpoint| (endpoint, position)));
        }
    }
    for &(left, left_position) in suffix_hits.iter() {
        for &(right, right_position) in prefix_hits.iter() {
            if left.group != right.group
                || left.state / 2 == right.state / 2
                || right_position <= left_position
            {
                continue;
            }
            let left_end = left_position + index.anchor;
            let (overlap, insertion) = if right_position < left_end {
                let overlap = left_end - right_position;
                let left_seq = &index.oriented[left.group][left.state];
                let right_seq = &index.oriented[right.group][right.state];
                if overlap > left_seq.len()
                    || overlap > right_seq.len()
                    || left_seq[left_seq.len() - overlap..] != right_seq[..overlap]
                {
                    continue;
                }
                (overlap, Vec::new())
            } else {
                let connector = &sequence[left_end..right_position];
                if connector.len() > max_connector_bases {
                    continue;
                }
                (0, connector.to_vec())
            };
            keys.push(ReadThreadKey {
                group: left.group,
                left_state: left.state,
                right_state: right.state,
                overlap,
                insertion,
            });
        }
    }
    if terminal_max_bases == 0 {
        return;
    }
    for &(endpoint, position) in prefix_hits.iter() {
        for distance in 1..=terminal_max_bases.min(position) {
            let base = sequence[position - distance];
            if matches!(base, b'A' | b'C' | b'G' | b'T') {
                terminal_keys.push(TerminalBaseKey {
                    group: endpoint.group,
                    state: endpoint.state,
                    prefix: true,
                    distance,
                    base,
                });
            }
        }
    }
    for &(endpoint, position) in suffix_hits.iter() {
        let end = position + index.anchor;
        for distance in 1..=terminal_max_bases.min(sequence.len().saturating_sub(end)) {
            let base = sequence[end + distance - 1];
            if matches!(base, b'A' | b'C' | b'G' | b'T') {
                terminal_keys.push(TerminalBaseKey {
                    group: endpoint.group,
                    state: endpoint.state,
                    prefix: false,
                    distance,
                    base,
                });
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn process_pair(
    left: &[u8],
    right: &[u8],
    reverse: bool,
    args: &StitchArgs,
    postings: &HashMap<u64, Vec<usize>>,
    record_group: &[usize],
    record_local: &[usize],
    groups: &mut [Group],
    anchor_reads: &mut [u32],
    scratch: &mut HitScratch,
) {
    find_hits(
        left,
        reverse,
        args.k,
        args.min_anchor_kmers,
        postings,
        &mut scratch.counts,
        &mut scratch.touched,
        &mut scratch.kmers,
        &mut scratch.left_hits,
    );
    find_hits(
        right,
        reverse,
        args.k,
        args.min_anchor_kmers,
        postings,
        &mut scratch.counts,
        &mut scratch.touched,
        &mut scratch.kmers,
        &mut scratch.right_hits,
    );

    scratch.epoch = scratch.epoch.wrapping_add(1).max(1);
    for &record_idx in scratch.left_hits.iter().chain(scratch.right_hits.iter()) {
        if scratch.seen_epoch[record_idx] != scratch.epoch {
            scratch.seen_epoch[record_idx] = scratch.epoch;
            anchor_reads[record_idx] += 1;
        }
    }

    scratch.pair_keys.clear();
    for &left_idx in &scratch.left_hits {
        for &right_idx in &scratch.right_hits {
            if left_idx == right_idx || record_group[left_idx] != record_group[right_idx] {
                continue;
            }
            let group_idx = record_group[left_idx];
            let left_local = record_local[left_idx];
            let right_local = record_local[right_idx];
            scratch.pair_keys.push((
                group_idx,
                left_local.min(right_local),
                left_local.max(right_local),
            ));
        }
    }
    scratch.pair_keys.sort_unstable();
    scratch.pair_keys.dedup();
    for &(group_idx, left_local, right_local) in &scratch.pair_keys {
        groups[group_idx].add_support(left_local, right_local);
    }
}

#[allow(clippy::too_many_arguments)]
fn find_hits(
    seq: &[u8],
    reverse: bool,
    k: usize,
    min_anchor_kmers: u32,
    postings: &HashMap<u64, Vec<usize>>,
    counts: &mut [u32],
    touched: &mut Vec<usize>,
    kmers: &mut Vec<u64>,
    hits: &mut Vec<usize>,
) {
    collect_unique_kmers(seq, k, reverse, kmers);
    touched.clear();
    for kmer in kmers.iter() {
        if let Some(records) = postings.get(kmer) {
            for &record_idx in records {
                if counts[record_idx] == 0 {
                    touched.push(record_idx);
                }
                counts[record_idx] += 1;
            }
        }
    }
    hits.clear();
    for &record_idx in touched.iter() {
        if counts[record_idx] >= min_anchor_kmers {
            hits.push(record_idx);
        }
        counts[record_idx] = 0;
    }
}

fn collect_unique_kmers(seq: &[u8], k: usize, reverse: bool, out: &mut Vec<u64>) {
    out.clear();
    let mask = dna::kmer_mask(k);
    let mut code = 0_u64;
    let mut valid = 0_usize;
    if reverse {
        for &base in seq.iter().rev() {
            if let Some(bits) = dna::enc_base(base) {
                code = ((code << 2) & mask) | (3 - bits);
                valid += 1;
                if valid >= k {
                    out.push(code);
                }
            } else {
                code = 0;
                valid = 0;
            }
        }
    } else {
        for &base in seq {
            if let Some(bits) = dna::enc_base(base) {
                code = ((code << 2) & mask) | bits;
                valid += 1;
                if valid >= k {
                    out.push(code);
                }
            } else {
                code = 0;
                valid = 0;
            }
        }
    }
    out.sort_unstable();
    out.dedup();
}

fn unique_kmers(seq: &[u8], k: usize, reverse: bool) -> Vec<u64> {
    let mut out = Vec::with_capacity(seq.len().saturating_sub(k - 1));
    collect_unique_kmers(seq, k, reverse, &mut out);
    out
}

fn group_unique_counts(group: &Group, record_kmers: &[Vec<u64>]) -> Vec<usize> {
    let mut counts = HashMap::<u64, u16>::new();
    for &record_idx in &group.records {
        for &kmer in &record_kmers[record_idx] {
            *counts.entry(kmer).or_default() += 1;
        }
    }
    group
        .records
        .iter()
        .map(|&record_idx| {
            record_kmers[record_idx]
                .iter()
                .filter(|kmer| counts.get(kmer) == Some(&1))
                .count()
        })
        .collect()
}

fn generate_combinations(
    n: usize,
    size: usize,
    start: usize,
    current: &mut Vec<usize>,
    out: &mut Vec<Vec<usize>>,
) {
    if current.len() == size {
        out.push(current.clone());
        return;
    }
    let remaining = size - current.len();
    for value in start..=n - remaining {
        current.push(value);
        generate_combinations(n, size, value + 1, current, out);
        current.pop();
    }
}

fn score_candidate(
    group: &Group,
    records: &[Record],
    anchor_reads: &[u32],
    unique_counts: &[usize],
    combo: Vec<usize>,
    min_overlap: usize,
) -> Option<Candidate> {
    let mut linked_counts = Vec::<u32>::new();
    let mut adjacency = vec![0_u64; combo.len()];
    for left in 0..combo.len() {
        for right in left + 1..combo.len() {
            let support = group.support(combo[left], combo[right]);
            if support > 0 {
                linked_counts.push(support);
                adjacency[left] |= 1_u64 << right;
                adjacency[right] |= 1_u64 << left;
            }
        }
    }
    if !connected(&adjacency) {
        return None;
    }
    let record_pairs = combo.len() * (combo.len() - 1) / 2;
    let total_links: u64 = linked_counts.iter().map(|&value| value as u64).sum();
    let min_link = linked_counts.iter().copied().min().unwrap_or(0) as u64;
    let max_link = linked_counts.iter().copied().max().unwrap_or(0) as u64;
    let in_candidate: HashSet<usize> = combo.iter().copied().collect();
    let mut external_links = 0_u64;
    for &candidate_record in &combo {
        for external_record in 0..group.records.len() {
            if !in_candidate.contains(&external_record) {
                external_links += group.support(candidate_record, external_record) as u64;
            }
        }
    }
    let global_records: Vec<usize> = combo.iter().map(|&idx| group.records[idx]).collect();
    let anchors: Vec<u32> = global_records
        .iter()
        .map(|&idx| anchor_reads[idx])
        .collect();
    let uniques: Vec<usize> = combo.iter().map(|&idx| unique_counts[idx]).collect();
    let linked_pairs = linked_counts.len();
    let score = total_links + 1000 + 100 * min_link + 10 * linked_pairs as u64;
    Some(Candidate {
        gene: group.gene.clone(),
        records: combo,
        pack_id: String::new(),
        dropped_shared_records: String::new(),
        selected_pack_jaccard: 0.0,
        record_pairs,
        linked_pairs,
        total_links,
        external_links,
        min_link,
        max_link,
        mean_link: mean_u32(&linked_counts),
        mean_anchor: mean_u32(&anchors),
        min_anchor: anchors.iter().copied().min().unwrap_or(0),
        unique_sum: uniques.iter().sum(),
        unique_min: uniques.iter().copied().min().unwrap_or(0),
        shape: sequence_shape(&global_records, records, min_overlap),
        score,
        stitch_member_count: 0,
        status: "ok".to_string(),
        detail_idx: None,
    })
}

fn connected(adjacency: &[u64]) -> bool {
    if adjacency.is_empty() {
        return false;
    }
    let mut seen = 1_u64;
    let mut stack = vec![0_usize];
    while let Some(current) = stack.pop() {
        let mut next = adjacency[current] & !seen;
        while next != 0 {
            let idx = next.trailing_zeros() as usize;
            next &= next - 1;
            seen |= 1_u64 << idx;
            stack.push(idx);
        }
    }
    seen.count_ones() as usize == adjacency.len()
}

fn candidate_order(
    left: &Candidate,
    right: &Candidate,
    group: &Group,
    records: &[Record],
) -> Ordering {
    right
        .records
        .len()
        .cmp(&left.records.len())
        .then_with(|| right.min_link.cmp(&left.min_link))
        .then_with(|| right.total_links.cmp(&left.total_links))
        .then_with(|| {
            linked_fraction(right)
                .partial_cmp(&linked_fraction(left))
                .unwrap_or(Ordering::Equal)
        })
        .then_with(|| {
            record_names(&left.records, group, records).cmp(&record_names(
                &right.records,
                group,
                records,
            ))
        })
}

fn linked_fraction(candidate: &Candidate) -> f64 {
    candidate.linked_pairs as f64 / candidate.record_pairs.max(1) as f64
}

fn record_jaccard(left: &[usize], right: &[usize]) -> f64 {
    let intersection = left.iter().filter(|record| right.contains(record)).count();
    let union = left.len() + right.len() - intersection;
    if union == 0 {
        0.0
    } else {
        intersection as f64 / union as f64
    }
}

fn annotate_selected_pack_jaccard(
    group: &Group,
    selected: &[usize],
    candidates: &mut [Candidate],
    details: &mut [Candidate],
    record_kmers: &[Vec<u64>],
) {
    let mut previous = Vec::<HashSet<u64>>::new();
    for &candidate_idx in selected {
        let mut kmers = HashSet::new();
        for &local_idx in &candidates[candidate_idx].records {
            kmers.extend(record_kmers[group.records[local_idx]].iter().copied());
        }
        let maximum = previous
            .iter()
            .map(|prior| kmer_jaccard(&kmers, prior))
            .fold(0.0_f64, f64::max);
        candidates[candidate_idx].selected_pack_jaccard = maximum;
        if let Some(detail_idx) = candidates[candidate_idx].detail_idx {
            details[detail_idx].selected_pack_jaccard = maximum;
        }
        previous.push(kmers);
    }
}

fn kmer_jaccard(left: &HashSet<u64>, right: &HashSet<u64>) -> f64 {
    let intersection = left.intersection(right).count();
    let union = left.len() + right.len() - intersection;
    if union == 0 {
        0.0
    } else {
        intersection as f64 / union as f64
    }
}

#[allow(clippy::too_many_arguments)]
fn stitch_candidates(
    group: &Group,
    records: &[Record],
    selected: &[usize],
    candidates: &mut [Candidate],
    details: &mut Vec<Candidate>,
    args: &StitchArgs,
    stitched_members: &mut usize,
    overlap_filtered: &mut usize,
) -> Vec<Candidate> {
    if selected.len() < 2 {
        return Vec::new();
    }
    let mut adjacency = vec![Vec::<usize>::new(); selected.len()];
    let mut edge_links = vec![0_u64; selected.len() * selected.len()];
    for left in 0..selected.len() {
        for right in left + 1..selected.len() {
            let links = selected_pack_links(
                &candidates[selected[left]],
                &candidates[selected[right]],
                group,
            );
            if links >= args.min_selected_pack_stitch_links {
                adjacency[left].push(right);
                adjacency[right].push(left);
                edge_links[left * selected.len() + right] = links;
                edge_links[right * selected.len() + left] = links;
            }
        }
    }
    let mut seen = vec![false; selected.len()];
    let mut out = Vec::new();
    for start in 0..selected.len() {
        if seen[start] {
            continue;
        }
        let mut stack = vec![start];
        let mut component = Vec::new();
        seen[start] = true;
        while let Some(current) = stack.pop() {
            component.push(current);
            let mut neighbors = adjacency[current].clone();
            neighbors.sort_unstable();
            for next in neighbors {
                if !seen[next] {
                    seen[next] = true;
                    stack.push(next);
                }
            }
        }
        if component.len() < 2 {
            continue;
        }
        component.sort_unstable();
        let mut union = Vec::<usize>::new();
        let mut dropped = Vec::<String>::new();
        let mut stitch_links = 0_u64;
        let mut score = 0_u64;
        let mut mean_anchor = 0.0;
        let mut min_anchor = u32::MAX;
        let mut unique_sum = 0_usize;
        let mut unique_min = usize::MAX;
        for &member in &component {
            let candidate = &candidates[selected[member]];
            dropped.push(record_names(&candidate.records, group, records));
            score += candidate.score;
            mean_anchor += candidate.mean_anchor;
            min_anchor = min_anchor.min(candidate.min_anchor);
            unique_sum += candidate.unique_sum;
            unique_min = unique_min.min(candidate.unique_min);
            for &record_idx in &candidate.records {
                if !union.contains(&record_idx) {
                    union.push(record_idx);
                }
            }
        }
        for left in 0..component.len() {
            for right in left + 1..component.len() {
                stitch_links += edge_links[component[left] * selected.len() + component[right]];
            }
        }
        let global_records: Vec<usize> = union.iter().map(|&idx| group.records[idx]).collect();
        let shape = sequence_shape(&global_records, records, args.min_pack_overlap_bases);
        let mut row = Candidate {
            gene: group.gene.clone(),
            records: union,
            pack_id: String::new(),
            dropped_shared_records: dropped.join(";"),
            selected_pack_jaccard: component
                .iter()
                .map(|&member| candidates[selected[member]].selected_pack_jaccard)
                .fold(0.0_f64, f64::max),
            record_pairs: component.len() - 1,
            linked_pairs: component.len() - 1,
            total_links: stitch_links,
            external_links: 0,
            min_link: stitch_links,
            max_link: stitch_links,
            mean_link: stitch_links as f64,
            mean_anchor: mean_anchor / component.len() as f64,
            min_anchor: if min_anchor == u32::MAX {
                0
            } else {
                min_anchor
            },
            unique_sum,
            unique_min: if unique_min == usize::MAX {
                0
            } else {
                unique_min
            },
            shape,
            score: score + stitch_links,
            stitch_member_count: component.len(),
            status: "ok".to_string(),
            detail_idx: None,
        };
        if shape.overlap_edges < args.min_selected_pack_stitch_overlap_edges {
            row.status = "stitch_overlap_filtered".to_string();
            *overlap_filtered += 1;
        } else {
            *stitched_members += component.len();
            for &member in &component {
                let candidate = &mut candidates[selected[member]];
                update_status(candidate, details, "stitched_member");
            }
        }
        row.detail_idx = Some(details.len());
        details.push(row.clone());
        out.push(row);
    }
    out
}

fn selected_pack_links(left: &Candidate, right: &Candidate, group: &Group) -> u64 {
    let mut links = 0_u64;
    for &left_record in &left.records {
        for &right_record in &right.records {
            if left_record != right_record {
                links += group.support(left_record, right_record) as u64;
            }
        }
    }
    links
}

fn update_status(row: &mut Candidate, details: &mut [Candidate], status: &str) {
    row.status = status.to_string();
    if let Some(detail_idx) = row.detail_idx {
        details[detail_idx].status = status.to_string();
        details[detail_idx].pack_id.clone_from(&row.pack_id);
    }
}

fn select_exact_overlap_paths(
    group: &Group,
    records: &[Record],
    min_overlap: usize,
    min_records: usize,
    max_paths: usize,
    source_canonical: &HashSet<Vec<u8>>,
) -> Vec<ExactOverlapPath> {
    select_materialized_paths(
        group,
        records,
        min_overlap,
        min_records,
        max_paths,
        source_canonical,
        &[],
        false,
    )
}

fn select_read_thread_paths(
    group: &Group,
    records: &[Record],
    min_overlap: usize,
    min_records: usize,
    max_paths: usize,
    source_canonical: &HashSet<Vec<u8>>,
    bridges: &[ReadThreadBridge],
) -> Vec<ExactOverlapPath> {
    select_materialized_paths(
        group,
        records,
        min_overlap,
        min_records,
        max_paths,
        source_canonical,
        bridges,
        true,
    )
}

#[allow(clippy::too_many_arguments)]
fn select_materialized_paths(
    group: &Group,
    records: &[Record],
    min_overlap: usize,
    min_records: usize,
    max_paths: usize,
    source_canonical: &HashSet<Vec<u8>>,
    bridges: &[ReadThreadBridge],
    require_thread_edge: bool,
) -> Vec<ExactOverlapPath> {
    let (oriented, adjacency) = build_materialized_path_graph(group, records, min_overlap, bridges);
    let mut unique = HashMap::<Vec<u8>, ExactOverlapPath>::new();
    let mut completed = 0_usize;
    for start in 0..oriented.len() {
        let mut used = vec![false; group.records.len()];
        used[start / 2] = true;
        collect_exact_overlap_paths(
            start,
            &adjacency,
            &oriented,
            group,
            &mut used,
            &mut vec![start],
            &mut Vec::<PathEdge>::new(),
            min_records,
            source_canonical,
            &mut unique,
            &mut completed,
        );
    }
    let mut paths: Vec<ExactOverlapPath> = unique
        .into_values()
        .filter(|path| !require_thread_edge || path.thread_edges > 0)
        .collect();
    paths.sort_by(exact_overlap_path_order);
    if max_paths > 0 {
        paths.truncate(max_paths);
    }
    paths
}

fn build_materialized_path_graph(
    group: &Group,
    records: &[Record],
    min_overlap: usize,
    bridges: &[ReadThreadBridge],
) -> (Vec<Vec<u8>>, Vec<Vec<PathEdge>>) {
    let mut oriented = Vec::<Vec<u8>>::with_capacity(group.records.len() * 2);
    for &record_idx in &group.records {
        oriented.push(records[record_idx].seq.clone());
        oriented.push(dna::revcomp(&records[record_idx].seq));
    }
    let mut adjacency = vec![Vec::<PathEdge>::new(); oriented.len()];
    for left in 0..oriented.len() {
        for right in 0..oriented.len() {
            if left / 2 == right / 2 {
                continue;
            }
            let overlap = suffix_prefix_overlap(&oriented[left], &oriented[right], min_overlap);
            if overlap > 0 && overlap < oriented[right].len() {
                adjacency[left].push(PathEdge {
                    next: right,
                    overlap,
                    insertion: Vec::new(),
                    thread_support: 0,
                });
            }
        }
    }
    for bridge in bridges {
        if bridge.left_state >= oriented.len()
            || bridge.right_state >= oriented.len()
            || (bridge.insertion.is_empty() && bridge.overlap >= min_overlap)
        {
            continue;
        }
        adjacency[bridge.left_state].push(PathEdge {
            next: bridge.right_state,
            overlap: bridge.overlap,
            insertion: bridge.insertion.clone(),
            thread_support: bridge.support,
        });
    }
    for edges in &mut adjacency {
        edges.sort_by(|left, right| {
            right
                .thread_support
                .cmp(&left.thread_support)
                .then_with(|| right.overlap.cmp(&left.overlap))
                .then_with(|| left.insertion.len().cmp(&right.insertion.len()))
                .then_with(|| left.next.cmp(&right.next))
                .then_with(|| left.insertion.cmp(&right.insertion))
        });
        edges.dedup_by(|left, right| {
            left.next == right.next
                && left.overlap == right.overlap
                && left.insertion == right.insertion
                && left.thread_support == right.thread_support
        });
    }
    (oriented, adjacency)
}

#[allow(clippy::too_many_arguments)]
fn collect_exact_overlap_paths(
    current: usize,
    adjacency: &[Vec<PathEdge>],
    oriented: &[Vec<u8>],
    group: &Group,
    used: &mut [bool],
    states: &mut Vec<usize>,
    path_edges: &mut Vec<PathEdge>,
    min_records: usize,
    source_canonical: &HashSet<Vec<u8>>,
    unique: &mut HashMap<Vec<u8>, ExactOverlapPath>,
    completed: &mut usize,
) {
    const MAX_COMPLETED_PATHS_PER_GROUP: usize = 250_000;
    if *completed >= MAX_COMPLETED_PATHS_PER_GROUP {
        return;
    }
    let mut extended = false;
    for edge in &adjacency[current] {
        let local = edge.next / 2;
        if used[local] {
            continue;
        }
        extended = true;
        used[local] = true;
        states.push(edge.next);
        path_edges.push(edge.clone());
        collect_exact_overlap_paths(
            edge.next,
            adjacency,
            oriented,
            group,
            used,
            states,
            path_edges,
            min_records,
            source_canonical,
            unique,
            completed,
        );
        path_edges.pop();
        states.pop();
        used[local] = false;
    }
    if extended || states.len() < min_records {
        return;
    }
    *completed += 1;
    let mut seq = oriented[states[0]].clone();
    for (&state, edge) in states.iter().skip(1).zip(path_edges.iter()) {
        seq.extend_from_slice(&edge.insertion);
        seq.extend_from_slice(&oriented[state][edge.overlap..]);
    }
    let canonical = canonical_sequence(&seq);
    if source_canonical.contains(&canonical) {
        return;
    }
    let nodes: Vec<OrientedRecord> = states
        .iter()
        .map(|state| OrientedRecord {
            local: state / 2,
            reverse: state % 2 == 1,
        })
        .collect();
    let supports: Vec<u32> = nodes
        .windows(2)
        .map(|pair| group.support(pair[0].local, pair[1].local))
        .collect();
    let thread_supports: Vec<u32> = path_edges
        .iter()
        .filter_map(|edge| (edge.thread_support > 0).then_some(edge.thread_support))
        .collect();
    let candidate = ExactOverlapPath {
        nodes,
        overlaps: path_edges.iter().map(|edge| edge.overlap).collect(),
        seq,
        min_pair_support: supports.iter().copied().min().unwrap_or(0),
        total_pair_support: supports.iter().map(|&value| value as u64).sum(),
        thread_edges: thread_supports.len(),
        min_thread_support: thread_supports.iter().copied().min().unwrap_or(0),
        total_thread_support: thread_supports.iter().map(|&value| value as u64).sum(),
        connector_bases: path_edges.iter().map(|edge| edge.insertion.len()).sum(),
    };
    match unique.get_mut(&canonical) {
        Some(prior) if exact_overlap_path_order(&candidate, prior) == Ordering::Less => {
            *prior = candidate;
        }
        None => {
            unique.insert(canonical, candidate);
        }
        _ => {}
    }
}

fn exact_overlap_path_order(left: &ExactOverlapPath, right: &ExactOverlapPath) -> Ordering {
    right
        .nodes
        .len()
        .cmp(&left.nodes.len())
        .then_with(|| right.min_thread_support.cmp(&left.min_thread_support))
        .then_with(|| right.total_thread_support.cmp(&left.total_thread_support))
        .then_with(|| right.min_pair_support.cmp(&left.min_pair_support))
        .then_with(|| right.total_pair_support.cmp(&left.total_pair_support))
        .then_with(|| right.seq.len().cmp(&left.seq.len()))
        .then_with(|| left.seq.cmp(&right.seq))
}

fn canonical_sequence(sequence: &[u8]) -> Vec<u8> {
    let reverse = dna::revcomp(sequence);
    if reverse.as_slice() < sequence {
        reverse
    } else {
        sequence.to_vec()
    }
}

fn extend_materialized_path_terminals(
    path: &mut ExactOverlapPath,
    group: usize,
    counts: &HashMap<TerminalBaseKey, u32>,
    enabled: bool,
    max_bases: usize,
    min_support: u32,
) -> TerminalExtension {
    if !enabled || path.nodes.is_empty() {
        return TerminalExtension::default();
    }
    let first = path.nodes[0];
    let last = path.nodes[path.nodes.len() - 1];
    let (prefix, prefix_min_support) = terminal_consensus(
        group,
        first.local * 2 + usize::from(first.reverse),
        true,
        counts,
        max_bases,
        min_support,
    );
    let (suffix, suffix_min_support) = terminal_consensus(
        group,
        last.local * 2 + usize::from(last.reverse),
        false,
        counts,
        max_bases,
        min_support,
    );
    if !prefix.is_empty() || !suffix.is_empty() {
        let mut extended = Vec::with_capacity(prefix.len() + path.seq.len() + suffix.len());
        extended.extend_from_slice(&prefix);
        extended.extend_from_slice(&path.seq);
        extended.extend_from_slice(&suffix);
        path.seq = extended;
    }
    TerminalExtension {
        prefix,
        suffix,
        prefix_min_support,
        suffix_min_support,
    }
}

fn terminal_consensus(
    group: usize,
    state: usize,
    prefix: bool,
    counts: &HashMap<TerminalBaseKey, u32>,
    max_bases: usize,
    min_support: u32,
) -> (Vec<u8>, u32) {
    let mut nearest_first = Vec::new();
    let mut minimum = u32::MAX;
    for distance in 1..=max_bases {
        let mut choices = [(b'A', 0_u32), (b'C', 0), (b'G', 0), (b'T', 0)];
        for choice in &mut choices {
            choice.1 = counts
                .get(&TerminalBaseKey {
                    group,
                    state,
                    prefix,
                    distance,
                    base: choice.0,
                })
                .copied()
                .unwrap_or(0);
        }
        choices.sort_by(|left, right| right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0)));
        if choices[0].1 < min_support || choices[0].1 == choices[1].1 {
            break;
        }
        nearest_first.push(choices[0].0);
        minimum = minimum.min(choices[0].1);
    }
    if prefix {
        nearest_first.reverse();
    }
    (nearest_first, if minimum == u32::MAX { 0 } else { minimum })
}

fn record_terminal_extension_stats(
    extension: &TerminalExtension,
    extended_paths: &mut usize,
    prefix_bases: &mut usize,
    suffix_bases: &mut usize,
) {
    if extension.prefix.is_empty() && extension.suffix.is_empty() {
        return;
    }
    *extended_paths += 1;
    *prefix_bases += extension.prefix.len();
    *suffix_bases += extension.suffix.len();
}

fn count_canonical_kmers(sequence: &[u8], k: usize, counts: &mut HashMap<u64, u32>) {
    if sequence.len() < k {
        return;
    }
    for window in sequence.windows(k) {
        let Some(forward) = dna::encode_kmer(window) else {
            continue;
        };
        let marker = canonical_kmer_code(forward, k);
        counts
            .entry(marker)
            .and_modify(|count| *count = count.saturating_add(1))
            .or_insert(1);
    }
}

fn count_forward_kmers(sequence: &[u8], k: usize, counts: &mut HashMap<u64, u32>) {
    if sequence.len() < k {
        return;
    }
    for window in sequence.windows(k) {
        let Some(kmer) = dna::encode_kmer(window) else {
            continue;
        };
        counts
            .entry(kmer)
            .and_modify(|count| *count = count.saturating_add(1))
            .or_insert(1);
    }
}

fn count_reverse_kmers(sequence: &[u8], k: usize, counts: &mut HashMap<u64, u32>) {
    if sequence.len() < k {
        return;
    }
    for window in sequence.windows(k) {
        let Some(kmer) = dna::encode_kmer(window) else {
            continue;
        };
        let reverse = reverse_complement_kmer_code(kmer, k);
        counts
            .entry(reverse)
            .and_modify(|count| *count = count.saturating_add(1))
            .or_insert(1);
    }
}

fn collapse_oriented_kmer_counts(
    oriented: &HashMap<u64, u32>,
    k: usize,
    canonical: &mut HashMap<u64, u32>,
) {
    canonical.reserve(oriented.len().div_ceil(2));
    for (&kmer, &count) in oriented {
        let marker = canonical_kmer_code(kmer, k);
        canonical
            .entry(marker)
            .and_modify(|total| *total = total.saturating_add(count))
            .or_insert(count);
    }
}

#[inline]
fn reverse_complement_kmer_code(mut code: u64, k: usize) -> u64 {
    let mut reverse = 0_u64;
    for _ in 0..k {
        reverse = (reverse << 2) | (3 - (code & 3));
        code >>= 2;
    }
    reverse
}

#[inline]
fn canonical_kmer_code(code: u64, k: usize) -> u64 {
    code.min(reverse_complement_kmer_code(code, k))
}

fn generate_component_spanning_candidates(
    records: &[Record],
    read_kmers: &HashMap<u64, u32>,
    read_unitig_kmers: &HashMap<u64, u32>,
    args: &StitchArgs,
) -> (Vec<ComponentSpanningPath>, ComponentSpanningStats) {
    let oriented = spanning_source_orientations(records, args.k);
    let targets = spanning_target_index(&oriented, args.k);
    let mut found = HashMap::<(usize, usize), Vec<LowCountBridgeCandidate>>::new();

    for (left_state, left) in oriented.iter().enumerate() {
        let Some(start) = dna::encode_kmer(&left.seq[left.seq.len() - args.k..]) else {
            continue;
        };
        let mut beam = vec![BridgeBeamState {
            node: start,
            added: Vec::new(),
            min_support: read_kmers
                .get(&canonical_kmer_code(start, args.k))
                .copied()
                .unwrap_or(0),
            support_sum: 0,
            visited: vec![start],
        }];
        for depth in 1..=args.component_spanning_max_bridge_edges {
            let mut next_beam = Vec::<BridgeBeamState>::new();
            for state in beam {
                for base in 0..4_u64 {
                    let successor = dna::successor(state.node, args.k, base);
                    let support = read_kmers
                        .get(&canonical_kmer_code(successor, args.k))
                        .copied()
                        .unwrap_or(0);
                    if support == 0 || state.visited.contains(&successor) {
                        continue;
                    }
                    let mut added = state.added.clone();
                    added.push(dna::dec_base(base));
                    let min_support = state.min_support.min(support);
                    let support_sum = state.support_sum.saturating_add(support as u64);
                    let mut hit = false;
                    if let Some(right_states) = targets.get(&successor) {
                        for &right_state in right_states {
                            let right = &oriented[right_state];
                            if right.record == left.record || right.component != left.component {
                                continue;
                            }
                            found.entry((left_state, right_state)).or_default().push(
                                LowCountBridgeCandidate {
                                    left_state,
                                    right_state,
                                    seq: added.clone(),
                                    min_support,
                                    support_sum,
                                    graph_edges: depth,
                                },
                            );
                            hit = true;
                        }
                    }
                    if !hit {
                        let mut visited = state.visited.clone();
                        visited.push(successor);
                        next_beam.push(BridgeBeamState {
                            node: successor,
                            added,
                            min_support,
                            support_sum,
                            visited,
                        });
                    }
                }
            }
            if next_beam.is_empty() {
                break;
            }
            next_beam.sort_by(bridge_beam_order);
            let mut seen = HashSet::<u64>::new();
            next_beam.retain(|state| seen.insert(state.node));
            next_beam.truncate(args.component_spanning_beam_width);
            beam = next_beam;
        }
    }

    let endpoint_pairs = found.len();
    let mut bridge_candidates = Vec::<LowCountBridgeCandidate>::new();
    for candidates in found.values_mut() {
        candidates.sort_by(low_count_bridge_order);
        let mut kept = 0_usize;
        for candidate in candidates.drain(..) {
            let left = &oriented[candidate.left_state];
            let right = &oriented[candidate.right_state];
            let mut seq = Vec::with_capacity(
                left.seq.len() + candidate.seq.len() + right.seq.len().saturating_sub(args.k),
            );
            seq.extend_from_slice(&left.seq);
            seq.extend_from_slice(&candidate.seq);
            seq.extend_from_slice(&right.seq[args.k..]);
            bridge_candidates.push(LowCountBridgeCandidate { seq, ..candidate });
            kept += 1;
            if kept >= args.component_spanning_max_bridges_per_pair {
                break;
            }
        }
    }
    bridge_candidates.sort_by(low_count_bridge_order);
    let mut seen_sequences = HashSet::<Vec<u8>>::new();
    bridge_candidates.retain(|candidate| seen_sequences.insert(canonical_sequence(&candidate.seq)));
    let bridges = bridge_candidates;
    let read_unitigs = if args.component_spanning_read_unitigs {
        component_read_unitigs(records, read_unitig_kmers, args)
    } else {
        Vec::new()
    };

    let mut virtual_records: Vec<VirtualSpanningRecord> = records
        .iter()
        .map(|record| VirtualSpanningRecord {
            name: record.name.clone(),
            component: record.component.clone(),
            seq: record.seq.clone(),
        })
        .collect();
    for (index, bridge) in bridges.iter().enumerate() {
        let left = &oriented[bridge.left_state];
        let right = &oriented[bridge.right_state];
        virtual_records.push(VirtualSpanningRecord {
            name: format!("{}_bridge{}", left.component, index + 1),
            component: left.component.clone(),
            seq: bridge.seq.clone(),
        });
        debug_assert_eq!(left.component, right.component);
    }
    virtual_records.extend(read_unitigs.iter().cloned());
    let (mut paths, completed_paths, productive_starts, path_cap_rebalanced) =
        collect_component_spanning_paths(
            &virtual_records,
            args.k.saturating_sub(1).max(1),
            args.component_spanning_max_paths,
        );
    let (extended_candidates, prefix_bases, suffix_bases) =
        if args.component_spanning_singleton_terminal_walk {
            extend_component_spanning_candidate_terminals(
                &mut paths,
                read_unitig_kmers,
                args.k,
                args.component_spanning_singleton_terminal_max_edges,
                args.component_spanning_singleton_terminal_max_bases,
            )
        } else {
            (0, 0, 0)
        };
    let stats = ComponentSpanningStats {
        endpoint_pairs,
        bridge_records: bridges.len(),
        read_unitigs: read_unitigs.len(),
        singleton_terminal_extended_candidates: extended_candidates,
        singleton_terminal_prefix_bases: prefix_bases,
        singleton_terminal_suffix_bases: suffix_bases,
        completed_paths,
        productive_starts,
        path_cap_rebalanced,
        candidate_paths: paths.len(),
        ..ComponentSpanningStats::default()
    };
    (paths, stats)
}

fn extend_component_spanning_candidate_terminals(
    candidates: &mut Vec<ComponentSpanningPath>,
    read_kmers: &HashMap<u64, u32>,
    k: usize,
    max_singleton_edges: usize,
    max_bases_per_side: usize,
) -> (usize, usize, usize) {
    let mut extended = 0_usize;
    let mut prefix_bases = 0_usize;
    let mut suffix_bases = 0_usize;
    for candidate in candidates.iter_mut() {
        let prefix = singleton_terminal_extension(
            &candidate.seq,
            true,
            read_kmers,
            k,
            max_singleton_edges,
            max_bases_per_side,
        );
        let suffix = singleton_terminal_extension(
            &candidate.seq,
            false,
            read_kmers,
            k,
            max_singleton_edges,
            max_bases_per_side,
        );
        if prefix.is_empty() && suffix.is_empty() {
            continue;
        }
        let mut seq = Vec::with_capacity(prefix.len() + candidate.seq.len() + suffix.len());
        seq.extend_from_slice(&prefix);
        seq.extend_from_slice(&candidate.seq);
        seq.extend_from_slice(&suffix);
        candidate.seq = seq;
        extended += 1;
        prefix_bases += prefix.len();
        suffix_bases += suffix.len();
    }
    let mut seen = HashSet::<Vec<u8>>::new();
    candidates.retain(|candidate| seen.insert(canonical_sequence(&candidate.seq)));
    (extended, prefix_bases, suffix_bases)
}

fn singleton_terminal_extension(
    sequence: &[u8],
    prefix: bool,
    read_kmers: &HashMap<u64, u32>,
    k: usize,
    max_singleton_edges: usize,
    max_bases: usize,
) -> Vec<u8> {
    if sequence.len() < k {
        return Vec::new();
    }
    let terminal = if prefix {
        &sequence[..k]
    } else {
        &sequence[sequence.len() - k..]
    };
    let Some(mut node) = dna::encode_kmer(terminal) else {
        return Vec::new();
    };
    let mut traversal = Vec::<u8>::new();
    let mut seen = HashSet::<u64>::from([node]);
    let mut used_singleton_bridge = false;
    while traversal.len() < max_bases {
        let solid = terminal_graph_neighbors(node, prefix, 2, read_kmers, k);
        let (bases, nodes) = if solid.len() == 1 {
            (vec![solid[0].0], vec![solid[0].1])
        } else if solid.len() > 1 || used_singleton_bridge {
            break;
        } else {
            let Some(bridge) =
                unique_singleton_terminal_bridge(node, prefix, read_kmers, k, max_singleton_edges)
            else {
                break;
            };
            used_singleton_bridge = true;
            (bridge.bases, bridge.nodes)
        };
        if traversal.len() + bases.len() > max_bases || nodes.iter().any(|next| seen.contains(next))
        {
            break;
        }
        traversal.extend_from_slice(&bases);
        seen.extend(nodes.iter().copied());
        node = *nodes.last().expect("terminal extension has a graph node");
    }
    if prefix {
        traversal.reverse();
    }
    traversal
}

fn unique_singleton_terminal_bridge(
    start: u64,
    prefix: bool,
    read_kmers: &HashMap<u64, u32>,
    k: usize,
    max_edges: usize,
) -> Option<SingletonTerminalBridge> {
    let mut states = vec![SingletonTerminalState {
        bases: Vec::new(),
        node: start,
        visited: vec![start],
    }];
    let mut solid_hits = Vec::<SingletonTerminalBridge>::new();
    let mut dead_ends = Vec::<SingletonTerminalBridge>::new();
    for _ in 0..max_edges {
        let mut next_states = Vec::<SingletonTerminalState>::new();
        for state in std::mem::take(&mut states) {
            let neighbors = terminal_graph_neighbors(state.node, prefix, 1, read_kmers, k);
            if neighbors.is_empty() && !state.bases.is_empty() {
                dead_ends.push(SingletonTerminalBridge {
                    bases: state.bases.clone(),
                    nodes: state.visited[1..].to_vec(),
                });
            }
            for (base, node, count) in neighbors {
                if state.visited.contains(&node) {
                    continue;
                }
                let mut bases = state.bases.clone();
                bases.push(base);
                let mut visited = state.visited.clone();
                visited.push(node);
                if count >= 2 {
                    solid_hits.push(SingletonTerminalBridge {
                        bases,
                        nodes: visited[1..].to_vec(),
                    });
                } else {
                    next_states.push(SingletonTerminalState {
                        bases,
                        node,
                        visited,
                    });
                }
            }
        }
        if !solid_hits.is_empty() {
            break;
        }
        states = next_states;
        if states.is_empty() {
            break;
        }
    }
    if solid_hits.is_empty() {
        for state in states {
            if terminal_graph_neighbors(state.node, prefix, 1, read_kmers, k).is_empty() {
                dead_ends.push(SingletonTerminalBridge {
                    bases: state.bases,
                    nodes: state.visited[1..].to_vec(),
                });
            }
        }
    }
    let candidates = if solid_hits.is_empty() {
        &mut dead_ends
    } else {
        &mut solid_hits
    };
    candidates.sort_by(|left, right| {
        left.bases
            .cmp(&right.bases)
            .then_with(|| left.nodes.cmp(&right.nodes))
    });
    candidates.dedup_by(|left, right| left.bases == right.bases && left.nodes == right.nodes);
    (candidates.len() == 1).then(|| candidates.remove(0))
}

fn terminal_graph_neighbors(
    node: u64,
    prefix: bool,
    min_count: u32,
    read_kmers: &HashMap<u64, u32>,
    k: usize,
) -> Vec<(u8, u64, u32)> {
    let mut neighbors = Vec::with_capacity(4);
    for base in 0..4_u64 {
        let next = if prefix {
            dna::predecessor(node, k, base)
        } else {
            dna::successor(node, k, base)
        };
        let count = read_kmers.get(&next).copied().unwrap_or(0);
        if count >= min_count {
            neighbors.push((dna::dec_base(base), next, count));
        }
    }
    neighbors
}

const CANONICAL_TERMINAL_BUBBLE_MAX_BASES: usize = 8;
const CANONICAL_TERMINAL_BUBBLE_MAX_PATH_RECORDS: usize = 3;
const CANONICAL_TERMINAL_BUBBLE_MIN_BRANCH_RATIO_PERCENT: u64 = 50;

fn canonical_terminal_graph_neighbors(
    node: u64,
    prefix: bool,
    min_count: u32,
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> Vec<(u8, u64, u32)> {
    let mut neighbors = Vec::with_capacity(4);
    for base in 0..4_u64 {
        let next = if prefix {
            dna::predecessor(node, k, base)
        } else {
            dna::successor(node, k, base)
        };
        let canonical = canonical_kmer_code(next, k);
        let count = solid_read_kmers
            .get(&canonical)
            .copied()
            .or_else(|| singleton_read_kmers.contains(&canonical).then_some(1))
            .unwrap_or(0);
        if count >= min_count {
            neighbors.push((dna::dec_base(base), next, count));
        }
    }
    neighbors
}

fn canonical_terminal_path_options(
    sequence: &[u8],
    prefix: bool,
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> Option<Vec<CanonicalTerminalPath>> {
    if sequence.len() < k {
        return None;
    }
    let terminal = if prefix {
        &sequence[..k]
    } else {
        &sequence[sequence.len() - k..]
    };
    let start = dna::encode_kmer(terminal)?;
    let mut active = vec![CanonicalTerminalState {
        bases: Vec::new(),
        node: start,
        visited: vec![start],
        used_singleton: false,
        branched: false,
    }];
    let mut completed = Vec::<CanonicalTerminalPath>::new();

    for _ in 0..CANONICAL_TERMINAL_BUBBLE_MAX_BASES {
        let active_count = active.len();
        let mut next = Vec::<CanonicalTerminalState>::new();
        for state in std::mem::take(&mut active) {
            let solid = canonical_terminal_graph_neighbors(
                state.node,
                prefix,
                2,
                solid_read_kmers,
                singleton_read_kmers,
                k,
            );
            let choices = if solid.is_empty() {
                let low_count = canonical_terminal_graph_neighbors(
                    state.node,
                    prefix,
                    1,
                    solid_read_kmers,
                    singleton_read_kmers,
                    k,
                );
                if low_count.is_empty() {
                    completed.push(CanonicalTerminalPath {
                        bases: state.bases,
                        dead_end: true,
                    });
                    continue;
                }
                if state.used_singleton || low_count.len() != 1 || low_count[0].2 != 1 {
                    return None;
                }
                low_count
            } else {
                if solid.len() > 2 || (solid.len() == 2 && (state.branched || active_count != 1)) {
                    return None;
                }
                if solid.len() == 2 {
                    let low = solid[0].2.min(solid[1].2) as u64;
                    let high = solid[0].2.max(solid[1].2) as u64;
                    if low.saturating_mul(100)
                        < high.saturating_mul(CANONICAL_TERMINAL_BUBBLE_MIN_BRANCH_RATIO_PERCENT)
                    {
                        return None;
                    }
                }
                solid
            };
            let branched = state.branched || choices.len() == 2;
            let used_singleton = state.used_singleton || choices[0].2 == 1;
            for (base, node, _) in choices {
                if state.visited.contains(&node) {
                    return None;
                }
                let mut bases = state.bases.clone();
                bases.push(base);
                let mut visited = state.visited.clone();
                visited.push(node);
                next.push(CanonicalTerminalState {
                    bases,
                    node,
                    visited,
                    used_singleton,
                    branched,
                });
            }
        }
        if next.is_empty() {
            active.clear();
            break;
        }
        active = next;
    }
    completed.extend(active.into_iter().map(|state| CanonicalTerminalPath {
        bases: state.bases,
        dead_end: false,
    }));
    if prefix {
        for path in &mut completed {
            path.bases.reverse();
        }
    }
    completed.sort_by(|left, right| left.bases.cmp(&right.bases));
    completed.dedup_by(|left, right| left.bases == right.bases);
    (!completed.is_empty() && completed.len() <= 2).then_some(completed)
}

fn canonical_terminal_bubble_variants(
    sequence: &[u8],
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> Vec<Vec<u8>> {
    let Some(prefixes) =
        canonical_terminal_path_options(sequence, true, solid_read_kmers, singleton_read_kmers, k)
    else {
        return Vec::new();
    };
    let Some(suffixes) =
        canonical_terminal_path_options(sequence, false, solid_read_kmers, singleton_read_kmers, k)
    else {
        return Vec::new();
    };
    let eligible = (prefixes.len() == 1
        && prefixes[0].dead_end
        && !prefixes[0].bases.is_empty()
        && suffixes.len() == 2)
        || (suffixes.len() == 1
            && suffixes[0].dead_end
            && !suffixes[0].bases.is_empty()
            && prefixes.len() == 2);
    if !eligible {
        return Vec::new();
    }
    let mut variants = Vec::<Vec<u8>>::new();
    for prefix in &prefixes {
        for suffix in &suffixes {
            let mut variant =
                Vec::with_capacity(prefix.bases.len() + sequence.len() + suffix.bases.len());
            variant.extend_from_slice(&prefix.bases);
            variant.extend_from_slice(sequence);
            variant.extend_from_slice(&suffix.bases);
            variants.push(variant);
        }
    }
    variants.sort();
    variants.dedup();
    (variants.len() == 2)
        .then_some(variants)
        .unwrap_or_default()
}

const CANONICAL_LONG_TERMINAL_MAX_BASES: usize = 192;
const CANONICAL_LONG_TERMINAL_MIN_BASES: usize = 128;
const CANONICAL_LONG_TERMINAL_MAX_PATHS: usize = 4;
const CANONICAL_LONG_TERMINAL_MAX_BRANCH_EVENTS: usize = 2;
const CANONICAL_LONG_TERMINAL_MIN_BRANCH_RATIO_PERCENT: u64 = 20;

fn canonical_long_terminal_path_options(
    sequence: &[u8],
    prefix: bool,
    solid_read_kmers: &HashMap<u64, u32>,
    k: usize,
) -> Option<Vec<CanonicalTerminalPath>> {
    if sequence.len() < k {
        return None;
    }
    let terminal = if prefix {
        &sequence[..k]
    } else {
        &sequence[sequence.len() - k..]
    };
    let start = dna::encode_kmer(terminal)?;
    let empty_singletons = HashSet::new();
    let mut active = vec![CanonicalLongTerminalState {
        bases: Vec::new(),
        node: start,
        visited: vec![start],
        branch_events: 0,
    }];
    let mut completed = Vec::<CanonicalTerminalPath>::new();

    for _ in 0..CANONICAL_LONG_TERMINAL_MAX_BASES {
        let mut next = Vec::<CanonicalLongTerminalState>::new();
        for state in std::mem::take(&mut active) {
            let choices = canonical_terminal_graph_neighbors(
                state.node,
                prefix,
                2,
                solid_read_kmers,
                &empty_singletons,
                k,
            );
            if choices.is_empty() {
                completed.push(CanonicalTerminalPath {
                    bases: state.bases,
                    dead_end: true,
                });
                continue;
            }
            let branch_events = state.branch_events + usize::from(choices.len() > 1);
            if choices.len() > CANONICAL_LONG_TERMINAL_MAX_PATHS
                || branch_events > CANONICAL_LONG_TERMINAL_MAX_BRANCH_EVENTS
                || completed.len() + next.len() + choices.len() > CANONICAL_LONG_TERMINAL_MAX_PATHS
            {
                return None;
            }
            if choices.len() > 1 {
                let low = choices.iter().map(|choice| choice.2).min().unwrap_or(0) as u64;
                let high = choices.iter().map(|choice| choice.2).max().unwrap_or(0) as u64;
                if low.saturating_mul(100)
                    < high.saturating_mul(CANONICAL_LONG_TERMINAL_MIN_BRANCH_RATIO_PERCENT)
                {
                    return None;
                }
            }
            for (base, node, _) in choices {
                if state.visited.contains(&node) {
                    return None;
                }
                let mut bases = state.bases.clone();
                bases.push(base);
                let mut visited = state.visited.clone();
                visited.push(node);
                next.push(CanonicalLongTerminalState {
                    bases,
                    node,
                    visited,
                    branch_events,
                });
            }
        }
        if next.is_empty() {
            active.clear();
            break;
        }
        active = next;
    }
    completed.extend(active.into_iter().map(|state| CanonicalTerminalPath {
        bases: state.bases,
        dead_end: false,
    }));
    if prefix {
        for path in &mut completed {
            path.bases.reverse();
        }
    }
    completed.sort_by(|left, right| left.bases.cmp(&right.bases));
    completed.dedup_by(|left, right| left.bases == right.bases);
    (completed.len() >= 2
        && completed.len() <= CANONICAL_LONG_TERMINAL_MAX_PATHS
        && completed
            .iter()
            .any(|path| path.dead_end && path.bases.len() >= CANONICAL_LONG_TERMINAL_MIN_BASES))
    .then_some(completed)
}

fn canonical_long_terminal_variants(
    sequence: &[u8],
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> Vec<Vec<u8>> {
    let prefix_paths = canonical_long_terminal_path_options(sequence, true, solid_read_kmers, k);
    let suffix_paths = canonical_long_terminal_path_options(sequence, false, solid_read_kmers, k);
    let fixed_prefix =
        canonical_terminal_path_options(sequence, true, solid_read_kmers, singleton_read_kmers, k)
            .filter(|paths| paths.len() == 1 && paths[0].dead_end);
    let fixed_suffix =
        canonical_terminal_path_options(sequence, false, solid_read_kmers, singleton_read_kmers, k)
            .filter(|paths| paths.len() == 1 && paths[0].dead_end);

    let (prefixes, suffixes) = match (prefix_paths, suffix_paths, fixed_prefix, fixed_suffix) {
        (Some(prefixes), None, _, Some(suffixes)) => (prefixes, suffixes),
        (None, Some(suffixes), Some(prefixes), _) => (prefixes, suffixes),
        _ => return Vec::new(),
    };
    let mut variants = Vec::<Vec<u8>>::new();
    for prefix in prefixes {
        for suffix in &suffixes {
            let mut variant =
                Vec::with_capacity(prefix.bases.len() + sequence.len() + suffix.bases.len());
            variant.extend_from_slice(&prefix.bases);
            variant.extend_from_slice(sequence);
            variant.extend_from_slice(&suffix.bases);
            variants.push(variant);
        }
    }
    variants.sort();
    variants.dedup();
    (variants.len() >= 2 && variants.len() <= CANONICAL_LONG_TERMINAL_MAX_PATHS)
        .then_some(variants)
        .unwrap_or_default()
}

const CANONICAL_DOMINANT_TERMINAL_MIN_BASES: usize = 32;
const CANONICAL_DOMINANT_TERMINAL_MAX_BASES: usize = 64;
const CANONICAL_DOMINANT_TERMINAL_MIN_RATIO: u32 = 4;
const FINAL_INCUMBENT_DOMINANT_TERMINAL_MIN_BASES: usize = 32;
const FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_MIN_BASES: usize = 129;
const FINAL_INCUMBENT_DOMINANT_TERMINAL_MAX_BASES_EXCLUSIVE: usize = 301;
const FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_MIN_FAMILY_RECORDS: usize = 2;
const FINAL_INCUMBENT_DOMINANT_TERMINAL_SHORT_OPPOSITE_MIN_K: usize = 4;
const FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_PREFIX_MIN_BASES: usize = 301;
const FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_PREFIX_MAX_BASES: usize = 1_000;
const FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_PREFIX_MIN_READ_LENGTHS: usize = 4;
const CANONICAL_SINGLETON_TIP_MAX_BASES: usize = 31;
const CANONICAL_SINGLETON_TIP_MAX_INITIAL_BRANCHES: usize = 2;
const UNSUPPORTED_PREFIX_QUARTET_MIN_SEQUENCE_KMERS: usize = 12;
const UNSUPPORTED_PREFIX_QUARTET_MAX_SEQUENCE_KMERS: usize = 16;
const UNSUPPORTED_PREFIX_QUARTET_MAX_INCUMBENTS: usize = 2;
const UNSUPPORTED_PREFIX_QUARTET_MIN_PROPER_MATE_SUPPORT: u32 = 80;

fn canonical_dominant_terminal_path(
    sequence: &[u8],
    prefix: bool,
    solid_read_kmers: &HashMap<u64, u32>,
    k: usize,
    max_bases_exclusive: usize,
) -> Option<CanonicalTerminalPath> {
    if sequence.len() < k {
        return None;
    }
    let terminal = if prefix {
        &sequence[..k]
    } else {
        &sequence[sequence.len() - k..]
    };
    let mut node = dna::encode_kmer(terminal)?;
    let empty_singletons = HashSet::new();
    let mut bases = Vec::<u8>::new();
    let mut visited = HashSet::<u64>::from([node]);
    for _ in 0..max_bases_exclusive {
        let mut choices = canonical_terminal_graph_neighbors(
            node,
            prefix,
            2,
            solid_read_kmers,
            &empty_singletons,
            k,
        );
        if choices.is_empty() {
            if prefix {
                bases.reverse();
            }
            return Some(CanonicalTerminalPath {
                bases,
                dead_end: true,
            });
        }
        choices.sort_by(|left, right| {
            right
                .2
                .cmp(&left.2)
                .then_with(|| left.0.cmp(&right.0))
                .then_with(|| left.1.cmp(&right.1))
        });
        if choices.len() > 1
            && choices[0].2
                < choices[1]
                    .2
                    .saturating_mul(CANONICAL_DOMINANT_TERMINAL_MIN_RATIO)
        {
            return None;
        }
        let (base, next, _) = choices[0];
        if !visited.insert(next) {
            return None;
        }
        bases.push(base);
        node = next;
    }
    None
}

fn canonical_dominant_terminal_completion(
    sequence: &[u8],
    solid_read_kmers: &HashMap<u64, u32>,
    k: usize,
) -> Option<(Vec<u8>, usize)> {
    canonical_dominant_terminal_completion_bounded(
        sequence,
        solid_read_kmers,
        k,
        CANONICAL_DOMINANT_TERMINAL_MIN_BASES,
        CANONICAL_DOMINANT_TERMINAL_MAX_BASES,
    )
}

fn canonical_dominant_terminal_completion_bounded(
    sequence: &[u8],
    solid_read_kmers: &HashMap<u64, u32>,
    k: usize,
    min_bases: usize,
    max_bases_exclusive: usize,
) -> Option<(Vec<u8>, usize)> {
    let prefix =
        canonical_dominant_terminal_path(sequence, true, solid_read_kmers, k, max_bases_exclusive)?;
    let suffix = canonical_dominant_terminal_path(
        sequence,
        false,
        solid_read_kmers,
        k,
        max_bases_exclusive,
    )?;
    let (prefix_bases, suffix_bases, added) = if prefix.bases.is_empty()
        && suffix.dead_end
        && (min_bases..max_bases_exclusive).contains(&suffix.bases.len())
    {
        let added = suffix.bases.len();
        (prefix.bases, suffix.bases, added)
    } else if suffix.bases.is_empty()
        && prefix.dead_end
        && (min_bases..max_bases_exclusive).contains(&prefix.bases.len())
    {
        let added = prefix.bases.len();
        (prefix.bases, suffix.bases, added)
    } else {
        return None;
    };
    let mut completed =
        Vec::with_capacity(prefix_bases.len() + sequence.len() + suffix_bases.len());
    completed.extend_from_slice(&prefix_bases);
    completed.extend_from_slice(sequence);
    completed.extend_from_slice(&suffix_bases);
    Some((completed, added))
}

fn canonical_dominant_terminal_completion_with_short_opposite_tip(
    sequence: &[u8],
    solid_read_kmers: &HashMap<u64, u32>,
    k: usize,
    min_bases: usize,
    max_bases_exclusive: usize,
    max_opposite_tip_bases: usize,
) -> Option<(Vec<u8>, usize, usize)> {
    let prefix =
        canonical_dominant_terminal_path(sequence, true, solid_read_kmers, k, max_bases_exclusive)?;
    let suffix = canonical_dominant_terminal_path(
        sequence,
        false,
        solid_read_kmers,
        k,
        max_bases_exclusive,
    )?;
    if !prefix.dead_end || !suffix.dead_end {
        return None;
    }
    let short_tip = 1..=max_opposite_tip_bases;
    let long_tip = min_bases..max_bases_exclusive;
    let (prefix_bases, suffix_bases, added, opposite_tip_bases) =
        if long_tip.contains(&prefix.bases.len()) && short_tip.contains(&suffix.bases.len()) {
            let added = prefix.bases.len();
            let opposite = suffix.bases.len();
            (prefix.bases, Vec::new(), added, opposite)
        } else if long_tip.contains(&suffix.bases.len()) && short_tip.contains(&prefix.bases.len())
        {
            let added = suffix.bases.len();
            let opposite = prefix.bases.len();
            (Vec::new(), suffix.bases, added, opposite)
        } else {
            return None;
        };
    let mut completed =
        Vec::with_capacity(prefix_bases.len() + sequence.len() + suffix_bases.len());
    completed.extend_from_slice(&prefix_bases);
    completed.extend_from_slice(sequence);
    completed.extend_from_slice(&suffix_bases);
    Some((completed, added, opposite_tip_bases))
}

fn canonical_dominant_long_prefix_completion_with_short_opposite_tip(
    sequence: &[u8],
    solid_read_kmers: &HashMap<u64, u32>,
    k: usize,
) -> Option<(Vec<u8>, usize, usize)> {
    let max_bases_exclusive =
        FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_PREFIX_MAX_BASES.saturating_add(1);
    let prefix =
        canonical_dominant_terminal_path(sequence, true, solid_read_kmers, k, max_bases_exclusive)?;
    let suffix = canonical_dominant_terminal_path(sequence, false, solid_read_kmers, k, k)?;
    if !prefix.dead_end
        || !suffix.dead_end
        || !(FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_PREFIX_MIN_BASES
            ..=FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_PREFIX_MAX_BASES)
            .contains(&prefix.bases.len())
        || suffix.bases.len() > k.saturating_sub(1)
    {
        return None;
    }
    let added_bases = prefix.bases.len();
    let opposite_tip_bases = suffix.bases.len();
    let mut completed = Vec::with_capacity(added_bases + sequence.len());
    completed.extend_from_slice(&prefix.bases);
    completed.extend_from_slice(sequence);
    Some((completed, added_bases, opposite_tip_bases))
}

fn canonical_singleton_tip_terminal_variants(
    sequence: &[u8],
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> Vec<SingletonTipTerminalVariant> {
    if sequence.len() < k {
        return Vec::new();
    }
    let mut variants = Vec::new();
    let mut seen_sequences = HashSet::<Vec<u8>>::new();
    for prefix in [true, false] {
        let terminal = if prefix {
            &sequence[..k]
        } else {
            &sequence[sequence.len() - k..]
        };
        let Some(start) = dna::encode_kmer(terminal) else {
            continue;
        };
        if !canonical_terminal_graph_neighbors(
            start,
            prefix,
            2,
            solid_read_kmers,
            singleton_read_kmers,
            k,
        )
        .is_empty()
        {
            continue;
        }
        let initial = canonical_terminal_graph_neighbors(
            start,
            prefix,
            1,
            solid_read_kmers,
            singleton_read_kmers,
            k,
        );
        if initial.is_empty()
            || initial.len() > CANONICAL_SINGLETON_TIP_MAX_INITIAL_BRANCHES
            || initial.iter().any(|choice| choice.2 != 1)
        {
            continue;
        }
        for (base, mut node, _) in initial {
            let mut bases = vec![base];
            let mut visited = HashSet::<u64>::from([start, node]);
            let mut dead_end = false;
            while bases.len() < CANONICAL_SINGLETON_TIP_MAX_BASES {
                let mut choices = canonical_terminal_graph_neighbors(
                    node,
                    prefix,
                    1,
                    solid_read_kmers,
                    singleton_read_kmers,
                    k,
                );
                if choices.is_empty() {
                    dead_end = true;
                    break;
                }
                choices.sort_by(|left, right| {
                    right
                        .2
                        .cmp(&left.2)
                        .then_with(|| left.0.cmp(&right.0))
                        .then_with(|| left.1.cmp(&right.1))
                });
                if choices.len() > 1
                    && choices[0].2
                        < choices[1]
                            .2
                            .saturating_mul(CANONICAL_DOMINANT_TERMINAL_MIN_RATIO)
                {
                    break;
                }
                let (next_base, next, _) = choices[0];
                if !visited.insert(next) {
                    break;
                }
                bases.push(next_base);
                node = next;
            }
            if !dead_end
                && bases.len() == CANONICAL_SINGLETON_TIP_MAX_BASES
                && canonical_terminal_graph_neighbors(
                    node,
                    prefix,
                    1,
                    solid_read_kmers,
                    singleton_read_kmers,
                    k,
                )
                .is_empty()
            {
                dead_end = true;
            }
            if !dead_end {
                continue;
            }
            if prefix {
                bases.reverse();
            }
            let mut seq = Vec::with_capacity(sequence.len() + bases.len());
            if prefix {
                seq.extend_from_slice(&bases);
            }
            seq.extend_from_slice(sequence);
            if !prefix {
                seq.extend_from_slice(&bases);
            }
            if seen_sequences.insert(canonical_sequence(&seq)) {
                variants.push(SingletonTipTerminalVariant {
                    seq,
                    prefix,
                    added_bases: bases.len(),
                });
            }
        }
    }
    variants.sort_by(|left, right| {
        left.added_bases
            .cmp(&right.added_bases)
            .then_with(|| right.prefix.cmp(&left.prefix))
            .then_with(|| left.seq.cmp(&right.seq))
    });
    variants.truncate(1);
    variants
}

fn canonical_terminal_is_unobserved(
    sequence: &[u8],
    prefix: bool,
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> bool {
    if sequence.len() < k {
        return false;
    }
    let terminal = if prefix {
        &sequence[..k]
    } else {
        &sequence[sequence.len() - k..]
    };
    dna::encode_kmer(terminal).is_some_and(|node| {
        canonical_terminal_graph_neighbors(
            node,
            prefix,
            1,
            solid_read_kmers,
            singleton_read_kmers,
            k,
        )
        .is_empty()
    })
}

fn unsupported_prefix_quartet(sequence: &[u8]) -> Vec<Vec<u8>> {
    b"ACGT"
        .iter()
        .map(|&base| {
            let mut variant = Vec::with_capacity(sequence.len() + 1);
            variant.push(base);
            variant.extend_from_slice(sequence);
            variant
        })
        .collect()
}

fn component_read_unitigs(
    records: &[Record],
    read_kmers: &HashMap<u64, u32>,
    args: &StitchArgs,
) -> Vec<VirtualSpanningRecord> {
    let mut component_postings = HashMap::<u64, Vec<&str>>::new();
    for record in records {
        for marker in unique_kmers(&record.seq, args.k, false) {
            component_postings
                .entry(marker)
                .or_default()
                .push(record.component.as_str());
        }
    }
    for components in component_postings.values_mut() {
        components.sort_unstable();
        components.dedup();
    }

    assembler::build_unitig_sequences_from_kmer_counts(
        read_kmers,
        args.k,
        args.component_spanning_min_count,
        args.component_spanning_read_unitig_min_len,
    )
    .into_iter()
    .enumerate()
    .filter_map(|(index, seq)| {
        let mut votes = BTreeMap::<&str, usize>::new();
        for marker in unique_kmers(&seq, args.k, false) {
            if let Some(components) = component_postings.get(&marker) {
                for &component in components {
                    *votes.entry(component).or_default() += 1;
                }
            }
        }
        let component = votes
            .into_iter()
            .max_by(|(left_name, left_votes), (right_name, right_votes)| {
                left_votes
                    .cmp(right_votes)
                    .then_with(|| left_name.cmp(right_name))
            })?
            .0;
        Some(VirtualSpanningRecord {
            name: format!("{component}_read_unitig{}", index + 1),
            component: component.to_string(),
            seq,
        })
    })
    .collect()
}

fn spanning_source_orientations(records: &[Record], k: usize) -> Vec<SpanningOrientedRecord> {
    let mut oriented = Vec::with_capacity(records.len() * 2);
    for (record, source) in records.iter().enumerate() {
        if source.seq.len() < k {
            continue;
        }
        oriented.push(SpanningOrientedRecord {
            record,
            reverse: false,
            name: source.name.clone(),
            component: source.component.clone(),
            seq: source.seq.clone(),
        });
        oriented.push(SpanningOrientedRecord {
            record,
            reverse: true,
            name: source.name.clone(),
            component: source.component.clone(),
            seq: dna::revcomp(&source.seq),
        });
    }
    oriented
}

fn spanning_target_index(
    oriented: &[SpanningOrientedRecord],
    k: usize,
) -> HashMap<u64, Vec<usize>> {
    let mut targets = HashMap::<u64, Vec<usize>>::new();
    for (state, record) in oriented.iter().enumerate() {
        if let Some(marker) = dna::encode_kmer(&record.seq[..k]) {
            targets.entry(marker).or_default().push(state);
        }
    }
    targets
}

fn bridge_beam_order(left: &BridgeBeamState, right: &BridgeBeamState) -> Ordering {
    right
        .min_support
        .cmp(&left.min_support)
        .then_with(|| right.support_sum.cmp(&left.support_sum))
        .then_with(|| left.added.len().cmp(&right.added.len()))
        .then_with(|| left.node.cmp(&right.node))
        .then_with(|| left.added.cmp(&right.added))
}

fn low_count_bridge_order(
    left: &LowCountBridgeCandidate,
    right: &LowCountBridgeCandidate,
) -> Ordering {
    right
        .min_support
        .cmp(&left.min_support)
        .then_with(|| {
            let left_scaled = left.support_sum.saturating_mul(right.graph_edges as u64);
            let right_scaled = right.support_sum.saturating_mul(left.graph_edges as u64);
            right_scaled.cmp(&left_scaled)
        })
        .then_with(|| left.graph_edges.cmp(&right.graph_edges))
        .then_with(|| left.seq.cmp(&right.seq))
        .then_with(|| left.left_state.cmp(&right.left_state))
        .then_with(|| left.right_state.cmp(&right.right_state))
}

const COMPONENT_SPANNING_PROPER_MATE_INDEX_STEP: usize = 16;
const COMPONENT_SPANNING_PROPER_MATE_FRACTIONAL_SCALE: u64 = 1_000_000;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct ProperMateSupport {
    raw: u32,
    unique: u32,
    fractional: u64,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct ProperMateMultiplicityStats {
    mapped_pairs: usize,
    ambiguous_pairs: usize,
    max_gene_candidates_per_pair: usize,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct ProperMateEquivalenceClass {
    candidates: Vec<usize>,
    count: u32,
}

#[derive(Debug)]
struct ProperMatePathKmerUnit {
    records: Vec<usize>,
    raw: u64,
    fractional: u64,
    max_len: usize,
    kmers: Vec<u64>,
}

#[derive(Debug)]
struct ProperMateFragmentUnit {
    records: Vec<usize>,
    candidate_index: Option<usize>,
    raw: u64,
    fractional: u64,
    max_len: usize,
}

#[derive(Debug)]
struct FinalContainmentUnit {
    records: Vec<usize>,
    max_len: usize,
    proper_mate_support: u64,
}

#[derive(Debug)]
struct FinalPathKmerUnit {
    records: Vec<usize>,
    max_len: usize,
    proper_mate_support: u64,
    kmers: Vec<u64>,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum FinalPathKmerConfidence {
    VeryLow,
    Low,
    High,
}

fn proper_mate_original_candidate(record: &Record) -> &str {
    header_value(&record.header, "original_candidate").unwrap_or(record.name.as_str())
}

fn score_component_spanning_proper_mates(
    args: &StitchArgs,
    candidates: &[ComponentSpanningPath],
    candidate_genes: &[Option<String>],
    collect_equivalence_classes: bool,
) -> Result<(
    Vec<ProperMateSupport>,
    Vec<ProperMateEquivalenceClass>,
    usize,
    ProperMateMultiplicityStats,
)> {
    let (index, marker_count) = candidate_sequence_index(
        candidates,
        args.k,
        COMPONENT_SPANNING_PROPER_MATE_INDEX_STEP,
    );
    let mut support = vec![ProperMateSupport::default(); candidates.len()];
    let mut multiplicity = ProperMateMultiplicityStats::default();
    let mut equivalence_class_counts = HashMap::<Vec<usize>, u32>::new();
    if index.is_empty() {
        return Ok((support, Vec::new(), marker_count, multiplicity));
    }
    let mut gene_ids_by_name = BTreeMap::<&str, usize>::new();
    for gene in candidate_genes.iter().filter_map(Option::as_deref) {
        let next = gene_ids_by_name.len();
        gene_ids_by_name.entry(gene).or_insert(next);
    }
    let candidate_gene_ids = candidate_genes
        .iter()
        .map(|gene| {
            gene.as_deref()
                .and_then(|name| gene_ids_by_name.get(name).copied())
        })
        .collect::<Vec<_>>();

    let mut left_reader = FastxReader::from_path(&args.left)?;
    let mut right_reader = FastxReader::from_path(
        args.right
            .as_ref()
            .expect("proper-mate selection validated paired reads"),
    )?;
    let mut left = Vec::new();
    let mut right = Vec::new();
    let mut forward_left = Vec::<(usize, usize)>::new();
    let mut forward_right = Vec::<(usize, usize)>::new();
    let mut reverse_left = Vec::<(usize, usize)>::new();
    let mut reverse_right = Vec::<(usize, usize)>::new();
    let mut pair_candidates = Vec::<usize>::new();
    loop {
        if !left_reader.next_sequence_into(&mut left)?
            || !right_reader.next_sequence_into(&mut right)?
        {
            break;
        }
        let reverse_complement_left = dna::revcomp(&left);
        let reverse_complement_right = dna::revcomp(&right);
        exact_candidate_mappings(&left, candidates, args.k, &index, &mut forward_left);
        exact_candidate_mappings(
            &reverse_complement_right,
            candidates,
            args.k,
            &index,
            &mut forward_right,
        );
        exact_candidate_mappings(&right, candidates, args.k, &index, &mut reverse_left);
        exact_candidate_mappings(
            &reverse_complement_left,
            candidates,
            args.k,
            &index,
            &mut reverse_right,
        );
        pair_candidates.clear();
        collect_proper_mate_candidates(
            &forward_left,
            &forward_right,
            args.component_spanning_proper_mate_min_span,
            args.component_spanning_proper_mate_max_span,
            &mut pair_candidates,
        );
        collect_proper_mate_candidates(
            &reverse_left,
            &reverse_right,
            args.component_spanning_proper_mate_min_span,
            args.component_spanning_proper_mate_max_span,
            &mut pair_candidates,
        );
        pair_candidates.sort_unstable();
        pair_candidates.dedup();
        credit_proper_mate_pair(
            &mut support,
            &mut pair_candidates,
            &candidate_gene_ids,
            &mut equivalence_class_counts,
            collect_equivalence_classes,
            &mut multiplicity,
        );
    }
    let mut equivalence_classes = equivalence_class_counts
        .into_iter()
        .map(|(candidates, count)| ProperMateEquivalenceClass { candidates, count })
        .collect::<Vec<_>>();
    equivalence_classes.sort_by(|left, right| left.candidates.cmp(&right.candidates));
    Ok((support, equivalence_classes, marker_count, multiplicity))
}

fn credit_proper_mate_pair(
    support: &mut [ProperMateSupport],
    pair_candidates: &mut Vec<usize>,
    candidate_gene_ids: &[Option<usize>],
    equivalence_class_counts: &mut HashMap<Vec<usize>, u32>,
    collect_equivalence_classes: bool,
    stats: &mut ProperMateMultiplicityStats,
) {
    if pair_candidates.is_empty() {
        return;
    }
    stats.mapped_pairs += 1;
    for &candidate in pair_candidates.iter() {
        support[candidate].raw = support[candidate].raw.saturating_add(1);
    }
    pair_candidates.sort_unstable_by_key(|&candidate| {
        (
            candidate_gene_ids
                .get(candidate)
                .copied()
                .flatten()
                .unwrap_or(usize::MAX),
            candidate,
        )
    });
    let mut start = 0;
    let mut ambiguous = false;
    while start < pair_candidates.len() {
        let Some(gene) = candidate_gene_ids
            .get(pair_candidates[start])
            .copied()
            .flatten()
        else {
            break;
        };
        let end = pair_candidates[start..]
            .partition_point(|&candidate| candidate_gene_ids[candidate] == Some(gene))
            + start;
        let candidates_in_gene = end - start;
        if collect_equivalence_classes {
            let class = pair_candidates[start..end].to_vec();
            let count = equivalence_class_counts.entry(class).or_default();
            *count = count.saturating_add(1);
        }
        stats.max_gene_candidates_per_pair =
            stats.max_gene_candidates_per_pair.max(candidates_in_gene);
        ambiguous |= candidates_in_gene > 1;
        let credit = COMPONENT_SPANNING_PROPER_MATE_FRACTIONAL_SCALE
            .checked_div(candidates_in_gene as u64)
            .unwrap_or(0);
        for &candidate in &pair_candidates[start..end] {
            support[candidate].fractional = support[candidate].fractional.saturating_add(credit);
            if candidates_in_gene == 1 {
                support[candidate].unique = support[candidate].unique.saturating_add(1);
            }
        }
        start = end;
    }
    stats.ambiguous_pairs += usize::from(ambiguous);
}

fn candidate_sequence_index(
    candidates: &[ComponentSpanningPath],
    k: usize,
    step: usize,
) -> (HashMap<u64, Vec<CandidateSequenceMarker>>, usize) {
    let mut index = HashMap::<u64, Vec<CandidateSequenceMarker>>::new();
    let mut marker_count = 0_usize;
    for (candidate, record) in candidates.iter().enumerate() {
        if record.seq.len() < k {
            continue;
        }
        for position in (0..=record.seq.len() - k).step_by(step.max(1)) {
            let Some(marker) = dna::encode_kmer(&record.seq[position..position + k]) else {
                continue;
            };
            index
                .entry(marker)
                .or_default()
                .push(CandidateSequenceMarker {
                    candidate,
                    position,
                });
            marker_count += 1;
        }
    }
    (index, marker_count)
}

fn exact_candidate_mappings(
    sequence: &[u8],
    candidates: &[ComponentSpanningPath],
    k: usize,
    index: &HashMap<u64, Vec<CandidateSequenceMarker>>,
    mappings: &mut Vec<(usize, usize)>,
) {
    mappings.clear();
    if sequence.len() < k {
        return;
    }
    for (read_position, window) in sequence.windows(k).enumerate() {
        let Some(marker) = dna::encode_kmer(window) else {
            continue;
        };
        let Some(postings) = index.get(&marker) else {
            continue;
        };
        for posting in postings {
            if posting.position < read_position {
                continue;
            }
            let start = posting.position - read_position;
            let candidate = &candidates[posting.candidate].seq;
            let Some(end) = start.checked_add(sequence.len()) else {
                continue;
            };
            if end <= candidate.len() && candidate[start..end] == *sequence {
                mappings.push((posting.candidate, start));
            }
        }
    }
    mappings.sort_unstable();
    mappings.dedup();
}

fn collect_proper_mate_candidates(
    left: &[(usize, usize)],
    right: &[(usize, usize)],
    min_span: usize,
    max_span: usize,
    out: &mut Vec<usize>,
) {
    let mut left_start = 0_usize;
    let mut right_start = 0_usize;
    while left_start < left.len() && right_start < right.len() {
        let candidate = left[left_start].0;
        match candidate.cmp(&right[right_start].0) {
            Ordering::Less => {
                left_start += 1;
                continue;
            }
            Ordering::Greater => {
                right_start += 1;
                continue;
            }
            Ordering::Equal => {}
        }
        let left_end =
            left[left_start..].partition_point(|&(other, _)| other == candidate) + left_start;
        let right_end =
            right[right_start..].partition_point(|&(other, _)| other == candidate) + right_start;
        let proper = left[left_start..left_end]
            .iter()
            .any(|&(_, left_position)| {
                right[right_start..right_end]
                    .iter()
                    .any(|&(_, right_position)| {
                        right_position
                            .checked_sub(left_position)
                            .is_some_and(|span| span >= min_span && span <= max_span)
                    })
            });
        if proper {
            out.push(candidate);
        }
        left_start = left_end;
        right_start = right_end;
    }
}

fn component_spanning_foreign_source_count(
    candidate: &ComponentSpanningPath,
    gene: &str,
    source_genes: &HashMap<&str, &str>,
) -> usize {
    candidate
        .members
        .iter()
        .filter_map(|member| {
            source_genes
                .get(member.trim_end_matches(['+', '-']))
                .copied()
        })
        .filter(|source_gene| *source_gene != gene)
        .count()
}

fn component_spanning_native_source_count(
    candidate: &ComponentSpanningPath,
    gene: &str,
    source_genes: &HashMap<&str, &str>,
) -> usize {
    candidate
        .members
        .iter()
        .filter_map(|member| {
            source_genes
                .get(member.trim_end_matches(['+', '-']))
                .copied()
        })
        .filter(|source_gene| *source_gene == gene)
        .count()
}

fn component_spanning_native_source_path(
    candidate: &ComponentSpanningPath,
    source_genes: &HashMap<&str, &str>,
) -> Option<String> {
    let members = candidate
        .members
        .iter()
        .filter(|member| source_genes.contains_key(member.trim_end_matches(['+', '-'])))
        .map(String::as_str)
        .collect::<Vec<_>>();
    (!members.is_empty()).then(|| members.join(","))
}

fn proper_mate_boundary_has_novelty(
    foreign_sources: usize,
    max_foreign_sources: usize,
    min_novel_kmers: usize,
    sequence_kmers: &[u64],
    covered_kmers: Option<&[u64]>,
) -> bool {
    foreign_sources != max_foreign_sources
        || sequence_kmers
            .iter()
            .filter(|kmer| {
                !covered_kmers.is_some_and(|covered| covered.binary_search(kmer).is_ok())
            })
            .count()
            >= min_novel_kmers
}

fn compact_proper_mate_terminal_signatures(
    records: Vec<Record>,
    anchor_bases: usize,
    max_paths_per_signature: usize,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    if max_paths_per_signature == 0 {
        return records;
    }
    let mut candidates = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            record
                .header
                .contains("component_spanning_proper_mate_selected=1")
                .then_some(index)
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|&left, &right| {
        let left_record = &records[left];
        let right_record = &records[right];
        let left_anchor = anchor_bases.min(left_record.seq.len());
        let right_anchor = anchor_bases.min(right_record.seq.len());
        left_record
            .gene
            .cmp(&right_record.gene)
            .then_with(|| left_record.seq[..left_anchor].cmp(&right_record.seq[..right_anchor]))
            .then_with(|| {
                left_record.seq[left_record.seq.len() - left_anchor..]
                    .cmp(&right_record.seq[right_record.seq.len() - right_anchor..])
            })
            .then_with(|| left.cmp(&right))
    });
    let mut keep = vec![true; records.len()];
    let mut start = 0;
    while start < candidates.len() {
        let mut end = start + 1;
        while end < candidates.len() {
            let left = &records[candidates[start]];
            let right = &records[candidates[end]];
            let left_anchor = anchor_bases.min(left.seq.len());
            let right_anchor = anchor_bases.min(right.seq.len());
            if left.gene != right.gene
                || left.seq[..left_anchor] != right.seq[..right_anchor]
                || left.seq[left.seq.len() - left_anchor..]
                    != right.seq[right.seq.len() - right_anchor..]
            {
                break;
            }
            end += 1;
        }
        candidates[start..end].sort_by(|&left, &right| {
            records[left]
                .seq
                .len()
                .cmp(&records[right].seq.len())
                .then_with(|| {
                    header_u64(&records[right].header, "proper_mate_support")
                        .cmp(&header_u64(&records[left].header, "proper_mate_support"))
                })
                .then_with(|| left.cmp(&right))
        });
        for &index in candidates[start..end].iter().skip(max_paths_per_signature) {
            keep[index] = false;
            stats.proper_mate_terminal_signature_filtered_candidates += 1;
        }
        start = end;
    }
    stats.proper_mate_selected_candidates = stats
        .proper_mate_selected_candidates
        .saturating_sub(stats.proper_mate_terminal_signature_filtered_candidates);
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn compact_support_dominated_proper_mate_terminal_containments(
    records: Vec<Record>,
    min_support_ratio: u64,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    if min_support_ratio == 0 {
        return records;
    }
    let mut candidates = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            record
                .header
                .contains("component_spanning_proper_mate_selected=1")
                .then_some(index)
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|&left, &right| {
        records[left]
            .gene
            .cmp(&records[right].gene)
            .then_with(|| left.cmp(&right))
    });
    let mut keep = vec![true; records.len()];
    let mut start = 0;
    while start < candidates.len() {
        let gene = records[candidates[start]].gene.as_str();
        let end = candidates[start..].partition_point(|&index| records[index].gene == gene) + start;
        for &query_index in &candidates[start..end] {
            let query = &records[query_index];
            let query_support = header_u64(&query.header, "proper_mate_support");
            let required_support = query_support.saturating_mul(min_support_ratio);
            let reverse_query = dna::revcomp(&query.seq);
            let dominated = candidates[start..end]
                .iter()
                .copied()
                .any(|container_index| {
                    if query_index == container_index {
                        return false;
                    }
                    let container = &records[container_index];
                    container.seq.len() > query.seq.len()
                        && header_u64(&container.header, "proper_mate_support") >= required_support
                        && (container.seq.starts_with(&query.seq)
                            || container.seq.ends_with(&query.seq)
                            || container.seq.starts_with(&reverse_query)
                            || container.seq.ends_with(&reverse_query))
                });
            if dominated {
                keep[query_index] = false;
                stats.proper_mate_terminal_containment_filtered_candidates += 1;
            }
        }
        start = end;
    }
    stats.proper_mate_selected_candidates = stats
        .proper_mate_selected_candidates
        .saturating_sub(stats.proper_mate_terminal_containment_filtered_candidates);
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn support_reaches_percent(container: u64, query: u64, percent: u64) -> bool {
    (container as u128).saturating_mul(100) >= (query as u128).saturating_mul(percent as u128)
}

fn terminally_contains(container: &[u8], query: &[u8], reverse_query: &[u8]) -> bool {
    container.starts_with(query)
        || container.ends_with(query)
        || container.starts_with(reverse_query)
        || container.ends_with(reverse_query)
}

fn internally_contains(container: &[u8], query: &[u8], reverse_query: &[u8]) -> bool {
    let contains = |needle: &[u8]| {
        container.len() > needle.len()
            && container
                .windows(needle.len())
                .any(|window| window == needle)
            && !container.starts_with(needle)
            && !container.ends_with(needle)
    };
    contains(query) || contains(reverse_query)
}

fn compact_fractionally_dominated_proper_mate_terminal_containments(
    records: Vec<Record>,
    min_containers: usize,
    min_raw_support_percent: u64,
    min_fractional_support_percent: u64,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    if min_containers == 0 {
        return records;
    }
    let mut candidates = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            record
                .header
                .contains("component_spanning_proper_mate_selected=1")
                .then_some(index)
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|&left, &right| {
        records[left]
            .gene
            .cmp(&records[right].gene)
            .then_with(|| left.cmp(&right))
    });
    let mut keep = vec![true; records.len()];
    let mut start = 0;
    while start < candidates.len() {
        let gene = records[candidates[start]].gene.as_str();
        let end = candidates[start..].partition_point(|&index| records[index].gene == gene) + start;
        for &query_index in &candidates[start..end] {
            let query = &records[query_index];
            let query_raw = header_u64(&query.header, "proper_mate_support");
            let query_fractional = header_u64(&query.header, "proper_mate_fractional_support");
            if query_raw == 0 || query_fractional == 0 {
                continue;
            }
            let reverse_query = dna::revcomp(&query.seq);
            let mut container_candidates = Vec::<&str>::new();
            for &container_index in &candidates[start..end] {
                if query_index == container_index {
                    continue;
                }
                let container = &records[container_index];
                if container.seq.len() <= query.seq.len()
                    || !support_reaches_percent(
                        header_u64(&container.header, "proper_mate_support"),
                        query_raw,
                        min_raw_support_percent,
                    )
                    || !support_reaches_percent(
                        header_u64(&container.header, "proper_mate_fractional_support"),
                        query_fractional,
                        min_fractional_support_percent,
                    )
                    || !terminally_contains(&container.seq, &query.seq, &reverse_query)
                {
                    continue;
                }
                let candidate = header_value(&container.header, "original_candidate")
                    .unwrap_or(container.name.as_str());
                if !container_candidates.contains(&candidate) {
                    container_candidates.push(candidate);
                }
                if container_candidates.len() == min_containers {
                    break;
                }
            }
            if container_candidates.len() == min_containers {
                keep[query_index] = false;
                stats.proper_mate_multi_terminal_containment_filtered_candidates += 1;
            }
        }
        start = end;
    }
    stats.proper_mate_selected_candidates = stats
        .proper_mate_selected_candidates
        .saturating_sub(stats.proper_mate_multi_terminal_containment_filtered_candidates);
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn compact_fractionally_dominated_proper_mate_internal_containments(
    records: Vec<Record>,
    min_containers: usize,
    min_raw_support_percent: u64,
    min_fractional_support_percent: u64,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    if min_containers == 0 {
        return records;
    }
    let mut candidates = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            record
                .header
                .contains("component_spanning_proper_mate_selected=1")
                .then_some(index)
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|&left, &right| {
        records[left]
            .gene
            .cmp(&records[right].gene)
            .then_with(|| left.cmp(&right))
    });
    let mut keep = vec![true; records.len()];
    let mut start = 0;
    while start < candidates.len() {
        let gene = records[candidates[start]].gene.as_str();
        let end = candidates[start..].partition_point(|&index| records[index].gene == gene) + start;
        for &query_index in &candidates[start..end] {
            let query = &records[query_index];
            let query_raw = header_u64(&query.header, "proper_mate_support");
            let query_fractional = header_u64(&query.header, "proper_mate_fractional_support");
            if query_raw == 0 || query_fractional == 0 {
                continue;
            }
            let reverse_query = dna::revcomp(&query.seq);
            let mut container_candidates = Vec::<&str>::new();
            for &container_index in &candidates[start..end] {
                if query_index == container_index {
                    continue;
                }
                let container = &records[container_index];
                if !support_reaches_percent(
                    header_u64(&container.header, "proper_mate_support"),
                    query_raw,
                    min_raw_support_percent,
                ) || !support_reaches_percent(
                    header_u64(&container.header, "proper_mate_fractional_support"),
                    query_fractional,
                    min_fractional_support_percent,
                ) || !internally_contains(&container.seq, &query.seq, &reverse_query)
                {
                    continue;
                }
                let candidate = header_value(&container.header, "original_candidate")
                    .unwrap_or(container.name.as_str());
                if !container_candidates.contains(&candidate) {
                    container_candidates.push(candidate);
                }
                if container_candidates.len() == min_containers {
                    break;
                }
            }
            if container_candidates.len() == min_containers {
                keep[query_index] = false;
                stats.proper_mate_multi_internal_containment_filtered_candidates += 1;
            }
        }
        start = end;
    }
    stats.proper_mate_selected_candidates = stats
        .proper_mate_selected_candidates
        .saturating_sub(stats.proper_mate_multi_internal_containment_filtered_candidates);
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn compact_proper_mate_path_kmer_dominance(
    records: Vec<Record>,
    min_coverers: usize,
    min_raw_support_percent: u64,
    min_fractional_support_percent: u64,
    k: usize,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    if min_coverers == 0 {
        return records;
    }
    let mut candidates = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            record
                .header
                .contains("component_spanning_proper_mate_selected=1")
                .then_some(index)
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|&left, &right| {
        records[left]
            .gene
            .cmp(&records[right].gene)
            .then_with(|| {
                proper_mate_original_candidate(&records[left])
                    .cmp(proper_mate_original_candidate(&records[right]))
            })
            .then_with(|| left.cmp(&right))
    });
    let mut keep = vec![true; records.len()];
    let mut gene_start = 0;
    while gene_start < candidates.len() {
        let gene = records[candidates[gene_start]].gene.as_str();
        let gene_end = candidates[gene_start..]
            .partition_point(|&index| records[index].gene == gene)
            + gene_start;
        let mut units = Vec::<ProperMatePathKmerUnit>::new();
        let mut start = gene_start;
        while start < gene_end {
            let first = candidates[start];
            let original = proper_mate_original_candidate(&records[first]);
            let end = candidates[start..gene_end].partition_point(|&index| {
                proper_mate_original_candidate(&records[index]) == original
            }) + start;
            let unit_records = candidates[start..end].to_vec();
            let mut kmers = unit_records
                .iter()
                .flat_map(|&index| canonical_kmers_sorted(&records[index].seq, k))
                .collect::<Vec<_>>();
            kmers.sort_unstable();
            kmers.dedup();
            units.push(ProperMatePathKmerUnit {
                records: unit_records,
                raw: header_u64(&records[first].header, "proper_mate_support"),
                fractional: header_u64(&records[first].header, "proper_mate_fractional_support"),
                max_len: candidates[start..end]
                    .iter()
                    .map(|&index| records[index].seq.len())
                    .max()
                    .unwrap_or(0),
                kmers,
            });
            start = end;
        }
        let mut order = (0..units.len()).collect::<Vec<_>>();
        order.sort_by(|&left, &right| {
            units[right]
                .raw
                .cmp(&units[left].raw)
                .then_with(|| units[right].fractional.cmp(&units[left].fractional))
                .then_with(|| units[right].max_len.cmp(&units[left].max_len))
                .then_with(|| left.cmp(&right))
        });
        // Partition dominated units by their first retained root before budgeting backups.
        let mut retained = Vec::<usize>::new();
        for unit_index in order {
            let query = &units[unit_index];
            let eligible = retained
                .iter()
                .copied()
                .filter(|&retained_index| {
                    let coverer = &units[retained_index];
                    support_reaches_percent(coverer.raw, query.raw, min_raw_support_percent)
                        && support_reaches_percent(
                            coverer.fractional,
                            query.fractional,
                            min_fractional_support_percent,
                        )
                })
                .collect::<Vec<_>>();
            let dominated = !query.kmers.is_empty()
                && eligible.len() >= min_coverers
                && query.kmers.iter().all(|kmer| {
                    eligible
                        .iter()
                        .filter(|&&coverer| units[coverer].kmers.binary_search(kmer).is_ok())
                        .take(min_coverers)
                        .count()
                        == min_coverers
                });
            if dominated {
                for &record in &query.records {
                    keep[record] = false;
                }
                stats.proper_mate_path_kmer_dominance_filtered_candidates += query.records.len();
            } else {
                retained.push(unit_index);
            }
        }
        gene_start = gene_end;
    }
    stats.proper_mate_selected_candidates = stats
        .proper_mate_selected_candidates
        .saturating_sub(stats.proper_mate_path_kmer_dominance_filtered_candidates);
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn compact_fragment_equivalent_proper_mate_containments(
    records: Vec<Record>,
    equivalence_classes: &[ProperMateEquivalenceClass],
    min_coverers: usize,
    min_raw_support_percent: u64,
    min_fractional_support_percent: u64,
    max_coverer_added_bases: usize,
    max_residual_pair_support: u64,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    if min_coverers == 0 {
        return records;
    }
    let mut classes_by_candidate = HashMap::<usize, Vec<&ProperMateEquivalenceClass>>::new();
    for class in equivalence_classes {
        for &candidate in &class.candidates {
            classes_by_candidate
                .entry(candidate)
                .or_default()
                .push(class);
        }
    }
    let mut candidates = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            record
                .header
                .contains("component_spanning_proper_mate_selected=1")
                .then_some(index)
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|&left, &right| {
        records[left]
            .gene
            .cmp(&records[right].gene)
            .then_with(|| {
                proper_mate_original_candidate(&records[left])
                    .cmp(proper_mate_original_candidate(&records[right]))
            })
            .then_with(|| left.cmp(&right))
    });
    let mut keep = vec![true; records.len()];
    let mut gene_start = 0;
    while gene_start < candidates.len() {
        let gene = records[candidates[gene_start]].gene.as_str();
        let gene_end = candidates[gene_start..]
            .partition_point(|&index| records[index].gene == gene)
            + gene_start;
        let mut units = Vec::<ProperMateFragmentUnit>::new();
        let mut start = gene_start;
        while start < gene_end {
            let first = candidates[start];
            let original = proper_mate_original_candidate(&records[first]);
            let end = candidates[start..gene_end].partition_point(|&index| {
                proper_mate_original_candidate(&records[index]) == original
            }) + start;
            units.push(ProperMateFragmentUnit {
                records: candidates[start..end].to_vec(),
                candidate_index: header_usize(
                    &records[first].header,
                    "proper_mate_candidate_index=",
                ),
                raw: header_u64(&records[first].header, "proper_mate_support"),
                fractional: header_u64(&records[first].header, "proper_mate_fractional_support"),
                max_len: candidates[start..end]
                    .iter()
                    .map(|&index| records[index].seq.len())
                    .max()
                    .unwrap_or(0),
            });
            start = end;
        }
        let mut order = (0..units.len()).collect::<Vec<_>>();
        order.sort_by(|&left, &right| {
            units[right]
                .raw
                .cmp(&units[left].raw)
                .then_with(|| units[right].fractional.cmp(&units[left].fractional))
                .then_with(|| units[right].max_len.cmp(&units[left].max_len))
                .then_with(|| left.cmp(&right))
        });
        let mut retained = Vec::<usize>::new();
        let mut retained_candidate_indices = HashSet::<usize>::new();
        for unit_index in order {
            let query = &units[unit_index];
            let coverers = retained
                .iter()
                .copied()
                .filter(|&retained_index| {
                    let coverer = &units[retained_index];
                    support_reaches_percent(coverer.raw, query.raw, min_raw_support_percent)
                        && support_reaches_percent(
                            coverer.fractional,
                            query.fractional,
                            min_fractional_support_percent,
                        )
                        && coverer.max_len <= query.max_len.saturating_add(max_coverer_added_bases)
                        && fragment_unit_contains(&records, coverer, query)
                })
                .take(min_coverers)
                .count();
            let dominated = coverers == min_coverers;
            let residual_pair_support = query
                .candidate_index
                .and_then(|candidate| classes_by_candidate.get(&candidate))
                .map(|classes| {
                    classes
                        .iter()
                        .filter(|class| {
                            !class
                                .candidates
                                .iter()
                                .any(|candidate| retained_candidate_indices.contains(candidate))
                        })
                        .map(|class| class.count as u64)
                        .sum::<u64>()
                })
                .unwrap_or(0);
            if dominated && residual_pair_support <= max_residual_pair_support {
                for &record in &query.records {
                    keep[record] = false;
                }
                stats.proper_mate_fragment_equivalent_containment_filtered_candidates +=
                    query.records.len();
            } else {
                if dominated {
                    stats
                        .proper_mate_fragment_equivalent_containment_residual_protected_candidates +=
                        query.records.len();
                }
                retained.push(unit_index);
                if let Some(candidate) = query.candidate_index {
                    retained_candidate_indices.insert(candidate);
                }
            }
        }
        gene_start = gene_end;
    }
    stats.proper_mate_selected_candidates = stats
        .proper_mate_selected_candidates
        .saturating_sub(stats.proper_mate_fragment_equivalent_containment_filtered_candidates);
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn fragment_unit_contains(
    records: &[Record],
    container: &ProperMateFragmentUnit,
    query: &ProperMateFragmentUnit,
) -> bool {
    record_units_contain(records, &container.records, &query.records)
}

fn record_units_contain(
    records: &[Record],
    container_records: &[usize],
    query_records: &[usize],
) -> bool {
    query_records.iter().all(|&query_index| {
        let query_sequence = &records[query_index].seq;
        let reverse_query = dna::revcomp(query_sequence);
        container_records.iter().any(|&container_index| {
            let container_sequence = &records[container_index].seq;
            container_sequence.len() >= query_sequence.len()
                && (container_sequence
                    .windows(query_sequence.len())
                    .any(|window| window == query_sequence)
                    || container_sequence
                        .windows(reverse_query.len())
                        .any(|window| window == reverse_query))
        })
    })
}

fn compact_bounded_final_containments(
    records: Vec<Record>,
    min_coverers: usize,
    max_coverer_added_bases: usize,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    if min_coverers == 0 {
        return records;
    }
    let mut candidates = (0..records.len()).collect::<Vec<_>>();
    candidates.sort_by(|&left, &right| {
        let left_record = &records[left];
        let right_record = &records[right];
        let left_proper = left_record
            .header
            .contains("component_spanning_proper_mate_selected=1");
        let right_proper = right_record
            .header
            .contains("component_spanning_proper_mate_selected=1");
        let left_key = if left_proper {
            proper_mate_original_candidate(left_record)
        } else {
            left_record.name.as_str()
        };
        let right_key = if right_proper {
            proper_mate_original_candidate(right_record)
        } else {
            right_record.name.as_str()
        };
        left_record
            .gene
            .cmp(&right_record.gene)
            .then_with(|| left_proper.cmp(&right_proper))
            .then_with(|| left_key.cmp(right_key))
            .then_with(|| left.cmp(&right))
    });
    let mut keep = vec![true; records.len()];
    let mut gene_start = 0;
    while gene_start < candidates.len() {
        let gene = records[candidates[gene_start]].gene.as_str();
        let gene_end = candidates[gene_start..]
            .partition_point(|&index| records[index].gene == gene)
            + gene_start;
        let mut units = Vec::<FinalContainmentUnit>::new();
        let mut start = gene_start;
        while start < gene_end {
            let first = candidates[start];
            let first_record = &records[first];
            let proper = first_record
                .header
                .contains("component_spanning_proper_mate_selected=1");
            let key = if proper {
                proper_mate_original_candidate(first_record)
            } else {
                first_record.name.as_str()
            };
            let end = candidates[start..gene_end].partition_point(|&index| {
                let record = &records[index];
                let other_proper = record
                    .header
                    .contains("component_spanning_proper_mate_selected=1");
                let other_key = if other_proper {
                    proper_mate_original_candidate(record)
                } else {
                    record.name.as_str()
                };
                other_proper == proper && other_key == key
            }) + start;
            let unit_records = candidates[start..end].to_vec();
            units.push(FinalContainmentUnit {
                max_len: unit_records
                    .iter()
                    .map(|&index| records[index].seq.len())
                    .max()
                    .unwrap_or(0),
                proper_mate_support: header_u64(&records[first].header, "proper_mate_support"),
                records: unit_records,
            });
            start = end;
        }
        let mut order = (0..units.len()).collect::<Vec<_>>();
        order.sort_by(|&left, &right| {
            units[right]
                .max_len
                .cmp(&units[left].max_len)
                .then_with(|| {
                    units[right]
                        .proper_mate_support
                        .cmp(&units[left].proper_mate_support)
                })
                .then_with(|| left.cmp(&right))
        });
        let mut retained = Vec::<usize>::new();
        for unit_index in order {
            let query = &units[unit_index];
            let dominated = retained
                .iter()
                .copied()
                .filter(|&retained_index| {
                    let coverer = &units[retained_index];
                    coverer.max_len <= query.max_len.saturating_add(max_coverer_added_bases)
                        && record_units_contain(&records, &coverer.records, &query.records)
                })
                .take(min_coverers)
                .count()
                == min_coverers;
            if dominated {
                for &record in &query.records {
                    keep[record] = false;
                }
                stats.final_containment_filtered_records += query.records.len();
            } else {
                retained.push(unit_index);
            }
        }
        gene_start = gene_end;
    }
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn compact_final_path_kmer_containments(
    records: Vec<Record>,
    min_coverers: usize,
    very_low_confidence_fractional_per_raw_percent: u64,
    very_low_confidence_max_family_units: usize,
    low_confidence_fractional_per_raw_percent: u64,
    low_confidence_max_family_units: usize,
    high_confidence_max_length_delta: usize,
    backup_terminal_min_separation_bases: usize,
    k: usize,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    if min_coverers == 0 {
        return records;
    }
    let mut candidates = (0..records.len()).collect::<Vec<_>>();
    candidates.sort_by(|&left, &right| {
        let left_record = &records[left];
        let right_record = &records[right];
        let left_proper = left_record
            .header
            .contains("component_spanning_proper_mate_selected=1");
        let right_proper = right_record
            .header
            .contains("component_spanning_proper_mate_selected=1");
        let left_key = if left_proper {
            proper_mate_original_candidate(left_record)
        } else {
            left_record.name.as_str()
        };
        let right_key = if right_proper {
            proper_mate_original_candidate(right_record)
        } else {
            right_record.name.as_str()
        };
        left_record
            .gene
            .cmp(&right_record.gene)
            .then_with(|| left_proper.cmp(&right_proper))
            .then_with(|| left_key.cmp(right_key))
            .then_with(|| left.cmp(&right))
    });
    let mut keep = vec![true; records.len()];
    let mut gene_start = 0;
    while gene_start < candidates.len() {
        let gene = records[candidates[gene_start]].gene.as_str();
        let gene_end = candidates[gene_start..]
            .partition_point(|&index| records[index].gene == gene)
            + gene_start;
        let mut units = Vec::<FinalPathKmerUnit>::new();
        let mut start = gene_start;
        while start < gene_end {
            let first = candidates[start];
            let first_record = &records[first];
            let proper = first_record
                .header
                .contains("component_spanning_proper_mate_selected=1");
            let key = if proper {
                proper_mate_original_candidate(first_record)
            } else {
                first_record.name.as_str()
            };
            let end = candidates[start..gene_end].partition_point(|&index| {
                let record = &records[index];
                let other_proper = record
                    .header
                    .contains("component_spanning_proper_mate_selected=1");
                let other_key = if other_proper {
                    proper_mate_original_candidate(record)
                } else {
                    record.name.as_str()
                };
                other_proper == proper && other_key == key
            }) + start;
            let unit_records = candidates[start..end].to_vec();
            let mut kmers = unit_records
                .iter()
                .flat_map(|&record| canonical_kmers_sorted(&records[record].seq, k))
                .collect::<Vec<_>>();
            kmers.sort_unstable();
            kmers.dedup();
            units.push(FinalPathKmerUnit {
                max_len: unit_records
                    .iter()
                    .map(|&record| records[record].seq.len())
                    .max()
                    .unwrap_or(0),
                proper_mate_support: header_u64(&records[first].header, "proper_mate_support"),
                records: unit_records,
                kmers,
            });
            start = end;
        }
        let mut order = (0..units.len()).collect::<Vec<_>>();
        order.sort_by(|&left, &right| {
            units[right]
                .max_len
                .cmp(&units[left].max_len)
                .then_with(|| {
                    units[right]
                        .proper_mate_support
                        .cmp(&units[left].proper_mate_support)
                })
                .then_with(|| left.cmp(&right))
        });
        let mut retained = Vec::<usize>::new();
        let mut families = Vec::<Vec<usize>>::new();
        for unit_index in order {
            let query = &units[unit_index];
            let mut first_family = None;
            let mut coverers = 0;
            if !query.kmers.is_empty() {
                for (family_index, &retained_index) in retained.iter().enumerate() {
                    if query
                        .kmers
                        .iter()
                        .all(|kmer| units[retained_index].kmers.binary_search(kmer).is_ok())
                    {
                        first_family.get_or_insert(family_index);
                        coverers += 1;
                        if coverers == min_coverers {
                            break;
                        }
                    }
                }
            }
            if coverers == min_coverers {
                families[first_family.expect("dominated unit has a coverer")].push(unit_index);
            } else {
                retained.push(unit_index);
                families.push(vec![unit_index]);
            }
        }
        for family in families {
            let root = family[0];
            let confidence = final_path_kmer_unit_confidence(
                &units[root],
                &records,
                very_low_confidence_fractional_per_raw_percent,
                low_confidence_fractional_per_raw_percent,
            );
            if family.len() > 1 {
                match confidence {
                    FinalPathKmerConfidence::VeryLow => {
                        stats.final_path_kmer_containment_very_low_confidence_families += 1;
                    }
                    FinalPathKmerConfidence::Low => {
                        stats.final_path_kmer_containment_low_confidence_families += 1;
                    }
                    FinalPathKmerConfidence::High => {}
                }
            }
            let mut retained_backup = false;
            let mut backup_terminal_signatures = Vec::<Vec<(usize, usize)>>::new();
            for (family_position, unit_index) in family.into_iter().enumerate() {
                let retain_backup = match confidence {
                    FinalPathKmerConfidence::VeryLow => {
                        family_position < very_low_confidence_max_family_units
                    }
                    FinalPathKmerConfidence::Low => {
                        family_position < low_confidence_max_family_units
                    }
                    FinalPathKmerConfidence::High => {
                        high_confidence_max_length_delta > 0
                            && units[root]
                                .max_len
                                .saturating_sub(units[unit_index].max_len)
                                <= high_confidence_max_length_delta
                    }
                };
                if family_position == 0 {
                    continue;
                }
                if retain_backup {
                    let terminal_signature = if backup_terminal_min_separation_bases > 0 {
                        final_path_kmer_unit_terminal_signature(
                            &units[root],
                            &units[unit_index],
                            &records,
                        )
                    } else {
                        None
                    };
                    let terminal_distinct = backup_terminal_min_separation_bases == 0
                        || !retained_backup
                        || terminal_signature.as_ref().is_none_or(|signature| {
                            backup_terminal_signatures.is_empty()
                                || backup_terminal_signatures.iter().all(|prior| {
                                    final_path_kmer_terminal_signatures_separated(
                                        signature,
                                        prior,
                                        backup_terminal_min_separation_bases,
                                    )
                                })
                        });
                    if terminal_distinct {
                        retained_backup = true;
                        if let Some(signature) = terminal_signature {
                            backup_terminal_signatures.push(signature);
                        }
                        stats.final_path_kmer_containment_backup_records +=
                            units[unit_index].records.len();
                        continue;
                    }
                    stats.final_path_kmer_containment_terminal_signature_filtered_records +=
                        units[unit_index].records.len();
                }
                for &record in &units[unit_index].records {
                    keep[record] = false;
                }
                stats.final_path_kmer_containment_filtered_records +=
                    units[unit_index].records.len();
            }
        }
        gene_start = gene_end;
    }
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn final_path_kmer_unit_terminal_signature(
    root: &FinalPathKmerUnit,
    query: &FinalPathKmerUnit,
    records: &[Record],
) -> Option<Vec<(usize, usize)>> {
    let mut signature = Vec::<(usize, usize)>::with_capacity(query.records.len());
    for &query_index in &query.records {
        let query_sequence = &records[query_index].seq;
        let reverse_query = dna::revcomp(query_sequence);
        let mut best = None::<(usize, usize)>;
        for &root_index in &root.records {
            let root_sequence = &records[root_index].seq;
            if root_sequence.len() < query_sequence.len() {
                continue;
            }
            for candidate in [query_sequence.as_slice(), reverse_query.as_slice()] {
                if let Some(left_trim) = root_sequence
                    .windows(candidate.len())
                    .position(|window| window == candidate)
                {
                    let terminal = (left_trim, root_sequence.len() - left_trim - candidate.len());
                    if best.is_none_or(|prior| terminal < prior) {
                        best = Some(terminal);
                    }
                }
            }
        }
        signature.push(best?);
    }
    signature.sort_unstable();
    Some(signature)
}

fn final_path_kmer_terminal_signatures_separated(
    left: &[(usize, usize)],
    right: &[(usize, usize)],
    min_separation_bases: usize,
) -> bool {
    left.len() != right.len()
        || left.iter().zip(right).any(
            |(&(left_prefix, left_suffix), &(right_prefix, right_suffix))| {
                left_prefix.abs_diff(right_prefix) >= min_separation_bases
                    || left_suffix.abs_diff(right_suffix) >= min_separation_bases
            },
        )
}

fn final_fragment_source_path_foreign_gene_count(source_path: &str, gene: &str) -> usize {
    source_path
        .split(',')
        .filter(|member| {
            let name = member.trim_end_matches(['+', '-']);
            parse_gene_isoform(name).0 != gene
        })
        .count()
}

#[derive(Debug)]
struct FinalFragmentPatternUnit {
    records: Vec<usize>,
    proper: bool,
    materialized: bool,
    source_path: Option<String>,
    foreign_source_members: usize,
    max_len: usize,
    support: ProperMateSupport,
    kmers: Vec<u64>,
    classes: Vec<usize>,
}

#[derive(Debug)]
struct FinalFragmentLikelihoodClass {
    units: Vec<usize>,
    count: u32,
}

struct FinalFragmentPatternCompaction {
    selected: Vec<Record>,
    reference: Option<Vec<Record>>,
}

const FINAL_FRAGMENT_LIKELIHOOD_MAX_EXACT_PROPER_UNITS: usize = 16;
const FINAL_FRAGMENT_LIKELIHOOD_EM_ITERATIONS: usize = 200;
const FINAL_FRAGMENT_LIKELIHOOD_EM_TOLERANCE: f64 = 1e-12;

fn compact_post_fragment_records(
    records: Vec<Record>,
    args: &StitchArgs,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    let records = compact_cross_gene_singleton_containments(
        records,
        args.component_spanning_final_cross_gene_singleton_containment_min_coverers,
        args.component_spanning_final_path_kmer_containment_very_low_confidence_fractional_per_raw_percent,
        args.component_spanning_final_path_kmer_containment_low_confidence_fractional_per_raw_percent,
        args.k,
        stats,
    );
    compact_final_source_paths(
        records,
        args.component_spanning_final_source_path_representative_mode,
        args.component_spanning_final_source_path_min_novel_kmers,
        args.component_spanning_final_source_path_length_cluster_separation_bases,
        args.k,
        stats,
    )
}

fn rescue_final_continuous_cover_reference_records(
    mut selected: Vec<Record>,
    reference: Vec<Record>,
    max_added_bases: usize,
    unconditional_max_added_bases: usize,
    min_incompatible_support_percent: u64,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    stats.final_fragment_pattern_continuous_cover_reference_records = reference.len();
    let selected_cover_metadata = selected
        .iter()
        .map(|coverer| {
            let source_path = final_continuous_cover_source_path(coverer);
            let foreign_source = source_path.as_deref().is_some_and(|path| {
                final_continuous_cover_source_path_has_foreign_gene(path, &coverer.gene)
            });
            (
                source_path,
                header_u64(&coverer.header, "proper_mate_support"),
                foreign_source,
            )
        })
        .collect::<Vec<_>>();
    let mut selected_by_gene = HashMap::<&str, Vec<usize>>::new();
    for (index, coverer) in selected.iter().enumerate() {
        selected_by_gene
            .entry(coverer.gene.as_str())
            .or_default()
            .push(index);
    }
    let mut rescued = Vec::new();
    for query in &reference {
        let reverse_query = dna::revcomp(&query.seq);
        let query_source_path = final_continuous_cover_source_path(query);
        let query_support = header_u64(&query.header, "proper_mate_support");
        let strongly_phased = final_continuous_cover_is_strongly_phased(query);
        let mut foreign_source_protected = false;
        let mut phased_protected = false;
        let mut support_protected = false;
        let covered = selected_by_gene
            .get(query.gene.as_str())
            .is_some_and(|indices| {
                indices.iter().any(|&index| {
                    let coverer = &selected[index];
                    let (coverer_source_path, coverer_support, coverer_has_foreign_source) =
                        &selected_cover_metadata[index];
                    if coverer.seq.len() < query.seq.len()
                        || coverer.seq.len() - query.seq.len() > max_added_bases
                        || (!contains(&coverer.seq, &query.seq)
                            && !contains(&coverer.seq, &reverse_query))
                    {
                        return false;
                    }
                    let added_bases = coverer.seq.len() - query.seq.len();
                    if added_bases <= unconditional_max_added_bases {
                        return true;
                    }
                    if *coverer_has_foreign_source {
                        foreign_source_protected = true;
                        return false;
                    }
                    if strongly_phased {
                        phased_protected = true;
                        return false;
                    }
                    let source_paths_compatible = query_source_path
                        .as_deref()
                        .zip(coverer_source_path.as_deref())
                        .is_some_and(|(query_path, coverer_path)| {
                            final_continuous_cover_source_path_is_subsequence(
                                query_path,
                                coverer_path,
                            )
                        });
                    if min_incompatible_support_percent > 0
                        && query_support > 0
                        && !source_paths_compatible
                        && (query_support as u128) * 100
                            >= (*coverer_support as u128)
                                * (min_incompatible_support_percent as u128)
                    {
                        support_protected = true;
                        return false;
                    }
                    true
                })
            });
        if !covered {
            stats.final_fragment_pattern_continuous_cover_foreign_source_protected_records +=
                usize::from(foreign_source_protected);
            stats.final_fragment_pattern_continuous_cover_phased_protected_records +=
                usize::from(phased_protected);
            stats.final_fragment_pattern_continuous_cover_support_protected_records +=
                usize::from(support_protected);
            rescued.push(query.clone());
        }
    }
    stats.final_fragment_pattern_continuous_cover_rescued_records = rescued.len();
    let selected_in_reference = selected
        .iter()
        .map(|candidate| {
            let reverse_candidate = dna::revcomp(&candidate.seq);
            reference.iter().any(|record| {
                record.gene == candidate.gene
                    && (record.seq == candidate.seq || record.seq == reverse_candidate)
            })
        })
        .collect::<Vec<_>>();
    let mut retained_reference_containers = selected
        .iter()
        .zip(&selected_in_reference)
        .filter(|(_, retained)| **retained)
        .map(|(record, _)| (record.gene.clone(), record.seq.clone()))
        .collect::<Vec<_>>();
    retained_reference_containers.extend(
        rescued
            .iter()
            .map(|record| (record.gene.clone(), record.seq.clone())),
    );
    let selected_before = selected.len();
    let mut candidate_index = 0;
    selected.retain(|candidate| {
        let retained_by_reference = selected_in_reference[candidate_index];
        candidate_index += 1;
        retained_by_reference
            || !retained_reference_containers
                .iter()
                .any(|(container_gene, container_seq)| {
                    if container_gene != &candidate.gene
                        || container_seq.len() < candidate.seq.len()
                    {
                        return false;
                    }
                    let reverse_candidate = dna::revcomp(&candidate.seq);
                    contains(container_seq, &candidate.seq)
                        || contains(container_seq, &reverse_candidate)
                })
    });
    stats.final_fragment_pattern_continuous_cover_dominated_selected_records =
        selected_before - selected.len();
    selected.extend(rescued);
    selected
}

#[derive(Debug)]
struct FinalEvidenceBudgetUnit {
    records: Vec<usize>,
    kmers: Vec<u64>,
    proper: bool,
    raw_support: u64,
    fractional_support: u64,
    unique_support: u64,
    phase_support: u64,
    max_len: usize,
    protected: bool,
}

#[derive(Debug, Eq, PartialEq)]
struct FinalEvidenceBudgetUtilityCandidate {
    unit: usize,
    gene: usize,
    generation: usize,
    value: u128,
    record_cost: usize,
    novel: usize,
    raw_support: u64,
    fractional_support: u64,
    unique_support: u64,
    phase_support: u64,
    max_len: usize,
    name: String,
}

impl Ord for FinalEvidenceBudgetUtilityCandidate {
    fn cmp(&self, other: &Self) -> Ordering {
        self.value
            .saturating_mul(other.record_cost as u128)
            .cmp(&other.value.saturating_mul(self.record_cost as u128))
            .then_with(|| self.novel.cmp(&other.novel))
            .then_with(|| self.raw_support.cmp(&other.raw_support))
            .then_with(|| self.fractional_support.cmp(&other.fractional_support))
            .then_with(|| self.unique_support.cmp(&other.unique_support))
            .then_with(|| self.phase_support.cmp(&other.phase_support))
            .then_with(|| self.max_len.cmp(&other.max_len))
            .then_with(|| self.name.cmp(&other.name))
    }
}

impl PartialOrd for FinalEvidenceBudgetUtilityCandidate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

fn compact_final_evidence_budget(
    records: Vec<Record>,
    enabled: bool,
    k: usize,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    if !enabled || records.is_empty() {
        return records;
    }
    let mut records_per_gene = BTreeMap::<&str, usize>::new();
    for record in &records {
        *records_per_gene.entry(record.gene.as_str()).or_default() += 1;
    }
    stats.final_evidence_budget_gene_count = records_per_gene.len();
    if records_per_gene.len() < FINAL_EVIDENCE_BUDGET_MIN_GENES
        || records.len()
            > records_per_gene
                .len()
                .saturating_mul(FINAL_EVIDENCE_BUDGET_MAX_RECORDS_PER_GENE)
    {
        return records;
    }

    let mut order = (0..records.len()).collect::<Vec<_>>();
    order.sort_by(|&left, &right| {
        let left_record = &records[left];
        let right_record = &records[right];
        let left_proper = left_record
            .header
            .contains("component_spanning_proper_mate_selected=1");
        let right_proper = right_record
            .header
            .contains("component_spanning_proper_mate_selected=1");
        let left_key = if left_proper {
            proper_mate_original_candidate(left_record)
        } else {
            left_record.name.as_str()
        };
        let right_key = if right_proper {
            proper_mate_original_candidate(right_record)
        } else {
            right_record.name.as_str()
        };
        left_record
            .gene
            .cmp(&right_record.gene)
            .then_with(|| left_proper.cmp(&right_proper))
            .then_with(|| left_key.cmp(right_key))
            .then_with(|| left.cmp(&right))
    });

    let mut units = Vec::<FinalEvidenceBudgetUnit>::new();
    let mut start = 0;
    while start < order.len() {
        let first = order[start];
        let first_record = &records[first];
        let proper = first_record
            .header
            .contains("component_spanning_proper_mate_selected=1");
        let key = if proper {
            proper_mate_original_candidate(first_record)
        } else {
            first_record.name.as_str()
        };
        let end = order[start..].partition_point(|&index| {
            let record = &records[index];
            let other_proper = record
                .header
                .contains("component_spanning_proper_mate_selected=1");
            let other_key = if other_proper {
                proper_mate_original_candidate(record)
            } else {
                record.name.as_str()
            };
            record.gene == first_record.gene && other_proper == proper && other_key == key
        }) + start;
        let unit_records = order[start..end].to_vec();
        let raw_support = unit_records
            .iter()
            .map(|&index| header_u64(&records[index].header, "proper_mate_support"))
            .max()
            .unwrap_or(0);
        let fractional_support = unit_records
            .iter()
            .map(|&index| header_u64(&records[index].header, "proper_mate_fractional_support"))
            .max()
            .unwrap_or(0);
        let unique_support = unit_records
            .iter()
            .map(|&index| header_u64(&records[index].header, "proper_mate_unique_support"))
            .max()
            .unwrap_or(0);
        let phase_support = unit_records
            .iter()
            .map(|&index| {
                header_u64(&records[index].header, "path_min_pair_support").max(header_u64(
                    &records[index].header,
                    "path_min_thread_support",
                ))
            })
            .max()
            .unwrap_or(0);
        let max_len = unit_records
            .iter()
            .map(|&index| records[index].seq.len())
            .max()
            .unwrap_or(0);
        let mut kmers = unit_records
            .iter()
            .flat_map(|&index| canonical_kmers_sorted(&records[index].seq, k))
            .collect::<Vec<_>>();
        kmers.sort_unstable();
        kmers.dedup();
        let source_less_proper = proper
            && unit_records.iter().any(|&index| {
                header_value(&records[index].header, "proper_mate_source_path")
                    .is_none_or(str::is_empty)
            });
        let protected_special = unit_records.iter().any(|&index| {
            records[index]
                .header
                .contains("component_spanning_long_terminal_variant=1")
                || records[index]
                    .header
                    .contains("component_spanning_dominant_terminal_extension=1")
        });
        let protected_materialized = unit_records.iter().any(|&index| {
            is_materialized_path(&records[index])
                && header_u64(&records[index].header, "path_record_count") >= 4
                && header_u64(&records[index].header, "path_min_pair_support").max(header_u64(
                    &records[index].header,
                    "path_min_thread_support",
                )) > 0
        });
        units.push(FinalEvidenceBudgetUnit {
            records: unit_records,
            kmers,
            proper,
            raw_support,
            fractional_support,
            unique_support,
            phase_support,
            max_len,
            protected: source_less_proper || protected_special || protected_materialized,
        });
        start = end;
    }

    let mut top_support_by_gene = BTreeMap::<&str, u64>::new();
    for unit in &units {
        if unit.proper && unit.raw_support > 0 {
            let gene = records[unit.records[0]].gene.as_str();
            let support = top_support_by_gene.entry(gene).or_default();
            *support = (*support).max(unit.raw_support);
        }
    }
    let mut top_supports = top_support_by_gene.values().copied().collect::<Vec<_>>();
    if top_supports.is_empty() {
        return records;
    }
    top_supports.sort_unstable();
    let median_top_support_twice = if top_supports.len() % 2 == 0 {
        top_supports[top_supports.len() / 2 - 1]
            .saturating_add(top_supports[top_supports.len() / 2])
    } else {
        top_supports[top_supports.len() / 2].saturating_mul(2)
    };
    let threshold_numerator = (median_top_support_twice as u128)
        .saturating_mul(FINAL_EVIDENCE_BUDGET_SUPPORT_FACTOR_PERCENT as u128);
    let support_threshold = threshold_numerator
        .saturating_add(199)
        .checked_div(200)
        .unwrap_or(0)
        .min(u64::MAX as u128) as u64;
    stats.final_evidence_budget_median_top_support_twice = median_top_support_twice;
    stats.final_evidence_budget_support_threshold = support_threshold;

    let mut selected = units
        .iter()
        .map(|unit| {
            unit.protected
                || (unit.raw_support > 0
                    && (unit.raw_support as u128).saturating_mul(200) >= threshold_numerator)
        })
        .collect::<Vec<_>>();
    stats.final_evidence_budget_protected_units =
        units.iter().filter(|unit| unit.protected).count();
    let mut gene_ranges = Vec::<(usize, usize)>::new();
    let mut gene_start = 0;
    while gene_start < units.len() {
        let gene = records[units[gene_start].records[0]].gene.as_str();
        let gene_end = units[gene_start..]
            .partition_point(|unit| records[unit.records[0]].gene == gene)
            + gene_start;
        let primary = (gene_start..gene_end)
            .max_by(|&left, &right| final_evidence_budget_unit_order(left, right, &units, &records))
            .expect("final evidence budget gene has a unit");
        selected[primary] = true;
        gene_ranges.push((gene_start, gene_end));
        gene_start = gene_end;
    }
    stats.final_evidence_budget_applied = true;

    let target_records = records_per_gene
        .len()
        .saturating_mul(FINAL_EVIDENCE_BUDGET_TARGET_RECORDS_PER_GENE_PERCENT)
        .saturating_add(99)
        / 100;
    stats.final_evidence_budget_target_records = target_records;
    let support_selected_records = units
        .iter()
        .zip(&selected)
        .filter_map(|(unit, &keep)| keep.then_some(unit.records.len()))
        .sum::<usize>();
    if support_selected_records > target_records {
        let mut utility_selected = vec![false; units.len()];
        let mut unit_gene = vec![0_usize; units.len()];
        let mut covered_kmers = vec![HashSet::<u64>::new(); gene_ranges.len()];
        for (gene_index, &(start, end)) in gene_ranges.iter().enumerate() {
            for value in &mut unit_gene[start..end] {
                *value = gene_index;
            }
            let primary = (start..end)
                .filter(|&unit| selected[unit])
                .max_by(|&left, &right| {
                    final_evidence_budget_unit_order(left, right, &units, &records)
                })
                .expect("support budget retains one primary unit per gene");
            utility_selected[primary] = true;
            for unit in start..end {
                if selected[unit] && units[unit].protected {
                    utility_selected[unit] = true;
                }
            }
        }
        stats.final_evidence_budget_utility_primary_units = gene_ranges.len();
        stats.final_evidence_budget_utility_pool_units = units.len();
        let mut retained_records = 0_usize;
        for (unit_index, unit) in units.iter().enumerate() {
            if utility_selected[unit_index] {
                retained_records = retained_records.saturating_add(unit.records.len());
                covered_kmers[unit_gene[unit_index]].extend(unit.kmers.iter().copied());
            }
        }
        let mut gene_generation = vec![0_usize; gene_ranges.len()];
        let mut candidates = BinaryHeap::new();
        for unit in 0..units.len() {
            if !utility_selected[unit] {
                candidates.push(final_evidence_budget_utility_candidate(
                    unit,
                    unit_gene[unit],
                    gene_generation[unit_gene[unit]],
                    &covered_kmers,
                    &units,
                    &records,
                ));
            }
        }
        while let Some(candidate) = candidates.pop() {
            let unit = candidate.unit;
            let gene = candidate.gene;
            if candidate.generation != gene_generation[gene] || utility_selected[unit] {
                continue;
            }
            if retained_records.saturating_add(units[unit].records.len()) > target_records {
                continue;
            }
            utility_selected[unit] = true;
            retained_records = retained_records.saturating_add(units[unit].records.len());
            covered_kmers[gene].extend(units[unit].kmers.iter().copied());
            gene_generation[gene] = gene_generation[gene].saturating_add(1);
            let (start, end) = gene_ranges[gene];
            for next in start..end {
                if !utility_selected[next] {
                    candidates.push(final_evidence_budget_utility_candidate(
                        next,
                        gene,
                        gene_generation[gene],
                        &covered_kmers,
                        &units,
                        &records,
                    ));
                }
            }
        }
        stats.final_evidence_budget_utility_cap_applied = true;
        stats.final_evidence_budget_utility_below_support_retained_units = utility_selected
            .iter()
            .zip(&selected)
            .filter(|&(&keep, &support_selected)| keep && !support_selected)
            .count();
        stats.final_evidence_budget_utility_retained_units =
            utility_selected.iter().filter(|&&keep| keep).count();
        stats.final_evidence_budget_utility_filtered_records =
            support_selected_records.saturating_sub(retained_records);
        selected = utility_selected;
    }
    stats.final_evidence_budget_retained_units = selected.iter().filter(|&&keep| keep).count();
    let mut keep = vec![false; records.len()];
    for (unit, selected) in units.iter().zip(selected) {
        if selected {
            for &record in &unit.records {
                keep[record] = true;
            }
        }
    }
    stats.final_evidence_budget_filtered_records = keep.iter().filter(|&&keep| !keep).count();
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn final_evidence_budget_utility_candidate(
    unit: usize,
    gene: usize,
    generation: usize,
    covered_kmers: &[HashSet<u64>],
    units: &[FinalEvidenceBudgetUnit],
    records: &[Record],
) -> FinalEvidenceBudgetUtilityCandidate {
    let data = &units[unit];
    let novel = data
        .kmers
        .iter()
        .filter(|kmer| !covered_kmers[gene].contains(kmer))
        .count();
    FinalEvidenceBudgetUtilityCandidate {
        unit,
        gene,
        generation,
        value: (novel as u128).saturating_add(data.raw_support as u128),
        record_cost: data.records.len(),
        novel,
        raw_support: data.raw_support,
        fractional_support: data.fractional_support,
        unique_support: data.unique_support,
        phase_support: data.phase_support,
        max_len: data.max_len,
        name: records[data.records[0]].name.clone(),
    }
}

fn final_evidence_budget_unit_order(
    left: usize,
    right: usize,
    units: &[FinalEvidenceBudgetUnit],
    records: &[Record],
) -> Ordering {
    units[left]
        .raw_support
        .cmp(&units[right].raw_support)
        .then_with(|| {
            units[left]
                .fractional_support
                .cmp(&units[right].fractional_support)
        })
        .then_with(|| units[left].unique_support.cmp(&units[right].unique_support))
        .then_with(|| units[left].phase_support.cmp(&units[right].phase_support))
        .then_with(|| units[left].max_len.cmp(&units[right].max_len))
        .then_with(|| {
            records[units[left].records[0]]
                .name
                .cmp(&records[units[right].records[0]].name)
        })
}

#[derive(Debug, Eq, PartialEq)]
struct FinalContinuousCoverSourceMember {
    name: String,
    reverse: bool,
}

fn final_continuous_cover_source_path(
    record: &Record,
) -> Option<Vec<FinalContinuousCoverSourceMember>> {
    if let Some(path) = header_value(&record.header, "proper_mate_source_path") {
        let members = path
            .split(',')
            .map(|member| {
                member
                    .strip_suffix('+')
                    .map(|name| FinalContinuousCoverSourceMember {
                        name: name.to_string(),
                        reverse: false,
                    })
                    .or_else(|| {
                        member
                            .strip_suffix('-')
                            .map(|name| FinalContinuousCoverSourceMember {
                                name: name.to_string(),
                                reverse: true,
                            })
                    })
            })
            .collect::<Option<Vec<_>>>()?;
        return (!members.is_empty()).then_some(members);
    }
    let names = header_value(&record.header, "path_records")?
        .split(',')
        .collect::<Vec<_>>();
    let orientations = header_value(&record.header, "path_orientations")?
        .split(',')
        .collect::<Vec<_>>();
    if names.is_empty() || names.len() != orientations.len() {
        return None;
    }
    names
        .into_iter()
        .zip(orientations)
        .map(|(name, orientation)| {
            matches!(orientation, "+" | "-").then(|| FinalContinuousCoverSourceMember {
                name: name.to_string(),
                reverse: orientation == "-",
            })
        })
        .collect()
}

fn final_continuous_cover_source_path_has_foreign_gene(
    path: &[FinalContinuousCoverSourceMember],
    gene: &str,
) -> bool {
    path.iter()
        .any(|member| parse_gene_isoform(&member.name).0 != gene)
}

fn final_continuous_cover_source_path_is_subsequence(
    query: &[FinalContinuousCoverSourceMember],
    coverer: &[FinalContinuousCoverSourceMember],
) -> bool {
    fn ordered_subsequence(
        query: &[FinalContinuousCoverSourceMember],
        coverer: &[FinalContinuousCoverSourceMember],
        reverse_coverer: bool,
    ) -> bool {
        let mut query_index = 0;
        for offset in 0..coverer.len() {
            let coverer_index = if reverse_coverer {
                coverer.len() - offset - 1
            } else {
                offset
            };
            let coverer_member = &coverer[coverer_index];
            if query[query_index].name == coverer_member.name
                && query[query_index].reverse
                    == if reverse_coverer {
                        !coverer_member.reverse
                    } else {
                        coverer_member.reverse
                    }
            {
                query_index += 1;
                if query_index == query.len() {
                    return true;
                }
            }
        }
        false
    }

    !query.is_empty()
        && query.len() <= coverer.len()
        && (ordered_subsequence(query, coverer, false) || ordered_subsequence(query, coverer, true))
}

fn final_continuous_cover_is_strongly_phased(record: &Record) -> bool {
    header_usize(&record.header, "path_record_count=").unwrap_or(0) >= 4
        && header_u64(&record.header, "path_min_pair_support") > 0
}

fn compact_final_fragment_patterns(
    records: Vec<Record>,
    args: &StitchArgs,
    stats: &mut ComponentSpanningStats,
) -> Result<FinalFragmentPatternCompaction> {
    if args.component_spanning_final_fragment_pattern_min_residual_pair_support == 0
        || args.right.is_none()
        || !records.iter().any(|record| {
            record
                .header
                .contains("component_spanning_proper_mate_selected=1")
        })
    {
        return Ok(FinalFragmentPatternCompaction {
            selected: records,
            reference: None,
        });
    }
    let candidates = records
        .iter()
        .map(|record| ComponentSpanningPath {
            component: record.component.clone(),
            seq: record.seq.clone(),
            members: Vec::new(),
        })
        .collect::<Vec<_>>();
    let candidate_genes = records
        .iter()
        .map(|record| Some(record.gene.clone()))
        .collect::<Vec<_>>();
    let (support, classes, markers, multiplicity) =
        score_component_spanning_proper_mates(args, &candidates, &candidate_genes, true)?;
    stats.final_fragment_pattern_index_markers = markers;
    stats.final_fragment_pattern_mapped_pairs = multiplicity.mapped_pairs;
    stats.final_fragment_pattern_equivalence_classes = classes.len();
    let reference = (args.component_spanning_final_fragment_pattern_selection_mode
        == FinalFragmentPatternSelectionMode::Likelihood
        && args.component_spanning_final_fragment_pattern_continuous_cover_max_added_bases > 0
        && args
            .component_spanning_final_fragment_pattern_continuous_cover_reference_penalty_milli
            > 0
        && args.component_spanning_final_fragment_pattern_likelihood_penalty_milli
            > args
                .component_spanning_final_fragment_pattern_continuous_cover_reference_penalty_milli)
        .then(|| {
            let mut reference_stats = ComponentSpanningStats::default();
            compact_final_fragment_pattern_units(
                records.clone(),
                &support,
                &classes,
                args.component_spanning_final_fragment_pattern_min_residual_pair_support,
                args.component_spanning_final_fragment_pattern_selection_mode,
                args.component_spanning_final_fragment_pattern_continuous_cover_reference_penalty_milli,
                args.component_spanning_final_fragment_pattern_likelihood_min_single_cover_milli,
                args.component_spanning_final_fragment_pattern_select_materialized_paths,
                args.component_spanning_final_fragment_pattern_protection_mode,
                args.component_spanning_final_fragment_pattern_adaptive_source_path_min_families,
                args.component_spanning_final_fragment_pattern_adaptive_source_path_min_rescue_members,
                args.component_spanning_final_fragment_pattern_adaptive_source_path_max_protected_foreign_members,
                args.component_spanning_final_fragment_pattern_adaptive_source_path_max_rescue_length_delta_bases,
                args.component_spanning_proper_mate_min_span
                    .saturating_add(args.component_spanning_proper_mate_max_span)
                    / 2,
                args.component_spanning_final_fragment_pattern_protected_longest_proper_units,
                args.component_spanning_final_fragment_pattern_protected_length_slack_bases,
                args.component_spanning_final_fragment_pattern_protected_length_cluster_separation_bases,
                args.k,
                &mut reference_stats,
            )
        });
    let selected = compact_final_fragment_pattern_units(
        records,
        &support,
        &classes,
        args.component_spanning_final_fragment_pattern_min_residual_pair_support,
        args.component_spanning_final_fragment_pattern_selection_mode,
        args.component_spanning_final_fragment_pattern_likelihood_penalty_milli,
        args.component_spanning_final_fragment_pattern_likelihood_min_single_cover_milli,
        args.component_spanning_final_fragment_pattern_select_materialized_paths,
        args.component_spanning_final_fragment_pattern_protection_mode,
        args.component_spanning_final_fragment_pattern_adaptive_source_path_min_families,
        args.component_spanning_final_fragment_pattern_adaptive_source_path_min_rescue_members,
        args.component_spanning_final_fragment_pattern_adaptive_source_path_max_protected_foreign_members,
        args.component_spanning_final_fragment_pattern_adaptive_source_path_max_rescue_length_delta_bases,
        args.component_spanning_proper_mate_min_span
            .saturating_add(args.component_spanning_proper_mate_max_span)
            / 2,
        args.component_spanning_final_fragment_pattern_protected_longest_proper_units,
        args.component_spanning_final_fragment_pattern_protected_length_slack_bases,
        args.component_spanning_final_fragment_pattern_protected_length_cluster_separation_bases,
        args.k,
        stats,
    );
    Ok(FinalFragmentPatternCompaction {
        selected,
        reference,
    })
}

fn compact_final_fragment_pattern_units(
    records: Vec<Record>,
    support: &[ProperMateSupport],
    classes: &[ProperMateEquivalenceClass],
    min_residual_pair_support: u64,
    selection_mode: FinalFragmentPatternSelectionMode,
    likelihood_penalty_milli: u64,
    likelihood_min_single_cover_milli: u64,
    select_materialized_paths: bool,
    protection_mode: FinalFragmentPatternProtectionMode,
    adaptive_source_path_min_families: usize,
    adaptive_source_path_min_rescue_members: usize,
    adaptive_source_path_max_protected_foreign_members: usize,
    adaptive_source_path_max_rescue_length_delta_bases: usize,
    effective_fragment_span: usize,
    protected_longest_proper_units: usize,
    protected_length_slack_bases: usize,
    protected_length_cluster_separation_bases: usize,
    k: usize,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    let mut classes_by_record = vec![Vec::<usize>::new(); records.len()];
    for (class_index, class) in classes.iter().enumerate() {
        for &record in &class.candidates {
            if let Some(record_classes) = classes_by_record.get_mut(record) {
                record_classes.push(class_index);
            }
        }
    }

    let mut candidates = (0..records.len()).collect::<Vec<_>>();
    candidates.sort_by(|&left, &right| {
        let left_record = &records[left];
        let right_record = &records[right];
        let left_proper = left_record
            .header
            .contains("component_spanning_proper_mate_selected=1");
        let right_proper = right_record
            .header
            .contains("component_spanning_proper_mate_selected=1");
        let left_key = if left_proper {
            proper_mate_original_candidate(left_record)
        } else {
            left_record.name.as_str()
        };
        let right_key = if right_proper {
            proper_mate_original_candidate(right_record)
        } else {
            right_record.name.as_str()
        };
        left_record
            .gene
            .cmp(&right_record.gene)
            .then_with(|| left_proper.cmp(&right_proper))
            .then_with(|| left_key.cmp(right_key))
            .then_with(|| left.cmp(&right))
    });

    let mut units = Vec::<FinalFragmentPatternUnit>::new();
    let mut start = 0;
    while start < candidates.len() {
        let first = candidates[start];
        let first_record = &records[first];
        let proper = first_record
            .header
            .contains("component_spanning_proper_mate_selected=1");
        let materialized = !proper && is_materialized_path(first_record);
        let key = if proper {
            proper_mate_original_candidate(first_record)
        } else {
            first_record.name.as_str()
        };
        let end = candidates[start..].partition_point(|&index| {
            let record = &records[index];
            let other_proper = record
                .header
                .contains("component_spanning_proper_mate_selected=1");
            let other_key = if other_proper {
                proper_mate_original_candidate(record)
            } else {
                record.name.as_str()
            };
            record.gene == first_record.gene && other_proper == proper && other_key == key
        }) + start;
        let unit_records = candidates[start..end].to_vec();
        let mut kmers = unit_records
            .iter()
            .flat_map(|&record| canonical_kmers_sorted(&records[record].seq, k))
            .collect::<Vec<_>>();
        kmers.sort_unstable();
        kmers.dedup();
        let mut unit_classes = unit_records
            .iter()
            .flat_map(|&record| classes_by_record[record].iter().copied())
            .collect::<Vec<_>>();
        unit_classes.sort_unstable();
        unit_classes.dedup();
        let unit_support = unit_records
            .iter()
            .filter_map(|&record| support.get(record).copied())
            .max_by_key(|score| (score.unique, score.fractional, score.raw))
            .unwrap_or_default();
        let source_path = proper
            .then(|| header_value(&records[unit_records[0]].header, "proper_mate_source_path"))
            .flatten()
            .filter(|source_path| {
                unit_records.iter().all(|&record| {
                    header_value(&records[record].header, "proper_mate_source_path")
                        == Some(*source_path)
                })
            })
            .map(str::to_owned);
        let foreign_source_members = source_path.as_deref().map_or(0, |path| {
            final_fragment_source_path_foreign_gene_count(path, &first_record.gene)
        });
        units.push(FinalFragmentPatternUnit {
            max_len: unit_records
                .iter()
                .map(|&record| records[record].seq.len())
                .max()
                .unwrap_or(0),
            records: unit_records,
            proper,
            materialized,
            source_path,
            foreign_source_members,
            support: unit_support,
            kmers,
            classes: unit_classes,
        });
        start = end;
    }

    if selection_mode == FinalFragmentPatternSelectionMode::Likelihood {
        return compact_final_fragment_pattern_likelihood_units(
            records,
            &units,
            classes,
            likelihood_penalty_milli,
            likelihood_min_single_cover_milli,
            select_materialized_paths,
            protection_mode,
            adaptive_source_path_min_families,
            adaptive_source_path_min_rescue_members,
            adaptive_source_path_max_protected_foreign_members,
            adaptive_source_path_max_rescue_length_delta_bases,
            effective_fragment_span,
            protected_longest_proper_units,
            protected_length_slack_bases,
            protected_length_cluster_separation_bases,
            stats,
        );
    }

    let mut keep = records
        .iter()
        .map(|record| {
            !record
                .header
                .contains("component_spanning_proper_mate_selected=1")
        })
        .collect::<Vec<_>>();
    let mut gene_start = 0;
    while gene_start < units.len() {
        let gene = records[units[gene_start].records[0]].gene.as_str();
        let gene_end = units[gene_start..]
            .partition_point(|unit| records[unit.records[0]].gene == gene)
            + gene_start;
        let mut target_kmers = HashSet::<u64>::new();
        let mut covered_kmers = HashSet::<u64>::new();
        let mut covered_classes = HashSet::<usize>::new();
        let mut proper_units = Vec::<usize>::new();
        for unit_index in gene_start..gene_end {
            let unit = &units[unit_index];
            target_kmers.extend(unit.kmers.iter().copied());
            if unit.proper {
                proper_units.push(unit_index);
            } else {
                covered_kmers.extend(unit.kmers.iter().copied());
                for &class in &unit.classes {
                    covered_classes.insert(class);
                }
            }
        }
        let mut available = proper_units.iter().copied().collect::<HashSet<_>>();
        for _ in 0..protected_longest_proper_units.min(proper_units.len()) {
            let longest = proper_units
                .iter()
                .copied()
                .filter(|unit_index| available.contains(unit_index))
                .map(|unit_index| units[unit_index].max_len)
                .max()
                .expect("protected proper unit has an available path");
            let unit_index = proper_units
                .iter()
                .copied()
                .filter(|&unit_index| {
                    available.contains(&unit_index)
                        && units[unit_index]
                            .max_len
                            .saturating_add(protected_length_slack_bases)
                            >= longest
                })
                .max_by(|&left, &right| {
                    units[left]
                        .support
                        .unique
                        .cmp(&units[right].support.unique)
                        .then_with(|| {
                            units[left]
                                .support
                                .fractional
                                .cmp(&units[right].support.fractional)
                        })
                        .then_with(|| units[left].support.raw.cmp(&units[right].support.raw))
                        .then_with(|| units[left].max_len.cmp(&units[right].max_len))
                        .then_with(|| right.cmp(&left))
                })
                .expect("protected proper unit has a ranked path");
            retain_final_fragment_pattern_unit(
                &units[unit_index],
                &mut keep,
                &mut covered_kmers,
                &mut covered_classes,
            );
            available.remove(&unit_index);
            stats.final_fragment_pattern_retained_proper_units += 1;
        }
        if protected_length_cluster_separation_bases > 0 {
            let mut length_order = proper_units.clone();
            length_order.sort_by(|&left, &right| {
                units[right]
                    .max_len
                    .cmp(&units[left].max_len)
                    .then_with(|| left.cmp(&right))
            });
            let mut cluster_start = 0;
            while cluster_start < length_order.len() {
                let mut cluster_end = cluster_start + 1;
                while cluster_end < length_order.len()
                    && units[length_order[cluster_end - 1]]
                        .max_len
                        .saturating_sub(units[length_order[cluster_end]].max_len)
                        < protected_length_cluster_separation_bases
                {
                    cluster_end += 1;
                }
                let cluster = &length_order[cluster_start..cluster_end];
                if cluster
                    .iter()
                    .all(|unit_index| available.contains(unit_index))
                {
                    let unit_index = cluster
                        .iter()
                        .copied()
                        .max_by(|&left, &right| {
                            units[left]
                                .support
                                .unique
                                .cmp(&units[right].support.unique)
                                .then_with(|| {
                                    units[left]
                                        .support
                                        .fractional
                                        .cmp(&units[right].support.fractional)
                                })
                                .then_with(|| {
                                    units[left].support.raw.cmp(&units[right].support.raw)
                                })
                                .then_with(|| units[left].max_len.cmp(&units[right].max_len))
                                .then_with(|| right.cmp(&left))
                        })
                        .expect("length cluster contains a proper unit");
                    retain_final_fragment_pattern_unit(
                        &units[unit_index],
                        &mut keep,
                        &mut covered_kmers,
                        &mut covered_classes,
                    );
                    available.remove(&unit_index);
                    stats.final_fragment_pattern_retained_proper_units += 1;
                }
                cluster_start = cluster_end;
            }
        }
        loop {
            let missing_kmers = target_kmers
                .iter()
                .any(|kmer| !covered_kmers.contains(kmer));
            let best = proper_units
                .iter()
                .copied()
                .filter(|unit_index| available.contains(unit_index))
                .map(|unit_index| {
                    let unit = &units[unit_index];
                    let residual_pairs = unit
                        .classes
                        .iter()
                        .filter(|class| !covered_classes.contains(class))
                        .map(|&class| classes[class].count as u64)
                        .sum::<u64>();
                    let novel_kmers = unit
                        .kmers
                        .iter()
                        .filter(|kmer| !covered_kmers.contains(kmer))
                        .count();
                    (unit_index, residual_pairs, novel_kmers)
                })
                .max_by(|left, right| {
                    left.1
                        .cmp(&right.1)
                        .then_with(|| left.2.cmp(&right.2))
                        .then_with(|| units[left.0].max_len.cmp(&units[right.0].max_len))
                        .then_with(|| {
                            units[left.0]
                                .support
                                .unique
                                .cmp(&units[right.0].support.unique)
                        })
                        .then_with(|| right.0.cmp(&left.0))
                });
            let Some((unit_index, residual_pairs, novel_kmers)) = best else {
                break;
            };
            if !missing_kmers && residual_pairs < min_residual_pair_support {
                break;
            }
            if missing_kmers && novel_kmers == 0 && residual_pairs < min_residual_pair_support {
                break;
            }
            retain_final_fragment_pattern_unit(
                &units[unit_index],
                &mut keep,
                &mut covered_kmers,
                &mut covered_classes,
            );
            available.remove(&unit_index);
            stats.final_fragment_pattern_retained_proper_units += 1;
        }
        debug_assert!(target_kmers.is_subset(&covered_kmers));
        gene_start = gene_end;
    }
    stats.final_fragment_pattern_filtered_records = keep.iter().filter(|&&keep| !keep).count();
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn compact_final_fragment_pattern_likelihood_units(
    records: Vec<Record>,
    units: &[FinalFragmentPatternUnit],
    classes: &[ProperMateEquivalenceClass],
    penalty_milli: u64,
    min_single_cover_milli: u64,
    select_materialized_paths: bool,
    protection_mode: FinalFragmentPatternProtectionMode,
    adaptive_source_path_min_families: usize,
    adaptive_source_path_min_rescue_members: usize,
    adaptive_source_path_max_protected_foreign_members: usize,
    adaptive_source_path_max_rescue_length_delta_bases: usize,
    effective_fragment_span: usize,
    protected_longest_proper_units: usize,
    protected_length_slack_bases: usize,
    protected_length_cluster_separation_bases: usize,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    let mut record_to_unit = vec![usize::MAX; records.len()];
    for (unit_index, unit) in units.iter().enumerate() {
        for &record in &unit.records {
            record_to_unit[record] = unit_index;
        }
    }
    let mut keep = records
        .iter()
        .map(|record| {
            let proper = record
                .header
                .contains("component_spanning_proper_mate_selected=1");
            !proper && !(select_materialized_paths && is_materialized_path(record))
        })
        .collect::<Vec<_>>();
    let mut gene_start = 0;
    while gene_start < units.len() {
        let gene = records[units[gene_start].records[0]].gene.as_str();
        let gene_end = units[gene_start..]
            .partition_point(|unit| records[unit.records[0]].gene == gene)
            + gene_start;
        let proper_units = (gene_start..gene_end)
            .filter(|&unit_index| units[unit_index].proper)
            .collect::<Vec<_>>();
        let fixed_units = (gene_start..gene_end)
            .filter(|&unit_index| {
                !units[unit_index].proper
                    && !(select_materialized_paths && units[unit_index].materialized)
            })
            .collect::<Vec<_>>();
        let baseline_fixed_units = (gene_start..gene_end)
            .filter(|&unit_index| !units[unit_index].proper)
            .collect::<Vec<_>>();
        let selectable_units = (gene_start..gene_end)
            .filter(|&unit_index| {
                units[unit_index].proper
                    || (select_materialized_paths && units[unit_index].materialized)
            })
            .collect::<Vec<_>>();
        let materialized_units = selectable_units
            .iter()
            .copied()
            .filter(|&unit_index| units[unit_index].materialized)
            .collect::<Vec<_>>();
        if selectable_units.is_empty() {
            gene_start = gene_end;
            continue;
        }
        let gene_classes = classes
            .iter()
            .filter_map(|class| {
                let mut class_units = class
                    .candidates
                    .iter()
                    .filter_map(|&record| record_to_unit.get(record).copied())
                    .filter(|&unit_index| (gene_start..gene_end).contains(&unit_index))
                    .collect::<Vec<_>>();
                class_units.sort_unstable();
                class_units.dedup();
                (!class_units.is_empty()).then_some(FinalFragmentLikelihoodClass {
                    units: class_units,
                    count: class.count,
                })
            })
            .collect::<Vec<_>>();
        let proper_protected = protected_final_fragment_pattern_units(
            &proper_units,
            units,
            protection_mode,
            adaptive_source_path_min_families,
            adaptive_source_path_min_rescue_members,
            adaptive_source_path_max_protected_foreign_members,
            adaptive_source_path_max_rescue_length_delta_bases,
            protected_longest_proper_units,
            protected_length_slack_bases,
            protected_length_cluster_separation_bases,
        );
        let mut protected = proper_protected.clone();
        if select_materialized_paths {
            protected.extend(selectable_units.iter().copied().filter(|&unit_index| {
                units[unit_index].materialized && units[unit_index].classes.is_empty()
            }));
        }
        let exact_selection = !gene_classes.is_empty()
            && selectable_units.len() <= FINAL_FRAGMENT_LIKELIHOOD_MAX_EXACT_PROPER_UNITS;
        let select_units = |protected: &HashSet<usize>| {
            let mut selected = if exact_selection {
                select_final_fragment_likelihood_subset(
                    &fixed_units,
                    &selectable_units,
                    protected,
                    &gene_classes,
                    units,
                    penalty_milli,
                    effective_fragment_span,
                )
            } else {
                selectable_units.clone()
            };
            let rescue_queries = if select_materialized_paths {
                materialized_units.as_slice()
            } else {
                proper_units.as_slice()
            };
            let selected_query_count = rescue_queries
                .iter()
                .filter(|unit_index| selected.contains(unit_index))
                .count();
            let mut rescued =
                if min_single_cover_milli > 0 && selected_query_count < rescue_queries.len() {
                    // Union cover can splice local evidence from incompatible paths; require one substitute.
                    final_fragment_single_cover_rescues(
                        rescue_queries,
                        &fixed_units,
                        &selected,
                        &gene_classes,
                        min_single_cover_milli,
                    )
                } else {
                    Vec::new()
                };
            if select_materialized_paths
                && selected_query_count + rescued.len() < rescue_queries.len()
            {
                let mut selected_with_pair_rescues = selected.clone();
                selected_with_pair_rescues.extend(rescued.iter().copied());
                rescued.extend(final_fragment_single_kmer_cover_rescues(
                    &materialized_units,
                    &fixed_units,
                    &selected_with_pair_rescues,
                    units,
                ));
                rescued.sort_unstable();
                rescued.dedup();
            }
            selected.extend(rescued.iter().copied());
            selected.sort_unstable();
            (selected, rescued)
        };
        let (mut selected, mut rescued) = if protection_mode
            == FinalFragmentPatternProtectionMode::AdaptiveSourcePath
            && exact_selection
        {
            let mut baseline_protected = protected_final_fragment_pattern_units(
                &proper_units,
                units,
                FinalFragmentPatternProtectionMode::SourcePath,
                adaptive_source_path_min_families,
                adaptive_source_path_min_rescue_members,
                adaptive_source_path_max_protected_foreign_members,
                adaptive_source_path_max_rescue_length_delta_bases,
                protected_longest_proper_units,
                protected_length_slack_bases,
                protected_length_cluster_separation_bases,
            );
            if select_materialized_paths {
                baseline_protected.extend(selectable_units.iter().copied().filter(|&unit_index| {
                    units[unit_index].materialized && units[unit_index].classes.is_empty()
                }));
            }
            if protected != baseline_protected {
                stats.final_fragment_pattern_adaptive_source_path_genes += 1;
                let (selected, rescued, fell_back) = choose_nonexpanding_adaptive_selection(
                    select_units(&protected),
                    select_units(&baseline_protected),
                );
                if fell_back {
                    stats
                        .final_fragment_pattern_adaptive_source_path_nonexpansion_fallback_genes +=
                        1;
                }
                (selected, rescued)
            } else {
                select_units(&protected)
            }
        } else {
            select_units(&protected)
        };
        if select_materialized_paths && !proper_units.is_empty() {
            let select_cycle934_units = |protected: &HashSet<usize>| {
                let mut selected = if !gene_classes.is_empty()
                    && proper_units.len() <= FINAL_FRAGMENT_LIKELIHOOD_MAX_EXACT_PROPER_UNITS
                {
                    select_final_fragment_likelihood_subset(
                        &baseline_fixed_units,
                        &proper_units,
                        protected,
                        &gene_classes,
                        units,
                        penalty_milli,
                        effective_fragment_span,
                    )
                } else {
                    proper_units.clone()
                };
                let rescued = if min_single_cover_milli > 0 && selected.len() < proper_units.len() {
                    final_fragment_single_cover_rescues(
                        &proper_units,
                        &baseline_fixed_units,
                        &selected,
                        &gene_classes,
                        min_single_cover_milli,
                    )
                } else {
                    Vec::new()
                };
                selected.extend(rescued.iter().copied());
                selected.sort_unstable();
                (selected, rescued)
            };
            let (cycle934_selected, cycle934_rescued) = if protection_mode
                == FinalFragmentPatternProtectionMode::AdaptiveSourcePath
                && !gene_classes.is_empty()
                && proper_units.len() <= FINAL_FRAGMENT_LIKELIHOOD_MAX_EXACT_PROPER_UNITS
            {
                let source_protected = protected_final_fragment_pattern_units(
                    &proper_units,
                    units,
                    FinalFragmentPatternProtectionMode::SourcePath,
                    adaptive_source_path_min_families,
                    adaptive_source_path_min_rescue_members,
                    adaptive_source_path_max_protected_foreign_members,
                    adaptive_source_path_max_rescue_length_delta_bases,
                    protected_longest_proper_units,
                    protected_length_slack_bases,
                    protected_length_cluster_separation_bases,
                );
                if proper_protected != source_protected {
                    let (selected, rescued, _) = choose_nonexpanding_adaptive_selection(
                        select_cycle934_units(&proper_protected),
                        select_cycle934_units(&source_protected),
                    );
                    (selected, rescued)
                } else {
                    select_cycle934_units(&proper_protected)
                }
            } else {
                select_cycle934_units(&proper_protected)
            };
            selected.retain(|&unit_index| !units[unit_index].proper);
            selected.extend(cycle934_selected);
            selected.sort_unstable();
            selected.dedup();
            rescued.extend(cycle934_rescued);
            rescued.sort_unstable();
            rescued.dedup();
        }
        for &unit_index in &rescued {
            stats.final_fragment_pattern_single_cover_rescued_units += 1;
            stats.final_fragment_pattern_single_cover_rescued_records +=
                units[unit_index].records.len();
        }
        for unit_index in selected {
            for &record in &units[unit_index].records {
                keep[record] = true;
            }
            if units[unit_index].proper {
                stats.final_fragment_pattern_retained_proper_units += 1;
            }
        }
        gene_start = gene_end;
    }
    stats.final_fragment_pattern_filtered_records = keep.iter().filter(|&&keep| !keep).count();
    stats.final_fragment_pattern_materialized_filtered_records = units
        .iter()
        .filter(|unit| unit.materialized)
        .flat_map(|unit| unit.records.iter().copied())
        .filter(|&record| !keep[record])
        .count();
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn choose_nonexpanding_adaptive_selection(
    adaptive: (Vec<usize>, Vec<usize>),
    baseline: (Vec<usize>, Vec<usize>),
) -> (Vec<usize>, Vec<usize>, bool) {
    if adaptive.0.len() > baseline.0.len() {
        (baseline.0, baseline.1, true)
    } else {
        (adaptive.0, adaptive.1, false)
    }
}

fn final_fragment_single_cover_rescues(
    proper_units: &[usize],
    fixed_units: &[usize],
    selected_units: &[usize],
    classes: &[FinalFragmentLikelihoodClass],
    min_single_cover_milli: u64,
) -> Vec<usize> {
    let selected = fixed_units
        .iter()
        .copied()
        .chain(selected_units.iter().copied())
        .collect::<HashSet<_>>();
    proper_units
        .iter()
        .copied()
        .filter(|unit_index| {
            !selected.contains(unit_index)
                && !final_fragment_unit_has_single_cover(
                    *unit_index,
                    &selected,
                    classes,
                    min_single_cover_milli,
                )
        })
        .collect()
}

fn final_fragment_single_kmer_cover_rescues(
    query_units: &[usize],
    fixed_units: &[usize],
    selected_units: &[usize],
    units: &[FinalFragmentPatternUnit],
) -> Vec<usize> {
    let selected = fixed_units
        .iter()
        .copied()
        .chain(selected_units.iter().copied())
        .collect::<HashSet<_>>();
    query_units
        .iter()
        .copied()
        .filter(|query| {
            !selected.contains(query)
                && !units[*query].kmers.is_empty()
                && !selected.iter().copied().any(|coverer| {
                    units[*query]
                        .kmers
                        .iter()
                        .all(|kmer| units[coverer].kmers.binary_search(kmer).is_ok())
                })
        })
        .collect()
}

fn final_fragment_unit_has_single_cover(
    query: usize,
    selected: &HashSet<usize>,
    classes: &[FinalFragmentLikelihoodClass],
    min_single_cover_milli: u64,
) -> bool {
    let mut total = 0_u64;
    let mut covered_by_unit = HashMap::<usize, u64>::new();
    for class in classes.iter().filter(|class| class.units.contains(&query)) {
        let count = class.count as u64;
        total = total.saturating_add(count);
        for &unit_index in &class.units {
            if unit_index != query && selected.contains(&unit_index) {
                let covered = covered_by_unit.entry(unit_index).or_default();
                *covered = covered.saturating_add(count);
            }
        }
    }
    total == 0
        || covered_by_unit
            .values()
            .copied()
            .max()
            .is_some_and(|covered| {
                covered.saturating_mul(1000) >= total.saturating_mul(min_single_cover_milli)
            })
}

fn protected_final_fragment_pattern_units(
    proper_units: &[usize],
    units: &[FinalFragmentPatternUnit],
    protection_mode: FinalFragmentPatternProtectionMode,
    adaptive_source_path_min_families: usize,
    adaptive_source_path_min_rescue_members: usize,
    adaptive_source_path_max_protected_foreign_members: usize,
    adaptive_source_path_max_rescue_length_delta_bases: usize,
    protected_longest_proper_units: usize,
    protected_length_slack_bases: usize,
    protected_length_cluster_separation_bases: usize,
) -> HashSet<usize> {
    let mut protected = HashSet::<usize>::new();
    let mut available = proper_units.iter().copied().collect::<HashSet<_>>();
    let (preferred, local_source_families) = final_fragment_pattern_protection_candidates(
        proper_units,
        units,
        protection_mode,
        adaptive_source_path_max_protected_foreign_members,
        protected_length_cluster_separation_bases,
    );
    let adaptive = protection_mode == FinalFragmentPatternProtectionMode::AdaptiveSourcePath;
    let protection_budget = if adaptive && !preferred.is_empty() {
        protected_longest_proper_units.min(preferred.len())
    } else {
        protected_longest_proper_units.min(proper_units.len())
    };
    for _ in 0..protection_budget {
        let pool = if (adaptive && !preferred.is_empty())
            || preferred
                .iter()
                .any(|unit_index| available.contains(unit_index))
        {
            preferred.as_slice()
        } else {
            proper_units
        };
        let unit_index = best_final_fragment_pattern_protection_candidate(
            pool,
            &available,
            units,
            protection_mode,
            protected_length_slack_bases,
        )
        .expect("protected proper unit has a ranked path");
        protected.insert(unit_index);
        available.remove(&unit_index);
    }
    if adaptive
        && adaptive_source_path_min_families > 0
        && adaptive_source_path_min_rescue_members > 0
        && local_source_families >= adaptive_source_path_min_families
    {
        let complex_local = preferred
            .iter()
            .copied()
            .filter(|&unit_index| {
                units[unit_index].foreign_source_members == 0
                    && units[unit_index]
                        .source_path
                        .as_deref()
                        .is_some_and(|path| {
                            path.split(',').count() >= adaptive_source_path_min_rescue_members
                        })
            })
            .collect::<Vec<_>>();
        let rescue = best_final_fragment_pattern_protection_candidate(
            &complex_local,
            &available,
            units,
            protection_mode,
            protected_length_slack_bases,
        );
        let replace = protected
            .iter()
            .copied()
            .filter(|&unit_index| {
                units[unit_index]
                    .source_path
                    .as_deref()
                    .is_some_and(|path| {
                        path.split(',').count() < adaptive_source_path_min_rescue_members
                    })
            })
            .min_by(|&left, &right| {
                units[left]
                    .max_len
                    .cmp(&units[right].max_len)
                    .then_with(|| final_fragment_pattern_evidence_order(left, right, units))
            });
        if let (Some(rescue), Some(replace)) = (rescue, replace) {
            if units[rescue]
                .max_len
                .saturating_add(adaptive_source_path_max_rescue_length_delta_bases)
                >= units[replace].max_len
            {
                protected.remove(&replace);
                available.insert(replace);
                protected.insert(rescue);
                available.remove(&rescue);
            }
        }
    }
    if protected_length_cluster_separation_bases == 0 {
        return protected;
    }
    let mut length_order = proper_units.to_vec();
    length_order.sort_by(|&left, &right| {
        units[right]
            .max_len
            .cmp(&units[left].max_len)
            .then_with(|| left.cmp(&right))
    });
    let mut cluster_start = 0;
    while cluster_start < length_order.len() {
        let mut cluster_end = cluster_start + 1;
        while cluster_end < length_order.len()
            && units[length_order[cluster_end - 1]]
                .max_len
                .saturating_sub(units[length_order[cluster_end]].max_len)
                < protected_length_cluster_separation_bases
        {
            cluster_end += 1;
        }
        let cluster = &length_order[cluster_start..cluster_end];
        if cluster
            .iter()
            .all(|unit_index| available.contains(unit_index))
        {
            let unit_index = cluster
                .iter()
                .copied()
                .max_by(|&left, &right| final_fragment_pattern_evidence_order(left, right, units))
                .expect("length cluster contains a proper unit");
            protected.insert(unit_index);
            available.remove(&unit_index);
        }
        cluster_start = cluster_end;
    }
    protected
}

fn best_final_fragment_pattern_protection_candidate(
    pool: &[usize],
    available: &HashSet<usize>,
    units: &[FinalFragmentPatternUnit],
    protection_mode: FinalFragmentPatternProtectionMode,
    protected_length_slack_bases: usize,
) -> Option<usize> {
    let longest = pool
        .iter()
        .copied()
        .filter(|unit_index| available.contains(unit_index))
        .map(|unit_index| units[unit_index].max_len)
        .max()?;
    pool.iter()
        .copied()
        .filter(|&unit_index| {
            available.contains(&unit_index)
                && units[unit_index]
                    .max_len
                    .saturating_add(protected_length_slack_bases)
                    >= longest
        })
        .max_by(|&left, &right| {
            final_fragment_pattern_protection_order(left, right, units, protection_mode)
        })
}

fn final_fragment_pattern_protection_order(
    left: usize,
    right: usize,
    units: &[FinalFragmentPatternUnit],
    protection_mode: FinalFragmentPatternProtectionMode,
) -> Ordering {
    let source_simplicity = || {
        let source_members = |unit_index: usize| {
            units[unit_index]
                .source_path
                .as_deref()
                .map_or(usize::MAX, |path| path.split(',').count())
        };
        source_members(right).cmp(&source_members(left))
    };
    match protection_mode {
        FinalFragmentPatternProtectionMode::Evidence => {
            final_fragment_pattern_evidence_order(left, right, units)
        }
        FinalFragmentPatternProtectionMode::SourcePath
        | FinalFragmentPatternProtectionMode::AdaptiveSourcePath => source_simplicity()
            .then_with(|| final_fragment_pattern_evidence_order(left, right, units)),
    }
}

fn final_fragment_pattern_protection_candidates(
    proper_units: &[usize],
    units: &[FinalFragmentPatternUnit],
    protection_mode: FinalFragmentPatternProtectionMode,
    adaptive_source_path_max_protected_foreign_members: usize,
    length_cluster_separation_bases: usize,
) -> (Vec<usize>, usize) {
    if protection_mode == FinalFragmentPatternProtectionMode::Evidence {
        return (proper_units.to_vec(), 0);
    }

    let mut source_groups = BTreeMap::<String, Vec<usize>>::new();
    let mut candidates = Vec::<usize>::new();
    for &unit_index in proper_units {
        if let Some(source_path) = &units[unit_index].source_path {
            if protection_mode == FinalFragmentPatternProtectionMode::AdaptiveSourcePath
                && units[unit_index].foreign_source_members
                    > adaptive_source_path_max_protected_foreign_members
            {
                continue;
            }
            source_groups
                .entry(source_path.clone())
                .or_default()
                .push(unit_index);
        } else {
            candidates.push(unit_index);
        }
    }
    let local_source_families = source_groups
        .values()
        .filter(|group| units[group[0]].foreign_source_members == 0)
        .count();
    for mut group in source_groups.into_values() {
        group.sort_by(|&left, &right| {
            units[right]
                .max_len
                .cmp(&units[left].max_len)
                .then_with(|| left.cmp(&right))
        });
        let mut longest_cluster_end = 1;
        while longest_cluster_end < group.len()
            && (length_cluster_separation_bases == 0
                || units[group[longest_cluster_end - 1]]
                    .max_len
                    .saturating_sub(units[group[longest_cluster_end]].max_len)
                    < length_cluster_separation_bases)
        {
            longest_cluster_end += 1;
        }
        let representative = group[..longest_cluster_end]
            .iter()
            .copied()
            .max_by(|&left, &right| {
                units[right]
                    .max_len
                    .cmp(&units[left].max_len)
                    .then_with(|| final_fragment_pattern_evidence_order(left, right, units))
            })
            .expect("source-path protection group contains a unit");
        candidates.push(representative);
    }
    candidates.sort_unstable();
    (candidates, local_source_families)
}

fn final_fragment_pattern_evidence_order(
    left: usize,
    right: usize,
    units: &[FinalFragmentPatternUnit],
) -> Ordering {
    units[left]
        .support
        .unique
        .cmp(&units[right].support.unique)
        .then_with(|| {
            units[left]
                .support
                .fractional
                .cmp(&units[right].support.fractional)
        })
        .then_with(|| units[left].support.raw.cmp(&units[right].support.raw))
        .then_with(|| units[left].max_len.cmp(&units[right].max_len))
        .then_with(|| right.cmp(&left))
}

#[derive(Debug)]
struct FinalFragmentLikelihoodSubsetScore {
    objective: f64,
    likelihood: f64,
    record_cost: usize,
    proper_units: usize,
    unique_support: u64,
    fractional_support: u64,
    raw_support: u64,
    total_bases: usize,
    mask: u64,
}

fn select_final_fragment_likelihood_subset(
    fixed_units: &[usize],
    proper_units: &[usize],
    protected_units: &HashSet<usize>,
    classes: &[FinalFragmentLikelihoodClass],
    units: &[FinalFragmentPatternUnit],
    penalty_milli: u64,
    effective_fragment_span: usize,
) -> Vec<usize> {
    debug_assert!(!proper_units.is_empty());
    debug_assert!(proper_units.len() <= FINAL_FRAGMENT_LIKELIHOOD_MAX_EXACT_PROPER_UNITS);
    let fixed = fixed_units.iter().copied().collect::<HashSet<_>>();
    let required_mask = proper_units
        .iter()
        .enumerate()
        .filter_map(|(offset, unit_index)| {
            protected_units
                .contains(unit_index)
                .then_some(1_u64 << offset)
        })
        .fold(0_u64, |mask, bit| mask | bit);
    let total_pairs = classes
        .iter()
        .map(|class| class.count as u64)
        .sum::<u64>()
        .max(2);
    let penalty_per_unit = 0.5 * (penalty_milli as f64 / 1000.0) * (total_pairs as f64).ln();
    let mut best: Option<FinalFragmentLikelihoodSubsetScore> = None;
    // The normal proper-path cap is ten, so exhaustive subsets stay small and deterministic.
    for mask in 1_u64..(1_u64 << proper_units.len()) {
        if mask & required_mask != required_mask {
            continue;
        }
        let mut selected = fixed.clone();
        for (offset, &unit_index) in proper_units.iter().enumerate() {
            if mask & (1_u64 << offset) != 0 {
                selected.insert(unit_index);
            }
        }
        let Some(likelihood) = final_fragment_equivalence_class_log_likelihood(
            &selected,
            classes,
            units,
            effective_fragment_span,
        ) else {
            continue;
        };
        let selected_proper = proper_units
            .iter()
            .enumerate()
            .filter_map(|(offset, &unit_index)| {
                (mask & (1_u64 << offset) != 0).then_some(unit_index)
            })
            .collect::<Vec<_>>();
        let score = FinalFragmentLikelihoodSubsetScore {
            objective: likelihood - penalty_per_unit * selected_proper.len() as f64,
            likelihood,
            record_cost: selected_proper
                .iter()
                .map(|&unit_index| units[unit_index].records.len())
                .sum(),
            proper_units: selected_proper.len(),
            unique_support: selected_proper
                .iter()
                .map(|&unit_index| units[unit_index].support.unique as u64)
                .sum(),
            fractional_support: selected_proper
                .iter()
                .map(|&unit_index| units[unit_index].support.fractional)
                .sum(),
            raw_support: selected_proper
                .iter()
                .map(|&unit_index| units[unit_index].support.raw as u64)
                .sum(),
            total_bases: selected_proper
                .iter()
                .map(|&unit_index| units[unit_index].max_len)
                .sum(),
            mask,
        };
        if best
            .as_ref()
            .is_none_or(|current| final_fragment_likelihood_score_better(&score, current))
        {
            best = Some(score);
        }
    }
    let best_mask = best
        .map(|score| score.mask)
        .unwrap_or_else(|| (1_u64 << proper_units.len()) - 1);
    proper_units
        .iter()
        .enumerate()
        .filter_map(|(offset, &unit_index)| {
            (best_mask & (1_u64 << offset) != 0).then_some(unit_index)
        })
        .collect()
}

fn final_fragment_likelihood_score_better(
    candidate: &FinalFragmentLikelihoodSubsetScore,
    current: &FinalFragmentLikelihoodSubsetScore,
) -> bool {
    let objective_delta = candidate.objective - current.objective;
    if objective_delta.abs() > 1e-9 {
        return objective_delta > 0.0;
    }
    let likelihood_delta = candidate.likelihood - current.likelihood;
    if likelihood_delta.abs() > 1e-9 {
        return likelihood_delta > 0.0;
    }
    candidate
        .proper_units
        .cmp(&current.proper_units)
        .reverse()
        .then_with(|| candidate.unique_support.cmp(&current.unique_support))
        .then_with(|| {
            candidate
                .fractional_support
                .cmp(&current.fractional_support)
        })
        .then_with(|| candidate.raw_support.cmp(&current.raw_support))
        .then_with(|| candidate.total_bases.cmp(&current.total_bases))
        .then_with(|| candidate.record_cost.cmp(&current.record_cost).reverse())
        .then_with(|| current.mask.cmp(&candidate.mask))
        .is_gt()
}

fn final_fragment_equivalence_class_log_likelihood(
    selected_units: &HashSet<usize>,
    classes: &[FinalFragmentLikelihoodClass],
    units: &[FinalFragmentPatternUnit],
    effective_fragment_span: usize,
) -> Option<f64> {
    let mut active_units = classes
        .iter()
        .flat_map(|class| class.units.iter().copied())
        .filter(|unit_index| selected_units.contains(unit_index))
        .collect::<Vec<_>>();
    active_units.sort_unstable();
    active_units.dedup();
    if active_units.is_empty() {
        return None;
    }
    let active_offsets = active_units
        .iter()
        .enumerate()
        .map(|(offset, &unit_index)| (unit_index, offset))
        .collect::<HashMap<_, _>>();
    let class_offsets = classes
        .iter()
        .map(|class| {
            class
                .units
                .iter()
                .filter_map(|unit_index| active_offsets.get(unit_index).copied())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    if class_offsets.iter().any(Vec::is_empty) {
        return None;
    }
    let inverse_effective_lengths = active_units
        .iter()
        .map(|&unit_index| {
            1.0 / units[unit_index]
                .max_len
                .saturating_sub(effective_fragment_span)
                .saturating_add(1) as f64
        })
        .collect::<Vec<_>>();
    let total_pairs = classes.iter().map(|class| class.count as f64).sum::<f64>();
    if total_pairs == 0.0 {
        return None;
    }
    let mut abundance = vec![1.0 / active_units.len() as f64; active_units.len()];
    let mut expected = vec![0.0; active_units.len()];
    for _ in 0..FINAL_FRAGMENT_LIKELIHOOD_EM_ITERATIONS {
        expected.fill(0.0);
        for (class, offsets) in classes.iter().zip(&class_offsets) {
            // Each pair class is a repeated fragment observation with alpha/effective-length weight.
            let denominator = offsets
                .iter()
                .map(|&offset| abundance[offset] * inverse_effective_lengths[offset])
                .sum::<f64>();
            if denominator <= 0.0 {
                return None;
            }
            for &offset in offsets {
                expected[offset] +=
                    class.count as f64 * abundance[offset] * inverse_effective_lengths[offset]
                        / denominator;
            }
        }
        let mut max_delta = 0.0_f64;
        for (value, &next) in abundance.iter_mut().zip(&expected) {
            let next = next / total_pairs;
            max_delta = max_delta.max((*value - next).abs());
            *value = next;
        }
        if max_delta < FINAL_FRAGMENT_LIKELIHOOD_EM_TOLERANCE {
            break;
        }
    }
    let mut likelihood = 0.0_f64;
    for (class, offsets) in classes.iter().zip(&class_offsets) {
        let probability = offsets
            .iter()
            .map(|&offset| abundance[offset] * inverse_effective_lengths[offset])
            .sum::<f64>();
        if probability <= 0.0 {
            return None;
        }
        likelihood += class.count as f64 * probability.ln();
    }
    Some(likelihood)
}

#[derive(Debug)]
struct FinalSourcePathUnit {
    records: Vec<usize>,
    source_path: String,
    max_len: usize,
    support: ProperMateSupport,
    kmers: Vec<u64>,
}

fn compact_final_source_paths(
    records: Vec<Record>,
    representative_mode: FinalSourcePathRepresentativeMode,
    min_novel_kmers: usize,
    length_cluster_separation_bases: usize,
    k: usize,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    if min_novel_kmers == 0
        || records.len() < 2
        || !records.iter().any(|record| {
            record
                .header
                .contains("component_spanning_proper_mate_selected=1")
                && header_value(&record.header, "proper_mate_source_path").is_some()
        })
    {
        return records;
    }

    let mut candidates = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            (record
                .header
                .contains("component_spanning_proper_mate_selected=1")
                && header_value(&record.header, "proper_mate_source_path").is_some())
            .then_some(index)
        })
        .collect::<Vec<_>>();
    candidates.sort_by(|&left, &right| {
        records[left]
            .gene
            .cmp(&records[right].gene)
            .then_with(|| {
                proper_mate_original_candidate(&records[left])
                    .cmp(proper_mate_original_candidate(&records[right]))
            })
            .then_with(|| left.cmp(&right))
    });

    let mut units = Vec::<FinalSourcePathUnit>::new();
    let mut start = 0;
    while start < candidates.len() {
        let first = candidates[start];
        let gene = records[first].gene.as_str();
        let original = proper_mate_original_candidate(&records[first]);
        let end = candidates[start..].partition_point(|&index| {
            records[index].gene == gene
                && proper_mate_original_candidate(&records[index]) == original
        }) + start;
        let unit_records = candidates[start..end].to_vec();
        let source_path = header_value(&records[first].header, "proper_mate_source_path")
            .expect("source-path candidate has metadata");
        if !unit_records.iter().all(|&index| {
            header_value(&records[index].header, "proper_mate_source_path") == Some(source_path)
        }) {
            start = end;
            continue;
        }
        let mut kmers = unit_records
            .iter()
            .flat_map(|&record| canonical_kmers_sorted(&records[record].seq, k))
            .collect::<Vec<_>>();
        kmers.sort_unstable();
        kmers.dedup();
        let support = unit_records
            .iter()
            .map(|&record| ProperMateSupport {
                raw: header_u64(&records[record].header, "proper_mate_support").min(u32::MAX as u64)
                    as u32,
                unique: header_u64(&records[record].header, "proper_mate_unique_support")
                    .min(u32::MAX as u64) as u32,
                fractional: header_u64(&records[record].header, "proper_mate_fractional_support"),
            })
            .max_by_key(|score| (score.unique, score.fractional, score.raw))
            .unwrap_or_default();
        units.push(FinalSourcePathUnit {
            records: unit_records,
            source_path: source_path.to_owned(),
            max_len: candidates[start..end]
                .iter()
                .map(|&record| records[record].seq.len())
                .max()
                .unwrap_or(0),
            support,
            kmers,
        });
        start = end;
    }

    let mut grouped = BTreeMap::<(String, String), Vec<usize>>::new();
    for (unit_index, unit) in units.iter().enumerate() {
        grouped
            .entry((
                records[unit.records[0]].gene.clone(),
                unit.source_path.clone(),
            ))
            .or_default()
            .push(unit_index);
    }
    let mut keep = vec![true; records.len()];
    for group in grouped.values().filter(|group| group.len() > 1) {
        stats.final_source_path_groups += 1;
        let representatives = final_source_path_representatives(
            group,
            &units,
            representative_mode,
            length_cluster_separation_bases,
        );
        let mut retained = representatives.iter().copied().collect::<HashSet<_>>();
        stats.final_source_path_retained_units += representatives.len();
        let mut covered_kmers = representatives
            .iter()
            .flat_map(|&unit_index| units[unit_index].kmers.iter().copied())
            .collect::<HashSet<_>>();
        let mut available = group
            .iter()
            .copied()
            .filter(|unit_index| !retained.contains(unit_index))
            .collect::<Vec<_>>();
        loop {
            let best = available
                .iter()
                .copied()
                .map(|unit_index| {
                    let novel_kmers = units[unit_index]
                        .kmers
                        .iter()
                        .filter(|kmer| !covered_kmers.contains(kmer))
                        .count();
                    (unit_index, novel_kmers)
                })
                .filter(|&(_, novel_kmers)| novel_kmers >= min_novel_kmers)
                .max_by(|left, right| {
                    left.1
                        .cmp(&right.1)
                        .then_with(|| final_source_path_evidence_order(left.0, right.0, &units))
                });
            let Some((unit_index, _)) = best else {
                break;
            };
            retained.insert(unit_index);
            stats.final_source_path_retained_units += 1;
            covered_kmers.extend(units[unit_index].kmers.iter().copied());
            available.retain(|&other| other != unit_index);
        }
        for &unit_index in group {
            if retained.contains(&unit_index) {
                continue;
            }
            for &record in &units[unit_index].records {
                keep[record] = false;
                stats.final_source_path_filtered_records += 1;
            }
        }
    }
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn final_source_path_representatives(
    group: &[usize],
    units: &[FinalSourcePathUnit],
    mode: FinalSourcePathRepresentativeMode,
    length_cluster_separation_bases: usize,
) -> Vec<usize> {
    if mode != FinalSourcePathRepresentativeMode::ShortestClusters {
        return vec![group
            .iter()
            .copied()
            .max_by(|&left, &right| {
                final_source_path_representative_order(left, right, units, mode)
            })
            .expect("source-path group contains a unit")];
    }

    let mut length_order = group.to_vec();
    length_order.sort_by(|&left, &right| {
        units[right]
            .max_len
            .cmp(&units[left].max_len)
            .then_with(|| left.cmp(&right))
    });
    let mut representatives = Vec::new();
    let mut cluster_start = 0;
    while cluster_start < length_order.len() {
        let mut cluster_end = cluster_start + 1;
        while cluster_end < length_order.len()
            && (length_cluster_separation_bases == 0
                || units[length_order[cluster_end - 1]]
                    .max_len
                    .saturating_sub(units[length_order[cluster_end]].max_len)
                    < length_cluster_separation_bases)
        {
            cluster_end += 1;
        }
        representatives.push(
            length_order[cluster_start..cluster_end]
                .iter()
                .copied()
                .max_by(|&left, &right| {
                    final_source_path_representative_order(
                        left,
                        right,
                        units,
                        FinalSourcePathRepresentativeMode::Shortest,
                    )
                })
                .expect("source-path length cluster contains a unit"),
        );
        cluster_start = cluster_end;
    }
    representatives
}

fn final_source_path_representative_order(
    left: usize,
    right: usize,
    units: &[FinalSourcePathUnit],
    mode: FinalSourcePathRepresentativeMode,
) -> Ordering {
    match mode {
        FinalSourcePathRepresentativeMode::Evidence => {
            final_source_path_evidence_order(left, right, units)
        }
        FinalSourcePathRepresentativeMode::Shortest
        | FinalSourcePathRepresentativeMode::ShortestClusters => units[right]
            .max_len
            .cmp(&units[left].max_len)
            .then_with(|| final_source_path_evidence_order(left, right, units)),
    }
}

fn final_source_path_evidence_order(
    left: usize,
    right: usize,
    units: &[FinalSourcePathUnit],
) -> Ordering {
    units[left]
        .support
        .unique
        .cmp(&units[right].support.unique)
        .then_with(|| {
            units[left]
                .support
                .fractional
                .cmp(&units[right].support.fractional)
        })
        .then_with(|| units[left].support.raw.cmp(&units[right].support.raw))
        .then_with(|| units[left].max_len.cmp(&units[right].max_len))
        .then_with(|| right.cmp(&left))
}

fn retain_final_fragment_pattern_unit(
    unit: &FinalFragmentPatternUnit,
    keep: &mut [bool],
    covered_kmers: &mut HashSet<u64>,
    covered_classes: &mut HashSet<usize>,
) {
    for &record in &unit.records {
        keep[record] = true;
    }
    covered_kmers.extend(unit.kmers.iter().copied());
    for &class in &unit.classes {
        covered_classes.insert(class);
    }
}

fn compact_cross_gene_singleton_containments(
    records: Vec<Record>,
    min_coverers: usize,
    very_low_confidence_fractional_per_raw_percent: u64,
    low_confidence_fractional_per_raw_percent: u64,
    k: usize,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    if min_coverers == 0 || records.len() < 2 {
        return records;
    }
    let mut gene_sizes = HashMap::<&str, usize>::new();
    for record in &records {
        *gene_sizes.entry(record.gene.as_str()).or_default() += 1;
    }
    let singleton = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| (gene_sizes[record.gene.as_str()] == 1).then_some(index))
        .collect::<Vec<_>>();
    if singleton.is_empty() {
        return records;
    }

    // Index one query-side canonical anchor, then scan each possible container once.
    let mut anchor_queries = HashMap::<u64, Vec<usize>>::new();
    let mut unanchored_queries = Vec::<usize>::new();
    for &query in &singleton {
        match canonical_kmers_sorted(&records[query].seq, k)
            .into_iter()
            .next()
        {
            Some(anchor) => anchor_queries.entry(anchor).or_default().push(query),
            None => unanchored_queries.push(query),
        }
    }
    let mut candidate_coverers = vec![Vec::<usize>::new(); records.len()];
    for (container, record) in records.iter().enumerate() {
        for marker in canonical_kmers_sorted(&record.seq, k) {
            if let Some(queries) = anchor_queries.get(&marker) {
                for &query in queries {
                    if query != container
                        && records[query].gene != record.gene
                        && records[query].seq.len() <= record.seq.len()
                    {
                        candidate_coverers[query].push(container);
                    }
                }
            }
        }
    }
    for query in unanchored_queries {
        candidate_coverers[query].extend((0..records.len()).filter(|&container| {
            query != container
                && records[query].gene != records[container].gene
                && records[query].seq.len() <= records[container].seq.len()
        }));
    }

    let mut order = (0..records.len()).collect::<Vec<_>>();
    order.sort_by(|&left, &right| {
        records[right]
            .seq
            .len()
            .cmp(&records[left].seq.len())
            .then_with(|| {
                header_u64(&records[right].header, "proper_mate_support")
                    .cmp(&header_u64(&records[left].header, "proper_mate_support"))
            })
            .then_with(|| left.cmp(&right))
    });
    let mut position = vec![0_usize; records.len()];
    for (rank, &index) in order.iter().enumerate() {
        position[index] = rank;
    }
    let mut keep = vec![true; records.len()];
    for &query in &order {
        if gene_sizes[records[query].gene.as_str()] != 1 {
            continue;
        }
        let query_confidence = final_path_kmer_record_confidence(
            &records[query],
            very_low_confidence_fractional_per_raw_percent,
            low_confidence_fractional_per_raw_percent,
        );
        let reverse_query = dna::revcomp(&records[query].seq);
        let mut coverer_genes = HashSet::<&str>::new();
        for &container in &candidate_coverers[query] {
            if position[container] >= position[query] || !keep[container] {
                continue;
            }
            if final_path_kmer_record_confidence(
                &records[container],
                very_low_confidence_fractional_per_raw_percent,
                low_confidence_fractional_per_raw_percent,
            ) < query_confidence
            {
                continue;
            }
            let container_sequence = &records[container].seq;
            if container_sequence
                .windows(records[query].seq.len())
                .any(|window| window == records[query].seq || window == reverse_query)
            {
                coverer_genes.insert(records[container].gene.as_str());
                if coverer_genes.len() == min_coverers {
                    keep[query] = false;
                    stats.final_cross_gene_singleton_containment_filtered_records += 1;
                    break;
                }
            }
        }
    }
    records
        .into_iter()
        .zip(keep)
        .filter_map(|(record, keep)| keep.then_some(record))
        .collect()
}

fn final_path_kmer_record_confidence(
    record: &Record,
    very_low_fractional_per_raw_percent: u64,
    low_fractional_per_raw_percent: u64,
) -> FinalPathKmerConfidence {
    if record.header.contains("read_thread_path=1") {
        return FinalPathKmerConfidence::VeryLow;
    }
    if !record
        .header
        .contains("component_spanning_proper_mate_selected=1")
    {
        return FinalPathKmerConfidence::High;
    }
    let raw = header_u64(&record.header, "proper_mate_support");
    let fractional = header_u64(&record.header, "proper_mate_fractional_support");
    let support_reaches = |percent: u64| {
        percent == 0
            || (raw > 0
                && fractional.saturating_mul(100)
                    >= raw
                        .saturating_mul(COMPONENT_SPANNING_PROPER_MATE_FRACTIONAL_SCALE)
                        .saturating_mul(percent))
    };
    if !support_reaches(very_low_fractional_per_raw_percent) {
        FinalPathKmerConfidence::VeryLow
    } else if !support_reaches(low_fractional_per_raw_percent) {
        FinalPathKmerConfidence::Low
    } else {
        FinalPathKmerConfidence::High
    }
}

fn final_path_kmer_unit_confidence(
    unit: &FinalPathKmerUnit,
    records: &[Record],
    very_low_fractional_per_raw_percent: u64,
    low_fractional_per_raw_percent: u64,
) -> FinalPathKmerConfidence {
    let first = &records[unit.records[0]];
    if first.header.contains("read_thread_path=1") {
        return FinalPathKmerConfidence::VeryLow;
    }
    if !first
        .header
        .contains("component_spanning_proper_mate_selected=1")
    {
        return FinalPathKmerConfidence::High;
    }
    let support_reaches = |percent: u64| {
        percent == 0
            || unit.records.iter().any(|&index| {
                let raw = header_u64(&records[index].header, "proper_mate_support");
                let fractional =
                    header_u64(&records[index].header, "proper_mate_fractional_support");
                raw > 0
                    && fractional.saturating_mul(100)
                        >= raw
                            .saturating_mul(COMPONENT_SPANNING_PROPER_MATE_FRACTIONAL_SCALE)
                            .saturating_mul(percent)
            })
    };
    if !support_reaches(very_low_fractional_per_raw_percent) {
        FinalPathKmerConfidence::VeryLow
    } else if !support_reaches(low_fractional_per_raw_percent) {
        FinalPathKmerConfidence::Low
    } else {
        FinalPathKmerConfidence::High
    }
}

fn proper_mate_rank_order(
    mode: ProperMateRankMode,
    left: ProperMateSupport,
    right: ProperMateSupport,
) -> Ordering {
    match mode {
        ProperMateRankMode::Raw => right.raw.cmp(&left.raw),
        ProperMateRankMode::Fractional => right
            .fractional
            .cmp(&left.fractional)
            .then_with(|| right.unique.cmp(&left.unique))
            .then_with(|| right.raw.cmp(&left.raw)),
        ProperMateRankMode::Unique => right
            .unique
            .cmp(&left.unique)
            .then_with(|| right.fractional.cmp(&left.fractional))
            .then_with(|| right.raw.cmp(&left.raw)),
    }
}

type RankedProperMateCandidate = (usize, ProperMateSupport, usize);

fn sort_ranked_proper_mate_candidates(
    available: &mut [RankedProperMateCandidate],
    mode: ProperMateRankMode,
    candidates: &[ComponentSpanningPath],
) {
    available.sort_by(
        |&(left, left_support, left_foreign), &(right, right_support, right_foreign)| {
            left_foreign
                .cmp(&right_foreign)
                .then_with(|| proper_mate_rank_order(mode, left_support, right_support))
                .then_with(|| candidates[right].seq.len().cmp(&candidates[left].seq.len()))
                .then_with(|| candidates[left].seq.cmp(&candidates[right].seq))
        },
    );
}

fn select_ranked_proper_mate_candidates(
    available: Vec<RankedProperMateCandidate>,
    candidates: &[ComponentSpanningPath],
    fragment_patterns: &HashMap<usize, Vec<u64>>,
    native_source_counts: &HashMap<usize, usize>,
    nonidentity_materialization_candidates: &HashSet<usize>,
    args: &StitchArgs,
    stats: &mut ComponentSpanningStats,
) -> Vec<RankedProperMateCandidate> {
    let mut selected = available;
    sort_ranked_proper_mate_candidates(
        &mut selected,
        args.component_spanning_proper_mate_rank_mode,
        candidates,
    );
    selected.truncate(args.component_spanning_proper_mate_max_paths_per_group);
    let before = selected.len();
    selected = compact_ranked_proper_mate_fragment_patterns(
        selected,
        candidates,
        fragment_patterns,
        args.component_spanning_proper_mate_rank_mode,
        args.component_spanning_proper_mate_max_paths_per_fragment_pattern,
    );
    stats.proper_mate_fragment_pattern_filtered_candidates += before - selected.len();
    if args.component_spanning_proper_mate_fragment_pattern_subset_compaction {
        let before = selected.len();
        selected = compact_ranked_proper_mate_fragment_pattern_subsets(
            selected,
            candidates,
            fragment_patterns,
            native_source_counts,
            nonidentity_materialization_candidates,
            args.component_spanning_proper_mate_fragment_pattern_subset_max_native_sources,
            args.component_spanning_proper_mate_rank_mode,
        );
        stats.proper_mate_fragment_pattern_subset_filtered_candidates += before - selected.len();
    }
    sort_ranked_proper_mate_candidates(
        &mut selected,
        args.component_spanning_proper_mate_rank_mode,
        candidates,
    );
    selected
}

fn compact_ranked_proper_mate_fragment_patterns(
    available: Vec<RankedProperMateCandidate>,
    candidates: &[ComponentSpanningPath],
    fragment_patterns: &HashMap<usize, Vec<u64>>,
    mode: ProperMateRankMode,
    max_per_pattern: usize,
) -> Vec<RankedProperMateCandidate> {
    if max_per_pattern == 0 || available.len() < 2 || fragment_patterns.is_empty() {
        return available;
    }
    let mut grouped = BTreeMap::<Vec<u64>, Vec<RankedProperMateCandidate>>::new();
    for candidate in available {
        let mut signature = fragment_patterns
            .get(&candidate.0)
            .cloned()
            .unwrap_or_default();
        if signature.iter().all(|word| *word == 0) {
            // A supported candidate should have a class, but never merge diagnostics that do not.
            *signature
                .last_mut()
                .expect("fragment pattern reserves an identity word") = candidate.0 as u64 + 1;
        }
        grouped.entry(signature).or_default().push(candidate);
    }
    let mut compacted = Vec::new();
    for mut pattern in grouped.into_values() {
        sort_ranked_proper_mate_candidates(&mut pattern, mode, candidates);
        let unconditional = max_per_pattern.min(pattern.len());
        let mut retained = pattern.drain(..unconditional).collect::<Vec<_>>();
        for candidate in pattern {
            let query = &candidates[candidate.0].seq;
            let reverse_query = dna::revcomp(query);
            let contained = retained.iter().any(|retained| {
                let container = &candidates[retained.0].seq;
                container.len() >= query.len()
                    && (contains(container, query) || contains(container, &reverse_query))
            });
            if !contained {
                retained.push(candidate);
            }
        }
        compacted.extend(retained);
    }
    compacted
}

fn compact_ranked_proper_mate_fragment_pattern_subsets(
    mut available: Vec<RankedProperMateCandidate>,
    candidates: &[ComponentSpanningPath],
    fragment_patterns: &HashMap<usize, Vec<u64>>,
    native_source_counts: &HashMap<usize, usize>,
    nonidentity_materialization_candidates: &HashSet<usize>,
    max_native_sources: usize,
    mode: ProperMateRankMode,
) -> Vec<RankedProperMateCandidate> {
    if available.len() < 2 || fragment_patterns.is_empty() {
        return available;
    }
    sort_ranked_proper_mate_candidates(&mut available, mode, candidates);
    let mut retained = Vec::<RankedProperMateCandidate>::new();
    for candidate in available {
        let query = &candidates[candidate.0].seq;
        let reverse_query = dna::revcomp(query);
        let dominated = retained.iter().any(|container| {
            let container_sequence = &candidates[container.0].seq;
            let query_native_sources = native_source_counts.get(&candidate.0).copied().unwrap_or(0);
            candidate.2 == 0
                && !nonidentity_materialization_candidates.contains(&candidate.0)
                && query_native_sources <= max_native_sources
                && native_source_counts.get(&container.0).copied().unwrap_or(0)
                    <= query_native_sources
                && candidates[container.0].members.len() <= candidates[candidate.0].members.len()
                && container_sequence.len() >= query.len()
                && (contains(container_sequence, query)
                    || contains(container_sequence, &reverse_query))
                && proper_mate_fragment_pattern_is_subset(
                    fragment_patterns.get(&candidate.0),
                    fragment_patterns.get(&container.0),
                )
        });
        if !dominated {
            retained.push(candidate);
        }
    }
    retained
}

fn proper_mate_fragment_pattern_is_subset(
    query: Option<&Vec<u64>>,
    container: Option<&Vec<u64>>,
) -> bool {
    let (Some(query), Some(container)) = (query, container) else {
        return false;
    };
    if query.len() != container.len() || query.len() < 2 {
        return false;
    }
    let query_classes = &query[..query.len() - 1];
    query_classes.iter().any(|word| *word != 0)
        && query_classes
            .iter()
            .zip(&container[..container.len() - 1])
            .all(|(&query, &container)| query & !container == 0)
}

fn proper_mate_fragment_patterns(
    candidate_indices: impl IntoIterator<Item = usize>,
    equivalence_classes: &[ProperMateEquivalenceClass],
) -> HashMap<usize, Vec<u64>> {
    let pattern_words = equivalence_classes.len().div_ceil(64) + 1;
    let mut patterns = candidate_indices
        .into_iter()
        .map(|candidate| (candidate, vec![0_u64; pattern_words]))
        .collect::<HashMap<_, _>>();
    for (class_index, class) in equivalence_classes.iter().enumerate() {
        for &candidate in &class.candidates {
            if let Some(pattern) = patterns.get_mut(&candidate) {
                pattern[class_index / 64] |= 1_u64 << (class_index % 64);
            }
        }
    }
    patterns
}

fn proper_mate_candidate_changes_sequence(
    candidate: &ComponentSpanningPath,
    count: ProperMateSupport,
    foreign_sources: usize,
    incumbent_gene_count: usize,
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    args: &StitchArgs,
) -> bool {
    if !args.component_spanning_singleton_terminal_walk {
        return false;
    }
    let terminal_bubble = foreign_sources == 0
        && candidate.members.len() <= CANONICAL_TERMINAL_BUBBLE_MAX_PATH_RECORDS
        && !canonical_terminal_bubble_variants(
            &candidate.seq,
            solid_read_kmers,
            singleton_read_kmers,
            args.k,
        )
        .is_empty();
    if terminal_bubble {
        return true;
    }
    if candidate.members.len() <= 5
        && canonical_dominant_terminal_completion(&candidate.seq, solid_read_kmers, args.k)
            .is_some()
    {
        return true;
    }
    candidate.members.len() == 4
        && count.raw >= UNSUPPORTED_PREFIX_QUARTET_MIN_PROPER_MATE_SUPPORT
        && (args
            .k
            .saturating_mul(UNSUPPORTED_PREFIX_QUARTET_MIN_SEQUENCE_KMERS)
            ..args
                .k
                .saturating_mul(UNSUPPORTED_PREFIX_QUARTET_MAX_SEQUENCE_KMERS))
            .contains(&candidate.seq.len())
        && incumbent_gene_count <= UNSUPPORTED_PREFIX_QUARTET_MAX_INCUMBENTS
        && canonical_terminal_is_unobserved(
            &candidate.seq,
            true,
            solid_read_kmers,
            singleton_read_kmers,
            args.k,
        )
        && canonical_terminal_is_unobserved(
            &candidate.seq,
            false,
            solid_read_kmers,
            singleton_read_kmers,
            args.k,
        )
}

fn add_component_spanning_proper_mate_candidates(
    mut incumbents: Vec<Record>,
    candidates: &[ComponentSpanningPath],
    support: &[ProperMateSupport],
    equivalence_classes: &[ProperMateEquivalenceClass],
    candidate_genes: &[Option<String>],
    sources: &[Record],
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    args: &StitchArgs,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    let incumbent_gene_counts =
        incumbents
            .iter()
            .fold(BTreeMap::<String, usize>::new(), |mut counts, record| {
                *counts.entry(record.gene.clone()).or_default() += 1;
                counts
            });
    let mut seen_sequences: HashSet<Vec<u8>> = incumbents
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect();
    let mut next_isoform = BTreeMap::<String, usize>::new();
    for record in &incumbents {
        next_isoform
            .entry(record.gene.clone())
            .and_modify(|next| *next = (*next).max(record.isoform + 1))
            .or_insert(record.isoform + 1);
    }
    let source_genes = sources
        .iter()
        .map(|source| (source.name.as_str(), source.gene.as_str()))
        .collect::<HashMap<_, _>>();
    let mut grouped = BTreeMap::<String, Vec<RankedProperMateCandidate>>::new();
    for (index, candidate) in candidates.iter().enumerate() {
        let count = support.get(index).copied().unwrap_or_default();
        if count.raw < args.component_spanning_proper_mate_min_support {
            continue;
        }
        let canonical = canonical_sequence(&candidate.seq);
        if seen_sequences.contains(&canonical) {
            continue;
        }
        let Some(gene) = candidate_genes.get(index).cloned().flatten() else {
            continue;
        };
        let foreign_sources =
            component_spanning_foreign_source_count(candidate, &gene, &source_genes);
        if foreign_sources > args.component_spanning_proper_mate_max_foreign_sources {
            continue;
        }
        grouped
            .entry(gene)
            .or_default()
            .push((index, count, foreign_sources));
    }
    let boundary_genes = grouped
        .iter()
        .filter_map(|(gene, candidates)| {
            candidates
                .iter()
                .any(|candidate| {
                    candidate.2 == args.component_spanning_proper_mate_max_foreign_sources
                })
                .then_some(gene.as_str())
        })
        .collect::<HashSet<_>>();
    let mut covered_kmers = BTreeMap::<String, Vec<u64>>::new();
    for record in &incumbents {
        if boundary_genes.contains(record.gene.as_str()) {
            covered_kmers
                .entry(record.gene.clone())
                .or_default()
                .extend(canonical_kmers_sorted(&record.seq, args.k));
        }
    }
    for kmers in covered_kmers.values_mut() {
        kmers.sort_unstable();
        kmers.dedup();
    }
    stats.proper_mate_groups = grouped.len();
    for available in grouped.values_mut() {
        sort_ranked_proper_mate_candidates(
            available,
            args.component_spanning_proper_mate_rank_mode,
            candidates,
        );
        available.truncate(args.component_spanning_proper_mate_max_paths_per_group);
    }
    let fragment_patterns =
        if args.component_spanning_proper_mate_max_paths_per_fragment_pattern > 0 {
            proper_mate_fragment_patterns(
                grouped
                    .values()
                    .flat_map(|available| available.iter().map(|candidate| candidate.0)),
                equivalence_classes,
            )
        } else {
            HashMap::new()
        };
    let native_source_counts = grouped
        .values()
        .flatten()
        .map(|candidate| {
            let count = candidates[candidate.0]
                .members
                .iter()
                .filter(|member| source_genes.contains_key(member.trim_end_matches(['+', '-'])))
                .count();
            (candidate.0, count)
        })
        .collect::<HashMap<_, _>>();
    for (gene, available) in grouped {
        let incumbent_gene_count = incumbent_gene_counts.get(&gene).copied().unwrap_or(0);
        let nonidentity_materialization_candidates = available
            .iter()
            .filter_map(|&(index, count, foreign_sources)| {
                proper_mate_candidate_changes_sequence(
                    &candidates[index],
                    count,
                    foreign_sources,
                    incumbent_gene_count,
                    solid_read_kmers,
                    singleton_read_kmers,
                    args,
                )
                .then_some(index)
            })
            .collect::<HashSet<_>>();
        let selected = select_ranked_proper_mate_candidates(
            available,
            candidates,
            &fragment_patterns,
            &native_source_counts,
            &nonidentity_materialization_candidates,
            args,
            stats,
        );
        for (index, count, foreign_sources) in selected {
            let candidate = &candidates[index];
            let source_path_metadata =
                component_spanning_native_source_path(candidate, &source_genes)
                    .map(|path| format!(" proper_mate_source_path={path}"))
                    .unwrap_or_default();
            let eligible = foreign_sources == 0
                && candidate.members.len() <= CANONICAL_TERMINAL_BUBBLE_MAX_PATH_RECORDS
                && args.component_spanning_singleton_terminal_walk;
            let variants = if eligible {
                canonical_terminal_bubble_variants(
                    &candidate.seq,
                    solid_read_kmers,
                    singleton_read_kmers,
                    args.k,
                )
            } else {
                Vec::new()
            };
            let terminal_bubble = !variants.is_empty();
            let dominant_completion = if !terminal_bubble
                && candidate.members.len() <= 5
                && args.component_spanning_singleton_terminal_walk
            {
                canonical_dominant_terminal_completion(&candidate.seq, solid_read_kmers, args.k)
            } else {
                None
            };
            let dominant_added_bases = dominant_completion
                .as_ref()
                .map(|(_, added)| *added)
                .unwrap_or(0);
            let unsupported_prefix = !terminal_bubble
                && dominant_completion.is_none()
                && args.component_spanning_singleton_terminal_walk
                && candidate.members.len() == 4
                && count.raw >= UNSUPPORTED_PREFIX_QUARTET_MIN_PROPER_MATE_SUPPORT
                && (args
                    .k
                    .saturating_mul(UNSUPPORTED_PREFIX_QUARTET_MIN_SEQUENCE_KMERS)
                    ..args
                        .k
                        .saturating_mul(UNSUPPORTED_PREFIX_QUARTET_MAX_SEQUENCE_KMERS))
                    .contains(&candidate.seq.len())
                && incumbent_gene_counts.get(&gene).copied().unwrap_or(0)
                    <= UNSUPPORTED_PREFIX_QUARTET_MAX_INCUMBENTS
                && canonical_terminal_is_unobserved(
                    &candidate.seq,
                    true,
                    solid_read_kmers,
                    singleton_read_kmers,
                    args.k,
                )
                && canonical_terminal_is_unobserved(
                    &candidate.seq,
                    false,
                    solid_read_kmers,
                    singleton_read_kmers,
                    args.k,
                );
            let sequences = if terminal_bubble {
                variants
            } else if let Some((completed, _)) = dominant_completion {
                vec![completed]
            } else if unsupported_prefix {
                unsupported_prefix_quartet(&candidate.seq)
            } else {
                vec![candidate.seq.clone()]
            };
            for (variant_index, seq) in sequences.into_iter().enumerate() {
                let gene_kmers = covered_kmers.get_mut(&gene);
                let sequence_kmers = gene_kmers
                    .is_some()
                    .then(|| canonical_kmers_sorted(&seq, args.k));
                if let Some(sequence_kmers) = &sequence_kmers {
                    if !proper_mate_boundary_has_novelty(
                        foreign_sources,
                        args.component_spanning_proper_mate_max_foreign_sources,
                        args.component_spanning_proper_mate_boundary_min_novel_kmers,
                        sequence_kmers,
                        gene_kmers.as_ref().map(|kmers| kmers.as_slice()),
                    ) {
                        continue;
                    }
                }
                let canonical = canonical_sequence(&seq);
                if !seen_sequences.insert(canonical) {
                    continue;
                }
                if let (Some(gene_kmers), Some(sequence_kmers)) = (gene_kmers, sequence_kmers) {
                    merge_sorted_unique(gene_kmers, &sequence_kmers);
                }
                let isoform = *next_isoform.entry(gene.clone()).or_insert(1);
                *next_isoform
                    .get_mut(&gene)
                    .expect("proper-mate gene inserted") += 1;
                let name = format!("{gene}_i{isoform}");
                let rank_metadata = if args.component_spanning_proper_mate_rank_mode
                    != ProperMateRankMode::Raw
                    || args.component_spanning_proper_mate_multi_terminal_containment_min_containers
                        > 0
                    || args.component_spanning_proper_mate_multi_internal_containment_min_containers
                        > 0
                    || args.component_spanning_proper_mate_path_kmer_dominance_min_coverers > 0
                {
                    format!(
                        " proper_mate_unique_support={} proper_mate_fractional_support={}",
                        count.unique, count.fractional
                    )
                } else {
                    String::new()
                };
                incumbents.push(Record {
                    name: name.clone(),
                    header: format!(
                        "{name} component_spanning_proper_mate_selected=1 proper_mate_support={}{} \
                         proper_mate_candidate_index={}{} \
                         original_candidate={}_candidate{}{}",
                        count.raw,
                        rank_metadata,
                        index,
                        source_path_metadata,
                        candidate.component,
                        index + 1,
                        if terminal_bubble {
                            format!(
                                " component_spanning_terminal_bubble_variant=1 \
                                 terminal_bubble_variant_index={}",
                                variant_index + 1
                            )
                        } else if dominant_added_bases > 0 {
                            format!(
                                " component_spanning_dominant_terminal_extension=1 \
                                dominant_terminal_added_bases={dominant_added_bases}"
                            )
                        } else if unsupported_prefix {
                            format!(
                                " component_spanning_unsupported_prefix_quartet=1 \
                                 unsupported_prefix_variant_index={}",
                                variant_index + 1
                            )
                        } else {
                            String::new()
                        }
                    ),
                    seq,
                    gene: gene.clone(),
                    component: candidate.component.clone(),
                    isoform,
                });
                stats.proper_mate_selected_candidates += 1;
            }
        }
    }
    let incumbents = compact_proper_mate_terminal_signatures(
        incumbents,
        args.component_spanning_proper_mate_terminal_signature_anchor_bases,
        args.component_spanning_proper_mate_max_paths_per_terminal_signature,
        stats,
    );
    let incumbents = compact_support_dominated_proper_mate_terminal_containments(
        incumbents,
        args.component_spanning_proper_mate_terminal_containment_min_support_ratio,
        stats,
    );
    let incumbents = compact_fractionally_dominated_proper_mate_terminal_containments(
        incumbents,
        args.component_spanning_proper_mate_multi_terminal_containment_min_containers,
        args.component_spanning_proper_mate_multi_terminal_containment_min_raw_support_percent,
        args.component_spanning_proper_mate_multi_terminal_containment_min_fractional_support_percent,
        stats,
    );
    let incumbents = compact_fractionally_dominated_proper_mate_internal_containments(
        incumbents,
        args.component_spanning_proper_mate_multi_internal_containment_min_containers,
        args.component_spanning_proper_mate_multi_internal_containment_min_raw_support_percent,
        args.component_spanning_proper_mate_multi_internal_containment_min_fractional_support_percent,
        stats,
    );
    let incumbents = compact_proper_mate_path_kmer_dominance(
        incumbents,
        args.component_spanning_proper_mate_path_kmer_dominance_min_coverers,
        args.component_spanning_proper_mate_path_kmer_dominance_min_raw_support_percent,
        args.component_spanning_proper_mate_path_kmer_dominance_min_fractional_support_percent,
        args.k,
        stats,
    );
    compact_fragment_equivalent_proper_mate_containments(
        incumbents,
        equivalence_classes,
        args.component_spanning_proper_mate_fragment_equivalent_containment_min_coverers,
        args.component_spanning_proper_mate_fragment_equivalent_containment_min_raw_support_percent,
        args.component_spanning_proper_mate_fragment_equivalent_containment_min_fractional_support_percent,
        args.component_spanning_proper_mate_fragment_equivalent_containment_max_coverer_added_bases,
        args.component_spanning_proper_mate_fragment_equivalent_containment_max_residual_pair_support,
        stats,
    )
}

fn preserve_additive_records(
    mut baseline: Vec<Record>,
    selected: Vec<Record>,
    min_fractional_support: u64,
    max_source_records: usize,
) -> (Vec<Record>, usize, usize) {
    let mut seen = baseline
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect::<HashSet<_>>();
    let mut added = 0_usize;
    let mut filtered = 0_usize;
    for record in selected {
        if seen.contains(&canonical_sequence(&record.seq)) {
            continue;
        }
        let is_proper_mate = record
            .header
            .contains("component_spanning_proper_mate_selected=1");
        let fractional_support = header_u64(&record.header, "proper_mate_fractional_support");
        let source_records = header_value(&record.header, "proper_mate_source_path")
            .map(|path| path.split(',').count())
            .unwrap_or(0);
        if is_proper_mate
            && (fractional_support < min_fractional_support
                || (max_source_records > 0 && source_records > max_source_records))
        {
            filtered += 1;
            continue;
        }
        seen.insert(canonical_sequence(&record.seq));
        baseline.push(record);
        added += 1;
    }
    (baseline, added, filtered)
}

fn canonical_proper_mate_source_path(path: &str) -> String {
    let reverse = path
        .split(',')
        .rev()
        .map(|member| {
            member
                .strip_suffix('+')
                .map(|name| format!("{name}-"))
                .or_else(|| member.strip_suffix('-').map(|name| format!("{name}+")))
                .unwrap_or_else(|| member.to_string())
        })
        .collect::<Vec<_>>()
        .join(",");
    path.min(reverse.as_str()).to_string()
}

fn retained_cross_group_candidate_index(record: &Record) -> Option<usize> {
    record
        .header
        .contains("component_spanning_cross_group_rescue=1")
        .then(|| header_value(&record.header, "candidate_index"))
        .flatten()
        .and_then(|value| value.parse::<usize>().ok())
        .and_then(|index| index.checked_sub(1))
}

fn component_spanning_native_source_names(
    candidate: &ComponentSpanningPath,
    source_genes: &HashMap<&str, &str>,
) -> Vec<String> {
    candidate
        .members
        .iter()
        .filter_map(|member| {
            let name = member.trim_end_matches(['+', '-']);
            source_genes.contains_key(name).then(|| name.to_string())
        })
        .collect()
}

fn unique_second_order_singleton_bridge(
    extension: &[u8],
    target: &[u8],
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> Option<(Vec<u8>, usize)> {
    if extension.len() < k || target.len() < k {
        return None;
    }
    let mut node = dna::encode_kmer(&extension[extension.len() - k..])?;
    let target = dna::encode_kmer(&target[..k])?;
    let mut visited = HashSet::<u64>::from([node]);
    let mut bases = Vec::new();
    let mut singleton_edges = 0_usize;
    for _ in 0..CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MAX_BRIDGE_EDGES {
        let choices = canonical_terminal_graph_neighbors(
            node,
            false,
            1,
            solid_read_kmers,
            singleton_read_kmers,
            k,
        );
        if choices.len() != 1 {
            return None;
        }
        let (base, next, support) = choices[0];
        if visited.contains(&next) {
            return None;
        }
        bases.push(base);
        node = next;
        visited.insert(node);
        singleton_edges += usize::from(support == 1);
        if singleton_edges > CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MAX_SINGLETON_EDGES {
            return None;
        }
        if node == target {
            return (bases.len() > k && singleton_edges > 0).then_some((bases, singleton_edges));
        }
    }
    None
}

fn collect_component_spanning_proper_mate_second_order_singleton_rejoins(
    retained_records: &[Record],
    candidates: &[ComponentSpanningPath],
    support: &[ProperMateSupport],
    candidate_genes: &[Option<String>],
    sources: &[Record],
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> (Vec<ProperMateSecondOrderSingletonRejoin>, usize, usize) {
    let source_genes = sources
        .iter()
        .map(|source| (source.name.as_str(), source.gene.as_str()))
        .collect::<HashMap<_, _>>();
    let source_records = sources
        .iter()
        .map(|source| (source.name.as_str(), source))
        .collect::<HashMap<_, _>>();
    let mut retained_containers = retained_records
        .iter()
        .filter_map(retained_cross_group_candidate_index)
        .collect::<Vec<_>>();
    retained_containers.sort_unstable();
    retained_containers.dedup();

    let mut extension_candidates = 0_usize;
    let mut eligible_pairs = 0_usize;
    let mut rejoins = Vec::<ProperMateSecondOrderSingletonRejoin>::new();
    for (extension_index, extension) in candidates.iter().enumerate() {
        let extension_support = support.get(extension_index).copied().unwrap_or_default();
        if extension_support.raw
            < CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_EXTENSION_RAW_SUPPORT
        {
            continue;
        }
        let Some(extension_gene) = candidate_genes
            .get(extension_index)
            .and_then(Option::as_deref)
        else {
            continue;
        };
        if component_spanning_foreign_source_count(extension, extension_gene, &source_genes) > 0 {
            continue;
        }
        let extension_sources = component_spanning_native_source_names(extension, &source_genes);
        if extension_sources.len()
            != CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_EXTENSION_SOURCE_RECORDS
        {
            continue;
        }
        let Some(source) = source_records.get(extension_sources[0].as_str()).copied() else {
            continue;
        };
        extension_candidates += 1;

        for &container_index in &retained_containers {
            let Some(container) = candidates.get(container_index) else {
                continue;
            };
            if extension.component != container.component {
                continue;
            }
            let Some(container_gene) = candidate_genes
                .get(container_index)
                .and_then(Option::as_deref)
            else {
                continue;
            };
            if extension_gene != container_gene {
                continue;
            }
            let container_support = support.get(container_index).copied().unwrap_or_default();
            if container_support.raw
                < CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_CONTAINER_RAW_SUPPORT
                || container_support.raw
                    < extension_support.raw.saturating_mul(
                        CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_CONTAINER_SUPPORT_RATIO,
                    )
            {
                continue;
            }
            if component_spanning_foreign_source_count(container, container_gene, &source_genes)
                != CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_CONTAINER_FOREIGN_SOURCE_RECORDS
            {
                continue;
            }
            let container_sources =
                component_spanning_native_source_names(container, &source_genes);
            if container_sources.len()
                != CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_CONTAINER_SOURCE_RECORDS
                || !container_sources.contains(&extension_sources[0])
            {
                continue;
            }
            eligible_pairs += 1;

            let source_orientations = [source.seq.clone(), dna::revcomp(&source.seq)];
            let extension_orientations = [extension.seq.clone(), dna::revcomp(&extension.seq)];
            let container_orientations = [container.seq.clone(), dna::revcomp(&container.seq)];
            for source_seq in &source_orientations {
                for extension_seq in &extension_orientations {
                    if source_seq.len() > extension_seq.len() {
                        continue;
                    }
                    for source_start in 0..=extension_seq.len() - source_seq.len() {
                        if extension_seq[source_start..source_start + source_seq.len()]
                            != source_seq[..]
                        {
                            continue;
                        }
                        for container_seq in &container_orientations {
                            if !container_seq.starts_with(source_seq) {
                                continue;
                            }
                            let mut shared = source_seq.len();
                            while shared < container_seq.len()
                                && source_start + shared < extension_seq.len()
                                && container_seq[shared] == extension_seq[source_start + shared]
                            {
                                shared += 1;
                            }
                            let extension_bases =
                                extension_seq.len().saturating_sub(source_start + shared);
                            if shared
                                < CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_SHARED_TERMINAL_BASES
                                || extension_bases
                                    < CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_EXTENSION_BASES
                                || container_seq.len().saturating_sub(shared)
                                    < CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_CONTAINER_REMAINDER_BASES
                            {
                                continue;
                            }
                            let container_remainder = &container_seq[shared..];
                            let Some((bridge, singleton_edges)) =
                                unique_second_order_singleton_bridge(
                                    extension_seq,
                                    container_remainder,
                                    solid_read_kmers,
                                    singleton_read_kmers,
                                    k,
                                )
                            else {
                                continue;
                            };
                            let mut seq = Vec::with_capacity(
                                extension_seq.len()
                                    + bridge.len()
                                    + container_remainder.len().saturating_sub(k),
                            );
                            seq.extend_from_slice(extension_seq);
                            seq.extend_from_slice(&bridge);
                            seq.extend_from_slice(&container_remainder[k..]);
                            rejoins.push(ProperMateSecondOrderSingletonRejoin {
                                extension_candidate: extension_index,
                                container_candidate: container_index,
                                extension_raw_support: extension_support.raw,
                                container_raw_support: container_support.raw,
                                seq,
                                shared_terminal_bases: shared,
                                extension_bases,
                                bridge_edges: bridge.len(),
                                singleton_edges,
                            });
                        }
                    }
                }
            }
        }
    }
    rejoins.sort_by(|left, right| {
        left.container_candidate
            .cmp(&right.container_candidate)
            .then_with(|| right.shared_terminal_bases.cmp(&left.shared_terminal_bases))
            .then_with(|| right.extension_bases.cmp(&left.extension_bases))
            .then_with(|| left.singleton_edges.cmp(&right.singleton_edges))
            .then_with(|| left.bridge_edges.cmp(&right.bridge_edges))
            .then_with(|| left.extension_candidate.cmp(&right.extension_candidate))
            .then_with(|| left.seq.cmp(&right.seq))
    });
    let mut seen_containers = HashSet::<usize>::new();
    let mut seen_sequences = HashSet::<Vec<u8>>::new();
    rejoins.retain(|rejoin| {
        seen_containers.insert(rejoin.container_candidate)
            && seen_sequences.insert(canonical_sequence(&rejoin.seq))
    });
    (rejoins, extension_candidates, eligible_pairs)
}

fn append_component_spanning_proper_mate_second_order_singleton_rejoins(
    mut records: Vec<Record>,
    rejoins: &[ProperMateSecondOrderSingletonRejoin],
) -> (Vec<Record>, usize, usize) {
    let mut next_isoform = BTreeMap::<String, usize>::new();
    let mut seen = records
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect::<HashSet<_>>();
    for record in &records {
        next_isoform
            .entry(record.gene.clone())
            .and_modify(|next| *next = (*next).max(record.isoform + 1))
            .or_insert(record.isoform + 1);
    }
    let mut appended = Vec::new();
    let mut redundant_filtered = 0_usize;
    for rejoin in rejoins {
        let Some(parent) = records
            .iter()
            .filter(|record| {
                retained_cross_group_candidate_index(record) == Some(rejoin.container_candidate)
            })
            .max_by(|left, right| {
                left.seq
                    .len()
                    .cmp(&right.seq.len())
                    .then_with(|| right.name.cmp(&left.name))
            })
            .cloned()
        else {
            continue;
        };
        let reverse = dna::revcomp(&rejoin.seq);
        if records
            .iter()
            .any(|record| contains(&record.seq, &rejoin.seq) || contains(&record.seq, &reverse))
            || !seen.insert(canonical_sequence(&rejoin.seq))
        {
            redundant_filtered += 1;
            continue;
        }
        let isoform = *next_isoform.entry(parent.gene.clone()).or_insert(1);
        *next_isoform
            .get_mut(&parent.gene)
            .expect("second-order rejoin gene inserted") += 1;
        let name = format!("{}_i{isoform}", parent.gene);
        appended.push(Record {
            name: name.clone(),
            header: format!(
                "{name} component_spanning_proper_mate_second_order_singleton_rejoin=1 \
                 extension_candidate_index={} container_candidate_index={} \
                 extension_raw_support={} container_raw_support={} \
                 shared_terminal_bases={} extension_bases={} bridge_edges={} \
                 singleton_edges={} original_record={}",
                rejoin.extension_candidate,
                rejoin.container_candidate,
                rejoin.extension_raw_support,
                rejoin.container_raw_support,
                rejoin.shared_terminal_bases,
                rejoin.extension_bases,
                rejoin.bridge_edges,
                rejoin.singleton_edges,
                parent.name,
            ),
            seq: rejoin.seq.clone(),
            gene: parent.gene,
            component: parent.component,
            isoform,
        });
    }
    let added = appended.len();
    records.extend(appended);
    (records, added, redundant_filtered)
}

fn oriented_terminal_container(candidate: &[u8], record: &[u8]) -> Option<(Vec<u8>, usize, usize)> {
    if record.is_empty() || record.len() > candidate.len() {
        return None;
    }
    let mut matches = Vec::<(usize, usize, Vec<u8>)>::new();
    for oriented in [candidate.to_vec(), dna::revcomp(candidate)] {
        for start in oriented
            .windows(record.len())
            .enumerate()
            .filter_map(|(start, window)| (window == record).then_some(start))
        {
            let suffix = oriented.len() - start - record.len();
            matches.push((start, suffix, oriented.clone()));
        }
    }
    matches
        .into_iter()
        .min_by(|left, right| {
            left.0
                .min(left.1)
                .cmp(&right.0.min(right.1))
                .then_with(|| left.0.cmp(&right.0))
                .then_with(|| left.2.cmp(&right.2))
        })
        .map(|(prefix, suffix, seq)| (seq, prefix, suffix))
}

fn final_candidate_terminal_replacement_order(
    left: &FinalCandidateTerminalReplacement,
    right: &FinalCandidateTerminalReplacement,
) -> Ordering {
    left.seq
        .len()
        .cmp(&right.seq.len())
        .then_with(|| left.unique_support.cmp(&right.unique_support))
        .then_with(|| left.fractional_support.cmp(&right.fractional_support))
        .then_with(|| left.raw_support.cmp(&right.raw_support))
        .then_with(|| right.candidate_index.cmp(&left.candidate_index))
        .then_with(|| left.seq.cmp(&right.seq))
}

fn replace_final_candidate_terminal_containers(
    mut records: Vec<Record>,
    candidates: &[ComponentSpanningPath],
    support: &[ProperMateSupport],
    candidate_genes: &[Option<String>],
    sources: &[Record],
) -> (Vec<Record>, usize, usize, usize, usize, usize) {
    let source_genes = sources
        .iter()
        .map(|source| (source.name.as_str(), source.gene.as_str()))
        .collect::<HashMap<_, _>>();
    let mut records_by_gene = BTreeMap::<String, Vec<usize>>::new();
    for (index, record) in records.iter().enumerate() {
        records_by_gene
            .entry(record.gene.clone())
            .or_default()
            .push(index);
    }

    let mut eligible_candidates = 0_usize;
    let mut selected = BTreeMap::<String, FinalCandidateTerminalReplacement>::new();
    for (candidate_index, candidate) in candidates.iter().enumerate() {
        let candidate_support = support.get(candidate_index).copied().unwrap_or_default();
        if candidate_support.raw < CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MIN_RAW_SUPPORT {
            continue;
        }
        let Some(gene) = candidate_genes
            .get(candidate_index)
            .and_then(Option::as_deref)
        else {
            continue;
        };
        if component_spanning_foreign_source_count(candidate, gene, &source_genes) != 0 {
            continue;
        }
        if !candidate.members.iter().any(|member| {
            source_genes
                .get(member.trim_end_matches(['+', '-']))
                .is_some_and(|source_gene| *source_gene == gene)
        }) {
            continue;
        }
        let Some(gene_records) = records_by_gene.get(gene) else {
            continue;
        };
        let longest = gene_records
            .iter()
            .map(|&index| records[index].seq.len())
            .max()
            .unwrap_or(0);
        if longest < CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MIN_ANCHOR_BASES {
            continue;
        }
        let Some((record_index, seq, prefix_bases, suffix_bases)) = gene_records
            .iter()
            .filter(|&&index| {
                records[index].seq.len() == longest
                    && records[index].component == candidate.component
            })
            .filter_map(|&index| {
                oriented_terminal_container(&candidate.seq, &records[index].seq)
                    .map(|(seq, prefix, suffix)| (index, seq, prefix, suffix))
            })
            .max_by(|left, right| records[left.0].name.cmp(&records[right.0].name))
        else {
            continue;
        };
        let added_bases = seq.len().saturating_sub(longest);
        if !(CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MIN_ADDED_BASES
            ..=CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MAX_ADDED_BASES)
            .contains(&added_bases)
            || prefix_bases.min(suffix_bases)
                > CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MAX_SECONDARY_OVERHANG_BASES
        {
            continue;
        }
        eligible_candidates += 1;
        let proposal = FinalCandidateTerminalReplacement {
            candidate_index,
            record_index,
            raw_support: candidate_support.raw,
            unique_support: candidate_support.unique,
            fractional_support: candidate_support.fractional,
            seq,
            prefix_bases,
            suffix_bases,
        };
        match selected.get_mut(gene) {
            Some(current)
                if final_candidate_terminal_replacement_order(&proposal, current)
                    == Ordering::Greater =>
            {
                *current = proposal;
            }
            None => {
                selected.insert(gene.to_string(), proposal);
            }
            _ => {}
        }
    }

    let mut replacements = selected.into_values().collect::<Vec<_>>();
    replacements.sort_by_key(|replacement| replacement.record_index);
    let mut replaced = 0_usize;
    let mut redundant_filtered = 0_usize;
    let mut prefix_bases = 0_usize;
    let mut suffix_bases = 0_usize;
    for replacement in replacements {
        let canonical = canonical_sequence(&replacement.seq);
        if records.iter().enumerate().any(|(index, record)| {
            index != replacement.record_index && canonical_sequence(&record.seq) == canonical
        }) {
            redundant_filtered += 1;
            continue;
        }
        let record = &mut records[replacement.record_index];
        record.header.push_str(&format!(
            " component_spanning_final_candidate_terminal_replacement=1 \
             terminal_replacement_candidate_index={} proper_mate_support={} \
             proper_mate_unique_support={} proper_mate_fractional_support={} \
             anchor_bases={} added_bases={} prefix_bases={} suffix_bases={} \
             original_record={}",
            replacement.candidate_index + 1,
            replacement.raw_support,
            replacement.unique_support,
            replacement.fractional_support,
            record.seq.len(),
            replacement.seq.len() - record.seq.len(),
            replacement.prefix_bases,
            replacement.suffix_bases,
            record.name,
        ));
        record.seq = replacement.seq;
        replaced += 1;
        prefix_bases += replacement.prefix_bases;
        suffix_bases += replacement.suffix_bases;
    }
    (
        records,
        eligible_candidates,
        replaced,
        redundant_filtered,
        prefix_bases,
        suffix_bases,
    )
}

fn encode_final_read_overhang_anchor(sequence: &[u8]) -> Option<u128> {
    let mut encoded = 0_u128;
    for &base in sequence {
        let bits = match base.to_ascii_uppercase() {
            b'A' => 0_u128,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => return None,
        };
        encoded = (encoded << 2) | bits;
    }
    Some(encoded)
}

fn build_final_read_overhang_targets(
    records: &[Record],
    reverse_records: &[Vec<u8>],
    eligible: &[usize],
) -> (
    HashMap<u128, Vec<FinalReadOverhangTarget>>,
    HashMap<u128, Vec<FinalReadOverhangTarget>>,
) {
    let anchor = CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES;
    let mut read_prefix_targets = HashMap::<u128, Vec<FinalReadOverhangTarget>>::new();
    let mut read_suffix_targets = HashMap::<u128, Vec<FinalReadOverhangTarget>>::new();
    for &record_index in eligible {
        for (sequence, reverse) in [
            (records[record_index].seq.as_slice(), false),
            (reverse_records[record_index].as_slice(), true),
        ] {
            if reverse && sequence == records[record_index].seq {
                continue;
            }
            let max_overlap = sequence
                .len()
                .min(CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_OVERLAP_BASES);
            for overlap in anchor..=max_overlap {
                if let Some(key) =
                    encode_final_read_overhang_anchor(&sequence[overlap - anchor..overlap])
                {
                    read_suffix_targets
                        .entry(key)
                        .or_default()
                        .push(FinalReadOverhangTarget {
                            record_index,
                            overlap,
                            reverse,
                        });
                }
                let start = sequence.len() - overlap;
                if let Some(key) =
                    encode_final_read_overhang_anchor(&sequence[start..start + anchor])
                {
                    read_prefix_targets
                        .entry(key)
                        .or_default()
                        .push(FinalReadOverhangTarget {
                            record_index,
                            overlap,
                            reverse,
                        });
                }
            }
        }
    }
    (read_prefix_targets, read_suffix_targets)
}

fn collect_final_read_overhangs_from_sequence(
    sequence: &[u8],
    mate: Option<&[u8]>,
    context: &FinalReadOverhangCollectionContext<'_>,
    candidates: &mut [FinalReadOverhangCandidates],
) {
    let anchor = CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES;
    if sequence.len() <= anchor
        || sequence
            .iter()
            .any(|base| !matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
    {
        return;
    }
    let Some(prefix_key) = encode_final_read_overhang_anchor(&sequence[..anchor]) else {
        return;
    };
    let Some(suffix_key) = encode_final_read_overhang_anchor(&sequence[sequence.len() - anchor..])
    else {
        return;
    };
    if let Some(targets) = context.read_prefix_targets.get(&prefix_key) {
        for target in targets {
            if sequence.len() <= target.overlap {
                continue;
            }
            let record = if target.reverse {
                &context.reverse_records[target.record_index]
            } else {
                &context.records[target.record_index].seq
            };
            if sequence[..target.overlap] != record[record.len() - target.overlap..] {
                continue;
            }
            let mut extension = sequence[target.overlap..].to_vec();
            if target.reverse {
                extension = dna::revcomp(&extension);
            }
            let mate_source_supported = mate.is_some_and(|mate| {
                final_read_overhang_mate_shares_source_kmer(
                    mate,
                    context.source_kmers[target.record_index].as_ref(),
                    context.k,
                )
            });
            let side = if target.reverse {
                &mut candidates[target.record_index].prefix
            } else {
                &mut candidates[target.record_index].suffix
            };
            let evidence = side
                .entry(target.overlap)
                .or_default()
                .entry(extension)
                .or_default();
            evidence.support = evidence.support.saturating_add(1);
            if mate_source_supported {
                evidence.mate_source_support = evidence.mate_source_support.saturating_add(1);
            }
        }
    }
    if let Some(targets) = context.read_suffix_targets.get(&suffix_key) {
        for target in targets {
            if sequence.len() <= target.overlap {
                continue;
            }
            let record = if target.reverse {
                &context.reverse_records[target.record_index]
            } else {
                &context.records[target.record_index].seq
            };
            if sequence[sequence.len() - target.overlap..] != record[..target.overlap] {
                continue;
            }
            let mut extension = sequence[..sequence.len() - target.overlap].to_vec();
            if target.reverse {
                extension = dna::revcomp(&extension);
            }
            let mate_source_supported = mate.is_some_and(|mate| {
                final_read_overhang_mate_shares_source_kmer(
                    mate,
                    context.source_kmers[target.record_index].as_ref(),
                    context.k,
                )
            });
            let side = if target.reverse {
                &mut candidates[target.record_index].suffix
            } else {
                &mut candidates[target.record_index].prefix
            };
            let evidence = side
                .entry(target.overlap)
                .or_default()
                .entry(extension)
                .or_default();
            evidence.support = evidence.support.saturating_add(1);
            if mate_source_supported {
                evidence.mate_source_support = evidence.mate_source_support.saturating_add(1);
            }
        }
    }
}

fn final_read_overhang_mate_shares_source_kmer(
    mate: &[u8],
    source_kmers: Option<&HashSet<u64>>,
    k: usize,
) -> bool {
    let Some(source_kmers) = source_kmers else {
        return false;
    };
    mate.windows(k).any(|window| {
        dna::encode_kmer(window)
            .map(|encoded| canonical_kmer_code(encoded, k))
            .is_some_and(|encoded| source_kmers.contains(&encoded))
    })
}

fn final_read_overhang_source_kmers(sequence: &[u8], k: usize) -> HashSet<u64> {
    let mut kmers = HashSet::with_capacity(sequence.len().saturating_sub(k).saturating_add(1));
    for encoded in sequence.windows(k).filter_map(dna::encode_kmer) {
        kmers.insert(canonical_kmer_code(encoded, k));
    }
    kmers
}

fn collect_final_read_overhangs_from_path(
    path: &Path,
    reverse: bool,
    context: &FinalReadOverhangCollectionContext<'_>,
    candidates: &mut [FinalReadOverhangCandidates],
) -> Result<()> {
    let mut reader = FastxReader::from_path(path)?;
    let mut sequence = Vec::new();
    while reader.next_sequence_into(&mut sequence)? {
        sequence.make_ascii_uppercase();
        if reverse {
            let oriented = dna::revcomp(&sequence);
            collect_final_read_overhangs_from_sequence(&oriented, None, context, candidates);
        } else {
            collect_final_read_overhangs_from_sequence(&sequence, None, context, candidates);
        }
    }
    Ok(())
}

fn collect_final_read_overhangs_from_paired_paths(
    left_path: &Path,
    right_path: &Path,
    revcomp_left: bool,
    revcomp_right: bool,
    context: &FinalReadOverhangCollectionContext<'_>,
    candidates: &mut [FinalReadOverhangCandidates],
) -> Result<()> {
    let mut left_reader = FastxReader::from_path(left_path)?;
    let mut right_reader = FastxReader::from_path(right_path)?;
    let mut left = Vec::new();
    let mut right = Vec::new();
    loop {
        let has_left = left_reader.next_sequence_into(&mut left)?;
        let has_right = right_reader.next_sequence_into(&mut right)?;
        if !has_left && !has_right {
            break;
        }
        if has_left {
            left.make_ascii_uppercase();
        }
        if has_right {
            right.make_ascii_uppercase();
        }
        if has_left {
            let oriented = revcomp_left.then(|| dna::revcomp(&left));
            collect_final_read_overhangs_from_sequence(
                oriented.as_deref().unwrap_or(&left),
                has_right.then_some(right.as_slice()),
                context,
                candidates,
            );
        }
        if has_right {
            let oriented = revcomp_right.then(|| dna::revcomp(&right));
            collect_final_read_overhangs_from_sequence(
                oriented.as_deref().unwrap_or(&right),
                has_left.then_some(left.as_slice()),
                context,
                candidates,
            );
        }
    }
    Ok(())
}

fn build_final_long_prefix_phased_overhang_targets(
    records: &[Record],
    eligible: &[usize],
) -> HashMap<u128, FinalLongPrefixPhasedOverhangTargets> {
    let anchor = CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES;
    let mut targets = HashMap::<u128, FinalLongPrefixPhasedOverhangTargets>::new();
    for &record_index in eligible {
        let sequence = &records[record_index].seq;
        if sequence.len() < anchor {
            continue;
        }
        let reverse_sequence = dna::revcomp(sequence);
        for (oriented, reverse) in [
            (sequence.as_slice(), false),
            (reverse_sequence.as_slice(), true),
        ] {
            if reverse && oriented == sequence {
                continue;
            }
            let target = FinalLongPrefixPhasedOverhangTarget {
                record_index,
                reverse,
            };
            if let Some(key) = encode_final_read_overhang_anchor(&oriented[..anchor]) {
                targets.entry(key).or_default().prefix.push(target);
            }
            if let Some(key) =
                encode_final_read_overhang_anchor(&oriented[oriented.len() - anchor..])
            {
                targets.entry(key).or_default().suffix.push(target);
            }
        }
    }
    targets
}

fn final_long_prefix_phased_overhang_mate_shares_source_kmer(
    mate: &[u8],
    record_index: usize,
    context: &FinalLongPrefixPhasedOverhangCollectionContext<'_>,
) -> bool {
    let source_kmers = context.source_kmers[record_index].get_or_init(|| {
        final_read_overhang_source_kmers(&context.records[record_index].seq, context.k)
    });
    final_read_overhang_mate_shares_source_kmer(mate, Some(source_kmers), context.k)
}

fn collect_final_long_prefix_phased_overhangs_from_sequence(
    sequence: &[u8],
    mate: Option<&[u8]>,
    context: &FinalLongPrefixPhasedOverhangCollectionContext<'_>,
    candidates: &mut [FinalReadOverhangCandidates],
) {
    let anchor = CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES;
    if sequence.len() <= anchor
        || sequence
            .iter()
            .any(|base| !matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
    {
        return;
    }
    let Some(mut key) = encode_final_read_overhang_anchor(&sequence[..anchor]) else {
        return;
    };
    let mask = (1_u128 << (anchor * 2)) - 1;
    let mut first_prefix_offsets = Vec::<(u128, usize)>::new();
    let mut last_suffix_offsets = Vec::<(u128, usize)>::new();
    for offset in 0..=sequence.len() - anchor {
        if let Some(targets) = context.targets.get(&key) {
            if !targets.prefix.is_empty()
                && !first_prefix_offsets
                    .iter()
                    .any(|(matched, _)| *matched == key)
            {
                first_prefix_offsets.push((key, offset));
            }
            if !targets.suffix.is_empty() {
                if let Some((_, matched_offset)) = last_suffix_offsets
                    .iter_mut()
                    .find(|(matched, _)| *matched == key)
                {
                    *matched_offset = offset;
                } else {
                    last_suffix_offsets.push((key, offset));
                }
            }
        }
        if offset + anchor < sequence.len() {
            let bits = match sequence[offset + anchor].to_ascii_uppercase() {
                b'A' => 0_u128,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => unreachable!("non-DNA read was rejected above"),
            };
            key = ((key << 2) | bits) & mask;
        }
    }

    for (key, offset) in first_prefix_offsets {
        if offset == 0 {
            continue;
        }
        let extension_start =
            offset.saturating_sub(FINAL_LONG_PREFIX_PHASED_OVERHANG_MAX_ADDED_BASES);
        let extension = sequence[extension_start..offset].to_vec();
        for target in context.targets[&key].prefix.iter().copied() {
            let record_index = target.record_index;
            let mate_source_supported = mate.is_some_and(|mate| {
                final_long_prefix_phased_overhang_mate_shares_source_kmer(
                    mate,
                    record_index,
                    context,
                )
            });
            let oriented_extension = if target.reverse {
                dna::revcomp(&extension)
            } else {
                extension.clone()
            };
            let side = if target.reverse {
                &mut candidates[record_index].suffix
            } else {
                &mut candidates[record_index].prefix
            };
            let evidence = side
                .entry(anchor)
                .or_default()
                .entry(oriented_extension)
                .or_default();
            evidence.support = evidence.support.saturating_add(1);
            if mate_source_supported {
                evidence.mate_source_support = evidence.mate_source_support.saturating_add(1);
            }
        }
    }
    for (key, offset) in last_suffix_offsets {
        let extension_start = offset + anchor;
        if extension_start >= sequence.len() {
            continue;
        }
        let extension_end = sequence
            .len()
            .min(extension_start + FINAL_LONG_PREFIX_PHASED_OVERHANG_MAX_ADDED_BASES);
        let extension = sequence[extension_start..extension_end].to_vec();
        for target in context.targets[&key].suffix.iter().copied() {
            let record_index = target.record_index;
            let mate_source_supported = mate.is_some_and(|mate| {
                final_long_prefix_phased_overhang_mate_shares_source_kmer(
                    mate,
                    record_index,
                    context,
                )
            });
            let oriented_extension = if target.reverse {
                dna::revcomp(&extension)
            } else {
                extension.clone()
            };
            let side = if target.reverse {
                &mut candidates[record_index].prefix
            } else {
                &mut candidates[record_index].suffix
            };
            let evidence = side
                .entry(anchor)
                .or_default()
                .entry(oriented_extension)
                .or_default();
            evidence.support = evidence.support.saturating_add(1);
            if mate_source_supported {
                evidence.mate_source_support = evidence.mate_source_support.saturating_add(1);
            }
        }
    }
}

fn collect_final_long_prefix_phased_overhangs_from_paired_paths(
    left_path: &Path,
    right_path: &Path,
    revcomp_left: bool,
    revcomp_right: bool,
    context: &FinalLongPrefixPhasedOverhangCollectionContext<'_>,
    candidates: &mut [FinalReadOverhangCandidates],
) -> Result<()> {
    let mut left_reader = FastxReader::from_path(left_path)?;
    let mut right_reader = FastxReader::from_path(right_path)?;
    let mut left = Vec::new();
    let mut right = Vec::new();
    loop {
        let has_left = left_reader.next_sequence_into(&mut left)?;
        let has_right = right_reader.next_sequence_into(&mut right)?;
        if !has_left && !has_right {
            break;
        }
        if has_left {
            left.make_ascii_uppercase();
        }
        if has_right {
            right.make_ascii_uppercase();
        }
        if has_left {
            let oriented = revcomp_left.then(|| dna::revcomp(&left));
            collect_final_long_prefix_phased_overhangs_from_sequence(
                oriented.as_deref().unwrap_or(&left),
                has_right.then_some(right.as_slice()),
                context,
                candidates,
            );
        }
        if has_right {
            let oriented = revcomp_right.then(|| dna::revcomp(&right));
            collect_final_long_prefix_phased_overhangs_from_sequence(
                oriented.as_deref().unwrap_or(&right),
                has_left.then_some(left.as_slice()),
                context,
                candidates,
            );
        }
    }
    Ok(())
}

fn collect_final_long_prefix_phased_overhang_candidates(
    records: &[Record],
    eligible: &[usize],
    left: &Path,
    right: &Path,
    revcomp_left: bool,
    revcomp_right: bool,
    k: usize,
) -> Result<Vec<FinalReadOverhangCandidates>> {
    let targets = build_final_long_prefix_phased_overhang_targets(records, eligible);
    let source_kmers = (0..records.len())
        .map(|_| OnceCell::<HashSet<u64>>::new())
        .collect::<Vec<_>>();
    let mut candidates = (0..records.len())
        .map(|_| FinalReadOverhangCandidates::default())
        .collect::<Vec<_>>();
    let context = FinalLongPrefixPhasedOverhangCollectionContext {
        targets: &targets,
        records,
        source_kmers: &source_kmers,
        k,
    };
    collect_final_long_prefix_phased_overhangs_from_paired_paths(
        left,
        right,
        revcomp_left,
        revcomp_right,
        &context,
        &mut candidates,
    )?;
    Ok(candidates)
}

fn final_proper_mate_unique_phased_overhang_source_matches_gene(record: &Record) -> bool {
    let Some(source_path) = header_value(&record.header, "proper_mate_source_path") else {
        return false;
    };
    let unoriented = source_path
        .strip_suffix('+')
        .or_else(|| source_path.strip_suffix('-'))
        .unwrap_or(source_path);
    unoriented
        .strip_prefix(&record.gene)
        .and_then(|suffix| suffix.strip_prefix("_i"))
        .is_some_and(|isoform| {
            !isoform.is_empty() && isoform.bytes().all(|base| base.is_ascii_digit())
        })
}

fn final_read_overhang_extensions_compatible(left: &[u8], right: &[u8], prefix: bool) -> bool {
    if prefix {
        left.ends_with(right) || right.ends_with(left)
    } else {
        left.starts_with(right) || right.starts_with(left)
    }
}

fn choose_final_read_overhang_extension(
    candidates: &HashMap<Vec<u8>, FinalReadOverhangEvidence>,
    prefix: bool,
) -> (Vec<u8>, u32) {
    let Some(choice) = best_final_read_overhang_extension(candidates, prefix) else {
        return (Vec::new(), 0);
    };
    if choice.support < CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MIN_SUPPORT
        || (choice.conflicts > 0 && choice.support < choice.conflicts.saturating_mul(2))
    {
        (Vec::new(), 0)
    } else {
        (choice.extension, choice.mate_source_support)
    }
}

fn best_final_read_overhang_extension(
    candidates: &HashMap<Vec<u8>, FinalReadOverhangEvidence>,
    prefix: bool,
) -> Option<FinalReadOverhangChoice> {
    let mut unique = candidates.keys().collect::<Vec<_>>();
    unique.sort_by(|left, right| right.len().cmp(&left.len()).then_with(|| left.cmp(right)));
    unique.truncate(64);
    let mut best = None::<(u32, usize, u32, Vec<u8>, u32)>;
    for candidate in unique {
        let mut support = 0_u32;
        let mut conflicts = 0_u32;
        let mut mate_source_support = 0_u32;
        for (other, evidence) in candidates {
            if final_read_overhang_extensions_compatible(candidate, other, prefix) {
                support = support.saturating_add(evidence.support);
                mate_source_support =
                    mate_source_support.saturating_add(evidence.mate_source_support);
            } else {
                conflicts = conflicts.saturating_add(evidence.support);
            }
        }
        let proposal = (
            support,
            candidate.len(),
            conflicts,
            candidate.clone(),
            mate_source_support,
        );
        let replace = best.as_ref().is_none_or(|current| {
            proposal.0 > current.0
                || (proposal.0 == current.0 && proposal.1 > current.1)
                || (proposal.0 == current.0 && proposal.1 == current.1 && proposal.2 < current.2)
                || (proposal.0 == current.0
                    && proposal.1 == current.1
                    && proposal.2 == current.2
                    && proposal.3 > current.3)
        });
        if replace {
            best = Some(proposal);
        }
    }
    best.map(
        |(support, _, conflicts, extension, mate_source_support)| FinalReadOverhangChoice {
            raw_support: candidates
                .get(&extension)
                .map_or(0, |evidence| evidence.support),
            extension,
            support,
            conflicts,
            mate_source_support,
        },
    )
}

fn choose_final_long_prefix_phased_overhang_extension(
    candidates: &HashMap<Vec<u8>, FinalReadOverhangEvidence>,
    prefix: bool,
) -> Vec<u8> {
    let Some(choice) = best_final_long_prefix_phased_overhang_extension(candidates, prefix) else {
        return Vec::new();
    };
    let min_support = if prefix {
        FINAL_LONG_PREFIX_PHASED_OVERHANG_PREFIX_MIN_SUPPORT
    } else {
        FINAL_LONG_PREFIX_PHASED_OVERHANG_SUFFIX_MIN_SUPPORT
    };
    if choice.support < min_support
        || choice.mate_source_support < FINAL_LONG_PREFIX_PHASED_OVERHANG_MIN_MATE_SUPPORT
        || choice.extension.len() > FINAL_LONG_PREFIX_PHASED_OVERHANG_MAX_ADDED_BASES
        || (choice.conflicts > 0 && choice.support < choice.conflicts.saturating_mul(2))
    {
        Vec::new()
    } else {
        choice.extension
    }
}

fn best_final_long_prefix_phased_overhang_extension(
    candidates: &HashMap<Vec<u8>, FinalReadOverhangEvidence>,
    prefix: bool,
) -> Option<FinalReadOverhangChoice> {
    let (extension, evidence) = candidates.iter().max_by(|left, right| {
        left.1
            .support
            .cmp(&right.1.support)
            .then_with(|| left.0.len().cmp(&right.0.len()))
            .then_with(|| left.1.mate_source_support.cmp(&right.1.mate_source_support))
            .then_with(|| left.0.cmp(right.0))
    })?;
    let mut support = 0_u32;
    let mut conflicts = 0_u32;
    for (other, other_evidence) in candidates {
        if final_read_overhang_extensions_compatible(extension, other, prefix) {
            support = support.saturating_add(other_evidence.support);
        } else {
            conflicts = conflicts.saturating_add(other_evidence.support);
        }
    }
    Some(FinalReadOverhangChoice {
        extension: extension.clone(),
        raw_support: evidence.support,
        support,
        conflicts,
        mate_source_support: evidence.mate_source_support,
    })
}

fn choose_final_selected_two_sided_phased_overhangs(
    prefix_candidates: &HashMap<Vec<u8>, FinalReadOverhangEvidence>,
    suffix_candidates: &HashMap<Vec<u8>, FinalReadOverhangEvidence>,
) -> Option<(FinalReadOverhangChoice, FinalReadOverhangChoice)> {
    let prefix = best_final_long_prefix_phased_overhang_extension(prefix_candidates, true)?;
    let suffix = best_final_long_prefix_phased_overhang_extension(suffix_candidates, false)?;
    let conflict_gate = |choice: &FinalReadOverhangChoice| {
        choice.conflicts == 0 || choice.support >= choice.conflicts.saturating_mul(2)
    };
    if prefix.support < FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_PREFIX_MIN_COMPATIBLE_SUPPORT
        || suffix.support < FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_SUFFIX_MIN_COMPATIBLE_SUPPORT
        || suffix.raw_support < FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_SUFFIX_MIN_RAW_SUPPORT
        || prefix.mate_source_support < FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_MIN_MATE_SUPPORT
        || suffix.mate_source_support < FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_MIN_MATE_SUPPORT
        || prefix.extension.len() + suffix.extension.len()
            > FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_MAX_TOTAL_ADDED_BASES
        || !conflict_gate(&prefix)
        || !conflict_gate(&suffix)
    {
        None
    } else {
        Some((prefix, suffix))
    }
}

fn choose_final_supported_phased_overhangs(
    prefix_candidates: Option<&HashMap<Vec<u8>, FinalReadOverhangEvidence>>,
    suffix_candidates: Option<&HashMap<Vec<u8>, FinalReadOverhangEvidence>>,
    min_raw_support: u32,
    min_compatible_support: u32,
    min_mate_support: u32,
    max_total_added_bases: usize,
    min_distal_support: u32,
) -> Option<(
    Option<FinalReadOverhangChoice>,
    Option<FinalReadOverhangChoice>,
)> {
    let choose = |candidates: Option<&HashMap<Vec<u8>, FinalReadOverhangEvidence>>,
                  prefix: bool| {
        let candidates = candidates?;
        let choice = best_final_long_prefix_phased_overhang_extension(candidates, prefix)?;
        let choice = corroborate_final_read_overhang_distal_tail(
            candidates,
            choice,
            prefix,
            min_distal_support,
        )?;
        let conflict_supported =
            choice.conflicts == 0 || choice.support >= choice.conflicts.saturating_mul(2);
        (choice.raw_support >= min_raw_support
            && choice.support >= min_compatible_support
            && choice.mate_source_support >= min_mate_support
            && conflict_supported)
            .then_some(choice)
    };
    let prefix = choose(prefix_candidates, true);
    let suffix = choose(suffix_candidates, false);
    let total_added_bases = prefix.as_ref().map_or(0, |choice| choice.extension.len())
        + suffix.as_ref().map_or(0, |choice| choice.extension.len());
    if (prefix.is_some() || suffix.is_some()) && total_added_bases <= max_total_added_bases {
        Some((prefix, suffix))
    } else {
        None
    }
}

fn corroborate_final_read_overhang_distal_tail(
    candidates: &HashMap<Vec<u8>, FinalReadOverhangEvidence>,
    choice: FinalReadOverhangChoice,
    prefix: bool,
    min_distal_support: u32,
) -> Option<FinalReadOverhangChoice> {
    if min_distal_support <= 1 || choice.raw_support >= min_distal_support {
        return Some(choice);
    }
    let mut compatible = candidates
        .iter()
        .filter(|(extension, _)| {
            final_read_overhang_extensions_compatible(&choice.extension, extension, prefix)
        })
        .collect::<Vec<_>>();
    compatible.sort_by(|left, right| {
        right
            .0
            .len()
            .cmp(&left.0.len())
            .then_with(|| left.0.cmp(right.0))
    });
    let mut distal_support = 0_u32;
    for (extension, evidence) in compatible {
        distal_support = distal_support.saturating_add(evidence.support);
        if distal_support < min_distal_support {
            continue;
        }
        let mut support = 0_u32;
        let mut conflicts = 0_u32;
        let mut mate_source_support = 0_u32;
        for (other, other_evidence) in candidates {
            if final_read_overhang_extensions_compatible(extension, other, prefix) {
                support = support.saturating_add(other_evidence.support);
                mate_source_support =
                    mate_source_support.saturating_add(other_evidence.mate_source_support);
            } else {
                conflicts = conflicts.saturating_add(other_evidence.support);
            }
        }
        return Some(FinalReadOverhangChoice {
            extension: extension.clone(),
            raw_support: evidence.support,
            support,
            conflicts,
            mate_source_support,
        });
    }
    None
}

fn choose_final_selected_strong_phased_overhangs(
    prefix_candidates: Option<&HashMap<Vec<u8>, FinalReadOverhangEvidence>>,
    suffix_candidates: Option<&HashMap<Vec<u8>, FinalReadOverhangEvidence>>,
) -> Option<(
    Option<FinalReadOverhangChoice>,
    Option<FinalReadOverhangChoice>,
)> {
    choose_final_supported_phased_overhangs(
        prefix_candidates,
        suffix_candidates,
        FINAL_SELECTED_STRONG_PHASED_OVERHANG_MIN_RAW_SUPPORT,
        FINAL_SELECTED_STRONG_PHASED_OVERHANG_MIN_COMPATIBLE_SUPPORT,
        FINAL_SELECTED_STRONG_PHASED_OVERHANG_MIN_MATE_SUPPORT,
        FINAL_SELECTED_STRONG_PHASED_OVERHANG_MAX_TOTAL_ADDED_BASES,
        1,
    )
}

fn choose_final_transformed_nested_phased_overhangs(
    prefix_candidates: Option<&HashMap<Vec<u8>, FinalReadOverhangEvidence>>,
    suffix_candidates: Option<&HashMap<Vec<u8>, FinalReadOverhangEvidence>>,
) -> Option<(
    Option<FinalReadOverhangChoice>,
    Option<FinalReadOverhangChoice>,
)> {
    choose_final_supported_phased_overhangs(
        prefix_candidates,
        suffix_candidates,
        FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MIN_RAW_SUPPORT,
        FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MIN_COMPATIBLE_SUPPORT,
        FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MIN_MATE_SUPPORT,
        FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MAX_TOTAL_ADDED_BASES,
        1,
    )
}

fn choose_final_proper_mate_unique_phased_overhangs(
    prefix_candidates: Option<&HashMap<Vec<u8>, FinalReadOverhangEvidence>>,
    suffix_candidates: Option<&HashMap<Vec<u8>, FinalReadOverhangEvidence>>,
) -> Option<(
    Option<FinalReadOverhangChoice>,
    Option<FinalReadOverhangChoice>,
)> {
    choose_final_supported_phased_overhangs(
        prefix_candidates,
        suffix_candidates,
        FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MIN_RAW_SUPPORT,
        FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MIN_COMPATIBLE_SUPPORT,
        FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MIN_MATE_SUPPORT,
        FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MAX_TOTAL_ADDED_BASES,
        2,
    )
}

fn collect_final_proper_mate_unique_phased_overhang_proposals(
    candidates: &[FinalReadOverhangCandidates],
    eligible: &[usize],
) -> Vec<FinalSupportedPhasedOverhangProposal> {
    let mut proposals = Vec::new();
    for index in eligible.iter().copied() {
        let prefix_candidates = candidates[index]
            .prefix
            .get(&CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES);
        let suffix_candidates = candidates[index]
            .suffix
            .get(&CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES);
        if let Some((prefix, suffix)) =
            choose_final_proper_mate_unique_phased_overhangs(prefix_candidates, suffix_candidates)
        {
            proposals.push((index, prefix, suffix));
        }
    }
    proposals
}

fn collect_final_transformed_nested_phased_overhang_proposals(
    candidates: &[FinalReadOverhangCandidates],
    eligible: &[usize],
) -> Vec<FinalSupportedPhasedOverhangProposal> {
    let mut proposals = Vec::new();
    for index in eligible.iter().copied() {
        let prefix_candidates = candidates[index]
            .prefix
            .get(&CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES);
        let suffix_candidates = candidates[index]
            .suffix
            .get(&CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES);
        if let Some((prefix, suffix)) =
            choose_final_transformed_nested_phased_overhangs(prefix_candidates, suffix_candidates)
        {
            proposals.push((index, prefix, suffix));
        }
    }
    proposals
}

#[derive(Clone, Copy)]
enum FinalSupportedPhasedOverhangKind {
    ProperMateUnique,
    TransformedNested { round: usize },
}

fn apply_final_supported_phased_overhang_proposals(
    records: &mut [Record],
    proposals: Vec<FinalSupportedPhasedOverhangProposal>,
    seen: &mut HashSet<Vec<u8>>,
    kind: FinalSupportedPhasedOverhangKind,
) -> FinalSupportedPhasedOverhangApplyResult {
    let mut result = FinalSupportedPhasedOverhangApplyResult::default();
    for (index, prefix, suffix) in proposals {
        let prefix_sequence = prefix
            .as_ref()
            .map_or(&[][..], |choice| choice.extension.as_slice());
        let suffix_sequence = suffix
            .as_ref()
            .map_or(&[][..], |choice| choice.extension.as_slice());
        let mut sequence = Vec::with_capacity(
            prefix_sequence.len() + records[index].seq.len() + suffix_sequence.len(),
        );
        sequence.extend_from_slice(prefix_sequence);
        sequence.extend_from_slice(&records[index].seq);
        sequence.extend_from_slice(suffix_sequence);
        let reverse = dna::revcomp(&sequence);
        if records.iter().enumerate().any(|(other_index, existing)| {
            other_index != index
                && (contains(&existing.seq, &sequence) || contains(&existing.seq, &reverse))
        }) || !seen.insert(canonical_sequence(&sequence))
        {
            result.redundant_filtered_records += 1;
            continue;
        }
        let record = &mut records[index];
        let evidence = |name: &str| {
            format!(
                "{name}_overhang_anchor_bases={} {name}_overhang_prefix_bases={} \
                 {name}_overhang_suffix_bases={} {name}_overhang_prefix_raw_support={} \
                 {name}_overhang_prefix_compatible_support={} \
                 {name}_overhang_prefix_mate_support={} {name}_overhang_suffix_raw_support={} \
                 {name}_overhang_suffix_compatible_support={} \
                 {name}_overhang_suffix_mate_support={}",
                CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES,
                prefix_sequence.len(),
                suffix_sequence.len(),
                prefix.as_ref().map_or(0, |choice| choice.raw_support),
                prefix.as_ref().map_or(0, |choice| choice.support),
                prefix
                    .as_ref()
                    .map_or(0, |choice| choice.mate_source_support),
                suffix.as_ref().map_or(0, |choice| choice.raw_support),
                suffix.as_ref().map_or(0, |choice| choice.support),
                suffix
                    .as_ref()
                    .map_or(0, |choice| choice.mate_source_support),
            )
        };
        match kind {
            FinalSupportedPhasedOverhangKind::ProperMateUnique => record.header.push_str(&format!(
                " component_spanning_final_proper_mate_unique_phased_overhang=1 \
                 {} original_record={}",
                evidence("proper_mate_unique"),
                record.name,
            )),
            FinalSupportedPhasedOverhangKind::TransformedNested { round } => {
                record.header.push_str(&format!(
                    " component_spanning_final_transformed_nested_phased_overhang=1 \
                     transformed_nested_overhang_round={} {} original_record={}",
                    round,
                    evidence("transformed_nested"),
                    record.name,
                ));
            }
        }
        record.seq = sequence;
        result.replaced_indices.push(index);
        result.replaced_records += 1;
        result.prefix_bases += prefix_sequence.len();
        result.suffix_bases += suffix_sequence.len();
    }
    result
}

fn final_read_overhang_kmers_supported(
    sequence: &[u8],
    introduced_start: usize,
    introduced_end: usize,
    k: usize,
    solid_read_kmers: &HashMap<u64, u32>,
) -> bool {
    if sequence.len() < k {
        return false;
    }
    sequence.windows(k).enumerate().all(|(offset, window)| {
        if offset + k <= introduced_start || offset >= introduced_end {
            return true;
        }
        dna::encode_kmer(window).is_some_and(|encoded| {
            solid_read_kmers
                .get(&canonical_kmer_code(encoded, k))
                .copied()
                .unwrap_or(0)
                >= CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MIN_KMER_COUNT
        })
    })
}

fn trim_final_read_overhang_extension(
    mut extension: Vec<u8>,
    sequence: &[u8],
    prefix: bool,
    k: usize,
    solid_read_kmers: &HashMap<u64, u32>,
) -> Vec<u8> {
    while !extension.is_empty() {
        if prefix {
            let context = sequence.len().min(k.saturating_sub(1));
            let mut combined = extension.clone();
            combined.extend_from_slice(&sequence[..context]);
            if final_read_overhang_kmers_supported(
                &combined,
                0,
                extension.len(),
                k,
                solid_read_kmers,
            ) {
                return extension;
            }
            extension.remove(0);
        } else {
            let context = sequence.len().min(k.saturating_sub(1));
            let mut combined = sequence[sequence.len() - context..].to_vec();
            combined.extend_from_slice(&extension);
            if final_read_overhang_kmers_supported(
                &combined,
                context,
                combined.len(),
                k,
                solid_read_kmers,
            ) {
                return extension;
            }
            extension.pop();
        }
    }
    extension
}

#[allow(clippy::too_many_arguments)]
fn extend_final_incumbent_read_overhangs(
    mut records: Vec<Record>,
    left: &Path,
    right: Option<&Path>,
    revcomp_left: bool,
    revcomp_right: bool,
    observed_read_length: usize,
    k: usize,
    solid_read_kmers: &HashMap<u64, u32>,
    max_iterations: usize,
    short_mate_read_overhangs: bool,
    long_read_overhangs: bool,
) -> Result<FinalReadOverhangExtensionResult> {
    let min_record_bases = observed_read_length
        .saturating_add(CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES);
    let mut longest_by_gene = HashMap::<String, usize>::new();
    for record in &records {
        longest_by_gene
            .entry(record.gene.clone())
            .and_modify(|length| *length = (*length).max(record.seq.len()))
            .or_insert(record.seq.len());
    }
    let native_longest = records
        .iter()
        .map(|record| {
            observed_read_length > 0
                && longest_by_gene.get(record.gene.as_str()) == Some(&record.seq.len())
                && record.header.contains("component_spanning_selected=1")
                && record.header.contains("selection_source=incumbent")
        })
        .collect::<Vec<_>>();
    let initially_short = records
        .iter()
        .enumerate()
        .map(|(index, record)| {
            native_longest[index]
                && record.seq.len() < min_record_bases
                && record.seq.len() >= CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES
                && short_mate_read_overhangs
                && right.is_some()
        })
        .collect::<Vec<_>>();
    let long_min_record_bases = observed_read_length
        .saturating_mul(CONTINUOUS_FULL_FINAL_INCUMBENT_LONG_READ_OVERHANG_MIN_READ_LENGTHS);
    let long_eligible = records
        .iter()
        .enumerate()
        .map(|(index, record)| {
            long_read_overhangs
                && observed_read_length > 0
                && native_longest[index]
                && record.seq.len() >= long_min_record_bases
        })
        .collect::<Vec<_>>();
    let eligible = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            (native_longest[index]
                && (record.seq.len() >= min_record_bases || initially_short[index]))
                .then_some(index)
        })
        .collect::<Vec<_>>();
    if eligible.is_empty() {
        return Ok(FinalReadOverhangExtensionResult {
            records,
            eligible_records: 0,
            extended_records: 0,
            prefix_bases: 0,
            suffix_bases: 0,
            scan_passes: 0,
            short_eligible_records: 0,
            short_mate_activated_records: 0,
            long_eligible_records: 0,
            long_chain_records: 0,
            long_chain_extra_prefix_bases: 0,
            long_chain_extra_suffix_bases: 0,
        });
    }

    let mut prefix_bases = vec![0_usize; records.len()];
    let mut suffix_bases = vec![0_usize; records.len()];
    let mut iterations = vec![0_usize; records.len()];
    let mut mate_validated = initially_short
        .iter()
        .map(|&short| !short)
        .collect::<Vec<_>>();
    let mut short_mate_activated = vec![false; records.len()];
    let mut scan_passes = 0_usize;
    for _ in 0..max_iterations {
        let reverse_records = records
            .iter()
            .map(|record| dna::revcomp(&record.seq))
            .collect::<Vec<_>>();
        let (read_prefix_targets, read_suffix_targets) =
            build_final_read_overhang_targets(&records, &reverse_records, &eligible);
        let source_kmers = records
            .iter()
            .enumerate()
            .map(|(index, record)| {
                (initially_short[index] && !mate_validated[index])
                    .then(|| final_read_overhang_source_kmers(&record.seq, k))
            })
            .collect::<Vec<_>>();
        let mut candidates = (0..records.len())
            .map(|_| FinalReadOverhangCandidates::default())
            .collect::<Vec<_>>();
        let context = FinalReadOverhangCollectionContext {
            records: &records,
            reverse_records: &reverse_records,
            read_prefix_targets: &read_prefix_targets,
            read_suffix_targets: &read_suffix_targets,
            source_kmers: &source_kmers,
            k,
        };
        if let Some(right) = right {
            collect_final_read_overhangs_from_paired_paths(
                left,
                right,
                revcomp_left,
                revcomp_right,
                &context,
                &mut candidates,
            )?;
        } else {
            collect_final_read_overhangs_from_path(left, revcomp_left, &context, &mut candidates)?;
        }
        scan_passes += 1;
        let mut changed = false;
        for index in eligible.iter().copied() {
            let max_added_bases = if long_eligible[index] {
                CONTINUOUS_FULL_FINAL_INCUMBENT_LONG_READ_OVERHANG_MAX_ADDED_BASES
            } else {
                CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ADDED_BASES
            };
            let (prefix, prefix_mate_source_support) = candidates[index]
                .prefix
                .last_key_value()
                .map(|(_, candidates)| choose_final_read_overhang_extension(candidates, true))
                .unwrap_or_default();
            let mut prefix = trim_final_read_overhang_extension(
                prefix,
                &records[index].seq,
                true,
                k,
                solid_read_kmers,
            );
            if prefix_bases[index].saturating_add(prefix.len()) > max_added_bases {
                prefix.clear();
            }
            let (suffix, suffix_mate_source_support) = candidates[index]
                .suffix
                .last_key_value()
                .map(|(_, candidates)| choose_final_read_overhang_extension(candidates, false))
                .unwrap_or_default();
            let mut suffix = trim_final_read_overhang_extension(
                suffix,
                &records[index].seq,
                false,
                k,
                solid_read_kmers,
            );
            if suffix_bases[index].saturating_add(suffix.len()) > max_added_bases {
                suffix.clear();
            }
            let requires_mate_validation = !mate_validated[index];
            if requires_mate_validation && prefix_mate_source_support == 0 {
                prefix.clear();
            }
            if requires_mate_validation && suffix_mate_source_support == 0 {
                suffix.clear();
            }
            if prefix.is_empty() && suffix.is_empty() {
                continue;
            }
            let record = &mut records[index];
            let mut sequence = Vec::with_capacity(prefix.len() + record.seq.len() + suffix.len());
            sequence.extend_from_slice(&prefix);
            sequence.extend_from_slice(&record.seq);
            sequence.extend_from_slice(&suffix);
            record.seq = sequence;
            prefix_bases[index] += prefix.len();
            suffix_bases[index] += suffix.len();
            iterations[index] += 1;
            if requires_mate_validation {
                mate_validated[index] = true;
                short_mate_activated[index] = true;
            }
            changed = true;
        }
        if !changed {
            break;
        }
    }

    for index in eligible
        .iter()
        .copied()
        .filter(|&index| iterations[index] > 0)
    {
        let record = &mut records[index];
        record.header.push_str(&format!(
            " component_spanning_final_incumbent_read_overhang=1 \
             read_overhang_anchor_bases={} read_overhang_min_record_bases={} \
             read_overhang_iterations={} read_overhang_prefix_bases={} \
             read_overhang_suffix_bases={} original_record={}",
            CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES,
            min_record_bases,
            iterations[index],
            prefix_bases[index],
            suffix_bases[index],
            record.name,
        ));
        if short_mate_activated[index] {
            record
                .header
                .push_str(" read_overhang_short_mate_activated=1");
        }
        if prefix_bases[index] > CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ADDED_BASES
            || suffix_bases[index] > CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ADDED_BASES
        {
            record.header.push_str(&format!(
                " read_overhang_long_chain=1 read_overhang_long_min_record_bases={} \
                 read_overhang_max_added_bases={}",
                long_min_record_bases,
                CONTINUOUS_FULL_FINAL_INCUMBENT_LONG_READ_OVERHANG_MAX_ADDED_BASES,
            ));
        }
    }
    let long_chain_records = eligible
        .iter()
        .filter(|&&index| {
            prefix_bases[index] > CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ADDED_BASES
                || suffix_bases[index]
                    > CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ADDED_BASES
        })
        .count();
    Ok(FinalReadOverhangExtensionResult {
        records,
        eligible_records: eligible.len(),
        extended_records: iterations.iter().filter(|&&count| count > 0).count(),
        prefix_bases: prefix_bases.iter().sum(),
        suffix_bases: suffix_bases.iter().sum(),
        scan_passes,
        short_eligible_records: initially_short.iter().filter(|&&short| short).count(),
        short_mate_activated_records: short_mate_activated
            .iter()
            .filter(|&&activated| activated)
            .count(),
        long_eligible_records: long_eligible.iter().filter(|&&long| long).count(),
        long_chain_records,
        long_chain_extra_prefix_bases: prefix_bases
            .iter()
            .map(|&bases| {
                bases.saturating_sub(CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ADDED_BASES)
            })
            .sum(),
        long_chain_extra_suffix_bases: suffix_bases
            .iter()
            .map(|&bases| {
                bases.saturating_sub(CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ADDED_BASES)
            })
            .sum(),
    })
}

fn extend_final_long_prefix_phased_overhangs(
    mut records: Vec<Record>,
    left: &Path,
    right: Option<&Path>,
    revcomp_left: bool,
    revcomp_right: bool,
    k: usize,
) -> Result<FinalLongPrefixPhasedOverhangResult> {
    let Some(right) = right else {
        return Ok(FinalLongPrefixPhasedOverhangResult {
            records,
            eligible_records: 0,
            candidate_sides: 0,
            replaced_records: 0,
            redundant_filtered_records: 0,
            prefix_bases: 0,
            suffix_bases: 0,
            selected_two_sided_eligible_records: 0,
            selected_two_sided_candidate_records: 0,
            selected_two_sided_replaced_records: 0,
            selected_two_sided_redundant_filtered_records: 0,
            selected_two_sided_prefix_bases: 0,
            selected_two_sided_suffix_bases: 0,
            selected_strong_candidate_records: 0,
            selected_strong_replaced_records: 0,
            selected_strong_redundant_filtered_records: 0,
            selected_strong_prefix_bases: 0,
            selected_strong_suffix_bases: 0,
            proper_mate_unique_eligible_records: 0,
            proper_mate_unique_candidate_records: 0,
            proper_mate_unique_replaced_records: 0,
            proper_mate_unique_redundant_filtered_records: 0,
            proper_mate_unique_prefix_bases: 0,
            proper_mate_unique_suffix_bases: 0,
            transformed_nested_eligible_records: 0,
            transformed_nested_candidate_records: 0,
            transformed_nested_replaced_records: 0,
            transformed_nested_redundant_filtered_records: 0,
            transformed_nested_prefix_bases: 0,
            transformed_nested_suffix_bases: 0,
            transformed_nested_scan_passes: 0,
            transformed_nested_second_round_candidate_records: 0,
            transformed_nested_second_round_replaced_records: 0,
            transformed_nested_second_round_redundant_filtered_records: 0,
            transformed_nested_second_round_prefix_bases: 0,
            transformed_nested_second_round_suffix_bases: 0,
        });
    };
    let eligible = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            record
                .header
                .contains("component_spanning_final_incumbent_long_prefix_replacement=1")
                .then_some(index)
        })
        .collect::<Vec<_>>();
    let selected_two_sided_eligible = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            (record.header.contains("component_spanning_selected=1")
                && !record
                    .header
                    .contains("component_spanning_final_incumbent_long_prefix_replacement=1")
                && !record.header.contains(
                    "component_spanning_final_incumbent_short_opposite_tip_replacement=1",
                )
                && !record
                    .header
                    .contains("component_spanning_final_candidate_terminal_replacement=1")
                && !record
                    .header
                    .contains("component_spanning_proper_mate_selected=1"))
            .then_some(index)
        })
        .collect::<Vec<_>>();
    let transformed_nested_eligible = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            ((!record
                .header
                .contains("component_spanning_final_incumbent_long_prefix_replacement=1"))
                && (record.header.contains(
                    "component_spanning_final_incumbent_short_opposite_tip_replacement=1",
                ) || record
                    .header
                    .contains("component_spanning_final_candidate_terminal_replacement=1")))
            .then_some(index)
        })
        .collect::<Vec<_>>();
    let proper_mate_unique_eligible = records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            (record
                .header
                .contains("component_spanning_proper_mate_selected=1")
                && header_u64(&record.header, "proper_mate_unique_support")
                    >= FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MIN_UNIQUE_SUPPORT
                && final_proper_mate_unique_phased_overhang_source_matches_gene(record)
                && !record
                    .header
                    .contains("component_spanning_final_incumbent_long_prefix_replacement=1")
                && !record.header.contains(
                    "component_spanning_final_incumbent_short_opposite_tip_replacement=1",
                )
                && !record
                    .header
                    .contains("component_spanning_final_candidate_terminal_replacement=1"))
            .then_some(index)
        })
        .collect::<Vec<_>>();
    if eligible.is_empty()
        && selected_two_sided_eligible.is_empty()
        && proper_mate_unique_eligible.is_empty()
        && transformed_nested_eligible.is_empty()
    {
        return Ok(FinalLongPrefixPhasedOverhangResult {
            records,
            eligible_records: 0,
            candidate_sides: 0,
            replaced_records: 0,
            redundant_filtered_records: 0,
            prefix_bases: 0,
            suffix_bases: 0,
            selected_two_sided_eligible_records: 0,
            selected_two_sided_candidate_records: 0,
            selected_two_sided_replaced_records: 0,
            selected_two_sided_redundant_filtered_records: 0,
            selected_two_sided_prefix_bases: 0,
            selected_two_sided_suffix_bases: 0,
            selected_strong_candidate_records: 0,
            selected_strong_replaced_records: 0,
            selected_strong_redundant_filtered_records: 0,
            selected_strong_prefix_bases: 0,
            selected_strong_suffix_bases: 0,
            proper_mate_unique_eligible_records: 0,
            proper_mate_unique_candidate_records: 0,
            proper_mate_unique_replaced_records: 0,
            proper_mate_unique_redundant_filtered_records: 0,
            proper_mate_unique_prefix_bases: 0,
            proper_mate_unique_suffix_bases: 0,
            transformed_nested_eligible_records: 0,
            transformed_nested_candidate_records: 0,
            transformed_nested_replaced_records: 0,
            transformed_nested_redundant_filtered_records: 0,
            transformed_nested_prefix_bases: 0,
            transformed_nested_suffix_bases: 0,
            transformed_nested_scan_passes: 0,
            transformed_nested_second_round_candidate_records: 0,
            transformed_nested_second_round_replaced_records: 0,
            transformed_nested_second_round_redundant_filtered_records: 0,
            transformed_nested_second_round_prefix_bases: 0,
            transformed_nested_second_round_suffix_bases: 0,
        });
    }

    let all_eligible = eligible
        .iter()
        .chain(&selected_two_sided_eligible)
        .chain(&proper_mate_unique_eligible)
        .chain(&transformed_nested_eligible)
        .copied()
        .collect::<Vec<_>>();
    let candidates = collect_final_long_prefix_phased_overhang_candidates(
        &records,
        &all_eligible,
        left,
        right,
        revcomp_left,
        revcomp_right,
        k,
    )?;

    let mut proposals = Vec::<(usize, Vec<u8>, Vec<u8>)>::new();
    let mut candidate_sides = 0_usize;
    for index in eligible.iter().copied() {
        let prefix = candidates[index]
            .prefix
            .get(&CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES)
            .map(|candidates| choose_final_long_prefix_phased_overhang_extension(candidates, true))
            .unwrap_or_default();
        let suffix = candidates[index]
            .suffix
            .get(&CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES)
            .map(|candidates| choose_final_long_prefix_phased_overhang_extension(candidates, false))
            .unwrap_or_default();
        candidate_sides += usize::from(!prefix.is_empty()) + usize::from(!suffix.is_empty());
        if !prefix.is_empty() || !suffix.is_empty() {
            proposals.push((index, prefix, suffix));
        }
    }
    let mut selected_two_sided_proposals =
        Vec::<(usize, FinalReadOverhangChoice, FinalReadOverhangChoice)>::new();
    let mut selected_strong_proposals = Vec::<(
        usize,
        Option<FinalReadOverhangChoice>,
        Option<FinalReadOverhangChoice>,
    )>::new();
    for index in selected_two_sided_eligible.iter().copied() {
        let prefix_candidates = candidates[index]
            .prefix
            .get(&CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES);
        let suffix_candidates = candidates[index]
            .suffix
            .get(&CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES);
        if let (Some(prefix_candidates), Some(suffix_candidates)) =
            (prefix_candidates, suffix_candidates)
        {
            if let Some((prefix, suffix)) = choose_final_selected_two_sided_phased_overhangs(
                prefix_candidates,
                suffix_candidates,
            ) {
                selected_two_sided_proposals.push((index, prefix, suffix));
                continue;
            }
        }
        if let Some((prefix, suffix)) =
            choose_final_selected_strong_phased_overhangs(prefix_candidates, suffix_candidates)
        {
            selected_strong_proposals.push((index, prefix, suffix));
        }
    }
    let transformed_nested_proposals = collect_final_transformed_nested_phased_overhang_proposals(
        &candidates,
        &transformed_nested_eligible,
    );
    let proper_mate_unique_proposals = collect_final_proper_mate_unique_phased_overhang_proposals(
        &candidates,
        &proper_mate_unique_eligible,
    );
    let selected_two_sided_candidate_records = selected_two_sided_proposals.len();
    let selected_strong_candidate_records = selected_strong_proposals.len();
    let transformed_nested_candidate_records = transformed_nested_proposals.len();
    let proper_mate_unique_candidate_records = proper_mate_unique_proposals.len();
    drop(candidates);

    let mut seen = records
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect::<HashSet<_>>();
    let mut replaced_records = 0_usize;
    let mut redundant_filtered_records = 0_usize;
    let mut prefix_bases = 0_usize;
    let mut suffix_bases = 0_usize;
    for (index, prefix, suffix) in proposals {
        let mut sequence =
            Vec::with_capacity(prefix.len() + records[index].seq.len() + suffix.len());
        sequence.extend_from_slice(&prefix);
        sequence.extend_from_slice(&records[index].seq);
        sequence.extend_from_slice(&suffix);
        let reverse = dna::revcomp(&sequence);
        if records.iter().enumerate().any(|(other_index, existing)| {
            other_index != index
                && (contains(&existing.seq, &sequence) || contains(&existing.seq, &reverse))
        }) || !seen.insert(canonical_sequence(&sequence))
        {
            redundant_filtered_records += 1;
            continue;
        }
        let record = &mut records[index];
        record.header.push_str(&format!(
            " component_spanning_final_long_prefix_phased_overhang=1 \
             phased_overhang_anchor_bases={} phased_overhang_prefix_bases={} \
             phased_overhang_suffix_bases={} original_record={}",
            CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES,
            prefix.len(),
            suffix.len(),
            record.name,
        ));
        record.seq = sequence;
        replaced_records += 1;
        prefix_bases += prefix.len();
        suffix_bases += suffix.len();
    }
    let mut selected_two_sided_replaced_records = 0_usize;
    let mut selected_two_sided_redundant_filtered_records = 0_usize;
    let mut selected_two_sided_prefix_bases = 0_usize;
    let mut selected_two_sided_suffix_bases = 0_usize;
    for (index, prefix, suffix) in selected_two_sided_proposals {
        let mut sequence = Vec::with_capacity(
            prefix.extension.len() + records[index].seq.len() + suffix.extension.len(),
        );
        sequence.extend_from_slice(&prefix.extension);
        sequence.extend_from_slice(&records[index].seq);
        sequence.extend_from_slice(&suffix.extension);
        let reverse = dna::revcomp(&sequence);
        if records.iter().enumerate().any(|(other_index, existing)| {
            other_index != index
                && (contains(&existing.seq, &sequence) || contains(&existing.seq, &reverse))
        }) || !seen.insert(canonical_sequence(&sequence))
        {
            selected_two_sided_redundant_filtered_records += 1;
            continue;
        }
        let record = &mut records[index];
        record.header.push_str(&format!(
            " component_spanning_final_selected_two_sided_phased_overhang=1 \
             selected_two_sided_overhang_anchor_bases={} \
             selected_two_sided_overhang_prefix_bases={} \
             selected_two_sided_overhang_suffix_bases={} \
             selected_two_sided_overhang_prefix_raw_support={} \
             selected_two_sided_overhang_prefix_compatible_support={} \
             selected_two_sided_overhang_prefix_mate_support={} \
             selected_two_sided_overhang_suffix_raw_support={} \
             selected_two_sided_overhang_suffix_compatible_support={} \
             selected_two_sided_overhang_suffix_mate_support={} original_record={}",
            CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES,
            prefix.extension.len(),
            suffix.extension.len(),
            prefix.raw_support,
            prefix.support,
            prefix.mate_source_support,
            suffix.raw_support,
            suffix.support,
            suffix.mate_source_support,
            record.name,
        ));
        record.seq = sequence;
        selected_two_sided_replaced_records += 1;
        selected_two_sided_prefix_bases += prefix.extension.len();
        selected_two_sided_suffix_bases += suffix.extension.len();
    }
    let mut selected_strong_replaced_records = 0_usize;
    let mut selected_strong_redundant_filtered_records = 0_usize;
    let mut selected_strong_prefix_bases = 0_usize;
    let mut selected_strong_suffix_bases = 0_usize;
    for (index, prefix, suffix) in selected_strong_proposals {
        let prefix_sequence = prefix
            .as_ref()
            .map_or(&[][..], |choice| choice.extension.as_slice());
        let suffix_sequence = suffix
            .as_ref()
            .map_or(&[][..], |choice| choice.extension.as_slice());
        let mut sequence = Vec::with_capacity(
            prefix_sequence.len() + records[index].seq.len() + suffix_sequence.len(),
        );
        sequence.extend_from_slice(prefix_sequence);
        sequence.extend_from_slice(&records[index].seq);
        sequence.extend_from_slice(suffix_sequence);
        let reverse = dna::revcomp(&sequence);
        if records.iter().enumerate().any(|(other_index, existing)| {
            other_index != index
                && (contains(&existing.seq, &sequence) || contains(&existing.seq, &reverse))
        }) || !seen.insert(canonical_sequence(&sequence))
        {
            selected_strong_redundant_filtered_records += 1;
            continue;
        }
        let record = &mut records[index];
        record.header.push_str(&format!(
            " component_spanning_final_selected_strong_phased_overhang=1 \
             selected_strong_overhang_anchor_bases={} \
             selected_strong_overhang_prefix_bases={} \
             selected_strong_overhang_suffix_bases={} \
             selected_strong_overhang_prefix_raw_support={} \
             selected_strong_overhang_prefix_compatible_support={} \
             selected_strong_overhang_prefix_mate_support={} \
             selected_strong_overhang_suffix_raw_support={} \
             selected_strong_overhang_suffix_compatible_support={} \
             selected_strong_overhang_suffix_mate_support={} original_record={}",
            CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES,
            prefix_sequence.len(),
            suffix_sequence.len(),
            prefix.as_ref().map_or(0, |choice| choice.raw_support),
            prefix.as_ref().map_or(0, |choice| choice.support),
            prefix
                .as_ref()
                .map_or(0, |choice| choice.mate_source_support),
            suffix.as_ref().map_or(0, |choice| choice.raw_support),
            suffix.as_ref().map_or(0, |choice| choice.support),
            suffix
                .as_ref()
                .map_or(0, |choice| choice.mate_source_support),
            record.name,
        ));
        record.seq = sequence;
        selected_strong_replaced_records += 1;
        selected_strong_prefix_bases += prefix_sequence.len();
        selected_strong_suffix_bases += suffix_sequence.len();
    }
    let proper_mate_unique = apply_final_supported_phased_overhang_proposals(
        &mut records,
        proper_mate_unique_proposals,
        &mut seen,
        FinalSupportedPhasedOverhangKind::ProperMateUnique,
    );
    let mut transformed_nested_scan_passes = usize::from(!transformed_nested_eligible.is_empty());
    let transformed_nested_first_round = apply_final_supported_phased_overhang_proposals(
        &mut records,
        transformed_nested_proposals,
        &mut seen,
        FinalSupportedPhasedOverhangKind::TransformedNested { round: 1 },
    );
    let mut transformed_nested_second_round = FinalSupportedPhasedOverhangApplyResult::default();
    let mut transformed_nested_second_round_candidate_records = 0_usize;
    if FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MAX_ROUNDS > 1
        && !transformed_nested_first_round.replaced_indices.is_empty()
    {
        transformed_nested_scan_passes += 1;
        let second_round_candidates = collect_final_long_prefix_phased_overhang_candidates(
            &records,
            &transformed_nested_first_round.replaced_indices,
            left,
            right,
            revcomp_left,
            revcomp_right,
            k,
        )?;
        let second_round_proposals = collect_final_transformed_nested_phased_overhang_proposals(
            &second_round_candidates,
            &transformed_nested_first_round.replaced_indices,
        );
        transformed_nested_second_round_candidate_records = second_round_proposals.len();
        transformed_nested_second_round = apply_final_supported_phased_overhang_proposals(
            &mut records,
            second_round_proposals,
            &mut seen,
            FinalSupportedPhasedOverhangKind::TransformedNested { round: 2 },
        );
    }
    Ok(FinalLongPrefixPhasedOverhangResult {
        records,
        eligible_records: eligible.len(),
        candidate_sides,
        replaced_records,
        redundant_filtered_records,
        prefix_bases,
        suffix_bases,
        selected_two_sided_eligible_records: selected_two_sided_eligible.len(),
        selected_two_sided_candidate_records,
        selected_two_sided_replaced_records,
        selected_two_sided_redundant_filtered_records,
        selected_two_sided_prefix_bases,
        selected_two_sided_suffix_bases,
        selected_strong_candidate_records,
        selected_strong_replaced_records,
        selected_strong_redundant_filtered_records,
        selected_strong_prefix_bases,
        selected_strong_suffix_bases,
        proper_mate_unique_eligible_records: proper_mate_unique_eligible.len(),
        proper_mate_unique_candidate_records,
        proper_mate_unique_replaced_records: proper_mate_unique.replaced_records,
        proper_mate_unique_redundant_filtered_records: proper_mate_unique
            .redundant_filtered_records,
        proper_mate_unique_prefix_bases: proper_mate_unique.prefix_bases,
        proper_mate_unique_suffix_bases: proper_mate_unique.suffix_bases,
        transformed_nested_eligible_records: transformed_nested_eligible.len(),
        transformed_nested_candidate_records,
        transformed_nested_replaced_records: transformed_nested_first_round.replaced_records,
        transformed_nested_redundant_filtered_records: transformed_nested_first_round
            .redundant_filtered_records,
        transformed_nested_prefix_bases: transformed_nested_first_round.prefix_bases,
        transformed_nested_suffix_bases: transformed_nested_first_round.suffix_bases,
        transformed_nested_scan_passes,
        transformed_nested_second_round_candidate_records,
        transformed_nested_second_round_replaced_records: transformed_nested_second_round
            .replaced_records,
        transformed_nested_second_round_redundant_filtered_records: transformed_nested_second_round
            .redundant_filtered_records,
        transformed_nested_second_round_prefix_bases: transformed_nested_second_round.prefix_bases,
        transformed_nested_second_round_suffix_bases: transformed_nested_second_round.suffix_bases,
    })
}

#[derive(Clone, Debug)]
struct FinalSameProvenanceNearContainmentProposal {
    seq: Vec<u8>,
    gene: String,
    component: String,
    left_record: String,
    right_record: String,
    source_path: String,
    overlap: usize,
    left_added: usize,
    right_added: usize,
}

#[derive(Clone, Copy, Debug, Default)]
struct FinalSameProvenanceNearContainmentStats {
    candidate_records: usize,
    added_records: usize,
    novel_bases: usize,
}

fn oriented_final_source_path(record: &Record, reverse: bool) -> String {
    let source_path = header_value(&record.header, "proper_mate_source_path")
        .map(str::to_string)
        .unwrap_or_else(|| format!("{}+", record.name));
    if !reverse {
        return source_path;
    }
    source_path
        .split(',')
        .rev()
        .map(|member| {
            member
                .strip_suffix('+')
                .map(|name| format!("{name}-"))
                .or_else(|| member.strip_suffix('-').map(|name| format!("{name}+")))
                .unwrap_or_else(|| member.to_string())
        })
        .collect::<Vec<_>>()
        .join(",")
}

fn final_same_provenance_near_containment_overlap(
    left: &[u8],
    right: &[u8],
) -> Option<(usize, usize, usize)> {
    let maximum = left
        .len()
        .saturating_sub(1)
        .min(right.len().saturating_sub(1));
    let reciprocal_left = left
        .len()
        .saturating_mul(FINAL_SAME_PROVENANCE_NEAR_CONTAINMENT_MIN_RECIPROCAL_OVERLAP_PERCENT)
        .div_ceil(100);
    let reciprocal_right = right
        .len()
        .saturating_mul(FINAL_SAME_PROVENANCE_NEAR_CONTAINMENT_MIN_RECIPROCAL_OVERLAP_PERCENT)
        .div_ceil(100);
    let minimum = FINAL_SAME_PROVENANCE_NEAR_CONTAINMENT_MIN_OVERLAP_BASES
        .max(
            left.len()
                .saturating_sub(FINAL_SAME_PROVENANCE_NEAR_CONTAINMENT_MAX_ADDED_EACH_SIDE),
        )
        .max(
            right
                .len()
                .saturating_sub(FINAL_SAME_PROVENANCE_NEAR_CONTAINMENT_MAX_ADDED_EACH_SIDE),
        )
        .max(reciprocal_left)
        .max(reciprocal_right);
    if minimum > maximum {
        return None;
    }
    (minimum..=maximum).rev().find_map(|overlap| {
        (left[left.len() - overlap..] == right[..overlap]).then_some((
            overlap,
            left.len() - overlap,
            right.len() - overlap,
        ))
    })
}

fn append_final_same_provenance_near_containment_unions(
    mut records: Vec<Record>,
) -> (Vec<Record>, FinalSameProvenanceNearContainmentStats) {
    let mut seen_sequences = records
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect::<HashSet<_>>();
    let mut proposals = Vec::<FinalSameProvenanceNearContainmentProposal>::new();
    let mut gene_records = BTreeMap::<String, Vec<usize>>::new();
    for (index, record) in records.iter().enumerate() {
        gene_records
            .entry(record.gene.clone())
            .or_default()
            .push(index);
    }
    for group in gene_records.values() {
        for &left in group {
            for left_reverse in [false, true] {
                let left_seq = if left_reverse {
                    dna::revcomp(&records[left].seq)
                } else {
                    records[left].seq.clone()
                };
                let left_source_path = oriented_final_source_path(&records[left], left_reverse);
                for &right in group {
                    if left == right {
                        continue;
                    }
                    for right_reverse in [false, true] {
                        let right_source_path =
                            oriented_final_source_path(&records[right], right_reverse);
                        if left_source_path != right_source_path {
                            continue;
                        }
                        let right_seq = if right_reverse {
                            dna::revcomp(&records[right].seq)
                        } else {
                            records[right].seq.clone()
                        };
                        let Some((overlap, left_added, right_added)) =
                            final_same_provenance_near_containment_overlap(&left_seq, &right_seq)
                        else {
                            continue;
                        };
                        let mut seq = Vec::with_capacity(left_seq.len() + right_added);
                        seq.extend_from_slice(&left_seq);
                        seq.extend_from_slice(&right_seq[overlap..]);
                        if !seen_sequences.insert(canonical_sequence(&seq)) {
                            continue;
                        }
                        proposals.push(FinalSameProvenanceNearContainmentProposal {
                            seq,
                            gene: records[left].gene.clone(),
                            component: records[left].component.clone(),
                            left_record: format!(
                                "{}{}",
                                records[left].name,
                                if left_reverse { '-' } else { '+' }
                            ),
                            right_record: format!(
                                "{}{}",
                                records[right].name,
                                if right_reverse { '-' } else { '+' }
                            ),
                            source_path: left_source_path.clone(),
                            overlap,
                            left_added,
                            right_added,
                        });
                    }
                }
            }
        }
    }
    proposals.sort_by(|left, right| {
        left.gene
            .cmp(&right.gene)
            .then_with(|| left.seq.cmp(&right.seq))
            .then_with(|| left.left_record.cmp(&right.left_record))
            .then_with(|| left.right_record.cmp(&right.right_record))
    });
    let mut next_isoforms = BTreeMap::<String, usize>::new();
    for record in &records {
        let next = next_isoforms.entry(record.gene.clone()).or_insert(1);
        *next = (*next).max(record.isoform.saturating_add(1));
    }
    let mut stats = FinalSameProvenanceNearContainmentStats {
        candidate_records: proposals.len(),
        ..FinalSameProvenanceNearContainmentStats::default()
    };
    for proposal in proposals {
        let isoform = *next_isoforms.entry(proposal.gene.clone()).or_insert(1);
        *next_isoforms
            .get_mut(&proposal.gene)
            .expect("near-containment isoform counter inserted") += 1;
        let name = format!("{}_i{isoform}", proposal.gene);
        stats.added_records += 1;
        stats.novel_bases += proposal.left_added.min(proposal.right_added);
        records.push(Record {
            name: name.clone(),
            header: format!(
                "{name} component_spanning_final_same_provenance_near_containment_union=1 \
                 near_containment_left_record={} near_containment_right_record={} \
                 near_containment_source_path={} near_containment_overlap_bases={} \
                 near_containment_left_added_bases={} near_containment_right_added_bases={}",
                proposal.left_record,
                proposal.right_record,
                proposal.source_path,
                proposal.overlap,
                proposal.left_added,
                proposal.right_added,
            ),
            seq: proposal.seq,
            gene: proposal.gene,
            component: proposal.component,
            isoform,
        });
    }
    (records, stats)
}

#[derive(Clone, Debug, Eq, Hash, PartialEq)]
struct FinalCrossIsoformInternalCompletionFamily {
    gene: String,
    source: String,
    first_terminal: String,
    second_terminal: String,
}

#[derive(Clone, Debug)]
struct FinalCrossIsoformInternalCompletionProposal {
    candidate_index: usize,
    seq: Vec<u8>,
    gene: String,
    component: String,
    incumbent: String,
    source_member: String,
    members: String,
    support: ProperMateSupport,
    added_bases: usize,
    kmer_intersection: usize,
    kmer_union: usize,
}

#[derive(Clone, Copy, Debug, Default)]
struct FinalCrossIsoformInternalCompletionStats {
    structural_candidates: usize,
    family_dominated_candidates: usize,
    eligible_candidates: usize,
    added_records: usize,
    added_bases: usize,
}

fn final_cross_isoform_internal_completion_family(
    candidate: &ComponentSpanningPath,
    gene: &str,
    source_genes: &HashMap<&str, &str>,
) -> Option<(FinalCrossIsoformInternalCompletionFamily, String)> {
    let first = candidate.members.first()?;
    let last = candidate.members.last()?;
    let (source, source_member) =
        final_cross_isoform_internal_completion_native_source(candidate, source_genes)?;
    let mut terminals = [
        first.trim_end_matches(['+', '-']).to_string(),
        last.trim_end_matches(['+', '-']).to_string(),
    ];
    terminals.sort();
    Some((
        FinalCrossIsoformInternalCompletionFamily {
            gene: gene.to_string(),
            source: source.to_string(),
            first_terminal: terminals[0].clone(),
            second_terminal: terminals[1].clone(),
        },
        source_member.to_string(),
    ))
}

fn final_cross_isoform_internal_completion_native_source<'a>(
    candidate: &'a ComponentSpanningPath,
    source_genes: &HashMap<&str, &str>,
) -> Option<(&'a str, &'a str)> {
    let mut native = candidate.members.iter().filter_map(|member| {
        let source = member.trim_end_matches(['+', '-']);
        source_genes
            .contains_key(source)
            .then_some((source, member.as_str()))
    });
    let source = native.next()?;
    native.next().is_none().then_some(source)
}

fn final_cross_isoform_internal_completion_is_structural(
    candidate: &ComponentSpanningPath,
) -> bool {
    candidate.members.len() == 4
        && candidate
            .members
            .first()
            .is_some_and(|member| member.contains("_read_unitig"))
        && candidate
            .members
            .last()
            .is_some_and(|member| member.contains("_read_unitig"))
        && candidate
            .members
            .iter()
            .filter(|member| member.contains("_read_unitig"))
            .count()
            == 2
        && candidate
            .members
            .iter()
            .filter(|member| member.contains("_bridge"))
            .count()
            == 1
}

fn final_cross_isoform_internal_completion_is_better(
    candidate: &FinalCrossIsoformInternalCompletionProposal,
    incumbent: &FinalCrossIsoformInternalCompletionProposal,
) -> bool {
    let candidate_jaccard = (candidate.kmer_intersection as u128) * (incumbent.kmer_union as u128);
    let incumbent_jaccard = (incumbent.kmer_intersection as u128) * (candidate.kmer_union as u128);
    candidate_jaccard
        .cmp(&incumbent_jaccard)
        .then_with(|| incumbent.added_bases.cmp(&candidate.added_bases))
        .then_with(|| candidate.support.raw.cmp(&incumbent.support.raw))
        .then_with(|| incumbent.seq.cmp(&candidate.seq))
        .then_with(|| incumbent.candidate_index.cmp(&candidate.candidate_index))
        == Ordering::Greater
}

fn append_final_cross_isoform_internal_completions(
    mut records: Vec<Record>,
    candidates: &[ComponentSpanningPath],
    supports: &[ProperMateSupport],
    candidate_genes: &[Option<String>],
    sources: &[Record],
    k: usize,
) -> (Vec<Record>, FinalCrossIsoformInternalCompletionStats) {
    let source_genes = sources
        .iter()
        .map(|source| (source.name.as_str(), source.gene.as_str()))
        .collect::<HashMap<_, _>>();
    let mut family_max_support =
        HashMap::<FinalCrossIsoformInternalCompletionFamily, ProperMateSupport>::new();
    for (index, candidate) in candidates.iter().enumerate() {
        let Some(gene) = candidate_genes.get(index).and_then(Option::as_deref) else {
            continue;
        };
        let Some((family, _source_member)) =
            final_cross_isoform_internal_completion_family(candidate, gene, &source_genes)
        else {
            continue;
        };
        let support = supports.get(index).copied().unwrap_or_default();
        let maximum = family_max_support.entry(family).or_default();
        maximum.raw = maximum.raw.max(support.raw);
        maximum.fractional = maximum.fractional.max(support.fractional);
    }

    let seen_sequences = records
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect::<HashSet<_>>();
    let mut proposals = BTreeMap::<String, FinalCrossIsoformInternalCompletionProposal>::new();
    let mut stats = FinalCrossIsoformInternalCompletionStats::default();
    for (index, candidate) in candidates.iter().enumerate() {
        let Some(gene) = candidate_genes.get(index).and_then(Option::as_deref) else {
            continue;
        };
        let Some((family, source_member)) =
            final_cross_isoform_internal_completion_family(candidate, gene, &source_genes)
        else {
            continue;
        };
        if source_genes.get(family.source.as_str()).copied() != Some(gene)
            || !final_cross_isoform_internal_completion_is_structural(candidate)
        {
            continue;
        }
        stats.structural_candidates += 1;
        let support = supports.get(index).copied().unwrap_or_default();
        if support.raw < FINAL_CROSS_ISOFORM_INTERNAL_COMPLETION_MIN_RAW_SUPPORT {
            continue;
        }
        let maximum = family_max_support.get(&family).copied().unwrap_or_default();
        if support.raw != maximum.raw || support.fractional != maximum.fractional {
            stats.family_dominated_candidates += 1;
            continue;
        }
        if seen_sequences.contains(&canonical_sequence(&candidate.seq)) {
            continue;
        }

        let same_gene_records = records
            .iter()
            .filter(|record| record.gene == gene)
            .collect::<Vec<_>>();
        if same_gene_records.len() != FINAL_CROSS_ISOFORM_INTERNAL_COMPLETION_MAX_FINAL_GENE_RECORDS
        {
            continue;
        }
        let reverse = dna::revcomp(&candidate.seq);
        let contained = same_gene_records
            .into_iter()
            .filter(|record| {
                contains(&candidate.seq, &record.seq) || contains(&reverse, &record.seq)
            })
            .collect::<Vec<_>>();
        if contained.len() != 1 || contained[0].name == family.source {
            continue;
        }
        let added_bases = candidate.seq.len().saturating_sub(contained[0].seq.len());
        if !(1..=FINAL_CROSS_ISOFORM_INTERNAL_COMPLETION_MAX_ADDED_BASES).contains(&added_bases) {
            continue;
        }
        let candidate_kmers = canonical_kmer_set(&candidate.seq, k);
        let incumbent_kmers = canonical_kmer_set(&contained[0].seq, k);
        let kmer_intersection = candidate_kmers.intersection(&incumbent_kmers).count();
        let kmer_union = candidate_kmers.len() + incumbent_kmers.len() - kmer_intersection;
        if kmer_union == 0
            || kmer_intersection.saturating_mul(1_000)
                < kmer_union.saturating_mul(
                    FINAL_CROSS_ISOFORM_INTERNAL_COMPLETION_MIN_KMER_JACCARD_PERMILLE,
                )
        {
            continue;
        }
        stats.eligible_candidates += 1;
        let proposal = FinalCrossIsoformInternalCompletionProposal {
            candidate_index: index,
            seq: candidate.seq.clone(),
            gene: gene.to_string(),
            component: candidate.component.clone(),
            incumbent: contained[0].name.clone(),
            source_member,
            members: candidate.members.join(","),
            support,
            added_bases,
            kmer_intersection,
            kmer_union,
        };
        match proposals.get_mut(gene) {
            Some(incumbent)
                if final_cross_isoform_internal_completion_is_better(&proposal, incumbent) =>
            {
                *incumbent = proposal;
            }
            None => {
                proposals.insert(gene.to_string(), proposal);
            }
            _ => {}
        }
    }

    let mut next_isoforms = BTreeMap::<String, usize>::new();
    for record in &records {
        let next = next_isoforms.entry(record.gene.clone()).or_insert(1);
        *next = (*next).max(record.isoform.saturating_add(1));
    }
    for proposal in proposals.into_values() {
        let isoform = *next_isoforms.entry(proposal.gene.clone()).or_insert(1);
        *next_isoforms
            .get_mut(&proposal.gene)
            .expect("cross-isoform internal completion counter inserted") += 1;
        let name = format!("{}_i{isoform}", proposal.gene);
        stats.added_records += 1;
        stats.added_bases += proposal.added_bases;
        records.push(Record {
            name: name.clone(),
            header: format!(
                "{name} component_spanning_final_cross_isoform_internal_completion=1 \
                 internal_completion_candidate_index={} internal_completion_incumbent_record={} \
                 proper_mate_source_path={} internal_completion_path_records={} \
                 proper_mate_support={} proper_mate_unique_support={} \
                 proper_mate_fractional_support={} internal_completion_added_bases={} \
                 internal_completion_kmer_intersection={} internal_completion_kmer_union={}",
                proposal.candidate_index,
                proposal.incumbent,
                proposal.source_member,
                proposal.members,
                proposal.support.raw,
                proposal.support.unique,
                proposal.support.fractional,
                proposal.added_bases,
                proposal.kmer_intersection,
                proposal.kmer_union,
            ),
            seq: proposal.seq,
            gene: proposal.gene,
            component: proposal.component,
            isoform,
        });
    }
    (records, stats)
}

#[derive(Clone, Debug)]
struct FinalCrossSourceNestedInternalCompletionProposal {
    candidate_index: usize,
    corroborator_indices: Vec<usize>,
    corroborator_sources: Vec<String>,
    incumbent: usize,
    seq: Vec<u8>,
    source_member: String,
    members: String,
    support: ProperMateSupport,
    added_bases: usize,
    kmer_intersection: usize,
    kmer_union: usize,
}

#[derive(Clone, Copy, Debug, Default)]
struct FinalCrossSourceNestedInternalCompletionStats {
    structural_candidates: usize,
    corroborated_candidates: usize,
    replaced_records: usize,
    added_bases: usize,
}

fn final_candidate_contained_record_indices(
    candidate: &[u8],
    final_indices: &[usize],
    records: &[Record],
) -> Vec<usize> {
    let mut reverse = None;
    final_indices
        .iter()
        .copied()
        .filter(|&index| {
            contains(candidate, &records[index].seq)
                || contains(
                    reverse.get_or_insert_with(|| dna::revcomp(candidate)),
                    &records[index].seq,
                )
        })
        .collect()
}

fn final_candidate_matches_existing_sequence(candidate: &[u8], records: &[Record]) -> bool {
    let mut reverse = None;
    records.iter().any(|record| {
        candidate.len() == record.seq.len()
            && (candidate == record.seq.as_slice()
                || reverse
                    .get_or_insert_with(|| dna::revcomp(candidate))
                    .as_slice()
                    == record.seq.as_slice())
    })
}

fn final_candidate_max_kmer_jaccard(
    candidate: &[u8],
    final_indices: &[usize],
    records: &[Record],
    k: usize,
) -> Option<(usize, usize)> {
    let candidate_kmers = canonical_kmer_set(candidate, k);
    if candidate_kmers.is_empty() {
        return None;
    }
    final_indices
        .iter()
        .filter_map(|&index| {
            let final_kmers = canonical_kmer_set(&records[index].seq, k);
            let intersection = candidate_kmers.intersection(&final_kmers).count();
            let union = candidate_kmers.len() + final_kmers.len() - intersection;
            (union > 0).then_some((intersection, union))
        })
        .max_by(|left, right| {
            ((left.0 as u128) * (right.1 as u128)).cmp(&((right.0 as u128) * (left.1 as u128)))
        })
}

fn final_cross_source_nested_internal_completion_is_better(
    candidate: &FinalCrossSourceNestedInternalCompletionProposal,
    incumbent: &FinalCrossSourceNestedInternalCompletionProposal,
) -> bool {
    candidate
        .corroborator_indices
        .len()
        .cmp(&incumbent.corroborator_indices.len())
        .then_with(|| candidate.support.raw.cmp(&incumbent.support.raw))
        .then_with(|| {
            candidate
                .support
                .fractional
                .cmp(&incumbent.support.fractional)
        })
        .then_with(|| candidate.seq.len().cmp(&incumbent.seq.len()))
        .then_with(|| incumbent.seq.cmp(&candidate.seq))
        .then_with(|| incumbent.candidate_index.cmp(&candidate.candidate_index))
        == Ordering::Greater
}

fn replace_final_cross_source_nested_internal_completions(
    mut records: Vec<Record>,
    candidates: &[ComponentSpanningPath],
    supports: &[ProperMateSupport],
    candidate_genes: &[Option<String>],
    sources: &[Record],
    observed_read_length: usize,
    k: usize,
) -> (Vec<Record>, FinalCrossSourceNestedInternalCompletionStats) {
    let mut target_indices = candidates
        .iter()
        .enumerate()
        .filter(|(index, candidate)| {
            candidate_genes.get(*index).is_some_and(Option::is_some)
                && final_cross_isoform_internal_completion_is_structural(candidate)
                && supports.get(*index).copied().unwrap_or_default().raw
                    >= FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_RAW_SUPPORT
        })
        .map(|(index, _candidate)| index)
        .collect::<Vec<_>>();
    if target_indices.is_empty() {
        return (
            records,
            FinalCrossSourceNestedInternalCompletionStats::default(),
        );
    }

    target_indices.retain(|&index| {
        let gene = candidate_genes[index]
            .as_deref()
            .expect("nested completion target has an assigned gene");
        records
            .iter()
            .filter(|record| record.gene == gene)
            .take(FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MAX_FINAL_GENE_RECORDS + 1)
            .count()
            == FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MAX_FINAL_GENE_RECORDS
    });
    if target_indices.is_empty() {
        return (
            records,
            FinalCrossSourceNestedInternalCompletionStats::default(),
        );
    }

    let source_genes = sources
        .iter()
        .map(|source| (source.name.as_str(), source.gene.as_str()))
        .collect::<HashMap<_, _>>();
    target_indices.retain(|&index| {
        let gene = candidate_genes[index]
            .as_deref()
            .expect("nested completion target has an assigned gene");
        final_cross_isoform_internal_completion_native_source(&candidates[index], &source_genes)
            .is_some_and(|(source, _source_member)| source_genes.get(source).copied() == Some(gene))
    });
    if target_indices.is_empty() {
        return (
            records,
            FinalCrossSourceNestedInternalCompletionStats::default(),
        );
    }

    let target_genes = target_indices
        .iter()
        .map(|&index| {
            candidate_genes[index]
                .as_deref()
                .expect("nested completion target has an assigned gene")
        })
        .collect::<HashSet<_>>();
    let mut final_by_gene = HashMap::<&str, Vec<usize>>::new();
    for (index, record) in records.iter().enumerate() {
        if target_genes.contains(record.gene.as_str()) {
            final_by_gene
                .entry(record.gene.as_str())
                .or_default()
                .push(index);
        }
    }
    let mut candidates_by_gene = HashMap::<&str, Vec<usize>>::new();
    for (index, gene) in candidate_genes.iter().enumerate() {
        if let Some(gene) = gene.as_deref() {
            if target_genes.contains(gene) {
                candidates_by_gene.entry(gene).or_default().push(index);
            }
        }
    }
    let max_added_bases = observed_read_length
        .saturating_mul(FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MAX_ADDED_READ_LENGTHS);
    let mut proposals = BTreeMap::<String, FinalCrossSourceNestedInternalCompletionProposal>::new();
    let mut stats = FinalCrossSourceNestedInternalCompletionStats::default();

    for candidate_index in target_indices {
        let candidate = &candidates[candidate_index];
        let Some(gene) = candidate_genes
            .get(candidate_index)
            .and_then(Option::as_deref)
        else {
            continue;
        };
        let Some(final_indices) = final_by_gene.get(gene) else {
            continue;
        };
        if final_indices.len()
            != FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MAX_FINAL_GENE_RECORDS
            || !final_cross_isoform_internal_completion_is_structural(candidate)
        {
            continue;
        }
        let Some((source, source_member)) =
            final_cross_isoform_internal_completion_native_source(candidate, &source_genes)
        else {
            continue;
        };
        if source_genes.get(source).copied() != Some(gene) {
            continue;
        }
        let support = supports.get(candidate_index).copied().unwrap_or_default();
        if support.raw < FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_RAW_SUPPORT {
            continue;
        }
        if final_candidate_matches_existing_sequence(&candidate.seq, &records) {
            continue;
        }
        let contained =
            final_candidate_contained_record_indices(&candidate.seq, final_indices, &records);
        if contained.len() != 1 || records[contained[0]].name == source {
            continue;
        }
        let added_bases = candidate
            .seq
            .len()
            .saturating_sub(records[contained[0]].seq.len());
        if !(FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_ADDED_BASES..=max_added_bases)
            .contains(&added_bases)
        {
            continue;
        }
        let Some((kmer_intersection, kmer_union)) =
            final_candidate_max_kmer_jaccard(&candidate.seq, final_indices, &records, k)
        else {
            continue;
        };
        if kmer_intersection.saturating_mul(1_000)
            < kmer_union.saturating_mul(
                FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_KMER_JACCARD_PERMILLE,
            )
        {
            continue;
        }
        stats.structural_candidates += 1;

        let mut corroborator_indices = Vec::new();
        let mut corroborator_sources = Vec::new();
        for &other_index in candidates_by_gene
            .get(gene)
            .map(Vec::as_slice)
            .unwrap_or_default()
        {
            if other_index == candidate_index {
                continue;
            }
            let other = &candidates[other_index];
            let Some((other_source, other_source_member)) =
                final_cross_isoform_internal_completion_native_source(other, &source_genes)
            else {
                continue;
            };
            if other_source == source || source_genes.get(other_source).copied() != Some(gene) {
                continue;
            }
            let other_support = supports.get(other_index).copied().unwrap_or_default();
            if u128::from(other_support.raw) * 100
                < u128::from(support.raw)
                    * u128::from(
                        FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_CORROBORATOR_SUPPORT_PERCENT,
                    )
                || u128::from(other_support.fractional) * 100
                    < u128::from(support.fractional)
                        * u128::from(
                            FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_CORROBORATOR_SUPPORT_PERCENT,
                        )
            {
                continue;
            }
            let Some(delta) = candidate.seq.len().checked_sub(other.seq.len()) else {
                continue;
            };
            if !(1..=FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MAX_NESTED_DELTA_BASES)
                .contains(&delta)
            {
                continue;
            }
            let other_contained =
                final_candidate_contained_record_indices(&other.seq, final_indices, &records);
            if other_contained.as_slice() != contained.as_slice()
                || records[other_contained[0]].name == other_source
            {
                continue;
            }
            let other_reverse = dna::revcomp(&other.seq);
            if !contains(&candidate.seq, &other.seq) && !contains(&candidate.seq, &other_reverse) {
                continue;
            }
            corroborator_indices.push(other_index);
            corroborator_sources.push(other_source_member.to_string());
        }
        if corroborator_indices.is_empty() {
            continue;
        }
        stats.corroborated_candidates += 1;
        let proposal = FinalCrossSourceNestedInternalCompletionProposal {
            candidate_index,
            corroborator_indices,
            corroborator_sources,
            incumbent: contained[0],
            seq: candidate.seq.clone(),
            source_member: source_member.to_string(),
            members: candidate.members.join(","),
            support,
            added_bases,
            kmer_intersection,
            kmer_union,
        };
        match proposals.get_mut(gene) {
            Some(incumbent)
                if final_cross_source_nested_internal_completion_is_better(
                    &proposal, incumbent,
                ) =>
            {
                *incumbent = proposal;
            }
            None => {
                proposals.insert(gene.to_string(), proposal);
            }
            _ => {}
        }
    }

    drop(final_by_gene);
    for proposal in proposals.into_values() {
        let incumbent = &mut records[proposal.incumbent];
        let oriented = if contains(&proposal.seq, &incumbent.seq) {
            proposal.seq
        } else {
            dna::revcomp(&proposal.seq)
        };
        incumbent.seq = oriented;
        incumbent.header.push_str(&format!(
            " component_spanning_final_cross_source_nested_internal_completion=1 \
             nested_completion_candidate_index={} nested_completion_corroborator_indices={} \
             nested_completion_target_source_path={} nested_completion_corroborator_source_paths={} \
             nested_completion_path_records={} nested_completion_proper_mate_support={} \
             nested_completion_proper_mate_fractional_support={} nested_completion_added_bases={} \
             nested_completion_kmer_intersection={} nested_completion_kmer_union={}",
            proposal.candidate_index,
            proposal
                .corroborator_indices
                .iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(","),
            proposal.source_member,
            proposal.corroborator_sources.join(","),
            proposal.members,
            proposal.support.raw,
            proposal.support.fractional,
            proposal.added_bases,
            proposal.kmer_intersection,
            proposal.kmer_union,
        ));
        stats.replaced_records += 1;
        stats.added_bases += proposal.added_bases;
    }
    (records, stats)
}

#[derive(Clone, Debug)]
struct FinalBridgeRectangleCompletionProposal {
    candidate_index: usize,
    family_candidate_indices: Vec<usize>,
    seq: Vec<u8>,
    gene: String,
    component: String,
    incumbent: String,
    source_member: String,
    members: String,
    support: ProperMateSupport,
    first_edge_pair_support: u64,
    second_edge_pair_support: u64,
    added_bases: usize,
    kmer_intersection: usize,
    kmer_union: usize,
}

#[derive(Clone, Copy, Debug, Default)]
struct FinalBridgeRectangleCompletionStats {
    structural_families: usize,
    complete_rectangles: usize,
    missing_cell_candidates: usize,
    corroborated_candidates: usize,
    added_records: usize,
    added_bases: usize,
}

fn final_bridge_rectangle_cells<'a>(
    family: &[usize],
    candidates: &'a [ComponentSpanningPath],
) -> Option<BTreeMap<(&'a str, &'a str), usize>> {
    if family.len() != 4 {
        return None;
    }
    let mut cells = BTreeMap::new();
    let mut first_bridges = BTreeSet::new();
    let mut second_bridges = BTreeSet::new();
    for &index in family {
        let candidate = candidates.get(index)?;
        let first = candidate.members.get(2)?.as_str();
        let second = candidate.members.get(3)?.as_str();
        if cells.insert((first, second), index).is_some() {
            return None;
        }
        first_bridges.insert(first);
        second_bridges.insert(second);
    }
    if first_bridges.len() != 2
        || second_bridges.len() != 2
        || first_bridges.iter().any(|first| {
            second_bridges
                .iter()
                .any(|second| !cells.contains_key(&(*first, *second)))
        })
    {
        return None;
    }
    Some(cells)
}

fn final_bridge_rectangle_candidate_is_present(
    candidate: &[u8],
    final_indices: &[usize],
    records: &[Record],
) -> bool {
    let mut reverse = None;
    final_indices.iter().any(|&index| {
        candidate.len() == records[index].seq.len()
            && (candidate == records[index].seq.as_slice()
                || reverse
                    .get_or_insert_with(|| dna::revcomp(candidate))
                    .as_slice()
                    == records[index].seq.as_slice())
    })
}

fn final_bridge_rectangle_edge_pair_support(
    target: usize,
    adjacent: usize,
    family: &[usize],
    equivalence_classes: &[ProperMateEquivalenceClass],
) -> u64 {
    equivalence_classes
        .iter()
        .filter(|class| {
            class.candidates.binary_search(&target).is_ok()
                && class.candidates.binary_search(&adjacent).is_ok()
                && family
                    .iter()
                    .filter(|candidate| class.candidates.binary_search(candidate).is_ok())
                    .count()
                    == 2
        })
        .map(|class| u64::from(class.count))
        .sum()
}

fn final_bridge_rectangle_completion_is_better(
    candidate: &FinalBridgeRectangleCompletionProposal,
    incumbent: &FinalBridgeRectangleCompletionProposal,
) -> bool {
    let candidate_min_edge = candidate
        .first_edge_pair_support
        .min(candidate.second_edge_pair_support);
    let incumbent_min_edge = incumbent
        .first_edge_pair_support
        .min(incumbent.second_edge_pair_support);
    candidate_min_edge
        .cmp(&incumbent_min_edge)
        .then_with(|| candidate.support.raw.cmp(&incumbent.support.raw))
        .then_with(|| {
            candidate
                .support
                .fractional
                .cmp(&incumbent.support.fractional)
        })
        .then_with(|| {
            ((candidate.kmer_intersection as u128) * (incumbent.kmer_union as u128))
                .cmp(&((incumbent.kmer_intersection as u128) * (candidate.kmer_union as u128)))
        })
        .then_with(|| candidate.seq.len().cmp(&incumbent.seq.len()))
        .then_with(|| incumbent.seq.cmp(&candidate.seq))
        .then_with(|| incumbent.candidate_index.cmp(&candidate.candidate_index))
        == Ordering::Greater
}

fn append_final_bridge_rectangle_completions(
    mut records: Vec<Record>,
    candidates: &[ComponentSpanningPath],
    supports: &[ProperMateSupport],
    equivalence_classes: &[ProperMateEquivalenceClass],
    candidate_genes: &[Option<String>],
    sources: &[Record],
    k: usize,
) -> (Vec<Record>, FinalBridgeRectangleCompletionStats) {
    let mut frames = BTreeMap::<(&str, &str, &str, &str), Vec<usize>>::new();
    for (index, candidate) in candidates.iter().enumerate() {
        let Some(gene) = candidate_genes.get(index).and_then(Option::as_deref) else {
            continue;
        };
        if candidate.members.len() != 5
            || !candidate.members[0].contains("_read_unitig")
            || !candidate.members[4].contains("_read_unitig")
            || !candidate.members[2].contains("_bridge")
            || !candidate.members[3].contains("_bridge")
        {
            continue;
        }
        frames
            .entry((
                gene,
                candidate.members[0].as_str(),
                candidate.members[1].as_str(),
                candidate.members[4].as_str(),
            ))
            .or_default()
            .push(index);
    }

    let mut stats = FinalBridgeRectangleCompletionStats::default();
    let mut families = Vec::new();
    for family in frames.into_values().filter(|family| family.len() == 4) {
        stats.structural_families += 1;
        if final_bridge_rectangle_cells(&family, candidates).is_some() {
            stats.complete_rectangles += 1;
            families.push(family);
        }
    }
    if families.is_empty() {
        return (records, stats);
    }

    let source_genes = OnceCell::new();
    let mut proposals = BTreeMap::<String, FinalBridgeRectangleCompletionProposal>::new();
    for family in families {
        let first = family[0];
        let Some(gene) = candidate_genes.get(first).and_then(Option::as_deref) else {
            continue;
        };
        let final_indices = records
            .iter()
            .enumerate()
            .filter_map(|(index, record)| (record.gene == gene).then_some(index))
            .collect::<Vec<_>>();
        if !(FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_FINAL_GENE_RECORDS
            ..=FINAL_BRIDGE_RECTANGLE_COMPLETION_MAX_FINAL_GENE_RECORDS)
            .contains(&final_indices.len())
        {
            continue;
        }
        let Some(cells) = final_bridge_rectangle_cells(&family, candidates) else {
            continue;
        };
        let missing = family
            .iter()
            .copied()
            .filter(|&index| {
                !final_bridge_rectangle_candidate_is_present(
                    &candidates[index].seq,
                    &final_indices,
                    &records,
                )
            })
            .collect::<Vec<_>>();
        if missing.len() != 1 {
            continue;
        }
        let source_genes = source_genes.get_or_init(|| {
            sources
                .iter()
                .map(|source| (source.name.as_str(), source.gene.as_str()))
                .collect::<HashMap<_, _>>()
        });
        if !family.iter().all(|&index| {
            final_cross_isoform_internal_completion_native_source(&candidates[index], source_genes)
                .is_some_and(|(source, source_member)| {
                    source_genes.get(source).copied() == Some(gene)
                        && source_member == candidates[index].members[1]
                })
        }) {
            continue;
        }
        stats.missing_cell_candidates += 1;
        let candidate_index = missing[0];
        let candidate = &candidates[candidate_index];
        if final_candidate_matches_existing_sequence(&candidate.seq, &records) {
            continue;
        }
        let support = supports.get(candidate_index).copied().unwrap_or_default();
        let family_max_raw = family
            .iter()
            .map(|&index| supports.get(index).copied().unwrap_or_default().raw)
            .max()
            .unwrap_or_default();
        let family_max_fractional = family
            .iter()
            .map(|&index| supports.get(index).copied().unwrap_or_default().fractional)
            .max()
            .unwrap_or_default();
        if support.raw < FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_RAW_SUPPORT
            || u128::from(support.raw) * 100
                < u128::from(family_max_raw)
                    * u128::from(FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_FAMILY_SUPPORT_PERCENT)
            || u128::from(support.fractional) * 100
                < u128::from(family_max_fractional)
                    * u128::from(FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_FAMILY_SUPPORT_PERCENT)
        {
            continue;
        }
        let contained =
            final_candidate_contained_record_indices(&candidate.seq, &final_indices, &records);
        let source = candidate.members[1].trim_end_matches(['+', '-']);
        if contained.len() != 1 || records[contained[0]].name == source {
            continue;
        }
        let incumbent_length = records[contained[0]].seq.len();
        if (incumbent_length as u128) * 100
            > (candidate.seq.len() as u128)
                * u128::from(FINAL_BRIDGE_RECTANGLE_COMPLETION_MAX_INCUMBENT_LENGTH_PERCENT)
        {
            continue;
        }
        let added_bases = candidate.seq.len().saturating_sub(incumbent_length);
        let Some((kmer_intersection, kmer_union)) =
            final_candidate_max_kmer_jaccard(&candidate.seq, &final_indices, &records, k)
        else {
            continue;
        };
        if kmer_intersection.saturating_mul(1_000)
            < kmer_union.saturating_mul(FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_KMER_JACCARD_PERMILLE)
        {
            continue;
        }

        let first_bridge = candidate.members[2].as_str();
        let second_bridge = candidate.members[3].as_str();
        let Some(first_adjacent) = cells.iter().find_map(|(&(first, second), &index)| {
            (first != first_bridge && second == second_bridge).then_some(index)
        }) else {
            continue;
        };
        let Some(second_adjacent) = cells.iter().find_map(|(&(first, second), &index)| {
            (first == first_bridge && second != second_bridge).then_some(index)
        }) else {
            continue;
        };
        let first_edge_pair_support = final_bridge_rectangle_edge_pair_support(
            candidate_index,
            first_adjacent,
            &family,
            equivalence_classes,
        );
        let second_edge_pair_support = final_bridge_rectangle_edge_pair_support(
            candidate_index,
            second_adjacent,
            &family,
            equivalence_classes,
        );
        if first_edge_pair_support < FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_EDGE_PAIR_SUPPORT
            || second_edge_pair_support < FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_EDGE_PAIR_SUPPORT
        {
            continue;
        }
        stats.corroborated_candidates += 1;
        let mut family_candidate_indices = family.clone();
        family_candidate_indices.sort_unstable();
        let proposal = FinalBridgeRectangleCompletionProposal {
            candidate_index,
            family_candidate_indices,
            seq: candidate.seq.clone(),
            gene: gene.to_string(),
            component: candidate.component.clone(),
            incumbent: records[contained[0]].name.clone(),
            source_member: candidate.members[1].clone(),
            members: candidate.members.join(","),
            support,
            first_edge_pair_support,
            second_edge_pair_support,
            added_bases,
            kmer_intersection,
            kmer_union,
        };
        match proposals.get_mut(gene) {
            Some(incumbent)
                if final_bridge_rectangle_completion_is_better(&proposal, incumbent) =>
            {
                *incumbent = proposal;
            }
            None => {
                proposals.insert(gene.to_string(), proposal);
            }
            _ => {}
        }
    }

    let mut next_isoforms = BTreeMap::<String, usize>::new();
    for record in &records {
        let next = next_isoforms.entry(record.gene.clone()).or_insert(1);
        *next = (*next).max(record.isoform.saturating_add(1));
    }
    for proposal in proposals.into_values() {
        let isoform = *next_isoforms.entry(proposal.gene.clone()).or_insert(1);
        *next_isoforms
            .get_mut(&proposal.gene)
            .expect("bridge rectangle completion counter inserted") += 1;
        let name = format!("{}_i{isoform}", proposal.gene);
        stats.added_records += 1;
        stats.added_bases += proposal.added_bases;
        records.push(Record {
            name: name.clone(),
            header: format!(
                "{name} component_spanning_final_bridge_rectangle_completion=1 \
                 rectangle_completion_candidate_index={} \
                 rectangle_completion_family_candidate_indices={} \
                 rectangle_completion_incumbent_record={} \
                 rectangle_completion_source_path={} rectangle_completion_path_records={} \
                 rectangle_completion_proper_mate_support={} \
                 rectangle_completion_proper_mate_fractional_support={} \
                 rectangle_completion_edge_pair_supports={},{} \
                 rectangle_completion_added_bases={} rectangle_completion_kmer_intersection={} \
                 rectangle_completion_kmer_union={}",
                proposal.candidate_index,
                proposal
                    .family_candidate_indices
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(","),
                proposal.incumbent,
                proposal.source_member,
                proposal.members,
                proposal.support.raw,
                proposal.support.fractional,
                proposal.first_edge_pair_support,
                proposal.second_edge_pair_support,
                proposal.added_bases,
                proposal.kmer_intersection,
                proposal.kmer_union,
            ),
            seq: proposal.seq,
            gene: proposal.gene,
            component: proposal.component,
            isoform,
        });
    }
    (records, stats)
}

#[derive(Debug)]
struct FinalMissingGeneRectangleCompletionProposal {
    candidate_index: usize,
    family_candidate_indices: Vec<usize>,
    seq: Vec<u8>,
    gene: String,
    component: String,
    source_member: String,
    members: String,
    support: ProperMateSupport,
    first_edge_pair_support: u64,
    second_edge_pair_support: u64,
}

#[derive(Clone, Copy, Debug, Default)]
struct FinalMissingGeneRectangleCompletionStats {
    structural_groups: usize,
    complete_rectangles: usize,
    one_source_candidates: usize,
    corroborated_candidates: usize,
    added_records: usize,
    added_bases: usize,
}

fn final_missing_gene_rectangle_replacement<'a>(
    target: &[String],
    other: &'a [String],
) -> Option<(usize, usize, &'a [String])> {
    let prefix = target
        .iter()
        .zip(other)
        .take_while(|(left, right)| left == right)
        .count();
    if prefix == 0 {
        return None;
    }
    let max_suffix = (target.len() - prefix).min(other.len() - prefix);
    let suffix = target
        .iter()
        .rev()
        .zip(other.iter().rev())
        .take(max_suffix)
        .take_while(|(left, right)| left == right)
        .count();
    if suffix == 0 {
        return None;
    }
    let target_end = target.len() - suffix;
    let other_end = other.len() - suffix;
    if prefix >= target_end || prefix >= other_end || other_end - prefix <= target_end - prefix {
        return None;
    }
    Some((prefix, target_end, &other[prefix..other_end]))
}

fn final_missing_gene_rectangle_completion_is_better(
    candidate: &FinalMissingGeneRectangleCompletionProposal,
    incumbent: &FinalMissingGeneRectangleCompletionProposal,
) -> bool {
    let candidate_min_edge = candidate
        .first_edge_pair_support
        .min(candidate.second_edge_pair_support);
    let incumbent_min_edge = incumbent
        .first_edge_pair_support
        .min(incumbent.second_edge_pair_support);
    candidate_min_edge
        .cmp(&incumbent_min_edge)
        .then_with(|| {
            (candidate.first_edge_pair_support + candidate.second_edge_pair_support)
                .cmp(&(incumbent.first_edge_pair_support + incumbent.second_edge_pair_support))
        })
        .then_with(|| candidate.support.raw.cmp(&incumbent.support.raw))
        .then_with(|| {
            candidate
                .support
                .fractional
                .cmp(&incumbent.support.fractional)
        })
        .then_with(|| candidate.seq.len().cmp(&incumbent.seq.len()))
        .then_with(|| incumbent.seq.cmp(&candidate.seq))
        .then_with(|| incumbent.candidate_index.cmp(&candidate.candidate_index))
        == Ordering::Greater
}

fn append_final_missing_gene_rectangle_completions(
    mut records: Vec<Record>,
    candidates: &[ComponentSpanningPath],
    supports: &[ProperMateSupport],
    equivalence_classes: &[ProperMateEquivalenceClass],
    candidate_genes: &[Option<String>],
    sources: &[Record],
) -> (Vec<Record>, FinalMissingGeneRectangleCompletionStats) {
    let final_genes = records
        .iter()
        .map(|record| record.gene.as_str())
        .collect::<HashSet<_>>();
    let source_genes = sources
        .iter()
        .map(|source| (source.name.as_str(), source.gene.as_str()))
        .collect::<HashMap<_, _>>();
    let mut groups = BTreeMap::<(&str, &str, &str), Vec<usize>>::new();
    for (index, candidate) in candidates.iter().enumerate() {
        let Some(gene) = candidate_genes.get(index).and_then(Option::as_deref) else {
            continue;
        };
        let Some(first) = candidate.members.first() else {
            continue;
        };
        let Some(last) = candidate.members.last() else {
            continue;
        };
        if final_genes.contains(gene)
            || candidate.members.len() < 4
            || !first.contains("_read_unitig")
            || !last.contains("_read_unitig")
            || component_spanning_foreign_source_count(candidate, gene, &source_genes) != 0
        {
            continue;
        }
        groups
            .entry((gene, first.as_str(), last.as_str()))
            .or_default()
            .push(index);
    }

    let mut stats = FinalMissingGeneRectangleCompletionStats::default();
    let mut seen_rectangles = BTreeSet::<Vec<usize>>::new();
    let mut one_source_candidates = BTreeSet::<usize>::new();
    let mut corroborated_candidates = BTreeSet::<usize>::new();
    let mut proposals = BTreeMap::<String, FinalMissingGeneRectangleCompletionProposal>::new();
    for ((gene, _, _), group) in groups {
        if group.len() < 4 {
            continue;
        }
        stats.structural_groups += 1;
        let mut paths = HashMap::<Vec<&str>, Vec<usize>>::new();
        for &index in &group {
            paths
                .entry(
                    candidates[index]
                        .members
                        .iter()
                        .map(String::as_str)
                        .collect(),
                )
                .or_default()
                .push(index);
        }
        for &target_index in &group {
            let target = &candidates[target_index];
            let mut neighbors = Vec::new();
            for &other_index in &group {
                if target_index == other_index {
                    continue;
                }
                if let Some((start, end, alternate)) = final_missing_gene_rectangle_replacement(
                    &target.members,
                    &candidates[other_index].members,
                ) {
                    neighbors.push((other_index, start, end, alternate));
                }
            }
            for first_position in 0..neighbors.len() {
                for second_position in first_position + 1..neighbors.len() {
                    let first = neighbors[first_position];
                    let second = neighbors[second_position];
                    let (left, right) = if first.1 <= second.1 {
                        (first, second)
                    } else {
                        (second, first)
                    };
                    if left.2 > right.1 {
                        continue;
                    }
                    let mut opposite_path = Vec::new();
                    opposite_path.extend(target.members[..left.1].iter().map(String::as_str));
                    opposite_path.extend(left.3.iter().map(String::as_str));
                    opposite_path
                        .extend(target.members[left.2..right.1].iter().map(String::as_str));
                    opposite_path.extend(right.3.iter().map(String::as_str));
                    opposite_path.extend(target.members[right.2..].iter().map(String::as_str));
                    let Some(opposite_indices) = paths.get(&opposite_path) else {
                        continue;
                    };
                    if opposite_indices.len() != 1 {
                        continue;
                    }
                    let mut family = vec![target_index, left.0, right.0, opposite_indices[0]];
                    family.sort_unstable();
                    family.dedup();
                    if family.len() != 4 || !seen_rectangles.insert(family.clone()) {
                        continue;
                    }
                    stats.complete_rectangles += 1;

                    let support = supports.get(target_index).copied().unwrap_or_default();
                    let Some((source, source_member)) =
                        final_cross_isoform_internal_completion_native_source(
                            target,
                            &source_genes,
                        )
                    else {
                        continue;
                    };
                    if source_genes.get(source).copied() != Some(gene)
                        || support.raw < FINAL_MISSING_GENE_RECTANGLE_COMPLETION_MIN_RAW_SUPPORT
                        || final_candidate_matches_existing_sequence(&target.seq, &records)
                    {
                        continue;
                    }
                    one_source_candidates.insert(target_index);
                    let first_edge_pair_support = final_bridge_rectangle_edge_pair_support(
                        target_index,
                        left.0,
                        &family,
                        equivalence_classes,
                    );
                    let second_edge_pair_support = final_bridge_rectangle_edge_pair_support(
                        target_index,
                        right.0,
                        &family,
                        equivalence_classes,
                    );
                    if first_edge_pair_support
                        < FINAL_MISSING_GENE_RECTANGLE_COMPLETION_MIN_EDGE_PAIR_SUPPORT
                        || second_edge_pair_support
                            < FINAL_MISSING_GENE_RECTANGLE_COMPLETION_MIN_EDGE_PAIR_SUPPORT
                    {
                        continue;
                    }
                    corroborated_candidates.insert(target_index);
                    let proposal = FinalMissingGeneRectangleCompletionProposal {
                        candidate_index: target_index,
                        family_candidate_indices: family,
                        seq: target.seq.clone(),
                        gene: gene.to_string(),
                        component: target.component.clone(),
                        source_member: source_member.to_string(),
                        members: target.members.join(","),
                        support,
                        first_edge_pair_support,
                        second_edge_pair_support,
                    };
                    match proposals.get_mut(gene) {
                        Some(incumbent)
                            if final_missing_gene_rectangle_completion_is_better(
                                &proposal, incumbent,
                            ) =>
                        {
                            *incumbent = proposal;
                        }
                        None => {
                            proposals.insert(gene.to_string(), proposal);
                        }
                        _ => {}
                    }
                }
            }
        }
    }
    stats.one_source_candidates = one_source_candidates.len();
    stats.corroborated_candidates = corroborated_candidates.len();
    for proposal in proposals.into_values() {
        let name = format!("{}_i1", proposal.gene);
        stats.added_records += 1;
        stats.added_bases += proposal.seq.len();
        records.push(Record {
            name: name.clone(),
            header: format!(
                "{name} component_spanning_final_missing_gene_rectangle_completion=1 \
                 missing_gene_rectangle_candidate_index={} \
                 missing_gene_rectangle_family_candidate_indices={} \
                 missing_gene_rectangle_source_path={} \
                 missing_gene_rectangle_path_records={} \
                 missing_gene_rectangle_proper_mate_support={} \
                 missing_gene_rectangle_proper_mate_fractional_support={} \
                 missing_gene_rectangle_edge_pair_supports={},{}",
                proposal.candidate_index,
                proposal
                    .family_candidate_indices
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(","),
                proposal.source_member,
                proposal.members,
                proposal.support.raw,
                proposal.support.fractional,
                proposal.first_edge_pair_support,
                proposal.second_edge_pair_support,
            ),
            seq: proposal.seq,
            gene: proposal.gene,
            component: proposal.component,
            isoform: 1,
        });
    }
    (records, stats)
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum FinalForeignSplitRectangleMode {
    AllMissing,
    SingleMissing,
}

impl FinalForeignSplitRectangleMode {
    fn name(self) -> &'static str {
        match self {
            Self::AllMissing => "all-missing",
            Self::SingleMissing => "single-missing",
        }
    }
}

#[derive(Debug)]
struct FinalForeignSplitRectangleProposal {
    candidate_index: usize,
    family_candidate_indices: Vec<usize>,
    seq: Vec<u8>,
    gene: String,
    component: String,
    source_member: String,
    source_gene: String,
    members: String,
    support: ProperMateSupport,
    first_edge_pair_support: u64,
    second_edge_pair_support: u64,
    mode: FinalForeignSplitRectangleMode,
}

#[derive(Clone, Copy, Debug, Default)]
struct FinalForeignSplitRectangleStats {
    structural_families: usize,
    complete_rectangles: usize,
    retained_source_families: usize,
    all_missing_families: usize,
    single_missing_candidates: usize,
    corroborated_candidates: usize,
    added_records: usize,
    added_bases: usize,
}

fn final_foreign_split_rectangle_adjacent_indices(
    candidate: &ComponentSpanningPath,
    cells: &BTreeMap<(&str, &str), usize>,
) -> Option<(usize, usize)> {
    let first_bridge = candidate.members.get(2)?.as_str();
    let second_bridge = candidate.members.get(3)?.as_str();
    let first_adjacent = cells.iter().find_map(|(&(first, second), &index)| {
        (first != first_bridge && second == second_bridge).then_some(index)
    })?;
    let second_adjacent = cells.iter().find_map(|(&(first, second), &index)| {
        (first == first_bridge && second != second_bridge).then_some(index)
    })?;
    Some((first_adjacent, second_adjacent))
}

fn append_final_foreign_split_rectangle_completions(
    mut records: Vec<Record>,
    candidates: &[ComponentSpanningPath],
    supports: &[ProperMateSupport],
    equivalence_classes: &[ProperMateEquivalenceClass],
    candidate_genes: &[Option<String>],
    sources: &[Record],
    k: usize,
) -> (Vec<Record>, FinalForeignSplitRectangleStats) {
    let source_genes = sources
        .iter()
        .map(|source| (source.name.as_str(), source.gene.as_str()))
        .collect::<HashMap<_, _>>();
    let source_indices = sources
        .iter()
        .enumerate()
        .map(|(index, source)| (source.name.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut frames = BTreeMap::<(&str, &str, &str, &str), Vec<usize>>::new();
    for (index, candidate) in candidates.iter().enumerate() {
        let Some(gene) = candidate_genes.get(index).and_then(Option::as_deref) else {
            continue;
        };
        if candidate.members.len() != 5
            || !candidate.members[0].contains("_read_unitig")
            || !candidate.members[4].contains("_read_unitig")
            || !candidate.members[2].contains("_bridge")
            || !candidate.members[3].contains("_bridge")
        {
            continue;
        }
        let source_name = candidate.members[1].trim_end_matches(['+', '-']);
        let Some(source_gene) = source_genes.get(source_name).copied() else {
            continue;
        };
        if source_gene == gene {
            continue;
        }
        frames
            .entry((
                gene,
                candidate.members[0].as_str(),
                candidate.members[1].as_str(),
                candidate.members[4].as_str(),
            ))
            .or_default()
            .push(index);
    }

    let mut stats = FinalForeignSplitRectangleStats::default();
    let mut proposals = Vec::<FinalForeignSplitRectangleProposal>::new();
    for ((gene, _, source_member, _), family) in frames {
        if family.len() != 4 {
            continue;
        }
        stats.structural_families += 1;
        let Some(cells) = final_bridge_rectangle_cells(&family, candidates) else {
            continue;
        };
        stats.complete_rectangles += 1;
        let source_name = source_member.trim_end_matches(['+', '-']);
        let Some(&source_index) = source_indices.get(source_name) else {
            continue;
        };
        let source_gene = sources[source_index].gene.as_str();
        let final_gene_indices = records
            .iter()
            .enumerate()
            .filter_map(|(index, record)| (record.gene == gene).then_some(index))
            .collect::<Vec<_>>();
        let final_source_gene_indices = records
            .iter()
            .enumerate()
            .filter_map(|(index, record)| (record.gene == source_gene).then_some(index))
            .collect::<Vec<_>>();
        if final_gene_indices.is_empty()
            || final_source_gene_indices.is_empty()
            || !final_bridge_rectangle_candidate_is_present(
                &sources[source_index].seq,
                &final_source_gene_indices,
                &records,
            )
        {
            continue;
        }
        stats.retained_source_families += 1;
        let mut family_indices = family.clone();
        family_indices.sort_unstable();
        let missing = family
            .iter()
            .copied()
            .filter(|&index| {
                !final_candidate_matches_existing_sequence(&candidates[index].seq, &records)
            })
            .collect::<Vec<_>>();
        let family_max_raw = family
            .iter()
            .map(|&index| supports.get(index).copied().unwrap_or_default().raw)
            .max()
            .unwrap_or_default();
        let family_min_raw = family
            .iter()
            .map(|&index| supports.get(index).copied().unwrap_or_default().raw)
            .min()
            .unwrap_or_default();
        let family_max_fractional = family
            .iter()
            .map(|&index| supports.get(index).copied().unwrap_or_default().fractional)
            .max()
            .unwrap_or_default();
        let family_min_fractional = family
            .iter()
            .map(|&index| supports.get(index).copied().unwrap_or_default().fractional)
            .min()
            .unwrap_or_default();

        if missing.len() == 4
            && final_gene_indices.len()
                == FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_FINAL_GENE_RECORDS
            && family_min_raw >= FINAL_FOREIGN_SPLIT_RECTANGLE_MIN_RAW_SUPPORT
            && u128::from(family_min_raw) * 100
                >= u128::from(family_max_raw)
                    * u128::from(FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MIN_RAW_PERCENT)
            && u128::from(family_min_fractional) * 100
                >= u128::from(family_max_fractional)
                    * u128::from(FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MIN_FRACTIONAL_PERCENT)
        {
            let source_target_jaccard = final_candidate_max_kmer_jaccard(
                &sources[source_index].seq,
                &final_gene_indices,
                &records,
                k,
            );
            let low_source_target_jaccard = source_target_jaccard.is_some_and(
                |(intersection, union)| {
                    intersection.saturating_mul(1_000)
                        <= union.saturating_mul(
                            FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MAX_SOURCE_TARGET_JACCARD_PERMILLE,
                        )
                },
            );
            if low_source_target_jaccard {
                let mut family_proposals = Vec::new();
                for &candidate_index in &family {
                    let Some((first_adjacent, second_adjacent)) =
                        final_foreign_split_rectangle_adjacent_indices(
                            &candidates[candidate_index],
                            &cells,
                        )
                    else {
                        family_proposals.clear();
                        break;
                    };
                    let first_edge_pair_support = final_bridge_rectangle_edge_pair_support(
                        candidate_index,
                        first_adjacent,
                        &family,
                        equivalence_classes,
                    );
                    let second_edge_pair_support = final_bridge_rectangle_edge_pair_support(
                        candidate_index,
                        second_adjacent,
                        &family,
                        equivalence_classes,
                    );
                    let support = supports.get(candidate_index).copied().unwrap_or_default();
                    if u128::from(first_edge_pair_support) * 100
                        < u128::from(support.raw)
                            * u128::from(
                                FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MIN_EDGE_RAW_PERCENT,
                            )
                        || u128::from(second_edge_pair_support) * 100
                            < u128::from(support.raw)
                                * u128::from(
                                    FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MIN_EDGE_RAW_PERCENT,
                                )
                    {
                        family_proposals.clear();
                        break;
                    }
                    let candidate = &candidates[candidate_index];
                    family_proposals.push(FinalForeignSplitRectangleProposal {
                        candidate_index,
                        family_candidate_indices: family_indices.clone(),
                        seq: candidate.seq.clone(),
                        gene: gene.to_string(),
                        component: candidate.component.clone(),
                        source_member: source_member.to_string(),
                        source_gene: source_gene.to_string(),
                        members: candidate.members.join(","),
                        support,
                        first_edge_pair_support,
                        second_edge_pair_support,
                        mode: FinalForeignSplitRectangleMode::AllMissing,
                    });
                }
                if family_proposals.len() == 4 {
                    stats.all_missing_families += 1;
                    proposals.extend(family_proposals);
                }
            }
            continue;
        }

        if missing.len() != 1 {
            continue;
        }
        stats.single_missing_candidates += 1;
        let candidate_index = missing[0];
        let candidate = &candidates[candidate_index];
        let support = supports.get(candidate_index).copied().unwrap_or_default();
        if support.raw < FINAL_FOREIGN_SPLIT_RECTANGLE_MIN_RAW_SUPPORT
            || u128::from(support.raw) * 100
                < u128::from(family_max_raw)
                    * u128::from(FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MIN_FAMILY_SUPPORT_PERCENT)
            || u128::from(support.fractional) * 100
                < u128::from(family_max_fractional)
                    * u128::from(FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MIN_FAMILY_SUPPORT_PERCENT)
        {
            continue;
        }
        let contained =
            final_candidate_contained_record_indices(&candidate.seq, &final_gene_indices, &records);
        if contained.len() != 1
            || (records[contained[0]].seq.len() as u128) * 100
                > (candidate.seq.len() as u128)
                    * u128::from(FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MAX_INCUMBENT_LENGTH_PERCENT)
        {
            continue;
        }
        let Some((kmer_intersection, kmer_union)) =
            final_candidate_max_kmer_jaccard(&candidate.seq, &final_gene_indices, &records, k)
        else {
            continue;
        };
        if kmer_intersection.saturating_mul(1_000)
            < kmer_union
                .saturating_mul(FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MIN_KMER_JACCARD_PERMILLE)
        {
            continue;
        }
        let Some((first_adjacent, second_adjacent)) =
            final_foreign_split_rectangle_adjacent_indices(candidate, &cells)
        else {
            continue;
        };
        let first_edge_pair_support = final_bridge_rectangle_edge_pair_support(
            candidate_index,
            first_adjacent,
            &family,
            equivalence_classes,
        );
        let second_edge_pair_support = final_bridge_rectangle_edge_pair_support(
            candidate_index,
            second_adjacent,
            &family,
            equivalence_classes,
        );
        if first_edge_pair_support < FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MIN_EDGE_PAIR_SUPPORT
            || second_edge_pair_support < FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MIN_EDGE_PAIR_SUPPORT
        {
            continue;
        }
        proposals.push(FinalForeignSplitRectangleProposal {
            candidate_index,
            family_candidate_indices: family_indices,
            seq: candidate.seq.clone(),
            gene: gene.to_string(),
            component: candidate.component.clone(),
            source_member: source_member.to_string(),
            source_gene: source_gene.to_string(),
            members: candidate.members.join(","),
            support,
            first_edge_pair_support,
            second_edge_pair_support,
            mode: FinalForeignSplitRectangleMode::SingleMissing,
        });
    }

    proposals.sort_by(|left, right| {
        left.gene
            .cmp(&right.gene)
            .then_with(|| left.candidate_index.cmp(&right.candidate_index))
    });
    proposals.dedup_by(|left, right| left.candidate_index == right.candidate_index);
    stats.corroborated_candidates = proposals.len();
    let mut next_isoforms = BTreeMap::<String, usize>::new();
    for record in &records {
        let next = next_isoforms.entry(record.gene.clone()).or_insert(1);
        *next = (*next).max(record.isoform.saturating_add(1));
    }
    for proposal in proposals {
        let isoform = *next_isoforms.entry(proposal.gene.clone()).or_insert(1);
        *next_isoforms
            .get_mut(&proposal.gene)
            .expect("foreign split rectangle counter inserted") += 1;
        let name = format!("{}_i{isoform}", proposal.gene);
        stats.added_records += 1;
        stats.added_bases += proposal.seq.len();
        records.push(Record {
            name: name.clone(),
            header: format!(
                "{name} component_spanning_final_foreign_split_rectangle_completion=1 \
                 foreign_split_rectangle_mode={} \
                 foreign_split_rectangle_candidate_index={} \
                 foreign_split_rectangle_family_candidate_indices={} \
                 foreign_split_rectangle_source_path={} \
                 foreign_split_rectangle_source_gene={} \
                 foreign_split_rectangle_path_records={} \
                 foreign_split_rectangle_proper_mate_support={} \
                 foreign_split_rectangle_proper_mate_fractional_support={} \
                 foreign_split_rectangle_edge_pair_supports={},{}",
                proposal.mode.name(),
                proposal.candidate_index,
                proposal
                    .family_candidate_indices
                    .iter()
                    .map(usize::to_string)
                    .collect::<Vec<_>>()
                    .join(","),
                proposal.source_member,
                proposal.source_gene,
                proposal.members,
                proposal.support.raw,
                proposal.support.fractional,
                proposal.first_edge_pair_support,
                proposal.second_edge_pair_support,
            ),
            seq: proposal.seq,
            gene: proposal.gene,
            component: proposal.component,
            isoform,
        });
    }
    (records, stats)
}

#[derive(Debug)]
struct FinalForeignFamilyLeaderStructuralCandidate {
    candidate_index: usize,
    contained_index: usize,
    foreign_source_indices: Vec<usize>,
    support: ProperMateSupport,
    added_bases: usize,
    covering_target_record: bool,
    bridge_records: usize,
}

#[derive(Debug)]
struct FinalForeignFamilyLeaderProposal {
    candidate_index: usize,
    seq: Vec<u8>,
    gene: String,
    component: String,
    incumbent: String,
    foreign_source: String,
    foreign_gene: String,
    members: String,
    support: ProperMateSupport,
    added_bases: usize,
}

#[derive(Clone, Copy, Debug, Default)]
struct FinalForeignFamilyLeaderStats {
    structural_candidates: usize,
    families: usize,
    unique_pareto_leaders: usize,
    retained_source_leaders: usize,
    corroborated_candidates: usize,
    added_records: usize,
    added_bases: usize,
}

fn append_final_foreign_family_leader_completions(
    mut records: Vec<Record>,
    candidates: &[ComponentSpanningPath],
    supports: &[ProperMateSupport],
    candidate_genes: &[Option<String>],
    sources: &[Record],
) -> (Vec<Record>, FinalForeignFamilyLeaderStats) {
    let source_indices = sources
        .iter()
        .enumerate()
        .map(|(index, source)| (source.name.as_str(), index))
        .collect::<HashMap<_, _>>();
    let mut final_indices_by_gene = HashMap::<&str, Vec<usize>>::new();
    for (index, record) in records.iter().enumerate() {
        final_indices_by_gene
            .entry(record.gene.as_str())
            .or_default()
            .push(index);
    }

    let mut families =
        BTreeMap::<(String, String), Vec<FinalForeignFamilyLeaderStructuralCandidate>>::new();
    let mut stats = FinalForeignFamilyLeaderStats::default();
    for (candidate_index, candidate) in candidates.iter().enumerate() {
        let Some(gene) = candidate_genes
            .get(candidate_index)
            .and_then(Option::as_deref)
        else {
            continue;
        };
        if final_candidate_matches_existing_sequence(&candidate.seq, &records) {
            continue;
        }
        let Some(final_gene_indices) = final_indices_by_gene.get(gene) else {
            continue;
        };
        let foreign_source_indices = candidate
            .members
            .iter()
            .filter_map(|member| {
                source_indices
                    .get(member.trim_end_matches(['+', '-']))
                    .copied()
            })
            .filter(|&source_index| sources[source_index].gene != gene)
            .collect::<Vec<_>>();
        let foreign_genes = foreign_source_indices
            .iter()
            .map(|&source_index| sources[source_index].gene.as_str())
            .collect::<BTreeSet<_>>();
        if foreign_genes.len() != 1 {
            continue;
        }
        let contained =
            final_candidate_contained_record_indices(&candidate.seq, final_gene_indices, &records);
        if contained.len() != 1 {
            continue;
        }
        let reverse = dna::revcomp(&candidate.seq);
        let covering_target_record = final_gene_indices.iter().any(|&index| {
            contains(&records[index].seq, &candidate.seq) || contains(&records[index].seq, &reverse)
        });
        let support = supports.get(candidate_index).copied().unwrap_or_default();
        let added_bases = candidate
            .seq
            .len()
            .saturating_sub(records[contained[0]].seq.len());
        let bridge_records = candidate
            .members
            .iter()
            .filter(|member| member.contains("_bridge"))
            .count();
        stats.structural_candidates += 1;
        families
            .entry((
                gene.to_string(),
                (*foreign_genes.first().expect("one foreign gene")).to_string(),
            ))
            .or_default()
            .push(FinalForeignFamilyLeaderStructuralCandidate {
                candidate_index,
                contained_index: contained[0],
                foreign_source_indices,
                support,
                added_bases,
                covering_target_record,
                bridge_records,
            });
    }

    stats.families = families.len();
    let mut proposals = Vec::<FinalForeignFamilyLeaderProposal>::new();
    for ((gene, foreign_gene), family) in families {
        let max_raw = family
            .iter()
            .map(|candidate| candidate.support.raw)
            .max()
            .unwrap_or_default();
        let max_fractional = family
            .iter()
            .map(|candidate| candidate.support.fractional)
            .max()
            .unwrap_or_default();
        let max_bases = family
            .iter()
            .map(|candidate| candidates[candidate.candidate_index].seq.len())
            .max()
            .unwrap_or_default();
        let leaders = family
            .iter()
            .filter(|candidate| {
                let path = &candidates[candidate.candidate_index];
                candidate.support.raw == max_raw
                    && candidate.support.fractional == max_fractional
                    && path.seq.len() == max_bases
            })
            .collect::<Vec<_>>();
        if leaders.len() != 1 {
            continue;
        }
        stats.unique_pareto_leaders += 1;
        let leader = leaders[0];
        let candidate = &candidates[leader.candidate_index];
        let incumbent = &records[leader.contained_index];
        if leader.support.raw < FINAL_FOREIGN_FAMILY_LEADER_MIN_RAW_SUPPORT
            || leader.added_bases < FINAL_FOREIGN_FAMILY_LEADER_MIN_ADDED_BASES
            || (incumbent.seq.len() as u128) * 100
                > (candidate.seq.len() as u128)
                    * u128::from(FINAL_FOREIGN_FAMILY_LEADER_MAX_INCUMBENT_LENGTH_PERCENT)
            || leader.covering_target_record
            || leader.foreign_source_indices.len() != 1
            || leader.bridge_records > FINAL_FOREIGN_FAMILY_LEADER_MAX_BRIDGE_RECORDS
        {
            continue;
        }
        let foreign_source_index = leader.foreign_source_indices[0];
        let Some(final_foreign_indices) = final_indices_by_gene.get(foreign_gene.as_str()) else {
            continue;
        };
        if !final_bridge_rectangle_candidate_is_present(
            &sources[foreign_source_index].seq,
            final_foreign_indices,
            &records,
        ) {
            continue;
        }
        stats.retained_source_leaders += 1;
        proposals.push(FinalForeignFamilyLeaderProposal {
            candidate_index: leader.candidate_index,
            seq: candidate.seq.clone(),
            gene,
            component: candidate.component.clone(),
            incumbent: incumbent.name.clone(),
            foreign_source: sources[foreign_source_index].name.clone(),
            foreign_gene,
            members: candidate.members.join(","),
            support: leader.support,
            added_bases: leader.added_bases,
        });
    }

    proposals.sort_by(|left, right| {
        left.gene
            .cmp(&right.gene)
            .then_with(|| left.candidate_index.cmp(&right.candidate_index))
    });
    stats.corroborated_candidates = proposals.len();
    drop(final_indices_by_gene);
    let mut next_isoforms = BTreeMap::<String, usize>::new();
    for record in &records {
        let next = next_isoforms.entry(record.gene.clone()).or_insert(1);
        *next = (*next).max(record.isoform.saturating_add(1));
    }
    for proposal in proposals {
        let isoform = *next_isoforms.entry(proposal.gene.clone()).or_insert(1);
        *next_isoforms
            .get_mut(&proposal.gene)
            .expect("foreign family leader counter inserted") += 1;
        let name = format!("{}_i{isoform}", proposal.gene);
        stats.added_records += 1;
        stats.added_bases += proposal.seq.len();
        records.push(Record {
            name: name.clone(),
            header: format!(
                "{name} component_spanning_final_foreign_family_leader_completion=1 \
                 foreign_family_leader_candidate_index={} \
                 foreign_family_leader_incumbent_record={} \
                 foreign_family_leader_source_record={} \
                 foreign_family_leader_source_gene={} \
                 foreign_family_leader_path_records={} \
                 foreign_family_leader_proper_mate_support={} \
                 foreign_family_leader_proper_mate_fractional_support={} \
                 foreign_family_leader_added_bases={}",
                proposal.candidate_index,
                proposal.incumbent,
                proposal.foreign_source,
                proposal.foreign_gene,
                proposal.members,
                proposal.support.raw,
                proposal.support.fractional,
                proposal.added_bases,
            ),
            seq: proposal.seq,
            gene: proposal.gene,
            component: proposal.component,
            isoform,
        });
    }
    (records, stats)
}

fn select_proper_mate_singleton_tip_ladders(
    candidates: &[ProperMateSingletonTipLadderCandidate],
    min_corroborating_support_percent: u64,
    min_corroborating_candidates: usize,
    min_corroborating_source_paths: usize,
) -> HashSet<usize> {
    candidates
        .iter()
        .enumerate()
        .filter_map(|(index, target)| {
            let mut corroborating_candidates = HashSet::<usize>::new();
            let mut source_paths = HashSet::<&str>::from([target.source_path.as_str()]);
            for other in candidates {
                if target.candidate_index == other.candidate_index
                    || target.gene != other.gene
                    || target.terminal.seq.len() <= other.terminal.seq.len()
                    || u128::from(other.support) * 100
                        < u128::from(target.support) * u128::from(min_corroborating_support_percent)
                {
                    continue;
                }
                let reverse_terminal = dna::revcomp(&other.terminal.seq);
                let reverse_source = dna::revcomp(&other.source_seq);
                if !contains(&target.terminal.seq, &other.terminal.seq)
                    && !contains(&target.terminal.seq, &reverse_terminal)
                    && !contains(&target.source_seq, &other.source_seq)
                    && !contains(&target.source_seq, &reverse_source)
                {
                    continue;
                }
                corroborating_candidates.insert(other.candidate_index);
                source_paths.insert(other.source_path.as_str());
            }
            (corroborating_candidates.len() >= min_corroborating_candidates
                && source_paths.len() >= min_corroborating_source_paths)
                .then_some(index)
        })
        .collect()
}

fn collect_component_spanning_proper_mate_singleton_tip_ladders(
    candidates: &[ComponentSpanningPath],
    support: &[ProperMateSupport],
    candidate_genes: &[Option<String>],
    sources: &[Record],
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
    min_fractional_support: u64,
    max_fractional_support_exclusive: u64,
    source_records: usize,
    max_foreign_sources: Option<usize>,
    max_added_bases: usize,
    min_corroborating_support_percent: u64,
    min_corroborating_candidates: usize,
    min_corroborating_source_paths: usize,
) -> (HashMap<usize, HashSet<Vec<u8>>>, usize, usize) {
    let source_genes = sources
        .iter()
        .map(|source| (source.name.as_str(), source.gene.as_str()))
        .collect::<HashMap<_, _>>();
    let mut ladder_candidates = Vec::<ProperMateSingletonTipLadderCandidate>::new();
    for (candidate_index, candidate) in candidates.iter().enumerate() {
        let support = support.get(candidate_index).copied().unwrap_or_default();
        if support.fractional < min_fractional_support
            || (max_fractional_support_exclusive > 0
                && support.fractional >= max_fractional_support_exclusive)
        {
            continue;
        }
        let Some(gene) = candidate_genes.get(candidate_index).cloned().flatten() else {
            continue;
        };
        if max_foreign_sources.is_some_and(|max_foreign_sources| {
            component_spanning_foreign_source_count(candidate, &gene, &source_genes)
                > max_foreign_sources
        }) {
            continue;
        }
        let Some(source_path) = component_spanning_native_source_path(candidate, &source_genes)
        else {
            continue;
        };
        if source_path.split(',').count() != source_records {
            continue;
        }
        for terminal in canonical_singleton_tip_terminal_variants(
            &candidate.seq,
            solid_read_kmers,
            singleton_read_kmers,
            k,
        ) {
            if max_added_bases > 0 && terminal.added_bases > max_added_bases {
                continue;
            }
            ladder_candidates.push(ProperMateSingletonTipLadderCandidate {
                candidate_index,
                gene: gene.clone(),
                source_path: canonical_proper_mate_source_path(&source_path),
                support: support.fractional,
                source_seq: candidate.seq.clone(),
                terminal,
            });
        }
    }
    let candidate_count = ladder_candidates.len();
    let accepted_indices = select_proper_mate_singleton_tip_ladders(
        &ladder_candidates,
        min_corroborating_support_percent,
        min_corroborating_candidates,
        min_corroborating_source_paths,
    );
    let accepted_count = accepted_indices.len();
    let mut accepted = HashMap::<usize, HashSet<Vec<u8>>>::new();
    for index in accepted_indices {
        let candidate = &ladder_candidates[index];
        accepted
            .entry(candidate.candidate_index)
            .or_default()
            .insert(canonical_sequence(&candidate.terminal.seq));
    }
    (accepted, candidate_count, accepted_count)
}

fn collect_component_spanning_proper_mate_singleton_tip_source1_short_ladders(
    candidates: &[ComponentSpanningPath],
    support: &[ProperMateSupport],
    candidate_genes: &[Option<String>],
    sources: &[Record],
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> (HashMap<usize, HashSet<Vec<u8>>>, usize, usize) {
    collect_component_spanning_proper_mate_singleton_tip_ladders(
        candidates,
        support,
        candidate_genes,
        sources,
        solid_read_kmers,
        singleton_read_kmers,
        k,
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MIN_FRACTIONAL_SUPPORT,
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MAX_FRACTIONAL_SUPPORT,
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_SOURCE_RECORDS,
        Some(CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MAX_FOREIGN_SOURCES),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MAX_ADDED_BASES,
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MIN_CORROBORATING_SUPPORT_PERCENT,
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MIN_CORROBORATING_CANDIDATES,
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MIN_CORROBORATING_SOURCE_PATHS,
    )
}

fn collect_component_spanning_proper_mate_singleton_tip_source2_ladders(
    candidates: &[ComponentSpanningPath],
    support: &[ProperMateSupport],
    candidate_genes: &[Option<String>],
    sources: &[Record],
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> (HashMap<usize, HashSet<Vec<u8>>>, usize, usize) {
    collect_component_spanning_proper_mate_singleton_tip_ladders(
        candidates,
        support,
        candidate_genes,
        sources,
        solid_read_kmers,
        singleton_read_kmers,
        k,
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_MIN_FRACTIONAL_SUPPORT,
        0,
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_SOURCE_RECORDS,
        None,
        0,
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_MIN_CORROBORATING_SUPPORT_PERCENT,
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_MIN_CORROBORATING_CANDIDATES,
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_MIN_CORROBORATING_SOURCE_PATHS,
    )
}

fn collect_selected_proper_mate_singleton_tip_ladder_variants(
    records: &[Record],
    accepted: &HashMap<usize, HashSet<Vec<u8>>>,
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> Vec<(Record, SingletonTipTerminalVariant)> {
    let mut variants = Vec::new();
    for record in records {
        if !record
            .header
            .contains("component_spanning_proper_mate_selected=1")
        {
            continue;
        }
        let Some(candidate_index) = header_value(&record.header, "proper_mate_candidate_index")
            .and_then(|value| value.parse::<usize>().ok())
        else {
            continue;
        };
        let Some(accepted_sequences) = accepted.get(&candidate_index) else {
            continue;
        };
        for terminal in canonical_singleton_tip_terminal_variants(
            &record.seq,
            solid_read_kmers,
            singleton_read_kmers,
            k,
        ) {
            if accepted_sequences.contains(&canonical_sequence(&terminal.seq)) {
                variants.push((record.clone(), terminal));
            }
        }
    }
    variants
}

fn collect_raw_proper_mate_singleton_tip_ladder_variants(
    candidates: &[ComponentSpanningPath],
    support: &[ProperMateSupport],
    candidate_genes: &[Option<String>],
    sources: &[Record],
    accepted: &HashMap<usize, HashSet<Vec<u8>>>,
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> Vec<(Record, SingletonTipTerminalVariant)> {
    let source_genes = sources
        .iter()
        .map(|source| (source.name.as_str(), source.gene.as_str()))
        .collect::<HashMap<_, _>>();
    let mut variants = Vec::new();
    for (candidate_index, candidate) in candidates.iter().enumerate() {
        let Some(accepted_sequences) = accepted.get(&candidate_index) else {
            continue;
        };
        let Some(gene) = candidate_genes.get(candidate_index).cloned().flatten() else {
            continue;
        };
        let count = support.get(candidate_index).copied().unwrap_or_default();
        let name = format!("{}_candidate{}", candidate.component, candidate_index + 1);
        let source_path_metadata = component_spanning_native_source_path(candidate, &source_genes)
            .map(|path| format!(" proper_mate_source_path={path}"))
            .unwrap_or_default();
        let record = Record {
            name: name.clone(),
            header: format!(
                "{name} component_spanning_proper_mate_source1_short_ladder_candidate=1 \
                 proper_mate_support={} proper_mate_unique_support={} \
                 proper_mate_fractional_support={} proper_mate_candidate_index={}{} \
                 original_candidate={}",
                count.raw,
                count.unique,
                count.fractional,
                candidate_index,
                source_path_metadata,
                name,
            ),
            seq: candidate.seq.clone(),
            gene,
            component: candidate.component.clone(),
            isoform: 0,
        };
        for terminal in canonical_singleton_tip_terminal_variants(
            &record.seq,
            solid_read_kmers,
            singleton_read_kmers,
            k,
        ) {
            if accepted_sequences.contains(&canonical_sequence(&terminal.seq)) {
                variants.push((record.clone(), terminal));
            }
        }
    }
    variants
}

fn append_selected_proper_mate_singleton_tip_variants(
    mut records: Vec<Record>,
    source1_short_variants: &[(Record, SingletonTipTerminalVariant)],
    source2_variants: &[(Record, SingletonTipTerminalVariant)],
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> (Vec<Record>, usize, usize, usize, usize) {
    let mut next_isoform = BTreeMap::<String, usize>::new();
    let mut seen = records
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect::<HashSet<_>>();
    for record in &records {
        next_isoform
            .entry(record.gene.clone())
            .and_modify(|next| *next = (*next).max(record.isoform + 1))
            .or_insert(record.isoform + 1);
    }
    let mut tip_candidates = Vec::<(&Record, SingletonTipTerminalVariant, u8)>::new();
    for record in &records {
        if !record
            .header
            .contains("component_spanning_proper_mate_selected=1")
        {
            continue;
        }
        for terminal in canonical_singleton_tip_terminal_variants(
            &record.seq,
            solid_read_kmers,
            singleton_read_kmers,
            k,
        ) {
            tip_candidates.push((record, terminal, 0));
        }
    }
    for (record, terminal) in source1_short_variants {
        tip_candidates.push((record, terminal.clone(), 1));
    }
    for (record, terminal) in source2_variants {
        tip_candidates.push((record, terminal.clone(), 2));
    }
    let mut appended = Vec::new();
    let mut redundant_filtered = 0usize;
    let mut source1_short_added = 0usize;
    let mut source2_added = 0usize;
    for (record, terminal, ladder_kind) in tip_candidates {
        let reverse = dna::revcomp(&terminal.seq);
        if records.iter().any(|existing| {
            contains(&existing.seq, &terminal.seq) || contains(&existing.seq, &reverse)
        }) {
            redundant_filtered += 1;
            continue;
        }
        if !seen.insert(canonical_sequence(&terminal.seq)) {
            redundant_filtered += 1;
            continue;
        }
        let isoform = *next_isoform.entry(record.gene.clone()).or_insert(1);
        *next_isoform
            .get_mut(&record.gene)
            .expect("singleton-tip gene inserted") += 1;
        let name = format!("{}_i{isoform}", record.gene);
        let metadata = record
            .header
            .split_once(' ')
            .map(|(_, metadata)| metadata)
            .unwrap_or_default();
        let ladder_marker = match ladder_kind {
            1 => " singleton_tip_source1_short_nested_ladder=1",
            2 => " singleton_tip_source2_nested_ladder=1",
            _ => "",
        };
        appended.push(Record {
            name: name.clone(),
            header: format!(
                "{name} {metadata} component_spanning_singleton_tip_terminal_extension=1 \
                 singleton_tip_terminal_side={} singleton_tip_terminal_added_bases={}{} \
                 original_record={}",
                if terminal.prefix { "prefix" } else { "suffix" },
                terminal.added_bases,
                ladder_marker,
                record.name,
            ),
            seq: terminal.seq,
            gene: record.gene.clone(),
            component: record.component.clone(),
            isoform,
        });
        source1_short_added += usize::from(ladder_kind == 1);
        source2_added += usize::from(ladder_kind == 2);
    }
    let added = appended.len();
    records.extend(appended);
    (
        records,
        added,
        redundant_filtered,
        source1_short_added,
        source2_added,
    )
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct FinalIncumbentDominantTerminalStats {
    records: usize,
    long_candidates: usize,
    long_family_groups: usize,
    long_family_filtered_candidates: usize,
    long_family_records: usize,
    redundant_filtered_records: usize,
    prefix_bases: usize,
    suffix_bases: usize,
}

struct FinalIncumbentDominantTerminalCandidate {
    record_index: usize,
    seq: Vec<u8>,
    added_bases: usize,
    prefix: bool,
    long_family_size: Option<usize>,
}

fn append_final_incumbent_dominant_terminal_variants(
    mut records: Vec<Record>,
    solid_read_kmers: &HashMap<u64, u32>,
    k: usize,
) -> (Vec<Record>, FinalIncumbentDominantTerminalStats) {
    let mut next_isoform = BTreeMap::<String, usize>::new();
    let mut seen = records
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect::<HashSet<_>>();
    for record in &records {
        next_isoform
            .entry(record.gene.clone())
            .and_modify(|next| *next = (*next).max(record.isoform + 1))
            .or_insert(record.isoform + 1);
    }
    let mut candidates = Vec::<FinalIncumbentDominantTerminalCandidate>::new();
    let mut long_families = BTreeMap::<(String, bool, Vec<u8>), Vec<usize>>::new();
    for (record_index, record) in records.iter().enumerate() {
        if !record.header.contains("component_spanning_selected=1")
            || !record.header.contains("selection_source=incumbent")
        {
            continue;
        }
        let Some((seq, added_bases)) = canonical_dominant_terminal_completion_bounded(
            &record.seq,
            solid_read_kmers,
            k,
            FINAL_INCUMBENT_DOMINANT_TERMINAL_MIN_BASES,
            FINAL_INCUMBENT_DOMINANT_TERMINAL_MAX_BASES_EXCLUSIVE,
        ) else {
            continue;
        };
        let prefix = seq.ends_with(&record.seq);
        let candidate_index = candidates.len();
        candidates.push(FinalIncumbentDominantTerminalCandidate {
            record_index,
            seq,
            added_bases,
            prefix,
            long_family_size: None,
        });
        if added_bases >= FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_MIN_BASES {
            let completed = &candidates[candidate_index].seq;
            let extension = if prefix {
                completed[..added_bases].to_vec()
            } else {
                completed[completed.len() - added_bases..].to_vec()
            };
            long_families
                .entry((record.gene.clone(), prefix, extension))
                .or_default()
                .push(candidate_index);
        }
    }

    let mut stats = FinalIncumbentDominantTerminalStats {
        long_candidates: long_families.values().map(Vec::len).sum(),
        ..FinalIncumbentDominantTerminalStats::default()
    };
    // Long tails exceed fragment-range phase, so keep one minimal source only
    // when another incumbent independently reaches the exact same tail.
    let mut selected_long = HashSet::<usize>::new();
    for family in long_families.values() {
        if family.len() < FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_MIN_FAMILY_RECORDS {
            stats.long_family_filtered_candidates += family.len();
            continue;
        }
        stats.long_family_groups += 1;
        let selected = *family
            .iter()
            .min_by_key(|&&candidate_index| {
                let record = &records[candidates[candidate_index].record_index];
                (record.seq.len(), record.name.as_str())
            })
            .expect("non-empty dominant-terminal family");
        selected_long.insert(selected);
        candidates[selected].long_family_size = Some(family.len());
        stats.long_family_filtered_candidates += family.len().saturating_sub(1);
    }

    let mut appended = Vec::new();
    for (candidate_index, candidate) in candidates.into_iter().enumerate() {
        let long_family_size =
            if candidate.added_bases >= FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_MIN_BASES {
                if !selected_long.contains(&candidate_index) {
                    continue;
                }
                candidate.long_family_size
            } else {
                None
            };
        let record = &records[candidate.record_index];
        let reverse = dna::revcomp(&candidate.seq);
        if records.iter().any(|existing| {
            contains(&existing.seq, &candidate.seq) || contains(&existing.seq, &reverse)
        }) || !seen.insert(canonical_sequence(&candidate.seq))
        {
            stats.redundant_filtered_records += 1;
            continue;
        }
        stats.prefix_bases += usize::from(candidate.prefix) * candidate.added_bases;
        stats.suffix_bases += usize::from(!candidate.prefix) * candidate.added_bases;
        stats.long_family_records += usize::from(long_family_size.is_some());
        let isoform = *next_isoform.entry(record.gene.clone()).or_insert(1);
        *next_isoform
            .get_mut(&record.gene)
            .expect("final incumbent dominant-terminal gene inserted") += 1;
        let name = format!("{}_i{isoform}", record.gene);
        let metadata = record
            .header
            .split_once(' ')
            .map(|(_, metadata)| metadata)
            .unwrap_or_default();
        let long_family_marker = long_family_size
            .map(|size| {
                format!(
                    " dominant_terminal_unphased_family_representative=1 \
                     dominant_terminal_unphased_family_records={size}"
                )
            })
            .unwrap_or_default();
        appended.push(Record {
            name: name.clone(),
            header: format!(
                "{name} {metadata} component_spanning_final_incumbent_dominant_terminal_extension=1 \
                 dominant_terminal_side={} dominant_terminal_added_bases={}{} original_record={}",
                if candidate.prefix { "prefix" } else { "suffix" },
                candidate.added_bases,
                long_family_marker,
                record.name,
            ),
            seq: candidate.seq,
            gene: record.gene.clone(),
            component: record.component.clone(),
            isoform,
        });
    }
    stats.records = appended.len();
    records.extend(appended);
    (records, stats)
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct FinalIncumbentShortOppositeTipStats {
    candidates: usize,
    replaced_records: usize,
    redundant_filtered_records: usize,
    prefix_bases: usize,
    suffix_bases: usize,
}

struct FinalIncumbentShortOppositeTipCandidate {
    record_index: usize,
    seq: Vec<u8>,
    added_bases: usize,
    opposite_tip_bases: usize,
    prefix: bool,
}

fn replace_final_incumbent_short_opposite_tip_completions(
    mut records: Vec<Record>,
    solid_read_kmers: &HashMap<u64, u32>,
    k: usize,
) -> (Vec<Record>, FinalIncumbentShortOppositeTipStats) {
    let mut candidates = Vec::<FinalIncumbentShortOppositeTipCandidate>::new();
    for (record_index, record) in records.iter().enumerate() {
        if !record.header.contains("component_spanning_selected=1")
            || !record.header.contains("selection_source=incumbent")
        {
            continue;
        }
        let Some((seq, added_bases, opposite_tip_bases)) =
            canonical_dominant_terminal_completion_with_short_opposite_tip(
                &record.seq,
                solid_read_kmers,
                k,
                k.saturating_mul(FINAL_INCUMBENT_DOMINANT_TERMINAL_SHORT_OPPOSITE_MIN_K),
                FINAL_INCUMBENT_DOMINANT_TERMINAL_MAX_BASES_EXCLUSIVE,
                k.saturating_sub(1),
            )
        else {
            continue;
        };
        candidates.push(FinalIncumbentShortOppositeTipCandidate {
            record_index,
            prefix: seq.ends_with(&record.seq),
            seq,
            added_bases,
            opposite_tip_bases,
        });
    }

    let mut stats = FinalIncumbentShortOppositeTipStats {
        candidates: candidates.len(),
        ..FinalIncumbentShortOppositeTipStats::default()
    };
    let mut seen = records
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect::<HashSet<_>>();
    for candidate in candidates {
        let reverse = dna::revcomp(&candidate.seq);
        if records.iter().enumerate().any(|(index, existing)| {
            index != candidate.record_index
                && (contains(&existing.seq, &candidate.seq) || contains(&existing.seq, &reverse))
        }) || !seen.insert(canonical_sequence(&candidate.seq))
        {
            stats.redundant_filtered_records += 1;
            continue;
        }
        stats.prefix_bases += usize::from(candidate.prefix) * candidate.added_bases;
        stats.suffix_bases += usize::from(!candidate.prefix) * candidate.added_bases;
        stats.replaced_records += 1;
        let record = &mut records[candidate.record_index];
        record.header = format!(
            "{} component_spanning_final_incumbent_short_opposite_tip_replacement=1 \
             dominant_terminal_side={} dominant_terminal_added_bases={} \
             dominant_terminal_opposite_tip_bases={} original_record={}",
            record.header,
            if candidate.prefix { "prefix" } else { "suffix" },
            candidate.added_bases,
            candidate.opposite_tip_bases,
            record.name,
        );
        record.seq = candidate.seq;
    }
    (records, stats)
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct FinalIncumbentLongPrefixStats {
    candidates: usize,
    replaced_records: usize,
    redundant_filtered_records: usize,
    prefix_bases: usize,
}

struct FinalIncumbentLongPrefixCandidate {
    record_index: usize,
    seq: Vec<u8>,
    added_bases: usize,
    opposite_tip_bases: usize,
}

fn replace_final_incumbent_long_prefix_completions(
    mut records: Vec<Record>,
    solid_read_kmers: &HashMap<u64, u32>,
    observed_read_length: usize,
    k: usize,
) -> (Vec<Record>, FinalIncumbentLongPrefixStats) {
    let min_source_bases = observed_read_length
        .saturating_mul(FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_PREFIX_MIN_READ_LENGTHS);
    let mut candidates = Vec::<FinalIncumbentLongPrefixCandidate>::new();
    for (record_index, record) in records.iter().enumerate() {
        if observed_read_length == 0
            || record.seq.len() < min_source_bases
            || !record.header.contains("component_spanning_selected=1")
            || !record.header.contains("selection_source=incumbent")
        {
            continue;
        }
        let Some((seq, added_bases, opposite_tip_bases)) =
            canonical_dominant_long_prefix_completion_with_short_opposite_tip(
                &record.seq,
                solid_read_kmers,
                k,
            )
        else {
            continue;
        };
        candidates.push(FinalIncumbentLongPrefixCandidate {
            record_index,
            seq,
            added_bases,
            opposite_tip_bases,
        });
    }

    let mut stats = FinalIncumbentLongPrefixStats {
        candidates: candidates.len(),
        ..FinalIncumbentLongPrefixStats::default()
    };
    let mut seen = records
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect::<HashSet<_>>();
    for candidate in candidates {
        let reverse = dna::revcomp(&candidate.seq);
        if records.iter().enumerate().any(|(index, existing)| {
            index != candidate.record_index
                && (contains(&existing.seq, &candidate.seq) || contains(&existing.seq, &reverse))
        }) || !seen.insert(canonical_sequence(&candidate.seq))
        {
            stats.redundant_filtered_records += 1;
            continue;
        }
        stats.prefix_bases += candidate.added_bases;
        stats.replaced_records += 1;
        let record = &mut records[candidate.record_index];
        record.header = format!(
            "{} component_spanning_final_incumbent_long_prefix_replacement=1 \
             dominant_terminal_side=prefix dominant_terminal_added_bases={} \
             dominant_terminal_opposite_tip_bases={} original_record={}",
            record.header, candidate.added_bases, candidate.opposite_tip_bases, record.name,
        );
        record.seq = candidate.seq;
    }
    (records, stats)
}

fn collect_final_terminal_source_rejoins(
    records: &[Record],
    sources: &[Record],
    k: usize,
) -> Vec<FinalTerminalSourceRejoin> {
    if k == 0 {
        return Vec::new();
    }
    let mut seen = records
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect::<HashSet<_>>();
    let mut sources_by_gene = HashMap::<(&str, &str), Vec<&Record>>::new();
    for source in sources {
        sources_by_gene
            .entry((source.component.as_str(), source.gene.as_str()))
            .or_default()
            .push(source);
    }
    let mut candidates = Vec::<FinalTerminalSourceRejoin>::new();
    for (parent, record) in records.iter().enumerate() {
        if record.seq.len() < k
            || !record
                .header
                .contains("component_spanning_proper_mate_selected=1")
            || header_usize(&record.header, "proper_mate_support=").is_none()
        {
            continue;
        }
        let Some(source_path) = header_value(&record.header, "proper_mate_source_path") else {
            continue;
        };
        let used_sources = source_path
            .split(',')
            .map(|member| member.trim_end_matches(['+', '-']))
            .collect::<HashSet<_>>();
        let Some(gene_sources) =
            sources_by_gene.get(&(record.component.as_str(), record.gene.as_str()))
        else {
            continue;
        };
        for &source in gene_sources {
            if used_sources.contains(source.name.as_str()) || source.seq.len() <= k {
                continue;
            }
            let reverse_source = dna::revcomp(&source.seq);
            for (reverse, source_seq) in [
                (false, source.seq.as_slice()),
                (true, reverse_source.as_slice()),
            ] {
                if contains(&record.seq, &source_seq) {
                    continue;
                }
                let oriented_source = format!("{}{}", source.name, if reverse { '-' } else { '+' });
                if source_seq[source_seq.len() - k..] == record.seq[..k] {
                    let mut seq = Vec::with_capacity(source_seq.len() + record.seq.len() - k);
                    seq.extend_from_slice(&source_seq[..source_seq.len() - k]);
                    seq.extend_from_slice(&record.seq);
                    if seen.insert(canonical_sequence(&seq)) {
                        candidates.push(FinalTerminalSourceRejoin {
                            parent,
                            source: oriented_source.clone(),
                            prefix: true,
                            added_bases: source_seq.len() - k,
                            path: ComponentSpanningPath {
                                component: record.component.clone(),
                                seq,
                                members: Vec::new(),
                            },
                        });
                    }
                }
                if record.seq[record.seq.len() - k..] == source_seq[..k] {
                    let mut seq = Vec::with_capacity(record.seq.len() + source_seq.len() - k);
                    seq.extend_from_slice(&record.seq);
                    seq.extend_from_slice(&source_seq[k..]);
                    if seen.insert(canonical_sequence(&seq)) {
                        candidates.push(FinalTerminalSourceRejoin {
                            parent,
                            source: oriented_source,
                            prefix: false,
                            added_bases: source_seq.len() - k,
                            path: ComponentSpanningPath {
                                component: record.component.clone(),
                                seq,
                                members: Vec::new(),
                            },
                        });
                    }
                }
            }
        }
    }
    candidates
}

fn replace_header_value(header: &str, key: &str, value: &str) -> String {
    let marker = format!("{key}=");
    let mut replaced = false;
    let mut fields = header
        .split_whitespace()
        .map(|field| {
            if field.starts_with(&marker) {
                replaced = true;
                format!("{key}={value}")
            } else {
                field.to_string()
            }
        })
        .collect::<Vec<_>>();
    if !replaced {
        fields.push(format!("{key}={value}"));
    }
    fields.join(" ")
}

fn apply_final_terminal_source_rejoins(
    mut records: Vec<Record>,
    sources: &[Record],
    args: &StitchArgs,
) -> Result<(Vec<Record>, usize, usize, usize)> {
    let candidates = collect_final_terminal_source_rejoins(&records, sources, args.k);
    if candidates.is_empty() {
        return Ok((records, 0, 0, 0));
    }
    let paths = candidates
        .iter()
        .map(|candidate| candidate.path.clone())
        .collect::<Vec<_>>();
    let genes = candidates
        .iter()
        .map(|candidate| Some(records[candidate.parent].gene.clone()))
        .collect::<Vec<_>>();
    let (support, _, _, _) = score_component_spanning_proper_mates(args, &paths, &genes, false)?;
    let mut best = BTreeMap::<usize, usize>::new();
    for (index, candidate) in candidates.iter().enumerate() {
        let parent_support = header_usize(&records[candidate.parent].header, "proper_mate_support=")
            .unwrap_or(0) as u32;
        if support[index].raw
            < parent_support
                .saturating_add(args.component_spanning_terminal_source_rejoin_min_support_gain)
        {
            continue;
        }
        let replace = best.get(&candidate.parent).is_none_or(|&prior| {
            support[index]
                .raw
                .cmp(&support[prior].raw)
                .then_with(|| support[index].fractional.cmp(&support[prior].fractional))
                .then_with(|| candidates[prior].added_bases.cmp(&candidate.added_bases))
                .then_with(|| candidates[prior].path.seq.cmp(&candidate.path.seq))
                == Ordering::Greater
        });
        if replace {
            best.insert(candidate.parent, index);
        }
    }

    let mut prefix_bases = 0_usize;
    let mut suffix_bases = 0_usize;
    for (parent, index) in &best {
        let candidate = &candidates[*index];
        let count = support[*index];
        let record = &mut records[*parent];
        let parent_support = header_usize(&record.header, "proper_mate_support=").unwrap_or(0);
        let old_path = header_value(&record.header, "proper_mate_source_path").unwrap_or_default();
        let source_path = if candidate.prefix {
            format!("{},{}", candidate.source, old_path)
        } else {
            format!("{},{}", old_path, candidate.source)
        };
        record.header = replace_header_value(
            &record.header,
            "proper_mate_support",
            &count.raw.to_string(),
        );
        record.header =
            replace_header_value(&record.header, "proper_mate_source_path", &source_path);
        record.header.push_str(&format!(
            " component_spanning_terminal_source_rejoin=1 \
             terminal_source_rejoin_side={} terminal_source_rejoin_source={} \
             terminal_source_rejoin_parent_support={} terminal_source_rejoin_support={} \
             terminal_source_rejoin_added_bases={}",
            if candidate.prefix { "prefix" } else { "suffix" },
            candidate.source,
            parent_support,
            count.raw,
            candidate.added_bases,
        ));
        record.seq = candidate.path.seq.clone();
        if candidate.prefix {
            prefix_bases += candidate.added_bases;
        } else {
            suffix_bases += candidate.added_bases;
        }
    }
    Ok((records, best.len(), prefix_bases, suffix_bases))
}

fn header_usize(header: &str, key: &str) -> Option<usize> {
    header
        .split_whitespace()
        .find_map(|field| field.strip_prefix(key).and_then(|value| value.parse().ok()))
}

fn add_read_thread_long_terminal_variants(
    records: Vec<Record>,
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    args: &StitchArgs,
) -> Vec<Record> {
    if !args.component_spanning_singleton_terminal_walk {
        return records;
    }
    let mut next_isoform = BTreeMap::<String, usize>::new();
    let mut seen_sequences = records
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect::<HashSet<_>>();
    for record in &records {
        next_isoform
            .entry(record.gene.clone())
            .and_modify(|next| *next = (*next).max(record.isoform + 1))
            .or_insert(record.isoform + 1);
    }
    let mut output = Vec::<Record>::with_capacity(records.len());
    for record in records {
        let eligible = record.header.contains("read_thread_path=1")
            && header_usize(&record.header, "path_record_count=")
                .is_some_and(|count| count <= CANONICAL_TERMINAL_BUBBLE_MAX_PATH_RECORDS);
        let variants = if eligible {
            canonical_long_terminal_variants(
                &record.seq,
                solid_read_kmers,
                singleton_read_kmers,
                args.k,
            )
        } else {
            Vec::new()
        };
        if variants.is_empty() {
            output.push(record);
            continue;
        }
        seen_sequences.remove(&canonical_sequence(&record.seq));
        for (variant_index, seq) in variants.into_iter().enumerate() {
            if !seen_sequences.insert(canonical_sequence(&seq)) {
                continue;
            }
            let mut variant = record.clone();
            if variant_index > 0 {
                variant.isoform = *next_isoform.entry(variant.gene.clone()).or_insert(1);
                *next_isoform
                    .get_mut(&variant.gene)
                    .expect("read-thread variant gene inserted") += 1;
                variant.name = format!("{}_i{}", variant.gene, variant.isoform);
            }
            variant.header = format!(
                "{} component_spanning_long_terminal_variant=1 long_terminal_variant_index={} \
                 original_record={}",
                variant.name,
                variant_index + 1,
                record.name
            );
            variant.seq = seq;
            output.push(variant);
        }
    }
    output
}

fn add_cross_group_continuous_rescues(
    records: Vec<Record>,
    candidates: &[ComponentSpanningPath],
    candidate_gene_filter: Option<(&[Option<String>], &BTreeSet<String>)>,
    read_kmers: &HashMap<u64, u32>,
    k: usize,
    min_candidate_bases: usize,
) -> (Vec<Record>, usize, usize, usize) {
    if records.len() < 2 || candidates.is_empty() || k == 0 {
        return (records, 0, 0, 0);
    }

    let mut oriented = Vec::<CrossGroupRescueOrientedRecord>::with_capacity(records.len() * 2);
    let mut anchors = HashMap::<u64, Vec<usize>>::new();
    for (record, source) in records.iter().enumerate() {
        let reverse = dna::revcomp(&source.seq);
        for (orientation, seq) in [source.seq.clone(), reverse].into_iter().enumerate() {
            if seq.len() < k || (orientation == 1 && seq == source.seq) {
                continue;
            }
            let Some(anchor) = dna::encode_kmer(&seq[..k]) else {
                continue;
            };
            let index = oriented.len();
            oriented.push(CrossGroupRescueOrientedRecord { record, seq });
            anchors.entry(anchor).or_default().push(index);
        }
    }

    let mut proposals = Vec::<CrossGroupRescueProposal>::new();
    for (candidate_index, candidate) in candidates.iter().enumerate() {
        if let Some((candidate_genes, allowed_genes)) = candidate_gene_filter {
            let Some(gene) = candidate_genes
                .get(candidate_index)
                .and_then(Option::as_ref)
            else {
                continue;
            };
            if !allowed_genes.contains(gene) {
                continue;
            }
        }
        if candidate.seq.len() < k || candidate.seq.len() < min_candidate_bases {
            continue;
        }
        let mut matched_records = HashSet::<usize>::new();
        let mut contained_records = Vec::<usize>::new();
        let mut intervals = Vec::<(usize, usize)>::new();
        for (start, window) in candidate.seq.windows(k).enumerate() {
            let Some(anchor) = dna::encode_kmer(window) else {
                continue;
            };
            let Some(hits) = anchors.get(&anchor) else {
                continue;
            };
            for &oriented_index in hits {
                let query = &oriented[oriented_index];
                if matched_records.contains(&query.record)
                    || start + query.seq.len() > candidate.seq.len()
                    || candidate.seq[start..start + query.seq.len()] != query.seq
                {
                    continue;
                }
                matched_records.insert(query.record);
                contained_records.push(query.record);
                intervals.push((start, start + query.seq.len()));
            }
        }
        let genes = contained_records
            .iter()
            .map(|&record| records[record].gene.as_str())
            .collect::<HashSet<_>>();
        if genes.len() < 2
            || contained_records
                .iter()
                .all(|&record| records[record].seq.len() < min_candidate_bases)
        {
            continue;
        }
        let covered_bases = merged_interval_bases(&mut intervals);
        if covered_bases * 100
            < candidate.seq.len() * COMPONENT_SPANNING_CROSS_GROUP_RESCUE_MIN_EXPLAINED_PERCENT
        {
            continue;
        }
        if low_read_kmer_count(&candidate.seq, k, read_kmers, 1) > 0 {
            continue;
        }
        let low_count_kmers = low_read_kmer_count(&candidate.seq, k, read_kmers, 2);
        if low_count_kmers > COMPONENT_SPANNING_CROSS_GROUP_RESCUE_MAX_LOW_COUNT_KMERS {
            continue;
        }
        contained_records.sort_unstable();
        proposals.push(CrossGroupRescueProposal {
            candidate: candidate_index,
            covered_bases,
            low_count_kmers,
            contained_records,
        });
    }

    proposals.sort_by(|left, right| {
        let left_len = candidates[left.candidate].seq.len() as u128;
        let right_len = candidates[right.candidate].seq.len() as u128;
        let left_ratio = left.covered_bases as u128 * right_len;
        let right_ratio = right.covered_bases as u128 * left_len;
        right_ratio
            .cmp(&left_ratio)
            .then_with(|| left.low_count_kmers.cmp(&right.low_count_kmers))
            .then_with(|| {
                right
                    .contained_records
                    .len()
                    .cmp(&left.contained_records.len())
            })
            .then_with(|| left_len.cmp(&right_len))
            .then_with(|| left.candidate.cmp(&right.candidate))
    });

    let mut used_records = HashSet::<usize>::new();
    let mut seen_sequences = records
        .iter()
        .map(|record| canonical_sequence(&record.seq))
        .collect::<HashSet<_>>();
    let mut next_isoforms = BTreeMap::<String, usize>::new();
    for record in &records {
        let next = next_isoforms.entry(record.gene.clone()).or_insert(1);
        *next = (*next).max(record.isoform.saturating_add(1));
    }
    let mut output = records;
    let mut rescued_candidates = 0_usize;
    let mut explained_records = 0_usize;
    let mut added_bases = 0_usize;
    for proposal in proposals {
        if proposal
            .contained_records
            .iter()
            .any(|record| used_records.contains(record))
        {
            continue;
        }
        let candidate = &candidates[proposal.candidate];
        if !seen_sequences.insert(canonical_sequence(&candidate.seq)) {
            continue;
        }
        let &parent = proposal
            .contained_records
            .iter()
            .max_by(|&&left, &&right| {
                output[left]
                    .seq
                    .len()
                    .cmp(&output[right].seq.len())
                    .then_with(|| right.cmp(&left))
            })
            .expect("cross-group rescue has contained records");
        let gene = output[parent].gene.clone();
        let isoform = *next_isoforms.entry(gene.clone()).or_insert(1);
        *next_isoforms
            .get_mut(&gene)
            .expect("cross-group rescue isoform counter inserted") += 1;
        let name = format!("{gene}_i{isoform}");
        let explained_names = proposal
            .contained_records
            .iter()
            .map(|&record| output[record].name.as_str())
            .collect::<Vec<_>>()
            .join(",");
        output.push(Record {
            name: name.clone(),
            header: format!(
                "{name} component_spanning_cross_group_rescue=1 candidate_index={} \
                 explained_records={} explained_bases={} explained_percent={} \
                 low_count_kmers={}",
                proposal.candidate + 1,
                explained_names,
                proposal.covered_bases,
                proposal.covered_bases * 100 / candidate.seq.len(),
                proposal.low_count_kmers,
            ),
            seq: candidate.seq.clone(),
            gene,
            component: candidate.component.clone(),
            isoform,
        });
        used_records.extend(proposal.contained_records.iter().copied());
        rescued_candidates += 1;
        explained_records += proposal.contained_records.len();
        added_bases += candidate.seq.len().saturating_sub(proposal.covered_bases);
    }
    (output, rescued_candidates, explained_records, added_bases)
}

fn merged_interval_bases(intervals: &mut [(usize, usize)]) -> usize {
    if intervals.is_empty() {
        return 0;
    }
    intervals.sort_unstable();
    let (mut start, mut end) = intervals[0];
    let mut covered = 0_usize;
    for &(next_start, next_end) in &intervals[1..] {
        if next_start > end {
            covered += end - start;
            start = next_start;
            end = next_end;
        } else {
            end = end.max(next_end);
        }
    }
    covered + end - start
}

fn select_component_spanning_output(
    incumbents: Vec<Record>,
    candidates: &[ComponentSpanningPath],
    sources: &[Record],
    read_kmers: &HashMap<u64, u32>,
    proper_mate_support: &[ProperMateSupport],
    candidate_genes: &[Option<String>],
    k: usize,
    stats: &mut ComponentSpanningStats,
) -> Vec<Record> {
    stats.selection_incumbents = incumbents.len();
    let mut grouped = BTreeMap::<String, Vec<ComponentSelectionCandidate>>::new();
    let mut seen_sequences = HashSet::<Vec<u8>>::new();

    for record in incumbents {
        if !seen_sequences.insert(record.seq.clone()) {
            continue;
        }
        if low_read_kmer_count(&record.seq, k, read_kmers, 2)
            > COMPONENT_SPANNING_SELECTION_INCUMBENT_MAX_LOW_COUNT_KMERS
        {
            stats.selection_incumbents_filtered += 1;
            continue;
        }
        grouped
            .entry(record.gene.clone())
            .or_default()
            .push(ComponentSelectionCandidate {
                kmers: canonical_kmer_set(&record.seq, k),
                record,
                incumbent: true,
            });
    }

    for (index, candidate) in candidates.iter().enumerate() {
        if !seen_sequences.insert(candidate.seq.clone()) {
            continue;
        }
        if minimum_read_kmer_count(&candidate.seq, k, read_kmers)
            < COMPONENT_SPANNING_SELECTION_CANDIDATE_MIN_KMER_COUNT
        {
            stats.selection_candidates_filtered += 1;
            continue;
        }
        let Some(gene) = dominant_source_gene(&candidate.seq, sources) else {
            stats.selection_candidates_filtered += 1;
            continue;
        };
        grouped
            .entry(gene.clone())
            .or_default()
            .push(ComponentSelectionCandidate {
                record: Record {
                    name: format!("{}_candidate{}", candidate.component, index + 1),
                    header: format!(
                        "{}_candidate{} component_spanning_candidate=1 path_record_count={} \
                         path_records={}",
                        candidate.component,
                        index + 1,
                        candidate.members.len(),
                        candidate.members.join(",")
                    ),
                    seq: candidate.seq.clone(),
                    gene,
                    component: candidate.component.clone(),
                    isoform: 0,
                },
                kmers: canonical_kmer_set(&candidate.seq, k),
                incumbent: false,
            });
    }

    append_missing_gene_family_candidates(
        &mut grouped,
        candidates,
        sources,
        read_kmers,
        proper_mate_support,
        candidate_genes,
        k,
        stats,
    );

    stats.selection_groups = grouped.len();
    let mut selected = Vec::<Record>::new();
    for (gene, mut available) in grouped {
        let mut covered = HashSet::<u64>::new();
        let limit = COMPONENT_SPANNING_SELECTION_MAX_PATHS_PER_GROUP.min(available.len());
        let mut group_selected = Vec::<ComponentSelectionCandidate>::new();
        for _ in 0..limit {
            let best = available
                .iter()
                .enumerate()
                .max_by(|(_, left), (_, right)| component_selection_order(left, right, &covered))
                .map(|(index, _)| index)
                .expect("component selection has available candidate");
            let candidate = available.swap_remove(best);
            covered.extend(candidate.kmers.iter().copied());
            group_selected.push(candidate);
        }
        for (offset, mut candidate) in group_selected.into_iter().enumerate() {
            let original = candidate.record.name.clone();
            let name = format!("{}_i{}", gene, offset + 1);
            candidate.record.name.clone_from(&name);
            candidate.record.header = format!(
                "{name} component_spanning_selected=1 selection_source={} original_record={original}",
                if candidate.incumbent {
                    "incumbent"
                } else if candidate
                    .record
                    .header
                    .contains("component_spanning_missing_gene_family_candidate=1")
                {
                    "missing_gene_family"
                } else {
                    "low_count_candidate"
                }
            );
            candidate.record.isoform = offset + 1;
            if candidate.incumbent {
                stats.selection_selected_incumbents += 1;
            } else {
                stats.selection_selected_candidates += 1;
            }
            selected.push(candidate.record);
        }
    }
    selected
}

fn append_final_undercovered_gene_family_candidates(
    mut final_records: Vec<Record>,
    candidates: &[ComponentSpanningPath],
    sources: &[Record],
    read_kmers: &HashMap<u64, u32>,
    proper_mate_support: &[ProperMateSupport],
    candidate_genes: &[Option<String>],
    k: usize,
    stats: &mut ComponentSpanningStats,
) -> (Vec<Record>, BTreeSet<String>) {
    let mut selected_genes = BTreeSet::new();
    if proper_mate_support.len() != candidates.len() || candidate_genes.len() != candidates.len() {
        return (final_records, selected_genes);
    }
    let source_genes = sources
        .iter()
        .map(|source| (source.name.as_str(), source.gene.as_str()))
        .collect::<HashMap<_, _>>();
    let mut represented_kmers = BTreeMap::<String, HashSet<u64>>::new();
    for record in &final_records {
        represented_kmers
            .entry(record.gene.clone())
            .or_default()
            .extend(canonical_kmer_set(&record.seq, k));
    }
    let mut structural_groups = BTreeSet::<String>::new();
    let mut families = BTreeMap::<String, Vec<(usize, HashSet<u64>)>>::new();

    for (index, candidate) in candidates.iter().enumerate() {
        let Some(gene) = candidate_genes.get(index).and_then(Option::as_deref) else {
            continue;
        };
        if !represented_kmers.contains_key(gene) {
            continue;
        }
        structural_groups.insert(gene.to_string());
        let support = proper_mate_support[index];
        if support.raw
            < COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_FAMILY_RAW_SUPPORT
            || support.fractional >= CONTINUOUS_FULL_PROPER_MATE_ADDITIVE_MIN_FRACTIONAL_SUPPORT
            || minimum_read_kmer_count(&candidate.seq, k, read_kmers)
                < COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_KMER_COUNT
            || component_spanning_foreign_source_count(candidate, gene, &source_genes)
                > COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MAX_FOREIGN_SOURCES
            || component_spanning_native_source_count(candidate, gene, &source_genes) == 0
        {
            continue;
        }
        let kmers = canonical_kmer_set(&candidate.seq, k);
        families
            .entry(gene.to_string())
            .or_default()
            .push((index, kmers));
    }
    stats.selection_undercovered_gene_family_structural_groups = structural_groups.len();

    for (gene, family) in families {
        if family.len() < COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_CANDIDATES {
            continue;
        }
        let covered = represented_kmers
            .get(&gene)
            .expect("represented undercovered gene has a k-mer set");
        let Some(selected) = family
            .iter()
            .filter(|candidate| {
                proper_mate_support[candidate.0].raw
                    >= COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_SELECTED_RAW_SUPPORT
                    && component_spanning_native_source_count(
                        &candidates[candidate.0],
                        &gene,
                        &source_genes,
                    ) == COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_NATIVE_SOURCE_RECORDS
            })
            .max_by(|left, right| {
                let left_novel = left
                    .1
                    .iter()
                    .filter(|marker| !covered.contains(marker))
                    .count();
                let right_novel = right
                    .1
                    .iter()
                    .filter(|marker| !covered.contains(marker))
                    .count();
                left_novel
                    .cmp(&right_novel)
                    .then_with(|| {
                        proper_mate_support[left.0]
                            .raw
                            .cmp(&proper_mate_support[right.0].raw)
                    })
                    .then_with(|| {
                        proper_mate_support[left.0]
                            .fractional
                            .cmp(&proper_mate_support[right.0].fractional)
                    })
                    .then_with(|| {
                        candidates[left.0]
                            .seq
                            .len()
                            .cmp(&candidates[right.0].seq.len())
                    })
                    .then_with(|| left.0.cmp(&right.0))
            })
        else {
            continue;
        };
        let support = proper_mate_support[selected.0];
        let novel_kmers = selected
            .1
            .iter()
            .filter(|marker| !covered.contains(marker))
            .count();
        if novel_kmers < COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_NOVEL_KMERS {
            continue;
        }
        let candidate = &candidates[selected.0];
        if !undercovered_gene_family_topology_is_safe(candidate, novel_kmers) {
            continue;
        }
        stats.selection_undercovered_gene_family_eligible_groups += 1;
        stats.selection_undercovered_gene_family_eligible_candidates += family.len();
        stats.selection_undercovered_gene_family_novel_leader_records += 1;
        let reverse = dna::revcomp(&candidate.seq);
        if final_records
            .iter()
            .any(|record| record.seq == candidate.seq || record.seq == reverse)
        {
            continue;
        }
        let original = format!("{}_candidate{}", candidate.component, selected.0 + 1);
        let isoform = final_records
            .iter()
            .filter(|record| record.gene == gene)
            .map(|record| record.isoform)
            .max()
            .unwrap_or(0)
            + 1;
        let name = format!("{gene}_i{isoform}");
        final_records.push(Record {
            name: name.clone(),
            header: format!(
                "{name} component_spanning_final_undercovered_gene_family_candidate=1 \
                 original_record={original} undercovered_gene_family_candidates={} \
                 undercovered_gene_family_representative=novel \
                 undercovered_gene_family_novel_kmers={} \
                 proper_mate_support={} proper_mate_fractional_support={}",
                family.len(),
                novel_kmers,
                support.raw,
                support.fractional,
            ),
            seq: candidate.seq.clone(),
            gene: gene.clone(),
            component: candidate.component.clone(),
            isoform,
        });
        selected_genes.insert(gene);
        stats.selection_undercovered_gene_family_selected_records += 1;
    }
    (final_records, selected_genes)
}

fn undercovered_gene_family_topology_is_safe(
    candidate: &ComponentSpanningPath,
    novel_kmers: usize,
) -> bool {
    if novel_kmers >= COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_GENERAL_MIN_NOVEL_KMERS
    {
        return true;
    }
    let bridge_records = candidate
        .members
        .iter()
        .filter(|member| member.contains("_bridge"))
        .count();
    let read_unitig_records = candidate
        .members
        .iter()
        .filter(|member| member.contains("_read_unitig"))
        .count();
    bridge_records
        <= COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MODERATE_MAX_BRIDGE_RECORDS
        && read_unitig_records
            >= COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MODERATE_MIN_READ_UNITIG_RECORDS
}

fn append_missing_gene_family_candidates(
    grouped: &mut BTreeMap<String, Vec<ComponentSelectionCandidate>>,
    candidates: &[ComponentSpanningPath],
    sources: &[Record],
    read_kmers: &HashMap<u64, u32>,
    proper_mate_support: &[ProperMateSupport],
    candidate_genes: &[Option<String>],
    k: usize,
    stats: &mut ComponentSpanningStats,
) {
    if proper_mate_support.len() != candidates.len() || candidate_genes.len() != candidates.len() {
        return;
    }
    let source_genes = sources
        .iter()
        .map(|source| (source.name.as_str(), source.gene.as_str()))
        .collect::<HashMap<_, _>>();
    let mut structural_groups = BTreeSet::<String>::new();
    let mut families = BTreeMap::<String, Vec<(usize, HashSet<u64>)>>::new();

    for (index, candidate) in candidates.iter().enumerate() {
        let Some(gene) = candidate_genes.get(index).and_then(Option::as_deref) else {
            continue;
        };
        if grouped.contains_key(gene) {
            continue;
        }
        structural_groups.insert(gene.to_string());
        let support = proper_mate_support[index];
        if support.raw < COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MIN_RAW_SUPPORT
            || support.fractional >= CONTINUOUS_FULL_PROPER_MATE_ADDITIVE_MIN_FRACTIONAL_SUPPORT
            || minimum_read_kmer_count(&candidate.seq, k, read_kmers)
                < COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MIN_KMER_COUNT
            || component_spanning_foreign_source_count(candidate, gene, &source_genes)
                > COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MAX_FOREIGN_SOURCES
            || component_spanning_native_source_path(candidate, &source_genes).is_none()
        {
            continue;
        }
        families
            .entry(gene.to_string())
            .or_default()
            .push((index, canonical_kmer_set(&candidate.seq, k)));
    }
    stats.selection_missing_gene_family_structural_groups = structural_groups.len();

    for (gene, family) in families {
        if family.len() < COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MIN_CANDIDATES {
            continue;
        }
        stats.selection_missing_gene_family_eligible_groups += 1;
        stats.selection_missing_gene_family_eligible_candidates += family.len();
        let (selected, use_raw_leader) = component_spanning_family_representative(
            &family,
            candidates,
            proper_mate_support,
            COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MIN_RAW_SUPPORT,
            COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_RAW_LEADER_MIN_CENTRAL_SUPPORT_PERCENT,
        );
        if use_raw_leader {
            stats.selection_missing_gene_family_raw_leader_records += 1;
        } else {
            stats.selection_missing_gene_family_central_leader_records += 1;
        }
        let candidate = &candidates[selected.0];
        let support = proper_mate_support[selected.0];
        let original = format!("{}_candidate{}", candidate.component, selected.0 + 1);
        grouped
            .entry(gene.clone())
            .or_default()
            .push(ComponentSelectionCandidate {
                record: Record {
                    name: original.clone(),
                    header: format!(
                        "{original} component_spanning_missing_gene_family_candidate=1 \
                         missing_gene_family_candidates={} \
                         missing_gene_family_representative={} \
                         proper_mate_support={} proper_mate_fractional_support={}",
                        family.len(),
                        if use_raw_leader { "raw" } else { "central" },
                        support.raw,
                        support.fractional,
                    ),
                    seq: candidate.seq.clone(),
                    gene,
                    component: candidate.component.clone(),
                    isoform: 0,
                },
                kmers: selected.1.clone(),
                incumbent: false,
            });
        stats.selection_missing_gene_family_selected_records += 1;
    }
}

fn component_spanning_family_representative<'a>(
    family: &'a [(usize, HashSet<u64>)],
    candidates: &[ComponentSpanningPath],
    proper_mate_support: &[ProperMateSupport],
    minimum_selected_raw_support: u32,
    raw_leader_min_central_support_percent: u64,
) -> (&'a (usize, HashSet<u64>), bool) {
    let mut frequencies = HashMap::<u64, usize>::new();
    for (_, kmers) in family {
        for &marker in kmers {
            *frequencies.entry(marker).or_insert(0) += 1;
        }
    }
    let central = family
        .iter()
        .max_by(|left, right| {
            let left_sum = left
                .1
                .iter()
                .map(|marker| frequencies.get(marker).copied().unwrap_or(0) as u128)
                .sum::<u128>();
            let right_sum = right
                .1
                .iter()
                .map(|marker| frequencies.get(marker).copied().unwrap_or(0) as u128)
                .sum::<u128>();
            left_sum
                .saturating_mul(right.1.len() as u128)
                .cmp(&right_sum.saturating_mul(left.1.len() as u128))
                .then_with(|| {
                    proper_mate_support[left.0]
                        .raw
                        .cmp(&proper_mate_support[right.0].raw)
                })
                .then_with(|| {
                    proper_mate_support[left.0]
                        .fractional
                        .cmp(&proper_mate_support[right.0].fractional)
                })
                .then_with(|| {
                    candidates[left.0]
                        .seq
                        .len()
                        .cmp(&candidates[right.0].seq.len())
                })
                .then_with(|| left.0.cmp(&right.0))
        })
        .expect("eligible component-spanning family has candidates");
    let raw_leader = family
        .iter()
        .max_by(|left, right| {
            proper_mate_support[left.0]
                .raw
                .cmp(&proper_mate_support[right.0].raw)
                .then_with(|| {
                    proper_mate_support[left.0]
                        .fractional
                        .cmp(&proper_mate_support[right.0].fractional)
                })
                .then_with(|| {
                    candidates[left.0]
                        .seq
                        .len()
                        .cmp(&candidates[right.0].seq.len())
                })
                .then_with(|| left.0.cmp(&right.0))
        })
        .expect("eligible component-spanning family has candidates");
    let raw_support = proper_mate_support[raw_leader.0].raw as u64;
    let central_support = proper_mate_support[central.0].raw as u64;
    let use_raw_leader = (central_support < minimum_selected_raw_support as u64
        && raw_support >= minimum_selected_raw_support as u64)
        || raw_support.saturating_mul(100)
            >= central_support.saturating_mul(raw_leader_min_central_support_percent);
    if use_raw_leader {
        (raw_leader, true)
    } else {
        (central, false)
    }
}

fn component_selection_order(
    left: &ComponentSelectionCandidate,
    right: &ComponentSelectionCandidate,
    covered: &HashSet<u64>,
) -> Ordering {
    let left_novel = left
        .kmers
        .iter()
        .filter(|marker| !covered.contains(marker))
        .count();
    let right_novel = right
        .kmers
        .iter()
        .filter(|marker| !covered.contains(marker))
        .count();
    left_novel
        .cmp(&right_novel)
        .then_with(|| left.record.seq.len().cmp(&right.record.seq.len()))
        .then_with(|| left.incumbent.cmp(&right.incumbent))
        .then_with(|| left.record.name.cmp(&right.record.name))
}

fn low_read_kmer_count(
    sequence: &[u8],
    k: usize,
    read_kmers: &HashMap<u64, u32>,
    maximum: u32,
) -> usize {
    if sequence.len() < k {
        return 0;
    }
    sequence
        .windows(k)
        .filter(|window| {
            let Some(forward) = dna::encode_kmer(window) else {
                return true;
            };
            read_kmers
                .get(&canonical_kmer_code(forward, k))
                .copied()
                .unwrap_or(0)
                <= maximum
        })
        .count()
}

fn minimum_read_kmer_count(sequence: &[u8], k: usize, read_kmers: &HashMap<u64, u32>) -> u32 {
    if sequence.len() < k {
        return 0;
    }
    sequence
        .windows(k)
        .map(|window| {
            dna::encode_kmer(window)
                .and_then(|forward| read_kmers.get(&canonical_kmer_code(forward, k)).copied())
                .unwrap_or(0)
        })
        .min()
        .unwrap_or(0)
}

fn dominant_source_gene(sequence: &[u8], sources: &[Record]) -> Option<String> {
    let reverse = dna::revcomp(sequence);
    let mut counts = BTreeMap::<&str, usize>::new();
    for source in sources {
        if contains(sequence, &source.seq) || contains(&reverse, &source.seq) {
            *counts.entry(source.gene.as_str()).or_default() += 1;
        }
    }
    counts
        .into_iter()
        .max_by(|(left_gene, left_count), (right_gene, right_count)| {
            left_count
                .cmp(right_count)
                .then_with(|| left_gene.cmp(right_gene))
        })
        .map(|(gene, _)| gene.to_string())
}

fn collect_component_spanning_paths(
    records: &[VirtualSpanningRecord],
    min_overlap: usize,
    max_completed: usize,
) -> (Vec<ComponentSpanningPath>, usize, usize, bool) {
    let mut oriented = Vec::<SpanningOrientedRecord>::with_capacity(records.len() * 2);
    for (record, source) in records.iter().enumerate() {
        if source.seq.len() < min_overlap {
            continue;
        }
        oriented.push(SpanningOrientedRecord {
            record,
            reverse: false,
            name: source.name.clone(),
            component: source.component.clone(),
            seq: source.seq.clone(),
        });
        oriented.push(SpanningOrientedRecord {
            record,
            reverse: true,
            name: source.name.clone(),
            component: source.component.clone(),
            seq: dna::revcomp(&source.seq),
        });
    }
    let mut prefixes = HashMap::<Vec<u8>, Vec<(usize, usize)>>::new();
    for (state, record) in oriented.iter().enumerate() {
        for overlap in min_overlap..record.seq.len() {
            prefixes
                .entry(record.seq[overlap - min_overlap..overlap].to_vec())
                .or_default()
                .push((state, overlap));
        }
    }
    let mut adjacency = vec![Vec::<(usize, usize)>::new(); oriented.len()];
    for (left_state, left) in oriented.iter().enumerate() {
        let marker = &left.seq[left.seq.len() - min_overlap..];
        let Some(right_states) = prefixes.get(marker) else {
            continue;
        };
        let mut best = HashMap::<usize, usize>::new();
        for &(right_state, overlap) in right_states {
            let right = &oriented[right_state];
            if left.record == right.record
                || left.component != right.component
                || overlap > left.seq.len()
            {
                continue;
            }
            if left.seq[left.seq.len() - overlap..] == right.seq[..overlap] {
                best.entry(right_state)
                    .and_modify(|prior| *prior = (*prior).max(overlap))
                    .or_insert(overlap);
            }
        }
        adjacency[left_state].extend(best);
        adjacency[left_state]
            .sort_by(|left, right| right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0)));
        adjacency[left_state].dedup();
    }

    let productive_starts = adjacency.iter().filter(|edges| !edges.is_empty()).count();
    let (mut unique, mut completed) = collect_component_spanning_paths_from_starts(
        &oriented,
        &adjacency,
        records.len(),
        max_completed,
        None,
    );
    let path_cap_rebalanced =
        max_completed > 0 && completed >= max_completed && productive_starts > 0;
    if path_cap_rebalanced {
        let base_quota = max_completed / productive_starts;
        let extra_quotas = max_completed % productive_starts;
        let mut quotas = vec![0_usize; oriented.len()];
        let mut rank = 0_usize;
        for (start, edges) in adjacency.iter().enumerate() {
            if edges.is_empty() {
                continue;
            }
            quotas[start] = base_quota + usize::from(rank < extra_quotas);
            rank += 1;
        }
        (unique, completed) = collect_component_spanning_paths_from_starts(
            &oriented,
            &adjacency,
            records.len(),
            0,
            Some(&quotas),
        );
    }
    let mut paths: Vec<ComponentSpanningPath> = unique
        .into_iter()
        .map(|(seq, value)| ComponentSpanningPath {
            component: value.component,
            seq,
            members: value.members,
        })
        .collect();
    paths.sort_by(|left, right| {
        right
            .members
            .len()
            .cmp(&left.members.len())
            .then_with(|| right.seq.len().cmp(&left.seq.len()))
            .then_with(|| left.seq.cmp(&right.seq))
    });
    (paths, completed, productive_starts, path_cap_rebalanced)
}

fn collect_component_spanning_paths_from_starts(
    oriented: &[SpanningOrientedRecord],
    adjacency: &[Vec<(usize, usize)>],
    record_count: usize,
    max_completed: usize,
    start_quotas: Option<&[usize]>,
) -> (HashMap<Vec<u8>, SpanningPathValue>, usize) {
    let mut unique = HashMap::<Vec<u8>, SpanningPathValue>::new();
    let mut completed = 0_usize;
    let mut used = vec![false; record_count];
    for start in 0..oriented.len() {
        if max_completed > 0 && completed >= max_completed {
            break;
        }
        let start_quota = start_quotas.map_or(0, |quotas| quotas[start]);
        if start_quotas.is_some() && start_quota == 0 {
            continue;
        }
        let mut start_completed = 0_usize;
        used[oriented[start].record] = true;
        collect_component_spanning_path_dfs(
            start,
            oriented,
            adjacency,
            &mut used,
            &mut vec![start],
            &mut Vec::new(),
            max_completed,
            &mut completed,
            start_quota,
            &mut start_completed,
            &mut unique,
        );
        used[oriented[start].record] = false;
    }
    (unique, completed)
}

#[allow(clippy::too_many_arguments)]
fn collect_component_spanning_path_dfs(
    current: usize,
    oriented: &[SpanningOrientedRecord],
    adjacency: &[Vec<(usize, usize)>],
    used: &mut [bool],
    states: &mut Vec<usize>,
    overlaps: &mut Vec<usize>,
    max_completed: usize,
    completed: &mut usize,
    max_start_completed: usize,
    start_completed: &mut usize,
    unique: &mut HashMap<Vec<u8>, SpanningPathValue>,
) {
    if (max_completed > 0 && *completed >= max_completed)
        || (max_start_completed > 0 && *start_completed >= max_start_completed)
    {
        return;
    }
    let mut extended = false;
    for &(next, overlap) in &adjacency[current] {
        let record = oriented[next].record;
        if used[record] {
            continue;
        }
        extended = true;
        used[record] = true;
        states.push(next);
        overlaps.push(overlap);
        collect_component_spanning_path_dfs(
            next,
            oriented,
            adjacency,
            used,
            states,
            overlaps,
            max_completed,
            completed,
            max_start_completed,
            start_completed,
            unique,
        );
        overlaps.pop();
        states.pop();
        used[record] = false;
    }
    if extended || states.len() < 2 {
        return;
    }
    *completed += 1;
    *start_completed += 1;
    let mut seq = oriented[states[0]].seq.clone();
    for (&state, &overlap) in states.iter().skip(1).zip(overlaps.iter()) {
        seq.extend_from_slice(&oriented[state].seq[overlap..]);
    }
    let canonical = canonical_sequence(&seq);
    let members = states
        .iter()
        .map(|&state| {
            format!(
                "{}{}",
                oriented[state].name,
                if oriented[state].reverse { "-" } else { "+" }
            )
        })
        .collect::<Vec<_>>();
    let value = SpanningPathValue {
        score: (states.len(), canonical.len()),
        component: oriented[states[0]].component.clone(),
        members,
    };
    match unique.get_mut(&canonical) {
        Some(prior) if value.score > prior.score => *prior = value,
        None => {
            unique.insert(canonical, value);
        }
        _ => {}
    }
}

fn write_component_spanning_candidates(
    path: &Path,
    records: &[ComponentSpanningPath],
    support: &[ProperMateSupport],
    genes: &[Option<String>],
    sources: &[Record],
    solid_read_kmers: &HashMap<u64, u32>,
    singleton_read_kmers: &HashSet<u64>,
    k: usize,
) -> Result<()> {
    ensure_parent(path)?;
    let mut out = BufWriter::new(File::create(path)?);
    let mut component_isoforms = HashMap::<&str, usize>::new();
    let source_genes = sources
        .iter()
        .map(|source| (source.name.as_str(), source.gene.as_str()))
        .collect::<HashMap<_, _>>();
    for (index, record) in records.iter().enumerate() {
        let isoform = component_isoforms
            .entry(record.component.as_str())
            .and_modify(|value| *value += 1)
            .or_insert(1);
        let support = support.get(index).copied().unwrap_or_default();
        let gene = genes
            .get(index)
            .and_then(Option::as_deref)
            .unwrap_or("none");
        let foreign_sources = (gene != "none")
            .then(|| component_spanning_foreign_source_count(record, gene, &source_genes))
            .unwrap_or(0);
        let terminal = canonical_singleton_tip_terminal_variants(
            &record.seq,
            solid_read_kmers,
            singleton_read_kmers,
            k,
        )
        .into_iter()
        .next();
        let terminal_metadata = terminal
            .map(|terminal| {
                format!(
                    " singleton_tip_variant=1 singleton_tip_side={} singleton_tip_added_bases={}",
                    if terminal.prefix { "prefix" } else { "suffix" },
                    terminal.added_bases,
                )
            })
            .unwrap_or_default();
        writeln!(
            out,
            ">{}_g1_i{} component_spanning_candidate=1 candidate_index={} candidate_gene={} foreign_source_records={} proper_mate_support={} proper_mate_unique_support={} proper_mate_fractional_support={} path_record_count={} path_records={}{}",
            record.component,
            isoform,
            index,
            gene,
            foreign_sources,
            support.raw,
            support.unique,
            support.fractional,
            record.members.len(),
            record.members.join(","),
            terminal_metadata,
        )?;
        for chunk in record.seq.chunks(80) {
            out.write_all(chunk)?;
            out.write_all(b"\n")?;
        }
    }
    Ok(())
}

fn is_materialized_path(record: &Record) -> bool {
    record.header.contains("exact_overlap_path=1") || record.header.contains("read_thread_path=1")
}

fn residual_select_materialized_paths(
    records: &[Record],
    k: usize,
    max_per_group: usize,
) -> HashSet<usize> {
    let mut grouped = BTreeMap::<&str, Vec<usize>>::new();
    for (index, record) in records.iter().enumerate() {
        if is_materialized_path(record) {
            grouped.entry(record.gene.as_str()).or_default().push(index);
        }
    }
    let kmers: HashMap<usize, HashSet<u64>> = grouped
        .values()
        .flatten()
        .map(|&index| (index, canonical_kmer_set(&records[index].seq, k)))
        .collect();
    let mut selected = HashSet::new();
    for candidates in grouped.values() {
        let mut available = candidates.clone();
        let mut covered = HashSet::<u64>::new();
        let limit = if max_per_group == 0 {
            available.len()
        } else {
            max_per_group.min(available.len())
        };
        for _ in 0..limit {
            let best_offset = available
                .iter()
                .enumerate()
                .max_by(|&(_, &left), &(_, &right)| {
                    residual_path_order(left, right, records, &kmers, &covered)
                })
                .map(|(offset, _)| offset)
                .expect("available residual candidate");
            let best = available.swap_remove(best_offset);
            covered.extend(kmers[&best].iter().copied());
            selected.insert(best);
        }
    }
    selected
}

fn residual_path_order(
    left: usize,
    right: usize,
    records: &[Record],
    kmers: &HashMap<usize, HashSet<u64>>,
    covered: &HashSet<u64>,
) -> Ordering {
    let left_novel = kmers[&left]
        .iter()
        .filter(|kmer| !covered.contains(kmer))
        .count();
    let right_novel = kmers[&right]
        .iter()
        .filter(|kmer| !covered.contains(kmer))
        .count();
    left_novel
        .cmp(&right_novel)
        .then_with(|| records[left].seq.len().cmp(&records[right].seq.len()))
        .then_with(|| {
            header_u64(&records[left].header, "path_min_thread_support").cmp(&header_u64(
                &records[right].header,
                "path_min_thread_support",
            ))
        })
        .then_with(|| {
            header_u64(&records[left].header, "path_total_thread_support").cmp(&header_u64(
                &records[right].header,
                "path_total_thread_support",
            ))
        })
        .then_with(|| records[right].name.cmp(&records[left].name))
}

fn header_value<'a>(header: &'a str, key: &str) -> Option<&'a str> {
    header
        .split_whitespace()
        .find_map(|field| field.strip_prefix(key)?.strip_prefix('='))
}

fn header_u64(header: &str, key: &str) -> u64 {
    header_value(header, key)
        .and_then(|value| value.parse().ok())
        .unwrap_or(0)
}

fn canonical_kmer_set(sequence: &[u8], k: usize) -> HashSet<u64> {
    if sequence.len() < k {
        return HashSet::new();
    }
    sequence
        .windows(k)
        .filter_map(|window| {
            let forward = dna::encode_kmer(window)?;
            let mut reverse = 0_u64;
            for &base in window.iter().rev() {
                reverse = (reverse << 2) | (3 - dna::enc_base(base)?);
            }
            Some(forward.min(reverse))
        })
        .collect()
}

fn canonical_kmers_sorted(sequence: &[u8], k: usize) -> Vec<u64> {
    let mut kmers = sequence
        .windows(k)
        .filter_map(|window| {
            let forward = dna::encode_kmer(window)?;
            Some(canonical_kmer_code(forward, k))
        })
        .collect::<Vec<_>>();
    kmers.sort_unstable();
    kmers.dedup();
    kmers
}

fn merge_sorted_unique(target: &mut Vec<u64>, incoming: &[u64]) {
    if incoming.is_empty() {
        return;
    }
    let mut merged = Vec::with_capacity(target.len() + incoming.len());
    let (mut left, mut right) = (0, 0);
    while left < target.len() && right < incoming.len() {
        match target[left].cmp(&incoming[right]) {
            Ordering::Less => {
                merged.push(target[left]);
                left += 1;
            }
            Ordering::Greater => {
                merged.push(incoming[right]);
                right += 1;
            }
            Ordering::Equal => {
                merged.push(target[left]);
                left += 1;
                right += 1;
            }
        }
    }
    merged.extend_from_slice(&target[left..]);
    merged.extend_from_slice(&incoming[right..]);
    *target = merged;
}

fn sequence_shape(record_ids: &[usize], records: &[Record], min_overlap: usize) -> Shape {
    if record_ids.is_empty() {
        return Shape::default();
    }
    let mut adjacency = vec![0_u64; record_ids.len()];
    let mut shape = Shape {
        longest_path: 1,
        ..Shape::default()
    };
    for left in 0..record_ids.len() {
        for right in left + 1..record_ids.len() {
            let left_seq = &records[record_ids[left]].seq;
            let right_seq = &records[record_ids[right]].seq;
            if contains(left_seq, right_seq) || contains(right_seq, left_seq) {
                shape.contained_pairs += 1;
            }
            let forward = suffix_prefix_overlap(left_seq, right_seq, min_overlap);
            let reverse = suffix_prefix_overlap(right_seq, left_seq, min_overlap);
            if forward > 0 {
                adjacency[left] |= 1_u64 << right;
                shape.overlap_edges += 1;
                shape.max_overlap = shape.max_overlap.max(forward);
            }
            if reverse > 0 {
                adjacency[right] |= 1_u64 << left;
                shape.overlap_edges += 1;
                shape.max_overlap = shape.max_overlap.max(reverse);
            }
        }
    }
    for start in 0..record_ids.len() {
        longest_path(start, 1_u64 << start, &adjacency, &mut shape.longest_path);
    }
    shape
}

fn longest_path(current: usize, seen: u64, adjacency: &[u64], best: &mut usize) {
    *best = (*best).max(seen.count_ones() as usize);
    let mut next = adjacency[current] & !seen;
    while next != 0 {
        let idx = next.trailing_zeros() as usize;
        next &= next - 1;
        longest_path(idx, seen | (1_u64 << idx), adjacency, best);
    }
}

fn suffix_prefix_overlap(left: &[u8], right: &[u8], minimum: usize) -> usize {
    let limit = left.len().min(right.len());
    if limit < minimum {
        return 0;
    }
    for overlap in (minimum..=limit).rev() {
        if left[left.len() - overlap..] == right[..overlap] {
            return overlap;
        }
    }
    0
}

fn contains(haystack: &[u8], needle: &[u8]) -> bool {
    needle.is_empty()
        || (needle.len() <= haystack.len() && haystack.windows(needle.len()).any(|w| w == needle))
}

fn join_records(record_ids: &[usize], records: &[Record], spacer: &[u8]) -> Vec<u8> {
    let capacity = record_ids
        .iter()
        .map(|&idx| records[idx].seq.len())
        .sum::<usize>()
        + spacer.len() * record_ids.len().saturating_sub(1);
    let mut out = Vec::with_capacity(capacity);
    for (offset, &record_idx) in record_ids.iter().enumerate() {
        if offset > 0 {
            out.extend_from_slice(spacer);
        }
        out.extend_from_slice(&records[record_idx].seq);
    }
    out
}

fn record_names(local_records: &[usize], group: &Group, records: &[Record]) -> String {
    local_records
        .iter()
        .map(|&local_idx| records[group.records[local_idx]].name.as_str())
        .collect::<Vec<_>>()
        .join(",")
}

fn first_read_length(path: &Path) -> Result<usize> {
    let mut reader = FastxReader::from_path(path)?;
    let mut sequence = Vec::new();
    if reader.next_sequence_into(&mut sequence)? {
        Ok(sequence.len())
    } else {
        Ok(0)
    }
}

fn read_fasta(path: &Path) -> Result<Vec<Record>> {
    let mut reader = open_reader(path)?;
    let mut line = String::new();
    let mut header: Option<String> = None;
    let mut seq = Vec::<u8>::new();
    let mut records = Vec::new();
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(value) = trimmed.strip_prefix('>') {
            if let Some(previous) = header.replace(value.to_string()) {
                add_record(previous, std::mem::take(&mut seq), &mut records);
            }
        } else {
            seq.extend_from_slice(trimmed.as_bytes());
        }
    }
    if let Some(previous) = header {
        add_record(previous, seq, &mut records);
    }
    Ok(records)
}

fn add_record(header: String, mut seq: Vec<u8>, records: &mut Vec<Record>) {
    seq.make_ascii_uppercase();
    let name = header
        .split_whitespace()
        .next()
        .unwrap_or_default()
        .to_string();
    let (gene, isoform) = parse_gene_isoform(&name);
    let component = parse_component(&name);
    records.push(Record {
        name,
        header,
        seq,
        gene,
        component,
        isoform,
    });
}

fn parse_component(name: &str) -> String {
    let Some(component_end) = name.find("_g") else {
        return name.to_string();
    };
    let component = &name[..component_end];
    if component.strip_prefix("MinTx_c").is_some_and(|suffix| {
        !suffix.is_empty() && suffix.bytes().all(|byte| byte.is_ascii_digit())
    }) {
        component.to_string()
    } else {
        name.to_string()
    }
}

fn parse_gene_isoform(name: &str) -> (String, usize) {
    if let Some(offset) = name.rfind("_i") {
        let gene = &name[..offset];
        let isoform = &name[offset + 2..];
        if gene.starts_with("MinTx_c")
            && gene.contains("_g")
            && !isoform.is_empty()
            && isoform.bytes().all(|byte| byte.is_ascii_digit())
        {
            return (gene.to_string(), isoform.parse().unwrap_or(0));
        }
    }
    (name.to_string(), 0)
}

fn open_reader(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let input: Box<dyn Read> = if path
        .extension()
        .and_then(|value| value.to_str())
        .is_some_and(|value| value.eq_ignore_ascii_case("gz"))
    {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    Ok(Box::new(BufReader::new(input)))
}

fn write_fasta<'a>(path: &Path, records: impl Iterator<Item = &'a Record>) -> Result<()> {
    ensure_parent(path)?;
    let mut out = BufWriter::new(File::create(path)?);
    for record in records {
        writeln!(out, ">{0}", record.header)?;
        for chunk in record.seq.chunks(80) {
            out.write_all(chunk)?;
            out.write_all(b"\n")?;
        }
    }
    Ok(())
}

fn write_details(
    path: &Path,
    rows: &[Candidate],
    groups: &[Group],
    records: &[Record],
) -> Result<()> {
    ensure_parent(path)?;
    let mut out = BufWriter::new(File::create(path)?);
    writeln!(out, "{}", DETAIL_FIELDS.join("\t"))?;
    for row in rows {
        let group = groups
            .iter()
            .find(|group| group.gene == row.gene)
            .with_context(|| format!("missing detail group {}", row.gene))?;
        let names = record_names(&row.records, group, records);
        let internal_fraction = if row.total_links + row.external_links == 0 {
            0.0
        } else {
            row.total_links as f64 / (row.total_links + row.external_links) as f64
        };
        let values = vec![
            row.pack_id.clone(),
            group.gene.clone(),
            row.records.len().to_string(),
            names.clone(),
            row.records.len().to_string(),
            names.clone(),
            row.dropped_shared_records.clone(),
            fmt6(row.selected_pack_jaccard),
            row.record_pairs.to_string(),
            row.linked_pairs.to_string(),
            fmt6(linked_fraction(row)),
            row.total_links.to_string(),
            row.external_links.to_string(),
            fmt6(internal_fraction),
            row.min_link.to_string(),
            row.max_link.to_string(),
            fmt6(row.mean_link),
            fmt6(row.mean_anchor),
            row.min_anchor.to_string(),
            row.unique_sum.to_string(),
            row.unique_min.to_string(),
            "0".to_string(),
            String::new(),
            row.records.len().to_string(),
            names,
            row.shape.contained_pairs.to_string(),
            row.shape.overlap_edges.to_string(),
            row.shape.max_overlap.to_string(),
            row.shape.longest_path.to_string(),
            fmt6(row.shape.longest_path as f64 / row.records.len().max(1) as f64),
            row.stitch_member_count.to_string(),
            row.score.to_string(),
            row.score.to_string(),
            row.status.clone(),
        ];
        writeln!(out, "{}", values.join("\t"))?;
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn write_summary(
    path: &Path,
    args: &StitchArgs,
    input_records: usize,
    output_records: usize,
    groups: usize,
    candidate_packs: usize,
    selected: &[(usize, u64, u64, String)],
    duplicate_packs: usize,
    stitched_records: usize,
    stitched_members: usize,
    overlap_filtered: usize,
    exact_overlap_path_records: usize,
    exact_overlap_path_members: usize,
    read_thread_candidate_edges: usize,
    read_thread_supported_edges: usize,
    read_thread_short_overlap_edges: usize,
    read_thread_insertion_edges: usize,
    read_thread_path_records: usize,
    read_thread_path_members: usize,
    read_anchor_stats: ReadAnchorStats,
    terminal_extended_paths: usize,
    terminal_prefix_added_bases: usize,
    terminal_suffix_added_bases: usize,
    residual_materialized_candidates: usize,
    residual_materialized_selected: usize,
    residual_materialized_suppressed: usize,
    residual_source_records_suppressed: usize,
    residual_pack_records_suppressed: usize,
    component_spanning: ComponentSpanningStats,
) -> Result<()> {
    ensure_parent(path)?;
    let selected_groups: HashSet<&str> = selected.iter().map(|row| row.3.as_str()).collect();
    let values = vec![
        args.stitch_preset.name().to_string(),
        input_records.to_string(),
        output_records.to_string(),
        groups.to_string(),
        candidate_packs.to_string(),
        selected.len().to_string(),
        selected_groups.len().to_string(),
        duplicate_packs.to_string(),
        fmt6(mean_usize(selected.iter().map(|row| row.0))),
        fmt6(mean_u64(selected.iter().map(|row| row.1))),
        fmt6(mean_u64(selected.iter().map(|row| row.2))),
        args.max_selected_union_records.to_string(),
        "0".to_string(),
        "1".to_string(),
        "0".to_string(),
        py_bool(args.stitch_selected_packs).to_string(),
        args.min_selected_pack_stitch_links.to_string(),
        args.min_selected_pack_stitch_overlap_edges.to_string(),
        stitched_records.to_string(),
        stitched_members.to_string(),
        overlap_filtered.to_string(),
        "0".to_string(),
        args.min_pack_overlap_bases.to_string(),
        "0".to_string(),
        "0".to_string(),
        "0".to_string(),
        "0".to_string(),
        "0".to_string(),
        "0".to_string(),
        "0".to_string(),
        "0".to_string(),
        "0".to_string(),
        "0.5".to_string(),
        "False".to_string(),
        "1".to_string(),
        "0".to_string(),
        "False".to_string(),
        "0".to_string(),
        args.spacer_bases.to_string(),
        py_bool(args.emit_exact_overlap_paths).to_string(),
        if args.exact_path_min_overlap_bases == 0 {
            args.k.saturating_sub(1).max(1).to_string()
        } else {
            args.exact_path_min_overlap_bases.to_string()
        },
        args.min_exact_path_records.to_string(),
        args.max_exact_paths_per_group.to_string(),
        exact_overlap_path_records.to_string(),
        exact_overlap_path_members.to_string(),
        py_bool(args.emit_read_thread_paths).to_string(),
        args.read_thread_anchor_bases.to_string(),
        read_anchor_stats.observed_read_length.to_string(),
        py_bool(read_anchor_stats.adaptive).to_string(),
        args.read_thread_min_support.to_string(),
        args.read_thread_max_connector_bases.to_string(),
        args.max_read_thread_paths_per_group.to_string(),
        read_thread_candidate_edges.to_string(),
        read_thread_supported_edges.to_string(),
        read_thread_short_overlap_edges.to_string(),
        read_thread_insertion_edges.to_string(),
        read_thread_path_records.to_string(),
        read_thread_path_members.to_string(),
        py_bool(args.extend_materialized_path_terminals).to_string(),
        args.terminal_extension_max_bases.to_string(),
        args.terminal_extension_min_support.to_string(),
        terminal_extended_paths.to_string(),
        terminal_prefix_added_bases.to_string(),
        terminal_suffix_added_bases.to_string(),
        py_bool(args.high_error_terminal_extension).to_string(),
        py_bool(args.residual_select_materialized_paths).to_string(),
        args.max_materialized_paths_per_group.to_string(),
        py_bool(args.materialized_paths_only).to_string(),
        residual_materialized_candidates.to_string(),
        residual_materialized_selected.to_string(),
        residual_materialized_suppressed.to_string(),
        residual_source_records_suppressed.to_string(),
        residual_pack_records_suppressed.to_string(),
        py_bool(args.component_spanning_candidates_out.is_some()).to_string(),
        args.component_spanning_min_count.to_string(),
        args.component_spanning_max_bridge_edges.to_string(),
        args.component_spanning_beam_width.to_string(),
        args.component_spanning_max_bridges_per_pair.to_string(),
        args.component_spanning_max_paths.to_string(),
        component_spanning.distinct_read_kmers.to_string(),
        component_spanning.solid_read_kmers.to_string(),
        component_spanning.endpoint_pairs.to_string(),
        component_spanning.bridge_records.to_string(),
        py_bool(args.component_spanning_read_unitigs).to_string(),
        args.component_spanning_read_unitig_min_len.to_string(),
        component_spanning.read_unitigs.to_string(),
        py_bool(args.component_spanning_singleton_terminal_walk).to_string(),
        args.component_spanning_singleton_terminal_max_edges
            .to_string(),
        args.component_spanning_singleton_terminal_max_bases
            .to_string(),
        component_spanning
            .singleton_terminal_extended_candidates
            .to_string(),
        component_spanning
            .singleton_terminal_prefix_bases
            .to_string(),
        component_spanning
            .singleton_terminal_suffix_bases
            .to_string(),
        py_bool(args.component_spanning_terminal_source_rejoin).to_string(),
        args.component_spanning_terminal_source_rejoin_min_support_gain
            .to_string(),
        component_spanning
            .terminal_source_rejoined_candidates
            .to_string(),
        component_spanning
            .terminal_source_rejoin_prefix_bases
            .to_string(),
        component_spanning
            .terminal_source_rejoin_suffix_bases
            .to_string(),
        component_spanning.completed_paths.to_string(),
        component_spanning.productive_starts.to_string(),
        py_bool(component_spanning.path_cap_rebalanced).to_string(),
        component_spanning.candidate_paths.to_string(),
        py_bool(component_spanning.selection_requested).to_string(),
        py_bool(component_spanning.selection_applied).to_string(),
        COMPONENT_SPANNING_SELECTION_MIN_READ_LENGTH.to_string(),
        COMPONENT_SPANNING_SELECTION_CANDIDATE_MIN_KMER_COUNT.to_string(),
        COMPONENT_SPANNING_SELECTION_INCUMBENT_MAX_LOW_COUNT_KMERS.to_string(),
        COMPONENT_SPANNING_SELECTION_MAX_PATHS_PER_GROUP.to_string(),
        component_spanning.selection_incumbents.to_string(),
        component_spanning.selection_incumbents_filtered.to_string(),
        component_spanning.selection_candidates_filtered.to_string(),
        component_spanning.selection_groups.to_string(),
        component_spanning.selection_selected_incumbents.to_string(),
        component_spanning.selection_selected_candidates.to_string(),
        COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MIN_KMER_COUNT.to_string(),
        COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MIN_RAW_SUPPORT.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_ADDITIVE_MIN_FRACTIONAL_SUPPORT.to_string(),
        COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MIN_CANDIDATES.to_string(),
        COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_MAX_FOREIGN_SOURCES.to_string(),
        COMPONENT_SPANNING_SELECTION_MISSING_GENE_FAMILY_RAW_LEADER_MIN_CENTRAL_SUPPORT_PERCENT
            .to_string(),
        component_spanning
            .selection_missing_gene_family_structural_groups
            .to_string(),
        component_spanning
            .selection_missing_gene_family_eligible_groups
            .to_string(),
        component_spanning
            .selection_missing_gene_family_eligible_candidates
            .to_string(),
        component_spanning
            .selection_missing_gene_family_raw_leader_records
            .to_string(),
        component_spanning
            .selection_missing_gene_family_central_leader_records
            .to_string(),
        component_spanning
            .selection_missing_gene_family_selected_records
            .to_string(),
        COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_KMER_COUNT.to_string(),
        COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_FAMILY_RAW_SUPPORT.to_string(),
        COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_SELECTED_RAW_SUPPORT.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_ADDITIVE_MIN_FRACTIONAL_SUPPORT.to_string(),
        COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_CANDIDATES.to_string(),
        COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MAX_FOREIGN_SOURCES.to_string(),
        COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_NATIVE_SOURCE_RECORDS.to_string(),
        COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_NOVEL_KMERS.to_string(),
        COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_GENERAL_MIN_NOVEL_KMERS.to_string(),
        COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MODERATE_MAX_BRIDGE_RECORDS
            .to_string(),
        COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MODERATE_MIN_READ_UNITIG_RECORDS
            .to_string(),
        component_spanning
            .selection_undercovered_gene_family_structural_groups
            .to_string(),
        component_spanning
            .selection_undercovered_gene_family_eligible_groups
            .to_string(),
        component_spanning
            .selection_undercovered_gene_family_eligible_candidates
            .to_string(),
        component_spanning
            .selection_undercovered_gene_family_novel_leader_records
            .to_string(),
        component_spanning
            .selection_undercovered_gene_family_selected_records
            .to_string(),
        py_bool(!args.no_component_spanning_cross_group_rescue).to_string(),
        COMPONENT_SPANNING_CROSS_GROUP_RESCUE_MIN_EXPLAINED_PERCENT.to_string(),
        COMPONENT_SPANNING_CROSS_GROUP_RESCUE_MAX_LOW_COUNT_KMERS.to_string(),
        read_anchor_stats
            .observed_read_length
            .saturating_mul(COMPONENT_SPANNING_CROSS_GROUP_RESCUE_MIN_READ_LENGTHS)
            .to_string(),
        read_anchor_stats
            .observed_read_length
            .saturating_mul(COMPONENT_SPANNING_CROSS_GROUP_RESCUE_MIN_READ_LENGTHS)
            .to_string(),
        component_spanning.cross_group_rescue_candidates.to_string(),
        component_spanning
            .cross_group_rescue_explained_records
            .to_string(),
        component_spanning.cross_group_rescue_added_bases.to_string(),
        py_bool(args.component_spanning_proper_mate_selection).to_string(),
        py_bool(args.component_spanning_proper_mate_additive).to_string(),
        args.component_spanning_proper_mate_additive_min_fractional_support
            .to_string(),
        args.component_spanning_proper_mate_additive_max_source_records
            .to_string(),
        component_spanning
            .proper_mate_additive_filtered_candidates
            .to_string(),
        component_spanning.proper_mate_additive_records.to_string(),
        py_bool(args.component_spanning_proper_mate_singleton_tip_variants).to_string(),
        component_spanning
            .proper_mate_singleton_tip_redundant_filtered_records
            .to_string(),
        component_spanning
            .proper_mate_singleton_tip_records
            .to_string(),
        py_bool(args.component_spanning_proper_mate_second_order_singleton_rejoins).to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_EXTENSION_RAW_SUPPORT.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_CONTAINER_RAW_SUPPORT.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_CONTAINER_SUPPORT_RATIO.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_EXTENSION_SOURCE_RECORDS.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_CONTAINER_SOURCE_RECORDS.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_CONTAINER_FOREIGN_SOURCE_RECORDS.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_SHARED_TERMINAL_BASES.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_EXTENSION_BASES.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MIN_CONTAINER_REMAINDER_BASES.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MAX_BRIDGE_EDGES.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SECOND_ORDER_MAX_SINGLETON_EDGES.to_string(),
        component_spanning
            .proper_mate_second_order_extension_candidates
            .to_string(),
        component_spanning
            .proper_mate_second_order_eligible_pairs
            .to_string(),
        component_spanning
            .proper_mate_second_order_accepted_rejoins
            .to_string(),
        component_spanning
            .proper_mate_second_order_records
            .to_string(),
        component_spanning
            .proper_mate_second_order_redundant_filtered_records
            .to_string(),
        py_bool(args.component_spanning_final_candidate_terminal_replacements).to_string(),
        CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MIN_RAW_SUPPORT.to_string(),
        CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MIN_ANCHOR_BASES.to_string(),
        CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MIN_ADDED_BASES.to_string(),
        CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MAX_ADDED_BASES.to_string(),
        CONTINUOUS_FULL_FINAL_CANDIDATE_TERMINAL_MAX_SECONDARY_OVERHANG_BASES.to_string(),
        component_spanning
            .final_candidate_terminal_eligible_candidates
            .to_string(),
        component_spanning
            .final_candidate_terminal_replaced_records
            .to_string(),
        component_spanning
            .final_candidate_terminal_redundant_filtered_records
            .to_string(),
        component_spanning
            .final_candidate_terminal_prefix_bases
            .to_string(),
        component_spanning
            .final_candidate_terminal_suffix_bases
            .to_string(),
        py_bool(
            args.component_spanning_final_incumbent_read_overhangs
                && args.component_spanning_final_incumbent_read_overhang_max_iterations > 0,
        )
        .to_string(),
        CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES.to_string(),
        CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_OVERLAP_BASES.to_string(),
        CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MIN_SUPPORT.to_string(),
        CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MIN_KMER_COUNT.to_string(),
        CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ADDED_BASES.to_string(),
        args.component_spanning_final_incumbent_read_overhang_max_iterations
            .to_string(),
        py_bool(args.component_spanning_final_incumbent_short_mate_read_overhangs).to_string(),
        py_bool(args.component_spanning_final_incumbent_long_read_overhangs).to_string(),
        CONTINUOUS_FULL_FINAL_INCUMBENT_LONG_READ_OVERHANG_MIN_READ_LENGTHS.to_string(),
        CONTINUOUS_FULL_FINAL_INCUMBENT_LONG_READ_OVERHANG_MAX_ADDED_BASES.to_string(),
        read_anchor_stats
            .observed_read_length
            .saturating_add(CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES)
            .to_string(),
        component_spanning
            .final_incumbent_read_overhang_scan_passes
            .to_string(),
        component_spanning
            .final_incumbent_read_overhang_eligible_records
            .to_string(),
        component_spanning
            .final_incumbent_read_overhang_short_eligible_records
            .to_string(),
        component_spanning
            .final_incumbent_read_overhang_short_mate_activated_records
            .to_string(),
        component_spanning
            .final_incumbent_read_overhang_long_eligible_records
            .to_string(),
        component_spanning
            .final_incumbent_read_overhang_long_chain_records
            .to_string(),
        component_spanning
            .final_incumbent_read_overhang_long_chain_extra_prefix_bases
            .to_string(),
        component_spanning
            .final_incumbent_read_overhang_long_chain_extra_suffix_bases
            .to_string(),
        component_spanning
            .final_incumbent_read_overhang_extended_records
            .to_string(),
        component_spanning
            .final_incumbent_read_overhang_prefix_bases
            .to_string(),
        component_spanning
            .final_incumbent_read_overhang_suffix_bases
            .to_string(),
        py_bool(args.component_spanning_proper_mate_singleton_tip_source1_short_ladders)
            .to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MIN_FRACTIONAL_SUPPORT.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MAX_FRACTIONAL_SUPPORT.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_SOURCE_RECORDS.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MAX_FOREIGN_SOURCES.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MAX_ADDED_BASES.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MIN_CORROBORATING_SUPPORT_PERCENT
            .to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MIN_CORROBORATING_CANDIDATES
            .to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE1_SHORT_MIN_CORROBORATING_SOURCE_PATHS
            .to_string(),
        component_spanning
            .proper_mate_singleton_tip_source1_short_candidate_variants
            .to_string(),
        component_spanning
            .proper_mate_singleton_tip_source1_short_accepted_variants
            .to_string(),
        component_spanning
            .proper_mate_singleton_tip_source1_short_records
            .to_string(),
        py_bool(args.component_spanning_proper_mate_singleton_tip_source2_ladders).to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_MIN_FRACTIONAL_SUPPORT.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_SOURCE_RECORDS.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_MIN_CORROBORATING_SUPPORT_PERCENT
            .to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_MIN_CORROBORATING_CANDIDATES.to_string(),
        CONTINUOUS_FULL_PROPER_MATE_SINGLETON_TIP_SOURCE2_MIN_CORROBORATING_SOURCE_PATHS
            .to_string(),
        component_spanning
            .proper_mate_singleton_tip_source2_candidate_variants
            .to_string(),
        component_spanning
            .proper_mate_singleton_tip_source2_accepted_variants
            .to_string(),
        component_spanning
            .proper_mate_singleton_tip_source2_records
            .to_string(),
        py_bool(args.component_spanning_final_incumbent_dominant_terminal_variants).to_string(),
        FINAL_INCUMBENT_DOMINANT_TERMINAL_MIN_BASES.to_string(),
        FINAL_INCUMBENT_DOMINANT_TERMINAL_MAX_BASES_EXCLUSIVE
            .saturating_sub(1)
            .to_string(),
        FINAL_INCUMBENT_DOMINANT_TERMINAL_SHORT_OPPOSITE_MIN_K.to_string(),
        args.k.saturating_sub(1).to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_short_opposite_candidates
            .to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_short_opposite_replaced_records
            .to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_short_opposite_redundant_filtered_records
            .to_string(),
        FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_PREFIX_MIN_BASES.to_string(),
        FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_PREFIX_MAX_BASES.to_string(),
        FINAL_INCUMBENT_DOMINANT_TERMINAL_LONG_PREFIX_MIN_READ_LENGTHS.to_string(),
        args.k.saturating_sub(1).to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_long_prefix_candidates
            .to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_long_prefix_replaced_records
            .to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_long_prefix_redundant_filtered_records
            .to_string(),
        CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES.to_string(),
        FINAL_LONG_PREFIX_PHASED_OVERHANG_PREFIX_MIN_SUPPORT.to_string(),
        FINAL_LONG_PREFIX_PHASED_OVERHANG_SUFFIX_MIN_SUPPORT.to_string(),
        FINAL_LONG_PREFIX_PHASED_OVERHANG_MIN_MATE_SUPPORT.to_string(),
        FINAL_LONG_PREFIX_PHASED_OVERHANG_MAX_ADDED_BASES.to_string(),
        component_spanning
            .final_long_prefix_phased_overhang_eligible_records
            .to_string(),
        component_spanning
            .final_long_prefix_phased_overhang_candidate_sides
            .to_string(),
        component_spanning
            .final_long_prefix_phased_overhang_replaced_records
            .to_string(),
        component_spanning
            .final_long_prefix_phased_overhang_redundant_filtered_records
            .to_string(),
        component_spanning
            .final_long_prefix_phased_overhang_prefix_bases
            .to_string(),
        component_spanning
            .final_long_prefix_phased_overhang_suffix_bases
            .to_string(),
        CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_ANCHOR_BASES.to_string(),
        FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_PREFIX_MIN_COMPATIBLE_SUPPORT.to_string(),
        FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_SUFFIX_MIN_COMPATIBLE_SUPPORT.to_string(),
        FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_SUFFIX_MIN_RAW_SUPPORT.to_string(),
        FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_MIN_MATE_SUPPORT.to_string(),
        FINAL_SELECTED_TWO_SIDED_PHASED_OVERHANG_MAX_TOTAL_ADDED_BASES.to_string(),
        component_spanning
            .final_selected_two_sided_phased_overhang_eligible_records
            .to_string(),
        component_spanning
            .final_selected_two_sided_phased_overhang_candidate_records
            .to_string(),
        component_spanning
            .final_selected_two_sided_phased_overhang_replaced_records
            .to_string(),
        component_spanning
            .final_selected_two_sided_phased_overhang_redundant_filtered_records
            .to_string(),
        component_spanning
            .final_selected_two_sided_phased_overhang_prefix_bases
            .to_string(),
        component_spanning
            .final_selected_two_sided_phased_overhang_suffix_bases
            .to_string(),
        FINAL_SELECTED_STRONG_PHASED_OVERHANG_MIN_RAW_SUPPORT.to_string(),
        FINAL_SELECTED_STRONG_PHASED_OVERHANG_MIN_COMPATIBLE_SUPPORT.to_string(),
        FINAL_SELECTED_STRONG_PHASED_OVERHANG_MIN_MATE_SUPPORT.to_string(),
        FINAL_SELECTED_STRONG_PHASED_OVERHANG_MAX_TOTAL_ADDED_BASES.to_string(),
        component_spanning
            .final_selected_strong_phased_overhang_candidate_records
            .to_string(),
        component_spanning
            .final_selected_strong_phased_overhang_replaced_records
            .to_string(),
        component_spanning
            .final_selected_strong_phased_overhang_redundant_filtered_records
            .to_string(),
        component_spanning
            .final_selected_strong_phased_overhang_prefix_bases
            .to_string(),
        component_spanning
            .final_selected_strong_phased_overhang_suffix_bases
            .to_string(),
        FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MIN_UNIQUE_SUPPORT.to_string(),
        py_bool(FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_REQUIRE_SAME_GENE_SOURCE_PATH).to_string(),
        FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MIN_RAW_SUPPORT.to_string(),
        FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MIN_COMPATIBLE_SUPPORT.to_string(),
        FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MIN_MATE_SUPPORT.to_string(),
        FINAL_PROPER_MATE_UNIQUE_PHASED_OVERHANG_MAX_TOTAL_ADDED_BASES.to_string(),
        component_spanning
            .final_proper_mate_unique_phased_overhang_eligible_records
            .to_string(),
        component_spanning
            .final_proper_mate_unique_phased_overhang_candidate_records
            .to_string(),
        component_spanning
            .final_proper_mate_unique_phased_overhang_replaced_records
            .to_string(),
        component_spanning
            .final_proper_mate_unique_phased_overhang_redundant_filtered_records
            .to_string(),
        component_spanning
            .final_proper_mate_unique_phased_overhang_prefix_bases
            .to_string(),
        component_spanning
            .final_proper_mate_unique_phased_overhang_suffix_bases
            .to_string(),
        FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MIN_RAW_SUPPORT.to_string(),
        FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MIN_COMPATIBLE_SUPPORT.to_string(),
        FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MIN_MATE_SUPPORT.to_string(),
        FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MAX_TOTAL_ADDED_BASES.to_string(),
        component_spanning
            .final_transformed_nested_phased_overhang_eligible_records
            .to_string(),
        component_spanning
            .final_transformed_nested_phased_overhang_candidate_records
            .to_string(),
        component_spanning
            .final_transformed_nested_phased_overhang_replaced_records
            .to_string(),
        component_spanning
            .final_transformed_nested_phased_overhang_redundant_filtered_records
            .to_string(),
        component_spanning
            .final_transformed_nested_phased_overhang_prefix_bases
            .to_string(),
        component_spanning
            .final_transformed_nested_phased_overhang_suffix_bases
            .to_string(),
        FINAL_TRANSFORMED_NESTED_PHASED_OVERHANG_MAX_ROUNDS.to_string(),
        component_spanning
            .final_transformed_nested_phased_overhang_scan_passes
            .to_string(),
        component_spanning
            .final_transformed_nested_phased_overhang_second_round_candidate_records
            .to_string(),
        component_spanning
            .final_transformed_nested_phased_overhang_second_round_replaced_records
            .to_string(),
        component_spanning
            .final_transformed_nested_phased_overhang_second_round_redundant_filtered_records
            .to_string(),
        component_spanning
            .final_transformed_nested_phased_overhang_second_round_prefix_bases
            .to_string(),
        component_spanning
            .final_transformed_nested_phased_overhang_second_round_suffix_bases
            .to_string(),
        FINAL_SAME_PROVENANCE_NEAR_CONTAINMENT_MIN_OVERLAP_BASES.to_string(),
        FINAL_SAME_PROVENANCE_NEAR_CONTAINMENT_MAX_ADDED_EACH_SIDE.to_string(),
        FINAL_SAME_PROVENANCE_NEAR_CONTAINMENT_MIN_RECIPROCAL_OVERLAP_PERCENT.to_string(),
        component_spanning
            .final_same_provenance_near_containment_candidate_records
            .to_string(),
        component_spanning
            .final_same_provenance_near_containment_added_records
            .to_string(),
        component_spanning
            .final_same_provenance_near_containment_novel_bases
            .to_string(),
        FINAL_CROSS_ISOFORM_INTERNAL_COMPLETION_MIN_RAW_SUPPORT.to_string(),
        FINAL_CROSS_ISOFORM_INTERNAL_COMPLETION_MAX_ADDED_BASES.to_string(),
        FINAL_CROSS_ISOFORM_INTERNAL_COMPLETION_MIN_KMER_JACCARD_PERMILLE.to_string(),
        FINAL_CROSS_ISOFORM_INTERNAL_COMPLETION_MAX_FINAL_GENE_RECORDS.to_string(),
        component_spanning
            .final_cross_isoform_internal_completion_structural_candidates
            .to_string(),
        component_spanning
            .final_cross_isoform_internal_completion_family_dominated_candidates
            .to_string(),
        component_spanning
            .final_cross_isoform_internal_completion_eligible_candidates
            .to_string(),
        component_spanning
            .final_cross_isoform_internal_completion_added_records
            .to_string(),
        component_spanning
            .final_cross_isoform_internal_completion_added_bases
            .to_string(),
        FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_RAW_SUPPORT.to_string(),
        FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_ADDED_BASES.to_string(),
        FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MAX_ADDED_READ_LENGTHS.to_string(),
        FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_KMER_JACCARD_PERMILLE.to_string(),
        FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MAX_NESTED_DELTA_BASES.to_string(),
        FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MIN_CORROBORATOR_SUPPORT_PERCENT.to_string(),
        FINAL_CROSS_SOURCE_NESTED_INTERNAL_COMPLETION_MAX_FINAL_GENE_RECORDS.to_string(),
        component_spanning
            .final_cross_source_nested_internal_completion_structural_candidates
            .to_string(),
        component_spanning
            .final_cross_source_nested_internal_completion_corroborated_candidates
            .to_string(),
        component_spanning
            .final_cross_source_nested_internal_completion_replaced_records
            .to_string(),
        component_spanning
            .final_cross_source_nested_internal_completion_added_bases
            .to_string(),
        FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_RAW_SUPPORT.to_string(),
        FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_FAMILY_SUPPORT_PERCENT.to_string(),
        FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_EDGE_PAIR_SUPPORT.to_string(),
        FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_KMER_JACCARD_PERMILLE.to_string(),
        FINAL_BRIDGE_RECTANGLE_COMPLETION_MIN_FINAL_GENE_RECORDS.to_string(),
        FINAL_BRIDGE_RECTANGLE_COMPLETION_MAX_FINAL_GENE_RECORDS.to_string(),
        FINAL_BRIDGE_RECTANGLE_COMPLETION_MAX_INCUMBENT_LENGTH_PERCENT.to_string(),
        component_spanning
            .final_bridge_rectangle_completion_structural_families
            .to_string(),
        component_spanning
            .final_bridge_rectangle_completion_complete_rectangles
            .to_string(),
        component_spanning
            .final_bridge_rectangle_completion_missing_cell_candidates
            .to_string(),
        component_spanning
            .final_bridge_rectangle_completion_corroborated_candidates
            .to_string(),
        component_spanning
            .final_bridge_rectangle_completion_added_records
            .to_string(),
        component_spanning
            .final_bridge_rectangle_completion_added_bases
            .to_string(),
        FINAL_MISSING_GENE_RECTANGLE_COMPLETION_MIN_RAW_SUPPORT.to_string(),
        FINAL_MISSING_GENE_RECTANGLE_COMPLETION_MIN_EDGE_PAIR_SUPPORT.to_string(),
        component_spanning
            .final_missing_gene_rectangle_completion_structural_groups
            .to_string(),
        component_spanning
            .final_missing_gene_rectangle_completion_complete_rectangles
            .to_string(),
        component_spanning
            .final_missing_gene_rectangle_completion_one_source_candidates
            .to_string(),
        component_spanning
            .final_missing_gene_rectangle_completion_corroborated_candidates
            .to_string(),
        component_spanning
            .final_missing_gene_rectangle_completion_added_records
            .to_string(),
        component_spanning
            .final_missing_gene_rectangle_completion_added_bases
            .to_string(),
        FINAL_FOREIGN_SPLIT_RECTANGLE_MIN_RAW_SUPPORT.to_string(),
        FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MIN_RAW_PERCENT.to_string(),
        FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MIN_FRACTIONAL_PERCENT.to_string(),
        FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MIN_EDGE_RAW_PERCENT.to_string(),
        FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_MAX_SOURCE_TARGET_JACCARD_PERMILLE.to_string(),
        FINAL_FOREIGN_SPLIT_RECTANGLE_ALL_MISSING_FINAL_GENE_RECORDS.to_string(),
        FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MIN_FAMILY_SUPPORT_PERCENT.to_string(),
        FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MIN_EDGE_PAIR_SUPPORT.to_string(),
        FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MIN_KMER_JACCARD_PERMILLE.to_string(),
        FINAL_FOREIGN_SPLIT_RECTANGLE_SINGLE_MAX_INCUMBENT_LENGTH_PERCENT.to_string(),
        component_spanning
            .final_foreign_split_rectangle_structural_families
            .to_string(),
        component_spanning
            .final_foreign_split_rectangle_complete_rectangles
            .to_string(),
        component_spanning
            .final_foreign_split_rectangle_retained_source_families
            .to_string(),
        component_spanning
            .final_foreign_split_rectangle_all_missing_families
            .to_string(),
        component_spanning
            .final_foreign_split_rectangle_single_missing_candidates
            .to_string(),
        component_spanning
            .final_foreign_split_rectangle_corroborated_candidates
            .to_string(),
        component_spanning
            .final_foreign_split_rectangle_added_records
            .to_string(),
        component_spanning
            .final_foreign_split_rectangle_added_bases
            .to_string(),
        FINAL_FOREIGN_FAMILY_LEADER_MIN_RAW_SUPPORT.to_string(),
        FINAL_FOREIGN_FAMILY_LEADER_MIN_ADDED_BASES.to_string(),
        FINAL_FOREIGN_FAMILY_LEADER_MAX_INCUMBENT_LENGTH_PERCENT.to_string(),
        FINAL_FOREIGN_FAMILY_LEADER_MAX_BRIDGE_RECORDS.to_string(),
        component_spanning
            .final_foreign_family_leader_structural_candidates
            .to_string(),
        component_spanning
            .final_foreign_family_leader_families
            .to_string(),
        component_spanning
            .final_foreign_family_leader_unique_pareto_leaders
            .to_string(),
        component_spanning
            .final_foreign_family_leader_retained_source_leaders
            .to_string(),
        component_spanning
            .final_foreign_family_leader_corroborated_candidates
            .to_string(),
        component_spanning
            .final_foreign_family_leader_added_records
            .to_string(),
        component_spanning
            .final_foreign_family_leader_added_bases
            .to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_long_candidates
            .to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_long_family_groups
            .to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_long_family_filtered_candidates
            .to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_long_family_records
            .to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_records
            .to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_redundant_filtered_records
            .to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_prefix_bases
            .to_string(),
        component_spanning
            .final_incumbent_dominant_terminal_suffix_bases
            .to_string(),
        args.component_spanning_proper_mate_rank_mode
            .name()
            .to_string(),
        COMPONENT_SPANNING_PROPER_MATE_FRACTIONAL_SCALE.to_string(),
        component_spanning.proper_mate_mapped_pairs.to_string(),
        component_spanning.proper_mate_ambiguous_pairs.to_string(),
        component_spanning.proper_mate_equivalence_classes.to_string(),
        component_spanning
            .proper_mate_equivalence_class_pair_credits
            .to_string(),
        component_spanning
            .proper_mate_max_gene_candidates_per_pair
            .to_string(),
        args.component_spanning_proper_mate_min_span.to_string(),
        args.component_spanning_proper_mate_max_span.to_string(),
        args.component_spanning_proper_mate_min_support.to_string(),
        args.component_spanning_proper_mate_max_paths_per_group
            .to_string(),
        args.component_spanning_proper_mate_max_paths_per_fragment_pattern
            .to_string(),
        component_spanning
            .proper_mate_fragment_pattern_filtered_candidates
            .to_string(),
        py_bool(args.component_spanning_proper_mate_fragment_pattern_subset_compaction)
            .to_string(),
        args.component_spanning_proper_mate_fragment_pattern_subset_max_native_sources
            .to_string(),
        component_spanning
            .proper_mate_fragment_pattern_subset_filtered_candidates
            .to_string(),
        args.component_spanning_proper_mate_max_foreign_sources
            .to_string(),
        args.component_spanning_proper_mate_boundary_min_novel_kmers
            .to_string(),
        args.component_spanning_proper_mate_terminal_signature_anchor_bases
            .to_string(),
        args.component_spanning_proper_mate_max_paths_per_terminal_signature
            .to_string(),
        component_spanning
            .proper_mate_terminal_signature_filtered_candidates
            .to_string(),
        args.component_spanning_proper_mate_terminal_containment_min_support_ratio
            .to_string(),
        component_spanning
            .proper_mate_terminal_containment_filtered_candidates
            .to_string(),
        args.component_spanning_proper_mate_multi_terminal_containment_min_containers
            .to_string(),
        args.component_spanning_proper_mate_multi_terminal_containment_min_raw_support_percent
            .to_string(),
        args.component_spanning_proper_mate_multi_terminal_containment_min_fractional_support_percent
            .to_string(),
        component_spanning
            .proper_mate_multi_terminal_containment_filtered_candidates
            .to_string(),
        args.component_spanning_proper_mate_multi_internal_containment_min_containers
            .to_string(),
        args.component_spanning_proper_mate_multi_internal_containment_min_raw_support_percent
            .to_string(),
        args.component_spanning_proper_mate_multi_internal_containment_min_fractional_support_percent
            .to_string(),
        component_spanning
            .proper_mate_multi_internal_containment_filtered_candidates
            .to_string(),
        args.component_spanning_proper_mate_path_kmer_dominance_min_coverers
            .to_string(),
        args.component_spanning_proper_mate_path_kmer_dominance_min_raw_support_percent
            .to_string(),
        args.component_spanning_proper_mate_path_kmer_dominance_min_fractional_support_percent
            .to_string(),
        component_spanning
            .proper_mate_path_kmer_dominance_filtered_candidates
            .to_string(),
        args.component_spanning_proper_mate_fragment_equivalent_containment_min_coverers
            .to_string(),
        args.component_spanning_proper_mate_fragment_equivalent_containment_min_raw_support_percent
            .to_string(),
        args.component_spanning_proper_mate_fragment_equivalent_containment_min_fractional_support_percent
            .to_string(),
        args.component_spanning_proper_mate_fragment_equivalent_containment_max_coverer_added_bases
            .to_string(),
        args.component_spanning_proper_mate_fragment_equivalent_containment_max_residual_pair_support
            .to_string(),
        component_spanning
            .proper_mate_fragment_equivalent_containment_filtered_candidates
            .to_string(),
        component_spanning
            .proper_mate_fragment_equivalent_containment_residual_protected_candidates
            .to_string(),
        args.component_spanning_final_containment_min_coverers
            .to_string(),
        args.component_spanning_final_containment_max_coverer_added_bases
            .to_string(),
        component_spanning
            .final_containment_filtered_records
            .to_string(),
        args.component_spanning_final_path_kmer_containment_min_coverers
            .to_string(),
        args.component_spanning_final_path_kmer_containment_very_low_confidence_fractional_per_raw_percent
            .to_string(),
        args.component_spanning_final_path_kmer_containment_very_low_confidence_max_family_units
            .to_string(),
        args.component_spanning_final_path_kmer_containment_low_confidence_fractional_per_raw_percent
            .to_string(),
        args.component_spanning_final_path_kmer_containment_low_confidence_max_family_units
            .to_string(),
        args.component_spanning_final_path_kmer_containment_high_confidence_max_length_delta
            .to_string(),
        args.component_spanning_final_path_kmer_containment_backup_terminal_min_separation_bases
            .to_string(),
        component_spanning
            .final_path_kmer_containment_very_low_confidence_families
            .to_string(),
        component_spanning
            .final_path_kmer_containment_low_confidence_families
            .to_string(),
        component_spanning
            .final_path_kmer_containment_backup_records
            .to_string(),
        component_spanning
            .final_path_kmer_containment_terminal_signature_filtered_records
            .to_string(),
        component_spanning
            .final_path_kmer_containment_filtered_records
            .to_string(),
        args.component_spanning_final_fragment_pattern_min_residual_pair_support
            .to_string(),
        args.component_spanning_final_fragment_pattern_selection_mode
            .name()
            .to_string(),
        args.component_spanning_final_fragment_pattern_likelihood_penalty_milli
            .to_string(),
        args.component_spanning_final_fragment_pattern_likelihood_min_single_cover_milli
            .to_string(),
        args.component_spanning_final_fragment_pattern_continuous_cover_reference_penalty_milli
            .to_string(),
        args.component_spanning_final_fragment_pattern_continuous_cover_max_added_bases
            .to_string(),
        args.component_spanning_final_fragment_pattern_continuous_cover_unconditional_max_added_bases
            .to_string(),
        args.component_spanning_final_fragment_pattern_continuous_cover_min_incompatible_support_percent
            .to_string(),
        py_bool(args.component_spanning_final_fragment_pattern_select_materialized_paths)
            .to_string(),
        args.component_spanning_final_fragment_pattern_protection_mode
            .name()
            .to_string(),
        args.component_spanning_final_fragment_pattern_adaptive_source_path_min_families
            .to_string(),
        args.component_spanning_final_fragment_pattern_adaptive_source_path_min_rescue_members
            .to_string(),
        args.component_spanning_final_fragment_pattern_adaptive_source_path_max_protected_foreign_members
            .to_string(),
        args.component_spanning_final_fragment_pattern_adaptive_source_path_max_rescue_length_delta_bases
            .to_string(),
        args.component_spanning_final_fragment_pattern_protected_longest_proper_units
            .to_string(),
        args.component_spanning_final_fragment_pattern_protected_length_slack_bases
            .to_string(),
        args.component_spanning_final_fragment_pattern_protected_length_cluster_separation_bases
            .to_string(),
        args.component_spanning_final_source_path_representative_mode
            .name()
            .to_string(),
        args.component_spanning_final_source_path_min_novel_kmers
            .to_string(),
        args.component_spanning_final_source_path_length_cluster_separation_bases
            .to_string(),
        component_spanning.final_source_path_groups.to_string(),
        component_spanning
            .final_source_path_retained_units
            .to_string(),
        component_spanning
            .final_source_path_filtered_records
            .to_string(),
        component_spanning
            .final_fragment_pattern_index_markers
            .to_string(),
        component_spanning
            .final_fragment_pattern_mapped_pairs
            .to_string(),
        component_spanning
            .final_fragment_pattern_equivalence_classes
            .to_string(),
        component_spanning
            .final_fragment_pattern_adaptive_source_path_genes
            .to_string(),
        component_spanning
            .final_fragment_pattern_adaptive_source_path_nonexpansion_fallback_genes
            .to_string(),
        component_spanning
            .final_fragment_pattern_retained_proper_units
            .to_string(),
        component_spanning
            .final_fragment_pattern_single_cover_rescued_units
            .to_string(),
        component_spanning
            .final_fragment_pattern_single_cover_rescued_records
            .to_string(),
        component_spanning
            .final_fragment_pattern_continuous_cover_reference_records
            .to_string(),
        component_spanning
            .final_fragment_pattern_continuous_cover_rescued_records
            .to_string(),
        component_spanning
            .final_fragment_pattern_continuous_cover_dominated_selected_records
            .to_string(),
        component_spanning
            .final_fragment_pattern_continuous_cover_foreign_source_protected_records
            .to_string(),
        component_spanning
            .final_fragment_pattern_continuous_cover_phased_protected_records
            .to_string(),
        component_spanning
            .final_fragment_pattern_continuous_cover_support_protected_records
            .to_string(),
        component_spanning
            .final_fragment_pattern_materialized_filtered_records
            .to_string(),
        component_spanning
            .final_fragment_pattern_filtered_records
            .to_string(),
        FINAL_EVIDENCE_BUDGET_MIN_GENES.to_string(),
        FINAL_EVIDENCE_BUDGET_MAX_RECORDS_PER_GENE.to_string(),
        FINAL_EVIDENCE_BUDGET_SUPPORT_FACTOR_PERCENT.to_string(),
        FINAL_EVIDENCE_BUDGET_TARGET_RECORDS_PER_GENE_PERCENT.to_string(),
        py_bool(component_spanning.final_evidence_budget_applied).to_string(),
        component_spanning
            .final_evidence_budget_gene_count
            .to_string(),
        component_spanning
            .final_evidence_budget_median_top_support_twice
            .to_string(),
        component_spanning
            .final_evidence_budget_support_threshold
            .to_string(),
        component_spanning
            .final_evidence_budget_target_records
            .to_string(),
        py_bool(component_spanning.final_evidence_budget_utility_cap_applied).to_string(),
        component_spanning
            .final_evidence_budget_utility_primary_units
            .to_string(),
        component_spanning
            .final_evidence_budget_utility_pool_units
            .to_string(),
        component_spanning
            .final_evidence_budget_utility_below_support_retained_units
            .to_string(),
        component_spanning
            .final_evidence_budget_utility_retained_units
            .to_string(),
        component_spanning
            .final_evidence_budget_utility_filtered_records
            .to_string(),
        component_spanning
            .final_evidence_budget_protected_units
            .to_string(),
        component_spanning
            .final_evidence_budget_retained_units
            .to_string(),
        component_spanning
            .final_evidence_budget_filtered_records
            .to_string(),
        args.component_spanning_final_cross_gene_singleton_containment_min_coverers
            .to_string(),
        component_spanning
            .final_cross_gene_singleton_containment_filtered_records
            .to_string(),
        component_spanning.proper_mate_index_markers.to_string(),
        component_spanning
            .proper_mate_supported_candidates
            .to_string(),
        component_spanning.proper_mate_groups.to_string(),
        component_spanning
            .proper_mate_selected_candidates
            .to_string(),
    ];
    debug_assert_eq!(SUMMARY_FIELDS.len(), values.len());
    let mut out = BufWriter::new(File::create(path)?);
    writeln!(out, "{}", SUMMARY_FIELDS.join("\t"))?;
    writeln!(out, "{}", values.join("\t"))?;
    Ok(())
}

fn ensure_parent(path: &Path) -> Result<()> {
    if let Some(parent) = path.parent() {
        create_dir_all(parent)?;
    }
    Ok(())
}

fn mean_u32(values: &[u32]) -> f64 {
    if values.is_empty() {
        0.0
    } else {
        values.iter().map(|&value| value as f64).sum::<f64>() / values.len() as f64
    }
}

fn mean_u64(values: impl Iterator<Item = u64>) -> f64 {
    let values: Vec<u64> = values.collect();
    if values.is_empty() {
        0.0
    } else {
        values.iter().sum::<u64>() as f64 / values.len() as f64
    }
}

fn mean_usize(values: impl Iterator<Item = usize>) -> f64 {
    let values: Vec<usize> = values.collect();
    if values.is_empty() {
        0.0
    } else {
        values.iter().sum::<usize>() as f64 / values.len() as f64
    }
}

fn fmt6(value: f64) -> String {
    if value == 0.0 {
        return "0".to_string();
    }
    let exponent = value.abs().log10().floor() as i32;
    if !(-4..6).contains(&exponent) {
        return format!("{value:.5e}");
    }
    let decimals = (5 - exponent).max(0) as usize;
    let mut out = format!("{value:.decimals$}");
    while out.contains('.') && out.ends_with('0') {
        out.pop();
    }
    if out.ends_with('.') {
        out.pop();
    }
    out
}

fn py_bool(value: bool) -> &'static str {
    if value {
        "True"
    } else {
        "False"
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reverse_kmers_match_reverse_complement() {
        let reverse = unique_kmers(b"AACCGT", 3, true);
        let explicit = unique_kmers(&dna::revcomp(b"AACCGT"), 3, false);
        assert_eq!(reverse, explicit);
    }

    #[test]
    fn parses_mintx_gene_and_isoform() {
        assert_eq!(
            parse_gene_isoform("MinTx_c42_g3_i12"),
            ("MinTx_c42_g3".to_string(), 12)
        );
        assert_eq!(parse_gene_isoform("other"), ("other".to_string(), 0));
    }

    #[test]
    fn exact_overlap_shape_finds_chain() {
        let records = vec![
            test_record("a", b"AAAACCCC"),
            test_record("b", b"CCCCGGGG"),
            test_record("c", b"GGGGTTTT"),
        ];
        let shape = sequence_shape(&[0, 1, 2], &records, 4);
        assert_eq!(shape.overlap_edges, 2);
        assert_eq!(shape.longest_path, 3);
        assert_eq!(shape.max_overlap, 4);
    }

    #[test]
    fn exact_overlap_paths_orient_and_merge_records() {
        let records = vec![
            test_record("a", b"AAAACCCC"),
            test_record("b", b"CCCCGGGG"),
            test_record("c", b"AAAACCCC"),
        ];
        let group = Group {
            gene: "g".to_string(),
            records: vec![0, 1],
            support: vec![0, 7, 7, 0],
        };
        let paths = select_exact_overlap_paths(&group, &records, 4, 2, 0, &HashSet::new());
        assert_eq!(paths.len(), 1);
        assert_eq!(
            canonical_sequence(&paths[0].seq),
            canonical_sequence(b"AAAACCCCGGGG")
        );
        assert_eq!(paths[0].nodes.len(), 2);
        assert_eq!(paths[0].overlaps, vec![4]);
        assert_eq!(paths[0].min_pair_support, 7);
    }

    #[test]
    fn exact_overlap_paths_skip_existing_sequence() {
        let records = vec![test_record("a", b"AAAACCCC"), test_record("b", b"CCCCGGGG")];
        let group = Group {
            gene: "g".to_string(),
            records: vec![0, 1],
            support: vec![0, 1, 1, 0],
        };
        let existing = HashSet::from([canonical_sequence(b"AAAACCCCGGGG")]);
        let paths = select_exact_overlap_paths(&group, &records, 4, 2, 0, &existing);
        assert!(paths.is_empty());
    }

    #[test]
    fn read_thread_keys_preserve_order_and_connector_sequence() {
        let records = vec![test_record("a", b"AAAACGTC"), test_record("b", b"TGCAAAAA")];
        let group = Group {
            gene: "g".to_string(),
            records: vec![0, 1],
            support: vec![0; 4],
        };
        let index = build_endpoint_index(&records, std::slice::from_ref(&group), 4).unwrap();
        let mut keys = Vec::new();
        collect_read_thread_keys(
            b"CGTCGGTGCA",
            false,
            &index,
            10,
            &mut keys,
            &mut Vec::new(),
            &mut Vec::new(),
            0,
            &mut Vec::new(),
        );
        assert!(keys.iter().any(|key| {
            key.group == 0
                && key.left_state == 0
                && key.right_state == 2
                && key.overlap == 0
                && key.insertion == b"GG"
        }));
    }

    #[test]
    fn read_thread_path_materializes_supported_connector() {
        let records = vec![test_record("a", b"AAAACGTC"), test_record("b", b"TGCAAAAA")];
        let group = Group {
            gene: "g".to_string(),
            records: vec![0, 1],
            support: vec![0; 4],
        };
        let bridges = vec![ReadThreadBridge {
            left_state: 0,
            right_state: 2,
            overlap: 0,
            insertion: b"GG".to_vec(),
            support: 3,
        }];
        let paths = select_read_thread_paths(&group, &records, 4, 2, 0, &HashSet::new(), &bridges);
        assert_eq!(paths.len(), 1);
        assert_eq!(paths[0].seq, b"AAAACGTCGGTGCAAAAA");
        assert_eq!(paths[0].thread_edges, 1);
        assert_eq!(paths[0].min_thread_support, 3);
        assert_eq!(paths[0].connector_bases, 2);
    }

    #[test]
    fn terminal_consensus_extends_path_until_support_stops() {
        let records = vec![test_record("a", b"AAAACGTC"), test_record("b", b"TGCAAAAA")];
        let group = Group {
            gene: "g".to_string(),
            records: vec![0, 1],
            support: vec![0; 4],
        };
        let bridges = vec![ReadThreadBridge {
            left_state: 0,
            right_state: 2,
            overlap: 0,
            insertion: b"GG".to_vec(),
            support: 3,
        }];
        let mut path =
            select_read_thread_paths(&group, &records, 4, 2, 1, &HashSet::new(), &bridges)
                .remove(0);
        let mut counts = HashMap::new();
        for (prefix, state, distance, base, support) in [
            (true, 0, 1, b'C', 5),
            (true, 0, 2, b'A', 3),
            (false, 2, 1, b'G', 4),
        ] {
            counts.insert(
                TerminalBaseKey {
                    group: 0,
                    state,
                    prefix,
                    distance,
                    base,
                },
                support,
            );
        }
        let extension = extend_materialized_path_terminals(&mut path, 0, &counts, true, 4, 2);
        assert_eq!(extension.prefix, b"AC");
        assert_eq!(extension.suffix, b"G");
        assert_eq!(extension.prefix_min_support, 3);
        assert_eq!(extension.suffix_min_support, 4);
        assert_eq!(path.seq, b"ACAAAACGTCGGTGCAAAAAG");
    }

    #[test]
    fn residual_selector_keeps_phase_distinct_paths() {
        let records = vec![
            test_path_record("g_i1", "g", b"AAAACCCCGGGGTTTT"),
            test_path_record("g_i2", "g", b"AAAACCCCAAAATTTT"),
            test_path_record("g_i3", "g", b"AAAACCCCCCCCTTTT"),
            test_path_record("g_i4", "g", b"AAAACCCC"),
        ];
        let selected = residual_select_materialized_paths(&records, 3, 3);
        assert_eq!(selected.len(), 3);
        assert!(selected.contains(&0));
        assert!(selected.contains(&1));
        assert!(selected.contains(&2));
        assert!(!selected.contains(&3));
    }

    #[test]
    fn stitch_output_stats_report_final_fasta_lengths() {
        let records = vec![
            test_record("a", b"AAAAAAAA"),
            test_record("b", b"CCCC"),
            test_record("c", b"GG"),
        ];
        let stats = stitch_output_stats(records.iter());
        assert_eq!(stats.records, 3);
        assert_eq!(stats.bases, 14);
        assert_eq!(stats.n50, 8);
        assert_eq!(stats.max_len, 8);
    }

    #[test]
    fn continuous_full_anchor_only_expands_for_long_reads() {
        assert_eq!(continuous_full_read_thread_anchor(75), 25);
        assert_eq!(continuous_full_read_thread_anchor(100), 25);
        assert_eq!(continuous_full_read_thread_anchor(139), 25);
        assert_eq!(continuous_full_read_thread_anchor(140), 50);
        assert_eq!(continuous_full_read_thread_anchor(150), 50);
    }

    #[test]
    fn parses_mintx_component() {
        assert_eq!(parse_component("MinTx_c42_g3_i12"), "MinTx_c42");
        assert_eq!(parse_component("other"), "other");
    }

    #[test]
    fn read_kmer_counts_merge_reverse_oriented_mates() {
        let mut counts = HashMap::new();
        count_canonical_kmers(b"AAAC", 3, &mut counts);
        count_canonical_kmers(b"GTTT", 3, &mut counts);
        assert_eq!(counts.values().sum::<u32>(), 4);
        assert_eq!(counts.len(), 2);
        assert!(counts.values().all(|&count| count == 2));

        let mut directed = HashMap::new();
        count_forward_kmers(b"AAAC", 3, &mut directed);
        count_reverse_kmers(b"GTTT", 3, &mut directed);
        assert_eq!(directed.values().sum::<u32>(), 4);
        assert_eq!(directed.len(), 2);
        assert!(directed.values().all(|&count| count == 2));

        let mut collapsed = HashMap::new();
        collapse_oriented_kmer_counts(&directed, 3, &mut collapsed);
        assert_eq!(collapsed, counts);
    }

    #[test]
    fn component_spanning_paths_index_long_prefix_overlaps() {
        let records = vec![
            VirtualSpanningRecord {
                name: "source".to_string(),
                component: "MinTx_c0".to_string(),
                seq: b"AAAACCCC".to_vec(),
            },
            VirtualSpanningRecord {
                name: "bridge1".to_string(),
                component: "MinTx_c0".to_string(),
                seq: b"AAAACCCCGGGG".to_vec(),
            },
            VirtualSpanningRecord {
                name: "bridge2".to_string(),
                component: "MinTx_c0".to_string(),
                seq: b"CCCCGGGGTTTT".to_vec(),
            },
        ];
        let (paths, completed, productive_starts, rebalanced) =
            collect_component_spanning_paths(&records, 4, 100);
        assert!(completed > 0);
        assert!(productive_starts > 0);
        assert!(!rebalanced);
        assert!(paths.iter().any(|path| path.seq == b"AAAACCCCGGGGTTTT"));
    }

    #[test]
    fn component_spanning_start_quotas_prevent_early_path_monopoly() {
        let oriented = [
            ("a0", b"AAAA".as_slice()),
            ("a1", b"AAAC"),
            ("a2", b"AAAG"),
            ("late0", b"CCCC"),
            ("late1", b"CCCT"),
        ]
        .into_iter()
        .enumerate()
        .map(|(record, (name, seq))| SpanningOrientedRecord {
            record,
            reverse: false,
            name: name.to_string(),
            component: "MinTx_c0".to_string(),
            seq: seq.to_vec(),
        })
        .collect::<Vec<_>>();
        let adjacency = vec![vec![(1, 3), (2, 3)], vec![], vec![], vec![(4, 3)], vec![]];
        let quotas = vec![1, 0, 0, 1, 0];
        let (paths, completed) = collect_component_spanning_paths_from_starts(
            &oriented,
            &adjacency,
            oriented.len(),
            0,
            Some(&quotas),
        );
        assert_eq!(completed, 2);
        assert!(paths.contains_key(&canonical_sequence(b"CCCCT")));
    }

    #[test]
    fn sparse_candidate_index_finds_exact_mappings_and_proper_order() {
        let candidates = vec![
            ComponentSpanningPath {
                component: "MinTx_c0".to_string(),
                seq: b"AAACCCGGGTTTACGATCGATGCTAGCTA".to_vec(),
                members: Vec::new(),
            },
            ComponentSpanningPath {
                component: "MinTx_c1".to_string(),
                seq: b"TTTGGGCCCAAATTCGATACCGGTTAACC".to_vec(),
                members: Vec::new(),
            },
        ];
        let (index, markers) = candidate_sequence_index(&candidates, 3, 4);
        assert!(markers < candidates.iter().map(|record| record.seq.len()).sum());
        let mut mappings = Vec::new();
        exact_candidate_mappings(b"CCCGGG", &candidates, 3, &index, &mut mappings);
        assert_eq!(mappings, vec![(0, 3)]);

        let mut proper = Vec::new();
        collect_proper_mate_candidates(&[(0, 3), (1, 4)], &[(0, 13), (1, 24)], 9, 12, &mut proper);
        assert_eq!(proper, vec![0]);

        let mut support = vec![ProperMateSupport::default(); 3];
        let mut multiplicity = ProperMateMultiplicityStats::default();
        let mut equivalence_classes = HashMap::new();
        let mut pair_candidates = vec![0, 1, 2];
        credit_proper_mate_pair(
            &mut support,
            &mut pair_candidates,
            &[Some(0), Some(0), Some(1)],
            &mut equivalence_classes,
            true,
            &mut multiplicity,
        );
        assert_eq!(support[0].raw, 1);
        assert_eq!(support[0].unique, 0);
        assert_eq!(
            support[0].fractional,
            COMPONENT_SPANNING_PROPER_MATE_FRACTIONAL_SCALE / 2
        );
        assert_eq!(support[1], support[0]);
        assert_eq!(support[2].raw, 1);
        assert_eq!(support[2].unique, 1);
        assert_eq!(
            support[2].fractional,
            COMPONENT_SPANNING_PROPER_MATE_FRACTIONAL_SCALE
        );
        assert_eq!(multiplicity.mapped_pairs, 1);
        assert_eq!(multiplicity.ambiguous_pairs, 1);
        assert_eq!(multiplicity.max_gene_candidates_per_pair, 2);
        assert_eq!(equivalence_classes.get(&vec![0, 1]), Some(&1));
        assert_eq!(equivalence_classes.get(&vec![2]), Some(&1));
        let mut disabled_classes = HashMap::new();
        let mut disabled_support = vec![ProperMateSupport::default(); 3];
        let mut disabled_candidates = vec![0, 1, 2];
        credit_proper_mate_pair(
            &mut disabled_support,
            &mut disabled_candidates,
            &[Some(0), Some(0), Some(1)],
            &mut disabled_classes,
            false,
            &mut ProperMateMultiplicityStats::default(),
        );
        assert!(disabled_classes.is_empty());
        assert_eq!(
            proper_mate_rank_order(ProperMateRankMode::Fractional, support[0], support[2]),
            Ordering::Greater
        );
        let mixed_gene_candidate = ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: b"AAACCC".to_vec(),
            members: vec![
                "MinTx_c0_g1_i1+".to_string(),
                "MinTx_c0_bridge1+".to_string(),
                "MinTx_c0_g2_i1-".to_string(),
            ],
        };
        let source_genes = HashMap::from([
            ("MinTx_c0_g1_i1", "MinTx_c0_g1"),
            ("MinTx_c0_g2_i1", "MinTx_c0_g2"),
        ]);
        assert_eq!(
            component_spanning_foreign_source_count(
                &mixed_gene_candidate,
                "MinTx_c0_g1",
                &source_genes
            ),
            1
        );

        assert!(!proper_mate_boundary_has_novelty(
            2,
            2,
            1,
            &[1_u64, 2],
            Some(&[1_u64, 2, 3]),
        ));
        assert!(proper_mate_boundary_has_novelty(
            2,
            2,
            1,
            &[2_u64, 4],
            Some(&[1_u64, 2, 3]),
        ));
        assert!(proper_mate_boundary_has_novelty(
            1,
            2,
            1,
            &[1_u64],
            Some(&[1_u64, 2, 3]),
        ));

        let mut merged = vec![1_u64, 3, 5];
        merge_sorted_unique(&mut merged, &[2_u64, 3, 4]);
        assert_eq!(merged, vec![1_u64, 2, 3, 4, 5]);

        let mut signature_records = [
            ("MinTx_c0_g1_i1", b"AAACCGGG".as_slice(), 7_u64),
            ("MinTx_c0_g1_i2", b"AAACCCGGG", 9),
            ("MinTx_c0_g1_i3", b"AAACCCCGGG", 8),
            ("MinTx_c0_g1_i4", b"AAACCCCCGGG", 100),
        ]
        .into_iter()
        .map(|(name, sequence, support)| {
            let mut record = test_group_record(name, sequence);
            record.header = format!(
                "{name} component_spanning_proper_mate_selected=1 \
                 proper_mate_support={support}"
            );
            record
        })
        .collect::<Vec<_>>();
        signature_records.push(test_group_record("MinTx_c0_g2_i1", b"TTTAAACC"));
        let mut stats = ComponentSpanningStats {
            proper_mate_selected_candidates: 4,
            ..ComponentSpanningStats::default()
        };
        let compacted =
            compact_proper_mate_terminal_signatures(signature_records, 3, 3, &mut stats);
        assert_eq!(compacted.len(), 4);
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i2"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i3"));
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i4"));
        assert_eq!(stats.proper_mate_terminal_signature_filtered_candidates, 1);
        assert_eq!(stats.proper_mate_selected_candidates, 3);
    }

    #[test]
    fn proper_mate_terminal_containment_requires_threefold_same_gene_support() {
        let proper = |name: &str, sequence: &[u8], support: u64| {
            let mut record = test_group_record(name, sequence);
            record.gene = name
                .rsplit_once("_i")
                .expect("test record has an isoform suffix")
                .0
                .to_string();
            record.header = format!(
                "{name} component_spanning_proper_mate_selected=1 \
                 proper_mate_support={support}"
            );
            record
        };
        let mut non_proper_container = test_group_record("MinTx_c0_g4_i2", b"TTTAAACCC");
        non_proper_container.gene = "MinTx_c0_g4".to_string();
        let records = vec![
            proper("MinTx_c0_g1_i1", b"AAACCC", 5),
            proper("MinTx_c0_g1_i2", b"AAACCCGGG", 15),
            proper("MinTx_c0_g2_i1", b"CCCGGG", 5),
            proper("MinTx_c0_g2_i2", b"AAACCCGGG", 14),
            proper("MinTx_c0_g3_i1", b"AAACCC", 5),
            proper("MinTx_c0_g3_i2", b"GGGTTTAAA", 15),
            proper("MinTx_c0_g4_i1", b"TTTAAA", 5),
            non_proper_container,
        ];
        let mut stats = ComponentSpanningStats {
            proper_mate_selected_candidates: 7,
            ..ComponentSpanningStats::default()
        };
        let compacted =
            compact_support_dominated_proper_mate_terminal_containments(records, 3, &mut stats);
        assert_eq!(compacted.len(), 6);
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g2_i1"));
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g3_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g4_i1"));
        assert_eq!(
            stats.proper_mate_terminal_containment_filtered_candidates,
            2
        );
        assert_eq!(stats.proper_mate_selected_candidates, 5);
    }

    #[test]
    fn fractional_terminal_containment_requires_two_dominant_containers() {
        let proper = |name: &str, sequence: &[u8], raw: u64, fractional: u64| {
            let mut record = test_group_record(name, sequence);
            record.gene = name
                .rsplit_once("_i")
                .expect("test record has an isoform suffix")
                .0
                .to_string();
            record.header = format!(
                "{name} component_spanning_proper_mate_selected=1 proper_mate_support={raw} \
                 proper_mate_fractional_support={fractional}"
            );
            record
        };
        let mut same_candidate_left = proper("MinTx_c0_g3_i2", b"AAACCCTTT", 15, 125);
        same_candidate_left
            .header
            .push_str(" original_candidate=MinTx_c0_candidate1");
        let mut same_candidate_right = proper("MinTx_c0_g3_i3", b"TTTAAACCC", 16, 130);
        same_candidate_right
            .header
            .push_str(" original_candidate=MinTx_c0_candidate1");
        let records = vec![
            proper("MinTx_c0_g1_i1", b"AAACCC", 10, 100),
            proper("MinTx_c0_g1_i2", b"AAACCCGGG", 15, 125),
            proper("MinTx_c0_g1_i3", b"TTTAAACCC", 16, 130),
            proper("MinTx_c0_g2_i1", b"GGGTTT", 10, 100),
            proper("MinTx_c0_g2_i2", b"GGGTTTAAA", 15, 125),
            proper("MinTx_c0_g2_i3", b"CCCGGGTTT", 14, 130),
            proper("MinTx_c0_g3_i1", b"AAACCC", 10, 100),
            same_candidate_left,
            same_candidate_right,
        ];
        let mut stats = ComponentSpanningStats {
            proper_mate_selected_candidates: 9,
            ..ComponentSpanningStats::default()
        };
        let compacted = compact_fractionally_dominated_proper_mate_terminal_containments(
            records, 2, 150, 125, &mut stats,
        );
        assert_eq!(compacted.len(), 8);
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g2_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g3_i1"));
        assert_eq!(
            stats.proper_mate_multi_terminal_containment_filtered_candidates,
            1
        );
        assert_eq!(stats.proper_mate_selected_candidates, 8);
    }

    #[test]
    fn fractional_internal_containment_requires_three_distinct_dominant_containers() {
        let proper = |name: &str, sequence: &[u8], raw: u64, fractional: u64, original: &str| {
            let mut record = test_group_record(name, sequence);
            record.gene = name
                .rsplit_once("_i")
                .expect("test record has an isoform suffix")
                .0
                .to_string();
            record.header = format!(
                "{name} component_spanning_proper_mate_selected=1 proper_mate_support={raw} \
                 proper_mate_fractional_support={fractional} original_candidate={original}"
            );
            record
        };
        let records = vec![
            proper("MinTx_c0_g1_i1", b"AAACCC", 4, 100, "query1"),
            proper("MinTx_c0_g1_i2", b"GGGAAACCCT", 5, 125, "container1"),
            proper("MinTx_c0_g1_i3", b"TAAACCCGGG", 6, 130, "container2"),
            proper("MinTx_c0_g1_i4", b"CCAAACCCAA", 7, 140, "container3"),
            proper("MinTx_c0_g2_i1", b"AAACCC", 10, 100, "query2"),
            proper("MinTx_c0_g2_i2", b"AAACCCTTT", 13, 125, "terminal1"),
            proper("MinTx_c0_g2_i3", b"GGGAAACCC", 13, 125, "terminal2"),
            proper("MinTx_c0_g2_i4", b"AAACCCGGG", 13, 125, "terminal3"),
            proper("MinTx_c0_g3_i1", b"AAACCC", 10, 100, "query3"),
            proper("MinTx_c0_g3_i2", b"GGGAAACCCT", 13, 125, "same"),
            proper("MinTx_c0_g3_i3", b"TAAACCCGGG", 14, 130, "same"),
            proper("MinTx_c0_g3_i4", b"CCAAACCCAA", 15, 140, "other"),
        ];
        let mut stats = ComponentSpanningStats {
            proper_mate_selected_candidates: records.len(),
            ..ComponentSpanningStats::default()
        };
        let compacted = compact_fractionally_dominated_proper_mate_internal_containments(
            records, 3, 125, 125, &mut stats,
        );
        assert_eq!(compacted.len(), 11);
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g2_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g3_i1"));
        assert_eq!(
            stats.proper_mate_multi_internal_containment_filtered_candidates,
            1
        );
        assert_eq!(stats.proper_mate_selected_candidates, 11);
        let reverse_query = dna::revcomp(b"AAACCC");
        assert!(internally_contains(
            b"AAAGGGTTTCCC",
            b"AAACCC",
            &reverse_query
        ));
    }

    #[test]
    fn pre_materialization_compaction_groups_identical_fragment_patterns() {
        let candidate = |sequence: &[u8]| ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: sequence.to_vec(),
            members: Vec::new(),
        };
        let candidates = vec![
            candidate(b"AAACCC"),
            candidate(b"AAACCCGGG"),
            candidate(b"TTTGGG"),
            candidate(b"AAATTT"),
        ];
        let support = ProperMateSupport {
            raw: 5,
            unique: 0,
            fractional: 2_500_000,
        };
        let available = vec![
            (0, support, 0),
            (1, support, 0),
            (2, support, 0),
            (3, support, 0),
        ];
        let classes = vec![
            ProperMateEquivalenceClass {
                candidates: vec![0, 1, 3],
                count: 3,
            },
            ProperMateEquivalenceClass {
                candidates: vec![0, 1, 3],
                count: 2,
            },
            ProperMateEquivalenceClass {
                candidates: vec![2],
                count: 5,
            },
        ];
        let patterns = proper_mate_fragment_patterns(0..candidates.len(), &classes);
        let compacted = compact_ranked_proper_mate_fragment_patterns(
            available,
            &candidates,
            &patterns,
            ProperMateRankMode::Fractional,
            1,
        );
        let retained = compacted
            .iter()
            .map(|candidate| candidate.0)
            .collect::<HashSet<_>>();
        assert_eq!(retained, HashSet::from([1, 2, 3]));
    }

    #[test]
    fn pre_materialization_subset_compaction_requires_sequence_and_class_dominance() {
        let candidate = |sequence: &[u8]| ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: sequence.to_vec(),
            members: Vec::new(),
        };
        let candidates = vec![
            candidate(b"AAACCC"),
            candidate(b"TTAAACCCTT"),
            candidate(b"GGAAACCCGG"),
            candidate(b"AACCC"),
        ];
        let ranked = |candidate, raw| {
            (
                candidate,
                ProperMateSupport {
                    raw,
                    unique: 0,
                    fractional: raw as u64 * COMPONENT_SPANNING_PROPER_MATE_FRACTIONAL_SCALE,
                },
                0,
            )
        };
        let classes = vec![
            ProperMateEquivalenceClass {
                candidates: vec![0, 1],
                count: 5,
            },
            ProperMateEquivalenceClass {
                candidates: vec![1],
                count: 5,
            },
            ProperMateEquivalenceClass {
                candidates: vec![2],
                count: 9,
            },
        ];
        let patterns = proper_mate_fragment_patterns(0..candidates.len(), &classes);
        let native_sources = HashMap::from([(0, 0), (1, 0), (2, 0), (3, 0)]);
        let compacted = compact_ranked_proper_mate_fragment_pattern_subsets(
            vec![ranked(0, 5), ranked(1, 10), ranked(2, 9), ranked(3, 8)],
            &candidates,
            &patterns,
            &native_sources,
            &HashSet::new(),
            0,
            ProperMateRankMode::Raw,
        );
        let retained = compacted
            .iter()
            .map(|candidate| candidate.0)
            .collect::<HashSet<_>>();
        assert_eq!(retained, HashSet::from([1, 2, 3]));

        let mut complex = candidates.clone();
        complex[0].members = vec!["query".to_string()];
        complex[1].members = vec!["left".to_string(), "right".to_string()];
        let guarded_native_sources = HashMap::from([(0, 1), (1, 2), (2, 0), (3, 0)]);
        let guarded = compact_ranked_proper_mate_fragment_pattern_subsets(
            vec![ranked(0, 5), ranked(1, 10), ranked(2, 9), ranked(3, 8)],
            &complex,
            &patterns,
            &guarded_native_sources,
            &HashSet::new(),
            0,
            ProperMateRankMode::Raw,
        );
        assert_eq!(guarded.len(), 4);

        let protected = compact_ranked_proper_mate_fragment_pattern_subsets(
            vec![ranked(0, 5), ranked(1, 10)],
            &candidates,
            &patterns,
            &native_sources,
            &HashSet::from([0]),
            0,
            ProperMateRankMode::Raw,
        );
        assert_eq!(protected.len(), 2);

        let foreign = compact_ranked_proper_mate_fragment_pattern_subsets(
            vec![(0, ranked(0, 5).1, 1), ranked(1, 10)],
            &candidates,
            &patterns,
            &native_sources,
            &HashSet::new(),
            0,
            ProperMateRankMode::Raw,
        );
        assert_eq!(foreign.len(), 2);
    }

    #[test]
    fn path_kmer_dominance_requires_four_retained_supported_candidates() {
        let proper = |gene: usize,
                      isoform: usize,
                      sequence: &[u8],
                      raw: u64,
                      fractional: u64,
                      original: &str| {
            let name = format!("MinTx_c0_g{gene}_i{isoform}");
            let mut record = test_group_record(&name, sequence);
            record.gene = format!("MinTx_c0_g{gene}");
            record.header = format!(
                "{name} component_spanning_proper_mate_selected=1 proper_mate_support={raw} \
                 proper_mate_fractional_support={fractional} original_candidate={original}"
            );
            record
        };
        let coverer_sequences: [&[u8]; 4] =
            [b"TAAACCCT", b"GGAAACCCGG", b"AAACCCAAA", b"TTTAAACCCTTT"];
        let mut records = Vec::new();
        for gene in 1..=3 {
            records.push(proper(gene, 1, b"AAACCC", 100, 100, "query"));
            for (offset, sequence) in coverer_sequences.iter().enumerate() {
                let raw = if gene == 3 && offset == 3 { 115 } else { 116 };
                records.push(proper(
                    gene,
                    offset + 2,
                    sequence,
                    raw,
                    100,
                    &format!("coverer{}", offset + 1),
                ));
            }
        }
        records.remove(9);
        let mut stats = ComponentSpanningStats {
            proper_mate_selected_candidates: records.len(),
            ..ComponentSpanningStats::default()
        };
        let compacted =
            compact_proper_mate_path_kmer_dominance(records, 4, 116, 100, 3, &mut stats);
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g2_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g3_i1"));
        assert_eq!(stats.proper_mate_path_kmer_dominance_filtered_candidates, 1);
        assert_eq!(stats.proper_mate_selected_candidates, compacted.len());
    }

    #[test]
    fn fragment_equivalent_containment_preserves_residual_and_long_flank_paths() {
        let proper =
            |gene: usize, isoform: usize, candidate: usize, sequence: &[u8], support: u64| {
                let name = format!("MinTx_c0_g{gene}_i{isoform}");
                let mut record = test_group_record(&name, sequence);
                record.gene = format!("MinTx_c0_g{gene}");
                record.header = format!(
                    "{name} component_spanning_proper_mate_selected=1 \
                 proper_mate_support={support} proper_mate_fractional_support={support} \
                 proper_mate_candidate_index={candidate} original_candidate=candidate{candidate}"
                );
                record
            };
        let mut records = Vec::new();
        for gene in 1..=3 {
            let first_candidate = (gene - 1) * 5;
            records.push(proper(gene, 1, first_candidate, b"AAACCC", 100));
            for (offset, sequence) in [
                b"TAAACCCT".as_slice(),
                b"GGAAACCCGG",
                b"AAACCCAAA",
                if gene == 3 {
                    b"TTTTTTTAAACCCTTTTTTT"
                } else {
                    b"TTTAAACCCTTT"
                },
            ]
            .into_iter()
            .enumerate()
            {
                records.push(proper(
                    gene,
                    offset + 2,
                    first_candidate + offset + 1,
                    sequence,
                    110,
                ));
            }
        }
        let equivalence_classes = vec![
            ProperMateEquivalenceClass {
                candidates: vec![0, 1, 2, 3, 4],
                count: 3,
            },
            ProperMateEquivalenceClass {
                candidates: vec![5],
                count: 1,
            },
        ];
        let mut stats = ComponentSpanningStats {
            proper_mate_selected_candidates: records.len(),
            ..ComponentSpanningStats::default()
        };
        let compacted = compact_fragment_equivalent_proper_mate_containments(
            records,
            &equivalence_classes,
            4,
            100,
            100,
            6,
            0,
            &mut stats,
        );
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g2_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g3_i1"));
        assert_eq!(
            stats.proper_mate_fragment_equivalent_containment_filtered_candidates,
            1
        );
        assert_eq!(
            stats.proper_mate_fragment_equivalent_containment_residual_protected_candidates,
            1
        );
        assert_eq!(stats.proper_mate_selected_candidates, compacted.len());
    }

    #[test]
    fn final_containment_compacts_cross_class_units_and_preserves_long_flanks() {
        let record = |name: &str, gene: usize, sequence: &[u8], header: &str| {
            let mut record = test_group_record(name, sequence);
            record.gene = format!("MinTx_c0_g{gene}");
            record.header = format!("{name} {header}");
            record
        };
        let mut records = vec![
            record(
                "MinTx_c0_g1_i1",
                1,
                b"AAACCC",
                "component_spanning_proper_mate_selected=1 \
                 proper_mate_support=10 original_candidate=query",
            ),
            record(
                "MinTx_c0_g1_i2",
                1,
                b"ACGTAC",
                "component_spanning_proper_mate_selected=1 \
                 proper_mate_support=10 original_candidate=query",
            ),
        ];
        for (isoform, sequence) in [
            b"AAACCCTACGTAC".as_slice(),
            b"TAAACCCACGTACA",
            b"GGAAACCCACGTACGG",
            b"CCAAACCCACGTACCC",
        ]
        .into_iter()
        .enumerate()
        {
            records.push(record(
                &format!("MinTx_c0_g1_i{}", isoform + 3),
                1,
                sequence,
                if isoform % 2 == 0 {
                    "read_thread_path=1"
                } else {
                    "exact_overlap_path=1"
                },
            ));
        }
        records.push(record("MinTx_c0_g2_i1", 2, b"AAACCC", "read_thread_path=1"));
        for (isoform, sequence) in [
            b"TAAACCCT".as_slice(),
            b"GGAAACCCGG",
            b"AAACCCAAA",
            b"TTTTTTTTTTTTTTTTTTTTTTTTTTTAAACCC",
        ]
        .into_iter()
        .enumerate()
        {
            records.push(record(
                &format!("MinTx_c0_g2_i{}", isoform + 2),
                2,
                sequence,
                "component_source=1",
            ));
        }
        let original_len = records.len();
        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_bounded_final_containments(records, 4, 20, &mut stats);
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i1"));
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i2"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g2_i1"));
        assert_eq!(stats.final_containment_filtered_records, 2);
        assert_eq!(compacted.len(), original_len - 2);
    }

    #[test]
    fn final_path_kmer_containment_requires_independent_same_gene_coverers() {
        let record = |name: &str, gene: usize, sequence: &[u8]| {
            let mut record = test_group_record(name, sequence);
            record.gene = format!("MinTx_c0_g{gene}");
            record.header = name.to_string();
            record
        };
        let records = vec![
            record("MinTx_c0_g1_i1", 1, b"AAACCC"),
            record("MinTx_c0_g1_i2", 1, b"GGGAAACCCGGG"),
            record("MinTx_c0_g1_i3", 1, b"TTTAAACCCTTT"),
            record("MinTx_c0_g2_i1", 2, b"AAACCC"),
        ];
        let mut strict_stats = ComponentSpanningStats::default();
        let strict = compact_final_path_kmer_containments(
            records.clone(),
            3,
            0,
            1,
            0,
            1,
            0,
            0,
            3,
            &mut strict_stats,
        );
        assert_eq!(strict.len(), records.len());
        assert_eq!(strict_stats.final_path_kmer_containment_filtered_records, 0);

        let mut stats = ComponentSpanningStats::default();
        let compacted =
            compact_final_path_kmer_containments(records, 2, 0, 1, 0, 1, 0, 0, 3, &mut stats);
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g2_i1"));
        assert_eq!(stats.final_path_kmer_containment_filtered_records, 1);
    }

    #[test]
    fn final_path_kmer_containment_keeps_proper_variants_atomic() {
        let mut first = test_group_record("MinTx_c0_g1_i1", b"AAACCC");
        first.header = format!(
            "{} component_spanning_proper_mate_selected=1 original_candidate=query",
            first.name
        );
        let mut second = test_group_record("MinTx_c0_g1_i2", b"ACGTAC");
        second.header = format!(
            "{} component_spanning_proper_mate_selected=1 original_candidate=query",
            second.name
        );
        let records = vec![
            first,
            second,
            test_group_record("MinTx_c0_g1_i3", b"GGGAAACCCACGTACGGG"),
            test_group_record("MinTx_c0_g1_i4", b"TTTAAACCCACGTACTTT"),
        ];
        let mut stats = ComponentSpanningStats::default();
        let compacted =
            compact_final_path_kmer_containments(records, 2, 0, 1, 0, 1, 0, 0, 3, &mut stats);
        assert!(!compacted
            .iter()
            .any(|record| { record.name == "MinTx_c0_g1_i1" || record.name == "MinTx_c0_g1_i2" }));
        assert_eq!(stats.final_path_kmer_containment_filtered_records, 2);
    }

    #[test]
    fn final_path_kmer_containment_backs_up_low_confidence_families() {
        let record = |name: &str, sequence: &[u8]| {
            let mut record = test_group_record(name, sequence);
            record.gene = "MinTx_c0_g1".to_string();
            record
        };
        let mut root = record("MinTx_c0_g1_i1", b"GGGAAACCCTTT");
        root.header = format!(
            "{} component_spanning_proper_mate_selected=1 proper_mate_support=100 \
             proper_mate_fractional_support=9000000 original_candidate=root",
            root.name
        );
        let records = vec![
            root,
            record("MinTx_c0_g1_i2", b"GGAAACCCTT"),
            record("MinTx_c0_g1_i3", b"GAAACCCT"),
            record("MinTx_c0_g1_i4", b"AAACCC"),
        ];
        let mut stats = ComponentSpanningStats::default();
        let compacted =
            compact_final_path_kmer_containments(records, 1, 1, 6, 10, 3, 110, 0, 3, &mut stats);
        assert_eq!(compacted.len(), 3);
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i4"));
        assert_eq!(stats.final_path_kmer_containment_low_confidence_families, 1);
        assert_eq!(
            stats.final_path_kmer_containment_very_low_confidence_families,
            0
        );
        assert_eq!(stats.final_path_kmer_containment_backup_records, 2);
        assert_eq!(stats.final_path_kmer_containment_filtered_records, 1);
    }

    #[test]
    fn final_path_kmer_containment_backs_up_near_high_confidence_paths() {
        let record = |name: &str, sequence: &[u8]| {
            let mut record = test_group_record(name, sequence);
            record.gene = "MinTx_c0_g1".to_string();
            record
        };
        let mut root = record("MinTx_c0_g1_i1", b"GGGAAACCCTTT");
        root.header = format!(
            "{} component_spanning_proper_mate_selected=1 proper_mate_support=100 \
             proper_mate_fractional_support=20000000 original_candidate=root",
            root.name
        );
        let records = vec![
            root,
            record("MinTx_c0_g1_i2", b"GGAAACCCTT"),
            record("MinTx_c0_g1_i3", b"AAACCC"),
        ];
        let mut stats = ComponentSpanningStats::default();
        let compacted =
            compact_final_path_kmer_containments(records, 1, 1, 6, 10, 5, 2, 0, 3, &mut stats);
        assert_eq!(compacted.len(), 2);
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i2"));
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i3"));
        assert_eq!(stats.final_path_kmer_containment_low_confidence_families, 0);
        assert_eq!(
            stats.final_path_kmer_containment_very_low_confidence_families,
            0
        );
        assert_eq!(stats.final_path_kmer_containment_backup_records, 1);
        assert_eq!(stats.final_path_kmer_containment_filtered_records, 1);
    }

    #[test]
    fn final_path_kmer_containment_uses_the_very_low_confidence_budget() {
        let record = |name: &str, sequence: &[u8]| {
            let mut record = test_group_record(name, sequence);
            record.gene = "MinTx_c0_g1".to_string();
            record
        };
        let mut root = record("MinTx_c0_g1_i1", b"GGGAAACCCTTT");
        root.header = format!(
            "{} component_spanning_proper_mate_selected=1 proper_mate_support=100 \
             proper_mate_fractional_support=500000 original_candidate=root",
            root.name
        );
        let records = vec![
            root,
            record("MinTx_c0_g1_i2", b"GGAAACCCTT"),
            record("MinTx_c0_g1_i3", b"GAAACCCT"),
        ];
        let mut stats = ComponentSpanningStats::default();
        let compacted =
            compact_final_path_kmer_containments(records, 1, 1, 2, 10, 3, 110, 0, 3, &mut stats);
        assert_eq!(compacted.len(), 2);
        assert_eq!(
            stats.final_path_kmer_containment_very_low_confidence_families,
            1
        );
        assert_eq!(stats.final_path_kmer_containment_low_confidence_families, 0);
        assert_eq!(stats.final_path_kmer_containment_backup_records, 1);
        assert_eq!(stats.final_path_kmer_containment_filtered_records, 1);
    }

    #[test]
    fn final_path_kmer_containment_clusters_nearby_backup_terminals() {
        let record = |name: &str, sequence: &[u8]| {
            let mut record = test_group_record(name, sequence);
            record.gene = "MinTx_c0_g1".to_string();
            record
        };
        let records = vec![
            record("MinTx_c0_g1_i1", b"TTTAAACCCGGGTTT"),
            record("MinTx_c0_g1_i2", b"TTAAACCCGGGTT"),
            record("MinTx_c0_g1_i3", b"TAAACCCGGGTT"),
            record("MinTx_c0_g1_i4", b"AAACCC"),
        ];
        let mut disabled_stats = ComponentSpanningStats::default();
        let disabled = compact_final_path_kmer_containments(
            records.clone(),
            1,
            0,
            10,
            0,
            10,
            100,
            0,
            3,
            &mut disabled_stats,
        );
        assert_eq!(disabled.len(), 4);

        let mut stats = ComponentSpanningStats::default();
        let compacted =
            compact_final_path_kmer_containments(records, 1, 0, 10, 0, 10, 100, 3, 3, &mut stats);
        assert_eq!(compacted.len(), 3);
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i2"));
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i3"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i4"));
        assert_eq!(stats.final_path_kmer_containment_backup_records, 2);
        assert_eq!(
            stats.final_path_kmer_containment_terminal_signature_filtered_records,
            1
        );
        assert_eq!(stats.final_path_kmer_containment_filtered_records, 1);
    }

    #[test]
    fn final_path_kmer_terminal_signature_detects_non_substrings() {
        let records = vec![
            test_group_record("MinTx_c0_g1_i1", b"AAACCCAAA"),
            test_group_record("MinTx_c0_g1_i2", b"CCCAAACCC"),
        ];
        let root = FinalPathKmerUnit {
            records: vec![0],
            max_len: records[0].seq.len(),
            proper_mate_support: 0,
            kmers: canonical_kmers_sorted(&records[0].seq, 3),
        };
        let query = FinalPathKmerUnit {
            records: vec![1],
            max_len: records[1].seq.len(),
            proper_mate_support: 0,
            kmers: canonical_kmers_sorted(&records[1].seq, 3),
        };
        assert!(query
            .kmers
            .iter()
            .all(|kmer| root.kmers.binary_search(kmer).is_ok()));
        assert!(final_path_kmer_unit_terminal_signature(&root, &query, &records).is_none());
    }

    #[test]
    fn final_fragment_pattern_keeps_a_distinct_pair_incidence_class() {
        let mut records = vec![
            test_group_record("MinTx_c0_g1_i1", b"CCCCCC"),
            test_group_record("MinTx_c0_g1_i2", b"AAACCCGGG"),
            test_group_record("MinTx_c0_g1_i3", b"AAACCCGGG"),
            test_group_record("MinTx_c0_g1_i4", b"AAACCCGGG"),
        ];
        for (record, original) in records[1..].iter_mut().zip(["A", "B", "C"]) {
            record.header = format!(
                "{} component_spanning_proper_mate_selected=1 original_candidate={original}",
                record.name
            );
        }
        let support = vec![
            ProperMateSupport::default(),
            ProperMateSupport {
                raw: 10,
                unique: 10,
                fractional: 10_000_000,
            },
            ProperMateSupport {
                raw: 10,
                unique: 0,
                fractional: 5_000_000,
            },
            ProperMateSupport {
                raw: 1,
                unique: 1,
                fractional: 1_000_000,
            },
        ];
        let classes = vec![
            ProperMateEquivalenceClass {
                candidates: vec![1, 2],
                count: 5,
            },
            ProperMateEquivalenceClass {
                candidates: vec![3],
                count: 1,
            },
        ];
        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_final_fragment_pattern_units(
            records,
            &support,
            &classes,
            1,
            FinalFragmentPatternSelectionMode::Greedy,
            1000,
            0,
            false,
            FinalFragmentPatternProtectionMode::Evidence,
            4,
            4,
            1,
            75,
            260,
            1,
            0,
            0,
            3,
            &mut stats,
        );
        assert_eq!(compacted.len(), 3);
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i2"));
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i3"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i4"));
        assert_eq!(stats.final_fragment_pattern_retained_proper_units, 2);
        assert_eq!(stats.final_fragment_pattern_filtered_records, 1);
    }

    #[test]
    fn final_fragment_pattern_preserves_the_group_kmer_union() {
        let mut records = vec![
            test_group_record("MinTx_c0_g1_i1", b"CCCCCC"),
            test_group_record("MinTx_c0_g1_i2", b"AAACCCGGG"),
            test_group_record("MinTx_c0_g1_i3", b"AAATTTGGG"),
        ];
        for (record, original) in records[1..].iter_mut().zip(["A", "B"]) {
            record.header = format!(
                "{} component_spanning_proper_mate_selected=1 original_candidate={original}",
                record.name
            );
        }
        let expected = records
            .iter()
            .flat_map(|record| canonical_kmers_sorted(&record.seq, 3))
            .collect::<HashSet<_>>();
        let support = vec![
            ProperMateSupport::default(),
            ProperMateSupport {
                raw: 10,
                unique: 10,
                fractional: 10_000_000,
            },
            ProperMateSupport::default(),
        ];
        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_final_fragment_pattern_units(
            records,
            &support,
            &[],
            1,
            FinalFragmentPatternSelectionMode::Greedy,
            1000,
            0,
            false,
            FinalFragmentPatternProtectionMode::Evidence,
            4,
            4,
            1,
            75,
            260,
            1,
            0,
            0,
            3,
            &mut stats,
        );
        let observed = compacted
            .iter()
            .flat_map(|record| canonical_kmers_sorted(&record.seq, 3))
            .collect::<HashSet<_>>();
        assert_eq!(observed, expected);
        assert_eq!(compacted.len(), 3);
        assert_eq!(stats.final_fragment_pattern_filtered_records, 0);
    }

    #[test]
    fn final_fragment_pattern_protects_a_separate_length_cluster() {
        let mut records = vec![
            test_group_record("MinTx_c0_g1_i1", b"CCCCCC"),
            test_group_record("MinTx_c0_g1_i2", b"AAACCCGGGTTT"),
            test_group_record("MinTx_c0_g1_i3", b"AAACCC"),
        ];
        for (record, original) in records[1..].iter_mut().zip(["long", "short"]) {
            record.header = format!(
                "{} component_spanning_proper_mate_selected=1 original_candidate={original}",
                record.name
            );
        }
        let support = vec![
            ProperMateSupport::default(),
            ProperMateSupport {
                raw: 10,
                unique: 1,
                fractional: 10_000_000,
            },
            ProperMateSupport::default(),
        ];
        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_final_fragment_pattern_units(
            records,
            &support,
            &[],
            1,
            FinalFragmentPatternSelectionMode::Greedy,
            1000,
            0,
            false,
            FinalFragmentPatternProtectionMode::Evidence,
            4,
            4,
            1,
            75,
            260,
            1,
            0,
            3,
            3,
            &mut stats,
        );
        assert_eq!(compacted.len(), 3);
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i3"));
        assert_eq!(stats.final_fragment_pattern_retained_proper_units, 2);
        assert_eq!(stats.final_fragment_pattern_filtered_records, 0);
    }

    #[test]
    fn final_fragment_source_path_protection_diversifies_short_representatives() {
        let unit = |record, source_path: &str, max_len, fractional| FinalFragmentPatternUnit {
            records: vec![record],
            proper: true,
            materialized: false,
            source_path: Some(source_path.to_string()),
            foreign_source_members: 0,
            max_len,
            support: ProperMateSupport {
                raw: 10,
                unique: 0,
                fractional,
            },
            kmers: Vec::new(),
            classes: Vec::new(),
        };
        let units = vec![
            unit(0, "source_a+", 100, 30),
            unit(1, "source_a+", 90, 20),
            unit(2, "source_b+", 80, 10),
        ];
        let evidence = protected_final_fragment_pattern_units(
            &[0, 1, 2],
            &units,
            FinalFragmentPatternProtectionMode::Evidence,
            4,
            4,
            1,
            75,
            2,
            100,
            0,
        );
        assert_eq!(evidence, HashSet::from([0, 1]));

        let source_path = protected_final_fragment_pattern_units(
            &[0, 1, 2],
            &units,
            FinalFragmentPatternProtectionMode::SourcePath,
            4,
            4,
            1,
            75,
            2,
            100,
            0,
        );
        assert_eq!(source_path, HashSet::from([1, 2]));

        let simple_units = vec![
            unit(0, "source_a+,source_b-", 100, 30),
            unit(1, "source_c+", 90, 10),
        ];
        let simple = protected_final_fragment_pattern_units(
            &[0, 1],
            &simple_units,
            FinalFragmentPatternProtectionMode::SourcePath,
            4,
            4,
            1,
            75,
            1,
            15,
            0,
        );
        assert_eq!(simple, HashSet::from([1]));
    }

    #[test]
    fn adaptive_source_path_protection_replaces_only_for_local_families() {
        let unit =
            |record, source_path: &str, foreign_source_members, max_len| FinalFragmentPatternUnit {
                records: vec![record],
                proper: true,
                materialized: false,
                source_path: Some(source_path.to_string()),
                foreign_source_members,
                max_len,
                support: ProperMateSupport::default(),
                kmers: Vec::new(),
                classes: Vec::new(),
            };
        let units = vec![
            unit(0, "local_a+", 0, 100),
            unit(1, "local_b+", 0, 90),
            unit(2, "local_c+", 0, 80),
            unit(3, "local_d+,local_e+,local_f+,local_g+", 0, 70),
            unit(4, "foreign_a+,foreign_b+,local_h+", 2, 200),
        ];
        let adaptive = protected_final_fragment_pattern_units(
            &[0, 1, 2, 3, 4],
            &units,
            FinalFragmentPatternProtectionMode::AdaptiveSourcePath,
            4,
            4,
            1,
            25,
            2,
            0,
            0,
        );
        assert_eq!(adaptive, HashSet::from([0, 3]));

        let below_threshold = protected_final_fragment_pattern_units(
            &[0, 1, 2, 3, 4],
            &units,
            FinalFragmentPatternProtectionMode::AdaptiveSourcePath,
            5,
            4,
            1,
            25,
            2,
            0,
            0,
        );
        assert_eq!(below_threshold, HashSet::from([0, 1]));

        let one_foreign = vec![
            unit(0, "local_a+", 0, 100),
            unit(1, "foreign_a+,local_b+", 1, 200),
            unit(2, "foreign_a+,foreign_b+,local_c+", 2, 300),
        ];
        let bounded_foreign = protected_final_fragment_pattern_units(
            &[0, 1, 2],
            &one_foreign,
            FinalFragmentPatternProtectionMode::AdaptiveSourcePath,
            4,
            4,
            1,
            25,
            2,
            0,
            0,
        );
        assert_eq!(bounded_foreign, HashSet::from([0, 1]));
    }

    #[test]
    fn adaptive_source_path_selection_never_expands_the_baseline() {
        let (selected, rescued, fell_back) = choose_nonexpanding_adaptive_selection(
            (vec![0, 1, 2], vec![2]),
            (vec![0, 1], Vec::new()),
        );
        assert_eq!(selected, vec![0, 1]);
        assert!(rescued.is_empty());
        assert!(fell_back);

        let (selected, rescued, fell_back) =
            choose_nonexpanding_adaptive_selection((vec![0, 2], vec![2]), (vec![0, 1], Vec::new()));
        assert_eq!(selected, vec![0, 2]);
        assert_eq!(rescued, vec![2]);
        assert!(!fell_back);
    }

    #[test]
    fn source_path_foreign_gene_count_uses_mintx_gene_ids() {
        assert_eq!(
            final_fragment_source_path_foreign_gene_count(
                "MinTx_c0_g5_i2-,MinTx_c0_g5_i14+,MinTx_c0_g8_i4-",
                "MinTx_c0_g5",
            ),
            1
        );
    }

    #[test]
    fn final_fragment_single_cover_rescues_a_collectively_explained_unit() {
        let classes = vec![
            FinalFragmentLikelihoodClass {
                units: vec![0, 1],
                count: 99,
            },
            FinalFragmentLikelihoodClass {
                units: vec![0, 2],
                count: 1,
            },
        ];
        assert_eq!(
            final_fragment_single_cover_rescues(&[0, 1, 2], &[], &[1, 2], &classes, 995),
            vec![0]
        );
        assert!(
            final_fragment_single_cover_rescues(&[0, 1, 2], &[], &[1, 2], &classes, 990).is_empty()
        );
    }

    #[test]
    fn final_fragment_single_cover_does_not_rescue_full_redundancy() {
        let classes = vec![FinalFragmentLikelihoodClass {
            units: vec![0, 1],
            count: 100,
        }];
        assert!(final_fragment_single_cover_rescues(&[0, 1], &[], &[1], &classes, 1000).is_empty());
    }

    #[test]
    fn final_fragment_kmer_cover_requires_one_complete_substitute() {
        let unit = |record, kmers| FinalFragmentPatternUnit {
            records: vec![record],
            proper: true,
            materialized: false,
            source_path: None,
            foreign_source_members: 0,
            max_len: 100,
            support: ProperMateSupport::default(),
            kmers,
            classes: vec![0],
        };
        let units = vec![unit(0, vec![1, 2]), unit(1, vec![1]), unit(2, vec![2])];
        assert_eq!(
            final_fragment_single_kmer_cover_rescues(&[0, 1, 2], &[], &[1, 2], &units),
            vec![0]
        );
        assert!(final_fragment_single_kmer_cover_rescues(&[0, 1], &[], &[0], &units).is_empty());
    }

    #[test]
    fn final_fragment_continuous_cover_bounds_added_bases_and_gene() {
        let selected = vec![test_group_record("MinTx_c0_g1_i2", b"TTAAACCCTT")];
        let reference = vec![
            test_group_record("MinTx_c0_g1_i1", b"AAACCC"),
            test_group_record("MinTx_c0_g1_i3", b"AAAGGG"),
        ];
        let mut stats = ComponentSpanningStats::default();
        let rescued = rescue_final_continuous_cover_reference_records(
            selected.clone(),
            reference.clone(),
            3,
            3,
            92,
            &mut stats,
        );
        assert_eq!(rescued.len(), 3);
        assert_eq!(
            stats.final_fragment_pattern_continuous_cover_reference_records,
            2
        );
        assert_eq!(
            stats.final_fragment_pattern_continuous_cover_rescued_records,
            2
        );

        let mut stats = ComponentSpanningStats::default();
        let rescued = rescue_final_continuous_cover_reference_records(
            selected, reference, 4, 4, 92, &mut stats,
        );
        assert_eq!(rescued.len(), 2);
        assert_eq!(rescued[1].name, "MinTx_c0_g1_i3");
        assert_eq!(
            stats.final_fragment_pattern_continuous_cover_rescued_records,
            1
        );
        assert_eq!(
            stats.final_fragment_pattern_continuous_cover_dominated_selected_records,
            0
        );

        let mut stats = ComponentSpanningStats::default();
        let reverse_dominated = rescue_final_continuous_cover_reference_records(
            vec![test_group_record("MinTx_c0_g1_i1", b"AAACCC")],
            vec![test_group_record("MinTx_c0_g1_i2", b"TTAAACCCTT")],
            4,
            4,
            92,
            &mut stats,
        );
        assert_eq!(reverse_dominated.len(), 1);
        assert_eq!(reverse_dominated[0].name, "MinTx_c0_g1_i2");
        assert_eq!(
            stats.final_fragment_pattern_continuous_cover_dominated_selected_records,
            1
        );

        let mut stats = ComponentSpanningStats::default();
        let shared_reference_container = rescue_final_continuous_cover_reference_records(
            vec![
                test_group_record("MinTx_c0_g1_i2", b"TTAAACCCTT"),
                test_group_record("MinTx_c0_g1_i1", b"AAACCC"),
            ],
            vec![test_group_record("MinTx_c0_g1_i2", b"TTAAACCCTT")],
            4,
            4,
            92,
            &mut stats,
        );
        assert_eq!(shared_reference_container.len(), 1);
        assert_eq!(shared_reference_container[0].name, "MinTx_c0_g1_i2");
        assert_eq!(
            stats.final_fragment_pattern_continuous_cover_dominated_selected_records,
            1
        );

        let mut stats = ComponentSpanningStats::default();
        let mut cross_gene_coverer = test_group_record("MinTx_c0_g2_i1", b"TTAAACCCTT");
        cross_gene_coverer.gene = "MinTx_c0_g2".to_string();
        let cross_gene = rescue_final_continuous_cover_reference_records(
            vec![cross_gene_coverer],
            vec![test_group_record("MinTx_c0_g1_i1", b"AAACCC")],
            4,
            4,
            92,
            &mut stats,
        );
        assert_eq!(cross_gene.len(), 2);
    }

    #[test]
    fn final_fragment_continuous_cover_matches_ordered_oriented_source_paths() {
        let member = |name: &str, reverse: bool| FinalContinuousCoverSourceMember {
            name: name.to_string(),
            reverse,
        };
        let query = vec![member("a", false), member("b", true)];
        let forward_coverer = vec![
            member("x", false),
            member("a", false),
            member("y", true),
            member("b", true),
        ];
        let reverse_coverer = vec![member("b", false), member("a", true)];
        let reordered_coverer = vec![member("b", true), member("a", false)];
        assert!(final_continuous_cover_source_path_is_subsequence(
            &query,
            &forward_coverer
        ));
        assert!(final_continuous_cover_source_path_is_subsequence(
            &query,
            &reverse_coverer
        ));
        assert!(!final_continuous_cover_source_path_is_subsequence(
            &query,
            &reordered_coverer
        ));
    }

    #[test]
    fn final_fragment_continuous_cover_guards_wide_incompatible_substitutes() {
        let mut query = test_group_record("MinTx_c0_g1_i1", b"AAACCC");
        query.header = format!(
            "{} component_spanning_proper_mate_selected=1 proper_mate_support=92 \
             proper_mate_source_path=MinTx_c0_g1_i1+",
            query.name
        );
        let mut coverer = test_group_record("MinTx_c0_g1_i2", b"TTAAACCCTT");
        coverer.header = format!(
            "{} component_spanning_proper_mate_selected=1 proper_mate_support=100 \
             proper_mate_source_path=MinTx_c0_g1_i2+",
            coverer.name
        );

        let mut protected_stats = ComponentSpanningStats::default();
        let protected = rescue_final_continuous_cover_reference_records(
            vec![coverer.clone()],
            vec![query.clone()],
            4,
            2,
            92,
            &mut protected_stats,
        );
        assert_eq!(protected.len(), 2);
        assert_eq!(
            protected_stats.final_fragment_pattern_continuous_cover_support_protected_records,
            1
        );

        let mut permissive_stats = ComponentSpanningStats::default();
        let permissive = rescue_final_continuous_cover_reference_records(
            vec![coverer.clone()],
            vec![query.clone()],
            4,
            2,
            93,
            &mut permissive_stats,
        );
        assert_eq!(permissive.len(), 1);

        let mut foreign_coverer = coverer.clone();
        foreign_coverer.header = format!(
            "{} component_spanning_proper_mate_selected=1 proper_mate_support=100 \
             proper_mate_source_path=MinTx_c0_g2_i1+",
            foreign_coverer.name
        );
        let mut foreign_stats = ComponentSpanningStats::default();
        let foreign_protected = rescue_final_continuous_cover_reference_records(
            vec![foreign_coverer],
            vec![query],
            4,
            2,
            93,
            &mut foreign_stats,
        );
        assert_eq!(foreign_protected.len(), 2);
        assert_eq!(
            foreign_stats.final_fragment_pattern_continuous_cover_foreign_source_protected_records,
            1
        );

        let mut phased_query = test_group_record("MinTx_c0_g1_i3", b"AAACCC");
        phased_query.header = format!(
            "{} exact_overlap_path=1 path_record_count=4 \
             path_records=MinTx_c0_g1_i1,MinTx_c0_g1_i2,MinTx_c0_g1_i3,MinTx_c0_g1_i4 \
             path_orientations=+,+,+,+ path_min_pair_support=1",
            phased_query.name
        );
        let mut phased_stats = ComponentSpanningStats::default();
        let phased_protected = rescue_final_continuous_cover_reference_records(
            vec![coverer],
            vec![phased_query],
            4,
            2,
            93,
            &mut phased_stats,
        );
        assert_eq!(phased_protected.len(), 2);
        assert_eq!(
            phased_stats.final_fragment_pattern_continuous_cover_phased_protected_records,
            1
        );
    }

    #[test]
    fn final_evidence_budget_compacts_with_recall_feature_guards() {
        let proper =
            |gene: usize, isoform: usize, support: u64, original: &str, source_path: bool| {
                let name = format!("MinTx_c0_g{gene}_i{isoform}");
                let mut record = test_group_record(&name, b"AAACCCGGG");
                record.gene = format!("MinTx_c0_g{gene}");
                record.header = format!(
                    "{name} component_spanning_proper_mate_selected=1 \
                 proper_mate_support={support} proper_mate_fractional_support={} \
                 proper_mate_unique_support=0 original_candidate={original}",
                    support * 1_000_000
                );
                if source_path {
                    record
                        .header
                        .push_str(&format!(" proper_mate_source_path={name}+"));
                }
                record
            };
        let mut records = Vec::new();
        for gene in 1..=30 {
            let top_support = if gene == 6 { 140 } else { 100 };
            let low_support = if gene == 6 { 135 } else { 80 };
            records.push(proper(gene, 1, top_support, &format!("top{gene}"), true));
            let mut low = proper(gene, 2, low_support, &format!("low{gene}"), gene != 1);
            if gene == 2 {
                low.header
                    .push_str(" component_spanning_dominant_terminal_extension=1");
            }
            records.push(low);
        }
        let mut atomic_variant = proper(5, 3, 100, "top5", true);
        atomic_variant
            .header
            .push_str(" component_spanning_unsupported_prefix_quartet=1");
        records.push(atomic_variant);
        let mut long_variant = test_group_record("MinTx_c0_g3_i3", b"AAACCCGGGTTT");
        long_variant.gene = "MinTx_c0_g3".to_string();
        long_variant.header = format!(
            "{} component_spanning_long_terminal_variant=1",
            long_variant.name
        );
        records.push(long_variant);
        let mut phased = test_group_record("MinTx_c0_g4_i3", b"AAACCCGGGTTT");
        phased.gene = "MinTx_c0_g4".to_string();
        phased.header = format!(
            "{} read_thread_path=1 path_record_count=4 path_min_thread_support=1",
            phased.name
        );
        records.push(phased);

        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_final_evidence_budget(records, true, 3, &mut stats);
        let names = compacted
            .iter()
            .map(|record| record.name.as_str())
            .collect::<HashSet<_>>();
        assert_eq!(compacted.len(), 36);
        assert!(names.contains("MinTx_c0_g1_i2"));
        assert!(names.contains("MinTx_c0_g2_i2"));
        assert!(names.contains("MinTx_c0_g3_i3"));
        assert!(names.contains("MinTx_c0_g4_i3"));
        assert!(names.contains("MinTx_c0_g5_i3"));
        assert!(names.contains("MinTx_c0_g6_i2"));
        assert!(!names.contains("MinTx_c0_g7_i2"));
        assert!(stats.final_evidence_budget_applied);
        assert_eq!(stats.final_evidence_budget_gene_count, 30);
        assert_eq!(stats.final_evidence_budget_median_top_support_twice, 200);
        assert_eq!(stats.final_evidence_budget_support_threshold, 130);
        assert_eq!(stats.final_evidence_budget_protected_units, 4);
        assert_eq!(stats.final_evidence_budget_retained_units, 35);
        assert_eq!(stats.final_evidence_budget_filtered_records, 27);
    }

    #[test]
    fn final_evidence_budget_caps_support_selected_units_by_kmer_utility() {
        let proper = |gene: usize, isoform: usize, support: u64| {
            let name = format!("MinTx_c0_g{gene}_i{isoform}");
            let sequence = if isoform == 1 {
                b"AAACCCGGG".as_slice()
            } else {
                b"AAACCCGTT".as_slice()
            };
            let mut record = test_group_record(&name, sequence);
            record.gene = format!("MinTx_c0_g{gene}");
            record.header = format!(
                "{name} component_spanning_proper_mate_selected=1 \
                 proper_mate_support={support} proper_mate_fractional_support={} \
                 proper_mate_unique_support=0 proper_mate_source_path={name}+ \
                 original_candidate=candidate_{gene}_{isoform}",
                support * 1_000_000
            );
            record
        };
        let mut records = Vec::new();
        for gene in 1..=30 {
            let high_support = gene <= 10 || gene == 30;
            records.push(proper(gene, 1, if high_support { 200 } else { 100 }));
            let alternative_support = if gene == 30 {
                129
            } else if high_support {
                150
            } else {
                80
            };
            let mut alternative = proper(gene, 2, alternative_support);
            if gene == 1 {
                alternative
                    .header
                    .push_str(" component_spanning_long_terminal_variant=1");
            }
            if gene == 30 {
                alternative.seq = b"ACGATCAGCAGTCCGATGACGTAGCTACGCTGATCGTACCATGCTAGGCTACGATCGGATCCGTACGATGCATCGTACGCTAGCATGCTACGATCGTAGCTAGCTACGATCG"
                    .to_vec();
            }
            records.push(alternative);
        }

        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_final_evidence_budget(records, true, 5, &mut stats);
        let names = compacted
            .iter()
            .map(|record| record.name.as_str())
            .collect::<HashSet<_>>();
        assert_eq!(compacted.len(), 36);
        assert!((1..=30).all(|gene| names.contains(format!("MinTx_c0_g{gene}_i1").as_str())));
        assert!(names.contains("MinTx_c0_g1_i2"));
        assert!(names.contains("MinTx_c0_g30_i2"));
        assert_eq!(
            compacted
                .iter()
                .filter(|record| record.name.ends_with("_i2"))
                .count(),
            6
        );
        assert!(stats.final_evidence_budget_applied);
        assert_eq!(stats.final_evidence_budget_support_threshold, 130);
        assert_eq!(stats.final_evidence_budget_target_records, 36);
        assert!(stats.final_evidence_budget_utility_cap_applied);
        assert_eq!(stats.final_evidence_budget_utility_primary_units, 30);
        assert_eq!(stats.final_evidence_budget_utility_pool_units, 60);
        assert_eq!(
            stats.final_evidence_budget_utility_below_support_retained_units,
            1
        );
        assert_eq!(stats.final_evidence_budget_utility_retained_units, 36);
        assert_eq!(stats.final_evidence_budget_utility_filtered_records, 4);
        assert_eq!(stats.final_evidence_budget_retained_units, 36);
        assert_eq!(stats.final_evidence_budget_filtered_records, 24);
    }

    #[test]
    fn final_evidence_budget_skips_small_and_high_multiplicity_outputs() {
        let small = (1..=29)
            .map(|gene| {
                let name = format!("MinTx_c0_g{gene}_i1");
                let mut record = test_group_record(&name, b"AAACCC");
                record.gene = format!("MinTx_c0_g{gene}");
                record
            })
            .collect::<Vec<_>>();
        let mut small_stats = ComponentSpanningStats::default();
        let small_len = small.len();
        assert_eq!(
            compact_final_evidence_budget(small, true, 3, &mut small_stats).len(),
            small_len
        );
        assert!(!small_stats.final_evidence_budget_applied);
        assert_eq!(small_stats.final_evidence_budget_gene_count, 29);

        let mut complex = Vec::new();
        for gene in 1..=30 {
            for isoform in 1..=5 {
                let name = format!("MinTx_c0_g{gene}_i{isoform}");
                let mut record = test_group_record(&name, b"AAACCC");
                record.gene = format!("MinTx_c0_g{gene}");
                complex.push(record);
            }
        }
        let mut complex_stats = ComponentSpanningStats::default();
        let complex_len = complex.len();
        assert_eq!(
            compact_final_evidence_budget(complex, true, 3, &mut complex_stats).len(),
            complex_len
        );
        assert!(!complex_stats.final_evidence_budget_applied);
        assert_eq!(complex_stats.final_evidence_budget_gene_count, 30);
    }

    #[test]
    fn final_fragment_likelihood_prunes_an_ambiguous_redundant_unit() {
        let units = vec![
            FinalFragmentPatternUnit {
                records: vec![0],
                proper: true,
                materialized: false,
                source_path: None,
                foreign_source_members: 0,
                max_len: 1000,
                support: ProperMateSupport {
                    raw: 10,
                    unique: 4,
                    fractional: 4_000_000,
                },
                kmers: Vec::new(),
                classes: vec![0],
            },
            FinalFragmentPatternUnit {
                records: vec![1],
                proper: true,
                materialized: false,
                source_path: None,
                foreign_source_members: 0,
                max_len: 1000,
                support: ProperMateSupport {
                    raw: 10,
                    unique: 2,
                    fractional: 2_000_000,
                },
                kmers: Vec::new(),
                classes: vec![0],
            },
        ];
        let classes = vec![FinalFragmentLikelihoodClass {
            units: vec![0, 1],
            count: 20,
        }];
        let selected = select_final_fragment_likelihood_subset(
            &[],
            &[0, 1],
            &HashSet::new(),
            &classes,
            &units,
            1000,
            260,
        );
        assert_eq!(selected, vec![0]);
    }

    #[test]
    fn final_fragment_likelihood_can_select_materialized_paths() {
        let mut records = vec![
            test_group_record("MinTx_c0_g1_i1", b"AAACCCGGG"),
            test_group_record("MinTx_c0_g1_i2", b"AAACCCGGG"),
            test_group_record("MinTx_c0_g1_i3", b"AAACCCGGG"),
        ];
        records[0].header = format!("{} exact_overlap_path=1", records[0].name);
        records[1].header = format!("{} read_thread_path=1", records[1].name);
        records[2].header = format!(
            "{} component_spanning_proper_mate_selected=1 original_candidate=proper",
            records[2].name
        );
        let support = vec![
            ProperMateSupport::default(),
            ProperMateSupport::default(),
            ProperMateSupport {
                raw: 20,
                unique: 0,
                fractional: 20_000_000,
            },
        ];
        let classes = vec![ProperMateEquivalenceClass {
            candidates: vec![0, 1, 2],
            count: 20,
        }];

        let mut fixed_stats = ComponentSpanningStats::default();
        let fixed = compact_final_fragment_pattern_units(
            records.clone(),
            &support,
            &classes,
            1,
            FinalFragmentPatternSelectionMode::Likelihood,
            1000,
            0,
            false,
            FinalFragmentPatternProtectionMode::Evidence,
            4,
            4,
            1,
            75,
            3,
            1,
            0,
            0,
            3,
            &mut fixed_stats,
        );
        assert_eq!(fixed.len(), 3);

        let mut selectable_stats = ComponentSpanningStats::default();
        let selectable = compact_final_fragment_pattern_units(
            records,
            &support,
            &classes,
            1,
            FinalFragmentPatternSelectionMode::Likelihood,
            1000,
            0,
            true,
            FinalFragmentPatternProtectionMode::Evidence,
            4,
            4,
            1,
            75,
            3,
            1,
            0,
            0,
            3,
            &mut selectable_stats,
        );
        assert_eq!(selectable.len(), 1);
        assert!(selectable[0]
            .header
            .contains("component_spanning_proper_mate_selected=1"));
        assert_eq!(
            selectable_stats.final_fragment_pattern_materialized_filtered_records,
            2
        );
    }

    #[test]
    fn final_fragment_likelihood_keeps_a_low_count_unique_class() {
        let units = (0..3)
            .map(|record| FinalFragmentPatternUnit {
                records: vec![record],
                proper: true,
                materialized: false,
                source_path: None,
                foreign_source_members: 0,
                max_len: 1000,
                support: ProperMateSupport {
                    raw: if record == 2 { 1 } else { 20 },
                    unique: if record == 0 { 5 } else { 0 },
                    fractional: if record == 0 { 5_000_000 } else { 0 },
                },
                kmers: Vec::new(),
                classes: Vec::new(),
            })
            .collect::<Vec<_>>();
        let classes = vec![
            FinalFragmentLikelihoodClass {
                units: vec![0, 1],
                count: 20,
            },
            FinalFragmentLikelihoodClass {
                units: vec![2],
                count: 1,
            },
        ];
        let selected = select_final_fragment_likelihood_subset(
            &[],
            &[0, 1, 2],
            &HashSet::new(),
            &classes,
            &units,
            1000,
            260,
        );
        assert_eq!(selected, vec![0, 2]);
    }

    #[test]
    fn final_fragment_likelihood_keeps_original_candidate_variants_atomic() {
        let mut records = vec![
            test_group_record("MinTx_c0_g1_i1", b"AAACCCGGG"),
            test_group_record("MinTx_c0_g1_i2", b"AAACCCGGG"),
            test_group_record("MinTx_c0_g1_i3", b"AAACCCGGG"),
        ];
        for record in &mut records[..2] {
            record.header = format!(
                "{} component_spanning_proper_mate_selected=1 original_candidate=A",
                record.name
            );
        }
        records[2].header = format!(
            "{} component_spanning_proper_mate_selected=1 original_candidate=B",
            records[2].name
        );
        let support = vec![
            ProperMateSupport {
                raw: 10,
                unique: 5,
                fractional: 5_000_000,
            },
            ProperMateSupport {
                raw: 10,
                unique: 5,
                fractional: 5_000_000,
            },
            ProperMateSupport {
                raw: 10,
                unique: 1,
                fractional: 1_000_000,
            },
        ];
        let classes = vec![ProperMateEquivalenceClass {
            candidates: vec![0, 1, 2],
            count: 20,
        }];
        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_final_fragment_pattern_units(
            records,
            &support,
            &classes,
            1,
            FinalFragmentPatternSelectionMode::Likelihood,
            1000,
            0,
            false,
            FinalFragmentPatternProtectionMode::Evidence,
            4,
            4,
            1,
            75,
            3,
            0,
            0,
            0,
            3,
            &mut stats,
        );
        assert_eq!(compacted.len(), 2);
        assert!(compacted
            .iter()
            .all(|record| proper_mate_original_candidate(record) == "A"));
        assert_eq!(stats.final_fragment_pattern_retained_proper_units, 1);
        assert_eq!(stats.final_fragment_pattern_filtered_records, 1);
    }

    #[test]
    fn final_fragment_likelihood_respects_forced_units() {
        let units = (0..2)
            .map(|record| FinalFragmentPatternUnit {
                records: vec![record],
                proper: true,
                materialized: false,
                source_path: None,
                foreign_source_members: 0,
                max_len: 1000,
                support: ProperMateSupport {
                    raw: 10,
                    unique: if record == 0 { 1 } else { 5 },
                    fractional: 0,
                },
                kmers: Vec::new(),
                classes: vec![0],
            })
            .collect::<Vec<_>>();
        let classes = vec![FinalFragmentLikelihoodClass {
            units: vec![0, 1],
            count: 20,
        }];
        let selected = select_final_fragment_likelihood_subset(
            &[],
            &[0, 1],
            &HashSet::from([0]),
            &classes,
            &units,
            1000,
            260,
        );
        assert_eq!(selected, vec![0]);
    }

    #[test]
    fn native_source_path_ignores_virtual_members_and_preserves_orientation() {
        let candidate = ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: b"AAACCC".to_vec(),
            members: vec![
                "native_a+".to_string(),
                "MinTx_c0_bridge1-".to_string(),
                "native_b-".to_string(),
                "MinTx_c0_read_unitig1+".to_string(),
            ],
        };
        let source_genes = HashMap::from([("native_a", "gene1"), ("native_b", "gene1")]);
        assert_eq!(
            component_spanning_native_source_path(&candidate, &source_genes).as_deref(),
            Some("native_a+,native_b-")
        );
    }

    #[test]
    fn final_source_path_is_a_noop_without_source_metadata_or_when_disabled() {
        let records = vec![
            test_group_record("MinTx_c0_g1_i1", b"AAACCC"),
            test_group_record("MinTx_c0_g1_i2", b"AAACCCGGG"),
        ];
        let expected = records
            .iter()
            .map(|record| (record.name.clone(), record.seq.clone()))
            .collect::<Vec<_>>();
        let mut stats = ComponentSpanningStats::default();
        let marker_free = compact_final_source_paths(
            records.clone(),
            FinalSourcePathRepresentativeMode::ShortestClusters,
            10,
            75,
            3,
            &mut stats,
        );
        assert_eq!(
            marker_free
                .iter()
                .map(|record| (record.name.clone(), record.seq.clone()))
                .collect::<Vec<_>>(),
            expected
        );
        assert_eq!(stats.final_source_path_groups, 0);

        let mut marked = records;
        for (record, original) in marked.iter_mut().zip(["A", "B"]) {
            record.header = format!(
                "{} component_spanning_proper_mate_selected=1 original_candidate={original} \
                 proper_mate_source_path=native_a+",
                record.name
            );
        }
        let disabled = compact_final_source_paths(
            marked,
            FinalSourcePathRepresentativeMode::ShortestClusters,
            0,
            75,
            3,
            &mut stats,
        );
        assert_eq!(disabled.len(), 2);
        assert_eq!(stats.final_source_path_groups, 0);
    }

    #[test]
    fn candidate_diagnostic_reports_gene_and_proper_mate_evidence() {
        let path = std::env::temp_dir().join(format!(
            "mintx-candidate-diagnostic-{}-{}.fa",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .expect("clock follows Unix epoch")
                .as_nanos()
        ));
        let candidates = vec![ComponentSpanningPath {
            component: "MinTx_c7".to_string(),
            seq: b"AAACCC".to_vec(),
            members: vec!["source+".to_string(), "bridge-".to_string()],
        }];
        let support = vec![ProperMateSupport {
            raw: 17,
            unique: 3,
            fractional: 12_500_000,
        }];
        write_component_spanning_candidates(
            &path,
            &candidates,
            &support,
            &[Some("MinTx_c7_g2".to_string())],
            &[],
            &HashMap::new(),
            &HashSet::new(),
            3,
        )
        .expect("write candidate diagnostics");
        let fasta = std::fs::read_to_string(&path).expect("read candidate diagnostics");
        std::fs::remove_file(path).expect("remove candidate diagnostics");
        assert!(fasta.contains("candidate_index=0"));
        assert!(fasta.contains("candidate_gene=MinTx_c7_g2"));
        assert!(fasta.contains("foreign_source_records=0"));
        assert!(fasta.contains("proper_mate_support=17"));
        assert!(fasta.contains("proper_mate_unique_support=3"));
        assert!(fasta.contains("proper_mate_fractional_support=12500000"));
    }

    #[test]
    fn final_source_path_compacts_only_matching_ordered_paths() {
        let mut records = vec![
            test_group_record("MinTx_c0_g1_i1", b"CCCCCC"),
            test_group_record("MinTx_c0_g1_i2", b"AAACCCGGG"),
            test_group_record("MinTx_c0_g1_i3", b"AAATTTGGG"),
            test_group_record("MinTx_c0_g1_i4", b"AAAGGGTTT"),
        ];
        for (record, (original, source_path)) in records[1..].iter_mut().zip([
            ("A", "native_a+,native_b-"),
            ("B", "native_a+,native_b-"),
            ("C", "native_a+,native_c-"),
        ]) {
            record.header = format!(
                "{} component_spanning_proper_mate_selected=1 original_candidate={original} \
                 proper_mate_source_path={source_path} proper_mate_support={} \
                 proper_mate_unique_support={} proper_mate_fractional_support={}",
                record.name,
                usize::from(original == "A") * 10,
                usize::from(original == "A"),
                usize::from(original == "A") * 10_000_000,
            );
        }
        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_final_source_paths(
            records,
            FinalSourcePathRepresentativeMode::Evidence,
            100,
            0,
            3,
            &mut stats,
        );
        assert_eq!(compacted.len(), 3);
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i2"));
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i3"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i4"));
        assert_eq!(stats.final_source_path_groups, 1);
        assert_eq!(stats.final_source_path_retained_units, 1);
        assert_eq!(stats.final_source_path_filtered_records, 1);
    }

    #[test]
    fn final_source_path_can_choose_the_shortest_representative() {
        let mut records = vec![
            test_group_record("MinTx_c0_g1_i1", b"CCCCCC"),
            test_group_record("MinTx_c0_g1_i2", b"AAACCCGGGTTT"),
            test_group_record("MinTx_c0_g1_i3", b"AAACCC"),
        ];
        for (record, original) in records[1..].iter_mut().zip(["long", "short"]) {
            record.header = format!(
                "{} component_spanning_proper_mate_selected=1 original_candidate={original} \
                 proper_mate_source_path=native_a+,native_b-",
                record.name
            );
        }
        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_final_source_paths(
            records,
            FinalSourcePathRepresentativeMode::Shortest,
            100,
            0,
            3,
            &mut stats,
        );
        assert_eq!(compacted.len(), 2);
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i2"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i3"));
    }

    #[test]
    fn final_source_path_protects_shortest_representatives_of_length_clusters() {
        let mut records = vec![
            test_group_record("MinTx_c0_g1_i1", b"AAACCCGGGTTT"),
            test_group_record("MinTx_c0_g1_i2", b"AAACCCGGGT"),
            test_group_record("MinTx_c0_g1_i3", b"AAACCC"),
        ];
        for (record, original) in records.iter_mut().zip(["long", "middle", "short"]) {
            record.header = format!(
                "{} component_spanning_proper_mate_selected=1 original_candidate={original} \
                 proper_mate_source_path=native_a+,native_b-",
                record.name
            );
        }
        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_final_source_paths(
            records,
            FinalSourcePathRepresentativeMode::ShortestClusters,
            100,
            4,
            3,
            &mut stats,
        );
        assert_eq!(compacted.len(), 2);
        assert!(!compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i1"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i2"));
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i3"));
        assert_eq!(stats.final_source_path_retained_units, 2);
        assert_eq!(stats.final_source_path_filtered_records, 1);
    }

    #[test]
    fn final_source_path_retains_a_novel_candidate_after_skipping_a_duplicate() {
        let mut records = vec![
            test_group_record("MinTx_c0_g1_i1", b"CCCCCC"),
            test_group_record("MinTx_c0_g1_i2", b"AAACCC"),
            test_group_record("MinTx_c0_g1_i3", b"AAACCC"),
            test_group_record("MinTx_c0_g1_i4", b"ATGCGTA"),
        ];
        for (record, original) in records[1..].iter_mut().zip(["first", "duplicate", "novel"]) {
            record.header = format!(
                "{} component_spanning_proper_mate_selected=1 original_candidate={original} \
                 proper_mate_source_path=native_a+,native_b-",
                record.name
            );
        }
        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_final_source_paths(
            records,
            FinalSourcePathRepresentativeMode::Shortest,
            3,
            0,
            3,
            &mut stats,
        );
        assert_eq!(compacted.len(), 3);
        assert_eq!(
            compacted
                .iter()
                .filter(|record| {
                    record.name == "MinTx_c0_g1_i2" || record.name == "MinTx_c0_g1_i3"
                })
                .count(),
            1
        );
        assert!(compacted
            .iter()
            .any(|record| record.name == "MinTx_c0_g1_i4"));
    }

    #[test]
    fn final_source_path_keeps_original_candidate_variants_atomic() {
        let mut records = vec![
            test_group_record("MinTx_c0_g1_i1", b"AAACCCGGG"),
            test_group_record("MinTx_c0_g1_i2", b"AAACCC"),
            test_group_record("MinTx_c0_g1_i3", b"AAATTTGGG"),
        ];
        for (record, original) in records.iter_mut().zip(["A", "A", "B"]) {
            record.header = format!(
                "{} component_spanning_proper_mate_selected=1 original_candidate={original} \
                 proper_mate_source_path=native_a+,native_b- proper_mate_support={}",
                record.name,
                usize::from(original == "A") * 10
            );
        }
        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_final_source_paths(
            records,
            FinalSourcePathRepresentativeMode::Evidence,
            100,
            0,
            3,
            &mut stats,
        );
        assert_eq!(compacted.len(), 2);
        assert!(compacted
            .iter()
            .all(|record| record.name != "MinTx_c0_g1_i3"));
        assert_eq!(stats.final_source_path_filtered_records, 1);
    }

    #[test]
    fn cross_gene_singleton_containment_requires_a_retained_confident_gene() {
        let record = |name: &str, gene: usize, sequence: &[u8], header: &str| {
            let mut record = test_group_record(name, sequence);
            record.gene = format!("MinTx_c0_g{gene}");
            record.header = format!("{} {header}", record.name);
            record
        };
        let query = record(
            "MinTx_c0_g1_i1",
            1,
            b"AAACCC",
            "component_spanning_proper_mate_selected=1 proper_mate_support=10 \
             proper_mate_fractional_support=10000000 original_candidate=query",
        );
        let container = record("MinTx_c0_g2_i1", 2, b"GGGAAACCCTTT", "component_source=1");
        let companion = record("MinTx_c0_g2_i2", 2, b"GGGACGTACGGG", "component_source=1");
        let mut stats = ComponentSpanningStats::default();
        let compacted = compact_cross_gene_singleton_containments(
            vec![query.clone(), container.clone(), companion.clone()],
            1,
            1,
            10,
            3,
            &mut stats,
        );
        assert_eq!(compacted.len(), 2);
        assert!(!compacted.iter().any(|record| record.gene == query.gene));
        assert_eq!(
            stats.final_cross_gene_singleton_containment_filtered_records,
            1
        );

        let mut low_container = container;
        low_container.header = format!(
            "{} component_spanning_proper_mate_selected=1 proper_mate_support=100 \
             proper_mate_fractional_support=5000000 original_candidate=container",
            low_container.name
        );
        let mut protected_stats = ComponentSpanningStats::default();
        let protected = compact_cross_gene_singleton_containments(
            vec![query, low_container, companion],
            1,
            1,
            10,
            3,
            &mut protected_stats,
        );
        assert_eq!(protected.len(), 3);
        assert_eq!(
            protected_stats.final_cross_gene_singleton_containment_filtered_records,
            0
        );
    }

    #[test]
    fn cross_gene_singleton_containment_preserves_multi_record_genes_and_counts_genes() {
        let record = |name: &str, gene: usize, sequence: &[u8]| {
            let mut record = test_group_record(name, sequence);
            record.gene = format!("MinTx_c0_g{gene}");
            record.header = format!("{} component_source=1", record.name);
            record
        };
        let records = vec![
            record("MinTx_c0_g1_i1", 1, b"AAACCC"),
            record("MinTx_c0_g1_i2", 1, b"CCCGGG"),
            record("MinTx_c0_g2_i1", 2, b"TTTAAACCCTTT"),
            record("MinTx_c0_g2_i2", 2, b"GGGAAACCCGGG"),
        ];
        let mut stats = ComponentSpanningStats::default();
        let compacted =
            compact_cross_gene_singleton_containments(records.clone(), 1, 1, 10, 3, &mut stats);
        assert_eq!(compacted.len(), records.len());

        let mut distinct_stats = ComponentSpanningStats::default();
        let distinct = compact_cross_gene_singleton_containments(
            vec![
                record("MinTx_c0_g1_i1", 1, b"AAACCC"),
                record("MinTx_c0_g2_i1", 2, b"TTTAAACCCTTT"),
                record("MinTx_c0_g2_i2", 2, b"GGGAAACCCGGG"),
            ],
            2,
            1,
            10,
            3,
            &mut distinct_stats,
        );
        assert_eq!(distinct.len(), 3);
        assert_eq!(
            distinct_stats.final_cross_gene_singleton_containment_filtered_records,
            0
        );
    }

    #[test]
    fn singleton_terminal_walk_reaches_solid_graph_and_dead_end() {
        let truth = b"ACGTTGCACTGATCGTACCATGGCATAGCTTACGGA";
        let k = 5;
        let mut counts = truth
            .windows(k)
            .map(|window| (dna::encode_kmer(window).unwrap(), 2))
            .collect::<HashMap<_, _>>();
        *counts
            .get_mut(&dna::encode_kmer(&truth[5..5 + k]).unwrap())
            .unwrap() = 1;
        for start in truth.len() - k - 2..=truth.len() - k {
            *counts
                .get_mut(&dna::encode_kmer(&truth[start..start + k]).unwrap())
                .unwrap() = 1;
        }
        let mut candidates = vec![ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: truth[6..truth.len() - 3].to_vec(),
            members: Vec::new(),
        }];
        let (extended, prefix, suffix) =
            extend_component_spanning_candidate_terminals(&mut candidates, &counts, k, 4, 100);
        assert_eq!((extended, prefix, suffix), (1, 6, 3));
        assert_eq!(candidates[0].seq, truth);
    }

    #[test]
    fn terminal_source_rejoin_adds_one_unused_same_gene_source() {
        let k = 3;
        let mut anchor = test_group_record("MinTx_c0_g1_i1", b"GGGTTTAAA");
        anchor.gene = "MinTx_c0_g1".to_string();
        let mut right = test_group_record("MinTx_c0_g1_i2", b"AAACCCGGT");
        right.gene = anchor.gene.clone();
        let mut foreign = test_group_record("MinTx_c0_g2_i1", b"AAATTTCCC");
        foreign.gene = "MinTx_c0_g2".to_string();
        let mut parent = anchor.clone();
        parent.header = format!(
            "{} component_spanning_proper_mate_selected=1 proper_mate_support=10 \
             proper_mate_source_path={}+",
            parent.name, anchor.name
        );
        let candidates =
            collect_final_terminal_source_rejoins(&[parent], &[anchor, right.clone(), foreign], k);
        assert_eq!(candidates.len(), 1);
        assert_eq!(candidates[0].parent, 0);
        assert_eq!(candidates[0].source, "MinTx_c0_g1_i2+");
        assert!(!candidates[0].prefix);
        assert_eq!(candidates[0].added_bases, right.seq.len() - k);
        assert_eq!(candidates[0].path.seq, b"GGGTTTAAACCCGGT");
    }

    #[test]
    fn canonical_terminal_bubble_requires_fixed_dead_end_and_two_close_branches() {
        let sequence = b"TTGGCCCAGTGTGAATCGCTTAAG";
        let k = 9;
        let mut solid = HashMap::<u64, u32>::new();
        let mut singletons = HashSet::<u64>::new();

        let mut prefix_node = dna::encode_kmer(&sequence[..k]).unwrap();
        prefix_node = dna::predecessor(prefix_node, k, dna::enc_base(b'G').unwrap());
        solid.insert(canonical_kmer_code(prefix_node, k), 2);
        prefix_node = dna::predecessor(prefix_node, k, dna::enc_base(b'G').unwrap());
        singletons.insert(canonical_kmer_code(prefix_node, k));

        for (branch, count) in [(b"TTAAGTAA".as_slice(), 4), (b"GTGTGATG".as_slice(), 3)] {
            let mut node = dna::encode_kmer(&sequence[sequence.len() - k..]).unwrap();
            for &base in branch {
                node = dna::successor(node, k, dna::enc_base(base).unwrap());
                solid.insert(canonical_kmer_code(node, k), count);
            }
        }

        let variants = canonical_terminal_bubble_variants(sequence, &solid, &singletons, k);
        assert_eq!(
            variants,
            vec![
                b"GGTTGGCCCAGTGTGAATCGCTTAAGGTGTGATG".to_vec(),
                b"GGTTGGCCCAGTGTGAATCGCTTAAGTTAAGTAA".to_vec()
            ]
        );
    }

    #[test]
    fn canonical_long_terminal_requires_a_long_dead_end_path() {
        fn pseudo_bases(mut state: u64, len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state
                        .wrapping_mul(6_364_136_223_846_793_005)
                        .wrapping_add(1_442_695_040_888_963_407);
                    b"ACGT"[((state >> 32) & 3) as usize]
                })
                .collect()
        }

        let sequence = pseudo_bases(7, 60);
        let k = 25;
        let mut dead_end_branch = pseudo_bases(11, 130);
        let mut continuing_branch = pseudo_bases(13, CANONICAL_LONG_TERMINAL_MAX_BASES);
        dead_end_branch[0] = b'A';
        continuing_branch[0] = b'C';
        let mut solid = HashMap::<u64, u32>::new();
        for (branch, count) in [(&dead_end_branch, 5), (&continuing_branch, 4)] {
            let mut node = dna::encode_kmer(&sequence[..k]).unwrap();
            for &base in branch {
                node = dna::predecessor(node, k, dna::enc_base(base).unwrap());
                solid.insert(canonical_kmer_code(node, k), count);
            }
        }

        let variants = canonical_long_terminal_variants(&sequence, &solid, &HashSet::new(), k);
        let mut expected_dead_end = dead_end_branch;
        expected_dead_end.reverse();
        expected_dead_end.extend_from_slice(&sequence);
        let mut expected_continuing = continuing_branch;
        expected_continuing.reverse();
        expected_continuing.extend_from_slice(&sequence);
        let mut expected = vec![expected_dead_end, expected_continuing];
        expected.sort();
        assert_eq!(variants, expected);
    }

    #[test]
    fn canonical_dominant_terminal_completes_strong_dead_end_path() {
        fn pseudo_bases(mut state: u64, len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state
                        .wrapping_mul(2_862_933_555_777_941_757)
                        .wrapping_add(3_037_000_493);
                    b"ACGT"[((state >> 33) & 3) as usize]
                })
                .collect()
        }

        let sequence = pseudo_bases(17, 60);
        let suffix = pseudo_bases(19, 37);
        let k = 25;
        let mut solid = HashMap::<u64, u32>::new();
        let mut node = dna::encode_kmer(&sequence[sequence.len() - k..]).unwrap();
        for &base in &suffix {
            node = dna::successor(node, k, dna::enc_base(base).unwrap());
            solid.insert(canonical_kmer_code(node, k), 8);
        }
        let competitor = b"ACGT"
            .iter()
            .copied()
            .find(|&base| base != suffix[0])
            .unwrap();
        let terminal = dna::encode_kmer(&sequence[sequence.len() - k..]).unwrap();
        let competitor_node = dna::successor(terminal, k, dna::enc_base(competitor).unwrap());
        solid.insert(canonical_kmer_code(competitor_node, k), 2);

        let (completed, added) =
            canonical_dominant_terminal_completion(&sequence, &solid, k).unwrap();
        let mut expected = sequence.clone();
        expected.extend_from_slice(&suffix);
        assert_eq!(added, 37);
        assert_eq!(completed, expected);
        assert_eq!(
            unsupported_prefix_quartet(b"CG"),
            vec![
                b"ACG".to_vec(),
                b"CCG".to_vec(),
                b"GCG".to_vec(),
                b"TCG".to_vec()
            ]
        );
    }

    #[test]
    fn singleton_tip_terminal_variant_reaches_a_supported_dead_end() {
        fn pseudo_bases(mut state: u64, len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state
                        .wrapping_mul(2_862_933_555_777_941_757)
                        .wrapping_add(3_037_000_493);
                    b"ACGT"[((state >> 33) & 3) as usize]
                })
                .collect()
        }

        let sequence = pseudo_bases(41, 60);
        let suffix = pseudo_bases(43, 7);
        let k = 25;
        let mut solid = HashMap::<u64, u32>::new();
        let mut singletons = HashSet::<u64>::new();
        let mut node = dna::encode_kmer(&sequence[sequence.len() - k..]).unwrap();
        for (index, &base) in suffix.iter().enumerate() {
            node = dna::successor(node, k, dna::enc_base(base).unwrap());
            let canonical = canonical_kmer_code(node, k);
            if index == 0 {
                singletons.insert(canonical);
            } else {
                solid.insert(canonical, 8);
            }
        }

        let variants = canonical_singleton_tip_terminal_variants(&sequence, &solid, &singletons, k);
        let mut expected = sequence.clone();
        expected.extend_from_slice(&suffix);
        assert_eq!(variants.len(), 1);
        assert_eq!(variants[0].seq, expected);
        assert!(!variants[0].prefix);
        assert_eq!(variants[0].added_bases, suffix.len());
    }

    #[test]
    fn selected_singleton_tip_variant_is_appended_without_replacing_parent() {
        let sequence = b"ACGTTGCACTGATCGTACCATGGCATAGCTTACGGA".to_vec();
        let suffix = b"TCA";
        let k = 9;
        let mut solid = HashMap::<u64, u32>::new();
        let mut singletons = HashSet::<u64>::new();
        let mut node = dna::encode_kmer(&sequence[sequence.len() - k..]).unwrap();
        for (index, &base) in suffix.iter().enumerate() {
            node = dna::successor(node, k, dna::enc_base(base).unwrap());
            let canonical = canonical_kmer_code(node, k);
            if index == 0 {
                singletons.insert(canonical);
            } else {
                solid.insert(canonical, 8);
            }
        }
        let parent = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_proper_mate_selected=1 \
                     proper_mate_fractional_support=30000000 \
                     proper_mate_source_path=MinTx_c0_g1_i1+"
                .to_string(),
            seq: sequence.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };

        let (records, added, redundant_filtered, source1_short_added, source2_added) =
            append_selected_proper_mate_singleton_tip_variants(
                vec![parent.clone()],
                &[],
                &[],
                &solid,
                &singletons,
                k,
            );

        assert_eq!(added, 1);
        assert_eq!(redundant_filtered, 0);
        assert_eq!(source1_short_added, 0);
        assert_eq!(source2_added, 0);
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].seq, parent.seq);
        let mut expected = sequence;
        expected.extend_from_slice(suffix);
        assert_eq!(records[1].seq, expected);
        assert!(records[1]
            .header
            .contains("component_spanning_singleton_tip_terminal_extension=1"));
        assert!(records[1]
            .header
            .contains("proper_mate_fractional_support=30000000"));

        let mut container = parent.clone();
        container.name = "MinTx_c0_g1_i2".to_string();
        container.header = container.name.clone();
        container.seq = expected;
        container.isoform = 2;
        let (contained, added, redundant_filtered, source1_short_added, source2_added) =
            append_selected_proper_mate_singleton_tip_variants(
                vec![parent, container],
                &[],
                &[],
                &solid,
                &singletons,
                k,
            );
        assert_eq!(added, 0);
        assert_eq!(redundant_filtered, 1);
        assert_eq!(source1_short_added, 0);
        assert_eq!(source2_added, 0);
        assert_eq!(contained.len(), 2);
    }

    #[test]
    fn second_order_singleton_rejoin_requires_a_unique_retained_cross_group_path() {
        fn pseudo_bases(mut state: u64, len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state
                        .wrapping_mul(2_862_933_555_777_941_757)
                        .wrapping_add(3_037_000_493);
                    b"ACGT"[((state >> 33) & 3) as usize]
                })
                .collect()
        }

        let k = 25;
        let source_seq = pseudo_bases(101, 120);
        let mut extension = pseudo_bases(103, 60);
        extension.extend_from_slice(&source_seq);
        extension.extend_from_slice(&pseudo_bases(107, 60));
        let target = pseudo_bases(109, k);
        let mut container = source_seq.clone();
        container.extend_from_slice(&target);
        container.extend_from_slice(&pseudo_bases(113, 600));
        let mut bridge = pseudo_bases(127, 10);
        bridge.extend_from_slice(&target);

        let mut solid = HashMap::<u64, u32>::new();
        let mut singletons = HashSet::<u64>::new();
        let mut node = dna::encode_kmer(&extension[extension.len() - k..]).unwrap();
        for (index, &base) in bridge.iter().enumerate() {
            node = dna::successor(node, k, dna::enc_base(base).unwrap());
            let canonical = canonical_kmer_code(node, k);
            if index < 23 {
                singletons.insert(canonical);
            } else {
                solid.insert(canonical, 8);
            }
        }
        let (observed_bridge, singleton_edges) = unique_second_order_singleton_bridge(
            &extension,
            &container[source_seq.len()..],
            &solid,
            &singletons,
            k,
        )
        .expect("unique bridge reaches the retained container remainder");
        assert_eq!(observed_bridge, bridge);
        assert_eq!(singleton_edges, 23);

        let source = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1".to_string(),
            seq: source_seq.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let foreign = Record {
            name: "MinTx_c0_g2_i1".to_string(),
            header: "MinTx_c0_g2_i1".to_string(),
            seq: pseudo_bases(131, 140),
            gene: "MinTx_c0_g2".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let candidates = [
            ComponentSpanningPath {
                component: "MinTx_c0".to_string(),
                seq: extension.clone(),
                members: vec![format!("{}+", source.name)],
            },
            ComponentSpanningPath {
                component: "MinTx_c0".to_string(),
                seq: container.clone(),
                members: vec![format!("{}+", source.name), format!("{}+", foreign.name)],
            },
        ];
        let support = [
            ProperMateSupport {
                raw: 4,
                unique: 0,
                fractional: 1_000_000,
            },
            ProperMateSupport {
                raw: 64,
                unique: 0,
                fractional: 32_000_000,
            },
        ];
        let genes = [Some(source.gene.clone()), Some(source.gene.clone())];
        let retained = Record {
            name: "MinTx_c0_g9_i1".to_string(),
            header: "MinTx_c0_g9_i1 component_spanning_cross_group_rescue=1 candidate_index=2"
                .to_string(),
            seq: container,
            gene: "MinTx_c0_g9".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let sources = [source.clone(), foreign];
        let (rejoins, extension_candidates, eligible_pairs) =
            collect_component_spanning_proper_mate_second_order_singleton_rejoins(
                &[retained.clone()],
                &candidates,
                &support,
                &genes,
                &sources,
                &solid,
                &singletons,
                k,
            );
        assert_eq!(extension_candidates, 1);
        assert_eq!(eligible_pairs, 1);
        assert_eq!(rejoins.len(), 1);
        assert_eq!(rejoins[0].extension_candidate, 0);
        assert_eq!(rejoins[0].container_candidate, 1);
        assert_eq!(rejoins[0].bridge_edges, bridge.len());
        assert_eq!(rejoins[0].singleton_edges, 23);

        let (records, added, redundant_filtered) =
            append_component_spanning_proper_mate_second_order_singleton_rejoins(
                vec![retained],
                &rejoins,
            );
        assert_eq!(added, 1);
        assert_eq!(redundant_filtered, 0);
        assert_eq!(records.len(), 2);
        assert!(records[1]
            .header
            .contains("component_spanning_proper_mate_second_order_singleton_rejoin=1"));
        assert!(records[1]
            .header
            .contains("extension_candidate_index=0 container_candidate_index=1"));

        let mut branched_singletons = singletons.clone();
        let start = dna::encode_kmer(&extension[extension.len() - k..]).unwrap();
        let desired = dna::enc_base(bridge[0]).unwrap();
        for base in 0..4_u64 {
            if base == desired {
                continue;
            }
            let alternative = dna::successor(start, k, base);
            let canonical = canonical_kmer_code(alternative, k);
            if !branched_singletons.contains(&canonical) && !solid.contains_key(&canonical) {
                branched_singletons.insert(canonical);
                break;
            }
        }
        assert!(unique_second_order_singleton_bridge(
            &extension,
            &candidates[1].seq[source_seq.len()..],
            &solid,
            &branched_singletons,
            k,
        )
        .is_none());

        let mut foreign_sources = sources;
        foreign_sources[0].gene = "MinTx_c0_g8".to_string();
        let (foreign_rejoins, extension_candidates, eligible_pairs) =
            collect_component_spanning_proper_mate_second_order_singleton_rejoins(
                &records[..1],
                &candidates,
                &support,
                &genes,
                &foreign_sources,
                &solid,
                &singletons,
                k,
            );
        assert!(foreign_rejoins.is_empty());
        assert_eq!(extension_candidates, 0);
        assert_eq!(eligible_pairs, 0);
    }

    #[test]
    fn final_candidate_terminal_replacement_extends_one_longest_foreign_free_record() {
        fn pseudo_bases(mut state: u64, len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state
                        .wrapping_mul(2_862_933_555_777_941_757)
                        .wrapping_add(3_037_000_493);
                    b"ACGT"[((state >> 33) & 3) as usize]
                })
                .collect()
        }

        let parent = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 retained=1".to_string(),
            seq: pseudo_bases(211, 800),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let sibling = Record {
            name: "MinTx_c0_g1_i2".to_string(),
            header: "MinTx_c0_g1_i2".to_string(),
            seq: pseudo_bases(223, 600),
            gene: parent.gene.clone(),
            component: parent.component.clone(),
            isoform: 2,
        };
        let foreign = Record {
            name: "MinTx_c0_g2_i1".to_string(),
            header: "MinTx_c0_g2_i1".to_string(),
            seq: pseudo_bases(227, 500),
            gene: "MinTx_c0_g2".to_string(),
            component: parent.component.clone(),
            isoform: 1,
        };
        let terminal_candidate = |seed: u64, prefix: usize, suffix: usize, member: &str| {
            let mut seq = pseudo_bases(seed, prefix);
            seq.extend_from_slice(&parent.seq);
            seq.extend_from_slice(&pseudo_bases(seed + 1, suffix));
            ComponentSpanningPath {
                component: parent.component.clone(),
                seq,
                members: vec![format!("{member}+")],
            }
        };
        let candidates = [
            terminal_candidate(229, 95, 5, &parent.name),
            terminal_candidate(233, 120, 5, &parent.name),
            terminal_candidate(239, 150, 5, &foreign.name),
            terminal_candidate(241, 30, 30, &parent.name),
            {
                let mut seq = pseudo_bases(251, 120);
                seq.extend_from_slice(&sibling.seq);
                ComponentSpanningPath {
                    component: parent.component.clone(),
                    seq,
                    members: vec![format!("{}+", sibling.name)],
                }
            },
            terminal_candidate(257, 180, 5, "MinTx_c0_read_unitig999"),
        ];
        let support = [
            ProperMateSupport {
                raw: 32,
                unique: 2,
                fractional: 20_000_000,
            },
            ProperMateSupport {
                raw: 16,
                unique: 0,
                fractional: 5_000_000,
            },
            ProperMateSupport {
                raw: 128,
                unique: 32,
                fractional: 100_000_000,
            },
            ProperMateSupport {
                raw: 64,
                unique: 4,
                fractional: 40_000_000,
            },
            ProperMateSupport {
                raw: 64,
                unique: 4,
                fractional: 40_000_000,
            },
            ProperMateSupport {
                raw: 256,
                unique: 64,
                fractional: 200_000_000,
            },
        ];
        let genes = vec![Some(parent.gene.clone()); candidates.len()];
        let expected = candidates[1].seq.clone();
        let (records, eligible, replaced, redundant, prefix_bases, suffix_bases) =
            replace_final_candidate_terminal_containers(
                vec![parent.clone(), sibling.clone()],
                &candidates,
                &support,
                &genes,
                &[parent.clone(), sibling.clone(), foreign],
            );
        assert_eq!(eligible, 2);
        assert_eq!(replaced, 1);
        assert_eq!(redundant, 0);
        assert_eq!(prefix_bases, 120);
        assert_eq!(suffix_bases, 5);
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].seq, expected);
        assert_eq!(records[1].seq, sibling.seq);
        assert!(contains(&records[0].seq, &parent.seq));
        assert!(records[0]
            .header
            .contains("component_spanning_final_candidate_terminal_replacement=1"));
        assert!(records[0]
            .header
            .contains("terminal_replacement_candidate_index=2"));
    }

    #[test]
    fn final_incumbent_read_overhang_extends_only_a_longest_native_record() {
        let incumbent = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1 selection_source=incumbent"
                .to_string(),
            seq: vec![b'A'; 200],
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let sibling = Record {
            name: "MinTx_c0_g1_i2".to_string(),
            header: "MinTx_c0_g1_i2 component_spanning_selected=1 selection_source=incumbent"
                .to_string(),
            seq: vec![b'A'; 190],
            gene: incumbent.gene.clone(),
            component: incumbent.component.clone(),
            isoform: 2,
        };
        let synthetic = Record {
            name: "MinTx_c0_g2_i1".to_string(),
            header: "MinTx_c0_g2_i1 component_spanning_proper_mate_selected=1".to_string(),
            seq: vec![b'A'; 200],
            gene: "MinTx_c0_g2".to_string(),
            component: incumbent.component.clone(),
            isoform: 1,
        };
        let short = Record {
            name: "MinTx_c0_g3_i1".to_string(),
            header: "MinTx_c0_g3_i1 component_spanning_selected=1 selection_source=incumbent"
                .to_string(),
            seq: vec![b'A'; 199],
            gene: "MinTx_c0_g3".to_string(),
            component: incumbent.component.clone(),
            isoform: 1,
        };
        let mut prefix_read = vec![b'C'; 10];
        prefix_read.extend_from_slice(&vec![b'A'; 140]);
        let mut suffix_read = vec![b'A'; 140];
        suffix_read.extend_from_slice(&vec![b'G'; 10]);
        let mut chained_prefix_read = vec![b'T'; 10];
        chained_prefix_read.extend_from_slice(&vec![b'C'; 10]);
        chained_prefix_read.extend_from_slice(&vec![b'A'; 130]);
        let path = std::env::temp_dir().join(format!(
            "mintx-final-read-overhang-{}-{}.fa",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .expect("clock follows Unix epoch")
                .as_nanos()
        ));
        std::fs::write(
            &path,
            format!(
                ">prefix\n{}\n>suffix\n{}\n>chained_prefix\n{}\n",
                String::from_utf8_lossy(&prefix_read),
                String::from_utf8_lossy(&suffix_read),
                String::from_utf8_lossy(&chained_prefix_read),
            ),
        )
        .expect("write terminal-overhang reads");
        let k = 3;
        let mut solid = HashMap::<u64, u32>::new();
        for read in [&prefix_read, &suffix_read, &chained_prefix_read] {
            for window in read.windows(k) {
                let encoded = dna::encode_kmer(window).expect("test read is DNA");
                solid.insert(canonical_kmer_code(encoded, k), 2);
            }
        }
        let original = vec![incumbent, sibling, synthetic, short];
        let FinalReadOverhangExtensionResult {
            records,
            eligible_records,
            extended_records,
            prefix_bases,
            suffix_bases,
            scan_passes,
            short_eligible_records,
            short_mate_activated_records,
            ..
        } = extend_final_incumbent_read_overhangs(
            original.clone(),
            &path,
            None,
            false,
            false,
            150,
            k,
            &solid,
            CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ITERATIONS,
            false,
            false,
        )
        .expect("extend final incumbent");
        std::fs::remove_file(path).expect("remove terminal-overhang reads");
        assert_eq!(eligible_records, 1);
        assert_eq!(extended_records, 1);
        assert_eq!(prefix_bases, 20);
        assert_eq!(suffix_bases, 10);
        assert_eq!(scan_passes, 3);
        assert_eq!(short_eligible_records, 0);
        assert_eq!(short_mate_activated_records, 0);
        assert_eq!(records.len(), original.len());
        assert_eq!(&records[0].seq[..10], vec![b'T'; 10]);
        assert_eq!(&records[0].seq[10..20], vec![b'C'; 10]);
        assert_eq!(&records[0].seq[records[0].seq.len() - 10..], vec![b'G'; 10]);
        assert_eq!(records[0].seq.len(), 230);
        assert!(records[0]
            .header
            .contains("component_spanning_final_incumbent_read_overhang=1"));
        assert!(records[0].header.contains("read_overhang_iterations=2"));
        for index in 1..records.len() {
            assert_eq!(records[index].seq, original[index].seq);
        }
    }

    #[test]
    fn final_incumbent_read_overhang_extends_a_reverse_oriented_record() {
        let mut state = 0x7a31_5d09_u32;
        let full = (0..210)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let record = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1 selection_source=incumbent"
                .to_string(),
            seq: dna::revcomp(&full[10..]),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let read = full[..150].to_vec();
        let path = std::env::temp_dir().join(format!(
            "mintx-reverse-final-read-overhang-{}-{}.fa",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .expect("clock follows Unix epoch")
                .as_nanos()
        ));
        std::fs::write(
            &path,
            format!(">read\n{}\n", String::from_utf8_lossy(&read)),
        )
        .expect("write reverse terminal-overhang read");
        let k = 9;
        let mut solid = HashMap::<u64, u32>::new();
        for window in read.windows(k) {
            let encoded = dna::encode_kmer(window).expect("test read is DNA");
            solid.insert(canonical_kmer_code(encoded, k), 2);
        }

        let result = extend_final_incumbent_read_overhangs(
            vec![record],
            &path,
            None,
            false,
            false,
            150,
            k,
            &solid,
            1,
            false,
            false,
        )
        .expect("extend reverse final incumbent");
        std::fs::remove_file(path).expect("remove reverse terminal-overhang read");

        assert_eq!(result.extended_records, 1);
        assert_eq!(result.prefix_bases, 0);
        assert_eq!(result.suffix_bases, 10);
        assert_eq!(result.records[0].seq, dna::revcomp(&full));
    }

    #[test]
    fn long_final_incumbent_can_chain_past_the_conservative_added_base_cap() {
        let mut state = 0x5a17_91d3_u32;
        let full = (0..720)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let record = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1 selection_source=incumbent"
                .to_string(),
            seq: full[120..].to_vec(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let reads = [90, 60, 30, 0]
            .into_iter()
            .map(|start| full[start..start + 150].to_vec())
            .collect::<Vec<_>>();
        let path = std::env::temp_dir().join(format!(
            "mintx-long-read-overhang-{}-{}.fa",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .expect("clock follows Unix epoch")
                .as_nanos()
        ));
        let fasta = reads
            .iter()
            .enumerate()
            .map(|(index, read)| format!(">read{}\n{}\n", index + 1, String::from_utf8_lossy(read)))
            .collect::<String>();
        std::fs::write(&path, fasta).expect("write long-overhang reads");
        let k = 9;
        let mut solid = HashMap::<u64, u32>::new();
        for read in &reads {
            for window in read.windows(k) {
                let encoded = dna::encode_kmer(window).expect("test read is DNA");
                solid.insert(canonical_kmer_code(encoded, k), 2);
            }
        }

        let conservative = extend_final_incumbent_read_overhangs(
            vec![record.clone()],
            &path,
            None,
            false,
            false,
            150,
            k,
            &solid,
            CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ITERATIONS,
            false,
            false,
        )
        .expect("apply conservative long-incumbent cap");
        let extended = extend_final_incumbent_read_overhangs(
            vec![record],
            &path,
            None,
            false,
            false,
            150,
            k,
            &solid,
            CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ITERATIONS,
            false,
            true,
        )
        .expect("extend long incumbent beyond conservative cap");
        std::fs::remove_file(path).expect("remove long-overhang reads");

        assert_eq!(conservative.records[0].seq, full[30..]);
        assert_eq!(conservative.prefix_bases, 90);
        assert_eq!(conservative.long_eligible_records, 0);
        assert_eq!(conservative.long_chain_records, 0);
        assert_eq!(extended.records[0].seq, full);
        assert_eq!(extended.prefix_bases, 120);
        assert_eq!(extended.long_eligible_records, 1);
        assert_eq!(extended.long_chain_records, 1);
        assert_eq!(extended.long_chain_extra_prefix_bases, 20);
        assert_eq!(extended.long_chain_extra_suffix_bases, 0);
        assert!(extended.records[0]
            .header
            .contains("read_overhang_long_chain=1"));
    }

    #[test]
    fn final_read_overhang_rejects_an_evenly_conflicting_branch() {
        let candidates = HashMap::from([
            (
                b"AAA".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 0,
                },
            ),
            (
                b"CCC".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 0,
                },
            ),
        ]);
        assert!(choose_final_read_overhang_extension(&candidates, false)
            .0
            .is_empty());
        let corroborated = HashMap::from([
            (
                b"AAA".to_vec(),
                FinalReadOverhangEvidence {
                    support: 2,
                    mate_source_support: 1,
                },
            ),
            (
                b"AA".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 0,
                },
            ),
        ]);
        assert_eq!(
            choose_final_read_overhang_extension(&corroborated, false),
            (b"AAA".to_vec(), 1)
        );
    }

    #[test]
    fn final_read_overhang_trims_a_single_read_distal_tail() {
        let candidates = HashMap::from([
            (
                b"AACCGG".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"AACC".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"AA".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 0,
                },
            ),
        ]);
        let longest = best_final_long_prefix_phased_overhang_extension(&candidates, false)
            .expect("choose longest compatible extension");
        assert_eq!(longest.extension, b"AACCGG");
        let corroborated =
            corroborate_final_read_overhang_distal_tail(&candidates, longest, false, 2)
                .expect("trim to two-read distal support");
        assert_eq!(corroborated.extension, b"AACC");
        assert_eq!(corroborated.raw_support, 1);
        assert_eq!(corroborated.support, 3);
        assert_eq!(corroborated.mate_source_support, 2);
    }

    #[test]
    fn final_long_prefix_phased_overhang_uses_side_specific_support_and_mate_gates() {
        let single = HashMap::from([(
            b"ACG".to_vec(),
            FinalReadOverhangEvidence {
                support: 1,
                mate_source_support: 1,
            },
        )]);
        assert_eq!(
            choose_final_long_prefix_phased_overhang_extension(&single, true),
            b"ACG"
        );
        assert!(choose_final_long_prefix_phased_overhang_extension(&single, false).is_empty());

        let nested_suffix = HashMap::from([
            (
                b"ACG".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"AC".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 0,
                },
            ),
        ]);
        assert_eq!(
            choose_final_long_prefix_phased_overhang_extension(&nested_suffix, false),
            b"ACG"
        );

        let supported_shorter_suffix = HashMap::from([
            (
                b"ATT".to_vec(),
                FinalReadOverhangEvidence {
                    support: 2,
                    mate_source_support: 2,
                },
            ),
            (
                b"ATTT".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
        ]);
        assert_eq!(
            choose_final_long_prefix_phased_overhang_extension(&supported_shorter_suffix, false),
            b"ATT"
        );

        let conflicting_suffix = HashMap::from([
            (
                b"AAA".to_vec(),
                FinalReadOverhangEvidence {
                    support: 2,
                    mate_source_support: 1,
                },
            ),
            (
                b"CCC".to_vec(),
                FinalReadOverhangEvidence {
                    support: 2,
                    mate_source_support: 1,
                },
            ),
        ]);
        assert!(
            choose_final_long_prefix_phased_overhang_extension(&conflicting_suffix, false)
                .is_empty()
        );
    }

    #[test]
    fn final_selected_two_sided_phased_overhang_requires_both_corroborated_short_sides() {
        let prefix = HashMap::from([
            (
                b"ACGTAC".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"CGTAC".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"GTAC".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
        ]);
        let suffix = HashMap::from([(
            b"TT".to_vec(),
            FinalReadOverhangEvidence {
                support: 2,
                mate_source_support: 2,
            },
        )]);
        let (selected_prefix, selected_suffix) =
            choose_final_selected_two_sided_phased_overhangs(&prefix, &suffix)
                .expect("corroborated short sides pass");
        assert_eq!(selected_prefix.extension, b"ACGTAC");
        assert_eq!(selected_prefix.raw_support, 1);
        assert_eq!(selected_prefix.support, 3);
        assert_eq!(selected_suffix.extension, b"TT");
        assert_eq!(selected_suffix.raw_support, 2);

        let weak_prefix = HashMap::from([
            (
                b"ACGTAC".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"CGTAC".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
        ]);
        assert!(choose_final_selected_two_sided_phased_overhangs(&weak_prefix, &suffix).is_none());

        let nested_singleton_suffix = HashMap::from([
            (
                b"TT".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"T".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
        ]);
        assert!(choose_final_selected_two_sided_phased_overhangs(
            &prefix,
            &nested_singleton_suffix,
        )
        .is_none());

        let long_prefix = HashMap::from([
            (
                b"AACCGGTTAACCGG".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"ACCGGTTAACCGG".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"CCGGTTAACCGG".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
        ]);
        assert!(choose_final_selected_two_sided_phased_overhangs(&long_prefix, &suffix).is_none());
    }

    #[test]
    fn final_selected_strong_phased_overhang_accepts_one_short_supported_side() {
        let suffix = HashMap::from([(
            b"TT".to_vec(),
            FinalReadOverhangEvidence {
                support: 2,
                mate_source_support: 2,
            },
        )]);
        let (prefix, suffix) = choose_final_selected_strong_phased_overhangs(None, Some(&suffix))
            .expect("one strongly supported side passes");
        assert!(prefix.is_none());
        let suffix = suffix.expect("suffix choice");
        assert_eq!(suffix.extension, b"TT");
        assert_eq!(suffix.raw_support, 2);

        let nested_singletons = HashMap::from([
            (
                b"TT".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"T".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
        ]);
        assert!(
            choose_final_selected_strong_phased_overhangs(None, Some(&nested_singletons),)
                .is_none()
        );

        let long = HashMap::from([(
            b"AACCGGTTAACCGGTT".to_vec(),
            FinalReadOverhangEvidence {
                support: 2,
                mate_source_support: 2,
            },
        )]);
        assert!(choose_final_selected_strong_phased_overhangs(None, Some(&long)).is_none());
    }

    #[test]
    fn final_transformed_nested_phased_overhang_requires_three_compatible_observations() {
        let nested = HashMap::from([
            (
                b"TTT".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"TT".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"T".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
        ]);
        assert!(choose_final_selected_strong_phased_overhangs(None, Some(&nested)).is_none());
        let (prefix, suffix) =
            choose_final_transformed_nested_phased_overhangs(None, Some(&nested))
                .expect("three compatible transformed observations pass");
        assert!(prefix.is_none());
        let suffix = suffix.expect("nested suffix choice");
        assert_eq!(suffix.extension, b"TTT");
        assert_eq!(suffix.raw_support, 1);
        assert_eq!(suffix.support, 3);

        let weak = HashMap::from([
            (
                b"TT".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
            (
                b"T".to_vec(),
                FinalReadOverhangEvidence {
                    support: 1,
                    mate_source_support: 1,
                },
            ),
        ]);
        assert!(choose_final_transformed_nested_phased_overhangs(None, Some(&weak)).is_none());

        let too_long = HashMap::from([(
            b"AACCGGTTAACCGGTT".to_vec(),
            FinalReadOverhangEvidence {
                support: 3,
                mate_source_support: 1,
            },
        )]);
        assert!(choose_final_transformed_nested_phased_overhangs(None, Some(&too_long)).is_none());
    }

    #[test]
    fn final_long_prefix_phased_overhang_replaces_only_marked_records_in_place() {
        let mut state = 0x51c7_9a2d_u32;
        let source = (0..200)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let marked = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1 \
                     selection_source=incumbent \
                     component_spanning_final_incumbent_long_prefix_replacement=1"
                .to_string(),
            seq: source.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let unmarked = Record {
            name: "MinTx_c1_g1_i1".to_string(),
            header: "MinTx_c1_g1_i1 component_spanning_selected=1 selection_source=incumbent"
                .to_string(),
            seq: dna::revcomp(&source),
            gene: "MinTx_c1_g1".to_string(),
            component: "MinTx_c1".to_string(),
            isoform: 1,
        };
        let extension = b"TGCA";
        let mut long_read = source[source.len() - 50..].to_vec();
        long_read.extend_from_slice(extension);
        let mut nested_read = source[source.len() - 50..].to_vec();
        nested_read.extend_from_slice(&extension[..2]);
        let mate = source[20..80].to_vec();
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("clock follows Unix epoch")
            .as_nanos();
        let left = std::env::temp_dir().join(format!(
            "mintx-long-prefix-phased-left-{}-{nonce}.fa",
            std::process::id()
        ));
        let right = std::env::temp_dir().join(format!(
            "mintx-long-prefix-phased-right-{}-{nonce}.fa",
            std::process::id()
        ));
        std::fs::write(
            &left,
            format!(
                ">long\n{}\n>nested\n{}\n",
                String::from_utf8_lossy(&long_read),
                String::from_utf8_lossy(&nested_read),
            ),
        )
        .expect("write phased overhang reads");
        std::fs::write(
            &right,
            format!(
                ">long_mate\n{}\n>nested_mate\n{}\n",
                String::from_utf8_lossy(&mate),
                String::from_utf8_lossy(&mate),
            ),
        )
        .expect("write phased overhang mates");

        let result = extend_final_long_prefix_phased_overhangs(
            vec![marked, unmarked.clone()],
            &left,
            Some(&right),
            false,
            false,
            9,
        )
        .expect("extend marked long-prefix record");
        std::fs::remove_file(left).expect("remove phased overhang reads");
        std::fs::remove_file(right).expect("remove phased overhang mates");

        assert_eq!(result.eligible_records, 1);
        assert_eq!(result.candidate_sides, 1);
        assert_eq!(result.replaced_records, 1);
        assert_eq!(result.redundant_filtered_records, 0);
        assert_eq!(result.prefix_bases, 0);
        assert_eq!(result.suffix_bases, extension.len());
        assert_eq!(result.records.len(), 2);
        assert_eq!(&result.records[0].seq[..source.len()], source);
        assert_eq!(&result.records[0].seq[source.len()..], extension);
        assert!(result.records[0]
            .header
            .contains("component_spanning_final_long_prefix_phased_overhang=1"));
        assert_eq!(result.records[1].seq, unmarked.seq);
    }

    #[test]
    fn final_same_provenance_near_containment_union_completes_complementary_tips() {
        let mut state = 0x6d91_42ab_u32;
        let core = (0..120)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let incumbent_seq = [core.as_slice(), b"T"].concat();
        let complementary_seq = dna::revcomp(&[b"A", core.as_slice()].concat());
        let incumbent = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1".to_string(),
            seq: incumbent_seq,
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let complementary = Record {
            name: "MinTx_c0_g1_i2".to_string(),
            header: "MinTx_c0_g1_i2 component_spanning_proper_mate_selected=1 \
                     proper_mate_source_path=MinTx_c0_g1_i1-"
                .to_string(),
            seq: complementary_seq,
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 2,
        };

        let (records, stats) = append_final_same_provenance_near_containment_unions(vec![
            incumbent.clone(),
            complementary.clone(),
        ]);
        assert_eq!(stats.candidate_records, 1);
        assert_eq!(stats.added_records, 1);
        assert_eq!(stats.novel_bases, 1);
        assert_eq!(records.len(), 3);
        assert_eq!(
            canonical_sequence(&records[2].seq),
            canonical_sequence(&[b"A", core.as_slice(), b"T"].concat())
        );
        assert_eq!(records[2].name, "MinTx_c0_g1_i3");
        assert!(records[2]
            .header
            .contains("component_spanning_final_same_provenance_near_containment_union=1"));

        let mut unrelated = complementary;
        unrelated.header = "MinTx_c0_g1_i2 component_spanning_selected=1".to_string();
        let (records, stats) =
            append_final_same_provenance_near_containment_unions(vec![incumbent, unrelated]);
        assert_eq!(stats.candidate_records, 0);
        assert_eq!(stats.added_records, 0);
        assert_eq!(records.len(), 2);
    }

    #[test]
    fn final_cross_isoform_internal_completion_appends_dominant_path() {
        let make_sequence = |mut state: u32| {
            (0..2_000)
                .map(|_| {
                    state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    b"ACGT"[((state >> 30) & 3) as usize]
                })
                .collect::<Vec<_>>()
        };
        let source_seq = make_sequence(0x319a_45c7);
        let incumbent_seq = make_sequence(0x82d4_1e69);
        let candidate_seq = [b"ACGTACGT".as_slice(), &incumbent_seq, b"TTGCAACGTA"].concat();
        let source = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1".to_string(),
            seq: source_seq,
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let incumbent = Record {
            name: "MinTx_c0_g1_i2".to_string(),
            header: "MinTx_c0_g1_i2".to_string(),
            seq: incumbent_seq,
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 2,
        };
        let candidate = ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: candidate_seq.clone(),
            members: vec![
                "MinTx_c0_read_unitig1+".to_string(),
                "MinTx_c0_g1_i1+".to_string(),
                "MinTx_c0_bridge1-".to_string(),
                "MinTx_c0_read_unitig2+".to_string(),
            ],
        };
        let support = ProperMateSupport {
            raw: 50,
            unique: 0,
            fractional: 10_000_000,
        };
        let (records, stats) = append_final_cross_isoform_internal_completions(
            vec![source.clone(), incumbent.clone()],
            &[candidate],
            &[support],
            &[Some("MinTx_c0_g1".to_string())],
            &[source, incumbent],
            25,
        );
        assert_eq!(stats.structural_candidates, 1);
        assert_eq!(stats.family_dominated_candidates, 0);
        assert_eq!(stats.eligible_candidates, 1);
        assert_eq!(stats.added_records, 1);
        assert_eq!(stats.added_bases, 18);
        assert_eq!(records.len(), 3);
        assert_eq!(records[2].name, "MinTx_c0_g1_i3");
        assert_eq!(records[2].seq, candidate_seq);
        assert!(records[2]
            .header
            .contains("component_spanning_final_cross_isoform_internal_completion=1"));
        assert!(records[2]
            .header
            .contains("internal_completion_incumbent_record=MinTx_c0_g1_i2"));
    }

    #[test]
    fn final_cross_isoform_internal_completion_rejects_dominated_bridge() {
        let make_sequence = |mut state: u32| {
            (0..2_000)
                .map(|_| {
                    state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    b"ACGT"[((state >> 30) & 3) as usize]
                })
                .collect::<Vec<_>>()
        };
        let source_seq = make_sequence(0x164b_c2a1);
        let incumbent_seq = make_sequence(0x7f04_3d9e);
        let source = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1".to_string(),
            seq: source_seq.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let incumbent = Record {
            name: "MinTx_c0_g1_i2".to_string(),
            header: "MinTx_c0_g1_i2".to_string(),
            seq: incumbent_seq.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 2,
        };
        let members = |bridge: &str| {
            vec![
                "MinTx_c0_read_unitig1+".to_string(),
                "MinTx_c0_g1_i1+".to_string(),
                bridge.to_string(),
                "MinTx_c0_read_unitig2+".to_string(),
            ]
        };
        let dominant_source_extension = ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: [b"ACGTACGT".as_slice(), &source_seq, b"TTGCAACGTA"].concat(),
            members: members("MinTx_c0_bridge1-"),
        };
        let dominated_cross_isoform = ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: [b"ACGTACGT".as_slice(), &incumbent_seq, b"TTGCAACGTA"].concat(),
            members: members("MinTx_c0_bridge2-"),
        };
        let (records, stats) = append_final_cross_isoform_internal_completions(
            vec![source.clone(), incumbent.clone()],
            &[dominant_source_extension, dominated_cross_isoform],
            &[
                ProperMateSupport {
                    raw: 51,
                    unique: 0,
                    fractional: 10_100_000,
                },
                ProperMateSupport {
                    raw: 50,
                    unique: 0,
                    fractional: 10_000_000,
                },
            ],
            &[
                Some("MinTx_c0_g1".to_string()),
                Some("MinTx_c0_g1".to_string()),
            ],
            &[source, incumbent],
            25,
        );
        assert_eq!(stats.structural_candidates, 2);
        assert_eq!(stats.family_dominated_candidates, 1);
        assert_eq!(stats.eligible_candidates, 0);
        assert_eq!(stats.added_records, 0);
        assert_eq!(records.len(), 2);
    }

    #[test]
    fn final_cross_source_nested_internal_completion_requires_independent_support() {
        let mut state = 0x41c7_9e2d_u32;
        let target_seq = (0..2_700)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let incumbent_seq = target_seq[300..2_350].to_vec();
        let mut source_seq = target_seq[100..2_600].to_vec();
        source_seq[1_000] = if source_seq[1_000] == b'A' {
            b'C'
        } else {
            b'A'
        };
        let source = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1".to_string(),
            seq: source_seq,
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let incumbent = Record {
            name: "MinTx_c0_g1_i2".to_string(),
            header: "MinTx_c0_g1_i2".to_string(),
            seq: incumbent_seq.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 2,
        };
        let target_source = Record {
            name: "MinTx_c0_g1_i4".to_string(),
            header: "MinTx_c0_g1_i4".to_string(),
            seq: target_seq.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 4,
        };
        let target = ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: target_seq.clone(),
            members: vec![
                "MinTx_c0_read_unitig1+".to_string(),
                "MinTx_c0_g1_i4+".to_string(),
                "MinTx_c0_bridge1-".to_string(),
                "MinTx_c0_read_unitig2+".to_string(),
            ],
        };
        let corroborator = ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: target_seq[15..].to_vec(),
            members: vec![
                "MinTx_c0_read_unitig3+".to_string(),
                "MinTx_c0_g1_i1+".to_string(),
                "MinTx_c0_bridge2-".to_string(),
                "MinTx_c0_bridge3+".to_string(),
                "MinTx_c0_read_unitig4+".to_string(),
            ],
        };
        let final_records = vec![source.clone(), incumbent.clone()];
        let sources = vec![source, incumbent.clone(), target_source];
        let candidate_genes = vec![
            Some("MinTx_c0_g1".to_string()),
            Some("MinTx_c0_g1".to_string()),
        ];
        let strong_support = ProperMateSupport {
            raw: 100,
            unique: 0,
            fractional: 20_000_000,
        };
        let candidates = vec![target, corroborator];

        let (completed, stats) = replace_final_cross_source_nested_internal_completions(
            final_records.clone(),
            &candidates,
            &[strong_support, strong_support],
            &candidate_genes,
            &sources,
            150,
            25,
        );
        assert_eq!(stats.structural_candidates, 1);
        assert_eq!(stats.corroborated_candidates, 1);
        assert_eq!(stats.replaced_records, 1);
        assert_eq!(stats.added_bases, 650);
        assert_eq!(completed.len(), 2);
        assert_eq!(completed[1].name, "MinTx_c0_g1_i2");
        assert_eq!(completed[1].seq, target_seq);
        assert!(completed[1]
            .header
            .contains("component_spanning_final_cross_source_nested_internal_completion=1"));

        let (rejected, stats) = replace_final_cross_source_nested_internal_completions(
            final_records,
            &candidates,
            &[
                strong_support,
                ProperMateSupport {
                    raw: 99,
                    unique: 0,
                    fractional: 19_999_999,
                },
            ],
            &candidate_genes,
            &sources,
            150,
            25,
        );
        assert_eq!(stats.structural_candidates, 1);
        assert_eq!(stats.corroborated_candidates, 0);
        assert_eq!(stats.replaced_records, 0);
        assert_eq!(rejected[1].seq, incumbent_seq);
    }

    #[test]
    fn final_bridge_rectangle_completion_requires_both_edge_pair_classes() {
        let mut state = 0x5d21_a907_u32;
        let target_seq = (0..3_200)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let incumbent_seq = target_seq[500..1_700].to_vec();
        let mut first_adjacent_seq = target_seq.clone();
        let mut second_adjacent_seq = target_seq.clone();
        let mut opposite_seq = target_seq.clone();
        for (sequence, position) in [
            (&mut first_adjacent_seq, 100),
            (&mut second_adjacent_seq, 200),
            (&mut opposite_seq, 300),
        ] {
            sequence[position] = if sequence[position] == b'A' {
                b'C'
            } else {
                b'A'
            };
        }
        let record = |name: &str, seq: Vec<u8>, isoform: usize| Record {
            name: name.to_string(),
            header: name.to_string(),
            seq,
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform,
        };
        let final_records = vec![
            record("MinTx_c0_g1_i2", incumbent_seq, 2),
            record("MinTx_c0_g1_i3", first_adjacent_seq.clone(), 3),
            record("MinTx_c0_g1_i4", second_adjacent_seq.clone(), 4),
            record("MinTx_c0_g1_i5", opposite_seq.clone(), 5),
        ];
        let source = record("MinTx_c0_g1_i1", b"TGCATGCA".to_vec(), 1);
        let path = |seq: Vec<u8>, first_bridge: &str, second_bridge: &str| ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq,
            members: vec![
                "MinTx_c0_read_unitig1+".to_string(),
                "MinTx_c0_g1_i1+".to_string(),
                first_bridge.to_string(),
                second_bridge.to_string(),
                "MinTx_c0_read_unitig2+".to_string(),
            ],
        };
        let candidates = vec![
            path(target_seq.clone(), "MinTx_c0_bridge1+", "MinTx_c0_bridge3+"),
            path(first_adjacent_seq, "MinTx_c0_bridge2+", "MinTx_c0_bridge3+"),
            path(
                second_adjacent_seq,
                "MinTx_c0_bridge1+",
                "MinTx_c0_bridge4+",
            ),
            path(opposite_seq, "MinTx_c0_bridge2+", "MinTx_c0_bridge4+"),
        ];
        let supports = [
            ProperMateSupport {
                raw: 100,
                unique: 0,
                fractional: 9_100_000,
            },
            ProperMateSupport {
                raw: 110,
                unique: 0,
                fractional: 10_000_000,
            },
            ProperMateSupport {
                raw: 105,
                unique: 0,
                fractional: 9_500_000,
            },
            ProperMateSupport {
                raw: 108,
                unique: 0,
                fractional: 9_800_000,
            },
        ];
        let candidate_genes = vec![Some("MinTx_c0_g1".to_string()); 4];
        let classes = vec![
            ProperMateEquivalenceClass {
                candidates: vec![0, 1],
                count: 10,
            },
            ProperMateEquivalenceClass {
                candidates: vec![0, 2],
                count: 11,
            },
            ProperMateEquivalenceClass {
                candidates: vec![0, 1, 2, 3],
                count: 80,
            },
        ];

        let (completed, stats) = append_final_bridge_rectangle_completions(
            final_records.clone(),
            &candidates,
            &supports,
            &classes,
            &candidate_genes,
            std::slice::from_ref(&source),
            25,
        );
        assert_eq!(stats.structural_families, 1);
        assert_eq!(stats.complete_rectangles, 1);
        assert_eq!(stats.missing_cell_candidates, 1);
        assert_eq!(stats.corroborated_candidates, 1);
        assert_eq!(stats.added_records, 1);
        assert_eq!(stats.added_bases, 2_000);
        assert_eq!(completed.len(), 5);
        assert_eq!(completed[4].name, "MinTx_c0_g1_i6");
        assert_eq!(completed[4].seq, target_seq);
        assert!(completed[4]
            .header
            .contains("component_spanning_final_bridge_rectangle_completion=1"));

        let weak_classes = vec![
            ProperMateEquivalenceClass {
                candidates: vec![0, 1],
                count: 9,
            },
            ProperMateEquivalenceClass {
                candidates: vec![0, 2],
                count: 11,
            },
        ];
        let (rejected, stats) = append_final_bridge_rectangle_completions(
            final_records,
            &candidates,
            &supports,
            &weak_classes,
            &candidate_genes,
            &[source],
            25,
        );
        assert_eq!(stats.corroborated_candidates, 0);
        assert_eq!(stats.added_records, 0);
        assert_eq!(rejected.len(), 4);
    }

    #[test]
    fn final_missing_gene_rectangle_completion_requires_both_short_cell_edges() {
        let record = |name: &str, gene: &str, seq: &[u8]| Record {
            name: name.to_string(),
            header: name.to_string(),
            seq: seq.to_vec(),
            gene: gene.to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let final_records = vec![record("MinTx_c0_g2_i1", "MinTx_c0_g2", b"TTTT")];
        let source = record("MinTx_c0_g1_i1", "MinTx_c0_g1", b"AAAA");
        let path = |seq: &[u8], members: &[&str]| ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: seq.to_vec(),
            members: members.iter().map(|member| member.to_string()).collect(),
        };
        let target_members = [
            "MinTx_c0_read_unitig1+",
            "MinTx_c0_bridge1+",
            "MinTx_c0_read_unitig2+",
            "MinTx_c0_g1_i1+",
            "MinTx_c0_bridge2+",
            "MinTx_c0_read_unitig3+",
        ];
        let candidates = vec![
            path(b"CCCCCCCC", &target_members),
            path(
                b"CCCCCCCCA",
                &[
                    "MinTx_c0_read_unitig1+",
                    "MinTx_c0_bridge3+",
                    "MinTx_c0_bridge4+",
                    "MinTx_c0_read_unitig2+",
                    "MinTx_c0_g1_i1+",
                    "MinTx_c0_bridge2+",
                    "MinTx_c0_read_unitig3+",
                ],
            ),
            path(
                b"CCCCCCCCG",
                &[
                    "MinTx_c0_read_unitig1+",
                    "MinTx_c0_bridge1+",
                    "MinTx_c0_read_unitig2+",
                    "MinTx_c0_g1_i1+",
                    "MinTx_c0_bridge5+",
                    "MinTx_c0_bridge6+",
                    "MinTx_c0_read_unitig3+",
                ],
            ),
            path(
                b"CCCCCCCCT",
                &[
                    "MinTx_c0_read_unitig1+",
                    "MinTx_c0_bridge3+",
                    "MinTx_c0_bridge4+",
                    "MinTx_c0_read_unitig2+",
                    "MinTx_c0_g1_i1+",
                    "MinTx_c0_bridge5+",
                    "MinTx_c0_bridge6+",
                    "MinTx_c0_read_unitig3+",
                ],
            ),
        ];
        let supports = vec![
            ProperMateSupport {
                raw: 50,
                unique: 0,
                fractional: 5_000_000,
            };
            4
        ];
        let candidate_genes = vec![Some("MinTx_c0_g1".to_string()); 4];
        let classes = vec![
            ProperMateEquivalenceClass {
                candidates: vec![0, 1],
                count: 10,
            },
            ProperMateEquivalenceClass {
                candidates: vec![0, 2],
                count: 11,
            },
        ];

        let (completed, stats) = append_final_missing_gene_rectangle_completions(
            final_records.clone(),
            &candidates,
            &supports,
            &classes,
            &candidate_genes,
            std::slice::from_ref(&source),
        );
        assert_eq!(stats.structural_groups, 1);
        assert_eq!(stats.complete_rectangles, 1);
        assert_eq!(stats.one_source_candidates, 1);
        assert_eq!(stats.corroborated_candidates, 1);
        assert_eq!(stats.added_records, 1);
        assert_eq!(stats.added_bases, 8);
        assert_eq!(completed.len(), 2);
        assert_eq!(completed[1].name, "MinTx_c0_g1_i1");
        assert_eq!(completed[1].seq, b"CCCCCCCC");
        assert!(completed[1]
            .header
            .contains("component_spanning_final_missing_gene_rectangle_completion=1"));

        let weak_classes = vec![
            ProperMateEquivalenceClass {
                candidates: vec![0, 1],
                count: 9,
            },
            ProperMateEquivalenceClass {
                candidates: vec![0, 2],
                count: 11,
            },
        ];
        let (rejected, stats) = append_final_missing_gene_rectangle_completions(
            final_records,
            &candidates,
            &supports,
            &weak_classes,
            &candidate_genes,
            &[source],
        );
        assert_eq!(stats.corroborated_candidates, 0);
        assert_eq!(stats.added_records, 0);
        assert_eq!(rejected.len(), 1);
    }

    #[test]
    fn final_foreign_split_rectangle_completion_restores_balanced_all_missing_family() {
        let record = |name: &str, gene: &str, seq: Vec<u8>, isoform: usize| Record {
            name: name.to_string(),
            header: name.to_string(),
            seq,
            gene: gene.to_string(),
            component: "MinTx_c0".to_string(),
            isoform,
        };
        let source = record("MinTx_c0_g2_i1", "MinTx_c0_g2", vec![b'A'; 500], 1);
        let final_records = vec![
            source.clone(),
            record("MinTx_c0_g1_i1", "MinTx_c0_g1", vec![b'C'; 800], 1),
            record("MinTx_c0_g1_i2", "MinTx_c0_g1", vec![b'G'; 800], 2),
        ];
        let mut state = 0x2917_5bcd_u32;
        let base = (0..3_000)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let mut sequences = vec![base.clone(); 4];
        for (index, sequence) in sequences.iter_mut().enumerate() {
            sequence[100 + index] = if sequence[100 + index] == b'A' {
                b'C'
            } else {
                b'A'
            };
        }
        let path = |seq: Vec<u8>, first_bridge: &str, second_bridge: &str| ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq,
            members: vec![
                "MinTx_c0_read_unitig1+".to_string(),
                "MinTx_c0_g2_i1+".to_string(),
                first_bridge.to_string(),
                second_bridge.to_string(),
                "MinTx_c0_read_unitig2+".to_string(),
            ],
        };
        let candidates = vec![
            path(
                sequences[0].clone(),
                "MinTx_c0_bridge1+",
                "MinTx_c0_bridge3+",
            ),
            path(
                sequences[1].clone(),
                "MinTx_c0_bridge2+",
                "MinTx_c0_bridge3+",
            ),
            path(
                sequences[2].clone(),
                "MinTx_c0_bridge1+",
                "MinTx_c0_bridge4+",
            ),
            path(
                sequences[3].clone(),
                "MinTx_c0_bridge2+",
                "MinTx_c0_bridge4+",
            ),
        ];
        let supports = vec![
            ProperMateSupport {
                raw: 150,
                unique: 0,
                fractional: 14_000_000,
            },
            ProperMateSupport {
                raw: 160,
                unique: 0,
                fractional: 16_000_000,
            },
            ProperMateSupport {
                raw: 155,
                unique: 0,
                fractional: 15_000_000,
            },
            ProperMateSupport {
                raw: 158,
                unique: 0,
                fractional: 15_500_000,
            },
        ];
        let candidate_genes = vec![Some("MinTx_c0_g1".to_string()); 4];
        let classes = vec![
            ProperMateEquivalenceClass {
                candidates: vec![0, 1],
                count: 7,
            },
            ProperMateEquivalenceClass {
                candidates: vec![0, 2],
                count: 7,
            },
            ProperMateEquivalenceClass {
                candidates: vec![1, 3],
                count: 7,
            },
            ProperMateEquivalenceClass {
                candidates: vec![2, 3],
                count: 7,
            },
        ];

        let (completed, stats) = append_final_foreign_split_rectangle_completions(
            final_records.clone(),
            &candidates,
            &supports,
            &classes,
            &candidate_genes,
            std::slice::from_ref(&source),
            25,
        );
        assert_eq!(stats.complete_rectangles, 1);
        assert_eq!(stats.retained_source_families, 1);
        assert_eq!(stats.all_missing_families, 1);
        assert_eq!(stats.corroborated_candidates, 4);
        assert_eq!(stats.added_records, 4);
        assert_eq!(completed.len(), 7);
        assert_eq!(completed[3].name, "MinTx_c0_g1_i3");
        assert_eq!(completed[6].name, "MinTx_c0_g1_i6");
        assert!(completed[3]
            .header
            .contains("foreign_split_rectangle_mode=all-missing"));

        let mut weak_classes = classes;
        weak_classes[0].count = 5;
        let (rejected, stats) = append_final_foreign_split_rectangle_completions(
            final_records,
            &candidates,
            &supports,
            &weak_classes,
            &candidate_genes,
            &[source],
            25,
        );
        assert_eq!(stats.all_missing_families, 0);
        assert_eq!(stats.added_records, 0);
        assert_eq!(rejected.len(), 3);
    }

    #[test]
    fn final_foreign_split_rectangle_single_missing_rejects_two_incumbents() {
        let record = |name: &str, gene: &str, seq: Vec<u8>, isoform: usize| Record {
            name: name.to_string(),
            header: name.to_string(),
            seq,
            gene: gene.to_string(),
            component: "MinTx_c0".to_string(),
            isoform,
        };
        let source = record("MinTx_c0_g2_i1", "MinTx_c0_g2", vec![b'A'; 500], 1);
        let mut state = 0xc417_209d_u32;
        let target = (0..3_200)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let mut first_adjacent = target.clone();
        let mut second_adjacent = target.clone();
        let mut opposite = target.clone();
        for (sequence, position) in [
            (&mut first_adjacent, 100),
            (&mut second_adjacent, 200),
            (&mut opposite, 300),
        ] {
            sequence[position] = if sequence[position] == b'A' {
                b'C'
            } else {
                b'A'
            };
        }
        let incumbent = target[800..2_000].to_vec();
        let final_records = vec![
            source.clone(),
            record("MinTx_c0_g1_i1", "MinTx_c0_g1", incumbent, 1),
            record("MinTx_c0_g1_i2", "MinTx_c0_g1", first_adjacent.clone(), 2),
            record("MinTx_c0_g1_i3", "MinTx_c0_g1", second_adjacent.clone(), 3),
            record("MinTx_c0_g1_i4", "MinTx_c0_g1", opposite.clone(), 4),
        ];
        let path = |seq: Vec<u8>, first_bridge: &str, second_bridge: &str| ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq,
            members: vec![
                "MinTx_c0_read_unitig1+".to_string(),
                "MinTx_c0_g2_i1+".to_string(),
                first_bridge.to_string(),
                second_bridge.to_string(),
                "MinTx_c0_read_unitig2+".to_string(),
            ],
        };
        let candidates = vec![
            path(target.clone(), "MinTx_c0_bridge1+", "MinTx_c0_bridge3+"),
            path(first_adjacent, "MinTx_c0_bridge2+", "MinTx_c0_bridge3+"),
            path(second_adjacent, "MinTx_c0_bridge1+", "MinTx_c0_bridge4+"),
            path(opposite, "MinTx_c0_bridge2+", "MinTx_c0_bridge4+"),
        ];
        let supports = vec![
            ProperMateSupport {
                raw: 150,
                unique: 0,
                fractional: 15_000_000,
            },
            ProperMateSupport {
                raw: 160,
                unique: 0,
                fractional: 16_000_000,
            },
            ProperMateSupport {
                raw: 155,
                unique: 0,
                fractional: 15_500_000,
            },
            ProperMateSupport {
                raw: 158,
                unique: 0,
                fractional: 15_800_000,
            },
        ];
        let candidate_genes = vec![Some("MinTx_c0_g1".to_string()); 4];
        let classes = vec![
            ProperMateEquivalenceClass {
                candidates: vec![0, 1],
                count: 10,
            },
            ProperMateEquivalenceClass {
                candidates: vec![0, 2],
                count: 11,
            },
        ];

        let (completed, stats) = append_final_foreign_split_rectangle_completions(
            final_records.clone(),
            &candidates,
            &supports,
            &classes,
            &candidate_genes,
            std::slice::from_ref(&source),
            25,
        );
        assert_eq!(stats.single_missing_candidates, 1);
        assert_eq!(stats.corroborated_candidates, 1);
        assert_eq!(stats.added_records, 1);
        assert_eq!(completed.len(), 6);
        assert_eq!(completed[5].name, "MinTx_c0_g1_i5");
        assert!(completed[5]
            .header
            .contains("foreign_split_rectangle_mode=single-missing"));

        let mut two_incumbents = final_records;
        two_incumbents.push(record(
            "MinTx_c0_g1_i5",
            "MinTx_c0_g1",
            target[200..1_300].to_vec(),
            5,
        ));
        let (rejected, stats) = append_final_foreign_split_rectangle_completions(
            two_incumbents,
            &candidates,
            &supports,
            &classes,
            &candidate_genes,
            &[source],
            25,
        );
        assert_eq!(stats.corroborated_candidates, 0);
        assert_eq!(stats.added_records, 0);
        assert_eq!(rejected.len(), 6);
    }

    #[test]
    fn final_foreign_family_leader_completion_appends_unique_pareto_winner() {
        let record = |name: &str, gene: &str, seq: Vec<u8>, isoform: usize| Record {
            name: name.to_string(),
            header: name.to_string(),
            seq,
            gene: gene.to_string(),
            component: "MinTx_c0".to_string(),
            isoform,
        };
        let target = record("MinTx_c0_g1_i1", "MinTx_c0_g1", vec![b'C'; 200], 1);
        let foreign = record("MinTx_c0_g2_i1", "MinTx_c0_g2", vec![b'A'; 300], 1);
        let final_records = vec![target.clone(), foreign.clone()];
        let mut leader_seq = vec![b'C'; 200];
        leader_seq.extend_from_slice(&[b'T'; 1_000]);
        leader_seq.extend_from_slice(&[b'A'; 300]);
        let mut dominated_seq = vec![b'C'; 200];
        dominated_seq.extend_from_slice(&[b'T'; 900]);
        dominated_seq.extend_from_slice(&[b'A'; 300]);
        let path = |seq: Vec<u8>| ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq,
            members: vec![
                "MinTx_c0_g1_i1+".to_string(),
                "MinTx_c0_bridge1+".to_string(),
                "MinTx_c0_g2_i1+".to_string(),
                "MinTx_c0_read_unitig1+".to_string(),
            ],
        };
        let candidates = vec![path(leader_seq.clone()), path(dominated_seq)];
        let supports = vec![
            ProperMateSupport {
                raw: 127,
                unique: 0,
                fractional: 19_000_000,
            },
            ProperMateSupport {
                raw: 126,
                unique: 0,
                fractional: 18_000_000,
            },
        ];
        let candidate_genes = vec![Some("MinTx_c0_g1".to_string()); 2];

        let (completed, stats) = append_final_foreign_family_leader_completions(
            final_records,
            &candidates,
            &supports,
            &candidate_genes,
            &[target, foreign],
        );
        assert_eq!(stats.structural_candidates, 2);
        assert_eq!(stats.families, 1);
        assert_eq!(stats.unique_pareto_leaders, 1);
        assert_eq!(stats.retained_source_leaders, 1);
        assert_eq!(stats.corroborated_candidates, 1);
        assert_eq!(stats.added_records, 1);
        assert_eq!(completed.len(), 3);
        assert_eq!(completed[2].name, "MinTx_c0_g1_i2");
        assert_eq!(completed[2].seq, leader_seq);
        assert!(completed[2]
            .header
            .contains("component_spanning_final_foreign_family_leader_completion=1"));
    }

    #[test]
    fn final_foreign_family_leader_completion_rejects_tied_maxima() {
        let record = |name: &str, gene: &str, seq: Vec<u8>, isoform: usize| Record {
            name: name.to_string(),
            header: name.to_string(),
            seq,
            gene: gene.to_string(),
            component: "MinTx_c0".to_string(),
            isoform,
        };
        let target = record("MinTx_c0_g1_i1", "MinTx_c0_g1", vec![b'C'; 200], 1);
        let foreign = record("MinTx_c0_g2_i1", "MinTx_c0_g2", vec![b'A'; 300], 1);
        let final_records = vec![target.clone(), foreign.clone()];
        let mut first = vec![b'C'; 200];
        first.extend_from_slice(&[b'T'; 1_000]);
        first.extend_from_slice(&[b'A'; 300]);
        let mut second = first.clone();
        second[700] = b'G';
        let path = |seq: Vec<u8>| ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq,
            members: vec![
                "MinTx_c0_g1_i1+".to_string(),
                "MinTx_c0_bridge1+".to_string(),
                "MinTx_c0_g2_i1+".to_string(),
                "MinTx_c0_read_unitig1+".to_string(),
            ],
        };
        let candidates = vec![path(first), path(second)];
        let supports = vec![
            ProperMateSupport {
                raw: 127,
                unique: 0,
                fractional: 19_000_000,
            };
            2
        ];
        let candidate_genes = vec![Some("MinTx_c0_g1".to_string()); 2];

        let (completed, stats) = append_final_foreign_family_leader_completions(
            final_records,
            &candidates,
            &supports,
            &candidate_genes,
            &[target, foreign],
        );
        assert_eq!(stats.structural_candidates, 2);
        assert_eq!(stats.families, 1);
        assert_eq!(stats.unique_pareto_leaders, 0);
        assert_eq!(stats.added_records, 0);
        assert_eq!(completed.len(), 2);
    }

    #[test]
    fn final_selected_two_sided_phased_overhang_replaces_selected_record_in_place() {
        let mut state = 0x8e31_4b7d_u32;
        let source = (0..200)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let selected = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1 selection_source=incumbent"
                .to_string(),
            seq: source.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let prefix = b"ACGTAC";
        let suffix = b"TT";
        let mut reads = Vec::<Vec<u8>>::new();
        for extension in [prefix.as_slice(), &prefix[1..], &prefix[2..]] {
            let mut read = extension.to_vec();
            read.extend_from_slice(&source[..50]);
            reads.push(read);
        }
        for _ in 0..2 {
            let mut read = source[source.len() - 50..].to_vec();
            read.extend_from_slice(suffix);
            reads.push(read);
        }
        let mate = &source[70..130];
        let mut left_text = String::new();
        let mut right_text = String::new();
        for (index, read) in reads.iter().enumerate() {
            left_text.push_str(&format!(
                ">read{index}\n{}\n",
                String::from_utf8_lossy(read)
            ));
            right_text.push_str(&format!(
                ">mate{index}\n{}\n",
                String::from_utf8_lossy(mate)
            ));
        }
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("clock follows Unix epoch")
            .as_nanos();
        let left = std::env::temp_dir().join(format!(
            "mintx-selected-two-sided-left-{}-{nonce}.fa",
            std::process::id()
        ));
        let right = std::env::temp_dir().join(format!(
            "mintx-selected-two-sided-right-{}-{nonce}.fa",
            std::process::id()
        ));
        std::fs::write(&left, left_text).expect("write selected two-sided overhang reads");
        std::fs::write(&right, right_text).expect("write selected two-sided overhang mates");

        let result = extend_final_long_prefix_phased_overhangs(
            vec![selected],
            &left,
            Some(&right),
            false,
            false,
            9,
        )
        .expect("extend selected record from both terminal sides");
        std::fs::remove_file(left).expect("remove selected two-sided overhang reads");
        std::fs::remove_file(right).expect("remove selected two-sided overhang mates");

        assert_eq!(result.eligible_records, 0);
        assert_eq!(result.replaced_records, 0);
        assert_eq!(result.selected_two_sided_eligible_records, 1);
        assert_eq!(result.selected_two_sided_candidate_records, 1);
        assert_eq!(result.selected_two_sided_replaced_records, 1);
        assert_eq!(result.selected_two_sided_redundant_filtered_records, 0);
        assert_eq!(result.selected_two_sided_prefix_bases, prefix.len());
        assert_eq!(result.selected_two_sided_suffix_bases, suffix.len());
        assert_eq!(result.selected_strong_candidate_records, 0);
        assert_eq!(
            result.records[0].seq,
            [prefix.as_slice(), source.as_slice(), suffix.as_slice()].concat()
        );
        assert!(result.records[0]
            .header
            .contains("component_spanning_final_selected_two_sided_phased_overhang=1"));
    }

    #[test]
    fn final_selected_strong_phased_overhang_replaces_one_supported_side_in_place() {
        let mut state = 0x2f87_6d19_u32;
        let source = (0..200)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let selected = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1 selection_source=incumbent"
                .to_string(),
            seq: source.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let suffix = b"TT";
        let mut read = source[source.len() - 50..].to_vec();
        read.extend_from_slice(suffix);
        let mate = &source[70..130];
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("clock follows Unix epoch")
            .as_nanos();
        let left = std::env::temp_dir().join(format!(
            "mintx-selected-strong-left-{}-{nonce}.fa",
            std::process::id()
        ));
        let right = std::env::temp_dir().join(format!(
            "mintx-selected-strong-right-{}-{nonce}.fa",
            std::process::id()
        ));
        std::fs::write(
            &left,
            format!(
                ">read1\n{}\n>read2\n{}\n",
                String::from_utf8_lossy(&read),
                String::from_utf8_lossy(&read),
            ),
        )
        .expect("write selected strong overhang reads");
        std::fs::write(
            &right,
            format!(
                ">mate1\n{}\n>mate2\n{}\n",
                String::from_utf8_lossy(mate),
                String::from_utf8_lossy(mate),
            ),
        )
        .expect("write selected strong overhang mates");

        let result = extend_final_long_prefix_phased_overhangs(
            vec![selected],
            &left,
            Some(&right),
            false,
            false,
            9,
        )
        .expect("extend one strongly supported terminal side");
        std::fs::remove_file(left).expect("remove selected strong overhang reads");
        std::fs::remove_file(right).expect("remove selected strong overhang mates");

        assert_eq!(result.selected_two_sided_candidate_records, 0);
        assert_eq!(result.selected_strong_candidate_records, 1);
        assert_eq!(result.selected_strong_replaced_records, 1);
        assert_eq!(result.selected_strong_redundant_filtered_records, 0);
        assert_eq!(result.selected_strong_prefix_bases, 0);
        assert_eq!(result.selected_strong_suffix_bases, suffix.len());
        assert_eq!(result.records[0].seq, [source.as_slice(), suffix].concat());
        assert!(result.records[0]
            .header
            .contains("component_spanning_final_selected_strong_phased_overhang=1"));
    }

    #[test]
    fn final_proper_mate_unique_phased_overhang_requires_unique_same_gene_source() {
        let record = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_proper_mate_selected=1 \
                     proper_mate_unique_support=0"
                .to_string(),
            seq: vec![b'A'; 200],
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let foreign_source = Record {
            name: "MinTx_c0_g1_i2".to_string(),
            header: "MinTx_c0_g1_i2 component_spanning_proper_mate_selected=1 \
                     proper_mate_unique_support=1 proper_mate_source_path=MinTx_c0_g2_i1+"
                .to_string(),
            seq: vec![b'C'; 200],
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 2,
        };
        let unused = Path::new("unused-proper-mate-overhang-reads.fa");
        let result = extend_final_long_prefix_phased_overhangs(
            vec![record, foreign_source],
            unused,
            Some(unused),
            false,
            false,
            9,
        )
        .expect("reject nonunique proper-mate record before scanning reads");
        assert_eq!(result.proper_mate_unique_eligible_records, 0);
        assert_eq!(result.proper_mate_unique_candidate_records, 0);
        assert_eq!(result.proper_mate_unique_replaced_records, 0);
    }

    #[test]
    fn final_proper_mate_unique_phased_overhang_extends_a_long_supported_side() {
        let mut state = 0x51a7_2dc3_u32;
        let source = (0..200)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let record = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_proper_mate_selected=1 \
                     proper_mate_support=9 proper_mate_unique_support=1 \
                     proper_mate_source_path=MinTx_c0_g1_i2+"
                .to_string(),
            seq: source.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let suffix = (0..60).map(|index| b"TGCA"[index % 4]).collect::<Vec<_>>();
        let reads = [
            suffix.as_slice(),
            &suffix[..suffix.len() - 1],
            &suffix[..suffix.len() - 2],
        ]
        .into_iter()
        .map(|extension| {
            let mut read = source[source.len() - 50..].to_vec();
            read.extend_from_slice(extension);
            read
        })
        .collect::<Vec<_>>();
        let mate = &source[70..130];
        let mut left_text = String::new();
        let mut right_text = String::new();
        for (index, read) in reads.iter().enumerate() {
            left_text.push_str(&format!(
                ">read{index}\n{}\n",
                String::from_utf8_lossy(read)
            ));
            right_text.push_str(&format!(
                ">mate{index}\n{}\n",
                String::from_utf8_lossy(mate)
            ));
        }
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("clock follows Unix epoch")
            .as_nanos();
        let left = std::env::temp_dir().join(format!(
            "mintx-proper-mate-unique-left-{}-{nonce}.fa",
            std::process::id()
        ));
        let right = std::env::temp_dir().join(format!(
            "mintx-proper-mate-unique-right-{}-{nonce}.fa",
            std::process::id()
        ));
        std::fs::write(&left, left_text).expect("write proper-mate overhang reads");
        std::fs::write(&right, right_text).expect("write proper-mate overhang mates");

        let result = extend_final_long_prefix_phased_overhangs(
            vec![record],
            &left,
            Some(&right),
            false,
            false,
            9,
        )
        .expect("extend uniquely supported proper-mate record");
        std::fs::remove_file(left).expect("remove proper-mate overhang reads");
        std::fs::remove_file(right).expect("remove proper-mate overhang mates");

        assert_eq!(result.proper_mate_unique_eligible_records, 1);
        assert_eq!(result.proper_mate_unique_candidate_records, 1);
        assert_eq!(result.proper_mate_unique_replaced_records, 1);
        assert_eq!(result.proper_mate_unique_redundant_filtered_records, 0);
        assert_eq!(result.proper_mate_unique_prefix_bases, 0);
        assert_eq!(result.proper_mate_unique_suffix_bases, suffix.len() - 1);
        assert_eq!(
            result.records[0].seq,
            [source.as_slice(), &suffix[..suffix.len() - 1]].concat()
        );
        assert!(result.records[0]
            .header
            .contains("component_spanning_final_proper_mate_unique_phased_overhang=1"));
        assert!(
            result.records[0]
                .header
                .contains("proper_mate_unique_overhang_suffix_raw_support=1"),
            "{}",
            result.records[0].header
        );
    }

    #[test]
    fn final_transformed_nested_phased_overhang_replaces_transformed_record_in_place() {
        let mut state = 0x9b31_75ad_u32;
        let source = (0..200)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let transformed = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1 \
                     selection_source=incumbent \
                     component_spanning_final_incumbent_short_opposite_tip_replacement=1"
                .to_string(),
            seq: source.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let suffix = b"TTT";
        let reads = [suffix.as_slice(), &suffix[1..], &suffix[2..]]
            .into_iter()
            .map(|extension| {
                let mut read = source[source.len() - 50..].to_vec();
                read.extend_from_slice(extension);
                read
            })
            .collect::<Vec<_>>();
        let mate = &source[70..130];
        let mut left_text = String::new();
        let mut right_text = String::new();
        for (index, read) in reads.iter().enumerate() {
            left_text.push_str(&format!(
                ">read{index}\n{}\n",
                String::from_utf8_lossy(read)
            ));
            right_text.push_str(&format!(
                ">mate{index}\n{}\n",
                String::from_utf8_lossy(mate)
            ));
        }
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("clock follows Unix epoch")
            .as_nanos();
        let left = std::env::temp_dir().join(format!(
            "mintx-transformed-nested-left-{}-{nonce}.fa",
            std::process::id()
        ));
        let right = std::env::temp_dir().join(format!(
            "mintx-transformed-nested-right-{}-{nonce}.fa",
            std::process::id()
        ));
        std::fs::write(&left, left_text).expect("write transformed nested overhang reads");
        std::fs::write(&right, right_text).expect("write transformed nested overhang mates");

        let result = extend_final_long_prefix_phased_overhangs(
            vec![transformed],
            &left,
            Some(&right),
            false,
            false,
            9,
        )
        .expect("extend transformed record from nested observations");
        std::fs::remove_file(left).expect("remove transformed nested overhang reads");
        std::fs::remove_file(right).expect("remove transformed nested overhang mates");

        assert_eq!(result.selected_two_sided_candidate_records, 0);
        assert_eq!(result.selected_strong_candidate_records, 0);
        assert_eq!(result.transformed_nested_eligible_records, 1);
        assert_eq!(result.transformed_nested_candidate_records, 1);
        assert_eq!(result.transformed_nested_replaced_records, 1);
        assert_eq!(result.transformed_nested_redundant_filtered_records, 0);
        assert_eq!(result.transformed_nested_prefix_bases, 0);
        assert_eq!(result.transformed_nested_suffix_bases, suffix.len());
        assert_eq!(result.transformed_nested_scan_passes, 2);
        assert_eq!(result.transformed_nested_second_round_candidate_records, 0);
        assert_eq!(result.transformed_nested_second_round_replaced_records, 0);
        assert_eq!(result.records[0].seq, [source.as_slice(), suffix].concat());
        assert!(result.records[0]
            .header
            .contains("component_spanning_final_transformed_nested_phased_overhang=1"));
    }

    #[test]
    fn final_transformed_nested_phased_overhang_chains_a_second_supported_round() {
        let mut state = 0x631d_8ba7_u32;
        let source = (0..200)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[((state >> 30) & 3) as usize]
            })
            .collect::<Vec<_>>();
        let transformed = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1 \
                     selection_source=incumbent \
                     component_spanning_final_incumbent_short_opposite_tip_replacement=1"
                .to_string(),
            seq: source.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let first_extension = b"GGA";
        let second_extension = b"TTC";
        let mut updated = source.clone();
        updated.extend_from_slice(first_extension);
        let first_reads = [
            first_extension.as_slice(),
            &first_extension[..2],
            &first_extension[..1],
        ]
        .into_iter()
        .map(|extension| {
            let mut read = source[source.len() - 50..].to_vec();
            read.extend_from_slice(extension);
            read
        });
        let second_reads = [
            second_extension.as_slice(),
            &second_extension[..2],
            &second_extension[..1],
        ]
        .into_iter()
        .map(|extension| {
            let mut read = updated[updated.len() - 50..].to_vec();
            read.extend_from_slice(extension);
            read
        });
        let reads = first_reads.chain(second_reads).collect::<Vec<_>>();
        let mate = &source[70..130];
        let mut left_text = String::new();
        let mut right_text = String::new();
        for (index, read) in reads.iter().enumerate() {
            left_text.push_str(&format!(
                ">read{index}\n{}\n",
                String::from_utf8_lossy(read)
            ));
            right_text.push_str(&format!(
                ">mate{index}\n{}\n",
                String::from_utf8_lossy(mate)
            ));
        }
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("clock follows Unix epoch")
            .as_nanos();
        let left = std::env::temp_dir().join(format!(
            "mintx-transformed-chain-left-{}-{nonce}.fa",
            std::process::id()
        ));
        let right = std::env::temp_dir().join(format!(
            "mintx-transformed-chain-right-{}-{nonce}.fa",
            std::process::id()
        ));
        std::fs::write(&left, left_text).expect("write transformed chain reads");
        std::fs::write(&right, right_text).expect("write transformed chain mates");

        let result = extend_final_long_prefix_phased_overhangs(
            vec![transformed],
            &left,
            Some(&right),
            false,
            false,
            9,
        )
        .expect("chain two transformed nested overhang rounds");
        std::fs::remove_file(left).expect("remove transformed chain reads");
        std::fs::remove_file(right).expect("remove transformed chain mates");

        assert_eq!(result.transformed_nested_candidate_records, 1);
        assert_eq!(result.transformed_nested_replaced_records, 1);
        assert_eq!(
            result.transformed_nested_suffix_bases,
            first_extension.len()
        );
        assert_eq!(result.transformed_nested_scan_passes, 2);
        assert_eq!(result.transformed_nested_second_round_candidate_records, 1);
        assert_eq!(result.transformed_nested_second_round_replaced_records, 1);
        assert_eq!(
            result.transformed_nested_second_round_redundant_filtered_records,
            0
        );
        assert_eq!(result.transformed_nested_second_round_prefix_bases, 0);
        assert_eq!(
            result.transformed_nested_second_round_suffix_bases,
            second_extension.len()
        );
        assert_eq!(
            result.records[0].seq,
            [
                source.as_slice(),
                first_extension.as_slice(),
                second_extension.as_slice(),
            ]
            .concat()
        );
        assert!(result.records[0]
            .header
            .contains("transformed_nested_overhang_round=2"));
    }

    #[test]
    fn short_final_incumbent_requires_mate_source_kmer_before_extension() {
        let short_record = |gene: &str, base: u8| Record {
            name: format!("{gene}_i1"),
            header: format!("{gene}_i1 component_spanning_selected=1 selection_source=incumbent"),
            seq: vec![base; 80],
            gene: gene.to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let safe = short_record("MinTx_c0_g1", b'A');
        let unsupported = short_record("MinTx_c0_g2", b'G');
        let mut safe_overhang = vec![b'A'; 70];
        safe_overhang.extend_from_slice(&[b'C'; 10]);
        let mut unsupported_overhang = vec![b'G'; 70];
        unsupported_overhang.extend_from_slice(&[b'T'; 10]);
        let source_mate = vec![b'A'; 40];
        let unrelated_mate = vec![b'A'; 40];
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .expect("clock follows Unix epoch")
            .as_nanos();
        let left = std::env::temp_dir().join(format!(
            "mintx-short-mate-overhang-left-{}-{nonce}.fa",
            std::process::id()
        ));
        let right = std::env::temp_dir().join(format!(
            "mintx-short-mate-overhang-right-{}-{nonce}.fa",
            std::process::id()
        ));
        std::fs::write(
            &left,
            format!(
                ">safe\n{}\n>unsupported\n{}\n",
                String::from_utf8_lossy(&safe_overhang),
                String::from_utf8_lossy(&unsupported_overhang),
            ),
        )
        .expect("write short-overhang reads");
        std::fs::write(
            &right,
            format!(
                ">safe_mate\n{}\n>unsupported_mate\n{}\n",
                String::from_utf8_lossy(&source_mate),
                String::from_utf8_lossy(&unrelated_mate),
            ),
        )
        .expect("write short-overhang mates");
        let k = 9;
        let mut solid = HashMap::<u64, u32>::new();
        for read in [&safe_overhang, &unsupported_overhang] {
            for window in read.windows(k) {
                let encoded = dna::encode_kmer(window).expect("test read is DNA");
                solid.insert(canonical_kmer_code(encoded, k), 2);
            }
        }
        let original = vec![safe, unsupported];
        let FinalReadOverhangExtensionResult {
            records,
            eligible_records,
            extended_records,
            prefix_bases,
            suffix_bases,
            scan_passes,
            short_eligible_records,
            short_mate_activated_records,
            ..
        } = extend_final_incumbent_read_overhangs(
            original.clone(),
            &left,
            Some(&right),
            false,
            false,
            100,
            k,
            &solid,
            CONTINUOUS_FULL_FINAL_INCUMBENT_READ_OVERHANG_MAX_ITERATIONS,
            true,
            false,
        )
        .expect("extend mate-corroborated short incumbent");
        std::fs::remove_file(left).expect("remove short-overhang reads");
        std::fs::remove_file(right).expect("remove short-overhang mates");
        assert_eq!(eligible_records, 2);
        assert_eq!(extended_records, 1);
        assert_eq!(prefix_bases, 0);
        assert_eq!(suffix_bases, 10);
        assert_eq!(scan_passes, 2);
        assert_eq!(short_eligible_records, 2);
        assert_eq!(short_mate_activated_records, 1);
        assert_eq!(records[0].seq.len(), 90);
        assert_eq!(&records[0].seq[80..], &[b'C'; 10]);
        assert!(records[0]
            .header
            .contains("read_overhang_short_mate_activated=1"));
        assert_eq!(records[1].seq, original[1].seq);
    }

    #[test]
    fn source2_singleton_tip_requires_a_nested_multi_path_ladder() {
        let sequence = b"ACGTTGCACTGATCGTACCATGGCATAGCTTACGGA".to_vec();
        let suffix = b"TCA";
        let k = 9;
        let mut solid = HashMap::<u64, u32>::new();
        let mut singletons = HashSet::<u64>::new();
        let mut node = dna::encode_kmer(&sequence[sequence.len() - k..]).unwrap();
        for (index, &base) in suffix.iter().enumerate() {
            node = dna::successor(node, k, dna::enc_base(base).unwrap());
            let canonical = canonical_kmer_code(node, k);
            if index == 0 {
                singletons.insert(canonical);
            } else {
                solid.insert(canonical, 8);
            }
        }
        let terminal = |source_seq: Vec<u8>| {
            let mut seq = source_seq.clone();
            seq.extend_from_slice(suffix);
            SingletonTipTerminalVariant {
                seq,
                prefix: false,
                added_bases: suffix.len(),
            }
        };
        let target_ladder = ProperMateSingletonTipLadderCandidate {
            candidate_index: 0,
            gene: "MinTx_c0_g1".to_string(),
            source_path: "MinTx_c0_g1_i1+,MinTx_c0_g2_i1+".to_string(),
            support: 30_000_000,
            source_seq: sequence.clone(),
            terminal: terminal(sequence.clone()),
        };
        let same_path_seq = sequence[3..].to_vec();
        let same_path = ProperMateSingletonTipLadderCandidate {
            candidate_index: 1,
            gene: target_ladder.gene.clone(),
            source_path: target_ladder.source_path.clone(),
            support: 30_000_000,
            source_seq: same_path_seq.clone(),
            terminal: terminal(same_path_seq),
        };
        let other_path_seq = sequence[6..].to_vec();
        let other_path = ProperMateSingletonTipLadderCandidate {
            candidate_index: 2,
            gene: target_ladder.gene.clone(),
            source_path: "MinTx_c0_g2_i1-,MinTx_c0_g3_i1-".to_string(),
            support: 30_000_000,
            source_seq: other_path_seq.clone(),
            terminal: terminal(other_path_seq),
        };

        let two_candidates = [target_ladder.clone(), other_path.clone()];
        let insufficient = select_proper_mate_singleton_tip_ladders(&two_candidates, 95, 2, 2);
        assert!(insufficient.is_empty());
        let source1_short = select_proper_mate_singleton_tip_ladders(&two_candidates, 95, 1, 2);
        assert_eq!(source1_short, HashSet::from([0]));

        let ladder = vec![target_ladder.clone(), same_path, other_path];
        let accepted_indices = select_proper_mate_singleton_tip_ladders(&ladder, 95, 2, 2);
        assert_eq!(accepted_indices, HashSet::from([0]));
        let accepted = HashMap::from([(
            target_ladder.candidate_index,
            HashSet::from([canonical_sequence(&target_ladder.terminal.seq)]),
        )]);
        let target = Record {
            name: "MinTx_c0_g1_i7".to_string(),
            header: "MinTx_c0_g1_i7 component_spanning_proper_mate_selected=1 \
                     proper_mate_fractional_support=30000000 \
                     proper_mate_candidate_index=0 \
                     proper_mate_source_path=MinTx_c0_g1_i1+,MinTx_c0_g2_i1+"
                .to_string(),
            seq: sequence.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 7,
        };
        let mut corroborator = target.clone();
        corroborator.name = "MinTx_c0_g1_i8".to_string();
        corroborator.header = corroborator.name.clone();
        corroborator.seq = sequence[3..].to_vec();
        corroborator.isoform = 8;
        let raw_candidates = [
            ComponentSpanningPath {
                component: target.component.clone(),
                seq: sequence.clone(),
                members: vec![format!("{}+", target.name)],
            },
            ComponentSpanningPath {
                component: corroborator.component.clone(),
                seq: corroborator.seq.clone(),
                members: vec![format!("{}+", corroborator.name)],
            },
        ];
        let source1_support = [
            ProperMateSupport {
                raw: 16,
                unique: 15,
                fractional: 16_250_000,
            },
            ProperMateSupport {
                raw: 16,
                unique: 14,
                fractional: 16_000_000,
            },
        ];
        let source1_genes = [Some(target.gene.clone()), Some(target.gene.clone())];
        let source1_sources = [target.clone(), corroborator.clone()];
        let (source1_accepted, candidate_variants, accepted_variants) =
            collect_component_spanning_proper_mate_singleton_tip_source1_short_ladders(
                &raw_candidates,
                &source1_support,
                &source1_genes,
                &source1_sources,
                &solid,
                &singletons,
                k,
            );
        assert_eq!(candidate_variants, 2);
        assert_eq!(accepted_variants, 1);
        assert!(source1_accepted.contains_key(&0));

        let mut foreign_sources = source1_sources.clone();
        for source in &mut foreign_sources {
            source.gene = "MinTx_c0_g9".to_string();
        }
        let (foreign_accepted, candidate_variants, accepted_variants) =
            collect_component_spanning_proper_mate_singleton_tip_source1_short_ladders(
                &raw_candidates,
                &source1_support,
                &source1_genes,
                &foreign_sources,
                &solid,
                &singletons,
                k,
            );
        assert!(foreign_accepted.is_empty());
        assert_eq!(candidate_variants, 0);
        assert_eq!(accepted_variants, 0);

        let source1_short_variants = collect_raw_proper_mate_singleton_tip_ladder_variants(
            &raw_candidates,
            &source1_support,
            &source1_genes,
            &source1_sources,
            &source1_accepted,
            &solid,
            &singletons,
            k,
        );
        assert_eq!(source1_short_variants.len(), 1);
        assert!(source1_short_variants[0]
            .0
            .header
            .contains("component_spanning_proper_mate_source1_short_ladder_candidate=1"));
        assert!(source1_short_variants[0]
            .0
            .header
            .contains("proper_mate_fractional_support=16250000"));
        let source2_variants = collect_selected_proper_mate_singleton_tip_ladder_variants(
            &[target.clone()],
            &accepted,
            &solid,
            &singletons,
            k,
        );
        assert_eq!(source2_variants.len(), 1);
        assert_eq!(source2_variants[0].0.name, target.name);
        let (records, added, redundant_filtered, source1_short_added, source2_added) =
            append_selected_proper_mate_singleton_tip_variants(
                Vec::new(),
                &[],
                &source2_variants,
                &solid,
                &singletons,
                k,
            );
        assert_eq!(added, 1);
        assert_eq!(source1_short_added, 0);
        assert_eq!(source2_added, 1);
        assert_eq!(redundant_filtered, 0);
        assert_eq!(records.len(), 1);
        assert!(records[0]
            .header
            .contains("singleton_tip_source2_nested_ladder=1"));

        let (records, added, redundant_filtered, source1_short_added, source2_added) =
            append_selected_proper_mate_singleton_tip_variants(
                Vec::new(),
                &source1_short_variants,
                &[],
                &solid,
                &singletons,
                k,
            );
        assert_eq!(added, 1);
        assert_eq!(source1_short_added, 1);
        assert_eq!(source2_added, 0);
        assert_eq!(redundant_filtered, 0);
        assert!(records[0]
            .header
            .contains("singleton_tip_source1_short_nested_ladder=1"));
    }

    #[test]
    fn final_incumbent_dominant_terminal_variant_completes_long_solid_tip() {
        fn pseudo_bases(mut state: u64, len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state
                        .wrapping_mul(2_862_933_555_777_941_757)
                        .wrapping_add(3_037_000_493);
                    b"ACGT"[((state >> 33) & 3) as usize]
                })
                .collect()
        }

        let sequence = pseudo_bases(71, 60);
        let suffix = pseudo_bases(73, 80);
        let k = 25;
        let mut solid = HashMap::<u64, u32>::new();
        let mut node = dna::encode_kmer(&sequence[sequence.len() - k..]).unwrap();
        for &base in &suffix {
            node = dna::successor(node, k, dna::enc_base(base).unwrap());
            solid.insert(canonical_kmer_code(node, k), 8);
        }
        let parent = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1 \
                     selection_source=incumbent"
                .to_string(),
            seq: sequence.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };

        let (records, stats) =
            append_final_incumbent_dominant_terminal_variants(vec![parent.clone()], &solid, k);
        assert_eq!(stats.records, 1);
        assert_eq!(stats.redundant_filtered_records, 0);
        assert_eq!(stats.prefix_bases, 0);
        assert_eq!(stats.suffix_bases, suffix.len());
        assert_eq!(stats.long_candidates, 0);
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].seq, parent.seq);
        let mut expected = sequence;
        expected.extend_from_slice(&suffix);
        assert_eq!(records[1].seq, expected);
        assert!(records[1]
            .header
            .contains("component_spanning_final_incumbent_dominant_terminal_extension=1"));
    }

    #[test]
    fn short_opposite_tip_dominant_terminal_replaces_incumbent_one_sided() {
        fn pseudo_bases(mut state: u64, len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state
                        .wrapping_mul(2_862_933_555_777_941_757)
                        .wrapping_add(3_037_000_493);
                    b"ACGT"[((state >> 33) & 3) as usize]
                })
                .collect()
        }

        let k = 25;
        let sequence = pseudo_bases(89, 200);
        let prefix = pseudo_bases(97, 120);
        let opposite_suffix = pseudo_bases(101, 3);
        let mut solid = HashMap::<u64, u32>::new();
        let mut node = dna::encode_kmer(&sequence[..k]).unwrap();
        for &base in prefix.iter().rev() {
            node = dna::predecessor(node, k, dna::enc_base(base).unwrap());
            solid.insert(canonical_kmer_code(node, k), 8);
        }
        node = dna::encode_kmer(&sequence[sequence.len() - k..]).unwrap();
        for &base in &opposite_suffix {
            node = dna::successor(node, k, dna::enc_base(base).unwrap());
            solid.insert(canonical_kmer_code(node, k), 8);
        }
        let parent = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1 \
                     selection_source=incumbent"
                .to_string(),
            seq: sequence.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };

        let (records, stats) =
            replace_final_incumbent_short_opposite_tip_completions(vec![parent], &solid, k);
        assert_eq!(records.len(), 1);
        assert_eq!(stats.candidates, 1);
        assert_eq!(stats.replaced_records, 1);
        assert_eq!(stats.redundant_filtered_records, 0);
        assert_eq!(stats.prefix_bases, prefix.len());
        assert_eq!(stats.suffix_bases, 0);
        let mut expected = prefix;
        expected.extend_from_slice(&sequence);
        assert_eq!(records[0].seq, expected);
        assert_eq!(records[0].name, "MinTx_c0_g1_i1");
        assert!(records[0]
            .header
            .contains("component_spanning_final_incumbent_short_opposite_tip_replacement=1"));
        assert!(records[0]
            .header
            .contains("dominant_terminal_opposite_tip_bases=3"));
    }

    #[test]
    fn short_opposite_tip_dominant_terminal_enforces_relative_bounds() {
        fn pseudo_bases(mut state: u64, len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state
                        .wrapping_mul(2_862_933_555_777_941_757)
                        .wrapping_add(3_037_000_493);
                    b"ACGT"[((state >> 33) & 3) as usize]
                })
                .collect()
        }

        fn add_path(
            sequence: &[u8],
            extension: &[u8],
            prefix: bool,
            k: usize,
            solid: &mut HashMap<u64, u32>,
        ) {
            let terminal = if prefix {
                &sequence[..k]
            } else {
                &sequence[sequence.len() - k..]
            };
            let mut node = dna::encode_kmer(terminal).unwrap();
            let bases = if prefix {
                extension.iter().rev().copied().collect::<Vec<_>>()
            } else {
                extension.to_vec()
            };
            for base in bases {
                node = if prefix {
                    dna::predecessor(node, k, dna::enc_base(base).unwrap())
                } else {
                    dna::successor(node, k, dna::enc_base(base).unwrap())
                };
                solid.insert(canonical_kmer_code(node, k), 8);
            }
        }

        let k = 25;
        let sequence = pseudo_bases(103, 200);
        let prefix = pseudo_bases(107, 120);
        let long_opposite = pseudo_bases(109, k);
        let mut solid = HashMap::<u64, u32>::new();
        add_path(&sequence, &prefix, true, k, &mut solid);
        add_path(&sequence, &long_opposite, false, k, &mut solid);
        assert!(
            canonical_dominant_terminal_completion_with_short_opposite_tip(
                &sequence,
                &solid,
                k,
                4 * k,
                FINAL_INCUMBENT_DOMINANT_TERMINAL_MAX_BASES_EXCLUSIVE,
                k - 1,
            )
            .is_none()
        );
        assert!(
            canonical_dominant_terminal_completion_with_short_opposite_tip(
                &sequence,
                &solid,
                k,
                4 * k,
                FINAL_INCUMBENT_DOMINANT_TERMINAL_MAX_BASES_EXCLUSIVE,
                k,
            )
            .is_some()
        );

        let short_prefix = pseudo_bases(113, 4 * k - 1);
        let short_opposite = pseudo_bases(127, 3);
        solid.clear();
        add_path(&sequence, &short_prefix, true, k, &mut solid);
        add_path(&sequence, &short_opposite, false, k, &mut solid);
        assert!(
            canonical_dominant_terminal_completion_with_short_opposite_tip(
                &sequence,
                &solid,
                k,
                4 * k,
                FINAL_INCUMBENT_DOMINANT_TERMINAL_MAX_BASES_EXCLUSIVE,
                k - 1,
            )
            .is_none()
        );
        assert!(
            canonical_dominant_terminal_completion_with_short_opposite_tip(
                &sequence,
                &solid,
                k,
                4 * k - 1,
                FINAL_INCUMBENT_DOMINANT_TERMINAL_MAX_BASES_EXCLUSIVE,
                k - 1,
            )
            .is_some()
        );
    }

    #[test]
    fn long_prefix_dominant_terminal_replaces_long_native_incumbent() {
        fn pseudo_bases(mut state: u64, len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state
                        .wrapping_mul(2_862_933_555_777_941_757)
                        .wrapping_add(3_037_000_493);
                    b"ACGT"[((state >> 33) & 3) as usize]
                })
                .collect()
        }

        let k = 25;
        let sequence = pseudo_bases(131, 700);
        let prefix = pseudo_bases(137, 400);
        let mut solid = HashMap::<u64, u32>::new();
        let mut node = dna::encode_kmer(&sequence[..k]).unwrap();
        for &base in prefix.iter().rev() {
            node = dna::predecessor(node, k, dna::enc_base(base).unwrap());
            solid.insert(canonical_kmer_code(node, k), 8);
        }
        let parent = Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1 \
                     selection_source=incumbent"
                .to_string(),
            seq: sequence.clone(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };

        let (records, stats) =
            replace_final_incumbent_long_prefix_completions(vec![parent], &solid, 150, k);
        assert_eq!(records.len(), 1);
        assert_eq!(stats.candidates, 1);
        assert_eq!(stats.replaced_records, 1);
        assert_eq!(stats.redundant_filtered_records, 0);
        assert_eq!(stats.prefix_bases, prefix.len());
        let mut expected = prefix;
        expected.extend_from_slice(&sequence);
        assert_eq!(records[0].seq, expected);
        assert_eq!(records[0].name, "MinTx_c0_g1_i1");
        assert!(records[0]
            .header
            .contains("component_spanning_final_incumbent_long_prefix_replacement=1"));
        assert!(records[0]
            .header
            .contains("dominant_terminal_opposite_tip_bases=0"));
    }

    #[test]
    fn long_prefix_dominant_terminal_rejects_suffix_and_short_source() {
        fn pseudo_bases(mut state: u64, len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state
                        .wrapping_mul(2_862_933_555_777_941_757)
                        .wrapping_add(3_037_000_493);
                    b"ACGT"[((state >> 33) & 3) as usize]
                })
                .collect()
        }

        fn add_path(
            sequence: &[u8],
            extension: &[u8],
            prefix: bool,
            k: usize,
            solid: &mut HashMap<u64, u32>,
        ) {
            let terminal = if prefix {
                &sequence[..k]
            } else {
                &sequence[sequence.len() - k..]
            };
            let mut node = dna::encode_kmer(terminal).unwrap();
            let bases = if prefix {
                extension.iter().rev().copied().collect::<Vec<_>>()
            } else {
                extension.to_vec()
            };
            for base in bases {
                node = if prefix {
                    dna::predecessor(node, k, dna::enc_base(base).unwrap())
                } else {
                    dna::successor(node, k, dna::enc_base(base).unwrap())
                };
                solid.insert(canonical_kmer_code(node, k), 8);
            }
        }

        let k = 25;
        let sequence = pseudo_bases(139, 700);
        let extension = pseudo_bases(149, 400);
        let parent = |seq: Vec<u8>| Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1 component_spanning_selected=1 \
                     selection_source=incumbent"
                .to_string(),
            seq,
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };

        let mut solid = HashMap::<u64, u32>::new();
        add_path(&sequence, &extension, false, k, &mut solid);
        let (_, stats) =
            replace_final_incumbent_long_prefix_completions(vec![parent(sequence)], &solid, 150, k);
        assert_eq!(stats.candidates, 0);

        let bounded_sequence = pseudo_bases(151, 700);
        let opposite = pseudo_bases(157, k);
        solid.clear();
        add_path(&bounded_sequence, &extension, true, k, &mut solid);
        add_path(&bounded_sequence, &opposite, false, k, &mut solid);
        let (_, stats) = replace_final_incumbent_long_prefix_completions(
            vec![parent(bounded_sequence)],
            &solid,
            150,
            k,
        );
        assert_eq!(stats.candidates, 0);

        let short_sequence = pseudo_bases(163, 599);
        solid.clear();
        add_path(&short_sequence, &extension, true, k, &mut solid);
        let (_, stats) = replace_final_incumbent_long_prefix_completions(
            vec![parent(short_sequence)],
            &solid,
            150,
            k,
        );
        assert_eq!(stats.candidates, 0);
    }

    #[test]
    fn long_dominant_terminal_requires_family_and_selects_shortest_representative() {
        fn pseudo_bases(mut state: u64, len: usize) -> Vec<u8> {
            (0..len)
                .map(|_| {
                    state = state
                        .wrapping_mul(2_862_933_555_777_941_757)
                        .wrapping_add(3_037_000_493);
                    b"ACGT"[((state >> 33) & 3) as usize]
                })
                .collect()
        }

        let long_sequence = pseudo_bases(79, 200);
        let short_sequence = long_sequence[20..].to_vec();
        let suffix = pseudo_bases(83, 150);
        let k = 25;
        let mut solid = HashMap::<u64, u32>::new();
        let mut node = dna::encode_kmer(&long_sequence[long_sequence.len() - k..]).unwrap();
        for &base in &suffix {
            node = dna::successor(node, k, dna::enc_base(base).unwrap());
            solid.insert(canonical_kmer_code(node, k), 8);
        }
        let parent = |name: &str, isoform: usize, seq: Vec<u8>| Record {
            name: name.to_string(),
            header: format!("{name} component_spanning_selected=1 selection_source=incumbent"),
            seq,
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform,
        };
        let long_parent = parent("MinTx_c0_g1_i1", 1, long_sequence.clone());
        let short_parent = parent("MinTx_c0_g1_i2", 2, short_sequence.clone());

        let (singleton_records, singleton_stats) =
            append_final_incumbent_dominant_terminal_variants(vec![long_parent.clone()], &solid, k);
        assert_eq!(singleton_records.len(), 1);
        assert_eq!(singleton_stats.records, 0);
        assert_eq!(singleton_stats.long_candidates, 1);
        assert_eq!(singleton_stats.long_family_groups, 0);
        assert_eq!(singleton_stats.long_family_filtered_candidates, 1);

        let (records, stats) = append_final_incumbent_dominant_terminal_variants(
            vec![long_parent, short_parent],
            &solid,
            k,
        );
        assert_eq!(records.len(), 3);
        assert_eq!(stats.records, 1);
        assert_eq!(stats.long_candidates, 2);
        assert_eq!(stats.long_family_groups, 1);
        assert_eq!(stats.long_family_filtered_candidates, 1);
        assert_eq!(stats.long_family_records, 1);
        assert_eq!(stats.suffix_bases, suffix.len());
        let mut expected = short_sequence;
        expected.extend_from_slice(&suffix);
        assert_eq!(records[2].seq, expected);
        assert!(records[2]
            .header
            .contains("dominant_terminal_unphased_family_representative=1"));
        assert!(records[2]
            .header
            .contains("dominant_terminal_unphased_family_records=2"));
        assert!(records[2].header.contains("original_record=MinTx_c0_g1_i2"));
    }

    #[test]
    fn component_selector_filters_low_support_and_keeps_novel_candidate() {
        let sources = vec![Record {
            name: "MinTx_c0_g1_i1".to_string(),
            header: "MinTx_c0_g1_i1".to_string(),
            seq: b"AAACCC".to_vec(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        }];
        let incumbents = vec![
            test_group_record("MinTx_c0_g1_i1", b"AAACCCGGG"),
            test_group_record("MinTx_c0_g1_i2", b"AAACCCTTT"),
            test_group_record("MinTx_c0_g1_i3", b"NNNNNNNNN"),
        ];
        let candidates = vec![ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: b"AAACCCAAA".to_vec(),
            members: vec!["bridge".to_string()],
        }];
        let mut read_kmers = HashMap::new();
        for sequence in [b"AAACCCGGG".as_slice(), b"AAACCCTTT", b"AAACCCAAA"] {
            for window in sequence.windows(3) {
                let code = dna::encode_kmer(window).unwrap();
                read_kmers.insert(canonical_kmer_code(code, 3), 10);
            }
        }
        let mut stats = ComponentSpanningStats::default();
        let selected = select_component_spanning_output(
            incumbents,
            &candidates,
            &sources,
            &read_kmers,
            &[ProperMateSupport::default()],
            &[Some("MinTx_c0_g1".to_string())],
            3,
            &mut stats,
        );
        assert_eq!(selected.len(), 3);
        assert_eq!(stats.selection_incumbents_filtered, 1);
        assert_eq!(stats.selection_selected_incumbents, 2);
        assert_eq!(stats.selection_selected_candidates, 1);
        assert!(selected.iter().all(|record| record.gene == "MinTx_c0_g1"));
    }

    #[test]
    fn component_selector_recovers_a_missing_gene_family_central_record() {
        let source = Record {
            name: "MinTx_c0_g2_i1".to_string(),
            header: "MinTx_c0_g2_i1".to_string(),
            seq: b"AAACCC".to_vec(),
            gene: "MinTx_c0_g2".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let sequences = [
            b"AAACCCAAAGGG".as_slice(),
            b"AAACCCAAATTT",
            b"AAACCCAAACCC",
            b"AAACCCGGGTTT",
        ];
        let candidates = sequences
            .iter()
            .map(|sequence| ComponentSpanningPath {
                component: "MinTx_c0".to_string(),
                seq: sequence.to_vec(),
                members: vec![source.name.clone()],
            })
            .collect::<Vec<_>>();
        let mut read_kmers = HashMap::new();
        for sequence in sequences {
            for window in sequence.windows(3) {
                let code = dna::encode_kmer(window).unwrap();
                read_kmers.insert(canonical_kmer_code(code, 3), 2);
            }
        }
        let support = [100, 105, 104, 110].map(|raw| ProperMateSupport {
            raw,
            unique: 0,
            fractional: raw as u64 * 100_000,
        });
        let genes: [Option<String>; 4] = std::array::from_fn(|_| Some("MinTx_c0_g2".to_string()));
        let mut stats = ComponentSpanningStats::default();
        let selected = select_component_spanning_output(
            Vec::new(),
            &candidates,
            std::slice::from_ref(&source),
            &read_kmers,
            &support,
            &genes,
            3,
            &mut stats,
        );

        assert_eq!(selected.len(), 1);
        assert_ne!(selected[0].seq, sequences[3]);
        assert!(selected[0]
            .header
            .contains("selection_source=missing_gene_family"));
        assert_eq!(stats.selection_missing_gene_family_structural_groups, 1);
        assert_eq!(stats.selection_missing_gene_family_eligible_groups, 1);
        assert_eq!(stats.selection_missing_gene_family_eligible_candidates, 4);
        assert_eq!(
            stats.selection_missing_gene_family_central_leader_records,
            1
        );
        assert_eq!(stats.selection_missing_gene_family_selected_records, 1);

        let additive_threshold_support = support.map(|mut item| {
            item.fractional = CONTINUOUS_FULL_PROPER_MATE_ADDITIVE_MIN_FRACTIONAL_SUPPORT;
            item
        });
        let mut blocked_stats = ComponentSpanningStats::default();
        let blocked = select_component_spanning_output(
            Vec::new(),
            &candidates,
            std::slice::from_ref(&source),
            &read_kmers,
            &additive_threshold_support,
            &genes,
            3,
            &mut blocked_stats,
        );
        assert!(blocked.is_empty());
        assert_eq!(
            blocked_stats.selection_missing_gene_family_eligible_groups,
            0
        );
    }

    #[test]
    fn component_selector_uses_a_decisively_stronger_missing_gene_raw_leader() {
        let source = Record {
            name: "MinTx_c0_g2_i1".to_string(),
            header: "MinTx_c0_g2_i1".to_string(),
            seq: b"AAACCC".to_vec(),
            gene: "MinTx_c0_g2".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 1,
        };
        let sequences = [
            b"AAACCCAAAGGG".as_slice(),
            b"AAACCCAAATTT",
            b"AAACCCAAACCC",
            b"AAACCCGGGTTT",
        ];
        let candidates = sequences
            .iter()
            .map(|sequence| ComponentSpanningPath {
                component: "MinTx_c0".to_string(),
                seq: sequence.to_vec(),
                members: vec![source.name.clone()],
            })
            .collect::<Vec<_>>();
        let mut read_kmers = HashMap::new();
        for sequence in sequences {
            for window in sequence.windows(3) {
                let code = dna::encode_kmer(window).unwrap();
                read_kmers.insert(canonical_kmer_code(code, 3), 2);
            }
        }
        let support = [100, 105, 104, 200].map(|raw| ProperMateSupport {
            raw,
            unique: 0,
            fractional: raw as u64 * 50_000,
        });
        let genes: [Option<String>; 4] = std::array::from_fn(|_| Some("MinTx_c0_g2".to_string()));
        let mut stats = ComponentSpanningStats::default();
        let selected = select_component_spanning_output(
            Vec::new(),
            &candidates,
            &[source],
            &read_kmers,
            &support,
            &genes,
            3,
            &mut stats,
        );

        assert_eq!(selected.len(), 1);
        assert_eq!(selected[0].seq, sequences[3]);
        assert_eq!(stats.selection_missing_gene_family_raw_leader_records, 1);
        assert_eq!(
            stats.selection_missing_gene_family_central_leader_records,
            0
        );
    }

    #[test]
    fn undercovered_gene_family_requires_simple_topology_for_moderate_novelty() {
        let simple = ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: Vec::new(),
            members: vec![
                "native+".to_string(),
                "MinTx_c0_bridge1+".to_string(),
                "MinTx_c0_read_unitig1+".to_string(),
                "MinTx_c0_read_unitig2+".to_string(),
            ],
        };
        assert!(undercovered_gene_family_topology_is_safe(
            &simple,
            COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_NOVEL_KMERS,
        ));

        let mut bridge_heavy = simple.clone();
        bridge_heavy.members.push("MinTx_c0_bridge2+".to_string());
        assert!(!undercovered_gene_family_topology_is_safe(
            &bridge_heavy,
            COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_MIN_NOVEL_KMERS,
        ));
        assert!(undercovered_gene_family_topology_is_safe(
            &bridge_heavy,
            COMPONENT_SPANNING_SELECTION_UNDERCOVERED_GENE_FAMILY_GENERAL_MIN_NOVEL_KMERS,
        ));
    }

    #[test]
    fn native_source_count_excludes_virtual_members_and_foreign_genes() {
        let candidate = ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: Vec::new(),
            members: vec![
                "native_a+".to_string(),
                "native_b-".to_string(),
                "foreign+".to_string(),
                "MinTx_c0_bridge1+".to_string(),
                "MinTx_c0_read_unitig1-".to_string(),
            ],
        };
        let source_genes = HashMap::from([
            ("native_a", "gene1"),
            ("native_b", "gene1"),
            ("foreign", "gene2"),
        ]);
        assert_eq!(
            component_spanning_native_source_count(&candidate, "gene1", &source_genes),
            2
        );
        assert_eq!(
            component_spanning_native_source_count(&candidate, "gene2", &source_genes),
            1
        );
    }

    #[test]
    fn cross_group_rescue_adds_read_supported_continuous_container() {
        let records = vec![
            Record {
                name: "MinTx_c0_g1_i1".to_string(),
                header: "MinTx_c0_g1_i1".to_string(),
                seq: b"AAACCC".to_vec(),
                gene: "MinTx_c0_g1".to_string(),
                component: "MinTx_c0".to_string(),
                isoform: 1,
            },
            Record {
                name: "MinTx_c0_g2_i1".to_string(),
                header: "MinTx_c0_g2_i1".to_string(),
                seq: b"GGGAAA".to_vec(),
                gene: "MinTx_c0_g2".to_string(),
                component: "MinTx_c0".to_string(),
                isoform: 1,
            },
        ];
        let candidates = vec![ComponentSpanningPath {
            component: "MinTx_c0".to_string(),
            seq: b"AAACCCGGGAAA".to_vec(),
            members: vec!["left".to_string(), "right".to_string()],
        }];
        let mut read_kmers = HashMap::new();
        for window in candidates[0].seq.windows(3) {
            let code = dna::encode_kmer(window).unwrap();
            read_kmers.insert(canonical_kmer_code(code, 3), 2);
        }

        let (rescued, candidate_count, explained_records, added_bases) =
            add_cross_group_continuous_rescues(
                records.clone(),
                &candidates,
                None,
                &read_kmers,
                3,
                0,
            );
        assert_eq!(rescued.len(), 3);
        assert_eq!(candidate_count, 1);
        assert_eq!(explained_records, 2);
        assert_eq!(added_bases, 0);
        assert_eq!(rescued[2].seq, candidates[0].seq);
        assert!(rescued[2]
            .header
            .contains("component_spanning_cross_group_rescue=1"));

        let candidate_genes = [Some("MinTx_c0_g1".to_string())];
        let excluded_genes = BTreeSet::from(["MinTx_c0_g2".to_string()]);
        let (filtered, candidate_count, _, _) = add_cross_group_continuous_rescues(
            records.clone(),
            &candidates,
            Some((&candidate_genes, &excluded_genes)),
            &read_kmers,
            3,
            0,
        );
        assert_eq!(filtered.len(), 2);
        assert_eq!(candidate_count, 0);

        let (blocked, candidate_count, _, _) =
            add_cross_group_continuous_rescues(records, &candidates, None, &read_kmers, 3, 10);
        assert_eq!(blocked.len(), 2);
        assert_eq!(candidate_count, 0);
    }

    #[test]
    fn additive_proper_mate_records_preserve_baseline_and_append_novel_sequences() {
        let baseline = vec![test_record("baseline", b"AAACCC")];
        let selected = vec![
            test_record("reverse_duplicate", b"GGGTTT"),
            test_record("novel", b"AAAGGG"),
        ];

        let (combined, added, filtered) = preserve_additive_records(baseline, selected, 0, 0);

        assert_eq!(combined.len(), 2);
        assert_eq!(combined[0].name, "baseline");
        assert_eq!(combined[1].name, "novel");
        assert_eq!(added, 1);
        assert_eq!(filtered, 0);
    }

    #[test]
    fn additive_proper_mate_records_apply_fractional_and_source_path_gates() {
        let baseline = vec![test_record("baseline", b"AAACCC")];
        let mut weak = test_record("weak", b"AAAGGG");
        weak.header = "weak component_spanning_proper_mate_selected=1 \
            proper_mate_fractional_support=10000000 proper_mate_source_path=source+"
            .to_string();
        let mut multi_source = test_record("multi_source", b"CCCAAA");
        multi_source.header = "multi_source component_spanning_proper_mate_selected=1 \
            proper_mate_fractional_support=30000000 \
            proper_mate_source_path=source1+,source2+"
            .to_string();
        let mut strong = test_record("strong", b"CCCGGG");
        strong.header = "strong component_spanning_proper_mate_selected=1 \
            proper_mate_fractional_support=30000000 proper_mate_source_path=source+"
            .to_string();

        let (combined, added, filtered) =
            preserve_additive_records(baseline, vec![weak, multi_source, strong], 20_000_000, 1);

        assert_eq!(combined.len(), 2);
        assert_eq!(combined[1].name, "strong");
        assert_eq!(added, 1);
        assert_eq!(filtered, 2);
    }

    fn test_record(name: &str, seq: &[u8]) -> Record {
        Record {
            name: name.to_string(),
            header: name.to_string(),
            seq: seq.to_vec(),
            gene: name.to_string(),
            component: name.to_string(),
            isoform: 0,
        }
    }

    fn test_path_record(name: &str, gene: &str, seq: &[u8]) -> Record {
        Record {
            name: name.to_string(),
            header: format!("{name} read_thread_path=1"),
            seq: seq.to_vec(),
            gene: gene.to_string(),
            component: gene.to_string(),
            isoform: 0,
        }
    }

    fn test_group_record(name: &str, seq: &[u8]) -> Record {
        Record {
            name: name.to_string(),
            header: name.to_string(),
            seq: seq.to_vec(),
            gene: "MinTx_c0_g1".to_string(),
            component: "MinTx_c0".to_string(),
            isoform: 0,
        }
    }
}
