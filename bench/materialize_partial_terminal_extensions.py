#!/usr/bin/env python3
"""Append selected partial-terminal extension candidates to a replay FASTA."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path


APPLIED_FIELDS = [
    "applied_id",
    "status",
    "source_status",
    "candidate_id",
    "label",
    "gene_id",
    "transcripts",
    "guard_roles",
    "terminal_record",
    "terminal_materialized_chain_depth",
    "record_orientation",
    "terminal_side",
    "walk_stop_reason",
    "branch_points",
    "branch_min_count_ratio",
    "branch_max_second_count",
    "extension_sequence",
    "extension_bases",
    "gap_bases",
    "gap_overrun_bases",
    "gap_remaining_bases",
    "extension_trimmed_overrun_bases",
    "read_support",
    "conflicting_read_count",
    "support_margin",
    "near_conflicting_read_count",
    "distant_conflicting_read_count",
    "distant_support_margin",
    "mate_containment_support",
    "overlap_bases",
    "output_record_name",
    "read_kmer_safety_status",
    "read_kmer_safety_k",
    "extension_context_kmers",
    "novel_extension_context_kmers",
    "extension_read_kmer_support_fraction",
    "read_kmer_safe_promotion_reason",
    "component_novel_kmer_status",
    "component_novel_kmer_k",
    "component_novel_kmers",
    "component_novel_pair_supported_kmers",
    "component_novel_pair_supported_fraction",
    "component_novel_pair_support_reason",
    "component_novel_pair_support_promotion_reason",
    "support_bypass_reason",
    "mate_containment_bypass_reason",
    "existing_sequence_absorbed",
    "reject_reason",
]

SUMMARY_FIELDS = [
    "input_records",
    "input_bases",
    "candidate_rows",
    "applied_rows",
    "applied_walk_rows",
    "output_records",
    "output_bases",
    "added_records",
    "added_bases",
    "suppressed_terminal_records",
    "suppressed_terminal_bases",
    "suppressed_terminal_record_names",
    "filtered_role_rows",
    "filtered_support_rows",
    "filtered_support_margin_rows",
    "filtered_distant_support_margin_rows",
    "filtered_mate_containment_rows",
    "filtered_path_edge_rows",
    "filtered_walk_stop_reason_rows",
    "filtered_walk_chain_continuation_rows",
    "filtered_materialized_partial_terminal_source_rows",
    "filtered_branch_rows",
    "filtered_overlap_rows",
    "filtered_full_status_min_overlap_rows",
    "filtered_full_status_nonpositive_margin_rows",
    "filtered_extension_bases_rows",
    "filtered_gap_closed_rows",
    "filtered_gap_closed_bases_rows",
    "filtered_gap_overrun_rows",
    "filtered_gap_remaining_rows",
    "trimmed_overrun_rows",
    "trimmed_overrun_bases",
    "filtered_equivalent_transcripts_rows",
    "missing_record_rows",
    "unsupported_orientation_rows",
    "existing_sequence_rows",
    "read_kmer_safety_rejected_rows",
    "applied_safe_rows",
    "applied_regression_review_rows",
    "applied_calibration_rows",
    "read_kmer_safe_rows",
    "read_kmer_safety_promoted_rows",
    "near_closed_read_kmer_safe_rows",
    "applied_near_closed_read_kmer_safe_rows",
    "exact_closed_read_kmer_safe_rows",
    "applied_exact_closed_read_kmer_safe_rows",
    "trimmed_exact_closed_read_kmer_safe_rows",
    "applied_trimmed_exact_closed_read_kmer_safe_rows",
    "trimmed_exact_chained_read_kmer_safe_rows",
    "applied_trimmed_exact_chained_read_kmer_safe_rows",
    "near_exact_chained_read_kmer_safe_rows",
    "applied_near_exact_chained_read_kmer_safe_rows",
    "near_full_conflict_free_read_kmer_safe_rows",
    "applied_near_full_conflict_free_read_kmer_safe_rows",
    "left_near_full_singleton_read_kmer_safe_rows",
    "applied_left_near_full_singleton_read_kmer_safe_rows",
    "left_tiny_gap_singleton_read_kmer_safe_rows",
    "applied_left_tiny_gap_singleton_read_kmer_safe_rows",
    "bounded_terminal_walk_read_kmer_safe_rows",
    "applied_bounded_terminal_walk_read_kmer_safe_rows",
    "long_gap_terminal_walk_read_kmer_safe_rows",
    "applied_long_gap_terminal_walk_read_kmer_safe_rows",
    "long_left_terminal_walk_read_kmer_safe_rows",
    "applied_long_left_terminal_walk_read_kmer_safe_rows",
    "short_left_terminal_walk_read_kmer_safe_rows",
    "applied_short_left_terminal_walk_read_kmer_safe_rows",
    "single_edge_short_left_terminal_walk_read_kmer_safe_rows",
    "applied_single_edge_short_left_terminal_walk_read_kmer_safe_rows",
    "trimmed_terminal_walk_exact_read_kmer_safe_rows",
    "applied_trimmed_terminal_walk_exact_read_kmer_safe_rows",
    "strong_pair_read_kmer_safe_rows",
    "applied_strong_pair_read_kmer_safe_rows",
    "trimmed_strong_pair_exact_read_kmer_safe_rows",
    "applied_trimmed_strong_pair_exact_read_kmer_safe_rows",
    "chained_trimmed_exact_strong_pair_read_kmer_safe_rows",
    "applied_chained_trimmed_exact_strong_pair_read_kmer_safe_rows",
    "append_conflict_free_shared_strong_pair_read_kmer_safe_rows",
    "applied_append_conflict_free_shared_strong_pair_read_kmer_safe_rows",
    "append_conflict_free_singleton_strong_pair_read_kmer_safe_rows",
    "applied_append_conflict_free_singleton_strong_pair_read_kmer_safe_rows",
    "append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_rows",
    "applied_append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_rows",
    "append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_rows",
    "applied_append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_rows",
    "append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_rows",
    "applied_append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_rows",
    "append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_rows",
    "applied_append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_rows",
    "append_bounded_conflict_strong_pair_read_kmer_safe_rows",
    "applied_append_bounded_conflict_strong_pair_read_kmer_safe_rows",
    "append_chained_bounded_conflict_strong_pair_read_kmer_safe_rows",
    "applied_append_chained_bounded_conflict_strong_pair_read_kmer_safe_rows",
    "conflict_free_long_strong_pair_read_kmer_safe_rows",
    "applied_conflict_free_long_strong_pair_read_kmer_safe_rows",
    "chained_conflict_free_long_strong_pair_read_kmer_safe_rows",
    "applied_chained_conflict_free_long_strong_pair_read_kmer_safe_rows",
    "support_bypassed_rows",
    "applied_support_bypassed_rows",
    "mate_containment_bypassed_rows",
    "applied_mate_containment_bypassed_rows",
    "component_novel_pair_support_unsafe_rows",
    "component_novel_pair_support_promoted_rows",
    "applied_component_novel_pair_support_promoted_rows",
    "existing_sequence_absorbed_rows",
    "top_gene",
    "top_transcripts",
    "top_terminal_record",
    "top_terminal_side",
    "top_extension_bases",
    "top_gap_remaining_bases",
    "top_read_support",
    "top_mate_containment_support",
    "materialization_preset",
    "require_safe",
    "allow_walk_candidates",
    "allow_walk_stop_reasons",
    "require_walk_chain_continuation",
    "require_materialized_partial_terminal_source",
    "allow_same_gene_exact_closed_materialized_terminal_source",
    "min_same_gene_exact_closed_materialized_terminal_source_chain_depth",
    "allow_same_gene_near_closed_materialized_terminal_source",
    "min_same_gene_near_closed_materialized_terminal_source_chain_depth",
    "max_same_gene_materialized_terminal_source_extension_bases",
    "candidate_id_filters",
    "gene_id_filters",
    "transcript_filters",
    "terminal_record_filters",
    "terminal_record_prefix_filters",
    "reject_full_status_min_overlap_candidates",
    "reject_full_status_nonpositive_margin_candidates",
    "allow_read_kmer_safe",
    "allow_near_closed_read_kmer_safe",
    "allow_exact_closed_read_kmer_safe_terminal_extension",
    "allow_trimmed_exact_closed_read_kmer_safe_terminal_extension",
    "allow_trimmed_exact_chained_read_kmer_safe_terminal_extension",
    "allow_near_exact_chained_read_kmer_safe_terminal_extension",
    "allow_near_full_conflict_free_read_kmer_safe_terminal_extension",
    "allow_left_near_full_singleton_read_kmer_safe_terminal_extension",
    "allow_left_tiny_gap_singleton_read_kmer_safe_terminal_extension",
    "allow_bounded_terminal_walk_read_kmer_safe_terminal_extension",
    "allow_long_gap_terminal_walk_read_kmer_safe_terminal_extension",
    "allow_long_left_terminal_walk_read_kmer_safe_terminal_extension",
    "allow_short_left_terminal_walk_read_kmer_safe_terminal_extension",
    "allow_single_edge_short_left_terminal_walk_read_kmer_safe_terminal_extension",
    "allow_trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension",
    "allow_strong_pair_read_kmer_safe_terminal_extension",
    "allow_trimmed_strong_pair_exact_read_kmer_safe_terminal_extension",
    "allow_chained_trimmed_exact_strong_pair_read_kmer_safe_terminal_extension",
    "allow_append_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension",
    "allow_append_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension",
    "allow_append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension",
    "allow_append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension",
    "allow_append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension",
    "allow_append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension",
    "allow_append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension",
    "allow_append_chained_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension",
    "allow_append_bounded_conflict_strong_pair_gate_bypass",
    "allow_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension",
    "allow_chained_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension",
    "allow_component_novel_pair_supported",
    "allow_exact_closed_read_kmer_safe_mate_confirmed_singleton",
    "allow_exact_closed_read_kmer_safe_mate_bypass",
    "allow_near_closed_read_kmer_safe_mate_confirmed_low_support",
    "max_exact_closed_read_kmer_safe_mate_confirmed_support",
    "max_exact_closed_read_kmer_safe_mate_confirmed_singleton_bases",
    "max_exact_closed_read_kmer_safe_trim_overrun_bases",
    "max_near_closed_read_kmer_safe_mate_confirmed_support",
    "min_near_closed_read_kmer_safe_mate_containment_support",
    "max_near_closed_read_kmer_safe_mate_confirmed_extension_bases",
    "min_near_closed_read_kmer_safe_gap_closed_fraction",
    "max_near_closed_read_kmer_safe_gap_remaining_bases",
    "min_near_exact_chained_read_kmer_safe_gap_closed_fraction",
    "max_near_exact_chained_read_kmer_safe_gap_remaining_bases",
    "min_near_full_conflict_free_read_kmer_safe_support",
    "min_near_full_conflict_free_read_kmer_safe_gap_closed_fraction",
    "min_near_full_conflict_free_read_kmer_safe_extension_bases",
    "max_near_full_conflict_free_read_kmer_safe_gap_remaining_bases",
    "min_left_near_full_singleton_read_kmer_safe_overlap_bases",
    "min_left_near_full_singleton_read_kmer_safe_gap_closed_fraction",
    "min_left_near_full_singleton_read_kmer_safe_extension_bases",
    "max_left_near_full_singleton_read_kmer_safe_extension_bases",
    "max_left_near_full_singleton_read_kmer_safe_gap_remaining_bases",
    "min_left_tiny_gap_singleton_read_kmer_safe_overlap_bases",
    "min_left_tiny_gap_singleton_read_kmer_safe_gap_closed_fraction",
    "min_left_tiny_gap_singleton_read_kmer_safe_extension_bases",
    "max_left_tiny_gap_singleton_read_kmer_safe_extension_bases",
    "max_left_tiny_gap_singleton_read_kmer_safe_gap_remaining_bases",
    "min_bounded_terminal_walk_read_kmer_safe_edge_count",
    "min_bounded_terminal_walk_read_kmer_safe_gap_closed_fraction",
    "min_bounded_terminal_walk_read_kmer_safe_extension_bases",
    "max_bounded_terminal_walk_read_kmer_safe_gap_remaining_bases",
    "min_long_gap_terminal_walk_read_kmer_safe_edge_count",
    "min_long_gap_terminal_walk_read_kmer_safe_extension_bases",
    "max_long_gap_terminal_walk_read_kmer_safe_gap_remaining_bases",
    "min_long_left_terminal_walk_read_kmer_safe_edge_count",
    "min_long_left_terminal_walk_read_kmer_safe_extension_bases",
    "max_long_left_terminal_walk_read_kmer_safe_gap_remaining_bases",
    "min_short_left_terminal_walk_read_kmer_safe_edge_count",
    "min_short_left_terminal_walk_read_kmer_safe_extension_bases",
    "max_short_left_terminal_walk_read_kmer_safe_extension_bases",
    "max_short_left_terminal_walk_read_kmer_safe_gap_remaining_bases",
    "min_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases",
    "max_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases",
    "max_single_edge_short_left_terminal_walk_read_kmer_safe_gap_remaining_bases",
    "min_trimmed_terminal_walk_exact_read_kmer_safe_edge_count",
    "max_trimmed_terminal_walk_exact_read_kmer_safe_overrun_bases",
    "min_strong_pair_read_kmer_safe_support",
    "min_strong_pair_read_kmer_safe_support_margin",
    "min_strong_pair_read_kmer_safe_mate_containment_support",
    "min_strong_pair_read_kmer_safe_gap_closed_fraction",
    "min_strong_pair_read_kmer_safe_extension_bases",
    "max_strong_pair_read_kmer_safe_gap_remaining_bases",
    "min_append_rechained_conflict_free_singleton_terminal_depth",
    "min_append_near_closed_conflict_free_singleton_gap_closed_fraction",
    "max_append_near_closed_conflict_free_singleton_gap_remaining_bases",
    "min_append_near_closed_conflict_free_singleton_extension_bases",
    "min_append_bounded_conflict_strong_pair_read_support",
    "min_append_bounded_conflict_strong_pair_support_margin",
    "min_append_bounded_conflict_strong_pair_mate_containment_support",
    "min_append_bounded_conflict_strong_pair_gap_closed_fraction",
    "min_append_bounded_conflict_strong_pair_extension_bases",
    "max_append_bounded_conflict_strong_pair_gap_remaining_bases",
    "max_append_bounded_conflict_strong_pair_conflicting_reads",
    "max_append_bounded_conflict_strong_pair_distant_conflicting_reads",
    "min_append_chained_bounded_conflict_terminal_depth",
    "max_trimmed_strong_pair_exact_read_kmer_safe_overrun_bases",
    "read_kmer_safety_enabled",
    "read_kmer_safety_k",
    "max_extension_novel_read_kmers",
    "min_extension_read_kmer_support_fraction",
    "component_novel_kmer_k",
    "min_component_novel_pair_support",
    "min_component_novel_pair_supported_kmers",
    "min_component_novel_pair_supported_fraction",
    "secondary_min_component_novel_pair_supported_kmers",
    "secondary_min_component_novel_pair_supported_fraction",
    "min_candidate_read_support",
    "min_candidate_support_margin",
    "min_candidate_distant_support_margin",
    "min_candidate_mate_containment_support",
    "min_candidate_path_edge_count",
    "max_candidate_branch_points",
    "min_candidate_branch_count_ratio",
    "max_candidate_branch_second_count",
    "min_candidate_overlap_bases",
    "max_candidate_extension_bases",
    "min_candidate_gap_closed_fraction",
    "min_candidate_gap_closed_bases",
    "max_candidate_gap_overrun_bases",
    "max_candidate_gap_remaining_bases",
    "max_candidate_trim_overrun_bases",
    "min_equivalent_candidate_transcripts",
    "allow_existing_sequence_source_absorption",
    "suppress_extended_terminal_records",
    "suppress_extended_terminal_records_promotion_reasons",
    "preserve_suppressed_terminal_records",
    "out",
    "applied_out",
    "selected_out",
]


DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
EXACT_CLOSED_READ_KMER_SAFE_PROMOTION_REASONS = {
    "near_closed_read_kmer_safe",
    "exact_closed_read_kmer_safe_terminal_extension",
    "trimmed_exact_closed_read_kmer_safe_terminal_extension",
    "trimmed_exact_chained_read_kmer_safe_terminal_extension",
    "trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension",
}
APPEND_CONFLICT_FREE_SINGLETON_PROMOTION_REASONS = {
    "append_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension",
    "append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension",
    "append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension",
    "append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension",
}
APPEND_BOUNDED_CONFLICT_PROMOTION_REASONS = {
    "append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension",
    "append_chained_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension",
}


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


@dataclass(frozen=True)
class ReadKmerSafety:
    status: str
    k: int
    context_kmers: int
    novel_kmers: int
    support_fraction: float

    @property
    def passes(self) -> bool:
        return self.status in {"disabled", "pass"}


@dataclass(frozen=True)
class ReadRecord:
    name: str
    seq: str


@dataclass(frozen=True)
class ComponentNovelPairEvidence:
    status: str
    k: int
    novel_kmers: int
    pair_supported_kmers: int
    pair_supported_fraction: float
    reason: str = ""

    @property
    def passes(self) -> bool:
        return self.status == "pass"


@dataclass(frozen=True)
class PreparedCandidate:
    row: dict[str, str]
    seq: str
    safety: ReadKmerSafety
    component_novel_evidence: ComponentNovelPairEvidence


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--materialization-preset",
        choices=[
            "manual",
            "near-full-gap75-selected",
            "near-full-gap75-branch-prefix35-selected",
        ],
        default="manual",
        help="named materialization gate preset",
    )
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--terminal-extensions", required=True, type=Path)
    parser.add_argument("--label")
    parser.add_argument("--side", choices=["left", "right", "both"], default="both")
    parser.add_argument(
        "--candidate-id",
        action="append",
        default=[],
        help="only consider this candidate_id from the terminal-extension TSV; repeatable",
    )
    parser.add_argument(
        "--gene-id",
        action="append",
        default=[],
        help="only consider candidate rows for this gene_id; repeatable",
    )
    parser.add_argument(
        "--transcript",
        action="append",
        default=[],
        help="only consider candidate rows whose transcript field contains this transcript; repeatable",
    )
    parser.add_argument(
        "--terminal-record",
        action="append",
        default=[],
        help="only consider candidate rows anchored on this terminal_record; repeatable",
    )
    parser.add_argument(
        "--terminal-record-prefix",
        action="append",
        default=[],
        help=(
            "only consider candidate rows anchored on a terminal_record starting "
            "with this prefix; repeatable"
        ),
    )
    parser.add_argument("--left", type=Path, help="left/single-end FASTQ/FASTA reads for read-kmer safety")
    parser.add_argument("--right", type=Path, help="right paired FASTQ/FASTA reads for read-kmer safety")
    parser.add_argument("--require-safe", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument(
        "--allow-read-kmer-safe",
        action="store_true",
        help="allow non-safe-role candidates when extension-boundary k-mers pass read-kmer safety",
    )
    parser.add_argument(
        "--allow-near-closed-read-kmer-safe",
        action="store_true",
        help=(
            "allow non-safe-role candidates only when extension-boundary k-mers "
            "pass read-kmer safety and the candidate nearly closes its terminal gap"
        ),
    )
    parser.add_argument(
        "--allow-exact-closed-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow non-safe-role candidates when extension-boundary k-mers pass "
            "read-kmer safety and the candidate exactly closes its terminal gap"
        ),
    )
    parser.add_argument(
        "--allow-trimmed-exact-closed-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow non-safe-role candidates when a bounded overrun trim makes "
            "a raw read-overlap extension exactly close its terminal gap with "
            "read-kmer-safe junction context"
        ),
    )
    parser.add_argument(
        "--allow-trimmed-exact-chained-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow a bounded-overrun exact terminal closure only for candidates "
            "anchored on --terminal-record-prefix sources that are already "
            "materialized terminal-extension chains"
        ),
    )
    parser.add_argument(
        "--allow-near-exact-chained-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow non-safe-role candidates anchored on --terminal-record-prefix "
            "sources when extension-boundary k-mers pass read-kmer safety and "
            "the candidate leaves only a tiny terminal gap"
        ),
    )
    parser.add_argument(
        "--allow-near-full-conflict-free-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow high-support conflict-free read-kmer-safe terminal extensions "
            "that nearly close the reported terminal gap even when no supporting "
            "mate is contained by the extended record"
        ),
    )
    parser.add_argument(
        "--allow-left-near-full-singleton-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow a singleton left-terminal read-overlap extension only when it "
            "is conflict-free, read-kmer-safe, nearly closes the terminal gap, "
            "and leaves a bounded positive residual gap"
        ),
    )
    parser.add_argument(
        "--allow-left-tiny-gap-singleton-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow a shorter singleton left-terminal read-overlap extension only "
            "when it is conflict-free, read-kmer-safe, and leaves a tiny positive "
            "residual terminal gap"
        ),
    )
    parser.add_argument(
        "--allow-bounded-terminal-walk-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow no-branch dead-end terminal-walk extensions that pass "
            "read-kmer safety and close a bounded fraction of a terminal gap "
            "without overrun"
        ),
    )
    parser.add_argument(
        "--allow-long-gap-terminal-walk-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow no-branch dead-end terminal-walk extensions that pass "
            "read-kmer safety, add enough bases into a long terminal gap, "
            "and leave a bounded remaining gap without overrun"
        ),
    )
    parser.add_argument(
        "--allow-long-left-terminal-walk-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow no-branch left-terminal dead-end walks that pass read-kmer "
            "safety, add enough bases, and leave only a bounded terminal gap "
            "without overrun"
        ),
    )
    parser.add_argument(
        "--allow-short-left-terminal-walk-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow short no-branch left-terminal dead-end walks that pass "
            "read-kmer safety and leave only a bounded terminal gap without "
            "overrun"
        ),
    )
    parser.add_argument(
        "--allow-single-edge-short-left-terminal-walk-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow single-edge short no-branch left-terminal dead-end walks "
            "that pass read-kmer safety without changing the stricter "
            "multi-edge short-left walk gate"
        ),
    )
    parser.add_argument(
        "--allow-trimmed-terminal-walk-exact-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow dead-end terminal-walk candidates whose bounded read-graph "
            "overrun can be trimmed to exactly close the terminal gap with "
            "read-kmer-safe junction context"
        ),
    )
    parser.add_argument(
        "--allow-strong-pair-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow non-safe-role candidates when extension-boundary k-mers pass "
            "read-kmer safety, paired-read support is strong, and the candidate "
            "closes a substantial part of its terminal gap"
        ),
    )
    parser.add_argument(
        "--allow-trimmed-strong-pair-exact-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow non-safe-role candidates when a bounded overrun trim makes "
            "the extension exactly close the terminal gap, extension-boundary "
            "k-mers pass read-kmer safety, and paired-read support is strong"
        ),
    )
    parser.add_argument(
        "--allow-chained-trimmed-exact-strong-pair-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow prefix-matched strong-pair rows whose full read extension "
            "overruns this isoform's terminal gap only by a bounded amount and "
            "would exactly close that isoform after trimming"
        ),
    )
    parser.add_argument(
        "--allow-conflict-free-long-strong-pair-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow non-safe-role candidates when extension-boundary k-mers pass "
            "read-kmer safety, read support has no conflicting reads, paired-read "
            "support is strong, and a longer partial terminal gap is closed"
        ),
    )
    parser.add_argument(
        "--allow-append-conflict-free-shared-strong-pair-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow conflict-free strong-pair read-kmer-safe terminal extensions "
            "only in append mode with --min-equivalent-candidate-transcripts >= 2"
        ),
    )
    parser.add_argument(
        "--allow-append-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow conflict-free strong-pair read-kmer-safe terminal extensions "
            "only in append mode when the equivalent extended-sequence group "
            "has exactly one candidate transcript"
        ),
    )
    parser.add_argument(
        "--allow-append-chained-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow append-only conflict-free singleton terminal continuations "
            "only when the terminal record matches --terminal-record-prefix"
        ),
    )
    parser.add_argument(
        "--allow-append-rechained-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow append-only singleton continuations only when the terminal "
            "record matches --terminal-record-prefix and already belongs to a "
            "materialized terminal-extension chain of the requested depth"
        ),
    )
    parser.add_argument(
        "--allow-append-near-closed-conflict-free-shared-strong-pair-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow append-only near-closed conflict-free terminal extensions "
            "only when equivalent extended-sequence grouping spans at least "
            "--min-equivalent-candidate-transcripts transcripts"
        ),
    )
    parser.add_argument(
        "--allow-append-near-closed-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow append-only singleton terminal extensions with conflict-free "
            "paired-read evidence when the remaining terminal gap is short"
        ),
    )
    parser.add_argument(
        "--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow append-only terminal extensions with read-kmer-safe paired "
            "support when a bounded number of conflicting reads remain"
        ),
    )
    parser.add_argument(
        "--allow-append-chained-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow append-only bounded-conflict terminal continuations only "
            "when the terminal record matches --terminal-record-prefix and is "
            "already a materialized terminal-extension record"
        ),
    )
    parser.add_argument(
        "--allow-append-bounded-conflict-strong-pair-gate-bypass",
        action="store_true",
        help=(
            "let append-only bounded-conflict strong-pair read-kmer-safe "
            "terminal extensions satisfy global read-support and mate-containment "
            "floors using their local paired evidence thresholds"
        ),
    )
    parser.add_argument(
        "--allow-chained-conflict-free-long-strong-pair-read-kmer-safe-terminal-extension",
        action="store_true",
        help=(
            "allow conflict-free long strong-pair read-kmer-safe terminal "
            "extensions only when the terminal record matches "
            "--terminal-record-prefix"
        ),
    )
    parser.add_argument(
        "--allow-component-novel-pair-supported",
        action="store_true",
        help=(
            "allow non-safe-role candidates whose extended sequence has no "
            "component-novel k-mers or enough component-novel k-mers supported "
            "by independent read pairs"
        ),
    )
    parser.add_argument(
        "--allow-exact-closed-read-kmer-safe-mate-bypass",
        action="store_true",
        help=(
            "let exact gap-closing near-closed read-kmer-safe candidates pass the "
            "mate_containment_support gate while recording the bypass reason"
        ),
    )
    parser.add_argument(
        "--allow-exact-closed-read-kmer-safe-mate-confirmed-singleton",
        action="store_true",
        help=(
            "let singleton read-supported candidates pass read/support-margin gates "
            "only when read-kmer safety passes, the candidate exactly closes its "
            "terminal gap, and at least one supporting mate is contained"
        ),
    )
    parser.add_argument(
        "--allow-near-closed-read-kmer-safe-mate-confirmed-low-support",
        action="store_true",
        help=(
            "let low-support near-closed read-kmer-safe candidates pass support "
            "and mate-containment gates when a supporting mate is contained and "
            "the remaining terminal gap is bounded"
        ),
    )
    parser.add_argument(
        "--max-exact-closed-read-kmer-safe-mate-confirmed-singleton-bases",
        type=int,
        default=-1,
        help=(
            "when non-negative, mate-confirmed singleton support bypasses may add "
            "at most this many terminal-extension bases"
        ),
    )
    parser.add_argument(
        "--max-exact-closed-read-kmer-safe-mate-confirmed-support",
        type=int,
        default=1,
        help=(
            "maximum read_support allowed for the exact-closed mate-confirmed "
            "support bypass; default 1 preserves the singleton-only behavior"
        ),
    )
    parser.add_argument(
        "--max-exact-closed-read-kmer-safe-trim-overrun-bases",
        type=int,
        default=-1,
        help=(
            "when non-negative, raise the terminal-extension trim-overrun cap "
            "for candidates that can become exact-closed read-kmer-safe after trimming"
        ),
    )
    parser.add_argument(
        "--max-near-closed-read-kmer-safe-mate-confirmed-support",
        type=int,
        default=1,
        help=(
            "maximum read_support allowed for the near-closed mate-confirmed "
            "low-support bypass"
        ),
    )
    parser.add_argument(
        "--min-near-closed-read-kmer-safe-mate-containment-support",
        type=int,
        default=1,
        help=(
            "minimum mate containment support required by the near-closed "
            "mate-confirmed low-support bypass"
        ),
    )
    parser.add_argument(
        "--max-near-closed-read-kmer-safe-mate-confirmed-extension-bases",
        type=int,
        default=-1,
        help=(
            "when non-negative, near-closed mate-confirmed low-support bypasses "
            "may add at most this many terminal-extension bases"
        ),
    )
    parser.add_argument(
        "--min-near-closed-read-kmer-safe-gap-closed-fraction",
        type=float,
        default=1.0,
        help="minimum gap-closed fraction for --allow-near-closed-read-kmer-safe",
    )
    parser.add_argument(
        "--max-near-closed-read-kmer-safe-gap-remaining-bases",
        type=int,
        default=0,
        help=(
            "maximum remaining terminal-gap bases for --allow-near-closed-read-kmer-safe; "
            "-1 disables the remaining-gap cap"
        ),
    )
    parser.add_argument(
        "--min-near-exact-chained-read-kmer-safe-gap-closed-fraction",
        type=float,
        default=0.75,
        help=(
            "minimum gap-closed fraction for "
            "--allow-near-exact-chained-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-near-exact-chained-read-kmer-safe-gap-remaining-bases",
        type=int,
        default=2,
        help=(
            "maximum remaining terminal-gap bases for "
            "--allow-near-exact-chained-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-near-full-conflict-free-read-kmer-safe-support",
        type=int,
        default=6,
        help=(
            "minimum read_support for "
            "--allow-near-full-conflict-free-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-near-full-conflict-free-read-kmer-safe-gap-closed-fraction",
        type=float,
        default=0.9,
        help=(
            "minimum gap-closed fraction for "
            "--allow-near-full-conflict-free-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-near-full-conflict-free-read-kmer-safe-extension-bases",
        type=int,
        default=20,
        help=(
            "minimum extension bases for "
            "--allow-near-full-conflict-free-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-near-full-conflict-free-read-kmer-safe-gap-remaining-bases",
        type=int,
        default=5,
        help=(
            "maximum remaining terminal-gap bases for "
            "--allow-near-full-conflict-free-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-left-near-full-singleton-read-kmer-safe-overlap-bases",
        type=int,
        default=40,
        help=(
            "minimum read/terminal overlap bases for "
            "--allow-left-near-full-singleton-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-left-near-full-singleton-read-kmer-safe-gap-closed-fraction",
        type=float,
        default=0.6,
        help=(
            "minimum gap-closed fraction for "
            "--allow-left-near-full-singleton-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-left-near-full-singleton-read-kmer-safe-extension-bases",
        type=int,
        default=30,
        help=(
            "minimum extension bases for "
            "--allow-left-near-full-singleton-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-left-near-full-singleton-read-kmer-safe-extension-bases",
        type=int,
        default=40,
        help=(
            "maximum extension bases for "
            "--allow-left-near-full-singleton-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-left-near-full-singleton-read-kmer-safe-gap-remaining-bases",
        type=int,
        default=20,
        help=(
            "maximum remaining terminal-gap bases for "
            "--allow-left-near-full-singleton-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-left-tiny-gap-singleton-read-kmer-safe-overlap-bases",
        type=int,
        default=45,
        help=(
            "minimum read/terminal overlap bases for "
            "--allow-left-tiny-gap-singleton-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-left-tiny-gap-singleton-read-kmer-safe-gap-closed-fraction",
        type=float,
        default=0.8,
        help=(
            "minimum gap-closed fraction for "
            "--allow-left-tiny-gap-singleton-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-left-tiny-gap-singleton-read-kmer-safe-extension-bases",
        type=int,
        default=20,
        help=(
            "minimum extension bases for "
            "--allow-left-tiny-gap-singleton-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-left-tiny-gap-singleton-read-kmer-safe-extension-bases",
        type=int,
        default=29,
        help=(
            "maximum extension bases for "
            "--allow-left-tiny-gap-singleton-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-left-tiny-gap-singleton-read-kmer-safe-gap-remaining-bases",
        type=int,
        default=5,
        help=(
            "maximum remaining terminal-gap bases for "
            "--allow-left-tiny-gap-singleton-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-bounded-terminal-walk-read-kmer-safe-edge-count",
        type=int,
        default=2,
        help=(
            "minimum terminal-walk path_min_edge_count for "
            "--allow-bounded-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-bounded-terminal-walk-read-kmer-safe-gap-closed-fraction",
        type=float,
        default=0.35,
        help=(
            "minimum gap-closed fraction for "
            "--allow-bounded-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-bounded-terminal-walk-read-kmer-safe-extension-bases",
        type=int,
        default=20,
        help=(
            "minimum extension bases for "
            "--allow-bounded-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-bounded-terminal-walk-read-kmer-safe-gap-remaining-bases",
        type=int,
        default=120,
        help=(
            "maximum remaining terminal-gap bases for "
            "--allow-bounded-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-long-gap-terminal-walk-read-kmer-safe-edge-count",
        type=int,
        default=2,
        help=(
            "minimum terminal-walk path_min_edge_count for "
            "--allow-long-gap-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-long-gap-terminal-walk-read-kmer-safe-extension-bases",
        type=int,
        default=8,
        help=(
            "minimum extension bases for "
            "--allow-long-gap-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-long-gap-terminal-walk-read-kmer-safe-gap-remaining-bases",
        type=int,
        default=2000,
        help=(
            "maximum remaining terminal-gap bases for "
            "--allow-long-gap-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-long-left-terminal-walk-read-kmer-safe-edge-count",
        type=int,
        default=2,
        help=(
            "minimum terminal-walk path_min_edge_count for "
            "--allow-long-left-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-long-left-terminal-walk-read-kmer-safe-extension-bases",
        type=int,
        default=25,
        help=(
            "minimum extension bases for "
            "--allow-long-left-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-long-left-terminal-walk-read-kmer-safe-gap-remaining-bases",
        type=int,
        default=2000,
        help=(
            "maximum remaining terminal-gap bases for "
            "--allow-long-left-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-short-left-terminal-walk-read-kmer-safe-edge-count",
        type=int,
        default=2,
        help=(
            "minimum terminal-walk path_min_edge_count for "
            "--allow-short-left-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-short-left-terminal-walk-read-kmer-safe-extension-bases",
        type=int,
        default=10,
        help=(
            "minimum extension bases for "
            "--allow-short-left-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-short-left-terminal-walk-read-kmer-safe-extension-bases",
        type=int,
        default=24,
        help=(
            "maximum extension bases for "
            "--allow-short-left-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-short-left-terminal-walk-read-kmer-safe-gap-remaining-bases",
        type=int,
        default=2500,
        help=(
            "maximum remaining terminal-gap bases for "
            "--allow-short-left-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-single-edge-short-left-terminal-walk-read-kmer-safe-extension-bases",
        type=int,
        default=10,
        help=(
            "minimum extension bases for "
            "--allow-single-edge-short-left-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-single-edge-short-left-terminal-walk-read-kmer-safe-extension-bases",
        type=int,
        default=24,
        help=(
            "maximum extension bases for "
            "--allow-single-edge-short-left-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-single-edge-short-left-terminal-walk-read-kmer-safe-gap-remaining-bases",
        type=int,
        default=2500,
        help=(
            "maximum remaining terminal-gap bases for "
            "--allow-single-edge-short-left-terminal-walk-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-trimmed-terminal-walk-exact-read-kmer-safe-edge-count",
        type=int,
        default=2,
        help=(
            "minimum terminal-walk path_min_edge_count for "
            "--allow-trimmed-terminal-walk-exact-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-trimmed-terminal-walk-exact-read-kmer-safe-overrun-bases",
        type=int,
        default=10,
        help=(
            "maximum terminal-walk overrun bases that may be trimmed before "
            "exact closure for "
            "--allow-trimmed-terminal-walk-exact-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument("--min-strong-pair-read-kmer-safe-support", type=int, default=5)
    parser.add_argument(
        "--min-strong-pair-read-kmer-safe-support-margin",
        type=int,
        default=5,
    )
    parser.add_argument(
        "--min-strong-pair-read-kmer-safe-mate-containment-support",
        type=int,
        default=5,
    )
    parser.add_argument(
        "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
        type=float,
        default=0.5,
    )
    parser.add_argument(
        "--min-strong-pair-read-kmer-safe-extension-bases",
        type=int,
        default=0,
        help=(
            "minimum observed extension bases for strong-pair read-kmer-safe "
            "terminal-extension promotions; useful when a long terminal gap "
            "makes a clearly supported read extension look small by fraction"
        ),
    )
    parser.add_argument(
        "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
        type=int,
        default=25,
    )
    parser.add_argument(
        "--min-append-rechained-conflict-free-singleton-terminal-depth",
        type=int,
        default=2,
        help=(
            "minimum materialized terminal-extension chain depth required by "
            "--allow-append-rechained-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-append-near-closed-conflict-free-singleton-gap-closed-fraction",
        type=float,
        default=0.35,
        help=(
            "minimum terminal-gap closed fraction for "
            "--allow-append-near-closed-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-append-near-closed-conflict-free-singleton-gap-remaining-bases",
        type=int,
        default=50,
        help=(
            "maximum remaining terminal-gap bases for "
            "--allow-append-near-closed-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-append-near-closed-conflict-free-singleton-extension-bases",
        type=int,
        default=10,
        help=(
            "minimum extension bases for "
            "--allow-append-near-closed-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-append-bounded-conflict-strong-pair-read-support",
        type=int,
        default=2,
        help=(
            "minimum read_support for "
            "--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-append-bounded-conflict-strong-pair-support-margin",
        type=int,
        default=1,
        help=(
            "minimum read_support minus conflicts for "
            "--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-append-bounded-conflict-strong-pair-mate-containment-support",
        type=int,
        default=1,
        help=(
            "minimum mate containment support for "
            "--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-append-bounded-conflict-strong-pair-gap-closed-fraction",
        type=float,
        default=0.10,
        help=(
            "minimum terminal-gap closed fraction for "
            "--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-append-bounded-conflict-strong-pair-extension-bases",
        type=int,
        default=20,
        help=(
            "minimum extension bases for "
            "--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-append-bounded-conflict-strong-pair-gap-remaining-bases",
        type=int,
        default=230,
        help=(
            "maximum remaining terminal-gap bases for "
            "--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-append-bounded-conflict-strong-pair-conflicting-reads",
        type=int,
        default=1,
        help=(
            "maximum near conflicting reads for "
            "--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-append-bounded-conflict-strong-pair-distant-conflicting-reads",
        type=int,
        default=1,
        help=(
            "maximum distant conflicting reads for "
            "--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--min-append-chained-bounded-conflict-terminal-depth",
        type=int,
        default=1,
        help=(
            "minimum materialized terminal-extension chain depth required by "
            "--allow-append-chained-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension"
        ),
    )
    parser.add_argument(
        "--max-trimmed-strong-pair-exact-read-kmer-safe-overrun-bases",
        type=int,
        default=10,
    )
    parser.add_argument(
        "--allow-walk-candidates",
        action="store_true",
        help="also materialize terminal walk_candidate rows from probe_partial_terminal_walk_extensions.py",
    )
    parser.add_argument(
        "--allow-walk-stop-reason",
        action="append",
        default=[],
        help=(
            "when set, only walk candidates with one of these walk_stop_reason values "
            "can be materialized; repeat for multiple reasons"
        ),
    )
    parser.add_argument(
        "--require-walk-chain-continuation",
        action="store_true",
        help=(
            "only materialize walk candidates whose terminal record is a prior "
            "materialized partial-terminal extension with matching gene, transcript, and side"
        ),
    )
    parser.add_argument(
        "--require-materialized-partial-terminal-source",
        action="store_true",
        help=(
            "only materialize candidates whose terminal record is a prior materialized "
            "partial-terminal extension with matching gene, transcript, and side"
        ),
    )
    parser.add_argument(
        "--allow-same-gene-exact-closed-materialized-terminal-source",
        action="store_true",
        help=(
            "with --require-materialized-partial-terminal-source, also accept a "
            "same-gene/same-side materialized terminal source without transcript "
            "overlap when the candidate is exact-closed and read-kmer-safe"
        ),
    )
    parser.add_argument(
        "--min-same-gene-exact-closed-materialized-terminal-source-chain-depth",
        type=int,
        default=1,
        help=(
            "minimum materialized terminal-extension chain depth required by "
            "--allow-same-gene-exact-closed-materialized-terminal-source"
        ),
    )
    parser.add_argument(
        "--allow-same-gene-near-closed-materialized-terminal-source",
        action="store_true",
        help=(
            "with --require-materialized-partial-terminal-source, also accept a "
            "same-gene/same-side materialized terminal source without transcript "
            "overlap when the candidate is near-closed and read-kmer-safe"
        ),
    )
    parser.add_argument(
        "--min-same-gene-near-closed-materialized-terminal-source-chain-depth",
        type=int,
        default=1,
        help=(
            "minimum materialized terminal-extension chain depth required by "
            "--allow-same-gene-near-closed-materialized-terminal-source"
        ),
    )
    parser.add_argument(
        "--max-same-gene-materialized-terminal-source-extension-bases",
        type=int,
        default=-1,
        help=(
            "when non-negative, cap extension_bases for same-gene materialized "
            "terminal source reuse without transcript overlap"
        ),
    )
    parser.add_argument(
        "--read-kmer-safety-k",
        type=int,
        default=0,
        help="check added terminal-extension context k-mers of this length; 0 disables",
    )
    parser.add_argument("--max-extension-novel-read-kmers", type=int, default=0)
    parser.add_argument("--min-extension-read-kmer-support-fraction", type=float, default=1.0)
    parser.add_argument(
        "--component-novel-kmer-k",
        type=int,
        default=0,
        help="k-mer size for extended-record component-novel pair-support checks; 0 disables",
    )
    parser.add_argument(
        "--min-component-novel-pair-support",
        type=int,
        default=2,
        help="minimum distinct read pairs required for a component-novel k-mer to count as supported",
    )
    parser.add_argument(
        "--min-component-novel-pair-supported-kmers",
        type=int,
        default=0,
        help=(
            "when component-novel k-mers exist, require at least this many to "
            "meet --min-component-novel-pair-support"
        ),
    )
    parser.add_argument(
        "--min-component-novel-pair-supported-fraction",
        type=float,
        default=0.0,
        help=(
            "when component-novel k-mers exist, require this fraction to meet "
            "--min-component-novel-pair-support"
        ),
    )
    parser.add_argument(
        "--secondary-min-component-novel-pair-supported-kmers",
        type=int,
        default=0,
        help=(
            "optional secondary pass rule: when positive, component-novel rows "
            "can pass with at least this many pair-supported k-mers and "
            "--secondary-min-component-novel-pair-supported-fraction"
        ),
    )
    parser.add_argument(
        "--secondary-min-component-novel-pair-supported-fraction",
        type=float,
        default=0.0,
        help=(
            "optional secondary pass-rule fraction paired with "
            "--secondary-min-component-novel-pair-supported-kmers"
        ),
    )
    parser.add_argument(
        "--min-candidate-read-support",
        type=int,
        default=0,
        help="require each terminal-extension candidate row to have at least this read_support before grouping",
    )
    parser.add_argument(
        "--min-candidate-support-margin",
        type=int,
        default=0,
        help=(
            "require read_support minus conflicting_read_count to be at least this value "
            "before grouping"
        ),
    )
    parser.add_argument(
        "--min-candidate-distant-support-margin",
        type=int,
        default=0,
        help=(
            "require read_support minus distant_conflicting_read_count to be at least "
            "this value before grouping"
        ),
    )
    parser.add_argument(
        "--min-candidate-mate-containment-support",
        type=int,
        default=0,
        help=(
            "require each read-extension candidate row to have at least this "
            "mate_containment_support before grouping; 0 disables this paired-evidence gate"
        ),
    )
    parser.add_argument(
        "--min-candidate-path-edge-count",
        type=int,
        default=0,
        help="require walk candidates to have at least this path_min_edge_count",
    )
    parser.add_argument(
        "--max-candidate-branch-points",
        type=int,
        default=-1,
        help=(
            "when non-negative, reject walk candidates with more branch_points than "
            "this before grouping"
        ),
    )
    parser.add_argument(
        "--min-candidate-branch-count-ratio",
        type=float,
        default=0.0,
        help=(
            "when positive, branch-bearing walk candidates must report at least this "
            "branch_min_count_ratio before grouping"
        ),
    )
    parser.add_argument(
        "--max-candidate-branch-second-count",
        type=int,
        default=-1,
        help=(
            "when non-negative, branch-bearing walk candidates must report at most this "
            "branch_max_second_count before grouping"
        ),
    )
    parser.add_argument(
        "--min-candidate-overlap-bases",
        type=int,
        default=0,
        help="require each candidate row to have at least this terminal overlap before grouping",
    )
    parser.add_argument(
        "--reject-full-status-min-overlap-candidates",
        action="store_true",
        help=(
            "reject full-status terminal-polishing rows whose overlap is only at "
            "the configured --min-candidate-overlap-bases floor"
        ),
    )
    parser.add_argument(
        "--reject-full-status-nonpositive-margin-candidates",
        action="store_true",
        help=(
            "reject full-status terminal-polishing rows whose support or distant "
            "support margin is not positive"
        ),
    )
    parser.add_argument(
        "--max-candidate-extension-bases",
        type=int,
        default=-1,
        help=(
            "when non-negative, reject candidate rows that add more than this "
            "many terminal-extension bases before grouping"
        ),
    )
    parser.add_argument(
        "--min-candidate-gap-closed-fraction",
        type=float,
        default=0.0,
        help=(
            "require each candidate row to close at least this fraction of its terminal gap "
            "before grouping"
        ),
    )
    parser.add_argument(
        "--min-candidate-gap-closed-bases",
        type=int,
        default=0,
        help=(
            "require each candidate row to close at least this many terminal-gap bases "
            "before grouping"
        ),
    )
    parser.add_argument(
        "--max-candidate-gap-overrun-bases",
        type=int,
        default=-1,
        help=(
            "when non-negative, reject candidate rows whose extension exceeds the "
            "reported terminal gap by more than this many bases"
        ),
    )
    parser.add_argument(
        "--max-candidate-trim-overrun-bases",
        type=int,
        default=-1,
        help=(
            "when non-negative, trim candidate extensions that exceed their "
            "reported terminal gap by at most this many bases before gap gates"
        ),
    )
    parser.add_argument(
        "--max-candidate-gap-remaining-bases",
        type=int,
        default=-1,
        help=(
            "when non-negative, reject candidate rows whose reported terminal gap "
            "would still have more than this many bases after extension"
        ),
    )
    parser.add_argument(
        "--min-equivalent-candidate-transcripts",
        type=int,
        default=0,
        help=(
            "after grouping equivalent extended sequences, require the grouped candidate "
            "to cover at least this many unique transcript IDs"
        ),
    )
    parser.add_argument(
        "--allow-existing-sequence-source-absorption",
        action="store_true",
        help=(
            "when an accepted extension sequence is already present exactly in "
            "another record, drop the source terminal record instead of skipping "
            "the candidate"
        ),
    )
    parser.add_argument(
        "--scan-revcomp-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="include observed and reverse-complement read orientations in read-kmer safety",
    )
    parser.add_argument(
        "--suppress-extended-terminal-records",
        action="store_true",
        help="omit input terminal records when an applied extension contains the source sequence",
    )
    parser.add_argument(
        "--suppress-extended-terminal-records-promotion-reason",
        action="append",
        default=[],
        help=(
            "with --suppress-extended-terminal-records, suppress only applied "
            "extensions carrying this read/component promotion or bypass reason; "
            "may be repeated. When omitted, all source-contained applied "
            "extensions remain suppressible."
        ),
    )
    parser.add_argument(
        "--preserve-suppressed-terminal-record",
        action="append",
        default=[],
        help=(
            "with --suppress-extended-terminal-records, keep this terminal "
            "record even if the applied extension would otherwise suppress it; "
            "may be repeated for delta-guarded source replacement"
        ),
    )
    parser.add_argument("--record-prefix", default="partial_terminal_extension")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--applied-out", required=True, type=Path)
    parser.add_argument(
        "--selected-out",
        type=Path,
        help="optional applied-only TSV sidecar for replay-delta accounting",
    )
    parser.add_argument("--summary-out", required=True, type=Path)
    args = parser.parse_args()
    apply_materialization_preset(args)

    if args.read_kmer_safety_k < 0:
        parser.error("--read-kmer-safety-k must be non-negative")
    if args.component_novel_kmer_k < 0:
        parser.error("--component-novel-kmer-k must be non-negative")
    if args.min_component_novel_pair_support < 1:
        parser.error("--min-component-novel-pair-support must be positive")
    if args.min_component_novel_pair_supported_kmers < 0:
        parser.error("--min-component-novel-pair-supported-kmers must be non-negative")
    if args.min_component_novel_pair_supported_fraction < 0:
        parser.error("--min-component-novel-pair-supported-fraction must be non-negative")
    if args.secondary_min_component_novel_pair_supported_kmers < 0:
        parser.error("--secondary-min-component-novel-pair-supported-kmers must be non-negative")
    if args.secondary_min_component_novel_pair_supported_fraction < 0:
        parser.error(
            "--secondary-min-component-novel-pair-supported-fraction must be non-negative"
        )
    if args.allow_component_novel_pair_supported and args.component_novel_kmer_k <= 0:
        parser.error("--allow-component-novel-pair-supported requires --component-novel-kmer-k > 0")
    if args.min_near_closed_read_kmer_safe_gap_closed_fraction < 0:
        parser.error("--min-near-closed-read-kmer-safe-gap-closed-fraction must be non-negative")
    if args.max_near_closed_read_kmer_safe_gap_remaining_bases < -1:
        parser.error("--max-near-closed-read-kmer-safe-gap-remaining-bases must be at least -1")
    if args.min_near_exact_chained_read_kmer_safe_gap_closed_fraction < 0:
        parser.error(
            "--min-near-exact-chained-read-kmer-safe-gap-closed-fraction must be non-negative"
        )
    if args.max_near_exact_chained_read_kmer_safe_gap_remaining_bases < 0:
        parser.error(
            "--max-near-exact-chained-read-kmer-safe-gap-remaining-bases must be non-negative"
        )
    if args.min_near_full_conflict_free_read_kmer_safe_support < 0:
        parser.error(
            "--min-near-full-conflict-free-read-kmer-safe-support must be non-negative"
        )
    if args.min_near_full_conflict_free_read_kmer_safe_gap_closed_fraction < 0:
        parser.error(
            "--min-near-full-conflict-free-read-kmer-safe-gap-closed-fraction must be non-negative"
        )
    if args.min_near_full_conflict_free_read_kmer_safe_extension_bases < 0:
        parser.error(
            "--min-near-full-conflict-free-read-kmer-safe-extension-bases must be non-negative"
        )
    if args.max_near_full_conflict_free_read_kmer_safe_gap_remaining_bases < 0:
        parser.error(
            "--max-near-full-conflict-free-read-kmer-safe-gap-remaining-bases must be non-negative"
        )
    if args.min_left_near_full_singleton_read_kmer_safe_overlap_bases < 1:
        parser.error(
            "--min-left-near-full-singleton-read-kmer-safe-overlap-bases must be positive"
        )
    if args.min_left_near_full_singleton_read_kmer_safe_gap_closed_fraction < 0:
        parser.error(
            "--min-left-near-full-singleton-read-kmer-safe-gap-closed-fraction must be non-negative"
        )
    if args.min_left_near_full_singleton_read_kmer_safe_extension_bases < 0:
        parser.error(
            "--min-left-near-full-singleton-read-kmer-safe-extension-bases must be non-negative"
        )
    if (
        args.max_left_near_full_singleton_read_kmer_safe_extension_bases
        < args.min_left_near_full_singleton_read_kmer_safe_extension_bases
    ):
        parser.error(
            "--max-left-near-full-singleton-read-kmer-safe-extension-bases must be at least the singleton minimum"
        )
    if args.max_left_near_full_singleton_read_kmer_safe_gap_remaining_bases < 0:
        parser.error(
            "--max-left-near-full-singleton-read-kmer-safe-gap-remaining-bases must be non-negative"
        )
    if args.min_left_tiny_gap_singleton_read_kmer_safe_overlap_bases < 1:
        parser.error(
            "--min-left-tiny-gap-singleton-read-kmer-safe-overlap-bases must be positive"
        )
    if args.min_left_tiny_gap_singleton_read_kmer_safe_gap_closed_fraction < 0:
        parser.error(
            "--min-left-tiny-gap-singleton-read-kmer-safe-gap-closed-fraction must be non-negative"
        )
    if args.min_left_tiny_gap_singleton_read_kmer_safe_extension_bases < 0:
        parser.error(
            "--min-left-tiny-gap-singleton-read-kmer-safe-extension-bases must be non-negative"
        )
    if (
        args.max_left_tiny_gap_singleton_read_kmer_safe_extension_bases
        < args.min_left_tiny_gap_singleton_read_kmer_safe_extension_bases
    ):
        parser.error(
            "--max-left-tiny-gap-singleton-read-kmer-safe-extension-bases must be at least the tiny-gap minimum"
        )
    if args.max_left_tiny_gap_singleton_read_kmer_safe_gap_remaining_bases < 0:
        parser.error(
            "--max-left-tiny-gap-singleton-read-kmer-safe-gap-remaining-bases must be non-negative"
        )
    if args.min_bounded_terminal_walk_read_kmer_safe_edge_count < 1:
        parser.error(
            "--min-bounded-terminal-walk-read-kmer-safe-edge-count must be positive"
        )
    if args.min_bounded_terminal_walk_read_kmer_safe_gap_closed_fraction < 0:
        parser.error(
            "--min-bounded-terminal-walk-read-kmer-safe-gap-closed-fraction must be non-negative"
        )
    if args.min_bounded_terminal_walk_read_kmer_safe_extension_bases < 0:
        parser.error(
            "--min-bounded-terminal-walk-read-kmer-safe-extension-bases must be non-negative"
        )
    if args.max_bounded_terminal_walk_read_kmer_safe_gap_remaining_bases < 0:
        parser.error(
            "--max-bounded-terminal-walk-read-kmer-safe-gap-remaining-bases must be non-negative"
        )
    if args.min_long_gap_terminal_walk_read_kmer_safe_edge_count < 1:
        parser.error(
            "--min-long-gap-terminal-walk-read-kmer-safe-edge-count must be positive"
        )
    if args.min_long_gap_terminal_walk_read_kmer_safe_extension_bases < 0:
        parser.error(
            "--min-long-gap-terminal-walk-read-kmer-safe-extension-bases must be non-negative"
        )
    if args.max_long_gap_terminal_walk_read_kmer_safe_gap_remaining_bases < 0:
        parser.error(
            "--max-long-gap-terminal-walk-read-kmer-safe-gap-remaining-bases must be non-negative"
        )
    if args.min_long_left_terminal_walk_read_kmer_safe_edge_count < 1:
        parser.error(
            "--min-long-left-terminal-walk-read-kmer-safe-edge-count must be positive"
        )
    if args.min_long_left_terminal_walk_read_kmer_safe_extension_bases < 0:
        parser.error(
            "--min-long-left-terminal-walk-read-kmer-safe-extension-bases must be non-negative"
        )
    if args.max_long_left_terminal_walk_read_kmer_safe_gap_remaining_bases < 0:
        parser.error(
            "--max-long-left-terminal-walk-read-kmer-safe-gap-remaining-bases must be non-negative"
        )
    if args.min_short_left_terminal_walk_read_kmer_safe_edge_count < 1:
        parser.error(
            "--min-short-left-terminal-walk-read-kmer-safe-edge-count must be positive"
        )
    if args.min_short_left_terminal_walk_read_kmer_safe_extension_bases < 0:
        parser.error(
            "--min-short-left-terminal-walk-read-kmer-safe-extension-bases must be non-negative"
        )
    if (
        args.max_short_left_terminal_walk_read_kmer_safe_extension_bases
        < args.min_short_left_terminal_walk_read_kmer_safe_extension_bases
    ):
        parser.error(
            "--max-short-left-terminal-walk-read-kmer-safe-extension-bases must be at least the short-left minimum"
        )
    if args.max_short_left_terminal_walk_read_kmer_safe_gap_remaining_bases < 0:
        parser.error(
            "--max-short-left-terminal-walk-read-kmer-safe-gap-remaining-bases must be non-negative"
        )
    if args.min_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases < 0:
        parser.error(
            "--min-single-edge-short-left-terminal-walk-read-kmer-safe-extension-bases must be non-negative"
        )
    if (
        args.max_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases
        < args.min_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases
    ):
        parser.error(
            "--max-single-edge-short-left-terminal-walk-read-kmer-safe-extension-bases must be at least the single-edge minimum"
        )
    if args.max_single_edge_short_left_terminal_walk_read_kmer_safe_gap_remaining_bases < 0:
        parser.error(
            "--max-single-edge-short-left-terminal-walk-read-kmer-safe-gap-remaining-bases must be non-negative"
        )
    if args.min_trimmed_terminal_walk_exact_read_kmer_safe_edge_count < 1:
        parser.error(
            "--min-trimmed-terminal-walk-exact-read-kmer-safe-edge-count must be positive"
        )
    if args.max_trimmed_terminal_walk_exact_read_kmer_safe_overrun_bases < 0:
        parser.error(
            "--max-trimmed-terminal-walk-exact-read-kmer-safe-overrun-bases must be non-negative"
        )
    if args.min_strong_pair_read_kmer_safe_support < 0:
        parser.error("--min-strong-pair-read-kmer-safe-support must be non-negative")
    if args.min_strong_pair_read_kmer_safe_support_margin < 0:
        parser.error(
            "--min-strong-pair-read-kmer-safe-support-margin must be non-negative"
        )
    if args.min_strong_pair_read_kmer_safe_mate_containment_support < 0:
        parser.error(
            "--min-strong-pair-read-kmer-safe-mate-containment-support must be non-negative"
        )
    if args.min_strong_pair_read_kmer_safe_gap_closed_fraction < 0:
        parser.error(
            "--min-strong-pair-read-kmer-safe-gap-closed-fraction must be non-negative"
        )
    if args.min_strong_pair_read_kmer_safe_extension_bases < 0:
        parser.error(
            "--min-strong-pair-read-kmer-safe-extension-bases must be non-negative"
        )
    if args.max_strong_pair_read_kmer_safe_gap_remaining_bases < 0:
        parser.error(
            "--max-strong-pair-read-kmer-safe-gap-remaining-bases must be non-negative"
        )
    if args.min_append_rechained_conflict_free_singleton_terminal_depth < 1:
        parser.error(
            "--min-append-rechained-conflict-free-singleton-terminal-depth must be positive"
        )
    if args.min_append_near_closed_conflict_free_singleton_gap_closed_fraction < 0:
        parser.error(
            "--min-append-near-closed-conflict-free-singleton-gap-closed-fraction must be non-negative"
        )
    if args.max_append_near_closed_conflict_free_singleton_gap_remaining_bases < 0:
        parser.error(
            "--max-append-near-closed-conflict-free-singleton-gap-remaining-bases must be non-negative"
        )
    if args.min_append_near_closed_conflict_free_singleton_extension_bases < 0:
        parser.error(
            "--min-append-near-closed-conflict-free-singleton-extension-bases must be non-negative"
        )
    if args.max_exact_closed_read_kmer_safe_mate_confirmed_singleton_bases < -1:
        parser.error(
            "--max-exact-closed-read-kmer-safe-mate-confirmed-singleton-bases must be at least -1"
        )
    if args.max_exact_closed_read_kmer_safe_mate_confirmed_support < 1:
        parser.error(
            "--max-exact-closed-read-kmer-safe-mate-confirmed-support must be positive"
        )
    if args.max_exact_closed_read_kmer_safe_trim_overrun_bases < -1:
        parser.error(
            "--max-exact-closed-read-kmer-safe-trim-overrun-bases must be at least -1"
        )
    if args.max_near_closed_read_kmer_safe_mate_confirmed_support < 1:
        parser.error(
            "--max-near-closed-read-kmer-safe-mate-confirmed-support must be positive"
        )
    if args.min_near_closed_read_kmer_safe_mate_containment_support < 1:
        parser.error(
            "--min-near-closed-read-kmer-safe-mate-containment-support must be positive"
        )
    if args.max_near_closed_read_kmer_safe_mate_confirmed_extension_bases < -1:
        parser.error(
            "--max-near-closed-read-kmer-safe-mate-confirmed-extension-bases must be at least -1"
        )
    if args.min_append_bounded_conflict_strong_pair_read_support < 0:
        parser.error(
            "--min-append-bounded-conflict-strong-pair-read-support must be non-negative"
        )
    if args.min_append_bounded_conflict_strong_pair_support_margin < 0:
        parser.error(
            "--min-append-bounded-conflict-strong-pair-support-margin must be non-negative"
        )
    if args.min_append_bounded_conflict_strong_pair_mate_containment_support < 0:
        parser.error(
            "--min-append-bounded-conflict-strong-pair-mate-containment-support must be non-negative"
        )
    if args.min_append_bounded_conflict_strong_pair_gap_closed_fraction < 0:
        parser.error(
            "--min-append-bounded-conflict-strong-pair-gap-closed-fraction must be non-negative"
        )
    if args.min_append_bounded_conflict_strong_pair_extension_bases < 0:
        parser.error(
            "--min-append-bounded-conflict-strong-pair-extension-bases must be non-negative"
        )
    if args.max_append_bounded_conflict_strong_pair_gap_remaining_bases < 0:
        parser.error(
            "--max-append-bounded-conflict-strong-pair-gap-remaining-bases must be non-negative"
        )
    if args.max_append_bounded_conflict_strong_pair_conflicting_reads < 0:
        parser.error(
            "--max-append-bounded-conflict-strong-pair-conflicting-reads must be non-negative"
        )
    if args.max_append_bounded_conflict_strong_pair_distant_conflicting_reads < 0:
        parser.error(
            "--max-append-bounded-conflict-strong-pair-distant-conflicting-reads must be non-negative"
        )
    if args.min_append_chained_bounded_conflict_terminal_depth < 1:
        parser.error(
            "--min-append-chained-bounded-conflict-terminal-depth must be positive"
        )
    if (
        args.min_same_gene_exact_closed_materialized_terminal_source_chain_depth
        < 1
    ):
        parser.error(
            "--min-same-gene-exact-closed-materialized-terminal-source-chain-depth "
            "must be positive"
        )
    if (
        args.min_same_gene_near_closed_materialized_terminal_source_chain_depth
        < 1
    ):
        parser.error(
            "--min-same-gene-near-closed-materialized-terminal-source-chain-depth "
            "must be positive"
        )
    if args.max_same_gene_materialized_terminal_source_extension_bases < -1:
        parser.error(
            "--max-same-gene-materialized-terminal-source-extension-bases must be at least -1"
        )
    if args.max_trimmed_strong_pair_exact_read_kmer_safe_overrun_bases < 0:
        parser.error(
            "--max-trimmed-strong-pair-exact-read-kmer-safe-overrun-bases must be non-negative"
        )
    if args.min_candidate_read_support < 0:
        parser.error("--min-candidate-read-support must be non-negative")
    if args.min_candidate_support_margin < 0:
        parser.error("--min-candidate-support-margin must be non-negative")
    if args.min_candidate_distant_support_margin < 0:
        parser.error("--min-candidate-distant-support-margin must be non-negative")
    if args.min_candidate_mate_containment_support < 0:
        parser.error("--min-candidate-mate-containment-support must be non-negative")
    if args.min_candidate_path_edge_count < 0:
        parser.error("--min-candidate-path-edge-count must be non-negative")
    if args.max_candidate_branch_points < -1:
        parser.error("--max-candidate-branch-points must be at least -1")
    if args.min_candidate_branch_count_ratio < 0:
        parser.error("--min-candidate-branch-count-ratio must be non-negative")
    if args.max_candidate_branch_second_count < -1:
        parser.error("--max-candidate-branch-second-count must be at least -1")
    if args.min_candidate_overlap_bases < 0:
        parser.error("--min-candidate-overlap-bases must be non-negative")
    if args.max_candidate_extension_bases < -1:
        parser.error("--max-candidate-extension-bases must be at least -1")
    if args.min_candidate_gap_closed_fraction < 0:
        parser.error("--min-candidate-gap-closed-fraction must be non-negative")
    if args.min_candidate_gap_closed_bases < 0:
        parser.error("--min-candidate-gap-closed-bases must be non-negative")
    if args.max_candidate_gap_overrun_bases < -1:
        parser.error("--max-candidate-gap-overrun-bases must be at least -1")
    if args.max_candidate_trim_overrun_bases < -1:
        parser.error("--max-candidate-trim-overrun-bases must be at least -1")
    if args.max_candidate_gap_remaining_bases < -1:
        parser.error("--max-candidate-gap-remaining-bases must be at least -1")
    if args.min_equivalent_candidate_transcripts < 0:
        parser.error("--min-equivalent-candidate-transcripts must be non-negative")
    if args.read_kmer_safety_k > 0 and not args.left and not args.right:
        parser.error("--read-kmer-safety-k requires --left or --right reads")
    if args.component_novel_kmer_k > 0 and not args.left and not args.right:
        parser.error("--component-novel-kmer-k requires --left or --right reads")

    records = read_fasta(args.component_fasta)
    read_records: list[ReadRecord] = []
    if args.left:
        read_records.extend(read_fastx_records(args.left))
    if args.right:
        read_records.extend(read_fastx_records(args.right))
    reads = [record.seq for record in read_records]
    read_kmers = build_read_kmer_set(reads, args.read_kmer_safety_k, args.scan_revcomp_reads)
    component_kmers = build_component_kmer_set(
        records, args.component_novel_kmer_k, args.scan_revcomp_reads
    )
    read_kmer_pair_counts = build_read_kmer_pair_counts(
        read_records, args.component_novel_kmer_k, args.scan_revcomp_reads
    )
    candidates = [
        row
        for row in read_tsv(args.terminal_extensions)
        if candidate_status_allowed(row, args.allow_walk_candidates)
        and (not args.label or row.get("label", "") == args.label)
        and (args.side == "both" or row.get("terminal_side", "") == args.side)
        and candidate_filter_allowed(row, args)
    ]
    output, applied, suppressed = materialize(
        records, candidates, read_kmers, component_kmers, read_kmer_pair_counts, args
    )
    write_fasta(args.out, output)
    write_tsv(args.applied_out, applied, APPLIED_FIELDS)
    if args.selected_out:
        write_tsv(args.selected_out, applied_only_rows(applied), APPLIED_FIELDS)
    write_tsv(
        args.summary_out,
        [summary_row(records, candidates, output, applied, suppressed, args)],
        SUMMARY_FIELDS,
    )
    return 0


def apply_materialization_preset(args: argparse.Namespace) -> None:
    if args.materialization_preset == "manual":
        return
    if args.materialization_preset in {
        "near-full-gap75-selected",
        "near-full-gap75-branch-prefix35-selected",
    }:
        args.require_safe = False
        args.allow_walk_candidates = True
        args.allow_walk_stop_reason = ["dead_end", "dominant_branch_dead_end"]
        args.min_candidate_path_edge_count = 1
        args.max_candidate_branch_points = 2
        args.min_candidate_branch_count_ratio = 2.0
        args.max_candidate_branch_second_count = 1
        args.max_candidate_extension_bases = 300
        args.min_candidate_gap_closed_fraction = 0.75
        args.max_candidate_gap_overrun_bases = 0
    if args.materialization_preset == "near-full-gap75-branch-prefix35-selected":
        args.allow_walk_stop_reason = [
            "dead_end",
            "dominant_branch_dead_end",
            "dominant_branch_ambiguous_prefix",
            "dominant_branch_ambiguous_prefix_gap_bound",
        ]
        args.min_candidate_branch_count_ratio = 2.0
        args.min_candidate_gap_closed_fraction = 0.35


def applied_only_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [row for row in rows if row.get("status") == "applied"]


def materialize(
    records: list[FastaRecord],
    candidates: list[dict[str, str]],
    read_kmers: set[str],
    component_kmers: set[str],
    read_kmer_pair_counts: dict[str, int],
    args: argparse.Namespace,
) -> tuple[list[FastaRecord], list[dict[str, str]], list[FastaRecord]]:
    by_name = {record.name: record for record in records}
    seen_sequence_names = {record.seq: record.name for record in records}
    used_names = set(by_name)
    output = list(records)
    applied_rows: list[dict[str, str]] = []
    applied_count = 0
    prepared: list[PreparedCandidate] = []
    suppressed_names: set[str] = set()

    for row in candidates:
        terminal = by_name.get(row.get("terminal_record", ""))
        if terminal is None:
            applied_rows.append(report_row(row, "", "missing_record", "missing_terminal_record"))
            continue
        terminal_seq = orient_sequence(terminal.seq, row.get("record_orientation", "+"))
        if terminal_seq is None:
            applied_rows.append(report_row(row, "", "unsupported_orientation", "unsupported_orientation"))
            continue
        row = trim_candidate_extension_to_gap(row, effective_trim_overrun_cap(row, args))
        row = dict(row)
        row["_terminal_materialized_chain_depth"] = str(
            terminal_materialized_chain_depth(terminal, by_name)
        )
        seq = extended_sequence(terminal_seq, row)
        safety = extension_read_kmer_safety(terminal_seq, row, read_kmers, args)
        component_novel_evidence = component_novel_pair_evidence(
            seq, component_kmers, read_kmer_pair_counts, args
        )
        read_kmer_promotion_reason = read_kmer_safe_promotion_reason(row, safety, args)
        if read_kmer_promotion_reason:
            row = dict(row)
            row["read_kmer_safe_promotion_reason"] = read_kmer_promotion_reason
        component_novel_promotion_reason = component_novel_pair_support_promotion_reason(
            row, component_novel_evidence, args
        )
        if component_novel_promotion_reason:
            row = dict(row)
            row["component_novel_pair_support_promotion_reason"] = (
                component_novel_promotion_reason
            )
        support_bypass_reason = ""
        if candidate_support_gate_would_fail(row, args):
            support_bypass_reason = support_gate_bypass_reason(row, safety, args)
            if support_bypass_reason:
                row = dict(row)
                row["support_bypass_reason"] = support_bypass_reason
        if (
            candidate_read_support(row) < args.min_candidate_read_support
            and not support_bypass_reason
        ):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_support",
                    "min_candidate_read_support",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if (
            candidate_support_margin(row) < args.min_candidate_support_margin
            and not support_bypass_reason
        ):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_support_margin",
                    "min_candidate_support_margin",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if (
            candidate_distant_support_margin(row) < args.min_candidate_distant_support_margin
            and not support_bypass_reason
        ):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_distant_support_margin",
                    "min_candidate_distant_support_margin",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if candidate_mate_containment_support(row) < args.min_candidate_mate_containment_support:
            mate_bypass_reason = mate_containment_bypass_reason(row, safety, args)
            if not mate_bypass_reason:
                applied_rows.append(
                    report_row(
                        row,
                        "",
                        "filtered_mate_containment",
                        "min_candidate_mate_containment_support",
                        safety,
                        component_novel_evidence,
                    )
                )
                continue
            row = dict(row)
            row["mate_containment_bypass_reason"] = mate_bypass_reason
        if candidate_path_edge_count(row) < args.min_candidate_path_edge_count:
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_path_edge",
                    "min_candidate_path_edge_count",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if not candidate_walk_stop_reason_allowed(row, args.allow_walk_stop_reason):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_walk_stop_reason",
                    "allow_walk_stop_reason",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if not candidate_walk_chain_continuation_allowed(
            row, terminal, args.require_walk_chain_continuation
        ):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_walk_chain_continuation",
                    "require_walk_chain_continuation",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if not candidate_materialized_partial_terminal_source_allowed(
            row,
            terminal,
            args,
        ):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_materialized_partial_terminal_source",
                    "require_materialized_partial_terminal_source",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if not candidate_branch_metadata_allowed(row, args):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_branch",
                    "candidate_branch_metadata",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if parse_int(row.get("overlap_bases", "0")) < args.min_candidate_overlap_bases:
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_overlap",
                    "min_candidate_overlap_bases",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if full_status_min_overlap_candidate(row, args):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_full_status_min_overlap",
                    "reject_full_status_min_overlap_candidates",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if full_status_nonpositive_margin_candidate(row, args):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_full_status_nonpositive_margin",
                    "reject_full_status_nonpositive_margin_candidates",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if (
            args.max_candidate_extension_bases >= 0
            and candidate_extension_bases(row) > args.max_candidate_extension_bases
        ):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_extension_bases",
                    "max_candidate_extension_bases",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if candidate_gap_closed_fraction(row) < args.min_candidate_gap_closed_fraction:
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_gap_closed",
                    "min_candidate_gap_closed_fraction",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if candidate_gap_closed_bases(row) < args.min_candidate_gap_closed_bases:
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_gap_closed_bases",
                    "min_candidate_gap_closed_bases",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if (
            args.max_candidate_gap_overrun_bases >= 0
            and candidate_gap_overrun_bases(row) > args.max_candidate_gap_overrun_bases
        ):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_gap_overrun",
                    "max_candidate_gap_overrun_bases",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if (
            args.max_candidate_gap_remaining_bases >= 0
            and candidate_gap_remaining_bases(row) > args.max_candidate_gap_remaining_bases
        ):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_gap_remaining",
                    "max_candidate_gap_remaining_bases",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if (
            args.require_safe
            and not has_role(row, "safe")
            and not read_kmer_promotion_reason
            and not component_novel_promotion_reason
        ):
            status = (
                "component_novel_pair_support_unsafe"
                if args.allow_component_novel_pair_supported
                and args.component_novel_kmer_k > 0
                and not component_novel_evidence.passes
                else "filtered_role"
            )
            reason = (
                "component_novel_pair_support_failed"
                if status == "component_novel_pair_support_unsafe"
                else "safe_role_required"
            )
            applied_rows.append(
                report_row(row, "", status, reason, safety, component_novel_evidence)
            )
            continue
        if args.read_kmer_safety_k > 0 and not safety.passes:
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "read_kmer_unsafe",
                    "extension_read_kmer_safety_failed",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if not seq:
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "missing_record",
                    "empty_extension_sequence",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        prepared.append(PreparedCandidate(row, seq, safety, component_novel_evidence))

    for group in group_equivalent_candidates(prepared):
        primary = group[0]
        row = aggregate_candidate_rows([item.row for item in group])
        safety = primary.safety
        component_novel_evidence = primary.component_novel_evidence
        if (
            row.get("read_kmer_safe_promotion_reason", "")
            in APPEND_CONFLICT_FREE_SINGLETON_PROMOTION_REASONS
            and candidate_transcript_count(row) != 1
        ):
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_equivalent_transcripts",
                    "singleton_equivalent_candidate_transcripts",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if candidate_transcript_count(row) < args.min_equivalent_candidate_transcripts:
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "filtered_equivalent_transcripts",
                    "min_equivalent_candidate_transcripts",
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        existing_sequence_name = seen_sequence_names.get(primary.seq, "")
        if existing_sequence_name:
            terminal = by_name.get(primary.row.get("terminal_record", ""))
            if (
                args.allow_existing_sequence_source_absorption
                and terminal is not None
                and terminal.name != existing_sequence_name
                and source_contained_by_extension(terminal.seq, primary.seq)
            ):
                suppressed_names.add(terminal.name)
                absorbed = dict(row)
                absorbed["existing_sequence_absorbed"] = "true"
                applied_rows.append(
                    report_row(
                        absorbed,
                        existing_sequence_name,
                        "applied",
                        "",
                        safety,
                        component_novel_evidence,
                    )
                )
                continue
            applied_rows.append(
                report_row(
                    row,
                    "",
                    "existing_sequence",
                    "extended_sequence_already_present",
                    safety,
                    component_novel_evidence,
                )
            )
            continue

        applied_count += 1
        output_name = next_output_name(args.record_prefix, applied_count, used_names)
        used_names.add(output_name)
        seen_sequence_names[primary.seq] = output_name
        output.append(FastaRecord(extended_header(output_name, row, len(primary.seq)), primary.seq))
        applied_rows.append(
            report_row(row, output_name, "applied", "", safety, component_novel_evidence)
        )
        terminal = by_name.get(primary.row.get("terminal_record", ""))
        if (
            terminal_suppression_allowed(row, args)
            and terminal is not None
            and source_contained_by_extension(terminal.seq, primary.seq)
        ):
            suppressed_names.add(terminal.name)

    suppressed_records = [record for record in records if record.name in suppressed_names]
    if suppressed_names:
        output = [record for record in output if record.name not in suppressed_names]
    return output, applied_rows, suppressed_records


def source_contained_by_extension(source_seq: str, extended_seq: str) -> bool:
    source = source_seq.upper()
    extended = extended_seq.upper()
    return source in extended or reverse_complement(source) in extended


def terminal_suppression_allowed(row: dict[str, str], args: argparse.Namespace) -> bool:
    if not args.suppress_extended_terminal_records:
        return False
    preserved_records = set(args.preserve_suppressed_terminal_record or [])
    if row.get("terminal_record", "") in preserved_records:
        return False
    allowed_reasons = set(args.suppress_extended_terminal_records_promotion_reason or [])
    if not allowed_reasons:
        return True
    row_reasons = {
        row.get("read_kmer_safe_promotion_reason", ""),
        row.get("component_novel_pair_support_promotion_reason", ""),
        row.get("support_bypass_reason", ""),
        row.get("mate_containment_bypass_reason", ""),
    }
    return bool(allowed_reasons & row_reasons)


def terminal_materialized_chain_depth(
    terminal: FastaRecord,
    by_name: dict[str, FastaRecord],
) -> int:
    depth = 0
    current = terminal
    seen = {terminal.name}
    while header_flag(current.header, "materialized_partial_terminal_extension"):
        depth += 1
        source_name = header_value(current.header, "terminal_record")
        if not source_name or source_name in seen:
            break
        source = by_name.get(source_name)
        if source is None:
            break
        seen.add(source_name)
        current = source
    return depth


def header_flag(header: str, key: str) -> bool:
    return header_value(header, key).lower() == "true"


def header_value(header: str, key: str) -> str:
    match = re.search(rf"(?:^|\s){re.escape(key)}=([^\s]+)", header)
    return match.group(1) if match else ""


def group_equivalent_candidates(candidates: list[PreparedCandidate]) -> list[list[PreparedCandidate]]:
    groups: list[list[PreparedCandidate]] = []
    index_by_seq: dict[str, int] = {}
    for candidate in candidates:
        group_idx = index_by_seq.get(candidate.seq)
        if group_idx is None:
            index_by_seq[candidate.seq] = len(groups)
            groups.append([candidate])
        else:
            groups[group_idx].append(candidate)
    return groups


def aggregate_candidate_rows(rows: list[dict[str, str]]) -> dict[str, str]:
    primary = dict(rows[0])
    primary["candidate_id"] = unique_join(row.get("candidate_id", "") for row in rows)
    primary["transcript"] = unique_join(row.get("transcript", "") for row in rows)
    primary["guard_roles"] = role_join(row.get("guard_roles", "") for row in rows)
    promotion_reasons = {
        row.get("read_kmer_safe_promotion_reason", "") for row in rows
    }
    if (
        "chained_trimmed_exact_strong_pair_read_kmer_safe_terminal_extension"
        in promotion_reasons
    ):
        primary["read_kmer_safe_promotion_reason"] = (
            "chained_trimmed_exact_strong_pair_read_kmer_safe_terminal_extension"
        )
    primary["read_support"] = max_int_string(candidate_read_support(row) for row in rows)
    for field in ("overlap_bases", "extension_bases", "gap_bases"):
        primary[field] = max_int_string(row.get(field, "") for row in rows)
    primary["gap_overrun_bases"] = max_int_string(candidate_gap_overrun_bases(row) for row in rows)
    primary["gap_remaining_bases"] = max_int_string(
        candidate_gap_remaining_bases(row) for row in rows
    )
    primary["conflicting_read_count"] = max_int_string(row.get("conflicting_read_count", "") for row in rows)
    primary["support_margin"] = max_int_string(candidate_support_margin(row) for row in rows)
    primary["path_min_edge_count"] = max_int_string(candidate_path_edge_count(row) for row in rows)
    primary["branch_points"] = max_int_string(candidate_branch_points(row) for row in rows)
    primary["branch_min_count_ratio"] = min_float_string(
        row.get("branch_min_count_ratio", "") for row in rows
    )
    primary["branch_max_second_count"] = max_int_string(
        candidate_branch_max_second_count(row) for row in rows
    )
    primary["near_conflicting_read_count"] = max_int_string(
        row.get("near_conflicting_read_count", "") for row in rows
    )
    primary["distant_conflicting_read_count"] = max_int_string(
        distant_conflicting_read_count(row) for row in rows
    )
    primary["distant_support_margin"] = max_int_string(
        candidate_distant_support_margin(row) for row in rows
    )
    primary["mate_containment_support"] = max_int_string(
        candidate_mate_containment_support(row) for row in rows
    )
    return primary


def extension_read_kmer_safety(
    terminal_seq: str,
    row: dict[str, str],
    read_kmers: set[str],
    args: argparse.Namespace,
) -> ReadKmerSafety:
    k = args.read_kmer_safety_k
    if k <= 0:
        return ReadKmerSafety("disabled", 0, 0, 0, 1.0)
    context = extension_context(terminal_seq, row, k)
    context_kmers = kmers(context, k)
    if not context_kmers:
        return ReadKmerSafety("pass", k, 0, 0, 1.0)
    supported = len(context_kmers & read_kmers)
    novel = len(context_kmers) - supported
    fraction = supported / len(context_kmers)
    status = (
        "pass"
        if novel <= args.max_extension_novel_read_kmers
        and fraction >= args.min_extension_read_kmer_support_fraction
        else "fail"
    )
    return ReadKmerSafety(status, k, len(context_kmers), novel, fraction)


def extension_context(terminal_seq: str, row: dict[str, str], k: int) -> str:
    extension = row.get("extension_sequence", "").upper()
    flank = max(0, k - 1)
    if row.get("terminal_side", "") == "left":
        return extension + terminal_seq[:flank]
    return terminal_seq[-flank:] + extension


def read_kmer_safe_promotion_reason(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> str:
    if has_role(row, "safe") or args.read_kmer_safety_k <= 0 or not safety.passes:
        return ""
    if args.allow_read_kmer_safe:
        return "read_kmer_safe"
    if (
        args.allow_chained_trimmed_exact_strong_pair_read_kmer_safe_terminal_extension
        and chained_trimmed_exact_strong_pair_read_kmer_safe_terminal_extension(
            row, args
        )
    ):
        return "chained_trimmed_exact_strong_pair_read_kmer_safe_terminal_extension"
    if (
        args.allow_trimmed_strong_pair_exact_read_kmer_safe_terminal_extension
        and trimmed_strong_pair_exact_read_kmer_safe_terminal_extension(row, args)
    ):
        return "trimmed_strong_pair_exact_read_kmer_safe_terminal_extension"
    if (
        args.allow_chained_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension
        and chained_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension(
            row, args
        )
    ):
        return "chained_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension"
    if (
        args.allow_append_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension
        and append_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension(
            row, args
        )
    ):
        return "append_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension"
    if (
        args.allow_append_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension
        and append_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension(
            row, args
        )
    ):
        return "append_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension"
    if (
        args.allow_append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension
        and append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension(
            row, args
        )
    ):
        return "append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension"
    if (
        args.allow_append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension
        and append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension(
            row, args
        )
    ):
        return "append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension"
    if (
        args.allow_append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension
        and append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension(
            row, args
        )
    ):
        return "append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension"
    if (
        args.allow_append_chained_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension
        and append_chained_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension(
            row, args
        )
    ):
        return "append_chained_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension"
    if (
        args.allow_append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension
        and append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension(
            row, args
        )
    ):
        return "append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension"
    if (
        args.allow_append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension
        and append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension(
            row, args
        )
    ):
        return "append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension"
    if (
        args.allow_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension
        and conflict_free_long_strong_pair_read_kmer_safe_terminal_extension(row, args)
    ):
        return "conflict_free_long_strong_pair_read_kmer_safe_terminal_extension"
    if (
        args.allow_trimmed_exact_chained_read_kmer_safe_terminal_extension
        and trimmed_exact_chained_terminal_extension(row, args)
    ):
        return "trimmed_exact_chained_read_kmer_safe_terminal_extension"
    if (
        args.allow_trimmed_exact_closed_read_kmer_safe_terminal_extension
        and trimmed_exact_closed_terminal_extension(row)
    ):
        return "trimmed_exact_closed_read_kmer_safe_terminal_extension"
    if (
        args.allow_exact_closed_read_kmer_safe_terminal_extension
        and exact_closed_terminal_extension(row)
    ):
        return "exact_closed_read_kmer_safe_terminal_extension"
    if (
        args.allow_near_exact_chained_read_kmer_safe_terminal_extension
        and near_exact_chained_terminal_extension(row, args)
    ):
        return "near_exact_chained_read_kmer_safe_terminal_extension"
    if (
        args.allow_near_full_conflict_free_read_kmer_safe_terminal_extension
        and near_full_conflict_free_read_kmer_safe_terminal_extension(row, args)
    ):
        return "near_full_conflict_free_read_kmer_safe_terminal_extension"
    if (
        args.allow_left_near_full_singleton_read_kmer_safe_terminal_extension
        and left_near_full_singleton_read_kmer_safe_terminal_extension(row, args)
    ):
        return "left_near_full_singleton_read_kmer_safe_terminal_extension"
    if (
        args.allow_left_tiny_gap_singleton_read_kmer_safe_terminal_extension
        and left_tiny_gap_singleton_read_kmer_safe_terminal_extension(row, args)
    ):
        return "left_tiny_gap_singleton_read_kmer_safe_terminal_extension"
    if (
        args.allow_bounded_terminal_walk_read_kmer_safe_terminal_extension
        and bounded_terminal_walk_read_kmer_safe_terminal_extension(row, args)
    ):
        return "bounded_terminal_walk_read_kmer_safe_terminal_extension"
    if (
        args.allow_long_gap_terminal_walk_read_kmer_safe_terminal_extension
        and long_gap_terminal_walk_read_kmer_safe_terminal_extension(row, args)
    ):
        return "long_gap_terminal_walk_read_kmer_safe_terminal_extension"
    if (
        args.allow_long_left_terminal_walk_read_kmer_safe_terminal_extension
        and long_left_terminal_walk_read_kmer_safe_terminal_extension(row, args)
    ):
        return "long_left_terminal_walk_read_kmer_safe_terminal_extension"
    if (
        args.allow_single_edge_short_left_terminal_walk_read_kmer_safe_terminal_extension
        and single_edge_short_left_terminal_walk_read_kmer_safe_terminal_extension(
            row, args
        )
    ):
        return "single_edge_short_left_terminal_walk_read_kmer_safe_terminal_extension"
    if (
        args.allow_short_left_terminal_walk_read_kmer_safe_terminal_extension
        and short_left_terminal_walk_read_kmer_safe_terminal_extension(row, args)
    ):
        return "short_left_terminal_walk_read_kmer_safe_terminal_extension"
    if (
        args.allow_trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension
        and trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension(row, args)
    ):
        return "trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension"
    if (
        args.allow_strong_pair_read_kmer_safe_terminal_extension
        and strong_pair_read_kmer_safe_terminal_extension(row, args)
    ):
        return "strong_pair_read_kmer_safe_terminal_extension"
    if not args.allow_near_closed_read_kmer_safe:
        return ""
    if (
        candidate_gap_closed_fraction(row)
        < args.min_near_closed_read_kmer_safe_gap_closed_fraction
    ):
        return ""
    max_remaining = args.max_near_closed_read_kmer_safe_gap_remaining_bases
    if max_remaining >= 0 and candidate_gap_remaining_bases(row) > max_remaining:
        return ""
    return "near_closed_read_kmer_safe"


def exact_closed_terminal_extension(row: dict[str, str]) -> bool:
    return (
        candidate_gap_closed_fraction(row) >= 1.0
        and candidate_gap_remaining_bases(row) == 0
        and candidate_gap_overrun_bases(row) == 0
    )


def trimmed_exact_closed_terminal_extension(row: dict[str, str]) -> bool:
    return (
        exact_closed_terminal_extension(row)
        and parse_int(row.get("extension_trimmed_overrun_bases", "0")) > 0
    )


def trimmed_exact_chained_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        bool(args.terminal_record_prefix)
        and terminal_record_prefix_allowed(row, args.terminal_record_prefix)
        and parse_int(row.get("_terminal_materialized_chain_depth", "0")) > 0
        and trimmed_exact_closed_terminal_extension(row)
    )


def near_exact_chained_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    remaining = candidate_gap_remaining_bases(row)
    return (
        bool(args.terminal_record_prefix)
        and terminal_record_prefix_allowed(row, args.terminal_record_prefix)
        and candidate_gap_closed_fraction(row)
        >= args.min_near_exact_chained_read_kmer_safe_gap_closed_fraction
        and remaining > 0
        and remaining <= args.max_near_exact_chained_read_kmer_safe_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def near_full_conflict_free_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    support = candidate_read_support(row)
    remaining = candidate_gap_remaining_bases(row)
    return (
        support >= args.min_near_full_conflict_free_read_kmer_safe_support
        and candidate_support_margin(row) == support
        and candidate_distant_support_margin(row) == support
        and candidate_gap_closed_fraction(row)
        >= args.min_near_full_conflict_free_read_kmer_safe_gap_closed_fraction
        and candidate_extension_bases(row)
        >= args.min_near_full_conflict_free_read_kmer_safe_extension_bases
        and remaining > 0
        and remaining
        <= args.max_near_full_conflict_free_read_kmer_safe_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def left_near_full_singleton_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    support = candidate_read_support(row)
    extension_bases = candidate_extension_bases(row)
    remaining = candidate_gap_remaining_bases(row)
    return (
        row.get("status") == "candidate"
        and row.get("terminal_side", "") == "left"
        and row.get("terminal_action", "") == "left_terminal_extend"
        and support == 1
        and parse_int(row.get("exact_read_support", "0")) == support
        and candidate_support_margin(row) == support
        and candidate_distant_support_margin(row) == support
        and parse_int(row.get("conflicting_read_count", "0")) == 0
        and distant_conflicting_read_count(row) == 0
        and parse_int(row.get("overlap_bases", "0"))
        >= args.min_left_near_full_singleton_read_kmer_safe_overlap_bases
        and candidate_gap_closed_fraction(row)
        >= args.min_left_near_full_singleton_read_kmer_safe_gap_closed_fraction
        and extension_bases
        >= args.min_left_near_full_singleton_read_kmer_safe_extension_bases
        and extension_bases
        <= args.max_left_near_full_singleton_read_kmer_safe_extension_bases
        and remaining > 0
        and remaining
        <= args.max_left_near_full_singleton_read_kmer_safe_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def full_status_min_overlap_candidate(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        args.reject_full_status_min_overlap_candidates
        and row.get("target_status", "") == "full"
        and args.min_candidate_overlap_bases > 0
        and parse_int(row.get("overlap_bases", "0"))
        <= args.min_candidate_overlap_bases
    )


def full_status_nonpositive_margin_candidate(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        args.reject_full_status_nonpositive_margin_candidates
        and row.get("target_status", "") == "full"
        and (
            candidate_support_margin(row) <= 0
            or candidate_distant_support_margin(row) <= 0
        )
    )


def left_tiny_gap_singleton_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    support = candidate_read_support(row)
    extension_bases = candidate_extension_bases(row)
    remaining = candidate_gap_remaining_bases(row)
    return (
        row.get("status") == "candidate"
        and row.get("terminal_side", "") == "left"
        and row.get("terminal_action", "") == "left_terminal_extend"
        and support == 1
        and parse_int(row.get("exact_read_support", "0")) == support
        and candidate_support_margin(row) == support
        and candidate_distant_support_margin(row) == support
        and parse_int(row.get("conflicting_read_count", "0")) == 0
        and distant_conflicting_read_count(row) == 0
        and parse_int(row.get("overlap_bases", "0"))
        >= args.min_left_tiny_gap_singleton_read_kmer_safe_overlap_bases
        and candidate_gap_closed_fraction(row)
        >= args.min_left_tiny_gap_singleton_read_kmer_safe_gap_closed_fraction
        and extension_bases
        >= args.min_left_tiny_gap_singleton_read_kmer_safe_extension_bases
        and extension_bases
        <= args.max_left_tiny_gap_singleton_read_kmer_safe_extension_bases
        and remaining > 0
        and remaining
        <= args.max_left_tiny_gap_singleton_read_kmer_safe_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def bounded_terminal_walk_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    remaining = candidate_gap_remaining_bases(row)
    return (
        row.get("status") == "walk_candidate"
        and row.get("walk_stop_reason", "") == "dead_end"
        and candidate_path_edge_count(row)
        >= args.min_bounded_terminal_walk_read_kmer_safe_edge_count
        and candidate_branch_points(row) == 0
        and candidate_extension_bases(row)
        >= args.min_bounded_terminal_walk_read_kmer_safe_extension_bases
        and candidate_gap_closed_fraction(row)
        >= args.min_bounded_terminal_walk_read_kmer_safe_gap_closed_fraction
        and remaining > 0
        and remaining <= args.max_bounded_terminal_walk_read_kmer_safe_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def long_gap_terminal_walk_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    remaining = candidate_gap_remaining_bases(row)
    return (
        row.get("status") == "walk_candidate"
        and row.get("walk_stop_reason", "") == "dead_end"
        and candidate_path_edge_count(row)
        >= args.min_long_gap_terminal_walk_read_kmer_safe_edge_count
        and candidate_branch_points(row) == 0
        and candidate_extension_bases(row)
        >= args.min_long_gap_terminal_walk_read_kmer_safe_extension_bases
        and remaining > 0
        and remaining
        <= args.max_long_gap_terminal_walk_read_kmer_safe_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def long_left_terminal_walk_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    remaining = candidate_gap_remaining_bases(row)
    return (
        row.get("status") == "walk_candidate"
        and row.get("terminal_side", "") == "left"
        and row.get("terminal_action", "") == "left_terminal_extend"
        and row.get("walk_stop_reason", "") == "dead_end"
        and candidate_path_edge_count(row)
        >= args.min_long_left_terminal_walk_read_kmer_safe_edge_count
        and candidate_branch_points(row) == 0
        and candidate_extension_bases(row)
        >= args.min_long_left_terminal_walk_read_kmer_safe_extension_bases
        and remaining > 0
        and remaining
        <= args.max_long_left_terminal_walk_read_kmer_safe_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def short_left_terminal_walk_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    extension_bases = candidate_extension_bases(row)
    remaining = candidate_gap_remaining_bases(row)
    return (
        row.get("status") == "walk_candidate"
        and row.get("terminal_side", "") == "left"
        and row.get("terminal_action", "") == "left_terminal_extend"
        and row.get("walk_stop_reason", "") == "dead_end"
        and candidate_path_edge_count(row)
        >= args.min_short_left_terminal_walk_read_kmer_safe_edge_count
        and candidate_branch_points(row) == 0
        and extension_bases
        >= args.min_short_left_terminal_walk_read_kmer_safe_extension_bases
        and extension_bases
        <= args.max_short_left_terminal_walk_read_kmer_safe_extension_bases
        and remaining > 0
        and remaining
        <= args.max_short_left_terminal_walk_read_kmer_safe_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def single_edge_short_left_terminal_walk_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    extension_bases = candidate_extension_bases(row)
    remaining = candidate_gap_remaining_bases(row)
    return (
        row.get("status") == "walk_candidate"
        and row.get("terminal_side", "") == "left"
        and row.get("terminal_action", "") == "left_terminal_extend"
        and row.get("walk_stop_reason", "") == "dead_end"
        and candidate_path_edge_count(row) == 1
        and candidate_branch_points(row) == 0
        and extension_bases
        >= args.min_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases
        and extension_bases
        <= args.max_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases
        and remaining > 0
        and remaining
        <= args.max_single_edge_short_left_terminal_walk_read_kmer_safe_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        row.get("status") == "walk_candidate"
        and row.get("walk_stop_reason", "") == "dead_end"
        and candidate_path_edge_count(row)
        >= args.min_trimmed_terminal_walk_exact_read_kmer_safe_edge_count
        and candidate_branch_points(row) == 0
        and parse_int(row.get("extension_trimmed_overrun_bases", "0")) > 0
        and parse_int(row.get("extension_trimmed_overrun_bases", "0"))
        <= args.max_trimmed_terminal_walk_exact_read_kmer_safe_overrun_bases
        and exact_closed_terminal_extension(row)
    )


def strong_pair_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    remaining = candidate_gap_remaining_bases(row)
    return (
        candidate_read_support(row) >= args.min_strong_pair_read_kmer_safe_support
        and candidate_support_margin(row)
        >= args.min_strong_pair_read_kmer_safe_support_margin
        and candidate_distant_support_margin(row)
        >= args.min_strong_pair_read_kmer_safe_support_margin
        and candidate_mate_containment_support(row)
        >= args.min_strong_pair_read_kmer_safe_mate_containment_support
        and candidate_gap_closed_fraction(row)
        >= args.min_strong_pair_read_kmer_safe_gap_closed_fraction
        and candidate_extension_bases(row)
        >= args.min_strong_pair_read_kmer_safe_extension_bases
        and remaining > 0
        and remaining <= args.max_strong_pair_read_kmer_safe_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def trimmed_strong_pair_exact_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    trimmed_overrun = parse_int(row.get("extension_trimmed_overrun_bases", "0"))
    return (
        trimmed_overrun > 0
        and trimmed_overrun
        <= args.max_trimmed_strong_pair_exact_read_kmer_safe_overrun_bases
        and exact_closed_terminal_extension(row)
        and candidate_read_support(row) >= args.min_strong_pair_read_kmer_safe_support
        and candidate_support_margin(row)
        >= args.min_strong_pair_read_kmer_safe_support_margin
        and candidate_distant_support_margin(row)
        >= args.min_strong_pair_read_kmer_safe_support_margin
        and candidate_mate_containment_support(row)
        >= args.min_strong_pair_read_kmer_safe_mate_containment_support
        and candidate_extension_bases(row)
        >= args.min_strong_pair_read_kmer_safe_extension_bases
    )


def chained_trimmed_exact_strong_pair_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    support = candidate_read_support(row)
    trimmed_overrun = parse_int(row.get("extension_trimmed_overrun_bases", "0"))
    return (
        bool(args.terminal_record_prefix)
        and terminal_record_prefix_allowed(row, args.terminal_record_prefix)
        and trimmed_overrun > 0
        and trimmed_overrun
        <= args.max_trimmed_strong_pair_exact_read_kmer_safe_overrun_bases
        and exact_closed_terminal_extension(row)
        and support >= args.min_strong_pair_read_kmer_safe_support
        and candidate_support_margin(row) == support
        and candidate_distant_support_margin(row) == support
        and support >= args.min_strong_pair_read_kmer_safe_support_margin
        and candidate_mate_containment_support(row)
        >= args.min_strong_pair_read_kmer_safe_mate_containment_support
        and candidate_extension_bases(row)
        >= args.min_strong_pair_read_kmer_safe_extension_bases
    )


def conflict_free_long_strong_pair_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    support = candidate_read_support(row)
    remaining = candidate_gap_remaining_bases(row)
    return (
        support >= args.min_strong_pair_read_kmer_safe_support
        and candidate_support_margin(row) == support
        and candidate_distant_support_margin(row) == support
        and support >= args.min_strong_pair_read_kmer_safe_support_margin
        and candidate_mate_containment_support(row)
        >= args.min_strong_pair_read_kmer_safe_mate_containment_support
        and candidate_gap_closed_fraction(row)
        >= args.min_strong_pair_read_kmer_safe_gap_closed_fraction
        and candidate_extension_bases(row)
        >= args.min_strong_pair_read_kmer_safe_extension_bases
        and remaining > 0
        and remaining <= args.max_strong_pair_read_kmer_safe_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def chained_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        bool(args.terminal_record_prefix)
        and terminal_record_prefix_allowed(row, args.terminal_record_prefix)
        and conflict_free_long_strong_pair_read_kmer_safe_terminal_extension(row, args)
    )


def append_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        not args.suppress_extended_terminal_records
        and args.min_equivalent_candidate_transcripts >= 2
        and conflict_free_long_strong_pair_read_kmer_safe_terminal_extension(row, args)
    )


def append_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        not args.suppress_extended_terminal_records
        and candidate_transcript_count(row) == 1
        and conflict_free_long_strong_pair_read_kmer_safe_terminal_extension(row, args)
    )


def append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        not args.suppress_extended_terminal_records
        and candidate_transcript_count(row) == 1
        and bool(args.terminal_record_prefix)
        and terminal_record_prefix_allowed(row, args.terminal_record_prefix)
        and conflict_free_long_strong_pair_read_kmer_safe_terminal_extension(row, args)
    )


def append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        not args.suppress_extended_terminal_records
        and candidate_transcript_count(row) == 1
        and bool(args.terminal_record_prefix)
        and terminal_record_prefix_allowed(row, args.terminal_record_prefix)
        and parse_int(row.get("_terminal_materialized_chain_depth", "0"))
        >= args.min_append_rechained_conflict_free_singleton_terminal_depth
        and conflict_free_long_strong_pair_read_kmer_safe_terminal_extension(row, args)
    )


def append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    support = candidate_read_support(row)
    remaining = candidate_gap_remaining_bases(row)
    return (
        not args.suppress_extended_terminal_records
        and args.min_equivalent_candidate_transcripts >= 2
        and support >= args.min_strong_pair_read_kmer_safe_support
        and candidate_support_margin(row) == support
        and candidate_distant_support_margin(row) == support
        and support >= args.min_strong_pair_read_kmer_safe_support_margin
        and candidate_mate_containment_support(row)
        >= args.min_strong_pair_read_kmer_safe_mate_containment_support
        and candidate_gap_closed_fraction(row)
        >= args.min_append_near_closed_conflict_free_singleton_gap_closed_fraction
        and candidate_extension_bases(row)
        >= args.min_append_near_closed_conflict_free_singleton_extension_bases
        and remaining > 0
        and remaining
        <= args.max_append_near_closed_conflict_free_singleton_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    support = candidate_read_support(row)
    remaining = candidate_gap_remaining_bases(row)
    return (
        not args.suppress_extended_terminal_records
        and candidate_transcript_count(row) == 1
        and support >= args.min_strong_pair_read_kmer_safe_support
        and candidate_support_margin(row) == support
        and candidate_distant_support_margin(row) == support
        and support >= args.min_strong_pair_read_kmer_safe_support_margin
        and candidate_mate_containment_support(row)
        >= args.min_strong_pair_read_kmer_safe_mate_containment_support
        and candidate_gap_closed_fraction(row)
        >= args.min_append_near_closed_conflict_free_singleton_gap_closed_fraction
        and candidate_extension_bases(row)
        >= args.min_append_near_closed_conflict_free_singleton_extension_bases
        and remaining > 0
        and remaining
        <= args.max_append_near_closed_conflict_free_singleton_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    remaining = candidate_gap_remaining_bases(row)
    return (
        not args.suppress_extended_terminal_records
        and candidate_read_support(row)
        >= args.min_append_bounded_conflict_strong_pair_read_support
        and candidate_support_margin(row)
        >= args.min_append_bounded_conflict_strong_pair_support_margin
        and candidate_distant_support_margin(row)
        >= args.min_append_bounded_conflict_strong_pair_support_margin
        and candidate_mate_containment_support(row)
        >= args.min_append_bounded_conflict_strong_pair_mate_containment_support
        and parse_int(row.get("conflicting_read_count", "0"))
        <= args.max_append_bounded_conflict_strong_pair_conflicting_reads
        and distant_conflicting_read_count(row)
        <= args.max_append_bounded_conflict_strong_pair_distant_conflicting_reads
        and candidate_gap_closed_fraction(row)
        >= args.min_append_bounded_conflict_strong_pair_gap_closed_fraction
        and candidate_extension_bases(row)
        >= args.min_append_bounded_conflict_strong_pair_extension_bases
        and remaining > 0
        and remaining <= args.max_append_bounded_conflict_strong_pair_gap_remaining_bases
        and candidate_gap_overrun_bases(row) == 0
    )


def append_chained_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return (
        bool(args.terminal_record_prefix)
        and terminal_record_prefix_allowed(row, args.terminal_record_prefix)
        and parse_int(row.get("_terminal_materialized_chain_depth", "0"))
        >= args.min_append_chained_bounded_conflict_terminal_depth
        and append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension(
            row, args
        )
    )


def component_novel_pair_support_promotion_reason(
    row: dict[str, str],
    evidence: ComponentNovelPairEvidence,
    args: argparse.Namespace,
) -> str:
    if has_role(row, "safe"):
        return ""
    if not args.allow_component_novel_pair_supported:
        return ""
    if args.component_novel_kmer_k <= 0 or not evidence.passes:
        return ""
    return "component_novel_pair_supported_terminal_extension"


def component_novel_pair_evidence(
    seq: str,
    component_kmers: set[str],
    read_kmer_pair_counts: dict[str, int],
    args: argparse.Namespace,
) -> ComponentNovelPairEvidence:
    k = args.component_novel_kmer_k
    if k <= 0:
        return ComponentNovelPairEvidence("disabled", 0, 0, 0, 1.0)
    novel_kmers = kmers(seq, k) - component_kmers
    if not novel_kmers:
        return ComponentNovelPairEvidence("pass", k, 0, 0, 1.0, "no_component_novel_kmers")
    supported = sum(
        1
        for mer in novel_kmers
        if read_kmer_pair_counts.get(mer, 0) >= args.min_component_novel_pair_support
    )
    fraction = supported / len(novel_kmers)
    primary_pass = (
        supported >= args.min_component_novel_pair_supported_kmers
        and fraction >= args.min_component_novel_pair_supported_fraction
    )
    secondary_pass = (
        args.secondary_min_component_novel_pair_supported_kmers > 0
        and supported >= args.secondary_min_component_novel_pair_supported_kmers
        and fraction >= args.secondary_min_component_novel_pair_supported_fraction
    )
    if primary_pass:
        return ComponentNovelPairEvidence(
            "pass",
            k,
            len(novel_kmers),
            supported,
            fraction,
            "primary_component_novel_pair_support",
        )
    if secondary_pass:
        return ComponentNovelPairEvidence(
            "pass",
            k,
            len(novel_kmers),
            supported,
            fraction,
            "secondary_component_novel_pair_support",
        )
    return ComponentNovelPairEvidence("fail", k, len(novel_kmers), supported, fraction)


def candidate_support_gate_would_fail(row: dict[str, str], args: argparse.Namespace) -> bool:
    return (
        candidate_read_support(row) < args.min_candidate_read_support
        or candidate_support_margin(row) < args.min_candidate_support_margin
        or candidate_distant_support_margin(row) < args.min_candidate_distant_support_margin
    )


def support_gate_bypass_reason(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> str:
    if append_bounded_conflict_strong_pair_gate_bypass_allowed(row, safety, args):
        return "append_bounded_conflict_strong_pair_read_kmer_safe"
    if left_near_full_singleton_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "left_near_full_singleton_read_kmer_safe"
    if left_tiny_gap_singleton_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "left_tiny_gap_singleton_read_kmer_safe"
    if bounded_terminal_walk_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "bounded_terminal_walk_read_kmer_safe"
    if long_gap_terminal_walk_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "long_gap_terminal_walk_read_kmer_safe"
    if long_left_terminal_walk_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "long_left_terminal_walk_read_kmer_safe"
    if single_edge_short_left_terminal_walk_read_kmer_safe_gate_bypass_allowed(
        row, safety, args
    ):
        return "single_edge_short_left_terminal_walk_read_kmer_safe"
    if short_left_terminal_walk_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "short_left_terminal_walk_read_kmer_safe"
    if trimmed_terminal_walk_exact_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "trimmed_terminal_walk_exact_read_kmer_safe"
    if near_closed_mate_confirmed_low_support_bypass_allowed(row, safety, args):
        return "near_closed_read_kmer_safe_mate_confirmed_low_support"
    if not args.allow_exact_closed_read_kmer_safe_mate_confirmed_singleton:
        return ""
    if (
        row.get("read_kmer_safe_promotion_reason", "")
        not in EXACT_CLOSED_READ_KMER_SAFE_PROMOTION_REASONS
    ):
        return ""
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return ""
    support = candidate_read_support(row)
    if support < 1 or support > args.max_exact_closed_read_kmer_safe_mate_confirmed_support:
        return ""
    if candidate_support_margin(row) < 1:
        return ""
    if candidate_distant_support_margin(row) < 1:
        return ""
    if candidate_mate_containment_support(row) < 1:
        return ""
    if candidate_gap_closed_fraction(row) < 1.0:
        return ""
    if candidate_gap_remaining_bases(row) != 0:
        return ""
    if candidate_gap_overrun_bases(row) != 0:
        return ""
    if (
        args.max_exact_closed_read_kmer_safe_mate_confirmed_singleton_bases >= 0
        and candidate_extension_bases(row)
        > args.max_exact_closed_read_kmer_safe_mate_confirmed_singleton_bases
    ):
        return ""
    if support == 1:
        return "exact_closed_read_kmer_safe_mate_confirmed_singleton"
    return "exact_closed_read_kmer_safe_mate_confirmed_low_support"


def near_closed_mate_confirmed_low_support_bypass_allowed(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> bool:
    if not args.allow_near_closed_read_kmer_safe_mate_confirmed_low_support:
        return False
    if row.get("read_kmer_safe_promotion_reason", "") != "near_closed_read_kmer_safe":
        return False
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return False
    support = candidate_read_support(row)
    if support < 1 or support > args.max_near_closed_read_kmer_safe_mate_confirmed_support:
        return False
    if candidate_support_margin(row) < 1:
        return False
    if candidate_distant_support_margin(row) < 1:
        return False
    if (
        candidate_mate_containment_support(row)
        < args.min_near_closed_read_kmer_safe_mate_containment_support
    ):
        return False
    if (
        candidate_gap_closed_fraction(row)
        < args.min_near_closed_read_kmer_safe_gap_closed_fraction
    ):
        return False
    remaining_cap = args.max_near_closed_read_kmer_safe_gap_remaining_bases
    if remaining_cap >= 0 and candidate_gap_remaining_bases(row) > remaining_cap:
        return False
    if candidate_gap_remaining_bases(row) <= 0:
        return False
    if candidate_gap_overrun_bases(row) != 0:
        return False
    extension_cap = args.max_near_closed_read_kmer_safe_mate_confirmed_extension_bases
    if extension_cap >= 0 and candidate_extension_bases(row) > extension_cap:
        return False
    return True


def mate_containment_bypass_reason(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> str:
    if append_bounded_conflict_strong_pair_gate_bypass_allowed(row, safety, args):
        return "append_bounded_conflict_strong_pair_read_kmer_safe"
    if left_near_full_singleton_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "left_near_full_singleton_read_kmer_safe"
    if left_tiny_gap_singleton_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "left_tiny_gap_singleton_read_kmer_safe"
    if bounded_terminal_walk_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "bounded_terminal_walk_read_kmer_safe"
    if long_gap_terminal_walk_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "long_gap_terminal_walk_read_kmer_safe"
    if long_left_terminal_walk_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "long_left_terminal_walk_read_kmer_safe"
    if single_edge_short_left_terminal_walk_read_kmer_safe_gate_bypass_allowed(
        row, safety, args
    ):
        return "single_edge_short_left_terminal_walk_read_kmer_safe"
    if short_left_terminal_walk_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "short_left_terminal_walk_read_kmer_safe"
    if trimmed_terminal_walk_exact_read_kmer_safe_gate_bypass_allowed(row, safety, args):
        return "trimmed_terminal_walk_exact_read_kmer_safe"
    if near_full_conflict_free_read_kmer_safe_mate_bypass_allowed(row, safety, args):
        return "near_full_conflict_free_read_kmer_safe"
    if near_closed_mate_confirmed_low_support_bypass_allowed(row, safety, args):
        return "near_closed_read_kmer_safe_mate_confirmed_low_support"
    if not args.allow_exact_closed_read_kmer_safe_mate_bypass:
        return ""
    if (
        row.get("read_kmer_safe_promotion_reason", "")
        not in EXACT_CLOSED_READ_KMER_SAFE_PROMOTION_REASONS
    ):
        return ""
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return ""
    if candidate_gap_closed_fraction(row) < 1.0:
        return ""
    if candidate_gap_remaining_bases(row) != 0:
        return ""
    if candidate_gap_overrun_bases(row) != 0:
        return ""
    return "exact_closed_read_kmer_safe"


def near_full_conflict_free_read_kmer_safe_mate_bypass_allowed(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> bool:
    if (
        row.get("read_kmer_safe_promotion_reason", "")
        != "near_full_conflict_free_read_kmer_safe_terminal_extension"
    ):
        return False
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return False
    return near_full_conflict_free_read_kmer_safe_terminal_extension(row, args)


def left_near_full_singleton_read_kmer_safe_gate_bypass_allowed(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> bool:
    if (
        row.get("read_kmer_safe_promotion_reason", "")
        != "left_near_full_singleton_read_kmer_safe_terminal_extension"
    ):
        return False
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return False
    return left_near_full_singleton_read_kmer_safe_terminal_extension(row, args)


def left_tiny_gap_singleton_read_kmer_safe_gate_bypass_allowed(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> bool:
    if (
        row.get("read_kmer_safe_promotion_reason", "")
        != "left_tiny_gap_singleton_read_kmer_safe_terminal_extension"
    ):
        return False
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return False
    return left_tiny_gap_singleton_read_kmer_safe_terminal_extension(row, args)


def bounded_terminal_walk_read_kmer_safe_gate_bypass_allowed(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> bool:
    if (
        row.get("read_kmer_safe_promotion_reason", "")
        != "bounded_terminal_walk_read_kmer_safe_terminal_extension"
    ):
        return False
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return False
    return bounded_terminal_walk_read_kmer_safe_terminal_extension(row, args)


def long_gap_terminal_walk_read_kmer_safe_gate_bypass_allowed(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> bool:
    if (
        row.get("read_kmer_safe_promotion_reason", "")
        != "long_gap_terminal_walk_read_kmer_safe_terminal_extension"
    ):
        return False
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return False
    return long_gap_terminal_walk_read_kmer_safe_terminal_extension(row, args)


def long_left_terminal_walk_read_kmer_safe_gate_bypass_allowed(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> bool:
    if (
        row.get("read_kmer_safe_promotion_reason", "")
        != "long_left_terminal_walk_read_kmer_safe_terminal_extension"
    ):
        return False
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return False
    return long_left_terminal_walk_read_kmer_safe_terminal_extension(row, args)


def short_left_terminal_walk_read_kmer_safe_gate_bypass_allowed(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> bool:
    if (
        row.get("read_kmer_safe_promotion_reason", "")
        != "short_left_terminal_walk_read_kmer_safe_terminal_extension"
    ):
        return False
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return False
    return short_left_terminal_walk_read_kmer_safe_terminal_extension(row, args)


def single_edge_short_left_terminal_walk_read_kmer_safe_gate_bypass_allowed(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> bool:
    if (
        row.get("read_kmer_safe_promotion_reason", "")
        != "single_edge_short_left_terminal_walk_read_kmer_safe_terminal_extension"
    ):
        return False
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return False
    return single_edge_short_left_terminal_walk_read_kmer_safe_terminal_extension(
        row, args
    )


def trimmed_terminal_walk_exact_read_kmer_safe_gate_bypass_allowed(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> bool:
    if (
        row.get("read_kmer_safe_promotion_reason", "")
        != "trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension"
    ):
        return False
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return False
    return trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension(row, args)


def append_bounded_conflict_strong_pair_gate_bypass_allowed(
    row: dict[str, str],
    safety: ReadKmerSafety,
    args: argparse.Namespace,
) -> bool:
    if not args.allow_append_bounded_conflict_strong_pair_gate_bypass:
        return False
    if (
        row.get("read_kmer_safe_promotion_reason", "")
        not in APPEND_BOUNDED_CONFLICT_PROMOTION_REASONS
    ):
        return False
    if args.read_kmer_safety_k <= 0 or not safety.passes:
        return False
    return True


def extended_sequence(terminal_seq: str, row: dict[str, str]) -> str:
    extension = row.get("extension_sequence", "").upper()
    if not extension:
        return ""
    if row.get("terminal_side", "") == "left":
        return extension + terminal_seq
    return terminal_seq + extension


def trim_candidate_extension_to_gap(
    row: dict[str, str],
    max_trim_overrun_bases: int,
) -> dict[str, str]:
    if max_trim_overrun_bases < 0:
        return row
    gap_bases = parse_int(row.get("gap_bases", "0"))
    extension = row.get("extension_sequence", "").upper()
    overrun = len(extension) - gap_bases
    if gap_bases <= 0 or overrun <= 0 or overrun > max_trim_overrun_bases:
        return row
    trimmed = dict(row)
    trimmed_extension = (
        extension[-gap_bases:]
        if row.get("terminal_side", "") == "left"
        else extension[:gap_bases]
    )
    trimmed["extension_sequence"] = trimmed_extension
    trimmed["extension_bases"] = str(len(trimmed_extension))
    trimmed["gap_after_extension_bases"] = "0"
    trimmed["gap_remaining_bases"] = "0"
    trimmed["gap_closed_fraction"] = "1"
    trimmed["extension_trimmed_overrun_bases"] = str(overrun)
    return trimmed


def effective_trim_overrun_cap(row: dict[str, str], args: argparse.Namespace) -> int:
    cap = args.max_candidate_trim_overrun_bases
    exact_cap = args.max_exact_closed_read_kmer_safe_trim_overrun_bases
    if exact_cap < 0:
        effective = cap
    elif cap < 0:
        effective = exact_cap
    else:
        effective = max(cap, exact_cap)
    walk_cap = args.max_trimmed_terminal_walk_exact_read_kmer_safe_overrun_bases
    if (
        args.allow_trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension
        and row.get("status") == "walk_candidate"
    ):
        effective = walk_cap if effective < 0 else max(effective, walk_cap)
    return effective


def report_row(
    row: dict[str, str],
    output_name: str,
    status: str,
    reject_reason: str,
    safety: ReadKmerSafety | None = None,
    component_novel_evidence: ComponentNovelPairEvidence | None = None,
) -> dict[str, str]:
    safety = safety or ReadKmerSafety("not_evaluated", 0, 0, 0, 1.0)
    component_novel_evidence = component_novel_evidence or ComponentNovelPairEvidence(
        "not_evaluated", 0, 0, 0, 1.0
    )
    return {
        "applied_id": output_name,
        "status": status,
        "source_status": row.get("status", ""),
        "candidate_id": row.get("candidate_id", ""),
        "label": row.get("label", ""),
        "gene_id": row.get("gene_id", ""),
        "transcripts": row.get("transcript", ""),
        "guard_roles": row.get("guard_roles", ""),
        "terminal_record": row.get("terminal_record", ""),
        "terminal_materialized_chain_depth": row.get(
            "_terminal_materialized_chain_depth", ""
        ),
        "record_orientation": row.get("record_orientation", "+") or "+",
        "terminal_side": row.get("terminal_side", ""),
        "walk_stop_reason": row.get("walk_stop_reason", ""),
        "branch_points": row.get("branch_points", ""),
        "branch_min_count_ratio": row.get("branch_min_count_ratio", ""),
        "branch_max_second_count": row.get("branch_max_second_count", ""),
        "extension_sequence": row.get("extension_sequence", ""),
        "extension_bases": row.get("extension_bases", ""),
        "gap_bases": row.get("gap_bases", ""),
        "gap_overrun_bases": str(candidate_gap_overrun_bases(row)),
        "gap_remaining_bases": str(candidate_gap_remaining_bases(row)),
        "extension_trimmed_overrun_bases": row.get("extension_trimmed_overrun_bases", "0"),
        "read_support": str(candidate_read_support(row)),
        "conflicting_read_count": row.get("conflicting_read_count", ""),
        "support_margin": row.get("support_margin", str(candidate_support_margin(row))),
        "near_conflicting_read_count": row.get("near_conflicting_read_count", "0"),
        "distant_conflicting_read_count": str(distant_conflicting_read_count(row)),
        "distant_support_margin": str(candidate_distant_support_margin(row)),
        "mate_containment_support": str(candidate_mate_containment_support(row)),
        "overlap_bases": row.get("overlap_bases", ""),
        "output_record_name": output_name,
        "read_kmer_safety_status": safety.status,
        "read_kmer_safety_k": str(safety.k),
        "extension_context_kmers": str(safety.context_kmers),
        "novel_extension_context_kmers": str(safety.novel_kmers),
        "extension_read_kmer_support_fraction": f"{safety.support_fraction:.12g}",
        "read_kmer_safe_promotion_reason": row.get("read_kmer_safe_promotion_reason", ""),
        "component_novel_kmer_status": component_novel_evidence.status,
        "component_novel_kmer_k": str(component_novel_evidence.k),
        "component_novel_kmers": str(component_novel_evidence.novel_kmers),
        "component_novel_pair_supported_kmers": str(
            component_novel_evidence.pair_supported_kmers
        ),
        "component_novel_pair_supported_fraction": (
            f"{component_novel_evidence.pair_supported_fraction:.12g}"
        ),
        "component_novel_pair_support_reason": component_novel_evidence.reason,
        "component_novel_pair_support_promotion_reason": row.get(
            "component_novel_pair_support_promotion_reason", ""
        ),
        "support_bypass_reason": row.get("support_bypass_reason", ""),
        "mate_containment_bypass_reason": row.get("mate_containment_bypass_reason", ""),
        "existing_sequence_absorbed": row.get("existing_sequence_absorbed", ""),
        "reject_reason": reject_reason,
    }


def summary_row(
    input_records: list[FastaRecord],
    candidates: list[dict[str, str]],
    output_records: list[FastaRecord],
    applied_rows: list[dict[str, str]],
    suppressed_records: list[FastaRecord],
    args: argparse.Namespace,
) -> dict[str, str]:
    counts = Counter(row.get("status", "") for row in applied_rows)
    applied = [row for row in applied_rows if row.get("status") == "applied"]
    top = applied[0] if applied else {}
    read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safety_status") == "pass"
    ]
    trimmed_rows = [
        row
        for row in applied_rows
        if parse_int(row.get("extension_trimmed_overrun_bases", "0")) > 0
    ]
    near_closed_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "") == "near_closed_read_kmer_safe"
    ]
    exact_closed_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "exact_closed_read_kmer_safe_terminal_extension"
    ]
    trimmed_exact_closed_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "trimmed_exact_closed_read_kmer_safe_terminal_extension"
    ]
    trimmed_exact_chained_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "trimmed_exact_chained_read_kmer_safe_terminal_extension"
    ]
    near_exact_chained_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "near_exact_chained_read_kmer_safe_terminal_extension"
    ]
    near_full_conflict_free_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "near_full_conflict_free_read_kmer_safe_terminal_extension"
    ]
    left_near_full_singleton_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "left_near_full_singleton_read_kmer_safe_terminal_extension"
    ]
    left_tiny_gap_singleton_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "left_tiny_gap_singleton_read_kmer_safe_terminal_extension"
    ]
    bounded_terminal_walk_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "bounded_terminal_walk_read_kmer_safe_terminal_extension"
    ]
    long_gap_terminal_walk_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "long_gap_terminal_walk_read_kmer_safe_terminal_extension"
    ]
    long_left_terminal_walk_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "long_left_terminal_walk_read_kmer_safe_terminal_extension"
    ]
    short_left_terminal_walk_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "short_left_terminal_walk_read_kmer_safe_terminal_extension"
    ]
    single_edge_short_left_terminal_walk_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "single_edge_short_left_terminal_walk_read_kmer_safe_terminal_extension"
    ]
    trimmed_terminal_walk_exact_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension"
    ]
    strong_pair_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "strong_pair_read_kmer_safe_terminal_extension"
    ]
    trimmed_strong_pair_exact_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "trimmed_strong_pair_exact_read_kmer_safe_terminal_extension"
    ]
    chained_trimmed_exact_strong_pair_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "chained_trimmed_exact_strong_pair_read_kmer_safe_terminal_extension"
    ]
    append_conflict_free_shared_strong_pair_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "append_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension"
    ]
    append_conflict_free_singleton_strong_pair_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "append_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension"
    ]
    append_chained_conflict_free_singleton_strong_pair_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension"
    ]
    append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension"
    ]
    append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension"
    ]
    append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension"
    ]
    append_bounded_conflict_strong_pair_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension"
    ]
    append_chained_bounded_conflict_strong_pair_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "append_chained_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension"
    ]
    conflict_free_long_strong_pair_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "conflict_free_long_strong_pair_read_kmer_safe_terminal_extension"
    ]
    chained_conflict_free_long_strong_pair_read_kmer_safe = [
        row
        for row in applied_rows
        if row.get("read_kmer_safe_promotion_reason", "")
        == "chained_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension"
    ]
    support_bypassed = [
        row
        for row in applied_rows
        if row.get("support_bypass_reason", "") != ""
    ]
    mate_containment_bypassed = [
        row
        for row in applied_rows
        if row.get("mate_containment_bypass_reason", "") != ""
    ]
    component_novel_pair_promoted = [
        row
        for row in applied_rows
        if row.get("component_novel_pair_support_promotion_reason", "") != ""
    ]
    existing_sequence_absorbed = [
        row
        for row in applied_rows
        if row.get("existing_sequence_absorbed", "") == "true"
    ]
    return {
        "input_records": str(len(input_records)),
        "input_bases": str(sum(len(record.seq) for record in input_records)),
        "candidate_rows": str(len(candidates)),
        "applied_rows": str(counts.get("applied", 0)),
        "applied_walk_rows": str(
            sum(row.get("source_status", "") == "walk_candidate" for row in applied)
        ),
        "output_records": str(len(output_records)),
        "output_bases": str(sum(len(record.seq) for record in output_records)),
        "added_records": str(len(output_records) - len(input_records)),
        "added_bases": str(
            sum(len(record.seq) for record in output_records)
            - sum(len(record.seq) for record in input_records)
        ),
        "suppressed_terminal_records": str(len(suppressed_records)),
        "suppressed_terminal_bases": str(sum(len(record.seq) for record in suppressed_records)),
        "suppressed_terminal_record_names": ";".join(record.name for record in suppressed_records),
        "filtered_role_rows": str(counts.get("filtered_role", 0)),
        "filtered_support_rows": str(counts.get("filtered_support", 0)),
        "filtered_support_margin_rows": str(counts.get("filtered_support_margin", 0)),
        "filtered_distant_support_margin_rows": str(
            counts.get("filtered_distant_support_margin", 0)
        ),
        "filtered_mate_containment_rows": str(
            counts.get("filtered_mate_containment", 0)
        ),
        "filtered_path_edge_rows": str(counts.get("filtered_path_edge", 0)),
        "filtered_walk_stop_reason_rows": str(counts.get("filtered_walk_stop_reason", 0)),
        "filtered_walk_chain_continuation_rows": str(
            counts.get("filtered_walk_chain_continuation", 0)
        ),
        "filtered_materialized_partial_terminal_source_rows": str(
            counts.get("filtered_materialized_partial_terminal_source", 0)
        ),
        "filtered_branch_rows": str(counts.get("filtered_branch", 0)),
        "filtered_overlap_rows": str(counts.get("filtered_overlap", 0)),
        "filtered_full_status_min_overlap_rows": str(
            counts.get("filtered_full_status_min_overlap", 0)
        ),
        "filtered_full_status_nonpositive_margin_rows": str(
            counts.get("filtered_full_status_nonpositive_margin", 0)
        ),
        "filtered_extension_bases_rows": str(counts.get("filtered_extension_bases", 0)),
        "filtered_gap_closed_rows": str(counts.get("filtered_gap_closed", 0)),
        "filtered_gap_closed_bases_rows": str(
            counts.get("filtered_gap_closed_bases", 0)
        ),
        "filtered_gap_overrun_rows": str(counts.get("filtered_gap_overrun", 0)),
        "filtered_gap_remaining_rows": str(counts.get("filtered_gap_remaining", 0)),
        "trimmed_overrun_rows": str(len(trimmed_rows)),
        "trimmed_overrun_bases": str(
            sum(parse_int(row.get("extension_trimmed_overrun_bases", "0")) for row in trimmed_rows)
        ),
        "filtered_equivalent_transcripts_rows": str(
            counts.get("filtered_equivalent_transcripts", 0)
        ),
        "missing_record_rows": str(counts.get("missing_record", 0)),
        "unsupported_orientation_rows": str(counts.get("unsupported_orientation", 0)),
        "existing_sequence_rows": str(counts.get("existing_sequence", 0)),
        "read_kmer_safety_rejected_rows": str(counts.get("read_kmer_unsafe", 0)),
        "applied_safe_rows": str(sum(has_role(row, "safe") for row in applied)),
        "applied_regression_review_rows": str(sum(has_role(row, "regression_review") for row in applied)),
        "applied_calibration_rows": str(sum(has_role(row, "calibration") for row in applied)),
        "read_kmer_safe_rows": str(len(read_kmer_safe)),
        "read_kmer_safety_promoted_rows": str(
            sum(
                row.get("status") == "applied"
                and row.get("read_kmer_safety_status") == "pass"
                and not has_role(row, "safe")
                for row in applied
            )
        ),
        "near_closed_read_kmer_safe_rows": str(len(near_closed_read_kmer_safe)),
        "applied_near_closed_read_kmer_safe_rows": str(
            sum(row.get("status") == "applied" for row in near_closed_read_kmer_safe)
        ),
        "exact_closed_read_kmer_safe_rows": str(len(exact_closed_read_kmer_safe)),
        "applied_exact_closed_read_kmer_safe_rows": str(
            sum(row.get("status") == "applied" for row in exact_closed_read_kmer_safe)
        ),
        "trimmed_exact_closed_read_kmer_safe_rows": str(
            len(trimmed_exact_closed_read_kmer_safe)
        ),
        "applied_trimmed_exact_closed_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in trimmed_exact_closed_read_kmer_safe
            )
        ),
        "trimmed_exact_chained_read_kmer_safe_rows": str(
            len(trimmed_exact_chained_read_kmer_safe)
        ),
        "applied_trimmed_exact_chained_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in trimmed_exact_chained_read_kmer_safe
            )
        ),
        "near_exact_chained_read_kmer_safe_rows": str(
            len(near_exact_chained_read_kmer_safe)
        ),
        "applied_near_exact_chained_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in near_exact_chained_read_kmer_safe
            )
        ),
        "near_full_conflict_free_read_kmer_safe_rows": str(
            len(near_full_conflict_free_read_kmer_safe)
        ),
        "applied_near_full_conflict_free_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in near_full_conflict_free_read_kmer_safe
            )
        ),
        "left_near_full_singleton_read_kmer_safe_rows": str(
            len(left_near_full_singleton_read_kmer_safe)
        ),
        "applied_left_near_full_singleton_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in left_near_full_singleton_read_kmer_safe
            )
        ),
        "left_tiny_gap_singleton_read_kmer_safe_rows": str(
            len(left_tiny_gap_singleton_read_kmer_safe)
        ),
        "applied_left_tiny_gap_singleton_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in left_tiny_gap_singleton_read_kmer_safe
            )
        ),
        "bounded_terminal_walk_read_kmer_safe_rows": str(
            len(bounded_terminal_walk_read_kmer_safe)
        ),
        "applied_bounded_terminal_walk_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in bounded_terminal_walk_read_kmer_safe
            )
        ),
        "long_gap_terminal_walk_read_kmer_safe_rows": str(
            len(long_gap_terminal_walk_read_kmer_safe)
        ),
        "applied_long_gap_terminal_walk_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in long_gap_terminal_walk_read_kmer_safe
            )
        ),
        "long_left_terminal_walk_read_kmer_safe_rows": str(
            len(long_left_terminal_walk_read_kmer_safe)
        ),
        "applied_long_left_terminal_walk_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in long_left_terminal_walk_read_kmer_safe
            )
        ),
        "short_left_terminal_walk_read_kmer_safe_rows": str(
            len(short_left_terminal_walk_read_kmer_safe)
        ),
        "applied_short_left_terminal_walk_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in short_left_terminal_walk_read_kmer_safe
            )
        ),
        "single_edge_short_left_terminal_walk_read_kmer_safe_rows": str(
            len(single_edge_short_left_terminal_walk_read_kmer_safe)
        ),
        "applied_single_edge_short_left_terminal_walk_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in single_edge_short_left_terminal_walk_read_kmer_safe
            )
        ),
        "trimmed_terminal_walk_exact_read_kmer_safe_rows": str(
            len(trimmed_terminal_walk_exact_read_kmer_safe)
        ),
        "applied_trimmed_terminal_walk_exact_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in trimmed_terminal_walk_exact_read_kmer_safe
            )
        ),
        "strong_pair_read_kmer_safe_rows": str(len(strong_pair_read_kmer_safe)),
        "applied_strong_pair_read_kmer_safe_rows": str(
            sum(row.get("status") == "applied" for row in strong_pair_read_kmer_safe)
        ),
        "trimmed_strong_pair_exact_read_kmer_safe_rows": str(
            len(trimmed_strong_pair_exact_read_kmer_safe)
        ),
        "applied_trimmed_strong_pair_exact_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in trimmed_strong_pair_exact_read_kmer_safe
            )
        ),
        "chained_trimmed_exact_strong_pair_read_kmer_safe_rows": str(
            len(chained_trimmed_exact_strong_pair_read_kmer_safe)
        ),
        "applied_chained_trimmed_exact_strong_pair_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in chained_trimmed_exact_strong_pair_read_kmer_safe
            )
        ),
        "append_conflict_free_shared_strong_pair_read_kmer_safe_rows": str(
            len(append_conflict_free_shared_strong_pair_read_kmer_safe)
        ),
        "applied_append_conflict_free_shared_strong_pair_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in append_conflict_free_shared_strong_pair_read_kmer_safe
            )
        ),
        "append_conflict_free_singleton_strong_pair_read_kmer_safe_rows": str(
            len(append_conflict_free_singleton_strong_pair_read_kmer_safe)
        ),
        "applied_append_conflict_free_singleton_strong_pair_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in append_conflict_free_singleton_strong_pair_read_kmer_safe
            )
        ),
        "append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_rows": str(
            len(append_chained_conflict_free_singleton_strong_pair_read_kmer_safe)
        ),
        "applied_append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in append_chained_conflict_free_singleton_strong_pair_read_kmer_safe
            )
        ),
        "append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_rows": str(
            len(append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe)
        ),
        "applied_append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe
            )
        ),
        "append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_rows": str(
            len(append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe)
        ),
        "applied_append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe
            )
        ),
        "append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_rows": str(
            len(append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe)
        ),
        "applied_append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe
            )
        ),
        "append_bounded_conflict_strong_pair_read_kmer_safe_rows": str(
            len(append_bounded_conflict_strong_pair_read_kmer_safe)
        ),
        "applied_append_bounded_conflict_strong_pair_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in append_bounded_conflict_strong_pair_read_kmer_safe
            )
        ),
        "append_chained_bounded_conflict_strong_pair_read_kmer_safe_rows": str(
            len(append_chained_bounded_conflict_strong_pair_read_kmer_safe)
        ),
        "applied_append_chained_bounded_conflict_strong_pair_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in append_chained_bounded_conflict_strong_pair_read_kmer_safe
            )
        ),
        "conflict_free_long_strong_pair_read_kmer_safe_rows": str(
            len(conflict_free_long_strong_pair_read_kmer_safe)
        ),
        "applied_conflict_free_long_strong_pair_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in conflict_free_long_strong_pair_read_kmer_safe
            )
        ),
        "chained_conflict_free_long_strong_pair_read_kmer_safe_rows": str(
            len(chained_conflict_free_long_strong_pair_read_kmer_safe)
        ),
        "applied_chained_conflict_free_long_strong_pair_read_kmer_safe_rows": str(
            sum(
                row.get("status") == "applied"
                for row in chained_conflict_free_long_strong_pair_read_kmer_safe
            )
        ),
        "support_bypassed_rows": str(len(support_bypassed)),
        "applied_support_bypassed_rows": str(
            sum(row.get("status") == "applied" for row in support_bypassed)
        ),
        "mate_containment_bypassed_rows": str(len(mate_containment_bypassed)),
        "applied_mate_containment_bypassed_rows": str(
            sum(row.get("status") == "applied" for row in mate_containment_bypassed)
        ),
        "component_novel_pair_support_unsafe_rows": str(
            counts.get("component_novel_pair_support_unsafe", 0)
        ),
        "component_novel_pair_support_promoted_rows": str(
            len(component_novel_pair_promoted)
        ),
        "applied_component_novel_pair_support_promoted_rows": str(
            sum(row.get("status") == "applied" for row in component_novel_pair_promoted)
        ),
        "existing_sequence_absorbed_rows": str(len(existing_sequence_absorbed)),
        "top_gene": top.get("gene_id", ""),
        "top_transcripts": top.get("transcripts", ""),
        "top_terminal_record": top.get("terminal_record", ""),
        "top_terminal_side": top.get("terminal_side", ""),
        "top_extension_bases": top.get("extension_bases", ""),
        "top_gap_remaining_bases": top.get("gap_remaining_bases", ""),
        "top_read_support": top.get("read_support", ""),
        "top_mate_containment_support": top.get("mate_containment_support", ""),
        "materialization_preset": args.materialization_preset,
        "require_safe": "true" if args.require_safe else "false",
        "allow_walk_candidates": "true" if args.allow_walk_candidates else "false",
        "allow_walk_stop_reasons": ";".join(args.allow_walk_stop_reason),
        "require_walk_chain_continuation": (
            "true" if args.require_walk_chain_continuation else "false"
        ),
        "require_materialized_partial_terminal_source": (
            "true" if args.require_materialized_partial_terminal_source else "false"
        ),
        "allow_same_gene_exact_closed_materialized_terminal_source": (
            "true"
            if args.allow_same_gene_exact_closed_materialized_terminal_source
            else "false"
        ),
        "min_same_gene_exact_closed_materialized_terminal_source_chain_depth": str(
            args.min_same_gene_exact_closed_materialized_terminal_source_chain_depth
        ),
        "allow_same_gene_near_closed_materialized_terminal_source": (
            "true"
            if args.allow_same_gene_near_closed_materialized_terminal_source
            else "false"
        ),
        "min_same_gene_near_closed_materialized_terminal_source_chain_depth": str(
            args.min_same_gene_near_closed_materialized_terminal_source_chain_depth
        ),
        "max_same_gene_materialized_terminal_source_extension_bases": str(
            args.max_same_gene_materialized_terminal_source_extension_bases
        ),
        "candidate_id_filters": ";".join(args.candidate_id),
        "gene_id_filters": ";".join(args.gene_id),
        "transcript_filters": ";".join(args.transcript),
        "terminal_record_filters": ";".join(args.terminal_record),
        "terminal_record_prefix_filters": ";".join(args.terminal_record_prefix),
        "reject_full_status_min_overlap_candidates": (
            "true" if args.reject_full_status_min_overlap_candidates else "false"
        ),
        "reject_full_status_nonpositive_margin_candidates": (
            "true"
            if args.reject_full_status_nonpositive_margin_candidates
            else "false"
        ),
        "allow_read_kmer_safe": "true" if args.allow_read_kmer_safe else "false",
        "allow_near_closed_read_kmer_safe": (
            "true" if args.allow_near_closed_read_kmer_safe else "false"
        ),
        "allow_exact_closed_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_exact_closed_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_trimmed_exact_closed_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_trimmed_exact_closed_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_trimmed_exact_chained_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_trimmed_exact_chained_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_near_exact_chained_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_near_exact_chained_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_near_full_conflict_free_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_near_full_conflict_free_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_left_near_full_singleton_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_left_near_full_singleton_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_left_tiny_gap_singleton_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_left_tiny_gap_singleton_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_bounded_terminal_walk_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_bounded_terminal_walk_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_long_gap_terminal_walk_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_long_gap_terminal_walk_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_long_left_terminal_walk_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_long_left_terminal_walk_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_short_left_terminal_walk_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_short_left_terminal_walk_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_single_edge_short_left_terminal_walk_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_single_edge_short_left_terminal_walk_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_strong_pair_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_strong_pair_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_trimmed_strong_pair_exact_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_trimmed_strong_pair_exact_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_chained_trimmed_exact_strong_pair_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_chained_trimmed_exact_strong_pair_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_append_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_append_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_append_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_append_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_append_chained_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_append_chained_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_append_bounded_conflict_strong_pair_gate_bypass": (
            "true"
            if args.allow_append_bounded_conflict_strong_pair_gate_bypass
            else "false"
        ),
        "allow_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_chained_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension": (
            "true"
            if args.allow_chained_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension
            else "false"
        ),
        "allow_component_novel_pair_supported": (
            "true" if args.allow_component_novel_pair_supported else "false"
        ),
        "allow_exact_closed_read_kmer_safe_mate_confirmed_singleton": (
            "true"
            if args.allow_exact_closed_read_kmer_safe_mate_confirmed_singleton
            else "false"
        ),
        "allow_exact_closed_read_kmer_safe_mate_bypass": (
            "true" if args.allow_exact_closed_read_kmer_safe_mate_bypass else "false"
        ),
        "allow_near_closed_read_kmer_safe_mate_confirmed_low_support": (
            "true"
            if args.allow_near_closed_read_kmer_safe_mate_confirmed_low_support
            else "false"
        ),
        "max_exact_closed_read_kmer_safe_mate_confirmed_support": str(
            args.max_exact_closed_read_kmer_safe_mate_confirmed_support
        ),
        "max_exact_closed_read_kmer_safe_mate_confirmed_singleton_bases": str(
            args.max_exact_closed_read_kmer_safe_mate_confirmed_singleton_bases
        ),
        "max_exact_closed_read_kmer_safe_trim_overrun_bases": str(
            args.max_exact_closed_read_kmer_safe_trim_overrun_bases
        ),
        "max_near_closed_read_kmer_safe_mate_confirmed_support": str(
            args.max_near_closed_read_kmer_safe_mate_confirmed_support
        ),
        "min_near_closed_read_kmer_safe_mate_containment_support": str(
            args.min_near_closed_read_kmer_safe_mate_containment_support
        ),
        "max_near_closed_read_kmer_safe_mate_confirmed_extension_bases": str(
            args.max_near_closed_read_kmer_safe_mate_confirmed_extension_bases
        ),
        "min_near_closed_read_kmer_safe_gap_closed_fraction": str(
            args.min_near_closed_read_kmer_safe_gap_closed_fraction
        ),
        "max_near_closed_read_kmer_safe_gap_remaining_bases": str(
            args.max_near_closed_read_kmer_safe_gap_remaining_bases
        ),
        "min_near_exact_chained_read_kmer_safe_gap_closed_fraction": str(
            args.min_near_exact_chained_read_kmer_safe_gap_closed_fraction
        ),
        "max_near_exact_chained_read_kmer_safe_gap_remaining_bases": str(
            args.max_near_exact_chained_read_kmer_safe_gap_remaining_bases
        ),
        "min_near_full_conflict_free_read_kmer_safe_support": str(
            args.min_near_full_conflict_free_read_kmer_safe_support
        ),
        "min_near_full_conflict_free_read_kmer_safe_gap_closed_fraction": str(
            args.min_near_full_conflict_free_read_kmer_safe_gap_closed_fraction
        ),
        "min_near_full_conflict_free_read_kmer_safe_extension_bases": str(
            args.min_near_full_conflict_free_read_kmer_safe_extension_bases
        ),
        "max_near_full_conflict_free_read_kmer_safe_gap_remaining_bases": str(
            args.max_near_full_conflict_free_read_kmer_safe_gap_remaining_bases
        ),
        "min_left_near_full_singleton_read_kmer_safe_overlap_bases": str(
            args.min_left_near_full_singleton_read_kmer_safe_overlap_bases
        ),
        "min_left_near_full_singleton_read_kmer_safe_gap_closed_fraction": str(
            args.min_left_near_full_singleton_read_kmer_safe_gap_closed_fraction
        ),
        "min_left_near_full_singleton_read_kmer_safe_extension_bases": str(
            args.min_left_near_full_singleton_read_kmer_safe_extension_bases
        ),
        "max_left_near_full_singleton_read_kmer_safe_extension_bases": str(
            args.max_left_near_full_singleton_read_kmer_safe_extension_bases
        ),
        "max_left_near_full_singleton_read_kmer_safe_gap_remaining_bases": str(
            args.max_left_near_full_singleton_read_kmer_safe_gap_remaining_bases
        ),
        "min_left_tiny_gap_singleton_read_kmer_safe_overlap_bases": str(
            args.min_left_tiny_gap_singleton_read_kmer_safe_overlap_bases
        ),
        "min_left_tiny_gap_singleton_read_kmer_safe_gap_closed_fraction": str(
            args.min_left_tiny_gap_singleton_read_kmer_safe_gap_closed_fraction
        ),
        "min_left_tiny_gap_singleton_read_kmer_safe_extension_bases": str(
            args.min_left_tiny_gap_singleton_read_kmer_safe_extension_bases
        ),
        "max_left_tiny_gap_singleton_read_kmer_safe_extension_bases": str(
            args.max_left_tiny_gap_singleton_read_kmer_safe_extension_bases
        ),
        "max_left_tiny_gap_singleton_read_kmer_safe_gap_remaining_bases": str(
            args.max_left_tiny_gap_singleton_read_kmer_safe_gap_remaining_bases
        ),
        "min_bounded_terminal_walk_read_kmer_safe_edge_count": str(
            args.min_bounded_terminal_walk_read_kmer_safe_edge_count
        ),
        "min_bounded_terminal_walk_read_kmer_safe_gap_closed_fraction": str(
            args.min_bounded_terminal_walk_read_kmer_safe_gap_closed_fraction
        ),
        "min_bounded_terminal_walk_read_kmer_safe_extension_bases": str(
            args.min_bounded_terminal_walk_read_kmer_safe_extension_bases
        ),
        "max_bounded_terminal_walk_read_kmer_safe_gap_remaining_bases": str(
            args.max_bounded_terminal_walk_read_kmer_safe_gap_remaining_bases
        ),
        "min_long_gap_terminal_walk_read_kmer_safe_edge_count": str(
            args.min_long_gap_terminal_walk_read_kmer_safe_edge_count
        ),
        "min_long_gap_terminal_walk_read_kmer_safe_extension_bases": str(
            args.min_long_gap_terminal_walk_read_kmer_safe_extension_bases
        ),
        "max_long_gap_terminal_walk_read_kmer_safe_gap_remaining_bases": str(
            args.max_long_gap_terminal_walk_read_kmer_safe_gap_remaining_bases
        ),
        "min_long_left_terminal_walk_read_kmer_safe_edge_count": str(
            args.min_long_left_terminal_walk_read_kmer_safe_edge_count
        ),
        "min_long_left_terminal_walk_read_kmer_safe_extension_bases": str(
            args.min_long_left_terminal_walk_read_kmer_safe_extension_bases
        ),
        "max_long_left_terminal_walk_read_kmer_safe_gap_remaining_bases": str(
            args.max_long_left_terminal_walk_read_kmer_safe_gap_remaining_bases
        ),
        "min_short_left_terminal_walk_read_kmer_safe_edge_count": str(
            args.min_short_left_terminal_walk_read_kmer_safe_edge_count
        ),
        "min_short_left_terminal_walk_read_kmer_safe_extension_bases": str(
            args.min_short_left_terminal_walk_read_kmer_safe_extension_bases
        ),
        "max_short_left_terminal_walk_read_kmer_safe_extension_bases": str(
            args.max_short_left_terminal_walk_read_kmer_safe_extension_bases
        ),
        "max_short_left_terminal_walk_read_kmer_safe_gap_remaining_bases": str(
            args.max_short_left_terminal_walk_read_kmer_safe_gap_remaining_bases
        ),
        "min_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases": str(
            args.min_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases
        ),
        "max_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases": str(
            args.max_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases
        ),
        "max_single_edge_short_left_terminal_walk_read_kmer_safe_gap_remaining_bases": str(
            args.max_single_edge_short_left_terminal_walk_read_kmer_safe_gap_remaining_bases
        ),
        "min_trimmed_terminal_walk_exact_read_kmer_safe_edge_count": str(
            args.min_trimmed_terminal_walk_exact_read_kmer_safe_edge_count
        ),
        "max_trimmed_terminal_walk_exact_read_kmer_safe_overrun_bases": str(
            args.max_trimmed_terminal_walk_exact_read_kmer_safe_overrun_bases
        ),
        "min_strong_pair_read_kmer_safe_support": str(
            args.min_strong_pair_read_kmer_safe_support
        ),
        "min_strong_pair_read_kmer_safe_support_margin": str(
            args.min_strong_pair_read_kmer_safe_support_margin
        ),
        "min_strong_pair_read_kmer_safe_mate_containment_support": str(
            args.min_strong_pair_read_kmer_safe_mate_containment_support
        ),
        "min_strong_pair_read_kmer_safe_gap_closed_fraction": str(
            args.min_strong_pair_read_kmer_safe_gap_closed_fraction
        ),
        "min_strong_pair_read_kmer_safe_extension_bases": str(
            args.min_strong_pair_read_kmer_safe_extension_bases
        ),
        "max_strong_pair_read_kmer_safe_gap_remaining_bases": str(
            args.max_strong_pair_read_kmer_safe_gap_remaining_bases
        ),
        "min_append_rechained_conflict_free_singleton_terminal_depth": str(
            args.min_append_rechained_conflict_free_singleton_terminal_depth
        ),
        "min_append_near_closed_conflict_free_singleton_gap_closed_fraction": str(
            args.min_append_near_closed_conflict_free_singleton_gap_closed_fraction
        ),
        "max_append_near_closed_conflict_free_singleton_gap_remaining_bases": str(
            args.max_append_near_closed_conflict_free_singleton_gap_remaining_bases
        ),
        "min_append_near_closed_conflict_free_singleton_extension_bases": str(
            args.min_append_near_closed_conflict_free_singleton_extension_bases
        ),
        "min_append_bounded_conflict_strong_pair_read_support": str(
            args.min_append_bounded_conflict_strong_pair_read_support
        ),
        "min_append_bounded_conflict_strong_pair_support_margin": str(
            args.min_append_bounded_conflict_strong_pair_support_margin
        ),
        "min_append_bounded_conflict_strong_pair_mate_containment_support": str(
            args.min_append_bounded_conflict_strong_pair_mate_containment_support
        ),
        "min_append_bounded_conflict_strong_pair_gap_closed_fraction": str(
            args.min_append_bounded_conflict_strong_pair_gap_closed_fraction
        ),
        "min_append_bounded_conflict_strong_pair_extension_bases": str(
            args.min_append_bounded_conflict_strong_pair_extension_bases
        ),
        "max_append_bounded_conflict_strong_pair_gap_remaining_bases": str(
            args.max_append_bounded_conflict_strong_pair_gap_remaining_bases
        ),
        "max_append_bounded_conflict_strong_pair_conflicting_reads": str(
            args.max_append_bounded_conflict_strong_pair_conflicting_reads
        ),
        "max_append_bounded_conflict_strong_pair_distant_conflicting_reads": str(
            args.max_append_bounded_conflict_strong_pair_distant_conflicting_reads
        ),
        "min_append_chained_bounded_conflict_terminal_depth": str(
            args.min_append_chained_bounded_conflict_terminal_depth
        ),
        "max_trimmed_strong_pair_exact_read_kmer_safe_overrun_bases": str(
            args.max_trimmed_strong_pair_exact_read_kmer_safe_overrun_bases
        ),
        "read_kmer_safety_enabled": "true" if args.read_kmer_safety_k > 0 else "false",
        "read_kmer_safety_k": str(args.read_kmer_safety_k),
        "max_extension_novel_read_kmers": str(args.max_extension_novel_read_kmers),
        "min_extension_read_kmer_support_fraction": str(args.min_extension_read_kmer_support_fraction),
        "component_novel_kmer_k": str(args.component_novel_kmer_k),
        "min_component_novel_pair_support": str(args.min_component_novel_pair_support),
        "min_component_novel_pair_supported_kmers": str(
            args.min_component_novel_pair_supported_kmers
        ),
        "min_component_novel_pair_supported_fraction": str(
            args.min_component_novel_pair_supported_fraction
        ),
        "secondary_min_component_novel_pair_supported_kmers": str(
            args.secondary_min_component_novel_pair_supported_kmers
        ),
        "secondary_min_component_novel_pair_supported_fraction": str(
            args.secondary_min_component_novel_pair_supported_fraction
        ),
        "min_candidate_read_support": str(args.min_candidate_read_support),
        "min_candidate_support_margin": str(args.min_candidate_support_margin),
        "min_candidate_distant_support_margin": str(
            args.min_candidate_distant_support_margin
        ),
        "min_candidate_mate_containment_support": str(
            args.min_candidate_mate_containment_support
        ),
        "min_candidate_path_edge_count": str(args.min_candidate_path_edge_count),
        "max_candidate_branch_points": str(args.max_candidate_branch_points),
        "min_candidate_branch_count_ratio": str(args.min_candidate_branch_count_ratio),
        "max_candidate_branch_second_count": str(args.max_candidate_branch_second_count),
        "min_candidate_overlap_bases": str(args.min_candidate_overlap_bases),
        "max_candidate_extension_bases": str(args.max_candidate_extension_bases),
        "min_candidate_gap_closed_fraction": str(args.min_candidate_gap_closed_fraction),
        "min_candidate_gap_closed_bases": str(args.min_candidate_gap_closed_bases),
        "max_candidate_gap_overrun_bases": str(args.max_candidate_gap_overrun_bases),
        "max_candidate_gap_remaining_bases": str(args.max_candidate_gap_remaining_bases),
        "max_candidate_trim_overrun_bases": str(args.max_candidate_trim_overrun_bases),
        "min_equivalent_candidate_transcripts": str(
            args.min_equivalent_candidate_transcripts
        ),
        "allow_existing_sequence_source_absorption": (
            "true" if args.allow_existing_sequence_source_absorption else "false"
        ),
        "suppress_extended_terminal_records": (
            "true" if args.suppress_extended_terminal_records else "false"
        ),
        "suppress_extended_terminal_records_promotion_reasons": ";".join(
            args.suppress_extended_terminal_records_promotion_reason or []
        ),
        "preserve_suppressed_terminal_records": ";".join(
            args.preserve_suppressed_terminal_record or []
        ),
        "out": str(args.out),
        "applied_out": str(args.applied_out),
        "selected_out": str(args.selected_out or ""),
    }


def next_output_name(prefix: str, start_index: int, used_names: set[str]) -> str:
    idx = max(start_index, next_prefix_index(prefix, used_names))
    while True:
        name = f"{prefix}_{idx}"
        if name not in used_names:
            return name
        idx += 1


def next_prefix_index(prefix: str, used_names: set[str]) -> int:
    pattern = re.compile(rf"^{re.escape(prefix)}_(\d+)$")
    indexes = [
        int(match.group(1))
        for name in used_names
        if (match := pattern.match(name)) is not None
    ]
    return max(indexes, default=0) + 1


def has_role(row: dict[str, str], role: str) -> bool:
    return role in row.get("guard_roles", "").split(";")


def role_join(values: Iterable[object]) -> str:
    roles: set[str] = set()
    for value in values:
        roles.update(part for part in str(value).split(";") if part)
    ordered = [role for role in ("safe", "regression_review", "calibration") if role in roles]
    ordered.extend(sorted(roles - set(ordered)))
    return ";".join(ordered)


def unique_join(values: Iterable[object]) -> str:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        for part in str(value).split(";"):
            if part and part not in seen:
                seen.add(part)
                out.append(part)
    return ";".join(out)


def max_int_string(values: Iterable[object]) -> str:
    parsed = [parse_int(value) for value in values if str(value) != ""]
    return str(max(parsed, default=0))


def min_float_string(values: Iterable[object]) -> str:
    parsed = [parse_float(value) for value in values if str(value) != ""]
    if not parsed:
        return ""
    return f"{min(parsed):.12g}"


def candidate_status_allowed(row: dict[str, str], allow_walk_candidates: bool) -> bool:
    return row.get("status") == "candidate" or (
        allow_walk_candidates and row.get("status") == "walk_candidate"
    )


def candidate_filter_allowed(row: dict[str, str], args: argparse.Namespace) -> bool:
    if args.candidate_id and row.get("candidate_id", "") not in set(args.candidate_id):
        return False
    if args.gene_id and row.get("gene_id", "") not in set(args.gene_id):
        return False
    if args.terminal_record and row.get("terminal_record", "") not in set(args.terminal_record):
        return False
    if not terminal_record_prefix_allowed(row, args.terminal_record_prefix):
        return False
    if args.transcript and not (split_multi(row.get("transcript", "")) & set(args.transcript)):
        return False
    return True


def terminal_record_prefix_allowed(row: dict[str, str], prefixes: list[str]) -> bool:
    if not prefixes:
        return True
    return any(row.get("terminal_record", "").startswith(prefix) for prefix in prefixes)


def candidate_read_support(row: dict[str, str]) -> int:
    if row.get("read_support", "") != "":
        return parse_int(row.get("read_support", "0"))
    return candidate_path_edge_count(row)


def candidate_path_edge_count(row: dict[str, str]) -> int:
    return parse_int(row.get("path_min_edge_count", "0"))


def candidate_branch_points(row: dict[str, str]) -> int:
    return parse_int(row.get("branch_points", "0"))


def candidate_branch_min_count_ratio(row: dict[str, str]) -> float:
    return parse_float(row.get("branch_min_count_ratio", "0"))


def candidate_branch_max_second_count(row: dict[str, str]) -> int:
    return parse_int(row.get("branch_max_second_count", "0"))


def candidate_branch_metadata_allowed(row: dict[str, str], args: argparse.Namespace) -> bool:
    if row.get("status") != "walk_candidate":
        return True
    points = candidate_branch_points(row)
    branch_guards_enabled = (
        args.max_candidate_branch_points >= 0
        or args.min_candidate_branch_count_ratio > 0
        or args.max_candidate_branch_second_count >= 0
    )
    dominant_branch = row.get("walk_stop_reason", "").startswith("dominant_branch")
    if branch_guards_enabled and dominant_branch and row.get("branch_points", "") == "":
        return False
    if args.max_candidate_branch_points >= 0 and points > args.max_candidate_branch_points:
        return False
    if points <= 0:
        return True
    if (
        args.min_candidate_branch_count_ratio > 0
        and (
            row.get("branch_min_count_ratio", "") == ""
            or candidate_branch_min_count_ratio(row) < args.min_candidate_branch_count_ratio
        )
    ):
        return False
    if (
        args.max_candidate_branch_second_count >= 0
        and (
            row.get("branch_max_second_count", "") == ""
            or candidate_branch_max_second_count(row) > args.max_candidate_branch_second_count
        )
    ):
        return False
    return True


def candidate_walk_stop_reason_allowed(row: dict[str, str], allowed: list[str]) -> bool:
    if row.get("status") != "walk_candidate" or not allowed:
        return True
    return row.get("walk_stop_reason", "") in set(allowed)


def candidate_walk_chain_continuation_allowed(
    row: dict[str, str],
    terminal: FastaRecord,
    required: bool,
) -> bool:
    if not required or row.get("status") != "walk_candidate":
        return True
    attrs = fasta_header_attrs(terminal.header)
    if attrs.get("materialized_partial_terminal_extension") != "true":
        return False
    if attrs.get("terminal_side", "") != row.get("terminal_side", ""):
        return False
    if attrs.get("gene_id", "") != row.get("gene_id", ""):
        return False
    return bool(split_multi(attrs.get("transcript", "")) & split_multi(row.get("transcript", "")))


def candidate_materialized_partial_terminal_source_allowed(
    row: dict[str, str],
    terminal: FastaRecord,
    args: argparse.Namespace,
) -> bool:
    if not args.require_materialized_partial_terminal_source:
        return True
    attrs = fasta_header_attrs(terminal.header)
    if attrs.get("materialized_partial_terminal_extension") != "true":
        return False
    if attrs.get("terminal_side", "") != row.get("terminal_side", ""):
        return False
    if attrs.get("gene_id", "") != row.get("gene_id", ""):
        return False
    if split_multi(attrs.get("transcript", "")) & split_multi(row.get("transcript", "")):
        return True
    if not same_gene_materialized_terminal_source_extension_allowed(row, args):
        return False
    if (
        args.allow_same_gene_exact_closed_materialized_terminal_source
        and parse_int(row.get("_terminal_materialized_chain_depth", "0"))
        >= args.min_same_gene_exact_closed_materialized_terminal_source_chain_depth
        and row.get("read_kmer_safe_promotion_reason", "")
        in EXACT_CLOSED_READ_KMER_SAFE_PROMOTION_REASONS
        and exact_closed_terminal_extension(row)
    ):
        return True
    if (
        args.allow_same_gene_near_closed_materialized_terminal_source
        and parse_int(row.get("_terminal_materialized_chain_depth", "0"))
        >= args.min_same_gene_near_closed_materialized_terminal_source_chain_depth
        and row.get("read_kmer_safe_promotion_reason", "")
        == "near_closed_read_kmer_safe"
        and candidate_gap_remaining_bases(row) > 0
        and candidate_gap_overrun_bases(row) == 0
    ):
        return True
    return False


def same_gene_materialized_terminal_source_extension_allowed(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    cap = args.max_same_gene_materialized_terminal_source_extension_bases
    return cap < 0 or candidate_extension_bases(row) <= cap


def fasta_header_attrs(header: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for part in header.split()[1:]:
        if "=" not in part:
            continue
        key, value = part.split("=", 1)
        attrs[key] = value
    return attrs


def split_multi(value: str) -> set[str]:
    return {part for part in value.split(";") if part}


def candidate_transcript_count(row: dict[str, str]) -> int:
    return len(split_multi(row.get("transcript", "")))


def candidate_support_margin(row: dict[str, str]) -> int:
    return candidate_read_support(row) - parse_int(row.get("conflicting_read_count", "0"))


def distant_conflicting_read_count(row: dict[str, str]) -> int:
    if row.get("distant_conflicting_read_count", "") != "":
        return parse_int(row.get("distant_conflicting_read_count", "0"))
    return parse_int(row.get("conflicting_read_count", "0"))


def candidate_distant_support_margin(row: dict[str, str]) -> int:
    if row.get("distant_support_margin", "") != "":
        return parse_int(row.get("distant_support_margin", "0"))
    return candidate_read_support(row) - distant_conflicting_read_count(row)


def candidate_mate_containment_support(row: dict[str, str]) -> int:
    return parse_int(row.get("mate_containment_support", "0"))


def candidate_gap_closed_fraction(row: dict[str, str]) -> float:
    if row.get("gap_closed_fraction", "") != "":
        return parse_float(row.get("gap_closed_fraction", "0"))
    gap_bases = parse_int(row.get("gap_bases", "0"))
    if gap_bases <= 0:
        return 0.0
    return min(1.0, candidate_extension_bases(row) / gap_bases)


def candidate_gap_closed_bases(row: dict[str, str]) -> int:
    gap_bases = parse_int(row.get("gap_bases", "0"))
    if gap_bases <= 0:
        return 0
    return min(gap_bases, candidate_extension_bases(row))


def candidate_extension_bases(row: dict[str, str]) -> int:
    return parse_int(row.get("extension_bases", "0"))


def candidate_gap_overrun_bases(row: dict[str, str]) -> int:
    gap_bases = parse_int(row.get("gap_bases", "0"))
    if gap_bases <= 0:
        return 0
    return max(0, candidate_extension_bases(row) - gap_bases)


def candidate_gap_remaining_bases(row: dict[str, str]) -> int:
    gap_bases = parse_int(row.get("gap_bases", "0"))
    if gap_bases <= 0:
        return 0
    return max(0, gap_bases - candidate_extension_bases(row))


def parse_int(value: object) -> int:
    try:
        return int(str(value))
    except ValueError:
        return 0


def parse_float(value: object) -> float:
    try:
        return float(str(value))
    except ValueError:
        return 0.0


def orient_sequence(seq: str, orientation: str) -> str | None:
    orientation = orientation or "+"
    if orientation == "+":
        return seq.upper()
    if orientation == "-":
        return reverse_complement(seq.upper())
    return None


def reverse_complement(seq: str) -> str:
    return seq.translate(DNA_COMPLEMENT)[::-1].upper()


def build_read_kmer_set(reads: list[str], k: int, scan_revcomp: bool) -> set[str]:
    if k <= 0:
        return set()
    out: set[str] = set()
    for read in reads:
        for seq in oriented_reads(read, scan_revcomp):
            out.update(kmers(seq, k))
    return out


def build_component_kmer_set(
    records: Iterable[FastaRecord], k: int, scan_revcomp: bool
) -> set[str]:
    if k <= 0:
        return set()
    out: set[str] = set()
    for record in records:
        for seq in oriented_reads(record.seq, scan_revcomp):
            out.update(kmers(seq, k))
    return out


def build_read_kmer_pair_counts(
    reads: Iterable[ReadRecord], k: int, scan_revcomp: bool
) -> dict[str, int]:
    if k <= 0:
        return {}
    pair_sets: dict[str, set[str]] = {}
    for read in reads:
        pair_id = read_pair_id(read.name)
        observed: set[str] = set()
        for seq in oriented_reads(read.seq, scan_revcomp):
            observed.update(kmers(seq, k))
        for mer in observed:
            pair_sets.setdefault(mer, set()).add(pair_id)
    return {mer: len(pair_ids) for mer, pair_ids in pair_sets.items()}


def read_pair_id(name: str) -> str:
    first = name.split()[0] if name.split() else name
    for suffix in ("/1", "/2"):
        if first.endswith(suffix):
            return first[: -len(suffix)]
    return first


def kmers(seq: str, k: int) -> set[str]:
    seq = seq.upper()
    if k <= 0 or len(seq) < k:
        return set()
    return {
        seq[idx : idx + k]
        for idx in range(0, len(seq) - k + 1)
        if "N" not in seq[idx : idx + k]
    }


def oriented_reads(seq: str, scan_revcomp: bool) -> list[str]:
    seq = seq.upper()
    if not scan_revcomp:
        return [seq]
    rc = reverse_complement(seq)
    return [seq] if rc == seq else [seq, rc]


def extended_header(name: str, row: dict[str, str], seq_len: int) -> str:
    return (
        f"{name} len={seq_len}"
        f" materialized_partial_terminal_extension=true"
        f" candidate_id={row.get('candidate_id', '')}"
        f" label={row.get('label', '')}"
        f" gene_id={row.get('gene_id', '')}"
        f" transcript={row.get('transcript', '')}"
        f" terminal_record={row.get('terminal_record', '')}"
        f" record_orientation={row.get('record_orientation', '+') or '+'}"
        f" terminal_side={row.get('terminal_side', '')}"
        f" walk_stop_reason={row.get('walk_stop_reason', '')}"
        f" branch_points={row.get('branch_points', '')}"
        f" branch_min_count_ratio={row.get('branch_min_count_ratio', '')}"
        f" branch_max_second_count={row.get('branch_max_second_count', '')}"
        f" extension_bases={row.get('extension_bases', '')}"
        f" gap_bases={row.get('gap_bases', '')}"
        f" gap_remaining_bases={row.get('gap_remaining_bases', '')}"
        f" read_support={row.get('read_support', '')}"
    )


def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    header: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append(FastaRecord(header, "".join(parts).upper()))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        records.append(FastaRecord(header, "".join(parts).upper()))
    return records


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for idx in range(0, len(record.seq), 80):
                handle.write(record.seq[idx : idx + 80] + "\n")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_fastx(path: Path) -> list[str]:
    with open_text_maybe_gzip(path) as handle:
        first = handle.readline()
        if not first:
            return []
        handle.seek(0)
        if first.startswith("@"):
            return read_fastq_sequences(handle)
        return read_fasta_sequences(handle)


def read_fastx_records(path: Path) -> list[ReadRecord]:
    with open_text_maybe_gzip(path) as handle:
        first = handle.readline()
        if not first:
            return []
        handle.seek(0)
        if first.startswith("@"):
            return read_fastq_records(handle)
        return read_fasta_sequence_records(handle)


def open_text_maybe_gzip(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_fastq_sequences(handle) -> list[str]:
    reads: list[str] = []
    while True:
        name = handle.readline()
        if not name:
            return reads
        seq = handle.readline().strip().upper()
        plus = handle.readline()
        qual = handle.readline()
        if not seq or not plus or not qual:
            raise ValueError("truncated FASTQ record")
        reads.append(seq)


def read_fastq_records(handle) -> list[ReadRecord]:
    reads: list[ReadRecord] = []
    while True:
        name = handle.readline()
        if not name:
            return reads
        seq = handle.readline().strip().upper()
        plus = handle.readline()
        qual = handle.readline()
        if not seq or not plus or not qual:
            raise ValueError("truncated FASTQ record")
        reads.append(ReadRecord(name[1:].split()[0] if name.startswith("@") else name, seq))


def read_fasta_sequences(handle) -> list[str]:
    records: list[str] = []
    parts: list[str] = []
    for raw in handle:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if parts:
                records.append("".join(parts).upper())
                parts = []
        else:
            parts.append(line)
    if parts:
        records.append("".join(parts).upper())
    return records


def read_fasta_sequence_records(handle) -> list[ReadRecord]:
    records: list[ReadRecord] = []
    header: str | None = None
    parts: list[str] = []
    for raw in handle:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append(ReadRecord(header.split()[0], "".join(parts).upper()))
            header = line[1:]
            parts = []
        else:
            parts.append(line)
    if header is not None:
        records.append(ReadRecord(header.split()[0], "".join(parts).upper()))
    return records


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


if __name__ == "__main__":
    raise SystemExit(main())
