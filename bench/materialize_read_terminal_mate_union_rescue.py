#!/usr/bin/env python3
"""Materialize read-terminal mate-union rescue rows as a replay FASTA."""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from summarize_read_terminal_mate_union_candidates import (
    branch_risk_rescue_row,
    number,
)


SUMMARY_FIELDS = [
    "selected_record_rows",
    "selected_candidate_rows",
    "selected_unique_candidate_sequences",
    "materialize_status_counts",
    "materialize_reason_counts",
    "input_assembly_records",
    "input_assembly_bases",
    "input_assembly_stitched_records",
    "input_assembly_stitched_bases",
    "input_assembly_stitched_overlap_min",
    "input_assembly_stitched_overlap_max",
    "read_terminal_stitch_candidate_records",
    "read_terminal_stitch_candidate_bases",
    "read_terminal_input_stitched_records",
    "read_terminal_input_stitched_bases",
    "read_terminal_input_stitched_overlap_min",
    "read_terminal_input_stitched_overlap_max",
    "appended_records",
    "appended_bases",
    "stitched_candidate_records",
    "stitched_candidate_bases",
    "stitched_candidate_overlap_min",
    "stitched_candidate_overlap_max",
    "assembly_stitch_target_records",
    "assembly_stitch_target_bases",
    "assembly_stitch_extra_target_records",
    "assembly_stitch_extra_target_bases",
    "assembly_stitched_records",
    "assembly_stitched_bases",
    "assembly_stitched_overlap_min",
    "assembly_stitched_overlap_max",
    "terminal_kmer_extend_records",
    "terminal_kmer_extend_prefix_bases",
    "terminal_kmer_extend_suffix_bases",
    "terminal_kmer_extend_total_bases",
    "terminal_kmer_extend_rejected_new_contained_records",
    "terminal_kmer_extend_rejected_new_contained_bases",
    "terminal_kmer_extend_reject_fallback_records",
    "terminal_kmer_extend_reject_fallback_bases",
    "terminal_kmer_extend_rejected_high_overlap_records",
    "terminal_kmer_extend_rejected_high_overlap_bases",
    "terminal_kmer_extend_high_overlap_fallback_records",
    "terminal_kmer_extend_high_overlap_fallback_bases",
    "terminal_kmer_extend_total_add_filtered_records",
    "terminal_kmer_extend_total_add_filtered_bases",
    "terminal_kmer_extend_skipped_short_records",
    "terminal_kmer_extend_skipped_short_bases",
    "terminal_kmer_extend_k",
    "terminal_kmer_extend_min_count",
    "terminal_kmer_extend_max_add_per_side",
    "terminal_kmer_extend_reject_fallback_max_add_per_side",
    "terminal_kmer_extend_reject_high_overlap_fraction",
    "terminal_kmer_extend_reject_high_overlap_min_bases",
    "terminal_kmer_extend_min_record_bases",
    "terminal_kmer_extend_min_total_add_bases",
    "terminal_kmer_extend_read_records",
    "terminal_kmer_restitch_records",
    "terminal_kmer_restitch_bases",
    "terminal_kmer_restitch_overlap_min",
    "terminal_kmer_restitch_overlap_max",
    "terminal_kmer_restitch_min_overlap",
    "terminal_kmer_restitch_extend_records",
    "terminal_kmer_restitch_extend_prefix_bases",
    "terminal_kmer_restitch_extend_suffix_bases",
    "terminal_kmer_restitch_extend_total_bases",
    "terminal_kmer_restitch_extend_rejected_new_contained_records",
    "terminal_kmer_restitch_extend_rejected_new_contained_bases",
    "terminal_kmer_restitch_extend_skipped_short_records",
    "terminal_kmer_restitch_extend_skipped_short_bases",
    "terminal_kmer_restitch_extend_k",
    "terminal_kmer_restitch_extend_min_count",
    "terminal_kmer_restitch_extend_max_add_per_side",
    "terminal_kmer_restitch_extend_min_record_bases",
    "terminal_kmer_restitch_extend_read_records",
    "terminal_kmer_contained_output_pruned_records",
    "terminal_kmer_contained_output_pruned_bases",
    "path_overlap_alternative_output_pruned_records",
    "path_overlap_alternative_output_pruned_bases",
    "tail_alternative_output_pruned_records",
    "tail_alternative_output_pruned_bases",
    "contained_output_pruned_records",
    "contained_output_pruned_bases",
    "near_duplicate_output_pruned_records",
    "near_duplicate_output_pruned_bases",
    "near_duplicate_output_max_diffs",
    "near_duplicate_output_min_bases",
    "contained_rich_replay_pruned_records",
    "contained_rich_replay_pruned_bases",
    "contained_rich_replay_min_contained_fraction",
    "contained_rich_replay_min_bases",
    "skipped_exact_duplicate_candidates",
    "skipped_input_assembly_stitched_exact_duplicate_candidates",
    "skipped_read_terminal_input_stitched_exact_duplicate_candidates",
    "skipped_stitched_exact_duplicate_candidates",
    "skipped_assembly_stitched_exact_duplicate_candidates",
    "skipped_terminal_kmer_restitched_exact_duplicate_records",
    "skipped_missing_candidate_rows",
    "skipped_empty_sequence_candidates",
    "skipped_materialize_gate_candidates",
    "replay_records",
    "replay_bases",
    "selected_candidate_truth_supported",
    "selected_candidate_truth_uncontained",
    "selected_truth_class_improved",
    "selected_truth_class_worsened",
    "selected_coverage_improved",
    "selected_coverage_worsened",
    "selected_divergence_units_max",
    "appended_candidate_truth_supported",
    "appended_candidate_truth_uncontained",
    "appended_truth_class_improved",
    "appended_truth_class_worsened",
    "appended_coverage_improved",
    "appended_coverage_worsened",
    "appended_divergence_units_max",
]

DEFAULT_TERMINAL_KMER_EXTEND_K = 17
DEFAULT_TERMINAL_KMER_EXTEND_MAX_ADD_PER_SIDE = 80
DEFAULT_TERMINAL_KMER_RESTITCH_EXTEND_MAX_ADD_PER_SIDE = 480


@dataclass
class TerminalKmerExtensionSummary:
    records: int = 0
    prefix_bases: int = 0
    suffix_bases: int = 0
    rejected_new_contained_records: int = 0
    rejected_new_contained_bases: int = 0
    reject_fallback_records: int = 0
    reject_fallback_bases: int = 0
    rejected_high_overlap_records: int = 0
    rejected_high_overlap_bases: int = 0
    high_overlap_fallback_records: int = 0
    high_overlap_fallback_bases: int = 0
    total_add_filtered_records: int = 0
    total_add_filtered_bases: int = 0
    skipped_short_records: int = 0
    skipped_short_bases: int = 0
    read_records: int = 0
    k: int = 0
    min_count: int = 0
    max_add_per_side: int = 0
    reject_fallback_max_add_per_side: int = 0
    reject_high_overlap_fraction: float = 0.0
    reject_high_overlap_min_bases: int = 0
    min_record_bases: int = 0
    min_total_add_bases: int = 0

    @property
    def total_bases(self) -> int:
        return self.prefix_bases + self.suffix_bases


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Select annotated read-terminal mate-union rescue rows, join them "
            "back to probe candidate sequences, and optionally append the "
            "non-duplicate candidates to an existing assembly FASTA."
        )
    )
    parser.add_argument("--records", required=True, help="annotated records TSV")
    parser.add_argument("--candidates", required=True, help="probe candidate TSV")
    parser.add_argument(
        "--assembly",
        help="optional assembly FASTA to copy before appending selected candidates",
    )
    parser.add_argument("--out", required=True, help="replay FASTA output")
    parser.add_argument("--summary-out", required=True, help="summary TSV output")
    parser.add_argument(
        "--selected-records-out",
        help="optional selected annotated records TSV with materialization status",
    )
    parser.add_argument(
        "--selected-candidates-out",
        help="optional selected candidate TSV with candidate_sequence retained",
    )
    parser.add_argument(
        "--recommendation",
        help=(
            "optional rank-1/recommendation TSV; the first recommended row supplies "
            "mate_kind, alignment_mode, and candidate_status filters unless they "
            "are explicitly provided"
        ),
    )
    parser.add_argument(
        "--require-recommendation",
        action="store_true",
        help="exit nonzero when --recommendation has no recommended=true row",
    )
    parser.add_argument(
        "--select-one-ended-branch-risk-rescue",
        action="store_true",
        help=(
            "select the same branch-risk rescue rows used by the candidate "
            "summarizer: branch-risk union candidates with divergence <=4, "
            "coverage improved, and no truth-class worsening"
        ),
    )
    parser.add_argument(
        "--select-all-union-candidates",
        action="store_true",
        help=(
            "select all union/anchor-union candidate rows after explicit "
            "mate/alignment/status/id filters; useful for truth-free "
            "materialization audits"
        ),
    )
    parser.add_argument("--mate-kind", action="append", default=[])
    parser.add_argument("--alignment-mode", action="append", default=[])
    parser.add_argument("--candidate-status", action="append", default=[])
    parser.add_argument("--candidate-id", action="append", default=[])
    parser.add_argument(
        "--allow-exact-duplicates",
        action="store_true",
        help="append candidates even when their sequence already exists in assembly",
    )
    parser.add_argument(
        "--stitch-input-assembly-records",
        action="store_true",
        help=(
            "append exact suffix/prefix stitches between input assembly records "
            "before materializing mate-union rescue candidates"
        ),
    )
    parser.add_argument(
        "--stitch-input-assembly-records-min-overlap",
        type=int,
        default=100,
        help="minimum exact overlap for --stitch-input-assembly-records",
    )
    parser.add_argument(
        "--stitch-input-assembly-read-terminal-candidates",
        help=(
            "read-terminal candidate records TSV; selected candidates are used "
            "as extra exact-overlap stitch targets for input assembly records "
            "but are not copied directly into the replay output"
        ),
    )
    parser.add_argument(
        "--stitch-input-assembly-read-terminal-candidates-status",
        action="append",
        default=[],
        help=(
            "read-terminal candidate status to keep before input-assembly "
            "stitching; may be repeated, defaults to accepted"
        ),
    )
    parser.add_argument(
        "--stitch-input-assembly-read-terminal-candidates-min-overlap",
        type=int,
        default=100,
        help=(
            "minimum exact overlap for input assembly/read-terminal candidate "
            "stitches"
        ),
    )
    parser.add_argument(
        "--stitch-input-assembly-read-terminal-candidates-min-source-mean-cov",
        type=float,
        default=9.0,
        help=(
            "keep a read-terminal stitch candidate when source_mean_cov is at "
            "least this value; set below 0 to disable this arm"
        ),
    )
    parser.add_argument(
        "--stitch-input-assembly-read-terminal-candidates-min-source-bridge-support-sum",
        type=float,
        default=1.0,
        help=(
            "keep a read-terminal stitch candidate when source_bridge_support_sum "
            "is at least this value; set below 0 to disable this arm"
        ),
    )
    parser.add_argument(
        "--stitch-appended-candidates",
        action="store_true",
        help=(
            "after normal materialization, append exact suffix/prefix stitches "
            "between appended rescue candidates"
        ),
    )
    parser.add_argument(
        "--stitch-appended-candidates-min-overlap",
        type=int,
        default=25,
        help="minimum exact overlap for --stitch-appended-candidates",
    )
    parser.add_argument(
        "--stitch-appended-candidates-with-assembly-records",
        action="store_true",
        help=(
            "after appended-candidate stitching, append exact suffix/prefix "
            "stitches between replay-derived candidates and existing assembly "
            "records, considering both assembly orientations"
        ),
    )
    parser.add_argument(
        "--stitch-appended-candidates-with-assembly-records-min-overlap",
        type=int,
        default=25,
        help="minimum exact overlap for --stitch-appended-candidates-with-assembly-records",
    )
    parser.add_argument(
        "--stitch-appended-candidates-extra-assembly",
        action="append",
        default=[],
        help=(
            "additional FASTA whose records are considered as candidate-to-assembly "
            "stitch targets but are not copied into the replay output"
        ),
    )
    parser.add_argument(
        "--min-materialize-candidate-contains-component-records",
        type=float,
        help=(
            "minimum candidate_contains_component_records before a "
            "non-duplicate rescue candidate may be appended; this can require "
            "source+mate consolidation without demanding a third extra partial"
        ),
    )
    parser.add_argument(
        "--min-materialize-candidate-contains-extra-component-records",
        type=float,
        help=(
            "minimum candidate_contains_extra_component_records before a "
            "non-duplicate rescue candidate may be appended"
        ),
    )
    parser.add_argument(
        "--min-materialize-candidate-contains-extra-anchor-score",
        type=float,
        help=(
            "minimum candidate_contains_extra_anchor_score before a "
            "non-duplicate rescue candidate may be appended"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-extend-left",
        action="append",
        default=[],
        help=(
            "FASTQ used to build read k-mer counts for an opt-in unique terminal "
            "extension pass over replay output records; may be repeated"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-extend-right",
        action="append",
        default=[],
        help=(
            "FASTQ used to build read k-mer counts for an opt-in unique terminal "
            "extension pass over replay output records; may be repeated"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-extend-k",
        type=int,
        default=DEFAULT_TERMINAL_KMER_EXTEND_K,
        help="k-mer length for --terminal-kmer-extend-left/--terminal-kmer-extend-right",
    )
    parser.add_argument(
        "--terminal-kmer-extend-min-count",
        type=int,
        default=2,
        help="minimum read k-mer count for each unique terminal extension step",
    )
    parser.add_argument(
        "--terminal-kmer-extend-max-add-per-side",
        type=int,
        default=DEFAULT_TERMINAL_KMER_EXTEND_MAX_ADD_PER_SIDE,
        help="maximum bases added per record side by terminal k-mer extension",
    )
    parser.add_argument(
        "--terminal-kmer-extend-min-record-bases",
        type=int,
        default=0,
        help=(
            "minimum replay output record length eligible for terminal k-mer "
            "extension; zero disables this filter"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-extend-min-total-add-bases",
        type=int,
        default=0,
        help=(
            "minimum total prefix+suffix bases added before emitting a terminal "
            "k-mer extension; zero disables this filter"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-extend-reject-new-contained-records",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "reject a terminal k-mer extension when the extended record would "
            "newly contain another replay output record in either orientation"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-extend-reject-fallback-max-add-per-side",
        type=int,
        default=0,
        help=(
            "when --terminal-kmer-extend-reject-new-contained-records rejects "
            "an extension, retry once with this smaller max-add cap; zero disables"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-extend-reject-high-overlap-fraction",
        type=float,
        default=0.0,
        help=(
            "reject a terminal k-mer extension when another output record shares "
            "a contiguous block covering at least this fraction of the extended "
            "record; zero disables"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-extend-reject-high-overlap-min-bases",
        type=int,
        default=0,
        help=(
            "minimum contiguous overlap bases before high-overlap terminal "
            "extension rejection can trigger"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-extend-append",
        action="store_true",
        help=(
            "append terminal k-mer extended records while retaining the source "
            "records instead of replacing them"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-extend-require-both-sides",
        action="store_true",
        help=(
            "emit terminal k-mer extended records only when both prefix and "
            "suffix bases are added"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-restitch-records",
        action="store_true",
        help=(
            "after optional terminal k-mer extension, append exact-overlap "
            "stitches between all replay output records"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-restitch-min-overlap",
        type=int,
        default=50,
        help="minimum exact overlap for --terminal-kmer-restitch-records",
    )
    parser.add_argument(
        "--terminal-kmer-restitch-extend-records",
        action="store_true",
        help=(
            "after terminal k-mer restitching, extend the newly restitched "
            "records again with the same unique read k-mer rule"
        ),
    )
    parser.add_argument(
        "--terminal-kmer-restitch-extend-max-add-per-side",
        type=int,
        default=DEFAULT_TERMINAL_KMER_RESTITCH_EXTEND_MAX_ADD_PER_SIDE,
        help=(
            "maximum bases added per restitched record side by "
            "--terminal-kmer-restitch-extend-records"
        ),
    )
    parser.add_argument(
        "--drop-contained-output-records",
        action="store_true",
        help=(
            "after all replay, stitch, and terminal-extension steps, drop output "
            "records exactly contained in another retained output record in "
            "either orientation"
        ),
    )
    parser.add_argument(
        "--drop-contained-output-records-min-bases",
        type=int,
        default=0,
        help=(
            "when dropping contained output records, only drop records at least "
            "this long; zero keeps the legacy all-length behavior"
        ),
    )
    parser.add_argument(
        "--drop-terminal-kmer-contained-output-records",
        action="store_true",
        help=(
            "after terminal-kmer extension, drop non-terminal-kmer output "
            "records that are exactly contained in a terminal-kmer-extended "
            "output record"
        ),
    )
    parser.add_argument(
        "--drop-path-overlap-alternative-output-records",
        action="store_true",
        help=(
            "drop output records with a reciprocal unitig-path overlap "
            "alternative that is sufficiently stronger or longer"
        ),
    )
    parser.add_argument(
        "--drop-tail-alternative-output-records",
        action="store_true",
        help=(
            "drop selected read-terminal/source-sink tail alternatives with "
            "a supported longer or paired tail record"
        ),
    )
    parser.add_argument(
        "--drop-near-duplicate-output-records-max-diffs",
        type=int,
        default=0,
        help=(
            "after contained-output pruning, drop same-length output records "
            "whose Hamming distance to an earlier retained record is at most "
            "this value; zero disables"
        ),
    )
    parser.add_argument(
        "--drop-near-duplicate-output-records-min-bases",
        type=int,
        default=0,
        help=(
            "minimum record length eligible for near-duplicate output pruning; "
            "zero allows all lengths"
        ),
    )
    parser.add_argument(
        "--drop-contained-rich-replay-records-min-contained-fraction",
        type=float,
        default=0.0,
        help=(
            "drop replay-derived output records when they contain a shorter "
            "retained record covering at least this fraction of the replay "
            "record; zero disables"
        ),
    )
    parser.add_argument(
        "--drop-contained-rich-replay-records-min-bases",
        type=int,
        default=0,
        help="minimum replay-derived record length eligible for contained-rich pruning",
    )
    parser.add_argument(
        "--record-prefix",
        default="mateunion_rescue",
        help="prefix for appended FASTA record names",
    )
    args = parser.parse_args()
    if args.stitch_input_assembly_records_min_overlap < 1:
        raise SystemExit("--stitch-input-assembly-records-min-overlap must be positive")
    if args.stitch_input_assembly_read_terminal_candidates_min_overlap < 1:
        raise SystemExit(
            "--stitch-input-assembly-read-terminal-candidates-min-overlap must be positive"
        )
    if args.stitch_appended_candidates_min_overlap < 1:
        raise SystemExit("--stitch-appended-candidates-min-overlap must be positive")
    if args.stitch_appended_candidates_with_assembly_records_min_overlap < 1:
        raise SystemExit(
            "--stitch-appended-candidates-with-assembly-records-min-overlap must be positive"
        )
    if args.terminal_kmer_extend_left or args.terminal_kmer_extend_right:
        if args.terminal_kmer_extend_k < 2:
            raise SystemExit("--terminal-kmer-extend-k must be at least 2")
        if args.terminal_kmer_extend_min_count < 1:
            raise SystemExit("--terminal-kmer-extend-min-count must be positive")
        if args.terminal_kmer_extend_max_add_per_side < 1:
            raise SystemExit(
                "--terminal-kmer-extend-max-add-per-side must be positive"
            )
        if args.terminal_kmer_extend_min_record_bases < 0:
            raise SystemExit("--terminal-kmer-extend-min-record-bases must be non-negative")
        if args.terminal_kmer_extend_min_total_add_bases < 0:
            raise SystemExit(
                "--terminal-kmer-extend-min-total-add-bases must be non-negative"
            )
        if args.terminal_kmer_extend_reject_fallback_max_add_per_side < 0:
            raise SystemExit(
                "--terminal-kmer-extend-reject-fallback-max-add-per-side must be non-negative"
            )
        if (
            args.terminal_kmer_extend_reject_fallback_max_add_per_side
            and args.terminal_kmer_extend_reject_fallback_max_add_per_side
            >= args.terminal_kmer_extend_max_add_per_side
        ):
            raise SystemExit(
                "--terminal-kmer-extend-reject-fallback-max-add-per-side must be smaller than --terminal-kmer-extend-max-add-per-side"
            )
        if not 0.0 <= args.terminal_kmer_extend_reject_high_overlap_fraction <= 1.0:
            raise SystemExit(
                "--terminal-kmer-extend-reject-high-overlap-fraction must be between 0 and 1"
            )
        if args.terminal_kmer_extend_reject_high_overlap_min_bases < 0:
            raise SystemExit(
                "--terminal-kmer-extend-reject-high-overlap-min-bases must be non-negative"
            )
    if args.terminal_kmer_restitch_min_overlap < 1:
        raise SystemExit("--terminal-kmer-restitch-min-overlap must be positive")
    if args.terminal_kmer_restitch_extend_max_add_per_side < 1:
        raise SystemExit(
            "--terminal-kmer-restitch-extend-max-add-per-side must be positive"
        )
    if args.drop_contained_output_records_min_bases < 0:
        raise SystemExit(
            "--drop-contained-output-records-min-bases must be non-negative"
        )
    if args.drop_near_duplicate_output_records_max_diffs < 0:
        raise SystemExit(
            "--drop-near-duplicate-output-records-max-diffs must be non-negative"
        )
    if args.drop_near_duplicate_output_records_min_bases < 0:
        raise SystemExit(
            "--drop-near-duplicate-output-records-min-bases must be non-negative"
        )
    if not 0.0 <= args.drop_contained_rich_replay_records_min_contained_fraction <= 1.0:
        raise SystemExit(
            "--drop-contained-rich-replay-records-min-contained-fraction must be between 0 and 1"
        )
    if args.drop_contained_rich_replay_records_min_bases < 0:
        raise SystemExit(
            "--drop-contained-rich-replay-records-min-bases must be non-negative"
        )
    if args.terminal_kmer_restitch_extend_records and not (
        args.terminal_kmer_extend_left or args.terminal_kmer_extend_right
    ):
        raise SystemExit(
            "--terminal-kmer-restitch-extend-records requires terminal k-mer FASTQ input"
        )

    records = read_tsv(Path(args.records))
    candidates = read_tsv(Path(args.candidates))
    candidate_by_id = {row.get("candidate_id", ""): row for row in candidates}

    recommended_filters = recommendation_filters(
        Path(args.recommendation) if args.recommendation else None,
        require=args.require_recommendation,
    )
    mate_kinds = set(args.mate_kind) or set(recommended_filters.get("mate_kind", []))
    alignment_modes = set(args.alignment_mode) or set(
        recommended_filters.get("alignment_mode", [])
    )
    candidate_statuses = set(args.candidate_status) or set(
        recommended_filters.get("candidate_status", [])
    )
    candidate_ids = set(args.candidate_id)

    selected = [
        row
        for row in records
        if selected_record(
            row,
            select_rescue=args.select_one_ended_branch_risk_rescue,
            select_all_union_candidates=args.select_all_union_candidates,
            mate_kinds=mate_kinds,
            alignment_modes=alignment_modes,
            candidate_statuses=candidate_statuses,
            candidate_ids=candidate_ids,
        )
    ]

    assembly_records = read_fasta(Path(args.assembly)) if args.assembly else []
    extra_assembly_records = []
    for extra_assembly in args.stitch_appended_candidates_extra_assembly:
        extra_assembly_records.extend(read_fasta(Path(extra_assembly)))
    assembly_stitch_target_records = assembly_records + extra_assembly_records
    seen_sequences = {sequence for _, sequence in assembly_records}
    output_records = list(assembly_records)
    annotated_records: list[dict[str, str]] = []
    selected_candidates: list[dict[str, str]] = []
    appended_rows: list[dict[str, str]] = []
    appended_records: list[tuple[str, str]] = []
    input_assembly_stitched_records: list[tuple[str, str]] = []
    input_assembly_stitched_overlaps: list[int] = []
    read_terminal_stitch_candidate_records: list[tuple[str, str]] = []
    read_terminal_input_stitched_records: list[tuple[str, str]] = []
    read_terminal_input_stitched_overlaps: list[int] = []
    stitched_records: list[tuple[str, str]] = []
    stitched_overlaps: list[int] = []
    assembly_stitched_records: list[tuple[str, str]] = []
    assembly_stitched_overlaps: list[int] = []
    terminal_kmer_extend_summary = TerminalKmerExtensionSummary()
    terminal_kmer_restitched_records: list[tuple[str, str]] = []
    terminal_kmer_restitched_overlaps: list[int] = []
    terminal_kmer_restitch_extend_summary = TerminalKmerExtensionSummary()
    missing_candidate_rows = 0
    empty_sequence_rows = 0
    duplicate_rows = 0
    input_assembly_stitched_duplicate_rows = 0
    read_terminal_input_stitched_duplicate_rows = 0
    stitched_duplicate_rows = 0
    assembly_stitched_duplicate_rows = 0
    terminal_kmer_restitched_duplicate_rows = 0
    contained_output_pruned_records: list[tuple[str, str]] = []
    terminal_kmer_contained_output_pruned_records: list[tuple[str, str]] = []
    path_overlap_alternative_output_pruned_records: list[tuple[str, str]] = []
    tail_alternative_output_pruned_records: list[tuple[str, str]] = []
    near_duplicate_output_pruned_records: list[tuple[str, str]] = []
    contained_rich_replay_pruned_records: list[tuple[str, str]] = []
    materialize_gate_rows = 0
    selected_sequence_keys: set[str] = set()

    if args.stitch_input_assembly_records:
        (
            input_assembly_stitched_records,
            input_assembly_stitched_overlaps,
            input_assembly_stitched_duplicate_rows,
        ) = stitch_input_assembly_records(
            assembly_records,
            seen_sequences,
            record_prefix=args.record_prefix,
            min_overlap=args.stitch_input_assembly_records_min_overlap,
        )
        output_records.extend(input_assembly_stitched_records)

    if args.stitch_input_assembly_read_terminal_candidates:
        read_terminal_stitch_candidate_records = (
            read_terminal_stitch_candidate_records_from_tsv(
                Path(args.stitch_input_assembly_read_terminal_candidates),
                record_prefix=args.record_prefix,
                statuses=set(
                    args.stitch_input_assembly_read_terminal_candidates_status
                    or ["accepted"]
                ),
                min_source_mean_cov=(
                    args.stitch_input_assembly_read_terminal_candidates_min_source_mean_cov
                ),
                min_source_bridge_support_sum=(
                    args.stitch_input_assembly_read_terminal_candidates_min_source_bridge_support_sum
                ),
            )
        )
        (
            read_terminal_input_stitched_records,
            read_terminal_input_stitched_overlaps,
            read_terminal_input_stitched_duplicate_rows,
        ) = stitch_input_assembly_read_terminal_candidate_records(
            assembly_records,
            read_terminal_stitch_candidate_records,
            seen_sequences,
            record_prefix=args.record_prefix,
            min_overlap=(
                args.stitch_input_assembly_read_terminal_candidates_min_overlap
            ),
        )
        output_records.extend(read_terminal_input_stitched_records)

    for row in selected:
        candidate_id = row.get("candidate_id", "")
        candidate = candidate_by_id.get(candidate_id)
        materialized = dict(row)
        materialized["materialize_status"] = ""
        materialized["materialize_reason"] = ""
        materialized["materialized_record"] = ""
        if candidate is None:
            missing_candidate_rows += 1
            materialized["materialize_status"] = "skipped"
            materialized["materialize_reason"] = "missing_candidate"
            annotated_records.append(materialized)
            continue
        selected_candidates.append(candidate)
        sequence = candidate.get("candidate_sequence", "").upper()
        if sequence:
            selected_sequence_keys.add(sequence)
        if not sequence:
            empty_sequence_rows += 1
            materialized["materialize_status"] = "skipped"
            materialized["materialize_reason"] = "empty_sequence"
            annotated_records.append(materialized)
            continue
        if not args.allow_exact_duplicates and sequence in seen_sequences:
            duplicate_rows += 1
            materialized["materialize_status"] = "skipped"
            materialized["materialize_reason"] = "exact_duplicate"
            annotated_records.append(materialized)
            continue
        gate_reason = materialize_gate_reason(
            row,
            min_component_records=(
                args.min_materialize_candidate_contains_component_records
            ),
            min_extra_component_records=(
                args.min_materialize_candidate_contains_extra_component_records
            ),
            min_extra_anchor_score=args.min_materialize_candidate_contains_extra_anchor_score,
        )
        if gate_reason:
            materialize_gate_rows += 1
            materialized["materialize_status"] = "skipped"
            materialized["materialize_reason"] = gate_reason
            annotated_records.append(materialized)
            continue
        seen_sequences.add(sequence)
        record_name = materialized_record_name(args.record_prefix, row)
        materialized["materialize_status"] = "appended"
        materialized["materialize_reason"] = "selected_nonduplicate"
        materialized["materialized_record"] = record_name
        output_records.append((record_name, sequence))
        appended_records.append((record_name, sequence))
        appended_rows.append(row)
        annotated_records.append(materialized)

    if args.stitch_appended_candidates:
        (
            stitched_records,
            stitched_overlaps,
            stitched_duplicate_rows,
        ) = stitch_appended_candidate_records(
            appended_rows,
            candidate_by_id,
            seen_sequences,
            record_prefix=args.record_prefix,
            min_overlap=args.stitch_appended_candidates_min_overlap,
        )
        output_records.extend(stitched_records)

    if args.stitch_appended_candidates_with_assembly_records:
        (
            assembly_stitched_records,
            assembly_stitched_overlaps,
            assembly_stitched_duplicate_rows,
        ) = stitch_appended_candidates_with_assembly_records(
            stitched_records or appended_records,
            assembly_stitch_target_records,
            seen_sequences,
            record_prefix=args.record_prefix,
            min_overlap=(
                args.stitch_appended_candidates_with_assembly_records_min_overlap
            ),
        )
        output_records.extend(assembly_stitched_records)

    if args.terminal_kmer_extend_left or args.terminal_kmer_extend_right:
        output_records, terminal_kmer_extend_summary = terminal_kmer_extend_records(
            output_records,
            [Path(path) for path in args.terminal_kmer_extend_left],
            [Path(path) for path in args.terminal_kmer_extend_right],
            k=args.terminal_kmer_extend_k,
            min_count=args.terminal_kmer_extend_min_count,
            max_add_per_side=args.terminal_kmer_extend_max_add_per_side,
            min_record_bases=args.terminal_kmer_extend_min_record_bases,
            min_total_add_bases=args.terminal_kmer_extend_min_total_add_bases,
            reject_new_contained_records=(
                args.terminal_kmer_extend_reject_new_contained_records
            ),
            reject_fallback_max_add_per_side=(
                args.terminal_kmer_extend_reject_fallback_max_add_per_side
            ),
            reject_high_overlap_fraction=(
                args.terminal_kmer_extend_reject_high_overlap_fraction
            ),
            reject_high_overlap_min_bases=(
                args.terminal_kmer_extend_reject_high_overlap_min_bases
            ),
            append_extended_records=args.terminal_kmer_extend_append,
            require_both_sides=args.terminal_kmer_extend_require_both_sides,
        )

    if args.terminal_kmer_restitch_records:
        seen_sequences.update(sequence for _, sequence in output_records)
        (
            terminal_kmer_restitched_records,
            terminal_kmer_restitched_overlaps,
            terminal_kmer_restitched_duplicate_rows,
        ) = stitch_terminal_kmer_replay_records(
            output_records,
            seen_sequences,
            record_prefix=args.record_prefix,
            min_overlap=args.terminal_kmer_restitch_min_overlap,
        )
        if args.terminal_kmer_restitch_extend_records:
            (
                terminal_kmer_restitched_records,
                terminal_kmer_restitch_extend_summary,
            ) = terminal_kmer_extend_records(
                terminal_kmer_restitched_records,
                [Path(path) for path in args.terminal_kmer_extend_left],
                [Path(path) for path in args.terminal_kmer_extend_right],
                k=args.terminal_kmer_extend_k,
                min_count=args.terminal_kmer_extend_min_count,
                max_add_per_side=(
                    args.terminal_kmer_restitch_extend_max_add_per_side
                ),
                min_record_bases=args.terminal_kmer_extend_min_record_bases,
                min_total_add_bases=0,
                reject_new_contained_records=(
                    args.terminal_kmer_extend_reject_new_contained_records
                ),
                reject_fallback_max_add_per_side=0,
                reject_high_overlap_fraction=0.0,
                reject_high_overlap_min_bases=0,
                append_extended_records=False,
                require_both_sides=False,
            )
        output_records.extend(terminal_kmer_restitched_records)

    if args.drop_terminal_kmer_contained_output_records:
        output_records, terminal_kmer_contained_output_pruned_records = (
            drop_records_contained_by_terminal_kmer_records(output_records)
        )
    if args.drop_path_overlap_alternative_output_records:
        output_records, path_overlap_alternative_output_pruned_records = (
            drop_path_overlap_alternative_records(output_records)
        )
    if args.drop_tail_alternative_output_records:
        output_records, tail_alternative_output_pruned_records = (
            drop_tail_alternative_records(output_records)
        )
    if args.drop_contained_output_records:
        output_records, contained_output_pruned_records = drop_contained_records(
            output_records,
            min_bases=args.drop_contained_output_records_min_bases,
        )
    if args.drop_near_duplicate_output_records_max_diffs > 0:
        output_records, near_duplicate_output_pruned_records = (
            drop_same_length_near_duplicate_records(
                output_records,
                max_diffs=args.drop_near_duplicate_output_records_max_diffs,
                min_bases=args.drop_near_duplicate_output_records_min_bases,
            )
        )
    if args.drop_contained_rich_replay_records_min_contained_fraction > 0.0:
        output_records, contained_rich_replay_pruned_records = (
            drop_contained_rich_replay_records(
                output_records,
                record_prefix=args.record_prefix,
                min_contained_fraction=(
                    args.drop_contained_rich_replay_records_min_contained_fraction
                ),
                min_bases=args.drop_contained_rich_replay_records_min_bases,
            )
        )

    write_fasta(Path(args.out), output_records)
    write_summary(
        Path(args.summary_out),
        selected,
        appended_rows,
        input_assembly_stitched_records,
        input_assembly_stitched_overlaps,
        read_terminal_stitch_candidate_records,
        read_terminal_input_stitched_records,
        read_terminal_input_stitched_overlaps,
        stitched_records,
        stitched_overlaps,
        assembly_stitched_records,
        assembly_stitched_overlaps,
        terminal_kmer_extend_summary,
        terminal_kmer_restitched_records,
        terminal_kmer_restitched_overlaps,
        args.terminal_kmer_restitch_min_overlap
        if args.terminal_kmer_restitch_records
        else None,
        terminal_kmer_restitch_extend_summary,
        selected_candidates,
        assembly_records,
        extra_assembly_records,
        assembly_stitch_target_records,
        output_records,
        annotated_records,
        duplicate_rows,
        input_assembly_stitched_duplicate_rows,
        read_terminal_input_stitched_duplicate_rows,
        stitched_duplicate_rows,
        assembly_stitched_duplicate_rows,
        terminal_kmer_restitched_duplicate_rows,
        terminal_kmer_contained_output_pruned_records,
        path_overlap_alternative_output_pruned_records,
        tail_alternative_output_pruned_records,
        contained_output_pruned_records,
        near_duplicate_output_pruned_records,
        args.drop_near_duplicate_output_records_max_diffs,
        args.drop_near_duplicate_output_records_min_bases,
        contained_rich_replay_pruned_records,
        args.drop_contained_rich_replay_records_min_contained_fraction,
        args.drop_contained_rich_replay_records_min_bases,
        missing_candidate_rows,
        empty_sequence_rows,
        materialize_gate_rows,
        selected_sequence_keys,
    )
    if args.selected_records_out:
        fields = list(records[0].keys()) if records else []
        for field in ["materialize_status", "materialize_reason", "materialized_record"]:
            if field not in fields:
                fields.append(field)
        write_tsv(Path(args.selected_records_out), annotated_records, fields)
    if args.selected_candidates_out:
        fields = list(candidates[0].keys()) if candidates else []
        write_tsv(Path(args.selected_candidates_out), selected_candidates, fields)
    return 0


def selected_record(
    row: dict[str, str],
    *,
    select_rescue: bool,
    select_all_union_candidates: bool,
    mate_kinds: set[str],
    alignment_modes: set[str],
    candidate_statuses: set[str],
    candidate_ids: set[str],
) -> bool:
    if candidate_ids and row.get("candidate_id", "") not in candidate_ids:
        return False
    if mate_kinds and row.get("mate_kind", "") not in mate_kinds:
        return False
    if alignment_modes and row.get("alignment_mode", "") not in alignment_modes:
        return False
    if candidate_statuses and row.get("candidate_status", "") not in candidate_statuses:
        return False
    if select_rescue and not branch_risk_rescue_row(row):
        return False
    if select_all_union_candidates and row.get("candidate_status", "") not in {
        "anchor_union_candidate",
        "union_candidate",
    }:
        return False
    return bool(candidate_ids or select_rescue or select_all_union_candidates)


def recommendation_filters(path: Path | None, *, require: bool) -> dict[str, list[str]]:
    if path is None:
        return {}
    rows = read_tsv(path)
    recommended = next(
        (row for row in rows if row.get("recommended", "").lower() == "true"),
        None,
    )
    if recommended is None:
        if require:
            raise SystemExit(f"no recommended=true row in {path}")
        return {}
    filters: dict[str, list[str]] = {}
    for field in ["mate_kind", "alignment_mode", "candidate_status"]:
        value = recommended.get(field, "")
        if value:
            filters[field] = [value]
    return filters


def stitch_appended_candidate_records(
    appended_rows: list[dict[str, str]],
    candidate_by_id: dict[str, dict[str, str]],
    seen_sequences: set[str],
    *,
    record_prefix: str,
    min_overlap: int,
) -> tuple[list[tuple[str, str]], list[int], int]:
    entries = []
    for row in appended_rows:
        candidate_id = row.get("candidate_id", "")
        sequence = candidate_by_id.get(candidate_id, {}).get("candidate_sequence", "")
        if sequence:
            entries.append((candidate_id, sequence.upper()))
    stitched_records: list[tuple[str, str]] = []
    stitched_overlaps: list[int] = []
    duplicate_rows = 0
    for left_idx, (left_id, left_sequence) in enumerate(entries):
        for right_id, right_sequence in entries[left_idx + 1 :]:
            overlap, merged, direction = best_exact_stitch(
                left_sequence,
                right_sequence,
                min_overlap,
            )
            if not overlap:
                continue
            if merged in seen_sequences:
                duplicate_rows += 1
                continue
            seen_sequences.add(merged)
            stitched_overlaps.append(overlap)
            stitched_records.append(
                (
                    stitched_record_name(
                        record_prefix,
                        left_id,
                        right_id,
                        overlap=overlap,
                        direction=direction,
                    ),
                    merged,
                )
            )
    return stitched_records, stitched_overlaps, duplicate_rows


def stitch_input_assembly_records(
    assembly_records: list[tuple[str, str]],
    seen_sequences: set[str],
    *,
    record_prefix: str,
    min_overlap: int,
) -> tuple[list[tuple[str, str]], list[int], int]:
    stitched_records: list[tuple[str, str]] = []
    stitched_overlaps: list[int] = []
    duplicate_rows = 0
    for left_idx, (left_name, left_sequence) in enumerate(assembly_records):
        for right_name, right_sequence in assembly_records[left_idx + 1 :]:
            overlap, merged, direction, right_orientation = best_exact_stitch_oriented(
                left_sequence,
                right_sequence,
                min_overlap,
            )
            if not overlap:
                continue
            if merged in seen_sequences:
                duplicate_rows += 1
                continue
            seen_sequences.add(merged)
            stitched_overlaps.append(overlap)
            stitched_records.append(
                (
                    input_assembly_stitched_record_name(
                        record_prefix,
                        left_name,
                        right_name,
                        overlap=overlap,
                        direction=direction,
                        right_orientation=right_orientation,
                    ),
                    merged,
                )
            )
    return stitched_records, stitched_overlaps, duplicate_rows


def read_terminal_stitch_candidate_records_from_tsv(
    path: Path,
    *,
    record_prefix: str,
    statuses: set[str],
    min_source_mean_cov: float,
    min_source_bridge_support_sum: float,
) -> list[tuple[str, str]]:
    rows = read_tsv(path)
    records: list[tuple[str, str]] = []
    seen_sequences: set[str] = set()
    for row in rows:
        if statuses and row.get("status", "") not in statuses:
            continue
        cov_pass = (
            min_source_mean_cov >= 0.0
            and number(row.get("source_mean_cov", "")) >= min_source_mean_cov
        )
        bridge_pass = (
            min_source_bridge_support_sum >= 0.0
            and number(row.get("source_bridge_support_sum", ""))
            >= min_source_bridge_support_sum
        )
        if not cov_pass and not bridge_pass:
            continue
        sequence = row.get("candidate_sequence", "").upper()
        if not sequence or sequence in seen_sequences:
            continue
        seen_sequences.add(sequence)
        records.append(
            (
                read_terminal_stitch_candidate_record_name(record_prefix, row),
                sequence,
            )
        )
    return records


def stitch_input_assembly_read_terminal_candidate_records(
    assembly_records: list[tuple[str, str]],
    read_terminal_records: list[tuple[str, str]],
    seen_sequences: set[str],
    *,
    record_prefix: str,
    min_overlap: int,
) -> tuple[list[tuple[str, str]], list[int], int]:
    stitched_records: list[tuple[str, str]] = []
    stitched_overlaps: list[int] = []
    duplicate_rows = 0
    entries = [
        ("assembly", name, sequence) for name, sequence in assembly_records
    ] + [
        ("read_terminal", name, sequence) for name, sequence in read_terminal_records
    ]
    for left_idx, (left_kind, left_name, left_sequence) in enumerate(entries):
        for right_kind, right_name, right_sequence in entries[left_idx + 1 :]:
            if left_kind == "assembly" and right_kind == "assembly":
                continue
            overlap, merged, direction, right_orientation = best_exact_stitch_oriented(
                left_sequence,
                right_sequence,
                min_overlap,
            )
            if not overlap:
                continue
            if merged in seen_sequences:
                duplicate_rows += 1
                continue
            seen_sequences.add(merged)
            stitched_overlaps.append(overlap)
            stitched_records.append(
                (
                    read_terminal_input_stitched_record_name(
                        record_prefix,
                        left_name,
                        right_name,
                        overlap=overlap,
                        direction=direction,
                        right_orientation=right_orientation,
                    ),
                    merged,
                )
            )
    return stitched_records, stitched_overlaps, duplicate_rows


def stitch_appended_candidates_with_assembly_records(
    candidate_records: list[tuple[str, str]],
    assembly_records: list[tuple[str, str]],
    seen_sequences: set[str],
    *,
    record_prefix: str,
    min_overlap: int,
) -> tuple[list[tuple[str, str]], list[int], int]:
    stitched_records: list[tuple[str, str]] = []
    stitched_overlaps: list[int] = []
    duplicate_rows = 0
    for candidate_name, candidate_sequence in candidate_records:
        for assembly_name, assembly_sequence in assembly_records:
            overlap, merged, direction, assembly_orientation = best_exact_stitch_oriented(
                candidate_sequence,
                assembly_sequence,
                min_overlap,
            )
            if not overlap:
                continue
            if merged in seen_sequences:
                duplicate_rows += 1
                continue
            seen_sequences.add(merged)
            stitched_overlaps.append(overlap)
            stitched_records.append(
                (
                    assembly_stitched_record_name(
                        record_prefix,
                        candidate_name,
                        assembly_name,
                        overlap=overlap,
                        direction=direction,
                        assembly_orientation=assembly_orientation,
                    ),
                    merged,
                )
            )
    return stitched_records, stitched_overlaps, duplicate_rows


def stitch_terminal_kmer_replay_records(
    records: list[tuple[str, str]],
    seen_sequences: set[str],
    *,
    record_prefix: str,
    min_overlap: int,
) -> tuple[list[tuple[str, str]], list[int], int]:
    stitched_records: list[tuple[str, str]] = []
    stitched_overlaps: list[int] = []
    duplicate_rows = 0
    for left_idx, (left_name, left_sequence) in enumerate(records):
        for right_name, right_sequence in records[left_idx + 1 :]:
            overlap, merged, direction, right_orientation = best_exact_stitch_oriented(
                left_sequence,
                right_sequence,
                min_overlap,
            )
            if not overlap:
                continue
            if merged in seen_sequences:
                duplicate_rows += 1
                continue
            seen_sequences.add(merged)
            stitched_overlaps.append(overlap)
            stitched_records.append(
                (
                    terminal_kmer_restitched_record_name(
                        record_prefix,
                        left_name,
                        right_name,
                        overlap=overlap,
                        direction=direction,
                        right_orientation=right_orientation,
                    ),
                    merged,
                )
            )
    return stitched_records, stitched_overlaps, duplicate_rows


def terminal_kmer_extend_records(
    records: list[tuple[str, str]],
    left_fastqs: list[Path],
    right_fastqs: list[Path],
    *,
    k: int,
    min_count: int,
    max_add_per_side: int,
    min_record_bases: int = 0,
    min_total_add_bases: int = 0,
    reject_new_contained_records: bool = False,
    reject_fallback_max_add_per_side: int = 0,
    reject_high_overlap_fraction: float = 0.0,
    reject_high_overlap_min_bases: int = 0,
    append_extended_records: bool = False,
    require_both_sides: bool = False,
) -> tuple[list[tuple[str, str]], TerminalKmerExtensionSummary]:
    counts: Counter[str] = Counter()
    read_records = 0
    for path in left_fastqs + right_fastqs:
        for read in read_fastq_sequences(path):
            read_records += 1
            add_read_kmers(counts, read, k)
            add_read_kmers(counts, revcomp(read), k)
    summary = TerminalKmerExtensionSummary(
        read_records=read_records,
        k=k,
        min_count=min_count,
        max_add_per_side=max_add_per_side,
        reject_fallback_max_add_per_side=reject_fallback_max_add_per_side,
        reject_high_overlap_fraction=reject_high_overlap_fraction,
        reject_high_overlap_min_bases=reject_high_overlap_min_bases,
        min_record_bases=min_record_bases,
        min_total_add_bases=min_total_add_bases,
    )
    extended: list[tuple[str, str]] = []
    for idx, (name, sequence) in enumerate(records):
        if len(sequence) < min_record_bases:
            summary.skipped_short_records += 1
            summary.skipped_short_bases += len(sequence)
            extended.append((name, sequence))
            continue
        new_sequence, prefix, suffix = terminal_kmer_extend_sequence(
            sequence,
            counts,
            k=k,
            min_count=min_count,
            max_add_per_side=max_add_per_side,
        )
        if new_sequence == sequence:
            extended.append((name, sequence))
            continue
        if require_both_sides and (not prefix or not suffix):
            extended.append((name, sequence))
            continue
        total_add = len(prefix) + len(suffix)
        if total_add < min_total_add_bases:
            summary.total_add_filtered_records += 1
            summary.total_add_filtered_bases += total_add
            extended.append((name, sequence))
            continue
        if reject_new_contained_records and newly_contains_other_record(
            sequence,
            new_sequence,
            idx,
            records,
        ):
            if reject_fallback_max_add_per_side:
                (
                    fallback_sequence,
                    fallback_prefix,
                    fallback_suffix,
                ) = terminal_kmer_extend_sequence(
                    sequence,
                    counts,
                    k=k,
                    min_count=min_count,
                    max_add_per_side=reject_fallback_max_add_per_side,
                )
                fallback_total_add = len(fallback_prefix) + len(fallback_suffix)
                if (
                    fallback_sequence != sequence
                    and (not require_both_sides or (fallback_prefix and fallback_suffix))
                    and fallback_total_add >= min_total_add_bases
                    and not newly_contains_other_record(
                        sequence,
                        fallback_sequence,
                        idx,
                        records,
                    )
                ):
                    summary.reject_fallback_records += 1
                    summary.reject_fallback_bases += fallback_total_add
                    new_sequence = fallback_sequence
                    prefix = fallback_prefix
                    suffix = fallback_suffix
                    total_add = fallback_total_add
                else:
                    summary.rejected_new_contained_records += 1
                    summary.rejected_new_contained_bases += len(prefix) + len(suffix)
                    extended.append((name, sequence))
                    continue
            else:
                summary.rejected_new_contained_records += 1
                summary.rejected_new_contained_bases += len(prefix) + len(suffix)
                extended.append((name, sequence))
                continue
        if reject_high_overlap_fraction and has_high_overlap_with_other_record(
            new_sequence,
            idx,
            records,
            min_fraction=reject_high_overlap_fraction,
            min_bases=reject_high_overlap_min_bases,
        ):
            if reject_fallback_max_add_per_side:
                (
                    fallback_sequence,
                    fallback_prefix,
                    fallback_suffix,
                ) = terminal_kmer_extend_sequence(
                    sequence,
                    counts,
                    k=k,
                    min_count=min_count,
                    max_add_per_side=reject_fallback_max_add_per_side,
                )
                fallback_total_add = len(fallback_prefix) + len(fallback_suffix)
                if (
                    fallback_sequence != sequence
                    and (not require_both_sides or (fallback_prefix and fallback_suffix))
                    and fallback_total_add >= min_total_add_bases
                    and (
                        not reject_new_contained_records
                        or not newly_contains_other_record(
                            sequence,
                            fallback_sequence,
                            idx,
                            records,
                        )
                    )
                    and not has_high_overlap_with_other_record(
                        fallback_sequence,
                        idx,
                        records,
                        min_fraction=reject_high_overlap_fraction,
                        min_bases=reject_high_overlap_min_bases,
                    )
                ):
                    summary.high_overlap_fallback_records += 1
                    summary.high_overlap_fallback_bases += fallback_total_add
                    new_sequence = fallback_sequence
                    prefix = fallback_prefix
                    suffix = fallback_suffix
                    total_add = fallback_total_add
                else:
                    summary.rejected_high_overlap_records += 1
                    summary.rejected_high_overlap_bases += total_add
                    extended.append((name, sequence))
                    continue
            else:
                summary.rejected_high_overlap_records += 1
                summary.rejected_high_overlap_bases += total_add
                extended.append((name, sequence))
                continue
        summary.records += 1
        summary.prefix_bases += len(prefix)
        summary.suffix_bases += len(suffix)
        extended_name = terminal_kmer_extended_record_name(
            name,
            k=k,
            min_count=min_count,
            prefix_bases=len(prefix),
            suffix_bases=len(suffix),
        )
        if append_extended_records:
            extended.append((name, sequence))
        extended.append((extended_name, new_sequence))
    return extended, summary


def newly_contains_other_record(
    original: str,
    extended: str,
    idx: int,
    records: list[tuple[str, str]],
) -> bool:
    for other_idx, (_, other_sequence) in enumerate(records):
        if other_idx == idx or len(other_sequence) > len(extended):
            continue
        other_reverse = revcomp(other_sequence)
        extended_contains = other_sequence in extended or other_reverse in extended
        if not extended_contains:
            continue
        original_contains = other_sequence in original or other_reverse in original
        if not original_contains:
            return True
    return False


def has_high_overlap_with_other_record(
    sequence: str,
    idx: int,
    records: list[tuple[str, str]],
    *,
    min_fraction: float,
    min_bases: int,
) -> bool:
    if not sequence or min_fraction <= 0.0:
        return False
    required_bases = max(min_bases, int(len(sequence) * min_fraction + 0.999999))
    if required_bases <= 0:
        return False
    for other_idx, (_, other_sequence) in enumerate(records):
        if other_idx == idx or len(other_sequence) < required_bases:
            continue
        if has_contiguous_overlap_at_least(sequence, other_sequence, required_bases):
            return True
    return False


def has_contiguous_overlap_at_least(left: str, right: str, min_bases: int) -> bool:
    if min_bases <= 0:
        return True
    if len(left) < min_bases or len(right) < min_bases:
        return False
    if len(left) <= len(right):
        windows = (
            left[idx : idx + min_bases]
            for idx in range(len(left) - min_bases + 1)
        )
        right_reverse = revcomp(right)
        return any(window in right or window in right_reverse for window in windows)
    left_windows = {
        left[idx : idx + min_bases]
        for idx in range(len(left) - min_bases + 1)
    }
    right_reverse = revcomp(right)
    return any(
        right[idx : idx + min_bases] in left_windows
        or right_reverse[idx : idx + min_bases] in left_windows
        for idx in range(len(right) - min_bases + 1)
    )


def terminal_kmer_extend_sequence(
    sequence: str,
    counts: Counter[str],
    *,
    k: int,
    min_count: int,
    max_add_per_side: int,
) -> tuple[str, str, str]:
    if len(sequence) < k - 1:
        return sequence, "", ""
    extended = sequence
    prefix = ""
    suffix = ""
    for _ in range(max_add_per_side):
        context = extended[: k - 1]
        options = [
            base
            for base in "ACGT"
            if counts.get(base + context, 0) >= min_count
        ]
        if len(options) != 1:
            break
        prefix = options[0] + prefix
        extended = options[0] + extended
    for _ in range(max_add_per_side):
        context = extended[-(k - 1) :]
        options = [
            base
            for base in "ACGT"
            if counts.get(context + base, 0) >= min_count
        ]
        if len(options) != 1:
            break
        suffix += options[0]
        extended += options[0]
    return extended, prefix, suffix


def drop_contained_records(
    records: list[tuple[str, str]], *, min_bases: int = 0
) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    kept: list[tuple[str, str]] = []
    dropped: list[tuple[str, str]] = []
    for idx, (name, sequence) in enumerate(records):
        if len(sequence) >= min_bases and contained_by_other_record(
            sequence, idx, records
        ):
            dropped.append((name, sequence))
        else:
            kept.append((name, sequence))
    return kept, dropped


def drop_records_contained_by_terminal_kmer_records(
    records: list[tuple[str, str]],
) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    terminal_records = [
        (name.split()[0].split("|terminal_kmer_extend|", 1)[0], sequence)
        for name, sequence in records
        if "|terminal_kmer_extend|" in name
    ]
    if not terminal_records:
        return records, []

    kept: list[tuple[str, str]] = []
    dropped: list[tuple[str, str]] = []
    for name, sequence in records:
        record_id = name.split()[0]
        if "|terminal_kmer_extend|" in record_id:
            kept.append((name, sequence))
            continue
        if any(
            source_name == record_id
            and
            len(container) > len(sequence) and sequence in container
            for source_name, container in terminal_records
        ):
            dropped.append((name, sequence))
        else:
            kept.append((name, sequence))
    return kept, dropped


@dataclass(frozen=True)
class PathOverlapRecordInfo:
    record_id: str
    units: frozenset[str]
    length: int
    bridge_support_sum: float
    mean_cov: float
    is_source_sink_tail: bool
    is_read_terminal_tail: bool


def drop_path_overlap_alternative_records(
    records: list[tuple[str, str]],
) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    infos = [
        parse_path_overlap_record_info(name, sequence)
        for name, sequence in records
    ]
    unit_index = build_unit_index(infos) if len(infos) >= 256 else None
    drop_ids: set[str] = set()
    for idx, info in enumerate(infos):
        if len(info.units) < 4:
            continue
        for other_idx in path_overlap_candidate_indices(idx, infos, unit_index):
            other = infos[other_idx]
            if len(other.units) < 4:
                continue
            shared = len(info.units & other.units)
            if (
                shared / len(info.units) < 0.9
                or shared / len(other.units) < 0.9
            ):
                continue
            stronger_alternative = (
                not info.is_source_sink_tail
                and not other.is_source_sink_tail
                and other.bridge_support_sum >= 1.07 * info.bridge_support_sum
                and other.mean_cov >= 1.02 * info.mean_cov
            )
            reverse_stronger = (
                not other.is_source_sink_tail
                and not info.is_source_sink_tail
                and info.bridge_support_sum >= 1.07 * other.bridge_support_sum
                and info.mean_cov >= 1.02 * other.mean_cov
            )
            longer_supported_alternative = (
                not info.is_source_sink_tail
                and not other.is_source_sink_tail
                and other.length >= info.length + 20
                and (
                    (
                        other.bridge_support_sum >= info.bridge_support_sum
                        and other.mean_cov >= info.mean_cov
                    )
                    or (
                        other.length < info.length + 60
                        and other.bridge_support_sum >= 0.9 * info.bridge_support_sum
                        and other.mean_cov >= 0.95 * info.mean_cov
                    )
                )
                and not reverse_stronger
            )
            if stronger_alternative or longer_supported_alternative:
                drop_ids.add(info.record_id)
                break
    if not drop_ids:
        return records, []
    kept: list[tuple[str, str]] = []
    dropped: list[tuple[str, str]] = []
    for name, sequence in records:
        if name.split()[0] in drop_ids:
            dropped.append((name, sequence))
        else:
            kept.append((name, sequence))
    return kept, dropped


def path_overlap_candidate_indices(
    idx: int,
    infos: list[PathOverlapRecordInfo],
    unit_index: dict[str, list[int]] | None,
) -> list[int]:
    if unit_index is None:
        return [other_idx for other_idx in range(len(infos)) if other_idx != idx]
    candidates: set[int] = set()
    for unit in infos[idx].units:
        candidates.update(unit_index[unit])
    candidates.discard(idx)
    return sorted(candidates)


def build_unit_index(infos: list[PathOverlapRecordInfo]) -> dict[str, list[int]]:
    unit_index: dict[str, list[int]] = {}
    for idx, info in enumerate(infos):
        for unit in info.units:
            unit_index.setdefault(unit, []).append(idx)
    return unit_index


def parse_path_overlap_record_info(
    name: str, sequence: str
) -> PathOverlapRecordInfo:
    attrs = dict(re.findall(r"(\w+)=([^\s]+)", name))
    return PathOverlapRecordInfo(
        record_id=name.split()[0],
        units=frozenset(re.findall(r"MinTx_u\d+", name)),
        length=int(attrs.get("len", len(sequence))),
        bridge_support_sum=float(attrs.get("bridge_support_sum", "0")),
        mean_cov=float(attrs.get("mean_cov", "0")),
        is_source_sink_tail="source_sink_selected_tail" in name,
        is_read_terminal_tail=(
            "read_terminal_prefix" in name or "read_terminal_suffix" in name
        ),
    )


def drop_tail_alternative_records(
    records: list[tuple[str, str]],
) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    infos = [
        parse_path_overlap_record_info(name, sequence)
        for name, sequence in records
    ]
    unit_index = build_unit_index(infos) if len(infos) >= 256 else None
    drop_ids: set[str] = set()
    for idx, info in enumerate(infos):
        if not info.units:
            continue
        for other_idx in path_overlap_candidate_indices(idx, infos, unit_index):
            other = infos[other_idx]
            if not other.units:
                continue
            shared = len(info.units & other.units)
            self_fraction = shared / len(info.units)
            other_fraction = shared / len(other.units)
            source_sink_shorter_stronger = (
                info.is_source_sink_tail
                and other.is_source_sink_tail
                and self_fraction >= 0.9
                and other_fraction >= 0.9
                and other.length >= info.length + 50
                and info.bridge_support_sum >= 1.15 * other.bridge_support_sum
                and info.mean_cov >= 1.02 * other.mean_cov
            )
            low_unitig_read_terminal_shorter = (
                not info.is_source_sink_tail
                and info.is_read_terminal_tail
                and other.is_read_terminal_tail
                and len(info.units) <= 4
                and self_fraction >= 0.75
                and other_fraction >= 0.75
                and other.length >= info.length + 80
                and other.bridge_support_sum >= 0.9 * info.bridge_support_sum
                and other.mean_cov >= 0.95 * info.mean_cov
            )
            if source_sink_shorter_stronger or low_unitig_read_terminal_shorter:
                drop_ids.add(info.record_id)
                break
    if not drop_ids:
        return records, []
    kept: list[tuple[str, str]] = []
    dropped: list[tuple[str, str]] = []
    for name, sequence in records:
        if name.split()[0] in drop_ids:
            dropped.append((name, sequence))
        else:
            kept.append((name, sequence))
    return kept, dropped


def drop_same_length_near_duplicate_records(
    records: list[tuple[str, str]], *, max_diffs: int, min_bases: int = 0
) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    kept: list[tuple[str, str]] = []
    dropped: list[tuple[str, str]] = []
    for name, sequence in records:
        if len(sequence) >= min_bases and near_duplicate_of_retained(
            sequence, kept, max_diffs=max_diffs
        ):
            dropped.append((name, sequence))
        else:
            kept.append((name, sequence))
    return kept, dropped


def near_duplicate_of_retained(
    sequence: str, retained: list[tuple[str, str]], *, max_diffs: int
) -> bool:
    for _, other_sequence in retained:
        if len(sequence) != len(other_sequence):
            continue
        if hamming_distance_at_most(sequence, other_sequence, max_diffs):
            return True
    return False


def hamming_distance_at_most(left: str, right: str, max_diffs: int) -> bool:
    diffs = 0
    for left_base, right_base in zip(left, right):
        if left_base == right_base:
            continue
        diffs += 1
        if diffs > max_diffs:
            return False
    return True


def drop_contained_rich_replay_records(
    records: list[tuple[str, str]],
    *,
    record_prefix: str,
    min_contained_fraction: float,
    min_bases: int = 0,
) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    kept: list[tuple[str, str]] = []
    dropped: list[tuple[str, str]] = []
    for name, sequence in records:
        if (
            is_replay_derived_name(name, record_prefix)
            and len(sequence) >= min_bases
            and max_contained_retained_fraction(sequence, kept) >= min_contained_fraction
        ):
            dropped.append((name, sequence))
        else:
            kept.append((name, sequence))
    return kept, dropped


def is_replay_derived_name(name: str, record_prefix: str) -> bool:
    return name.startswith(f"{record_prefix}_") or name.startswith(f"{record_prefix}|")


def max_contained_retained_fraction(
    sequence: str, retained: list[tuple[str, str]]
) -> float:
    best = 0
    for _, other_sequence in retained:
        if len(other_sequence) >= len(sequence):
            continue
        if other_sequence in sequence:
            best = max(best, len(other_sequence))
    if not sequence:
        return 0.0
    return best / len(sequence)


def contained_by_other_record(
    sequence: str, idx: int, records: list[tuple[str, str]]
) -> bool:
    reverse = revcomp(sequence)
    for other_idx, (_, other_sequence) in enumerate(records):
        if idx == other_idx or len(other_sequence) < len(sequence):
            continue
        if len(other_sequence) == len(sequence):
            if other_idx < idx and (
                other_sequence == sequence or other_sequence == reverse
            ):
                return True
            continue
        if sequence in other_sequence or reverse in other_sequence:
            return True
    return False


def add_read_kmers(counts: Counter[str], sequence: str, k: int) -> None:
    if len(sequence) < k or any(base not in "ACGT" for base in sequence):
        return
    for start in range(0, len(sequence) - k + 1):
        counts[sequence[start : start + k]] += 1


def best_exact_stitch(
    left: str, right: str, min_overlap: int, *, require_extension: bool = False
) -> tuple[int, str, str]:
    max_overlap = min(len(left), len(right))
    for overlap in range(max_overlap, min_overlap - 1, -1):
        if left[-overlap:] == right[:overlap]:
            merged = left + right[overlap:]
            if not require_extension or (merged != left and merged != right):
                return overlap, merged, "left_then_right"
        if right[-overlap:] == left[:overlap]:
            merged = right + left[overlap:]
            if not require_extension or (merged != left and merged != right):
                return overlap, merged, "right_then_left"
    return 0, "", ""


def best_exact_stitch_oriented(
    candidate: str,
    assembly: str,
    min_overlap: int,
) -> tuple[int, str, str, str]:
    best_overlap = 0
    best_sequence = ""
    best_direction = ""
    best_orientation = ""
    for assembly_sequence, orientation in [
        (assembly, "+"),
        (revcomp(assembly), "-"),
    ]:
        overlap, merged, direction = best_exact_stitch(
            candidate,
            assembly_sequence,
            min_overlap,
            require_extension=True,
        )
        if overlap > best_overlap:
            best_overlap = overlap
            best_sequence = merged
            best_direction = direction
            best_orientation = orientation
    return best_overlap, best_sequence, best_direction, best_orientation


def revcomp(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def stitched_record_name(
    prefix: str,
    left_id: str,
    right_id: str,
    *,
    overlap: int,
    direction: str,
) -> str:
    return "|".join(
        [
            f"{prefix}_stitch",
            left_id,
            right_id,
            f"overlap={overlap}",
            f"direction={direction}",
        ]
    )


def input_assembly_stitched_record_name(
    prefix: str,
    left_name: str,
    right_name: str,
    *,
    overlap: int,
    direction: str,
    right_orientation: str,
) -> str:
    return "|".join(
        [
            f"{prefix}_input_assembly_stitch",
            safe_name(left_name),
            safe_name(right_name),
            f"overlap={overlap}",
            f"direction={direction}",
            f"right_orientation={right_orientation}",
        ]
    )


def read_terminal_stitch_candidate_record_name(
    prefix: str, row: dict[str, str]
) -> str:
    return "|".join(
        part
        for part in [
            f"{prefix}_readterm",
            safe_name(row.get("candidate_id", "")),
            f"record_idx={row.get('record_idx', '')}",
            f"side={row.get('side', '')}",
        ]
        if part
    )


def read_terminal_input_stitched_record_name(
    prefix: str,
    left_name: str,
    right_name: str,
    *,
    overlap: int,
    direction: str,
    right_orientation: str,
) -> str:
    return "|".join(
        [
            f"{prefix}_read_terminal_input_stitch",
            safe_name(left_name),
            safe_name(right_name),
            f"overlap={overlap}",
            f"direction={direction}",
            f"right_orientation={right_orientation}",
        ]
    )


def assembly_stitched_record_name(
    prefix: str,
    candidate_name: str,
    assembly_name: str,
    *,
    overlap: int,
    direction: str,
    assembly_orientation: str,
) -> str:
    return "|".join(
        [
            f"{prefix}_assembly_stitch",
            safe_name(candidate_name),
            safe_name(assembly_name),
            f"overlap={overlap}",
            f"direction={direction}",
            f"assembly_orientation={assembly_orientation}",
        ]
    )


def safe_name(name: str) -> str:
    return name.split()[0].replace("|", "_")


def terminal_kmer_extended_record_name(
    name: str,
    *,
    k: int,
    min_count: int,
    prefix_bases: int,
    suffix_bases: int,
) -> str:
    return "|".join(
        [
            safe_name(name),
            "terminal_kmer_extend",
            f"k={k}",
            f"min_count={min_count}",
            f"prefix={prefix_bases}",
            f"suffix={suffix_bases}",
        ]
    )


def terminal_kmer_restitched_record_name(
    prefix: str,
    left_name: str,
    right_name: str,
    *,
    overlap: int,
    direction: str,
    right_orientation: str,
) -> str:
    return "|".join(
        [
            f"{prefix}_terminal_kmer_restitch",
            safe_name(left_name),
            safe_name(right_name),
            f"overlap={overlap}",
            f"direction={direction}",
            f"right_orientation={right_orientation}",
        ]
    )


def write_summary(
    path: Path,
    selected_rows: list[dict[str, str]],
    appended_rows: list[dict[str, str]],
    input_assembly_stitched_records: list[tuple[str, str]],
    input_assembly_stitched_overlaps: list[int],
    read_terminal_stitch_candidate_records: list[tuple[str, str]],
    read_terminal_input_stitched_records: list[tuple[str, str]],
    read_terminal_input_stitched_overlaps: list[int],
    stitched_records: list[tuple[str, str]],
    stitched_overlaps: list[int],
    assembly_stitched_records: list[tuple[str, str]],
    assembly_stitched_overlaps: list[int],
    terminal_kmer_extend_summary: TerminalKmerExtensionSummary,
    terminal_kmer_restitched_records: list[tuple[str, str]],
    terminal_kmer_restitched_overlaps: list[int],
    terminal_kmer_restitch_min_overlap: int | None,
    terminal_kmer_restitch_extend_summary: TerminalKmerExtensionSummary,
    selected_candidates: list[dict[str, str]],
    assembly_records: list[tuple[str, str]],
    extra_assembly_records: list[tuple[str, str]],
    assembly_stitch_target_records: list[tuple[str, str]],
    output_records: list[tuple[str, str]],
    annotated_records: list[dict[str, str]],
    duplicate_rows: int,
    input_assembly_stitched_duplicate_rows: int,
    read_terminal_input_stitched_duplicate_rows: int,
    stitched_duplicate_rows: int,
    assembly_stitched_duplicate_rows: int,
    terminal_kmer_restitched_duplicate_rows: int,
    terminal_kmer_contained_output_pruned_records: list[tuple[str, str]],
    path_overlap_alternative_output_pruned_records: list[tuple[str, str]],
    tail_alternative_output_pruned_records: list[tuple[str, str]],
    contained_output_pruned_records: list[tuple[str, str]],
    near_duplicate_output_pruned_records: list[tuple[str, str]],
    near_duplicate_output_max_diffs: int,
    near_duplicate_output_min_bases: int,
    contained_rich_replay_pruned_records: list[tuple[str, str]],
    contained_rich_replay_min_contained_fraction: float,
    contained_rich_replay_min_bases: int,
    missing_candidate_rows: int,
    empty_sequence_rows: int,
    materialize_gate_rows: int,
    selected_sequence_keys: set[str],
) -> None:
    row = {
        "selected_record_rows": str(len(selected_rows)),
        "selected_candidate_rows": str(len(selected_candidates)),
        "selected_unique_candidate_sequences": str(len(selected_sequence_keys)),
        "materialize_status_counts": count_text(
            row.get("materialize_status", "") for row in annotated_records
        ),
        "materialize_reason_counts": count_text(
            row.get("materialize_reason", "") for row in annotated_records
        ),
        "input_assembly_records": str(len(assembly_records)),
        "input_assembly_bases": str(sum(len(sequence) for _, sequence in assembly_records)),
        "input_assembly_stitched_records": str(len(input_assembly_stitched_records)),
        "input_assembly_stitched_bases": str(
            sum(len(sequence) for _, sequence in input_assembly_stitched_records)
        ),
        "input_assembly_stitched_overlap_min": (
            str(min(input_assembly_stitched_overlaps))
            if input_assembly_stitched_overlaps
            else ""
        ),
        "input_assembly_stitched_overlap_max": (
            str(max(input_assembly_stitched_overlaps))
            if input_assembly_stitched_overlaps
            else ""
        ),
        "read_terminal_stitch_candidate_records": str(
            len(read_terminal_stitch_candidate_records)
        ),
        "read_terminal_stitch_candidate_bases": str(
            sum(len(sequence) for _, sequence in read_terminal_stitch_candidate_records)
        ),
        "read_terminal_input_stitched_records": str(
            len(read_terminal_input_stitched_records)
        ),
        "read_terminal_input_stitched_bases": str(
            sum(len(sequence) for _, sequence in read_terminal_input_stitched_records)
        ),
        "read_terminal_input_stitched_overlap_min": (
            str(min(read_terminal_input_stitched_overlaps))
            if read_terminal_input_stitched_overlaps
            else ""
        ),
        "read_terminal_input_stitched_overlap_max": (
            str(max(read_terminal_input_stitched_overlaps))
            if read_terminal_input_stitched_overlaps
            else ""
        ),
        "assembly_stitch_target_records": str(len(assembly_stitch_target_records)),
        "assembly_stitch_target_bases": str(
            sum(len(sequence) for _, sequence in assembly_stitch_target_records)
        ),
        "assembly_stitch_extra_target_records": str(len(extra_assembly_records)),
        "assembly_stitch_extra_target_bases": str(
            sum(len(sequence) for _, sequence in extra_assembly_records)
        ),
        "appended_records": str(len(appended_rows)),
        "appended_bases": str(sum_number(appended_rows, "candidate_bases")),
        "stitched_candidate_records": str(len(stitched_records)),
        "stitched_candidate_bases": str(
            sum(len(sequence) for _, sequence in stitched_records)
        ),
        "stitched_candidate_overlap_min": (
            str(min(stitched_overlaps)) if stitched_overlaps else ""
        ),
        "stitched_candidate_overlap_max": (
            str(max(stitched_overlaps)) if stitched_overlaps else ""
        ),
        "assembly_stitched_records": str(len(assembly_stitched_records)),
        "assembly_stitched_bases": str(
            sum(len(sequence) for _, sequence in assembly_stitched_records)
        ),
        "assembly_stitched_overlap_min": (
            str(min(assembly_stitched_overlaps)) if assembly_stitched_overlaps else ""
        ),
        "assembly_stitched_overlap_max": (
            str(max(assembly_stitched_overlaps)) if assembly_stitched_overlaps else ""
        ),
        "terminal_kmer_extend_records": str(terminal_kmer_extend_summary.records),
        "terminal_kmer_extend_prefix_bases": str(
            terminal_kmer_extend_summary.prefix_bases
        ),
        "terminal_kmer_extend_suffix_bases": str(
            terminal_kmer_extend_summary.suffix_bases
        ),
        "terminal_kmer_extend_total_bases": str(
            terminal_kmer_extend_summary.total_bases
        ),
        "terminal_kmer_extend_rejected_new_contained_records": str(
            terminal_kmer_extend_summary.rejected_new_contained_records
        ),
        "terminal_kmer_extend_rejected_new_contained_bases": str(
            terminal_kmer_extend_summary.rejected_new_contained_bases
        ),
        "terminal_kmer_extend_reject_fallback_records": str(
            terminal_kmer_extend_summary.reject_fallback_records
        ),
        "terminal_kmer_extend_reject_fallback_bases": str(
            terminal_kmer_extend_summary.reject_fallback_bases
        ),
        "terminal_kmer_extend_rejected_high_overlap_records": str(
            terminal_kmer_extend_summary.rejected_high_overlap_records
        ),
        "terminal_kmer_extend_rejected_high_overlap_bases": str(
            terminal_kmer_extend_summary.rejected_high_overlap_bases
        ),
        "terminal_kmer_extend_high_overlap_fallback_records": str(
            terminal_kmer_extend_summary.high_overlap_fallback_records
        ),
        "terminal_kmer_extend_high_overlap_fallback_bases": str(
            terminal_kmer_extend_summary.high_overlap_fallback_bases
        ),
        "terminal_kmer_extend_total_add_filtered_records": str(
            terminal_kmer_extend_summary.total_add_filtered_records
        ),
        "terminal_kmer_extend_total_add_filtered_bases": str(
            terminal_kmer_extend_summary.total_add_filtered_bases
        ),
        "terminal_kmer_extend_skipped_short_records": str(
            terminal_kmer_extend_summary.skipped_short_records
        ),
        "terminal_kmer_extend_skipped_short_bases": str(
            terminal_kmer_extend_summary.skipped_short_bases
        ),
        "terminal_kmer_extend_k": (
            str(terminal_kmer_extend_summary.k)
            if terminal_kmer_extend_summary.k
            else ""
        ),
        "terminal_kmer_extend_min_count": (
            str(terminal_kmer_extend_summary.min_count)
            if terminal_kmer_extend_summary.min_count
            else ""
        ),
        "terminal_kmer_extend_max_add_per_side": (
            str(terminal_kmer_extend_summary.max_add_per_side)
            if terminal_kmer_extend_summary.max_add_per_side
            else ""
        ),
        "terminal_kmer_extend_reject_fallback_max_add_per_side": (
            str(terminal_kmer_extend_summary.reject_fallback_max_add_per_side)
            if terminal_kmer_extend_summary.reject_fallback_max_add_per_side
            else ""
        ),
        "terminal_kmer_extend_reject_high_overlap_fraction": (
            str(terminal_kmer_extend_summary.reject_high_overlap_fraction)
            if terminal_kmer_extend_summary.reject_high_overlap_fraction
            else ""
        ),
        "terminal_kmer_extend_reject_high_overlap_min_bases": (
            str(terminal_kmer_extend_summary.reject_high_overlap_min_bases)
            if terminal_kmer_extend_summary.reject_high_overlap_min_bases
            else ""
        ),
        "terminal_kmer_extend_min_record_bases": str(
            terminal_kmer_extend_summary.min_record_bases
        ),
        "terminal_kmer_extend_min_total_add_bases": str(
            terminal_kmer_extend_summary.min_total_add_bases
        ),
        "terminal_kmer_extend_read_records": (
            str(terminal_kmer_extend_summary.read_records)
            if terminal_kmer_extend_summary.read_records
            else ""
        ),
        "terminal_kmer_restitch_records": str(len(terminal_kmer_restitched_records)),
        "terminal_kmer_restitch_bases": str(
            sum(len(sequence) for _, sequence in terminal_kmer_restitched_records)
        ),
        "terminal_kmer_restitch_overlap_min": (
            str(min(terminal_kmer_restitched_overlaps))
            if terminal_kmer_restitched_overlaps
            else ""
        ),
        "terminal_kmer_restitch_overlap_max": (
            str(max(terminal_kmer_restitched_overlaps))
            if terminal_kmer_restitched_overlaps
            else ""
        ),
        "terminal_kmer_restitch_min_overlap": (
            str(terminal_kmer_restitch_min_overlap)
            if terminal_kmer_restitch_min_overlap is not None
            else ""
        ),
        "terminal_kmer_restitch_extend_records": str(
            terminal_kmer_restitch_extend_summary.records
        ),
        "terminal_kmer_restitch_extend_prefix_bases": str(
            terminal_kmer_restitch_extend_summary.prefix_bases
        ),
        "terminal_kmer_restitch_extend_suffix_bases": str(
            terminal_kmer_restitch_extend_summary.suffix_bases
        ),
        "terminal_kmer_restitch_extend_total_bases": str(
            terminal_kmer_restitch_extend_summary.total_bases
        ),
        "terminal_kmer_restitch_extend_rejected_new_contained_records": str(
            terminal_kmer_restitch_extend_summary.rejected_new_contained_records
        ),
        "terminal_kmer_restitch_extend_rejected_new_contained_bases": str(
            terminal_kmer_restitch_extend_summary.rejected_new_contained_bases
        ),
        "terminal_kmer_restitch_extend_skipped_short_records": str(
            terminal_kmer_restitch_extend_summary.skipped_short_records
        ),
        "terminal_kmer_restitch_extend_skipped_short_bases": str(
            terminal_kmer_restitch_extend_summary.skipped_short_bases
        ),
        "terminal_kmer_restitch_extend_k": (
            str(terminal_kmer_restitch_extend_summary.k)
            if terminal_kmer_restitch_extend_summary.k
            else ""
        ),
        "terminal_kmer_restitch_extend_min_count": (
            str(terminal_kmer_restitch_extend_summary.min_count)
            if terminal_kmer_restitch_extend_summary.min_count
            else ""
        ),
        "terminal_kmer_restitch_extend_max_add_per_side": (
            str(terminal_kmer_restitch_extend_summary.max_add_per_side)
            if terminal_kmer_restitch_extend_summary.max_add_per_side
            else ""
        ),
        "terminal_kmer_restitch_extend_min_record_bases": str(
            terminal_kmer_restitch_extend_summary.min_record_bases
        ),
        "terminal_kmer_restitch_extend_read_records": (
            str(terminal_kmer_restitch_extend_summary.read_records)
            if terminal_kmer_restitch_extend_summary.read_records
            else ""
        ),
        "terminal_kmer_contained_output_pruned_records": str(
            len(terminal_kmer_contained_output_pruned_records)
        ),
        "terminal_kmer_contained_output_pruned_bases": str(
            sum(
                len(sequence)
                for _, sequence in terminal_kmer_contained_output_pruned_records
            )
        ),
        "path_overlap_alternative_output_pruned_records": str(
            len(path_overlap_alternative_output_pruned_records)
        ),
        "path_overlap_alternative_output_pruned_bases": str(
            sum(
                len(sequence)
                for _, sequence in path_overlap_alternative_output_pruned_records
            )
        ),
        "tail_alternative_output_pruned_records": str(
            len(tail_alternative_output_pruned_records)
        ),
        "tail_alternative_output_pruned_bases": str(
            sum(
                len(sequence)
                for _, sequence in tail_alternative_output_pruned_records
            )
        ),
        "contained_output_pruned_records": str(len(contained_output_pruned_records)),
        "contained_output_pruned_bases": str(
            sum(len(sequence) for _, sequence in contained_output_pruned_records)
        ),
        "near_duplicate_output_pruned_records": str(
            len(near_duplicate_output_pruned_records)
        ),
        "near_duplicate_output_pruned_bases": str(
            sum(len(sequence) for _, sequence in near_duplicate_output_pruned_records)
        ),
        "near_duplicate_output_max_diffs": str(near_duplicate_output_max_diffs),
        "near_duplicate_output_min_bases": str(near_duplicate_output_min_bases),
        "contained_rich_replay_pruned_records": str(
            len(contained_rich_replay_pruned_records)
        ),
        "contained_rich_replay_pruned_bases": str(
            sum(len(sequence) for _, sequence in contained_rich_replay_pruned_records)
        ),
        "contained_rich_replay_min_contained_fraction": (
            f"{contained_rich_replay_min_contained_fraction:.12g}"
        ),
        "contained_rich_replay_min_bases": str(contained_rich_replay_min_bases),
        "skipped_exact_duplicate_candidates": str(duplicate_rows),
        "skipped_input_assembly_stitched_exact_duplicate_candidates": str(
            input_assembly_stitched_duplicate_rows
        ),
        "skipped_read_terminal_input_stitched_exact_duplicate_candidates": str(
            read_terminal_input_stitched_duplicate_rows
        ),
        "skipped_stitched_exact_duplicate_candidates": str(stitched_duplicate_rows),
        "skipped_assembly_stitched_exact_duplicate_candidates": str(
            assembly_stitched_duplicate_rows
        ),
        "skipped_terminal_kmer_restitched_exact_duplicate_records": str(
            terminal_kmer_restitched_duplicate_rows
        ),
        "skipped_missing_candidate_rows": str(missing_candidate_rows),
        "skipped_empty_sequence_candidates": str(empty_sequence_rows),
        "skipped_materialize_gate_candidates": str(materialize_gate_rows),
        "replay_records": str(len(output_records)),
        "replay_bases": str(sum(len(sequence) for _, sequence in output_records)),
    }
    row.update(prefix_counts("selected", selected_rows))
    row.update(prefix_counts("appended", appended_rows))
    write_tsv(path, [row], SUMMARY_FIELDS)


def prefix_counts(prefix: str, rows: list[dict[str, str]]) -> dict[str, str]:
    divergence_values = [
        number(row.get("path_one_ended_divergence_units", ""))
        for row in rows
        if row.get("path_one_ended_divergence_units", "") != ""
    ]
    return {
        f"{prefix}_candidate_truth_supported": str(
            sum(row.get("candidate_truth_class", "") == "truth_supported" for row in rows)
        ),
        f"{prefix}_candidate_truth_uncontained": str(
            sum(row.get("candidate_truth_class", "") == "truth_uncontained" for row in rows)
        ),
        f"{prefix}_truth_class_improved": str(
            sum(row.get("truth_class_delta", "") == "improved" for row in rows)
        ),
        f"{prefix}_truth_class_worsened": str(
            sum(row.get("truth_class_delta", "") == "worsened" for row in rows)
        ),
        f"{prefix}_coverage_improved": str(
            sum(number(row.get("coverage_delta", "")) > 0 for row in rows)
        ),
        f"{prefix}_coverage_worsened": str(
            sum(number(row.get("coverage_delta", "")) < 0 for row in rows)
        ),
        f"{prefix}_divergence_units_max": (
            f"{max(divergence_values):.6f}" if divergence_values else ""
        ),
    }


def sum_number(rows: list[dict[str, str]], field: str) -> int:
    return sum(int(number(row.get(field, ""))) for row in rows)


def materialize_gate_reason(
    row: dict[str, str],
    *,
    min_component_records: float | None,
    min_extra_component_records: float | None,
    min_extra_anchor_score: float | None,
) -> str:
    if (
        min_component_records is not None
        and number(row.get("candidate_contains_component_records", ""))
        < min_component_records
    ):
        return "candidate_contains_component_records_below_min"
    if (
        min_extra_component_records is not None
        and number(row.get("candidate_contains_extra_component_records", ""))
        < min_extra_component_records
    ):
        return "candidate_contains_extra_component_records_below_min"
    if (
        min_extra_anchor_score is not None
        and number(row.get("candidate_contains_extra_anchor_score", ""))
        < min_extra_anchor_score
    ):
        return "candidate_contains_extra_anchor_score_below_min"
    return ""


def materialized_record_name(prefix: str, row: dict[str, str]) -> str:
    return "|".join(
        part
        for part in [
            prefix,
            row.get("candidate_id", ""),
            f"mate_kind={row.get('mate_kind', '')}",
            f"path_relation={row.get('path_relation', '')}",
            f"divergence={row.get('path_one_ended_divergence_units', '')}",
        ]
        if part
    )


def count_text(values) -> str:
    counts = Counter(value for value in values if value)
    return ";".join(f"{key}:{counts[key]}" for key in sorted(counts))


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = ""
    parts: list[str] = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records.append((name, "".join(parts).upper()))
                name = line[1:]
                parts = []
            else:
                parts.append(line)
    if name:
        records.append((name, "".join(parts).upper()))
    return records


def read_fastq_sequences(path: Path):
    with path.open() as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            sequence = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            if sequence:
                yield sequence


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
