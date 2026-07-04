#!/usr/bin/env python3
"""Probe read-graph walks from terminal boundary kmers to source-pair mate seeds."""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter, deque
from dataclasses import dataclass
from pathlib import Path

from probe_partial_terminal_walk_extensions import (
    FastaRecord,
    build_kmer_graph,
    read_fasta,
    reverse_complement,
    write_tsv,
)


BRIDGE_FIELDS = [
    "candidate_id",
    "status",
    "label",
    "gene_id",
    "transcript",
    "terminal_record",
    "terminal_side",
    "source_pair_classification",
    "boundary_kmer",
    "mate_read_names",
    "mate_sequence_bases",
    "mate_orientation",
    "mate_seed_offset",
    "mate_seed",
    "walk_k",
    "raw_paths_found",
    "carrier_rejected_paths",
    "noncarrier_paths_found",
    "state_limit_paths",
    "path_min_edge_count",
    "states_visited",
    "walk_extension_bases",
    "walk_sequence_bases",
    "walk_sequence",
    "candidate_extension_bases",
    "candidate_extension_sequence",
    "best_carrier_record",
    "best_carrier_orientation",
    "best_carrier_match_bases",
    "best_carrier_match_fraction",
    "carrier_duplicate",
    "boundary_offset",
    "terminal_suffix_after_boundary_bases",
    "junction_k",
    "junction_context_kmers",
    "junction_read_supported_kmers",
    "junction_read_support_fraction",
    "junction_read_support_pass",
    "read_context_candidate_count",
    "read_context_support_pass",
    "read_context_best_read",
    "read_context_best_orientation",
    "read_context_best_left_bases",
    "read_context_best_right_bridge_bases",
    "read_context_junction_context_kmers",
    "read_context_junction_read_supported_kmers",
    "read_context_junction_read_support_fraction",
    "read_context_sequence",
    "paired_context_mate_name",
    "paired_context_same_pair",
    "paired_context_mate_orientation",
    "paired_context_read_match_bases",
    "paired_context_mate_match_bases",
    "paired_context_read_start",
    "paired_context_read_end",
    "paired_context_mate_start",
    "paired_context_mate_end",
    "paired_context_gap_bases",
    "paired_context_insert_span_bases",
    "paired_context_order_status",
    "paired_context_order_pass",
    "pair_gap_bases",
    "pair_gap_support_k",
    "pair_gap_context_kmers",
    "pair_gap_read_supported_kmers",
    "pair_gap_read_support_fraction",
    "pair_gap_spanning_read_count",
    "pair_gap_spanning_reads",
    "pair_gap_spanning_min_flank_bases",
    "pair_gap_support_pass",
    "pair_gap_bridging_pair_count",
    "pair_gap_bridging_pairs",
    "pair_gap_min_bridging_pair_count",
    "pair_gap_bridging_pair_support_pass",
    "pair_gap_path_k",
    "pair_gap_path_count",
    "pair_gap_path_candidate_match_count",
    "pair_gap_path_candidate_match",
    "pair_gap_path_min_edge_count",
    "pair_gap_path_min_edge_count_required",
    "pair_gap_path_unique_pass",
    "pair_gap_path_status",
    "pair_gap_path_edge_count",
    "pair_gap_path_min_edge_pair_count",
    "pair_gap_path_min_edge_pair_count_required",
    "pair_gap_path_low_edge_count",
    "pair_gap_path_low_edges",
    "pair_gap_path_low_run_count",
    "pair_gap_path_max_low_run_edges",
    "pair_gap_path_low_runs",
    "pair_gap_path_low_run_spanning_min_flank_bases",
    "pair_gap_path_low_run_spanning_min_pair_count",
    "pair_gap_path_low_run_spanning_min_pair_count_required",
    "pair_gap_path_low_run_spanning_pass",
    "pair_gap_path_low_run_spanning_evidence",
    "pair_gap_path_low_run_local_path_flank_bases",
    "pair_gap_path_low_run_local_path_max_path_count",
    "pair_gap_path_low_run_local_path_min_candidate_match_count",
    "pair_gap_path_low_run_local_path_pass",
    "pair_gap_path_low_run_local_path_evidence",
    "pair_gap_path_low_run_pair_thread_min_flank_bases",
    "pair_gap_path_low_run_pair_thread_min_pair_count",
    "pair_gap_path_low_run_pair_thread_min_pair_count_required",
    "pair_gap_path_low_run_pair_thread_pass",
    "pair_gap_path_low_run_pair_thread_evidence",
    "pair_gap_path_low_run_read_chain_min_overlap_bases",
    "pair_gap_path_low_run_read_chain_pair_count",
    "pair_gap_path_low_run_read_chain_covered_bases",
    "pair_gap_path_low_run_read_chain_span",
    "pair_gap_path_low_run_read_chain_pass",
    "pair_gap_path_low_run_read_chain_evidence",
    "pair_gap_path_edge_support_pass",
    "component_novel_kmers",
    "source_pair_selection_reason",
    "selection_reason",
]

SUMMARY_FIELDS = [
    "label",
    "input_rows",
    "candidate_rows",
    "attempted_rows",
    "seed_bridge_candidate_rows",
    "read_context_seed_bridge_candidate_rows",
    "read_pair_context_seed_bridge_candidate_rows",
    "pair_gap_supported_seed_bridge_candidate_rows",
    "pair_gap_unique_path_seed_bridge_candidate_rows",
    "pair_gap_unique_read_chain_undercovered_seed_bridge_candidate_rows",
    "pair_gap_unique_threaded_undercovered_seed_bridge_candidate_rows",
    "pair_gap_unique_undercovered_seed_bridge_candidate_rows",
    "pair_gap_unique_low_support_seed_bridge_candidate_rows",
    "pair_gap_multipair_seed_bridge_candidate_rows",
    "pair_gap_unsupported_seed_bridge_candidate_rows",
    "ambiguous_noncarrier_walk_rows",
    "junction_unsupported_seed_bridge_rows",
    "carrier_duplicate_walk_rows",
    "no_seed_bridge_rows",
    "state_limit_rows",
    "raw_paths_found",
    "carrier_rejected_paths",
    "noncarrier_paths_found",
    "max_candidate_extension_bases",
    "top_candidate_id",
    "top_gene",
    "top_transcript",
    "top_terminal_record",
    "top_path_min_edge_count",
    "walk_k",
    "min_edge_count",
    "ready_min_path_edge_count",
    "max_extension_bases",
    "max_states",
    "max_paths",
    "max_node_visits",
    "carrier_duplicate_min_bases",
    "carrier_duplicate_min_match_fraction",
    "junction_k",
    "min_junction_read_kmer_support_fraction",
    "min_read_context_right_bases",
    "min_pair_context_match_bases",
    "min_pair_mate_match_bases",
    "max_pair_gap_bases",
    "pair_gap_support_k",
    "min_pair_gap_read_support_fraction",
    "min_pair_gap_spanning_reads",
    "min_pair_gap_spanning_flank_bases",
    "min_pair_gap_bridging_pairs",
    "pair_gap_placement_k",
    "min_pair_gap_placement_match_bases",
    "min_pair_gap_path_edge_count",
    "min_pair_gap_path_edge_pairs",
    "max_pair_gap_path_low_edge_report",
    "min_pair_gap_low_run_spanning_pairs",
    "min_pair_gap_low_run_spanning_flank_bases",
    "min_pair_gap_low_run_local_path_flank_bases",
    "min_pair_gap_low_run_pair_thread_pairs",
    "min_pair_gap_low_run_pair_thread_flank_bases",
    "min_pair_gap_low_run_read_chain_pairs",
    "min_pair_gap_low_run_read_chain_overlap_bases",
    "max_pair_gap_path_extra_bases",
    "max_pair_gap_path_states",
    "max_pair_gap_path_paths",
    "boundary_seed_mode",
    "mate_seed_mode",
    "source_pairs",
    "component_fasta",
    "left_reads",
    "right_reads",
    "carrier_records",
    "out",
]


@dataclass(frozen=True)
class WalkPath:
    sequence: str
    extension_bases: int
    min_edge_count: int
    states_visited: int
    paths_found: int
    state_limit_hit: bool = False


@dataclass(frozen=True)
class TargetSeed:
    orientation: str
    offset: int
    seed: str
    oriented_mate: str


@dataclass(frozen=True)
class CarrierMatch:
    record: str
    orientation: str
    bases: int
    fraction: float
    duplicate: bool


@dataclass(frozen=True)
class ReadRecord:
    name: str
    seq: str


@dataclass(frozen=True)
class ReadContextEvidence:
    read_name: str
    orientation: str
    left_bases: int
    right_bridge_bases: int
    context_kmers: int
    supported_kmers: int
    support_fraction: float
    sequence: str
    candidate_count: int
    passed: bool


@dataclass(frozen=True)
class ReadPlacement:
    orientation: str
    read_start: int
    read_end: int
    candidate_start: int
    candidate_end: int
    match_bases: int


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-pairs", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--terminal-record")
    parser.add_argument("--classification", default="noncarrier_mate_candidate")
    parser.add_argument(
        "--carrier-record",
        action="append",
        default=[],
        help="existing carrier branch record used to reject duplicate walks; repeatable",
    )
    parser.add_argument("--label")
    parser.add_argument("--gene-id")
    parser.add_argument("--transcript")
    parser.add_argument("--walk-k", type=int, default=16)
    parser.add_argument("--min-edge-count", type=int, default=1)
    parser.add_argument("--ready-min-path-edge-count", type=int, default=1)
    parser.add_argument("--max-extension-bases", type=int, default=250)
    parser.add_argument("--max-states", type=int, default=50000)
    parser.add_argument("--max-paths", type=int, default=32)
    parser.add_argument("--max-node-visits", type=int, default=4)
    parser.add_argument("--max-ready-noncarrier-paths", type=int, default=1)
    parser.add_argument(
        "--boundary-seed-mode",
        choices=["exact", "terminal", "all"],
        default="exact",
        help=(
            "which walk_k seeds to derive from terminal boundary kmers; exact "
            "keeps only boundary kmers already equal to walk_k, terminal uses "
            "the terminal-edge prefix/suffix, and all uses every window"
        ),
    )
    parser.add_argument(
        "--mate-seed-mode",
        choices=["prefix", "endpoints", "all"],
        default="prefix",
        help="which kmers from each mate-read orientation should be used as walk targets",
    )
    parser.add_argument("--carrier-duplicate-min-bases", type=int, default=8)
    parser.add_argument("--carrier-duplicate-min-match-fraction", type=float, default=0.95)
    parser.add_argument("--junction-k", type=int, default=25)
    parser.add_argument("--min-junction-read-kmer-support-fraction", type=float, default=1.0)
    parser.add_argument(
        "--min-read-context-right-bases",
        type=int,
        default=9,
        help="minimum bridge-matching bases after the boundary in a read-context candidate",
    )
    parser.add_argument("--min-pair-context-match-bases", type=int, default=25)
    parser.add_argument("--min-pair-mate-match-bases", type=int, default=25)
    parser.add_argument("--max-pair-gap-bases", type=int, default=500)
    parser.add_argument("--pair-gap-support-k", type=int, default=25)
    parser.add_argument("--min-pair-gap-read-support-fraction", type=float, default=1.0)
    parser.add_argument("--min-pair-gap-spanning-reads", type=int, default=1)
    parser.add_argument("--min-pair-gap-spanning-flank-bases", type=int, default=8)
    parser.add_argument("--min-pair-gap-bridging-pairs", type=int, default=2)
    parser.add_argument("--pair-gap-placement-k", type=int, default=16)
    parser.add_argument("--min-pair-gap-placement-match-bases", type=int, default=25)
    parser.add_argument("--min-pair-gap-path-edge-count", type=int, default=2)
    parser.add_argument("--min-pair-gap-path-edge-pairs", type=int, default=2)
    parser.add_argument("--max-pair-gap-path-low-edge-report", type=int, default=8)
    parser.add_argument("--min-pair-gap-low-run-spanning-pairs", type=int, default=2)
    parser.add_argument("--min-pair-gap-low-run-spanning-flank-bases", type=int, default=8)
    parser.add_argument("--min-pair-gap-low-run-local-path-flank-bases", type=int, default=8)
    parser.add_argument("--min-pair-gap-low-run-pair-thread-pairs", type=int, default=2)
    parser.add_argument("--min-pair-gap-low-run-pair-thread-flank-bases", type=int, default=8)
    parser.add_argument("--min-pair-gap-low-run-read-chain-pairs", type=int, default=2)
    parser.add_argument("--min-pair-gap-low-run-read-chain-overlap-bases", type=int, default=16)
    parser.add_argument("--max-pair-gap-path-extra-bases", type=int, default=10)
    parser.add_argument("--max-pair-gap-path-states", type=int, default=50000)
    parser.add_argument("--max-pair-gap-path-paths", type=int, default=32)
    parser.add_argument(
        "--no-scan-revcomp",
        action="store_true",
        help="only scan read sequences as written when building the read graph",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    args = parser.parse_args()

    validate_args(parser, args)

    rows = read_tsv(args.source_pairs)
    candidate_rows = filtered_candidate_rows(rows, args)
    records = read_fasta(args.component_fasta)
    record_by_name = {record.name: record for record in records}
    carriers = carrier_records(record_by_name, args.carrier_record)

    read_records = read_fastx_records(args.left) + read_fastx_records(args.right)
    reads = [record.seq for record in read_records]
    read_kmers = build_read_kmer_set(reads, args.junction_k)
    graph = build_kmer_graph(
        reads,
        args.walk_k,
        args.min_edge_count,
        scan_revcomp=not args.no_scan_revcomp,
    )

    out_rows = [
        probe_row(row, row_index, record_by_name, carriers, graph, read_kmers, read_records, args)
        for row_index, row in enumerate(candidate_rows, start=1)
    ]
    write_tsv(args.out, out_rows, BRIDGE_FIELDS)
    write_tsv(
        args.summary_out,
        [summary_row(rows, candidate_rows, out_rows, carriers, args)],
        SUMMARY_FIELDS,
    )
    return 0


def validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if args.walk_k <= 0:
        parser.error("--walk-k must be positive")
    if args.min_edge_count <= 0:
        parser.error("--min-edge-count must be positive")
    if args.ready_min_path_edge_count <= 0:
        parser.error("--ready-min-path-edge-count must be positive")
    if args.max_extension_bases < 0:
        parser.error("--max-extension-bases must be non-negative")
    if args.max_states <= 0:
        parser.error("--max-states must be positive")
    if args.max_paths <= 0:
        parser.error("--max-paths must be positive")
    if args.max_node_visits <= 0:
        parser.error("--max-node-visits must be positive")
    if args.max_ready_noncarrier_paths <= 0:
        parser.error("--max-ready-noncarrier-paths must be positive")
    if args.carrier_duplicate_min_bases < 0:
        parser.error("--carrier-duplicate-min-bases must be non-negative")
    if not 0 <= args.carrier_duplicate_min_match_fraction <= 1:
        parser.error("--carrier-duplicate-min-match-fraction must be in [0, 1]")
    if args.junction_k < 0:
        parser.error("--junction-k must be non-negative")
    if not 0 <= args.min_junction_read_kmer_support_fraction <= 1:
        parser.error("--min-junction-read-kmer-support-fraction must be in [0, 1]")
    if args.min_read_context_right_bases < 0:
        parser.error("--min-read-context-right-bases must be non-negative")
    if args.min_pair_context_match_bases < 0:
        parser.error("--min-pair-context-match-bases must be non-negative")
    if args.min_pair_mate_match_bases < 0:
        parser.error("--min-pair-mate-match-bases must be non-negative")
    if args.max_pair_gap_bases < 0:
        parser.error("--max-pair-gap-bases must be non-negative")
    if args.pair_gap_support_k < 0:
        parser.error("--pair-gap-support-k must be non-negative")
    if not 0 <= args.min_pair_gap_read_support_fraction <= 1:
        parser.error("--min-pair-gap-read-support-fraction must be in [0, 1]")
    if args.min_pair_gap_spanning_reads < 0:
        parser.error("--min-pair-gap-spanning-reads must be non-negative")
    if args.min_pair_gap_spanning_flank_bases < 0:
        parser.error("--min-pair-gap-spanning-flank-bases must be non-negative")
    if args.min_pair_gap_bridging_pairs < 0:
        parser.error("--min-pair-gap-bridging-pairs must be non-negative")
    if args.pair_gap_placement_k <= 0:
        parser.error("--pair-gap-placement-k must be positive")
    if args.min_pair_gap_placement_match_bases < 0:
        parser.error("--min-pair-gap-placement-match-bases must be non-negative")
    if args.min_pair_gap_path_edge_count < 0:
        parser.error("--min-pair-gap-path-edge-count must be non-negative")
    if args.min_pair_gap_path_edge_pairs < 0:
        parser.error("--min-pair-gap-path-edge-pairs must be non-negative")
    if args.max_pair_gap_path_low_edge_report < 0:
        parser.error("--max-pair-gap-path-low-edge-report must be non-negative")
    if args.min_pair_gap_low_run_spanning_pairs < 0:
        parser.error("--min-pair-gap-low-run-spanning-pairs must be non-negative")
    if args.min_pair_gap_low_run_spanning_flank_bases < 0:
        parser.error("--min-pair-gap-low-run-spanning-flank-bases must be non-negative")
    if args.min_pair_gap_low_run_local_path_flank_bases < 0:
        parser.error("--min-pair-gap-low-run-local-path-flank-bases must be non-negative")
    if args.min_pair_gap_low_run_pair_thread_pairs < 0:
        parser.error("--min-pair-gap-low-run-pair-thread-pairs must be non-negative")
    if args.min_pair_gap_low_run_pair_thread_flank_bases < 0:
        parser.error("--min-pair-gap-low-run-pair-thread-flank-bases must be non-negative")
    if args.min_pair_gap_low_run_read_chain_pairs < 0:
        parser.error("--min-pair-gap-low-run-read-chain-pairs must be non-negative")
    if args.min_pair_gap_low_run_read_chain_overlap_bases < 0:
        parser.error("--min-pair-gap-low-run-read-chain-overlap-bases must be non-negative")
    if args.max_pair_gap_path_extra_bases < 0:
        parser.error("--max-pair-gap-path-extra-bases must be non-negative")
    if args.max_pair_gap_path_states <= 0:
        parser.error("--max-pair-gap-path-states must be positive")
    if args.max_pair_gap_path_paths <= 0:
        parser.error("--max-pair-gap-path-paths must be positive")


def filtered_candidate_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for row in rows:
        if args.classification and row.get("classification", "") != args.classification:
            continue
        if args.label and row.get("label", "") != args.label:
            continue
        if args.gene_id and row.get("gene_id", "") != args.gene_id:
            continue
        if args.transcript and row.get("transcript", "") != args.transcript:
            continue
        if args.terminal_record and row.get("terminal_record", "") != args.terminal_record:
            continue
        out.append(row)
    return out


def carrier_records(
    record_by_name: dict[str, FastaRecord],
    carrier_names: list[str],
) -> list[FastaRecord]:
    carriers: list[FastaRecord] = []
    for name in carrier_names:
        record = record_by_name.get(name)
        if record is None:
            raise SystemExit(f"missing carrier record: {name}")
        carriers.append(record)
    return carriers


def probe_row(
    row: dict[str, str],
    row_index: int,
    record_by_name: dict[str, FastaRecord],
    carriers: list[FastaRecord],
    graph: dict[str, dict[str, int]],
    read_kmers: set[str],
    read_records: list[ReadRecord],
    args: argparse.Namespace,
) -> dict[str, str]:
    terminal_name = row.get("terminal_record", "")
    terminal = record_by_name.get(terminal_name)
    if terminal is None:
        return base_row(row, "missing_terminal_record", args) | {
            "selection_reason": f"missing_terminal_record={terminal_name}",
        }

    side = row.get("terminal_side", "")
    boundary_kmers = boundary_start_seeds(
        row.get("boundary_kmers", ""),
        side,
        args.walk_k,
        args.boundary_seed_mode,
    )
    if not boundary_kmers:
        return base_row(row, "seed_too_short", args) | {
            "selection_reason": (
                f"no_boundary_seed_with_walk_k={args.walk_k};"
                f"boundary_seed_mode={args.boundary_seed_mode}"
            ),
        }

    carrier_extensions = carrier_extension_sequences(terminal, carriers, side)
    target_seeds = mate_target_seeds(row.get("mate_sequence", ""), args.walk_k, args.mate_seed_mode)
    raw_paths: list[tuple[WalkPath, str, TargetSeed, CarrierMatch]] = []
    state_limit_paths = 0
    for boundary in boundary_kmers:
        for target in target_seeds:
            if boundary == target.seed:
                continue
            paths = find_local_walk_candidates(
                graph,
                boundary,
                target.seed,
                args.max_extension_bases,
                args.max_states,
                args.max_paths,
                args.max_node_visits,
            )
            state_limit_paths += sum(1 for path in paths if path.state_limit_hit)
            for path in paths:
                extension = candidate_extension_sequence(path, target, args.walk_k)
                match = best_carrier_extension_match(extension, carrier_extensions, args)
                raw_paths.append((path, boundary, target, match))

    deduped = dedupe_path_candidates(raw_paths)
    carrier_rejected = [candidate for candidate in deduped if candidate[3].duplicate]
    noncarrier = [candidate for candidate in deduped if not candidate[3].duplicate]
    ready = [
        candidate
        for candidate in noncarrier
        if candidate[0].min_edge_count >= args.ready_min_path_edge_count
    ]
    best_candidates = ready if ready else noncarrier
    best = best_path_candidate(best_candidates)

    status = "no_seed_bridge"
    selection_reason = "no read-graph walk from terminal boundary to noncarrier mate seed"
    junction = junction_read_support(terminal, row, best, read_kmers, args) if best else {}
    read_context = (
        read_context_junction_support(best, read_kmers, read_records, args) if best else {}
    )
    paired_context = (
        paired_context_order_support(row, read_context, read_records, args)
        if read_context
        else {}
    )
    pair_gap = (
        pair_gap_support(read_context, paired_context, graph, read_records, args)
        if paired_context
        else {}
    )
    if best is not None:
        ready_extensions = unique_maximal_candidate_extensions(ready, args.walk_k)
        if len(ready_extensions) > args.max_ready_noncarrier_paths:
            status = "ambiguous_noncarrier_walk"
            selection_reason = (
                "multiple noncarrier read-graph walks reach mate seeds; keep as probe-only"
            )
        elif (
            ready
            and read_context.get("pass", False)
            and paired_context.get("pass", False)
            and pair_gap.get("pass", False)
            and junction
            and not junction.get("pass", False)
        ):
            status = "pair_gap_supported_seed_bridge_candidate"
            selection_reason = (
                "same read pair and gap-spanning read support the alternate bridge order"
            )
        elif (
            ready
            and read_context.get("pass", False)
            and paired_context.get("pass", False)
            and pair_gap.get("bridging_pair_pass", False)
            and pair_gap.get("path_unique_pass", False)
            and pair_gap.get("path_edge_support_pass", False)
            and junction
            and not junction.get("pass", False)
        ):
            status = "pair_gap_unique_path_seed_bridge_candidate"
            selection_reason = (
                "multiple read pairs and a unique read-graph path support the candidate gap"
            )
        elif (
            ready
            and read_context.get("pass", False)
            and paired_context.get("pass", False)
            and pair_gap.get("bridging_pair_pass", False)
            and pair_gap.get("path_candidate_match", False)
            and not pair_gap.get("path_edge_support_pass", False)
            and pair_gap.get("path_low_run_local_path_pass", False)
            and pair_gap.get("path_low_run_read_chain_pass", False)
            and junction
            and not junction.get("pass", False)
        ):
            status = "pair_gap_unique_read_chain_undercovered_seed_bridge_candidate"
            selection_reason = (
                "candidate low-support gap islands are locally unique and read-threaded"
            )
        elif (
            ready
            and read_context.get("pass", False)
            and paired_context.get("pass", False)
            and pair_gap.get("bridging_pair_pass", False)
            and pair_gap.get("path_candidate_match", False)
            and not pair_gap.get("path_edge_support_pass", False)
            and pair_gap.get("path_low_run_local_path_pass", False)
            and pair_gap.get("path_low_run_pair_thread_pass", False)
            and junction
            and not junction.get("pass", False)
        ):
            status = "pair_gap_unique_threaded_undercovered_seed_bridge_candidate"
            selection_reason = (
                "candidate low-support gap islands are locally unique and read-pair-threaded"
            )
        elif (
            ready
            and read_context.get("pass", False)
            and paired_context.get("pass", False)
            and pair_gap.get("bridging_pair_pass", False)
            and pair_gap.get("path_candidate_match", False)
            and not pair_gap.get("path_edge_support_pass", False)
            and junction
            and not junction.get("pass", False)
        ):
            status = "pair_gap_unique_undercovered_seed_bridge_candidate"
            selection_reason = (
                "candidate gap path has one or more low-fragment-support edges"
            )
        elif (
            ready
            and read_context.get("pass", False)
            and paired_context.get("pass", False)
            and pair_gap.get("bridging_pair_pass", False)
            and pair_gap.get("path_status", "") == "unique_candidate_path_low_support"
            and junction
            and not junction.get("pass", False)
        ):
            status = "pair_gap_unique_low_support_seed_bridge_candidate"
            selection_reason = (
                "candidate gap path is unique but below the minimum edge-support threshold"
            )
        elif (
            ready
            and read_context.get("pass", False)
            and paired_context.get("pass", False)
            and pair_gap.get("bridging_pair_pass", False)
            and junction
            and not junction.get("pass", False)
        ):
            status = "pair_gap_multipair_seed_bridge_candidate"
            selection_reason = (
                "multiple read pairs bracket the candidate gap but no read directly spans it"
            )
        elif (
            ready
            and read_context.get("pass", False)
            and paired_context.get("pass", False)
            and junction
            and not junction.get("pass", False)
        ):
            status = "pair_gap_unsupported_seed_bridge_candidate"
            selection_reason = (
                "same read pair is ordered but the candidate gap lacks spanning read support"
            )
        elif ready and read_context.get("pass", False) and junction and not junction.get("pass", False):
            status = "read_context_seed_bridge_candidate"
            selection_reason = (
                "read-supported alternate boundary-left context rescues the seed-bridge junction"
            )
        elif ready and junction and not junction.get("pass", False):
            status = "junction_unsupported_seed_bridge"
            selection_reason = (
                "terminal-prefix-to-seed-bridge junction kmers are not sufficiently read-supported"
            )
        elif ready:
            status = "seed_bridge_candidate"
            selection_reason = "read-graph walk reaches noncarrier mate seed and avoids carrier extension"
        else:
            status = "weak_seed_bridge_candidate"
            selection_reason = "noncarrier walk found below ready path-edge threshold"
    elif carrier_rejected:
        status = "carrier_duplicate_walk"
        selection_reason = "all terminal-to-mate seed walks duplicate carrier extension"
        best = best_path_candidate(carrier_rejected)
    elif state_limit_paths:
        status = "state_limit"
        selection_reason = "walk search hit state limit before reaching a mate seed"

    out = base_row(row, status, args)
    out["raw_paths_found"] = str(len(deduped))
    out["carrier_rejected_paths"] = str(len(carrier_rejected))
    out["noncarrier_paths_found"] = str(len(noncarrier))
    out["state_limit_paths"] = str(state_limit_paths)
    out["selection_reason"] = selection_reason
    if best is not None:
        path, boundary, target, match = best
        extension = candidate_extension_sequence(path, target, args.walk_k)
        out.update(
            {
                "boundary_kmer": boundary,
                "mate_orientation": target.orientation,
                "mate_seed_offset": str(target.offset),
                "mate_seed": target.seed,
                "path_min_edge_count": str(path.min_edge_count),
                "states_visited": str(path.states_visited),
                "walk_extension_bases": str(path.extension_bases),
                "walk_sequence_bases": str(len(path.sequence)),
                "walk_sequence": path.sequence,
                "candidate_extension_bases": str(len(extension)),
                "candidate_extension_sequence": extension,
                "best_carrier_record": match.record,
                "best_carrier_orientation": match.orientation,
                "best_carrier_match_bases": str(match.bases),
                "best_carrier_match_fraction": format_float(match.fraction),
                "carrier_duplicate": str(match.duplicate).lower(),
            }
        )
        out.update(format_junction_evidence(junction))
        out.update(format_read_context_evidence(read_context))
        out.update(format_paired_context_evidence(paired_context))
        out.update(format_pair_gap_evidence(pair_gap))
    return out


def base_row(row: dict[str, str], status: str, args: argparse.Namespace) -> dict[str, str]:
    boundary = first_value(row.get("boundary_kmers", ""))
    return {
        "candidate_id": row.get("candidate_id", ""),
        "status": status,
        "label": row.get("label", args.label or ""),
        "gene_id": row.get("gene_id", ""),
        "transcript": row.get("transcript", ""),
        "terminal_record": row.get("terminal_record", ""),
        "terminal_side": row.get("terminal_side", ""),
        "source_pair_classification": row.get("classification", ""),
        "boundary_kmer": boundary,
        "mate_read_names": row.get("mate_read_names", ""),
        "mate_sequence_bases": row.get("mate_sequence_bases", ""),
        "mate_orientation": "",
        "mate_seed_offset": "",
        "mate_seed": "",
        "walk_k": str(args.walk_k),
        "raw_paths_found": "0",
        "carrier_rejected_paths": "0",
        "noncarrier_paths_found": "0",
        "state_limit_paths": "0",
        "path_min_edge_count": "0",
        "states_visited": "0",
        "walk_extension_bases": "0",
        "walk_sequence_bases": "0",
        "walk_sequence": "",
        "candidate_extension_bases": "0",
        "candidate_extension_sequence": "",
        "best_carrier_record": "",
        "best_carrier_orientation": "",
        "best_carrier_match_bases": "0",
        "best_carrier_match_fraction": "0",
        "carrier_duplicate": "false",
        "boundary_offset": "",
        "terminal_suffix_after_boundary_bases": "",
        "junction_k": str(args.junction_k),
        "junction_context_kmers": "0",
        "junction_read_supported_kmers": "0",
        "junction_read_support_fraction": "0",
        "junction_read_support_pass": "false",
        "read_context_candidate_count": "0",
        "read_context_support_pass": "false",
        "read_context_best_read": "",
        "read_context_best_orientation": "",
        "read_context_best_left_bases": "0",
        "read_context_best_right_bridge_bases": "0",
        "read_context_junction_context_kmers": "0",
        "read_context_junction_read_supported_kmers": "0",
        "read_context_junction_read_support_fraction": "0",
        "read_context_sequence": "",
        "paired_context_mate_name": "",
        "paired_context_same_pair": "false",
        "paired_context_mate_orientation": "",
        "paired_context_read_match_bases": "0",
        "paired_context_mate_match_bases": "0",
        "paired_context_read_start": "",
        "paired_context_read_end": "",
        "paired_context_mate_start": "",
        "paired_context_mate_end": "",
        "paired_context_gap_bases": "",
        "paired_context_insert_span_bases": "",
        "paired_context_order_status": "",
        "paired_context_order_pass": "false",
        "pair_gap_bases": "",
        "pair_gap_support_k": str(args.pair_gap_support_k),
        "pair_gap_context_kmers": "0",
        "pair_gap_read_supported_kmers": "0",
        "pair_gap_read_support_fraction": "0",
        "pair_gap_spanning_read_count": "0",
        "pair_gap_spanning_reads": "",
        "pair_gap_spanning_min_flank_bases": str(args.min_pair_gap_spanning_flank_bases),
        "pair_gap_support_pass": "false",
        "pair_gap_bridging_pair_count": "0",
        "pair_gap_bridging_pairs": "",
        "pair_gap_min_bridging_pair_count": str(args.min_pair_gap_bridging_pairs),
        "pair_gap_bridging_pair_support_pass": "false",
        "pair_gap_path_k": str(args.walk_k),
        "pair_gap_path_count": "0",
        "pair_gap_path_candidate_match_count": "0",
        "pair_gap_path_candidate_match": "false",
        "pair_gap_path_min_edge_count": "0",
        "pair_gap_path_min_edge_count_required": str(args.min_pair_gap_path_edge_count),
        "pair_gap_path_unique_pass": "false",
        "pair_gap_path_status": "",
        "pair_gap_path_edge_count": "0",
        "pair_gap_path_min_edge_pair_count": "0",
        "pair_gap_path_min_edge_pair_count_required": str(
            args.min_pair_gap_path_edge_pairs
        ),
        "pair_gap_path_low_edge_count": "0",
        "pair_gap_path_low_edges": "",
        "pair_gap_path_low_run_count": "0",
        "pair_gap_path_max_low_run_edges": "0",
        "pair_gap_path_low_runs": "",
        "pair_gap_path_low_run_spanning_min_flank_bases": str(
            args.min_pair_gap_low_run_spanning_flank_bases
        ),
        "pair_gap_path_low_run_spanning_min_pair_count": "0",
        "pair_gap_path_low_run_spanning_min_pair_count_required": str(
            args.min_pair_gap_low_run_spanning_pairs
        ),
        "pair_gap_path_low_run_spanning_pass": "false",
        "pair_gap_path_low_run_spanning_evidence": "",
        "pair_gap_path_low_run_local_path_flank_bases": str(
            args.min_pair_gap_low_run_local_path_flank_bases
        ),
        "pair_gap_path_low_run_local_path_max_path_count": "0",
        "pair_gap_path_low_run_local_path_min_candidate_match_count": "0",
        "pair_gap_path_low_run_local_path_pass": "false",
        "pair_gap_path_low_run_local_path_evidence": "",
        "pair_gap_path_low_run_pair_thread_min_flank_bases": str(
            args.min_pair_gap_low_run_pair_thread_flank_bases
        ),
        "pair_gap_path_low_run_pair_thread_min_pair_count": "0",
        "pair_gap_path_low_run_pair_thread_min_pair_count_required": str(
            args.min_pair_gap_low_run_pair_thread_pairs
        ),
        "pair_gap_path_low_run_pair_thread_pass": "false",
        "pair_gap_path_low_run_pair_thread_evidence": "",
        "pair_gap_path_low_run_read_chain_min_overlap_bases": str(
            args.min_pair_gap_low_run_read_chain_overlap_bases
        ),
        "pair_gap_path_low_run_read_chain_pair_count": "0",
        "pair_gap_path_low_run_read_chain_covered_bases": "0",
        "pair_gap_path_low_run_read_chain_span": "",
        "pair_gap_path_low_run_read_chain_pass": "false",
        "pair_gap_path_low_run_read_chain_evidence": "",
        "pair_gap_path_edge_support_pass": "false",
        "component_novel_kmers": row.get("component_novel_kmers", ""),
        "source_pair_selection_reason": row.get("selection_reason", ""),
        "selection_reason": "",
    }


def mate_target_seeds(sequence: str, k: int, mode: str) -> list[TargetSeed]:
    sequence = sequence.upper()
    seen: set[tuple[str, int, str]] = set()
    out: list[TargetSeed] = []
    for orientation, oriented in [("+", sequence), ("-", reverse_complement(sequence))]:
        if len(oriented) < k:
            continue
        if mode == "prefix":
            offsets = [0]
        elif mode == "endpoints":
            offsets = sorted({0, len(oriented) - k})
        else:
            offsets = list(range(0, len(oriented) - k + 1))
        for offset in offsets:
            seed = oriented[offset : offset + k]
            if "N" in seed:
                continue
            key = (orientation, offset, seed)
            if key in seen:
                continue
            seen.add(key)
            out.append(TargetSeed(orientation, offset, seed, oriented))
    return out


def boundary_start_seeds(raw: str, side: str, k: int, mode: str) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for boundary in split_values(raw):
        seq = boundary.upper()
        if len(seq) < k:
            continue
        if mode == "exact":
            offsets = [0] if len(seq) == k else []
        elif mode == "terminal":
            if side == "left":
                offsets = [0]
            elif side == "right":
                offsets = [len(seq) - k]
            else:
                offsets = [0] if len(seq) == k else []
        else:
            offsets = list(range(0, len(seq) - k + 1))
        for offset in offsets:
            seed = seq[offset : offset + k]
            if "N" in seed or seed in seen:
                continue
            seen.add(seed)
            out.append(seed)
    return out


def find_local_walk_candidates(
    graph: dict[str, dict[str, int]],
    start: str,
    target: str,
    max_extension: int,
    max_states: int,
    max_paths: int,
    max_node_visits: int,
    min_extension: int = 1,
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
        if node == target and extension >= min_extension:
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


def candidate_extension_sequence(path: WalkPath, target: TargetSeed, k: int) -> str:
    return path.sequence[k:] + target.oriented_mate[target.offset + k :]


def build_read_kmer_set(reads: list[str], k: int) -> set[str]:
    if k <= 0:
        return set()
    out: set[str] = set()
    for read in reads:
        read = read.upper()
        if len(read) < k:
            continue
        for offset in range(0, len(read) - k + 1):
            kmer = read[offset : offset + k]
            if "N" not in kmer:
                out.add(canonical_kmer(kmer))
    return out


def junction_read_support(
    terminal: FastaRecord,
    row: dict[str, str],
    candidate: tuple[WalkPath, str, TargetSeed, CarrierMatch],
    read_kmers: set[str],
    args: argparse.Namespace,
) -> dict[str, int | float | bool]:
    if args.junction_k <= 0:
        return {
            "boundary_offset": -1,
            "terminal_suffix_after_boundary_bases": -1,
            "context_kmers": 0,
            "supported_kmers": 0,
            "support_fraction": 1.0,
            "pass": True,
        }
    path, boundary, target, _match = candidate
    terminal_seq = terminal.seq.upper()
    offset = terminal_seq.find(boundary)
    if offset < 0:
        return {
            "boundary_offset": -1,
            "terminal_suffix_after_boundary_bases": -1,
            "context_kmers": 0,
            "supported_kmers": 0,
            "support_fraction": 0.0,
            "pass": False,
        }
    boundary_end = offset + len(boundary)
    extension = candidate_extension_sequence(path, target, args.walk_k)
    candidate_seq = terminal_seq[:boundary_end] + extension
    starts = range(max(0, boundary_end - args.junction_k + 1), boundary_end)
    context = [
        candidate_seq[start : start + args.junction_k]
        for start in starts
        if start + args.junction_k <= len(candidate_seq)
        and start < boundary_end
        and start + args.junction_k > boundary_end
    ]
    supported = sum(1 for kmer in context if canonical_kmer(kmer) in read_kmers)
    fraction = supported / len(context) if context else 1.0
    return {
        "boundary_offset": offset,
        "terminal_suffix_after_boundary_bases": len(terminal_seq) - boundary_end,
        "context_kmers": len(context),
        "supported_kmers": supported,
        "support_fraction": fraction,
        "pass": fraction >= args.min_junction_read_kmer_support_fraction,
    }


def format_junction_evidence(evidence: dict[str, int | float | bool]) -> dict[str, str]:
    return {
        "boundary_offset": str(evidence.get("boundary_offset", "")),
        "terminal_suffix_after_boundary_bases": str(
            evidence.get("terminal_suffix_after_boundary_bases", "")
        ),
        "junction_context_kmers": str(evidence.get("context_kmers", 0)),
        "junction_read_supported_kmers": str(evidence.get("supported_kmers", 0)),
        "junction_read_support_fraction": format_float(
            float(evidence.get("support_fraction", 0.0))
        ),
        "junction_read_support_pass": str(bool(evidence.get("pass", False))).lower(),
    }


def read_context_junction_support(
    candidate: tuple[WalkPath, str, TargetSeed, CarrierMatch],
    read_kmers: set[str],
    read_records: list[ReadRecord],
    args: argparse.Namespace,
) -> dict[str, int | float | bool | str]:
    path, boundary, target, _match = candidate
    extension = candidate_extension_sequence(path, target, args.walk_k)
    contexts: list[ReadContextEvidence] = []
    for record in read_records:
        oriented = [("+", record.seq.upper())]
        if not args.no_scan_revcomp:
            rc = reverse_complement(record.seq.upper())
            if rc != record.seq.upper():
                oriented.append(("-", rc))
        for orientation, sequence in oriented:
            offset = sequence.find(boundary)
            while offset >= 0:
                right_bases = matching_prefix_bases(
                    sequence[offset + len(boundary) :],
                    extension,
                )
                left_start = max(0, offset - max(args.junction_k - 1, 0))
                left_context = sequence[left_start:offset]
                if right_bases >= args.min_read_context_right_bases and left_context:
                    context = score_read_context(
                        record.name,
                        orientation,
                        left_context,
                        boundary,
                        extension,
                        right_bases,
                        read_kmers,
                        args,
                    )
                    contexts.append(context)
                offset = sequence.find(boundary, offset + 1)
    if not contexts:
        return {
            "candidate_count": 0,
            "pass": False,
            "read_name": "",
            "orientation": "",
            "left_bases": 0,
            "right_bridge_bases": 0,
            "context_kmers": 0,
            "supported_kmers": 0,
            "support_fraction": 0.0,
            "sequence": "",
        }
    contexts.sort(key=read_context_sort_key)
    best = contexts[0]
    return {
        "candidate_count": len(contexts),
        "pass": best.passed,
        "read_name": best.read_name,
        "orientation": best.orientation,
        "left_bases": best.left_bases,
        "right_bridge_bases": best.right_bridge_bases,
        "context_kmers": best.context_kmers,
        "supported_kmers": best.supported_kmers,
        "support_fraction": best.support_fraction,
        "sequence": best.sequence,
    }


def score_read_context(
    read_name: str,
    orientation: str,
    left_context: str,
    boundary: str,
    extension: str,
    right_bases: int,
    read_kmers: set[str],
    args: argparse.Namespace,
) -> ReadContextEvidence:
    sequence = left_context + boundary + extension
    boundary_end = len(left_context) + len(boundary)
    context = junction_context_kmers(sequence, boundary_end, args.junction_k)
    supported = sum(1 for kmer in context if canonical_kmer(kmer) in read_kmers)
    fraction = supported / len(context) if context else 1.0
    passed = (
        bool(context)
        and fraction >= args.min_junction_read_kmer_support_fraction
        and right_bases >= args.min_read_context_right_bases
    )
    return ReadContextEvidence(
        read_name=read_name,
        orientation=orientation,
        left_bases=len(left_context),
        right_bridge_bases=right_bases,
        context_kmers=len(context),
        supported_kmers=supported,
        support_fraction=fraction,
        sequence=sequence,
        candidate_count=1,
        passed=passed,
    )


def read_context_sort_key(context: ReadContextEvidence) -> tuple[int, float, int, int, int, str]:
    return (
        -int(context.passed),
        -context.support_fraction,
        -context.supported_kmers,
        -context.right_bridge_bases,
        -context.left_bases,
        context.read_name,
    )


def format_read_context_evidence(
    evidence: dict[str, int | float | bool | str],
) -> dict[str, str]:
    return {
        "read_context_candidate_count": str(evidence.get("candidate_count", 0)),
        "read_context_support_pass": str(bool(evidence.get("pass", False))).lower(),
        "read_context_best_read": str(evidence.get("read_name", "")),
        "read_context_best_orientation": str(evidence.get("orientation", "")),
        "read_context_best_left_bases": str(evidence.get("left_bases", 0)),
        "read_context_best_right_bridge_bases": str(evidence.get("right_bridge_bases", 0)),
        "read_context_junction_context_kmers": str(evidence.get("context_kmers", 0)),
        "read_context_junction_read_supported_kmers": str(evidence.get("supported_kmers", 0)),
        "read_context_junction_read_support_fraction": format_float(
            float(evidence.get("support_fraction", 0.0))
        ),
        "read_context_sequence": str(evidence.get("sequence", "")),
    }


def paired_context_order_support(
    row: dict[str, str],
    read_context: dict[str, int | float | bool | str],
    read_records: list[ReadRecord],
    args: argparse.Namespace,
) -> dict[str, int | bool | str]:
    candidate = str(read_context.get("sequence", ""))
    context_read_name = str(read_context.get("read_name", ""))
    context_orientation = str(read_context.get("orientation", ""))
    if not candidate or not context_read_name:
        return empty_paired_context("no_read_context")

    context_record = first_read_record(read_records, context_read_name)
    if context_record is None:
        return empty_paired_context("missing_context_read")
    context_sequence = (
        reverse_complement(context_record.seq.upper())
        if context_orientation == "-"
        else context_record.seq.upper()
    )
    context_placement = best_read_placement(
        candidate,
        [(context_orientation or "+", context_sequence)],
    )
    if context_placement.match_bases < args.min_pair_context_match_bases:
        out = empty_paired_context("context_not_placed")
        out["read_match_bases"] = context_placement.match_bases
        return out

    mate_record = paired_mate_record(row, context_read_name, read_records)
    if mate_record is None:
        return empty_paired_context("missing_mate")
    mate_placement = best_read_placement(
        candidate,
        [
            ("+", mate_record.seq.upper()),
            ("-", reverse_complement(mate_record.seq.upper())),
        ],
    )
    same_pair = pair_base(context_read_name) == pair_base(mate_record.name)
    if mate_placement.match_bases < args.min_pair_mate_match_bases:
        return {
            **empty_paired_context("mate_not_placed"),
            "mate_name": mate_record.name,
            "same_pair": same_pair,
            "read_match_bases": context_placement.match_bases,
            "mate_match_bases": mate_placement.match_bases,
            "mate_orientation": mate_placement.orientation,
        }

    gap = max(0, mate_placement.candidate_start - context_placement.candidate_end)
    insert_start = min(context_placement.candidate_start, mate_placement.candidate_start)
    insert_end = max(context_placement.candidate_end, mate_placement.candidate_end)
    order_ok = context_placement.candidate_start <= mate_placement.candidate_start
    gap_ok = gap <= args.max_pair_gap_bases
    status = "ordered" if order_ok and gap_ok else "mate_before_context"
    if order_ok and not gap_ok:
        status = "gap_too_long"
    passed = same_pair and order_ok and gap_ok
    return {
        "mate_name": mate_record.name,
        "same_pair": same_pair,
        "mate_orientation": mate_placement.orientation,
        "read_match_bases": context_placement.match_bases,
        "mate_match_bases": mate_placement.match_bases,
        "read_start": context_placement.candidate_start,
        "read_end": context_placement.candidate_end,
        "mate_start": mate_placement.candidate_start,
        "mate_end": mate_placement.candidate_end,
        "gap_bases": gap,
        "insert_span_bases": insert_end - insert_start,
        "order_status": status,
        "pass": passed,
    }


def empty_paired_context(status: str) -> dict[str, int | bool | str]:
    return {
        "mate_name": "",
        "same_pair": False,
        "mate_orientation": "",
        "read_match_bases": 0,
        "mate_match_bases": 0,
        "read_start": "",
        "read_end": "",
        "mate_start": "",
        "mate_end": "",
        "gap_bases": "",
        "insert_span_bases": "",
        "order_status": status,
        "pass": False,
    }


def format_paired_context_evidence(evidence: dict[str, int | bool | str]) -> dict[str, str]:
    return {
        "paired_context_mate_name": str(evidence.get("mate_name", "")),
        "paired_context_same_pair": str(bool(evidence.get("same_pair", False))).lower(),
        "paired_context_mate_orientation": str(evidence.get("mate_orientation", "")),
        "paired_context_read_match_bases": str(evidence.get("read_match_bases", 0)),
        "paired_context_mate_match_bases": str(evidence.get("mate_match_bases", 0)),
        "paired_context_read_start": str(evidence.get("read_start", "")),
        "paired_context_read_end": str(evidence.get("read_end", "")),
        "paired_context_mate_start": str(evidence.get("mate_start", "")),
        "paired_context_mate_end": str(evidence.get("mate_end", "")),
        "paired_context_gap_bases": str(evidence.get("gap_bases", "")),
        "paired_context_insert_span_bases": str(evidence.get("insert_span_bases", "")),
        "paired_context_order_status": str(evidence.get("order_status", "")),
        "paired_context_order_pass": str(bool(evidence.get("pass", False))).lower(),
    }


def pair_gap_support(
    read_context: dict[str, int | float | bool | str],
    paired_context: dict[str, int | bool | str],
    graph: dict[str, dict[str, int]],
    read_records: list[ReadRecord],
    args: argparse.Namespace,
) -> dict[str, int | float | bool | str]:
    candidate = str(read_context.get("sequence", ""))
    try:
        gap_start = int(paired_context.get("read_end", ""))
        gap_end = int(paired_context.get("mate_start", ""))
    except (TypeError, ValueError):
        return empty_pair_gap("missing_pair_gap")
    if not candidate:
        return empty_pair_gap("invalid_pair_gap")
    if gap_end <= gap_start:
        return {
            "gap_bases": 0,
            "support_k": args.pair_gap_support_k,
            "context_kmers": 0,
            "supported_kmers": 0,
            "support_fraction": 1.0,
            "spanning_read_count": 0,
            "spanning_reads": "overlap",
            "spanning_min_flank_bases": args.min_pair_gap_spanning_flank_bases,
            "bridging_pair_count": 0,
            "bridging_pairs": "overlap",
            "min_bridging_pair_count": args.min_pair_gap_bridging_pairs,
            "bridging_pair_pass": args.min_pair_gap_bridging_pairs == 0,
            "path_k": args.walk_k,
            "path_count": 0,
            "path_candidate_match_count": 0,
            "path_candidate_match": True,
            "path_min_edge_count": 0,
            "path_min_edge_count_required": args.min_pair_gap_path_edge_count,
            "path_unique_pass": args.min_pair_gap_path_edge_count == 0,
            "path_status": "overlap",
            "path_edge_count": 0,
            "path_min_edge_pair_count": 0,
            "path_min_edge_pair_count_required": args.min_pair_gap_path_edge_pairs,
            "path_low_edge_count": 0,
            "path_low_edges": "overlap",
            "path_low_run_count": 0,
            "path_max_low_run_edges": 0,
            "path_low_runs": "overlap",
            "path_low_run_spanning_min_flank_bases": args.min_pair_gap_low_run_spanning_flank_bases,
            "path_low_run_spanning_min_pair_count": 0,
            "path_low_run_spanning_min_pair_count_required": args.min_pair_gap_low_run_spanning_pairs,
            "path_low_run_spanning_pass": args.min_pair_gap_low_run_spanning_pairs == 0,
            "path_low_run_spanning_evidence": "overlap",
            "path_low_run_local_path_flank_bases": args.min_pair_gap_low_run_local_path_flank_bases,
            "path_low_run_local_path_max_path_count": 0,
            "path_low_run_local_path_min_candidate_match_count": 0,
            "path_low_run_local_path_pass": True,
            "path_low_run_local_path_evidence": "overlap",
            "path_low_run_pair_thread_min_flank_bases": args.min_pair_gap_low_run_pair_thread_flank_bases,
            "path_low_run_pair_thread_min_pair_count": 0,
            "path_low_run_pair_thread_min_pair_count_required": args.min_pair_gap_low_run_pair_thread_pairs,
            "path_low_run_pair_thread_pass": args.min_pair_gap_low_run_pair_thread_pairs == 0,
            "path_low_run_pair_thread_evidence": "overlap",
            "path_low_run_read_chain_min_overlap_bases": args.min_pair_gap_low_run_read_chain_overlap_bases,
            "path_low_run_read_chain_pair_count": 0,
            "path_low_run_read_chain_covered_bases": 0,
            "path_low_run_read_chain_span": "overlap",
            "path_low_run_read_chain_pass": args.min_pair_gap_low_run_read_chain_pairs == 0,
            "path_low_run_read_chain_evidence": "overlap",
            "path_edge_support_pass": args.min_pair_gap_path_edge_pairs == 0,
            "pass": True,
        }

    gap_bases = gap_end - gap_start
    context_kmers = pair_gap_context_kmers(candidate, gap_start, gap_end, args.pair_gap_support_k)
    read_kmers = build_read_kmer_set([record.seq for record in read_records], args.pair_gap_support_k)
    supported = sum(1 for kmer in context_kmers if canonical_kmer(kmer) in read_kmers)
    support_fraction = supported / len(context_kmers) if context_kmers else 1.0
    spanning_reads = pair_gap_spanning_reads(candidate, gap_start, gap_end, read_records, args)
    bridging_pairs = pair_gap_bridging_pairs(candidate, gap_start, gap_end, read_records, args)
    bridging_pair_pass = len(bridging_pairs) >= args.min_pair_gap_bridging_pairs
    gap_path = pair_gap_path_support(candidate, gap_start, gap_end, graph, args)
    path_edge_support = pair_gap_path_edge_support(
        candidate,
        gap_start,
        gap_end,
        graph,
        read_records,
        args,
    )
    pass_gap = (
        support_fraction >= args.min_pair_gap_read_support_fraction
        and len(spanning_reads) >= args.min_pair_gap_spanning_reads
    )
    if gap_bases == 0 and args.min_pair_gap_spanning_reads == 0:
        pass_gap = support_fraction >= args.min_pair_gap_read_support_fraction
    return {
        "gap_bases": gap_bases,
        "support_k": args.pair_gap_support_k,
        "context_kmers": len(context_kmers),
        "supported_kmers": supported,
        "support_fraction": support_fraction,
        "spanning_read_count": len(spanning_reads),
        "spanning_reads": ";".join(spanning_reads),
        "spanning_min_flank_bases": args.min_pair_gap_spanning_flank_bases,
        "bridging_pair_count": len(bridging_pairs),
        "bridging_pairs": ";".join(bridging_pairs),
        "min_bridging_pair_count": args.min_pair_gap_bridging_pairs,
        "bridging_pair_pass": bridging_pair_pass,
        "path_k": gap_path["k"],
        "path_count": gap_path["path_count"],
        "path_candidate_match_count": gap_path["candidate_match_count"],
        "path_candidate_match": gap_path["candidate_match"],
        "path_min_edge_count": gap_path["min_edge_count"],
        "path_min_edge_count_required": args.min_pair_gap_path_edge_count,
        "path_unique_pass": gap_path["pass"],
        "path_status": gap_path["status"],
        "path_edge_count": path_edge_support["edge_count"],
        "path_min_edge_pair_count": path_edge_support["min_edge_pair_count"],
        "path_min_edge_pair_count_required": args.min_pair_gap_path_edge_pairs,
        "path_low_edge_count": path_edge_support["low_edge_count"],
        "path_low_edges": path_edge_support["low_edges"],
        "path_low_run_count": path_edge_support["low_run_count"],
        "path_max_low_run_edges": path_edge_support["max_low_run_edges"],
        "path_low_runs": path_edge_support["low_runs"],
        "path_low_run_spanning_min_flank_bases": path_edge_support[
            "low_run_spanning_min_flank_bases"
        ],
        "path_low_run_spanning_min_pair_count": path_edge_support[
            "low_run_spanning_min_pair_count"
        ],
        "path_low_run_spanning_min_pair_count_required": args.min_pair_gap_low_run_spanning_pairs,
        "path_low_run_spanning_pass": path_edge_support["low_run_spanning_pass"],
        "path_low_run_spanning_evidence": path_edge_support["low_run_spanning_evidence"],
        "path_low_run_local_path_flank_bases": path_edge_support[
            "low_run_local_path_flank_bases"
        ],
        "path_low_run_local_path_max_path_count": path_edge_support[
            "low_run_local_path_max_path_count"
        ],
        "path_low_run_local_path_min_candidate_match_count": path_edge_support[
            "low_run_local_path_min_candidate_match_count"
        ],
        "path_low_run_local_path_pass": path_edge_support["low_run_local_path_pass"],
        "path_low_run_local_path_evidence": path_edge_support[
            "low_run_local_path_evidence"
        ],
        "path_low_run_pair_thread_min_flank_bases": path_edge_support[
            "low_run_pair_thread_min_flank_bases"
        ],
        "path_low_run_pair_thread_min_pair_count": path_edge_support[
            "low_run_pair_thread_min_pair_count"
        ],
        "path_low_run_pair_thread_min_pair_count_required": args.min_pair_gap_low_run_pair_thread_pairs,
        "path_low_run_pair_thread_pass": path_edge_support["low_run_pair_thread_pass"],
        "path_low_run_pair_thread_evidence": path_edge_support[
            "low_run_pair_thread_evidence"
        ],
        "path_low_run_read_chain_min_overlap_bases": path_edge_support[
            "low_run_read_chain_min_overlap_bases"
        ],
        "path_low_run_read_chain_pair_count": path_edge_support[
            "low_run_read_chain_pair_count"
        ],
        "path_low_run_read_chain_covered_bases": path_edge_support[
            "low_run_read_chain_covered_bases"
        ],
        "path_low_run_read_chain_span": path_edge_support[
            "low_run_read_chain_span"
        ],
        "path_low_run_read_chain_pass": path_edge_support["low_run_read_chain_pass"],
        "path_low_run_read_chain_evidence": path_edge_support[
            "low_run_read_chain_evidence"
        ],
        "path_edge_support_pass": path_edge_support["pass"],
        "pass": pass_gap,
    }


def empty_pair_gap(status: str) -> dict[str, int | float | bool | str]:
    return {
        "gap_bases": "",
        "support_k": "",
        "context_kmers": 0,
        "supported_kmers": 0,
        "support_fraction": 0.0,
        "spanning_read_count": 0,
        "spanning_reads": status,
        "spanning_min_flank_bases": "",
        "bridging_pair_count": 0,
        "bridging_pairs": "",
        "min_bridging_pair_count": "",
        "bridging_pair_pass": False,
        "path_k": "",
        "path_count": 0,
        "path_candidate_match_count": 0,
        "path_candidate_match": False,
        "path_min_edge_count": 0,
        "path_min_edge_count_required": "",
        "path_unique_pass": False,
        "path_status": status,
        "path_edge_count": 0,
        "path_min_edge_pair_count": 0,
        "path_min_edge_pair_count_required": "",
        "path_low_edge_count": 0,
        "path_low_edges": "",
        "path_low_run_count": 0,
        "path_max_low_run_edges": 0,
        "path_low_runs": "",
        "path_low_run_spanning_min_flank_bases": "",
        "path_low_run_spanning_min_pair_count": 0,
        "path_low_run_spanning_min_pair_count_required": "",
        "path_low_run_spanning_pass": False,
        "path_low_run_spanning_evidence": "",
        "path_low_run_local_path_flank_bases": "",
        "path_low_run_local_path_max_path_count": 0,
        "path_low_run_local_path_min_candidate_match_count": 0,
        "path_low_run_local_path_pass": False,
        "path_low_run_local_path_evidence": "",
        "path_low_run_pair_thread_min_flank_bases": "",
        "path_low_run_pair_thread_min_pair_count": 0,
        "path_low_run_pair_thread_min_pair_count_required": "",
        "path_low_run_pair_thread_pass": False,
        "path_low_run_pair_thread_evidence": "",
        "path_low_run_read_chain_min_overlap_bases": "",
        "path_low_run_read_chain_pair_count": 0,
        "path_low_run_read_chain_covered_bases": 0,
        "path_low_run_read_chain_span": "",
        "path_low_run_read_chain_pass": False,
        "path_low_run_read_chain_evidence": "",
        "path_edge_support_pass": False,
        "pass": False,
    }


def format_pair_gap_evidence(evidence: dict[str, int | float | bool | str]) -> dict[str, str]:
    return {
        "pair_gap_bases": str(evidence.get("gap_bases", "")),
        "pair_gap_support_k": str(evidence.get("support_k", "")),
        "pair_gap_context_kmers": str(evidence.get("context_kmers", 0)),
        "pair_gap_read_supported_kmers": str(evidence.get("supported_kmers", 0)),
        "pair_gap_read_support_fraction": format_float(
            float(evidence.get("support_fraction", 0.0))
        ),
        "pair_gap_spanning_read_count": str(evidence.get("spanning_read_count", 0)),
        "pair_gap_spanning_reads": str(evidence.get("spanning_reads", "")),
        "pair_gap_spanning_min_flank_bases": str(
            evidence.get("spanning_min_flank_bases", "")
        ),
        "pair_gap_support_pass": str(bool(evidence.get("pass", False))).lower(),
        "pair_gap_bridging_pair_count": str(evidence.get("bridging_pair_count", 0)),
        "pair_gap_bridging_pairs": str(evidence.get("bridging_pairs", "")),
        "pair_gap_min_bridging_pair_count": str(
            evidence.get("min_bridging_pair_count", "")
        ),
        "pair_gap_bridging_pair_support_pass": str(
            bool(evidence.get("bridging_pair_pass", False))
        ).lower(),
        "pair_gap_path_k": str(evidence.get("path_k", "")),
        "pair_gap_path_count": str(evidence.get("path_count", 0)),
        "pair_gap_path_candidate_match_count": str(
            evidence.get("path_candidate_match_count", 0)
        ),
        "pair_gap_path_candidate_match": str(
            bool(evidence.get("path_candidate_match", False))
        ).lower(),
        "pair_gap_path_min_edge_count": str(evidence.get("path_min_edge_count", 0)),
        "pair_gap_path_min_edge_count_required": str(
            evidence.get("path_min_edge_count_required", "")
        ),
        "pair_gap_path_unique_pass": str(
            bool(evidence.get("path_unique_pass", False))
        ).lower(),
        "pair_gap_path_status": str(evidence.get("path_status", "")),
        "pair_gap_path_edge_count": str(evidence.get("path_edge_count", 0)),
        "pair_gap_path_min_edge_pair_count": str(
            evidence.get("path_min_edge_pair_count", 0)
        ),
        "pair_gap_path_min_edge_pair_count_required": str(
            evidence.get("path_min_edge_pair_count_required", "")
        ),
        "pair_gap_path_low_edge_count": str(evidence.get("path_low_edge_count", 0)),
        "pair_gap_path_low_edges": str(evidence.get("path_low_edges", "")),
        "pair_gap_path_low_run_count": str(evidence.get("path_low_run_count", 0)),
        "pair_gap_path_max_low_run_edges": str(
            evidence.get("path_max_low_run_edges", 0)
        ),
        "pair_gap_path_low_runs": str(evidence.get("path_low_runs", "")),
        "pair_gap_path_low_run_spanning_min_flank_bases": str(
            evidence.get("path_low_run_spanning_min_flank_bases", "")
        ),
        "pair_gap_path_low_run_spanning_min_pair_count": str(
            evidence.get("path_low_run_spanning_min_pair_count", 0)
        ),
        "pair_gap_path_low_run_spanning_min_pair_count_required": str(
            evidence.get("path_low_run_spanning_min_pair_count_required", "")
        ),
        "pair_gap_path_low_run_spanning_pass": str(
            bool(evidence.get("path_low_run_spanning_pass", False))
        ).lower(),
        "pair_gap_path_low_run_spanning_evidence": str(
            evidence.get("path_low_run_spanning_evidence", "")
        ),
        "pair_gap_path_low_run_local_path_flank_bases": str(
            evidence.get("path_low_run_local_path_flank_bases", "")
        ),
        "pair_gap_path_low_run_local_path_max_path_count": str(
            evidence.get("path_low_run_local_path_max_path_count", 0)
        ),
        "pair_gap_path_low_run_local_path_min_candidate_match_count": str(
            evidence.get("path_low_run_local_path_min_candidate_match_count", 0)
        ),
        "pair_gap_path_low_run_local_path_pass": str(
            bool(evidence.get("path_low_run_local_path_pass", False))
        ).lower(),
        "pair_gap_path_low_run_local_path_evidence": str(
            evidence.get("path_low_run_local_path_evidence", "")
        ),
        "pair_gap_path_low_run_pair_thread_min_flank_bases": str(
            evidence.get("path_low_run_pair_thread_min_flank_bases", "")
        ),
        "pair_gap_path_low_run_pair_thread_min_pair_count": str(
            evidence.get("path_low_run_pair_thread_min_pair_count", 0)
        ),
        "pair_gap_path_low_run_pair_thread_min_pair_count_required": str(
            evidence.get("path_low_run_pair_thread_min_pair_count_required", "")
        ),
        "pair_gap_path_low_run_pair_thread_pass": str(
            bool(evidence.get("path_low_run_pair_thread_pass", False))
        ).lower(),
        "pair_gap_path_low_run_pair_thread_evidence": str(
            evidence.get("path_low_run_pair_thread_evidence", "")
        ),
        "pair_gap_path_low_run_read_chain_min_overlap_bases": str(
            evidence.get("path_low_run_read_chain_min_overlap_bases", "")
        ),
        "pair_gap_path_low_run_read_chain_pair_count": str(
            evidence.get("path_low_run_read_chain_pair_count", 0)
        ),
        "pair_gap_path_low_run_read_chain_covered_bases": str(
            evidence.get("path_low_run_read_chain_covered_bases", 0)
        ),
        "pair_gap_path_low_run_read_chain_span": str(
            evidence.get("path_low_run_read_chain_span", "")
        ),
        "pair_gap_path_low_run_read_chain_pass": str(
            bool(evidence.get("path_low_run_read_chain_pass", False))
        ).lower(),
        "pair_gap_path_low_run_read_chain_evidence": str(
            evidence.get("path_low_run_read_chain_evidence", "")
        ),
        "pair_gap_path_edge_support_pass": str(
            bool(evidence.get("path_edge_support_pass", False))
        ).lower(),
    }


def pair_gap_path_support(
    candidate: str,
    gap_start: int,
    gap_end: int,
    graph: dict[str, dict[str, int]],
    args: argparse.Namespace,
) -> dict[str, int | bool | str]:
    k = args.walk_k
    if gap_start < k or gap_end + k > len(candidate):
        return {
            "k": k,
            "path_count": 0,
            "candidate_match_count": 0,
            "candidate_match": False,
            "min_edge_count": 0,
            "pass": False,
            "status": "flanks_too_short",
        }
    start = candidate[gap_start - k : gap_start]
    target = candidate[gap_end : gap_end + k]
    expected = candidate[gap_start - k : gap_end + k]
    expected_extension = gap_end - (gap_start - k)
    paths = find_local_walk_candidates(
        graph,
        start,
        target,
        expected_extension + args.max_pair_gap_path_extra_bases,
        args.max_pair_gap_path_states,
        args.max_pair_gap_path_paths,
        args.max_node_visits,
    )
    unique_paths = unique_walk_paths(paths)
    candidate_matches = [path for path in unique_paths if path.sequence == expected]
    min_edge_count = max((path.min_edge_count for path in candidate_matches), default=0)
    candidate_match = bool(candidate_matches)
    unique_candidate = len(unique_paths) == 1 and len(candidate_matches) == 1
    passed = (
        unique_candidate
        and min_edge_count >= args.min_pair_gap_path_edge_count
    )
    if passed:
        status = "unique_candidate_path"
    elif unique_candidate:
        status = "unique_candidate_path_low_support"
    elif candidate_match:
        status = "candidate_path_ambiguous"
    elif unique_paths:
        status = "candidate_path_missing"
    else:
        status = "no_gap_path"
    return {
        "k": k,
        "path_count": len(unique_paths),
        "candidate_match_count": len(candidate_matches),
        "candidate_match": candidate_match,
        "min_edge_count": min_edge_count,
        "pass": passed,
        "status": status,
    }


def pair_gap_path_edge_support(
    candidate: str,
    gap_start: int,
    gap_end: int,
    graph: dict[str, dict[str, int]],
    read_records: list[ReadRecord],
    args: argparse.Namespace,
) -> dict[str, int | bool | str]:
    k = args.walk_k
    if gap_start < k or gap_end + k > len(candidate):
        return empty_pair_gap_edge_support("flanks_too_short")
    sequence = candidate[gap_start - k : gap_end + k]
    edges = [
        (gap_start - k + offset, sequence[offset : offset + k], sequence[offset + 1 : offset + k + 1])
        for offset in range(0, len(sequence) - k)
    ]
    if not edges:
        return empty_pair_gap_edge_support("no_gap_edges")

    support: dict[tuple[str, str], set[str]] = {
        (left, right): set()
        for _offset, left, right in edges
    }
    wanted = set(support)
    for record in read_records:
        for oriented in oriented_read_sequences(record.seq.upper(), scan_revcomp=not args.no_scan_revcomp):
            if len(oriented) < k + 1:
                continue
            for offset in range(0, len(oriented) - k):
                edge = (oriented[offset : offset + k], oriented[offset + 1 : offset + k + 1])
                if edge in wanted:
                    support[edge].add(record.name)

    min_pair_count = min(
        (len({pair_base(name) for name in support[(left, right)]}) for _offset, left, right in edges),
        default=0,
    )
    edge_infos: list[dict[str, int | str | list[str]]] = []
    low_edges: list[str] = []
    for offset, left, right in edges:
        names = sorted(support[(left, right)])
        pair_names = sorted({pair_base(name) for name in names})
        pair_count = len(pair_names)
        edge_infos.append(
            {
                "offset": offset,
                "left": left,
                "right": right,
                "read_count": len(names),
                "pair_count": pair_count,
                "pairs": pair_names,
            }
        )
        if pair_count >= args.min_pair_gap_path_edge_pairs:
            continue
        if len(low_edges) < args.max_pair_gap_path_low_edge_report:
            low_edges.append(
                ":".join(
                    [
                        str(offset),
                        f"{left}>{right[-1]}",
                        f"reads={len(names)}",
                        f"pairs={len(pair_names)}",
                        ",".join(pair_names),
                    ]
                )
            )

    low_edge_count = sum(
        1 for edge in edge_infos if int(edge["pair_count"]) < args.min_pair_gap_path_edge_pairs
    )
    low_runs = pair_gap_low_edge_runs(edge_infos, args)
    low_run_spanning = pair_gap_low_run_spanning_support(
        candidate,
        low_runs,
        read_records,
        args,
    )
    low_run_local_path = pair_gap_low_run_local_path_support(
        candidate,
        low_runs,
        graph,
        args,
    )
    low_run_pair_thread = pair_gap_low_run_pair_thread_support(
        candidate,
        low_runs,
        read_records,
        args,
    )
    low_run_read_chain = pair_gap_low_run_read_chain_support(
        candidate,
        low_runs,
        read_records,
        args,
    )
    return {
        "edge_count": len(edges),
        "min_edge_pair_count": min_pair_count,
        "low_edge_count": low_edge_count,
        "low_edges": ";".join(low_edges),
        "low_run_count": len(low_runs),
        "max_low_run_edges": max((int(run["edge_count"]) for run in low_runs), default=0),
        "low_runs": format_pair_gap_low_edge_runs(low_runs, args),
        "low_run_spanning_min_flank_bases": args.min_pair_gap_low_run_spanning_flank_bases,
        "low_run_spanning_min_pair_count": low_run_spanning["min_pair_count"],
        "low_run_spanning_pass": low_run_spanning["pass"],
        "low_run_spanning_evidence": low_run_spanning["evidence"],
        "low_run_local_path_flank_bases": args.min_pair_gap_low_run_local_path_flank_bases,
        "low_run_local_path_max_path_count": low_run_local_path["max_path_count"],
        "low_run_local_path_min_candidate_match_count": low_run_local_path[
            "min_candidate_match_count"
        ],
        "low_run_local_path_pass": low_run_local_path["pass"],
        "low_run_local_path_evidence": low_run_local_path["evidence"],
        "low_run_pair_thread_min_flank_bases": args.min_pair_gap_low_run_pair_thread_flank_bases,
        "low_run_pair_thread_min_pair_count": low_run_pair_thread["min_pair_count"],
        "low_run_pair_thread_pass": low_run_pair_thread["pass"],
        "low_run_pair_thread_evidence": low_run_pair_thread["evidence"],
        "low_run_read_chain_min_overlap_bases": args.min_pair_gap_low_run_read_chain_overlap_bases,
        "low_run_read_chain_pair_count": low_run_read_chain["pair_count"],
        "low_run_read_chain_covered_bases": low_run_read_chain["covered_bases"],
        "low_run_read_chain_span": low_run_read_chain["span"],
        "low_run_read_chain_pass": low_run_read_chain["pass"],
        "low_run_read_chain_evidence": low_run_read_chain["evidence"],
        "pass": low_edge_count == 0,
    }


def empty_pair_gap_edge_support(status: str) -> dict[str, int | bool | str]:
    return {
        "edge_count": 0,
        "min_edge_pair_count": 0,
        "low_edge_count": 0,
        "low_edges": status,
        "low_run_count": 0,
        "max_low_run_edges": 0,
        "low_runs": status,
        "low_run_spanning_min_flank_bases": "",
        "low_run_spanning_min_pair_count": 0,
        "low_run_spanning_pass": False,
        "low_run_spanning_evidence": status,
        "low_run_local_path_flank_bases": "",
        "low_run_local_path_max_path_count": 0,
        "low_run_local_path_min_candidate_match_count": 0,
        "low_run_local_path_pass": False,
        "low_run_local_path_evidence": status,
        "low_run_pair_thread_min_flank_bases": "",
        "low_run_pair_thread_min_pair_count": 0,
        "low_run_pair_thread_pass": False,
        "low_run_pair_thread_evidence": status,
        "low_run_read_chain_min_overlap_bases": "",
        "low_run_read_chain_pair_count": 0,
        "low_run_read_chain_covered_bases": 0,
        "low_run_read_chain_span": status,
        "low_run_read_chain_pass": False,
        "low_run_read_chain_evidence": status,
        "pass": False,
    }


def pair_gap_low_edge_runs(
    edge_infos: list[dict[str, int | str | list[str]]],
    args: argparse.Namespace,
) -> list[dict[str, int | str]]:
    runs: list[dict[str, int | str]] = []
    active: list[dict[str, int | str | list[str]]] = []
    for edge in edge_infos:
        if int(edge["pair_count"]) < args.min_pair_gap_path_edge_pairs:
            active.append(edge)
            continue
        if active:
            runs.append(summarize_low_edge_run(active))
            active = []
    if active:
        runs.append(summarize_low_edge_run(active))
    return runs


def summarize_low_edge_run(
    edges: list[dict[str, int | str | list[str]]],
) -> dict[str, int | str]:
    pair_names = sorted(
        {
            pair
            for edge in edges
            for pair in edge["pairs"]
        }
    )
    return {
        "start": int(edges[0]["offset"]),
        "end": int(edges[-1]["offset"]),
        "edge_count": len(edges),
        "min_pair_count": min(int(edge["pair_count"]) for edge in edges),
        "pairs": ",".join(pair_names),
    }


def format_pair_gap_low_edge_runs(
    runs: list[dict[str, int | str]],
    args: argparse.Namespace,
) -> str:
    out: list[str] = []
    for run in runs[: args.max_pair_gap_path_low_edge_report]:
        out.append(
            ":".join(
                [
                    f"{run['start']}-{run['end']}",
                    f"edges={run['edge_count']}",
                    f"min_pairs={run['min_pair_count']}",
                    str(run["pairs"]),
                ]
            )
        )
    return ";".join(out)


def pair_gap_low_run_spanning_support(
    candidate: str,
    runs: list[dict[str, int | str]],
    read_records: list[ReadRecord],
    args: argparse.Namespace,
) -> dict[str, int | bool | str]:
    if not runs:
        return {
            "min_pair_count": 0,
            "pass": True,
            "evidence": "",
        }
    flank = args.min_pair_gap_low_run_spanning_flank_bases
    evidence: list[str] = []
    pair_counts: list[int] = []
    for run in runs:
        island_start = int(run["start"])
        island_end = int(run["end"]) + args.walk_k + 1
        span_start = max(0, island_start - flank)
        span_end = min(len(candidate), island_end + flank)
        required = candidate[span_start:span_end]
        hits: list[str] = []
        if required:
            for record in read_records:
                for oriented in oriented_read_sequences(
                    record.seq.upper(),
                    scan_revcomp=not args.no_scan_revcomp,
                ):
                    if required in oriented:
                        hits.append(record.name)
                        break
        pair_names = sorted({pair_base(name) for name in hits})
        pair_counts.append(len(pair_names))
        if len(evidence) < args.max_pair_gap_path_low_edge_report:
            evidence.append(
                ":".join(
                    [
                        f"{run['start']}-{run['end']}",
                        f"span={span_start}-{span_end}",
                        f"len={len(required)}",
                        f"reads={len(hits)}",
                        f"pairs={len(pair_names)}",
                        ",".join(pair_names),
                    ]
                )
            )
    min_pair_count = min(pair_counts, default=0)
    return {
        "min_pair_count": min_pair_count,
        "pass": all(
            count >= args.min_pair_gap_low_run_spanning_pairs for count in pair_counts
        ),
        "evidence": ";".join(evidence),
    }


def pair_gap_low_run_local_path_support(
    candidate: str,
    runs: list[dict[str, int | str]],
    graph: dict[str, dict[str, int]],
    args: argparse.Namespace,
) -> dict[str, int | bool | str]:
    if not runs:
        return {
            "max_path_count": 0,
            "min_candidate_match_count": 0,
            "pass": True,
            "evidence": "",
        }
    k = args.walk_k
    flank = args.min_pair_gap_low_run_local_path_flank_bases
    evidence: list[str] = []
    path_counts: list[int] = []
    candidate_match_counts: list[int] = []
    pass_flags: list[bool] = []
    for run in runs:
        island_start = int(run["start"])
        island_end = int(run["end"]) + k + 1
        span_start = max(0, island_start - flank)
        span_end = min(len(candidate), island_end + flank)
        expected = candidate[span_start:span_end]
        if len(expected) <= k:
            path_count = 0
            candidate_match_count = 0
            min_edge_count = 0
            state_limit = False
            status = "flanks_too_short"
            passed = False
        else:
            start = expected[:k]
            target = expected[-k:]
            paths = find_local_walk_candidates(
                graph,
                start,
                target,
                len(expected) - k + args.max_pair_gap_path_extra_bases,
                args.max_pair_gap_path_states,
                args.max_pair_gap_path_paths,
                args.max_node_visits,
                min_extension=len(expected) - k,
            )
            unique_paths = unique_walk_paths(paths)
            candidate_matches = [path for path in unique_paths if path.sequence == expected]
            path_count = len(unique_paths)
            candidate_match_count = len(candidate_matches)
            min_edge_count = max((path.min_edge_count for path in candidate_matches), default=0)
            state_limit = any(path.state_limit_hit for path in paths)
            passed = path_count == 1 and candidate_match_count == 1 and not state_limit
            if passed:
                status = "unique_candidate_local_path"
            elif candidate_match_count:
                status = "candidate_local_path_ambiguous"
            elif path_count:
                status = "candidate_local_path_missing"
            elif state_limit:
                status = "state_limit"
            else:
                status = "no_local_path"
        path_counts.append(path_count)
        candidate_match_counts.append(candidate_match_count)
        pass_flags.append(passed)
        if len(evidence) < args.max_pair_gap_path_low_edge_report:
            evidence.append(
                ":".join(
                    [
                        f"{run['start']}-{run['end']}",
                        f"span={span_start}-{span_end}",
                        f"paths={path_count}",
                        f"candidate_matches={candidate_match_count}",
                        f"min_edge={min_edge_count}",
                        f"state_limit={str(state_limit).lower()}",
                        status,
                    ]
                )
            )
    return {
        "max_path_count": max(path_counts, default=0),
        "min_candidate_match_count": min(candidate_match_counts, default=0),
        "pass": all(pass_flags),
        "evidence": ";".join(evidence),
    }


def pair_gap_low_run_pair_thread_support(
    candidate: str,
    runs: list[dict[str, int | str]],
    read_records: list[ReadRecord],
    args: argparse.Namespace,
) -> dict[str, int | bool | str]:
    if not runs:
        return {
            "min_pair_count": 0,
            "pass": True,
            "evidence": "",
        }
    placements = seeded_read_placements_by_pair(candidate, read_records, args)
    flank = args.min_pair_gap_low_run_pair_thread_flank_bases
    evidence: list[str] = []
    pair_counts: list[int] = []
    for run in runs:
        island_start = int(run["start"])
        island_end = int(run["end"]) + args.walk_k + 1
        span_start = max(0, island_start - flank)
        span_end = min(len(candidate), island_end + flank)
        threaded: list[str] = []
        for pair_name, pair_placements in sorted(placements.items()):
            left = [
                (name, placement)
                for name, placement in pair_placements
                if placement_covers(placement, span_start, island_start)
            ]
            right = [
                (name, placement)
                for name, placement in pair_placements
                if placement_reaches(placement, span_end)
            ]
            pair_threads: list[tuple[str, ReadPlacement, str, ReadPlacement]] = []
            for left_name, left_placement in left:
                for right_name, right_placement in right:
                    if left_name == right_name:
                        continue
                    pair_threads.append(
                        (left_name, left_placement, right_name, right_placement)
                    )
            if not pair_threads:
                continue
            left_name, left_placement, right_name, right_placement = min(
                pair_threads,
                key=lambda item: (
                    max(0, item[3].candidate_start - item[1].candidate_end),
                    item[0],
                    item[2],
                ),
            )
            gap_between = max(0, right_placement.candidate_start - left_placement.candidate_end)
            threaded.append(
                ":".join(
                    [
                        pair_name,
                        left_name,
                        str(left_placement.candidate_start),
                        str(left_placement.candidate_end),
                        left_placement.orientation,
                        right_name,
                        str(right_placement.candidate_start),
                        str(right_placement.candidate_end),
                        right_placement.orientation,
                        str(gap_between),
                    ]
                )
            )
        pair_counts.append(len(threaded))
        if len(evidence) < args.max_pair_gap_path_low_edge_report:
            evidence.append(
                ":".join(
                    [
                        f"{run['start']}-{run['end']}",
                        f"span={span_start}-{span_end}",
                        f"pairs={len(threaded)}",
                        ",".join(threaded),
                    ]
                )
            )
    min_pair_count = min(pair_counts, default=0)
    return {
        "min_pair_count": min_pair_count,
        "pass": all(
            count >= args.min_pair_gap_low_run_pair_thread_pairs for count in pair_counts
        ),
        "evidence": ";".join(evidence),
    }


def pair_gap_low_run_read_chain_support(
    candidate: str,
    runs: list[dict[str, int | str]],
    read_records: list[ReadRecord],
    args: argparse.Namespace,
) -> dict[str, int | bool | str]:
    if not runs:
        return {
            "pair_count": 0,
            "covered_bases": 0,
            "span": "",
            "pass": True,
            "evidence": "",
        }
    flank = args.min_pair_gap_low_run_spanning_flank_bases
    target_start = min(max(0, int(run["start"]) - flank) for run in runs)
    target_end = max(
        min(len(candidate), int(run["end"]) + args.walk_k + 1 + flank)
        for run in runs
    )
    placements = pair_gap_low_run_spanning_read_placements(
        candidate,
        runs,
        read_records,
        args,
    )
    best_chain = best_read_overlap_chain(
        placements,
        target_start,
        target_end,
        args.min_pair_gap_low_run_read_chain_overlap_bases,
    )
    if best_chain:
        chain_start = min(placement.candidate_start for _name, placement in best_chain)
        chain_end = max(placement.candidate_end for _name, placement in best_chain)
        pair_count = len({pair_base(name) for name, _placement in best_chain})
        covered_bases = max(0, min(chain_end, target_end) - max(chain_start, target_start))
        min_overlap = min_read_chain_overlap(best_chain)
        evidence_reads = ",".join(
            f"{name}@{placement.candidate_start}-{placement.candidate_end}:{placement.orientation}"
            for name, placement in best_chain
        )
        evidence = ":".join(
            [
                f"target={target_start}-{target_end}",
                f"chain={chain_start}-{chain_end}",
                f"reads={len(best_chain)}",
                f"pairs={pair_count}",
                f"min_overlap={min_overlap}",
                evidence_reads,
            ]
        )
    else:
        chain_start = 0
        chain_end = 0
        pair_count = 0
        covered_bases = 0
        evidence = f"target={target_start}-{target_end}:chain=none:reads=0:pairs=0"
    target_covered = best_chain and chain_start <= target_start and chain_end >= target_end
    passed = (
        bool(target_covered)
        and pair_count >= args.min_pair_gap_low_run_read_chain_pairs
    )
    return {
        "pair_count": pair_count,
        "covered_bases": covered_bases,
        "span": f"{chain_start}-{chain_end}" if best_chain else "",
        "pass": passed,
        "evidence": evidence,
    }


def pair_gap_low_run_spanning_read_placements(
    candidate: str,
    runs: list[dict[str, int | str]],
    read_records: list[ReadRecord],
    args: argparse.Namespace,
) -> list[tuple[str, ReadPlacement]]:
    flank = args.min_pair_gap_low_run_spanning_flank_bases
    index = candidate_kmer_index(candidate, args.pair_gap_placement_k)
    placements: dict[str, ReadPlacement] = {}
    for run in runs:
        island_start = int(run["start"])
        island_end = int(run["end"]) + args.walk_k + 1
        span_start = max(0, island_start - flank)
        span_end = min(len(candidate), island_end + flank)
        required = candidate[span_start:span_end]
        if not required:
            continue
        for record in read_records:
            if not read_contains_required(
                record.seq.upper(),
                required,
                scan_revcomp=not args.no_scan_revcomp,
            ):
                continue
            placement = best_seeded_read_placement(
                candidate,
                record.seq.upper(),
                index,
                args.pair_gap_placement_k,
            )
            if placement.match_bases < args.min_pair_gap_placement_match_bases:
                continue
            previous = placements.get(record.name)
            if previous is None or placement.match_bases > previous.match_bases:
                placements[record.name] = placement
    return sorted(
        placements.items(),
        key=lambda item: (
            item[1].candidate_start,
            -item[1].candidate_end,
            item[0],
        ),
    )


def read_contains_required(read: str, required: str, scan_revcomp: bool) -> bool:
    for oriented in oriented_read_sequences(read, scan_revcomp=scan_revcomp):
        if required in oriented:
            return True
    return False


def best_read_overlap_chain(
    placements: list[tuple[str, ReadPlacement]],
    target_start: int,
    target_end: int,
    min_overlap: int,
) -> list[tuple[str, ReadPlacement]]:
    best: list[tuple[str, ReadPlacement]] = []
    for index, first in enumerate(placements):
        chain = [first]
        chain_end = first[1].candidate_end
        for item in placements[index + 1 :]:
            _name, placement = item
            if placement.candidate_start > chain_end - min_overlap:
                continue
            if placement.candidate_end <= chain_end:
                continue
            chain.append(item)
            chain_end = placement.candidate_end
            if chain[0][1].candidate_start <= target_start and chain_end >= target_end:
                break
        if read_chain_sort_key(chain, target_start, target_end) > read_chain_sort_key(
            best,
            target_start,
            target_end,
        ):
            best = chain
    return best


def read_chain_sort_key(
    chain: list[tuple[str, ReadPlacement]],
    target_start: int,
    target_end: int,
) -> tuple[int, int, int, int]:
    if not chain:
        return (0, 0, 0, 0)
    chain_start = min(placement.candidate_start for _name, placement in chain)
    chain_end = max(placement.candidate_end for _name, placement in chain)
    target_covered = int(chain_start <= target_start and chain_end >= target_end)
    covered_bases = max(0, min(chain_end, target_end) - max(chain_start, target_start))
    pair_count = len({pair_base(name) for name, _placement in chain})
    return (target_covered, covered_bases, pair_count, chain_end - chain_start)


def min_read_chain_overlap(chain: list[tuple[str, ReadPlacement]]) -> int:
    if len(chain) < 2:
        return 0
    overlaps: list[int] = []
    previous_end = chain[0][1].candidate_end
    for _name, placement in chain[1:]:
        overlaps.append(max(0, previous_end - placement.candidate_start))
        previous_end = max(previous_end, placement.candidate_end)
    return min(overlaps, default=0)


def seeded_read_placements_by_pair(
    candidate: str,
    read_records: list[ReadRecord],
    args: argparse.Namespace,
) -> dict[str, list[tuple[str, ReadPlacement]]]:
    placements: dict[str, list[tuple[str, ReadPlacement]]] = {}
    index = candidate_kmer_index(candidate, args.pair_gap_placement_k)
    for record in read_records:
        placement = best_seeded_read_placement(
            candidate,
            record.seq.upper(),
            index,
            args.pair_gap_placement_k,
        )
        if placement.match_bases < args.min_pair_gap_placement_match_bases:
            continue
        placements.setdefault(pair_base(record.name), []).append((record.name, placement))
    return placements


def placement_covers(placement: ReadPlacement, start: int, end: int) -> bool:
    return placement.candidate_start <= start and placement.candidate_end >= end


def placement_reaches(placement: ReadPlacement, point: int) -> bool:
    return placement.candidate_start <= point and placement.candidate_end >= point


def oriented_read_sequences(read: str, scan_revcomp: bool) -> list[str]:
    if scan_revcomp:
        return [read, reverse_complement(read)]
    return [read]


def unique_walk_paths(paths: list[WalkPath]) -> list[WalkPath]:
    best_by_sequence: dict[str, WalkPath] = {}
    for path in paths:
        previous = best_by_sequence.get(path.sequence)
        if previous is None or (
            -path.min_edge_count,
            len(path.sequence),
            path.states_visited,
            path.sequence,
        ) < (
            -previous.min_edge_count,
            len(previous.sequence),
            previous.states_visited,
            previous.sequence,
        ):
            best_by_sequence[path.sequence] = path
    return sorted(
        best_by_sequence.values(),
        key=lambda path: (
            -path.min_edge_count,
            len(path.sequence),
            path.states_visited,
            path.sequence,
        ),
    )


def pair_gap_context_kmers(candidate: str, gap_start: int, gap_end: int, k: int) -> list[str]:
    if k <= 0:
        return []
    starts = range(max(0, gap_start - k + 1), min(gap_end, len(candidate) - k + 1))
    return [
        candidate[start : start + k]
        for start in starts
        if start + k <= len(candidate)
        and start < gap_end
        and start + k > gap_start
    ]


def pair_gap_spanning_reads(
    candidate: str,
    gap_start: int,
    gap_end: int,
    read_records: list[ReadRecord],
    args: argparse.Namespace,
) -> list[str]:
    flank = args.min_pair_gap_spanning_flank_bases
    if gap_start < flank or gap_end + flank > len(candidate):
        return []
    required = candidate[gap_start - flank : gap_end + flank]
    if not required:
        return []
    hits: list[str] = []
    for record in read_records:
        sequence = record.seq.upper()
        if required in sequence:
            hits.append(f"{record.name}:+")
            continue
        if required in reverse_complement(sequence):
            hits.append(f"{record.name}:-")
    return hits


def pair_gap_bridging_pairs(
    candidate: str,
    gap_start: int,
    gap_end: int,
    read_records: list[ReadRecord],
    args: argparse.Namespace,
) -> list[str]:
    placements: dict[str, ReadPlacement] = {}
    index = candidate_kmer_index(candidate, args.pair_gap_placement_k)
    for record in read_records:
        placement = best_seeded_read_placement(
            candidate,
            record.seq.upper(),
            index,
            args.pair_gap_placement_k,
        )
        if placement.match_bases >= args.min_pair_gap_placement_match_bases:
            placements[record.name] = placement

    by_pair: dict[str, list[tuple[str, ReadPlacement]]] = {}
    for name, placement in placements.items():
        by_pair.setdefault(pair_base(name), []).append((name, placement))

    out: list[str] = []
    for pair_name, pair_placements in sorted(by_pair.items()):
        if len(pair_placements) < 2:
            continue
        left = [
            (name, placement)
            for name, placement in pair_placements
            if placement.candidate_start <= gap_start
        ]
        right = [
            (name, placement)
            for name, placement in pair_placements
            if placement.candidate_end >= gap_end
        ]
        if not left or not right:
            continue
        left_name, left_placement = max(left, key=lambda item: item[1].candidate_end)
        right_name, right_placement = min(right, key=lambda item: item[1].candidate_start)
        gap_between = max(0, right_placement.candidate_start - left_placement.candidate_end)
        out.append(
            ":".join(
                [
                    pair_name,
                    left_name,
                    str(left_placement.candidate_start),
                    str(left_placement.candidate_end),
                    left_placement.orientation,
                    right_name,
                    str(right_placement.candidate_start),
                    str(right_placement.candidate_end),
                    right_placement.orientation,
                    str(gap_between),
                ]
            )
        )
    return out


def candidate_kmer_index(candidate: str, k: int) -> dict[str, list[int]]:
    index: dict[str, list[int]] = {}
    if k <= 0:
        return index
    for offset in range(0, len(candidate) - k + 1):
        index.setdefault(candidate[offset : offset + k], []).append(offset)
    return index


def best_seeded_read_placement(
    candidate: str,
    read: str,
    index: dict[str, list[int]],
    k: int,
) -> ReadPlacement:
    best = ReadPlacement("", 0, 0, 0, 0, 0)
    for orientation, sequence in [("+", read), ("-", reverse_complement(read))]:
        seen: set[tuple[int, int, int, int]] = set()
        if len(sequence) < k:
            continue
        for read_offset in range(0, len(sequence) - k + 1):
            for candidate_offset in index.get(sequence[read_offset : read_offset + k], []):
                read_start = read_offset
                candidate_start = candidate_offset
                while (
                    read_start > 0
                    and candidate_start > 0
                    and sequence[read_start - 1] == candidate[candidate_start - 1]
                ):
                    read_start -= 1
                    candidate_start -= 1
                read_end = read_offset + k
                candidate_end = candidate_offset + k
                while (
                    read_end < len(sequence)
                    and candidate_end < len(candidate)
                    and sequence[read_end] == candidate[candidate_end]
                ):
                    read_end += 1
                    candidate_end += 1
                key = (read_start, read_end, candidate_start, candidate_end)
                if key in seen:
                    continue
                seen.add(key)
                match_bases = candidate_end - candidate_start
                if match_bases > best.match_bases:
                    best = ReadPlacement(
                        orientation=orientation,
                        read_start=read_start,
                        read_end=read_end,
                        candidate_start=candidate_start,
                        candidate_end=candidate_end,
                        match_bases=match_bases,
                    )
    return best


def first_read_record(read_records: list[ReadRecord], name: str) -> ReadRecord | None:
    for record in read_records:
        if record.name == name:
            return record
    return None


def paired_mate_record(
    row: dict[str, str],
    context_read_name: str,
    read_records: list[ReadRecord],
) -> ReadRecord | None:
    context_base = pair_base(context_read_name)
    mate_names = split_values(row.get("mate_read_names", ""))
    for name in mate_names:
        for record in read_records:
            if record.name == name and pair_base(record.name) == context_base:
                return record
    for record in read_records:
        if record.name != context_read_name and pair_base(record.name) == context_base:
            return record
    for name in mate_names:
        record = first_read_record(read_records, name)
        if record is not None:
            return record
    return None


def pair_base(name: str) -> str:
    if name.endswith("/1") or name.endswith("/2"):
        return name[:-2]
    return name


def best_read_placement(
    candidate: str,
    oriented_reads: list[tuple[str, str]],
) -> ReadPlacement:
    best = ReadPlacement("", 0, 0, 0, 0, 0)
    for orientation, read in oriented_reads:
        placement = best_oriented_read_placement(candidate, read, orientation)
        if placement.match_bases > best.match_bases:
            best = placement
    return best


def best_oriented_read_placement(candidate: str, read: str, orientation: str) -> ReadPlacement:
    best = ReadPlacement(orientation, 0, 0, 0, 0, 0)
    for read_start in range(len(read)):
        for candidate_start in range(len(candidate)):
            match = 0
            while (
                read_start + match < len(read)
                and candidate_start + match < len(candidate)
                and read[read_start + match] == candidate[candidate_start + match]
            ):
                match += 1
            if match > best.match_bases:
                best = ReadPlacement(
                    orientation=orientation,
                    read_start=read_start,
                    read_end=read_start + match,
                    candidate_start=candidate_start,
                    candidate_end=candidate_start + match,
                    match_bases=match,
                )
    return best


def matching_prefix_bases(left: str, right: str) -> int:
    count = 0
    for left_base, right_base in zip(left, right):
        if left_base != right_base:
            break
        count += 1
    return count


def junction_context_kmers(sequence: str, boundary_end: int, k: int) -> list[str]:
    if k <= 0:
        return []
    starts = range(max(0, boundary_end - k + 1), boundary_end)
    return [
        sequence[start : start + k]
        for start in starts
        if start + k <= len(sequence)
        and start < boundary_end
        and start + k > boundary_end
    ]


def dedupe_path_candidates(
    candidates: list[tuple[WalkPath, str, TargetSeed, CarrierMatch]],
) -> list[tuple[WalkPath, str, TargetSeed, CarrierMatch]]:
    best_by_sequence: dict[str, tuple[WalkPath, str, TargetSeed, CarrierMatch]] = {}
    for candidate in candidates:
        path, boundary, target, match = candidate
        key = f"{path.sequence}\t{target.orientation}\t{target.offset}"
        previous = best_by_sequence.get(key)
        if previous is None or path_sort_key(candidate) < path_sort_key(previous):
            best_by_sequence[key] = (path, boundary, target, match)
    return sorted(best_by_sequence.values(), key=path_sort_key)


def best_path_candidate(
    candidates: list[tuple[WalkPath, str, TargetSeed, CarrierMatch]],
) -> tuple[WalkPath, str, TargetSeed, CarrierMatch] | None:
    if not candidates:
        return None
    return min(candidates, key=path_sort_key)


def unique_maximal_candidate_extensions(
    candidates: list[tuple[WalkPath, str, TargetSeed, CarrierMatch]],
    k: int,
) -> set[str]:
    extensions = {
        candidate_extension_sequence(path, target, k)
        for path, _boundary, target, _match in candidates
    }
    return {
        extension
        for extension in extensions
        if not any(
            extension != other and extension in other
            for other in extensions
        )
    }


def path_sort_key(candidate: tuple[WalkPath, str, TargetSeed, CarrierMatch]) -> tuple[int, int, int, float, str]:
    path, _boundary, target, match = candidate
    extension = candidate_extension_sequence(path, target, len(target.seed))
    return (-path.min_edge_count, len(extension), path.states_visited, match.fraction, path.sequence)


def carrier_extension_sequences(
    terminal: FastaRecord,
    carriers: list[FastaRecord],
    side: str,
) -> list[tuple[str, str, str]]:
    terminal_seq = terminal.seq.upper()
    out: list[tuple[str, str, str]] = []
    for carrier in carriers:
        for orientation, sequence in [
            ("+", carrier.seq.upper()),
            ("-", reverse_complement(carrier.seq.upper())),
        ]:
            offset = sequence.find(terminal_seq)
            if offset < 0:
                continue
            if side == "right":
                extension = sequence[offset + len(terminal_seq) :]
            elif side == "left":
                extension = reverse_complement(sequence[:offset])
            else:
                extension = ""
            if extension:
                out.append((carrier.name, orientation, extension))
    return out


def best_carrier_extension_match(
    sequence: str,
    carrier_extensions: list[tuple[str, str, str]],
    args: argparse.Namespace,
) -> CarrierMatch:
    if not sequence:
        return CarrierMatch("", "", 0, 0.0, False)
    best = CarrierMatch("", "", 0, 0.0, False)
    for record, orientation, carrier_extension in carrier_extensions:
        if not carrier_extension:
            continue
        match = longest_common_substring_len(sequence, carrier_extension)
        fraction = match / len(sequence) if sequence else 0.0
        duplicate = (
            len(sequence) >= args.carrier_duplicate_min_bases
            and match >= args.carrier_duplicate_min_bases
            and (
                sequence in carrier_extension
                or fraction >= args.carrier_duplicate_min_match_fraction
            )
        )
        if (match, fraction, record, orientation) > (
            best.bases,
            best.fraction,
            best.record,
            best.orientation,
        ):
            best = CarrierMatch(record, orientation, match, fraction, duplicate)
    return best


def longest_common_substring_len(left: str, right: str) -> int:
    if not left or not right:
        return 0
    previous = [0] * (len(right) + 1)
    best = 0
    for left_base in left:
        current = [0] * (len(right) + 1)
        for idx, right_base in enumerate(right, start=1):
            if left_base == right_base:
                current[idx] = previous[idx - 1] + 1
                best = max(best, current[idx])
        previous = current
    return best


def summary_row(
    input_rows: list[dict[str, str]],
    candidate_rows: list[dict[str, str]],
    out_rows: list[dict[str, str]],
    carriers: list[FastaRecord],
    args: argparse.Namespace,
) -> dict[str, str]:
    top = best_output_row(out_rows)
    return {
        "label": args.label or first_nonempty(row.get("label", "") for row in candidate_rows),
        "input_rows": str(len(input_rows)),
        "candidate_rows": str(len(candidate_rows)),
        "attempted_rows": str(len(out_rows)),
        "seed_bridge_candidate_rows": str(count_status(out_rows, "seed_bridge_candidate")),
        "read_context_seed_bridge_candidate_rows": str(
            count_status(out_rows, "read_context_seed_bridge_candidate")
        ),
        "read_pair_context_seed_bridge_candidate_rows": str(
            count_status(out_rows, "read_pair_context_seed_bridge_candidate")
        ),
        "pair_gap_supported_seed_bridge_candidate_rows": str(
            count_status(out_rows, "pair_gap_supported_seed_bridge_candidate")
        ),
        "pair_gap_unique_path_seed_bridge_candidate_rows": str(
            count_status(out_rows, "pair_gap_unique_path_seed_bridge_candidate")
        ),
        "pair_gap_unique_read_chain_undercovered_seed_bridge_candidate_rows": str(
            count_status(
                out_rows,
                "pair_gap_unique_read_chain_undercovered_seed_bridge_candidate",
            )
        ),
        "pair_gap_unique_threaded_undercovered_seed_bridge_candidate_rows": str(
            count_status(
                out_rows,
                "pair_gap_unique_threaded_undercovered_seed_bridge_candidate",
            )
        ),
        "pair_gap_unique_undercovered_seed_bridge_candidate_rows": str(
            count_status(out_rows, "pair_gap_unique_undercovered_seed_bridge_candidate")
        ),
        "pair_gap_unique_low_support_seed_bridge_candidate_rows": str(
            count_status(out_rows, "pair_gap_unique_low_support_seed_bridge_candidate")
        ),
        "pair_gap_multipair_seed_bridge_candidate_rows": str(
            count_status(out_rows, "pair_gap_multipair_seed_bridge_candidate")
        ),
        "pair_gap_unsupported_seed_bridge_candidate_rows": str(
            count_status(out_rows, "pair_gap_unsupported_seed_bridge_candidate")
        ),
        "ambiguous_noncarrier_walk_rows": str(count_status(out_rows, "ambiguous_noncarrier_walk")),
        "junction_unsupported_seed_bridge_rows": str(
            count_status(out_rows, "junction_unsupported_seed_bridge")
        ),
        "carrier_duplicate_walk_rows": str(count_status(out_rows, "carrier_duplicate_walk")),
        "no_seed_bridge_rows": str(count_status(out_rows, "no_seed_bridge")),
        "state_limit_rows": str(count_status(out_rows, "state_limit")),
        "raw_paths_found": str(sum(parse_int(row.get("raw_paths_found", "0")) for row in out_rows)),
        "carrier_rejected_paths": str(
            sum(parse_int(row.get("carrier_rejected_paths", "0")) for row in out_rows)
        ),
        "noncarrier_paths_found": str(
            sum(parse_int(row.get("noncarrier_paths_found", "0")) for row in out_rows)
        ),
        "max_candidate_extension_bases": str(
            max((parse_int(row.get("candidate_extension_bases", "0")) for row in out_rows), default=0)
        ),
        "top_candidate_id": top.get("candidate_id", ""),
        "top_gene": top.get("gene_id", ""),
        "top_transcript": top.get("transcript", ""),
        "top_terminal_record": top.get("terminal_record", ""),
        "top_path_min_edge_count": top.get("path_min_edge_count", "0"),
        "walk_k": str(args.walk_k),
        "min_edge_count": str(args.min_edge_count),
        "ready_min_path_edge_count": str(args.ready_min_path_edge_count),
        "max_extension_bases": str(args.max_extension_bases),
        "max_states": str(args.max_states),
        "max_paths": str(args.max_paths),
        "max_node_visits": str(args.max_node_visits),
        "carrier_duplicate_min_bases": str(args.carrier_duplicate_min_bases),
        "carrier_duplicate_min_match_fraction": format_float(
            args.carrier_duplicate_min_match_fraction
        ),
        "junction_k": str(args.junction_k),
        "min_junction_read_kmer_support_fraction": format_float(
            args.min_junction_read_kmer_support_fraction
        ),
        "min_read_context_right_bases": str(args.min_read_context_right_bases),
        "min_pair_context_match_bases": str(args.min_pair_context_match_bases),
        "min_pair_mate_match_bases": str(args.min_pair_mate_match_bases),
        "max_pair_gap_bases": str(args.max_pair_gap_bases),
        "pair_gap_support_k": str(args.pair_gap_support_k),
        "min_pair_gap_read_support_fraction": format_float(
            args.min_pair_gap_read_support_fraction
        ),
        "min_pair_gap_spanning_reads": str(args.min_pair_gap_spanning_reads),
        "min_pair_gap_spanning_flank_bases": str(
            args.min_pair_gap_spanning_flank_bases
        ),
        "min_pair_gap_bridging_pairs": str(args.min_pair_gap_bridging_pairs),
        "pair_gap_placement_k": str(args.pair_gap_placement_k),
        "min_pair_gap_placement_match_bases": str(
            args.min_pair_gap_placement_match_bases
        ),
        "min_pair_gap_path_edge_count": str(args.min_pair_gap_path_edge_count),
        "min_pair_gap_path_edge_pairs": str(args.min_pair_gap_path_edge_pairs),
        "max_pair_gap_path_low_edge_report": str(args.max_pair_gap_path_low_edge_report),
        "min_pair_gap_low_run_spanning_pairs": str(
            args.min_pair_gap_low_run_spanning_pairs
        ),
        "min_pair_gap_low_run_spanning_flank_bases": str(
            args.min_pair_gap_low_run_spanning_flank_bases
        ),
        "min_pair_gap_low_run_local_path_flank_bases": str(
            args.min_pair_gap_low_run_local_path_flank_bases
        ),
        "min_pair_gap_low_run_pair_thread_pairs": str(
            args.min_pair_gap_low_run_pair_thread_pairs
        ),
        "min_pair_gap_low_run_pair_thread_flank_bases": str(
            args.min_pair_gap_low_run_pair_thread_flank_bases
        ),
        "min_pair_gap_low_run_read_chain_pairs": str(
            args.min_pair_gap_low_run_read_chain_pairs
        ),
        "min_pair_gap_low_run_read_chain_overlap_bases": str(
            args.min_pair_gap_low_run_read_chain_overlap_bases
        ),
        "max_pair_gap_path_extra_bases": str(args.max_pair_gap_path_extra_bases),
        "max_pair_gap_path_states": str(args.max_pair_gap_path_states),
        "max_pair_gap_path_paths": str(args.max_pair_gap_path_paths),
        "boundary_seed_mode": args.boundary_seed_mode,
        "mate_seed_mode": args.mate_seed_mode,
        "source_pairs": str(args.source_pairs),
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "carrier_records": ";".join(record.name for record in carriers),
        "out": str(args.out),
    }


def best_output_row(rows: list[dict[str, str]]) -> dict[str, str]:
    ranked = [
        row
        for row in rows
        if row.get("status", "")
        in {
            "seed_bridge_candidate",
            "read_context_seed_bridge_candidate",
            "read_pair_context_seed_bridge_candidate",
            "pair_gap_supported_seed_bridge_candidate",
            "pair_gap_unique_path_seed_bridge_candidate",
            "pair_gap_unique_read_chain_undercovered_seed_bridge_candidate",
            "pair_gap_unique_threaded_undercovered_seed_bridge_candidate",
            "pair_gap_unique_undercovered_seed_bridge_candidate",
            "pair_gap_unique_low_support_seed_bridge_candidate",
            "pair_gap_multipair_seed_bridge_candidate",
            "pair_gap_unsupported_seed_bridge_candidate",
            "ambiguous_noncarrier_walk",
        }
    ]
    if not ranked:
        ranked = rows
    if not ranked:
        return {}
    return sorted(
        ranked,
        key=lambda row: (
            -parse_int(row.get("path_min_edge_count", "0")),
            -parse_int(row.get("candidate_extension_bases", "0")),
            row.get("candidate_id", ""),
        ),
    )[0]


def count_status(rows: list[dict[str, str]], status: str) -> int:
    return sum(1 for row in rows if row.get("status", "") == status)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_fastx_records(path: Path) -> list[ReadRecord]:
    with open_text_maybe_gzip(path) as handle:
        first = handle.readline()
        if not first:
            return []
        handle.seek(0)
        if first.startswith("@"):
            return read_fastq_records(handle)
        return read_fasta_records(handle)


def open_text_maybe_gzip(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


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
        reads.append(ReadRecord(name[1:].strip().split()[0], seq))


def read_fasta_records(handle) -> list[ReadRecord]:
    records: list[ReadRecord] = []
    header = ""
    parts: list[str] = []
    for raw in handle:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header:
                records.append(ReadRecord(header, "".join(parts).upper()))
            header = line[1:].strip().split()[0]
            parts = []
        else:
            parts.append(line)
    if header:
        records.append(ReadRecord(header, "".join(parts).upper()))
    return records


def split_values(raw: str) -> list[str]:
    return [part for part in str(raw).replace(",", ";").split(";") if part]


def first_value(raw: str) -> str:
    values = split_values(raw)
    return values[0] if values else ""


def first_nonempty(values) -> str:
    for value in values:
        if value:
            return value
    return ""


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return 0


def canonical_kmer(kmer: str) -> str:
    rev = reverse_complement(kmer)
    return kmer if kmer <= rev else rev


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
