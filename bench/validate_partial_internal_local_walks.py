#!/usr/bin/env python3
"""Validate pair-window internal bridges with read-k-mer local walks."""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter, defaultdict, deque
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path


VALIDATION_FIELDS = [
    "validation_id",
    "status",
    "label",
    "gene_id",
    "transcript",
    "guard_roles",
    "left_record",
    "right_record",
    "left_orientation",
    "right_orientation",
    "gap_bases",
    "pair_support",
    "pair_window_anchor_bases",
    "left_anchor_offset",
    "right_anchor_offset",
    "walk_k",
    "left_seed",
    "right_seed",
    "expected_extension_bases",
    "walk_extension_bases",
    "expected_walk_sequence_bases",
    "walk_sequence_bases",
    "paths_found",
    "path_min_edge_count",
    "states_visited",
    "bridge_sequence",
    "bridge_bases",
    "gap_shrink_bases",
    "read_kmer_safety_k",
    "bridge_read_kmers",
    "bridge_novel_read_kmers",
    "bridge_read_kmer_support_fraction",
    "read_kmer_safety_pass",
    "read_kmer_safety_promoted",
    "junction_read_kmer_safety_k",
    "junction_context_kmers",
    "novel_junction_context_kmers",
    "junction_read_kmer_support_fraction",
    "junction_read_kmer_safety_pass",
    "junction_slack_applied",
    "junction_slack_reason",
    "component_novel_kmer_status",
    "component_novel_kmer_k",
    "component_novel_kmers",
    "component_novel_pair_supported_kmers",
    "component_novel_pair_supported_fraction",
    "component_novel_pair_support_pass",
    "left_materialized_endpoint",
    "right_materialized_endpoint",
    "left_materialized_endpoint_extension_bases",
    "right_materialized_endpoint_extension_bases",
    "materialized_endpoint_guard_pass",
    "bridge_matches_gap",
    "final_sequence_already_present",
    "pre_junction_materialization_ready",
    "materialization_ready",
    "selection_reason",
    "source_row_id",
]

SUMMARY_FIELDS = [
    "input_rows",
    "eligible_rows",
    "safe_eligible_rows",
    "validated_rows",
    "safe_validated_rows",
    "read_kmer_safety_promoted_rows",
    "junction_slack_rows",
    "component_novel_pair_support_rejected_rows",
    "materialized_endpoint_guard_rejected_rows",
    "exact_gap_validated_rows",
    "materialization_ready_rows",
    "existing_sequence_ready_rows",
    "gap_shrink_ready_rows",
    "read_kmer_safety_rejected_rows",
    "junction_read_kmer_safety_rejected_rows",
    "no_walk_rows",
    "ambiguous_rows",
    "length_mismatch_rows",
    "seed_too_short_rows",
    "unsupported_orientation_rows",
    "state_limit_rows",
    "selected_rows",
    "top_gene",
    "top_transcript",
    "top_left_record",
    "top_right_record",
    "top_bridge_bases",
    "top_pair_support",
    "top_path_min_edge_count",
    "walk_k",
    "min_pair_support",
    "min_path_edge_count",
    "ready_min_path_edge_count",
    "allow_gap_shrink_stitches",
    "max_gap_shrink_bases",
    "allow_read_kmer_safe",
    "read_kmer_safety_k",
    "max_bridge_novel_read_kmers",
    "min_bridge_read_kmer_support_fraction",
    "junction_read_kmer_safety_k",
    "max_junction_novel_read_kmers",
    "min_junction_read_kmer_support_fraction",
    "allow_pair_supported_junction_slack",
    "junction_slack_min_pair_support",
    "junction_slack_max_novel_read_kmers",
    "junction_slack_min_read_kmer_support_fraction",
    "low_pair_component_novel_pair_support_below",
    "component_novel_kmer_k",
    "min_component_novel_pair_support",
    "min_low_pair_component_novel_pair_supported_kmers",
    "min_low_pair_component_novel_pair_supported_fraction",
    "min_materialized_endpoint_extension_bases",
    "max_extra_extension_bases",
    "max_states",
    "validations_out",
    "selected_out",
]

SELECTED_FIELDS = [
    "selected_id",
    "status",
    "label",
    "gene_id",
    "left_record",
    "right_record",
    "left_orientation",
    "right_orientation",
    "bridge_sequence",
    "bridge_bases",
    "gap_bases",
    "anchor_bases",
    "read_support",
    "pair_support",
    "candidate_rows",
    "safe_rows",
    "regression_review_rows",
    "calibration_rows",
    "read_kmer_safety_promoted_rows",
    "bridge_read_kmers",
    "bridge_novel_read_kmers",
    "bridge_read_kmer_support_fraction",
    "junction_context_kmers",
    "novel_junction_context_kmers",
    "junction_read_kmer_support_fraction",
    "junction_slack_rows",
    "component_novel_kmer_status",
    "component_novel_kmer_k",
    "component_novel_kmers",
    "component_novel_pair_supported_kmers",
    "component_novel_pair_supported_fraction",
    "left_materialized_endpoint",
    "right_materialized_endpoint",
    "left_materialized_endpoint_extension_bases",
    "right_materialized_endpoint_extension_bases",
    "materialized_endpoint_guard_pass",
    "transcripts",
    "guard_roles",
    "source_candidate_ids",
    "bridged_len",
    "selection_reason",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


@dataclass(frozen=True)
class WalkPath:
    sequence: str
    extension_bases: int
    min_edge_count: int
    states_visited: int
    paths_found: int
    state_limit_hit: bool = False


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


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pair-windows", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path, help="left FASTQ/FASTA reads")
    parser.add_argument("--right", required=True, type=Path, help="right FASTQ/FASTA reads")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--selected-out", type=Path)
    parser.add_argument("--label", help="only validate pair-window rows with this label")
    parser.add_argument("--walk-k", type=int, default=17)
    parser.add_argument("--min-pair-support", type=int, default=1)
    parser.add_argument("--min-path-edge-count", type=int, default=1)
    parser.add_argument("--ready-min-path-edge-count", type=int, default=1)
    parser.add_argument(
        "--allow-gap-shrink-stitches",
        action="store_true",
        help="select unique safe local walks that bridge a shorter path than the truth-derived gap",
    )
    parser.add_argument("--max-gap-shrink-bases", type=int, default=0)
    parser.add_argument(
        "--read-kmer-safety-k",
        type=int,
        default=0,
        help="require selected bridge sequence k-mers of this length to be read-observed; 0 disables",
    )
    parser.add_argument("--max-bridge-novel-read-kmers", type=int, default=0)
    parser.add_argument("--min-bridge-read-kmer-support-fraction", type=float, default=1.0)
    parser.add_argument(
        "--junction-read-kmer-safety-k",
        type=int,
        default=0,
        help="require final left/bridge/right junction-context k-mers of this length to be read-observed; 0 disables",
    )
    parser.add_argument("--max-junction-novel-read-kmers", type=int, default=0)
    parser.add_argument("--min-junction-read-kmer-support-fraction", type=float, default=1.0)
    parser.add_argument(
        "--allow-pair-supported-junction-slack",
        action="store_true",
        help=(
            "allow a small number of unsupported final-junction context k-mers "
            "when the bridge itself is read-kmer safe and the pair-window support "
            "is high enough"
        ),
    )
    parser.add_argument("--junction-slack-min-pair-support", type=int, default=0)
    parser.add_argument("--junction-slack-max-novel-read-kmers", type=int, default=0)
    parser.add_argument(
        "--junction-slack-min-read-kmer-support-fraction",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--allow-read-kmer-safe",
        action="store_true",
        help=(
            "allow non-safe-role local walks to become materialization-ready when "
            "the bridge has read-kmer safety evidence"
        ),
    )
    parser.add_argument(
        "--low-pair-component-novel-pair-support-below",
        type=int,
        default=0,
        help=(
            "when positive, require component-novel pair-support evidence before "
            "low-pair local walks become materialization-ready"
        ),
    )
    parser.add_argument(
        "--component-novel-kmer-k",
        type=int,
        default=0,
        help="k-mer size for selected bridge component-novel pair-support checks; 0 disables",
    )
    parser.add_argument(
        "--min-component-novel-pair-support",
        type=int,
        default=2,
        help="minimum distinct read pairs required for a component-novel k-mer to count as supported",
    )
    parser.add_argument(
        "--min-low-pair-component-novel-pair-supported-kmers",
        type=int,
        default=0,
        help="for low-pair local walks, require this many component-novel k-mers to be pair-supported",
    )
    parser.add_argument(
        "--min-low-pair-component-novel-pair-supported-fraction",
        type=float,
        default=0.0,
        help="for low-pair local walks, require this fraction of component-novel k-mers to be pair-supported",
    )
    parser.add_argument(
        "--min-materialized-endpoint-extension-bases",
        type=int,
        default=0,
        help=(
            "when a bridge endpoint is a materialized terminal extension, require "
            "its extension_bases to be at least this value before selection; "
            "0 disables"
        ),
    )
    parser.add_argument("--max-extra-extension-bases", type=int, default=50)
    parser.add_argument("--max-states", type=int, default=200000)
    parser.add_argument("--max-paths", type=int, default=2)
    parser.add_argument("--require-safe", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument(
        "--scan-revcomp-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="add observed and reverse-complement read orientations to the walk graph",
    )
    args = parser.parse_args()

    if args.junction_read_kmer_safety_k < 0:
        parser.error("--junction-read-kmer-safety-k must be non-negative")
    if args.max_junction_novel_read_kmers < 0:
        parser.error("--max-junction-novel-read-kmers must be non-negative")
    if args.junction_slack_min_pair_support < 0:
        parser.error("--junction-slack-min-pair-support must be non-negative")
    if args.junction_slack_max_novel_read_kmers < 0:
        parser.error("--junction-slack-max-novel-read-kmers must be non-negative")
    if not 0 <= args.junction_slack_min_read_kmer_support_fraction <= 1:
        parser.error("--junction-slack-min-read-kmer-support-fraction must be in [0, 1]")
    if args.low_pair_component_novel_pair_support_below < 0:
        parser.error("--low-pair-component-novel-pair-support-below must be non-negative")
    if args.component_novel_kmer_k < 0:
        parser.error("--component-novel-kmer-k must be non-negative")
    if args.min_component_novel_pair_support < 1:
        parser.error("--min-component-novel-pair-support must be positive")
    if args.min_low_pair_component_novel_pair_supported_kmers < 0:
        parser.error("--min-low-pair-component-novel-pair-supported-kmers must be non-negative")
    if args.min_low_pair_component_novel_pair_supported_fraction < 0:
        parser.error(
            "--min-low-pair-component-novel-pair-supported-fraction must be non-negative"
        )
    if args.min_materialized_endpoint_extension_bases < 0:
        parser.error("--min-materialized-endpoint-extension-bases must be non-negative")
    if (
        args.component_novel_kmer_k > 0
        and args.low_pair_component_novel_pair_support_below <= 0
    ):
        parser.error(
            "--component-novel-kmer-k requires "
            "--low-pair-component-novel-pair-support-below > 0"
        )

    records = read_fasta_by_name(args.component_fasta)
    rows = [
        row
        for row in read_tsv(args.pair_windows)
        if (not args.label or row.get("label", "") == args.label)
        and row.get("status") == "pair_window_candidate"
        and parse_int(row.get("pair_support", "0")) >= args.min_pair_support
        and (not args.require_safe or has_role(row, "safe"))
    ]
    read_records = read_fastx_records(args.left) + read_fastx_records(args.right)
    reads = [record.seq for record in read_records]
    graph = build_kmer_graph(reads, args.walk_k, args.min_path_edge_count, args.scan_revcomp_reads)
    safety_kmers = build_read_kmer_set(
        reads,
        args.read_kmer_safety_k,
        args.scan_revcomp_reads,
    )
    junction_safety_kmers = build_read_kmer_set(
        reads,
        args.junction_read_kmer_safety_k,
        args.scan_revcomp_reads,
    )
    component_kmers = build_component_kmer_set(
        records.values(),
        args.component_novel_kmer_k,
        args.scan_revcomp_reads,
    )
    read_kmer_pair_counts = build_read_kmer_pair_counts(
        read_records,
        args.component_novel_kmer_k,
        args.scan_revcomp_reads,
    )

    existing_sequences = {record.seq for record in records.values()}
    validations = [
        validate_row(
            row,
            idx,
            records,
            graph,
            safety_kmers,
            junction_safety_kmers,
            component_kmers,
            read_kmer_pair_counts,
            existing_sequences,
            args,
        )
        for idx, row in enumerate(rows, start=1)
    ]
    validations.sort(key=validation_sort_key)
    for idx, row in enumerate(validations, start=1):
        row["validation_id"] = f"local_walk_{idx}"
    selected = selected_rows(validations, records)
    write_tsv(args.out, validations, VALIDATION_FIELDS)
    if args.selected_out:
        write_tsv(args.selected_out, selected, SELECTED_FIELDS)
    write_tsv(
        args.summary_out,
        [summary_row(rows, validations, selected, args)],
        SUMMARY_FIELDS,
    )
    return 0


def validate_row(
    row: dict[str, str],
    row_index: int,
    records: dict[str, FastaRecord],
    graph: dict[str, dict[str, int]],
    safety_kmers: set[str],
    junction_safety_kmers: set[str],
    component_kmers: set[str],
    read_kmer_pair_counts: dict[str, int],
    existing_sequences: set[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    left = records.get(row.get("left_record", ""))
    right = records.get(row.get("right_record", ""))
    if left is None or right is None:
        return validation_row(
            row,
            row_index,
            "missing_record",
            args,
            "",
            "",
            None,
            safety_kmers,
            junction_safety_kmers,
            component_kmers,
            read_kmer_pair_counts,
            existing_sequences,
            left_record=left,
            right_record=right,
        )
    left_seq = orient_sequence(left.seq, row.get("left_orientation", "+"))
    right_seq = orient_sequence(right.seq, row.get("right_orientation", "+"))
    if left_seq is None or right_seq is None:
        return validation_row(
            row,
            row_index,
            "unsupported_orientation",
            args,
            "",
            "",
            None,
            safety_kmers,
            junction_safety_kmers,
            component_kmers,
            read_kmer_pair_counts,
            existing_sequences,
            left_record=left,
            right_record=right,
        )

    walk_k = args.walk_k
    left_offset = parse_int(row.get("left_anchor_offset", "0"))
    right_offset = parse_int(row.get("right_anchor_offset", "0"))
    gap_bases = parse_int(row.get("gap_bases", "0"))
    if len(left_seq) < left_offset + walk_k or len(right_seq) < right_offset + walk_k:
        return validation_row(
            row,
            row_index,
            "seed_too_short",
            args,
            "",
            "",
            None,
            safety_kmers,
            junction_safety_kmers,
            component_kmers,
            read_kmer_pair_counts,
            existing_sequences,
            left_seq,
            right_seq,
            left,
            right,
        )

    left_seed = left_seq[len(left_seq) - left_offset - walk_k : len(left_seq) - left_offset]
    right_seed = right_seq[right_offset : right_offset + walk_k]
    expected_extension = left_offset + gap_bases + right_offset + walk_k
    max_extension = expected_extension + args.max_extra_extension_bases
    walk = find_local_walk(
        graph,
        left_seed,
        right_seed,
        max_extension,
        args.max_states,
        args.max_paths,
    )
    if walk is None:
        return validation_row(
            row,
            row_index,
            "no_local_walk",
            args,
            left_seed,
            right_seed,
            None,
            safety_kmers,
            junction_safety_kmers,
            component_kmers,
            read_kmer_pair_counts,
            existing_sequences,
            left_seq,
            right_seq,
            left,
            right,
        )
    if walk.state_limit_hit:
        return validation_row(
            row,
            row_index,
            "state_limit",
            args,
            left_seed,
            right_seed,
            walk,
            safety_kmers,
            junction_safety_kmers,
            component_kmers,
            read_kmer_pair_counts,
            existing_sequences,
            left_seq,
            right_seq,
            left,
            right,
        )
    if walk.paths_found > 1:
        return validation_row(
            row,
            row_index,
            "ambiguous_local_walk",
            args,
            left_seed,
            right_seed,
            walk,
            safety_kmers,
            junction_safety_kmers,
            component_kmers,
            read_kmer_pair_counts,
            existing_sequences,
            left_seq,
            right_seq,
            left,
            right,
        )

    bridge = bridge_from_walk(walk.sequence, walk_k, left_offset, right_offset)
    status = (
        "validated_local_walk"
        if walk.extension_bases == expected_extension
        and len(bridge) == gap_bases
        else "walk_length_mismatch"
    )
    return validation_row(
        row,
        row_index,
        status,
        args,
        left_seed,
        right_seed,
        walk,
        safety_kmers,
        junction_safety_kmers,
        component_kmers,
        read_kmer_pair_counts,
        existing_sequences,
        left_seq,
        right_seq,
        left,
        right,
    )


def find_local_walk(
    graph: dict[str, dict[str, int]],
    start: str,
    target: str,
    max_extension: int,
    max_states: int,
    max_paths: int,
) -> WalkPath | None:
    queue = deque([(start, start, 0, 10**9)])
    best_depth: dict[str, int] = {start: 0}
    found: list[tuple[str, int, int]] = []
    states = 0
    while queue:
        node, sequence, extension, min_edge_count = queue.popleft()
        states += 1
        if states > max_states:
            best = best_found_path(found, states, max_paths, state_limit_hit=True)
            return best if best is not None else WalkPath("", 0, 0, states, 0, True)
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
            if best_depth.get(next_node, 10**9) <= next_extension:
                continue
            best_depth[next_node] = next_extension
            queue.append(
                (
                    next_node,
                    sequence + next_node[-1],
                    next_extension,
                    min(min_edge_count, edge_count),
                )
            )
    return best_found_path(found, states, max_paths, state_limit_hit=False)


def best_found_path(
    found: list[tuple[str, int, int]],
    states: int,
    max_paths: int,
    state_limit_hit: bool,
) -> WalkPath | None:
    if not found:
        return None
    found.sort(key=lambda item: (-item[2], item[1], item[0]))
    sequence, extension, min_edge_count = found[0]
    return WalkPath(
        sequence=sequence,
        extension_bases=extension,
        min_edge_count=min_edge_count,
        states_visited=states,
        paths_found=min(len(found), max_paths),
        state_limit_hit=state_limit_hit,
    )


def build_kmer_graph(
    reads: list[str],
    k: int,
    min_edge_count: int,
    scan_revcomp: bool,
) -> dict[str, dict[str, int]]:
    counts: dict[str, Counter[str]] = defaultdict(Counter)
    for read in reads:
        for seq in oriented_reads(read, scan_revcomp):
            if len(seq) < k + 1:
                continue
            for pos in range(0, len(seq) - k):
                left = seq[pos : pos + k]
                right = seq[pos + 1 : pos + k + 1]
                if "N" in left or "N" in right:
                    continue
                counts[left][right] += 1
    return {
        left: {
            right: count
            for right, count in rights.items()
            if count >= min_edge_count
        }
        for left, rights in counts.items()
    }


def build_read_kmer_set(
    reads: list[str],
    k: int,
    scan_revcomp: bool,
) -> set[str]:
    if k <= 0:
        return set()
    out: set[str] = set()
    for read in reads:
        for seq in oriented_reads(read, scan_revcomp):
            out.update(kmers(seq, k))
    return out


def bridge_read_kmer_safety(
    bridge: str,
    safety_kmers: set[str],
    args: argparse.Namespace,
) -> dict[str, int | float | bool]:
    if args.read_kmer_safety_k <= 0:
        return {
            "bridge_kmers": 0,
            "novel_kmers": 0,
            "support_fraction": 1.0,
            "pass": True,
        }
    bridge_kmers = kmers(bridge, args.read_kmer_safety_k)
    if not bridge_kmers:
        return {
            "bridge_kmers": 0,
            "novel_kmers": 0,
            "support_fraction": 1.0,
            "pass": True,
        }
    supported = len(bridge_kmers & safety_kmers)
    novel = len(bridge_kmers) - supported
    fraction = supported / len(bridge_kmers)
    return {
        "bridge_kmers": len(bridge_kmers),
        "novel_kmers": novel,
        "support_fraction": fraction,
        "pass": novel <= args.max_bridge_novel_read_kmers
        and fraction >= args.min_bridge_read_kmer_support_fraction,
    }


def junction_read_kmer_safety(
    left_seq: str,
    bridge: str,
    right_seq: str,
    safety_kmers: set[str],
    args: argparse.Namespace,
) -> dict[str, int | float | bool]:
    if args.junction_read_kmer_safety_k <= 0:
        return {
            "junction_kmers": 0,
            "novel_kmers": 0,
            "support_fraction": 1.0,
            "pass": True,
        }
    context_kmers = kmers(
        junction_context(left_seq, bridge, right_seq, args.junction_read_kmer_safety_k),
        args.junction_read_kmer_safety_k,
    )
    if not context_kmers:
        return {
            "junction_kmers": 0,
            "novel_kmers": 0,
            "support_fraction": 1.0,
            "pass": True,
        }
    supported = len(context_kmers & safety_kmers)
    novel = len(context_kmers) - supported
    fraction = supported / len(context_kmers)
    return {
        "junction_kmers": len(context_kmers),
        "novel_kmers": novel,
        "support_fraction": fraction,
        "pass": novel <= args.max_junction_novel_read_kmers
        and fraction >= args.min_junction_read_kmer_support_fraction,
    }


def junction_context(left_seq: str, bridge: str, right_seq: str, k: int) -> str:
    flank = max(0, k - 1)
    return left_seq[-flank:] + bridge.upper() + right_seq[:flank]


def pair_supported_junction_slack(
    source: dict[str, str],
    bridge_safety: dict[str, int | float | bool],
    junction_safety: dict[str, int | float | bool],
    args: argparse.Namespace,
) -> dict[str, bool | str]:
    if junction_safety["pass"]:
        return {"pass": False, "reason": "strict_junction_safety_pass"}
    if not args.allow_pair_supported_junction_slack:
        return {"pass": False, "reason": "junction_slack_disabled"}
    if not bridge_safety["pass"]:
        return {"pass": False, "reason": "bridge_read_kmer_safety_failed"}
    pair_support = parse_int(source.get("pair_support", "0"))
    if pair_support < args.junction_slack_min_pair_support:
        return {"pass": False, "reason": "pair_support_below_junction_slack_min"}
    if parse_int(str(junction_safety["novel_kmers"])) > args.junction_slack_max_novel_read_kmers:
        return {"pass": False, "reason": "junction_slack_novel_read_kmers_too_high"}
    if (
        float(junction_safety["support_fraction"])
        < args.junction_slack_min_read_kmer_support_fraction
    ):
        return {"pass": False, "reason": "junction_slack_support_fraction_too_low"}
    return {"pass": True, "reason": "pair_supported_bridge_read_kmer_safe_junction_slack"}


def component_novel_pair_support_too_low(
    source: dict[str, str],
    evidence: ComponentNovelPairEvidence,
    args: argparse.Namespace,
) -> bool:
    if args.low_pair_component_novel_pair_support_below <= 0:
        return False
    if args.component_novel_kmer_k <= 0:
        return False
    if parse_int(source.get("pair_support", "0")) >= args.low_pair_component_novel_pair_support_below:
        return False
    return evidence.status == "fail"


def component_novel_pair_evidence(
    seq: str,
    component_kmers: set[str],
    read_kmer_pair_counts: dict[str, int],
    args: argparse.Namespace,
) -> ComponentNovelPairEvidence:
    k = args.component_novel_kmer_k
    if k <= 0:
        return ComponentNovelPairEvidence("disabled", 0, 0, 0, 1.0)
    if not seq:
        return ComponentNovelPairEvidence("not_evaluated", k, 0, 0, 1.0)
    novel_kmers = kmers(seq, k) - component_kmers
    if not novel_kmers:
        return ComponentNovelPairEvidence("pass", k, 0, 0, 1.0)
    supported = sum(
        1
        for mer in novel_kmers
        if read_kmer_pair_counts.get(mer, 0) >= args.min_component_novel_pair_support
    )
    fraction = supported / len(novel_kmers)
    status = (
        "pass"
        if supported >= args.min_low_pair_component_novel_pair_supported_kmers
        and fraction >= args.min_low_pair_component_novel_pair_supported_fraction
        else "fail"
    )
    return ComponentNovelPairEvidence(status, k, len(novel_kmers), supported, fraction)


def kmers(seq: str, k: int) -> set[str]:
    seq = seq.upper()
    if k <= 0 or len(seq) < k:
        return set()
    return {seq[idx : idx + k] for idx in range(0, len(seq) - k + 1) if "N" not in seq[idx : idx + k]}


def validation_row(
    source: dict[str, str],
    row_index: int,
    status: str,
    args: argparse.Namespace,
    left_seed: str,
    right_seed: str,
    walk: WalkPath | None,
    safety_kmers: set[str],
    junction_safety_kmers: set[str],
    component_kmers: set[str],
    read_kmer_pair_counts: dict[str, int],
    existing_sequences: set[str] | None = None,
    left_seq: str = "",
    right_seq: str = "",
    left_record: FastaRecord | None = None,
    right_record: FastaRecord | None = None,
) -> dict[str, str]:
    walk_sequence = walk.sequence if walk else ""
    left_offset = parse_int(source.get("left_anchor_offset", "0"))
    right_offset = parse_int(source.get("right_anchor_offset", "0"))
    gap_bases = parse_int(source.get("gap_bases", "0"))
    expected_extension = left_offset + gap_bases + right_offset + args.walk_k
    bridge = (
        bridge_from_walk(walk_sequence, args.walk_k, left_offset, right_offset)
        if walk_sequence
        else ""
    )
    bridge_matches_gap = len(bridge) == gap_bases
    gap_shrink = gap_bases - len(bridge)
    final_sequence_already_present = bool(
        bridge
        and left_seq
        and right_seq
        and existing_sequences is not None
        and left_seq + bridge + right_seq in existing_sequences
    )
    safety = bridge_read_kmer_safety(bridge, safety_kmers, args)
    junction_safety = junction_read_kmer_safety(left_seq, bridge, right_seq, junction_safety_kmers, args)
    junction_slack = pair_supported_junction_slack(source, safety, junction_safety, args)
    component_novel_evidence = component_novel_pair_evidence(
        left_seq + bridge + right_seq if bridge and left_seq and right_seq else "",
        component_kmers,
        read_kmer_pair_counts,
        args,
    )
    safe_role = has_role(source, "safe")
    read_kmer_promoted = (
        args.allow_read_kmer_safe
        and not safe_role
        and args.read_kmer_safety_k > 0
        and safety["bridge_kmers"] > 0
        and safety["pass"]
    )
    ready_role = safe_role or read_kmer_promoted
    exact_ready = (
        status == "validated_local_walk"
        and bridge_matches_gap
        and ready_role
        and walk is not None
        and walk.min_edge_count >= args.ready_min_path_edge_count
    )
    shrink_ready = (
        args.allow_gap_shrink_stitches
        and status == "walk_length_mismatch"
        and walk is not None
        and walk.extension_bases < expected_extension
        and 0 < gap_shrink <= args.max_gap_shrink_bases
        and len(bridge) > 0
        and ready_role
        and walk.min_edge_count >= args.ready_min_path_edge_count
    )
    pre_junction_ready = (exact_ready or shrink_ready) and safety["pass"]
    component_novel_pair_support_pass = not component_novel_pair_support_too_low(
        source,
        component_novel_evidence,
        args,
    )
    endpoint_guard_pass = materialized_endpoint_guard_pass(
        left_record,
        right_record,
        args,
    )
    ready = (
        pre_junction_ready
        and (junction_safety["pass"] or junction_slack["pass"])
        and component_novel_pair_support_pass
        and endpoint_guard_pass
        and not final_sequence_already_present
    )
    return {
        "validation_id": f"input_row_{row_index}",
        "status": status,
        "label": source.get("label", ""),
        "gene_id": source.get("gene_id", ""),
        "transcript": source.get("transcript", ""),
        "guard_roles": source.get("guard_roles", ""),
        "left_record": source.get("left_record", ""),
        "right_record": source.get("right_record", ""),
        "left_orientation": source.get("left_orientation", "+") or "+",
        "right_orientation": source.get("right_orientation", "+") or "+",
        "gap_bases": source.get("gap_bases", ""),
        "pair_support": source.get("pair_support", ""),
        "pair_window_anchor_bases": source.get("anchor_bases", ""),
        "left_anchor_offset": source.get("left_anchor_offset", ""),
        "right_anchor_offset": source.get("right_anchor_offset", ""),
        "walk_k": str(args.walk_k),
        "left_seed": left_seed,
        "right_seed": right_seed,
        "expected_extension_bases": str(expected_extension),
        "walk_extension_bases": str(walk.extension_bases if walk else 0),
        "expected_walk_sequence_bases": str(args.walk_k + expected_extension),
        "walk_sequence_bases": str(len(walk_sequence)),
        "paths_found": str(walk.paths_found if walk else 0),
        "path_min_edge_count": str(walk.min_edge_count if walk else 0),
        "states_visited": str(walk.states_visited if walk else 0),
        "bridge_sequence": bridge,
        "bridge_bases": str(len(bridge)),
        "gap_shrink_bases": str(gap_shrink),
        "read_kmer_safety_k": str(args.read_kmer_safety_k),
        "bridge_read_kmers": str(safety["bridge_kmers"]),
        "bridge_novel_read_kmers": str(safety["novel_kmers"]),
        "bridge_read_kmer_support_fraction": f"{safety['support_fraction']:.12g}",
        "read_kmer_safety_pass": "true" if safety["pass"] else "false",
        "read_kmer_safety_promoted": "true" if read_kmer_promoted else "false",
        "junction_read_kmer_safety_k": str(args.junction_read_kmer_safety_k),
        "junction_context_kmers": str(junction_safety["junction_kmers"]),
        "novel_junction_context_kmers": str(junction_safety["novel_kmers"]),
        "junction_read_kmer_support_fraction": f"{junction_safety['support_fraction']:.12g}",
        "junction_read_kmer_safety_pass": "true" if junction_safety["pass"] else "false",
        "junction_slack_applied": "true" if junction_slack["pass"] else "false",
        "junction_slack_reason": str(junction_slack["reason"]),
        "component_novel_kmer_status": component_novel_evidence.status,
        "component_novel_kmer_k": str(component_novel_evidence.k),
        "component_novel_kmers": str(component_novel_evidence.novel_kmers),
        "component_novel_pair_supported_kmers": str(
            component_novel_evidence.pair_supported_kmers
        ),
        "component_novel_pair_supported_fraction": (
            f"{component_novel_evidence.pair_supported_fraction:.12g}"
        ),
        "component_novel_pair_support_pass": (
            "true" if component_novel_pair_support_pass else "false"
        ),
        "left_materialized_endpoint": (
            "true" if is_materialized_terminal_extension(left_record) else "false"
        ),
        "right_materialized_endpoint": (
            "true" if is_materialized_terminal_extension(right_record) else "false"
        ),
        "left_materialized_endpoint_extension_bases": str(
            materialized_terminal_extension_bases(left_record)
        ),
        "right_materialized_endpoint_extension_bases": str(
            materialized_terminal_extension_bases(right_record)
        ),
        "materialized_endpoint_guard_pass": "true" if endpoint_guard_pass else "false",
        "bridge_matches_gap": "true" if bridge_matches_gap else "false",
        "final_sequence_already_present": "true" if final_sequence_already_present else "false",
        "pre_junction_materialization_ready": "true" if pre_junction_ready else "false",
        "materialization_ready": "true" if ready else "false",
        "selection_reason": selection_reason(args),
        "source_row_id": source.get("row_id", ""),
    }


def bridge_from_walk(
    walk_sequence: str,
    walk_k: int,
    left_offset: int,
    right_offset: int,
) -> str:
    bridge_start = walk_k + left_offset
    bridge_end = len(walk_sequence) - walk_k - right_offset
    if bridge_end < bridge_start:
        return ""
    return walk_sequence[bridge_start:bridge_end]


def selected_rows(
    validations: list[dict[str, str]],
    records: dict[str, FastaRecord],
) -> list[dict[str, str]]:
    rows = [row for row in validations if row.get("materialization_ready") == "true"]
    rows.sort(key=selected_sort_key)
    groups: dict[tuple[str, str, str, str, str, str, str], list[dict[str, str]]] = {}
    for row in rows:
        key = (
            row.get("label", ""),
            row.get("gene_id", ""),
            row.get("left_record", ""),
            row.get("right_record", ""),
            row.get("left_orientation", "+") or "+",
            row.get("right_orientation", "+") or "+",
            row.get("bridge_sequence", ""),
        )
        groups.setdefault(key, []).append(row)
    selected: list[dict[str, str]] = []
    for idx, group in enumerate(groups.values(), start=1):
        row = group[0]
        left = records.get(row.get("left_record", ""))
        right = records.get(row.get("right_record", ""))
        bridged_len = (
            len(left.seq) + parse_int(row.get("bridge_bases", "0")) + len(right.seq)
            if left and right
            else 0
        )
        selected.append(
            {
                "selected_id": f"local_walk_partial_bridge_{idx}",
                "status": "selected",
                "label": row.get("label", ""),
                "gene_id": row.get("gene_id", ""),
                "left_record": row.get("left_record", ""),
                "right_record": row.get("right_record", ""),
                "left_orientation": row.get("left_orientation", "+") or "+",
                "right_orientation": row.get("right_orientation", "+") or "+",
                "bridge_sequence": row.get("bridge_sequence", ""),
                "bridge_bases": row.get("bridge_bases", ""),
                "gap_bases": row.get("gap_bases", ""),
                "anchor_bases": row.get("walk_k", ""),
                "read_support": row.get("path_min_edge_count", ""),
                "pair_support": row.get("pair_support", ""),
                "candidate_rows": str(len(group)),
                "safe_rows": str(count_role(group, "safe")),
                "regression_review_rows": str(count_role(group, "regression_review")),
                "calibration_rows": str(count_role(group, "calibration")),
                "read_kmer_safety_promoted_rows": str(
                    sum(item.get("read_kmer_safety_promoted") == "true" for item in group)
                ),
                "bridge_read_kmers": row.get("bridge_read_kmers", ""),
                "bridge_novel_read_kmers": row.get("bridge_novel_read_kmers", ""),
                "bridge_read_kmer_support_fraction": row.get(
                    "bridge_read_kmer_support_fraction", ""
                ),
                "junction_context_kmers": row.get("junction_context_kmers", ""),
                "novel_junction_context_kmers": row.get("novel_junction_context_kmers", ""),
                "junction_read_kmer_support_fraction": row.get(
                    "junction_read_kmer_support_fraction", ""
                ),
                "junction_slack_rows": str(
                    sum(item.get("junction_slack_applied") == "true" for item in group)
                ),
                "component_novel_kmer_status": row.get("component_novel_kmer_status", ""),
                "component_novel_kmer_k": row.get("component_novel_kmer_k", ""),
                "component_novel_kmers": row.get("component_novel_kmers", ""),
                "component_novel_pair_supported_kmers": row.get(
                    "component_novel_pair_supported_kmers", ""
                ),
                "component_novel_pair_supported_fraction": row.get(
                    "component_novel_pair_supported_fraction", ""
                ),
                "left_materialized_endpoint": row.get("left_materialized_endpoint", ""),
                "right_materialized_endpoint": row.get("right_materialized_endpoint", ""),
                "left_materialized_endpoint_extension_bases": row.get(
                    "left_materialized_endpoint_extension_bases", ""
                ),
                "right_materialized_endpoint_extension_bases": row.get(
                    "right_materialized_endpoint_extension_bases", ""
                ),
                "materialized_endpoint_guard_pass": row.get(
                    "materialized_endpoint_guard_pass", ""
                ),
                "transcripts": unique_join(item.get("transcript", "") for item in group),
                "guard_roles": unique_join(
                    role
                    for item in group
                    for role in item.get("guard_roles", "").split(";")
                    if role
                ),
                "source_candidate_ids": unique_join(
                    item.get("validation_id", "") for item in group
                ),
                "bridged_len": str(bridged_len),
                "selection_reason": row.get("selection_reason", ""),
            }
        )
    return selected


def selection_reason(args: argparse.Namespace) -> str:
    reason = (
        f"walk_k={args.walk_k};"
        f"min_pair_support>={args.min_pair_support};"
        f"min_path_edge_count>={args.min_path_edge_count};"
        f"ready_min_path_edge_count>={args.ready_min_path_edge_count};"
        "unique_local_walk"
    )
    if args.allow_gap_shrink_stitches:
        reason += f";allow_gap_shrink_stitches<={args.max_gap_shrink_bases}bp"
    if args.read_kmer_safety_k > 0:
        reason += (
            f";read_kmer_safety_k={args.read_kmer_safety_k}"
            f";max_bridge_novel_read_kmers<={args.max_bridge_novel_read_kmers}"
            f";min_bridge_read_kmer_support_fraction>={args.min_bridge_read_kmer_support_fraction:g}"
        )
    if args.junction_read_kmer_safety_k > 0:
        reason += (
            f";junction_read_kmer_safety_k={args.junction_read_kmer_safety_k}"
            f";max_junction_novel_read_kmers<={args.max_junction_novel_read_kmers}"
            f";min_junction_read_kmer_support_fraction>={args.min_junction_read_kmer_support_fraction:g}"
        )
    if args.allow_pair_supported_junction_slack:
        reason += (
            f";junction_slack_pair_support>={args.junction_slack_min_pair_support}"
            f";junction_slack_max_novel_read_kmers<={args.junction_slack_max_novel_read_kmers}"
            f";junction_slack_min_read_kmer_support_fraction>="
            f"{args.junction_slack_min_read_kmer_support_fraction:g}"
        )
    if args.min_materialized_endpoint_extension_bases > 0:
        reason += (
            ";materialized_endpoint_extension_bases>="
            f"{args.min_materialized_endpoint_extension_bases}"
        )
    if args.allow_read_kmer_safe:
        return reason + ";safe_rows>=1_or_read_kmer_safety_promoted"
    return reason + ";safe_rows>=1"


def validation_sort_key(row: dict[str, str]) -> tuple[int, int, int, int, str]:
    return (
        0 if row.get("materialization_ready") == "true" else 1,
        -parse_int(row.get("pair_support", "0")),
        -parse_int(row.get("path_min_edge_count", "0")),
        parse_int(row.get("gap_bases", "0")),
        row.get("transcript", ""),
    )


def selected_sort_key(row: dict[str, str]) -> tuple[int, int, int, int, int, str]:
    return (
        0 if row.get("bridge_matches_gap") == "true" else 1,
        1 if has_role(row, "regression_review") else 0,
        -parse_int(row.get("pair_support", "0")),
        -parse_int(row.get("path_min_edge_count", "0")),
        parse_int(row.get("gap_bases", "0")),
        row.get("transcript", ""),
    )


def summary_row(
    input_rows: list[dict[str, str]],
    validations: list[dict[str, str]],
    selected: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    counts = Counter(row.get("status", "") for row in validations)
    top = selected[0] if selected else {}
    return {
        "input_rows": str(len(input_rows)),
        "eligible_rows": str(len(validations)),
        "safe_eligible_rows": str(count_role(input_rows, "safe")),
        "validated_rows": str(counts.get("validated_local_walk", 0)),
        "safe_validated_rows": str(
            sum(
                row.get("status") == "validated_local_walk" and has_role(row, "safe")
                for row in validations
            )
        ),
        "read_kmer_safety_promoted_rows": str(
            sum(row.get("read_kmer_safety_promoted") == "true" for row in validations)
        ),
        "junction_slack_rows": str(
            sum(row.get("junction_slack_applied") == "true" for row in validations)
        ),
        "component_novel_pair_support_rejected_rows": str(
            sum(
                row.get("pre_junction_materialization_ready") == "true"
                and (
                    row.get("junction_read_kmer_safety_pass") == "true"
                    or row.get("junction_slack_applied") == "true"
                )
                and row.get("component_novel_pair_support_pass") == "false"
                for row in validations
            )
        ),
        "materialized_endpoint_guard_rejected_rows": str(
            sum(
                row.get("pre_junction_materialization_ready") == "true"
                and (
                    row.get("junction_read_kmer_safety_pass") == "true"
                    or row.get("junction_slack_applied") == "true"
                )
                and row.get("component_novel_pair_support_pass") == "true"
                and row.get("final_sequence_already_present") == "false"
                and row.get("materialized_endpoint_guard_pass") == "false"
                for row in validations
            )
        ),
        "exact_gap_validated_rows": str(
            sum(
                row.get("status") == "validated_local_walk"
                and row.get("bridge_matches_gap") == "true"
                for row in validations
            )
        ),
        "materialization_ready_rows": str(
            sum(row.get("materialization_ready") == "true" for row in validations)
        ),
        "existing_sequence_ready_rows": str(
            sum(
                row.get("pre_junction_materialization_ready") == "true"
                and (
                    row.get("junction_read_kmer_safety_pass") == "true"
                    or row.get("junction_slack_applied") == "true"
                )
                and row.get("final_sequence_already_present") == "true"
                for row in validations
            )
        ),
        "gap_shrink_ready_rows": str(
            sum(
                row.get("materialization_ready") == "true"
                and parse_int(row.get("gap_shrink_bases", "0")) > 0
                for row in validations
            )
        ),
        "read_kmer_safety_rejected_rows": str(
            sum(
                row.get("read_kmer_safety_pass") == "false"
                and (
                    row.get("status") == "validated_local_walk"
                    or (
                        args.allow_gap_shrink_stitches
                        and row.get("status") == "walk_length_mismatch"
                        and parse_int(row.get("gap_shrink_bases", "0")) > 0
                    )
                )
                for row in validations
            )
        ),
        "junction_read_kmer_safety_rejected_rows": str(
            sum(
                row.get("pre_junction_materialization_ready") == "true"
                and row.get("junction_read_kmer_safety_pass") == "false"
                and row.get("junction_slack_applied") == "false"
                for row in validations
            )
        ),
        "no_walk_rows": str(counts.get("no_local_walk", 0)),
        "ambiguous_rows": str(counts.get("ambiguous_local_walk", 0)),
        "length_mismatch_rows": str(counts.get("walk_length_mismatch", 0)),
        "seed_too_short_rows": str(counts.get("seed_too_short", 0)),
        "unsupported_orientation_rows": str(counts.get("unsupported_orientation", 0)),
        "state_limit_rows": str(counts.get("state_limit", 0)),
        "selected_rows": str(len(selected)),
        "top_gene": top.get("gene_id", ""),
        "top_transcript": top.get("transcripts", ""),
        "top_left_record": top.get("left_record", ""),
        "top_right_record": top.get("right_record", ""),
        "top_bridge_bases": top.get("bridge_bases", ""),
        "top_pair_support": top.get("pair_support", ""),
        "top_path_min_edge_count": top.get("read_support", ""),
        "walk_k": str(args.walk_k),
        "min_pair_support": str(args.min_pair_support),
        "min_path_edge_count": str(args.min_path_edge_count),
        "ready_min_path_edge_count": str(args.ready_min_path_edge_count),
        "allow_gap_shrink_stitches": "true" if args.allow_gap_shrink_stitches else "false",
        "max_gap_shrink_bases": str(args.max_gap_shrink_bases),
        "allow_read_kmer_safe": "true" if args.allow_read_kmer_safe else "false",
        "read_kmer_safety_k": str(args.read_kmer_safety_k),
        "max_bridge_novel_read_kmers": str(args.max_bridge_novel_read_kmers),
        "min_bridge_read_kmer_support_fraction": str(args.min_bridge_read_kmer_support_fraction),
        "junction_read_kmer_safety_k": str(args.junction_read_kmer_safety_k),
        "max_junction_novel_read_kmers": str(args.max_junction_novel_read_kmers),
        "min_junction_read_kmer_support_fraction": str(args.min_junction_read_kmer_support_fraction),
        "allow_pair_supported_junction_slack": (
            "true" if args.allow_pair_supported_junction_slack else "false"
        ),
        "junction_slack_min_pair_support": str(args.junction_slack_min_pair_support),
        "junction_slack_max_novel_read_kmers": str(args.junction_slack_max_novel_read_kmers),
        "junction_slack_min_read_kmer_support_fraction": str(
            args.junction_slack_min_read_kmer_support_fraction
        ),
        "low_pair_component_novel_pair_support_below": str(
            args.low_pair_component_novel_pair_support_below
        ),
        "component_novel_kmer_k": str(args.component_novel_kmer_k),
        "min_component_novel_pair_support": str(args.min_component_novel_pair_support),
        "min_low_pair_component_novel_pair_supported_kmers": str(
            args.min_low_pair_component_novel_pair_supported_kmers
        ),
        "min_low_pair_component_novel_pair_supported_fraction": str(
            args.min_low_pair_component_novel_pair_supported_fraction
        ),
        "min_materialized_endpoint_extension_bases": str(
            args.min_materialized_endpoint_extension_bases
        ),
        "max_extra_extension_bases": str(args.max_extra_extension_bases),
        "max_states": str(args.max_states),
        "validations_out": str(args.out),
        "selected_out": str(args.selected_out or ""),
    }


def count_role(rows: list[dict[str, str]], role: str) -> int:
    return sum(has_role(row, role) for row in rows)


def unique_join(values) -> str:
    return ";".join(sorted({value for value in values if value}))


def has_role(row: dict[str, str], role: str) -> bool:
    return role in row.get("guard_roles", "").split(";")


def materialized_endpoint_guard_pass(
    left_record: FastaRecord | None,
    right_record: FastaRecord | None,
    args: argparse.Namespace,
) -> bool:
    threshold = args.min_materialized_endpoint_extension_bases
    if threshold <= 0:
        return True
    return all(
        not is_materialized_terminal_extension(record)
        or materialized_terminal_extension_bases(record) >= threshold
        for record in (left_record, right_record)
    )


def is_materialized_terminal_extension(record: FastaRecord | None) -> bool:
    return header_value(record, "materialized_partial_terminal_extension") == "true"


def materialized_terminal_extension_bases(record: FastaRecord | None) -> int:
    if not is_materialized_terminal_extension(record):
        return 0
    return parse_int(header_value(record, "extension_bases") or "0")


def header_value(record: FastaRecord | None, key: str) -> str:
    if record is None:
        return ""
    prefix = f"{key}="
    for token in record.header.split():
        if token.startswith(prefix):
            return token[len(prefix) :]
    return ""


def read_fasta_by_name(path: Path) -> dict[str, FastaRecord]:
    return {record.name: record for record in read_fasta(path)}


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


def read_fastx(path: Path) -> list[str]:
    return [record.seq for record in read_fastx_records(path)]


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
        name = handle.readline().strip()
        if not name:
            return reads
        seq = handle.readline().strip().upper()
        plus = handle.readline()
        qual = handle.readline()
        if not seq or not plus or not qual:
            raise ValueError("truncated FASTQ record")
        reads.append(ReadRecord(name[1:] if name.startswith("@") else name, seq))


def read_fasta_records(handle) -> list[ReadRecord]:
    records: list[ReadRecord] = []
    name = ""
    parts: list[str] = []
    for raw in handle:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name:
                records.append(ReadRecord(name, "".join(parts).upper()))
                parts = []
            name = line[1:]
        else:
            parts.append(line)
    if name:
        records.append(ReadRecord(name, "".join(parts).upper()))
    return records


def build_component_kmer_set(
    records: Iterable[FastaRecord],
    k: int,
    scan_revcomp: bool,
) -> set[str]:
    if k <= 0:
        return set()
    out: set[str] = set()
    for record in records:
        for seq in oriented_reads(record.seq, scan_revcomp):
            out.update(kmers(seq, k))
    return out


def build_read_kmer_pair_counts(
    reads: Iterable[ReadRecord],
    k: int,
    scan_revcomp: bool,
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


def oriented_reads(seq: str, scan_revcomp: bool) -> list[str]:
    seq = seq.upper()
    if not scan_revcomp:
        return [seq]
    rc = reverse_complement(seq)
    return [seq] if rc == seq else [seq, rc]


def reverse_complement(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def orient_sequence(seq: str, orientation: str) -> str | None:
    orientation = orientation or "+"
    if orientation == "+":
        return seq.upper()
    if orientation == "-":
        return reverse_complement(seq.upper())
    return None


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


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


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except ValueError:
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
