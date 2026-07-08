#!/usr/bin/env python3
"""Probe de Bruijn local walks from partial terminal-extension targets."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


CANDIDATE_FIELDS = [
    "candidate_id",
    "label",
    "gene_id",
    "transcript",
    "guard_roles",
    "status",
    "terminal_action",
    "terminal_side",
    "gap_bases",
    "terminal_record",
    "record_orientation",
    "walk_k",
    "seed",
    "extension_bases",
    "gap_remaining_bases",
    "gap_closed_fraction",
    "extension_sequence",
    "path_min_edge_count",
    "walk_status",
    "walk_stop_reason",
    "branch_points",
    "branch_min_count_ratio",
    "branch_max_second_count",
    "branch_choice_counts",
    "branch_choice_kmers",
    "states_visited",
    "record_len",
    "extended_len",
    "extended_record_name",
    "terminal_walk_priority_score",
    "source_target_row",
]

SUMMARY_FIELDS = [
    "label",
    "selection_preset",
    "target_rows",
    "eligible_rows",
    "missing_record_rows",
    "unsupported_orientation_rows",
    "walk_candidate_rows",
    "safe_walk_candidate_rows",
    "regression_review_walk_candidate_rows",
    "calibration_walk_candidate_rows",
    "right_walk_candidate_rows",
    "left_walk_candidate_rows",
    "no_walk_rows",
    "ambiguous_rows",
    "dominant_branch_walk_candidate_rows",
    "single_edge_walk_candidate_rows",
    "gap_bounded_ambiguous_prefix_rows",
    "gap_fraction_filtered_rows",
    "top_gene",
    "top_transcript",
    "top_terminal_side",
    "top_terminal_record",
    "top_extension_bases",
    "top_gap_remaining_bases",
    "top_gap_closed_fraction",
    "top_path_min_edge_count",
    "top_branch_points",
    "top_branch_min_count_ratio",
    "top_branch_max_second_count",
    "walk_k",
    "min_edge_count",
    "min_extension_bases",
    "max_extension_bases",
    "min_gap_closed_fraction",
    "allow_dominant_branch",
    "max_dominant_branch_points",
    "min_dominant_branch_edge_count",
    "min_dominant_branch_count_ratio",
    "max_dominant_branch_second_count",
    "allow_gap_bounded_ambiguous_prefix",
    "max_ambiguous_prefix_gap_overrun_bases",
    "allow_dominant_ambiguous_prefix",
    "min_dominant_ambiguous_prefix_count_ratio",
    "max_dominant_ambiguous_prefix_second_count",
    "min_dominant_ambiguous_prefix_extension_bases",
    "min_dominant_ambiguous_prefix_gap_closed_fraction",
    "component_fasta",
    "left_reads",
    "right_reads",
    "out",
    "selected_out",
    "fasta_out",
    "union_fasta_out",
]


DNA_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


@dataclass(frozen=True)
class TerminalWalk:
    extension: str
    min_edge_count: int
    status: str
    stop_reason: str
    branch_points: int
    branch_min_count_ratio: float
    branch_max_second_count: int
    branch_choice_counts: str
    branch_choice_kmers: str
    states_visited: int


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--selection-preset",
        choices=["manual", "near-full-gap75", "near-full-gap75-branch-prefix35"],
        default="manual",
        help="named terminal-walk selection/tuning preset",
    )
    parser.add_argument("--terminal-targets", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--label", help="only probe target rows with this label")
    parser.add_argument("--side", choices=["left", "right", "both"], default="both")
    parser.add_argument("--left", required=True, type=Path, help="left FASTQ/FASTA reads")
    parser.add_argument("--right", required=True, type=Path, help="right FASTQ/FASTA reads")
    parser.add_argument("--walk-k", type=int, default=21)
    parser.add_argument("--min-edge-count", type=int, default=1)
    parser.add_argument("--min-extension-bases", type=int, default=1)
    parser.add_argument("--max-extension-bases", type=int, default=120)
    parser.add_argument(
        "--min-gap-closed-fraction",
        type=float,
        default=0.0,
        help="minimum fraction of the reported terminal gap that a walk extension must close",
    )
    parser.add_argument(
        "--allow-dominant-branch",
        action="store_true",
        help="continue through locally dominated branch points instead of marking them ambiguous",
    )
    parser.add_argument("--max-dominant-branch-points", type=int, default=1)
    parser.add_argument("--min-dominant-branch-edge-count", type=int, default=2)
    parser.add_argument("--min-dominant-branch-count-ratio", type=float, default=3.0)
    parser.add_argument(
        "--max-dominant-branch-second-count",
        type=int,
        default=-1,
        help=(
            "when non-negative, only continue through dominant branches whose "
            "second-best edge count is at most this value"
        ),
    )
    parser.add_argument(
        "--allow-gap-bounded-ambiguous-prefix",
        action="store_true",
        help=(
            "emit a right-side ambiguous walk prefix as a walk candidate when it "
            "can be trimmed to exactly close the reported terminal gap"
        ),
    )
    parser.add_argument(
        "--allow-dominant-ambiguous-prefix",
        action="store_true",
        help=(
            "emit a right-side ambiguous walk prefix when the final unresolved "
            "branch is strongly dominated by one outgoing k-mer"
        ),
    )
    parser.add_argument("--min-dominant-ambiguous-prefix-count-ratio", type=float, default=5.0)
    parser.add_argument("--max-dominant-ambiguous-prefix-second-count", type=int, default=1)
    parser.add_argument("--min-dominant-ambiguous-prefix-extension-bases", type=int, default=1)
    parser.add_argument(
        "--min-dominant-ambiguous-prefix-gap-closed-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--max-ambiguous-prefix-gap-overrun-bases",
        type=int,
        default=-1,
        help=(
            "when non-negative, only emit a gap-bounded ambiguous prefix if the "
            "observed unambiguous prefix exceeds the reported gap by at most this many bases"
        ),
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--selected-out",
        type=Path,
        help="write only selected walk_candidate rows after ranking/renaming",
    )
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument(
        "--union-fasta-out",
        type=Path,
        help="write the input component FASTA plus selected walk records with exact sequence deduplication",
    )
    parser.add_argument(
        "--scan-revcomp-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="add observed and reverse-complement read orientations to the graph",
    )
    args = parser.parse_args()
    apply_selection_preset(args)

    if args.walk_k <= 0:
        parser.error("--walk-k must be positive")
    if args.min_edge_count <= 0:
        parser.error("--min-edge-count must be positive")
    if args.min_extension_bases <= 0:
        parser.error("--min-extension-bases must be positive")
    if args.max_extension_bases < args.min_extension_bases:
        parser.error("--max-extension-bases must be at least --min-extension-bases")
    if not 0.0 <= args.min_gap_closed_fraction <= 1.0:
        parser.error("--min-gap-closed-fraction must be between 0 and 1")
    if args.max_dominant_branch_points < 0:
        parser.error("--max-dominant-branch-points must be non-negative")
    if args.min_dominant_branch_edge_count <= 0:
        parser.error("--min-dominant-branch-edge-count must be positive")
    if args.min_dominant_branch_count_ratio < 1.0:
        parser.error("--min-dominant-branch-count-ratio must be at least 1.0")
    if args.max_dominant_branch_second_count < -1:
        parser.error("--max-dominant-branch-second-count must be at least -1")
    if args.max_ambiguous_prefix_gap_overrun_bases < -1:
        parser.error("--max-ambiguous-prefix-gap-overrun-bases must be at least -1")
    if args.min_dominant_ambiguous_prefix_count_ratio < 1.0:
        parser.error("--min-dominant-ambiguous-prefix-count-ratio must be at least 1.0")
    if args.max_dominant_ambiguous_prefix_second_count < 0:
        parser.error("--max-dominant-ambiguous-prefix-second-count must be non-negative")
    if args.min_dominant_ambiguous_prefix_extension_bases < 1:
        parser.error("--min-dominant-ambiguous-prefix-extension-bases must be positive")
    if args.min_dominant_ambiguous_prefix_gap_closed_fraction < 0.0:
        parser.error("--min-dominant-ambiguous-prefix-gap-closed-fraction must be non-negative")

    component_records = read_fasta(args.component_fasta)
    records = {record.name: record for record in component_records}
    targets = [
        row
        for row in read_tsv(args.terminal_targets)
        if (not args.label or row.get("label", "") == args.label)
        and (args.side == "both" or row.get("terminal_side", "") == args.side)
    ]
    reads = read_fastx(args.left) + read_fastx(args.right)
    graph = build_kmer_graph(reads, args.walk_k, args.min_edge_count, args.scan_revcomp_reads)

    rows: list[dict[str, str]] = []
    extended_records: dict[str, FastaRecord] = {}
    counts = Counter()
    for row_index, row in enumerate(targets, start=1):
        out_row, extended = probe_row(row, row_index, records, graph, args)
        counts[out_row["status"]] += 1
        rows.append(out_row)
        if extended is not None:
            extended_records[out_row["source_target_row"]] = extended

    rows.sort(key=row_sort_key)
    for rank, row in enumerate(rows, start=1):
        if row.get("status") == "walk_candidate":
            row["candidate_id"] = f"partial_terminal_walk_{rank}"
            if row.get("extended_record_name"):
                row["extended_record_name"] = row["candidate_id"]

    selected_rows = [row for row in rows if row.get("status") == "walk_candidate"]
    write_tsv(args.out, rows, CANDIDATE_FIELDS)
    if args.selected_out:
        write_tsv(args.selected_out, selected_rows, CANDIDATE_FIELDS)
    selected_records = refresh_record_names(extended_records, rows)
    if args.fasta_out:
        write_fasta(args.fasta_out, selected_records)
    if args.union_fasta_out:
        write_fasta(args.union_fasta_out, dedupe_records(component_records + selected_records))
    write_tsv(args.summary_out, [summary_row(targets, rows, counts, args)], SUMMARY_FIELDS)
    return 0


def apply_selection_preset(args: argparse.Namespace) -> None:
    if args.selection_preset == "manual":
        return
    if args.selection_preset in {"near-full-gap75", "near-full-gap75-branch-prefix35"}:
        args.walk_k = 21
        args.min_edge_count = 1
        args.min_extension_bases = 1
        args.max_extension_bases = 300
        args.min_gap_closed_fraction = 0.75
        args.allow_dominant_branch = True
        args.max_dominant_branch_points = 2
        args.min_dominant_branch_edge_count = 2
        args.min_dominant_branch_count_ratio = 2.0
        args.allow_gap_bounded_ambiguous_prefix = True
        args.max_ambiguous_prefix_gap_overrun_bases = 20
    if args.selection_preset == "near-full-gap75-branch-prefix35":
        args.min_gap_closed_fraction = 0.35
        args.allow_dominant_ambiguous_prefix = True
        args.min_dominant_ambiguous_prefix_count_ratio = 5.0
        args.max_dominant_ambiguous_prefix_second_count = 1
        args.min_dominant_ambiguous_prefix_extension_bases = 20
        args.min_dominant_ambiguous_prefix_gap_closed_fraction = 0.35


def probe_row(
    row: dict[str, str],
    row_index: int,
    records: dict[str, FastaRecord],
    graph: dict[str, dict[str, int]],
    args: argparse.Namespace,
) -> tuple[dict[str, str], FastaRecord | None]:
    record = records.get(row.get("terminal_record", ""))
    if record is None:
        return result_row(row, row_index, "missing_record", "", empty_walk(), record, args), None
    terminal_seq = orient_sequence(record.seq, row.get("record_orientation", "+"))
    if terminal_seq is None:
        return (
            result_row(row, row_index, "unsupported_orientation", "", empty_walk(), record, args),
            None,
        )
    if len(terminal_seq) < args.walk_k:
        return result_row(row, row_index, "seed_too_short", "", empty_walk(), record, args), None

    side = row.get("terminal_side", "")
    if side == "left":
        walk_seed_seq = reverse_complement(terminal_seq)
        seed = walk_seed_seq[-args.walk_k :]
        walk = terminal_walk(graph, seed, args)
        extension = reverse_complement(walk.extension)
    else:
        seed = terminal_seq[-args.walk_k :]
        walk = terminal_walk(graph, seed, args)
        extension = walk.extension

    emitted_walk = gap_bounded_ambiguous_prefix(row, walk, extension, side, args)
    if emitted_walk is None:
        emitted_walk = dominant_ambiguous_prefix(row, walk, extension, side, args)
    emitted_extension = emitted_walk.extension if emitted_walk is not None else extension
    status = (
        "walk_candidate"
        if emitted_walk is not None
        or (walk.status == "walk" and len(extension) >= args.min_extension_bases)
        else "ambiguous_walk"
        if walk.status == "ambiguous"
        else "no_walk"
    )
    if status == "walk_candidate" and (
        gap_closed_fraction_value(row, emitted_extension) < args.min_gap_closed_fraction
    ):
        status = "gap_fraction_filtered"
    out = result_row(
        row,
        row_index,
        status,
        seed,
        emitted_walk or walk,
        record,
        args,
        emitted_extension,
    )
    if status != "walk_candidate":
        return out, None
    extended_seq = (
        emitted_extension + terminal_seq if side == "left" else terminal_seq + emitted_extension
    )
    return out, FastaRecord(extended_header(out, row, record), extended_seq)


def gap_bounded_ambiguous_prefix(
    row: dict[str, str],
    walk: TerminalWalk,
    extension: str,
    side: str,
    args: argparse.Namespace,
) -> TerminalWalk | None:
    if not args.allow_gap_bounded_ambiguous_prefix:
        return None
    if side != "right" or walk.status != "ambiguous":
        return None
    gap_bases = parse_int(row.get("gap_bases", "0"))
    if gap_bases < args.min_extension_bases:
        return None
    gap_overrun = len(extension) - gap_bases
    if gap_overrun < 0:
        return None
    if (
        args.max_ambiguous_prefix_gap_overrun_bases >= 0
        and gap_overrun > args.max_ambiguous_prefix_gap_overrun_bases
    ):
        return None
    stop_reason = "ambiguous_prefix_gap_bound"
    if walk.branch_points:
        stop_reason = f"dominant_branch_{stop_reason}"
    return TerminalWalk(
        extension[:gap_bases],
        walk.min_edge_count,
        "ambiguous_prefix",
        stop_reason,
        walk.branch_points,
        walk.branch_min_count_ratio,
        walk.branch_max_second_count,
        walk.branch_choice_counts,
        walk.branch_choice_kmers,
        walk.states_visited,
    )


def dominant_ambiguous_prefix(
    row: dict[str, str],
    walk: TerminalWalk,
    extension: str,
    side: str,
    args: argparse.Namespace,
) -> TerminalWalk | None:
    if not args.allow_dominant_ambiguous_prefix:
        return None
    if side != "right" or walk.status != "ambiguous":
        return None
    if len(extension) < args.min_dominant_ambiguous_prefix_extension_bases:
        return None
    if (
        gap_closed_fraction_value(row, extension)
        < args.min_dominant_ambiguous_prefix_gap_closed_fraction
    ):
        return None
    counts = parse_branch_choice_counts(walk.branch_choice_counts)
    if len(counts) < 2:
        return None
    top_count, second_count = counts[0], counts[1]
    if second_count > args.max_dominant_ambiguous_prefix_second_count:
        return None
    ratio = top_count / second_count if second_count else float("inf")
    if ratio < args.min_dominant_ambiguous_prefix_count_ratio:
        return None
    return TerminalWalk(
        extension,
        walk.min_edge_count,
        "ambiguous_prefix",
        "dominant_branch_ambiguous_prefix",
        walk.branch_points,
        min(walk.branch_min_count_ratio, ratio) if walk.branch_points else ratio,
        max(walk.branch_max_second_count, second_count),
        walk.branch_choice_counts,
        walk.branch_choice_kmers,
        walk.states_visited,
    )


def terminal_walk(
    graph: dict[str, dict[str, int]],
    seed: str,
    args: argparse.Namespace,
) -> TerminalWalk:
    node = seed
    extension = []
    min_edge = 10**9
    states = 0
    branch_points = 0
    min_branch_ratio = float("inf")
    max_second_count = 0
    for _ in range(args.max_extension_bases):
        states += 1
        outs = sorted(graph.get(node, {}).items(), key=lambda item: (-item[1], item[0]))
        if not outs:
            break
        if len(outs) > 1:
            top_count = outs[0][1]
            second_count = outs[1][1]
            ratio = top_count / second_count if second_count else float("inf")
            if (
                not args.allow_dominant_branch
                or branch_points >= args.max_dominant_branch_points
                or top_count < args.min_dominant_branch_edge_count
                or ratio < args.min_dominant_branch_count_ratio
                or (
                    args.max_dominant_branch_second_count >= 0
                    and second_count > args.max_dominant_branch_second_count
                )
            ):
                return TerminalWalk(
                    "".join(extension),
                    min_edge if extension else 0,
                    "ambiguous",
                    "branch",
                    branch_points,
                    min_branch_ratio if branch_points else 0.0,
                    max_second_count,
                    branch_choice_counts(outs),
                    branch_choice_kmers(outs),
                    states,
                )
            branch_points += 1
            min_branch_ratio = min(min_branch_ratio, ratio)
            max_second_count = max(max_second_count, second_count)
        next_node, count = outs[0]
        extension.append(next_node[-1])
        min_edge = min(min_edge, count)
        node = next_node
    stop_reason = "max_extension" if len(extension) == args.max_extension_bases else "dead_end"
    if branch_points:
        stop_reason = f"dominant_branch_{stop_reason}"
    return TerminalWalk(
        "".join(extension),
        min_edge if extension else 0,
        "walk" if extension else "no_walk",
        stop_reason,
        branch_points,
        min_branch_ratio if branch_points else 0.0,
        max_second_count,
        "",
        "",
        states,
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
        left: {right: count for right, count in rights.items() if count >= min_edge_count}
        for left, rights in counts.items()
    }


def result_row(
    row: dict[str, str],
    row_index: int,
    status: str,
    seed: str,
    walk: TerminalWalk,
    record: FastaRecord | None,
    args: argparse.Namespace,
    extension: str | None = None,
) -> dict[str, str]:
    extension = walk.extension if extension is None else extension
    record_len = len(record.seq) if record else 0
    extended_len = record_len + len(extension) if status == "walk_candidate" else 0
    report_extension = status in {"walk_candidate", "gap_fraction_filtered"}
    return {
        "candidate_id": f"target_row_{row_index}",
        "label": row.get("label", args.label or ""),
        "gene_id": row.get("gene_id", ""),
        "transcript": row.get("transcript", ""),
        "guard_roles": row.get("guard_roles", ""),
        "status": status,
        "terminal_action": row.get("terminal_action", ""),
        "terminal_side": row.get("terminal_side", ""),
        "gap_bases": row.get("gap_bases", ""),
        "terminal_record": row.get("terminal_record", ""),
        "record_orientation": row.get("record_orientation", ""),
        "walk_k": str(args.walk_k),
        "seed": seed,
        "extension_bases": str(len(extension) if report_extension else 0),
        "gap_remaining_bases": gap_remaining_from_extension(row, extension)
        if report_extension
        else "",
        "gap_closed_fraction": f"{gap_closed_fraction_value(row, extension):.12g}"
        if report_extension
        else "",
        "extension_sequence": extension if report_extension else "",
        "path_min_edge_count": str(walk.min_edge_count if report_extension else 0),
        "walk_status": walk.status,
        "walk_stop_reason": walk.stop_reason,
        "branch_points": str(walk.branch_points),
        "branch_min_count_ratio": (
            f"{walk.branch_min_count_ratio:.12g}" if walk.branch_points else ""
        ),
        "branch_max_second_count": str(
            walk.branch_max_second_count if walk.branch_points else 0
        ),
        "branch_choice_counts": walk.branch_choice_counts,
        "branch_choice_kmers": walk.branch_choice_kmers,
        "states_visited": str(walk.states_visited),
        "record_len": str(record_len),
        "extended_len": str(extended_len),
        "extended_record_name": "candidate" if status == "walk_candidate" else "",
        "terminal_walk_priority_score": priority_score(row, status, walk, extension),
        "source_target_row": str(row_index),
    }


def priority_score(
    row: dict[str, str],
    status: str,
    walk: TerminalWalk,
    extension: str,
) -> str:
    status_bonus = 1000.0 if status == "walk_candidate" else 0.0
    role_bonus = 100.0 if "safe" in row.get("guard_roles", "").split(";") else 0.0
    gap = parse_int(row.get("gap_bases", "0"))
    coverage = parse_float(row.get("interval_coverage", "0"))
    kmer = parse_float(row.get("kmer_coverage", "0"))
    score = (
        status_bonus
        + role_bonus
        + len(extension) * 2.0
        + walk.min_edge_count * 10.0
        + coverage * 100.0
        + kmer * 25.0
        - gap / 100.0
    )
    return f"{score:.6f}"


def branch_choice_counts(outs: list[tuple[str, int]]) -> str:
    return ";".join(str(count) for _, count in outs)


def branch_choice_kmers(outs: list[tuple[str, int]]) -> str:
    return ";".join(kmer for kmer, _ in outs)


def parse_branch_choice_counts(value: str) -> list[int]:
    out = []
    for part in value.split(";"):
        if not part:
            continue
        out.append(parse_int(part))
    return out


def summary_row(
    targets: list[dict[str, str]],
    rows: list[dict[str, str]],
    counts: Counter[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    selected = [row for row in rows if row.get("status") == "walk_candidate"]
    top = selected[0] if selected else {}
    return {
        "label": args.label or unique_join(row.get("label", "") for row in targets),
        "selection_preset": args.selection_preset,
        "target_rows": str(len(targets)),
        "eligible_rows": str(
            len(targets)
            - counts.get("missing_record", 0)
            - counts.get("unsupported_orientation", 0)
        ),
        "missing_record_rows": str(counts.get("missing_record", 0)),
        "unsupported_orientation_rows": str(counts.get("unsupported_orientation", 0)),
        "walk_candidate_rows": str(counts.get("walk_candidate", 0)),
        "safe_walk_candidate_rows": str(count_role(selected, "safe")),
        "regression_review_walk_candidate_rows": str(count_role(selected, "regression_review")),
        "calibration_walk_candidate_rows": str(count_role(selected, "calibration")),
        "right_walk_candidate_rows": str(
            sum(row.get("terminal_side") == "right" for row in selected)
        ),
        "left_walk_candidate_rows": str(
            sum(row.get("terminal_side") == "left" for row in selected)
        ),
        "no_walk_rows": str(counts.get("no_walk", 0)),
        "ambiguous_rows": str(counts.get("ambiguous_walk", 0)),
        "dominant_branch_walk_candidate_rows": str(
            sum(parse_int(row.get("branch_points", "0")) > 0 for row in selected)
        ),
        "single_edge_walk_candidate_rows": str(
            sum(parse_int(row.get("path_min_edge_count", "0")) == 1 for row in selected)
        ),
        "gap_bounded_ambiguous_prefix_rows": str(
            sum(
                row.get("walk_stop_reason", "").endswith("ambiguous_prefix_gap_bound")
                for row in selected
            )
        ),
        "gap_fraction_filtered_rows": str(counts.get("gap_fraction_filtered", 0)),
        "top_gene": top.get("gene_id", ""),
        "top_transcript": top.get("transcript", ""),
        "top_terminal_side": top.get("terminal_side", ""),
        "top_terminal_record": top.get("terminal_record", ""),
        "top_extension_bases": top.get("extension_bases", ""),
        "top_gap_remaining_bases": gap_remaining(top),
        "top_gap_closed_fraction": gap_closed_fraction(top),
        "top_path_min_edge_count": top.get("path_min_edge_count", ""),
        "top_branch_points": top.get("branch_points", ""),
        "top_branch_min_count_ratio": top.get("branch_min_count_ratio", ""),
        "top_branch_max_second_count": top.get("branch_max_second_count", ""),
        "walk_k": str(args.walk_k),
        "min_edge_count": str(args.min_edge_count),
        "min_extension_bases": str(args.min_extension_bases),
        "max_extension_bases": str(args.max_extension_bases),
        "min_gap_closed_fraction": str(args.min_gap_closed_fraction),
        "allow_dominant_branch": "true" if args.allow_dominant_branch else "false",
        "max_dominant_branch_points": str(args.max_dominant_branch_points),
        "min_dominant_branch_edge_count": str(args.min_dominant_branch_edge_count),
        "min_dominant_branch_count_ratio": str(args.min_dominant_branch_count_ratio),
        "max_dominant_branch_second_count": str(args.max_dominant_branch_second_count),
        "allow_gap_bounded_ambiguous_prefix": (
            "true" if args.allow_gap_bounded_ambiguous_prefix else "false"
        ),
        "max_ambiguous_prefix_gap_overrun_bases": str(
            args.max_ambiguous_prefix_gap_overrun_bases
        ),
        "allow_dominant_ambiguous_prefix": (
            "true" if args.allow_dominant_ambiguous_prefix else "false"
        ),
        "min_dominant_ambiguous_prefix_count_ratio": str(
            args.min_dominant_ambiguous_prefix_count_ratio
        ),
        "max_dominant_ambiguous_prefix_second_count": str(
            args.max_dominant_ambiguous_prefix_second_count
        ),
        "min_dominant_ambiguous_prefix_extension_bases": str(
            args.min_dominant_ambiguous_prefix_extension_bases
        ),
        "min_dominant_ambiguous_prefix_gap_closed_fraction": str(
            args.min_dominant_ambiguous_prefix_gap_closed_fraction
        ),
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "out": str(args.out),
        "selected_out": str(args.selected_out or ""),
        "fasta_out": str(args.fasta_out or ""),
        "union_fasta_out": str(args.union_fasta_out or ""),
    }


def row_sort_key(row: dict[str, str]) -> tuple[float, int, int, str, str]:
    return (
        -parse_float(row.get("terminal_walk_priority_score", "0")),
        parse_int(row.get("gap_bases", "0")),
        -parse_int(row.get("extension_bases", "0")),
        row.get("transcript", ""),
        row.get("terminal_side", ""),
    )


def refresh_record_names(
    records: dict[str, FastaRecord],
    rows: list[dict[str, str]],
) -> list[FastaRecord]:
    out: list[FastaRecord] = []
    for row in rows:
        if row.get("status") != "walk_candidate":
            continue
        record = records.get(row.get("source_target_row", ""))
        if record is None:
            continue
        header = re.sub(r"^\S+", row.get("candidate_id", ""), record.header, count=1)
        out.append(FastaRecord(header, record.seq))
    return out


def dedupe_records(records: list[FastaRecord]) -> list[FastaRecord]:
    out = []
    seen = set()
    for record in records:
        if record.seq in seen:
            continue
        seen.add(record.seq)
        out.append(record)
    return out


def extended_header(
    row_out: dict[str, str],
    row: dict[str, str],
    record: FastaRecord,
) -> str:
    return (
        f"{row_out['extended_record_name']} len={row_out['extended_len']}"
        f" materialized_partial_terminal_walk=true"
        f" label={row_out['label']}"
        f" gene_id={row_out['gene_id']}"
        f" transcript={row_out['transcript']}"
        f" terminal_record={record.name}"
        f" terminal_side={row_out['terminal_side']}"
        f" gap_bases={row.get('gap_bases', '')}"
        f" walk_k={row_out['walk_k']}"
        f" extension_bases={row_out['extension_bases']}"
        f" path_min_edge_count={row_out['path_min_edge_count']}"
        f" branch_points={row_out['branch_points']}"
    )


def empty_walk() -> TerminalWalk:
    return TerminalWalk("", 0, "no_walk", "", 0, 0.0, 0, "", "", 0)


def count_role(rows: list[dict[str, str]], role: str) -> int:
    return sum(role in row.get("guard_roles", "").split(";") for row in rows)


def unique_join(values) -> str:
    return ";".join(sorted({value for value in values if value}))


def gap_remaining(row: dict[str, str]) -> str:
    if not row:
        return ""
    return str(
        max(
            0,
            parse_int(row.get("gap_bases", "0"))
            - parse_int(row.get("extension_bases", "0")),
        )
    )


def gap_closed_fraction(row: dict[str, str]) -> str:
    if not row:
        return ""
    gap = parse_int(row.get("gap_bases", "0"))
    if gap <= 0:
        return "0"
    closed = min(gap, parse_int(row.get("extension_bases", "0")))
    return f"{closed / gap:.12g}"


def gap_closed_fraction_value(row: dict[str, str], extension: str) -> float:
    gap = parse_int(row.get("gap_bases", "0"))
    if gap <= 0:
        return 0.0
    return min(gap, len(extension)) / gap


def gap_remaining_from_extension(row: dict[str, str], extension: str) -> str:
    return str(max(0, parse_int(row.get("gap_bases", "0")) - len(extension)))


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
    with open_text_maybe_gzip(path) as handle:
        first = handle.readline()
        if not first:
            return []
        handle.seek(0)
        if first.startswith("@"):
            return read_fastq_sequences(handle)
        return read_fasta_sequences(handle)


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


def oriented_reads(seq: str, scan_revcomp: bool) -> list[str]:
    seq = seq.upper()
    if not scan_revcomp:
        return [seq]
    rc = reverse_complement(seq)
    return [seq] if rc == seq else [seq, rc]


def reverse_complement(seq: str) -> str:
    return seq.translate(DNA_COMPLEMENT)[::-1]


def orient_sequence(seq: str, orientation: str) -> str | None:
    orientation = orientation or "+"
    seq = seq.upper()
    if orientation == "+":
        return seq
    if orientation == "-":
        return reverse_complement(seq)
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


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for offset in range(0, len(record.seq), 80):
                handle.write(record.seq[offset : offset + 80] + "\n")


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except ValueError:
        return 0


def parse_float(raw: str) -> float:
    try:
        return float(raw)
    except ValueError:
        return 0.0


if __name__ == "__main__":
    raise SystemExit(main())
