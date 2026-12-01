#!/usr/bin/env python3
"""Probe mate-pair support near partial terminal boundaries."""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from probe_partial_internal_pair_windows import (
    build_pair_kmer_index,
    count_role,
    parse_float,
    parse_int,
    read_fastx,
    read_fasta_by_name,
    read_tsv,
    unique_join,
    write_tsv,
)


WINDOW_FIELDS = [
    "row_id",
    "label",
    "gene_id",
    "transcript",
    "guard_roles",
    "target_status",
    "status",
    "terminal_action",
    "terminal_side",
    "gap_bases",
    "terminal_record",
    "record_orientation",
    "anchor_bases",
    "terminal_anchor_offset",
    "boundary_kmer",
    "pair_support",
    "exact_boundary_pair_support",
    "window_pair_support_gain",
    "supported_window_count",
    "pair_support_profile",
    "record_len",
    "terminal_pair_priority_score",
    "source_target_row",
]

SUMMARY_FIELDS = [
    "label",
    "target_rows",
    "eligible_rows",
    "missing_record_rows",
    "unsupported_orientation_rows",
    "seed_too_short_rows",
    "full_status_target_rows",
    "full_status_eligible_rows",
    "terminal_pair_window_candidate_rows",
    "full_status_terminal_pair_window_candidate_rows",
    "safe_terminal_pair_window_candidate_rows",
    "regression_review_terminal_pair_window_candidate_rows",
    "calibration_terminal_pair_window_candidate_rows",
    "left_terminal_pair_window_candidate_rows",
    "right_terminal_pair_window_candidate_rows",
    "exact_boundary_pair_supported_rows",
    "full_status_exact_boundary_pair_supported_rows",
    "window_only_pair_supported_rows",
    "full_status_window_only_pair_supported_rows",
    "unsupported_rows",
    "top_gene",
    "top_transcript",
    "top_terminal_side",
    "top_terminal_record",
    "top_pair_support",
    "top_anchor_bases",
    "top_terminal_anchor_offset",
    "top_gap_bases",
    "min_anchor",
    "max_anchor",
    "max_terminal_offset",
    "prefer_exact_boundary",
    "min_pair_support",
    "component_fasta",
    "left_reads",
    "right_reads",
    "out",
]


@dataclass(frozen=True)
class TerminalSupport:
    pair_support: int
    anchor_bases: int
    terminal_anchor_offset: int
    boundary_kmer: str
    exact_boundary_pair_support: int
    supported_window_count: int
    pair_support_profile: str

    @property
    def window_pair_support_gain(self) -> int:
        return max(0, self.pair_support - self.exact_boundary_pair_support)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--terminal-targets", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--label", help="only probe target rows with this label")
    parser.add_argument("--side", choices=["left", "right", "both"], default="both")
    parser.add_argument("--left", required=True, type=Path, help="left FASTQ/FASTA reads")
    parser.add_argument("--right", required=True, type=Path, help="right FASTQ/FASTA reads")
    parser.add_argument("--min-anchor", type=int, default=21)
    parser.add_argument("--max-anchor", type=int, default=31)
    parser.add_argument("--max-terminal-offset", type=int, default=100)
    parser.add_argument(
        "--prefer-exact-boundary",
        action="store_true",
        help=(
            "when the terminal boundary itself has paired support, report that "
            "boundary even if an internal window has higher support"
        ),
    )
    parser.add_argument("--min-pair-support", type=int, default=1)
    parser.add_argument("--max-profile-entries", type=int, default=20)
    parser.add_argument(
        "--scan-revcomp-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="index each read in observed and reverse-complement orientation",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    args = parser.parse_args()

    if args.min_anchor <= 0:
        parser.error("--min-anchor must be positive")
    if args.max_anchor < args.min_anchor:
        parser.error("--max-anchor must be at least --min-anchor")
    if args.max_terminal_offset < 0:
        parser.error("--max-terminal-offset must be non-negative")
    if args.min_pair_support <= 0:
        parser.error("--min-pair-support must be positive")

    records = read_fasta_by_name(args.component_fasta)
    targets = [
        row
        for row in read_tsv(args.terminal_targets)
        if (not args.label or row.get("label", "") == args.label)
        and (args.side == "both" or row.get("terminal_side", "") == args.side)
    ]
    left_reads = read_fastx(args.left)
    right_reads = read_fastx(args.right)
    pair_index = build_pair_kmer_index(
        list(zip(left_reads, right_reads, strict=True)),
        args.min_anchor,
        args.max_anchor,
        args.scan_revcomp_reads,
    )

    rows: list[dict[str, str]] = []
    counters = Counter()
    for row_index, row in enumerate(targets, start=1):
        out = probe_row(row, row_index, records, pair_index, args)
        counters[out["status"]] += 1
        rows.append(out)
    rows.sort(key=row_sort_key)
    for rank, row in enumerate(rows, start=1):
        row["row_id"] = f"terminal_pair_window_{rank}"

    write_tsv(args.out, rows, WINDOW_FIELDS)
    write_tsv(args.summary_out, [summary_row(targets, rows, counters, args)], SUMMARY_FIELDS)
    return 0


def probe_row(
    row: dict[str, str],
    row_index: int,
    records,
    pair_index,
    args: argparse.Namespace,
) -> dict[str, str]:
    record = records.get(row.get("terminal_record", ""))
    if record is None:
        return result_row(row, row_index, "missing_record", empty_support(), 0)
    if row.get("record_orientation", "+") != "+":
        return result_row(
            row, row_index, "unsupported_orientation", empty_support(), len(record.seq)
        )
    if len(record.seq) < args.min_anchor:
        return result_row(row, row_index, "seed_too_short", empty_support(), len(record.seq))

    support = best_terminal_support(
        record.seq,
        row.get("terminal_side", ""),
        pair_index,
        args.min_anchor,
        args.max_anchor,
        args.max_terminal_offset,
        args.prefer_exact_boundary,
        args.max_profile_entries,
    )
    status = (
        "terminal_pair_window_candidate"
        if support.pair_support >= args.min_pair_support
        else "unsupported"
    )
    return result_row(row, row_index, status, support, len(record.seq))


def best_terminal_support(
    seq: str,
    side: str,
    pair_index,
    min_anchor: int,
    max_anchor: int,
    max_terminal_offset: int,
    prefer_exact_boundary: bool,
    max_profile_entries: int,
) -> TerminalSupport:
    best = empty_support()
    exact_best = empty_support()
    supported_window_count = 0
    profile: list[tuple[int, int, int, str]] = []
    for anchor in range(min_anchor, max_anchor + 1):
        if len(seq) < anchor:
            continue
        index = pair_index.get(anchor, {})
        max_offset = min(max_terminal_offset, len(seq) - anchor)
        for offset in range(0, max_offset + 1):
            kmer = terminal_kmer(seq, side, anchor, offset)
            if not kmer:
                continue
            support = len(index.get(kmer, set()))
            if support <= 0:
                continue
            supported_window_count += 1
            profile.append((support, anchor, offset, kmer))
            candidate = TerminalSupport(
                pair_support=support,
                anchor_bases=anchor,
                terminal_anchor_offset=offset,
                boundary_kmer=kmer,
                exact_boundary_pair_support=0,
                supported_window_count=0,
                pair_support_profile="",
            )
            if offset == 0 and support_rank(candidate) > support_rank(exact_best):
                exact_best = candidate
            if support_rank(candidate) > support_rank(best):
                best = candidate
    if best.pair_support <= 0:
        return best
    chosen = exact_best if prefer_exact_boundary and exact_best.pair_support > 0 else best
    profile.sort(key=lambda item: (-item[0], -item[1], item[2], item[3]))
    return TerminalSupport(
        pair_support=chosen.pair_support,
        anchor_bases=chosen.anchor_bases,
        terminal_anchor_offset=chosen.terminal_anchor_offset,
        boundary_kmer=chosen.boundary_kmer,
        exact_boundary_pair_support=exact_best.pair_support,
        supported_window_count=supported_window_count,
        pair_support_profile=";".join(
            f"{anchor}:{offset}:{support}:{kmer}"
            for support, anchor, offset, kmer in profile[:max_profile_entries]
        ),
    )


def terminal_kmer(seq: str, side: str, anchor: int, offset: int) -> str:
    if side == "left":
        return seq[offset : offset + anchor]
    if side == "right":
        end = len(seq) - offset
        start = end - anchor
        if start < 0:
            return ""
        return seq[start:end]
    return ""


def result_row(
    row: dict[str, str],
    row_index: int,
    status: str,
    support: TerminalSupport,
    record_len: int,
) -> dict[str, str]:
    return {
        "row_id": f"target_row_{row_index}",
        "label": row.get("label", ""),
        "gene_id": row.get("gene_id", ""),
        "transcript": row.get("transcript", ""),
        "guard_roles": row.get("guard_roles", ""),
        "target_status": row.get("status", ""),
        "status": status,
        "terminal_action": row.get("terminal_action", ""),
        "terminal_side": row.get("terminal_side", ""),
        "gap_bases": row.get("gap_bases", ""),
        "terminal_record": row.get("terminal_record", ""),
        "record_orientation": row.get("record_orientation", ""),
        "anchor_bases": str(support.anchor_bases),
        "terminal_anchor_offset": str(support.terminal_anchor_offset),
        "boundary_kmer": support.boundary_kmer,
        "pair_support": str(support.pair_support),
        "exact_boundary_pair_support": str(support.exact_boundary_pair_support),
        "window_pair_support_gain": str(support.window_pair_support_gain),
        "supported_window_count": str(support.supported_window_count),
        "pair_support_profile": support.pair_support_profile,
        "record_len": str(record_len),
        "terminal_pair_priority_score": priority_score(row, status, support),
        "source_target_row": str(row_index),
    }


def priority_score(row: dict[str, str], status: str, support: TerminalSupport) -> str:
    status_bonus = 1000.0 if status == "terminal_pair_window_candidate" else 0.0
    role_bonus = 100.0 if "safe" in row.get("guard_roles", "").split(";") else 0.0
    coverage = parse_float(row.get("interval_coverage", "0"))
    kmer = parse_float(row.get("kmer_coverage", "0"))
    gap = parse_int(row.get("gap_bases", "0"))
    score = (
        status_bonus
        + role_bonus
        + support.pair_support * 10.0
        + support.anchor_bases
        + coverage * 100.0
        + kmer * 25.0
        - support.terminal_anchor_offset / 10.0
        - gap / 100.0
    )
    return f"{score:.6f}"


def support_rank(support: TerminalSupport) -> tuple[int, int, int]:
    return (
        support.pair_support,
        support.anchor_bases,
        -support.terminal_anchor_offset,
    )


def row_sort_key(row: dict[str, str]) -> tuple[float, int, str, str, str]:
    return (
        -parse_float(row.get("terminal_pair_priority_score", "0")),
        parse_int(row.get("gap_bases", "0")),
        row.get("gene_id", ""),
        row.get("transcript", ""),
        row.get("terminal_side", ""),
    )


def summary_row(
    targets: list[dict[str, str]],
    rows: list[dict[str, str]],
    counters: Counter,
    args: argparse.Namespace,
) -> dict[str, str]:
    candidates = [row for row in rows if row.get("status") == "terminal_pair_window_candidate"]
    full_rows = [row for row in rows if row.get("target_status") == "full"]
    full_candidates = [
        row for row in candidates if row.get("target_status") == "full"
    ]
    top = candidates[0] if candidates else {}
    return {
        "label": args.label or unique_join(row.get("label", "") for row in targets),
        "target_rows": str(len(targets)),
        "eligible_rows": str(
            len(targets)
            - counters.get("missing_record", 0)
            - counters.get("unsupported_orientation", 0)
            - counters.get("seed_too_short", 0)
        ),
        "missing_record_rows": str(counters.get("missing_record", 0)),
        "unsupported_orientation_rows": str(counters.get("unsupported_orientation", 0)),
        "seed_too_short_rows": str(counters.get("seed_too_short", 0)),
        "full_status_target_rows": str(
            sum(row.get("status") == "full" for row in targets)
        ),
        "full_status_eligible_rows": str(
            sum(
                row.get("target_status") == "full"
                and row.get("status")
                not in {"missing_record", "unsupported_orientation", "seed_too_short"}
                for row in rows
            )
        ),
        "terminal_pair_window_candidate_rows": str(len(candidates)),
        "full_status_terminal_pair_window_candidate_rows": str(len(full_candidates)),
        "safe_terminal_pair_window_candidate_rows": str(count_role(candidates, "safe")),
        "regression_review_terminal_pair_window_candidate_rows": str(
            count_role(candidates, "regression_review")
        ),
        "calibration_terminal_pair_window_candidate_rows": str(
            count_role(candidates, "calibration")
        ),
        "left_terminal_pair_window_candidate_rows": str(
            sum(row.get("terminal_side") == "left" for row in candidates)
        ),
        "right_terminal_pair_window_candidate_rows": str(
            sum(row.get("terminal_side") == "right" for row in candidates)
        ),
        "exact_boundary_pair_supported_rows": str(
            sum(parse_int(row.get("exact_boundary_pair_support", "0")) > 0 for row in rows)
        ),
        "full_status_exact_boundary_pair_supported_rows": str(
            sum(
                parse_int(row.get("exact_boundary_pair_support", "0")) > 0
                for row in full_rows
            )
        ),
        "window_only_pair_supported_rows": str(
            sum(
                row.get("status") == "terminal_pair_window_candidate"
                and parse_int(row.get("exact_boundary_pair_support", "0")) == 0
                for row in rows
            )
        ),
        "full_status_window_only_pair_supported_rows": str(
            sum(
                row.get("status") == "terminal_pair_window_candidate"
                and row.get("target_status") == "full"
                and parse_int(row.get("exact_boundary_pair_support", "0")) == 0
                for row in rows
            )
        ),
        "unsupported_rows": str(counters.get("unsupported", 0)),
        "top_gene": top.get("gene_id", ""),
        "top_transcript": top.get("transcript", ""),
        "top_terminal_side": top.get("terminal_side", ""),
        "top_terminal_record": top.get("terminal_record", ""),
        "top_pair_support": top.get("pair_support", ""),
        "top_anchor_bases": top.get("anchor_bases", ""),
        "top_terminal_anchor_offset": top.get("terminal_anchor_offset", ""),
        "top_gap_bases": top.get("gap_bases", ""),
        "min_anchor": str(args.min_anchor),
        "max_anchor": str(args.max_anchor),
        "max_terminal_offset": str(args.max_terminal_offset),
        "prefer_exact_boundary": str(bool(args.prefer_exact_boundary)).lower(),
        "min_pair_support": str(args.min_pair_support),
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "out": str(args.out),
    }


def empty_support() -> TerminalSupport:
    return TerminalSupport(
        pair_support=0,
        anchor_bases=0,
        terminal_anchor_offset=0,
        boundary_kmer="",
        exact_boundary_pair_support=0,
        supported_window_count=0,
        pair_support_profile="",
    )


if __name__ == "__main__":
    raise SystemExit(main())
