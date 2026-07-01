#!/usr/bin/env python3
"""Summarize transcript-level recall failure modes from evaluator detail TSVs."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Case:
    label: str
    per_transcript: Path
    per_record: Path | None


@dataclass(frozen=True)
class Completion:
    bucket: str
    action: str
    missing_side: str
    recovered: bool
    full_kmer: bool
    hit_partial: bool
    high_coverage_partial: bool
    near_full_partial: bool
    terminal_side: str
    left_gap: int
    right_gap: int
    terminal_gap: int
    internal_gap: int
    uncovered: int


BASE_FIELDS = [
    "label",
    "per_transcript",
    "per_record",
    "transcripts",
    "full_or_contained_transcripts",
    "full_or_contained_recall",
    "full_interval_transcripts",
    "truth_contained_transcripts",
    "full_kmer_transcripts",
    "full_kmer_not_full_or_contained",
    "missing_full_kmer_transcripts",
    "partial_full_kmer_transcripts",
    "no_hit_transcripts",
    "terminal_near_miss_transcripts",
    "terminal_near_miss_left_transcripts",
    "terminal_near_miss_right_transcripts",
    "terminal_near_miss_both_transcripts",
    "terminal_truncation_transcripts",
    "terminal_truncation_left_transcripts",
    "terminal_truncation_right_transcripts",
    "terminal_truncation_both_transcripts",
    "internal_or_mixed_partial_transcripts",
    "low_coverage_hit_transcripts",
    "mean_interval_coverage",
    "mean_kmer_coverage",
    "mean_left_gap_bases",
    "mean_right_gap_bases",
    "mean_largest_gap_bases",
    "fragment_weighted_full_or_contained_recall",
    "expression_weighted_full_or_contained_recall",
]

COMPLETION_FIELDS = [
    "completion_hit_partial_transcripts",
    "completion_high_coverage_partial_transcripts",
    "completion_near_full_partial_transcripts",
    "completion_extend_transcripts",
    "completion_extend_left_transcripts",
    "completion_extend_right_transcripts",
    "completion_extend_both_transcripts",
    "completion_extend_then_stitch_transcripts",
    "completion_stitch_bridge_transcripts",
    "completion_kmer_ordering_transcripts",
    "completion_missing_sequence_transcripts",
    "completion_low_coverage_expand_transcripts",
    "completion_no_hit_full_kmer_transcripts",
    "completion_residual_gap_bases",
    "completion_terminal_gap_bases",
    "completion_internal_gap_bases",
    "completion_mean_residual_gap_bases",
    "completion_mean_terminal_gap_bases",
    "completion_mean_internal_gap_bases",
]

RECORD_FIELDS = [
    "records",
    "record_uncontained",
    "record_uncontained_novel_kmer",
    "record_uncontained_truth_kmer_supported",
    "record_kmer_multi_gene",
    "record_kmer_multi_copy_group",
    "record_copy_ambiguous",
]

OPPORTUNITY_FIELDS = [
    "label",
    "transcript",
    "gene_id",
    "copy_group",
    "length",
    "fragment_count",
    "expression_weight",
    "status",
    "completion_bucket",
    "primary_completion_action",
    "missing_side",
    "interval_coverage",
    "kmer_coverage",
    "full_kmer",
    "high_coverage_partial",
    "near_full_partial",
    "hit_contigs",
    "left_gap_bases",
    "right_gap_bases",
    "terminal_gap_bases",
    "internal_gap_bases",
    "largest_gap_bases",
    "uncovered_bases",
    "covered_intervals",
    "hits",
]

OPPORTUNITY_PLAN_FIELDS = [
    "label",
    "completion_family",
    "completion_bucket",
    "primary_completion_action",
    "missing_side",
    "priority_rank",
    "transcripts",
    "high_coverage_partial_transcripts",
    "near_full_partial_transcripts",
    "full_kmer_transcripts",
    "hit_contigs_sum",
    "fragment_count_sum",
    "expression_weight_sum",
    "total_uncovered_bases",
    "total_terminal_gap_bases",
    "total_internal_gap_bases",
    "mean_interval_coverage",
    "mean_kmer_coverage",
    "mean_uncovered_bases",
    "mean_terminal_gap_bases",
    "mean_internal_gap_bases",
    "backlog_metric",
    "candidate_delta_gate",
    "required_summary_sum_delta",
    "suggested_next_step",
]

COMPLETION_FAMILIES = {
    "terminal_extend": "extend",
    "terminal_extend_then_stitch": "extend_then_stitch",
    "stitch_bridge": "stitch_bridge",
    "kmer_ordering": "stitch_bridge",
    "low_coverage_expand": "expand",
    "no_hit_kmer_full": "recover_missing_kmer",
    "no_hit": "collect_evidence",
}

BACKLOG_METRICS = {
    "terminal_extend": "recall_failure_completion_extend_transcripts",
    "terminal_extend_then_stitch": "recall_failure_completion_extend_then_stitch_transcripts",
    "stitch_bridge": "recall_failure_completion_stitch_bridge_transcripts",
    "kmer_ordering": "recall_failure_completion_kmer_ordering_transcripts",
    "low_coverage_expand": "recall_failure_completion_low_coverage_expand_transcripts",
    "no_hit_kmer_full": "recall_failure_completion_no_hit_full_kmer_transcripts",
}

FAMILY_PRIORITY = {
    "extend": 0,
    "extend_then_stitch": 1,
    "stitch_bridge": 2,
    "recover_missing_kmer": 3,
    "expand": 4,
    "collect_evidence": 5,
}

SUGGESTED_NEXT_STEPS = {
    "terminal_extend": "source_terminal_extend",
    "terminal_extend_then_stitch": "terminal_extend_then_pair_or_kmer_stitch",
    "stitch_bridge": "internal_stitch_or_bridge",
    "kmer_ordering": "kmer_ordering_stitch_or_bridge",
    "low_coverage_expand": "expand_low_coverage_partial_evidence",
    "no_hit_kmer_full": "seed_missing_interval_from_kmer_evidence",
    "no_hit": "collect_more_sequence_evidence",
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case",
        action="append",
        required=True,
        help=(
            "case as LABEL:PER_TRANSCRIPT_TSV or LABEL:PER_TRANSCRIPT_TSV:PER_RECORD_TSV; "
            "may be repeated"
        ),
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--opportunity-out",
        type=Path,
        help=(
            "optional per-transcript TSV for unresolved transcripts, labeled by the "
            "next bridge/extend/stitch-style completion action suggested by truth details"
        ),
    )
    parser.add_argument(
        "--opportunity-plan-out",
        type=Path,
        help=(
            "optional aggregate bridge/extend/stitch plan TSV grouped by case, "
            "completion bucket, action, and missing side"
        ),
    )
    parser.add_argument("--full-threshold", type=float, default=0.9)
    parser.add_argument("--near-margin", type=float, default=0.1)
    parser.add_argument("--min-partial-coverage", type=float, default=0.5)
    args = parser.parse_args()

    cases = [parse_case(value) for value in args.case]
    opportunity_rows: list[dict[str, str]] = []
    rows = [
        summarize_case(
            case,
            full_threshold=args.full_threshold,
            near_margin=args.near_margin,
            min_partial_coverage=args.min_partial_coverage,
            opportunity_rows=(
                opportunity_rows
                if args.opportunity_out or args.opportunity_plan_out
                else None
            ),
        )
        for case in cases
    ]
    write_tsv(args.out, rows)
    if args.opportunity_out:
        write_opportunity_tsv(args.opportunity_out, opportunity_rows)
    if args.opportunity_plan_out:
        write_opportunity_plan_tsv(
            args.opportunity_plan_out,
            build_opportunity_plan(opportunity_rows),
        )
    return 0


def parse_case(value: str) -> Case:
    parts = value.split(":", 2)
    if len(parts) < 2 or not parts[0] or not parts[1]:
        raise SystemExit(f"invalid --case {value!r}; expected LABEL:PER_TRANSCRIPT[:PER_RECORD]")
    return Case(
        label=parts[0],
        per_transcript=Path(parts[1]),
        per_record=Path(parts[2]) if len(parts) == 3 and parts[2] else None,
    )


def summarize_case(
    case: Case,
    *,
    full_threshold: float,
    near_margin: float,
    min_partial_coverage: float,
    opportunity_rows: list[dict[str, str]] | None = None,
) -> dict[str, str]:
    rows = read_tsv(case.per_transcript)
    if not rows:
        raise SystemExit(f"{case.per_transcript} has no transcript rows")

    full_or_contained: dict[str, bool] = {}
    stats: dict[str, float] = {
        "full_interval_transcripts": 0,
        "truth_contained_transcripts": 0,
        "full_kmer_transcripts": 0,
        "full_kmer_not_full_or_contained": 0,
        "missing_full_kmer_transcripts": 0,
        "partial_full_kmer_transcripts": 0,
        "no_hit_transcripts": 0,
        "terminal_near_miss_transcripts": 0,
        "terminal_near_miss_left_transcripts": 0,
        "terminal_near_miss_right_transcripts": 0,
        "terminal_near_miss_both_transcripts": 0,
        "terminal_truncation_transcripts": 0,
        "terminal_truncation_left_transcripts": 0,
        "terminal_truncation_right_transcripts": 0,
        "terminal_truncation_both_transcripts": 0,
        "internal_or_mixed_partial_transcripts": 0,
        "low_coverage_hit_transcripts": 0,
        "mean_interval_coverage": 0,
        "mean_kmer_coverage": 0,
        "mean_left_gap_bases": 0,
        "mean_right_gap_bases": 0,
        "mean_largest_gap_bases": 0,
    }
    completion_stats: dict[str, float] = {key: 0 for key in COMPLETION_FIELDS}

    for row in rows:
        name = row.get("transcript", "")
        interval_coverage = parse_float(row, "interval_coverage")
        kmer_coverage = parse_float(row, "kmer_coverage")
        left_gap = parse_int(row, "left_gap_bases")
        right_gap = parse_int(row, "right_gap_bases")
        largest_gap = parse_int(row, "largest_gap_bases")
        hit_contigs = parse_int(row, "hit_contigs")
        full_interval = parse_bool(row, "full_interval") or interval_coverage >= full_threshold
        truth_contained = parse_bool(row, "truth_contained_in_assembly")
        full_kmer = parse_bool(row, "full_kmer") or kmer_coverage >= full_threshold
        recovered = full_interval or truth_contained
        full_or_contained[name] = recovered
        completion = classify_completion(
            row,
            recovered=recovered,
            full_kmer=full_kmer,
            interval_coverage=interval_coverage,
            hit_contigs=hit_contigs,
            full_threshold=full_threshold,
            near_margin=near_margin,
            min_partial_coverage=min_partial_coverage,
        )
        add_completion_stats(completion_stats, completion)
        if opportunity_rows is not None and completion.bucket != "none":
            opportunity_rows.append(format_opportunity(case.label, row, completion))

        stats["full_interval_transcripts"] += int(full_interval)
        stats["truth_contained_transcripts"] += int(truth_contained)
        stats["full_kmer_transcripts"] += int(full_kmer)
        stats["full_kmer_not_full_or_contained"] += int(full_kmer and not recovered)
        stats["no_hit_transcripts"] += int(hit_contigs == 0)
        if full_kmer and not recovered and hit_contigs == 0:
            stats["missing_full_kmer_transcripts"] += 1
        if full_kmer and not recovered and hit_contigs > 0:
            stats["partial_full_kmer_transcripts"] += 1

        if not recovered and hit_contigs > 0:
            terminal_side = terminal_gap_side(left_gap, right_gap, largest_gap)
            terminal_gap = bool(terminal_side)
            if terminal_gap and interval_coverage >= full_threshold - near_margin:
                stats["terminal_near_miss_transcripts"] += 1
                stats[f"terminal_near_miss_{terminal_side}_transcripts"] += 1
            if terminal_gap and interval_coverage >= min_partial_coverage:
                stats["terminal_truncation_transcripts"] += 1
                stats[f"terminal_truncation_{terminal_side}_transcripts"] += 1
            elif interval_coverage >= min_partial_coverage:
                stats["internal_or_mixed_partial_transcripts"] += 1
            else:
                stats["low_coverage_hit_transcripts"] += 1

        stats["mean_interval_coverage"] += interval_coverage
        stats["mean_kmer_coverage"] += kmer_coverage
        stats["mean_left_gap_bases"] += left_gap
        stats["mean_right_gap_bases"] += right_gap
        stats["mean_largest_gap_bases"] += largest_gap

    total = len(rows)
    output = {
        "label": case.label,
        "per_transcript": str(case.per_transcript),
        "per_record": str(case.per_record or ""),
        "transcripts": str(total),
        "full_or_contained_transcripts": format_number(sum(full_or_contained.values())),
        "full_or_contained_recall": format_number(sum(full_or_contained.values()) / total),
        "fragment_weighted_full_or_contained_recall": format_number(
            weighted_recall(rows, full_or_contained, "fragment_count")
        ),
        "expression_weighted_full_or_contained_recall": format_number(
            weighted_recall(rows, full_or_contained, "expression_weight")
        ),
    }
    for key, value in stats.items():
        output[key] = format_number(value / total if key.startswith("mean_") else value)
    for key, value in completion_stats.items():
        if key.startswith("completion_mean_"):
            denominator = completion_stats["completion_hit_partial_transcripts"]
            output[key] = format_number(value / denominator if denominator else 0)
        else:
            output[key] = format_number(value)
    output.update(summarize_records(case.per_record))
    return output


def classify_completion(
    row: dict[str, str],
    *,
    recovered: bool,
    full_kmer: bool,
    interval_coverage: float,
    hit_contigs: int,
    full_threshold: float,
    near_margin: float,
    min_partial_coverage: float,
) -> Completion:
    left_gap = parse_int(row, "left_gap_bases")
    right_gap = parse_int(row, "right_gap_bases")
    largest_gap = parse_int(row, "largest_gap_bases")
    uncovered = parse_uncovered(row, interval_coverage)
    internal_gap = parse_internal_gap(row, uncovered, left_gap, right_gap)
    terminal_gap = left_gap + right_gap
    terminal_side = terminal_gap_side(left_gap, right_gap, largest_gap)
    missing_side = missing_side_class(left_gap, right_gap, internal_gap)
    if terminal_side and internal_gap == 0:
        missing_side = terminal_side
    hit_partial = not recovered and hit_contigs > 0
    high_coverage_partial = hit_partial and interval_coverage >= min_partial_coverage
    near_full_partial = hit_partial and interval_coverage >= full_threshold - near_margin
    action = "none"
    bucket = "none"

    if recovered:
        pass
    elif hit_contigs == 0:
        if full_kmer:
            bucket = "no_hit_kmer_full"
            action = "recover_missing_interval_from_kmer"
        else:
            bucket = "no_hit"
            action = "collect_more_sequence_evidence"
    elif interval_coverage < min_partial_coverage:
        bucket = "low_coverage_expand"
        action = "expand_low_coverage_partial"
    elif full_kmer:
        bucket = "kmer_ordering"
        action = "stitch_or_bridge_kmer_ordering"
    elif terminal_gap > 0 and internal_gap > 0:
        bucket = "terminal_extend_then_stitch"
        action = f"extend_{missing_side}_then_stitch"
    elif terminal_side:
        bucket = "terminal_extend"
        action = f"extend_{terminal_side}"
    else:
        bucket = "stitch_bridge"
        action = "stitch_or_bridge_internal"

    return Completion(
        bucket=bucket,
        action=action,
        missing_side=missing_side,
        recovered=recovered,
        full_kmer=full_kmer,
        hit_partial=hit_partial,
        high_coverage_partial=high_coverage_partial,
        near_full_partial=near_full_partial,
        terminal_side=terminal_side,
        left_gap=left_gap,
        right_gap=right_gap,
        terminal_gap=terminal_gap,
        internal_gap=internal_gap,
        uncovered=uncovered,
    )


def add_completion_stats(stats: dict[str, float], completion: Completion) -> None:
    if completion.hit_partial:
        stats["completion_hit_partial_transcripts"] += 1
        stats["completion_residual_gap_bases"] += completion.uncovered
        stats["completion_terminal_gap_bases"] += completion.terminal_gap
        stats["completion_internal_gap_bases"] += completion.internal_gap
        stats["completion_mean_residual_gap_bases"] += completion.uncovered
        stats["completion_mean_terminal_gap_bases"] += completion.terminal_gap
        stats["completion_mean_internal_gap_bases"] += completion.internal_gap
    stats["completion_high_coverage_partial_transcripts"] += int(
        completion.high_coverage_partial
    )
    stats["completion_near_full_partial_transcripts"] += int(completion.near_full_partial)
    stats["completion_kmer_ordering_transcripts"] += int(
        completion.bucket == "kmer_ordering"
    )
    stats["completion_missing_sequence_transcripts"] += int(
        completion.hit_partial and not completion.full_kmer
    )
    stats["completion_low_coverage_expand_transcripts"] += int(
        completion.bucket == "low_coverage_expand"
    )
    stats["completion_no_hit_full_kmer_transcripts"] += int(
        completion.bucket == "no_hit_kmer_full"
    )
    if completion.bucket == "terminal_extend":
        stats["completion_extend_transcripts"] += 1
        if completion.terminal_side in {"left", "right", "both"}:
            stats[f"completion_extend_{completion.terminal_side}_transcripts"] += 1
    if completion.bucket == "terminal_extend_then_stitch":
        stats["completion_extend_then_stitch_transcripts"] += 1
        stats["completion_stitch_bridge_transcripts"] += 1
    if completion.bucket in {"stitch_bridge", "kmer_ordering"}:
        stats["completion_stitch_bridge_transcripts"] += 1


def format_opportunity(
    label: str,
    row: dict[str, str],
    completion: Completion,
) -> dict[str, str]:
    return {
        "label": label,
        "transcript": row.get("transcript", ""),
        "gene_id": row.get("gene_id", ""),
        "copy_group": row.get("copy_group", ""),
        "length": row.get("length", ""),
        "fragment_count": row.get("fragment_count", ""),
        "expression_weight": row.get("expression_weight", ""),
        "status": row.get("status", ""),
        "completion_bucket": completion.bucket,
        "primary_completion_action": completion.action,
        "missing_side": completion.missing_side,
        "interval_coverage": row.get("interval_coverage", ""),
        "kmer_coverage": row.get("kmer_coverage", ""),
        "full_kmer": "1" if completion.full_kmer else "0",
        "high_coverage_partial": "1" if completion.high_coverage_partial else "0",
        "near_full_partial": "1" if completion.near_full_partial else "0",
        "hit_contigs": row.get("hit_contigs", ""),
        "left_gap_bases": str(completion.left_gap),
        "right_gap_bases": str(completion.right_gap),
        "terminal_gap_bases": str(completion.terminal_gap),
        "internal_gap_bases": str(completion.internal_gap),
        "largest_gap_bases": row.get("largest_gap_bases", ""),
        "uncovered_bases": str(completion.uncovered),
        "covered_intervals": row.get("covered_intervals", ""),
        "hits": row.get("hits", ""),
    }


def build_opportunity_plan(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    groups: dict[tuple[str, str, str, str], dict[str, float | str]] = {}
    for row in rows:
        bucket = row.get("completion_bucket", "")
        action = row.get("primary_completion_action", "")
        missing_side = row.get("missing_side", "")
        label = row.get("label", "")
        key = (label, bucket, action, missing_side)
        group = groups.setdefault(
            key,
            {
                "label": label,
                "completion_bucket": bucket,
                "primary_completion_action": action,
                "missing_side": missing_side,
                "transcripts": 0.0,
                "high_coverage_partial_transcripts": 0.0,
                "near_full_partial_transcripts": 0.0,
                "full_kmer_transcripts": 0.0,
                "hit_contigs_sum": 0.0,
                "fragment_count_sum": 0.0,
                "expression_weight_sum": 0.0,
                "total_uncovered_bases": 0.0,
                "total_terminal_gap_bases": 0.0,
                "total_internal_gap_bases": 0.0,
                "interval_coverage_sum": 0.0,
                "kmer_coverage_sum": 0.0,
            },
        )
        group["transcripts"] = float(group["transcripts"]) + 1
        group["high_coverage_partial_transcripts"] = float(
            group["high_coverage_partial_transcripts"]
        ) + int(parse_bool(row, "high_coverage_partial"))
        group["near_full_partial_transcripts"] = float(
            group["near_full_partial_transcripts"]
        ) + int(parse_bool(row, "near_full_partial"))
        group["full_kmer_transcripts"] = float(group["full_kmer_transcripts"]) + int(
            parse_bool(row, "full_kmer")
        )
        group["hit_contigs_sum"] = float(group["hit_contigs_sum"]) + parse_int(
            row, "hit_contigs"
        )
        group["fragment_count_sum"] = float(group["fragment_count_sum"]) + parse_float(
            row, "fragment_count"
        )
        group["expression_weight_sum"] = float(group["expression_weight_sum"]) + parse_float(
            row, "expression_weight"
        )
        group["total_uncovered_bases"] = float(
            group["total_uncovered_bases"]
        ) + parse_int(row, "uncovered_bases")
        group["total_terminal_gap_bases"] = float(
            group["total_terminal_gap_bases"]
        ) + parse_int(row, "terminal_gap_bases")
        group["total_internal_gap_bases"] = float(
            group["total_internal_gap_bases"]
        ) + parse_int(row, "internal_gap_bases")
        group["interval_coverage_sum"] = float(group["interval_coverage_sum"]) + parse_float(
            row, "interval_coverage"
        )
        group["kmer_coverage_sum"] = float(group["kmer_coverage_sum"]) + parse_float(
            row, "kmer_coverage"
        )

    plan = [format_opportunity_plan_row(group) for group in groups.values()]
    plan.sort(key=opportunity_plan_sort_key)
    for rank, row in enumerate(plan, start=1):
        row["priority_rank"] = str(rank)
    return plan


def format_opportunity_plan_row(group: dict[str, float | str]) -> dict[str, str]:
    bucket = str(group["completion_bucket"])
    family = COMPLETION_FAMILIES.get(bucket, bucket or "unknown")
    transcripts = float(group["transcripts"])
    backlog_metric = BACKLOG_METRICS.get(bucket, "")
    backlog_gate = f"{backlog_metric}<=-1" if backlog_metric else ""
    return {
        "label": str(group["label"]),
        "completion_family": family,
        "completion_bucket": bucket,
        "primary_completion_action": str(group["primary_completion_action"]),
        "missing_side": str(group["missing_side"]),
        "priority_rank": "",
        "transcripts": format_number(transcripts),
        "high_coverage_partial_transcripts": format_number(
            float(group["high_coverage_partial_transcripts"])
        ),
        "near_full_partial_transcripts": format_number(
            float(group["near_full_partial_transcripts"])
        ),
        "full_kmer_transcripts": format_number(float(group["full_kmer_transcripts"])),
        "hit_contigs_sum": format_number(float(group["hit_contigs_sum"])),
        "fragment_count_sum": format_number(float(group["fragment_count_sum"])),
        "expression_weight_sum": format_number(float(group["expression_weight_sum"])),
        "total_uncovered_bases": format_number(float(group["total_uncovered_bases"])),
        "total_terminal_gap_bases": format_number(
            float(group["total_terminal_gap_bases"])
        ),
        "total_internal_gap_bases": format_number(
            float(group["total_internal_gap_bases"])
        ),
        "mean_interval_coverage": format_number(
            float(group["interval_coverage_sum"]) / transcripts if transcripts else 0
        ),
        "mean_kmer_coverage": format_number(
            float(group["kmer_coverage_sum"]) / transcripts if transcripts else 0
        ),
        "mean_uncovered_bases": format_number(
            float(group["total_uncovered_bases"]) / transcripts if transcripts else 0
        ),
        "mean_terminal_gap_bases": format_number(
            float(group["total_terminal_gap_bases"]) / transcripts if transcripts else 0
        ),
        "mean_internal_gap_bases": format_number(
            float(group["total_internal_gap_bases"]) / transcripts if transcripts else 0
        ),
        "backlog_metric": backlog_metric,
        "candidate_delta_gate": backlog_gate,
        "required_summary_sum_delta": backlog_gate,
        "suggested_next_step": SUGGESTED_NEXT_STEPS.get(bucket, ""),
    }


def opportunity_plan_sort_key(row: dict[str, str]) -> tuple[int, float, float, float, float, str, str, str, str]:
    return (
        FAMILY_PRIORITY.get(row.get("completion_family", ""), 99),
        -parse_float(row, "near_full_partial_transcripts"),
        -parse_float(row, "high_coverage_partial_transcripts"),
        -parse_float(row, "transcripts"),
        -parse_float(row, "total_uncovered_bases"),
        row.get("label", ""),
        row.get("completion_bucket", ""),
        row.get("missing_side", ""),
        row.get("primary_completion_action", ""),
    )


def terminal_gap_side(left_gap: int, right_gap: int, largest_gap: int) -> str:
    if largest_gap <= 0:
        return ""
    left = left_gap > 0 and left_gap == largest_gap
    right = right_gap > 0 and right_gap == largest_gap
    if left and right:
        return "both"
    if left:
        return "left"
    if right:
        return "right"
    return ""


def missing_side_class(left_gap: int, right_gap: int, internal_gap: int) -> str:
    terminal_sides = [side for side, gap in (("left", left_gap), ("right", right_gap)) if gap > 0]
    if internal_gap > 0 and terminal_sides:
        return "mixed"
    if internal_gap > 0:
        return "internal"
    if len(terminal_sides) == 2:
        return "both"
    if terminal_sides:
        return terminal_sides[0]
    return "none"


def parse_uncovered(row: dict[str, str], interval_coverage: float) -> int:
    raw = row.get("uncovered_bases", "")
    if raw != "":
        return parse_int(row, "uncovered_bases")
    length = parse_int(row, "length")
    if length > 0:
        return max(0, int(round(length * (1.0 - interval_coverage))))
    return 0


def parse_internal_gap(
    row: dict[str, str], uncovered: int, left_gap: int, right_gap: int
) -> int:
    intervals = parse_intervals(row.get("covered_intervals", ""))
    if len(intervals) >= 2:
        return sum(
            max(0, next_start - previous_end)
            for (_, previous_end), (next_start, _) in zip(intervals, intervals[1:])
        )
    return max(0, uncovered - left_gap - right_gap)


def parse_intervals(raw: str) -> list[tuple[int, int]]:
    intervals = []
    for part in raw.split(";"):
        if not part:
            continue
        if "-" not in part:
            continue
        start, end = part.split("-", 1)
        try:
            intervals.append((int(start), int(end)))
        except ValueError:
            continue
    return sorted(intervals)


def summarize_records(path: Path | None) -> dict[str, str]:
    output = {key: "" for key in RECORD_FIELDS}
    if path is None:
        return output
    rows = read_tsv(path)
    output["records"] = str(len(rows))
    output["record_uncontained"] = format_number(sum(row.get("status") == "uncontained" for row in rows))
    output["record_uncontained_novel_kmer"] = format_number(
        sum(row.get("status") == "uncontained" and parse_int(row, "novel_kmers") > 0 for row in rows)
    )
    output["record_uncontained_truth_kmer_supported"] = format_number(
        sum(
            row.get("status") == "uncontained"
            and parse_bool(row, "uncontained_truth_kmer_supported")
            for row in rows
        )
    )
    output["record_kmer_multi_gene"] = format_number(sum(parse_bool(row, "kmer_multi_gene") for row in rows))
    output["record_kmer_multi_copy_group"] = format_number(
        sum(parse_bool(row, "kmer_multi_copy_group") for row in rows)
    )
    output["record_copy_ambiguous"] = format_number(sum(parse_bool(row, "copy_ambiguous") for row in rows))
    return output


def weighted_recall(rows: list[dict[str, str]], recovered: dict[str, bool], column: str) -> float:
    weights = [(row.get("transcript", ""), parse_float(row, column)) for row in rows]
    total = sum(weight for _, weight in weights)
    if total <= 0:
        return 0.0
    return sum(weight for name, weight in weights if recovered.get(name, False)) / total


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = BASE_FIELDS + COMPLETION_FIELDS + RECORD_FIELDS
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_opportunity_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=OPPORTUNITY_FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def write_opportunity_plan_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=OPPORTUNITY_PLAN_FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def parse_bool(row: dict[str, str], key: str) -> bool:
    return row.get(key, "").strip().lower() in {"1", "true", "yes"}


def parse_int(row: dict[str, str], key: str) -> int:
    value = row.get(key, "")
    if value == "":
        return 0
    return int(float(value))


def parse_float(row: dict[str, str], key: str) -> float:
    value = row.get(key, "")
    if value == "":
        return 0.0
    return float(value)


def format_number(value: float | int) -> str:
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, int) or float(value).is_integer():
        return str(int(value))
    return f"{float(value):.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
