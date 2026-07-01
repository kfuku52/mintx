#!/usr/bin/env python3
"""Aggregate read-terminal candidate-gate recommendations across compare runs."""

from __future__ import annotations

import argparse
import csv
import re
import shlex
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


COUNT_FIELDS = [
    "numeric_records",
    "truth_evaluated_records",
    "truth_supported_total",
    "truth_supported_kept",
    "truth_supported_dropped",
    "truth_uncontained_total",
    "truth_uncontained_kept",
    "truth_uncontained_dropped",
    "unknown_truth_kept",
    "candidate_contains_same_component_records_kept",
    "candidate_contains_same_component_rows_kept",
    "accepted_kept",
    "novelty_rejected_kept",
    "local_pass_kept",
    "source_local_pass_kept",
]

PLAN_GATE_FIELDS = [
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
]

DEFAULT_READ_TERMINAL_EVAL_SUM_DELTA = "interval_covered_75_recall>=0"


@dataclass(frozen=True)
class SummaryFilterGroup:
    filters: dict[str, str]
    summary_filter_group_paths: list[str]
    required_report_sums: list[str]
    required_eval_sum_deltas: list[str]
    candidate_delta_gates: list[str]
    required_summary_sum_deltas: list[str]
    replay_phases: list[str]
    replay_orders: list[str]

BASE_FIELDS = [
    "group",
    "recommended",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "gate",
    "term_count",
    "compare_variant",
    "compare_variant_arg",
    "summary_filter_args",
    "summary_filter_group_paths",
    "summary_filter_group_next_stage",
    "summary_filter_group_replay_phase",
    "summary_filter_group_replay_order",
    "mintx_arg",
    "compare_arg",
    "panel_arg",
    "required_report_sum",
    *PLAN_GATE_FIELDS,
    "runs",
    "input_rows",
    "source_paths",
]

RATE_FIELDS = [
    "truth_supported_recall",
    "truth_uncontained_drop_rate",
]

OUTPUT_FIELDS = BASE_FIELDS + COUNT_FIELDS + RATE_FIELDS


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        action="append",
        default=[],
        help="compare summary.tsv, panel_summary.tsv, real_read_summary.tsv, or LABEL=PATH; may be repeated",
    )
    parser.add_argument(
        "--recommendation",
        action="append",
        default=[],
        help="direct read-terminal candidate recommendations TSV, or LABEL=PATH; may be repeated",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--per-run-out",
        type=Path,
        help="optional normalized per-run recommendation rows used in the aggregate",
    )
    parser.add_argument(
        "--recommendation-out",
        type=Path,
        help="optional one-row-per-group rank-1 replay recommendation TSV",
    )
    parser.add_argument(
        "--variant-plan-out",
        type=Path,
        help="optional runner-ready compare-variant plan from rank-1 recommendations",
    )
    parser.add_argument(
        "--tool",
        default="mintx",
        help="summary row tool to include; empty keeps every summary row",
    )
    parser.add_argument(
        "--group-by",
        choices=["all", "summary_label", "columns"],
        default="all",
    )
    parser.add_argument(
        "--group-column",
        action="append",
        default=[],
        help="input summary column used when --group-by columns; may be repeated",
    )
    parser.add_argument(
        "--require-summary-status",
        default="ok",
        help="required read_terminal_candidate_summary_status; empty disables the filter",
    )
    parser.add_argument(
        "--summary-filter-groups",
        action="append",
        default=[],
        type=Path,
        help=(
            "restrict summary rows to passing/recommended groups from this TSV; "
            "may be repeated"
        ),
    )
    parser.add_argument(
        "--summary-filter-group-next-stage",
        default="",
        help=(
            "when reading --summary-filter-groups, keep only rows whose "
            "next_recommendation_stage/summary_filter_group_next_stage is empty "
            "or matches this value"
        ),
    )
    parser.add_argument(
        "--fail-on-missing",
        action="store_true",
        help="return non-zero if a summary row points to a missing or failed sidecar",
    )
    parser.add_argument(
        "--require-recommendation",
        action="store_true",
        help="return non-zero if any aggregate group lacks a replayable recommendation",
    )
    parser.add_argument("--min-runs", type=float, default=1.0)
    parser.add_argument("--min-input-rows", type=float, default=0.0)
    parser.add_argument("--min-truth-supported-total", type=float, default=0.0)
    parser.add_argument("--min-truth-supported-recall", type=float, default=0.0)
    parser.add_argument("--min-truth-uncontained-dropped", type=float, default=0.0)
    parser.add_argument("--min-truth-uncontained-drop-rate", type=float, default=0.0)
    args = parser.parse_args()
    args._summary_filter_groups = read_summary_filter_groups(
        args.summary_filter_groups,
        args.summary_filter_group_next_stage,
    )

    rows, skipped = collect_rows(args)
    if args.per_run_out:
        write_tsv(args.per_run_out, rows, per_run_fieldnames(rows))
    aggregate_rows = aggregate_recommendations(rows, args)
    write_tsv(args.out, aggregate_rows, OUTPUT_FIELDS)

    recommendation_rows = rank_one_recommendations(aggregate_rows, rows, args)
    if args.recommendation_out:
        write_tsv(args.recommendation_out, recommendation_rows, OUTPUT_FIELDS)
    if args.variant_plan_out:
        write_tsv(args.variant_plan_out, variant_plan_rows(recommendation_rows), OUTPUT_FIELDS)

    missing = [row for row in recommendation_rows if row.get("recommended") != "true"]
    for message in skipped:
        print(message, file=sys.stderr)
    for row in missing:
        if args.require_recommendation:
            group = row.get("group", "") or "<empty>"
            reason = row.get("recommendation_reason", "") or "no_recommendation"
            print(f"{group}: {reason}", file=sys.stderr)
    if (skipped and args.fail_on_missing) or (missing and args.require_recommendation):
        return 1
    return 0


def collect_rows(args: argparse.Namespace) -> tuple[list[dict[str, str]], list[str]]:
    rows: list[dict[str, str]] = []
    skipped: list[str] = []
    for spec in args.summary:
        label, summary_path = parse_input_spec(spec)
        summary_rows, summary_skipped = rows_from_summary(label, summary_path, args)
        rows.extend(summary_rows)
        skipped.extend(summary_skipped)
    for spec in args.recommendation:
        label, recommendation_path = parse_input_spec(spec)
        direct_rows, direct_skipped = rows_from_recommendation(
            label=label,
            recommendation_path=recommendation_path,
            summary_row={},
            summary_path=recommendation_path,
            run_key=f"recommendation:{label}:{recommendation_path}",
        )
        rows.extend(direct_rows)
        skipped.extend(direct_skipped)
    return rows, skipped


def rows_from_summary(
    label: str,
    summary_path: Path,
    args: argparse.Namespace,
) -> tuple[list[dict[str, str]], list[str]]:
    rows: list[dict[str, str]] = []
    skipped: list[str] = []
    if not summary_path.exists():
        return [], [f"missing summary: {summary_path}"]
    for idx, summary_row in enumerate(read_tsv(summary_path), start=1):
        if args.tool and summary_row.get("tool", "") != args.tool:
            continue
        if not row_matches_summary_filter_groups(
            summary_row,
            args._summary_filter_groups,
        ):
            continue
        status = summary_row.get("read_terminal_candidate_summary_status", "")
        if args.require_summary_status and status != args.require_summary_status:
            skipped.append(
                f"{summary_path}:{idx}: skipped summary status {status or '<empty>'}"
            )
            continue
        recommendation_raw = summary_row.get(
            "read_terminal_candidate_summary_recommendations", ""
        )
        if not recommendation_raw:
            skipped.append(f"{summary_path}:{idx}: missing candidate recommendation path")
            continue
        recommendation_path = resolve_path(recommendation_raw, summary_path.parent)
        recommendation_rows, recommendation_skipped = rows_from_recommendation(
            label=label,
            recommendation_path=recommendation_path,
            summary_row=summary_row,
            summary_path=summary_path,
            run_key=f"summary:{label}:{summary_path}:{idx}",
        )
        rows.extend(recommendation_rows)
        skipped.extend(recommendation_skipped)
    return rows, skipped


def rows_from_recommendation(
    *,
    label: str,
    recommendation_path: Path,
    summary_row: dict[str, str],
    summary_path: Path,
    run_key: str,
) -> tuple[list[dict[str, str]], list[str]]:
    if not recommendation_path.exists():
        return [], [f"missing read-terminal candidate recommendation: {recommendation_path}"]
    rows = []
    for recommendation_row in read_tsv(recommendation_path):
        row = dict(recommendation_row)
        row["_summary_label"] = label
        row["_summary_path"] = str(summary_path)
        row["_recommendation_path"] = str(recommendation_path)
        row["_run_key"] = run_key
        for key, value in summary_row.items():
            row[f"_summary_{key}"] = value
        rows.append(row)
    return rows, []


def aggregate_recommendations(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    groups: dict[tuple[str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        if row.get("recommended") != "true":
            continue
        gate = row.get("gate", "")
        compare_arg = row.get("compare_arg", "")
        if not gate or not compare_arg:
            continue
        groups[
            (
                group_key(row, args.group_by, args.group_column),
                gate,
                compare_arg,
            )
        ].append(row)

    out = [
        summarize_group(group, gate, compare_arg, group_rows, args)
        for (group, gate, compare_arg), group_rows in groups.items()
    ]
    out.sort(key=aggregate_sort_key)
    annotate_ranks(out)
    out.sort(key=aggregate_sort_key)
    return out


def summarize_group(
    group: str,
    gate: str,
    compare_arg: str,
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    totals = {field: sum_float(rows, field) for field in COUNT_FIELDS}
    variant = candidate_variant_label(group, gate, compare_arg)
    filter_required_report_sum = summary_filter_group_required_values(
        args._summary_filter_groups,
        group,
        "required_report_sum",
    )
    filter_required_eval_sum_delta = summary_filter_group_required_values(
        args._summary_filter_groups,
        group,
        "required_eval_sum_delta",
    )
    filter_candidate_delta_gate = summary_filter_group_required_values(
        args._summary_filter_groups,
        group,
        "candidate_delta_gate",
    )
    filter_required_summary_sum_delta = summary_filter_group_required_values(
        args._summary_filter_groups,
        group,
        "required_summary_sum_delta",
    )
    candidate_delta_gate = (
        combine_required_values(
            joined_required_values(rows, "candidate_delta_gate"),
            filter_candidate_delta_gate,
        )
        or read_terminal_candidate_delta_gate(compare_arg)
    )
    result = {
        "group": group,
        "recommended": "false",
        "recommendation_rank": "",
        "recommendation_status": "passing_candidate",
        "recommendation_reason": "aggregate_replay_gate",
        "recommendation_score": format_number(recommendation_score(totals)),
        "gate": gate,
        "term_count": first_nonempty(rows, "term_count"),
        "compare_variant": variant,
        "compare_variant_arg": compare_variant_arg(variant, compare_arg),
        "summary_filter_args": summary_filter_args(group),
        "summary_filter_group_paths": summary_filter_group_metadata_values(
            args._summary_filter_groups,
            group,
            "summary_filter_group_paths",
        ),
        "summary_filter_group_next_stage": summary_filter_group_next_stage(
            args.summary_filter_groups,
            args.summary_filter_group_next_stage,
        ),
        "summary_filter_group_replay_phase": summary_filter_group_metadata_values(
            args._summary_filter_groups,
            group,
            "next_replay_phase",
        ),
        "summary_filter_group_replay_order": summary_filter_group_metadata_values(
            args._summary_filter_groups,
            group,
            "next_replay_order",
        ),
        "mintx_arg": first_nonempty(rows, "mintx_arg"),
        "compare_arg": compare_arg,
        "panel_arg": compare_arg,
        "required_report_sum": (
            combine_required_values(
                joined_required_values(rows, "required_report_sum"),
                filter_required_report_sum,
            )
            or read_terminal_required_report_sum(compare_arg)
        ),
        "required_eval_sum_delta": (
            combine_required_values(
                joined_required_values(rows, "required_eval_sum_delta"),
                filter_required_eval_sum_delta,
            )
            or read_terminal_required_eval_sum_delta(compare_arg)
        ),
        "candidate_delta_gate": candidate_delta_gate,
        "required_summary_sum_delta": (
            combine_required_values(
                joined_required_values(rows, "required_summary_sum_delta"),
                filter_required_summary_sum_delta,
            )
            or candidate_delta_gate
        ),
        "runs": str(len({row.get("_run_key", "") for row in rows})),
        "input_rows": str(len(rows)),
        "source_paths": ";".join(
            sorted(
                {
                    row.get("_recommendation_path", "")
                    for row in rows
                    if row.get("_recommendation_path", "")
                }
            )
        ),
    }
    for field in COUNT_FIELDS:
        result[field] = format_number(totals[field])
    result["truth_supported_recall"] = format_optional_ratio(
        totals["truth_supported_kept"],
        totals["truth_supported_total"],
    )
    result["truth_uncontained_drop_rate"] = format_optional_ratio(
        totals["truth_uncontained_dropped"],
        totals["truth_uncontained_total"],
    )
    status, reasons = recommendation_status(result, args)
    if status == "candidate":
        result["recommendation_status"] = "passing_candidate"
        result["recommendation_reason"] = "aggregate_passes_candidate_constraints"
    else:
        result["recommendation_status"] = "rejected"
        result["recommendation_reason"] = ";".join(reasons) or "no_passing_candidate_gate"
    return result


def annotate_ranks(rows: list[dict[str, str]]) -> None:
    by_group: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_group[row["group"]].append(row)
    for group_rows in by_group.values():
        group_rows.sort(key=rank_sort_key)
        for rank, row in enumerate(group_rows, start=1):
            row["recommendation_rank"] = str(rank)
            if rank == 1 and row.get("recommendation_status") == "passing_candidate":
                row["recommended"] = "true"
                row["recommendation_status"] = "recommended"
                row["recommendation_reason"] = "rank_1_candidate_replay_gate"


def rank_one_recommendations(
    aggregate_rows: list[dict[str, str]],
    source_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    by_group = {row["group"]: row for row in aggregate_rows if row.get("recommended") == "true"}
    groups = sorted({group_key(row, args.group_by, args.group_column) for row in source_rows})
    if not groups and aggregate_rows:
        groups = sorted({row["group"] for row in aggregate_rows})
    output = []
    for group in groups:
        row = by_group.get(group)
        if row is None:
            output.append(empty_recommendation_row(group, source_rows, args))
        else:
            output.append({field: row.get(field, "") for field in OUTPUT_FIELDS})
    return output


def empty_recommendation_row(
    group: str,
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    return {
        field: ""
        for field in OUTPUT_FIELDS
    } | {
        "group": group,
        "recommended": "false",
        "recommendation_status": "no_recommendation",
        "recommendation_reason": "no_replayable_candidate_gate",
        "summary_filter_args": summary_filter_args(group),
        "summary_filter_group_paths": summary_filter_group_metadata_values(
            args._summary_filter_groups,
            group,
            "summary_filter_group_paths",
        ),
        "summary_filter_group_next_stage": summary_filter_group_next_stage(
            args.summary_filter_groups,
            args.summary_filter_group_next_stage,
        ),
        "summary_filter_group_replay_phase": summary_filter_group_metadata_values(
            args._summary_filter_groups,
            group,
            "next_replay_phase",
        ),
        "summary_filter_group_replay_order": summary_filter_group_metadata_values(
            args._summary_filter_groups,
            group,
            "next_replay_order",
        ),
        "source_paths": ";".join(
            sorted(
                {
                    row.get("_recommendation_path", "")
                    for row in rows
                    if group and row_group_matches(row, group) and row.get("_recommendation_path", "")
                }
            )
        ),
    }


def variant_plan_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    out = []
    for row in rows:
        if row.get("recommended") != "true":
            empty = {field: row.get(field, "") for field in OUTPUT_FIELDS}
            empty["compare_variant"] = ""
            empty["compare_variant_arg"] = ""
            empty["mintx_arg"] = ""
            empty["compare_arg"] = ""
            empty["panel_arg"] = ""
            empty["required_report_sum"] = ""
            for field in PLAN_GATE_FIELDS:
                empty[field] = ""
            out.append(empty)
            continue
        out.append({field: row.get(field, "") for field in OUTPUT_FIELDS})
    return out


def aggregate_sort_key(
    row: dict[str, str],
) -> tuple[str, int, int, float, float, float, float, float, int, str]:
    return (
        row.get("group", ""),
        0 if row.get("recommended") == "true" else 1,
        0 if row.get("recommendation_status") == "passing_candidate" else 1,
        -parse_float(row.get("truth_uncontained_dropped", "")),
        -parse_float(row.get("truth_uncontained_drop_rate", "")),
        -parse_float(row.get("candidate_contains_same_component_records_kept", "")),
        -parse_float(row.get("source_local_pass_kept", "")),
        -parse_float(row.get("runs", "")),
        parse_int(row.get("term_count", "")),
        row.get("gate", ""),
    )


def rank_sort_key(
    row: dict[str, str],
) -> tuple[int, float, float, float, float, float, int, str]:
    return (
        0 if row.get("recommendation_status") == "passing_candidate" else 1,
        -parse_float(row.get("truth_uncontained_dropped", "")),
        -parse_float(row.get("truth_uncontained_drop_rate", "")),
        -parse_float(row.get("candidate_contains_same_component_records_kept", "")),
        -parse_float(row.get("source_local_pass_kept", "")),
        -parse_float(row.get("runs", "")),
        parse_int(row.get("term_count", "")),
        row.get("gate", ""),
    )


def recommendation_status(
    row: dict[str, str],
    args: argparse.Namespace,
) -> tuple[str, list[str]]:
    reasons = []
    minimums = [
        ("runs", args.min_runs, "runs_below_min"),
        ("input_rows", args.min_input_rows, "input_rows_below_min"),
        (
            "truth_supported_total",
            args.min_truth_supported_total,
            "truth_supported_total_below_min",
        ),
        (
            "truth_uncontained_dropped",
            args.min_truth_uncontained_dropped,
            "truth_uncontained_dropped_below_min",
        ),
    ]
    for field, minimum, reason in minimums:
        if parse_float(row.get(field, "")) < minimum:
            reasons.append(reason)
    rate_minimums = [
        (
            "truth_supported_recall",
            args.min_truth_supported_recall,
            "truth_supported_recall_below_min",
        ),
        (
            "truth_uncontained_drop_rate",
            args.min_truth_uncontained_drop_rate,
            "truth_uncontained_drop_rate_below_min",
        ),
    ]
    for field, minimum, reason in rate_minimums:
        value = row.get(field, "")
        if minimum > 0 and (not value or parse_float(value) < minimum):
            reasons.append(reason)
    if reasons:
        return "rejected", reasons
    return "candidate", ["passes_constraints"]


def recommendation_score(totals: dict[str, float]) -> float:
    drop_rate = safe_ratio(
        totals.get("truth_uncontained_dropped", 0.0),
        totals.get("truth_uncontained_total", 0.0),
    )
    return (
        totals.get("truth_uncontained_dropped", 0.0)
        + drop_rate
        + totals.get("candidate_contains_same_component_records_kept", 0.0) / 100.0
        + totals.get("source_local_pass_kept", 0.0) / 10000.0
        + totals.get("accepted_kept", 0.0) / 1000000.0
    )


def group_key(row: dict[str, str], group_by: str, columns: list[str]) -> str:
    if group_by == "all":
        return "all"
    if group_by == "summary_label":
        return row.get("_summary_label", "")
    if group_by == "columns":
        if not columns:
            return "all"
        return ",".join(
            f"{column}={row.get(f'_summary_{column}', '')}" for column in columns
        )
    raise ValueError(f"unknown group_by: {group_by}")


def row_group_matches(row: dict[str, str], group: str) -> bool:
    if group in {"", "all"}:
        return True
    for item in split_group_items(group):
        if "=" not in item:
            continue
        column, expected = item.split("=", 1)
        if row.get(f"_summary_{column}", "") != expected:
            return False
    return True


def read_summary_filter_groups(
    paths: list[Path],
    next_stage: str = "",
) -> list[SummaryFilterGroup]:
    if not paths:
        return []
    groups: dict[tuple[tuple[str, str], ...], list[dict[str, str]]] = {}
    for path in paths:
        if not path.exists():
            raise SystemExit(f"missing summary filter groups: {path}")
        for row in read_tsv(path):
            row_stages = summary_filter_group_row_stages(row)
            if len(row_stages) > 1:
                raise SystemExit(
                    f"{path} summary filter group row has conflicting stage metadata "
                    f"for group {row.get('group', '')!r}: "
                    f"{','.join(sorted(row_stages))}"
                )
            if next_stage and row_stages and next_stage not in row_stages:
                continue
            group = parse_summary_filter_group(row.get("group", ""), path)
            row = dict(row)
            row["_summary_filter_group_path"] = str(path)
            key = tuple(sorted(group.items()))
            groups.setdefault(key, []).append(row)
    passing = [
        SummaryFilterGroup(
            dict(key),
            summary_filter_group_path_values(rows),
            required_values(rows, "required_report_sum"),
            required_values(rows, "required_eval_sum_delta"),
            required_values(rows, "candidate_delta_gate"),
            required_values(rows, "required_summary_sum_delta"),
            required_values(rows, "next_replay_phase"),
            required_values(rows, "next_replay_order"),
        )
        for key, rows in groups.items()
        if rows and all(summary_filter_group_row_passes(row) for row in rows)
    ]
    if not passing:
        raise SystemExit("summary filter groups contain no passing groups")
    return sorted(passing, key=lambda group: format_summary_filter_group(group.filters))


def parse_summary_filter_group(group_text: str, path: Path) -> dict[str, str]:
    if not group_text:
        raise SystemExit(f"{path} summary filter group row is missing group")
    if group_text == "all":
        return {}
    group: dict[str, str] = {}
    for item in split_group_items(group_text):
        if "=" not in item:
            raise SystemExit(f"{path} summary filter group is not KEY=VALUE: {group_text!r}")
        key, value = item.split("=", 1)
        if not key:
            raise SystemExit(f"{path} summary filter group has an empty key: {group_text!r}")
        group[key] = value
    return group


def summary_filter_group_row_passes(row: dict[str, str]) -> bool:
    for field in ("passes_min_sum", "passes_requirement", "recommended"):
        value = row.get(field, "")
        if value:
            return value.lower() == "true"
    return False


def summary_filter_group_row_stages(row: dict[str, str]) -> set[str]:
    return {
        row.get(field, "").strip()
        for field in ("next_recommendation_stage", "summary_filter_group_next_stage")
        if row.get(field, "").strip()
    }


def row_matches_summary_filter_groups(
    row: dict[str, str],
    groups: list[SummaryFilterGroup],
) -> bool:
    if not groups:
        return True
    return any(
        all(row.get(key, "") == value for key, value in group.filters.items())
        for group in groups
    )


def summary_filter_group_required_values(
    groups: list[SummaryFilterGroup],
    output_group: str,
    field: str,
) -> str:
    values: list[str] = []
    for group in groups:
        if not summary_filter_group_applies_to_output(group, output_group):
            continue
        values.extend(getattr(group, summary_filter_group_attribute(field)))
    return combine_required_values(*values)


def summary_filter_group_metadata_values(
    groups: list[SummaryFilterGroup],
    output_group: str,
    field: str,
) -> str:
    values: list[str] = []
    for group in groups:
        if not summary_filter_group_applies_to_output(group, output_group):
            continue
        values.extend(getattr(group, summary_filter_group_attribute(field)))
    return combine_required_values(*values)


def summary_filter_group_attribute(field: str) -> str:
    return {
        "required_report_sum": "required_report_sums",
        "required_eval_sum_delta": "required_eval_sum_deltas",
        "candidate_delta_gate": "candidate_delta_gates",
        "required_summary_sum_delta": "required_summary_sum_deltas",
        "summary_filter_group_paths": "summary_filter_group_paths",
        "next_replay_phase": "replay_phases",
        "next_replay_order": "replay_orders",
    }[field]


def summary_filter_group_applies_to_output(
    group: SummaryFilterGroup,
    output_group: str,
) -> bool:
    output_filters = output_group_filters(output_group)
    if output_filters is None:
        return True
    return all(
        output_filters.get(key, value) == value
        for key, value in group.filters.items()
    )


def output_group_filters(output_group: str) -> dict[str, str] | None:
    if not output_group or output_group == "all":
        return {}
    filters: dict[str, str] = {}
    for item in split_group_items(output_group):
        if "=" not in item:
            return None
        key, value = item.split("=", 1)
        filters[key] = value
    return filters


def format_summary_filter_group(group: dict[str, str]) -> str:
    if not group:
        return "all"
    return ",".join(f"{key}={value}" for key, value in sorted(group.items()))


def summary_filter_args(group: str) -> str:
    if not group or group == "all":
        return ""
    tokens = []
    for item in split_group_items(group):
        if not item or "=" not in item:
            return ""
        tokens.extend(["--variant-delta-summary-filter", item])
    return shlex.join(tokens)


def summary_filter_group_paths(paths: list[Path]) -> str:
    return ";".join(str(path) for path in paths)


def summary_filter_group_next_stage(paths: list[Path], next_stage: str) -> str:
    if not paths:
        return ""
    return next_stage


def split_group_items(group: str) -> list[str]:
    if "," in group:
        return [item for item in group.split(",") if item]
    return [item for item in group.split("|") if item]


def candidate_variant_label(group: str, gate: str, compare_arg: str = "") -> str:
    parts = ["rtcandidate"]
    if group and group != "all":
        parts.append(safe_label(group))
    if gate:
        parts.append(safe_label(gate))
    guard = compare_arg_path_relation_guard(compare_arg)
    if guard and guard != "any":
        parts.append(f"guard_{safe_label(guard)}")
    return "_".join(parts)


def compare_arg_path_relation_guard(compare_arg: str) -> str:
    if not compare_arg:
        return ""
    tokens = shlex.split(compare_arg)
    for idx, token in enumerate(tokens[:-1]):
        if token == "--mintx-component-read-terminal-extend-require-max-shared-path-relation":
            return tokens[idx + 1]
    return ""


def compare_variant_arg(compare_variant: str, compare_arg: str) -> str:
    if not compare_variant or not compare_arg:
        return ""
    return (
        f"--compare-variant {shlex.quote(compare_variant)} "
        f"{shlex.quote(compare_arg)}"
    )


def read_terminal_required_report_sum(compare_arg: str) -> str:
    if not compare_arg:
        return ""
    return "component_path_read_terminal_extended_paths>=1"


def read_terminal_required_eval_sum_delta(compare_arg: str) -> str:
    if not compare_arg:
        return ""
    return DEFAULT_READ_TERMINAL_EVAL_SUM_DELTA


def read_terminal_candidate_delta_gate(compare_arg: str) -> str:
    if not compare_arg:
        return ""
    return "recall_failure_completion_extend_transcripts<=-1"


def joined_required_values(rows: list[dict[str, str]], field: str) -> str:
    return combine_required_values(*(row.get(field, "") for row in rows))


def required_values(rows: list[dict[str, str]], field: str) -> list[str]:
    return split_required_values(joined_required_values(rows, field))


def summary_filter_group_path_values(rows: list[dict[str, str]]) -> list[str]:
    values: list[str] = []
    seen: set[str] = set()
    for row in rows:
        row_values = split_required_values(row.get("summary_filter_group_paths", ""))
        if not row_values:
            row_values = split_required_values(row.get("_summary_filter_group_path", ""))
        for value in row_values:
            if value in seen:
                continue
            seen.add(value)
            values.append(value)
    return values


def combine_required_values(*values: str) -> str:
    out: list[str] = []
    seen: set[str] = set()
    for raw_value in values:
        for value in split_required_values(raw_value):
            if value in seen:
                continue
            seen.add(value)
            out.append(value)
    return ";".join(out)


def split_required_values(value: str) -> list[str]:
    return [part.strip() for part in value.split(";") if part.strip()]


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.stem, path


def resolve_path(raw: str, base: Path) -> Path:
    path = Path(raw)
    if path.is_absolute():
        return path
    return base / path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def per_run_fieldnames(rows: list[dict[str, str]]) -> list[str]:
    preferred = [
        "_summary_label",
        "_summary_path",
        "_recommendation_path",
        "_run_key",
        "_summary_species",
        "_summary_scenario",
        "_summary_sample_id",
        "_summary_compare_variant",
        *OUTPUT_FIELDS,
    ]
    return preferred + sorted({key for row in rows for key in row if key not in preferred})


def safe_label(value: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_")
    return safe or "all"


def first_nonempty(rows: list[dict[str, str]], field: str) -> str:
    for row in rows:
        value = row.get(field, "")
        if value:
            return value
    return ""


def sum_float(rows: list[dict[str, str]], field: str) -> float:
    return sum(parse_float(row.get(field, "")) for row in rows)


def parse_float(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def parse_int(value: str) -> int:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def safe_ratio(numerator: float, denominator: float) -> float:
    if denominator <= 0:
        return 0.0
    return numerator / denominator


def format_optional_ratio(numerator: float, denominator: float) -> str:
    if denominator <= 0:
        return ""
    return format_number(numerator / denominator)


def format_number(value: float) -> str:
    if abs(value - round(value)) < 1e-9:
        return str(int(round(value)))
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
