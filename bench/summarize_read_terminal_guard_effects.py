#!/usr/bin/env python3
"""Aggregate read-terminal relation-guard summaries across compare runs."""

from __future__ import annotations

import argparse
import csv
import math
import shlex
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


GUARD_ORDER = [
    "any",
    "non-internal-variant",
    "terminal-extension",
    "terminal-overlap",
    "terminal-extension-or-overlap",
]

COUNT_FIELDS = [
    "final_step_rows",
    "mate_evaluated_rows",
    "no_mate_rows",
    "guard_pass_rows",
    "guard_fail_rows",
    "effective_pass_rows",
    "effective_reject_rows",
    "truth_evaluated",
    "truth_supported",
    "truth_contained",
    "contains_truth",
    "truth_uncontained",
    "truth_uncontained_truth_kmer_supported",
    "truth_uncontained_novel",
    "guard_pass_truth_evaluated",
    "guard_pass_truth_supported",
    "guard_pass_truth_contained",
    "guard_pass_contains_truth",
    "guard_pass_truth_uncontained",
    "guard_fail_truth_evaluated",
    "guard_fail_truth_supported",
    "guard_fail_truth_contained",
    "guard_fail_contains_truth",
    "guard_fail_truth_uncontained",
    "effective_pass_truth_evaluated",
    "effective_pass_truth_supported",
    "effective_pass_truth_contained",
    "effective_pass_contains_truth",
    "effective_pass_truth_uncontained",
    "no_mate_truth_evaluated",
    "no_mate_truth_supported",
    "no_mate_truth_contained",
    "no_mate_contains_truth",
    "no_mate_truth_uncontained",
]

RATE_FIELDS = [
    ("mate_evaluated_fraction", "mate_evaluated_rows", "final_step_rows"),
    ("effective_reject_fraction", "effective_reject_rows", "final_step_rows"),
    ("guard_fail_fraction", "guard_fail_rows", "mate_evaluated_rows"),
    ("truth_supported_retention", "effective_pass_truth_supported", "truth_supported"),
    ("truth_supported_reject_fraction", "guard_fail_truth_supported", "truth_supported"),
    ("truth_contained_retention", "effective_pass_truth_contained", "truth_contained"),
    ("truth_contained_reject_fraction", "guard_fail_truth_contained", "truth_contained"),
    ("contains_truth_retention", "effective_pass_contains_truth", "contains_truth"),
    ("contains_truth_reject_fraction", "guard_fail_contains_truth", "contains_truth"),
    ("truth_uncontained_retention", "effective_pass_truth_uncontained", "truth_uncontained"),
    ("truth_uncontained_reject_fraction", "guard_fail_truth_uncontained", "truth_uncontained"),
]

BASE_FIELDS = [
    "group",
    "guard",
    "recommended",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "runs",
    "input_rows",
    "source_paths",
    "summary_filter_args",
    "summary_filter_group_paths",
    "summary_filter_group_next_stage",
    "required_report_sum",
]

COUNTER_FIELDS = [
    "mate_relation_counts",
    "guard_pass_relation_counts",
    "guard_fail_relation_counts",
]

PLAN_GATE_FIELDS = [
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
]

RECOMMENDATION_FIELDS = [
    "group",
    "recommended",
    "guard",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "compare_variant",
    "compare_variant_arg",
    "summary_filter_args",
    "summary_filter_group_paths",
    "summary_filter_group_next_stage",
    "mintx_arg",
    "compare_arg",
    "panel_arg",
    "required_report_sum",
    *PLAN_GATE_FIELDS,
    "runs",
    "effective_reject_rows",
    "truth_supported_retention",
    "truth_contained_retention",
    "contains_truth_retention",
    "truth_uncontained_reject_fraction",
]

SINGLE_RECOMMENDATION_FIELDS = [
    "recommended",
    "guard",
    "recommendation_status",
    "recommendation_reason",
    "group_count",
    "groups",
    "mintx_arg",
    "compare_arg",
    "panel_arg",
]

VARIANT_PLAN_FIELDS = [
    "group",
    "recommended",
    "guard",
    "compare_variant",
    "compare_variant_arg",
    "summary_filter_args",
    "summary_filter_group_paths",
    "summary_filter_group_next_stage",
    "mintx_arg",
    "compare_arg",
    "panel_arg",
    "required_report_sum",
    *PLAN_GATE_FIELDS,
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "runs",
    "effective_reject_rows",
    "truth_supported_retention",
    "truth_contained_retention",
    "contains_truth_retention",
    "truth_uncontained_reject_fraction",
]


@dataclass(frozen=True)
class SummaryFilterGroup:
    filters: dict[str, str]
    summary_filter_group_paths: list[str]
    required_report_sums: list[str]
    required_eval_sum_deltas: list[str]
    candidate_delta_gates: list[str]
    required_summary_sum_deltas: list[str]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        action="append",
        default=[],
        help="compare summary.tsv, panel_summary.tsv, or LABEL=PATH; may be repeated",
    )
    parser.add_argument(
        "--guard-summary",
        action="append",
        default=[],
        help="direct mate_relation_guard_summary TSV, or LABEL=PATH; may be repeated",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--per-run-out",
        type=Path,
        help="optional normalized per-run guard rows used in the aggregate",
    )
    parser.add_argument(
        "--recommendation-out",
        type=Path,
        help=(
            "optional compact per-group recommended guard TSV with ready-to-use "
            "MinTx/compare flags; implies --recommend"
        ),
    )
    parser.add_argument(
        "--single-recommendation-out",
        type=Path,
        help=(
            "optional one-row TSV for a single guard recommended by every group; "
            "implies --recommend"
        ),
    )
    parser.add_argument(
        "--variant-plan-out",
        type=Path,
        help=(
            "optional per-group TSV with replay-ready --compare-variant strings "
            "for recommended guards; implies --recommend"
        ),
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
        "--guard",
        action="append",
        default=[],
        choices=GUARD_ORDER,
        help="guard to keep; may be repeated",
    )
    parser.add_argument(
        "--require-summary-status",
        default="ok",
        help="required read_terminal_applied_summary_status; empty disables the filter",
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
        "--recommend",
        action="store_true",
        help="rank non-any guards by safe truth retention and useful rejection",
    )
    parser.add_argument(
        "--require-recommendation",
        action="store_true",
        help=(
            "return non-zero if any aggregate group lacks a recommended non-any "
            "guard; implies --recommend"
        ),
    )
    parser.add_argument(
        "--require-single-recommendation",
        action="store_true",
        help=(
            "return non-zero unless every aggregate group recommends the same "
            "non-any guard; implies --recommend"
        ),
    )
    parser.add_argument(
        "--min-truth-supported-retention",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--min-truth-contained-retention",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--min-input-rows",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--min-contains-truth-retention",
        type=float,
        default=1.0,
        help=(
            "minimum retention fraction for rows whose applied sequence contains "
            "a full truth transcript before a guard can be recommended"
        ),
    )
    parser.add_argument(
        "--min-effective-reject-rows",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--min-truth-uncontained-reject-rows",
        type=float,
        default=0.0,
        help=(
            "minimum truth-uncontained rows a guard must reject before it can be "
            "recommended"
        ),
    )
    parser.add_argument(
        "--min-truth-uncontained-reject-fraction",
        type=float,
        default=0.0,
        help=(
            "minimum fraction of truth-uncontained rows a guard must reject before "
            "it can be recommended"
        ),
    )
    args = parser.parse_args()
    if (
        args.require_recommendation
        or args.require_single_recommendation
        or args.recommendation_out
        or args.single_recommendation_out
        or args.variant_plan_out
    ):
        args.recommend = True
    args._summary_filter_groups = read_summary_filter_groups(
        args.summary_filter_groups,
        args.summary_filter_group_next_stage,
    )

    rows, skipped = collect_rows(args)
    if args.guard:
        keep = set(args.guard)
        rows = [row for row in rows if row.get("guard") in keep]
    aggregate_rows = aggregate_rows_by_guard(rows, args)
    if args.recommend:
        annotate_recommendations(aggregate_rows, args)
    write_tsv(args.out, aggregate_rows, aggregate_fieldnames(aggregate_rows))
    if args.per_run_out:
        write_tsv(args.per_run_out, rows, per_run_fieldnames(rows))
    recommendations: list[dict[str, str]] = []
    if args.recommendation_out or args.variant_plan_out:
        recommendations = recommendation_rows(aggregate_rows)
    if args.recommendation_out:
        write_tsv(
            args.recommendation_out,
            recommendations,
            RECOMMENDATION_FIELDS,
        )
    if args.variant_plan_out:
        write_tsv(
            args.variant_plan_out,
            variant_plan_rows(recommendations),
            VARIANT_PLAN_FIELDS,
        )
    single_recommendation = None
    single_recommendation_failures = []
    if args.single_recommendation_out or args.require_single_recommendation:
        single_recommendation, single_recommendation_failures = single_recommendation_row(
            aggregate_rows
        )
    if args.single_recommendation_out and single_recommendation is not None:
        write_tsv(
            args.single_recommendation_out,
            [single_recommendation],
            SINGLE_RECOMMENDATION_FIELDS,
        )
    recommendation_failures = []
    if args.require_recommendation:
        recommendation_failures = missing_recommendations(aggregate_rows)
    if args.require_single_recommendation:
        for message in single_recommendation_failures:
            print(message, file=sys.stderr)
    for message in recommendation_failures:
        print(message, file=sys.stderr)
    for message in skipped:
        print(message, file=sys.stderr)
    if (
        (args.require_single_recommendation and single_recommendation_failures)
        or recommendation_failures
        or (skipped and args.fail_on_missing)
    ):
        return 1
    print(args.out)
    return 0


def collect_rows(args: argparse.Namespace) -> tuple[list[dict[str, str]], list[str]]:
    rows: list[dict[str, str]] = []
    skipped: list[str] = []
    for spec in args.summary:
        label, summary_path = parse_input_spec(spec)
        summary_rows, summary_skipped = rows_from_summary(label, summary_path, args)
        rows.extend(summary_rows)
        skipped.extend(summary_skipped)
    for spec in args.guard_summary:
        label, guard_path = parse_input_spec(spec)
        direct_rows, direct_skipped = rows_from_guard_summary(
            label,
            guard_path,
            {},
            guard_path,
            f"guard:{label}:{guard_path}",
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
        status = summary_row.get("read_terminal_applied_summary_status", "")
        if args.require_summary_status and status != args.require_summary_status:
            skipped.append(
                f"{summary_path}:{idx}: skipped summary status {status or '<empty>'}"
            )
            continue
        guard_raw = summary_row.get("read_terminal_applied_summary_guard", "")
        if not guard_raw:
            skipped.append(f"{summary_path}:{idx}: missing guard summary path")
            continue
        guard_path = resolve_path(guard_raw, summary_path.parent)
        run_key = f"summary:{label}:{summary_path}:{idx}"
        guard_rows, guard_skipped = rows_from_guard_summary(
            label,
            guard_path,
            summary_row,
            summary_path,
            run_key,
        )
        rows.extend(guard_rows)
        skipped.extend(guard_skipped)
    return rows, skipped


def rows_from_guard_summary(
    label: str,
    guard_path: Path,
    summary_row: dict[str, str],
    summary_path: Path,
    run_key: str,
) -> tuple[list[dict[str, str]], list[str]]:
    if not guard_path.exists():
        return [], [f"missing guard summary: {guard_path}"]
    rows = []
    for guard_row in read_tsv(guard_path):
        row = dict(guard_row)
        row["_summary_label"] = label
        row["_summary_path"] = str(summary_path)
        row["_guard_summary_path"] = str(guard_path)
        row["_run_key"] = run_key
        for key, value in summary_row.items():
            row[f"_summary_{key}"] = value
        rows.append(row)
    return rows, []


def aggregate_rows_by_guard(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    groups: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        guard = row.get("guard", "")
        if not guard:
            continue
        groups[(group_key(row, args.group_by, args.group_column), guard)].append(row)

    output = []
    for (group, guard), group_rows in sorted(
        groups.items(), key=lambda item: (item[0][0], guard_sort_key(item[0][1]))
    ):
        output.append(summarize_group(group, guard, group_rows, args))
    return output


def summarize_group(
    group: str,
    guard: str,
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    totals = {field: sum_float(rows, field) for field in COUNT_FIELDS}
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
    candidate_delta_gate = combine_required_values(
        joined_required_values(rows, "candidate_delta_gate"),
        filter_candidate_delta_gate,
    )
    result = {
        "group": group,
        "guard": guard,
        "recommended": "",
        "recommendation_rank": "",
        "recommendation_status": "",
        "recommendation_reason": "",
        "recommendation_score": "",
        "runs": str(len({row.get("_run_key", "") for row in rows})),
        "input_rows": str(len(rows)),
        "source_paths": ";".join(
            sorted({row.get("_guard_summary_path", "") for row in rows if row.get("_guard_summary_path", "")})
        ),
        "summary_filter_args": summary_filter_args(group),
        "summary_filter_group_paths": summary_filter_group_required_values(
            args._summary_filter_groups,
            group,
            "summary_filter_group_paths",
        ),
        "summary_filter_group_next_stage": summary_filter_group_next_stage(
            args.summary_filter_groups,
            args.summary_filter_group_next_stage,
        ),
        "required_report_sum": filter_required_report_sum,
        "required_eval_sum_delta": combine_required_values(
            joined_required_values(rows, "required_eval_sum_delta"),
            filter_required_eval_sum_delta,
        ),
        "candidate_delta_gate": candidate_delta_gate,
        "required_summary_sum_delta": (
            combine_required_values(
                joined_required_values(rows, "required_summary_sum_delta"),
                filter_required_summary_sum_delta,
                candidate_delta_gate,
            )
        ),
    }
    for field in COUNT_FIELDS:
        result[field] = format_number(totals[field])
    for name, numerator, denominator in RATE_FIELDS:
        result[name] = format_optional_ratio(totals[numerator], totals[denominator])
    for field in COUNTER_FIELDS:
        result[field] = format_counter(sum_counters(rows, field))
    return result


def annotate_recommendations(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> None:
    by_group: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_group[row["group"]].append(row)
    for group_rows in by_group.values():
        candidates = []
        for row in group_rows:
            guard = row.get("guard", "")
            if guard == "any":
                row["recommended"] = "false"
                row["recommendation_status"] = "baseline_guard"
                row["recommendation_reason"] = "non_filtering_guard"
                continue
            reason = recommendation_rejection_reason(row, args)
            if reason:
                row["recommended"] = "false"
                row["recommendation_status"] = "rejected"
                row["recommendation_reason"] = reason
                continue
            candidates.append(row)
        candidates.sort(key=recommendation_sort_key)
        for rank, row in enumerate(candidates, start=1):
            row["recommended"] = "true" if rank == 1 else "false"
            row["recommendation_rank"] = str(rank)
            row["recommendation_status"] = (
                "recommended" if rank == 1 else "passing_candidate"
            )
            row["recommendation_reason"] = "passes_retention_and_rejects_rows"
            row["recommendation_score"] = format_number(recommendation_score(row))
        for row in group_rows:
            if row.get("recommended") == "":
                row["recommended"] = "false"
                row["recommendation_status"] = "rejected"
                row["recommendation_reason"] = "no_recommendation"


def missing_recommendations(rows: list[dict[str, str]]) -> list[str]:
    if not rows:
        return ["no guard-effect aggregate rows available for recommendation"]
    failures = []
    by_group: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_group[row.get("group", "")].append(row)
    for group, group_rows in sorted(by_group.items()):
        if any(row.get("recommended") == "true" for row in group_rows):
            continue
        failures.append(
            f"no recommended read-terminal guard for group {group or '<empty>'}: "
            f"{format_recommendation_statuses(group_rows)}"
        )
    return failures


def recommendation_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    by_group: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_group[row.get("group", "")].append(row)
    output = []
    for group, group_rows in sorted(by_group.items()):
        recommended = next(
            (row for row in group_rows if row.get("recommended") == "true"),
            None,
        )
        if recommended:
            output.append(recommendation_output_row(recommended))
            continue
        output.append(
            {
                "group": group,
                "recommended": "false",
                "guard": "",
                "recommendation_rank": "",
                "recommendation_status": "no_recommendation",
                "recommendation_reason": format_recommendation_statuses(group_rows),
                "recommendation_score": "",
                "compare_variant": "",
                "compare_variant_arg": "",
                "summary_filter_args": summary_filter_args(group),
                "summary_filter_group_paths": combine_required_values(
                    *(row.get("summary_filter_group_paths", "") for row in group_rows)
                ),
                "summary_filter_group_next_stage": combine_required_values(
                    *(row.get("summary_filter_group_next_stage", "") for row in group_rows)
                ),
                "mintx_arg": "",
                "compare_arg": "",
                "panel_arg": "",
                "runs": "",
                "effective_reject_rows": "",
                "truth_supported_retention": "",
                "truth_contained_retention": "",
                "contains_truth_retention": "",
                "truth_uncontained_reject_fraction": "",
            }
        )
    return output


def recommendation_output_row(row: dict[str, str]) -> dict[str, str]:
    guard = row.get("guard", "")
    compare_arg = compare_guard_arg(guard)
    compare_variant = guard_variant_label(row.get("group", ""), guard)
    return {
        "group": row.get("group", ""),
        "recommended": "true",
        "guard": guard,
        "recommendation_rank": row.get("recommendation_rank", ""),
        "recommendation_status": row.get("recommendation_status", ""),
        "recommendation_reason": row.get("recommendation_reason", ""),
        "recommendation_score": row.get("recommendation_score", ""),
        "compare_variant": compare_variant,
        "compare_variant_arg": compare_variant_arg(compare_variant, compare_arg),
        "summary_filter_args": row.get("summary_filter_args", ""),
        "summary_filter_group_paths": row.get("summary_filter_group_paths", ""),
        "summary_filter_group_next_stage": row.get(
            "summary_filter_group_next_stage",
            "",
        ),
        "mintx_arg": mintx_guard_arg(guard),
        "compare_arg": compare_arg,
        "panel_arg": compare_arg,
        "required_report_sum": combine_required_values(
            row.get("required_report_sum", ""),
            guard_required_report_sum(guard),
        ),
        "required_eval_sum_delta": row.get("required_eval_sum_delta", ""),
        "candidate_delta_gate": row.get("candidate_delta_gate", ""),
        "required_summary_sum_delta": row.get("required_summary_sum_delta", ""),
        "runs": row.get("runs", ""),
        "effective_reject_rows": row.get("effective_reject_rows", ""),
        "truth_supported_retention": row.get("truth_supported_retention", ""),
        "truth_contained_retention": row.get("truth_contained_retention", ""),
        "contains_truth_retention": row.get("contains_truth_retention", ""),
        "truth_uncontained_reject_fraction": row.get(
            "truth_uncontained_reject_fraction",
            "",
        ),
    }


def variant_plan_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [variant_plan_output_row(row) for row in rows]


def variant_plan_output_row(row: dict[str, str]) -> dict[str, str]:
    recommended = row.get("recommended") == "true" and bool(row.get("guard", ""))
    compare_variant = (
        guard_variant_label(row.get("group", ""), row.get("guard", ""))
        if recommended
        else ""
    )
    compare_arg = row.get("compare_arg", "") if recommended else ""
    return {
        "group": row.get("group", ""),
        "recommended": row.get("recommended", ""),
        "guard": row.get("guard", ""),
        "compare_variant": compare_variant,
        "compare_variant_arg": compare_variant_arg(compare_variant, compare_arg),
        "summary_filter_args": row.get("summary_filter_args", ""),
        "summary_filter_group_paths": row.get("summary_filter_group_paths", ""),
        "summary_filter_group_next_stage": row.get(
            "summary_filter_group_next_stage",
            "",
        ),
        "mintx_arg": row.get("mintx_arg", "") if recommended else "",
        "compare_arg": compare_arg,
        "panel_arg": row.get("panel_arg", "") if recommended else "",
        "required_report_sum": row.get("required_report_sum", "") if recommended else "",
        "required_eval_sum_delta": row.get("required_eval_sum_delta", "") if recommended else "",
        "candidate_delta_gate": row.get("candidate_delta_gate", "") if recommended else "",
        "required_summary_sum_delta": (
            row.get("required_summary_sum_delta", "") if recommended else ""
        ),
        "recommendation_rank": row.get("recommendation_rank", ""),
        "recommendation_status": row.get("recommendation_status", ""),
        "recommendation_reason": row.get("recommendation_reason", ""),
        "recommendation_score": row.get("recommendation_score", ""),
        "runs": row.get("runs", ""),
        "effective_reject_rows": row.get("effective_reject_rows", ""),
        "truth_supported_retention": row.get("truth_supported_retention", ""),
        "truth_contained_retention": row.get("truth_contained_retention", ""),
        "contains_truth_retention": row.get("contains_truth_retention", ""),
        "truth_uncontained_reject_fraction": row.get(
            "truth_uncontained_reject_fraction",
            "",
        ),
    }


def mintx_guard_arg(guard: str) -> str:
    if not guard:
        return ""
    return f"--component-read-terminal-extend-require-max-shared-path-relation {guard}"


def compare_guard_arg(guard: str) -> str:
    if not guard:
        return ""
    return (
        "--mintx-component-read-terminal-extend-require-max-shared-path-relation "
        f"{guard}"
    )


def guard_variant_label(group: str, guard: str) -> str:
    label = f"guard_{safe_label(guard)}"
    if group and group != "all":
        label = f"{label}__{safe_label(group)}"
    return label


def compare_variant_arg(compare_variant: str, compare_arg: str) -> str:
    if not compare_variant or not compare_arg:
        return ""
    return (
        f"--compare-variant {shlex.quote(compare_variant)} "
        f"{shlex.quote(compare_arg)}"
    )


def guard_required_report_sum(guard: str) -> str:
    if not guard:
        return ""
    return "read_terminal_applied_summary_guard_mate_evaluated_rows>=1"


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


def safe_label(text: str) -> str:
    label = "".join(ch if ch.isalnum() or ch in "._-" else "-" for ch in text.strip())
    label = label.strip(".-_")
    if not label:
        return "ungrouped"
    return label


def single_recommendation_row(
    rows: list[dict[str, str]],
) -> tuple[dict[str, str], list[str]]:
    if not rows:
        row = base_single_recommendation_row(
            recommended="false",
            guard="",
            status="no_recommendation",
            reason="no_guard_effect_rows",
            groups=[],
        )
        return row, ["no guard-effect aggregate rows available for recommendation"]
    by_group: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_group[row.get("group", "")].append(row)

    recommended_rows = []
    missing = []
    for group, group_rows in sorted(by_group.items()):
        recommended = next(
            (row for row in group_rows if row.get("recommended") == "true"),
            None,
        )
        if recommended is None:
            missing.append(
                f"{group or '<empty>'}: {format_recommendation_statuses(group_rows)}"
            )
            continue
        recommended_rows.append(recommended)

    if missing:
        reason = "missing_group_recommendation: " + "; ".join(missing)
        row = base_single_recommendation_row(
            recommended="false",
            guard="",
            status="no_recommendation",
            reason=reason,
            groups=sorted(by_group),
        )
        return row, [reason]

    guards: dict[str, list[str]] = defaultdict(list)
    for row in recommended_rows:
        guards[row.get("guard", "")].append(row.get("group", ""))
    if len(guards) != 1:
        reason = "multiple_recommended_guards: " + "; ".join(
            f"{guard or '<empty>'}={','.join(sorted(groups))}"
            for guard, groups in sorted(guards.items(), key=lambda item: guard_sort_key(item[0]))
        )
        row = base_single_recommendation_row(
            recommended="false",
            guard="",
            status="multiple_recommended_guards",
            reason=reason,
            groups=sorted(by_group),
        )
        return row, [reason]

    guard = next(iter(guards))
    row = base_single_recommendation_row(
        recommended="true",
        guard=guard,
        status="recommended",
        reason="all_groups_recommend_same_guard",
        groups=sorted(by_group),
    )
    return row, []


def base_single_recommendation_row(
    *,
    recommended: str,
    guard: str,
    status: str,
    reason: str,
    groups: list[str],
) -> dict[str, str]:
    return {
        "recommended": recommended,
        "guard": guard,
        "recommendation_status": status,
        "recommendation_reason": reason,
        "group_count": str(len(groups)),
        "groups": ";".join(groups),
        "mintx_arg": mintx_guard_arg(guard),
        "compare_arg": compare_guard_arg(guard),
        "panel_arg": compare_guard_arg(guard),
    }


def format_recommendation_statuses(rows: list[dict[str, str]]) -> str:
    parts = []
    for row in sorted(rows, key=lambda item: guard_sort_key(item.get("guard", ""))):
        status = row.get("recommendation_status", "") or "unranked"
        reason = row.get("recommendation_reason", "") or "none"
        parts.append(f"{row.get('guard', '<missing>')}={status}:{reason}")
    return "; ".join(parts)


def recommendation_rejection_reason(
    row: dict[str, str],
    args: argparse.Namespace,
) -> str:
    if parse_float(row.get("input_rows", "")) < args.min_input_rows:
        return "input_rows_below_min"
    effective_reject = parse_float(row.get("effective_reject_rows", ""))
    if effective_reject < args.min_effective_reject_rows:
        return "below_min_effective_reject_rows"
    truth_uncontained_reject = parse_float(
        row.get("guard_fail_truth_uncontained", "")
    )
    if truth_uncontained_reject < args.min_truth_uncontained_reject_rows:
        return "below_min_truth_uncontained_reject_rows"
    truth_uncontained_reject_fraction = parse_float(
        row.get("truth_uncontained_reject_fraction", "")
    )
    if (
        truth_uncontained_reject_fraction + 1e-12
        < args.min_truth_uncontained_reject_fraction
    ):
        return "truth_uncontained_reject_fraction_below_min"
    supported_retention = parse_float_default(row.get("truth_supported_retention", ""), 1.0)
    if supported_retention + 1e-12 < args.min_truth_supported_retention:
        return "truth_supported_retention_below_min"
    contained_retention = parse_float_default(row.get("truth_contained_retention", ""), 1.0)
    if contained_retention + 1e-12 < args.min_truth_contained_retention:
        return "truth_contained_retention_below_min"
    contains_truth_retention = parse_float_default(
        row.get("contains_truth_retention", ""), 1.0
    )
    if contains_truth_retention + 1e-12 < args.min_contains_truth_retention:
        return "contains_truth_retention_below_min"
    return ""


def recommendation_sort_key(row: dict[str, str]) -> tuple[float, float, float, int]:
    return (
        -parse_float(row.get("truth_uncontained_reject_fraction", "")),
        -parse_float(row.get("effective_reject_rows", "")),
        parse_float(row.get("contains_truth_reject_fraction", "")),
        parse_float(row.get("truth_supported_reject_fraction", "")),
        guard_sort_key(row.get("guard", "")),
    )


def recommendation_score(row: dict[str, str]) -> float:
    return (
        parse_float(row.get("truth_uncontained_reject_fraction", ""))
        - parse_float(row.get("truth_supported_reject_fraction", ""))
        - parse_float(row.get("contains_truth_reject_fraction", ""))
    )


def group_key(row: dict[str, str], group_by: str, columns: list[str]) -> str:
    if group_by == "all":
        return "all"
    if group_by == "summary_label":
        return row.get("_summary_label", "")
    if group_by == "columns":
        if not columns:
            return "all"
        return "|".join(
            f"{column}={row.get(f'_summary_{column}', '')}" for column in columns
        )
    raise ValueError(f"unknown group_by: {group_by}")


def split_group_items(group: str) -> list[str]:
    if "," in group:
        return [item for item in group.split(",") if item]
    return [item for item in group.split("|") if item]


def guard_sort_key(guard: str) -> int:
    try:
        return GUARD_ORDER.index(guard)
    except ValueError:
        return len(GUARD_ORDER)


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


def summary_filter_group_attribute(field: str) -> str:
    return {
        "required_report_sum": "required_report_sums",
        "required_eval_sum_delta": "required_eval_sum_deltas",
        "candidate_delta_gate": "candidate_delta_gates",
        "required_summary_sum_delta": "required_summary_sum_deltas",
        "summary_filter_group_paths": "summary_filter_group_paths",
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


def aggregate_fieldnames(rows: list[dict[str, str]]) -> list[str]:
    preferred = BASE_FIELDS + COUNT_FIELDS + [name for name, _, _ in RATE_FIELDS] + COUNTER_FIELDS
    return preferred + sorted({key for row in rows for key in row if key not in preferred})


def per_run_fieldnames(rows: list[dict[str, str]]) -> list[str]:
    preferred = [
        "_summary_label",
        "_summary_path",
        "_guard_summary_path",
        "_run_key",
        "guard",
    ] + COUNT_FIELDS + COUNTER_FIELDS
    return preferred + sorted({key for row in rows for key in row if key not in preferred})


def sum_float(rows: list[dict[str, str]], field: str) -> float:
    return sum(parse_float(row.get(field, "")) for row in rows)


def parse_float(text: str) -> float:
    if text == "":
        return 0.0
    try:
        value = float(text)
    except ValueError:
        return 0.0
    return value if math.isfinite(value) else 0.0


def parse_float_default(text: str, default: float) -> float:
    if text == "":
        return default
    try:
        value = float(text)
    except ValueError:
        return default
    return value if math.isfinite(value) else default


def format_optional_ratio(numerator: float, denominator: float) -> str:
    if denominator == 0:
        return ""
    return format_number(numerator / denominator)


def format_number(value: float) -> str:
    if math.isclose(value, round(value), rel_tol=0.0, abs_tol=1e-12):
        return str(int(round(value)))
    return f"{value:.12g}"


def sum_counters(rows: list[dict[str, str]], field: str) -> Counter[str]:
    counter: Counter[str] = Counter()
    for row in rows:
        counter.update(parse_counter(row.get(field, "")))
    return counter


def parse_counter(raw: str) -> Counter[str]:
    counter: Counter[str] = Counter()
    for item in raw.split(";"):
        if not item:
            continue
        key, sep, value = item.rpartition(":")
        if not sep or not key:
            continue
        counter[key] += parse_float(value)
    return counter


def format_counter(counter: Counter[str]) -> str:
    return ";".join(f"{key}:{format_number(counter[key])}" for key in sorted(counter))


if __name__ == "__main__":
    raise SystemExit(main())
