#!/usr/bin/env python3
"""Aggregate boundary-join candidate threshold sweeps across runs."""

from __future__ import annotations

import argparse
import csv
import math
import re
import shlex
import sys
from dataclasses import dataclass
from pathlib import Path


REPLAY_THRESHOLD_ARG = "--mintx-component-boundary-join-min-local-fit-abundance-fraction"

COUNT_FIELDS = [
    "records",
    "kept_records",
    "dropped_records",
    "positive_records",
    "kept_positive_records",
    "dropped_positive_records",
    "rejected_records",
    "kept_rejected_records",
    "dropped_rejected_records",
    "unknown_records",
    "kept_unknown_records",
    "dropped_unknown_records",
    "truth_evaluated_records",
    "kept_truth_evaluated_records",
    "dropped_truth_evaluated_records",
    "truth_supported_records",
    "kept_truth_supported_records",
    "dropped_truth_supported_records",
    "truth_contained_records",
    "kept_truth_contained_records",
    "dropped_truth_contained_records",
    "truth_uncontained_records",
    "kept_truth_uncontained_records",
    "dropped_truth_uncontained_records",
    "truth_unknown_records",
    "kept_truth_unknown_records",
    "dropped_truth_unknown_records",
    "consolidating_records",
    "kept_consolidating_records",
    "dropped_consolidating_records",
    "positive_consolidating_records",
    "kept_positive_consolidating_records",
    "dropped_positive_consolidating_records",
    "rejected_consolidating_records",
    "kept_rejected_consolidating_records",
    "dropped_rejected_consolidating_records",
    "truth_supported_consolidating_records",
    "kept_truth_supported_consolidating_records",
    "dropped_truth_supported_consolidating_records",
    "truth_uncontained_consolidating_records",
    "kept_truth_uncontained_consolidating_records",
    "dropped_truth_uncontained_consolidating_records",
    "existing_container_records",
    "existing_container_same_component_records",
    "existing_container_exact_records",
    "existing_container_prefix_records",
    "existing_container_suffix_records",
    "existing_container_internal_records",
    "existing_container_left_overhang_records",
    "existing_container_right_overhang_records",
    "non_existing_container_records",
    "kept_non_existing_container_records",
    "dropped_non_existing_container_records",
    "truth_supported_non_existing_container_records",
    "kept_truth_supported_non_existing_container_records",
    "dropped_truth_supported_non_existing_container_records",
    "truth_uncontained_non_existing_container_records",
    "kept_truth_uncontained_non_existing_container_records",
    "dropped_truth_uncontained_non_existing_container_records",
    "accepted_records",
    "accepted_kept",
    "accepted_dropped",
    "rescued_records",
    "rescued_kept",
    "rescued_dropped",
    "selected_records",
    "selected_kept",
    "selected_dropped",
    "no_containment_rejected_records",
    "no_containment_rejected_kept",
    "no_containment_rejected_dropped",
    "selection_rejected_records",
    "selection_rejected_kept",
    "selection_rejected_dropped",
    "fit_rejected_records",
    "fit_rejected_kept",
    "fit_rejected_dropped",
]

RATE_FIELDS = [
    ("kept_record_fraction", "kept_records", "records"),
    ("positive_recall", "kept_positive_records", "positive_records"),
    ("rejected_drop_rate", "dropped_rejected_records", "rejected_records"),
    ("unknown_drop_rate", "dropped_unknown_records", "unknown_records"),
    ("truth_evaluated_drop_rate", "dropped_truth_evaluated_records", "truth_evaluated_records"),
    ("truth_supported_recall", "kept_truth_supported_records", "truth_supported_records"),
    ("truth_contained_recall", "kept_truth_contained_records", "truth_contained_records"),
    ("truth_uncontained_drop_rate", "dropped_truth_uncontained_records", "truth_uncontained_records"),
    ("consolidating_recall", "kept_consolidating_records", "consolidating_records"),
    (
        "positive_consolidating_recall",
        "kept_positive_consolidating_records",
        "positive_consolidating_records",
    ),
    (
        "rejected_consolidating_drop_rate",
        "dropped_rejected_consolidating_records",
        "rejected_consolidating_records",
    ),
    (
        "truth_supported_consolidating_recall",
        "kept_truth_supported_consolidating_records",
        "truth_supported_consolidating_records",
    ),
    (
        "truth_uncontained_consolidating_drop_rate",
        "dropped_truth_uncontained_consolidating_records",
        "truth_uncontained_consolidating_records",
    ),
    (
        "non_existing_container_recall",
        "kept_non_existing_container_records",
        "non_existing_container_records",
    ),
    (
        "truth_supported_non_existing_container_recall",
        "kept_truth_supported_non_existing_container_records",
        "truth_supported_non_existing_container_records",
    ),
    (
        "truth_uncontained_non_existing_container_drop_rate",
        "dropped_truth_uncontained_non_existing_container_records",
        "truth_uncontained_non_existing_container_records",
    ),
]

RATE_FIELD_NAMES = [field for field, _numerator, _denominator in RATE_FIELDS]

PLAN_GATE_FIELDS = [
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
]

BASE_FIELDS = [
    "group",
    "threshold",
    "recommended",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "compare_variant",
    "compare_variant_arg",
    "summary_filter_args",
    "summary_filter_group_paths",
    "summary_filter_group_next_stage",
    "summary_filter_group_replay_phase",
    "summary_filter_group_replay_order",
    "required_report_sum",
    *PLAN_GATE_FIELDS,
    "compare_arg",
    "panel_arg",
    "runs",
    "input_rows",
    "source_paths",
]

OUTPUT_FIELDS = BASE_FIELDS + COUNT_FIELDS + RATE_FIELD_NAMES
BOUNDARY_JOIN_PATCH_REQUIRED_REPORT_SUM = "component_path_boundary_join_patch_paths>=1"
BOUNDARY_JOIN_EXISTING_CONTAINER_EXACT_REQUIRED_REPORT_SUM = (
    "boundary_join_candidate_sweep_gate_existing_container_exact_records>=1"
)
BOUNDARY_JOIN_CANDIDATE_DELTA_GATE = (
    "recall_failure_completion_stitch_bridge_transcripts<=-1"
)
BOUNDARY_JOIN_REQUIRED_EVAL_SUM_DELTA = "interval_covered_75_recall>=0"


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


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--matrix",
        action="append",
        default=[],
        help="matrix.tsv path, or LABEL=PATH; may be repeated",
    )
    parser.add_argument(
        "--summary",
        action="append",
        default=[],
        help="summary.tsv/panel_summary.tsv path, or LABEL=PATH; may be repeated",
    )
    parser.add_argument(
        "--sweep",
        action="append",
        default=[],
        help="candidate sweep TSV path, or LABEL=PATH; may be repeated",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--per-run-out",
        type=Path,
        help="optional normalized per-run threshold rows used in the aggregate",
    )
    parser.add_argument(
        "--recommendation-out",
        type=Path,
        help="optional one-row-per-group rank-1 boundary-join threshold recommendation TSV",
    )
    parser.add_argument(
        "--variant-plan-out",
        type=Path,
        help="optional runner-ready compare-variant plan from rank-1 recommendations",
    )
    parser.add_argument(
        "--base-compare-arg",
        default="",
        help=(
            "bench/compare.py argument string for the boundary-join candidate being "
            "replayed; the recommended abundance threshold is inserted or replaced"
        ),
    )
    parser.add_argument(
        "--compare-variant-prefix",
        default="bjfit",
        help="prefix for compare_variant labels written to --variant-plan-out",
    )
    parser.add_argument(
        "--group-by",
        choices=["all", "variant", "matrix_label", "sweep_label", "columns"],
        default="variant",
        help="aggregation group; default keeps matrix variants separate",
    )
    parser.add_argument(
        "--group-column",
        action="append",
        default=[],
        help="input summary/matrix column used when --group-by columns; may be repeated",
    )
    parser.add_argument(
        "--threshold",
        action="append",
        type=float,
        default=[],
        help="threshold to keep; may be repeated",
    )
    parser.add_argument(
        "--thresholds",
        help="comma-separated thresholds to keep",
    )
    parser.add_argument(
        "--summary-filter-groups",
        action="append",
        default=[],
        type=Path,
        help=(
            "restrict summary/matrix rows to passing/recommended groups from this TSV; "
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
        help="return non-zero if a matrix row points to a missing or failed sweep",
    )
    parser.add_argument(
        "--recommend",
        action="store_true",
        help="rank threshold rows by conservative truth/status retention constraints",
    )
    parser.add_argument(
        "--require-recommendation",
        action="store_true",
        help="return non-zero when any group lacks a passing threshold recommendation",
    )
    parser.add_argument(
        "--min-positive-recall",
        type=float,
        default=1.0,
        help="minimum retained accepted/rescued/selected status fraction for recommendation",
    )
    parser.add_argument(
        "--min-truth-supported-recall",
        type=float,
        default=1.0,
        help="minimum retained truth-supported fraction for recommendation",
    )
    parser.add_argument(
        "--min-truth-contained-recall",
        type=float,
        default=1.0,
        help="minimum retained truth-contained fraction for recommendation",
    )
    parser.add_argument(
        "--min-records",
        type=float,
        default=0.0,
        help="minimum total candidate records required for recommendation",
    )
    parser.add_argument(
        "--min-runs",
        type=float,
        default=1.0,
        help="minimum independent runs required for recommendation",
    )
    parser.add_argument(
        "--min-input-rows",
        type=float,
        default=0.0,
        help="minimum aggregated threshold rows required for recommendation",
    )
    parser.add_argument(
        "--min-truth-supported-records",
        type=float,
        default=0.0,
        help="minimum truth-supported candidate records required for recommendation",
    )
    parser.add_argument(
        "--min-truth-uncontained-records",
        type=float,
        default=0.0,
        help="minimum truth-uncontained candidate records required for recommendation",
    )
    parser.add_argument(
        "--min-consolidating-records",
        type=float,
        default=0.0,
        help="minimum same-component consolidating candidate records required for recommendation",
    )
    parser.add_argument(
        "--min-kept-consolidating-records",
        type=float,
        default=0.0,
        help="minimum retained same-component consolidating records required for recommendation",
    )
    parser.add_argument(
        "--min-truth-supported-consolidating-records",
        type=float,
        default=0.0,
        help="minimum truth-supported consolidating records required for recommendation",
    )
    parser.add_argument(
        "--min-existing-container-records",
        type=float,
        default=0.0,
        help="minimum existing-contained container evidence rows required for recommendation",
    )
    parser.add_argument(
        "--min-existing-container-same-component-records",
        type=float,
        default=0.0,
        help="minimum same-component existing-container evidence rows required for recommendation",
    )
    parser.add_argument(
        "--min-existing-container-exact-records",
        type=float,
        default=0.0,
        help="minimum exact same-container rediscovery rows required for recommendation",
    )
    parser.add_argument(
        "--min-kept-truth-supported-non-existing-container-records",
        type=float,
        default=0.0,
        help=(
            "minimum retained truth-supported rows that are not existing-container "
            "rediscoveries required for recommendation"
        ),
    )
    args = parser.parse_args()
    if args.variant_plan_out and not args.base_compare_arg.strip():
        print(
            "--variant-plan-out requires --base-compare-arg to avoid a no-op replay",
            file=sys.stderr,
        )
        return 1

    summary_filter_groups = read_summary_filter_groups(
        args.summary_filter_groups,
        args.summary_filter_group_next_stage,
    )
    args._summary_filter_groups = summary_filter_groups
    rows, skipped = collect_rows(
        args.matrix,
        args.summary,
        args.sweep,
        summary_filter_groups,
    )
    thresholds = selected_thresholds(args.threshold, args.thresholds)
    if thresholds:
        rows = [row for row in rows if threshold_is_selected(row, thresholds)]
    aggregate_rows = aggregate(rows, args)
    recommendations: list[dict[str, str]] = []
    if args.recommend or args.recommendation_out or args.variant_plan_out or args.require_recommendation:
        annotate_recommendations(aggregate_rows, args)
        recommendations = recommendation_rows(aggregate_rows, args)
    write_tsv(args.out, aggregate_rows, aggregate_fieldnames(aggregate_rows))
    if args.recommendation_out:
        write_tsv(args.recommendation_out, recommendations, OUTPUT_FIELDS)
    if args.variant_plan_out:
        write_tsv(args.variant_plan_out, variant_plan_rows(recommendations), OUTPUT_FIELDS)
    if args.per_run_out:
        write_tsv(args.per_run_out, rows, per_run_fieldnames(rows))
    if skipped:
        for message in skipped:
            print(message, file=sys.stderr)
    if skipped and args.fail_on_missing:
        return 1
    missing = [row for row in recommendations if row.get("recommended") != "true"]
    if args.require_recommendation and (missing or not recommendations):
        if not recommendations:
            print("no boundary-join threshold recommendation available", file=sys.stderr)
        for row in missing:
            group = row.get("group", "") or "<empty>"
            reason = row.get("recommendation_reason", "") or "no_recommendation"
            print(f"{group}: {reason}", file=sys.stderr)
        return 1
    print(args.out)
    return 0


def collect_rows(
    matrix_specs: list[str],
    summary_specs: list[str],
    sweep_specs: list[str],
    summary_filter_groups: list[SummaryFilterGroup],
) -> tuple[list[dict[str, str]], list[str]]:
    rows: list[dict[str, str]] = []
    skipped: list[str] = []
    for spec in matrix_specs:
        label, matrix_path = parse_input_spec(spec)
        matrix_rows, matrix_skipped = rows_from_summary_table(
            label,
            matrix_path,
            summary_filter_groups,
        )
        rows.extend(matrix_rows)
        skipped.extend(matrix_skipped)
    for spec in summary_specs:
        label, summary_path = parse_input_spec(spec)
        summary_rows, summary_skipped = rows_from_summary_table(
            label,
            summary_path,
            summary_filter_groups,
        )
        rows.extend(summary_rows)
        skipped.extend(summary_skipped)
    for spec in sweep_specs:
        label, sweep_path = parse_input_spec(spec)
        rows.extend(rows_from_sweep(label, "", "", sweep_path, {}))
    return rows, skipped


def rows_from_summary_table(
    label: str,
    summary_path: Path,
    summary_filter_groups: list[SummaryFilterGroup],
) -> tuple[list[dict[str, str]], list[str]]:
    rows: list[dict[str, str]] = []
    skipped: list[str] = []
    with summary_path.open(newline="") as handle:
        for index, summary_row in enumerate(csv.DictReader(handle, delimiter="\t"), start=1):
            if not row_matches_summary_filter_groups(summary_row, summary_filter_groups):
                continue
            status = summary_row.get("boundary_join_candidate_sweep_status", "")
            row_label = row_description(summary_row)
            if status and status != "ok":
                skipped.append(
                    f"skipping summary={summary_path} row={index} {row_label}: "
                    f"sweep_status={status}"
                )
                continue
            raw_sweep = summary_row.get("boundary_join_candidate_sweep", "")
            if not raw_sweep:
                continue
            sweep_path = resolve_existing_path(raw_sweep, summary_path.parent)
            if not sweep_path.is_file():
                skipped.append(
                    f"skipping summary={summary_path} row={index} {row_label}: "
                    f"missing_sweep={raw_sweep}"
                )
                continue
            context = {f"_row_{key}": value for key, value in summary_row.items()}
            rows.extend(
                rows_from_sweep(
                    label,
                    str(summary_path),
                    summary_row.get("variant", "") or summary_row.get("compare_variant", ""),
                    sweep_path,
                    context,
                )
            )
    return rows, skipped


def rows_from_sweep(
    matrix_label: str,
    matrix_path: str,
    variant: str,
    sweep_path: Path,
    context: dict[str, str],
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with sweep_path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            copied = dict(row)
            copied["_matrix_label"] = matrix_label
            copied["_matrix_path"] = matrix_path
            copied["_variant"] = variant
            copied["_sweep_path"] = str(sweep_path)
            copied.update(context)
            copied["_run_key"] = "|".join(
                [
                    matrix_label,
                    matrix_path,
                    variant,
                    str(sweep_path),
                    copied.get("label", ""),
                    copied.get("source", ""),
                ]
            )
            rows.append(copied)
    return rows


def row_description(row: dict[str, str]) -> str:
    parts = []
    for key in ["variant", "compare_variant", "tool", "species", "scenario", "sample_id", "seed"]:
        value = row.get(key, "")
        if value:
            parts.append(f"{key}={value}")
    return " ".join(parts)


def aggregate(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    grouped: dict[tuple[str, float], list[dict[str, str]]] = {}
    for row in rows:
        threshold = parse_float(row.get("threshold", ""))
        if threshold is None:
            continue
        grouped.setdefault(
            (group_value(row, args.group_by, args.group_column), threshold),
            [],
        ).append(row)

    output: list[dict[str, str]] = []
    for (group, threshold), group_rows in sorted(grouped.items(), key=lambda item: (item[0][0], item[0][1])):
        sums = {field: sum_int_field(group_rows, field) for field in COUNT_FIELDS}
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
        result = {
            "group": group,
            "threshold": format_number(threshold),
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
            "runs": str(len({row["_run_key"] for row in group_rows})),
            "input_rows": str(len(group_rows)),
            "source_paths": ";".join(sorted({row["_sweep_path"] for row in group_rows})),
            "required_report_sum": filter_required_report_sum,
            "required_eval_sum_delta": combine_required_values(
                joined_required_values(group_rows, "required_eval_sum_delta"),
                filter_required_eval_sum_delta,
            ),
            "candidate_delta_gate": combine_required_values(
                joined_required_values(group_rows, "candidate_delta_gate"),
                filter_candidate_delta_gate,
            ),
            "required_summary_sum_delta": combine_required_values(
                joined_required_values(group_rows, "required_summary_sum_delta"),
                filter_required_summary_sum_delta,
            ),
        }
        for field in COUNT_FIELDS:
            if sums[field] != 0 or any(field in row for row in group_rows):
                result[field] = format_number(sums[field])
        for rate_field, numerator, denominator in RATE_FIELDS:
            result[rate_field] = format_rate(sums[numerator], sums[denominator])
        output.append(result)
    return output


def annotate_recommendations(rows: list[dict[str, str]], args: argparse.Namespace) -> None:
    by_group: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        by_group.setdefault(row["group"], []).append(row)
    for group_rows in by_group.values():
        scored: list[tuple[tuple[float, ...], dict[str, str]]] = []
        for row in group_rows:
            status, reasons = recommendation_status(row, args)
            score = recommendation_score(row)
            row["recommended"] = "false"
            row["recommendation_rank"] = ""
            row["recommendation_status"] = status
            row["recommendation_reason"] = ";".join(reasons)
            row["recommendation_score"] = format_number(score[0])
            clear_replay_fields(row)
            if status == "candidate":
                add_replay_fields(row, args)
                scored.append((score, row))
        for rank, (_score, row) in enumerate(sorted(scored, key=lambda item: item[0], reverse=True), start=1):
            row["recommendation_rank"] = str(rank)
            if rank == 1:
                row["recommended"] = "true"
                row["recommendation_status"] = "recommended"


def recommendation_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    by_group = {row["group"]: row for row in rows if row.get("recommended") == "true"}
    output = []
    for group in sorted({row.get("group", "") for row in rows}):
        row = by_group.get(group)
        if row is None:
            output.append(empty_recommendation_row(group, args))
        else:
            output.append({field: row.get(field, "") for field in OUTPUT_FIELDS})
    return output


def empty_recommendation_row(
    group: str,
    args: argparse.Namespace,
) -> dict[str, str]:
    return {field: "" for field in OUTPUT_FIELDS} | {
        "group": group,
        "recommended": "false",
        "recommendation_status": "no_recommendation",
        "recommendation_reason": "no_passing_boundary_join_threshold",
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
    }


def variant_plan_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    out = []
    for row in rows:
        copied = {field: row.get(field, "") for field in OUTPUT_FIELDS}
        if copied.get("recommended") != "true":
            clear_replay_fields(copied)
            clear_plan_gate_fields(copied)
        out.append(copied)
    return out


def clear_replay_fields(row: dict[str, str]) -> None:
    row["compare_variant"] = ""
    row["compare_variant_arg"] = ""
    row["summary_filter_args"] = summary_filter_args(row.get("group", ""))
    row["required_report_sum"] = ""
    row["compare_arg"] = ""
    row["panel_arg"] = ""


def clear_plan_gate_fields(row: dict[str, str]) -> None:
    for field in PLAN_GATE_FIELDS:
        row[field] = ""


def add_replay_fields(row: dict[str, str], args: argparse.Namespace) -> None:
    if not args.base_compare_arg.strip():
        return
    threshold = row.get("threshold", "")
    compare_arg = boundary_join_compare_arg(args.base_compare_arg, threshold)
    compare_variant = boundary_join_variant_label(
        args.compare_variant_prefix,
        row.get("group", ""),
        threshold,
    )
    row["compare_variant"] = compare_variant
    row["compare_variant_arg"] = compare_variant_arg(compare_variant, compare_arg)
    row["summary_filter_args"] = summary_filter_args(row.get("group", ""))
    row["required_report_sum"] = (
        row.get("required_report_sum", "")
        or default_required_report_sum(row, args)
    )
    row["required_eval_sum_delta"] = (
        row.get("required_eval_sum_delta", "")
        or BOUNDARY_JOIN_REQUIRED_EVAL_SUM_DELTA
    )
    row["candidate_delta_gate"] = (
        row.get("candidate_delta_gate", "")
        or BOUNDARY_JOIN_CANDIDATE_DELTA_GATE
    )
    row["required_summary_sum_delta"] = (
        row.get("required_summary_sum_delta", "")
        or row.get("candidate_delta_gate", "")
    )
    row["compare_arg"] = compare_arg
    row["panel_arg"] = compare_arg


def recommendation_status(row: dict[str, str], args: argparse.Namespace) -> tuple[str, list[str]]:
    reasons: list[str] = []
    if (parse_float(row.get("runs")) or 0.0) < args.min_runs:
        reasons.append("runs_below_min")
    if (parse_float(row.get("input_rows")) or 0.0) < args.min_input_rows:
        reasons.append("input_rows_below_min")
    if (parse_float(row.get("records")) or 0.0) < args.min_records:
        reasons.append("records_below_min")
    if (parse_float(row.get("truth_supported_records")) or 0.0) < args.min_truth_supported_records:
        reasons.append("truth_supported_below_min")
    if (parse_float(row.get("truth_uncontained_records")) or 0.0) < args.min_truth_uncontained_records:
        reasons.append("truth_uncontained_below_min")
    if (parse_float(row.get("consolidating_records")) or 0.0) < args.min_consolidating_records:
        reasons.append("consolidating_records_below_min")
    if (parse_float(row.get("kept_consolidating_records")) or 0.0) < args.min_kept_consolidating_records:
        reasons.append("kept_consolidating_records_below_min")
    if (
        (parse_float(row.get("truth_supported_consolidating_records")) or 0.0)
        < args.min_truth_supported_consolidating_records
    ):
        reasons.append("truth_supported_consolidating_records_below_min")
    if (
        (parse_float(row.get("existing_container_records")) or 0.0)
        < args.min_existing_container_records
    ):
        reasons.append("existing_container_records_below_min")
    if (
        (parse_float(row.get("existing_container_same_component_records")) or 0.0)
        < args.min_existing_container_same_component_records
    ):
        reasons.append("existing_container_same_component_records_below_min")
    if (
        (parse_float(row.get("existing_container_exact_records")) or 0.0)
        < args.min_existing_container_exact_records
    ):
        reasons.append("existing_container_exact_records_below_min")
    if (
        (parse_float(row.get("kept_truth_supported_non_existing_container_records")) or 0.0)
        < args.min_kept_truth_supported_non_existing_container_records
    ):
        reasons.append("kept_truth_supported_non_existing_container_records_below_min")
    if not rate_at_least(row, "kept_positive_records", "positive_records", args.min_positive_recall):
        reasons.append("positive_recall_below_min")
    if not rate_at_least(
        row,
        "kept_truth_supported_records",
        "truth_supported_records",
        args.min_truth_supported_recall,
    ):
        reasons.append("truth_supported_recall_below_min")
    if not rate_at_least(
        row,
        "kept_truth_contained_records",
        "truth_contained_records",
        args.min_truth_contained_recall,
    ):
        reasons.append("truth_contained_recall_below_min")
    if reasons:
        return "rejected", reasons
    return "candidate", ["passes_constraints"]


def default_required_report_sum(row: dict[str, str], args: argparse.Namespace) -> str:
    if args.min_existing_container_exact_records > 0:
        if math.isclose(
            args.min_existing_container_exact_records,
            1.0,
            rel_tol=0.0,
            abs_tol=1e-12,
        ):
            return BOUNDARY_JOIN_EXISTING_CONTAINER_EXACT_REQUIRED_REPORT_SUM
        return required_report_sum_min(
            "boundary_join_candidate_sweep_gate_existing_container_exact_records",
            args.min_existing_container_exact_records,
        )
    if args.min_existing_container_same_component_records > 0:
        return required_report_sum_min(
            "boundary_join_candidate_sweep_gate_existing_container_same_component_records",
            args.min_existing_container_same_component_records,
        )
    if args.min_existing_container_records > 0:
        return required_report_sum_min(
            "boundary_join_candidate_sweep_gate_existing_container_records",
            args.min_existing_container_records,
        )
    if args.min_kept_truth_supported_non_existing_container_records > 0:
        return required_report_sum_min(
            "boundary_join_candidate_sweep_gate_kept_truth_supported_non_existing_container_records",
            args.min_kept_truth_supported_non_existing_container_records,
        )
    return BOUNDARY_JOIN_PATCH_REQUIRED_REPORT_SUM


def required_report_sum_min(field: str, minimum: float) -> str:
    return f"{field}>={format_number(minimum)}"


def recommendation_score(
    row: dict[str, str],
) -> tuple[float, float, float, float, float, float, float]:
    truth_uncontained_drop = parse_float(row.get("truth_uncontained_drop_rate")) or 0.0
    truth_uncontained_consolidating_drop = (
        parse_float(row.get("truth_uncontained_consolidating_drop_rate")) or 0.0
    )
    rejected_drop = parse_float(row.get("rejected_drop_rate")) or 0.0
    rejected_consolidating_drop = (
        parse_float(row.get("rejected_consolidating_drop_rate")) or 0.0
    )
    dropped_records = parse_float(row.get("dropped_records")) or 0.0
    kept_consolidating = parse_float(row.get("kept_consolidating_records")) or 0.0
    threshold = parse_float(row.get("threshold")) or 0.0
    return (
        truth_uncontained_consolidating_drop,
        truth_uncontained_drop,
        rejected_consolidating_drop,
        rejected_drop,
        kept_consolidating,
        dropped_records,
        -threshold,
    )


def rate_at_least(row: dict[str, str], numerator_key: str, denominator_key: str, minimum: float) -> bool:
    denominator = parse_float(row.get(denominator_key))
    if denominator is None or denominator == 0:
        return True
    numerator = parse_float(row.get(numerator_key)) or 0.0
    return numerator / denominator >= minimum


def group_value(row: dict[str, str], group_by: str, group_columns: list[str]) -> str:
    if group_by == "all":
        return "all"
    if group_by == "variant":
        return row.get("_variant") or "direct"
    if group_by == "matrix_label":
        return row.get("_matrix_label") or "direct"
    if group_by == "sweep_label":
        return row.get("label") or "unknown"
    if group_by == "columns":
        columns = group_columns or ["tool", "scenario", "species", "variant", "compare_variant"]
        parts = [f"{column}={row.get(f'_row_{column}', '')}" for column in columns]
        return "|".join(parts)
    raise ValueError(f"unknown group_by: {group_by}")


def boundary_join_compare_arg(base_arg: str, threshold: str) -> str:
    tokens = shlex.split(base_arg)
    tokens = without_valued_arg(tokens, REPLAY_THRESHOLD_ARG)
    tokens.extend([REPLAY_THRESHOLD_ARG, threshold])
    return shlex.join(tokens)


def without_valued_arg(tokens: list[str], flag: str) -> list[str]:
    out = []
    index = 0
    while index < len(tokens):
        token = tokens[index]
        if token == flag:
            index += 2
            continue
        if token.startswith(f"{flag}="):
            index += 1
            continue
        out.append(token)
        index += 1
    return out


def boundary_join_variant_label(prefix: str, group: str, threshold: str) -> str:
    parts = [safe_label(prefix or "bjfit")]
    if group and group != "all":
        parts.append(safe_label(group))
    parts.append(f"abund{safe_label(threshold)}")
    return "_".join(parts)


def compare_variant_arg(compare_variant: str, compare_arg: str) -> str:
    if not compare_variant or not compare_arg:
        return ""
    return (
        f"--compare-variant {shlex.quote(compare_variant)} "
        f"{shlex.quote(compare_arg)}"
    )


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


def safe_label(value: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_")
    return safe or "all"


def selected_thresholds(repeated: list[float], csv_value: str | None) -> list[float]:
    thresholds = list(repeated)
    if csv_value:
        for token in csv_value.split(","):
            stripped = token.strip()
            if stripped:
                thresholds.append(float(stripped))
    return thresholds


def threshold_is_selected(row: dict[str, str], thresholds: list[float]) -> bool:
    value = parse_float(row.get("threshold", ""))
    if value is None:
        return False
    return any(math.isclose(value, threshold, rel_tol=0.0, abs_tol=1e-12) for threshold in thresholds)


def sum_int_field(rows: list[dict[str, str]], field: str) -> float:
    total = 0.0
    for row in rows:
        value = parse_float(row.get(field, ""))
        if value is not None:
            total += value
    return total


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.parent.name or path.stem, path


def resolve_existing_path(value: str, relative_to: Path) -> Path:
    path = Path(value)
    if path.is_file():
        return path
    joined = relative_to / value
    if joined.is_file():
        return joined
    return path


def parse_float(value: object) -> float | None:
    if value in (None, ""):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(number):
        return None
    return number


def format_rate(numerator: float, denominator: float) -> str:
    if denominator == 0:
        return ""
    return format_number(numerator / denominator)


def format_number(value: float) -> str:
    return f"{value:.12g}"


def aggregate_fieldnames(rows: list[dict[str, str]]) -> list[str]:
    present = {key for row in rows for key in row}
    ordered = list(BASE_FIELDS)
    for field in COUNT_FIELDS:
        if field in present:
            ordered.append(field)
    for field, _, _ in RATE_FIELDS:
        if field in present:
            ordered.append(field)
    ordered.extend(sorted(present - set(ordered)))
    return ordered


def per_run_fieldnames(rows: list[dict[str, str]]) -> list[str]:
    preferred = [
        "_matrix_label",
        "_variant",
        "label",
        "threshold",
        "_matrix_path",
        "_sweep_path",
    ] + COUNT_FIELDS
    present = {key for row in rows for key in row}
    ordered = [field for field in preferred if field in present]
    ordered.extend(sorted(present - set(ordered)))
    return ordered


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=fieldnames,
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
