#!/usr/bin/env python3
"""Aggregate read-terminal mate-union recommendations across compare runs."""

from __future__ import annotations

import argparse
import csv
import re
import shlex
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


SUM_FIELDS = [
    "rows",
    "unique_candidate_sequences",
    "source_truth_evaluated",
    "candidate_truth_evaluated",
    "source_truth_supported",
    "candidate_truth_supported",
    "source_truth_contained",
    "candidate_truth_contained",
    "source_contains_truth",
    "candidate_contains_truth",
    "source_truth_uncontained",
    "candidate_truth_uncontained",
    "candidate_uncontained_truth_kmer_supported",
    "candidate_uncontained_novel",
    "extra_candidate_rows",
    "extra_candidate_truth_evaluated",
    "extra_candidate_truth_supported",
    "extra_candidate_contains_truth",
    "extra_candidate_truth_uncontained",
    "extra_candidate_uncontained_novel",
    "extra_truth_class_improved",
    "extra_truth_class_worsened",
    "extra_truth_class_unchanged",
    "extra_terminal_gap_improved",
    "extra_terminal_gap_worsened",
    "extra_terminal_gap_unchanged",
    "extra_terminal_gap_delta_evaluated",
    "extra_terminal_path_candidate_rows",
    "extra_terminal_path_candidate_truth_evaluated",
    "extra_terminal_path_candidate_truth_supported",
    "extra_terminal_path_candidate_contains_truth",
    "extra_terminal_path_candidate_truth_uncontained",
    "extra_terminal_path_candidate_uncontained_novel",
    "extra_terminal_path_truth_class_improved",
    "extra_terminal_path_truth_class_worsened",
    "extra_terminal_path_truth_class_unchanged",
    "extra_terminal_path_terminal_gap_improved",
    "extra_terminal_path_terminal_gap_worsened",
    "extra_terminal_path_terminal_gap_unchanged",
    "extra_terminal_path_terminal_gap_delta_evaluated",
    "extra_one_ended_path_candidate_rows",
    "extra_one_ended_path_candidate_truth_evaluated",
    "extra_one_ended_path_candidate_truth_supported",
    "extra_one_ended_path_candidate_contains_truth",
    "extra_one_ended_path_candidate_truth_uncontained",
    "extra_one_ended_path_candidate_uncontained_novel",
    "extra_one_ended_path_truth_class_improved",
    "extra_one_ended_path_truth_class_worsened",
    "extra_one_ended_path_truth_class_unchanged",
    "extra_one_ended_path_terminal_gap_improved",
    "extra_one_ended_path_terminal_gap_worsened",
    "extra_one_ended_path_terminal_gap_unchanged",
    "extra_one_ended_path_terminal_gap_delta_evaluated",
    "extra_one_ended_path_coverage_improved",
    "extra_one_ended_path_coverage_worsened",
    "extra_one_ended_path_coverage_unchanged",
    "extra_one_ended_path_coverage_delta_evaluated",
    "extra_one_ended_path_same_truth_hit",
    "extra_one_ended_path_changed_truth_hit",
    "extra_one_ended_path_truth_hit_evaluated",
    "extra_one_ended_path_branch_risk_rows",
    "extra_one_ended_path_branch_risk_candidate_truth_uncontained",
    "extra_one_ended_path_branch_risk_truth_class_worsened",
    "extra_one_ended_path_branch_risk_coverage_worsened",
    "one_ended_branch_risk_rescue_rows",
    "one_ended_branch_risk_rescue_candidate_truth_supported",
    "one_ended_branch_risk_rescue_truth_class_improved",
    "one_ended_branch_risk_rescue_truth_class_worsened",
    "one_ended_branch_risk_rescue_coverage_improved",
    "one_ended_branch_risk_rescue_coverage_worsened",
    "truth_class_improved",
    "truth_class_worsened",
    "truth_class_unchanged",
    "terminal_gap_improved",
    "terminal_gap_worsened",
    "terminal_gap_unchanged",
    "source_terminal_gap_evaluated",
    "candidate_terminal_gap_evaluated",
    "terminal_gap_delta_evaluated",
]

MIN_AGG_FIELDS = [
    ("coverage_delta_min", "coverage_delta_min"),
    ("terminal_gap_delta_min", "terminal_gap_delta_min"),
    ("candidate_precision_median", "candidate_precision_median_min"),
]

MAX_AGG_FIELDS = [
    ("coverage_delta_max", "coverage_delta_max"),
    ("terminal_gap_delta_max", "terminal_gap_delta_max"),
    ("candidate_precision_median", "candidate_precision_median_max"),
    ("candidate_contains_component_records_max", "candidate_contains_component_records_max"),
    ("candidate_contains_extra_component_records_max", "candidate_contains_extra_component_records_max"),
    ("candidate_bridge_evidence_bases_max", "candidate_bridge_evidence_bases_max"),
    ("candidate_contains_component_anchor_score_max", "candidate_contains_component_anchor_score_max"),
    ("candidate_contains_extra_anchor_score_max", "candidate_contains_extra_anchor_score_max"),
    (
        "extra_one_ended_path_branch_risk_divergence_units_max",
        "extra_one_ended_path_branch_risk_divergence_units_max",
    ),
    (
        "extra_one_ended_path_branch_risk_source_unique_units_max",
        "extra_one_ended_path_branch_risk_source_unique_units_max",
    ),
    (
        "extra_one_ended_path_branch_risk_mate_unique_units_max",
        "extra_one_ended_path_branch_risk_mate_unique_units_max",
    ),
    (
        "extra_one_ended_path_branch_risk_extra_anchor_score_max",
        "extra_one_ended_path_branch_risk_extra_anchor_score_max",
    ),
    (
        "one_ended_branch_risk_rescue_divergence_units_max",
        "one_ended_branch_risk_rescue_divergence_units_max",
    ),
]

MEAN_AGG_FIELDS = [
    ("coverage_delta_median", "coverage_delta_median_mean"),
    ("record_fraction_delta_median", "record_fraction_delta_median_mean"),
    ("left_gap_delta_median", "left_gap_delta_median_mean"),
    ("right_gap_delta_median", "right_gap_delta_median_mean"),
    ("terminal_gap_delta_median", "terminal_gap_delta_median_mean"),
    ("source_terminal_gap_median", "source_terminal_gap_median_mean"),
    ("candidate_terminal_gap_median", "candidate_terminal_gap_median_mean"),
    ("candidate_precision_median", "candidate_precision_median_mean"),
    ("candidate_coverage_median", "candidate_coverage_median_mean"),
    ("source_coverage_median", "source_coverage_median_mean"),
    ("added_bases_median", "added_bases_median_mean"),
    ("anchor_bases_median", "anchor_bases_median_mean"),
    ("candidate_bridge_evidence_bases_median", "candidate_bridge_evidence_bases_median_mean"),
    ("candidate_contains_component_records_median", "candidate_contains_component_records_median_mean"),
    ("candidate_contains_extra_component_records_median", "candidate_contains_extra_component_records_median_mean"),
    ("candidate_contains_component_anchor_score_median", "candidate_contains_component_anchor_score_median_mean"),
    ("candidate_contains_extra_anchor_score_median", "candidate_contains_extra_anchor_score_median_mean"),
    (
        "extra_one_ended_path_branch_risk_divergence_units_median",
        "extra_one_ended_path_branch_risk_divergence_units_median_mean",
    ),
    (
        "one_ended_branch_risk_rescue_divergence_units_median",
        "one_ended_branch_risk_rescue_divergence_units_median_mean",
    ),
]

DERIVED_FIELDS = [
    "candidate_truth_support_rate",
    "candidate_contains_truth_rate",
    "candidate_uncontained_novel_rate",
    "extra_candidate_truth_support_rate",
    "extra_candidate_uncontained_novel_rate",
    "extra_truth_class_improvement_rate",
    "extra_terminal_gap_improvement_rate",
    "extra_terminal_path_candidate_truth_support_rate",
    "extra_terminal_path_candidate_uncontained_novel_rate",
    "extra_terminal_path_truth_class_improvement_rate",
    "extra_terminal_path_terminal_gap_improvement_rate",
    "extra_one_ended_path_candidate_truth_support_rate",
    "extra_one_ended_path_candidate_uncontained_novel_rate",
    "extra_one_ended_path_truth_class_improvement_rate",
    "extra_one_ended_path_terminal_gap_improvement_rate",
    "extra_one_ended_path_coverage_improvement_rate",
    "extra_one_ended_path_same_truth_hit_rate",
    "truth_class_improvement_rate",
    "terminal_gap_improvement_rate",
]

PLAN_GATE_FIELDS = [
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
]

DEFAULT_MATE_UNION_EVAL_SUM_DELTA = "interval_covered_75_recall>=0"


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
    "mate_kind",
    "alignment_mode",
    "candidate_status",
    "compare_variant",
    "compare_variant_arg",
    "summary_filter_args",
    "summary_filter_group_paths",
    "summary_filter_group_next_stage",
    "summary_filter_group_replay_phase",
    "summary_filter_group_replay_order",
    "compare_arg",
    "panel_arg",
    "required_report_sum",
    *PLAN_GATE_FIELDS,
    "runs",
    "recommended_runs",
    "rejected_runs",
    "input_rows",
    "labels",
    "source_paths",
]

OUTPUT_FIELDS = (
    BASE_FIELDS
    + SUM_FIELDS
    + DERIVED_FIELDS
    + [target for _source, target in MIN_AGG_FIELDS]
    + [target for _source, target in MAX_AGG_FIELDS]
    + [target for _source, target in MEAN_AGG_FIELDS]
)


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
        help="direct read-terminal mate-union recommendations TSV, or LABEL=PATH; may be repeated",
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
        help="optional one-row-per-group rank-1 aggregate mate-union recommendation TSV",
    )
    parser.add_argument(
        "--variant-plan-out",
        type=Path,
        help="optional runner-ready compare-variant plan from rank-1 mate-union recommendations",
    )
    parser.add_argument(
        "--variant-plan-rescue-replay",
        action="store_true",
        help="include guarded mate-union rescue replay flags in emitted compare_arg values",
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-select",
        choices=["one-ended-branch-risk-rescue", "all-union-candidates"],
        default="one-ended-branch-risk-rescue",
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-base-assembly",
        choices=["final", "primary-output", "component-paths"],
        default="final",
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-as-assembly",
        action="store_true",
        help="include --mintx-component-read-terminal-mate-union-rescue-replay-as-assembly",
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-as-assembly-gate",
        choices=["materialized", "eval-safe"],
        default="materialized",
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-stitch-appended-candidates",
        action="store_true",
        help="include mate-union replay appended-candidate exact-stitch flags",
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-stitch-input-assembly-records",
        action="store_true",
        help="include mate-union replay input-assembly exact-stitch flags",
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-stitch-input-assembly-records-min-overlap",
        type=int,
        default=100,
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates",
        action="store_true",
        help=(
            "include guarded read-terminal-candidate input-assembly stitch flags"
        ),
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates-status",
        action="append",
        default=[],
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-overlap",
        type=int,
        default=100,
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-source-mean-cov",
        type=float,
        default=9.0,
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-source-bridge-support-sum",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-stitch-appended-candidates-min-overlap",
        type=int,
        default=25,
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records",
        action="store_true",
        help=(
            "include mate-union replay candidate-to-assembly exact-stitch flags"
        ),
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records-min-overlap",
        type=int,
        default=25,
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-stitch-appended-candidates-with-component-path-records",
        action="store_true",
        help=(
            "include compare flags that use component-path records as additional "
            "candidate-to-assembly stitch targets"
        ),
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-drop-contained-output-records",
        action="store_true",
        help=(
            "include the mate-union replay output-prune flag that drops records "
            "exact-contained in another replay output record"
        ),
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-min-candidate-contains-component-records",
        type=float,
    )
    parser.add_argument(
        "--variant-plan-rescue-replay-min-candidate-contains-extra-component-records",
        type=float,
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
        help="required read_terminal_mate_union_summary_status; empty disables the filter",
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
        help="return non-zero if any aggregate group lacks a passing mate-union recommendation",
    )
    parser.add_argument("--min-runs", type=float, default=1.0)
    parser.add_argument("--min-input-rows", type=float, default=0.0)
    parser.add_argument("--min-recommended-runs", type=float, default=1.0)
    parser.add_argument("--max-rejected-runs", type=float, default=0.0)
    parser.add_argument("--min-rows", type=float, default=0.0)
    parser.add_argument("--min-candidate-truth-evaluated", type=float, default=1.0)
    parser.add_argument("--min-candidate-truth-supported", type=float, default=0.0)
    parser.add_argument("--min-candidate-contains-truth", type=float, default=0.0)
    parser.add_argument("--min-candidate-contains-component-records", type=float, default=0.0)
    parser.add_argument("--min-candidate-contains-extra-component-records", type=float, default=0.0)
    parser.add_argument("--min-candidate-contains-extra-anchor-score", type=float, default=0.0)
    parser.add_argument("--min-extra-terminal-path-candidate-truth-supported", type=float, default=0.0)
    parser.add_argument("--min-extra-terminal-path-truth-class-improved", type=float, default=0.0)
    parser.add_argument("--min-extra-terminal-path-terminal-gap-improved", type=float, default=0.0)
    parser.add_argument("--min-extra-one-ended-path-candidate-truth-supported", type=float, default=0.0)
    parser.add_argument("--min-extra-one-ended-path-truth-class-improved", type=float, default=0.0)
    parser.add_argument("--min-extra-one-ended-path-terminal-gap-improved", type=float, default=0.0)
    parser.add_argument("--min-extra-one-ended-path-coverage-improved", type=float, default=0.0)
    parser.add_argument("--min-extra-one-ended-path-same-truth-hit", type=float, default=0.0)
    parser.add_argument("--min-one-ended-branch-risk-rescue-rows", type=float, default=0.0)
    parser.add_argument("--min-one-ended-branch-risk-rescue-truth-class-improved", type=float, default=0.0)
    parser.add_argument("--min-truth-class-improved", type=float, default=0.0)
    parser.add_argument("--min-terminal-gap-improved", type=float, default=1.0)
    parser.add_argument("--min-coverage-delta-median", type=float)
    parser.add_argument("--max-extra-terminal-path-candidate-truth-uncontained", type=float, default=0.0)
    parser.add_argument("--max-extra-terminal-path-truth-class-worsened", type=float, default=0.0)
    parser.add_argument("--max-extra-terminal-path-terminal-gap-worsened", type=float, default=0.0)
    parser.add_argument("--max-extra-one-ended-path-candidate-truth-uncontained", type=float, default=0.0)
    parser.add_argument("--max-extra-one-ended-path-truth-class-worsened", type=float, default=0.0)
    parser.add_argument("--max-extra-one-ended-path-terminal-gap-worsened", type=float, default=0.0)
    parser.add_argument("--max-extra-one-ended-path-coverage-worsened", type=float, default=0.0)
    parser.add_argument("--max-extra-one-ended-path-changed-truth-hit", type=float, default=0.0)
    parser.add_argument("--max-extra-one-ended-path-branch-risk-rows", type=float, default=0.0)
    parser.add_argument("--max-extra-one-ended-path-branch-risk-divergence-units", type=float)
    parser.add_argument("--max-one-ended-branch-risk-rescue-truth-class-worsened", type=float)
    parser.add_argument("--max-one-ended-branch-risk-rescue-coverage-worsened", type=float)
    parser.add_argument("--max-one-ended-branch-risk-rescue-divergence-units", type=float)
    parser.add_argument("--max-truth-class-worsened", type=float, default=0.0)
    parser.add_argument("--max-terminal-gap-worsened", type=float, default=0.0)
    parser.add_argument("--max-candidate-truth-uncontained", type=float)
    parser.add_argument("--max-candidate-uncontained-novel", type=float, default=0.0)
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
        status = summary_row.get("read_terminal_mate_union_summary_status", "")
        if args.require_summary_status and status != args.require_summary_status:
            skipped.append(
                f"{summary_path}:{idx}: skipped summary status {status or '<empty>'}"
            )
            continue
        recommendation_raw = summary_row.get("read_terminal_mate_union_recommendations", "")
        if not recommendation_raw:
            skipped.append(f"{summary_path}:{idx}: missing mate-union recommendation path")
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
        return [], [f"missing read-terminal mate-union recommendation: {recommendation_path}"]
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
    groups: dict[tuple[str, str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        mate_kind = row.get("mate_kind", "")
        alignment_mode = row.get("alignment_mode", "")
        candidate_status = row.get("candidate_status", "")
        if not (mate_kind or alignment_mode or candidate_status):
            continue
        groups[
            (
                group_key(row, args.group_by, args.group_column),
                mate_kind,
                alignment_mode,
                candidate_status,
            )
        ].append(row)

    out = [
        summarize_group(group, mate_kind, alignment_mode, candidate_status, group_rows, args)
        for (group, mate_kind, alignment_mode, candidate_status), group_rows in groups.items()
    ]
    out.sort(key=aggregate_sort_key)
    annotate_ranks(out)
    out.sort(key=aggregate_sort_key)
    return out


def summarize_group(
    group: str,
    mate_kind: str,
    alignment_mode: str,
    candidate_status: str,
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    totals = {field: sum_float(rows, field) for field in SUM_FIELDS}
    run_keys = {row.get("_run_key", "") for row in rows}
    run_keys.discard("")
    recommended_run_keys = {
        row.get("_run_key", "") for row in rows if row.get("recommended", "") == "true"
    }
    recommended_run_keys.discard("")
    rejected_run_keys = run_keys - recommended_run_keys
    compare_arg = mate_union_compare_arg(args, mate_kind, alignment_mode)
    compare_variant = mate_union_variant_label(
        group,
        mate_kind,
        alignment_mode,
        candidate_status,
    )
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
        or mate_union_candidate_delta_gate(compare_arg)
    )
    result = {
        "group": group,
        "recommended": "false",
        "recommendation_rank": "",
        "recommendation_status": "rejected",
        "recommendation_reason": "",
        "recommendation_score": "",
        "mate_kind": mate_kind,
        "alignment_mode": alignment_mode,
        "candidate_status": candidate_status,
        "compare_variant": compare_variant,
        "compare_variant_arg": compare_variant_arg(compare_variant, compare_arg),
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
        "compare_arg": compare_arg,
        "panel_arg": compare_arg,
        "required_report_sum": (
            combine_required_values(
                joined_required_values(rows, "required_report_sum"),
                filter_required_report_sum,
            )
            or mate_union_required_report_sum(compare_arg)
        ),
        "required_eval_sum_delta": (
            combine_required_values(
                joined_required_values(rows, "required_eval_sum_delta"),
                filter_required_eval_sum_delta,
            )
            or mate_union_required_eval_sum_delta(compare_arg)
        ),
        "candidate_delta_gate": candidate_delta_gate,
        "required_summary_sum_delta": (
            combine_required_values(
                joined_required_values(rows, "required_summary_sum_delta"),
                filter_required_summary_sum_delta,
            )
            or candidate_delta_gate
        ),
        "runs": str(len(run_keys)),
        "recommended_runs": str(len(recommended_run_keys)),
        "rejected_runs": str(len(rejected_run_keys)),
        "input_rows": str(len(rows)),
        "labels": ";".join(
            sorted({row.get("label", "") for row in rows if row.get("label", "")})
        ),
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
    for field in SUM_FIELDS:
        result[field] = format_number(totals[field])
    add_derived_fields(result, totals)
    add_numeric_aggregate_fields(result, rows)
    status, reasons = recommendation_status(result, args)
    result["recommendation_score"] = format_number(recommendation_score(result))
    if status == "candidate":
        result["recommendation_status"] = "passing_candidate"
        result["recommendation_reason"] = "aggregate_passes_mate_union_constraints"
    else:
        result["recommendation_status"] = "rejected"
        result["recommendation_reason"] = ";".join(reasons) or "no_passing_mate_union"
    return result


def add_derived_fields(result: dict[str, str], totals: dict[str, float]) -> None:
    result["candidate_truth_support_rate"] = format_optional_ratio(
        totals["candidate_truth_supported"],
        totals["candidate_truth_evaluated"],
    )
    result["candidate_contains_truth_rate"] = format_optional_ratio(
        totals["candidate_contains_truth"],
        totals["candidate_truth_evaluated"],
    )
    result["candidate_uncontained_novel_rate"] = format_optional_ratio(
        totals["candidate_uncontained_novel"],
        totals["candidate_truth_uncontained"],
    )
    result["extra_candidate_truth_support_rate"] = format_optional_ratio(
        totals["extra_candidate_truth_supported"],
        totals["extra_candidate_truth_evaluated"],
    )
    result["extra_candidate_uncontained_novel_rate"] = format_optional_ratio(
        totals["extra_candidate_uncontained_novel"],
        totals["extra_candidate_truth_uncontained"],
    )
    extra_truth_class_delta = (
        totals["extra_truth_class_improved"]
        + totals["extra_truth_class_worsened"]
        + totals["extra_truth_class_unchanged"]
    )
    result["extra_truth_class_improvement_rate"] = format_optional_ratio(
        totals["extra_truth_class_improved"],
        extra_truth_class_delta,
    )
    result["extra_terminal_gap_improvement_rate"] = format_optional_ratio(
        totals["extra_terminal_gap_improved"],
        totals["extra_terminal_gap_delta_evaluated"],
    )
    result["extra_terminal_path_candidate_truth_support_rate"] = format_optional_ratio(
        totals["extra_terminal_path_candidate_truth_supported"],
        totals["extra_terminal_path_candidate_truth_evaluated"],
    )
    result["extra_terminal_path_candidate_uncontained_novel_rate"] = (
        format_optional_ratio(
            totals["extra_terminal_path_candidate_uncontained_novel"],
            totals["extra_terminal_path_candidate_truth_uncontained"],
        )
    )
    extra_terminal_path_truth_class_delta = (
        totals["extra_terminal_path_truth_class_improved"]
        + totals["extra_terminal_path_truth_class_worsened"]
        + totals["extra_terminal_path_truth_class_unchanged"]
    )
    result["extra_terminal_path_truth_class_improvement_rate"] = format_optional_ratio(
        totals["extra_terminal_path_truth_class_improved"],
        extra_terminal_path_truth_class_delta,
    )
    result["extra_terminal_path_terminal_gap_improvement_rate"] = (
        format_optional_ratio(
            totals["extra_terminal_path_terminal_gap_improved"],
            totals["extra_terminal_path_terminal_gap_delta_evaluated"],
        )
    )
    result["extra_one_ended_path_candidate_truth_support_rate"] = (
        format_optional_ratio(
            totals["extra_one_ended_path_candidate_truth_supported"],
            totals["extra_one_ended_path_candidate_truth_evaluated"],
        )
    )
    result["extra_one_ended_path_candidate_uncontained_novel_rate"] = (
        format_optional_ratio(
            totals["extra_one_ended_path_candidate_uncontained_novel"],
            totals["extra_one_ended_path_candidate_truth_uncontained"],
        )
    )
    extra_one_ended_path_truth_class_delta = (
        totals["extra_one_ended_path_truth_class_improved"]
        + totals["extra_one_ended_path_truth_class_worsened"]
        + totals["extra_one_ended_path_truth_class_unchanged"]
    )
    result["extra_one_ended_path_truth_class_improvement_rate"] = (
        format_optional_ratio(
            totals["extra_one_ended_path_truth_class_improved"],
            extra_one_ended_path_truth_class_delta,
        )
    )
    result["extra_one_ended_path_terminal_gap_improvement_rate"] = (
        format_optional_ratio(
            totals["extra_one_ended_path_terminal_gap_improved"],
            totals["extra_one_ended_path_terminal_gap_delta_evaluated"],
        )
    )
    result["extra_one_ended_path_coverage_improvement_rate"] = (
        format_optional_ratio(
            totals["extra_one_ended_path_coverage_improved"],
            totals["extra_one_ended_path_coverage_delta_evaluated"],
        )
    )
    result["extra_one_ended_path_same_truth_hit_rate"] = format_optional_ratio(
        totals["extra_one_ended_path_same_truth_hit"],
        totals["extra_one_ended_path_truth_hit_evaluated"],
    )
    truth_class_delta = (
        totals["truth_class_improved"]
        + totals["truth_class_worsened"]
        + totals["truth_class_unchanged"]
    )
    result["truth_class_improvement_rate"] = format_optional_ratio(
        totals["truth_class_improved"],
        truth_class_delta,
    )
    result["terminal_gap_improvement_rate"] = format_optional_ratio(
        totals["terminal_gap_improved"],
        totals["terminal_gap_delta_evaluated"],
    )


def add_numeric_aggregate_fields(result: dict[str, str], rows: list[dict[str, str]]) -> None:
    for source, target in MIN_AGG_FIELDS:
        result[target] = format_optional_float(min_float(rows, source))
    for source, target in MAX_AGG_FIELDS:
        result[target] = format_optional_float(max_float(rows, source))
    for source, target in MEAN_AGG_FIELDS:
        result[target] = format_optional_float(mean_float(rows, source))


def recommendation_status(
    row: dict[str, str],
    args: argparse.Namespace,
) -> tuple[str, list[str]]:
    reasons = []
    minimums = [
        ("runs", args.min_runs, "runs_below_min"),
        ("input_rows", args.min_input_rows, "input_rows_below_min"),
        ("recommended_runs", args.min_recommended_runs, "recommended_runs_below_min"),
        ("rows", args.min_rows, "rows_below_min"),
        (
            "candidate_truth_evaluated",
            args.min_candidate_truth_evaluated,
            "candidate_truth_evaluated_below_min",
        ),
        (
            "candidate_truth_supported",
            args.min_candidate_truth_supported,
            "candidate_truth_supported_below_min",
        ),
        (
            "candidate_contains_truth",
            args.min_candidate_contains_truth,
            "candidate_contains_truth_below_min",
        ),
        (
            "candidate_contains_component_records_max",
            args.min_candidate_contains_component_records,
            "candidate_contains_component_records_below_min",
        ),
        (
            "candidate_contains_extra_component_records_max",
            args.min_candidate_contains_extra_component_records,
            "candidate_contains_extra_component_records_below_min",
        ),
        (
            "candidate_contains_extra_anchor_score_max",
            args.min_candidate_contains_extra_anchor_score,
            "candidate_contains_extra_anchor_score_below_min",
        ),
        (
            "extra_terminal_path_candidate_truth_supported",
            args.min_extra_terminal_path_candidate_truth_supported,
            "extra_terminal_path_candidate_truth_supported_below_min",
        ),
        (
            "extra_terminal_path_truth_class_improved",
            args.min_extra_terminal_path_truth_class_improved,
            "extra_terminal_path_truth_class_improved_below_min",
        ),
        (
            "extra_terminal_path_terminal_gap_improved",
            args.min_extra_terminal_path_terminal_gap_improved,
            "extra_terminal_path_terminal_gap_improved_below_min",
        ),
        (
            "extra_one_ended_path_candidate_truth_supported",
            args.min_extra_one_ended_path_candidate_truth_supported,
            "extra_one_ended_path_candidate_truth_supported_below_min",
        ),
        (
            "extra_one_ended_path_truth_class_improved",
            args.min_extra_one_ended_path_truth_class_improved,
            "extra_one_ended_path_truth_class_improved_below_min",
        ),
        (
            "extra_one_ended_path_terminal_gap_improved",
            args.min_extra_one_ended_path_terminal_gap_improved,
            "extra_one_ended_path_terminal_gap_improved_below_min",
        ),
        (
            "extra_one_ended_path_coverage_improved",
            args.min_extra_one_ended_path_coverage_improved,
            "extra_one_ended_path_coverage_improved_below_min",
        ),
        (
            "extra_one_ended_path_same_truth_hit",
            args.min_extra_one_ended_path_same_truth_hit,
            "extra_one_ended_path_same_truth_hit_below_min",
        ),
        (
            "one_ended_branch_risk_rescue_rows",
            args.min_one_ended_branch_risk_rescue_rows,
            "one_ended_branch_risk_rescue_rows_below_min",
        ),
        (
            "one_ended_branch_risk_rescue_truth_class_improved",
            args.min_one_ended_branch_risk_rescue_truth_class_improved,
            "one_ended_branch_risk_rescue_truth_class_improved_below_min",
        ),
        (
            "truth_class_improved",
            args.min_truth_class_improved,
            "truth_class_improved_below_min",
        ),
        (
            "terminal_gap_improved",
            args.min_terminal_gap_improved,
            "terminal_gap_improved_below_min",
        ),
    ]
    for field, minimum, reason in minimums:
        if parse_float(row.get(field, "")) < minimum:
            reasons.append(reason)
    if parse_float(row.get("rejected_runs", "")) > args.max_rejected_runs:
        reasons.append("rejected_runs_above_max")
    if (
        args.min_coverage_delta_median is not None
        and parse_float(row.get("coverage_delta_median_mean", ""))
        < args.min_coverage_delta_median
    ):
        reasons.append("coverage_delta_median_mean_below_min")
    maximums = [
        (
            "extra_terminal_path_candidate_truth_uncontained",
            args.max_extra_terminal_path_candidate_truth_uncontained,
            "extra_terminal_path_candidate_truth_uncontained_above_max",
        ),
        (
            "extra_terminal_path_truth_class_worsened",
            args.max_extra_terminal_path_truth_class_worsened,
            "extra_terminal_path_truth_class_worsened_above_max",
        ),
        (
            "extra_terminal_path_terminal_gap_worsened",
            args.max_extra_terminal_path_terminal_gap_worsened,
            "extra_terminal_path_terminal_gap_worsened_above_max",
        ),
        (
            "extra_one_ended_path_candidate_truth_uncontained",
            args.max_extra_one_ended_path_candidate_truth_uncontained,
            "extra_one_ended_path_candidate_truth_uncontained_above_max",
        ),
        (
            "extra_one_ended_path_truth_class_worsened",
            args.max_extra_one_ended_path_truth_class_worsened,
            "extra_one_ended_path_truth_class_worsened_above_max",
        ),
        (
            "extra_one_ended_path_terminal_gap_worsened",
            args.max_extra_one_ended_path_terminal_gap_worsened,
            "extra_one_ended_path_terminal_gap_worsened_above_max",
        ),
        (
            "extra_one_ended_path_coverage_worsened",
            args.max_extra_one_ended_path_coverage_worsened,
            "extra_one_ended_path_coverage_worsened_above_max",
        ),
        (
            "extra_one_ended_path_changed_truth_hit",
            args.max_extra_one_ended_path_changed_truth_hit,
            "extra_one_ended_path_changed_truth_hit_above_max",
        ),
        (
            "extra_one_ended_path_branch_risk_rows",
            args.max_extra_one_ended_path_branch_risk_rows,
            "extra_one_ended_path_branch_risk_rows_above_max",
        ),
        (
            "extra_one_ended_path_branch_risk_divergence_units_max",
            args.max_extra_one_ended_path_branch_risk_divergence_units,
            "extra_one_ended_path_branch_risk_divergence_units_above_max",
        ),
        (
            "one_ended_branch_risk_rescue_truth_class_worsened",
            args.max_one_ended_branch_risk_rescue_truth_class_worsened,
            "one_ended_branch_risk_rescue_truth_class_worsened_above_max",
        ),
        (
            "one_ended_branch_risk_rescue_coverage_worsened",
            args.max_one_ended_branch_risk_rescue_coverage_worsened,
            "one_ended_branch_risk_rescue_coverage_worsened_above_max",
        ),
        (
            "one_ended_branch_risk_rescue_divergence_units_max",
            args.max_one_ended_branch_risk_rescue_divergence_units,
            "one_ended_branch_risk_rescue_divergence_units_above_max",
        ),
        (
            "truth_class_worsened",
            args.max_truth_class_worsened,
            "truth_class_worsened_above_max",
        ),
        (
            "terminal_gap_worsened",
            args.max_terminal_gap_worsened,
            "terminal_gap_worsened_above_max",
        ),
        (
            "candidate_truth_uncontained",
            args.max_candidate_truth_uncontained,
            "candidate_truth_uncontained_above_max",
        ),
        (
            "candidate_uncontained_novel",
            args.max_candidate_uncontained_novel,
            "candidate_uncontained_novel_above_max",
        ),
    ]
    for field, maximum, reason in maximums:
        if maximum is not None and parse_float(row.get(field, "")) > maximum:
            reasons.append(reason)
    if reasons:
        return "rejected", reasons
    return "candidate", ["passes_constraints"]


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
                row["recommendation_reason"] = "rank_1_aggregate_mate_union"


def rank_one_recommendations(
    aggregate_rows: list[dict[str, str]],
    source_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    by_group = {
        row["group"]: row for row in aggregate_rows if row.get("recommended") == "true"
    }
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


def variant_plan_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    out = []
    for row in rows:
        copied = {field: row.get(field, "") for field in OUTPUT_FIELDS}
        if copied.get("recommended") != "true":
            copied["compare_variant"] = ""
            copied["compare_variant_arg"] = ""
            copied["compare_arg"] = ""
            copied["panel_arg"] = ""
            copied["required_report_sum"] = ""
            for field in PLAN_GATE_FIELDS:
                copied[field] = ""
        out.append(copied)
    return out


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
        "recommendation_reason": "no_passing_aggregate_mate_union",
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


def aggregate_sort_key(row: dict[str, str]) -> tuple[str, int, float, float, float, str, str, str]:
    return (
        row.get("group", ""),
        0 if row.get("recommended") == "true" else 1,
        -recommendation_score(row),
        -parse_float(row.get("recommended_runs", "")),
        -parse_float(row.get("runs", "")),
        row.get("mate_kind", ""),
        row.get("alignment_mode", ""),
        row.get("candidate_status", ""),
    )


def rank_sort_key(row: dict[str, str]) -> tuple[int, float, float, float, float, float, float, str, str, str]:
    return (
        0 if row.get("recommendation_status") == "passing_candidate" else 1,
        -recommendation_score(row),
        -parse_float(row.get("candidate_contains_truth", "")),
        -parse_float(row.get("candidate_contains_extra_anchor_score_max", "")),
        -parse_float(row.get("candidate_contains_extra_component_records_max", "")),
        -parse_float(row.get("candidate_contains_component_records_max", "")),
        -parse_float(row.get("extra_truth_class_improved", "")),
        -parse_float(row.get("extra_terminal_path_truth_class_improved", "")),
        -parse_float(row.get("extra_one_ended_path_truth_class_improved", "")),
        -parse_float(row.get("extra_one_ended_path_coverage_improved", "")),
        -parse_float(row.get("extra_one_ended_path_same_truth_hit", "")),
        -parse_float(row.get("one_ended_branch_risk_rescue_truth_class_improved", "")),
        -parse_float(row.get("one_ended_branch_risk_rescue_coverage_improved", "")),
        parse_float(row.get("extra_truth_class_worsened", "")),
        parse_float(row.get("extra_terminal_path_truth_class_worsened", "")),
        parse_float(row.get("extra_one_ended_path_truth_class_worsened", "")),
        parse_float(row.get("extra_one_ended_path_coverage_worsened", "")),
        parse_float(row.get("extra_one_ended_path_changed_truth_hit", "")),
        parse_float(row.get("extra_one_ended_path_branch_risk_rows", "")),
        parse_float(row.get("extra_one_ended_path_branch_risk_divergence_units_max", "")),
        parse_float(row.get("one_ended_branch_risk_rescue_truth_class_worsened", "")),
        parse_float(row.get("one_ended_branch_risk_rescue_coverage_worsened", "")),
        parse_float(row.get("one_ended_branch_risk_rescue_divergence_units_max", "")),
        -parse_float(row.get("terminal_gap_improved", "")),
        -parse_float(row.get("truth_class_improved", "")),
        parse_float(row.get("truth_class_worsened", "")),
        parse_float(row.get("terminal_gap_worsened", "")),
        row.get("mate_kind", ""),
        row.get("alignment_mode", ""),
        row.get("candidate_status", ""),
    )


def recommendation_score(row: dict[str, str]) -> float:
    return (
        parse_float(row.get("candidate_contains_truth", "")) * 10.0
        + parse_float(row.get("terminal_gap_improved", "")) * 5.0
        + parse_float(row.get("truth_class_improved", "")) * 4.0
        + parse_float(row.get("candidate_truth_supported", ""))
        + parse_float(row.get("extra_truth_class_improved", "")) * 2.0
        + parse_float(row.get("extra_terminal_path_truth_class_improved", "")) * 3.0
        + parse_float(row.get("extra_one_ended_path_truth_class_improved", "")) * 3.0
        + parse_float(row.get("extra_one_ended_path_coverage_improved", "")) * 2.0
        + parse_float(row.get("extra_one_ended_path_same_truth_hit", ""))
        + parse_float(row.get("one_ended_branch_risk_rescue_truth_class_improved", "")) * 4.0
        + parse_float(row.get("one_ended_branch_risk_rescue_coverage_improved", "")) * 2.0
        + parse_float(row.get("extra_candidate_truth_supported", "")) / 2.0
        + parse_float(
            row.get("extra_terminal_path_candidate_truth_supported", "")
        )
        + parse_float(row.get("extra_one_ended_path_candidate_truth_supported", ""))
        + parse_float(row.get("candidate_contains_extra_anchor_score_max", "")) / 100.0
        + parse_float(row.get("candidate_contains_extra_component_records_max", "")) / 2.0
        + parse_float(row.get("candidate_contains_component_records_max", "")) / 10.0
        + parse_float(row.get("recommended_runs", ""))
        + parse_float(row.get("candidate_truth_support_rate", "")) / 10.0
        + parse_float(row.get("extra_candidate_truth_support_rate", "")) / 10.0
        + parse_float(row.get("extra_terminal_path_candidate_truth_support_rate", "")) / 5.0
        + parse_float(row.get("extra_one_ended_path_candidate_truth_support_rate", "")) / 5.0
        - parse_float(row.get("extra_terminal_path_truth_class_worsened", "")) * 6.0
        - parse_float(row.get("extra_terminal_path_candidate_truth_uncontained", ""))
        - parse_float(row.get("extra_one_ended_path_truth_class_worsened", "")) * 6.0
        - parse_float(row.get("extra_one_ended_path_candidate_truth_uncontained", ""))
        - parse_float(row.get("extra_one_ended_path_coverage_worsened", "")) * 4.0
        - parse_float(row.get("extra_one_ended_path_changed_truth_hit", "")) * 4.0
        - parse_float(row.get("extra_one_ended_path_branch_risk_rows", "")) * 4.0
        - parse_float(
            row.get("extra_one_ended_path_branch_risk_divergence_units_max", "")
        )
        - parse_float(row.get("one_ended_branch_risk_rescue_truth_class_worsened", "")) * 6.0
        - parse_float(row.get("one_ended_branch_risk_rescue_coverage_worsened", "")) * 4.0
        - parse_float(row.get("one_ended_branch_risk_rescue_divergence_units_max", "")) / 2.0
        - parse_float(row.get("extra_truth_class_worsened", "")) * 4.0
        - parse_float(row.get("extra_candidate_truth_uncontained", "")) / 2.0
        - parse_float(row.get("truth_class_worsened", "")) * 8.0
        - parse_float(row.get("terminal_gap_worsened", "")) * 6.0
        - parse_float(row.get("candidate_truth_uncontained", "")) * 2.0
        - parse_float(row.get("candidate_uncontained_novel", "")) * 20.0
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


def mate_union_compare_arg(
    args: argparse.Namespace,
    mate_kind: str,
    alignment_mode: str,
) -> str:
    tokens = ["--mintx-component-read-terminal-mate-union-summary", "auto"]
    component_scan = component_scan_from_mate_kind(mate_kind)
    if component_scan:
        tokens.extend(
            [
                "--mintx-component-read-terminal-mate-union-component-mate-scan",
                component_scan,
            ]
        )
    elif mate_kind:
        tokens.extend(["--mintx-component-read-terminal-mate-union-mate-kind", mate_kind])
    if alignment_mode:
        tokens.extend(
            [
                "--mintx-component-read-terminal-mate-union-alignment-mode",
                alignment_mode,
            ]
        )
    if getattr(args, "variant_plan_rescue_replay", False):
        tokens.extend(
            [
                "--mintx-component-read-terminal-mate-union-rescue-replay",
                "auto",
                "--mintx-component-read-terminal-mate-union-rescue-replay-select",
                args.variant_plan_rescue_replay_select,
                "--mintx-component-read-terminal-mate-union-rescue-replay-base-assembly",
                args.variant_plan_rescue_replay_base_assembly,
            ]
        )
        if args.variant_plan_rescue_replay_as_assembly:
            tokens.extend(
                [
                    "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly",
                    "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-gate",
                    args.variant_plan_rescue_replay_as_assembly_gate,
                ]
            )
        if args.variant_plan_rescue_replay_stitch_input_assembly_records:
            tokens.extend(
                [
                    "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-records",
                    "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-records-min-overlap",
                    str(
                        args.variant_plan_rescue_replay_stitch_input_assembly_records_min_overlap
                    ),
                ]
            )
        if (
            args.variant_plan_rescue_replay_stitch_input_assembly_read_terminal_candidates
        ):
            tokens.extend(
                [
                    "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates",
                    "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-overlap",
                    str(
                        args.variant_plan_rescue_replay_stitch_input_assembly_read_terminal_candidates_min_overlap
                    ),
                    "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-source-mean-cov",
                    f"{args.variant_plan_rescue_replay_stitch_input_assembly_read_terminal_candidates_min_source_mean_cov:.12g}",
                    "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-source-bridge-support-sum",
                    f"{args.variant_plan_rescue_replay_stitch_input_assembly_read_terminal_candidates_min_source_bridge_support_sum:.12g}",
                ]
            )
            for status in (
                args.variant_plan_rescue_replay_stitch_input_assembly_read_terminal_candidates_status
            ):
                tokens.extend(
                    [
                        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates-status",
                        status,
                    ]
                )
        if args.variant_plan_rescue_replay_stitch_appended_candidates:
            tokens.extend(
                [
                    "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates",
                    "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-min-overlap",
                    str(
                        args.variant_plan_rescue_replay_stitch_appended_candidates_min_overlap
                    ),
                ]
            )
        if (
            args.variant_plan_rescue_replay_stitch_appended_candidates_with_assembly_records
        ):
            tokens.extend(
                [
                    "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-with-assembly-records",
                    "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-with-assembly-records-min-overlap",
                    str(
                        args.variant_plan_rescue_replay_stitch_appended_candidates_with_assembly_records_min_overlap
                    ),
                ]
            )
        if (
            args.variant_plan_rescue_replay_stitch_appended_candidates_with_component_path_records
        ):
            tokens.append(
                "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-with-component-path-records"
            )
        if args.variant_plan_rescue_replay_drop_contained_output_records:
            tokens.append(
                "--mintx-component-read-terminal-mate-union-rescue-replay-drop-contained-output-records"
            )
        if (
            args.variant_plan_rescue_replay_min_candidate_contains_component_records
            is not None
        ):
            tokens.extend(
                [
                    "--mintx-component-read-terminal-mate-union-rescue-replay-min-candidate-contains-component-records",
                    f"{args.variant_plan_rescue_replay_min_candidate_contains_component_records:.12g}",
                ]
            )
        if (
            args.variant_plan_rescue_replay_min_candidate_contains_extra_component_records
            is not None
        ):
            tokens.extend(
                [
                    "--mintx-component-read-terminal-mate-union-rescue-replay-min-candidate-contains-extra-component-records",
                    f"{args.variant_plan_rescue_replay_min_candidate_contains_extra_component_records:.12g}",
                ]
            )
    return shlex.join(tokens)


def component_scan_from_mate_kind(mate_kind: str) -> str:
    prefix = "component_"
    suffix = "_scan"
    if not (mate_kind.startswith(prefix) and mate_kind.endswith(suffix)):
        return ""
    scan_kind = mate_kind[len(prefix) : -len(suffix)]
    if scan_kind in {"terminal_path", "one_ended_terminal", "any_shared", "all"}:
        return scan_kind
    return ""


def mate_union_required_report_sum(compare_arg: str) -> str:
    if not compare_arg:
        return ""
    return "read_terminal_mate_union_summary_terminal_gap_improved>=1"


def mate_union_required_eval_sum_delta(compare_arg: str) -> str:
    if not compare_arg:
        return ""
    return DEFAULT_MATE_UNION_EVAL_SUM_DELTA


def mate_union_candidate_delta_gate(compare_arg: str) -> str:
    if not compare_arg:
        return ""
    return "recall_failure_completion_extend_then_stitch_transcripts<=-1"


def first_nonempty(rows: list[dict[str, str]], field: str) -> str:
    for row in rows:
        value = row.get(field, "")
        if value:
            return value
    return ""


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


def mate_union_variant_label(
    group: str,
    mate_kind: str,
    alignment_mode: str,
    candidate_status: str,
) -> str:
    parts = ["rtmate"]
    if group and group != "all":
        parts.append(safe_label(group))
    for value in (mate_kind, alignment_mode, candidate_status):
        if value:
            parts.append(safe_label(value))
    return "_".join(parts)


def compare_variant_arg(compare_variant: str, compare_arg: str) -> str:
    if not compare_variant or not compare_arg:
        return ""
    return (
        f"--compare-variant {shlex.quote(compare_variant)} "
        f"{shlex.quote(compare_arg)}"
    )


def safe_label(value: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_")
    return safe or "all"


def split_group_items(group: str) -> list[str]:
    if "," in group:
        return [item for item in group.split(",") if item]
    return [item for item in group.split("|") if item]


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
    if path.exists():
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


def sum_float(rows: list[dict[str, str]], field: str) -> float:
    return sum(parse_float(row.get(field, "")) for row in rows)


def float_values(rows: list[dict[str, str]], field: str) -> list[float]:
    values = []
    for row in rows:
        value = row.get(field, "")
        if value == "":
            continue
        values.append(parse_float(value))
    return values


def min_float(rows: list[dict[str, str]], field: str) -> float | None:
    values = float_values(rows, field)
    return min(values) if values else None


def max_float(rows: list[dict[str, str]], field: str) -> float | None:
    values = float_values(rows, field)
    return max(values) if values else None


def mean_float(rows: list[dict[str, str]], field: str) -> float | None:
    values = float_values(rows, field)
    if not values:
        return None
    return sum(values) / len(values)


def parse_float(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def format_optional_ratio(numerator: float, denominator: float) -> str:
    if denominator <= 0:
        return ""
    return format_number(numerator / denominator)


def format_optional_float(value: float | None) -> str:
    if value is None:
        return ""
    return format_number(value)


def format_number(value: float) -> str:
    if abs(value - round(value)) < 1e-9:
        return str(int(round(value)))
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
