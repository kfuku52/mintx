#!/usr/bin/env python3
"""Aggregate partial-completion plan sidecars across compare or panel summaries."""

from __future__ import annotations

import argparse
import csv
import math
import re
import shlex
import sys
from collections import defaultdict
from pathlib import Path


SUM_FIELDS = [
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
]

MEAN_FIELDS = [
    "mean_interval_coverage",
    "mean_kmer_coverage",
    "mean_uncovered_bases",
    "mean_terminal_gap_bases",
    "mean_internal_gap_bases",
]

BASE_FIELDS = [
    "group",
    "completion_family",
    "completion_bucket",
    "primary_completion_action",
    "missing_side",
    "priority_rank",
    "next_stage_priority_rank",
    "next_replay_phase",
    "next_replay_order",
    "runs",
    "input_rows",
    "source_paths",
] + SUM_FIELDS + MEAN_FIELDS + [
    "backlog_metric",
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
    "suggested_next_step",
    "next_recommendation_stage",
    "next_variant_plan_option",
    "next_partial_filter_option",
    "next_applied_replacement_filter_option",
    "next_guard_effect_filter_option",
    "next_required_report_sum",
]

RECOMMENDATION_FIELDS = [
    "group",
    "recommended",
    "recommendation_status",
    "recommendation_reason",
    "completion_family",
    "completion_bucket",
    "primary_completion_action",
    "missing_side",
    "priority_rank",
    "next_stage_priority_rank",
    "next_replay_phase",
    "next_replay_order",
    "summary_filter_group_paths",
    "summary_filter_args",
    "next_summary_filter_group_args",
    "next_panel_filter_args",
    "next_branch_aggregate_out",
    "next_branch_rank1_recommendation_out",
    "next_branch_variant_plan_out",
    "next_branch_strict_delta_out",
    "next_branch_recommendation_panel_args",
    "next_branch_variant_plan_panel_args",
    "next_branch_replay_panel_args",
    "next_branch_strict_delta_filter_args",
    "next_applied_replacement_panel_filter_args",
    "next_guard_effect_panel_filter_args",
    "next_terminal_extend_panel_filter_args",
    "next_terminal_extend_calibration_panel_args",
    "next_terminal_extend_calibration_out_prefix",
    "next_terminal_extend_calibration_candidate_rank1_recommendation_out",
    "next_terminal_extend_calibration_replacement_rank1_recommendation_out",
    "next_terminal_extend_calibration_guard_rank1_recommendation_out",
    "next_terminal_extend_calibration_candidate_variant_plan_out",
    "next_terminal_extend_calibration_replacement_variant_plan_out",
    "next_terminal_extend_calibration_guard_variant_plan_out",
    "next_terminal_extend_calibration_compare_variant_plan_args",
    "next_terminal_extend_calibration_strict_delta_out",
    "next_terminal_extend_calibration_candidate_strict_delta_out",
    "next_terminal_extend_calibration_replacement_strict_delta_out",
    "next_terminal_extend_calibration_guard_strict_delta_out",
    "next_terminal_extend_calibration_strict_delta_filter_args",
    "next_terminal_extend_calibration_replay_panel_args",
    "next_terminal_extend_calibration_candidate_replay_panel_args",
    "next_terminal_extend_calibration_replacement_replay_panel_args",
    "next_terminal_extend_calibration_guard_replay_panel_args",
    "next_post_prefix_graft_compare_variant",
    "next_post_prefix_graft_variant_plan_out",
    "next_post_prefix_graft_strict_delta_out",
    "next_post_prefix_graft_variant_plan_panel_args",
    "next_post_prefix_graft_replay_panel_args",
    "required_report_sum",
    "backlog_metric",
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
    "suggested_next_step",
    "next_recommendation_stage",
    "next_variant_plan_option",
    "next_partial_filter_option",
    "next_applied_replacement_filter_option",
    "next_guard_effect_filter_option",
    "next_required_report_sum",
    "runs",
    "input_rows",
    "source_paths",
] + SUM_FIELDS + MEAN_FIELDS

NEXT_BRANCH_WORKLIST_FIELDS = [
    "group",
    "recommended",
    "recommendation_status",
    "next_branch_worklist_status",
    "completion_family",
    "completion_bucket",
    "primary_completion_action",
    "missing_side",
    "priority_rank",
    "next_stage_priority_rank",
    "next_replay_phase",
    "next_replay_order",
    "next_recommendation_stage",
    "next_branch_aggregate_out",
    "next_branch_rank1_recommendation_out",
    "next_branch_variant_plan_out",
    "next_branch_strict_delta_out",
    "next_branch_recommendation_panel_args",
    "next_branch_variant_plan_panel_args",
    "next_branch_replay_panel_args",
    "next_terminal_extend_calibration_panel_args",
    "next_terminal_extend_calibration_replay_panel_args",
    "next_post_prefix_graft_variant_plan_panel_args",
    "next_post_prefix_graft_replay_panel_args",
    "required_report_sum",
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
    "summary_filter_group_paths",
    "source_paths",
]

FAMILY_PRIORITY = {
    "extend": 0,
    "extend_then_stitch": 1,
    "stitch_bridge": 2,
    "recover_missing_kmer": 3,
    "expand": 4,
    "collect_evidence": 5,
}

PARTIAL_RESCUE_FAMILIES = {"extend", "extend_then_stitch", "stitch_bridge"}
DEFAULT_PARTIAL_RESCUE_EVAL_SUM_DELTA = "interval_covered_75_recall>=0"
FULL_RECOVERY_COVERAGE_GAP_METRIC = "full_interval_or_truth_contained_coverage_gap"
READ_TERMINAL_PATH_RELATION_GUARDS = [
    "any",
    "non-internal-variant",
    "terminal-extension",
    "terminal-overlap",
    "terminal-extension-or-overlap",
]
DEFAULT_NEXT_BRANCH_READ_TERMINAL_CANDIDATE_RELATION_GUARD = (
    "terminal-extension-or-overlap"
)
TERMINAL_EXTEND_CALIBRATION_OUTPUT_SUFFIXES = {
    "next_terminal_extend_calibration_candidate_rank1_recommendation_out": (
        ".candidate.rank1.tsv"
    ),
    "next_terminal_extend_calibration_replacement_rank1_recommendation_out": (
        ".replacement.rank1.tsv"
    ),
    "next_terminal_extend_calibration_guard_rank1_recommendation_out": (
        ".guard.recommendations.tsv"
    ),
    "next_terminal_extend_calibration_candidate_variant_plan_out": (
        ".candidate.variant_plan.tsv"
    ),
    "next_terminal_extend_calibration_replacement_variant_plan_out": (
        ".replacement.variant_plan.tsv"
    ),
    "next_terminal_extend_calibration_guard_variant_plan_out": (
        ".guard.variant_plan.tsv"
    ),
}
TERMINAL_EXTEND_CALIBRATION_REPLAY_BRANCHES = {
    "candidate": (
        ".candidate.variant_plan.tsv",
        "--read-terminal-candidate-recommendations-recommendation-out",
        ".candidate.rank1.tsv",
        "--variant-delta-filter-to-read-terminal-candidate-recommendations",
        ".candidate.strict_delta.tsv",
    ),
    "replacement": (
        ".replacement.variant_plan.tsv",
        "--read-terminal-applied-replacement-signals-recommendation-out",
        ".replacement.rank1.tsv",
        "--variant-delta-filter-to-read-terminal-applied-replacement-signal-recommendations",
        ".replacement.strict_delta.tsv",
    ),
    "guard": (
        ".guard.variant_plan.tsv",
        "--read-terminal-guard-effects-recommendation-out",
        ".guard.recommendations.tsv",
        "--variant-delta-filter-to-read-terminal-guard-effects-recommendations",
        ".guard.strict_delta.tsv",
    ),
}

FOLLOWUP_HINTS = {
    "extend": (
        "read_terminal_candidate_recommendations",
        "--read-terminal-candidate-recommendations-variant-plan-out",
        "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations",
        "component_path_read_terminal_extended_paths>=1",
    ),
    "extend_then_stitch": (
        "read_terminal_mate_union_recommendations",
        "--read-terminal-mate-union-recommendations-variant-plan-out",
        "--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations",
        "read_terminal_mate_union_summary_terminal_gap_improved>=1",
    ),
    "stitch_bridge": (
        "boundary_join_candidate_sweeps",
        "--boundary-join-candidate-sweeps-variant-plan-out",
        "--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations",
        "component_path_boundary_join_patch_paths>=1",
    ),
}
FOLLOWUP_STAGES = sorted({hint[0] for hint in FOLLOWUP_HINTS.values()})
NEXT_BRANCH_WORKLIST_STATUSES = [
    "ready",
    "calibration_ready",
    "recommendation_ready",
    "blocked_missing_branch_args",
]

REPLAY_PHASES = {
    "extend": ("guarded_terminal_extend", "1"),
    "extend_then_stitch": ("mate_union_stitch", "2"),
    "stitch_bridge": ("boundary_join_bridge", "3"),
}

EXTEND_APPLIED_REPLACEMENT_FILTER_OPTION = (
    "--read-terminal-applied-replacement-signals-filter-to-partial-completion-plan-recommendations"
)
EXTEND_GUARD_EFFECT_FILTER_OPTION = (
    "--read-terminal-guard-effects-filter-to-partial-completion-plan-recommendations"
)
EXTEND_CALIBRATION_FILTER_OPTION = (
    "--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations"
)
EXTEND_PANEL_FILTER_OPTIONS = (
    EXTEND_CALIBRATION_FILTER_OPTION,
)
POST_PREFIX_GRAFT_VARIANT_PLAN_OPTION = "--post-prefix-graft-variant-plan-out"
POST_PREFIX_GRAFT_BASE_COMPARE_ARG_OPTION = "--post-prefix-graft-base-compare-arg"
POST_PREFIX_GRAFT_FILTER_OPTION = (
    "--post-prefix-graft-variant-plan-filter-to-partial-completion-plan-recommendations"
)
POST_PREFIX_GRAFT_REQUIRE_RECOMMENDATION_OPTION = (
    "--post-prefix-graft-variant-plan-require-recommendation"
)
DEFAULT_POST_PREFIX_GRAFT_BASE_COMPARE_ARG = (
    "--mintx-component-read-terminal-extend-preset "
    "degraded-prefix1-longest-terminal-contained-source"
)

FOLLOWUP_BRANCH_RECOMMENDATION_OPTIONS = {
    "extend": (
        "--read-terminal-candidate-recommendations-out",
        "--read-terminal-candidate-recommendations-recommendation-out",
        "--read-terminal-candidate-recommendations-group-by",
        "--read-terminal-candidate-recommendations-group-column",
        "--read-terminal-candidate-recommendations-require-recommendation",
        "read_terminal_candidate",
    ),
    "extend_then_stitch": (
        "--read-terminal-mate-union-recommendations-out",
        "--read-terminal-mate-union-recommendations-recommendation-out",
        "--read-terminal-mate-union-recommendations-group-by",
        "--read-terminal-mate-union-recommendations-group-column",
        "--read-terminal-mate-union-recommendations-require-recommendation",
        "read_terminal_mate_union",
    ),
    "stitch_bridge": (
        "--boundary-join-candidate-sweeps-out",
        "--boundary-join-candidate-sweeps-recommendation-out",
        "--boundary-join-candidate-sweeps-group-by",
        "--boundary-join-candidate-sweeps-group-column",
        "--boundary-join-candidate-sweeps-require-recommendation",
        "boundary_join_candidate",
    ),
}

FOLLOWUP_BRANCH_EVIDENCE_FLOOR_OPTIONS = {
    "extend": (
        "--read-terminal-candidate-recommendations-min-runs",
        "--read-terminal-candidate-recommendations-min-input-rows",
    ),
    "extend_then_stitch": (
        "--read-terminal-mate-union-recommendations-min-runs",
        "--read-terminal-mate-union-recommendations-min-input-rows",
    ),
    "stitch_bridge": (
        "--boundary-join-candidate-sweeps-min-runs",
        "--boundary-join-candidate-sweeps-min-input-rows",
    ),
}

SAFE_BRANCH_VARIANT_PLAN_OPTIONS = {
    "extend": "--read-terminal-candidate-recommendations-variant-plan-out",
    "extend_then_stitch": "--read-terminal-mate-union-recommendations-variant-plan-out",
}

FOLLOWUP_BRANCH_STRICT_DELTA_FILTER_OPTIONS = {
    "extend": "--variant-delta-filter-to-read-terminal-candidate-recommendations",
    "extend_then_stitch": "--variant-delta-filter-to-read-terminal-mate-union-recommendations",
    "stitch_bridge": "--variant-delta-filter-to-boundary-join-candidate-sweep-recommendations",
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        action="append",
        default=[],
        help="compare summary.tsv, panel_summary.tsv, real_read_summary.tsv, or LABEL=PATH; may be repeated",
    )
    parser.add_argument(
        "--plan",
        action="append",
        default=[],
        help="direct partial_completion_plan.tsv, or LABEL=PATH; may be repeated",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--per-run-out",
        type=Path,
        help="optional normalized per-run plan rows used in the aggregate",
    )
    parser.add_argument(
        "--recommendation-out",
        type=Path,
        help="optional one-row-per-group top passing partial-completion recommendation TSV",
    )
    parser.add_argument(
        "--next-branch-worklist-out",
        type=Path,
        help=(
            "optional compact TSV of recommended partial-completion follow-up "
            "branch calibration/replay handoffs"
        ),
    )
    parser.add_argument(
        "--next-branch-worklist-stage",
        action="append",
        choices=FOLLOWUP_STAGES,
        default=[],
        help="keep only next-branch worklist rows for this follow-up stage",
    )
    parser.add_argument(
        "--next-branch-worklist-status",
        action="append",
        choices=NEXT_BRANCH_WORKLIST_STATUSES,
        default=[],
        help="keep only next-branch worklist rows with this readiness status",
    )
    parser.add_argument(
        "--next-branch-worklist-max-replay-order",
        type=float,
        help="keep only next-branch worklist rows whose replay order is <= this value",
    )
    parser.add_argument(
        "--recommendation-required-report-sum",
        choices=["none", "next"],
        default="none",
        help=(
            "when writing recommendations, optionally promote the family-specific "
            "next_required_report_sum hint into required_report_sum for strict "
            "delta --summary-filter-groups consumption"
        ),
    )
    parser.add_argument(
        "--recommendation-required-eval-sum-delta",
        action="append",
        default=[],
        metavar="KEY<=VALUE",
        help=(
            "when writing recommendations, append an extra required_eval_sum_delta "
            "value for strict delta --summary-filter-groups consumption"
        ),
    )
    parser.add_argument(
        "--recommendation-min-full-recovery-coverage-gap-improvement",
        type=float,
        help=(
            "when writing recommendations, append "
            "full_interval_or_truth_contained_coverage_gap<=-VALUE to "
            "required_eval_sum_delta"
        ),
    )
    parser.add_argument(
        "--recommendation-split-by-next-stage",
        action="store_true",
        help=(
            "when writing recommendations, emit the top passing row per group and "
            "next_recommendation_stage instead of only the top row per group"
        ),
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-base-compare-arg",
        default="",
        help=(
            "optional base bench/compare.py argument string used when emitting "
            "boundary-join branch variant-plan handoff columns"
        ),
    )
    parser.add_argument(
        "--post-prefix-graft-base-compare-arg",
        default=DEFAULT_POST_PREFIX_GRAFT_BASE_COMPARE_ARG,
        help=(
            "optional base bench/compare.py argument string used when emitting "
            "post-prefix graft variant-plan handoff columns for terminal-extend "
            "rows; pass an empty string to suppress that handoff"
        ),
    )
    parser.add_argument(
        "--post-prefix-graft-compare-variant",
        default="",
        help="optional compare_variant label prefix for post-prefix graft replay rows",
    )
    parser.add_argument("--post-prefix-graft-min-anchor-bases", type=int, default=80)
    parser.add_argument("--post-prefix-graft-min-added-bases", type=int, default=80)
    parser.add_argument("--post-prefix-graft-max-patches", type=int, default=8)
    parser.add_argument("--post-prefix-graft-min-replaced-sources", type=int, default=2)
    parser.add_argument("--post-prefix-graft-min-contained-records", type=int, default=3)
    parser.add_argument(
        "--post-prefix-graft-required-report-sum",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help="extra required_report_sum value for emitted post-prefix graft plan rows",
    )
    parser.add_argument(
        "--post-prefix-graft-no-default-required-report-sum",
        action="store_true",
        help="do not add the default post-prefix graft activity counter to plan rows",
    )
    parser.add_argument(
        "--post-prefix-graft-required-eval-sum-delta",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help="extra required_eval_sum_delta value for emitted post-prefix graft plan rows",
    )
    parser.add_argument(
        "--post-prefix-graft-candidate-delta-gate",
        action="append",
        default=[],
        metavar="KEY<=VALUE",
        help="extra candidate_delta_gate value for emitted post-prefix graft plan rows",
    )
    parser.add_argument(
        "--post-prefix-graft-required-summary-sum-delta",
        action="append",
        default=[],
        metavar="KEY<=VALUE",
        help="extra required_summary_sum_delta value for emitted post-prefix graft plan rows",
    )
    parser.add_argument(
        "--next-branch-min-runs",
        type=float,
        default=0.0,
        help=(
            "optional minimum run floor to include in emitted next-branch "
            "recommendation panel args"
        ),
    )
    parser.add_argument(
        "--next-branch-min-input-rows",
        type=float,
        default=0.0,
        help=(
            "optional minimum input-row floor to include in emitted next-branch "
            "recommendation panel args"
        ),
    )
    parser.add_argument(
        "--next-branch-read-terminal-candidate-relation-guard",
        choices=READ_TERMINAL_PATH_RELATION_GUARDS,
        default=DEFAULT_NEXT_BRANCH_READ_TERMINAL_CANDIDATE_RELATION_GUARD,
        help=(
            "read-terminal candidate summary relation guard to include in emitted "
            "terminal-extend branch panel args; use 'any' to suppress it"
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
        "--completion-family",
        action="append",
        default=[],
        help="completion_family to keep; may be repeated",
    )
    parser.add_argument(
        "--completion-bucket",
        action="append",
        default=[],
        help="completion_bucket to keep; may be repeated",
    )
    parser.add_argument(
        "--next-recommendation-stage",
        action="append",
        choices=FOLLOWUP_STAGES,
        default=[],
        help=(
            "keep rows whose completion_family maps to this next_recommendation_stage; "
            "may be repeated"
        ),
    )
    parser.add_argument(
        "--require-summary-status",
        default="ok",
        help="required recall_failure_summary_status; empty disables the filter",
    )
    parser.add_argument(
        "--fail-on-missing",
        action="store_true",
        help="return non-zero when an expected summary-side plan is missing",
    )
    parser.add_argument(
        "--require-recommendation",
        action="store_true",
        help="return non-zero when any group lacks a passing partial-completion recommendation",
    )
    parser.add_argument(
        "--min-runs",
        type=float,
        default=0.0,
        help="minimum contributing runs required before a plan can be recommended",
    )
    parser.add_argument(
        "--min-input-rows",
        type=float,
        default=0.0,
        help="minimum contributing plan rows required before a plan can be recommended",
    )
    parser.add_argument(
        "--min-transcripts",
        type=float,
        default=0.0,
        help="minimum unresolved transcript count required before a plan can be recommended",
    )
    parser.add_argument(
        "--min-high-coverage-partial-transcripts",
        type=float,
        default=0.0,
        help="minimum high-coverage partial transcript count required for recommendation",
    )
    parser.add_argument(
        "--min-near-full-partial-transcripts",
        type=float,
        default=0.0,
        help="minimum near-full partial transcript count required for recommendation",
    )
    parser.add_argument(
        "--min-full-kmer-transcripts",
        type=float,
        default=0.0,
        help="minimum full-kmer-but-not-full transcript count required for recommendation",
    )
    args = parser.parse_args()
    if (
        args.recommendation_min_full_recovery_coverage_gap_improvement is not None
        and args.recommendation_min_full_recovery_coverage_gap_improvement < 0.0
    ):
        raise SystemExit("--recommendation-min-full-recovery-coverage-gap-improvement must be >= 0")

    rows, skipped = collect_rows(args)
    if args.completion_family:
        allowed = set(args.completion_family)
        rows = [row for row in rows if row.get("completion_family", "") in allowed]
    if args.completion_bucket:
        allowed = set(args.completion_bucket)
        rows = [row for row in rows if row.get("completion_bucket", "") in allowed]
    if args.next_recommendation_stage:
        allowed = set(args.next_recommendation_stage)
        rows = [
            row
            for row in rows
            if followup_hint(row.get("completion_family", ""))[0] in allowed
        ]

    if args.per_run_out:
        write_tsv(args.per_run_out, rows, per_run_fieldnames(rows))

    aggregate = aggregate_plan_rows(rows, args.group_by, args.group_column)
    write_tsv(args.out, aggregate, aggregate_fieldnames(aggregate))
    recommendations: list[dict[str, str]] = []
    if args.recommendation_out or args.require_recommendation or args.next_branch_worklist_out:
        recommendations = recommendation_rows(aggregate, args)
    if args.recommendation_out:
        write_tsv(args.recommendation_out, recommendations, RECOMMENDATION_FIELDS)
    if args.next_branch_worklist_out:
        if not args.recommendation_out:
            print(
                "--next-branch-worklist-out requires --recommendation-out",
                file=sys.stderr,
            )
            return 1
        write_tsv(
            args.next_branch_worklist_out,
            next_branch_worklist_rows(recommendations, args),
            NEXT_BRANCH_WORKLIST_FIELDS,
        )

    if args.fail_on_missing and skipped:
        for message in skipped:
            print(message, file=sys.stderr)
        return 1
    missing_recommendations = [
        row for row in recommendations if row.get("recommended", "").lower() != "true"
    ]
    if args.require_recommendation and (not recommendations or missing_recommendations):
        if not recommendations:
            print("no partial-completion plan recommendation available", file=sys.stderr)
        for row in missing_recommendations:
            group = row.get("group", "") or "<empty>"
            reason = row.get("recommendation_reason", "") or "no_recommendation"
            print(
                f"{group}: no partial-completion plan recommendation ({reason})",
                file=sys.stderr,
            )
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
    for spec in args.plan:
        label, plan_path = parse_input_spec(spec)
        direct_rows, direct_skipped = rows_from_plan(
            label=label,
            plan_path=plan_path,
            summary_row={},
            summary_path=plan_path,
            run_key=f"plan:{label}:{plan_path}",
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
        status = summary_row.get("recall_failure_summary_status", "")
        if args.require_summary_status and status != args.require_summary_status:
            skipped.append(
                f"{summary_path}:{idx}: skipped summary status {status or '<empty>'}"
            )
            continue
        plan_raw = summary_row.get("recall_failure_opportunity_plan", "")
        if not plan_raw:
            skipped.append(f"{summary_path}:{idx}: missing partial-completion plan path")
            continue
        plan_path = resolve_path(plan_raw, summary_path.parent)
        plan_rows, plan_skipped = rows_from_plan(
            label=label,
            plan_path=plan_path,
            summary_row=summary_row,
            summary_path=summary_path,
            run_key=f"summary:{label}:{summary_path}:{idx}",
        )
        rows.extend(plan_rows)
        skipped.extend(plan_skipped)
    return rows, skipped


def rows_from_plan(
    *,
    label: str,
    plan_path: Path,
    summary_row: dict[str, str],
    summary_path: Path,
    run_key: str,
) -> tuple[list[dict[str, str]], list[str]]:
    if not plan_path.exists():
        return [], [f"missing partial-completion plan: {plan_path}"]
    rows = []
    for plan_row in read_tsv(plan_path):
        row = dict(plan_row)
        row["_summary_label"] = label
        row["_summary_path"] = str(summary_path)
        row["_opportunity_plan_path"] = str(plan_path)
        row["_run_key"] = run_key
        for key, value in summary_row.items():
            row[f"_summary_{key}"] = value
        rows.append(row)
    return rows, []


def aggregate_plan_rows(
    rows: list[dict[str, str]],
    group_by: str,
    group_columns: list[str],
) -> list[dict[str, str]]:
    groups: dict[tuple[str, str, str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        key = (
            group_key(row, group_by, group_columns),
            row.get("completion_family", ""),
            row.get("completion_bucket", ""),
            row.get("primary_completion_action", ""),
            row.get("missing_side", ""),
        )
        groups[key].append(row)

    output = [
        summarize_group(group, family, bucket, action, side, group_rows)
        for (group, family, bucket, action, side), group_rows in groups.items()
    ]
    output.sort(key=lambda row: (row.get("group", ""), plan_sort_key(row)))
    rank_by_group: dict[str, int] = {}
    rank_by_group_stage: dict[tuple[str, str], int] = {}
    for row in output:
        group = row.get("group", "")
        rank_by_group[group] = rank_by_group.get(group, 0) + 1
        row["priority_rank"] = str(rank_by_group[group])
        stage = row.get("next_recommendation_stage", "")
        group_stage = (group, stage)
        rank_by_group_stage[group_stage] = rank_by_group_stage.get(group_stage, 0) + 1
        row["next_stage_priority_rank"] = str(rank_by_group_stage[group_stage])
    return output


def summarize_group(
    group: str,
    family: str,
    bucket: str,
    action: str,
    side: str,
    rows: list[dict[str, str]],
) -> dict[str, str]:
    totals = {field: sum_float(rows, field) for field in SUM_FIELDS}
    transcripts = totals["transcripts"]
    result = {
        "group": group,
        "completion_family": family,
        "completion_bucket": bucket,
        "primary_completion_action": action,
        "missing_side": side,
        "priority_rank": "",
        "next_stage_priority_rank": "",
        "next_replay_phase": "",
        "next_replay_order": "",
        "runs": str(len({row.get("_run_key", "") for row in rows})),
        "input_rows": str(len(rows)),
        "source_paths": ";".join(
            sorted(
                {
                    row.get("_opportunity_plan_path", "")
                    for row in rows
                    if row.get("_opportunity_plan_path", "")
                }
            )
        ),
    }
    for field in SUM_FIELDS:
        result[field] = format_number(totals[field])
    result["mean_interval_coverage"] = format_number(
        weighted_mean(rows, "mean_interval_coverage", transcripts)
    )
    result["mean_kmer_coverage"] = format_number(
        weighted_mean(rows, "mean_kmer_coverage", transcripts)
    )
    result["mean_uncovered_bases"] = format_optional_ratio(
        totals["total_uncovered_bases"], transcripts
    )
    result["mean_terminal_gap_bases"] = format_optional_ratio(
        totals["total_terminal_gap_bases"], transcripts
    )
    result["mean_internal_gap_bases"] = format_optional_ratio(
        totals["total_internal_gap_bases"], transcripts
    )
    result["backlog_metric"] = first_nonempty(rows, "backlog_metric")
    result["required_eval_sum_delta"] = (
        joined_required_values(rows, "required_eval_sum_delta")
        or default_required_eval_sum_delta(family)
    )
    result["candidate_delta_gate"] = (
        joined_required_values(rows, "candidate_delta_gate")
        or default_summary_sum_delta(result["backlog_metric"])
    )
    result["required_summary_sum_delta"] = (
        joined_required_values(rows, "required_summary_sum_delta")
        or result["candidate_delta_gate"]
    )
    result["suggested_next_step"] = first_nonempty(rows, "suggested_next_step")
    (
        result["next_recommendation_stage"],
        result["next_variant_plan_option"],
        result["next_partial_filter_option"],
        result["next_required_report_sum"],
    ) = followup_hint(family)
    (
        result["next_applied_replacement_filter_option"],
        result["next_guard_effect_filter_option"],
    ) = applied_diagnostic_filter_options(family)
    result["next_replay_phase"], result["next_replay_order"] = replay_phase(family)
    return result


def weighted_mean(rows: list[dict[str, str]], field: str, denominator: float) -> float:
    if denominator <= 0:
        return 0.0
    return sum(parse_float(row.get(field, "")) * parse_float(row.get("transcripts", "")) for row in rows) / denominator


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


def plan_sort_key(row: dict[str, str]) -> tuple[int, float, float, float, float, str, str, str]:
    return (
        FAMILY_PRIORITY.get(row.get("completion_family", ""), 99),
        -parse_float(row.get("near_full_partial_transcripts", "")),
        -parse_float(row.get("high_coverage_partial_transcripts", "")),
        -parse_float(row.get("transcripts", "")),
        -parse_float(row.get("total_uncovered_bases", "")),
        row.get("completion_bucket", ""),
        row.get("missing_side", ""),
        row.get("primary_completion_action", ""),
    )


def recommendation_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    by_group: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        stage = (
            row.get("next_recommendation_stage", "")
            if args.recommendation_split_by_next_stage
            else ""
        )
        by_group[(row.get("group", ""), stage)].append(row)

    recommendations = []
    for key in sorted(by_group):
        group_rows = sorted(by_group[key], key=recommendation_sort_key)
        for row in group_rows:
            status, reasons = recommendation_status(row, args)
            if status == "candidate":
                recommendations.append(recommendation_row(row, args))
                break
        else:
            recommendations.append(rejected_recommendation_row(group_rows[0], args))
    return recommendations


def recommendation_row(
    row: dict[str, str],
    args: argparse.Namespace,
) -> dict[str, str]:
    output = {field: row.get(field, "") for field in RECOMMENDATION_FIELDS}
    output["recommended"] = "true"
    output["recommendation_status"] = "recommended"
    output["recommendation_reason"] = (
        f"rank_{row.get('priority_rank') or '?'}_partial_completion_plan"
    )
    output["summary_filter_group_paths"] = row.get("source_paths", "")
    output["summary_filter_args"] = summary_filter_args(row.get("group", ""))
    output["next_summary_filter_group_args"] = next_summary_filter_group_args(
        args.recommendation_out,
        row.get("next_recommendation_stage", ""),
    )
    output["next_panel_filter_args"] = next_panel_filter_args(
        args.recommendation_out,
        row.get("next_partial_filter_option", ""),
    )
    (
        output["next_branch_aggregate_out"],
        output["next_branch_rank1_recommendation_out"],
    ) = branch_recommendation_outputs(args.recommendation_out, row)
    output["next_branch_variant_plan_out"] = branch_variant_plan_output(
        args.recommendation_out,
        row,
        args.boundary_join_candidate_sweeps_base_compare_arg,
    )
    output["next_branch_strict_delta_out"] = branch_strict_delta_output(
        args.recommendation_out,
        row,
        args.boundary_join_candidate_sweeps_base_compare_arg,
    )
    output["next_branch_recommendation_panel_args"] = (
        next_branch_recommendation_panel_args(
            args.recommendation_out,
            row,
            args.next_branch_min_runs,
            args.next_branch_min_input_rows,
            args.next_branch_read_terminal_candidate_relation_guard,
        )
    )
    output["next_branch_variant_plan_panel_args"] = (
        next_branch_variant_plan_panel_args(
            args.recommendation_out,
            row,
            args.boundary_join_candidate_sweeps_base_compare_arg,
            args.next_branch_min_runs,
            args.next_branch_min_input_rows,
            args.next_branch_read_terminal_candidate_relation_guard,
        )
    )
    output["next_branch_replay_panel_args"] = next_branch_replay_panel_args(
        args.recommendation_out,
        row,
        args.boundary_join_candidate_sweeps_base_compare_arg,
    )
    output["next_branch_strict_delta_filter_args"] = (
        next_branch_strict_delta_filter_args(args.recommendation_out, row)
    )
    output["next_applied_replacement_panel_filter_args"] = next_panel_filter_args(
        args.recommendation_out,
        row.get("next_applied_replacement_filter_option", ""),
    )
    output["next_guard_effect_panel_filter_args"] = next_panel_filter_args(
        args.recommendation_out,
        row.get("next_guard_effect_filter_option", ""),
    )
    output["next_terminal_extend_panel_filter_args"] = terminal_extend_panel_filter_args(
        args.recommendation_out,
        row.get("completion_family", ""),
        args.next_branch_read_terminal_candidate_relation_guard,
    )
    output["next_terminal_extend_calibration_panel_args"] = (
        terminal_extend_calibration_panel_args(
            args.recommendation_out,
            row.get("completion_family", ""),
            args.next_branch_read_terminal_candidate_relation_guard,
        )
    )
    add_terminal_extend_calibration_output_fields(
        output,
        args.recommendation_out,
        row.get("completion_family", ""),
    )
    output["next_post_prefix_graft_compare_variant"] = (
        post_prefix_graft_compare_variant(args.recommendation_out, row, args)
    )
    output["next_post_prefix_graft_variant_plan_out"] = (
        post_prefix_graft_variant_plan_output(args.recommendation_out, row, args)
    )
    output["next_post_prefix_graft_strict_delta_out"] = (
        post_prefix_graft_strict_delta_output(args.recommendation_out, row, args)
    )
    output["next_post_prefix_graft_variant_plan_panel_args"] = (
        post_prefix_graft_variant_plan_panel_args(args.recommendation_out, row, args)
    )
    output["next_post_prefix_graft_replay_panel_args"] = (
        post_prefix_graft_replay_panel_args(args.recommendation_out, row, args)
    )
    output["required_eval_sum_delta"] = append_required_values(
        output.get("required_eval_sum_delta", ""),
        recommendation_required_eval_sum_deltas(args),
    )
    if args.recommendation_required_report_sum == "next":
        output["required_report_sum"] = row.get("next_required_report_sum", "")
    return output


def next_branch_worklist_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    out = []
    allowed_stages = set(args.next_branch_worklist_stage)
    allowed_statuses = set(args.next_branch_worklist_status)
    for row in rows:
        if row.get("recommended", "").lower() != "true":
            continue
        stage = row.get("next_recommendation_stage", "")
        if not stage:
            continue
        if allowed_stages and stage not in allowed_stages:
            continue
        replay_order = row.get("next_replay_order", "")
        if (
            args.next_branch_worklist_max_replay_order is not None
            and (
                not replay_order
                or parse_float(replay_order)
                > args.next_branch_worklist_max_replay_order
            )
        ):
            continue
        status = next_branch_worklist_status(row)
        if allowed_statuses and status not in allowed_statuses:
            continue
        item = {field: row.get(field, "") for field in NEXT_BRANCH_WORKLIST_FIELDS}
        item["next_branch_worklist_status"] = status
        out.append(item)
    out.sort(
        key=lambda row: (
            row.get("group", ""),
            parse_float(row.get("next_replay_order", "")),
            parse_float(row.get("next_stage_priority_rank", "")),
            parse_float(row.get("priority_rank", "")),
            row.get("next_recommendation_stage", ""),
        )
    )
    return out


def next_branch_worklist_status(row: dict[str, str]) -> str:
    if row.get("next_branch_variant_plan_panel_args", "") and row.get(
        "next_branch_replay_panel_args",
        "",
    ):
        return "ready"
    if row.get("next_terminal_extend_calibration_panel_args", ""):
        return "calibration_ready"
    if row.get("next_branch_recommendation_panel_args", ""):
        return "recommendation_ready"
    return "blocked_missing_branch_args"


def rejected_recommendation_row(
    row: dict[str, str],
    args: argparse.Namespace,
) -> dict[str, str]:
    _status, reasons = recommendation_status(row, args)
    output = {field: row.get(field, "") for field in RECOMMENDATION_FIELDS}
    output["recommended"] = "false"
    output["recommendation_status"] = "rejected"
    output["recommendation_reason"] = (
        ";".join(reasons) or "no_passing_partial_completion_plan"
    )
    output["summary_filter_group_paths"] = row.get("source_paths", "")
    output["summary_filter_args"] = summary_filter_args(row.get("group", ""))
    output["next_summary_filter_group_args"] = next_summary_filter_group_args(
        args.recommendation_out,
        row.get("next_recommendation_stage", ""),
    )
    output["next_panel_filter_args"] = next_panel_filter_args(
        args.recommendation_out,
        row.get("next_partial_filter_option", ""),
    )
    (
        output["next_branch_aggregate_out"],
        output["next_branch_rank1_recommendation_out"],
    ) = branch_recommendation_outputs(args.recommendation_out, row)
    output["next_branch_variant_plan_out"] = branch_variant_plan_output(
        args.recommendation_out,
        row,
        args.boundary_join_candidate_sweeps_base_compare_arg,
    )
    output["next_branch_strict_delta_out"] = branch_strict_delta_output(
        args.recommendation_out,
        row,
        args.boundary_join_candidate_sweeps_base_compare_arg,
    )
    output["next_branch_recommendation_panel_args"] = (
        next_branch_recommendation_panel_args(
            args.recommendation_out,
            row,
            args.next_branch_min_runs,
            args.next_branch_min_input_rows,
            args.next_branch_read_terminal_candidate_relation_guard,
        )
    )
    output["next_branch_variant_plan_panel_args"] = (
        next_branch_variant_plan_panel_args(
            args.recommendation_out,
            row,
            args.boundary_join_candidate_sweeps_base_compare_arg,
            args.next_branch_min_runs,
            args.next_branch_min_input_rows,
            args.next_branch_read_terminal_candidate_relation_guard,
        )
    )
    output["next_branch_replay_panel_args"] = next_branch_replay_panel_args(
        args.recommendation_out,
        row,
        args.boundary_join_candidate_sweeps_base_compare_arg,
    )
    output["next_branch_strict_delta_filter_args"] = (
        next_branch_strict_delta_filter_args(args.recommendation_out, row)
    )
    output["next_applied_replacement_panel_filter_args"] = next_panel_filter_args(
        args.recommendation_out,
        row.get("next_applied_replacement_filter_option", ""),
    )
    output["next_guard_effect_panel_filter_args"] = next_panel_filter_args(
        args.recommendation_out,
        row.get("next_guard_effect_filter_option", ""),
    )
    output["next_terminal_extend_panel_filter_args"] = terminal_extend_panel_filter_args(
        args.recommendation_out,
        row.get("completion_family", ""),
        args.next_branch_read_terminal_candidate_relation_guard,
    )
    output["next_terminal_extend_calibration_panel_args"] = (
        terminal_extend_calibration_panel_args(
            args.recommendation_out,
            row.get("completion_family", ""),
            args.next_branch_read_terminal_candidate_relation_guard,
        )
    )
    add_terminal_extend_calibration_output_fields(
        output,
        args.recommendation_out,
        row.get("completion_family", ""),
    )
    output["next_post_prefix_graft_compare_variant"] = (
        post_prefix_graft_compare_variant(args.recommendation_out, row, args)
    )
    output["next_post_prefix_graft_variant_plan_out"] = (
        post_prefix_graft_variant_plan_output(args.recommendation_out, row, args)
    )
    output["next_post_prefix_graft_strict_delta_out"] = (
        post_prefix_graft_strict_delta_output(args.recommendation_out, row, args)
    )
    output["next_post_prefix_graft_variant_plan_panel_args"] = (
        post_prefix_graft_variant_plan_panel_args(args.recommendation_out, row, args)
    )
    output["next_post_prefix_graft_replay_panel_args"] = (
        post_prefix_graft_replay_panel_args(args.recommendation_out, row, args)
    )
    output["required_eval_sum_delta"] = append_required_values(
        output.get("required_eval_sum_delta", ""),
        recommendation_required_eval_sum_deltas(args),
    )
    return output


def recommendation_sort_key(
    row: dict[str, str],
) -> tuple[float, tuple[int, float, float, float, float, str, str, str]]:
    return (parse_float(row.get("priority_rank", "")), plan_sort_key(row))


def recommendation_status(
    row: dict[str, str],
    args: argparse.Namespace,
) -> tuple[str, list[str]]:
    reasons = []
    thresholds = [
        ("runs", args.min_runs, "runs_below_min"),
        ("input_rows", args.min_input_rows, "input_rows_below_min"),
        ("transcripts", args.min_transcripts, "transcripts_below_min"),
        (
            "high_coverage_partial_transcripts",
            args.min_high_coverage_partial_transcripts,
            "high_coverage_partial_transcripts_below_min",
        ),
        (
            "near_full_partial_transcripts",
            args.min_near_full_partial_transcripts,
            "near_full_partial_transcripts_below_min",
        ),
        (
            "full_kmer_transcripts",
            args.min_full_kmer_transcripts,
            "full_kmer_transcripts_below_min",
        ),
    ]
    for field, minimum, reason in thresholds:
        if parse_float(row.get(field, "")) < minimum:
            reasons.append(reason)
    if reasons:
        return "rejected", reasons
    return "candidate", ["passes_constraints"]


def summary_filter_args(group: str) -> str:
    if not group or group == "all":
        return ""
    tokens = []
    for item in split_group_items(group):
        if not item or "=" not in item:
            return ""
        tokens.extend(["--variant-delta-summary-filter", item])
    return shlex.join(tokens)


def next_summary_filter_group_args(groups_path: Path | None, next_stage: str) -> str:
    if not groups_path or not next_stage:
        return ""
    return shlex.join(
        [
            "--summary-filter-groups",
            str(groups_path),
            "--summary-filter-group-next-stage",
            next_stage,
        ]
    )


def next_panel_filter_args(groups_path: Path | None, filter_option: str) -> str:
    if not groups_path or not filter_option:
        return ""
    return shlex.join(
        [
            "--partial-completion-plan-summary-recommendation-in",
            str(groups_path),
            filter_option,
        ]
    )


def next_branch_recommendation_panel_args(
    groups_path: Path | None,
    row: dict[str, str],
    min_runs: float = 0.0,
    min_input_rows: float = 0.0,
    read_terminal_candidate_relation_guard: str = (
        DEFAULT_NEXT_BRANCH_READ_TERMINAL_CANDIDATE_RELATION_GUARD
    ),
) -> str:
    return shlex.join(
        branch_recommendation_panel_tokens(
            groups_path,
            row,
            False,
            min_runs=min_runs,
            min_input_rows=min_input_rows,
            read_terminal_candidate_relation_guard=read_terminal_candidate_relation_guard,
        )
    )


def next_branch_variant_plan_panel_args(
    groups_path: Path | None,
    row: dict[str, str],
    boundary_base_compare_arg: str = "",
    min_runs: float = 0.0,
    min_input_rows: float = 0.0,
    read_terminal_candidate_relation_guard: str = (
        DEFAULT_NEXT_BRANCH_READ_TERMINAL_CANDIDATE_RELATION_GUARD
    ),
) -> str:
    return shlex.join(
        branch_recommendation_panel_tokens(
            groups_path,
            row,
            True,
            boundary_base_compare_arg,
            min_runs=min_runs,
            min_input_rows=min_input_rows,
            read_terminal_candidate_relation_guard=read_terminal_candidate_relation_guard,
        )
    )


def next_branch_replay_panel_args(
    groups_path: Path | None,
    row: dict[str, str],
    boundary_base_compare_arg: str = "",
) -> str:
    return shlex.join(
        branch_replay_panel_tokens(
            groups_path,
            row,
            boundary_base_compare_arg,
        )
    )


def branch_recommendation_panel_tokens(
    groups_path: Path | None,
    row: dict[str, str],
    include_variant_plan: bool,
    boundary_base_compare_arg: str = "",
    min_runs: float = 0.0,
    min_input_rows: float = 0.0,
    read_terminal_candidate_relation_guard: str = (
        DEFAULT_NEXT_BRANCH_READ_TERMINAL_CANDIDATE_RELATION_GUARD
    ),
) -> list[str]:
    if not groups_path:
        return []
    filter_option = row.get("next_partial_filter_option", "")
    options = FOLLOWUP_BRANCH_RECOMMENDATION_OPTIONS.get(
        row.get("completion_family", "")
    )
    if not filter_option or not options:
        return []
    (
        out_option,
        recommendation_out_option,
        group_by_option,
        group_column_option,
        require_recommendation_option,
        output_stem,
    ) = options
    aggregate_out, rank1_out = branch_recommendation_outputs(groups_path, row)
    if not aggregate_out or not rank1_out:
        return []
    tokens = [
        "--partial-completion-plan-summary-recommendation-in",
        str(groups_path),
        filter_option,
        out_option,
        aggregate_out,
        recommendation_out_option,
        rank1_out,
    ]
    if include_variant_plan:
        variant_plan_option = branch_variant_plan_option(
            row,
            boundary_base_compare_arg,
        )
        variant_plan_out = branch_variant_plan_output(
            groups_path,
            row,
            boundary_base_compare_arg,
        )
        if not variant_plan_option or not variant_plan_out:
            return []
        tokens.extend([variant_plan_option, variant_plan_out])
        if row.get("completion_family", "") == "stitch_bridge":
            tokens.extend(
                [
                    "--boundary-join-candidate-sweeps-base-compare-arg",
                    boundary_base_compare_arg,
                ]
            )
    tokens.extend(
        read_terminal_candidate_relation_guard_tokens(
            row,
            read_terminal_candidate_relation_guard,
        )
    )
    group_columns = summary_group_columns(row.get("group", ""))
    if group_columns:
        tokens.extend([group_by_option, "columns"])
        for column in group_columns:
            tokens.extend([group_column_option, column])
    else:
        tokens.extend([group_by_option, "all"])
    tokens.extend(branch_evidence_floor_tokens(row, min_runs, min_input_rows))
    tokens.append(require_recommendation_option)
    return tokens


def read_terminal_candidate_relation_guard_tokens(
    row: dict[str, str],
    guard: str,
) -> list[str]:
    if row.get("completion_family", "") != "extend" or not guard or guard == "any":
        return []
    return [
        "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation",
        guard,
    ]


def branch_evidence_floor_tokens(
    row: dict[str, str],
    min_runs: float,
    min_input_rows: float,
) -> list[str]:
    options = FOLLOWUP_BRANCH_EVIDENCE_FLOOR_OPTIONS.get(
        row.get("completion_family", "")
    )
    if not options:
        return []
    min_runs_option, min_input_rows_option = options
    tokens: list[str] = []
    if min_runs > 0.0:
        tokens.extend([min_runs_option, format_number(min_runs)])
    if min_input_rows > 0.0:
        tokens.extend([min_input_rows_option, format_number(min_input_rows)])
    return tokens


def branch_replay_panel_tokens(
    groups_path: Path | None,
    row: dict[str, str],
    boundary_base_compare_arg: str = "",
) -> list[str]:
    if not groups_path:
        return []
    options = FOLLOWUP_BRANCH_RECOMMENDATION_OPTIONS.get(
        row.get("completion_family", "")
    )
    if not options:
        return []
    _out_option, recommendation_out_option, *_unused = options
    variant_plan_out = branch_variant_plan_output(
        groups_path,
        row,
        boundary_base_compare_arg,
    )
    strict_delta_out = branch_strict_delta_output(
        groups_path,
        row,
        boundary_base_compare_arg,
    )
    _aggregate_out, rank1_out = branch_recommendation_outputs(groups_path, row)
    filter_option = branch_strict_delta_filter_option(row)
    if not variant_plan_out or not strict_delta_out or not rank1_out or not filter_option:
        return []
    tokens = [
        "--compare-variant",
        "default",
        "",
        "--compare-variant-plan",
        variant_plan_out,
        recommendation_out_option,
        rank1_out,
        filter_option,
        "--variant-delta-out",
        strict_delta_out,
    ]
    if row.get("completion_family", "") == "stitch_bridge":
        tokens.extend(
            [
                "--boundary-join-candidate-sweeps-base-compare-arg",
                boundary_base_compare_arg,
            ]
        )
    return tokens


def branch_recommendation_output_prefix(groups_path: Path, output_stem: str) -> str:
    return f"{groups_path.with_suffix('')}.{output_stem}"


def branch_recommendation_outputs(
    groups_path: Path | None,
    row: dict[str, str],
) -> tuple[str, str]:
    if not groups_path:
        return "", ""
    output_stem = branch_recommendation_output_stem(row)
    if not output_stem:
        return "", ""
    output_prefix = branch_recommendation_output_prefix(groups_path, output_stem)
    return f"{output_prefix}.tsv", f"{output_prefix}.rank1.tsv"


def branch_variant_plan_output(
    groups_path: Path | None,
    row: dict[str, str],
    boundary_base_compare_arg: str = "",
) -> str:
    if not groups_path or not branch_variant_plan_option(
        row,
        boundary_base_compare_arg,
    ):
        return ""
    output_stem = branch_recommendation_output_stem(row)
    if not output_stem:
        return ""
    return f"{branch_recommendation_output_prefix(groups_path, output_stem)}.variant_plan.tsv"


def branch_strict_delta_output(
    groups_path: Path | None,
    row: dict[str, str],
    boundary_base_compare_arg: str = "",
) -> str:
    if not groups_path or not branch_variant_plan_option(
        row,
        boundary_base_compare_arg,
    ):
        return ""
    output_stem = branch_recommendation_output_stem(row)
    if not output_stem:
        return ""
    return f"{branch_recommendation_output_prefix(groups_path, output_stem)}.strict_delta.tsv"


def branch_variant_plan_option(
    row: dict[str, str],
    boundary_base_compare_arg: str = "",
) -> str:
    family = row.get("completion_family", "")
    option = SAFE_BRANCH_VARIANT_PLAN_OPTIONS.get(family, "")
    if option:
        return option
    if family == "stitch_bridge" and boundary_base_compare_arg.strip():
        return "--boundary-join-candidate-sweeps-variant-plan-out"
    return ""


def branch_strict_delta_filter_option(row: dict[str, str]) -> str:
    return FOLLOWUP_BRANCH_STRICT_DELTA_FILTER_OPTIONS.get(
        row.get("completion_family", ""),
        "",
    )


def next_branch_strict_delta_filter_args(
    groups_path: Path | None,
    row: dict[str, str],
) -> str:
    if not groups_path:
        return ""
    stage = row.get("next_recommendation_stage", "")
    _aggregate_out, rank1_out = branch_recommendation_outputs(groups_path, row)
    if not stage or not rank1_out:
        return ""
    return shlex.join(
        [
            "--summary-filter-groups",
            rank1_out,
            "--summary-filter-group-next-stage",
            stage,
        ]
    )


def branch_recommendation_output_stem(row: dict[str, str]) -> str:
    options = FOLLOWUP_BRANCH_RECOMMENDATION_OPTIONS.get(
        row.get("completion_family", "")
    )
    if not options:
        return ""
    return options[-1]


def summary_group_columns(group: str) -> list[str]:
    if not group or group == "all":
        return []
    columns: list[str] = []
    seen: set[str] = set()
    for item in split_group_items(group):
        if "=" not in item:
            return []
        column, _value = item.split("=", 1)
        if column and column not in seen:
            columns.append(column)
            seen.add(column)
    return columns


def terminal_extend_panel_filter_args(
    groups_path: Path | None,
    family: str,
    read_terminal_candidate_relation_guard: str = (
        DEFAULT_NEXT_BRANCH_READ_TERMINAL_CANDIDATE_RELATION_GUARD
    ),
) -> str:
    if not groups_path or family != "extend":
        return ""
    return shlex.join(
        [
            "--partial-completion-plan-summary-recommendation-in",
            str(groups_path),
            *EXTEND_PANEL_FILTER_OPTIONS,
            *read_terminal_candidate_relation_guard_tokens(
                {"completion_family": family},
                read_terminal_candidate_relation_guard,
            ),
        ]
    )


def terminal_extend_calibration_panel_args(
    groups_path: Path | None,
    family: str,
    read_terminal_candidate_relation_guard: str = (
        DEFAULT_NEXT_BRANCH_READ_TERMINAL_CANDIDATE_RELATION_GUARD
    ),
) -> str:
    if not groups_path or family != "extend":
        return ""
    return shlex.join(
        [
            "--partial-completion-plan-summary-recommendation-in",
            str(groups_path),
            EXTEND_CALIBRATION_FILTER_OPTION,
            "--read-terminal-extend-calibration-out-prefix",
            terminal_extend_calibration_output_prefix(groups_path),
            *read_terminal_candidate_relation_guard_tokens(
                {"completion_family": family},
                read_terminal_candidate_relation_guard,
            ),
        ]
    )


def terminal_extend_calibration_output_prefix(groups_path: Path) -> str:
    return f"{groups_path.with_suffix('')}.terminal_extend_calibration"


def terminal_extend_calibration_output_prefix_value(
    groups_path: Path | None,
    family: str,
) -> str:
    if not groups_path or family != "extend":
        return ""
    return terminal_extend_calibration_output_prefix(groups_path)


def add_terminal_extend_calibration_output_fields(
    output: dict[str, str],
    groups_path: Path | None,
    family: str,
) -> None:
    output["next_terminal_extend_calibration_out_prefix"] = (
        terminal_extend_calibration_output_prefix_value(groups_path, family)
    )
    for column, suffix in TERMINAL_EXTEND_CALIBRATION_OUTPUT_SUFFIXES.items():
        output[column] = terminal_extend_calibration_output_path(
            groups_path,
            family,
            suffix,
        )
    output["next_terminal_extend_calibration_compare_variant_plan_args"] = (
        terminal_extend_calibration_compare_variant_plan_args(groups_path, family)
    )
    output["next_terminal_extend_calibration_strict_delta_out"] = (
        terminal_extend_calibration_strict_delta_output(groups_path, family)
    )
    for branch in TERMINAL_EXTEND_CALIBRATION_REPLAY_BRANCHES:
        output[f"next_terminal_extend_calibration_{branch}_strict_delta_out"] = (
            terminal_extend_calibration_branch_strict_delta_output(
                groups_path,
                family,
                branch,
            )
        )
    output["next_terminal_extend_calibration_strict_delta_filter_args"] = (
        terminal_extend_calibration_strict_delta_filter_args(groups_path, family)
    )
    output["next_terminal_extend_calibration_replay_panel_args"] = (
        terminal_extend_calibration_replay_panel_args(groups_path, family)
    )
    for branch in TERMINAL_EXTEND_CALIBRATION_REPLAY_BRANCHES:
        output[f"next_terminal_extend_calibration_{branch}_replay_panel_args"] = (
            terminal_extend_calibration_branch_replay_panel_args(
                groups_path,
                family,
                branch,
            )
        )


def terminal_extend_calibration_output_path(
    groups_path: Path | None,
    family: str,
    suffix: str,
) -> str:
    prefix = terminal_extend_calibration_output_prefix_value(groups_path, family)
    if not prefix:
        return ""
    return f"{prefix}{suffix}"


def terminal_extend_calibration_compare_variant_plan_args(
    groups_path: Path | None,
    family: str,
) -> str:
    prefix = terminal_extend_calibration_output_prefix_value(groups_path, family)
    if not prefix:
        return ""
    return shlex.join(
        [
            "--compare-variant-plan",
            f"{prefix}.candidate.variant_plan.tsv",
            "--compare-variant-plan",
            f"{prefix}.replacement.variant_plan.tsv",
            "--compare-variant-plan",
            f"{prefix}.guard.variant_plan.tsv",
        ]
    )


def terminal_extend_calibration_strict_delta_output(
    groups_path: Path | None,
    family: str,
) -> str:
    if not groups_path or family != "extend":
        return ""
    return f"{terminal_extend_calibration_output_prefix(groups_path)}.strict_delta.tsv"


def terminal_extend_calibration_strict_delta_filter_args(
    groups_path: Path | None,
    family: str,
) -> str:
    if not groups_path or family != "extend":
        return ""
    prefix = terminal_extend_calibration_output_prefix(groups_path)
    return shlex.join(
        [
            "--summary-filter-groups",
            f"{prefix}.candidate.rank1.tsv",
            "--summary-filter-groups",
            f"{prefix}.replacement.rank1.tsv",
            "--summary-filter-groups",
            f"{prefix}.guard.recommendations.tsv",
            "--summary-filter-group-next-stage",
            "read_terminal_candidate_recommendations",
        ]
    )


def terminal_extend_calibration_branch_strict_delta_output(
    groups_path: Path | None,
    family: str,
    branch: str,
) -> str:
    prefix = terminal_extend_calibration_output_prefix_value(groups_path, family)
    if not prefix:
        return ""
    strict_delta_suffix = TERMINAL_EXTEND_CALIBRATION_REPLAY_BRANCHES[branch][4]
    return f"{prefix}{strict_delta_suffix}"


def terminal_extend_calibration_replay_panel_args(
    groups_path: Path | None,
    family: str,
) -> str:
    prefix = terminal_extend_calibration_output_prefix_value(groups_path, family)
    if not prefix:
        return ""
    return shlex.join(
        [
            "--compare-variant",
            "default",
            "",
            "--compare-variant-plan",
            f"{prefix}.candidate.variant_plan.tsv",
            "--compare-variant-plan",
            f"{prefix}.replacement.variant_plan.tsv",
            "--compare-variant-plan",
            f"{prefix}.guard.variant_plan.tsv",
            "--read-terminal-candidate-recommendations-recommendation-out",
            f"{prefix}.candidate.rank1.tsv",
            "--read-terminal-applied-replacement-signals-recommendation-out",
            f"{prefix}.replacement.rank1.tsv",
            "--read-terminal-guard-effects-recommendation-out",
            f"{prefix}.guard.recommendations.tsv",
            "--variant-delta-filter-to-read-terminal-extend-calibration-recommendations",
            "--variant-delta-out",
            f"{prefix}.strict_delta.tsv",
        ]
    )


def terminal_extend_calibration_branch_replay_panel_args(
    groups_path: Path | None,
    family: str,
    branch: str,
) -> str:
    prefix = terminal_extend_calibration_output_prefix_value(groups_path, family)
    if not prefix:
        return ""
    (
        variant_plan_suffix,
        recommendation_option,
        recommendation_suffix,
        strict_delta_filter_option,
        strict_delta_suffix,
    ) = TERMINAL_EXTEND_CALIBRATION_REPLAY_BRANCHES[branch]
    return shlex.join(
        [
            "--compare-variant",
            "default",
            "",
            "--compare-variant-plan",
            f"{prefix}{variant_plan_suffix}",
            recommendation_option,
            f"{prefix}{recommendation_suffix}",
            strict_delta_filter_option,
            "--variant-delta-out",
            f"{prefix}{strict_delta_suffix}",
        ]
    )


def post_prefix_graft_variant_plan_output(
    groups_path: Path | None,
    row: dict[str, str],
    args: argparse.Namespace,
) -> str:
    if not groups_path or row.get("completion_family", "") != "extend":
        return ""
    if not args.post_prefix_graft_base_compare_arg.strip():
        return ""
    return f"{groups_path.with_suffix('')}.post_prefix_graft.variant_plan.tsv"


def post_prefix_graft_strict_delta_output(
    groups_path: Path | None,
    row: dict[str, str],
    args: argparse.Namespace,
) -> str:
    if not post_prefix_graft_variant_plan_output(groups_path, row, args):
        return ""
    return f"{groups_path.with_suffix('')}.post_prefix_graft.strict_delta.tsv"


def post_prefix_graft_compare_variant(
    groups_path: Path | None,
    row: dict[str, str],
    args: argparse.Namespace,
) -> str:
    if not post_prefix_graft_variant_plan_output(groups_path, row, args):
        return ""
    base = (
        args.post_prefix_graft_compare_variant
        or post_prefix_graft_default_compare_variant(args)
    )
    group = safe_label(row.get("group", ""))
    if not group:
        return base
    return safe_label(f"{base}_{group}")


def post_prefix_graft_default_compare_variant(args: argparse.Namespace) -> str:
    return safe_label(
        "postprefix"
        f"_a{args.post_prefix_graft_min_anchor_bases}"
        f"_add{args.post_prefix_graft_min_added_bases}"
        f"_max{args.post_prefix_graft_max_patches}"
        f"_r{args.post_prefix_graft_min_replaced_sources}"
        f"_c{args.post_prefix_graft_min_contained_records}"
    )


def post_prefix_graft_variant_plan_panel_args(
    groups_path: Path | None,
    row: dict[str, str],
    args: argparse.Namespace,
) -> str:
    output = post_prefix_graft_variant_plan_output(groups_path, row, args)
    if not groups_path or not output:
        return ""
    tokens = [
        "--partial-completion-plan-summary-recommendation-in",
        str(groups_path),
        POST_PREFIX_GRAFT_VARIANT_PLAN_OPTION,
        output,
        POST_PREFIX_GRAFT_BASE_COMPARE_ARG_OPTION,
        args.post_prefix_graft_base_compare_arg,
    ]
    if args.post_prefix_graft_compare_variant:
        tokens.extend(
            [
                "--post-prefix-graft-compare-variant",
                args.post_prefix_graft_compare_variant,
            ]
        )
    tokens.extend(
        [
            "--post-prefix-graft-min-anchor-bases",
            str(args.post_prefix_graft_min_anchor_bases),
            "--post-prefix-graft-min-added-bases",
            str(args.post_prefix_graft_min_added_bases),
            "--post-prefix-graft-max-patches",
            str(args.post_prefix_graft_max_patches),
            "--post-prefix-graft-min-replaced-sources",
            str(args.post_prefix_graft_min_replaced_sources),
            "--post-prefix-graft-min-contained-records",
            str(args.post_prefix_graft_min_contained_records),
            POST_PREFIX_GRAFT_FILTER_OPTION,
            POST_PREFIX_GRAFT_REQUIRE_RECOMMENDATION_OPTION,
        ]
    )
    if args.post_prefix_graft_no_default_required_report_sum:
        tokens.append("--post-prefix-graft-no-default-required-report-sum")
    for value in args.post_prefix_graft_required_report_sum:
        tokens.extend(["--post-prefix-graft-required-report-sum", value])
    for value in args.post_prefix_graft_required_eval_sum_delta:
        tokens.extend(["--post-prefix-graft-required-eval-sum-delta", value])
    for value in args.post_prefix_graft_candidate_delta_gate:
        tokens.extend(["--post-prefix-graft-candidate-delta-gate", value])
    for value in args.post_prefix_graft_required_summary_sum_delta:
        tokens.extend(["--post-prefix-graft-required-summary-sum-delta", value])
    return shlex.join(tokens)


def post_prefix_graft_replay_panel_args(
    groups_path: Path | None,
    row: dict[str, str],
    args: argparse.Namespace,
) -> str:
    variant_plan_out = post_prefix_graft_variant_plan_output(groups_path, row, args)
    strict_delta_out = post_prefix_graft_strict_delta_output(groups_path, row, args)
    compare_variant = post_prefix_graft_compare_variant(groups_path, row, args)
    if not variant_plan_out or not strict_delta_out or not compare_variant:
        return ""
    return shlex.join(
        [
            "--compare-variant",
            "default",
            "",
            "--compare-variant-plan",
            variant_plan_out,
            "--variant-delta-new",
            compare_variant,
            "--variant-delta-summary-filter-groups",
            variant_plan_out,
            "--variant-delta-summary-filter-group-next-stage",
            "read_terminal_candidate_recommendations",
            "--variant-delta-require-summary-filter-group-candidate-delta-gates",
            "--variant-delta-out",
            strict_delta_out,
        ]
    )


def safe_label(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_")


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
    return base / path


def first_nonempty(rows: list[dict[str, str]], field: str) -> str:
    for row in rows:
        value = row.get(field, "")
        if value:
            return value
    return ""


def default_required_eval_sum_delta(family: str) -> str:
    if family in PARTIAL_RESCUE_FAMILIES:
        return DEFAULT_PARTIAL_RESCUE_EVAL_SUM_DELTA
    return ""


def default_summary_sum_delta(backlog_metric: str) -> str:
    if backlog_metric:
        return f"{backlog_metric}<=-1"
    return ""


def followup_hint(family: str) -> tuple[str, str, str, str]:
    return FOLLOWUP_HINTS.get(family, ("", "", "", ""))


def replay_phase(family: str) -> tuple[str, str]:
    return REPLAY_PHASES.get(family, ("", ""))


def applied_diagnostic_filter_options(family: str) -> tuple[str, str]:
    if family != "extend":
        return "", ""
    return (
        EXTEND_APPLIED_REPLACEMENT_FILTER_OPTION,
        EXTEND_GUARD_EFFECT_FILTER_OPTION,
    )


def joined_required_values(rows: list[dict[str, str]], field: str) -> str:
    values: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for value in split_required_values(row.get(field, "")):
            if value in seen:
                continue
            seen.add(value)
            values.append(value)
    return ";".join(values)


def append_required_values(existing: str, additions: list[str]) -> str:
    values: list[str] = []
    seen: set[str] = set()
    for source in [existing, *additions]:
        for value in split_required_values(source):
            if value in seen:
                continue
            seen.add(value)
            values.append(value)
    return ";".join(values)


def recommendation_required_eval_sum_deltas(args: argparse.Namespace) -> list[str]:
    values = list(args.recommendation_required_eval_sum_delta)
    improvement = args.recommendation_min_full_recovery_coverage_gap_improvement
    if improvement is not None:
        values.append(f"{FULL_RECOVERY_COVERAGE_GAP_METRIC}<={format_number(-improvement)}")
    return values


def split_required_values(value: str) -> list[str]:
    return [part.strip() for part in value.split(";") if part.strip()]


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
    return BASE_FIELDS + sorted({key for row in rows for key in row if key not in BASE_FIELDS})


def per_run_fieldnames(rows: list[dict[str, str]]) -> list[str]:
    preferred = [
        "_summary_label",
        "_summary_path",
        "_opportunity_plan_path",
        "_run_key",
        "completion_family",
        "completion_bucket",
        "primary_completion_action",
        "missing_side",
    ] + SUM_FIELDS + MEAN_FIELDS + [
        "backlog_metric",
        "required_eval_sum_delta",
        "candidate_delta_gate",
        "required_summary_sum_delta",
        "suggested_next_step",
    ]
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


def format_optional_ratio(numerator: float, denominator: float) -> str:
    if denominator == 0:
        return ""
    return format_number(numerator / denominator)


def format_number(value: float) -> str:
    if math.isclose(value, round(value), rel_tol=0.0, abs_tol=1e-12):
        return str(int(round(value)))
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
