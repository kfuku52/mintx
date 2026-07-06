#!/usr/bin/env python3
"""Aggregate Swiss-Prot replay recommendations across compare summaries."""

from __future__ import annotations

import argparse
import csv
import re
import shlex
import sys
from collections import defaultdict
from pathlib import Path


COUNT_FIELDS = [
    "truth_supported_total",
    "truth_supported_kept",
    "truth_uncontained_total",
    "truth_uncontained_dropped",
    "truth_uncontained_truth_kmer_supported_dropped",
]

HANDOFF_FIELDS = [
    "next_strict_delta_filter_args",
    "next_replay_strict_delta_out",
    "next_replay_panel_args",
]

NEXT_REPLAY_WORKLIST_FIELDS = [
    "group",
    "recommended",
    "compare_variant",
    "required_report_sum",
    "replay_rank_profile",
    "replay_rank_priority",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_score",
    "next_replay_args_in",
    "next_replay_group_arg",
    "next_replay_rank_profile_arg",
    "next_replay_max_rank_priority_arg",
    "next_replay_strict_delta_out",
    "next_replay_audit_out",
    "next_replay_runner_args",
    "next_replay_panel_args",
]

NEXT_REPLAY_WORKLIST_BULKY_FIELDS = {
    "next_replay_panel_args",
}

OUTPUT_FIELDS = [
    "group",
    "recommended",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "compare_variant",
    "compare_variant_arg",
    "compare_arg",
    "panel_arg",
    "required_report_sum",
    "replay_rank_profile",
    "replay_rank_priority",
    "filter_expression",
    "field",
    "direction",
    "threshold",
    "runs",
    "input_rows",
    "source_paths",
    *COUNT_FIELDS,
    "truth_supported_recall",
    "truth_uncontained_drop_rate",
    *HANDOFF_FIELDS,
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        action="append",
        default=[],
        help="compare summary TSV, or LABEL=PATH; may be repeated",
    )
    parser.add_argument(
        "--recommendation",
        action="append",
        default=[],
        help="direct Swiss-Prot candidate recommendation TSV, or LABEL=PATH",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--recommendation-out", type=Path)
    parser.add_argument("--variant-plan-out", type=Path)
    parser.add_argument("--tool", default="mintx")
    parser.add_argument(
        "--require-calibration-status",
        default="ok",
        help="required swissprot_candidate_calibration_status; empty disables",
    )
    parser.add_argument(
        "--group-by",
        choices=["all", "summary_label", "columns"],
        default="all",
    )
    parser.add_argument("--group-column", action="append", default=[])
    parser.add_argument("--min-runs", type=float, default=1.0)
    parser.add_argument("--min-input-rows", type=float, default=1.0)
    parser.add_argument("--min-truth-supported-total", type=float, default=0.0)
    parser.add_argument("--min-truth-supported-recall", type=float, default=0.0)
    parser.add_argument("--min-truth-uncontained-dropped", type=float, default=0.0)
    parser.add_argument("--min-truth-uncontained-drop-rate", type=float, default=0.0)
    parser.add_argument(
        "--next-replay-baseline-variant",
        default="default",
        help="baseline compare_variant label used in emitted next_replay_panel_args",
    )
    parser.add_argument(
        "--next-replay-strict-delta-out",
        type=Path,
        help=(
            "strict-delta output path used in emitted next_replay_panel_args; "
            "defaults beside --variant-plan-out or --recommendation-out"
        ),
    )
    parser.add_argument(
        "--next-replay-worklist-out",
        type=Path,
        help=(
            "optional TSV with one ready-to-run run_real_panel.py args-in recipe "
            "per recommended group"
        ),
    )
    parser.add_argument(
        "--next-replay-worklist-omit-panel-args",
        action="store_true",
        help=(
            "omit bulky next_replay_panel_args from --next-replay-worklist-out; "
            "direct run_real_panel.py worklist consumption uses next_replay_args_in"
        ),
    )
    parser.add_argument("--require-recommendation", action="store_true")
    args = parser.parse_args()

    rows, skipped = collect_rows(args)
    aggregate_rows = aggregate_recommendations(rows, args)
    add_handoff_fields(aggregate_rows, args)
    write_tsv(args.out, aggregate_rows, OUTPUT_FIELDS)
    recommendation_rows = rank_one_recommendations(aggregate_rows, rows, args)
    add_handoff_fields(recommendation_rows, args)
    if args.recommendation_out:
        write_tsv(args.recommendation_out, recommendation_rows, OUTPUT_FIELDS)
    if args.variant_plan_out:
        write_tsv(args.variant_plan_out, variant_plan_rows(recommendation_rows), OUTPUT_FIELDS)
    if args.next_replay_worklist_out:
        if not args.recommendation_out or not args.variant_plan_out:
            print(
                "--next-replay-worklist-out requires --recommendation-out "
                "and --variant-plan-out",
                file=sys.stderr,
            )
            return 1
        write_tsv(
            args.next_replay_worklist_out,
            next_replay_worklist_rows(recommendation_rows, args),
            next_replay_worklist_fields(args),
        )

    missing = [row for row in recommendation_rows if row.get("recommended") != "true"]
    for message in skipped:
        print(message, file=sys.stderr)
    for row in missing:
        if args.require_recommendation:
            group = row.get("group", "") or "<empty>"
            reason = row.get("recommendation_reason", "") or "no_recommendation"
            print(f"{group}: {reason}", file=sys.stderr)
    if missing and args.require_recommendation:
        return 1
    return 0


def collect_rows(args: argparse.Namespace) -> tuple[list[dict[str, str]], list[str]]:
    rows: list[dict[str, str]] = []
    skipped: list[str] = []
    for spec in args.summary:
        label, path = parse_input_spec(spec)
        summary_rows, summary_skipped = rows_from_summary(label, path, args)
        rows.extend(summary_rows)
        skipped.extend(summary_skipped)
    for spec in args.recommendation:
        label, path = parse_input_spec(spec)
        recommendation_rows, recommendation_skipped = rows_from_recommendation(
            label,
            path,
            {},
            path,
            f"recommendation:{label}:{path}",
        )
        rows.extend(recommendation_rows)
        skipped.extend(recommendation_skipped)
    return rows, skipped


def rows_from_summary(
    label: str,
    summary_path: Path,
    args: argparse.Namespace,
) -> tuple[list[dict[str, str]], list[str]]:
    if not summary_path.exists():
        return [], [f"missing summary: {summary_path}"]
    rows: list[dict[str, str]] = []
    skipped: list[str] = []
    for index, summary_row in enumerate(read_tsv(summary_path), start=1):
        if args.tool and summary_row.get("tool", "") != args.tool:
            continue
        status = summary_row.get("swissprot_candidate_calibration_status", "")
        if args.require_calibration_status and status != args.require_calibration_status:
            skipped.append(
                f"{summary_path}:{index}: skipped calibration status {status or '<empty>'}"
            )
            continue
        row = recommendation_from_summary(label, summary_path, summary_row, index)
        rows.append(row)
    return rows, skipped


def recommendation_from_summary(
    label: str,
    summary_path: Path,
    summary_row: dict[str, str],
    index: int,
) -> dict[str, str]:
    prefix = "swissprot_candidate_calibration_recommended_"
    row = {
        "recommended": summary_row.get("swissprot_candidate_calibration_recommended", ""),
        "field": summary_row.get(prefix + "field", ""),
        "direction": summary_row.get(prefix + "direction", ""),
        "threshold": summary_row.get(prefix + "threshold", ""),
        "filter_expression": summary_row.get(prefix + "filter_expression", ""),
        "compare_variant": summary_row.get(prefix + "compare_variant", ""),
        "compare_variant_arg": summary_row.get(prefix + "compare_variant_arg", ""),
        "compare_arg": summary_row.get(prefix + "compare_arg", ""),
        "panel_arg": summary_row.get(prefix + "panel_arg", ""),
        "truth_supported_total": summary_row.get(prefix + "truth_supported_total", ""),
        "truth_supported_kept": summary_row.get(prefix + "truth_supported_kept", ""),
        "truth_supported_recall": summary_row.get(prefix + "truth_supported_recall", ""),
        "truth_uncontained_total": summary_row.get(prefix + "truth_uncontained_total", ""),
        "truth_uncontained_dropped": summary_row.get(
            prefix + "truth_uncontained_dropped",
            "",
        ),
        "truth_uncontained_drop_rate": summary_row.get(
            prefix + "truth_uncontained_drop_rate",
            "",
        ),
        "truth_uncontained_truth_kmer_supported_dropped": summary_row.get(
            prefix + "truth_uncontained_truth_kmer_supported_dropped",
            "",
        ),
        "_summary_label": label,
        "_summary_path": str(summary_path),
        "_recommendation_path": str(summary_path),
        "_run_key": f"summary:{label}:{summary_path}:{index}",
    }
    for key, value in summary_row.items():
        row[f"_summary_{key}"] = value
    return row


def rows_from_recommendation(
    label: str,
    recommendation_path: Path,
    summary_row: dict[str, str],
    summary_path: Path,
    run_key: str,
) -> tuple[list[dict[str, str]], list[str]]:
    if not recommendation_path.exists():
        return [], [f"missing Swiss-Prot recommendation: {recommendation_path}"]
    rows: list[dict[str, str]] = []
    for row in read_tsv(recommendation_path):
        out = dict(row)
        out["_summary_label"] = label
        out["_summary_path"] = str(summary_path)
        out["_recommendation_path"] = str(recommendation_path)
        out["_run_key"] = run_key
        for key, value in summary_row.items():
            out[f"_summary_{key}"] = value
        rows.append(out)
    return rows, []


def aggregate_recommendations(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    groups: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        if row.get("recommended") != "true":
            continue
        compare_arg = row.get("compare_arg", "")
        if not compare_arg:
            continue
        groups[(group_key(row, args.group_by, args.group_column), compare_arg)].append(row)

    out = [
        summarize_group(group, compare_arg, group_rows, args)
        for (group, compare_arg), group_rows in groups.items()
    ]
    out.sort(key=aggregate_sort_key)
    annotate_ranks(out)
    out.sort(key=aggregate_sort_key)
    return out


def summarize_group(
    group: str,
    compare_arg: str,
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    totals = {field: sum_float(rows, field) for field in COUNT_FIELDS}
    compare_variant = first_nonempty(rows, "compare_variant")
    if not compare_variant:
        compare_variant = swissprot_replay_variant_label(group, rows)
    result = {
        "group": group,
        "recommended": "false",
        "recommendation_rank": "",
        "recommendation_status": "passing_candidate",
        "recommendation_reason": "aggregate_swissprot_replay_gate",
        "recommendation_score": format_number(recommendation_score(totals)),
        "compare_variant": compare_variant,
        "compare_variant_arg": compare_variant_arg(compare_variant, compare_arg),
        "compare_arg": compare_arg,
        "panel_arg": compare_arg,
        "required_report_sum": replay_required_report_sum(compare_arg),
        "replay_rank_profile": replay_rank_profile(compare_variant, compare_arg),
        "replay_rank_priority": str(replay_rank_priority(compare_variant, compare_arg)),
        "filter_expression": first_nonempty(rows, "filter_expression"),
        "field": first_nonempty(rows, "field"),
        "direction": first_nonempty(rows, "direction"),
        "threshold": first_nonempty(rows, "threshold"),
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


def replay_required_report_sum(compare_arg: str) -> str:
    if not compare_arg:
        return ""
    if compare_arg_has_flag(compare_arg, "--mintx-swissprot-candidate-replay-as-assembly"):
        return "swissprot_candidate_replay_materialized_selected_records>=1"
    return "swissprot_candidate_replay_selected_records>=1"


def compare_arg_has_flag(compare_arg: str, flag: str) -> bool:
    try:
        tokens = shlex.split(compare_arg)
    except ValueError:
        tokens = compare_arg.split()
    return flag in tokens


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
                row["recommendation_reason"] = "rank_1_swissprot_replay_gate"


def rank_one_recommendations(
    aggregate_rows: list[dict[str, str]],
    source_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    by_group = {row["group"]: row for row in aggregate_rows if row.get("recommended") == "true"}
    groups = sorted({group_key(row, args.group_by, args.group_column) for row in source_rows})
    if not groups and aggregate_rows:
        groups = sorted({row["group"] for row in aggregate_rows})
    out: list[dict[str, str]] = []
    for group in groups:
        row = by_group.get(group)
        if row is None:
            out.append(empty_recommendation_row(group, source_rows))
        else:
            out.append({field: row.get(field, "") for field in OUTPUT_FIELDS})
    return out


def empty_recommendation_row(
    group: str,
    rows: list[dict[str, str]],
) -> dict[str, str]:
    return {
        field: ""
        for field in OUTPUT_FIELDS
    } | {
        "group": group,
        "recommended": "false",
        "recommendation_status": "no_recommendation",
        "recommendation_reason": "no_replayable_swissprot_gate",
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


def variant_plan_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    out = []
    for row in rows:
        if row.get("recommended") == "true":
            out.append({field: row.get(field, "") for field in OUTPUT_FIELDS})
        else:
            empty = {field: row.get(field, "") for field in OUTPUT_FIELDS}
            empty["compare_variant"] = ""
            empty["compare_variant_arg"] = ""
            empty["compare_arg"] = ""
            empty["panel_arg"] = ""
            out.append(empty)
    return out


def add_handoff_fields(rows: list[dict[str, str]], args: argparse.Namespace) -> None:
    for row in rows:
        row.update(empty_handoff_fields())
        if row.get("recommended") != "true":
            continue
        row["next_strict_delta_filter_args"] = strict_delta_filter_args(args)
        row["next_replay_strict_delta_out"] = replay_strict_delta_output(args)
        row["next_replay_panel_args"] = replay_panel_args(row, args)


def next_replay_worklist_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    out = []
    for row in rows:
        if row.get("recommended") != "true":
            continue
        group = row.get("group", "")
        compare_variant = row.get("compare_variant", "")
        if not group or not compare_variant:
            continue
        strict_delta_out = next_replay_worklist_path(
            args.next_replay_worklist_out,
            group,
            ".strict_delta.tsv",
        )
        audit_out = next_replay_worklist_path(
            args.next_replay_worklist_out,
            group,
            ".audit.tsv",
        )
        rank_filter_tokens = next_replay_rank_filter_tokens(row)
        runner_args = shlex.join(
            [
                "--swissprot-replay-recommendations-next-replay-args-in",
                str(args.recommendation_out),
                "--swissprot-replay-recommendations-next-replay-group",
                group,
                *rank_filter_tokens,
                "--swissprot-replay-recommendations-next-replay-strict-delta-out",
                str(strict_delta_out),
                "--swissprot-replay-recommendations-next-replay-audit-out",
                str(audit_out),
            ]
        )
        out.append(
            {
                "group": group,
                "recommended": row.get("recommended", ""),
                "compare_variant": compare_variant,
                "required_report_sum": row.get("required_report_sum", ""),
                "replay_rank_profile": row.get("replay_rank_profile", ""),
                "replay_rank_priority": row.get("replay_rank_priority", ""),
                "recommendation_rank": row.get("recommendation_rank", ""),
                "recommendation_status": row.get("recommendation_status", ""),
                "recommendation_score": row.get("recommendation_score", ""),
                "next_replay_args_in": str(args.recommendation_out),
                "next_replay_group_arg": group,
                "next_replay_rank_profile_arg": row.get("replay_rank_profile", ""),
                "next_replay_max_rank_priority_arg": row.get(
                    "replay_rank_priority",
                    "",
                ),
                "next_replay_strict_delta_out": str(strict_delta_out),
                "next_replay_audit_out": str(audit_out),
                "next_replay_runner_args": runner_args,
                "next_replay_panel_args": row.get("next_replay_panel_args", ""),
            }
        )
    out.sort(key=lambda row: (row.get("group", ""), row.get("compare_variant", "")))
    return out


def next_replay_worklist_fields(args: argparse.Namespace) -> list[str]:
    if not args.next_replay_worklist_omit_panel_args:
        return list(NEXT_REPLAY_WORKLIST_FIELDS)
    return [
        field
        for field in NEXT_REPLAY_WORKLIST_FIELDS
        if field not in NEXT_REPLAY_WORKLIST_BULKY_FIELDS
    ]


def next_replay_rank_filter_tokens(row: dict[str, str]) -> list[str]:
    tokens = []
    rank_profile = row.get("replay_rank_profile", "")
    rank_priority = row.get("replay_rank_priority", "")
    if rank_profile:
        tokens.extend(
            [
                "--swissprot-replay-recommendations-next-replay-rank-profile",
                rank_profile,
            ]
        )
    if rank_priority:
        tokens.extend(
            [
                "--swissprot-replay-recommendations-next-replay-max-rank-priority",
                rank_priority,
            ]
        )
    return tokens


def next_replay_worklist_path(worklist_out: Path, group: str, suffix: str) -> Path:
    stem = f"{worklist_out.with_suffix('')}.{safe_label(group)}"
    return Path(f"{stem}{suffix}")


def empty_handoff_fields() -> dict[str, str]:
    return {field: "" for field in HANDOFF_FIELDS}


def strict_delta_filter_args(args: argparse.Namespace) -> str:
    if not args.recommendation_out:
        return ""
    return shlex.join(["--summary-filter-groups", str(args.recommendation_out)])


def replay_strict_delta_output(args: argparse.Namespace) -> str:
    if args.next_replay_strict_delta_out:
        return str(args.next_replay_strict_delta_out)
    if args.variant_plan_out:
        return f"{args.variant_plan_out.with_suffix('')}.strict_delta.tsv"
    if args.recommendation_out:
        return f"{args.recommendation_out.with_suffix('')}.strict_delta.tsv"
    return ""


def replay_panel_args(row: dict[str, str], args: argparse.Namespace) -> str:
    if not args.recommendation_out or not args.variant_plan_out:
        return ""
    compare_variant = row.get("compare_variant", "")
    strict_delta_out = replay_strict_delta_output(args)
    if not compare_variant or not strict_delta_out:
        return ""
    return shlex.join(
        [
            "--compare-variant",
            args.next_replay_baseline_variant,
            "",
            "--compare-variant-plan",
            str(args.variant_plan_out),
            "--variant-delta-new",
            compare_variant,
            "--variant-delta-tool",
            args.tool,
            "--variant-delta-summary-filter-groups",
            str(args.recommendation_out),
            "--variant-delta-summary-filter-group-compare-variant",
            compare_variant,
            "--variant-delta-out",
            strict_delta_out,
        ]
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


def recommendation_score(totals: dict[str, float]) -> float:
    drop_rate = safe_ratio(
        totals.get("truth_uncontained_dropped", 0.0),
        totals.get("truth_uncontained_total", 0.0),
    )
    return (
        totals.get("truth_uncontained_dropped", 0.0)
        + drop_rate
        + totals.get("truth_supported_kept", 0.0) / 1000.0
    )


def aggregate_sort_key(
    row: dict[str, str],
) -> tuple[str, int, int, float, float, float, int, int, str]:
    return (
        row.get("group", ""),
        0 if row.get("recommended") == "true" else 1,
        0 if row.get("recommendation_status") == "passing_candidate" else 1,
        -parse_float(row.get("truth_uncontained_dropped", "")),
        -parse_float(row.get("truth_uncontained_drop_rate", "")),
        -parse_float(row.get("runs", "")),
        parse_int(row.get("replay_rank_priority", "")),
        parse_int(row.get("input_rows", "")),
        row.get("compare_variant", ""),
    )


def rank_sort_key(
    row: dict[str, str],
) -> tuple[int, float, float, float, int, int, str]:
    return (
        0 if row.get("recommendation_status") == "passing_candidate" else 1,
        -parse_float(row.get("truth_uncontained_dropped", "")),
        -parse_float(row.get("truth_uncontained_drop_rate", "")),
        -parse_float(row.get("runs", "")),
        parse_int(row.get("replay_rank_priority", "")),
        parse_int(row.get("input_rows", "")),
        row.get("compare_variant", ""),
    )


def replay_rank_profile(compare_variant: str, compare_arg: str) -> str:
    haystack = f"{compare_variant} {compare_arg}"
    if "full-chase-noisy" in haystack or "degraded-recall-full-chase-noisy" in haystack:
        return "full-chase-noisy"
    if "full-chase" in haystack or "degraded-recall-full-chase" in haystack:
        return "full-chase"
    return "default"


def replay_rank_priority(compare_variant: str, compare_arg: str) -> int:
    return {
        "full-chase-noisy": 0,
        "full-chase": 1,
        "default": 2,
    }[replay_rank_profile(compare_variant, compare_arg)]


def swissprot_replay_variant_label(group: str, rows: list[dict[str, str]]) -> str:
    parts = ["swissprot_replay"]
    if group and group != "all":
        parts.append(safe_label(group))
    field = first_nonempty(rows, "field")
    direction = first_nonempty(rows, "direction")
    threshold = first_nonempty(rows, "threshold")
    if field:
        parts.append(safe_label(field))
    if direction:
        parts.append(direction_label(direction))
    if threshold:
        parts.append(safe_label(threshold))
    return "_".join(parts)


def compare_variant_arg(compare_variant: str, compare_arg: str) -> str:
    if not compare_variant or not compare_arg:
        return ""
    return (
        f"--compare-variant {shlex.quote(compare_variant)} "
        f"{shlex.quote(compare_arg)}"
    )


def direction_label(direction: str) -> str:
    return {
        ">=": "ge",
        "<=": "le",
        ">": "gt",
        "<": "lt",
        "=": "eq",
        "==": "eq",
    }.get(direction, safe_label(direction))


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.stem, path


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def first_nonempty(rows: list[dict[str, str]], field: str) -> str:
    for row in rows:
        value = row.get(field, "")
        if value:
            return value
    return ""


def sum_float(rows: list[dict[str, str]], field: str) -> float:
    return sum(parse_float(row.get(field, "")) for row in rows)


def parse_float(value: str | None) -> float:
    try:
        return float(value or 0)
    except ValueError:
        return 0.0


def parse_int(value: str | None) -> int:
    try:
        return int(float(value or 0))
    except ValueError:
        return 0


def safe_ratio(numerator: float, denominator: float) -> float:
    return numerator / denominator if denominator else 0.0


def format_optional_ratio(numerator: float, denominator: float) -> str:
    if not denominator:
        return ""
    return f"{numerator / denominator:.6f}"


def format_number(value: float) -> str:
    if float(value).is_integer():
        return str(int(value))
    return f"{value:.6f}"


def safe_label(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value or "").strip("._-") or "value"


if __name__ == "__main__":
    raise SystemExit(main())
