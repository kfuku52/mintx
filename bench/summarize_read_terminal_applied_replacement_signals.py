#!/usr/bin/env python3
"""Aggregate read-terminal applied replacement/equivalence signal summaries."""

from __future__ import annotations

import argparse
import csv
import shlex
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


COUNT_FIELDS = [
    "final_step_rows",
    "truth_evaluated",
    "truth_supported",
    "truth_contained",
    "contains_truth",
    "truth_uncontained",
    "truth_uncontained_truth_kmer_supported",
    "truth_uncontained_novel",
    "missing_truth_left",
    "missing_truth_right",
    "missing_truth_both",
    "missing_truth_none",
    "sequence_after_contains_same_component_rows",
    "sequence_after_contained_by_same_component_rows",
]

MEAN_FIELDS = [
    ("terminal_truth_gap_median", "terminal_truth_gap_median_mean"),
    ("same_component_records_median", "same_component_records_median_mean"),
    (
        "source_max_same_component_shared_fraction_median",
        "source_max_same_component_shared_fraction_median_mean",
    ),
    (
        "sequence_after_max_same_component_shared_fraction_median",
        "sequence_after_max_same_component_shared_fraction_median_mean",
    ),
    (
        "sequence_after_max_same_component_shared_fraction_increase_median",
        "sequence_after_max_same_component_shared_fraction_increase_median_mean",
    ),
    (
        "sequence_after_terminal_same_component_shared_fraction_median",
        "sequence_after_terminal_same_component_shared_fraction_median_mean",
    ),
    (
        "extension_same_component_shared_fraction_median",
        "extension_same_component_shared_fraction_median_mean",
    ),
    ("source_bridge_support_sum_median", "source_bridge_support_sum_median_mean"),
    ("source_mean_cov_median", "source_mean_cov_median_mean"),
    ("extension_bases_median", "extension_bases_median_mean"),
    ("sequence_after_bases_median", "sequence_after_bases_median_mean"),
]

DERIVED_FIELDS = [
    "truth_supported_rate",
    "truth_contained_rate",
    "contains_truth_rate",
    "truth_uncontained_rate",
    "truth_uncontained_novel_rate",
]

BASE_FIELDS = [
    "group",
    "signal",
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
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
    "summary_filter_args",
    "summary_filter_group_paths",
    "summary_filter_group_next_stage",
    "runs",
    "input_rows",
    "source_paths",
]

OUTPUT_FIELDS = (
    BASE_FIELDS
    + COUNT_FIELDS
    + DERIVED_FIELDS
    + [target for _source, target in MEAN_FIELDS]
)

VARIANT_PLAN_FIELDS = [
    "group",
    "recommended",
    "signal",
    "compare_variant",
    "compare_variant_arg",
    "summary_filter_args",
    "summary_filter_group_paths",
    "summary_filter_group_next_stage",
    "compare_arg",
    "panel_arg",
    "required_report_sum",
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "runs",
    "contains_truth",
    "truth_supported",
    "truth_contained",
    "truth_uncontained",
    "truth_uncontained_novel",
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
        help="compare summary.tsv, panel_summary.tsv, real_read_summary.tsv, or LABEL=PATH; may be repeated",
    )
    parser.add_argument(
        "--replacement-summary",
        action="append",
        default=[],
        help="direct read-terminal applied replacement summary TSV, or LABEL=PATH; may be repeated",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--per-run-out",
        type=Path,
        help="optional normalized per-run replacement signal rows used in the aggregate",
    )
    parser.add_argument(
        "--recommendation-out",
        type=Path,
        help="optional one-row-per-group rank-1 replacement signal recommendation TSV",
    )
    parser.add_argument(
        "--variant-plan-out",
        type=Path,
        help="optional runner-ready compare-variant plan from rank-1 replacement signal recommendations",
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
        "--signal",
        action="append",
        default=[],
        help="replacement/equivalence signal to keep; may be repeated",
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
        "--require-recommendation",
        action="store_true",
        help="return non-zero if any aggregate group lacks a passing replacement signal",
    )
    parser.add_argument("--min-runs", type=float, default=1.0)
    parser.add_argument("--min-input-rows", type=float, default=0.0)
    parser.add_argument("--min-final-step-rows", type=float, default=1.0)
    parser.add_argument("--min-truth-evaluated", type=float, default=1.0)
    parser.add_argument("--min-truth-supported", type=float, default=0.0)
    parser.add_argument("--min-truth-contained", type=float, default=0.0)
    parser.add_argument("--min-contains-truth", type=float, default=1.0)
    parser.add_argument("--min-truth-supported-rate", type=float)
    parser.add_argument("--min-contains-truth-rate", type=float)
    parser.add_argument("--max-truth-uncontained", type=float)
    parser.add_argument("--max-truth-uncontained-rate", type=float)
    parser.add_argument("--max-truth-uncontained-novel", type=float, default=0.0)
    args = parser.parse_args()
    args._summary_filter_groups = read_summary_filter_groups(
        args.summary_filter_groups,
        args.summary_filter_group_next_stage,
    )

    rows, skipped = collect_rows(args)
    if args.signal:
        keep = set(args.signal)
        rows = [row for row in rows if row.get("signal", "") in keep]
    if args.per_run_out:
        write_tsv(args.per_run_out, rows, per_run_fieldnames(rows))

    aggregate_rows = aggregate_replacement_signals(rows, args)
    write_tsv(args.out, aggregate_rows, OUTPUT_FIELDS)

    recommendation_rows = rank_one_recommendations(aggregate_rows, rows, args)
    if args.recommendation_out:
        write_tsv(args.recommendation_out, recommendation_rows, OUTPUT_FIELDS)
    if args.variant_plan_out:
        write_tsv(
            args.variant_plan_out,
            variant_plan_rows(recommendation_rows),
            VARIANT_PLAN_FIELDS,
        )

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
    for spec in args.replacement_summary:
        label, replacement_path = parse_input_spec(spec)
        direct_rows, direct_skipped = rows_from_replacement_summary(
            label=label,
            replacement_path=replacement_path,
            summary_row={},
            summary_path=replacement_path,
            run_key=f"replacement:{label}:{replacement_path}",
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
        replacement_raw = summary_row.get("read_terminal_applied_summary_replacement", "")
        if not replacement_raw:
            skipped.append(f"{summary_path}:{idx}: missing replacement summary path")
            continue
        replacement_path = resolve_path(replacement_raw, summary_path.parent)
        replacement_rows, replacement_skipped = rows_from_replacement_summary(
            label=label,
            replacement_path=replacement_path,
            summary_row=summary_row,
            summary_path=summary_path,
            run_key=f"summary:{label}:{summary_path}:{idx}",
        )
        rows.extend(replacement_rows)
        skipped.extend(replacement_skipped)
    return rows, skipped


def rows_from_replacement_summary(
    *,
    label: str,
    replacement_path: Path,
    summary_row: dict[str, str],
    summary_path: Path,
    run_key: str,
) -> tuple[list[dict[str, str]], list[str]]:
    if not replacement_path.exists():
        return [], [f"missing read-terminal applied replacement summary: {replacement_path}"]
    rows = []
    for replacement_row in read_tsv(replacement_path):
        row = dict(replacement_row)
        row["_summary_label"] = label
        row["_summary_path"] = str(summary_path)
        row["_replacement_summary_path"] = str(replacement_path)
        row["_run_key"] = run_key
        for key, value in summary_row.items():
            row[f"_summary_{key}"] = value
        rows.append(row)
    return rows, []


def aggregate_replacement_signals(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    groups: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        signal = row.get("signal", "")
        if not signal:
            continue
        groups[(group_key(row, args.group_by, args.group_column), signal)].append(row)

    out = [
        summarize_group(group, signal, group_rows, args)
        for (group, signal), group_rows in groups.items()
    ]
    out.sort(key=aggregate_sort_key)
    annotate_ranks(out)
    out.sort(key=aggregate_sort_key)
    return out


def summarize_group(
    group: str,
    signal: str,
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    totals = {field: sum_float(rows, field) for field in COUNT_FIELDS}
    run_keys = {row.get("_run_key", "") for row in rows}
    run_keys.discard("")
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
        "signal": signal,
        "recommended": "false",
        "recommendation_rank": "",
        "recommendation_status": "rejected",
        "recommendation_reason": "",
        "recommendation_score": "",
        "compare_arg": compare_arg(signal),
        "panel_arg": compare_arg(signal),
        "required_report_sum": combine_required_values(
            filter_required_report_sum,
            replacement_required_report_sum(signal),
        ),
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
        "runs": str(len(run_keys)),
        "input_rows": str(len(rows)),
        "source_paths": ";".join(
            sorted(
                {
                    row.get("_replacement_summary_path", "")
                    for row in rows
                    if row.get("_replacement_summary_path", "")
                }
            )
        ),
    }
    for field in COUNT_FIELDS:
        result[field] = format_number(totals[field])
    add_derived_fields(result, totals)
    add_mean_fields(result, rows)
    status, reasons = recommendation_status(result, args)
    result["recommendation_score"] = format_number(recommendation_score(result))
    if signal == "all_final":
        result["recommendation_status"] = "baseline_signal"
        result["recommendation_reason"] = "non_specific_signal"
    elif status == "candidate":
        result["recommendation_status"] = "passing_candidate"
        result["recommendation_reason"] = "aggregate_passes_replacement_signal_constraints"
    else:
        result["recommendation_status"] = "rejected"
        result["recommendation_reason"] = ";".join(reasons) or "no_passing_signal"
    return result


def add_derived_fields(result: dict[str, str], totals: dict[str, float]) -> None:
    result["truth_supported_rate"] = format_optional_ratio(
        totals["truth_supported"],
        totals["truth_evaluated"],
    )
    result["truth_contained_rate"] = format_optional_ratio(
        totals["truth_contained"],
        totals["truth_evaluated"],
    )
    result["contains_truth_rate"] = format_optional_ratio(
        totals["contains_truth"],
        totals["truth_evaluated"],
    )
    result["truth_uncontained_rate"] = format_optional_ratio(
        totals["truth_uncontained"],
        totals["truth_evaluated"],
    )
    result["truth_uncontained_novel_rate"] = format_optional_ratio(
        totals["truth_uncontained_novel"],
        totals["truth_uncontained"],
    )


def add_mean_fields(result: dict[str, str], rows: list[dict[str, str]]) -> None:
    for source, target in MEAN_FIELDS:
        result[target] = format_optional_float(mean_float(rows, source))


def recommendation_status(
    row: dict[str, str],
    args: argparse.Namespace,
) -> tuple[str, list[str]]:
    reasons = []
    minimums = [
        ("runs", args.min_runs, "runs_below_min"),
        ("input_rows", args.min_input_rows, "input_rows_below_min"),
        ("final_step_rows", args.min_final_step_rows, "final_step_rows_below_min"),
        ("truth_evaluated", args.min_truth_evaluated, "truth_evaluated_below_min"),
        ("truth_supported", args.min_truth_supported, "truth_supported_below_min"),
        ("truth_contained", args.min_truth_contained, "truth_contained_below_min"),
        ("contains_truth", args.min_contains_truth, "contains_truth_below_min"),
    ]
    for field, minimum, reason in minimums:
        if parse_float(row.get(field, "")) < minimum:
            reasons.append(reason)
    if (
        args.min_truth_supported_rate is not None
        and parse_float(row.get("truth_supported_rate", "")) < args.min_truth_supported_rate
    ):
        reasons.append("truth_supported_rate_below_min")
    if (
        args.min_contains_truth_rate is not None
        and parse_float(row.get("contains_truth_rate", "")) < args.min_contains_truth_rate
    ):
        reasons.append("contains_truth_rate_below_min")
    if (
        args.max_truth_uncontained is not None
        and parse_float(row.get("truth_uncontained", "")) > args.max_truth_uncontained
    ):
        reasons.append("truth_uncontained_above_max")
    if (
        args.max_truth_uncontained_rate is not None
        and parse_float(row.get("truth_uncontained_rate", ""))
        > args.max_truth_uncontained_rate
    ):
        reasons.append("truth_uncontained_rate_above_max")
    if (
        args.max_truth_uncontained_novel is not None
        and parse_float(row.get("truth_uncontained_novel", ""))
        > args.max_truth_uncontained_novel
    ):
        reasons.append("truth_uncontained_novel_above_max")
    if reasons:
        return "rejected", reasons
    return "candidate", ["passes_constraints"]


def annotate_ranks(rows: list[dict[str, str]]) -> None:
    by_group: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_group[row["group"]].append(row)
    for group_rows in by_group.values():
        candidates = [
            row
            for row in group_rows
            if row.get("recommendation_status") == "passing_candidate"
        ]
        candidates.sort(key=rank_sort_key)
        for rank, row in enumerate(candidates, start=1):
            row["recommendation_rank"] = str(rank)
            if rank == 1:
                row["recommended"] = "true"
                row["recommendation_status"] = "recommended"
                row["recommendation_reason"] = "rank_1_aggregate_replacement_signal"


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
            output.append(empty_recommendation_row(group, aggregate_rows))
        else:
            output.append(recommendation_output_row(row))
    return output


def recommendation_output_row(row: dict[str, str]) -> dict[str, str]:
    output = {field: row.get(field, "") for field in OUTPUT_FIELDS}
    recommended = row.get("recommended") == "true" and bool(row.get("signal", ""))
    if recommended:
        compare_variant = replacement_variant_label(
            row.get("group", ""),
            row.get("signal", ""),
        )
        compare_arg_value = row.get("compare_arg", "")
        output["compare_variant"] = compare_variant
        output["compare_variant_arg"] = compare_variant_arg(
            compare_variant,
            compare_arg_value,
        )
    return output


def empty_recommendation_row(
    group: str,
    rows: list[dict[str, str]],
) -> dict[str, str]:
    source_paths = sorted(
        {
            row.get("source_paths", "")
            for row in rows
            if row.get("group") == group and row.get("source_paths", "")
        }
    )
    summary_filter_paths = combine_required_values(
        *(
            row.get("summary_filter_group_paths", "")
            for row in rows
            if row.get("group") == group
        )
    )
    row = {field: "" for field in OUTPUT_FIELDS}
    row.update(
        {
            "group": group,
            "recommended": "false",
            "recommendation_status": "no_recommendation",
            "recommendation_reason": "no_passing_replacement_signal",
            "summary_filter_args": summary_filter_args(group),
            "summary_filter_group_paths": summary_filter_paths,
            "source_paths": ";".join(source_paths),
        }
    )
    return row


def variant_plan_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [variant_plan_output_row(row) for row in rows]


def variant_plan_output_row(row: dict[str, str]) -> dict[str, str]:
    recommended = row.get("recommended") == "true" and bool(row.get("signal", ""))
    compare_arg_value = row.get("compare_arg", "") if recommended else ""
    compare_variant = (
        replacement_variant_label(row.get("group", ""), row.get("signal", ""))
        if recommended
        else ""
    )
    return {
        "group": row.get("group", ""),
        "recommended": row.get("recommended", ""),
        "signal": row.get("signal", ""),
        "compare_variant": compare_variant,
        "compare_variant_arg": compare_variant_arg(compare_variant, compare_arg_value),
        "summary_filter_args": row.get("summary_filter_args", ""),
        "summary_filter_group_paths": row.get("summary_filter_group_paths", ""),
        "summary_filter_group_next_stage": row.get(
            "summary_filter_group_next_stage",
            "",
        ),
        "compare_arg": compare_arg_value,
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
        "contains_truth": row.get("contains_truth", ""),
        "truth_supported": row.get("truth_supported", ""),
        "truth_contained": row.get("truth_contained", ""),
        "truth_uncontained": row.get("truth_uncontained", ""),
        "truth_uncontained_novel": row.get("truth_uncontained_novel", ""),
    }


def aggregate_sort_key(row: dict[str, str]) -> tuple[str, str]:
    return (row.get("group", ""), row.get("signal", ""))


def rank_sort_key(row: dict[str, str]) -> tuple[float, float, float, str]:
    return (
        -recommendation_score(row),
        parse_float_default(row.get("terminal_truth_gap_median_mean", ""), 1e18),
        parse_float(row.get("truth_uncontained", "")),
        row.get("signal", ""),
    )


def recommendation_score(row: dict[str, str]) -> float:
    return (
        parse_float(row.get("contains_truth", "")) * 20.0
        + parse_float(row.get("truth_contained", "")) * 8.0
        + parse_float(row.get("truth_supported", "")) * 4.0
        + parse_float(row.get("truth_supported_rate", ""))
        + parse_float(row.get("contains_truth_rate", "")) * 2.0
        - parse_float(row.get("truth_uncontained", "")) * 6.0
        - parse_float(row.get("truth_uncontained_truth_kmer_supported", "")) * 3.0
        - parse_float(row.get("truth_uncontained_novel", "")) * 30.0
    )


def compare_arg(signal: str) -> str:
    if not signal:
        return ""
    return shlex.join(
        [
            "--mintx-component-read-terminal-applied-summary-replacement-signal",
            signal,
        ]
    )


def replacement_required_report_sum(signal: str) -> str:
    if not signal:
        return ""
    return "read_terminal_applied_summary_replacement_final_step_rows>=1"


def replacement_variant_label(group: str, signal: str) -> str:
    parts = ["rtreplace"]
    if group and group != "all":
        parts.append(safe_label(group))
    if signal:
        parts.append(safe_label(signal))
    return "_".join(parts)


def compare_variant_arg(compare_variant: str, compare_arg_value: str) -> str:
    if not compare_variant or not compare_arg_value:
        return ""
    return (
        f"--compare-variant {shlex.quote(compare_variant)} "
        f"{shlex.quote(compare_arg_value)}"
    )


def safe_label(text: str) -> str:
    label = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in text.strip())
    label = label.strip("._-")
    return label or "all"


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


def split_group_items(group: str) -> list[str]:
    if "," in group:
        return [item for item in group.split(",") if item]
    return [item for item in group.split("|") if item]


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
        "_replacement_summary_path",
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


def parse_float_default(value: str, default: float) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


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
