#!/usr/bin/env python3
"""Summarize compare-variant panel rows against a baseline variant."""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from collections.abc import Iterable
from pathlib import Path

if __package__:
    from . import mintx_metrics
else:
    import mintx_metrics


IDENTITY_COLUMNS = [
    "_summary_path",
    "panel_id",
    "sample_id",
    "provider",
    "division",
    "species",
    "scenario",
    "positional_bias",
    "degradation_strength",
    "seed",
    "scientific_name",
    "accession",
    "truth",
    "left",
    "right",
    "replicate",
]

PREFERRED_QUALITY_METRICS = [
    "eval_full_interval_or_truth_contained_recall",
    "eval_path_full_recall",
    "eval_fragment_weighted_full_interval_or_truth_contained_recall",
    "eval_expression_weighted_full_interval_or_truth_contained_recall",
    "eval_full_transcript_recall",
    "eval_full_transcript_kmer_recall",
    "remap_overall_alignment_rate",
]

PREFERRED_METRICS = [
    "eval_full_interval_or_truth_contained_recall",
    "eval_full_transcript_recall",
    "eval_interval_covered_recall",
    "eval_interval_covered_25_recall",
    "eval_interval_covered_50_recall",
    "eval_interval_covered_75_recall",
    "eval_full_transcript_kmer_recall",
    "eval_partial_interval_recall",
    "eval_interval_covered_transcripts",
    "eval_interval_covered_25_transcripts",
    "eval_interval_covered_50_transcripts",
    "eval_interval_covered_75_transcripts",
    "eval_partial_interval_transcripts",
    "eval_mean_transcript_coverage",
    "eval_mean_transcript_kmer_coverage",
    "eval_full_interval_or_truth_contained_coverage_gap",
    "eval_full_interval_or_truth_contained_conversion_rate",
    "eval_full_transcript_kmer_coverage_gap",
    "eval_full_transcript_kmer_conversion_rate",
    "eval_fragment_weighted_full_interval_or_truth_contained_recall",
    "eval_fragment_weighted_full_transcript_kmer_recall",
    "eval_expression_weighted_full_interval_or_truth_contained_recall",
    "eval_expression_weighted_full_transcript_kmer_recall",
    "eval_path_exact_recall",
    "eval_path_full_recall",
    "eval_path_full_record_fraction",
    "eval_path_isoform_inflation",
    "eval_path_chimeric_rate",
    "eval_kmer_multi_gene_record_fraction",
    "eval_kmer_multi_copy_group_record_fraction",
    "eval_kmer_chimeric_candidate_record_fraction",
    "eval_gene_full_recall",
    "eval_duplicate_group_all_full_recall",
    "eval_copy_specific_kmer_recall",
    "eval_kmer_recall",
    "eval_kmer_precision",
    "eval_uncontained_truth_kmer_supported_contigs",
    "eval_uncontained_truth_kmer_supported_fraction",
    "eval_uncontained_novel_kmer_contigs",
    "eval_uncontained_novel_kmer_fraction",
    "eval_uncontained_contigs",
    "eval_record_inflation",
    "seconds",
    "peak_rss_bytes",
    "tool_output_bytes",
    "assembly_records",
    "assembly_bases",
    "assembly_nonredundant_records",
    "assembly_nonredundant_bases",
    "remap_overall_alignment_rate",
    "remap_per_assembly_mbase",
    "remap_per_nonredundant_mbase",
    "assembly_mbase_per_remap",
    "assembly_nonredundant_mbase_per_remap",
]

RATIO_METRICS = {
    "seconds",
    "peak_rss_bytes",
    "tool_output_bytes",
    "assembly_records",
    "assembly_bases",
    "assembly_nonredundant_records",
    "assembly_nonredundant_bases",
    "assembly_mbase_per_remap",
    "assembly_nonredundant_mbase_per_remap",
}

BASE_FIELDS = [
    "tool",
    "compare_variant",
    "baseline_variant",
    "selection_rank",
    "recommended",
    "selection_status",
    "selection_reason",
    "selection_metric",
    "selection_metric_direction",
    "selection_min_delta",
    "selection_metric_mean_delta",
    "selection_metric_improvement",
    "quality_metric",
    "groups",
    "expected_baseline_groups",
    "ok_groups",
    "failed_groups",
    "paired_groups",
    "missing_baseline_groups",
    "missing_variant_groups",
    "passes_thresholds",
    "required_report_sums",
    "required_report_sums_pass",
    "failed_report_sum_requirements",
    "source_paths",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        action="append",
        required=True,
        help=(
            "panel_summary.tsv or real_read_summary.tsv. Repeat for multiple files. "
            "Each physical file counts once, using its first supplied path."
        ),
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--baseline-variant",
        default="default",
        help="compare_variant label used as the baseline for deltas and ratios",
    )
    parser.add_argument(
        "--quality-metric",
        default="auto",
        help="primary metric for --max-quality-loss; 'auto' uses the first available recall/remap metric",
    )
    parser.add_argument("--precision-metric", default="eval_kmer_precision")
    parser.add_argument("--uncontained-metric", default="eval_uncontained_contigs")
    parser.add_argument(
        "--selection-metric",
        default="",
        help=(
            "optional metric used to rank passing non-baseline variants by mean delta "
            "before speed/RSS; unprefixed eval metrics resolve to eval_KEY"
        ),
    )
    parser.add_argument(
        "--selection-metric-direction",
        choices=["max", "min"],
        default="max",
        help="whether larger or smaller mean deltas are preferred for --selection-metric",
    )
    parser.add_argument(
        "--min-selection-delta",
        type=float,
        default=None,
        help=(
            "optional minimum improvement for the selected mean delta before a "
            "non-baseline variant can pass; for direction=min the improvement "
            "is the negated mean delta"
        ),
    )
    parser.add_argument("--max-quality-loss", type=float, default=0.0)
    parser.add_argument("--max-precision-loss", type=float, default=0.0)
    parser.add_argument("--max-uncontained-delta", type=float, default=0.0)
    parser.add_argument(
        "--max-seconds-ratio",
        type=float,
        default=0.0,
        help="optional cap for mean seconds/baseline seconds; 0 disables",
    )
    parser.add_argument(
        "--max-rss-ratio",
        type=float,
        default=0.0,
        help="optional cap for mean RSS/baseline RSS; 0 disables",
    )
    parser.add_argument(
        "--metric",
        action="append",
        default=[],
        help="additional numeric metric column to summarize; may be repeated",
    )
    parser.add_argument(
        "--require-report-sum",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help=(
            "require a candidate variant's report metric sum to reach VALUE; "
            "unprefixed names resolve to report_KEY"
        ),
    )
    parser.add_argument(
        "--variant-require-report-sum",
        action="append",
        default=[],
        metavar="VARIANT:KEY>=VALUE",
        help=(
            "require a report metric sum only for the named compare_variant; "
            "unprefixed names resolve to report_KEY"
        ),
    )
    parser.add_argument(
        "--include-all-numeric",
        action="store_true",
        help="summarize every numeric column, not only preferred metrics plus --metric",
    )
    parser.add_argument(
        "--allow-incomplete-variants",
        action="store_true",
        help=(
            "Allow non-baseline variants to pass even when they are absent from "
            "some ok baseline groups."
        ),
    )
    args = parser.parse_args()

    rows = read_inputs(args.summary)
    if not rows:
        raise SystemExit("no input rows")
    args.required_report_sums = resolve_report_sum_requirements(
        rows,
        parse_minimum_sum_requirements(args.require_report_sum),
        option_name="--require-report-sum",
    )
    args.variant_required_report_sums = resolve_variant_report_sum_requirements(
        rows,
        parse_variant_minimum_sum_requirements(args.variant_require_report_sum),
    )
    args.selection_metric = resolve_metric_argument(
        rows,
        args.selection_metric,
        "--selection-metric",
    )
    if args.min_selection_delta is not None and not args.selection_metric:
        raise SystemExit("--min-selection-delta requires --selection-metric")
    metrics = select_metrics(
        rows,
        [
            *args.metric,
            *[metric for metric, _ in args.required_report_sums],
            *[
                metric
                for requirements in args.variant_required_report_sums.values()
                for metric, _ in requirements
            ],
            *([args.selection_metric] if args.selection_metric else []),
        ],
        args.include_all_numeric,
    )
    quality_metric = select_quality_metric(metrics, args.quality_metric)
    summary_rows = summarize_variants(rows, metrics, quality_metric, args)
    conflict = mintx_metrics.output_conflict(args.out, map(Path, args.summary))
    if conflict:
        raise SystemExit(conflict)
    try:
        mintx_metrics.check_output_path("--out", args.out)
        write_tsv(args.out, summary_rows, metrics)
    except (OSError, RuntimeError) as exc:
        raise SystemExit(f"--out {args.out}: {exc}") from None
    print(args.out)
    return 0


def read_inputs(paths: Iterable[str | Path]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    seen: set[tuple[int, int]] = set()
    for source in paths:
        try:
            info = Path(source).stat()
        except OSError as exc:
            raise SystemExit(f"{source}: {exc.strerror or exc}") from exc
        identity = (info.st_dev, info.st_ino)
        if identity in seen:
            continue
        seen.add(identity)
        headers, records = mintx_metrics.read_wide_tsv(source)
        if "_summary_path" in headers:
            raise SystemExit(f"{source}: reserved header '_summary_path'")
        for row in records:
            row["_summary_path"] = str(source)
        rows.extend(records)
    return rows


def select_metrics(
    rows: list[dict[str, str]],
    extra_metrics: list[str],
    include_all_numeric: bool,
) -> list[str]:
    available = {key for row in rows for key, value in row.items() if parse_float(value) is not None}
    if include_all_numeric:
        preferred = [metric for metric in PREFERRED_METRICS if metric_available(rows, metric)]
        remainder = sorted(available - set(preferred))
        return preferred + remainder
    requested = PREFERRED_METRICS + extra_metrics
    seen: set[str] = set()
    selected: list[str] = []
    for metric in requested:
        if metric in seen:
            continue
        seen.add(metric)
        if metric in extra_metrics or metric_available(rows, metric):
            selected.append(metric)
    return selected


def select_quality_metric(metrics: list[str], requested: str) -> str:
    if requested != "auto":
        return requested
    metric_set = set(metrics)
    for metric in PREFERRED_QUALITY_METRICS:
        if metric in metric_set:
            return metric
    return ""


def parse_minimum_sum_requirements(
    items: list[str],
    *,
    option_name: str = "--require-report-sum",
) -> list[tuple[str, float]]:
    parsed: list[tuple[str, float]] = []
    for item in items:
        if ">=" not in item:
            raise SystemExit(f"expected KEY>=VALUE for {option_name}, got {item!r}")
        key, value_text = item.split(">=", 1)
        if not key:
            raise SystemExit(f"empty key in {option_name} {item!r}")
        try:
            value = float(value_text)
        except ValueError as exc:
            raise SystemExit(f"invalid numeric value in {option_name} {item!r}") from exc
        if not math.isfinite(value):
            raise SystemExit(f"non-finite value in {option_name} {item!r}")
        parsed.append((key, value))
    return parsed


def parse_variant_minimum_sum_requirements(
    items: list[str],
) -> dict[str, list[tuple[str, float]]]:
    parsed: dict[str, list[tuple[str, float]]] = {}
    for item in items:
        if ":" not in item:
            raise SystemExit(
                f"expected VARIANT:KEY>=VALUE for --variant-require-report-sum, got {item!r}"
            )
        variant, requirement = item.split(":", 1)
        variant = variant.strip()
        if not variant:
            raise SystemExit(f"empty variant in --variant-require-report-sum {item!r}")
        parsed.setdefault(variant, []).extend(
            parse_minimum_sum_requirements(
                [requirement],
                option_name="--variant-require-report-sum",
            )
        )
    return parsed


def resolve_report_sum_requirements(
    rows: list[dict[str, str]],
    requirements: list[tuple[str, float]],
    *,
    option_name: str,
) -> list[tuple[str, float]]:
    headers = {key for row in rows for key in row}
    resolved: list[tuple[str, float]] = []
    for key, value in requirements:
        candidates = [key]
        if not key.startswith("report_"):
            candidates.append(f"report_{key}")
        for candidate in candidates:
            if candidate in headers:
                resolved.append((candidate, value))
                break
        else:
            raise SystemExit(
                f"report metric column not found for {option_name} {key!r}; "
                f"tried {', '.join(candidates)}"
            )
    return resolved


def resolve_variant_report_sum_requirements(
    rows: list[dict[str, str]],
    requirements: dict[str, list[tuple[str, float]]],
) -> dict[str, list[tuple[str, float]]]:
    return {
        variant: resolve_report_sum_requirements(
            rows,
            variant_requirements,
            option_name="--variant-require-report-sum",
        )
        for variant, variant_requirements in requirements.items()
    }


def resolve_metric_argument(rows: list[dict[str, str]], key: str, option_name: str) -> str:
    if not key:
        return ""
    headers = {header for row in rows for header in row}
    candidates = [key]
    if not key.startswith(("eval_", "report_", "remap_")) and key not in {
        "seconds",
        "peak_rss_bytes",
        "tool_output_bytes",
    }:
        candidates.append(f"eval_{key}")
    for candidate in candidates:
        if candidate in headers or metric_available(rows, candidate):
            return candidate
    raise SystemExit(
        f"metric column not found for {option_name} {key!r}; "
        f"tried {', '.join(candidates)}"
    )


def summarize_variants(
    rows: list[dict[str, str]],
    metrics: list[str],
    quality_metric: str,
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    group_rows = collapse_input_groups(rows, metrics)
    baseline = {
        (group["tool"], group["_identity_key"]): group
        for group in group_rows
        if group["compare_variant"] == args.baseline_variant
    }
    expected_baseline_keys_by_tool: dict[str, set[tuple[str, ...]]] = {}
    for group in group_rows:
        if group["compare_variant"] == args.baseline_variant and group.get("status") == "ok":
            expected_baseline_keys_by_tool.setdefault(str(group["tool"]), set()).add(
                group["_identity_key"]
            )
    by_tool_variant: dict[tuple[str, str], list[dict[str, object]]] = {}
    for group in group_rows:
        by_tool_variant.setdefault((group["tool"], group["compare_variant"]), []).append(group)

    out_rows = [
        summarize_tool_variant(
            tool,
            variant,
            groups,
            baseline,
            expected_baseline_keys_by_tool.get(tool, set()),
            metrics,
            quality_metric,
            args,
        )
        for (tool, variant), groups in by_tool_variant.items()
    ]
    out_rows = sorted(out_rows, key=lambda row: rank_key(row, args))
    annotate_selection(out_rows, quality_metric, args)
    return out_rows


def collapse_input_groups(rows: list[dict[str, str]], metrics: list[str]) -> list[dict[str, object]]:
    present_identity_columns = [column for column in IDENTITY_COLUMNS if any(column in row for row in rows)]
    grouped: dict[tuple[str, str, tuple[str, ...]], list[dict[str, str]]] = {}
    for row in rows:
        tool = row.get("tool", "")
        if not tool:
            continue
        variant = row.get("compare_variant") or "default"
        identity = tuple(row.get(column, "") for column in present_identity_columns)
        grouped.setdefault((tool, variant, identity), []).append(row)

    collapsed: list[dict[str, object]] = []
    for (tool, variant, identity), group_rows in grouped.items():
        statuses = [row.get("status", "") for row in group_rows]
        collapsed_group: dict[str, object] = {
            "tool": tool,
            "compare_variant": variant,
            "_identity_key": identity,
            "status": "ok" if statuses and all(status == "ok" for status in statuses) else "failed",
            "_source_paths": sorted({row.get("_summary_path", "") for row in group_rows if row.get("_summary_path")}),
        }
        for metric in metrics:
            metric_values = values(group_rows, metric)
            if metric_values:
                collapsed_group[metric] = statistics.mean(metric_values)
        collapsed.append(collapsed_group)
    return collapsed


def summarize_tool_variant(
    tool: str,
    variant: str,
    groups: list[dict[str, object]],
    baseline: dict[tuple[str, tuple[str, ...]], dict[str, object]],
    expected_baseline_keys: set[tuple[str, ...]],
    metrics: list[str],
    quality_metric: str,
    args: argparse.Namespace,
) -> dict[str, str]:
    ok_groups = [group for group in groups if group.get("status") == "ok"]
    paired = [
        (group, baseline_group)
        for group in ok_groups
        if (baseline_group := baseline.get((tool, group["_identity_key"]))) is not None
        and baseline_group.get("status") == "ok"
    ]
    missing_baseline_groups = len(ok_groups) - len(paired)
    variant_keys = {group["_identity_key"] for group in groups}
    missing_variant_groups = len(expected_baseline_keys - variant_keys)
    row: dict[str, str] = {
        "tool": tool,
        "compare_variant": variant,
        "baseline_variant": args.baseline_variant,
        "selection_metric": args.selection_metric,
        "selection_metric_direction": args.selection_metric_direction if args.selection_metric else "",
        "selection_min_delta": (
            "" if args.min_selection_delta is None else format_number(args.min_selection_delta)
        ),
        "quality_metric": quality_metric,
        "groups": str(len(groups)),
        "expected_baseline_groups": str(len(expected_baseline_keys)),
        "ok_groups": str(len(ok_groups)),
        "failed_groups": str(len(groups) - len(ok_groups)),
        "paired_groups": str(len(paired)),
        "missing_baseline_groups": str(missing_baseline_groups),
        "missing_variant_groups": str(missing_variant_groups),
        "source_paths": ",".join(sorted({path for group in groups for path in group.get("_source_paths", [])})),
    }
    for metric in metrics:
        add_metric_summary(row, metric, ok_groups, paired)
    add_selection_metric_summary(row, args)
    add_required_report_sums(
        row,
        ok_groups,
        report_sum_requirements_for_variant(args, variant),
        is_baseline=variant == args.baseline_variant,
    )
    row["passes_thresholds"] = str(passes_thresholds(row, quality_metric, args)).lower()
    return row


def report_sum_requirements_for_variant(
    args: argparse.Namespace,
    variant: str,
) -> list[tuple[str, float]]:
    requirements = [
        *args.required_report_sums,
        *args.variant_required_report_sums.get(variant, []),
    ]
    out: list[tuple[str, float]] = []
    seen: set[tuple[str, float]] = set()
    for metric, minimum in requirements:
        key = (metric, minimum)
        if key in seen:
            continue
        seen.add(key)
        out.append(key)
    return out


def add_metric_summary(
    row: dict[str, str],
    metric: str,
    groups: list[dict[str, object]],
    paired: list[tuple[dict[str, object], dict[str, object]]],
) -> None:
    absolute = object_values(groups, metric)
    deltas = [
        float(group[metric]) - float(baseline_group[metric])
        for group, baseline_group in paired
        if metric in group and metric in baseline_group
    ]
    ratios = [
        float(group[metric]) / float(baseline_group[metric])
        for group, baseline_group in paired
        if metric in group and metric in baseline_group and float(baseline_group[metric]) != 0.0
    ]
    add_stats(row, f"mean_{metric}", f"min_{metric}", f"max_{metric}", absolute)
    add_stats(row, f"mean_delta_{metric}", f"min_delta_{metric}", f"max_delta_{metric}", deltas)
    if metric in RATIO_METRICS:
        add_stats(row, f"mean_ratio_{metric}", f"min_ratio_{metric}", f"max_ratio_{metric}", ratios)


def passes_thresholds(row: dict[str, str], quality_metric: str, args: argparse.Namespace) -> bool:
    if row["ok_groups"] == "0" or row["failed_groups"] != "0" or row["missing_baseline_groups"] != "0":
        return False
    if not args.allow_incomplete_variants and row.get("missing_variant_groups", "0") != "0":
        return False
    if int(row["paired_groups"]) == 0:
        return False
    if quality_metric:
        quality_delta = parse_float(row.get(f"min_delta_{quality_metric}"))
        if quality_delta is None or quality_delta < -args.max_quality_loss:
            return False
    precision_delta = parse_float(row.get(f"min_delta_{args.precision_metric}"))
    if args.precision_metric and precision_delta is not None and precision_delta < -args.max_precision_loss:
        return False
    uncontained_delta = parse_float(row.get(f"max_delta_{args.uncontained_metric}"))
    if args.uncontained_metric and uncontained_delta is not None and uncontained_delta > args.max_uncontained_delta:
        return False
    seconds_ratio = parse_float(row.get("mean_ratio_seconds"))
    if args.max_seconds_ratio > 0.0 and seconds_ratio is not None and seconds_ratio > args.max_seconds_ratio:
        return False
    rss_ratio = parse_float(row.get("mean_ratio_peak_rss_bytes"))
    if args.max_rss_ratio > 0.0 and rss_ratio is not None and rss_ratio > args.max_rss_ratio:
        return False
    if selection_metric_delta_below_minimum(row, args):
        return False
    if row.get("required_report_sums_pass") == "false":
        return False
    return True


def annotate_selection(
    rows: list[dict[str, str]],
    quality_metric: str,
    args: argparse.Namespace,
) -> None:
    recommended_by_tool: set[str] = set()
    rank_by_tool: dict[str, int] = {}
    for row in rows:
        tool = row.get("tool", "")
        if row.get("compare_variant") == row.get("baseline_variant"):
            row["selection_rank"] = ""
            row["recommended"] = "false"
            row["selection_status"] = "baseline_reference"
            row["selection_reason"] = "baseline_variant_reference"
            continue

        rank = rank_by_tool.get(tool, 1)
        row["selection_rank"] = str(rank)
        rank_by_tool[tool] = rank + 1
        reasons = threshold_reasons(row, quality_metric, args)
        if reasons:
            row["recommended"] = "false"
            row["selection_status"] = "rejected"
            row["selection_reason"] = ",".join(reasons)
            continue

        if tool not in recommended_by_tool:
            row["recommended"] = "true"
            row["selection_status"] = "recommended"
            row["selection_reason"] = "first_passing_nonbaseline_by_rank"
            recommended_by_tool.add(tool)
        else:
            row["recommended"] = "false"
            row["selection_status"] = "passing_candidate"
            row["selection_reason"] = "passes_thresholds"


def threshold_reasons(
    row: dict[str, str],
    quality_metric: str,
    args: argparse.Namespace,
) -> list[str]:
    reasons: list[str] = []
    if row.get("ok_groups") == "0":
        reasons.append("no_ok_groups")
    if row.get("failed_groups") != "0":
        reasons.append("failed_groups")
    if row.get("missing_baseline_groups") != "0":
        reasons.append("missing_baseline_groups")
    if not args.allow_incomplete_variants and row.get("missing_variant_groups") != "0":
        reasons.append("missing_variant_groups")
    paired_groups = parse_float(row.get("paired_groups"))
    if paired_groups is not None and paired_groups == 0:
        reasons.append("no_paired_baseline_groups")
    if quality_metric and below(row, f"min_delta_{quality_metric}", -args.max_quality_loss):
        reasons.append("quality_loss")
    if args.precision_metric and below(
        row,
        f"min_delta_{args.precision_metric}",
        -args.max_precision_loss,
    ):
        reasons.append("precision_loss")
    if args.uncontained_metric and above(
        row,
        f"max_delta_{args.uncontained_metric}",
        args.max_uncontained_delta,
    ):
        reasons.append("uncontained_increase")
    if args.max_seconds_ratio > 0.0 and above(
        row,
        "mean_ratio_seconds",
        args.max_seconds_ratio,
    ):
        reasons.append("seconds_ratio")
    if args.max_rss_ratio > 0.0 and above(
        row,
        "mean_ratio_peak_rss_bytes",
        args.max_rss_ratio,
    ):
        reasons.append("rss_ratio")
    if selection_metric_delta_below_minimum(row, args):
        reasons.append("selection_metric_delta")
    if row.get("required_report_sums_pass") == "false":
        reasons.append("report_sum_requirement")
    if row.get("passes_thresholds") == "false" and not reasons:
        reasons.append("threshold_failed")
    return reasons


def add_required_report_sums(
    row: dict[str, str],
    groups: list[dict[str, object]],
    requirements: list[tuple[str, float]],
    *,
    is_baseline: bool,
) -> None:
    if not requirements:
        row["required_report_sums"] = ""
        row["required_report_sums_pass"] = ""
        row["failed_report_sum_requirements"] = ""
        return
    summaries: list[str] = []
    failed: list[str] = []
    for metric, minimum in requirements:
        total = sum(object_values(groups, metric))
        summaries.append(f"{metric}={format_number(total)}>={format_number(minimum)}")
        if total < minimum:
            failed.append(f"{metric}>={format_number(minimum)}")
    row["required_report_sums"] = ";".join(summaries)
    row["required_report_sums_pass"] = "true" if is_baseline or not failed else "false"
    row["failed_report_sum_requirements"] = "" if is_baseline else ",".join(failed)


def below(row: dict[str, str], field: str, threshold: float) -> bool:
    value = parse_float(row.get(field))
    return value is not None and value < threshold


def above(row: dict[str, str], field: str, threshold: float) -> bool:
    value = parse_float(row.get(field))
    return value is not None and value > threshold


def add_selection_metric_summary(row: dict[str, str], args: argparse.Namespace) -> None:
    if not args.selection_metric:
        row["selection_metric_mean_delta"] = ""
        row["selection_metric_improvement"] = ""
        return
    delta = selection_metric_delta(row, args)
    if delta is None:
        row["selection_metric_mean_delta"] = ""
        row["selection_metric_improvement"] = ""
        return
    row["selection_metric_mean_delta"] = format_number(delta)
    row["selection_metric_improvement"] = format_number(selection_metric_improvement(delta, args))


def selection_metric_delta_below_minimum(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    if (
        args.min_selection_delta is None
        or not args.selection_metric
        or row["compare_variant"] == row["baseline_variant"]
    ):
        return False
    delta = selection_metric_delta(row, args)
    if delta is None:
        return True
    return selection_metric_improvement(delta, args) < args.min_selection_delta


def selection_metric_delta(row: dict[str, str], args: argparse.Namespace) -> float | None:
    return parse_float(row.get(f"mean_delta_{args.selection_metric}"))


def selection_metric_improvement(delta: float, args: argparse.Namespace) -> float:
    return delta if args.selection_metric_direction == "max" else -delta


def rank_key(row: dict[str, str], args: argparse.Namespace) -> tuple[int, str, int, float, float, str]:
    passes_rank = 0 if row["passes_thresholds"] == "true" else 1
    baseline_rank = 0 if row["compare_variant"] == row["baseline_variant"] else 1
    selection_delta = selection_metric_sort_value(row, args)
    seconds_ratio = parse_float(row.get("mean_ratio_seconds"))
    return (
        passes_rank,
        row["tool"],
        baseline_rank,
        selection_delta,
        seconds_ratio if seconds_ratio is not None else float("inf"),
        row["compare_variant"],
    )


def selection_metric_sort_value(row: dict[str, str], args: argparse.Namespace) -> float:
    if not args.selection_metric or row["compare_variant"] == row["baseline_variant"]:
        return 0.0
    value = parse_float(row.get(f"mean_delta_{args.selection_metric}"))
    if value is None:
        return float("inf")
    return -value if args.selection_metric_direction == "max" else value


def add_stats(
    row: dict[str, str],
    mean_key: str,
    min_key: str,
    max_key: str,
    items: list[float],
) -> None:
    row[mean_key] = format_number(statistics.mean(items)) if items else ""
    row[min_key] = format_number(min(items)) if items else ""
    row[max_key] = format_number(max(items)) if items else ""


def object_values(groups: list[dict[str, object]], metric: str) -> list[float]:
    return [float(group[metric]) for group in groups if metric in group]


def values(rows: list[dict[str, str]], key: str) -> list[float]:
    parsed = [metric_value(row, key) for row in rows]
    return [value for value in parsed if value is not None]


def metric_available(rows: list[dict[str, str]], metric: str) -> bool:
    return any(metric_value(row, metric) is not None for row in rows)


def metric_value(row: dict[str, str], metric: str) -> float | None:
    derived = derived_metric_value(row, metric)
    if derived is not None:
        return derived
    return parse_float(row.get(metric))


def derived_metric_value(row: dict[str, str], metric: str) -> float | None:
    if metric == "eval_full_interval_or_truth_contained_coverage_gap":
        return metric_gap(
            row,
            "eval_mean_transcript_coverage",
            "eval_full_interval_or_truth_contained_recall",
        )
    if metric == "eval_full_interval_or_truth_contained_conversion_rate":
        return metric_ratio(
            row,
            "eval_full_interval_or_truth_contained_recall",
            "eval_mean_transcript_coverage",
        )
    if metric == "eval_full_transcript_kmer_coverage_gap":
        return metric_gap(
            row,
            "eval_mean_transcript_kmer_coverage",
            "eval_full_transcript_kmer_recall",
        )
    if metric == "eval_full_transcript_kmer_conversion_rate":
        return metric_ratio(
            row,
            "eval_full_transcript_kmer_recall",
            "eval_mean_transcript_kmer_coverage",
        )
    return None


def metric_gap(row: dict[str, str], coverage_metric: str, full_metric: str) -> float | None:
    coverage = parse_float(row.get(coverage_metric))
    full = parse_float(row.get(full_metric))
    if coverage is None or full is None:
        return None
    return coverage - full


def metric_ratio(row: dict[str, str], numerator_metric: str, denominator_metric: str) -> float | None:
    numerator = parse_float(row.get(numerator_metric))
    denominator = parse_float(row.get(denominator_metric))
    if numerator is None or denominator is None or denominator <= 0.0:
        return None
    return numerator / denominator


def parse_float(value: object | None) -> float | None:
    if value in (None, ""):
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def format_number(value: float) -> str:
    return f"{value:.12g}"


def write_tsv(path: Path, rows: list[dict[str, str]], metrics: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = BASE_FIELDS + metric_fields(metrics)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def metric_fields(metrics: list[str]) -> list[str]:
    fields: list[str] = []
    for metric in metrics:
        fields.extend(
            [
                f"mean_{metric}",
                f"min_{metric}",
                f"max_{metric}",
                f"mean_delta_{metric}",
                f"min_delta_{metric}",
                f"max_delta_{metric}",
            ]
        )
        if metric in RATIO_METRICS:
            fields.extend(
                [
                    f"mean_ratio_{metric}",
                    f"min_ratio_{metric}",
                    f"max_ratio_{metric}",
                ]
            )
    return fields


if __name__ == "__main__":
    raise SystemExit(main())
