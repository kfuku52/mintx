#!/usr/bin/env python3
"""Summarize compare-variant panel rows against a baseline variant."""

from __future__ import annotations

import argparse
import math
import statistics
from collections.abc import Iterable
from pathlib import Path
from typing import Optional

if __package__:
    from . import mintx_metrics
else:
    import mintx_metrics


MetricStats = dict[str, Optional[float]]
RankKey = tuple[int, str, int, float, float, str]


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

# Internal keys in the input rows and collapsed groups.
RESERVED_METRICS = {
    "tool",
    "compare_variant",
    "status",
    "_identity_key",
    "_source_paths",
    "_summary_path",
}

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


def finite_threshold(text: str) -> float:
    value = float(text)
    if not math.isfinite(value):
        raise argparse.ArgumentTypeError(f"expected a finite threshold, got {text!r}")
    return value


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "All thresholds must be finite. Each included candidate group needs a finite "
            "paired delta for the selected quality metric and any minimum selection delta. "
            "Precision and uncontained deltas are optional but must be finite when present. "
            "Positive caps require a finite ratio in each included pair, with finite "
            "measurements and a nonzero baseline. "
            "Report sums require a finite value in every included group and a finite total, "
            "even for a minimum of zero. Baselines are exempt from report and selection minima."
        ),
    )
    parser.add_argument(
        "--summary",
        action="append",
        type=mintx_metrics._file_path_string,
        required=True,
        help=(
            "panel_summary.tsv or real_read_summary.tsv. Repeat for multiple files. "
            "Each file requires a 'tool' header and a nonblank tool in every data row. "
            "Each physical file counts once, using its first supplied path."
        ),
    )
    parser.add_argument("--out", required=True, type=mintx_metrics._file_path)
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
    parser.add_argument("--precision-metric")
    parser.add_argument("--uncontained-metric")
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
        type=finite_threshold,
        default=None,
        help=(
            "optional minimum improvement for the selected mean delta before a "
            "non-baseline variant can pass; for direction=min the improvement "
            "is the negated mean delta"
        ),
    )
    parser.add_argument("--max-quality-loss", type=finite_threshold, default=0.0)
    parser.add_argument("--max-precision-loss", type=finite_threshold, default=0.0)
    parser.add_argument("--max-uncontained-delta", type=finite_threshold, default=0.0)
    parser.add_argument(
        "--max-seconds-ratio",
        type=finite_threshold,
        default=0.0,
        help="cap on mean seconds/baseline seconds (0 disables)",
    )
    parser.add_argument(
        "--max-rss-ratio",
        type=finite_threshold,
        default=0.0,
        help="cap on mean RSS/baseline RSS (0 disables)",
    )
    parser.add_argument(
        "--metric",
        action="append",
        default=[],
        help=(
            "additional numeric column to summarize (repeatable). Group metadata is reserved. "
            "Generated fields must be unique (e.g. seconds and ratio_seconds conflict)."
        ),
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
        help="select all numeric columns except tool, compare_variant, status and internal keys",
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

    preflight, conflict = mintx_metrics.preflight_report(args.out, map(Path, args.summary))
    if conflict:
        raise SystemExit(conflict)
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
    extra_metrics = [
        *args.metric,
        *[metric for metric, _ in args.required_report_sums],
        *[
            metric
            for requirements in args.variant_required_report_sums.values()
            for metric, _ in requirements
        ],
        *([args.selection_metric] if args.selection_metric else []),
    ]
    metrics = select_metrics(rows, extra_metrics, args.include_all_numeric)
    quality_metric = select_quality_metric(metrics, args.quality_metric)
    # Explicit gates can read summary fields even when auto-selection found no values.
    gates = [quality_metric, args.precision_metric, args.uncontained_metric]
    validate_metric_names([*metrics, *extra_metrics, *(name for name in gates if name)])
    # Only validate default metrics when they were selected.
    if args.precision_metric is None:
        args.precision_metric = "eval_kmer_precision"
    if args.uncontained_metric is None:
        args.uncontained_metric = "eval_uncontained_contigs"
    summary_rows = summarize_variants(rows, metrics, quality_metric, args)
    write_tsv(args.out, summary_rows, metrics, preflight=preflight)
    mintx_metrics.print_output_path(args.out)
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
        if "tool" not in headers:
            raise SystemExit(f"{source}: missing required header 'tool'")
        for ordinal, row in enumerate(records, 1):
            if not row["tool"].strip():
                raise SystemExit(f"{source}: data row {ordinal}: blank tool")
            row["_summary_path"] = str(source)
        rows.extend(records)
    return rows


def select_metrics(
    rows: list[dict[str, str]],
    extra_metrics: list[str],
    include_all_numeric: bool,
) -> list[str]:
    if include_all_numeric:
        available = {
            key
            for row in rows
            for key, value in row.items()
            if key not in RESERVED_METRICS and parse_float(value) is not None
        }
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


def validate_metric_names(metrics: list[str]) -> None:
    owners = {field: "the fixed summary columns" for field in BASE_FIELDS}
    for metric in dict.fromkeys(metrics):
        if metric in RESERVED_METRICS:
            raise SystemExit(f"reserved metric name {metric!r}: choose a non-metadata column")
        for field in metric_fields([metric]):
            if field in owners:
                raise SystemExit(
                    f"metric {metric!r} conflicts with {owners[field]} on output field {field!r}. "
                    "Rename the input column or omit a conflicting metric."
                )
            owners[field] = f"metric {metric!r}"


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
            value = finite_threshold(value_text)
        except ValueError as exc:
            raise SystemExit(f"invalid numeric value in {option_name} {item!r}") from exc
        except argparse.ArgumentTypeError as exc:
            raise SystemExit(f"non-finite value in {option_name} {item!r}") from exc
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

    ranks: dict[tuple[str, str], RankKey] = {}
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
            ranks=ranks,
        )
        for (tool, variant), groups in by_tool_variant.items()
    ]
    out_rows.sort(key=lambda row: ranks[(row["tool"], row["compare_variant"])])
    annotate_selection(out_rows)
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
    *,
    ranks: dict[tuple[str, str], RankKey] | None = None,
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
    stats: MetricStats = {}
    delta_counts: dict[str, int] = {}
    ratio_counts: dict[str, int] = {}
    for metric in metrics:
        delta_counts[metric], ratio_counts[metric] = add_metric_summary(
            stats, metric, ok_groups, paired
        )
    add_selection_metric_summary(stats, args)
    add_required_report_sums(
        row,
        ok_groups,
        report_sum_requirements_for_variant(args, variant),
        is_baseline=variant == args.baseline_variant,
    )
    reasons = threshold_reasons(row, stats, quality_metric, args, delta_counts, ratio_counts)
    row["passes_thresholds"] = str(not reasons).lower()
    row["selection_reason"] = ",".join(reasons)
    # Keep the full-precision sort key separate from the string-valued summary row.
    if ranks is not None:
        ranks[(tool, variant)] = rank_key(row, stats)
    for key, value in stats.items():
        row[key] = "" if value is None else format_number(value)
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
    stats: MetricStats,
    metric: str,
    groups: list[dict[str, object]],
    paired: list[tuple[dict[str, object], dict[str, object]]],
) -> tuple[int, int]:
    """Write summary statistics and count paired observations before aggregation."""
    absolute = object_values(groups, metric)
    pairs = [
        (float(group[metric]), float(baseline_group[metric]))
        for group, baseline_group in paired
        if metric in group and metric in baseline_group
    ]
    deltas = [value - reference for value, reference in pairs]
    add_stats(stats, f"mean_{metric}", f"min_{metric}", f"max_{metric}", absolute)
    add_stats(stats, f"mean_delta_{metric}", f"min_delta_{metric}", f"max_delta_{metric}", deltas)
    ratios: list[float] = []
    if metric in RATIO_METRICS:
        ratios = [
            value / reference
            for value, reference in pairs
            if math.isfinite(reference) and reference != 0.0
        ]
        add_stats(stats, f"mean_ratio_{metric}", f"min_ratio_{metric}", f"max_ratio_{metric}", ratios)
    return len(deltas), len(ratios)


def annotate_selection(rows: list[dict[str, str]]) -> None:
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
        if row["passes_thresholds"] == "false":
            row["recommended"] = "false"
            row["selection_status"] = "rejected"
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
    stats: MetricStats,
    quality_metric: str,
    args: argparse.Namespace,
    delta_counts: dict[str, int],
    ratio_counts: dict[str, int],
) -> list[str]:
    reasons: list[str] = []
    included = int(row["ok_groups"])
    is_baseline = row["compare_variant"] == row["baseline_variant"]
    if not included:
        reasons.append("no_ok_groups")
    if row.get("failed_groups") != "0":
        reasons.append("failed_groups")
    if row.get("missing_baseline_groups") != "0":
        reasons.append("missing_baseline_groups")
    if not args.allow_incomplete_variants and row.get("missing_variant_groups") != "0":
        reasons.append("missing_variant_groups")
    if row["paired_groups"] == "0":
        reasons.append("no_paired_baseline_groups")
    if quality_metric:
        quality = stats.get(f"min_delta_{quality_metric}")
        if quality is None or delta_counts.get(quality_metric) != included:
            reasons.append("missing_or_nonfinite_quality_delta")
        elif quality < -args.max_quality_loss:
            reasons.append("quality_loss")
    if args.precision_metric and delta_counts.get(args.precision_metric):
        precision = stats[f"min_delta_{args.precision_metric}"]
        if precision is None:
            reasons.append("nonfinite_precision_delta")
        elif precision < -args.max_precision_loss:
            reasons.append("precision_loss")
    if args.uncontained_metric and delta_counts.get(args.uncontained_metric):
        uncontained = stats[f"max_delta_{args.uncontained_metric}"]
        if uncontained is None:
            reasons.append("nonfinite_uncontained_delta")
        elif uncontained > args.max_uncontained_delta:
            reasons.append("uncontained_increase")
    for metric, cap, reason in (
        ("seconds", args.max_seconds_ratio, "seconds_ratio"),
        ("peak_rss_bytes", args.max_rss_ratio, "rss_ratio"),
    ):
        if cap <= 0.0:
            continue
        ratio = mean_ratio(stats, metric)
        if not is_baseline and (ratio is None or ratio_counts.get(metric) != included):
            reasons.append(f"missing_or_nonfinite_{reason}")
        elif ratio is not None and ratio > cap:
            reasons.append(reason)
    if args.min_selection_delta is not None and not is_baseline:
        improvement = stats["selection_metric_improvement"]
        if improvement is None or delta_counts.get(args.selection_metric) != included:
            reasons.append("missing_or_nonfinite_selection_metric_delta")
        elif improvement < args.min_selection_delta:
            reasons.append("selection_metric_delta")
    if row.get("required_report_sums_pass") == "false":
        reasons.append("report_sum_requirement")
    return reasons


def report_sum(groups: list[dict[str, object]], metric: str) -> tuple[float | None, str]:
    items = object_values(groups, metric)
    if not items or len(items) != len(groups):
        return None, "missing"
    total = sum(items)
    if not math.isfinite(total):
        return None, "nonfinite"
    return total, format_number(total)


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
    totals: dict[str, tuple[float | None, str]] = {}
    for metric, minimum in requirements:
        if metric not in totals:
            totals[metric] = report_sum(groups, metric)
        total, display = totals[metric]
        summaries.append(f"{metric}={display}>={format_number(minimum)}")
        if total is None or total < minimum:
            failed.append(f"{metric}>={format_number(minimum)}")
    row["required_report_sums"] = ";".join(summaries)
    row["required_report_sums_pass"] = "true" if is_baseline or not failed else "false"
    row["failed_report_sum_requirements"] = "" if is_baseline else ",".join(failed)


def add_selection_metric_summary(stats: MetricStats, args: argparse.Namespace) -> None:
    delta = stats.get(f"mean_delta_{args.selection_metric}") if args.selection_metric else None
    stats["selection_metric_mean_delta"] = delta
    stats["selection_metric_improvement"] = (
        -delta if delta is not None and args.selection_metric_direction == "min" else delta
    )


def mean_ratio(stats: MetricStats, metric: str) -> float | None:
    # Without the base metric, mean_ratio_X belongs to a standalone ratio_X column.
    if f"mean_{metric}" not in stats:
        return None
    return stats.get(f"mean_ratio_{metric}")


def rank_key(row: dict[str, str], stats: MetricStats) -> RankKey:
    passes_rank = 0 if row["passes_thresholds"] == "true" else 1
    is_baseline = row["compare_variant"] == row["baseline_variant"]
    selection_key = 0.0
    if row["selection_metric"] and not is_baseline:
        improvement = stats["selection_metric_improvement"]
        selection_key = -improvement if improvement is not None else float("inf")
    seconds_ratio = mean_ratio(stats, "seconds")
    return (
        passes_rank,
        row["tool"],
        0 if is_baseline else 1,
        selection_key,
        seconds_ratio if seconds_ratio is not None else float("inf"),
        row["compare_variant"],
    )


def add_stats(
    stats: MetricStats,
    mean_key: str,
    min_key: str,
    max_key: str,
    items: list[float],
) -> None:
    # A nonfinite observation can disappear in min/max depending on input order.
    if not all(math.isfinite(item) for item in items):
        items = []
    stats[mean_key] = statistics.mean(items) if items else None
    stats[min_key] = min(items) if items else None
    stats[max_key] = max(items) if items else None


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
    if numerator is None or denominator is None:
        return None
    # Dividing by infinity would otherwise produce an apparently valid zero.
    if not math.isfinite(denominator):
        return math.nan
    if denominator <= 0.0:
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


def write_tsv(
    path: Path,
    rows: list[dict[str, str]],
    metrics: list[str],
    *,
    preflight: mintx_metrics.ReportDestination | None = None,
) -> None:
    fieldnames = BASE_FIELDS + metric_fields(metrics)
    # The shared writer rejects extra keys. Only pass the selected columns.
    selected_rows = ({field: row.get(field, "") for field in fieldnames} for row in rows)
    mintx_metrics.write_report_tsv(path, fieldnames, selected_rows, preflight=preflight)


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
