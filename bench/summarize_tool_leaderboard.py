#!/usr/bin/env python3
"""Build a tool leaderboard from compare/panel summary TSV files."""

from __future__ import annotations

import argparse
import math
import statistics
from collections.abc import Sequence
from pathlib import Path

if __package__:
    from .mintx_metrics import (
        ReportDestination,
        _file_path,
        preflight_report,
        print_output_path,
        read_wide_tsv,
        write_report_tsv,
    )
else:
    from mintx_metrics import (
        ReportDestination,
        _file_path,
        preflight_report,
        print_output_path,
        read_wide_tsv,
        write_report_tsv,
    )


IDENTITY_COLUMNS = [
    "dataset",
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

PATH_IDENTITY_COLUMNS = ["truth", "left", "right"]
METADATA_IDENTITY_COLUMNS = [column for column in IDENTITY_COLUMNS if column not in PATH_IDENTITY_COLUMNS]
FALLBACK_IDENTITY_COLUMNS = PATH_IDENTITY_COLUMNS + ["_summary_path"]

QUALITY_CANDIDATES = [
    "eval_full_interval_or_truth_contained_recall",
    "eval_path_full_recall",
    "eval_fragment_weighted_full_interval_or_truth_contained_recall",
    "eval_expression_weighted_full_interval_or_truth_contained_recall",
    "eval_full_transcript_recall",
    "eval_full_transcript_kmer_recall",
    "remap_overall_alignment_rate",
]

METRIC_SPECS = [
    ("quality", "higher"),
    ("eval_full_interval_or_truth_contained_recall", "higher"),
    ("eval_path_full_recall", "higher"),
    ("eval_interval_covered_recall", "higher"),
    ("eval_interval_covered_25_recall", "higher"),
    ("eval_interval_covered_50_recall", "higher"),
    ("eval_interval_covered_75_recall", "higher"),
    ("eval_mean_transcript_coverage", "higher"),
    ("eval_full_transcript_kmer_recall", "higher"),
    ("eval_mean_transcript_kmer_coverage", "higher"),
    ("eval_full_interval_or_truth_contained_coverage_gap", "lower"),
    ("eval_full_interval_or_truth_contained_conversion_rate", "higher"),
    ("eval_full_transcript_kmer_coverage_gap", "lower"),
    ("eval_full_transcript_kmer_conversion_rate", "higher"),
    ("seconds", "lower"),
    ("peak_rss_bytes", "lower"),
    ("tool_output_bytes", "lower"),
    ("assembly_bases", "lower"),
    ("assembly_nonredundant_bases", "lower"),
    ("remap_per_assembly_mbase", "higher"),
    ("remap_per_nonredundant_mbase", "higher"),
    ("eval_kmer_precision", "higher"),
    ("eval_uncontained_novel_kmer_contigs", "lower"),
    ("eval_uncontained_contigs", "lower"),
    ("eval_path_chimeric_rate", "lower"),
    ("eval_kmer_chimeric_candidate_record_fraction", "lower"),
    ("eval_kmer_multi_gene_record_fraction", "lower"),
    ("eval_kmer_multi_copy_group_record_fraction", "lower"),
    ("eval_path_isoform_inflation", "lower"),
    ("eval_gene_isoform_called_truth_gene_recall", "higher"),
    ("eval_gene_isoform_called_truth_transcript_recall", "higher"),
    ("eval_gene_isoform_output_gene_group_purity", "higher"),
    ("eval_gene_isoform_output_gene_group_merge_rate", "lower"),
    ("eval_gene_isoform_truth_gene_split_rate", "lower"),
    ("eval_gene_isoform_same_output_gene_pair_precision", "higher"),
    ("eval_gene_isoform_same_truth_gene_pair_recall", "higher"),
    ("eval_gene_isoform_truth_transcript_overcall_rate", "lower"),
    ("eval_gene_isoform_multi_isoform_gene_complete_call_recall", "higher"),
    ("eval_gene_isoform_multi_isoform_gene_mean_best_isoform_fraction", "higher"),
    ("eval_gene_isoform_multi_hit_called_truth_transcript_recall", "higher"),
    ("eval_gene_isoform_multi_hit_output_gene_group_purity", "higher"),
    ("eval_gene_isoform_multi_hit_output_gene_group_merge_rate", "lower"),
    ("eval_gene_isoform_multi_hit_truth_gene_split_rate", "lower"),
    ("eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall", "higher"),
    ("eval_gene_isoform_multi_hit_multi_isoform_gene_mean_best_isoform_fraction", "higher"),
    ("eval_gene_isoform_coverage_hit_called_truth_gene_recall", "higher"),
    ("eval_gene_isoform_coverage_hit_called_truth_transcript_recall", "higher"),
    ("eval_gene_isoform_coverage_hit_output_gene_group_purity", "higher"),
    ("eval_gene_isoform_coverage_hit_output_gene_group_merge_rate", "lower"),
    ("eval_gene_isoform_coverage_hit_truth_gene_split_rate", "lower"),
    ("eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall", "higher"),
    ("eval_gene_isoform_coverage_hit_multi_isoform_gene_mean_best_isoform_fraction", "higher"),
    ("eval_gene_isoform_coverage_hit_mean_supported_transcript_fraction", "higher"),
    ("eval_gene_isoform_coverage_hit_mean_records_per_supported_transcript", "lower"),
    ("eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction", "higher"),
    ("eval_gene_isoform_coverage_hit_mean_extra_records_per_supported_transcript", "lower"),
]

BASE_FIELDS = [
    "tool_label",
    "tool",
    "quality_metric",
    "groups",
    "ok_groups",
    "failed_groups",
    "comparable_groups",
    "quality_win_groups",
    "speed_win_groups",
    "rss_win_groups",
    "compact_win_groups",
    "remap_density_win_groups",
    "mean_quality_rank",
    "mean_seconds_rank",
    "mean_peak_rss_bytes_rank",
    "source_paths",
]

# Metadata stored alongside numeric metrics in collapse_tool_groups.
GROUP_KEYS = ("tool", "tool_label", "status", "_source_paths", "_identity_key")


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "Repeated requests for the same metric count once. Names for --metric and "
            f"--quality-metric must avoid reserved group keys ({', '.join(GROUP_KEYS)}). "
            "Generated columns must not conflict with fixed leaderboard columns or those of "
            "another selected metric, including defaults. "
            "For example, seconds_rank would overwrite mean_seconds_rank, and rank_seconds "
            "conflicts with seconds when both are selected."
        ),
    )
    parser.add_argument(
        "--summary",
        action="append",
        type=_file_path,
        required=True,
        help=(
            "summary.tsv, summary.aggregate.tsv, panel_summary.tsv, or real_read_summary.tsv. "
            "Use UTF-8 TSV (optional BOM) with unique nonblank headers and matching row widths. "
            "The tool column is required and must be nonblank in every data row, "
            "regardless of status or tool_label. _summary_path is reserved. "
            "A nonempty status must be exactly 'ok' or 'available' for success. "
            "Aggregate fields determine success only when status is absent or empty. "
            "Repeat for multiple files. Each regular file counts once, even via symlinks or "
            "hard links. The first path is kept for provenance and all rows are included."
        ),
    )
    parser.add_argument(
        "--out",
        required=True,
        type=_file_path,
        help=(
            "leaderboard TSV to create or overwrite. The target must be a regular file "
            "distinct from every --summary, including through symlinks and hard links."
        ),
    )
    parser.add_argument(
        "--quality-metric",
        default="auto",
        help="primary quality metric to rank; 'auto' uses the first available truth/remap metric",
    )
    parser.add_argument(
        "--label-column",
        action="append",
        default=[],
        help=(
            "append a column value (e.g. compare_variant) to tool with ':'. "
            "Repeat to append more values in order. "
            "Missing, empty, 'default' and '.' values are equivalent and omitted. "
            "Each column must appear in at least one summary. Without this option, "
            "a nonempty tool_label overrides tool. The report rejects the same label "
            "for different tools or values at any position, even across groups and summaries."
        ),
    )
    parser.add_argument(
        "--group-column",
        action="append",
        default=[],
        help=(
            "override default identity columns used to pair tools. "
            "Repeatable. Each column must appear in every summary."
        ),
    )
    parser.add_argument(
        "--metric",
        action="append",
        default=[],
        help="additional numeric metric to summarize and rank; may be repeated",
    )
    args = parser.parse_args()

    try:
        preflight, conflict = preflight_report(args.out, args.summary)
    except (OSError, RuntimeError) as exc:
        raise SystemExit(f"cannot check --out {args.out} against --summary paths: {exc}") from exc
    if conflict:
        raise SystemExit(conflict)

    rows = read_inputs(
        args.summary, group_columns=args.group_column, label_columns=args.label_column
    )
    if not rows:
        raise SystemExit("no input rows")
    quality_metric = select_quality_metric(rows, args.quality_metric)
    metric_specs = build_metric_specs(rows, quality_metric, args.metric)
    group_columns = args.group_column or default_group_columns(rows)
    grouped_rows = collapse_tool_groups(rows, group_columns, args.label_column, metric_specs)
    leaderboard = summarize_leaderboard(grouped_rows, metric_specs, quality_metric)
    write_tsv(args.out, leaderboard, metric_specs, preflight=preflight)
    print_output_path(args.out)
    return 0


def read_inputs(
    paths: list[Path], *, group_columns: Sequence[str] = (), label_columns: Sequence[str] = ()
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    seen: set[tuple[int, int]] = set()
    all_headers: set[str] = set()
    for path in paths:
        try:
            info = path.stat()
        except OSError as exc:
            raise SystemExit(f"cannot read --summary {path}: {exc.strerror or exc}") from exc
        identity = (info.st_dev, info.st_ino)
        if identity in seen:
            continue
        seen.add(identity)
        try:
            headers, file_rows = read_wide_tsv(path)
        except SystemExit as exc:
            raise SystemExit(f"cannot read --summary {exc}") from exc
        if "tool" not in headers:
            raise SystemExit(f"--summary {path}: missing required header 'tool'")
        if "_summary_path" in headers:
            raise SystemExit(f"--summary {path}: reserved header '_summary_path'")
        for column in group_columns:
            if column not in headers:
                raise SystemExit(f"--summary {path}: missing --group-column {column!r}")
        all_headers.update(headers)
        for ordinal, row in enumerate(file_rows, 1):
            if not row["tool"].strip():
                raise SystemExit(f"--summary {path}: data row {ordinal}: blank tool value")
            row["_summary_path"] = str(path)
        rows.extend(file_rows)

    for column in label_columns:
        if column not in all_headers:
            sources = ", ".join(f"--summary {path}" for path in paths)
            raise SystemExit(f"--label-column {column!r} missing from all headers: {sources}")
    return rows


def default_group_columns(rows: list[dict[str, str]]) -> list[str]:
    metadata_columns = [
        column
        for column in METADATA_IDENTITY_COLUMNS
        if any(row.get(column, "") for row in rows)
    ]
    if metadata_columns:
        return metadata_columns
    return [column for column in FALLBACK_IDENTITY_COLUMNS if any(row.get(column, "") for row in rows)]


def select_quality_metric(rows: list[dict[str, str]], requested: str) -> str:
    if requested != "auto":
        return requested
    for metric in QUALITY_CANDIDATES:
        if any(metric_value(row, metric) is not None for row in rows):
            return metric
    return ""


def build_metric_specs(
    rows: list[dict[str, str]], quality_metric: str, extra_metrics: list[str]
) -> list[tuple[str, str]]:
    specs: list[tuple[str, str]] = []
    if quality_metric:
        specs.append((quality_metric, "higher"))
    for metric, direction in METRIC_SPECS:
        resolved = quality_metric if metric == "quality" else metric
        if not resolved or any(existing == resolved for existing, _ in specs):
            continue
        if any(metric_value(row, resolved) is not None for row in rows):
            specs.append((resolved, direction))
    for metric in extra_metrics:
        if not metric or any(existing == metric for existing, _ in specs):
            continue
        specs.append((metric, "higher"))
    validate_metric_specs(specs, quality_metric, extra_metrics)
    return specs


def metric_fields(metric: str) -> tuple[str, str, str, str, str]:
    return (
        f"mean_{metric}",
        f"min_{metric}",
        f"max_{metric}",
        f"mean_rank_{metric}",
        f"win_groups_{metric}",
    )


def validate_metric_specs(
    specs: list[tuple[str, str]], quality_metric: str, extra_metrics: list[str]
) -> None:
    owners = dict.fromkeys(BASE_FIELDS, "a fixed leaderboard field")
    for metric, _ in specs:
        if metric == quality_metric:
            source = f"--quality-metric {metric!r}"
        elif metric in extra_metrics:
            source = f"--metric {metric!r}"
        else:
            source = f"default metric {metric!r}"
        if metric in GROUP_KEYS:
            raise SystemExit(f"{source} conflicts with a reserved group key")
        for field in metric_fields(metric):
            if field in owners:
                raise SystemExit(f"{source} conflicts with {owners[field]} on output column {field!r}")
            owners[field] = source


def collapse_tool_groups(
    rows: list[dict[str, str]],
    group_columns: list[str],
    label_columns: list[str],
    metric_specs: list[tuple[str, str]],
) -> list[dict[str, object]]:
    grouped: dict[tuple[str, tuple[str, ...]], list[dict[str, str]]] = {}
    label_sources: dict[str, tuple[tuple[str, ...], str]] = {}
    for row in rows:
        if not row.get("tool"):
            continue
        label, parts = _tool_label_and_identity(row, label_columns)
        path = row.get("_summary_path", "")
        first_parts, first_path = label_sources.setdefault(label, (parts, path))
        if first_parts != parts:
            raise SystemExit(
                f"ambiguous tool label {label!r}: "
                f"{_label_source(first_path, first_parts, label_columns)} conflicts with "
                f"{_label_source(path, parts, label_columns)}"
            )
        identity = tuple(row.get(column, "") for column in group_columns)
        grouped.setdefault((label, identity), []).append(row)

    collapsed: list[dict[str, object]] = []
    for (label, identity), group_rows in grouped.items():
        statuses = [row_status(row) for row in group_rows]
        out: dict[str, object] = {
            "tool_label": label,
            "tool": first_nonempty(group_rows, "tool"),
            "_identity_key": identity,
            "status": "ok" if statuses and all(status == "ok" for status in statuses) else "failed",
            "_source_paths": sorted({row.get("_summary_path", "") for row in group_rows if row.get("_summary_path")}),
        }
        for metric, _ in metric_specs:
            values = [value for row in group_rows if (value := metric_value(row, metric)) is not None]
            if values:
                out[metric] = statistics.mean(values)
        collapsed.append(out)
    return collapsed


def summarize_leaderboard(
    grouped_rows: list[dict[str, object]],
    metric_specs: list[tuple[str, str]],
    quality_metric: str,
) -> list[dict[str, str]]:
    by_identity: dict[tuple[str, ...], list[dict[str, object]]] = {}
    for row in grouped_rows:
        by_identity.setdefault(row["_identity_key"], []).append(row)

    ranks_by_metric: dict[str, dict[tuple[str, ...], dict[str, int]]] = {}
    winners_by_metric: dict[str, dict[tuple[str, ...], set[str]]] = {}
    for metric, direction in metric_specs:
        ranks_by_metric[metric] = {}
        winners_by_metric[metric] = {}
        for identity, rows in by_identity.items():
            ok_rows = [row for row in rows if row.get("status") == "ok" and metric in row]
            if len(ok_rows) < 2:
                continue
            ranks_by_metric[metric][identity] = rank_rows(ok_rows, metric, direction)
            winners_by_metric[metric][identity] = {
                label for label, rank in ranks_by_metric[metric][identity].items() if rank == 1
            }

    by_tool: dict[str, list[dict[str, object]]] = {}
    for row in grouped_rows:
        by_tool.setdefault(str(row["tool_label"]), []).append(row)

    out_rows = []
    for label, rows in by_tool.items():
        out_rows.append(
            summarize_tool(label, rows, ranks_by_metric, winners_by_metric, metric_specs, quality_metric)
        )
    return sorted(out_rows, key=leaderboard_rank_key)


def summarize_tool(
    label: str,
    rows: list[dict[str, object]],
    ranks_by_metric: dict[str, dict[tuple[str, ...], dict[str, int]]],
    winners_by_metric: dict[str, dict[tuple[str, ...], set[str]]],
    metric_specs: list[tuple[str, str]],
    quality_metric: str,
) -> dict[str, str]:
    ok_rows = [row for row in rows if row.get("status") == "ok"]
    row: dict[str, str] = {
        "tool_label": label,
        "tool": first_object_nonempty(rows, "tool"),
        "quality_metric": quality_metric,
        "groups": str(len(rows)),
        "ok_groups": str(len(ok_rows)),
        "failed_groups": str(len(rows) - len(ok_rows)),
        "comparable_groups": str(comparable_count(ok_rows, quality_metric, ranks_by_metric)),
        "quality_win_groups": str(win_count(ok_rows, quality_metric, winners_by_metric)),
        "speed_win_groups": str(win_count(ok_rows, "seconds", winners_by_metric)),
        "rss_win_groups": str(win_count(ok_rows, "peak_rss_bytes", winners_by_metric)),
        "compact_win_groups": str(win_count(ok_rows, "assembly_nonredundant_bases", winners_by_metric)),
        "remap_density_win_groups": str(win_count(ok_rows, "remap_per_assembly_mbase", winners_by_metric)),
        "mean_quality_rank": mean_rank(ok_rows, quality_metric, ranks_by_metric),
        "mean_seconds_rank": mean_rank(ok_rows, "seconds", ranks_by_metric),
        "mean_peak_rss_bytes_rank": mean_rank(ok_rows, "peak_rss_bytes", ranks_by_metric),
        "source_paths": ",".join(sorted({path for group in rows for path in group.get("_source_paths", [])})),
    }
    for metric, _ in metric_specs:
        add_metric_summary(row, metric, ok_rows, ranks_by_metric, winners_by_metric)
    return row


def add_metric_summary(
    out: dict[str, str],
    metric: str,
    rows: list[dict[str, object]],
    ranks_by_metric: dict[str, dict[tuple[str, ...], dict[str, int]]],
    winners_by_metric: dict[str, dict[tuple[str, ...], set[str]]],
) -> None:
    mean_field, min_field, max_field, rank_field, wins_field = metric_fields(metric)
    values = [float(row[metric]) for row in rows if metric in row]
    out[mean_field] = format_number(statistics.mean(values)) if values else ""
    out[min_field] = format_number(min(values)) if values else ""
    out[max_field] = format_number(max(values)) if values else ""
    out[rank_field] = mean_rank(rows, metric, ranks_by_metric)
    out[wins_field] = str(win_count(rows, metric, winners_by_metric))


def rank_rows(rows: list[dict[str, object]], metric: str, direction: str) -> dict[str, int]:
    reverse = direction == "higher"
    ordered = sorted(rows, key=lambda row: float(row[metric]), reverse=reverse)
    ranks: dict[str, int] = {}
    previous_value: float | None = None
    current_rank = 0
    for index, row in enumerate(ordered, start=1):
        value = float(row[metric])
        if previous_value is None or not math.isclose(value, previous_value, rel_tol=1e-12, abs_tol=1e-12):
            current_rank = index
            previous_value = value
        ranks[str(row["tool_label"])] = current_rank
    return ranks


def comparable_count(
    rows: list[dict[str, object]],
    metric: str,
    ranks_by_metric: dict[str, dict[tuple[str, ...], dict[str, int]]],
) -> int:
    if not metric:
        return 0
    return sum(
        1
        for row in rows
        if row["_identity_key"] in ranks_by_metric.get(metric, {})
        and row["tool_label"] in ranks_by_metric[metric][row["_identity_key"]]
    )


def win_count(
    rows: list[dict[str, object]],
    metric: str,
    winners_by_metric: dict[str, dict[tuple[str, ...], set[str]]],
) -> int:
    if not metric:
        return 0
    return sum(
        1
        for row in rows
        if row["tool_label"] in winners_by_metric.get(metric, {}).get(row["_identity_key"], set())
    )


def mean_rank(
    rows: list[dict[str, object]],
    metric: str,
    ranks_by_metric: dict[str, dict[tuple[str, ...], dict[str, int]]],
) -> str:
    if not metric:
        return ""
    ranks = [
        ranks_by_metric[metric][row["_identity_key"]][row["tool_label"]]
        for row in rows
        if row["_identity_key"] in ranks_by_metric.get(metric, {})
        and row["tool_label"] in ranks_by_metric[metric][row["_identity_key"]]
    ]
    return format_number(statistics.mean(ranks)) if ranks else ""


def tool_label(row: dict[str, str], label_columns: list[str]) -> str:
    return _tool_label_and_identity(row, label_columns)[0]


def _tool_label_and_identity(
    row: dict[str, str], label_columns: list[str]
) -> tuple[str, tuple[str, ...]]:
    tool = row.get("tool", "")
    if not label_columns:
        return row.get("tool_label") or tool, (tool,)

    # Empty positions matter for identity even though the label omits them.
    values = []
    for column in label_columns:
        value = row.get(column, "")
        values.append("" if value in {"default", "."} else value)
    label = ":".join([tool] + [value for value in values if value])
    return label, (tool, *values)


def _label_source(path: str, parts: tuple[str, ...], label_columns: list[str]) -> str:
    fields = ", ".join(
        f"{column}={value!r}" for column, value in zip(("tool", *label_columns), parts)
    )
    return f"--summary {path} ({fields})"


def row_status(row: dict[str, str]) -> str:
    status = row.get("status")
    if status:
        return "ok" if status in {"ok", "available"} else "failed"
    if row.get("statuses") == "ok" or row.get("failed_runs") == "0" and row.get("missing_runs") == "0":
        return "ok"
    return "failed"


def metric_value(row: dict[str, str], metric: str) -> float | None:
    derived = derived_metric_value(row, metric)
    if derived is not None:
        return derived
    for key in [metric, f"{metric}_mean"]:
        value = parse_float(row.get(key))
        if value is not None:
            return value
    return None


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
    coverage = raw_metric_value(row, coverage_metric)
    full = raw_metric_value(row, full_metric)
    if coverage is None or full is None:
        return None
    return coverage - full


def metric_ratio(row: dict[str, str], numerator_metric: str, denominator_metric: str) -> float | None:
    numerator = raw_metric_value(row, numerator_metric)
    denominator = raw_metric_value(row, denominator_metric)
    if numerator is None or denominator is None or denominator <= 0.0:
        return None
    return numerator / denominator


def raw_metric_value(row: dict[str, str], metric: str) -> float | None:
    for key in [metric, f"{metric}_mean"]:
        value = parse_float(row.get(key))
        if value is not None:
            return value
    return None


def parse_float(value: object | None) -> float | None:
    if value in (None, ""):
        return None
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    return parsed if math.isfinite(parsed) else None


def first_nonempty(rows: list[dict[str, str]], key: str) -> str:
    for row in rows:
        value = row.get(key)
        if value not in (None, ""):
            return str(value)
    return ""


def first_object_nonempty(rows: list[dict[str, object]], key: str) -> str:
    for row in rows:
        value = row.get(key)
        if value not in (None, ""):
            return str(value)
    return ""


def format_number(value: float) -> str:
    return f"{value:.12g}"


def leaderboard_rank_key(row: dict[str, str]) -> tuple[float, float, float, str]:
    quality_rank = parse_float(row.get("mean_quality_rank")) or float("inf")
    seconds_rank = parse_float(row.get("mean_seconds_rank")) or float("inf")
    rss_rank = parse_float(row.get("mean_peak_rss_bytes_rank")) or float("inf")
    return (quality_rank, seconds_rank, rss_rank, row["tool_label"])


def write_tsv(
    path: Path,
    rows: list[dict[str, str]],
    metric_specs: list[tuple[str, str]],
    *,
    preflight: ReportDestination | None = None,
) -> None:
    fieldnames = BASE_FIELDS + [field for metric, _ in metric_specs for field in metric_fields(metric)]
    report_rows = ({name: row.get(name, "") for name in fieldnames} for row in rows)
    write_report_tsv(path, fieldnames, report_rows, preflight=preflight)


if __name__ == "__main__":
    raise SystemExit(main())
