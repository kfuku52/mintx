#!/usr/bin/env python3
"""Summarize MinTx report counter sums across wide compare/panel summary groups.

For each requested metric, a group must have at least one finite numeric
value and a finite sum at or above the minimum. Blank, nonnumeric and
non-finite cells are ignored.
"""

from __future__ import annotations

import argparse
import math
from collections.abc import Iterable
from pathlib import Path

if __package__:
    from .mintx_metrics import (
        ReportDestination,
        _file_path,
        _file_path_string,
        _group_by_column,
        _metric_key,
        format_threshold,
        preflight_report,
        print_output_path,
        read_wide_tsv,
        resolve_source_metric_column,
        summary_filter_hint,
        write_report_tsv,
    )
else:
    from mintx_metrics import (
        ReportDestination,
        _file_path,
        _file_path_string,
        _group_by_column,
        _metric_key,
        format_threshold,
        preflight_report,
        print_output_path,
        read_wide_tsv,
        resolve_source_metric_column,
        summary_filter_hint,
        write_report_tsv,
    )


FIELDNAMES = [
    "group",
    "metric",
    "metric_column",
    "min_sum",
    "passes_min_sum",
    "rows",
    "numeric_rows",
    "nonzero_rows",
    "sum",
    "mean",
    "min",
    "max",
    "summary_filters",
    "source_paths",
]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "For --metric and --require-sum, only names starting with report_ are "
            "literal. For any other KEY, prefer report_KEY even if the cell is blank "
            "or invalid. Use KEY only if the report_KEY header is absent. "
            "If a metric resolves to different columns across --summary files, "
            "the command fails before writing --out."
        ),
    )
    parser.add_argument(
        "--summary",
        action="append",
        type=_file_path_string,
        required=True,
        help=(
            "wide compare/panel summary TSV. Repeat --summary to combine files. "
            "Each file counts once, even through symlinks or hard links. "
            "source_paths keeps the first spelling supplied for each file."
        ),
    )
    parser.add_argument(
        "--metric",
        action="append",
        type=_metric_key,
        default=[],
        help="report metric to sum (repeatable)",
    )
    parser.add_argument(
        "--require-sum",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help="report metric and minimum sum requirement; may be repeated",
    )
    parser.add_argument(
        "--group-by",
        action="append",
        type=_group_by_column,
        default=[],
        help=(
            "column used to group rows (repeatable). Omit to group all rows together. "
            "Column names cannot contain '=' because summary filters use KEY=VALUE."
        ),
    )
    parser.add_argument(
        "--filter",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="keep only rows with this exact value; may be repeated",
    )
    parser.add_argument(
        "--min-sum",
        type=float,
        default=0.0,
        help="minimum sum for each --metric (default 0)",
    )
    parser.add_argument(
        "--passing-only",
        action="store_true",
        help="emit only groups where every requested metric passes",
    )
    parser.add_argument(
        "--require-passing-group",
        action="store_true",
        help=(
            "exit nonzero unless at least one group passes all requested "
            "metrics. The TSV is still written"
        ),
    )
    parser.add_argument("--out", "-o", type=_file_path, required=True)
    args = parser.parse_args()

    requirements = parse_requirements(args.metric, args.min_sum, args.require_sum)
    preflight, conflict = preflight_report(args.out, map(Path, args.summary))
    if conflict:
        raise SystemExit(conflict)

    rows, headers_by_path = read_inputs(args.summary)
    filters = parse_filters(args.filter)
    validate_columns(headers_by_path, args.group_by, filters)
    resolved_requirements = [
        (metric, resolve_metric_column(metric, headers_by_path), min_sum)
        for metric, min_sum in requirements
    ]
    filtered = [row for row in rows if row_matches_filters(row, filters)]
    out_rows, has_passing_group = summarize_groups(
        filtered,
        requirements=resolved_requirements,
        group_by=args.group_by,
        passing_only=args.passing_only,
    )
    write_tsv(args.out, out_rows, preflight=preflight)
    print_output_path(args.out)
    return 1 if args.require_passing_group and not has_passing_group else 0


def read_inputs(
    paths: Iterable[str | Path],
) -> tuple[list[dict[str, str]], dict[Path, list[str]]]:
    rows: list[dict[str, str]] = []
    headers_by_path: dict[Path, list[str]] = {}
    seen: set[tuple[int, int]] = set()
    for source in paths:
        path = Path(source)
        try:
            info = path.stat()
        except OSError as exc:
            raise SystemExit(f"{source}: {exc.strerror or exc}") from exc
        identity = (info.st_dev, info.st_ino)
        if identity in seen:
            continue
        seen.add(identity)
        headers, items = read_wide_tsv(source)
        if "_source_path" in headers:
            raise SystemExit(f"{source}: reserved header '_source_path'")
        headers_by_path[path] = headers
        for item in items:
            item["_source_path"] = str(source)
        rows.extend(items)
    return rows, headers_by_path


def parse_requirements(
    metrics: list[str],
    min_sum: float,
    required_sums: list[str],
) -> list[tuple[str, float]]:
    if not math.isfinite(min_sum):
        raise SystemExit("--min-sum must be finite")
    requirements = [(metric, min_sum) for metric in metrics]
    for item in required_sums:
        if ">=" not in item:
            raise SystemExit(f"expected KEY>=VALUE for --require-sum, got {item!r}")
        key, value_text = item.split(">=", 1)
        if not key:
            raise SystemExit(f"empty key in --require-sum {item!r}")
        try:
            value = float(value_text)
        except ValueError as exc:
            raise SystemExit(f"invalid numeric value in --require-sum {item!r}") from exc
        if not math.isfinite(value):
            raise SystemExit(f"non-finite value in --require-sum {item!r}")
        requirements.append((key, value))
    if not requirements:
        raise SystemExit("at least one --metric or --require-sum is required")
    return requirements


def parse_filters(items: list[str]) -> dict[str, str]:
    filters: dict[str, str] = {}
    for item in items:
        if "=" not in item:
            raise SystemExit(f"expected KEY=VALUE for --filter, got {item!r}")
        key, value = item.split("=", 1)
        if not key:
            raise SystemExit(f"empty key in --filter {item!r}")
        filters[key] = value
    return filters


def validate_columns(
    headers_by_path: dict[Path, list[str]],
    group_by: list[str],
    filters: dict[str, str],
) -> None:
    required = [*group_by, *filters]
    for path, headers in headers_by_path.items():
        missing = [column for column in required if column not in headers]
        if missing:
            raise SystemExit(f"{path} is missing required columns: {', '.join(missing)}")


def resolve_metric_column(metric: str, headers_by_path: dict[Path, list[str]]) -> str:
    return resolve_source_metric_column(
        metric,
        "report",
        headers_by_path,
        missing_message=f"no common metric column for {metric!r}",
    )


def row_matches_filters(row: dict[str, str], filters: dict[str, str]) -> bool:
    return all(row.get(key, "") == value for key, value in filters.items())


def summarize_groups(
    rows: list[dict[str, str]],
    requirements: list[tuple[str, str, float]],
    group_by: list[str],
    passing_only: bool,
) -> tuple[list[dict[str, str]], bool]:
    grouped: dict[tuple[str, ...], list[dict[str, str]]] = {}
    for row in rows:
        key = tuple(row.get(column, "") for column in group_by)
        grouped.setdefault(key, []).append(row)

    # Different keys can share a display label. Decide the gate before flattening.
    ranked_rows = []
    has_passing_group = False
    for key, group_rows in grouped.items():
        summaries = [
            _summarize_group(key, group_rows, metric, metric_column, group_by, min_sum)
            for metric, metric_column, min_sum in requirements
        ]
        if all(row["passes_min_sum"] == "true" for row, _ in summaries):
            has_passing_group = True
        elif passing_only:
            continue
        ranked_rows.extend(summaries)
    ranked_rows.sort(key=lambda item: rank_key(*item))
    return [_format_sum(*item) for item in ranked_rows], has_passing_group


def summarize_group(
    key: tuple[str, ...],
    rows: list[dict[str, str]],
    metric: str,
    metric_column: str,
    group_by: list[str],
    min_sum: float,
) -> dict[str, str]:
    return _format_sum(*_summarize_group(key, rows, metric, metric_column, group_by, min_sum))


def _summarize_group(
    key: tuple[str, ...],
    rows: list[dict[str, str]],
    metric: str,
    metric_column: str,
    group_by: list[str],
    min_sum: float,
) -> tuple[dict[str, str], float]:
    values = [
        value
        for value in (parse_float(row.get(metric_column, "")) for row in rows)
        if value is not None
    ]
    total = sum(values)
    passes_min_sum = bool(values) and math.isfinite(total) and total + 1e-12 >= min_sum
    nonzero = sum(1 for value in values if abs(value) > 0.0)
    group = (
        ",".join(f"{column}={value}" for column, value in zip(group_by, key))
        if group_by
        else "all"
    )
    source_paths = sorted({row["_source_path"] for row in rows})
    return {
        "group": group,
        "metric": metric,
        "metric_column": metric_column,
        "min_sum": format_threshold(min_sum),
        "passes_min_sum": str(passes_min_sum).lower(),
        "rows": str(len(rows)),
        "numeric_rows": str(len(values)),
        "nonzero_rows": str(nonzero),
        "sum": "",  # Preserve field order while deferring rounding until after ranking.
        "mean": format_number(total / len(values) if values else math.nan),
        "min": format_number(min(values) if values else math.nan),
        "max": format_number(max(values) if values else math.nan),
        "summary_filters": summary_filter_hint(group_by, key),
        "source_paths": ",".join(source_paths),
    }, total


def _format_sum(row: dict[str, str], total: float) -> dict[str, str]:
    row["sum"] = format_number(total)
    return row


def rank_key(row: dict[str, str], total: float | None = None) -> tuple[int, float, str, str]:
    passes_rank = 0 if row["passes_min_sum"] == "true" else 1
    if total is None:  # Callers sorting already formatted rows have only the display value.
        total = parse_float(row["sum"])
    total_rank = -total if total is not None and math.isfinite(total) else math.inf
    return (passes_rank, total_rank, row["metric"], row["group"])


def parse_float(value: str | None) -> float | None:
    if value is None or value == "":
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    if not math.isfinite(parsed):
        return None
    return parsed


def format_number(value: float) -> str:
    if math.isnan(value):
        return ""
    return f"{value:.12g}"


def write_tsv(
    path: Path, rows: list[dict[str, str]], *, preflight: ReportDestination | None = None
) -> None:
    write_report_tsv(path, FIELDNAMES, rows, preflight=preflight)


if __name__ == "__main__":
    raise SystemExit(main())
