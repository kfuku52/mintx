#!/usr/bin/env python3
"""Summarize MinTx report counter sums across wide compare/panel summary groups.

For each requested metric, a group must have at least one finite numeric
value and a finite sum at or above the minimum. Blank, nonnumeric and
non-finite cells are ignored.
"""

from __future__ import annotations

import argparse
import csv
import math
import stat
from collections.abc import Iterable
from pathlib import Path

if __package__:
    from .mintx_metrics import output_conflict
else:
    from mintx_metrics import output_conflict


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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        action="append",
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
        default=[],
        help="report metric to sum; unprefixed names resolve to report_<metric>",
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
        default=[],
        help="column used to group rows; may be repeated; no groups means all rows",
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
    parser.add_argument("--out", "-o", type=Path, required=True)
    args = parser.parse_args()

    requirements = parse_requirements(args.metric, args.min_sum, args.require_sum)
    rows, headers_by_path = read_inputs(args.summary)
    conflict = output_conflict(args.out, map(Path, args.summary))
    if conflict:
        raise SystemExit(conflict)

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
    write_tsv(args.out, out_rows)
    print(args.out)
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
            if not stat.S_ISREG(info.st_mode):
                raise SystemExit(f"{source}: not a regular file")
            identity = (info.st_dev, info.st_ino)
            if identity in seen:
                continue
            seen.add(identity)
            with path.open(encoding="utf-8-sig", newline="") as handle:
                reader = csv.reader(handle, delimiter="\t", strict=True)
                headers = next(reader, [])
                validate_header(source, headers)
                headers_by_path[path] = headers
                for cells in reader:
                    if len(cells) != len(headers):
                        raise SystemExit(
                            f"{source}: line {reader.line_num}: expected {len(headers)} "
                            f"columns, got {len(cells)}"
                        )
                    item = dict(zip(headers, cells))
                    item["_source_path"] = str(source)
                    rows.append(item)
        except OSError as exc:
            raise SystemExit(f"{source}: {exc.strerror or exc}") from exc
        except (UnicodeError, csv.Error) as exc:
            raise SystemExit(f"{source}: invalid TSV: {exc}") from exc
    return rows, headers_by_path


def validate_header(source: str | Path, headers: list[str]) -> None:
    if not headers:
        raise SystemExit(f"{source}: missing TSV header")
    seen: set[str] = set()
    for index, name in enumerate(headers, 1):
        if not name.strip():
            raise SystemExit(f"{source}: blank header in column {index}")
        if name == "_source_path":
            raise SystemExit(f"{source}: reserved header {name!r}")
        if name in seen:
            raise SystemExit(f"{source}: duplicate header {name!r}")
        seen.add(name)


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
    candidates = [metric]
    if not metric.startswith("report_"):
        candidates.append(f"report_{metric}")
    for path, headers in headers_by_path.items():
        candidates = [name for name in candidates if name in headers]
        if not candidates:
            raise SystemExit(f"{path}: no common metric column for {metric!r}")
    return candidates[0]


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
    out_rows = []
    has_passing_group = False
    for key, group_rows in grouped.items():
        summaries = [
            summarize_group(key, group_rows, metric, metric_column, group_by, min_sum)
            for metric, metric_column, min_sum in requirements
        ]
        if all(row["passes_min_sum"] == "true" for row in summaries):
            has_passing_group = True
        elif passing_only:
            continue
        out_rows.extend(summaries)
    return sorted(out_rows, key=rank_key), has_passing_group


def summarize_group(
    key: tuple[str, ...],
    rows: list[dict[str, str]],
    metric: str,
    metric_column: str,
    group_by: list[str],
    min_sum: float,
) -> dict[str, str]:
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
        "min_sum": format_number(min_sum),
        "passes_min_sum": str(passes_min_sum).lower(),
        "rows": str(len(rows)),
        "numeric_rows": str(len(values)),
        "nonzero_rows": str(nonzero),
        "sum": format_number(total),
        "mean": format_number(total / len(values) if values else math.nan),
        "min": format_number(min(values) if values else math.nan),
        "max": format_number(max(values) if values else math.nan),
        "summary_filters": " ".join(
            f"--variant-delta-summary-filter {column}={value}"
            for column, value in zip(group_by, key)
        ),
        "source_paths": ",".join(source_paths),
    }


def rank_key(row: dict[str, str]) -> tuple[int, float, str, str]:
    passes_rank = 0 if row["passes_min_sum"] == "true" else 1
    total = parse_float(row["sum"])
    return (passes_rank, -(total if total is not None else float("-inf")), row["metric"], row["group"])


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


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
