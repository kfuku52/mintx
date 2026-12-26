#!/usr/bin/env python3
"""Find compare-variant groups with report activity and aggregate metric deltas."""

from __future__ import annotations

import argparse
import math
from pathlib import Path

if __package__:
    from .mintx_metrics import (
        ReportDestination,
        _file_path,
        _group_by_column,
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
        _group_by_column,
        format_threshold,
        preflight_report,
        print_output_path,
        read_wide_tsv,
        resolve_source_metric_column,
        summary_filter_hint,
        write_report_tsv,
    )


DeltaRequirement = tuple[str, str, float]
SumRequirement = tuple[str, float]

FIELDNAMES = [
    "group",
    "row_type",
    "source",
    "metric",
    "metric_column",
    "requirement",
    "candidate_delta_gate",
    "required_summary_sum_delta",
    "required_eval_sum_delta",
    "required_report_sum",
    "passes_requirement",
    "paired_rows",
    "missing_baseline_rows",
    "missing_candidate_rows",
    "numeric_rows",
    "candidate_nonzero_rows",
    "base_sum",
    "candidate_sum",
    "delta_sum",
    "base_mean",
    "candidate_mean",
    "delta_mean",
    "summary_filters",
    "source_paths",
]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "A key is literal only if it starts with the requested source's prefix "
            "(eval_ for eval, report_ for report). For any other KEY, prefer eval_KEY "
            "or report_KEY respectively, even if the cell is blank or invalid. "
            "Use KEY only if the preferred header is absent. "
            "If a metric resolves to different columns across --summary files, "
            "the command fails before writing --out."
        ),
    )
    parser.add_argument(
        "--summary",
        action="append",
        type=_file_path,
        required=True,
        help=(
            "wide compare/panel summary TSV containing baseline and candidate rows "
            "(repeatable). Each file is read once, even through symlinks or hard links. "
            "The first supplied path is used in source_paths."
        ),
    )
    parser.add_argument("--baseline-variant", required=True)
    parser.add_argument("--candidate-variant", required=True)
    parser.add_argument(
        "--group-by",
        action="append",
        type=_group_by_column,
        default=[],
        help=(
            "column used to group candidate effects (repeatable). "
            "Column names cannot contain '=' because summary filters use KEY=VALUE."
        ),
    )
    parser.add_argument(
        "--pair-key",
        action="append",
        default=[],
        help=(
            "column used to pair rows within each group (repeatable). "
            "Every selected baseline and candidate row must have a nonempty value "
            "in each --pair-key column."
        ),
    )
    parser.add_argument(
        "--filter",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="keep only rows with this value on both sides; may be repeated",
    )
    parser.add_argument(
        "--base-filter",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="keep only baseline rows with this value; may be repeated",
    )
    parser.add_argument(
        "--candidate-filter",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="keep only candidate rows with this value; may be repeated",
    )
    parser.add_argument(
        "--require-eval-sum-delta",
        action="append",
        default=[],
        metavar="KEY<=VALUE",
        help="aggregate candidate-baseline eval sum-delta requirement; may be repeated",
    )
    parser.add_argument(
        "--require-summary-sum-delta",
        action="append",
        default=[],
        metavar="KEY<=VALUE",
        help=(
            "Require a raw summary sum delta (candidate minus baseline). May be repeated. "
            "An unprefixed KEY falls back to summary_KEY if KEY is missing from any input. "
            "Replay gates use the resolved column name."
        ),
    )
    parser.add_argument(
        "--require-report-sum",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help="candidate report sum requirement; may be repeated",
    )
    parser.add_argument(
        "--passing-only",
        action="store_true",
        help="emit only groups satisfying every requested requirement",
    )
    parser.add_argument(
        "--require-passing-group",
        action="store_true",
        help="exit nonzero unless at least one group satisfies every requested requirement",
    )
    parser.add_argument("--out", "-o", required=True, type=_file_path)
    args = parser.parse_args()

    if not args.pair_key:
        raise SystemExit("at least one --pair-key is required")
    eval_requirements = parse_delta_requirements(
        args.require_eval_sum_delta,
        "--require-eval-sum-delta",
    )
    summary_requirements = parse_delta_requirements(
        args.require_summary_sum_delta,
        "--require-summary-sum-delta",
    )
    report_requirements = parse_sum_requirements(
        args.require_report_sum,
        "--require-report-sum",
    )
    if not eval_requirements and not summary_requirements and not report_requirements:
        raise SystemExit("at least one eval, summary, or report requirement is required")

    preflight, conflict = preflight_report(args.out, args.summary)
    if conflict:
        raise SystemExit(conflict)
    rows, headers_by_path = read_inputs(args.summary)
    shared_filters = parse_filters(args.filter, "--filter")
    base_filters = {
        **shared_filters,
        **parse_filters(args.base_filter, "--base-filter"),
        "compare_variant": args.baseline_variant,
    }
    candidate_filters = {
        **shared_filters,
        **parse_filters(args.candidate_filter, "--candidate-filter"),
        "compare_variant": args.candidate_variant,
    }
    validate_columns(
        headers_by_path,
        [
            *args.group_by,
            *args.pair_key,
            *base_filters,
            *candidate_filters,
        ],
    )
    resolved_eval = [
        (metric, resolve_metric_column(metric, "eval", headers_by_path), operator, value)
        for metric, operator, value in eval_requirements
    ]
    resolved_summary = [
        (metric, resolve_metric_column(metric, "summary", headers_by_path), operator, value)
        for metric, operator, value in summary_requirements
    ]
    resolved_report = [
        (metric, resolve_metric_column(metric, "report", headers_by_path), value)
        for metric, value in report_requirements
    ]

    out_rows, has_passing_group = summarize_groups(
        rows,
        group_by=args.group_by,
        pair_key=args.pair_key,
        base_filters=base_filters,
        candidate_filters=candidate_filters,
        eval_requirements=resolved_eval,
        summary_requirements=resolved_summary,
        report_requirements=resolved_report,
        passing_only=args.passing_only,
    )
    write_tsv(args.out, out_rows, preflight=preflight)
    print_output_path(args.out)
    return 1 if args.require_passing_group and not has_passing_group else 0


def read_inputs(paths: list[Path]) -> tuple[list[dict[str, str]], dict[Path, list[str]]]:
    rows: list[dict[str, str]] = []
    headers_by_path: dict[Path, list[str]] = {}
    seen: set[tuple[int, int]] = set()
    for path in paths:
        try:
            info = path.stat()
        except OSError as exc:
            raise SystemExit(f"{path}: {exc.strerror or exc}") from exc
        identity = info.st_dev, info.st_ino
        if identity in seen:
            continue
        seen.add(identity)
        headers, source_rows = read_wide_tsv(path)
        if "_source_path" in headers:
            raise SystemExit(f"{path}: reserved header '_source_path'")
        headers_by_path[path] = headers
        for row in source_rows:
            row["_source_path"] = str(path)
        rows.extend(source_rows)
    return rows, headers_by_path


def parse_delta_requirements(items: list[str], option_name: str) -> list[DeltaRequirement]:
    requirements: list[DeltaRequirement] = []
    for item in items:
        operator = ""
        if "<=" in item:
            operator = "<="
        elif ">=" in item:
            operator = ">="
        if not operator:
            raise SystemExit(f"expected KEY<=VALUE or KEY>=VALUE for {option_name}, got {item!r}")
        key, value_text = item.split(operator, 1)
        if not key:
            raise SystemExit(f"empty key in {option_name} {item!r}")
        requirements.append((key, operator, parse_finite_float(value_text, item, option_name)))
    return requirements


def parse_sum_requirements(items: list[str], option_name: str) -> list[SumRequirement]:
    requirements: list[SumRequirement] = []
    for item in items:
        if ">=" not in item:
            raise SystemExit(f"expected KEY>=VALUE for {option_name}, got {item!r}")
        key, value_text = item.split(">=", 1)
        if not key:
            raise SystemExit(f"empty key in {option_name} {item!r}")
        requirements.append((key, parse_finite_float(value_text, item, option_name)))
    return requirements


def parse_finite_float(value_text: str, item: str, option_name: str) -> float:
    try:
        value = float(value_text)
    except ValueError as exc:
        raise SystemExit(f"invalid numeric value in {option_name} {item!r}") from exc
    if not math.isfinite(value):
        raise SystemExit(f"non-finite value in {option_name} {item!r}")
    return value


def parse_filters(items: list[str], option_name: str) -> dict[str, str]:
    filters: dict[str, str] = {}
    for item in items:
        if "=" not in item:
            raise SystemExit(f"expected KEY=VALUE for {option_name}, got {item!r}")
        key, value = item.split("=", 1)
        if not key:
            raise SystemExit(f"empty key in {option_name} {item!r}")
        filters[key] = value
    return filters


def validate_columns(headers_by_path: dict[Path, list[str]], required_columns: list[str]) -> None:
    for path, headers in headers_by_path.items():
        missing = [column for column in required_columns if column not in headers]
        if missing:
            raise SystemExit(f"{path} is missing required columns: {', '.join(missing)}")


def resolve_metric_column(
    metric: str,
    source: str,
    headers_by_path: dict[Path, list[str]],
) -> str:
    if source in ("eval", "report"):
        return resolve_source_metric_column(metric, source, headers_by_path)

    # Raw summary gates replay the exact column, so prefer a common bare name.
    header_sets = [set(headers) for headers in headers_by_path.values()]
    candidates = [metric]
    prefix = f"{source}_"
    if not metric.startswith(prefix):
        candidates.append(f"{prefix}{metric}")
    for candidate in candidates:
        if all(candidate in headers for headers in header_sets):
            return candidate
    missing = [
        path
        for path, headers in headers_by_path.items()
        if not any(candidate in headers for candidate in candidates)
    ]
    # Each file may have a different spelling, with no column common to all.
    paths = ", ".join(map(str, missing or headers_by_path))
    raise SystemExit(
        f"{paths}: {source} metric column not found in every summary: {', '.join(candidates)}"
    )


def summarize_groups(
    rows: list[dict[str, str]],
    *,
    group_by: list[str],
    pair_key: list[str],
    base_filters: dict[str, str],
    candidate_filters: dict[str, str],
    eval_requirements: list[tuple[str, str, str, float]],
    summary_requirements: list[tuple[str, str, str, float]],
    report_requirements: list[tuple[str, str, float]],
    passing_only: bool,
) -> tuple[list[dict[str, str]], bool]:
    base_groups: dict[tuple[str, ...], list[dict[str, str]]] = {}
    candidate_groups: dict[tuple[str, ...], list[dict[str, str]]] = {}
    for row in rows:
        is_base = row_matches_filters(row, base_filters)
        is_candidate = row_matches_filters(row, candidate_filters)
        if not is_base and not is_candidate:
            continue
        key = group_key(row, group_by)
        if is_base:
            base_groups.setdefault(key, []).append(row)
        if is_candidate:
            candidate_groups.setdefault(key, []).append(row)

    out_rows: list[dict[str, str]] = []
    has_passing_group = False
    for key in sorted(base_groups.keys() | candidate_groups.keys()):
        base_group = base_groups.get(key, [])
        candidate_group = candidate_groups.get(key, [])
        base_index = index_rows(base_group, pair_key, side="baseline")
        candidate_index = index_rows(candidate_group, pair_key, side="candidate")
        paired_keys = sorted(set(base_index) & set(candidate_index))
        missing_base = sorted(set(candidate_index) - set(base_index))
        missing_candidate = sorted(set(base_index) - set(candidate_index))
        paired = [(base_index[item], candidate_index[item]) for item in paired_keys]
        group = format_group(key, group_by)
        paths = sorted(
            {row["_source_path"] for row in base_group}
            | {row["_source_path"] for row in candidate_group}
        )
        group_rows: list[dict[str, str]] = []
        for metric, column, operator, threshold in eval_requirements:
            group_rows.append(
                delta_requirement_row(
                    group,
                    "eval_sum_delta",
                    "eval",
                    metric,
                    column,
                    operator,
                    threshold,
                    paired,
                    missing_base,
                    missing_candidate,
                    group_by,
                    key,
                    paths,
                )
            )
        for metric, column, operator, threshold in summary_requirements:
            group_rows.append(
                delta_requirement_row(
                    group,
                    "summary_sum_delta",
                    "summary",
                    metric,
                    column,
                    operator,
                    threshold,
                    paired,
                    missing_base,
                    missing_candidate,
                    group_by,
                    key,
                    paths,
                )
            )
        for metric, column, minimum in report_requirements:
            group_rows.append(
                report_requirement_row(
                    group,
                    metric,
                    column,
                    minimum,
                    [candidate for _, candidate in paired],
                    len(paired),
                    missing_base,
                    missing_candidate,
                    group_by,
                    key,
                    paths,
                )
            )
        # Distinct keys can have the same display label. Decide before flattening.
        passes = bool(group_rows) and all(row["passes_requirement"] == "true" for row in group_rows)
        if passes:
            has_passing_group = True
        if passes or not passing_only:
            out_rows.extend(group_rows)
    out_rows.sort(key=rank_key)
    return out_rows, has_passing_group


def row_matches_filters(row: dict[str, str], filters: dict[str, str]) -> bool:
    return all(row.get(key, "") == value for key, value in filters.items())


def group_key(row: dict[str, str], group_by: list[str]) -> tuple[str, ...]:
    return tuple(row.get(column, "") for column in group_by)


def index_rows(
    rows: list[dict[str, str]], pair_key: list[str], *, side: str = "selected"
) -> dict[tuple[str, ...], dict[str, str]]:
    indexed: dict[tuple[str, ...], dict[str, str]] = {}
    for row in rows:
        key = tuple(row.get(column, "") for column in pair_key)
        if "" in key:
            missing = [column for column, value in zip(pair_key, key) if value == ""]
            source = row.get("_source_path")
            prefix = f"{source}: " if source else ""
            raise SystemExit(f"{prefix}{side} row missing key columns: {', '.join(missing)}")
        if key in indexed:
            raise SystemExit(f"duplicate pair key: {format_pair_key(pair_key, key)}")
        indexed[key] = row
    return indexed


def delta_requirement_row(
    group: str,
    row_type: str,
    source: str,
    metric: str,
    column: str,
    operator: str,
    threshold: float,
    paired: list[tuple[dict[str, str], dict[str, str]]],
    missing_base: list[tuple[str, ...]],
    missing_candidate: list[tuple[str, ...]],
    group_by: list[str],
    key: tuple[str, ...],
    source_paths: list[str],
) -> dict[str, str]:
    values = [
        (base, candidate)
        for base, candidate in (
            (parse_float(base_row.get(column, "")), parse_float(candidate_row.get(column, "")))
            for base_row, candidate_row in paired
        )
        if base is not None and candidate is not None
    ]
    base_values = [base for base, _ in values]
    candidate_values = [candidate for _, candidate in values]
    base_sum = sum(base_values)
    candidate_sum = sum(candidate_values)
    delta_sum = candidate_sum - base_sum
    delta_mean = mean([candidate - base for base, candidate in values])
    numeric_rows = len(values)
    passes = (
        bool(paired)
        and not missing_base
        and not missing_candidate
        and numeric_rows == len(paired)
        and math.isfinite(base_sum)
        and math.isfinite(candidate_sum)
        and math.isfinite(delta_sum)
        and math.isfinite(delta_mean)
        and delta_requirement_passes(delta_sum, operator, threshold)
    )
    comparison = f"{operator}{format_threshold(threshold)}"
    requirement_key = column if source == "summary" else metric
    requirement = f"{requirement_key}{comparison}"
    return make_row(
        group,
        row_type,
        source,
        metric,
        column,
        f"delta{comparison}",
        requirement if source == "summary" else "",
        requirement if source == "summary" else "",
        requirement if source == "eval" else "",
        "",
        passes,
        len(paired),
        len(missing_base),
        len(missing_candidate),
        numeric_rows,
        0,
        base_sum,
        candidate_sum,
        delta_sum,
        mean(base_values),
        mean(candidate_values),
        delta_mean,
        summary_filter_hint(group_by, key),
        source_paths,
    )


def report_requirement_row(
    group: str,
    metric: str,
    column: str,
    minimum: float,
    candidate_rows: list[dict[str, str]],
    paired_rows: int,
    missing_base: list[tuple[str, ...]],
    missing_candidate: list[tuple[str, ...]],
    group_by: list[str],
    key: tuple[str, ...],
    source_paths: list[str],
) -> dict[str, str]:
    values = [
        value
        for value in (parse_float(row.get(column, "")) for row in candidate_rows)
        if value is not None
    ]
    total = sum(values)
    passes = (
        paired_rows > 0
        and not missing_base
        and not missing_candidate
        and len(values) == paired_rows
        and math.isfinite(total)
        and total + 1e-12 >= minimum
    )
    comparison = f">={format_threshold(minimum)}"
    return make_row(
        group,
        "report_sum",
        "report",
        metric,
        column,
        f"sum{comparison}",
        "",
        "",
        "",
        f"{metric}{comparison}",
        passes,
        paired_rows,
        len(missing_base),
        len(missing_candidate),
        len(values),
        sum(1 for value in values if abs(value) > 0.0),
        math.nan,
        total,
        math.nan,
        math.nan,
        mean(values),
        math.nan,
        summary_filter_hint(group_by, key),
        source_paths,
    )


def make_row(
    group: str,
    row_type: str,
    source: str,
    metric: str,
    column: str,
    requirement: str,
    candidate_delta_gate: str,
    required_summary_sum_delta: str,
    required_eval_sum_delta: str,
    required_report_sum: str,
    passes: bool,
    paired_rows: int,
    missing_base: int,
    missing_candidate: int,
    numeric_rows: int,
    candidate_nonzero_rows: int,
    base_sum: float,
    candidate_sum: float,
    delta_sum: float,
    base_mean: float,
    candidate_mean: float,
    delta_mean: float,
    summary_filters: str,
    source_paths: list[str],
) -> dict[str, str]:
    return {
        "group": group,
        "row_type": row_type,
        "source": source,
        "metric": metric,
        "metric_column": column,
        "requirement": requirement,
        "candidate_delta_gate": candidate_delta_gate,
        "required_summary_sum_delta": required_summary_sum_delta,
        "required_eval_sum_delta": required_eval_sum_delta,
        "required_report_sum": required_report_sum,
        "passes_requirement": str(passes).lower(),
        "paired_rows": str(paired_rows),
        "missing_baseline_rows": str(missing_base),
        "missing_candidate_rows": str(missing_candidate),
        "numeric_rows": str(numeric_rows),
        "candidate_nonzero_rows": str(candidate_nonzero_rows),
        "base_sum": format_number(base_sum),
        "candidate_sum": format_number(candidate_sum),
        "delta_sum": format_number(delta_sum),
        "base_mean": format_number(base_mean),
        "candidate_mean": format_number(candidate_mean),
        "delta_mean": format_number(delta_mean),
        "summary_filters": summary_filters,
        "source_paths": ",".join(source_paths),
    }


def delta_requirement_passes(delta: float, operator: str, threshold: float) -> bool:
    if operator == "<=":
        return delta <= threshold + 1e-12
    if operator == ">=":
        return delta + 1e-12 >= threshold
    raise ValueError(f"unknown delta operator: {operator}")


def rank_key(row: dict[str, str]) -> tuple[int, str, str, str]:
    passes_rank = 0 if row["passes_requirement"] == "true" else 1
    return (passes_rank, row["group"], row["source"], row["metric"])


def format_group(key: tuple[str, ...], group_by: list[str]) -> str:
    if not group_by:
        return "all"
    return ",".join(f"{column}={value}" for column, value in zip(group_by, key))


def format_pair_key(pair_key: list[str], key: tuple[str, ...]) -> str:
    return ",".join(f"{column}={value}" for column, value in zip(pair_key, key))


def parse_float(value: str) -> float | None:
    if value == "":
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    return parsed if math.isfinite(parsed) else None


def mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else math.nan


def format_number(value: float) -> str:
    value = float(value)
    if not math.isfinite(value):
        return ""
    if value.is_integer():
        return str(int(value))
    return f"{value:.12g}"


def write_tsv(
    path: Path, rows: list[dict[str, str]], *, preflight: ReportDestination | None = None
) -> None:
    try:
        # A missing directory before ".." can hide a dangling output symlink.
        # Resolve only the parent so the final link remains visible before mkdir.
        entry = path.parent.resolve() / path.name if ".." in path.parts else path
        if (entry.exists() or entry.is_symlink()) and not entry.is_file():
            raise SystemExit(f"--out {path}: not a regular file")
    except (OSError, RuntimeError) as exc:
        reason = exc.strerror if isinstance(exc, OSError) and exc.strerror else str(exc)
        raise SystemExit(f"--out {path}: {reason}") from exc
    write_report_tsv(path, FIELDNAMES, rows, lf_records=True, preflight=preflight)


if __name__ == "__main__":
    raise SystemExit(main())
