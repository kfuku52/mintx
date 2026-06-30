#!/usr/bin/env python3
"""Aggregate boundary-join candidate threshold sweeps across runs."""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path


COUNT_FIELDS = [
    "records",
    "kept_records",
    "dropped_records",
    "positive_records",
    "kept_positive_records",
    "dropped_positive_records",
    "rejected_records",
    "kept_rejected_records",
    "dropped_rejected_records",
    "unknown_records",
    "kept_unknown_records",
    "dropped_unknown_records",
    "truth_evaluated_records",
    "kept_truth_evaluated_records",
    "dropped_truth_evaluated_records",
    "truth_supported_records",
    "kept_truth_supported_records",
    "dropped_truth_supported_records",
    "truth_contained_records",
    "kept_truth_contained_records",
    "dropped_truth_contained_records",
    "truth_uncontained_records",
    "kept_truth_uncontained_records",
    "dropped_truth_uncontained_records",
    "truth_unknown_records",
    "kept_truth_unknown_records",
    "dropped_truth_unknown_records",
    "accepted_records",
    "accepted_kept",
    "accepted_dropped",
    "rescued_records",
    "rescued_kept",
    "rescued_dropped",
    "selected_records",
    "selected_kept",
    "selected_dropped",
    "no_containment_rejected_records",
    "no_containment_rejected_kept",
    "no_containment_rejected_dropped",
    "selection_rejected_records",
    "selection_rejected_kept",
    "selection_rejected_dropped",
    "fit_rejected_records",
    "fit_rejected_kept",
    "fit_rejected_dropped",
]

RATE_FIELDS = [
    ("kept_record_fraction", "kept_records", "records"),
    ("positive_recall", "kept_positive_records", "positive_records"),
    ("rejected_drop_rate", "dropped_rejected_records", "rejected_records"),
    ("unknown_drop_rate", "dropped_unknown_records", "unknown_records"),
    ("truth_evaluated_drop_rate", "dropped_truth_evaluated_records", "truth_evaluated_records"),
    ("truth_supported_recall", "kept_truth_supported_records", "truth_supported_records"),
    ("truth_contained_recall", "kept_truth_contained_records", "truth_contained_records"),
    ("truth_uncontained_drop_rate", "dropped_truth_uncontained_records", "truth_uncontained_records"),
]

BASE_FIELDS = [
    "group",
    "threshold",
    "recommended",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "runs",
    "input_rows",
    "source_paths",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--matrix",
        action="append",
        default=[],
        help="matrix.tsv path, or LABEL=PATH; may be repeated",
    )
    parser.add_argument(
        "--summary",
        action="append",
        default=[],
        help="summary.tsv/panel_summary.tsv path, or LABEL=PATH; may be repeated",
    )
    parser.add_argument(
        "--sweep",
        action="append",
        default=[],
        help="candidate sweep TSV path, or LABEL=PATH; may be repeated",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--per-run-out",
        type=Path,
        help="optional normalized per-run threshold rows used in the aggregate",
    )
    parser.add_argument(
        "--group-by",
        choices=["all", "variant", "matrix_label", "sweep_label", "columns"],
        default="variant",
        help="aggregation group; default keeps matrix variants separate",
    )
    parser.add_argument(
        "--group-column",
        action="append",
        default=[],
        help="input summary/matrix column used when --group-by columns; may be repeated",
    )
    parser.add_argument(
        "--threshold",
        action="append",
        type=float,
        default=[],
        help="threshold to keep; may be repeated",
    )
    parser.add_argument(
        "--thresholds",
        help="comma-separated thresholds to keep",
    )
    parser.add_argument(
        "--fail-on-missing",
        action="store_true",
        help="return non-zero if a matrix row points to a missing or failed sweep",
    )
    parser.add_argument(
        "--recommend",
        action="store_true",
        help="rank threshold rows by conservative truth/status retention constraints",
    )
    parser.add_argument(
        "--min-positive-recall",
        type=float,
        default=1.0,
        help="minimum retained accepted/rescued/selected status fraction for recommendation",
    )
    parser.add_argument(
        "--min-truth-supported-recall",
        type=float,
        default=1.0,
        help="minimum retained truth-supported fraction for recommendation",
    )
    parser.add_argument(
        "--min-truth-contained-recall",
        type=float,
        default=1.0,
        help="minimum retained truth-contained fraction for recommendation",
    )
    parser.add_argument(
        "--min-records",
        type=float,
        default=0.0,
        help="minimum total candidate records required for recommendation",
    )
    parser.add_argument(
        "--min-truth-supported-records",
        type=float,
        default=0.0,
        help="minimum truth-supported candidate records required for recommendation",
    )
    parser.add_argument(
        "--min-truth-uncontained-records",
        type=float,
        default=0.0,
        help="minimum truth-uncontained candidate records required for recommendation",
    )
    args = parser.parse_args()

    rows, skipped = collect_rows(args.matrix, args.summary, args.sweep)
    thresholds = selected_thresholds(args.threshold, args.thresholds)
    if thresholds:
        rows = [row for row in rows if threshold_is_selected(row, thresholds)]
    aggregate_rows = aggregate(rows, args.group_by, args.group_column)
    if args.recommend:
        annotate_recommendations(aggregate_rows, args)
    write_tsv(args.out, aggregate_rows, aggregate_fieldnames(aggregate_rows))
    if args.per_run_out:
        write_tsv(args.per_run_out, rows, per_run_fieldnames(rows))
    if skipped:
        for message in skipped:
            print(message, file=sys.stderr)
    if skipped and args.fail_on_missing:
        return 1
    print(args.out)
    return 0


def collect_rows(
    matrix_specs: list[str],
    summary_specs: list[str],
    sweep_specs: list[str],
) -> tuple[list[dict[str, str]], list[str]]:
    rows: list[dict[str, str]] = []
    skipped: list[str] = []
    for spec in matrix_specs:
        label, matrix_path = parse_input_spec(spec)
        matrix_rows, matrix_skipped = rows_from_summary_table(label, matrix_path)
        rows.extend(matrix_rows)
        skipped.extend(matrix_skipped)
    for spec in summary_specs:
        label, summary_path = parse_input_spec(spec)
        summary_rows, summary_skipped = rows_from_summary_table(label, summary_path)
        rows.extend(summary_rows)
        skipped.extend(summary_skipped)
    for spec in sweep_specs:
        label, sweep_path = parse_input_spec(spec)
        rows.extend(rows_from_sweep(label, "", "", sweep_path, {}))
    return rows, skipped


def rows_from_summary_table(label: str, summary_path: Path) -> tuple[list[dict[str, str]], list[str]]:
    rows: list[dict[str, str]] = []
    skipped: list[str] = []
    with summary_path.open(newline="") as handle:
        for index, summary_row in enumerate(csv.DictReader(handle, delimiter="\t"), start=1):
            status = summary_row.get("boundary_join_candidate_sweep_status", "")
            row_label = row_description(summary_row)
            if status and status != "ok":
                skipped.append(
                    f"skipping summary={summary_path} row={index} {row_label}: "
                    f"sweep_status={status}"
                )
                continue
            raw_sweep = summary_row.get("boundary_join_candidate_sweep", "")
            if not raw_sweep:
                continue
            sweep_path = resolve_existing_path(raw_sweep, summary_path.parent)
            if not sweep_path.is_file():
                skipped.append(
                    f"skipping summary={summary_path} row={index} {row_label}: "
                    f"missing_sweep={raw_sweep}"
                )
                continue
            context = {f"_row_{key}": value for key, value in summary_row.items()}
            rows.extend(
                rows_from_sweep(
                    label,
                    str(summary_path),
                    summary_row.get("variant", "") or summary_row.get("compare_variant", ""),
                    sweep_path,
                    context,
                )
            )
    return rows, skipped


def rows_from_sweep(
    matrix_label: str,
    matrix_path: str,
    variant: str,
    sweep_path: Path,
    context: dict[str, str],
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with sweep_path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            copied = dict(row)
            copied["_matrix_label"] = matrix_label
            copied["_matrix_path"] = matrix_path
            copied["_variant"] = variant
            copied["_sweep_path"] = str(sweep_path)
            copied.update(context)
            copied["_run_key"] = "|".join(
                [
                    matrix_label,
                    matrix_path,
                    variant,
                    str(sweep_path),
                    copied.get("label", ""),
                    copied.get("source", ""),
                ]
            )
            rows.append(copied)
    return rows


def row_description(row: dict[str, str]) -> str:
    parts = []
    for key in ["variant", "compare_variant", "tool", "species", "scenario", "sample_id", "seed"]:
        value = row.get(key, "")
        if value:
            parts.append(f"{key}={value}")
    return " ".join(parts)


def aggregate(
    rows: list[dict[str, str]],
    group_by: str,
    group_columns: list[str],
) -> list[dict[str, str]]:
    grouped: dict[tuple[str, float], list[dict[str, str]]] = {}
    for row in rows:
        threshold = parse_float(row.get("threshold", ""))
        if threshold is None:
            continue
        grouped.setdefault((group_value(row, group_by, group_columns), threshold), []).append(row)

    output: list[dict[str, str]] = []
    for (group, threshold), group_rows in sorted(grouped.items(), key=lambda item: (item[0][0], item[0][1])):
        sums = {field: sum_int_field(group_rows, field) for field in COUNT_FIELDS}
        result = {
            "group": group,
            "threshold": format_number(threshold),
            "runs": str(len({row["_run_key"] for row in group_rows})),
            "input_rows": str(len(group_rows)),
            "source_paths": ";".join(sorted({row["_sweep_path"] for row in group_rows})),
        }
        for field in COUNT_FIELDS:
            if sums[field] != 0 or any(field in row for row in group_rows):
                result[field] = format_number(sums[field])
        for rate_field, numerator, denominator in RATE_FIELDS:
            result[rate_field] = format_rate(sums[numerator], sums[denominator])
        output.append(result)
    return output


def annotate_recommendations(rows: list[dict[str, str]], args: argparse.Namespace) -> None:
    by_group: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        by_group.setdefault(row["group"], []).append(row)
    for group_rows in by_group.values():
        scored: list[tuple[tuple[float, ...], dict[str, str]]] = []
        for row in group_rows:
            status, reasons = recommendation_status(row, args)
            score = recommendation_score(row)
            row["recommended"] = "false"
            row["recommendation_rank"] = ""
            row["recommendation_status"] = status
            row["recommendation_reason"] = ";".join(reasons)
            row["recommendation_score"] = format_number(score[0])
            if status == "candidate":
                scored.append((score, row))
        for rank, (_score, row) in enumerate(sorted(scored, key=lambda item: item[0], reverse=True), start=1):
            row["recommendation_rank"] = str(rank)
            if rank == 1:
                row["recommended"] = "true"
                row["recommendation_status"] = "recommended"


def recommendation_status(row: dict[str, str], args: argparse.Namespace) -> tuple[str, list[str]]:
    reasons: list[str] = []
    if (parse_float(row.get("records")) or 0.0) < args.min_records:
        reasons.append("records_below_min")
    if (parse_float(row.get("truth_supported_records")) or 0.0) < args.min_truth_supported_records:
        reasons.append("truth_supported_below_min")
    if (parse_float(row.get("truth_uncontained_records")) or 0.0) < args.min_truth_uncontained_records:
        reasons.append("truth_uncontained_below_min")
    if not rate_at_least(row, "kept_positive_records", "positive_records", args.min_positive_recall):
        reasons.append("positive_recall_below_min")
    if not rate_at_least(
        row,
        "kept_truth_supported_records",
        "truth_supported_records",
        args.min_truth_supported_recall,
    ):
        reasons.append("truth_supported_recall_below_min")
    if not rate_at_least(
        row,
        "kept_truth_contained_records",
        "truth_contained_records",
        args.min_truth_contained_recall,
    ):
        reasons.append("truth_contained_recall_below_min")
    if reasons:
        return "rejected", reasons
    return "candidate", ["passes_constraints"]


def recommendation_score(row: dict[str, str]) -> tuple[float, float, float, float]:
    truth_uncontained_drop = parse_float(row.get("truth_uncontained_drop_rate")) or 0.0
    rejected_drop = parse_float(row.get("rejected_drop_rate")) or 0.0
    dropped_records = parse_float(row.get("dropped_records")) or 0.0
    threshold = parse_float(row.get("threshold")) or 0.0
    return (truth_uncontained_drop, rejected_drop, dropped_records, -threshold)


def rate_at_least(row: dict[str, str], numerator_key: str, denominator_key: str, minimum: float) -> bool:
    denominator = parse_float(row.get(denominator_key))
    if denominator is None or denominator == 0:
        return True
    numerator = parse_float(row.get(numerator_key)) or 0.0
    return numerator / denominator >= minimum


def group_value(row: dict[str, str], group_by: str, group_columns: list[str]) -> str:
    if group_by == "all":
        return "all"
    if group_by == "variant":
        return row.get("_variant") or "direct"
    if group_by == "matrix_label":
        return row.get("_matrix_label") or "direct"
    if group_by == "sweep_label":
        return row.get("label") or "unknown"
    if group_by == "columns":
        columns = group_columns or ["tool", "scenario", "species", "variant", "compare_variant"]
        parts = [f"{column}={row.get(f'_row_{column}', '')}" for column in columns]
        return "|".join(parts)
    raise ValueError(f"unknown group_by: {group_by}")


def selected_thresholds(repeated: list[float], csv_value: str | None) -> list[float]:
    thresholds = list(repeated)
    if csv_value:
        for token in csv_value.split(","):
            stripped = token.strip()
            if stripped:
                thresholds.append(float(stripped))
    return thresholds


def threshold_is_selected(row: dict[str, str], thresholds: list[float]) -> bool:
    value = parse_float(row.get("threshold", ""))
    if value is None:
        return False
    return any(math.isclose(value, threshold, rel_tol=0.0, abs_tol=1e-12) for threshold in thresholds)


def sum_int_field(rows: list[dict[str, str]], field: str) -> float:
    total = 0.0
    for row in rows:
        value = parse_float(row.get(field, ""))
        if value is not None:
            total += value
    return total


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.parent.name or path.stem, path


def resolve_existing_path(value: str, relative_to: Path) -> Path:
    path = Path(value)
    if path.is_file():
        return path
    joined = relative_to / value
    if joined.is_file():
        return joined
    return path


def parse_float(value: object) -> float | None:
    if value in (None, ""):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(number):
        return None
    return number


def format_rate(numerator: float, denominator: float) -> str:
    if denominator == 0:
        return ""
    return format_number(numerator / denominator)


def format_number(value: float) -> str:
    return f"{value:.12g}"


def aggregate_fieldnames(rows: list[dict[str, str]]) -> list[str]:
    present = {key for row in rows for key in row}
    ordered = list(BASE_FIELDS)
    for field in COUNT_FIELDS:
        if field in present:
            ordered.append(field)
    for field, _, _ in RATE_FIELDS:
        if field in present:
            ordered.append(field)
    ordered.extend(sorted(present - set(ordered)))
    return ordered


def per_run_fieldnames(rows: list[dict[str, str]]) -> list[str]:
    preferred = [
        "_matrix_label",
        "_variant",
        "label",
        "threshold",
        "_matrix_path",
        "_sweep_path",
    ] + COUNT_FIELDS
    present = {key for row in rows for key in row}
    ordered = [field for field in preferred if field in present]
    ordered.extend(sorted(present - set(ordered)))
    return ordered


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
