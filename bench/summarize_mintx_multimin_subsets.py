#!/usr/bin/env python3
"""Aggregate MinTx multi-min-count subset sweeps across runs."""

from __future__ import annotations

import argparse
import csv
import statistics
from pathlib import Path


FIELDS = [
    "subset",
    "subset_size",
    "selection_rank",
    "recommended",
    "selection_status",
    "selection_reason",
    "runs",
    "ok_runs",
    "failed_runs",
    "passes_thresholds",
    "min_full_recall_delta",
    "mean_full_recall_delta",
    "max_full_recall_delta",
    "min_kmer_precision_delta",
    "mean_kmer_precision_delta",
    "max_uncontained_delta",
    "mean_seconds_vs_full",
    "min_seconds_vs_full",
    "max_seconds_vs_full",
    "mean_rss_vs_full",
    "min_rss_vs_full",
    "max_rss_vs_full",
    "mean_output_records_vs_full",
    "mean_output_bases_vs_full",
    "min_eval_full_interval_or_truth_contained_recall",
    "mean_eval_full_interval_or_truth_contained_recall",
    "min_eval_kmer_precision",
    "max_eval_uncontained_contigs",
    "labels",
    "source_paths",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        action="append",
        nargs=2,
        metavar=("LABEL", "PATH"),
        required=True,
        help="label and path to a subset_summary.tsv; may be repeated",
    )
    parser.add_argument("--out", required=True)
    parser.add_argument(
        "--max-recall-loss",
        type=float,
        default=0.0,
        help="allowed loss relative to each run's full subset",
    )
    parser.add_argument(
        "--max-precision-loss",
        type=float,
        default=0.0,
        help="allowed k-mer precision loss relative to each run's full subset",
    )
    parser.add_argument(
        "--max-uncontained-delta",
        type=float,
        default=0.0,
        help="allowed increase in uncontained records relative to each run's full subset",
    )
    args = parser.parse_args()

    inputs = [(label, Path(path)) for label, path in args.summary]
    rows = aggregate(inputs, args.max_recall_loss, args.max_precision_loss, args.max_uncontained_delta)
    write_tsv(Path(args.out), rows)
    print(args.out)
    return 1 if any(row["failed_runs"] != "0" for row in rows) else 0


def aggregate(
    inputs: list[tuple[str, Path]],
    max_recall_loss: float,
    max_precision_loss: float,
    max_uncontained_delta: float,
) -> list[dict[str, str]]:
    by_subset: dict[str, list[dict[str, str]]] = {}
    for label, path in inputs:
        for row in read_rows(path):
            row = dict(row)
            row["_label"] = label
            row["_source_path"] = str(path)
            by_subset.setdefault(row.get("subset", ""), []).append(row)

    out_rows = [
        summarize_subset(
            subset,
            rows,
            expected_runs=len(inputs),
            max_recall_loss=max_recall_loss,
            max_precision_loss=max_precision_loss,
            max_uncontained_delta=max_uncontained_delta,
        )
        for subset, rows in by_subset.items()
        if subset
    ]
    out_rows = sorted(out_rows, key=rank_key)
    annotate_selection(
        out_rows,
        max_recall_loss=max_recall_loss,
        max_precision_loss=max_precision_loss,
        max_uncontained_delta=max_uncontained_delta,
    )
    return out_rows


def summarize_subset(
    subset: str,
    rows: list[dict[str, str]],
    expected_runs: int,
    max_recall_loss: float,
    max_precision_loss: float,
    max_uncontained_delta: float,
) -> dict[str, str]:
    ok_rows = [row for row in rows if row.get("status") == "ok"]
    failed_runs = expected_runs - len(ok_rows)
    recall_deltas = values(ok_rows, "full_recall_delta")
    precision_deltas = values(ok_rows, "kmer_precision_delta")
    uncontained_deltas = values(ok_rows, "uncontained_delta")
    passes = (
        failed_runs == 0
        and min_or_none(recall_deltas, default=float("-inf")) >= -max_recall_loss
        and min_or_none(precision_deltas, default=0.0) >= -max_precision_loss
        and max_or_none(uncontained_deltas, default=0.0) <= max_uncontained_delta
    )
    labels = sorted(row["_label"] for row in rows)
    paths = sorted(set(row["_source_path"] for row in rows))
    return {
        "subset": subset,
        "subset_size": first_nonempty(rows, "subset_size"),
        "runs": str(expected_runs),
        "ok_runs": str(len(ok_rows)),
        "failed_runs": str(failed_runs),
        "passes_thresholds": str(passes).lower(),
        "min_full_recall_delta": stat_value(recall_deltas, min),
        "mean_full_recall_delta": mean_value(recall_deltas),
        "max_full_recall_delta": stat_value(recall_deltas, max),
        "min_kmer_precision_delta": stat_value(precision_deltas, min),
        "mean_kmer_precision_delta": mean_value(precision_deltas),
        "max_uncontained_delta": stat_value(uncontained_deltas, max),
        "mean_seconds_vs_full": mean_value(values(ok_rows, "seconds_vs_full")),
        "min_seconds_vs_full": stat_value(values(ok_rows, "seconds_vs_full"), min),
        "max_seconds_vs_full": stat_value(values(ok_rows, "seconds_vs_full"), max),
        "mean_rss_vs_full": mean_value(values(ok_rows, "rss_vs_full")),
        "min_rss_vs_full": stat_value(values(ok_rows, "rss_vs_full"), min),
        "max_rss_vs_full": stat_value(values(ok_rows, "rss_vs_full"), max),
        "mean_output_records_vs_full": mean_value(values(ok_rows, "output_records_vs_full")),
        "mean_output_bases_vs_full": mean_value(values(ok_rows, "output_bases_vs_full")),
        "min_eval_full_interval_or_truth_contained_recall": stat_value(
            values(ok_rows, "eval_full_interval_or_truth_contained_recall"), min
        ),
        "mean_eval_full_interval_or_truth_contained_recall": mean_value(
            values(ok_rows, "eval_full_interval_or_truth_contained_recall")
        ),
        "min_eval_kmer_precision": stat_value(values(ok_rows, "eval_kmer_precision"), min),
        "max_eval_uncontained_contigs": stat_value(values(ok_rows, "eval_uncontained_contigs"), max),
        "labels": ",".join(labels),
        "source_paths": ",".join(paths),
    }


def rank_key(row: dict[str, str]) -> tuple[int, float, float, float, int, str]:
    passes_rank = 0 if row["passes_thresholds"] == "true" else 1
    recall = parse_float(row.get("min_full_recall_delta"))
    seconds = parse_float(row.get("mean_seconds_vs_full"))
    rss = parse_float(row.get("mean_rss_vs_full"))
    size = int(row.get("subset_size") or 0)
    return (
        passes_rank,
        seconds if seconds is not None else float("inf"),
        rss if rss is not None else float("inf"),
        -(recall if recall is not None else float("-inf")),
        size,
        row["subset"],
    )


def annotate_selection(
    rows: list[dict[str, str]],
    max_recall_loss: float,
    max_precision_loss: float,
    max_uncontained_delta: float,
) -> None:
    rank = 1
    recommended_assigned = False
    for row in rows:
        if is_full_reference(row):
            row["selection_rank"] = ""
            row["recommended"] = "false"
            row["selection_status"] = "full_reference"
            row["selection_reason"] = "full_count_subset_reference"
            continue

        row["selection_rank"] = str(rank)
        rank += 1
        reasons = threshold_reasons(
            row,
            max_recall_loss=max_recall_loss,
            max_precision_loss=max_precision_loss,
            max_uncontained_delta=max_uncontained_delta,
        )
        if reasons:
            row["recommended"] = "false"
            row["selection_status"] = "rejected"
            row["selection_reason"] = ",".join(reasons)
            continue

        if not recommended_assigned:
            row["recommended"] = "true"
            row["selection_status"] = "recommended"
            row["selection_reason"] = "first_passing_nonfull_by_rank"
            recommended_assigned = True
        else:
            row["recommended"] = "false"
            row["selection_status"] = "passing_candidate"
            row["selection_reason"] = "passes_thresholds"


def is_full_reference(row: dict[str, str]) -> bool:
    return (
        is_zero(row.get("min_full_recall_delta"))
        and is_zero(row.get("mean_full_recall_delta"))
        and is_zero(row.get("max_full_recall_delta"))
        and is_one(row.get("mean_seconds_vs_full"))
        and is_one(row.get("mean_rss_vs_full"))
        and is_one(row.get("mean_output_records_vs_full"))
        and is_one(row.get("mean_output_bases_vs_full"))
    )


def threshold_reasons(
    row: dict[str, str],
    max_recall_loss: float,
    max_precision_loss: float,
    max_uncontained_delta: float,
) -> list[str]:
    reasons: list[str] = []
    failed_runs = parse_float(row.get("failed_runs"))
    if failed_runs is not None and failed_runs > 0:
        reasons.append("missing_or_failed_runs")
    if below(row, "min_full_recall_delta", -max_recall_loss):
        reasons.append("full_recall_loss")
    if below(row, "min_kmer_precision_delta", -max_precision_loss):
        reasons.append("kmer_precision_loss")
    if above(row, "max_uncontained_delta", max_uncontained_delta):
        reasons.append("uncontained_increase")
    if row.get("passes_thresholds") == "false" and not reasons:
        reasons.append("threshold_failed")
    return reasons


def below(row: dict[str, str], field: str, threshold: float) -> bool:
    value = parse_float(row.get(field))
    return value is not None and value < threshold


def above(row: dict[str, str], field: str, threshold: float) -> bool:
    value = parse_float(row.get(field))
    return value is not None and value > threshold


def is_zero(value: str | None) -> bool:
    parsed = parse_float(value)
    return parsed is not None and abs(parsed) <= 1e-12


def is_one(value: str | None) -> bool:
    parsed = parse_float(value)
    return parsed is not None and abs(parsed - 1.0) <= 1e-12


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def values(rows: list[dict[str, str]], key: str) -> list[float]:
    parsed = [parse_float(row.get(key)) for row in rows]
    return [value for value in parsed if value is not None]


def first_nonempty(rows: list[dict[str, str]], key: str) -> str:
    for row in rows:
        value = row.get(key)
        if value not in (None, ""):
            return str(value)
    return ""


def stat_value(items: list[float], fn) -> str:
    if not items:
        return ""
    return format_number(fn(items))


def mean_value(items: list[float]) -> str:
    if not items:
        return ""
    return format_number(statistics.mean(items))


def min_or_none(items: list[float], default: float) -> float:
    return min(items) if items else default


def max_or_none(items: list[float], default: float) -> float:
    return max(items) if items else default


def parse_float(value: str | None) -> float | None:
    if value in (None, ""):
        return None
    try:
        return float(value)
    except ValueError:
        return None


def format_number(value: float) -> str:
    return f"{value:.12g}"


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
