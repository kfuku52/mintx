#!/usr/bin/env python3
"""Guard replay assembly metrics against the baseline assembly."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


SUMMARY_FIELDS = [
    "guard_status",
    "baseline_full_contained",
    "replay_full_contained",
    "delta_full_contained",
    "baseline_full",
    "replay_full",
    "delta_full",
    "baseline_chimeric_rate",
    "replay_chimeric_rate",
    "delta_chimeric_rate",
    "baseline_uncontained",
    "replay_uncontained",
    "delta_uncontained",
    "required_min_full_contained_increase",
    "required_max_chimeric_rate_increase",
    "required_max_uncontained_increase",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-eval", required=True, type=Path)
    parser.add_argument("--replay-eval", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--min-full-contained-increase", type=float, default=0.0)
    parser.add_argument("--max-chimeric-rate-increase", type=float, default=0.0)
    parser.add_argument("--max-uncontained-increase", type=int, default=0)
    parser.add_argument("--fail-on-guard-fail", action="store_true")
    args = parser.parse_args()

    baseline = metric_map(args.baseline_eval)
    replay = metric_map(args.replay_eval)
    row = summary_row(baseline, replay, args)
    write_tsv(args.summary_out, [row], SUMMARY_FIELDS)
    if args.fail_on_guard_fail and row["guard_status"] != "pass":
        return 1
    return 0


def summary_row(
    baseline: dict[str, str],
    replay: dict[str, str],
    args: argparse.Namespace,
) -> dict[str, str]:
    baseline_full_contained = metric_float(
        baseline,
        "full_interval_or_truth_contained_recall",
        "eval_full_interval_or_truth_contained_recall",
    )
    replay_full_contained = metric_float(
        replay,
        "full_interval_or_truth_contained_recall",
        "eval_full_interval_or_truth_contained_recall",
    )
    baseline_full = metric_float(baseline, "full_transcript_recall", "eval_full_transcript_recall")
    replay_full = metric_float(replay, "full_transcript_recall", "eval_full_transcript_recall")
    baseline_chimeric = metric_float(baseline, "path_chimeric_rate", "eval_path_chimeric_rate")
    replay_chimeric = metric_float(replay, "path_chimeric_rate", "eval_path_chimeric_rate")
    baseline_uncontained = metric_int(baseline, "uncontained_contigs", "eval_uncontained_contigs")
    replay_uncontained = metric_int(replay, "uncontained_contigs", "eval_uncontained_contigs")

    delta_full_contained = replay_full_contained - baseline_full_contained
    delta_full = replay_full - baseline_full
    delta_chimeric = replay_chimeric - baseline_chimeric
    delta_uncontained = replay_uncontained - baseline_uncontained
    guard_ok = (
        delta_full_contained >= args.min_full_contained_increase
        and delta_chimeric <= args.max_chimeric_rate_increase
        and delta_uncontained <= args.max_uncontained_increase
    )
    return {
        "guard_status": "pass" if guard_ok else "fail",
        "baseline_full_contained": format_float(baseline_full_contained),
        "replay_full_contained": format_float(replay_full_contained),
        "delta_full_contained": format_float(delta_full_contained),
        "baseline_full": format_float(baseline_full),
        "replay_full": format_float(replay_full),
        "delta_full": format_float(delta_full),
        "baseline_chimeric_rate": format_float(baseline_chimeric),
        "replay_chimeric_rate": format_float(replay_chimeric),
        "delta_chimeric_rate": format_float(delta_chimeric),
        "baseline_uncontained": str(baseline_uncontained),
        "replay_uncontained": str(replay_uncontained),
        "delta_uncontained": str(delta_uncontained),
        "required_min_full_contained_increase": format_float(args.min_full_contained_increase),
        "required_max_chimeric_rate_increase": format_float(args.max_chimeric_rate_increase),
        "required_max_uncontained_increase": str(args.max_uncontained_increase),
    }


def metric_map(path: Path) -> dict[str, str]:
    rows = read_tsv(path)
    if not rows:
        return {}
    if "metric" in rows[0] and "value" in rows[0]:
        return {row["metric"]: row["value"] for row in rows}
    return rows[0]


def metric_float(metrics: dict[str, str], *names: str) -> float:
    for name in names:
        if name in metrics:
            return parse_float(metrics[name])
    return 0.0


def metric_int(metrics: dict[str, str], *names: str) -> int:
    for name in names:
        if name in metrics:
            return int(parse_float(metrics[name]))
    return 0


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def parse_float(raw: str) -> float:
    try:
        return float(raw)
    except ValueError:
        return 0.0


def format_float(value: float) -> str:
    return f"{value:.15g}"


if __name__ == "__main__":
    raise SystemExit(main())
