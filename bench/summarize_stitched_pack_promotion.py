#!/usr/bin/env python3
"""Combine gene/isoform leaderboard metrics with stitched-pack safety gates."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


FIELDS = [
    "baseline_label",
    "candidate_label",
    "baseline_complete_recall",
    "candidate_complete_recall",
    "delta_complete_recall",
    "baseline_single_record_supported_tx",
    "candidate_single_record_supported_tx",
    "delta_single_record_supported_tx",
    "baseline_records_per_supported_tx",
    "candidate_records_per_supported_tx",
    "delta_records_per_supported_tx",
    "baseline_extra_records_per_supported_tx",
    "candidate_extra_records_per_supported_tx",
    "delta_extra_records_per_supported_tx",
    "baseline_purity",
    "candidate_purity",
    "baseline_split",
    "candidate_split",
    "safety_gate_pass",
    "safety_stitched_records",
    "safety_multi_truth_gene_records",
    "safety_multi_truth_gene_fraction",
    "safety_mean_transcript_kmer_fraction_weighted",
    "promote",
    "reasons",
]


METRIC_COMPLETE = "mean_eval_gene_isoform_coverage_hit_called_truth_transcript_recall"
METRIC_SINGLE = "mean_eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction"
METRIC_RECORDS = "mean_eval_gene_isoform_coverage_hit_mean_records_per_supported_transcript"
METRIC_EXTRA = "mean_eval_gene_isoform_coverage_hit_mean_extra_records_per_supported_transcript"
METRIC_PURITY = "mean_eval_gene_isoform_coverage_hit_output_gene_group_purity"
METRIC_SPLIT = "mean_eval_gene_isoform_coverage_hit_truth_gene_split_rate"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--leaderboard", required=True, type=Path)
    parser.add_argument("--baseline-label", required=True)
    parser.add_argument("--candidate-label", required=True)
    parser.add_argument("--safety-summary", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--min-single-record-delta", type=float, default=0.0)
    args = parser.parse_args()

    leaderboard = {row["tool_label"]: row for row in read_tsv(args.leaderboard)}
    if args.baseline_label not in leaderboard:
        parser.error(f"missing --baseline-label in leaderboard: {args.baseline_label}")
    if args.candidate_label not in leaderboard:
        parser.error(f"missing --candidate-label in leaderboard: {args.candidate_label}")

    baseline = leaderboard[args.baseline_label]
    candidate = leaderboard[args.candidate_label]
    safety = read_tsv(args.safety_summary)[0]
    row = summarize(args, baseline, candidate, safety)
    write_tsv(args.out, [row], FIELDS)
    print(args.out)
    return 0


def summarize(
    args: argparse.Namespace,
    baseline: dict[str, str],
    candidate: dict[str, str],
    safety: dict[str, str],
) -> dict[str, str]:
    baseline_complete = as_float(baseline[METRIC_COMPLETE])
    candidate_complete = as_float(candidate[METRIC_COMPLETE])
    baseline_single = as_float(baseline[METRIC_SINGLE])
    candidate_single = as_float(candidate[METRIC_SINGLE])
    baseline_records = as_float(baseline[METRIC_RECORDS])
    candidate_records = as_float(candidate[METRIC_RECORDS])
    baseline_extra = as_float(baseline[METRIC_EXTRA])
    candidate_extra = as_float(candidate[METRIC_EXTRA])
    baseline_purity = as_float(baseline[METRIC_PURITY])
    candidate_purity = as_float(candidate[METRIC_PURITY])
    baseline_split = as_float(baseline[METRIC_SPLIT])
    candidate_split = as_float(candidate[METRIC_SPLIT])

    reasons = []
    if as_int(safety["gate_pass"]) != 1:
        reasons.append("safety_gate_failed")
    if candidate_single - baseline_single < args.min_single_record_delta:
        reasons.append("single_record_delta_below_min")
    if candidate_complete < baseline_complete:
        reasons.append("complete_recall_regressed")
    if candidate_records > baseline_records:
        reasons.append("records_per_supported_tx_regressed")
    if candidate_extra > baseline_extra:
        reasons.append("extra_records_per_supported_tx_regressed")
    if candidate_purity < baseline_purity:
        reasons.append("purity_regressed")
    if candidate_split > baseline_split:
        reasons.append("split_regressed")

    return {
        "baseline_label": baseline["tool_label"],
        "candidate_label": candidate["tool_label"],
        "baseline_complete_recall": fmt(baseline_complete),
        "candidate_complete_recall": fmt(candidate_complete),
        "delta_complete_recall": fmt(candidate_complete - baseline_complete),
        "baseline_single_record_supported_tx": fmt(baseline_single),
        "candidate_single_record_supported_tx": fmt(candidate_single),
        "delta_single_record_supported_tx": fmt(candidate_single - baseline_single),
        "baseline_records_per_supported_tx": fmt(baseline_records),
        "candidate_records_per_supported_tx": fmt(candidate_records),
        "delta_records_per_supported_tx": fmt(candidate_records - baseline_records),
        "baseline_extra_records_per_supported_tx": fmt(baseline_extra),
        "candidate_extra_records_per_supported_tx": fmt(candidate_extra),
        "delta_extra_records_per_supported_tx": fmt(candidate_extra - baseline_extra),
        "baseline_purity": fmt(baseline_purity),
        "candidate_purity": fmt(candidate_purity),
        "baseline_split": fmt(baseline_split),
        "candidate_split": fmt(candidate_split),
        "safety_gate_pass": safety["gate_pass"],
        "safety_stitched_records": safety["stitched_records"],
        "safety_multi_truth_gene_records": safety["kmer_multi_truth_gene_records"],
        "safety_multi_truth_gene_fraction": safety["kmer_multi_truth_gene_record_fraction"],
        "safety_mean_transcript_kmer_fraction_weighted": safety[
            "mean_transcript_kmer_fraction_weighted"
        ],
        "promote": str(int(not reasons)),
        "reasons": ",".join(reasons),
    }


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def as_int(value: str) -> int:
    try:
        return int(float(value or "0"))
    except ValueError:
        return 0


def as_float(value: str) -> float:
    try:
        return float(value or "0")
    except ValueError:
        return 0.0


def fmt(value: float) -> str:
    return f"{value:.6g}"


if __name__ == "__main__":
    raise SystemExit(main())
