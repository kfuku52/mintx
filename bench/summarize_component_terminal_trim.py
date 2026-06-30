#!/usr/bin/env python3
"""Aggregate native component terminal-trim sweeps across runs."""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from pathlib import Path


FIELDS = [
    "variant",
    "terminal_trim_preset",
    "terminal_trim_weak_kmers",
    "scan_kmers",
    "min_run",
    "count_slack",
    "max_bases",
    "selection_rank",
    "recommended",
    "selection_status",
    "selection_reason",
    "runs",
    "ok_runs",
    "failed_runs",
    "passes_thresholds",
    "quality_pass_runs",
    "resource_pass_runs",
    "min_eval_path_full_recall_delta",
    "mean_eval_path_full_recall_delta",
    "min_eval_full_interval_or_truth_contained_recall_delta",
    "mean_eval_full_interval_or_truth_contained_recall_delta",
    "min_eval_kmer_precision_delta",
    "mean_eval_kmer_precision_delta",
    "max_eval_uncontained_contigs_delta",
    "mean_eval_uncontained_contigs_delta",
    "max_eval_path_chimeric_rate_delta",
    "mean_eval_path_chimeric_rate_delta",
    "mean_remap_overall_alignment_rate_delta",
    "mean_remap_per_nonredundant_mbase_delta",
    "mean_seconds_vs_baseline",
    "max_seconds_vs_baseline",
    "mean_rss_vs_baseline",
    "max_rss_vs_baseline",
    "mean_assembly_records_vs_baseline",
    "mean_assembly_bases_vs_baseline",
    "mean_trimmed_paths",
    "min_trimmed_paths",
    "max_trimmed_paths",
    "mean_trimmed_bases",
    "min_trimmed_bases",
    "max_trimmed_bases",
    "min_eval_full_interval_or_truth_contained_recall",
    "mean_eval_full_interval_or_truth_contained_recall",
    "min_eval_kmer_precision",
    "max_eval_uncontained_contigs",
    "max_eval_path_chimeric_rate",
    "labels",
    "source_paths",
]

QUALITY_DELTA_MIN_FIELDS = [
    "eval_path_full_recall_delta",
    "eval_full_interval_or_truth_contained_recall_delta",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        action="append",
        nargs=2,
        metavar=("LABEL", "PATH"),
        required=True,
        help="label and path to a probe_component_terminal_trim summary.tsv; may be repeated",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--max-full-recall-loss", type=float, default=0.0)
    parser.add_argument("--max-kmer-precision-loss", type=float, default=0.0)
    parser.add_argument("--max-uncontained-delta", type=float, default=0.0)
    parser.add_argument("--max-chimeric-rate-increase", type=float, default=0.0)
    parser.add_argument("--max-seconds-ratio", type=float, default=1.10)
    parser.add_argument("--max-rss-ratio", type=float, default=1.05)
    parser.add_argument(
        "--max-output-base-ratio",
        type=float,
        default=1.0,
        help="maximum mean assembly_bases/baseline ratio; 0 disables",
    )
    args = parser.parse_args()

    inputs = [(label, Path(path)) for label, path in args.summary]
    rows = aggregate(inputs, args)
    write_tsv(args.out, rows)
    print(args.out)
    return 1 if any(row.get("failed_runs") != "0" for row in rows) else 0


def aggregate(
    inputs: list[tuple[str, Path]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    by_variant: dict[str, list[dict[str, str]]] = {}
    for label, path in inputs:
        for row in read_rows(path):
            copied = dict(row)
            copied["_label"] = label
            copied["_source_path"] = str(path)
            variant = copied.get("variant", "")
            if variant:
                by_variant.setdefault(variant, []).append(copied)

    out_rows = [
        summarize_variant(variant, rows, expected_runs=len(inputs), args=args)
        for variant, rows in by_variant.items()
    ]
    out_rows = sorted(out_rows, key=rank_key)
    annotate_selection(out_rows, args)
    return out_rows


def summarize_variant(
    variant: str,
    rows: list[dict[str, str]],
    expected_runs: int,
    args: argparse.Namespace,
) -> dict[str, str]:
    ok_rows = [row for row in rows if row.get("status") == "ok"]
    failed_runs = expected_runs - len(ok_rows)
    passes = failed_runs == 0 and passes_thresholds(ok_rows, args)
    labels = sorted(row["_label"] for row in rows)
    paths = sorted(set(row["_source_path"] for row in rows))

    return {
        "variant": variant,
        "terminal_trim_preset": first_nonempty(rows, "terminal_trim_preset"),
        "terminal_trim_weak_kmers": first_nonempty(rows, "terminal_trim_weak_kmers"),
        "scan_kmers": first_nonempty(rows, "scan_kmers"),
        "min_run": first_nonempty(rows, "min_run"),
        "count_slack": first_nonempty(rows, "count_slack"),
        "max_bases": first_nonempty(rows, "max_bases"),
        "runs": str(expected_runs),
        "ok_runs": str(len(ok_rows)),
        "failed_runs": str(failed_runs),
        "passes_thresholds": str(passes).lower(),
        "quality_pass_runs": str(sum(row.get("quality_pass") == "true" for row in ok_rows)),
        "resource_pass_runs": str(sum(row.get("resource_pass") == "true" for row in ok_rows)),
        "min_eval_path_full_recall_delta": stat_value(
            values(ok_rows, "eval_path_full_recall_delta"), min
        ),
        "mean_eval_path_full_recall_delta": mean_value(
            values(ok_rows, "eval_path_full_recall_delta")
        ),
        "min_eval_full_interval_or_truth_contained_recall_delta": stat_value(
            values(ok_rows, "eval_full_interval_or_truth_contained_recall_delta"), min
        ),
        "mean_eval_full_interval_or_truth_contained_recall_delta": mean_value(
            values(ok_rows, "eval_full_interval_or_truth_contained_recall_delta")
        ),
        "min_eval_kmer_precision_delta": stat_value(
            values(ok_rows, "eval_kmer_precision_delta"), min
        ),
        "mean_eval_kmer_precision_delta": mean_value(
            values(ok_rows, "eval_kmer_precision_delta")
        ),
        "max_eval_uncontained_contigs_delta": stat_value(
            values(ok_rows, "eval_uncontained_contigs_delta"), max
        ),
        "mean_eval_uncontained_contigs_delta": mean_value(
            values(ok_rows, "eval_uncontained_contigs_delta")
        ),
        "max_eval_path_chimeric_rate_delta": stat_value(
            values(ok_rows, "eval_path_chimeric_rate_delta"), max
        ),
        "mean_eval_path_chimeric_rate_delta": mean_value(
            values(ok_rows, "eval_path_chimeric_rate_delta")
        ),
        "mean_remap_overall_alignment_rate_delta": mean_value(
            values(ok_rows, "remap_overall_alignment_rate_delta")
        ),
        "mean_remap_per_nonredundant_mbase_delta": mean_value(
            values(ok_rows, "remap_per_nonredundant_mbase_delta")
        ),
        "mean_seconds_vs_baseline": mean_value(values(ok_rows, "seconds_vs_baseline")),
        "max_seconds_vs_baseline": stat_value(values(ok_rows, "seconds_vs_baseline"), max),
        "mean_rss_vs_baseline": mean_value(values(ok_rows, "rss_vs_baseline")),
        "max_rss_vs_baseline": stat_value(values(ok_rows, "rss_vs_baseline"), max),
        "mean_assembly_records_vs_baseline": mean_value(
            values(ok_rows, "assembly_records_vs_baseline")
        ),
        "mean_assembly_bases_vs_baseline": mean_value(
            values(ok_rows, "assembly_bases_vs_baseline")
        ),
        "mean_trimmed_paths": mean_value(values(ok_rows, "report_component_path_terminal_trimmed_paths")),
        "min_trimmed_paths": stat_value(
            values(ok_rows, "report_component_path_terminal_trimmed_paths"), min
        ),
        "max_trimmed_paths": stat_value(
            values(ok_rows, "report_component_path_terminal_trimmed_paths"), max
        ),
        "mean_trimmed_bases": mean_value(values(ok_rows, "report_component_path_terminal_trimmed_bases")),
        "min_trimmed_bases": stat_value(
            values(ok_rows, "report_component_path_terminal_trimmed_bases"), min
        ),
        "max_trimmed_bases": stat_value(
            values(ok_rows, "report_component_path_terminal_trimmed_bases"), max
        ),
        "min_eval_full_interval_or_truth_contained_recall": stat_value(
            values(ok_rows, "eval_full_interval_or_truth_contained_recall"), min
        ),
        "mean_eval_full_interval_or_truth_contained_recall": mean_value(
            values(ok_rows, "eval_full_interval_or_truth_contained_recall")
        ),
        "min_eval_kmer_precision": stat_value(values(ok_rows, "eval_kmer_precision"), min),
        "max_eval_uncontained_contigs": stat_value(values(ok_rows, "eval_uncontained_contigs"), max),
        "max_eval_path_chimeric_rate": stat_value(values(ok_rows, "eval_path_chimeric_rate"), max),
        "labels": ",".join(labels),
        "source_paths": ",".join(paths),
    }


def passes_thresholds(rows: list[dict[str, str]], args: argparse.Namespace) -> bool:
    checks: list[bool] = []
    for field in QUALITY_DELTA_MIN_FIELDS:
        deltas = values(rows, field)
        if deltas:
            checks.append(min(deltas) >= -args.max_full_recall_loss)
    precision = values(rows, "eval_kmer_precision_delta")
    if precision:
        checks.append(min(precision) >= -args.max_kmer_precision_loss)
    uncontained = values(rows, "eval_uncontained_contigs_delta")
    if uncontained:
        checks.append(max(uncontained) <= args.max_uncontained_delta)
    chimeric = values(rows, "eval_path_chimeric_rate_delta")
    if chimeric:
        checks.append(max(chimeric) <= args.max_chimeric_rate_increase)
    seconds = values(rows, "seconds_vs_baseline")
    if seconds and args.max_seconds_ratio > 0:
        checks.append(max(seconds) <= args.max_seconds_ratio)
    rss = values(rows, "rss_vs_baseline")
    if rss and args.max_rss_ratio > 0:
        checks.append(max(rss) <= args.max_rss_ratio)
    output_bases = values(rows, "assembly_bases_vs_baseline")
    if output_bases and args.max_output_base_ratio > 0:
        checks.append(statistics.mean(output_bases) <= args.max_output_base_ratio)
    return all(checks) if checks else True


def annotate_selection(rows: list[dict[str, str]], args: argparse.Namespace) -> None:
    rank = 1
    recommended_assigned = False
    for row in rows:
        if not is_trim_candidate(row):
            row["selection_rank"] = ""
            row["recommended"] = "false"
            row["selection_status"] = "baseline"
            row["selection_reason"] = "baseline_reference"
            continue

        row["selection_rank"] = str(rank)
        rank += 1
        reasons = threshold_reasons(row, args)
        if reasons:
            row["recommended"] = "false"
            row["selection_status"] = "rejected"
            row["selection_reason"] = ",".join(reasons)
            continue

        if not recommended_assigned:
            row["recommended"] = "true"
            row["selection_status"] = "recommended"
            row["selection_reason"] = "first_passing_nonbaseline_by_rank"
            recommended_assigned = True
        else:
            row["recommended"] = "false"
            row["selection_status"] = "passing_candidate"
            row["selection_reason"] = "passes_thresholds"


def is_trim_candidate(row: dict[str, str]) -> bool:
    if row.get("variant") == "baseline":
        return False
    return (
        row.get("terminal_trim_weak_kmers") == "true"
        or row.get("terminal_trim_preset") not in (None, "")
    )


def threshold_reasons(row: dict[str, str], args: argparse.Namespace) -> list[str]:
    reasons: list[str] = []
    failed_runs = parse_float(row.get("failed_runs"))
    if failed_runs is not None and failed_runs > 0:
        reasons.append("missing_or_failed_runs")
    if below(row, "min_eval_path_full_recall_delta", -args.max_full_recall_loss):
        reasons.append("path_full_recall_loss")
    if below(
        row,
        "min_eval_full_interval_or_truth_contained_recall_delta",
        -args.max_full_recall_loss,
    ):
        reasons.append("contained_or_interval_recall_loss")
    if below(row, "min_eval_kmer_precision_delta", -args.max_kmer_precision_loss):
        reasons.append("kmer_precision_loss")
    if above(row, "max_eval_uncontained_contigs_delta", args.max_uncontained_delta):
        reasons.append("uncontained_contig_increase")
    if above(
        row,
        "max_eval_path_chimeric_rate_delta",
        args.max_chimeric_rate_increase,
    ):
        reasons.append("chimeric_rate_increase")
    if args.max_seconds_ratio > 0 and above(
        row,
        "max_seconds_vs_baseline",
        args.max_seconds_ratio,
    ):
        reasons.append("seconds_ratio")
    if args.max_rss_ratio > 0 and above(row, "max_rss_vs_baseline", args.max_rss_ratio):
        reasons.append("rss_ratio")
    if args.max_output_base_ratio > 0 and above(
        row,
        "mean_assembly_bases_vs_baseline",
        args.max_output_base_ratio,
    ):
        reasons.append("output_base_ratio")
    if row.get("passes_thresholds") == "false" and not reasons:
        reasons.append("threshold_failed")
    return reasons


def below(row: dict[str, str], field: str, threshold: float) -> bool:
    value = parse_float(row.get(field))
    return value is not None and value < threshold


def above(row: dict[str, str], field: str, threshold: float) -> bool:
    value = parse_float(row.get(field))
    return value is not None and value > threshold


def rank_key(row: dict[str, str]) -> tuple[int, float, float, float, float, str]:
    passes_rank = 0 if row["passes_thresholds"] == "true" else 1
    output_ratio = parse_float(row.get("mean_assembly_bases_vs_baseline"))
    seconds = parse_float(row.get("mean_seconds_vs_baseline"))
    rss = parse_float(row.get("mean_rss_vs_baseline"))
    recall_delta = parse_float(row.get("min_eval_full_interval_or_truth_contained_recall_delta"))
    return (
        passes_rank,
        output_ratio if output_ratio is not None else float("inf"),
        seconds if seconds is not None else float("inf"),
        rss if rss is not None else float("inf"),
        -(recall_delta if recall_delta is not None else float("-inf")),
        row["variant"],
    )


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def first_nonempty(rows: list[dict[str, str]], key: str) -> str:
    for row in rows:
        value = row.get(key)
        if value not in (None, ""):
            return str(value)
    return ""


def values(rows: list[dict[str, str]], key: str) -> list[float]:
    parsed = [parse_float(row.get(key)) for row in rows]
    return [value for value in parsed if value is not None]


def stat_value(items: list[float], fn) -> str:
    if not items:
        return ""
    return format_number(fn(items))


def mean_value(items: list[float]) -> str:
    if not items:
        return ""
    return format_number(statistics.mean(items))


def parse_float(value: object) -> float | None:
    if value in (None, ""):
        return None
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    return parsed if math.isfinite(parsed) else None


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
