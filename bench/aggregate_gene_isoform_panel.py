#!/usr/bin/env python3
"""Aggregate MinTx simulation and gene/isoform evaluation panels."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean


SIM_METRICS = {
    "assembly_records",
    "full_interval_or_truth_contained_recall",
    "partial_or_full_transcript_recall",
    "mean_transcript_coverage",
    "kmer_recall",
    "kmer_precision",
    "path_chimeric_rate",
    "uncontained_contigs",
}

GENE_METRICS = {
    "output_gene_groups",
    "output_gene_group_purity",
    "output_gene_group_merge_rate",
    "truth_gene_split_rate",
    "called_truth_transcript_recall",
    "multi_isoform_gene_complete_call_recall",
    "same_truth_gene_pair_recall",
    "same_output_gene_pair_precision",
}

REPORT_METRICS = {
    "terminal_pair_links",
    "intra_component_terminal_overlap_links",
}

SUM_METRICS = {
    "assembly_records",
    "uncontained_contigs",
    "output_gene_groups",
    "terminal_pair_links",
}

MIN_METRICS = {
    "output_gene_group_purity",
}

MAX_METRICS = {
    "output_gene_group_merge_rate",
}

OUTPUT_COLUMNS = [
    "panel",
    "runs",
    "records_sum",
    "full_contained_mean",
    "partial_full_mean",
    "mean_cov",
    "kmer_recall",
    "kmer_precision",
    "chimeric",
    "uncontained_sum",
    "output_gene_groups_sum",
    "gene_purity",
    "min_gene_purity",
    "gene_merge_rate",
    "max_gene_merge_rate",
    "truth_gene_split_rate",
    "isoform_recall",
    "complete_multi_iso_gene",
    "same_gene_pair_recall",
    "same_output_gene_pair_precision",
    "terminal_pair_links_sum",
    "intra_component_terminal_overlap_links_sum",
]


def read_metric_tsv(path: Path) -> dict[str, float | str]:
    values: dict[str, float | str] = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            metric = row["metric"]
            value = row["value"]
            try:
                values[metric] = float(value)
            except ValueError:
                values[metric] = value
    return values


def format_value(value: float | int | str) -> str:
    if isinstance(value, str):
        return value
    if isinstance(value, int):
        return str(value)
    if abs(value - round(value)) < 1e-12:
        return str(int(round(value)))
    return f"{value:.6f}"


def collect_run(run_dir: Path) -> dict[str, float | str]:
    sim = read_metric_tsv(run_dir / "mintx_readext.eval.tsv")
    gene = read_metric_tsv(run_dir / "mintx_readext.gene_isoform_eval.tsv")
    report = read_metric_tsv(run_dir / "mintx_readext.post_regroup.report.tsv")

    row: dict[str, float | str] = {}
    for key in SIM_METRICS:
        row[key] = sim[key]
    for key in GENE_METRICS:
        row[key] = gene[key]
    for key in REPORT_METRICS:
        row[key] = report.get(key, 0.0)
    return row


def summarize(panel: str, rows: list[dict[str, float | str]]) -> dict[str, float | int | str]:
    metric_values: dict[str, list[float]] = defaultdict(list)
    for row in rows:
        for key, value in row.items():
            if isinstance(value, (int, float)):
                metric_values[key].append(float(value))

    def avg(metric: str) -> float:
        return mean(metric_values[metric])

    def total(metric: str) -> int:
        return int(round(sum(metric_values[metric])))

    return {
        "panel": panel,
        "runs": len(rows),
        "records_sum": total("assembly_records"),
        "full_contained_mean": avg("full_interval_or_truth_contained_recall"),
        "partial_full_mean": avg("partial_or_full_transcript_recall"),
        "mean_cov": avg("mean_transcript_coverage"),
        "kmer_recall": avg("kmer_recall"),
        "kmer_precision": avg("kmer_precision"),
        "chimeric": avg("path_chimeric_rate"),
        "uncontained_sum": total("uncontained_contigs"),
        "output_gene_groups_sum": total("output_gene_groups"),
        "gene_purity": avg("output_gene_group_purity"),
        "min_gene_purity": min(metric_values["output_gene_group_purity"]),
        "gene_merge_rate": avg("output_gene_group_merge_rate"),
        "max_gene_merge_rate": max(metric_values["output_gene_group_merge_rate"]),
        "truth_gene_split_rate": avg("truth_gene_split_rate"),
        "isoform_recall": avg("called_truth_transcript_recall"),
        "complete_multi_iso_gene": avg("multi_isoform_gene_complete_call_recall"),
        "same_gene_pair_recall": avg("same_truth_gene_pair_recall"),
        "same_output_gene_pair_precision": avg("same_output_gene_pair_precision"),
        "terminal_pair_links_sum": total("terminal_pair_links"),
        "intra_component_terminal_overlap_links_sum": total("intra_component_terminal_overlap_links"),
    }


def write_tsv(path: Path, rows: list[dict[str, float | int | str]], columns: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: format_value(row[column]) for column in columns})


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--base-dir", required=True, type=Path)
    parser.add_argument("--panels", nargs="+", required=True)
    parser.add_argument("--seeds", nargs="+", required=True)
    parser.add_argument("--runs-out", required=True, type=Path)
    parser.add_argument("--aggregate-out", required=True, type=Path)
    args = parser.parse_args()

    run_rows: list[dict[str, float | str]] = []
    panel_rows: dict[str, list[dict[str, float | str]]] = defaultdict(list)
    for panel in args.panels:
        for seed in args.seeds:
            run_dir = args.base_dir / panel / f"seed{seed}"
            row = collect_run(run_dir)
            row["panel"] = panel
            row["seed"] = seed
            run_rows.append(row)
            panel_rows[panel].append(row)

    run_columns = ["panel", "seed"] + sorted(SIM_METRICS | GENE_METRICS | REPORT_METRICS)
    write_tsv(args.runs_out, run_rows, run_columns)

    aggregate_rows = [summarize(panel, panel_rows[panel]) for panel in args.panels]
    aggregate_rows.append(summarize("combined", run_rows))
    write_tsv(args.aggregate_out, aggregate_rows, OUTPUT_COLUMNS)


if __name__ == "__main__":
    main()
