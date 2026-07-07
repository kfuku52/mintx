#!/usr/bin/env python3
"""Aggregate MinTx cycle panel summaries into numbered comparison tables."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


DATASET_NAMES = (
    "ensembl-fungi-yeast",
    "ensembl-plants-arabidopsis",
    "gencode-human",
    "gencode-mouse",
)

PER_DATASET_COLUMNS = (
    "dataset",
    "seconds",
    "peak_rss_mb",
    "full_contained",
    "path_full",
    "truth_contained",
    "mean_transcript_coverage",
    "kmer_recall",
    "kmer_precision",
    "uncontained",
    "chimeric_rate",
    "assembly_records",
    "assembly_bases",
    "assembly_n50",
    "read_terminal_ms",
    "boundary_join_ms",
    "boundary_join_candidate_generation_ms",
    "preflight_prefix_accepted",
    "preflight_suffix_accepted",
    "extended_paths",
)

SUMMARY_COLUMNS = {
    "seconds": "seconds",
    "peak_rss_mb": "peak_rss_bytes",
    "full_contained": "eval_full_interval_or_truth_contained_recall",
    "path_full": "eval_path_full_recall",
    "truth_contained": "eval_truth_contained_in_assembly_recall",
    "mean_transcript_coverage": "eval_mean_transcript_coverage",
    "kmer_recall": "eval_kmer_recall",
    "kmer_precision": "eval_kmer_precision",
    "uncontained": "eval_uncontained_contigs",
    "chimeric_rate": "eval_path_chimeric_rate",
    "assembly_records": "assembly_records",
    "assembly_bases": "assembly_bases",
    "assembly_n50": "assembly_n50",
    "read_terminal_ms": "report_component_path_phase_read_terminal_extend_ms",
    "boundary_join_ms": "report_component_path_phase_boundary_join_ms",
    "boundary_join_candidate_generation_ms": (
        "report_component_path_phase_boundary_join_candidate_generation_ms"
    ),
    "preflight_prefix_accepted": (
        "report_component_path_read_terminal_preflight_prefix_accepted_candidates"
    ),
    "preflight_suffix_accepted": (
        "report_component_path_read_terminal_preflight_suffix_accepted_candidates"
    ),
    "extended_paths": "report_component_path_read_terminal_extended_paths",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--cycle", required=True, type=int)
    parser.add_argument("--panel", default="50tx/10k core")
    parser.add_argument("--tool", default="mintx")
    parser.add_argument("--preset", default="degraded-recall-full-chase-noisy")
    parser.add_argument("--datasets", nargs="+", default=list(DATASET_NAMES))
    parser.add_argument("--scenario", default="degraded")
    parser.add_argument("--seed", default="seed1")
    parser.add_argument("--summary-name", default="summary.tsv")
    parser.add_argument(
        "--per-dataset-out",
        type=Path,
        help="Defaults to OUTDIR/per_dataset_comparison.tsv.",
    )
    parser.add_argument(
        "--aggregate-out",
        type=Path,
        help="Defaults to OUTDIR/aggregate_comparison.tsv.",
    )
    return parser.parse_args()


def read_summary_row(path: Path) -> dict[str, str]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        try:
            return next(reader)
        except StopIteration as exc:
            raise ValueError(f"empty summary: {path}") from exc


def per_dataset_row(outdir: Path, dataset: str, scenario: str, seed: str, summary_name: str) -> dict[str, str]:
    summary_path = outdir / dataset / scenario / seed / summary_name
    summary = read_summary_row(summary_path)
    row = {"dataset": dataset}
    for column in PER_DATASET_COLUMNS[1:]:
        source = SUMMARY_COLUMNS[column]
        value = summary.get(source, "")
        if column == "peak_rss_mb" and value:
            value = str(float(value) / 1_000_000.0)
        row[column] = value
    return row


def mean(values: list[float]) -> float | str:
    return sum(values) / len(values) if values else ""


def aggregate_row(
    rows: list[dict[str, str]],
    cycle: int,
    panel: str,
    tool: str,
    preset: str,
) -> dict[str, str | float | int]:
    out: dict[str, str | float | int] = {
        "cycle": f"Cycle{cycle}",
        "measured_cycle": cycle,
        "panel": panel,
        "tool": tool,
        "preset": preset,
    }
    for column in PER_DATASET_COLUMNS[1:]:
        values = [float(row[column]) for row in rows if row[column] != ""]
        out[f"mean_{column}"] = mean(values)
    return out


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    args = parse_args()
    rows = [
        per_dataset_row(args.outdir, dataset, args.scenario, args.seed, args.summary_name)
        for dataset in args.datasets
    ]
    per_dataset_out = args.per_dataset_out or args.outdir / "per_dataset_comparison.tsv"
    aggregate_out = args.aggregate_out or args.outdir / "aggregate_comparison.tsv"
    write_tsv(per_dataset_out, list(PER_DATASET_COLUMNS), rows)
    aggregate_columns = ["cycle", "measured_cycle", "panel", "tool", "preset"] + [
        f"mean_{column}" for column in PER_DATASET_COLUMNS[1:]
    ]
    write_tsv(
        aggregate_out,
        aggregate_columns,
        [aggregate_row(rows, args.cycle, args.panel, args.tool, args.preset)],
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
