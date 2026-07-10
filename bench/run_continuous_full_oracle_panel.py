#!/usr/bin/env python3
"""Run continuous-full oracle diagnostics across an assembly manifest."""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from collections import defaultdict
from pathlib import Path


SCRIPT = Path(__file__).with_name("diagnose_continuous_full_oracle.py")

COUNT_FIELDS = [
    "truth_transcripts",
    "assembly_records",
    "exact_full_1record_count",
    "single_record_full90_count",
    "union_full90_count",
    "overlap_chain_full90_count",
    "assembly_dbg_exact_path_count",
    "assembly_dbg_full90_count",
    "read_dbg_exact_path_count",
    "read_dbg_full90_count",
    "diagnosis_exact_record",
    "diagnosis_overlap_chain_full",
    "diagnosis_graph_ordering_or_phasing",
    "diagnosis_local_connector",
    "diagnosis_read_graph_recovery",
    "diagnosis_evidence_missing",
]

MEAN_FIELDS = [
    "mean_best_1record_coverage",
    "mean_union_coverage",
    "mean_best_overlap_chain_coverage",
    "mean_assembly_dbg_longest_path_coverage",
    "mean_read_dbg_longest_path_coverage",
    "mean_isoform_unique_kmer_fraction",
    "mean_read_supported_isoform_unique_kmer_fraction",
]

LEADERBOARD_FIELDS = [
    "cycle",
    "tool",
    "datasets",
    "truth_transcripts",
    "assembly_records",
    "exact_full_1record_count",
    "exact_full_1record_recall",
    "single_record_full90_count",
    "single_record_full90_recall",
    "mean_best_1record_coverage",
    "union_full90_count",
    "union_full90_recall",
    "mean_union_coverage",
    "overlap_chain_full90_count",
    "overlap_chain_full90_recall",
    "mean_best_overlap_chain_coverage",
    "assembly_dbg_exact_path_count",
    "assembly_dbg_exact_path_recall",
    "assembly_dbg_full90_count",
    "assembly_dbg_full90_recall",
    "mean_assembly_dbg_longest_path_coverage",
    "read_dbg_exact_path_count",
    "read_dbg_exact_path_recall",
    "read_dbg_full90_count",
    "read_dbg_full90_recall",
    "mean_read_dbg_longest_path_coverage",
    "mean_isoform_unique_kmer_fraction",
    "mean_read_supported_isoform_unique_kmer_fraction",
    "diagnosis_exact_record",
    "diagnosis_overlap_chain_full",
    "diagnosis_graph_ordering_or_phasing",
    "diagnosis_local_connector",
    "diagnosis_read_graph_recovery",
    "diagnosis_evidence_missing",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--cycle", default="Cycle892")
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-read-kmer-count", type=int, default=2)
    parser.add_argument("--full-threshold", type=float, default=0.9)
    args = parser.parse_args()

    manifest = read_tsv(args.manifest)
    required = {"dataset", "tool", "truth", "assembly", "left", "right"}
    if manifest and not required <= manifest[0].keys():
        missing = sorted(required - manifest[0].keys())
        raise SystemExit(f"manifest missing fields: {', '.join(missing)}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    run_rows: list[dict[str, str]] = []
    for index, row in enumerate(manifest, start=1):
        prefix = f"{index:03d}_{safe_name(row['dataset'])}_{safe_name(row['tool'])}"
        detail = args.outdir / f"{prefix}.detail.tsv"
        summary = args.outdir / f"{prefix}.summary.tsv"
        command = [
            sys.executable,
            str(SCRIPT),
            "--truth",
            row["truth"],
            "--assembly",
            row["assembly"],
            "--left",
            row["left"],
            "--right",
            row["right"],
            "--out",
            str(detail),
            "--summary-out",
            str(summary),
            "--cycle",
            args.cycle,
            "--dataset",
            row["dataset"],
            "--tool",
            row["tool"],
            "-k",
            str(args.k),
            "--min-read-kmer-count",
            str(args.min_read_kmer_count),
            "--full-threshold",
            str(args.full_threshold),
        ]
        subprocess.run(command, check=True)
        run_rows.append(read_tsv(summary)[0])

    write_tsv(args.outdir / "panel_summary.tsv", run_rows[0].keys() if run_rows else [], run_rows)
    leaderboard = aggregate_by_tool(run_rows)
    write_tsv(args.outdir / "leaderboard.tsv", LEADERBOARD_FIELDS, leaderboard)
    return 0


def aggregate_by_tool(rows: list[dict[str, str]]) -> list[dict[str, object]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[row["tool"]].append(row)

    output: list[dict[str, object]] = []
    for tool, tool_rows in grouped.items():
        truth_total = sum(int(row["truth_transcripts"]) for row in tool_rows)
        aggregate: dict[str, object] = {
            "cycle": tool_rows[0]["cycle"],
            "tool": tool,
            "datasets": len(tool_rows),
        }
        for field in COUNT_FIELDS:
            aggregate[field] = sum(int(row[field]) for row in tool_rows)
        for field in MEAN_FIELDS:
            aggregate[field] = weighted_mean(tool_rows, field, "truth_transcripts")
        for prefix in (
            "exact_full_1record",
            "single_record_full90",
            "union_full90",
            "overlap_chain_full90",
            "assembly_dbg_exact_path",
            "assembly_dbg_full90",
            "read_dbg_exact_path",
            "read_dbg_full90",
        ):
            aggregate[f"{prefix}_recall"] = ratio(
                int(aggregate[f"{prefix}_count"]), truth_total
            )
        output.append(aggregate)
    return sorted(
        output,
        key=lambda row: (
            -float(row["exact_full_1record_recall"]),
            -float(row["single_record_full90_recall"]),
            -float(row["mean_best_1record_coverage"]),
            str(row["tool"]),
        ),
    )


def weighted_mean(rows: list[dict[str, str]], field: str, weight: str) -> float:
    denominator = sum(int(row[weight]) for row in rows)
    numerator = sum(float(row[field]) * int(row[weight]) for row in rows)
    return numerator / denominator if denominator else 0.0


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, fields, rows: list[dict[str, object]]) -> None:
    fields = list(fields)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: format_value(row.get(field, "")) for field in fields})


def safe_name(value: str) -> str:
    return "".join(character if character.isalnum() or character in "-_" else "_" for character in value)


def format_value(value: object) -> object:
    return f"{value:.9g}" if isinstance(value, float) else value


def ratio(numerator: int, denominator: int) -> float:
    return numerator / denominator if denominator else 0.0


if __name__ == "__main__":
    raise SystemExit(main())
