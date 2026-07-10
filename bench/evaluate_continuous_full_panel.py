#!/usr/bin/env python3
"""Evaluate continuous single-record recovery across an assembly manifest."""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from collections import defaultdict
from pathlib import Path


SCRIPT = Path(__file__).with_name("evaluate_sim.py")

PANEL_FIELDS = [
    "cycle",
    "dataset",
    "tool",
    "truth",
    "assembly",
    "truth_transcripts",
    "truth_kmers",
    "assembly_records",
    "assembly_kmers",
    "record_inflation",
    "exact_full_1record_count",
    "exact_full_1record_recall",
    "single_record_full90_count",
    "single_record_full90_recall",
    "mean_best_1record_coverage",
    "chimeric_records",
    "chimeric_rate",
    "uncontained_records",
    "kmer_precision",
    "kmer_recall",
    "eval_path",
]

LEADERBOARD_FIELDS = [
    "cycle",
    "tool",
    "datasets",
    "truth_transcripts",
    "assembly_records",
    "record_inflation",
    "exact_full_1record_count",
    "exact_full_1record_recall",
    "single_record_full90_count",
    "single_record_full90_recall",
    "mean_best_1record_coverage",
    "chimeric_records",
    "chimeric_rate",
    "uncontained_records",
    "kmer_precision",
    "kmer_recall",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--cycle", default="Cycle899")
    parser.add_argument("-k", type=int, default=25)
    args = parser.parse_args()

    manifest = read_tsv(args.manifest)
    required = {"dataset", "tool", "truth", "assembly"}
    if manifest and not required <= manifest[0].keys():
        missing = sorted(required - manifest[0].keys())
        raise SystemExit(f"manifest missing fields: {', '.join(missing)}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    for index, item in enumerate(manifest, start=1):
        prefix = f"{index:03d}_{safe_name(item['dataset'])}_{safe_name(item['tool'])}"
        eval_path = args.outdir / f"{prefix}.eval.tsv"
        subprocess.run(
            [
                sys.executable,
                str(SCRIPT),
                "--truth",
                item["truth"],
                "--assembly",
                item["assembly"],
                "--out",
                str(eval_path),
                "-k",
                str(args.k),
            ],
            check=True,
        )
        rows.append(
            normalize_metrics(
                args.cycle,
                item,
                read_metrics(eval_path),
                eval_path,
            )
        )

    write_tsv(args.outdir / "panel_summary.tsv", PANEL_FIELDS, rows)
    write_tsv(
        args.outdir / "leaderboard.tsv",
        LEADERBOARD_FIELDS,
        aggregate_by_tool(rows),
    )
    return 0


def normalize_metrics(
    cycle: str,
    item: dict[str, str],
    metrics: dict[str, str],
    eval_path: Path,
) -> dict[str, object]:
    return {
        "cycle": cycle,
        "dataset": item["dataset"],
        "tool": item["tool"],
        "truth": item["truth"],
        "assembly": item["assembly"],
        "truth_transcripts": integer(metrics, "truth_transcripts"),
        "truth_kmers": integer(metrics, "truth_kmers"),
        "assembly_records": integer(metrics, "assembly_records"),
        "assembly_kmers": integer(metrics, "assembly_kmers"),
        "record_inflation": number(metrics, "record_inflation"),
        # Historical "exact full 1-record" counts an exact truth substring in one
        # record; the record itself may have terminal overhangs.
        "exact_full_1record_count": integer(metrics, "path_full_transcripts"),
        "exact_full_1record_recall": number(metrics, "path_full_recall"),
        "single_record_full90_count": integer(
            metrics, "single_record_covered_90_transcripts"
        ),
        "single_record_full90_recall": number(
            metrics, "single_record_covered_90_recall"
        ),
        "mean_best_1record_coverage": number(metrics, "mean_single_record_coverage"),
        "chimeric_records": integer(metrics, "path_chimeric_records"),
        "chimeric_rate": number(metrics, "path_chimeric_rate"),
        "uncontained_records": integer(metrics, "uncontained_contigs"),
        "kmer_precision": number(metrics, "kmer_precision"),
        "kmer_recall": number(metrics, "kmer_recall"),
        "eval_path": str(eval_path),
    }


def aggregate_by_tool(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    grouped: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        grouped[str(row["tool"])].append(row)

    output = []
    for tool, tool_rows in grouped.items():
        truth = sum(int(row["truth_transcripts"]) for row in tool_rows)
        records = sum(int(row["assembly_records"]) for row in tool_rows)
        truth_kmers = sum(int(row["truth_kmers"]) for row in tool_rows)
        assembly_kmers = sum(int(row["assembly_kmers"]) for row in tool_rows)
        exact = sum(int(row["exact_full_1record_count"]) for row in tool_rows)
        full90 = sum(int(row["single_record_full90_count"]) for row in tool_rows)
        chimeric = sum(int(row["chimeric_records"]) for row in tool_rows)
        output.append(
            {
                "cycle": str(tool_rows[0]["cycle"]),
                "tool": tool,
                "datasets": len(tool_rows),
                "truth_transcripts": truth,
                "assembly_records": records,
                "record_inflation": ratio(records, truth),
                "exact_full_1record_count": exact,
                "exact_full_1record_recall": ratio(exact, truth),
                "single_record_full90_count": full90,
                "single_record_full90_recall": ratio(full90, truth),
                "mean_best_1record_coverage": weighted_mean(
                    tool_rows, "mean_best_1record_coverage", "truth_transcripts"
                ),
                "chimeric_records": chimeric,
                "chimeric_rate": ratio(chimeric, records),
                "uncontained_records": sum(
                    int(row["uncontained_records"]) for row in tool_rows
                ),
                "kmer_precision": weighted_mean(
                    tool_rows, "kmer_precision", "assembly_kmers"
                )
                if assembly_kmers
                else 0.0,
                "kmer_recall": weighted_mean(tool_rows, "kmer_recall", "truth_kmers")
                if truth_kmers
                else 0.0,
            }
        )
    return sorted(
        output,
        key=lambda row: (
            -float(row["exact_full_1record_recall"]),
            -float(row["single_record_full90_recall"]),
            -float(row["mean_best_1record_coverage"]),
            float(row["chimeric_rate"]),
            str(row["tool"]),
        ),
    )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_metrics(path: Path) -> dict[str, str]:
    with path.open() as handle:
        return {row["metric"]: row["value"] for row in csv.DictReader(handle, delimiter="\t")}


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def integer(metrics: dict[str, str], key: str) -> int:
    return int(metrics[key])


def number(metrics: dict[str, str], key: str) -> float:
    return float(metrics[key])


def ratio(numerator: int, denominator: int) -> float:
    return numerator / denominator if denominator else 0.0


def weighted_mean(
    rows: list[dict[str, object]], value_field: str, weight_field: str
) -> float:
    total_weight = sum(int(row[weight_field]) for row in rows)
    if not total_weight:
        return 0.0
    return (
        sum(float(row[value_field]) * int(row[weight_field]) for row in rows)
        / total_weight
    )


def safe_name(value: str) -> str:
    return "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in value)


if __name__ == "__main__":
    raise SystemExit(main())
