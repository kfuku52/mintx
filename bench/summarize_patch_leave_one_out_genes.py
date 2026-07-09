#!/usr/bin/env python3
"""Summarize bridge patch leave-one-out diagnostics by output gene."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--leave-one-out", required=True, type=Path)
    parser.add_argument("--gene-summary", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()

    leave_rows = read_tsv(args.leave_one_out)
    gene_rows = read_tsv(args.gene_summary) if args.gene_summary else []
    summary_by_gene = {row["output_gene"]: row for row in gene_rows}
    rows = summarize_by_gene(leave_rows, summary_by_gene)
    write_tsv(args.out, rows)
    print(args.out)
    return 0


def summarize_by_gene(
    leave_rows: list[dict[str, str]],
    summary_by_gene: dict[str, dict[str, str]],
) -> list[dict[str, str]]:
    by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in leave_rows:
        by_gene[row["output_gene"]].append(row)
    rows = []
    for gene in sorted(by_gene):
        gene_rows = by_gene[gene]
        essential_primary = [row for row in gene_rows if as_int(row["essential_for_primary"]) > 0]
        essential_secondary = [row for row in gene_rows if as_int(row["essential_for_secondary"]) > 0]
        support_values = [as_float(row.get("candidate_support", "")) for row in gene_rows]
        min_side_values = [
            as_float(row.get("candidate_window_flank_min_side_support", ""))
            for row in gene_rows
        ]
        both_flank_values = [
            as_float(row.get("candidate_window_both_flank_support", ""))
            for row in gene_rows
        ]
        rescued = [
            row
            for row in gene_rows
            if as_int(row.get("candidate_flank_side_support_rescued", "")) > 0
        ]
        summary = summary_by_gene.get(gene, {})
        rows.append(
            {
                "output_gene": gene,
                "patch_records": str(len(gene_rows)),
                "essential_primary_patches": str(len(essential_primary)),
                "essential_secondary_patches": str(len(essential_secondary)),
                "essential_any_patches": str(
                    sum(
                        1
                        for row in gene_rows
                        if as_int(row["essential_for_primary"]) > 0
                        or as_int(row["essential_for_secondary"]) > 0
                    )
                ),
                "max_support": fmt(max(support_values) if support_values else 0),
                "min_support": fmt(min(support_values) if support_values else 0),
                "max_window_flank_min_side_support": fmt(
                    max(min_side_values) if min_side_values else 0
                ),
                "min_window_flank_min_side_support": fmt(
                    min(min_side_values) if min_side_values else 0
                ),
                "max_window_both_flank_support": fmt(
                    max(both_flank_values) if both_flank_values else 0
                ),
                "rescued_patches": str(len(rescued)),
                "input_records": summary.get("input_records", ""),
                "input_max_record_bases": summary.get("input_max_record_bases", ""),
                "input_min_record_bases": summary.get("input_min_record_bases", ""),
                "selected_lengths": summary.get("selected_lengths", ""),
            }
        )
    return rows


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "output_gene",
        "patch_records",
        "essential_primary_patches",
        "essential_secondary_patches",
        "essential_any_patches",
        "max_support",
        "min_support",
        "max_window_flank_min_side_support",
        "min_window_flank_min_side_support",
        "max_window_both_flank_support",
        "rescued_patches",
        "input_records",
        "input_max_record_bases",
        "input_min_record_bases",
        "selected_lengths",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def as_int(value: str) -> int:
    return int(float(value or "0"))


def as_float(value: str) -> float:
    return float(value or "0")


def fmt(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
