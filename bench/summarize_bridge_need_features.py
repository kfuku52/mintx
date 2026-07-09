#!/usr/bin/env python3
"""Join truth-free coverage-gap features with bridge-patch necessity labels."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--coverage-hit", required=True, type=Path)
    parser.add_argument("--gene-leave-one-out", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", type=Path)
    parser.add_argument("--target-fraction", type=float, default=0.95)
    parser.add_argument("--near-fraction", type=float, default=0.90)
    args = parser.parse_args()
    if not 0.0 <= args.near_fraction <= args.target_fraction <= 1.0:
        parser.error("require 0 <= --near-fraction <= --target-fraction <= 1")

    coverage_rows = read_tsv(args.coverage_hit)
    labels = {row["output_gene"]: row for row in read_tsv(args.gene_leave_one_out)}
    rows = summarize_rows(coverage_rows, labels, args.target_fraction, args.near_fraction)
    write_tsv(args.out, rows, DETAIL_FIELDS)
    print(args.out)
    if args.summary_out:
        summary = summarize_rules(rows)
        write_tsv(args.summary_out, summary, SUMMARY_FIELDS)
        print(args.summary_out)
    return 0


def summarize_rows(
    coverage_rows: list[dict[str, str]],
    labels: dict[str, dict[str, str]],
    target_fraction: float,
    near_fraction: float,
) -> list[dict[str, str]]:
    rows = []
    for row in coverage_rows:
        output_gene = row.get("output_gene", "")
        label = labels.get(output_gene, {})
        fractions = parse_top_transcript_fractions(row.get("top_transcript_fractions", ""))
        gaps = parse_top_transcript_gaps(row.get("top_transcript_gaps", ""))
        near = [(tx, frac, kmers) for tx, frac, kmers in fractions if frac >= near_fraction]
        below = [(tx, frac, kmers) for tx, frac, kmers in near if frac < target_fraction]
        terminal_missing = [
            int(gaps.get(tx, {}).get("left", 0) or 0)
            + int(gaps.get(tx, {}).get("right", 0) or 0)
            for tx, _frac, _kmers in below
        ]
        internal_missing = [
            int(gaps.get(tx, {}).get("internal", 0) or 0)
            for tx, _frac, _kmers in below
        ]
        covered_runs = [
            int(gaps.get(tx, {}).get("covered_runs", 0) or 0)
            for tx, _frac, _kmers in below
        ]
        missing_bases = [
            int(round((target_fraction - frac) * kmers))
            for _tx, frac, kmers in below
        ]
        rows.append(
            {
                "output_gene": output_gene,
                "records": row.get("records", ""),
                "supported_transcript_count": row.get("supported_transcript_count", ""),
                "mean_supported_transcript_fraction": row.get(
                    "mean_supported_transcript_fraction", ""
                ),
                "near_below_target_transcripts": ",".join(tx for tx, _frac, _kmers in below),
                "near_below_target_count": str(len(below)),
                "max_target_missing_kmers": str(max(missing_bases, default=0)),
                "max_terminal_missing_kmers": str(max(terminal_missing, default=0)),
                "max_internal_missing_kmers": str(max(internal_missing, default=0)),
                "max_covered_runs": str(max(covered_runs, default=0)),
                "terminal_deficit": bool_text(any(value > 0 for value in terminal_missing)),
                "internal_deficit": bool_text(any(value > 0 for value in internal_missing)),
                "fragmented_coverage": bool_text(any(value > 1 for value in covered_runs)),
                "patch_records": label.get("patch_records", "0"),
                "essential_any_patches": label.get("essential_any_patches", "0"),
                "essential_gene": bool_text(as_int(label.get("essential_any_patches", "0")) > 0),
                "min_window_flank_min_side_support": label.get(
                    "min_window_flank_min_side_support", ""
                ),
                "max_window_both_flank_support": label.get("max_window_both_flank_support", ""),
                "top_transcript_fractions": row.get("top_transcript_fractions", ""),
                "top_transcript_gaps": row.get("top_transcript_gaps", ""),
            }
        )
    return rows


def summarize_rules(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    rules = [
        ("all", lambda row: True),
        ("near_below_target_count>0", lambda row: as_int(row["near_below_target_count"]) > 0),
        ("terminal_deficit", lambda row: row["terminal_deficit"] == "1"),
        ("internal_deficit", lambda row: row["internal_deficit"] == "1"),
        ("fragmented_coverage", lambda row: row["fragmented_coverage"] == "1"),
        (
            "near_below_target_count>0&terminal_deficit",
            lambda row: as_int(row["near_below_target_count"]) > 0
            and row["terminal_deficit"] == "1",
        ),
        (
            "near_below_target_count>0&internal_or_fragmented",
            lambda row: as_int(row["near_below_target_count"]) > 0
            and (row["internal_deficit"] == "1" or row["fragmented_coverage"] == "1"),
        ),
    ]
    return [summarize_rule(name, pred, rows) for name, pred in rules]


def summarize_rule(name: str, pred, rows: list[dict[str, str]]) -> dict[str, str]:
    selected = [row for row in rows if pred(row)]
    essential = [row for row in selected if row["essential_gene"] == "1"]
    all_essential = [row for row in rows if row["essential_gene"] == "1"]
    return {
        "rule": name,
        "selected_genes": str(len(selected)),
        "selected_essential_genes": str(len(essential)),
        "all_essential_genes": str(len(all_essential)),
        "precision": fmt(ratio(len(essential), len(selected))),
        "recall": fmt(ratio(len(essential), len(all_essential))),
        "selected_gene_ids": ",".join(row["output_gene"] for row in selected),
        "selected_essential_gene_ids": ",".join(row["output_gene"] for row in essential),
    }


def parse_top_transcript_fractions(value: str) -> list[tuple[str, float, int]]:
    parsed = []
    for item in value.split(";"):
        if not item:
            continue
        parts = item.rsplit(":", 2)
        if len(parts) != 3:
            continue
        transcript, raw_fraction, raw_kmers = parts
        try:
            parsed.append((transcript, float(raw_fraction), int(raw_kmers)))
        except ValueError:
            continue
    return parsed


def parse_top_transcript_gaps(value: str) -> dict[str, dict[str, int | str]]:
    parsed: dict[str, dict[str, int | str]] = {}
    for item in value.split(";"):
        if not item:
            continue
        fields = item.split(":")
        if len(fields) < 2:
            continue
        transcript = fields[0]
        values: dict[str, int | str] = {}
        for field in fields[1:]:
            if "=" not in field:
                continue
            key, raw = field.split("=", 1)
            try:
                values[key] = int(raw)
            except ValueError:
                values[key] = raw
        parsed[transcript] = values
    return parsed


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def as_int(value: str) -> int:
    try:
        return int(float(value or "0"))
    except ValueError:
        return 0


def ratio(numerator: int | float, denominator: int | float) -> float:
    return numerator / denominator if denominator else 0.0


def fmt(value: float) -> str:
    return f"{value:.6f}"


def bool_text(value: bool) -> str:
    return "1" if value else "0"


DETAIL_FIELDS = [
    "output_gene",
    "records",
    "supported_transcript_count",
    "mean_supported_transcript_fraction",
    "near_below_target_transcripts",
    "near_below_target_count",
    "max_target_missing_kmers",
    "max_terminal_missing_kmers",
    "max_internal_missing_kmers",
    "max_covered_runs",
    "terminal_deficit",
    "internal_deficit",
    "fragmented_coverage",
    "patch_records",
    "essential_any_patches",
    "essential_gene",
    "min_window_flank_min_side_support",
    "max_window_both_flank_support",
    "top_transcript_fractions",
    "top_transcript_gaps",
]


SUMMARY_FIELDS = [
    "rule",
    "selected_genes",
    "selected_essential_genes",
    "all_essential_genes",
    "precision",
    "recall",
    "selected_gene_ids",
    "selected_essential_gene_ids",
]


if __name__ == "__main__":
    raise SystemExit(main())
