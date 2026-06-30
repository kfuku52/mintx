#!/usr/bin/env python3
"""Join MinTx component confidence rows with simulated per-record truth labels."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--confidence", required=True, help="mintx.component_confidence.tsv")
    parser.add_argument("--per-record", required=True, help="evaluate_sim.py --per-record-out TSV")
    parser.add_argument("--out", required=True, help="joined record-level TSV")
    parser.add_argument("--summary-out", help="optional tier-level summary TSV")
    args = parser.parse_args()

    confidence_rows = read_tsv(Path(args.confidence))
    record_rows = {row["record"]: row for row in read_tsv(Path(args.per_record))}
    joined = join_rows(confidence_rows, record_rows)
    write_tsv(Path(args.out), joined, joined_fields(confidence_rows, record_rows))
    if args.summary_out:
        write_tsv(Path(args.summary_out), summarize_by_tier(joined), summary_fields())
    return 0


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def join_rows(
    confidence_rows: list[dict[str, str]], record_rows: dict[str, dict[str, str]]
) -> list[dict[str, str]]:
    joined = []
    for row in confidence_rows:
        record_id = row.get("record_id", "")
        truth = record_rows.get(record_id, {})
        merged = dict(row)
        for key in [
            "status",
            "contained_in_truth",
            "reverse_complement_contained",
            "contains_truth",
            "hit_transcripts",
            "hit_genes",
            "hit_copy_groups",
            "copy_ambiguous",
            "max_truth_fraction",
            "record_kmers",
            "truth_kmer_hits",
            "truth_kmer_precision",
            "best_truth_kmer_transcript",
            "best_truth_kmer_coverage",
            "contained_truth_transcripts",
            "hits",
        ]:
            merged[f"truth_{key}"] = truth.get(key, "")
        joined.append(merged)
    return joined


def joined_fields(
    confidence_rows: list[dict[str, str]], record_rows: dict[str, dict[str, str]]
) -> list[str]:
    confidence_fields = list(confidence_rows[0].keys()) if confidence_rows else []
    truth_fields = [
        "truth_status",
        "truth_contained_in_truth",
        "truth_reverse_complement_contained",
        "truth_contains_truth",
        "truth_hit_transcripts",
        "truth_hit_genes",
        "truth_hit_copy_groups",
        "truth_copy_ambiguous",
        "truth_max_truth_fraction",
        "truth_record_kmers",
        "truth_truth_kmer_hits",
        "truth_truth_kmer_precision",
        "truth_best_truth_kmer_transcript",
        "truth_best_truth_kmer_coverage",
        "truth_contained_truth_transcripts",
        "truth_hits",
    ]
    return confidence_fields + [field for field in truth_fields if field not in confidence_fields]


def summarize_by_tier(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    groups: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        groups.setdefault(row.get("tier", ""), []).append(row)
    summary = []
    for tier, items in sorted(groups.items()):
        records = len(items)
        truth_contained = sum(flag(row.get("truth_contained_in_truth")) for row in items)
        contains_truth = sum(flag(row.get("truth_contains_truth")) for row in items)
        uncontained = sum(1 for row in items if row.get("truth_status") == "uncontained")
        summary.append(
            {
                "tier": tier,
                "records": str(records),
                "truth_contained_records": str(truth_contained),
                "truth_contained_fraction": format_float(ratio(truth_contained, records)),
                "truth_containing_records": str(contains_truth),
                "truth_containing_fraction": format_float(ratio(contains_truth, records)),
                "uncontained_records": str(uncontained),
                "uncontained_fraction": format_float(ratio(uncontained, records)),
                "copy_ambiguous_records": str(
                    sum(flag(row.get("truth_copy_ambiguous")) for row in items)
                ),
                "truth_kmer_precision_median": format_float(
                    median_numeric(items, "truth_truth_kmer_precision")
                ),
                "best_truth_kmer_coverage_median": format_float(
                    median_numeric(items, "truth_best_truth_kmer_coverage")
                ),
                "score_median": format_float(median_numeric(items, "score")),
                "pair_consistency_rate_median": format_float(
                    median_numeric(items, "pair_consistency_rate")
                ),
                "long_pair_rate_median": format_float(median_numeric(items, "long_pair_rate")),
                "fit_abundance_fraction_median": format_float(
                    median_numeric(items, "fit_abundance_fraction")
                ),
                "fit_residual_fraction_median": format_float(
                    median_numeric(items, "fit_residual_fraction")
                ),
            }
        )
    return summary


def summary_fields() -> list[str]:
    return [
        "tier",
        "records",
        "truth_contained_records",
        "truth_contained_fraction",
        "truth_containing_records",
        "truth_containing_fraction",
        "uncontained_records",
        "uncontained_fraction",
        "copy_ambiguous_records",
        "truth_kmer_precision_median",
        "best_truth_kmer_coverage_median",
        "score_median",
        "pair_consistency_rate_median",
        "long_pair_rate_median",
        "fit_abundance_fraction_median",
        "fit_residual_fraction_median",
    ]


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def flag(value: str | None) -> int:
    return 1 if value in {"1", "true", "True"} else 0


def numeric(value: str | None) -> float | None:
    if value in {None, ""}:
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    return parsed if parsed == parsed else None


def median_numeric(rows: list[dict[str, str]], key: str) -> float:
    values = sorted(value for row in rows if (value := numeric(row.get(key))) is not None)
    if not values:
        return 0.0
    mid = len(values) // 2
    if len(values) % 2:
        return values[mid]
    return (values[mid - 1] + values[mid]) / 2.0


def ratio(num: int, den: int) -> float:
    return num / den if den else 0.0


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
