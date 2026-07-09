#!/usr/bin/env python3
"""Aggregate stitched-pack safety summaries across samples."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


DETAIL_FIELDS = [
    "label",
    "path",
    "stitched_records",
    "assigned_stitched_records",
    "mean_record_kmer_fraction",
    "mean_transcript_kmer_fraction",
    "kmer_multi_truth_gene_records",
    "kmer_multi_truth_gene_record_fraction",
    "kmer_multi_truth_transcript_records",
    "kmer_multi_truth_transcript_record_fraction",
    "max_supported_truth_genes",
    "max_supported_truth_transcripts",
    "min_stitch_overlap_edges",
    "max_stitch_overlap_edges",
    "status",
]

SUMMARY_FIELDS = [
    "samples",
    "stitched_records",
    "assigned_stitched_records",
    "mean_record_kmer_fraction_weighted",
    "mean_transcript_kmer_fraction_weighted",
    "kmer_multi_truth_gene_records",
    "kmer_multi_truth_gene_record_fraction",
    "kmer_multi_truth_transcript_records",
    "kmer_multi_truth_transcript_record_fraction",
    "max_supported_truth_genes",
    "max_supported_truth_transcripts",
    "min_stitch_overlap_edges",
    "max_stitch_overlap_edges",
    "failed_samples",
    "gate_max_multi_truth_gene_fraction",
    "gate_max_multi_truth_gene_records",
    "gate_min_assigned_fraction",
    "gate_pass",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        action="append",
        required=True,
        help="stitched summary TSV path, or label=path",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--max-multi-truth-gene-fraction", type=float, default=0.0)
    parser.add_argument("--max-multi-truth-gene-records", type=int, default=0)
    parser.add_argument("--min-assigned-fraction", type=float, default=1.0)
    args = parser.parse_args()

    if not 0.0 <= args.max_multi_truth_gene_fraction <= 1.0:
        parser.error("--max-multi-truth-gene-fraction must be in 0..1")
    if args.max_multi_truth_gene_records < 0:
        parser.error("--max-multi-truth-gene-records must be non-negative")
    if not 0.0 <= args.min_assigned_fraction <= 1.0:
        parser.error("--min-assigned-fraction must be in 0..1")

    rows = [load_summary(spec) for spec in args.summary]
    for row in rows:
        row["status"] = sample_status(row, args)
    summary = summarize(rows, args)
    write_tsv(args.out, [project(row, DETAIL_FIELDS) for row in rows], DETAIL_FIELDS)
    write_tsv(args.summary_out, [summary], SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def load_summary(spec: str) -> dict[str, str]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        path = Path(raw_path)
    else:
        path = Path(spec)
        label = path.stem.removesuffix(".stitched.summary")
    with path.open(newline="") as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    row = dict(row)
    row["label"] = label
    row["path"] = str(path)
    return row


def sample_status(row: dict[str, str], args: argparse.Namespace) -> str:
    stitched = as_int(row["stitched_records"])
    assigned_fraction = ratio(as_int(row["assigned_stitched_records"]), stitched)
    multi_gene_records = as_int(row["kmer_multi_truth_gene_records"])
    multi_gene_fraction = as_float(row["kmer_multi_truth_gene_record_fraction"])
    if multi_gene_records > args.max_multi_truth_gene_records:
        return "fail_multi_truth_gene_records"
    if multi_gene_fraction > args.max_multi_truth_gene_fraction:
        return "fail_multi_truth_gene_fraction"
    if assigned_fraction < args.min_assigned_fraction:
        return "fail_assigned_fraction"
    return "pass"


def summarize(rows: list[dict[str, str]], args: argparse.Namespace) -> dict[str, str]:
    stitched = sum(as_int(row["stitched_records"]) for row in rows)
    assigned = sum(as_int(row["assigned_stitched_records"]) for row in rows)
    multi_gene = sum(as_int(row["kmer_multi_truth_gene_records"]) for row in rows)
    multi_tx = sum(as_int(row["kmer_multi_truth_transcript_records"]) for row in rows)
    failed = [row["label"] for row in rows if row["status"] != "pass"]
    return {
        "samples": str(len(rows)),
        "stitched_records": str(stitched),
        "assigned_stitched_records": str(assigned),
        "mean_record_kmer_fraction_weighted": fmt(
            weighted_mean(rows, "mean_record_kmer_fraction", "stitched_records")
        ),
        "mean_transcript_kmer_fraction_weighted": fmt(
            weighted_mean(rows, "mean_transcript_kmer_fraction", "stitched_records")
        ),
        "kmer_multi_truth_gene_records": str(multi_gene),
        "kmer_multi_truth_gene_record_fraction": fmt(ratio(multi_gene, stitched)),
        "kmer_multi_truth_transcript_records": str(multi_tx),
        "kmer_multi_truth_transcript_record_fraction": fmt(ratio(multi_tx, stitched)),
        "max_supported_truth_genes": str(
            max((as_int(row["max_supported_truth_genes"]) for row in rows), default=0)
        ),
        "max_supported_truth_transcripts": str(
            max((as_int(row["max_supported_truth_transcripts"]) for row in rows), default=0)
        ),
        "min_stitch_overlap_edges": str(
            min((as_int(row["min_stitch_overlap_edges"]) for row in rows), default=0)
        ),
        "max_stitch_overlap_edges": str(
            max((as_int(row["max_stitch_overlap_edges"]) for row in rows), default=0)
        ),
        "failed_samples": ",".join(failed),
        "gate_max_multi_truth_gene_fraction": fmt(args.max_multi_truth_gene_fraction),
        "gate_max_multi_truth_gene_records": str(args.max_multi_truth_gene_records),
        "gate_min_assigned_fraction": fmt(args.min_assigned_fraction),
        "gate_pass": str(int(not failed)),
    }


def weighted_mean(rows: list[dict[str, str]], value_field: str, weight_field: str) -> float:
    weight_sum = sum(as_int(row[weight_field]) for row in rows)
    if not weight_sum:
        return 0.0
    return sum(
        as_float(row[value_field]) * as_int(row[weight_field])
        for row in rows
    ) / weight_sum


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def project(row: dict[str, str], fields: list[str]) -> dict[str, str]:
    return {field: row.get(field, "") for field in fields}


def ratio(num: int, den: int) -> float:
    return num / den if den else 0.0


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
