#!/usr/bin/env python3
"""Summarize truth-assignment risk for materialized pack/path records."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


KEY_VALUE_RE = re.compile(r"(\S+?)=([^\s]+)")
TRUTH_ID_RE = re.compile(r"^(?P<gene>.+?)_i\d+(?:\b|$)")

DETAIL_FIELDS = [
    "record_id",
    "materialization_type",
    "stitch_member_count",
    "stitch_overlap_edges",
    "stitch_overlap_path_records",
    "assigned",
    "truth_gene",
    "truth_transcript",
    "record_kmer_fraction",
    "transcript_kmer_fraction",
    "supported_truth_gene_count",
    "supported_truth_transcript_count",
    "supported_truth_genes",
    "supported_truth_transcripts",
    "kmer_multi_truth_gene",
    "kmer_multi_truth_transcript",
]

SUMMARY_FIELDS = [
    "stitched_records",
    "spacer_pack_records",
    "exact_overlap_path_records",
    "read_thread_path_records",
    "assigned_stitched_records",
    "unassigned_stitched_records",
    "mean_record_kmer_fraction",
    "mean_transcript_kmer_fraction",
    "kmer_multi_truth_gene_records",
    "kmer_multi_truth_gene_record_fraction",
    "kmer_multi_truth_transcript_records",
    "kmer_multi_truth_transcript_record_fraction",
    "max_supported_truth_genes",
    "max_supported_truth_transcripts",
    "min_stitch_member_count",
    "max_stitch_member_count",
    "min_stitch_overlap_edges",
    "max_stitch_overlap_edges",
    "k",
    "min_record_kmer_fraction",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--truth", required=True, type=Path)
    parser.add_argument("--per-record", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-record-kmer-fraction", type=float, default=0.05)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    if not 0.0 <= args.min_record_kmer_fraction <= 1.0:
        parser.error("--min-record-kmer-fraction must be in 0..1")

    assembly = read_fasta(args.assembly)
    truth = read_fasta(args.truth)
    assignments = {
        row["record_id"]: row
        for row in read_tsv(args.per_record)
    }
    truth_profiles = {
        name: {
            "gene": truth_gene(name),
            "kmers": kmers(record["seq"], args.k),
        }
        for name, record in truth.items()
    }

    rows = []
    for record_id, record in assembly.items():
        attrs = record["attrs"]
        is_spacer_pack = attrs.get("pair_graph_stitched_pack") == "1"
        is_exact_path = attrs.get("exact_overlap_path") == "1"
        is_thread_path = attrs.get("read_thread_path") == "1"
        if not is_spacer_pack and not is_exact_path and not is_thread_path:
            continue
        record_kmers = kmers(record["seq"], args.k)
        supported_genes: set[str] = set()
        supported_transcripts: set[str] = set()
        for truth_id, profile in truth_profiles.items():
            shared = len(record_kmers & profile["kmers"])
            if not record_kmers or shared / len(record_kmers) < args.min_record_kmer_fraction:
                continue
            supported_genes.add(profile["gene"])
            supported_transcripts.add(truth_id)
        assignment = assignments.get(record_id, {})
        rows.append(
            {
                "record_id": record_id,
                "materialization_type": (
                    "read_thread_path"
                    if is_thread_path
                    else "exact_overlap_path" if is_exact_path else "spacer_pack"
                ),
                "stitch_member_count": attrs.get(
                    "path_record_count" if is_exact_path or is_thread_path else "stitch_member_count",
                    "0",
                ),
                "stitch_overlap_edges": str(
                    max(0, as_int(attrs.get("path_record_count", "0")) - 1)
                    if is_exact_path or is_thread_path
                    else attrs.get("stitch_overlap_edges", "0")
                ),
                "stitch_overlap_path_records": attrs.get(
                    "path_record_count"
                    if is_exact_path or is_thread_path
                    else "stitch_overlap_path_records",
                    "0",
                ),
                "assigned": assignment.get("assigned", "0"),
                "truth_gene": assignment.get("truth_gene", ""),
                "truth_transcript": assignment.get("truth_transcript", ""),
                "record_kmer_fraction": assignment.get("record_kmer_fraction", "0"),
                "transcript_kmer_fraction": assignment.get("transcript_kmer_fraction", "0"),
                "supported_truth_gene_count": str(len(supported_genes)),
                "supported_truth_transcript_count": str(len(supported_transcripts)),
                "supported_truth_genes": ",".join(sorted(supported_genes)),
                "supported_truth_transcripts": ",".join(sorted(supported_transcripts)),
                "kmer_multi_truth_gene": str(int(len(supported_genes) > 1)),
                "kmer_multi_truth_transcript": str(int(len(supported_transcripts) > 1)),
            }
        )

    write_tsv(args.out, rows, DETAIL_FIELDS)
    write_tsv(args.summary_out, [summarize(rows, args)], SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def summarize(rows: list[dict[str, str]], args: argparse.Namespace) -> dict[str, str]:
    stitched = len(rows)
    multi_gene = sum(as_int(row["kmer_multi_truth_gene"]) for row in rows)
    multi_tx = sum(as_int(row["kmer_multi_truth_transcript"]) for row in rows)
    spacer_packs = sum(row["materialization_type"] == "spacer_pack" for row in rows)
    exact_paths = sum(row["materialization_type"] == "exact_overlap_path" for row in rows)
    thread_paths = sum(row["materialization_type"] == "read_thread_path" for row in rows)
    return {
        "stitched_records": str(stitched),
        "spacer_pack_records": str(spacer_packs),
        "exact_overlap_path_records": str(exact_paths),
        "read_thread_path_records": str(thread_paths),
        "assigned_stitched_records": str(sum(as_int(row["assigned"]) for row in rows)),
        "unassigned_stitched_records": str(sum(1 - as_int(row["assigned"]) for row in rows)),
        "mean_record_kmer_fraction": fmt(
            mean(as_float(row["record_kmer_fraction"]) for row in rows)
        ),
        "mean_transcript_kmer_fraction": fmt(
            mean(as_float(row["transcript_kmer_fraction"]) for row in rows)
        ),
        "kmer_multi_truth_gene_records": str(multi_gene),
        "kmer_multi_truth_gene_record_fraction": fmt(ratio(multi_gene, stitched)),
        "kmer_multi_truth_transcript_records": str(multi_tx),
        "kmer_multi_truth_transcript_record_fraction": fmt(ratio(multi_tx, stitched)),
        "max_supported_truth_genes": str(
            max((as_int(row["supported_truth_gene_count"]) for row in rows), default=0)
        ),
        "max_supported_truth_transcripts": str(
            max((as_int(row["supported_truth_transcript_count"]) for row in rows), default=0)
        ),
        "min_stitch_member_count": str(
            min((as_int(row["stitch_member_count"]) for row in rows), default=0)
        ),
        "max_stitch_member_count": str(
            max((as_int(row["stitch_member_count"]) for row in rows), default=0)
        ),
        "min_stitch_overlap_edges": str(
            min((as_int(row["stitch_overlap_edges"]) for row in rows), default=0)
        ),
        "max_stitch_overlap_edges": str(
            max((as_int(row["stitch_overlap_edges"]) for row in rows), default=0)
        ),
        "k": str(args.k),
        "min_record_kmer_fraction": fmt(args.min_record_kmer_fraction),
    }


def read_fasta(path: Path) -> dict[str, dict[str, str | dict[str, str]]]:
    records: dict[str, dict[str, str | dict[str, str]]] = {}
    header: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    add_record(records, header, parts)
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        add_record(records, header, parts)
    return records


def add_record(
    records: dict[str, dict[str, str | dict[str, str]]],
    header: str,
    parts: list[str],
) -> None:
    name = header.split()[0]
    records[name] = {
        "header": header,
        "seq": "".join(parts).upper(),
        "attrs": dict(KEY_VALUE_RE.findall(header)),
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


def truth_gene(name: str) -> str:
    match = TRUTH_ID_RE.match(name)
    return match.group("gene") if match else name


def kmers(seq: str, k: int) -> set[str]:
    seq = seq.upper()
    if len(seq) < k:
        return set()
    return {
        seq[idx : idx + k]
        for idx in range(0, len(seq) - k + 1)
        if set(seq[idx : idx + k]) <= {"A", "C", "G", "T"}
    }


def mean(values) -> float:
    vals = list(values)
    return sum(vals) / len(vals) if vals else 0.0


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
