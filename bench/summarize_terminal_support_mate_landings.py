#!/usr/bin/env python3
"""Measure mate landings for read-supported near-below terminal extensions."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.probe_partial_terminal_extensions import (  # noqa: E402
    best_read_extension,
    compatible_extension,
    oriented_reads,
    read_fastx,
    read_fasta_by_name,
)


DETAIL_FIELDS = [
    "dataset",
    "case",
    "output_gene",
    "transcript",
    "side",
    "gap_kmers",
    "best_record",
    "best_extension",
    "best_extension_bases",
    "supporting_reads",
    "mate_landing_reads",
    "mate_landing_fraction",
    "mate_landing_records",
    "mate_landing_record_count",
    "mate_landing_other_record_count",
    "max_mate_anchor_kmers",
    "status",
]

SUMMARY_FIELDS = [
    "group",
    "target_sides",
    "supporting_reads",
    "mate_landing_reads",
    "mate_landing_fraction",
    "sides_with_mate_landing",
    "sides_with_other_record_landing",
    "genes_with_mate_landing",
    "genes_with_other_record_landing",
    "mean_mate_landing_records",
    "mean_max_mate_anchor_kmers",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-summary", required=True, type=Path)
    parser.add_argument("--terminal-support", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-anchor", type=int, default=35)
    parser.add_argument("--max-overlap", type=int, default=140)
    parser.add_argument("--max-extension-bases", type=int, default=160)
    parser.add_argument("--min-mate-anchor-kmers", type=int, default=3)
    parser.add_argument(
        "--scan-revcomp-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    args = parser.parse_args()

    cases = {row["case"]: row for row in read_tsv(args.case_summary)}
    rows = [scan_row(row, cases[row["case"]], args) for row in read_tsv(args.terminal_support)]
    write_tsv(args.out, rows, DETAIL_FIELDS)
    write_tsv(args.summary_out, summarize(rows), SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def scan_row(row: dict[str, str], case: dict[str, str], args: argparse.Namespace) -> dict[str, str]:
    extension = best_extension_from_profile(row.get("best_support_profile", ""))
    if not extension or not row.get("best_record"):
        return output_row(row, extension, 0, 0, Counter(), 0)
    records = read_fasta_by_name(Path(case["assembly"]))
    source = records.get(row["best_record"])
    if source is None:
        return output_row(row, extension, 0, 0, Counter(), 0)
    gene_records = {
        name: record
        for name, record in records.items()
        if name.startswith(f"{row['output_gene']}_i")
    }
    gene_kmers = {
        name: kmers(record.seq, args.k)
        for name, record in gene_records.items()
    }
    read_pairs = paired_reads(Path(case["left"]), Path(case["right"]) if case.get("right") else None)
    supporting_reads = 0
    mate_landing_reads = 0
    landing_records: Counter[str] = Counter()
    max_anchor = 0
    for read, mate in read_pairs:
        match = best_read_extension(
            source.seq,
            row["side"],
            read,
            args.min_anchor,
            args.max_overlap,
            args.max_extension_bases,
            args.scan_revcomp_reads,
        )
        if match is None or not compatible_extension(extension, match[0], side=row["side"]):
            continue
        supporting_reads += 1
        landed, anchor = mate_landings(mate, gene_kmers, args.k, args.min_mate_anchor_kmers, args.scan_revcomp_reads)
        if landed:
            mate_landing_reads += 1
            max_anchor = max(max_anchor, anchor)
            for record_id in landed:
                landing_records[record_id] += 1
    return output_row(row, extension, supporting_reads, mate_landing_reads, landing_records, max_anchor)


def best_extension_from_profile(profile: str) -> str:
    if not profile:
        return ""
    first = profile.split(";", 1)[0]
    parts = first.split(":", 3)
    return parts[3] if len(parts) == 4 else ""


def mate_landings(
    mate: str,
    gene_kmers: dict[str, set[str]],
    k: int,
    min_anchor_kmers: int,
    scan_revcomp: bool,
) -> tuple[list[str], int]:
    if not mate:
        return [], 0
    best: list[str] = []
    max_anchor = 0
    for oriented in oriented_reads(mate, scan_revcomp):
        mate_kmers = kmers(oriented, k)
        if not mate_kmers:
            continue
        for record_id, record_kmers in gene_kmers.items():
            shared = len(mate_kmers & record_kmers)
            max_anchor = max(max_anchor, shared)
            if shared >= min_anchor_kmers:
                best.append(record_id)
    return sorted(set(best)), max_anchor


def output_row(
    row: dict[str, str],
    extension: str,
    supporting_reads: int,
    mate_landing_reads: int,
    landing_records: Counter[str],
    max_anchor: int,
) -> dict[str, str]:
    other_records = [record for record in landing_records if record != row.get("best_record", "")]
    status = (
        "other_record_landing"
        if other_records
        else "source_only_landing"
        if landing_records
        else "no_mate_landing"
    )
    return {
        "dataset": row.get("dataset", ""),
        "case": row.get("case", ""),
        "output_gene": row.get("output_gene", ""),
        "transcript": row.get("transcript", ""),
        "side": row.get("side", ""),
        "gap_kmers": row.get("gap_kmers", ""),
        "best_record": row.get("best_record", ""),
        "best_extension": extension,
        "best_extension_bases": str(len(extension)),
        "supporting_reads": str(supporting_reads),
        "mate_landing_reads": str(mate_landing_reads),
        "mate_landing_fraction": fmt(mate_landing_reads / supporting_reads if supporting_reads else 0.0),
        "mate_landing_records": ",".join(
            f"{record}:{landing_records[record]}" for record in sorted(landing_records)
        ),
        "mate_landing_record_count": str(len(landing_records)),
        "mate_landing_other_record_count": str(len(other_records)),
        "max_mate_anchor_kmers": str(max_anchor),
        "status": status,
    }


def paired_reads(left: Path, right: Path | None) -> list[tuple[str, str]]:
    if right is None:
        return [(read, "") for read in read_fastx(left)]
    left_reads = read_fastx(left)
    right_reads = read_fastx(right)
    pairs = [
        (left_read, right_read)
        for left_read, right_read in zip(left_reads, right_reads, strict=False)
    ]
    pairs.extend(
        (right_read, left_read)
        for left_read, right_read in zip(left_reads, right_reads, strict=False)
    )
    return pairs


def kmers(seq: str, k: int) -> set[str]:
    seq = seq.upper()
    if len(seq) < k:
        return set()
    return {seq[idx : idx + k] for idx in range(0, len(seq) - k + 1)}


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    groups = [("all", rows)]
    for side in ["left", "right"]:
        groups.append((f"side={side}", [row for row in rows if row["side"] == side]))
    return [summarize_group(name, group) for name, group in groups]


def summarize_group(name: str, rows: list[dict[str, str]]) -> dict[str, str]:
    supporting = sum(as_int(row["supporting_reads"]) for row in rows)
    landing = sum(as_int(row["mate_landing_reads"]) for row in rows)
    landing_rows = [row for row in rows if as_int(row["mate_landing_reads"]) > 0]
    other_rows = [row for row in rows if as_int(row["mate_landing_other_record_count"]) > 0]
    return {
        "group": name,
        "target_sides": str(len(rows)),
        "supporting_reads": str(supporting),
        "mate_landing_reads": str(landing),
        "mate_landing_fraction": fmt(landing / supporting if supporting else 0.0),
        "sides_with_mate_landing": str(len(landing_rows)),
        "sides_with_other_record_landing": str(len(other_rows)),
        "genes_with_mate_landing": str(len({gene_key(row) for row in landing_rows})),
        "genes_with_other_record_landing": str(len({gene_key(row) for row in other_rows})),
        "mean_mate_landing_records": fmt(
            mean(as_int(row["mate_landing_record_count"]) for row in rows)
        ),
        "mean_max_mate_anchor_kmers": fmt(mean(as_int(row["max_mate_anchor_kmers"]) for row in rows)),
    }


def gene_key(row: dict[str, str]) -> str:
    return f"{row['dataset']}:{row['output_gene']}"


def mean(values) -> float:
    vals = list(values)
    return sum(vals) / len(vals) if vals else 0.0


def as_int(value: str) -> int:
    try:
        return int(float(value or "0"))
    except ValueError:
        return 0


def fmt(value: float) -> str:
    return f"{value:.6g}"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
