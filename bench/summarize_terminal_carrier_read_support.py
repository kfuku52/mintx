#!/usr/bin/env python3
"""Measure raw-read support for terminal carrier intervals."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.probe_partial_terminal_extensions import read_fastx  # noqa: E402


DETAIL_FIELDS = [
    "target_id",
    "dataset",
    "case",
    "output_gene",
    "transcript",
    "best_source_id",
    "carrier_record",
    "carrier_interval_start",
    "carrier_interval_end",
    "interval_bases",
    "interval_kmers",
    "read_supported_kmers",
    "read_supported_fraction",
    "min_kmer_read_support",
    "mean_kmer_read_support",
    "spanning_reads",
    "max_read_covered_kmers",
    "max_read_covered_fraction",
    "fully_read_supported",
    "has_spanning_read",
    "status",
]

SUMMARY_FIELDS = [
    "group",
    "target_rows",
    "fully_read_supported_rows",
    "spanning_read_rows",
    "mean_read_supported_fraction",
    "mean_min_kmer_read_support",
    "mean_mean_kmer_read_support",
    "mean_max_read_covered_fraction",
    "mean_spanning_reads",
]


DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-summary", required=True, type=Path)
    parser.add_argument("--carrier-intervals", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-kmer-support", type=int, default=1)
    parser.add_argument("--scan-revcomp-reads", action=argparse.BooleanOptionalAction, default=True)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    if args.min_kmer_support <= 0:
        parser.error("--min-kmer-support must be positive")

    cases = {row["case"]: row for row in read_tsv(args.case_summary)}
    read_cache: dict[tuple[str, str], list[str]] = {}
    fasta_cache: dict[str, dict[str, str]] = {}
    rows = [
        score_row(row, cases[row["case"]], read_cache, fasta_cache, args)
        for row in read_tsv(args.carrier_intervals)
        if row.get("status") == "ok"
    ]
    write_tsv(args.out, rows, DETAIL_FIELDS)
    write_tsv(args.summary_out, summarize(rows), SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def score_row(
    row: dict[str, str],
    case: dict[str, str],
    read_cache: dict[tuple[str, str], list[str]],
    fasta_cache: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    assembly = cached_fasta(fasta_cache, case["assembly"])
    carrier_seq = assembly.get(row["carrier_record"], "")
    start = as_int(row["largest_interval_start"])
    end = as_int(row["largest_interval_end"])
    if not carrier_seq or end < start or start < 0 or end >= len(carrier_seq):
        return empty_row(row, "missing_interval")

    interval = carrier_seq[start : end + 1].upper()
    interval_kmers = positioned_kmers(interval, args.k)
    if not interval_kmers:
        return empty_row(row, "short_interval")
    reads = cached_reads(read_cache, case, args.scan_revcomp_reads)
    support = {pos: 0 for pos, _kmer in interval_kmers}
    max_read_covered = 0
    spanning_reads = 0
    interval_kmer_set = {kmer for _pos, kmer in interval_kmers}
    for read in reads:
        read_kmers = kmers(read, args.k)
        if not read_kmers:
            continue
        covered_positions = [pos for pos, kmer in interval_kmers if kmer in read_kmers]
        if not covered_positions:
            continue
        for pos in covered_positions:
            support[pos] += 1
        max_read_covered = max(max_read_covered, len(set(covered_positions)))
        if len(set(covered_positions)) == len(interval_kmers):
            spanning_reads += 1
    counts = list(support.values())
    supported = sum(count >= args.min_kmer_support for count in counts)
    min_support = min(counts) if counts else 0
    mean_support = sum(counts) / len(counts) if counts else 0.0
    supported_fraction = supported / len(counts) if counts else 0.0
    max_read_fraction = max_read_covered / len(interval_kmers) if interval_kmers else 0.0
    return {
        "target_id": row.get("target_id", ""),
        "dataset": row.get("dataset", ""),
        "case": row.get("case", ""),
        "output_gene": row.get("output_gene", ""),
        "transcript": row.get("transcript", ""),
        "best_source_id": row.get("best_source_id", ""),
        "carrier_record": row.get("carrier_record", ""),
        "carrier_interval_start": str(start),
        "carrier_interval_end": str(end),
        "interval_bases": str(len(interval)),
        "interval_kmers": str(len(interval_kmers)),
        "read_supported_kmers": str(supported),
        "read_supported_fraction": fmt(supported_fraction),
        "min_kmer_read_support": str(min_support),
        "mean_kmer_read_support": fmt(mean_support),
        "spanning_reads": str(spanning_reads),
        "max_read_covered_kmers": str(max_read_covered),
        "max_read_covered_fraction": fmt(max_read_fraction),
        "fully_read_supported": bool_text(supported == len(interval_kmers)),
        "has_spanning_read": bool_text(spanning_reads > 0),
        "status": "ok",
    }


def cached_reads(
    cache: dict[tuple[str, str], list[str]],
    case: dict[str, str],
    scan_revcomp: bool,
) -> list[str]:
    key = (case["left"], case.get("right", ""), str(scan_revcomp))
    if key not in cache:
        reads = read_fastx(Path(case["left"]))
        if case.get("right"):
            reads.extend(read_fastx(Path(case["right"])))
        if scan_revcomp:
            reads = reads + [revcomp(read) for read in reads]
        cache[key] = [read.upper() for read in reads]
    return cache[key]


def cached_fasta(cache: dict[str, dict[str, str]], path: str) -> dict[str, str]:
    if path not in cache:
        cache[path] = read_fasta(Path(path))
    return cache[path]


def positioned_kmers(seq: str, k: int) -> list[tuple[int, str]]:
    seq = seq.upper()
    if len(seq) < k:
        return []
    return [
        (idx, seq[idx : idx + k])
        for idx in range(0, len(seq) - k + 1)
        if set(seq[idx : idx + k]) <= {"A", "C", "G", "T"}
    ]


def kmers(seq: str, k: int) -> set[str]:
    return {kmer for _idx, kmer in positioned_kmers(seq, k)}


def revcomp(seq: str) -> str:
    return seq.translate(DNA_COMPLEMENT)[::-1]


def empty_row(row: dict[str, str], status: str) -> dict[str, str]:
    out = {field: "" for field in DETAIL_FIELDS}
    for field in [
        "target_id",
        "dataset",
        "case",
        "output_gene",
        "transcript",
        "best_source_id",
        "carrier_record",
    ]:
        out[field] = row.get(field, "")
    out["status"] = status
    return out


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    ok_rows = [row for row in rows if row["status"] == "ok"]
    return [summarize_group("all", ok_rows)]


def summarize_group(name: str, rows: list[dict[str, str]]) -> dict[str, str]:
    return {
        "group": name,
        "target_rows": str(len(rows)),
        "fully_read_supported_rows": str(sum(row["fully_read_supported"] == "1" for row in rows)),
        "spanning_read_rows": str(sum(row["has_spanning_read"] == "1" for row in rows)),
        "mean_read_supported_fraction": fmt(mean(as_float(row["read_supported_fraction"]) for row in rows)),
        "mean_min_kmer_read_support": fmt(mean(as_int(row["min_kmer_read_support"]) for row in rows)),
        "mean_mean_kmer_read_support": fmt(mean(as_float(row["mean_kmer_read_support"]) for row in rows)),
        "mean_max_read_covered_fraction": fmt(mean(as_float(row["max_read_covered_fraction"]) for row in rows)),
        "mean_spanning_reads": fmt(mean(as_int(row["spanning_reads"]) for row in rows)),
    }


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    header: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records[header.split()[0]] = "".join(parts).upper()
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        records[header.split()[0]] = "".join(parts).upper()
    return records


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def mean(values) -> float:
    vals = list(values)
    return sum(vals) / len(vals) if vals else 0.0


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


def bool_text(value: bool) -> str:
    return "1" if value else "0"


if __name__ == "__main__":
    raise SystemExit(main())
