#!/usr/bin/env python3
"""Summarize carrier-record intervals for terminal remaining k-mers."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


DETAIL_FIELDS = [
    "target_id",
    "dataset",
    "case",
    "output_gene",
    "transcript",
    "best_source_type",
    "best_source_id",
    "carrier_record",
    "carrier_bases",
    "best_source_fraction",
    "remaining_missing_kmers",
    "carrier_missing_kmers",
    "carrier_interval_count",
    "largest_interval_kmers",
    "largest_interval_start",
    "largest_interval_end",
    "left_bound_distance_kmers",
    "right_bound_distance_kmers",
    "bounded_interval",
    "best_source_kmers_in_carrier",
    "carrier_interval_fraction_of_missing",
    "status",
]

SUMMARY_FIELDS = [
    "group",
    "target_rows",
    "carrier_rows",
    "bounded_rows",
    "mean_remaining_missing_kmers",
    "mean_carrier_missing_kmers",
    "mean_interval_count",
    "mean_largest_interval_kmers",
    "mean_left_bound_distance_kmers",
    "mean_right_bound_distance_kmers",
    "mean_best_source_kmers_in_carrier",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-summary", required=True, type=Path)
    parser.add_argument("--edge-candidates", required=True, type=Path)
    parser.add_argument("--edge-fasta", required=True, type=Path)
    parser.add_argument("--pair-combinations", required=True, type=Path)
    parser.add_argument("--remaining-carriers", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--max-bound-distance-kmers", type=int, default=25)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    if args.max_bound_distance_kmers < 0:
        parser.error("--max-bound-distance-kmers must be non-negative")

    cases = {row["case"]: row for row in read_tsv(args.case_summary)}
    edge_rows = [row for row in read_tsv(args.edge_candidates) if row.get("status") == "materialized"]
    edge_seqs = read_fasta(args.edge_fasta)
    pair_rows = [row for row in read_tsv(args.pair_combinations) if row.get("status") == "ok"]
    source_seqs = best_source_sequences(edge_rows, edge_seqs, pair_rows)
    fasta_cache: dict[tuple[str, str], dict[str, str]] = {}
    rows = [
        score_row(row, source_seqs, cases, fasta_cache, args)
        for row in read_tsv(args.remaining_carriers)
        if row.get("status") == "ok"
    ]
    write_tsv(args.out, rows, DETAIL_FIELDS)
    write_tsv(args.summary_out, summarize(rows), SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def best_source_sequences(
    edge_rows: list[dict[str, str]],
    edge_seqs: dict[str, str],
    pair_rows: list[dict[str, str]],
) -> dict[str, str]:
    by_edge_id = {row["materialized_id"]: row for row in edge_rows}
    seqs: dict[str, str] = {}
    for row in edge_rows:
        if row["materialized_id"] in edge_seqs:
            seqs[row["materialized_id"]] = edge_seqs[row["materialized_id"]]
    for row in pair_rows:
        left = edge_seqs.get(row.get("left_materialized_id", ""))
        right = edge_seqs.get(row.get("right_materialized_id", ""))
        if left and right:
            seqs[row["pair_id"]] = left + ("N" * 100) + right
    return seqs


def score_row(
    row: dict[str, str],
    source_seqs: dict[str, str],
    cases: dict[str, dict[str, str]],
    fasta_cache: dict[tuple[str, str], dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    source_seq = source_seqs.get(row["best_source_id"], "")
    case = cases[row["case"]]
    truth = cached_fasta(fasta_cache, "truth", case["truth"])
    assembly = cached_fasta(fasta_cache, "assembly", case["assembly"])
    carrier_seq = assembly.get(row["top_carrier_record"], "")
    transcript_seq = truth.get(row["transcript"], "")
    if not source_seq or not carrier_seq or not transcript_seq:
        return empty_row(row, "missing_sequence")

    target_kmers = kmers(transcript_seq, args.k)
    source_kmers = kmers(source_seq, args.k)
    missing_kmers = target_kmers - source_kmers
    carrier_positions: list[int] = []
    source_positions: set[int] = set()
    for pos, kmer in positioned_kmers(carrier_seq, args.k):
        if kmer in missing_kmers:
            carrier_positions.append(pos)
        if kmer in source_kmers:
            source_positions.add(pos)

    if not carrier_positions:
        return empty_row(row, "no_carrier_positions")
    intervals = contiguous_intervals(carrier_positions)
    largest = max(intervals, key=lambda item: (item[1] - item[0], -item[0]))
    left_distance = distance_to_left_bound(largest[0], source_positions)
    right_distance = distance_to_right_bound(largest[1], source_positions)
    bounded = (
        left_distance >= 0
        and right_distance >= 0
        and left_distance <= args.max_bound_distance_kmers
        and right_distance <= args.max_bound_distance_kmers
    )
    return {
        "target_id": row.get("target_id", ""),
        "dataset": row.get("dataset", ""),
        "case": row.get("case", ""),
        "output_gene": row.get("output_gene", ""),
        "transcript": row.get("transcript", ""),
        "best_source_type": row.get("best_source_type", ""),
        "best_source_id": row.get("best_source_id", ""),
        "carrier_record": row.get("top_carrier_record", ""),
        "carrier_bases": str(len(carrier_seq)),
        "best_source_fraction": row.get("best_source_fraction", ""),
        "remaining_missing_kmers": row.get("best_source_missing_kmers", ""),
        "carrier_missing_kmers": str(len(set(carrier_positions))),
        "carrier_interval_count": str(len(intervals)),
        "largest_interval_kmers": str(largest[1] - largest[0] + 1),
        "largest_interval_start": str(largest[0]),
        "largest_interval_end": str(largest[1] + args.k - 1),
        "left_bound_distance_kmers": str(left_distance),
        "right_bound_distance_kmers": str(right_distance),
        "bounded_interval": bool_text(bounded),
        "best_source_kmers_in_carrier": str(len(source_positions)),
        "carrier_interval_fraction_of_missing": fmt(len(set(carrier_positions)) / len(missing_kmers) if missing_kmers else 0.0),
        "status": "ok",
    }


def contiguous_intervals(positions: list[int]) -> list[tuple[int, int]]:
    unique = sorted(set(positions))
    if not unique:
        return []
    out = []
    start = prev = unique[0]
    for pos in unique[1:]:
        if pos == prev + 1:
            prev = pos
            continue
        out.append((start, prev))
        start = prev = pos
    out.append((start, prev))
    return out


def distance_to_left_bound(start: int, source_positions: set[int]) -> int:
    left = [pos for pos in source_positions if pos < start]
    return start - max(left) if left else -1


def distance_to_right_bound(end: int, source_positions: set[int]) -> int:
    right = [pos for pos in source_positions if pos > end]
    return min(right) - end if right else -1


def empty_row(row: dict[str, str], status: str) -> dict[str, str]:
    out = {field: "" for field in DETAIL_FIELDS}
    for field in [
        "target_id",
        "dataset",
        "case",
        "output_gene",
        "transcript",
        "best_source_type",
        "best_source_id",
    ]:
        out[field] = row.get(field, "")
    out["carrier_record"] = row.get("top_carrier_record", "")
    out["status"] = status
    return out


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    ok_rows = [row for row in rows if row["status"] == "ok"]
    return [summarize_group("all", ok_rows)]


def summarize_group(name: str, rows: list[dict[str, str]]) -> dict[str, str]:
    bounded = [row for row in rows if row["bounded_interval"] == "1"]
    return {
        "group": name,
        "target_rows": str(len(rows)),
        "carrier_rows": str(sum(as_int(row["carrier_missing_kmers"]) > 0 for row in rows)),
        "bounded_rows": str(len(bounded)),
        "mean_remaining_missing_kmers": fmt(mean(as_int(row["remaining_missing_kmers"]) for row in rows)),
        "mean_carrier_missing_kmers": fmt(mean(as_int(row["carrier_missing_kmers"]) for row in rows)),
        "mean_interval_count": fmt(mean(as_int(row["carrier_interval_count"]) for row in rows)),
        "mean_largest_interval_kmers": fmt(mean(as_int(row["largest_interval_kmers"]) for row in rows)),
        "mean_left_bound_distance_kmers": fmt(mean(nonnegative_int(row["left_bound_distance_kmers"]) for row in rows)),
        "mean_right_bound_distance_kmers": fmt(mean(nonnegative_int(row["right_bound_distance_kmers"]) for row in rows)),
        "mean_best_source_kmers_in_carrier": fmt(mean(as_int(row["best_source_kmers_in_carrier"]) for row in rows)),
    }


def kmers(seq: str, k: int) -> set[str]:
    return {kmer for _pos, kmer in positioned_kmers(seq, k)}


def positioned_kmers(seq: str, k: int):
    seq = seq.upper()
    if len(seq) < k:
        return
    for idx in range(0, len(seq) - k + 1):
        kmer = seq[idx : idx + k]
        if set(kmer) <= {"A", "C", "G", "T"}:
            yield idx, kmer


def cached_fasta(cache: dict[tuple[str, str], dict[str, str]], kind: str, path: str) -> dict[str, str]:
    key = (kind, path)
    if key not in cache:
        cache[key] = read_fasta(Path(path))
    return cache[key]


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


def nonnegative_int(value: str) -> int:
    val = as_int(value)
    return val if val >= 0 else 0


def fmt(value: float) -> str:
    return f"{value:.6g}"


def bool_text(value: bool) -> str:
    return "1" if value else "0"


if __name__ == "__main__":
    raise SystemExit(main())
