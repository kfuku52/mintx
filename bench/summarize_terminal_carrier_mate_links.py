#!/usr/bin/env python3
"""Measure mate-pair links from best source candidates to carrier intervals."""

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
    "source_anchor_reads",
    "carrier_anchor_reads",
    "source_to_carrier_pair_reads",
    "source_to_carrier_pair_fraction",
    "max_source_anchor_kmers",
    "max_carrier_anchor_kmers",
    "mean_source_anchor_kmers_in_links",
    "mean_carrier_anchor_kmers_in_links",
    "has_pair_link",
    "status",
]

SUMMARY_FIELDS = [
    "group",
    "target_rows",
    "targets_with_pair_link",
    "mean_source_anchor_reads",
    "mean_carrier_anchor_reads",
    "mean_source_to_carrier_pair_reads",
    "mean_source_to_carrier_pair_fraction",
    "mean_max_source_anchor_kmers",
    "mean_max_carrier_anchor_kmers",
]


DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-summary", required=True, type=Path)
    parser.add_argument("--edge-candidates", required=True, type=Path)
    parser.add_argument("--edge-fasta", required=True, type=Path)
    parser.add_argument("--pair-combinations", required=True, type=Path)
    parser.add_argument("--carrier-intervals", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-source-anchor-kmers", type=int, default=3)
    parser.add_argument("--min-carrier-anchor-kmers", type=int, default=3)
    parser.add_argument("--scan-revcomp-reads", action=argparse.BooleanOptionalAction, default=True)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    if args.min_source_anchor_kmers <= 0:
        parser.error("--min-source-anchor-kmers must be positive")
    if args.min_carrier_anchor_kmers <= 0:
        parser.error("--min-carrier-anchor-kmers must be positive")

    cases = {row["case"]: row for row in read_tsv(args.case_summary)}
    edge_rows = [row for row in read_tsv(args.edge_candidates) if row.get("status") == "materialized"]
    edge_seqs = read_fasta(args.edge_fasta)
    pair_rows = [row for row in read_tsv(args.pair_combinations) if row.get("status") == "ok"]
    source_seqs = best_source_sequences(edge_rows, edge_seqs, pair_rows)

    fasta_cache: dict[str, dict[str, str]] = {}
    read_cache: dict[tuple[str, str], list[tuple[str, str]]] = {}
    rows = [
        score_row(row, source_seqs, cases[row["case"]], fasta_cache, read_cache, args)
        for row in read_tsv(args.carrier_intervals)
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
    case: dict[str, str],
    fasta_cache: dict[str, dict[str, str]],
    read_cache: dict[tuple[str, str], list[tuple[str, str]]],
    args: argparse.Namespace,
) -> dict[str, str]:
    source_seq = source_seqs.get(row["best_source_id"], "")
    assembly = cached_fasta(fasta_cache, case["assembly"])
    carrier_seq = assembly.get(row["carrier_record"], "")
    start = as_int(row["largest_interval_start"])
    end = as_int(row["largest_interval_end"])
    if not source_seq or not carrier_seq or end < start or start < 0 or end >= len(carrier_seq):
        return empty_row(row, "missing_sequence")

    carrier_interval = carrier_seq[start : end + 1]
    source_kmers = kmers(source_seq, args.k)
    carrier_kmers = kmers(carrier_interval, args.k)
    if not source_kmers or not carrier_kmers:
        return empty_row(row, "missing_kmers")

    source_anchor_reads = 0
    carrier_anchor_reads = 0
    pair_link_reads = 0
    max_source_anchor = 0
    max_carrier_anchor = 0
    linked_source_anchors: list[int] = []
    linked_carrier_anchors: list[int] = []
    for left, right in cached_read_pairs(read_cache, case, args.scan_revcomp_reads):
        left_source = max_shared_kmers(left, source_kmers, args.k)
        right_source = max_shared_kmers(right, source_kmers, args.k)
        left_carrier = max_shared_kmers(left, carrier_kmers, args.k)
        right_carrier = max_shared_kmers(right, carrier_kmers, args.k)

        source_anchor = max(left_source, right_source)
        carrier_anchor = max(left_carrier, right_carrier)
        if source_anchor >= args.min_source_anchor_kmers:
            source_anchor_reads += 1
        if carrier_anchor >= args.min_carrier_anchor_kmers:
            carrier_anchor_reads += 1
        max_source_anchor = max(max_source_anchor, source_anchor)
        max_carrier_anchor = max(max_carrier_anchor, carrier_anchor)

        link_a = left_source >= args.min_source_anchor_kmers and right_carrier >= args.min_carrier_anchor_kmers
        link_b = right_source >= args.min_source_anchor_kmers and left_carrier >= args.min_carrier_anchor_kmers
        if link_a or link_b:
            pair_link_reads += 1
            linked_source_anchors.append(max(left_source if link_a else 0, right_source if link_b else 0))
            linked_carrier_anchors.append(max(right_carrier if link_a else 0, left_carrier if link_b else 0))

    total_pairs = len(cached_read_pairs(read_cache, case, args.scan_revcomp_reads))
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
        "source_anchor_reads": str(source_anchor_reads),
        "carrier_anchor_reads": str(carrier_anchor_reads),
        "source_to_carrier_pair_reads": str(pair_link_reads),
        "source_to_carrier_pair_fraction": fmt(pair_link_reads / total_pairs if total_pairs else 0.0),
        "max_source_anchor_kmers": str(max_source_anchor),
        "max_carrier_anchor_kmers": str(max_carrier_anchor),
        "mean_source_anchor_kmers_in_links": fmt(mean(linked_source_anchors)),
        "mean_carrier_anchor_kmers_in_links": fmt(mean(linked_carrier_anchors)),
        "has_pair_link": bool_text(pair_link_reads > 0),
        "status": "ok",
    }


def max_shared_kmers(read: str, target_kmers: set[str], k: int) -> int:
    return len(kmers(read, k) & target_kmers)


def cached_read_pairs(
    cache: dict[tuple[str, str], list[tuple[str, str]]],
    case: dict[str, str],
    scan_revcomp: bool,
) -> list[tuple[str, str]]:
    key = (case["left"], case.get("right", ""), str(scan_revcomp))
    if key not in cache:
        if case.get("right"):
            left_reads = read_fastx(Path(case["left"]))
            right_reads = read_fastx(Path(case["right"]))
            pairs = [
                (left.upper(), right.upper())
                for left, right in zip(left_reads, right_reads, strict=False)
            ]
        else:
            pairs = [(read.upper(), "") for read in read_fastx(Path(case["left"]))]
        if scan_revcomp:
            pairs = pairs + [(revcomp(left), revcomp(right)) for left, right in pairs]
        cache[key] = pairs
    return cache[key]


def cached_fasta(cache: dict[str, dict[str, str]], path: str) -> dict[str, str]:
    if path not in cache:
        cache[path] = read_fasta(Path(path))
    return cache[path]


def kmers(seq: str, k: int) -> set[str]:
    seq = seq.upper()
    if len(seq) < k:
        return set()
    return {
        seq[idx : idx + k]
        for idx in range(0, len(seq) - k + 1)
        if set(seq[idx : idx + k]) <= {"A", "C", "G", "T"}
    }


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
    linked = [row for row in rows if row["has_pair_link"] == "1"]
    return {
        "group": name,
        "target_rows": str(len(rows)),
        "targets_with_pair_link": str(len(linked)),
        "mean_source_anchor_reads": fmt(mean(as_int(row["source_anchor_reads"]) for row in rows)),
        "mean_carrier_anchor_reads": fmt(mean(as_int(row["carrier_anchor_reads"]) for row in rows)),
        "mean_source_to_carrier_pair_reads": fmt(mean(as_int(row["source_to_carrier_pair_reads"]) for row in rows)),
        "mean_source_to_carrier_pair_fraction": fmt(mean(as_float(row["source_to_carrier_pair_fraction"]) for row in rows)),
        "mean_max_source_anchor_kmers": fmt(mean(as_int(row["max_source_anchor_kmers"]) for row in rows)),
        "mean_max_carrier_anchor_kmers": fmt(mean(as_int(row["max_carrier_anchor_kmers"]) for row in rows)),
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
