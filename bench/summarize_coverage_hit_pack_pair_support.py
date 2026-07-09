#!/usr/bin/env python3
"""Summarize paired-read support among coverage-hit isoform pack records."""

from __future__ import annotations

import argparse
import csv
import itertools
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.probe_partial_terminal_extensions import read_fastx  # noqa: E402


DETAIL_FIELDS = [
    "output_gene",
    "transcript",
    "pack_record_count",
    "pack_records",
    "record_pairs",
    "linked_record_pairs",
    "linked_record_pair_fraction",
    "total_pair_link_reads",
    "max_pair_link_reads",
    "min_linked_pair_reads",
    "support_graph_connected",
    "support_components",
    "mean_record_anchor_reads",
    "min_record_anchor_reads",
    "status",
]

SUMMARY_FIELDS = [
    "group",
    "pack_rows",
    "multi_record_pack_rows",
    "supported_pack_rows",
    "connected_pack_rows",
    "mean_linked_record_pair_fraction",
    "mean_total_pair_link_reads",
    "mean_max_pair_link_reads",
    "mean_min_linked_pair_reads",
    "mean_record_anchor_reads",
    "min_record_anchor_reads",
]

DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--coverage-hit", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-anchor-kmers", type=int, default=3)
    parser.add_argument("--scan-revcomp-reads", action=argparse.BooleanOptionalAction, default=True)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    if args.min_anchor_kmers <= 0:
        parser.error("--min-anchor-kmers must be positive")

    records = read_fasta(args.assembly)
    reads = read_pairs(args.left, args.right, args.scan_revcomp_reads)
    rows = [
        score_pack(transcript, record_ids, records, reads, args)
        for hit_row in read_tsv(args.coverage_hit)
        for transcript, record_ids in parse_transcript_records(
            hit_row.get("supported_transcript_min_cover_record_ids", "")
        )
    ]
    write_tsv(args.out, rows, DETAIL_FIELDS)
    write_tsv(args.summary_out, summarize(rows), SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def score_pack(
    transcript: str,
    record_ids: list[str],
    records: dict[str, str],
    reads: list[tuple[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    if not record_ids:
        return empty_row("", transcript, record_ids, "empty_pack")
    missing = [record_id for record_id in record_ids if record_id not in records]
    output_gene = output_gene_from_record(record_ids[0])
    if missing:
        return empty_row(output_gene, transcript, record_ids, "missing_record")

    record_kmers = {record_id: kmers(records[record_id], args.k) for record_id in record_ids}
    if any(not record_kmers[record_id] for record_id in record_ids):
        return empty_row(output_gene, transcript, record_ids, "missing_kmers")

    anchor_reads = defaultdict(int)
    pair_support = defaultdict(int)
    for left, right in reads:
        left_hits = anchored_records(left, record_kmers, args.k, args.min_anchor_kmers)
        right_hits = anchored_records(right, record_kmers, args.k, args.min_anchor_kmers)
        for record_id in left_hits | right_hits:
            anchor_reads[record_id] += 1
        seen_pairs = set()
        for left_record in left_hits:
            for right_record in right_hits:
                if left_record == right_record:
                    continue
                pair = tuple(sorted((left_record, right_record)))
                if pair in seen_pairs:
                    continue
                seen_pairs.add(pair)
                pair_support[pair] += 1

    all_record_pairs = list(itertools.combinations(sorted(record_ids), 2))
    linked_pairs = [pair for pair in all_record_pairs if pair_support.get(pair, 0) > 0]
    components = support_components(record_ids, linked_pairs)
    linked_counts = [pair_support[pair] for pair in linked_pairs]
    anchor_counts = [anchor_reads[record_id] for record_id in record_ids]
    return {
        "output_gene": output_gene,
        "transcript": transcript,
        "pack_record_count": str(len(record_ids)),
        "pack_records": ",".join(record_ids),
        "record_pairs": str(len(all_record_pairs)),
        "linked_record_pairs": str(len(linked_pairs)),
        "linked_record_pair_fraction": fmt(len(linked_pairs) / len(all_record_pairs) if all_record_pairs else 1.0),
        "total_pair_link_reads": str(sum(linked_counts)),
        "max_pair_link_reads": str(max(linked_counts, default=0)),
        "min_linked_pair_reads": str(min(linked_counts, default=0)),
        "support_graph_connected": bool_text(len(components) == 1),
        "support_components": str(len(components)),
        "mean_record_anchor_reads": fmt(mean(anchor_counts)),
        "min_record_anchor_reads": str(min(anchor_counts, default=0)),
        "status": "ok",
    }


def anchored_records(
    read: str,
    record_kmers: dict[str, set[str]],
    k: int,
    min_anchor_kmers: int,
) -> set[str]:
    read_kmers = kmers(read, k)
    return {
        record_id
        for record_id, target_kmers in record_kmers.items()
        if len(read_kmers & target_kmers) >= min_anchor_kmers
    }


def support_components(record_ids: list[str], linked_pairs: list[tuple[str, str]]) -> list[set[str]]:
    parent = {record_id: record_id for record_id in record_ids}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra = find(a)
        rb = find(b)
        if ra != rb:
            parent[rb] = ra

    for left, right in linked_pairs:
        union(left, right)
    groups: dict[str, set[str]] = defaultdict(set)
    for record_id in record_ids:
        groups[find(record_id)].add(record_id)
    return list(groups.values())


def parse_transcript_records(value: str) -> list[tuple[str, list[str]]]:
    rows = []
    for part in value.split(";"):
        if not part or ":" not in part:
            continue
        transcript, records_text = part.split(":", 1)
        records = [record for record in records_text.split(",") if record]
        rows.append((transcript, records))
    return rows


def output_gene_from_record(record_id: str) -> str:
    if "_i" in record_id:
        return record_id.rsplit("_i", 1)[0]
    return record_id


def empty_row(output_gene: str, transcript: str, record_ids: list[str], status: str) -> dict[str, str]:
    out = {field: "" for field in DETAIL_FIELDS}
    out.update(
        {
            "output_gene": output_gene,
            "transcript": transcript,
            "pack_record_count": str(len(record_ids)),
            "pack_records": ",".join(record_ids),
            "status": status,
        }
    )
    return out


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    ok_rows = [row for row in rows if row["status"] == "ok"]
    multi = [row for row in ok_rows if as_int(row["pack_record_count"]) > 1]
    supported = [row for row in multi if as_int(row["linked_record_pairs"]) > 0]
    connected = [row for row in multi if row["support_graph_connected"] == "1"]
    return [
        {
            "group": "all",
            "pack_rows": str(len(ok_rows)),
            "multi_record_pack_rows": str(len(multi)),
            "supported_pack_rows": str(len(supported)),
            "connected_pack_rows": str(len(connected)),
            "mean_linked_record_pair_fraction": fmt(mean(as_float(row["linked_record_pair_fraction"]) for row in multi)),
            "mean_total_pair_link_reads": fmt(mean(as_int(row["total_pair_link_reads"]) for row in multi)),
            "mean_max_pair_link_reads": fmt(mean(as_int(row["max_pair_link_reads"]) for row in multi)),
            "mean_min_linked_pair_reads": fmt(mean(as_int(row["min_linked_pair_reads"]) for row in supported)),
            "mean_record_anchor_reads": fmt(mean(as_float(row["mean_record_anchor_reads"]) for row in multi)),
            "min_record_anchor_reads": str(min((as_int(row["min_record_anchor_reads"]) for row in multi), default=0)),
        }
    ]


def read_pairs(left: Path, right: Path | None, scan_revcomp: bool) -> list[tuple[str, str]]:
    if right:
        pairs = [
            (left_read.upper(), right_read.upper())
            for left_read, right_read in zip(read_fastx(left), read_fastx(right), strict=False)
        ]
    else:
        pairs = [(read.upper(), "") for read in read_fastx(left)]
    if scan_revcomp:
        pairs = pairs + [(revcomp(left_read), revcomp(right_read)) for left_read, right_read in pairs]
    return pairs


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
