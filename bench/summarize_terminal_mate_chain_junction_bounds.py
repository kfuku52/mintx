#!/usr/bin/env python3
"""Measure read-pair junction bounds for terminal mate-chain candidates."""

from __future__ import annotations

import argparse
import csv
import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.probe_partial_terminal_extensions import (  # noqa: E402
    best_read_extension,
    compatible_extension,
    oriented_reads,
    read_fastx,
)


DETAIL_FIELDS = [
    "candidate_id",
    "dataset",
    "case",
    "output_gene",
    "transcript",
    "side",
    "source_record",
    "mate_record",
    "gap_kmers",
    "source_path_relation",
    "extension_bases",
    "supporting_reads",
    "mate_anchor_reads",
    "edge_ready_reads",
    "edge_ready_fraction",
    "best_edge_distance",
    "best_anchor_bases",
    "best_anchor_kmers",
    "best_mate_anchor_start",
    "best_mate_anchor_end",
    "best_read_anchor_start",
    "best_read_anchor_end",
    "best_oriented_mate",
    "junction_span_bases",
    "edge_ready",
    "status",
]

SUMMARY_FIELDS = [
    "group",
    "candidate_rows",
    "target_sides",
    "target_genes",
    "mate_anchor_rows",
    "edge_ready_rows",
    "edge_ready_target_sides",
    "edge_ready_genes",
    "mean_supporting_reads",
    "mean_mate_anchor_reads",
    "mean_edge_ready_reads",
    "mean_edge_ready_fraction",
    "median_best_edge_distance",
    "median_junction_span_bases",
    "min_junction_span_bases",
    "max_junction_span_bases",
]


@dataclass(frozen=True)
class Anchor:
    mate_start: int
    mate_end: int
    read_start: int
    read_end: int
    anchor_bases: int
    anchor_kmers: int
    edge_distance: int
    oriented_mate: str


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-summary", required=True, type=Path)
    parser.add_argument("--worklist", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-anchor", type=int, default=35)
    parser.add_argument("--max-overlap", type=int, default=140)
    parser.add_argument("--max-extension-bases", type=int, default=160)
    parser.add_argument("--min-mate-anchor-kmers", type=int, default=3)
    parser.add_argument("--edge-ready-bases", type=int, default=50)
    parser.add_argument(
        "--scan-revcomp-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    if args.min_anchor <= 0:
        parser.error("--min-anchor must be positive")
    if args.max_overlap < args.min_anchor:
        parser.error("--max-overlap must be at least --min-anchor")
    if args.max_extension_bases <= 0:
        parser.error("--max-extension-bases must be positive")
    if args.min_mate_anchor_kmers <= 0:
        parser.error("--min-mate-anchor-kmers must be positive")
    if args.edge_ready_bases < 0:
        parser.error("--edge-ready-bases must be non-negative")

    cases = {row["case"]: row for row in read_tsv(args.case_summary)}
    fasta_cache: dict[str, dict[str, str]] = {}
    read_cache: dict[tuple[str, str], list[tuple[str, str]]] = {}
    rows = [
        scan_row(row, cases[row["case"]], fasta_cache, read_cache, args)
        for row in read_tsv(args.worklist)
    ]
    write_tsv(args.out, rows, DETAIL_FIELDS)
    write_tsv(args.summary_out, summarize(rows), SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def scan_row(
    row: dict[str, str],
    case: dict[str, str],
    fasta_cache: dict[str, dict[str, str]],
    read_cache: dict[tuple[str, str], list[tuple[str, str]]],
    args: argparse.Namespace,
) -> dict[str, str]:
    assembly = cached_fasta(fasta_cache, case["assembly"])
    source_seq = assembly.get(row["source_record"], "")
    mate_seq = assembly.get(row["mate_record"], "")
    extension = row.get("extension_sequence", "").upper()
    if not source_seq or not mate_seq or not extension:
        return output_row(row, extension, 0, 0, 0, None, args, "missing_sequence")

    supporting = 0
    mate_anchor_reads = 0
    edge_ready_reads = 0
    best: Anchor | None = None
    for read, mate in cached_read_pairs(read_cache, case):
        match = best_read_extension(
            source_seq,
            row["side"],
            read,
            args.min_anchor,
            args.max_overlap,
            args.max_extension_bases,
            args.scan_revcomp_reads,
        )
        if match is None or not compatible_extension(extension, match[0], side=row["side"]):
            continue
        supporting += 1
        anchor = best_mate_anchor(
            mate,
            mate_seq,
            row["side"],
            args.k,
            args.min_mate_anchor_kmers,
            args.scan_revcomp_reads,
        )
        if anchor is None:
            continue
        mate_anchor_reads += 1
        if anchor.edge_distance <= args.edge_ready_bases:
            edge_ready_reads += 1
        if best is None or anchor_rank(anchor) > anchor_rank(best):
            best = anchor

    status = "ok" if supporting else "no_supporting_reads"
    return output_row(row, extension, supporting, mate_anchor_reads, edge_ready_reads, best, args, status)


def best_mate_anchor(
    mate: str,
    mate_record: str,
    side: str,
    k: int,
    min_anchor_kmers: int,
    scan_revcomp: bool,
) -> Anchor | None:
    best: Anchor | None = None
    for oriented in oriented_reads(mate, scan_revcomp):
        for read_pos, kmer in read_kmers(oriented, k):
            search_from = 0
            while True:
                mate_pos = mate_record.find(kmer, search_from)
                if mate_pos < 0:
                    break
                anchor = extend_anchor(oriented, mate_record, read_pos, mate_pos, side, k)
                if anchor.anchor_kmers >= min_anchor_kmers:
                    candidate = Anchor(
                        mate_start=anchor.mate_start,
                        mate_end=anchor.mate_end,
                        read_start=anchor.read_start,
                        read_end=anchor.read_end,
                        anchor_bases=anchor.anchor_bases,
                        anchor_kmers=anchor.anchor_kmers,
                        edge_distance=anchor.edge_distance,
                        oriented_mate=oriented,
                    )
                    if best is None or anchor_rank(candidate) > anchor_rank(best):
                        best = candidate
                search_from = mate_pos + 1
    return best


def anchor_rank(anchor: Anchor) -> tuple[int, int, int]:
    return (-anchor.edge_distance, anchor.anchor_bases, anchor.anchor_kmers)


def extend_anchor(read: str, mate_record: str, read_pos: int, mate_pos: int, side: str, k: int) -> Anchor:
    read_start = read_pos
    mate_start = mate_pos
    while read_start > 0 and mate_start > 0 and read[read_start - 1] == mate_record[mate_start - 1]:
        read_start -= 1
        mate_start -= 1
    read_end = read_pos + k
    mate_end = mate_pos + k
    while read_end < len(read) and mate_end < len(mate_record) and read[read_end] == mate_record[mate_end]:
        read_end += 1
        mate_end += 1
    edge_distance = mate_start if side == "right" else len(mate_record) - mate_end
    return Anchor(
        mate_start=mate_start,
        mate_end=mate_end,
        read_start=read_start,
        read_end=read_end,
        anchor_bases=mate_end - mate_start,
        anchor_kmers=max(0, mate_end - mate_start - k + 1),
        edge_distance=max(0, edge_distance),
        oriented_mate=read,
    )


def read_kmers(seq: str, k: int):
    seq = seq.upper()
    if len(seq) < k:
        return
    for idx in range(0, len(seq) - k + 1):
        yield idx, seq[idx : idx + k]


def output_row(
    row: dict[str, str],
    extension: str,
    supporting: int,
    mate_anchor_reads: int,
    edge_ready_reads: int,
    best: Anchor | None,
    args: argparse.Namespace,
    status: str,
) -> dict[str, str]:
    edge_ready_fraction = edge_ready_reads / mate_anchor_reads if mate_anchor_reads else 0.0
    junction_span = len(extension) + best.edge_distance if best else 0
    return {
        "candidate_id": row.get("candidate_id", ""),
        "dataset": row.get("dataset", ""),
        "case": row.get("case", ""),
        "output_gene": row.get("output_gene", ""),
        "transcript": row.get("transcript", ""),
        "side": row.get("side", ""),
        "source_record": row.get("source_record", ""),
        "mate_record": row.get("mate_record", ""),
        "gap_kmers": row.get("gap_kmers", ""),
        "source_path_relation": row.get("source_path_relation", ""),
        "extension_bases": str(len(extension)),
        "supporting_reads": str(supporting),
        "mate_anchor_reads": str(mate_anchor_reads),
        "edge_ready_reads": str(edge_ready_reads),
        "edge_ready_fraction": fmt(edge_ready_fraction),
        "best_edge_distance": str(best.edge_distance if best else 0),
        "best_anchor_bases": str(best.anchor_bases if best else 0),
        "best_anchor_kmers": str(best.anchor_kmers if best else 0),
        "best_mate_anchor_start": str(best.mate_start if best else 0),
        "best_mate_anchor_end": str(best.mate_end if best else 0),
        "best_read_anchor_start": str(best.read_start if best else 0),
        "best_read_anchor_end": str(best.read_end if best else 0),
        "best_oriented_mate": best.oriented_mate if best else "",
        "junction_span_bases": str(junction_span),
        "edge_ready": bool_text(best is not None and best.edge_distance <= args.edge_ready_bases),
        "status": status,
    }


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    ok_rows = [row for row in rows if row.get("status") == "ok"]
    groups = [("all", ok_rows)]
    for side in ["left", "right"]:
        groups.append((f"side={side}", [row for row in ok_rows if row["side"] == side]))
    for relation in ["disjoint", "shared_suffix", "internal_variant_same_ends"]:
        groups.append((f"relation={relation}", [row for row in ok_rows if row["source_path_relation"] == relation]))
    return [summarize_group(name, group) for name, group in groups]


def summarize_group(name: str, rows: list[dict[str, str]]) -> dict[str, str]:
    anchored = [row for row in rows if as_int(row["mate_anchor_reads"]) > 0]
    edge_ready = [row for row in rows if row["edge_ready"] == "1"]
    spans = [as_int(row["junction_span_bases"]) for row in anchored]
    return {
        "group": name,
        "candidate_rows": str(len(rows)),
        "target_sides": str(len({target_side_key(row) for row in rows})),
        "target_genes": str(len({gene_key(row) for row in rows})),
        "mate_anchor_rows": str(len(anchored)),
        "edge_ready_rows": str(len(edge_ready)),
        "edge_ready_target_sides": str(len({target_side_key(row) for row in edge_ready})),
        "edge_ready_genes": str(len({gene_key(row) for row in edge_ready})),
        "mean_supporting_reads": fmt(mean(as_int(row["supporting_reads"]) for row in rows)),
        "mean_mate_anchor_reads": fmt(mean(as_int(row["mate_anchor_reads"]) for row in rows)),
        "mean_edge_ready_reads": fmt(mean(as_int(row["edge_ready_reads"]) for row in rows)),
        "mean_edge_ready_fraction": fmt(mean(as_float(row["edge_ready_fraction"]) for row in rows)),
        "median_best_edge_distance": fmt(median(as_int(row["best_edge_distance"]) for row in anchored)),
        "median_junction_span_bases": fmt(median(spans)),
        "min_junction_span_bases": str(min(spans) if spans else 0),
        "max_junction_span_bases": str(max(spans) if spans else 0),
    }


def gene_key(row: dict[str, str]) -> str:
    return f"{row['dataset']}:{row['output_gene']}"


def target_side_key(row: dict[str, str]) -> str:
    return f"{gene_key(row)}:{row['transcript']}:{row['side']}"


def cached_fasta(cache: dict[str, dict[str, str]], path: str) -> dict[str, str]:
    if path not in cache:
        cache[path] = read_fasta(Path(path))
    return cache[path]


def cached_read_pairs(
    cache: dict[tuple[str, str], list[tuple[str, str]]],
    case: dict[str, str],
) -> list[tuple[str, str]]:
    key = (case["left"], case.get("right", ""))
    if key not in cache:
        cache[key] = paired_reads(Path(case["left"]), Path(case["right"]) if case.get("right") else None)
    return cache[key]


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


def mean(values) -> float:
    vals = list(values)
    return sum(vals) / len(vals) if vals else 0.0


def median(values) -> float:
    vals = sorted(values)
    if not vals:
        return 0.0
    mid = len(vals) // 2
    if len(vals) % 2:
        return float(vals[mid])
    return (vals[mid - 1] + vals[mid]) / 2.0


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
