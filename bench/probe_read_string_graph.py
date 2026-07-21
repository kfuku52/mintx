#!/usr/bin/env python3
"""Screen a conservative read-overlap string graph on real RNA-seq reads.

Reads are oriented to transcript direction, deduplicated, and connected only
when a suffix-prefix overlap is the unique longest choice at both endpoints.
The probe is reference-free and intentionally conservative: it tests whether
count-one reads can restore low-abundance transcript paths that a min-count=2
de Bruijn graph cannot represent.
"""

from __future__ import annotations

import argparse
import collections
import gzip
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, TextIO


DNA_COMPLEMENT = str.maketrans("ACGTUN", "TGCAAN")


@dataclass(frozen=True)
class Edge:
    target: int
    overlap: int


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", type=Path)
    parser.add_argument("--revcomp-left", action="store_true")
    parser.add_argument("--revcomp-right", action="store_true")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--report", type=Path)
    parser.add_argument("--min-overlap", type=int, default=41)
    parser.add_argument("--min-len", type=int, default=200)
    parser.add_argument("--max-prefix-fanout", type=int, default=64)
    return parser.parse_args()


def reverse_complement(sequence: str) -> str:
    return sequence.translate(DNA_COMPLEMENT)[::-1]


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def read_sequences(path: Path) -> Iterator[str]:
    with open_text(path) as handle:
        first = handle.readline()
        if not first:
            return
        if first.startswith(">"):
            parts: list[str] = []
            for raw in handle:
                line = raw.strip()
                if line.startswith(">"):
                    if parts:
                        yield "".join(parts).upper()
                    parts = []
                elif line:
                    parts.append(line)
            if parts:
                yield "".join(parts).upper()
            return
        if not first.startswith("@"):
            raise ValueError(f"unrecognized sequence format: {path}")
        while True:
            sequence = handle.readline().strip().upper()
            plus = handle.readline()
            quality = handle.readline()
            if not sequence or not plus or not quality:
                raise ValueError(f"truncated FASTQ: {path}")
            yield sequence
            header = handle.readline()
            if not header:
                break
            if not header.startswith("@"):
                raise ValueError(f"invalid FASTQ header: {path}")


def load_oriented_reads(args: argparse.Namespace) -> tuple[list[str], int]:
    counts: collections.Counter[str] = collections.Counter()
    total = 0
    for path, revcomp in (
        (args.left, args.revcomp_left),
        (args.right, args.revcomp_right),
    ):
        if path is None:
            continue
        for sequence in read_sequences(path):
            total += 1
            if "N" in sequence or len(sequence) < args.min_overlap:
                continue
            counts[reverse_complement(sequence) if revcomp else sequence] += 1
    return sorted(counts), total


def build_prefix_index(
    reads: list[str], seed_len: int, max_fanout: int
) -> dict[str, list[int]]:
    postings: dict[str, list[int]] = collections.defaultdict(list)
    for index, sequence in enumerate(reads):
        postings[sequence[:seed_len]].append(index)
    return {
        seed: indexes
        for seed, indexes in postings.items()
        if len(indexes) <= max_fanout
    }


def best_outgoing_edges(
    reads: list[str],
    prefix_index: dict[str, list[int]],
    min_overlap: int,
) -> dict[int, list[Edge]]:
    edges: dict[int, list[Edge]] = {}
    seed_len = min_overlap
    for source, sequence in enumerate(reads):
        maximum = len(sequence) - 1
        for overlap in range(maximum, min_overlap - 1, -1):
            seed = sequence[len(sequence) - overlap : len(sequence) - overlap + seed_len]
            matches = []
            for target in prefix_index.get(seed, ()):
                if target == source:
                    continue
                candidate = reads[target]
                if overlap >= len(candidate):
                    continue
                if sequence[-overlap:] == candidate[:overlap]:
                    matches.append(Edge(target, overlap))
            if matches:
                edges[source] = matches
                break
    return edges


def reciprocal_unique_edges(
    outgoing: dict[int, list[Edge]],
) -> dict[int, Edge]:
    unique_out = {
        source: edges[0]
        for source, edges in outgoing.items()
        if len({edge.target for edge in edges}) == 1
    }
    incoming: dict[int, list[tuple[int, int]]] = collections.defaultdict(list)
    for source, edges in outgoing.items():
        for edge in edges:
            incoming[edge.target].append((source, edge.overlap))

    unique_in: dict[int, tuple[int, int]] = {}
    for target, candidates in incoming.items():
        best_overlap = max(overlap for _, overlap in candidates)
        best = [(source, overlap) for source, overlap in candidates if overlap == best_overlap]
        if len({source for source, _ in best}) == 1:
            unique_in[target] = best[0]

    return {
        source: edge
        for source, edge in unique_out.items()
        if unique_in.get(edge.target) == (source, edge.overlap)
    }


def materialize_chains(reads: list[str], edges: dict[int, Edge]) -> list[str]:
    incoming = {edge.target: source for source, edge in edges.items()}
    starts = sorted(source for source in edges if source not in incoming)
    visited: set[int] = set()
    contigs: list[str] = []

    def walk(start: int) -> str:
        sequence = reads[start]
        node = start
        local: set[int] = set()
        while node in edges and node not in local:
            local.add(node)
            visited.add(node)
            edge = edges[node]
            sequence += reads[edge.target][edge.overlap :]
            node = edge.target
        visited.add(node)
        return sequence

    for start in starts:
        contigs.append(walk(start))
    for start in sorted(edges):
        if start not in visited:
            contigs.append(walk(start))
    return contigs


def exact_maximal(sequences: list[str]) -> list[str]:
    ordered = sorted(set(sequences), key=lambda sequence: (-len(sequence), sequence))
    if not ordered:
        return []
    marker_len = min(24, min(map(len, ordered)))
    retained: list[str] = []
    postings: dict[str, list[int]] = collections.defaultdict(list)
    for sequence in ordered:
        candidates = postings.get(sequence[:marker_len], ())
        if any(sequence in retained[index] for index in candidates):
            continue
        retained_index = len(retained)
        retained.append(sequence)
        for offset in range(len(sequence) - marker_len + 1):
            postings[sequence[offset : offset + marker_len]].append(retained_index)
    return retained


def write_fasta(path: Path, sequences: list[str], min_overlap: int) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for index, sequence in enumerate(sequences, 1):
            handle.write(
                f">mintx_read_string_{index} len={len(sequence)} "
                f"min_overlap={min_overlap}\n"
            )
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")


def main() -> int:
    args = parse_args()
    if args.min_overlap < 16:
        raise SystemExit("--min-overlap must be at least 16")
    if args.min_len < args.min_overlap:
        raise SystemExit("--min-len must be at least --min-overlap")
    if args.max_prefix_fanout < 1:
        raise SystemExit("--max-prefix-fanout must be positive")

    started = time.monotonic()
    reads, total_reads = load_oriented_reads(args)
    loaded_seconds = time.monotonic() - started
    index = build_prefix_index(reads, args.min_overlap, args.max_prefix_fanout)
    outgoing = best_outgoing_edges(reads, index, args.min_overlap)
    reciprocal = reciprocal_unique_edges(outgoing)
    contigs = materialize_chains(reads, reciprocal)
    selected = exact_maximal(
        [sequence for sequence in contigs if len(sequence) >= args.min_len]
    )
    write_fasta(args.output, selected, args.min_overlap)
    total_seconds = time.monotonic() - started

    metrics = {
        "total_reads": total_reads,
        "distinct_oriented_reads": len(reads),
        "indexed_prefixes": len(index),
        "outgoing_candidates": len(outgoing),
        "reciprocal_unique_edges": len(reciprocal),
        "raw_contigs": len(contigs),
        "output_contigs": len(selected),
        "output_bases": sum(map(len, selected)),
        "loaded_seconds": f"{loaded_seconds:.6f}",
        "total_seconds": f"{total_seconds:.6f}",
    }
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        with args.report.open("w") as handle:
            handle.write("metric\tvalue\n")
            for key, value in metrics.items():
                handle.write(f"{key}\t{value}\n")
    print(" ".join(f"{key}={value}" for key, value in metrics.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
