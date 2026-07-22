#!/usr/bin/env python3
"""Select low-k transcript extensions whose novel boundaries are pair-phased.

The high-k assembly is the safe baseline. A lower-k candidate is considered
only when it exactly contains one or more high-k anchors. Paired reads must
span every boundary between high-k-covered and low-k-only sequence. No
reference, annotation, or truth sequence is consulted.
"""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterator


COMPLEMENT = str.maketrans("ACGTUN", "TGCAAN")


@dataclass
class Candidate:
    name: str
    header: str
    sequence: str
    boundaries: list[int] = field(default_factory=list)
    support: list[int] = field(default_factory=list)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--high-k-fasta", required=True, type=Path)
    parser.add_argument("--multik-fasta", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--high-k", type=int, default=31)
    parser.add_argument("--marker-k", type=int, default=19)
    parser.add_argument("--marker-step", type=int, default=8)
    parser.add_argument("--min-span", type=int, default=80)
    parser.add_argument("--max-span", type=int, default=700)
    parser.add_argument("--max-marker-fanout", type=int, default=128)
    parser.add_argument("--min-boundary-pairs", type=int, default=2)
    args = parser.parse_args()
    if args.high_k < 3 or args.marker_k < 3:
        parser.error("k values must be at least 3")
    if args.marker_step < 1 or args.min_boundary_pairs < 1:
        parser.error("marker step and boundary support must be positive")
    if args.min_span < 0 or args.max_span < args.min_span:
        parser.error("invalid fragment span interval")

    high_records = list(read_fasta_records(args.high_k_fasta))
    high_sequences = {sequence for _, _, sequence in high_records}
    anchor_index = build_anchor_index(high_sequences, args.high_k)
    candidates: list[Candidate] = []
    rejected_without_anchor = 0
    direct_high = 0
    for name, header, sequence in read_fasta_records(args.multik_fasta):
        direct = parse_direct_k(header)
        if args.high_k in direct or sequence in high_sequences:
            direct_high += 1
            continue
        intervals = anchor_intervals(sequence, anchor_index, args.high_k)
        boundaries = novel_boundaries(len(sequence), intervals, args.high_k)
        if not intervals or not boundaries:
            rejected_without_anchor += 1
            continue
        candidates.append(
            Candidate(
                name=name,
                header=header,
                sequence=sequence,
                boundaries=boundaries,
                support=[0] * len(boundaries),
            )
        )

    phase_candidates(
        candidates,
        args.left,
        args.right,
        marker_k=args.marker_k,
        marker_step=args.marker_step,
        min_span=args.min_span,
        max_span=args.max_span,
        max_marker_fanout=args.max_marker_fanout,
    )
    selected_low = [
        candidate
        for candidate in candidates
        if candidate.support
        and min(candidate.support) >= args.min_boundary_pairs
    ]

    output: dict[str, tuple[str, str]] = {}
    for name, header, sequence in high_records:
        output.setdefault(sequence, (name, f"source=high-k {header}"))
    for candidate in selected_low:
        output.setdefault(
            candidate.sequence,
            (
                candidate.name,
                "source=pair-phased-low-k "
                f"novel_boundaries={len(candidate.boundaries)} "
                f"min_boundary_pairs={min(candidate.support)} {candidate.header}",
            ),
        )
    write_fasta(args.output, output)
    write_report(
        args.report,
        {
            "high_k_records": len(high_records),
            "multik_direct_high_records": direct_high,
            "low_k_phase_candidates": len(candidates),
            "low_k_without_usable_anchor": rejected_without_anchor,
            "selected_low_k_records": len(selected_low),
            "output_records": len(output),
            "min_boundary_pairs": args.min_boundary_pairs,
            "marker_k": args.marker_k,
            "min_span": args.min_span,
            "max_span": args.max_span,
        },
    )
    print(f"selected {len(selected_low)} low-k bridges; wrote {len(output)} records")
    return 0


def read_fasta_records(path: Path) -> Iterator[tuple[str, str, str]]:
    name = ""
    header = ""
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    yield name, header, "".join(parts).upper()
                header = line[1:]
                name = header.split()[0]
                parts = []
            else:
                parts.append(line)
    if name:
        yield name, header, "".join(parts).upper()


def parse_direct_k(header: str) -> set[int]:
    for field in header.split():
        if field.startswith("direct_k="):
            value = field.split("=", 1)[1]
            return {int(part) for part in value.split(",") if part}
    return set()


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def canonical(sequence: str) -> str:
    reverse = reverse_complement(sequence)
    return min(sequence, reverse)


def build_anchor_index(
    high_sequences: set[str], marker_k: int
) -> dict[str, list[str]]:
    index: dict[str, list[str]] = collections.defaultdict(list)
    for sequence in high_sequences:
        for oriented in {sequence, reverse_complement(sequence)}:
            if len(oriented) >= marker_k:
                index[oriented[:marker_k]].append(oriented)
    return index


def anchor_intervals(
    sequence: str, anchor_index: dict[str, list[str]], marker_k: int
) -> list[tuple[int, int]]:
    intervals: set[tuple[int, int]] = set()
    for position in range(max(0, len(sequence) - marker_k + 1)):
        marker = sequence[position : position + marker_k]
        for anchor in anchor_index.get(marker, ()):
            end = position + len(anchor)
            if end <= len(sequence) and sequence[position:end] == anchor:
                intervals.add((position, end))
    return sorted(intervals)


def novel_boundaries(
    length: int, intervals: list[tuple[int, int]], high_k: int
) -> list[int]:
    if not intervals:
        return []
    merged: list[list[int]] = []
    for start, end in intervals:
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    boundaries: set[int] = set()
    if merged[0][0] > 0:
        boundaries.add(merged[0][0])
    for left, right in zip(merged, merged[1:]):
        overlap = left[1] - right[0]
        if overlap < high_k:
            boundaries.add((left[1] + right[0]) // 2)
    if merged[-1][1] < length:
        boundaries.add(merged[-1][1])
    return sorted(position for position in boundaries if 0 < position < length)


def phase_candidates(
    candidates: list[Candidate],
    left: Path,
    right: Path,
    *,
    marker_k: int,
    marker_step: int,
    min_span: int,
    max_span: int,
    max_marker_fanout: int,
) -> None:
    postings: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
    for candidate_index, candidate in enumerate(candidates):
        seen: set[str] = set()
        for position in range(0, len(candidate.sequence) - marker_k + 1, marker_step):
            marker = canonical(candidate.sequence[position : position + marker_k])
            if "N" in marker or marker in seen:
                continue
            seen.add(marker)
            postings[marker].append((candidate_index, position))
    postings = {
        marker: hits
        for marker, hits in postings.items()
        if len(hits) <= max_marker_fanout
    }
    for left_sequence, right_sequence in zip(
        read_sequences(left), read_sequences(right), strict=True
    ):
        left_hits = candidate_positions(left_sequence, postings, marker_k, marker_step)
        right_hits = candidate_positions(right_sequence, postings, marker_k, marker_step)
        for candidate_index in left_hits.keys() & right_hits.keys():
            positions = left_hits[candidate_index] + right_hits[candidate_index]
            start = min(positions)
            end = max(positions) + marker_k
            if not min_span <= end - start <= max_span:
                continue
            candidate = candidates[candidate_index]
            for boundary_index, boundary in enumerate(candidate.boundaries):
                if start < boundary < end:
                    candidate.support[boundary_index] += 1


def candidate_positions(
    sequence: str,
    postings: dict[str, list[tuple[int, int]]],
    marker_k: int,
    marker_step: int,
) -> dict[int, list[int]]:
    hits: dict[int, list[int]] = collections.defaultdict(list)
    sequence = sequence.upper()
    for position in range(0, max(0, len(sequence) - marker_k + 1), marker_step):
        marker = canonical(sequence[position : position + marker_k])
        for candidate, candidate_position in postings.get(marker, ()):
            hits[candidate].append(candidate_position)
    return hits


def read_sequences(path: Path) -> Iterator[str]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        while True:
            name = handle.readline()
            if not name:
                break
            sequence = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            yield sequence


def write_fasta(path: Path, records: dict[str, tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for index, (sequence, (name, evidence)) in enumerate(records.items(), 1):
            handle.write(f">MinTx_v2_multik_{index} original={name} {evidence}\n")
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")


def write_report(path: Path, values: dict[str, int]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        for key, value in values.items():
            writer.writerow([key, value])


if __name__ == "__main__":
    raise SystemExit(main())
