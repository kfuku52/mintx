#!/usr/bin/env python3
"""Probe conservative reciprocal suffix/prefix stitching of assembly records."""

from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--min-overlap", type=int, default=100)
    parser.add_argument("--max-overlap", type=int, default=1000)
    parser.add_argument("--min-novel", type=int, default=100)
    parser.add_argument(
        "--variable-overlap-index",
        action="store_true",
        help="scan prefix positions so overlaps longer than min-overlap are discoverable",
    )
    args = parser.parse_args()
    records = read_fasta(args.assembly)
    oriented: list[tuple[int, bytes]] = []
    for index, (_, sequence) in enumerate(records):
        oriented.append((index, sequence))
        oriented.append((index, reverse_complement(sequence)))

    if args.variable_overlap_index:
        outgoing, incoming = variable_overlap_edges(
            oriented,
            args.min_overlap,
            args.max_overlap,
            args.min_novel,
        )
    else:
        outgoing, incoming = fixed_anchor_edges(
            oriented,
            args.min_overlap,
            args.max_overlap,
            args.min_novel,
        )

    joins: dict[bytes, tuple[int, int, int]] = {}
    for left_orientation, edges in outgoing.items():
        if len(edges) != 1:
            continue
        right_orientation, overlap = edges[0]
        if len(incoming[right_orientation]) != 1:
            continue
        left_record, left = oriented[left_orientation]
        right_record, right = oriented[right_orientation]
        joined = left + right[overlap:]
        canonical = min(joined, reverse_complement(joined))
        if canonical in joins:
            continue
        joins[canonical] = (left_record, right_record, overlap)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w") as handle:
        seen: set[bytes] = set()
        for name, sequence in records:
            canonical = min(sequence, reverse_complement(sequence))
            if canonical in seen:
                continue
            seen.add(canonical)
            write_record(handle, name, canonical)
        for number, (sequence, (left, right, overlap)) in enumerate(
            sorted(joins.items()), start=1
        ):
            if sequence in seen:
                continue
            seen.add(sequence)
            write_record(
                handle,
                f"overlap_stitch_{number} left={left + 1} right={right + 1} overlap={overlap}",
                sequence,
            )
    print(f"records={len(records)} reciprocal_stitches={len(joins)}")
    return 0


def fixed_anchor_edges(
    oriented: list[tuple[int, bytes]],
    min_overlap: int,
    max_overlap: int,
    min_novel: int,
) -> tuple[dict[int, list[tuple[int, int]]], dict[int, list[tuple[int, int]]]]:
    prefix_index: dict[bytes, list[int]] = defaultdict(list)
    for orientation, (_, sequence) in enumerate(oriented):
        if len(sequence) >= min_overlap:
            prefix_index[sequence[:min_overlap]].append(orientation)
    outgoing: dict[int, list[tuple[int, int]]] = defaultdict(list)
    incoming: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for left_orientation, (left_record, left) in enumerate(oriented):
        if len(left) < min_overlap + min_novel:
            continue
        candidates = prefix_index.get(left[-min_overlap:], [])
        if len(candidates) > 32:
            continue
        for right_orientation in candidates:
            right_record, right = oriented[right_orientation]
            if left_record == right_record:
                continue
            overlap = maximum_overlap(left, right, min_overlap, max_overlap)
            if overlap == 0 or len(right) - overlap < min_novel:
                continue
            outgoing[left_orientation].append((right_orientation, overlap))
            incoming[right_orientation].append((left_orientation, overlap))
    return outgoing, incoming


def variable_overlap_edges(
    oriented: list[tuple[int, bytes]],
    min_overlap: int,
    max_overlap: int,
    min_novel: int,
) -> tuple[dict[int, list[tuple[int, int]]], dict[int, list[tuple[int, int]]]]:
    anchor_length = min(31, min_overlap)
    suffix_index: dict[bytes, list[int]] = defaultdict(list)
    for orientation, (_, sequence) in enumerate(oriented):
        if len(sequence) >= min_overlap + min_novel:
            suffix_index[sequence[-anchor_length:]].append(orientation)
    pair_overlaps: dict[tuple[int, int], int] = {}
    first_end = min_overlap
    for right_orientation, (right_record, right) in enumerate(oriented):
        limit = min(len(right) - min_novel, max_overlap)
        for overlap in range(first_end, limit + 1):
            anchor = right[overlap - anchor_length : overlap]
            candidates = suffix_index.get(anchor, [])
            if len(candidates) > 32:
                continue
            for left_orientation in candidates:
                left_record, left = oriented[left_orientation]
                if left_record == right_record or overlap > len(left) - min_novel:
                    continue
                if left[-overlap:] != right[:overlap]:
                    continue
                key = (left_orientation, right_orientation)
                pair_overlaps[key] = max(pair_overlaps.get(key, 0), overlap)
    outgoing: dict[int, list[tuple[int, int]]] = defaultdict(list)
    incoming: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for (left_orientation, right_orientation), overlap in pair_overlaps.items():
        outgoing[left_orientation].append((right_orientation, overlap))
        incoming[right_orientation].append((left_orientation, overlap))
    return outgoing, incoming


def maximum_overlap(left: bytes, right: bytes, minimum: int, maximum: int) -> int:
    limit = min(len(left), len(right), maximum)
    for length in range(limit, minimum - 1, -1):
        if left[-length:] == right[:length]:
            return length
    return 0


def reverse_complement(sequence: bytes) -> bytes:
    return sequence.translate(bytes.maketrans(b"ACGTacgt", b"TGCAtgca"))[::-1]


def read_fasta(path: Path) -> list[tuple[str, bytes]]:
    records: list[tuple[str, bytes]] = []
    name = ""
    chunks: list[bytes] = []
    with path.open("rb") as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith(b">"):
                if name:
                    records.append((name, b"".join(chunks).upper()))
                name = line[1:].decode()
                chunks = []
            elif line:
                chunks.append(line)
    if name:
        records.append((name, b"".join(chunks).upper()))
    return records


def write_record(handle, name: str, sequence: bytes) -> None:
    handle.write(f">{name}\n")
    text = sequence.decode()
    for offset in range(0, len(text), 80):
        handle.write(text[offset : offset + 80] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
