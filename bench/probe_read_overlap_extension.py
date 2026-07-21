#!/usr/bin/env python3
"""Probe OLC-style terminal extension with merged paired-end reads.

This screening utility uses no reference information.  It treats confidently
merged read pairs as short long-reads and dovetail-extends assembly terminals
only through an exact overlap.  At every step a single next-base branch must
win the requested read-support/ratio gate.  Both terminal orientations are
extended and the number of added bases is bounded.
"""

from __future__ import annotations

import argparse
import collections
import gzip
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, TextIO


DNA_COMPLEMENT = str.maketrans("ACGTUN", "TGCAAN")


@dataclass(frozen=True)
class Record:
    name: str
    description: str
    sequence: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--reads", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--min-overlap", type=int, default=31)
    parser.add_argument("--min-support", type=int, default=1)
    parser.add_argument("--winner-ratio", type=float, default=2.0)
    parser.add_argument("--max-add-per-side", type=int, default=360)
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


def read_fasta(path: Path) -> list[Record]:
    records: list[Record] = []
    description: str | None = None
    parts: list[str] = []
    with open_text(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if description is not None:
                    records.append(
                        Record(description.split()[0], description, "".join(parts).upper())
                    )
                description = line[1:]
                parts = []
            else:
                parts.append(line)
    if description is not None:
        records.append(Record(description.split()[0], description, "".join(parts).upper()))
    return records


def build_prefix_index(
    reads: Iterator[str], seed_k: int, max_fanout: int
) -> dict[str, list[str]]:
    postings: dict[str, list[str]] = collections.defaultdict(list)
    seen_reads: set[str] = set()
    for sequence in reads:
        for oriented in (sequence, reverse_complement(sequence)):
            if len(oriented) <= seed_k or "N" in oriented:
                continue
            if oriented in seen_reads:
                continue
            seen_reads.add(oriented)
            postings[oriented[:seed_k]].append(oriented)
    return {
        seed: values
        for seed, values in postings.items()
        if len(values) <= max_fanout
    }


def extension_tails(
    sequence: str, reads: list[str], min_overlap: int
) -> list[str]:
    tails: list[str] = []
    for read in reads:
        limit = min(len(sequence), len(read) - 1)
        for overlap in range(limit, min_overlap - 1, -1):
            if sequence.endswith(read[:overlap]):
                tails.append(read[overlap:])
                break
    return tails


def longest_common_prefix(sequences: list[str]) -> str:
    if not sequences:
        return ""
    limit = min(map(len, sequences))
    index = 0
    while index < limit and len({sequence[index] for sequence in sequences}) == 1:
        index += 1
    return sequences[0][:index]


def extend_right(
    sequence: str,
    postings: dict[str, list[str]],
    *,
    min_overlap: int,
    min_support: int,
    winner_ratio: float,
    max_add: int,
) -> tuple[str, int]:
    added = 0
    while added < max_add and len(sequence) >= min_overlap:
        candidates = postings.get(sequence[-min_overlap:], ())
        tails = extension_tails(sequence, list(candidates), min_overlap)
        by_base: dict[str, list[str]] = collections.defaultdict(list)
        for tail in tails:
            if tail:
                by_base[tail[0]].append(tail)
        if not by_base:
            break
        ranked = sorted(by_base.values(), key=lambda rows: (-len(rows), rows[0]))
        winner = ranked[0]
        runner_up = len(ranked[1]) if len(ranked) > 1 else 0
        if len(winner) < min_support:
            break
        if runner_up and len(winner) < winner_ratio * runner_up:
            break
        extension = longest_common_prefix(winner)
        if not extension:
            break
        extension = extension[: max_add - added]
        sequence += extension
        added += len(extension)
    return sequence, added


def extend_both(
    sequence: str,
    postings: dict[str, list[str]],
    args: argparse.Namespace,
) -> tuple[str, int, int]:
    sequence, right_added = extend_right(
        sequence,
        postings,
        min_overlap=args.min_overlap,
        min_support=args.min_support,
        winner_ratio=args.winner_ratio,
        max_add=args.max_add_per_side,
    )
    reverse, left_added = extend_right(
        reverse_complement(sequence),
        postings,
        min_overlap=args.min_overlap,
        min_support=args.min_support,
        winner_ratio=args.winner_ratio,
        max_add=args.max_add_per_side,
    )
    return reverse_complement(reverse), left_added, right_added


def write_fasta(path: Path, rows: list[tuple[Record, str, int, int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record, sequence, left_added, right_added in rows:
            handle.write(
                f">{record.description} olc_left_added={left_added} "
                f"olc_right_added={right_added}\n"
            )
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")


def main() -> int:
    args = parse_args()
    if args.min_overlap < 3:
        raise SystemExit("--min-overlap must be at least 3")
    if args.min_support < 1:
        raise SystemExit("--min-support must be positive")
    if args.winner_ratio < 1:
        raise SystemExit("--winner-ratio must be at least 1")
    records = read_fasta(args.input)
    postings = build_prefix_index(
        read_sequences(args.reads), args.min_overlap, args.max_prefix_fanout
    )
    rows: list[tuple[Record, str, int, int]] = []
    extended = 0
    bases = 0
    for record in records:
        sequence, left_added, right_added = extend_both(record.sequence, postings, args)
        added = left_added + right_added
        extended += int(added > 0)
        bases += added
        rows.append((record, sequence, left_added, right_added))
    write_fasta(args.output, rows)
    print(
        f"records={len(rows)} extended={extended} added_bases={bases} "
        f"indexed_prefixes={len(postings)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
