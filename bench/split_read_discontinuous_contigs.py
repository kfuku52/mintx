#!/usr/bin/env python3
"""Split assembly records at long runs of read-unsupported k-mers.

This is a truth-free screening utility: ``--kmer-counts`` must contain the
output of ``jellyfish query -s ASSEMBLY READ_COUNTS`` in assembly order.
Long internal zero/low-count runs are evidence for a path join that is not
threaded by any individual read.  Splitting, instead of dropping the complete
record, preserves the read-supported sequence on both sides of the join.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, TextIO


@dataclass(frozen=True)
class FastaRecord:
    name: str
    header: str
    sequence: str


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--kmer-counts", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--report", type=Path)
    parser.add_argument("-k", type=int, default=51)
    parser.add_argument("--max-count", type=int, default=0)
    parser.add_argument("--min-run", type=int, default=22)
    parser.add_argument("--min-flank-kmers", type=int, default=1)
    parser.add_argument("--min-fragment-len", type=int, default=100)
    args = parser.parse_args()
    if not 1 <= args.k:
        parser.error("-k must be positive")
    if args.max_count < 0:
        parser.error("--max-count must be non-negative")
    if args.min_run < 1:
        parser.error("--min-run must be positive")
    if args.min_flank_kmers < 1:
        parser.error("--min-flank-kmers must be positive")
    if args.min_fragment_len < 1:
        parser.error("--min-fragment-len must be positive")

    records = list(read_fasta(args.assembly))
    counts = args.kmer_counts.open()
    output_records: list[FastaRecord] = []
    report_rows: list[dict[str, str | int]] = []
    for record in records:
        expected = max(0, len(record.sequence) - args.k + 1)
        values = [read_count(counts) for _ in range(expected)]
        breakpoints = supported_breakpoints(
            values,
            k=args.k,
            max_count=args.max_count,
            min_run=args.min_run,
            min_flank_kmers=args.min_flank_kmers,
        )
        fragments = split_sequence(record.sequence, breakpoints, args.min_fragment_len)
        if not fragments:
            fragments = [(0, len(record.sequence), record.sequence)]
        for part, (start, end, sequence) in enumerate(fragments, 1):
            if len(fragments) == 1:
                output_records.append(record)
            else:
                name = f"{record.name}.continuity{part}"
                output_records.append(
                    FastaRecord(
                        name=name,
                        header=(
                            f"{name} split_from={record.name} interval={start + 1}-{end} "
                            f"continuity_k={args.k}"
                        ),
                        sequence=sequence,
                    )
                )
        report_rows.append(
            {
                "record": record.name,
                "length": len(record.sequence),
                "breakpoints": ",".join(map(str, breakpoints)),
                "output_fragments": len(fragments),
            }
        )
    if counts.readline():
        raise SystemExit("k-mer count file has more rows than the assembly requires")
    write_fasta(args.output, output_records)
    if args.report:
        write_report(args.report, report_rows)
    return 0


def read_count(handle: TextIO) -> int:
    line = handle.readline()
    if not line:
        raise SystemExit("k-mer count file ended before the assembly")
    try:
        return int(line.rsplit(maxsplit=1)[1])
    except (IndexError, ValueError) as error:
        raise SystemExit(f"invalid k-mer count row: {line.rstrip()}") from error


def supported_breakpoints(
    counts: list[int],
    *,
    k: int,
    max_count: int,
    min_run: int,
    min_flank_kmers: int,
) -> list[int]:
    result: list[int] = []
    start: int | None = None
    for index, count in enumerate(counts + [max_count + 1]):
        if count <= max_count and start is None:
            start = index
        if count > max_count and start is not None:
            end = index
            if (
                end - start >= min_run
                and start >= min_flank_kmers
                and end <= len(counts) - min_flank_kmers
            ):
                # A k-mer run [start, end) covers bases [start, end+k-1).
                result.append((start + end + k - 1) // 2)
            start = None
    return result


def split_sequence(
    sequence: str, breakpoints: list[int], min_fragment_len: int
) -> list[tuple[int, int, str]]:
    boundaries = [0]
    for point in breakpoints:
        if point - boundaries[-1] < min_fragment_len:
            continue
        if len(sequence) - point < min_fragment_len:
            continue
        boundaries.append(point)
    boundaries.append(len(sequence))
    return [
        (start, end, sequence[start:end])
        for start, end in zip(boundaries, boundaries[1:])
        if end - start >= min_fragment_len
    ]


def read_fasta(path: Path) -> Iterator[FastaRecord]:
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
                    yield FastaRecord(name, header, "".join(parts).upper())
                header = line[1:]
                name = header.split()[0]
                parts = []
            else:
                parts.append(line)
    if name:
        yield FastaRecord(name, header, "".join(parts).upper())


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for offset in range(0, len(record.sequence), 80):
                handle.write(record.sequence[offset : offset + 80] + "\n")


def write_report(path: Path, rows: list[dict[str, str | int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["record", "length", "breakpoints", "output_fragments"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
