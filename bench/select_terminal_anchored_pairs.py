#!/usr/bin/env python3
"""Select read pairs touching canonical k-mers near assembly termini."""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

from select_v2_cross_k_completion import canonical_kmers, read_fasta


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--output-left", required=True, type=Path)
    parser.add_argument("--output-right", required=True, type=Path)
    parser.add_argument("--k", type=int, default=27)
    parser.add_argument("--terminal-bases", type=int, default=100)
    args = parser.parse_args()
    if args.k < 3 or args.terminal_bases < args.k:
        raise SystemExit("require terminal-bases >= k >= 3")

    terminal_kmers: set[bytes] = set()
    for _, sequence in read_fasta(args.assembly):
        terminal_kmers.update(canonical_kmers(sequence[: args.terminal_bases], args.k))
        terminal_kmers.update(canonical_kmers(sequence[-args.terminal_bases :], args.k))

    args.output_left.parent.mkdir(parents=True, exist_ok=True)
    args.output_right.parent.mkdir(parents=True, exist_ok=True)
    total = selected = 0
    with (
        gzip.open(args.left, "rt") as left,
        gzip.open(args.right, "rt") as right,
        gzip.open(args.output_left, "wt") as output_left,
        gzip.open(args.output_right, "wt") as output_right,
    ):
        while True:
            left_record = read_fastq_record(left)
            right_record = read_fastq_record(right)
            if left_record is None and right_record is None:
                break
            if left_record is None or right_record is None:
                raise SystemExit("paired FASTQ files have different record counts")
            total += 1
            if touches_terminal(left_record[1], terminal_kmers, args.k) or touches_terminal(
                right_record[1], terminal_kmers, args.k
            ):
                selected += 1
                output_left.writelines(left_record)
                output_right.writelines(right_record)
    print(
        f"pairs={total} selected={selected} fraction={selected / max(total, 1):.8f} "
        f"terminal_kmers={len(terminal_kmers)}"
    )
    return 0


def read_fastq_record(handle) -> tuple[str, str, str, str] | None:
    lines = tuple(handle.readline() for _ in range(4))
    if not lines[0]:
        return None
    if any(not line for line in lines) or not lines[0].startswith("@") or not lines[2].startswith("+"):
        raise SystemExit("invalid four-line FASTQ input")
    return lines


def touches_terminal(sequence: str, terminal_kmers: set[bytes], k: int) -> bool:
    encoded = sequence.strip().upper().encode()
    return any(kmer in terminal_kmers for kmer in canonical_kmers(encoded, k))


if __name__ == "__main__":
    raise SystemExit(main())
