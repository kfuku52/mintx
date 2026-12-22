#!/usr/bin/env python3
"""Sample single or interleaved FASTQ from fasterq-dump with a known spot count.

Feed uncompressed FASTQ with @accession.spot/read headers on stdin. Every
spot must contain exactly one read (default) or both mates (--paired).
"""

import argparse
import sys
from pathlib import Path

if __package__:
    from .sample_nested_pairs import read_record, write_nested
else:
    from sample_nested_pairs import read_record, write_nested


def fragments(stream, paired):
    index = 1
    while (left := read_record(stream, b"1", index)) is not None:
        if paired:
            right = read_record(stream, b"2", index)
            if right is None or left[0] != right[0]:
                raise ValueError(f"unpaired FASTQ at spot {index}")
            yield left, right
        else:
            yield (left,)
        index += 1


def sample(stream, count, out, *, paired=False, small=1_000_000, large=10_000_000, seed=20261222):
    info = {"spots": count, "paired": paired, "seed": seed}
    return write_nested(
        fragments(stream, paired), 2 if paired else 1, count, out, small, large, seed, True, info
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spots", type=int)
    parser.add_argument("out", type=Path)
    parser.add_argument("--paired", action="store_true")
    parser.add_argument("--small", type=int, default=1_000_000)
    parser.add_argument("--large", type=int, default=10_000_000)
    parser.add_argument("--seed", type=int, default=20261222)
    args = parser.parse_args()
    sample(sys.stdin.buffer, args.spots, args.out, paired=args.paired, small=args.small,
           large=args.large, seed=args.seed)


if __name__ == "__main__":
    main()
