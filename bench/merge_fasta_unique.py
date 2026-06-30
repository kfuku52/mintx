#!/usr/bin/env python3
"""Merge FASTA files with exact deduplication and optional containment cleanup."""

from __future__ import annotations

import argparse
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", required=True)
    parser.add_argument("--min-len", type=int, default=0)
    parser.add_argument(
        "--drop-contained",
        action="store_true",
        help="remove records whose sequence is fully contained in a longer retained record",
    )
    parser.add_argument("fastas", nargs="+")
    args = parser.parse_args()

    records = []
    seen = set()
    for fasta in args.fastas:
        for name, seq in read_fasta(Path(fasta)):
            if len(seq) < args.min_len or seq in seen:
                continue
            seen.add(seq)
            source = Path(fasta)
            source_label = f"{source.parent.parent.name}|{source.parent.name}"
            records.append((f"{source_label}|{name}", seq))

    if args.drop_contained:
        records = drop_contained_records(records)

    write_fasta(Path(args.out), records)
    return 0


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    name = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(parts).upper()))
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        records.append((name, "".join(parts).upper()))
    return records


def drop_contained_records(records: list[tuple[str, str]]) -> list[tuple[str, str]]:
    order = sorted(range(len(records)), key=lambda idx: len(records[idx][1]), reverse=True)
    kept: list[int] = []
    for idx in order:
        seq = records[idx][1]
        if any(seq in records[kept_idx][1] for kept_idx in kept):
            continue
        kept.append(idx)
    keep_set = set(kept)
    return [record for idx, record in enumerate(records) if idx in keep_set]


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n")
            for idx in range(0, len(seq), 80):
                handle.write(seq[idx : idx + 80] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
