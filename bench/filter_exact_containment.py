#!/usr/bin/env python3
"""Remove exact sequence-contained assembly records for an ablation probe."""

from __future__ import annotations

import argparse
import collections
from pathlib import Path

from evaluate_real_rnaseq_assemblies import read_fasta


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--max-extra-fraction", type=float, default=float("inf"))
    args = parser.parse_args()
    records = list(read_fasta(args.assembly))
    contained = bounded_contained_sequences(
        collections.Counter(r[2] for r in records), args.max_extra_fraction
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    kept = 0
    with args.output.open("w") as handle:
        for name, header, sequence in records:
            if sequence in contained:
                continue
            kept += 1
            handle.write(f">{header}\n")
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")
    print(f"records={len(records)} contained={len(records) - kept} kept={kept}")
    return 0


def bounded_contained_sequences(
    counts: collections.Counter[str], max_extra_fraction: float
) -> set[str]:
    sequences = sorted(counts, key=lambda seq: (-len(seq), seq))
    if not sequences:
        return set()
    seed_len = min(24, min(map(len, sequences)))
    longer: list[str] = []
    seed_index: dict[str, list[int]] = collections.defaultdict(list)
    contained: set[str] = set()
    for sequence in sequences:
        candidates = seed_index.get(sequence[:seed_len], ())
        for index in candidates:
            container = longer[index]
            if len(container) <= len(sequence) * (1.0 + max_extra_fraction) and sequence in container:
                contained.add(sequence)
                break
        index = len(longer)
        longer.append(sequence)
        seen: set[str] = set()
        for offset in range(max(1, len(sequence) - seed_len + 1)):
            seed = sequence[offset : offset + seed_len]
            if seed not in seen:
                seed_index[seed].append(index)
                seen.add(seed)
    return contained


if __name__ == "__main__":
    raise SystemExit(main())
