#!/usr/bin/env python3
"""Select containment-only terminal extensions with paired-phase support.

The selector is truth-free.  Baseline records are always retained unless the
same record identifier has a candidate that contains the complete baseline
sequence and reaches the requested paired-fragment phase threshold.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path


DNA_COMPLEMENT = str.maketrans("ACGTUN", "TGCAAN")


@dataclass(frozen=True)
class Record:
    identifier: str
    description: str
    sequence: str


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", required=True, type=Path)
    parser.add_argument("--candidate", required=True, type=Path)
    parser.add_argument("--evidence", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--candidate-k", required=True, type=int)
    parser.add_argument("--min-phase-fraction", type=float, default=0.0)
    parser.add_argument("--min-phase-pairs", type=int, default=1)
    return parser.parse_args()


def reverse_complement(sequence: str) -> str:
    return sequence.translate(DNA_COMPLEMENT)[::-1]


def read_fasta(path: Path) -> list[Record]:
    records: list[Record] = []
    description: str | None = None
    parts: list[str] = []
    with path.open() as handle:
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


def read_evidence(path: Path) -> dict[str, tuple[float, int]]:
    with path.open(newline="") as handle:
        return {
            row["name"]: (float(row["phase_fraction"]), int(row["phase_pairs"]))
            for row in csv.DictReader(handle, delimiter="\t")
        }


def oriented_containment(baseline: str, candidate: str) -> str | None:
    if baseline in candidate:
        return candidate
    reverse = reverse_complement(candidate)
    return reverse if baseline in reverse else None


def write_fasta(path: Path, records: list[tuple[Record, str, bool, float, int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record, sequence, selected, phase_fraction, phase_pairs in records:
            handle.write(
                f">{record.description} phase_extension={int(selected)} "
                f"phase_fraction={phase_fraction:.6f} phase_pairs={phase_pairs}\n"
            )
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")


def main() -> int:
    args = parse_args()
    if not 0.0 <= args.min_phase_fraction <= 1.0:
        raise SystemExit("--min-phase-fraction must be in [0, 1]")
    if args.min_phase_pairs < 0:
        raise SystemExit("--min-phase-pairs must be non-negative")

    baseline = read_fasta(args.baseline)
    candidates = {record.identifier: record for record in read_fasta(args.candidate)}
    if len(candidates) != len(baseline):
        raise SystemExit("baseline and candidate must contain the same record count")
    evidence = read_evidence(args.evidence)

    rows: list[tuple[Record, str, bool, float, int]] = []
    selected = 0
    selected_bases = 0
    incompatible = 0
    for record in baseline:
        candidate = candidates.get(record.identifier)
        if candidate is None:
            raise SystemExit(f"candidate is missing {record.identifier}")
        oriented = oriented_containment(record.sequence, candidate.sequence)
        key = f"k{args.candidate_k}|{record.identifier}"
        phase_fraction, phase_pairs = evidence.get(key, (0.0, 0))
        use_candidate = (
            oriented is not None
            and len(oriented) > len(record.sequence)
            and phase_fraction >= args.min_phase_fraction
            and phase_pairs >= args.min_phase_pairs
        )
        sequence = oriented if use_candidate else record.sequence
        if oriented is None:
            incompatible += 1
        if use_candidate:
            selected += 1
            selected_bases += len(sequence) - len(record.sequence)
        rows.append((record, sequence, use_candidate, phase_fraction, phase_pairs))

    write_fasta(args.output, rows)
    print(
        f"records={len(rows)} selected={selected} added_bases={selected_bases} "
        f"incompatible={incompatible}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
