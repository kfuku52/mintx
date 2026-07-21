#!/usr/bin/env python3
"""Select read-supported terminal extensions with truth-free safety gates.

The baseline and candidate FASTA files must use the same record identifiers.
Each candidate is required to contain the complete baseline sequence (possibly
after reverse-complementing the candidate).  This keeps the user-selected
"longest representative for complete containment" policy while allowing us to
screen how much terminal rescue is safe before implementing it in MinTx.

Two selection modes are intentionally small and auditable:

* ``first`` uses the first candidate that passes the extension-length gates.
* ``consensus`` extends each end only as far as an identical terminal path is
  supported by at least ``--min-support`` candidate k-mer sizes.

No reference or alignment information is used for selection.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path


DNA_COMPLEMENT = str.maketrans("ACGTUN", "TGCAAN")


@dataclass(frozen=True)
class Record:
    identifier: str
    description: str
    sequence: str


@dataclass(frozen=True)
class Extension:
    left: str
    right: str
    label: str

    @property
    def total(self) -> int:
        return len(self.left) + len(self.right)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument(
        "--candidate",
        required=True,
        action="append",
        metavar="LABEL=FASTA",
        help="candidate extension FASTA; may be repeated",
    )
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--mode", choices=("first", "consensus"), default="first")
    parser.add_argument("--min-support", type=int, default=1)
    parser.add_argument("--min-total-extension", type=int, default=1)
    parser.add_argument("--max-total-extension", type=int, default=480)
    parser.add_argument("--max-side-extension", type=int, default=240)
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
                    identifier = description.split()[0]
                    records.append(Record(identifier, description, "".join(parts).upper()))
                description = line[1:]
                parts = []
            else:
                parts.append(line)
    if description is not None:
        identifier = description.split()[0]
        records.append(Record(identifier, description, "".join(parts).upper()))
    return records


def index_records(path: Path) -> dict[str, Record]:
    records = read_fasta(path)
    result = {record.identifier: record for record in records}
    if len(result) != len(records):
        raise SystemExit(f"duplicate identifiers in {path}")
    return result


def orient_extension(baseline: str, candidate: str, label: str) -> Extension:
    start = candidate.find(baseline)
    if start < 0:
        candidate = reverse_complement(candidate)
        start = candidate.find(baseline)
    if start < 0:
        raise ValueError(f"candidate from {label} does not contain baseline")
    end = start + len(baseline)
    return Extension(candidate[:start], candidate[end:], label)


def within_limits(extension: Extension, args: argparse.Namespace) -> bool:
    return (
        args.min_total_extension <= extension.total <= args.max_total_extension
        and len(extension.left) <= args.max_side_extension
        and len(extension.right) <= args.max_side_extension
    )


def supported_left(extensions: list[Extension], min_support: int, limit: int) -> str:
    result = ""
    for depth in range(1, limit + 1):
        counts: dict[str, int] = {}
        for extension in extensions:
            if len(extension.left) < depth:
                continue
            value = extension.left[-depth:]
            counts[value] = counts.get(value, 0) + 1
        eligible = [value for value, count in counts.items() if count >= min_support]
        if len(eligible) != 1:
            break
        result = eligible[0]
    return result


def supported_right(extensions: list[Extension], min_support: int, limit: int) -> str:
    result = ""
    for depth in range(1, limit + 1):
        counts: dict[str, int] = {}
        for extension in extensions:
            if len(extension.right) < depth:
                continue
            value = extension.right[:depth]
            counts[value] = counts.get(value, 0) + 1
        eligible = [value for value, count in counts.items() if count >= min_support]
        if len(eligible) != 1:
            break
        result = eligible[0]
    return result


def select_extension(
    extensions: list[Extension], args: argparse.Namespace
) -> Extension | None:
    if args.mode == "first":
        return next((extension for extension in extensions if within_limits(extension, args)), None)
    left = supported_left(extensions, args.min_support, args.max_side_extension)
    right = supported_right(extensions, args.min_support, args.max_side_extension)
    consensus = Extension(left, right, f"consensus{args.min_support}")
    return consensus if within_limits(consensus, args) else None


def write_fasta(path: Path, rows: list[tuple[Record, str, Extension | None]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record, sequence, extension in rows:
            if extension is None:
                metadata = "terminal_extension=0"
            else:
                metadata = (
                    f"terminal_extension=1 extension_source={extension.label} "
                    f"left_added={len(extension.left)} right_added={len(extension.right)}"
                )
            handle.write(f">{record.description} {metadata}\n")
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")


def main() -> int:
    args = parse_args()
    if args.min_support < 1:
        raise SystemExit("--min-support must be positive")
    candidate_specs: list[tuple[str, Path]] = []
    for spec in args.candidate:
        if "=" not in spec:
            raise SystemExit("--candidate must have LABEL=FASTA form")
        label, raw_path = spec.split("=", 1)
        candidate_specs.append((label, Path(raw_path)))
    if args.min_support > len(candidate_specs):
        raise SystemExit("--min-support exceeds the candidate count")

    baseline_records = read_fasta(args.input)
    candidate_indexes = [
        (label, index_records(path)) for label, path in candidate_specs
    ]
    rows: list[tuple[Record, str, Extension | None]] = []
    selected = 0
    incompatible = 0
    added = 0
    for record in baseline_records:
        extensions: list[Extension] = []
        for label, records in candidate_indexes:
            candidate = records.get(record.identifier)
            if candidate is None:
                raise SystemExit(f"{record.identifier} missing from {label}")
            try:
                extension = orient_extension(record.sequence, candidate.sequence, label)
            except ValueError:
                incompatible += 1
                continue
            extensions.append(extension)
        choice = select_extension(extensions, args)
        sequence = record.sequence
        if choice is not None:
            sequence = choice.left + sequence + choice.right
            selected += 1
            added += choice.total
        rows.append((record, sequence, choice))

    write_fasta(args.output, rows)
    print(
        f"records={len(rows)} selected={selected} added_bases={added} "
        f"incompatible_candidates={incompatible}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
