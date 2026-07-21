#!/usr/bin/env python3
"""Probe truth-free transcript joins across short conflicting terminal overhangs.

This is a screening utility, not a public assembler mode.  It finds pairs of
assembly records with a long exact internal overlap after trimming only a
bounded suffix from the left record and a bounded prefix from the right
record.  Joins must be reciprocal best by overlap length and trimming cost.
Both strand orientations are considered because independently canonicalized
graph records need not have a common output orientation.
"""

from __future__ import annotations

import argparse
import collections
from dataclasses import dataclass
from pathlib import Path


DNA_COMPLEMENT = str.maketrans("ACGTUN", "TGCAAN")


@dataclass(frozen=True)
class Record:
    name: str
    sequence: str


@dataclass(frozen=True)
class OrientedRecord:
    source: int
    reverse: bool
    sequence: str


@dataclass(frozen=True)
class Proposal:
    left: int
    right: int
    overlap: int
    left_trim: int
    right_trim: int
    merged: str

    @property
    def rank(self) -> tuple[int, int, int]:
        return (self.overlap, -(self.left_trim + self.right_trim), len(self.merged))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--min-overlap", type=int, default=31)
    parser.add_argument("--max-terminal-trim", type=int, default=80)
    parser.add_argument("--min-added-bases", type=int, default=25)
    parser.add_argument("--seed-k", type=int, default=19)
    parser.add_argument("--max-seed-fanout", type=int, default=64)
    parser.add_argument(
        "--selection", choices=("reciprocal-best", "all"), default="reciprocal-best"
    )
    return parser.parse_args()


def reverse_complement(sequence: str) -> str:
    return sequence.translate(DNA_COMPLEMENT)[::-1]


def canonical(sequence: str) -> str:
    reverse = reverse_complement(sequence)
    return min(sequence, reverse)


def read_fasta(path: Path) -> list[Record]:
    records: list[Record] = []
    name: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append(Record(name, "".join(parts).upper()))
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        records.append(Record(name, "".join(parts).upper()))
    return records


def longest_common_prefix(left: str, right: str) -> int:
    limit = min(len(left), len(right))
    index = 0
    while index < limit and left[index] == right[index]:
        index += 1
    return index


def oriented_records(records: list[Record]) -> list[OrientedRecord]:
    result: list[OrientedRecord] = []
    for index, record in enumerate(records):
        result.append(OrientedRecord(index, False, record.sequence))
        reverse = reverse_complement(record.sequence)
        if reverse != record.sequence:
            result.append(OrientedRecord(index, True, reverse))
    return result


def build_proposals(
    oriented: list[OrientedRecord],
    *,
    min_overlap: int,
    max_terminal_trim: int,
    min_added_bases: int,
    seed_k: int,
    max_seed_fanout: int,
) -> list[Proposal]:
    postings: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
    for right_index, right in enumerate(oriented):
        max_prefix_trim = min(
            max_terminal_trim,
            len(right.sequence) - min_overlap - min_added_bases,
        )
        for prefix_trim in range(max(0, max_prefix_trim) + 1):
            seed = right.sequence[prefix_trim : prefix_trim + seed_k]
            if len(seed) == seed_k:
                postings[seed].append((right_index, prefix_trim))
    postings = {
        seed: hits
        for seed, hits in postings.items()
        if len(hits) <= max_seed_fanout
    }

    proposals: dict[tuple[int, int], Proposal] = {}
    for left_index, left in enumerate(oriented):
        last_start = len(left.sequence) - min_overlap
        for start in range(min_added_bases, last_start + 1):
            seed = left.sequence[start : start + seed_k]
            for right_index, right_trim in postings.get(seed, ()):
                right = oriented[right_index]
                if right.source == left.source:
                    continue
                overlap = longest_common_prefix(
                    left.sequence[start:], right.sequence[right_trim:]
                )
                if overlap < min_overlap:
                    continue
                left_trim = len(left.sequence) - start - overlap
                right_added = len(right.sequence) - right_trim - overlap
                if (
                    left_trim < 0
                    or left_trim > max_terminal_trim
                    or right_added < min_added_bases
                ):
                    continue
                merged = left.sequence[: start + overlap] + right.sequence[
                    right_trim + overlap :
                ]
                proposal = Proposal(
                    left=left_index,
                    right=right_index,
                    overlap=overlap,
                    left_trim=left_trim,
                    right_trim=right_trim,
                    merged=canonical(merged),
                )
                key = (left_index, right_index)
                previous = proposals.get(key)
                if previous is None or proposal.rank > previous.rank:
                    proposals[key] = proposal
    return list(proposals.values())


def unique_best(
    proposals: list[Proposal], *, key_side: str
) -> dict[int, Proposal | None]:
    selected: dict[int, Proposal | None] = {}
    for proposal in proposals:
        key = proposal.left if key_side == "left" else proposal.right
        previous = selected.get(key)
        if previous is None and key in selected:
            continue
        if previous is None or proposal.rank > previous.rank:
            selected[key] = proposal
        elif proposal.rank == previous.rank and (
            proposal.left != previous.left or proposal.right != previous.right
        ):
            selected[key] = None
    return selected


def reciprocal_best(proposals: list[Proposal]) -> list[Proposal]:
    outgoing = unique_best(proposals, key_side="left")
    incoming = unique_best(proposals, key_side="right")
    result = []
    for left, proposal in outgoing.items():
        if proposal is None:
            continue
        if incoming.get(proposal.right) == proposal:
            result.append(proposal)
    return sorted(result, key=lambda row: (row.left, row.right))


def write_fasta(path: Path, records: list[Record], proposals: list[Proposal]) -> None:
    seen: set[str] = set()
    with path.open("w") as handle:
        serial = 0
        for record in records:
            sequence = canonical(record.sequence)
            if sequence in seen:
                continue
            seen.add(sequence)
            serial += 1
            handle.write(f">terminal_splice_{serial} source={record.name} original=1\n")
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")
        for proposal in proposals:
            if proposal.merged in seen:
                continue
            seen.add(proposal.merged)
            serial += 1
            handle.write(
                f">terminal_splice_{serial} original=0 overlap={proposal.overlap} "
                f"left_trim={proposal.left_trim} right_trim={proposal.right_trim}\n"
            )
            for offset in range(0, len(proposal.merged), 80):
                handle.write(proposal.merged[offset : offset + 80] + "\n")


def main() -> int:
    args = parse_args()
    if args.seed_k < 1 or args.seed_k > args.min_overlap:
        raise SystemExit("--seed-k must be in 1..min-overlap")
    records = read_fasta(args.input)
    oriented = oriented_records(records)
    proposals = build_proposals(
        oriented,
        min_overlap=args.min_overlap,
        max_terminal_trim=args.max_terminal_trim,
        min_added_bases=args.min_added_bases,
        seed_k=args.seed_k,
        max_seed_fanout=args.max_seed_fanout,
    )
    selected = reciprocal_best(proposals) if args.selection == "reciprocal-best" else proposals
    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_fasta(args.output, records, selected)
    print(
        f"records={len(records)} oriented={len(oriented)} "
        f"proposals={len(proposals)} selected={len(selected)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
