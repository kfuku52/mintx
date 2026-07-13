#!/usr/bin/env python3
"""Measure positional proper-pair support on final transcript candidates."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True, order=True)
class Mapping:
    candidate: int
    start: int


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--selected-assembly", type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--index-step", type=int, default=16)
    parser.add_argument("--bin-bases", type=int, default=50)
    parser.add_argument("--min-span", type=int, default=180)
    parser.add_argument("--max-span", type=int, default=340)
    args = parser.parse_args()

    if args.k <= 0 or args.index_step <= 0 or args.bin_bases <= 0:
        parser.error("k, index-step, and bin-bases must be positive")
    if args.min_span > args.max_span:
        parser.error("min-span must not exceed max-span")

    records = read_fasta(args.assembly)
    selected_names = (
        {name for name, _ in read_fasta(args.selected_assembly)}
        if args.selected_assembly
        else set()
    )
    index = build_index(records, args.k, args.index_step)
    boundary_hits = [
        [0] * max(0, (len(sequence) - 1) // args.bin_bases)
        for _, sequence in records
    ]
    raw_pairs = [0] * len(records)
    candidate_classes: list[set[tuple[int, ...]]] = [set() for _ in records]
    class_counts: dict[tuple[int, ...], int] = defaultdict(int)

    for left, right in zip(read_fastq(args.left), read_fastq(args.right), strict=True):
        placements = proper_placements(
            exact_mappings(left, records, index, args.k),
            exact_mappings(reverse_complement(right), records, index, args.k),
            len(right),
            args.min_span,
            args.max_span,
        )
        placements.extend(
            proper_placements(
                exact_mappings(right, records, index, args.k),
                exact_mappings(reverse_complement(left), records, index, args.k),
                len(left),
                args.min_span,
                args.max_span,
            )
        )
        placements = sorted(set(placements))
        candidates = tuple(sorted({candidate for candidate, _, _ in placements}))
        if not candidates:
            continue
        class_counts[candidates] += 1
        for candidate in candidates:
            raw_pairs[candidate] += 1
            candidate_classes[candidate].add(candidates)
        crossed = set()
        for candidate, start, end in placements:
            first = start // args.bin_bases + 1
            last = min((end - 1) // args.bin_bases, len(boundary_hits[candidate]))
            crossed.update((candidate, boundary - 1) for boundary in range(first, last + 1))
        for candidate, boundary in crossed:
            boundary_hits[candidate][boundary] += 1

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "record",
        "gene",
        "length",
        "raw_pairs",
        "equivalence_classes",
        "class_pair_credits",
        "selected",
        "best_selected_class_cover_record",
        "best_selected_class_cover_fraction",
        "boundary_count",
        "boundary_min",
        "boundary_p10",
        "boundary_median",
        "boundary_mean",
        "boundary_supported_fraction",
        "max_zero_run_bins",
    ]
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for candidate, ((name, sequence), hits) in enumerate(zip(records, boundary_hits)):
            ordered = sorted(hits)
            best_cover_record, best_cover_fraction = best_single_class_cover(
                candidate,
                candidate_classes[candidate],
                class_counts,
                records,
                selected_names,
            )
            writer.writerow(
                {
                    "record": name,
                    "gene": gene_name(name),
                    "length": len(sequence),
                    "raw_pairs": raw_pairs[candidate],
                    "equivalence_classes": len(candidate_classes[candidate]),
                    "class_pair_credits": sum(
                        class_counts[key] for key in candidate_classes[candidate]
                    ),
                    "selected": int(name in selected_names),
                    "best_selected_class_cover_record": best_cover_record,
                    "best_selected_class_cover_fraction": best_cover_fraction,
                    "boundary_count": len(hits),
                    "boundary_min": ordered[0] if ordered else 0,
                    "boundary_p10": quantile(ordered, 0.10),
                    "boundary_median": quantile(ordered, 0.50),
                    "boundary_mean": sum(hits) / len(hits) if hits else 0.0,
                    "boundary_supported_fraction": (
                        sum(value > 0 for value in hits) / len(hits) if hits else 0.0
                    ),
                    "max_zero_run_bins": max_zero_run(hits),
                }
            )
    return 0


def read_fasta(path: Path) -> list[tuple[str, bytes]]:
    records: list[tuple[str, bytes]] = []
    name = ""
    parts: list[bytes] = []
    with path.open("rb") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(b">"):
                if name:
                    records.append((name, b"".join(parts).upper()))
                name = line[1:].split(None, 1)[0].decode()
                parts = []
            else:
                parts.append(line)
    if name:
        records.append((name, b"".join(parts).upper()))
    return records


def read_fastq(path: Path):
    with path.open("rb") as handle:
        while header := handle.readline():
            sequence = handle.readline().strip().upper()
            plus = handle.readline()
            quality = handle.readline()
            if not (header.startswith(b"@") and plus.startswith(b"+") and quality):
                raise ValueError(f"invalid FASTQ record in {path}")
            yield sequence


def reverse_complement(sequence: bytes) -> bytes:
    return sequence.translate(bytes.maketrans(b"ACGTN", b"TGCAN"))[::-1]


def build_index(
    records: list[tuple[str, bytes]], k: int, step: int
) -> dict[bytes, list[Mapping]]:
    index: dict[bytes, list[Mapping]] = defaultdict(list)
    for candidate, (_, sequence) in enumerate(records):
        for position in range(0, len(sequence) - k + 1, step):
            index[sequence[position : position + k]].append(Mapping(candidate, position))
    return index


def exact_mappings(
    read: bytes,
    records: list[tuple[str, bytes]],
    index: dict[bytes, list[Mapping]],
    k: int,
) -> list[Mapping]:
    mappings = set()
    for read_position in range(len(read) - k + 1):
        for posting in index.get(read[read_position : read_position + k], ()):
            if posting.start < read_position:
                continue
            start = posting.start - read_position
            sequence = records[posting.candidate][1]
            if sequence[start : start + len(read)] == read:
                mappings.add(Mapping(posting.candidate, start))
    return sorted(mappings)


def proper_placements(
    left: list[Mapping],
    right: list[Mapping],
    right_length: int,
    min_span: int,
    max_span: int,
) -> list[tuple[int, int, int]]:
    by_candidate: dict[int, list[int]] = defaultdict(list)
    for mapping in right:
        by_candidate[mapping.candidate].append(mapping.start)
    placements = []
    for mapping in left:
        for right_start in by_candidate.get(mapping.candidate, ()):
            span = right_start - mapping.start
            if min_span <= span <= max_span:
                placements.append(
                    (mapping.candidate, mapping.start, right_start + right_length)
                )
    return placements


def gene_name(record: str) -> str:
    parts = record.split("_")
    return "_".join(parts[:3]) if len(parts) >= 3 else record


def quantile(values: list[int], fraction: float) -> int:
    if not values:
        return 0
    return values[int((len(values) - 1) * fraction)]


def max_zero_run(values: list[int]) -> int:
    best = 0
    current = 0
    for value in values:
        if value == 0:
            current += 1
            best = max(best, current)
        else:
            current = 0
    return best


def best_single_class_cover(
    candidate: int,
    classes: set[tuple[int, ...]],
    class_counts: dict[tuple[int, ...], int],
    records: list[tuple[str, bytes]],
    selected_names: set[str],
) -> tuple[str, float]:
    total = sum(class_counts[key] for key in classes)
    if total == 0 or not selected_names:
        return "", 0.0
    cover = defaultdict(int)
    for key in classes:
        count = class_counts[key]
        for other in key:
            if other != candidate and records[other][0] in selected_names:
                cover[other] += count
    if not cover:
        return "", 0.0
    best = max(cover, key=lambda other: (cover[other], records[other][0]))
    return records[best][0], cover[best] / total


if __name__ == "__main__":
    raise SystemExit(main())
