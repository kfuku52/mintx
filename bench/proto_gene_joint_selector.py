#!/usr/bin/env python3
"""Select a minimum-record joint candidate set inside each MinTx gene.

This is a truth-free prototype for choosing among final assembly records. Proper
mate variants produced from one original candidate remain atomic. The selector
finds the lowest-record subset that reaches a requested fraction of the gene's
canonical k-mer union, then resolves equally small subsets with a configurable
runtime evidence proxy.
"""

from __future__ import annotations

import argparse
import itertools
import re
from dataclasses import dataclass
from pathlib import Path


GENE_RE = re.compile(r"^(MinTx_c\d+_g\d+)_i\d+$")


@dataclass(frozen=True)
class Record:
    name: str
    header: str
    seq: str


@dataclass(frozen=True)
class Unit:
    records: tuple[Record, ...]
    features: frozenset[str]
    unique_support: int
    fractional_support: int
    raw_support: int

    @property
    def record_cost(self) -> int:
        return len(self.records)

    @property
    def total_bases(self) -> int:
        return sum(len(record.seq) for record in self.records)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--target-kmer-fraction", required=True, type=float)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument(
        "--feature-mode",
        choices=("kmer", "source-endpoints", "kmer-source-endpoints"),
        default="kmer",
    )
    parser.add_argument(
        "--tie-break",
        choices=("evidence-shortest", "evidence-longest", "shortest", "longest"),
        default="evidence-shortest",
    )
    args = parser.parse_args()
    if not 0.0 < args.target_kmer_fraction <= 1.0:
        parser.error("--target-kmer-fraction must be in (0, 1]")
    if args.k <= 0:
        parser.error("-k must be positive")

    records = read_fasta(args.assembly)
    selected = select_records(
        records,
        args.k,
        args.target_kmer_fraction,
        args.tie_break,
        args.feature_mode,
    )
    write_fasta(args.output, selected)
    return 0


def select_records(
    records: list[Record],
    k: int,
    target_fraction: float,
    tie_break: str,
    feature_mode: str = "kmer",
) -> list[Record]:
    genes: dict[str, list[Record]] = {}
    for record in records:
        match = GENE_RE.fullmatch(record.name)
        if match is None:
            raise ValueError(f"record does not have a MinTx gene/isoform ID: {record.name}")
        genes.setdefault(match.group(1), []).append(record)

    keep: set[str] = set()
    for gene_records in genes.values():
        units = make_units(gene_records, k, feature_mode)
        for unit in minimum_cover(units, target_fraction, tie_break):
            keep.update(record.name for record in unit.records)
    return [record for record in records if record.name in keep]


def make_units(records: list[Record], k: int, feature_mode: str = "kmer") -> list[Unit]:
    grouped: dict[tuple[bool, str], list[Record]] = {}
    for record in records:
        proper = "component_spanning_proper_mate_selected=1" in record.header
        original = header_value(record.header, "original_candidate") if proper else record.name
        grouped.setdefault((proper, original or record.name), []).append(record)

    units = []
    for unit_records in grouped.values():
        headers = [record.header for record in unit_records]
        units.append(
            Unit(
                records=tuple(unit_records),
                features=unit_features(unit_records, k, feature_mode),
                unique_support=max(
                    (header_int(header, "proper_mate_unique_support") for header in headers),
                    default=0,
                ),
                fractional_support=max(
                    (header_int(header, "proper_mate_fractional_support") for header in headers),
                    default=0,
                ),
                raw_support=max(
                    (header_int(header, "proper_mate_support") for header in headers),
                    default=0,
                ),
            )
        )
    return units


def minimum_cover(units: list[Unit], target_fraction: float, tie_break: str) -> tuple[Unit, ...]:
    target = set().union(*(unit.features for unit in units))
    target_count = max(1, int(len(target) * target_fraction + 0.999999999))
    best: tuple[Unit, ...] | None = None
    best_rank: tuple[object, ...] | None = None
    total_record_cost = sum(unit.record_cost for unit in units)
    for record_cost in range(1, total_record_cost + 1):
        for size in range(1, len(units) + 1):
            for chosen in itertools.combinations(units, size):
                if sum(unit.record_cost for unit in chosen) != record_cost:
                    continue
                covered = set().union(*(unit.features for unit in chosen))
                if len(covered) < target_count:
                    continue
                rank = subset_rank(chosen, len(covered), tie_break)
                if best_rank is None or rank > best_rank:
                    best = chosen
                    best_rank = rank
        if best is not None:
            return best
    return tuple(units)


def unit_features(records: list[Record], k: int, feature_mode: str) -> frozenset[str]:
    features = {"gene:represented"}
    if feature_mode in {"kmer", "kmer-source-endpoints"}:
        features.update(
            "kmer:" + kmer
            for record in records
            for kmer in canonical_kmers(record.seq, k)
        )
    if feature_mode in {"source-endpoints", "kmer-source-endpoints"}:
        for record in records:
            path = record_source_path(record.header)
            if path:
                canonical = canonical_source_path(path)
                features.add("endpoint:" + source_member_name(canonical[0]))
                features.add("endpoint:" + source_member_name(canonical[-1]))
    return frozenset(features)


def record_source_path(header: str) -> tuple[str, ...]:
    proper = header_value(header, "proper_mate_source_path")
    if proper:
        return tuple(item for item in proper.split(",") if item)
    records = header_value(header, "path_records")
    orientations = header_value(header, "path_orientations")
    if not records or not orientations:
        return ()
    members = records.split(",")
    signs = orientations.split(",")
    if len(members) != len(signs):
        return ()
    return tuple(member + sign for member, sign in zip(members, signs))


def canonical_source_path(path: tuple[str, ...]) -> tuple[str, ...]:
    reverse = tuple(flip_orientation(item) for item in reversed(path))
    return min(path, reverse)


def flip_orientation(item: str) -> str:
    if item.endswith("+"):
        return item[:-1] + "-"
    if item.endswith("-"):
        return item[:-1] + "+"
    return item


def source_member_name(item: str) -> str:
    return item[:-1] if item.endswith(("+", "-")) else item


def subset_rank(
    units: tuple[Unit, ...], covered_kmers: int, tie_break: str
) -> tuple[object, ...]:
    evidence = (
        sum(unit.unique_support for unit in units),
        sum(unit.fractional_support for unit in units),
        sum(unit.raw_support for unit in units),
    )
    bases = sum(unit.total_bases for unit in units)
    names = tuple(record.name for unit in units for record in unit.records)
    if tie_break == "evidence-shortest":
        return (evidence, -bases, covered_kmers, names)
    if tie_break == "evidence-longest":
        return (evidence, bases, covered_kmers, names)
    if tie_break == "shortest":
        return (-bases, evidence, covered_kmers, names)
    return (bases, evidence, covered_kmers, names)


def canonical_kmers(seq: str, k: int):
    seq = seq.upper()
    for index in range(len(seq) - k + 1):
        kmer = seq[index : index + k]
        if set(kmer) <= {"A", "C", "G", "T"}:
            reverse = reverse_complement(kmer)
            yield min(kmer, reverse)


def reverse_complement(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def header_value(header: str, key: str) -> str | None:
    prefix = key + "="
    for field in header.split()[1:]:
        if field.startswith(prefix):
            return field[len(prefix) :]
    return None


def header_int(header: str, key: str) -> int:
    value = header_value(header, key)
    return int(value) if value is not None else 0


def read_fasta(path: Path) -> list[Record]:
    records = []
    header = ""
    chunks: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    records.append(Record(header.split()[0], header, "".join(chunks)))
                header = line[1:]
                chunks = []
            else:
                chunks.append(line)
    if header:
        records.append(Record(header.split()[0], header, "".join(chunks)))
    return records


def write_fasta(path: Path, records: list[Record]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n{record.seq}\n")


if __name__ == "__main__":
    raise SystemExit(main())
