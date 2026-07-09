#!/usr/bin/env python3
"""Relabel MinTx FASTA records with truth-free cross-component gene groups.

This probe keeps sequences and header metadata unchanged except for the record
ID. Existing MinTx gene groups are preserved, then optionally merged across
components when records share enough canonical sequence seeds.
"""

from __future__ import annotations

import argparse
import re
from collections import defaultdict
from pathlib import Path


ID_RE = re.compile(r"^(MinTx_c(?P<component>\d+)_g(?P<gene>\d+))_i(?P<isoform>\d+)(?P<rest>.*)$")
BASE_TO_BITS = {
    "A": 0,
    "C": 1,
    "G": 2,
    "T": 3,
    "a": 0,
    "c": 1,
    "g": 2,
    "t": 3,
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--seed-bases", type=int, default=24)
    parser.add_argument("--min-shared-seeds", type=int, default=24)
    parser.add_argument("--min-shared-seed-fraction", type=float, default=0.60)
    parser.add_argument(
        "--component-scope",
        choices=["cross-component-only", "all"],
        default="cross-component-only",
    )
    args = parser.parse_args()
    if args.seed_bases <= 0:
        parser.error("--seed-bases must be positive")
    if args.min_shared_seeds < 0:
        parser.error("--min-shared-seeds must be non-negative")
    if not 0.0 <= args.min_shared_seed_fraction <= 1.0:
        parser.error("--min-shared-seed-fraction must be in 0.0..=1.0")

    records = read_fasta(args.assembly)
    relabeled, summary = relabel_records(records, args)
    write_fasta(args.out, relabeled)
    write_summary(args.summary_out, summary)
    print(args.out)
    print(args.summary_out)
    return 0


def read_fasta(path: Path) -> list[dict[str, object]]:
    records = []
    header = None
    seq_parts: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    records.append(record_from_parts(header, seq_parts))
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line.strip())
    if header is not None:
        records.append(record_from_parts(header, seq_parts))
    return records


def record_from_parts(header: str, seq_parts: list[str]) -> dict[str, object]:
    name = header.split()[0]
    match = ID_RE.match(name)
    return {
        "name": name,
        "header": header,
        "seq": "".join(seq_parts),
        "component": int(match.group("component")) if match else None,
        "gene": int(match.group("gene")) if match else None,
        "isoform": int(match.group("isoform")) if match else None,
        "output_gene": match.group(1) if match else name,
        "suffix": match.group("rest") if match else "",
    }


def relabel_records(records: list[dict[str, object]], args: argparse.Namespace) -> tuple[list[dict[str, object]], dict[str, object]]:
    parent = list(range(len(records)))
    seeds = [canonical_seed_set(str(record["seq"]), args.seed_bases) for record in records]

    by_gene: dict[str, list[int]] = defaultdict(list)
    for idx, record in enumerate(records):
        by_gene[str(record["output_gene"])].append(idx)
    for indices in by_gene.values():
        first = indices[0]
        for idx in indices[1:]:
            union(parent, first, idx)

    posting: dict[int, list[int]] = defaultdict(list)
    tested_pairs = set()
    sequence_links = 0
    for idx, record_seeds in enumerate(seeds):
        for seed in record_seeds:
            for other in posting[seed]:
                pair = (other, idx) if other < idx else (idx, other)
                if pair in tested_pairs:
                    continue
                tested_pairs.add(pair)
                if should_link(records[pair[0]], records[pair[1]], seeds[pair[0]], seeds[pair[1]], args):
                    union(parent, pair[0], pair[1])
                    sequence_links += 1
            posting[seed].append(idx)

    groups: dict[int, list[int]] = defaultdict(list)
    for idx in range(len(records)):
        groups[find(parent, idx)].append(idx)

    group_order = sorted(groups.values(), key=lambda indices: min(indices))
    next_gene_by_component: dict[int, int] = defaultdict(lambda: 1)
    name_by_idx: dict[int, str] = {}
    merged_cross_component_groups = 0
    for indices in group_order:
        components = [
            int(records[idx]["component"])
            for idx in indices
            if records[idx]["component"] is not None
        ]
        rep_component = min(components) if components else 0
        gene_index = next_gene_by_component[rep_component]
        next_gene_by_component[rep_component] += 1
        if len(set(components)) > 1:
            merged_cross_component_groups += 1
        for isoform_index, idx in enumerate(indices, start=1):
            suffix = str(records[idx]["suffix"])
            name_by_idx[idx] = f"MinTx_c{rep_component}_g{gene_index}_i{isoform_index}{suffix}"

    relabeled = []
    changed = 0
    for idx, record in enumerate(records):
        new_name = name_by_idx.get(idx, str(record["name"]))
        old_name = str(record["name"])
        header = str(record["header"])
        if new_name != old_name:
            changed += 1
            header = new_name + header[len(old_name) :]
        relabeled.append({"header": header, "seq": record["seq"]})

    summary = {
        "input_records": len(records),
        "output_records": len(relabeled),
        "input_gene_groups": len(by_gene),
        "output_gene_groups": len(group_order),
        "renamed_records": changed,
        "sequence_links": sequence_links,
        "merged_cross_component_groups": merged_cross_component_groups,
        "seed_bases": args.seed_bases,
        "min_shared_seeds": args.min_shared_seeds,
        "min_shared_seed_fraction": args.min_shared_seed_fraction,
        "component_scope": args.component_scope,
    }
    return relabeled, summary


def should_link(
    left: dict[str, object],
    right: dict[str, object],
    left_seeds: set[int],
    right_seeds: set[int],
    args: argparse.Namespace,
) -> bool:
    if args.component_scope == "cross-component-only" and left["component"] == right["component"]:
        return False
    min_seeds = min(len(left_seeds), len(right_seeds))
    if min_seeds == 0:
        return False
    shared = len(left_seeds & right_seeds)
    return (
        shared >= args.min_shared_seeds
        and shared / min_seeds >= args.min_shared_seed_fraction
    )


def canonical_seed_set(seq: str, seed_bases: int) -> set[int]:
    if len(seq) < seed_bases:
        return set()
    seeds = set()
    for start in range(0, len(seq) - seed_bases + 1):
        encoded = encode_kmer(seq[start : start + seed_bases])
        if encoded is not None:
            seeds.add(min(encoded, reverse_complement_code(encoded, seed_bases)))
    return seeds


def encode_kmer(kmer: str) -> int | None:
    code = 0
    for base in kmer:
        bits = BASE_TO_BITS.get(base)
        if bits is None:
            return None
        code = (code << 2) | bits
    return code


def reverse_complement_code(code: int, bases: int) -> int:
    rc = 0
    for _ in range(bases):
        rc = (rc << 2) | (3 - (code & 3))
        code >>= 2
    return rc


def find(parent: list[int], idx: int) -> int:
    while parent[idx] != idx:
        parent[idx] = parent[parent[idx]]
        idx = parent[idx]
    return idx


def union(parent: list[int], left: int, right: int) -> None:
    left_root = find(parent, left)
    right_root = find(parent, right)
    if left_root != right_root:
        parent[right_root] = left_root


def write_fasta(path: Path, records: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record['header']}\n")
            seq = str(record["seq"])
            for idx in range(0, len(seq), 80):
                handle.write(seq[idx : idx + 80] + "\n")


def write_summary(path: Path, summary: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("metric\tvalue\n")
        for key, value in summary.items():
            handle.write(f"{key}\t{value}\n")


if __name__ == "__main__":
    raise SystemExit(main())
