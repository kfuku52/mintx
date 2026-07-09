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
        "--group-min-shared-seeds",
        type=int,
        default=0,
        help="merge current gene groups whose unioned seeds share at least this many seeds; 0 disables",
    )
    parser.add_argument(
        "--group-min-shared-seed-fraction",
        type=float,
        default=0.0,
        help="minimum shared-seed fraction over the smaller current gene group seed union",
    )
    parser.add_argument(
        "--terminal-overlap-bases",
        type=int,
        default=25,
        help="also link records with exact suffix/prefix overlap at least this long; 0 disables",
    )
    parser.add_argument(
        "--intra-component-terminal-overlap-bases",
        type=int,
        default=0,
        help="also link same-component groups with exact suffix/prefix overlap at least this long; 0 disables",
    )
    parser.add_argument("--max-mean-cov-ratio", type=float, default=4.0)
    parser.add_argument("--terminal-pair-left", type=Path)
    parser.add_argument("--terminal-pair-right", type=Path)
    parser.add_argument("--terminal-pair-anchor-bases", type=int, default=24)
    parser.add_argument("--terminal-pair-max-offset", type=int, default=80)
    parser.add_argument("--terminal-pair-min-support", type=int, default=0)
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
    if args.group_min_shared_seeds < 0:
        parser.error("--group-min-shared-seeds must be non-negative")
    if not 0.0 <= args.group_min_shared_seed_fraction <= 1.0:
        parser.error("--group-min-shared-seed-fraction must be in 0.0..=1.0")
    if args.terminal_overlap_bases < 0:
        parser.error("--terminal-overlap-bases must be non-negative")
    if args.intra_component_terminal_overlap_bases < 0:
        parser.error("--intra-component-terminal-overlap-bases must be non-negative")
    if args.max_mean_cov_ratio < 0.0:
        parser.error("--max-mean-cov-ratio must be non-negative")
    if bool(args.terminal_pair_left) != bool(args.terminal_pair_right):
        parser.error("--terminal-pair-left and --terminal-pair-right must be supplied together")
    if args.terminal_pair_anchor_bases <= 0:
        parser.error("--terminal-pair-anchor-bases must be positive")
    if args.terminal_pair_max_offset < 0:
        parser.error("--terminal-pair-max-offset must be non-negative")
    if args.terminal_pair_min_support < 0:
        parser.error("--terminal-pair-min-support must be non-negative")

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
        "mean_cov": parse_header_float(header, "mean_cov"),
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
    terminal_overlap_links = 0
    intra_component_terminal_overlap_links = 0
    if args.terminal_overlap_bases > 0 or args.intra_component_terminal_overlap_bases > 0:
        for left_idx in range(len(records)):
            for right_idx in range(left_idx + 1, len(records)):
                same_component = records[left_idx]["component"] == records[right_idx]["component"]
                if args.component_scope == "cross-component-only" and same_component:
                    min_overlap = args.intra_component_terminal_overlap_bases
                    if min_overlap <= 0:
                        continue
                else:
                    min_overlap = args.terminal_overlap_bases
                if min_overlap <= 0:
                    continue
                if not compatible_mean_cov(records[left_idx], records[right_idx], args.max_mean_cov_ratio):
                    continue
                overlap = terminal_overlap_bases(
                    str(records[left_idx]["seq"]),
                    str(records[right_idx]["seq"]),
                )
                if overlap >= min_overlap:
                    before = find(parent, left_idx) != find(parent, right_idx)
                    union(parent, left_idx, right_idx)
                    if before:
                        if same_component:
                            intra_component_terminal_overlap_links += 1
                        else:
                            terminal_overlap_links += 1
    group_sequence_links = 0
    if args.group_min_shared_seeds > 0:
        group_sequence_links = merge_group_shared_seed_records(parent, records, seeds, args)
    terminal_pair_links = 0
    if args.terminal_pair_left and args.terminal_pair_min_support > 0:
        terminal_pair_links = merge_terminal_pair_supported_groups(parent, records, args)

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
        "terminal_overlap_links": terminal_overlap_links,
        "intra_component_terminal_overlap_links": intra_component_terminal_overlap_links,
        "group_sequence_links": group_sequence_links,
        "terminal_pair_links": terminal_pair_links,
        "merged_cross_component_groups": merged_cross_component_groups,
        "seed_bases": args.seed_bases,
        "min_shared_seeds": args.min_shared_seeds,
        "min_shared_seed_fraction": args.min_shared_seed_fraction,
        "group_min_shared_seeds": args.group_min_shared_seeds,
        "group_min_shared_seed_fraction": args.group_min_shared_seed_fraction,
        "terminal_overlap_bases": args.terminal_overlap_bases,
        "intra_component_terminal_overlap_bases": args.intra_component_terminal_overlap_bases,
        "terminal_pair_anchor_bases": args.terminal_pair_anchor_bases,
        "terminal_pair_max_offset": args.terminal_pair_max_offset,
        "terminal_pair_min_support": args.terminal_pair_min_support,
        "max_mean_cov_ratio": args.max_mean_cov_ratio,
        "component_scope": args.component_scope,
    }
    return relabeled, summary


def merge_terminal_pair_supported_groups(
    parent: list[int],
    records: list[dict[str, object]],
    args: argparse.Namespace,
) -> int:
    terminal_index = build_terminal_record_index(
        records,
        args.terminal_pair_anchor_bases,
        args.terminal_pair_max_offset,
    )
    pair_support = defaultdict(int)
    for left_seq, right_seq in zip(
        read_fastx(args.terminal_pair_left), read_fastx(args.terminal_pair_right)
    ):
        left_records = terminal_indexed_records(
            left_seq, terminal_index, args.terminal_pair_anchor_bases
        )
        right_records = terminal_indexed_records(
            right_seq, terminal_index, args.terminal_pair_anchor_bases
        )
        seen_pairs = set()
        for left_idx in left_records:
            for right_idx in right_records:
                if left_idx == right_idx:
                    continue
                left_root = find(parent, left_idx)
                right_root = find(parent, right_idx)
                if left_root == right_root:
                    continue
                pair = tuple(sorted((left_root, right_root)))
                if pair in seen_pairs:
                    continue
                seen_pairs.add(pair)
                pair_support[pair] += 1

    links = 0
    for (left_root, right_root), support in sorted(pair_support.items()):
        if support < args.terminal_pair_min_support:
            continue
        left_indices = [idx for idx in range(len(records)) if find(parent, idx) == left_root]
        right_indices = [idx for idx in range(len(records)) if find(parent, idx) == right_root]
        if not left_indices or not right_indices:
            continue
        if (
            args.component_scope == "cross-component-only"
            and group_components(records, left_indices) & group_components(records, right_indices)
        ):
            continue
        if not compatible_group_mean_cov(
            records,
            left_indices,
            right_indices,
            args.max_mean_cov_ratio,
        ):
            continue
        before = find(parent, left_indices[0]) != find(parent, right_indices[0])
        union(parent, left_indices[0], right_indices[0])
        if before:
            links += 1
    return links


def build_terminal_record_index(
    records: list[dict[str, object]],
    anchor_bases: int,
    max_offset: int,
) -> dict[str, set[int]]:
    index: dict[str, set[int]] = defaultdict(set)
    for idx, record in enumerate(records):
        seq = str(record["seq"])
        for kmer in terminal_kmers(seq, anchor_bases, max_offset):
            index[kmer].add(idx)
            index[reverse_complement(kmer)].add(idx)
    return index


def terminal_kmers(seq: str, anchor_bases: int, max_offset: int) -> set[str]:
    if len(seq) < anchor_bases:
        return set()
    out = set()
    max_offset = min(max_offset, len(seq) - anchor_bases)
    for offset in range(max_offset + 1):
        out.add(seq[offset : offset + anchor_bases].upper())
        end = len(seq) - offset
        out.add(seq[end - anchor_bases : end].upper())
    return {kmer for kmer in out if all(base in BASE_TO_BITS for base in kmer)}


def terminal_indexed_records(seq: str, index: dict[str, set[int]], anchor_bases: int) -> set[int]:
    out = set()
    for kmer in read_kmers(seq.upper(), anchor_bases):
        out.update(index.get(kmer, set()))
        out.update(index.get(reverse_complement(kmer), set()))
    return out


def read_kmers(seq: str, anchor_bases: int) -> set[str]:
    if len(seq) < anchor_bases:
        return set()
    return {
        seq[start : start + anchor_bases]
        for start in range(len(seq) - anchor_bases + 1)
        if all(base in BASE_TO_BITS for base in seq[start : start + anchor_bases])
    }


def read_fastx(path: Path):
    with path.open() as handle:
        pending_header = None
        while True:
            line = handle.readline()
            if not line:
                if pending_header is not None:
                    yield pending_header
                return
            line = line.strip()
            if not line:
                continue
            if line.startswith("@"):
                seq = handle.readline().strip()
                handle.readline()
                handle.readline()
                yield seq
            elif line.startswith(">"):
                if pending_header is not None:
                    yield pending_header
                pending_header = ""
            elif pending_header is not None:
                pending_header += line


def merge_group_shared_seed_records(
    parent: list[int],
    records: list[dict[str, object]],
    seeds: list[set[int]],
    args: argparse.Namespace,
) -> int:
    links = 0
    while True:
        groups: dict[int, list[int]] = defaultdict(list)
        for idx in range(len(records)):
            groups[find(parent, idx)].append(idx)
        group_items = list(groups.items())
        merged = False
        for left_pos in range(len(group_items)):
            left_root, left_indices = group_items[left_pos]
            for right_root, right_indices in group_items[left_pos + 1 :]:
                if (
                    args.component_scope == "cross-component-only"
                    and group_components(records, left_indices)
                    & group_components(records, right_indices)
                ):
                    continue
                if not compatible_group_mean_cov(
                    records,
                    left_indices,
                    right_indices,
                    args.max_mean_cov_ratio,
                ):
                    continue
                left_seeds = group_seed_union(seeds, left_indices)
                right_seeds = group_seed_union(seeds, right_indices)
                min_seeds = min(len(left_seeds), len(right_seeds))
                if min_seeds == 0:
                    continue
                shared = len(left_seeds & right_seeds)
                if (
                    shared >= args.group_min_shared_seeds
                    and shared / min_seeds >= args.group_min_shared_seed_fraction
                ):
                    union(parent, left_root, right_root)
                    links += 1
                    merged = True
        if not merged:
            return links


def group_components(records: list[dict[str, object]], indices: list[int]) -> set[int]:
    return {
        int(records[idx]["component"])
        for idx in indices
        if records[idx]["component"] is not None
    }


def group_seed_union(seeds: list[set[int]], indices: list[int]) -> set[int]:
    out: set[int] = set()
    for idx in indices:
        out.update(seeds[idx])
    return out


def compatible_group_mean_cov(
    records: list[dict[str, object]],
    left_indices: list[int],
    right_indices: list[int],
    max_ratio: float,
) -> bool:
    if max_ratio <= 0.0:
        return True
    left_cov = group_median_mean_cov(records, left_indices)
    right_cov = group_median_mean_cov(records, right_indices)
    if left_cov <= 0.0 or right_cov <= 0.0:
        return True
    return max(left_cov, right_cov) / min(left_cov, right_cov) <= max_ratio


def group_median_mean_cov(records: list[dict[str, object]], indices: list[int]) -> float:
    values = sorted(float(records[idx].get("mean_cov") or 0.0) for idx in indices)
    values = [value for value in values if value > 0.0]
    if not values:
        return 0.0
    return values[len(values) // 2]


def should_link(
    left: dict[str, object],
    right: dict[str, object],
    left_seeds: set[int],
    right_seeds: set[int],
    args: argparse.Namespace,
) -> bool:
    if args.component_scope == "cross-component-only" and left["component"] == right["component"]:
        return False
    if not compatible_mean_cov(left, right, args.max_mean_cov_ratio):
        return False
    min_seeds = min(len(left_seeds), len(right_seeds))
    if min_seeds == 0:
        return False
    shared = len(left_seeds & right_seeds)
    return (
        shared >= args.min_shared_seeds
        and shared / min_seeds >= args.min_shared_seed_fraction
    )


def terminal_overlap_bases(left: str, right: str) -> int:
    max_overlap = min(len(left), len(right))
    for overlap in range(max_overlap, 0, -1):
        if left[-overlap:] == right[:overlap] or right[-overlap:] == left[:overlap]:
            return overlap
    return 0


def compatible_mean_cov(left: dict[str, object], right: dict[str, object], max_ratio: float) -> bool:
    if max_ratio <= 0.0:
        return True
    left_cov = float(left.get("mean_cov") or 0.0)
    right_cov = float(right.get("mean_cov") or 0.0)
    if left_cov <= 0.0 or right_cov <= 0.0:
        return True
    return max(left_cov, right_cov) / min(left_cov, right_cov) <= max_ratio


def parse_header_float(header: str, key: str) -> float | None:
    match = re.search(rf"(?:^|\\s){re.escape(key)}=([-+0-9.eE]+)(?:\\s|$)", header)
    if not match:
        return None
    try:
        return float(match.group(1))
    except ValueError:
        return None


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


def reverse_complement(seq: str) -> str:
    table = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(table)[::-1].upper()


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
