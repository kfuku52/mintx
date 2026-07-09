#!/usr/bin/env python3
"""Materialize truth-free exact-overlap stitches within each MinTx gene group."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


ID_RE = re.compile(r"^(?P<gene>MinTx_c\d+_g\d+)_i(?P<isoform>\d+)(?:\b|$)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--min-overlap", type=int, default=25)
    parser.add_argument("--max-overlap", type=int, default=80)
    parser.add_argument("--max-path-records", type=int, default=4)
    parser.add_argument("--max-stitches-per-group", type=int, default=64)
    args = parser.parse_args()
    if args.min_overlap <= 0:
        parser.error("--min-overlap must be positive")
    if args.max_overlap < args.min_overlap:
        parser.error("--max-overlap must be >= --min-overlap")
    if args.max_path_records < 2:
        parser.error("--max-path-records must be >= 2")
    if args.max_stitches_per_group < 0:
        parser.error("--max-stitches-per-group must be non-negative")

    records = read_fasta(args.assembly)
    stitched, summary = materialize_stitches(
        records,
        args.min_overlap,
        args.max_overlap,
        args.max_path_records,
        args.max_stitches_per_group,
    )
    write_fasta(args.out, records + stitched)
    write_summary(args.summary_out, summary)
    print(args.out)
    print(args.summary_out)
    return 0


def materialize_stitches(
    records: list[dict[str, str]],
    min_overlap: int,
    max_overlap: int,
    max_path_records: int,
    max_stitches_per_group: int,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    groups = group_records(records)
    seen_sequences = {record["seq"] for record in records}
    stitched: list[dict[str, str]] = []
    groups_with_stitches = 0
    candidate_paths = 0
    rejected_duplicates = 0
    for gene, group_records_ in groups.items():
        next_isoform = next_isoform_index(group_records_)
        group_stitches = 0
        graph = overlap_graph(group_records_, min_overlap, max_overlap)
        for path in simple_paths(graph, max_path_records):
            if len(path) < 2:
                continue
            candidate_paths += 1
            stitched_seq, overlaps = stitch_path(group_records_, path, min_overlap, max_overlap)
            if not stitched_seq:
                continue
            if stitched_seq in seen_sequences:
                rejected_duplicates += 1
                continue
            seen_sequences.add(stitched_seq)
            parts = [group_records_[idx]["name"] for idx in path]
            stitched.append(
                {
                    "header": (
                        f"{gene}_i{next_isoform} "
                        f"group_local_overlap_stitch=1 "
                        f"stitch_path_records={len(path)} "
                        f"stitch_overlaps={'/'.join(str(overlap) for overlap in overlaps)} "
                        f"stitch_parts={','.join(parts)}"
                    ),
                    "name": f"{gene}_i{next_isoform}",
                    "seq": stitched_seq,
                    "gene": gene,
                    "isoform": str(next_isoform),
                }
            )
            next_isoform += 1
            group_stitches += 1
            if group_stitches >= max_stitches_per_group:
                break
        if group_stitches:
            groups_with_stitches += 1
    summary = {
        "input_records": str(len(records)),
        "output_records": str(len(records) + len(stitched)),
        "stitched_records": str(len(stitched)),
        "groups": str(len(groups)),
        "groups_with_stitches": str(groups_with_stitches),
        "candidate_paths": str(candidate_paths),
        "rejected_duplicate_sequences": str(rejected_duplicates),
        "min_overlap": str(min_overlap),
        "max_overlap": str(max_overlap),
        "max_path_records": str(max_path_records),
        "max_stitches_per_group": str(max_stitches_per_group),
    }
    return stitched, summary


def overlap_graph(
    records: list[dict[str, str]],
    min_overlap: int,
    max_overlap: int,
) -> dict[int, list[int]]:
    graph = {idx: [] for idx in range(len(records))}
    for left_idx, left in enumerate(records):
        for right_idx, right in enumerate(records):
            if left_idx == right_idx:
                continue
            if suffix_prefix_overlap(left["seq"], right["seq"], min_overlap, max_overlap):
                graph[left_idx].append(right_idx)
    return graph


def simple_paths(graph: dict[int, list[int]], max_path_records: int) -> list[list[int]]:
    paths: list[list[int]] = []

    def visit(path: list[int]) -> None:
        paths.append(path)
        if len(path) >= max_path_records:
            return
        for nxt in graph[path[-1]]:
            if nxt not in path:
                visit(path + [nxt])

    for start in graph:
        visit([start])
    return paths


def stitch_path(
    records: list[dict[str, str]],
    path: list[int],
    min_overlap: int,
    max_overlap: int,
) -> tuple[str, list[int]]:
    seq = records[path[0]]["seq"]
    overlaps = []
    for idx in path[1:]:
        overlap = suffix_prefix_overlap(seq, records[idx]["seq"], min_overlap, max_overlap)
        if not overlap:
            return "", []
        seq += records[idx]["seq"][overlap:]
        overlaps.append(overlap)
    return seq, overlaps


def suffix_prefix_overlap(left: str, right: str, min_overlap: int, max_overlap: int) -> int:
    limit = min(len(left), len(right), max_overlap)
    for overlap in range(limit, min_overlap - 1, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


def group_records(records: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    groups: dict[str, list[dict[str, str]]] = {}
    for record in records:
        gene = record.get("gene") or record["name"]
        groups.setdefault(gene, []).append(record)
    return groups


def next_isoform_index(records: list[dict[str, str]]) -> int:
    indices = [int(record["isoform"]) for record in records if record.get("isoform", "").isdigit()]
    return max(indices, default=0) + 1


def read_fasta(path: Path) -> list[dict[str, str]]:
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
            elif header is not None:
                seq_parts.append(line.strip())
    if header is not None:
        records.append(record_from_parts(header, seq_parts))
    return records


def record_from_parts(header: str, seq_parts: list[str]) -> dict[str, str]:
    name = header.split()[0]
    match = ID_RE.match(name)
    return {
        "header": header,
        "name": name,
        "seq": "".join(seq_parts).upper(),
        "gene": match.group("gene") if match else name,
        "isoform": match.group("isoform") if match else "",
    }


def write_fasta(path: Path, records: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record['header']}\n")
            seq = record["seq"]
            for idx in range(0, len(seq), 80):
                handle.write(f"{seq[idx:idx + 80]}\n")


def write_summary(path: Path, summary: dict[str, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key, value in summary.items():
            writer.writerow([key, value])


if __name__ == "__main__":
    raise SystemExit(main())
