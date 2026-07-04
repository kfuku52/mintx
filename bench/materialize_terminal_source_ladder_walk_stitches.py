#!/usr/bin/env python3
"""Materialize guarded read-graph stitches from a terminal source to a ladder."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from materialize_terminal_pair_ladder_segments import (
    all_component_kmers,
    format_float,
    read_fasta,
    read_kmer_counts,
    read_pairs,
    reverse_complement,
    sequence_kmers,
)
from materialize_terminal_source_overlap_stitches import (
    canonical_sequence,
    sequence_present,
)
from probe_partial_terminal_walk_extensions import FastaRecord, read_fastx
from validate_partial_internal_local_walks import build_kmer_graph, find_local_walk


OUTPUT_FIELDS = [
    "stitch_id",
    "status",
    "materialization_ready",
    "selected",
    "materialize_reason",
    "label",
    "gene_id",
    "transcripts",
    "source_record",
    "target_record",
    "target_orientation",
    "walk_k",
    "source_seed",
    "target_seed",
    "walk_sequence",
    "walk_extension_bases",
    "paths_found",
    "path_min_edge_count",
    "states_visited",
    "state_limit_hit",
    "stitched_bases",
    "extension_bases",
    "component_kmer_k",
    "component_kmers",
    "component_existing_kmers",
    "component_novel_kmers",
    "read_kmer_support_k",
    "read_kmers",
    "read_supported_kmers",
    "read_support_fraction",
    "dropped_records",
    "materialized_record",
    "selection_reason",
    "stitch_sequence",
]

SUMMARY_FIELDS = [
    "label",
    "input_records",
    "input_bases",
    "candidate_rows",
    "ready_rows",
    "selected_rows",
    "dropped_records",
    "output_records",
    "output_bases",
    "max_walk_extension_bases",
    "max_component_novel_kmers",
    "max_read_support_fraction",
    "source_record",
    "target_record",
    "target_orientation",
    "walk_k",
    "min_path_edge_count",
    "min_extension_bases",
    "max_extension_bases",
    "component_kmer_k",
    "read_kmer_support_k",
    "min_read_kmer_support_fraction",
    "max_selected_component_novel_kmers",
    "component_fasta",
    "left_reads",
    "right_reads",
    "out",
    "fasta_out",
    "replay_out",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--source-record", required=True)
    parser.add_argument("--target-record", required=True)
    parser.add_argument(
        "--target-orientation",
        choices=["+", "-"],
        default="-",
        help="orientation of the target record relative to the source stitch",
    )
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--label")
    parser.add_argument("--gene-id")
    parser.add_argument("--transcript")
    parser.add_argument("--walk-k", type=int, default=15)
    parser.add_argument("--min-path-edge-count", type=int, default=2)
    parser.add_argument("--min-extension-bases", type=int, default=1)
    parser.add_argument("--max-extension-bases", type=int, default=260)
    parser.add_argument("--max-states", type=int, default=300000)
    parser.add_argument("--max-paths", type=int, default=4)
    parser.add_argument("--component-kmer-k", type=int, default=25)
    parser.add_argument("--read-kmer-support-k", type=int, default=25)
    parser.add_argument("--min-read-kmer-support-fraction", type=float, default=1.0)
    parser.add_argument("--max-selected-component-novel-kmers", type=int, default=80)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("--replay-out", type=Path)
    args = parser.parse_args()
    validate_args(parser, args)

    components = read_fasta(args.component_fasta)
    component_by_name = {record.name: record for record in components}
    pairs = read_pairs(args.left, args.right)
    read_support = read_kmer_counts(pairs, args.read_kmer_support_k)
    component_kmers = all_component_kmers(components, args.component_kmer_k)
    reads = read_fastx(args.left) + read_fastx(args.right)
    graph = build_kmer_graph(reads, args.walk_k, 1, True)

    row = stitch_row(component_by_name, components, component_kmers, graph, read_support, args)
    selected = selected_rows([row])
    used_names = {record.name for record in components}
    for index, selected_row in enumerate(selected, start=1):
        name = next_materialized_name(used_names, index)
        selected_row["selected"] = "true"
        selected_row["materialized_record"] = name
        selected_row["selection_reason"] = (
            f"source={selected_row['source_record']};"
            f"target={selected_row['target_record']};"
            f"target_orientation={selected_row['target_orientation']};"
            f"walk_k={selected_row['walk_k']};"
            f"walk_extension_bases={selected_row['walk_extension_bases']};"
            f"path_min_edge_count={selected_row['path_min_edge_count']};"
            f"read_support_fraction={selected_row['read_support_fraction']}"
        )
        used_names.add(name)

    drops = dropped_records(selected)
    replay_records = [
        record for record in components if record.name not in drops
    ] + materialized_records(selected)

    write_tsv(args.out, [row], OUTPUT_FIELDS)
    if args.fasta_out:
        write_fasta_records(args.fasta_out, materialized_records(selected))
    if args.replay_out:
        write_fasta_records(args.replay_out, replay_records)
    write_tsv(
        args.summary_out,
        [summary_row(components, [row], selected, drops, replay_records, args)],
        SUMMARY_FIELDS,
    )
    return 0


def validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if args.walk_k <= 0:
        parser.error("--walk-k must be positive")
    if args.min_path_edge_count <= 0:
        parser.error("--min-path-edge-count must be positive")
    if args.min_extension_bases <= 0:
        parser.error("--min-extension-bases must be positive")
    if args.max_extension_bases < args.min_extension_bases:
        parser.error("--max-extension-bases must be at least --min-extension-bases")
    if args.max_states <= 0:
        parser.error("--max-states must be positive")
    if args.max_paths <= 0:
        parser.error("--max-paths must be positive")
    if args.component_kmer_k <= 0:
        parser.error("--component-kmer-k must be positive")
    if args.read_kmer_support_k <= 0:
        parser.error("--read-kmer-support-k must be positive")
    if not 0 <= args.min_read_kmer_support_fraction <= 1:
        parser.error("--min-read-kmer-support-fraction must be in [0, 1]")
    if args.max_selected_component_novel_kmers < 0:
        parser.error("--max-selected-component-novel-kmers must be non-negative")


def stitch_row(
    component_by_name: dict[str, FastaRecord],
    components: list[FastaRecord],
    component_kmers: set[str],
    graph,
    read_support,
    args: argparse.Namespace,
) -> dict[str, str]:
    source = component_by_name.get(args.source_record)
    target = component_by_name.get(args.target_record)
    base = empty_row(args)
    if source is None:
        base["materialize_reason"] = "missing_source_record"
        return base
    if target is None:
        base["materialize_reason"] = "missing_target_record"
        return base
    if len(source.seq) < args.walk_k or len(target.seq) < args.walk_k:
        base["materialize_reason"] = "seed_too_short"
        return base

    target_sequence = oriented_target_sequence(target.seq.upper(), args.target_orientation)
    source_seed = source.seq.upper()[-args.walk_k :]
    target_seed = target_sequence[: args.walk_k]
    base["source_seed"] = source_seed
    base["target_seed"] = target_seed
    walk = find_local_walk(
        graph,
        source_seed,
        target_seed,
        args.max_extension_bases,
        args.max_states,
        args.max_paths,
    )
    if walk is None:
        base["materialize_reason"] = "no_local_walk"
        return base

    stitch_sequence = source.seq.upper() + walk.sequence[args.walk_k :] + target_sequence[args.walk_k :]
    kmers = sequence_kmers(stitch_sequence, args.component_kmer_k)
    existing = len(kmers & component_kmers)
    novel = len(kmers) - existing
    read_kmers = sequence_kmers(stitch_sequence, args.read_kmer_support_k)
    supported = sum(1 for kmer in read_kmers if read_support.get(kmer, 0) > 0)
    support_fraction = supported / len(read_kmers) if read_kmers else 0.0
    extension_bases = len(stitch_sequence) - len(source.seq)
    base.update(
        {
            "walk_sequence": walk.sequence,
            "walk_extension_bases": str(walk.extension_bases),
            "paths_found": str(walk.paths_found),
            "path_min_edge_count": str(walk.min_edge_count),
            "states_visited": str(walk.states_visited),
            "state_limit_hit": str(walk.state_limit_hit).lower(),
            "stitched_bases": str(len(stitch_sequence)),
            "extension_bases": str(extension_bases),
            "component_kmers": str(len(kmers)),
            "component_existing_kmers": str(existing),
            "component_novel_kmers": str(novel),
            "read_kmers": str(len(read_kmers)),
            "read_supported_kmers": str(supported),
            "read_support_fraction": format_float(support_fraction),
            "dropped_records": f"{args.source_record};{args.target_record}",
            "stitch_sequence": stitch_sequence,
        }
    )

    ready = False
    reason = "unsupported_gate"
    if walk.state_limit_hit:
        reason = "state_limit_hit"
    elif walk.paths_found != 1:
        reason = "non_unique_local_walk"
    elif walk.extension_bases < args.min_extension_bases:
        reason = "short_walk_extension"
    elif walk.min_edge_count < args.min_path_edge_count:
        reason = "path_edge_count"
    elif novel <= 0:
        reason = "no_component_novel_kmers"
    elif novel > args.max_selected_component_novel_kmers:
        reason = "component_novel_kmers_too_high"
    elif support_fraction < args.min_read_kmer_support_fraction:
        reason = "read_support_fraction"
    elif sequence_present(stitch_sequence, components, exclude=args.source_record):
        reason = "existing_stitched_sequence"
    else:
        ready = True
        reason = "unique_read_graph_source_ladder_stitch"
    base["materialization_ready"] = str(ready).lower()
    base["materialize_reason"] = reason
    return base


def empty_row(args: argparse.Namespace) -> dict[str, str]:
    return {
        "stitch_id": "terminal_source_ladder_walk_stitch_candidate_1",
        "status": "terminal_source_ladder_walk_stitch_candidate",
        "materialization_ready": "false",
        "selected": "false",
        "materialize_reason": "unsupported_gate",
        "label": args.label or "",
        "gene_id": args.gene_id or "",
        "transcripts": args.transcript or "",
        "source_record": args.source_record,
        "target_record": args.target_record,
        "target_orientation": args.target_orientation,
        "walk_k": str(args.walk_k),
        "source_seed": "",
        "target_seed": "",
        "walk_sequence": "",
        "walk_extension_bases": "0",
        "paths_found": "0",
        "path_min_edge_count": "0",
        "states_visited": "0",
        "state_limit_hit": "false",
        "stitched_bases": "0",
        "extension_bases": "0",
        "component_kmer_k": str(args.component_kmer_k),
        "component_kmers": "0",
        "component_existing_kmers": "0",
        "component_novel_kmers": "0",
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "read_kmers": "0",
        "read_supported_kmers": "0",
        "read_support_fraction": "0",
        "dropped_records": "",
        "materialized_record": "",
        "selection_reason": "",
        "stitch_sequence": "",
    }


def selected_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    selected: list[dict[str, str]] = []
    used_sequences: set[str] = set()
    for row in rows:
        if row.get("materialization_ready") != "true":
            continue
        key = canonical_sequence(row.get("stitch_sequence", ""))
        if key in used_sequences:
            row["materialize_reason"] = "duplicate_stitch_sequence"
            continue
        selected.append(row)
        used_sequences.add(key)
    return selected


def oriented_target_sequence(sequence: str, orientation: str) -> str:
    return reverse_complement(sequence) if orientation == "-" else sequence.upper()


def dropped_records(rows: list[dict[str, str]]) -> set[str]:
    return {
        part
        for row in rows
        for part in row.get("dropped_records", "").split(";")
        if part
    }


def materialized_records(rows: list[dict[str, str]]) -> list[FastaRecord]:
    return [
        FastaRecord(
            header=(
                f"{row['materialized_record']}"
                f" source={row['source_record']}"
                f" target={row['target_record']}"
                f" target_orientation={row['target_orientation']}"
                f" walk_k={row['walk_k']}"
                f" walk_extension_bases={row['walk_extension_bases']}"
                f" path_min_edge_count={row['path_min_edge_count']}"
                f" read_support_fraction={row['read_support_fraction']}"
                f" len={len(row['stitch_sequence'])}"
                f" materialized_terminal_source_ladder_walk_stitch=true"
            ),
            seq=row["stitch_sequence"],
        )
        for row in rows
    ]


def next_materialized_name(used: set[str], start_index: int) -> str:
    index = start_index
    while True:
        name = f"terminal_source_ladder_walk_stitch_{index}"
        if name not in used:
            return name
        index += 1


def summary_row(
    components: list[FastaRecord],
    rows: list[dict[str, str]],
    selected: list[dict[str, str]],
    drops: set[str],
    replay_records: list[FastaRecord],
    args: argparse.Namespace,
) -> dict[str, str]:
    return {
        "label": args.label or "",
        "input_records": str(len(components)),
        "input_bases": str(sum(len(record.seq) for record in components)),
        "candidate_rows": str(len(rows)),
        "ready_rows": str(sum(row.get("materialization_ready") == "true" for row in rows)),
        "selected_rows": str(len(selected)),
        "dropped_records": str(len(drops)),
        "output_records": str(len(replay_records)),
        "output_bases": str(sum(len(record.seq) for record in replay_records)),
        "max_walk_extension_bases": str(
            max((parse_int(row.get("walk_extension_bases", "0")) for row in rows), default=0)
        ),
        "max_component_novel_kmers": str(
            max((parse_int(row.get("component_novel_kmers", "0")) for row in rows), default=0)
        ),
        "max_read_support_fraction": format_float(
            max((parse_float(row.get("read_support_fraction", "0")) for row in rows), default=0.0)
        ),
        "source_record": args.source_record,
        "target_record": args.target_record,
        "target_orientation": args.target_orientation,
        "walk_k": str(args.walk_k),
        "min_path_edge_count": str(args.min_path_edge_count),
        "min_extension_bases": str(args.min_extension_bases),
        "max_extension_bases": str(args.max_extension_bases),
        "component_kmer_k": str(args.component_kmer_k),
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "min_read_kmer_support_fraction": format_float(args.min_read_kmer_support_fraction),
        "max_selected_component_novel_kmers": str(args.max_selected_component_novel_kmers),
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "out": str(args.out),
        "fasta_out": str(args.fasta_out or ""),
        "replay_out": str(args.replay_out or ""),
    }


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def write_fasta_records(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for offset in range(0, len(record.seq), 80):
                handle.write(record.seq[offset : offset + 80] + "\n")


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return 0


def parse_float(raw: str) -> float:
    try:
        return float(raw)
    except (TypeError, ValueError):
        return 0.0


if __name__ == "__main__":
    raise SystemExit(main())
