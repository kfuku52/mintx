#!/usr/bin/env python3
"""Materialize guarded read-graph stitches from a terminal source to a ladder."""

from __future__ import annotations

import argparse
import copy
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
    "pair_thread_k",
    "terminal_pair_thread_support",
    "terminal_pair_thread_pairs",
    "best_pair_thread_support",
    "best_pair_thread_source_offset",
    "best_pair_thread_target_offset",
    "best_pair_thread_source_seed",
    "best_pair_thread_target_seed",
    "best_pair_thread_pairs",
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
    "pair_thread_k",
    "min_terminal_pair_thread_support",
    "terminal_pair_thread_support",
    "best_pair_thread_support",
    "max_pair_thread_source_offset",
    "max_pair_thread_target_offset",
    "source_record",
    "target_record",
    "target_orientation",
    "walk_ks",
    "selected_walk_ks",
    "primary_walk_k",
    "fallback_walk_ks",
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
    "selected_out",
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
    parser.add_argument(
        "--fallback-walk-k",
        action="append",
        default=[],
        type=int,
        help=(
            "additional local-walk k-mer size to try after --walk-k; may be "
            "repeated for multi-k terminal bridge probing"
        ),
    )
    parser.add_argument("--min-path-edge-count", type=int, default=2)
    parser.add_argument("--min-extension-bases", type=int, default=1)
    parser.add_argument("--max-extension-bases", type=int, default=260)
    parser.add_argument("--max-states", type=int, default=300000)
    parser.add_argument("--max-paths", type=int, default=4)
    parser.add_argument("--component-kmer-k", type=int, default=25)
    parser.add_argument("--read-kmer-support-k", type=int, default=25)
    parser.add_argument("--min-read-kmer-support-fraction", type=float, default=1.0)
    parser.add_argument("--max-selected-component-novel-kmers", type=int, default=80)
    parser.add_argument(
        "--pair-thread-k",
        type=int,
        default=0,
        help="k-mer size for paired-fragment source/target thread evidence; 0 disables",
    )
    parser.add_argument("--min-terminal-pair-thread-support", type=int, default=0)
    parser.add_argument("--max-pair-thread-source-offset", type=int, default=120)
    parser.add_argument("--max-pair-thread-target-offset", type=int, default=120)
    parser.add_argument("--max-pair-thread-pairs", type=int, default=20)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--selected-out", type=Path)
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

    rows: list[dict[str, str]] = []
    for index, walk_k in enumerate(walk_k_values(args), start=1):
        walk_args = copy.copy(args)
        walk_args.walk_k = walk_k
        graph = build_kmer_graph(reads, walk_k, 1, True)
        rows.append(
            stitch_row(
                component_by_name,
                components,
                component_kmers,
                pairs,
                graph,
                read_support,
                walk_args,
                index,
            )
        )

    selected = selected_rows(rows)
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

    write_tsv(args.out, rows, OUTPUT_FIELDS)
    if args.selected_out:
        write_tsv(args.selected_out, selected, OUTPUT_FIELDS)
    if args.fasta_out:
        write_fasta_records(args.fasta_out, materialized_records(selected))
    if args.replay_out:
        write_fasta_records(args.replay_out, replay_records)
    write_tsv(
        args.summary_out,
        [summary_row(components, rows, selected, drops, replay_records, args)],
        SUMMARY_FIELDS,
    )
    return 0


def validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if args.walk_k <= 0:
        parser.error("--walk-k must be positive")
    if any(k <= 0 for k in args.fallback_walk_k):
        parser.error("--fallback-walk-k values must be positive")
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
    if args.pair_thread_k < 0:
        parser.error("--pair-thread-k must be non-negative")
    if args.min_terminal_pair_thread_support < 0:
        parser.error("--min-terminal-pair-thread-support must be non-negative")
    if args.max_pair_thread_source_offset < 0:
        parser.error("--max-pair-thread-source-offset must be non-negative")
    if args.max_pair_thread_target_offset < 0:
        parser.error("--max-pair-thread-target-offset must be non-negative")
    if args.max_pair_thread_pairs < 0:
        parser.error("--max-pair-thread-pairs must be non-negative")


def walk_k_values(args: argparse.Namespace) -> list[int]:
    values: list[int] = []
    for value in [args.walk_k, *args.fallback_walk_k]:
        if value not in values:
            values.append(value)
    return values


def stitch_row(
    component_by_name: dict[str, FastaRecord],
    components: list[FastaRecord],
    component_kmers: set[str],
    pairs,
    graph,
    read_support,
    args: argparse.Namespace,
    candidate_index: int = 1,
) -> dict[str, str]:
    source = component_by_name.get(args.source_record)
    target = component_by_name.get(args.target_record)
    base = empty_row(args, candidate_index)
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
    pair_thread = pair_thread_evidence(source.seq.upper(), target_sequence, pairs, args)
    base.update(pair_thread)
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
    elif (
        args.min_terminal_pair_thread_support > 0
        and parse_int(base.get("terminal_pair_thread_support", "0"))
        < args.min_terminal_pair_thread_support
    ):
        reason = "terminal_pair_thread_support"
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


def empty_row(args: argparse.Namespace, candidate_index: int = 1) -> dict[str, str]:
    return {
        "stitch_id": f"terminal_source_ladder_walk_stitch_candidate_{candidate_index}",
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
        "pair_thread_k": str(args.pair_thread_k),
        "terminal_pair_thread_support": "0",
        "terminal_pair_thread_pairs": "",
        "best_pair_thread_support": "0",
        "best_pair_thread_source_offset": "",
        "best_pair_thread_target_offset": "",
        "best_pair_thread_source_seed": "",
        "best_pair_thread_target_seed": "",
        "best_pair_thread_pairs": "",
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


def pair_thread_evidence(
    source_sequence: str,
    target_sequence: str,
    pairs,
    args: argparse.Namespace,
) -> dict[str, str]:
    k = args.pair_thread_k
    if k <= 0 or len(source_sequence) < k or len(target_sequence) < k:
        return {
            "pair_thread_k": str(k),
            "terminal_pair_thread_support": "0",
            "terminal_pair_thread_pairs": "",
            "best_pair_thread_support": "0",
            "best_pair_thread_source_offset": "",
            "best_pair_thread_target_offset": "",
            "best_pair_thread_source_seed": "",
            "best_pair_thread_target_seed": "",
            "best_pair_thread_pairs": "",
        }
    pair_index = build_pair_thread_index(pairs, k)
    terminal_source_seed = source_sequence[-k:]
    terminal_target_seed = target_sequence[:k]
    terminal_pairs = sorted(threaded_pair_ids(terminal_source_seed, terminal_target_seed, pair_index))

    best_support = -1
    best_source_offset = 0
    best_target_offset = 0
    best_source_seed = ""
    best_target_seed = ""
    best_pairs: list[str] = []
    max_source_offset = min(args.max_pair_thread_source_offset, len(source_sequence) - k)
    max_target_offset = min(args.max_pair_thread_target_offset, len(target_sequence) - k)
    for source_offset in range(0, max_source_offset + 1):
        source_end = len(source_sequence) - source_offset
        source_start = source_end - k
        source_seed = source_sequence[source_start:source_end]
        for target_offset in range(0, max_target_offset + 1):
            target_seed = target_sequence[target_offset : target_offset + k]
            threaded = sorted(threaded_pair_ids(source_seed, target_seed, pair_index))
            support = len(threaded)
            rank = (
                support,
                -source_offset,
                -target_offset,
                source_seed,
                target_seed,
            )
            best_rank = (
                best_support,
                -best_source_offset,
                -best_target_offset,
                best_source_seed,
                best_target_seed,
            )
            if rank > best_rank:
                best_support = support
                best_source_offset = source_offset
                best_target_offset = target_offset
                best_source_seed = source_seed
                best_target_seed = target_seed
                best_pairs = threaded

    return {
        "pair_thread_k": str(k),
        "terminal_pair_thread_support": str(len(terminal_pairs)),
        "terminal_pair_thread_pairs": join_limited(terminal_pairs, args.max_pair_thread_pairs),
        "best_pair_thread_support": str(max(best_support, 0)),
        "best_pair_thread_source_offset": str(best_source_offset),
        "best_pair_thread_target_offset": str(best_target_offset),
        "best_pair_thread_source_seed": best_source_seed,
        "best_pair_thread_target_seed": best_target_seed,
        "best_pair_thread_pairs": join_limited(best_pairs, args.max_pair_thread_pairs),
    }


def build_pair_thread_index(pairs, k: int) -> dict[str, dict[str, set[str]]]:
    left: dict[str, set[str]] = {}
    right: dict[str, set[str]] = {}
    for pair in pairs:
        add_pair_kmers(left, pair.pair_id, pair.left.seq, k)
        add_pair_kmers(right, pair.pair_id, pair.right.seq, k)
    return {"left": left, "right": right}


def add_pair_kmers(index: dict[str, set[str]], pair_id: str, sequence: str, k: int) -> None:
    seen: set[str] = set()
    for oriented in oriented_read_sequences(sequence):
        if len(oriented) < k:
            continue
        for offset in range(0, len(oriented) - k + 1):
            kmer = oriented[offset : offset + k]
            if "N" not in kmer:
                seen.add(kmer)
    for kmer in seen:
        index.setdefault(kmer, set()).add(pair_id)


def threaded_pair_ids(
    source_seed: str,
    target_seed: str,
    pair_index: dict[str, dict[str, set[str]]],
) -> set[str]:
    left = pair_index["left"]
    right = pair_index["right"]
    return (left.get(source_seed, set()) & right.get(target_seed, set())) | (
        right.get(source_seed, set()) & left.get(target_seed, set())
    )


def oriented_read_sequences(sequence: str) -> tuple[str, str]:
    seq = sequence.upper()
    return (seq, reverse_complement(seq))


def join_limited(values: list[str], limit: int) -> str:
    if limit <= 0:
        return ""
    return ";".join(values[:limit])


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
        "pair_thread_k": str(args.pair_thread_k),
        "min_terminal_pair_thread_support": str(args.min_terminal_pair_thread_support),
        "terminal_pair_thread_support": str(
            max((parse_int(row.get("terminal_pair_thread_support", "0")) for row in rows), default=0)
        ),
        "best_pair_thread_support": str(
            max((parse_int(row.get("best_pair_thread_support", "0")) for row in rows), default=0)
        ),
        "max_pair_thread_source_offset": str(args.max_pair_thread_source_offset),
        "max_pair_thread_target_offset": str(args.max_pair_thread_target_offset),
        "source_record": args.source_record,
        "target_record": args.target_record,
        "target_orientation": args.target_orientation,
        "walk_ks": ";".join(str(k) for k in walk_k_values(args)),
        "selected_walk_ks": ";".join(
            row.get("walk_k", "") for row in selected if row.get("walk_k", "")
        ),
        "primary_walk_k": str(args.walk_k),
        "fallback_walk_ks": ";".join(str(k) for k in args.fallback_walk_k),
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
        "selected_out": str(args.selected_out or ""),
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
