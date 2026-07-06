#!/usr/bin/env python3
"""Materialize exact terminal-overlap stitches between existing records."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

from materialize_terminal_pair_ladder_segments import (
    all_component_kmers,
    format_float,
    read_fasta,
    read_kmer_counts,
    read_pairs,
    reverse_complement,
    sequence_kmers,
    suffix_prefix_overlap,
)
from probe_partial_terminal_walk_extensions import FastaRecord


OUTPUT_FIELDS = [
    "stitch_id",
    "status",
    "materialization_ready",
    "selected",
    "materialize_reason",
    "label",
    "source_records",
    "source_count",
    "edge_count",
    "overlap_profile",
    "added_profile",
    "pair_thread_support_profile",
    "min_pair_thread_support",
    "pair_thread_pairs",
    "total_added_bases",
    "stitched_bases",
    "component_kmer_k",
    "component_kmers",
    "component_existing_kmers",
    "component_novel_kmers",
    "read_kmer_support_k",
    "read_kmers",
    "read_supported_kmers",
    "read_support_fraction",
    "source_target_records",
    "source_terminal_sides",
    "materialized_record",
    "selection_reason",
    "stitch_sequence",
]

SUMMARY_FIELDS = [
    "label",
    "input_records",
    "input_bases",
    "ready_edge_rows",
    "stitch_candidate_rows",
    "ready_rows",
    "selected_rows",
    "selected_bases",
    "selected_added_bases",
    "dropped_source_records",
    "selected_source_records_dropped",
    "contained_source_records_dropped",
    "contained_source_record_bases_dropped",
    "selected_stitches_with_inherited_targets",
    "selected_inherited_target_records",
    "preserved_source_records",
    "output_records",
    "output_bases",
    "max_overlap_bases",
    "max_stitched_bases",
    "max_pair_thread_support",
    "max_component_novel_kmers",
    "min_overlap_bases",
    "min_added_bases",
    "max_path_records",
    "thread_k",
    "thread_window_bases",
    "min_pair_thread_support",
    "component_kmer_k",
    "read_kmer_support_k",
    "min_read_kmer_support_fraction",
    "max_selected_component_novel_kmers",
    "max_selected_stitches",
    "drop_source_records",
    "drop_contained_source_records",
    "preserve_source_records",
    "component_fasta",
    "left_reads",
    "right_reads",
    "out",
    "selected_out",
    "fasta_out",
    "drop_list_out",
    "replay_out",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--label", default="")
    parser.add_argument("--min-overlap-bases", type=int, default=25)
    parser.add_argument("--min-added-bases", type=int, default=20)
    parser.add_argument("--max-path-records", type=int, default=2)
    parser.add_argument("--thread-k", type=int, default=25)
    parser.add_argument("--thread-window-bases", type=int, default=120)
    parser.add_argument("--min-pair-thread-support", type=int, default=1)
    parser.add_argument("--component-kmer-k", type=int, default=31)
    parser.add_argument("--read-kmer-support-k", type=int, default=31)
    parser.add_argument("--min-read-kmer-support-fraction", type=float, default=1.0)
    parser.add_argument("--max-selected-component-novel-kmers", type=int, default=200)
    parser.add_argument(
        "--max-selected-stitches",
        type=int,
        default=0,
        help="maximum selected stitches; 0 keeps every non-redundant ready stitch",
    )
    parser.add_argument(
        "--drop-source-records",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="replace source records in the replay FASTA with selected stitches",
    )
    parser.add_argument(
        "--drop-contained-source-records",
        action=argparse.BooleanOptionalAction,
        default=False,
        help=(
            "also drop non-source component records whose sequence is fully "
            "contained in a selected stitch"
        ),
    )
    parser.add_argument(
        "--preserve-source-record",
        action="append",
        default=[],
        help=(
            "when replay drops are enabled, keep this component record in the "
            "replay FASTA; may be repeated"
        ),
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--selected-out", type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("--drop-list-out", type=Path)
    parser.add_argument("--replay-out", type=Path)
    args = parser.parse_args()
    validate_args(parser, args)

    components = read_fasta(args.component_fasta)
    pairs = read_pairs(args.left, args.right)
    component_kmers = all_component_kmers(components, args.component_kmer_k)
    read_support = read_kmer_counts(pairs, args.read_kmer_support_k)
    pair_index = pair_kmer_index(pairs, args.thread_k)

    edges = ready_edges(components, component_kmers, read_support, pair_index, args)
    rows = candidate_stitches(components, edges, component_kmers, read_support, args)
    rows.sort(key=stitch_sort_key)
    for index, row in enumerate(rows, start=1):
        row["stitch_id"] = f"terminal_overlap_stitch_candidate_{index}"

    selected = selected_rows(rows, components, args)
    used_names = {record.name for record in components}
    for index, row in enumerate(selected, start=1):
        name = next_materialized_name(used_names, index)
        row["selected"] = "true"
        row["materialized_record"] = name
        row["selection_reason"] = (
            f"source_records={row['source_records']};"
            f"overlap_profile={row['overlap_profile']};"
            f"pair_thread_support_profile={row['pair_thread_support_profile']};"
            f"read_support_fraction={row['read_support_fraction']}"
        )
        used_names.add(name)

    drops = dropped_source_records(selected, components, args)
    replay_records = [
        record for record in components if record.name not in drops
    ] + materialized_records(selected)

    write_tsv(args.out, rows, OUTPUT_FIELDS)
    if args.selected_out:
        write_tsv(args.selected_out, selected, OUTPUT_FIELDS)
    if args.fasta_out:
        write_fasta_records(args.fasta_out, materialized_records(selected))
    if args.drop_list_out:
        write_drop_list(args.drop_list_out, drops)
    if args.replay_out:
        write_fasta_records(args.replay_out, replay_records)
    write_tsv(
        args.summary_out,
        [summary_row(components, edges, rows, selected, drops, replay_records, args)],
        SUMMARY_FIELDS,
    )
    return 0


def validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if args.min_overlap_bases <= 0:
        parser.error("--min-overlap-bases must be positive")
    if args.min_added_bases <= 0:
        parser.error("--min-added-bases must be positive")
    if args.max_path_records < 2:
        parser.error("--max-path-records must be at least 2")
    if args.thread_k <= 0:
        parser.error("--thread-k must be positive")
    if args.thread_window_bases <= 0:
        parser.error("--thread-window-bases must be positive")
    if args.min_pair_thread_support < 0:
        parser.error("--min-pair-thread-support must be non-negative")
    if args.component_kmer_k <= 0:
        parser.error("--component-kmer-k must be positive")
    if args.read_kmer_support_k <= 0:
        parser.error("--read-kmer-support-k must be positive")
    if not 0 <= args.min_read_kmer_support_fraction <= 1:
        parser.error("--min-read-kmer-support-fraction must be in [0, 1]")
    if args.max_selected_component_novel_kmers < 0:
        parser.error("--max-selected-component-novel-kmers must be non-negative")
    if args.max_selected_stitches < 0:
        parser.error("--max-selected-stitches must be non-negative")


def pair_kmer_index(pairs, k: int) -> dict[str, set[str]]:
    index: dict[str, set[str]] = {}
    for pair in pairs:
        kmers = set()
        for read in (pair.left, pair.right):
            kmers.update(sequence_kmers(read.seq, k))
        for kmer in kmers:
            index.setdefault(kmer, set()).add(pair.pair_id)
    return index


def ready_edges(
    records: list[FastaRecord],
    component_kmers: set[str],
    read_support: Counter[str],
    pair_index: dict[str, set[str]],
    args: argparse.Namespace,
) -> list[dict[str, object]]:
    edges: list[dict[str, object]] = []
    for left in records:
        left_seq = left.seq.upper()
        for right in records:
            if left.name == right.name:
                continue
            right_seq = right.seq.upper()
            overlap = suffix_prefix_overlap(left_seq, right_seq, args.min_overlap_bases)
            if not overlap:
                continue
            added = len(right_seq) - overlap
            if added < args.min_added_bases:
                continue
            stitched = left_seq + right_seq[overlap:]
            thread_pairs = edge_thread_pairs(left_seq, right_seq, overlap, pair_index, args)
            if len(thread_pairs) < args.min_pair_thread_support:
                continue
            metrics = stitch_metrics(stitched, component_kmers, read_support, args)
            if metrics["component_novel_kmers"] > args.max_selected_component_novel_kmers:
                continue
            if metrics["read_support_fraction"] < args.min_read_kmer_support_fraction:
                continue
            edges.append(
                {
                    "left": left.name,
                    "right": right.name,
                    "overlap": overlap,
                    "added": added,
                    "thread_pairs": thread_pairs,
                    "thread_support": len(thread_pairs),
                }
            )
    edges.sort(key=edge_sort_key)
    return edges


def edge_thread_pairs(
    left_seq: str,
    right_seq: str,
    overlap: int,
    pair_index: dict[str, set[str]],
    args: argparse.Namespace,
) -> set[str]:
    left_context = left_seq[: max(0, len(left_seq) - overlap)][-args.thread_window_bases :]
    right_context = right_seq[overlap : overlap + args.thread_window_bases]
    left_pairs = pair_ids_for(left_context, pair_index, args.thread_k)
    right_pairs = pair_ids_for(right_context, pair_index, args.thread_k)
    return left_pairs & right_pairs


def pair_ids_for(sequence: str, pair_index: dict[str, set[str]], k: int) -> set[str]:
    pair_ids: set[str] = set()
    for kmer in sequence_kmers(sequence, k):
        pair_ids.update(pair_index.get(kmer, set()))
    return pair_ids


def candidate_stitches(
    records: list[FastaRecord],
    edges: list[dict[str, object]],
    component_kmers: set[str],
    read_support: Counter[str],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    by_name = {record.name: record for record in records}
    outgoing: dict[str, list[dict[str, object]]] = {}
    for edge in edges:
        outgoing.setdefault(str(edge["left"]), []).append(edge)
    for rows in outgoing.values():
        rows.sort(key=edge_sort_key)

    rows: list[dict[str, str]] = []
    if args.max_path_records == 2:
        for edge in edges:
            left = by_name[str(edge["left"])]
            right = by_name[str(edge["right"])]
            seq = left.seq.upper() + right.seq.upper()[int(edge["overlap"]) :]
            rows.append(
                stitch_row(
                    [left.name, right.name],
                    [edge],
                    seq,
                    by_name,
                    component_kmers,
                    read_support,
                    args,
                )
            )
        return rows

    for start in records:
        names = [start.name]
        path_edges: list[dict[str, object]] = []
        sequence = start.seq.upper()
        current = start.name
        while len(names) < args.max_path_records:
            edge = best_next_edge(outgoing.get(current, []), set(names))
            if edge is None:
                break
            right = by_name[str(edge["right"])]
            sequence += right.seq.upper()[int(edge["overlap"]) :]
            names.append(right.name)
            path_edges.append(edge)
            current = right.name
        if path_edges:
            rows.append(
                stitch_row(
                    names,
                    path_edges,
                    sequence,
                    by_name,
                    component_kmers,
                    read_support,
                    args,
                )
            )
    return rows


def best_next_edge(
    edges: list[dict[str, object]],
    used_names: set[str],
) -> dict[str, object] | None:
    for edge in edges:
        if str(edge["right"]) not in used_names:
            return edge
    return None


def stitch_row(
    names: list[str],
    edges: list[dict[str, object]],
    sequence: str,
    by_name: dict[str, FastaRecord],
    component_kmers: set[str],
    read_support: Counter[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    metrics = stitch_metrics(sequence, component_kmers, read_support, args)
    ready = (
        metrics["component_novel_kmers"] <= args.max_selected_component_novel_kmers
        and metrics["read_support_fraction"] >= args.min_read_kmer_support_fraction
    )
    min_support = min(int(edge["thread_support"]) for edge in edges)
    pairs = join_ordered(
        pair
        for edge in edges
        for pair in sorted(edge["thread_pairs"])
    )
    return {
        "stitch_id": "",
        "status": "terminal_overlap_stitch_candidate",
        "materialization_ready": str(ready).lower(),
        "selected": "false",
        "materialize_reason": "terminal_overlap_path_stitch" if ready else "unsupported_gate",
        "label": args.label,
        "source_records": ";".join(names),
        "source_count": str(len(names)),
        "edge_count": str(len(edges)),
        "overlap_profile": ";".join(str(edge["overlap"]) for edge in edges),
        "added_profile": ";".join(str(edge["added"]) for edge in edges),
        "pair_thread_support_profile": ";".join(str(edge["thread_support"]) for edge in edges),
        "min_pair_thread_support": str(min_support),
        "pair_thread_pairs": pairs,
        "total_added_bases": str(sum(int(edge["added"]) for edge in edges)),
        "stitched_bases": str(len(sequence)),
        "component_kmer_k": str(args.component_kmer_k),
        "component_kmers": str(metrics["component_kmers"]),
        "component_existing_kmers": str(metrics["component_existing_kmers"]),
        "component_novel_kmers": str(metrics["component_novel_kmers"]),
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "read_kmers": str(metrics["read_kmers"]),
        "read_supported_kmers": str(metrics["read_supported_kmers"]),
        "read_support_fraction": format_float(metrics["read_support_fraction"]),
        "source_target_records": ";".join(
            shared_source_metadata_values(names, by_name, ("transcript", "transcripts"))
        ),
        "source_terminal_sides": ";".join(
            shared_source_metadata_values(names, by_name, ("side", "terminal_side"))
        ),
        "materialized_record": "",
        "selection_reason": "",
        "stitch_sequence": sequence,
    }


def stitch_metrics(
    sequence: str,
    component_kmers: set[str],
    read_support: Counter[str],
    args: argparse.Namespace,
) -> dict[str, float | int]:
    kmers = sequence_kmers(sequence, args.component_kmer_k)
    existing = len(kmers & component_kmers)
    read_kmers = sequence_kmers(sequence, args.read_kmer_support_k)
    supported = sum(1 for kmer in read_kmers if read_support.get(kmer, 0) > 0)
    support_fraction = supported / len(read_kmers) if read_kmers else 0.0
    return {
        "component_kmers": len(kmers),
        "component_existing_kmers": existing,
        "component_novel_kmers": len(kmers) - existing,
        "read_kmers": len(read_kmers),
        "read_supported_kmers": supported,
        "read_support_fraction": support_fraction,
    }


def selected_rows(
    rows: list[dict[str, str]],
    records: list[FastaRecord],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    selected: list[dict[str, str]] = []
    selected_sequences: set[str] = set()
    dropped_sources: set[str] = set()
    for row in [row for row in rows if row.get("materialization_ready") == "true"]:
        names = set(split_values(row.get("source_records", "")))
        sequence = row.get("stitch_sequence", "")
        key = canonical_sequence(sequence)
        if args.drop_source_records and names & dropped_sources:
            row["materialize_reason"] = "source_record_already_selected"
            continue
        if key in selected_sequences:
            row["materialize_reason"] = "duplicate_stitch_sequence"
            continue
        if sequence_present(sequence, records, exclude=names):
            row["materialize_reason"] = "existing_stitched_sequence"
            continue
        if sequence_present(sequence, materialized_records(selected)):
            row["materialize_reason"] = "contained_in_selected_stitch"
            continue
        selected.append(row)
        selected_sequences.add(key)
        dropped_sources.update(names)
        if args.max_selected_stitches and len(selected) >= args.max_selected_stitches:
            break
    return selected


def stitch_sort_key(row: dict[str, str]) -> tuple[int, int, int, int, str]:
    return (
        -parse_int(row.get("stitched_bases", "0")),
        -parse_int(row.get("source_count", "0")),
        -parse_int(row.get("min_pair_thread_support", "0")),
        -parse_int(row.get("total_added_bases", "0")),
        row.get("source_records", ""),
    )


def edge_sort_key(edge: dict[str, object]) -> tuple[int, int, int, str, str]:
    return (
        -int(edge["thread_support"]),
        -int(edge["added"]),
        -int(edge["overlap"]),
        str(edge["left"]),
        str(edge["right"]),
    )


def summary_row(
    components: list[FastaRecord],
    edges: list[dict[str, object]],
    rows: list[dict[str, str]],
    selected: list[dict[str, str]],
    drops: set[str],
    replay_records: list[FastaRecord],
    args: argparse.Namespace,
) -> dict[str, str]:
    selected_source_drops = selected_source_records_dropped(selected, args)
    contained_source_drops = contained_source_records_dropped(selected, components, args)
    by_name = {record.name: record for record in components}
    inherited_targets = sorted(
        {
            target
            for row in selected
            for target in split_values(row.get("source_target_records", ""))
        }
    )
    return {
        "label": args.label,
        "input_records": str(len(components)),
        "input_bases": str(sum(len(record.seq) for record in components)),
        "ready_edge_rows": str(len(edges)),
        "stitch_candidate_rows": str(len(rows)),
        "ready_rows": str(sum(row.get("materialization_ready") == "true" for row in rows)),
        "selected_rows": str(len(selected)),
        "selected_bases": str(sum(len(row.get("stitch_sequence", "")) for row in selected)),
        "selected_added_bases": str(sum(parse_int(row.get("total_added_bases", "0")) for row in selected)),
        "dropped_source_records": str(len(drops)),
        "selected_source_records_dropped": str(len(selected_source_drops)),
        "contained_source_records_dropped": str(len(contained_source_drops)),
        "contained_source_record_bases_dropped": str(
            sum(len(by_name[name].seq) for name in contained_source_drops if name in by_name)
        ),
        "selected_stitches_with_inherited_targets": str(
            sum(bool(row.get("source_target_records", "")) for row in selected)
        ),
        "selected_inherited_target_records": ";".join(inherited_targets),
        "preserved_source_records": str(len(selected_preserved_source_records(selected, args))),
        "output_records": str(len(replay_records)),
        "output_bases": str(sum(len(record.seq) for record in replay_records)),
        "max_overlap_bases": str(max((int(edge["overlap"]) for edge in edges), default=0)),
        "max_stitched_bases": str(max((parse_int(row.get("stitched_bases", "0")) for row in rows), default=0)),
        "max_pair_thread_support": str(max((int(edge["thread_support"]) for edge in edges), default=0)),
        "max_component_novel_kmers": str(
            max((parse_int(row.get("component_novel_kmers", "0")) for row in rows), default=0)
        ),
        "min_overlap_bases": str(args.min_overlap_bases),
        "min_added_bases": str(args.min_added_bases),
        "max_path_records": str(args.max_path_records),
        "thread_k": str(args.thread_k),
        "thread_window_bases": str(args.thread_window_bases),
        "min_pair_thread_support": str(args.min_pair_thread_support),
        "component_kmer_k": str(args.component_kmer_k),
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "min_read_kmer_support_fraction": format_float(args.min_read_kmer_support_fraction),
        "max_selected_component_novel_kmers": str(args.max_selected_component_novel_kmers),
        "max_selected_stitches": str(args.max_selected_stitches),
        "drop_source_records": str(args.drop_source_records).lower(),
        "drop_contained_source_records": str(args.drop_contained_source_records).lower(),
        "preserve_source_records": ";".join(sorted(set(args.preserve_source_record))),
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "out": str(args.out),
        "selected_out": str(args.selected_out or ""),
        "fasta_out": str(args.fasta_out or ""),
        "drop_list_out": str(args.drop_list_out or ""),
        "replay_out": str(args.replay_out or ""),
    }


def selected_preserved_source_records(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> set[str]:
    preserved = set(args.preserve_source_record)
    return {
        name
        for row in rows
        for name in split_values(row.get("source_records", ""))
        if name in preserved
    }


def selected_source_records_dropped(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> set[str]:
    if not args.drop_source_records:
        return set()
    preserved = set(args.preserve_source_record)
    return {
        name
        for row in rows
        for name in split_values(row.get("source_records", ""))
        if name not in preserved
    }


def contained_source_records_dropped(
    rows: list[dict[str, str]],
    components: list[FastaRecord],
    args: argparse.Namespace,
) -> set[str]:
    if not args.drop_contained_source_records:
        return set()
    preserved = set(args.preserve_source_record)
    selected_sources = {
        name
        for row in rows
        for name in split_values(row.get("source_records", ""))
    }
    selected_sequences = [row.get("stitch_sequence", "").upper() for row in rows]
    selected_reverse_complements = [reverse_complement(seq) for seq in selected_sequences]
    drops: set[str] = set()
    for record in components:
        if record.name in preserved or record.name in selected_sources:
            continue
        seq = record.seq.upper()
        if not seq:
            continue
        if any(seq in selected for selected in selected_sequences):
            drops.add(record.name)
            continue
        if any(seq in selected for selected in selected_reverse_complements):
            drops.add(record.name)
    return drops


def dropped_source_records(
    rows: list[dict[str, str]],
    components: list[FastaRecord],
    args: argparse.Namespace,
) -> set[str]:
    return selected_source_records_dropped(rows, args) | contained_source_records_dropped(
        rows,
        components,
        args,
    )


def materialized_records(rows: list[dict[str, str]]) -> list[FastaRecord]:
    out: list[FastaRecord] = []
    for row in rows:
        name = row.get("materialized_record", "")
        if not name:
            name = row.get("stitch_id", "terminal_overlap_stitch")
        inherited_metadata = inherited_source_metadata_header(row)
        out.append(
            FastaRecord(
                header=(
                    f"{name}"
                    f" sources={row.get('source_records', '')}"
                    f"{inherited_metadata}"
                    f" overlap_profile={row.get('overlap_profile', '')}"
                    f" pair_thread_support_profile={row.get('pair_thread_support_profile', '')}"
                    f" len={len(row.get('stitch_sequence', ''))}"
                    f" materialized_terminal_overlap_stitch=true"
                ),
                seq=row.get("stitch_sequence", ""),
            )
        )
    return out


def inherited_source_metadata_header(row: dict[str, str]) -> str:
    fields: list[str] = []
    targets = row.get("source_target_records", "")
    if targets:
        fields.append(f"transcripts={sanitize_metadata_value(targets)}")
    terminal_sides = row.get("source_terminal_sides", "")
    if terminal_sides:
        fields.append(f"terminal_side={sanitize_metadata_value(terminal_sides)}")
    return (" " + " ".join(fields)) if fields else ""


def shared_source_metadata_values(
    names: list[str],
    by_name: dict[str, FastaRecord],
    fields: tuple[str, ...],
) -> list[str]:
    shared: set[str] | None = None
    for name in names:
        record = by_name.get(name)
        if record is None:
            return []
        values = set()
        metadata = fasta_header_metadata(record.header)
        for field in fields:
            values.update(split_values(metadata.get(field, "")))
        values = {
            value
            for value in values
            if value and value.lower() not in {"unknown", "none"}
        }
        if not values:
            return []
        shared = values if shared is None else shared & values
        if not shared:
            return []
    return sorted(shared or set())


def fasta_header_metadata(header: str) -> dict[str, str]:
    metadata: dict[str, str] = {}
    for token in header.split()[1:]:
        if "=" not in token:
            continue
        key, value = token.split("=", 1)
        if key:
            metadata[key] = value
    return metadata


def sanitize_metadata_value(value: str) -> str:
    return value.replace(" ", "_")


def sequence_present(
    sequence: str,
    records: list[FastaRecord],
    exclude: set[str] | None = None,
) -> bool:
    excluded = exclude or set()
    seq = sequence.upper()
    rc = reverse_complement(seq)
    for record in records:
        if record.name in excluded:
            continue
        target = record.seq.upper()
        if seq in target or rc in target:
            return True
    return False


def canonical_sequence(sequence: str) -> str:
    seq = sequence.upper()
    rc = reverse_complement(seq)
    return seq if seq <= rc else rc


def next_materialized_name(used: set[str], start_index: int) -> str:
    index = start_index
    while True:
        name = f"terminal_overlap_stitch_{index}"
        if name not in used:
            return name
        index += 1


def split_values(raw: str) -> list[str]:
    return [part for part in raw.split(";") if part]


def join_ordered(values) -> str:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        for part in str(value).split(";"):
            if part and part not in seen:
                seen.add(part)
                out.append(part)
    return ";".join(out)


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


def write_drop_list(path: Path, drops: set[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for name in sorted(drops):
            handle.write(name + "\n")


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
