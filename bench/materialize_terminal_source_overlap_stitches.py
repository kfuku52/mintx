#!/usr/bin/env python3
"""Materialize terminal source-overlap read stitches into a replay FASTA."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

from materialize_terminal_pair_ladder_segments import (
    all_component_kmers,
    focal_pair_context,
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
    "gene_id",
    "transcripts",
    "terminal_record",
    "terminal_side",
    "source_pair_candidate_id",
    "source_pair_classification",
    "boundary_kmers",
    "focal_pair",
    "focal_anchor_read",
    "focal_mate_read",
    "mate_orientation",
    "source_overlap_bases",
    "extension_bases",
    "stitched_bases",
    "component_kmer_k",
    "component_kmers",
    "component_existing_kmers",
    "component_novel_kmers",
    "read_kmer_support_k",
    "read_kmers",
    "read_supported_kmers",
    "read_support_fraction",
    "materialized_record",
    "selection_reason",
    "stitch_sequence",
]

SUMMARY_FIELDS = [
    "label",
    "input_source_pair_rows",
    "candidate_source_pair_rows",
    "focal_pairs",
    "stitch_candidate_rows",
    "ready_rows",
    "selected_rows",
    "selected_bases",
    "dropped_source_records",
    "output_records",
    "output_bases",
    "max_source_overlap_bases",
    "max_extension_bases",
    "max_component_novel_kmers",
    "source_pair_classifications",
    "min_source_overlap_bases",
    "min_extension_bases",
    "component_kmer_k",
    "read_kmer_support_k",
    "min_read_kmer_support_fraction",
    "max_selected_component_novel_kmers",
    "drop_source_records",
    "source_pairs",
    "component_fasta",
    "left_reads",
    "right_reads",
    "out",
    "fasta_out",
    "replay_out",
]

DEFAULT_CLASSIFICATIONS = ["noncarrier_mate_candidate"]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-pairs", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument(
        "--classification",
        action="append",
        default=[],
        help=(
            "source-pair classification to allow; repeatable. Defaults to "
            "noncarrier_mate_candidate"
        ),
    )
    parser.add_argument("--label")
    parser.add_argument("--gene-id")
    parser.add_argument("--transcript")
    parser.add_argument("--terminal-record")
    parser.add_argument("--min-source-overlap-bases", type=int, default=40)
    parser.add_argument("--min-extension-bases", type=int, default=1)
    parser.add_argument("--component-kmer-k", type=int, default=25)
    parser.add_argument("--read-kmer-support-k", type=int, default=25)
    parser.add_argument("--min-read-kmer-support-fraction", type=float, default=1.0)
    parser.add_argument("--max-selected-component-novel-kmers", type=int, default=80)
    parser.add_argument(
        "--drop-source-records",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="replace stitched source records in the replay FASTA",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("--replay-out", type=Path)
    args = parser.parse_args()
    validate_args(parser, args)

    source_rows = read_tsv(args.source_pairs)
    candidate_rows = filtered_source_rows(source_rows, args)
    components = read_fasta(args.component_fasta)
    component_by_name = {record.name: record for record in components}
    component_kmers = all_component_kmers(components, args.component_kmer_k)
    pairs = read_pairs(args.left, args.right)
    pair_by_id = {pair.pair_id: pair for pair in pairs}
    read_support = read_kmer_counts(pairs, args.read_kmer_support_k)

    rows = []
    focal_pairs: set[str] = set()
    for index, row in enumerate(candidate_rows, start=1):
        out = stitch_row(
            row,
            index,
            component_by_name,
            components,
            component_kmers,
            pair_by_id,
            read_support,
            args,
        )
        if out.get("focal_pair"):
            focal_pairs.add(out["focal_pair"])
        rows.append(out)

    rows.sort(key=stitch_sort_key)
    for index, row in enumerate(rows, start=1):
        row["stitch_id"] = f"terminal_source_overlap_stitch_candidate_{index}"

    selected = selected_rows(rows, components)
    used_names = {record.name for record in components}
    for index, row in enumerate(selected, start=1):
        name = next_materialized_name(used_names, index)
        row["selected"] = "true"
        row["materialized_record"] = name
        row["selection_reason"] = (
            f"source={row['terminal_record']};"
            f"candidate={row['source_pair_candidate_id']};"
            f"mate_orientation={row['mate_orientation']};"
            f"source_overlap_bases={row['source_overlap_bases']};"
            f"extension_bases={row['extension_bases']};"
            f"read_support_fraction={row['read_support_fraction']}"
        )
        used_names.add(name)

    drops = dropped_source_records(selected, args.drop_source_records)
    replay_records = [
        record for record in components if record.name not in drops
    ] + materialized_records(selected)

    write_tsv(args.out, rows, OUTPUT_FIELDS)
    if args.fasta_out:
        write_fasta_records(args.fasta_out, materialized_records(selected))
    if args.replay_out:
        write_fasta_records(args.replay_out, replay_records)
    write_tsv(
        args.summary_out,
        [
            summary_row(
                components,
                source_rows,
                candidate_rows,
                focal_pairs,
                rows,
                selected,
                drops,
                replay_records,
                args,
            )
        ],
        SUMMARY_FIELDS,
    )
    return 0


def validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if args.min_source_overlap_bases <= 0:
        parser.error("--min-source-overlap-bases must be positive")
    if args.min_extension_bases <= 0:
        parser.error("--min-extension-bases must be positive")
    if args.component_kmer_k <= 0:
        parser.error("--component-kmer-k must be positive")
    if args.read_kmer_support_k <= 0:
        parser.error("--read-kmer-support-k must be positive")
    if not 0 <= args.min_read_kmer_support_fraction <= 1:
        parser.error("--min-read-kmer-support-fraction must be in [0, 1]")
    if args.max_selected_component_novel_kmers < 0:
        parser.error("--max-selected-component-novel-kmers must be non-negative")


def allowed_classifications(args: argparse.Namespace) -> set[str]:
    return set(args.classification or DEFAULT_CLASSIFICATIONS)


def filtered_source_rows(rows: list[dict[str, str]], args: argparse.Namespace) -> list[dict[str, str]]:
    classifications = allowed_classifications(args)
    out: list[dict[str, str]] = []
    for row in rows:
        if classifications and row.get("classification", "") not in classifications:
            continue
        if args.label and row.get("label", "") != args.label:
            continue
        if args.gene_id and row.get("gene_id", "") != args.gene_id:
            continue
        if args.transcript and row.get("transcript", "") != args.transcript:
            continue
        if args.terminal_record and row.get("terminal_record", "") != args.terminal_record:
            continue
        out.append(row)
    return out


def stitch_row(
    row: dict[str, str],
    index: int,
    component_by_name: dict[str, FastaRecord],
    components: list[FastaRecord],
    component_kmers: set[str],
    pair_by_id,
    read_support: Counter[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    source_name = row.get("terminal_record", "")
    source = component_by_name.get(source_name)
    focal = focal_pair_context(row, pair_by_id)

    base = {
        "stitch_id": f"terminal_source_overlap_stitch_candidate_{index}",
        "status": "terminal_source_overlap_stitch_candidate",
        "materialization_ready": "false",
        "selected": "false",
        "materialize_reason": "unsupported_gate",
        "label": row.get("label", ""),
        "gene_id": row.get("gene_id", ""),
        "transcripts": row.get("transcript", ""),
        "terminal_record": source_name,
        "terminal_side": row.get("terminal_side", ""),
        "source_pair_candidate_id": row.get("candidate_id", ""),
        "source_pair_classification": row.get("classification", ""),
        "boundary_kmers": row.get("boundary_kmers", ""),
        "focal_pair": "",
        "focal_anchor_read": "",
        "focal_mate_read": "",
        "mate_orientation": "",
        "source_overlap_bases": "0",
        "extension_bases": "0",
        "stitched_bases": "0",
        "component_kmer_k": str(args.component_kmer_k),
        "component_kmers": "0",
        "component_existing_kmers": "0",
        "component_novel_kmers": "0",
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "read_kmers": "0",
        "read_supported_kmers": "0",
        "read_support_fraction": "0",
        "materialized_record": "",
        "selection_reason": "",
        "stitch_sequence": "",
    }

    if source is None:
        base["materialize_reason"] = "missing_source_record"
        return base
    if focal is None:
        base["materialize_reason"] = "missing_focal_read_pair"
        return base

    focal_pair, anchor_index, mate_index = focal
    focal_mate = focal_pair.read(mate_index)
    focal_anchor = focal_pair.read(anchor_index)
    base["focal_pair"] = focal_pair.pair_id
    base["focal_anchor_read"] = focal_anchor.name
    base["focal_mate_read"] = focal_mate.name

    side = row.get("terminal_side", "")
    if side not in {"left", "right"}:
        base["materialize_reason"] = "unsupported_terminal_side"
        return base

    best = best_source_overlap(source.seq.upper(), focal_mate.seq.upper(), side, args)
    if best is None:
        base["materialize_reason"] = "no_source_overlap"
        return base

    orientation, overlap, stitch_sequence = best
    extension_bases = len(stitch_sequence) - len(source.seq)
    kmers = sequence_kmers(stitch_sequence, args.component_kmer_k)
    existing = len(kmers & component_kmers)
    novel = len(kmers) - existing
    read_kmers = sequence_kmers(stitch_sequence, args.read_kmer_support_k)
    supported = sum(1 for kmer in read_kmers if read_support.get(kmer, 0) > 0)
    support_fraction = supported / len(read_kmers) if read_kmers else 0.0

    base.update(
        {
            "mate_orientation": orientation,
            "source_overlap_bases": str(overlap),
            "extension_bases": str(extension_bases),
            "stitched_bases": str(len(stitch_sequence)),
            "component_kmers": str(len(kmers)),
            "component_existing_kmers": str(existing),
            "component_novel_kmers": str(novel),
            "read_kmers": str(len(read_kmers)),
            "read_supported_kmers": str(supported),
            "read_support_fraction": format_float(support_fraction),
            "stitch_sequence": stitch_sequence,
        }
    )

    ready = False
    reason = "unsupported_gate"
    if extension_bases < args.min_extension_bases:
        reason = "short_extension"
    elif novel <= 0:
        reason = "no_component_novel_kmers"
    elif novel > args.max_selected_component_novel_kmers:
        reason = "component_novel_kmers_too_high"
    elif support_fraction < args.min_read_kmer_support_fraction:
        reason = "read_support_fraction"
    elif sequence_present(stitch_sequence, components, exclude=source.name):
        reason = "existing_stitched_sequence"
    else:
        ready = True
        reason = "source_overlap_read_stitch"
    base["materialization_ready"] = str(ready).lower()
    base["materialize_reason"] = reason
    return base


def best_source_overlap(
    source_sequence: str,
    mate_sequence: str,
    side: str,
    args: argparse.Namespace,
) -> tuple[str, int, str] | None:
    candidates: list[tuple[str, int, str]] = []
    for orientation, oriented in [("+", mate_sequence), ("-", reverse_complement(mate_sequence))]:
        if side == "right":
            overlap = suffix_prefix_overlap(
                source_sequence,
                oriented,
                args.min_source_overlap_bases,
            )
            if overlap:
                candidates.append((orientation, overlap, source_sequence + oriented[overlap:]))
        else:
            overlap = suffix_prefix_overlap(
                oriented,
                source_sequence,
                args.min_source_overlap_bases,
            )
            if overlap:
                candidates.append((orientation, overlap, oriented + source_sequence[overlap:]))
    if not candidates:
        return None
    candidates.sort(key=lambda item: (-(len(item[2]) - len(source_sequence)), -item[1], item[0]))
    return candidates[0]


def selected_rows(
    rows: list[dict[str, str]],
    components: list[FastaRecord],
) -> list[dict[str, str]]:
    selected: list[dict[str, str]] = []
    used_sources: set[str] = set()
    used_sequences: set[str] = set()
    for row in sorted(
        [row for row in rows if row.get("materialization_ready") == "true"],
        key=stitch_sort_key,
    ):
        source = row.get("terminal_record", "")
        sequence = row.get("stitch_sequence", "")
        sequence_key = canonical_sequence(sequence)
        if source in used_sources:
            row["materialize_reason"] = "duplicate_source_record"
            continue
        if sequence_key in used_sequences:
            row["materialize_reason"] = "duplicate_stitch_sequence"
            continue
        if sequence_present(sequence, materialized_records(selected)):
            row["materialize_reason"] = "contained_in_selected_stitch"
            continue
        selected.append(row)
        used_sources.add(source)
        used_sequences.add(sequence_key)
    return selected


def stitch_sort_key(row: dict[str, str]) -> tuple[int, int, int, str, str]:
    return (
        -parse_int(row.get("extension_bases", "0")),
        -parse_int(row.get("source_overlap_bases", "0")),
        -parse_int(row.get("component_novel_kmers", "0")),
        row.get("terminal_record", ""),
        row.get("source_pair_candidate_id", ""),
    )


def summary_row(
    components: list[FastaRecord],
    source_rows: list[dict[str, str]],
    candidate_rows: list[dict[str, str]],
    focal_pairs: set[str],
    rows: list[dict[str, str]],
    selected: list[dict[str, str]],
    drops: set[str],
    replay_records: list[FastaRecord],
    args: argparse.Namespace,
) -> dict[str, str]:
    return {
        "label": args.label or join_ordered(row.get("label", "") for row in candidate_rows),
        "input_source_pair_rows": str(len(source_rows)),
        "candidate_source_pair_rows": str(len(candidate_rows)),
        "focal_pairs": str(len(focal_pairs)),
        "stitch_candidate_rows": str(len(rows)),
        "ready_rows": str(sum(row.get("materialization_ready") == "true" for row in rows)),
        "selected_rows": str(len(selected)),
        "selected_bases": str(sum(len(row.get("stitch_sequence", "")) for row in selected)),
        "dropped_source_records": str(len(drops)),
        "output_records": str(len(replay_records)),
        "output_bases": str(sum(len(record.seq) for record in replay_records)),
        "max_source_overlap_bases": str(
            max((parse_int(row.get("source_overlap_bases", "0")) for row in rows), default=0)
        ),
        "max_extension_bases": str(
            max((parse_int(row.get("extension_bases", "0")) for row in rows), default=0)
        ),
        "max_component_novel_kmers": str(
            max((parse_int(row.get("component_novel_kmers", "0")) for row in rows), default=0)
        ),
        "source_pair_classifications": ";".join(sorted(allowed_classifications(args))),
        "min_source_overlap_bases": str(args.min_source_overlap_bases),
        "min_extension_bases": str(args.min_extension_bases),
        "component_kmer_k": str(args.component_kmer_k),
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "min_read_kmer_support_fraction": format_float(args.min_read_kmer_support_fraction),
        "max_selected_component_novel_kmers": str(args.max_selected_component_novel_kmers),
        "drop_source_records": str(args.drop_source_records).lower(),
        "source_pairs": str(args.source_pairs),
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "out": str(args.out),
        "fasta_out": str(args.fasta_out or ""),
        "replay_out": str(args.replay_out or ""),
    }


def dropped_source_records(rows: list[dict[str, str]], drop: bool) -> set[str]:
    if not drop:
        return set()
    return {row.get("terminal_record", "") for row in rows if row.get("terminal_record", "")}


def materialized_records(rows: list[dict[str, str]]) -> list[FastaRecord]:
    return [
        FastaRecord(
            header=(
                f"{row['materialized_record']}"
                f" source={row['terminal_record']}"
                f" candidate={row['source_pair_candidate_id']}"
                f" classification={row['source_pair_classification']}"
                f" focal_pair={row['focal_pair']}"
                f" mate_orientation={row['mate_orientation']}"
                f" source_overlap_bases={row['source_overlap_bases']}"
                f" extension_bases={row['extension_bases']}"
                f" len={len(row['stitch_sequence'])}"
                f" materialized_terminal_source_overlap_stitch=true"
            ),
            seq=row["stitch_sequence"],
        )
        for row in rows
    ]


def next_materialized_name(used: set[str], start_index: int) -> str:
    index = start_index
    while True:
        name = f"terminal_source_overlap_stitch_{index}"
        if name not in used:
            return name
        index += 1


def sequence_present(
    sequence: str,
    records: list[FastaRecord],
    exclude: str = "",
) -> bool:
    seq = sequence.upper()
    rc = reverse_complement(seq)
    for record in records:
        if exclude and record.name == exclude:
            continue
        target = record.seq.upper()
        if seq in target or rc in target:
            return True
    return False


def canonical_sequence(sequence: str) -> str:
    seq = sequence.upper()
    rc = reverse_complement(seq)
    return seq if seq <= rc else rc


def join_ordered(values) -> str:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        for part in str(value).split(";"):
            if part and part not in seen:
                seen.add(part)
                out.append(part)
    return ";".join(out)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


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


if __name__ == "__main__":
    raise SystemExit(main())
