#!/usr/bin/env python3
"""Stitch read-chain-supported pair-gap segments onto their source records."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

from probe_partial_terminal_walk_extensions import (
    FastaRecord,
    read_fasta,
    reverse_complement,
    write_tsv,
)


STITCH_FIELDS = [
    "stitch_id",
    "materialization_ready",
    "selected",
    "materialize_status",
    "materialize_reason",
    "segment_id",
    "candidate_id",
    "label",
    "gene_id",
    "transcript",
    "source_record",
    "source_component_record",
    "source_resolution",
    "source_overlap_rescue_candidates",
    "source_bases",
    "segment_bases",
    "overlap_bases",
    "extension_bases",
    "stitched_bases",
    "stitch_sequence",
    "read_chain_pair_count",
    "read_support_fraction",
    "materialized_record",
    "selection_reason",
]

SUMMARY_FIELDS = [
    "input_records",
    "input_bases",
    "segment_rows",
    "ready_stitch_rows",
    "selected_stitch_rows",
    "materialized_records",
    "materialized_bases",
    "dropped_source_records",
    "output_records",
    "output_bases",
    "materialize_reason_counts",
    "min_overlap_bases",
    "min_extension_bases",
    "source_rescue_mode",
    "source_rescue_min_overlap_bases",
    "drop_source_records",
    "component_fasta",
    "segments",
    "stitches_out",
    "selected_out",
    "fasta_out",
    "drop_list_out",
    "out",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--segments", required=True, type=Path)
    parser.add_argument("--label")
    parser.add_argument("--gene-id")
    parser.add_argument("--transcript")
    parser.add_argument("--min-overlap-bases", type=int, default=40)
    parser.add_argument("--min-extension-bases", type=int, default=1)
    parser.add_argument(
        "--source-rescue-mode",
        choices=["off", "unique-best", "all-best", "all"],
        default="off",
        help=(
            "when the original source record is absent, optionally rescue "
            "stitches by suffix-prefix overlap onto current component records"
        ),
    )
    parser.add_argument(
        "--source-rescue-min-overlap-bases",
        type=int,
        default=0,
        help=(
            "minimum suffix-prefix overlap for source rescue; 0 reuses "
            "--min-overlap-bases"
        ),
    )
    parser.add_argument(
        "--drop-source-records",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="replace stitched source records in the replay FASTA",
    )
    parser.add_argument("--stitches-out", required=True, type=Path)
    parser.add_argument("--selected-out", type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("--drop-list-out", type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()

    validate_args(parser, args)

    component_records = read_fasta(args.component_fasta)
    segment_rows = filtered_rows(read_tsv(args.segments), args)
    rows = []
    next_index = 1
    for segment in segment_rows:
        for row in stitch_rows(segment, component_records, args):
            row["stitch_id"] = f"pair_gap_read_chain_stitch_candidate_{next_index}"
            next_index += 1
            rows.append(row)
    selected = select_stitches(rows)
    materialized = materialized_records(selected)
    drops = dropped_source_records(selected, args.drop_source_records)
    replay_records = [
        record for record in component_records if record.name not in drops
    ] + materialized

    write_tsv(args.stitches_out, rows, STITCH_FIELDS)
    if args.selected_out:
        write_tsv(args.selected_out, selected, STITCH_FIELDS)
    if args.fasta_out:
        write_fasta_records(args.fasta_out, materialized)
    if args.drop_list_out:
        write_drop_list(args.drop_list_out, drops)
    write_fasta_records(args.out, replay_records)
    write_tsv(
        args.summary_out,
        [
            summary_row(
                component_records,
                segment_rows,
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
    if args.min_overlap_bases <= 0:
        parser.error("--min-overlap-bases must be positive")
    if args.min_extension_bases <= 0:
        parser.error("--min-extension-bases must be positive")
    if args.source_rescue_min_overlap_bases < 0:
        parser.error("--source-rescue-min-overlap-bases must be non-negative")


def filtered_rows(rows: list[dict[str, str]], args: argparse.Namespace) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for row in rows:
        if args.label and row.get("label", "") != args.label:
            continue
        if args.gene_id and row.get("gene_id", "") != args.gene_id:
            continue
        if args.transcript and row.get("transcript", "") != args.transcript:
            continue
        out.append(row)
    return out


def stitch_rows(
    segment: dict[str, str],
    component_records: list[FastaRecord],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    segment_sequence = segment.get("segment_sequence", "").upper()
    source_name = segment.get("terminal_record", "")
    source = find_component_record(component_records, source_name)
    if source is not None or args.source_rescue_mode == "off":
        return [
            stitch_row(
                segment,
                source,
                source_resolution="exact" if source is not None else "missing",
                source_overlap_rescue_candidates="",
                component_records=component_records,
                args=args,
            )
        ]

    if segment.get("materialization_ready") != "true" or segment.get("selected") != "true":
        return [
            stitch_row(
                segment,
                None,
                source_resolution="missing",
                source_overlap_rescue_candidates="",
                component_records=component_records,
                args=args,
            )
        ]
    if not segment_sequence:
        return [
            stitch_row(
                segment,
                None,
                source_resolution="missing",
                source_overlap_rescue_candidates="",
                component_records=component_records,
                args=args,
            )
        ]

    candidates = source_overlap_rescue_candidates(segment_sequence, component_records, args)
    formatted = format_source_rescue_candidates(candidates)
    if not candidates:
        return [
            stitch_row(
                segment,
                None,
                source_resolution="no_overlap_rescue",
                source_overlap_rescue_candidates=formatted,
                component_records=component_records,
                args=args,
            )
        ]

    best_overlap = candidates[0][0]
    best = [item for item in candidates if item[0] == best_overlap]
    if args.source_rescue_mode == "unique-best" and len(best) != 1:
        return [
            stitch_row(
                segment,
                None,
                source_resolution="ambiguous_overlap_rescue",
                source_overlap_rescue_candidates=formatted,
                component_records=component_records,
                args=args,
            )
        ]
    selected_candidates = {
        "unique-best": best[:1],
        "all-best": best,
        "all": candidates,
    }[args.source_rescue_mode]
    return [
        stitch_row(
            segment,
            record,
            source_resolution="overlap_rescue",
            source_overlap_rescue_candidates=formatted,
            component_records=component_records,
            args=args,
        )
        for _overlap, _extension_bases, record in selected_candidates
    ]


def stitch_row(
    segment: dict[str, str],
    source: FastaRecord | None,
    source_resolution: str,
    source_overlap_rescue_candidates: str,
    component_records: list[FastaRecord],
    args: argparse.Namespace,
) -> dict[str, str]:
    source_name = segment.get("terminal_record", "")
    segment_sequence = segment.get("segment_sequence", "").upper()
    ready = False
    reason = "unsupported_gate"
    overlap = 0
    extension_bases = 0
    stitch_sequence = ""

    if segment.get("materialization_ready") != "true":
        reason = "segment_not_ready"
    elif segment.get("selected") != "true":
        reason = "segment_not_selected"
    elif not source_name:
        reason = "missing_source_record_name"
    elif source is None:
        if source_resolution == "no_overlap_rescue":
            reason = "no_source_overlap_rescue"
        elif source_resolution == "ambiguous_overlap_rescue":
            reason = "ambiguous_source_overlap_rescue"
        else:
            reason = "missing_source_record"
    elif not segment_sequence:
        reason = "missing_segment_sequence"
    else:
        overlap = suffix_prefix_overlap(source.seq.upper(), segment_sequence)
        extension_bases = max(0, len(segment_sequence) - overlap)
        stitch_sequence = source.seq.upper() + segment_sequence[overlap:]
        if overlap < args.min_overlap_bases:
            reason = "short_suffix_prefix_overlap"
            stitch_sequence = ""
        elif extension_bases < args.min_extension_bases:
            reason = "short_extension"
            stitch_sequence = ""
        elif sequence_present(stitch_sequence, component_records, exclude=source.name):
            reason = "existing_stitched_sequence"
            stitch_sequence = ""
        else:
            ready = True
            reason = "source_suffix_segment_prefix_stitch"

    source_component = source.name if source is not None else ""
    source_bases = len(source.seq) if source is not None else 0
    return {
        "stitch_id": "",
        "materialization_ready": str(ready).lower(),
        "selected": "false",
        "materialize_status": "pending" if ready else "skipped",
        "materialize_reason": reason,
        "segment_id": segment.get("segment_id", ""),
        "candidate_id": segment.get("candidate_id", ""),
        "label": segment.get("label", ""),
        "gene_id": segment.get("gene_id", ""),
        "transcript": segment.get("transcript", ""),
        "source_record": source_name,
        "source_component_record": source_component,
        "source_resolution": source_resolution,
        "source_overlap_rescue_candidates": source_overlap_rescue_candidates,
        "source_bases": str(source_bases),
        "segment_bases": str(len(segment_sequence)),
        "overlap_bases": str(overlap),
        "extension_bases": str(extension_bases),
        "stitched_bases": str(len(stitch_sequence)),
        "stitch_sequence": stitch_sequence,
        "read_chain_pair_count": segment.get("read_chain_pair_count", ""),
        "read_support_fraction": segment.get("read_support_fraction", ""),
        "materialized_record": "",
        "selection_reason": "",
    }


def select_stitches(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    selected: list[dict[str, str]] = []
    used_sources: set[str] = set()
    used_sequences: set[str] = set()
    for row in sorted(
        [row for row in rows if row.get("materialization_ready") == "true"],
        key=selection_sort_key,
    ):
        source = row.get("source_component_record", "")
        sequence_key = canonical_sequence(row.get("stitch_sequence", ""))
        if source in used_sources:
            row["materialize_status"] = "skipped"
            row["materialize_reason"] = "duplicate_source_record"
            continue
        if sequence_key in used_sequences:
            row["materialize_status"] = "skipped"
            row["materialize_reason"] = "duplicate_stitch_sequence"
            continue
        row["selected"] = "true"
        row["materialize_status"] = "appended"
        row["materialized_record"] = f"pair_gap_read_chain_stitch_{len(selected) + 1}"
        row["selection_reason"] = (
            f"source={source};segment={row['segment_id']};"
            f"overlap_bases={row['overlap_bases']};"
            f"extension_bases={row['extension_bases']};"
            f"pairs={row['read_chain_pair_count']};"
            f"read_support_fraction={row['read_support_fraction']}"
        )
        selected.append(row)
        used_sources.add(source)
        used_sequences.add(sequence_key)
    return selected


def selection_sort_key(row: dict[str, str]) -> tuple[int, int, int, str, str]:
    return (
        -parse_int(row.get("read_chain_pair_count", "0")),
        -parse_int(row.get("overlap_bases", "0")),
        -parse_int(row.get("extension_bases", "0")),
        row.get("gene_id", ""),
        row.get("segment_id", ""),
    )


def materialized_records(rows: list[dict[str, str]]) -> list[FastaRecord]:
    out: list[FastaRecord] = []
    for row in rows:
        header = (
            f"{row['materialized_record']} len={row['stitched_bases']}"
            f" materialized_pair_gap_read_chain_stitch=true"
            f" label={row['label']}"
            f" gene_id={row['gene_id']}"
            f" transcript={row['transcript']}"
            f" source_record={row['source_component_record']}"
            f" segment_id={row['segment_id']}"
            f" overlap_bases={row['overlap_bases']}"
            f" extension_bases={row['extension_bases']}"
            f" pairs={row['read_chain_pair_count']}"
        )
        out.append(FastaRecord(header, row["stitch_sequence"]))
    return out


def dropped_source_records(rows: list[dict[str, str]], drop_source_records: bool) -> set[str]:
    if not drop_source_records:
        return set()
    return {row.get("source_component_record", "") for row in rows if row.get("source_component_record", "")}


def summary_row(
    component_records: list[FastaRecord],
    segment_rows: list[dict[str, str]],
    rows: list[dict[str, str]],
    selected: list[dict[str, str]],
    drops: set[str],
    replay_records: list[FastaRecord],
    args: argparse.Namespace,
) -> dict[str, str]:
    return {
        "input_records": str(len(component_records)),
        "input_bases": str(sum(len(record.seq) for record in component_records)),
        "segment_rows": str(len(segment_rows)),
        "ready_stitch_rows": str(
            sum(row.get("materialization_ready") == "true" for row in rows)
        ),
        "selected_stitch_rows": str(len(selected)),
        "materialized_records": str(len(selected)),
        "materialized_bases": str(
            sum(parse_int(row.get("stitched_bases", "0")) for row in selected)
        ),
        "dropped_source_records": str(len(drops)),
        "output_records": str(len(replay_records)),
        "output_bases": str(sum(len(record.seq) for record in replay_records)),
        "materialize_reason_counts": count_text(row.get("materialize_reason", "") for row in rows),
        "min_overlap_bases": str(args.min_overlap_bases),
        "min_extension_bases": str(args.min_extension_bases),
        "source_rescue_mode": args.source_rescue_mode,
        "source_rescue_min_overlap_bases": str(source_rescue_min_overlap_bases(args)),
        "drop_source_records": str(bool(args.drop_source_records)).lower(),
        "component_fasta": str(args.component_fasta),
        "segments": str(args.segments),
        "stitches_out": str(args.stitches_out),
        "selected_out": str(args.selected_out or ""),
        "fasta_out": str(args.fasta_out or ""),
        "drop_list_out": str(args.drop_list_out or ""),
        "out": str(args.out),
    }


def suffix_prefix_overlap(left: str, right: str) -> int:
    max_overlap = min(len(left), len(right))
    for overlap in range(max_overlap, 0, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


def sequence_present(
    sequence: str,
    records: list[FastaRecord],
    exclude: str = "",
) -> bool:
    rc = reverse_complement(sequence)
    return any(
        record.name != exclude
        and (sequence in record.seq.upper() or rc in record.seq.upper())
        for record in records
    )


def find_component_record(records: list[FastaRecord], wanted: str) -> FastaRecord | None:
    by_name = {record.name: record for record in records}
    if wanted in by_name:
        return by_name[wanted]
    suffix = "|" + wanted
    matches = [record for record in records if record.name.endswith(suffix)]
    if len(matches) == 1:
        return matches[0]
    matches = [record for record in records if record.name.endswith(wanted)]
    if len(matches) == 1:
        return matches[0]
    return None


def source_overlap_rescue_candidates(
    segment_sequence: str,
    records: list[FastaRecord],
    args: argparse.Namespace,
) -> list[tuple[int, int, FastaRecord]]:
    min_overlap = source_rescue_min_overlap_bases(args)
    candidates: list[tuple[int, int, FastaRecord]] = []
    for record in records:
        overlap = suffix_prefix_overlap(record.seq.upper(), segment_sequence)
        extension_bases = len(segment_sequence) - overlap if overlap else 0
        if overlap < min_overlap:
            continue
        if extension_bases < args.min_extension_bases:
            continue
        stitch_sequence = record.seq.upper() + segment_sequence[overlap:]
        if sequence_present(stitch_sequence, records, exclude=record.name):
            continue
        candidates.append((overlap, extension_bases, record))
    return sorted(candidates, key=lambda item: (-item[0], -item[1], item[2].name))


def source_rescue_min_overlap_bases(args: argparse.Namespace) -> int:
    return args.source_rescue_min_overlap_bases or args.min_overlap_bases


def format_source_rescue_candidates(candidates: list[tuple[int, int, FastaRecord]]) -> str:
    return ";".join(
        f"{record.name}:overlap={overlap}:extension={extension_bases}"
        for overlap, extension_bases, record in candidates
    )


def canonical_sequence(sequence: str) -> str:
    rc = reverse_complement(sequence)
    return sequence if sequence <= rc else rc


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return 0


def count_text(values) -> str:
    counts = Counter(value for value in values if value)
    return ";".join(f"{value}:{counts[value]}" for value in sorted(counts))


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_drop_list(path: Path, drops: set[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in sorted(drops):
            handle.write(record + "\n")


def write_fasta_records(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for offset in range(0, len(record.seq), 80):
                handle.write(record.seq[offset : offset + 80] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
