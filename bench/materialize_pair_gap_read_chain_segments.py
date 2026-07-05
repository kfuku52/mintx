#!/usr/bin/env python3
"""Materialize read-chain-supported pair-gap subintervals into a replay FASTA."""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter
from pathlib import Path

from probe_partial_terminal_walk_extensions import (
    FastaRecord,
    read_fasta,
    reverse_complement,
    write_tsv,
)


SEGMENT_FIELDS = [
    "segment_id",
    "materialization_ready",
    "selected",
    "materialize_status",
    "materialize_reason",
    "candidate_id",
    "status",
    "label",
    "gene_id",
    "transcript",
    "terminal_record",
    "span_start",
    "span_end",
    "segment_bases",
    "segment_sequence",
    "terminal_record_overlap_bases",
    "existing_sequence_record",
    "existing_sequence_orientation",
    "existing_sequence_offset",
    "read_chain_pair_count",
    "read_chain_covered_bases",
    "read_support_fraction",
    "materialized_record",
    "selection_reason",
]

SUMMARY_FIELDS = [
    "input_records",
    "input_bases",
    "bridge_rows",
    "eligible_status_rows",
    "ready_segment_rows",
    "selected_segment_rows",
    "appended_records",
    "appended_bases",
    "output_records",
    "output_bases",
    "status_counts",
    "materialize_reason_counts",
    "accepted_statuses",
    "min_segment_bases",
    "min_read_support_fraction",
    "component_fasta",
    "bridges",
    "segments_out",
    "selected_out",
    "fasta_out",
    "out",
]

DEFAULT_ACCEPTED_STATUS = "pair_gap_unique_read_chain_undercovered_seed_bridge_candidate"
SPAN_RE = re.compile(r"^(\d+)-(\d+)$")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--bridges", required=True, type=Path)
    parser.add_argument("--label")
    parser.add_argument("--gene-id")
    parser.add_argument("--transcript")
    parser.add_argument(
        "--accepted-status",
        action="append",
        default=[],
        help="probe status that can produce a materialized read-chain segment; repeatable",
    )
    parser.add_argument("--min-segment-bases", type=int, default=50)
    parser.add_argument("--min-read-support-fraction", type=float, default=1.0)
    parser.add_argument("--segments-out", required=True, type=Path)
    parser.add_argument("--selected-out", type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()

    validate_args(parser, args)

    component_records = read_fasta(args.component_fasta)
    bridge_rows = filtered_rows(read_tsv(args.bridges), args)
    accepted_statuses = args.accepted_status or [DEFAULT_ACCEPTED_STATUS]
    rows = [
        segment_row(row, index, component_records, accepted_statuses, args)
        for index, row in enumerate(bridge_rows, start=1)
    ]
    selected = select_segments(rows)
    materialized = materialized_records(selected)
    replay_records = component_records + materialized

    write_tsv(args.segments_out, rows, SEGMENT_FIELDS)
    if args.selected_out:
        write_tsv(args.selected_out, selected, SEGMENT_FIELDS)
    if args.fasta_out:
        write_fasta_records(args.fasta_out, materialized)
    write_fasta_records(args.out, replay_records)
    write_tsv(
        args.summary_out,
        [
            summary_row(
                component_records,
                bridge_rows,
                rows,
                selected,
                replay_records,
                accepted_statuses,
                args,
            )
        ],
        SUMMARY_FIELDS,
    )
    return 0


def validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if args.min_segment_bases <= 0:
        parser.error("--min-segment-bases must be positive")
    if not 0 <= args.min_read_support_fraction <= 1:
        parser.error("--min-read-support-fraction must be in [0, 1]")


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


def segment_row(
    bridge: dict[str, str],
    index: int,
    component_records: list[FastaRecord],
    accepted_statuses: list[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    status = bridge.get("status", "")
    sequence = bridge.get("read_context_sequence", "").upper()
    span = parse_span(bridge.get("pair_gap_path_low_run_read_chain_span", ""))
    segment = ""
    ready = False
    reason = "unsupported_gate"
    span_start = ""
    span_end = ""
    read_support_fraction = parse_float(bridge.get("pair_gap_read_support_fraction", "0"))
    terminal_overlap = 0
    existing_record = ""
    existing_orientation = ""
    existing_offset = ""

    if status not in set(accepted_statuses):
        reason = "status_not_accepted"
    elif not parse_bool(bridge.get("pair_gap_path_low_run_read_chain_pass", "")):
        reason = "read_chain_gate"
    elif not parse_bool(bridge.get("pair_gap_bridging_pair_support_pass", "")):
        reason = "bridging_pair_gate"
    elif not parse_bool(bridge.get("pair_gap_path_low_run_local_path_pass", "")):
        reason = "local_path_gate"
    elif read_support_fraction < args.min_read_support_fraction:
        reason = "read_support_fraction"
    elif not sequence:
        reason = "missing_read_context_sequence"
    elif span is None:
        reason = "invalid_read_chain_span"
    else:
        start, end = span
        span_start = str(start)
        span_end = str(end)
        if start < 0 or end > len(sequence) or end <= start:
            reason = "invalid_read_chain_span"
        else:
            segment = sequence[start:end]
            terminal = find_component_record(component_records, bridge.get("terminal_record", ""))
            if terminal is not None:
                terminal_overlap = suffix_prefix_overlap(terminal.seq.upper(), segment)
            match = sequence_match(segment, component_records)
            if match is not None:
                existing_record, existing_orientation, existing_offset_int = match
                existing_offset = str(existing_offset_int)
            if len(segment) < args.min_segment_bases:
                reason = "short_segment"
            elif existing_record:
                reason = (
                    "existing_terminal_record_sequence"
                    if existing_record == bridge.get("terminal_record", "")
                    else "existing_sequence"
                )
            else:
                ready = True
                reason = "read_chain_subinterval"

    return {
        "segment_id": f"pair_gap_read_chain_segment_candidate_{index}",
        "materialization_ready": str(ready).lower(),
        "selected": "false",
        "materialize_status": "pending" if ready else "skipped",
        "materialize_reason": reason,
        "candidate_id": bridge.get("candidate_id", ""),
        "status": status,
        "label": bridge.get("label", ""),
        "gene_id": bridge.get("gene_id", ""),
        "transcript": bridge.get("transcript", ""),
        "terminal_record": bridge.get("terminal_record", ""),
        "span_start": span_start,
        "span_end": span_end,
        "segment_bases": str(len(segment)),
        "segment_sequence": segment,
        "terminal_record_overlap_bases": str(terminal_overlap),
        "existing_sequence_record": existing_record,
        "existing_sequence_orientation": existing_orientation,
        "existing_sequence_offset": existing_offset,
        "read_chain_pair_count": bridge.get("pair_gap_path_low_run_read_chain_pair_count", ""),
        "read_chain_covered_bases": bridge.get("pair_gap_path_low_run_read_chain_covered_bases", ""),
        "read_support_fraction": format_float(read_support_fraction),
        "materialized_record": "",
        "selection_reason": "",
    }


def select_segments(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    selected: list[dict[str, str]] = []
    used_sequences: set[str] = set()
    for row in sorted(
        [row for row in rows if row.get("materialization_ready") == "true"],
        key=selection_sort_key,
    ):
        sequence_key = canonical_sequence(row.get("segment_sequence", ""))
        if sequence_key in used_sequences:
            row["materialize_status"] = "skipped"
            row["materialize_reason"] = "duplicate_selected_sequence"
            continue
        row["selected"] = "true"
        row["materialize_status"] = "appended"
        row["materialized_record"] = f"pair_gap_read_chain_segment_{len(selected) + 1}"
        row["selection_reason"] = (
            f"read_chain_span={row['span_start']}-{row['span_end']};"
            f"segment_bases={row['segment_bases']};"
            f"pairs={row['read_chain_pair_count']};"
            f"read_support_fraction={row['read_support_fraction']}"
        )
        selected.append(row)
        used_sequences.add(sequence_key)
    return selected


def selection_sort_key(row: dict[str, str]) -> tuple[int, int, str, str]:
    return (
        -parse_int(row.get("read_chain_pair_count", "0")),
        -parse_int(row.get("segment_bases", "0")),
        row.get("gene_id", ""),
        row.get("candidate_id", ""),
    )


def materialized_records(rows: list[dict[str, str]]) -> list[FastaRecord]:
    out: list[FastaRecord] = []
    for row in rows:
        header = (
            f"{row['materialized_record']} len={row['segment_bases']}"
            f" materialized_pair_gap_read_chain_segment=true"
            f" label={row['label']}"
            f" gene_id={row['gene_id']}"
            f" transcript={row['transcript']}"
            f" source_candidate={row['candidate_id']}"
            f" terminal_record={row['terminal_record']}"
            f" read_chain_span={row['span_start']}-{row['span_end']}"
            f" pairs={row['read_chain_pair_count']}"
        )
        out.append(FastaRecord(header, row["segment_sequence"]))
    return out


def summary_row(
    component_records: list[FastaRecord],
    bridge_rows: list[dict[str, str]],
    rows: list[dict[str, str]],
    selected: list[dict[str, str]],
    replay_records: list[FastaRecord],
    accepted_statuses: list[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    return {
        "input_records": str(len(component_records)),
        "input_bases": str(sum(len(record.seq) for record in component_records)),
        "bridge_rows": str(len(bridge_rows)),
        "eligible_status_rows": str(
            sum(row.get("status", "") in set(accepted_statuses) for row in bridge_rows)
        ),
        "ready_segment_rows": str(
            sum(row.get("materialization_ready") == "true" for row in rows)
        ),
        "selected_segment_rows": str(len(selected)),
        "appended_records": str(len(selected)),
        "appended_bases": str(sum(parse_int(row.get("segment_bases", "0")) for row in selected)),
        "output_records": str(len(replay_records)),
        "output_bases": str(sum(len(record.seq) for record in replay_records)),
        "status_counts": count_text(row.get("status", "") for row in bridge_rows),
        "materialize_reason_counts": count_text(row.get("materialize_reason", "") for row in rows),
        "accepted_statuses": ";".join(accepted_statuses),
        "min_segment_bases": str(args.min_segment_bases),
        "min_read_support_fraction": format_float(args.min_read_support_fraction),
        "component_fasta": str(args.component_fasta),
        "bridges": str(args.bridges),
        "segments_out": str(args.segments_out),
        "selected_out": str(args.selected_out or ""),
        "fasta_out": str(args.fasta_out or ""),
        "out": str(args.out),
    }


def sequence_match(sequence: str, records: list[FastaRecord]) -> tuple[str, str, int] | None:
    if not sequence:
        return None
    rc = reverse_complement(sequence)
    for record in records:
        haystack = record.seq.upper()
        offset = haystack.find(sequence)
        if offset >= 0:
            return record.name, "+", offset
        offset = haystack.find(rc)
        if offset >= 0:
            return record.name, "-", offset
    return None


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


def suffix_prefix_overlap(left: str, right: str) -> int:
    max_overlap = min(len(left), len(right))
    for overlap in range(max_overlap, 0, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


def canonical_sequence(sequence: str) -> str:
    rc = reverse_complement(sequence)
    return sequence if sequence <= rc else rc


def parse_span(raw: str) -> tuple[int, int] | None:
    match = SPAN_RE.match(str(raw).strip())
    if not match:
        return None
    return int(match.group(1)), int(match.group(2))


def parse_bool(raw: str) -> bool:
    return str(raw).strip().lower() in {"1", "true", "yes", "y"}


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


def format_float(value: float) -> str:
    return f"{value:.12g}"


def count_text(values) -> str:
    counts = Counter(value for value in values if value)
    return ";".join(f"{value}:{counts[value]}" for value in sorted(counts))


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_fasta_records(path: Path, records: list[FastaRecord]) -> None:
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for offset in range(0, len(record.seq), 80):
                handle.write(record.seq[offset : offset + 80] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
