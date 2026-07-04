#!/usr/bin/env python3
"""Append terminal bridge candidates while preserving their source branch."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path


APPLIED_FIELDS = [
    "applied_id",
    "status",
    "bridge_id",
    "validation_recommendation",
    "validation_reason",
    "gene_id",
    "transcripts",
    "terminal_record",
    "terminal_side",
    "target_record",
    "source_kind",
    "target_kind",
    "source_bases",
    "candidate_bases",
    "branch_extension_bases",
    "selected_terminal_extension_bases",
    "selected_terminal_extension_read_unsupported_kmers",
    "selected_terminal_extension_read_support_fraction",
    "selected_component_contained",
    "selected_component_containing_records",
    "selected_component_novel_kmers",
    "output_record",
    "reject_reason",
]

SUMMARY_FIELDS = [
    "input_records",
    "input_bases",
    "candidate_rows",
    "applied_rows",
    "output_records",
    "output_bases",
    "added_records",
    "added_bases",
    "filtered_candidate_id_rows",
    "filtered_not_ready_rows",
    "filtered_source_rows",
    "filtered_side_rows",
    "filtered_extension_rows",
    "filtered_terminal_support_rows",
    "filtered_component_contained_rows",
    "filtered_component_novel_rows",
    "filtered_missing_source_rows",
    "filtered_source_alignment_rows",
    "filtered_duplicate_sequence_rows",
    "out",
    "applied_out",
    "validation_rows",
    "validation_accept_recommendations",
    "filtered_validation_rows",
    "filtered_missing_validation_rows",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--bridges", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--applied-out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--label", default="terminal_branch_preserving_bridge")
    parser.add_argument("--source-record", action="append", default=[])
    parser.add_argument("--candidate-id", action="append", default=[])
    parser.add_argument("--side", choices=["left", "right", "both"], default="both")
    parser.add_argument("--min-terminal-extension-bases", type=int, default=1)
    parser.add_argument("--max-terminal-extension-read-unsupported-kmers", type=int, default=0)
    parser.add_argument("--min-terminal-extension-read-support-fraction", type=float, default=1.0)
    parser.add_argument("--require-component-contained", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--max-component-novel-kmers", type=int, default=0)
    parser.add_argument("--dedupe-sequence", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument(
        "--validation",
        type=Path,
        help=(
            "optional terminal branch validation TSV; when present, only rows with "
            "--validation-accept-recommendation are materialized"
        ),
    )
    parser.add_argument(
        "--validation-accept-recommendation",
        action="append",
        default=None,
        help="validation_recommendation value accepted for materialization",
    )
    parser.add_argument(
        "--extension-mode",
        choices=["bridge", "selected-terminal"],
        default="bridge",
        help=(
            "bridge uses the full bridge_sequence; selected-terminal keeps only the "
            "read-supported selected_terminal_extension_bases next to the terminal source"
        ),
    )
    args = parser.parse_args()

    if args.min_terminal_extension_bases < 0:
        parser.error("--min-terminal-extension-bases must be non-negative")
    if args.max_terminal_extension_read_unsupported_kmers < 0:
        parser.error("--max-terminal-extension-read-unsupported-kmers must be non-negative")
    if not 0.0 <= args.min_terminal_extension_read_support_fraction <= 1.0:
        parser.error("--min-terminal-extension-read-support-fraction must be in [0, 1]")
    if args.max_component_novel_kmers < 0:
        parser.error("--max-component-novel-kmers must be non-negative")
    if args.validation_accept_recommendation is None:
        args.validation_accept_recommendation = ["validated_branch"]

    records = read_fasta(args.assembly)
    records_by_name = {record.name: record for record in records}
    existing_sequences = {record.seq for record in records}
    bridge_rows = read_tsv(args.bridges)
    validation_by_bridge = (
        keyed_rows(read_tsv(args.validation), "bridge_id") if args.validation else {}
    )
    output_records = list(records)
    applied_rows: list[dict[str, str]] = []
    filter_counts: dict[str, int] = {}
    applied_count = 0
    added_bases = 0

    for row in bridge_rows:
        applied = prepare_candidate(
            row,
            records_by_name,
            existing_sequences,
            validation_by_bridge.get(row.get("bridge_id", "")),
            args,
            applied_count + 1,
        )
        applied_rows.append(applied)
        status = applied["status"]
        if status == "applied":
            sequence = candidate_sequence(row, records_by_name, args)
            output_records.append(FastaRecord(applied["output_record"], sequence))
            existing_sequences.add(sequence)
            applied_count += 1
            added_bases += len(sequence)
        else:
            filter_counts[status] = filter_counts.get(status, 0) + 1

    write_fasta(args.out, output_records)
    write_tsv(args.applied_out, applied_rows, APPLIED_FIELDS)
    write_tsv(
        args.summary_out,
        [
            summary_row(
                records,
                output_records,
                bridge_rows,
                validation_by_bridge,
                applied_count,
                added_bases,
                filter_counts,
                args,
            )
        ],
        SUMMARY_FIELDS,
    )
    print(args.out)
    print(args.applied_out)
    print(args.summary_out)
    return 0


def prepare_candidate(
    row: dict[str, str],
    records_by_name: dict[str, FastaRecord],
    existing_sequences: set[str],
    validation: dict[str, str] | None,
    args: argparse.Namespace,
    applied_index: int,
) -> dict[str, str]:
    terminal_record = terminal_component_record(row)
    terminal_side = row.get("terminal_boundary_side", "")
    target_record = mate_component_record(row)
    sequence = candidate_sequence(row, records_by_name, args)
    output_record = f"{args.label}_{applied_index}"
    reject_reason = candidate_reject_reason(
        row,
        terminal_record,
        terminal_side,
        sequence,
        records_by_name,
        existing_sequences,
        validation,
        args,
    )
    status = "applied" if not reject_reason else reject_reason
    source_bases = len(records_by_name[terminal_record].seq) if terminal_record in records_by_name else 0
    branch_extension_bases = branch_extension_length(
        records_by_name.get(terminal_record),
        sequence,
        terminal_side,
    )
    return {
        "applied_id": str(applied_index),
        "status": status,
        "bridge_id": row.get("bridge_id", ""),
        "validation_recommendation": (validation or {}).get("validation_recommendation", ""),
        "validation_reason": (validation or {}).get("validation_reason", ""),
        "gene_id": row.get("gene_id", ""),
        "transcripts": row.get("transcripts", ""),
        "terminal_record": terminal_record,
        "terminal_side": terminal_side,
        "target_record": target_record,
        "source_kind": row.get("source_kind", ""),
        "target_kind": row.get("target_kind", ""),
        "source_bases": str(source_bases),
        "candidate_bases": str(len(sequence)),
        "branch_extension_bases": str(branch_extension_bases),
        "selected_terminal_extension_bases": row.get("selected_terminal_extension_bases", ""),
        "selected_terminal_extension_read_unsupported_kmers": row.get(
            "selected_terminal_extension_read_unsupported_kmers", ""
        ),
        "selected_terminal_extension_read_support_fraction": row.get(
            "selected_terminal_extension_read_support_fraction", ""
        ),
        "selected_component_contained": row.get("selected_component_contained", ""),
        "selected_component_containing_records": row.get("selected_component_containing_records", ""),
        "selected_component_novel_kmers": row.get("selected_component_novel_kmers", ""),
        "output_record": output_record if status == "applied" else "",
        "reject_reason": reject_reason,
    }


def candidate_reject_reason(
    row: dict[str, str],
    terminal_record: str,
    terminal_side: str,
    sequence: str,
    records_by_name: dict[str, FastaRecord],
    existing_sequences: set[str],
    validation: dict[str, str] | None,
    args: argparse.Namespace,
) -> str:
    if args.candidate_id and row.get("bridge_id", "") not in set(args.candidate_id):
        return "filtered_candidate_id_rows"
    if args.source_record and terminal_record not in set(args.source_record):
        return "filtered_source_rows"
    if row.get("materialization_ready", "") != "true":
        return "filtered_not_ready_rows"
    if args.validation:
        if validation is None:
            return "filtered_missing_validation_rows"
        accept_recommendations = set(args.validation_accept_recommendation)
        if validation.get("validation_recommendation", "") not in accept_recommendations:
            return "filtered_validation_rows"
    if args.side != "both" and terminal_side != args.side:
        return "filtered_side_rows"
    if parse_int(row.get("selected_terminal_extension_bases", "0")) < args.min_terminal_extension_bases:
        return "filtered_extension_rows"
    if (
        parse_int(row.get("selected_terminal_extension_read_unsupported_kmers", "0"))
        > args.max_terminal_extension_read_unsupported_kmers
    ):
        return "filtered_terminal_support_rows"
    if (
        parse_float(row.get("selected_terminal_extension_read_support_fraction", "0"))
        < args.min_terminal_extension_read_support_fraction
    ):
        return "filtered_terminal_support_rows"
    if args.require_component_contained and row.get("selected_component_contained", "") != "true":
        return "filtered_component_contained_rows"
    if parse_int(row.get("selected_component_novel_kmers", "0")) > args.max_component_novel_kmers:
        return "filtered_component_novel_rows"
    source = records_by_name.get(terminal_record)
    if source is None:
        return "filtered_missing_source_rows"
    if not source_aligned(source.seq, sequence, terminal_side):
        return "filtered_source_alignment_rows"
    if args.dedupe_sequence and sequence in existing_sequences:
        return "filtered_duplicate_sequence_rows"
    return ""


def terminal_component_record(row: dict[str, str]) -> str:
    if row.get("source_kind", "") == "terminal":
        return row.get("source_component_record", "")
    if row.get("target_kind", "") == "terminal":
        return row.get("target_component_record", "")
    return ""


def mate_component_record(row: dict[str, str]) -> str:
    if row.get("source_kind", "") == "terminal":
        return row.get("target_component_record", "")
    if row.get("target_kind", "") == "terminal":
        return row.get("source_component_record", "")
    return ""


def candidate_sequence(
    row: dict[str, str],
    records_by_name: dict[str, FastaRecord],
    args: argparse.Namespace,
) -> str:
    full_sequence = (row.get("bridge_sequence", "") or row.get("selected_sequence", "")).upper()
    if args.extension_mode == "bridge":
        return full_sequence
    terminal_record = terminal_component_record(row)
    source = records_by_name.get(terminal_record)
    if source is None:
        return full_sequence
    terminal_side = row.get("terminal_boundary_side", "")
    extension_bases = parse_int(row.get("selected_terminal_extension_bases", "0"))
    if extension_bases <= 0:
        return full_sequence
    if terminal_side == "right" and full_sequence.startswith(source.seq):
        extension = full_sequence[len(source.seq) : len(source.seq) + extension_bases]
        return source.seq + extension
    if terminal_side == "left" and full_sequence.endswith(source.seq):
        prefix = full_sequence[: -len(source.seq)]
        return prefix[-extension_bases:] + source.seq
    return full_sequence


def source_aligned(source: str, sequence: str, terminal_side: str) -> bool:
    if not source or not sequence:
        return False
    if terminal_side == "right":
        return sequence.startswith(source) and len(sequence) > len(source)
    if terminal_side == "left":
        return sequence.endswith(source) and len(sequence) > len(source)
    return False


def branch_extension_length(
    source: FastaRecord | None,
    sequence: str,
    terminal_side: str,
) -> int:
    if source is None:
        return 0
    if not source_aligned(source.seq, sequence, terminal_side):
        return 0
    return len(sequence) - len(source.seq)


def summary_row(
    input_records: list[FastaRecord],
    output_records: list[FastaRecord],
    bridge_rows: list[dict[str, str]],
    validation_by_bridge: dict[str, dict[str, str]],
    applied_count: int,
    added_bases: int,
    filter_counts: dict[str, int],
    args: argparse.Namespace,
) -> dict[str, str]:
    return {
        "input_records": str(len(input_records)),
        "input_bases": str(sum(len(record.seq) for record in input_records)),
        "candidate_rows": str(len(bridge_rows)),
        "applied_rows": str(applied_count),
        "output_records": str(len(output_records)),
        "output_bases": str(sum(len(record.seq) for record in output_records)),
        "added_records": str(applied_count),
        "added_bases": str(added_bases),
        "filtered_candidate_id_rows": str(filter_counts.get("filtered_candidate_id_rows", 0)),
        "filtered_not_ready_rows": str(filter_counts.get("filtered_not_ready_rows", 0)),
        "filtered_source_rows": str(filter_counts.get("filtered_source_rows", 0)),
        "filtered_side_rows": str(filter_counts.get("filtered_side_rows", 0)),
        "filtered_extension_rows": str(filter_counts.get("filtered_extension_rows", 0)),
        "filtered_terminal_support_rows": str(filter_counts.get("filtered_terminal_support_rows", 0)),
        "filtered_component_contained_rows": str(filter_counts.get("filtered_component_contained_rows", 0)),
        "filtered_component_novel_rows": str(filter_counts.get("filtered_component_novel_rows", 0)),
        "filtered_missing_source_rows": str(filter_counts.get("filtered_missing_source_rows", 0)),
        "filtered_source_alignment_rows": str(filter_counts.get("filtered_source_alignment_rows", 0)),
        "filtered_duplicate_sequence_rows": str(filter_counts.get("filtered_duplicate_sequence_rows", 0)),
        "out": str(args.out),
        "applied_out": str(args.applied_out),
        "validation_rows": str(len(validation_by_bridge)),
        "validation_accept_recommendations": ";".join(args.validation_accept_recommendation)
        if args.validation
        else "",
        "filtered_validation_rows": str(filter_counts.get("filtered_validation_rows", 0)),
        "filtered_missing_validation_rows": str(
            filter_counts.get("filtered_missing_validation_rows", 0)
        ),
    }


def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    header: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append(FastaRecord(header, "".join(parts).upper()))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        records.append(FastaRecord(header, "".join(parts).upper()))
    return records


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for idx in range(0, len(record.seq), 80):
                handle.write(record.seq[idx : idx + 80] + "\n")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def keyed_rows(rows: list[dict[str, str]], key: str) -> dict[str, dict[str, str]]:
    return {row.get(key, ""): row for row in rows if row.get(key, "")}


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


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
