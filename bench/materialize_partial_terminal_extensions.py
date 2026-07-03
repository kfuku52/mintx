#!/usr/bin/env python3
"""Append selected partial-terminal extension candidates to a replay FASTA."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


APPLIED_FIELDS = [
    "applied_id",
    "status",
    "candidate_id",
    "label",
    "gene_id",
    "transcripts",
    "guard_roles",
    "terminal_record",
    "record_orientation",
    "terminal_side",
    "extension_sequence",
    "extension_bases",
    "read_support",
    "overlap_bases",
    "output_record_name",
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
    "filtered_role_rows",
    "missing_record_rows",
    "unsupported_orientation_rows",
    "existing_sequence_rows",
    "applied_safe_rows",
    "applied_regression_review_rows",
    "applied_calibration_rows",
    "top_gene",
    "top_transcripts",
    "top_terminal_record",
    "top_terminal_side",
    "top_extension_bases",
    "top_read_support",
    "require_safe",
    "out",
    "applied_out",
]


DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--terminal-extensions", required=True, type=Path)
    parser.add_argument("--label")
    parser.add_argument("--side", choices=["left", "right", "both"], default="both")
    parser.add_argument("--require-safe", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--record-prefix", default="partial_terminal_extension")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--applied-out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    args = parser.parse_args()

    records = read_fasta(args.component_fasta)
    candidates = [
        row
        for row in read_tsv(args.terminal_extensions)
        if row.get("status") == "candidate"
        and (not args.label or row.get("label", "") == args.label)
        and (args.side == "both" or row.get("terminal_side", "") == args.side)
    ]
    output, applied = materialize(records, candidates, args)
    write_fasta(args.out, output)
    write_tsv(args.applied_out, applied, APPLIED_FIELDS)
    write_tsv(args.summary_out, [summary_row(records, candidates, output, applied, args)], SUMMARY_FIELDS)
    return 0


def materialize(
    records: list[FastaRecord],
    candidates: list[dict[str, str]],
    args: argparse.Namespace,
) -> tuple[list[FastaRecord], list[dict[str, str]]]:
    by_name = {record.name: record for record in records}
    seen_sequences = {record.seq for record in records}
    used_names = set(by_name)
    output = list(records)
    applied_rows: list[dict[str, str]] = []
    applied_count = 0

    for row in candidates:
        terminal = by_name.get(row.get("terminal_record", ""))
        if args.require_safe and not has_role(row, "safe"):
            applied_rows.append(report_row(row, "", "filtered_role", "safe_role_required"))
            continue
        if terminal is None:
            applied_rows.append(report_row(row, "", "missing_record", "missing_terminal_record"))
            continue
        terminal_seq = orient_sequence(terminal.seq, row.get("record_orientation", "+"))
        if terminal_seq is None:
            applied_rows.append(report_row(row, "", "unsupported_orientation", "unsupported_orientation"))
            continue
        seq = extended_sequence(terminal_seq, row)
        if not seq:
            applied_rows.append(report_row(row, "", "missing_record", "empty_extension_sequence"))
            continue
        if seq in seen_sequences:
            applied_rows.append(report_row(row, "", "existing_sequence", "extended_sequence_already_present"))
            continue

        applied_count += 1
        output_name = next_output_name(args.record_prefix, applied_count, used_names)
        used_names.add(output_name)
        seen_sequences.add(seq)
        output.append(FastaRecord(extended_header(output_name, row, len(seq)), seq))
        applied_rows.append(report_row(row, output_name, "applied", ""))
    return output, applied_rows


def extended_sequence(terminal_seq: str, row: dict[str, str]) -> str:
    extension = row.get("extension_sequence", "").upper()
    if not extension:
        return ""
    if row.get("terminal_side", "") == "left":
        return extension + terminal_seq
    return terminal_seq + extension


def report_row(
    row: dict[str, str],
    output_name: str,
    status: str,
    reject_reason: str,
) -> dict[str, str]:
    return {
        "applied_id": output_name,
        "status": status,
        "candidate_id": row.get("candidate_id", ""),
        "label": row.get("label", ""),
        "gene_id": row.get("gene_id", ""),
        "transcripts": row.get("transcript", ""),
        "guard_roles": row.get("guard_roles", ""),
        "terminal_record": row.get("terminal_record", ""),
        "record_orientation": row.get("record_orientation", "+") or "+",
        "terminal_side": row.get("terminal_side", ""),
        "extension_sequence": row.get("extension_sequence", ""),
        "extension_bases": row.get("extension_bases", ""),
        "read_support": row.get("read_support", ""),
        "overlap_bases": row.get("overlap_bases", ""),
        "output_record_name": output_name,
        "reject_reason": reject_reason,
    }


def summary_row(
    input_records: list[FastaRecord],
    candidates: list[dict[str, str]],
    output_records: list[FastaRecord],
    applied_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    counts = Counter(row.get("status", "") for row in applied_rows)
    applied = [row for row in applied_rows if row.get("status") == "applied"]
    top = applied[0] if applied else {}
    return {
        "input_records": str(len(input_records)),
        "input_bases": str(sum(len(record.seq) for record in input_records)),
        "candidate_rows": str(len(candidates)),
        "applied_rows": str(counts.get("applied", 0)),
        "output_records": str(len(output_records)),
        "output_bases": str(sum(len(record.seq) for record in output_records)),
        "added_records": str(len(output_records) - len(input_records)),
        "added_bases": str(sum(len(record.seq) for record in output_records) - sum(len(record.seq) for record in input_records)),
        "filtered_role_rows": str(counts.get("filtered_role", 0)),
        "missing_record_rows": str(counts.get("missing_record", 0)),
        "unsupported_orientation_rows": str(counts.get("unsupported_orientation", 0)),
        "existing_sequence_rows": str(counts.get("existing_sequence", 0)),
        "applied_safe_rows": str(sum(has_role(row, "safe") for row in applied)),
        "applied_regression_review_rows": str(sum(has_role(row, "regression_review") for row in applied)),
        "applied_calibration_rows": str(sum(has_role(row, "calibration") for row in applied)),
        "top_gene": top.get("gene_id", ""),
        "top_transcripts": top.get("transcripts", ""),
        "top_terminal_record": top.get("terminal_record", ""),
        "top_terminal_side": top.get("terminal_side", ""),
        "top_extension_bases": top.get("extension_bases", ""),
        "top_read_support": top.get("read_support", ""),
        "require_safe": "true" if args.require_safe else "false",
        "out": str(args.out),
        "applied_out": str(args.applied_out),
    }


def next_output_name(prefix: str, start_index: int, used_names: set[str]) -> str:
    idx = start_index
    while True:
        name = f"{prefix}_{idx}"
        if name not in used_names:
            return name
        idx += 1


def has_role(row: dict[str, str], role: str) -> bool:
    return role in row.get("guard_roles", "").split(";")


def orient_sequence(seq: str, orientation: str) -> str | None:
    orientation = orientation or "+"
    if orientation == "+":
        return seq.upper()
    if orientation == "-":
        return reverse_complement(seq.upper())
    return None


def reverse_complement(seq: str) -> str:
    return seq.translate(DNA_COMPLEMENT)[::-1].upper()


def extended_header(name: str, row: dict[str, str], seq_len: int) -> str:
    return (
        f"{name} len={seq_len}"
        f" materialized_partial_terminal_extension=true"
        f" candidate_id={row.get('candidate_id', '')}"
        f" label={row.get('label', '')}"
        f" gene_id={row.get('gene_id', '')}"
        f" transcript={row.get('transcript', '')}"
        f" terminal_record={row.get('terminal_record', '')}"
        f" record_orientation={row.get('record_orientation', '+') or '+'}"
        f" terminal_side={row.get('terminal_side', '')}"
        f" extension_bases={row.get('extension_bases', '')}"
        f" read_support={row.get('read_support', '')}"
    )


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


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


if __name__ == "__main__":
    raise SystemExit(main())
