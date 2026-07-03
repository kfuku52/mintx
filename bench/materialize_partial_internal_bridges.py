#!/usr/bin/env python3
"""Materialize selected partial-internal bridges into a replay FASTA."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


APPLIED_FIELDS = [
    "applied_id",
    "status",
    "selected_id",
    "label",
    "gene_id",
    "left_record",
    "right_record",
    "left_orientation",
    "right_orientation",
    "left_materialized_endpoint",
    "right_materialized_endpoint",
    "bridge_sequence",
    "bridge_bases",
    "gap_bases",
    "anchor_bases",
    "read_support",
    "pair_support",
    "candidate_rows",
    "safe_rows",
    "regression_review_rows",
    "calibration_rows",
    "read_kmer_safety_promoted_rows",
    "bridge_read_kmers",
    "bridge_novel_read_kmers",
    "bridge_read_kmer_support_fraction",
    "transcripts",
    "bridged_len",
    "output_record_name",
    "reject_reason",
]

SUMMARY_FIELDS = [
    "input_records",
    "input_bases",
    "selected_rows",
    "applied_rows",
    "output_records",
    "output_bases",
    "added_records",
    "added_bases",
    "missing_record_rows",
    "unsupported_orientation_rows",
    "existing_sequence_rows",
    "conflict_rows",
    "materialized_endpoint_rejected_rows",
    "selected_safe_rows",
    "selected_regression_review_rows",
    "selected_calibration_rows",
    "selected_read_kmer_safety_promoted_rows",
    "applied_safe_rows",
    "applied_regression_review_rows",
    "applied_calibration_rows",
    "applied_read_kmer_safety_promoted_rows",
    "top_gene",
    "top_left_record",
    "top_right_record",
    "top_bridge_sequence",
    "top_read_support",
    "top_pair_support",
    "reject_materialized_endpoints",
    "out",
    "applied_out",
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
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--selected", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--applied-out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument(
        "--reject-materialized-endpoints",
        action="store_true",
        help="reject bridges that immediately reuse a materialized partial record as either endpoint",
    )
    args = parser.parse_args()

    records = read_fasta(args.component_fasta)
    selected_rows = read_tsv(args.selected)
    materialized, applied_rows = materialize(records, selected_rows, args)
    write_fasta(args.out, materialized)
    write_tsv(args.applied_out, applied_rows, APPLIED_FIELDS)
    write_tsv(
        args.summary_out,
        [summary_row(records, selected_rows, materialized, applied_rows, args)],
        SUMMARY_FIELDS,
    )
    return 0


def materialize(
    records: list[FastaRecord],
    selected_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> tuple[list[FastaRecord], list[dict[str, str]]]:
    by_name = {record.name: record for record in records}
    existing_sequences = {record.seq for record in records}
    selected_by_left: dict[str, list[dict[str, str]]] = {}
    reports: list[dict[str, str]] = []
    used_records: set[str] = set()
    used_output_names = set(by_name)
    applied_count = 0
    for row in selected_rows:
        left = row.get("left_record", "")
        right = row.get("right_record", "")
        left_record = by_name.get(left)
        right_record = by_name.get(right)
        if left_record is None or right_record is None:
            reports.append(report_row(row, "", "missing_record", "missing_record", left_record, right_record))
            continue
        if args.reject_materialized_endpoints and (
            is_materialized_partial_record(left_record) or is_materialized_partial_record(right_record)
        ):
            reports.append(
                report_row(
                    row,
                    "",
                    "materialized_endpoint",
                    "materialized_endpoint_rejected",
                    left_record,
                    right_record,
                )
            )
            continue
        left_seq = orient_sequence(left_record.seq, row.get("left_orientation", "+"))
        right_seq = orient_sequence(right_record.seq, row.get("right_orientation", "+"))
        if left_seq is None or right_seq is None:
            reports.append(
                report_row(row, "", "unsupported_orientation", "unsupported_orientation", left_record, right_record)
            )
            continue
        seq = left_seq + row.get("bridge_sequence", "") + right_seq
        if seq in existing_sequences:
            reports.append(
                report_row(
                    row,
                    "",
                    "existing_sequence",
                    "materialized_sequence_already_present",
                    left_record,
                    right_record,
                )
            )
            continue
        if left in used_records or right in used_records:
            reports.append(report_row(row, "", "conflict", "record_reused", left_record, right_record))
            continue
        used_records.add(left)
        used_records.add(right)
        applied_count += 1
        output_name = next_output_name(applied_count, used_output_names)
        used_output_names.add(output_name)
        existing_sequences.add(seq)
        reports.append(report_row(row, output_name, "applied", "", left_record, right_record))
        selected_by_left.setdefault(left, []).append(row | {"output_record_name": output_name})

    out: list[FastaRecord] = []
    for record in records:
        out.append(record)
        for row in selected_by_left.get(record.name, []):
            right = by_name[row["right_record"]]
            left_seq = orient_sequence(record.seq, row.get("left_orientation", "+")) or ""
            right_seq = orient_sequence(right.seq, row.get("right_orientation", "+")) or ""
            seq = left_seq + row.get("bridge_sequence", "") + right_seq
            out.append(FastaRecord(materialized_header(row, len(seq)), seq))
    return out, reports


def next_output_name(start_index: int, used_names: set[str]) -> str:
    idx = start_index
    while True:
        name = f"partial_internal_bridge_{idx}"
        if name not in used_names:
            return name
        idx += 1


def report_row(
    row: dict[str, str],
    output_name: str,
    status: str,
    reject_reason: str,
    left_record: FastaRecord | None = None,
    right_record: FastaRecord | None = None,
) -> dict[str, str]:
    return {
        "applied_id": output_name,
        "status": status,
        "selected_id": row.get("selected_id", ""),
        "label": row.get("label", ""),
        "gene_id": row.get("gene_id", ""),
        "left_record": row.get("left_record", ""),
        "right_record": row.get("right_record", ""),
        "left_orientation": row.get("left_orientation", "+") or "+",
        "right_orientation": row.get("right_orientation", "+") or "+",
        "left_materialized_endpoint": "true" if is_materialized_partial_record(left_record) else "false",
        "right_materialized_endpoint": "true" if is_materialized_partial_record(right_record) else "false",
        "bridge_sequence": row.get("bridge_sequence", ""),
        "bridge_bases": row.get("bridge_bases", ""),
        "gap_bases": row.get("gap_bases", ""),
        "anchor_bases": row.get("anchor_bases", ""),
        "read_support": row.get("read_support", ""),
        "pair_support": row.get("pair_support", ""),
        "candidate_rows": row.get("candidate_rows", ""),
        "safe_rows": row.get("safe_rows", ""),
        "regression_review_rows": row.get("regression_review_rows", ""),
        "calibration_rows": row.get("calibration_rows", ""),
        "read_kmer_safety_promoted_rows": row.get("read_kmer_safety_promoted_rows", ""),
        "bridge_read_kmers": row.get("bridge_read_kmers", ""),
        "bridge_novel_read_kmers": row.get("bridge_novel_read_kmers", ""),
        "bridge_read_kmer_support_fraction": row.get("bridge_read_kmer_support_fraction", ""),
        "transcripts": row.get("transcripts", ""),
        "bridged_len": row.get("bridged_len", ""),
        "output_record_name": output_name,
        "reject_reason": reject_reason,
    }


def materialized_header(row: dict[str, str], seq_len: int) -> str:
    return (
        f"{row['output_record_name']} len={seq_len}"
        f" materialized_partial_internal_bridge=true"
        f" selected_id={row.get('selected_id', '')}"
        f" label={row.get('label', '')}"
        f" gene_id={row.get('gene_id', '')}"
        f" left={row.get('left_record', '')}"
        f" left_orientation={row.get('left_orientation', '+') or '+'}"
        f" right={row.get('right_record', '')}"
        f" right_orientation={row.get('right_orientation', '+') or '+'}"
        f" bridge_bases={row.get('bridge_bases', '')}"
        f" read_support={row.get('read_support', '')}"
        f" pair_support={row.get('pair_support', '')}"
        f" transcripts={row.get('transcripts', '')}"
    )


def summary_row(
    input_records: list[FastaRecord],
    selected_rows: list[dict[str, str]],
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
        "selected_rows": str(len(selected_rows)),
        "applied_rows": str(counts.get("applied", 0)),
        "output_records": str(len(output_records)),
        "output_bases": str(sum(len(record.seq) for record in output_records)),
        "added_records": str(len(output_records) - len(input_records)),
        "added_bases": str(
            sum(len(record.seq) for record in output_records)
            - sum(len(record.seq) for record in input_records)
        ),
        "missing_record_rows": str(counts.get("missing_record", 0)),
        "unsupported_orientation_rows": str(counts.get("unsupported_orientation", 0)),
        "existing_sequence_rows": str(counts.get("existing_sequence", 0)),
        "conflict_rows": str(counts.get("conflict", 0)),
        "materialized_endpoint_rejected_rows": str(counts.get("materialized_endpoint", 0)),
        "selected_safe_rows": str(sum(parse_int(row.get("safe_rows", "0")) > 0 for row in selected_rows)),
        "selected_regression_review_rows": str(
            sum(parse_int(row.get("regression_review_rows", "0")) > 0 for row in selected_rows)
        ),
        "selected_calibration_rows": str(
            sum(parse_int(row.get("calibration_rows", "0")) > 0 for row in selected_rows)
        ),
        "selected_read_kmer_safety_promoted_rows": str(
            sum(
                parse_int(row.get("read_kmer_safety_promoted_rows", "0")) > 0
                for row in selected_rows
            )
        ),
        "applied_safe_rows": str(sum(parse_int(row.get("safe_rows", "0")) > 0 for row in applied)),
        "applied_regression_review_rows": str(
            sum(parse_int(row.get("regression_review_rows", "0")) > 0 for row in applied)
        ),
        "applied_calibration_rows": str(
            sum(parse_int(row.get("calibration_rows", "0")) > 0 for row in applied)
        ),
        "applied_read_kmer_safety_promoted_rows": str(
            sum(
                parse_int(row.get("read_kmer_safety_promoted_rows", "0")) > 0
                for row in applied
            )
        ),
        "top_gene": top.get("gene_id", ""),
        "top_left_record": top.get("left_record", ""),
        "top_right_record": top.get("right_record", ""),
        "top_bridge_sequence": top.get("bridge_sequence", ""),
        "top_read_support": top.get("read_support", ""),
        "top_pair_support": top.get("pair_support", ""),
        "reject_materialized_endpoints": "true" if args.reject_materialized_endpoints else "false",
        "out": str(args.out),
        "applied_out": str(args.applied_out),
    }


def is_materialized_partial_record(record: FastaRecord | None) -> bool:
    if record is None:
        return False
    return any(
        token.startswith("materialized_partial_") and token.endswith("=true")
        for token in record.header.split()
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


def orient_sequence(seq: str, orientation: str) -> str | None:
    orientation = orientation or "+"
    if orientation == "+":
        return seq.upper()
    if orientation == "-":
        return reverse_complement(seq.upper())
    return None


def reverse_complement(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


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


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except ValueError:
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
