#!/usr/bin/env python3
"""Select sequence-deduplicated partial terminal-walk candidates."""

from __future__ import annotations

import argparse
import csv
import hashlib
from dataclasses import dataclass
from pathlib import Path


SELECTED_FIELDS = [
    "selected_id",
    "status",
    "label",
    "gene_id",
    "transcripts",
    "guard_roles",
    "source_candidate_ids",
    "source_candidate_count",
    "safe_rows",
    "regression_review_rows",
    "calibration_rows",
    "terminal_sides",
    "terminal_records",
    "terminal_actions",
    "min_gap_bases",
    "max_gap_bases",
    "max_extension_bases",
    "min_path_edge_count",
    "walk_ks",
    "extended_len",
    "sequence_md5",
    "fasta_record_name",
    "selection_reason",
]

SUMMARY_FIELDS = [
    "input_rows",
    "walk_candidate_rows",
    "missing_fasta_rows",
    "candidate_sequences",
    "selected_rows",
    "selected_safe_rows",
    "selected_regression_review_rows",
    "selected_calibration_rows",
    "duplicate_candidate_rows",
    "rejected_no_safe_sequences",
    "rejected_short_groups",
    "min_safe_rows",
    "min_candidate_rows",
    "top_selected_id",
    "top_gene",
    "top_transcripts",
    "top_source_candidate_count",
    "top_extended_len",
    "selected_out",
    "fasta_out",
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
    parser.add_argument("--candidates", required=True, type=Path)
    parser.add_argument("--candidate-fasta", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("--min-safe-rows", type=int, default=1)
    parser.add_argument("--min-candidate-rows", type=int, default=1)
    args = parser.parse_args()

    if args.min_safe_rows < 0:
        parser.error("--min-safe-rows must be non-negative")
    if args.min_candidate_rows <= 0:
        parser.error("--min-candidate-rows must be positive")

    rows = read_tsv(args.candidates)
    fasta_records = read_fasta_by_name(args.candidate_fasta)
    walk_rows = [row for row in rows if row.get("status") == "walk_candidate"]
    rows_with_seq = [row for row in walk_rows if row.get("candidate_id", "") in fasta_records]
    missing_fasta_rows = len(walk_rows) - len(rows_with_seq)
    groups = grouped_by_sequence(rows_with_seq, fasta_records)
    selected = [
        selected_row(group, fasta_records, args)
        for group in groups.values()
        if group_passes(group, args)
    ]
    selected.sort(key=selected_sort_key)
    for index, row in enumerate(selected, start=1):
        selected_id = f"selected_partial_terminal_walk_{index}"
        row["selected_id"] = selected_id
        row["fasta_record_name"] = selected_id

    write_tsv(args.out, selected, SELECTED_FIELDS)
    if args.fasta_out:
        write_fasta(args.fasta_out, selected)
    write_tsv(
        args.summary_out,
        [summary_row(rows, walk_rows, missing_fasta_rows, groups, selected, args)],
        SUMMARY_FIELDS,
    )
    return 0


def grouped_by_sequence(
    rows: list[dict[str, str]],
    fasta_records: dict[str, FastaRecord],
) -> dict[str, list[dict[str, str]]]:
    groups: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        record = fasta_records.get(row.get("candidate_id", ""))
        if record is None:
            continue
        groups.setdefault(record.seq, []).append(row)
    return groups


def group_passes(group: list[dict[str, str]], args: argparse.Namespace) -> bool:
    return (
        len(group) >= args.min_candidate_rows
        and count_role(group, "safe") >= args.min_safe_rows
    )


def selected_row(
    group: list[dict[str, str]],
    fasta_records: dict[str, FastaRecord],
    args: argparse.Namespace,
) -> dict[str, str]:
    seq = fasta_records[group[0].get("candidate_id", "")].seq
    extension_bases = [parse_int(row.get("extension_bases", "0")) for row in group]
    edge_counts = [
        parse_int(row.get("path_min_edge_count", "0"))
        for row in group
        if parse_int(row.get("path_min_edge_count", "0")) > 0
    ]
    gaps = [parse_int(row.get("gap_bases", "0")) for row in group]
    return {
        "selected_id": "",
        "status": "selected",
        "label": join_ordered(row.get("label", "") for row in group),
        "gene_id": join_ordered(row.get("gene_id", "") for row in group),
        "transcripts": join_ordered(row.get("transcript", "") for row in group),
        "guard_roles": join_ordered(
            role
            for row in group
            for role in row.get("guard_roles", "").split(";")
            if role
        ),
        "source_candidate_ids": join_ordered(row.get("candidate_id", "") for row in group),
        "source_candidate_count": str(len(group)),
        "safe_rows": str(count_role(group, "safe")),
        "regression_review_rows": str(count_role(group, "regression_review")),
        "calibration_rows": str(count_role(group, "calibration")),
        "terminal_sides": join_ordered(row.get("terminal_side", "") for row in group),
        "terminal_records": join_ordered(row.get("terminal_record", "") for row in group),
        "terminal_actions": join_ordered(row.get("terminal_action", "") for row in group),
        "min_gap_bases": str(min(gaps) if gaps else 0),
        "max_gap_bases": str(max(gaps) if gaps else 0),
        "max_extension_bases": str(max(extension_bases) if extension_bases else 0),
        "min_path_edge_count": str(min(edge_counts) if edge_counts else 0),
        "walk_ks": join_ordered(row.get("walk_k", "") for row in group),
        "extended_len": str(len(seq)),
        "sequence_md5": hashlib.md5(seq.encode("ascii")).hexdigest(),
        "fasta_record_name": "",
        "selection_reason": selection_reason(args),
        "_sequence": seq,
    }


def selection_reason(args: argparse.Namespace) -> str:
    return (
        f"safe_rows>={args.min_safe_rows};"
        f"candidate_rows>={args.min_candidate_rows};"
        "exact_sequence_dedup"
    )


def selected_sort_key(row: dict[str, str]) -> tuple[int, int, int, int, str]:
    return (
        -parse_int(row.get("safe_rows", "0")),
        -parse_int(row.get("source_candidate_count", "0")),
        -parse_int(row.get("max_extension_bases", "0")),
        -parse_int(row.get("extended_len", "0")),
        row.get("sequence_md5", ""),
    )


def summary_row(
    rows: list[dict[str, str]],
    walk_rows: list[dict[str, str]],
    missing_fasta_rows: int,
    groups: dict[str, list[dict[str, str]]],
    selected: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    top = selected[0] if selected else {}
    rejected_no_safe = sum(
        len(group) >= args.min_candidate_rows
        and count_role(group, "safe") < args.min_safe_rows
        for group in groups.values()
    )
    rejected_short = sum(len(group) < args.min_candidate_rows for group in groups.values())
    return {
        "input_rows": str(len(rows)),
        "walk_candidate_rows": str(len(walk_rows)),
        "missing_fasta_rows": str(missing_fasta_rows),
        "candidate_sequences": str(len(groups)),
        "selected_rows": str(len(selected)),
        "selected_safe_rows": str(count_selected_role(selected, "safe")),
        "selected_regression_review_rows": str(
            count_selected_role(selected, "regression_review")
        ),
        "selected_calibration_rows": str(count_selected_role(selected, "calibration")),
        "duplicate_candidate_rows": str(len(walk_rows) - len(groups)),
        "rejected_no_safe_sequences": str(rejected_no_safe),
        "rejected_short_groups": str(rejected_short),
        "min_safe_rows": str(args.min_safe_rows),
        "min_candidate_rows": str(args.min_candidate_rows),
        "top_selected_id": top.get("selected_id", ""),
        "top_gene": top.get("gene_id", ""),
        "top_transcripts": top.get("transcripts", ""),
        "top_source_candidate_count": top.get("source_candidate_count", ""),
        "top_extended_len": top.get("extended_len", ""),
        "selected_out": str(args.out),
        "fasta_out": str(args.fasta_out or ""),
    }


def count_role(group: list[dict[str, str]], role: str) -> int:
    return sum(role in row.get("guard_roles", "").split(";") for row in group)


def count_selected_role(rows: list[dict[str, str]], role: str) -> int:
    return sum(role in row.get("guard_roles", "").split(";") for row in rows)


def join_ordered(values) -> str:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        if value and value not in seen:
            seen.add(value)
            out.append(value)
    return ";".join(out)


def read_fasta_by_name(path: Path) -> dict[str, FastaRecord]:
    return {record.name: record for record in read_fasta(path)}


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


def write_fasta(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for row in rows:
            seq = row.get("_sequence", "")
            if not seq:
                continue
            header = (
                f"{row['selected_id']} len={len(seq)}"
                f" selected_partial_terminal_walk=true"
                f" label={row.get('label', '')}"
                f" gene_id={row.get('gene_id', '')}"
                f" transcripts={row.get('transcripts', '')}"
                f" source_candidate_ids={row.get('source_candidate_ids', '')}"
                f" guard_roles={row.get('guard_roles', '')}"
            )
            handle.write(f">{header}\n")
            for offset in range(0, len(seq), 80):
                handle.write(seq[offset : offset + 80] + "\n")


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
