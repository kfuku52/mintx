#!/usr/bin/env python3
"""Materialize ordered terminal-extension stitches as replay FASTA records."""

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
    "transcripts",
    "stitch_parts",
    "part_count",
    "overlap_profile",
    "min_overlap_bases",
    "min_observed_overlap",
    "stitched_len",
    "added_bases",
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
    "missing_part_rows",
    "short_overlap_rows",
    "duplicate_rows",
    "top_gene",
    "top_transcripts",
    "top_parts",
    "top_stitched_len",
    "top_min_observed_overlap",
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


@dataclass(frozen=True)
class StitchPart:
    token: str
    name: str
    seq: str


@dataclass(frozen=True)
class StitchResult:
    seq: str
    overlaps: list[int]
    reject_reason: str = ""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--terminal-extensions", required=True, type=Path)
    parser.add_argument("--selected", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--applied-out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--record-prefix", default="partial_terminal_stitch")
    args = parser.parse_args()

    records = read_fasta(args.component_fasta)
    selected_rows = read_tsv(args.selected)
    terminal_extensions = read_tsv(args.terminal_extensions)
    output, applied = materialize(records, terminal_extensions, selected_rows, args)
    write_fasta(args.out, output)
    write_tsv(args.applied_out, applied, APPLIED_FIELDS)
    write_tsv(args.summary_out, [summary_row(records, selected_rows, output, applied, args)], SUMMARY_FIELDS)
    return 0


def materialize(
    records: list[FastaRecord],
    terminal_extensions: list[dict[str, str]],
    selected_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> tuple[list[FastaRecord], list[dict[str, str]]]:
    by_name = {record.name: record for record in records}
    extension_parts = extension_part_map(terminal_extensions, by_name)
    seen_sequences = {record.seq for record in records}
    used_names = set(by_name)
    output = list(records)
    applied: list[dict[str, str]] = []
    applied_count = 0

    for row in selected_rows:
        parts, missing = resolve_parts(row.get("stitch_parts", ""), by_name, extension_parts)
        if missing:
            applied.append(report_row(row, "", "missing_part", "", "", f"missing_part:{missing}"))
            continue
        min_overlap = parse_int(row.get("min_overlap_bases", "1"))
        result = stitch_parts(parts, min_overlap)
        if result.reject_reason:
            applied.append(
                report_row(
                    row,
                    "",
                    "short_overlap",
                    overlap_profile(result.overlaps),
                    min_observed_overlap(result.overlaps),
                    result.reject_reason,
                )
            )
            continue
        if result.seq in seen_sequences:
            applied.append(
                report_row(
                    row,
                    "",
                    "duplicate",
                    overlap_profile(result.overlaps),
                    min_observed_overlap(result.overlaps),
                    "exact_duplicate",
                )
            )
            continue
        applied_count += 1
        output_name = next_output_name(args.record_prefix, applied_count, used_names)
        used_names.add(output_name)
        seen_sequences.add(result.seq)
        output.append(FastaRecord(stitched_header(output_name, row, result), result.seq))
        applied.append(
            report_row(
                row,
                output_name,
                "applied",
                overlap_profile(result.overlaps),
                min_observed_overlap(result.overlaps),
                "",
                stitched_len=len(result.seq),
                added_bases=len(result.seq),
            )
        )
    return output, applied


def extension_part_map(
    terminal_extensions: list[dict[str, str]],
    component_records: dict[str, FastaRecord],
) -> dict[str, StitchPart]:
    out: dict[str, StitchPart] = {}
    for row in terminal_extensions:
        if row.get("status") != "candidate":
            continue
        candidate_id = row.get("candidate_id", "")
        terminal_name = row.get("terminal_record", "")
        terminal = component_records.get(terminal_name)
        if not candidate_id or terminal is None:
            continue
        extension = row.get("extension_sequence", "").upper()
        if not extension:
            continue
        side = row.get("terminal_side", "")
        seq = extension + terminal.seq if side == "left" else terminal.seq + extension
        out[candidate_id] = StitchPart(f"extension:{candidate_id}", candidate_id, seq)
    return out


def resolve_parts(
    raw: str,
    component_records: dict[str, FastaRecord],
    extension_parts: dict[str, StitchPart],
) -> tuple[list[StitchPart], str]:
    parts: list[StitchPart] = []
    for token in [part.strip() for part in raw.split(";") if part.strip()]:
        kind, _, name = token.partition(":")
        if not name:
            kind = "record"
            name = token
        if kind == "record":
            record = component_records.get(name)
            if record is None:
                return [], token
            parts.append(StitchPart(token, name, record.seq))
        elif kind == "extension":
            part = extension_parts.get(name)
            if part is None:
                return [], token
            parts.append(part)
        else:
            return [], token
    return parts, ""


def stitch_parts(parts: list[StitchPart], min_overlap: int) -> StitchResult:
    if not parts:
        return StitchResult("", [], "empty_parts")
    seq = parts[0].seq
    overlaps: list[int] = []
    for part in parts[1:]:
        overlap = suffix_prefix_overlap(seq, part.seq)
        overlaps.append(overlap)
        if overlap < min_overlap:
            return StitchResult(
                seq,
                overlaps,
                f"overlap_below_min:{parts[len(overlaps) - 1].name}->{part.name}:{overlap}",
            )
        seq += part.seq[overlap:]
    return StitchResult(seq, overlaps)


def suffix_prefix_overlap(left: str, right: str) -> int:
    limit = min(len(left), len(right))
    for overlap in range(limit, 0, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


def report_row(
    row: dict[str, str],
    output_name: str,
    status: str,
    overlaps: str,
    min_overlap: str,
    reject_reason: str,
    *,
    stitched_len: int = 0,
    added_bases: int = 0,
) -> dict[str, str]:
    return {
        "applied_id": output_name,
        "status": status,
        "selected_id": row.get("selected_id", ""),
        "label": row.get("label", ""),
        "gene_id": row.get("gene_id", ""),
        "transcripts": row.get("transcripts", ""),
        "stitch_parts": row.get("stitch_parts", ""),
        "part_count": str(len([part for part in row.get("stitch_parts", "").split(";") if part])),
        "overlap_profile": overlaps,
        "min_overlap_bases": row.get("min_overlap_bases", ""),
        "min_observed_overlap": min_overlap,
        "stitched_len": str(stitched_len),
        "added_bases": str(added_bases),
        "output_record_name": output_name,
        "reject_reason": reject_reason,
    }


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
    input_bases = sum(len(record.seq) for record in input_records)
    output_bases = sum(len(record.seq) for record in output_records)
    return {
        "input_records": str(len(input_records)),
        "input_bases": str(input_bases),
        "selected_rows": str(len(selected_rows)),
        "applied_rows": str(counts.get("applied", 0)),
        "output_records": str(len(output_records)),
        "output_bases": str(output_bases),
        "added_records": str(len(output_records) - len(input_records)),
        "added_bases": str(output_bases - input_bases),
        "missing_part_rows": str(counts.get("missing_part", 0)),
        "short_overlap_rows": str(counts.get("short_overlap", 0)),
        "duplicate_rows": str(counts.get("duplicate", 0)),
        "top_gene": top.get("gene_id", ""),
        "top_transcripts": top.get("transcripts", ""),
        "top_parts": top.get("stitch_parts", ""),
        "top_stitched_len": top.get("stitched_len", ""),
        "top_min_observed_overlap": top.get("min_observed_overlap", ""),
        "out": str(args.out),
        "applied_out": str(args.applied_out),
    }


def stitched_header(output_name: str, row: dict[str, str], result: StitchResult) -> str:
    return (
        f"{output_name} len={len(result.seq)}"
        f" materialized_partial_terminal_stitch=true"
        f" selected_id={row.get('selected_id', '')}"
        f" label={row.get('label', '')}"
        f" gene_id={row.get('gene_id', '')}"
        f" transcripts={row.get('transcripts', '')}"
        f" overlap_profile={overlap_profile(result.overlaps)}"
        f" parts={row.get('stitch_parts', '')}"
    )


def overlap_profile(overlaps: list[int]) -> str:
    return ";".join(str(overlap) for overlap in overlaps)


def min_observed_overlap(overlaps: list[int]) -> str:
    return str(min(overlaps)) if overlaps else ""


def next_output_name(prefix: str, start_index: int, used_names: set[str]) -> str:
    idx = start_index
    while True:
        name = f"{prefix}_{idx}"
        if name not in used_names:
            return name
        idx += 1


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


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for offset in range(0, len(record.seq), 80):
                handle.write(record.seq[offset : offset + 80] + "\n")


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except ValueError:
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
