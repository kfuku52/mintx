#!/usr/bin/env python3
"""Classify selected terminal extensions against existing carrier branches."""

from __future__ import annotations

import argparse
import csv
import hashlib
from dataclasses import dataclass
from pathlib import Path


DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

OUT_FIELDS = [
    "bridge_id",
    "signature_recommendation",
    "signature_reason",
    "gene_id",
    "transcripts",
    "terminal_record",
    "terminal_side",
    "target_record",
    "source_kind",
    "target_kind",
    "materialization_ready",
    "selected_terminal_extension_bases",
    "selected_terminal_extension_sequence_sha1",
    "selected_terminal_extension_sequence",
    "selected_terminal_extension_read_unsupported_kmers",
    "selected_terminal_extension_read_support_fraction",
    "selected_component_contained",
    "selected_component_novel_kmers",
    "selected_component_containing_records",
    "best_carrier_record",
    "best_carrier_orientation",
    "best_carrier_source_offset",
    "best_carrier_extension_match_bases",
    "best_carrier_extension_match_fraction",
    "best_carrier_available_extension_bases",
    "carrier_duplicate_selected_extension",
]

SUMMARY_FIELDS = [
    "bridge_rows",
    "surface_rows",
    "ready_rows",
    "not_ready_rows",
    "carrier_duplicate_selected_extension_rows",
    "source_signature_candidate_rows",
    "needs_extension_support_review_rows",
    "needs_component_review_rows",
    "missing_source_sequence_rows",
    "missing_selected_terminal_extension_rows",
    "max_selected_terminal_extension_bases",
    "mean_best_carrier_extension_match_fraction",
    "gene_id_filter",
    "terminal_record_filter",
    "transcript_filter",
    "bridges",
    "source_fasta",
    "out",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


@dataclass(frozen=True)
class ContainingRecord:
    record: str
    orientation: str
    offset: int


@dataclass(frozen=True)
class CarrierMatch:
    record: str = ""
    orientation: str = ""
    source_offset: int = -1
    match_bases: int = 0
    available_extension_bases: int = 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bridges", required=True, type=Path)
    parser.add_argument("--source-fasta", required=True, type=Path)
    parser.add_argument("--gene-id", action="append", default=[])
    parser.add_argument("--terminal-record", action="append", default=[])
    parser.add_argument("--transcript", action="append", default=[])
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--max-selected-extension-unsupported-kmers", type=int, default=0)
    parser.add_argument("--min-selected-extension-support-fraction", type=float, default=1.0)
    parser.add_argument("--max-selected-component-novel-kmers", type=int, default=0)
    args = parser.parse_args()

    if args.max_selected_extension_unsupported_kmers < 0:
        parser.error("--max-selected-extension-unsupported-kmers must be non-negative")
    if not 0.0 <= args.min_selected_extension_support_fraction <= 1.0:
        parser.error("--min-selected-extension-support-fraction must be in [0, 1]")
    if args.max_selected_component_novel_kmers < 0:
        parser.error("--max-selected-component-novel-kmers must be non-negative")

    bridge_rows = read_tsv(args.bridges)
    source_records = {record.name: record for record in read_fasta(args.source_fasta)}
    out_rows = [
        surface_row(row, source_records, args)
        for row in bridge_rows
        if row_matches_filters(row, args)
    ]
    write_tsv(args.out, out_rows, OUT_FIELDS)
    write_tsv(args.summary_out, [summary_row(bridge_rows, out_rows, args)], SUMMARY_FIELDS)
    return 0


def surface_row(
    bridge: dict[str, str],
    source_records: dict[str, FastaRecord],
    args: argparse.Namespace,
) -> dict[str, str]:
    terminal_record = terminal_component_record(bridge)
    terminal_side = bridge.get("terminal_boundary_side", "")
    source = source_records.get(terminal_record)
    selected_extension = selected_terminal_extension(bridge, source.seq if source else "")
    carriers = parse_containing_records(bridge.get("selected_component_containing_records", ""))
    best = best_carrier_match(
        source.seq if source else "",
        selected_extension,
        terminal_side,
        carriers,
        source_records,
    )
    duplicate = bool(selected_extension) and best.match_bases == len(selected_extension)
    recommendation, reason = recommendation_for_row(
        bridge,
        source,
        selected_extension,
        duplicate,
        args,
    )
    return {
        "bridge_id": bridge.get("bridge_id", ""),
        "signature_recommendation": recommendation,
        "signature_reason": reason,
        "gene_id": bridge.get("gene_id", ""),
        "transcripts": bridge.get("transcripts", ""),
        "terminal_record": terminal_record,
        "terminal_side": terminal_side,
        "target_record": mate_component_record(bridge),
        "source_kind": bridge.get("source_kind", ""),
        "target_kind": bridge.get("target_kind", ""),
        "materialization_ready": bridge.get("materialization_ready", ""),
        "selected_terminal_extension_bases": bridge.get("selected_terminal_extension_bases", ""),
        "selected_terminal_extension_sequence_sha1": sha1(selected_extension),
        "selected_terminal_extension_sequence": selected_extension,
        "selected_terminal_extension_read_unsupported_kmers": bridge.get(
            "selected_terminal_extension_read_unsupported_kmers", ""
        ),
        "selected_terminal_extension_read_support_fraction": bridge.get(
            "selected_terminal_extension_read_support_fraction", ""
        ),
        "selected_component_contained": bridge.get("selected_component_contained", ""),
        "selected_component_novel_kmers": bridge.get("selected_component_novel_kmers", ""),
        "selected_component_containing_records": bridge.get("selected_component_containing_records", ""),
        "best_carrier_record": best.record,
        "best_carrier_orientation": best.orientation,
        "best_carrier_source_offset": str(best.source_offset) if best.source_offset >= 0 else "",
        "best_carrier_extension_match_bases": str(best.match_bases),
        "best_carrier_extension_match_fraction": format_float(
            best.match_bases / len(selected_extension) if selected_extension else 0.0
        ),
        "best_carrier_available_extension_bases": str(best.available_extension_bases),
        "carrier_duplicate_selected_extension": "true" if duplicate else "false",
    }


def recommendation_for_row(
    bridge: dict[str, str],
    source: FastaRecord | None,
    selected_extension: str,
    duplicate: bool,
    args: argparse.Namespace,
) -> tuple[str, str]:
    if bridge.get("materialization_ready", "") != "true":
        return "not_ready", "materialization_ready_false"
    if source is None:
        return "missing_source_sequence", "terminal_record_not_found"
    if not selected_extension:
        return "missing_selected_terminal_extension", "selected_extension_empty"
    if duplicate:
        return "carrier_duplicate_selected_extension", "selected_extension_matches_carrier"
    if (
        parse_int(bridge.get("selected_terminal_extension_read_unsupported_kmers", "0"))
        > args.max_selected_extension_unsupported_kmers
    ):
        return "needs_extension_support_review", "selected_extension_unsupported_kmers"
    if (
        parse_float(bridge.get("selected_terminal_extension_read_support_fraction", "0"))
        < args.min_selected_extension_support_fraction
    ):
        return "needs_extension_support_review", "selected_extension_low_support_fraction"
    if bridge.get("selected_component_contained", "") != "true":
        return "needs_component_review", "selected_component_not_contained"
    if (
        parse_int(bridge.get("selected_component_novel_kmers", "0"))
        > args.max_selected_component_novel_kmers
    ):
        return "needs_component_review", "selected_component_novel_kmers"
    return "source_signature_candidate", "selected_extension_not_in_carrier"


def selected_terminal_extension(bridge: dict[str, str], source_seq: str) -> str:
    if not source_seq:
        return ""
    full_sequence = (bridge.get("bridge_sequence", "") or bridge.get("selected_sequence", "")).upper()
    extension_bases = parse_int(bridge.get("selected_terminal_extension_bases", "0"))
    if extension_bases <= 0:
        return ""
    terminal_side = bridge.get("terminal_boundary_side", "")
    if terminal_side == "right" and full_sequence.startswith(source_seq):
        return full_sequence[len(source_seq) : len(source_seq) + extension_bases]
    if terminal_side == "left" and full_sequence.endswith(source_seq):
        prefix = full_sequence[: -len(source_seq)]
        return prefix[-extension_bases:]
    return ""


def best_carrier_match(
    source_seq: str,
    extension: str,
    terminal_side: str,
    carriers: list[ContainingRecord],
    source_records: dict[str, FastaRecord],
) -> CarrierMatch:
    best = CarrierMatch()
    if not source_seq or not extension:
        return best
    for carrier in carriers:
        record = source_records.get(carrier.record)
        if record is None:
            continue
        carrier_seq = oriented_sequence(record.seq, carrier.orientation)
        source_offset = carrier_seq.find(source_seq)
        if source_offset < 0 and carrier.offset >= 0:
            source_offset = carrier.offset
        if source_offset < 0:
            continue
        candidate = carrier_extension(carrier_seq, source_offset, len(source_seq), terminal_side)
        match_bases = matching_extension_bases(extension, candidate, terminal_side)
        current = CarrierMatch(
            record=carrier.record,
            orientation=carrier.orientation,
            source_offset=source_offset,
            match_bases=match_bases,
            available_extension_bases=len(candidate),
        )
        if current.match_bases > best.match_bases:
            best = current
    return best


def carrier_extension(
    carrier_seq: str,
    source_offset: int,
    source_bases: int,
    terminal_side: str,
) -> str:
    if terminal_side == "right":
        return carrier_seq[source_offset + source_bases :]
    if terminal_side == "left":
        return carrier_seq[:source_offset]
    return ""


def matching_extension_bases(extension: str, carrier_extension_seq: str, terminal_side: str) -> int:
    if terminal_side == "right":
        count = 0
        for left, right in zip(extension, carrier_extension_seq):
            if left != right:
                break
            count += 1
        return count
    if terminal_side == "left":
        count = 0
        for left, right in zip(reversed(extension), reversed(carrier_extension_seq)):
            if left != right:
                break
            count += 1
        return count
    return 0


def row_matches_filters(row: dict[str, str], args: argparse.Namespace) -> bool:
    if args.gene_id and row.get("gene_id", "") not in set(args.gene_id):
        return False
    terminal_record = terminal_component_record(row)
    if args.terminal_record and terminal_record not in set(args.terminal_record):
        return False
    if args.transcript:
        transcripts = set(split_semicolon(row.get("transcripts", "")))
        if not transcripts.intersection(args.transcript):
            return False
    return True


def summary_row(
    bridge_rows: list[dict[str, str]],
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    fractions = [
        parse_float(row.get("best_carrier_extension_match_fraction", "0"))
        for row in rows
        if row.get("materialization_ready", "") == "true"
    ]
    return {
        "bridge_rows": str(len(bridge_rows)),
        "surface_rows": str(len(rows)),
        "ready_rows": str(sum(row.get("materialization_ready", "") == "true" for row in rows)),
        "not_ready_rows": count_recommendation(rows, "not_ready"),
        "carrier_duplicate_selected_extension_rows": count_recommendation(
            rows, "carrier_duplicate_selected_extension"
        ),
        "source_signature_candidate_rows": count_recommendation(
            rows, "source_signature_candidate"
        ),
        "needs_extension_support_review_rows": count_recommendation(
            rows, "needs_extension_support_review"
        ),
        "needs_component_review_rows": count_recommendation(rows, "needs_component_review"),
        "missing_source_sequence_rows": count_recommendation(rows, "missing_source_sequence"),
        "missing_selected_terminal_extension_rows": count_recommendation(
            rows, "missing_selected_terminal_extension"
        ),
        "max_selected_terminal_extension_bases": str(
            max((parse_int(row.get("selected_terminal_extension_bases", "0")) for row in rows), default=0)
        ),
        "mean_best_carrier_extension_match_fraction": format_float(
            sum(fractions) / len(fractions) if fractions else 0.0
        ),
        "gene_id_filter": ";".join(args.gene_id),
        "terminal_record_filter": ";".join(args.terminal_record),
        "transcript_filter": ";".join(args.transcript),
        "bridges": str(args.bridges),
        "source_fasta": str(args.source_fasta),
        "out": str(args.out),
    }


def count_recommendation(rows: list[dict[str, str]], recommendation: str) -> str:
    return str(sum(row.get("signature_recommendation", "") == recommendation for row in rows))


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


def parse_containing_records(raw: str) -> list[ContainingRecord]:
    records = []
    for part in raw.split(";"):
        if not part:
            continue
        try:
            record, orientation, offset_raw = part.rsplit(":", 2)
        except ValueError:
            continue
        records.append(ContainingRecord(record, orientation, parse_int(offset_raw, -1)))
    return records


def oriented_sequence(seq: str, orientation: str) -> str:
    return reverse_complement(seq) if orientation == "-" else seq


def reverse_complement(seq: str) -> str:
    return seq.translate(DNA_COMPLEMENT)[::-1].upper()


def split_semicolon(raw: str) -> list[str]:
    return [part for part in raw.split(";") if part]


def sha1(seq: str) -> str:
    return hashlib.sha1(seq.encode()).hexdigest() if seq else ""


def parse_int(raw: str, default: int = 0) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return default


def parse_float(raw: str) -> float:
    try:
        return float(raw)
    except (TypeError, ValueError):
        return 0.0


def format_float(value: float) -> str:
    return f"{value:.15g}"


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
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


if __name__ == "__main__":
    raise SystemExit(main())
