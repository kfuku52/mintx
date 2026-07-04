#!/usr/bin/env python3
"""Summarize truth-free carrier-branch duplication for terminal branch replays."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path


DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

OUT_FIELDS = [
    "applied_id",
    "applied_status",
    "proxy_recommendation",
    "bridge_id",
    "gene_id",
    "transcripts",
    "terminal_record",
    "terminal_side",
    "output_record",
    "source_bases",
    "branch_bases",
    "extension_bases",
    "selected_terminal_extension_bases",
    "branch_kmers",
    "branch_novel_kmers",
    "branch_novel_kmer_fraction",
    "containing_records",
    "best_carrier_record",
    "best_carrier_orientation",
    "best_carrier_source_offset",
    "best_carrier_extension_match_bases",
    "best_carrier_extension_match_fraction",
    "best_carrier_available_extension_bases",
    "carrier_duplicate_extension",
]

SUMMARY_FIELDS = [
    "applied_rows",
    "compared_rows",
    "carrier_duplicate_extension_rows",
    "carrier_duplicate_extension_records",
    "branch_novel_kmer_rows",
    "requires_branch_validation_rows",
    "missing_sequence_rows",
    "mean_best_carrier_extension_match_fraction",
    "max_branch_novel_kmers",
    "applied",
    "source_fasta",
    "branch_fasta",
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
class CarrierMatch:
    record: str = ""
    orientation: str = ""
    source_offset: int = -1
    match_bases: int = 0
    available_extension_bases: int = 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--applied", required=True, type=Path)
    parser.add_argument("--source-fasta", required=True, type=Path)
    parser.add_argument("--branch-fasta", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")

    applied_rows = read_tsv(args.applied)
    source_records = {record.name: record for record in read_fasta(args.source_fasta)}
    branch_records = {record.name: record for record in read_fasta(args.branch_fasta)}
    input_kmers = set()
    for record in source_records.values():
        input_kmers.update(kmers(record.seq, args.k))

    out_rows = [
        proxy_row(row, source_records, branch_records, input_kmers, args.k)
        for row in applied_rows
        if row.get("status", "") == "applied"
    ]
    write_tsv(args.out, out_rows, OUT_FIELDS)
    write_tsv(args.summary_out, [summary_row(out_rows, args)], SUMMARY_FIELDS)
    return 0


def proxy_row(
    applied: dict[str, str],
    source_records: dict[str, FastaRecord],
    branch_records: dict[str, FastaRecord],
    input_kmers: set[str],
    k: int,
) -> dict[str, str]:
    terminal_record = applied.get("terminal_record", "")
    output_record = applied.get("output_record", "")
    terminal_side = applied.get("terminal_side", "")
    source = source_records.get(terminal_record)
    branch = branch_records.get(output_record)
    if source is None or branch is None:
        return missing_row(applied)
    extension = branch_extension(source.seq, branch.seq, terminal_side)
    branch_kmers = kmers(branch.seq, k)
    novel_kmers = branch_kmers - input_kmers
    carriers = parse_containing_records(applied.get("selected_component_containing_records", ""))
    best = best_carrier_match(
        source.seq,
        extension,
        terminal_side,
        carriers,
        source_records,
    )
    duplicate = bool(extension) and best.match_bases == len(extension)
    recommendation = proxy_recommendation(extension, duplicate, novel_kmers)
    return {
        "applied_id": applied.get("applied_id", ""),
        "applied_status": applied.get("status", ""),
        "proxy_recommendation": recommendation,
        "bridge_id": applied.get("bridge_id", ""),
        "gene_id": applied.get("gene_id", ""),
        "transcripts": applied.get("transcripts", ""),
        "terminal_record": terminal_record,
        "terminal_side": terminal_side,
        "output_record": output_record,
        "source_bases": str(len(source.seq)),
        "branch_bases": str(len(branch.seq)),
        "extension_bases": str(len(extension)),
        "selected_terminal_extension_bases": applied.get("selected_terminal_extension_bases", ""),
        "branch_kmers": str(len(branch_kmers)),
        "branch_novel_kmers": str(len(novel_kmers)),
        "branch_novel_kmer_fraction": format_float(
            len(novel_kmers) / len(branch_kmers) if branch_kmers else 0.0
        ),
        "containing_records": ";".join(carrier.record for carrier in carriers),
        "best_carrier_record": best.record,
        "best_carrier_orientation": best.orientation,
        "best_carrier_source_offset": str(best.source_offset) if best.source_offset >= 0 else "",
        "best_carrier_extension_match_bases": str(best.match_bases),
        "best_carrier_extension_match_fraction": format_float(
            best.match_bases / len(extension) if extension else 0.0
        ),
        "best_carrier_available_extension_bases": str(best.available_extension_bases),
        "carrier_duplicate_extension": "true" if duplicate else "false",
    }


def missing_row(applied: dict[str, str]) -> dict[str, str]:
    return {
        "applied_id": applied.get("applied_id", ""),
        "applied_status": applied.get("status", ""),
        "proxy_recommendation": "missing_sequence",
        "bridge_id": applied.get("bridge_id", ""),
        "gene_id": applied.get("gene_id", ""),
        "transcripts": applied.get("transcripts", ""),
        "terminal_record": applied.get("terminal_record", ""),
        "terminal_side": applied.get("terminal_side", ""),
        "output_record": applied.get("output_record", ""),
    }


def proxy_recommendation(
    extension: str,
    duplicate: bool,
    novel_kmers: set[str],
) -> str:
    if not extension:
        return "missing_extension"
    if duplicate and not novel_kmers:
        return "reject_existing_carrier_branch"
    return "requires_branch_validation"


def branch_extension(source_seq: str, branch_seq: str, terminal_side: str) -> str:
    if terminal_side == "right" and branch_seq.startswith(source_seq):
        return branch_seq[len(source_seq) :]
    if terminal_side == "left" and branch_seq.endswith(source_seq):
        return branch_seq[: -len(source_seq)]
    return ""


@dataclass(frozen=True)
class ContainingRecord:
    record: str
    orientation: str
    offset: int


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


def best_carrier_match(
    source_seq: str,
    extension: str,
    terminal_side: str,
    carriers: list[ContainingRecord],
    source_records: dict[str, FastaRecord],
) -> CarrierMatch:
    best = CarrierMatch()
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


def oriented_sequence(seq: str, orientation: str) -> str:
    return reverse_complement(seq) if orientation == "-" else seq


def reverse_complement(seq: str) -> str:
    return seq.translate(DNA_COMPLEMENT)[::-1].upper()


def summary_row(rows: list[dict[str, str]], args: argparse.Namespace) -> dict[str, str]:
    fractions = [
        parse_float(row.get("best_carrier_extension_match_fraction", "0"))
        for row in rows
        if row.get("proxy_recommendation", "") != "missing_sequence"
    ]
    duplicate_records = [
        row.get("output_record", "")
        for row in rows
        if row.get("carrier_duplicate_extension", "") == "true"
    ]
    return {
        "applied_rows": str(len(rows)),
        "compared_rows": str(len(fractions)),
        "carrier_duplicate_extension_rows": str(len(duplicate_records)),
        "carrier_duplicate_extension_records": ";".join(duplicate_records),
        "branch_novel_kmer_rows": str(
            sum(parse_int(row.get("branch_novel_kmers", "0")) > 0 for row in rows)
        ),
        "requires_branch_validation_rows": str(
            sum(row.get("proxy_recommendation", "") == "requires_branch_validation" for row in rows)
        ),
        "missing_sequence_rows": str(
            sum(row.get("proxy_recommendation", "") == "missing_sequence" for row in rows)
        ),
        "mean_best_carrier_extension_match_fraction": format_float(
            sum(fractions) / len(fractions) if fractions else 0.0
        ),
        "max_branch_novel_kmers": str(
            max((parse_int(row.get("branch_novel_kmers", "0")) for row in rows), default=0)
        ),
        "applied": str(args.applied),
        "source_fasta": str(args.source_fasta),
        "branch_fasta": str(args.branch_fasta),
        "out": str(args.out),
    }


def kmers(seq: str, k: int) -> set[str]:
    if len(seq) < k:
        return set()
    return {seq[idx : idx + k] for idx in range(0, len(seq) - k + 1)}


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
