#!/usr/bin/env python3
"""Summarize paired-read evidence next to a terminal source branch."""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from probe_partial_terminal_walk_extensions import (
    FastaRecord,
    read_fasta,
    reverse_complement,
)


PAIR_FIELDS = [
    "candidate_id",
    "classification",
    "label",
    "gene_id",
    "transcript",
    "terminal_record",
    "terminal_side",
    "boundary_kmers",
    "anchor_pair_count",
    "mate_read_count",
    "mate_read_names",
    "mate_sequence_bases",
    "mate_sequence",
    "mate_kmers",
    "source_signature_kmers",
    "source_signature_hits",
    "component_novel_kmers",
    "component_existing_kmers",
    "carrier_records",
    "carrier_extension_kmers",
    "carrier_extension_hits",
    "carrier_extension_hit_fraction",
    "best_carrier_record",
    "best_carrier_orientation",
    "best_carrier_match_bases",
    "best_carrier_match_fraction",
    "selection_reason",
]

SUMMARY_FIELDS = [
    "label",
    "gene_id_filter",
    "transcript_filter",
    "terminal_record_filter",
    "terminal_side",
    "boundary_kmers",
    "pair_window_rows",
    "anchor_pairs",
    "mate_sequence_rows",
    "source_signature_candidate_rows",
    "noncarrier_mate_candidate_rows",
    "component_novel_candidate_rows",
    "carrier_explained_rows",
    "max_source_signature_hits",
    "max_component_novel_kmers",
    "max_carrier_extension_hit_fraction",
    "max_best_carrier_match_fraction",
    "min_source_signature_hits",
    "max_carrier_match_fraction",
    "kmer",
    "terminal_pair_windows",
    "component_fasta",
    "left_reads",
    "right_reads",
    "carrier_records",
    "out",
]


@dataclass(frozen=True)
class PairRead:
    name: str
    seq: str


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--terminal-pair-windows", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--gene-id")
    parser.add_argument("--transcript")
    parser.add_argument("--terminal-record", required=True)
    parser.add_argument(
        "--carrier-record",
        action="append",
        default=[],
        help="existing carrier branch record used to explain mate-read sequence; repeatable",
    )
    parser.add_argument("-k", "--kmer", type=int, default=25)
    parser.add_argument("--min-source-signature-hits", type=int, default=1)
    parser.add_argument("--max-carrier-match-fraction", type=float, default=0.8)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    args = parser.parse_args()

    if args.kmer <= 0:
        parser.error("--kmer must be positive")
    if args.min_source_signature_hits < 0:
        parser.error("--min-source-signature-hits must be non-negative")
    if not 0 <= args.max_carrier_match_fraction <= 1:
        parser.error("--max-carrier-match-fraction must be in [0, 1]")

    records = read_fasta(args.component_fasta)
    record_by_name = {record.name: record for record in records}
    terminal = record_by_name.get(args.terminal_record)
    if terminal is None:
        raise SystemExit(f"missing terminal record: {args.terminal_record}")
    carriers = [
        record_by_name[name]
        for name in args.carrier_record
        if name in record_by_name
    ]
    rows = filtered_pair_window_rows(read_tsv(args.terminal_pair_windows), args)
    left_reads = read_fastq(args.left)
    right_reads = read_fastq(args.right)
    component_kmers = all_component_kmers(records, args.kmer)
    source_signature = source_signature_kmers(terminal, carriers, args.kmer)
    carrier_extensions = carrier_extension_sequences(terminal, carriers, rows)
    candidates, anchor_pairs = mate_candidates(
        rows,
        left_reads,
        right_reads,
        records,
        carriers,
        carrier_extensions,
        component_kmers,
        source_signature,
        args,
    )
    candidates.sort(key=candidate_sort_key)
    for index, row in enumerate(candidates, start=1):
        row["candidate_id"] = f"terminal_source_pair_candidate_{index}"

    write_tsv(args.out, candidates, PAIR_FIELDS)
    write_tsv(
        args.summary_out,
        [
            summary_row(
                rows,
                candidates,
                anchor_pairs,
                carriers,
                args,
            )
        ],
        SUMMARY_FIELDS,
    )
    return 0


def filtered_pair_window_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    return [
        row
        for row in rows
        if row.get("status") == "terminal_pair_window_candidate"
        and row.get("terminal_record") == args.terminal_record
        and (not args.gene_id or row.get("gene_id") == args.gene_id)
        and (not args.transcript or row.get("transcript") == args.transcript)
        and row.get("boundary_kmer", "")
    ]


def mate_candidates(
    rows: list[dict[str, str]],
    left_reads: list[PairRead],
    right_reads: list[PairRead],
    component_records: list[FastaRecord],
    carriers: list[FastaRecord],
    carrier_extensions: list[tuple[str, str, str]],
    component_kmers: set[str],
    source_signature: set[str],
    args: argparse.Namespace,
) -> tuple[list[dict[str, str]], int]:
    by_sequence: dict[str, dict[str, object]] = {}
    anchor_pairs = 0
    boundary_kmers = sorted({row.get("boundary_kmer", "") for row in rows if row.get("boundary_kmer")})
    for pair_id, (left, right) in enumerate(zip(left_reads, right_reads, strict=True)):
        reads = [left, right]
        anchor_indexes = {
            index
            for index, read in enumerate(reads)
            if any(contains_oriented(read.seq, kmer) for kmer in boundary_kmers)
        }
        if not anchor_indexes:
            continue
        anchor_pairs += 1
        for index, read in enumerate(reads):
            if index in anchor_indexes:
                continue
            item = by_sequence.setdefault(
                read.seq,
                {
                    "read_names": set(),
                    "pair_ids": set(),
                },
            )
            item["read_names"].add(read.name)
            item["pair_ids"].add(pair_id)
    return [
        candidate_row(
            sequence,
            item,
            rows,
            component_records,
            carriers,
            carrier_extensions,
            component_kmers,
            source_signature,
            args,
        )
        for sequence, item in by_sequence.items()
    ], anchor_pairs


def candidate_row(
    sequence: str,
    item: dict[str, object],
    rows: list[dict[str, str]],
    component_records: list[FastaRecord],
    carriers: list[FastaRecord],
    carrier_extensions: list[tuple[str, str, str]],
    component_kmers: set[str],
    source_signature: set[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    kmers = sequence_kmers(sequence, args.kmer)
    source_hits = len(kmers & source_signature)
    component_existing = len(kmers & component_kmers)
    component_novel = len(kmers) - component_existing
    extension_kmers = {
        kmer
        for _record, _orientation, extension in carrier_extensions
        for kmer in sequence_kmers(extension, args.kmer)
    }
    carrier_extension_hits = len(kmers & extension_kmers)
    best_record, best_orientation, best_match = best_carrier_match(sequence, carriers)
    best_fraction = best_match / len(sequence) if sequence else 0.0
    extension_fraction = carrier_extension_hits / len(kmers) if kmers else 0.0
    classification = classify_candidate(
        source_hits,
        component_novel,
        best_fraction,
        args,
    )
    return {
        "candidate_id": "",
        "classification": classification,
        "label": join_ordered(row.get("label", "") for row in rows),
        "gene_id": join_ordered(row.get("gene_id", "") for row in rows),
        "transcript": join_ordered(row.get("transcript", "") for row in rows),
        "terminal_record": args.terminal_record,
        "terminal_side": join_ordered(row.get("terminal_side", "") for row in rows),
        "boundary_kmers": join_ordered(row.get("boundary_kmer", "") for row in rows),
        "anchor_pair_count": str(len(item["pair_ids"])),
        "mate_read_count": str(len(item["read_names"])),
        "mate_read_names": join_ordered(sorted(item["read_names"])),
        "mate_sequence_bases": str(len(sequence)),
        "mate_sequence": sequence,
        "mate_kmers": str(len(kmers)),
        "source_signature_kmers": str(len(source_signature)),
        "source_signature_hits": str(source_hits),
        "component_novel_kmers": str(component_novel),
        "component_existing_kmers": str(component_existing),
        "carrier_records": join_ordered(record.name for record in carriers),
        "carrier_extension_kmers": str(len(extension_kmers)),
        "carrier_extension_hits": str(carrier_extension_hits),
        "carrier_extension_hit_fraction": format_float(extension_fraction),
        "best_carrier_record": best_record,
        "best_carrier_orientation": best_orientation,
        "best_carrier_match_bases": str(best_match),
        "best_carrier_match_fraction": format_float(best_fraction),
        "selection_reason": (
            "mate_read_from_pair_with_terminal_boundary_anchor;"
            f"k={args.kmer};"
            f"source_signature_hits>={args.min_source_signature_hits};"
            f"carrier_match_fraction<={args.max_carrier_match_fraction}"
        ),
    }


def classify_candidate(
    source_hits: int,
    component_novel: int,
    best_carrier_fraction: float,
    args: argparse.Namespace,
) -> str:
    if (
        source_hits >= args.min_source_signature_hits
        and best_carrier_fraction <= args.max_carrier_match_fraction
    ):
        return "source_signature_candidate"
    if component_novel > 0 and best_carrier_fraction <= args.max_carrier_match_fraction:
        return "noncarrier_mate_candidate"
    if best_carrier_fraction > args.max_carrier_match_fraction:
        return "carrier_explained_mate"
    return "unclassified_mate"


def summary_row(
    rows: list[dict[str, str]],
    candidates: list[dict[str, str]],
    anchor_pairs: int,
    carriers: list[FastaRecord],
    args: argparse.Namespace,
) -> dict[str, str]:
    counts = Counter(row.get("classification", "") for row in candidates)
    return {
        "label": join_ordered(row.get("label", "") for row in rows),
        "gene_id_filter": args.gene_id or "",
        "transcript_filter": args.transcript or "",
        "terminal_record_filter": args.terminal_record,
        "terminal_side": join_ordered(row.get("terminal_side", "") for row in rows),
        "boundary_kmers": join_ordered(row.get("boundary_kmer", "") for row in rows),
        "pair_window_rows": str(len(rows)),
        "anchor_pairs": str(anchor_pairs),
        "mate_sequence_rows": str(len(candidates)),
        "source_signature_candidate_rows": str(counts["source_signature_candidate"]),
        "noncarrier_mate_candidate_rows": str(counts["noncarrier_mate_candidate"]),
        "component_novel_candidate_rows": str(
            sum(parse_int(row.get("component_novel_kmers", "0")) > 0 for row in candidates)
        ),
        "carrier_explained_rows": str(counts["carrier_explained_mate"]),
        "max_source_signature_hits": str(
            max((parse_int(row.get("source_signature_hits", "0")) for row in candidates), default=0)
        ),
        "max_component_novel_kmers": str(
            max((parse_int(row.get("component_novel_kmers", "0")) for row in candidates), default=0)
        ),
        "max_carrier_extension_hit_fraction": format_float(
            max((parse_float(row.get("carrier_extension_hit_fraction", "0")) for row in candidates), default=0.0)
        ),
        "max_best_carrier_match_fraction": format_float(
            max((parse_float(row.get("best_carrier_match_fraction", "0")) for row in candidates), default=0.0)
        ),
        "min_source_signature_hits": str(args.min_source_signature_hits),
        "max_carrier_match_fraction": format_float(args.max_carrier_match_fraction),
        "kmer": str(args.kmer),
        "terminal_pair_windows": str(args.terminal_pair_windows),
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "carrier_records": join_ordered(record.name for record in carriers),
        "out": str(args.out),
    }


def carrier_extension_sequences(
    terminal: FastaRecord,
    carriers: list[FastaRecord],
    rows: list[dict[str, str]],
) -> list[tuple[str, str, str]]:
    side = first_nonempty(row.get("terminal_side", "") for row in rows)
    out: list[tuple[str, str, str]] = []
    terminal_seq = terminal.seq.upper()
    for carrier in carriers:
        for orientation, sequence in [
            ("+", carrier.seq.upper()),
            ("-", reverse_complement(carrier.seq.upper())),
        ]:
            offset = sequence.find(terminal_seq)
            if offset < 0:
                continue
            if side == "right":
                extension = sequence[offset + len(terminal_seq) :]
            elif side == "left":
                extension = sequence[:offset]
            else:
                extension = ""
            out.append((carrier.name, orientation, extension))
    return out


def source_signature_kmers(
    terminal: FastaRecord,
    carriers: list[FastaRecord],
    k: int,
) -> set[str]:
    terminal_kmers = sequence_kmers(terminal.seq, k)
    carrier_kmers = {
        kmer
        for carrier in carriers
        for sequence in (carrier.seq, reverse_complement(carrier.seq))
        for kmer in sequence_kmers(sequence, k)
    }
    return terminal_kmers - carrier_kmers


def all_component_kmers(records: list[FastaRecord], k: int) -> set[str]:
    return {
        kmer
        for record in records
        for kmer in sequence_kmers(record.seq, k)
    }


def best_carrier_match(sequence: str, carriers: list[FastaRecord]) -> tuple[str, str, int]:
    best = ("", "", 0)
    for carrier in carriers:
        for orientation, carrier_seq in [
            ("+", carrier.seq.upper()),
            ("-", reverse_complement(carrier.seq.upper())),
        ]:
            match = longest_common_substring_len(sequence.upper(), carrier_seq)
            if match > best[2]:
                best = (carrier.name, orientation, match)
    return best


def longest_common_substring_len(left: str, right: str) -> int:
    if not left or not right:
        return 0
    previous = [0] * (len(right) + 1)
    best = 0
    for left_base in left:
        current = [0] * (len(right) + 1)
        for idx, right_base in enumerate(right, start=1):
            if left_base == right_base:
                current[idx] = previous[idx - 1] + 1
                best = max(best, current[idx])
        previous = current
    return best


def sequence_kmers(sequence: str, k: int) -> set[str]:
    seq = sequence.upper()
    if k <= 0 or len(seq) < k:
        return set()
    return {
        canonical_kmer(seq[offset : offset + k])
        for offset in range(0, len(seq) - k + 1)
        if "N" not in seq[offset : offset + k]
    }


def canonical_kmer(kmer: str) -> str:
    rc = reverse_complement(kmer)
    return kmer if kmer <= rc else rc


def contains_oriented(seq: str, kmer: str) -> bool:
    seq = seq.upper()
    query = kmer.upper()
    return query in seq or reverse_complement(query) in seq


def candidate_sort_key(row: dict[str, str]) -> tuple[int, int, int, str]:
    class_rank = {
        "source_signature_candidate": 0,
        "noncarrier_mate_candidate": 1,
        "unclassified_mate": 2,
        "carrier_explained_mate": 3,
    }
    return (
        class_rank.get(row.get("classification", ""), 9),
        -parse_int(row.get("source_signature_hits", "0")),
        -parse_int(row.get("component_novel_kmers", "0")),
        row.get("mate_sequence", ""),
    )


def read_fastq(path: Path) -> list[PairRead]:
    with open_text_maybe_gzip(path) as handle:
        reads: list[PairRead] = []
        while True:
            name = handle.readline()
            if not name:
                return reads
            seq = handle.readline().strip().upper()
            plus = handle.readline()
            qual = handle.readline()
            if not seq or not plus or not qual:
                raise ValueError(f"truncated FASTQ record in {path}")
            reads.append(PairRead(name[1:].strip().split()[0], seq))


def open_text_maybe_gzip(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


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


def join_ordered(values) -> str:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        for part in str(value).split(";"):
            if part and part not in seen:
                seen.add(part)
                out.append(part)
    return ";".join(out)


def first_nonempty(values) -> str:
    for value in values:
        if value:
            return value
    return ""


def format_float(value: float) -> str:
    return f"{value:.12g}"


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
