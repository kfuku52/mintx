#!/usr/bin/env python3
"""Build short terminal target-tail FASTA records from oriented read k-mers."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

from materialize_terminal_pair_ladder_segments import read_fasta, read_pairs, reverse_complement
from materialize_terminal_read_overlap_extensions import (
    build_terminal_target_protein_support,
    format_float,
    parse_bool,
    terminal_target_protein_support_for_record,
)
from probe_partial_terminal_walk_extensions import FastaRecord


OUTPUT_FIELDS = [
    "target_id",
    "source_record",
    "terminal_side",
    "status",
    "tail_bases",
    "tail_sequence",
    "target_bases",
    "read_kmer_support_k",
    "tail_context_kmers",
    "tail_context_read_supported_kmers",
    "tail_context_read_support_fraction",
    "min_tail_kmer_count",
    "walk_steps",
    "walk_stop_reason",
    "protein_supported",
    "protein_records",
    "protein_full_status_records",
    "protein_strong_unique_records",
    "protein_max_query_cover_fraction",
    "protein_source_matched",
    "protein_source_records",
    "target_sequence",
]

SUMMARY_FIELDS = [
    "label",
    "input_sources",
    "candidate_rows",
    "ready_rows",
    "output_fasta_records",
    "max_tail_bases",
    "min_tail_bases",
    "read_kmer_support_k",
    "min_tail_kmer_count",
    "require_terminal_target_protein_support",
    "require_terminal_target_protein_source_match",
    "require_terminal_target_protein_full_status",
    "require_terminal_target_protein_strong_unique",
    "min_terminal_target_protein_top_query_cover_fraction",
    "terminal_target_protein_supported_targets",
    "source_record_filters",
    "target_record",
    "component_fasta",
    "left_reads",
    "right_reads",
    "out",
    "fasta_out",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--label", default="")
    parser.add_argument("--source-record", action="append", default=[])
    parser.add_argument("--target-record", required=True)
    parser.add_argument("--side", choices=["left", "right"], default="right")
    parser.add_argument("--read-kmer-support-k", type=int, default=25)
    parser.add_argument("--min-tail-kmer-count", type=int, default=1)
    parser.add_argument("--min-tail-bases", type=int, default=1)
    parser.add_argument("--max-tail-bases", type=int, default=10)
    parser.add_argument(
        "--terminal-target-protein-records",
        action="append",
        default=[],
        metavar="LABEL=PATH",
    )
    parser.add_argument("--require-terminal-target-protein-support", action="store_true")
    parser.add_argument(
        "--require-terminal-target-protein-source-match",
        action="store_true",
    )
    parser.add_argument("--require-terminal-target-protein-full-status", action="store_true")
    parser.add_argument("--require-terminal-target-protein-strong-unique", action="store_true")
    parser.add_argument(
        "--min-terminal-target-protein-top-query-cover-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", type=Path)
    parser.add_argument("--fasta-out", type=Path)
    args = parser.parse_args()
    validate_args(parser, args)

    records = filtered_sources(read_fasta(args.component_fasta), args.source_record)
    pairs = read_pairs(args.left, args.right)
    read_kmer_counts = oriented_read_kmer_counts(pairs, args.read_kmer_support_k)
    protein_support = build_terminal_target_protein_support(args)
    rows = [
        target_tail_row(record, read_kmer_counts, protein_support, args)
        for record in records
    ]

    write_tsv(args.out, rows, OUTPUT_FIELDS)
    if args.fasta_out:
        write_target_fasta(args.fasta_out, rows)
    if args.summary_out:
        write_tsv(
            args.summary_out,
            [summary_row(records, rows, protein_support, args)],
            SUMMARY_FIELDS,
        )
    return 0


def validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if args.read_kmer_support_k <= 1:
        parser.error("--read-kmer-support-k must be greater than 1")
    if args.min_tail_kmer_count <= 0:
        parser.error("--min-tail-kmer-count must be positive")
    if args.min_tail_bases < 0:
        parser.error("--min-tail-bases must be non-negative")
    if args.max_tail_bases < args.min_tail_bases:
        parser.error("--max-tail-bases must be at least --min-tail-bases")
    for spec in args.terminal_target_protein_records:
        if "=" not in spec:
            parser.error("--terminal-target-protein-records entries must be LABEL=PATH")
        label, path = spec.split("=", 1)
        if not label or not path:
            parser.error("--terminal-target-protein-records entries must be LABEL=PATH")
    if args.require_terminal_target_protein_support and not args.terminal_target_protein_records:
        parser.error(
            "--require-terminal-target-protein-support requires "
            "--terminal-target-protein-records"
        )
    if (
        args.require_terminal_target_protein_source_match
        and not args.terminal_target_protein_records
    ):
        parser.error(
            "--require-terminal-target-protein-source-match requires "
            "--terminal-target-protein-records"
        )
    if not 0 <= args.min_terminal_target_protein_top_query_cover_fraction <= 1:
        parser.error(
            "--min-terminal-target-protein-top-query-cover-fraction must be in [0, 1]"
        )


def filtered_sources(
    records: list[FastaRecord],
    source_filters: list[str],
) -> list[FastaRecord]:
    if not source_filters:
        return records
    wanted = set(source_filters)
    return [record for record in records if record.name in wanted]


def oriented_read_kmer_counts(pairs, k: int) -> Counter[str]:
    counts: Counter[str] = Counter()
    for pair in pairs:
        for read in (pair.left, pair.right):
            for sequence in (read.seq.upper(), reverse_complement(read.seq.upper())):
                for offset in range(0, len(sequence) - k + 1):
                    counts[sequence[offset : offset + k]] += 1
    return counts


def target_tail_row(
    record: FastaRecord,
    read_kmer_counts: Counter[str],
    protein_support_by_target: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    support = terminal_target_protein_support_for_record(
        protein_support_by_target,
        args.target_record,
        record,
        args,
    )
    protein_supported = parse_bool(support.get("supported", "false"))
    tail, stop_reason, steps = walk_tail(record.seq, read_kmer_counts, args)
    context_kmers = tail_context_kmers(record.seq, tail, args)
    supported = sum(1 for kmer in context_kmers if read_kmer_counts.get(kmer, 0))
    support_fraction = supported / len(context_kmers) if context_kmers else 0.0

    status = "ready"
    if args.require_terminal_target_protein_support and not protein_supported:
        status = "terminal_target_protein_support"
    elif len(tail) < args.min_tail_bases:
        status = "short_tail"
    elif not context_kmers or supported < len(context_kmers):
        status = "read_kmer_support"
    elif stop_reason == "branch":
        status = "branching_tail"

    target_sequence = record.seq + tail if args.side == "right" else tail + record.seq
    return {
        "target_id": args.target_record,
        "source_record": record.name,
        "terminal_side": args.side,
        "status": status,
        "tail_bases": str(len(tail)),
        "tail_sequence": tail,
        "target_bases": str(len(target_sequence)),
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "tail_context_kmers": str(len(context_kmers)),
        "tail_context_read_supported_kmers": str(supported),
        "tail_context_read_support_fraction": format_float(support_fraction),
        "min_tail_kmer_count": str(
            min((read_kmer_counts.get(kmer, 0) for kmer in context_kmers), default=0)
        ),
        "walk_steps": str(steps),
        "walk_stop_reason": stop_reason,
        "protein_supported": str(protein_supported).lower(),
        "protein_records": support.get("records", "0"),
        "protein_full_status_records": support.get("full_status_records", "0"),
        "protein_strong_unique_records": support.get("strong_unique_records", "0"),
        "protein_max_query_cover_fraction": support.get("max_query_cover_fraction", "0"),
        "protein_source_matched": support.get("source_matched", "false"),
        "protein_source_records": support.get("source_records", ""),
        "target_sequence": target_sequence,
    }


def walk_tail(
    source_sequence: str,
    counts: Counter[str],
    args: argparse.Namespace,
) -> tuple[str, str, int]:
    k = args.read_kmer_support_k
    source_kmers = {
        source_sequence[offset : offset + k]
        for offset in range(0, len(source_sequence) - k + 1)
    }
    context = (
        source_sequence[-(k - 1) :]
        if args.side == "right"
        else source_sequence[: k - 1]
    )
    tail = ""
    for step in range(args.max_tail_bases):
        options = []
        for base in "ACGT":
            kmer = context[-(k - 1) :] + base if args.side == "right" else base + context[: k - 1]
            if kmer in source_kmers:
                continue
            count = counts.get(kmer, 0)
            if count >= args.min_tail_kmer_count:
                options.append((base, count))
        if not options:
            return tail, "no_next_kmer", step
        if len(options) > 1:
            return tail, "branch", step
        base = options[0][0]
        if args.side == "right":
            tail += base
            context += base
        else:
            tail = base + tail
            context = base + context
    return tail, "max_tail_bases", args.max_tail_bases


def tail_context_kmers(
    source_sequence: str,
    tail: str,
    args: argparse.Namespace,
) -> list[str]:
    if not tail:
        return []
    k = args.read_kmer_support_k
    flank = k - 1
    context = (
        source_sequence[-flank:] + tail
        if args.side == "right"
        else tail + source_sequence[:flank]
    )
    return [context[offset : offset + k] for offset in range(len(context) - k + 1)]


def summary_row(
    records: list[FastaRecord],
    rows: list[dict[str, str]],
    protein_support: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    ready = [row for row in rows if row.get("status") == "ready"]
    return {
        "label": args.label,
        "input_sources": str(len(records)),
        "candidate_rows": str(len(rows)),
        "ready_rows": str(len(ready)),
        "output_fasta_records": str(len(ready)),
        "max_tail_bases": str(args.max_tail_bases),
        "min_tail_bases": str(args.min_tail_bases),
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "min_tail_kmer_count": str(args.min_tail_kmer_count),
        "require_terminal_target_protein_support": str(
            args.require_terminal_target_protein_support
        ).lower(),
        "require_terminal_target_protein_source_match": str(
            args.require_terminal_target_protein_source_match
        ).lower(),
        "require_terminal_target_protein_full_status": str(
            args.require_terminal_target_protein_full_status
        ).lower(),
        "require_terminal_target_protein_strong_unique": str(
            args.require_terminal_target_protein_strong_unique
        ).lower(),
        "min_terminal_target_protein_top_query_cover_fraction": format_float(
            args.min_terminal_target_protein_top_query_cover_fraction
        ),
        "terminal_target_protein_supported_targets": str(len(protein_support)),
        "source_record_filters": ";".join(args.source_record or []),
        "target_record": args.target_record,
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "out": str(args.out),
        "fasta_out": str(args.fasta_out or ""),
    }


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


def write_target_fasta(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for row in rows:
            if row.get("status") != "ready":
                continue
            header = (
                f"{row['target_id']}"
                f" source_record={row['source_record']}"
                f" terminal_side={row['terminal_side']}"
                f" tail_bases={row['tail_bases']}"
                f" terminal_target_tail_from_reads=true"
                f" protein_supported={row['protein_supported']}"
            )
            handle.write(f">{header}\n")
            sequence = row["target_sequence"]
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
