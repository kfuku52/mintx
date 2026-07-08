#!/usr/bin/env python3
"""Materialize best-kmer exact-block trim candidates from evaluator sidecars."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


SUMMARY_FIELDS = [
    "input_records",
    "input_bases",
    "candidate_rows",
    "selected_rows",
    "appended_records",
    "appended_bases",
    "duplicate_records",
    "min_transcript_fraction",
    "min_record_fraction",
    "max_trim_bases",
    "max_truth_gap_bases",
]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly", required=True, help="input assembly FASTA")
    parser.add_argument(
        "--per-transcript",
        required=True,
        help="evaluate_sim per-transcript TSV with best-kmer exact-block columns",
    )
    parser.add_argument("--out", required=True, help="output FASTA")
    parser.add_argument("--summary-out", required=True, help="summary TSV")
    parser.add_argument(
        "--selected-out",
        required=True,
        help="selected trim candidate TSV",
    )
    parser.add_argument("--min-transcript-fraction", type=float, default=0.9)
    parser.add_argument("--min-record-fraction", type=float, default=0.9)
    parser.add_argument("--max-trim-bases", type=int, default=200)
    parser.add_argument("--max-truth-gap-bases", type=int, default=250)
    parser.add_argument("--record-prefix", default="kmer_exact_block_trim")
    args = parser.parse_args()
    if not 0.0 <= args.min_transcript_fraction <= 1.0:
        raise SystemExit("--min-transcript-fraction must be between 0 and 1")
    if not 0.0 <= args.min_record_fraction <= 1.0:
        raise SystemExit("--min-record-fraction must be between 0 and 1")
    if args.max_trim_bases < 0:
        raise SystemExit("--max-trim-bases must be non-negative")
    if args.max_truth_gap_bases < 0:
        raise SystemExit("--max-truth-gap-bases must be non-negative")

    records = read_fasta(Path(args.assembly))
    rows = read_tsv(Path(args.per_transcript))
    selected = select_rows(
        rows,
        min_transcript_fraction=args.min_transcript_fraction,
        min_record_fraction=args.min_record_fraction,
        max_trim_bases=args.max_trim_bases,
        max_truth_gap_bases=args.max_truth_gap_bases,
    )
    output_records = list(records)
    seen_sequences = {sequence for _, sequence in output_records}
    appended: list[tuple[str, str]] = []
    duplicate_records = 0
    for row in selected:
        source_name = row["best_kmer_record"]
        source_sequence = record_sequence(records, source_name)
        if not source_sequence:
            continue
        trim_left = parse_int(row["best_kmer_record_trim_left_bases"])
        trim_right = parse_int(row["best_kmer_record_trim_right_bases"])
        if trim_left + trim_right >= len(source_sequence):
            continue
        trimmed = source_sequence[trim_left : len(source_sequence) - trim_right]
        if trimmed in seen_sequences:
            duplicate_records += 1
            continue
        seen_sequences.add(trimmed)
        name = trim_record_name(args.record_prefix, row, trim_left, trim_right)
        appended.append((name, trimmed))
        output_records.append((name, trimmed))

    write_fasta(Path(args.out), output_records)
    write_tsv(Path(args.selected_out), selected)
    write_summary(
        Path(args.summary_out),
        {
            "input_records": str(len(records)),
            "input_bases": str(sum(len(sequence) for _, sequence in records)),
            "candidate_rows": str(len(rows)),
            "selected_rows": str(len(selected)),
            "appended_records": str(len(appended)),
            "appended_bases": str(sum(len(sequence) for _, sequence in appended)),
            "duplicate_records": str(duplicate_records),
            "min_transcript_fraction": str(args.min_transcript_fraction),
            "min_record_fraction": str(args.min_record_fraction),
            "max_trim_bases": str(args.max_trim_bases),
            "max_truth_gap_bases": str(args.max_truth_gap_bases),
        },
    )
    return 0


def select_rows(
    rows: list[dict[str, str]],
    *,
    min_transcript_fraction: float,
    min_record_fraction: float,
    max_trim_bases: int,
    max_truth_gap_bases: int,
) -> list[dict[str, str]]:
    selected = []
    seen_records: set[str] = set()
    for row in rows:
        if row.get("status") == "full":
            continue
        record = row.get("best_kmer_record", "")
        if not record or record in seen_records:
            continue
        if parse_float(row.get("best_kmer_record_exact_block_transcript_fraction", "")) < min_transcript_fraction:
            continue
        if parse_float(row.get("best_kmer_record_exact_block_record_fraction", "")) < min_record_fraction:
            continue
        trim_left = parse_int(row.get("best_kmer_record_trim_left_bases", "0"))
        trim_right = parse_int(row.get("best_kmer_record_trim_right_bases", "0"))
        if max(trim_left, trim_right) > max_trim_bases:
            continue
        truth_left_gap = parse_int(row.get("best_kmer_record_truth_left_gap_bases", "0"))
        truth_right_gap = parse_int(row.get("best_kmer_record_truth_right_gap_bases", "0"))
        if max(truth_left_gap, truth_right_gap) > max_truth_gap_bases:
            continue
        selected.append(row)
        seen_records.add(record)
    return selected


def trim_record_name(
    prefix: str,
    row: dict[str, str],
    trim_left: int,
    trim_right: int,
) -> str:
    source = row["best_kmer_record"].split()[0]
    transcript = row.get("transcript", "unknown")
    block = row.get("best_kmer_record_exact_block_bases", "0")
    return (
        f"{prefix}|source={source}|transcript={transcript}|"
        f"left={trim_left}|right={trim_right}|block={block}"
    )


def record_sequence(records: list[tuple[str, str]], source_name: str) -> str:
    source_id = source_name.split()[0]
    for name, sequence in records:
        if name.split()[0] == source_id:
            return sequence
    return ""


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = ""
    chunks: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records.append((name, "".join(chunks)))
                name = line[1:]
                chunks = []
            else:
                chunks.append(line.upper())
    if name:
        records.append((name, "".join(chunks)))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for idx in range(0, len(sequence), 80):
                handle.write(sequence[idx : idx + 80] + "\n")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = sorted({key for row in rows for key in row})
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_summary(path: Path, row: dict[str, str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=SUMMARY_FIELDS)
        writer.writeheader()
        writer.writerow(row)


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
