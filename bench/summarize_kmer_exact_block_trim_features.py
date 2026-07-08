#!/usr/bin/env python3
"""Summarize truth-free features for evaluator exact-block trim candidates."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


FIELDS = [
    "transcript",
    "status",
    "source_record",
    "source_length",
    "trim_left",
    "trim_right",
    "trimmed_length",
    "exact_block_bases",
    "exact_block_transcript_fraction",
    "exact_block_record_fraction",
    "selected_by_oracle_gate",
    "left_trim_read_kmer_mean",
    "left_trim_read_kmer_min",
    "left_trim_read_kmer_low_fraction",
    "left_next_read_kmer_mean",
    "left_next_read_kmer_min",
    "left_next_read_kmer_low_fraction",
    "right_trim_read_kmer_mean",
    "right_trim_read_kmer_min",
    "right_trim_read_kmer_low_fraction",
    "right_prev_read_kmer_mean",
    "right_prev_read_kmer_min",
    "right_prev_read_kmer_low_fraction",
    "body_read_kmer_mean",
    "terminal_overhang_read_kmer_mean",
    "terminal_overhang_to_body_ratio",
    "best_other_record",
    "best_other_kmer_jaccard",
    "best_other_shared_kmers",
    "best_other_record_kmers",
    "record_status",
    "record_truth_kmer_precision",
    "record_novel_kmers",
    "record_best_truth_kmer_coverage",
]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly", required=True)
    parser.add_argument("--per-transcript", required=True)
    parser.add_argument("--left", action="append", default=[], help="left/read FASTQ; repeatable")
    parser.add_argument("--right", action="append", default=[], help="right FASTQ; repeatable")
    parser.add_argument("--per-record", help="optional evaluator per-record TSV for calibration labels")
    parser.add_argument("--out", required=True)
    parser.add_argument("--k", type=int, default=25)
    parser.add_argument("--candidate-min-transcript-fraction", type=float, default=0.75)
    parser.add_argument("--candidate-min-record-fraction", type=float, default=0.75)
    parser.add_argument("--selected-min-transcript-fraction", type=float, default=0.9)
    parser.add_argument("--selected-min-record-fraction", type=float, default=0.9)
    parser.add_argument("--selected-max-trim-bases", type=int, default=200)
    parser.add_argument("--selected-max-truth-gap-bases", type=int, default=250)
    parser.add_argument("--window-bases", type=int, default=100)
    parser.add_argument("--low-read-kmer-count", type=int, default=2)
    args = parser.parse_args()

    if args.k <= 0:
        raise SystemExit("--k must be positive")
    if args.window_bases <= 0:
        raise SystemExit("--window-bases must be positive")

    records = read_fasta(Path(args.assembly))
    record_by_id = {name.split()[0]: sequence for name, sequence in records}
    record_names = {name.split()[0]: name for name, _ in records}
    read_counts = read_kmer_counts([Path(path) for path in args.left + args.right], args.k)
    per_record = read_per_record(Path(args.per_record)) if args.per_record else {}
    record_kmers = {
        name.split()[0]: set(canonical_kmers(sequence, args.k)) for name, sequence in records
    }

    rows = []
    seen_records: set[str] = set()
    for row in read_tsv(Path(args.per_transcript)):
        source_parts = row.get("best_kmer_record", "").split()
        if not source_parts:
            continue
        source_record = source_parts[0]
        if source_record in seen_records:
            continue
        sequence = record_by_id.get(source_record, "")
        if not sequence:
            continue
        transcript_fraction = parse_float(
            row.get("best_kmer_record_exact_block_transcript_fraction", "")
        )
        record_fraction = parse_float(row.get("best_kmer_record_exact_block_record_fraction", ""))
        if transcript_fraction < args.candidate_min_transcript_fraction:
            continue
        if record_fraction < args.candidate_min_record_fraction:
            continue
        trim_left = parse_int(row.get("best_kmer_record_trim_left_bases", "0"))
        trim_right = parse_int(row.get("best_kmer_record_trim_right_bases", "0"))
        if trim_left + trim_right >= len(sequence):
            continue

        seen_records.add(source_record)
        body_start = min(max(trim_left, 0), len(sequence))
        body_end = max(body_start, len(sequence) - max(trim_right, 0))
        left_trim_counts = segment_counts(sequence, 0, trim_left, args.k, read_counts)
        left_next_counts = segment_counts(
            sequence, trim_left, min(body_end, trim_left + args.window_bases), args.k, read_counts
        )
        right_trim_counts = segment_counts(sequence, body_end, len(sequence), args.k, read_counts)
        right_prev_counts = segment_counts(
            sequence, max(body_start, body_end - args.window_bases), body_end, args.k, read_counts
        )
        body_counts = segment_counts(sequence, body_start, body_end, args.k, read_counts)
        overhang_counts = left_trim_counts + right_trim_counts
        best_other, best_jaccard, best_shared, best_other_kmers = best_other_kmer_overlap(
            source_record, record_kmers
        )
        record_row = per_record.get(source_record, {})
        rows.append(
            {
                "transcript": row.get("transcript", ""),
                "status": row.get("status", ""),
                "source_record": record_names.get(source_record, source_record),
                "source_length": str(len(sequence)),
                "trim_left": str(trim_left),
                "trim_right": str(trim_right),
                "trimmed_length": str(len(sequence) - trim_left - trim_right),
                "exact_block_bases": row.get("best_kmer_record_exact_block_bases", ""),
                "exact_block_transcript_fraction": format_float(transcript_fraction),
                "exact_block_record_fraction": format_float(record_fraction),
                "selected_by_oracle_gate": str(
                    int(
                        row.get("status") != "full"
                        and transcript_fraction >= args.selected_min_transcript_fraction
                        and record_fraction >= args.selected_min_record_fraction
                        and max(trim_left, trim_right) <= args.selected_max_trim_bases
                        and max(
                            parse_int(row.get("best_kmer_record_truth_left_gap_bases", "0")),
                            parse_int(row.get("best_kmer_record_truth_right_gap_bases", "0")),
                        )
                        <= args.selected_max_truth_gap_bases
                    )
                ),
                **count_fields("left_trim", left_trim_counts, args.low_read_kmer_count),
                **count_fields("left_next", left_next_counts, args.low_read_kmer_count),
                **count_fields("right_trim", right_trim_counts, args.low_read_kmer_count),
                **count_fields("right_prev", right_prev_counts, args.low_read_kmer_count),
                "body_read_kmer_mean": format_float(mean(body_counts)),
                "terminal_overhang_read_kmer_mean": format_float(mean(overhang_counts)),
                "terminal_overhang_to_body_ratio": format_float(
                    mean(overhang_counts) / mean(body_counts) if mean(body_counts) else 0.0
                ),
                "best_other_record": best_other,
                "best_other_kmer_jaccard": format_float(best_jaccard),
                "best_other_shared_kmers": str(best_shared),
                "best_other_record_kmers": str(best_other_kmers),
                "record_status": record_row.get("status", ""),
                "record_truth_kmer_precision": record_row.get("truth_kmer_precision", ""),
                "record_novel_kmers": record_row.get("novel_kmers", ""),
                "record_best_truth_kmer_coverage": record_row.get("best_truth_kmer_coverage", ""),
            }
        )

    write_tsv(Path(args.out), rows)
    return 0


def count_fields(prefix: str, counts: list[int], low_count: int) -> dict[str, str]:
    return {
        f"{prefix}_read_kmer_mean": format_float(mean(counts)),
        f"{prefix}_read_kmer_min": str(min(counts) if counts else 0),
        f"{prefix}_read_kmer_low_fraction": format_float(
            sum(count <= low_count for count in counts) / len(counts) if counts else 0.0
        ),
    }


def segment_counts(
    sequence: str,
    start: int,
    end: int,
    k: int,
    read_counts: Counter[str],
) -> list[int]:
    start = max(0, min(start, len(sequence)))
    end = max(start, min(end, len(sequence)))
    if end - start < k:
        return []
    return [read_counts[canonical(sequence[idx : idx + k])] for idx in range(start, end - k + 1)]


def best_other_kmer_overlap(
    source: str, record_kmers: dict[str, set[str]]
) -> tuple[str, float, int, int]:
    source_kmers = record_kmers.get(source, set())
    best_name = ""
    best_jaccard = 0.0
    best_shared = 0
    best_other_count = 0
    for name, kmers in record_kmers.items():
        if name == source:
            continue
        shared = len(source_kmers & kmers)
        union = len(source_kmers | kmers)
        jaccard = shared / union if union else 0.0
        if (jaccard, shared) > (best_jaccard, best_shared):
            best_name = name
            best_jaccard = jaccard
            best_shared = shared
            best_other_count = len(kmers)
    return best_name, best_jaccard, best_shared, best_other_count


def read_kmer_counts(paths: list[Path], k: int) -> Counter[str]:
    counts: Counter[str] = Counter()
    for path in paths:
        if not path.exists():
            raise SystemExit(f"FASTQ not found: {path}")
        for sequence in read_fastq_sequences(path):
            counts.update(canonical_kmers(sequence.upper(), k))
    return counts


def read_fastq_sequences(path: Path):
    with path.open() as handle:
        while True:
            name = handle.readline()
            if not name:
                return
            sequence = handle.readline().strip()
            handle.readline()
            handle.readline()
            if sequence:
                yield sequence


def canonical_kmers(sequence: str, k: int):
    for idx in range(0, len(sequence) - k + 1):
        kmer = sequence[idx : idx + k]
        if "N" in kmer:
            continue
        yield canonical(kmer)


def canonical(kmer: str) -> str:
    rc = kmer.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1].upper()
    kmer = kmer.upper()
    return kmer if kmer <= rc else rc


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
                    records.append((name, "".join(chunks).upper()))
                name = line[1:]
                chunks = []
            else:
                chunks.append(line)
    if name:
        records.append((name, "".join(chunks).upper()))
    return records


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_per_record(path: Path) -> dict[str, dict[str, str]]:
    rows = read_tsv(path)
    output: dict[str, dict[str, str]] = {}
    for row in rows:
        parts = row.get("output_id", "").split()
        if not parts:
            continue
        key = parts[0]
        if key:
            output[key] = row
    return output


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def mean(values: list[int]) -> float:
    return sum(values) / len(values) if values else 0.0


def format_float(value: float) -> str:
    return f"{value:.6g}"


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
