#!/usr/bin/env python3
"""Probe whether strict95 bridge spans are directly supported by reads."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--targets", required=True, type=Path)
    parser.add_argument("--truth", action="append", required=True, type=Path)
    parser.add_argument("--reads", action="append", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--flank-bases", type=int, default=25)
    args = parser.parse_args()
    if args.k <= 0:
        parser.error("-k must be positive")
    if args.flank_bases < 0:
        parser.error("--flank-bases must be non-negative")

    truth = {}
    for path in args.truth:
        truth.update(read_fasta(path))
    read_sequences = []
    for path in args.reads:
        read_sequences.extend(read_fastq_sequences(path))
    rows = []
    for row in read_tsv(args.targets):
        rows.extend(target_probe_rows(row, truth, read_sequences, args.k, args.flank_bases))
    write_tsv(args.out, rows)
    print(args.out)
    return 0


def target_probe_rows(
    row: dict[str, str],
    truth: dict[str, str],
    reads: list[str],
    k: int,
    flank_bases: int,
) -> list[dict[str, str]]:
    spans = parse_transcript_spans(row.get("near_target_main_internal_spans", ""))
    patch_bases = parse_transcript_values(
        row.get("near_target_transcripts", ""),
        row.get("near_target_bridge_patch_bases", ""),
    )
    output = []
    for transcript, span in spans.items():
        seq = truth.get(transcript, "")
        patch = sequence_for_kmer_span(seq, span, k)
        left_flank = seq[max(0, span[0] - flank_bases) : span[0]]
        right_end = span[1] + k
        right_flank = seq[right_end : right_end + flank_bases]
        query = left_flank + patch + right_flank
        patch_support = count_read_contains(reads, patch)
        query_support = count_read_contains(reads, query)
        left_patch_support = count_read_contains(reads, left_flank + patch) if left_flank else 0
        patch_right_support = count_read_contains(reads, patch + right_flank) if right_flank else 0
        output.append(
            {
                "source": row.get("source", ""),
                "output_gene": row.get("output_gene", ""),
                "transcript": transcript,
                "main_internal_span": f"{span[0]}-{span[1]}",
                "expected_patch_bases": patch_bases.get(transcript, ""),
                "patch_bases": str(len(patch)),
                "flank_bases": str(flank_bases),
                "patch_read_support": str(patch_support),
                "left_patch_read_support": str(left_patch_support),
                "patch_right_read_support": str(patch_right_support),
                "full_bridge_read_support": str(query_support),
                "patch_sequence": patch,
            }
        )
    return output


def sequence_for_kmer_span(seq: str, span: tuple[int, int], k: int) -> str:
    if not seq:
        return ""
    start, end = span
    return seq[start : min(len(seq), end + k)]


def count_read_contains(reads: list[str], query: str) -> int:
    if not query:
        return 0
    return sum(1 for read in reads if query in read)


def read_fasta(path: Path) -> dict[str, str]:
    records = {}
    name = None
    parts = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            elif name is not None:
                parts.append(line)
    if name is not None:
        records[name] = "".join(parts).upper()
    return records


def read_fastq_sequences(path: Path) -> list[str]:
    reads = []
    with path.open() as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            reads.append(seq)
    return reads


def parse_transcript_spans(value: str) -> dict[str, tuple[int, int]]:
    spans = {}
    for item in value.split(";"):
        if not item or ":" not in item:
            continue
        transcript, span_text = item.split(":", 1)
        if "-" not in span_text:
            continue
        left, right = span_text.split("-", 1)
        try:
            spans[transcript] = (int(left), int(right))
        except ValueError:
            continue
    return spans


def parse_transcript_values(transcripts: str, values: str) -> dict[str, str]:
    names = [item for item in transcripts.split(",") if item]
    vals = values.split(",") if values else []
    return {name: vals[idx] if idx < len(vals) else "" for idx, name in enumerate(names)}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "source",
        "output_gene",
        "transcript",
        "main_internal_span",
        "expected_patch_bases",
        "patch_bases",
        "flank_bases",
        "patch_read_support",
        "left_patch_read_support",
        "patch_right_read_support",
        "full_bridge_read_support",
        "patch_sequence",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
