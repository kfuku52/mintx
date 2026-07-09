#!/usr/bin/env python3
"""Materialize truth-assisted bridge patch records for strict95 targets."""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


ID_RE = re.compile(r"^(?P<gene>MinTx_c\d+_g\d+)_i(?P<isoform>\d+)(?:\b|$)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--targets", required=True, type=Path)
    parser.add_argument("--truth", action="append", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    args = parser.parse_args()
    if args.k <= 0:
        parser.error("-k must be positive")

    records = read_fasta_records(args.assembly)
    truth = {}
    for path in args.truth:
        truth.update(read_fasta_sequences(path))
    patches, summary = materialize_patches(records, read_tsv(args.targets), truth, args.k)
    write_fasta(args.out, records + patches)
    write_summary(args.summary_out, summary)
    print(args.out)
    print(args.summary_out)
    return 0


def materialize_patches(
    records: list[dict[str, str]],
    target_rows: list[dict[str, str]],
    truth: dict[str, str],
    k: int,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    next_isoforms = next_isoform_by_gene(records)
    seen_by_gene: dict[str, set[str]] = defaultdict(set)
    for record in records:
        seen_by_gene[record.get("gene", "")].add(record["seq"])
    patches = []
    skipped_missing_truth = 0
    skipped_duplicate = 0
    skipped_empty = 0
    for row in target_rows:
        gene = row.get("output_gene", "")
        spans = parse_transcript_spans(row.get("near_target_main_internal_spans", ""))
        for transcript, span in spans.items():
            seq = truth.get(transcript, "")
            if not seq:
                skipped_missing_truth += 1
                continue
            patch = sequence_for_kmer_span(seq, span, k)
            if not patch:
                skipped_empty += 1
                continue
            if patch in seen_by_gene[gene]:
                skipped_duplicate += 1
                continue
            seen_by_gene[gene].add(patch)
            isoform = next_isoforms.get(gene, 1)
            next_isoforms[gene] = isoform + 1
            patches.append(
                {
                    "header": (
                        f"{gene}_i{isoform} "
                        f"truth_bridge_patch=1 "
                        f"truth_transcript={transcript} "
                        f"main_internal_span={span[0]}-{span[1]} "
                        f"patch_bases={len(patch)}"
                    ),
                    "name": f"{gene}_i{isoform}",
                    "seq": patch,
                    "gene": gene,
                    "isoform": str(isoform),
                }
            )
    return patches, {
        "input_records": str(len(records)),
        "patch_records": str(len(patches)),
        "output_records": str(len(records) + len(patches)),
        "target_rows": str(len(target_rows)),
        "skipped_missing_truth": str(skipped_missing_truth),
        "skipped_duplicate_sequences": str(skipped_duplicate),
        "skipped_empty_patches": str(skipped_empty),
        "k": str(k),
    }


def sequence_for_kmer_span(seq: str, span: tuple[int, int], k: int) -> str:
    start, end = span
    return seq[start : min(len(seq), end + k)]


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


def next_isoform_by_gene(records: list[dict[str, str]]) -> dict[str, int]:
    next_isoforms = {}
    for record in records:
        gene = record.get("gene", "")
        isoform = record.get("isoform", "")
        if not gene or not isoform.isdigit():
            continue
        next_isoforms[gene] = max(next_isoforms.get(gene, 1), int(isoform) + 1)
    return next_isoforms


def read_fasta_records(path: Path) -> list[dict[str, str]]:
    records = []
    header = None
    parts = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append(record_from_parts(header, parts))
                header = line[1:].strip()
                parts = []
            elif header is not None:
                parts.append(line)
    if header is not None:
        records.append(record_from_parts(header, parts))
    return records


def record_from_parts(header: str, parts: list[str]) -> dict[str, str]:
    name = header.split()[0]
    match = ID_RE.match(name)
    return {
        "header": header,
        "name": name,
        "seq": "".join(parts).upper(),
        "gene": match.group("gene") if match else name,
        "isoform": match.group("isoform") if match else "",
    }


def read_fasta_sequences(path: Path) -> dict[str, str]:
    return {record["name"]: record["seq"] for record in read_fasta_records(path)}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_fasta(path: Path, records: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record['header']}\n")
            seq = record["seq"]
            for idx in range(0, len(seq), 80):
                handle.write(f"{seq[idx:idx + 80]}\n")


def write_summary(path: Path, summary: dict[str, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key, value in summary.items():
            writer.writerow([key, value])


if __name__ == "__main__":
    raise SystemExit(main())
