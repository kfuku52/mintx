#!/usr/bin/env python3
"""Measure how much reference sequence is present in a graph or assembly.

The assembly k-mers are held as compact Python integers.  Reference records are
streamed one at a time, so memory is bounded by the assembly k-mer set instead
of the complete reference transcriptome.  This diagnostic separates graph
losses from path-inference losses without treating reference sequence as an
assembly input.
"""

from __future__ import annotations

import argparse
import csv
import gzip
from pathlib import Path
from typing import Iterator, TextIO


BASE = {"A": 0, "C": 1, "G": 2, "T": 3}


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def fasta_records(path: Path) -> Iterator[tuple[str, str]]:
    name: str | None = None
    parts: list[str] = []
    with open_text(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            elif name is not None:
                parts.append(line)
    if name is not None:
        yield name, "".join(parts).upper()


def sequence_records(path: Path) -> Iterator[tuple[str, str]]:
    """Stream sequences from FASTA or GFA segment records."""
    if path.suffix.lower() not in {".gfa", ".gfa1"}:
        yield from fasta_records(path)
        return
    with open_text(path) as handle:
        for raw in handle:
            if not raw.startswith("S\t"):
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) >= 3 and fields[2] != "*":
                yield fields[1], fields[2].upper()


def canonical_kmers(sequence: str, k: int) -> Iterator[int]:
    mask = (1 << (2 * k)) - 1
    high_shift = 2 * (k - 1)
    forward = 0
    reverse = 0
    valid = 0
    for base in sequence:
        code = BASE.get(base)
        if code is None:
            forward = 0
            reverse = 0
            valid = 0
            continue
        forward = ((forward << 2) | code) & mask
        reverse = (reverse >> 2) | ((3 - code) << high_shift)
        valid += 1
        if valid >= k:
            yield min(forward, reverse)


def expressed_transcripts(path: Path | None, min_tpm: float) -> set[str]:
    if path is None:
        return set()
    with open_text(path) as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        return {
            row["Name"]
            for row in rows
            if float(row.get("TPM", "0") or 0.0) >= min_tpm
        }


def percentage_metrics(prefix: str, fractions: list[float]) -> dict[str, int | float]:
    count = len(fractions)
    result: dict[str, int | float] = {f"{prefix}_transcripts": count}
    result[f"{prefix}_mean_kmer_fraction"] = sum(fractions) / count if count else 0.0
    for threshold, label in ((0.5, "50"), (0.9, "90"), (1.0, "100")):
        recovered = sum(value >= threshold for value in fractions)
        result[f"{prefix}_{label}_recovered"] = recovered
        result[f"{prefix}_{label}_recall"] = recovered / count if count else 0.0
    return result


def evaluate(
    reference: Path,
    assembly: Path,
    k: int,
    expressed: set[str],
) -> dict[str, int | float | str]:
    assembly_kmers: set[int] = set()
    assembly_records = 0
    for _name, sequence in sequence_records(assembly):
        assembly_records += 1
        assembly_kmers.update(canonical_kmers(sequence, k))

    all_fractions: list[float] = []
    expressed_fractions: list[float] = []
    reference_occurrences = 0
    recovered_occurrences = 0
    expressed_occurrences = 0
    expressed_recovered_occurrences = 0
    for name, sequence in fasta_records(reference):
        kmers = list(canonical_kmers(sequence, k))
        recovered = sum(kmer in assembly_kmers for kmer in kmers)
        fraction = recovered / len(kmers) if kmers else 0.0
        all_fractions.append(fraction)
        reference_occurrences += len(kmers)
        recovered_occurrences += recovered
        if name in expressed:
            expressed_fractions.append(fraction)
            expressed_occurrences += len(kmers)
            expressed_recovered_occurrences += recovered

    metrics: dict[str, int | float | str] = {
        "reference": str(reference.resolve()),
        "assembly": str(assembly.resolve()),
        "k": k,
        "assembly_records": assembly_records,
        "assembly_unique_kmers": len(assembly_kmers),
        "reference_kmer_occurrences": reference_occurrences,
        "reference_recovered_kmer_occurrences": recovered_occurrences,
        "reference_kmer_occurrence_recall": (
            recovered_occurrences / reference_occurrences if reference_occurrences else 0.0
        ),
    }
    metrics.update(percentage_metrics("reference", all_fractions))
    if expressed:
        metrics.update(
            {
                "expressed_kmer_occurrences": expressed_occurrences,
                "expressed_recovered_kmer_occurrences": expressed_recovered_occurrences,
                "expressed_kmer_occurrence_recall": (
                    expressed_recovered_occurrences / expressed_occurrences
                    if expressed_occurrences
                    else 0.0
                ),
            }
        )
        metrics.update(percentage_metrics("expressed", expressed_fractions))
    return metrics


def write_metrics(path: Path, metrics: dict[str, int | float | str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("metric\tvalue\n")
        for key, value in metrics.items():
            rendered = f"{value:.8f}" if isinstance(value, float) else str(value)
            handle.write(f"{key}\t{rendered}\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--assembly", type=Path, required=True)
    parser.add_argument("--k", type=int, default=31)
    parser.add_argument("--quant", type=Path)
    parser.add_argument("--min-tpm", type=float, default=1.0)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not 1 <= args.k <= 63:
        parser.error("--k must be in 1..=63")
    return args


def main() -> int:
    args = parse_args()
    metrics = evaluate(
        args.reference,
        args.assembly,
        args.k,
        expressed_transcripts(args.quant, args.min_tpm),
    )
    write_metrics(args.out, metrics)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
