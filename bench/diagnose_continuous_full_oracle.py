#!/usr/bin/env python3
"""Diagnose why truth isoforms are not recovered as one continuous record.

Truth is used only by this offline diagnostic.  The reported evidence layers
separate sequence recovery from record ordering, phasing, and missing read
support so that follow-up assembler changes do not need oracle information.
"""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, TextIO


DNA = frozenset("ACGT")


@dataclass(frozen=True)
class FastaRecord:
    name: str
    seq: str
    metadata: dict[str, str]


DETAIL_FIELDS = [
    "cycle",
    "dataset",
    "tool",
    "transcript",
    "gene",
    "truth_bases",
    "exact_full_1record",
    "best_1record_coverage",
    "single_record_full90",
    "source_records",
    "union_coverage",
    "union_full90",
    "best_overlap_chain_coverage",
    "overlap_chain_full90",
    "uncovered_gap_count",
    "internal_gap_count",
    "terminal_gap_count",
    "max_uncovered_gap_bases",
    "assembly_kmer_coverage",
    "assembly_dbg_longest_path_coverage",
    "assembly_dbg_full90",
    "assembly_dbg_exact_path",
    "read_kmer_coverage",
    "read_dbg_longest_path_coverage",
    "read_dbg_full90",
    "read_dbg_exact_path",
    "missing_assembly_kmers",
    "missing_assembly_kmers_recovered_by_reads",
    "missing_assembly_kmer_read_recovery_fraction",
    "isoform_unique_kmers",
    "isoform_unique_kmer_fraction",
    "read_supported_isoform_unique_kmers",
    "read_supported_isoform_unique_kmer_fraction",
    "diagnosis",
]


SUMMARY_FIELDS = [
    "cycle",
    "dataset",
    "tool",
    "truth_transcripts",
    "assembly_records",
    "k",
    "min_read_kmer_count",
    "exact_full_1record_count",
    "exact_full_1record_recall",
    "single_record_full90_count",
    "single_record_full90_recall",
    "mean_best_1record_coverage",
    "union_full90_count",
    "union_full90_recall",
    "mean_union_coverage",
    "overlap_chain_full90_count",
    "overlap_chain_full90_recall",
    "mean_best_overlap_chain_coverage",
    "assembly_dbg_exact_path_count",
    "assembly_dbg_exact_path_recall",
    "assembly_dbg_full90_count",
    "assembly_dbg_full90_recall",
    "mean_assembly_dbg_longest_path_coverage",
    "read_dbg_exact_path_count",
    "read_dbg_exact_path_recall",
    "read_dbg_full90_count",
    "read_dbg_full90_recall",
    "mean_read_dbg_longest_path_coverage",
    "mean_isoform_unique_kmer_fraction",
    "mean_read_supported_isoform_unique_kmer_fraction",
    "diagnosis_exact_record",
    "diagnosis_overlap_chain_full",
    "diagnosis_graph_ordering_or_phasing",
    "diagnosis_local_connector",
    "diagnosis_read_graph_recovery",
    "diagnosis_evidence_missing",
]


def main() -> int:
    args = build_parser().parse_args()
    if args.k <= 0:
        raise SystemExit("-k must be positive")
    if args.min_read_kmer_count <= 0:
        raise SystemExit("--min-read-kmer-count must be positive")
    if not 0.0 < args.full_threshold <= 1.0:
        raise SystemExit("--full-threshold must be in (0, 1]")

    truth = read_fasta_records(args.truth)
    assembly = read_fasta_records(args.assembly)
    target_kmers = set().union(*(canonical_kmer_set(row.seq, args.k) for row in truth))
    read_counts = count_target_read_kmers((args.left, args.right), target_kmers, args.k)
    rows = diagnose_records(
        truth,
        assembly,
        read_counts,
        cycle=args.cycle,
        dataset=args.dataset,
        tool=args.tool,
        k=args.k,
        min_read_kmer_count=args.min_read_kmer_count,
        full_threshold=args.full_threshold,
    )
    summary = summarize_rows(
        rows,
        cycle=args.cycle,
        dataset=args.dataset,
        tool=args.tool,
        assembly_records=len(assembly),
        k=args.k,
        min_read_kmer_count=args.min_read_kmer_count,
    )
    write_tsv(args.out, DETAIL_FIELDS, rows)
    write_tsv(args.summary_out, SUMMARY_FIELDS, [summary])
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth", required=True, type=Path)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--cycle", default="Cycle892")
    parser.add_argument("--dataset", default="dataset")
    parser.add_argument("--tool", default="assembly")
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-read-kmer-count", type=int, default=2)
    parser.add_argument("--full-threshold", type=float, default=0.9)
    return parser


def diagnose_records(
    truth: list[FastaRecord],
    assembly: list[FastaRecord],
    read_counts: Counter[str],
    *,
    cycle: str,
    dataset: str,
    tool: str,
    k: int,
    min_read_kmer_count: int,
    full_threshold: float,
) -> list[dict[str, object]]:
    assembly_kmers = set().union(*(canonical_kmer_set(row.seq, k) for row in assembly))
    read_kmers = {marker for marker, count in read_counts.items() if count >= min_read_kmer_count}
    truth_kmers = {row.name: canonical_kmer_set(row.seq, k) for row in truth}
    gene_members: dict[str, list[str]] = defaultdict(list)
    genes: dict[str, str] = {}
    for record in truth:
        gene = record.metadata.get("gene_id") or record.metadata.get("gene") or record.name
        genes[record.name] = gene
        gene_members[gene].append(record.name)

    rows: list[dict[str, object]] = []
    for record in truth:
        seq = record.seq
        truth_len = len(seq)
        intervals: list[tuple[int, int]] = []
        source_names: set[str] = set()
        exact_full = False
        best_record_bases = 0
        for assembled in assembly:
            oriented_sequences = (assembled.seq, revcomp(assembled.seq))
            if any(seq in oriented for oriented in oriented_sequences):
                exact_full = True
                best_record_bases = truth_len
            if len(assembled.seq) > truth_len:
                continue
            for oriented in oriented_sequences:
                starts = find_all(seq, oriented)
                if starts:
                    source_names.add(assembled.name)
                    best_record_bases = max(best_record_bases, len(oriented))
                    intervals.extend((start, start + len(oriented)) for start in starts)

        merged = merge_intervals(intervals)
        overlap_chains = merge_overlap_chains(intervals, max(1, k - 1))
        union_bases = sum(end - start for start, end in merged)
        best_chain_bases = max((end - start for start, end in overlap_chains), default=0)
        gaps = uncovered_gaps(merged, truth_len)
        terminal_gaps = sum(start == 0 or end == truth_len for start, end in gaps)
        internal_gaps = len(gaps) - terminal_gaps

        positional = positional_canonical_kmers(seq, k)
        asm_kmer_coverage, asm_path_coverage, asm_exact_path = positional_path_stats(
            positional, assembly_kmers, truth_len, k
        )
        read_kmer_coverage, read_path_coverage, read_exact_path = positional_path_stats(
            positional, read_kmers, truth_len, k
        )
        tx_kmers = truth_kmers[record.name]
        missing_assembly = tx_kmers - assembly_kmers
        recovered_missing = missing_assembly & read_kmers
        sibling_kmers = set().union(
            *(truth_kmers[name] for name in gene_members[genes[record.name]] if name != record.name)
        )
        unique_kmers = tx_kmers - sibling_kmers
        read_unique = unique_kmers & read_kmers

        best_record_coverage = ratio(best_record_bases, truth_len)
        union_coverage = ratio(union_bases, truth_len)
        chain_coverage = ratio(best_chain_bases, truth_len)
        diagnosis = classify(
            exact_full,
            chain_coverage,
            union_coverage,
            asm_path_coverage,
            read_path_coverage,
            full_threshold,
        )
        rows.append(
            {
                "cycle": cycle,
                "dataset": dataset,
                "tool": tool,
                "transcript": record.name,
                "gene": genes[record.name],
                "truth_bases": truth_len,
                "exact_full_1record": int(exact_full),
                "best_1record_coverage": best_record_coverage,
                "single_record_full90": int(best_record_coverage >= full_threshold),
                "source_records": len(source_names),
                "union_coverage": union_coverage,
                "union_full90": int(union_coverage >= full_threshold),
                "best_overlap_chain_coverage": chain_coverage,
                "overlap_chain_full90": int(chain_coverage >= full_threshold),
                "uncovered_gap_count": len(gaps),
                "internal_gap_count": internal_gaps,
                "terminal_gap_count": terminal_gaps,
                "max_uncovered_gap_bases": max((end - start for start, end in gaps), default=0),
                "assembly_kmer_coverage": asm_kmer_coverage,
                "assembly_dbg_longest_path_coverage": asm_path_coverage,
                "assembly_dbg_full90": int(asm_path_coverage >= full_threshold),
                "assembly_dbg_exact_path": int(asm_exact_path),
                "read_kmer_coverage": read_kmer_coverage,
                "read_dbg_longest_path_coverage": read_path_coverage,
                "read_dbg_full90": int(read_path_coverage >= full_threshold),
                "read_dbg_exact_path": int(read_exact_path),
                "missing_assembly_kmers": len(missing_assembly),
                "missing_assembly_kmers_recovered_by_reads": len(recovered_missing),
                "missing_assembly_kmer_read_recovery_fraction": ratio(
                    len(recovered_missing), len(missing_assembly)
                ),
                "isoform_unique_kmers": len(unique_kmers),
                "isoform_unique_kmer_fraction": ratio(len(unique_kmers), len(tx_kmers)),
                "read_supported_isoform_unique_kmers": len(read_unique),
                "read_supported_isoform_unique_kmer_fraction": ratio(
                    len(read_unique), len(unique_kmers)
                ),
                "diagnosis": diagnosis,
            }
        )
    return rows


def classify(
    exact_full: bool,
    chain_coverage: float,
    union_coverage: float,
    assembly_path_coverage: float,
    read_path_coverage: float,
    threshold: float,
) -> str:
    if exact_full:
        return "exact_record"
    if chain_coverage >= threshold:
        return "overlap_chain_full"
    if assembly_path_coverage >= threshold:
        return "graph_ordering_or_phasing"
    if read_path_coverage >= threshold and union_coverage >= threshold:
        return "local_connector"
    if read_path_coverage >= threshold:
        return "read_graph_recovery"
    return "evidence_missing"


def summarize_rows(
    rows: list[dict[str, object]],
    *,
    cycle: str,
    dataset: str,
    tool: str,
    assembly_records: int,
    k: int,
    min_read_kmer_count: int,
) -> dict[str, object]:
    count = len(rows)

    def total(field: str) -> int:
        return sum(int(row[field]) for row in rows)

    def average(field: str) -> float:
        return sum(float(row[field]) for row in rows) / count if count else 0.0

    diagnoses = Counter(str(row["diagnosis"]) for row in rows)
    exact = total("exact_full_1record")
    single90 = total("single_record_full90")
    union90 = total("union_full90")
    chain90 = total("overlap_chain_full90")
    assembly_path = total("assembly_dbg_exact_path")
    assembly_path90 = total("assembly_dbg_full90")
    read_path = total("read_dbg_exact_path")
    read_path90 = total("read_dbg_full90")
    return {
        "cycle": cycle,
        "dataset": dataset,
        "tool": tool,
        "truth_transcripts": count,
        "assembly_records": assembly_records,
        "k": k,
        "min_read_kmer_count": min_read_kmer_count,
        "exact_full_1record_count": exact,
        "exact_full_1record_recall": ratio(exact, count),
        "single_record_full90_count": single90,
        "single_record_full90_recall": ratio(single90, count),
        "mean_best_1record_coverage": average("best_1record_coverage"),
        "union_full90_count": union90,
        "union_full90_recall": ratio(union90, count),
        "mean_union_coverage": average("union_coverage"),
        "overlap_chain_full90_count": chain90,
        "overlap_chain_full90_recall": ratio(chain90, count),
        "mean_best_overlap_chain_coverage": average("best_overlap_chain_coverage"),
        "assembly_dbg_exact_path_count": assembly_path,
        "assembly_dbg_exact_path_recall": ratio(assembly_path, count),
        "assembly_dbg_full90_count": assembly_path90,
        "assembly_dbg_full90_recall": ratio(assembly_path90, count),
        "mean_assembly_dbg_longest_path_coverage": average(
            "assembly_dbg_longest_path_coverage"
        ),
        "read_dbg_exact_path_count": read_path,
        "read_dbg_exact_path_recall": ratio(read_path, count),
        "read_dbg_full90_count": read_path90,
        "read_dbg_full90_recall": ratio(read_path90, count),
        "mean_read_dbg_longest_path_coverage": average("read_dbg_longest_path_coverage"),
        "mean_isoform_unique_kmer_fraction": average("isoform_unique_kmer_fraction"),
        "mean_read_supported_isoform_unique_kmer_fraction": average(
            "read_supported_isoform_unique_kmer_fraction"
        ),
        **{f"diagnosis_{name}": diagnoses[name] for name in (
            "exact_record",
            "overlap_chain_full",
            "graph_ordering_or_phasing",
            "local_connector",
            "read_graph_recovery",
            "evidence_missing",
        )},
    }


def positional_path_stats(
    kmers: list[str], evidence: set[str], sequence_bases: int, k: int
) -> tuple[float, float, bool]:
    if not kmers:
        return 0.0, 0.0, False
    supported = [marker in evidence for marker in kmers]
    longest = 0
    run = 0
    for hit in supported:
        run = run + 1 if hit else 0
        longest = max(longest, run)
    path_bases = longest + k - 1 if longest else 0
    return ratio(sum(supported), len(supported)), ratio(path_bases, sequence_bases), all(supported)


def merge_intervals(intervals: Iterable[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[list[int]] = []
    for start, end in sorted(set(intervals)):
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return [(start, end) for start, end in merged]


def merge_overlap_chains(
    intervals: Iterable[tuple[int, int]], min_overlap: int
) -> list[tuple[int, int]]:
    chains: list[list[int]] = []
    for start, end in sorted(set(intervals)):
        if not chains or start + min_overlap > chains[-1][1]:
            chains.append([start, end])
        else:
            chains[-1][1] = max(chains[-1][1], end)
    return [(start, end) for start, end in chains]


def uncovered_gaps(intervals: list[tuple[int, int]], length: int) -> list[tuple[int, int]]:
    gaps: list[tuple[int, int]] = []
    cursor = 0
    for start, end in intervals:
        if start > cursor:
            gaps.append((cursor, start))
        cursor = max(cursor, end)
    if cursor < length:
        gaps.append((cursor, length))
    return gaps


def find_all(haystack: str, needle: str) -> list[int]:
    if not needle:
        return []
    starts: list[int] = []
    offset = 0
    while True:
        offset = haystack.find(needle, offset)
        if offset < 0:
            return starts
        starts.append(offset)
        offset += 1


def count_target_read_kmers(
    paths: Iterable[Path], target: set[str], k: int
) -> Counter[str]:
    counts: Counter[str] = Counter()
    for path in paths:
        for sequence in read_fastq_sequences(path):
            for marker in positional_canonical_kmers(sequence, k):
                if marker in target:
                    counts[marker] += 1
    return counts


def read_fasta_records(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    header = ""
    parts: list[str] = []
    with open_text(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    records.append(make_fasta_record(header, parts))
                header = line[1:]
                parts = []
            elif header:
                parts.append(line)
    if header:
        records.append(make_fasta_record(header, parts))
    return records


def make_fasta_record(header: str, parts: list[str]) -> FastaRecord:
    fields = header.split()
    metadata: dict[str, str] = {}
    for field in fields[1:]:
        if "=" in field:
            key, value = field.split("=", 1)
            metadata[key] = value
    return FastaRecord(fields[0], "".join(parts).upper(), metadata)


def read_fastq_sequences(path: Path) -> Iterable[str]:
    with open_text(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline().strip().upper()
            plus = handle.readline()
            quality = handle.readline()
            if not sequence or not plus or not quality or not header.startswith("@"):
                raise ValueError(f"malformed FASTQ: {path}")
            yield sequence


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def positional_canonical_kmers(sequence: str, k: int) -> list[str]:
    sequence = sequence.upper()
    return [
        canonical(sequence[offset : offset + k])
        for offset in range(max(0, len(sequence) - k + 1))
        if set(sequence[offset : offset + k]) <= DNA
    ]


def canonical_kmer_set(sequence: str, k: int) -> set[str]:
    return set(positional_canonical_kmers(sequence, k))


def canonical(sequence: str) -> str:
    reverse = revcomp(sequence)
    return min(sequence, reverse)


def revcomp(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def ratio(numerator: int, denominator: int) -> float:
    return numerator / denominator if denominator else 0.0


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: format_value(row.get(field, "")) for field in fields})


def format_value(value: object) -> object:
    if isinstance(value, float):
        return f"{value:.9g}"
    return value


if __name__ == "__main__":
    raise SystemExit(main())
