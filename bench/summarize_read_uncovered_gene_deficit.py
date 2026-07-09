#!/usr/bin/env python3
"""Summarize truth-free read uncovered-kmer deficits per output gene."""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


ID_RE = re.compile(r"^(?P<gene>MinTx_c\d+_g\d+)_i\d+(?:\b|$)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--reads", action="append", required=True, type=Path)
    parser.add_argument("--labels", type=Path)
    parser.add_argument("--label-positive-column", default="near_below_target_count")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--ranking-out", type=Path)
    parser.add_argument("--ranking-summary-out", type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-anchor-kmers", type=int, default=20)
    parser.add_argument("--min-anchor-fraction", type=float, default=0.0)
    parser.add_argument("--min-internal-run-kmers", type=int, default=20)
    args = parser.parse_args()
    if args.k <= 0:
        parser.error("-k must be positive")
    if args.min_anchor_kmers < 0:
        parser.error("--min-anchor-kmers must be non-negative")
    if not 0.0 <= args.min_anchor_fraction <= 1.0:
        parser.error("--min-anchor-fraction must be between 0 and 1")
    if args.min_internal_run_kmers < 0:
        parser.error("--min-internal-run-kmers must be non-negative")

    records = read_fasta(args.assembly)
    labels = (
        read_labels(args.labels, args.label_positive_column)
        if args.labels is not None
        else {}
    )
    reads = []
    for read_path in args.reads:
        reads.extend(read_fastq_entries(read_path))
    rows = summarize_read_deficits(
        records,
        reads,
        labels,
        args.k,
        args.min_anchor_kmers,
        args.min_anchor_fraction,
        args.min_internal_run_kmers,
    )
    write_tsv(args.out, rows, FEATURE_FIELDS)
    print(args.out)
    if args.ranking_out:
        ranking_rows = score_rankings(rows)
        write_tsv(args.ranking_out, ranking_rows, RANKING_FIELDS)
        print(args.ranking_out)
        if args.ranking_summary_out:
            summary_rows = summarize_ranking_rows(ranking_rows)
            write_tsv(args.ranking_summary_out, summary_rows, RANKING_SUMMARY_FIELDS)
            print(args.ranking_summary_out)
    return 0


def summarize_read_deficits(
    records: list[dict[str, str]],
    reads: list[str],
    labels: dict[str, bool],
    k: int,
    min_anchor_kmers: int,
    min_anchor_fraction: float,
    min_internal_run_kmers: int,
) -> list[dict[str, str]]:
    records_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    for record in records:
        records_by_gene[record["output_gene"]].append(record)
    kmers_by_gene = {
        gene: kmers_for_sequences((record["seq"] for record in gene_records), k)
        for gene, gene_records in records_by_gene.items()
    }

    stats = {
        gene: {
            "anchored_reads": 0,
            "reads_with_uncovered_kmers": 0,
            "uncovered_kmer_observations": 0,
            "bridge_deficit_reads": 0,
            "internal_uncovered_run_observations": 0,
            "max_internal_uncovered_run_kmers": 0,
            "total_internal_uncovered_run_kmers": 0,
            "terminal_uncovered_reads": 0,
        }
        for gene in records_by_gene
    }

    for read in reads:
        read_kmers = list(kmers_for_sequence(read, k))
        if not read_kmers:
            continue
        unique_read_kmers = set(read_kmers)
        for gene, gene_kmers in kmers_by_gene.items():
            anchor_kmers = len(unique_read_kmers & gene_kmers)
            if anchor_kmers < min_anchor_kmers:
                continue
            if (anchor_kmers / len(unique_read_kmers)) < min_anchor_fraction:
                continue
            flags = [kmer in gene_kmers for kmer in read_kmers]
            uncovered = flags.count(False)
            internal_runs, terminal_runs = uncovered_runs(flags)
            max_internal_run = max(internal_runs, default=0)
            gene_stats = stats[gene]
            gene_stats["anchored_reads"] += 1
            if uncovered:
                gene_stats["reads_with_uncovered_kmers"] += 1
                gene_stats["uncovered_kmer_observations"] += uncovered
            if any(run >= min_internal_run_kmers for run in internal_runs):
                gene_stats["bridge_deficit_reads"] += 1
            if internal_runs:
                gene_stats["internal_uncovered_run_observations"] += len(internal_runs)
                gene_stats["total_internal_uncovered_run_kmers"] += sum(internal_runs)
                gene_stats["max_internal_uncovered_run_kmers"] = max(
                    gene_stats["max_internal_uncovered_run_kmers"],
                    max_internal_run,
                )
            if terminal_runs:
                gene_stats["terminal_uncovered_reads"] += 1

    rows = []
    for gene in sorted(records_by_gene):
        gene_records = records_by_gene[gene]
        lengths = [len(record["seq"]) for record in gene_records]
        gene_stats = stats[gene]
        anchored_reads = gene_stats["anchored_reads"]
        bridge_deficit_reads = gene_stats["bridge_deficit_reads"]
        rows.append(
            {
                "output_gene": gene,
                "target_gene": bool_text(labels.get(gene, False)),
                "records": str(len(gene_records)),
                "min_record_bases": str(min(lengths) if lengths else 0),
                "max_record_bases": str(max(lengths) if lengths else 0),
                "anchored_reads": str(anchored_reads),
                "reads_with_uncovered_kmers": str(
                    gene_stats["reads_with_uncovered_kmers"]
                ),
                "uncovered_kmer_observations": str(
                    gene_stats["uncovered_kmer_observations"]
                ),
                "bridge_deficit_reads": str(bridge_deficit_reads),
                "bridge_deficit_read_fraction": fmt(
                    ratio(bridge_deficit_reads, anchored_reads)
                ),
                "internal_uncovered_run_observations": str(
                    gene_stats["internal_uncovered_run_observations"]
                ),
                "max_internal_uncovered_run_kmers": str(
                    gene_stats["max_internal_uncovered_run_kmers"]
                ),
                "mean_internal_uncovered_run_kmers": fmt(
                    ratio(
                        gene_stats["total_internal_uncovered_run_kmers"],
                        gene_stats["internal_uncovered_run_observations"],
                    )
                ),
                "terminal_uncovered_reads": str(gene_stats["terminal_uncovered_reads"]),
                "read_deficit_score": fmt(
                    bridge_deficit_reads
                    * max(1, gene_stats["max_internal_uncovered_run_kmers"])
                ),
                "record_lengths": ",".join(str(length) for length in sorted(lengths)),
            }
        )
    return rows


def uncovered_runs(flags: list[bool]) -> tuple[list[int], list[int]]:
    internal_runs = []
    terminal_runs = []
    idx = 0
    while idx < len(flags):
        if flags[idx]:
            idx += 1
            continue
        start = idx
        while idx < len(flags) and not flags[idx]:
            idx += 1
        size = idx - start
        left_covered = start > 0 and flags[start - 1]
        right_covered = idx < len(flags) and flags[idx]
        if left_covered and right_covered:
            internal_runs.append(size)
        else:
            terminal_runs.append(size)
    return internal_runs, terminal_runs


def score_rankings(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    scored_rows = []
    for score_name, fields in [
        (
            "read_deficit_score",
            [
                ("read_deficit_score", True, 1.0),
                ("bridge_deficit_reads", True, 1.0),
                ("max_internal_uncovered_run_kmers", True, 0.5),
            ],
        ),
        (
            "bridge_deficit_reads",
            [
                ("bridge_deficit_reads", True, 1.0),
                ("bridge_deficit_read_fraction", True, 0.5),
            ],
        ),
        (
            "uncovered_internal_runs",
            [
                ("internal_uncovered_run_observations", True, 1.0),
                ("mean_internal_uncovered_run_kmers", True, 0.5),
            ],
        ),
    ]:
        scored = []
        for row in rows:
            score = sum(
                percentile_score(rows, row, field, high_is_good) * weight
                for field, high_is_good, weight in fields
            )
            scored.append((score, row))
        scored.sort(key=lambda item: (-item[0], item[1]["output_gene"]))
        for rank, (score, row) in enumerate(scored, start=1):
            scored_rows.append(
                {
                    "score_name": score_name,
                    "rank": str(rank),
                    "score": fmt(score),
                    "output_gene": row["output_gene"],
                    "target_gene": row["target_gene"],
                    "records": row["records"],
                    "anchored_reads": row["anchored_reads"],
                    "bridge_deficit_reads": row["bridge_deficit_reads"],
                    "bridge_deficit_read_fraction": row[
                        "bridge_deficit_read_fraction"
                    ],
                    "max_internal_uncovered_run_kmers": row[
                        "max_internal_uncovered_run_kmers"
                    ],
                    "read_deficit_score": row["read_deficit_score"],
                }
            )
    return scored_rows


def summarize_ranking_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    by_score: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_score[row["score_name"]].append(row)
    summary = []
    for score_name, score_rows in sorted(by_score.items()):
        score_rows = sorted(score_rows, key=lambda row: as_float(row["rank"]))
        positives = [row for row in score_rows if row["target_gene"] == "1"]
        for k in range(1, len(score_rows) + 1):
            selected = score_rows[:k]
            selected_positive = [row for row in selected if row["target_gene"] == "1"]
            precision = ratio(len(selected_positive), len(selected))
            recall = ratio(len(selected_positive), len(positives))
            summary.append(
                {
                    "score_name": score_name,
                    "top_k": str(k),
                    "selected_target_genes": str(len(selected_positive)),
                    "all_target_genes": str(len(positives)),
                    "precision": fmt(precision),
                    "recall": fmt(recall),
                    "f1": fmt(ratio(2 * precision * recall, precision + recall)),
                    "selected_gene_ids": ",".join(
                        row["output_gene"] for row in selected
                    ),
                    "selected_target_gene_ids": ",".join(
                        row["output_gene"] for row in selected_positive
                    ),
                }
            )
    summary.sort(
        key=lambda row: (
            -as_float(row["f1"]),
            -as_float(row["precision"]),
            -as_float(row["recall"]),
            row["score_name"],
            as_float(row["top_k"]),
        )
    )
    return summary


def read_fasta(path: Path) -> list[dict[str, str]]:
    rows = []
    header = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    rows.append(record_from_parts(header, parts))
                header = line[1:].strip()
                parts = []
            else:
                parts.append(line.upper())
    if header is not None:
        rows.append(record_from_parts(header, parts))
    return rows


def record_from_parts(header: str, parts: list[str]) -> dict[str, str]:
    name = header.split()[0]
    match = ID_RE.match(name)
    return {
        "record": name,
        "output_gene": match.group("gene") if match else name,
        "seq": "".join(parts),
    }


def read_fastq_entries(path: Path) -> list[str]:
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


def read_labels(path: Path, positive_column: str) -> dict[str, bool]:
    labels = {}
    for row in read_tsv(path):
        gene = row.get("output_gene", "")
        if gene:
            labels[gene] = as_float(row.get(positive_column, "")) > 0.0
    return labels


def read_tsv(path: Path | None) -> list[dict[str, str]]:
    if path is None:
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def kmers_for_sequences(sequences, k: int) -> set[str]:
    kmers = set()
    for sequence in sequences:
        kmers.update(kmers_for_sequence(sequence, k))
    return kmers


def kmers_for_sequence(sequence: str, k: int):
    if len(sequence) < k:
        return
    for idx in range(len(sequence) - k + 1):
        kmer = sequence[idx : idx + k]
        if "N" not in kmer:
            yield canonical(kmer)


def canonical(seq: str) -> str:
    rc = revcomp(seq)
    return seq if seq <= rc else rc


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def percentile_score(
    rows: list[dict[str, str]],
    row: dict[str, str],
    field: str,
    high_is_good: bool,
) -> float:
    values = sorted(as_float(item.get(field, "")) for item in rows)
    if len(values) <= 1:
        return 0.0
    value = as_float(row.get(field, ""))
    rank = sum(1 for item in values if item <= value) - 1
    percentile = rank / (len(values) - 1)
    return percentile if high_is_good else 1.0 - percentile


def as_float(value: str) -> float:
    try:
        return float(value or "0")
    except ValueError:
        return 0.0


def ratio(numerator: float, denominator: float) -> float:
    return numerator / denominator if denominator else 0.0


def fmt(value: float) -> str:
    return f"{value:.6g}"


def bool_text(value: bool) -> str:
    return "1" if value else "0"


FEATURE_FIELDS = [
    "output_gene",
    "target_gene",
    "records",
    "min_record_bases",
    "max_record_bases",
    "anchored_reads",
    "reads_with_uncovered_kmers",
    "uncovered_kmer_observations",
    "bridge_deficit_reads",
    "bridge_deficit_read_fraction",
    "internal_uncovered_run_observations",
    "max_internal_uncovered_run_kmers",
    "mean_internal_uncovered_run_kmers",
    "terminal_uncovered_reads",
    "read_deficit_score",
    "record_lengths",
]


RANKING_FIELDS = [
    "score_name",
    "rank",
    "score",
    "output_gene",
    "target_gene",
    "records",
    "anchored_reads",
    "bridge_deficit_reads",
    "bridge_deficit_read_fraction",
    "max_internal_uncovered_run_kmers",
    "read_deficit_score",
]


RANKING_SUMMARY_FIELDS = [
    "score_name",
    "top_k",
    "selected_target_genes",
    "all_target_genes",
    "precision",
    "recall",
    "f1",
    "selected_gene_ids",
    "selected_target_gene_ids",
]


if __name__ == "__main__":
    raise SystemExit(main())
