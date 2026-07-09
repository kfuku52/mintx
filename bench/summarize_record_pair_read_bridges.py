#!/usr/bin/env python3
"""Summarize truth-free read bridges between records in each output gene."""

from __future__ import annotations

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.summarize_read_uncovered_gene_deficit import (
    as_float,
    bool_text,
    fmt,
    kmers_for_sequence,
    kmers_for_sequences,
    percentile_score,
    ratio,
    read_fastq_entries,
    read_labels,
    write_tsv,
)

ID_RE = re.compile(r"^(?P<gene>MinTx_c\d+_g\d+)_i\d+(?:\b|$)")
HEADER_KV_RE = re.compile(r"(?P<key>[A-Za-z_][A-Za-z0-9_]*)=(?P<value>[^\s]+)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--reads", action="append", required=True, type=Path)
    parser.add_argument("--labels", type=Path)
    parser.add_argument("--label-positive-column", default="near_below_target_count")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--pair-out", type=Path)
    parser.add_argument("--ranking-out", type=Path)
    parser.add_argument("--ranking-summary-out", type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-record-anchor-kmers", type=int, default=6)
    parser.add_argument("--min-novel-run-kmers", type=int, default=20)
    parser.add_argument("--min-pair-support", type=int, default=2)
    parser.add_argument("--min-unique-novel-fraction", type=float, default=0.0)
    parser.add_argument(
        "--terminal-anchor-bases",
        type=int,
        default=0,
        help=(
            "require pair bridge anchors to use k-mers from record termini "
            "within this many bases; 0 disables"
        ),
    )
    parser.add_argument(
        "--max-anchored-records",
        type=int,
        default=0,
        help="skip reads anchoring more than this many records in a gene; 0 disables",
    )
    args = parser.parse_args()
    if args.k <= 0:
        parser.error("-k must be positive")
    if args.min_record_anchor_kmers < 0:
        parser.error("--min-record-anchor-kmers must be non-negative")
    if args.min_novel_run_kmers < 0:
        parser.error("--min-novel-run-kmers must be non-negative")
    if args.min_pair_support <= 0:
        parser.error("--min-pair-support must be positive")
    if not 0.0 <= args.min_unique_novel_fraction <= 1.0:
        parser.error("--min-unique-novel-fraction must be between 0 and 1")
    if args.terminal_anchor_bases < 0:
        parser.error("--terminal-anchor-bases must be non-negative")
    if args.max_anchored_records < 0:
        parser.error("--max-anchored-records must be non-negative")

    records = read_fasta_with_metadata(args.assembly)
    reads = []
    for read_path in args.reads:
        reads.extend(read_fastq_entries(read_path))
    labels = (
        read_labels(args.labels, args.label_positive_column)
        if args.labels is not None
        else {}
    )
    gene_rows, pair_rows = summarize_record_pair_bridges(
        records,
        reads,
        labels,
        args.k,
        args.min_record_anchor_kmers,
        args.min_novel_run_kmers,
        args.min_pair_support,
        args.min_unique_novel_fraction,
        args.terminal_anchor_bases,
        args.max_anchored_records,
    )
    write_tsv(args.out, gene_rows, GENE_FIELDS)
    print(args.out)
    if args.pair_out:
        write_tsv(args.pair_out, pair_rows, PAIR_FIELDS)
        print(args.pair_out)
    if args.ranking_out:
        ranking_rows = score_rankings(gene_rows)
        write_tsv(args.ranking_out, ranking_rows, RANKING_FIELDS)
        print(args.ranking_out)
        if args.ranking_summary_out:
            summary_rows = summarize_ranking_rows(ranking_rows)
            write_tsv(args.ranking_summary_out, summary_rows, RANKING_SUMMARY_FIELDS)
            print(args.ranking_summary_out)
    return 0


def summarize_record_pair_bridges(
    records: list[dict[str, str]],
    reads: list[str],
    labels: dict[str, bool],
    k: int,
    min_record_anchor_kmers: int,
    min_novel_run_kmers: int,
    min_pair_support: int,
    min_unique_novel_fraction: float,
    terminal_anchor_bases: int,
    max_anchored_records: int,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    records_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    for record in records:
        records_by_gene[record["output_gene"]].append(record)
    record_kmers = {
        record["record"]: kmers_for_sequences([record["seq"]], k) for record in records
    }
    terminal_record_kmers = {
        record["record"]: terminal_kmers(record["seq"], k, terminal_anchor_bases)
        for record in records
    }
    gene_kmers = {
        gene: set().union(*(record_kmers[record["record"]] for record in gene_records))
        for gene, gene_records in records_by_gene.items()
    }
    all_gene_kmers = set().union(*gene_kmers.values()) if gene_kmers else set()
    other_gene_kmers = {
        gene: all_gene_kmers - gene_kmers_for_gene for gene, gene_kmers_for_gene in gene_kmers.items()
    }
    pair_stats: dict[tuple[str, str, str], dict[str, object]] = defaultdict(
        lambda: {
            "support_reads": 0,
            "effective_support_reads": 0.0,
            "max_read_pair_ambiguity": 0,
            "read_pair_ambiguity_sum": 0,
            "max_novel_run_kmers": 0,
            "novel_kmer_observations": 0,
            "unique_novel_kmer_observations": 0,
            "novel_kmers": set(),
            "unique_novel_kmers": set(),
        }
    )
    records_by_id = {record["record"]: record for record in records}

    for read in reads:
        read_kmers = list(kmers_for_sequence(read, k))
        if not read_kmers:
            continue
        read_kmer_set = set(read_kmers)
        for gene, gene_records in records_by_gene.items():
            anchored_records = []
            for record in gene_records:
                kmers = record_kmers[record["record"]]
                anchors = read_kmer_set & kmers
                if len(anchors) >= min_record_anchor_kmers:
                    positions = [
                        idx for idx, kmer in enumerate(read_kmers) if kmer in kmers
                    ]
                    terminal_positions = (
                        [
                            idx
                            for idx, kmer in enumerate(read_kmers)
                            if kmer in terminal_record_kmers[record["record"]]
                        ]
                        if terminal_anchor_bases
                        else positions
                    )
                    if terminal_anchor_bases and not terminal_positions:
                        continue
                    anchored_records.append((record, positions, terminal_positions))
            if len(anchored_records) < 2:
                continue
            if max_anchored_records and len(anchored_records) > max_anchored_records:
                continue
            gene_union = gene_kmers[gene]
            other_union = other_gene_kmers[gene]
            uncovered_flags = [kmer not in gene_union for kmer in read_kmers]
            read_bridges = []
            for left_idx, (left, _left_positions, left_terminal_positions) in enumerate(
                anchored_records
            ):
                for (
                    right,
                    _right_positions,
                    right_terminal_positions,
                ) in anchored_records[left_idx + 1 :]:
                    bridge = best_pair_bridge(
                        read_kmers,
                        uncovered_flags,
                        left_terminal_positions,
                        right_terminal_positions,
                        other_union,
                        min_novel_run_kmers,
                    )
                    if bridge is None:
                        continue
                    novel_run, novel_kmers, unique_novel_kmers = bridge
                    if ratio(len(unique_novel_kmers), len(novel_kmers)) < min_unique_novel_fraction:
                        continue
                    key = tuple(sorted([left["record"], right["record"]]))
                    read_bridges.append((key, novel_run, novel_kmers, unique_novel_kmers))
            if not read_bridges:
                continue
            read_pair_ambiguity = len(read_bridges)
            effective_weight = 1.0 / read_pair_ambiguity
            for key, novel_run, novel_kmers, unique_novel_kmers in read_bridges:
                stat = pair_stats[(gene, key[0], key[1])]
                stat["support_reads"] = int(stat["support_reads"]) + 1
                stat["effective_support_reads"] = float(
                    stat["effective_support_reads"]
                ) + effective_weight
                stat["max_read_pair_ambiguity"] = max(
                    int(stat["max_read_pair_ambiguity"]),
                    read_pair_ambiguity,
                )
                stat["read_pair_ambiguity_sum"] = int(
                    stat["read_pair_ambiguity_sum"]
                ) + read_pair_ambiguity
                stat["max_novel_run_kmers"] = max(
                    int(stat["max_novel_run_kmers"]),
                    novel_run,
                )
                stat["novel_kmer_observations"] = int(
                    stat["novel_kmer_observations"]
                ) + len(novel_kmers)
                stat["unique_novel_kmer_observations"] = int(
                    stat["unique_novel_kmer_observations"]
                ) + len(unique_novel_kmers)
                stat["novel_kmers"].update(novel_kmers)
                stat["unique_novel_kmers"].update(unique_novel_kmers)

    pair_rows = []
    for (gene, left_record, right_record), stat in sorted(pair_stats.items()):
        novel_kmers = stat["novel_kmers"]
        unique_novel_kmers = stat["unique_novel_kmers"]
        support_reads = int(stat["support_reads"])
        effective_support_reads = float(stat["effective_support_reads"])
        left = records_by_id.get(left_record, {})
        right = records_by_id.get(right_record, {})
        left_cov = as_float(left.get("mean_cov", ""))
        right_cov = as_float(right.get("mean_cov", ""))
        coverage_ratio = symmetric_ratio(left_cov, right_cov)
        left_len = as_float(left.get("len", ""))
        right_len = as_float(right.get("len", ""))
        length_ratio = symmetric_ratio(left_len, right_len)
        unique_fraction = ratio(len(unique_novel_kmers), len(novel_kmers))
        selected = (
            support_reads >= min_pair_support
            and unique_fraction >= min_unique_novel_fraction
        )
        effective_selected = (
            effective_support_reads >= min_pair_support
            and unique_fraction >= min_unique_novel_fraction
        )
        pair_rows.append(
            {
                "output_gene": gene,
                "target_gene": bool_text(labels.get(gene, False)),
                "left_record": left_record,
                "right_record": right_record,
                "left_mean_cov": fmt(left_cov),
                "right_mean_cov": fmt(right_cov),
                "pair_coverage_ratio": fmt(coverage_ratio),
                "pair_length_ratio": fmt(length_ratio),
                "support_reads": str(support_reads),
                "effective_support_reads": fmt(effective_support_reads),
                "mean_read_pair_ambiguity": fmt(
                    ratio(int(stat["read_pair_ambiguity_sum"]), support_reads)
                ),
                "max_read_pair_ambiguity": str(stat["max_read_pair_ambiguity"]),
                "max_novel_run_kmers": str(stat["max_novel_run_kmers"]),
                "novel_kmer_observations": str(stat["novel_kmer_observations"]),
                "unique_novel_kmer_observations": str(
                    stat["unique_novel_kmer_observations"]
                ),
                "distinct_novel_kmers": str(len(novel_kmers)),
                "distinct_unique_novel_kmers": str(len(unique_novel_kmers)),
                "unique_novel_fraction": fmt(unique_fraction),
                "selected_pair": bool_text(selected),
                "effective_selected_pair": bool_text(effective_selected),
            }
        )

    selected_pairs_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    effective_selected_pairs_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    all_pairs_by_gene: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in pair_rows:
        all_pairs_by_gene[row["output_gene"]].append(row)
        if row["selected_pair"] == "1":
            selected_pairs_by_gene[row["output_gene"]].append(row)
        if row["effective_selected_pair"] == "1":
            effective_selected_pairs_by_gene[row["output_gene"]].append(row)

    gene_rows = []
    for gene in sorted(records_by_gene):
        gene_records = records_by_gene[gene]
        lengths = [len(record["seq"]) for record in gene_records]
        selected_pairs = selected_pairs_by_gene.get(gene, [])
        effective_selected_pairs = effective_selected_pairs_by_gene.get(gene, [])
        all_pairs = all_pairs_by_gene.get(gene, [])
        max_support = max((as_float(row["support_reads"]) for row in selected_pairs), default=0.0)
        max_effective_support = max(
            (as_float(row["effective_support_reads"]) for row in effective_selected_pairs),
            default=0.0,
        )
        max_run = max(
            (as_float(row["max_novel_run_kmers"]) for row in selected_pairs),
            default=0.0,
        )
        max_effective_run = max(
            (as_float(row["max_novel_run_kmers"]) for row in effective_selected_pairs),
            default=0.0,
        )
        max_unique_fraction = max(
            (as_float(row["unique_novel_fraction"]) for row in selected_pairs),
            default=0.0,
        )
        min_pair_coverage_ratio = min(
            (as_float(row["pair_coverage_ratio"]) for row in selected_pairs),
            default=0.0,
        )
        max_pair_coverage_ratio = max(
            (as_float(row["pair_coverage_ratio"]) for row in selected_pairs),
            default=0.0,
        )
        min_pair_length_ratio = min(
            (as_float(row["pair_length_ratio"]) for row in selected_pairs),
            default=0.0,
        )
        mean_pair_ambiguity = max(
            (as_float(row["mean_read_pair_ambiguity"]) for row in selected_pairs),
            default=0.0,
        )
        effective_score = (
            len(effective_selected_pairs)
            * max(1.0, max_effective_support)
            * max(1.0, max_effective_run)
        )
        gene_rows.append(
            {
                "output_gene": gene,
                "target_gene": bool_text(labels.get(gene, False)),
                "records": str(len(gene_records)),
                "record_pairs": str(len(gene_records) * (len(gene_records) - 1) // 2),
                "observed_bridge_pairs": str(len(all_pairs)),
                "selected_bridge_pairs": str(len(selected_pairs)),
                "effective_selected_bridge_pairs": str(len(effective_selected_pairs)),
                "terminal_anchor_bases": str(terminal_anchor_bases),
                "max_pair_support_reads": fmt(max_support),
                "max_pair_effective_support_reads": fmt(max_effective_support),
                "max_pair_mean_read_pair_ambiguity": fmt(mean_pair_ambiguity),
                "max_pair_novel_run_kmers": fmt(max_run),
                "max_pair_unique_novel_fraction": fmt(max_unique_fraction),
                "min_pair_coverage_ratio": fmt(min_pair_coverage_ratio),
                "max_pair_coverage_ratio": fmt(max_pair_coverage_ratio),
                "min_pair_length_ratio": fmt(min_pair_length_ratio),
                "pair_bridge_score": fmt(
                    len(selected_pairs) * max(1.0, max_support) * max(1.0, max_run)
                ),
                "effective_pair_bridge_score": fmt(effective_score),
                "min_record_bases": str(min(lengths) if lengths else 0),
                "max_record_bases": str(max(lengths) if lengths else 0),
                "record_lengths": ",".join(str(length) for length in sorted(lengths)),
            }
        )
    return gene_rows, pair_rows


def best_pair_bridge(
    read_kmers: list[str],
    uncovered_flags: list[bool],
    left_positions: list[int],
    right_positions: list[int],
    other_gene_kmers: set[str],
    min_novel_run_kmers: int,
) -> tuple[int, set[str], set[str]] | None:
    best: tuple[int, set[str], set[str]] | None = None
    for left_pos in left_positions:
        for right_pos in right_positions:
            if left_pos == right_pos:
                continue
            start = min(left_pos, right_pos) + 1
            end = max(left_pos, right_pos)
            if start >= end:
                continue
            run_start = None
            runs = []
            for idx in range(start, end):
                if uncovered_flags[idx]:
                    if run_start is None:
                        run_start = idx
                elif run_start is not None:
                    runs.append((run_start, idx))
                    run_start = None
            if run_start is not None:
                runs.append((run_start, end))
            for run_left, run_right in runs:
                run_len = run_right - run_left
                if run_len < min_novel_run_kmers:
                    continue
                novel_kmers = set(read_kmers[run_left:run_right])
                unique_novel_kmers = {
                    kmer for kmer in novel_kmers if kmer not in other_gene_kmers
                }
                if best is None or run_len > best[0]:
                    best = (run_len, novel_kmers, unique_novel_kmers)
    return best


def terminal_kmers(sequence: str, k: int, terminal_anchor_bases: int) -> set[str]:
    if terminal_anchor_bases <= 0:
        return set(kmers_for_sequence(sequence, k))
    if len(sequence) < k:
        return set()
    span = max(k, terminal_anchor_bases)
    left = sequence[:span]
    right = sequence[-span:]
    return set(kmers_for_sequence(left, k)) | set(kmers_for_sequence(right, k))


def read_fasta_with_metadata(path: Path) -> list[dict[str, str]]:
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
    kv = {item.group("key"): item.group("value") for item in HEADER_KV_RE.finditer(header)}
    seq = "".join(parts)
    return {
        "record": name,
        "output_gene": match.group("gene") if match else name,
        "seq": seq,
        "header": header,
        "len": kv.get("len", str(len(seq))),
        "mean_cov": kv.get("mean_cov", ""),
    }


def symmetric_ratio(left: float, right: float) -> float:
    if left <= 0.0 or right <= 0.0:
        return 0.0
    return max(left, right) / min(left, right)


def score_rankings(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    scored_rows = []
    for score_name, terms in [
        (
            "pair_bridge_score",
            [
                ("pair_bridge_score", True, 1.0),
                ("selected_bridge_pairs", True, 0.5),
                ("max_pair_support_reads", True, 0.5),
            ],
        ),
        (
            "effective_pair_bridge_score",
            [
                ("effective_pair_bridge_score", True, 1.0),
                ("effective_selected_bridge_pairs", True, 0.5),
                ("max_pair_effective_support_reads", True, 0.5),
                ("max_pair_mean_read_pair_ambiguity", False, 0.25),
            ],
        ),
        (
            "specific_pair_bridge_score",
            [
                ("effective_pair_bridge_score", True, 1.0),
                ("max_pair_unique_novel_fraction", True, 0.75),
                ("observed_bridge_pairs", False, 0.25),
            ],
        ),
        (
            "coverage_balanced_pair_bridge_score",
            [
                ("pair_bridge_score", True, 1.0),
                ("min_pair_coverage_ratio", False, 0.75),
                ("max_pair_mean_read_pair_ambiguity", False, 0.25),
            ],
        ),
        (
            "coverage_divergent_pair_bridge_score",
            [
                ("pair_bridge_score", True, 1.0),
                ("max_pair_coverage_ratio", True, 0.75),
                ("max_pair_mean_read_pair_ambiguity", False, 0.25),
            ],
        ),
        (
            "compact_pair_bridge_score",
            [
                ("pair_bridge_score", True, 1.0),
                ("max_record_bases", False, 0.5),
                ("max_pair_unique_novel_fraction", True, 0.5),
            ],
        ),
    ]:
        scored = []
        for row in rows:
            score = sum(
                percentile_score(rows, row, field, high_is_good) * weight
                for field, high_is_good, weight in terms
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
                    "selected_bridge_pairs": row["selected_bridge_pairs"],
                    "effective_selected_bridge_pairs": row[
                        "effective_selected_bridge_pairs"
                    ],
                    "max_pair_support_reads": row["max_pair_support_reads"],
                    "max_pair_effective_support_reads": row[
                        "max_pair_effective_support_reads"
                    ],
                    "max_pair_mean_read_pair_ambiguity": row[
                        "max_pair_mean_read_pair_ambiguity"
                    ],
                    "max_pair_novel_run_kmers": row["max_pair_novel_run_kmers"],
                    "max_pair_unique_novel_fraction": row[
                        "max_pair_unique_novel_fraction"
                    ],
                    "min_pair_coverage_ratio": row["min_pair_coverage_ratio"],
                    "max_pair_coverage_ratio": row["max_pair_coverage_ratio"],
                    "min_pair_length_ratio": row["min_pair_length_ratio"],
                    "pair_bridge_score": row["pair_bridge_score"],
                    "effective_pair_bridge_score": row["effective_pair_bridge_score"],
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


GENE_FIELDS = [
    "output_gene",
    "target_gene",
    "records",
    "record_pairs",
    "observed_bridge_pairs",
    "selected_bridge_pairs",
    "effective_selected_bridge_pairs",
    "terminal_anchor_bases",
    "max_pair_support_reads",
    "max_pair_effective_support_reads",
    "max_pair_mean_read_pair_ambiguity",
    "max_pair_novel_run_kmers",
    "max_pair_unique_novel_fraction",
    "min_pair_coverage_ratio",
    "max_pair_coverage_ratio",
    "min_pair_length_ratio",
    "pair_bridge_score",
    "effective_pair_bridge_score",
    "min_record_bases",
    "max_record_bases",
    "record_lengths",
]


PAIR_FIELDS = [
    "output_gene",
    "target_gene",
    "left_record",
    "right_record",
    "left_mean_cov",
    "right_mean_cov",
    "pair_coverage_ratio",
    "pair_length_ratio",
    "support_reads",
    "effective_support_reads",
    "mean_read_pair_ambiguity",
    "max_read_pair_ambiguity",
    "max_novel_run_kmers",
    "novel_kmer_observations",
    "unique_novel_kmer_observations",
    "distinct_novel_kmers",
    "distinct_unique_novel_kmers",
    "unique_novel_fraction",
    "selected_pair",
    "effective_selected_pair",
]


RANKING_FIELDS = [
    "score_name",
    "rank",
    "score",
    "output_gene",
    "target_gene",
    "records",
    "selected_bridge_pairs",
    "effective_selected_bridge_pairs",
    "max_pair_support_reads",
    "max_pair_effective_support_reads",
    "max_pair_mean_read_pair_ambiguity",
    "max_pair_novel_run_kmers",
    "max_pair_unique_novel_fraction",
    "min_pair_coverage_ratio",
    "max_pair_coverage_ratio",
    "min_pair_length_ratio",
    "pair_bridge_score",
    "effective_pair_bridge_score",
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
