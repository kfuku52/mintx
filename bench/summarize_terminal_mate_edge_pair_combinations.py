#!/usr/bin/env python3
"""Combine left/right terminal mate-edge candidates by transcript."""

from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path


DETAIL_FIELDS = [
    "pair_id",
    "dataset",
    "case",
    "output_gene",
    "transcript",
    "left_materialized_id",
    "right_materialized_id",
    "left_candidate_id",
    "right_candidate_id",
    "left_fraction",
    "right_fraction",
    "union_fraction",
    "exact_stitch_fraction",
    "left_missing_kmers",
    "right_missing_kmers",
    "union_missing_kmers",
    "exact_stitch_missing_kmers",
    "union_gap_reduction_vs_best_single",
    "exact_stitch_gap_reduction_vs_best_single",
    "best_exact_stitch_order",
    "best_exact_stitch_overlap",
    "union_converts_full",
    "exact_stitch_converts_full",
    "status",
]

SUMMARY_FIELDS = [
    "group",
    "pair_rows",
    "target_transcripts",
    "target_genes",
    "union_gap_reducing_rows",
    "exact_stitch_gap_reducing_rows",
    "union_full_rows",
    "exact_stitch_full_rows",
    "transcripts_with_union_full",
    "transcripts_with_exact_stitch_full",
    "genes_with_union_full",
    "genes_with_exact_stitch_full",
    "mean_best_single_fraction",
    "mean_union_fraction",
    "mean_exact_stitch_fraction",
    "mean_union_gap_reduction_vs_best_single",
    "mean_exact_stitch_gap_reduction_vs_best_single",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-summary", required=True, type=Path)
    parser.add_argument("--edge-candidates", required=True, type=Path)
    parser.add_argument("--edge-fasta", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--full-threshold", type=float, default=0.95)
    parser.add_argument("--min-stitch-overlap", type=int, default=20)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    if not 0.0 <= args.full_threshold <= 1.0:
        parser.error("--full-threshold must be between 0 and 1")
    if args.min_stitch_overlap <= 0:
        parser.error("--min-stitch-overlap must be positive")

    cases = {row["case"]: row for row in read_tsv(args.case_summary)}
    seqs = read_fasta(args.edge_fasta)
    truth_cache: dict[str, dict[str, str]] = {}
    candidates = [
        row
        for row in read_tsv(args.edge_candidates)
        if row.get("status") == "materialized"
        and row.get("materialized_id", "") in seqs
    ]
    rows = pair_rows(candidates, seqs, cases, truth_cache, args)
    rows.sort(key=sort_key)
    for idx, row in enumerate(rows, start=1):
        row["pair_id"] = f"terminal_mate_edge_pair_{idx}"
    write_tsv(args.out, rows, DETAIL_FIELDS)
    write_tsv(args.summary_out, summarize(rows), SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def pair_rows(
    candidates: list[dict[str, str]],
    seqs: dict[str, str],
    cases: dict[str, dict[str, str]],
    truth_cache: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    by_target: dict[tuple[str, str, str], dict[str, list[dict[str, str]]]] = {}
    for row in candidates:
        key = (row["dataset"], row["output_gene"], row["transcript"])
        by_target.setdefault(key, {"left": [], "right": []})[row["side"]].append(row)

    out: list[dict[str, str]] = []
    for grouped in by_target.values():
        for left in grouped["left"]:
            for right in grouped["right"]:
                out.append(score_pair(left, right, seqs, cases, truth_cache, args))
    return out


def score_pair(
    left: dict[str, str],
    right: dict[str, str],
    seqs: dict[str, str],
    cases: dict[str, dict[str, str]],
    truth_cache: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    case = cases[left["case"]]
    truth = cached_truth(truth_cache, case["truth"])
    transcript_seq = truth.get(left["transcript"], "")
    left_seq = seqs[left["materialized_id"]]
    right_seq = seqs[right["materialized_id"]]
    if not transcript_seq:
        return empty_row(left, right, "missing_truth")

    target_kmers = kmers(transcript_seq, args.k)
    left_cov = coverage(target_kmers, kmers(left_seq, args.k))
    right_cov = coverage(target_kmers, kmers(right_seq, args.k))
    best_single_missing = min(left_cov.missing, right_cov.missing)
    best_single_fraction = max(left_cov.fraction, right_cov.fraction)
    union_cov = coverage(target_kmers, kmers(left_seq, args.k) | kmers(right_seq, args.k))
    stitch_seq, stitch_order, stitch_overlap = best_stitch(left_seq, right_seq, args.min_stitch_overlap)
    stitch_cov = (
        coverage(target_kmers, kmers(stitch_seq, args.k))
        if stitch_seq
        else Coverage(len(target_kmers) - best_single_missing, len(target_kmers))
    )
    return {
        "pair_id": stable_pair_id(left, right),
        "dataset": left.get("dataset", ""),
        "case": left.get("case", ""),
        "output_gene": left.get("output_gene", ""),
        "transcript": left.get("transcript", ""),
        "left_materialized_id": left.get("materialized_id", ""),
        "right_materialized_id": right.get("materialized_id", ""),
        "left_candidate_id": left.get("candidate_id", ""),
        "right_candidate_id": right.get("candidate_id", ""),
        "left_fraction": fmt(left_cov.fraction),
        "right_fraction": fmt(right_cov.fraction),
        "union_fraction": fmt(union_cov.fraction),
        "exact_stitch_fraction": fmt(stitch_cov.fraction),
        "left_missing_kmers": str(left_cov.missing),
        "right_missing_kmers": str(right_cov.missing),
        "union_missing_kmers": str(union_cov.missing),
        "exact_stitch_missing_kmers": str(stitch_cov.missing),
        "union_gap_reduction_vs_best_single": str(best_single_missing - union_cov.missing),
        "exact_stitch_gap_reduction_vs_best_single": str(best_single_missing - stitch_cov.missing),
        "best_exact_stitch_order": stitch_order,
        "best_exact_stitch_overlap": str(stitch_overlap),
        "union_converts_full": bool_text(union_cov.fraction >= args.full_threshold),
        "exact_stitch_converts_full": bool_text(stitch_cov.fraction >= args.full_threshold),
        "status": "ok",
        "_best_single_fraction": fmt(best_single_fraction),
    }


def best_stitch(left_seq: str, right_seq: str, min_overlap: int) -> tuple[str, str, int]:
    candidates = []
    overlap = suffix_prefix_overlap(left_seq, right_seq, min_overlap)
    if overlap:
        candidates.append((left_seq + right_seq[overlap:], "left_then_right", overlap))
    overlap = suffix_prefix_overlap(right_seq, left_seq, min_overlap)
    if overlap:
        candidates.append((right_seq + left_seq[overlap:], "right_then_left", overlap))
    if not candidates:
        return "", "", 0
    candidates.sort(key=lambda item: (item[2], len(item[0])), reverse=True)
    return candidates[0]


def suffix_prefix_overlap(left: str, right: str, min_overlap: int) -> int:
    for overlap in range(min(len(left), len(right)), min_overlap - 1, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


class Coverage:
    def __init__(self, covered: int, total: int) -> None:
        self.covered = covered
        self.total = total

    @property
    def missing(self) -> int:
        return max(0, self.total - self.covered)

    @property
    def fraction(self) -> float:
        return self.covered / self.total if self.total else 0.0


def coverage(target_kmers: set[str], observed_kmers: set[str]) -> Coverage:
    return Coverage(len(target_kmers & observed_kmers), len(target_kmers))


def kmers(seq: str, k: int) -> set[str]:
    seq = seq.upper()
    if len(seq) < k:
        return set()
    return {seq[idx : idx + k] for idx in range(0, len(seq) - k + 1)}


def empty_row(left: dict[str, str], right: dict[str, str], status: str) -> dict[str, str]:
    out = {field: "" for field in DETAIL_FIELDS}
    out.update(
        {
            "pair_id": stable_pair_id(left, right),
            "dataset": left.get("dataset", ""),
            "case": left.get("case", ""),
            "output_gene": left.get("output_gene", ""),
            "transcript": left.get("transcript", ""),
            "left_materialized_id": left.get("materialized_id", ""),
            "right_materialized_id": right.get("materialized_id", ""),
            "left_candidate_id": left.get("candidate_id", ""),
            "right_candidate_id": right.get("candidate_id", ""),
            "status": status,
        }
    )
    return out


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    ok_rows = [row for row in rows if row["status"] == "ok"]
    groups = [("all", ok_rows)]
    return [summarize_group(name, group) for name, group in groups]


def summarize_group(name: str, rows: list[dict[str, str]]) -> dict[str, str]:
    union_reducing = [row for row in rows if as_int(row["union_gap_reduction_vs_best_single"]) > 0]
    stitch_reducing = [row for row in rows if as_int(row["exact_stitch_gap_reduction_vs_best_single"]) > 0]
    union_full = [row for row in rows if row["union_converts_full"] == "1"]
    stitch_full = [row for row in rows if row["exact_stitch_converts_full"] == "1"]
    return {
        "group": name,
        "pair_rows": str(len(rows)),
        "target_transcripts": str(len({target_key(row) for row in rows})),
        "target_genes": str(len({gene_key(row) for row in rows})),
        "union_gap_reducing_rows": str(len(union_reducing)),
        "exact_stitch_gap_reducing_rows": str(len(stitch_reducing)),
        "union_full_rows": str(len(union_full)),
        "exact_stitch_full_rows": str(len(stitch_full)),
        "transcripts_with_union_full": str(len({target_key(row) for row in union_full})),
        "transcripts_with_exact_stitch_full": str(len({target_key(row) for row in stitch_full})),
        "genes_with_union_full": str(len({gene_key(row) for row in union_full})),
        "genes_with_exact_stitch_full": str(len({gene_key(row) for row in stitch_full})),
        "mean_best_single_fraction": fmt(mean(as_float(row.get("_best_single_fraction", "0")) for row in rows)),
        "mean_union_fraction": fmt(mean(as_float(row["union_fraction"]) for row in rows)),
        "mean_exact_stitch_fraction": fmt(mean(as_float(row["exact_stitch_fraction"]) for row in rows)),
        "mean_union_gap_reduction_vs_best_single": fmt(
            mean(as_int(row["union_gap_reduction_vs_best_single"]) for row in rows)
        ),
        "mean_exact_stitch_gap_reduction_vs_best_single": fmt(
            mean(as_int(row["exact_stitch_gap_reduction_vs_best_single"]) for row in rows)
        ),
    }


def sort_key(row: dict[str, str]) -> tuple[int, float, int, str]:
    return (
        0 if row["status"] == "ok" else 1,
        -as_float(row.get("union_fraction", "0")),
        -as_int(row.get("union_gap_reduction_vs_best_single", "0")),
        row.get("pair_id", ""),
    )


def stable_pair_id(left: dict[str, str], right: dict[str, str]) -> str:
    raw = "|".join(
        [
            left.get("materialized_id", ""),
            right.get("materialized_id", ""),
            left.get("dataset", ""),
            left.get("output_gene", ""),
            left.get("transcript", ""),
        ]
    )
    return "terminal_mate_edge_pair_" + hashlib.md5(raw.encode("utf-8")).hexdigest()[:12]


def target_key(row: dict[str, str]) -> str:
    return f"{row['dataset']}:{row['output_gene']}:{row['transcript']}"


def gene_key(row: dict[str, str]) -> str:
    return f"{row['dataset']}:{row['output_gene']}"


def cached_truth(cache: dict[str, dict[str, str]], path: str) -> dict[str, str]:
    if path not in cache:
        cache[path] = read_fasta(Path(path))
    return cache[path]


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    header: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records[header.split()[0]] = "".join(parts).upper()
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        records[header.split()[0]] = "".join(parts).upper()
    return records


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def mean(values) -> float:
    vals = list(values)
    return sum(vals) / len(vals) if vals else 0.0


def as_int(value: str) -> int:
    try:
        return int(float(value or "0"))
    except ValueError:
        return 0


def as_float(value: str) -> float:
    try:
        return float(value or "0")
    except ValueError:
        return 0.0


def fmt(value: float) -> str:
    return f"{value:.6g}"


def bool_text(value: bool) -> str:
    return "1" if value else "0"


if __name__ == "__main__":
    raise SystemExit(main())
