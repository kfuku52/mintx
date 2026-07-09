#!/usr/bin/env python3
"""Measure target k-mer gap reduction from terminal mate-chain worklists."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


DETAIL_FIELDS = [
    "candidate_id",
    "dataset",
    "case",
    "output_gene",
    "transcript",
    "side",
    "source_record",
    "mate_record",
    "gap_kmers",
    "mate_landing_reads",
    "source_path_relation",
    "exact_stitch_overlap",
    "source_fraction",
    "extension_fraction",
    "mate_union_fraction",
    "exact_stitch_fraction",
    "source_missing_kmers",
    "extension_missing_kmers",
    "mate_union_missing_kmers",
    "exact_stitch_missing_kmers",
    "extension_gap_reduction",
    "mate_union_gap_reduction",
    "exact_stitch_gap_reduction",
    "extension_converts_full",
    "mate_union_converts_full",
    "exact_stitch_converts_full",
    "status",
]

SUMMARY_FIELDS = [
    "group",
    "candidate_rows",
    "target_sides",
    "target_genes",
    "extension_gap_reducing_rows",
    "mate_union_gap_reducing_rows",
    "exact_stitch_gap_reducing_rows",
    "extension_full_rows",
    "mate_union_full_rows",
    "exact_stitch_full_rows",
    "genes_with_extension_gap_reduction",
    "genes_with_mate_union_gap_reduction",
    "genes_with_exact_stitch_gap_reduction",
    "target_sides_with_extension_gap_reduction",
    "target_sides_with_mate_union_gap_reduction",
    "target_sides_with_exact_stitch_gap_reduction",
    "genes_with_extension_full",
    "genes_with_mate_union_full",
    "genes_with_exact_stitch_full",
    "target_sides_with_extension_full",
    "target_sides_with_mate_union_full",
    "target_sides_with_exact_stitch_full",
    "mean_source_fraction",
    "mean_extension_fraction",
    "mean_mate_union_fraction",
    "mean_exact_stitch_fraction",
    "mean_extension_gap_reduction",
    "mean_mate_union_gap_reduction",
    "mean_exact_stitch_gap_reduction",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-summary", required=True, type=Path)
    parser.add_argument("--worklist", required=True, type=Path)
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
    cache: dict[tuple[str, str], dict[str, str]] = {}
    rows = [score_row(row, cases[row["case"]], cache, args) for row in read_tsv(args.worklist)]
    write_tsv(args.out, rows, DETAIL_FIELDS)
    write_tsv(args.summary_out, summarize(rows), SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def score_row(
    row: dict[str, str],
    case: dict[str, str],
    cache: dict[tuple[str, str], dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    assembly = cached_fasta(cache, "assembly", case["assembly"])
    truth = cached_fasta(cache, "truth", case["truth"])
    transcript_seq = truth.get(row["transcript"], "")
    source_seq = assembly.get(row["source_record"], "")
    mate_seq = assembly.get(row["mate_record"], "")
    if not transcript_seq or not source_seq or not mate_seq:
        return empty_row(row, "missing_sequence")

    extension_seq = row.get("extension_sequence", "").upper()
    extended_seq = terminal_extend(source_seq, extension_seq, row.get("side", ""))
    stitched_seq, overlap = exact_stitch(extended_seq, mate_seq, row.get("side", ""), args.min_stitch_overlap)

    target_kmers = kmers(transcript_seq, args.k)
    source_kmers = kmers(source_seq, args.k)
    extension_kmers = kmers(extended_seq, args.k)
    mate_union_kmers = extension_kmers | kmers(mate_seq, args.k)
    stitch_kmers = kmers(stitched_seq, args.k) if stitched_seq else set()

    source = coverage(target_kmers, source_kmers)
    extension = coverage(target_kmers, extension_kmers)
    mate_union = coverage(target_kmers, mate_union_kmers)
    stitch = coverage(target_kmers, stitch_kmers) if stitch_kmers else source

    return {
        "candidate_id": row.get("candidate_id", ""),
        "dataset": row.get("dataset", ""),
        "case": row.get("case", ""),
        "output_gene": row.get("output_gene", ""),
        "transcript": row.get("transcript", ""),
        "side": row.get("side", ""),
        "source_record": row.get("source_record", ""),
        "mate_record": row.get("mate_record", ""),
        "gap_kmers": row.get("gap_kmers", ""),
        "mate_landing_reads": row.get("mate_landing_reads", ""),
        "source_path_relation": row.get("source_path_relation", ""),
        "exact_stitch_overlap": str(overlap),
        "source_fraction": fmt(source.fraction),
        "extension_fraction": fmt(extension.fraction),
        "mate_union_fraction": fmt(mate_union.fraction),
        "exact_stitch_fraction": fmt(stitch.fraction),
        "source_missing_kmers": str(source.missing),
        "extension_missing_kmers": str(extension.missing),
        "mate_union_missing_kmers": str(mate_union.missing),
        "exact_stitch_missing_kmers": str(stitch.missing),
        "extension_gap_reduction": str(source.missing - extension.missing),
        "mate_union_gap_reduction": str(source.missing - mate_union.missing),
        "exact_stitch_gap_reduction": str(source.missing - stitch.missing),
        "extension_converts_full": bool_text(extension.fraction >= args.full_threshold),
        "mate_union_converts_full": bool_text(mate_union.fraction >= args.full_threshold),
        "exact_stitch_converts_full": bool_text(stitch.fraction >= args.full_threshold),
        "status": "ok",
    }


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


def terminal_extend(source_seq: str, extension_seq: str, side: str) -> str:
    if side == "left":
        return extension_seq + source_seq
    if side == "right":
        return source_seq + extension_seq
    return source_seq


def exact_stitch(source_seq: str, mate_seq: str, side: str, min_overlap: int) -> tuple[str, int]:
    if side == "left":
        overlap = suffix_prefix_overlap(mate_seq, source_seq, min_overlap)
        if overlap:
            return mate_seq + source_seq[overlap:], overlap
        return "", 0
    overlap = suffix_prefix_overlap(source_seq, mate_seq, min_overlap)
    if overlap:
        return source_seq + mate_seq[overlap:], overlap
    return "", 0


def suffix_prefix_overlap(left: str, right: str, min_overlap: int) -> int:
    max_overlap = min(len(left), len(right))
    for overlap in range(max_overlap, min_overlap - 1, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


def kmers(seq: str, k: int) -> set[str]:
    seq = seq.upper()
    if len(seq) < k:
        return set()
    return {seq[idx : idx + k] for idx in range(0, len(seq) - k + 1)}


def empty_row(row: dict[str, str], status: str) -> dict[str, str]:
    out = {field: "" for field in DETAIL_FIELDS}
    for field in [
        "candidate_id",
        "dataset",
        "case",
        "output_gene",
        "transcript",
        "side",
        "source_record",
        "mate_record",
        "gap_kmers",
        "mate_landing_reads",
        "source_path_relation",
    ]:
        out[field] = row.get(field, "")
    out["status"] = status
    return out


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    ok_rows = [row for row in rows if row.get("status") == "ok"]
    groups = [("all", ok_rows)]
    for side in ["left", "right"]:
        groups.append((f"side={side}", [row for row in ok_rows if row["side"] == side]))
    return [summarize_group(name, group) for name, group in groups]


def summarize_group(name: str, rows: list[dict[str, str]]) -> dict[str, str]:
    extension_reducing = [row for row in rows if as_int(row["extension_gap_reduction"]) > 0]
    mate_reducing = [row for row in rows if as_int(row["mate_union_gap_reduction"]) > 0]
    stitch_reducing = [row for row in rows if as_int(row["exact_stitch_gap_reduction"]) > 0]
    extension_full = [row for row in rows if row["extension_converts_full"] == "1"]
    mate_full = [row for row in rows if row["mate_union_converts_full"] == "1"]
    stitch_full = [row for row in rows if row["exact_stitch_converts_full"] == "1"]
    return {
        "group": name,
        "candidate_rows": str(len(rows)),
        "target_sides": str(len({target_side_key(row) for row in rows})),
        "target_genes": str(len({gene_key(row) for row in rows})),
        "extension_gap_reducing_rows": str(len(extension_reducing)),
        "mate_union_gap_reducing_rows": str(len(mate_reducing)),
        "exact_stitch_gap_reducing_rows": str(len(stitch_reducing)),
        "extension_full_rows": str(len(extension_full)),
        "mate_union_full_rows": str(len(mate_full)),
        "exact_stitch_full_rows": str(len(stitch_full)),
        "genes_with_extension_gap_reduction": str(len({gene_key(row) for row in extension_reducing})),
        "genes_with_mate_union_gap_reduction": str(len({gene_key(row) for row in mate_reducing})),
        "genes_with_exact_stitch_gap_reduction": str(len({gene_key(row) for row in stitch_reducing})),
        "target_sides_with_extension_gap_reduction": str(
            len({target_side_key(row) for row in extension_reducing})
        ),
        "target_sides_with_mate_union_gap_reduction": str(
            len({target_side_key(row) for row in mate_reducing})
        ),
        "target_sides_with_exact_stitch_gap_reduction": str(
            len({target_side_key(row) for row in stitch_reducing})
        ),
        "genes_with_extension_full": str(len({gene_key(row) for row in extension_full})),
        "genes_with_mate_union_full": str(len({gene_key(row) for row in mate_full})),
        "genes_with_exact_stitch_full": str(len({gene_key(row) for row in stitch_full})),
        "target_sides_with_extension_full": str(len({target_side_key(row) for row in extension_full})),
        "target_sides_with_mate_union_full": str(len({target_side_key(row) for row in mate_full})),
        "target_sides_with_exact_stitch_full": str(len({target_side_key(row) for row in stitch_full})),
        "mean_source_fraction": fmt(mean(as_float(row["source_fraction"]) for row in rows)),
        "mean_extension_fraction": fmt(mean(as_float(row["extension_fraction"]) for row in rows)),
        "mean_mate_union_fraction": fmt(mean(as_float(row["mate_union_fraction"]) for row in rows)),
        "mean_exact_stitch_fraction": fmt(mean(as_float(row["exact_stitch_fraction"]) for row in rows)),
        "mean_extension_gap_reduction": fmt(mean(as_float(row["extension_gap_reduction"]) for row in rows)),
        "mean_mate_union_gap_reduction": fmt(mean(as_float(row["mate_union_gap_reduction"]) for row in rows)),
        "mean_exact_stitch_gap_reduction": fmt(mean(as_float(row["exact_stitch_gap_reduction"]) for row in rows)),
    }


def gene_key(row: dict[str, str]) -> str:
    return f"{row['dataset']}:{row['output_gene']}"


def target_side_key(row: dict[str, str]) -> str:
    return f"{gene_key(row)}:{row['transcript']}:{row['side']}"


def cached_fasta(cache: dict[tuple[str, str], dict[str, str]], kind: str, path: str) -> dict[str, str]:
    key = (kind, path)
    if key not in cache:
        cache[key] = read_fasta(Path(path))
    return cache[key]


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


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
