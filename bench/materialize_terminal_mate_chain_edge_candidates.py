#!/usr/bin/env python3
"""Materialize bounded edge-ready terminal mate-chain candidates."""

from __future__ import annotations

import argparse
import csv
import hashlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


DETAIL_FIELDS = [
    "materialized_id",
    "candidate_id",
    "dataset",
    "case",
    "output_gene",
    "transcript",
    "side",
    "source_record",
    "mate_record",
    "source_path_relation",
    "gap_kmers",
    "edge_distance",
    "junction_span_bases",
    "terminal_extension_bases",
    "mate_edge_segment_bases",
    "source_bases",
    "mate_bases",
    "materialized_bases",
    "source_fraction",
    "materialized_fraction",
    "source_missing_kmers",
    "materialized_missing_kmers",
    "gap_reduction",
    "converts_full",
    "sequence_md5",
    "status",
]

SUMMARY_FIELDS = [
    "group",
    "input_rows",
    "materialized_rows",
    "target_sides",
    "target_genes",
    "gap_reducing_rows",
    "full_rows",
    "target_sides_with_gap_reduction",
    "target_sides_with_full",
    "genes_with_gap_reduction",
    "genes_with_full",
    "mean_source_fraction",
    "mean_materialized_fraction",
    "mean_gap_reduction",
    "max_gap_reduction",
    "mean_materialized_bases",
    "fasta_records",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-summary", required=True, type=Path)
    parser.add_argument("--worklist", required=True, type=Path)
    parser.add_argument("--junction-bounds", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--full-threshold", type=float, default=0.95)
    parser.add_argument("--edge-ready-only", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--max-junction-span-bases", type=int, default=80)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    if not 0.0 <= args.full_threshold <= 1.0:
        parser.error("--full-threshold must be between 0 and 1")
    if args.max_junction_span_bases < 0:
        parser.error("--max-junction-span-bases must be non-negative")

    cases = {row["case"]: row for row in read_tsv(args.case_summary)}
    worklist = {row["candidate_id"]: row for row in read_tsv(args.worklist)}
    fasta_cache: dict[tuple[str, str], dict[str, str]] = {}
    rows = []
    seqs: dict[str, str] = {}
    for row in read_tsv(args.junction_bounds):
        out_row, seq = materialize_row(
            row,
            worklist.get(row["candidate_id"], {}),
            cases[row["case"]],
            fasta_cache,
            args,
        )
        rows.append(out_row)
        if seq:
            seqs[out_row["materialized_id"]] = seq

    rows.sort(key=sort_key)
    for idx, row in enumerate(rows, start=1):
        if row["status"] == "materialized":
            old_id = row["materialized_id"]
            new_id = f"terminal_mate_edge_candidate_{idx}"
            row["materialized_id"] = new_id
            seqs[new_id] = seqs.pop(old_id)

    write_tsv(args.out, rows, DETAIL_FIELDS)
    write_tsv(args.summary_out, summarize(rows, seqs), SUMMARY_FIELDS)
    if args.fasta_out:
        write_fasta(args.fasta_out, rows, seqs)
    print(args.out)
    print(args.summary_out)
    if args.fasta_out:
        print(args.fasta_out)
    return 0


def materialize_row(
    row: dict[str, str],
    worklist_row: dict[str, str],
    case: dict[str, str],
    fasta_cache: dict[tuple[str, str], dict[str, str]],
    args: argparse.Namespace,
) -> tuple[dict[str, str], str]:
    if args.edge_ready_only and row.get("edge_ready") != "1":
        return empty_row(row, "not_edge_ready"), ""
    if as_int(row.get("junction_span_bases", "0")) > args.max_junction_span_bases:
        return empty_row(row, "junction_span_too_large"), ""

    assembly = cached_fasta(fasta_cache, "assembly", case["assembly"])
    truth = cached_fasta(fasta_cache, "truth", case["truth"])
    source_seq = assembly.get(row["source_record"], "")
    mate_seq = assembly.get(row["mate_record"], "")
    transcript_seq = truth.get(row["transcript"], "")
    if not source_seq or not mate_seq or not transcript_seq:
        return empty_row(row, "missing_sequence"), ""

    edge_distance = as_int(row.get("best_edge_distance", "0"))
    extension = worklist_row.get("extension_sequence", "").upper()
    mate_edge = mate_edge_segment(mate_seq, row.get("side", ""), edge_distance)
    if not mate_edge:
        return empty_row(row, "empty_mate_edge"), ""
    seq = materialized_sequence(source_seq, extension, mate_edge, row.get("side", ""))

    target_kmers = kmers(transcript_seq, args.k)
    source_cov = coverage(target_kmers, kmers(source_seq, args.k))
    mat_cov = coverage(target_kmers, kmers(seq, args.k))
    gap_reduction = source_cov.missing - mat_cov.missing
    materialized_id = stable_id(row)
    return (
        {
            "materialized_id": materialized_id,
            "candidate_id": row.get("candidate_id", ""),
            "dataset": row.get("dataset", ""),
            "case": row.get("case", ""),
            "output_gene": row.get("output_gene", ""),
            "transcript": row.get("transcript", ""),
            "side": row.get("side", ""),
            "source_record": row.get("source_record", ""),
            "mate_record": row.get("mate_record", ""),
            "source_path_relation": row.get("source_path_relation", ""),
            "gap_kmers": row.get("gap_kmers", ""),
            "edge_distance": str(edge_distance),
            "junction_span_bases": row.get("junction_span_bases", ""),
            "terminal_extension_bases": str(len(extension)),
            "mate_edge_segment_bases": str(len(mate_edge)),
            "source_bases": str(len(source_seq)),
            "mate_bases": str(len(mate_seq)),
            "materialized_bases": str(len(seq)),
            "source_fraction": fmt(source_cov.fraction),
            "materialized_fraction": fmt(mat_cov.fraction),
            "source_missing_kmers": str(source_cov.missing),
            "materialized_missing_kmers": str(mat_cov.missing),
            "gap_reduction": str(gap_reduction),
            "converts_full": bool_text(mat_cov.fraction >= args.full_threshold),
            "sequence_md5": hashlib.md5(seq.encode("ascii")).hexdigest(),
            "status": "materialized",
        },
        seq,
    )


def mate_edge_segment(mate_seq: str, side: str, edge_distance: int) -> str:
    if side == "right":
        return mate_seq[edge_distance:]
    if side == "left":
        keep = len(mate_seq) - edge_distance
        return mate_seq[:keep] if keep > 0 else ""
    return ""


def materialized_sequence(source_seq: str, extension: str, mate_edge: str, side: str) -> str:
    if side == "left":
        return compact_suffix_prefix(mate_edge, extension + source_seq)
    return compact_suffix_prefix(source_seq + extension, mate_edge)


def compact_suffix_prefix(left: str, right: str) -> str:
    overlap = suffix_prefix_overlap(left, right)
    return left + right[overlap:]


def suffix_prefix_overlap(left: str, right: str) -> int:
    for overlap in range(min(len(left), len(right)), 0, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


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
        "source_path_relation",
        "gap_kmers",
        "junction_span_bases",
    ]:
        out[field] = row.get(field, "")
    out["edge_distance"] = row.get("best_edge_distance", "")
    out["status"] = status
    return out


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


def summarize(rows: list[dict[str, str]], seqs: dict[str, str]) -> list[dict[str, str]]:
    materialized = [row for row in rows if row["status"] == "materialized"]
    groups = [("all", materialized)]
    for side in ["left", "right"]:
        groups.append((f"side={side}", [row for row in materialized if row["side"] == side]))
    return [summarize_group(name, group, seqs) for name, group in groups]


def summarize_group(name: str, rows: list[dict[str, str]], seqs: dict[str, str]) -> dict[str, str]:
    reducing = [row for row in rows if as_int(row["gap_reduction"]) > 0]
    full = [row for row in rows if row["converts_full"] == "1"]
    return {
        "group": name,
        "input_rows": str(len(rows)),
        "materialized_rows": str(len(rows)),
        "target_sides": str(len({target_side_key(row) for row in rows})),
        "target_genes": str(len({gene_key(row) for row in rows})),
        "gap_reducing_rows": str(len(reducing)),
        "full_rows": str(len(full)),
        "target_sides_with_gap_reduction": str(len({target_side_key(row) for row in reducing})),
        "target_sides_with_full": str(len({target_side_key(row) for row in full})),
        "genes_with_gap_reduction": str(len({gene_key(row) for row in reducing})),
        "genes_with_full": str(len({gene_key(row) for row in full})),
        "mean_source_fraction": fmt(mean(as_float(row["source_fraction"]) for row in rows)),
        "mean_materialized_fraction": fmt(mean(as_float(row["materialized_fraction"]) for row in rows)),
        "mean_gap_reduction": fmt(mean(as_int(row["gap_reduction"]) for row in rows)),
        "max_gap_reduction": str(max((as_int(row["gap_reduction"]) for row in rows), default=0)),
        "mean_materialized_bases": fmt(mean(as_int(row["materialized_bases"]) for row in rows)),
        "fasta_records": str(sum(1 for row in rows if row["materialized_id"] in seqs)),
    }


def sort_key(row: dict[str, str]) -> tuple[int, int, float, str]:
    return (
        0 if row["status"] == "materialized" else 1,
        -as_int(row.get("gap_reduction", "0")),
        -as_float(row.get("materialized_fraction", "0")),
        row.get("candidate_id", ""),
    )


def stable_id(row: dict[str, str]) -> str:
    raw = "|".join(
        row.get(field, "")
        for field in ["candidate_id", "dataset", "output_gene", "transcript", "side"]
    )
    return "terminal_mate_edge_candidate_" + hashlib.md5(raw.encode("utf-8")).hexdigest()[:12]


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


def write_fasta(path: Path, rows: list[dict[str, str]], seqs: dict[str, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for row in rows:
            seq = seqs.get(row["materialized_id"])
            if not seq:
                continue
            header = (
                f"{row['materialized_id']} candidate_id={row['candidate_id']}"
                f" gene={row['output_gene']} transcript={row['transcript']}"
                f" side={row['side']} gap_reduction={row['gap_reduction']}"
                f" materialized_fraction={row['materialized_fraction']}"
            )
            handle.write(f">{header}\n")
            for offset in range(0, len(seq), 80):
                handle.write(seq[offset : offset + 80] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
