#!/usr/bin/env python3
"""Materialize support-gated terminal carrier interval candidates."""

from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path


DETAIL_FIELDS = [
    "materialized_id",
    "target_id",
    "dataset",
    "case",
    "output_gene",
    "transcript",
    "best_source_id",
    "carrier_record",
    "carrier_interval_start",
    "carrier_interval_end",
    "interval_bases",
    "source_bases",
    "materialized_bases",
    "source_fraction",
    "materialized_fraction",
    "source_missing_kmers",
    "materialized_missing_kmers",
    "gap_reduction",
    "converts_full",
    "fully_read_supported",
    "has_pair_link",
    "source_to_carrier_pair_reads",
    "sequence_md5",
    "status",
]

SUMMARY_FIELDS = [
    "group",
    "input_rows",
    "materialized_rows",
    "gap_reducing_rows",
    "full_rows",
    "targets_with_gap_reduction",
    "targets_with_full",
    "mean_source_fraction",
    "mean_materialized_fraction",
    "mean_gap_reduction",
    "max_gap_reduction",
    "mean_interval_bases",
    "fasta_records",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-summary", required=True, type=Path)
    parser.add_argument("--edge-candidates", required=True, type=Path)
    parser.add_argument("--edge-fasta", required=True, type=Path)
    parser.add_argument("--pair-combinations", required=True, type=Path)
    parser.add_argument("--carrier-intervals", required=True, type=Path)
    parser.add_argument("--carrier-read-support", required=True, type=Path)
    parser.add_argument("--carrier-mate-links", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--full-threshold", type=float, default=0.95)
    parser.add_argument("--spacer-bases", type=int, default=100)
    parser.add_argument("--require-read-support", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--require-mate-link", action=argparse.BooleanOptionalAction, default=True)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    if not 0.0 <= args.full_threshold <= 1.0:
        parser.error("--full-threshold must be between 0 and 1")
    if args.spacer_bases < args.k:
        parser.error("--spacer-bases must be at least k to prevent cross-boundary k-mers")

    cases = {row["case"]: row for row in read_tsv(args.case_summary)}
    edge_rows = [row for row in read_tsv(args.edge_candidates) if row.get("status") == "materialized"]
    edge_seqs = read_fasta(args.edge_fasta)
    pair_rows = [row for row in read_tsv(args.pair_combinations) if row.get("status") == "ok"]
    source_seqs = best_source_sequences(edge_rows, edge_seqs, pair_rows, args.spacer_bases)
    read_support = {row["target_id"]: row for row in read_tsv(args.carrier_read_support)}
    mate_links = {row["target_id"]: row for row in read_tsv(args.carrier_mate_links)}

    fasta_cache: dict[tuple[str, str], dict[str, str]] = {}
    rows: list[dict[str, str]] = []
    seqs: dict[str, str] = {}
    for row in read_tsv(args.carrier_intervals):
        if row.get("status") != "ok":
            continue
        out_row, seq = materialize_row(
            row,
            read_support.get(row["target_id"], {}),
            mate_links.get(row["target_id"], {}),
            source_seqs,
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
            new_id = f"terminal_carrier_interval_candidate_{idx}"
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


def best_source_sequences(
    edge_rows: list[dict[str, str]],
    edge_seqs: dict[str, str],
    pair_rows: list[dict[str, str]],
    spacer_bases: int,
) -> dict[str, str]:
    seqs: dict[str, str] = {}
    for row in edge_rows:
        if row["materialized_id"] in edge_seqs:
            seqs[row["materialized_id"]] = edge_seqs[row["materialized_id"]]
    spacer = "N" * spacer_bases
    for row in pair_rows:
        left = edge_seqs.get(row.get("left_materialized_id", ""))
        right = edge_seqs.get(row.get("right_materialized_id", ""))
        if left and right:
            seqs[row["pair_id"]] = left + spacer + right
    return seqs


def materialize_row(
    row: dict[str, str],
    read_support: dict[str, str],
    mate_link: dict[str, str],
    source_seqs: dict[str, str],
    case: dict[str, str],
    fasta_cache: dict[tuple[str, str], dict[str, str]],
    args: argparse.Namespace,
) -> tuple[dict[str, str], str]:
    if args.require_read_support and read_support.get("fully_read_supported") != "1":
        return empty_row(row, read_support, mate_link, "read_support_filtered"), ""
    if args.require_mate_link and mate_link.get("has_pair_link") != "1":
        return empty_row(row, read_support, mate_link, "mate_link_filtered"), ""

    source_seq = source_seqs.get(row["best_source_id"], "")
    assembly = cached_fasta(fasta_cache, "assembly", case["assembly"])
    truth = cached_fasta(fasta_cache, "truth", case["truth"])
    carrier_seq = assembly.get(row["carrier_record"], "")
    transcript_seq = truth.get(row["transcript"], "")
    start = as_int(row["largest_interval_start"])
    end = as_int(row["largest_interval_end"])
    if not source_seq or not carrier_seq or not transcript_seq or end < start or start < 0 or end >= len(carrier_seq):
        return empty_row(row, read_support, mate_link, "missing_sequence"), ""

    interval = carrier_seq[start : end + 1].upper()
    seq = source_seq + ("N" * args.spacer_bases) + interval
    target_kmers = kmers(transcript_seq, args.k)
    source_cov = coverage(target_kmers, kmers(source_seq, args.k))
    materialized_cov = coverage(target_kmers, kmers(seq, args.k))
    gap_reduction = source_cov.missing - materialized_cov.missing
    materialized_id = stable_id(row)
    return (
        {
            "materialized_id": materialized_id,
            "target_id": row.get("target_id", ""),
            "dataset": row.get("dataset", ""),
            "case": row.get("case", ""),
            "output_gene": row.get("output_gene", ""),
            "transcript": row.get("transcript", ""),
            "best_source_id": row.get("best_source_id", ""),
            "carrier_record": row.get("carrier_record", ""),
            "carrier_interval_start": str(start),
            "carrier_interval_end": str(end),
            "interval_bases": str(len(interval)),
            "source_bases": str(len(source_seq)),
            "materialized_bases": str(len(seq)),
            "source_fraction": fmt(source_cov.fraction),
            "materialized_fraction": fmt(materialized_cov.fraction),
            "source_missing_kmers": str(source_cov.missing),
            "materialized_missing_kmers": str(materialized_cov.missing),
            "gap_reduction": str(gap_reduction),
            "converts_full": bool_text(materialized_cov.fraction >= args.full_threshold),
            "fully_read_supported": read_support.get("fully_read_supported", "0"),
            "has_pair_link": mate_link.get("has_pair_link", "0"),
            "source_to_carrier_pair_reads": mate_link.get("source_to_carrier_pair_reads", "0"),
            "sequence_md5": hashlib.md5(seq.encode("ascii")).hexdigest(),
            "status": "materialized",
        },
        seq,
    )


def empty_row(
    row: dict[str, str],
    read_support: dict[str, str],
    mate_link: dict[str, str],
    status: str,
) -> dict[str, str]:
    out = {field: "" for field in DETAIL_FIELDS}
    for field in [
        "target_id",
        "dataset",
        "case",
        "output_gene",
        "transcript",
        "best_source_id",
        "carrier_record",
        "largest_interval_start",
        "largest_interval_end",
    ]:
        if field in row:
            out["carrier_interval_start" if field == "largest_interval_start" else "carrier_interval_end" if field == "largest_interval_end" else field] = row.get(field, "")
    out["fully_read_supported"] = read_support.get("fully_read_supported", "0")
    out["has_pair_link"] = mate_link.get("has_pair_link", "0")
    out["source_to_carrier_pair_reads"] = mate_link.get("source_to_carrier_pair_reads", "0")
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
    out = set()
    for idx in range(0, len(seq) - k + 1):
        kmer = seq[idx : idx + k]
        if set(kmer) <= {"A", "C", "G", "T"}:
            out.add(kmer)
    return out


def summarize(rows: list[dict[str, str]], seqs: dict[str, str]) -> list[dict[str, str]]:
    return [summarize_group("all", rows, seqs)]


def summarize_group(name: str, rows: list[dict[str, str]], seqs: dict[str, str]) -> dict[str, str]:
    materialized = [row for row in rows if row["status"] == "materialized"]
    reducing = [row for row in materialized if as_int(row["gap_reduction"]) > 0]
    full = [row for row in materialized if row["converts_full"] == "1"]
    return {
        "group": name,
        "input_rows": str(len(rows)),
        "materialized_rows": str(len(materialized)),
        "gap_reducing_rows": str(len(reducing)),
        "full_rows": str(len(full)),
        "targets_with_gap_reduction": str(len({row["target_id"] for row in reducing})),
        "targets_with_full": str(len({row["target_id"] for row in full})),
        "mean_source_fraction": fmt(mean(as_float(row["source_fraction"]) for row in materialized)),
        "mean_materialized_fraction": fmt(mean(as_float(row["materialized_fraction"]) for row in materialized)),
        "mean_gap_reduction": fmt(mean(as_int(row["gap_reduction"]) for row in materialized)),
        "max_gap_reduction": str(max((as_int(row["gap_reduction"]) for row in materialized), default=0)),
        "mean_interval_bases": fmt(mean(as_int(row["interval_bases"]) for row in materialized)),
        "fasta_records": str(sum(1 for row in materialized if row["materialized_id"] in seqs)),
    }


def sort_key(row: dict[str, str]) -> tuple[int, int, float, str]:
    return (
        0 if row["status"] == "materialized" else 1,
        -as_int(row.get("gap_reduction", "0")),
        -as_float(row.get("materialized_fraction", "0")),
        row.get("target_id", ""),
    )


def stable_id(row: dict[str, str]) -> str:
    raw = "|".join(
        row.get(field, "")
        for field in ["target_id", "best_source_id", "carrier_record", "largest_interval_start", "largest_interval_end"]
    )
    return "terminal_carrier_interval_candidate_" + hashlib.md5(raw.encode("utf-8")).hexdigest()[:12]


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
                f"{row['materialized_id']} target_id={row['target_id']}"
                f" best_source_id={row['best_source_id']}"
                f" carrier_record={row['carrier_record']}"
                f" gap_reduction={row['gap_reduction']}"
                f" materialized_fraction={row['materialized_fraction']}"
            )
            handle.write(f">{header}\n")
            for offset in range(0, len(seq), 80):
                handle.write(seq[offset : offset + 80] + "\n")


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
