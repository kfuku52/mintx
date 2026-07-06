#!/usr/bin/env python3
"""Extract mate-read sequence candidates from terminal pair-window support."""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path


CANDIDATE_FIELDS = [
    "candidate_id",
    "label",
    "gene_id",
    "transcripts",
    "guard_roles",
    "target_statuses",
    "status",
    "terminal_sides",
    "boundary_kmers",
    "source_pair_window_rows",
    "source_pair_window_count",
    "source_pair_count",
    "mate_sequence_bases",
    "mate_sequence",
    "mate_read_names",
    "selection_reason",
]

SUMMARY_FIELDS = [
    "label",
    "input_rows",
    "eligible_pair_window_rows",
    "selected_pair_window_rows",
    "rejected_no_safe_groups",
    "candidate_rows",
    "full_status_candidate_rows",
    "safe_candidate_rows",
    "regression_review_candidate_rows",
    "calibration_candidate_rows",
    "left_candidate_rows",
    "right_candidate_rows",
    "source_pair_count",
    "min_pair_support",
    "min_safe_rows",
    "top_candidate_id",
    "top_gene",
    "top_transcripts",
    "top_mate_sequence_bases",
    "terminal_pair_windows",
    "left_reads",
    "right_reads",
    "out",
    "fasta_out",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--terminal-pair-windows", required=True, type=Path)
    parser.add_argument("--label", help="only use rows with this label")
    parser.add_argument("--side", choices=["left", "right", "both"], default="both")
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--min-pair-support", type=int, default=1)
    parser.add_argument("--min-safe-rows", type=int, default=1)
    parser.add_argument("--min-mate-bases", type=int, default=25)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--fasta-out", type=Path)
    args = parser.parse_args()

    if args.min_pair_support <= 0:
        parser.error("--min-pair-support must be positive")
    if args.min_safe_rows < 0:
        parser.error("--min-safe-rows must be non-negative")
    if args.min_mate_bases <= 0:
        parser.error("--min-mate-bases must be positive")

    rows = [
        row
        for row in read_tsv(args.terminal_pair_windows)
        if row.get("status") == "terminal_pair_window_candidate"
        and parse_int(row.get("pair_support", "0")) >= args.min_pair_support
        and (not args.label or row.get("label", "") == args.label)
        and (args.side == "both" or row.get("terminal_side", "") == args.side)
    ]
    groups = grouped_pair_window_rows(rows)
    selected_groups = {
        key: group
        for key, group in groups.items()
        if count_role(group, "safe") >= args.min_safe_rows
    }
    left_reads = read_fastq(args.left)
    right_reads = read_fastq(args.right)
    candidates = collect_mate_candidates(selected_groups, left_reads, right_reads, args)
    candidates.sort(key=candidate_sort_key)
    for index, row in enumerate(candidates, start=1):
        row["candidate_id"] = f"partial_terminal_mate_sequence_{index}"

    write_tsv(args.out, candidates, CANDIDATE_FIELDS)
    if args.fasta_out:
        write_fasta(args.fasta_out, candidates)
    write_tsv(
        args.summary_out,
        [summary_row(rows, groups, selected_groups, candidates, args)],
        SUMMARY_FIELDS,
    )
    return 0


def grouped_pair_window_rows(rows: list[dict[str, str]]) -> dict[tuple[str, str, str, str], list[dict[str, str]]]:
    groups: dict[tuple[str, str, str, str], list[dict[str, str]]] = {}
    for row in rows:
        key = (
            row.get("label", ""),
            row.get("gene_id", ""),
            row.get("terminal_side", ""),
            row.get("boundary_kmer", ""),
        )
        groups.setdefault(key, []).append(row)
    return groups


def collect_mate_candidates(
    groups: dict[tuple[str, str, str, str], list[dict[str, str]]],
    left_reads: list[tuple[str, str]],
    right_reads: list[tuple[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    by_sequence: dict[str, dict[str, object]] = {}
    read_pairs = list(zip(left_reads, right_reads))
    for (_label, _gene, _side, boundary_kmer), group in groups.items():
        if not boundary_kmer:
            continue
        for pair_id, ((left_name, left_seq), (right_name, right_seq)) in enumerate(read_pairs):
            reads = [(left_name, left_seq), (right_name, right_seq)]
            anchor_read_indexes = {
                index
                for index, (_name, seq) in enumerate(reads)
                if contains_oriented(seq, boundary_kmer)
            }
            if not anchor_read_indexes:
                continue
            for index, (read_name, seq) in enumerate(reads):
                if index in anchor_read_indexes or len(seq) < args.min_mate_bases:
                    continue
                item = by_sequence.setdefault(
                    seq,
                    {
                        "sequence": seq,
                        "read_names": set(),
                        "pair_ids": set(),
                        "rows": [],
                    },
                )
                item["read_names"].add(read_name)
                item["pair_ids"].add(pair_id)
                item["rows"].extend(group)
    return [candidate_row(item, args) for item in by_sequence.values()]


def candidate_row(item: dict[str, object], args: argparse.Namespace) -> dict[str, str]:
    rows = item["rows"]
    sequence = item["sequence"]
    read_names = item["read_names"]
    pair_ids = item["pair_ids"]
    return {
        "candidate_id": "",
        "label": join_ordered(row.get("label", "") for row in rows),
        "gene_id": join_ordered(row.get("gene_id", "") for row in rows),
        "transcripts": join_ordered(row.get("transcript", "") for row in rows),
        "guard_roles": join_ordered(
            role
            for row in rows
            for role in row.get("guard_roles", "").split(";")
            if role
        ),
        "target_statuses": join_ordered(row.get("target_status", "") for row in rows),
        "status": "mate_sequence_candidate",
        "terminal_sides": join_ordered(row.get("terminal_side", "") for row in rows),
        "boundary_kmers": join_ordered(row.get("boundary_kmer", "") for row in rows),
        "source_pair_window_rows": join_ordered(row.get("row_id", "") for row in rows),
        "source_pair_window_count": str(len({row.get("row_id", "") for row in rows})),
        "source_pair_count": str(len(pair_ids)),
        "mate_sequence_bases": str(len(sequence)),
        "mate_sequence": sequence,
        "mate_read_names": join_ordered(sorted(read_names)),
        "selection_reason": (
            f"mate_read_from_pair_with_terminal_anchor;"
            f"pair_support>={args.min_pair_support};"
            f"safe_rows>={args.min_safe_rows}"
        ),
    }


def summary_row(
    rows: list[dict[str, str]],
    groups: dict[tuple[str, str, str, str], list[dict[str, str]]],
    selected_groups: dict[tuple[str, str, str, str], list[dict[str, str]]],
    candidates: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    top = candidates[0] if candidates else {}
    rejected_no_safe = len(groups) - len(selected_groups)
    return {
        "label": args.label or join_ordered(row.get("label", "") for row in rows),
        "input_rows": str(len(rows)),
        "eligible_pair_window_rows": str(len(rows)),
        "selected_pair_window_rows": str(sum(len(group) for group in selected_groups.values())),
        "rejected_no_safe_groups": str(rejected_no_safe),
        "candidate_rows": str(len(candidates)),
        "full_status_candidate_rows": str(
            sum("full" in row.get("target_statuses", "").split(";") for row in candidates)
        ),
        "safe_candidate_rows": str(count_selected_role(candidates, "safe")),
        "regression_review_candidate_rows": str(
            count_selected_role(candidates, "regression_review")
        ),
        "calibration_candidate_rows": str(count_selected_role(candidates, "calibration")),
        "left_candidate_rows": str(sum("left" in row.get("terminal_sides", "").split(";") for row in candidates)),
        "right_candidate_rows": str(sum("right" in row.get("terminal_sides", "").split(";") for row in candidates)),
        "source_pair_count": str(
            sum(parse_int(row.get("source_pair_count", "0")) for row in candidates)
        ),
        "min_pair_support": str(args.min_pair_support),
        "min_safe_rows": str(args.min_safe_rows),
        "top_candidate_id": top.get("candidate_id", ""),
        "top_gene": top.get("gene_id", ""),
        "top_transcripts": top.get("transcripts", ""),
        "top_mate_sequence_bases": top.get("mate_sequence_bases", ""),
        "terminal_pair_windows": str(args.terminal_pair_windows),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "out": str(args.out),
        "fasta_out": str(args.fasta_out or ""),
    }


def candidate_sort_key(row: dict[str, str]) -> tuple[int, int, int, str]:
    return (
        -parse_int(row.get("source_pair_count", "0")),
        -parse_int(row.get("source_pair_window_count", "0")),
        -parse_int(row.get("mate_sequence_bases", "0")),
        row.get("mate_sequence", ""),
    )


def contains_oriented(seq: str, kmer: str) -> bool:
    seq = seq.upper()
    return kmer in seq or kmer in reverse_complement(seq)


def count_role(rows: list[dict[str, str]], role: str) -> int:
    return sum(role in row.get("guard_roles", "").split(";") for row in rows)


def count_selected_role(rows: list[dict[str, str]], role: str) -> int:
    return sum(role in row.get("guard_roles", "").split(";") for row in rows)


def join_ordered(values) -> str:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        if value and value not in seen:
            seen.add(value)
            out.append(value)
    return ";".join(out)


def read_fastq(path: Path) -> list[tuple[str, str]]:
    with open_text_maybe_gzip(path) as handle:
        reads: list[tuple[str, str]] = []
        while True:
            name = handle.readline()
            if not name:
                return reads
            seq = handle.readline().strip().upper()
            plus = handle.readline()
            qual = handle.readline()
            if not seq or not plus or not qual:
                raise ValueError("truncated FASTQ record")
            reads.append((name[1:].strip().split()[0], seq))


def open_text_maybe_gzip(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def reverse_complement(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def write_fasta(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for row in rows:
            seq = row.get("mate_sequence", "")
            if not seq:
                continue
            header = (
                f"{row['candidate_id']} len={len(seq)}"
                f" partial_terminal_mate_sequence=true"
                f" label={row.get('label', '')}"
                f" gene_id={row.get('gene_id', '')}"
                f" transcripts={row.get('transcripts', '')}"
                f" target_statuses={row.get('target_statuses', '')}"
                f" terminal_sides={row.get('terminal_sides', '')}"
                f" source_pair_window_rows={row.get('source_pair_window_rows', '')}"
            )
            handle.write(f">{header}\n")
            for offset in range(0, len(seq), 80):
                handle.write(seq[offset : offset + 80] + "\n")


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except ValueError:
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
