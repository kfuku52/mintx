#!/usr/bin/env python3
"""Diagnose simulated transcripts recoverable by deleting one assembly interval."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", required=True, help="truth transcript FASTA")
    parser.add_argument("--assembly", required=True, help="assembly FASTA")
    parser.add_argument(
        "--per-transcript",
        required=True,
        help="per-transcript TSV from evaluate_sim.py",
    )
    parser.add_argument("--out", required=True, help="diagnostic TSV")
    parser.add_argument("--min-delete-bases", type=int, default=40)
    parser.add_argument("--max-delete-bases", type=int, default=360)
    args = parser.parse_args()

    truth = dict(read_fasta(Path(args.truth), split_name=True))
    assembly = read_fasta(Path(args.assembly), split_name=False)
    rows = []
    with Path(args.per_transcript).open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["full_kmer"] != "1" or row["full_interval"] == "1":
                continue
            target = truth.get(row["transcript"])
            if target is None:
                continue
            best = best_single_delete_rescue(
                target,
                assembly,
                args.min_delete_bases,
                args.max_delete_bases,
            )
            rows.append(
                {
                    "transcript": row["transcript"],
                    "length": row["length"],
                    "status": row["status"],
                    "interval_coverage": row["interval_coverage"],
                    "kmer_coverage": row["kmer_coverage"],
                    "largest_gap_bases": row["largest_gap_bases"],
                    "rescue_record": best["record"] if best else "",
                    "rescue_record_len": best["record_len"] if best else "",
                    "delete_start": best["delete_start"] if best else "",
                    "delete_end": best["delete_end"] if best else "",
                    "delete_len": best["delete_len"] if best else "",
                    "record_class": best["record_class"] if best else "",
                }
            )

    fields = [
        "transcript",
        "length",
        "status",
        "interval_coverage",
        "kmer_coverage",
        "largest_gap_bases",
        "rescue_record",
        "rescue_record_len",
        "delete_start",
        "delete_end",
        "delete_len",
        "record_class",
    ]
    with Path(args.out).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return 0


def read_fasta(path: Path, split_name: bool) -> list[tuple[str, str]]:
    records = []
    name = None
    seq: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq).upper()))
                name = line[1:].split()[0] if split_name else line[1:]
                seq = []
            elif name is not None:
                seq.append(line)
    if name is not None:
        records.append((name, "".join(seq).upper()))
    return records


def best_single_delete_rescue(
    target: str,
    assembly: list[tuple[str, str]],
    min_delete_bases: int,
    max_delete_bases: int,
) -> dict[str, object] | None:
    best = None
    for record, seq in assembly:
        candidate = single_delete_rescue(target, record, seq, min_delete_bases, max_delete_bases)
        if candidate is None:
            continue
        if best is None or rescue_rank(candidate) > rescue_rank(best):
            best = candidate
    return best


def single_delete_rescue(
    target: str,
    record: str,
    seq: str,
    min_delete_bases: int,
    max_delete_bases: int,
) -> dict[str, object] | None:
    if len(seq) <= len(target):
        return None
    delete_len = len(seq) - len(target)
    if delete_len < min_delete_bases or delete_len > max_delete_bases:
        return None
    prefix = common_prefix_len(seq, target)
    suffix = common_suffix_len(seq, target)
    lower = max(0, len(target) - suffix)
    upper = min(prefix, len(target))
    if lower > upper:
        return None
    delete_start = lower
    delete_end = delete_start + delete_len
    return {
        "record": record,
        "record_len": len(seq),
        "delete_start": delete_start,
        "delete_end": delete_end,
        "delete_len": delete_len,
        "record_class": record_class(record),
        "left_anchor": delete_start,
        "right_anchor": len(target) - delete_start,
    }


def rescue_rank(candidate: dict[str, object]) -> tuple[int, int, int]:
    return (
        min(int(candidate["left_anchor"]), int(candidate["right_anchor"])),
        int(candidate["record_len"]),
        -int(candidate["delete_len"]),
    )


def common_prefix_len(left: str, right: str) -> int:
    limit = min(len(left), len(right))
    for idx in range(limit):
        if left[idx] != right[idx]:
            return idx
    return limit


def common_suffix_len(left: str, right: str) -> int:
    limit = min(len(left), len(right))
    for idx in range(1, limit + 1):
        if left[-idx] != right[-idx]:
            return idx - 1
    return limit


def record_class(header: str) -> str:
    names = []
    for marker, name in [
        ("delete_patch:", "delete"),
        ("graph_delete:", "graph"),
        ("internal_merge:", "imerge"),
        ("prefix_graft:", "prefix"),
        ("bubble_merge:", "bubble"),
    ]:
        if marker in header:
            names.append(name)
    return "+".join(names) or "plain"


if __name__ == "__main__":
    raise SystemExit(main())
