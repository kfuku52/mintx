#!/usr/bin/env python3
"""Summarize residual truth-gene splits from gene/isoform evaluation TSVs."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        action="append",
        required=True,
        help="split diagnostics TSV; can be passed multiple times",
    )
    parser.add_argument("--out", required=True, help="aggregate summary TSV")
    parser.add_argument("--per-split-out", help="optional residual split detail TSV")
    args = parser.parse_args()

    rows = []
    for pattern in args.input:
        paths = sorted(Path().glob(pattern)) if any(ch in pattern for ch in "*?[") else [Path(pattern)]
        for path in paths:
            rows.extend(read_split_rows(path))

    residual = [row for row in rows if row["split"] == "true"]
    summaries = summarize(residual)
    write_summary(Path(args.out), summaries)
    if args.per_split_out:
        write_per_split(Path(args.per_split_out), residual)
    return 0


def read_split_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = []
        for row in reader:
            row = dict(row)
            row["source"] = str(path)
            row["panel"] = infer_panel(path)
            row["seed"] = infer_seed(path)
            rows.append(row)
        return rows


def infer_panel(path: Path) -> str:
    for part in path.parts:
        if part.endswith(("_s3", "_s6")):
            return part
        if part in {"degraded", "uniform", "skew64", "soft_degraded"}:
            return part
    return ""


def infer_seed(path: Path) -> str:
    for part in path.parts:
        if part.startswith("seed"):
            return part.split("_", 1)[0].removeprefix("seed")
    return ""


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str | int | float]]:
    counters = {
        "all": Counter({"residual_splits": len(rows)}),
        "panel": Counter(row["panel"] for row in rows),
        "called_truth_transcripts": Counter(row["called_truth_transcripts"] for row in rows),
        "best_group_fraction": Counter(row["best_group_fraction"] for row in rows),
        "evidence_bin": Counter(evidence_bin(row) for row in rows),
        "panel_truth_gene": Counter(f"{row['panel']}:{row['truth_gene']}" for row in rows),
    }
    out = []
    for category, counter in counters.items():
        for key, count in counter.most_common():
            out.append({"category": category, "key": key, "count": count})
    return out


def evidence_bin(row: dict[str, str]) -> str:
    shared_kmers = parse_int(row.get("max_inter_group_shared_kmers", "0"))
    shared_fraction = parse_float(row.get("max_inter_group_shared_kmer_fraction", "0"))
    terminal_overlap = parse_int(row.get("max_inter_group_terminal_overlap", "0"))
    if terminal_overlap >= 8:
        return "terminal_overlap_ge8"
    if terminal_overlap >= 2:
        return "terminal_overlap_2_7"
    if shared_fraction >= 0.10:
        return "shared_kmer_fraction_ge0.10"
    if shared_kmers > 0:
        return "weak_shared_kmers"
    return "no_intergroup_sequence_evidence"


def parse_int(value: str) -> int:
    try:
        return int(float(value))
    except ValueError:
        return 0


def parse_float(value: str) -> float:
    try:
        return float(value)
    except ValueError:
        return 0.0


def write_summary(path: Path, rows: list[dict[str, str | int | float]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, ["category", "key", "count"], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_per_split(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "panel",
        "seed",
        "truth_gene",
        "truth_transcripts",
        "called_truth_transcripts",
        "output_gene_groups",
        "best_group_fraction",
        "max_inter_group_shared_kmers",
        "max_inter_group_shared_kmer_fraction",
        "max_inter_group_terminal_overlap",
        "evidence_bin",
        "source",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            row = dict(row)
            row["evidence_bin"] = evidence_bin(row)
            writer.writerow(row)


if __name__ == "__main__":
    raise SystemExit(main())
