#!/usr/bin/env python3
"""Compare MinTx component selector output with a read-density oracle.

The input density TSV is produced by diagnose_component_read_remap.py. This
helper reuses those Bowtie2 primary-alignment counts, optionally re-annotates
current selector membership from a selected FASTA, and reports which records
the read-density oracle would swap in or out under one or more base budgets.
"""

from __future__ import annotations

import argparse
import csv
import re
from dataclasses import dataclass
from pathlib import Path


METRIC_RE = re.compile(r"(\w+)=([^ ]+)")
BASE_BITS = {
    ord("A"): 0,
    ord("C"): 1,
    ord("G"): 2,
    ord("T"): 3,
}


@dataclass(frozen=True)
class FastaRecord:
    name: str
    seq: str


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--density-tsv", required=True)
    parser.add_argument(
        "--assembly",
        help="candidate FASTA; required when --selected should be matched by sequence",
    )
    parser.add_argument("--selected", help="current selector FASTA")
    parser.add_argument("--budget", type=int, action="append", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--top", type=int, default=80)
    parser.add_argument("-k", "--kmer", type=int, default=25)
    args = parser.parse_args()

    rows = read_density_rows(Path(args.density_tsv))
    sequence_by_name = {}
    selected_sequences = set()
    if args.assembly:
        sequence_by_name = {record.name: record.seq for record in read_fasta(Path(args.assembly))}
    if args.selected:
        if not sequence_by_name:
            raise SystemExit("--selected requires --assembly for sequence matching")
        selected_sequences = {record.seq for record in read_fasta(Path(args.selected))}
        for row in rows:
            row["current_selected"] = str(
                sequence_by_name.get(row["name"], "") in selected_sequences
            ).lower()
    else:
        for row in rows:
            row["current_selected"] = row.get("selected_sequence", "false").lower()
    selected_kmers = set()
    if sequence_by_name and selected_sequences:
        for seq in selected_sequences:
            selected_kmers.update(canonical_kmers(seq, args.kmer))

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    summary_rows = []
    all_gap_rows = []
    for budget in args.budget:
        oracle_names = select_oracle_names(rows, budget)
        current_names = {row["name"] for row in rows if is_true(row["current_selected"])}
        summary_rows.extend(summarize_budget(rows, budget, oracle_names, current_names))
        all_gap_rows.extend(
            label_gap_rows(
                rows,
                budget,
                oracle_names,
                current_names,
                sequence_by_name,
                selected_kmers,
                args.kmer,
            )
        )

    write_summary(outdir / "summary.tsv", summary_rows)
    write_gap_rows(outdir / "selector_gap_records.tsv", all_gap_rows, args.top)
    return 0


def read_density_rows(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_fasta(path: Path) -> list[FastaRecord]:
    records = []
    name = ""
    chunks = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records.append(FastaRecord(name, "".join(chunks).upper()))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name:
        records.append(FastaRecord(name, "".join(chunks).upper()))
    return records


def select_oracle_names(rows: list[dict[str, str]], budget: int) -> set[str]:
    ranked = sorted(
        rows,
        key=lambda row: (
            as_float(row, "score_with_penalty"),
            as_int(row, "primary_alignments"),
            as_int(row, "length"),
        ),
        reverse=True,
    )
    selected = set()
    bases = 0
    for row in ranked:
        length = as_int(row, "length")
        if bases + length > budget:
            continue
        selected.add(row["name"])
        bases += length
    return selected


def summarize_budget(
    rows: list[dict[str, str]],
    budget: int,
    oracle_names: set[str],
    current_names: set[str],
) -> list[dict[str, str]]:
    row_by_name = {row["name"]: row for row in rows}
    categories = [
        ("oracle_selected", oracle_names),
        ("current_selected", current_names),
        ("shared", oracle_names & current_names),
        ("oracle_only", oracle_names - current_names),
        ("current_only", current_names - oracle_names),
    ]
    return [
        summarize_names(rows, row_by_name, budget, label, names) for label, names in categories
    ]


def summarize_names(
    rows: list[dict[str, str]],
    row_by_name: dict[str, dict[str, str]],
    budget: int,
    label: str,
    names: set[str],
) -> dict[str, str]:
    selected = [row_by_name[name] for name in names]
    bases = sum(as_int(row, "length") for row in selected)
    alignments = sum(as_int(row, "primary_alignments") for row in selected)
    singleton = sum(1 for row in selected if header_int(row, "unitigs") == 1)
    bridged = sum(1 for row in selected if header_int(row, "unitigs") > 1 or header_int(row, "parts") > 1)
    graph_fill = sum(1 for row in selected if header_int(row, "graph_fill_edges") > 0)
    low_bridge = sum(
        1
        for row in selected
        if header_int(row, "bridge_edges") > 0 and header_int(row, "min_bridge_support") <= 1
    )
    return {
        "budget": str(budget),
        "category": label,
        "records": str(len(selected)),
        "bases": str(bases),
        "primary_alignments": str(alignments),
        "alignments_per_kbase": f"{(alignments * 1000 / bases) if bases else 0.0:.6f}",
        "mean_length": f"{(bases / len(selected)) if selected else 0.0:.3f}",
        "singleton_records": str(singleton),
        "bridged_records": str(bridged),
        "graph_fill_records": str(graph_fill),
        "low_bridge_records": str(low_bridge),
        "candidate_records": str(len(rows)),
    }


def label_gap_rows(
    rows: list[dict[str, str]],
    budget: int,
    oracle_names: set[str],
    current_names: set[str],
    sequence_by_name: dict[str, str],
    selected_kmers: set[int],
    k: int,
) -> list[dict[str, str]]:
    gap_rows = []
    for row in rows:
        in_oracle = row["name"] in oracle_names
        in_current = row["name"] in current_names
        if in_oracle == in_current:
            continue
        metrics = parse_header_metrics(row.get("header", ""))
        kmers = canonical_kmers(sequence_by_name.get(row["name"], ""), k)
        novel_kmers = len(kmers - selected_kmers) if selected_kmers else 0
        gap_rows.append(
            {
                "budget": str(budget),
                "gap_class": "oracle_only" if in_oracle else "current_only",
                "oracle_rank": "",
                "name": row["name"],
                "rank": row.get("rank", ""),
                "length": row.get("length", ""),
                "primary_alignments": row.get("primary_alignments", ""),
                "alignments_per_kbase": row.get("alignments_per_kbase", ""),
                "score_with_penalty": row.get("score_with_penalty", ""),
                "kmers": str(len(kmers)),
                "novel_kmers_vs_current": str(novel_kmers),
                "novel_fraction_vs_current": f"{(novel_kmers / len(kmers)) if kmers else 0.0:.6f}",
                "unitigs": metrics.get("unitigs", ""),
                "parts": metrics.get("parts", ""),
                "bridge_edges": metrics.get("bridge_edges", ""),
                "graph_fill_edges": metrics.get("graph_fill_edges", ""),
                "min_bridge_support": metrics.get("min_bridge_support", ""),
                "bridge_support_sum": metrics.get("bridge_support_sum", ""),
                "mean_cov": metrics.get("mean_cov", ""),
                "path": metrics.get("path", ""),
            }
        )
    oracle_rank = {
        row["name"]: rank
        for rank, row in enumerate(
            sorted(
                rows,
                key=lambda item: (
                    as_float(item, "score_with_penalty"),
                    as_int(item, "primary_alignments"),
                    as_int(item, "length"),
                ),
                reverse=True,
            ),
            start=1,
        )
    }
    for row in gap_rows:
        row["oracle_rank"] = str(oracle_rank.get(row["name"], ""))
    return sorted(
        gap_rows,
        key=lambda row: (
            as_int(row, "budget"),
            0 if row["gap_class"] == "oracle_only" else 1,
            as_int(row, "oracle_rank"),
        ),
    )


def write_summary(path: Path, rows: list[dict[str, str]]) -> None:
    fields = [
        "budget",
        "category",
        "records",
        "bases",
        "primary_alignments",
        "alignments_per_kbase",
        "mean_length",
        "singleton_records",
        "bridged_records",
        "graph_fill_records",
        "low_bridge_records",
        "candidate_records",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_gap_rows(path: Path, rows: list[dict[str, str]], top: int) -> None:
    fields = [
        "budget",
        "gap_class",
        "oracle_rank",
        "name",
        "rank",
        "length",
        "primary_alignments",
        "alignments_per_kbase",
        "score_with_penalty",
        "kmers",
        "novel_kmers_vs_current",
        "novel_fraction_vs_current",
        "unitigs",
        "parts",
        "bridge_edges",
        "graph_fill_edges",
        "min_bridge_support",
        "bridge_support_sum",
        "mean_cov",
        "path",
    ]
    limited_rows = []
    for budget in sorted({row["budget"] for row in rows}, key=int):
        for gap_class in ["oracle_only", "current_only"]:
            selected = [
                row
                for row in rows
                if row["budget"] == budget and row["gap_class"] == gap_class
            ][:top]
            limited_rows.extend(selected)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(limited_rows)


def parse_header_metrics(header: str) -> dict[str, str]:
    return dict(METRIC_RE.findall(header))


def canonical_kmers(seq: str, k: int) -> set[int]:
    if k <= 0 or k > 31:
        raise SystemExit("--kmer must be in 1..31")
    mask = (1 << (2 * k)) - 1
    forward = 0
    reverse = 0
    valid = 0
    kmers = set()
    for char in seq:
        code = BASE_BITS.get(ord(char))
        if code is None:
            forward = 0
            reverse = 0
            valid = 0
            continue
        forward = ((forward << 2) | code) & mask
        reverse = (reverse >> 2) | ((3 - code) << (2 * (k - 1)))
        valid += 1
        if valid >= k:
            kmers.add(min(forward, reverse))
    return kmers


def header_int(row: dict[str, str], key: str) -> int:
    value = parse_header_metrics(row.get("header", "")).get(key, "0")
    try:
        return int(value)
    except ValueError:
        return 0


def as_int(row: dict[str, str], key: str) -> int:
    value = row.get(key, "0")
    try:
        return int(value)
    except ValueError:
        return 0


def as_float(row: dict[str, str], key: str) -> float:
    value = row.get(key, "0")
    try:
        return float(value)
    except ValueError:
        return 0.0


def is_true(value: str) -> bool:
    return value.lower() in {"1", "true", "yes"}


if __name__ == "__main__":
    raise SystemExit(main())
