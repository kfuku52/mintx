#!/usr/bin/env python3
"""Summarize likely origins of uncontained assembly records.

This is an audit helper: it joins evaluate_sim.py --per-record-out rows with
the assembly FASTA headers and groups records by path/header annotations such
as terminal_kmer_extend, boundary_join, source_sink_rescue, and graph_delete.
It does not require truth for classification, but the per-record truth labels
let the summary focus on uncontained and novel-kmer-supported records.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


ORIGIN_RULES = [
    ("mate_union_replay", ("mate_union", "mateunion", "read_terminal_mate_union")),
    ("terminal_kmer_extend", ("terminal_kmer_extend",)),
    (
        "read_terminal_extend",
        (
            "read_terminal_prefix=",
            "read_terminal_suffix=",
            "read_terminal_extend",
            "read_terminal_source",
        ),
    ),
    ("boundary_join", ("boundary_join",)),
    ("source_sink_rescue", ("source_sink_rescue", "source_sink")),
    ("graph_delete", ("graph_delete",)),
    ("junction_delete", ("junction_delete",)),
    ("internal_merge", ("internal_merge",)),
    ("graft", ("prefix_graft", "suffix_graft")),
    ("bubble_merge", ("bubble_merge",)),
    ("reciprocal_chain", ("reciprocal_chain",)),
    ("singleton_chain", ("singleton_chain",)),
]


SUMMARY_FIELDS = [
    "origin",
    "records",
    "truth_contained_records",
    "contains_truth_records",
    "uncontained_records",
    "uncontained_truth_kmer_supported_records",
    "uncontained_novel_kmer_records",
    "uncontained_kmer_multi_gene_records",
    "uncontained_kmer_multi_copy_group_records",
    "uncontained_novel_kmers",
    "uncontained_truth_kmer_hits",
    "uncontained_record_kmers",
    "uncontained_mean_truth_kmer_precision",
    "uncontained_mean_best_truth_kmer_coverage",
    "example_uncontained_records",
]


DETAIL_FIELDS = [
    "record",
    "origin",
    "status",
    "length",
    "novel_kmers",
    "truth_kmer_hits",
    "record_kmers",
    "truth_kmer_precision",
    "best_truth_kmer_coverage",
    "uncontained_truth_kmer_supported",
    "kmer_multi_gene",
    "kmer_multi_copy_group",
    "header",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--per-record", type=Path, required=True)
    parser.add_argument("--assembly", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--records-out", type=Path)
    parser.add_argument(
        "--example-limit",
        type=int,
        default=5,
        help="maximum example record ids to keep per origin",
    )
    args = parser.parse_args()

    headers = read_fasta_headers(args.assembly)
    rows = read_per_record(args.per_record)
    detail_rows: list[dict[str, str]] = []
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    missing_headers = 0

    for row in rows:
        record = row.get("record", "")
        header = headers.get(record)
        if header is None:
            header = headers.get(record.split()[0], "")
        if not header:
            missing_headers += 1
        origin = classify_origin(record, header)
        detail = {
            "record": record,
            "origin": origin,
            "status": row.get("status", ""),
            "length": row.get("length", ""),
            "novel_kmers": row.get("novel_kmers", ""),
            "truth_kmer_hits": row.get("truth_kmer_hits", ""),
            "record_kmers": row.get("record_kmers", ""),
            "truth_kmer_precision": row.get("truth_kmer_precision", ""),
            "best_truth_kmer_coverage": row.get("best_truth_kmer_coverage", ""),
            "uncontained_truth_kmer_supported": row.get(
                "uncontained_truth_kmer_supported", ""
            ),
            "kmer_multi_gene": row.get("kmer_multi_gene", ""),
            "kmer_multi_copy_group": row.get("kmer_multi_copy_group", ""),
            "header": header,
        }
        detail_rows.append(detail)
        grouped[origin].append(row)

    summary_rows = [summarize_group(origin, group, args.example_limit) for origin, group in grouped.items()]
    summary_rows.sort(
        key=lambda row: (
            -int(row["uncontained_records"]),
            -int(row["uncontained_novel_kmer_records"]),
            row["origin"],
        )
    )
    total_row = summarize_group("all", rows, args.example_limit)
    if missing_headers:
        total_row["example_uncontained_records"] = append_note(
            total_row["example_uncontained_records"],
            f"missing_headers={missing_headers}",
        )
    write_tsv(args.out, [total_row, *summary_rows], SUMMARY_FIELDS)
    if args.records_out:
        write_tsv(args.records_out, detail_rows, DETAIL_FIELDS)
    print(args.out)
    if args.records_out:
        print(args.records_out)
    return 0


def read_fasta_headers(path: Path) -> dict[str, str]:
    headers: dict[str, str] = {}
    with path.open() as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            record = header.split()[0]
            headers[record] = header
    return headers


def read_per_record(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def classify_origin(record: str, header: str) -> str:
    text = f"{record}|{header}".lower()
    for label, needles in ORIGIN_RULES:
        if any(needle in text for needle in needles):
            return label
    return "base_component_path"


def summarize_group(origin: str, rows: list[dict[str, str]], example_limit: int) -> dict[str, str]:
    # Match evaluate_sim.py's uncontained_contigs denominator: a record is
    # uncontained unless the full record is contained in a truth transcript.
    uncontained = [row for row in rows if row.get("status") != "truth_contained"]
    truth_supported = [
        row for row in uncontained if truthy(row.get("uncontained_truth_kmer_supported", ""))
    ]
    novel = [row for row in uncontained if number(row.get("novel_kmers", "")) > 0]
    multi_gene = [row for row in uncontained if truthy(row.get("kmer_multi_gene", ""))]
    multi_copy = [row for row in uncontained if truthy(row.get("kmer_multi_copy_group", ""))]
    examples = [row.get("record", "") for row in uncontained[:example_limit]]
    return {
        "origin": origin,
        "records": str(len(rows)),
        "truth_contained_records": str(
            sum(1 for row in rows if row.get("status") == "truth_contained")
        ),
        "contains_truth_records": str(sum(1 for row in rows if truthy(row.get("contains_truth", "")))),
        "uncontained_records": str(len(uncontained)),
        "uncontained_truth_kmer_supported_records": str(len(truth_supported)),
        "uncontained_novel_kmer_records": str(len(novel)),
        "uncontained_kmer_multi_gene_records": str(len(multi_gene)),
        "uncontained_kmer_multi_copy_group_records": str(len(multi_copy)),
        "uncontained_novel_kmers": fmt_number(sum(number(row.get("novel_kmers", "")) for row in uncontained)),
        "uncontained_truth_kmer_hits": fmt_number(
            sum(number(row.get("truth_kmer_hits", "")) for row in uncontained)
        ),
        "uncontained_record_kmers": fmt_number(
            sum(number(row.get("record_kmers", "")) for row in uncontained)
        ),
        "uncontained_mean_truth_kmer_precision": fmt_float(
            mean(number(row.get("truth_kmer_precision", "")) for row in uncontained)
        ),
        "uncontained_mean_best_truth_kmer_coverage": fmt_float(
            mean(number(row.get("best_truth_kmer_coverage", "")) for row in uncontained)
        ),
        "example_uncontained_records": ",".join(examples),
    }


def truthy(value: str) -> bool:
    return value not in {"", "0", "0.0", "false", "False", "FALSE"}


def number(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def mean(values) -> float:
    items = list(values)
    if not items:
        return 0.0
    return sum(items) / len(items)


def fmt_number(value: float) -> str:
    value = float(value)
    if value.is_integer():
        return str(int(value))
    return f"{value:.6f}".rstrip("0").rstrip(".")


def fmt_float(value: float) -> str:
    return f"{value:.12g}"


def append_note(value: str, note: str) -> str:
    if not value:
        return note
    return f"{value};{note}"


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
