#!/usr/bin/env python3
"""Build terminal mate-chain candidate worklists from mate-landing diagnostics."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.probe_read_terminal_mate_unions import (  # noqa: E402
    mate_path_relation,
    read_fasta,
)


WORKLIST_FIELDS = [
    "candidate_id",
    "dataset",
    "case",
    "output_gene",
    "transcript",
    "side",
    "gap_kmers",
    "source_record",
    "mate_record",
    "mate_landing_reads",
    "supporting_reads",
    "mate_landing_fraction",
    "extension_sequence",
    "extension_bases",
    "source_path_relation",
    "path_shared_units",
    "path_source_unique_units",
    "path_mate_unique_units",
    "terminal_path_candidate",
    "same_gene_record",
    "priority_score",
    "source_path",
    "mate_path",
]

SUMMARY_FIELDS = [
    "group",
    "worklist_rows",
    "terminal_path_rows",
    "same_gene_rows",
    "target_genes",
    "genes_with_terminal_path",
    "source_records",
    "mate_records",
    "mean_gap_kmers",
    "mean_landing_reads",
    "mean_priority_score",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-summary", required=True, type=Path)
    parser.add_argument("--mate-landings", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument(
        "--min-landing-reads",
        type=int,
        default=1,
        help="minimum mate landing reads for a source/mate record pair",
    )
    parser.add_argument(
        "--max-mates-per-side",
        type=int,
        default=3,
        help="keep top N landing records per target side; 0 keeps all",
    )
    args = parser.parse_args()

    cases = {row["case"]: row for row in read_tsv(args.case_summary)}
    rows: list[dict[str, str]] = []
    for row in read_tsv(args.mate_landings):
        rows.extend(worklist_rows(row, cases[row["case"]], args))
    rows.sort(
        key=lambda row: (
            -as_float(row["priority_score"]),
            row["dataset"],
            row["output_gene"],
            row["transcript"],
            row["side"],
            row["mate_record"],
        )
    )
    for idx, row in enumerate(rows, start=1):
        row["candidate_id"] = f"terminal_mate_chain_{idx}"
    write_tsv(args.out, rows, WORKLIST_FIELDS)
    write_tsv(args.summary_out, summarize(rows), SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def worklist_rows(
    row: dict[str, str],
    case: dict[str, str],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    _records, record_paths = read_fasta(Path(case["assembly"]))
    source = row.get("best_record", "")
    source_path = record_paths.get(source, "")
    landing_counts = parse_landing_counts(row.get("mate_landing_records", ""))
    mates = [
        (mate, count)
        for mate, count in landing_counts.items()
        if count >= args.min_landing_reads
        and mate != source
        and mate.startswith(f"{row['output_gene']}_i")
    ]
    mates.sort(key=lambda item: (-item[1], item[0]))
    if args.max_mates_per_side > 0:
        mates = mates[: args.max_mates_per_side]
    out = []
    for mate, count in mates:
        mate_path = record_paths.get(mate, "")
        relation = mate_path_relation(source_path, mate_path)
        terminal_path = terminal_path_relation(relation.relation)
        priority = priority_score(row, count, relation.relation)
        out.append(
            {
                "candidate_id": "",
                "dataset": row.get("dataset", ""),
                "case": row.get("case", ""),
                "output_gene": row.get("output_gene", ""),
                "transcript": row.get("transcript", ""),
                "side": row.get("side", ""),
                "gap_kmers": row.get("gap_kmers", ""),
                "source_record": source,
                "mate_record": mate,
                "mate_landing_reads": str(count),
                "supporting_reads": row.get("supporting_reads", ""),
                "mate_landing_fraction": row.get("mate_landing_fraction", ""),
                "extension_sequence": row.get("best_extension", ""),
                "extension_bases": row.get("best_extension_bases", ""),
                "source_path_relation": relation.relation,
                "path_shared_units": fmt(relation.shared_units),
                "path_source_unique_units": fmt(relation.source_unique_units),
                "path_mate_unique_units": fmt(relation.mate_unique_units),
                "terminal_path_candidate": bool_text(terminal_path),
                "same_gene_record": "1",
                "priority_score": fmt(priority),
                "source_path": source_path,
                "mate_path": mate_path,
            }
        )
    return out


def terminal_path_relation(relation: str) -> bool:
    return (
        relation.startswith("mate_extends_source")
        or relation.startswith("source_extends_mate")
        or relation in {"source_then_mate_path_overlap", "mate_then_source_path_overlap"}
    )


def priority_score(row: dict[str, str], landing_reads: int, relation: str) -> float:
    gap = as_float(row.get("gap_kmers", "0"))
    extension = max(as_float(row.get("best_extension_bases", "0")), 1.0)
    support = max(float(landing_reads), 1.0)
    relation_bonus = 4.0 if terminal_path_relation(relation) else 1.0
    side_bonus = 1.25 if row.get("side") == "right" else 1.0
    return gap * support * relation_bonus * side_bonus / extension


def parse_landing_counts(value: str) -> Counter[str]:
    counts: Counter[str] = Counter()
    for item in value.split(","):
        if ":" not in item:
            continue
        record, raw_count = item.split(":", 1)
        try:
            counts[record] += int(float(raw_count))
        except ValueError:
            pass
    return counts


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    groups = [("all", rows)]
    for side in ["left", "right"]:
        groups.append((f"side={side}", [row for row in rows if row["side"] == side]))
    groups.append(
        (
            "terminal_path_candidate=1",
            [row for row in rows if row["terminal_path_candidate"] == "1"],
        )
    )
    return [summarize_group(name, group) for name, group in groups]


def summarize_group(name: str, rows: list[dict[str, str]]) -> dict[str, str]:
    terminal_rows = [row for row in rows if row["terminal_path_candidate"] == "1"]
    return {
        "group": name,
        "worklist_rows": str(len(rows)),
        "terminal_path_rows": str(len(terminal_rows)),
        "same_gene_rows": str(sum(row["same_gene_record"] == "1" for row in rows)),
        "target_genes": str(len({gene_key(row) for row in rows})),
        "genes_with_terminal_path": str(len({gene_key(row) for row in terminal_rows})),
        "source_records": str(len({row["source_record"] for row in rows if row["source_record"]})),
        "mate_records": str(len({row["mate_record"] for row in rows if row["mate_record"]})),
        "mean_gap_kmers": fmt(mean(as_float(row["gap_kmers"]) for row in rows)),
        "mean_landing_reads": fmt(mean(as_float(row["mate_landing_reads"]) for row in rows)),
        "mean_priority_score": fmt(mean(as_float(row["priority_score"]) for row in rows)),
    }


def gene_key(row: dict[str, str]) -> str:
    return f"{row['dataset']}:{row['output_gene']}"


def mean(values) -> float:
    vals = list(values)
    return sum(vals) / len(vals) if vals else 0.0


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
