#!/usr/bin/env python3
"""Select a small high-confidence set of boundary-join candidates.

This is a diagnostic selector layered on top of ``proto_boundary_join.py``.
It treats each component as a small ambiguity set, filters candidates by
production-computable evidence, and greedily keeps non-conflicting joins.
Truth labels in the input details TSV are summarized when present, but are
not used for selection.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", required=True, help="proto_boundary_join.py details TSV")
    parser.add_argument("--out", required=True, help="selected candidate TSV")
    parser.add_argument("--summary", help="optional metric TSV")
    parser.add_argument("--candidate-fasta", help="optional candidate FASTA from proto_boundary_join.py")
    parser.add_argument("--fasta-out", help="optional FASTA containing selected candidates")
    parser.add_argument("--base-fasta", help="optional base assembly FASTA for union output")
    parser.add_argument("--union-fasta-out", help="optional base assembly plus selected candidates FASTA")
    parser.add_argument("--max-join-novel-kmers", type=int, default=0)
    parser.add_argument("--min-local-fit-improvement", type=float, default=0.10)
    parser.add_argument("--min-pair-consistency-fraction", type=float, default=1.20)
    parser.add_argument("--min-long-pair-fraction", type=float, default=2.0)
    parser.add_argument("--max-long-pair-fraction", type=float, default=100.0)
    parser.add_argument("--max-selected-per-component", type=int, default=2)
    parser.add_argument(
        "--record-exclusive",
        action="store_true",
        help="treat any shared left or right record as a component-local conflict",
    )
    args = parser.parse_args()

    rows = read_tsv(Path(args.details))
    selected, filtered, conflict_rejected = select_rows(rows, args)
    write_selected(Path(args.out), selected, rows)

    fasta_stats = {}
    if args.candidate_fasta or args.fasta_out or args.union_fasta_out:
        if not args.candidate_fasta:
            raise SystemExit("--candidate-fasta is required for --fasta-out/--union-fasta-out")
        candidate_records = read_fasta(Path(args.candidate_fasta), comment_key=True)
        selected_records, missing = selected_fasta_records(selected, candidate_records)
        fasta_stats["selected_fasta_records"] = len(selected_records)
        fasta_stats["selected_fasta_missing_records"] = missing
        if args.fasta_out:
            write_fasta(Path(args.fasta_out), selected_records)
        if args.union_fasta_out:
            if not args.base_fasta:
                raise SystemExit("--base-fasta is required for --union-fasta-out")
            base_records = read_fasta(Path(args.base_fasta), comment_key=False)
            union_records = base_records + selected_records
            fasta_stats["union_fasta_records"] = len(union_records)
            write_fasta(Path(args.union_fasta_out), union_records)

    if args.summary:
        write_summary(
            Path(args.summary),
            rows,
            filtered,
            selected,
            conflict_rejected,
            fasta_stats,
        )
    return 0


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def select_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> tuple[list[dict[str, str]], list[dict[str, str]], int]:
    by_component: dict[str, list[dict[str, str]]] = defaultdict(list)
    filtered = []
    for row in rows:
        if passes_filters(row, args):
            row = dict(row)
            row["selection_score"] = f"{selection_score(row):.6g}"
            row["conflict_key"] = conflict_key(row)
            row["selection_status"] = "filtered"
            filtered.append(row)
            by_component[row.get("component", "")].append(row)

    selected = []
    conflict_rejected = 0
    for component in sorted(by_component):
        component_rows = sorted(
            by_component[component],
            key=lambda row: (
                float(row["selection_score"]),
                float_field(row, "abundance_local_fit_improvement_fraction"),
                float_field(row, "pair_consistency_fraction"),
                -int_field(row, "join_novel_kmers"),
                -int_field(row, "length"),
            ),
            reverse=True,
        )
        selected_in_component = 0
        used_pair_keys: set[tuple[str, str]] = set()
        used_records: set[str] = set()
        for row in component_rows:
            if (
                args.max_selected_per_component > 0
                and selected_in_component >= args.max_selected_per_component
            ):
                conflict_rejected += 1
                continue
            pair_key = unordered_pair_key(row)
            record_keys = {row.get("left", ""), row.get("right", "")}
            if pair_key in used_pair_keys or (
                args.record_exclusive and bool(record_keys & used_records)
            ):
                conflict_rejected += 1
                continue
            selected_in_component += 1
            out_row = dict(row)
            out_row["selected_rank"] = str(selected_in_component)
            out_row["selection_status"] = "selected"
            selected.append(out_row)
            used_pair_keys.add(pair_key)
            used_records.update(record_keys)
    return selected, filtered, conflict_rejected


def passes_filters(row: dict[str, str], args: argparse.Namespace) -> bool:
    return (
        int_field(row, "join_novel_kmers") <= args.max_join_novel_kmers
        and float_field(row, "abundance_local_fit_improvement_fraction")
        >= args.min_local_fit_improvement
        and float_field(row, "pair_consistency_fraction") >= args.min_pair_consistency_fraction
        and float_field(row, "long_pair_rate_fraction") >= args.min_long_pair_fraction
        and float_field(row, "long_pair_rate_fraction") <= args.max_long_pair_fraction
    )


def selection_score(row: dict[str, str]) -> float:
    local_fit = float_field(row, "abundance_local_fit_improvement_fraction")
    pair_fraction = float_field(row, "pair_consistency_fraction")
    long_fraction = float_field(row, "long_pair_rate_fraction")
    support = float_field(row, "cross_pair_support_max")
    novel = int_field(row, "join_novel_kmers")
    length = int_field(row, "length")
    return (
        100.0 * local_fit
        + 5.0 * pair_fraction
        + min(long_fraction, 20.0)
        + math.log1p(max(0.0, support))
        - 2.0 * novel
        - 0.0001 * length
    )


def unordered_pair_key(row: dict[str, str]) -> tuple[str, str]:
    left = row.get("left", "")
    right = row.get("right", "")
    return tuple(sorted((left, right)))


def conflict_key(row: dict[str, str]) -> str:
    left, right = unordered_pair_key(row)
    return f"{row.get('component', '')}:{left}|{right}"


def int_field(row: dict[str, str], field: str) -> int:
    try:
        return int(float(row.get(field, "0") or 0))
    except ValueError:
        return 0


def float_field(row: dict[str, str], field: str) -> float:
    try:
        return float(row.get(field, "0") or 0.0)
    except ValueError:
        return 0.0


def write_selected(
    path: Path,
    selected: list[dict[str, str]],
    input_rows: list[dict[str, str]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    source_fields = selected[0] if selected else (input_rows[0] if input_rows else {})
    original_fields = [field for field in source_fields if field not in EXTRA_FIELDS]
    fields = original_fields + list(EXTRA_FIELDS)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in selected:
            writer.writerow(row)


EXTRA_FIELDS = ["selection_score", "conflict_key", "selection_status", "selected_rank"]


def read_fasta(path: Path, comment_key: bool) -> list[tuple[str, str, str]]:
    records = []
    header = None
    seq: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((fasta_key(header, comment_key), header, "".join(seq)))
                header = line[1:]
                seq = []
            else:
                seq.append(line)
        if header is not None:
            records.append((fasta_key(header, comment_key), header, "".join(seq)))
    return records


def fasta_key(header: str, comment_key: bool) -> str:
    if comment_key and " " in header:
        return header.split(" ", 1)[1]
    return header.split()[0]


def selected_fasta_records(
    selected: list[dict[str, str]],
    records: list[tuple[str, str, str]],
) -> tuple[list[tuple[str, str, str]], int]:
    by_name = {key: seq for key, _header, seq in records}
    out = []
    missing = 0
    for idx, row in enumerate(selected, 1):
        name = row["name"]
        seq = by_name.get(name)
        if seq is None:
            missing += 1
            continue
        header = f"MinTx_selected_boundary_join{idx} {name}"
        out.append((header.split()[0], header, seq))
    return out, missing


def write_fasta(path: Path, records: list[tuple[str, str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for _key, header, seq in records:
            handle.write(f">{header}\n")
            for start in range(0, len(seq), 80):
                handle.write(seq[start : start + 80] + "\n")


def write_summary(
    path: Path,
    rows: list[dict[str, str]],
    filtered: list[dict[str, str]],
    selected: list[dict[str, str]],
    conflict_rejected: int,
    fasta_stats: dict[str, int],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    selected_contained = [row for row in selected if row.get("truth_status") == "contained"]
    selected_uncontained = [row for row in selected if row.get("truth_status") == "uncontained"]
    hits = sorted(
        {
            hit
            for row in selected_contained
            for hit in row.get("truth_hits", "").split(",")
            if hit
        }
    )
    metrics = {
        "input_candidates": len(rows),
        "filter_pass_candidates": len(filtered),
        "selected_candidates": len(selected),
        "selected_components": len({row.get("component", "") for row in selected}),
        "conflict_rejected_candidates": conflict_rejected,
    }
    if any("truth_status" in row for row in rows):
        metrics.update(
            {
                "selected_truth_contained_candidates": len(selected_contained),
                "selected_truth_uncontained_candidates": len(selected_uncontained),
                "selected_truth_hit_transcripts": len(hits),
            }
        )
    metrics.update(fasta_stats)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key, value in metrics.items():
            writer.writerow([key, value])


if __name__ == "__main__":
    raise SystemExit(main())
