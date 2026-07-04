#!/usr/bin/env python3
"""Summarize terminal-source suppression candidates from contained carriers."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


SUPPRESSION_RECOMMENDATIONS = {
    "carrier_contains_truth",
    "carrier_improves_terminal_gap",
}

OUT_FIELDS = [
    "endpoint_record",
    "recommendation",
    "containing_bridge_records",
    "containing_records",
    "candidate_bridge_rows",
    "carrier_rows",
    "recommended_rows",
    "recommended_carrier_records",
    "terminal_gap_improved_rows",
    "terminal_gap_unchanged_rows",
    "terminal_gap_worsened_rows",
    "same_transcript_compared_rows",
    "uncompared_rows",
    "unrecommended_rows",
    "carrier_contains_truth_rows",
    "min_terminal_side_gap_delta",
    "max_terminal_side_gap_delta",
    "best_terminal_side_gap_delta",
    "best_carrier_records",
    "terminal_sides",
    "gene_ids",
    "transcripts",
    "candidate_bridge_ids",
    "reason",
]

SUMMARY_FIELDS = [
    "source_records",
    "guarded_suppression_rows",
    "requires_interval_guard_rows",
    "no_recommended_carrier_rows",
    "carrier_rows",
    "recommended_rows",
    "terminal_gap_improved_rows",
    "terminal_gap_worsened_rows",
    "suppression_candidate_records",
    "carriers",
    "out",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--carriers", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--min-recommended-rows", type=int, default=1)
    parser.add_argument("--min-recommended-carriers", type=int, default=1)
    parser.add_argument("--max-terminal-gap-worsened-rows", type=int, default=0)
    parser.add_argument("--allow-uncompared-carrier-rows", action="store_true")
    parser.add_argument("--allow-unrecommended-carrier-rows", action="store_true")
    args = parser.parse_args()

    if args.min_recommended_rows < 0:
        parser.error("--min-recommended-rows must be non-negative")
    if args.min_recommended_carriers < 0:
        parser.error("--min-recommended-carriers must be non-negative")
    if args.max_terminal_gap_worsened_rows < 0:
        parser.error("--max-terminal-gap-worsened-rows must be non-negative")

    carrier_rows = read_tsv(args.carriers)
    rows = summarize_sources(carrier_rows, args)
    write_tsv(args.out, rows, OUT_FIELDS)
    write_tsv(args.summary_out, [summary_row(rows, args)], SUMMARY_FIELDS)
    return 0


def summarize_sources(
    carrier_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    grouped: dict[str, list[dict[str, str]]] = {}
    for row in carrier_rows:
        source = row.get("terminal_record", "")
        carrier = row.get("containing_record", "")
        if not source or not carrier or source == carrier:
            continue
        grouped.setdefault(source, []).append(row)
    return [source_row(source, rows, args) for source, rows in sorted(grouped.items())]


def source_row(
    source: str,
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    recommended_rows = [
        row
        for row in rows
        if row.get("recommendation", "") in SUPPRESSION_RECOMMENDATIONS
        and row.get("containing_record", "")
    ]
    carrier_records = sorted({row.get("containing_record", "") for row in rows if row.get("containing_record", "")})
    recommended_carriers = sorted(
        {row.get("containing_record", "") for row in recommended_rows if row.get("containing_record", "")}
    )
    deltas = [parse_int(row.get("terminal_side_gap_delta", "")) for row in rows if row.get("terminal_side_gap_delta", "") != ""]
    recommended_deltas = [
        parse_int(row.get("terminal_side_gap_delta", ""))
        for row in recommended_rows
        if row.get("terminal_side_gap_delta", "") != ""
    ]
    improved = sum(delta < 0 for delta in deltas)
    unchanged = sum(delta == 0 for delta in deltas)
    worsened = sum(delta > 0 for delta in deltas)
    same_compared = sum(row.get("same_transcript_compared", "") == "true" for row in rows)
    uncompared = len(rows) - same_compared
    unrecommended = len(rows) - len(recommended_rows)
    recommendation, reason = source_recommendation(
        len(recommended_rows),
        len(recommended_carriers),
        worsened,
        uncompared,
        unrecommended,
        args,
    )
    best_delta = min(recommended_deltas) if recommended_deltas else None
    best_carriers = sorted(
        {
            row.get("containing_record", "")
            for row in recommended_rows
            if best_delta is not None
            and row.get("containing_record", "")
            and parse_int(row.get("terminal_side_gap_delta", "")) == best_delta
        }
    )
    return {
        "endpoint_record": source,
        "recommendation": recommendation,
        "containing_bridge_records": ";".join(recommended_carriers),
        "containing_records": ";".join(carrier_records),
        "candidate_bridge_rows": str(len({row.get("bridge_id", "") for row in rows if row.get("bridge_id", "")})),
        "carrier_rows": str(len(rows)),
        "recommended_rows": str(len(recommended_rows)),
        "recommended_carrier_records": str(len(recommended_carriers)),
        "terminal_gap_improved_rows": str(improved),
        "terminal_gap_unchanged_rows": str(unchanged),
        "terminal_gap_worsened_rows": str(worsened),
        "same_transcript_compared_rows": str(same_compared),
        "uncompared_rows": str(uncompared),
        "unrecommended_rows": str(unrecommended),
        "carrier_contains_truth_rows": str(
            sum(row.get("carrier_contains_truth", "0") == "1" for row in rows)
        ),
        "min_terminal_side_gap_delta": str(min(deltas)) if deltas else "",
        "max_terminal_side_gap_delta": str(max(deltas)) if deltas else "",
        "best_terminal_side_gap_delta": str(best_delta) if best_delta is not None else "",
        "best_carrier_records": ";".join(best_carriers),
        "terminal_sides": join_unique(row.get("terminal_side", "") for row in rows),
        "gene_ids": join_unique(row.get("gene_id", "") for row in rows),
        "transcripts": join_unique_many(row.get("transcripts", "") for row in rows),
        "candidate_bridge_ids": join_unique(row.get("bridge_id", "") for row in rows),
        "reason": reason,
    }


def source_recommendation(
    recommended_rows: int,
    recommended_carriers: int,
    worsened_rows: int,
    uncompared_rows: int,
    unrecommended_rows: int,
    args: argparse.Namespace,
) -> tuple[str, str]:
    reasons = []
    if recommended_rows < args.min_recommended_rows:
        reasons.append("recommended_rows_below_min")
    if recommended_carriers < args.min_recommended_carriers:
        reasons.append("recommended_carriers_below_min")
    if recommended_rows < args.min_recommended_rows or recommended_carriers < args.min_recommended_carriers:
        return "no_recommended_carrier", ";".join(reasons)
    if worsened_rows > args.max_terminal_gap_worsened_rows:
        reasons.append("terminal_gap_worsened_rows_gt_max")
    if uncompared_rows and not args.allow_uncompared_carrier_rows:
        reasons.append("uncompared_carrier_rows")
    if unrecommended_rows and not args.allow_unrecommended_carrier_rows:
        reasons.append("unrecommended_carrier_rows")
    if reasons:
        return "requires_interval_guard", ";".join(reasons)
    return "guarded_suppression_candidate", "all_recommended_carriers_improve_terminal_gap"


def summary_row(rows: list[dict[str, str]], args: argparse.Namespace) -> dict[str, str]:
    return {
        "source_records": str(len(rows)),
        "guarded_suppression_rows": str(
            sum(row.get("recommendation", "") == "guarded_suppression_candidate" for row in rows)
        ),
        "requires_interval_guard_rows": str(
            sum(row.get("recommendation", "") == "requires_interval_guard" for row in rows)
        ),
        "no_recommended_carrier_rows": str(
            sum(row.get("recommendation", "") == "no_recommended_carrier" for row in rows)
        ),
        "carrier_rows": str(sum(parse_int(row.get("carrier_rows", "0")) for row in rows)),
        "recommended_rows": str(sum(parse_int(row.get("recommended_rows", "0")) for row in rows)),
        "terminal_gap_improved_rows": str(
            sum(parse_int(row.get("terminal_gap_improved_rows", "0")) for row in rows)
        ),
        "terminal_gap_worsened_rows": str(
            sum(parse_int(row.get("terminal_gap_worsened_rows", "0")) for row in rows)
        ),
        "suppression_candidate_records": ";".join(
            row["endpoint_record"]
            for row in rows
            if row.get("recommendation", "") == "guarded_suppression_candidate"
        ),
        "carriers": str(args.carriers),
        "out": str(args.out),
    }


def join_unique(values) -> str:
    return ";".join(sorted({value for value in values if value}))


def join_unique_many(values) -> str:
    out = set()
    for raw in values:
        out.update(part for part in raw.split(";") if part)
    return ";".join(sorted(out))


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return 0


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


if __name__ == "__main__":
    raise SystemExit(main())
