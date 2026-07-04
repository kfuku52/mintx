#!/usr/bin/env python3
"""Summarize whether terminal branch replays retain source isoform hits."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


OUT_FIELDS = [
    "applied_id",
    "applied_status",
    "recommendation",
    "bridge_id",
    "gene_id",
    "transcripts",
    "terminal_record",
    "terminal_side",
    "output_record",
    "source_status",
    "branch_status",
    "source_hit_transcripts",
    "branch_hit_transcripts",
    "retained_source_hit_transcripts",
    "lost_source_hit_transcripts",
    "gained_branch_hit_transcripts",
    "source_hit_count",
    "branch_hit_count",
    "retained_hit_count",
    "lost_hit_count",
    "gained_hit_count",
    "source_retention_fraction",
    "retained_terminal_gap_improved_rows",
    "retained_terminal_gap_unchanged_rows",
    "retained_terminal_gap_worsened_rows",
    "min_retained_terminal_side_gap_delta",
    "max_retained_terminal_side_gap_delta",
    "selected_terminal_extension_bases",
    "branch_extension_bases",
    "candidate_bases",
    "branch_truth_kmer_precision",
    "branch_best_truth_kmer_transcript",
    "branch_best_truth_kmer_coverage",
]

SUMMARY_FIELDS = [
    "applied_rows",
    "compared_rows",
    "rows_retaining_all_source_hits",
    "rows_losing_source_hits",
    "rows_with_gained_hits",
    "rows_with_retained_gap_improvement",
    "rows_reject_uncontained_branch",
    "rows_reject_loses_source_branch",
    "rows_branch_retains_and_extends",
    "rows_redundant_branch",
    "total_source_hits",
    "total_retained_hits",
    "total_lost_hits",
    "unique_lost_transcripts",
    "unique_gained_transcripts",
    "unique_retained_transcripts",
    "applied",
    "source_per_record",
    "branch_per_record",
    "out",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--applied", required=True, type=Path)
    parser.add_argument("--source-per-record", required=True, type=Path)
    parser.add_argument("--branch-per-record", required=True, type=Path)
    parser.add_argument("--per-transcript", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    args = parser.parse_args()

    applied_rows = read_tsv(args.applied)
    source_records = keyed_rows(read_tsv(args.source_per_record), "record")
    branch_records = keyed_rows(read_tsv(args.branch_per_record), "record")
    transcript_lengths = {
        row.get("transcript", ""): parse_int(row.get("length", "0"))
        for row in read_tsv(args.per_transcript)
    }
    out_rows = [
        retention_row(row, source_records, branch_records, transcript_lengths)
        for row in applied_rows
        if row.get("status", "") == "applied"
    ]
    write_tsv(args.out, out_rows, OUT_FIELDS)
    write_tsv(args.summary_out, [summary_row(out_rows, args)], SUMMARY_FIELDS)
    return 0


def retention_row(
    applied: dict[str, str],
    source_records: dict[str, dict[str, str]],
    branch_records: dict[str, dict[str, str]],
    transcript_lengths: dict[str, int],
) -> dict[str, str]:
    source = source_records.get(applied.get("terminal_record", ""), {})
    branch = branch_records.get(applied.get("output_record", ""), {})
    source_hits = parse_hits(source.get("hits", ""))
    branch_hits = parse_hits(branch.get("hits", ""))
    source_transcripts = set(source_hits)
    branch_transcripts = set(branch_hits)
    retained = source_transcripts & branch_transcripts
    lost = source_transcripts - branch_transcripts
    gained = branch_transcripts - source_transcripts
    side_deltas = retained_side_deltas(
        source_hits,
        branch_hits,
        applied.get("terminal_side", ""),
        transcript_lengths,
    )
    recommendation = branch_recommendation(
        applied,
        source_transcripts,
        branch,
        retained,
        lost,
        gained,
        side_deltas,
    )
    return {
        "applied_id": applied.get("applied_id", ""),
        "applied_status": applied.get("status", ""),
        "recommendation": recommendation,
        "bridge_id": applied.get("bridge_id", ""),
        "gene_id": applied.get("gene_id", ""),
        "transcripts": applied.get("transcripts", ""),
        "terminal_record": applied.get("terminal_record", ""),
        "terminal_side": applied.get("terminal_side", ""),
        "output_record": applied.get("output_record", ""),
        "source_status": source.get("status", ""),
        "branch_status": branch.get("status", ""),
        "source_hit_transcripts": join_sorted(source_transcripts),
        "branch_hit_transcripts": join_sorted(branch_transcripts),
        "retained_source_hit_transcripts": join_sorted(retained),
        "lost_source_hit_transcripts": join_sorted(lost),
        "gained_branch_hit_transcripts": join_sorted(gained),
        "source_hit_count": str(len(source_transcripts)),
        "branch_hit_count": str(len(branch_transcripts)),
        "retained_hit_count": str(len(retained)),
        "lost_hit_count": str(len(lost)),
        "gained_hit_count": str(len(gained)),
        "source_retention_fraction": format_float(
            len(retained) / len(source_transcripts) if source_transcripts else 0.0
        ),
        "retained_terminal_gap_improved_rows": str(sum(delta < 0 for delta in side_deltas)),
        "retained_terminal_gap_unchanged_rows": str(sum(delta == 0 for delta in side_deltas)),
        "retained_terminal_gap_worsened_rows": str(sum(delta > 0 for delta in side_deltas)),
        "min_retained_terminal_side_gap_delta": str(min(side_deltas)) if side_deltas else "",
        "max_retained_terminal_side_gap_delta": str(max(side_deltas)) if side_deltas else "",
        "selected_terminal_extension_bases": applied.get("selected_terminal_extension_bases", ""),
        "branch_extension_bases": applied.get("branch_extension_bases", ""),
        "candidate_bases": applied.get("candidate_bases", ""),
        "branch_truth_kmer_precision": branch.get("truth_kmer_precision", ""),
        "branch_best_truth_kmer_transcript": branch.get("best_truth_kmer_transcript", ""),
        "branch_best_truth_kmer_coverage": branch.get("best_truth_kmer_coverage", ""),
    }


def branch_recommendation(
    applied: dict[str, str],
    source_transcripts: set[str],
    branch: dict[str, str],
    retained: set[str],
    lost: set[str],
    gained: set[str],
    side_deltas: list[int],
) -> str:
    if not applied.get("output_record", ""):
        return "not_materialized"
    if branch.get("status", "") == "uncontained":
        return "reject_uncontained_branch"
    if source_transcripts and lost:
        return "reject_loses_source_branch"
    if gained:
        return "branch_retains_and_gains_hits"
    if any(delta < 0 for delta in side_deltas):
        return "branch_retains_and_extends"
    if retained:
        return "redundant_branch"
    return "no_source_hit_comparison"


def retained_side_deltas(
    source_hits: dict[str, list[dict[str, int | str]]],
    branch_hits: dict[str, list[dict[str, int | str]]],
    terminal_side: str,
    transcript_lengths: dict[str, int],
) -> list[int]:
    deltas: list[int] = []
    for transcript in sorted(set(source_hits) & set(branch_hits)):
        length = transcript_lengths.get(transcript, 0)
        if length <= 0:
            continue
        source_gap = best_side_gap(source_hits[transcript], terminal_side, length)
        branch_gap = best_side_gap(branch_hits[transcript], terminal_side, length)
        if source_gap is None or branch_gap is None:
            continue
        deltas.append(branch_gap - source_gap)
    return deltas


def best_side_gap(
    hits: list[dict[str, int | str]],
    terminal_side: str,
    length: int,
) -> int | None:
    gaps = []
    for hit in hits:
        start = int(hit["start"])
        end = int(hit["end"])
        if terminal_side == "left":
            gaps.append(start)
        elif terminal_side == "right":
            gaps.append(max(0, length - end))
    return min(gaps) if gaps else None


def summary_row(rows: list[dict[str, str]], args: argparse.Namespace) -> dict[str, str]:
    lost_transcripts = set()
    gained_transcripts = set()
    retained_transcripts = set()
    for row in rows:
        lost_transcripts.update(split_values(row.get("lost_source_hit_transcripts", "")))
        gained_transcripts.update(split_values(row.get("gained_branch_hit_transcripts", "")))
        retained_transcripts.update(split_values(row.get("retained_source_hit_transcripts", "")))
    return {
        "applied_rows": str(len(rows)),
        "compared_rows": str(sum(parse_int(row.get("source_hit_count", "0")) > 0 for row in rows)),
        "rows_retaining_all_source_hits": str(
            sum(parse_int(row.get("source_hit_count", "0")) > 0 and parse_int(row.get("lost_hit_count", "0")) == 0 for row in rows)
        ),
        "rows_losing_source_hits": str(sum(parse_int(row.get("lost_hit_count", "0")) > 0 for row in rows)),
        "rows_with_gained_hits": str(sum(parse_int(row.get("gained_hit_count", "0")) > 0 for row in rows)),
        "rows_with_retained_gap_improvement": str(
            sum(parse_int(row.get("retained_terminal_gap_improved_rows", "0")) > 0 for row in rows)
        ),
        "rows_reject_uncontained_branch": count_recommendation(rows, "reject_uncontained_branch"),
        "rows_reject_loses_source_branch": count_recommendation(rows, "reject_loses_source_branch"),
        "rows_branch_retains_and_extends": count_recommendation(rows, "branch_retains_and_extends"),
        "rows_redundant_branch": count_recommendation(rows, "redundant_branch"),
        "total_source_hits": str(sum(parse_int(row.get("source_hit_count", "0")) for row in rows)),
        "total_retained_hits": str(sum(parse_int(row.get("retained_hit_count", "0")) for row in rows)),
        "total_lost_hits": str(sum(parse_int(row.get("lost_hit_count", "0")) for row in rows)),
        "unique_lost_transcripts": join_sorted(lost_transcripts),
        "unique_gained_transcripts": join_sorted(gained_transcripts),
        "unique_retained_transcripts": join_sorted(retained_transcripts),
        "applied": str(args.applied),
        "source_per_record": str(args.source_per_record),
        "branch_per_record": str(args.branch_per_record),
        "out": str(args.out),
    }


def count_recommendation(rows: list[dict[str, str]], recommendation: str) -> str:
    return str(sum(row.get("recommendation", "") == recommendation for row in rows))


def parse_hits(raw: str) -> dict[str, list[dict[str, int | str]]]:
    hits: dict[str, list[dict[str, int | str]]] = {}
    for part in raw.split(";"):
        if not part:
            continue
        try:
            transcript_range, orientation = part.rsplit(":", 1)
            transcript, interval = transcript_range.rsplit(":", 1)
            start_raw, end_raw = interval.split("-", 1)
        except ValueError:
            continue
        hits.setdefault(transcript, []).append(
            {
                "transcript": transcript,
                "start": parse_int(start_raw),
                "end": parse_int(end_raw),
                "orientation": orientation,
            }
        )
    return hits


def keyed_rows(rows: list[dict[str, str]], key: str) -> dict[str, dict[str, str]]:
    return {row.get(key, ""): row for row in rows if row.get(key, "")}


def split_values(raw: str) -> list[str]:
    return [part for part in raw.split(";") if part]


def join_sorted(values) -> str:
    return ";".join(sorted({value for value in values if value}))


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return 0


def format_float(value: float) -> str:
    return f"{value:.15g}"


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
