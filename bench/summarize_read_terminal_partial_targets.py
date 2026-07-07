#!/usr/bin/env python3
"""Summarize read-terminal candidates against partial transcript targets."""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


SUMMARY_FIELDS = [
    "partial_class",
    "partial_action",
    "missing_side",
    "expected_sides",
    "target_transcripts",
    "targets_with_candidates",
    "targets_with_expected_side_candidates",
    "targets_with_expected_side_accepted",
    "candidate_rows",
    "expected_side_candidate_rows",
    "expected_side_accepted_rows",
    "expected_side_support_rejected_rows",
    "max_expected_side_extension_bases",
]

DETAIL_FIELDS = [
    "transcript",
    "partial_class",
    "partial_action",
    "missing_side",
    "expected_sides",
    "interval_coverage",
    "left_gap_bases",
    "right_gap_bases",
    "largest_gap_bases",
    "candidate_rows",
    "expected_side_candidate_rows",
    "expected_side_accepted_rows",
    "expected_side_support_rejected_rows",
    "max_expected_side_extension_bases",
    "best_expected_side_status",
    "best_expected_side_candidate_id",
    "best_expected_side_truth_kmer_coverage",
]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--per-transcript", required=True, type=Path)
    parser.add_argument("--candidate-records", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--details-out", type=Path)
    args = parser.parse_args()

    targets = read_partial_targets(args.per_transcript)
    candidates = read_candidate_records(args.candidate_records)
    details = [summarize_target(target, candidates.get(target["transcript"], [])) for target in targets]
    summary = summarize_details(details)
    write_tsv(args.out, SUMMARY_FIELDS, summary)
    if args.details_out is not None:
        write_tsv(args.details_out, DETAIL_FIELDS, details)
    return 0


def read_partial_targets(path: Path) -> list[dict[str, str]]:
    targets: list[dict[str, str]] = []
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("partial_completion_class") in {
                "high_partial",
                "mid_partial",
                "low_partial",
            }:
                targets.append(row)
    return targets


def read_candidate_records(path: Path) -> dict[str, list[dict[str, str]]]:
    by_transcript: dict[str, list[dict[str, str]]] = defaultdict(list)
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            transcript = row.get("truth_best_truth_kmer_transcript", "")
            if transcript:
                by_transcript[transcript].append(row)
    return by_transcript


def summarize_target(target: dict[str, str], rows: list[dict[str, str]]) -> dict[str, str]:
    expected = expected_sides(target.get("partial_missing_side", ""))
    expected_rows = [row for row in rows if row.get("side") in expected]
    accepted = [row for row in expected_rows if row.get("status") == "accepted"]
    support_rejected = [row for row in expected_rows if row.get("status") == "support_rejected"]
    best = best_expected_candidate(expected_rows)
    max_extension = max((parse_int(row.get("trimmed_extension_bases", "0")) for row in expected_rows), default=0)
    return {
        "transcript": target.get("transcript", ""),
        "partial_class": target.get("partial_completion_class", ""),
        "partial_action": target.get("partial_completion_action", ""),
        "missing_side": target.get("partial_missing_side", ""),
        "expected_sides": ",".join(expected),
        "interval_coverage": target.get("interval_coverage", ""),
        "left_gap_bases": target.get("left_gap_bases", ""),
        "right_gap_bases": target.get("right_gap_bases", ""),
        "largest_gap_bases": target.get("largest_gap_bases", ""),
        "candidate_rows": str(len(rows)),
        "expected_side_candidate_rows": str(len(expected_rows)),
        "expected_side_accepted_rows": str(len(accepted)),
        "expected_side_support_rejected_rows": str(len(support_rejected)),
        "max_expected_side_extension_bases": str(max_extension),
        "best_expected_side_status": best.get("status", ""),
        "best_expected_side_candidate_id": best.get("candidate_id", ""),
        "best_expected_side_truth_kmer_coverage": best.get("truth_best_truth_kmer_coverage", ""),
    }


def expected_sides(missing_side: str) -> list[str]:
    if missing_side == "left":
        return ["prefix"]
    if missing_side == "right":
        return ["suffix"]
    if missing_side in {"both", "mixed"}:
        return ["prefix", "suffix"]
    return []


def best_expected_candidate(rows: list[dict[str, str]]) -> dict[str, str]:
    if not rows:
        return {}
    return max(
        rows,
        key=lambda row: (
            row.get("status") == "accepted",
            parse_int(row.get("trimmed_extension_bases", "0")),
            parse_float(row.get("truth_best_truth_kmer_coverage", "0")),
        ),
    )


def summarize_details(details: list[dict[str, str]]) -> list[dict[str, str]]:
    grouped: dict[tuple[str, str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in details:
        key = (
            row["partial_class"],
            row["partial_action"],
            row["missing_side"],
            row["expected_sides"],
        )
        grouped[key].append(row)
    summary = []
    for key, rows in sorted(grouped.items()):
        partial_class, action, missing_side, expected = key
        summary.append(
            {
                "partial_class": partial_class,
                "partial_action": action,
                "missing_side": missing_side,
                "expected_sides": expected,
                "target_transcripts": str(len(rows)),
                "targets_with_candidates": str(sum(parse_int(r["candidate_rows"]) > 0 for r in rows)),
                "targets_with_expected_side_candidates": str(
                    sum(parse_int(r["expected_side_candidate_rows"]) > 0 for r in rows)
                ),
                "targets_with_expected_side_accepted": str(
                    sum(parse_int(r["expected_side_accepted_rows"]) > 0 for r in rows)
                ),
                "candidate_rows": str(sum(parse_int(r["candidate_rows"]) for r in rows)),
                "expected_side_candidate_rows": str(
                    sum(parse_int(r["expected_side_candidate_rows"]) for r in rows)
                ),
                "expected_side_accepted_rows": str(
                    sum(parse_int(r["expected_side_accepted_rows"]) for r in rows)
                ),
                "expected_side_support_rejected_rows": str(
                    sum(parse_int(r["expected_side_support_rejected_rows"]) for r in rows)
                ),
                "max_expected_side_extension_bases": str(
                    max((parse_int(r["max_expected_side_extension_bases"]) for r in rows), default=0)
                ),
            }
        )
    return summary


def parse_int(value: str) -> int:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def parse_float(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
