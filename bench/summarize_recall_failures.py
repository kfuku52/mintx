#!/usr/bin/env python3
"""Summarize transcript-level recall failure modes from evaluator detail TSVs."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Case:
    label: str
    per_transcript: Path
    per_record: Path | None


BASE_FIELDS = [
    "label",
    "per_transcript",
    "per_record",
    "transcripts",
    "full_or_contained_transcripts",
    "full_or_contained_recall",
    "full_interval_transcripts",
    "truth_contained_transcripts",
    "full_kmer_transcripts",
    "full_kmer_not_full_or_contained",
    "missing_full_kmer_transcripts",
    "partial_full_kmer_transcripts",
    "no_hit_transcripts",
    "terminal_near_miss_transcripts",
    "terminal_near_miss_left_transcripts",
    "terminal_near_miss_right_transcripts",
    "terminal_near_miss_both_transcripts",
    "terminal_truncation_transcripts",
    "terminal_truncation_left_transcripts",
    "terminal_truncation_right_transcripts",
    "terminal_truncation_both_transcripts",
    "internal_or_mixed_partial_transcripts",
    "low_coverage_hit_transcripts",
    "mean_interval_coverage",
    "mean_kmer_coverage",
    "mean_left_gap_bases",
    "mean_right_gap_bases",
    "mean_largest_gap_bases",
    "fragment_weighted_full_or_contained_recall",
    "expression_weighted_full_or_contained_recall",
]

RECORD_FIELDS = [
    "records",
    "record_uncontained",
    "record_uncontained_novel_kmer",
    "record_uncontained_truth_kmer_supported",
    "record_kmer_multi_gene",
    "record_kmer_multi_copy_group",
    "record_copy_ambiguous",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case",
        action="append",
        required=True,
        help=(
            "case as LABEL:PER_TRANSCRIPT_TSV or LABEL:PER_TRANSCRIPT_TSV:PER_RECORD_TSV; "
            "may be repeated"
        ),
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--full-threshold", type=float, default=0.9)
    parser.add_argument("--near-margin", type=float, default=0.1)
    parser.add_argument("--min-partial-coverage", type=float, default=0.5)
    args = parser.parse_args()

    cases = [parse_case(value) for value in args.case]
    rows = [
        summarize_case(
            case,
            full_threshold=args.full_threshold,
            near_margin=args.near_margin,
            min_partial_coverage=args.min_partial_coverage,
        )
        for case in cases
    ]
    write_tsv(args.out, rows)
    return 0


def parse_case(value: str) -> Case:
    parts = value.split(":", 2)
    if len(parts) < 2 or not parts[0] or not parts[1]:
        raise SystemExit(f"invalid --case {value!r}; expected LABEL:PER_TRANSCRIPT[:PER_RECORD]")
    return Case(
        label=parts[0],
        per_transcript=Path(parts[1]),
        per_record=Path(parts[2]) if len(parts) == 3 and parts[2] else None,
    )


def summarize_case(
    case: Case,
    *,
    full_threshold: float,
    near_margin: float,
    min_partial_coverage: float,
) -> dict[str, str]:
    rows = read_tsv(case.per_transcript)
    if not rows:
        raise SystemExit(f"{case.per_transcript} has no transcript rows")

    full_or_contained: dict[str, bool] = {}
    stats: dict[str, float] = {
        "full_interval_transcripts": 0,
        "truth_contained_transcripts": 0,
        "full_kmer_transcripts": 0,
        "full_kmer_not_full_or_contained": 0,
        "missing_full_kmer_transcripts": 0,
        "partial_full_kmer_transcripts": 0,
        "no_hit_transcripts": 0,
        "terminal_near_miss_transcripts": 0,
        "terminal_near_miss_left_transcripts": 0,
        "terminal_near_miss_right_transcripts": 0,
        "terminal_near_miss_both_transcripts": 0,
        "terminal_truncation_transcripts": 0,
        "terminal_truncation_left_transcripts": 0,
        "terminal_truncation_right_transcripts": 0,
        "terminal_truncation_both_transcripts": 0,
        "internal_or_mixed_partial_transcripts": 0,
        "low_coverage_hit_transcripts": 0,
        "mean_interval_coverage": 0,
        "mean_kmer_coverage": 0,
        "mean_left_gap_bases": 0,
        "mean_right_gap_bases": 0,
        "mean_largest_gap_bases": 0,
    }

    for row in rows:
        name = row.get("transcript", "")
        interval_coverage = parse_float(row, "interval_coverage")
        kmer_coverage = parse_float(row, "kmer_coverage")
        left_gap = parse_int(row, "left_gap_bases")
        right_gap = parse_int(row, "right_gap_bases")
        largest_gap = parse_int(row, "largest_gap_bases")
        hit_contigs = parse_int(row, "hit_contigs")
        full_interval = parse_bool(row, "full_interval") or interval_coverage >= full_threshold
        truth_contained = parse_bool(row, "truth_contained_in_assembly")
        full_kmer = parse_bool(row, "full_kmer") or kmer_coverage >= full_threshold
        recovered = full_interval or truth_contained
        full_or_contained[name] = recovered

        stats["full_interval_transcripts"] += int(full_interval)
        stats["truth_contained_transcripts"] += int(truth_contained)
        stats["full_kmer_transcripts"] += int(full_kmer)
        stats["full_kmer_not_full_or_contained"] += int(full_kmer and not recovered)
        stats["no_hit_transcripts"] += int(hit_contigs == 0)
        if full_kmer and not recovered and hit_contigs == 0:
            stats["missing_full_kmer_transcripts"] += 1
        if full_kmer and not recovered and hit_contigs > 0:
            stats["partial_full_kmer_transcripts"] += 1

        if not recovered and hit_contigs > 0:
            terminal_side = terminal_gap_side(left_gap, right_gap, largest_gap)
            terminal_gap = bool(terminal_side)
            if terminal_gap and interval_coverage >= full_threshold - near_margin:
                stats["terminal_near_miss_transcripts"] += 1
                stats[f"terminal_near_miss_{terminal_side}_transcripts"] += 1
            if terminal_gap and interval_coverage >= min_partial_coverage:
                stats["terminal_truncation_transcripts"] += 1
                stats[f"terminal_truncation_{terminal_side}_transcripts"] += 1
            elif interval_coverage >= min_partial_coverage:
                stats["internal_or_mixed_partial_transcripts"] += 1
            else:
                stats["low_coverage_hit_transcripts"] += 1

        stats["mean_interval_coverage"] += interval_coverage
        stats["mean_kmer_coverage"] += kmer_coverage
        stats["mean_left_gap_bases"] += left_gap
        stats["mean_right_gap_bases"] += right_gap
        stats["mean_largest_gap_bases"] += largest_gap

    total = len(rows)
    output = {
        "label": case.label,
        "per_transcript": str(case.per_transcript),
        "per_record": str(case.per_record or ""),
        "transcripts": str(total),
        "full_or_contained_transcripts": format_number(sum(full_or_contained.values())),
        "full_or_contained_recall": format_number(sum(full_or_contained.values()) / total),
        "fragment_weighted_full_or_contained_recall": format_number(
            weighted_recall(rows, full_or_contained, "fragment_count")
        ),
        "expression_weighted_full_or_contained_recall": format_number(
            weighted_recall(rows, full_or_contained, "expression_weight")
        ),
    }
    for key, value in stats.items():
        output[key] = format_number(value / total if key.startswith("mean_") else value)
    output.update(summarize_records(case.per_record))
    return output


def terminal_gap_side(left_gap: int, right_gap: int, largest_gap: int) -> str:
    if largest_gap <= 0:
        return ""
    left = left_gap > 0 and left_gap == largest_gap
    right = right_gap > 0 and right_gap == largest_gap
    if left and right:
        return "both"
    if left:
        return "left"
    if right:
        return "right"
    return ""


def summarize_records(path: Path | None) -> dict[str, str]:
    output = {key: "" for key in RECORD_FIELDS}
    if path is None:
        return output
    rows = read_tsv(path)
    output["records"] = str(len(rows))
    output["record_uncontained"] = format_number(sum(row.get("status") == "uncontained" for row in rows))
    output["record_uncontained_novel_kmer"] = format_number(
        sum(row.get("status") == "uncontained" and parse_int(row, "novel_kmers") > 0 for row in rows)
    )
    output["record_uncontained_truth_kmer_supported"] = format_number(
        sum(
            row.get("status") == "uncontained"
            and parse_bool(row, "uncontained_truth_kmer_supported")
            for row in rows
        )
    )
    output["record_kmer_multi_gene"] = format_number(sum(parse_bool(row, "kmer_multi_gene") for row in rows))
    output["record_kmer_multi_copy_group"] = format_number(
        sum(parse_bool(row, "kmer_multi_copy_group") for row in rows)
    )
    output["record_copy_ambiguous"] = format_number(sum(parse_bool(row, "copy_ambiguous") for row in rows))
    return output


def weighted_recall(rows: list[dict[str, str]], recovered: dict[str, bool], column: str) -> float:
    weights = [(row.get("transcript", ""), parse_float(row, column)) for row in rows]
    total = sum(weight for _, weight in weights)
    if total <= 0:
        return 0.0
    return sum(weight for name, weight in weights if recovered.get(name, False)) / total


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = BASE_FIELDS + RECORD_FIELDS
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def parse_bool(row: dict[str, str], key: str) -> bool:
    return row.get(key, "").strip().lower() in {"1", "true", "yes"}


def parse_int(row: dict[str, str], key: str) -> int:
    value = row.get(key, "")
    if value == "":
        return 0
    return int(float(value))


def parse_float(row: dict[str, str], key: str) -> float:
    value = row.get(key, "")
    if value == "":
        return 0.0
    return float(value)


def format_number(value: float | int) -> str:
    if isinstance(value, bool):
        return "1" if value else "0"
    if isinstance(value, int) or float(value).is_integer():
        return str(int(value))
    return f"{float(value):.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
