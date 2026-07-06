#!/usr/bin/env python3
"""Join Swiss-Prot replay selected records to partial-completion targets."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


TARGET_FIELDS = [
    "label",
    "transcript",
    "status",
    "completion_bucket",
    "primary_completion_action",
    "missing_side",
    "interval_coverage",
    "kmer_coverage",
    "full_kmer",
    "high_coverage_partial",
    "near_full_partial",
    "hit_contigs",
    "uncovered_bases",
    "terminal_gap_bases",
    "internal_gap_bases",
    "left_gap_bases",
    "right_gap_bases",
    "largest_gap_bases",
    "hit_output_ids",
    "hit_selected_record_ids",
    "hit_sequence_bases",
    "hit_truth_statuses",
    "hit_read_terminal_source_mean_covs",
    "hit_read_terminal_prefix_trimmed_extension_bases",
    "hit_read_terminal_suffix_trimmed_extension_bases",
    "hit_protein_guidance_classes",
]

SUMMARY_FIELDS = [
    "targets",
    "high_coverage_partial_transcripts",
    "near_full_partial_transcripts",
    "terminal_extend_transcripts",
    "terminal_extend_then_stitch_transcripts",
    "stitch_bridge_transcripts",
    "kmer_ordering_transcripts",
    "missing_sequence_transcripts",
    "unique_hit_records",
    "stitched_hit_records",
    "total_uncovered_bases",
    "total_terminal_gap_bases",
    "total_internal_gap_bases",
    "mean_interval_coverage",
    "mean_kmer_coverage",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--opportunity",
        required=True,
        help="partial-completion opportunity TSV from summarize_recall_failures.py",
    )
    parser.add_argument(
        "--selected",
        required=True,
        help="Swiss-Prot replay selected TSV",
    )
    parser.add_argument("--out", required=True, help="annotated target TSV")
    parser.add_argument("--summary-out", help="single-row summary TSV")
    args = parser.parse_args()

    selected_by_output = {
        row.get("output_id", ""): row for row in read_tsv(Path(args.selected))
    }
    target_rows = [
        annotate_target(row, selected_by_output)
        for row in read_tsv(Path(args.opportunity))
    ]
    write_tsv(Path(args.out), target_rows, TARGET_FIELDS)
    if args.summary_out:
        write_tsv(Path(args.summary_out), [summarize_targets(target_rows)], SUMMARY_FIELDS)
    return 0


def annotate_target(
    row: dict[str, str],
    selected_by_output: dict[str, dict[str, str]],
) -> dict[str, str]:
    output_ids = parse_hit_output_ids(row.get("hits", ""))
    selected_rows = [selected_by_output.get(output_id, {}) for output_id in output_ids]
    return {
        "label": row.get("label", ""),
        "transcript": row.get("transcript", ""),
        "status": row.get("status", ""),
        "completion_bucket": row.get("completion_bucket", ""),
        "primary_completion_action": row.get("primary_completion_action", ""),
        "missing_side": row.get("missing_side", ""),
        "interval_coverage": row.get("interval_coverage", ""),
        "kmer_coverage": row.get("kmer_coverage", ""),
        "full_kmer": row.get("full_kmer", ""),
        "high_coverage_partial": row.get("high_coverage_partial", ""),
        "near_full_partial": row.get("near_full_partial", ""),
        "hit_contigs": row.get("hit_contigs", ""),
        "uncovered_bases": row.get("uncovered_bases", ""),
        "terminal_gap_bases": row.get("terminal_gap_bases", ""),
        "internal_gap_bases": row.get("internal_gap_bases", ""),
        "left_gap_bases": row.get("left_gap_bases", ""),
        "right_gap_bases": row.get("right_gap_bases", ""),
        "largest_gap_bases": row.get("largest_gap_bases", ""),
        "hit_output_ids": ",".join(output_ids),
        "hit_selected_record_ids": join_selected_field(selected_rows, "record_id"),
        "hit_sequence_bases": join_selected_field(selected_rows, "sequence_bases"),
        "hit_truth_statuses": join_selected_field(selected_rows, "truth_status"),
        "hit_read_terminal_source_mean_covs": join_selected_field(
            selected_rows,
            "read_terminal_source_mean_cov",
        ),
        "hit_read_terminal_prefix_trimmed_extension_bases": join_selected_field(
            selected_rows,
            "read_terminal_prefix_trimmed_extension_bases",
        ),
        "hit_read_terminal_suffix_trimmed_extension_bases": join_selected_field(
            selected_rows,
            "read_terminal_suffix_trimmed_extension_bases",
        ),
        "hit_protein_guidance_classes": join_selected_field(
            selected_rows,
            "protein_guidance_class",
        ),
    }


def parse_hit_output_ids(hits: str) -> list[str]:
    out = []
    for hit in hits.split(";"):
        if not hit:
            continue
        output_id = hit.split(":", 1)[0]
        if output_id:
            out.append(output_id)
    return out


def join_selected_field(rows: list[dict[str, str]], field: str) -> str:
    return ",".join(row.get(field, "") for row in rows)


def summarize_targets(rows: list[dict[str, str]]) -> dict[str, str]:
    unique_hits = {
        output_id
        for row in rows
        for output_id in split_list(row.get("hit_output_ids", ""))
    }
    stitched_hits = {
        record_id
        for row in rows
        for record_id in split_list(row.get("hit_selected_record_ids", ""))
        if record_id.startswith("stitch_")
    }
    return {
        "targets": str(len(rows)),
        "high_coverage_partial_transcripts": str(
            sum(parse_int(row.get("high_coverage_partial", "")) for row in rows)
        ),
        "near_full_partial_transcripts": str(
            sum(parse_int(row.get("near_full_partial", "")) for row in rows)
        ),
        "terminal_extend_transcripts": str(
            sum(1 for row in rows if row.get("completion_bucket") == "terminal_extend")
        ),
        "terminal_extend_then_stitch_transcripts": str(
            sum(
                1
                for row in rows
                if row.get("completion_bucket") == "terminal_extend_then_stitch"
            )
        ),
        "stitch_bridge_transcripts": str(
            sum(1 for row in rows if row.get("completion_bucket") == "stitch_bridge")
        ),
        "kmer_ordering_transcripts": str(
            sum(1 for row in rows if row.get("completion_bucket") == "kmer_ordering")
        ),
        "missing_sequence_transcripts": str(
            sum(1 for row in rows if row.get("completion_bucket") == "missing_sequence")
        ),
        "unique_hit_records": str(len(unique_hits)),
        "stitched_hit_records": str(len(stitched_hits)),
        "total_uncovered_bases": str(
            sum(parse_int(row.get("uncovered_bases", "")) for row in rows)
        ),
        "total_terminal_gap_bases": str(
            sum(parse_int(row.get("terminal_gap_bases", "")) for row in rows)
        ),
        "total_internal_gap_bases": str(
            sum(parse_int(row.get("internal_gap_bases", "")) for row in rows)
        ),
        "mean_interval_coverage": format_ratio(
            sum(parse_float(row.get("interval_coverage", "")) for row in rows),
            len(rows),
        ),
        "mean_kmer_coverage": format_ratio(
            sum(parse_float(row.get("kmer_coverage", "")) for row in rows),
            len(rows),
        ),
    }


def split_list(value: str) -> list[str]:
    return [item for item in value.split(",") if item]


def parse_int(value: str | None) -> int:
    try:
        return int(str(value or "0"))
    except ValueError:
        return 0


def parse_float(value: str | None) -> float:
    try:
        return float(str(value or "0"))
    except ValueError:
        return 0.0


def format_ratio(numerator: float, denominator: int) -> str:
    if denominator == 0:
        return "0.000000"
    return f"{numerator / denominator:.6f}"


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
