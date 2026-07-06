#!/usr/bin/env python3
"""Join Swiss-Prot replay selected records to partial-completion targets."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


TARGET_FIELDS = [
    "label",
    "transcript",
    "gene_id",
    "length",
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
    "covered_intervals",
    "hits",
    "hit_output_ids",
    "hit_selected_record_ids",
    "hit_sequence_bases",
    "hit_truth_statuses",
    "hit_read_terminal_source_mean_covs",
    "hit_read_terminal_prefix_trimmed_extension_bases",
    "hit_read_terminal_suffix_trimmed_extension_bases",
    "hit_protein_guidance_classes",
    "hit_materialized_terminal_records",
    "hit_materialized_chain_depths",
    "hit_extension_bases",
    "hit_gap_remaining_bases",
    "hit_read_kmer_safety_statuses",
]

TERMINAL_TARGET_FIELDS = [
    "label",
    "gene_id",
    "transcript",
    "guard_roles",
    "status",
    "length",
    "interval_coverage",
    "kmer_coverage",
    "left_gap_bases",
    "right_gap_bases",
    "largest_gap_bases",
    "hit_count",
    "terminal_side",
    "gap_start",
    "gap_end",
    "gap_bases",
    "terminal_record",
    "record_start",
    "record_end",
    "record_orientation",
    "terminal_action",
    "terminal_priority_score",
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
    "materialized_hit_records",
    "read_kmer_safe_materialized_hit_records",
    "max_hit_materialized_chain_depth",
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
    parser.add_argument(
        "--terminal-targets-out",
        help="optional probe_partial_terminal_extensions.py-compatible TSV",
    )
    args = parser.parse_args()

    selected_by_output = index_selected_rows(read_tsv(Path(args.selected)))
    target_rows = [
        annotate_target(row, selected_by_output)
        for row in read_tsv(Path(args.opportunity))
    ]
    write_tsv(Path(args.out), target_rows, TARGET_FIELDS)
    if args.summary_out:
        write_tsv(Path(args.summary_out), [summarize_targets(target_rows)], SUMMARY_FIELDS)
    if args.terminal_targets_out:
        terminal_rows = [
            terminal_row
            for row in target_rows
            for terminal_row in terminal_target_rows(row)
        ]
        terminal_rows.sort(key=terminal_sort_key)
        write_tsv(Path(args.terminal_targets_out), terminal_rows, TERMINAL_TARGET_FIELDS)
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
        "gene_id": row.get("gene_id", ""),
        "length": row.get("length", ""),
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
        "covered_intervals": row.get("covered_intervals", ""),
        "hits": row.get("hits", ""),
        "hit_output_ids": ",".join(output_ids),
        "hit_selected_record_ids": join_selected_record_ids(selected_rows),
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
        "hit_materialized_terminal_records": join_selected_field(
            selected_rows,
            "terminal_record",
        ),
        "hit_materialized_chain_depths": join_selected_field(
            selected_rows,
            "terminal_materialized_chain_depth",
        ),
        "hit_extension_bases": join_selected_field(selected_rows, "extension_bases"),
        "hit_gap_remaining_bases": join_selected_field(
            selected_rows,
            "gap_remaining_bases",
        ),
        "hit_read_kmer_safety_statuses": join_selected_field(
            selected_rows,
            "read_kmer_safety_status",
        ),
    }


def index_selected_rows(rows: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    by_output = {}
    for row in rows:
        for key_field in (
            "output_id",
            "output_record_name",
            "applied_id",
            "record_id",
            "candidate_id",
        ):
            key = row.get(key_field, "")
            if key and key not in by_output:
                by_output[key] = row
    return by_output


def terminal_target_rows(row: dict[str, str]) -> list[dict[str, str]]:
    hits = parse_hits(row.get("hits", ""))
    if not hits:
        return []
    out = []
    left_gap = parse_int(row.get("left_gap_bases", ""))
    right_gap = parse_int(row.get("right_gap_bases", ""))
    length = parse_int(row.get("length", ""))
    if left_gap > 0:
        out.append(
            terminal_target_row(
                row,
                "left",
                1,
                hits[0][1],
                left_gap,
                hits[0],
            )
        )
    if right_gap > 0:
        out.append(
            terminal_target_row(
                row,
                "right",
                hits[-1][2],
                length,
                right_gap,
                hits[-1],
            )
        )
    return out


def terminal_target_row(
    row: dict[str, str],
    side: str,
    gap_start: int,
    gap_end: int,
    gap_bases: int,
    hit: tuple[str, int, int, str],
) -> dict[str, str]:
    record, start, end, orientation = hit
    terminal_action = f"{side}_terminal_extend"
    return {
        "label": row.get("label", ""),
        "gene_id": row.get("gene_id", ""),
        "transcript": row.get("transcript", ""),
        "guard_roles": "",
        "status": row.get("status", ""),
        "length": row.get("length", ""),
        "interval_coverage": row.get("interval_coverage", ""),
        "kmer_coverage": row.get("kmer_coverage", ""),
        "left_gap_bases": row.get("left_gap_bases", ""),
        "right_gap_bases": row.get("right_gap_bases", ""),
        "largest_gap_bases": row.get("largest_gap_bases", ""),
        "hit_count": row.get("hit_contigs", ""),
        "terminal_side": side,
        "gap_start": str(gap_start),
        "gap_end": str(gap_end),
        "gap_bases": str(gap_bases),
        "terminal_record": record,
        "record_start": str(start),
        "record_end": str(end),
        "record_orientation": orientation,
        "terminal_action": terminal_action,
        "terminal_priority_score": terminal_priority_score(row, gap_bases),
    }


def parse_hits(hits: str) -> list[tuple[str, int, int, str]]:
    parsed = []
    for raw_hit in hits.split(";"):
        if not raw_hit:
            continue
        parts = raw_hit.split(":")
        if len(parts) != 3 or "-" not in parts[1]:
            continue
        start, end = parts[1].split("-", 1)
        parsed.append((parts[0], parse_int(start), parse_int(end), parts[2]))
    return sorted(parsed, key=lambda item: (item[1], item[2], item[0], item[3]))


def terminal_priority_score(row: dict[str, str], gap_bases: int) -> str:
    score = (
        parse_float(row.get("interval_coverage", "")) * 100.0
        + parse_float(row.get("kmer_coverage", "")) * 25.0
        + parse_int(row.get("high_coverage_partial", "")) * 10.0
        + parse_int(row.get("near_full_partial", "")) * 5.0
        - gap_bases / 100.0
    )
    return f"{score:.6f}"


def terminal_sort_key(row: dict[str, str]) -> tuple[float, int, str, str, str]:
    return (
        -parse_float(row.get("terminal_priority_score", "")),
        parse_int(row.get("gap_bases", "")),
        row.get("gene_id", ""),
        row.get("transcript", ""),
        row.get("terminal_side", ""),
    )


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
    return ",".join(row.get(field) or "" for row in rows)


def join_selected_record_ids(rows: list[dict[str, str]]) -> str:
    return ",".join(selected_record_id(row) for row in rows)


def selected_record_id(row: dict[str, str]) -> str:
    return (
        row.get("record_id", "")
        or row.get("output_record_name", "")
        or row.get("applied_id", "")
        or row.get("output_id", "")
        or row.get("candidate_id", "")
    )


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
    materialized_hit_records = [
        record_id
        for row in rows
        for record_id, depth in zip(
            split_with_empties(row.get("hit_selected_record_ids", "")),
            split_with_empties(row.get("hit_materialized_chain_depths", "")),
        )
        if record_id and depth
    ]
    read_kmer_safe_materialized_hits = [
        record_id
        for row in rows
        for record_id, safety in zip(
            split_with_empties(row.get("hit_selected_record_ids", "")),
            split_with_empties(row.get("hit_read_kmer_safety_statuses", "")),
        )
        if record_id and safety == "pass"
    ]
    max_chain_depth = max(
        (
            parse_int(depth)
            for row in rows
            for depth in split_with_empties(
                row.get("hit_materialized_chain_depths", "")
            )
        ),
        default=0,
    )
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
        "materialized_hit_records": str(len(set(materialized_hit_records))),
        "read_kmer_safe_materialized_hit_records": str(
            len(set(read_kmer_safe_materialized_hits))
        ),
        "max_hit_materialized_chain_depth": str(max_chain_depth),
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


def split_with_empties(value: str) -> list[str]:
    return value.split(",") if value else []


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
