#!/usr/bin/env python3
"""Join Swiss-Prot replay stitch audit rows to candidate evidence records."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


TRUTH_SUPPORTED_STATUSES = {"truth_contained", "contains_truth"}
TRUTH_UNCONTAINED_STATUSES = {"uncontained"}

SUMMARY_FIELDS = [
    "rows",
    "effective_longest_groups",
    "effective_shortest_groups",
    "right_outlier_groups",
    "right_outlier_records",
    "right_outlier_truth_supported_records",
    "right_outlier_truth_uncontained_records",
    "truth_safe_shortest_groups",
    "truth_unsafe_shortest_groups",
    "chosen_right_truth_supported_groups",
    "chosen_right_truth_uncontained_groups",
    "unique_right_outlier_groups",
]

RECORD_FIELDS = [
    "base_id",
    "base_bases",
    "candidate_records",
    "left_records",
    "right_records",
    "right_span_bases",
    "right_min_bases",
    "right_max_bases",
    "chosen_right_bases",
    "requested_right_policy",
    "effective_right_policy",
    "right_window_min_bases",
    "right_window_max_bases",
    "right_record_ids",
    "chosen_right_record_ids",
    "shortest_right_record_ids",
    "longest_right_record_ids",
    "right_truth_statuses",
    "chosen_right_truth_statuses",
    "shortest_right_truth_statuses",
    "longest_right_truth_statuses",
    "right_outlier_records",
    "right_outlier_record_ids",
    "right_outlier_truth_statuses",
    "right_outlier_truth_supported_records",
    "right_outlier_truth_uncontained_records",
    "truth_safe_shortest",
    "truth_unsafe_shortest",
    "chosen_right_read_terminal_suffix_trimmed_extension_bases",
    "longest_right_read_terminal_suffix_trimmed_extension_bases",
    "chosen_right_read_terminal_source_mean_cov",
    "longest_right_read_terminal_source_mean_cov",
    "chosen_right_protein_guidance_class",
    "longest_right_protein_guidance_class",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", required=True, help="stitch audit TSV")
    parser.add_argument(
        "--records",
        required=True,
        help="Swiss-Prot candidate calibration records TSV",
    )
    parser.add_argument("--out", required=True, help="single-row summary TSV")
    parser.add_argument("--records-out", help="per-stitch annotated records TSV")
    args = parser.parse_args()

    audit_rows = read_tsv(Path(args.audit))
    records_by_id = {row.get("record_id", ""): row for row in read_tsv(Path(args.records))}
    annotated = [annotate_audit_row(row, records_by_id) for row in audit_rows]
    write_tsv(Path(args.out), [summarize_rows(annotated)], SUMMARY_FIELDS)
    if args.records_out:
        write_tsv(Path(args.records_out), annotated, RECORD_FIELDS)
    return 0


def annotate_audit_row(
    row: dict[str, str],
    records_by_id: dict[str, dict[str, str]],
) -> dict[str, str]:
    right_ids = split_list(row.get("right_record_ids", ""))
    right_lengths = parse_int_list(row.get("right_bases", ""))
    chosen_right = parse_int(row.get("chosen_right_bases", ""))
    right_by_id = [(record_id, length) for record_id, length in zip(right_ids, right_lengths)]
    shortest_len = min(right_lengths) if right_lengths else 0
    longest_len = max(right_lengths) if right_lengths else 0
    chosen_ids = [record_id for record_id, length in right_by_id if length == chosen_right]
    shortest_ids = [record_id for record_id, length in right_by_id if length == shortest_len]
    longest_ids = [record_id for record_id, length in right_by_id if length == longest_len]
    outlier_ids = split_list(row.get("right_outlier_record_ids", ""))

    chosen_statuses = truth_statuses(chosen_ids, records_by_id)
    outlier_statuses = truth_statuses(outlier_ids, records_by_id)
    outlier_supported = count_statuses(outlier_statuses, TRUTH_SUPPORTED_STATUSES)
    outlier_uncontained = count_statuses(outlier_statuses, TRUTH_UNCONTAINED_STATUSES)
    truth_safe_shortest = (
        row.get("effective_right_policy", "") == "shortest"
        and bool(outlier_ids)
        and outlier_supported == 0
        and outlier_uncontained == len(outlier_ids)
        and count_statuses(chosen_statuses, TRUTH_SUPPORTED_STATUSES) > 0
    )
    truth_unsafe_shortest = (
        row.get("effective_right_policy", "") == "shortest"
        and bool(outlier_ids)
        and not truth_safe_shortest
    )

    return {
        "base_id": row.get("base_id", ""),
        "base_bases": row.get("base_bases", ""),
        "candidate_records": row.get("candidate_records", ""),
        "left_records": row.get("left_records", ""),
        "right_records": row.get("right_records", ""),
        "right_span_bases": str(max(longest_len - shortest_len, 0)),
        "right_min_bases": row.get("right_min_bases", ""),
        "right_max_bases": row.get("right_max_bases", ""),
        "chosen_right_bases": row.get("chosen_right_bases", ""),
        "requested_right_policy": row.get("requested_right_policy", ""),
        "effective_right_policy": row.get("effective_right_policy", ""),
        "right_window_min_bases": row.get("right_window_min_bases", ""),
        "right_window_max_bases": row.get("right_window_max_bases", ""),
        "right_record_ids": ",".join(right_ids),
        "chosen_right_record_ids": ",".join(chosen_ids),
        "shortest_right_record_ids": ",".join(shortest_ids),
        "longest_right_record_ids": ",".join(longest_ids),
        "right_truth_statuses": ",".join(truth_statuses(right_ids, records_by_id)),
        "chosen_right_truth_statuses": ",".join(chosen_statuses),
        "shortest_right_truth_statuses": ",".join(
            truth_statuses(shortest_ids, records_by_id)
        ),
        "longest_right_truth_statuses": ",".join(
            truth_statuses(longest_ids, records_by_id)
        ),
        "right_outlier_records": row.get("right_outlier_records", ""),
        "right_outlier_record_ids": ",".join(outlier_ids),
        "right_outlier_truth_statuses": ",".join(outlier_statuses),
        "right_outlier_truth_supported_records": str(outlier_supported),
        "right_outlier_truth_uncontained_records": str(outlier_uncontained),
        "truth_safe_shortest": bool_text(truth_safe_shortest),
        "truth_unsafe_shortest": bool_text(truth_unsafe_shortest),
        "chosen_right_read_terminal_suffix_trimmed_extension_bases": join_record_field(
            chosen_ids, records_by_id, "read_terminal_suffix_trimmed_extension_bases"
        ),
        "longest_right_read_terminal_suffix_trimmed_extension_bases": join_record_field(
            longest_ids, records_by_id, "read_terminal_suffix_trimmed_extension_bases"
        ),
        "chosen_right_read_terminal_source_mean_cov": join_record_field(
            chosen_ids, records_by_id, "read_terminal_source_mean_cov"
        ),
        "longest_right_read_terminal_source_mean_cov": join_record_field(
            longest_ids, records_by_id, "read_terminal_source_mean_cov"
        ),
        "chosen_right_protein_guidance_class": join_record_field(
            chosen_ids, records_by_id, "protein_guidance_class"
        ),
        "longest_right_protein_guidance_class": join_record_field(
            longest_ids, records_by_id, "protein_guidance_class"
        ),
    }


def summarize_rows(rows: list[dict[str, str]]) -> dict[str, str]:
    outlier_rows = [row for row in rows if parse_int(row.get("right_outlier_records", "")) > 0]
    return {
        "rows": str(len(rows)),
        "effective_longest_groups": str(
            sum(1 for row in rows if row.get("effective_right_policy") == "longest")
        ),
        "effective_shortest_groups": str(
            sum(1 for row in rows if row.get("effective_right_policy") == "shortest")
        ),
        "right_outlier_groups": str(len(outlier_rows)),
        "right_outlier_records": str(
            sum(parse_int(row.get("right_outlier_records", "")) for row in rows)
        ),
        "right_outlier_truth_supported_records": str(
            sum(
                parse_int(row.get("right_outlier_truth_supported_records", ""))
                for row in rows
            )
        ),
        "right_outlier_truth_uncontained_records": str(
            sum(
                parse_int(row.get("right_outlier_truth_uncontained_records", ""))
                for row in rows
            )
        ),
        "truth_safe_shortest_groups": str(
            sum(1 for row in rows if row.get("truth_safe_shortest") == "true")
        ),
        "truth_unsafe_shortest_groups": str(
            sum(1 for row in rows if row.get("truth_unsafe_shortest") == "true")
        ),
        "chosen_right_truth_supported_groups": str(
            sum(
                1
                for row in rows
                if any(
                    status in TRUTH_SUPPORTED_STATUSES
                    for status in split_list(row.get("chosen_right_truth_statuses", ""))
                )
            )
        ),
        "chosen_right_truth_uncontained_groups": str(
            sum(
                1
                for row in rows
                if any(
                    status in TRUTH_UNCONTAINED_STATUSES
                    for status in split_list(row.get("chosen_right_truth_statuses", ""))
                )
            )
        ),
        "unique_right_outlier_groups": str(
            sum(1 for row in rows if parse_int(row.get("right_outlier_records", "")) == 1)
        ),
    }


def truth_statuses(
    record_ids: list[str],
    records_by_id: dict[str, dict[str, str]],
) -> list[str]:
    return [records_by_id.get(record_id, {}).get("truth_status", "") for record_id in record_ids]


def count_statuses(statuses: list[str], wanted: set[str]) -> int:
    return sum(1 for status in statuses if status in wanted)


def join_record_field(
    record_ids: list[str],
    records_by_id: dict[str, dict[str, str]],
    field: str,
) -> str:
    return ",".join(records_by_id.get(record_id, {}).get(field, "") for record_id in record_ids)


def split_list(value: str) -> list[str]:
    return [item for item in value.split(",") if item]


def parse_int_list(value: str) -> list[int]:
    return [parse_int(item) for item in split_list(value)]


def parse_int(value: str | None) -> int:
    try:
        return int(str(value or "0"))
    except ValueError:
        return 0


def bool_text(value: bool) -> str:
    return "true" if value else "false"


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
