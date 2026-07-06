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
    "left_effective_longest_groups",
    "left_effective_shortest_groups",
    "left_outlier_groups",
    "left_outlier_records",
    "left_outlier_truth_supported_records",
    "left_outlier_truth_uncontained_records",
    "left_truth_safe_shortest_groups",
    "left_truth_unsafe_shortest_groups",
    "chosen_left_truth_supported_groups",
    "chosen_left_truth_uncontained_groups",
    "unique_left_outlier_groups",
]

RECOMMENDATION_FIELDS = [
    "side",
    "recommended",
    "recommendation_status",
    "recommendation_reason",
    "safe_shortest_groups",
    "unsafe_shortest_groups",
    "outlier_records",
    "outlier_truth_supported_records",
    "outlier_truth_uncontained_records",
    "chosen_truth_supported_groups",
    "window_min_bases",
    "window_max_bases",
    "compare_arg",
    "panel_arg",
]

RECORD_FIELDS = [
    "base_id",
    "base_bases",
    "candidate_records",
    "left_records",
    "right_records",
    "left_span_bases",
    "left_min_bases",
    "left_max_bases",
    "chosen_left_bases",
    "requested_left_policy",
    "effective_left_policy",
    "left_window_min_bases",
    "left_window_max_bases",
    "left_record_ids",
    "chosen_left_record_ids",
    "shortest_left_record_ids",
    "longest_left_record_ids",
    "left_truth_statuses",
    "chosen_left_truth_statuses",
    "shortest_left_truth_statuses",
    "longest_left_truth_statuses",
    "left_outlier_records",
    "left_outlier_record_ids",
    "left_outlier_truth_statuses",
    "left_outlier_truth_supported_records",
    "left_outlier_truth_uncontained_records",
    "left_truth_safe_shortest",
    "left_truth_unsafe_shortest",
    "chosen_left_read_terminal_prefix_trimmed_extension_bases",
    "longest_left_read_terminal_prefix_trimmed_extension_bases",
    "chosen_left_read_terminal_source_mean_cov",
    "longest_left_read_terminal_source_mean_cov",
    "chosen_left_protein_guidance_class",
    "longest_left_protein_guidance_class",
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
    "right_truth_safe_shortest",
    "right_truth_unsafe_shortest",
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
    parser.add_argument(
        "--recommendation-out",
        help="optional side-level recommendation TSV for safe terminal-window policies",
    )
    args = parser.parse_args()

    audit_rows = read_tsv(Path(args.audit))
    records_by_id = {row.get("record_id", ""): row for row in read_tsv(Path(args.records))}
    annotated = [annotate_audit_row(row, records_by_id) for row in audit_rows]
    summary = summarize_rows(annotated)
    write_tsv(Path(args.out), [summary], SUMMARY_FIELDS)
    if args.records_out:
        write_tsv(Path(args.records_out), annotated, RECORD_FIELDS)
    if args.recommendation_out:
        write_tsv(
            Path(args.recommendation_out),
            recommendation_rows(annotated, summary),
            RECOMMENDATION_FIELDS,
        )
    return 0


def annotate_audit_row(
    row: dict[str, str],
    records_by_id: dict[str, dict[str, str]],
) -> dict[str, str]:
    left = flank_annotation(
        row,
        records_by_id,
        side="left",
        terminal_proxy_field="read_terminal_prefix_trimmed_extension_bases",
        default_policy="longest",
    )
    right = flank_annotation(
        row,
        records_by_id,
        side="right",
        terminal_proxy_field="read_terminal_suffix_trimmed_extension_bases",
        default_policy="longest",
    )

    return {
        "base_id": row.get("base_id", ""),
        "base_bases": row.get("base_bases", ""),
        "candidate_records": row.get("candidate_records", ""),
        "left_records": row.get("left_records", ""),
        "right_records": row.get("right_records", ""),
        **left,
        **right,
        "truth_safe_shortest": right["right_truth_safe_shortest"],
        "truth_unsafe_shortest": right["right_truth_unsafe_shortest"],
    }


def flank_annotation(
    row: dict[str, str],
    records_by_id: dict[str, dict[str, str]],
    *,
    side: str,
    terminal_proxy_field: str,
    default_policy: str,
) -> dict[str, str]:
    ids = split_list(row.get(f"{side}_record_ids", ""))
    lengths = parse_int_list(row.get(f"{side}_bases", ""))
    chosen = parse_int(row.get(f"chosen_{side}_bases", ""))
    by_id = [(record_id, length) for record_id, length in zip(ids, lengths)]
    shortest_len = min(lengths) if lengths else 0
    longest_len = max(lengths) if lengths else 0
    chosen_ids = [record_id for record_id, length in by_id if length == chosen]
    shortest_ids = [record_id for record_id, length in by_id if length == shortest_len]
    longest_ids = [record_id for record_id, length in by_id if length == longest_len]
    outlier_ids = split_list(row.get(f"{side}_outlier_record_ids", ""))
    requested_policy = row.get(f"requested_{side}_policy", "") or default_policy
    effective_policy = row.get(f"effective_{side}_policy", "") or default_policy

    chosen_statuses = truth_statuses(chosen_ids, records_by_id)
    outlier_statuses = truth_statuses(outlier_ids, records_by_id)
    outlier_supported = count_statuses(outlier_statuses, TRUTH_SUPPORTED_STATUSES)
    outlier_uncontained = count_statuses(outlier_statuses, TRUTH_UNCONTAINED_STATUSES)
    truth_safe_shortest = (
        effective_policy == "shortest"
        and bool(outlier_ids)
        and outlier_supported == 0
        and outlier_uncontained == len(outlier_ids)
        and count_statuses(chosen_statuses, TRUTH_SUPPORTED_STATUSES) > 0
    )
    truth_unsafe_shortest = (
        effective_policy == "shortest"
        and bool(outlier_ids)
        and not truth_safe_shortest
    )
    proxy_label = "prefix" if side == "left" else "suffix"
    return {
        f"{side}_span_bases": str(max(longest_len - shortest_len, 0)),
        f"{side}_min_bases": row.get(f"{side}_min_bases", "") or str(shortest_len),
        f"{side}_max_bases": row.get(f"{side}_max_bases", "") or str(longest_len),
        f"chosen_{side}_bases": row.get(f"chosen_{side}_bases", ""),
        f"requested_{side}_policy": requested_policy,
        f"effective_{side}_policy": effective_policy,
        f"{side}_window_min_bases": row.get(f"{side}_window_min_bases", ""),
        f"{side}_window_max_bases": row.get(f"{side}_window_max_bases", ""),
        f"{side}_record_ids": ",".join(ids),
        f"chosen_{side}_record_ids": ",".join(chosen_ids),
        f"shortest_{side}_record_ids": ",".join(shortest_ids),
        f"longest_{side}_record_ids": ",".join(longest_ids),
        f"{side}_truth_statuses": ",".join(truth_statuses(ids, records_by_id)),
        f"chosen_{side}_truth_statuses": ",".join(chosen_statuses),
        f"shortest_{side}_truth_statuses": ",".join(
            truth_statuses(shortest_ids, records_by_id)
        ),
        f"longest_{side}_truth_statuses": ",".join(
            truth_statuses(longest_ids, records_by_id)
        ),
        f"{side}_outlier_records": row.get(f"{side}_outlier_records", "") or str(
            len(outlier_ids)
        ),
        f"{side}_outlier_record_ids": ",".join(outlier_ids),
        f"{side}_outlier_truth_statuses": ",".join(outlier_statuses),
        f"{side}_outlier_truth_supported_records": str(outlier_supported),
        f"{side}_outlier_truth_uncontained_records": str(outlier_uncontained),
        f"{side}_truth_safe_shortest": bool_text(truth_safe_shortest),
        f"{side}_truth_unsafe_shortest": bool_text(truth_unsafe_shortest),
        f"chosen_{side}_read_terminal_{proxy_label}_trimmed_extension_bases": (
            join_record_field(chosen_ids, records_by_id, terminal_proxy_field)
        ),
        f"longest_{side}_read_terminal_{proxy_label}_trimmed_extension_bases": (
            join_record_field(longest_ids, records_by_id, terminal_proxy_field)
        ),
        f"chosen_{side}_read_terminal_source_mean_cov": join_record_field(
            chosen_ids, records_by_id, "read_terminal_source_mean_cov"
        ),
        f"longest_{side}_read_terminal_source_mean_cov": join_record_field(
            longest_ids, records_by_id, "read_terminal_source_mean_cov"
        ),
        f"chosen_{side}_protein_guidance_class": join_record_field(
            chosen_ids, records_by_id, "protein_guidance_class"
        ),
        f"longest_{side}_protein_guidance_class": join_record_field(
            longest_ids, records_by_id, "protein_guidance_class"
        ),
    }


def summarize_rows(rows: list[dict[str, str]]) -> dict[str, str]:
    outlier_rows = [row for row in rows if parse_int(row.get("right_outlier_records", "")) > 0]
    left_outlier_rows = [
        row for row in rows if parse_int(row.get("left_outlier_records", "")) > 0
    ]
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
        "left_effective_longest_groups": str(
            sum(1 for row in rows if row.get("effective_left_policy") == "longest")
        ),
        "left_effective_shortest_groups": str(
            sum(1 for row in rows if row.get("effective_left_policy") == "shortest")
        ),
        "left_outlier_groups": str(len(left_outlier_rows)),
        "left_outlier_records": str(
            sum(parse_int(row.get("left_outlier_records", "")) for row in rows)
        ),
        "left_outlier_truth_supported_records": str(
            sum(
                parse_int(row.get("left_outlier_truth_supported_records", ""))
                for row in rows
            )
        ),
        "left_outlier_truth_uncontained_records": str(
            sum(
                parse_int(row.get("left_outlier_truth_uncontained_records", ""))
                for row in rows
            )
        ),
        "left_truth_safe_shortest_groups": str(
            sum(1 for row in rows if row.get("left_truth_safe_shortest") == "true")
        ),
        "left_truth_unsafe_shortest_groups": str(
            sum(1 for row in rows if row.get("left_truth_unsafe_shortest") == "true")
        ),
        "chosen_left_truth_supported_groups": str(
            sum(
                1
                for row in rows
                if any(
                    status in TRUTH_SUPPORTED_STATUSES
                    for status in split_list(row.get("chosen_left_truth_statuses", ""))
                )
            )
        ),
        "chosen_left_truth_uncontained_groups": str(
            sum(
                1
                for row in rows
                if any(
                    status in TRUTH_UNCONTAINED_STATUSES
                    for status in split_list(row.get("chosen_left_truth_statuses", ""))
                )
            )
        ),
        "unique_left_outlier_groups": str(
            sum(1 for row in rows if parse_int(row.get("left_outlier_records", "")) == 1)
        ),
    }


def recommendation_rows(
    rows: list[dict[str, str]],
    summary: dict[str, str],
) -> list[dict[str, str]]:
    return [
        recommendation_row("left", rows, summary),
        recommendation_row("right", rows, summary),
    ]


def recommendation_row(
    side: str,
    rows: list[dict[str, str]],
    summary: dict[str, str],
) -> dict[str, str]:
    safe_rows = [
        row for row in rows if row.get(f"{side}_truth_safe_shortest") == "true"
    ]
    safe_groups = parse_int(summary_value_for_side(summary, side, "safe_shortest"))
    unsafe_groups = parse_int(summary_value_for_side(summary, side, "unsafe_shortest"))
    outlier_records = parse_int(summary_value_for_side(summary, side, "outlier_records"))
    outlier_supported = parse_int(
        summary_value_for_side(summary, side, "outlier_truth_supported")
    )
    outlier_uncontained = parse_int(
        summary_value_for_side(summary, side, "outlier_truth_uncontained")
    )
    chosen_supported = parse_int(
        summary_value_for_side(summary, side, "chosen_truth_supported")
    )
    window_min, window_max = safe_window_bounds(side, safe_rows)
    recommended = safe_groups > 0 and unsafe_groups == 0
    if recommended:
        status = "recommended"
        reason = "truth_safe_shortest_without_truth_unsafe_shortest"
        compare_arg = terminal_window_compare_arg(side, window_min, window_max)
    elif unsafe_groups > 0:
        status = "rejected"
        reason = "truth_unsafe_shortest_present"
        compare_arg = ""
    else:
        status = "no_recommendation"
        reason = "no_truth_safe_shortest_groups"
        compare_arg = ""
    return {
        "side": side,
        "recommended": bool_text(recommended),
        "recommendation_status": status,
        "recommendation_reason": reason,
        "safe_shortest_groups": str(safe_groups),
        "unsafe_shortest_groups": str(unsafe_groups),
        "outlier_records": str(outlier_records),
        "outlier_truth_supported_records": str(outlier_supported),
        "outlier_truth_uncontained_records": str(outlier_uncontained),
        "chosen_truth_supported_groups": str(chosen_supported),
        "window_min_bases": str(window_min) if window_min else "",
        "window_max_bases": str(window_max) if window_max else "",
        "compare_arg": compare_arg,
        "panel_arg": compare_arg,
    }


def summary_value_for_side(summary: dict[str, str], side: str, metric: str) -> str:
    if side == "left":
        keys = {
            "safe_shortest": "left_truth_safe_shortest_groups",
            "unsafe_shortest": "left_truth_unsafe_shortest_groups",
            "outlier_records": "left_outlier_records",
            "outlier_truth_supported": "left_outlier_truth_supported_records",
            "outlier_truth_uncontained": "left_outlier_truth_uncontained_records",
            "chosen_truth_supported": "chosen_left_truth_supported_groups",
        }
    elif side == "right":
        keys = {
            "safe_shortest": "truth_safe_shortest_groups",
            "unsafe_shortest": "truth_unsafe_shortest_groups",
            "outlier_records": "right_outlier_records",
            "outlier_truth_supported": "right_outlier_truth_supported_records",
            "outlier_truth_uncontained": "right_outlier_truth_uncontained_records",
            "chosen_truth_supported": "chosen_right_truth_supported_groups",
        }
    else:
        raise SystemExit(f"unsupported stitch side: {side}")
    return summary.get(keys[metric], "")


def safe_window_bounds(side: str, rows: list[dict[str, str]]) -> tuple[int, int]:
    if not rows:
        return 0, 0
    min_values = [
        parse_int(row.get(f"{side}_min_bases", ""))
        for row in rows
        if parse_int(row.get(f"{side}_min_bases", "")) > 0
    ]
    max_values = [
        parse_int(row.get(f"{side}_max_bases", ""))
        for row in rows
        if parse_int(row.get(f"{side}_max_bases", "")) > 0
    ]
    return (min(min_values) if min_values else 0, max(max_values) if max_values else 0)


def terminal_window_compare_arg(side: str, window_min: int, window_max: int) -> str:
    parts = [
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks",
        f"--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-{side}-policy",
        "shortest-if-terminal-window",
    ]
    if window_min:
        parts.extend(
            [
                f"--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-{side}-window-min-bases",
                str(window_min),
            ]
        )
    if window_max:
        parts.extend(
            [
                f"--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-{side}-window-max-bases",
                str(window_max),
            ]
        )
    return " ".join(parts)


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
