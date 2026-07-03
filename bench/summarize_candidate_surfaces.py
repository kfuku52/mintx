#!/usr/bin/env python3
"""Summarize candidate TSV surfaces across partial-to-full generators."""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter
from pathlib import Path


TRUTH_SUPPORTED_STATUSES = {"truth_contained", "contains_truth"}
TRUTH_UNCONTAINED_STATUSES = {"uncontained"}
TRUTH_CLASSES = {"truth_supported", "truth_uncontained", "truth_unknown"}
POSITIVE_STATUSES = {
    "accepted",
    "applied",
    "appended",
    "materialized",
    "pass",
    "passed",
    "rescued",
    "selected",
    "selected_similar",
    "terminal_supported",
    "union_candidate",
    "anchor_union_candidate",
}
REJECTED_STATUSES = {
    "duplicate_rejected",
    "existing_contained_rejected",
    "fit_rejected",
    "guard_rejected",
    "missing_mate",
    "no_containment_rejected",
    "no_terminal_overlap",
    "novelty_rejected",
    "selection_rejected",
    "support_rejected",
    "terminal_rejected",
}

EXISTING_CONTAINER_ID_FIELDS = ["container_idx"]
EXISTING_CONTAINER_COUNT_FIELDS = [
    "candidate_contained_by_same_component_records",
    "sequence_after_contained_by_same_component_records",
    "contained_by_same_component_records",
]
ABSORBS_EXISTING_PARTIAL_COUNT_FIELDS = [
    "candidate_contains_same_component_records",
    "sequence_after_contains_same_component_records",
    "effect_same_component_records",
]
BOUNDARY_CONTAINER_SOURCE_COUNT_FIELDS = ["boundary_container_records"]
EXTENSION_BASE_FIELDS = [
    "extension_bases",
    "trimmed_extension_bases",
    "applied_total_extension_bases",
    "added_bases",
    "terminal_restore_bases",
]
TERMINAL_GAP_FIELDS = ["terminal_truth_gap_bases"]

SUMMARY_FIELDS = [
    "label",
    "source",
    "records",
    "positive_records",
    "rejected_records",
    "unknown_status_records",
    "truth_evaluated_records",
    "truth_supported_records",
    "truth_uncontained_records",
    "truth_unknown_records",
    "existing_container_records",
    "non_existing_container_records",
    "absorbs_existing_partial_records",
    "boundary_container_source_records",
    "truth_supported_existing_container_records",
    "truth_uncontained_existing_container_records",
    "truth_supported_non_existing_container_records",
    "truth_uncontained_non_existing_container_records",
    "positive_truth_supported_non_existing_container_records",
    "rejected_truth_supported_non_existing_container_records",
    "unknown_status_truth_supported_non_existing_container_records",
    "positive_truth_uncontained_non_existing_container_records",
    "rejected_truth_uncontained_non_existing_container_records",
    "truth_supported_absorbs_existing_partial_records",
    "truth_uncontained_absorbs_existing_partial_records",
    "truth_supported_non_existing_container_fraction",
    "truth_supported_to_uncontained_non_existing_container_ratio",
    "extension_bases_sum",
    "truth_supported_non_existing_container_extension_bases_sum",
    "rejected_truth_supported_non_existing_container_extension_bases_sum",
    "terminal_truth_gap_bases_sum",
    "truth_supported_non_existing_container_terminal_truth_gap_bases_sum",
    "status_counts",
    "truth_status_counts",
    "existing_container_signal_counts",
    "absorbs_existing_partial_signal_counts",
]

RECORD_FIELDS = [
    "label",
    "source",
    "row_index",
    "record",
    "status",
    "status_class",
    "truth_status",
    "truth_class",
    "existing_container",
    "existing_container_signal",
    "non_existing_container",
    "absorbs_existing_partial",
    "absorbs_existing_partial_signal",
    "boundary_container_source",
    "extension_bases",
    "terminal_truth_gap_bases",
    "record_idx",
    "record_path",
    "component_id",
    "side",
]

RECOMMENDATION_FIELDS = [
    "label",
    "source",
    "recommended",
    "recommendation_status",
    "recommendation_reason",
    "truth_supported_non_existing_container_records",
    "truth_uncontained_non_existing_container_records",
    "rejected_truth_supported_non_existing_container_records",
    "absorbs_existing_partial_records",
    "truth_supported_absorbs_existing_partial_records",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "candidate_tsvs",
        nargs="+",
        help="candidate TSV path, or LABEL=PATH to control the output label",
    )
    parser.add_argument("--out", type=Path, required=True, help="summary TSV")
    parser.add_argument(
        "--records-out",
        type=Path,
        help="optional normalized per-record TSV for auditing classifications",
    )
    parser.add_argument(
        "--recommendation-out",
        type=Path,
        help="optional source-level recommendation TSV",
    )
    parser.add_argument(
        "--min-truth-supported-non-existing-container-records",
        type=int,
        default=1,
        help="minimum diagnostic truth-supported non-existing-container rows",
    )
    parser.add_argument(
        "--max-truth-uncontained-non-existing-container-records",
        type=int,
        help="optional maximum diagnostic truth-uncontained non-existing-container rows",
    )
    args = parser.parse_args()

    summaries = []
    normalized_records = []
    for spec in args.candidate_tsvs:
        label, path = parse_spec(spec)
        records = normalize_records(label, path)
        summaries.append(summarize_records(label, path, records))
        normalized_records.extend(records)

    write_tsv(args.out, summaries, SUMMARY_FIELDS)
    if args.records_out:
        write_tsv(args.records_out, normalized_records, RECORD_FIELDS)
    if args.recommendation_out:
        write_tsv(
            args.recommendation_out,
            recommendation_rows(
                summaries,
                min_truth_supported=args.min_truth_supported_non_existing_container_records,
                max_truth_uncontained=args.max_truth_uncontained_non_existing_container_records,
            ),
            RECOMMENDATION_FIELDS,
        )
    print(args.out)
    if args.records_out:
        print(args.records_out)
    if args.recommendation_out:
        print(args.recommendation_out)
    return 0


def parse_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if not label or not raw_path:
            raise SystemExit(f"candidate TSV spec must be LABEL=PATH: {spec}")
        return label, Path(raw_path)
    path = Path(spec)
    return path.stem, path


def normalize_records(label: str, path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return [
            normalize_record(label, path, row, row_index)
            for row_index, row in enumerate(reader, start=1)
        ]


def normalize_record(
    label: str,
    path: Path,
    row: dict[str, str],
    row_index: int,
) -> dict[str, str]:
    status = infer_status(row)
    status_class = infer_status_class(row, status)
    truth_status, truth_class = infer_truth(row)
    existing_container, existing_signals = signal_present(
        row,
        id_fields=EXISTING_CONTAINER_ID_FIELDS,
        count_fields=EXISTING_CONTAINER_COUNT_FIELDS,
    )
    absorbs_existing, absorbs_signals = signal_present(
        row,
        count_fields=ABSORBS_EXISTING_PARTIAL_COUNT_FIELDS,
    )
    boundary_source, _boundary_signals = signal_present(
        row,
        count_fields=BOUNDARY_CONTAINER_SOURCE_COUNT_FIELDS,
    )
    extension_bases = first_numeric_text(row, EXTENSION_BASE_FIELDS)
    terminal_gap_bases = first_numeric_text(row, TERMINAL_GAP_FIELDS)

    return {
        "label": label,
        "source": str(path),
        "row_index": str(row_index),
        "record": infer_record_id(row, row_index),
        "status": status,
        "status_class": status_class,
        "truth_status": truth_status,
        "truth_class": truth_class,
        "existing_container": bool_text(existing_container),
        "existing_container_signal": ";".join(existing_signals),
        "non_existing_container": bool_text(not existing_container),
        "absorbs_existing_partial": bool_text(absorbs_existing),
        "absorbs_existing_partial_signal": ";".join(absorbs_signals),
        "boundary_container_source": bool_text(boundary_source),
        "extension_bases": extension_bases,
        "terminal_truth_gap_bases": terminal_gap_bases,
        "record_idx": clean(row.get("record_idx")),
        "record_path": clean(row.get("record_path")),
        "component_id": clean(row.get("component_id")),
        "side": clean(row.get("side")),
    }


def infer_record_id(row: dict[str, str], row_index: int) -> str:
    for field in (
        "candidate_id",
        "applied_id",
        "record",
        "record_id",
        "path",
        "record_path",
        "record_idx",
    ):
        value = clean(row.get(field))
        if value:
            return value
    return str(row_index)


def infer_status(row: dict[str, str]) -> str:
    candidate_status = clean(row.get("candidate_status"))
    if candidate_status:
        return candidate_status
    if clean(row.get("applied_id")) or clean(row.get("applied_is_final_step")):
        return "applied"
    status = clean(row.get("status"))
    if status and status not in TRUTH_SUPPORTED_STATUSES | TRUTH_UNCONTAINED_STATUSES:
        return status
    for field in ("novelty_status", "raw_status"):
        value = clean(row.get(field))
        if value and value not in {"not_required", "unknown"}:
            return value
    return "unknown"


def infer_status_class(row: dict[str, str], status: str) -> str:
    existing = clean(row.get("status_class")).lower()
    if existing in {"positive", "rejected", "unknown"}:
        return existing
    normalized = status.lower()
    if normalized in POSITIVE_STATUSES:
        return "positive"
    if (
        normalized in REJECTED_STATUSES
        or normalized.endswith("_rejected")
        or normalized.startswith("missing")
        or normalized.startswith("no_")
    ):
        return "rejected"
    return "unknown"


def infer_truth(row: dict[str, str]) -> tuple[str, str]:
    truth_status = clean(row.get("truth_status"))
    truth_class = clean(row.get("truth_class"))
    if truth_status:
        inferred = truth_class_from_status(truth_status)
        if truth_class not in TRUTH_CLASSES:
            truth_class = inferred
        return truth_status, truth_class or "truth_unknown"
    if truth_class in TRUTH_CLASSES:
        return "", truth_class
    status = clean(row.get("status"))
    if status in TRUTH_SUPPORTED_STATUSES | TRUTH_UNCONTAINED_STATUSES:
        return status, truth_class_from_status(status)
    if parse_bool(row.get("contained_in_truth")):
        return "truth_contained", "truth_supported"
    if parse_bool(row.get("contains_truth")):
        return "contains_truth", "truth_supported"
    if clean(row.get("contained_truth_transcripts")):
        return "contains_truth", "truth_supported"
    return "", "truth_unknown"


def truth_class_from_status(status: str) -> str:
    status = status.strip()
    if status in TRUTH_SUPPORTED_STATUSES:
        return "truth_supported"
    if status in TRUTH_UNCONTAINED_STATUSES:
        return "truth_uncontained"
    return "truth_unknown"


def signal_present(
    row: dict[str, str],
    *,
    id_fields: list[str] | None = None,
    count_fields: list[str] | None = None,
) -> tuple[bool, list[str]]:
    signals = []
    for field in id_fields or []:
        value = clean(row.get(field))
        if value:
            signals.append(field)
    for field in count_fields or []:
        value = numeric_value(row.get(field))
        if value is not None and value > 0:
            signals.append(field)
    return bool(signals), signals


def summarize_records(
    label: str,
    path: Path,
    records: list[dict[str, str]],
) -> dict[str, str]:
    status_counts = Counter(row["status"] for row in records)
    truth_status_counts = Counter(row["truth_status"] or row["truth_class"] for row in records)
    existing_signal_counts = signal_counter(records, "existing_container_signal")
    absorbs_signal_counts = signal_counter(records, "absorbs_existing_partial_signal")

    positive = [row for row in records if row["status_class"] == "positive"]
    rejected = [row for row in records if row["status_class"] == "rejected"]
    unknown_status = [row for row in records if row["status_class"] == "unknown"]
    truth_supported = [row for row in records if row["truth_class"] == "truth_supported"]
    truth_uncontained = [row for row in records if row["truth_class"] == "truth_uncontained"]
    truth_unknown = [row for row in records if row["truth_class"] == "truth_unknown"]
    existing_container = [row for row in records if row["existing_container"] == "true"]
    non_existing_container = [
        row for row in records if row["non_existing_container"] == "true"
    ]
    absorbs_existing = [
        row for row in records if row["absorbs_existing_partial"] == "true"
    ]
    boundary_source = [row for row in records if row["boundary_container_source"] == "true"]

    ts_non_existing = [
        row
        for row in non_existing_container
        if row["truth_class"] == "truth_supported"
    ]
    tu_non_existing = [
        row
        for row in non_existing_container
        if row["truth_class"] == "truth_uncontained"
    ]
    rejected_ts_non_existing = [
        row for row in ts_non_existing if row["status_class"] == "rejected"
    ]
    denominator = len(ts_non_existing) + len(tu_non_existing)

    return {
        "label": label,
        "source": str(path),
        "records": str(len(records)),
        "positive_records": str(len(positive)),
        "rejected_records": str(len(rejected)),
        "unknown_status_records": str(len(unknown_status)),
        "truth_evaluated_records": str(len(truth_supported) + len(truth_uncontained)),
        "truth_supported_records": str(len(truth_supported)),
        "truth_uncontained_records": str(len(truth_uncontained)),
        "truth_unknown_records": str(len(truth_unknown)),
        "existing_container_records": str(len(existing_container)),
        "non_existing_container_records": str(len(non_existing_container)),
        "absorbs_existing_partial_records": str(len(absorbs_existing)),
        "boundary_container_source_records": str(len(boundary_source)),
        "truth_supported_existing_container_records": str(
            count_by(existing_container, "truth_class", "truth_supported")
        ),
        "truth_uncontained_existing_container_records": str(
            count_by(existing_container, "truth_class", "truth_uncontained")
        ),
        "truth_supported_non_existing_container_records": str(len(ts_non_existing)),
        "truth_uncontained_non_existing_container_records": str(len(tu_non_existing)),
        "positive_truth_supported_non_existing_container_records": str(
            count_by(ts_non_existing, "status_class", "positive")
        ),
        "rejected_truth_supported_non_existing_container_records": str(
            len(rejected_ts_non_existing)
        ),
        "unknown_status_truth_supported_non_existing_container_records": str(
            count_by(ts_non_existing, "status_class", "unknown")
        ),
        "positive_truth_uncontained_non_existing_container_records": str(
            count_by(tu_non_existing, "status_class", "positive")
        ),
        "rejected_truth_uncontained_non_existing_container_records": str(
            count_by(tu_non_existing, "status_class", "rejected")
        ),
        "truth_supported_absorbs_existing_partial_records": str(
            count_by(absorbs_existing, "truth_class", "truth_supported")
        ),
        "truth_uncontained_absorbs_existing_partial_records": str(
            count_by(absorbs_existing, "truth_class", "truth_uncontained")
        ),
        "truth_supported_non_existing_container_fraction": format_float(
            len(ts_non_existing) / denominator if denominator else math.nan
        ),
        "truth_supported_to_uncontained_non_existing_container_ratio": format_float(
            len(ts_non_existing) / len(tu_non_existing)
            if tu_non_existing
            else (math.inf if ts_non_existing else math.nan)
        ),
        "extension_bases_sum": str(sum_numeric(records, "extension_bases")),
        "truth_supported_non_existing_container_extension_bases_sum": str(
            sum_numeric(ts_non_existing, "extension_bases")
        ),
        "rejected_truth_supported_non_existing_container_extension_bases_sum": str(
            sum_numeric(rejected_ts_non_existing, "extension_bases")
        ),
        "terminal_truth_gap_bases_sum": str(
            sum_numeric(records, "terminal_truth_gap_bases")
        ),
        "truth_supported_non_existing_container_terminal_truth_gap_bases_sum": str(
            sum_numeric(ts_non_existing, "terminal_truth_gap_bases")
        ),
        "status_counts": counter_text(status_counts),
        "truth_status_counts": counter_text(truth_status_counts),
        "existing_container_signal_counts": counter_text(existing_signal_counts),
        "absorbs_existing_partial_signal_counts": counter_text(absorbs_signal_counts),
    }


def recommendation_rows(
    summaries: list[dict[str, str]],
    *,
    min_truth_supported: int,
    max_truth_uncontained: int | None,
) -> list[dict[str, str]]:
    rows = []
    for summary in summaries:
        supported = parse_int(
            summary["truth_supported_non_existing_container_records"]
        )
        uncontained = parse_int(
            summary["truth_uncontained_non_existing_container_records"]
        )
        enough_supported = supported >= min_truth_supported
        within_uncontained = (
            max_truth_uncontained is None or uncontained <= max_truth_uncontained
        )
        if not enough_supported:
            status = "no_surface"
            reason = "truth_supported_non_existing_container_below_min"
        elif not within_uncontained:
            status = "surface_present_uncontained_above_max"
            reason = "truth_uncontained_non_existing_container_above_max"
        else:
            status = "surface_present"
            reason = "truth_supported_non_existing_container_rows_available"
        rows.append(
            {
                "label": summary["label"],
                "source": summary["source"],
                "recommended": bool_text(enough_supported and within_uncontained),
                "recommendation_status": status,
                "recommendation_reason": reason,
                "truth_supported_non_existing_container_records": str(supported),
                "truth_uncontained_non_existing_container_records": str(uncontained),
                "rejected_truth_supported_non_existing_container_records": summary[
                    "rejected_truth_supported_non_existing_container_records"
                ],
                "absorbs_existing_partial_records": summary[
                    "absorbs_existing_partial_records"
                ],
                "truth_supported_absorbs_existing_partial_records": summary[
                    "truth_supported_absorbs_existing_partial_records"
                ],
            }
        )
    return sorted(
        rows,
        key=lambda row: (
            row["recommended"] != "true",
            -parse_int(row["truth_supported_non_existing_container_records"]),
            parse_int(row["truth_uncontained_non_existing_container_records"]),
            row["label"],
        ),
    )


def signal_counter(records: list[dict[str, str]], field: str) -> Counter[str]:
    counts: Counter[str] = Counter()
    for row in records:
        for value in row[field].split(";"):
            if value:
                counts[value] += 1
    return counts


def count_by(rows: list[dict[str, str]], field: str, value: str) -> int:
    return sum(row.get(field, "") == value for row in rows)


def sum_numeric(rows: list[dict[str, str]], field: str) -> int:
    total = 0
    for row in rows:
        value = numeric_value(row.get(field))
        if value is not None:
            total += int(value)
    return total


def first_numeric_text(row: dict[str, str], fields: list[str]) -> str:
    for field in fields:
        value = clean(row.get(field))
        if value and numeric_value(value) is not None:
            return integer_text(value)
    return "0"


def parse_bool(value: str | None) -> bool:
    value = clean(value).lower()
    return value in {"1", "true", "t", "yes", "y"}


def parse_int(value: str | None) -> int:
    number = numeric_value(value)
    return int(number) if number is not None else 0


def numeric_value(value: str | None) -> float | None:
    value = clean(value)
    if not value:
        return None
    try:
        number = float(value)
    except ValueError:
        return None
    if math.isnan(number):
        return None
    return number


def integer_text(value: str) -> str:
    number = numeric_value(value)
    if number is None:
        return "0"
    return str(int(number))


def bool_text(value: bool) -> str:
    return "true" if value else "false"


def clean(value: str | None) -> str:
    return (value or "").strip()


def format_float(value: float) -> str:
    if math.isnan(value):
        return "nan"
    if math.isinf(value):
        return "inf"
    return f"{value:.12g}"


def counter_text(counter: Counter[str]) -> str:
    return "; ".join(
        f"{key}:{count}"
        for key, count in sorted(counter.items(), key=lambda item: (-item[1], item[0]))
        if key
    )


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


if __name__ == "__main__":
    raise SystemExit(main())
