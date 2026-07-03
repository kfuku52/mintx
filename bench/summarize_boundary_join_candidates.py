#!/usr/bin/env python3
"""Summarize boundary-join candidate FASTA diagnostics for gate calibration."""

from __future__ import annotations

import argparse
import csv
import math
import re
import statistics
from collections import Counter
from pathlib import Path


HEADER_FIELD_RE = re.compile(r"(?:^|[|,\s:])([A-Za-z_][A-Za-z0-9_]*)=([^|,\s]+)")
POSITIVE_STATUSES = {"accepted", "rescued", "selected"}
REJECTED_STATUSES = {
    "fit_rejected",
    "selection_rejected",
    "no_containment_rejected",
    "existing_contained_rejected",
    "duplicate_rejected",
}
TRUTH_SUPPORTED_STATUSES = {"truth_contained", "contains_truth"}
TRUTH_UNCONTAINED_STATUSES = {"uncontained"}
KNOWN_STATUSES = [
    "accepted",
    "rescued",
    "selected",
    "no_containment_rejected",
    "existing_contained_rejected",
    "duplicate_rejected",
    "selection_rejected",
    "fit_rejected",
    "unknown",
]
STATUS_COUNT_STATUSES = [status for status in KNOWN_STATUSES if status != "unknown"]
DEFAULT_THRESHOLDS = [0.0, 0.01, 0.05, 0.1, 0.2, 0.5, 1.0]


SUMMARY_FIELDS = [
    "label",
    "source",
    "threshold",
    "records",
    "kept_records",
    "dropped_records",
    "positive_records",
    "kept_positive_records",
    "dropped_positive_records",
    "positive_recall",
    "rejected_records",
    "kept_rejected_records",
    "dropped_rejected_records",
    "rejected_drop_rate",
    "unknown_records",
    "kept_unknown_records",
    "dropped_unknown_records",
    "min_abundance_fraction",
    "median_abundance_fraction",
    "max_abundance_fraction",
    "truth_evaluated_records",
    "kept_truth_evaluated_records",
    "dropped_truth_evaluated_records",
    "truth_supported_records",
    "kept_truth_supported_records",
    "dropped_truth_supported_records",
    "truth_supported_recall",
    "truth_contained_records",
    "kept_truth_contained_records",
    "dropped_truth_contained_records",
    "truth_contained_recall",
    "truth_uncontained_records",
    "kept_truth_uncontained_records",
    "dropped_truth_uncontained_records",
    "truth_uncontained_drop_rate",
    "truth_unknown_records",
    "kept_truth_unknown_records",
    "dropped_truth_unknown_records",
    "consolidating_records",
    "kept_consolidating_records",
    "dropped_consolidating_records",
    "consolidating_recall",
    "positive_consolidating_records",
    "kept_positive_consolidating_records",
    "dropped_positive_consolidating_records",
    "positive_consolidating_recall",
    "rejected_consolidating_records",
    "kept_rejected_consolidating_records",
    "dropped_rejected_consolidating_records",
    "rejected_consolidating_drop_rate",
    "truth_supported_consolidating_records",
    "kept_truth_supported_consolidating_records",
    "dropped_truth_supported_consolidating_records",
    "truth_supported_consolidating_recall",
    "truth_uncontained_consolidating_records",
    "kept_truth_uncontained_consolidating_records",
    "dropped_truth_uncontained_consolidating_records",
    "truth_uncontained_consolidating_drop_rate",
    "existing_container_records",
    "existing_container_same_component_records",
    "existing_container_exact_records",
    "existing_container_prefix_records",
    "existing_container_suffix_records",
    "existing_container_internal_records",
    "existing_container_left_overhang_records",
    "existing_container_right_overhang_records",
    "non_existing_container_records",
    "kept_non_existing_container_records",
    "dropped_non_existing_container_records",
    "non_existing_container_recall",
    "truth_supported_non_existing_container_records",
    "kept_truth_supported_non_existing_container_records",
    "dropped_truth_supported_non_existing_container_records",
    "truth_supported_non_existing_container_recall",
    "truth_uncontained_non_existing_container_records",
    "kept_truth_uncontained_non_existing_container_records",
    "dropped_truth_uncontained_non_existing_container_records",
    "truth_uncontained_non_existing_container_drop_rate",
] + [
    f"{status}_{suffix}"
    for status in STATUS_COUNT_STATUSES
    for suffix in ("records", "kept", "dropped")
]


RECORD_FIELDS = [
    "label",
    "source",
    "record",
    "status",
    "status_class",
    "truth_status",
    "truth_class",
    "truth_kmer_precision",
    "best_truth_kmer_coverage",
    "best_truth_record_kmer_fraction",
    "novel_kmers",
    "uncontained_truth_kmer_supported",
    "abundance_fraction",
    "abundance",
    "fit",
    "score",
    "rescue_eligible",
    "rescue_reason",
    "cross_max",
    "cross_sum",
    "novel",
    "pair_frac",
    "long_frac",
    "len",
    "bridge_edges",
    "graph_fill_edges",
    "min_bridge_support",
    "bridge_support_sum",
    "container_idx",
    "container_start",
    "container_len",
    "container_left_overhang",
    "container_right_overhang",
    "container_relation",
    "container_fraction",
    "container_component_match",
    "container_bridge_support_sum",
    "container_graph_fill_fraction",
    "container_mean_cov",
    "effect_same_component_records",
    "effect_max_shared_bases",
    "effect_max_shared_fraction",
    "effect_prefix_bases",
    "effect_suffix_bases",
    "effect_prefix_suffix_span_bases",
    "effect_prefix_suffix_overlap_bases",
]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Parse MinTx --component-boundary-join-candidates FASTA files and "
            "write threshold sweeps for the local fitted-abundance gate."
        )
    )
    parser.add_argument(
        "candidate_fastas",
        nargs="+",
        help="candidate FASTA path, or LABEL=PATH to control the output label",
    )
    parser.add_argument("--out", required=True, help="output threshold-summary TSV")
    parser.add_argument("--records-out", help="optional parsed per-candidate TSV")
    parser.add_argument(
        "--threshold",
        action="append",
        type=float,
        default=[],
        help="abundance_fraction threshold to evaluate; may be repeated",
    )
    parser.add_argument(
        "--thresholds",
        help="comma-separated abundance_fraction thresholds to evaluate",
    )
    parser.add_argument(
        "--include-observed-thresholds",
        action="store_true",
        help="also evaluate each abundance_fraction value observed in the input FASTA files",
    )
    parser.add_argument(
        "--per-record",
        action="append",
        default=[],
        help=(
            "optional evaluate_sim.py --per-record-out TSV for candidate truth labels; "
            "may be repeated and may use LABEL=PATH for label-specific joins"
        ),
    )
    args = parser.parse_args()

    grouped_records = []
    all_records = []
    for spec in args.candidate_fastas:
        label, path = parse_input_spec(spec)
        records = read_candidate_fasta(path, label)
        grouped_records.append((label, path, records))
        all_records.extend(records)
    if args.per_record:
        annotate_truth_records(all_records, read_per_record_truth_specs(args.per_record))

    thresholds = selected_thresholds(args, all_records)
    write_summary(Path(args.out), grouped_records, thresholds)
    if args.records_out:
        write_records(Path(args.records_out), all_records)
    return 0


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.stem, path


def read_candidate_fasta(path: Path, label: str) -> list[dict[str, str]]:
    records = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if not line.startswith(">"):
                continue
            records.append(record_from_header(line[1:], label, path))
    return records


def record_from_header(header: str, label: str, path: Path) -> dict[str, str]:
    record = {
        "label": label,
        "source": str(path),
        "record": header.split(maxsplit=1)[0],
    }
    for key, value in HEADER_FIELD_RE.findall(header):
        if key == "path":
            continue
        record[key] = value
    status = record.get("boundary_join_candidate_status", "unknown")
    if status not in KNOWN_STATUSES:
        status = "unknown"
    record["status"] = status
    record["status_class"] = status_class(status)
    record["truth_status"] = ""
    record["truth_class"] = "unknown"
    record["abundance_fraction"] = format_float(float_field(record, "abundance_fraction"))
    return record


def status_class(status: str) -> str:
    if status in POSITIVE_STATUSES:
        return "positive"
    if status in REJECTED_STATUSES:
        return "rejected"
    return "unknown"


def truth_class(status: str) -> str:
    if status in TRUTH_SUPPORTED_STATUSES:
        return "truth_supported"
    if status in TRUTH_UNCONTAINED_STATUSES:
        return "truth_uncontained"
    return "unknown"


def read_per_record_truth(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_per_record_truth_specs(
    specs: list[str],
) -> tuple[dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]]:
    label_index: dict[tuple[str, str], dict[str, str]] = {}
    record_index: dict[str, dict[str, str] | None] = {}
    for spec in specs:
        label, path = parse_input_spec(spec)
        for row in read_per_record_truth(path):
            record_id = row.get("record", "")
            if not record_id:
                continue
            label_index[(label, record_id)] = row
            if record_id in record_index:
                record_index[record_id] = None
            else:
                record_index[record_id] = row
    return label_index, record_index


def annotate_truth_records(
    records: list[dict[str, str]],
    truth_rows: tuple[dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]],
) -> None:
    label_index, record_index = truth_rows
    passthrough_fields = [
        "truth_kmer_precision",
        "best_truth_kmer_coverage",
        "best_truth_record_kmer_fraction",
        "novel_kmers",
        "uncontained_truth_kmer_supported",
    ]
    for record in records:
        record_id = record["record"]
        truth = label_index.get((record.get("label", ""), record_id))
        if truth is None:
            truth = record_index.get(record_id)
        if truth is None:
            continue
        status = truth.get("status", "")
        record["truth_status"] = status
        record["truth_class"] = truth_class(status)
        for field in passthrough_fields:
            record[field] = truth.get(field, "")


def selected_thresholds(args: argparse.Namespace, records: list[dict[str, str]]) -> list[float]:
    thresholds = list(args.threshold)
    if args.thresholds:
        thresholds.extend(float(item) for item in args.thresholds.split(",") if item.strip())
    if not thresholds:
        thresholds.extend(DEFAULT_THRESHOLDS)
    if args.include_observed_thresholds:
        thresholds.extend(float_field(record, "abundance_fraction") for record in records)
    return sorted(set(thresholds))


def write_summary(
    path: Path,
    grouped_records: list[tuple[str, Path, list[dict[str, str]]]],
    thresholds: list[float],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=SUMMARY_FIELDS)
        writer.writeheader()
        for label, source, records in grouped_records:
            for threshold in thresholds:
                writer.writerow(summary_row(label, source, records, threshold))


def summary_row(
    label: str,
    source: Path,
    records: list[dict[str, str]],
    threshold: float,
) -> dict[str, str]:
    kept = [record for record in records if float_field(record, "abundance_fraction") >= threshold]
    dropped = [record for record in records if float_field(record, "abundance_fraction") < threshold]
    positives = [record for record in records if record["status_class"] == "positive"]
    rejected = [record for record in records if record["status_class"] == "rejected"]
    unknown = [record for record in records if record["status_class"] == "unknown"]
    kept_positives = [record for record in kept if record["status_class"] == "positive"]
    dropped_rejected = [record for record in dropped if record["status_class"] == "rejected"]
    truth_evaluated = [record for record in records if record.get("truth_status")]
    kept_truth_evaluated = [record for record in kept if record.get("truth_status")]
    truth_supported = [
        record for record in records if record.get("truth_class") == "truth_supported"
    ]
    kept_truth_supported = [
        record for record in kept if record.get("truth_class") == "truth_supported"
    ]
    truth_contained = [
        record for record in records if record.get("truth_status") == "truth_contained"
    ]
    kept_truth_contained = [
        record for record in kept if record.get("truth_status") == "truth_contained"
    ]
    truth_uncontained = [
        record for record in records if record.get("truth_class") == "truth_uncontained"
    ]
    dropped_truth_uncontained = [
        record for record in dropped if record.get("truth_class") == "truth_uncontained"
    ]
    truth_unknown = [record for record in records if record.get("truth_class") == "unknown"]
    kept_truth_unknown = [record for record in kept if record.get("truth_class") == "unknown"]
    consolidating = [record for record in records if is_consolidating(record)]
    kept_consolidating = [record for record in kept if is_consolidating(record)]
    positive_consolidating = [
        record for record in consolidating if record["status_class"] == "positive"
    ]
    kept_positive_consolidating = [
        record for record in kept_consolidating if record["status_class"] == "positive"
    ]
    rejected_consolidating = [
        record for record in consolidating if record["status_class"] == "rejected"
    ]
    dropped_rejected_consolidating = [
        record
        for record in dropped
        if is_consolidating(record) and record["status_class"] == "rejected"
    ]
    truth_supported_consolidating = [
        record
        for record in consolidating
        if record.get("truth_class") == "truth_supported"
    ]
    kept_truth_supported_consolidating = [
        record
        for record in kept_consolidating
        if record.get("truth_class") == "truth_supported"
    ]
    truth_uncontained_consolidating = [
        record
        for record in consolidating
        if record.get("truth_class") == "truth_uncontained"
    ]
    dropped_truth_uncontained_consolidating = [
        record
        for record in dropped
        if is_consolidating(record) and record.get("truth_class") == "truth_uncontained"
    ]
    existing_container = [record for record in records if record.get("container_idx")]
    non_existing_container = [
        record for record in records if not record.get("container_idx")
    ]
    kept_non_existing_container = [
        record for record in kept if not record.get("container_idx")
    ]
    truth_supported_non_existing_container = [
        record
        for record in non_existing_container
        if record.get("truth_class") == "truth_supported"
    ]
    kept_truth_supported_non_existing_container = [
        record
        for record in kept_non_existing_container
        if record.get("truth_class") == "truth_supported"
    ]
    truth_uncontained_non_existing_container = [
        record
        for record in non_existing_container
        if record.get("truth_class") == "truth_uncontained"
    ]
    dropped_truth_uncontained_non_existing_container = [
        record
        for record in dropped
        if not record.get("container_idx")
        and record.get("truth_class") == "truth_uncontained"
    ]
    abundance_values = [float_field(record, "abundance_fraction") for record in records]
    row = {
        "label": label,
        "source": str(source),
        "threshold": format_float(threshold),
        "records": str(len(records)),
        "kept_records": str(len(kept)),
        "dropped_records": str(len(dropped)),
        "positive_records": str(len(positives)),
        "kept_positive_records": str(len(kept_positives)),
        "dropped_positive_records": str(len(positives) - len(kept_positives)),
        "positive_recall": format_ratio(len(kept_positives), len(positives)),
        "rejected_records": str(len(rejected)),
        "kept_rejected_records": str(len(rejected) - len(dropped_rejected)),
        "dropped_rejected_records": str(len(dropped_rejected)),
        "rejected_drop_rate": format_ratio(len(dropped_rejected), len(rejected)),
        "unknown_records": str(len(unknown)),
        "kept_unknown_records": str(
            sum(1 for record in kept if record["status_class"] == "unknown")
        ),
        "dropped_unknown_records": str(
            sum(1 for record in dropped if record["status_class"] == "unknown")
        ),
        "min_abundance_fraction": format_float(min(abundance_values)) if abundance_values else "",
        "median_abundance_fraction": format_float(statistics.median(abundance_values))
        if abundance_values
        else "",
        "max_abundance_fraction": format_float(max(abundance_values)) if abundance_values else "",
        "truth_evaluated_records": str(len(truth_evaluated)),
        "kept_truth_evaluated_records": str(len(kept_truth_evaluated)),
        "dropped_truth_evaluated_records": str(len(truth_evaluated) - len(kept_truth_evaluated)),
        "truth_supported_records": str(len(truth_supported)),
        "kept_truth_supported_records": str(len(kept_truth_supported)),
        "dropped_truth_supported_records": str(len(truth_supported) - len(kept_truth_supported)),
        "truth_supported_recall": format_ratio(len(kept_truth_supported), len(truth_supported)),
        "truth_contained_records": str(len(truth_contained)),
        "kept_truth_contained_records": str(len(kept_truth_contained)),
        "dropped_truth_contained_records": str(len(truth_contained) - len(kept_truth_contained)),
        "truth_contained_recall": format_ratio(len(kept_truth_contained), len(truth_contained)),
        "truth_uncontained_records": str(len(truth_uncontained)),
        "kept_truth_uncontained_records": str(
            len(truth_uncontained) - len(dropped_truth_uncontained)
        ),
        "dropped_truth_uncontained_records": str(len(dropped_truth_uncontained)),
        "truth_uncontained_drop_rate": format_ratio(
            len(dropped_truth_uncontained), len(truth_uncontained)
        ),
        "truth_unknown_records": str(len(truth_unknown)),
        "kept_truth_unknown_records": str(len(kept_truth_unknown)),
        "dropped_truth_unknown_records": str(len(truth_unknown) - len(kept_truth_unknown)),
        "consolidating_records": str(len(consolidating)),
        "kept_consolidating_records": str(len(kept_consolidating)),
        "dropped_consolidating_records": str(
            len(consolidating) - len(kept_consolidating)
        ),
        "consolidating_recall": format_ratio(
            len(kept_consolidating), len(consolidating)
        ),
        "positive_consolidating_records": str(len(positive_consolidating)),
        "kept_positive_consolidating_records": str(
            len(kept_positive_consolidating)
        ),
        "dropped_positive_consolidating_records": str(
            len(positive_consolidating) - len(kept_positive_consolidating)
        ),
        "positive_consolidating_recall": format_ratio(
            len(kept_positive_consolidating), len(positive_consolidating)
        ),
        "rejected_consolidating_records": str(len(rejected_consolidating)),
        "kept_rejected_consolidating_records": str(
            len(rejected_consolidating) - len(dropped_rejected_consolidating)
        ),
        "dropped_rejected_consolidating_records": str(
            len(dropped_rejected_consolidating)
        ),
        "rejected_consolidating_drop_rate": format_ratio(
            len(dropped_rejected_consolidating), len(rejected_consolidating)
        ),
        "truth_supported_consolidating_records": str(
            len(truth_supported_consolidating)
        ),
        "kept_truth_supported_consolidating_records": str(
            len(kept_truth_supported_consolidating)
        ),
        "dropped_truth_supported_consolidating_records": str(
            len(truth_supported_consolidating)
            - len(kept_truth_supported_consolidating)
        ),
        "truth_supported_consolidating_recall": format_ratio(
            len(kept_truth_supported_consolidating),
            len(truth_supported_consolidating),
        ),
        "truth_uncontained_consolidating_records": str(
            len(truth_uncontained_consolidating)
        ),
        "kept_truth_uncontained_consolidating_records": str(
            len(truth_uncontained_consolidating)
            - len(dropped_truth_uncontained_consolidating)
        ),
        "dropped_truth_uncontained_consolidating_records": str(
            len(dropped_truth_uncontained_consolidating)
        ),
        "truth_uncontained_consolidating_drop_rate": format_ratio(
            len(dropped_truth_uncontained_consolidating),
            len(truth_uncontained_consolidating),
        ),
        "existing_container_records": str(len(existing_container)),
        "existing_container_same_component_records": str(
            sum(
                1
                for record in existing_container
                if record.get("container_component_match") == "true"
            )
        ),
        "existing_container_exact_records": str(
            count_container_relation(existing_container, "exact")
        ),
        "existing_container_prefix_records": str(
            count_container_relation(existing_container, "prefix")
        ),
        "existing_container_suffix_records": str(
            count_container_relation(existing_container, "suffix")
        ),
        "existing_container_internal_records": str(
            count_container_relation(existing_container, "internal")
        ),
        "existing_container_left_overhang_records": str(
            sum(
                1
                for record in existing_container
                if float_field(record, "container_left_overhang") > 0
            )
        ),
        "existing_container_right_overhang_records": str(
            sum(
                1
                for record in existing_container
                if float_field(record, "container_right_overhang") > 0
            )
        ),
        "non_existing_container_records": str(len(non_existing_container)),
        "kept_non_existing_container_records": str(len(kept_non_existing_container)),
        "dropped_non_existing_container_records": str(
            len(non_existing_container) - len(kept_non_existing_container)
        ),
        "non_existing_container_recall": format_ratio(
            len(kept_non_existing_container), len(non_existing_container)
        ),
        "truth_supported_non_existing_container_records": str(
            len(truth_supported_non_existing_container)
        ),
        "kept_truth_supported_non_existing_container_records": str(
            len(kept_truth_supported_non_existing_container)
        ),
        "dropped_truth_supported_non_existing_container_records": str(
            len(truth_supported_non_existing_container)
            - len(kept_truth_supported_non_existing_container)
        ),
        "truth_supported_non_existing_container_recall": format_ratio(
            len(kept_truth_supported_non_existing_container),
            len(truth_supported_non_existing_container),
        ),
        "truth_uncontained_non_existing_container_records": str(
            len(truth_uncontained_non_existing_container)
        ),
        "kept_truth_uncontained_non_existing_container_records": str(
            len(truth_uncontained_non_existing_container)
            - len(dropped_truth_uncontained_non_existing_container)
        ),
        "dropped_truth_uncontained_non_existing_container_records": str(
            len(dropped_truth_uncontained_non_existing_container)
        ),
        "truth_uncontained_non_existing_container_drop_rate": format_ratio(
            len(dropped_truth_uncontained_non_existing_container),
            len(truth_uncontained_non_existing_container),
        ),
    }
    status_totals = Counter(record["status"] for record in records)
    kept_totals = Counter(record["status"] for record in kept)
    dropped_totals = Counter(record["status"] for record in dropped)
    for status in STATUS_COUNT_STATUSES:
        row[f"{status}_records"] = str(status_totals[status])
        row[f"{status}_kept"] = str(kept_totals[status])
        row[f"{status}_dropped"] = str(dropped_totals[status])
    return row


def write_records(path: Path, records: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=RECORD_FIELDS,
            extrasaction="ignore",
        )
        writer.writeheader()
        for record in records:
            writer.writerow({field: record.get(field, "") for field in RECORD_FIELDS})


def float_field(row: dict[str, str], field: str) -> float:
    try:
        value = float(row.get(field, "0") or 0.0)
    except ValueError:
        return 0.0
    if not math.isfinite(value):
        return 0.0
    return value


def is_consolidating(record: dict[str, str]) -> bool:
    return float_field(record, "effect_same_component_records") > 0


def count_container_relation(records: list[dict[str, str]], relation: str) -> int:
    return sum(1 for record in records if record.get("container_relation") == relation)


def format_ratio(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return ""
    return format_float(numerator / denominator)


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
