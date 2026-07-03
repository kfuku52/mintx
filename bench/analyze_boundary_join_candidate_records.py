#!/usr/bin/env python3
"""Analyze parsed boundary-join candidate records for selector calibration."""

from __future__ import annotations

import argparse
import csv
import shlex
import statistics
import sys
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path


POSITIVE_STATUSES = {"accepted", "rescued", "selected"}
REJECTED_STATUSES = {"fit_rejected", "selection_rejected", "no_containment_rejected"}
TRUTH_SUPPORTED_STATUSES = {"truth_contained", "contains_truth"}
TRUTH_UNCONTAINED_STATUSES = {"uncontained"}
DEFAULT_GROUP_COLUMNS = ["status_class", "truth_class", "status", "truth_status"]
DEFAULT_NUMERIC_FIELDS = [
    "abundance_fraction",
    "score",
    "fit",
    "cross_max",
    "cross_sum",
    "pair_frac",
    "long_frac",
    "len",
    "min_bridge_support",
    "bridge_support_sum",
    "truth_kmer_precision",
    "best_truth_kmer_coverage",
    "best_truth_record_kmer_fraction",
    "effect_max_shared_fraction",
    "effect_prefix_suffix_span_fraction",
    "effect_prefix_suffix_overlap_fraction",
    "effect_min_end_fraction",
]
DEFAULT_GATES = [
    "abundance_fraction=0,0.01,0.05,0.1,0.2,0.5,1",
    "score=0,25,30,45,60",
    "min_bridge_support=0,1,2,5,10",
    "bridge_support_sum=0,100,500,1000,2000",
]
DEFAULT_MAX_GATES = [
    "effect_prefix_suffix_overlap_fraction=0.25,0.3,0.35,0.4",
    "effect_min_end_fraction=0.55,0.6,0.65",
]
TRUTH_COPY_FIELDS = [
    "truth_status",
    "truth_class",
    "truth_kmer_precision",
    "best_truth_kmer_coverage",
    "best_truth_record_kmer_fraction",
    "novel_kmers",
    "uncontained_truth_kmer_supported",
]
SUMMARY_PREFIX_FIELDS = [
    "label",
    "source",
    "group",
    "records",
    "positive_records",
    "rejected_records",
    "unknown_records",
    "truth_supported_records",
    "truth_contained_records",
    "truth_uncontained_records",
    "truth_unknown_records",
    "effect_component_records",
    "effect_component_positive_records",
    "effect_component_rejected_records",
    "effect_component_truth_supported_records",
    "effect_component_truth_uncontained_records",
    "effect_component_truth_unknown_records",
    "effect_component_bridge_supported_records",
    "effect_component_pair_supported_records",
    "effect_component_rescue_eligible_records",
    "materializable_effect_records",
    "materializable_effect_positive_records",
    "materializable_effect_rejected_records",
    "materializable_effect_truth_supported_records",
    "materializable_effect_truth_uncontained_records",
    "materializable_effect_truth_unknown_records",
    "materializable_effect_bridge_supported_records",
    "materializable_effect_pair_supported_records",
    "materializable_effect_rescue_eligible_records",
]
GATE_FIELDS = [
    "label",
    "source",
    "gate_field",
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
    "no_containment_rejected_records",
    "kept_no_containment_rejected_records",
    "dropped_no_containment_rejected_records",
    "no_containment_rejected_drop_rate",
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
]
RECOMMENDATION_FIELDS = GATE_FIELDS + [
    "recommended",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
]
VARIANT_PLAN_FIELDS = RECOMMENDATION_FIELDS + [
    "compare_variant",
    "compare_variant_arg",
    "summary_filter_args",
    "required_report_sum",
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
    "compare_arg",
    "panel_arg",
    "replay_status",
    "replay_reason",
]
BOUNDARY_JOIN_RESCUE_REQUIRED_REPORT_SUM = (
    "component_path_boundary_join_nonconsolidating_rescued_paths>=1"
)
BOUNDARY_JOIN_REQUIRED_EVAL_SUM_DELTA = "interval_covered_75_recall>=0"
BOUNDARY_JOIN_CANDIDATE_DELTA_GATE = (
    "recall_failure_completion_stitch_bridge_transcripts<=-1"
)
REPLAY_ARG_MAP = {
    ("abundance_fraction", ">="): (
        "--mintx-component-boundary-join-rescue-min-local-fit-abundance-fraction"
    ),
    ("score", ">="): "--mintx-component-boundary-join-rescue-min-score",
    ("bridge_support_sum", ">="): (
        "--mintx-component-boundary-join-rescue-min-bridge-support-sum"
    ),
    ("min_bridge_support", "<="): (
        "--mintx-component-boundary-join-rescue-max-min-bridge-support"
    ),
    ("effect_prefix_suffix_overlap_fraction", "<="): (
        "--mintx-component-boundary-join-rescue-max-effect-prefix-suffix-overlap-fraction"
    ),
    ("effect_min_end_fraction", "<="): (
        "--mintx-component-boundary-join-rescue-max-effect-min-end-fraction"
    ),
}


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Summarize MinTx boundary-join candidate records TSVs and evaluate "
            "truth-free numeric gates against status/truth labels."
        )
    )
    parser.add_argument(
        "records",
        nargs="+",
        help="records TSV path, or LABEL=PATH to control the output label",
    )
    parser.add_argument("--out", required=True, help="output strata-summary TSV")
    parser.add_argument("--gates-out", help="optional numeric gate grid TSV")
    parser.add_argument("--recommend-out", help="optional gate recommendation TSV")
    parser.add_argument(
        "--variant-plan-out",
        help="optional runner-ready compare-variant plan from gate recommendations",
    )
    parser.add_argument(
        "--base-compare-arg",
        default="",
        help=(
            "bench/compare.py argument string for the boundary-join rescue being "
            "replayed; recommended gate thresholds are inserted or replaced"
        ),
    )
    parser.add_argument(
        "--compare-variant-prefix",
        default="bjrecord",
        help="prefix for compare_variant labels written to --variant-plan-out",
    )
    parser.add_argument(
        "--require-variant-plan",
        action="store_true",
        help="exit nonzero when --variant-plan-out has no replay-ready row",
    )
    parser.add_argument(
        "--include-combined",
        action="store_true",
        help="also append a combined row across all input records",
    )
    parser.add_argument(
        "--combined-label",
        default="all",
        help="label to use for the combined rows when --include-combined is set",
    )
    parser.add_argument(
        "--group-column",
        action="append",
        default=[],
        help=(
            "record column used to form strata; may be repeated. "
            "Defaults to status/truth columns."
        ),
    )
    parser.add_argument(
        "--numeric-field",
        action="append",
        default=[],
        help="numeric field to summarize; may be repeated",
    )
    parser.add_argument(
        "--gate",
        action="append",
        default=[],
        help="numeric gate as FIELD=t1,t2,...; may be repeated",
    )
    parser.add_argument(
        "--max-gate",
        action="append",
        default=[],
        help="numeric upper-bound gate as FIELD=t1,t2,...; may be repeated",
    )
    parser.add_argument(
        "--compound-gate",
        action="append",
        default=[],
        help=(
            "AND gate as FIELD=t1,t2+FIELD<=t3,t4 or FIELD>=t; bare = "
            "means >= and each threshold combination is evaluated"
        ),
    )
    parser.add_argument(
        "--truth-record",
        action="append",
        default=[],
        help=(
            "records TSV path, or LABEL=PATH, whose truth columns are copied "
            "into input records by record id; may be repeated"
        ),
    )
    parser.add_argument(
        "--recommend-min-positive-recall",
        type=float,
        default=1.0,
        help="minimum retained accepted/rescued/selected status fraction",
    )
    parser.add_argument(
        "--recommend-min-truth-supported-recall",
        type=float,
        default=1.0,
        help="minimum retained truth-supported candidate fraction",
    )
    parser.add_argument(
        "--recommend-min-truth-contained-recall",
        type=float,
        default=1.0,
        help="minimum retained truth-contained candidate fraction",
    )
    parser.add_argument(
        "--recommend-min-records",
        type=int,
        default=1,
        help="minimum total candidate records required for recommendation",
    )
    parser.add_argument(
        "--recommend-min-truth-supported-records",
        type=int,
        default=0,
        help="minimum truth-supported records required for recommendation",
    )
    parser.add_argument(
        "--recommend-min-truth-uncontained-records",
        type=int,
        default=0,
        help="minimum truth-uncontained records required for recommendation",
    )
    args = parser.parse_args()
    if args.variant_plan_out and not args.base_compare_arg.strip():
        raise SystemExit(
            "--variant-plan-out requires --base-compare-arg to avoid a no-op replay"
        )
    if args.require_variant_plan and not args.variant_plan_out:
        raise SystemExit("--require-variant-plan requires --variant-plan-out")

    grouped_records = []
    for spec in args.records:
        label, path = parse_input_spec(spec)
        grouped_records.append((label, path, read_records(path, label)))
    if args.truth_record:
        annotate_grouped_truth_records(grouped_records, args.truth_record)
    if args.include_combined and len(grouped_records) > 1:
        combined_records = [
            record for _label, _source, records in grouped_records for record in records
        ]
        combined_source = Path(";".join(str(source) for _label, source, _records in grouped_records))
        grouped_records.append((args.combined_label, combined_source, combined_records))

    group_columns = args.group_column or DEFAULT_GROUP_COLUMNS
    numeric_fields = args.numeric_field or DEFAULT_NUMERIC_FIELDS
    write_summary(Path(args.out), grouped_records, group_columns, numeric_fields)
    if args.gates_out or args.recommend_out or args.variant_plan_out:
        gate_specs = parse_gate_specs(args.gate or DEFAULT_GATES)
        max_gate_specs = parse_gate_specs(args.max_gate or DEFAULT_MAX_GATES)
        compound_specs = parse_compound_gate_specs(args.compound_gate)
        gate_rows = gate_grid_rows(
            grouped_records,
            gate_specs,
            compound_specs,
            max_gate_specs,
        )
        if args.gates_out:
            write_tsv(Path(args.gates_out), gate_rows, GATE_FIELDS)
        if args.recommend_out:
            recommend_rows = [dict(row) for row in gate_rows]
            annotate_recommendations(recommend_rows, args)
            write_tsv(Path(args.recommend_out), recommend_rows, RECOMMENDATION_FIELDS)
        if args.variant_plan_out:
            plan_rows = [dict(row) for row in gate_rows]
            annotate_recommendations(plan_rows, args)
            replay_rows = variant_plan_rows(plan_rows, args)
            write_tsv(Path(args.variant_plan_out), replay_rows, VARIANT_PLAN_FIELDS)
            if args.require_variant_plan and not has_ready_replay_row(replay_rows):
                print(
                    "--require-variant-plan found no replay-ready boundary candidate "
                    "recommendation",
                    file=sys.stderr,
                )
                return 1
    return 0


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.stem, path


def read_records(path: Path, label: str) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    for row in rows:
        row.setdefault("label", label)
        row.setdefault("source", str(path))
        row["label"] = label
        row["source"] = str(path)
        row["status"] = row.get("status") or row.get("boundary_join_candidate_status") or "unknown"
        row["status_class"] = row.get("status_class") or status_class(row["status"])
        row["truth_status"] = row.get("truth_status", "")
        row["truth_class"] = row.get("truth_class") or truth_class(row["truth_status"])
        add_derived_effect_fields(row)
    return rows


def annotate_grouped_truth_records(
    grouped_records: list[tuple[str, Path, list[dict[str, str]]]],
    truth_specs: list[str],
) -> None:
    label_index: dict[tuple[str, str], dict[str, str]] = {}
    record_index: dict[str, dict[str, str] | None] = {}
    for spec in truth_specs:
        label, path = parse_input_spec(spec)
        for truth_row in read_records(path, label):
            record_id = truth_row.get("record", "")
            if not record_id:
                continue
            label_index[(label, record_id)] = truth_row
            if record_id in record_index:
                record_index[record_id] = None
            else:
                record_index[record_id] = truth_row

    for label, _source, records in grouped_records:
        for record in records:
            truth_row = label_index.get((label, record.get("record", "")))
            if truth_row is None:
                truth_row = record_index.get(record.get("record", ""))
            if truth_row is None:
                continue
            copy_truth_fields(record, truth_row)


def copy_truth_fields(record: dict[str, str], truth_row: dict[str, str]) -> None:
    for field in TRUTH_COPY_FIELDS:
        value = truth_row.get(field, "")
        if value and (not record.get(field) or record.get(field) == "unknown"):
            record[field] = value
    record["truth_status"] = record.get("truth_status", "")
    record["truth_class"] = truth_class(record["truth_status"])


def add_derived_effect_fields(record: dict[str, str]) -> None:
    length = optional_float_field(record, "len")
    if not length:
        return
    prefix = optional_float_field(record, "effect_prefix_bases") or 0.0
    suffix = optional_float_field(record, "effect_suffix_bases") or 0.0
    span = optional_float_field(record, "effect_prefix_suffix_span_bases")
    overlap = optional_float_field(record, "effect_prefix_suffix_overlap_bases")
    if span is not None:
        record["effect_prefix_suffix_span_fraction"] = format_float(span / length)
    if overlap is not None:
        record["effect_prefix_suffix_overlap_fraction"] = format_float(overlap / length)
    if prefix > 0.0 or suffix > 0.0:
        record["effect_min_end_fraction"] = format_float(min(prefix, suffix) / length)
        record["effect_max_end_fraction"] = format_float(max(prefix, suffix) / length)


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


def write_summary(
    path: Path,
    grouped_records: list[tuple[str, Path, list[dict[str, str]]]],
    group_columns: list[str],
    numeric_fields: list[str],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = SUMMARY_PREFIX_FIELDS + [
        f"{field}_{suffix}"
        for field in numeric_fields
        for suffix in ("min", "median", "p90", "max")
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        for label, source, records in grouped_records:
            strata = defaultdict(list)
            for record in records:
                strata[group_key(record, group_columns)].append(record)
            for group in sorted(strata):
                writer.writerow(summary_row(label, source, group, strata[group], numeric_fields))


def group_key(record: dict[str, str], columns: list[str]) -> str:
    return "|".join(f"{column}={record.get(column, '')}" for column in columns)


def summary_row(
    label: str,
    source: Path,
    group: str,
    records: list[dict[str, str]],
    numeric_fields: list[str],
) -> dict[str, str]:
    row = {
        "label": label,
        "source": str(source),
        "group": group,
        **class_counts(records),
    }
    for field in numeric_fields:
        values = sorted(float_field(record, field) for record in records)
        row[f"{field}_min"] = format_float(values[0]) if values else ""
        row[f"{field}_median"] = format_float(statistics.median(values)) if values else ""
        row[f"{field}_p90"] = format_float(quantile(values, 0.9)) if values else ""
        row[f"{field}_max"] = format_float(values[-1]) if values else ""
    return row


def class_counts(records: list[dict[str, str]]) -> dict[str, str]:
    status_classes = Counter(record.get("status_class", "unknown") for record in records)
    truth_statuses = Counter(record.get("truth_status", "") for record in records)
    truth_classes = Counter(record.get("truth_class", "unknown") for record in records)
    effect_records = [record for record in records if effect_component_record(record)]
    materializable_effect_records = [
        record for record in effect_records if materializable_effect_record(record)
    ]
    return {
        "records": str(len(records)),
        "positive_records": str(status_classes["positive"]),
        "rejected_records": str(status_classes["rejected"]),
        "unknown_records": str(status_classes["unknown"]),
        "truth_supported_records": str(truth_classes["truth_supported"]),
        "truth_contained_records": str(
            sum(truth_statuses[status] for status in TRUTH_SUPPORTED_STATUSES)
        ),
        "truth_uncontained_records": str(truth_classes["truth_uncontained"]),
        "truth_unknown_records": str(truth_classes["unknown"]),
        **effect_component_counts("effect_component", effect_records),
        **effect_component_counts("materializable_effect", materializable_effect_records),
    }


def effect_component_counts(
    prefix: str,
    records: list[dict[str, str]],
) -> dict[str, str]:
    status_classes = Counter(record.get("status_class", "unknown") for record in records)
    truth_classes = Counter(record.get("truth_class", "unknown") for record in records)
    return {
        f"{prefix}_records": str(len(records)),
        f"{prefix}_positive_records": str(status_classes["positive"]),
        f"{prefix}_rejected_records": str(status_classes["rejected"]),
        f"{prefix}_truth_supported_records": str(truth_classes["truth_supported"]),
        f"{prefix}_truth_uncontained_records": str(truth_classes["truth_uncontained"]),
        f"{prefix}_truth_unknown_records": str(truth_classes["unknown"]),
        f"{prefix}_bridge_supported_records": str(
            sum(1 for record in records if bridge_supported_record(record))
        ),
        f"{prefix}_pair_supported_records": str(
            sum(1 for record in records if pair_supported_record(record))
        ),
        f"{prefix}_rescue_eligible_records": str(
            sum(1 for record in records if rescue_eligible_record(record))
        ),
    }


def effect_component_record(record: dict[str, str]) -> bool:
    return (optional_float_field(record, "effect_same_component_records") or 0.0) > 0.0


def bridge_supported_record(record: dict[str, str]) -> bool:
    bridge_sum = optional_float_field(record, "bridge_support_sum") or 0.0
    min_bridge = optional_float_field(record, "min_bridge_support") or 0.0
    return bridge_sum > 0.0 or min_bridge > 0.0


def pair_supported_record(record: dict[str, str]) -> bool:
    return (optional_float_field(record, "pair_frac") or 0.0) > 0.0


def rescue_eligible_record(record: dict[str, str]) -> bool:
    return record.get("rescue_eligible", "").strip().lower() in {"1", "true", "yes", "y"}


def materializable_effect_record(record: dict[str, str]) -> bool:
    return (
        effect_component_record(record)
        and rescue_eligible_record(record)
        and (bridge_supported_record(record) or pair_supported_record(record))
    )


def parse_gate_specs(raw_specs: list[str]) -> list[tuple[str, list[float]]]:
    specs = []
    for spec in raw_specs:
        if "=" not in spec:
            raise SystemExit(f"gate must be FIELD=t1,t2,...: {spec}")
        field, raw_values = spec.split("=", 1)
        values = [float(item) for item in raw_values.split(",") if item.strip()]
        if not field or not values:
            raise SystemExit(f"gate must be FIELD=t1,t2,...: {spec}")
        specs.append((field, sorted(set(values))))
    return specs


def parse_compound_gate_specs(
    raw_specs: list[str],
) -> list[list[tuple[str, str, list[float]]]]:
    specs = []
    for raw_spec in raw_specs:
        parts = [
            parse_compound_gate_term(part)
            for part in raw_spec.split("+")
            if part.strip()
        ]
        if len(parts) < 2:
            raise SystemExit(f"compound gate needs at least two FIELD=t1,t2 parts: {raw_spec}")
        specs.append(parts)
    return specs


def parse_compound_gate_term(spec: str) -> tuple[str, str, list[float]]:
    for operator in ("<=", ">=", "="):
        if operator not in spec:
            continue
        field, raw_values = spec.split(operator, 1)
        field = field.strip()
        values = [float(item) for item in raw_values.split(",") if item.strip()]
        if not field or not values:
            raise SystemExit(f"compound gate term must be FIELD=t1,t2,...: {spec}")
        return field, (">=" if operator == "=" else operator), sorted(set(values))
    raise SystemExit(f"compound gate term must be FIELD=t1,t2,...: {spec}")


def gate_grid_rows(
    grouped_records: list[tuple[str, Path, list[dict[str, str]]]],
    gate_specs: list[tuple[str, list[float]]],
    compound_gate_specs: list[list[tuple[str, str, list[float]]]] | None = None,
    max_gate_specs: list[tuple[str, list[float]]] | None = None,
) -> list[dict[str, str]]:
    rows = []
    for label, source, records in grouped_records:
        for field, thresholds in gate_specs:
            for threshold in thresholds:
                rows.append(gate_row(label, source, records, field, threshold))
        for field, thresholds in max_gate_specs or []:
            for threshold in thresholds:
                rows.append(max_gate_row(label, source, records, field, threshold))
        for compound_spec in compound_gate_specs or []:
            for fields, thresholds in compound_gate_grid(compound_spec):
                rows.append(compound_gate_row(label, source, records, fields, thresholds))
    return rows


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def gate_row(
    label: str,
    source: Path,
    records: list[dict[str, str]],
    field: str,
    threshold: float,
) -> dict[str, str]:
    return predicate_gate_row(
        label,
        source,
        records,
        field,
        format_float(threshold),
        lambda record: float_field(record, field) >= threshold,
    )


def max_gate_row(
    label: str,
    source: Path,
    records: list[dict[str, str]],
    field: str,
    threshold: float,
) -> dict[str, str]:
    return predicate_gate_row(
        label,
        source,
        records,
        field,
        f"<={format_float(threshold)}",
        lambda record: (
            (value := optional_float_field(record, field)) is not None
            and value <= threshold
        ),
    )


def compound_gate_grid(
    spec: list[tuple[str, str, list[float]]],
) -> list[tuple[list[tuple[str, str]], tuple[float, ...]]]:
    fields = [(field, operator) for field, operator, _thresholds in spec]
    return [
        (fields, thresholds)
        for thresholds in product(*(thresholds for _field, _operator, thresholds in spec))
    ]


def compound_gate_row(
    label: str,
    source: Path,
    records: list[dict[str, str]],
    fields: list[tuple[str, str]],
    thresholds: tuple[float, ...],
) -> dict[str, str]:
    gate_field = "+".join(field for field, _operator in fields)
    threshold_label = ";".join(
        f"{field}{operator}{format_float(threshold)}"
        for (field, operator), threshold in zip(fields, thresholds, strict=True)
    )
    field_thresholds = list(zip(fields, thresholds, strict=True))
    return predicate_gate_row(
        label,
        source,
        records,
        gate_field,
        threshold_label,
        lambda record: all(
            compound_term_keeps_record(record, field, operator, threshold)
            for (field, operator), threshold in field_thresholds
        ),
    )


def compound_term_keeps_record(
    record: dict[str, str],
    field: str,
    operator: str,
    threshold: float,
) -> bool:
    if operator == "<=":
        value = optional_float_field(record, field)
        return value is not None and value <= threshold
    return float_field(record, field) >= threshold


def predicate_gate_row(
    label: str,
    source: Path,
    records: list[dict[str, str]],
    gate_field: str,
    threshold_label: str,
    keep_record,
) -> dict[str, str]:
    kept = [record for record in records if keep_record(record)]
    dropped = [record for record in records if not keep_record(record)]
    positives = [record for record in records if record.get("status_class") == "positive"]
    rejected = [record for record in records if record.get("status_class") == "rejected"]
    no_containment = [
        record for record in records if record.get("status") == "no_containment_rejected"
    ]
    truth_supported = [
        record for record in records if record.get("truth_class") == "truth_supported"
    ]
    truth_contained = [
        record for record in records if record.get("truth_status") in TRUTH_SUPPORTED_STATUSES
    ]
    truth_uncontained = [
        record for record in records if record.get("truth_class") == "truth_uncontained"
    ]
    kept_ids = {id(record) for record in kept}
    return {
        "label": label,
        "source": str(source),
        "gate_field": gate_field,
        "threshold": threshold_label,
        "records": str(len(records)),
        "kept_records": str(len(kept)),
        "dropped_records": str(len(dropped)),
        **retention_counts("positive", positives, kept_ids),
        **drop_counts("rejected", rejected, kept_ids),
        **drop_counts("no_containment_rejected", no_containment, kept_ids),
        **retention_counts("truth_supported", truth_supported, kept_ids),
        **retention_counts("truth_contained", truth_contained, kept_ids),
        **drop_counts("truth_uncontained", truth_uncontained, kept_ids),
    }


def retention_counts(
    prefix: str,
    records: list[dict[str, str]],
    kept_ids: set[int],
) -> dict[str, str]:
    kept = sum(1 for record in records if id(record) in kept_ids)
    total = len(records)
    return {
        f"{prefix}_records": str(total),
        f"kept_{prefix}_records": str(kept),
        f"dropped_{prefix}_records": str(total - kept),
        f"{prefix}_recall": ratio(kept, total),
    }


def drop_counts(
    prefix: str,
    records: list[dict[str, str]],
    kept_ids: set[int],
) -> dict[str, str]:
    kept = sum(1 for record in records if id(record) in kept_ids)
    total = len(records)
    dropped = total - kept
    return {
        f"{prefix}_records": str(total),
        f"kept_{prefix}_records": str(kept),
        f"dropped_{prefix}_records": str(dropped),
        f"{prefix}_drop_rate": ratio(dropped, total),
    }


def annotate_recommendations(rows: list[dict[str, str]], args: argparse.Namespace) -> None:
    rows_by_label = defaultdict(list)
    for row in rows:
        status, reasons = recommendation_status(row, args)
        score = recommendation_score(row)
        row["recommended"] = "false"
        row["recommendation_rank"] = ""
        row["recommendation_status"] = status
        row["recommendation_reason"] = ";".join(reasons)
        row["recommendation_score"] = format_float(score[0])
        if status == "passed":
            rows_by_label[row.get("label", "")].append((score, row))
    for label_rows in rows_by_label.values():
        ranked = sorted(label_rows, key=lambda item: item[0], reverse=True)
        for rank, (_score, row) in enumerate(ranked, 1):
            row["recommendation_rank"] = str(rank)
            if rank == 1:
                row["recommended"] = "true"
                row["recommendation_status"] = "recommended"


def variant_plan_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    return [variant_plan_row(row, args) for row in rows]


def has_ready_replay_row(rows: list[dict[str, str]]) -> bool:
    return any(
        row.get("recommended") == "true"
        and row.get("replay_status") == "ready"
        and row.get("compare_variant")
        and row.get("compare_arg")
        for row in rows
    )


def variant_plan_row(row: dict[str, str], args: argparse.Namespace) -> dict[str, str]:
    out = {field: row.get(field, "") for field in VARIANT_PLAN_FIELDS}
    recommended = row.get("recommended") == "true"
    if not recommended:
        out.update(
            {
                "compare_variant": "",
                "compare_variant_arg": "",
                "summary_filter_args": "",
                "required_report_sum": "",
                "required_eval_sum_delta": "",
                "candidate_delta_gate": "",
                "required_summary_sum_delta": "",
                "compare_arg": "",
                "panel_arg": "",
                "replay_status": "",
                "replay_reason": "",
            }
        )
        return out

    compare_arg, reasons = boundary_join_compare_arg(args.base_compare_arg, row)
    if reasons:
        out.update(
            {
                "compare_variant": "",
                "compare_variant_arg": "",
                "summary_filter_args": "",
                "required_report_sum": "",
                "required_eval_sum_delta": "",
                "candidate_delta_gate": "",
                "required_summary_sum_delta": "",
                "compare_arg": "",
                "panel_arg": "",
                "replay_status": "unsupported",
                "replay_reason": ";".join(reasons),
            }
        )
        return out

    compare_variant = boundary_join_variant_label(
        args.compare_variant_prefix,
        row.get("label", ""),
        row.get("gate_field", ""),
        row.get("threshold", ""),
    )
    out.update(
        {
            "compare_variant": compare_variant,
            "compare_variant_arg": compare_variant_arg(compare_variant, compare_arg),
            "summary_filter_args": "",
            "required_report_sum": BOUNDARY_JOIN_RESCUE_REQUIRED_REPORT_SUM,
            "required_eval_sum_delta": BOUNDARY_JOIN_REQUIRED_EVAL_SUM_DELTA,
            "candidate_delta_gate": BOUNDARY_JOIN_CANDIDATE_DELTA_GATE,
            "required_summary_sum_delta": BOUNDARY_JOIN_CANDIDATE_DELTA_GATE,
            "compare_arg": compare_arg,
            "panel_arg": compare_arg,
            "replay_status": "ready",
            "replay_reason": "",
        }
    )
    return out


def boundary_join_compare_arg(
    base_arg: str,
    row: dict[str, str],
) -> tuple[str, list[str]]:
    tokens = shlex.split(base_arg)
    replay_terms = gate_replay_terms(row)
    if not replay_terms:
        return "", ["no_replayable_gate_terms"]

    unsupported = [
        f"unsupported_gate:{field}{operator}"
        for field, operator, _value in replay_terms
        if (field, operator) not in REPLAY_ARG_MAP
    ]
    if unsupported:
        return "", unsupported

    for field, operator, value in replay_terms:
        flag = REPLAY_ARG_MAP[(field, operator)]
        tokens = without_valued_arg(tokens, flag)
        tokens.extend([flag, value])
    return shlex.join(tokens), []


def gate_replay_terms(row: dict[str, str]) -> list[tuple[str, str, str]]:
    threshold = row.get("threshold", "").strip()
    if not threshold:
        return []
    if ";" in threshold:
        terms = []
        for part in threshold.split(";"):
            term = parse_replay_term(part.strip())
            if term is not None:
                terms.append(term)
        return terms
    if threshold.startswith("<="):
        return [(row.get("gate_field", ""), "<=", threshold[2:].strip())]
    if threshold.startswith(">="):
        return [(row.get("gate_field", ""), ">=", threshold[2:].strip())]
    return [(row.get("gate_field", ""), ">=", threshold)]


def parse_replay_term(term: str) -> tuple[str, str, str] | None:
    for operator in ("<=", ">="):
        if operator not in term:
            continue
        field, value = term.split(operator, 1)
        field = field.strip()
        value = value.strip()
        if not field or not value:
            return None
        return field, operator, value
    return None


def without_valued_arg(tokens: list[str], flag: str) -> list[str]:
    out = []
    index = 0
    while index < len(tokens):
        token = tokens[index]
        if token == flag:
            index += 2
            continue
        if token.startswith(f"{flag}="):
            index += 1
            continue
        out.append(token)
        index += 1
    return out


def boundary_join_variant_label(
    prefix: str,
    label: str,
    gate_field: str,
    threshold: str,
) -> str:
    parts = [safe_label(prefix or "bjrecord")]
    if label:
        parts.append(safe_label(label))
    if gate_field:
        parts.append(safe_label(gate_field))
    if threshold:
        parts.append(safe_label(threshold.replace("<=", "le").replace(">=", "ge")))
    return "_".join(parts)


def compare_variant_arg(compare_variant: str, compare_arg: str) -> str:
    if not compare_variant or not compare_arg:
        return ""
    return (
        f"--compare-variant {shlex.quote(compare_variant)} "
        f"{shlex.quote(compare_arg)}"
    )


def safe_label(text: str) -> str:
    label = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in text.strip())
    label = label.strip("._-")
    return label or "all"


def recommendation_status(
    row: dict[str, str],
    args: argparse.Namespace,
) -> tuple[str, list[str]]:
    reasons = []
    if int_field(row, "records") < args.recommend_min_records:
        reasons.append("records_below_min")
    if (
        int_field(row, "truth_supported_records")
        < args.recommend_min_truth_supported_records
    ):
        reasons.append("truth_supported_records_below_min")
    if (
        int_field(row, "truth_uncontained_records")
        < args.recommend_min_truth_uncontained_records
    ):
        reasons.append("truth_uncontained_records_below_min")
    if int_field(row, "positive_records") > 0 and (
        float_field(row, "positive_recall") < args.recommend_min_positive_recall
    ):
        reasons.append("positive_recall_below_min")
    if int_field(row, "truth_supported_records") > 0 and (
        float_field(row, "truth_supported_recall")
        < args.recommend_min_truth_supported_recall
    ):
        reasons.append("truth_supported_recall_below_min")
    if int_field(row, "truth_contained_records") > 0 and (
        float_field(row, "truth_contained_recall")
        < args.recommend_min_truth_contained_recall
    ):
        reasons.append("truth_contained_recall_below_min")
    return ("rejected" if reasons else "passed", reasons)


def recommendation_score(row: dict[str, str]) -> tuple[float, float, float, float]:
    return (
        float_field(row, "truth_uncontained_drop_rate"),
        float_field(row, "no_containment_rejected_drop_rate"),
        float_field(row, "rejected_drop_rate"),
        -float_field(row, "kept_records"),
    )


def quantile(values: list[float], fraction: float) -> float:
    if not values:
        return 0.0
    if len(values) == 1:
        return values[0]
    idx = int(round((len(values) - 1) * fraction))
    return values[max(0, min(idx, len(values) - 1))]


def float_field(record: dict[str, str], field: str) -> float:
    try:
        return float(record.get(field, "") or 0.0)
    except ValueError:
        return 0.0


def optional_float_field(record: dict[str, str], field: str) -> float | None:
    value = record.get(field, "")
    if value == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def int_field(record: dict[str, str], field: str) -> int:
    try:
        return int(record.get(field, "") or 0)
    except ValueError:
        return 0


def ratio(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return ""
    return format_float(numerator / denominator)


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
