#!/usr/bin/env python3
"""Summarize MinTx read-terminal candidate TSV diagnostics."""

from __future__ import annotations

import argparse
import csv
import re
import shlex
import statistics
from collections import Counter, defaultdict
from pathlib import Path


TRUTH_SUPPORTED_STATUSES = {"truth_contained", "contains_truth"}
TRUTH_UNCONTAINED_STATUSES = {"uncontained"}
DEFAULT_STRATA_BY = ["side", "status", "novelty_status", "truth_class"]
DEFAULT_GATE_FIELDS = [
    "introduced_novel_kmer_fraction",
    "component_introduced_novel_kmer_fraction",
    "novel_kmer_fraction",
    "candidate_contains_same_component_records",
    "candidate_max_same_component_shared_fraction",
    "candidate_terminal_same_component_shared_fraction",
    "extension_same_component_shared_fraction",
    "source_min_bridge_support",
    "source_bridge_support_sum",
    "source_mean_cov",
]

SUMMARY_FIELDS = [
    "label",
    "source",
    "rows",
    "prefix_rows",
    "suffix_rows",
    "accepted",
    "novelty_rejected",
    "raw_rejected",
    "support_rejected",
    "raw_guaranteed",
    "raw_recounted",
    "raw_not_required",
    "novelty_global_pass",
    "novelty_local_pass",
    "novelty_source_local_pass",
    "novelty_rejected_status",
    "novelty_source_rejected_status",
    "extension_bases_sum",
    "trimmed_extension_bases_sum",
    "candidate_bases_sum",
    "introduced_novel_fraction_min",
    "introduced_novel_fraction_median",
    "introduced_novel_fraction_max",
    "component_introduced_novel_fraction_min",
    "component_introduced_novel_fraction_median",
    "component_introduced_novel_fraction_max",
    "whole_record_novel_fraction_min",
    "whole_record_novel_fraction_median",
    "whole_record_novel_fraction_max",
    "candidate_contains_same_component_records_sum",
    "candidate_contains_same_component_rows",
    "candidate_contained_by_same_component_records_sum",
    "candidate_contained_by_same_component_rows",
    "candidate_max_same_component_shared_fraction_min",
    "candidate_max_same_component_shared_fraction_median",
    "candidate_max_same_component_shared_fraction_max",
    "candidate_terminal_same_component_shared_fraction_min",
    "candidate_terminal_same_component_shared_fraction_median",
    "candidate_terminal_same_component_shared_fraction_max",
    "extension_same_component_shared_fraction_min",
    "extension_same_component_shared_fraction_median",
    "extension_same_component_shared_fraction_max",
    "source_bases_min",
    "source_bases_median",
    "source_bases_max",
    "source_component_anchor_parts_min",
    "source_component_anchor_parts_median",
    "source_component_anchor_parts_max",
    "source_bridge_edges_min",
    "source_bridge_edges_median",
    "source_bridge_edges_max",
    "source_graph_fill_fraction_min",
    "source_graph_fill_fraction_median",
    "source_graph_fill_fraction_max",
    "source_bridge_support_sum_min",
    "source_bridge_support_sum_median",
    "source_bridge_support_sum_max",
    "source_mean_cov_min",
    "source_mean_cov_median",
    "source_mean_cov_max",
    "boundary_container_source_rows",
    "boundary_container_source_accepted",
    "boundary_container_source_novelty_rejected",
    "boundary_container_source_support_rejected",
    "boundary_container_source_local_pass",
    "boundary_container_source_source_local_pass",
    "boundary_container_source_extension_bases_sum",
    "boundary_container_records_sum",
    "boundary_container_exact_records_sum",
    "boundary_container_same_component_records_sum",
    "boundary_container_truth_supported_records_sum",
    "boundary_container_truth_uncontained_records_sum",
    "boundary_container_source_candidate_truth_supported_records",
    "boundary_container_source_candidate_truth_uncontained_records",
    "boundary_container_input_records",
    "boundary_container_input_unique_containers",
    "boundary_container_matched_records",
    "boundary_container_matched_unique_containers",
    "boundary_container_unmatched_records",
    "boundary_container_unmatched_unique_containers",
    "boundary_container_unmatched_truth_supported_records",
    "boundary_container_unmatched_truth_uncontained_records",
    "truth_evaluated_records",
    "truth_supported_records",
    "truth_contained_records",
    "contains_truth_records",
    "truth_uncontained_records",
    "truth_uncontained_truth_kmer_supported_records",
    "truth_uncontained_novel_records",
    "accepted_truth_supported_records",
    "accepted_truth_uncontained_records",
    "local_pass_truth_supported_records",
    "local_pass_truth_uncontained_records",
    "source_local_pass_truth_supported_records",
    "source_local_pass_truth_uncontained_records",
]

TRUTH_FIELDS = [
    "truth_status",
    "truth_class",
    "truth_length",
    "truth_kmer_precision",
    "truth_novel_kmers",
    "truth_best_truth_kmer_transcript",
    "truth_best_truth_kmer_coverage",
    "truth_best_truth_record_kmer_fraction",
    "truth_uncontained_truth_kmer_supported",
]

BOUNDARY_CONTAINER_FIELDS = [
    "boundary_container_source",
    "boundary_container_records",
    "boundary_container_exact_records",
    "boundary_container_same_component_records",
    "boundary_container_truth_supported_records",
    "boundary_container_truth_uncontained_records",
    "boundary_container_truth_contained_records",
    "boundary_container_contains_truth_records",
    "boundary_container_uncontained_records",
    "boundary_container_ids",
]

BOUNDARY_CONTAINER_SUMMARY_FIELDS = [
    "boundary_container_input_records",
    "boundary_container_input_unique_containers",
    "boundary_container_matched_records",
    "boundary_container_matched_unique_containers",
    "boundary_container_unmatched_records",
    "boundary_container_unmatched_unique_containers",
    "boundary_container_unmatched_truth_supported_records",
    "boundary_container_unmatched_truth_uncontained_records",
]

GATE_SUMMARY_FIELDS = [
    "label",
    "source",
    "field",
    "direction",
    "threshold",
    "numeric_records",
    "truth_evaluated_records",
    "truth_supported_total",
    "truth_supported_kept",
    "truth_supported_dropped",
    "truth_supported_recall",
    "truth_uncontained_total",
    "truth_uncontained_kept",
    "truth_uncontained_dropped",
    "truth_uncontained_drop_rate",
    "unknown_truth_kept",
    "candidate_contains_same_component_records_kept",
    "candidate_contains_same_component_rows_kept",
    "accepted_kept",
    "novelty_rejected_kept",
    "local_pass_kept",
    "source_local_pass_kept",
]

COMPOUND_GATE_SUMMARY_FIELDS = [
    "label",
    "source",
    "gate",
    "term_count",
    "numeric_records",
    "truth_evaluated_records",
    "truth_supported_total",
    "truth_supported_kept",
    "truth_supported_dropped",
    "truth_supported_recall",
    "truth_uncontained_total",
    "truth_uncontained_kept",
    "truth_uncontained_dropped",
    "truth_uncontained_drop_rate",
    "unknown_truth_kept",
    "candidate_contains_same_component_records_kept",
    "candidate_contains_same_component_rows_kept",
    "accepted_kept",
    "novelty_rejected_kept",
    "local_pass_kept",
    "source_local_pass_kept",
]

PLAN_GATE_FIELDS = [
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
]

DEFAULT_READ_TERMINAL_EVAL_SUM_DELTA = "interval_covered_75_recall>=0"
READ_TERMINAL_PATH_RELATION_GUARDS = [
    "any",
    "non-internal-variant",
    "terminal-extension",
    "terminal-overlap",
    "terminal-extension-or-overlap",
]

RECOMMENDATION_FIELDS = [
    "label",
    "source",
    "recommended",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "gate",
    "term_count",
    "mintx_arg",
    "compare_arg",
    "panel_arg",
    "compare_variant",
    "compare_variant_arg",
    "required_report_sum",
    *PLAN_GATE_FIELDS,
    "numeric_records",
    "truth_evaluated_records",
    "truth_supported_total",
    "truth_supported_kept",
    "truth_supported_dropped",
    "truth_supported_recall",
    "truth_uncontained_total",
    "truth_uncontained_kept",
    "truth_uncontained_dropped",
    "truth_uncontained_drop_rate",
    "unknown_truth_kept",
    "candidate_contains_same_component_records_kept",
    "candidate_contains_same_component_rows_kept",
    "accepted_kept",
    "novelty_rejected_kept",
    "local_pass_kept",
    "source_local_pass_kept",
]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Summarize --component-read-terminal-candidates TSVs and optionally "
            "write a candidate FASTA for evaluate_sim.py."
        )
    )
    parser.add_argument(
        "candidate_tsvs",
        nargs="+",
        help="candidate TSV path, or LABEL=PATH to control output labels",
    )
    parser.add_argument("--out", required=True, help="summary TSV output path")
    parser.add_argument("--records-out", help="optional annotated per-candidate TSV")
    parser.add_argument(
        "--strata-out",
        help=(
            "optional TSV summarizing candidate strata; defaults to grouping by "
            "side,status,novelty_status,truth_class"
        ),
    )
    parser.add_argument(
        "--strata-by",
        action="append",
        default=[],
        help=(
            "candidate column used by --strata-out; may be repeated. Defaults to "
            "side,status,novelty_status,truth_class"
        ),
    )
    parser.add_argument(
        "--gate-summary-out",
        help=(
            "optional TSV ranking simple numeric candidate gates against joined "
            "truth labels"
        ),
    )
    parser.add_argument(
        "--gate-field",
        action="append",
        default=[],
        help=(
            "numeric candidate column scanned by --gate-summary-out; may be "
            "repeated. Defaults to local novelty, same-component context, and "
            "source-support fields."
        ),
    )
    parser.add_argument(
        "--compound-gate-summary-out",
        help=(
            "optional TSV evaluating explicit ANDed numeric gates against joined "
            "truth labels"
        ),
    )
    parser.add_argument(
        "--compound-gate",
        action="append",
        default=[],
        help=(
            "compound numeric gate such as FIELD>=VALUE+OTHER_FIELD<=VALUE; may "
            "be repeated and is evaluated by --compound-gate-summary-out"
        ),
    )
    parser.add_argument(
        "--recommendation-out",
        help=(
            "optional one-row-per-label gate recommendation TSV with replay args "
            "for supported MinTx read-terminal knobs"
        ),
    )
    parser.add_argument(
        "--variant-plan-out",
        help=(
            "optional runner-ready compare-variant plan TSV from recommended "
            "read-terminal candidate gates"
        ),
    )
    parser.add_argument(
        "--recommend-min-records",
        type=int,
        default=1,
        help="minimum numeric rows required before a read-terminal gate can be recommended",
    )
    parser.add_argument(
        "--recommend-min-truth-supported-recall",
        type=float,
        default=1.0,
        help="minimum truth-supported candidate retention required for recommendation",
    )
    parser.add_argument(
        "--recommend-min-truth-uncontained-dropped",
        type=int,
        default=1,
        help="minimum truth-uncontained rows a recommended gate must drop",
    )
    parser.add_argument(
        "--recommend-min-truth-uncontained-drop-rate",
        type=float,
        default=0.0,
        help="minimum truth-uncontained drop fraction required for recommendation",
    )
    parser.add_argument(
        "--recommendation-require-max-shared-path-relation",
        choices=READ_TERMINAL_PATH_RELATION_GUARDS,
        default="any",
        help=(
            "append a native/compare max-shared path-relation guard to emitted "
            "read-terminal replay args"
        ),
    )
    parser.add_argument(
        "--require-recommendation",
        action="store_true",
        help="return non-zero if any label lacks a replayable candidate-gate recommendation",
    )
    parser.add_argument(
        "--candidate-fasta-out",
        help="optional FASTA containing each row's candidate_sequence",
    )
    parser.add_argument(
        "--per-record",
        action="append",
        default=[],
        help=(
            "optional evaluate_sim.py --per-record-out TSV; may be repeated and may "
            "use LABEL=PATH for label-specific joins"
        ),
    )
    parser.add_argument(
        "--boundary-container-records",
        action="append",
        default=[],
        help=(
            "optional boundary-join candidate records TSV; may be repeated and may "
            "use LABEL=PATH. Read-terminal rows whose record_idx matches a filtered "
            "container_idx are annotated as boundary-container source rows."
        ),
    )
    parser.add_argument(
        "--boundary-container-relation",
        action="append",
        default=[],
        help=(
            "container_relation accepted from --boundary-container-records; may be "
            "repeated or comma-separated. Defaults to exact."
        ),
    )
    parser.add_argument(
        "--boundary-container-allow-cross-component",
        action="store_true",
        help=(
            "include boundary container rows even when container_component_match is "
            "not true"
        ),
    )
    parser.add_argument(
        "--boundary-container-unmatched-out",
        help=(
            "optional TSV of filtered boundary-container records whose container_idx "
            "does not appear among read-terminal candidate record_idx values"
        ),
    )
    args = parser.parse_args()

    grouped: list[tuple[str, Path, list[dict[str, str]]]] = []
    all_rows: list[dict[str, str]] = []
    for spec in args.candidate_tsvs:
        label, path = parse_input_spec(spec)
        rows = read_candidate_tsv(path, label)
        grouped.append((label, path, rows))
        all_rows.extend(rows)

    if args.per_record:
        annotate_truth_records(all_rows, read_per_record_truth_specs(args.per_record))
    boundary_container_records = None
    if args.boundary_container_records:
        boundary_container_records = read_boundary_container_record_specs(
            args.boundary_container_records,
            parse_boundary_container_relations(args.boundary_container_relation),
            require_same_component=not args.boundary_container_allow_cross_component,
        )
        annotate_boundary_container_records(
            all_rows,
            boundary_container_records,
        )

    boundary_container_summaries = (
        summarize_boundary_container_matches(boundary_container_records, all_rows)
        if boundary_container_records is not None
        else {}
    )

    write_summary(Path(args.out), grouped, boundary_container_summaries)
    if args.records_out:
        write_records(Path(args.records_out), all_rows)
    if args.boundary_container_unmatched_out:
        if boundary_container_records is None:
            parser.error(
                "--boundary-container-unmatched-out requires --boundary-container-records"
            )
        write_boundary_container_unmatched_records(
            Path(args.boundary_container_unmatched_out),
            boundary_container_records,
            all_rows,
        )
    if args.strata_out:
        write_strata_summary(
            Path(args.strata_out),
            grouped,
            args.strata_by or DEFAULT_STRATA_BY,
        )
    gate_rows: list[dict[str, str]] = []
    if (
        args.gate_summary_out
        or args.recommendation_out
        or args.variant_plan_out
        or args.require_recommendation
    ):
        gate_rows = build_gate_summary_rows(grouped, args.gate_field or DEFAULT_GATE_FIELDS)
    if args.gate_summary_out:
        write_tsv(Path(args.gate_summary_out), gate_rows, GATE_SUMMARY_FIELDS)

    compound_gates: list[list[tuple[str, str, float]]] = []
    if (
        args.compound_gate_summary_out
        or args.recommendation_out
        or args.variant_plan_out
        or args.require_recommendation
    ):
        if args.compound_gate:
            try:
                compound_gates = [
                    parse_compound_gate_spec(spec) for spec in args.compound_gate
                ]
            except ValueError as err:
                parser.error(str(err))
    compound_gate_rows: list[dict[str, str]] = []
    if args.compound_gate_summary_out:
        if not args.compound_gate:
            parser.error("--compound-gate-summary-out requires at least one --compound-gate")
        compound_gate_rows = build_compound_gate_summary_rows(grouped, compound_gates)
        write_tsv(
            Path(args.compound_gate_summary_out),
            compound_gate_rows,
            COMPOUND_GATE_SUMMARY_FIELDS,
        )
    elif args.recommendation_out or args.variant_plan_out or args.require_recommendation:
        compound_gate_rows = build_compound_gate_summary_rows(grouped, compound_gates)

    recommendations: list[dict[str, str]] = []
    if args.recommendation_out or args.variant_plan_out or args.require_recommendation:
        recommendations = recommend_gate_rows(gate_rows + compound_gate_rows, args)
    if args.recommendation_out:
        write_tsv(Path(args.recommendation_out), recommendations, RECOMMENDATION_FIELDS)
    if args.variant_plan_out:
        write_tsv(Path(args.variant_plan_out), recommendations, RECOMMENDATION_FIELDS)
    if args.require_recommendation:
        missing = [
            row
            for row in recommendations
            if row.get("recommended") != "true"
        ]
        if missing:
            labels = ", ".join(row.get("label", "") or "<empty>" for row in missing)
            parser.error(f"no read-terminal candidate-gate recommendation for: {labels}")
    if args.candidate_fasta_out:
        write_candidate_fasta(Path(args.candidate_fasta_out), all_rows)
    return 0


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.stem, path


def read_candidate_tsv(path: Path, label: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open(newline="") as handle:
        for idx, row in enumerate(csv.DictReader(handle, delimiter="\t"), start=1):
            row = dict(row)
            row["label"] = label
            row["source"] = str(path)
            row["candidate_id"] = f"{safe_id(label)}_rt{idx}"
            row["truth_status"] = ""
            row["truth_class"] = "unknown"
            for field in TRUTH_FIELDS[2:]:
                row[field] = ""
            row.update(default_boundary_container_fields())
            rows.append(row)
    return rows


def read_per_record_truth_specs(
    specs: list[str],
) -> tuple[dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]]:
    label_index: dict[tuple[str, str], dict[str, str]] = {}
    record_index: dict[str, dict[str, str] | None] = {}
    for spec in specs:
        label, path = parse_input_spec(spec)
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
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
    rows: list[dict[str, str]],
    truth_rows: tuple[dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]],
) -> None:
    label_index, record_index = truth_rows
    for row in rows:
        truth = label_index.get((row["label"], row["candidate_id"]))
        if truth is None:
            truth = record_index.get(row["candidate_id"])
        if truth is None:
            continue
        truth_status = truth.get("status", "")
        row["truth_status"] = truth_status
        row["truth_class"] = truth_class(truth_status)
        row["truth_length"] = truth.get("length", "")
        row["truth_kmer_precision"] = truth.get("truth_kmer_precision", "")
        row["truth_novel_kmers"] = truth.get("novel_kmers", "")
        row["truth_best_truth_kmer_transcript"] = truth.get(
            "best_truth_kmer_transcript", ""
        )
        row["truth_best_truth_kmer_coverage"] = truth.get(
            "best_truth_kmer_coverage", ""
        )
        row["truth_best_truth_record_kmer_fraction"] = truth.get(
            "best_truth_record_kmer_fraction", ""
        )
        row["truth_uncontained_truth_kmer_supported"] = truth.get(
            "uncontained_truth_kmer_supported", ""
        )


def default_boundary_container_fields() -> dict[str, str]:
    values = {field: "0" for field in BOUNDARY_CONTAINER_FIELDS}
    values["boundary_container_source"] = "false"
    values["boundary_container_ids"] = ""
    return values


def parse_boundary_container_relations(values: list[str]) -> set[str]:
    relations = {
        relation.strip().lower()
        for value in values
        for relation in value.split(",")
        if relation.strip()
    }
    return relations or {"exact"}


def read_boundary_container_record_specs(
    specs: list[str],
    relations: set[str],
    *,
    require_same_component: bool,
) -> tuple[
    dict[tuple[str, str], list[dict[str, str]]],
    dict[str, list[dict[str, str]] | None],
    dict[str, list[dict[str, str]]],
]:
    label_index: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    record_rows: dict[str, list[dict[str, str]]] = defaultdict(list)
    record_labels: dict[str, set[str]] = defaultdict(set)
    by_label: dict[str, list[dict[str, str]]] = defaultdict(list)
    for spec in specs:
        label, path = parse_input_spec(spec)
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                container_idx = record_index_key(row.get("container_idx", ""))
                if not container_idx:
                    continue
                relation = row.get("container_relation", "").strip().lower()
                if relation not in relations:
                    continue
                if (
                    require_same_component
                    and not parse_bool(row.get("container_component_match", ""))
                ):
                    continue
                record = dict(row)
                record["_boundary_container_label"] = label
                record["_boundary_container_source"] = str(path)
                record["_boundary_container_idx_key"] = container_idx
                label_index[(label, container_idx)].append(record)
                record_rows[container_idx].append(record)
                record_labels[container_idx].add(label)
                by_label[label].append(record)

    record_index: dict[str, list[dict[str, str]] | None] = {}
    for record_idx, records in record_rows.items():
        record_index[record_idx] = (
            records if len(record_labels.get(record_idx, set())) == 1 else None
        )
    return dict(label_index), record_index, dict(by_label)


def annotate_boundary_container_records(
    rows: list[dict[str, str]],
    boundary_rows: tuple[
        dict[tuple[str, str], list[dict[str, str]]],
        dict[str, list[dict[str, str]] | None],
        dict[str, list[dict[str, str]]],
    ],
) -> None:
    label_index, record_index, _by_label = boundary_rows
    for row in rows:
        row.update(default_boundary_container_fields())
        record_idx = record_index_key(row.get("record_idx", ""))
        if not record_idx:
            continue
        matches = label_index.get((row["label"], record_idx))
        if matches is None:
            matches = record_index.get(record_idx)
        if not matches:
            continue
        truth_class_counts = Counter(boundary_truth_class(match) for match in matches)
        truth_status_counts = Counter(match.get("truth_status", "") for match in matches)
        ids = [
            record_id
            for match in matches
            if (record_id := match.get("record", "") or match.get("candidate_id", ""))
        ]
        row.update(
            {
                "boundary_container_source": "true",
                "boundary_container_records": str(len(matches)),
                "boundary_container_exact_records": str(
                    sum(
                        match.get("container_relation", "").strip().lower() == "exact"
                        for match in matches
                    )
                ),
                "boundary_container_same_component_records": str(
                    sum(
                        parse_bool(match.get("container_component_match", ""))
                        for match in matches
                    )
                ),
                "boundary_container_truth_supported_records": str(
                    truth_class_counts.get("truth_supported", 0)
                ),
                "boundary_container_truth_uncontained_records": str(
                    truth_class_counts.get("truth_uncontained", 0)
                ),
                "boundary_container_truth_contained_records": str(
                    truth_status_counts.get("truth_contained", 0)
                ),
                "boundary_container_contains_truth_records": str(
                    truth_status_counts.get("contains_truth", 0)
                ),
                "boundary_container_uncontained_records": str(
                    truth_status_counts.get("uncontained", 0)
                ),
                "boundary_container_ids": ",".join(ids),
            }
        )


def summarize_boundary_container_matches(
    boundary_rows: tuple[
        dict[tuple[str, str], list[dict[str, str]]],
        dict[str, list[dict[str, str]] | None],
        dict[str, list[dict[str, str]]],
    ],
    candidate_rows: list[dict[str, str]],
) -> dict[str, dict[str, str]]:
    _label_index, _record_index, by_label = boundary_rows
    candidate_record_idxs: dict[str, set[str]] = defaultdict(set)
    for row in candidate_rows:
        key = record_index_key(row.get("record_idx", ""))
        if key:
            candidate_record_idxs[row.get("label", "")].add(key)

    summaries: dict[str, dict[str, str]] = {}
    for label, records in by_label.items():
        candidate_keys = candidate_record_idxs.get(label, set())
        matched = [
            row
            for row in records
            if row.get("_boundary_container_idx_key", "") in candidate_keys
        ]
        unmatched = [
            row
            for row in records
            if row.get("_boundary_container_idx_key", "") not in candidate_keys
        ]
        summaries[label] = {
            "boundary_container_input_records": str(len(records)),
            "boundary_container_input_unique_containers": str(
                unique_boundary_container_count(records)
            ),
            "boundary_container_matched_records": str(len(matched)),
            "boundary_container_matched_unique_containers": str(
                unique_boundary_container_count(matched)
            ),
            "boundary_container_unmatched_records": str(len(unmatched)),
            "boundary_container_unmatched_unique_containers": str(
                unique_boundary_container_count(unmatched)
            ),
            "boundary_container_unmatched_truth_supported_records": str(
                sum(boundary_truth_class(row) == "truth_supported" for row in unmatched)
            ),
            "boundary_container_unmatched_truth_uncontained_records": str(
                sum(boundary_truth_class(row) == "truth_uncontained" for row in unmatched)
            ),
        }
    return summaries


def unique_boundary_container_count(rows: list[dict[str, str]]) -> int:
    return len(
        {
            row.get("_boundary_container_idx_key", "")
            for row in rows
            if row.get("_boundary_container_idx_key", "")
        }
    )


def default_boundary_container_summary_fields() -> dict[str, str]:
    return {field: "0" for field in BOUNDARY_CONTAINER_SUMMARY_FIELDS}


def write_boundary_container_unmatched_records(
    path: Path,
    boundary_rows: tuple[
        dict[tuple[str, str], list[dict[str, str]]],
        dict[str, list[dict[str, str]] | None],
        dict[str, list[dict[str, str]]],
    ],
    candidate_rows: list[dict[str, str]],
) -> None:
    _label_index, _record_index, by_label = boundary_rows
    candidate_record_idxs: dict[str, set[str]] = defaultdict(set)
    candidate_ids: dict[tuple[str, str], list[str]] = defaultdict(list)
    for row in candidate_rows:
        label = row.get("label", "")
        key = record_index_key(row.get("record_idx", ""))
        if not key:
            continue
        candidate_record_idxs[label].add(key)
        candidate_ids[(label, key)].append(row.get("candidate_id", ""))

    records = []
    for label, label_records in by_label.items():
        for row in label_records:
            key = row.get("_boundary_container_idx_key", "")
            if key in candidate_record_idxs.get(label, set()):
                continue
            out = dict(row)
            out["label"] = label
            out["boundary_container_source"] = row.get(
                "_boundary_container_source", ""
            )
            out["boundary_container_matched"] = "false"
            out["boundary_container_matching_candidate_ids"] = ",".join(
                candidate_ids.get((label, key), [])
            )
            records.append(out)

    metadata_fields = [
        "label",
        "boundary_container_source",
        "boundary_container_matched",
        "boundary_container_matching_candidate_ids",
    ]
    skipped = {
        "_boundary_container_label",
        "_boundary_container_source",
        "_boundary_container_idx_key",
    }
    original = []
    for row in records:
        for field in row:
            if field not in skipped and field not in metadata_fields and field not in original:
                original.append(field)
    write_tsv(path, records, metadata_fields + original)


def record_index_key(text: str) -> str:
    text = text.strip()
    if not text:
        return ""
    try:
        return str(parse_int(text))
    except ValueError:
        return text


def boundary_truth_class(row: dict[str, str]) -> str:
    value = row.get("truth_class", "")
    if value:
        return value
    return truth_class(row.get("truth_status", ""))


def truth_class(status: str) -> str:
    if status in TRUTH_SUPPORTED_STATUSES:
        return "truth_supported"
    if status in TRUTH_UNCONTAINED_STATUSES:
        return "truth_uncontained"
    return "unknown"


def write_summary(
    path: Path,
    grouped: list[tuple[str, Path, list[dict[str, str]]]],
    boundary_container_summaries: dict[str, dict[str, str]] | None = None,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=SUMMARY_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for label, source, rows in grouped:
            writer.writerow(
                summarize_rows(
                    label,
                    source,
                    rows,
                    (
                        boundary_container_summaries.get(label)
                        if boundary_container_summaries is not None
                        else None
                    ),
                )
            )


def write_strata_summary(
    path: Path,
    grouped: list[tuple[str, Path, list[dict[str, str]]]],
    strata_by: list[str],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    metric_fields = [field for field in SUMMARY_FIELDS if field not in {"label", "source"}]
    fieldnames = [
        "strata_by",
        "strata_key",
        "label",
        "source",
        *strata_by,
        *metric_fields,
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for label, source, rows in grouped:
            for key, strata_rows in grouped_strata(rows, strata_by):
                summary = summarize_rows(label, source, strata_rows)
                out_row = {
                    "strata_by": ",".join(strata_by),
                    "strata_key": format_strata_key(strata_by, key),
                    "label": summary["label"],
                    "source": summary["source"],
                }
                out_row.update(dict(zip(strata_by, key)))
                out_row.update({field: summary[field] for field in metric_fields})
                writer.writerow(out_row)


def grouped_strata(
    rows: list[dict[str, str]],
    strata_by: list[str],
) -> list[tuple[tuple[str, ...], list[dict[str, str]]]]:
    groups: dict[tuple[str, ...], list[dict[str, str]]] = {}
    for row in rows:
        key = tuple(row.get(field, "") for field in strata_by)
        groups.setdefault(key, []).append(row)
    return sorted(groups.items(), key=lambda item: item[0])


def format_strata_key(strata_by: list[str], key: tuple[str, ...]) -> str:
    return ",".join(f"{field}={value}" for field, value in zip(strata_by, key))


def write_gate_summary(
    path: Path,
    grouped: list[tuple[str, Path, list[dict[str, str]]]],
    fields: list[str],
) -> None:
    write_tsv(path, build_gate_summary_rows(grouped, fields), GATE_SUMMARY_FIELDS)


def build_gate_summary_rows(
    grouped: list[tuple[str, Path, list[dict[str, str]]]],
    fields: list[str],
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for label, source, candidates in grouped:
        for field in fields:
            rows.extend(gate_summary_rows(label, source, candidates, field))
    rows.sort(
        key=lambda row: (
            row["label"],
            row["field"],
            row["direction"],
            int(row["truth_supported_dropped"]),
            -int(row["truth_uncontained_dropped"]),
            float(row["threshold"]) if row["threshold"] else 0.0,
        )
    )
    return rows


def write_compound_gate_summary(
    path: Path,
    grouped: list[tuple[str, Path, list[dict[str, str]]]],
    gates: list[list[tuple[str, str, float]]],
) -> None:
    write_tsv(
        path,
        build_compound_gate_summary_rows(grouped, gates),
        COMPOUND_GATE_SUMMARY_FIELDS,
    )


def build_compound_gate_summary_rows(
    grouped: list[tuple[str, Path, list[dict[str, str]]]],
    gates: list[list[tuple[str, str, float]]],
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for label, source, candidates in grouped:
        for gate in gates:
            rows.append(summarize_compound_gate(label, source, candidates, gate))
    rows.sort(
        key=lambda row: (
            row["label"],
            int(row["truth_supported_dropped"]),
            -int(row["truth_uncontained_dropped"]),
            row["gate"],
        )
    )
    return rows


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def gate_summary_rows(
    label: str,
    source: Path,
    rows: list[dict[str, str]],
    field: str,
) -> list[dict[str, str]]:
    valued = [
        (row, value)
        for row in rows
        if (value := parse_optional_float(row.get(field, ""))) is not None
    ]
    thresholds = sorted({value for _, value in valued})
    out_rows: list[dict[str, str]] = []
    for direction in ["min", "max"]:
        for threshold in thresholds:
            out_rows.append(
                summarize_gate(label, source, field, direction, threshold, valued)
            )
    return out_rows


def summarize_gate(
    label: str,
    source: Path,
    field: str,
    direction: str,
    threshold: float,
    valued: list[tuple[dict[str, str], float]],
) -> dict[str, str]:
    evaluated = [
        (row, value >= threshold if direction == "min" else value <= threshold)
        for row, value in valued
    ]
    return {
        "label": label,
        "source": str(source),
        "field": field,
        "direction": direction,
        "threshold": format_optional_float(threshold),
        **summarize_gate_metrics(evaluated),
    }


def summarize_compound_gate(
    label: str,
    source: Path,
    rows: list[dict[str, str]],
    gate: list[tuple[str, str, float]],
) -> dict[str, str]:
    evaluated: list[tuple[dict[str, str], bool]] = []
    for row in rows:
        passes = evaluate_compound_gate(row, gate)
        if passes is not None:
            evaluated.append((row, passes))
    return {
        "label": label,
        "source": str(source),
        "gate": format_compound_gate(gate),
        "term_count": str(len(gate)),
        **summarize_gate_metrics(evaluated),
    }


def evaluate_compound_gate(
    row: dict[str, str],
    gate: list[tuple[str, str, float]],
) -> bool | None:
    values: list[tuple[float, str, float]] = []
    for field, direction, threshold in gate:
        value = parse_optional_float(row.get(field, ""))
        if value is None:
            return None
        values.append((value, direction, threshold))
    for value, direction, threshold in values:
        if direction == "min" and value < threshold:
            return False
        if direction == "max" and value > threshold:
            return False
    return True


def summarize_gate_metrics(
    evaluated: list[tuple[dict[str, str], bool]],
) -> dict[str, str]:
    kept = [row for row, passes in evaluated if passes]
    truth_supported_total = 0
    truth_supported_kept = 0
    truth_uncontained_total = 0
    truth_uncontained_kept = 0
    for row, passes in evaluated:
        truth = row.get("truth_class", "")
        if truth == "truth_supported":
            truth_supported_total += 1
            if passes:
                truth_supported_kept += 1
        elif truth == "truth_uncontained":
            truth_uncontained_total += 1
            if passes:
                truth_uncontained_kept += 1

    truth_supported_dropped = truth_supported_total - truth_supported_kept
    truth_uncontained_dropped = truth_uncontained_total - truth_uncontained_kept
    local_rescue_statuses = {"local_pass", "source_local_pass"}
    return {
        "numeric_records": str(len(evaluated)),
        "truth_evaluated_records": str(
            truth_supported_total + truth_uncontained_total
        ),
        "truth_supported_total": str(truth_supported_total),
        "truth_supported_kept": str(truth_supported_kept),
        "truth_supported_dropped": str(truth_supported_dropped),
        "truth_supported_recall": format_ratio(
            truth_supported_kept, truth_supported_total
        ),
        "truth_uncontained_total": str(truth_uncontained_total),
        "truth_uncontained_kept": str(truth_uncontained_kept),
        "truth_uncontained_dropped": str(truth_uncontained_dropped),
        "truth_uncontained_drop_rate": format_ratio(
            truth_uncontained_dropped, truth_uncontained_total
        ),
        "unknown_truth_kept": str(
            sum(
                row.get("truth_class") not in {"truth_supported", "truth_uncontained"}
                for row in kept
            )
        ),
        "candidate_contains_same_component_records_kept": str(
            sum_int(kept, "candidate_contains_same_component_records")
        ),
        "candidate_contains_same_component_rows_kept": str(
            sum(
                parse_int(row.get("candidate_contains_same_component_records", "0")) > 0
                for row in kept
            )
        ),
        "accepted_kept": str(sum(row.get("status") == "accepted" for row in kept)),
        "novelty_rejected_kept": str(
            sum(row.get("status") == "novelty_rejected" for row in kept)
        ),
        "local_pass_kept": str(
            sum(row.get("novelty_status") in local_rescue_statuses for row in kept)
        ),
        "source_local_pass_kept": str(
            sum(row.get("novelty_status") == "source_local_pass" for row in kept)
        ),
    }


def parse_compound_gate_spec(spec: str) -> list[tuple[str, str, float]]:
    terms: list[tuple[str, str, float]] = []
    for raw_term in spec.split("+"):
        term = raw_term.strip()
        if not term:
            raise ValueError(f"empty compound gate term in {spec!r}")
        field, direction, threshold = parse_compound_gate_term(term, spec)
        terms.append((field, direction, threshold))
    if not terms:
        raise ValueError(f"empty compound gate {spec!r}")
    return terms


def parse_compound_gate_term(term: str, spec: str) -> tuple[str, str, float]:
    for operator, direction in [(">=", "min"), ("<=", "max"), ("=", "min")]:
        if operator not in term:
            continue
        field, raw_threshold = term.split(operator, 1)
        field = field.strip()
        raw_threshold = raw_threshold.strip()
        if not field or not raw_threshold:
            raise ValueError(f"invalid compound gate term {term!r} in {spec!r}")
        threshold = parse_optional_float(raw_threshold)
        if threshold is None:
            raise ValueError(f"invalid numeric threshold in compound gate term {term!r}")
        return field, direction, threshold
    raise ValueError(
        f"compound gate term {term!r} must use >=, <=, or = in {spec!r}"
    )


def format_compound_gate(gate: list[tuple[str, str, float]]) -> str:
    parts = []
    for field, direction, threshold in gate:
        operator = ">=" if direction == "min" else "<="
        parts.append(f"{field}{operator}{format_optional_float(threshold)}")
    return "+".join(parts)


def recommend_gate_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    by_label: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        annotated = recommendation_base_row(row, args)
        status, reason = recommendation_status(annotated, args)
        annotated["recommendation_status"] = status
        annotated["recommendation_reason"] = reason
        annotated["recommendation_score"] = format_optional_float(
            recommendation_score(annotated)
        )
        by_label[annotated.get("label", "")].append(annotated)

    out: list[dict[str, str]] = []
    for label, label_rows in sorted(by_label.items()):
        candidates = [
            row for row in label_rows if row["recommendation_status"] == "candidate"
        ]
        candidates.sort(key=recommendation_sort_key)
        for rank, row in enumerate(candidates, start=1):
            row["recommendation_rank"] = str(rank)
            if rank == 1:
                row["recommended"] = "true"
                row["recommendation_status"] = "recommended"
                row["recommendation_reason"] = "passes_retention_and_rejects_rows"
                add_variant_plan_fields(row)
                out.append(row)
        if candidates:
            continue
        reason = ";".join(
            sorted(
                {
                    f"{row['recommendation_status']}:{row['recommendation_reason']}"
                    for row in label_rows
                }
            )
        )
        out.append(empty_recommendation_row(label, label_rows, reason))
    if not rows:
        out.append(empty_recommendation_row("", [], "no_gate_rows"))
    return out


def recommendation_base_row(
    row: dict[str, str],
    args: argparse.Namespace,
) -> dict[str, str]:
    terms = gate_terms_from_row(row)
    mintx_arg, compare_arg, unsupported = replay_args_for_terms(terms)
    mintx_arg, compare_arg = append_path_relation_guard_args(
        mintx_arg,
        compare_arg,
        args.recommendation_require_max_shared_path_relation,
    )
    out = {
        field: row.get(field, "")
        for field in [
            "label",
            "source",
            "numeric_records",
            "truth_evaluated_records",
            "truth_supported_total",
            "truth_supported_kept",
            "truth_supported_dropped",
            "truth_supported_recall",
            "truth_uncontained_total",
            "truth_uncontained_kept",
            "truth_uncontained_dropped",
            "truth_uncontained_drop_rate",
            "unknown_truth_kept",
            "candidate_contains_same_component_records_kept",
            "candidate_contains_same_component_rows_kept",
            "accepted_kept",
            "novelty_rejected_kept",
            "local_pass_kept",
            "source_local_pass_kept",
        ]
    }
    out["recommended"] = "false"
    out["recommendation_rank"] = ""
    out["recommendation_status"] = ""
    out["recommendation_reason"] = ""
    out["recommendation_score"] = ""
    out["gate"] = gate_label_from_row(row)
    out["term_count"] = str(len(terms))
    out["mintx_arg"] = mintx_arg
    out["compare_arg"] = compare_arg
    out["panel_arg"] = compare_arg
    out["compare_variant"] = ""
    out["compare_variant_arg"] = ""
    out["required_report_sum"] = read_terminal_required_report_sum(compare_arg)
    out["required_eval_sum_delta"] = row.get(
        "required_eval_sum_delta",
        "",
    ) or read_terminal_required_eval_sum_delta(compare_arg)
    out["candidate_delta_gate"] = row.get(
        "candidate_delta_gate",
        "",
    ) or read_terminal_candidate_delta_gate(compare_arg)
    out["required_summary_sum_delta"] = (
        row.get("required_summary_sum_delta", "") or out["candidate_delta_gate"]
    )
    out["_unsupported_replay_terms"] = ",".join(unsupported)
    return out


def recommendation_status(
    row: dict[str, str],
    args: argparse.Namespace,
) -> tuple[str, str]:
    if row.get("_unsupported_replay_terms"):
        return "unsupported_replay_gate", row["_unsupported_replay_terms"]
    if not row.get("compare_arg"):
        return "unsupported_replay_gate", "no_replay_arg"
    if parse_int(row.get("numeric_records", "0")) < args.recommend_min_records:
        return "too_few_records", f"numeric_records<{args.recommend_min_records}"
    if parse_int(row.get("truth_supported_total", "0")) == 0:
        return "no_truth_supported_rows", "truth_supported_total=0"
    recall = parse_optional_float(row.get("truth_supported_recall", "")) or 0.0
    if recall < args.recommend_min_truth_supported_recall:
        return (
            "truth_supported_loss",
            f"truth_supported_recall<{args.recommend_min_truth_supported_recall:.6f}",
        )
    dropped = parse_int(row.get("truth_uncontained_dropped", "0"))
    if dropped < args.recommend_min_truth_uncontained_dropped:
        return (
            "insufficient_truth_uncontained_drop",
            f"truth_uncontained_dropped<{args.recommend_min_truth_uncontained_dropped}",
        )
    drop_rate = parse_optional_float(row.get("truth_uncontained_drop_rate", "")) or 0.0
    if drop_rate < args.recommend_min_truth_uncontained_drop_rate:
        return (
            "insufficient_truth_uncontained_drop_rate",
            f"truth_uncontained_drop_rate<{args.recommend_min_truth_uncontained_drop_rate:.6f}",
        )
    return "candidate", "passes"


def recommendation_score(row: dict[str, str]) -> float:
    dropped = parse_int(row.get("truth_uncontained_dropped", "0"))
    drop_rate = parse_optional_float(row.get("truth_uncontained_drop_rate", "")) or 0.0
    contained = parse_int(
        row.get("candidate_contains_same_component_records_kept", "0")
    )
    source_local = parse_int(row.get("source_local_pass_kept", "0"))
    accepted_kept = parse_int(row.get("accepted_kept", "0"))
    return dropped + drop_rate + contained / 100.0 + source_local / 10000.0 + accepted_kept / 1000000.0


def recommendation_sort_key(
    row: dict[str, str],
) -> tuple[int, float, int, int, int, int, str]:
    return (
        -parse_int(row.get("truth_uncontained_dropped", "0")),
        -(parse_optional_float(row.get("truth_uncontained_drop_rate", "")) or 0.0),
        -parse_int(row.get("candidate_contains_same_component_records_kept", "0")),
        -parse_int(row.get("source_local_pass_kept", "0")),
        -parse_int(row.get("accepted_kept", "0")),
        parse_int(row.get("term_count", "0")),
        row.get("gate", ""),
    )


def empty_recommendation_row(
    label: str,
    rows: list[dict[str, str]],
    reason: str,
) -> dict[str, str]:
    source = rows[0].get("source", "") if rows else ""
    return {
        field: ""
        for field in RECOMMENDATION_FIELDS
    } | {
        "label": label,
        "source": source,
        "recommended": "false",
        "recommendation_status": "no_recommendation",
        "recommendation_reason": reason,
    }


def add_variant_plan_fields(row: dict[str, str]) -> None:
    compare_variant = gate_variant_label(
        row.get("label", ""),
        row.get("gate", ""),
        row.get("compare_arg", ""),
    )
    row["compare_variant"] = compare_variant
    row["compare_variant_arg"] = compare_variant_arg(
        compare_variant,
        row.get("compare_arg", ""),
    )


def gate_terms_from_row(row: dict[str, str]) -> list[tuple[str, str, float]]:
    if row.get("gate"):
        try:
            return parse_compound_gate_spec(row["gate"])
        except ValueError:
            return []
    field = row.get("field", "")
    direction = row.get("direction", "")
    threshold = parse_optional_float(row.get("threshold", ""))
    if field and direction in {"min", "max"} and threshold is not None:
        return [(field, direction, threshold)]
    return []


def gate_label_from_row(row: dict[str, str]) -> str:
    if row.get("gate"):
        return row["gate"]
    field = row.get("field", "")
    direction = row.get("direction", "")
    threshold = parse_optional_float(row.get("threshold", ""))
    if not field or direction not in {"min", "max"} or threshold is None:
        return ""
    operator = ">=" if direction == "min" else "<="
    return f"{field}{operator}{format_optional_float(threshold)}"


def replay_args_for_terms(
    terms: list[tuple[str, str, float]],
) -> tuple[str, str, list[str]]:
    mintx_parts: list[str] = []
    compare_parts: list[str] = []
    unsupported: list[str] = []
    for field, direction, threshold in terms:
        mapped = replay_args_for_term(field, direction, threshold)
        if mapped is None:
            operator = ">=" if direction == "min" else "<="
            unsupported.append(f"{field}{operator}{format_optional_float(threshold)}")
            continue
        mintx_parts.extend(mapped[0])
        compare_parts.extend(mapped[1])
    return " ".join(mintx_parts), " ".join(compare_parts), unsupported


def append_path_relation_guard_args(
    mintx_arg: str,
    compare_arg: str,
    guard: str,
) -> tuple[str, str]:
    if not compare_arg or not guard or guard == "any":
        return mintx_arg, compare_arg
    mintx_parts = shlex.split(mintx_arg) if mintx_arg else []
    compare_parts = shlex.split(compare_arg)
    mintx_parts.extend(
        [
            "--component-read-terminal-extend-require-max-shared-path-relation",
            guard,
        ]
    )
    compare_parts.extend(
        [
            "--mintx-component-read-terminal-extend-require-max-shared-path-relation",
            guard,
        ]
    )
    return " ".join(mintx_parts), " ".join(compare_parts)


def replay_args_for_term(
    field: str,
    direction: str,
    threshold: float,
) -> tuple[list[str], list[str]] | None:
    value = format_cli_number(threshold)
    int_value = format_cli_int(threshold)
    if field == "novel_kmer_fraction" and direction == "min":
        return (
            ["--component-read-terminal-extend-min-novel-kmer-fraction", value],
            ["--mintx-component-read-terminal-extend-min-novel-kmer-fraction", value],
        )
    if field == "introduced_novel_kmer_fraction" and direction == "min":
        return (
            ["--component-read-terminal-extend-min-local-novel-kmer-fraction", value],
            [
                "--mintx-component-read-terminal-extend-min-local-novel-kmer-fraction",
                value,
            ],
        )
    if field == "source_mean_cov" and direction == "min":
        return (
            ["--component-read-terminal-extend-min-source-mean-cov", value],
            ["--mintx-component-read-terminal-extend-min-source-mean-cov", value],
        )
    if field == "source_bridge_support_sum" and direction == "min":
        return (
            ["--component-read-terminal-extend-min-source-bridge-support-sum", int_value],
            ["--mintx-component-read-terminal-extend-min-source-bridge-support-sum", int_value],
        )
    if field == "candidate_contains_same_component_records" and direction == "min":
        return (
            [
                "--component-read-terminal-extend-prefix-min-contained-records",
                int_value,
                "--component-read-terminal-extend-suffix-min-contained-records",
                int_value,
            ],
            [
                "--mintx-component-read-terminal-extend-prefix-min-contained-records",
                int_value,
                "--mintx-component-read-terminal-extend-suffix-min-contained-records",
                int_value,
            ],
        )
    if field == "candidate_terminal_same_component_shared_fraction" and direction == "max":
        return (
            [
                "--component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction",
                value,
                "--component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction",
                value,
            ],
            [
                "--mintx-component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction",
                value,
                "--mintx-component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction",
                value,
            ],
        )
    if field == "candidate_max_same_component_shared_fraction" and direction == "max":
        return (
            [
                "--component-read-terminal-extend-prefix-max-same-component-shared-fraction",
                value,
                "--component-read-terminal-extend-suffix-max-same-component-shared-fraction",
                value,
            ],
            [
                "--mintx-component-read-terminal-extend-prefix-max-same-component-shared-fraction",
                value,
                "--mintx-component-read-terminal-extend-suffix-max-same-component-shared-fraction",
                value,
            ],
        )
    return None


def format_cli_number(value: float) -> str:
    return f"{value:.12g}"


def format_cli_int(value: float) -> str:
    return str(int(round(value)))


def gate_variant_label(label: str, gate: str, compare_arg: str = "") -> str:
    parts = ["rtgate"]
    if label:
        parts.append(safe_id(label))
    if gate:
        parts.append(safe_id(gate))
    guard = compare_arg_path_relation_guard(compare_arg)
    if guard and guard != "any":
        parts.append(f"guard_{safe_id(guard)}")
    return "_".join(parts)


def compare_arg_path_relation_guard(compare_arg: str) -> str:
    if not compare_arg:
        return ""
    tokens = shlex.split(compare_arg)
    for idx, token in enumerate(tokens[:-1]):
        if token == "--mintx-component-read-terminal-extend-require-max-shared-path-relation":
            return tokens[idx + 1]
    return ""


def compare_variant_arg(compare_variant: str, compare_arg: str) -> str:
    if not compare_variant or not compare_arg:
        return ""
    return (
        f"--compare-variant {shlex.quote(compare_variant)} "
        f"{shlex.quote(compare_arg)}"
    )


def read_terminal_required_report_sum(compare_arg: str) -> str:
    if not compare_arg:
        return ""
    return "component_path_read_terminal_extended_paths>=1"


def read_terminal_required_eval_sum_delta(compare_arg: str) -> str:
    if not compare_arg:
        return ""
    return DEFAULT_READ_TERMINAL_EVAL_SUM_DELTA


def read_terminal_candidate_delta_gate(compare_arg: str) -> str:
    if not compare_arg:
        return ""
    return "recall_failure_completion_extend_transcripts<=-1"


def summarize_rows(
    label: str,
    source: Path,
    rows: list[dict[str, str]],
    boundary_container_summary: dict[str, str] | None = None,
) -> dict[str, str]:
    status_counts = Counter(row.get("status", "") for row in rows)
    side_counts = Counter(row.get("side", "") for row in rows)
    raw_counts = Counter(row.get("raw_status", "") for row in rows)
    novelty_counts = Counter(row.get("novelty_status", "") for row in rows)
    truth_rows = [row for row in rows if row.get("truth_status")]
    truth_status_counts = Counter(row.get("truth_status", "") for row in truth_rows)
    truth_class_counts = Counter(row.get("truth_class", "") for row in truth_rows)
    accepted = [row for row in rows if row.get("status") == "accepted"]
    local_rescue_statuses = {"local_pass", "source_local_pass"}
    local_pass = [
        row for row in rows if row.get("novelty_status") in local_rescue_statuses
    ]
    source_local_pass = [
        row for row in rows if row.get("novelty_status") == "source_local_pass"
    ]
    boundary_container_source = [
        row for row in rows if parse_bool(row.get("boundary_container_source", ""))
    ]
    summary = {
        "label": label,
        "source": str(source),
        "rows": str(len(rows)),
        "prefix_rows": str(side_counts.get("prefix", 0)),
        "suffix_rows": str(side_counts.get("suffix", 0)),
        "accepted": str(status_counts.get("accepted", 0)),
        "novelty_rejected": str(status_counts.get("novelty_rejected", 0)),
        "raw_rejected": str(status_counts.get("raw_rejected", 0)),
        "support_rejected": str(status_counts.get("support_rejected", 0)),
        "raw_guaranteed": str(raw_counts.get("guaranteed", 0)),
        "raw_recounted": str(raw_counts.get("recounted", 0)),
        "raw_not_required": str(raw_counts.get("not_required", 0)),
        "novelty_global_pass": str(novelty_counts.get("global_pass", 0)),
        "novelty_local_pass": str(novelty_counts.get("local_pass", 0)),
        "novelty_source_local_pass": str(
            novelty_counts.get("source_local_pass", 0)
        ),
        "novelty_rejected_status": str(novelty_counts.get("rejected", 0)),
        "novelty_source_rejected_status": str(
            novelty_counts.get("source_rejected", 0)
        ),
        "extension_bases_sum": str(sum_int(rows, "extension_bases")),
        "trimmed_extension_bases_sum": str(sum_int(rows, "trimmed_extension_bases")),
        "candidate_bases_sum": str(
            sum(len(row.get("candidate_sequence", "")) for row in rows)
        ),
        "introduced_novel_fraction_min": format_optional_float(
            min_float(rows, "introduced_novel_kmer_fraction")
        ),
        "introduced_novel_fraction_median": format_optional_float(
            median_float(rows, "introduced_novel_kmer_fraction")
        ),
        "introduced_novel_fraction_max": format_optional_float(
            max_float(rows, "introduced_novel_kmer_fraction")
        ),
        "component_introduced_novel_fraction_min": format_optional_float(
            min_float(rows, "component_introduced_novel_kmer_fraction")
        ),
        "component_introduced_novel_fraction_median": format_optional_float(
            median_float(rows, "component_introduced_novel_kmer_fraction")
        ),
        "component_introduced_novel_fraction_max": format_optional_float(
            max_float(rows, "component_introduced_novel_kmer_fraction")
        ),
        "whole_record_novel_fraction_min": format_optional_float(
            min_float(rows, "novel_kmer_fraction")
        ),
        "whole_record_novel_fraction_median": format_optional_float(
            median_float(rows, "novel_kmer_fraction")
        ),
        "whole_record_novel_fraction_max": format_optional_float(
            max_float(rows, "novel_kmer_fraction")
        ),
        "candidate_contains_same_component_records_sum": str(
            sum_int(rows, "candidate_contains_same_component_records")
        ),
        "candidate_contains_same_component_rows": str(
            sum(
                parse_int(row.get("candidate_contains_same_component_records", "0")) > 0
                for row in rows
            )
        ),
        "candidate_contained_by_same_component_records_sum": str(
            sum_int(rows, "candidate_contained_by_same_component_records")
        ),
        "candidate_contained_by_same_component_rows": str(
            sum(
                parse_int(row.get("candidate_contained_by_same_component_records", "0")) > 0
                for row in rows
            )
        ),
        "candidate_max_same_component_shared_fraction_min": format_optional_float(
            min_float(rows, "candidate_max_same_component_shared_fraction")
        ),
        "candidate_max_same_component_shared_fraction_median": format_optional_float(
            median_float(rows, "candidate_max_same_component_shared_fraction")
        ),
        "candidate_max_same_component_shared_fraction_max": format_optional_float(
            max_float(rows, "candidate_max_same_component_shared_fraction")
        ),
        "candidate_terminal_same_component_shared_fraction_min": format_optional_float(
            min_float(rows, "candidate_terminal_same_component_shared_fraction")
        ),
        "candidate_terminal_same_component_shared_fraction_median": format_optional_float(
            median_float(rows, "candidate_terminal_same_component_shared_fraction")
        ),
        "candidate_terminal_same_component_shared_fraction_max": format_optional_float(
            max_float(rows, "candidate_terminal_same_component_shared_fraction")
        ),
        "extension_same_component_shared_fraction_min": format_optional_float(
            min_float(rows, "extension_same_component_shared_fraction")
        ),
        "extension_same_component_shared_fraction_median": format_optional_float(
            median_float(rows, "extension_same_component_shared_fraction")
        ),
        "extension_same_component_shared_fraction_max": format_optional_float(
            max_float(rows, "extension_same_component_shared_fraction")
        ),
        "source_bases_min": format_optional_float(min_float(rows, "source_bases")),
        "source_bases_median": format_optional_float(median_float(rows, "source_bases")),
        "source_bases_max": format_optional_float(max_float(rows, "source_bases")),
        "source_component_anchor_parts_min": format_optional_float(
            min_float(rows, "source_component_anchor_parts")
        ),
        "source_component_anchor_parts_median": format_optional_float(
            median_float(rows, "source_component_anchor_parts")
        ),
        "source_component_anchor_parts_max": format_optional_float(
            max_float(rows, "source_component_anchor_parts")
        ),
        "source_bridge_edges_min": format_optional_float(
            min_float(rows, "source_bridge_edges")
        ),
        "source_bridge_edges_median": format_optional_float(
            median_float(rows, "source_bridge_edges")
        ),
        "source_bridge_edges_max": format_optional_float(
            max_float(rows, "source_bridge_edges")
        ),
        "source_graph_fill_fraction_min": format_optional_float(
            min_float(rows, "source_graph_fill_fraction")
        ),
        "source_graph_fill_fraction_median": format_optional_float(
            median_float(rows, "source_graph_fill_fraction")
        ),
        "source_graph_fill_fraction_max": format_optional_float(
            max_float(rows, "source_graph_fill_fraction")
        ),
        "source_bridge_support_sum_min": format_optional_float(
            min_float(rows, "source_bridge_support_sum")
        ),
        "source_bridge_support_sum_median": format_optional_float(
            median_float(rows, "source_bridge_support_sum")
        ),
        "source_bridge_support_sum_max": format_optional_float(
            max_float(rows, "source_bridge_support_sum")
        ),
        "source_mean_cov_min": format_optional_float(min_float(rows, "source_mean_cov")),
        "source_mean_cov_median": format_optional_float(
            median_float(rows, "source_mean_cov")
        ),
        "source_mean_cov_max": format_optional_float(max_float(rows, "source_mean_cov")),
        "boundary_container_source_rows": str(len(boundary_container_source)),
        "boundary_container_source_accepted": str(
            sum(row.get("status") == "accepted" for row in boundary_container_source)
        ),
        "boundary_container_source_novelty_rejected": str(
            sum(
                row.get("status") == "novelty_rejected"
                for row in boundary_container_source
            )
        ),
        "boundary_container_source_support_rejected": str(
            sum(
                row.get("status") == "support_rejected"
                for row in boundary_container_source
            )
        ),
        "boundary_container_source_local_pass": str(
            sum(
                row.get("novelty_status") in local_rescue_statuses
                for row in boundary_container_source
            )
        ),
        "boundary_container_source_source_local_pass": str(
            sum(
                row.get("novelty_status") == "source_local_pass"
                for row in boundary_container_source
            )
        ),
        "boundary_container_source_extension_bases_sum": str(
            sum_int(boundary_container_source, "extension_bases")
        ),
        "boundary_container_records_sum": str(
            sum_int(rows, "boundary_container_records")
        ),
        "boundary_container_exact_records_sum": str(
            sum_int(rows, "boundary_container_exact_records")
        ),
        "boundary_container_same_component_records_sum": str(
            sum_int(rows, "boundary_container_same_component_records")
        ),
        "boundary_container_truth_supported_records_sum": str(
            sum_int(rows, "boundary_container_truth_supported_records")
        ),
        "boundary_container_truth_uncontained_records_sum": str(
            sum_int(rows, "boundary_container_truth_uncontained_records")
        ),
        "boundary_container_source_candidate_truth_supported_records": str(
            sum(
                row.get("truth_class") == "truth_supported"
                for row in boundary_container_source
            )
        ),
        "boundary_container_source_candidate_truth_uncontained_records": str(
            sum(
                row.get("truth_class") == "truth_uncontained"
                for row in boundary_container_source
            )
        ),
        **(
            boundary_container_summary
            if boundary_container_summary is not None
            else default_boundary_container_summary_fields()
        ),
        "truth_evaluated_records": str(len(truth_rows)),
        "truth_supported_records": str(truth_class_counts.get("truth_supported", 0)),
        "truth_contained_records": str(truth_status_counts.get("truth_contained", 0)),
        "contains_truth_records": str(truth_status_counts.get("contains_truth", 0)),
        "truth_uncontained_records": str(truth_class_counts.get("truth_uncontained", 0)),
        "truth_uncontained_truth_kmer_supported_records": str(
            sum_bool(truth_rows, "truth_uncontained_truth_kmer_supported")
        ),
        "truth_uncontained_novel_records": str(
            sum(
                row.get("truth_class") == "truth_uncontained"
                and parse_int(row.get("truth_novel_kmers", "0")) > 0
                for row in truth_rows
            )
        ),
        "accepted_truth_supported_records": str(
            sum(row.get("truth_class") == "truth_supported" for row in accepted)
        ),
        "accepted_truth_uncontained_records": str(
            sum(row.get("truth_class") == "truth_uncontained" for row in accepted)
        ),
        "local_pass_truth_supported_records": str(
            sum(row.get("truth_class") == "truth_supported" for row in local_pass)
        ),
        "local_pass_truth_uncontained_records": str(
            sum(row.get("truth_class") == "truth_uncontained" for row in local_pass)
        ),
        "source_local_pass_truth_supported_records": str(
            sum(row.get("truth_class") == "truth_supported" for row in source_local_pass)
        ),
        "source_local_pass_truth_uncontained_records": str(
            sum(
                row.get("truth_class") == "truth_uncontained"
                for row in source_local_pass
            )
        ),
    }
    return summary


def write_records(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["candidate_id", "label", "source"] + original_fields(rows) + TRUTH_FIELDS
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def original_fields(rows: list[dict[str, str]]) -> list[str]:
    skipped = {"candidate_id", "label", "source", *TRUTH_FIELDS}
    fields: list[str] = []
    for row in rows:
        for field in row:
            if field not in skipped and field not in fields:
                fields.append(field)
    return fields


def write_candidate_fasta(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for row in rows:
            seq = row.get("candidate_sequence", "")
            if not seq:
                continue
            header = [
                row["candidate_id"],
                f"label={row['label']}",
                f"record_idx={row.get('record_idx', '')}",
                f"component_id={row.get('component_id', '')}",
                f"side={row.get('side', '')}",
                f"status={row.get('status', '')}",
                f"novelty_status={row.get('novelty_status', '')}",
                f"raw_status={row.get('raw_status', '')}",
                f"extension_bases={row.get('extension_bases', '')}",
                f"trimmed_extension_bases={row.get('trimmed_extension_bases', '')}",
                f"introduced_novel_kmer_fraction={row.get('introduced_novel_kmer_fraction', '')}",
                f"component_introduced_novel_kmer_fraction={row.get('component_introduced_novel_kmer_fraction', '')}",
                f"candidate_terminal_same_component_shared_fraction={row.get('candidate_terminal_same_component_shared_fraction', '')}",
                f"extension_same_component_shared_fraction={row.get('extension_same_component_shared_fraction', '')}",
                f"source_bridge_edges={row.get('source_bridge_edges', '')}",
                f"source_graph_fill_fraction={row.get('source_graph_fill_fraction', '')}",
                f"source_bridge_support_sum={row.get('source_bridge_support_sum', '')}",
                f"source_mean_cov={row.get('source_mean_cov', '')}",
            ]
            handle.write(">" + " ".join(header) + "\n")
            for start in range(0, len(seq), 80):
                handle.write(seq[start : start + 80] + "\n")


def safe_id(value: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_")
    return safe or "readterm"


def sum_int(rows: list[dict[str, str]], field: str) -> int:
    return sum(parse_int(row.get(field, "0")) for row in rows)


def sum_bool(rows: list[dict[str, str]], field: str) -> int:
    return sum(parse_bool(row.get(field, "")) for row in rows)


def float_values(rows: list[dict[str, str]], field: str) -> list[float]:
    values = []
    for row in rows:
        text = row.get(field, "")
        value = parse_optional_float(text)
        if value is None:
            continue
        values.append(value)
    return values


def min_float(rows: list[dict[str, str]], field: str) -> float | None:
    values = float_values(rows, field)
    return min(values) if values else None


def median_float(rows: list[dict[str, str]], field: str) -> float | None:
    values = float_values(rows, field)
    return statistics.median(values) if values else None


def max_float(rows: list[dict[str, str]], field: str) -> float | None:
    values = float_values(rows, field)
    return max(values) if values else None


def parse_int(text: str) -> int:
    if text == "":
        return 0
    return int(float(text))


def parse_bool(text: str) -> bool:
    return text in {"1", "true", "True", "yes", "Y"}


def parse_optional_float(text: str) -> float | None:
    if text == "":
        return None
    try:
        return float(text)
    except ValueError:
        return None


def format_ratio(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return ""
    return f"{numerator / denominator:.6f}"


def format_optional_float(value: float | None) -> str:
    if value is None:
        return ""
    return f"{value:.6f}"


if __name__ == "__main__":
    raise SystemExit(main())
