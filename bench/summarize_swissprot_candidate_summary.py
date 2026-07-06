#!/usr/bin/env python3
"""Summarize Swiss-Prot candidate evidence against optional truth labels."""

from __future__ import annotations

import argparse
import csv
import re
import shlex
import statistics
from collections import defaultdict
from pathlib import Path


TRUTH_SUPPORTED_STATUSES = {"truth_contained", "contains_truth"}
TRUTH_UNCONTAINED_STATUSES = {"uncontained"}
PROTEIN_CLASSES = ["strong_unique", "ambiguous_top_hit", "discordant_hsps", "no_hit"]
DEFAULT_STRATA_BY = [
    "protein_guidance_class",
    "top_hit_ambiguous",
    "top_subject_monotonic",
    "top_frame_consistent",
    "truth_class",
]
DEFAULT_GATE_FIELDS = [
    "top_bitscore",
    "top_bitscore_margin",
    "top_query_cover_fraction",
    "top_query_span_nt",
    "top_hsps",
    "top_subject_span_aa",
    "read_terminal_prefix_trimmed_extension_bases",
    "read_terminal_suffix_trimmed_extension_bases",
    "mate_chain_source_candidate_count",
    "mate_chain_min_overlap_bases",
    "mate_chain_chain_bases",
    "mate_chain_compacted_bases",
]

READ_TERMINAL_RECORD_FIELDS = [
    "side",
    "status",
    "novelty_status",
    "overlap",
    "compatible_support",
    "extension_bases",
    "trimmed_extension_bases",
    "raw_trimmed_bases",
    "novel_kmer_fraction",
    "introduced_kmers",
    "introduced_novel_kmers",
    "introduced_novel_kmer_fraction",
    "component_novel_kmer_fraction",
    "component_introduced_kmers",
    "component_introduced_novel_kmers",
    "component_introduced_novel_kmer_fraction",
    "candidate_contains_same_component_records",
    "candidate_contained_by_same_component_records",
    "candidate_max_same_component_shared_fraction",
    "candidate_terminal_same_component_shared_fraction",
    "extension_same_component_shared_fraction",
    "source_bases",
    "source_unitigs",
    "source_parts",
    "source_component_anchor_parts",
    "source_junction_parts",
    "source_bridge_edges",
    "source_graph_fill_edges",
    "source_graph_fill_fraction",
    "source_min_bridge_support",
    "source_bridge_support_sum",
    "source_mean_cov",
]

READ_TERMINAL_RECORD_PREFIX = "read_terminal_"
READ_TERMINAL_DERIVED_RECORD_FIELDS = [
    "prefix_trimmed_extension_bases",
    "suffix_trimmed_extension_bases",
]
READ_TERMINAL_RECORD_OUTPUT_FIELDS = [
    f"{READ_TERMINAL_RECORD_PREFIX}{field}" for field in READ_TERMINAL_RECORD_FIELDS
    + READ_TERMINAL_DERIVED_RECORD_FIELDS
]

MATE_CHAIN_RECORD_FIELDS = [
    "status",
    "label",
    "gene_id",
    "transcripts",
    "guard_roles",
    "target_statuses",
    "source_candidate_ids",
    "source_candidate_count",
    "overlap_profile",
    "min_overlap_bases",
    "source_bases",
    "chain_bases",
    "compacted_bases",
    "sequence_md5",
    "selection_reason",
]
MATE_CHAIN_RECORD_PREFIX = "mate_chain_"
MATE_CHAIN_DERIVED_RECORD_FIELDS = [
    "full_status",
]
MATE_CHAIN_RECORD_OUTPUT_FIELDS = [
    f"{MATE_CHAIN_RECORD_PREFIX}{field}" for field in MATE_CHAIN_RECORD_FIELDS
    + MATE_CHAIN_DERIVED_RECORD_FIELDS
]

CANDIDATE_INPUT_FIELDS = [
    "label",
    "query_id",
    "query_len",
    "evidence_path",
    "hits",
    "accessions",
    "top_accession",
    "top_subject",
    "top_bitscore",
    "second_bitscore",
    "top_bitscore_margin",
    "top_hit_ambiguous",
    "top_hsps",
    "top_query_span_nt",
    "top_query_cover_fraction",
    "top_subject_span_aa",
    "top_subject_start",
    "top_subject_end",
    "top_subject_monotonic",
    "top_frame",
    "top_frame_consistent",
    "protein_guidance_class",
]

RECORD_FIELDS = [
    "run_label",
    "source",
    "candidate_label",
    "record_id",
    *[field for field in CANDIDATE_INPUT_FIELDS if field not in {"label", "query_id"}],
    *READ_TERMINAL_RECORD_OUTPUT_FIELDS,
    *MATE_CHAIN_RECORD_OUTPUT_FIELDS,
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

SUMMARY_FIELDS = [
    "label",
    "source",
    "rows",
    "records_with_hits",
    "no_hit_records",
    "mate_chain_records",
    "mate_chain_full_status_records",
    "strong_unique_records",
    "ambiguous_top_hit_records",
    "discordant_hsps_records",
    "top_hit_ambiguous_records",
    "top_subject_monotonic_records",
    "top_frame_consistent_records",
    "top_bitscore_min",
    "top_bitscore_median",
    "top_bitscore_max",
    "top_bitscore_margin_min",
    "top_bitscore_margin_median",
    "top_bitscore_margin_max",
    "top_query_cover_fraction_min",
    "top_query_cover_fraction_median",
    "top_query_cover_fraction_max",
    "top_query_span_nt_min",
    "top_query_span_nt_median",
    "top_query_span_nt_max",
    "truth_evaluated_records",
    "truth_supported_records",
    "truth_contained_records",
    "contains_truth_records",
    "truth_uncontained_records",
    "truth_uncontained_truth_kmer_supported_records",
    "strong_unique_truth_supported_records",
    "strong_unique_truth_uncontained_records",
    "ambiguous_top_hit_truth_supported_records",
    "ambiguous_top_hit_truth_uncontained_records",
    "discordant_hsps_truth_supported_records",
    "discordant_hsps_truth_uncontained_records",
    "no_hit_truth_supported_records",
    "no_hit_truth_uncontained_records",
]

STRATA_STAT_FIELDS = [
    "rows",
    "records_with_hits",
    "truth_evaluated_records",
    "truth_supported_records",
    "truth_uncontained_records",
    "truth_uncontained_truth_kmer_supported_records",
    "top_bitscore_median",
    "top_bitscore_margin_median",
    "top_query_cover_fraction_median",
]

GATE_SUMMARY_FIELDS = [
    "label",
    "source",
    "field",
    "direction",
    "threshold",
    "numeric_records",
    "kept_records",
    "kept_hit_records",
    "truth_evaluated_records",
    "truth_supported_total",
    "truth_supported_kept",
    "truth_supported_dropped",
    "truth_supported_recall",
    "truth_uncontained_total",
    "truth_uncontained_kept",
    "truth_uncontained_dropped",
    "truth_uncontained_drop_rate",
    "truth_uncontained_truth_kmer_supported_total",
    "truth_uncontained_truth_kmer_supported_kept",
    "truth_uncontained_truth_kmer_supported_dropped",
]

RECOMMENDATION_FIELDS = [
    "label",
    "source",
    "recommended",
    "reason",
    "field",
    "direction",
    "threshold",
    "filter_expression",
    "compare_variant",
    "compare_variant_arg",
    "compare_arg",
    "panel_arg",
    "truth_supported_total",
    "truth_supported_kept",
    "truth_supported_recall",
    "kept_hit_records",
    "truth_uncontained_total",
    "truth_uncontained_dropped",
    "truth_uncontained_drop_rate",
    "truth_uncontained_truth_kmer_supported_dropped",
]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "inputs",
        nargs="+",
        help="Swiss-Prot candidate summary TSVs as LABEL=PATH or PATH",
    )
    parser.add_argument("--out", required=True, help="aggregate summary TSV")
    parser.add_argument("--records-out", help="annotated per-record output TSV")
    parser.add_argument("--strata-out", help="summary grouped by strata fields")
    parser.add_argument(
        "--strata-by",
        action="append",
        default=[],
        help="field used for --strata-out; may be repeated",
    )
    parser.add_argument(
        "--per-record",
        action="append",
        default=[],
        help="truth per-record TSV from evaluate_sim.py as LABEL=PATH or PATH",
    )
    parser.add_argument(
        "--read-terminal-records",
        action="append",
        default=[],
        help=(
            "read-terminal candidate records TSV as LABEL=PATH; selected "
            "non-truth diagnostic fields are joined by candidate id"
        ),
    )
    parser.add_argument(
        "--mate-chain-records",
        action="append",
        default=[],
        help=(
            "partial terminal mate-chain TSV as LABEL=PATH; chain metrics and "
            "target_statuses are joined by output id"
        ),
    )
    parser.add_argument("--gate-summary-out", help="numeric gate audit TSV")
    parser.add_argument(
        "--gate-field",
        action="append",
        default=[],
        help=(
            "numeric field audited as FIELD>=threshold by default; use "
            "FIELD:<= or FIELD<= for upper-bound gates; may be repeated"
        ),
    )
    parser.add_argument("--recommendation-out", help="rank-1 recommended gate TSV")
    parser.add_argument(
        "--min-truth-supported-recall",
        type=float,
        default=1.0,
        help="minimum truth-supported retention for recommendations",
    )
    parser.add_argument(
        "--min-truth-uncontained-drop-rate",
        type=float,
        default=0.0,
        help="minimum truth-uncontained drop rate for recommendations",
    )
    parser.add_argument(
        "--min-truth-supported-total",
        type=int,
        default=1,
        help="minimum truth-supported records required for recommendations",
    )
    parser.add_argument(
        "--min-truth-uncontained-total",
        type=int,
        default=0,
        help="minimum truth-uncontained records required for recommendations",
    )
    parser.add_argument(
        "--replay-compare-preset",
        choices=["default", "full-chase", "full-chase-noisy"],
        default="default",
        help=(
            "named MinTx replay preset included in emitted compare_arg rows; "
            "full-chase variants add aggressive terminal rescue knobs while "
            "leaving the gate ranking unchanged"
        ),
    )
    parser.add_argument(
        "--min-kept-hit-records",
        type=int,
        help=(
            "minimum records with Swiss-Prot hits retained by a replay gate; "
            "defaults to 1 for full-chase presets and 0 for default replay"
        ),
    )
    args = parser.parse_args()

    rows: list[dict[str, str]] = []
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for spec in args.inputs:
        label, path = parse_input_spec(spec)
        for row in read_candidate_summary(path, label):
            rows.append(row)
            grouped[label].append(row)

    if args.per_record:
        annotate_truth_records(rows, read_per_record_truth_specs(args.per_record))
    if args.read_terminal_records:
        annotate_read_terminal_records(
            rows,
            read_read_terminal_record_specs(args.read_terminal_records),
        )
    if args.mate_chain_records:
        annotate_mate_chain_records(
            rows,
            read_mate_chain_record_specs(args.mate_chain_records),
        )

    write_tsv(Path(args.out), build_summary_rows(grouped), SUMMARY_FIELDS)
    if args.records_out:
        write_tsv(Path(args.records_out), rows, RECORD_FIELDS)
    if args.strata_out:
        strata_by = args.strata_by or DEFAULT_STRATA_BY
        write_tsv(
            Path(args.strata_out),
            build_strata_rows(grouped, strata_by),
            ["label", "source", *strata_by, *STRATA_STAT_FIELDS],
        )
    gate_rows: list[dict[str, str]] = []
    if args.gate_summary_out or args.recommendation_out:
        gate_rows = build_gate_summary_rows(grouped, args.gate_field or DEFAULT_GATE_FIELDS)
    if args.gate_summary_out:
        write_tsv(Path(args.gate_summary_out), gate_rows, GATE_SUMMARY_FIELDS)
    if args.recommendation_out:
        write_tsv(
            Path(args.recommendation_out),
            recommend_gate_rows(gate_rows, args),
            RECOMMENDATION_FIELDS,
        )
    return 0


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.stem, path


def read_candidate_summary(path: Path, run_label: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            record = {
                field: row.get(field, "")
                for field in CANDIDATE_INPUT_FIELDS
                if field not in {"label", "query_id"}
            }
            record["run_label"] = run_label
            record["source"] = str(path)
            record["candidate_label"] = row.get("label", "")
            record["record_id"] = row.get("query_id", "")
            for field in READ_TERMINAL_RECORD_OUTPUT_FIELDS:
                record[field] = ""
            for field in MATE_CHAIN_RECORD_OUTPUT_FIELDS:
                record[field] = ""
            record["truth_status"] = ""
            record["truth_class"] = "unknown"
            record["truth_length"] = ""
            record["truth_kmer_precision"] = ""
            record["truth_novel_kmers"] = ""
            record["truth_best_truth_kmer_transcript"] = ""
            record["truth_best_truth_kmer_coverage"] = ""
            record["truth_best_truth_record_kmer_fraction"] = ""
            record["truth_uncontained_truth_kmer_supported"] = ""
            rows.append(record)
    return rows


def read_read_terminal_record_specs(
    specs: list[str],
) -> tuple[dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]]:
    label_index: dict[tuple[str, str], dict[str, str]] = {}
    record_index: dict[str, dict[str, str] | None] = {}
    for spec in specs:
        label, path = parse_input_spec(spec)
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                record_id = row.get("candidate_id", "") or row.get("record_id", "")
                if not record_id:
                    continue
                label_index[(label, record_id)] = row
                if record_id in record_index:
                    record_index[record_id] = None
                else:
                    record_index[record_id] = row
    return label_index, record_index


def annotate_read_terminal_records(
    rows: list[dict[str, str]],
    read_terminal_rows: tuple[
        dict[tuple[str, str], dict[str, str]],
        dict[str, dict[str, str] | None],
    ],
) -> None:
    label_index, record_index = read_terminal_rows
    for row in rows:
        record_id = row["record_id"]
        annotation = label_index.get((row["run_label"], record_id))
        if annotation is None:
            annotation = label_index.get((row["candidate_label"], record_id))
        if annotation is None:
            annotation = record_index.get(record_id)
        if annotation is None:
            continue
        for field in READ_TERMINAL_RECORD_FIELDS:
            row[f"{READ_TERMINAL_RECORD_PREFIX}{field}"] = annotation.get(field, "")
        annotate_read_terminal_derived_fields(row)


def annotate_read_terminal_derived_fields(row: dict[str, str]) -> None:
    side = row.get("read_terminal_side", "")
    trimmed = row.get("read_terminal_trimmed_extension_bases", "")
    if side not in {"prefix", "suffix"} or not trimmed:
        return
    row["read_terminal_prefix_trimmed_extension_bases"] = (
        trimmed if side == "prefix" else "0"
    )
    row["read_terminal_suffix_trimmed_extension_bases"] = (
        trimmed if side == "suffix" else "0"
    )


def read_mate_chain_record_specs(
    specs: list[str],
) -> tuple[dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]]:
    label_index: dict[tuple[str, str], dict[str, str]] = {}
    record_index: dict[str, dict[str, str] | None] = {}
    for spec in specs:
        label, path = parse_input_spec(spec)
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                record_id = row.get("output_id", "") or row.get("record_id", "")
                if not record_id:
                    continue
                label_index[(label, record_id)] = row
                if record_id in record_index:
                    record_index[record_id] = None
                else:
                    record_index[record_id] = row
    return label_index, record_index


def annotate_mate_chain_records(
    rows: list[dict[str, str]],
    mate_chain_rows: tuple[
        dict[tuple[str, str], dict[str, str]],
        dict[str, dict[str, str] | None],
    ],
) -> None:
    label_index, record_index = mate_chain_rows
    for row in rows:
        record_id = row["record_id"]
        annotation = label_index.get((row["run_label"], record_id))
        if annotation is None:
            annotation = label_index.get((row["candidate_label"], record_id))
        if annotation is None:
            annotation = record_index.get(record_id)
        if annotation is None:
            continue
        for field in MATE_CHAIN_RECORD_FIELDS:
            row[f"{MATE_CHAIN_RECORD_PREFIX}{field}"] = annotation.get(field, "")
        annotate_mate_chain_derived_fields(row)


def annotate_mate_chain_derived_fields(row: dict[str, str]) -> None:
    statuses = set(row.get("mate_chain_target_statuses", "").split(";"))
    row["mate_chain_full_status"] = str("full" in statuses).lower()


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
        record_id = row["record_id"]
        truth = label_index.get((row["run_label"], record_id))
        if truth is None:
            truth = label_index.get((row["candidate_label"], record_id))
        if truth is None:
            truth = record_index.get(record_id)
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


def build_summary_rows(
    grouped: dict[str, list[dict[str, str]]]
) -> list[dict[str, str]]:
    return [summarize_group(label, rows) for label, rows in sorted(grouped.items())]


def summarize_group(label: str, rows: list[dict[str, str]]) -> dict[str, str]:
    summary = {
        field: "0"
        for field in SUMMARY_FIELDS
        if field not in {"label", "source"}
    }
    summary["label"] = label
    summary["source"] = ";".join(sorted({row["source"] for row in rows}))
    summary["rows"] = str(len(rows))
    summary["records_with_hits"] = str(sum(1 for row in rows if int_value(row, "hits") > 0))
    summary["no_hit_records"] = str(
        sum(1 for row in rows if row.get("protein_guidance_class") == "no_hit")
    )
    summary["mate_chain_records"] = str(
        sum(1 for row in rows if row.get("mate_chain_status"))
    )
    summary["mate_chain_full_status_records"] = str(
        sum(1 for row in rows if parse_bool(row.get("mate_chain_full_status", "")))
    )
    for protein_class in PROTEIN_CLASSES:
        summary[f"{protein_class}_records"] = str(
            sum(1 for row in rows if row.get("protein_guidance_class") == protein_class)
        )
        summary[f"{protein_class}_truth_supported_records"] = str(
            sum(
                1
                for row in rows
                if row.get("protein_guidance_class") == protein_class
                and row.get("truth_class") == "truth_supported"
            )
        )
        summary[f"{protein_class}_truth_uncontained_records"] = str(
            sum(
                1
                for row in rows
                if row.get("protein_guidance_class") == protein_class
                and row.get("truth_class") == "truth_uncontained"
            )
        )
    summary["top_hit_ambiguous_records"] = str(
        sum(1 for row in rows if parse_bool(row.get("top_hit_ambiguous", "")))
    )
    summary["top_subject_monotonic_records"] = str(
        sum(1 for row in rows if parse_bool(row.get("top_subject_monotonic", "")))
    )
    summary["top_frame_consistent_records"] = str(
        sum(1 for row in rows if parse_bool(row.get("top_frame_consistent", "")))
    )
    for field in [
        "top_bitscore",
        "top_bitscore_margin",
        "top_query_cover_fraction",
        "top_query_span_nt",
    ]:
        min_value, median_value, max_value = numeric_summary(row.get(field, "") for row in rows)
        summary[f"{field}_min"] = min_value
        summary[f"{field}_median"] = median_value
        summary[f"{field}_max"] = max_value
    add_truth_counts(summary, rows)
    return summary


def add_truth_counts(row: dict[str, str], rows: list[dict[str, str]]) -> None:
    row["truth_evaluated_records"] = str(sum(1 for value in rows if value["truth_status"]))
    row["truth_supported_records"] = str(
        sum(1 for value in rows if value["truth_class"] == "truth_supported")
    )
    row["truth_contained_records"] = str(
        sum(1 for value in rows if value["truth_status"] == "truth_contained")
    )
    row["contains_truth_records"] = str(
        sum(1 for value in rows if value["truth_status"] == "contains_truth")
    )
    row["truth_uncontained_records"] = str(
        sum(1 for value in rows if value["truth_class"] == "truth_uncontained")
    )
    row["truth_uncontained_truth_kmer_supported_records"] = str(
        sum(
            1
            for value in rows
            if value["truth_class"] == "truth_uncontained"
            and parse_bool(value.get("truth_uncontained_truth_kmer_supported", ""))
        )
    )


def build_strata_rows(
    grouped: dict[str, list[dict[str, str]]], strata_by: list[str]
) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for label, rows in sorted(grouped.items()):
        strata: dict[tuple[str, ...], list[dict[str, str]]] = defaultdict(list)
        for row in rows:
            strata[tuple(row.get(field, "") for field in strata_by)].append(row)
        for key, key_rows in sorted(strata.items()):
            out_row = {
                "label": label,
                "source": ";".join(sorted({row["source"] for row in key_rows})),
            }
            for field, value in zip(strata_by, key):
                out_row[field] = value
            out_row.update(strata_stats(key_rows))
            out.append(out_row)
    return out


def strata_stats(rows: list[dict[str, str]]) -> dict[str, str]:
    out = {
        "rows": str(len(rows)),
        "records_with_hits": str(sum(1 for row in rows if int_value(row, "hits") > 0)),
        "truth_evaluated_records": str(sum(1 for row in rows if row["truth_status"])),
        "truth_supported_records": str(
            sum(1 for row in rows if row["truth_class"] == "truth_supported")
        ),
        "truth_uncontained_records": str(
            sum(1 for row in rows if row["truth_class"] == "truth_uncontained")
        ),
        "truth_uncontained_truth_kmer_supported_records": str(
            sum(
                1
                for row in rows
                if row["truth_class"] == "truth_uncontained"
                and parse_bool(row.get("truth_uncontained_truth_kmer_supported", ""))
            )
        ),
    }
    for field in ["top_bitscore", "top_bitscore_margin", "top_query_cover_fraction"]:
        _, median_value, _ = numeric_summary(row.get(field, "") for row in rows)
        out[f"{field}_median"] = median_value
    return out


def build_gate_summary_rows(
    grouped: dict[str, list[dict[str, str]]], gate_fields: list[str]
) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for label, rows in sorted(grouped.items()):
        source = ";".join(sorted({row["source"] for row in rows}))
        for raw_field in gate_fields:
            field, direction = parse_gate_field(raw_field)
            numeric_rows = [
                (row, value)
                for row in rows
                for value in [parse_float(row.get(field, ""))]
                if value is not None
            ]
            thresholds = sorted({value for _, value in numeric_rows})
            for threshold in thresholds:
                kept = [
                    row
                    for row, value in numeric_rows
                    if gate_keeps_value(value, direction, threshold)
                ]
                out.append(
                    gate_summary_row(
                        label,
                        source,
                        field,
                        direction,
                        threshold,
                        [row for row, _ in numeric_rows],
                        kept,
                    )
                )
    return out


def gate_summary_row(
    label: str,
    source: str,
    field: str,
    direction: str,
    threshold: float,
    numeric_rows: list[dict[str, str]],
    kept: list[dict[str, str]],
) -> dict[str, str]:
    kept_ids = {id(row) for row in kept}
    supported = [row for row in numeric_rows if row["truth_class"] == "truth_supported"]
    uncontained = [row for row in numeric_rows if row["truth_class"] == "truth_uncontained"]
    uncontained_kmer = [
        row
        for row in uncontained
        if parse_bool(row.get("truth_uncontained_truth_kmer_supported", ""))
    ]
    supported_kept = sum(1 for row in supported if id(row) in kept_ids)
    uncontained_kept = sum(1 for row in uncontained if id(row) in kept_ids)
    uncontained_kmer_kept = sum(1 for row in uncontained_kmer if id(row) in kept_ids)
    return {
        "label": label,
        "source": source,
        "field": field,
        "direction": direction,
        "threshold": format_float(threshold),
        "numeric_records": str(len(numeric_rows)),
        "kept_records": str(len(kept)),
        "kept_hit_records": str(sum(1 for row in kept if int_value(row, "hits") > 0)),
        "truth_evaluated_records": str(sum(1 for row in numeric_rows if row["truth_status"])),
        "truth_supported_total": str(len(supported)),
        "truth_supported_kept": str(supported_kept),
        "truth_supported_dropped": str(len(supported) - supported_kept),
        "truth_supported_recall": format_float(ratio(supported_kept, len(supported))),
        "truth_uncontained_total": str(len(uncontained)),
        "truth_uncontained_kept": str(uncontained_kept),
        "truth_uncontained_dropped": str(len(uncontained) - uncontained_kept),
        "truth_uncontained_drop_rate": format_float(
            ratio(len(uncontained) - uncontained_kept, len(uncontained))
        ),
        "truth_uncontained_truth_kmer_supported_total": str(len(uncontained_kmer)),
        "truth_uncontained_truth_kmer_supported_kept": str(uncontained_kmer_kept),
        "truth_uncontained_truth_kmer_supported_dropped": str(
            len(uncontained_kmer) - uncontained_kmer_kept
        ),
    }


def recommend_gate_rows(
    gate_rows: list[dict[str, str]], args: argparse.Namespace
) -> list[dict[str, str]]:
    grouped: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in gate_rows:
        grouped[(row["label"], row["source"])].append(row)
    out: list[dict[str, str]] = []
    for (label, source), rows in sorted(grouped.items()):
        passing = [
            row
            for row in rows
            if int(row["truth_supported_total"]) >= args.min_truth_supported_total
            and int(row["truth_uncontained_total"]) >= args.min_truth_uncontained_total
            and int(row["kept_hit_records"]) >= effective_min_kept_hit_records(args)
            and float(row["truth_supported_recall"]) >= args.min_truth_supported_recall
            and float(row["truth_uncontained_drop_rate"])
            >= args.min_truth_uncontained_drop_rate
        ]
        if not passing:
            out.append(empty_recommendation(label, source, "no gate passed recommendation floors"))
            continue
        passing.sort(
            key=lambda row: (
                int(row["truth_uncontained_dropped"]),
                float(row["truth_uncontained_drop_rate"]),
                int(row["truth_uncontained_truth_kmer_supported_dropped"]),
                float(row["truth_supported_recall"]),
                -int(row["kept_records"]),
                row["field"],
                float(row["threshold"]),
            ),
            reverse=True,
        )
        best = passing[0]
        compare_arg = swissprot_replay_compare_arg(args.replay_compare_preset)
        compare_variant = swissprot_replay_compare_variant(
            label,
            best["field"],
            best["direction"],
            best["threshold"],
            args.replay_compare_preset,
        )
        out.append(
            {
                "label": label,
                "source": source,
                "recommended": "true",
                "reason": "passed recommendation floors",
                "field": best["field"],
                "direction": best["direction"],
                "threshold": best["threshold"],
                "filter_expression": (
                    f"{best['field']}{best['direction']}{best['threshold']}"
                ),
                "compare_variant": compare_variant,
                "compare_variant_arg": compare_variant_arg(compare_variant, compare_arg),
                "compare_arg": compare_arg,
                "panel_arg": compare_arg,
                "truth_supported_total": best["truth_supported_total"],
                "truth_supported_kept": best["truth_supported_kept"],
                "truth_supported_recall": best["truth_supported_recall"],
                "kept_hit_records": best["kept_hit_records"],
                "truth_uncontained_total": best["truth_uncontained_total"],
                "truth_uncontained_dropped": best["truth_uncontained_dropped"],
                "truth_uncontained_drop_rate": best["truth_uncontained_drop_rate"],
                "truth_uncontained_truth_kmer_supported_dropped": best[
                    "truth_uncontained_truth_kmer_supported_dropped"
                ],
            }
        )
    return out


def effective_min_kept_hit_records(args: argparse.Namespace) -> int:
    if args.min_kept_hit_records is not None:
        return args.min_kept_hit_records
    if args.replay_compare_preset != "default":
        return 1
    return 0


def empty_recommendation(label: str, source: str, reason: str) -> dict[str, str]:
    row = {field: "" for field in RECOMMENDATION_FIELDS}
    row["label"] = label
    row["source"] = source
    row["recommended"] = "false"
    row["reason"] = reason
    return row


def swissprot_replay_compare_arg(replay_preset: str = "default") -> str:
    tokens = [
        "--mintx-swissprot-candidate-replay",
        "auto",
        "--mintx-swissprot-candidate-replay-as-assembly",
        "--mintx-swissprot-candidate-replay-drop-base-contained-by-selected",
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks",
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-same-top-accession",
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-compatible-protein-coordinates",
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-max-gap-aa",
        str(swissprot_replay_coordinate_max_gap_aa(replay_preset)),
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-protein-coordinate-flank-order",
    ]
    order_slack = swissprot_replay_coordinate_order_slack_aa(replay_preset)
    if order_slack:
        tokens.extend(
            [
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-flank-order-slack-aa",
                str(order_slack),
            ]
        )
    tokens.extend(
        [
            "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-consistent-protein-frames",
            "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-guard-scope",
            "required-flanks",
            "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-recommendations",
            "auto",
        ]
    )
    component_preset = swissprot_replay_component_preset(replay_preset)
    if component_preset:
        tokens.append("--mintx-swissprot-candidate-replay-dedupe-selected-contained")
        tokens.extend(["--mintx-component-preset", component_preset])
    return " ".join(tokens)


def swissprot_replay_component_preset(replay_preset: str) -> str:
    return {
        "default": "",
        "full-chase": "degraded-recall-full-chase",
        "full-chase-noisy": "degraded-recall-full-chase-noisy",
    }[replay_preset]


def swissprot_replay_coordinate_max_gap_aa(replay_preset: str) -> int:
    return {
        "default": 1,
        "full-chase": 1,
        "full-chase-noisy": 3,
    }[replay_preset]


def swissprot_replay_coordinate_order_slack_aa(replay_preset: str) -> int:
    return {
        "default": 0,
        "full-chase": 0,
        "full-chase-noisy": 1,
    }[replay_preset]


def swissprot_replay_compare_variant(
    label: str,
    field: str,
    direction: str,
    threshold: str,
    replay_preset: str = "default",
) -> str:
    parts = ["swissprot_replay"]
    if replay_preset != "default":
        parts.append(safe_label(replay_preset))
    parts.extend(
        [
            safe_label(label),
            safe_label(field),
            direction_label(direction),
            safe_label(threshold),
        ]
    )
    return "_".join(parts)


def compare_variant_arg(compare_variant: str, compare_arg: str) -> str:
    if not compare_variant or not compare_arg:
        return ""
    return (
        f"--compare-variant {shlex.quote(compare_variant)} "
        f"{shlex.quote(compare_arg)}"
    )


def direction_label(direction: str) -> str:
    return {
        ">=": "ge",
        "<=": "le",
        ">": "gt",
        "<": "lt",
        "=": "eq",
        "==": "eq",
    }.get(direction, safe_label(direction))


def safe_label(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value or "").strip("._-") or "value"


def parse_gate_field(raw_field: str) -> tuple[str, str]:
    for separator in (":",):
        if separator in raw_field:
            field, direction = raw_field.rsplit(separator, 1)
            if direction in {">=", "<="} and field:
                return field, direction
    for direction in (">=", "<="):
        if raw_field.endswith(direction) and len(raw_field) > len(direction):
            return raw_field[: -len(direction)], direction
    return raw_field, ">="


def gate_keeps_value(value: float, direction: str, threshold: float) -> bool:
    if direction == ">=":
        return value >= threshold
    if direction == "<=":
        return value <= threshold
    raise SystemExit(f"unsupported gate direction: {direction}")


def truth_class(status: str) -> str:
    if status in TRUTH_SUPPORTED_STATUSES:
        return "truth_supported"
    if status in TRUTH_UNCONTAINED_STATUSES:
        return "truth_uncontained"
    if not status:
        return "unknown"
    return status


def numeric_summary(values: object) -> tuple[str, str, str]:
    numeric = [value for raw in values for value in [parse_float(raw)] if value is not None]
    if not numeric:
        return ("0.000000", "0.000000", "0.000000")
    return (
        format_float(min(numeric)),
        format_float(statistics.median(numeric)),
        format_float(max(numeric)),
    )


def int_value(row: dict[str, str], field: str) -> int:
    try:
        return int(float(row.get(field, "") or "0"))
    except ValueError:
        return 0


def parse_float(value: str) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def parse_bool(value: str) -> bool:
    return str(value).strip().lower() in {"1", "true", "yes", "y"}


def ratio(numerator: int, denominator: int) -> float:
    return numerator / denominator if denominator else 0.0


def format_float(value: float) -> str:
    return f"{value:.6f}"


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
