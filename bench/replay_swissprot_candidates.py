#!/usr/bin/env python3
"""Materialize Swiss-Prot-gated candidate records as a replay FASTA."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


SUMMARY_FIELDS = [
    "status",
    "recommendation_label",
    "recommendation_source",
    "recommendation_recommended",
    "recommendation_required_labels",
    "recommendation_reason",
    "filter_expression",
    "filter_field",
    "filter_direction",
    "filter_threshold",
    "base_records",
    "base_bases",
    "calibration_records",
    "candidate_records",
    "numeric_records",
    "candidate_label_required",
    "candidate_label_filtered_records",
    "protein_guidance_required_classes",
    "protein_guidance_filtered_records",
    "min_top_query_cover_fraction",
    "top_query_cover_filtered_records",
    "min_read_terminal_source_mean_cov",
    "read_terminal_source_mean_cov_filtered_records",
    "paired_contained_base_flanks_required",
    "paired_contained_base_flank_groups",
    "paired_contained_base_flank_filtered_records",
    "selected_records",
    "selected_bases",
    "selected_strong_unique_records",
    "selected_strong_unique_fraction",
    "selected_ambiguous_top_hit_records",
    "selected_ambiguous_top_hit_fraction",
    "selected_discordant_hsps_records",
    "selected_discordant_hsps_fraction",
    "selected_no_hit_records",
    "selected_no_hit_fraction",
    "materialized_selected_records",
    "materialized_selected_bases",
    "dropped_selected_contained_records",
    "dropped_selected_contained_bases",
    "stitched_selected_records",
    "stitched_selected_bases",
    "stitched_selected_added_bases",
    "stitched_selected_left_policy_longest_groups",
    "stitched_selected_left_policy_shortest_groups",
    "stitched_selected_left_outlier_records",
    "stitched_selected_left_outlier_record_bases",
    "stitched_selected_right_policy_longest_groups",
    "stitched_selected_right_policy_shortest_groups",
    "stitched_selected_right_outlier_records",
    "stitched_selected_right_outlier_record_bases",
    "stitched_selected_guard_scope",
    "stitched_selected_same_top_accession_required",
    "stitched_selected_same_top_accession_rejected_groups",
    "stitched_selected_protein_coordinate_guard_required",
    "stitched_selected_protein_coordinate_max_gap_aa",
    "stitched_selected_protein_coordinate_order_required",
    "stitched_selected_protein_coordinate_order_slack_aa",
    "stitched_selected_protein_coordinate_order_rejected_groups",
    "stitched_selected_protein_coordinate_rejected_groups",
    "stitched_selected_protein_frame_guard_required",
    "stitched_selected_protein_frame_rejected_groups",
    "stitch_contained_base_flanks_recommendations",
    "stitch_contained_base_flanks_recommendation_status",
    "stitch_contained_base_flanks_recommendation_applied_sides",
    "stitch_contained_base_flanks_recommendation_left_policy",
    "stitch_contained_base_flanks_recommendation_left_window_min_bases",
    "stitch_contained_base_flanks_recommendation_left_window_max_bases",
    "stitch_contained_base_flanks_recommendation_right_policy",
    "stitch_contained_base_flanks_recommendation_right_window_min_bases",
    "stitch_contained_base_flanks_recommendation_right_window_max_bases",
    "dropped_selected_stitched_records",
    "dropped_selected_stitched_bases",
    "dropped_unstitched_selected_records",
    "dropped_unstitched_selected_bases",
    "missing_candidate_fasta_records",
    "missing_candidate_sequence_records",
    "retained_base_records",
    "retained_base_bases",
    "dropped_base_contained_records",
    "dropped_base_contained_bases",
    "output_records",
    "output_bases",
]

SELECTED_FIELDS = [
    "candidate_label",
    "run_label",
    "record_id",
    "output_id",
    "sequence_bases",
    "filter_expression",
    "filter_value",
    "protein_guidance_class",
    "top_accession",
    "top_subject",
    "top_bitscore",
    "top_bitscore_margin",
    "top_query_span_nt",
    "top_query_cover_fraction",
    "top_subject_span_aa",
    "top_subject_start",
    "top_subject_end",
    "top_subject_monotonic",
    "top_frame",
    "top_frame_consistent",
    "truth_status",
    "truth_class",
    "read_terminal_side",
    "read_terminal_status",
    "read_terminal_extension_bases",
    "read_terminal_trimmed_extension_bases",
    "read_terminal_prefix_trimmed_extension_bases",
    "read_terminal_suffix_trimmed_extension_bases",
    "read_terminal_source_mean_cov",
]

AUDIT_FIELDS = [
    "base_id",
    "base_bases",
    "candidate_records",
    "left_records",
    "right_records",
    "left_record_ids",
    "right_record_ids",
    "left_bases",
    "right_bases",
    "left_min_bases",
    "left_max_bases",
    "chosen_left_bases",
    "chosen_right_bases",
    "right_min_bases",
    "right_max_bases",
    "requested_left_policy",
    "effective_left_policy",
    "requested_right_policy",
    "effective_right_policy",
    "left_window_min_bases",
    "left_window_max_bases",
    "right_window_min_bases",
    "right_window_max_bases",
    "guard_scope",
    "same_top_accession_required",
    "same_top_accession",
    "top_accessions",
    "protein_coordinate_guard_required",
    "protein_coordinate_compatible",
    "protein_coordinate_max_gap_aa",
    "protein_coordinate_gap_aa",
    "protein_coordinate_intervals",
    "protein_coordinate_flank_order_required",
    "protein_coordinate_flank_order_slack_aa",
    "protein_coordinate_flank_order",
    "protein_coordinate_left_intervals",
    "protein_coordinate_right_intervals",
    "protein_frame_guard_required",
    "protein_frames_consistent",
    "protein_frames",
    "guard_rejection",
    "stitched_record_id",
    "stitched_bases",
    "stitched_added_bases",
    "replaced_records",
    "replaced_record_ids",
    "left_outlier_records",
    "left_outlier_record_ids",
    "left_outlier_record_bases",
    "right_outlier_records",
    "right_outlier_record_ids",
    "right_outlier_record_bases",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", required=True, help="Swiss-Prot calibration records TSV")
    parser.add_argument("--recommendation", required=True, help="Swiss-Prot gate recommendation TSV")
    parser.add_argument(
        "--candidate-fasta",
        action="append",
        default=[],
        help="candidate FASTA as LABEL=PATH; may be repeated",
    )
    parser.add_argument("--base-assembly", help="optional base assembly FASTA to prepend")
    parser.add_argument("--out", required=True, help="replay FASTA output")
    parser.add_argument("--selected-out", help="selected candidate TSV output")
    parser.add_argument("--summary-out", help="single-row replay summary TSV output")
    parser.add_argument(
        "--stitch-contained-base-flanks-audit-out",
        help="optional TSV of per-base stitch decisions",
    )
    parser.add_argument(
        "--audit-rejected-stitch-groups",
        action="store_true",
        help="include guard-rejected stitch groups in --stitch-contained-base-flanks-audit-out",
    )
    parser.add_argument(
        "--require-recommendation",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="skip replay unless the recommendation row has recommended=true",
    )
    parser.add_argument(
        "--require-recommendation-label",
        action="append",
        default=[],
        help=(
            "only consider recommendation rows with this label; may be repeated"
        ),
    )
    parser.add_argument(
        "--dedupe-selected-contained",
        action="store_true",
        help=(
            "drop selected candidate records whose sequence is contained in a "
            "longer selected candidate; exact duplicate ties keep the first record"
        ),
    )
    parser.add_argument(
        "--drop-base-contained-by-selected",
        action="store_true",
        help=(
            "drop base assembly records whose sequence is contained in a "
            "retained selected candidate"
        ),
    )
    parser.add_argument(
        "--drop-unstitched-selected-when-stitching",
        action="store_true",
        help=(
            "when stitching is enabled, emit only successfully stitched selected "
            "records and drop unstitched selected candidates"
        ),
    )
    parser.add_argument(
        "--require-protein-guidance-class",
        action="append",
        default=[],
        help=(
            "only replay candidate rows whose protein_guidance_class is one of "
            "the requested classes; may be repeated"
        ),
    )
    parser.add_argument(
        "--require-candidate-label",
        action="append",
        default=[],
        help=(
            "only replay rows from the requested candidate_label; may be "
            "repeated to allow multiple candidate FASTA labels"
        ),
    )
    parser.add_argument(
        "--min-top-query-cover-fraction",
        type=float,
        default=0.0,
        help=(
            "only replay rows whose top_query_cover_fraction is at least this "
            "value after the recommendation gate"
        ),
    )
    parser.add_argument(
        "--min-read-terminal-source-mean-cov",
        type=float,
        default=0.0,
        help=(
            "only replay rows whose read_terminal_source_mean_cov is at least "
            "this value after the recommendation gate"
        ),
    )
    parser.add_argument(
        "--require-paired-contained-base-flanks",
        action="store_true",
        help=(
            "only replay selected rows that contain a base assembly record in a "
            "group with both left and right selected flanks"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks",
        action="store_true",
        help=(
            "when selected candidates share the same contained base record, "
            "combine compatible left and right flanks into one stitched candidate"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-require-same-top-accession",
        action="store_true",
        help=(
            "only stitch contained-base flanks when every selected flank "
            "candidate in the group has the same non-empty Swiss-Prot top_accession"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-require-compatible-protein-coordinates",
        action="store_true",
        help=(
            "only stitch contained-base flanks when selected flank candidates "
            "share one Swiss-Prot accession and their protein coordinate spans "
            "overlap or are within --stitch-contained-base-flanks-protein-coordinate-max-gap-aa"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-protein-coordinate-max-gap-aa",
        type=int,
        default=0,
        help=(
            "maximum amino-acid gap allowed between selected flank protein "
            "coordinate spans when --stitch-contained-base-flanks-require-compatible-protein-coordinates is enabled"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-require-protein-coordinate-flank-order",
        action="store_true",
        help=(
            "only stitch contained-base flanks when guarded left-flank protein "
            "intervals are not downstream of guarded right-flank intervals"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-protein-coordinate-flank-order-slack-aa",
        type=int,
        default=0,
        help=(
            "amino-acid slack allowed when comparing left and right flank "
            "protein interval ends for --stitch-contained-base-flanks-require-protein-coordinate-flank-order"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-require-consistent-protein-frames",
        action="store_true",
        help=(
            "only stitch contained-base flanks when the guarded Swiss-Prot "
            "flank rows have parseable non-zero top_frame values and "
            "top_frame_consistent=true"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-guard-scope",
        choices=["all-flanks", "required-flanks"],
        default="all-flanks",
        help=(
            "which flank candidates must satisfy Swiss-Prot accession and "
            "protein-coordinate stitch guards; required-flanks ignores rows "
            "dropped by the effective shortest/window stitch policy"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-recommendations",
        help=(
            "side-level stitch recommendation TSV from "
            "summarize_swissprot_stitch_audit.py; recommended sides are applied "
            "as shortest-if-terminal-window with the recommended bounds"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-right-policy",
        choices=[
            "longest",
            "shortest",
            "shortest-if-window",
            "shortest-if-terminal-window",
        ],
        default="longest",
        help=(
            "right-flank choice for contained-base stitching; shortest consumes "
            "longer right-flank outliers, and shortest-if-window does so only "
            "when right-flank lengths fit the configured window. "
            "shortest-if-terminal-window also requires read-terminal suffix "
            "proxy fields to match the observed right flanks"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-left-policy",
        choices=[
            "longest",
            "shortest",
            "shortest-if-window",
            "shortest-if-terminal-window",
        ],
        default="longest",
        help=(
            "left-flank choice for contained-base stitching; shortest consumes "
            "longer left-flank outliers, and shortest-if-window does so only "
            "when left-flank lengths fit the configured window. "
            "shortest-if-terminal-window also requires read-terminal prefix "
            "proxy fields to match the observed left flanks"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-left-window-min-bases",
        type=int,
        default=0,
        help=(
            "minimum shortest left-flank length for shortest-if-window; "
            "0 disables the lower bound"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-left-window-max-bases",
        type=int,
        default=0,
        help=(
            "maximum longest left-flank length for shortest-if-window; "
            "0 disables the upper bound"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-right-window-min-bases",
        type=int,
        default=0,
        help=(
            "minimum shortest right-flank length for shortest-if-window; "
            "0 disables the lower bound"
        ),
    )
    parser.add_argument(
        "--stitch-contained-base-flanks-right-window-max-bases",
        type=int,
        default=0,
        help=(
            "maximum longest right-flank length for shortest-if-window; "
            "0 disables the upper bound"
        ),
    )
    args = parser.parse_args()

    required_recommendation_labels = set(args.require_recommendation_label or [])
    recommendation = preferred_recommendation_row(
        Path(args.recommendation),
        required_labels=required_recommendation_labels,
    )
    records = read_tsv(Path(args.records))
    candidate_fastas = read_candidate_fastas(args.candidate_fasta)
    base_records = read_fasta(Path(args.base_assembly)) if args.base_assembly else []

    summary = empty_summary()
    summary["base_records"] = str(len(base_records))
    summary["base_bases"] = str(sum(len(seq) for _header, seq in base_records))
    summary["calibration_records"] = str(len(records))
    summary["candidate_records"] = str(sum(len(records_by_id) for records_by_id in candidate_fastas.values()))
    summary["recommendation_required_labels"] = ",".join(
        sorted(required_recommendation_labels)
    )
    apply_stitch_contained_base_flanks_recommendations(args, summary)

    if recommendation is None:
        summary["status"] = "missing_recommendation"
        write_outputs(args, [], base_records, summary)
        return 0

    recommended = recommendation.get("recommended", "")
    summary["recommendation_label"] = recommendation.get("label", "")
    summary["recommendation_source"] = recommendation.get("source", "")
    summary["recommendation_recommended"] = recommended
    summary["recommendation_reason"] = recommendation.get("reason", "")
    summary["filter_expression"] = recommendation.get("filter_expression", "")
    summary["filter_field"] = recommendation.get("field", "")
    summary["filter_direction"] = recommendation.get("direction", "")
    summary["filter_threshold"] = recommendation.get("threshold", "")

    if args.require_recommendation and not parse_bool(recommended):
        summary["status"] = "no_recommendation"
        write_outputs(args, [], base_records, summary)
        return 0

    selected, selection_summary = select_records(
        records,
        candidate_fastas,
        recommendation,
        set(args.require_protein_guidance_class or []),
        set(args.require_candidate_label or []),
        args.min_top_query_cover_fraction,
        args.min_read_terminal_source_mean_cov,
    )
    summary.update(selection_summary)
    selected, paired_summary = filter_paired_contained_base_flanks(
        selected,
        base_records,
        require=getattr(args, "require_paired_contained_base_flanks", False),
    )
    summary.update(paired_summary)
    if selected:
        summary["status"] = "ok"
    else:
        summary["status"] = "no_selected_records"
    write_outputs(args, selected, base_records, summary)
    return 0


def select_records(
    records: list[dict[str, str]],
    candidate_fastas: dict[str, dict[str, tuple[str, str]]],
    recommendation: dict[str, str],
    required_protein_guidance_classes: set[str],
    required_candidate_labels: set[str],
    min_top_query_cover_fraction: float,
    min_read_terminal_source_mean_cov: float,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    field = recommendation.get("field", "")
    direction = recommendation.get("direction", "")
    threshold = parse_float(recommendation.get("threshold", ""))
    selected: list[dict[str, str]] = []
    numeric_records = 0
    missing_fasta = 0
    missing_sequence = 0
    candidate_label_filtered = 0
    protein_guidance_filtered = 0
    top_query_cover_filtered = 0
    read_terminal_source_mean_cov_filtered = 0
    selected_bases = 0
    if not field or not direction or threshold is None:
        return selected, {
            "numeric_records": "0",
            "candidate_label_required": ",".join(sorted(required_candidate_labels)),
            "candidate_label_filtered_records": "0",
            "protein_guidance_required_classes": ",".join(sorted(required_protein_guidance_classes)),
            "protein_guidance_filtered_records": "0",
            "min_top_query_cover_fraction": format_float(min_top_query_cover_fraction),
            "top_query_cover_filtered_records": "0",
            "min_read_terminal_source_mean_cov": format_float(
                min_read_terminal_source_mean_cov
            ),
            "read_terminal_source_mean_cov_filtered_records": "0",
            "selected_records": "0",
            "selected_bases": "0",
            **selected_protein_guidance_summary([]),
            "missing_candidate_fasta_records": "0",
            "missing_candidate_sequence_records": "0",
        }
    filter_expression = recommendation.get("filter_expression", "")
    recommendation_label = recommendation.get("label", "")
    recommendation_source = recommendation.get("source", "")
    for record in records:
        if recommendation_label and record.get("run_label", "") != recommendation_label:
            continue
        if recommendation_source and record.get("source", "") != recommendation_source:
            continue
        value = parse_float(record.get(field, ""))
        if value is None:
            continue
        numeric_records += 1
        if not compare_value(value, direction, threshold):
            continue
        label = record.get("candidate_label", "")
        if required_candidate_labels and label not in required_candidate_labels:
            candidate_label_filtered += 1
            continue
        if required_protein_guidance_classes and (
            record.get("protein_guidance_class", "") not in required_protein_guidance_classes
        ):
            protein_guidance_filtered += 1
            continue
        top_query_cover = parse_float(record.get("top_query_cover_fraction", ""))
        if (
            min_top_query_cover_fraction > 0.0
            and (top_query_cover is None or top_query_cover < min_top_query_cover_fraction)
        ):
            top_query_cover_filtered += 1
            continue
        source_mean_cov = parse_float(record.get("read_terminal_source_mean_cov", ""))
        if (
            min_read_terminal_source_mean_cov > 0.0
            and (
                source_mean_cov is None
                or source_mean_cov < min_read_terminal_source_mean_cov
            )
        ):
            read_terminal_source_mean_cov_filtered += 1
            continue
        record_id = record.get("record_id", "")
        fasta_records = candidate_fastas.get(label)
        if fasta_records is None:
            missing_fasta += 1
            continue
        fasta_record = fasta_records.get(record_id)
        if fasta_record is None:
            missing_sequence += 1
            continue
        _header, sequence = fasta_record
        selected_bases += len(sequence)
        out = {
            field_name: record.get(field_name, "")
            for field_name in SELECTED_FIELDS
        }
        out["candidate_label"] = label
        out["run_label"] = record.get("run_label", "")
        out["record_id"] = record_id
        out["output_id"] = f"swissprot_candidate_replay_{len(selected) + 1}"
        out["sequence"] = sequence
        out["sequence_bases"] = str(len(sequence))
        out["filter_expression"] = filter_expression
        out["filter_value"] = format_float(value)
        selected.append(out)
    return selected, {
        "numeric_records": str(numeric_records),
        "candidate_label_required": ",".join(sorted(required_candidate_labels)),
        "candidate_label_filtered_records": str(candidate_label_filtered),
        "protein_guidance_required_classes": ",".join(sorted(required_protein_guidance_classes)),
        "protein_guidance_filtered_records": str(protein_guidance_filtered),
        "min_top_query_cover_fraction": format_float(min_top_query_cover_fraction),
        "top_query_cover_filtered_records": str(top_query_cover_filtered),
        "min_read_terminal_source_mean_cov": format_float(
            min_read_terminal_source_mean_cov
        ),
        "read_terminal_source_mean_cov_filtered_records": str(
            read_terminal_source_mean_cov_filtered
        ),
        "selected_records": str(len(selected)),
        "selected_bases": str(selected_bases),
        **selected_protein_guidance_summary(selected),
        "missing_candidate_fasta_records": str(missing_fasta),
        "missing_candidate_sequence_records": str(missing_sequence),
    }


def selected_protein_guidance_summary(selected: list[dict[str, str]]) -> dict[str, str]:
    counts = {
        "strong_unique": 0,
        "ambiguous_top_hit": 0,
        "discordant_hsps": 0,
        "no_hit": 0,
    }
    for row in selected:
        guidance_class = row.get("protein_guidance_class", "")
        if guidance_class in counts:
            counts[guidance_class] += 1
    total = max(1, len(selected))
    return {
        "selected_strong_unique_records": str(counts["strong_unique"]),
        "selected_strong_unique_fraction": format_float(counts["strong_unique"] / total),
        "selected_ambiguous_top_hit_records": str(counts["ambiguous_top_hit"]),
        "selected_ambiguous_top_hit_fraction": format_float(
            counts["ambiguous_top_hit"] / total
        ),
        "selected_discordant_hsps_records": str(counts["discordant_hsps"]),
        "selected_discordant_hsps_fraction": format_float(
            counts["discordant_hsps"] / total
        ),
        "selected_no_hit_records": str(counts["no_hit"]),
        "selected_no_hit_fraction": format_float(counts["no_hit"] / total),
    }


def filter_paired_contained_base_flanks(
    selected: list[dict[str, str]],
    base_records: list[tuple[str, str]],
    *,
    require: bool,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    summary = {
        "paired_contained_base_flanks_required": str(bool(require)).lower(),
        "paired_contained_base_flank_groups": "0",
        "paired_contained_base_flank_filtered_records": "0",
    }
    if not require:
        return selected, summary

    groups: dict[int, dict[str, set[int]]] = {}
    for base_index, (_base_header, base_sequence) in enumerate(base_records):
        if not base_sequence:
            continue
        for selected_index, row in enumerate(selected):
            sequence = row.get("sequence", "")
            position = sequence.find(base_sequence)
            if position < 0:
                continue
            left = sequence[:position]
            right = sequence[position + len(base_sequence) :]
            if not left and not right:
                continue
            group = groups.setdefault(base_index, {"left": set(), "right": set()})
            if left:
                group["left"].add(selected_index)
            if right:
                group["right"].add(selected_index)

    paired_groups = {
        base_index: group
        for base_index, group in groups.items()
        if group["left"] and group["right"]
    }
    keep_indexes: set[int] = set()
    for group in paired_groups.values():
        keep_indexes.update(group["left"])
        keep_indexes.update(group["right"])
    filtered = [
        row for selected_index, row in enumerate(selected) if selected_index in keep_indexes
    ]
    summary["paired_contained_base_flank_groups"] = str(len(paired_groups))
    summary["paired_contained_base_flank_filtered_records"] = str(
        len(selected) - len(filtered)
    )
    return filtered, summary


def write_outputs(
    args: argparse.Namespace,
    selected: list[dict[str, str]],
    base_records: list[tuple[str, str]],
    summary: dict[str, str],
) -> None:
    stitch_enabled = getattr(args, "stitch_contained_base_flanks", False)
    stitch_left_policy = getattr(
        args,
        "stitch_contained_base_flanks_left_policy",
        "longest",
    )
    stitch_right_policy = getattr(
        args,
        "stitch_contained_base_flanks_right_policy",
        "longest",
    )
    shortest_like_policies = {
        "shortest",
        "shortest-if-window",
        "shortest-if-terminal-window",
    }
    stitch_before_dedupe = stitch_enabled and (
        stitch_left_policy in shortest_like_policies
        or stitch_right_policy in shortest_like_policies
    )
    materialized, selected_drop_summary = materialize_selected_records(
        selected,
        dedupe_contained=(
            getattr(args, "dedupe_selected_contained", False)
            and not stitch_before_dedupe
        ),
    )
    materialized, stitch_summary, stitch_audit_rows = (
        stitch_selected_contained_base_flanks(
            materialized,
            base_records,
            stitch=stitch_enabled,
            left_policy=stitch_left_policy,
            right_policy=stitch_right_policy,
            left_window_min_bases=getattr(
                args,
                "stitch_contained_base_flanks_left_window_min_bases",
                0,
            ),
            left_window_max_bases=getattr(
                args,
                "stitch_contained_base_flanks_left_window_max_bases",
                0,
            ),
            right_window_min_bases=getattr(
                args,
                "stitch_contained_base_flanks_right_window_min_bases",
                0,
            ),
            right_window_max_bases=getattr(
                args,
                "stitch_contained_base_flanks_right_window_max_bases",
                0,
            ),
            require_same_top_accession=getattr(
                args,
                "stitch_contained_base_flanks_require_same_top_accession",
                False,
            ),
            require_compatible_protein_coordinates=getattr(
                args,
                "stitch_contained_base_flanks_require_compatible_protein_coordinates",
                False,
            ),
            protein_coordinate_max_gap_aa=getattr(
                args,
                "stitch_contained_base_flanks_protein_coordinate_max_gap_aa",
                0,
            ),
            require_protein_coordinate_flank_order=getattr(
                args,
                "stitch_contained_base_flanks_require_protein_coordinate_flank_order",
                False,
            ),
            protein_coordinate_flank_order_slack_aa=getattr(
                args,
                "stitch_contained_base_flanks_protein_coordinate_flank_order_slack_aa",
                0,
            ),
            require_consistent_protein_frames=getattr(
                args,
                "stitch_contained_base_flanks_require_consistent_protein_frames",
                False,
            ),
            guard_scope=getattr(
                args,
                "stitch_contained_base_flanks_guard_scope",
                "all-flanks",
            ),
            audit_rejected=getattr(args, "audit_rejected_stitch_groups", False),
        )
    )
    if stitch_before_dedupe and getattr(args, "dedupe_selected_contained", False):
        materialized, selected_drop_summary = materialize_selected_records(
            materialized,
            dedupe_contained=True,
        )
    materialized = renumber_selected_records(materialized)
    materialized, unstitched_drop_summary = drop_unstitched_selected_records(
        materialized,
        drop=(
            stitch_enabled
            and getattr(args, "drop_unstitched_selected_when_stitching", False)
        ),
    )
    retained_base_records, base_drop_summary = retain_base_records(
        base_records,
        materialized,
        drop_contained=getattr(args, "drop_base_contained_by_selected", False),
    )
    summary.update(selected_drop_summary)
    summary.update(stitch_summary)
    summary.update(unstitched_drop_summary)
    summary["materialized_selected_records"] = str(len(materialized))
    summary["materialized_selected_bases"] = str(
        sum(len(row.get("sequence", "")) for row in materialized)
    )
    summary.update(base_drop_summary)

    output_records = list(retained_base_records)
    for row in materialized:
        header = " ".join(
            [
                row["output_id"],
                f"candidate_label={sanitize_header_value(row['candidate_label'])}",
                f"record_id={sanitize_header_value(row['record_id'])}",
                f"filter={sanitize_header_value(row['filter_expression'])}",
            ]
        )
        output_records.append((header, row["sequence"]))
    summary["output_records"] = str(len(output_records))
    summary["output_bases"] = str(sum(len(seq) for _header, seq in output_records))
    write_fasta(Path(args.out), output_records)
    if args.selected_out:
        selected_rows = [
            {field: row.get(field, "") for field in SELECTED_FIELDS}
            for row in materialized
        ]
        write_tsv(Path(args.selected_out), selected_rows, SELECTED_FIELDS)
    if args.summary_out:
        write_tsv(Path(args.summary_out), [summary], SUMMARY_FIELDS)
    if getattr(args, "stitch_contained_base_flanks_audit_out", None):
        write_tsv(
            Path(args.stitch_contained_base_flanks_audit_out),
            stitch_audit_rows,
            AUDIT_FIELDS,
        )


def apply_stitch_contained_base_flanks_recommendations(
    args: argparse.Namespace,
    summary: dict[str, str],
) -> None:
    raw_path = getattr(args, "stitch_contained_base_flanks_recommendations", "")
    if not raw_path:
        return
    path = Path(raw_path)
    summary["stitch_contained_base_flanks_recommendations"] = str(path)
    rows = read_tsv(path)
    if not rows:
        summary["stitch_contained_base_flanks_recommendation_status"] = "missing"
        return

    applied_sides: list[str] = []
    for row in rows:
        side = row.get("side", "")
        if side not in {"left", "right"} or not parse_bool(row.get("recommended", "")):
            continue
        window_min = parse_int_optional(row.get("window_min_bases", "")) or 0
        window_max = parse_int_optional(row.get("window_max_bases", "")) or 0
        setattr(
            args,
            f"stitch_contained_base_flanks_{side}_policy",
            "shortest-if-terminal-window",
        )
        setattr(
            args,
            f"stitch_contained_base_flanks_{side}_window_min_bases",
            window_min,
        )
        setattr(
            args,
            f"stitch_contained_base_flanks_{side}_window_max_bases",
            window_max,
        )
        summary[f"stitch_contained_base_flanks_recommendation_{side}_policy"] = (
            "shortest-if-terminal-window"
        )
        summary[
            f"stitch_contained_base_flanks_recommendation_{side}_window_min_bases"
        ] = str(window_min)
        summary[
            f"stitch_contained_base_flanks_recommendation_{side}_window_max_bases"
        ] = str(window_max)
        applied_sides.append(side)

    if applied_sides:
        args.stitch_contained_base_flanks = True
        summary["stitch_contained_base_flanks_recommendation_status"] = "applied"
        summary["stitch_contained_base_flanks_recommendation_applied_sides"] = (
            ";".join(applied_sides)
        )
    else:
        summary["stitch_contained_base_flanks_recommendation_status"] = (
            "no_recommended_sides"
        )


def materialize_selected_records(
    selected: list[dict[str, str]],
    *,
    dedupe_contained: bool,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    drop_indexes: set[int] = set()
    if dedupe_contained:
        drop_indexes = selected_contained_drop_indexes(selected)
    materialized: list[dict[str, str]] = []
    dropped_bases = 0
    for index, row in enumerate(selected):
        if index in drop_indexes:
            dropped_bases += len(row.get("sequence", ""))
            continue
        out = dict(row)
        out["output_id"] = f"swissprot_candidate_replay_{len(materialized) + 1}"
        materialized.append(out)
    return materialized, {
        "dropped_selected_contained_records": str(len(drop_indexes)),
        "dropped_selected_contained_bases": str(dropped_bases),
    }


def selected_contained_drop_indexes(selected: list[dict[str, str]]) -> set[int]:
    drop_indexes: set[int] = set()
    for index, row in enumerate(selected):
        sequence = row.get("sequence", "")
        if not sequence:
            continue
        for other_index, other in enumerate(selected):
            if index == other_index:
                continue
            other_sequence = other.get("sequence", "")
            if not other_sequence:
                continue
            if sequence in other_sequence and (
                len(other_sequence) > len(sequence) or other_index < index
            ):
                drop_indexes.add(index)
                break
    return drop_indexes


def stitch_selected_contained_base_flanks(
    selected: list[dict[str, str]],
    base_records: list[tuple[str, str]],
    *,
    stitch: bool,
    left_policy: str = "longest",
    right_policy: str = "longest",
    left_window_min_bases: int = 0,
    left_window_max_bases: int = 0,
    right_window_min_bases: int = 0,
    right_window_max_bases: int = 0,
    require_same_top_accession: bool = False,
    require_compatible_protein_coordinates: bool = False,
    protein_coordinate_max_gap_aa: int = 0,
    require_protein_coordinate_flank_order: bool = False,
    protein_coordinate_flank_order_slack_aa: int = 0,
    require_consistent_protein_frames: bool = False,
    guard_scope: str = "all-flanks",
    audit_rejected: bool = False,
) -> tuple[list[dict[str, str]], dict[str, str], list[dict[str, str]]]:
    summary = {
        "stitched_selected_records": "0",
        "stitched_selected_bases": "0",
        "stitched_selected_added_bases": "0",
        "stitched_selected_left_policy_longest_groups": "0",
        "stitched_selected_left_policy_shortest_groups": "0",
        "stitched_selected_left_outlier_records": "0",
        "stitched_selected_left_outlier_record_bases": "0",
        "stitched_selected_right_policy_longest_groups": "0",
        "stitched_selected_right_policy_shortest_groups": "0",
        "stitched_selected_right_outlier_records": "0",
        "stitched_selected_right_outlier_record_bases": "0",
        "stitched_selected_guard_scope": guard_scope,
        "stitched_selected_same_top_accession_required": str(
            bool(require_same_top_accession)
        ).lower(),
        "stitched_selected_same_top_accession_rejected_groups": "0",
        "stitched_selected_protein_coordinate_guard_required": str(
            bool(require_compatible_protein_coordinates)
        ).lower(),
        "stitched_selected_protein_coordinate_max_gap_aa": str(
            protein_coordinate_max_gap_aa
        ),
        "stitched_selected_protein_coordinate_order_required": str(
            bool(require_protein_coordinate_flank_order)
        ).lower(),
        "stitched_selected_protein_coordinate_order_slack_aa": str(
            protein_coordinate_flank_order_slack_aa
        ),
        "stitched_selected_protein_coordinate_order_rejected_groups": "0",
        "stitched_selected_protein_coordinate_rejected_groups": "0",
        "stitched_selected_protein_frame_guard_required": str(
            bool(require_consistent_protein_frames)
        ).lower(),
        "stitched_selected_protein_frame_rejected_groups": "0",
        "dropped_selected_stitched_records": "0",
        "dropped_selected_stitched_bases": "0",
    }
    if not stitch:
        return selected, summary, []

    stitch_by_first_index: dict[int, dict[str, str]] = {}
    consumed_indexes: set[int] = set()
    audit_rows: list[dict[str, str]] = []
    dropped_bases = 0
    stitched_bases = 0
    stitched_added_bases = 0
    left_policy_longest_groups = 0
    left_policy_shortest_groups = 0
    left_outlier_records = 0
    left_outlier_record_bases = 0
    right_policy_longest_groups = 0
    right_policy_shortest_groups = 0
    right_outlier_records = 0
    right_outlier_record_bases = 0
    same_accession_rejected_groups = 0
    protein_coordinate_rejected_groups = 0
    protein_coordinate_order_rejected_groups = 0
    protein_frame_rejected_groups = 0

    for base_header, base_sequence in base_records:
        if not base_sequence:
            continue
        group: list[tuple[int, dict[str, str], str, str, str]] = []
        for index, row in enumerate(selected):
            if index in consumed_indexes:
                continue
            sequence = row.get("sequence", "")
            position = sequence.find(base_sequence)
            if position < 0:
                continue
            left = sequence[:position]
            right = sequence[position + len(base_sequence) :]
            group.append((index, row, sequence, left, right))
        guard_rejection = stitch_group_guard_rejection_reason(
            group,
            left_policy=left_policy,
            right_policy=right_policy,
            left_window_min_bases=left_window_min_bases,
            left_window_max_bases=left_window_max_bases,
            right_window_min_bases=right_window_min_bases,
            right_window_max_bases=right_window_max_bases,
            require_same_top_accession=require_same_top_accession,
            require_compatible_protein_coordinates=require_compatible_protein_coordinates,
            protein_coordinate_max_gap_aa=protein_coordinate_max_gap_aa,
            require_protein_coordinate_flank_order=require_protein_coordinate_flank_order,
            protein_coordinate_flank_order_slack_aa=protein_coordinate_flank_order_slack_aa,
            require_consistent_protein_frames=require_consistent_protein_frames,
            guard_scope=guard_scope,
        )
        if guard_rejection and audit_rejected:
            rejected_audit = stitch_rejected_audit_row(
                base_header,
                base_sequence,
                group,
                guard_rejection=guard_rejection,
                left_policy=left_policy,
                right_policy=right_policy,
                left_window_min_bases=left_window_min_bases,
                left_window_max_bases=left_window_max_bases,
                right_window_min_bases=right_window_min_bases,
                right_window_max_bases=right_window_max_bases,
                require_same_top_accession=require_same_top_accession,
                require_compatible_protein_coordinates=require_compatible_protein_coordinates,
                protein_coordinate_max_gap_aa=protein_coordinate_max_gap_aa,
                require_protein_coordinate_flank_order=require_protein_coordinate_flank_order,
                protein_coordinate_flank_order_slack_aa=protein_coordinate_flank_order_slack_aa,
                require_consistent_protein_frames=require_consistent_protein_frames,
                guard_scope=guard_scope,
            )
            if rejected_audit is not None:
                audit_rows.append(rejected_audit)
        if guard_rejection == "same_top_accession":
            same_accession_rejected_groups += 1
            continue
        if guard_rejection == "protein_coordinate":
            protein_coordinate_rejected_groups += 1
            continue
        if guard_rejection == "protein_coordinate_order":
            protein_coordinate_order_rejected_groups += 1
            continue
        if guard_rejection == "protein_frame":
            protein_frame_rejected_groups += 1
            continue
        stitched = stitch_group_for_base(
            base_header,
            base_sequence,
            group,
            left_policy=left_policy,
            right_policy=right_policy,
            left_window_min_bases=left_window_min_bases,
            left_window_max_bases=left_window_max_bases,
            right_window_min_bases=right_window_min_bases,
            right_window_max_bases=right_window_max_bases,
            require_same_top_accession=require_same_top_accession,
            require_compatible_protein_coordinates=require_compatible_protein_coordinates,
            protein_coordinate_max_gap_aa=protein_coordinate_max_gap_aa,
            require_protein_coordinate_flank_order=require_protein_coordinate_flank_order,
            protein_coordinate_flank_order_slack_aa=protein_coordinate_flank_order_slack_aa,
            require_consistent_protein_frames=require_consistent_protein_frames,
            guard_scope=guard_scope,
        )
        if stitched is None:
            continue
        (
            first_index,
            stitched_row,
            replaced,
            effective_left_policy,
            effective_right_policy,
            left_outliers,
            right_outliers,
        ) = stitched
        replaced_indexes = {index for index, _row, _sequence in replaced}
        consumed_indexes.update(replaced_indexes)
        stitch_by_first_index[first_index] = stitched_row
        dropped_bases += sum(len(sequence) for _index, _row, sequence in replaced)
        if effective_left_policy == "longest":
            left_policy_longest_groups += 1
        elif effective_left_policy == "shortest":
            left_policy_shortest_groups += 1
        if effective_right_policy == "longest":
            right_policy_longest_groups += 1
        elif effective_right_policy == "shortest":
            right_policy_shortest_groups += 1
        left_outlier_records += len(left_outliers)
        left_outlier_record_bases += sum(
            len(sequence) for _index, _row, sequence in left_outliers
        )
        right_outlier_records += len(right_outliers)
        right_outlier_record_bases += sum(
            len(sequence) for _index, _row, sequence in right_outliers
        )
        stitched_sequence = stitched_row["sequence"]
        stitched_bases += len(stitched_sequence)
        stitched_added = len(stitched_sequence) - max(
            len(sequence) for _index, _row, sequence in replaced
        )
        stitched_added_bases += stitched_added
        audit_rows.append(
            stitch_audit_row(
                base_header,
                base_sequence,
                group,
                stitched_row,
                replaced,
                left_outliers,
                right_outliers,
                requested_left_policy=left_policy,
                requested_right_policy=right_policy,
                effective_left_policy=effective_left_policy,
                effective_right_policy=effective_right_policy,
                left_window_min_bases=left_window_min_bases,
                left_window_max_bases=left_window_max_bases,
                right_window_min_bases=right_window_min_bases,
                right_window_max_bases=right_window_max_bases,
                stitched_added_bases=stitched_added,
                require_same_top_accession=require_same_top_accession,
                require_compatible_protein_coordinates=require_compatible_protein_coordinates,
                protein_coordinate_max_gap_aa=protein_coordinate_max_gap_aa,
                require_protein_coordinate_flank_order=require_protein_coordinate_flank_order,
                protein_coordinate_flank_order_slack_aa=protein_coordinate_flank_order_slack_aa,
                require_consistent_protein_frames=require_consistent_protein_frames,
                guard_scope=guard_scope,
                guard_rejection="",
            )
        )

    summary["stitched_selected_same_top_accession_rejected_groups"] = str(
        same_accession_rejected_groups
    )
    summary["stitched_selected_protein_coordinate_rejected_groups"] = str(
        protein_coordinate_rejected_groups
    )
    summary["stitched_selected_protein_coordinate_order_rejected_groups"] = str(
        protein_coordinate_order_rejected_groups
    )
    summary["stitched_selected_protein_frame_rejected_groups"] = str(
        protein_frame_rejected_groups
    )
    if not stitch_by_first_index:
        return selected, summary, audit_rows

    out: list[dict[str, str]] = []
    for index, row in enumerate(selected):
        if index in stitch_by_first_index:
            out.append(stitch_by_first_index[index])
        elif index in consumed_indexes:
            continue
        else:
            out.append(row)

    summary.update(
        {
            "stitched_selected_records": str(len(stitch_by_first_index)),
            "stitched_selected_bases": str(stitched_bases),
            "stitched_selected_added_bases": str(stitched_added_bases),
            "stitched_selected_left_policy_longest_groups": str(
                left_policy_longest_groups
            ),
            "stitched_selected_left_policy_shortest_groups": str(
                left_policy_shortest_groups
            ),
            "stitched_selected_left_outlier_records": str(left_outlier_records),
            "stitched_selected_left_outlier_record_bases": str(
                left_outlier_record_bases
            ),
            "stitched_selected_right_policy_longest_groups": str(
                right_policy_longest_groups
            ),
            "stitched_selected_right_policy_shortest_groups": str(
                right_policy_shortest_groups
            ),
            "stitched_selected_right_outlier_records": str(right_outlier_records),
            "stitched_selected_right_outlier_record_bases": str(
                right_outlier_record_bases
            ),
            "stitched_selected_same_top_accession_rejected_groups": str(
                same_accession_rejected_groups
            ),
            "stitched_selected_protein_coordinate_rejected_groups": str(
                protein_coordinate_rejected_groups
            ),
            "stitched_selected_protein_coordinate_order_rejected_groups": str(
                protein_coordinate_order_rejected_groups
            ),
            "stitched_selected_protein_frame_rejected_groups": str(
                protein_frame_rejected_groups
            ),
            "dropped_selected_stitched_records": str(len(consumed_indexes)),
            "dropped_selected_stitched_bases": str(dropped_bases),
        }
    )
    return out, summary, audit_rows


def stitch_audit_row(
    base_header: str,
    base_sequence: str,
    group: list[tuple[int, dict[str, str], str, str, str]],
    stitched_row: dict[str, str],
    replaced: list[tuple[int, dict[str, str], str]],
    left_outliers: list[tuple[int, dict[str, str], str]],
    right_outliers: list[tuple[int, dict[str, str], str]],
    *,
    requested_left_policy: str,
    requested_right_policy: str,
    effective_left_policy: str,
    effective_right_policy: str,
    left_window_min_bases: int,
    left_window_max_bases: int,
    right_window_min_bases: int,
    right_window_max_bases: int,
    stitched_added_bases: int,
    require_same_top_accession: bool,
    require_compatible_protein_coordinates: bool,
    protein_coordinate_max_gap_aa: int,
    require_protein_coordinate_flank_order: bool,
    protein_coordinate_flank_order_slack_aa: int,
    require_consistent_protein_frames: bool,
    guard_scope: str,
    guard_rejection: str,
) -> dict[str, str]:
    left_entries = [
        (row.get("record_id", ""), len(left))
        for _index, row, _sequence, left, _right in group
        if left
    ]
    right_entries = [
        (row.get("record_id", ""), len(right))
        for _index, row, _sequence, _left, right in group
        if right
    ]
    left_lengths = [length for _record_id, length in left_entries]
    right_lengths = [length for _record_id, length in right_entries]
    stitched_sequence = stitched_row.get("sequence", "")
    base_position = stitched_sequence.find(base_sequence)
    chosen_left_bases = base_position if base_position >= 0 else 0
    chosen_right_bases = (
        len(stitched_sequence) - base_position - len(base_sequence)
        if base_position >= 0
        else 0
    )
    chosen_left = stitched_sequence[:base_position] if base_position >= 0 else ""
    chosen_right = (
        stitched_sequence[base_position + len(base_sequence) :]
        if base_position >= 0
        else ""
    )
    guard_group = stitch_group_guard_subset(
        group,
        chosen_left=chosen_left,
        chosen_right=chosen_right,
        effective_left_policy=effective_left_policy,
        effective_right_policy=effective_right_policy,
        guard_scope=guard_scope,
    )
    same_top_accession, top_accessions = stitch_group_top_accession_status(guard_group)
    protein_compatible, protein_coordinate_details = stitch_group_protein_coordinate_status(
        guard_group,
        protein_coordinate_max_gap_aa=protein_coordinate_max_gap_aa,
    )
    protein_coordinate_order, protein_coordinate_order_details = (
        stitch_group_protein_coordinate_flank_order_status(
            guard_group,
            protein_coordinate_flank_order_slack_aa=protein_coordinate_flank_order_slack_aa,
        )
    )
    protein_frames_consistent, protein_frame_details = stitch_group_protein_frame_status(
        guard_group,
    )
    return {
        "base_id": fasta_record_id(base_header),
        "base_bases": str(len(base_sequence)),
        "candidate_records": str(len(group)),
        "left_records": str(len(left_entries)),
        "right_records": str(len(right_entries)),
        "left_record_ids": ",".join(record_id for record_id, _length in left_entries),
        "right_record_ids": ",".join(record_id for record_id, _length in right_entries),
        "left_bases": ",".join(str(length) for _record_id, length in left_entries),
        "right_bases": ",".join(str(length) for _record_id, length in right_entries),
        "left_min_bases": str(min(left_lengths)) if left_lengths else "0",
        "left_max_bases": str(max(left_lengths)) if left_lengths else "0",
        "chosen_left_bases": str(chosen_left_bases),
        "chosen_right_bases": str(chosen_right_bases),
        "right_min_bases": str(min(right_lengths)) if right_lengths else "0",
        "right_max_bases": str(max(right_lengths)) if right_lengths else "0",
        "requested_left_policy": requested_left_policy,
        "effective_left_policy": effective_left_policy,
        "requested_right_policy": requested_right_policy,
        "effective_right_policy": effective_right_policy,
        "left_window_min_bases": str(left_window_min_bases),
        "left_window_max_bases": str(left_window_max_bases),
        "right_window_min_bases": str(right_window_min_bases),
        "right_window_max_bases": str(right_window_max_bases),
        "guard_scope": guard_scope,
        "same_top_accession_required": str(bool(require_same_top_accession)).lower(),
        "same_top_accession": str(same_top_accession).lower(),
        "top_accessions": ",".join(top_accessions),
        "protein_coordinate_guard_required": str(
            bool(require_compatible_protein_coordinates)
        ).lower(),
        "protein_coordinate_compatible": str(protein_compatible).lower(),
        "protein_coordinate_max_gap_aa": str(protein_coordinate_max_gap_aa),
        "protein_coordinate_gap_aa": str(
            protein_coordinate_details.get("max_gap_aa", "")
        ),
        "protein_coordinate_intervals": protein_coordinate_details.get(
            "intervals",
            "",
        ),
        "protein_coordinate_flank_order_required": str(
            bool(require_protein_coordinate_flank_order)
        ).lower(),
        "protein_coordinate_flank_order_slack_aa": str(
            protein_coordinate_flank_order_slack_aa
        ),
        "protein_coordinate_flank_order": str(protein_coordinate_order).lower(),
        "protein_coordinate_left_intervals": protein_coordinate_order_details.get(
            "left_intervals",
            "",
        ),
        "protein_coordinate_right_intervals": protein_coordinate_order_details.get(
            "right_intervals",
            "",
        ),
        "protein_frame_guard_required": str(
            bool(require_consistent_protein_frames)
        ).lower(),
        "protein_frames_consistent": str(protein_frames_consistent).lower(),
        "protein_frames": protein_frame_details.get("frames", ""),
        "guard_rejection": guard_rejection,
        "stitched_record_id": stitched_row.get("record_id", ""),
        "stitched_bases": str(len(stitched_sequence)),
        "stitched_added_bases": str(stitched_added_bases),
        "replaced_records": str(len(replaced)),
        "replaced_record_ids": ",".join(
            row.get("record_id", "") for _i, row, _s in replaced
        ),
        "left_outlier_records": str(len(left_outliers)),
        "left_outlier_record_ids": ",".join(
            row.get("record_id", "") for _i, row, _s in left_outliers
        ),
        "left_outlier_record_bases": str(
            sum(len(sequence) for _i, _row, sequence in left_outliers)
        ),
        "right_outlier_records": str(len(right_outliers)),
        "right_outlier_record_ids": ",".join(
            row.get("record_id", "") for _i, row, _s in right_outliers
        ),
        "right_outlier_record_bases": str(
            sum(len(sequence) for _i, _row, sequence in right_outliers)
        ),
    }


def stitch_rejected_audit_row(
    base_header: str,
    base_sequence: str,
    group: list[tuple[int, dict[str, str], str, str, str]],
    *,
    guard_rejection: str,
    left_policy: str,
    right_policy: str,
    left_window_min_bases: int,
    left_window_max_bases: int,
    right_window_min_bases: int,
    right_window_max_bases: int,
    require_same_top_accession: bool,
    require_compatible_protein_coordinates: bool,
    protein_coordinate_max_gap_aa: int,
    require_protein_coordinate_flank_order: bool,
    protein_coordinate_flank_order_slack_aa: int,
    require_consistent_protein_frames: bool,
    guard_scope: str,
) -> dict[str, str] | None:
    plan = resolve_stitch_group_plan(
        group,
        left_policy=left_policy,
        right_policy=right_policy,
        left_window_min_bases=left_window_min_bases,
        left_window_max_bases=left_window_max_bases,
        right_window_min_bases=right_window_min_bases,
        right_window_max_bases=right_window_max_bases,
    )
    if plan is None:
        return None
    (
        left_group,
        right_group,
        effective_left_policy,
        effective_right_policy,
        chosen_left,
        chosen_right,
    ) = plan
    replaced_by_index: dict[int, tuple[int, dict[str, str], str]] = {}
    for index, row, sequence, _flank in left_group + right_group:
        replaced_by_index[index] = (index, row, sequence)
    stitched_row = {
        "record_id": "",
        "sequence": chosen_left + base_sequence + chosen_right,
    }
    return stitch_audit_row(
        base_header,
        base_sequence,
        group,
        stitched_row,
        list(replaced_by_index.values()),
        [],
        [],
        requested_left_policy=left_policy,
        requested_right_policy=right_policy,
        effective_left_policy=effective_left_policy,
        effective_right_policy=effective_right_policy,
        left_window_min_bases=left_window_min_bases,
        left_window_max_bases=left_window_max_bases,
        right_window_min_bases=right_window_min_bases,
        right_window_max_bases=right_window_max_bases,
        stitched_added_bases=0,
        require_same_top_accession=require_same_top_accession,
        require_compatible_protein_coordinates=require_compatible_protein_coordinates,
        protein_coordinate_max_gap_aa=protein_coordinate_max_gap_aa,
        require_protein_coordinate_flank_order=require_protein_coordinate_flank_order,
        protein_coordinate_flank_order_slack_aa=protein_coordinate_flank_order_slack_aa,
        require_consistent_protein_frames=require_consistent_protein_frames,
        guard_scope=guard_scope,
        guard_rejection=guard_rejection,
    )


def stitch_group_for_base(
    base_header: str,
    base_sequence: str,
    group: list[tuple[int, dict[str, str], str, str, str]],
    *,
    left_policy: str = "longest",
    right_policy: str = "longest",
    left_window_min_bases: int = 0,
    left_window_max_bases: int = 0,
    right_window_min_bases: int = 0,
    right_window_max_bases: int = 0,
    require_same_top_accession: bool = False,
    require_compatible_protein_coordinates: bool = False,
    protein_coordinate_max_gap_aa: int = 0,
    require_protein_coordinate_flank_order: bool = False,
    protein_coordinate_flank_order_slack_aa: int = 0,
    require_consistent_protein_frames: bool = False,
    guard_scope: str = "all-flanks",
) -> tuple[
    int,
    dict[str, str],
    list[tuple[int, dict[str, str], str]],
    str,
    str,
    list[tuple[int, dict[str, str], str]],
    list[tuple[int, dict[str, str], str]],
] | None:
    plan = resolve_stitch_group_plan(
        group,
        left_policy=left_policy,
        right_policy=right_policy,
        left_window_min_bases=left_window_min_bases,
        left_window_max_bases=left_window_max_bases,
        right_window_min_bases=right_window_min_bases,
        right_window_max_bases=right_window_max_bases,
    )
    if plan is None:
        return None
    (
        _left_group,
        _right_group,
        effective_left_policy,
        effective_right_policy,
        left,
        right,
    ) = plan
    guard_rejection = stitch_group_guard_rejection_reason_for_plan(
        group,
        chosen_left=left,
        chosen_right=right,
        effective_left_policy=effective_left_policy,
        effective_right_policy=effective_right_policy,
        require_same_top_accession=require_same_top_accession,
        require_compatible_protein_coordinates=require_compatible_protein_coordinates,
        protein_coordinate_max_gap_aa=protein_coordinate_max_gap_aa,
        require_protein_coordinate_flank_order=require_protein_coordinate_flank_order,
        protein_coordinate_flank_order_slack_aa=protein_coordinate_flank_order_slack_aa,
        require_consistent_protein_frames=require_consistent_protein_frames,
        guard_scope=guard_scope,
    )
    if guard_rejection:
        return None
    if not left or not right:
        return None
    stitched_sequence = left + base_sequence + right
    required_sequences = [
        sequence
        for _index, _row, sequence, candidate_left, candidate_right in group
        if flank_is_required(candidate_left, left, effective_left_policy)
        and flank_is_required(candidate_right, right, effective_right_policy)
    ]
    if len(stitched_sequence) <= max(len(sequence) for sequence in required_sequences):
        return None
    if any(sequence not in stitched_sequence for sequence in required_sequences):
        return None

    first_index, template, _sequence, _left, _right = min(group, key=lambda item: item[0])
    out = dict(template)
    out["record_id"] = f"stitch_{fasta_record_id(base_header)}"
    out["sequence"] = stitched_sequence
    out["sequence_bases"] = str(len(stitched_sequence))
    out["filter_expression"] = append_filter_note(
        out.get("filter_expression", ""),
        "stitch_contained_base_flanks",
    )
    if effective_left_policy == "shortest" or effective_right_policy == "shortest":
        replaced = [
            (index, row, sequence)
            for index, row, sequence, _left, _right in group
        ]
        left_outliers = [
            (index, row, sequence)
            for index, row, sequence, candidate_left, _right in group
            if (
                effective_left_policy == "shortest"
                and candidate_left
                and sequence not in stitched_sequence
            )
        ]
        right_outliers = [
            (index, row, sequence)
            for index, row, sequence, _left, candidate_right in group
            if (
                effective_right_policy == "shortest"
                and candidate_right
                and sequence not in stitched_sequence
            )
        ]
    else:
        replaced = [
            (index, row, sequence)
            for index, row, sequence, _left, _right in group
            if sequence in stitched_sequence
        ]
        left_outliers = []
        right_outliers = []
    return (
        first_index,
        out,
        replaced,
        effective_left_policy,
        effective_right_policy,
        left_outliers,
        right_outliers,
    )


def resolve_stitch_group_plan(
    group: list[tuple[int, dict[str, str], str, str, str]],
    *,
    left_policy: str,
    right_policy: str,
    left_window_min_bases: int,
    left_window_max_bases: int,
    right_window_min_bases: int,
    right_window_max_bases: int,
) -> tuple[
    list[tuple[int, dict[str, str], str, str]],
    list[tuple[int, dict[str, str], str, str]],
    str,
    str,
    str,
    str,
] | None:
    if len(group) < 2:
        return None
    left_group = [
        (index, row, sequence, left)
        for index, row, sequence, left, _right in group
        if left
    ]
    right_group = [
        (index, row, sequence, right)
        for index, row, sequence, _left, right in group
        if right
    ]
    if not left_group or not right_group:
        return None
    effective_left_policy = effective_stitch_flank_policy(
        left_policy,
        [(row, left) for _index, row, _sequence, left in left_group],
        side="left",
        window_min_bases=left_window_min_bases,
        window_max_bases=left_window_max_bases,
    )
    if effective_left_policy == "longest":
        left = max((left for _index, _row, _sequence, left in left_group), key=len)
    elif effective_left_policy == "shortest":
        left = min((left for _index, _row, _sequence, left in left_group), key=len)
    else:
        raise SystemExit(f"unsupported stitch left-flank policy: {effective_left_policy}")
    effective_right_policy = effective_stitch_flank_policy(
        right_policy,
        [(row, right) for _index, row, _sequence, right in right_group],
        side="right",
        window_min_bases=right_window_min_bases,
        window_max_bases=right_window_max_bases,
    )
    if effective_right_policy == "longest":
        right = max((right for _index, _row, _sequence, right in right_group), key=len)
    elif effective_right_policy == "shortest":
        right = min((right for _index, _row, _sequence, right in right_group), key=len)
    else:
        raise SystemExit(f"unsupported stitch right-flank policy: {effective_right_policy}")
    return (
        left_group,
        right_group,
        effective_left_policy,
        effective_right_policy,
        left,
        right,
    )


def stitch_group_guard_rejection_reason(
    group: list[tuple[int, dict[str, str], str, str, str]],
    *,
    left_policy: str,
    right_policy: str,
    left_window_min_bases: int,
    left_window_max_bases: int,
    right_window_min_bases: int,
    right_window_max_bases: int,
    require_same_top_accession: bool,
    require_compatible_protein_coordinates: bool,
    protein_coordinate_max_gap_aa: int,
    require_protein_coordinate_flank_order: bool,
    protein_coordinate_flank_order_slack_aa: int,
    require_consistent_protein_frames: bool,
    guard_scope: str,
) -> str:
    plan = resolve_stitch_group_plan(
        group,
        left_policy=left_policy,
        right_policy=right_policy,
        left_window_min_bases=left_window_min_bases,
        left_window_max_bases=left_window_max_bases,
        right_window_min_bases=right_window_min_bases,
        right_window_max_bases=right_window_max_bases,
    )
    if plan is None:
        return ""
    (
        _left_group,
        _right_group,
        effective_left_policy,
        effective_right_policy,
        chosen_left,
        chosen_right,
    ) = plan
    return stitch_group_guard_rejection_reason_for_plan(
        group,
        chosen_left=chosen_left,
        chosen_right=chosen_right,
        effective_left_policy=effective_left_policy,
        effective_right_policy=effective_right_policy,
        require_same_top_accession=require_same_top_accession,
        require_compatible_protein_coordinates=require_compatible_protein_coordinates,
        protein_coordinate_max_gap_aa=protein_coordinate_max_gap_aa,
        require_protein_coordinate_flank_order=require_protein_coordinate_flank_order,
        protein_coordinate_flank_order_slack_aa=protein_coordinate_flank_order_slack_aa,
        require_consistent_protein_frames=require_consistent_protein_frames,
        guard_scope=guard_scope,
    )


def stitch_group_guard_rejection_reason_for_plan(
    group: list[tuple[int, dict[str, str], str, str, str]],
    *,
    chosen_left: str,
    chosen_right: str,
    effective_left_policy: str,
    effective_right_policy: str,
    require_same_top_accession: bool,
    require_compatible_protein_coordinates: bool,
    protein_coordinate_max_gap_aa: int,
    require_protein_coordinate_flank_order: bool,
    protein_coordinate_flank_order_slack_aa: int,
    require_consistent_protein_frames: bool,
    guard_scope: str,
) -> str:
    if not (
        require_same_top_accession
        or require_compatible_protein_coordinates
        or require_protein_coordinate_flank_order
        or require_consistent_protein_frames
    ):
        return ""
    guard_group = stitch_group_guard_subset(
        group,
        chosen_left=chosen_left,
        chosen_right=chosen_right,
        effective_left_policy=effective_left_policy,
        effective_right_policy=effective_right_policy,
        guard_scope=guard_scope,
    )
    if require_same_top_accession:
        same_top_accession, _top_accessions = stitch_group_top_accession_status(
            guard_group
        )
        if not same_top_accession:
            return "same_top_accession"
    if require_compatible_protein_coordinates:
        protein_compatible, _details = stitch_group_protein_coordinate_status(
            guard_group,
            protein_coordinate_max_gap_aa=protein_coordinate_max_gap_aa,
        )
        if not protein_compatible:
            return "protein_coordinate"
    if require_protein_coordinate_flank_order:
        protein_ordered, _details = stitch_group_protein_coordinate_flank_order_status(
            guard_group,
            protein_coordinate_flank_order_slack_aa=protein_coordinate_flank_order_slack_aa,
        )
        if not protein_ordered:
            return "protein_coordinate_order"
    if require_consistent_protein_frames:
        protein_frames_consistent, _details = stitch_group_protein_frame_status(
            guard_group,
        )
        if not protein_frames_consistent:
            return "protein_frame"
    return ""


def stitch_group_guard_subset(
    group: list[tuple[int, dict[str, str], str, str, str]],
    *,
    chosen_left: str,
    chosen_right: str,
    effective_left_policy: str,
    effective_right_policy: str,
    guard_scope: str,
) -> list[tuple[int, dict[str, str], str, str, str]]:
    if guard_scope == "all-flanks":
        return [
            (index, row, sequence, left, right)
            for index, row, sequence, left, right in group
            if left or right
        ]
    if guard_scope != "required-flanks":
        raise SystemExit(f"unsupported stitch guard scope: {guard_scope}")
    return [
        (index, row, sequence, left, right)
        for index, row, sequence, left, right in group
        if (left or right)
        and flank_is_required(left, chosen_left, effective_left_policy)
        and flank_is_required(right, chosen_right, effective_right_policy)
    ]


def flank_is_required(candidate_flank: str, chosen_flank: str, policy: str) -> bool:
    return not (
        policy == "shortest"
        and candidate_flank
        and candidate_flank != chosen_flank
    )


def stitch_group_top_accession_status(
    group: list[tuple[int, dict[str, str], str, str, str]],
) -> tuple[bool, list[str]]:
    flank_rows = [
        row
        for _index, row, _sequence, left, right in group
        if left or right
    ]
    accessions = sorted(
        {
            row.get("top_accession", "").strip()
            for row in flank_rows
            if row.get("top_accession", "").strip()
        }
    )
    same_top_accession = bool(flank_rows) and len(accessions) == 1 and all(
        row.get("top_accession", "").strip() for row in flank_rows
    )
    return same_top_accession, accessions


def stitch_group_protein_coordinate_status(
    group: list[tuple[int, dict[str, str], str, str, str]],
    *,
    protein_coordinate_max_gap_aa: int = 0,
) -> tuple[bool, dict[str, str]]:
    same_accession, accessions = stitch_group_top_accession_status(group)
    intervals: list[tuple[int, int, str]] = []
    for _index, row, _sequence, left, right in group:
        if not (left or right):
            continue
        start = parse_int_optional(row.get("top_subject_start", ""))
        end = parse_int_optional(row.get("top_subject_end", ""))
        if start is None or end is None or start < 1 or end < 1:
            return False, {
                "accessions": ",".join(accessions),
                "intervals": format_protein_intervals(intervals),
                "max_gap_aa": "",
            }
        if not parse_bool(row.get("top_subject_monotonic", "true")):
            return False, {
                "accessions": ",".join(accessions),
                "intervals": format_protein_intervals(intervals),
                "max_gap_aa": "",
            }
        intervals.append((min(start, end), max(start, end), row.get("record_id", "")))
    if not same_accession or not intervals:
        return False, {
            "accessions": ",".join(accessions),
            "intervals": format_protein_intervals(intervals),
            "max_gap_aa": "",
        }
    intervals.sort()
    max_gap = 0
    current_end = intervals[0][1]
    for start, end, _record_id in intervals[1:]:
        max_gap = max(max_gap, max(0, start - current_end - 1))
        current_end = max(current_end, end)
    compatible = max_gap <= max(0, protein_coordinate_max_gap_aa)
    return compatible, {
        "accessions": ",".join(accessions),
        "intervals": format_protein_intervals(intervals),
        "max_gap_aa": str(max_gap),
    }


def stitch_group_protein_coordinate_flank_order_status(
    group: list[tuple[int, dict[str, str], str, str, str]],
    *,
    protein_coordinate_flank_order_slack_aa: int = 0,
) -> tuple[bool, dict[str, str]]:
    left_intervals: list[tuple[int, int, str]] = []
    right_intervals: list[tuple[int, int, str]] = []
    for _index, row, _sequence, left, right in group:
        if not (left or right):
            continue
        start = parse_int_optional(row.get("top_subject_start", ""))
        end = parse_int_optional(row.get("top_subject_end", ""))
        if start is None or end is None or start < 1 or end < 1:
            return False, {
                "left_intervals": format_protein_intervals(left_intervals),
                "right_intervals": format_protein_intervals(right_intervals),
            }
        if not parse_bool(row.get("top_subject_monotonic", "true")):
            return False, {
                "left_intervals": format_protein_intervals(left_intervals),
                "right_intervals": format_protein_intervals(right_intervals),
            }
        interval = (min(start, end), max(start, end), row.get("record_id", ""))
        if left:
            left_intervals.append(interval)
        if right:
            right_intervals.append(interval)
    left_intervals.sort()
    right_intervals.sort()
    slack = max(0, protein_coordinate_flank_order_slack_aa)
    ordered = bool(left_intervals) and bool(right_intervals) and all(
        left_end <= right_end + slack
        for _left_start, left_end, _left_record_id in left_intervals
        for _right_start, right_end, _right_record_id in right_intervals
    )
    return ordered, {
        "left_intervals": format_protein_intervals(left_intervals),
        "right_intervals": format_protein_intervals(right_intervals),
    }


def stitch_group_protein_frame_status(
    group: list[tuple[int, dict[str, str], str, str, str]],
) -> tuple[bool, dict[str, str]]:
    frame_entries: list[tuple[str, str, str]] = []
    all_consistent = True
    for _index, row, _sequence, left, right in group:
        if not (left or right):
            continue
        record_id = row.get("record_id", "")
        frame_value = row.get("top_frame", "").strip()
        frame = parse_int_optional(frame_value)
        frame_consistent = parse_bool(row.get("top_frame_consistent", ""))
        frame_entries.append(
            (
                record_id,
                frame_value,
                str(frame_consistent).lower(),
            )
        )
        if frame is None or frame == 0 or not frame_consistent:
            all_consistent = False
    return bool(frame_entries) and all_consistent, {
        "frames": format_protein_frames(frame_entries),
    }


def format_protein_frames(frame_entries: list[tuple[str, str, str]]) -> str:
    return ",".join(
        f"{record_id}:{frame}:{consistent}"
        if record_id
        else f"{frame}:{consistent}"
        for record_id, frame, consistent in frame_entries
    )


def format_protein_intervals(intervals: list[tuple[int, int, str]]) -> str:
    return ",".join(
        f"{record_id}:{start}-{end}" if record_id else f"{start}-{end}"
        for start, end, record_id in intervals
    )


def effective_stitch_flank_policy(
    flank_policy: str,
    flank_entries: list[tuple[dict[str, str], str]],
    *,
    side: str,
    window_min_bases: int = 0,
    window_max_bases: int = 0,
) -> str:
    if flank_policy in {"longest", "shortest"}:
        return flank_policy
    if flank_policy not in {"shortest-if-window", "shortest-if-terminal-window"}:
        raise SystemExit(f"unsupported stitch {side}-flank policy: {flank_policy}")
    if not flank_entries:
        return "longest"
    if (
        flank_policy == "shortest-if-terminal-window"
        and not flank_entries_have_matching_terminal_proxy(flank_entries, side)
    ):
        return "longest"
    min_flank = min(len(flank) for _row, flank in flank_entries)
    max_flank = max(len(flank) for _row, flank in flank_entries)
    if window_min_bases > 0 and min_flank < window_min_bases:
        return "longest"
    if window_max_bases > 0 and max_flank > window_max_bases:
        return "longest"
    return "shortest"


def flank_entries_have_matching_terminal_proxy(
    flank_entries: list[tuple[dict[str, str], str]],
    side: str,
) -> bool:
    if side == "left":
        expected_side = "prefix"
        proxy_field = "read_terminal_prefix_trimmed_extension_bases"
    elif side == "right":
        expected_side = "suffix"
        proxy_field = "read_terminal_suffix_trimmed_extension_bases"
    else:
        raise SystemExit(f"unsupported stitch flank side: {side}")
    for row, flank in flank_entries:
        if row.get("read_terminal_side", "") != expected_side:
            return False
        terminal_extension = parse_int_optional(row.get(proxy_field, ""))
        if terminal_extension is None or terminal_extension != len(flank):
            return False
    return True


def renumber_selected_records(selected: list[dict[str, str]]) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for index, row in enumerate(selected, start=1):
        copy = dict(row)
        copy["output_id"] = f"swissprot_candidate_replay_{index}"
        out.append(copy)
    return out


def drop_unstitched_selected_records(
    selected: list[dict[str, str]],
    *,
    drop: bool,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    if not drop:
        return selected, {
            "dropped_unstitched_selected_records": "0",
            "dropped_unstitched_selected_bases": "0",
        }
    retained: list[dict[str, str]] = []
    dropped_bases = 0
    for row in selected:
        if row.get("record_id", "").startswith("stitch_"):
            retained.append(row)
        else:
            dropped_bases += len(row.get("sequence", ""))
    return retained, {
        "dropped_unstitched_selected_records": str(len(selected) - len(retained)),
        "dropped_unstitched_selected_bases": str(dropped_bases),
    }


def retain_base_records(
    base_records: list[tuple[str, str]],
    selected: list[dict[str, str]],
    *,
    drop_contained: bool,
) -> tuple[list[tuple[str, str]], dict[str, str]]:
    retained: list[tuple[str, str]] = []
    dropped_records = 0
    dropped_bases = 0
    selected_sequences = [row.get("sequence", "") for row in selected]
    for header, sequence in base_records:
        drop = False
        if drop_contained and sequence:
            drop = any(
                sequence in selected_sequence
                for selected_sequence in selected_sequences
            )
        if drop:
            dropped_records += 1
            dropped_bases += len(sequence)
            continue
        retained.append((header, sequence))
    return retained, {
        "retained_base_records": str(len(retained)),
        "retained_base_bases": str(sum(len(sequence) for _header, sequence in retained)),
        "dropped_base_contained_records": str(dropped_records),
        "dropped_base_contained_bases": str(dropped_bases),
    }


def empty_summary() -> dict[str, str]:
    return {field: "0" for field in SUMMARY_FIELDS}


def preferred_recommendation_row(
    path: Path,
    *,
    required_labels: set[str] | None = None,
) -> dict[str, str] | None:
    rows = read_tsv(path)
    if required_labels:
        rows = [row for row in rows if row.get("label", "") in required_labels]
    if not rows:
        return None
    for row in rows:
        if parse_bool(row.get("recommended", "")):
            return row
    return rows[0]


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_candidate_fastas(specs: list[str]) -> dict[str, dict[str, tuple[str, str]]]:
    out: dict[str, dict[str, tuple[str, str]]] = {}
    for spec in specs:
        if "=" not in spec:
            raise SystemExit(f"--candidate-fasta must use LABEL=PATH, got {spec}")
        label, raw_path = spec.split("=", 1)
        if not label or not raw_path:
            raise SystemExit(f"--candidate-fasta must use non-empty LABEL=PATH, got {spec}")
        out[label] = {
            header.split()[0]: (header, sequence)
            for header, sequence in read_fasta(Path(raw_path))
        }
    return out


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    if not path.exists():
        return records
    header = ""
    parts: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header:
                    records.append((header, "".join(parts)))
                header = line[1:].strip()
                parts = []
            else:
                parts.append(line.strip())
    if header:
        records.append((header, "".join(parts)))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n")
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def compare_value(value: float, direction: str, threshold: float) -> bool:
    if direction == ">=":
        return value >= threshold
    if direction == "<=":
        return value <= threshold
    if direction == ">":
        return value > threshold
    if direction == "<":
        return value < threshold
    if direction in {"=", "=="}:
        return value == threshold
    raise SystemExit(f"unsupported recommendation direction: {direction}")


def parse_float(value: str) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def parse_int_optional(value: str) -> int | None:
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def parse_bool(value: str) -> bool:
    return value.strip().lower() in {"1", "true", "yes", "y"}


def format_float(value: float) -> str:
    return f"{value:.6f}"


def sanitize_header_value(value: str) -> str:
    return re.sub(r"\s+", "_", value or "na")


def fasta_record_id(header: str) -> str:
    return sanitize_header_value(header.split()[0] if header else "base")


def append_filter_note(expression: str, note: str) -> str:
    if not expression:
        return note
    return f"{expression};{note}"


if __name__ == "__main__":
    raise SystemExit(main())
