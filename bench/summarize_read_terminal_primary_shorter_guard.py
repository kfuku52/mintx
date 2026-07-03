#!/usr/bin/env python3
"""Aggregate primary-shorter read-terminal replay probes into a promotion guard."""

from __future__ import annotations

import argparse
import csv
import math
import shlex
from pathlib import Path


BASE_PREFIX = "read_terminal_support_rejected_replay"
DELTA_PREFIX = f"{BASE_PREFIX}_delta_"
SUMMARY_FILTER_GROUP_NEXT_STAGE = "read_terminal_support_rejected_replay_recommendations"

PLAN_GATE_FIELDS = [
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
]

HANDOFF_FIELDS = [
    "summary_filter_group_next_stage",
    "next_strict_delta_filter_args",
    "next_replay_strict_delta_out",
    "next_replay_panel_args",
]

DEFAULT_REQUIRED_EVAL_SUM_DELTA = (
    "kmer_recall>=0;"
    "mean_transcript_coverage>=0;"
    "uncontained_contigs<=0"
)
DEFAULT_REQUIRED_REPORT_SUM = (
    f"{BASE_PREFIX}_selected_rows>=1;"
    f"{BASE_PREFIX}_added_bases>=1"
)
DEFAULT_REQUIRED_SUMMARY_SUM_DELTA = (
    f"{DELTA_PREFIX}kmer_improved_transcripts>=1;"
    f"{DELTA_PREFIX}kmer_worsened_transcripts<=0;"
    f"{DELTA_PREFIX}interval_worsened_transcripts<=0;"
    f"{DELTA_PREFIX}terminal_gap_worsened_transcripts<=0;"
    f"{DELTA_PREFIX}interval_50_delta>=0;"
    f"{DELTA_PREFIX}full_interval_delta>=0"
)


FIELDS = [
    "variant",
    "recommended",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "runs",
    "run_dirs",
    "surface_profiles",
    "compare_variant",
    "compare_variant_arg",
    "compare_arg",
    "panel_arg",
    "required_report_sum",
    *PLAN_GATE_FIELDS,
    *HANDOFF_FIELDS,
    "candidate_rows_sum",
    "eligible_rows_sum",
    "selected_rows_sum",
    "selected_added_bases_sum",
    "primary_shorter_rows_sum",
    "trimmed_minus_added_bases_sum",
    "source_bridge_support_sum_min",
    "source_bridge_support_sum_median",
    "source_min_bridge_support_min",
    "source_mean_cov_min",
    "trimmed_extension_bases_max",
    "component_introduced_novel_kmers_max",
    "kmer_precision_min",
    "uncontained_contigs_max",
    "uncontained_novel_kmer_contigs_max",
    "changed_transcripts_sum",
    "interval_improved_transcripts_sum",
    "interval_worsened_transcripts_sum",
    "kmer_improved_transcripts_sum",
    "kmer_worsened_transcripts_sum",
    "terminal_gap_improved_transcripts_sum",
    "terminal_gap_worsened_transcripts_sum",
    "target_interval_improved_transcripts_sum",
    "target_interval_worsened_transcripts_sum",
    "target_terminal_gap_improved_transcripts_sum",
    "target_terminal_gap_worsened_transcripts_sum",
    "full_interval_delta_sum",
    "interval_75_delta_sum",
    "interval_50_delta_sum",
    "terminal_gap_delta_sum",
    "completion_uncovered_bases_delta_sum",
    "target_uncovered_delta_sum",
]


SUMMARY_CANDIDATES = ["replay.summary.tsv", "replay_summary.tsv"]
SELECTED_CANDIDATES = ["replay.selected.tsv", "replay_selected.tsv"]
EVAL_CANDIDATES = ["replay.eval.tsv", "replay_eval.tsv"]
DELTA_CANDIDATES = ["replay.delta_summary.tsv", "replay_delta_summary.tsv"]
DELTA_RECORDS_CANDIDATES = ["replay.delta_records.tsv", "replay_delta_records.tsv"]

TARGET_RECORD_FIELDS = [
    "variant",
    "recommended",
    "recommendation_status",
    "recommendation_reason",
    "compare_variant",
    "compare_arg",
    "run_dir",
    "run_label",
    "target_action",
    "next_stage_hint",
    "transcript",
    "gene_id",
    "copy_group",
    "length",
    "status_before",
    "status_after",
    "completion_bucket_before",
    "completion_bucket_after",
    "primary_completion_action_before",
    "primary_completion_action_after",
    "missing_side_before",
    "missing_side_after",
    "target_partial",
    "target_resolved",
    "interval_coverage_delta",
    "kmer_coverage_delta",
    "terminal_gap_delta",
    "largest_gap_delta",
    "full_interval_before",
    "full_interval_after",
    "full_kmer_before",
    "full_kmer_after",
    "covered_intervals_before",
    "covered_intervals_after",
    "hits_before",
    "hits_after",
]

TARGET_SUMMARY_FIELDS = [
    "gene_id",
    "recommended",
    "recommendation_rank",
    "recommended_next_stage",
    "priority_score",
    "transcripts",
    "safe_partial_extend_targets",
    "safe_partial_kmer_targets",
    "safe_secondary_kmer_signals",
    "rejected_regression_targets",
    "rejected_nonpromoted_signals",
    "bridge_stitch_after_terminal_extend_targets",
    "terminal_extend_then_recheck_stitch_targets",
    "collect_more_sequence_evidence_targets",
    "safe_interval_delta_sum",
    "safe_kmer_delta_sum",
    "safe_terminal_gap_delta_sum",
    "regression_interval_loss_sum",
    "regression_terminal_gap_increase_sum",
    "variants",
    "target_actions",
    "next_stage_hints",
    "top_transcript",
]

EXPERIMENT_WORKLIST_FIELDS = [
    "gene_id",
    "recommendation_rank",
    "experiment_stage",
    "top_transcript",
    "safe_transcripts",
    "regression_review_transcripts",
    "calibration_transcripts",
    "recommended_compare_variant",
    "recommended_compare_arg",
    "target_actions",
    "next_stage_hints",
    "safe_partial_extend_targets",
    "safe_partial_kmer_targets",
    "rejected_regression_targets",
    "priority_score",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--variant",
        action="append",
        required=True,
        help="variant run directory, or LABEL=DIR. Repeated labels aggregate runs.",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--recommendation-out",
        type=Path,
        help="optional TSV containing only recommended=true rows",
    )
    parser.add_argument(
        "--variant-plan-out",
        type=Path,
        help="optional TSV containing recommended rows with compare_arg fields",
    )
    parser.add_argument(
        "--target-records-out",
        type=Path,
        help=(
            "optional TSV of per-transcript delta records annotated with guard "
            "recommendation state and next-stage hints"
        ),
    )
    parser.add_argument(
        "--target-summary-out",
        type=Path,
        help="optional gene-level summary of --target-records-out worklist rows",
    )
    parser.add_argument(
        "--experiment-worklist-out",
        type=Path,
        help="optional top-ranked gene/transcript experiment worklist TSV",
    )
    parser.add_argument(
        "--experiment-worklist-top-n",
        type=int,
        default=1,
        help="number of target-summary genes to emit into --experiment-worklist-out",
    )
    parser.add_argument("--min-runs", type=int, default=1)
    parser.add_argument("--min-selected-rows", type=int, default=1)
    parser.add_argument("--min-selected-added-bases", type=int, default=1)
    parser.add_argument("--min-primary-shorter-rows", type=int, default=1)
    parser.add_argument("--min-selected-source-bridge-support-sum", type=float, default=0.0)
    parser.add_argument("--min-kmer-precision", type=float, default=1.0)
    parser.add_argument("--max-uncontained-contigs", type=float, default=0.0)
    parser.add_argument("--max-uncontained-novel-kmer-contigs", type=float, default=0.0)
    parser.add_argument("--min-interval-improved-transcripts", type=int, default=1)
    parser.add_argument("--max-interval-worsened-transcripts", type=int, default=0)
    parser.add_argument("--min-kmer-improved-transcripts", type=int, default=1)
    parser.add_argument("--max-kmer-worsened-transcripts", type=int, default=0)
    parser.add_argument("--min-terminal-gap-improved-transcripts", type=int, default=1)
    parser.add_argument("--max-terminal-gap-worsened-transcripts", type=int, default=0)
    parser.add_argument("--min-full-interval-delta", type=float, default=0.0)
    parser.add_argument("--min-interval-50-delta", type=float, default=0.0)
    parser.add_argument("--max-completion-uncovered-bases-delta", type=float, default=0.0)
    parser.add_argument(
        "--required-eval-sum-delta",
        action="append",
        default=[],
        help="extra required_eval_sum_delta value for emitted plan rows",
    )
    parser.add_argument(
        "--candidate-delta-gate",
        action="append",
        default=[],
        help="extra candidate_delta_gate value for emitted plan rows",
    )
    parser.add_argument(
        "--required-summary-sum-delta",
        action="append",
        default=[],
        help="extra required_summary_sum_delta value for emitted plan rows",
    )
    args = parser.parse_args()

    grouped: dict[str, list[Path]] = {}
    for spec in args.variant:
        label, path = parse_variant_spec(spec)
        grouped.setdefault(label, []).append(path)

    rows = [build_group_row(label, paths, args) for label, paths in sorted(grouped.items())]
    rank_rows(rows)
    add_handoff_fields(rows, args)
    rows.sort(key=output_sort_key)
    write_tsv(args.out, rows, FIELDS)
    recommended_rows = [row for row in rows if row["recommended"] == "true"]
    if args.recommendation_out:
        write_tsv(args.recommendation_out, recommended_rows, FIELDS)
    if args.variant_plan_out:
        write_tsv(args.variant_plan_out, recommended_rows, FIELDS)
    needs_targets = bool(
        args.target_records_out
        or args.target_summary_out
        or args.experiment_worklist_out
    )
    target_rows = target_record_rows(rows) if needs_targets else []
    summary_rows = (
        target_summary_rows(target_rows)
        if args.target_summary_out or args.experiment_worklist_out
        else []
    )
    if args.target_records_out:
        write_tsv(args.target_records_out, target_rows, TARGET_RECORD_FIELDS)
    if args.target_summary_out:
        write_tsv(args.target_summary_out, summary_rows, TARGET_SUMMARY_FIELDS)
    if args.experiment_worklist_out:
        write_tsv(
            args.experiment_worklist_out,
            experiment_worklist_rows(
                target_rows,
                summary_rows,
                args.experiment_worklist_top_n,
            ),
            EXPERIMENT_WORKLIST_FIELDS,
        )
    return 0


def parse_variant_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw = spec.split("=", 1)
        if label and raw:
            return label, Path(raw)
    path = Path(spec)
    return path.name, path


def build_group_row(label: str, paths: list[Path], args: argparse.Namespace) -> dict[str, str]:
    runs = [read_run(path) for path in paths]
    selected_rows = [row for run in runs for row in run["selected"]]
    surface_profiles = sorted(
        {
            run["summary"].get("surface_profile", "")
            for run in runs
            if run["summary"].get("surface_profile", "")
        }
    )
    source_bridge_values = numeric_values(selected_rows, "source_bridge_support_sum")
    source_min_bridge_values = numeric_values(selected_rows, "source_min_bridge_support")
    source_cov_values = numeric_values(selected_rows, "source_mean_cov")
    trimmed_extension_values = numeric_values(selected_rows, "trimmed_extension_bases")
    component_novel_values = numeric_values(
        selected_rows,
        "component_introduced_novel_kmers",
    )
    compare_arg = build_compare_arg(surface_profiles, runs)
    compare_variant = build_compare_variant(label, surface_profiles)
    row = {
        "variant": label,
        "recommended": "false",
        "recommendation_rank": "",
        "recommendation_status": "",
        "recommendation_reason": "",
        "recommendation_score": "",
        "runs": str(len(runs)),
        "run_dirs": ";".join(str(run["path"]) for run in runs),
        "surface_profiles": ",".join(surface_profiles),
        "compare_variant": compare_variant,
        "compare_variant_arg": compare_variant_arg(compare_variant, compare_arg),
        "compare_arg": compare_arg,
        "panel_arg": compare_arg,
        "required_report_sum": DEFAULT_REQUIRED_REPORT_SUM,
        "required_eval_sum_delta": combined_required_values(
            args.required_eval_sum_delta,
            [DEFAULT_REQUIRED_EVAL_SUM_DELTA],
        ),
        "candidate_delta_gate": combined_required_values(
            args.candidate_delta_gate,
            [DEFAULT_REQUIRED_SUMMARY_SUM_DELTA],
        ),
        "required_summary_sum_delta": combined_required_values(
            args.required_summary_sum_delta,
            args.candidate_delta_gate,
            [DEFAULT_REQUIRED_SUMMARY_SUM_DELTA],
        ),
        "summary_filter_group_next_stage": SUMMARY_FILTER_GROUP_NEXT_STAGE,
        "next_strict_delta_filter_args": "",
        "next_replay_strict_delta_out": "",
        "next_replay_panel_args": "",
        "candidate_rows_sum": format_int(sum_run_int(runs, "summary", "candidate_rows")),
        "eligible_rows_sum": format_int(sum_run_int(runs, "summary", "eligible_rows")),
        "selected_rows_sum": format_int(sum_run_int(runs, "summary", "selected_rows")),
        "selected_added_bases_sum": format_int(sum_run_int(runs, "summary", "added_bases")),
        "primary_shorter_rows_sum": format_int(
            sum_run_int(runs, "summary", "selected_shorter_sequence_added_bases_rows")
        ),
        "trimmed_minus_added_bases_sum": format_int(
            sum_run_int(runs, "summary", "selected_trimmed_minus_added_bases_sum")
        ),
        "source_bridge_support_sum_min": format_optional_float(min_optional(source_bridge_values)),
        "source_bridge_support_sum_median": format_optional_float(
            median_optional(source_bridge_values)
        ),
        "source_min_bridge_support_min": format_optional_float(
            min_optional(source_min_bridge_values)
        ),
        "source_mean_cov_min": format_optional_float(min_optional(source_cov_values)),
        "trimmed_extension_bases_max": format_optional_float(
            max_optional(trimmed_extension_values)
        ),
        "component_introduced_novel_kmers_max": format_optional_float(
            max_optional(component_novel_values)
        ),
        "kmer_precision_min": format_optional_float(
            min_optional(run_metric_values(runs, "kmer_precision"))
        ),
        "uncontained_contigs_max": format_optional_float(
            max_optional(run_metric_values(runs, "uncontained_contigs"))
        ),
        "uncontained_novel_kmer_contigs_max": format_optional_float(
            max_optional(run_metric_values(runs, "uncontained_novel_kmer_contigs"))
        ),
        "changed_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "changed_transcripts")
        ),
        "interval_improved_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "interval_improved_transcripts")
        ),
        "interval_worsened_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "interval_worsened_transcripts")
        ),
        "kmer_improved_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "kmer_improved_transcripts")
        ),
        "kmer_worsened_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "kmer_worsened_transcripts")
        ),
        "terminal_gap_improved_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "terminal_gap_improved_transcripts")
        ),
        "terminal_gap_worsened_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "terminal_gap_worsened_transcripts")
        ),
        "target_interval_improved_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "target_interval_improved_transcripts")
        ),
        "target_interval_worsened_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "target_interval_worsened_transcripts")
        ),
        "target_terminal_gap_improved_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "target_terminal_gap_improved_transcripts")
        ),
        "target_terminal_gap_worsened_transcripts_sum": format_int(
            sum_run_int(runs, "delta", "target_terminal_gap_worsened_transcripts")
        ),
        "full_interval_delta_sum": format_float(
            sum_run_float(runs, "delta", "full_interval_delta")
        ),
        "interval_75_delta_sum": format_float(
            sum_run_float(runs, "delta", "interval_75_delta")
        ),
        "interval_50_delta_sum": format_float(
            sum_run_float(runs, "delta", "interval_50_delta")
        ),
        "terminal_gap_delta_sum": format_float(
            sum_run_float(runs, "delta", "terminal_gap_delta_sum")
        ),
        "completion_uncovered_bases_delta_sum": format_float(
            sum_run_float(runs, "delta", "completion_uncovered_bases_delta")
        ),
        "target_uncovered_delta_sum": format_float(
            sum_run_float(runs, "delta", "target_uncovered_delta_sum")
        ),
    }
    row["recommendation_status"], row["recommendation_reason"] = recommendation_state(
        row,
        args,
    )
    row["recommendation_score"] = format_float(recommendation_score(row))
    return row


def read_run(path: Path) -> dict[str, object]:
    summary_path = find_existing(path, SUMMARY_CANDIDATES)
    selected_path = find_existing(path, SELECTED_CANDIDATES)
    eval_path = find_existing(path, EVAL_CANDIDATES)
    delta_path = find_existing(path, DELTA_CANDIDATES)
    return {
        "path": path,
        "summary": first_row(summary_path),
        "selected": read_tsv(selected_path),
        "eval": read_metric_tsv(eval_path),
        "delta": first_row(delta_path),
    }


def target_record_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for row in rows:
        for run_dir in split_paths(row.get("run_dirs", "")):
            delta_records_path = find_optional_existing(run_dir, DELTA_RECORDS_CANDIDATES)
            if delta_records_path is None:
                continue
            for delta in read_tsv(delta_records_path):
                out.append(build_target_record_row(row, run_dir, delta))
    out.sort(key=target_record_sort_key)
    return out


def target_summary_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    groups: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        gene_id = row.get("gene_id", "") or row.get("copy_group", "") or row.get("transcript", "")
        if not gene_id:
            continue
        groups.setdefault(gene_id, []).append(row)
    summaries = [target_summary_row(gene_id, group_rows) for gene_id, group_rows in groups.items()]
    summaries.sort(key=target_summary_sort_key)
    for rank, row in enumerate(summaries, start=1):
        row["recommendation_rank"] = str(rank)
        row["recommended"] = "true" if rank == 1 else "false"
    return summaries


def experiment_worklist_rows(
    target_rows: list[dict[str, str]],
    summary_rows: list[dict[str, str]],
    top_n: int,
) -> list[dict[str, str]]:
    rows_by_gene: dict[str, list[dict[str, str]]] = {}
    for row in target_rows:
        gene_id = row.get("gene_id", "")
        if not gene_id:
            continue
        rows_by_gene.setdefault(gene_id, []).append(row)
    out: list[dict[str, str]] = []
    for summary in summary_rows[: max(0, top_n)]:
        gene_id = summary.get("gene_id", "")
        gene_rows = rows_by_gene.get(gene_id, [])
        safe_rows = [row for row in gene_rows if row.get("recommended") == "true"]
        regression_rows = [
            row
            for row in gene_rows
            if row.get("target_action") == "rejected_regression_review"
        ]
        calibration_rows = [
            row
            for row in gene_rows
            if row.get("target_action") == "rejected_nonpromoted_signal"
        ]
        top_safe = first_sorted_target(safe_rows)
        out.append(
            {
                "gene_id": gene_id,
                "recommendation_rank": summary.get("recommendation_rank", ""),
                "experiment_stage": summary.get("recommended_next_stage", ""),
                "top_transcript": summary.get("top_transcript", ""),
                "safe_transcripts": transcript_list(safe_rows),
                "regression_review_transcripts": transcript_list(regression_rows),
                "calibration_transcripts": transcript_list(calibration_rows),
                "recommended_compare_variant": top_safe.get("compare_variant", ""),
                "recommended_compare_arg": top_safe.get("compare_arg", ""),
                "target_actions": summary.get("target_actions", ""),
                "next_stage_hints": summary.get("next_stage_hints", ""),
                "safe_partial_extend_targets": summary.get(
                    "safe_partial_extend_targets",
                    "0",
                ),
                "safe_partial_kmer_targets": summary.get("safe_partial_kmer_targets", "0"),
                "rejected_regression_targets": summary.get(
                    "rejected_regression_targets",
                    "0",
                ),
                "priority_score": summary.get("priority_score", ""),
            }
        )
    return out


def first_sorted_target(rows: list[dict[str, str]]) -> dict[str, str]:
    if not rows:
        return {}
    return sorted(rows, key=target_record_sort_key)[0]


def transcript_list(rows: list[dict[str, str]]) -> str:
    return ";".join(sorted({row.get("transcript", "") for row in rows if row.get("transcript", "")}))


def target_summary_row(gene_id: str, rows: list[dict[str, str]]) -> dict[str, str]:
    action_counts = count_by(rows, "target_action")
    hint_counts = count_by(rows, "next_stage_hint")
    safe_rows = [row for row in rows if row.get("recommended") == "true"]
    regression_rows = [
        row for row in rows if row.get("target_action") == "rejected_regression_review"
    ]
    score = target_priority_score(action_counts, hint_counts, safe_rows, regression_rows)
    return {
        "gene_id": gene_id,
        "recommended": "false",
        "recommendation_rank": "",
        "recommended_next_stage": recommended_next_stage(hint_counts),
        "priority_score": format_float(score),
        "transcripts": ";".join(sorted({row.get("transcript", "") for row in rows if row.get("transcript", "")})),
        "safe_partial_extend_targets": format_int(action_counts.get("safe_partial_extend_target", 0)),
        "safe_partial_kmer_targets": format_int(action_counts.get("safe_partial_kmer_target", 0)),
        "safe_secondary_kmer_signals": format_int(action_counts.get("safe_secondary_kmer_signal", 0)),
        "rejected_regression_targets": format_int(action_counts.get("rejected_regression_review", 0)),
        "rejected_nonpromoted_signals": format_int(action_counts.get("rejected_nonpromoted_signal", 0)),
        "bridge_stitch_after_terminal_extend_targets": format_int(
            hint_counts.get("bridge_stitch_after_terminal_extend", 0)
        ),
        "terminal_extend_then_recheck_stitch_targets": format_int(
            hint_counts.get("terminal_extend_then_recheck_stitch", 0)
        ),
        "collect_more_sequence_evidence_targets": format_int(
            hint_counts.get("collect_more_sequence_evidence", 0)
        ),
        "safe_interval_delta_sum": format_float(
            sum(parse_float(row.get("interval_coverage_delta")) for row in safe_rows)
        ),
        "safe_kmer_delta_sum": format_float(
            sum(parse_float(row.get("kmer_coverage_delta")) for row in safe_rows)
        ),
        "safe_terminal_gap_delta_sum": format_float(
            sum(parse_float(row.get("terminal_gap_delta")) for row in safe_rows)
        ),
        "regression_interval_loss_sum": format_float(
            sum(
                min(0.0, parse_float(row.get("interval_coverage_delta")))
                for row in regression_rows
            )
        ),
        "regression_terminal_gap_increase_sum": format_float(
            sum(
                max(0.0, parse_float(row.get("terminal_gap_delta")))
                for row in regression_rows
            )
        ),
        "variants": ";".join(sorted({row.get("variant", "") for row in rows if row.get("variant", "")})),
        "target_actions": format_counts(action_counts),
        "next_stage_hints": format_counts(hint_counts),
        "top_transcript": top_target_transcript(rows),
    }


def target_priority_score(
    action_counts: dict[str, int],
    hint_counts: dict[str, int],
    safe_rows: list[dict[str, str]],
    regression_rows: list[dict[str, str]],
) -> float:
    safe_terminal_gap_gain = -sum(
        min(0.0, parse_float(row.get("terminal_gap_delta"))) for row in safe_rows
    )
    regression_signal = -sum(
        min(0.0, parse_float(row.get("interval_coverage_delta")))
        for row in regression_rows
    )
    return (
        100.0 * hint_counts.get("bridge_stitch_after_terminal_extend", 0)
        + 50.0 * action_counts.get("safe_partial_extend_target", 0)
        + 20.0 * action_counts.get("safe_partial_kmer_target", 0)
        + 5.0 * action_counts.get("safe_secondary_kmer_signal", 0)
        + 10.0 * action_counts.get("rejected_regression_review", 0)
        + safe_terminal_gap_gain
        + 10.0 * regression_signal
    )


def recommended_next_stage(hint_counts: dict[str, int]) -> str:
    if hint_counts.get("bridge_stitch_after_terminal_extend", 0):
        return "bridge_stitch_after_terminal_extend"
    if hint_counts.get("terminal_extend_then_recheck_stitch", 0):
        return "terminal_extend_then_recheck_stitch"
    if hint_counts.get("collect_more_sequence_evidence", 0):
        return "collect_more_sequence_evidence"
    if hint_counts.get("bridge_or_stitch_guard_before_lowering_threshold", 0):
        return "bridge_or_stitch_guard_before_lowering_threshold"
    return "inspect_partial_completion"


def top_target_transcript(rows: list[dict[str, str]]) -> str:
    ordered = sorted(rows, key=target_record_sort_key)
    return ordered[0].get("transcript", "") if ordered else ""


def count_by(rows: list[dict[str, str]], key: str) -> dict[str, int]:
    counts: dict[str, int] = {}
    for row in rows:
        value = row.get(key, "")
        if not value:
            continue
        counts[value] = counts.get(value, 0) + 1
    return counts


def format_counts(counts: dict[str, int]) -> str:
    return ";".join(f"{key}={counts[key]}" for key in sorted(counts))


def target_summary_sort_key(row: dict[str, str]) -> tuple[float, str]:
    return (-parse_float(row.get("priority_score")), row.get("gene_id", ""))


def build_target_record_row(
    guard_row: dict[str, str],
    run_dir: Path,
    delta: dict[str, str],
) -> dict[str, str]:
    action = target_action(guard_row, delta)
    return {
        "variant": guard_row.get("variant", ""),
        "recommended": guard_row.get("recommended", ""),
        "recommendation_status": guard_row.get("recommendation_status", ""),
        "recommendation_reason": guard_row.get("recommendation_reason", ""),
        "compare_variant": guard_row.get("compare_variant", ""),
        "compare_arg": guard_row.get("compare_arg", ""),
        "run_dir": str(run_dir),
        "run_label": delta.get("label", ""),
        "target_action": action,
        "next_stage_hint": next_stage_hint(action, delta),
        "transcript": delta.get("transcript", ""),
        "gene_id": delta.get("gene_id", ""),
        "copy_group": delta.get("copy_group", ""),
        "length": delta.get("length", ""),
        "status_before": delta.get("status_before", ""),
        "status_after": delta.get("status_after", ""),
        "completion_bucket_before": delta.get("completion_bucket_before", ""),
        "completion_bucket_after": delta.get("completion_bucket_after", ""),
        "primary_completion_action_before": delta.get(
            "primary_completion_action_before",
            "",
        ),
        "primary_completion_action_after": delta.get("primary_completion_action_after", ""),
        "missing_side_before": delta.get("missing_side_before", ""),
        "missing_side_after": delta.get("missing_side_after", ""),
        "target_partial": delta.get("target_partial", ""),
        "target_resolved": delta.get("target_resolved", ""),
        "interval_coverage_delta": delta.get("interval_coverage_delta", ""),
        "kmer_coverage_delta": delta.get("kmer_coverage_delta", ""),
        "terminal_gap_delta": delta.get("terminal_gap_delta", ""),
        "largest_gap_delta": delta.get("largest_gap_delta", ""),
        "full_interval_before": delta.get("full_interval_before", ""),
        "full_interval_after": delta.get("full_interval_after", ""),
        "full_kmer_before": delta.get("full_kmer_before", ""),
        "full_kmer_after": delta.get("full_kmer_after", ""),
        "covered_intervals_before": delta.get("covered_intervals_before", ""),
        "covered_intervals_after": delta.get("covered_intervals_after", ""),
        "hits_before": delta.get("hits_before", ""),
        "hits_after": delta.get("hits_after", ""),
    }


def target_action(guard_row: dict[str, str], delta: dict[str, str]) -> str:
    interval_delta = parse_float(delta.get("interval_coverage_delta"))
    kmer_delta = parse_float(delta.get("kmer_coverage_delta"))
    terminal_gap_delta = parse_float(delta.get("terminal_gap_delta"))
    largest_gap_delta = parse_float(delta.get("largest_gap_delta"))
    worsened = interval_delta < 0 or terminal_gap_delta > 0 or largest_gap_delta > 0
    if guard_row.get("recommended") != "true":
        if worsened:
            return "rejected_regression_review"
        return "rejected_nonpromoted_signal"
    if delta.get("target_partial", "") == "1" and not worsened:
        if interval_delta > 0 or terminal_gap_delta < 0:
            return "safe_partial_extend_target"
        if kmer_delta > 0:
            return "safe_partial_kmer_target"
    if kmer_delta > 0 and not worsened:
        return "safe_secondary_kmer_signal"
    return "safe_neutral_delta"


def next_stage_hint(action: str, delta: dict[str, str]) -> str:
    if action == "rejected_regression_review":
        return "bridge_or_stitch_guard_before_lowering_threshold"
    if action == "rejected_nonpromoted_signal":
        return "retain_as_calibration_only"
    bucket = delta.get("completion_bucket_before", "")
    primary = delta.get("primary_completion_action_before", "")
    missing_side = delta.get("missing_side_before", "")
    if "stitch" in bucket or "stitch" in primary:
        return "bridge_stitch_after_terminal_extend"
    if missing_side in {"left", "right", "mixed"}:
        return "terminal_extend_then_recheck_stitch"
    if missing_side == "both":
        return "collect_more_sequence_evidence"
    return "inspect_partial_completion"


def split_paths(value: str) -> list[Path]:
    return [Path(part) for part in value.split(";") if part.strip()]


def find_existing(path: Path, names: list[str]) -> Path:
    for name in names:
        candidate = path / name
        if candidate.exists():
            return candidate
    raise FileNotFoundError(f"{path} does not contain any of: {', '.join(names)}")


def find_optional_existing(path: Path, names: list[str]) -> Path | None:
    for name in names:
        candidate = path / name
        if candidate.exists():
            return candidate
    return None


def target_record_sort_key(row: dict[str, str]) -> tuple[int, int, float, str, str]:
    action_rank = {
        "safe_partial_extend_target": 0,
        "safe_partial_kmer_target": 1,
        "safe_secondary_kmer_signal": 2,
        "rejected_regression_review": 3,
        "rejected_nonpromoted_signal": 4,
    }.get(row.get("target_action", ""), 9)
    recommended_rank = 0 if row.get("recommended") == "true" else 1
    return (
        recommended_rank,
        action_rank,
        -abs(parse_float(row.get("interval_coverage_delta"))),
        row.get("variant", ""),
        row.get("transcript", ""),
    )


def rank_rows(rows: list[dict[str, str]]) -> None:
    passing = [row for row in rows if row["recommendation_status"] == "passing_candidate"]
    passing.sort(key=rank_sort_key)
    for rank, row in enumerate(passing, start=1):
        row["recommendation_rank"] = str(rank)
        if rank == 1:
            row["recommended"] = "true"
            row["recommendation_status"] = "recommended"
            row["recommendation_reason"] = "rank_1_primary_shorter_guard"


def add_handoff_fields(rows: list[dict[str, str]], args: argparse.Namespace) -> None:
    strict_delta_out = replay_strict_delta_output(
        args.recommendation_out,
        args.variant_plan_out,
    )
    for row in rows:
        if row.get("recommended") != "true":
            row["next_strict_delta_filter_args"] = ""
            row["next_replay_strict_delta_out"] = ""
            row["next_replay_panel_args"] = ""
            continue
        if args.recommendation_out:
            row["next_strict_delta_filter_args"] = shlex.join(
                [
                    "--summary-filter-groups",
                    str(args.recommendation_out),
                    "--summary-filter-group-next-stage",
                    SUMMARY_FILTER_GROUP_NEXT_STAGE,
                ]
            )
        if strict_delta_out:
            row["next_replay_strict_delta_out"] = strict_delta_out
        row["next_replay_panel_args"] = replay_panel_args(row, args, strict_delta_out)


def replay_strict_delta_output(
    recommendation_out: Path | None,
    variant_plan_out: Path | None,
) -> str:
    if variant_plan_out:
        return f"{variant_plan_out.with_suffix('')}.strict_delta.tsv"
    if recommendation_out:
        return f"{recommendation_out.with_suffix('')}.strict_delta.tsv"
    return ""


def replay_panel_args(
    row: dict[str, str],
    args: argparse.Namespace,
    strict_delta_out: str,
) -> str:
    if not args.recommendation_out or not args.variant_plan_out or not strict_delta_out:
        return ""
    compare_variant = row.get("compare_variant", "")
    if not compare_variant:
        return ""
    return shlex.join(
        [
            "--compare-variant",
            "default",
            "",
            "--compare-variant-plan",
            str(args.variant_plan_out),
            "--variant-delta-new",
            compare_variant,
            "--variant-delta-summary-filter-groups",
            str(args.recommendation_out),
            "--variant-delta-summary-filter-group-next-stage",
            SUMMARY_FILTER_GROUP_NEXT_STAGE,
            "--variant-delta-require-summary-filter-group-candidate-delta-gates",
            "--variant-delta-out",
            strict_delta_out,
        ]
    )


def recommendation_state(
    row: dict[str, str],
    args: argparse.Namespace,
) -> tuple[str, str]:
    reasons: list[str] = []
    add_min_int_reason(reasons, row, "runs", args.min_runs, "runs_below_min")
    add_min_int_reason(
        reasons,
        row,
        "selected_rows_sum",
        args.min_selected_rows,
        "selected_rows_below_min",
    )
    add_min_int_reason(
        reasons,
        row,
        "selected_added_bases_sum",
        args.min_selected_added_bases,
        "selected_added_bases_below_min",
    )
    add_min_int_reason(
        reasons,
        row,
        "primary_shorter_rows_sum",
        args.min_primary_shorter_rows,
        "primary_shorter_rows_below_min",
    )
    add_min_float_reason(
        reasons,
        row,
        "source_bridge_support_sum_min",
        args.min_selected_source_bridge_support_sum,
        "selected_source_bridge_support_sum_below_min",
        require_value=parse_int(row.get("selected_rows_sum")) > 0,
    )
    add_min_float_reason(
        reasons,
        row,
        "kmer_precision_min",
        args.min_kmer_precision,
        "kmer_precision_below_min",
    )
    add_max_float_reason(
        reasons,
        row,
        "uncontained_contigs_max",
        args.max_uncontained_contigs,
        "uncontained_contigs_above_max",
    )
    add_max_float_reason(
        reasons,
        row,
        "uncontained_novel_kmer_contigs_max",
        args.max_uncontained_novel_kmer_contigs,
        "uncontained_novel_kmer_contigs_above_max",
    )
    add_min_int_reason(
        reasons,
        row,
        "interval_improved_transcripts_sum",
        args.min_interval_improved_transcripts,
        "interval_improved_transcripts_below_min",
    )
    add_max_int_reason(
        reasons,
        row,
        "interval_worsened_transcripts_sum",
        args.max_interval_worsened_transcripts,
        "interval_worsened_transcripts_above_max",
    )
    add_min_int_reason(
        reasons,
        row,
        "kmer_improved_transcripts_sum",
        args.min_kmer_improved_transcripts,
        "kmer_improved_transcripts_below_min",
    )
    add_max_int_reason(
        reasons,
        row,
        "kmer_worsened_transcripts_sum",
        args.max_kmer_worsened_transcripts,
        "kmer_worsened_transcripts_above_max",
    )
    add_min_int_reason(
        reasons,
        row,
        "terminal_gap_improved_transcripts_sum",
        args.min_terminal_gap_improved_transcripts,
        "terminal_gap_improved_transcripts_below_min",
    )
    add_max_int_reason(
        reasons,
        row,
        "terminal_gap_worsened_transcripts_sum",
        args.max_terminal_gap_worsened_transcripts,
        "terminal_gap_worsened_transcripts_above_max",
    )
    add_min_float_reason(
        reasons,
        row,
        "full_interval_delta_sum",
        args.min_full_interval_delta,
        "full_interval_delta_below_min",
    )
    add_min_float_reason(
        reasons,
        row,
        "interval_50_delta_sum",
        args.min_interval_50_delta,
        "interval_50_delta_below_min",
    )
    add_max_float_reason(
        reasons,
        row,
        "completion_uncovered_bases_delta_sum",
        args.max_completion_uncovered_bases_delta,
        "completion_uncovered_bases_delta_above_max",
    )
    if reasons:
        return "rejected", ";".join(reasons)
    return "passing_candidate", "passes_primary_shorter_guard"


def add_min_int_reason(
    reasons: list[str],
    row: dict[str, str],
    key: str,
    minimum: int,
    reason: str,
) -> None:
    if parse_int(row.get(key)) < minimum:
        reasons.append(reason)


def add_max_int_reason(
    reasons: list[str],
    row: dict[str, str],
    key: str,
    maximum: int,
    reason: str,
) -> None:
    if parse_int(row.get(key)) > maximum:
        reasons.append(reason)


def add_min_float_reason(
    reasons: list[str],
    row: dict[str, str],
    key: str,
    minimum: float,
    reason: str,
    *,
    require_value: bool = True,
) -> None:
    raw = row.get(key, "")
    if not raw:
        if require_value and minimum > 0:
            reasons.append(reason)
        return
    if parse_float(raw) < minimum:
        reasons.append(reason)


def add_max_float_reason(
    reasons: list[str],
    row: dict[str, str],
    key: str,
    maximum: float,
    reason: str,
) -> None:
    raw = row.get(key, "")
    if raw and parse_float(raw) > maximum:
        reasons.append(reason)


def build_compare_arg(surface_profiles: list[str], runs: list[dict[str, object]]) -> str:
    if len(surface_profiles) != 1:
        return ""
    profile = surface_profiles[0]
    parts = [
        "--mintx-component-read-terminal-support-rejected-replay",
        "auto",
        "--mintx-component-read-terminal-support-rejected-replay-as-assembly",
        "--mintx-component-read-terminal-support-rejected-replay-surface-profile",
        profile,
    ]
    if profile not in {"open_terminal_max5", "open_terminal_bridge12_max30"}:
        append_common_value_arg(
            parts,
            runs,
            "min_source_bridge_support_sum",
            "--mintx-component-read-terminal-support-rejected-replay-min-source-bridge-support-sum",
        )
        append_common_value_arg(
            parts,
            runs,
            "max_trimmed_extension_bases",
            "--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases",
        )
        if common_summary_value(runs, "allow_primary_shorter_sequence_added_bases") == "true":
            parts.append(
                "--mintx-component-read-terminal-support-rejected-replay-allow-primary-shorter-sequence-added-bases"
            )
    return shlex.join(parts)


def append_common_value_arg(
    parts: list[str],
    runs: list[dict[str, object]],
    summary_key: str,
    compare_arg: str,
) -> None:
    value = common_summary_value(runs, summary_key)
    if value and value != "0":
        parts.extend([compare_arg, value])


def common_summary_value(runs: list[dict[str, object]], key: str) -> str:
    values = {run_section(run, "summary").get(key, "") for run in runs}
    values.discard("")
    if len(values) == 1:
        return next(iter(values))
    return ""


def build_compare_variant(label: str, surface_profiles: list[str]) -> str:
    parts = ["rtsr", "primary_shorter", safe_label(label)]
    if len(surface_profiles) == 1:
        parts.extend(["profile", safe_label(surface_profiles[0])])
    return "_".join(part for part in parts if part)


def compare_variant_arg(compare_variant: str, compare_arg: str) -> str:
    if not compare_variant or not compare_arg:
        return ""
    return f"--compare-variant {shlex.quote(compare_variant)} {shlex.quote(compare_arg)}"


def recommendation_score(row: dict[str, str]) -> float:
    return (
        parse_float(row.get("selected_added_bases_sum"))
        + parse_float(row.get("primary_shorter_rows_sum")) * 25.0
        + parse_float(row.get("interval_improved_transcripts_sum")) * 10.0
        + parse_float(row.get("kmer_improved_transcripts_sum"))
        + max(0.0, -parse_float(row.get("terminal_gap_delta_sum"))) * 0.01
    )


def rank_sort_key(row: dict[str, str]) -> tuple[float, float, float, float, str]:
    return (
        -recommendation_score(row),
        -parse_float(row.get("primary_shorter_rows_sum")),
        -parse_float(row.get("selected_added_bases_sum")),
        parse_float(row.get("terminal_gap_delta_sum")),
        row.get("variant", ""),
    )


def output_sort_key(row: dict[str, str]) -> tuple[int, str, str]:
    return (
        0 if row.get("recommended") == "true" else 1,
        row.get("recommendation_rank", "") or "999999",
        row.get("variant", ""),
    )


def combined_required_values(*groups: list[str]) -> str:
    values: list[str] = []
    seen: set[str] = set()
    for group in groups:
        for value in group:
            for part in value.split(";"):
                item = part.strip()
                if not item or item in seen:
                    continue
                seen.add(item)
                values.append(item)
    return ";".join(values)


def sum_run_int(runs: list[dict[str, object]], section: str, key: str) -> int:
    return sum(parse_int(run_section(run, section).get(key)) for run in runs)


def sum_run_float(runs: list[dict[str, object]], section: str, key: str) -> float:
    return sum(parse_float(run_section(run, section).get(key)) for run in runs)


def run_metric_values(runs: list[dict[str, object]], key: str) -> list[float]:
    return [parse_float(run_section(run, "eval").get(key)) for run in runs]


def run_section(run: dict[str, object], section: str) -> dict[str, str]:
    value = run[section]
    assert isinstance(value, dict)
    return value


def numeric_values(rows: list[dict[str, str]], key: str) -> list[float]:
    values: list[float] = []
    for row in rows:
        raw = str(row.get(key, "")).strip()
        if raw:
            values.append(parse_float(raw))
    return values


def min_optional(values: list[float]) -> float | None:
    return min(values) if values else None


def max_optional(values: list[float]) -> float | None:
    return max(values) if values else None


def median_optional(values: list[float]) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    middle = len(ordered) // 2
    if len(ordered) % 2:
        return ordered[middle]
    return (ordered[middle - 1] + ordered[middle]) / 2.0


def read_metric_tsv(path: Path) -> dict[str, str]:
    metrics: dict[str, str] = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            metric = row.get("metric", "")
            if metric:
                metrics[metric] = row.get("value", "")
    return metrics


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def first_row(path: Path) -> dict[str, str]:
    with path.open(newline="") as handle:
        return next(csv.DictReader(handle, delimiter="\t"), {})


def parse_float(text: str | None) -> float:
    raw = str(text or "").strip()
    if not raw:
        return 0.0
    value = float(raw)
    if math.isnan(value):
        return 0.0
    return value


def parse_int(text: str | None) -> int:
    return int(parse_float(text))


def format_int(value: int | float) -> str:
    return str(int(value))


def format_float(value: float) -> str:
    if abs(value - round(value)) < 1e-12:
        return str(int(round(value)))
    return f"{value:.12g}"


def format_optional_float(value: float | None) -> str:
    if value is None:
        return ""
    return format_float(value)


def safe_label(text: str) -> str:
    out = []
    for char in text.lower():
        out.append(char if char.isalnum() else "_")
    return "_".join(part for part in "".join(out).split("_") if part)


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
