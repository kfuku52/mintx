#!/usr/bin/env python3
"""Aggregate support-rejected read-terminal replay summaries across runs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import re
import shlex
import sys
from collections import defaultdict
from pathlib import Path


BASE_PREFIX = "read_terminal_support_rejected_replay"
EVAL_PREFIX = f"{BASE_PREFIX}_eval_"
DELTA_PREFIX = f"{BASE_PREFIX}_delta_"
SUMMARY_FILTER_GROUP_NEXT_STAGE = "read_terminal_support_rejected_replay_recommendations"

PLAN_GATE_FIELDS = [
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
]

HANDOFF_FIELDS = [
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
    f"{DELTA_PREFIX}target_terminal_gap_improved_transcripts>=1;"
    f"{DELTA_PREFIX}target_terminal_gap_worsened_transcripts<=0;"
    f"{DELTA_PREFIX}target_interval_worsened_transcripts<=0"
)

REPLAY_VALUE_COMPARE_ARGS = {
    "--min-boundary-container-records": (
        "--mintx-component-read-terminal-support-rejected-replay-min-boundary-container-records"
    ),
    "--max-trimmed-extension-bases": (
        "--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases"
    ),
    "--surface-profile": (
        "--mintx-component-read-terminal-support-rejected-replay-surface-profile"
    ),
    "--min-selected-sides-per-record": (
        "--mintx-component-read-terminal-support-rejected-replay-min-selected-sides-per-record"
    ),
    "--min-source-bridge-support-sum": (
        "--mintx-component-read-terminal-support-rejected-replay-min-source-bridge-support-sum"
    ),
    "--min-source-mean-cov": (
        "--mintx-component-read-terminal-support-rejected-replay-min-source-mean-cov"
    ),
    "--max-component-introduced-novel-kmers": (
        "--mintx-component-read-terminal-support-rejected-replay-max-component-introduced-novel-kmers"
    ),
    "--min-candidate-contains-same-component-records": (
        "--mintx-component-read-terminal-support-rejected-replay-min-candidate-contains-same-component-records"
    ),
    "--min-candidate-contained-by-same-component-records": (
        "--mintx-component-read-terminal-support-rejected-replay-min-candidate-contained-by-same-component-records"
    ),
    "--min-candidate-max-same-component-shared-fraction": (
        "--mintx-component-read-terminal-support-rejected-replay-min-candidate-max-same-component-shared-fraction"
    ),
    "--min-candidate-terminal-same-component-shared-fraction": (
        "--mintx-component-read-terminal-support-rejected-replay-min-candidate-terminal-same-component-shared-fraction"
    ),
    "--same-component-rescue-min-candidate-max-same-component-shared-fraction": (
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-max-same-component-shared-fraction"
    ),
    "--same-component-rescue-min-candidate-terminal-same-component-shared-fraction": (
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-terminal-same-component-shared-fraction"
    ),
    "--same-component-rescue-min-source-mean-cov": (
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-source-mean-cov"
    ),
    "--same-component-rescue-max-component-introduced-novel-kmers": (
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-max-component-introduced-novel-kmers"
    ),
    "--same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum": (
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum"
    ),
    "--same-component-rescue-max-trimmed-extension-bases": (
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-max-trimmed-extension-bases"
    ),
    "--same-component-rescue-require-candidate-max-same-component-shared-path-relation": (
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-max-same-component-shared-path-relation"
    ),
    "--same-component-rescue-require-candidate-terminal-same-component-shared-path-relation": (
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-terminal-same-component-shared-path-relation"
    ),
}

REPLAY_FLAG_COMPARE_ARGS = {
    "--allow-primary-shorter-sequence-added-bases": (
        "--mintx-component-read-terminal-support-rejected-replay-allow-primary-shorter-sequence-added-bases"
    ),
    "--allow-shorter-sequence-added-bases": (
        "--mintx-component-read-terminal-support-rejected-replay-allow-shorter-sequence-added-bases"
    ),
    "--allow-non-boundary-source": (
        "--mintx-component-read-terminal-support-rejected-replay-allow-non-boundary-source"
    ),
    "--allow-non-exact-boundary": (
        "--mintx-component-read-terminal-support-rejected-replay-allow-non-exact-boundary"
    ),
    "--allow-cross-component-boundary": (
        "--mintx-component-read-terminal-support-rejected-replay-allow-cross-component-boundary"
    ),
    "--same-component-rescue-append-no-source-subsequence": (
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-append-no-source-subsequence"
    ),
    "--resolve-record-idx-by-path": (
        "--mintx-component-read-terminal-support-rejected-replay-resolve-record-idx-by-path"
    ),
    "--copy-source-extension-rows": (
        "--mintx-component-read-terminal-support-rejected-replay-copy-source-extension-rows"
    ),
}

COMPARE_LABEL_FILTER_ARGS = {
    "--mintx-component-read-terminal-support-rejected-replay",
    "--mintx-component-read-terminal-support-rejected-replay-as-assembly",
    "--mintx-component-read-terminal-support-rejected-replay-status",
    "--mintx-component-read-terminal-support-rejected-replay-novelty-status",
    "--mintx-component-read-terminal-support-rejected-replay-side",
    "--mintx-component-read-terminal-support-rejected-replay-surface-profile",
}

PER_RUN_FIELDS = [
    "group",
    "run_key",
    "summary_label",
    "summary_path",
    "summary_row",
    "tool",
    "compare_variant_source",
    "compare_arg",
    "replay_status",
    "replay_eval_status",
    "replay_delta_status",
    "selected_rows",
    "selected_added_bases",
    "patched_records",
    "candidate_rows",
    "eligible_rows",
    "kmer_precision",
    "uncontained_contigs",
    "uncontained_contigs_delta",
    "uncontained_novel_kmer_contigs",
    "kmer_recall",
    "kmer_recall_delta",
    "mean_transcript_coverage",
    "mean_transcript_coverage_delta",
    "full_interval_delta",
    "interval_75_delta",
    "interval_50_delta",
    "changed_transcripts",
    "interval_improved_transcripts",
    "interval_worsened_transcripts",
    "kmer_improved_transcripts",
    "kmer_worsened_transcripts",
    "terminal_gap_improved_transcripts",
    "terminal_gap_worsened_transcripts",
    "terminal_gap_delta_sum",
    "target_transcripts",
    "target_changed_transcripts",
    "target_interval_improved_transcripts",
    "target_interval_worsened_transcripts",
    "target_terminal_gap_improved_transcripts",
    "target_terminal_gap_worsened_transcripts",
    "target_recovered_converted_transcripts",
    "target_completion_bucket_resolved_transcripts",
    "target_terminal_gap_delta_sum",
    "target_uncovered_delta_sum",
    "completion_extend_transcripts_delta",
    "completion_extend_then_stitch_transcripts_delta",
    "completion_stitch_bridge_transcripts_delta",
    "completion_kmer_ordering_transcripts_delta",
    "completion_terminal_gap_bases_delta",
    "completion_uncovered_bases_delta",
    "replay_summary",
    "replay_eval",
    "replay_delta_summary",
]

OUTPUT_FIELDS = [
    "group",
    "recommended",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "compare_variant",
    "compare_variant_arg",
    "summary_filter_args",
    "summary_filter_group_paths",
    "summary_filter_group_next_stage",
    *HANDOFF_FIELDS,
    "compare_arg",
    "panel_arg",
    "required_report_sum",
    *PLAN_GATE_FIELDS,
    "runs",
    "input_rows",
    "source_paths",
    "selected_rows_sum",
    "selected_added_bases_sum",
    "patched_records_sum",
    "candidate_rows_sum",
    "eligible_rows_sum",
    "kmer_precision_min",
    "uncontained_contigs_delta_max",
    "uncontained_novel_kmer_contigs_max",
    "kmer_recall_delta_sum",
    "kmer_recall_delta_mean",
    "mean_transcript_coverage_delta_sum",
    "mean_transcript_coverage_delta_mean",
    "full_interval_delta_sum",
    "interval_75_delta_sum",
    "interval_50_delta_sum",
    "changed_transcripts_sum",
    "interval_improved_transcripts_sum",
    "interval_worsened_transcripts_sum",
    "kmer_improved_transcripts_sum",
    "kmer_worsened_transcripts_sum",
    "terminal_gap_improved_transcripts_sum",
    "terminal_gap_worsened_transcripts_sum",
    "terminal_gap_delta_sum",
    "target_transcripts_sum",
    "target_changed_transcripts_sum",
    "target_interval_improved_transcripts_sum",
    "target_interval_worsened_transcripts_sum",
    "target_terminal_gap_improved_transcripts_sum",
    "target_terminal_gap_worsened_transcripts_sum",
    "target_recovered_converted_transcripts_sum",
    "target_completion_bucket_resolved_transcripts_sum",
    "target_terminal_gap_delta_sum",
    "target_uncovered_delta_sum",
    "completion_extend_transcripts_delta_sum",
    "completion_extend_then_stitch_transcripts_delta_sum",
    "completion_stitch_bridge_transcripts_delta_sum",
    "completion_kmer_ordering_transcripts_delta_sum",
    "completion_terminal_gap_bases_delta_sum",
    "completion_uncovered_bases_delta_sum",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        action="append",
        default=[],
        help="compare/panel summary TSV, or LABEL=PATH; may be repeated",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--per-run-out", type=Path)
    parser.add_argument("--recommendation-out", type=Path)
    parser.add_argument("--variant-plan-out", type=Path)
    parser.add_argument("--tool", default="mintx")
    parser.add_argument(
        "--group-by",
        choices=["all", "summary_label", "columns"],
        default="all",
    )
    parser.add_argument("--group-column", action="append", default=[])
    parser.add_argument("--require-status", default="ok")
    parser.add_argument("--require-eval-status", default="ok")
    parser.add_argument("--require-delta-status", default="ok")
    parser.add_argument("--fail-on-missing", action="store_true")
    parser.add_argument("--require-recommendation", action="store_true")
    parser.add_argument("--min-runs", type=float, default=1.0)
    parser.add_argument("--min-input-rows", type=float, default=1.0)
    parser.add_argument("--min-selected-rows", type=float, default=1.0)
    parser.add_argument("--min-selected-added-bases", type=float, default=1.0)
    parser.add_argument("--min-kmer-precision", type=float, default=1.0)
    parser.add_argument("--max-uncontained-delta", type=float, default=0.0)
    parser.add_argument("--max-uncontained-novel-kmer-contigs", type=float, default=0.0)
    parser.add_argument("--min-kmer-recall-delta", type=float, default=0.0)
    parser.add_argument("--min-mean-transcript-coverage-delta", type=float, default=0.0)
    parser.add_argument("--min-kmer-improved-transcripts", type=float, default=1.0)
    parser.add_argument("--min-interval-improved-transcripts", type=float, default=0.0)
    parser.add_argument("--min-terminal-gap-improved-transcripts", type=float, default=0.0)
    parser.add_argument("--max-kmer-worsened-transcripts", type=float, default=0.0)
    parser.add_argument("--max-interval-worsened-transcripts", type=float, default=0.0)
    parser.add_argument("--max-terminal-gap-worsened-transcripts", type=float, default=0.0)
    parser.add_argument("--min-target-interval-improved-transcripts", type=float, default=0.0)
    parser.add_argument("--min-target-terminal-gap-improved-transcripts", type=float, default=0.0)
    parser.add_argument("--min-target-recovered-converted-transcripts", type=float, default=0.0)
    parser.add_argument("--min-target-completion-bucket-resolved-transcripts", type=float, default=0.0)
    parser.add_argument("--max-target-interval-worsened-transcripts", type=float)
    parser.add_argument("--max-target-terminal-gap-worsened-transcripts", type=float)
    parser.add_argument(
        "--no-variant-plan-as-assembly",
        action="store_true",
        help="omit the replay-as-assembly flag from emitted compare args",
    )
    parser.add_argument(
        "--variant-plan-compare-arg-suffix",
        action="append",
        default=[],
        help=(
            "append extra compare args only to emitted variant-plan rows; "
            "useful for target-gated replay probes that build on the "
            "recommended base replay"
        ),
    )
    parser.add_argument(
        "--required-eval-sum-delta",
        action="append",
        default=[],
        help="required_eval_sum_delta value for emitted recommendation rows",
    )
    parser.add_argument(
        "--candidate-delta-gate",
        action="append",
        default=[],
        help="candidate_delta_gate value for emitted recommendation rows",
    )
    parser.add_argument(
        "--required-summary-sum-delta",
        action="append",
        default=[],
        help="required_summary_sum_delta value for emitted recommendation rows",
    )
    args = parser.parse_args()

    rows, skipped = collect_rows(args)
    if args.per_run_out:
        write_tsv(args.per_run_out, rows, PER_RUN_FIELDS)
    aggregate_rows = aggregate_rows_by_replay(rows, args)
    write_tsv(args.out, aggregate_rows, OUTPUT_FIELDS)

    recommendation_rows = rank_one_recommendations(aggregate_rows, rows, args)
    if args.recommendation_out:
        write_tsv(args.recommendation_out, recommendation_rows, OUTPUT_FIELDS)
    if args.variant_plan_out:
        write_tsv(
            args.variant_plan_out,
            variant_plan_rows(recommendation_rows, args),
            OUTPUT_FIELDS,
        )

    for message in skipped:
        print(message, file=sys.stderr)
    missing = [row for row in recommendation_rows if row.get("recommended") != "true"]
    for row in missing:
        if args.require_recommendation:
            group = row.get("group", "") or "<empty>"
            reason = row.get("recommendation_reason", "") or "no_recommendation"
            print(f"{group}: {reason}", file=sys.stderr)
    if (skipped and args.fail_on_missing) or (missing and args.require_recommendation):
        return 1
    return 0


def collect_rows(args: argparse.Namespace) -> tuple[list[dict[str, str]], list[str]]:
    rows: list[dict[str, str]] = []
    skipped: list[str] = []
    for spec in args.summary:
        label, path = parse_input_spec(spec)
        summary_rows, summary_skipped = rows_from_summary(label, path, args)
        rows.extend(summary_rows)
        skipped.extend(summary_skipped)
    return rows, skipped


def rows_from_summary(
    label: str,
    path: Path,
    args: argparse.Namespace,
) -> tuple[list[dict[str, str]], list[str]]:
    if not path.exists():
        return [], [f"missing summary: {path}"]
    rows: list[dict[str, str]] = []
    skipped: list[str] = []
    for idx, summary_row in enumerate(read_tsv(path), start=1):
        if args.tool and summary_row.get("tool", "") != args.tool:
            continue
        status = summary_row.get(f"{BASE_PREFIX}_status", "")
        eval_status = summary_row.get(f"{BASE_PREFIX}_eval_status", "")
        delta_status = summary_row.get(f"{BASE_PREFIX}_delta_status", "")
        if args.require_status and status != args.require_status:
            skipped.append(f"{path}:{idx}: skipped replay status {status or '<empty>'}")
            continue
        if args.require_eval_status and eval_status != args.require_eval_status:
            skipped.append(
                f"{path}:{idx}: skipped replay eval status {eval_status or '<empty>'}"
            )
            continue
        if args.require_delta_status and delta_status != args.require_delta_status:
            skipped.append(
                f"{path}:{idx}: skipped replay delta status {delta_status or '<empty>'}"
            )
            continue
        rows.append(normalize_summary_row(label, path, idx, summary_row, args))
    return rows, skipped


def normalize_summary_row(
    label: str,
    path: Path,
    idx: int,
    summary_row: dict[str, str],
    args: argparse.Namespace,
) -> dict[str, str]:
    baseline_metrics = baseline_eval_metrics(summary_row, path.parent)
    compare_arg = support_rejected_compare_arg(
        summary_row.get(f"{BASE_PREFIX}_command", ""),
        as_assembly=not args.no_variant_plan_as_assembly,
    )
    group = group_key(label, summary_row, args.group_by, args.group_column)
    uncontained = metric_value(summary_row, baseline_metrics, "uncontained_contigs")
    kmer_recall = metric_value(summary_row, baseline_metrics, "kmer_recall")
    mean_cov = metric_value(summary_row, baseline_metrics, "mean_transcript_coverage")
    row = {
        "group": group,
        "run_key": f"{path}:{idx}",
        "summary_label": label,
        "summary_path": str(path),
        "summary_row": str(idx),
        "tool": summary_row.get("tool", ""),
        "compare_variant_source": summary_row.get("compare_variant", ""),
        "compare_arg": compare_arg,
        "replay_status": summary_row.get(f"{BASE_PREFIX}_status", ""),
        "replay_eval_status": summary_row.get(f"{BASE_PREFIX}_eval_status", ""),
        "replay_delta_status": summary_row.get(f"{BASE_PREFIX}_delta_status", ""),
        "selected_rows": first_nonempty(
            summary_row,
            f"{DELTA_PREFIX}selected_rows",
            f"{BASE_PREFIX}_selected_rows",
        ),
        "selected_added_bases": first_nonempty(
            summary_row,
            f"{DELTA_PREFIX}selected_added_bases",
            f"{BASE_PREFIX}_added_bases",
        ),
        "patched_records": summary_row.get(f"{BASE_PREFIX}_patched_records", ""),
        "candidate_rows": summary_row.get(f"{BASE_PREFIX}_candidate_rows", ""),
        "eligible_rows": summary_row.get(f"{BASE_PREFIX}_eligible_rows", ""),
        "kmer_precision": summary_row.get(f"{EVAL_PREFIX}kmer_precision", ""),
        "uncontained_contigs": summary_row.get(f"{EVAL_PREFIX}uncontained_contigs", ""),
        "uncontained_contigs_delta": format_number(uncontained[0] - uncontained[1]),
        "uncontained_novel_kmer_contigs": summary_row.get(
            f"{EVAL_PREFIX}uncontained_novel_kmer_contigs",
            "",
        ),
        "kmer_recall": summary_row.get(f"{EVAL_PREFIX}kmer_recall", ""),
        "kmer_recall_delta": format_number(kmer_recall[0] - kmer_recall[1]),
        "mean_transcript_coverage": summary_row.get(
            f"{EVAL_PREFIX}mean_transcript_coverage",
            "",
        ),
        "mean_transcript_coverage_delta": format_number(mean_cov[0] - mean_cov[1]),
        "full_interval_delta": summary_row.get(f"{DELTA_PREFIX}full_interval_delta", ""),
        "interval_75_delta": summary_row.get(f"{DELTA_PREFIX}interval_75_delta", ""),
        "interval_50_delta": summary_row.get(f"{DELTA_PREFIX}interval_50_delta", ""),
        "changed_transcripts": summary_row.get(f"{DELTA_PREFIX}changed_transcripts", ""),
        "interval_improved_transcripts": summary_row.get(
            f"{DELTA_PREFIX}interval_improved_transcripts",
            "",
        ),
        "interval_worsened_transcripts": summary_row.get(
            f"{DELTA_PREFIX}interval_worsened_transcripts",
            "",
        ),
        "kmer_improved_transcripts": summary_row.get(
            f"{DELTA_PREFIX}kmer_improved_transcripts",
            "",
        ),
        "kmer_worsened_transcripts": summary_row.get(
            f"{DELTA_PREFIX}kmer_worsened_transcripts",
            "",
        ),
        "terminal_gap_improved_transcripts": summary_row.get(
            f"{DELTA_PREFIX}terminal_gap_improved_transcripts",
            "",
        ),
        "terminal_gap_worsened_transcripts": summary_row.get(
            f"{DELTA_PREFIX}terminal_gap_worsened_transcripts",
            "",
        ),
        "terminal_gap_delta_sum": summary_row.get(
            f"{DELTA_PREFIX}terminal_gap_delta_sum",
            "",
        ),
        "target_transcripts": summary_row.get(f"{DELTA_PREFIX}target_transcripts", ""),
        "target_changed_transcripts": summary_row.get(
            f"{DELTA_PREFIX}target_changed_transcripts",
            "",
        ),
        "target_interval_improved_transcripts": summary_row.get(
            f"{DELTA_PREFIX}target_interval_improved_transcripts",
            "",
        ),
        "target_interval_worsened_transcripts": summary_row.get(
            f"{DELTA_PREFIX}target_interval_worsened_transcripts",
            "",
        ),
        "target_terminal_gap_improved_transcripts": summary_row.get(
            f"{DELTA_PREFIX}target_terminal_gap_improved_transcripts",
            "",
        ),
        "target_terminal_gap_worsened_transcripts": summary_row.get(
            f"{DELTA_PREFIX}target_terminal_gap_worsened_transcripts",
            "",
        ),
        "target_recovered_converted_transcripts": summary_row.get(
            f"{DELTA_PREFIX}target_recovered_converted_transcripts",
            "",
        ),
        "target_completion_bucket_resolved_transcripts": summary_row.get(
            f"{DELTA_PREFIX}target_completion_bucket_resolved_transcripts",
            "",
        ),
        "target_terminal_gap_delta_sum": summary_row.get(
            f"{DELTA_PREFIX}target_terminal_gap_delta_sum",
            "",
        ),
        "target_uncovered_delta_sum": summary_row.get(
            f"{DELTA_PREFIX}target_uncovered_delta_sum",
            "",
        ),
        "completion_extend_transcripts_delta": summary_row.get(
            f"{DELTA_PREFIX}completion_extend_transcripts_delta",
            "",
        ),
        "completion_extend_then_stitch_transcripts_delta": summary_row.get(
            f"{DELTA_PREFIX}completion_extend_then_stitch_transcripts_delta",
            "",
        ),
        "completion_stitch_bridge_transcripts_delta": summary_row.get(
            f"{DELTA_PREFIX}completion_stitch_bridge_transcripts_delta",
            "",
        ),
        "completion_kmer_ordering_transcripts_delta": summary_row.get(
            f"{DELTA_PREFIX}completion_kmer_ordering_transcripts_delta",
            "",
        ),
        "completion_terminal_gap_bases_delta": summary_row.get(
            f"{DELTA_PREFIX}completion_terminal_gap_bases_delta",
            "",
        ),
        "completion_uncovered_bases_delta": summary_row.get(
            f"{DELTA_PREFIX}completion_uncovered_bases_delta",
            "",
        ),
        "replay_summary": summary_row.get(f"{BASE_PREFIX}_summary", ""),
        "replay_eval": summary_row.get(f"{BASE_PREFIX}_eval", ""),
        "replay_delta_summary": summary_row.get(f"{BASE_PREFIX}_delta_summary", ""),
    }
    return row


def metric_value(
    summary_row: dict[str, str],
    baseline_metrics: dict[str, str],
    metric: str,
) -> tuple[float, float]:
    replay_value = parse_float(summary_row.get(f"{EVAL_PREFIX}{metric}", ""))
    baseline_raw = baseline_metrics.get(metric, "")
    if not baseline_raw:
        baseline_raw = summary_row.get(metric, "")
    return replay_value, parse_float(baseline_raw)


def baseline_eval_metrics(
    summary_row: dict[str, str],
    base_dir: Path,
) -> dict[str, str]:
    raw = summary_row.get(f"{BASE_PREFIX}_baseline_eval", "")
    if not raw:
        return {}
    path = resolve_path(raw, base_dir)
    if not path.exists():
        return {}
    return read_metric_tsv(path)


def aggregate_rows_by_replay(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    groups: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        compare_arg = row.get("compare_arg", "")
        if not compare_arg:
            continue
        groups[(row.get("group", "all") or "all", compare_arg)].append(row)
    out = [
        summarize_group(group, compare_arg, group_rows, args)
        for (group, compare_arg), group_rows in groups.items()
    ]
    annotate_ranks(out)
    for row in out:
        add_handoff_fields(row, args)
    out.sort(key=aggregate_sort_key)
    return out


def summarize_group(
    group: str,
    compare_arg: str,
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    runs = len({row.get("run_key", "") for row in rows})
    selected_rows_sum = sum_field(rows, "selected_rows")
    selected_added_bases_sum = sum_field(rows, "selected_added_bases")
    kmer_recall_delta_sum = sum_field(rows, "kmer_recall_delta")
    mean_cov_delta_sum = sum_field(rows, "mean_transcript_coverage_delta")
    compare_variant = support_rejected_variant_label(group, compare_arg)
    result = {
        "group": group,
        "recommended": "false",
        "recommendation_rank": "",
        "recommendation_status": "passing_candidate",
        "recommendation_reason": "aggregate_replay_passes_safety_and_activity",
        "recommendation_score": format_number(
            kmer_recall_delta_sum * 1_000_000 + mean_cov_delta_sum * 100_000
        ),
        "compare_variant": compare_variant,
        "compare_variant_arg": compare_variant_arg(compare_variant, compare_arg),
        "summary_filter_args": summary_filter_args(group),
        "summary_filter_group_paths": source_paths(rows),
        "summary_filter_group_next_stage": SUMMARY_FILTER_GROUP_NEXT_STAGE,
        **empty_handoff_fields(),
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
        "runs": format_number(runs),
        "input_rows": format_number(len(rows)),
        "source_paths": ";".join(sorted({row.get("summary_path", "") for row in rows})),
        "selected_rows_sum": format_number(selected_rows_sum),
        "selected_added_bases_sum": format_number(selected_added_bases_sum),
        "patched_records_sum": format_number(sum_field(rows, "patched_records")),
        "candidate_rows_sum": format_number(sum_field(rows, "candidate_rows")),
        "eligible_rows_sum": format_number(sum_field(rows, "eligible_rows")),
        "kmer_precision_min": format_number(min_field(rows, "kmer_precision")),
        "uncontained_contigs_delta_max": format_number(
            max_field(rows, "uncontained_contigs_delta")
        ),
        "uncontained_novel_kmer_contigs_max": format_number(
            max_field(rows, "uncontained_novel_kmer_contigs")
        ),
        "kmer_recall_delta_sum": format_number(kmer_recall_delta_sum),
        "kmer_recall_delta_mean": format_number(mean(kmer_recall_delta_sum, len(rows))),
        "mean_transcript_coverage_delta_sum": format_number(mean_cov_delta_sum),
        "mean_transcript_coverage_delta_mean": format_number(
            mean(mean_cov_delta_sum, len(rows))
        ),
        "full_interval_delta_sum": format_number(sum_field(rows, "full_interval_delta")),
        "interval_75_delta_sum": format_number(sum_field(rows, "interval_75_delta")),
        "interval_50_delta_sum": format_number(sum_field(rows, "interval_50_delta")),
        "changed_transcripts_sum": format_number(sum_field(rows, "changed_transcripts")),
        "interval_improved_transcripts_sum": format_number(
            sum_field(rows, "interval_improved_transcripts")
        ),
        "interval_worsened_transcripts_sum": format_number(
            sum_field(rows, "interval_worsened_transcripts")
        ),
        "kmer_improved_transcripts_sum": format_number(
            sum_field(rows, "kmer_improved_transcripts")
        ),
        "kmer_worsened_transcripts_sum": format_number(
            sum_field(rows, "kmer_worsened_transcripts")
        ),
        "terminal_gap_improved_transcripts_sum": format_number(
            sum_field(rows, "terminal_gap_improved_transcripts")
        ),
        "terminal_gap_worsened_transcripts_sum": format_number(
            sum_field(rows, "terminal_gap_worsened_transcripts")
        ),
        "terminal_gap_delta_sum": format_number(sum_field(rows, "terminal_gap_delta_sum")),
        "target_transcripts_sum": format_number(sum_field(rows, "target_transcripts")),
        "target_changed_transcripts_sum": format_number(
            sum_field(rows, "target_changed_transcripts")
        ),
        "target_interval_improved_transcripts_sum": format_number(
            sum_field(rows, "target_interval_improved_transcripts")
        ),
        "target_interval_worsened_transcripts_sum": format_number(
            sum_field(rows, "target_interval_worsened_transcripts")
        ),
        "target_terminal_gap_improved_transcripts_sum": format_number(
            sum_field(rows, "target_terminal_gap_improved_transcripts")
        ),
        "target_terminal_gap_worsened_transcripts_sum": format_number(
            sum_field(rows, "target_terminal_gap_worsened_transcripts")
        ),
        "target_recovered_converted_transcripts_sum": format_number(
            sum_field(rows, "target_recovered_converted_transcripts")
        ),
        "target_completion_bucket_resolved_transcripts_sum": format_number(
            sum_field(rows, "target_completion_bucket_resolved_transcripts")
        ),
        "target_terminal_gap_delta_sum": format_number(
            sum_field(rows, "target_terminal_gap_delta_sum")
        ),
        "target_uncovered_delta_sum": format_number(
            sum_field(rows, "target_uncovered_delta_sum")
        ),
        "completion_extend_transcripts_delta_sum": format_number(
            sum_field(rows, "completion_extend_transcripts_delta")
        ),
        "completion_extend_then_stitch_transcripts_delta_sum": format_number(
            sum_field(rows, "completion_extend_then_stitch_transcripts_delta")
        ),
        "completion_stitch_bridge_transcripts_delta_sum": format_number(
            sum_field(rows, "completion_stitch_bridge_transcripts_delta")
        ),
        "completion_kmer_ordering_transcripts_delta_sum": format_number(
            sum_field(rows, "completion_kmer_ordering_transcripts_delta")
        ),
        "completion_terminal_gap_bases_delta_sum": format_number(
            sum_field(rows, "completion_terminal_gap_bases_delta")
        ),
        "completion_uncovered_bases_delta_sum": format_number(
            sum_field(rows, "completion_uncovered_bases_delta")
        ),
    }
    status, reasons = recommendation_state(result, args)
    if status != "passing":
        result["recommendation_status"] = "rejected"
        result["recommendation_reason"] = ";".join(reasons)
    return result


def recommendation_state(
    row: dict[str, str],
    args: argparse.Namespace,
) -> tuple[str, list[str]]:
    checks = [
        (parse_float(row["runs"]) >= args.min_runs, "runs_below_min"),
        (parse_float(row["input_rows"]) >= args.min_input_rows, "input_rows_below_min"),
        (
            parse_float(row["selected_rows_sum"]) >= args.min_selected_rows,
            "selected_rows_below_min",
        ),
        (
            parse_float(row["selected_added_bases_sum"]) >= args.min_selected_added_bases,
            "selected_added_bases_below_min",
        ),
        (
            parse_float(row["kmer_precision_min"]) >= args.min_kmer_precision,
            "kmer_precision_below_min",
        ),
        (
            parse_float(row["uncontained_contigs_delta_max"])
            <= args.max_uncontained_delta,
            "uncontained_delta_above_max",
        ),
        (
            parse_float(row["uncontained_novel_kmer_contigs_max"])
            <= args.max_uncontained_novel_kmer_contigs,
            "novel_uncontained_above_max",
        ),
        (
            parse_float(row["kmer_recall_delta_sum"]) >= args.min_kmer_recall_delta,
            "kmer_recall_delta_below_min",
        ),
        (
            parse_float(row["mean_transcript_coverage_delta_sum"])
            >= args.min_mean_transcript_coverage_delta,
            "mean_transcript_coverage_delta_below_min",
        ),
        (
            parse_float(row["kmer_improved_transcripts_sum"])
            >= args.min_kmer_improved_transcripts,
            "kmer_improved_transcripts_below_min",
        ),
        (
            parse_float(row["interval_improved_transcripts_sum"])
            >= args.min_interval_improved_transcripts,
            "interval_improved_transcripts_below_min",
        ),
        (
            parse_float(row["terminal_gap_improved_transcripts_sum"])
            >= args.min_terminal_gap_improved_transcripts,
            "terminal_gap_improved_transcripts_below_min",
        ),
        (
            parse_float(row["kmer_worsened_transcripts_sum"])
            <= args.max_kmer_worsened_transcripts,
            "kmer_worsened_transcripts_above_max",
        ),
        (
            parse_float(row["interval_worsened_transcripts_sum"])
            <= args.max_interval_worsened_transcripts,
            "interval_worsened_transcripts_above_max",
        ),
        (
            parse_float(row["terminal_gap_worsened_transcripts_sum"])
            <= args.max_terminal_gap_worsened_transcripts,
            "terminal_gap_worsened_transcripts_above_max",
        ),
        (
            parse_float(row["target_interval_improved_transcripts_sum"])
            >= args.min_target_interval_improved_transcripts,
            "target_interval_improved_transcripts_below_min",
        ),
        (
            parse_float(row["target_terminal_gap_improved_transcripts_sum"])
            >= args.min_target_terminal_gap_improved_transcripts,
            "target_terminal_gap_improved_transcripts_below_min",
        ),
        (
            parse_float(row["target_recovered_converted_transcripts_sum"])
            >= args.min_target_recovered_converted_transcripts,
            "target_recovered_converted_transcripts_below_min",
        ),
        (
            parse_float(row["target_completion_bucket_resolved_transcripts_sum"])
            >= args.min_target_completion_bucket_resolved_transcripts,
            "target_completion_bucket_resolved_transcripts_below_min",
        ),
    ]
    if args.max_target_interval_worsened_transcripts is not None:
        checks.append(
            (
                parse_float(row["target_interval_worsened_transcripts_sum"])
                <= args.max_target_interval_worsened_transcripts,
                "target_interval_worsened_transcripts_above_max",
            )
        )
    if args.max_target_terminal_gap_worsened_transcripts is not None:
        checks.append(
            (
                parse_float(row["target_terminal_gap_worsened_transcripts_sum"])
                <= args.max_target_terminal_gap_worsened_transcripts,
                "target_terminal_gap_worsened_transcripts_above_max",
            )
        )
    reasons = [reason for passed, reason in checks if not passed]
    return ("passing", []) if not reasons else ("rejected", reasons)


def annotate_ranks(rows: list[dict[str, str]]) -> None:
    by_group: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_group[row.get("group", "all")].append(row)
    for group_rows in by_group.values():
        group_rows.sort(key=rank_sort_key)
        for rank, row in enumerate(group_rows, start=1):
            row["recommendation_rank"] = str(rank)
            if rank == 1 and row.get("recommendation_status") == "passing_candidate":
                row["recommended"] = "true"
                row["recommendation_status"] = "recommended"
                row["recommendation_reason"] = "rank_1_support_rejected_replay"


def rank_one_recommendations(
    aggregate_rows: list[dict[str, str]],
    source_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    recommended = {
        row["group"]: row for row in aggregate_rows if row.get("recommended") == "true"
    }
    groups = sorted({row.get("group", "all") or "all" for row in source_rows})
    if not groups and aggregate_rows:
        groups = sorted({row["group"] for row in aggregate_rows})
    out = []
    for group in groups:
        row = recommended.get(group)
        if row is None:
            out.append(empty_recommendation_row(group, source_rows, args))
        else:
            out.append({field: row.get(field, "") for field in OUTPUT_FIELDS})
    return out


def empty_recommendation_row(
    group: str,
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    return {
        field: ""
        for field in OUTPUT_FIELDS
    } | {
        "group": group,
        "recommended": "false",
        "recommendation_status": "no_recommendation",
        "recommendation_reason": "no_safe_support_rejected_replay",
        "summary_filter_args": summary_filter_args(group),
        "summary_filter_group_paths": source_paths(
            [row for row in rows if (row.get("group", "all") or "all") == group]
        ),
        "summary_filter_group_next_stage": SUMMARY_FILTER_GROUP_NEXT_STAGE,
        **empty_handoff_fields(),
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
        "source_paths": ";".join(
            sorted(
                {
                    row.get("summary_path", "")
                    for row in rows
                    if (row.get("group", "all") or "all") == group
                }
            )
        ),
    }


def variant_plan_rows(
    rows: list[dict[str, str]], args: argparse.Namespace
) -> list[dict[str, str]]:
    out = []
    for row in rows:
        plan_row = {field: row.get(field, "") for field in OUTPUT_FIELDS}
        if row.get("recommended") != "true":
            for field in [
                "compare_variant",
                "compare_variant_arg",
                "compare_arg",
                "panel_arg",
                "required_report_sum",
                *PLAN_GATE_FIELDS,
                *HANDOFF_FIELDS,
            ]:
                plan_row[field] = ""
        else:
            compare_arg = compare_arg_with_suffix(
                plan_row.get("compare_arg", ""),
                args.variant_plan_compare_arg_suffix,
            )
            if compare_arg:
                plan_row["compare_variant"] = plan_compare_variant(plan_row, args)
                plan_row["compare_arg"] = compare_arg
                plan_row["panel_arg"] = compare_arg
                plan_row["compare_variant_arg"] = compare_variant_arg(
                    plan_row.get("compare_variant", ""),
                    compare_arg,
                )
        out.append(plan_row)
    return out


def compare_arg_with_suffix(compare_arg: str, suffixes: list[str]) -> str:
    parts = [compare_arg.strip()] if compare_arg.strip() else []
    parts.extend(suffix.strip() for suffix in suffixes if suffix.strip())
    return " ".join(parts)


def plan_compare_variant(row: dict[str, str], args: argparse.Namespace) -> str:
    compare_arg = compare_arg_with_suffix(
        row.get("compare_arg", ""),
        args.variant_plan_compare_arg_suffix,
    )
    if not compare_arg:
        return row.get("compare_variant", "")
    return support_rejected_variant_label(row.get("group", ""), compare_arg)


def add_handoff_fields(row: dict[str, str], args: argparse.Namespace) -> None:
    row.update(empty_handoff_fields())
    if row.get("recommended") != "true":
        return
    row["next_strict_delta_filter_args"] = strict_delta_filter_args(
        args.recommendation_out
    )
    row["next_replay_strict_delta_out"] = replay_strict_delta_output(
        args.recommendation_out,
        args.variant_plan_out,
    )
    row["next_replay_panel_args"] = replay_panel_args(
        row,
        args.recommendation_out,
        args.variant_plan_out,
        args,
    )


def empty_handoff_fields() -> dict[str, str]:
    return {field: "" for field in HANDOFF_FIELDS}


def strict_delta_filter_args(recommendation_out: Path | None) -> str:
    if not recommendation_out:
        return ""
    return shlex.join(
        [
            "--summary-filter-groups",
            str(recommendation_out),
            "--summary-filter-group-next-stage",
            SUMMARY_FILTER_GROUP_NEXT_STAGE,
        ]
    )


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
    recommendation_out: Path | None,
    variant_plan_out: Path | None,
    args: argparse.Namespace,
) -> str:
    strict_delta_out = replay_strict_delta_output(recommendation_out, variant_plan_out)
    compare_variant = plan_compare_variant(row, args)
    if not recommendation_out or not variant_plan_out or not strict_delta_out:
        return ""
    if not compare_variant:
        return ""
    return shlex.join(
        [
            "--compare-variant",
            "default",
            "",
            "--compare-variant-plan",
            str(variant_plan_out),
            "--variant-delta-new",
            compare_variant,
            "--read-terminal-support-rejected-replay-recommendations-recommendation-out",
            str(recommendation_out),
            "--variant-delta-filter-to-read-terminal-support-rejected-replay-recommendations",
            "--variant-delta-out",
            strict_delta_out,
        ]
    )


def support_rejected_compare_arg(command: str, *, as_assembly: bool) -> str:
    statuses, novelty_statuses, sides = replay_filters_from_command(command)
    tokens = ["--mintx-component-read-terminal-support-rejected-replay", "auto"]
    if as_assembly:
        tokens.append("--mintx-component-read-terminal-support-rejected-replay-as-assembly")
    for status in statuses:
        tokens.extend(["--mintx-component-read-terminal-support-rejected-replay-status", status])
    for novelty_status in novelty_statuses:
        tokens.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-novelty-status",
                novelty_status,
            ]
        )
    for side in sides:
        tokens.extend(["--mintx-component-read-terminal-support-rejected-replay-side", side])
    tokens.extend(replay_compare_args_from_command(command))
    return shlex.join(tokens)


def replay_compare_args_from_command(command: str) -> list[str]:
    tokens = split_command(command)
    out: list[str] = []
    index = 0
    while index < len(tokens):
        token = tokens[index]
        if token in REPLAY_VALUE_COMPARE_ARGS and index + 1 < len(tokens):
            out.extend([REPLAY_VALUE_COMPARE_ARGS[token], tokens[index + 1]])
            index += 2
            continue
        matched_equals = False
        for replay_arg, compare_arg in REPLAY_VALUE_COMPARE_ARGS.items():
            prefix = f"{replay_arg}="
            if token.startswith(prefix):
                out.extend([compare_arg, token.removeprefix(prefix)])
                matched_equals = True
                break
        if matched_equals:
            index += 1
            continue
        if token in REPLAY_FLAG_COMPARE_ARGS:
            out.append(REPLAY_FLAG_COMPARE_ARGS[token])
            index += 1
            continue
        index += 1
    return out


def replay_filters_from_command(command: str) -> tuple[list[str], list[str], list[str]]:
    tokens = split_command(command)
    filters = {
        "--status": [],
        "--novelty-status": [],
        "--side": [],
    }
    index = 0
    while index < len(tokens):
        token = tokens[index]
        if token in filters and index + 1 < len(tokens):
            filters[token].append(tokens[index + 1])
            index += 2
            continue
        index += 1
    return (
        unique(filters["--status"]),
        unique(filters["--novelty-status"]),
        unique(filters["--side"]),
    )


def split_command(command: str) -> list[str]:
    if not command.strip():
        return []
    try:
        return shlex.split(command)
    except ValueError:
        return command.split()


def support_rejected_variant_label(group: str, compare_arg: str) -> str:
    statuses, novelty_statuses, sides = compare_filters_from_arg(compare_arg)
    surface_profiles = compare_values_from_arg(
        compare_arg,
        "--mintx-component-read-terminal-support-rejected-replay-surface-profile",
    )
    parts = ["rtsr"]
    if group and group != "all":
        parts.append(safe_label(group))
    if statuses:
        parts.append("st_" + safe_label("_".join(statuses)))
    if novelty_statuses:
        parts.append("nv_" + safe_label("_".join(novelty_statuses)))
    if sides:
        parts.append("side_" + safe_label("_".join(sides)))
    if surface_profiles:
        parts.append("profile_" + safe_label("_".join(surface_profiles)))
    config_label = compare_config_label(compare_arg)
    if config_label:
        parts.append(config_label)
    return "_".join(part for part in parts if part)


def compare_config_label(compare_arg: str) -> str:
    tokens = split_command(compare_arg)
    config_tokens: list[str] = []
    index = 0
    while index < len(tokens):
        token = tokens[index]
        if token in COMPARE_LABEL_FILTER_ARGS:
            if token in {
                "--mintx-component-read-terminal-support-rejected-replay",
                "--mintx-component-read-terminal-support-rejected-replay-status",
                "--mintx-component-read-terminal-support-rejected-replay-novelty-status",
                "--mintx-component-read-terminal-support-rejected-replay-side",
                "--mintx-component-read-terminal-support-rejected-replay-surface-profile",
            }:
                index += 2
            else:
                index += 1
            continue
        config_tokens.append(token)
        index += 1
    if not config_tokens:
        return ""
    prefix = "samecomp" if any("same-component-rescue" in item for item in config_tokens) else "cfg"
    digest = hashlib.sha1(" ".join(config_tokens).encode("utf-8")).hexdigest()[:8]
    return f"{prefix}_{digest}"


def compare_filters_from_arg(compare_arg: str) -> tuple[list[str], list[str], list[str]]:
    try:
        tokens = shlex.split(compare_arg)
    except ValueError:
        tokens = compare_arg.split()
    mapping = {
        "--mintx-component-read-terminal-support-rejected-replay-status": [],
        "--mintx-component-read-terminal-support-rejected-replay-novelty-status": [],
        "--mintx-component-read-terminal-support-rejected-replay-side": [],
    }
    index = 0
    while index < len(tokens):
        token = tokens[index]
        if token in mapping and index + 1 < len(tokens):
            mapping[token].append(tokens[index + 1])
            index += 2
            continue
        index += 1
    return (
        unique(mapping["--mintx-component-read-terminal-support-rejected-replay-status"]),
        unique(
            mapping[
                "--mintx-component-read-terminal-support-rejected-replay-novelty-status"
            ]
        ),
        unique(mapping["--mintx-component-read-terminal-support-rejected-replay-side"]),
    )


def compare_values_from_arg(compare_arg: str, arg_name: str) -> list[str]:
    try:
        tokens = shlex.split(compare_arg)
    except ValueError:
        tokens = compare_arg.split()
    values: list[str] = []
    index = 0
    while index < len(tokens):
        if tokens[index] == arg_name and index + 1 < len(tokens):
            values.append(tokens[index + 1])
            index += 2
            continue
        index += 1
    return unique(values)


def group_key(
    label: str,
    row: dict[str, str],
    mode: str,
    columns: list[str],
) -> str:
    if mode == "all":
        return "all"
    if mode == "summary_label":
        return label
    parts = []
    for column in columns:
        parts.append(f"{column}={row.get(column, '')}")
    return ",".join(parts) if parts else "all"


def source_paths(rows: list[dict[str, str]]) -> str:
    return ";".join(sorted({row.get("summary_path", "") for row in rows}))


def summary_filter_args(group: str) -> str:
    if not group or group == "all":
        return ""
    tokens: list[str] = []
    for item in group.split(","):
        if not item or "=" not in item:
            return ""
        tokens.extend(["--variant-delta-summary-filter", item])
    return shlex.join(tokens)


def compare_variant_arg(compare_variant: str, compare_arg: str) -> str:
    if not compare_variant or not compare_arg:
        return ""
    return f"--compare-variant {shlex.quote(compare_variant)} {shlex.quote(compare_arg)}"


def aggregate_sort_key(row: dict[str, str]) -> tuple[str, int, int, float, float, str]:
    return (
        row.get("group", ""),
        0 if row.get("recommended") == "true" else 1,
        0 if row.get("recommendation_status") == "passing_candidate" else 1,
        -parse_float(row.get("kmer_recall_delta_sum", "")),
        parse_float(row.get("terminal_gap_delta_sum", "")),
        row.get("compare_variant", ""),
    )


def rank_sort_key(row: dict[str, str]) -> tuple[int, float, float, float, float, str]:
    return (
        0 if row.get("recommendation_status") == "passing_candidate" else 1,
        -parse_float(row.get("kmer_recall_delta_sum", "")),
        -parse_float(row.get("mean_transcript_coverage_delta_sum", "")),
        -parse_float(row.get("interval_75_delta_sum", "")),
        parse_float(row.get("terminal_gap_delta_sum", "")),
        row.get("compare_variant", ""),
    )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_metric_tsv(path: Path) -> dict[str, str]:
    metrics: dict[str, str] = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            metric = row.get("metric", "")
            if metric:
                metrics[metric] = row.get("value", "")
    return metrics


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw = spec.split("=", 1)
        if label and raw:
            return label, Path(raw)
    path = Path(spec)
    return path.stem, path


def resolve_path(raw: str, base_dir: Path) -> Path:
    path = Path(raw)
    if path.is_absolute() or path.exists():
        return path
    return base_dir / path


def first_nonempty(row: dict[str, str], *keys: str) -> str:
    for key in keys:
        value = row.get(key, "")
        if value != "":
            return value
    return ""


def sum_field(rows: list[dict[str, str]], field: str) -> float:
    return sum(parse_float(row.get(field, "")) for row in rows)


def min_field(rows: list[dict[str, str]], field: str) -> float:
    values = [parse_float(row.get(field, "")) for row in rows]
    return min(values) if values else 0.0


def max_field(rows: list[dict[str, str]], field: str) -> float:
    values = [parse_float(row.get(field, "")) for row in rows]
    return max(values) if values else 0.0


def mean(total: float, count: int) -> float:
    return total / count if count else 0.0


def parse_float(value: str | None) -> float:
    raw = str(value or "").strip()
    if not raw:
        return 0.0
    return float(raw)


def format_number(value: float | int) -> str:
    numeric = float(value)
    if numeric.is_integer():
        return str(int(numeric))
    return f"{numeric:.12g}"


def combined_required_values(*groups: list[str]) -> str:
    values: list[str] = []
    for group in groups:
        for item in group:
            values.extend(part.strip() for part in item.split(";") if part.strip())
    return ";".join(unique(values))


def unique(values: list[str]) -> list[str]:
    out: list[str] = []
    seen: set[str] = set()
    for value in values:
        if value in seen:
            continue
        seen.add(value)
        out.append(value)
    return out


def safe_label(value: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip()).strip("_") or "all"


if __name__ == "__main__":
    raise SystemExit(main())
