#!/usr/bin/env python3
"""Tests for summarize_partial_completion_plans.py."""

from __future__ import annotations

import csv
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_partial_completion_plans.py")
DEFAULT_POST_PREFIX_GRAFT_BASE_COMPARE_ARG = (
    "--mintx-component-read-terminal-extend-preset "
    "degraded-prefix1-longest-terminal-contained-source"
)
TERMINAL_EXTEND_CALIBRATION_OUTPUT_COLUMNS = [
    (
        "next_terminal_extend_calibration_candidate_rank1_recommendation_out",
        ".candidate.rank1.tsv",
    ),
    (
        "next_terminal_extend_calibration_replacement_rank1_recommendation_out",
        ".replacement.rank1.tsv",
    ),
    (
        "next_terminal_extend_calibration_guard_rank1_recommendation_out",
        ".guard.recommendations.tsv",
    ),
    (
        "next_terminal_extend_calibration_candidate_variant_plan_out",
        ".candidate.variant_plan.tsv",
    ),
    (
        "next_terminal_extend_calibration_replacement_variant_plan_out",
        ".replacement.variant_plan.tsv",
    ),
    (
        "next_terminal_extend_calibration_guard_variant_plan_out",
        ".guard.variant_plan.tsv",
    ),
]
TERMINAL_EXTEND_CALIBRATION_REPLAY_BRANCH_COLUMNS = [
    (
        "candidate",
        "next_terminal_extend_calibration_candidate_replay_panel_args",
    ),
    (
        "replacement",
        "next_terminal_extend_calibration_replacement_replay_panel_args",
    ),
    (
        "guard",
        "next_terminal_extend_calibration_guard_replay_panel_args",
    ),
]
TERMINAL_EXTEND_CALIBRATION_BRANCH_STRICT_DELTA_COLUMNS = [
    (
        "candidate",
        "next_terminal_extend_calibration_candidate_strict_delta_out",
        ".candidate.strict_delta.tsv",
    ),
    (
        "replacement",
        "next_terminal_extend_calibration_replacement_strict_delta_out",
        ".replacement.strict_delta.tsv",
    ),
    (
        "guard",
        "next_terminal_extend_calibration_guard_strict_delta_out",
        ".guard.strict_delta.tsv",
    ),
]


class SummarizePartialCompletionPlansTest(unittest.TestCase):
    def test_aggregates_summary_plan_sidecars_by_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plans = root / "plans"
            plans.mkdir()
            write_tsv(
                plans / "arabidopsis.plan.tsv",
                [
                    plan_row(
                        family="extend",
                        bucket="terminal_extend",
                        action="extend_left",
                        side="left",
                        transcripts="2",
                        high="2",
                        near="1",
                        terminal_gap="240",
                        interval="0.82",
                        gate="recall_failure_completion_extend_transcripts<=-1",
                    ),
                    plan_row(
                        family="stitch_bridge",
                        bucket="kmer_ordering",
                        action="stitch_or_bridge_kmer_ordering",
                        side="internal",
                        transcripts="1",
                        high="1",
                        near="0",
                        full_kmer="1",
                        internal_gap="300",
                        interval="0.7",
                        gate="recall_failure_completion_kmer_ordering_transcripts<=-1",
                    ),
                ],
            )
            write_tsv(
                plans / "arabidopsis.seed2.plan.tsv",
                [
                    plan_row(
                        family="extend",
                        bucket="terminal_extend",
                        action="extend_left",
                        side="left",
                        transcripts="3",
                        high="3",
                        near="2",
                        terminal_gap="360",
                        interval="0.86",
                        gate="recall_failure_completion_extend_transcripts<=-1",
                    )
                ],
            )
            write_tsv(
                plans / "yeast.plan.tsv",
                [
                    plan_row(
                        family="extend_then_stitch",
                        bucket="terminal_extend_then_stitch",
                        action="extend_mixed_then_stitch",
                        side="mixed",
                        transcripts="1",
                        high="1",
                        near="1",
                        terminal_gap="60",
                        internal_gap="80",
                        interval="0.81",
                        gate="recall_failure_completion_extend_then_stitch_transcripts<=-1",
                        required_eval="full_interval_or_truth_contained_recall>=0",
                        required_summary="recall_failure_completion_extend_then_stitch_transcripts<=-2",
                    )
                ],
            )
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    summary_row("arabidopsis", "seed1", "plans/arabidopsis.plan.tsv"),
                    summary_row("arabidopsis", "seed2", "plans/arabidopsis.seed2.plan.tsv"),
                    summary_row("yeast", "seed1", "plans/yeast.plan.tsv"),
                    {
                        **summary_row("mouse", "seed1", "plans/mouse.plan.tsv"),
                        "recall_failure_summary_status": "missing_per_transcript",
                    },
                    {
                        **summary_row("human", "seed1", "plans/human.plan.tsv"),
                        "tool": "trinity",
                    },
                ],
            )
            out = root / "aggregate.tsv"
            per_run = root / "per_run.tsv"
            recommendations = root / "recommendations.tsv"
            next_branch_worklist = root / "next_branch.worklist.tsv"
            filtered_worklist = root / "next_branch.filtered.worklist.tsv"
            filtered_aggregate = root / "aggregate.filtered.tsv"
            filtered_recommendations = root / "recommendations.filtered.tsv"
            post_prefix_base = (
                "--mintx-component-read-terminal-extend "
                "--mintx-component-read-terminal-extend-direction both"
            )
            post_prefix_required_report = (
                "component_path_read_terminal_extended_paths>=1"
            )
            post_prefix_required_eval = "interval_covered_75_recall>=0"
            post_prefix_candidate_gate = (
                "recall_failure_completion_extend_transcripts<=-1"
            )
            post_prefix_required_summary = (
                "recall_failure_completion_extend_transcripts<=-1"
            )
            recommendation_required_eval = (
                "full_transcript_kmer_coverage_gap<=-0.03"
            )
            coverage_gap_gate = "full_interval_or_truth_contained_coverage_gap<=-0.05"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--per-run-out",
                    str(per_run),
                    "--recommendation-out",
                    str(recommendations),
                    "--next-branch-worklist-out",
                    str(next_branch_worklist),
                    "--recommendation-required-report-sum",
                    "next",
                    "--recommendation-required-eval-sum-delta",
                    recommendation_required_eval,
                    "--recommendation-min-full-recovery-coverage-gap-improvement",
                    "0.05",
                    "--require-recommendation",
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--group-column",
                    "scenario",
                    "--next-branch-min-runs",
                    "2",
                    "--next-branch-min-input-rows",
                    "3",
                    "--post-prefix-graft-base-compare-arg",
                    post_prefix_base,
                    "--post-prefix-graft-required-report-sum",
                    post_prefix_required_report,
                    "--post-prefix-graft-required-eval-sum-delta",
                    post_prefix_required_eval,
                    "--post-prefix-graft-candidate-delta-gate",
                    post_prefix_candidate_gate,
                    "--post-prefix-graft-required-summary-sum-delta",
                    post_prefix_required_summary,
                ],
                check=True,
            )
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(filtered_aggregate),
                    "--recommendation-out",
                    str(filtered_recommendations),
                    "--next-branch-worklist-out",
                    str(filtered_worklist),
                    "--recommendation-split-by-next-stage",
                    "--next-branch-worklist-stage",
                    "read_terminal_candidate_recommendations",
                    "--next-branch-worklist-status",
                    "ready",
                    "--next-branch-worklist-max-replay-order",
                    "1",
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--group-column",
                    "scenario",
                ],
                check=True,
            )

            rows = read_tsv(out)
            by_key = {
                (row["group"], row["completion_bucket"], row["missing_side"]): row
                for row in rows
            }
            arabidopsis = by_key[
                ("species=arabidopsis,scenario=degraded", "terminal_extend", "left")
            ]
            self.assertEqual(arabidopsis["priority_rank"], "1")
            self.assertEqual(arabidopsis["next_stage_priority_rank"], "1")
            self.assertEqual(arabidopsis["runs"], "2")
            self.assertEqual(arabidopsis["input_rows"], "2")
            self.assertEqual(arabidopsis["transcripts"], "5")
            self.assertEqual(arabidopsis["high_coverage_partial_transcripts"], "5")
            self.assertEqual(arabidopsis["near_full_partial_transcripts"], "3")
            self.assertEqual(arabidopsis["total_terminal_gap_bases"], "600")
            self.assertEqual(arabidopsis["mean_terminal_gap_bases"], "120")
            self.assertEqual(arabidopsis["mean_interval_coverage"], "0.844")
            self.assertEqual(
                arabidopsis["candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                arabidopsis["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                arabidopsis["required_eval_sum_delta"],
                "interval_covered_75_recall>=0",
            )
            self.assertEqual(arabidopsis["suggested_next_step"], "source_terminal_extend")
            self.assertEqual(
                arabidopsis["next_recommendation_stage"],
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                arabidopsis["next_variant_plan_option"],
                "--read-terminal-candidate-recommendations-variant-plan-out",
            )
            self.assertEqual(
                arabidopsis["next_partial_filter_option"],
                "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations",
            )
            self.assertEqual(
                arabidopsis["next_applied_replacement_filter_option"],
                "--read-terminal-applied-replacement-signals-filter-to-partial-completion-plan-recommendations",
            )
            self.assertEqual(
                arabidopsis["next_guard_effect_filter_option"],
                "--read-terminal-guard-effects-filter-to-partial-completion-plan-recommendations",
            )
            self.assertEqual(
                arabidopsis["next_required_report_sum"],
                "component_path_read_terminal_extended_paths>=1",
            )
            self.assertEqual(
                by_key[
                    (
                        "species=arabidopsis,scenario=degraded",
                        "kmer_ordering",
                        "internal",
                    )
                ]["priority_rank"],
                "2",
            )
            self.assertEqual(
                by_key[
                    (
                        "species=arabidopsis,scenario=degraded",
                        "kmer_ordering",
                        "internal",
                    )
                ]["next_stage_priority_rank"],
                "1",
            )
            yeast = by_key[
                ("species=yeast,scenario=degraded", "terminal_extend_then_stitch", "mixed")
            ]
            self.assertEqual(yeast["priority_rank"], "1")
            self.assertEqual(yeast["next_stage_priority_rank"], "1")
            self.assertEqual(yeast["completion_family"], "extend_then_stitch")
            self.assertEqual(yeast["mean_internal_gap_bases"], "80")
            self.assertEqual(
                yeast["required_eval_sum_delta"],
                "full_interval_or_truth_contained_recall>=0",
            )
            self.assertEqual(
                yeast["required_summary_sum_delta"],
                "recall_failure_completion_extend_then_stitch_transcripts<=-2",
            )
            self.assertEqual(
                yeast["next_recommendation_stage"],
                "read_terminal_mate_union_recommendations",
            )
            self.assertEqual(
                yeast["next_variant_plan_option"],
                "--read-terminal-mate-union-recommendations-variant-plan-out",
            )
            self.assertEqual(
                yeast["next_partial_filter_option"],
                "--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations",
            )
            self.assertEqual(yeast["next_applied_replacement_filter_option"], "")
            self.assertEqual(yeast["next_guard_effect_filter_option"], "")
            self.assertEqual(
                yeast["next_required_report_sum"],
                "read_terminal_mate_union_summary_terminal_gap_improved>=1",
            )

            per_run_rows = read_tsv(per_run)
            self.assertEqual(len(per_run_rows), 4)
            self.assertTrue(all(row["_opportunity_plan_path"] for row in per_run_rows))

            recommendation_rows = read_tsv(recommendations)
            self.assertEqual(len(recommendation_rows), 2)
            recommendation_by_group = {row["group"]: row for row in recommendation_rows}
            arabidopsis_recommendation = recommendation_by_group[
                "species=arabidopsis,scenario=degraded"
            ]
            worklist_rows = read_tsv(next_branch_worklist)
            self.assertEqual(len(worklist_rows), 2)
            worklist_by_group = {row["group"]: row for row in worklist_rows}
            arabidopsis_worklist = worklist_by_group[
                "species=arabidopsis,scenario=degraded"
            ]
            self.assertEqual(arabidopsis_worklist["recommended"], "true")
            self.assertEqual(arabidopsis_worklist["next_branch_worklist_status"], "ready")
            self.assertEqual(
                arabidopsis_worklist["next_recommendation_stage"],
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(arabidopsis_worklist["next_replay_phase"], "guarded_terminal_extend")
            self.assertEqual(arabidopsis_worklist["next_replay_order"], "1")
            self.assertEqual(
                arabidopsis_worklist["next_branch_variant_plan_panel_args"],
                arabidopsis_recommendation["next_branch_variant_plan_panel_args"],
            )
            self.assertEqual(
                arabidopsis_worklist["next_branch_replay_panel_args"],
                arabidopsis_recommendation["next_branch_replay_panel_args"],
            )
            self.assertEqual(
                arabidopsis_worklist["summary_filter_group_paths"],
                arabidopsis_worklist["source_paths"],
            )
            filtered_rows = read_tsv(filtered_worklist)
            self.assertEqual(len(filtered_rows), 1)
            self.assertEqual(
                filtered_rows[0]["next_recommendation_stage"],
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(filtered_rows[0]["next_branch_worklist_status"], "ready")
            self.assertEqual(filtered_rows[0]["next_replay_order"], "1")
            self.assertEqual(arabidopsis_recommendation["recommended"], "true")
            self.assertEqual(
                arabidopsis_recommendation["recommendation_status"], "recommended"
            )
            self.assertEqual(
                arabidopsis_recommendation["recommendation_reason"],
                "rank_1_partial_completion_plan",
            )
            self.assertEqual(arabidopsis_recommendation["completion_bucket"], "terminal_extend")
            self.assertEqual(
                arabidopsis_recommendation["summary_filter_group_paths"],
                arabidopsis_recommendation["source_paths"],
            )
            self.assertEqual(
                arabidopsis_recommendation["summary_filter_group_paths"],
                f"{plans / 'arabidopsis.plan.tsv'};"
                f"{plans / 'arabidopsis.seed2.plan.tsv'}",
            )
            self.assertEqual(
                arabidopsis_recommendation["summary_filter_args"],
                "--variant-delta-summary-filter species=arabidopsis "
                "--variant-delta-summary-filter scenario=degraded",
            )
            self.assertEqual(
                arabidopsis_recommendation["next_summary_filter_group_args"],
                f"--summary-filter-groups {recommendations} "
                "--summary-filter-group-next-stage "
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                arabidopsis_recommendation["next_panel_filter_args"],
                f"--partial-completion-plan-summary-recommendation-in {recommendations} "
                "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations",
            )
            aggregate_out, rank1_out = branch_output_paths(
                recommendations,
                "read_terminal_candidate",
            )
            self.assertEqual(
                arabidopsis_recommendation["next_branch_aggregate_out"],
                aggregate_out,
            )
            self.assertEqual(
                arabidopsis_recommendation["next_branch_rank1_recommendation_out"],
                rank1_out,
            )
            self.assertEqual(
                arabidopsis_recommendation["next_branch_variant_plan_out"],
                branch_variant_plan_path(
                    recommendations,
                    "read_terminal_candidate",
                ),
            )
            self.assertEqual(
                arabidopsis_recommendation["next_branch_strict_delta_out"],
                branch_strict_delta_path(
                    recommendations,
                    "read_terminal_candidate",
                ),
            )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_branch_recommendation_panel_args"
                ],
                branch_recommendation_args(
                    recommendations,
                    filter_option=(
                        "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations"
                    ),
                    out_option="--read-terminal-candidate-recommendations-out",
                    recommendation_out_option=(
                        "--read-terminal-candidate-recommendations-recommendation-out"
                    ),
                    group_by_option="--read-terminal-candidate-recommendations-group-by",
                    group_column_option=(
                        "--read-terminal-candidate-recommendations-group-column"
                    ),
                    require_recommendation_option=(
                        "--read-terminal-candidate-recommendations-require-recommendation"
                    ),
                    output_stem="read_terminal_candidate",
                    group_columns=["species", "scenario"],
                    branch_min_runs_option=(
                        "--read-terminal-candidate-recommendations-min-runs"
                    ),
                    branch_min_runs="2",
                    branch_min_input_rows_option=(
                        "--read-terminal-candidate-recommendations-min-input-rows"
                    ),
                    branch_min_input_rows="3",
                ),
            )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_branch_variant_plan_panel_args"
                ],
                branch_recommendation_args(
                    recommendations,
                    filter_option=(
                        "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations"
                    ),
                    out_option="--read-terminal-candidate-recommendations-out",
                    recommendation_out_option=(
                        "--read-terminal-candidate-recommendations-recommendation-out"
                    ),
                    group_by_option="--read-terminal-candidate-recommendations-group-by",
                    group_column_option=(
                        "--read-terminal-candidate-recommendations-group-column"
                    ),
                    require_recommendation_option=(
                        "--read-terminal-candidate-recommendations-require-recommendation"
                    ),
                    output_stem="read_terminal_candidate",
                    group_columns=["species", "scenario"],
                    variant_plan_option=(
                        "--read-terminal-candidate-recommendations-variant-plan-out"
                    ),
                    branch_min_runs_option=(
                        "--read-terminal-candidate-recommendations-min-runs"
                    ),
                    branch_min_runs="2",
                    branch_min_input_rows_option=(
                        "--read-terminal-candidate-recommendations-min-input-rows"
                    ),
                    branch_min_input_rows="3",
                ),
            )
            self.assertEqual(
                arabidopsis_recommendation["next_branch_replay_panel_args"],
                branch_replay_args(
                    recommendations,
                    output_stem="read_terminal_candidate",
                    recommendation_out_option=(
                        "--read-terminal-candidate-recommendations-recommendation-out"
                    ),
                    filter_option=(
                        "--variant-delta-filter-to-read-terminal-candidate-recommendations"
                    ),
                ),
            )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_branch_strict_delta_filter_args"
                ],
                branch_strict_delta_filter_args(
                    recommendations,
                    output_stem="read_terminal_candidate",
                    stage="read_terminal_candidate_recommendations",
                ),
            )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_applied_replacement_panel_filter_args"
                ],
                f"--partial-completion-plan-summary-recommendation-in {recommendations} "
                "--read-terminal-applied-replacement-signals-filter-to-partial-completion-plan-recommendations",
            )
            self.assertEqual(
                arabidopsis_recommendation["next_guard_effect_panel_filter_args"],
                f"--partial-completion-plan-summary-recommendation-in {recommendations} "
                "--read-terminal-guard-effects-filter-to-partial-completion-plan-recommendations",
            )
            self.assertEqual(
                arabidopsis_recommendation["next_terminal_extend_panel_filter_args"],
                f"--partial-completion-plan-summary-recommendation-in {recommendations} "
                "--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations "
                "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation "
                "terminal-extension-or-overlap",
            )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_terminal_extend_calibration_panel_args"
                ],
                f"--partial-completion-plan-summary-recommendation-in {recommendations} "
                "--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations "
                f"--read-terminal-extend-calibration-out-prefix "
                f"{recommendations.with_suffix('')}.terminal_extend_calibration "
                "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation "
                "terminal-extension-or-overlap",
            )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_terminal_extend_calibration_out_prefix"
                ],
                terminal_extend_calibration_prefix(recommendations),
            )
            for column, suffix in TERMINAL_EXTEND_CALIBRATION_OUTPUT_COLUMNS:
                self.assertEqual(
                    arabidopsis_recommendation[column],
                    terminal_extend_calibration_path(recommendations, suffix),
                )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_terminal_extend_calibration_compare_variant_plan_args"
                ],
                terminal_extend_calibration_compare_variant_plan_args(
                    recommendations
                ),
            )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_terminal_extend_calibration_strict_delta_out"
                ],
                terminal_extend_calibration_strict_delta_path(recommendations),
            )
            for (
                _branch,
                column,
                suffix,
            ) in TERMINAL_EXTEND_CALIBRATION_BRANCH_STRICT_DELTA_COLUMNS:
                self.assertEqual(
                    arabidopsis_recommendation[column],
                    terminal_extend_calibration_path(recommendations, suffix),
                )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_terminal_extend_calibration_strict_delta_filter_args"
                ],
                terminal_extend_calibration_strict_delta_filter_args(recommendations),
            )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_terminal_extend_calibration_replay_panel_args"
                ],
                terminal_extend_calibration_replay_panel_args(recommendations),
            )
            for branch, column in TERMINAL_EXTEND_CALIBRATION_REPLAY_BRANCH_COLUMNS:
                self.assertEqual(
                    arabidopsis_recommendation[column],
                    terminal_extend_calibration_branch_replay_panel_args(
                        recommendations,
                        branch,
                    ),
                )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_post_prefix_graft_compare_variant"
                ],
                post_prefix_graft_compare_variant(
                    "species=arabidopsis,scenario=degraded"
                ),
            )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_post_prefix_graft_variant_plan_out"
                ],
                post_prefix_graft_variant_plan_path(recommendations),
            )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_post_prefix_graft_strict_delta_out"
                ],
                post_prefix_graft_strict_delta_path(recommendations),
            )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_post_prefix_graft_variant_plan_panel_args"
                ],
                post_prefix_graft_variant_plan_args(
                    recommendations,
                    post_prefix_base,
                    required_report_sum=[post_prefix_required_report],
                    required_eval_sum_delta=[post_prefix_required_eval],
                    candidate_delta_gate=[post_prefix_candidate_gate],
                    required_summary_sum_delta=[post_prefix_required_summary],
                ),
            )
            self.assertEqual(
                arabidopsis_recommendation[
                    "next_post_prefix_graft_replay_panel_args"
                ],
                post_prefix_graft_replay_args(
                    recommendations,
                    "species=arabidopsis,scenario=degraded",
                ),
            )
            self.assertEqual(
                arabidopsis_recommendation["required_report_sum"],
                "component_path_read_terminal_extended_paths>=1",
            )
            self.assertEqual(
                arabidopsis_recommendation["candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                arabidopsis_recommendation["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                arabidopsis_recommendation["required_eval_sum_delta"],
                (
                    "interval_covered_75_recall>=0;"
                    f"{recommendation_required_eval};{coverage_gap_gate}"
                ),
            )
            self.assertEqual(
                arabidopsis_recommendation["next_recommendation_stage"],
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                arabidopsis_recommendation["next_required_report_sum"],
                "component_path_read_terminal_extended_paths>=1",
            )

    def test_can_filter_direct_plans_and_fail_on_missing_summary_plan(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            write_tsv(
                plan,
                [
                    plan_row(
                        family="extend",
                        bucket="terminal_extend",
                        action="extend_right",
                        side="right",
                    ),
                    plan_row(
                        family="stitch_bridge",
                        bucket="stitch_bridge",
                        action="stitch_or_bridge_internal",
                        side="internal",
                    ),
                ],
            )
            out = root / "direct.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    f"direct={plan}",
                    "--out",
                    str(out),
                    "--completion-family",
                    "extend",
                ],
                check=True,
            )

            direct_rows = read_tsv(out)
            self.assertEqual(len(direct_rows), 1)
            self.assertEqual(direct_rows[0]["group"], "all")
            self.assertEqual(direct_rows[0]["completion_bucket"], "terminal_extend")

            no_recommendation = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    f"direct={plan}",
                    "--out",
                    str(root / "no_recommendation.tsv"),
                    "--completion-family",
                    "recover_missing_kmer",
                    "--require-recommendation",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(no_recommendation.returncode, 0)
            self.assertIn(
                "no partial-completion plan recommendation available",
                no_recommendation.stderr,
            )

            missing_summary = root / "summary.tsv"
            write_tsv(missing_summary, [summary_row("arabidopsis", "seed1", "missing.tsv")])
            failed = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(missing_summary),
                    "--out",
                    str(root / "missing.aggregate.tsv"),
                    "--fail-on-missing",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn("missing partial-completion plan", failed.stderr)

    def test_recommendation_evidence_floors_select_top_passing_plan(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            write_tsv(
                plan,
                [
                    plan_row(
                        family="extend",
                        bucket="terminal_extend",
                        action="extend_left",
                        side="left",
                        transcripts="1",
                        high="1",
                        near="1",
                    ),
                    plan_row(
                        family="stitch_bridge",
                        bucket="stitch_bridge",
                        action="stitch_or_bridge_internal",
                        side="internal",
                        transcripts="3",
                        high="3",
                        near="2",
                        internal_gap="360",
                    ),
                ],
            )
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    f"direct={plan}",
                    "--out",
                    str(root / "aggregate.tsv"),
                    "--recommendation-out",
                    str(recommendations),
                    "--min-transcripts",
                    "2",
                    "--min-high-coverage-partial-transcripts",
                    "2",
                    "--min-near-full-partial-transcripts",
                    "1",
                ],
                check=True,
            )

            rows = read_tsv(recommendations)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["recommended"], "true")
            self.assertEqual(rows[0]["recommendation_status"], "recommended")
            self.assertEqual(rows[0]["recommendation_reason"], "rank_2_partial_completion_plan")
            self.assertEqual(rows[0]["completion_bucket"], "stitch_bridge")
            self.assertEqual(rows[0]["summary_filter_group_paths"], str(plan))
            self.assertEqual(rows[0]["summary_filter_group_paths"], rows[0]["source_paths"])
            self.assertEqual(rows[0]["priority_rank"], "2")
            self.assertEqual(rows[0]["next_stage_priority_rank"], "1")
            self.assertEqual(
                rows[0]["next_recommendation_stage"],
                "boundary_join_candidate_sweeps",
            )
            self.assertEqual(
                rows[0]["next_variant_plan_option"],
                "--boundary-join-candidate-sweeps-variant-plan-out",
            )
            self.assertEqual(
                rows[0]["next_partial_filter_option"],
                "--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations",
            )
            self.assertEqual(
                rows[0]["next_required_report_sum"],
                "component_path_boundary_join_patch_paths>=1",
            )
            self.assertEqual(rows[0]["required_report_sum"], "")

            rejected = root / "rejected.tsv"
            failed = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    f"direct={plan}",
                    "--out",
                    str(root / "aggregate.rejected.tsv"),
                    "--recommendation-out",
                    str(rejected),
                    "--min-transcripts",
                    "4",
                    "--require-recommendation",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn("no partial-completion plan recommendation", failed.stderr)
            rejected_rows = read_tsv(rejected)
            self.assertEqual(len(rejected_rows), 1)
            self.assertEqual(rejected_rows[0]["recommended"], "false")
            self.assertEqual(rejected_rows[0]["recommendation_status"], "rejected")
            self.assertIn("transcripts_below_min", rejected_rows[0]["recommendation_reason"])
            self.assertEqual(rejected_rows[0]["summary_filter_group_paths"], str(plan))
            self.assertEqual(
                rejected_rows[0]["summary_filter_group_paths"],
                rejected_rows[0]["source_paths"],
            )
            self.assertEqual(
                rejected_rows[0]["next_summary_filter_group_args"],
                f"--summary-filter-groups {rejected} "
                "--summary-filter-group-next-stage "
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                rejected_rows[0]["next_panel_filter_args"],
                f"--partial-completion-plan-summary-recommendation-in {rejected} "
                "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations",
            )
            rejected_aggregate_out, rejected_rank1_out = branch_output_paths(
                rejected,
                "read_terminal_candidate",
            )
            self.assertEqual(
                rejected_rows[0]["next_branch_aggregate_out"],
                rejected_aggregate_out,
            )
            self.assertEqual(
                rejected_rows[0]["next_branch_rank1_recommendation_out"],
                rejected_rank1_out,
            )
            self.assertEqual(
                rejected_rows[0]["next_branch_variant_plan_out"],
                branch_variant_plan_path(rejected, "read_terminal_candidate"),
            )
            self.assertEqual(
                rejected_rows[0]["next_branch_recommendation_panel_args"],
                branch_recommendation_args(
                    rejected,
                    filter_option=(
                        "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations"
                    ),
                    out_option="--read-terminal-candidate-recommendations-out",
                    recommendation_out_option=(
                        "--read-terminal-candidate-recommendations-recommendation-out"
                    ),
                    group_by_option="--read-terminal-candidate-recommendations-group-by",
                    group_column_option=(
                        "--read-terminal-candidate-recommendations-group-column"
                    ),
                    require_recommendation_option=(
                        "--read-terminal-candidate-recommendations-require-recommendation"
                    ),
                    output_stem="read_terminal_candidate",
                    group_columns=[],
                ),
            )
            self.assertEqual(
                rejected_rows[0]["next_branch_variant_plan_panel_args"],
                branch_recommendation_args(
                    rejected,
                    filter_option=(
                        "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations"
                    ),
                    out_option="--read-terminal-candidate-recommendations-out",
                    recommendation_out_option=(
                        "--read-terminal-candidate-recommendations-recommendation-out"
                    ),
                    group_by_option="--read-terminal-candidate-recommendations-group-by",
                    group_column_option=(
                        "--read-terminal-candidate-recommendations-group-column"
                    ),
                    require_recommendation_option=(
                        "--read-terminal-candidate-recommendations-require-recommendation"
                    ),
                    output_stem="read_terminal_candidate",
                    group_columns=[],
                    variant_plan_option=(
                        "--read-terminal-candidate-recommendations-variant-plan-out"
                    ),
                ),
            )
            self.assertEqual(
                rejected_rows[0]["next_branch_strict_delta_filter_args"],
                branch_strict_delta_filter_args(
                    rejected,
                    output_stem="read_terminal_candidate",
                    stage="read_terminal_candidate_recommendations",
                ),
            )
            self.assertEqual(
                rejected_rows[0]["next_terminal_extend_panel_filter_args"],
                f"--partial-completion-plan-summary-recommendation-in {rejected} "
                "--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations "
                "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation "
                "terminal-extension-or-overlap",
            )
            self.assertEqual(
                rejected_rows[0]["next_terminal_extend_calibration_panel_args"],
                f"--partial-completion-plan-summary-recommendation-in {rejected} "
                "--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations "
                f"--read-terminal-extend-calibration-out-prefix "
                f"{rejected.with_suffix('')}.terminal_extend_calibration "
                "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation "
                "terminal-extension-or-overlap",
            )
            self.assertEqual(
                rejected_rows[0]["next_terminal_extend_calibration_out_prefix"],
                terminal_extend_calibration_prefix(rejected),
            )
            for column, suffix in TERMINAL_EXTEND_CALIBRATION_OUTPUT_COLUMNS:
                self.assertEqual(
                    rejected_rows[0][column],
                    terminal_extend_calibration_path(rejected, suffix),
                )
            self.assertEqual(
                rejected_rows[0][
                    "next_terminal_extend_calibration_compare_variant_plan_args"
                ],
                terminal_extend_calibration_compare_variant_plan_args(rejected),
            )
            self.assertEqual(
                rejected_rows[0][
                    "next_terminal_extend_calibration_strict_delta_out"
                ],
                terminal_extend_calibration_strict_delta_path(rejected),
            )
            for (
                _branch,
                column,
                suffix,
            ) in TERMINAL_EXTEND_CALIBRATION_BRANCH_STRICT_DELTA_COLUMNS:
                self.assertEqual(
                    rejected_rows[0][column],
                    terminal_extend_calibration_path(rejected, suffix),
                )
            self.assertEqual(
                rejected_rows[0][
                    "next_terminal_extend_calibration_strict_delta_filter_args"
                ],
                terminal_extend_calibration_strict_delta_filter_args(rejected),
            )
            self.assertEqual(
                rejected_rows[0][
                    "next_terminal_extend_calibration_replay_panel_args"
                ],
                terminal_extend_calibration_replay_panel_args(rejected),
            )
            for branch, column in TERMINAL_EXTEND_CALIBRATION_REPLAY_BRANCH_COLUMNS:
                self.assertEqual(
                    rejected_rows[0][column],
                    terminal_extend_calibration_branch_replay_panel_args(
                        rejected,
                        branch,
                    ),
                )

    def test_recommendation_can_split_by_next_stage(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            write_tsv(
                plan,
                [
                    plan_row(
                        family="extend",
                        bucket="terminal_extend",
                        action="extend_left",
                        side="left",
                        transcripts="2",
                        terminal_gap="100",
                    ),
                    plan_row(
                        family="extend_then_stitch",
                        bucket="terminal_extend_then_stitch",
                        action="extend_mixed_then_stitch",
                        side="mixed",
                        transcripts="3",
                        terminal_gap="120",
                        internal_gap="80",
                    ),
                    plan_row(
                        family="stitch_bridge",
                        bucket="stitch_bridge",
                        action="stitch_or_bridge_internal",
                        side="internal",
                        transcripts="4",
                        internal_gap="240",
                    ),
                ],
            )
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    f"direct={plan}",
                    "--out",
                    str(root / "aggregate.tsv"),
                    "--recommendation-out",
                    str(recommendations),
                    "--recommendation-required-report-sum",
                    "next",
                    "--recommendation-split-by-next-stage",
                    "--next-branch-min-runs",
                    "2",
                    "--next-branch-min-input-rows",
                    "3",
                    "--require-recommendation",
                ],
                check=True,
            )

            rows = read_tsv(recommendations)
            self.assertEqual(len(rows), 3)
            by_stage = {row["next_recommendation_stage"]: row for row in rows}
            self.assertEqual(
                by_stage["read_terminal_candidate_recommendations"][
                    "completion_family"
                ],
                "extend",
            )
            self.assertEqual(
                by_stage["read_terminal_candidate_recommendations"][
                    "next_stage_priority_rank"
                ],
                "1",
            )
            self.assertEqual(
                by_stage["read_terminal_candidate_recommendations"][
                    "next_replay_phase"
                ],
                "guarded_terminal_extend",
            )
            self.assertEqual(
                by_stage["read_terminal_candidate_recommendations"][
                    "next_replay_order"
                ],
                "1",
            )
            self.assertEqual(
                by_stage["read_terminal_candidate_recommendations"][
                    "required_report_sum"
                ],
                "component_path_read_terminal_extended_paths>=1",
            )
            self.assertEqual(
                by_stage["read_terminal_candidate_recommendations"][
                    "next_summary_filter_group_args"
                ],
                f"--summary-filter-groups {recommendations} "
                "--summary-filter-group-next-stage "
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                by_stage["read_terminal_candidate_recommendations"][
                    "next_post_prefix_graft_variant_plan_out"
                ],
                post_prefix_graft_variant_plan_path(recommendations),
            )
            self.assertEqual(
                by_stage["read_terminal_candidate_recommendations"][
                    "next_post_prefix_graft_variant_plan_panel_args"
                ],
                post_prefix_graft_variant_plan_args(
                    recommendations,
                    DEFAULT_POST_PREFIX_GRAFT_BASE_COMPARE_ARG,
                ),
            )
            self.assertIn(
                "degraded-prefix1-longest-terminal-contained-source",
                by_stage["read_terminal_candidate_recommendations"][
                    "next_post_prefix_graft_variant_plan_panel_args"
                ],
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "completion_family"
                ],
                "extend_then_stitch",
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_stage_priority_rank"
                ],
                "1",
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_replay_phase"
                ],
                "mate_union_stitch",
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_replay_order"
                ],
                "2",
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "required_report_sum"
                ],
                "read_terminal_mate_union_summary_terminal_gap_improved>=1",
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_partial_filter_option"
                ],
                "--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations",
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_panel_filter_args"
                ],
                f"--partial-completion-plan-summary-recommendation-in {recommendations} "
                "--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations",
            )
            mate_union_aggregate_out, mate_union_rank1_out = branch_output_paths(
                recommendations,
                "read_terminal_mate_union",
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_branch_aggregate_out"
                ],
                mate_union_aggregate_out,
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_branch_rank1_recommendation_out"
                ],
                mate_union_rank1_out,
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_branch_variant_plan_out"
                ],
                branch_variant_plan_path(
                    recommendations,
                    "read_terminal_mate_union",
                ),
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_branch_strict_delta_out"
                ],
                branch_strict_delta_path(
                    recommendations,
                    "read_terminal_mate_union",
                ),
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_branch_recommendation_panel_args"
                ],
                branch_recommendation_args(
                    recommendations,
                    filter_option=(
                        "--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations"
                    ),
                    out_option="--read-terminal-mate-union-recommendations-out",
                    recommendation_out_option=(
                        "--read-terminal-mate-union-recommendations-recommendation-out"
                    ),
                    group_by_option="--read-terminal-mate-union-recommendations-group-by",
                    group_column_option=(
                        "--read-terminal-mate-union-recommendations-group-column"
                    ),
                    require_recommendation_option=(
                        "--read-terminal-mate-union-recommendations-require-recommendation"
                    ),
                    output_stem="read_terminal_mate_union",
                    group_columns=[],
                    branch_min_runs_option=(
                        "--read-terminal-mate-union-recommendations-min-runs"
                    ),
                    branch_min_runs="2",
                    branch_min_input_rows_option=(
                        "--read-terminal-mate-union-recommendations-min-input-rows"
                    ),
                    branch_min_input_rows="3",
                ),
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_branch_variant_plan_panel_args"
                ],
                branch_recommendation_args(
                    recommendations,
                    filter_option=(
                        "--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations"
                    ),
                    out_option="--read-terminal-mate-union-recommendations-out",
                    recommendation_out_option=(
                        "--read-terminal-mate-union-recommendations-recommendation-out"
                    ),
                    group_by_option="--read-terminal-mate-union-recommendations-group-by",
                    group_column_option=(
                        "--read-terminal-mate-union-recommendations-group-column"
                    ),
                    require_recommendation_option=(
                        "--read-terminal-mate-union-recommendations-require-recommendation"
                    ),
                    output_stem="read_terminal_mate_union",
                    group_columns=[],
                    variant_plan_option=(
                        "--read-terminal-mate-union-recommendations-variant-plan-out"
                    ),
                    branch_min_runs_option=(
                        "--read-terminal-mate-union-recommendations-min-runs"
                    ),
                    branch_min_runs="2",
                    branch_min_input_rows_option=(
                        "--read-terminal-mate-union-recommendations-min-input-rows"
                    ),
                    branch_min_input_rows="3",
                ),
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_branch_replay_panel_args"
                ],
                branch_replay_args(
                    recommendations,
                    output_stem="read_terminal_mate_union",
                    recommendation_out_option=(
                        "--read-terminal-mate-union-recommendations-recommendation-out"
                    ),
                    filter_option=(
                        "--variant-delta-filter-to-read-terminal-mate-union-recommendations"
                    ),
                ),
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_branch_strict_delta_filter_args"
                ],
                branch_strict_delta_filter_args(
                    recommendations,
                    output_stem="read_terminal_mate_union",
                    stage="read_terminal_mate_union_recommendations",
                ),
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_terminal_extend_panel_filter_args"
                ],
                "",
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_terminal_extend_calibration_panel_args"
                ],
                "",
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_terminal_extend_calibration_out_prefix"
                ],
                "",
            )
            for column, _suffix in TERMINAL_EXTEND_CALIBRATION_OUTPUT_COLUMNS:
                self.assertEqual(
                    by_stage["read_terminal_mate_union_recommendations"][column],
                    "",
                )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_terminal_extend_calibration_compare_variant_plan_args"
                ],
                "",
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_terminal_extend_calibration_strict_delta_out"
                ],
                "",
            )
            for (
                _branch,
                column,
                _suffix,
            ) in TERMINAL_EXTEND_CALIBRATION_BRANCH_STRICT_DELTA_COLUMNS:
                self.assertEqual(
                    by_stage["read_terminal_mate_union_recommendations"][column],
                    "",
                )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_terminal_extend_calibration_strict_delta_filter_args"
                ],
                "",
            )
            self.assertEqual(
                by_stage["read_terminal_mate_union_recommendations"][
                    "next_terminal_extend_calibration_replay_panel_args"
                ],
                "",
            )
            for _branch, column in TERMINAL_EXTEND_CALIBRATION_REPLAY_BRANCH_COLUMNS:
                self.assertEqual(
                    by_stage["read_terminal_mate_union_recommendations"][column],
                    "",
                )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"]["completion_family"],
                "stitch_bridge",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"]["priority_rank"],
                "3",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"]["next_stage_priority_rank"],
                "1",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"]["next_replay_phase"],
                "boundary_join_bridge",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"]["next_replay_order"],
                "3",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"]["required_report_sum"],
                "component_path_boundary_join_patch_paths>=1",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"]["next_partial_filter_option"],
                "--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"]["next_panel_filter_args"],
                f"--partial-completion-plan-summary-recommendation-in {recommendations} "
                "--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations",
            )
            boundary_aggregate_out, boundary_rank1_out = branch_output_paths(
                recommendations,
                "boundary_join_candidate",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_branch_aggregate_out"
                ],
                boundary_aggregate_out,
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_branch_rank1_recommendation_out"
                ],
                boundary_rank1_out,
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_branch_variant_plan_out"
                ],
                "",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_branch_strict_delta_out"
                ],
                "",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_branch_recommendation_panel_args"
                ],
                branch_recommendation_args(
                    recommendations,
                    filter_option=(
                        "--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations"
                    ),
                    out_option="--boundary-join-candidate-sweeps-out",
                    recommendation_out_option=(
                        "--boundary-join-candidate-sweeps-recommendation-out"
                    ),
                    group_by_option="--boundary-join-candidate-sweeps-group-by",
                    group_column_option="--boundary-join-candidate-sweeps-group-column",
                    require_recommendation_option=(
                        "--boundary-join-candidate-sweeps-require-recommendation"
                    ),
                    output_stem="boundary_join_candidate",
                    group_columns=[],
                    branch_min_runs_option="--boundary-join-candidate-sweeps-min-runs",
                    branch_min_runs="2",
                    branch_min_input_rows_option=(
                        "--boundary-join-candidate-sweeps-min-input-rows"
                    ),
                    branch_min_input_rows="3",
                ),
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_branch_variant_plan_panel_args"
                ],
                "",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_branch_replay_panel_args"
                ],
                "",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_branch_strict_delta_filter_args"
                ],
                branch_strict_delta_filter_args(
                    recommendations,
                    output_stem="boundary_join_candidate",
                    stage="boundary_join_candidate_sweeps",
                ),
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_terminal_extend_panel_filter_args"
                ],
                "",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_terminal_extend_calibration_panel_args"
                ],
                "",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_terminal_extend_calibration_out_prefix"
                ],
                "",
            )
            for column, _suffix in TERMINAL_EXTEND_CALIBRATION_OUTPUT_COLUMNS:
                self.assertEqual(
                    by_stage["boundary_join_candidate_sweeps"][column],
                    "",
                )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_terminal_extend_calibration_compare_variant_plan_args"
                ],
                "",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_terminal_extend_calibration_strict_delta_out"
                ],
                "",
            )
            for (
                _branch,
                column,
                _suffix,
            ) in TERMINAL_EXTEND_CALIBRATION_BRANCH_STRICT_DELTA_COLUMNS:
                self.assertEqual(
                    by_stage["boundary_join_candidate_sweeps"][column],
                    "",
                )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_terminal_extend_calibration_strict_delta_filter_args"
                ],
                "",
            )
            self.assertEqual(
                by_stage["boundary_join_candidate_sweeps"][
                    "next_terminal_extend_calibration_replay_panel_args"
                ],
                "",
            )
            for _branch, column in TERMINAL_EXTEND_CALIBRATION_REPLAY_BRANCH_COLUMNS:
                self.assertEqual(
                    by_stage["boundary_join_candidate_sweeps"][column],
                    "",
                )

    def test_empty_post_prefix_base_compare_arg_suppresses_handoff(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            write_tsv(
                plan,
                [
                    plan_row(
                        family="extend",
                        bucket="terminal_extend",
                        action="extend_left",
                        side="left",
                        transcripts="2",
                    )
                ],
            )
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    f"direct={plan}",
                    "--out",
                    str(root / "aggregate.tsv"),
                    "--recommendation-out",
                    str(recommendations),
                    "--post-prefix-graft-base-compare-arg",
                    "",
                    "--require-recommendation",
                ],
                check=True,
            )

            row = read_tsv(recommendations)[0]
            self.assertEqual(row["recommended"], "true")
            self.assertEqual(row["next_post_prefix_graft_variant_plan_out"], "")
            self.assertEqual(row["next_post_prefix_graft_variant_plan_panel_args"], "")
            self.assertEqual(row["next_post_prefix_graft_replay_panel_args"], "")

    def test_terminal_extend_handoff_relation_guard_can_be_disabled(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            write_tsv(
                plan,
                [
                    plan_row(
                        family="extend",
                        bucket="terminal_extend",
                        action="extend_left",
                        side="left",
                        transcripts="2",
                    )
                ],
            )
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    f"direct={plan}",
                    "--out",
                    str(root / "aggregate.tsv"),
                    "--recommendation-out",
                    str(recommendations),
                    "--next-branch-read-terminal-candidate-relation-guard",
                    "any",
                    "--require-recommendation",
                ],
                check=True,
            )

            row = read_tsv(recommendations)[0]
            guard_flag = (
                "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation"
            )
            self.assertNotIn(guard_flag, row["next_branch_recommendation_panel_args"])
            self.assertNotIn(guard_flag, row["next_branch_variant_plan_panel_args"])
            self.assertNotIn(guard_flag, row["next_terminal_extend_panel_filter_args"])
            self.assertNotIn(
                guard_flag,
                row["next_terminal_extend_calibration_panel_args"],
            )

    def test_can_filter_by_next_recommendation_stage(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            write_tsv(
                plan,
                [
                    plan_row(
                        family="extend",
                        bucket="terminal_extend",
                        action="extend_left",
                        side="left",
                        transcripts="2",
                    ),
                    plan_row(
                        family="extend_then_stitch",
                        bucket="terminal_extend_then_stitch",
                        action="extend_mixed_then_stitch",
                        side="mixed",
                        transcripts="3",
                    ),
                    plan_row(
                        family="stitch_bridge",
                        bucket="stitch_bridge",
                        action="stitch_or_bridge_internal",
                        side="internal",
                        transcripts="4",
                    ),
                ],
            )
            out = root / "aggregate.tsv"
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    f"direct={plan}",
                    "--out",
                    str(out),
                    "--recommendation-out",
                    str(recommendations),
                    "--next-recommendation-stage",
                    "boundary_join_candidate_sweeps",
                    "--require-recommendation",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["completion_family"], "stitch_bridge")
            self.assertEqual(
                rows[0]["next_recommendation_stage"],
                "boundary_join_candidate_sweeps",
            )
            self.assertEqual(rows[0]["priority_rank"], "1")
            self.assertEqual(rows[0]["next_stage_priority_rank"], "1")

            recommendation_rows = read_tsv(recommendations)
            self.assertEqual(len(recommendation_rows), 1)
            self.assertEqual(recommendation_rows[0]["recommended"], "true")
            self.assertEqual(
                recommendation_rows[0]["next_variant_plan_option"],
                "--boundary-join-candidate-sweeps-variant-plan-out",
            )
            self.assertEqual(
                recommendation_rows[0]["next_partial_filter_option"],
                "--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations",
            )

    def test_boundary_variant_plan_handoff_requires_base_compare_arg(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            write_tsv(
                plan,
                [
                    plan_row(
                        family="stitch_bridge",
                        bucket="stitch_bridge",
                        action="stitch_or_bridge_internal",
                        side="internal",
                        transcripts="4",
                        internal_gap="240",
                    )
                ],
            )
            recommendations = root / "recommendations.tsv"
            base_compare_arg = (
                "--mintx-component-boundary-join-max-patches 8 "
                "--mintx-component-boundary-join-min-local-fit-abundance-fraction 0"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    str(plan),
                    "--out",
                    str(root / "aggregate.tsv"),
                    "--recommendation-out",
                    str(recommendations),
                    "--boundary-join-candidate-sweeps-base-compare-arg",
                    base_compare_arg,
                    "--require-recommendation",
                ],
                check=True,
            )

            rows = read_tsv(recommendations)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["completion_family"], "stitch_bridge")
            self.assertEqual(
                row["next_branch_variant_plan_out"],
                branch_variant_plan_path(recommendations, "boundary_join_candidate"),
            )
            self.assertEqual(
                row["next_branch_strict_delta_out"],
                branch_strict_delta_path(recommendations, "boundary_join_candidate"),
            )
            self.assertEqual(
                row["next_branch_variant_plan_panel_args"],
                branch_recommendation_args(
                    recommendations,
                    filter_option=(
                        "--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations"
                    ),
                    out_option="--boundary-join-candidate-sweeps-out",
                    recommendation_out_option=(
                        "--boundary-join-candidate-sweeps-recommendation-out"
                    ),
                    group_by_option="--boundary-join-candidate-sweeps-group-by",
                    group_column_option="--boundary-join-candidate-sweeps-group-column",
                    require_recommendation_option=(
                        "--boundary-join-candidate-sweeps-require-recommendation"
                    ),
                    output_stem="boundary_join_candidate",
                    group_columns=[],
                    variant_plan_option="--boundary-join-candidate-sweeps-variant-plan-out",
                    base_compare_arg=base_compare_arg,
                ),
            )
            self.assertEqual(
                row["next_branch_replay_panel_args"],
                branch_replay_args(
                    recommendations,
                    output_stem="boundary_join_candidate",
                    recommendation_out_option=(
                        "--boundary-join-candidate-sweeps-recommendation-out"
                    ),
                    filter_option=(
                        "--variant-delta-filter-to-boundary-join-candidate-sweep-recommendations"
                    ),
                    base_compare_arg=base_compare_arg,
                ),
            )

    def test_rejects_unknown_next_recommendation_stage(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            write_tsv(
                plan,
                [
                    plan_row(
                        family="extend",
                        bucket="terminal_extend",
                        action="extend_left",
                        side="left",
                    )
                ],
            )

            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    f"direct={plan}",
                    "--out",
                    str(root / "aggregate.tsv"),
                    "--next-recommendation-stage",
                    "typo_stage",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("invalid choice", result.stderr)


def summary_row(species: str, seed: str, plan: str) -> dict[str, str]:
    return {
        "tool": "mintx",
        "status": "ok",
        "species": species,
        "scenario": "degraded",
        "seed": seed,
        "recall_failure_summary_status": "ok",
        "recall_failure_opportunity_plan": plan,
    }


def plan_row(
    *,
    family: str,
    bucket: str,
    action: str,
    side: str,
    transcripts: str = "1",
    high: str = "1",
    near: str = "0",
    full_kmer: str = "0",
    terminal_gap: str = "0",
    internal_gap: str = "0",
    interval: str = "0.75",
    gate: str = "",
    required_eval: str = "",
    required_summary: str = "",
) -> dict[str, str]:
    backlog_metric = gate.split("<=", 1)[0] if gate else f"recall_failure_completion_{bucket}_transcripts"
    return {
        "completion_family": family,
        "completion_bucket": bucket,
        "primary_completion_action": action,
        "missing_side": side,
        "priority_rank": "1",
        "transcripts": transcripts,
        "high_coverage_partial_transcripts": high,
        "near_full_partial_transcripts": near,
        "full_kmer_transcripts": full_kmer,
        "hit_contigs_sum": transcripts,
        "fragment_count_sum": transcripts,
        "expression_weight_sum": transcripts,
        "total_uncovered_bases": str(int(float(terminal_gap)) + int(float(internal_gap))),
        "total_terminal_gap_bases": terminal_gap,
        "total_internal_gap_bases": internal_gap,
        "mean_interval_coverage": interval,
        "mean_kmer_coverage": interval,
        "mean_uncovered_bases": "0",
        "mean_terminal_gap_bases": "0",
        "mean_internal_gap_bases": "0",
        "backlog_metric": backlog_metric,
        "required_eval_sum_delta": required_eval,
        "candidate_delta_gate": gate or f"{backlog_metric}<=-1",
        "required_summary_sum_delta": required_summary,
        "suggested_next_step": "source_terminal_extend" if family == "extend" else "internal_stitch_or_bridge",
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def branch_recommendation_args(
    recommendations: Path,
    *,
    filter_option: str,
    out_option: str,
    recommendation_out_option: str,
    group_by_option: str,
    group_column_option: str,
    require_recommendation_option: str,
    output_stem: str,
    group_columns: list[str],
    variant_plan_option: str = "",
    base_compare_arg: str = "",
    branch_min_runs_option: str = "",
    branch_min_runs: str = "",
    branch_min_input_rows_option: str = "",
    branch_min_input_rows: str = "",
    read_terminal_relation_guard: str = "terminal-extension-or-overlap",
) -> str:
    aggregate_out, rank1_out = branch_output_paths(recommendations, output_stem)
    tokens = [
        "--partial-completion-plan-summary-recommendation-in",
        str(recommendations),
        filter_option,
        out_option,
        aggregate_out,
        recommendation_out_option,
        rank1_out,
    ]
    if variant_plan_option:
        tokens.extend(
            [
                variant_plan_option,
                branch_variant_plan_path(recommendations, output_stem),
            ]
        )
        if base_compare_arg:
            tokens.extend(
                [
                    "--boundary-join-candidate-sweeps-base-compare-arg",
                    base_compare_arg,
                ]
            )
    if output_stem == "read_terminal_candidate" and read_terminal_relation_guard != "any":
        tokens.extend(
            [
                "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation",
                read_terminal_relation_guard,
            ]
        )
    if group_columns:
        tokens.extend([group_by_option, "columns"])
        for column in group_columns:
            tokens.extend([group_column_option, column])
    else:
        tokens.extend([group_by_option, "all"])
    if branch_min_runs_option and branch_min_runs:
        tokens.extend([branch_min_runs_option, branch_min_runs])
    if branch_min_input_rows_option and branch_min_input_rows:
        tokens.extend([branch_min_input_rows_option, branch_min_input_rows])
    tokens.append(require_recommendation_option)
    return shlex.join(tokens)


def branch_output_paths(
    recommendations: Path,
    output_stem: str,
) -> tuple[str, str]:
    output_prefix = f"{recommendations.with_suffix('')}.{output_stem}"
    return f"{output_prefix}.tsv", f"{output_prefix}.rank1.tsv"


def branch_variant_plan_path(
    recommendations: Path,
    output_stem: str,
) -> str:
    output_prefix = f"{recommendations.with_suffix('')}.{output_stem}"
    return f"{output_prefix}.variant_plan.tsv"


def branch_strict_delta_path(
    recommendations: Path,
    output_stem: str,
) -> str:
    output_prefix = f"{recommendations.with_suffix('')}.{output_stem}"
    return f"{output_prefix}.strict_delta.tsv"


def terminal_extend_calibration_prefix(recommendations: Path) -> str:
    return f"{recommendations.with_suffix('')}.terminal_extend_calibration"


def terminal_extend_calibration_path(recommendations: Path, suffix: str) -> str:
    return f"{terminal_extend_calibration_prefix(recommendations)}{suffix}"


def terminal_extend_calibration_strict_delta_path(recommendations: Path) -> str:
    return f"{terminal_extend_calibration_prefix(recommendations)}.strict_delta.tsv"


def terminal_extend_calibration_compare_variant_plan_args(
    recommendations: Path,
) -> str:
    prefix = terminal_extend_calibration_prefix(recommendations)
    return shlex.join(
        [
            "--compare-variant-plan",
            f"{prefix}.candidate.variant_plan.tsv",
            "--compare-variant-plan",
            f"{prefix}.replacement.variant_plan.tsv",
            "--compare-variant-plan",
            f"{prefix}.guard.variant_plan.tsv",
        ]
    )


def terminal_extend_calibration_strict_delta_filter_args(
    recommendations: Path,
) -> str:
    prefix = terminal_extend_calibration_prefix(recommendations)
    return shlex.join(
        [
            "--summary-filter-groups",
            f"{prefix}.candidate.rank1.tsv",
            "--summary-filter-groups",
            f"{prefix}.replacement.rank1.tsv",
            "--summary-filter-groups",
            f"{prefix}.guard.recommendations.tsv",
            "--summary-filter-group-next-stage",
            "read_terminal_candidate_recommendations",
        ]
    )


def terminal_extend_calibration_replay_panel_args(
    recommendations: Path,
) -> str:
    prefix = terminal_extend_calibration_prefix(recommendations)
    return shlex.join(
        [
            "--compare-variant",
            "default",
            "",
            "--compare-variant-plan",
            f"{prefix}.candidate.variant_plan.tsv",
            "--compare-variant-plan",
            f"{prefix}.replacement.variant_plan.tsv",
            "--compare-variant-plan",
            f"{prefix}.guard.variant_plan.tsv",
            "--read-terminal-candidate-recommendations-recommendation-out",
            f"{prefix}.candidate.rank1.tsv",
            "--read-terminal-applied-replacement-signals-recommendation-out",
            f"{prefix}.replacement.rank1.tsv",
            "--read-terminal-guard-effects-recommendation-out",
            f"{prefix}.guard.recommendations.tsv",
            "--variant-delta-filter-to-read-terminal-extend-calibration-recommendations",
            "--variant-delta-out",
            f"{prefix}.strict_delta.tsv",
        ]
    )


def terminal_extend_calibration_branch_replay_panel_args(
    recommendations: Path,
    branch: str,
) -> str:
    prefix = terminal_extend_calibration_prefix(recommendations)
    branches = {
        "candidate": (
            ".candidate.variant_plan.tsv",
            "--read-terminal-candidate-recommendations-recommendation-out",
            ".candidate.rank1.tsv",
            "--variant-delta-filter-to-read-terminal-candidate-recommendations",
            ".candidate.strict_delta.tsv",
        ),
        "replacement": (
            ".replacement.variant_plan.tsv",
            "--read-terminal-applied-replacement-signals-recommendation-out",
            ".replacement.rank1.tsv",
            "--variant-delta-filter-to-read-terminal-applied-replacement-signal-recommendations",
            ".replacement.strict_delta.tsv",
        ),
        "guard": (
            ".guard.variant_plan.tsv",
            "--read-terminal-guard-effects-recommendation-out",
            ".guard.recommendations.tsv",
            "--variant-delta-filter-to-read-terminal-guard-effects-recommendations",
            ".guard.strict_delta.tsv",
        ),
    }
    (
        variant_plan_suffix,
        recommendation_option,
        recommendation_suffix,
        strict_delta_filter_option,
        strict_delta_suffix,
    ) = branches[branch]
    return shlex.join(
        [
            "--compare-variant",
            "default",
            "",
            "--compare-variant-plan",
            f"{prefix}{variant_plan_suffix}",
            recommendation_option,
            f"{prefix}{recommendation_suffix}",
            strict_delta_filter_option,
            "--variant-delta-out",
            f"{prefix}{strict_delta_suffix}",
        ]
    )


def post_prefix_graft_variant_plan_path(recommendations: Path) -> str:
    return f"{recommendations.with_suffix('')}.post_prefix_graft.variant_plan.tsv"


def post_prefix_graft_strict_delta_path(recommendations: Path) -> str:
    return f"{recommendations.with_suffix('')}.post_prefix_graft.strict_delta.tsv"


def post_prefix_graft_variant_plan_args(
    recommendations: Path,
    base_compare_arg: str,
    *,
    required_report_sum: list[str] | None = None,
    required_eval_sum_delta: list[str] | None = None,
    candidate_delta_gate: list[str] | None = None,
    required_summary_sum_delta: list[str] | None = None,
) -> str:
    tokens = [
        "--partial-completion-plan-summary-recommendation-in",
        str(recommendations),
        "--post-prefix-graft-variant-plan-out",
        post_prefix_graft_variant_plan_path(recommendations),
        "--post-prefix-graft-base-compare-arg",
        base_compare_arg,
        "--post-prefix-graft-min-anchor-bases",
        "80",
        "--post-prefix-graft-min-added-bases",
        "80",
        "--post-prefix-graft-max-patches",
        "8",
        "--post-prefix-graft-min-replaced-sources",
        "2",
        "--post-prefix-graft-min-contained-records",
        "3",
        "--post-prefix-graft-variant-plan-filter-to-partial-completion-plan-recommendations",
        "--post-prefix-graft-variant-plan-require-recommendation",
    ]
    for value in required_report_sum or []:
        tokens.extend(["--post-prefix-graft-required-report-sum", value])
    for value in required_eval_sum_delta or []:
        tokens.extend(["--post-prefix-graft-required-eval-sum-delta", value])
    for value in candidate_delta_gate or []:
        tokens.extend(["--post-prefix-graft-candidate-delta-gate", value])
    for value in required_summary_sum_delta or []:
        tokens.extend(["--post-prefix-graft-required-summary-sum-delta", value])
    return shlex.join(tokens)


def post_prefix_graft_compare_variant(group: str) -> str:
    group_label = group.replace("=", "_").replace(",", "_").replace("|", "_")
    return f"postprefix_a80_add80_max8_r2_c3_{group_label}"


def post_prefix_graft_replay_args(recommendations: Path, group: str) -> str:
    return shlex.join(
        [
            "--compare-variant",
            "default",
            "",
            "--compare-variant-plan",
            post_prefix_graft_variant_plan_path(recommendations),
            "--variant-delta-new",
            post_prefix_graft_compare_variant(group),
            "--variant-delta-summary-filter-groups",
            post_prefix_graft_variant_plan_path(recommendations),
            "--variant-delta-summary-filter-group-next-stage",
            "read_terminal_candidate_recommendations",
            "--variant-delta-require-summary-filter-group-candidate-delta-gates",
            "--variant-delta-out",
            post_prefix_graft_strict_delta_path(recommendations),
        ]
    )


def branch_replay_args(
    recommendations: Path,
    *,
    output_stem: str,
    recommendation_out_option: str,
    filter_option: str,
    base_compare_arg: str = "",
) -> str:
    _aggregate_out, rank1_out = branch_output_paths(recommendations, output_stem)
    tokens = [
        "--compare-variant",
        "default",
        "",
        "--compare-variant-plan",
        branch_variant_plan_path(recommendations, output_stem),
        recommendation_out_option,
        rank1_out,
        filter_option,
        "--variant-delta-out",
        branch_strict_delta_path(recommendations, output_stem),
    ]
    if base_compare_arg:
        tokens.extend(
            [
                "--boundary-join-candidate-sweeps-base-compare-arg",
                base_compare_arg,
            ]
        )
    return shlex.join(tokens)


def branch_strict_delta_filter_args(
    recommendations: Path,
    *,
    output_stem: str,
    stage: str,
) -> str:
    _aggregate_out, rank1_out = branch_output_paths(recommendations, output_stem)
    return (
        f"--summary-filter-groups {rank1_out} "
        f"--summary-filter-group-next-stage {stage}"
    )


if __name__ == "__main__":
    unittest.main()
