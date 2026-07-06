#!/usr/bin/env python3
"""Tests for summarize_read_terminal_mate_union_recommendations.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_read_terminal_mate_union_recommendations.py")


class SummarizeReadTerminalMateUnionRecommendationsTest(unittest.TestCase):
    def test_aggregates_panel_recommendations_by_summary_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            recs = root / "recommendations"
            recs.mkdir()
            write_tsv(
                recs / "arabidopsis.seed1.tsv",
                [
                    recommendation_row(
                        rows="2",
                        unique_candidate_sequences="2",
                        candidate_truth_evaluated="2",
                        candidate_truth_supported="2",
                        candidate_contains_truth="1",
                        candidate_contains_component_records_max="2",
                        candidate_contains_extra_component_records_max="1",
                        candidate_contains_component_records_median="1.5",
                        candidate_contains_extra_component_records_median="0.5",
                        candidate_bridge_evidence_bases_max="80",
                        candidate_bridge_evidence_bases_median="60",
                        candidate_contains_component_anchor_score_max="160",
                        candidate_contains_component_anchor_score_median="90",
                        candidate_contains_extra_anchor_score_max="80",
                        candidate_contains_extra_anchor_score_median="40",
                        extra_candidate_rows="1",
                        extra_candidate_truth_evaluated="1",
                        extra_candidate_truth_supported="1",
                        extra_candidate_truth_uncontained="0",
                        extra_truth_class_improved="1",
                        extra_terminal_path_candidate_rows="1",
                        extra_terminal_path_candidate_truth_evaluated="1",
                        extra_terminal_path_candidate_truth_supported="1",
                        extra_terminal_path_candidate_truth_uncontained="0",
                        extra_terminal_path_truth_class_improved="1",
                        extra_terminal_path_terminal_gap_improved="1",
                        extra_terminal_path_terminal_gap_delta_evaluated="1",
                        extra_one_ended_path_candidate_rows="1",
                        extra_one_ended_path_candidate_truth_evaluated="1",
                        extra_one_ended_path_candidate_truth_supported="1",
                        extra_one_ended_path_candidate_truth_uncontained="0",
                        extra_one_ended_path_truth_class_improved="1",
                        extra_one_ended_path_terminal_gap_improved="1",
                        extra_one_ended_path_terminal_gap_delta_evaluated="1",
                        extra_one_ended_path_coverage_improved="1",
                        extra_one_ended_path_coverage_delta_evaluated="1",
                        extra_one_ended_path_same_truth_hit="1",
                        extra_one_ended_path_truth_hit_evaluated="1",
                        extra_one_ended_path_branch_risk_rows="1",
                        extra_one_ended_path_branch_risk_divergence_units_median="2",
                        extra_one_ended_path_branch_risk_divergence_units_max="2",
                        extra_one_ended_path_branch_risk_source_unique_units_max="1",
                        extra_one_ended_path_branch_risk_mate_unique_units_max="1",
                        extra_one_ended_path_branch_risk_extra_anchor_score_max="85",
                        one_ended_branch_risk_rescue_rows="1",
                        one_ended_branch_risk_rescue_candidate_truth_supported="1",
                        one_ended_branch_risk_rescue_truth_class_improved="1",
                        one_ended_branch_risk_rescue_coverage_improved="1",
                        one_ended_branch_risk_rescue_divergence_units_median="2",
                        one_ended_branch_risk_rescue_divergence_units_max="2",
                        truth_class_improved="1",
                        terminal_gap_improved="1",
                        terminal_gap_delta_evaluated="2",
                        coverage_delta_median="0.04",
                        candidate_delta_gate=(
                            "recall_failure_completion_extend_then_stitch_transcripts<=-1"
                        ),
                        required_eval_sum_delta="interval_covered_75_recall>=0",
                    )
                ],
            )
            write_tsv(
                recs / "arabidopsis.seed2.tsv",
                [
                    recommendation_row(
                        rows="3",
                        unique_candidate_sequences="3",
                        candidate_truth_evaluated="3",
                        candidate_truth_supported="3",
                        candidate_contains_truth="1",
                        candidate_contains_component_records_max="3",
                        candidate_contains_extra_component_records_max="2",
                        candidate_contains_component_records_median="2.5",
                        candidate_contains_extra_component_records_median="1.5",
                        candidate_bridge_evidence_bases_max="90",
                        candidate_bridge_evidence_bases_median="70",
                        candidate_contains_component_anchor_score_max="270",
                        candidate_contains_component_anchor_score_median="175",
                        candidate_contains_extra_anchor_score_max="180",
                        candidate_contains_extra_anchor_score_median="90",
                        extra_candidate_rows="2",
                        extra_candidate_truth_evaluated="2",
                        extra_candidate_truth_supported="2",
                        extra_candidate_truth_uncontained="0",
                        extra_truth_class_improved="2",
                        extra_terminal_path_candidate_rows="1",
                        extra_terminal_path_candidate_truth_evaluated="1",
                        extra_terminal_path_candidate_truth_supported="1",
                        extra_terminal_path_candidate_truth_uncontained="0",
                        extra_terminal_path_truth_class_improved="1",
                        extra_terminal_path_terminal_gap_improved="1",
                        extra_terminal_path_terminal_gap_delta_evaluated="1",
                        extra_one_ended_path_candidate_rows="1",
                        extra_one_ended_path_candidate_truth_evaluated="1",
                        extra_one_ended_path_candidate_truth_supported="1",
                        extra_one_ended_path_candidate_truth_uncontained="0",
                        extra_one_ended_path_truth_class_improved="1",
                        extra_one_ended_path_terminal_gap_improved="1",
                        extra_one_ended_path_terminal_gap_delta_evaluated="1",
                        extra_one_ended_path_coverage_improved="1",
                        extra_one_ended_path_coverage_delta_evaluated="1",
                        extra_one_ended_path_same_truth_hit="1",
                        extra_one_ended_path_truth_hit_evaluated="1",
                        extra_one_ended_path_branch_risk_rows="1",
                        extra_one_ended_path_branch_risk_divergence_units_median="4",
                        extra_one_ended_path_branch_risk_divergence_units_max="4",
                        extra_one_ended_path_branch_risk_source_unique_units_max="3",
                        extra_one_ended_path_branch_risk_mate_unique_units_max="2",
                        extra_one_ended_path_branch_risk_extra_anchor_score_max="90",
                        one_ended_branch_risk_rescue_rows="1",
                        one_ended_branch_risk_rescue_candidate_truth_supported="1",
                        one_ended_branch_risk_rescue_truth_class_improved="1",
                        one_ended_branch_risk_rescue_coverage_improved="1",
                        one_ended_branch_risk_rescue_divergence_units_median="4",
                        one_ended_branch_risk_rescue_divergence_units_max="4",
                        truth_class_improved="2",
                        terminal_gap_improved="2",
                        terminal_gap_delta_evaluated="3",
                        coverage_delta_median="0.08",
                    )
                ],
            )
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    summary_row(
                        "arabidopsis",
                        "seed1",
                        "recommendations/arabidopsis.seed1.tsv",
                    ),
                    summary_row(
                        "arabidopsis",
                        "seed2",
                        "recommendations/arabidopsis.seed2.tsv",
                    ),
                    {**summary_row("human", "seed1", "recommendations/human.tsv"), "tool": "trinity"},
                ],
            )
            out = root / "aggregate.tsv"
            per_run = root / "per_run.tsv"
            recommendations = root / "rank1.tsv"
            variant_plan = root / "variant_plan.tsv"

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
                    "--variant-plan-out",
                    str(variant_plan),
                    "--require-recommendation",
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--group-column",
                    "scenario",
                    "--min-runs",
                    "2",
                    "--min-recommended-runs",
                    "2",
                    "--min-terminal-gap-improved",
                    "3",
                    "--min-candidate-contains-extra-component-records",
                    "2",
                    "--min-candidate-contains-extra-anchor-score",
                    "100",
                    "--min-extra-terminal-path-candidate-truth-supported",
                    "2",
                    "--min-extra-terminal-path-truth-class-improved",
                    "2",
                    "--min-extra-terminal-path-terminal-gap-improved",
                    "2",
                    "--min-extra-one-ended-path-candidate-truth-supported",
                    "2",
                    "--min-extra-one-ended-path-truth-class-improved",
                    "2",
                    "--min-extra-one-ended-path-terminal-gap-improved",
                    "2",
                    "--min-extra-one-ended-path-coverage-improved",
                    "2",
                    "--min-extra-one-ended-path-same-truth-hit",
                    "2",
                    "--max-extra-terminal-path-candidate-truth-uncontained",
                    "0",
                    "--max-extra-terminal-path-truth-class-worsened",
                    "0",
                    "--max-extra-terminal-path-terminal-gap-worsened",
                    "0",
                    "--max-extra-one-ended-path-candidate-truth-uncontained",
                    "0",
                    "--max-extra-one-ended-path-truth-class-worsened",
                    "0",
                    "--max-extra-one-ended-path-terminal-gap-worsened",
                    "0",
                    "--max-extra-one-ended-path-coverage-worsened",
                    "0",
                    "--max-extra-one-ended-path-changed-truth-hit",
                    "0",
                    "--max-extra-one-ended-path-branch-risk-rows",
                    "2",
                    "--max-extra-one-ended-path-branch-risk-divergence-units",
                    "4",
                    "--min-one-ended-branch-risk-rescue-rows",
                    "2",
                    "--min-one-ended-branch-risk-rescue-truth-class-improved",
                    "2",
                    "--max-one-ended-branch-risk-rescue-divergence-units",
                    "4",
                    "--min-coverage-delta-median",
                    "0.05",
                ],
                check=True,
            )

            aggregate = read_tsv(out)
            self.assertEqual(len(aggregate), 1)
            row = aggregate[0]
            self.assertEqual(row["group"], "species=arabidopsis,scenario=degraded")
            self.assertEqual(row["recommended"], "true")
            self.assertEqual(row["recommendation_rank"], "1")
            self.assertEqual(row["recommendation_status"], "recommended")
            self.assertEqual(row["runs"], "2")
            self.assertEqual(row["recommended_runs"], "2")
            self.assertEqual(row["rejected_runs"], "0")
            self.assertEqual(row["rows"], "5")
            self.assertEqual(row["unique_candidate_sequences"], "5")
            self.assertEqual(row["candidate_truth_evaluated"], "5")
            self.assertEqual(row["candidate_truth_supported"], "5")
            self.assertEqual(row["candidate_contains_truth"], "2")
            self.assertEqual(row["candidate_contains_component_records_max"], "3")
            self.assertEqual(row["candidate_contains_extra_component_records_max"], "2")
            self.assertEqual(row["candidate_contains_component_records_median_mean"], "2")
            self.assertEqual(row["candidate_contains_extra_component_records_median_mean"], "1")
            self.assertEqual(row["candidate_bridge_evidence_bases_max"], "90")
            self.assertEqual(row["candidate_bridge_evidence_bases_median_mean"], "65")
            self.assertEqual(row["candidate_contains_component_anchor_score_max"], "270")
            self.assertEqual(row["candidate_contains_component_anchor_score_median_mean"], "132.5")
            self.assertEqual(row["candidate_contains_extra_anchor_score_max"], "180")
            self.assertEqual(row["candidate_contains_extra_anchor_score_median_mean"], "65")
            self.assertEqual(row["extra_candidate_rows"], "3")
            self.assertEqual(row["extra_candidate_truth_evaluated"], "3")
            self.assertEqual(row["extra_candidate_truth_supported"], "3")
            self.assertEqual(row["extra_candidate_truth_uncontained"], "0")
            self.assertEqual(row["extra_truth_class_improved"], "3")
            self.assertEqual(row["extra_candidate_truth_support_rate"], "1")
            self.assertEqual(row["extra_truth_class_improvement_rate"], "1")
            self.assertEqual(row["extra_terminal_path_candidate_rows"], "2")
            self.assertEqual(row["extra_terminal_path_candidate_truth_evaluated"], "2")
            self.assertEqual(row["extra_terminal_path_candidate_truth_supported"], "2")
            self.assertEqual(row["extra_terminal_path_candidate_truth_uncontained"], "0")
            self.assertEqual(row["extra_terminal_path_truth_class_improved"], "2")
            self.assertEqual(row["extra_terminal_path_terminal_gap_improved"], "2")
            self.assertEqual(row["extra_terminal_path_candidate_truth_support_rate"], "1")
            self.assertEqual(row["extra_terminal_path_truth_class_improvement_rate"], "1")
            self.assertEqual(row["extra_terminal_path_terminal_gap_improvement_rate"], "1")
            self.assertEqual(row["extra_one_ended_path_candidate_rows"], "2")
            self.assertEqual(row["extra_one_ended_path_candidate_truth_evaluated"], "2")
            self.assertEqual(row["extra_one_ended_path_candidate_truth_supported"], "2")
            self.assertEqual(row["extra_one_ended_path_candidate_truth_uncontained"], "0")
            self.assertEqual(row["extra_one_ended_path_truth_class_improved"], "2")
            self.assertEqual(row["extra_one_ended_path_terminal_gap_improved"], "2")
            self.assertEqual(row["extra_one_ended_path_coverage_improved"], "2")
            self.assertEqual(row["extra_one_ended_path_coverage_worsened"], "0")
            self.assertEqual(row["extra_one_ended_path_coverage_delta_evaluated"], "2")
            self.assertEqual(row["extra_one_ended_path_same_truth_hit"], "2")
            self.assertEqual(row["extra_one_ended_path_changed_truth_hit"], "0")
            self.assertEqual(row["extra_one_ended_path_truth_hit_evaluated"], "2")
            self.assertEqual(row["extra_one_ended_path_branch_risk_rows"], "2")
            self.assertEqual(
                row["extra_one_ended_path_branch_risk_candidate_truth_uncontained"],
                "0",
            )
            self.assertEqual(
                row["extra_one_ended_path_branch_risk_truth_class_worsened"],
                "0",
            )
            self.assertEqual(
                row["extra_one_ended_path_branch_risk_coverage_worsened"],
                "0",
            )
            self.assertEqual(
                row["extra_one_ended_path_branch_risk_divergence_units_max"],
                "4",
            )
            self.assertEqual(
                row["extra_one_ended_path_branch_risk_divergence_units_median_mean"],
                "3",
            )
            self.assertEqual(
                row["extra_one_ended_path_branch_risk_source_unique_units_max"],
                "3",
            )
            self.assertEqual(
                row["extra_one_ended_path_branch_risk_mate_unique_units_max"],
                "2",
            )
            self.assertEqual(
                row["extra_one_ended_path_branch_risk_extra_anchor_score_max"],
                "90",
            )
            self.assertEqual(row["one_ended_branch_risk_rescue_rows"], "2")
            self.assertEqual(
                row["one_ended_branch_risk_rescue_candidate_truth_supported"],
                "2",
            )
            self.assertEqual(
                row["one_ended_branch_risk_rescue_truth_class_improved"],
                "2",
            )
            self.assertEqual(
                row["one_ended_branch_risk_rescue_coverage_improved"],
                "2",
            )
            self.assertEqual(
                row["one_ended_branch_risk_rescue_divergence_units_max"],
                "4",
            )
            self.assertEqual(
                row["one_ended_branch_risk_rescue_divergence_units_median_mean"],
                "3",
            )
            self.assertEqual(row["extra_one_ended_path_candidate_truth_support_rate"], "1")
            self.assertEqual(row["extra_one_ended_path_truth_class_improvement_rate"], "1")
            self.assertEqual(row["extra_one_ended_path_terminal_gap_improvement_rate"], "1")
            self.assertEqual(row["extra_one_ended_path_coverage_improvement_rate"], "1")
            self.assertEqual(row["extra_one_ended_path_same_truth_hit_rate"], "1")
            self.assertEqual(row["truth_class_improved"], "3")
            self.assertEqual(row["terminal_gap_improved"], "3")
            self.assertEqual(row["candidate_truth_support_rate"], "1")
            self.assertEqual(row["terminal_gap_improvement_rate"], "0.6")
            self.assertEqual(row["coverage_delta_median_mean"], "0.06")
            self.assertEqual(
                row["summary_filter_args"],
                "--variant-delta-summary-filter species=arabidopsis "
                "--variant-delta-summary-filter scenario=degraded",
            )
            self.assertIn("rtmate_species_arabidopsis_scenario_degraded", row["compare_variant"])
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary auto",
                row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-mate-kind "
                "sequence_after_max_shared",
                row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-alignment-mode anchor",
                row["compare_arg"],
            )

            per_run_rows = read_tsv(per_run)
            self.assertEqual(len(per_run_rows), 2)
            self.assertTrue(all(row["_recommendation_path"] for row in per_run_rows))

            rank1 = read_tsv(recommendations)
            self.assertEqual(len(rank1), 1)
            self.assertEqual(rank1[0]["recommended"], "true")
            self.assertEqual(rank1[0]["mate_kind"], "sequence_after_max_shared")
            self.assertEqual(
                rank1[0]["required_report_sum"],
                "read_terminal_mate_union_summary_terminal_gap_improved>=1",
            )

            plan = read_tsv(variant_plan)
            self.assertEqual(len(plan), 1)
            self.assertEqual(plan[0]["compare_arg"], rank1[0]["compare_arg"])
            self.assertIn("--compare-variant", plan[0]["compare_variant_arg"])
            self.assertIn("rtmate_species_arabidopsis_scenario_degraded", plan[0]["compare_variant"])
            self.assertEqual(plan[0]["required_report_sum"], rank1[0]["required_report_sum"])
            self.assertEqual(
                plan[0]["candidate_delta_gate"],
                "recall_failure_completion_extend_then_stitch_transcripts<=-1",
            )
            self.assertEqual(
                plan[0]["required_eval_sum_delta"],
                "interval_covered_75_recall>=0",
            )
            self.assertEqual(
                plan[0]["required_summary_sum_delta"],
                "recall_failure_completion_extend_then_stitch_transcripts<=-1",
            )

    def test_summary_filter_groups_limit_summary_sidecars(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_tsv(root / "arabidopsis.tsv", [recommendation_row()])
            write_tsv(root / "yeast.tsv", [recommendation_row()])
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    summary_row("arabidopsis", "seed1", "arabidopsis.tsv"),
                    summary_row("yeast", "seed1", "yeast.tsv"),
                ],
            )
            filters = root / "partial_completion_plan_summary.recommendations.tsv"
            write_tsv(
                filters,
                [
                    {
                        "group": "species=arabidopsis,scenario=degraded",
                        "recommended": "true",
                        "next_recommendation_stage": "",
                        "summary_filter_group_next_stage": (
                            "read_terminal_mate_union_recommendations"
                        ),
                        "next_replay_phase": "mate_union_stitch",
                        "next_replay_order": "2",
                        "summary_filter_group_paths": "partial.tsv;mate.tsv",
                        "required_report_sum": (
                            "read_terminal_mate_union_summary_terminal_gap_improved>=1"
                        ),
                        "required_eval_sum_delta": (
                            "interval_covered_50_recall>=0;"
                            "full_interval_or_truth_contained_coverage_gap<=-0.05"
                        ),
                        "candidate_delta_gate": (
                            "recall_failure_completion_hit_partial_transcripts<=0"
                        ),
                        "required_summary_sum_delta": (
                            "recall_failure_completion_hit_partial_transcripts<=0"
                        ),
                    },
                    {
                        "group": "species=yeast,scenario=degraded",
                        "recommended": "true",
                        "next_recommendation_stage": "",
                        "summary_filter_group_next_stage": (
                            "read_terminal_candidate_recommendations"
                        ),
                    },
                ],
            )
            out = root / "aggregate.tsv"
            per_run = root / "per_run.tsv"
            recommendations = root / "rank1.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--summary-filter-groups",
                    str(filters),
                    "--summary-filter-group-next-stage",
                    "read_terminal_mate_union_recommendations",
                    "--out",
                    str(out),
                    "--per-run-out",
                    str(per_run),
                    "--recommendation-out",
                    str(recommendations),
                    "--require-recommendation",
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--group-column",
                    "scenario",
                ],
                check=True,
            )

            aggregate = read_tsv(out)
            self.assertEqual(
                [row["group"] for row in aggregate],
                ["species=arabidopsis,scenario=degraded"],
            )
            self.assertEqual(
                aggregate[0]["summary_filter_group_paths"],
                "partial.tsv;mate.tsv",
            )
            self.assertEqual(
                aggregate[0]["summary_filter_group_next_stage"],
                "read_terminal_mate_union_recommendations",
            )
            self.assertEqual(
                aggregate[0]["summary_filter_group_replay_phase"],
                "mate_union_stitch",
            )
            self.assertEqual(
                aggregate[0]["summary_filter_group_replay_order"],
                "2",
            )
            self.assertEqual(
                aggregate[0]["required_report_sum"],
                "read_terminal_mate_union_summary_terminal_gap_improved>=1",
            )
            self.assertEqual(
                aggregate[0]["required_eval_sum_delta"],
                (
                    "interval_covered_50_recall>=0;"
                    "full_interval_or_truth_contained_coverage_gap<=-0.05"
                ),
            )
            self.assertEqual(
                aggregate[0]["candidate_delta_gate"],
                "recall_failure_completion_hit_partial_transcripts<=0",
            )
            self.assertEqual(
                aggregate[0]["required_summary_sum_delta"],
                "recall_failure_completion_hit_partial_transcripts<=0",
            )
            self.assertEqual(len(read_tsv(per_run)), 1)
            rank1 = read_tsv(recommendations)
            self.assertEqual(len(rank1), 1)
            self.assertEqual(rank1[0]["group"], "species=arabidopsis,scenario=degraded")
            self.assertEqual(
                rank1[0]["summary_filter_group_paths"],
                "partial.tsv;mate.tsv",
            )
            self.assertEqual(
                rank1[0]["summary_filter_group_next_stage"],
                "read_terminal_mate_union_recommendations",
            )
            self.assertEqual(
                rank1[0]["summary_filter_group_replay_phase"],
                "mate_union_stitch",
            )
            self.assertEqual(
                rank1[0]["summary_filter_group_replay_order"],
                "2",
            )
            self.assertEqual(
                rank1[0]["required_eval_sum_delta"],
                (
                    "interval_covered_50_recall>=0;"
                    "full_interval_or_truth_contained_coverage_gap<=-0.05"
                ),
            )
            self.assertEqual(
                rank1[0]["required_summary_sum_delta"],
                "recall_failure_completion_hit_partial_transcripts<=0",
            )

    def test_min_input_rows_floor_rejects_one_off_mate_union_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            recommendations = root / "mate_union.tsv"
            write_tsv(recommendations, [recommendation_row()])
            out = root / "aggregate.tsv"
            rank1 = root / "rank1.tsv"
            variant_plan = root / "variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--recommendation",
                    str(recommendations),
                    "--out",
                    str(out),
                    "--recommendation-out",
                    str(rank1),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--min-input-rows",
                    "2",
                ],
                check=True,
            )

            aggregate = read_tsv(out)
            self.assertEqual(aggregate[0]["recommendation_status"], "rejected")
            self.assertIn("input_rows_below_min", aggregate[0]["recommendation_reason"])
            rank1_rows = read_tsv(rank1)
            self.assertEqual(rank1_rows[0]["recommended"], "false")
            self.assertEqual(rank1_rows[0]["recommendation_status"], "no_recommendation")
            plan_rows = read_tsv(variant_plan)
            self.assertEqual(plan_rows[0]["compare_arg"], "")
            self.assertEqual(plan_rows[0]["required_report_sum"], "")
            self.assertEqual(plan_rows[0]["required_summary_sum_delta"], "")

    def test_component_scan_mate_kind_replays_as_component_mate_scan(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            recommendations = root / "mate_union.tsv"
            write_tsv(
                recommendations,
                [recommendation_row(mate_kind="component_one_ended_terminal_scan")],
            )
            out = root / "aggregate.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--recommendation",
                    str(recommendations),
                    "--out",
                    str(out),
                ],
                check=True,
            )

            aggregate = read_tsv(out)
            self.assertEqual(aggregate[0]["recommended"], "true")
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-component-mate-scan "
                "one_ended_terminal",
                aggregate[0]["compare_arg"],
            )
            self.assertNotIn(
                "--mintx-component-read-terminal-mate-union-mate-kind "
                "component_one_ended_terminal_scan",
                aggregate[0]["compare_arg"],
            )

    def test_variant_plan_can_emit_eval_safe_rescue_replay_args(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            recommendations = root / "mate_union.tsv"
            write_tsv(
                recommendations,
                [recommendation_row(mate_kind="component_all_scan")],
            )
            out = root / "aggregate.tsv"
            rank1 = root / "rank1.tsv"
            variant_plan = root / "variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--recommendation",
                    str(recommendations),
                    "--out",
                    str(out),
                    "--recommendation-out",
                    str(rank1),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--variant-plan-rescue-replay",
                    "--variant-plan-rescue-replay-select",
                    "all-union-candidates",
                    "--variant-plan-rescue-replay-base-assembly",
                    "primary-output",
                    "--variant-plan-rescue-replay-as-assembly",
                    "--variant-plan-rescue-replay-as-assembly-gate",
                    "eval-safe",
                    "--variant-plan-rescue-replay-stitch-input-assembly-records",
                    "--variant-plan-rescue-replay-stitch-input-assembly-records-min-overlap",
                    "125",
                    "--variant-plan-rescue-replay-stitch-appended-candidates",
                    "--variant-plan-rescue-replay-stitch-appended-candidates-min-overlap",
                    "50",
                    "--variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records",
                    "--variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records-min-overlap",
                    "75",
                    "--variant-plan-rescue-replay-stitch-appended-candidates-with-component-path-records",
                    "--variant-plan-rescue-replay-drop-contained-output-records",
                    "--variant-plan-rescue-replay-min-candidate-contains-component-records",
                    "2",
                    "--variant-plan-rescue-replay-min-candidate-contains-extra-component-records",
                    "0",
                ],
                check=True,
            )

            plan = read_tsv(variant_plan)
            compare_arg = plan[0]["compare_arg"]
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay auto",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-select all-union-candidates",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-base-assembly primary-output",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-gate eval-safe",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-records",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-records-min-overlap 125",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-min-overlap 50",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-with-assembly-records",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-with-assembly-records-min-overlap 75",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-with-component-path-records",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-drop-contained-output-records",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-min-candidate-contains-component-records 2",
                compare_arg,
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-rescue-replay-min-candidate-contains-extra-component-records 0",
                compare_arg,
            )

    def test_summary_filter_groups_reject_conflicting_stage_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            filters = root / "partial_completion_plan_summary.recommendations.tsv"
            write_tsv(
                filters,
                [
                    {
                        "group": "species=arabidopsis,scenario=degraded",
                        "recommended": "true",
                        "next_recommendation_stage": (
                            "read_terminal_candidate_recommendations"
                        ),
                        "summary_filter_group_next_stage": (
                            "read_terminal_mate_union_recommendations"
                        ),
                    }
                ],
            )
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [summary_row("arabidopsis", "seed1", "recommendations.tsv")],
            )

            proc = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--summary-filter-groups",
                    str(filters),
                    "--summary-filter-group-next-stage",
                    "read_terminal_mate_union_recommendations",
                    "--out",
                    str(root / "aggregate.tsv"),
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )

            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("conflicting stage metadata", proc.stderr)

    def test_fail_on_missing_reports_missing_sidecar(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [summary_row("arabidopsis", "seed1", "recommendations/missing.tsv")],
            )

            proc = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(root / "aggregate.tsv"),
                    "--recommendation-out",
                    str(root / "rank1.tsv"),
                    "--fail-on-missing",
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("missing read-terminal mate-union recommendation", proc.stderr)

    def test_summary_sidecar_path_can_be_cwd_relative(self) -> None:
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as tmp:
            root = Path(tmp)
            recommendation = Path(root.name) / "recommendations.tsv"
            write_tsv(recommendation, [recommendation_row()])
            summary = root / "nested" / "summary.tsv"
            write_tsv(
                summary,
                [summary_row("arabidopsis", "seed1", str(recommendation))],
            )
            out = root / "aggregate.tsv"
            per_run = root / "per_run.tsv"
            rank1 = root / "rank1.tsv"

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
                    str(rank1),
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                ],
                check=True,
            )

            aggregate = read_tsv(out)
            self.assertEqual(len(aggregate), 1)
            self.assertEqual(aggregate[0]["recommended"], "true")
            per_run_rows = read_tsv(per_run)
            self.assertEqual(len(per_run_rows), 1)
            self.assertEqual(per_run_rows[0]["_recommendation_path"], str(recommendation))
            self.assertEqual(len(read_tsv(rank1)), 1)


def summary_row(species: str, seed: str, recommendation_path: str) -> dict[str, str]:
    return {
        "tool": "mintx",
        "species": species,
        "scenario": "degraded",
        "seed": seed,
        "read_terminal_mate_union_summary_status": "ok",
        "read_terminal_mate_union_recommendations": recommendation_path,
    }


def recommendation_row(
    *,
    recommended: str = "true",
    status: str = "recommended",
    reason: str = "passes_mate_union_constraints",
    rows: str = "1",
    unique_candidate_sequences: str = "1",
    candidate_truth_evaluated: str = "1",
    candidate_truth_supported: str = "1",
    candidate_contains_truth: str = "0",
    candidate_contains_component_records_max: str = "1",
    candidate_contains_extra_component_records_max: str = "1",
    candidate_contains_component_records_median: str = "1",
    candidate_contains_extra_component_records_median: str = "1",
    candidate_bridge_evidence_bases_max: str = "80",
    candidate_bridge_evidence_bases_median: str = "80",
    candidate_contains_component_anchor_score_max: str = "80",
    candidate_contains_component_anchor_score_median: str = "80",
    candidate_contains_extra_anchor_score_max: str = "80",
    candidate_contains_extra_anchor_score_median: str = "80",
    extra_candidate_rows: str = "1",
    extra_candidate_truth_evaluated: str = "1",
    extra_candidate_truth_supported: str = "1",
    extra_candidate_contains_truth: str = "0",
    extra_candidate_truth_uncontained: str = "0",
    extra_candidate_uncontained_novel: str = "0",
    extra_truth_class_improved: str = "0",
    extra_truth_class_worsened: str = "0",
    extra_truth_class_unchanged: str = "0",
    extra_terminal_gap_improved: str = "0",
    extra_terminal_gap_worsened: str = "0",
    extra_terminal_gap_unchanged: str = "0",
    extra_terminal_gap_delta_evaluated: str = "0",
    extra_terminal_path_candidate_rows: str = "0",
    extra_terminal_path_candidate_truth_evaluated: str = "0",
    extra_terminal_path_candidate_truth_supported: str = "0",
    extra_terminal_path_candidate_contains_truth: str = "0",
    extra_terminal_path_candidate_truth_uncontained: str = "0",
    extra_terminal_path_candidate_uncontained_novel: str = "0",
    extra_terminal_path_truth_class_improved: str = "0",
    extra_terminal_path_truth_class_worsened: str = "0",
    extra_terminal_path_truth_class_unchanged: str = "0",
    extra_terminal_path_terminal_gap_improved: str = "0",
    extra_terminal_path_terminal_gap_worsened: str = "0",
    extra_terminal_path_terminal_gap_unchanged: str = "0",
    extra_terminal_path_terminal_gap_delta_evaluated: str = "0",
    extra_one_ended_path_candidate_rows: str = "0",
    extra_one_ended_path_candidate_truth_evaluated: str = "0",
    extra_one_ended_path_candidate_truth_supported: str = "0",
    extra_one_ended_path_candidate_contains_truth: str = "0",
    extra_one_ended_path_candidate_truth_uncontained: str = "0",
    extra_one_ended_path_candidate_uncontained_novel: str = "0",
    extra_one_ended_path_truth_class_improved: str = "0",
    extra_one_ended_path_truth_class_worsened: str = "0",
    extra_one_ended_path_truth_class_unchanged: str = "0",
    extra_one_ended_path_terminal_gap_improved: str = "0",
    extra_one_ended_path_terminal_gap_worsened: str = "0",
    extra_one_ended_path_terminal_gap_unchanged: str = "0",
    extra_one_ended_path_terminal_gap_delta_evaluated: str = "0",
    extra_one_ended_path_coverage_improved: str = "0",
    extra_one_ended_path_coverage_worsened: str = "0",
    extra_one_ended_path_coverage_unchanged: str = "0",
    extra_one_ended_path_coverage_delta_evaluated: str = "0",
    extra_one_ended_path_same_truth_hit: str = "0",
    extra_one_ended_path_changed_truth_hit: str = "0",
    extra_one_ended_path_truth_hit_evaluated: str = "0",
    extra_one_ended_path_branch_risk_rows: str = "0",
    extra_one_ended_path_branch_risk_candidate_truth_uncontained: str = "0",
    extra_one_ended_path_branch_risk_truth_class_worsened: str = "0",
    extra_one_ended_path_branch_risk_coverage_worsened: str = "0",
    extra_one_ended_path_branch_risk_divergence_units_median: str = "0",
    extra_one_ended_path_branch_risk_divergence_units_max: str = "0",
    extra_one_ended_path_branch_risk_source_unique_units_max: str = "0",
    extra_one_ended_path_branch_risk_mate_unique_units_max: str = "0",
    extra_one_ended_path_branch_risk_extra_anchor_score_max: str = "0",
    one_ended_branch_risk_rescue_rows: str = "0",
    one_ended_branch_risk_rescue_candidate_truth_supported: str = "0",
    one_ended_branch_risk_rescue_truth_class_improved: str = "0",
    one_ended_branch_risk_rescue_truth_class_worsened: str = "0",
    one_ended_branch_risk_rescue_coverage_improved: str = "0",
    one_ended_branch_risk_rescue_coverage_worsened: str = "0",
    one_ended_branch_risk_rescue_divergence_units_median: str = "0",
    one_ended_branch_risk_rescue_divergence_units_max: str = "0",
    truth_class_improved: str = "0",
    terminal_gap_improved: str = "1",
    terminal_gap_delta_evaluated: str = "1",
    coverage_delta_median: str = "0",
    required_eval_sum_delta: str = "",
    candidate_delta_gate: str = "",
    required_summary_sum_delta: str = "",
    mate_kind: str = "sequence_after_max_shared",
) -> dict[str, str]:
    return {
        "label": "mintx",
        "group": "",
        "recommended": recommended,
        "recommendation_status": status,
        "recommendation_reason": reason,
        "recommendation_rank": "1" if recommended == "true" else "",
        "summary_filter_args": "",
        "required_eval_sum_delta": required_eval_sum_delta,
        "candidate_delta_gate": candidate_delta_gate,
        "required_summary_sum_delta": required_summary_sum_delta,
        "source": "candidates.tsv",
        "mate_kind": mate_kind,
        "alignment_mode": "anchor",
        "candidate_status": "anchor_union_candidate",
        "rows": rows,
        "unique_candidate_sequences": unique_candidate_sequences,
        "source_truth_evaluated": candidate_truth_evaluated,
        "candidate_truth_evaluated": candidate_truth_evaluated,
        "source_truth_supported": candidate_truth_supported,
        "candidate_truth_supported": candidate_truth_supported,
        "source_truth_contained": "0",
        "candidate_truth_contained": "0",
        "source_contains_truth": "0",
        "candidate_contains_truth": candidate_contains_truth,
        "source_truth_uncontained": "0",
        "candidate_truth_uncontained": "0",
        "candidate_uncontained_truth_kmer_supported": "0",
        "candidate_uncontained_novel": "0",
        "extra_candidate_rows": extra_candidate_rows,
        "extra_candidate_truth_evaluated": extra_candidate_truth_evaluated,
        "extra_candidate_truth_supported": extra_candidate_truth_supported,
        "extra_candidate_contains_truth": extra_candidate_contains_truth,
        "extra_candidate_truth_uncontained": extra_candidate_truth_uncontained,
        "extra_candidate_uncontained_novel": extra_candidate_uncontained_novel,
        "extra_truth_class_improved": extra_truth_class_improved,
        "extra_truth_class_worsened": extra_truth_class_worsened,
        "extra_truth_class_unchanged": extra_truth_class_unchanged,
        "extra_terminal_gap_improved": extra_terminal_gap_improved,
        "extra_terminal_gap_worsened": extra_terminal_gap_worsened,
        "extra_terminal_gap_unchanged": extra_terminal_gap_unchanged,
        "extra_terminal_gap_delta_evaluated": extra_terminal_gap_delta_evaluated,
        "extra_terminal_path_candidate_rows": extra_terminal_path_candidate_rows,
        "extra_terminal_path_candidate_truth_evaluated": (
            extra_terminal_path_candidate_truth_evaluated
        ),
        "extra_terminal_path_candidate_truth_supported": (
            extra_terminal_path_candidate_truth_supported
        ),
        "extra_terminal_path_candidate_contains_truth": (
            extra_terminal_path_candidate_contains_truth
        ),
        "extra_terminal_path_candidate_truth_uncontained": (
            extra_terminal_path_candidate_truth_uncontained
        ),
        "extra_terminal_path_candidate_uncontained_novel": (
            extra_terminal_path_candidate_uncontained_novel
        ),
        "extra_terminal_path_truth_class_improved": (
            extra_terminal_path_truth_class_improved
        ),
        "extra_terminal_path_truth_class_worsened": (
            extra_terminal_path_truth_class_worsened
        ),
        "extra_terminal_path_truth_class_unchanged": (
            extra_terminal_path_truth_class_unchanged
        ),
        "extra_terminal_path_terminal_gap_improved": (
            extra_terminal_path_terminal_gap_improved
        ),
        "extra_terminal_path_terminal_gap_worsened": (
            extra_terminal_path_terminal_gap_worsened
        ),
        "extra_terminal_path_terminal_gap_unchanged": (
            extra_terminal_path_terminal_gap_unchanged
        ),
        "extra_terminal_path_terminal_gap_delta_evaluated": (
            extra_terminal_path_terminal_gap_delta_evaluated
        ),
        "extra_one_ended_path_candidate_rows": extra_one_ended_path_candidate_rows,
        "extra_one_ended_path_candidate_truth_evaluated": (
            extra_one_ended_path_candidate_truth_evaluated
        ),
        "extra_one_ended_path_candidate_truth_supported": (
            extra_one_ended_path_candidate_truth_supported
        ),
        "extra_one_ended_path_candidate_contains_truth": (
            extra_one_ended_path_candidate_contains_truth
        ),
        "extra_one_ended_path_candidate_truth_uncontained": (
            extra_one_ended_path_candidate_truth_uncontained
        ),
        "extra_one_ended_path_candidate_uncontained_novel": (
            extra_one_ended_path_candidate_uncontained_novel
        ),
        "extra_one_ended_path_truth_class_improved": (
            extra_one_ended_path_truth_class_improved
        ),
        "extra_one_ended_path_truth_class_worsened": (
            extra_one_ended_path_truth_class_worsened
        ),
        "extra_one_ended_path_truth_class_unchanged": (
            extra_one_ended_path_truth_class_unchanged
        ),
        "extra_one_ended_path_terminal_gap_improved": (
            extra_one_ended_path_terminal_gap_improved
        ),
        "extra_one_ended_path_terminal_gap_worsened": (
            extra_one_ended_path_terminal_gap_worsened
        ),
        "extra_one_ended_path_terminal_gap_unchanged": (
            extra_one_ended_path_terminal_gap_unchanged
        ),
        "extra_one_ended_path_terminal_gap_delta_evaluated": (
            extra_one_ended_path_terminal_gap_delta_evaluated
        ),
        "extra_one_ended_path_coverage_improved": (
            extra_one_ended_path_coverage_improved
        ),
        "extra_one_ended_path_coverage_worsened": (
            extra_one_ended_path_coverage_worsened
        ),
        "extra_one_ended_path_coverage_unchanged": (
            extra_one_ended_path_coverage_unchanged
        ),
        "extra_one_ended_path_coverage_delta_evaluated": (
            extra_one_ended_path_coverage_delta_evaluated
        ),
        "extra_one_ended_path_same_truth_hit": extra_one_ended_path_same_truth_hit,
        "extra_one_ended_path_changed_truth_hit": (
            extra_one_ended_path_changed_truth_hit
        ),
        "extra_one_ended_path_truth_hit_evaluated": (
            extra_one_ended_path_truth_hit_evaluated
        ),
        "extra_one_ended_path_branch_risk_rows": (
            extra_one_ended_path_branch_risk_rows
        ),
        "extra_one_ended_path_branch_risk_candidate_truth_uncontained": (
            extra_one_ended_path_branch_risk_candidate_truth_uncontained
        ),
        "extra_one_ended_path_branch_risk_truth_class_worsened": (
            extra_one_ended_path_branch_risk_truth_class_worsened
        ),
        "extra_one_ended_path_branch_risk_coverage_worsened": (
            extra_one_ended_path_branch_risk_coverage_worsened
        ),
        "extra_one_ended_path_branch_risk_divergence_units_median": (
            extra_one_ended_path_branch_risk_divergence_units_median
        ),
        "extra_one_ended_path_branch_risk_divergence_units_max": (
            extra_one_ended_path_branch_risk_divergence_units_max
        ),
        "extra_one_ended_path_branch_risk_source_unique_units_max": (
            extra_one_ended_path_branch_risk_source_unique_units_max
        ),
        "extra_one_ended_path_branch_risk_mate_unique_units_max": (
            extra_one_ended_path_branch_risk_mate_unique_units_max
        ),
        "extra_one_ended_path_branch_risk_extra_anchor_score_max": (
            extra_one_ended_path_branch_risk_extra_anchor_score_max
        ),
        "one_ended_branch_risk_rescue_rows": one_ended_branch_risk_rescue_rows,
        "one_ended_branch_risk_rescue_candidate_truth_supported": (
            one_ended_branch_risk_rescue_candidate_truth_supported
        ),
        "one_ended_branch_risk_rescue_truth_class_improved": (
            one_ended_branch_risk_rescue_truth_class_improved
        ),
        "one_ended_branch_risk_rescue_truth_class_worsened": (
            one_ended_branch_risk_rescue_truth_class_worsened
        ),
        "one_ended_branch_risk_rescue_coverage_improved": (
            one_ended_branch_risk_rescue_coverage_improved
        ),
        "one_ended_branch_risk_rescue_coverage_worsened": (
            one_ended_branch_risk_rescue_coverage_worsened
        ),
        "one_ended_branch_risk_rescue_divergence_units_median": (
            one_ended_branch_risk_rescue_divergence_units_median
        ),
        "one_ended_branch_risk_rescue_divergence_units_max": (
            one_ended_branch_risk_rescue_divergence_units_max
        ),
        "truth_class_improved": truth_class_improved,
        "truth_class_worsened": "0",
        "truth_class_unchanged": "0",
        "terminal_gap_improved": terminal_gap_improved,
        "terminal_gap_worsened": "0",
        "terminal_gap_unchanged": "0",
        "source_terminal_gap_evaluated": terminal_gap_delta_evaluated,
        "candidate_terminal_gap_evaluated": terminal_gap_delta_evaluated,
        "terminal_gap_delta_evaluated": terminal_gap_delta_evaluated,
        "coverage_delta_min": coverage_delta_median,
        "coverage_delta_median": coverage_delta_median,
        "coverage_delta_max": coverage_delta_median,
        "record_fraction_delta_median": "0",
        "left_gap_delta_median": "0",
        "right_gap_delta_median": "0",
        "terminal_gap_delta_min": "-20",
        "terminal_gap_delta_median": "-20",
        "terminal_gap_delta_max": "-20",
        "source_terminal_gap_median": "30",
        "candidate_terminal_gap_median": "10",
        "candidate_precision_median": "1",
        "candidate_coverage_median": "0.8",
        "source_coverage_median": "0.7",
        "added_bases_median": "20",
        "anchor_bases_median": "80",
        "candidate_bridge_evidence_bases_median": candidate_bridge_evidence_bases_median,
        "candidate_bridge_evidence_bases_max": candidate_bridge_evidence_bases_max,
        "candidate_contains_component_records_median": candidate_contains_component_records_median,
        "candidate_contains_component_records_max": candidate_contains_component_records_max,
        "candidate_contains_extra_component_records_median": candidate_contains_extra_component_records_median,
        "candidate_contains_extra_component_records_max": candidate_contains_extra_component_records_max,
        "candidate_contains_component_anchor_score_median": candidate_contains_component_anchor_score_median,
        "candidate_contains_component_anchor_score_max": candidate_contains_component_anchor_score_max,
        "candidate_contains_extra_anchor_score_median": candidate_contains_extra_anchor_score_median,
        "candidate_contains_extra_anchor_score_max": candidate_contains_extra_anchor_score_max,
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = []
    seen = set()
    for row in rows:
        for key in row:
            if key not in seen:
                fieldnames.append(key)
                seen.add(key)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
