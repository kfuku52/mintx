#!/usr/bin/env python3
"""Tests for aggregate_boundary_join_candidate_sweeps.py."""

from __future__ import annotations

import csv
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("aggregate_boundary_join_candidate_sweeps.py")


class AggregateBoundaryJoinCandidateSweepsTest(unittest.TestCase):
    def test_aggregates_matrix_sweeps_by_variant_and_threshold(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root, "seed37", "memory", "2", "2", "8", "6", "8", "2")
            write_run(root, "seed53", "memory", "4", "3", "16", "14", "16", "1")

            out = root / "aggregate.tsv"
            per_run = root / "per_run.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--matrix",
                    f"seed37={root / 'seed37' / 'matrix.tsv'}",
                    "--matrix",
                    f"seed53={root / 'seed53' / 'matrix.tsv'}",
                    "--thresholds",
                    "0.1",
                    "--recommend",
                    "--min-positive-recall",
                    "0.8",
                    "--out",
                    str(out),
                    "--per-run-out",
                    str(per_run),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["group"], "memory")
            self.assertEqual(row["threshold"], "0.1")
            self.assertEqual(row["recommended"], "true")
            self.assertEqual(row["recommendation_rank"], "1")
            self.assertEqual(row["recommendation_status"], "recommended")
            self.assertEqual(row["runs"], "2")
            self.assertEqual(row["records"], "30")
            self.assertEqual(row["kept_records"], "25")
            self.assertEqual(row["positive_records"], "6")
            self.assertEqual(row["kept_positive_records"], "5")
            self.assertEqual(row["positive_recall"], "0.833333333333")
            self.assertEqual(row["rejected_records"], "24")
            self.assertEqual(row["dropped_rejected_records"], "4")
            self.assertEqual(row["rejected_drop_rate"], "0.166666666667")
            self.assertEqual(row["truth_uncontained_records"], "24")
            self.assertEqual(row["dropped_truth_uncontained_records"], "3")
            self.assertEqual(row["truth_uncontained_drop_rate"], "0.125")

            per_run_rows = read_tsv(per_run)
            self.assertEqual(len(per_run_rows), 2)
            self.assertEqual({item["_matrix_label"] for item in per_run_rows}, {"seed37", "seed53"})

    def test_direct_sweeps_can_be_grouped_together(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sweep_a = root / "a.tsv"
            sweep_b = root / "b.tsv"
            write_sweep(sweep_a, "1", "1", "3", "2", "3", "1")
            write_sweep(sweep_b, "2", "2", "4", "3", "4", "1")

            out = root / "aggregate.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--sweep",
                    f"a={sweep_a}",
                    "--sweep",
                    f"b={sweep_b}",
                    "--group-by",
                    "all",
                    "--threshold",
                    "0.1",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["group"], "all")
            self.assertEqual(row["runs"], "2")
            self.assertEqual(row["records"], "10")
            self.assertEqual(row["positive_recall"], "1")
            self.assertEqual(row["rejected_drop_rate"], "0.285714285714")

    def test_summary_rows_can_group_by_metadata_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            arabidopsis = root / "arabidopsis.tsv"
            yeast = root / "yeast.tsv"
            write_sweep(
                arabidopsis,
                "1",
                "1",
                "3",
                "2",
                "3",
                "1",
                candidate_delta_gate="recall_failure_completion_stitch_bridge_transcripts<=-1",
                required_eval_sum_delta="interval_covered_75_recall>=0",
                required_summary_sum_delta="recall_failure_completion_extend_transcripts<=0",
            )
            write_sweep(yeast, "1", "1", "5", "5", "5", "0")
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [
                    summary_row("mintx", "arabidopsis_thaliana", "fresh", arabidopsis),
                    summary_row("mintx", "saccharomyces_cerevisiae", "fresh", yeast),
                ],
            )

            out = root / "aggregate.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    f"panel={summary}",
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--group-column",
                    "scenario",
                    "--recommend",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["group"]: row for row in read_tsv(out)}
            arabidopsis_group = "species=arabidopsis_thaliana|scenario=fresh"
            yeast_group = "species=saccharomyces_cerevisiae|scenario=fresh"
            self.assertEqual(rows[arabidopsis_group]["truth_uncontained_drop_rate"], "0.333333333333")
            self.assertEqual(rows[arabidopsis_group]["recommended"], "true")
            self.assertEqual(rows[yeast_group]["truth_uncontained_drop_rate"], "0")
            self.assertEqual(rows[yeast_group]["recommended"], "true")

    def test_summary_filter_groups_limit_summary_sidecars(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            arabidopsis = root / "arabidopsis.tsv"
            yeast = root / "yeast.tsv"
            write_sweep(arabidopsis, "1", "1", "3", "2", "3", "1")
            write_sweep(yeast, "1", "1", "5", "5", "5", "0")
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [
                    summary_row("mintx", "arabidopsis_thaliana", "fresh", arabidopsis),
                    summary_row("mintx", "saccharomyces_cerevisiae", "fresh", yeast),
                ],
            )
            filters = root / "partial_completion_plan_summary.recommendations.tsv"
            write_tsv(
                filters,
                [
                    {
                        "group": "species=arabidopsis_thaliana,scenario=fresh",
                        "recommended": "true",
                        "next_recommendation_stage": "",
                        "summary_filter_group_next_stage": (
                            "boundary_join_candidate_sweeps"
                        ),
                        "next_replay_phase": "boundary_join_bridge",
                        "next_replay_order": "3",
                        "summary_filter_group_paths": "partial.tsv;boundary.tsv",
                        "required_report_sum": (
                            "component_path_boundary_join_patch_paths>=1"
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
                        "group": "species=saccharomyces_cerevisiae,scenario=fresh",
                        "recommended": "true",
                        "next_recommendation_stage": "",
                        "summary_filter_group_next_stage": (
                            "read_terminal_mate_union_recommendations"
                        ),
                    },
                ],
            )

            out = root / "aggregate.tsv"
            per_run = root / "per_run.tsv"
            recommendation_out = root / "recommendations.tsv"
            variant_plan_out = root / "variant_plan.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    f"panel={summary}",
                    "--summary-filter-groups",
                    str(filters),
                    "--summary-filter-group-next-stage",
                    "boundary_join_candidate_sweeps",
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--group-column",
                    "scenario",
                    "--recommend",
                    "--base-compare-arg",
                    "--mintx-component-boundary-join-max-patches 8",
                    "--recommendation-out",
                    str(recommendation_out),
                    "--variant-plan-out",
                    str(variant_plan_out),
                    "--out",
                    str(out),
                    "--per-run-out",
                    str(per_run),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(
                [row["group"] for row in rows],
                ["species=arabidopsis_thaliana|scenario=fresh"],
            )
            self.assertEqual(
                rows[0]["summary_filter_group_paths"],
                "partial.tsv;boundary.tsv",
            )
            self.assertEqual(
                rows[0]["summary_filter_group_next_stage"],
                "boundary_join_candidate_sweeps",
            )
            self.assertEqual(
                rows[0]["summary_filter_group_replay_phase"],
                "boundary_join_bridge",
            )
            self.assertEqual(
                rows[0]["summary_filter_group_replay_order"],
                "3",
            )
            self.assertEqual(
                rows[0]["required_report_sum"],
                "component_path_boundary_join_patch_paths>=1",
            )
            self.assertEqual(
                rows[0]["required_eval_sum_delta"],
                (
                    "interval_covered_50_recall>=0;"
                    "full_interval_or_truth_contained_coverage_gap<=-0.05"
                ),
            )
            self.assertEqual(
                rows[0]["candidate_delta_gate"],
                "recall_failure_completion_hit_partial_transcripts<=0",
            )
            self.assertEqual(
                rows[0]["required_summary_sum_delta"],
                "recall_failure_completion_hit_partial_transcripts<=0",
            )
            self.assertEqual(len(read_tsv(per_run)), 1)
            recommendations = read_tsv(recommendation_out)
            self.assertEqual(len(recommendations), 1)
            self.assertEqual(recommendations[0]["recommended"], "true")
            self.assertEqual(
                recommendations[0]["required_eval_sum_delta"],
                (
                    "interval_covered_50_recall>=0;"
                    "full_interval_or_truth_contained_coverage_gap<=-0.05"
                ),
            )
            plan_rows = read_tsv(variant_plan_out)
            self.assertEqual(len(plan_rows), 1)
            self.assertEqual(
                plan_rows[0]["required_eval_sum_delta"],
                (
                    "interval_covered_50_recall>=0;"
                    "full_interval_or_truth_contained_coverage_gap<=-0.05"
                ),
            )
            self.assertEqual(
                plan_rows[0]["required_summary_sum_delta"],
                "recall_failure_completion_hit_partial_transcripts<=0",
            )

    def test_summary_filter_groups_reject_conflicting_stage_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            filters = root / "partial_completion_plan_summary.recommendations.tsv"
            write_tsv(
                filters,
                [
                    {
                        "group": "species=arabidopsis_thaliana,scenario=fresh",
                        "recommended": "true",
                        "next_recommendation_stage": (
                            "read_terminal_candidate_recommendations"
                        ),
                        "summary_filter_group_next_stage": (
                            "boundary_join_candidate_sweeps"
                        ),
                    }
                ],
            )
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [
                    summary_row(
                        "mintx",
                        "arabidopsis_thaliana",
                        "fresh",
                        root / "missing.tsv",
                    )
                ],
            )

            proc = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    f"panel={summary}",
                    "--summary-filter-groups",
                    str(filters),
                    "--summary-filter-group-next-stage",
                    "boundary_join_candidate_sweeps",
                    "--out",
                    str(root / "aggregate.tsv"),
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )

            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("conflicting stage metadata", proc.stderr)

    def test_recommendation_outputs_replay_variant_plan(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            arabidopsis = root / "arabidopsis.tsv"
            yeast = root / "yeast.tsv"
            write_sweep(
                arabidopsis,
                "1",
                "1",
                "3",
                "2",
                "3",
                "1",
                candidate_delta_gate="recall_failure_completion_stitch_bridge_transcripts<=-1",
                required_eval_sum_delta="interval_covered_75_recall>=0",
                required_summary_sum_delta="recall_failure_completion_extend_transcripts<=0",
            )
            write_sweep(yeast, "1", "1", "5", "5", "5", "0")
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [
                    summary_row("mintx", "arabidopsis_thaliana", "fresh", arabidopsis),
                    summary_row("mintx", "saccharomyces_cerevisiae", "fresh", yeast),
                ],
            )

            out = root / "aggregate.tsv"
            recommendation_out = root / "recommendations.tsv"
            variant_plan_out = root / "variant_plan.tsv"
            base_arg = (
                "--mintx-component-boundary-join-max-patches 8 "
                "--mintx-component-boundary-join-min-local-fit-abundance-fraction 0"
            )
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    f"panel={summary}",
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--group-column",
                    "scenario",
                    "--base-compare-arg",
                    base_arg,
                    "--recommendation-out",
                    str(recommendation_out),
                    "--variant-plan-out",
                    str(variant_plan_out),
                    "--require-recommendation",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            recommendations = {row["group"]: row for row in read_tsv(recommendation_out)}
            arabidopsis_group = "species=arabidopsis_thaliana|scenario=fresh"
            row = recommendations[arabidopsis_group]
            self.assertEqual(row["recommended"], "true")
            self.assertEqual(row["recommendation_status"], "recommended")
            self.assertEqual(row["threshold"], "0.1")
            self.assertEqual(
                row["required_report_sum"],
                "component_path_boundary_join_patch_paths>=1",
            )
            self.assertEqual(
                row["candidate_delta_gate"],
                "recall_failure_completion_stitch_bridge_transcripts<=-1",
            )
            self.assertEqual(row["required_eval_sum_delta"], "interval_covered_75_recall>=0")
            self.assertEqual(
                row["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=0",
            )
            self.assertEqual(
                row["summary_filter_args"],
                "--variant-delta-summary-filter species=arabidopsis_thaliana "
                "--variant-delta-summary-filter scenario=fresh",
            )

            plan_rows = read_tsv(variant_plan_out)
            self.assertEqual(len(plan_rows), 2)
            plan_by_group = {row["group"]: row for row in plan_rows}
            plan_row = plan_by_group[arabidopsis_group]
            self.assertTrue(
                plan_row["compare_variant"].startswith(
                    "bjfit_species_arabidopsis_thaliana_scenario_fresh_abund0.1"
                )
            )
            self.assertEqual(
                plan_row["required_report_sum"],
                "component_path_boundary_join_patch_paths>=1",
            )
            self.assertEqual(
                plan_row["candidate_delta_gate"],
                "recall_failure_completion_stitch_bridge_transcripts<=-1",
            )
            self.assertEqual(
                plan_row["required_eval_sum_delta"],
                "interval_covered_75_recall>=0",
            )
            self.assertEqual(
                plan_row["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=0",
            )
            self.assertEqual(
                plan_by_group[
                    "species=saccharomyces_cerevisiae|scenario=fresh"
                ]["candidate_delta_gate"],
                "recall_failure_completion_stitch_bridge_transcripts<=-1",
            )
            self.assertEqual(
                plan_by_group[
                    "species=saccharomyces_cerevisiae|scenario=fresh"
                ]["required_eval_sum_delta"],
                "interval_covered_75_recall>=0",
            )
            self.assertEqual(
                plan_by_group[
                    "species=saccharomyces_cerevisiae|scenario=fresh"
                ]["required_summary_sum_delta"],
                "recall_failure_completion_stitch_bridge_transcripts<=-1",
            )
            compare_tokens = shlex.split(plan_row["compare_arg"])
            self.assertIn("--mintx-component-boundary-join-max-patches", compare_tokens)
            self.assertIn(
                "--mintx-component-boundary-join-min-local-fit-abundance-fraction",
                compare_tokens,
            )
            self.assertEqual(
                compare_tokens.count(
                    "--mintx-component-boundary-join-min-local-fit-abundance-fraction"
                ),
                1,
            )
            threshold_index = compare_tokens.index(
                "--mintx-component-boundary-join-min-local-fit-abundance-fraction"
            )
            self.assertEqual(compare_tokens[threshold_index + 1], "0.1")
            self.assertNotIn("0", compare_tokens)
            self.assertIn("--compare-variant", plan_row["compare_variant_arg"])

    def test_variant_plan_requires_base_compare_arg(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sweep = root / "sweep.tsv"
            write_sweep(sweep, "1", "1", "3", "2", "3", "1")
            proc = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--sweep",
                    f"direct={sweep}",
                    "--variant-plan-out",
                    str(root / "variant_plan.tsv"),
                    "--out",
                    str(root / "aggregate.tsv"),
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )

            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("requires --base-compare-arg", proc.stderr)

    def test_min_runs_floor_rejects_one_off_threshold_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sweep = root / "sweep.tsv"
            write_sweep(sweep, "1", "1", "3", "2", "3", "1")
            out = root / "aggregate.tsv"
            recommendation_out = root / "recommendations.tsv"
            variant_plan_out = root / "variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--sweep",
                    f"direct={sweep}",
                    "--group-by",
                    "all",
                    "--base-compare-arg",
                    "--mintx-component-boundary-join-max-patches 8",
                    "--recommendation-out",
                    str(recommendation_out),
                    "--variant-plan-out",
                    str(variant_plan_out),
                    "--min-runs",
                    "2",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            aggregate = read_tsv(out)
            self.assertEqual(aggregate[0]["recommendation_status"], "rejected")
            self.assertIn("runs_below_min", aggregate[0]["recommendation_reason"])
            recommendations = read_tsv(recommendation_out)
            self.assertEqual(recommendations[0]["recommended"], "false")
            self.assertEqual(recommendations[0]["recommendation_status"], "no_recommendation")
            plan_rows = read_tsv(variant_plan_out)
            self.assertEqual(plan_rows[0]["compare_arg"], "")
            self.assertEqual(plan_rows[0]["required_report_sum"], "")
            self.assertEqual(plan_rows[0]["required_summary_sum_delta"], "")

    def test_recommendation_rejects_truth_supported_loss(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sweep = root / "sweep.tsv"
            write_tsv(
                sweep,
                [
                    recommendation_row("0", "4", "4", "1", "1", "3", "3", "0"),
                    recommendation_row("0.1", "4", "3", "1", "1", "3", "2", "1"),
                    recommendation_row("0.5", "4", "0", "1", "0", "3", "0", "3"),
                ],
            )

            out = root / "aggregate.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--sweep",
                    f"truthy={sweep}",
                    "--group-by",
                    "all",
                    "--recommend",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["threshold"]: row for row in read_tsv(out)}
            self.assertEqual(rows["0.1"]["recommended"], "true")
            self.assertEqual(rows["0.1"]["recommendation_rank"], "1")
            self.assertEqual(rows["0.1"]["recommendation_status"], "recommended")
            self.assertEqual(rows["0.5"]["recommended"], "false")
            self.assertEqual(rows["0.5"]["recommendation_status"], "rejected")
            self.assertIn("truth_supported_recall_below_min", rows["0.5"]["recommendation_reason"])
            self.assertEqual(rows["0.5"]["truth_uncontained_drop_rate"], "1")

    def test_recommendation_can_require_retained_consolidating_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sweep = root / "sweep.tsv"
            write_tsv(
                sweep,
                [
                    recommendation_row(
                        "0",
                        "4",
                        "4",
                        "1",
                        "1",
                        "3",
                        "3",
                        "0",
                        consolidating="2",
                        kept_consolidating="2",
                        truth_uncontained_consolidating="1",
                        kept_truth_uncontained_consolidating="1",
                        dropped_truth_uncontained_consolidating="0",
                    ),
                    recommendation_row(
                        "0.5",
                        "4",
                        "1",
                        "1",
                        "1",
                        "3",
                        "0",
                        "3",
                        consolidating="2",
                        kept_consolidating="0",
                        truth_uncontained_consolidating="1",
                        kept_truth_uncontained_consolidating="0",
                        dropped_truth_uncontained_consolidating="1",
                    ),
                ],
            )

            out = root / "aggregate.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--sweep",
                    f"consolidating={sweep}",
                    "--group-by",
                    "all",
                    "--recommend",
                    "--min-kept-consolidating-records",
                    "1",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["threshold"]: row for row in read_tsv(out)}
            self.assertEqual(rows["0"]["recommended"], "true")
            self.assertEqual(rows["0"]["kept_consolidating_records"], "2")
            self.assertEqual(rows["0.5"]["recommendation_status"], "rejected")
            self.assertIn(
                "kept_consolidating_records_below_min",
                rows["0.5"]["recommendation_reason"],
            )
            self.assertEqual(
                rows["0.5"]["truth_uncontained_consolidating_drop_rate"],
                "1",
            )

    def test_recommendation_can_require_exact_existing_container_evidence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sweep = root / "sweep.tsv"
            write_tsv(
                sweep,
                [
                    recommendation_row(
                        "0",
                        "3",
                        "3",
                        "3",
                        "3",
                        "0",
                        "0",
                        "0",
                        existing_container="3",
                        existing_container_same_component="3",
                        existing_container_exact="3",
                    ),
                    recommendation_row(
                        "0.1",
                        "3",
                        "0",
                        "3",
                        "0",
                        "0",
                        "0",
                        "0",
                        existing_container="3",
                        existing_container_same_component="3",
                        existing_container_exact="3",
                    ),
                ],
            )

            out = root / "aggregate.tsv"
            recommendation_out = root / "recommendations.tsv"
            variant_plan_out = root / "variant_plan.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--sweep",
                    f"exact={sweep}",
                    "--group-by",
                    "all",
                    "--recommend",
                    "--min-existing-container-exact-records",
                    "1",
                    "--base-compare-arg",
                    "--mintx-component-boundary-join-max-patches 8",
                    "--recommendation-out",
                    str(recommendation_out),
                    "--variant-plan-out",
                    str(variant_plan_out),
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["threshold"]: row for row in read_tsv(out)}
            self.assertEqual(rows["0"]["recommended"], "true")
            self.assertEqual(rows["0"]["existing_container_exact_records"], "3")
            self.assertEqual(rows["0.1"]["recommendation_status"], "rejected")
            self.assertIn(
                "truth_supported_recall_below_min",
                rows["0.1"]["recommendation_reason"],
            )

            recommendations = read_tsv(recommendation_out)
            self.assertEqual(recommendations[0]["recommended"], "true")
            self.assertEqual(
                recommendations[0]["required_report_sum"],
                "boundary_join_candidate_sweep_gate_existing_container_exact_records>=1",
            )
            plan_rows = read_tsv(variant_plan_out)
            self.assertEqual(
                plan_rows[0]["required_report_sum"],
                "boundary_join_candidate_sweep_gate_existing_container_exact_records>=1",
            )

    def test_recommendation_can_require_non_existing_truth_supported_evidence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sweep = root / "sweep.tsv"
            write_tsv(
                sweep,
                [
                    recommendation_row(
                        "0",
                        "4",
                        "4",
                        "1",
                        "1",
                        "3",
                        "3",
                        "0",
                        truth_supported_non_existing_container="1",
                        kept_truth_supported_non_existing_container="1",
                        truth_uncontained_non_existing_container="3",
                        kept_truth_uncontained_non_existing_container="3",
                        dropped_truth_uncontained_non_existing_container="0",
                    ),
                    recommendation_row(
                        "0.5",
                        "4",
                        "1",
                        "1",
                        "0",
                        "3",
                        "1",
                        "2",
                        truth_supported_non_existing_container="1",
                        kept_truth_supported_non_existing_container="0",
                        truth_uncontained_non_existing_container="3",
                        kept_truth_uncontained_non_existing_container="1",
                        dropped_truth_uncontained_non_existing_container="2",
                    ),
                ],
            )

            out = root / "aggregate.tsv"
            recommendation_out = root / "recommendations.tsv"
            variant_plan_out = root / "variant_plan.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--sweep",
                    f"noncontainer={sweep}",
                    "--group-by",
                    "all",
                    "--recommend",
                    "--min-kept-truth-supported-non-existing-container-records",
                    "1",
                    "--base-compare-arg",
                    "--mintx-component-boundary-join-max-patches 8",
                    "--recommendation-out",
                    str(recommendation_out),
                    "--variant-plan-out",
                    str(variant_plan_out),
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["threshold"]: row for row in read_tsv(out)}
            self.assertEqual(rows["0"]["recommended"], "true")
            self.assertEqual(
                rows["0"]["kept_truth_supported_non_existing_container_records"],
                "1",
            )
            self.assertEqual(rows["0.5"]["recommendation_status"], "rejected")
            self.assertIn(
                "kept_truth_supported_non_existing_container_records_below_min",
                rows["0.5"]["recommendation_reason"],
            )

            recommendations = read_tsv(recommendation_out)
            self.assertEqual(recommendations[0]["recommended"], "true")
            self.assertEqual(
                recommendations[0]["required_report_sum"],
                (
                    "boundary_join_candidate_sweep_gate_kept_truth_supported_"
                    "non_existing_container_records>=1"
                ),
            )
            plan_rows = read_tsv(variant_plan_out)
            self.assertEqual(
                plan_rows[0]["required_report_sum"],
                (
                    "boundary_join_candidate_sweep_gate_kept_truth_supported_"
                    "non_existing_container_records>=1"
                ),
            )


def write_run(
    root: Path,
    seed: str,
    variant: str,
    positive: str,
    kept_positive: str,
    rejected: str,
    kept_rejected: str,
    truth_uncontained: str,
    dropped_truth_uncontained: str,
) -> None:
    run_dir = root / seed
    run_dir.mkdir()
    sweep = run_dir / "sweep.tsv"
    write_sweep(
        sweep,
        positive,
        kept_positive,
        rejected,
        kept_rejected,
        truth_uncontained,
        dropped_truth_uncontained,
    )
    write_tsv(
        run_dir / "matrix.tsv",
        [
            {
                "variant": variant,
                "boundary_join_candidate_sweep_status": "ok",
                "boundary_join_candidate_sweep": str(sweep),
            }
        ],
    )


def write_sweep(
    path: Path,
    positive: str,
    kept_positive: str,
    rejected: str,
    kept_rejected: str,
    truth_uncontained: str,
    dropped_truth_uncontained: str,
    required_eval_sum_delta: str = "",
    candidate_delta_gate: str = "",
    required_summary_sum_delta: str = "",
) -> None:
    positive_count = int(positive)
    kept_positive_count = int(kept_positive)
    rejected_count = int(rejected)
    kept_rejected_count = int(kept_rejected)
    truth_uncontained_count = int(truth_uncontained)
    dropped_truth_uncontained_count = int(dropped_truth_uncontained)
    records = positive_count + rejected_count
    kept_records = kept_positive_count + kept_rejected_count
    write_tsv(
        path,
        [
            {
                "label": "mintx",
                "source": str(path.with_suffix(".fa")),
                "threshold": "0.1",
                "records": str(records),
                "kept_records": str(kept_records),
                "dropped_records": str(records - kept_records),
                "positive_records": positive,
                "kept_positive_records": kept_positive,
                "dropped_positive_records": str(positive_count - kept_positive_count),
                "rejected_records": rejected,
                "kept_rejected_records": kept_rejected,
                "dropped_rejected_records": str(rejected_count - kept_rejected_count),
                "truth_uncontained_records": truth_uncontained,
                "kept_truth_uncontained_records": str(
                    truth_uncontained_count - dropped_truth_uncontained_count
                ),
                "dropped_truth_uncontained_records": dropped_truth_uncontained,
                "accepted_records": kept_positive,
                "accepted_kept": kept_positive,
                "accepted_dropped": "0",
                "required_eval_sum_delta": required_eval_sum_delta,
                "candidate_delta_gate": candidate_delta_gate,
                "required_summary_sum_delta": required_summary_sum_delta,
            }
        ],
    )


def summary_row(tool: str, species: str, scenario: str, sweep: Path) -> dict[str, str]:
    return {
        "tool": tool,
        "species": species,
        "scenario": scenario,
        "status": "ok",
        "boundary_join_candidate_sweep_status": "ok",
        "boundary_join_candidate_sweep": str(sweep),
    }


def recommendation_row(
    threshold: str,
    records: str,
    kept_records: str,
    truth_supported: str,
    kept_truth_supported: str,
    truth_uncontained: str,
    kept_truth_uncontained: str,
    dropped_truth_uncontained: str,
    consolidating: str = "0",
    kept_consolidating: str = "0",
    truth_supported_consolidating: str = "0",
    kept_truth_supported_consolidating: str = "0",
    truth_uncontained_consolidating: str = "0",
    kept_truth_uncontained_consolidating: str = "0",
    dropped_truth_uncontained_consolidating: str = "0",
    existing_container: str = "0",
    existing_container_same_component: str = "0",
    existing_container_exact: str = "0",
    existing_container_prefix: str = "0",
    existing_container_suffix: str = "0",
    existing_container_internal: str = "0",
    non_existing_container: str = "0",
    kept_non_existing_container: str = "0",
    truth_supported_non_existing_container: str = "0",
    kept_truth_supported_non_existing_container: str = "0",
    truth_uncontained_non_existing_container: str = "0",
    kept_truth_uncontained_non_existing_container: str = "0",
    dropped_truth_uncontained_non_existing_container: str = "0",
) -> dict[str, str]:
    truth_supported_count = int(truth_supported)
    kept_truth_supported_count = int(kept_truth_supported)
    records_count = int(records)
    kept_records_count = int(kept_records)
    truth_uncontained_count = int(truth_uncontained)
    kept_truth_uncontained_count = int(kept_truth_uncontained)
    consolidating_count = int(consolidating)
    kept_consolidating_count = int(kept_consolidating)
    truth_supported_consolidating_count = int(truth_supported_consolidating)
    kept_truth_supported_consolidating_count = int(
        kept_truth_supported_consolidating
    )
    truth_uncontained_consolidating_count = int(truth_uncontained_consolidating)
    kept_truth_uncontained_consolidating_count = int(
        kept_truth_uncontained_consolidating
    )
    non_existing_container_count = int(non_existing_container)
    kept_non_existing_container_count = int(kept_non_existing_container)
    truth_supported_non_existing_container_count = int(
        truth_supported_non_existing_container
    )
    kept_truth_supported_non_existing_container_count = int(
        kept_truth_supported_non_existing_container
    )
    return {
        "label": "mintx",
        "source": "candidates.fa",
        "threshold": threshold,
        "records": records,
        "kept_records": kept_records,
        "dropped_records": str(records_count - kept_records_count),
        "positive_records": truth_supported,
        "kept_positive_records": kept_truth_supported,
        "dropped_positive_records": str(truth_supported_count - kept_truth_supported_count),
        "rejected_records": truth_uncontained,
        "kept_rejected_records": kept_truth_uncontained,
        "dropped_rejected_records": str(truth_uncontained_count - kept_truth_uncontained_count),
        "truth_supported_records": truth_supported,
        "kept_truth_supported_records": kept_truth_supported,
        "dropped_truth_supported_records": str(truth_supported_count - kept_truth_supported_count),
        "truth_contained_records": truth_supported,
        "kept_truth_contained_records": kept_truth_supported,
        "dropped_truth_contained_records": str(truth_supported_count - kept_truth_supported_count),
        "truth_uncontained_records": truth_uncontained,
        "kept_truth_uncontained_records": kept_truth_uncontained,
        "dropped_truth_uncontained_records": dropped_truth_uncontained,
        "consolidating_records": consolidating,
        "kept_consolidating_records": kept_consolidating,
        "dropped_consolidating_records": str(
            consolidating_count - kept_consolidating_count
        ),
        "truth_supported_consolidating_records": truth_supported_consolidating,
        "kept_truth_supported_consolidating_records": (
            kept_truth_supported_consolidating
        ),
        "dropped_truth_supported_consolidating_records": str(
            truth_supported_consolidating_count
            - kept_truth_supported_consolidating_count
        ),
        "truth_uncontained_consolidating_records": truth_uncontained_consolidating,
        "kept_truth_uncontained_consolidating_records": (
            kept_truth_uncontained_consolidating
        ),
        "dropped_truth_uncontained_consolidating_records": (
            dropped_truth_uncontained_consolidating
        ),
        "existing_container_records": existing_container,
        "existing_container_same_component_records": (
            existing_container_same_component
        ),
        "existing_container_exact_records": existing_container_exact,
        "existing_container_prefix_records": existing_container_prefix,
        "existing_container_suffix_records": existing_container_suffix,
        "existing_container_internal_records": existing_container_internal,
        "non_existing_container_records": non_existing_container,
        "kept_non_existing_container_records": kept_non_existing_container,
        "dropped_non_existing_container_records": str(
            non_existing_container_count - kept_non_existing_container_count
        ),
        "truth_supported_non_existing_container_records": (
            truth_supported_non_existing_container
        ),
        "kept_truth_supported_non_existing_container_records": (
            kept_truth_supported_non_existing_container
        ),
        "dropped_truth_supported_non_existing_container_records": str(
            truth_supported_non_existing_container_count
            - kept_truth_supported_non_existing_container_count
        ),
        "truth_uncontained_non_existing_container_records": (
            truth_uncontained_non_existing_container
        ),
        "kept_truth_uncontained_non_existing_container_records": (
            kept_truth_uncontained_non_existing_container
        ),
        "dropped_truth_uncontained_non_existing_container_records": (
            dropped_truth_uncontained_non_existing_container
        ),
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
