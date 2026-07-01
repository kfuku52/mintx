#!/usr/bin/env python3
"""Tests for summarize_read_terminal_guard_effects.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_read_terminal_guard_effects.py")


class SummarizeReadTerminalGuardEffectsTest(unittest.TestCase):
    def test_aggregates_summary_sidecars_and_recommends_safe_guard(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            guard_a = root / "arabidopsis.guard.tsv"
            guard_b = root / "yeast.guard.tsv"
            write_guard_summary(
                guard_a,
                [
                    guard_row("any", 3, 2, 1, 2, 0, 3, 0, 2, 1, 1, 0, 0, 0, 2, 1, 1, "internal_variant_same_ends:1;mate_extends_source_right:1", ""),
                    {
                        **guard_row("non-internal-variant", 3, 2, 1, 1, 1, 2, 1, 2, 1, 1, 0, 0, 1, 2, 1, 0, "internal_variant_same_ends:1;mate_extends_source_right:1", "internal_variant_same_ends:1"),
                        "candidate_delta_gate": "recall_failure_completion_extend_transcripts<=-1",
                    },
                    guard_row("terminal-extension-or-overlap", 3, 2, 1, 1, 1, 2, 1, 2, 1, 1, 0, 0, 1, 2, 1, 0, "internal_variant_same_ends:1;mate_extends_source_right:1", "internal_variant_same_ends:1"),
                ],
            )
            write_guard_summary(
                guard_b,
                [
                    guard_row("any", 2, 1, 1, 1, 0, 2, 0, 2, 2, 0, 0, 0, 0, 2, 2, 0, "shared_prefix:1", ""),
                    guard_row("non-internal-variant", 2, 1, 1, 1, 0, 2, 0, 2, 2, 0, 0, 0, 0, 2, 2, 0, "shared_prefix:1", ""),
                    guard_row("terminal-extension-or-overlap", 2, 1, 1, 0, 1, 1, 1, 2, 2, 0, 1, 1, 0, 1, 1, 0, "shared_prefix:1", "shared_prefix:1"),
                ],
            )
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    {
                        "tool": "mintx",
                        "species": "arabidopsis",
                        "scenario": "degraded",
                        "read_terminal_applied_summary_status": "ok",
                        "read_terminal_applied_summary_guard": guard_a.name,
                    },
                    {
                        "tool": "mintx",
                        "species": "yeast",
                        "scenario": "degraded",
                        "read_terminal_applied_summary_status": "ok",
                        "read_terminal_applied_summary_guard": guard_b.name,
                    },
                    {
                        "tool": "rnaspades",
                        "species": "yeast",
                        "scenario": "degraded",
                        "read_terminal_applied_summary_status": "ok",
                        "read_terminal_applied_summary_guard": guard_b.name,
                    },
                ],
            )
            out = root / "guard_effects.tsv"
            per_run = root / "guard_effects.per_run.tsv"
            recommendation_out = root / "guard_effects.recommendations.tsv"
            single_recommendation_out = root / "guard_effects.single_recommendation.tsv"
            variant_plan_out = root / "guard_effects.variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    f"panel={summary}",
                    "--recommend",
                    "--out",
                    str(out),
                    "--per-run-out",
                    str(per_run),
                    "--recommendation-out",
                    str(recommendation_out),
                    "--single-recommendation-out",
                    str(single_recommendation_out),
                    "--variant-plan-out",
                    str(variant_plan_out),
                ],
                check=True,
            )

            rows = {row["guard"]: row for row in read_tsv(out)}
            baseline = rows["any"]
            self.assertEqual(baseline["recommendation_status"], "baseline_guard")
            self.assertEqual(baseline["effective_reject_rows"], "0")

            non_internal = rows["non-internal-variant"]
            self.assertEqual(non_internal["recommended"], "true")
            self.assertEqual(non_internal["recommendation_rank"], "1")
            self.assertEqual(non_internal["recommendation_status"], "recommended")
            self.assertEqual(non_internal["runs"], "2")
            self.assertEqual(non_internal["final_step_rows"], "5")
            self.assertEqual(non_internal["effective_reject_rows"], "1")
            self.assertEqual(non_internal["truth_supported_retention"], "1")
            self.assertEqual(non_internal["truth_contained_retention"], "1")
            self.assertEqual(non_internal["contains_truth_retention"], "")
            self.assertEqual(non_internal["truth_uncontained_reject_fraction"], "1")
            self.assertEqual(
                non_internal["guard_fail_relation_counts"],
                "internal_variant_same_ends:1",
            )

            terminal = rows["terminal-extension-or-overlap"]
            self.assertEqual(terminal["recommended"], "false")
            self.assertEqual(
                terminal["recommendation_reason"],
                "truth_supported_retention_below_min",
            )
            self.assertEqual(terminal["truth_supported_retention"], "0.75")
            self.assertEqual(terminal["truth_uncontained_reject_fraction"], "1")

            per_run_rows = read_tsv(per_run)
            self.assertEqual(len(per_run_rows), 6)
            self.assertEqual(
                {row["_summary_species"] for row in per_run_rows},
                {"arabidopsis", "yeast"},
            )
            recommendations = read_tsv(recommendation_out)
            self.assertEqual(len(recommendations), 1)
            self.assertEqual(recommendations[0]["recommended"], "true")
            self.assertEqual(recommendations[0]["guard"], "non-internal-variant")
            self.assertEqual(recommendations[0]["contains_truth_retention"], "")
            self.assertEqual(
                recommendations[0]["compare_variant"],
                "guard_non-internal-variant",
            )
            self.assertEqual(
                recommendations[0]["compare_variant_arg"],
                "--compare-variant guard_non-internal-variant '--mintx-component-read-terminal-extend-require-max-shared-path-relation non-internal-variant'",
            )
            self.assertEqual(
                recommendations[0]["compare_arg"],
                "--mintx-component-read-terminal-extend-require-max-shared-path-relation non-internal-variant",
            )
            self.assertEqual(
                recommendations[0]["required_report_sum"],
                "read_terminal_applied_summary_guard_mate_evaluated_rows>=1",
            )
            self.assertEqual(
                recommendations[0]["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            single_recommendations = read_tsv(single_recommendation_out)
            self.assertEqual(len(single_recommendations), 1)
            self.assertEqual(single_recommendations[0]["recommended"], "true")
            self.assertEqual(single_recommendations[0]["guard"], "non-internal-variant")
            self.assertEqual(single_recommendations[0]["group_count"], "1")
            self.assertEqual(
                single_recommendations[0]["mintx_arg"],
                "--component-read-terminal-extend-require-max-shared-path-relation non-internal-variant",
            )
            variant_plan = read_tsv(variant_plan_out)
            self.assertEqual(len(variant_plan), 1)
            self.assertEqual(variant_plan[0]["recommended"], "true")
            self.assertEqual(variant_plan[0]["guard"], "non-internal-variant")
            self.assertEqual(variant_plan[0]["contains_truth_retention"], "")
            self.assertEqual(
                variant_plan[0]["compare_variant"],
                recommendations[0]["compare_variant"],
            )
            self.assertEqual(
                variant_plan[0]["compare_arg"],
                "--mintx-component-read-terminal-extend-require-max-shared-path-relation non-internal-variant",
            )
            self.assertEqual(
                variant_plan[0]["compare_variant_arg"],
                recommendations[0]["compare_variant_arg"],
            )
            self.assertEqual(
                variant_plan[0]["required_report_sum"],
                recommendations[0]["required_report_sum"],
            )
            self.assertEqual(
                variant_plan[0]["required_summary_sum_delta"],
                recommendations[0]["required_summary_sum_delta"],
            )

    def test_recommendation_rejects_guard_that_drops_contains_truth_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            guard = root / "guard.tsv"
            write_guard_summary(
                guard,
                [
                    {
                        "guard": "any",
                        "final_step_rows": "3",
                        "mate_evaluated_rows": "2",
                        "guard_pass_rows": "2",
                        "guard_fail_rows": "0",
                        "effective_pass_rows": "3",
                        "effective_reject_rows": "0",
                        "truth_supported": "2",
                        "truth_contained": "1",
                        "contains_truth": "1",
                        "truth_uncontained": "1",
                        "guard_fail_truth_supported": "0",
                        "guard_fail_truth_contained": "0",
                        "guard_fail_contains_truth": "0",
                        "guard_fail_truth_uncontained": "0",
                        "effective_pass_truth_supported": "2",
                        "effective_pass_truth_contained": "1",
                        "effective_pass_contains_truth": "1",
                        "effective_pass_truth_uncontained": "1",
                    },
                    {
                        "guard": "non-internal-variant",
                        "final_step_rows": "3",
                        "mate_evaluated_rows": "2",
                        "guard_pass_rows": "1",
                        "guard_fail_rows": "1",
                        "effective_pass_rows": "2",
                        "effective_reject_rows": "1",
                        "truth_supported": "2",
                        "truth_contained": "1",
                        "contains_truth": "1",
                        "truth_uncontained": "1",
                        "guard_fail_truth_supported": "0",
                        "guard_fail_truth_contained": "0",
                        "guard_fail_contains_truth": "1",
                        "guard_fail_truth_uncontained": "1",
                        "effective_pass_truth_supported": "2",
                        "effective_pass_truth_contained": "1",
                        "effective_pass_contains_truth": "0",
                        "effective_pass_truth_uncontained": "0",
                    },
                ],
            )
            out = root / "guard_effects.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--guard-summary",
                    f"case={guard}",
                    "--recommend",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["guard"]: row for row in read_tsv(out)}
            candidate = rows["non-internal-variant"]
            self.assertEqual(candidate["recommended"], "false")
            self.assertEqual(
                candidate["recommendation_reason"],
                "contains_truth_retention_below_min",
            )
            self.assertEqual(candidate["contains_truth_retention"], "0")

    def test_can_group_by_summary_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            guard_a = root / "a.tsv"
            guard_b = root / "b.tsv"
            write_guard_summary(
                guard_a,
                [guard_row("non-internal-variant", 3, 2, 1, 1, 1, 2, 1, 1, 1, 1, 0, 0, 1, 1, 1, 0, "internal_variant_same_ends:1", "internal_variant_same_ends:1")],
            )
            write_guard_summary(
                guard_b,
                [guard_row("non-internal-variant", 2, 1, 1, 1, 0, 2, 0, 2, 2, 0, 0, 0, 0, 2, 2, 0, "mate_extends_source_right:1", "")],
            )
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [
                    {
                        "tool": "mintx",
                        "species": "arabidopsis",
                        "read_terminal_applied_summary_status": "ok",
                        "read_terminal_applied_summary_guard": str(guard_a),
                    },
                    {
                        "tool": "mintx",
                        "species": "yeast",
                        "read_terminal_applied_summary_status": "ok",
                        "read_terminal_applied_summary_guard": str(guard_b),
                    },
                ],
            )
            filters = root / "partial_completion_plan_summary.recommendations.tsv"
            write_tsv(
                filters,
                [
                    {
                        "group": "species=arabidopsis",
                        "recommended": "true",
                        "next_recommendation_stage": (
                            "read_terminal_candidate_recommendations"
                        ),
                        "summary_filter_group_paths": "partial.tsv;guard.tsv",
                        "required_report_sum": (
                            "component_path_read_terminal_extended_paths>=1"
                        ),
                        "required_eval_sum_delta": "interval_covered_50_recall>=0",
                        "candidate_delta_gate": (
                            "recall_failure_completion_hit_partial_transcripts<=0"
                        ),
                        "required_summary_sum_delta": (
                            "recall_failure_completion_hit_partial_transcripts<=0"
                        ),
                    }
                ],
            )
            out = root / "grouped.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--summary-filter-groups",
                    str(filters),
                    "--summary-filter-group-next-stage",
                    "read_terminal_candidate_recommendations",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["group"]: row for row in read_tsv(out)}
            self.assertEqual(set(rows), {"species=arabidopsis"})
            self.assertEqual(
                rows["species=arabidopsis"]["effective_reject_rows"],
                "1",
            )
            self.assertEqual(
                rows["species=arabidopsis"]["summary_filter_group_paths"],
                "partial.tsv;guard.tsv",
            )
            self.assertEqual(
                rows["species=arabidopsis"]["summary_filter_group_next_stage"],
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                rows["species=arabidopsis"]["required_report_sum"],
                "component_path_read_terminal_extended_paths>=1",
            )
            self.assertEqual(
                rows["species=arabidopsis"]["required_eval_sum_delta"],
                "interval_covered_50_recall>=0",
            )
            self.assertEqual(
                rows["species=arabidopsis"]["candidate_delta_gate"],
                "recall_failure_completion_hit_partial_transcripts<=0",
            )
            self.assertEqual(
                rows["species=arabidopsis"]["required_summary_sum_delta"],
                "recall_failure_completion_hit_partial_transcripts<=0",
            )

    def test_recommendation_can_require_truth_uncontained_rejection(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            guard_summary = root / "guard.tsv"
            relations = "internal_variant_same_ends:1;shared_prefix:1;terminal_path_overlap:1"
            write_guard_summary(
                guard_summary,
                [
                    guard_row(
                        "any",
                        3,
                        3,
                        0,
                        3,
                        0,
                        3,
                        0,
                        1,
                        1,
                        1,
                        0,
                        0,
                        0,
                        1,
                        1,
                        1,
                        relations,
                        "",
                    ),
                    guard_row(
                        "non-internal-variant",
                        3,
                        3,
                        0,
                        2,
                        1,
                        2,
                        1,
                        1,
                        1,
                        1,
                        0,
                        0,
                        0,
                        1,
                        1,
                        1,
                        relations,
                        "internal_variant_same_ends:1",
                    ),
                    guard_row(
                        "terminal-overlap",
                        3,
                        3,
                        0,
                        2,
                        1,
                        2,
                        1,
                        1,
                        1,
                        1,
                        0,
                        0,
                        1,
                        1,
                        1,
                        0,
                        relations,
                        "shared_prefix:1",
                    ),
                ],
            )
            out = root / "guard_effects.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--guard-summary",
                    str(guard_summary),
                    "--recommend",
                    "--min-truth-uncontained-reject-rows",
                    "1",
                    "--min-truth-uncontained-reject-fraction",
                    "0.5",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["guard"]: row for row in read_tsv(out)}
            self.assertEqual(rows["non-internal-variant"]["recommended"], "false")
            self.assertEqual(
                rows["non-internal-variant"]["recommendation_reason"],
                "below_min_truth_uncontained_reject_rows",
            )
            self.assertEqual(rows["terminal-overlap"]["recommended"], "true")
            self.assertEqual(
                rows["terminal-overlap"]["recommendation_status"],
                "recommended",
            )

    def test_require_recommendation_fails_when_no_group_candidate_passes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            guard_summary = root / "guard.tsv"
            write_guard_summary(
                guard_summary,
                [
                    guard_row(
                        "any",
                        2,
                        2,
                        0,
                        2,
                        0,
                        2,
                        0,
                        1,
                        1,
                        0,
                        0,
                        0,
                        0,
                        1,
                        1,
                        0,
                        "mate_extends_source_right:2",
                        "",
                    ),
                    guard_row(
                        "terminal-overlap",
                        2,
                        2,
                        0,
                        2,
                        0,
                        2,
                        0,
                        1,
                        1,
                        0,
                        0,
                        0,
                        0,
                        1,
                        1,
                        0,
                        "mate_extends_source_right:2",
                        "",
                    ),
                ],
            )
            out = root / "guard_effects.tsv"
            recommendation_out = root / "guard_effects.recommendations.tsv"

            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--guard-summary",
                    str(guard_summary),
                    "--require-recommendation",
                    "--out",
                    str(out),
                    "--recommendation-out",
                    str(recommendation_out),
                ],
                check=False,
                capture_output=True,
                text=True,
            )

            self.assertEqual(result.returncode, 1)
            self.assertIn("no recommended read-terminal guard", result.stderr)
            self.assertTrue(out.exists())
            rows = {row["guard"]: row for row in read_tsv(out)}
            self.assertEqual(
                rows["terminal-overlap"]["recommendation_reason"],
                "below_min_effective_reject_rows",
            )
            recommendations = read_tsv(recommendation_out)
            self.assertEqual(recommendations[0]["recommended"], "false")
            self.assertEqual(
                recommendations[0]["recommendation_status"],
                "no_recommendation",
            )
            self.assertIn(
                "terminal-overlap=rejected:below_min_effective_reject_rows",
                recommendations[0]["recommendation_reason"],
            )

    def test_require_single_recommendation_fails_when_group_guards_differ(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            guard_a = root / "a.guard.tsv"
            guard_b = root / "b.guard.tsv"
            write_guard_summary(
                guard_a,
                [
                    guard_row("any", 2, 2, 0, 2, 0, 2, 0, 1, 1, 1, 0, 0, 0, 1, 1, 1, "internal_variant_same_ends:1;shared_prefix:1", ""),
                    guard_row("non-internal-variant", 2, 2, 0, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1, 0, "internal_variant_same_ends:1;shared_prefix:1", "internal_variant_same_ends:1"),
                    guard_row("terminal-overlap", 2, 2, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 1, "internal_variant_same_ends:1;shared_prefix:1", "shared_prefix:1"),
                ],
            )
            write_guard_summary(
                guard_b,
                [
                    guard_row("any", 2, 2, 0, 2, 0, 2, 0, 1, 1, 1, 0, 0, 0, 1, 1, 1, "internal_variant_same_ends:1;shared_prefix:1", ""),
                    guard_row("non-internal-variant", 2, 2, 0, 2, 0, 2, 0, 1, 1, 1, 0, 0, 0, 1, 1, 1, "internal_variant_same_ends:1;shared_prefix:1", ""),
                    guard_row("terminal-overlap", 2, 2, 0, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1, 0, "internal_variant_same_ends:1;shared_prefix:1", "shared_prefix:1"),
                ],
            )
            out = root / "guard_effects.tsv"
            single_recommendation_out = root / "guard_effects.single.tsv"

            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--guard-summary",
                    f"a={guard_a}",
                    "--guard-summary",
                    f"b={guard_b}",
                    "--group-by",
                    "summary_label",
                    "--require-single-recommendation",
                    "--out",
                    str(out),
                    "--single-recommendation-out",
                    str(single_recommendation_out),
                ],
                check=False,
                capture_output=True,
                text=True,
            )

            self.assertEqual(result.returncode, 1)
            self.assertIn("multiple_recommended_guards", result.stderr)
            single_rows = read_tsv(single_recommendation_out)
            self.assertEqual(single_rows[0]["recommended"], "false")
            self.assertEqual(
                single_rows[0]["recommendation_status"],
                "multiple_recommended_guards",
            )
            self.assertIn("non-internal-variant=a", single_rows[0]["recommendation_reason"])
            self.assertIn("terminal-overlap=b", single_rows[0]["recommendation_reason"])

    def test_min_input_rows_floor_rejects_one_off_guard_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            guard_summary = root / "guard.tsv"
            write_guard_summary(
                guard_summary,
                [
                    guard_row(
                        "any",
                        3,
                        2,
                        1,
                        2,
                        0,
                        3,
                        0,
                        2,
                        1,
                        1,
                        0,
                        0,
                        0,
                        2,
                        1,
                        1,
                        "internal_variant_same_ends:1;mate_extends_source_right:1",
                        "",
                    ),
                    guard_row(
                        "non-internal-variant",
                        3,
                        2,
                        1,
                        1,
                        1,
                        2,
                        1,
                        2,
                        1,
                        1,
                        0,
                        0,
                        1,
                        2,
                        1,
                        0,
                        "internal_variant_same_ends:1;mate_extends_source_right:1",
                        "internal_variant_same_ends:1",
                    ),
                ],
            )
            out = root / "guard_effects.tsv"
            recommendation_out = root / "guard_effects.recommendations.tsv"
            variant_plan_out = root / "guard_effects.variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--guard-summary",
                    str(guard_summary),
                    "--out",
                    str(out),
                    "--recommendation-out",
                    str(recommendation_out),
                    "--variant-plan-out",
                    str(variant_plan_out),
                    "--min-input-rows",
                    "2",
                ],
                check=True,
            )

            rows = {row["guard"]: row for row in read_tsv(out)}
            self.assertEqual(
                rows["non-internal-variant"]["recommendation_status"],
                "rejected",
            )
            self.assertEqual(
                rows["non-internal-variant"]["recommendation_reason"],
                "input_rows_below_min",
            )
            recommendations = read_tsv(recommendation_out)
            self.assertEqual(recommendations[0]["recommended"], "false")
            self.assertEqual(
                recommendations[0]["recommendation_status"],
                "no_recommendation",
            )
            plan_rows = read_tsv(variant_plan_out)
            self.assertEqual(plan_rows[0]["compare_arg"], "")
            self.assertEqual(plan_rows[0]["required_report_sum"], "")
            self.assertEqual(plan_rows[0]["required_summary_sum_delta"], "")


def guard_row(
    guard: str,
    final_step_rows: int,
    mate_evaluated_rows: int,
    no_mate_rows: int,
    guard_pass_rows: int,
    guard_fail_rows: int,
    effective_pass_rows: int,
    effective_reject_rows: int,
    truth_supported: int,
    truth_contained: int,
    truth_uncontained: int,
    guard_fail_truth_supported: int,
    guard_fail_truth_contained: int,
    guard_fail_truth_uncontained: int,
    effective_pass_truth_supported: int,
    effective_pass_truth_contained: int,
    effective_pass_truth_uncontained: int,
    mate_relation_counts: str,
    guard_fail_relation_counts: str,
) -> dict[str, str]:
    return {
        "guard": guard,
        "final_step_rows": str(final_step_rows),
        "mate_evaluated_rows": str(mate_evaluated_rows),
        "no_mate_rows": str(no_mate_rows),
        "guard_pass_rows": str(guard_pass_rows),
        "guard_fail_rows": str(guard_fail_rows),
        "effective_pass_rows": str(effective_pass_rows),
        "effective_reject_rows": str(effective_reject_rows),
        "truth_supported": str(truth_supported),
        "truth_contained": str(truth_contained),
        "truth_uncontained": str(truth_uncontained),
        "guard_fail_truth_supported": str(guard_fail_truth_supported),
        "guard_fail_truth_contained": str(guard_fail_truth_contained),
        "guard_fail_truth_uncontained": str(guard_fail_truth_uncontained),
        "effective_pass_truth_supported": str(effective_pass_truth_supported),
        "effective_pass_truth_contained": str(effective_pass_truth_contained),
        "effective_pass_truth_uncontained": str(effective_pass_truth_uncontained),
        "mate_relation_counts": mate_relation_counts,
        "guard_fail_relation_counts": guard_fail_relation_counts,
    }


def write_guard_summary(path: Path, rows: list[dict[str, str]]) -> None:
    write_tsv(path, rows)


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = sorted({field for row in rows for field in row})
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
