#!/usr/bin/env python3
"""Tests for write_post_prefix_graft_variant_plan.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("write_post_prefix_graft_variant_plan.py")


class WritePostPrefixGraftVariantPlanTest(unittest.TestCase):
    def test_writes_contained_record_activity_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "plans" / "postprefix.variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--out",
                    str(out),
                    "--min-anchor-bases",
                    "80",
                    "--min-added-bases",
                    "80",
                    "--max-patches",
                    "8",
                    "--min-replaced-sources",
                    "2",
                    "--min-contained-records",
                    "3",
                    "--candidate-delta-gate",
                    "recall_failure_completion_extend_then_stitch_transcripts<=-1",
                    "--required-eval-sum-delta",
                    "interval_covered_75_recall>=0",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["compare_variant"], "postprefix_a80_add80_max8_r2_c3")
            self.assertIn(
                "--mintx-component-read-terminal-extend-preset "
                "degraded-prefix1-longest-terminal-contained-source",
                row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-post-prefix-graft-min-contained-records 3",
                row["compare_arg"],
            )
            self.assertEqual(
                row["required_report_sum"],
                "component_path_read_terminal_post_prefix_graft_contained_source_records>=3",
            )
            self.assertEqual(
                row["candidate_delta_gate"],
                "recall_failure_completion_extend_then_stitch_transcripts<=-1",
            )
            self.assertEqual(
                row["required_eval_sum_delta"],
                "interval_covered_75_recall>=0",
            )
            self.assertIn(
                "--compare-variant postprefix_a80_add80_max8_r2_c3",
                row["compare_variant_arg"],
            )

    def test_falls_back_to_replaced_source_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--out",
                    str(out),
                    "--base-compare-arg=--mintx-component-read-terminal-extend",
                    "--min-contained-records",
                    "0",
                    "--min-replaced-sources",
                    "1",
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(
                row["required_report_sum"],
                "component_path_read_terminal_post_prefix_graft_replaced_source_records>=1",
            )

    def test_recommendation_rows_carry_partial_completion_gates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            recommendations = root / "partial.recommendations.tsv"
            write_tsv(
                recommendations,
                [
                    {
                        "group": "species=arabidopsis,scenario=degraded",
                        "recommended": "true",
                        "summary_filter_args": (
                            "--variant-delta-summary-filter species=arabidopsis"
                        ),
                        "next_recommendation_stage": (
                            "read_terminal_mate_union_recommendations"
                        ),
                        "required_report_sum": (
                            "component_path_read_terminal_extended_paths>=1"
                        ),
                        "required_eval_sum_delta": "interval_covered_75_recall>=0",
                        "candidate_delta_gate": (
                            "recall_failure_completion_extend_then_stitch_transcripts<=-1"
                        ),
                        "required_summary_sum_delta": (
                            "recall_failure_completion_extend_then_stitch_transcripts<=-1"
                        ),
                        "next_replay_phase": "mate_union_stitch",
                        "next_replay_order": "2",
                    },
                    {
                        "group": "species=yeast,scenario=degraded",
                        "recommended": "false",
                    },
                ],
            )
            out = root / "postprefix.variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--out",
                    str(out),
                    "--recommendation-in",
                    str(recommendations),
                    "--require-recommendation",
                    "--base-compare-arg=--mintx-component-read-terminal-extend-preset "
                    "degraded-prefix1-longest-source",
                    "--required-report-sum",
                    "component_path_read_terminal_post_prefix_graft_patch_paths>=1",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["group"], "species=arabidopsis,scenario=degraded")
            self.assertEqual(
                row["compare_variant"],
                "postprefix_a80_add80_max8_r2_c3_species_arabidopsis_scenario_degraded",
            )
            self.assertEqual(
                row["required_report_sum"],
                "component_path_read_terminal_extended_paths>=1;"
                "component_path_read_terminal_post_prefix_graft_patch_paths>=1;"
                "component_path_read_terminal_post_prefix_graft_contained_source_records>=3",
            )
            self.assertEqual(
                row["required_eval_sum_delta"],
                "interval_covered_75_recall>=0",
            )
            self.assertEqual(
                row["candidate_delta_gate"],
                "recall_failure_completion_extend_then_stitch_transcripts<=-1",
            )
            self.assertEqual(
                row["required_summary_sum_delta"],
                "recall_failure_completion_extend_then_stitch_transcripts<=-1",
            )
            self.assertEqual(
                row["summary_filter_group_next_stage"],
                "read_terminal_mate_union_recommendations",
            )
            self.assertEqual(row["summary_filter_group_paths"], str(recommendations))
            self.assertEqual(
                row["summary_filter_group_replay_phase"],
                "mate_union_stitch",
            )
            self.assertEqual(row["summary_filter_group_replay_order"], "2")

    def test_recommendation_rows_can_carry_branch_replay_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            recommendations = root / "branch.rank1.tsv"
            write_tsv(
                recommendations,
                [
                    {
                        "group": "species=arabidopsis",
                        "recommended": "true",
                        "summary_filter_group_next_stage": (
                            "read_terminal_candidate_recommendations"
                        ),
                        "summary_filter_group_replay_phase": (
                            "guarded_terminal_extend"
                        ),
                        "summary_filter_group_replay_order": "1",
                        "summary_filter_group_paths": "partial.tsv;branch.tsv",
                    },
                ],
            )
            out = root / "postprefix.variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--out",
                    str(out),
                    "--recommendation-in",
                    str(recommendations),
                    "--base-compare-arg=--mintx-component-read-terminal-extend",
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(
                row["summary_filter_group_next_stage"],
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                row["summary_filter_group_replay_phase"],
                "guarded_terminal_extend",
            )
            self.assertEqual(row["summary_filter_group_replay_order"], "1")
            self.assertEqual(
                row["summary_filter_group_paths"],
                "partial.tsv;branch.tsv",
            )

    def test_recommendation_next_stage_filters_mixed_partial_queues(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            recommendations = root / "partial.recommendations.tsv"
            write_tsv(
                recommendations,
                [
                    {
                        "group": "species=arabidopsis",
                        "recommended": "true",
                        "next_recommendation_stage": (
                            "read_terminal_candidate_recommendations"
                        ),
                        "required_summary_sum_delta": (
                            "recall_failure_completion_extend_transcripts<=-1"
                        ),
                    },
                    {
                        "group": "species=yeast",
                        "recommended": "true",
                        "next_recommendation_stage": (
                            "read_terminal_mate_union_recommendations"
                        ),
                        "required_summary_sum_delta": (
                            "recall_failure_completion_extend_then_stitch_transcripts<=-1"
                        ),
                    },
                ],
            )
            out = root / "postprefix.variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--out",
                    str(out),
                    "--recommendation-in",
                    str(recommendations),
                    "--recommendation-next-stage",
                    "read_terminal_candidate_recommendations",
                    "--require-recommendation",
                    "--base-compare-arg=--mintx-component-read-terminal-extend",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["group"], "species=arabidopsis")
            self.assertEqual(
                rows[0]["next_recommendation_stage"],
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                rows[0]["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=-1",
            )

    def test_rejects_empty_base_compare_arg(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--out",
                    str(root / "variant_plan.tsv"),
                    "--base-compare-arg",
                    "",
                ],
                text=True,
                capture_output=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("--base-compare-arg must not be empty", result.stderr)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    unittest.main()
