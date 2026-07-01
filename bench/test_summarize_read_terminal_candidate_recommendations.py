#!/usr/bin/env python3
"""Tests for summarize_read_terminal_candidate_recommendations.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_read_terminal_candidate_recommendations.py")


class SummarizeReadTerminalCandidateRecommendationsTest(unittest.TestCase):
    def test_aggregates_summary_recommendations_into_variant_plan(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            recs = root / "recommendations"
            recs.mkdir()
            write_tsv(
                recs / "arabidopsis.seed1.tsv",
                [
                    recommendation_row(
                        gate="source_mean_cov>=4.500000",
                        compare_arg=(
                            "--mintx-component-read-terminal-extend-min-source-mean-cov 4.5"
                        ),
                        candidate_delta_gate=(
                            "recall_failure_completion_extend_transcripts<=-1"
                        ),
                        required_eval_sum_delta="interval_covered_75_recall>=0",
                        required_summary_sum_delta=(
                            "recall_failure_completion_hit_partial_transcripts<=0"
                        ),
                        supported_total="1",
                        supported_kept="1",
                        uncontained_total="1",
                        uncontained_dropped="1",
                        contained_records_kept="2",
                        contained_rows_kept="1",
                        accepted_kept="1",
                    )
                ],
            )
            write_tsv(
                recs / "arabidopsis.seed2.tsv",
                [
                    recommendation_row(
                        gate="source_mean_cov>=4.500000",
                        compare_arg=(
                            "--mintx-component-read-terminal-extend-min-source-mean-cov 4.5"
                        ),
                        supported_total="2",
                        supported_kept="2",
                        uncontained_total="2",
                        uncontained_dropped="1",
                        contained_records_kept="3",
                        contained_rows_kept="2",
                        accepted_kept="2",
                    )
                ],
            )
            write_tsv(
                recs / "yeast.tsv",
                [
                    recommendation_row(
                        gate=(
                            "candidate_terminal_same_component_shared_fraction<=0.200000"
                        ),
                        compare_arg=(
                            "--mintx-component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction 0.2 "
                            "--mintx-component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction 0.2"
                        ),
                        supported_total="1",
                        supported_kept="1",
                        uncontained_total="1",
                        uncontained_dropped="1",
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
                    summary_row("yeast", "seed1", "recommendations/yeast.tsv"),
                    {
                        **summary_row("mouse", "seed1", "recommendations/mouse.tsv"),
                        "read_terminal_candidate_summary_status": "missing_candidates",
                    },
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
                ],
                check=True,
            )

            aggregate = read_tsv(out)
            by_group = {row["group"]: row for row in aggregate}
            arabidopsis = by_group["species=arabidopsis,scenario=degraded"]
            self.assertEqual(arabidopsis["recommended"], "true")
            self.assertEqual(arabidopsis["recommendation_rank"], "1")
            self.assertEqual(arabidopsis["gate"], "source_mean_cov>=4.500000")
            self.assertEqual(arabidopsis["runs"], "2")
            self.assertEqual(arabidopsis["truth_supported_total"], "3")
            self.assertEqual(arabidopsis["truth_supported_kept"], "3")
            self.assertEqual(arabidopsis["truth_supported_recall"], "1")
            self.assertEqual(arabidopsis["truth_uncontained_total"], "3")
            self.assertEqual(arabidopsis["truth_uncontained_dropped"], "2")
            self.assertEqual(arabidopsis["truth_uncontained_drop_rate"], "0.666666666667")
            self.assertEqual(
                arabidopsis["candidate_contains_same_component_records_kept"],
                "5",
            )
            self.assertEqual(
                arabidopsis["candidate_contains_same_component_rows_kept"],
                "3",
            )
            self.assertEqual(
                arabidopsis["summary_filter_args"],
                "--variant-delta-summary-filter species=arabidopsis "
                "--variant-delta-summary-filter scenario=degraded",
            )

            per_run_rows = read_tsv(per_run)
            self.assertEqual(len(per_run_rows), 3)
            self.assertTrue(all(row["_recommendation_path"] for row in per_run_rows))

            rank1 = read_tsv(recommendations)
            self.assertEqual(len(rank1), 2)
            self.assertTrue(all(row["recommended"] == "true" for row in rank1))
            plan = read_tsv(variant_plan)
            self.assertEqual(len(plan), 2)
            self.assertEqual(plan[0]["compare_arg"], rank1[0]["compare_arg"])
            self.assertIn("--compare-variant", plan[0]["compare_variant_arg"])
            self.assertIn("rtcandidate_species_", plan[0]["compare_variant"])
            plan_by_group = {row["group"]: row for row in plan}
            self.assertEqual(
                plan[0]["required_report_sum"],
                "component_path_read_terminal_extended_paths>=1",
            )
            self.assertEqual(
                plan[0]["candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                plan[0]["required_eval_sum_delta"],
                "interval_covered_75_recall>=0",
            )
            self.assertEqual(
                plan[0]["required_summary_sum_delta"],
                "recall_failure_completion_hit_partial_transcripts<=0",
            )
            self.assertEqual(
                plan_by_group["species=yeast,scenario=degraded"]["candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                plan_by_group["species=yeast,scenario=degraded"]["required_eval_sum_delta"],
                "interval_covered_75_recall>=0",
            )
            self.assertEqual(
                plan_by_group["species=yeast,scenario=degraded"]["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=-1",
            )

    def test_rank_prefers_partial_containing_aggregate_gate_on_tie(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            recs = root / "recommendations.tsv"
            write_tsv(
                recs,
                [
                    recommendation_row(
                        gate="source_mean_cov>=5.000000",
                        compare_arg=(
                            "--mintx-component-read-terminal-extend-min-source-mean-cov 5"
                        ),
                        contained_records_kept="4",
                        contained_rows_kept="2",
                        accepted_kept="2",
                    ),
                    recommendation_row(
                        gate="candidate_max_same_component_shared_fraction<=0.400000",
                        compare_arg=(
                            "--mintx-component-read-terminal-extend-prefix-max-same-component-shared-fraction 0.4 "
                            "--mintx-component-read-terminal-extend-suffix-max-same-component-shared-fraction 0.4"
                        ),
                        contained_records_kept="1",
                        contained_rows_kept="1",
                        accepted_kept="2",
                    ),
                ],
            )
            summary = root / "panel_summary.tsv"
            write_tsv(summary, [summary_row("arabidopsis", "seed1", str(recs))])
            out = root / "aggregate.tsv"
            recommendations = root / "rank1.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--recommendation-out",
                    str(recommendations),
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--group-column",
                    "scenario",
                ],
                check=True,
            )

            rank1 = read_tsv(recommendations)[0]
            self.assertEqual(rank1["recommended"], "true")
            self.assertEqual(rank1["gate"], "source_mean_cov>=5.000000")
            self.assertEqual(
                rank1["candidate_contains_same_component_records_kept"],
                "4",
            )

    def test_summary_filter_groups_limit_summary_sidecars(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_tsv(root / "arabidopsis.tsv", [recommendation_row()])
            write_tsv(root / "yeast.tsv", [recommendation_row(uncontained_dropped="0")])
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
                            "read_terminal_candidate_recommendations"
                        ),
                        "next_replay_phase": "guarded_terminal_extend",
                        "next_replay_order": "1",
                        "summary_filter_group_paths": "partial.tsv;candidate.tsv",
                        "required_report_sum": (
                            "component_path_read_terminal_extended_paths>=1"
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
                            "read_terminal_mate_union_recommendations"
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
                    "read_terminal_candidate_recommendations",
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
                "partial.tsv;candidate.tsv",
            )
            self.assertEqual(
                aggregate[0]["summary_filter_group_next_stage"],
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                aggregate[0]["summary_filter_group_replay_phase"],
                "guarded_terminal_extend",
            )
            self.assertEqual(
                aggregate[0]["summary_filter_group_replay_order"],
                "1",
            )
            self.assertEqual(
                aggregate[0]["required_report_sum"],
                "component_path_read_terminal_extended_paths>=1",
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
                rank1[0]["required_eval_sum_delta"],
                (
                    "interval_covered_50_recall>=0;"
                    "full_interval_or_truth_contained_coverage_gap<=-0.05"
                ),
            )
            self.assertEqual(
                rank1[0]["summary_filter_group_paths"],
                "partial.tsv;candidate.tsv",
            )
            self.assertEqual(
                rank1[0]["summary_filter_group_next_stage"],
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                rank1[0]["summary_filter_group_replay_phase"],
                "guarded_terminal_extend",
            )
            self.assertEqual(
                rank1[0]["summary_filter_group_replay_order"],
                "1",
            )
            self.assertEqual(
                rank1[0]["required_summary_sum_delta"],
                "recall_failure_completion_hit_partial_transcripts<=0",
            )

    def test_relation_guarded_replay_labels_do_not_collide(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rec = root / "recommendations.tsv"
            gate = "source_mean_cov>=4.500000"
            base_arg = "--mintx-component-read-terminal-extend-min-source-mean-cov 4.5"
            guarded_arg = (
                f"{base_arg} "
                "--mintx-component-read-terminal-extend-require-max-shared-path-relation "
                "terminal-extension-or-overlap"
            )
            write_tsv(
                rec,
                [
                    recommendation_row(gate=gate, compare_arg=base_arg),
                    recommendation_row(gate=gate, compare_arg=guarded_arg),
                ],
            )
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [summary_row("arabidopsis", "seed1", "recommendations.tsv")],
            )
            out = root / "aggregate.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                ],
                check=True,
            )

            aggregate = read_tsv(out)
            self.assertEqual(len(aggregate), 2)
            variants = {row["compare_variant"] for row in aggregate}
            self.assertEqual(len(variants), 2)
            guarded = [
                row
                for row in aggregate
                if "terminal-extension-or-overlap" in row["compare_arg"]
            ][0]
            self.assertIn(
                "guard_terminal-extension-or-overlap",
                guarded["compare_variant"],
            )
            self.assertIn(
                guarded["compare_variant"],
                guarded["compare_variant_arg"],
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
                    "read_terminal_candidate_recommendations",
                    "--out",
                    str(root / "aggregate.tsv"),
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )

            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("conflicting stage metadata", proc.stderr)

    def test_min_runs_floor_rejects_one_off_replay_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rec = root / "recommendations.tsv"
            write_tsv(rec, [recommendation_row()])
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [summary_row("arabidopsis", "seed1", "recommendations.tsv")],
            )
            out = root / "aggregate.tsv"
            rank1 = root / "rank1.tsv"
            variant_plan = root / "variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--recommendation-out",
                    str(rank1),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--min-runs",
                    "2",
                ],
                check=True,
            )

            aggregate = read_tsv(out)
            self.assertEqual(aggregate[0]["recommendation_status"], "rejected")
            self.assertIn("runs_below_min", aggregate[0]["recommendation_reason"])
            rank1_rows = read_tsv(rank1)
            self.assertEqual(rank1_rows[0]["recommended"], "false")
            self.assertEqual(rank1_rows[0]["recommendation_status"], "no_recommendation")
            plan_rows = read_tsv(variant_plan)
            self.assertEqual(plan_rows[0]["compare_arg"], "")
            self.assertEqual(plan_rows[0]["required_report_sum"], "")
            self.assertEqual(plan_rows[0]["required_summary_sum_delta"], "")

    def test_require_recommendation_fails_for_group_without_replay_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rec = root / "recommendations.tsv"
            write_tsv(
                rec,
                [
                    {
                        **recommendation_row(
                            recommended="false",
                            status="no_recommendation",
                            reason="no_gate_rows",
                        ),
                        "gate": "",
                        "compare_arg": "",
                    }
                ],
            )
            summary = root / "summary.tsv"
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
                    "--out",
                    str(root / "aggregate.tsv"),
                    "--recommendation-out",
                    str(root / "rank1.tsv"),
                    "--require-recommendation",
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
            self.assertIn("species=arabidopsis", proc.stderr)
            self.assertIn("no_replayable_candidate_gate", proc.stderr)


def summary_row(species: str, seed: str, recommendation_path: str) -> dict[str, str]:
    return {
        "tool": "mintx",
        "species": species,
        "scenario": "degraded",
        "seed": seed,
        "read_terminal_candidate_summary_status": "ok",
        "read_terminal_candidate_summary_recommendations": recommendation_path,
    }


def recommendation_row(
    *,
    recommended: str = "true",
    status: str = "recommended",
    reason: str = "passes_retention_and_rejects_rows",
    gate: str = "source_mean_cov>=4.500000",
    compare_arg: str = "--mintx-component-read-terminal-extend-min-source-mean-cov 4.5",
    supported_total: str = "1",
    supported_kept: str = "1",
    uncontained_total: str = "1",
    uncontained_dropped: str = "1",
    contained_records_kept: str = "0",
    contained_rows_kept: str = "0",
    accepted_kept: str = "0",
    required_eval_sum_delta: str = "",
    candidate_delta_gate: str = "",
    required_summary_sum_delta: str = "",
) -> dict[str, str]:
    supported_dropped = str(int(supported_total) - int(supported_kept))
    uncontained_kept = str(int(uncontained_total) - int(uncontained_dropped))
    return {
        "label": "mintx",
        "source": "candidates.tsv",
        "recommended": recommended,
        "recommendation_rank": "1" if recommended == "true" else "",
        "recommendation_status": status,
        "recommendation_reason": reason,
        "recommendation_score": "2.0",
        "gate": gate,
        "term_count": "1",
        "mintx_arg": compare_arg.replace("--mintx-", "--"),
        "compare_arg": compare_arg,
        "panel_arg": compare_arg,
        "required_report_sum": "component_path_read_terminal_extended_paths>=1",
        "required_eval_sum_delta": required_eval_sum_delta,
        "candidate_delta_gate": candidate_delta_gate,
        "required_summary_sum_delta": required_summary_sum_delta,
        "compare_variant": "rtgate_mintx",
        "compare_variant_arg": f"--compare-variant rtgate_mintx '{compare_arg}'",
        "numeric_records": str(int(supported_total) + int(uncontained_total)),
        "truth_evaluated_records": str(int(supported_total) + int(uncontained_total)),
        "truth_supported_total": supported_total,
        "truth_supported_kept": supported_kept,
        "truth_supported_dropped": supported_dropped,
        "truth_supported_recall": "1.000000" if supported_dropped == "0" else "0.500000",
        "truth_uncontained_total": uncontained_total,
        "truth_uncontained_kept": uncontained_kept,
        "truth_uncontained_dropped": uncontained_dropped,
        "truth_uncontained_drop_rate": "1.000000" if uncontained_kept == "0" else "0.500000",
        "unknown_truth_kept": "0",
        "candidate_contains_same_component_records_kept": contained_records_kept,
        "candidate_contains_same_component_rows_kept": contained_rows_kept,
        "accepted_kept": accepted_kept,
        "novelty_rejected_kept": "0",
        "local_pass_kept": "0",
        "source_local_pass_kept": "0",
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fields = []
    for row in rows:
        for field in row:
            if field not in fields:
                fields.append(field)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
