#!/usr/bin/env python3
"""Tests for summarize_swissprot_replay_recommendations.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_swissprot_replay_recommendations.py")


class SummarizeSwissProtReplayRecommendationsTest(unittest.TestCase):
    def test_aggregates_compare_summary_rows_into_variant_plan(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            compare_arg = (
                "--mintx-swissprot-candidate-replay auto "
                "--mintx-swissprot-candidate-replay-as-assembly "
                "--mintx-swissprot-candidate-replay-drop-base-contained-by-selected "
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks "
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-recommendations auto"
            )
            write_tsv(
                summary,
                [
                    summary_row(
                        species="arabidopsis",
                        run="1",
                        compare_arg=compare_arg,
                        supported_total="2",
                        supported_kept="2",
                        uncontained_total="3",
                        uncontained_dropped="2",
                    ),
                    summary_row(
                        species="arabidopsis",
                        run="2",
                        compare_arg=compare_arg,
                        supported_total="1",
                        supported_kept="1",
                        uncontained_total="2",
                        uncontained_dropped="1",
                    ),
                    summary_row(
                        species="yeast",
                        run="1",
                        compare_arg="",
                        recommended="false",
                        supported_total="0",
                        supported_kept="0",
                        uncontained_total="0",
                        uncontained_dropped="0",
                    ),
                ],
            )
            aggregate = root / "aggregate.tsv"
            recommendations = root / "recommendations.tsv"
            variant_plan = root / "variant_plan.tsv"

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
                    "--recommendation-out",
                    str(recommendations),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--min-runs",
                    "2",
                    "--min-truth-uncontained-dropped",
                    "2",
                    "--out",
                    str(aggregate),
                ],
                check=True,
            )

            aggregate_rows = read_tsv(aggregate)
            self.assertEqual(len(aggregate_rows), 1)
            row = aggregate_rows[0]
            self.assertEqual(row["group"], "species=arabidopsis")
            self.assertEqual(row["recommended"], "true")
            self.assertEqual(row["runs"], "2")
            self.assertEqual(row["truth_supported_total"], "3")
            self.assertEqual(row["truth_supported_recall"], "1.000000")
            self.assertEqual(row["truth_uncontained_dropped"], "3")
            self.assertEqual(row["truth_uncontained_drop_rate"], "0.600000")
            self.assertIn("--mintx-swissprot-candidate-replay-as-assembly", row["compare_arg"])
            self.assertEqual(
                row["required_report_sum"],
                "swissprot_candidate_replay_materialized_selected_records>=1",
            )

            recommendation_rows = {row["group"]: row for row in read_tsv(recommendations)}
            self.assertEqual(recommendation_rows["species=arabidopsis"]["recommended"], "true")
            self.assertEqual(recommendation_rows["species=yeast"]["recommended"], "false")
            self.assertIn(
                f"--compare-variant-plan {variant_plan}",
                recommendation_rows["species=arabidopsis"]["next_replay_panel_args"],
            )
            self.assertIn(
                "--variant-delta-new swissprot_replay_arabidopsis",
                recommendation_rows["species=arabidopsis"]["next_replay_panel_args"],
            )
            self.assertIn(
                f"--variant-delta-summary-filter-groups {recommendations}",
                recommendation_rows["species=arabidopsis"]["next_replay_panel_args"],
            )
            self.assertEqual(
                recommendation_rows["species=yeast"]["next_replay_panel_args"],
                "",
            )

            plan_rows = {row["group"]: row for row in read_tsv(variant_plan)}
            self.assertIn("--compare-variant", plan_rows["species=arabidopsis"]["compare_variant_arg"])
            self.assertEqual(
                plan_rows["species=arabidopsis"]["required_report_sum"],
                "swissprot_candidate_replay_materialized_selected_records>=1",
            )
            self.assertEqual(plan_rows["species=yeast"]["compare_arg"], "")
            self.assertIn(
                f"--variant-delta-out {variant_plan.with_suffix('')}.strict_delta.tsv",
                plan_rows["species=arabidopsis"]["next_replay_panel_args"],
            )
            self.assertEqual(plan_rows["species=yeast"]["next_replay_panel_args"], "")

    def test_direct_recommendation_input_can_make_plan(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            recommendation = root / "recommendation.tsv"
            write_tsv(
                recommendation,
                [
                    {
                        "recommended": "true",
                        "field": "top_query_cover_fraction",
                        "direction": ">=",
                        "threshold": "1.000000",
                        "filter_expression": "top_query_cover_fraction>=1.000000",
                        "compare_variant": "swissprot_replay_manual",
                        "compare_variant_arg": "",
                        "compare_arg": "--mintx-swissprot-candidate-replay auto",
                        "panel_arg": "--mintx-swissprot-candidate-replay auto",
                        "truth_supported_total": "1",
                        "truth_supported_kept": "1",
                        "truth_supported_recall": "1.000000",
                        "truth_uncontained_total": "1",
                        "truth_uncontained_dropped": "1",
                        "truth_uncontained_drop_rate": "1.000000",
                        "truth_uncontained_truth_kmer_supported_dropped": "0",
                    }
                ],
            )
            out = root / "out.tsv"
            recommendations = root / "rank1.tsv"
            variant_plan = root / "variant_plan.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--recommendation",
                    f"direct={recommendation}",
                    "--recommendation-out",
                    str(recommendations),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--out",
                    str(out),
                ],
                check=True,
            )
            plan = read_tsv(variant_plan)[0]
            self.assertEqual(plan["recommended"], "true")
            self.assertEqual(plan["compare_variant"], "swissprot_replay_manual")
            self.assertEqual(
                plan["required_report_sum"],
                "swissprot_candidate_replay_selected_records>=1",
            )
            self.assertIn("--compare-variant", plan["compare_variant_arg"])
            self.assertIn(
                "--variant-delta-new swissprot_replay_manual",
                plan["next_replay_panel_args"],
            )

    def test_rank_tie_prefers_full_chase_noisy_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            full_chase_arg = (
                "--mintx-swissprot-candidate-replay auto "
                "--mintx-swissprot-candidate-replay-as-assembly "
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks "
                "--mintx-component-preset degraded-recall-full-chase"
            )
            noisy_arg = (
                "--mintx-swissprot-candidate-replay auto "
                "--mintx-swissprot-candidate-replay-as-assembly "
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks "
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-flank-order-slack-aa 1 "
                "--mintx-component-preset degraded-recall-full-chase-noisy"
            )
            default_arg = (
                "--mintx-swissprot-candidate-replay auto "
                "--mintx-swissprot-candidate-replay-as-assembly "
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks"
            )
            default = summary_row(
                species="arabidopsis",
                run="1",
                compare_arg=default_arg,
                supported_total="2",
                supported_kept="2",
                uncontained_total="3",
                uncontained_dropped="2",
            )
            full_chase = summary_row(
                species="arabidopsis",
                run="1",
                compare_arg=full_chase_arg,
                supported_total="2",
                supported_kept="2",
                uncontained_total="3",
                uncontained_dropped="2",
            )
            noisy = summary_row(
                species="arabidopsis",
                run="1",
                compare_arg=noisy_arg,
                supported_total="2",
                supported_kept="2",
                uncontained_total="3",
                uncontained_dropped="2",
            )
            default[
                "swissprot_candidate_calibration_recommended_compare_variant"
            ] = "swissprot_replay_arabidopsis"
            full_chase[
                "swissprot_candidate_calibration_recommended_compare_variant"
            ] = "swissprot_replay_full-chase_arabidopsis"
            noisy[
                "swissprot_candidate_calibration_recommended_compare_variant"
            ] = "swissprot_replay_full-chase-noisy_arabidopsis"
            write_tsv(summary, [default, full_chase, noisy])
            aggregate = root / "aggregate.tsv"
            recommendations = root / "rank1.tsv"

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
                    "--recommendation-out",
                    str(recommendations),
                    "--out",
                    str(aggregate),
                ],
                check=True,
            )

            aggregate_rows = read_tsv(aggregate)
            noisy_row = next(
                row
                for row in aggregate_rows
                if row["replay_rank_profile"] == "full-chase-noisy"
            )
            full_chase_row = next(
                row
                for row in aggregate_rows
                if row["replay_rank_profile"] == "full-chase"
            )
            default_row = next(
                row
                for row in aggregate_rows
                if row["replay_rank_profile"] == "default"
            )
            self.assertEqual(noisy_row["recommended"], "true")
            self.assertEqual(noisy_row["recommendation_rank"], "1")
            self.assertEqual(noisy_row["replay_rank_priority"], "0")
            self.assertEqual(full_chase_row["recommendation_rank"], "2")
            self.assertEqual(default_row["recommendation_rank"], "3")
            self.assertEqual(read_tsv(recommendations)[0]["compare_arg"], noisy_arg)

    def test_writes_grouped_next_replay_worklist(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            compare_arg = (
                "--mintx-swissprot-candidate-replay auto "
                "--mintx-swissprot-candidate-replay-as-assembly "
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks "
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-"
                "protein-coordinate-flank-order-slack-aa 1 "
                "--mintx-component-preset degraded-recall-full-chase-noisy"
            )
            write_tsv(
                summary,
                [
                    summary_row(
                        species="arabidopsis",
                        run="1",
                        compare_arg=compare_arg,
                        supported_total="1",
                        supported_kept="1",
                        uncontained_total="2",
                        uncontained_dropped="1",
                    ),
                    summary_row(
                        species="arabidopsis",
                        run="2",
                        compare_arg=compare_arg,
                        supported_total="1",
                        supported_kept="1",
                        uncontained_total="2",
                        uncontained_dropped="1",
                    ),
                    summary_row(
                        species="yeast",
                        run="1",
                        compare_arg=compare_arg,
                        supported_total="1",
                        supported_kept="1",
                        uncontained_total="2",
                        uncontained_dropped="1",
                    ),
                    summary_row(
                        species="yeast",
                        run="2",
                        compare_arg=compare_arg,
                        supported_total="1",
                        supported_kept="1",
                        uncontained_total="2",
                        uncontained_dropped="1",
                    ),
                ],
            )
            aggregate = root / "aggregate.tsv"
            recommendations = root / "rank1.tsv"
            variant_plan = root / "variant_plan.tsv"
            worklist = root / "next_replay.worklist.tsv"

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
                    "--recommendation-out",
                    str(recommendations),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--next-replay-worklist-out",
                    str(worklist),
                    "--min-runs",
                    "2",
                    "--out",
                    str(aggregate),
                ],
                check=True,
            )

            rows = {row["group"]: row for row in read_tsv(worklist)}
            self.assertEqual(sorted(rows), ["species=arabidopsis", "species=yeast"])
            arabidopsis = rows["species=arabidopsis"]
            self.assertIn("next_replay_panel_args", arabidopsis)
            self.assertIn(
                "--compare-variant-plan",
                arabidopsis["next_replay_panel_args"],
            )
            self.assertEqual(arabidopsis["replay_rank_profile"], "full-chase-noisy")
            self.assertEqual(arabidopsis["replay_rank_priority"], "0")
            self.assertEqual(arabidopsis["next_replay_args_in"], str(recommendations))
            self.assertEqual(arabidopsis["next_replay_group_arg"], "species=arabidopsis")
            self.assertEqual(
                arabidopsis["next_replay_rank_profile_arg"],
                "full-chase-noisy",
            )
            self.assertEqual(arabidopsis["next_replay_max_rank_priority_arg"], "0")
            self.assertEqual(
                arabidopsis["next_replay_strict_delta_out"],
                str(worklist.with_suffix("")) + ".species_arabidopsis.strict_delta.tsv",
            )
            self.assertEqual(
                arabidopsis["next_replay_audit_out"],
                str(worklist.with_suffix("")) + ".species_arabidopsis.audit.tsv",
            )
            self.assertIn(
                "--swissprot-replay-recommendations-next-replay-group species=arabidopsis",
                arabidopsis["next_replay_runner_args"],
            )
            self.assertIn(
                "--swissprot-replay-recommendations-next-replay-rank-profile "
                "full-chase-noisy",
                arabidopsis["next_replay_runner_args"],
            )
            self.assertIn(
                "--swissprot-replay-recommendations-next-replay-max-rank-priority 0",
                arabidopsis["next_replay_runner_args"],
            )
            self.assertIn(
                "--swissprot-replay-recommendations-next-replay-audit-out",
                arabidopsis["next_replay_runner_args"],
            )
            self.assertEqual(
                rows["species=yeast"]["next_replay_group_arg"],
                "species=yeast",
            )

            compact_worklist = root / "next_replay.compact.worklist.tsv"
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
                    "--recommendation-out",
                    str(recommendations),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--next-replay-worklist-out",
                    str(compact_worklist),
                    "--next-replay-worklist-omit-panel-args",
                    "--min-runs",
                    "2",
                    "--out",
                    str(aggregate),
                ],
                check=True,
            )

            with compact_worklist.open(newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                compact_rows = {row["group"]: row for row in reader}
                compact_fields = reader.fieldnames or []
            compact_arabidopsis = compact_rows["species=arabidopsis"]
            self.assertNotIn("next_replay_panel_args", compact_fields)
            self.assertEqual(
                compact_arabidopsis["next_replay_args_in"],
                str(recommendations),
            )
            self.assertIn(
                "--swissprot-replay-recommendations-next-replay-rank-profile "
                "full-chase-noisy",
                compact_arabidopsis["next_replay_runner_args"],
            )
            self.assertEqual(
                compact_arabidopsis["next_replay_max_rank_priority_arg"],
                "0",
            )

    def test_next_replay_worklist_requires_variant_plan(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    summary_row(
                        species="arabidopsis",
                        run="1",
                        compare_arg="--mintx-swissprot-candidate-replay auto",
                        supported_total="1",
                        supported_kept="1",
                        uncontained_total="1",
                        uncontained_dropped="1",
                    )
                ],
            )
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    f"panel={summary}",
                    "--recommendation-out",
                    str(root / "rank1.tsv"),
                    "--next-replay-worklist-out",
                    str(root / "next_replay.worklist.tsv"),
                    "--out",
                    str(root / "aggregate.tsv"),
                ],
                check=False,
                capture_output=True,
                text=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("--variant-plan-out", result.stderr)


def summary_row(
    *,
    species: str,
    run: str,
    compare_arg: str,
    supported_total: str,
    supported_kept: str,
    uncontained_total: str,
    uncontained_dropped: str,
    recommended: str = "true",
) -> dict[str, str]:
    uncontained_drop_rate = (
        f"{int(uncontained_dropped) / int(uncontained_total):.6f}"
        if int(uncontained_total)
        else ""
    )
    return {
        "tool": "mintx",
        "species": species,
        "run": run,
        "swissprot_candidate_calibration_status": "ok",
        "swissprot_candidate_calibration_recommended": recommended,
        "swissprot_candidate_calibration_recommended_field": "top_query_cover_fraction",
        "swissprot_candidate_calibration_recommended_direction": ">=",
        "swissprot_candidate_calibration_recommended_threshold": "1.000000",
        "swissprot_candidate_calibration_recommended_filter_expression": (
            "top_query_cover_fraction>=1.000000"
        ),
        "swissprot_candidate_calibration_recommended_compare_variant": (
            f"swissprot_replay_{species}"
        ),
        "swissprot_candidate_calibration_recommended_compare_variant_arg": "",
        "swissprot_candidate_calibration_recommended_compare_arg": compare_arg,
        "swissprot_candidate_calibration_recommended_panel_arg": compare_arg,
        "swissprot_candidate_calibration_recommended_truth_supported_total": supported_total,
        "swissprot_candidate_calibration_recommended_truth_supported_kept": supported_kept,
        "swissprot_candidate_calibration_recommended_truth_supported_recall": "1.000000",
        "swissprot_candidate_calibration_recommended_truth_uncontained_total": uncontained_total,
        "swissprot_candidate_calibration_recommended_truth_uncontained_dropped": (
            uncontained_dropped
        ),
        "swissprot_candidate_calibration_recommended_truth_uncontained_drop_rate": (
            uncontained_drop_rate
        ),
        "swissprot_candidate_calibration_recommended_truth_uncontained_truth_kmer_supported_dropped": "0",
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fields = sorted({key for row in rows for key in row})
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
