#!/usr/bin/env python3
"""Tests for summarize_read_terminal_primary_shorter_guard.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_read_terminal_primary_shorter_guard.py")


class SummarizeReadTerminalPrimaryShorterGuardTest(unittest.TestCase):
    def test_recommends_safe_bridge_profile_and_rejects_regression(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(
                root / "safe_seed1",
                surface_profile="open_terminal_bridge12_max30",
                selected_rows=[],
                candidate_rows=100,
                interval_improved=0,
                interval_worsened=0,
                kmer_improved=0,
                terminal_gap_improved=0,
            )
            write_run(
                root / "safe_seed2",
                surface_profile="open_terminal_bridge12_max30",
                selected_rows=[
                    selected_row(
                        "safe_a",
                        added_bases=7,
                        trimmed_minus_added_bases=16,
                        trimmed_extension_bases=23,
                        source_bridge_support_sum=28,
                        source_min_bridge_support=3,
                        source_mean_cov="6.7",
                    ),
                    selected_row(
                        "safe_b",
                        added_bases=3,
                        trimmed_minus_added_bases=15,
                        trimmed_extension_bases=18,
                        source_bridge_support_sum=12,
                        source_min_bridge_support=6,
                        source_mean_cov="5.3",
                    ),
                ],
                candidate_rows=110,
                interval_improved=2,
                interval_worsened=0,
                kmer_improved=7,
                kmer_worsened=0,
                terminal_gap_improved=2,
                terminal_gap_worsened=0,
                terminal_gap_delta_sum="-10",
                completion_uncovered_delta="-10",
            )
            write_run(
                root / "unsafe_seed1",
                surface_profile="open_terminal",
                selected_rows=[
                    selected_row(
                        "unsafe_a",
                        added_bases=3,
                        trimmed_minus_added_bases=11,
                        trimmed_extension_bases=14,
                        source_bridge_support_sum=5,
                        source_min_bridge_support=5,
                        source_mean_cov="5.4",
                    )
                ],
                candidate_rows=100,
                interval_improved=1,
                interval_worsened=2,
                kmer_improved=1,
                terminal_gap_improved=1,
                terminal_gap_worsened=2,
                interval_50_delta="-1",
                terminal_gap_delta_sum="699",
                completion_uncovered_delta="699",
                min_source_bridge_support_sum=4,
            )
            write_run(
                root / "unsafe_seed2",
                surface_profile="open_terminal",
                selected_rows=[
                    selected_row(
                        "unsafe_b",
                        added_bases=14,
                        trimmed_minus_added_bases=12,
                        trimmed_extension_bases=26,
                        source_bridge_support_sum=11,
                        source_min_bridge_support=5,
                        source_mean_cov="5.8",
                    )
                ],
                candidate_rows=120,
                interval_improved=0,
                interval_worsened=3,
                kmer_improved=0,
                terminal_gap_improved=0,
                terminal_gap_worsened=1,
                interval_50_delta="-2",
                terminal_gap_delta_sum="1830",
                completion_uncovered_delta="1830",
                min_source_bridge_support_sum=4,
            )
            out = root / "guard.tsv"
            recommendation = root / "guard.rank1.tsv"
            variant_plan = root / "guard.variant_plan.tsv"
            targets = root / "guard.targets.tsv"
            target_summary = root / "guard.target_summary.tsv"
            experiment_worklist = root / "guard.experiment_worklist.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--variant",
                    f"bridge12_profile={root / 'safe_seed1'}",
                    "--variant",
                    f"bridge12_profile={root / 'safe_seed2'}",
                    "--variant",
                    f"bridge4={root / 'unsafe_seed1'}",
                    "--variant",
                    f"bridge4={root / 'unsafe_seed2'}",
                    "--min-runs",
                    "2",
                    "--min-selected-source-bridge-support-sum",
                    "12",
                    "--out",
                    str(out),
                    "--recommendation-out",
                    str(recommendation),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--target-records-out",
                    str(targets),
                    "--target-summary-out",
                    str(target_summary),
                    "--experiment-worklist-out",
                    str(experiment_worklist),
                ],
                check=True,
            )

            rows = {row["variant"]: row for row in read_tsv(out)}
            safe = rows["bridge12_profile"]
            self.assertEqual(safe["recommended"], "true")
            self.assertEqual(safe["recommendation_rank"], "1")
            self.assertEqual(safe["recommendation_status"], "recommended")
            self.assertEqual(safe["selected_rows_sum"], "2")
            self.assertEqual(safe["selected_added_bases_sum"], "10")
            self.assertEqual(safe["primary_shorter_rows_sum"], "2")
            self.assertEqual(safe["source_bridge_support_sum_min"], "12")
            self.assertEqual(safe["source_bridge_support_sum_median"], "20")
            self.assertEqual(
                safe["compare_arg"],
                "--mintx-component-read-terminal-support-rejected-replay auto "
                "--mintx-component-read-terminal-support-rejected-replay-as-assembly "
                "--mintx-component-read-terminal-support-rejected-replay-surface-profile "
                "open_terminal_bridge12_max30",
            )
            self.assertEqual(safe["panel_arg"], safe["compare_arg"])
            self.assertIn(
                "--compare-variant rtsr_primary_shorter_bridge12_profile_profile_open_terminal_bridge12_max30",
                safe["compare_variant_arg"],
            )
            self.assertEqual(
                safe["required_report_sum"],
                "read_terminal_support_rejected_replay_selected_rows>=1;"
                "read_terminal_support_rejected_replay_added_bases>=1",
            )
            self.assertIn("kmer_recall>=0", safe["required_eval_sum_delta"])
            self.assertIn("uncontained_contigs<=0", safe["required_eval_sum_delta"])
            self.assertIn(
                "read_terminal_support_rejected_replay_delta_kmer_improved_transcripts>=1",
                safe["candidate_delta_gate"],
            )
            self.assertIn(
                "read_terminal_support_rejected_replay_delta_interval_50_delta>=0",
                safe["required_summary_sum_delta"],
            )
            self.assertEqual(
                safe["summary_filter_group_next_stage"],
                "read_terminal_support_rejected_replay_recommendations",
            )
            self.assertIn("--summary-filter-groups", safe["next_strict_delta_filter_args"])
            self.assertIn(str(recommendation), safe["next_strict_delta_filter_args"])
            self.assertEqual(
                safe["next_replay_strict_delta_out"],
                str(variant_plan.with_suffix("")) + ".strict_delta.tsv",
            )
            self.assertIn(
                "--compare-variant-plan",
                safe["next_replay_panel_args"],
            )
            self.assertIn(
                "--variant-delta-summary-filter-groups",
                safe["next_replay_panel_args"],
            )
            self.assertIn(
                "--variant-delta-require-summary-filter-group-candidate-delta-gates",
                safe["next_replay_panel_args"],
            )

            unsafe = rows["bridge4"]
            self.assertEqual(unsafe["recommended"], "false")
            self.assertEqual(unsafe["recommendation_status"], "rejected")
            self.assertIn(
                "selected_source_bridge_support_sum_below_min",
                unsafe["recommendation_reason"],
            )
            self.assertIn(
                "interval_worsened_transcripts_above_max",
                unsafe["recommendation_reason"],
            )
            self.assertIn(
                "terminal_gap_worsened_transcripts_above_max",
                unsafe["recommendation_reason"],
            )
            self.assertIn("interval_50_delta_below_min", unsafe["recommendation_reason"])
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-min-source-bridge-support-sum 4",
                unsafe["compare_arg"],
            )
            self.assertEqual(unsafe["next_replay_panel_args"], "")

            recommendation_rows = read_tsv(recommendation)
            self.assertEqual(len(recommendation_rows), 1)
            self.assertEqual(recommendation_rows[0]["variant"], "bridge12_profile")
            variant_rows = read_tsv(variant_plan)
            self.assertEqual(variant_rows[0]["recommended"], "true")
            self.assertEqual(
                variant_rows[0]["required_eval_sum_delta"],
                safe["required_eval_sum_delta"],
            )
            target_rows = read_tsv(targets)
            safe_target = next(
                row
                for row in target_rows
                if row["variant"] == "bridge12_profile"
                and row["transcript"] == "safe_tx"
            )
            self.assertEqual(safe_target["target_action"], "safe_partial_extend_target")
            self.assertEqual(
                safe_target["next_stage_hint"],
                "bridge_stitch_after_terminal_extend",
            )
            self.assertEqual(safe_target["recommended"], "true")
            unsafe_target = next(
                row
                for row in target_rows
                if row["variant"] == "bridge4" and row["transcript"] == "unsafe_tx"
            )
            self.assertEqual(unsafe_target["target_action"], "rejected_regression_review")
            self.assertEqual(
                unsafe_target["next_stage_hint"],
                "bridge_or_stitch_guard_before_lowering_threshold",
            )
            summary_rows = read_tsv(target_summary)
            self.assertEqual(summary_rows[0]["gene_id"], "safe_gene")
            self.assertEqual(summary_rows[0]["recommended"], "true")
            self.assertEqual(
                summary_rows[0]["recommended_next_stage"],
                "bridge_stitch_after_terminal_extend",
            )
            self.assertEqual(summary_rows[0]["safe_partial_extend_targets"], "1")
            self.assertEqual(summary_rows[0]["top_transcript"], "safe_tx")
            experiment_rows = read_tsv(experiment_worklist)
            self.assertEqual(len(experiment_rows), 1)
            self.assertEqual(experiment_rows[0]["gene_id"], "safe_gene")
            self.assertEqual(
                experiment_rows[0]["experiment_stage"],
                "bridge_stitch_after_terminal_extend",
            )
            self.assertEqual(experiment_rows[0]["safe_transcripts"], "safe_tx")
            self.assertIn(
                "open_terminal_bridge12_max30",
                experiment_rows[0]["recommended_compare_arg"],
            )


def selected_row(
    candidate_id: str,
    *,
    added_bases: int,
    trimmed_minus_added_bases: int,
    trimmed_extension_bases: int,
    source_bridge_support_sum: int,
    source_min_bridge_support: int,
    source_mean_cov: str,
) -> dict[str, str]:
    return {
        "candidate_id": candidate_id,
        "selection_class": "primary",
        "sequence_mode": "extend_source",
        "candidate_sequence_relation": "suffix_added",
        "added_bases": str(added_bases),
        "trimmed_minus_added_bases": str(trimmed_minus_added_bases),
        "trimmed_extension_bases": str(trimmed_extension_bases),
        "component_introduced_novel_kmers": str(trimmed_extension_bases),
        "source_bridge_support_sum": str(source_bridge_support_sum),
        "source_min_bridge_support": str(source_min_bridge_support),
        "source_mean_cov": source_mean_cov,
    }


def write_run(
    path: Path,
    *,
    surface_profile: str,
    selected_rows: list[dict[str, str]],
    candidate_rows: int,
    interval_improved: int,
    interval_worsened: int,
    kmer_improved: int,
    kmer_worsened: int = 0,
    terminal_gap_improved: int,
    terminal_gap_worsened: int = 0,
    interval_50_delta: str = "0",
    terminal_gap_delta_sum: str = "0",
    completion_uncovered_delta: str = "0",
    min_source_bridge_support_sum: int = 12,
) -> None:
    path.mkdir()
    selected_added_bases = sum(int(row["added_bases"]) for row in selected_rows)
    primary_shorter_rows = sum(
        1 for row in selected_rows if int(row["trimmed_minus_added_bases"]) > 0
    )
    trimmed_minus_added_bases = sum(
        int(row["trimmed_minus_added_bases"]) for row in selected_rows
    )
    write_tsv(
        path / "replay.summary.tsv",
        [
            "surface_profile",
            "candidate_rows",
            "eligible_rows",
            "selected_rows",
            "added_bases",
            "min_source_bridge_support_sum",
            "max_trimmed_extension_bases",
            "allow_primary_shorter_sequence_added_bases",
            "selected_shorter_sequence_added_bases_rows",
            "selected_trimmed_minus_added_bases_sum",
        ],
        [
            {
                "surface_profile": surface_profile,
                "candidate_rows": str(candidate_rows),
                "eligible_rows": str(len(selected_rows)),
                "selected_rows": str(len(selected_rows)),
                "added_bases": str(selected_added_bases),
                "min_source_bridge_support_sum": str(min_source_bridge_support_sum),
                "max_trimmed_extension_bases": "30",
                "allow_primary_shorter_sequence_added_bases": "true",
                "selected_shorter_sequence_added_bases_rows": str(primary_shorter_rows),
                "selected_trimmed_minus_added_bases_sum": str(
                    trimmed_minus_added_bases
                ),
            }
        ],
    )
    write_tsv(
        path / "replay.selected.tsv",
        [
            "candidate_id",
            "selection_class",
            "sequence_mode",
            "candidate_sequence_relation",
            "added_bases",
            "trimmed_minus_added_bases",
            "trimmed_extension_bases",
            "component_introduced_novel_kmers",
            "source_bridge_support_sum",
            "source_min_bridge_support",
            "source_mean_cov",
        ],
        selected_rows,
    )
    write_tsv(
        path / "replay.eval.tsv",
        ["metric", "value"],
        [
            {"metric": "kmer_precision", "value": "1.0"},
            {"metric": "uncontained_contigs", "value": "0"},
            {"metric": "uncontained_novel_kmer_contigs", "value": "0"},
        ],
    )
    write_tsv(
        path / "replay.delta_summary.tsv",
        [
            "changed_transcripts",
            "interval_improved_transcripts",
            "interval_worsened_transcripts",
            "kmer_improved_transcripts",
            "kmer_worsened_transcripts",
            "terminal_gap_improved_transcripts",
            "terminal_gap_worsened_transcripts",
            "target_interval_improved_transcripts",
            "target_interval_worsened_transcripts",
            "target_terminal_gap_improved_transcripts",
            "target_terminal_gap_worsened_transcripts",
            "full_interval_delta",
            "interval_75_delta",
            "interval_50_delta",
            "terminal_gap_delta_sum",
            "completion_uncovered_bases_delta",
            "target_uncovered_delta_sum",
        ],
        [
            {
                "changed_transcripts": str(kmer_improved + interval_worsened),
                "interval_improved_transcripts": str(interval_improved),
                "interval_worsened_transcripts": str(interval_worsened),
                "kmer_improved_transcripts": str(kmer_improved),
                "kmer_worsened_transcripts": str(kmer_worsened),
                "terminal_gap_improved_transcripts": str(terminal_gap_improved),
                "terminal_gap_worsened_transcripts": str(terminal_gap_worsened),
                "target_interval_improved_transcripts": str(interval_improved),
                "target_interval_worsened_transcripts": str(interval_worsened),
                "target_terminal_gap_improved_transcripts": str(
                    terminal_gap_improved
                ),
                "target_terminal_gap_worsened_transcripts": str(
                    terminal_gap_worsened
                ),
                "full_interval_delta": "0",
                "interval_75_delta": "0",
                "interval_50_delta": interval_50_delta,
                "terminal_gap_delta_sum": terminal_gap_delta_sum,
                "completion_uncovered_bases_delta": completion_uncovered_delta,
                "target_uncovered_delta_sum": completion_uncovered_delta,
            }
        ],
    )
    write_tsv(
        path / "replay.delta_records.tsv",
        [
            "label",
            "transcript",
            "gene_id",
            "copy_group",
            "length",
            "status_before",
            "status_after",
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
            "completion_bucket_before",
            "completion_bucket_after",
            "primary_completion_action_before",
            "primary_completion_action_after",
            "missing_side_before",
            "missing_side_after",
            "target_partial",
            "target_resolved",
        ],
        delta_record_rows(
            label=path.name,
            safe=path.name.startswith("safe"),
            interval_improved=interval_improved,
            interval_worsened=interval_worsened,
            kmer_improved=kmer_improved,
            terminal_gap_worsened=terminal_gap_worsened,
        ),
    )


def delta_record_rows(
    *,
    label: str,
    safe: bool,
    interval_improved: int,
    interval_worsened: int,
    kmer_improved: int,
    terminal_gap_worsened: int,
) -> list[dict[str, str]]:
    if safe and (interval_improved or kmer_improved):
        return [
            {
                "label": label,
                "transcript": "safe_tx",
                "gene_id": "safe_gene",
                "copy_group": "safe_gene",
                "length": "1000",
                "status_before": "partial",
                "status_after": "partial",
                "interval_coverage_delta": "0.010000",
                "kmer_coverage_delta": "0.012000",
                "terminal_gap_delta": "-7.000000",
                "largest_gap_delta": "0.000000",
                "full_interval_before": "0",
                "full_interval_after": "0",
                "full_kmer_before": "0",
                "full_kmer_after": "0",
                "covered_intervals_before": "100-200",
                "covered_intervals_after": "100-207",
                "hits_before": "MinTx_cp1:100-200:+",
                "hits_after": "MinTx_cp1:100-207:+",
                "completion_bucket_before": "terminal_extend_then_stitch",
                "completion_bucket_after": "terminal_extend_then_stitch",
                "primary_completion_action_before": "extend_mixed_then_stitch",
                "primary_completion_action_after": "extend_mixed_then_stitch",
                "missing_side_before": "mixed",
                "missing_side_after": "mixed",
                "target_partial": "1",
                "target_resolved": "0",
            }
        ]
    if interval_worsened or terminal_gap_worsened:
        return [
            {
                "label": label,
                "transcript": "unsafe_tx",
                "gene_id": "unsafe_gene",
                "copy_group": "unsafe_gene",
                "length": "900",
                "status_before": "partial",
                "status_after": "partial",
                "interval_coverage_delta": "-0.200000",
                "kmer_coverage_delta": "0.000000",
                "terminal_gap_delta": "351.000000",
                "largest_gap_delta": "0.000000",
                "full_interval_before": "0",
                "full_interval_after": "0",
                "full_kmer_before": "0",
                "full_kmer_after": "0",
                "covered_intervals_before": "100-500",
                "covered_intervals_after": "100-200",
                "hits_before": "MinTx_cp1:100-500:+",
                "hits_after": "MinTx_cp1:100-200:+",
                "completion_bucket_before": "terminal_extend_then_stitch",
                "completion_bucket_after": "low_coverage_expand",
                "primary_completion_action_before": "extend_mixed_then_stitch",
                "primary_completion_action_after": "expand_low_coverage_partial",
                "missing_side_before": "mixed",
                "missing_side_after": "mixed",
                "target_partial": "1",
                "target_resolved": "0",
            }
        ]
    return []


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
