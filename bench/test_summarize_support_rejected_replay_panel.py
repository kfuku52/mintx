#!/usr/bin/env python3
"""Tests for summarize_support_rejected_replay_panel.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_support_rejected_replay_panel.py")


class SummarizeSupportRejectedReplayPanelTest(unittest.TestCase):
    def test_aggregates_safe_replay_rows_into_variant_plan(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_metric_tsv(
                root / "baseline.seed1.tsv",
                {
                    "kmer_recall": "0.100000",
                    "mean_transcript_coverage": "0.200000",
                    "uncontained_contigs": "0",
                },
            )
            write_metric_tsv(
                root / "baseline.seed2.tsv",
                {
                    "kmer_recall": "0.120000",
                    "mean_transcript_coverage": "0.250000",
                    "uncontained_contigs": "0",
                },
            )
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    summary_row(
                        species="arabidopsis",
                        seed="1",
                        baseline_eval="baseline.seed1.tsv",
                        kmer_recall="0.101000",
                        mean_transcript_coverage="0.201500",
                        selected_rows="2",
                        added_bases="60",
                        kmer_improved="5",
                        terminal_gap_delta="-60",
                        surface_profile="open_terminal_max5",
                    ),
                    summary_row(
                        species="arabidopsis",
                        seed="2",
                        baseline_eval="baseline.seed2.tsv",
                        kmer_recall="0.121500",
                        mean_transcript_coverage="0.251000",
                        selected_rows="1",
                        added_bases="34",
                        kmer_improved="3",
                        terminal_gap_delta="-34",
                        surface_profile="open_terminal_max5",
                    ),
                    {
                        **summary_row(
                            species="arabidopsis",
                            seed="3",
                            baseline_eval="baseline.seed2.tsv",
                            kmer_recall="0.200000",
                            mean_transcript_coverage="0.300000",
                            selected_rows="3",
                            added_bases="90",
                            kmer_improved="9",
                            terminal_gap_delta="-90",
                        ),
                        "tool": "trinity",
                    },
                ],
            )
            out = root / "aggregate.tsv"
            per_run = root / "per_run.tsv"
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
                    "--per-run-out",
                    str(per_run),
                    "--recommendation-out",
                    str(rank1),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--require-recommendation",
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--min-runs",
                    "2",
                    "--min-kmer-improved-transcripts",
                    "8",
                    "--min-target-terminal-gap-improved-transcripts",
                    "2",
                    "--max-target-terminal-gap-worsened-transcripts",
                    "0",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["group"], "species=arabidopsis")
            self.assertEqual(row["recommended"], "true")
            self.assertEqual(row["recommendation_rank"], "1")
            self.assertEqual(row["runs"], "2")
            self.assertEqual(row["selected_rows_sum"], "3")
            self.assertEqual(row["selected_added_bases_sum"], "94")
            self.assertEqual(row["kmer_improved_transcripts_sum"], "8")
            self.assertEqual(row["kmer_worsened_transcripts_sum"], "0")
            self.assertEqual(row["target_changed_transcripts_sum"], "8")
            self.assertEqual(row["target_interval_improved_transcripts_sum"], "8")
            self.assertEqual(row["target_terminal_gap_improved_transcripts_sum"], "2")
            self.assertEqual(row["target_terminal_gap_worsened_transcripts_sum"], "0")
            self.assertEqual(row["target_terminal_gap_delta_sum"], "-94")
            self.assertEqual(row["completion_extend_transcripts_delta_sum"], "-2")
            self.assertEqual(row["uncontained_contigs_delta_max"], "0")
            self.assertEqual(row["kmer_recall_delta_sum"], "0.0025")
            self.assertEqual(row["mean_transcript_coverage_delta_sum"], "0.0025")
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay auto",
                row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-as-assembly",
                row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-status "
                "support_rejected,novelty_rejected",
                row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-novelty-status "
                "local_pass,source_rejected",
                row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-side prefix,suffix",
                row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-surface-profile "
                "open_terminal_max5",
                row["compare_arg"],
            )
            self.assertIn("profile_open_terminal_max5", row["compare_variant"])
            self.assertIn(str(summary), row["summary_filter_group_paths"])
            self.assertEqual(
                row["summary_filter_group_next_stage"],
                "read_terminal_support_rejected_replay_recommendations",
            )
            self.assertIn(
                f"--summary-filter-groups {rank1}",
                row["next_strict_delta_filter_args"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage "
                "read_terminal_support_rejected_replay_recommendations",
                row["next_strict_delta_filter_args"],
            )
            self.assertEqual(
                row["next_replay_strict_delta_out"],
                str(variant_plan.with_suffix("")) + ".strict_delta.tsv",
            )
            self.assertIn(
                "--compare-variant default ''",
                row["next_replay_panel_args"],
            )
            self.assertIn(
                f"--compare-variant-plan {variant_plan}",
                row["next_replay_panel_args"],
            )
            self.assertIn(
                f"--variant-delta-new {row['compare_variant']}",
                row["next_replay_panel_args"],
            )
            self.assertIn(
                "--variant-delta-filter-to-read-terminal-support-rejected-replay-recommendations",
                row["next_replay_panel_args"],
            )
            self.assertIn(
                f"--read-terminal-support-rejected-replay-recommendations-recommendation-out {rank1}",
                row["next_replay_panel_args"],
            )
            self.assertIn("--compare-variant", row["compare_variant_arg"])
            self.assertIn(
                "read_terminal_support_rejected_replay_delta_kmer_improved_transcripts>=1",
                row["required_summary_sum_delta"],
            )
            self.assertIn(
                "read_terminal_support_rejected_replay_delta_target_terminal_gap_improved_transcripts>=1",
                row["required_summary_sum_delta"],
            )
            self.assertIn(
                "read_terminal_support_rejected_replay_delta_target_terminal_gap_worsened_transcripts<=0",
                row["required_summary_sum_delta"],
            )
            self.assertIn(
                "read_terminal_support_rejected_replay_selected_rows>=1",
                row["required_report_sum"],
            )
            self.assertIn(
                "read_terminal_support_rejected_replay_added_bases>=1",
                row["required_report_sum"],
            )
            self.assertIn("kmer_recall>=0", row["required_eval_sum_delta"])

            self.assertEqual(len(read_tsv(per_run)), 2)
            rank1_row = read_tsv(rank1)[0]
            self.assertEqual(rank1_row["recommended"], "true")
            self.assertEqual(
                rank1_row["summary_filter_group_next_stage"],
                "read_terminal_support_rejected_replay_recommendations",
            )
            self.assertEqual(
                rank1_row["next_replay_panel_args"],
                row["next_replay_panel_args"],
            )
            plan = read_tsv(variant_plan)
            self.assertEqual(len(plan), 1)
            self.assertEqual(plan[0]["compare_arg"], row["compare_arg"])
            self.assertEqual(plan[0]["required_report_sum"], row["required_report_sum"])
            self.assertEqual(plan[0]["required_eval_sum_delta"], row["required_eval_sum_delta"])
            self.assertEqual(
                plan[0]["summary_filter_group_next_stage"],
                "read_terminal_support_rejected_replay_recommendations",
            )
            self.assertEqual(
                plan[0]["next_strict_delta_filter_args"],
                row["next_strict_delta_filter_args"],
            )

    def test_rejects_uncontained_delta(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_metric_tsv(
                root / "baseline.tsv",
                {
                    "kmer_recall": "0.100000",
                    "mean_transcript_coverage": "0.200000",
                    "uncontained_contigs": "0",
                },
            )
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [
                    summary_row(
                        species="arabidopsis",
                        seed="1",
                        baseline_eval="baseline.tsv",
                        kmer_recall="0.110000",
                        mean_transcript_coverage="0.210000",
                        selected_rows="1",
                        added_bases="30",
                        kmer_improved="2",
                        terminal_gap_delta="-30",
                        uncontained_contigs="1",
                    )
                ],
            )
            out = root / "aggregate.tsv"
            rank1 = root / "rank1.tsv"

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
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["recommended"], "false")
            self.assertEqual(row["recommendation_status"], "rejected")
            self.assertIn("uncontained_delta_above_max", row["recommendation_reason"])
            rank1_row = read_tsv(rank1)[0]
            self.assertEqual(rank1_row["recommendation_status"], "no_recommendation")
            self.assertEqual(
                rank1_row["summary_filter_group_next_stage"],
                "read_terminal_support_rejected_replay_recommendations",
            )
            self.assertEqual(rank1_row["next_strict_delta_filter_args"], "")
            self.assertEqual(rank1_row["next_replay_panel_args"], "")

    def test_variant_plan_appends_probe_suffix_only_to_plan_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_metric_tsv(
                root / "baseline.tsv",
                {
                    "kmer_recall": "0.100000",
                    "mean_transcript_coverage": "0.200000",
                    "uncontained_contigs": "0",
                },
            )
            summary = root / "summary.tsv"
            row = summary_row(
                species="arabidopsis",
                seed="1",
                baseline_eval="baseline.tsv",
                kmer_recall="0.110000",
                mean_transcript_coverage="0.210000",
                selected_rows="1",
                added_bases="30",
                kmer_improved="2",
                terminal_gap_delta="-30",
            )
            row["read_terminal_support_rejected_replay_command"] += (
                " --max-trimmed-extension-bases 10"
                " --min-source-mean-cov 4.5"
                " --same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum 4"
                " --same-component-rescue-require-candidate-max-same-component-shared-path-relation shared_suffix"
                " --same-component-rescue-require-candidate-terminal-same-component-shared-path-relation shared_suffix"
                " --allow-primary-shorter-sequence-added-bases"
                " --allow-non-boundary-source"
                " --same-component-rescue-append-no-source-subsequence"
                " --resolve-record-idx-by-path"
                " --copy-source-extension-rows"
            )
            write_tsv(
                summary,
                [row],
            )
            out = root / "aggregate.tsv"
            rank1 = root / "rank1.tsv"
            variant_plan = root / "variant_plan.tsv"
            rescue_suffix = (
                "--mintx-component-read-terminal-support-rejected-replay-allow-shorter-sequence-added-bases "
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-max-same-component-shared-fraction 0.45"
            )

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
                    f"--variant-plan-compare-arg-suffix={rescue_suffix}",
                    "--require-recommendation",
                ],
                check=True,
            )

            aggregate_row = read_tsv(out)[0]
            self.assertEqual(aggregate_row["recommended"], "true")
            self.assertNotIn("allow-shorter-sequence-added-bases", aggregate_row["compare_arg"])
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases 10",
                aggregate_row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-min-source-mean-cov 4.5",
                aggregate_row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum 4",
                aggregate_row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-max-same-component-shared-path-relation shared_suffix",
                aggregate_row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-terminal-same-component-shared-path-relation shared_suffix",
                aggregate_row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-allow-non-boundary-source",
                aggregate_row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-allow-primary-shorter-sequence-added-bases",
                aggregate_row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-append-no-source-subsequence",
                aggregate_row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-resolve-record-idx-by-path",
                aggregate_row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-copy-source-extension-rows",
                aggregate_row["compare_arg"],
            )
            rank1_row = read_tsv(rank1)[0]
            self.assertNotIn("allow-shorter-sequence-added-bases", rank1_row["compare_arg"])
            self.assertIn(
                f"--compare-variant-plan {variant_plan}",
                rank1_row["next_replay_panel_args"],
            )

            plan_row = read_tsv(variant_plan)[0]
            self.assertIn("allow-shorter-sequence-added-bases", plan_row["compare_arg"])
            self.assertIn(
                "same-component-rescue-min-candidate-max-same-component-shared-fraction 0.45",
                plan_row["compare_arg"],
            )
            self.assertEqual(plan_row["panel_arg"], plan_row["compare_arg"])
            self.assertIn("allow-shorter-sequence-added-bases", plan_row["compare_variant_arg"])
            self.assertIn(
                "read_terminal_support_rejected_replay_delta_target_terminal_gap_improved_transcripts>=1",
                plan_row["required_summary_sum_delta"],
            )


def summary_row(
    *,
    species: str,
    seed: str,
    baseline_eval: str,
    kmer_recall: str,
    mean_transcript_coverage: str,
    selected_rows: str,
    added_bases: str,
    kmer_improved: str,
    terminal_gap_delta: str,
    uncontained_contigs: str = "0",
    surface_profile: str = "",
) -> dict[str, str]:
    command = (
        "python bench/replay_read_terminal_support_rejected.py records.tsv "
        "--component-fasta component.fa --out replay.fa "
        "--summary-out replay.summary.tsv --selected-out replay.selected.tsv "
        "--status support_rejected,novelty_rejected "
        "--novelty-status local_pass,source_rejected --side prefix,suffix"
    )
    if surface_profile:
        command += f" --surface-profile {surface_profile}"
    return {
        "tool": "mintx",
        "species": species,
        "seed": seed,
        "read_terminal_support_rejected_replay_status": "ok",
        "read_terminal_support_rejected_replay_eval_status": "ok",
        "read_terminal_support_rejected_replay_delta_status": "ok",
        "read_terminal_support_rejected_replay_command": command,
        "read_terminal_support_rejected_replay_baseline_eval": baseline_eval,
        "read_terminal_support_rejected_replay_summary": "replay.summary.tsv",
        "read_terminal_support_rejected_replay_eval": "replay.eval.tsv",
        "read_terminal_support_rejected_replay_delta_summary": "replay.delta.tsv",
        "read_terminal_support_rejected_replay_selected_rows": selected_rows,
        "read_terminal_support_rejected_replay_added_bases": added_bases,
        "read_terminal_support_rejected_replay_patched_records": "1",
        "read_terminal_support_rejected_replay_candidate_rows": "10",
        "read_terminal_support_rejected_replay_eligible_rows": selected_rows,
        "read_terminal_support_rejected_replay_eval_kmer_precision": "1.0",
        "read_terminal_support_rejected_replay_eval_uncontained_contigs": (
            uncontained_contigs
        ),
        "read_terminal_support_rejected_replay_eval_uncontained_novel_kmer_contigs": "0",
        "read_terminal_support_rejected_replay_eval_kmer_recall": kmer_recall,
        "read_terminal_support_rejected_replay_eval_mean_transcript_coverage": (
            mean_transcript_coverage
        ),
        "read_terminal_support_rejected_replay_delta_full_interval_delta": "0",
        "read_terminal_support_rejected_replay_delta_interval_75_delta": "0",
        "read_terminal_support_rejected_replay_delta_interval_50_delta": "0",
        "read_terminal_support_rejected_replay_delta_changed_transcripts": kmer_improved,
        "read_terminal_support_rejected_replay_delta_interval_improved_transcripts": "0",
        "read_terminal_support_rejected_replay_delta_interval_worsened_transcripts": "0",
        "read_terminal_support_rejected_replay_delta_kmer_improved_transcripts": (
            kmer_improved
        ),
        "read_terminal_support_rejected_replay_delta_kmer_worsened_transcripts": "0",
        "read_terminal_support_rejected_replay_delta_terminal_gap_improved_transcripts": "1",
        "read_terminal_support_rejected_replay_delta_terminal_gap_worsened_transcripts": "0",
        "read_terminal_support_rejected_replay_delta_terminal_gap_delta_sum": (
            terminal_gap_delta
        ),
        "read_terminal_support_rejected_replay_delta_target_transcripts": kmer_improved,
        "read_terminal_support_rejected_replay_delta_target_changed_transcripts": (
            kmer_improved
        ),
        "read_terminal_support_rejected_replay_delta_target_interval_improved_transcripts": (
            kmer_improved
        ),
        "read_terminal_support_rejected_replay_delta_target_interval_worsened_transcripts": "0",
        "read_terminal_support_rejected_replay_delta_target_terminal_gap_improved_transcripts": "1",
        "read_terminal_support_rejected_replay_delta_target_terminal_gap_worsened_transcripts": "0",
        "read_terminal_support_rejected_replay_delta_target_recovered_converted_transcripts": "0",
        "read_terminal_support_rejected_replay_delta_target_completion_bucket_resolved_transcripts": "0",
        "read_terminal_support_rejected_replay_delta_target_terminal_gap_delta_sum": (
            terminal_gap_delta
        ),
        "read_terminal_support_rejected_replay_delta_target_uncovered_delta_sum": (
            terminal_gap_delta
        ),
        "read_terminal_support_rejected_replay_delta_completion_extend_transcripts_delta": "-1",
        "read_terminal_support_rejected_replay_delta_completion_extend_then_stitch_transcripts_delta": "0",
        "read_terminal_support_rejected_replay_delta_completion_stitch_bridge_transcripts_delta": "0",
        "read_terminal_support_rejected_replay_delta_completion_kmer_ordering_transcripts_delta": "0",
        "read_terminal_support_rejected_replay_delta_completion_terminal_gap_bases_delta": (
            terminal_gap_delta
        ),
        "read_terminal_support_rejected_replay_delta_completion_uncovered_bases_delta": (
            terminal_gap_delta
        ),
    }


def write_metric_tsv(path: Path, metrics: dict[str, str]) -> None:
    write_tsv(
        path,
        [{"metric": metric, "value": value} for metric, value in metrics.items()],
    )


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fields: list[str] = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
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
