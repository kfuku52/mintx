#!/usr/bin/env python3
"""Tests for summarize_tool_leaderboard.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_tool_leaderboard.py")


class SummarizeToolLeaderboardTest(unittest.TestCase):
    def test_ranks_tools_across_matched_summary_groups(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [
                    row("seed1", "mintx", "0.90", "1.0", "100", "500"),
                    row("seed1", "rnaspades", "0.80", "2.0", "300", "300"),
                    row("seed1", "rnabloom", "0.85", "3.0", "900", "400"),
                    row("seed2", "mintx", "0.70", "1.5", "120", "550"),
                    row("seed2", "rnaspades", "0.75", "2.5", "320", "320"),
                    row("seed2", "rnabloom", "0.85", "3.5", "950", "420"),
                ],
            )
            out = root / "leaderboard.tsv"
            subprocess.run(
                [sys.executable, str(SCRIPT), "--summary", str(summary), "--out", str(out)],
                check=True,
            )

            rows = {item["tool_label"]: item for item in read_tsv(out)}
            self.assertEqual(rows["mintx"]["quality_metric"], "eval_path_full_recall")
            self.assertEqual(rows["mintx"]["groups"], "2")
            self.assertEqual(rows["mintx"]["quality_win_groups"], "1")
            self.assertEqual(rows["rnabloom"]["quality_win_groups"], "1")
            self.assertEqual(rows["mintx"]["speed_win_groups"], "2")
            self.assertEqual(rows["mintx"]["rss_win_groups"], "2")
            self.assertEqual(rows["rnaspades"]["compact_win_groups"], "2")
            self.assertEqual(rows["mintx"]["mean_quality_rank"], "2")
            self.assertEqual(rows["rnabloom"]["mean_quality_rank"], "1.5")

    def test_label_column_separates_compare_variants(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    variant_row("high", "0.90", "2.0"),
                    variant_row("low", "0.88", "1.5"),
                    {
                        "dataset": "d1",
                        "seed": "7",
                        "tool": "rnaspades",
                        "compare_variant": "",
                        "status": "ok",
                        "seconds": "3.0",
                        "peak_rss_bytes": "400",
                        "eval_path_full_recall": "0.50",
                    },
                ],
            )
            out = root / "leaderboard.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--label-column",
                    "compare_variant",
                ],
                check=True,
            )

            rows = {item["tool_label"]: item for item in read_tsv(out)}
            self.assertIn("mintx_multimin:high", rows)
            self.assertIn("mintx_multimin:low", rows)
            self.assertEqual(rows["mintx_multimin:high"]["quality_win_groups"], "1")
            self.assertEqual(rows["mintx_multimin:low"]["speed_win_groups"], "1")

    def test_auto_quality_falls_back_to_remap_for_truth_free_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.aggregate.tsv"
            write_tsv(
                summary,
                [
                    aggregate_row("mintx_adaptive", "0.30", "1.0"),
                    aggregate_row("rnaspades", "0.25", "2.0"),
                ],
            )
            out = root / "leaderboard.tsv"
            subprocess.run(
                [sys.executable, str(SCRIPT), "--summary", str(summary), "--out", str(out)],
                check=True,
            )

            rows = {item["tool_label"]: item for item in read_tsv(out)}
            self.assertEqual(rows["mintx_adaptive"]["quality_metric"], "remap_overall_alignment_rate")
            self.assertEqual(rows["mintx_adaptive"]["quality_win_groups"], "1")
            self.assertEqual(rows["mintx_adaptive"]["speed_win_groups"], "1")

    def test_default_metrics_include_partial_interval_and_coverage(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            mintx = row("seed1", "mintx", "0.40", "1.0", "100", "500")
            rnaspades = row("seed1", "rnaspades", "0.50", "2.0", "300", "600")
            mintx.update(
                {
                    "eval_full_interval_or_truth_contained_recall": "0.40",
                    "eval_interval_covered_recall": "0.90",
                    "eval_interval_covered_75_recall": "0.70",
                    "eval_mean_transcript_coverage": "0.80",
                    "eval_full_transcript_kmer_recall": "0.60",
                    "eval_mean_transcript_kmer_coverage": "0.85",
                }
            )
            rnaspades.update(
                {
                    "eval_full_interval_or_truth_contained_recall": "0.50",
                    "eval_interval_covered_recall": "0.80",
                    "eval_interval_covered_75_recall": "0.60",
                    "eval_mean_transcript_coverage": "0.70",
                    "eval_full_transcript_kmer_recall": "0.90",
                    "eval_mean_transcript_kmer_coverage": "0.95",
                }
            )
            write_tsv(summary, [mintx, rnaspades])
            out = root / "leaderboard.tsv"
            subprocess.run(
                [sys.executable, str(SCRIPT), "--summary", str(summary), "--out", str(out)],
                check=True,
            )

            rows = {item["tool_label"]: item for item in read_tsv(out)}
            self.assertEqual(rows["mintx"]["mean_eval_interval_covered_recall"], "0.9")
            self.assertEqual(rows["mintx"]["win_groups_eval_interval_covered_75_recall"], "1")
            self.assertEqual(rows["mintx"]["mean_rank_eval_mean_transcript_coverage"], "1")
            self.assertEqual(rows["rnaspades"]["mean_rank_eval_full_transcript_kmer_recall"], "1")
            self.assertEqual(rows["rnaspades"]["win_groups_eval_mean_transcript_kmer_coverage"], "1")
            self.assertEqual(
                rows["mintx"]["mean_eval_full_interval_or_truth_contained_coverage_gap"],
                "0.4",
            )
            self.assertEqual(
                rows["mintx"]["mean_eval_full_interval_or_truth_contained_conversion_rate"],
                "0.5",
            )
            self.assertEqual(
                rows["rnaspades"]["mean_rank_eval_full_interval_or_truth_contained_coverage_gap"],
                "1",
            )
            self.assertEqual(
                rows["rnaspades"]["mean_rank_eval_full_transcript_kmer_conversion_rate"],
                "1",
            )

    def test_default_metrics_include_gene_isoform_classification(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            mintx = row("seed1", "mintx", "0.80", "1.0", "100", "500")
            trinity = row("seed1", "trinity", "0.80", "2.0", "200", "600")
            mintx.update(
                {
                    "eval_gene_isoform_called_truth_gene_recall": "1.0",
                    "eval_gene_isoform_called_truth_transcript_recall": "0.9",
                    "eval_gene_isoform_output_gene_group_purity": "1.0",
                    "eval_gene_isoform_output_gene_group_merge_rate": "0.0",
                    "eval_gene_isoform_truth_gene_split_rate": "0.0",
                    "eval_gene_isoform_same_output_gene_pair_precision": "1.0",
                    "eval_gene_isoform_same_truth_gene_pair_recall": "1.0",
                    "eval_gene_isoform_truth_transcript_overcall_rate": "0.0",
                    "eval_gene_isoform_multi_isoform_gene_complete_call_recall": "0.75",
                    "eval_gene_isoform_multi_isoform_gene_mean_best_isoform_fraction": "0.9",
                    "eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall": "1.0",
                    "eval_gene_isoform_multi_hit_output_gene_group_merge_rate": "0.0",
                    "eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall": "1.0",
                    "eval_gene_isoform_coverage_hit_output_gene_group_purity": "1.0",
                    "eval_gene_isoform_coverage_hit_output_gene_group_merge_rate": "0.0",
                }
            )
            trinity.update(
                {
                    "eval_gene_isoform_called_truth_gene_recall": "1.0",
                    "eval_gene_isoform_called_truth_transcript_recall": "1.0",
                    "eval_gene_isoform_output_gene_group_purity": "0.8",
                    "eval_gene_isoform_output_gene_group_merge_rate": "0.2",
                    "eval_gene_isoform_truth_gene_split_rate": "0.1",
                    "eval_gene_isoform_same_output_gene_pair_precision": "0.8",
                    "eval_gene_isoform_same_truth_gene_pair_recall": "0.9",
                    "eval_gene_isoform_truth_transcript_overcall_rate": "0.2",
                    "eval_gene_isoform_multi_isoform_gene_complete_call_recall": "1.0",
                    "eval_gene_isoform_multi_isoform_gene_mean_best_isoform_fraction": "1.0",
                    "eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall": "1.0",
                    "eval_gene_isoform_multi_hit_output_gene_group_merge_rate": "0.1",
                    "eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall": "1.0",
                    "eval_gene_isoform_coverage_hit_output_gene_group_purity": "0.8",
                    "eval_gene_isoform_coverage_hit_output_gene_group_merge_rate": "0.1",
                }
            )
            write_tsv(summary, [mintx, trinity])
            out = root / "leaderboard.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--quality-metric",
                    "eval_gene_isoform_multi_isoform_gene_complete_call_recall",
                ],
                check=True,
            )

            rows = {item["tool_label"]: item for item in read_tsv(out)}
            self.assertEqual(
                rows["mintx"]["quality_metric"],
                "eval_gene_isoform_multi_isoform_gene_complete_call_recall",
            )
            self.assertEqual(rows["mintx"]["mean_eval_path_full_recall"], "0.8")
            self.assertEqual(rows["mintx"]["mean_eval_gene_isoform_output_gene_group_purity"], "1")
            self.assertEqual(rows["mintx"]["win_groups_eval_gene_isoform_output_gene_group_merge_rate"], "1")
            self.assertEqual(rows["mintx"]["mean_rank_eval_gene_isoform_truth_gene_split_rate"], "1")
            self.assertEqual(rows["mintx"]["win_groups_eval_gene_isoform_same_truth_gene_pair_recall"], "1")
            self.assertEqual(
                rows["trinity"]["win_groups_eval_gene_isoform_multi_isoform_gene_complete_call_recall"],
                "1",
            )
            self.assertEqual(
                rows["mintx"]["mean_eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall"],
                "1",
            )
            self.assertEqual(
                rows["mintx"]["win_groups_eval_gene_isoform_multi_hit_output_gene_group_merge_rate"],
                "1",
            )
            self.assertEqual(
                rows["mintx"]["mean_eval_gene_isoform_coverage_hit_multi_isoform_gene_complete_call_recall"],
                "1",
            )
            self.assertEqual(
                rows["mintx"]["win_groups_eval_gene_isoform_coverage_hit_output_gene_group_merge_rate"],
                "1",
            )

    def test_pairs_tools_from_split_summary_files_by_dataset_identity(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first = root / "first.tsv"
            second = root / "second.tsv"
            mintx_row = row("seed1", "mintx", "0.80", "1.0", "100", "500")
            trinity_row = row("seed1", "trinity", "0.90", "10.0", "800", "900")
            mintx_row.update({"truth": "first/truth.fa", "left": "first/r1.fq", "right": "first/r2.fq"})
            trinity_row.update({"truth": "second/truth.fa", "left": "second/r1.fq", "right": "second/r2.fq"})
            write_tsv(first, [mintx_row])
            write_tsv(second, [trinity_row])
            out = root / "leaderboard.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(first),
                    "--summary",
                    str(second),
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {item["tool_label"]: item for item in read_tsv(out)}
            self.assertEqual(rows["trinity"]["quality_win_groups"], "1")
            self.assertEqual(rows["mintx"]["speed_win_groups"], "1")
            self.assertEqual(rows["mintx"]["rss_win_groups"], "1")


def row(dataset: str, tool: str, quality: str, seconds: str, rss: str, bases: str) -> dict[str, str]:
    return {
        "dataset": dataset,
        "tool": tool,
        "status": "ok",
        "seconds": seconds,
        "peak_rss_bytes": rss,
        "assembly_nonredundant_bases": bases,
        "eval_path_full_recall": quality,
    }


def variant_row(variant: str, quality: str, seconds: str) -> dict[str, str]:
    return {
        "dataset": "d1",
        "seed": "7",
        "tool": "mintx_multimin",
        "compare_variant": variant,
        "status": "ok",
        "seconds": seconds,
        "peak_rss_bytes": "100",
        "eval_path_full_recall": quality,
    }


def aggregate_row(tool: str, remap: str, seconds: str) -> dict[str, str]:
    return {
        "tool": tool,
        "statuses": "ok",
        "failed_runs": "0",
        "missing_runs": "0",
        "seconds_mean": seconds,
        "remap_overall_alignment_rate_mean": remap,
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = []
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


if __name__ == "__main__":
    unittest.main()
