#!/usr/bin/env python3
"""Tests for summarize_compare_variants.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_compare_variants.py")


class SummarizeCompareVariantsTest(unittest.TestCase):
    def test_variant_deltas_and_threshold_flags(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("7", "high", "0.90", "10.0", "1000", "0"),
                    row("7", "low", "0.88", "8.0", "700", "0"),
                    row("7", "tiny", "0.80", "6.0", "600", "2"),
                    row("11", "high", "1.00", "20.0", "2000", "0"),
                    row("11", "low", "0.98", "14.0", "1500", "0"),
                    row("11", "tiny", "0.90", "12.0", "1400", "1"),
                ],
            )
            out = root / "variant_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--baseline-variant",
                    "high",
                    "--max-quality-loss",
                    "0.03",
                    "--max-precision-loss",
                    "0",
                    "--max-uncontained-delta",
                    "0",
                ],
                check=True,
            )

            rows = {(item["tool"], item["compare_variant"]): item for item in read_tsv(out)}
            high = rows[("mintx_multimin", "high")]
            self.assertEqual(high["selection_rank"], "")
            self.assertEqual(high["recommended"], "false")
            self.assertEqual(high["selection_status"], "baseline_reference")

            low = rows[("mintx_multimin", "low")]
            self.assertEqual(low["passes_thresholds"], "true")
            self.assertEqual(low["selection_rank"], "1")
            self.assertEqual(low["recommended"], "true")
            self.assertEqual(low["selection_status"], "recommended")
            self.assertEqual(low["paired_groups"], "2")
            self.assertEqual(low["mean_delta_eval_full_interval_or_truth_contained_recall"], "-0.02")
            self.assertEqual(low["mean_ratio_seconds"], "0.75")
            self.assertEqual(low["mean_ratio_peak_rss_bytes"], "0.725")

            tiny = rows[("mintx_multimin", "tiny")]
            self.assertEqual(tiny["passes_thresholds"], "false")
            self.assertEqual(tiny["recommended"], "false")
            self.assertEqual(tiny["selection_status"], "rejected")
            self.assertIn("quality_loss", tiny["selection_reason"])
            self.assertIn("uncontained_increase", tiny["selection_reason"])
            self.assertEqual(tiny["max_delta_eval_uncontained_contigs"], "2")

    def test_auto_quality_metric_falls_back_to_remap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "real_read_summary.tsv"
            write_tsv(
                summary,
                [
                    remap_row("default", "0.50", "5.0"),
                    remap_row("compact", "0.49", "4.0"),
                ],
            )
            out = root / "variant_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--baseline-variant",
                    "default",
                    "--max-quality-loss",
                    "0.02",
                ],
                check=True,
            )

            rows = {(item["tool"], item["compare_variant"]): item for item in read_tsv(out)}
            compact = rows[("mintx_adaptive", "compact")]
            self.assertEqual(compact["quality_metric"], "remap_overall_alignment_rate")
            self.assertEqual(compact["passes_thresholds"], "true")
            self.assertEqual(compact["recommended"], "true")
            self.assertEqual(compact["mean_delta_remap_overall_alignment_rate"], "-0.01")

    def test_incomplete_variant_is_rejected_by_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("7", "high", "0.90", "10.0", "1000", "0"),
                    row("7", "subset", "0.91", "9.0", "900", "0"),
                    row("11", "high", "1.00", "20.0", "2000", "0"),
                ],
            )
            out = root / "variant_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--baseline-variant",
                    "high",
                ],
                check=True,
            )

            rows = {(item["tool"], item["compare_variant"]): item for item in read_tsv(out)}
            subset = rows[("mintx_multimin", "subset")]
            self.assertEqual(subset["expected_baseline_groups"], "2")
            self.assertEqual(subset["groups"], "1")
            self.assertEqual(subset["missing_variant_groups"], "1")
            self.assertEqual(subset["passes_thresholds"], "false")
            self.assertEqual(subset["recommended"], "false")
            self.assertIn("missing_variant_groups", subset["selection_reason"])

            out_allowed = root / "variant_summary_allowed.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out_allowed),
                    "--baseline-variant",
                    "high",
                    "--allow-incomplete-variants",
                ],
                check=True,
            )
            allowed_rows = {
                (item["tool"], item["compare_variant"]): item for item in read_tsv(out_allowed)
            }
            self.assertEqual(allowed_rows[("mintx_multimin", "subset")]["passes_thresholds"], "true")
            self.assertEqual(allowed_rows[("mintx_multimin", "subset")]["recommended"], "true")

    def test_report_sum_requirement_rejects_noop_variant(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("7", "base", "0.90", "10.0", "1000", "0", read_terminal_paths="0"),
                    row("7", "noop", "0.90", "9.0", "900", "0", read_terminal_paths="0"),
                    row("7", "active", "0.90", "9.5", "950", "0", read_terminal_paths="2"),
                    row("11", "base", "1.00", "20.0", "2000", "0", read_terminal_paths="0"),
                    row("11", "noop", "1.00", "19.0", "1900", "0", read_terminal_paths="0"),
                    row("11", "active", "1.00", "18.0", "1800", "0", read_terminal_paths="3"),
                ],
            )
            out = root / "variant_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--baseline-variant",
                    "base",
                    "--require-report-sum",
                    "component_path_read_terminal_extended_paths>=1",
                ],
                check=True,
            )

            rows = {(item["tool"], item["compare_variant"]): item for item in read_tsv(out)}
            active = rows[("mintx_multimin", "active")]
            self.assertEqual(active["passes_thresholds"], "true")
            self.assertEqual(active["recommended"], "true")
            self.assertEqual(
                active["required_report_sums"],
                "report_component_path_read_terminal_extended_paths=5>=1",
            )

            noop = rows[("mintx_multimin", "noop")]
            self.assertEqual(noop["passes_thresholds"], "false")
            self.assertEqual(noop["recommended"], "false")
            self.assertIn("report_sum_requirement", noop["selection_reason"])
            self.assertEqual(
                noop["failed_report_sum_requirements"],
                "report_component_path_read_terminal_extended_paths>=1",
            )

    def test_variant_report_sum_requirement_applies_only_to_named_variant(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("7", "base", "0.90", "10.0", "1000", "0"),
                    row("7", "bridge", "0.90", "9.0", "900", "0", boundary_patch_paths="2"),
                    row("7", "extend", "0.90", "8.0", "800", "0", read_terminal_paths="3"),
                    row("7", "bridge_noop", "0.90", "7.0", "700", "0"),
                ],
            )
            out = root / "variant_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--baseline-variant",
                    "base",
                    "--variant-require-report-sum",
                    "bridge:component_path_boundary_join_patch_paths>=1",
                    "--variant-require-report-sum",
                    "extend:component_path_read_terminal_extended_paths>=1",
                    "--variant-require-report-sum",
                    "bridge_noop:component_path_boundary_join_patch_paths>=1",
                ],
                check=True,
            )

            rows = {(item["tool"], item["compare_variant"]): item for item in read_tsv(out)}
            bridge = rows[("mintx_multimin", "bridge")]
            self.assertEqual(bridge["passes_thresholds"], "true")
            self.assertEqual(
                bridge["required_report_sums"],
                "report_component_path_boundary_join_patch_paths=2>=1",
            )
            self.assertEqual(bridge["failed_report_sum_requirements"], "")

            extend = rows[("mintx_multimin", "extend")]
            self.assertEqual(extend["passes_thresholds"], "true")
            self.assertEqual(
                extend["required_report_sums"],
                "report_component_path_read_terminal_extended_paths=3>=1",
            )
            self.assertEqual(extend["failed_report_sum_requirements"], "")

            bridge_noop = rows[("mintx_multimin", "bridge_noop")]
            self.assertEqual(bridge_noop["passes_thresholds"], "false")
            self.assertEqual(bridge_noop["recommended"], "false")
            self.assertIn("report_sum_requirement", bridge_noop["selection_reason"])
            self.assertEqual(
                bridge_noop["failed_report_sum_requirements"],
                "report_component_path_boundary_join_patch_paths>=1",
            )

    def test_selection_metric_ranks_passing_variants_by_partial_recovery_delta(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("7", "base", "0.90", "10.0", "1000", "4", interval75="0.70"),
                    row("7", "fast", "0.90", "8.0", "800", "3", interval75="0.71"),
                    row("7", "partial", "0.90", "9.0", "900", "1", interval75="0.75"),
                    row("11", "base", "0.90", "10.0", "1000", "4", interval75="0.70"),
                    row("11", "fast", "0.90", "8.0", "800", "3", interval75="0.71"),
                    row("11", "partial", "0.90", "9.0", "900", "1", interval75="0.76"),
                ],
            )
            default_out = root / "variant_summary_default.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(default_out),
                    "--baseline-variant",
                    "base",
                ],
                check=True,
            )
            default_rows = {
                (item["tool"], item["compare_variant"]): item for item in read_tsv(default_out)
            }
            self.assertEqual(default_rows[("mintx_multimin", "fast")]["recommended"], "true")

            selected_out = root / "variant_summary_selected.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(selected_out),
                    "--baseline-variant",
                    "base",
                    "--selection-metric",
                    "interval_covered_75_recall",
                ],
                check=True,
            )
            selected_rows = {
                (item["tool"], item["compare_variant"]): item for item in read_tsv(selected_out)
            }
            fast = selected_rows[("mintx_multimin", "fast")]
            partial = selected_rows[("mintx_multimin", "partial")]
            self.assertEqual(partial["recommended"], "true")
            self.assertEqual(partial["selection_rank"], "1")
            self.assertEqual(partial["selection_metric"], "eval_interval_covered_75_recall")
            self.assertEqual(partial["selection_metric_mean_delta"], "0.055")
            self.assertEqual(partial["selection_metric_improvement"], "0.055")
            self.assertEqual(partial["mean_delta_eval_interval_covered_75_recall"], "0.055")
            self.assertEqual(fast["recommended"], "false")
            self.assertEqual(fast["selection_status"], "passing_candidate")

            gated_out = root / "variant_summary_selected_gated.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(gated_out),
                    "--baseline-variant",
                    "base",
                    "--selection-metric",
                    "interval_covered_75_recall",
                    "--min-selection-delta",
                    "0.05",
                ],
                check=True,
            )
            gated_rows = {
                (item["tool"], item["compare_variant"]): item for item in read_tsv(gated_out)
            }
            gated_fast = gated_rows[("mintx_multimin", "fast")]
            gated_partial = gated_rows[("mintx_multimin", "partial")]
            self.assertEqual(gated_partial["recommended"], "true")
            self.assertEqual(gated_partial["selection_min_delta"], "0.05")
            self.assertEqual(gated_fast["passes_thresholds"], "false")
            self.assertEqual(gated_fast["recommended"], "false")
            self.assertEqual(gated_fast["selection_status"], "rejected")
            self.assertEqual(gated_fast["selection_metric_mean_delta"], "0.01")
            self.assertEqual(gated_fast["selection_metric_improvement"], "0.01")
            self.assertIn("selection_metric_delta", gated_fast["selection_reason"])

            lower_is_better_out = root / "variant_summary_selected_min_direction.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(lower_is_better_out),
                    "--baseline-variant",
                    "base",
                    "--selection-metric",
                    "uncontained_contigs",
                    "--selection-metric-direction",
                    "min",
                    "--min-selection-delta",
                    "2",
                ],
                check=True,
            )
            lower_is_better_rows = {
                (item["tool"], item["compare_variant"]): item
                for item in read_tsv(lower_is_better_out)
            }
            min_fast = lower_is_better_rows[("mintx_multimin", "fast")]
            min_partial = lower_is_better_rows[("mintx_multimin", "partial")]
            self.assertEqual(min_partial["recommended"], "true")
            self.assertEqual(min_partial["selection_metric_mean_delta"], "-3")
            self.assertEqual(min_partial["selection_metric_improvement"], "3")
            self.assertEqual(min_fast["passes_thresholds"], "false")
            self.assertEqual(min_fast["selection_metric_mean_delta"], "-1")
            self.assertEqual(min_fast["selection_metric_improvement"], "1")
            self.assertIn("selection_metric_delta", min_fast["selection_reason"])

    def test_selection_metric_can_use_partial_to_full_conversion_gap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row(
                        "7",
                        "base",
                        "0.40",
                        "10.0",
                        "1000",
                        "0",
                        mean_coverage="0.80",
                        full_kmer="0.50",
                        mean_kmer_coverage="0.90",
                    ),
                    row(
                        "7",
                        "fast",
                        "0.42",
                        "8.0",
                        "800",
                        "0",
                        mean_coverage="0.81",
                        full_kmer="0.52",
                        mean_kmer_coverage="0.91",
                    ),
                    row(
                        "7",
                        "closer",
                        "0.48",
                        "9.0",
                        "900",
                        "0",
                        mean_coverage="0.76",
                        full_kmer="0.64",
                        mean_kmer_coverage="0.88",
                    ),
                ],
            )
            out = root / "variant_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--baseline-variant",
                    "base",
                    "--selection-metric",
                    "full_interval_or_truth_contained_coverage_gap",
                    "--selection-metric-direction",
                    "min",
                    "--min-selection-delta",
                    "0.05",
                ],
                check=True,
            )

            rows = {(item["tool"], item["compare_variant"]): item for item in read_tsv(out)}
            closer = rows[("mintx_multimin", "closer")]
            fast = rows[("mintx_multimin", "fast")]
            self.assertEqual(closer["recommended"], "true")
            self.assertEqual(closer["selection_rank"], "1")
            self.assertEqual(
                closer["selection_metric"],
                "eval_full_interval_or_truth_contained_coverage_gap",
            )
            self.assertEqual(closer["mean_eval_full_interval_or_truth_contained_coverage_gap"], "0.28")
            self.assertEqual(
                closer["mean_delta_eval_full_interval_or_truth_contained_coverage_gap"],
                "-0.12",
            )
            self.assertEqual(closer["selection_metric_improvement"], "0.12")
            self.assertEqual(fast["passes_thresholds"], "false")
            self.assertEqual(fast["selection_metric_improvement"], "0.01")
            self.assertIn("selection_metric_delta", fast["selection_reason"])
            self.assertEqual(
                closer["mean_eval_full_transcript_kmer_conversion_rate"],
                "0.727272727273",
            )


def row(
    seed: str,
    variant: str,
    recall: str,
    seconds: str,
    rss: str,
    uncontained: str,
    *,
    read_terminal_paths: str = "",
    boundary_patch_paths: str = "",
    boundary_rescued_paths: str = "",
    interval75: str = "",
    mean_coverage: str = "",
    full_kmer: str = "",
    mean_kmer_coverage: str = "",
) -> dict[str, str]:
    item = {
        "panel_id": "arabidopsis",
        "provider": "ensembl",
        "division": "plants",
        "species": "arabidopsis_thaliana",
        "scenario": "degraded",
        "seed": seed,
        "compare_variant": variant,
        "tool": "mintx_multimin",
        "status": "ok",
        "seconds": seconds,
        "peak_rss_bytes": rss,
        "eval_full_interval_or_truth_contained_recall": recall,
        "eval_kmer_precision": "1.0",
        "eval_uncontained_contigs": uncontained,
        "report_component_path_read_terminal_extended_paths": read_terminal_paths,
        "report_component_path_boundary_join_patch_paths": boundary_patch_paths,
        "report_component_path_boundary_join_nonconsolidating_rescued_paths": boundary_rescued_paths,
    }
    if interval75:
        item["eval_interval_covered_75_recall"] = interval75
    if mean_coverage:
        item["eval_mean_transcript_coverage"] = mean_coverage
    if full_kmer:
        item["eval_full_transcript_kmer_recall"] = full_kmer
    if mean_kmer_coverage:
        item["eval_mean_transcript_kmer_coverage"] = mean_kmer_coverage
    return item


def remap_row(variant: str, remap: str, seconds: str) -> dict[str, str]:
    return {
        "sample_id": "human",
        "provider": "gencode",
        "species": "human",
        "compare_variant": variant,
        "tool": "mintx_adaptive",
        "status": "ok",
        "seconds": seconds,
        "remap_overall_alignment_rate": remap,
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
