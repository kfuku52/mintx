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


def row(
    seed: str,
    variant: str,
    recall: str,
    seconds: str,
    rss: str,
    uncontained: str,
    *,
    read_terminal_paths: str = "",
) -> dict[str, str]:
    return {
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
    }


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
