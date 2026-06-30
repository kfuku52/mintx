#!/usr/bin/env python3
"""Tests for summarize_component_terminal_trim.py helpers."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace


SCRIPT = Path(__file__).with_name("summarize_component_terminal_trim.py")


def load_module():
    spec = importlib.util.spec_from_file_location("summarize_component_terminal_trim", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class SummarizeComponentTerminalTrimTest(unittest.TestCase):
    def test_aggregate_ranks_passing_compact_variant(self) -> None:
        module = load_module()
        args = default_args()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            seed7 = root / "seed7.tsv"
            seed13 = root / "seed13.tsv"
            write_summary(
                seed7,
                [
                    row("baseline", "false", "", "", "", "", seconds_ratio=1.0, base_ratio=1.0),
                    row("trim_s64_r2_c0_b8", "true", "64", "2", "0", "8", seconds_ratio=0.9, base_ratio=0.98, trimmed_bases=20),
                    row("trim_s64_r2_c0_b16", "true", "64", "2", "0", "16", seconds_ratio=0.95, base_ratio=0.96, trimmed_bases=40),
                ],
            )
            write_summary(
                seed13,
                [
                    row("baseline", "false", "", "", "", "", seconds_ratio=1.0, base_ratio=1.0),
                    row("trim_s64_r2_c0_b8", "true", "64", "2", "0", "8", seconds_ratio=0.95, base_ratio=0.99, trimmed_bases=10),
                    row("trim_s64_r2_c0_b16", "true", "64", "2", "0", "16", seconds_ratio=1.0, base_ratio=0.97, trimmed_bases=30),
                ],
            )

            rows = module.aggregate([("seed7", seed7), ("seed13", seed13)], args)

        self.assertEqual(rows[0]["variant"], "trim_s64_r2_c0_b16")
        self.assertEqual(rows[0]["passes_thresholds"], "true")
        self.assertEqual(rows[0]["selection_rank"], "1")
        self.assertEqual(rows[0]["recommended"], "true")
        self.assertEqual(rows[0]["selection_status"], "recommended")
        self.assertEqual(rows[0]["ok_runs"], "2")
        self.assertEqual(rows[0]["mean_assembly_bases_vs_baseline"], "0.965")
        self.assertEqual(rows[0]["mean_trimmed_bases"], "35")
        self.assertEqual(rows[1]["variant"], "trim_s64_r2_c0_b8")
        self.assertEqual(rows[1]["selection_rank"], "2")
        self.assertEqual(rows[1]["recommended"], "false")
        self.assertEqual(rows[1]["selection_status"], "passing_candidate")
        by_variant = {item["variant"]: item for item in rows}
        self.assertEqual(by_variant["baseline"]["selection_rank"], "")
        self.assertEqual(by_variant["baseline"]["selection_status"], "baseline")

    def test_aggregate_carries_terminal_trim_preset(self) -> None:
        module = load_module()
        args = default_args()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "seed.tsv"
            write_summary(
                path,
                [
                    row("baseline", "false", "", "", "", ""),
                    row(
                        "preset_degraded-clean",
                        "true",
                        "64",
                        "2",
                        "0",
                        "16",
                        preset="degraded-clean",
                    ),
                ],
            )

            rows = module.aggregate([("seed", path)], args)

        by_variant = {item["variant"]: item for item in rows}
        self.assertEqual(
            by_variant["preset_degraded-clean"]["terminal_trim_preset"],
            "degraded-clean",
        )

    def test_missing_variant_fails_expected_runs(self) -> None:
        module = load_module()
        args = default_args()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            seed7 = root / "seed7.tsv"
            seed13 = root / "seed13.tsv"
            write_summary(seed7, [row("baseline", "false", "", "", "", ""), row("trim", "true", "64", "2", "0", "8")])
            write_summary(seed13, [row("baseline", "false", "", "", "", "")])

            rows = module.aggregate([("seed7", seed7), ("seed13", seed13)], args)

        by_variant = {item["variant"]: item for item in rows}
        self.assertEqual(by_variant["trim"]["ok_runs"], "1")
        self.assertEqual(by_variant["trim"]["failed_runs"], "1")
        self.assertEqual(by_variant["trim"]["passes_thresholds"], "false")
        self.assertEqual(by_variant["trim"]["selection_status"], "rejected")
        self.assertIn("missing_or_failed_runs", by_variant["trim"]["selection_reason"])

    def test_quality_threshold_rejects_recall_loss(self) -> None:
        module = load_module()
        args = default_args()
        args.max_full_recall_loss = 0.01
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "seed.tsv"
            write_summary(
                path,
                [
                    row("baseline", "false", "", "", "", ""),
                    row(
                        "trim",
                        "true",
                        "64",
                        "2",
                        "0",
                        "8",
                        full_recall_delta=-0.02,
                    ),
                ],
            )

            rows = module.aggregate([("seed", path)], args)

        by_variant = {item["variant"]: item for item in rows}
        self.assertEqual(by_variant["trim"]["passes_thresholds"], "false")
        self.assertEqual(by_variant["trim"]["selection_status"], "rejected")
        self.assertIn(
            "contained_or_interval_recall_loss",
            by_variant["trim"]["selection_reason"],
        )
        self.assertEqual(by_variant["trim"]["min_eval_full_interval_or_truth_contained_recall_delta"], "-0.02")


def default_args() -> SimpleNamespace:
    return SimpleNamespace(
        max_full_recall_loss=0.0,
        max_kmer_precision_loss=0.0,
        max_uncontained_delta=0.0,
        max_chimeric_rate_increase=0.0,
        max_seconds_ratio=1.10,
        max_rss_ratio=1.05,
        max_output_base_ratio=1.0,
    )


def write_summary(path: Path, rows: list[dict[str, str]]) -> None:
    fields = [
        "variant",
        "terminal_trim_preset",
        "terminal_trim_weak_kmers",
        "scan_kmers",
        "min_run",
        "count_slack",
        "max_bases",
        "status",
        "quality_pass",
        "resource_pass",
        "eval_path_full_recall_delta",
        "eval_full_interval_or_truth_contained_recall_delta",
        "eval_kmer_precision_delta",
        "eval_uncontained_contigs_delta",
        "eval_path_chimeric_rate_delta",
        "seconds_vs_baseline",
        "rss_vs_baseline",
        "assembly_records_vs_baseline",
        "assembly_bases_vs_baseline",
        "report_component_path_terminal_trimmed_paths",
        "report_component_path_terminal_trimmed_bases",
        "eval_full_interval_or_truth_contained_recall",
        "eval_kmer_precision",
        "eval_uncontained_contigs",
        "eval_path_chimeric_rate",
    ]
    path.write_text(
        "\t".join(fields)
        + "\n"
        + "\n".join("\t".join(item.get(field, "") for field in fields) for item in rows)
        + "\n"
    )


def row(
    variant: str,
    enabled: str,
    scan: str,
    min_run: str,
    slack: str,
    max_bases: str,
    *,
    preset: str = "",
    seconds_ratio: float = 1.0,
    rss_ratio: float = 1.0,
    base_ratio: float = 1.0,
    trimmed_bases: int = 0,
    full_recall_delta: float = 0.0,
) -> dict[str, str]:
    return {
        "variant": variant,
        "terminal_trim_preset": preset,
        "terminal_trim_weak_kmers": enabled,
        "scan_kmers": scan,
        "min_run": min_run,
        "count_slack": slack,
        "max_bases": max_bases,
        "status": "ok",
        "quality_pass": "true",
        "resource_pass": "true",
        "eval_path_full_recall_delta": "0",
        "eval_full_interval_or_truth_contained_recall_delta": f"{full_recall_delta:.12g}",
        "eval_kmer_precision_delta": "0",
        "eval_uncontained_contigs_delta": "0",
        "eval_path_chimeric_rate_delta": "0",
        "seconds_vs_baseline": f"{seconds_ratio:.12g}",
        "rss_vs_baseline": f"{rss_ratio:.12g}",
        "assembly_records_vs_baseline": "1",
        "assembly_bases_vs_baseline": f"{base_ratio:.12g}",
        "report_component_path_terminal_trimmed_paths": "2" if trimmed_bases else "0",
        "report_component_path_terminal_trimmed_bases": str(trimmed_bases),
        "eval_full_interval_or_truth_contained_recall": "0.9",
        "eval_kmer_precision": "1.0",
        "eval_uncontained_contigs": "0",
        "eval_path_chimeric_rate": "0",
    }


if __name__ == "__main__":
    unittest.main()
