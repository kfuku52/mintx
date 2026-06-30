#!/usr/bin/env python3
"""Tests for summarize_mintx_multimin_subsets.py."""

from __future__ import annotations

import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_mintx_multimin_subsets.py")


def load_module():
    spec = importlib.util.spec_from_file_location("summarize_mintx_multimin_subsets", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class SummarizeMintxMultiminSubsetsTest(unittest.TestCase):
    def test_aggregate_marks_threshold_passes_and_failures(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            a = root / "a.tsv"
            b = root / "b.tsv"
            write_subset_summary(
                a,
                [
                    row("3,4,5,6", "0", "1.0", "1.0", "1.0", "0"),
                    row("4,5,6", "-0.02", "0.9", "0.8", "1.0", "0"),
                    row("3,4,6", "0", "0.95", "0.95", "1.0", "0"),
                ],
            )
            write_subset_summary(
                b,
                [
                    row("3,4,5,6", "0", "1.0", "1.0", "1.0", "0"),
                    row("4,5,6", "-0.02", "0.8", "0.7", "1.0", "0"),
                    row("3,4,6", "-0.05", "0.9", "0.9", "1.0", "0"),
                ],
            )

            rows = module.aggregate(
                [("a", a), ("b", b)],
                max_recall_loss=0.03,
                max_precision_loss=0.0,
                max_uncontained_delta=0.0,
            )

        by_subset = {row["subset"]: row for row in rows}
        self.assertEqual(rows[0]["subset"], "4,5,6")
        self.assertEqual(by_subset["4,5,6"]["passes_thresholds"], "true")
        self.assertEqual(by_subset["4,5,6"]["selection_rank"], "1")
        self.assertEqual(by_subset["4,5,6"]["recommended"], "true")
        self.assertEqual(by_subset["4,5,6"]["selection_status"], "recommended")
        self.assertEqual(by_subset["4,5,6"]["min_full_recall_delta"], "-0.02")
        self.assertEqual(by_subset["4,5,6"]["mean_seconds_vs_full"], "0.85")
        self.assertEqual(by_subset["3,4,6"]["passes_thresholds"], "false")
        self.assertEqual(by_subset["3,4,6"]["selection_status"], "rejected")
        self.assertIn("full_recall_loss", by_subset["3,4,6"]["selection_reason"])
        self.assertEqual(by_subset["3,4,6"]["min_full_recall_delta"], "-0.05")
        self.assertEqual(by_subset["3,4,5,6"]["selection_rank"], "")
        self.assertEqual(by_subset["3,4,5,6"]["recommended"], "false")
        self.assertEqual(by_subset["3,4,5,6"]["selection_status"], "full_reference")

    def test_strict_aggregate_can_have_no_low_resource_recommendation(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "seed.tsv"
            write_subset_summary(
                path,
                [
                    row("3,4,5,6", "0", "1.0", "1.0", "1.0", "0"),
                    row("4,5,6", "-0.02", "0.9", "0.8", "1.0", "0"),
                ],
            )

            rows = module.aggregate(
                [("seed", path)],
                max_recall_loss=0.0,
                max_precision_loss=0.0,
                max_uncontained_delta=0.0,
            )

        by_subset = {row["subset"]: row for row in rows}
        self.assertEqual(by_subset["3,4,5,6"]["selection_status"], "full_reference")
        self.assertEqual(by_subset["4,5,6"]["selection_status"], "rejected")
        self.assertFalse(any(row["recommended"] == "true" for row in rows))

    def test_write_tsv_includes_expected_fields(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "summary.tsv"
            module.write_tsv(
                out,
                [
                    {
                        "subset": "4,5,6",
                        "runs": "2",
                        "ok_runs": "2",
                        "failed_runs": "0",
                        "passes_thresholds": "true",
                    }
                ],
            )
            with out.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))

        self.assertEqual(rows[0]["subset"], "4,5,6")
        self.assertEqual(rows[0]["passes_thresholds"], "true")
        self.assertEqual(rows[0]["recommended"], "")


def row(
    subset: str,
    recall_delta: str,
    seconds_ratio: str,
    rss_ratio: str,
    precision: str,
    uncontained: str,
) -> dict[str, str]:
    return {
        "subset": subset,
        "subset_size": str(len(subset.split(","))),
        "status": "ok",
        "full_recall_delta": recall_delta,
        "kmer_precision_delta": "0",
        "uncontained_delta": uncontained,
        "seconds_vs_full": seconds_ratio,
        "rss_vs_full": rss_ratio,
        "output_records_vs_full": "1.0",
        "output_bases_vs_full": "1.0",
        "eval_full_interval_or_truth_contained_recall": "0.9",
        "eval_kmer_precision": precision,
        "eval_uncontained_contigs": uncontained,
    }


def write_subset_summary(path: Path, rows: list[dict[str, str]]) -> None:
    fields = list(rows[0].keys())
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    unittest.main()
