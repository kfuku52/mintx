#!/usr/bin/env python3
"""Tests for summarize_cycle_performance.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_cycle_performance.py")


class SummarizeCyclePerformanceTest(unittest.TestCase):
    def test_compares_current_against_previous_and_baseline_cycle_snapshots(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            prev = root / "previous.tsv"
            current = root / "current.tsv"
            write_tsv(
                baseline,
                [
                    row("mintx", "0.37", "0.67", "0.15", "14000000"),
                    row("rnaspades", "0.53", "0.57", "1.8", "90000000"),
                ],
            )
            write_tsv(prev, [row("mintx", "0.40", "0.67", "0.45", "45000000")])
            write_tsv(current, [row("mintx", "0.42", "0.69", "0.44", "44000000")])

            out = root / "cycle.tsv"
            md = root / "cycle.md"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--snapshot",
                    f"Cycle 35={baseline}",
                    "--snapshot",
                    f"Cycle 44={prev}",
                    "--snapshot",
                    f"Cycle 45={current}",
                    "--out",
                    str(out),
                    "--markdown-out",
                    str(md),
                    "--tool-label",
                    "mintx",
                    "--metric",
                    "eval_full_interval_or_truth_contained_recall",
                    "--metric",
                    "eval_mean_transcript_coverage",
                    "--metric",
                    "seconds",
                    "--metric",
                    "peak_rss_bytes",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            row_out = rows[0]
            self.assertEqual(row_out["current_eval_full_interval_or_truth_contained_recall"], "0.42")
            self.assertEqual(
                row_out["delta_vs_previous_eval_full_interval_or_truth_contained_recall"],
                "0.02",
            )
            self.assertEqual(
                row_out["delta_vs_baseline_cycle_eval_full_interval_or_truth_contained_recall"],
                "0.05",
            )
            self.assertEqual(row_out["ratio_vs_previous_seconds"], "0.977777777778")
            markdown = md.read_text()
            self.assertIn(
                "| tool | metric | Cycle 35 | Cycle 44 | Cycle 45 | delta vs Cycle 44 | delta vs Cycle 35 |",
                markdown,
            )
            self.assertIn("42.0%", markdown)
            self.assertIn("-0.01s", markdown)

    def test_reads_leaderboard_mean_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            current = root / "current.tsv"
            write_tsv(
                baseline,
                [
                    {
                        "tool_label": "mintx_readext",
                        "tool": "mintx_readext",
                        "mean_eval_full_interval_or_truth_contained_recall": "0.40",
                        "mean_seconds": "1.2",
                    }
                ],
            )
            write_tsv(
                current,
                [
                    {
                        "tool_label": "mintx_readext",
                        "tool": "mintx_readext",
                        "mean_eval_full_interval_or_truth_contained_recall": "0.41",
                        "mean_seconds": "1.1",
                    }
                ],
            )
            out = root / "cycle.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--snapshot",
                    f"Cycle 35={baseline}",
                    "--snapshot",
                    f"Cycle 45={current}",
                    "--out",
                    str(out),
                    "--metric",
                    "eval_full_interval_or_truth_contained_recall",
                    "--metric",
                    "seconds",
                ],
                check=True,
            )

            row_out = read_tsv(out)[0]
            self.assertEqual(row_out["previous_groups"], "1")
            self.assertEqual(row_out["previous_eval_full_interval_or_truth_contained_recall"], "0.4")
            self.assertEqual(row_out["current_seconds"], "1.1")
            self.assertEqual(row_out["baseline_cycle_label"], "Cycle 35")


def row(
    tool: str,
    recall: str,
    coverage: str,
    seconds: str,
    rss: str,
) -> dict[str, str]:
    return {
        "tool": tool,
        "eval_full_interval_or_truth_contained_recall": recall,
        "eval_mean_transcript_coverage": coverage,
        "seconds": seconds,
        "peak_rss_bytes": rss,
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
