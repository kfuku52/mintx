#!/usr/bin/env python3
"""Tests for summarize_mintx_run_deltas.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_mintx_run_deltas.py")


class SummarizeMintxRunDeltasTest(unittest.TestCase):
    def test_summarizes_per_seed_and_aggregate_deltas(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root / "base-31" / "memory", recall="0.8", uncontained="2", preset="none")
            write_run(
                root / "new-31" / "memory",
                recall="0.8",
                uncontained="1",
                preset="guarded-isolated",
                pruned="1",
            )
            write_run(root / "base-37" / "memory", recall="0.7", uncontained="4", preset="none")
            write_run(
                root / "new-37" / "memory",
                recall="0.75",
                uncontained="4",
                preset="guarded-isolated",
                pruned="0",
            )

            out = root / "summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seeds",
                    "31,37",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--eval-metric",
                    "uncontained_contigs",
                    "--report-metric",
                    "component_prune_exact_delete_preset",
                    "--report-metric",
                    "component_path_exact_delete_pruned_paths",
                    "--require-eval-nonnegative",
                    "full_transcript_recall",
                    "--require-eval-nonincreasing",
                    "uncontained_contigs",
                    "--require-new-report",
                    "component_prune_exact_delete_preset=guarded-isolated",
                    "--out",
                    str(out),
                ],
                check=True,
                stdout=subprocess.PIPE,
            )

            rows = read_tsv(out)
            by_key = {(row["row_type"], row["seed"], row["source"], row["metric"]): row for row in rows}
            seed31_uncontained = by_key[("seed_metric", "31", "eval", "uncontained_contigs")]
            self.assertEqual(seed31_uncontained["delta"], "-1")

            mean_recall = by_key[("aggregate_mean", "", "eval", "full_transcript_recall")]
            self.assertEqual(mean_recall["base"], "0.75")
            self.assertEqual(mean_recall["new"], "0.775")
            self.assertEqual(mean_recall["delta"], "0.025")

            sum_pruned = by_key[
                ("aggregate_sum", "", "report", "component_path_exact_delete_pruned_paths")
            ]
            self.assertEqual(sum_pruned["base"], "0")
            self.assertEqual(sum_pruned["new"], "1")
            self.assertEqual(sum_pruned["delta"], "1")

            requirements = [
                row for row in rows if row["row_type"] == "new_report_requirement"
            ]
            self.assertEqual([row["status"] for row in requirements], ["ok", "ok"])

    def test_fails_on_quality_regression_or_missing_required_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root / "base-31" / "memory", recall="0.8", uncontained="2", preset="none")
            write_run(root / "new-31" / "memory", recall="0.79", uncontained="3", preset="none")

            out = root / "summary.tsv"
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "31",
                    "--eval-metric",
                    "full_transcript_recall",
                    "--eval-metric",
                    "uncontained_contigs",
                    "--require-eval-nonnegative",
                    "full_transcript_recall",
                    "--require-eval-nonincreasing",
                    "uncontained_contigs",
                    "--require-new-report",
                    "component_prune_exact_delete_preset=guarded-isolated",
                    "--out",
                    str(out),
                ],
                check=False,
                stdout=subprocess.PIPE,
            )
            self.assertEqual(result.returncode, 1)
            rows = read_tsv(out)
            requirement = next(row for row in rows if row["row_type"] == "new_report_requirement")
            self.assertEqual(requirement["status"], "failed")


def write_run(
    run_dir: Path,
    *,
    recall: str,
    uncontained: str,
    preset: str,
    pruned: str = "0",
) -> None:
    run_dir.mkdir(parents=True)
    write_metric_tsv(
        run_dir / "mintx.eval.tsv",
        [
            {"metric": "full_transcript_recall", "value": recall},
            {"metric": "uncontained_contigs", "value": uncontained},
        ],
    )
    write_metric_tsv(
        run_dir / "mintx.report.tsv",
        [
            {"metric": "component_prune_exact_delete_preset", "value": preset},
            {"metric": "component_path_exact_delete_pruned_paths", "value": pruned},
        ],
    )


def write_metric_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=["metric", "value"])
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
