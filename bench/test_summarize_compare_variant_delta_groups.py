#!/usr/bin/env python3
"""Tests for summarize_compare_variant_delta_groups.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_compare_variant_delta_groups.py")


class SummarizeCompareVariantDeltaGroupsTest(unittest.TestCase):
    def test_groups_report_activity_and_eval_delta_requirements(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("arabidopsis", "1", "base", "0.80", "4", "0"),
                    row("arabidopsis", "1", "guarded", "0.80", "2", "2"),
                    row("yeast", "1", "base", "0.70", "3", "0"),
                    row("yeast", "1", "guarded", "0.70", "4", "1"),
                ],
            )

            out = root / "delta_groups.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--baseline-variant",
                    "base",
                    "--candidate-variant",
                    "guarded",
                    "--filter",
                    "tool=mintx",
                    "--group-by",
                    "species",
                    "--pair-key",
                    "species",
                    "--pair-key",
                    "seed",
                    "--pair-key",
                    "tool",
                    "--require-report-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-eval-sum-delta",
                    "uncontained_contigs<=-1",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            by_key = {(item["group"], item["row_type"]): item for item in rows}
            arabidopsis_eval = by_key[("species=arabidopsis", "eval_sum_delta")]
            self.assertEqual(arabidopsis_eval["passes_requirement"], "true")
            self.assertEqual(arabidopsis_eval["base_sum"], "4")
            self.assertEqual(arabidopsis_eval["candidate_sum"], "2")
            self.assertEqual(arabidopsis_eval["delta_sum"], "-2")
            self.assertEqual(
                arabidopsis_eval["summary_filters"],
                "--variant-delta-summary-filter species=arabidopsis",
            )

            arabidopsis_report = by_key[("species=arabidopsis", "report_sum")]
            self.assertEqual(arabidopsis_report["passes_requirement"], "true")
            self.assertEqual(arabidopsis_report["candidate_sum"], "2")
            self.assertEqual(arabidopsis_report["candidate_nonzero_rows"], "1")

            yeast_eval = by_key[("species=yeast", "eval_sum_delta")]
            self.assertEqual(yeast_eval["passes_requirement"], "false")
            self.assertEqual(yeast_eval["delta_sum"], "1")
            yeast_report = by_key[("species=yeast", "report_sum")]
            self.assertEqual(yeast_report["passes_requirement"], "true")

            passing = root / "passing.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--baseline-variant",
                    "base",
                    "--candidate-variant",
                    "guarded",
                    "--filter",
                    "tool=mintx",
                    "--group-by",
                    "species",
                    "--pair-key",
                    "species",
                    "--pair-key",
                    "seed",
                    "--pair-key",
                    "tool",
                    "--require-report-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-eval-sum-delta",
                    "uncontained_contigs<=-1",
                    "--passing-only",
                    "--require-passing-group",
                    "--out",
                    str(passing),
                ],
                check=True,
            )
            passing_rows = read_tsv(passing)
            self.assertEqual({item["group"] for item in passing_rows}, {"species=arabidopsis"})

    def test_require_passing_group_fails_when_no_group_satisfies_all_requirements(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("arabidopsis", "1", "base", "0.80", "4", "0"),
                    row("arabidopsis", "1", "guarded", "0.79", "5", "2"),
                ],
            )
            out = root / "failed.tsv"
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--baseline-variant",
                    "base",
                    "--candidate-variant",
                    "guarded",
                    "--group-by",
                    "species",
                    "--pair-key",
                    "species",
                    "--pair-key",
                    "seed",
                    "--pair-key",
                    "tool",
                    "--require-report-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-eval-sum-delta",
                    "uncontained_contigs<=-1",
                    "--require-passing-group",
                    "--out",
                    str(out),
                ],
                check=False,
            )
            self.assertEqual(result.returncode, 1)
            rows = read_tsv(out)
            self.assertIn("false", {row["passes_requirement"] for row in rows})


def row(
    species: str,
    seed: str,
    variant: str,
    recall: str,
    uncontained: str,
    pruned: str,
) -> dict[str, str]:
    return {
        "species": species,
        "seed": seed,
        "tool": "mintx",
        "compare_variant": variant,
        "eval_full_transcript_recall": recall,
        "eval_uncontained_contigs": uncontained,
        "report_component_path_exact_delete_pruned_paths": pruned,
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
