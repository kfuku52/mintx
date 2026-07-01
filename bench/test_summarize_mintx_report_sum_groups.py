#!/usr/bin/env python3
"""Tests for summarize_mintx_report_sum_groups.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_mintx_report_sum_groups.py")


class SummarizeMintxReportSumGroupsTest(unittest.TestCase):
    def test_groups_report_sums_and_filter_hints(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("arabidopsis", "degraded", "base", "0"),
                    row("arabidopsis", "degraded", "guarded", "2"),
                    row("arabidopsis", "fresh", "guarded", "0"),
                    row("yeast", "degraded", "guarded", "1"),
                    row("yeast", "degraded", "other", "9"),
                ],
            )

            out = root / "report_groups.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--filter",
                    "tool=mintx",
                    "--filter",
                    "compare_variant=guarded",
                    "--group-by",
                    "scenario",
                    "--group-by",
                    "species",
                    "--metric",
                    "component_path_exact_delete_pruned_paths",
                    "--min-sum",
                    "1",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(
                [item["group"] for item in rows],
                [
                    "scenario=degraded,species=arabidopsis",
                    "scenario=degraded,species=yeast",
                    "scenario=fresh,species=arabidopsis",
                ],
            )
            first = rows[0]
            self.assertEqual(
                first["metric_column"],
                "report_component_path_exact_delete_pruned_paths",
            )
            self.assertEqual(first["min_sum"], "1")
            self.assertEqual(first["passes_min_sum"], "true")
            self.assertEqual(first["rows"], "1")
            self.assertEqual(first["numeric_rows"], "1")
            self.assertEqual(first["nonzero_rows"], "1")
            self.assertEqual(first["sum"], "2")
            self.assertEqual(
                first["summary_filters"],
                "--variant-delta-summary-filter scenario=degraded "
                "--variant-delta-summary-filter species=arabidopsis",
            )
            self.assertEqual(rows[2]["passes_min_sum"], "false")

    def test_passing_only_and_prefixed_metric(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("arabidopsis", "degraded", "guarded", "0"),
                    row("yeast", "degraded", "guarded", "3"),
                ],
            )

            out = root / "passing.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--filter",
                    "compare_variant=guarded",
                    "--group-by",
                    "species",
                    "--metric",
                    "report_component_path_exact_delete_pruned_paths",
                    "--min-sum",
                    "1",
                    "--passing-only",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["group"], "species=yeast")
            self.assertEqual(rows[0]["sum"], "3")

    def test_passing_only_requires_all_metrics_for_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    {
                        **row("arabidopsis", "degraded", "guarded", "2"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "0",
                    },
                    {
                        **row("yeast", "degraded", "guarded", "2"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "3",
                    },
                ],
            )

            out = root / "passing_requirements.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--filter",
                    "compare_variant=guarded",
                    "--group-by",
                    "species",
                    "--require-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-sum",
                    "component_path_exact_delete_prune_tier_protected_paths>=1",
                    "--passing-only",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(
                {(item["group"], item["metric"]) for item in rows},
                {
                    ("species=yeast", "component_path_exact_delete_pruned_paths"),
                    (
                        "species=yeast",
                        "component_path_exact_delete_prune_tier_protected_paths",
                    ),
                },
            )

    def test_require_sum_accepts_multiple_metrics(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    {
                        **row("arabidopsis", "degraded", "guarded", "2"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "1",
                    },
                    {
                        **row("yeast", "degraded", "guarded", "0"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "4",
                    },
                ],
            )

            out = root / "requirements.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--filter",
                    "compare_variant=guarded",
                    "--group-by",
                    "species",
                    "--require-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-sum",
                    "component_path_exact_delete_prune_tier_protected_paths>=2",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {(item["group"], item["metric"]): item for item in read_tsv(out)}
            pruned = rows[("species=arabidopsis", "component_path_exact_delete_pruned_paths")]
            self.assertEqual(pruned["passes_min_sum"], "true")
            self.assertEqual(pruned["min_sum"], "1")
            tier = rows[
                (
                    "species=arabidopsis",
                    "component_path_exact_delete_prune_tier_protected_paths",
                )
            ]
            self.assertEqual(tier["passes_min_sum"], "false")
            self.assertEqual(tier["sum"], "1")

    def test_require_passing_group_checks_all_metrics_per_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    {
                        **row("arabidopsis", "degraded", "guarded", "2"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "3",
                    },
                    {
                        **row("yeast", "degraded", "guarded", "2"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "0",
                    },
                ],
            )

            out = root / "passing_group.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--filter",
                    "compare_variant=guarded",
                    "--group-by",
                    "species",
                    "--require-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-sum",
                    "component_path_exact_delete_prune_tier_protected_paths>=1",
                    "--require-passing-group",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 4)
            self.assertEqual(rows[0]["group"], "species=arabidopsis")

    def test_require_passing_group_fails_when_no_group_passes_every_metric(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    {
                        **row("arabidopsis", "degraded", "guarded", "2"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "0",
                    },
                    {
                        **row("yeast", "degraded", "guarded", "0"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "2",
                    },
                ],
            )

            out = root / "no_passing_group.tsv"
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--filter",
                    "compare_variant=guarded",
                    "--group-by",
                    "species",
                    "--require-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-sum",
                    "component_path_exact_delete_prune_tier_protected_paths>=1",
                    "--require-passing-group",
                    "--out",
                    str(out),
                ],
                check=False,
            )

            self.assertEqual(result.returncode, 1)
            rows = read_tsv(out)
            self.assertEqual(len(rows), 4)
            self.assertIn("false", {row["passes_min_sum"] for row in rows})


def row(species: str, scenario: str, variant: str, pruned: str) -> dict[str, str]:
    return {
        "species": species,
        "scenario": scenario,
        "seed": "1",
        "compare_variant": variant,
        "tool": "mintx",
        "status": "ok",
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
