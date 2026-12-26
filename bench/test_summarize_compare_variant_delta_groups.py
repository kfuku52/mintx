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
    def test_passing_flags_distinguish_groups_with_the_same_display_name(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "summary.tsv"
            out = Path(tmp) / "out.tsv"
            write_tsv(
                summary,
                [
                    {
                        "a": a,
                        "b": b,
                        "seed": "1",
                        "compare_variant": variant,
                        "eval_loss": loss,
                        "report_count": "1",
                    }
                    for a, b, variant, loss in [
                        ("X,b=Y", "Z", "base", "2"),
                        ("X,b=Y", "Z", "guarded", "1"),
                        ("X", "Y,b=Z", "base", "2"),
                        ("X", "Y,b=Z", "guarded", "3"),
                    ]
                ],
            )
            options = [
                "--group-by", "a",
                "--group-by", "b",
                "--require-eval-sum-delta", "loss<=0",
                "--require-report-sum", "count>=1",
                "--require-passing-group",
            ]
            passing = "--variant-delta-summary-filter a=X,b=Y --variant-delta-summary-filter b=Z"
            failing = "--variant-delta-summary-filter a=X --variant-delta-summary-filter b=Y,b=Z"
            ranked = [
                ("eval", passing),
                ("report", failing),
                ("report", passing),
                ("eval", failing),
            ]
            for passing_only in (False, True):
                with self.subTest(passing_only=passing_only):
                    flags = ["--passing-only"] if passing_only else []
                    result = run_summary(summary, out, *options, *flags)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    rows = read_tsv(out)
                    self.assertEqual({item["group"] for item in rows}, {"a=X,b=Y,b=Z"})
                    self.assertEqual(
                        [(item["source"], item["summary_filters"]) for item in rows],
                        [("eval", passing), ("report", passing)] if passing_only else ranked,
                    )

    def test_duplicate_pair_diagnostic_follows_sorted_group_order(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "summary.tsv"
            out = Path(tmp) / "out.tsv"
            write_tsv(
                summary,
                [
                    row("yeast", "2", "base", "0", "0", "0"),
                    row("yeast", "2", "base", "0", "0", "0"),
                    row("arabidopsis", "1", "guarded", "0", "0", "0"),
                    row("arabidopsis", "1", "guarded", "0", "0", "0"),
                ],
            )
            result = run_summary(
                summary, out,
                "--group-by", "species",
                "--pair-key", "tool",
                "--require-eval-sum-delta", "uncontained_contigs<=0",
                "--passing-only",
            )
            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stderr, "duplicate pair key: seed=1,tool=mintx\n")
            self.assertFalse(out.exists())

    def test_nonfinite_aggregates_fail_requirements(self) -> None:
        cases = [
            ("report-sum", "value>=1", ["0", "0"], ["1e308", "1e308"], "candidate_sum"),
            ("summary-sum-delta", "value<=0", ["1e308", "1e308"], ["0", "0"], "base_sum"),
            ("eval-sum-delta", "value>=0", ["0", "0"], ["1e308", "1e308"], "candidate_sum"),
            ("eval-sum-delta", "value>=0", ["-1e308"], ["1e308"], "delta_sum"),
            ("summary-sum-delta", "value<=0", ["1e308"], ["-1e308"], "delta_sum"),
            ("eval-sum-delta", "value>=0", ["-1e308", "1e308"], ["1e308", "-1e308"], "delta_mean"),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "summary.tsv"
            out = Path(tmp) / "out.tsv"
            for gate, requirement, base, candidate, field in cases:
                with self.subTest(gate=gate, field=field):
                    write_tsv(
                        summary,
                        [
                            {"seed": str(seed), "compare_variant": variant, "value": value}
                            for variant, values in [("base", base), ("guarded", candidate)]
                            for seed, value in enumerate(values)
                        ],
                    )
                    result = run_summary(
                        summary, out, f"--require-{gate}", requirement, "--require-passing-group"
                    )
                    self.assertEqual(result.returncode, 1, result.stderr)
                    self.assertEqual(result.stderr, "")
                    (item,) = read_tsv(out)
                    self.assertEqual(item["numeric_rows"], str(len(base)))
                    self.assertEqual(item[field], "")
                    self.assertEqual(item["passes_requirement"], "false")

    def test_groups_report_activity_and_eval_delta_requirements(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("arabidopsis", "1", "base", "0.80", "4", "0", "3"),
                    row("arabidopsis", "1", "guarded", "0.80", "2", "2", "1"),
                    row("yeast", "1", "base", "0.70", "3", "0", "2"),
                    row("yeast", "1", "guarded", "0.70", "4", "1", "2"),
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
                    "--require-summary-sum-delta",
                    "recall_failure_completion_extend_transcripts<=-1",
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
                arabidopsis_eval["required_eval_sum_delta"],
                "uncontained_contigs<=-1",
            )
            self.assertEqual(
                arabidopsis_eval["summary_filters"],
                "--variant-delta-summary-filter species=arabidopsis",
            )

            arabidopsis_report = by_key[("species=arabidopsis", "report_sum")]
            self.assertEqual(arabidopsis_report["passes_requirement"], "true")
            self.assertEqual(arabidopsis_report["candidate_sum"], "2")
            self.assertEqual(arabidopsis_report["candidate_nonzero_rows"], "1")
            self.assertEqual(
                arabidopsis_report["required_report_sum"],
                "component_path_exact_delete_pruned_paths>=1",
            )

            yeast_eval = by_key[("species=yeast", "eval_sum_delta")]
            self.assertEqual(yeast_eval["passes_requirement"], "false")
            self.assertEqual(yeast_eval["delta_sum"], "1")
            yeast_report = by_key[("species=yeast", "report_sum")]
            self.assertEqual(yeast_report["passes_requirement"], "true")

            arabidopsis_summary = by_key[("species=arabidopsis", "summary_sum_delta")]
            self.assertEqual(arabidopsis_summary["source"], "summary")
            self.assertEqual(
                arabidopsis_summary["metric"],
                "recall_failure_completion_extend_transcripts",
            )
            self.assertEqual(arabidopsis_summary["base_sum"], "3")
            self.assertEqual(arabidopsis_summary["candidate_sum"], "1")
            self.assertEqual(arabidopsis_summary["delta_sum"], "-2")
            self.assertEqual(
                arabidopsis_summary["candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                arabidopsis_summary["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(arabidopsis_summary["passes_requirement"], "true")

            yeast_summary = by_key[("species=yeast", "summary_sum_delta")]
            self.assertEqual(yeast_summary["delta_sum"], "0")
            self.assertEqual(yeast_summary["passes_requirement"], "false")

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
                    "--require-summary-sum-delta",
                    "recall_failure_completion_extend_transcripts<=-1",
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

    def test_summary_delta_requirement_can_be_used_without_eval_or_report_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("arabidopsis", "1", "base", "0.80", "4", "0", "3"),
                    row("arabidopsis", "1", "guarded", "0.80", "2", "2", "1"),
                    row("yeast", "1", "base", "0.70", "3", "0", "2"),
                    row("yeast", "1", "guarded", "0.70", "4", "1", "2"),
                ],
            )

            out = root / "summary_only.tsv"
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
                    "--group-by",
                    "species",
                    "--pair-key",
                    "species",
                    "--pair-key",
                    "seed",
                    "--pair-key",
                    "tool",
                    "--require-summary-sum-delta",
                    "recall_failure_completion_extend_transcripts<=-1",
                    "--passing-only",
                    "--require-passing-group",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual({item["row_type"] for item in rows}, {"summary_sum_delta"})
            self.assertEqual({item["group"] for item in rows}, {"species=arabidopsis"})


def run_summary(summary: Path, out: Path, *options: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--summary", str(summary),
            "--baseline-variant", "base",
            "--candidate-variant", "guarded",
            "--pair-key", "seed",
            "--out", str(out),
            *options,
        ],
        capture_output=True,
        text=True,
    )


def row(
    species: str,
    seed: str,
    variant: str,
    recall: str,
    uncontained: str,
    pruned: str,
    extend_backlog: str = "0",
) -> dict[str, str]:
    return {
        "species": species,
        "seed": seed,
        "tool": "mintx",
        "compare_variant": variant,
        "eval_full_transcript_recall": recall,
        "eval_uncontained_contigs": uncontained,
        "report_component_path_exact_delete_pruned_paths": pruned,
        "recall_failure_completion_extend_transcripts": extend_backlog,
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
