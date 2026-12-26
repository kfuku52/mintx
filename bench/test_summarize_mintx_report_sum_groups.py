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
    def summarize_counts(
        self, rows: list[dict[str, str]], *args: str, expected_exit: int = 0
    ) -> list[dict[str, str]]:
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "summary.tsv"
            out = Path(tmp) / "groups.tsv"
            write_tsv(summary, rows)
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--metric",
                    "count",
                    *args,
                    "--out",
                    str(out),
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, expected_exit, result.stderr)
            self.assertEqual(result.stdout, f"{out}\n")
            self.assertEqual(result.stderr, "")
            return read_tsv(out)

    def test_count_gate_requires_numeric_rows_and_a_finite_sum(self) -> None:
        for values, numeric, nonzero, total, passes in (
            (["2", "3"], "2", "2", "5", True),
            (["0"], "1", "0", "0", True),
            ([""], "0", "0", "0", False),
            (["bad"], "0", "0", "0", False),
            (["NaN"], "0", "0", "0", False),
            (["1e308", "1e308"], "2", "2", "inf", False),
            (["2", "", "bad", "NaN", "inf", "0"], "2", "1", "2", True),
        ):
            with self.subTest(values=values):
                [group] = self.summarize_counts(
                    [{"report_count": value} for value in values],
                    "--require-passing-group",
                    expected_exit=0 if passes else 1,
                )
                self.assertEqual(group["passes_min_sum"], "true" if passes else "false")
                self.assertEqual(group["rows"], str(len(values)))
                self.assertEqual(group["numeric_rows"], numeric)
                self.assertEqual(group["nonzero_rows"], nonzero)
                self.assertEqual(group["sum"], total)

    def test_filtered_groups_need_valid_sums_for_every_metric(self) -> None:
        rows = [
            {"batch": "missing", "report_count": "2", "report_extra": ""},
            {"batch": "overflow", "report_count": "1", "report_extra": "1e308"},
            {"batch": "overflow", "report_count": "1", "report_extra": "1e308"},
            {"batch": "zero", "report_count": "0", "report_extra": "0"},
        ]
        args = ("--group-by", "batch", "--require-sum", "extra>=-1")
        passing = self.summarize_counts(rows, *args, "--passing-only", "--require-passing-group")
        self.assertEqual(
            [(item["group"], item["metric"]) for item in passing],
            [("batch=zero", "count"), ("batch=zero", "extra")],
        )

        for flags, expected_exit in (((), 0), (("--require-passing-group",), 1)):
            with self.subTest(flags=flags):
                report = self.summarize_counts(
                    rows, *args, "--filter", "batch=missing", *flags, expected_exit=expected_exit
                )
                self.assertEqual(
                    {item["metric"]: item["passes_min_sum"] for item in report},
                    {"count": "true", "extra": "false"},
                )

    def test_out_cannot_overwrite_any_summary_even_when_gate_fails(self) -> None:
        for kind in ("same", "symlink", "hardlink"):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                other = root / "other.tsv"
                summary = root / "summary.tsv"
                other.write_bytes(b"report_count\n0\n")
                summary.write_bytes(b"report_count\n1\n")
                out = root / "out.tsv"
                if kind == "same":
                    out = summary
                elif kind == "symlink":
                    out.symlink_to(summary)
                else:
                    out.hardlink_to(summary)
                original = out.lstat()

                result = run_count_gate(out, other, summary)

                self.assertEqual(summary.read_bytes(), b"report_count\n1\n")
                self.assertEqual(other.read_bytes(), b"report_count\n0\n")
                self.assertEqual(out.lstat().st_ino, original.st_ino)
                self.assertTrue(out.samefile(summary))
                self.assertEqual(out.is_symlink(), kind == "symlink")
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertEqual(
                    result.stderr.strip(), f"--out {out} conflicts with input file {summary}"
                )

    def test_repeated_summary_cannot_satisfy_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            summary.write_bytes(b"report_count\n1\n")
            symlink = root / "symlink.tsv"
            hardlink = root / "hardlink.tsv"
            symlink.symlink_to(summary)
            hardlink.hardlink_to(summary)

            spellings = (summary, symlink, hardlink, f"{root}/./summary.tsv")
            for index, first in enumerate(spellings):
                with self.subTest(first=first):
                    out = root / f"groups-{index}.tsv"
                    result = run_count_gate(out, first, summary)

                    self.assertEqual(result.returncode, 1, result.stderr)
                    self.assertEqual(result.stdout, f"{out}\n")
                    self.assertEqual(result.stderr, "")
                    [group] = read_tsv(out)
                    self.assertEqual(group["sum"], "1")
                    self.assertEqual(group["rows"], "1")
                    self.assertEqual(group["numeric_rows"], "1")
                    self.assertEqual(group["nonzero_rows"], "1")
                    self.assertEqual(group["passes_min_sum"], "false")
                    self.assertEqual(group["source_paths"], str(first))

    def test_identical_files_and_repeated_rows_are_additive(self) -> None:
        for data, expected in ((b"report_count\n1\n", "2"), (b"report_count\n1\n1\n", "4")):
            with self.subTest(expected=expected), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                first = root / "a.tsv"
                second = root / "b.tsv"
                first.write_bytes(data)
                second.write_bytes(data)
                out = root / "groups.tsv"

                result = run_count_gate(out, second, first)

                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout, f"{out}\n")
                self.assertEqual(result.stderr, "")
                [group] = read_tsv(out)
                self.assertEqual(group["sum"], expected)
                self.assertEqual(group["rows"], expected)
                self.assertEqual(group["passes_min_sum"], "true")
                self.assertEqual(group["source_paths"], f"{first},{second}")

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


def run_count_gate(out: Path, *summaries: Path | str) -> subprocess.CompletedProcess[str]:
    command = [sys.executable, str(SCRIPT)]
    for summary in summaries:
        command.extend(["--summary", str(summary)])
    return subprocess.run(
        [*command, "--require-sum", "count>=2", "--require-passing-group", "--out", str(out)],
        capture_output=True,
        text=True,
    )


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
