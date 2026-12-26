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
    def assert_rejected(self, *args: str, error: str) -> None:
        result = subprocess.run(
            [sys.executable, str(SCRIPT), *args], capture_output=True, text=True
        )
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn(error, result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    def test_rejects_either_output_aliasing_any_snapshot_before_writing(self) -> None:
        for flag, other_flag in (("--out", "--markdown-out"), ("--markdown-out", "--out")):
            for kind in ("same", "symlink", "hardlink", "missing"):
                with self.subTest(flag=flag, kind=kind), tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    first = root / "first.tsv"
                    current = root / "current.tsv"
                    source = root / "unused.tsv"
                    other = root / "other"
                    first.write_bytes(b"tool\tseconds\nmintx\t3\n")
                    current.write_bytes(b"tool\tseconds\nmintx\t2\n")
                    original = b"tool\tseconds\nmintx\t1\n"
                    if kind != "missing":
                        source.write_bytes(original)
                    alias = alias_path(source, kind)
                    other.write_bytes(b"old report")

                    self.assert_rejected(
                        "--snapshot", f"first={first}",
                        "--snapshot", f"unused={source}",
                        "--snapshot", f"current={current}",
                        "--previous-label", "first",
                        flag, str(alias), other_flag, str(other),
                        error=f"{flag} {alias} conflicts with input file {source}",
                    )
                    self.assertEqual(other.read_bytes(), b"old report")
                    if kind == "missing":
                        self.assertFalse(source.exists())
                    else:
                        self.assertEqual(source.read_bytes(), original)

    def test_rejects_output_aliases_before_writing(self) -> None:
        for kind in ("same", "symlink", "hardlink", "missing", "dangling"):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                source = root / "snapshot.tsv"
                source.write_bytes(b"tool\tseconds\nmintx\t1\n")
                out = root / "report.tsv"
                if kind not in ("missing", "dangling"):
                    out.write_bytes(b"old report")
                md = alias_path(out, kind)

                self.assert_rejected(
                    "--snapshot", f"only={source}", "--out", str(out), "--markdown-out", str(md),
                    error=f"--markdown-out {md} conflicts with --out {out}",
                )
                if kind in ("missing", "dangling"):
                    self.assertFalse(out.exists())
                else:
                    self.assertEqual(out.read_bytes(), b"old report")

    def test_rejects_duplicate_snapshot_label(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first = root / "first.tsv"
            last = root / "last.tsv"
            first.write_bytes(b"tool\tseconds\nmintx\t1\n")
            last.write_bytes(b"tool\tseconds\nmintx\t2\n")
            out = root / "report.tsv"
            md = root / "report.md"
            self.assert_rejected(
                "--snapshot", f"Cycle 1={first}", "--snapshot", f"Cycle 1={last}",
                "--out", str(out), "--markdown-out", str(md),
                error="duplicate snapshot label: 'Cycle 1'",
            )
            self.assertFalse(out.exists())
            self.assertFalse(md.exists())

    def test_rejects_metrics_that_overwrite_cycle_fields_before_writing(self) -> None:
        for metric in ("groups", "label"):
            with self.subTest(metric=metric), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                source = root / "snapshot.tsv"
                source.write_text("tool\tseconds\tgroups\tlabel\nA\t1\t42\t99\n")
                out = root / "report.tsv"
                md = root / "report.md"
                out.write_bytes(b"old TSV")
                md.write_bytes(b"old Markdown")

                self.assert_rejected(
                    "--snapshot", f"only={source}", "--out", str(out), "--markdown-out", str(md),
                    "--metric", "seconds", "--metric", metric,
                    error=f"--metric {metric!r} conflicts with built-in fields: current_{metric}",
                )
                self.assertEqual(out.read_bytes(), b"old TSV")
                self.assertEqual(md.read_bytes(), b"old Markdown")

    def test_repeated_selections_keep_first_seen_order_and_case(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "snapshot.tsv"
            source.write_text("tool\tseconds\tSeconds\nA\t1\t10\na\t2\t20\n")
            out = root / "report.tsv"
            md = root / "report.md"
            subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--snapshot", f"only={source}", "--out", str(out), "--markdown-out", str(md),
                    "--metric", "seconds", "--metric", "Seconds", "--metric", "seconds",
                    "--tool-label", "a", "--tool-label", "A", "--tool-label", "a",
                ],
                check=True,
            )

            with out.open(newline="") as handle:
                header, *rows = csv.reader(handle, delimiter="\t")
            self.assertEqual(len(header), len(set(header)))
            self.assertLess(header.index("current_seconds"), header.index("current_Seconds"))
            self.assertEqual([row[0] for row in rows], ["a", "A"])
            self.assertEqual(
                md.read_text().splitlines()[2:],
                [
                    "| a | seconds | 2s |  | 2s |  | 0 |",
                    "| a | Seconds | 20 |  | 20 |  | 0 |",
                    "| A | seconds | 1s |  | 1s |  | 0 |",
                    "| A | Seconds | 10 |  | 10 |  | 0 |",
                ],
            )

    def test_help_describes_snapshot_and_selection_rules(self) -> None:
        help_text = subprocess.check_output([sys.executable, str(SCRIPT), "--help"], text=True)
        help_text = " ".join(help_text.lower().split()).replace("- ", "-")
        self.assertIn("labels must be unique", help_text)
        self.assertEqual(help_text.count("first-seen order"), 2)
        self.assertEqual(help_text.count("exact duplicates are ignored"), 2)
        self.assertIn("built-in fields", help_text)

    def test_distinct_labels_can_share_a_snapshot_and_use_ten_cycle_label(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first = root / "first.tsv"
            current = root / "current.tsv"
            first.write_bytes(b"tool\tseconds\nmintx\t1\n")
            current.write_bytes(b"tool\tseconds\nmintx\t2\n")
            out = root / "report.tsv"
            subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--snapshot", f"first={first}",
                    "--snapshot", f"baseline={first}",
                    "--snapshot", f"current={current}",
                    "--previous-label", "first",
                    "--ten-cycle-label", "baseline",
                    "--out", str(out),
                ],
                check=True,
            )
            result = read_tsv(out)[0]
            self.assertEqual(result["baseline_cycle_label"], "baseline")
            self.assertEqual(result["previous_label"], "first")
            self.assertEqual(result["current_label"], "current")
            self.assertEqual(result["delta_vs_baseline_cycle_seconds"], "1")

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


def alias_path(target: Path, kind: str) -> Path:
    if kind in ("same", "missing"):
        return target
    alias = target.with_suffix(".alias")
    if kind == "hardlink":
        alias.hardlink_to(target)
    else:
        alias.symlink_to(target)
    return alias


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
