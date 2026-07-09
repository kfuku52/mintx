#!/usr/bin/env python3
"""Tests for guard_partial_internal_bridge_deltas.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("guard_partial_internal_bridge_deltas.py")


class GuardPartialInternalBridgeDeltasTest(unittest.TestCase):
    def test_passes_when_scoped_transcripts_improve_without_regression(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            current = root / "current.tsv"
            applied = root / "applied.tsv"
            targets = root / "targets.tsv"
            baseline.write_text(
                "transcript\tgene_id\tstatus\tinterval_coverage\tkmer_coverage\t"
                "covered_bases\tuncovered_bases\tlargest_gap_bases\tcovered_intervals\n"
                "tx1\tgene1\tpartial\t0.50\t0.60\t50\t50\t10\t1-50\n"
                "tx2\tgene1\tpartial\t0.40\t0.50\t40\t60\t20\t1-40\n"
            )
            current.write_text(
                "transcript\tgene_id\tstatus\tinterval_coverage\tkmer_coverage\t"
                "covered_bases\tuncovered_bases\tlargest_gap_bases\tcovered_intervals\n"
                "tx1\tgene1\tpartial\t0.60\t0.70\t60\t40\t5\t1-60\n"
                "tx2\tgene1\tpartial\t0.40\t0.55\t40\t60\t20\t1-40\n"
            )
            applied.write_text(
                "status\tgene_id\ttranscripts\n"
                "applied\tgene1\ttx1;tx2\n"
            )
            targets.write_text(
                "transcript\tguard_roles\n"
                "tx1\tsafe;calibration\n"
                "tx2\tregression_review\n"
            )
            out = root / "delta.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--baseline-per-transcript",
                    str(baseline),
                    "--current-per-transcript",
                    str(current),
                    "--applied",
                    str(applied),
                    "--bridge-targets",
                    str(targets),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["transcript"], "tx1")
            self.assertEqual(rows[0]["guard_roles"], "calibration;safe")
            self.assertEqual(rows[0]["interval_coverage_delta"], "0.1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["guard_status"], "pass")
            self.assertEqual(summary_row["interval_improved_rows"], "1")
            self.assertEqual(summary_row["kmer_worsened_rows"], "0")
            self.assertEqual(summary_row["safe_rows"], "1")

    def test_fails_when_interval_worsens(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            current = root / "current.tsv"
            applied = root / "applied.tsv"
            baseline.write_text(
                "transcript\tgene_id\tstatus\tinterval_coverage\tkmer_coverage\t"
                "covered_bases\tuncovered_bases\tlargest_gap_bases\tcovered_intervals\n"
                "tx1\tgene1\tpartial\t0.50\t0.60\t50\t50\t10\t1-50\n"
            )
            current.write_text(
                "transcript\tgene_id\tstatus\tinterval_coverage\tkmer_coverage\t"
                "covered_bases\tuncovered_bases\tlargest_gap_bases\tcovered_intervals\n"
                "tx1\tgene1\tpartial\t0.49\t0.61\t49\t51\t11\t1-49\n"
            )
            applied.write_text(
                "status\tgene_id\ttranscripts\n"
                "applied\tgene1\ttx1\n"
            )
            out = root / "delta.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--baseline-per-transcript",
                    str(baseline),
                    "--current-per-transcript",
                    str(current),
                    "--applied",
                    str(applied),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--min-kmer-improved-rows",
                    "0",
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["guard_status"], "fail")
            self.assertEqual(summary_row["interval_worsened_rows"], "1")

    def test_can_require_full_gain(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            current = root / "current.tsv"
            applied = root / "applied.tsv"
            baseline.write_text(
                "transcript\tgene_id\tstatus\tinterval_coverage\tkmer_coverage\t"
                "covered_bases\tuncovered_bases\tlargest_gap_bases\tcovered_intervals\n"
                "tx1\tgene1\tpartial\t0.50\t0.60\t50\t50\t10\t1-50\n"
            )
            current.write_text(
                "transcript\tgene_id\tstatus\tinterval_coverage\tkmer_coverage\t"
                "covered_bases\tuncovered_bases\tlargest_gap_bases\tcovered_intervals\n"
                "tx1\tgene1\tpartial\t0.60\t0.70\t60\t40\t5\t1-60\n"
            )
            applied.write_text("status\tgene_id\ttranscripts\napplied\tgene1\ttx1\n")
            out = root / "delta.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--baseline-per-transcript",
                    str(baseline),
                    "--current-per-transcript",
                    str(current),
                    "--applied",
                    str(applied),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--min-full-gain-rows",
                    "1",
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["guard_status"], "fail")
            self.assertEqual(summary_row["full_gain_rows"], "0")
            self.assertEqual(summary_row["required_min_full_gain_rows"], "1")

    def test_fail_on_guard_fail_returns_nonzero(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            current = root / "current.tsv"
            applied = root / "applied.tsv"
            baseline.write_text(
                "transcript\tgene_id\tstatus\tinterval_coverage\tkmer_coverage\t"
                "covered_bases\tuncovered_bases\tlargest_gap_bases\tcovered_intervals\n"
                "tx1\tgene1\tpartial\t0.50\t0.60\t50\t50\t10\t1-50\n"
            )
            current.write_text(
                "transcript\tgene_id\tstatus\tinterval_coverage\tkmer_coverage\t"
                "covered_bases\tuncovered_bases\tlargest_gap_bases\tcovered_intervals\n"
                "tx1\tgene1\tpartial\t0.49\t0.61\t49\t51\t11\t1-49\n"
            )
            applied.write_text("status\tgene_id\ttranscripts\napplied\tgene1\ttx1\n")
            out = root / "delta.tsv"
            summary = root / "summary.tsv"

            proc = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--baseline-per-transcript",
                    str(baseline),
                    "--current-per-transcript",
                    str(current),
                    "--applied",
                    str(applied),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--min-kmer-improved-rows",
                    "0",
                    "--fail-on-guard-fail",
                ],
                check=False,
            )

            self.assertEqual(proc.returncode, 1)
            self.assertEqual(read_tsv(summary)[0]["guard_status"], "fail")

    def test_explicit_transcript_scopes_without_applied_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            current = root / "current.tsv"
            applied = root / "applied.tsv"
            baseline.write_text(
                "transcript\tgene_id\tstatus\tinterval_coverage\tkmer_coverage\t"
                "covered_bases\tuncovered_bases\tlargest_gap_bases\tcovered_intervals\n"
                "tx1\tgene1\tpartial\t0.50\t0.60\t50\t50\t10\t1-50\n"
                "tx2\tgene1\tpartial\t0.40\t0.50\t40\t60\t20\t1-40\n"
            )
            current.write_text(
                "transcript\tgene_id\tstatus\tinterval_coverage\tkmer_coverage\t"
                "covered_bases\tuncovered_bases\tlargest_gap_bases\tcovered_intervals\n"
                "tx1\tgene1\tpartial\t0.55\t0.65\t55\t45\t5\t1-55\n"
                "tx2\tgene1\tpartial\t0.40\t0.50\t40\t60\t20\t1-40\n"
            )
            applied.write_text("status\tgene_id\ttranscripts\n")
            out = root / "delta.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--baseline-per-transcript",
                    str(baseline),
                    "--current-per-transcript",
                    str(current),
                    "--applied",
                    str(applied),
                    "--transcript",
                    "tx1",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual([row["transcript"] for row in rows], ["tx1"])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["guard_status"], "pass")
            self.assertEqual(summary_row["scoped_transcripts"], "1")

    def test_all_transcripts_scopes_baseline_and_current_union(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            current = root / "current.tsv"
            applied = root / "applied.tsv"
            baseline.write_text(
                "transcript\tgene_id\tstatus\tinterval_coverage\tkmer_coverage\t"
                "covered_bases\tuncovered_bases\tlargest_gap_bases\tcovered_intervals\n"
                "tx1\tgene1\tpartial\t0.50\t0.60\t50\t50\t10\t1-50\n"
                "tx2\tgene2\tpartial\t0.20\t0.30\t20\t80\t80\t1-20\n"
            )
            current.write_text(
                "transcript\tgene_id\tstatus\tinterval_coverage\tkmer_coverage\t"
                "covered_bases\tuncovered_bases\tlargest_gap_bases\tcovered_intervals\n"
                "tx1\tgene1\tpartial\t0.50\t0.60\t50\t50\t10\t1-50\n"
                "tx3\tgene3\tpartial\t0.10\t0.20\t10\t90\t90\t1-10\n"
            )
            applied.write_text(
                "status\tgene_id\ttranscripts\n"
                "applied\tgene1\ttx1\n"
            )
            out = root / "delta.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--baseline-per-transcript",
                    str(baseline),
                    "--current-per-transcript",
                    str(current),
                    "--applied",
                    str(applied),
                    "--all-transcripts",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--min-interval-improved-rows",
                    "0",
                    "--min-kmer-improved-rows",
                    "0",
                    "--max-interval-worsened-rows",
                    "1",
                    "--max-kmer-worsened-rows",
                    "1",
                    "--max-status-worsened-rows",
                    "1",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual([row["transcript"] for row in rows], ["tx1", "tx2", "tx3"])
            self.assertEqual(read_tsv(summary)[0]["scoped_transcripts"], "3")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


if __name__ == "__main__":
    unittest.main()
