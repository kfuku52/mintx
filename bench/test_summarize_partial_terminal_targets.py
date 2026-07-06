#!/usr/bin/env python3
"""Tests for summarize_partial_terminal_targets.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_partial_terminal_targets.py")


class SummarizePartialTerminalTargetsTest(unittest.TestCase):
    def test_emits_worklist_scoped_terminal_targets(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            worklist = root / "experiment.tsv"
            worklist.write_text(
                "gene_id\tsafe_transcripts\tregression_review_transcripts\t"
                "calibration_transcripts\n"
                "gene1\ttx1;tx2\ttx2\ttx1\n"
            )
            per_tx = root / "per_transcript.tsv"
            per_tx.write_text(
                "transcript\tgene_id\tlength\tstatus\tinterval_coverage\t"
                "kmer_coverage\tleft_gap_bases\tright_gap_bases\t"
                "largest_gap_bases\thits\n"
                "tx1\tgene1\t100\tpartial\t0.70\t0.80\t10\t5\t10\t"
                "recA:10-40:+;recB:50-95:+\n"
                "tx2\tgene1\t120\tpartial\t0.60\t0.65\t0\t15\t15\t"
                "recC:1-105:+\n"
                "other\tgene2\t80\tpartial\t0.90\t0.95\t20\t0\t20\t"
                "recX:20-80:+\n"
            )
            out = root / "terminal.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--experiment-worklist",
                    str(worklist),
                    "--per-transcript",
                    f"seedA={per_tx}",
                    "--min-gap-bases",
                    "1",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 3)
            tx2 = [row for row in rows if row["transcript"] == "tx2"][0]
            self.assertEqual(tx2["terminal_side"], "right")
            self.assertEqual(tx2["terminal_record"], "recC")
            self.assertEqual(tx2["gap_bases"], "15")
            self.assertEqual(tx2["terminal_action"], "right_terminal_extend")
            self.assertEqual(tx2["guard_roles"], "safe;regression_review")

            tx1_sides = {row["terminal_side"]: row for row in rows if row["transcript"] == "tx1"}
            self.assertEqual(tx1_sides["left"]["gap_bases"], "10")
            self.assertEqual(tx1_sides["left"]["terminal_record"], "recA")
            self.assertEqual(tx1_sides["right"]["gap_bases"], "5")
            self.assertEqual(tx1_sides["right"]["terminal_record"], "recB")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["worklist_genes"], "gene1")
            self.assertEqual(summary_row["target_rows"], "2")
            self.assertEqual(summary_row["terminal_targets"], "3")
            self.assertEqual(summary_row["left_terminal_targets"], "1")
            self.assertEqual(summary_row["right_terminal_targets"], "2")
            self.assertEqual(summary_row["safe_terminal_targets"], "3")
            self.assertEqual(summary_row["regression_review_terminal_targets"], "1")

    def test_skips_short_terminal_gaps(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            per_tx = root / "per_transcript.tsv"
            per_tx.write_text(
                "transcript\tgene_id\tlength\tstatus\tinterval_coverage\t"
                "kmer_coverage\tleft_gap_bases\tright_gap_bases\t"
                "largest_gap_bases\thits\n"
                "tx1\tgene1\t100\tpartial\t0.70\t0.80\t3\t4\t4\t"
                "recA:3-96:+\n"
            )
            out = root / "terminal.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--gene-id",
                    "gene1",
                    "--per-transcript",
                    str(per_tx),
                    "--min-gap-bases",
                    "5",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out), [])
            self.assertEqual(read_tsv(summary)[0]["terminal_targets"], "0")

    def test_role_source_reuses_roles_without_narrowing_gene_scope(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            role_source = root / "prior_targets.tsv"
            role_source.write_text(
                "transcript\tguard_roles\n"
                "tx1\tsafe;calibration\n"
            )
            per_tx = root / "per_transcript.tsv"
            per_tx.write_text(
                "transcript\tgene_id\tlength\tstatus\tinterval_coverage\t"
                "kmer_coverage\tleft_gap_bases\tright_gap_bases\t"
                "largest_gap_bases\thits\n"
                "tx1\tgene1\t100\tpartial\t0.70\t0.80\t0\t5\t5\t"
                "recA:1-95:+\n"
                "tx2\tgene1\t100\tpartial\t0.60\t0.70\t0\t7\t7\t"
                "recB:1-93:+\n"
            )
            out = root / "terminal.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--gene-id",
                    "gene1",
                    "--role-source-targets",
                    str(role_source),
                    "--per-transcript",
                    str(per_tx),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            by_tx = {row["transcript"]: row for row in read_tsv(out)}
            self.assertEqual(set(by_tx), {"tx1", "tx2"})
            self.assertEqual(by_tx["tx1"]["guard_roles"], "safe;calibration")
            self.assertEqual(by_tx["tx2"]["guard_roles"], "")

    def test_status_filter_reports_full_residual_terminal_targets(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            per_tx = root / "per_transcript.tsv"
            per_tx.write_text(
                "transcript\tgene_id\tlength\tstatus\tinterval_coverage\t"
                "kmer_coverage\tleft_gap_bases\tright_gap_bases\t"
                "largest_gap_bases\thits\n"
                "tx1\tgene1\t100\tfull\t0.95\t0.94\t0\t20\t20\t"
                "recA:0-80:+\n"
                "tx2\tgene1\t100\tpartial\t0.60\t0.70\t30\t0\t30\t"
                "recB:30-100:+\n"
            )
            out = root / "terminal.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--gene-id",
                    "gene1",
                    "--status",
                    "full",
                    "--per-transcript",
                    str(per_tx),
                    "--min-gap-bases",
                    "10",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["transcript"], "tx1")
            self.assertEqual(rows[0]["status"], "full")
            self.assertEqual(rows[0]["terminal_side"], "right")
            self.assertEqual(rows[0]["gap_bases"], "20")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["status_filters"], "full")
            self.assertEqual(summary_row["target_rows"], "1")
            self.assertEqual(summary_row["full_status_target_rows"], "1")
            self.assertEqual(summary_row["partial_status_target_rows"], "0")
            self.assertEqual(summary_row["terminal_targets"], "1")
            self.assertEqual(summary_row["full_status_terminal_targets"], "1")
            self.assertEqual(summary_row["partial_status_terminal_targets"], "0")
            self.assertEqual(summary_row["full_status_terminal_gap_bases"], "20")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


if __name__ == "__main__":
    unittest.main()
