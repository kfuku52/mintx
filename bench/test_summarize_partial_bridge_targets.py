#!/usr/bin/env python3
"""Tests for summarize_partial_bridge_targets.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_partial_bridge_targets.py")


class SummarizePartialBridgeTargetsTest(unittest.TestCase):
    def test_emits_worklist_scoped_internal_bridge_gaps(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            worklist = root / "experiment.tsv"
            worklist.write_text(
                "gene_id\tsafe_transcripts\tregression_review_transcripts\t"
                "calibration_transcripts\n"
                "gene1\ttx1;tx2\ttx2\ttx3\n"
            )
            per_tx = root / "per_transcript.tsv"
            per_tx.write_text(
                "transcript\tgene_id\tlength\tstatus\tinterval_coverage\t"
                "kmer_coverage\tleft_gap_bases\tright_gap_bases\t"
                "largest_gap_bases\thits\n"
                "tx1\tgene1\t100\tpartial\t0.70\t0.80\t5\t10\t20\t"
                "recA:10-40:+;recB:55-90:+\n"
                "tx2\tgene1\t120\tpartial\t0.50\t0.60\t0\t5\t30\t"
                "recC:5-25:+;recD:25-60:+;recE:90-110:+\n"
                "other\tgene2\t80\tpartial\t0.90\t0.95\t0\t0\t8\t"
                "recX:1-30:+;recY:38-70:+\n"
            )
            out = root / "bridge.tsv"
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
            self.assertEqual(len(rows), 2)
            self.assertEqual(rows[0]["transcript"], "tx1")
            self.assertEqual(rows[0]["guard_roles"], "safe")
            self.assertEqual(rows[0]["gap_start"], "40")
            self.assertEqual(rows[0]["gap_end"], "55")
            self.assertEqual(rows[0]["gap_bases"], "15")
            self.assertEqual(rows[0]["bridge_action"], "bridge_internal_gap")

            self.assertEqual(rows[1]["transcript"], "tx2")
            self.assertEqual(rows[1]["guard_roles"], "safe;regression_review")
            self.assertEqual(rows[1]["left_record"], "recD")
            self.assertEqual(rows[1]["right_record"], "recE")
            self.assertEqual(rows[1]["gap_bases"], "30")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["worklist_genes"], "gene1")
            self.assertEqual(summary_row["target_rows"], "2")
            self.assertEqual(summary_row["bridge_gaps"], "2")
            self.assertEqual(summary_row["same_orientation_bridge_gaps"], "2")
            self.assertEqual(summary_row["orientation_conflict_bridge_gaps"], "0")
            self.assertEqual(summary_row["safe_bridge_gaps"], "2")
            self.assertEqual(summary_row["regression_review_bridge_gaps"], "1")
            self.assertEqual(summary_row["top_transcript"], "tx1")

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
                "tx1\tgene1\t100\tpartial\t0.70\t0.80\t0\t0\t20\t"
                "recA:1-40:+;recB:55-90:+\n"
                "tx2\tgene1\t100\tpartial\t0.60\t0.70\t0\t0\t20\t"
                "recC:1-30:+;recD:45-80:+\n"
            )
            out = root / "bridge.tsv"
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

    def test_filters_to_full_kmer_internal_partial_targets(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            per_tx = root / "per_transcript.tsv"
            per_tx.write_text(
                "transcript\tgene_id\tlength\tstatus\tpartial_completion_action\t"
                "interval_coverage\tkmer_coverage\tfull_interval\tfull_kmer\t"
                "left_gap_bases\tright_gap_bases\tlargest_gap_bases\thits\n"
                "tx1\tgene1\t100\tpartial\tstitch_or_bridge_internal\t"
                "0.80\t0.95\t0\t1\t0\t0\t20\t"
                "recA:1-40:+;recB:55-90:+\n"
                "tx2\tgene1\t100\tpartial\textend_right\t"
                "0.85\t0.96\t0\t1\t0\t5\t20\t"
                "recC:1-30:+;recD:45-80:+\n"
                "tx3\tgene1\t100\tpartial\tstitch_or_bridge_internal\t"
                "0.60\t0.70\t0\t0\t0\t0\t20\t"
                "recE:1-30:+;recF:45-80:+\n"
            )
            out = root / "bridge.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--per-transcript",
                    str(per_tx),
                    "--partial-action",
                    "stitch_or_bridge_internal",
                    "--min-interval-coverage",
                    "0.75",
                    "--min-kmer-coverage",
                    "0.90",
                    "--full-kmer-only",
                    "--partial-only",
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
            self.assertEqual(rows[0]["gap_bases"], "15")
            self.assertEqual(read_tsv(summary)[0]["target_rows"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


if __name__ == "__main__":
    unittest.main()
