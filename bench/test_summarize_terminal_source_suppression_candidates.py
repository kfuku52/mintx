#!/usr/bin/env python3
"""Tests for summarize_terminal_source_suppression_candidates.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_source_suppression_candidates.py")


class SummarizeTerminalSourceSuppressionCandidatesTest(unittest.TestCase):
    def test_emits_guarded_candidate_when_all_carriers_improve(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            carriers = root / "carriers.tsv"
            carriers.write_text(
                carrier_header()
                + carrier_row(
                    bridge_id="b1",
                    terminal_record="sourceA",
                    containing_record="carrierB",
                    delta=-12,
                    transcripts="tx1;tx2",
                )
                + carrier_row(
                    bridge_id="b2",
                    terminal_record="sourceA",
                    containing_record="carrierC",
                    delta=-4,
                    transcripts="tx2",
                )
            )
            out = root / "candidates.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--carriers",
                    str(carriers),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["endpoint_record"], "sourceA")
            self.assertEqual(row["recommendation"], "guarded_suppression_candidate")
            self.assertEqual(row["containing_bridge_records"], "carrierB;carrierC")
            self.assertEqual(row["candidate_bridge_rows"], "2")
            self.assertEqual(row["recommended_rows"], "2")
            self.assertEqual(row["terminal_gap_improved_rows"], "2")
            self.assertEqual(row["min_terminal_side_gap_delta"], "-12")
            self.assertEqual(row["max_terminal_side_gap_delta"], "-4")
            self.assertEqual(row["best_carrier_records"], "carrierB")
            self.assertEqual(row["transcripts"], "tx1;tx2")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["guarded_suppression_rows"], "1")
            self.assertEqual(summary_row["suppression_candidate_records"], "sourceA")

    def test_requires_interval_guard_when_any_carrier_worsens(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            carriers = root / "carriers.tsv"
            carriers.write_text(
                carrier_header()
                + carrier_row(
                    bridge_id="b1",
                    terminal_record="sourceA",
                    containing_record="carrierB",
                    delta=-12,
                    recommendation="carrier_improves_terminal_gap",
                )
                + carrier_row(
                    bridge_id="b2",
                    terminal_record="sourceA",
                    containing_record="carrierC",
                    delta=3,
                    recommendation="carrier_worsens_terminal_gap",
                )
            )
            out = root / "candidates.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--carriers",
                    str(carriers),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["recommendation"], "requires_interval_guard")
            self.assertIn("terminal_gap_worsened_rows_gt_max", row["reason"])
            self.assertIn("unrecommended_carrier_rows", row["reason"])
            self.assertEqual(row["containing_bridge_records"], "carrierB")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["requires_interval_guard_rows"], "1")


def carrier_header() -> str:
    return "\t".join(
        [
            "bridge_id",
            "gene_id",
            "transcripts",
            "terminal_side",
            "terminal_record",
            "containing_record",
            "same_transcript_compared",
            "terminal_side_gap_delta",
            "carrier_contains_truth",
            "recommendation",
        ]
    ) + "\n"


def carrier_row(
    *,
    bridge_id: str,
    terminal_record: str,
    containing_record: str,
    delta: int,
    transcripts: str = "tx1",
    recommendation: str = "carrier_improves_terminal_gap",
) -> str:
    return "\t".join(
        [
            bridge_id,
            "geneA",
            transcripts,
            "right",
            terminal_record,
            containing_record,
            "true",
            str(delta),
            "0",
            recommendation,
        ]
    ) + "\n"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
