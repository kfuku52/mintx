#!/usr/bin/env python3
"""Tests for summarize_terminal_extension_contained_carriers.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_extension_contained_carriers.py")


class SummarizeTerminalExtensionContainedCarriersTest(unittest.TestCase):
    def test_reports_same_transcript_terminal_gap_improvement(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bridges = root / "bridges.tsv"
            bridges.write_text(
                "bridge_id\tgene_id\ttranscripts\tsource_kind\tsource_component_record\t"
                "target_kind\ttarget_component_record\tterminal_boundary_side\t"
                "materialization_ready\tselected_component_contained\t"
                "selected_terminal_extension_bases\t"
                "selected_terminal_extension_read_unsupported_kmers\t"
                "selected_terminal_extension_read_support_fraction\t"
                "selected_component_containing_records\n"
                "b1\tgene1\ttx1\tterminal\tterminalA\tmate\tmateA\tright\t"
                "true\ttrue\t20\t0\t1\tcarrierB:+:5\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tstatus\tcontains_truth\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\thits\n"
                "terminalA\ttruth_contained\t0\ttx1\t0.5\ttx1:10-60:+\n"
                "carrierB\ttruth_contained\t0\ttx1\t0.8\ttx1:10-80:+\n"
            )
            per_transcript = root / "per_transcript.tsv"
            per_transcript.write_text("transcript\tlength\n" "tx1\t100\n")
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--bridges",
                    str(bridges),
                    "--per-record",
                    str(per_record),
                    "--per-transcript",
                    str(per_transcript),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["terminal_side_gap_delta"], "-20")
            self.assertEqual(rows[0]["total_gap_delta"], "-20")
            self.assertEqual(rows[0]["recommendation"], "carrier_improves_terminal_gap")

            summary_rows = read_tsv(summary)
            self.assertEqual(summary_rows[0]["candidate_bridge_rows"], "1")
            self.assertEqual(summary_rows[0]["terminal_gap_improved_rows"], "1")
            self.assertEqual(summary_rows[0]["recommended_rows"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


if __name__ == "__main__":
    unittest.main()
