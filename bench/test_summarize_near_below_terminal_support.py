#!/usr/bin/env python3
"""Tests for summarize_near_below_terminal_support.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_near_below_terminal_support.py")


class SummarizeNearBelowTerminalSupportTest(unittest.TestCase):
    def test_reports_supported_terminal_gap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(">r1\nAAAACCCCGGGG\n")
            left = root / "reads_1.fq"
            right = root / "reads_2.fq"
            left.write_text("@read1\nCCCCGGGGTTTT\n+\n!!!!!!!!!!!!\n")
            right.write_text("@mate1\nAAAACCCC\n+\n!!!!!!!!\n")
            targets = root / "targets.tsv"
            write_tsv(
                targets,
                [
                    {
                        "output_gene": "MinTx_c0_g1",
                        "recommended_action": "terminal_extend",
                        "near_target_transcripts": "tx1",
                        "near_target_left_missing_kmers": "0",
                        "near_target_right_missing_kmers": "1",
                        "near_target_contributing_records": "tx1:r1",
                    }
                ],
            )
            case_summary = root / "cases.tsv"
            write_tsv(
                case_summary,
                [
                    {
                        "case": "cycle809_conservative_sequence_terminal_pair_validation/main/seed7",
                        "assembly": str(assembly),
                        "left": str(left),
                        "right": str(right),
                        "near_below_targets": str(targets),
                    }
                ],
            )
            out = root / "detail.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case-summary",
                    str(case_summary),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor",
                    "8",
                    "--max-overlap",
                    "8",
                    "--max-extension-bases",
                    "8",
                ],
                check=True,
            )

            detail = read_tsv(out)
            self.assertEqual(detail[0]["side"], "right")
            self.assertEqual(detail[0]["best_record"], "r1")
            self.assertEqual(detail[0]["best_read_support"], "1")
            self.assertEqual(detail[0]["best_extension_bases"], "4")
            self.assertEqual(detail[0]["status"], "gap_closed")

            summary_rows = {row["group"]: row for row in read_tsv(summary)}
            self.assertEqual(summary_rows["all"]["target_sides"], "1")
            self.assertEqual(summary_rows["all"]["gap_closed_genes"], "1")


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames: list[str] = []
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
