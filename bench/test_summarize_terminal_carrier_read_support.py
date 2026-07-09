#!/usr/bin/env python3
"""Tests for summarize_terminal_carrier_read_support.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_carrier_read_support.py")


class SummarizeTerminalCarrierReadSupportTest(unittest.TestCase):
    def test_reports_full_read_support_and_spanning_read(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(">carrier\nAAAACCCCGGGG\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nAAAACCCCGGGG\n")
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "assembly": str(assembly), "left": str(reads)}])
            intervals = root / "intervals.tsv"
            write_tsv(
                intervals,
                [
                    {
                        "target_id": "target1",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "best_source_id": "source1",
                        "carrier_record": "carrier",
                        "largest_interval_start": "0",
                        "largest_interval_end": "11",
                        "status": "ok",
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
                    str(cases),
                    "--carrier-intervals",
                    str(intervals),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["fully_read_supported"], "1")
            self.assertEqual(rows[0]["has_spanning_read"], "1")
            self.assertEqual(rows[0]["spanning_reads"], "1")
            self.assertEqual(read_tsv(summary)[0]["fully_read_supported_rows"], "1")

    def test_reports_partial_read_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(">carrier\nAAAACCCCGGGG\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nAAAACCCC\n")
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "assembly": str(assembly), "left": str(reads)}])
            intervals = root / "intervals.tsv"
            write_tsv(
                intervals,
                [
                    {
                        "target_id": "target1",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "best_source_id": "source1",
                        "carrier_record": "carrier",
                        "largest_interval_start": "0",
                        "largest_interval_end": "11",
                        "status": "ok",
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
                    str(cases),
                    "--carrier-intervals",
                    str(intervals),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["fully_read_supported"], "0")
            self.assertEqual(rows[0]["has_spanning_read"], "0")
            self.assertLess(float(rows[0]["read_supported_fraction"]), 1.0)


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
