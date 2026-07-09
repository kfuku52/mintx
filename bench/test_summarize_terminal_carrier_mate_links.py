#!/usr/bin/env python3
"""Tests for summarize_terminal_carrier_mate_links.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_carrier_mate_links.py")


class SummarizeTerminalCarrierMateLinksTest(unittest.TestCase):
    def test_counts_source_to_carrier_pair_link(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(">carrier\nGGGGTTTTCCCC\n")
            edge_fa = root / "edge.fa"
            edge_fa.write_text(">source1\nAAAACCCCGGGG\n")
            edge_tsv = root / "edge.tsv"
            write_tsv(
                edge_tsv,
                [
                    {
                        "materialized_id": "source1",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "side": "right",
                        "status": "materialized",
                    }
                ],
            )
            pairs_tsv = root / "pairs.tsv"
            write_tsv(pairs_tsv, [])
            left = root / "left.fa"
            right = root / "right.fa"
            left.write_text(">r1/1\nAAAACCCC\n>r2/1\nAAAACCCC\n")
            right.write_text(">r1/2\nGGGGTTTT\n>r2/2\nTTTTAAAA\n")
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "assembly": str(assembly), "left": str(left), "right": str(right)}])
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
                    "--edge-candidates",
                    str(edge_tsv),
                    "--edge-fasta",
                    str(edge_fa),
                    "--pair-combinations",
                    str(pairs_tsv),
                    "--carrier-intervals",
                    str(intervals),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-source-anchor-kmers",
                    "2",
                    "--min-carrier-anchor-kmers",
                    "2",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["has_pair_link"], "1")
            self.assertEqual(rows[0]["source_to_carrier_pair_reads"], "1")
            self.assertEqual(read_tsv(summary)[0]["targets_with_pair_link"], "1")

    def test_reports_no_link_without_carrier_mate_anchor(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(">carrier\nGGGGTTTTCCCC\n")
            edge_fa = root / "edge.fa"
            edge_fa.write_text(">source1\nAAAACCCCGGGG\n")
            edge_tsv = root / "edge.tsv"
            write_tsv(edge_tsv, [{"materialized_id": "source1", "status": "materialized"}])
            pairs_tsv = root / "pairs.tsv"
            write_tsv(pairs_tsv, [])
            left = root / "left.fa"
            right = root / "right.fa"
            left.write_text(">r1/1\nAAAACCCC\n")
            right.write_text(">r1/2\nTTTTAAAA\n")
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "assembly": str(assembly), "left": str(left), "right": str(right)}])
            intervals = root / "intervals.tsv"
            write_tsv(
                intervals,
                [
                    {
                        "target_id": "target1",
                        "case": "caseA",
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
                    "--edge-candidates",
                    str(edge_tsv),
                    "--edge-fasta",
                    str(edge_fa),
                    "--pair-combinations",
                    str(pairs_tsv),
                    "--carrier-intervals",
                    str(intervals),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-source-anchor-kmers",
                    "2",
                    "--min-carrier-anchor-kmers",
                    "2",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out)[0]["has_pair_link"], "0")
            self.assertEqual(read_tsv(summary)[0]["targets_with_pair_link"], "0")


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        if not fieldnames:
            handle.write("status\n")
            return
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
