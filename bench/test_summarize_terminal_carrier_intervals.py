#!/usr/bin/env python3
"""Tests for summarize_terminal_carrier_intervals.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_carrier_intervals.py")


class SummarizeTerminalCarrierIntervalsTest(unittest.TestCase):
    def test_reports_bounded_carrier_interval(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAACCCCGGGGTTTT\n")
            assembly = root / "assembly.fa"
            assembly.write_text(">gene1_i2\nAAAACCCCGGGGTTTT\n")
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "truth": str(truth), "assembly": str(assembly)}])
            edge = root / "edge.tsv"
            write_tsv(
                edge,
                [
                    {
                        "materialized_id": "edge1",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "side": "right",
                        "status": "materialized",
                    }
                ],
            )
            edge_fa = root / "edge.fa"
            edge_fa.write_text(">edge1\nAAAACCCCTTTT\n")
            pairs = root / "pairs.tsv"
            write_tsv(pairs, [])
            remaining = root / "remaining.tsv"
            write_tsv(
                remaining,
                [
                    {
                        "target_id": "ds:gene1:tx1",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "best_source_type": "edge",
                        "best_source_id": "edge1",
                        "best_source_fraction": "0.5",
                        "best_source_missing_kmers": "4",
                        "top_carrier_record": "gene1_i2",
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
                    str(edge),
                    "--edge-fasta",
                    str(edge_fa),
                    "--pair-combinations",
                    str(pairs),
                    "--remaining-carriers",
                    str(remaining),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--max-bound-distance-kmers",
                    "4",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "ok")
            self.assertEqual(rows[0]["bounded_interval"], "1")
            self.assertGreater(int(rows[0]["carrier_missing_kmers"]), 0)
            self.assertEqual(read_tsv(summary)[0]["bounded_rows"], "1")

    def test_reports_unbounded_when_no_source_kmer_on_one_side(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAACCCCGGGGTTTT\n")
            assembly = root / "assembly.fa"
            assembly.write_text(">gene1_i2\nCCCCGGGGTTTT\n")
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "truth": str(truth), "assembly": str(assembly)}])
            edge = root / "edge.tsv"
            write_tsv(
                edge,
                [
                    {
                        "materialized_id": "edge1",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "side": "right",
                        "status": "materialized",
                    }
                ],
            )
            edge_fa = root / "edge.fa"
            edge_fa.write_text(">edge1\nAAAACCCC\n")
            pairs = root / "pairs.tsv"
            write_tsv(pairs, [])
            remaining = root / "remaining.tsv"
            write_tsv(
                remaining,
                [
                    {
                        "target_id": "ds:gene1:tx1",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "best_source_type": "edge",
                        "best_source_id": "edge1",
                        "best_source_missing_kmers": "8",
                        "top_carrier_record": "gene1_i2",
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
                    str(edge),
                    "--edge-fasta",
                    str(edge_fa),
                    "--pair-combinations",
                    str(pairs),
                    "--remaining-carriers",
                    str(remaining),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out)[0]["bounded_interval"], "0")
            self.assertEqual(read_tsv(summary)[0]["bounded_rows"], "0")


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
