#!/usr/bin/env python3
"""Tests for summarize_terminal_remaining_kmer_carriers.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_remaining_kmer_carriers.py")


class SummarizeTerminalRemainingKmerCarriersTest(unittest.TestCase):
    def test_finds_same_gene_carrier_that_completes_missing_kmers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAACCCCGGGGTTTT\n")
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">gene1_i1\nAAAACCCC\n"
                ">gene1_i2\nCCCCGGGGTTTT\n"
                ">gene2_i1\nGGGGTTTT\n"
            )
            cases = root / "cases.tsv"
            write_tsv(
                cases,
                [{"case": "caseA", "truth": str(truth), "assembly": str(assembly)}],
            )
            edge_tsv = root / "edge.tsv"
            write_tsv(
                edge_tsv,
                [
                    {
                        "materialized_id": "edge1",
                        "candidate_id": "c1",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "side": "right",
                        "materialized_fraction": "0.5",
                        "status": "materialized",
                    }
                ],
            )
            edge_fa = root / "edge.fa"
            edge_fa.write_text(">edge1\nAAAACCCC\n")
            pairs = root / "pairs.tsv"
            write_tsv(pairs, [])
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
                    str(pairs),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--full-threshold",
                    "1.0",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["top_carrier_record"], "gene1_i2")
            self.assertEqual(rows[0]["best_plus_top_carrier_converts_full"], "1")
            self.assertEqual(rows[0]["best_plus_all_carriers_converts_full"], "1")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["targets_with_carrier"], "1")
            self.assertEqual(summary_row["targets_top_carrier_full"], "1")

    def test_ignores_other_gene_carriers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAACCCCGGGGTTTT\n")
            assembly = root / "assembly.fa"
            assembly.write_text(">gene1_i1\nAAAACCCC\n>gene2_i1\nCCCCGGGGTTTT\n")
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "truth": str(truth), "assembly": str(assembly)}])
            edge_tsv = root / "edge.tsv"
            write_tsv(
                edge_tsv,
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
                    str(pairs),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out)[0]["carrier_records"], "0")
            self.assertEqual(read_tsv(summary)[0]["targets_with_carrier"], "0")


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
