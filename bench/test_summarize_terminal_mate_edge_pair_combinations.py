#!/usr/bin/env python3
"""Tests for summarize_terminal_mate_edge_pair_combinations.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_mate_edge_pair_combinations.py")


class SummarizeTerminalMateEdgePairCombinationsTest(unittest.TestCase):
    def test_pairs_left_and_right_candidates_and_reports_union_full(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAACCCCGGGGTTTT\n")
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "truth": str(truth)}])
            edge = root / "edge.tsv"
            write_tsv(
                edge,
                [
                    {
                        "materialized_id": "left1",
                        "candidate_id": "cL",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "side": "left",
                        "materialized_fraction": "0.5",
                        "status": "materialized",
                    },
                    {
                        "materialized_id": "right1",
                        "candidate_id": "cR",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "side": "right",
                        "materialized_fraction": "0.5",
                        "status": "materialized",
                    },
                ],
            )
            fasta = root / "edge.fa"
            fasta.write_text(">left1\nAAAACCCC\n>right1\nCCCCGGGGTTTT\n")
            out = root / "pairs.tsv"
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
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--full-threshold",
                    "1.0",
                    "--min-stitch-overlap",
                    "4",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["union_converts_full"], "1")
            self.assertEqual(rows[0]["exact_stitch_converts_full"], "1")
            self.assertEqual(rows[0]["best_exact_stitch_overlap"], "4")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["pair_rows"], "1")
            self.assertEqual(summary_row["transcripts_with_union_full"], "1")
            self.assertEqual(summary_row["transcripts_with_exact_stitch_full"], "1")

    def test_requires_both_sides(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAACCCC\n")
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "truth": str(truth)}])
            edge = root / "edge.tsv"
            write_tsv(
                edge,
                [
                    {
                        "materialized_id": "left1",
                        "candidate_id": "cL",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "side": "left",
                        "status": "materialized",
                    }
                ],
            )
            fasta = root / "edge.fa"
            fasta.write_text(">left1\nAAAACCCC\n")
            out = root / "pairs.tsv"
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
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out), [])
            self.assertEqual(read_tsv(summary)[0]["pair_rows"], "0")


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
