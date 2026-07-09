#!/usr/bin/env python3
"""Tests for summarize_terminal_mate_chain_gap_reduction.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_mate_chain_gap_reduction.py")


class SummarizeTerminalMateChainGapReductionTest(unittest.TestCase):
    def test_scores_extension_mate_union_and_exact_stitch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAACCCCGGGGTTTT\n")
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">MinTx_c0_g1_i1\nAAAACCCC\n"
                ">MinTx_c0_g1_i2\nCCCCGGGGTTTT\n"
            )
            cases = root / "cases.tsv"
            write_tsv(
                cases,
                [
                    {
                        "case": "caseA",
                        "truth": str(truth),
                        "assembly": str(assembly),
                    }
                ],
            )
            worklist = root / "worklist.tsv"
            write_tsv(
                worklist,
                [
                    {
                        "candidate_id": "c1",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "MinTx_c0_g1",
                        "transcript": "tx1",
                        "side": "right",
                        "source_record": "MinTx_c0_g1_i1",
                        "mate_record": "MinTx_c0_g1_i2",
                        "gap_kmers": "8",
                        "mate_landing_reads": "4",
                        "source_path_relation": "shared_suffix",
                        "extension_sequence": "GG",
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
                    "--worklist",
                    str(worklist),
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
            self.assertEqual(rows[0]["exact_stitch_overlap"], "6")
            self.assertGreater(int(rows[0]["extension_gap_reduction"]), 0)
            self.assertGreater(int(rows[0]["mate_union_gap_reduction"]), 0)
            self.assertEqual(rows[0]["mate_union_converts_full"], "1")
            self.assertEqual(rows[0]["exact_stitch_converts_full"], "1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "1")
            self.assertEqual(summary_row["target_sides"], "1")
            self.assertEqual(summary_row["genes_with_mate_union_full"], "1")
            self.assertEqual(summary_row["genes_with_exact_stitch_full"], "1")

    def test_reports_missing_sequence_status(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAACCCC\n")
            assembly = root / "assembly.fa"
            assembly.write_text(">source\nAAAACCCC\n")
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "truth": str(truth), "assembly": str(assembly)}])
            worklist = root / "worklist.tsv"
            write_tsv(
                worklist,
                [
                    {
                        "candidate_id": "c1",
                        "case": "caseA",
                        "transcript": "missing_tx",
                        "source_record": "source",
                        "mate_record": "mate",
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
                    "--worklist",
                    str(worklist),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out)[0]["status"], "missing_sequence")
            self.assertEqual(read_tsv(summary)[0]["candidate_rows"], "0")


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
