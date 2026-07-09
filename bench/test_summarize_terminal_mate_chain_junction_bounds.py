#!/usr/bin/env python3
"""Tests for summarize_terminal_mate_chain_junction_bounds.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_mate_chain_junction_bounds.py")


class SummarizeTerminalMateChainJunctionBoundsTest(unittest.TestCase):
    def test_right_side_edge_ready_mate_anchor(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(">source\nAAAACCCC\n>mate\nGGGGTTTT\n")
            left = root / "left.fa"
            right = root / "right.fa"
            left.write_text(">r1/1\nCCCCGG\n")
            right.write_text(">r1/2\nGGGGTT\n")
            cases = root / "cases.tsv"
            write_tsv(
                cases,
                [{"case": "caseA", "assembly": str(assembly), "left": str(left), "right": str(right)}],
            )
            worklist = root / "worklist.tsv"
            write_tsv(
                worklist,
                [
                    {
                        "candidate_id": "c1",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "side": "right",
                        "source_record": "source",
                        "mate_record": "mate",
                        "gap_kmers": "4",
                        "source_path_relation": "disjoint",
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
                    "3",
                    "--min-anchor",
                    "4",
                    "--max-overlap",
                    "8",
                    "--max-extension-bases",
                    "10",
                    "--min-mate-anchor-kmers",
                    "2",
                    "--edge-ready-bases",
                    "2",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "ok")
            self.assertEqual(rows[0]["supporting_reads"], "1")
            self.assertEqual(rows[0]["mate_anchor_reads"], "1")
            self.assertEqual(rows[0]["best_edge_distance"], "0")
            self.assertEqual(rows[0]["best_anchor_bases"], "6")
            self.assertEqual(rows[0]["junction_span_bases"], "2")
            self.assertEqual(rows[0]["edge_ready"], "1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "1")
            self.assertEqual(summary_row["edge_ready_rows"], "1")
            self.assertEqual(summary_row["edge_ready_target_sides"], "1")

    def test_left_side_uses_mate_record_right_edge(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(">source\nCCCCAAAA\n>mate\nTTTTGGGG\n")
            left = root / "left.fa"
            right = root / "right.fa"
            left.write_text(">r1/1\nGGCCCC\n")
            right.write_text(">r1/2\nTTGGGG\n")
            cases = root / "cases.tsv"
            write_tsv(
                cases,
                [{"case": "caseA", "assembly": str(assembly), "left": str(left), "right": str(right)}],
            )
            worklist = root / "worklist.tsv"
            write_tsv(
                worklist,
                [
                    {
                        "candidate_id": "c1",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "side": "left",
                        "source_record": "source",
                        "mate_record": "mate",
                        "gap_kmers": "4",
                        "source_path_relation": "disjoint",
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
                    "3",
                    "--min-anchor",
                    "4",
                    "--max-overlap",
                    "8",
                    "--max-extension-bases",
                    "10",
                    "--min-mate-anchor-kmers",
                    "2",
                    "--edge-ready-bases",
                    "2",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "ok")
            self.assertEqual(rows[0]["best_edge_distance"], "0")
            self.assertEqual(rows[0]["best_mate_anchor_end"], "8")
            self.assertEqual(rows[0]["edge_ready"], "1")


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
