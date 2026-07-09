#!/usr/bin/env python3
"""Tests for materialize_terminal_mate_chain_edge_candidates.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_terminal_mate_chain_edge_candidates.py")


class MaterializeTerminalMateChainEdgeCandidatesTest(unittest.TestCase):
    def test_materializes_edge_ready_right_candidate_with_extension_sequence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(">source\nAAAACCCC\n>mate\nGGGGTTTT\n")
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAACCCCGGGGTTTT\n")
            cases = root / "cases.tsv"
            write_tsv(
                cases,
                [{"case": "caseA", "assembly": str(assembly), "truth": str(truth)}],
            )
            worklist = root / "worklist.tsv"
            write_tsv(worklist, [{"candidate_id": "c1", "extension_sequence": "GG"}])
            bounds = root / "bounds.tsv"
            write_tsv(
                bounds,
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
                        "source_path_relation": "disjoint",
                        "gap_kmers": "4",
                        "best_edge_distance": "0",
                        "junction_span_bases": "2",
                        "edge_ready": "1",
                    }
                ],
            )
            out = root / "out.tsv"
            summary = root / "summary.tsv"
            fasta = root / "out.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case-summary",
                    str(cases),
                    "--worklist",
                    str(worklist),
                    "--junction-bounds",
                    str(bounds),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(fasta),
                    "-k",
                    "4",
                    "--full-threshold",
                    "1.0",
                    "--max-junction-span-bases",
                    "10",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "materialized")
            self.assertEqual(rows[0]["terminal_extension_bases"], "2")
            self.assertGreater(int(rows[0]["gap_reduction"]), 0)
            self.assertEqual(rows[0]["converts_full"], "1")
            self.assertEqual(read_tsv(summary)[0]["full_rows"], "1")
            self.assertIn("AAAACCCCGGGGTTTT", fasta.read_text())

    def test_filters_non_edge_ready_rows_by_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(">source\nAAAACCCC\n>mate\nGGGGTTTT\n")
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAACCCCGGGGTTTT\n")
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "assembly": str(assembly), "truth": str(truth)}])
            worklist = root / "worklist.tsv"
            write_tsv(worklist, [{"candidate_id": "c1", "extension_sequence": "GG"}])
            bounds = root / "bounds.tsv"
            write_tsv(
                bounds,
                [
                    {
                        "candidate_id": "c1",
                        "case": "caseA",
                        "transcript": "tx1",
                        "side": "right",
                        "source_record": "source",
                        "mate_record": "mate",
                        "junction_span_bases": "2",
                        "edge_ready": "0",
                    }
                ],
            )
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case-summary",
                    str(cases),
                    "--worklist",
                    str(worklist),
                    "--junction-bounds",
                    str(bounds),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out)[0]["status"], "not_edge_ready")
            self.assertEqual(read_tsv(summary)[0]["materialized_rows"], "0")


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
