#!/usr/bin/env python3
"""Tests for build_terminal_mate_chain_worklist.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("build_terminal_mate_chain_worklist.py")


class BuildTerminalMateChainWorklistTest(unittest.TestCase):
    def test_builds_ranked_same_gene_terminal_path_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">MinTx_c0_g1_i1 path=u1,u2\nAAAACCCC\n"
                ">MinTx_c0_g1_i2 path=u1,u2,u3\nAAAACCCCGGGG\n"
                ">MinTx_c0_g2_i1 path=x1\nTTTT\n"
            )
            cases = root / "cases.tsv"
            write_tsv(
                cases,
                [
                    {
                        "case": "caseA",
                        "assembly": str(assembly),
                    }
                ],
            )
            landings = root / "landings.tsv"
            write_tsv(
                landings,
                [
                    {
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "MinTx_c0_g1",
                        "transcript": "tx1",
                        "side": "right",
                        "gap_kmers": "10",
                        "best_record": "MinTx_c0_g1_i1",
                        "best_extension": "GG",
                        "best_extension_bases": "2",
                        "supporting_reads": "5",
                        "mate_landing_fraction": "1",
                        "mate_landing_records": "MinTx_c0_g1_i1:5,MinTx_c0_g1_i2:4,MinTx_c0_g2_i1:4",
                    }
                ],
            )
            out = root / "worklist.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case-summary",
                    str(cases),
                    "--mate-landings",
                    str(landings),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["source_record"], "MinTx_c0_g1_i1")
            self.assertEqual(rows[0]["mate_record"], "MinTx_c0_g1_i2")
            self.assertEqual(rows[0]["source_path_relation"], "mate_extends_source_right")
            self.assertEqual(rows[0]["terminal_path_candidate"], "1")

            summary_rows = {row["group"]: row for row in read_tsv(summary)}
            self.assertEqual(summary_rows["all"]["worklist_rows"], "1")
            self.assertEqual(summary_rows["all"]["genes_with_terminal_path"], "1")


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
