#!/usr/bin/env python3
"""Tests for summarize_terminal_support_mate_landings.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_support_mate_landings.py")


class SummarizeTerminalSupportMateLandingsTest(unittest.TestCase):
    def test_counts_mate_landing_on_other_gene_record(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">MinTx_c0_g1_i1\nAAAACCCCGGGG\n"
                ">MinTx_c0_g1_i2\nTTTTGGGGCCCC\n"
            )
            left = root / "reads_1.fq"
            right = root / "reads_2.fq"
            left.write_text("@read1\nCCCCGGGGTTTT\n+\n!!!!!!!!!!!!\n")
            right.write_text("@mate1\nTTTTGGGGCCCC\n+\n!!!!!!!!!!!!\n")
            case_summary = root / "cases.tsv"
            write_tsv(
                case_summary,
                [
                    {
                        "case": "cycle809_conservative_sequence_terminal_pair_validation/main/seed7",
                        "assembly": str(assembly),
                        "left": str(left),
                        "right": str(right),
                    }
                ],
            )
            terminal_support = root / "terminal.tsv"
            write_tsv(
                terminal_support,
                [
                    {
                        "dataset": "c809_main_seed7",
                        "case": "cycle809_conservative_sequence_terminal_pair_validation/main/seed7",
                        "output_gene": "MinTx_c0_g1",
                        "transcript": "tx1",
                        "side": "right",
                        "gap_kmers": "1",
                        "best_record": "MinTx_c0_g1_i1",
                        "best_support_profile": "8:1:1:TTTT",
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
                    str(case_summary),
                    "--terminal-support",
                    str(terminal_support),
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
                    "--min-mate-anchor-kmers",
                    "2",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["supporting_reads"], "1")
            self.assertEqual(rows[0]["mate_landing_reads"], "1")
            self.assertEqual(rows[0]["mate_landing_other_record_count"], "1")
            self.assertEqual(rows[0]["status"], "other_record_landing")

            summary_rows = {row["group"]: row for row in read_tsv(summary)}
            self.assertEqual(summary_rows["all"]["sides_with_other_record_landing"], "1")
            self.assertEqual(summary_rows["all"]["genes_with_other_record_landing"], "1")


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
