#!/usr/bin/env python3
"""Tests for summarize_terminal_source_signature_read_pairs.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_source_signature_read_pairs.py")


class SummarizeTerminalSourceSignatureReadPairsTest(unittest.TestCase):
    def test_classifies_noncarrier_and_carrier_mate_reads(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "components.fa"
            component.write_text(
                ">terminalA\nAAAACCCCGGGG\n"
                ">carrierA\nAAAACCCCGGGGTTTTCCCC\n"
                ">other\nACACACACACAC\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_side\tterminal_record\tboundary_kmer\tpair_support\n"
                "w1\tcycleX\tgene1\ttx1\t\tterminal_pair_window_candidate\t"
                "right\tterminalA\tCCCCGGGG\t2\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@r1\nAAAACCCCGGGG\n+\n############\n"
                "@r2\nAAAACCCCGGGG\n+\n############\n"
            )
            right.write_text(
                "@r1\nTTTTCCCC\n+\n########\n"
                "@r2\nTATATATA\n+\n########\n"
            )
            out = root / "pairs.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--gene-id",
                    "gene1",
                    "--transcript",
                    "tx1",
                    "--terminal-record",
                    "terminalA",
                    "--carrier-record",
                    "carrierA",
                    "--kmer",
                    "4",
                    "--max-carrier-match-fraction",
                    "0.8",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = {row["mate_sequence"]: row for row in read_tsv(out)}
            self.assertEqual(rows["TTTTCCCC"]["classification"], "carrier_explained_mate")
            self.assertEqual(rows["TATATATA"]["classification"], "noncarrier_mate_candidate")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["anchor_pairs"], "2")
            self.assertEqual(summary_row["mate_sequence_rows"], "2")
            self.assertEqual(summary_row["noncarrier_mate_candidate_rows"], "1")
            self.assertEqual(summary_row["carrier_explained_rows"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
