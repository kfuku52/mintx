#!/usr/bin/env python3
"""Tests for diagnose_continuous_full_oracle.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("diagnose_continuous_full_oracle.py")


class DiagnoseContinuousFullOracleTest(unittest.TestCase):
    def test_separates_overlap_chain_from_read_graph_recovery(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(
                ">tx1 gene_id=g1\nAAACCCGGGTTT\n"
                ">tx2 gene_id=g1\nAAACCCTTTGGG\n"
            )
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">tx1_left\nAAACCCGG\n"
                ">tx1_right\nCCGGGTTT\n"
                ">tx2_partial\nAAACCCT\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            write_fastq(left, ["AAACCCGGGTTT", "AAACCCTTTGGG"] * 2)
            write_fastq(right, ["AAACCCGGGTTT", "AAACCCTTTGGG"] * 2)
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--truth",
                    str(truth),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "--dataset",
                    "synthetic",
                    "--tool",
                    "mintx",
                    "-k",
                    "3",
                ],
                check=True,
            )

            rows = {row["transcript"]: row for row in read_tsv(detail)}
            self.assertEqual(rows["tx1"]["exact_full_1record"], "0")
            self.assertEqual(rows["tx1"]["union_coverage"], "1")
            self.assertEqual(rows["tx1"]["best_overlap_chain_coverage"], "1")
            self.assertEqual(rows["tx1"]["diagnosis"], "overlap_chain_full")
            self.assertEqual(rows["tx2"]["read_dbg_exact_path"], "1")
            self.assertEqual(rows["tx2"]["read_dbg_full90"], "1")
            self.assertEqual(rows["tx2"]["diagnosis"], "read_graph_recovery")
            self.assertGreater(int(rows["tx1"]["isoform_unique_kmers"]), 0)
            self.assertEqual(rows["tx1"]["read_supported_isoform_unique_kmer_fraction"], "1")

            metrics = read_tsv(summary)[0]
            self.assertEqual(metrics["truth_transcripts"], "2")
            self.assertEqual(metrics["diagnosis_overlap_chain_full"], "1")
            self.assertEqual(metrics["diagnosis_read_graph_recovery"], "1")
            self.assertEqual(metrics["read_dbg_exact_path_recall"], "1")
            self.assertEqual(metrics["read_dbg_full90_recall"], "1")


def write_fastq(path: Path, sequences: list[str]) -> None:
    with path.open("w") as handle:
        for index, sequence in enumerate(sequences):
            handle.write(f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
