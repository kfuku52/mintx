#!/usr/bin/env python3
"""Tests for summarize_rescue_prefix_family_pairs.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_rescue_prefix_family_pairs.py")


class SummarizeRescuePrefixFamilyPairsTest(unittest.TestCase):
    def test_reports_pairwise_path_similarity_with_truth_labels(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            gene = root / "gene.tsv"
            pairs_out = root / "pairs.tsv"
            summary_out = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1 len=100 bridge_support_sum=20 mean_cov=10 "
                "path=source_sink_rescue:u1,u2,u3,u4,u5\nAAAA\n"
                ">MinTx_c1_g1_i2 len=90 bridge_support_sum=18 mean_cov=9 "
                "path=source_sink_rescue:u9,u2,u3,u4,u5\nAAAA\n"
                ">MinTx_c1_g1_i3 len=80 bridge_support_sum=5 mean_cov=8 "
                "path=source_sink_rescue:x1,x2,u3,u4,u5\nAAAA\n"
                ">MinTx_c2_g1_i1 len=70 bridge_support_sum=3 mean_cov=2 "
                "path=source_sink_rescue:z1,z2,z3\nAAAA\n"
            )
            write_tsv(
                gene,
                [
                    {"record_id": "MinTx_c1_g1_i1", "truth_gene": "g1", "truth_transcript": "g1_i1"},
                    {"record_id": "MinTx_c1_g1_i2", "truth_gene": "g1", "truth_transcript": "g1_i1"},
                    {"record_id": "MinTx_c1_g1_i3", "truth_gene": "g1", "truth_transcript": "g1_i2"},
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--gene-per-record",
                    str(gene),
                    "--seed",
                    "toy",
                    "--pairs-out",
                    str(pairs_out),
                    "--summary-out",
                    str(summary_out),
                ],
                check=True,
            )

            pairs = read_tsv(pairs_out)
            self.assertEqual(len(pairs), 3)
            first = pairs[0]
            self.assertEqual(first["same_truth_transcript"], "1")
            self.assertEqual(first["shared_ordered_suffix"], "4")
            self.assertEqual(first["shared_unitigs"], "4")
            self.assertEqual(first["union_unitigs"], "6")
            summary = read_tsv(summary_out)
            self.assertEqual(len(summary), 1)
            self.assertEqual(summary[0]["seed"], "toy")
            self.assertEqual(summary[0]["rescue_records"], "3")
            self.assertEqual(summary[0]["same_truth_pairs"], "1")
            self.assertEqual(summary[0]["different_truth_pairs"], "2")


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fields = list(dict.fromkeys(field for row in rows for field in row))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
