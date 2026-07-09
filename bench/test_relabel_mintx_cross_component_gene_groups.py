#!/usr/bin/env python3
"""Tests for relabel_mintx_cross_component_gene_groups.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("relabel_mintx_cross_component_gene_groups.py")


class RelabelMintxCrossComponentGeneGroupsTest(unittest.TestCase):
    def test_merges_cross_component_shared_seed_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            shared = "ACGT" * 12
            assembly.write_text(
                f">MinTx_c1_g1_i1 len=60\nAAAA{shared}CCCC\n"
                f">MinTx_c2_g1_i1 len=60\nTTTT{shared}GGGG\n"
                ">MinTx_c3_g1_i1 len=60\n" + ("GATTACA" * 8) + "\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--min-shared-seeds",
                    "1",
                    "--min-shared-seed-fraction",
                    "0.20",
                ],
                check=True,
            )

            text = out.read_text()
            self.assertIn(">MinTx_c1_g1_i1 len=60", text)
            self.assertIn(">MinTx_c1_g1_i2 len=60", text)
            self.assertIn(">MinTx_c3_g1_i1 len=60", text)
            rows = {row["metric"]: row["value"] for row in read_tsv(summary)}
            self.assertEqual(rows["input_records"], "3")
            self.assertEqual(rows["output_gene_groups"], "2")
            self.assertEqual(rows["merged_cross_component_groups"], "1")

    def test_preserves_same_component_split_by_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            seq = "ACGT" * 16
            assembly.write_text(
                f">MinTx_c1_g1_i1 len=64\n{seq}\n"
                f">MinTx_c1_g2_i1 len=64\n{seq}\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--min-shared-seeds",
                    "1",
                    "--min-shared-seed-fraction",
                    "0.20",
                ],
                check=True,
            )

            text = out.read_text()
            self.assertIn(">MinTx_c1_g1_i1 len=64", text)
            self.assertIn(">MinTx_c1_g2_i1 len=64", text)
            rows = {row["metric"]: row["value"] for row in read_tsv(summary)}
            self.assertEqual(rows["output_gene_groups"], "2")

    def test_merges_cross_component_terminal_overlap_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            overlap = "G" * 25
            assembly.write_text(
                f">MinTx_c1_g1_i1 len=33\nAAAA{overlap}\n"
                f">MinTx_c2_g1_i1 len=33\n{overlap}TTTT\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            text = out.read_text()
            self.assertIn(">MinTx_c1_g1_i1 len=33", text)
            self.assertIn(">MinTx_c1_g1_i2 len=33", text)
            rows = {row["metric"]: row["value"] for row in read_tsv(summary)}
            self.assertEqual(rows["output_gene_groups"], "1")
            self.assertEqual(rows["terminal_overlap_links"], "1")
            self.assertEqual(rows["intra_component_terminal_overlap_links"], "0")

    def test_merges_same_component_only_with_intra_terminal_overlap_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            overlap = "G" * 40
            assembly.write_text(
                f">MinTx_c1_g1_i1 len=44\nAAAA{overlap}\n"
                f">MinTx_c1_g2_i1 len=44\n{overlap}TTTT\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--intra-component-terminal-overlap-bases",
                    "40",
                ],
                check=True,
            )

            text = out.read_text()
            self.assertIn(">MinTx_c1_g1_i1 len=44", text)
            self.assertIn(">MinTx_c1_g1_i2 len=44", text)
            rows = {row["metric"]: row["value"] for row in read_tsv(summary)}
            self.assertEqual(rows["output_gene_groups"], "1")
            self.assertEqual(rows["terminal_overlap_links"], "0")
            self.assertEqual(rows["intra_component_terminal_overlap_links"], "1")

    def test_merges_cross_component_terminal_pair_supported_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1 len=28\nAAAACCCCGGGGTTTTAAAACCCC\n"
                ">MinTx_c2_g1_i1 len=28\nTTTTGGGGCCCCAAAATTTTGGGG\n"
            )
            left.write_text("@r1/1\nAAAACCCCGGGG\n+\n############\n")
            right.write_text("@r1/2\nTTTTGGGGCCCC\n+\n############\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--min-shared-seeds",
                    "100",
                    "--terminal-overlap-bases",
                    "100",
                    "--terminal-pair-left",
                    str(left),
                    "--terminal-pair-right",
                    str(right),
                    "--terminal-pair-anchor-bases",
                    "12",
                    "--terminal-pair-max-offset",
                    "0",
                    "--terminal-pair-min-support",
                    "1",
                ],
                check=True,
            )

            text = out.read_text()
            self.assertIn(">MinTx_c1_g1_i1 len=28", text)
            self.assertIn(">MinTx_c1_g1_i2 len=28", text)
            rows = {row["metric"]: row["value"] for row in read_tsv(summary)}
            self.assertEqual(rows["output_gene_groups"], "1")
            self.assertEqual(rows["terminal_pair_links"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
