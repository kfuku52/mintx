#!/usr/bin/env python3
"""Tests for filter_source_sink_rescue_records.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("filter_source_sink_rescue_records.py")


class FilterSourceSinkRescueRecordsTest(unittest.TestCase):
    def test_keep_best_rescue_per_component(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1 len=100 bridge_support_sum=50 mean_cov=20 path=plain\nAAAA\n"
                ">MinTx_c1_g1_i2 len=100 bridge_support_sum=10 mean_cov=20 path=source_sink_rescue:weak\nCCCC\n"
                ">MinTx_c1_g1_i3 len=100 bridge_support_sum=30 mean_cov=20 path=source_sink_rescue:strong\nGGGG\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--rule",
                    "keep-best-rescue-per-component",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            text = out.read_text()
            self.assertIn("MinTx_c1_g1_i1", text)
            self.assertNotIn("MinTx_c1_g1_i2", text)
            self.assertIn("MinTx_c1_g1_i3", text)
            rows = {row["metric"]: row["value"] for row in read_tsv(summary)}
            self.assertEqual(rows["filtered_source_sink_rescue_records"], "1")

    def test_keep_best_rescue_per_prefix_family(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1 len=100 bridge_support_sum=50 mean_cov=20 path=plain\nAAAA\n"
                ">MinTx_c1_g1_i2 len=100 bridge_support_sum=10 mean_cov=20 path=source_sink_rescue:u1,u2,u3,u9\nCCCC\n"
                ">MinTx_c1_g1_i3 len=100 bridge_support_sum=30 mean_cov=20 path=source_sink_rescue:u1,u2,u3,u8\nGGGG\n"
                ">MinTx_c1_g1_i4 len=100 bridge_support_sum=5 mean_cov=20 path=source_sink_rescue:u4,u5,u6,u7\nTTTT\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--rule",
                    "keep-best-rescue-per-prefix3",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            text = out.read_text()
            self.assertNotIn("MinTx_c1_g1_i2", text)
            self.assertIn("MinTx_c1_g1_i3", text)
            self.assertIn("MinTx_c1_g1_i4", text)
            rows = {row["metric"]: row["value"] for row in read_tsv(summary)}
            self.assertEqual(rows["filtered_source_sink_rescue_records"], "1")

    def test_keep_best_rescue_per_suffix_family(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1 len=100 bridge_support_sum=50 mean_cov=20 path=plain\nAAAA\n"
                ">MinTx_c1_g1_i2 len=100 bridge_support_sum=10 mean_cov=20 path=source_sink_rescue:u1,u7,u2,u9\nCCCC\n"
                ">MinTx_c1_g1_i3 len=100 bridge_support_sum=30 mean_cov=20 path=source_sink_rescue:u3,u7,u2,u9\nGGGG\n"
                ">MinTx_c1_g1_i4 len=100 bridge_support_sum=5 mean_cov=20 path=source_sink_rescue:u4,u5,u6\nTTTT\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--rule",
                    "keep-best-rescue-per-suffix3",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            text = out.read_text()
            self.assertNotIn("MinTx_c1_g1_i2", text)
            self.assertIn("MinTx_c1_g1_i3", text)
            self.assertIn("MinTx_c1_g1_i4", text)
            rows = {row["metric"]: row["value"] for row in read_tsv(summary)}
            self.assertEqual(rows["filtered_source_sink_rescue_records"], "1")

    def test_keep_top2_prefix_diverse_rescue_per_suffix_family(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1 len=100 bridge_support_sum=50 mean_cov=20 path=plain\nAAAA\n"
                ">MinTx_c1_g1_i2 len=100 bridge_support_sum=40 mean_cov=20 path=source_sink_rescue:u1,u2,u3,z1,z2,z3\nCCCC\n"
                ">MinTx_c1_g1_i3 len=100 bridge_support_sum=30 mean_cov=20 path=source_sink_rescue:u1,u2,u3,z1,z2,z3\nGGGG\n"
                ">MinTx_c1_g1_i4 len=100 bridge_support_sum=20 mean_cov=20 path=source_sink_rescue:u4,u5,u6,z1,z2,z3\nTTTT\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--rule",
                    "keep-top2-prefix-diverse-rescue-per-suffix3",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            text = out.read_text()
            self.assertIn("MinTx_c1_g1_i2", text)
            self.assertNotIn("MinTx_c1_g1_i3", text)
            self.assertIn("MinTx_c1_g1_i4", text)
            rows = {row["metric"]: row["value"] for row in read_tsv(summary)}
            self.assertEqual(rows["filtered_source_sink_rescue_records"], "1")

    def test_keep_jaccard40_rescue_clusters_per_suffix_family(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1 len=100 bridge_support_sum=50 mean_cov=20 path=plain\nAAAA\n"
                ">MinTx_c1_g1_i2 len=100 bridge_support_sum=40 mean_cov=20 path=source_sink_rescue:u1,u2,u3,z1,z2,z3\nCCCC\n"
                ">MinTx_c1_g1_i3 len=100 bridge_support_sum=30 mean_cov=20 path=source_sink_rescue:u9,u2,u3,z1,z2,z3\nGGGG\n"
                ">MinTx_c1_g1_i4 len=100 bridge_support_sum=20 mean_cov=20 path=source_sink_rescue:x1,x2,x3,z1,z2,z3\nTTTT\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--rule",
                    "keep-jaccard40-rescue-clusters-per-suffix3",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            text = out.read_text()
            self.assertIn("MinTx_c1_g1_i2", text)
            self.assertNotIn("MinTx_c1_g1_i3", text)
            self.assertIn("MinTx_c1_g1_i4", text)
            rows = {row["metric"]: row["value"] for row in read_tsv(summary)}
            self.assertEqual(rows["filtered_source_sink_rescue_records"], "1")

    def test_keep_jaccard40_rescue_clusters_protects_prefix_family(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1 len=100 bridge_support_sum=50 mean_cov=20 path=plain\nAAAA\n"
                ">MinTx_c1_g1_i2 len=100 bridge_support_sum=40 mean_cov=20 path=source_sink_rescue:u1,u2,u3,z1,z2,z3\nCCCC\n"
                ">MinTx_c1_g1_i3 len=100 bridge_support_sum=30 mean_cov=20 path=source_sink_rescue:u9,u2,u3,z1,z2,z3\nGGGG\n"
                ">MinTx_c1_g1_i4 len=100 bridge_support_sum=20 mean_cov=20 path=source_sink_rescue:x1,x2,x3,z1,z2,z3\nTTTT\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--rule",
                    "keep-jaccard40-rescue-clusters-per-suffix3-protect-prefix3",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            text = out.read_text()
            self.assertIn("MinTx_c1_g1_i2", text)
            self.assertIn("MinTx_c1_g1_i3", text)
            self.assertIn("MinTx_c1_g1_i4", text)
            rows = {row["metric"]: row["value"] for row in read_tsv(summary)}
            self.assertEqual(rows["filtered_source_sink_rescue_records"], "0")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
