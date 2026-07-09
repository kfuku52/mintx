#!/usr/bin/env python3
"""Tests for summarize_component_path_quality.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_component_path_quality.py")


class SummarizeComponentPathQualityTest(unittest.TestCase):
    def test_extracts_header_signals_and_threshold_summary(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            per_record = root / "per_record.tsv"
            summary = root / "summary.tsv"
            features = root / "features.tsv"
            thresholds = root / "thresholds.tsv"
            assembly.write_text(
                ">MinTx_c2_g1_i1 len=100 unitigs=3 parts=1 bridge_edges=2 "
                "graph_fill_edges=0 min_bridge_support=20 bridge_support_sum=80 "
                "mean_cov=42.5 path=MinTx_u1,MinTx_u2\nAAAA\n"
                ">MinTx_c2_g1_i2 len=100 unitigs=3 parts=1 bridge_edges=2 "
                "graph_fill_edges=0 min_bridge_support=2 bridge_support_sum=40 "
                "mean_cov=30 path=source_sink_rescue:MinTx_u1,MinTx_u3|read_terminal_prefix=1\nAAAA\n"
            )
            write_tsv(
                per_record,
                [
                    row("MinTx_c2_g1_i1", "truth_contained", "1.0", "0.9"),
                    row("MinTx_c2_g1_i2", "uncontained", "0.7", "0.5"),
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--per-record",
                    str(per_record),
                    "--summary-out",
                    str(summary),
                    "--features-out",
                    str(features),
                    "--thresholds-out",
                    str(thresholds),
                ],
                check=True,
            )

            feature_rows = {row["record"]: row for row in read_tsv(features)}
            self.assertEqual(feature_rows["MinTx_c2_g1_i2"]["source_sink_rescue"], "1")
            self.assertEqual(feature_rows["MinTx_c2_g1_i2"]["read_terminal_prefix"], "1")
            self.assertEqual(feature_rows["MinTx_c2_g1_i2"]["path_tag"], "source_sink_rescue")
            groups = {row["group"]: row for row in read_tsv(summary)}
            self.assertEqual(groups["source_sink_rescue:1"]["uncontained"], "1")
            rules = {row["rule"]: row for row in read_tsv(thresholds)}
            self.assertEqual(rules["source_sink_rescue"]["drop_uncontained"], "1")
            self.assertEqual(rules["source_sink_rescue"]["drop_truth_contained"], "0")


def row(record: str, status: str, precision: str, coverage: str) -> dict[str, str]:
    return {
        "record": record,
        "length": "100",
        "status": status,
        "truth_kmer_precision": precision,
        "best_truth_kmer_coverage": coverage,
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fields = list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
