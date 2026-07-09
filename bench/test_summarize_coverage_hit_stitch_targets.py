#!/usr/bin/env python3
"""Tests for summarize_coverage_hit_stitch_targets.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_coverage_hit_stitch_targets.py")


class SummarizeCoverageHitStitchTargetsTest(unittest.TestCase):
    def test_reports_near_threshold_transcripts_only(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            coverage = root / "coverage.tsv"
            out = root / "targets.tsv"
            write_tsv(
                coverage,
                [
                    {
                        "output_gene": "MinTx_c1_g1",
                        "records": "3",
                        "record_ids": "r1,r2,r3",
                        "supported_transcripts": "tx1",
                        "supported_genes": "g1",
                        "top_transcript_fractions": "tx1:0.99:100;tx2:0.944:94;tx3:0.88:88",
                        "top_transcript_gaps": (
                            "tx1:left=0:right=0:internal=0:covered_runs=1;"
                            "tx2:left=1:right=2:internal=3:covered_runs=2:internal_spans=5-7"
                        ),
                        "contributing_records": "tx1:r1;tx2:r1,r2",
                        "top_transcript_contributing_records": "tx1:r1;tx2:r1,r2;tx3:r3",
                    },
                    {
                        "output_gene": "MinTx_c2_g1",
                        "records": "2",
                        "record_ids": "r4,r5",
                        "supported_transcripts": "tx4,tx5",
                        "supported_genes": "g2",
                        "top_transcript_fractions": "tx4:0.97:97;tx5:0.95:95",
                        "top_transcript_gaps": "tx4:left=0:right=0:internal=0:covered_runs=1",
                        "contributing_records": "tx4:r4;tx5:r5",
                    },
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--coverage-hit",
                    str(coverage),
                    "--out",
                    str(out),
                    "--target-fraction",
                    "0.95",
                    "--near-fraction",
                    "0.90",
                    "-k",
                    "4",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["source"], "coverage")
            self.assertEqual(rows[0]["output_gene"], "MinTx_c1_g1")
            self.assertEqual(rows[0]["near_target_transcripts"], "tx2")
            self.assertEqual(rows[0]["near_target_count"], "1")
            self.assertEqual(rows[0]["min_near_fraction"], "0.944")
            self.assertEqual(rows[0]["max_missing_fraction"], "0.006")
            self.assertEqual(rows[0]["near_target_left_missing_kmers"], "1")
            self.assertEqual(rows[0]["near_target_right_missing_kmers"], "2")
            self.assertEqual(rows[0]["near_target_internal_missing_kmers"], "3")
            self.assertEqual(rows[0]["near_target_covered_runs"], "2")
            self.assertEqual(rows[0]["near_target_internal_missing_spans"], "tx2:5-7")
            self.assertEqual(rows[0]["near_target_main_internal_spans"], "tx2:5-7")
            self.assertEqual(rows[0]["near_target_main_internal_kmers"], "3")
            self.assertEqual(rows[0]["near_target_bridge_patch_bases"], "6")
            self.assertEqual(rows[0]["recommended_action"], "internal_bridge_or_patch")
            self.assertEqual(rows[0]["near_target_contributing_records"], "tx2:r1,r2")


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
