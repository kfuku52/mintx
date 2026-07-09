#!/usr/bin/env python3
"""Tests for summarize_coverage_hit_pack_pair_support.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_coverage_hit_pack_pair_support.py")


class SummarizeCoverageHitPackPairSupportTest(unittest.TestCase):
    def test_reports_connected_pack_pair_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            coverage = root / "coverage.tsv"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGG\n"
                ">MinTx_c1_g1_i2\nTTTTGGGGCCCC\n"
                ">MinTx_c1_g1_i3\nCCCCAAAATTTT\n"
            )
            write_tsv(
                coverage,
                [
                    {
                        "supported_transcript_min_cover_record_ids": (
                            "tx1:MinTx_c1_g1_i1,MinTx_c1_g1_i2,MinTx_c1_g1_i3"
                        )
                    }
                ],
            )
            left.write_text(
                "@r1/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@r2/1\nTTTTGGGG\n+\nFFFFFFFF\n"
            )
            right.write_text(
                "@r1/2\nTTTTGGGG\n+\nFFFFFFFF\n"
                "@r2/2\nCCCCAAAA\n+\nFFFFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--coverage-hit",
                    str(coverage),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "2",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            summary_row = read_tsv(summary)[0]

        self.assertEqual(row["linked_record_pairs"], "2")
        self.assertEqual(row["support_graph_connected"], "1")
        self.assertEqual(row["support_components"], "1")
        self.assertEqual(row["total_pair_link_reads"], "4")
        self.assertEqual(row["min_linked_pair_reads"], "2")
        self.assertEqual(summary_row["connected_pack_rows"], "1")

    def test_reports_disconnected_without_pair_links(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            coverage = root / "coverage.tsv"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGG\n"
                ">MinTx_c1_g1_i2\nTTTTGGGGCCCC\n"
            )
            write_tsv(
                coverage,
                [
                    {
                        "supported_transcript_min_cover_record_ids": (
                            "tx1:MinTx_c1_g1_i1,MinTx_c1_g1_i2"
                        )
                    }
                ],
            )
            left.write_text("@r1/1\nAAAACCCC\n+\nFFFFFFFF\n")
            right.write_text("@r1/2\nAAAACCCC\n+\nFFFFFFFF\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--coverage-hit",
                    str(coverage),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "2",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            summary_row = read_tsv(summary)[0]

        self.assertEqual(row["linked_record_pairs"], "0")
        self.assertEqual(row["support_graph_connected"], "0")
        self.assertEqual(row["support_components"], "2")
        self.assertEqual(summary_row["connected_pack_rows"], "0")


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fields: list[str] = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
