#!/usr/bin/env python3
"""Tests for build_multi_hit_gene_isoform_leaderboard.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("build_multi_hit_gene_isoform_leaderboard.py")


class BuildMultiHitGeneIsoformLeaderboardTest(unittest.TestCase):
    def test_evaluates_manifest_and_preserves_summary_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            assembly = root / "mintx.fa"
            summary = root / "summary.tsv"
            manifest = root / "manifest.tsv"
            combined = root / "combined.tsv"
            leaderboard = root / "leaderboard.tsv"
            write_text(
                truth,
                ">tx1 gene_id=geneA\nACGTACGTACGTACGTACGTACGTACGTACGT\n"
                ">tx2 gene_id=geneA\nTGCATGCATGCATGCATGCATGCATGCATGCA\n"
                ">tx3 gene_id=geneB\nAAAACCCCGGGGTTTTAAAACCCCGGGGTTTT\n",
            )
            write_text(
                assembly,
                ">MinTx_c0_g1_i1\nACGTACGTACGTACGTACGTACGTACGTACGT\n"
                ">MinTx_c0_g1_i2\nTGCATGCATGCATGCATGCATGCATGCATGCA\n"
                ">MinTx_c1_g1_i1\nAAAACCCCGGGGTTTTAAAACCCCGGGGTTTT\n",
            )
            write_tsv(
                summary,
                [
                    {
                        "dataset": "toy",
                        "tool": "mintx",
                        "status": "ok",
                        "seconds": "1.25",
                        "peak_rss_bytes": "4096",
                        "assembly": str(assembly),
                    }
                ],
            )
            write_tsv(
                manifest,
                [
                    {
                        "dataset": "toy",
                        "tool": "mintx",
                        "truth": str(truth),
                        "assembly": str(assembly),
                        "summary": str(summary),
                    }
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--manifest",
                    str(manifest),
                    "--outdir",
                    str(root / "eval"),
                    "--summary-out",
                    str(combined),
                    "--leaderboard-out",
                    str(leaderboard),
                    "-k",
                    "5",
                ],
                check=True,
            )

            rows = read_tsv(combined)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["seconds"], "1.25")
            self.assertEqual(rows[0]["peak_rss_bytes"], "4096")
            self.assertEqual(rows[0]["eval_gene_isoform_status"], "ok")
            coverage_diag = Path(rows[0]["eval_gene_isoform_coverage_hit_diagnostics"])
            self.assertTrue(coverage_diag.exists())
            self.assertEqual(
                rows[0]["eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall"],
                "1.0",
            )
            coverage_rows = read_tsv(coverage_diag)
            self.assertEqual(coverage_rows[0]["output_gene"], "MinTx_c0_g1")
            self.assertEqual(coverage_rows[0]["supported_genes"], "geneA")
            ranked = {row["tool_label"]: row for row in read_tsv(leaderboard)}
            self.assertEqual(ranked["mintx"]["groups"], "1")
            self.assertEqual(
                ranked["mintx"]["mean_eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall"],
                "1",
            )


def write_text(path: Path, text: str) -> None:
    path.write_text(text)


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
