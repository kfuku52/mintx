#!/usr/bin/env python3
"""Tests for summarize_stitched_pack_safety_panel.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_stitched_pack_safety_panel.py")


class SummarizeStitchedPackSafetyPanelTest(unittest.TestCase):
    def test_panel_gate_fails_on_multi_truth_gene_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            safe = root / "safe.tsv"
            risky = root / "risky.tsv"
            out = root / "detail.tsv"
            summary = root / "summary.tsv"
            write_summary(
                safe,
                stitched_records=4,
                assigned=4,
                mean_tx_fraction="0.9",
                multi_gene=0,
                multi_tx=4,
            )
            write_summary(
                risky,
                stitched_records=2,
                assigned=2,
                mean_tx_fraction="0.6",
                multi_gene=1,
                multi_tx=2,
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    f"safe={safe}",
                    "--summary",
                    f"risky={risky}",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--max-multi-truth-gene-records",
                    "0",
                ],
                check=True,
            )

            detail_rows = {row["label"]: row for row in read_tsv(out)}
            metrics = read_tsv(summary)[0]

        self.assertEqual(detail_rows["safe"]["status"], "pass")
        self.assertEqual(detail_rows["risky"]["status"], "fail_multi_truth_gene_records")
        self.assertEqual(metrics["stitched_records"], "6")
        self.assertEqual(metrics["kmer_multi_truth_gene_records"], "1")
        self.assertEqual(metrics["failed_samples"], "risky")
        self.assertEqual(metrics["gate_pass"], "0")
        self.assertEqual(metrics["mean_transcript_kmer_fraction_weighted"], "0.8")


def write_summary(
    path: Path,
    stitched_records: int,
    assigned: int,
    mean_tx_fraction: str,
    multi_gene: int,
    multi_tx: int,
) -> None:
    fields = [
        "stitched_records",
        "assigned_stitched_records",
        "unassigned_stitched_records",
        "mean_record_kmer_fraction",
        "mean_transcript_kmer_fraction",
        "kmer_multi_truth_gene_records",
        "kmer_multi_truth_gene_record_fraction",
        "kmer_multi_truth_transcript_records",
        "kmer_multi_truth_transcript_record_fraction",
        "max_supported_truth_genes",
        "max_supported_truth_transcripts",
        "min_stitch_member_count",
        "max_stitch_member_count",
        "min_stitch_overlap_edges",
        "max_stitch_overlap_edges",
        "k",
        "min_record_kmer_fraction",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerow(
            {
                "stitched_records": str(stitched_records),
                "assigned_stitched_records": str(assigned),
                "unassigned_stitched_records": str(stitched_records - assigned),
                "mean_record_kmer_fraction": "1",
                "mean_transcript_kmer_fraction": mean_tx_fraction,
                "kmer_multi_truth_gene_records": str(multi_gene),
                "kmer_multi_truth_gene_record_fraction": str(multi_gene / stitched_records),
                "kmer_multi_truth_transcript_records": str(multi_tx),
                "kmer_multi_truth_transcript_record_fraction": str(multi_tx / stitched_records),
                "max_supported_truth_genes": "2" if multi_gene else "1",
                "max_supported_truth_transcripts": "3",
                "min_stitch_member_count": "2",
                "max_stitch_member_count": "3",
                "min_stitch_overlap_edges": "1",
                "max_stitch_overlap_edges": "2",
                "k": "25",
                "min_record_kmer_fraction": "0.05",
            }
        )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
