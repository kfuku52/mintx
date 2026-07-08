#!/usr/bin/env python3
"""Tests for summarize_kmer_exact_block_trim_features.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_kmer_exact_block_trim_features.py")


class SummarizeKmerExactBlockTrimFeaturesTest(unittest.TestCase):
    def test_reports_read_kmer_and_calibration_features(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            per_tx = root / "per_transcript.tsv"
            per_record = root / "per_record.tsv"
            out = root / "features.tsv"

            assembly.write_text(">source\nTTAAAACC\n>near\nAAAACC\n")
            reads.write_text(
                "@r1\nAAAACC\n+\nIIIIII\n"
                "@r2\nAAAACC\n+\nIIIIII\n"
                "@r3\nTTAAAA\n+\nIIIIII\n"
            )
            per_tx.write_text(
                "\t".join(
                    [
                        "transcript",
                        "status",
                        "best_kmer_record",
                        "best_kmer_record_exact_block_transcript_fraction",
                        "best_kmer_record_exact_block_record_fraction",
                        "best_kmer_record_trim_left_bases",
                        "best_kmer_record_trim_right_bases",
                        "best_kmer_record_truth_left_gap_bases",
                        "best_kmer_record_truth_right_gap_bases",
                        "best_kmer_record_exact_block_bases",
                    ]
                )
                + "\n"
                + "\t".join(["tx1", "partial", "source", "0.95", "0.92", "2", "0", "0", "0", "6"])
                + "\n"
            )
            per_record.write_text(
                "\t".join(
                    [
                        "output_id",
                        "status",
                        "truth_kmer_precision",
                        "novel_kmers",
                        "best_truth_kmer_coverage",
                    ]
                )
                + "\n"
                + "\t".join(["source", "uncontained", "0.875", "1", "0.95"])
                + "\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--per-transcript",
                    str(per_tx),
                    "--left",
                    str(reads),
                    "--per-record",
                    str(per_record),
                    "--out",
                    str(out),
                    "--k",
                    "3",
                    "--window-bases",
                    "4",
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["source_record"], "source")
            self.assertEqual(row["selected_by_oracle_gate"], "1")
            self.assertEqual(row["left_trim_read_kmer_mean"], "0")
            self.assertGreater(float(row["left_next_read_kmer_mean"]), 0.0)
            self.assertEqual(row["best_other_record"], "near")
            self.assertEqual(row["record_status"], "uncontained")
            self.assertEqual(row["record_novel_kmers"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
