#!/usr/bin/env python3
"""Tests for materialize_kmer_exact_block_trims.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_kmer_exact_block_trims.py")


class MaterializeKmerExactBlockTrimsTest(unittest.TestCase):
    def test_appends_selected_exact_block_trim_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            per_tx = root / "per_transcript.tsv"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            assembly.write_text(">source\nTTAAAACC\n>other\nGGGG\n")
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
                + "\t".join(
                    [
                        "tx1",
                        "partial",
                        "source",
                        "0.95",
                        "0.75",
                        "2",
                        "2",
                        "0",
                        "5",
                        "4",
                    ]
                )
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
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--min-record-fraction",
                    "0.7",
                ],
                check=True,
            )

            fasta = out.read_text()
            self.assertIn(">source\nTTAAAACC\n", fasta)
            self.assertIn(
                ">kmer_exact_block_trim|source=source|transcript=tx1|left=2|right=2|block=4\nAAAA\n",
                fasta,
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["appended_records"], "1")
            self.assertEqual(summary_row["appended_bases"], "4")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
