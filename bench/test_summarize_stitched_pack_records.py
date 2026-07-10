#!/usr/bin/env python3
"""Tests for summarize_stitched_pack_records.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_stitched_pack_records.py")


class SummarizeStitchedPackRecordsTest(unittest.TestCase):
    def test_flags_stitched_record_with_multiple_truth_gene_kmer_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            truth = root / "truth.fa"
            per_record = root / "records.tsv"
            out = root / "stitched.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1 pair_graph_stitched_pack=1 stitch_member_count=2 "
                "stitch_overlap_edges=1 stitch_overlap_path_records=2\n"
                "AAAACCCCGGGGNNNNTTTTGGGGCCCC\n"
                ">MinTx_c2_g1_i1 pair_graph_stitched_pack=0\n"
                "AAAACCCCGGGG\n"
                ">MinTx_c2_g1_i2 exact_overlap_path=1 path_record_count=2\n"
                "ACGTACGTACGT\n"
                ">MinTx_c2_g1_i3 read_thread_path=1 path_record_count=2\n"
                "ACGTACGTACGT\n"
            )
            truth.write_text(
                ">g1_i1\nAAAACCCCGGGG\n"
                ">g2_i1\nTTTTGGGGCCCC\n"
                ">g3_i1\nACGTACGTACGT\n"
            )
            per_record.write_text(
                "record_id\toutput_gene\toutput_isoform\tassigned\ttruth_gene\t"
                "truth_transcript\trecord_kmer_fraction\ttranscript_kmer_fraction\t"
                "shared_kmers\n"
                "MinTx_c1_g1_i1\tMinTx_c1_g1\tMinTx_c1_g1_i1\t1\tg1\tg1_i1\t"
                "0.50000000\t1.00000000\t9\n"
                "MinTx_c2_g1_i1\tMinTx_c2_g1\tMinTx_c2_g1_i1\t1\tg1\tg1_i1\t"
                "1.00000000\t1.00000000\t9\n"
                "MinTx_c2_g1_i2\tMinTx_c2_g1\tMinTx_c2_g1_i2\t1\tg3\tg3_i1\t"
                "1.00000000\t1.00000000\t9\n"
                "MinTx_c2_g1_i3\tMinTx_c2_g1\tMinTx_c2_g1_i3\t1\tg3\tg3_i1\t"
                "1.00000000\t1.00000000\t9\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--truth",
                    str(truth),
                    "--per-record",
                    str(per_record),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-record-kmer-fraction",
                    "0.2",
                ],
                check=True,
            )

            rows = read_tsv(out)
            metrics = read_tsv(summary)[0]

        self.assertEqual(len(rows), 3)
        self.assertEqual(rows[0]["record_id"], "MinTx_c1_g1_i1")
        self.assertEqual(rows[0]["supported_truth_gene_count"], "2")
        self.assertEqual(rows[0]["kmer_multi_truth_gene"], "1")
        self.assertEqual(rows[1]["materialization_type"], "exact_overlap_path")
        self.assertEqual(rows[1]["stitch_member_count"], "2")
        self.assertEqual(rows[2]["materialization_type"], "read_thread_path")
        self.assertEqual(metrics["stitched_records"], "3")
        self.assertEqual(metrics["spacer_pack_records"], "1")
        self.assertEqual(metrics["exact_overlap_path_records"], "1")
        self.assertEqual(metrics["read_thread_path_records"], "1")
        self.assertEqual(metrics["kmer_multi_truth_gene_records"], "1")
        self.assertEqual(metrics["max_stitch_member_count"], "2")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
