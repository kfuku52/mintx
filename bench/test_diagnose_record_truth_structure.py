#!/usr/bin/env python3
"""Tests for diagnose_record_truth_structure.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("diagnose_record_truth_structure.py")


class DiagnoseRecordTruthStructureTest(unittest.TestCase):
    def test_classifies_high_kmer_nonexact_records(self) -> None:
        truth_seq = (
            "ACGTTGCAACGAGTTCGATCGTACGATCGGTTACGATGCACTGATCGTAGCTAGGCTAAC"
            "GATCGTTCAGTACGATCGATGCTAGTCAGT"
        )
        terminal_variant = truth_seq[:-1] + ("A" if truth_seq[-1] != "A" else "C")
        internal_variant = truth_seq[:45] + "TTTTTT" + truth_seq[51:]
        deletion_variant = truth_seq[:35] + truth_seq[65:]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(f">tx1\n{truth_seq}\n")
            assembly = root / "assembly.fa"
            assembly.write_text(
                f">MinTx_cp1\n{truth_seq[5:55]}\n"
                f">MinTx_cp2\n{terminal_variant}\n"
                f">MinTx_cp3\n{internal_variant}\n"
                f">MinTx_cp4\n{deletion_variant}\n"
            )
            joined = root / "confidence_truth.tsv"
            joined.write_text(
                "record_id\ttier\ttruth_status\ttruth_truth_kmer_precision\t"
                "truth_best_truth_kmer_transcript\ttruth_best_truth_kmer_coverage\t"
                "pair_consistency_rate\tlong_pair_rate\tfit_abundance_fraction\t"
                "fit_residual_fraction\tpatch_class\tpath\ttruth_hits\n"
                "MinTx_cp1\thard\ttruth_contained\t1\ttx1\t0.5\t10\t0\t0.5\t0.1\tplain\tp1\ttx1:5-55:+\n"
                "MinTx_cp2\tsoft\tuncontained\t0.99\ttx1\t0.99\t11\t0\t0.0\t0.2\tplain\tp2\t\n"
                "MinTx_cp3\tsoft\tuncontained\t0.95\ttx1\t0.95\t12\t0\t0.0\t0.3\tplain\tp3\t\n"
                "MinTx_cp4\tsoft\tuncontained\t1\ttx1\t0.70\t13\t0\t0.0\t0.4\tplain\tp4\t\n"
            )
            out = root / "structure.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--truth",
                    str(truth),
                    "--assembly",
                    str(assembly),
                    "--confidence-truth",
                    str(joined),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--min-truth-kmer-precision",
                    "0.9",
                ],
                check=True,
            )

            rows = {row["record_id"]: row for row in read_tsv(out)}
            self.assertEqual(rows["MinTx_cp1"]["structure_class"], "exact_truth_contained")
            self.assertEqual(rows["MinTx_cp1"]["left_truth_gap"], "5")
            self.assertEqual(rows["MinTx_cp1"]["alignment_blocks"], "1")
            self.assertEqual(
                rows["MinTx_cp2"]["structure_class"], "terminal_overhang_or_truncation"
            )
            self.assertEqual(rows["MinTx_cp2"]["missing_truth_side"], "none")
            self.assertEqual(rows["MinTx_cp3"]["internal_edit_bases"], "5")
            self.assertEqual(
                rows["MinTx_cp3"]["structure_class"], "near_full_internal_variant"
            )
            self.assertEqual(rows["MinTx_cp4"]["internal_gap_class"], "truth_deletion_like")
            self.assertEqual(rows["MinTx_cp4"]["max_internal_truth_gap_bases"], "30")
            self.assertEqual(rows["MinTx_cp4"]["large_internal_truth_gap_count"], "1")
            summary_classes = {
                (
                    row["truth_status"],
                    row["tier"],
                    row["structure_class"],
                    row["missing_truth_side"],
                    row["internal_gap_class"],
                )
                for row in read_tsv(summary)
            }
            self.assertIn(
                (
                    "uncontained",
                    "soft",
                    "terminal_overhang_or_truncation",
                    "none",
                    "no_internal_gap",
                ),
                summary_classes,
            )
            self.assertIn(
                (
                    "uncontained",
                    "soft",
                    "near_full_internal_variant",
                    "none",
                    "mixed_internal_gaps",
                ),
                summary_classes,
            )
            self.assertIn(
                (
                    "uncontained",
                    "soft",
                    "truth_fragment",
                    "none",
                    "truth_deletion_like",
                ),
                summary_classes,
            )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
