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
                "record_id\ttier\ttruth_status\tscore\tcomponent_id\tlen\t"
                "bridge_edges\tgraph_fill_edges\tgraph_fill_fraction\t"
                "min_bridge_support\tbridge_support_sum\tbridge_support_density\t"
                "junction_edges\tdirect_junction_pair_support_sum\t"
                "min_direct_junction_pair_support\tzero_direct_junction_pair_edges\t"
                "low_direct_junction_pair_edges\tspanning_junction_pair_support_sum\t"
                "min_spanning_junction_pair_support\tzero_spanning_junction_pair_edges\t"
                "low_spanning_junction_pair_edges\t"
                "exact_internal_delete_sources\t"
                "best_exact_internal_delete_source_record_id\t"
                "best_exact_internal_delete_source_target_records\t"
                "best_exact_internal_delete_source_target_abundance_fraction_sum\t"
                "exact_internal_delete_source_target_to_source_abundance_fraction_ratio\t"
                "exact_internal_delete_target_fraction_of_source_targets\t"
                "exact_internal_delete_source_target_abundance_fraction_rank\t"
                "max_exact_internal_delete_bases\t"
                "best_exact_internal_delete_anchor_bases\t"
                "best_exact_internal_delete_source_len\t"
                "best_exact_internal_delete_source_abundance\t"
                "best_exact_internal_delete_source_abundance_fraction\t"
                "exact_internal_delete_abundance_ratio\t"
                "exact_internal_delete_abundance_fraction_ratio\t"
                "best_exact_internal_delete_segment_kmers\t"
                "best_exact_internal_delete_segment_component_unique_kmers\t"
                "best_exact_internal_delete_segment_component_shared_kmers\t"
                "best_exact_internal_delete_segment_target_shared_kmers\t"
                "best_exact_internal_delete_segment_component_unique_fraction\t"
                "best_exact_internal_delete_segment_target_shared_fraction\t"
                "best_exact_internal_delete_segment_unitigs\t"
                "best_exact_internal_delete_segment_left_pair_support\t"
                "best_exact_internal_delete_segment_right_pair_support\t"
                "best_exact_internal_delete_segment_min_pair_support\t"
                "best_exact_internal_delete_segment_pair_support_sum\t"
                "best_exact_internal_delete_skip_pair_support\t"
                "exact_internal_delete_skip_to_segment_pair_support_ratio\t"
                "exact_internal_delete_fit_error\t"
                "exact_internal_delete_without_target_fit_error\t"
                "exact_internal_delete_without_source_fit_error\t"
                "exact_internal_delete_without_target_fit_error_ratio\t"
                "exact_internal_delete_without_source_fit_error_ratio\t"
                "exact_internal_delete_source_to_target_fit_error_ratio\t"
                "mean_cov\ttruth_truth_kmer_precision\t"
                "truth_best_truth_kmer_transcript\ttruth_best_truth_kmer_coverage\t"
                "pair_consistency_rate\tlong_pair_rate\tfit_abundance_fraction\t"
                "fit_residual_fraction\tpatch_class\tpath\ttruth_hits\n"
                "MinTx_cp1\thard\ttruth_contained\t100\t1\t50\t1\t0\t0\t1\t10\t10\t1\t3\t3\t0\t1\t8\t8\t0\t0\t0\tnone\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t20\t1\ttx1\t0.5\t10\t0\t0.5\t0.1\tplain\tp1\ttx1:5-55:+\n"
                "MinTx_cp2\tsoft\tuncontained\t90\t1\t99\t1\t0\t0\t1\t10\t10\t1\t0\t0\t1\t1\t0\t0\t1\t1\t1\tMinTx_cp1\t2\t0.6\t0.75\t0.333333\t2\t120\t90\t220\t10\t0.8\t0.1\t0.25\t30\t30\t0\t0\t1\t0\t1\t5\t7\t5\t12\t2\t0.166667\t1\t1\t10\t1\t10\t10\t20\t0.99\ttx1\t0.99\t11\t0\t0.0\t0.2\tplain\tp2\t\n"
                "MinTx_cp3\tsoft\tuncontained\t80\t1\t99\t1\t0\t0\t1\t10\t10\t1\t1\t1\t0\t1\t1\t1\t0\t1\t0\tnone\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t20\t0.95\ttx1\t0.95\t12\t0\t0.0\t0.3\tplain\tp3\t\n"
                "MinTx_cp4\tsoft\tuncontained\t70\t1\t69\t1\t0\t0\t1\t10\t10\t1\t0\t0\t1\t1\t0\t0\t1\t1\t1\tMinTx_cp1\t2\t0.6\t0.75\t0.666667\t1\t120\t90\t220\t10\t0.8\t0.1\t0.25\t30\t30\t0\t0\t1\t0\t1\t5\t7\t5\t12\t2\t0.166667\t1\t1\t10\t1\t10\t10\t20\t1\ttx1\t0.70\t13\t0\t0.0\t0.4\tplain\tp4\t\n"
            )
            out = root / "structure.tsv"
            summary = root / "summary.tsv"
            filter_summary = root / "filter_summary.tsv"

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
                    "--filter-summary-out",
                    str(filter_summary),
                    "--min-truth-kmer-precision",
                    "0.9",
                ],
                check=True,
            )

            rows = {row["record_id"]: row for row in read_tsv(out)}
            self.assertEqual(rows["MinTx_cp1"]["structure_class"], "exact_truth_contained")
            self.assertEqual(rows["MinTx_cp1"]["score"], "100")
            self.assertEqual(rows["MinTx_cp1"]["bridge_support_density"], "10")
            self.assertEqual(rows["MinTx_cp1"]["spanning_junction_pair_support_sum"], "8")
            self.assertEqual(rows["MinTx_cp2"]["max_exact_internal_delete_bases"], "120")
            self.assertEqual(
                rows["MinTx_cp2"]["best_exact_internal_delete_source_record_id"],
                "MinTx_cp1",
            )
            self.assertEqual(
                rows["MinTx_cp2"]["best_exact_internal_delete_source_target_records"],
                "2",
            )
            self.assertEqual(
                rows["MinTx_cp2"]["exact_internal_delete_target_fraction_of_source_targets"],
                "0.333333",
            )
            self.assertEqual(
                rows["MinTx_cp2"][
                    "best_exact_internal_delete_segment_component_unique_fraction"
                ],
                "1",
            )
            self.assertEqual(
                rows["MinTx_cp2"]["best_exact_internal_delete_segment_min_pair_support"],
                "5",
            )
            self.assertEqual(
                rows["MinTx_cp2"]["exact_internal_delete_source_to_target_fit_error_ratio"],
                "10",
            )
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
            filter_rows = read_tsv(filter_summary)
            targeted = next(
                row
                for row in filter_rows
                if row["filter"]
                == "any:fit_abundance_fraction<=0.0+fit_residual_fraction>=0.35"
            )
            self.assertEqual(targeted["target_records"], "1")
            self.assertEqual(targeted["dropped_target_records"], "1")
            self.assertEqual(targeted["dropped_truth_supported_records"], "0")
            self.assertEqual(targeted["dropped_other_uncontained_records"], "0")
            self.assertEqual(targeted["drop_precision"], "1")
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
