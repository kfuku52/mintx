#!/usr/bin/env python3
"""Tests for summarize_boundary_join_candidates.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_boundary_join_candidates.py")


class SummarizeBoundaryJoinCandidatesTest(unittest.TestCase):
    def test_summarizes_abundance_threshold_retention(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidates.fa"
            candidates.write_text(
                ">bj1 len=100 path=a|boundary_join:novel=0,pair_frac=1.2,long_frac=3.0|"
                "boundary_join_evidence:fit=0.2,abundance=12,abundance_fraction=0.5,"
                "score=18,cross_max=9,cross_sum=11|boundary_join_candidate_status=accepted\n"
                "AAAA\n"
                ">bj2 len=90 path=b|boundary_join:novel=1,pair_frac=1.0,long_frac=2.5|"
                "boundary_join_evidence:fit=0.1,abundance=2,abundance_fraction=0.05,"
                "score=7,cross_max=4,cross_sum=5|boundary_join_effect:"
                "effect_same_component_records=3,effect_max_shared_bases=72,"
                "effect_max_shared_fraction=0.8,effect_prefix_bases=50,"
                "effect_suffix_bases=40,effect_prefix_suffix_span_bases=90,"
                "effect_prefix_suffix_overlap_bases=0|"
                "boundary_join_candidate_status=no_containment_rejected\n"
                "CCCC\n"
                ">bj3 len=80 bridge_edges=2 graph_fill_edges=0 path=c|"
                "boundary_join_rescue:rescue_eligible=false,"
                "rescue_reason=graph_fill_absent;score_below_min|"
                "boundary_join_candidate_status=fit_rejected\n"
                "GGGG\n"
                ">bj4 len=70 path=d|boundary_join:novel=0,pair_frac=0,long_frac=0|"
                "boundary_join_existing_container:container_idx=7,container_start=12,"
                "container_len=140,container_left_overhang=12,"
                "container_right_overhang=58,container_relation=internal,"
                "container_fraction=0.5,"
                "container_component_match=true,container_bridge_support_sum=33,"
                "container_graph_fill_fraction=0.25,container_mean_cov=9.5|"
                "boundary_join_candidate_status=existing_contained_rejected\n"
                "TTTT\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tstatus\ttruth_kmer_precision\tbest_truth_kmer_coverage\t"
                "best_truth_record_kmer_fraction\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\n"
                "bj1\ttruth_contained\t1.0\t1.0\t1.0\t0\t0\n"
                "bj2\tuncontained\t0.8\t0.2\t0.8\t3\t0\n"
                "bj3\tuncontained\t0.0\t0.0\t0.0\t10\t0\n"
                "bj4\ttruth_contained\t1.0\t0.5\t0.5\t0\t0\n"
            )
            summary = root / "summary.tsv"
            records = root / "records.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"smoke={candidates}",
                    "--out",
                    str(summary),
                    "--records-out",
                    str(records),
                    "--per-record",
                    str(per_record),
                    "--threshold",
                    "0",
                    "--threshold",
                    "0.1",
                ],
                check=True,
            )

            rows = {row["threshold"]: row for row in read_tsv(summary)}
            self.assertEqual(rows["0"]["records"], "4")
            self.assertEqual(rows["0"]["kept_records"], "4")
            self.assertEqual(rows["0.1"]["kept_records"], "1")
            self.assertEqual(rows["0.1"]["kept_positive_records"], "1")
            self.assertEqual(rows["0.1"]["positive_recall"], "1")
            self.assertEqual(rows["0.1"]["dropped_rejected_records"], "3")
            self.assertEqual(rows["0.1"]["rejected_drop_rate"], "1")
            self.assertEqual(rows["0.1"]["accepted_kept"], "1")
            self.assertEqual(rows["0.1"]["fit_rejected_dropped"], "1")
            self.assertEqual(rows["0.1"]["existing_contained_rejected_dropped"], "1")
            self.assertEqual(rows["0.1"]["truth_supported_records"], "2")
            self.assertEqual(rows["0.1"]["kept_truth_supported_records"], "1")
            self.assertEqual(rows["0.1"]["truth_supported_recall"], "0.5")
            self.assertEqual(rows["0.1"]["truth_uncontained_records"], "2")
            self.assertEqual(rows["0.1"]["dropped_truth_uncontained_records"], "2")
            self.assertEqual(rows["0.1"]["truth_uncontained_drop_rate"], "1")
            self.assertEqual(rows["0"]["consolidating_records"], "1")
            self.assertEqual(rows["0"]["kept_consolidating_records"], "1")
            record_rows = {row["record"]: row for row in read_tsv(records)}
            self.assertEqual(record_rows["bj4"]["container_idx"], "7")
            self.assertEqual(record_rows["bj4"]["container_start"], "12")
            self.assertEqual(record_rows["bj4"]["container_len"], "140")
            self.assertEqual(record_rows["bj4"]["container_left_overhang"], "12")
            self.assertEqual(record_rows["bj4"]["container_right_overhang"], "58")
            self.assertEqual(record_rows["bj4"]["container_relation"], "internal")
            self.assertEqual(record_rows["bj4"]["container_fraction"], "0.5")
            self.assertEqual(record_rows["bj4"]["container_component_match"], "true")
            self.assertEqual(record_rows["bj4"]["container_bridge_support_sum"], "33")
            self.assertEqual(record_rows["bj4"]["container_graph_fill_fraction"], "0.25")
            self.assertEqual(record_rows["bj4"]["container_mean_cov"], "9.5")
            self.assertEqual(rows["0"]["existing_container_records"], "1")
            self.assertEqual(rows["0"]["existing_container_same_component_records"], "1")
            self.assertEqual(rows["0"]["existing_container_internal_records"], "1")
            self.assertEqual(rows["0"]["existing_container_left_overhang_records"], "1")
            self.assertEqual(rows["0"]["existing_container_right_overhang_records"], "1")
            self.assertEqual(rows["0"]["non_existing_container_records"], "3")
            self.assertEqual(rows["0"]["kept_non_existing_container_records"], "3")
            self.assertEqual(rows["0"]["truth_supported_non_existing_container_records"], "1")
            self.assertEqual(
                rows["0"]["kept_truth_supported_non_existing_container_records"],
                "1",
            )
            self.assertEqual(rows["0"]["truth_uncontained_non_existing_container_records"], "2")
            self.assertEqual(
                rows["0"]["truth_uncontained_non_existing_container_drop_rate"],
                "0",
            )
            self.assertEqual(rows["0.1"]["non_existing_container_records"], "3")
            self.assertEqual(rows["0.1"]["kept_non_existing_container_records"], "1")
            self.assertEqual(
                rows["0.1"]["dropped_non_existing_container_records"],
                "2",
            )
            self.assertEqual(
                rows["0.1"]["kept_truth_supported_non_existing_container_records"],
                "1",
            )
            self.assertEqual(
                rows["0.1"]["dropped_truth_uncontained_non_existing_container_records"],
                "2",
            )
            self.assertEqual(
                rows["0.1"]["truth_uncontained_non_existing_container_drop_rate"],
                "1",
            )
            self.assertEqual(rows["0"]["consolidating_recall"], "1")
            self.assertEqual(rows["0.1"]["consolidating_records"], "1")
            self.assertEqual(rows["0.1"]["kept_consolidating_records"], "0")
            self.assertEqual(rows["0.1"]["dropped_consolidating_records"], "1")
            self.assertEqual(rows["0.1"]["consolidating_recall"], "0")
            self.assertEqual(rows["0.1"]["rejected_consolidating_records"], "1")
            self.assertEqual(rows["0.1"]["dropped_rejected_consolidating_records"], "1")
            self.assertEqual(rows["0.1"]["rejected_consolidating_drop_rate"], "1")
            self.assertEqual(rows["0.1"]["truth_uncontained_consolidating_records"], "1")
            self.assertEqual(rows["0.1"]["dropped_truth_uncontained_consolidating_records"], "1")
            self.assertEqual(rows["0.1"]["truth_uncontained_consolidating_drop_rate"], "1")

            parsed = {row["record"]: row for row in read_tsv(records)}
            self.assertEqual(parsed["bj1"]["status"], "accepted")
            self.assertEqual(parsed["bj1"]["status_class"], "positive")
            self.assertEqual(parsed["bj1"]["truth_status"], "truth_contained")
            self.assertEqual(parsed["bj1"]["truth_class"], "truth_supported")
            self.assertEqual(parsed["bj1"]["abundance_fraction"], "0.5")
            self.assertEqual(parsed["bj1"]["fit"], "0.2")
            self.assertEqual(parsed["bj2"]["status_class"], "rejected")
            self.assertEqual(parsed["bj2"]["truth_status"], "uncontained")
            self.assertEqual(parsed["bj2"]["truth_class"], "truth_uncontained")
            self.assertEqual(parsed["bj2"]["effect_same_component_records"], "3")
            self.assertEqual(parsed["bj2"]["effect_max_shared_bases"], "72")
            self.assertEqual(parsed["bj2"]["effect_max_shared_fraction"], "0.8")
            self.assertEqual(parsed["bj2"]["effect_prefix_suffix_span_bases"], "90")
            self.assertEqual(parsed["bj3"]["rescue_eligible"], "false")
            self.assertEqual(
                parsed["bj3"]["rescue_reason"],
                "graph_fill_absent;score_below_min",
            )
            self.assertEqual(parsed["bj3"]["bridge_edges"], "2")
            self.assertEqual(parsed["bj3"]["graph_fill_edges"], "0")

    def test_label_specific_per_record_truth(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            seed43_candidates = root / "seed43.fa"
            seed47_candidates = root / "seed47.fa"
            seed43_candidates.write_text(
                ">bj1 len=100 boundary_join_evidence:abundance_fraction=0.2|"
                "boundary_join_candidate_status=no_containment_rejected\nAAAA\n"
            )
            seed47_candidates.write_text(
                ">bj1 len=100 boundary_join_evidence:abundance_fraction=0.3|"
                "boundary_join_candidate_status=rescued\nCCCC\n"
            )
            seed43_truth = root / "seed43.per_record.tsv"
            seed47_truth = root / "seed47.per_record.tsv"
            seed43_truth.write_text(
                "record\tstatus\ttruth_kmer_precision\tbest_truth_kmer_coverage\t"
                "best_truth_record_kmer_fraction\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\n"
                "bj1\tuncontained\t1.0\t0.6\t0.9\t0\t1\n"
            )
            seed47_truth.write_text(
                "record\tstatus\ttruth_kmer_precision\tbest_truth_kmer_coverage\t"
                "best_truth_record_kmer_fraction\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\n"
                "bj1\ttruth_contained\t1.0\t1.0\t1.0\t0\t0\n"
            )
            summary = root / "summary.tsv"
            records = root / "records.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"seed43={seed43_candidates}",
                    f"seed47={seed47_candidates}",
                    "--out",
                    str(summary),
                    "--records-out",
                    str(records),
                    "--per-record",
                    f"seed43={seed43_truth}",
                    "--per-record",
                    f"seed47={seed47_truth}",
                    "--threshold",
                    "0",
                ],
                check=True,
            )

            parsed = {(row["label"], row["record"]): row for row in read_tsv(records)}
            self.assertEqual(parsed[("seed43", "bj1")]["truth_status"], "uncontained")
            self.assertEqual(parsed[("seed43", "bj1")]["truth_class"], "truth_uncontained")
            self.assertEqual(parsed[("seed47", "bj1")]["truth_status"], "truth_contained")
            self.assertEqual(parsed[("seed47", "bj1")]["truth_class"], "truth_supported")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
