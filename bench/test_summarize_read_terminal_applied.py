#!/usr/bin/env python3
"""Tests for summarize_read_terminal_applied.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_read_terminal_applied.py")


class SummarizeReadTerminalAppliedTest(unittest.TestCase):
    def test_summarizes_applied_steps_and_truth_annotations(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "applied.tsv"
            applied.write_text(
                "record_idx\trecord_path\tcomponent_id\tstep\tside\toverlap\t"
                "compatible_support\tconflicts\tsource_bases\textension_bases\t"
                "raw_trimmed_bases\traw_status\tnovel_kmer_fraction\t"
                "introduced_kmers\tintroduced_novel_kmers\t"
                "introduced_novel_kmer_fraction\tnovelty_status\t"
                "applied_prefix_bases_before\tapplied_suffix_bases_before\t"
                "source_min_bridge_support\tsource_bridge_support_sum\t"
                "source_mean_cov\textension_sequence\tsequence_after\n"
                "1\tpathA\t7\t1\tprefix\t20\t2\t0\t100\t3\t0\t"
                "guaranteed\t0.1\t5\t3\t0.6\tsource_local_pass\t0\t0\t"
                "12\t30\t4.5\tAAA\tAAACCC\n"
                "1\tpathA\t7\t2\tprefix\t23\t2\t0\t103\t2\t0\t"
                "guaranteed\t0.2\t6\t6\t1.0\tsource_local_pass\t3\t0\t"
                "12\t30\t4.5\tTT\tTTAAACCC\n"
                "2\tpathB\t8\t1\tsuffix\t18\t3\t1\t90\t1\t0\t"
                "recounted\t0.3\t4\t4\t1.0\tglobal_pass\t0\t0\t"
                "0\t0\t9.0\tG\tGGTA\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\thits\n"
                "sample_rta1\t6\ttruth_contained\t1.0\t0\t0\ttruthA\t0.4\t1.0\t"
                "truthA:2-8:+\n"
                "sample_rta2\t8\ttruth_contained\t1.0\t0\t0\ttruthA\t0.7\t1.0\t"
                "truthA:1-9:+\n"
                "sample_rta3\t4\tuncontained\t0.5\t2\t1\ttruthB\t0.2\t0.5\t\n"
            )
            truth = root / "truth.fa"
            truth.write_text(">truthA\nNNTTAAACCCGG\n>truthB\nAAAATTTTAAAA\n")
            summary = root / "summary.tsv"
            records = root / "records.tsv"
            fasta = root / "applied.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={applied}",
                    "--out",
                    str(summary),
                    "--records-out",
                    str(records),
                    "--applied-fasta-out",
                    str(fasta),
                    "--per-record",
                    f"sample={per_record}",
                    "--truth",
                    f"sample={truth}",
                ],
                check=True,
            )

            summary_rows = read_tsv(summary)
            self.assertEqual(len(summary_rows), 1)
            row = summary_rows[0]
            self.assertEqual(row["rows"], "3")
            self.assertEqual(row["records"], "2")
            self.assertEqual(row["prefix_rows"], "2")
            self.assertEqual(row["suffix_rows"], "1")
            self.assertEqual(row["final_step_rows"], "2")
            self.assertEqual(row["source_local_pass_rows"], "2")
            self.assertEqual(row["global_pass_rows"], "1")
            self.assertEqual(row["raw_guaranteed_rows"], "2")
            self.assertEqual(row["raw_recounted_rows"], "1")
            self.assertEqual(row["extension_bases_sum"], "6")
            self.assertEqual(row["final_record_extension_bases_sum"], "6")
            self.assertEqual(row["extension_bases_min"], "1.000000")
            self.assertEqual(row["extension_bases_median"], "2.000000")
            self.assertEqual(row["extension_bases_max"], "3.000000")
            self.assertEqual(row["sequence_after_bases_max"], "8.000000")
            self.assertEqual(row["source_bridge_support_sum_median"], "30.000000")
            self.assertEqual(row["truth_evaluated_steps"], "3")
            self.assertEqual(row["truth_supported_steps"], "2")
            self.assertEqual(row["truth_contained_steps"], "2")
            self.assertEqual(row["truth_uncontained_steps"], "1")
            self.assertEqual(row["truth_uncontained_truth_kmer_supported_steps"], "1")
            self.assertEqual(row["truth_uncontained_novel_steps"], "1")
            self.assertEqual(row["final_step_truth_evaluated"], "2")
            self.assertEqual(row["final_step_truth_supported"], "1")
            self.assertEqual(row["final_step_truth_contained"], "1")
            self.assertEqual(row["final_step_truth_uncontained"], "1")
            self.assertEqual(row["final_step_best_truth_kmer_coverage_median"], "0.450000")
            self.assertEqual(row["final_step_missing_truth_both"], "1")
            self.assertEqual(row["final_step_missing_truth_none"], "0")
            self.assertEqual(row["final_step_left_truth_gap_min"], "1.000000")
            self.assertEqual(row["final_step_left_truth_gap_median"], "1.000000")
            self.assertEqual(row["final_step_left_truth_gap_max"], "1.000000")
            self.assertEqual(row["final_step_right_truth_gap_min"], "3.000000")
            self.assertEqual(row["final_step_right_truth_gap_median"], "3.000000")
            self.assertEqual(row["final_step_right_truth_gap_max"], "3.000000")
            self.assertEqual(row["final_step_terminal_truth_gap_median"], "4.000000")
            self.assertEqual(row["record_truth_coverage_delta_min"], "0.300000")
            self.assertEqual(row["record_truth_coverage_delta_median"], "0.300000")
            self.assertEqual(row["record_truth_coverage_delta_max"], "0.300000")

            parsed = {row["applied_id"]: row for row in read_tsv(records)}
            self.assertEqual(parsed["sample_rta1"]["applied_is_final_step"], "0")
            self.assertEqual(parsed["sample_rta2"]["applied_is_final_step"], "1")
            self.assertEqual(parsed["sample_rta2"]["applied_total_extension_bases"], "5")
            self.assertEqual(parsed["sample_rta2"]["truth_status"], "truth_contained")
            self.assertEqual(parsed["sample_rta2"]["truth_hit_start"], "1")
            self.assertEqual(parsed["sample_rta2"]["truth_hit_end"], "9")
            self.assertEqual(parsed["sample_rta2"]["left_truth_gap"], "1")
            self.assertEqual(parsed["sample_rta2"]["right_truth_gap"], "3")
            self.assertEqual(parsed["sample_rta2"]["missing_truth_side"], "both")
            self.assertEqual(parsed["sample_rta3"]["truth_class"], "truth_uncontained")

            text = fasta.read_text()
            self.assertIn(">sample_rta1 ", text)
            self.assertIn("AAACCC\n", text)
            self.assertIn("applied_is_final_step=1", text)
            self.assertIn("missing_truth_side=both", text)
            self.assertIn("TTAAACCC\n", text)

    def test_label_specific_truth_join(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            seed43_applied = root / "seed43.tsv"
            seed47_applied = root / "seed47.tsv"
            for path, sequence in [
                (seed43_applied, "AAAAAA"),
                (seed47_applied, "CCCCCC"),
            ]:
                path.write_text(
                    "record_idx\trecord_path\tcomponent_id\tstep\tside\t"
                    "extension_bases\traw_status\tnovelty_status\tsequence_after\n"
                    f"1\tpath\t1\t1\tprefix\t4\tguaranteed\tlocal_pass\t{sequence}\n"
                )
            seed43_truth = root / "seed43.per_record.tsv"
            seed47_truth = root / "seed47.per_record.tsv"
            seed43_truth.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "seed43_rta1\t6\tuncontained\t0.8\t1\t1\ttruth43\t0.5\t0.8\n"
            )
            seed47_truth.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "seed47_rta1\t6\ttruth_contained\t1.0\t0\t0\ttruth47\t1.0\t1.0\n"
            )
            summary = root / "summary.tsv"
            records = root / "records.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"seed43={seed43_applied}",
                    f"seed47={seed47_applied}",
                    "--out",
                    str(summary),
                    "--records-out",
                    str(records),
                    "--per-record",
                    f"seed43={seed43_truth}",
                    "--per-record",
                    f"seed47={seed47_truth}",
                ],
                check=True,
            )

            parsed = {(row["label"], row["applied_id"]): row for row in read_tsv(records)}
            self.assertEqual(
                parsed[("seed43", "seed43_rta1")]["truth_class"],
                "truth_uncontained",
            )
            self.assertEqual(
                parsed[("seed47", "seed47_rta1")]["truth_class"],
                "truth_supported",
            )

    def test_replacement_summary_bins_final_same_component_context(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "applied.tsv"
            applied.write_text(
                "record_idx\trecord_path\tcomponent_id\tstep\tside\t"
                "extension_bases\traw_status\tnovelty_status\t"
                "same_component_records\t"
                "sequence_after_contains_same_component_records\t"
                "sequence_after_contained_by_same_component_records\t"
                "source_max_same_component_shared_fraction\t"
                "sequence_after_max_same_component_shared_fraction\t"
                "sequence_after_max_same_component_shared_fraction_increase\t"
                "sequence_after_terminal_same_component_shared_fraction\t"
                "extension_same_component_shared_fraction\t"
                "source_bridge_support_sum\tsource_mean_cov\tsequence_after\n"
                "1\tpathA\t7\t1\tprefix\t10\tguaranteed\tlocal_pass\t"
                "2\t1\t0\t0.40\t0.80\t0.40\t0.60\t0.95\t30\t12.5\tAAAAAA\n"
                "2\tpathB\t7\t1\tsuffix\t8\trecounted\tlocal_pass\t"
                "2\t0\t1\t0.92\t0.92\t0.00\t0.40\t0.20\t20\t8.0\tCCCCCC\n"
                "3\tpathC\t8\t1\tprefix\t4\tguaranteed\tlocal_pass\t"
                "0\t0\t0\t0.00\t0.20\t0.00\t0.00\t0.00\t0\t3.0\tGGGG\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "sample_rta1\t6\tcontains_truth\t1.0\t0\t0\ttruthA\t1.0\t1.0\n"
                "sample_rta2\t6\tuncontained\t0.8\t2\t1\ttruthB\t0.5\t0.8\n"
            )
            summary = root / "summary.tsv"
            replacement = root / "replacement.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={applied}",
                    "--out",
                    str(summary),
                    "--replacement-summary-out",
                    str(replacement),
                    "--per-record",
                    f"sample={per_record}",
                ],
                check=True,
            )

            rows = {(row["label"], row["signal"]): row for row in read_tsv(replacement)}
            all_final = rows[("sample", "all_final")]
            self.assertEqual(all_final["final_step_rows"], "3")
            self.assertEqual(all_final["truth_evaluated"], "2")
            self.assertEqual(all_final["truth_supported"], "1")
            self.assertEqual(all_final["contains_truth"], "1")
            self.assertEqual(all_final["truth_uncontained"], "1")
            self.assertEqual(
                all_final["truth_uncontained_truth_kmer_supported"],
                "1",
            )

            self.assertEqual(
                rows[("sample", "contains_same_component")]["truth_supported"],
                "1",
            )
            self.assertEqual(
                rows[("sample", "contained_by_same_component")]["truth_uncontained"],
                "1",
            )
            self.assertEqual(
                rows[("sample", "max_shared_ge_0_75")]["final_step_rows"],
                "2",
            )
            self.assertEqual(
                rows[("sample", "max_shared_ge_0_90")]["final_step_rows"],
                "1",
            )
            self.assertEqual(
                rows[("sample", "terminal_shared_ge_0_50")]["final_step_rows"],
                "1",
            )
            self.assertEqual(
                rows[("sample", "extension_shared_ge_0_90")]["final_step_rows"],
                "1",
            )
            self.assertEqual(
                rows[("sample", "shared_increase_gt_0")]["final_step_rows"],
                "1",
            )
            self.assertEqual(
                rows[("sample", "low_relation_lt_0_75")]["truth_evaluated"],
                "0",
            )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
