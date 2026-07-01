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

    def test_mate_summary_groups_final_rows_by_best_same_component_record(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "applied.tsv"
            fields = [
                "record_idx",
                "record_path",
                "component_id",
                "step",
                "side",
                "extension_bases",
                "raw_status",
                "novelty_status",
                "source_bridge_support_sum",
                "source_mean_cov",
                "source_max_same_component_shared_record_idx",
                "source_max_same_component_shared_record_path",
                "source_max_same_component_shared_bases",
                "source_max_same_component_shared_fraction",
                "sequence_after_contains_same_component_best_record_idx",
                "sequence_after_contains_same_component_best_record_path",
                "sequence_after_contains_same_component_best_record_bases",
                "sequence_after_contained_by_same_component_best_record_idx",
                "sequence_after_contained_by_same_component_best_record_path",
                "sequence_after_contained_by_same_component_best_record_bases",
                "sequence_after_max_same_component_shared_record_idx",
                "sequence_after_max_same_component_shared_record_path",
                "sequence_after_max_same_component_shared_bases",
                "sequence_after_max_same_component_shared_fraction",
                "sequence_after_terminal_same_component_shared_record_idx",
                "sequence_after_terminal_same_component_shared_record_path",
                "sequence_after_terminal_same_component_shared_bases",
                "sequence_after_terminal_same_component_shared_fraction",
                "extension_same_component_shared_record_idx",
                "extension_same_component_shared_record_path",
                "extension_same_component_shared_bases",
                "extension_same_component_shared_fraction",
                "sequence_after",
            ]
            rows = [
                {
                    "record_idx": "1",
                    "record_path": "u1,u2",
                    "component_id": "7",
                    "step": "1",
                    "side": "prefix",
                    "extension_bases": "4",
                    "raw_status": "guaranteed",
                    "novelty_status": "local_pass",
                    "source_bridge_support_sum": "30",
                    "source_mean_cov": "12.0",
                    "sequence_after_max_same_component_shared_record_idx": "9",
                    "sequence_after_max_same_component_shared_record_path": "u1,u2,u3",
                    "sequence_after_max_same_component_shared_bases": "5",
                    "sequence_after_max_same_component_shared_fraction": "0.50",
                    "sequence_after": "AAAAAAA",
                },
                {
                    "record_idx": "2",
                    "record_path": "u1,u2",
                    "component_id": "7",
                    "step": "1",
                    "side": "suffix",
                    "extension_bases": "8",
                    "raw_status": "recounted",
                    "novelty_status": "local_pass",
                    "source_bridge_support_sum": "50",
                    "source_mean_cov": "20.0",
                    "sequence_after_max_same_component_shared_record_idx": "9",
                    "sequence_after_max_same_component_shared_record_path": "u1,u2,u3",
                    "sequence_after_max_same_component_shared_bases": "7",
                    "sequence_after_max_same_component_shared_fraction": "0.70",
                    "sequence_after": "CCCCCCCCC",
                },
                {
                    "record_idx": "3",
                    "record_path": "pathC",
                    "component_id": "7",
                    "step": "1",
                    "side": "prefix",
                    "extension_bases": "2",
                    "raw_status": "guaranteed",
                    "novelty_status": "local_pass",
                    "source_bridge_support_sum": "10",
                    "source_mean_cov": "5.0",
                    "sequence_after": "GGGG",
                },
            ]
            with applied.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                for row in rows:
                    writer.writerow({field: row.get(field, "") for field in fields})

            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\thits\n"
                "sample_rta1\t7\tcontains_truth\t1.0\t0\t0\ttruthMate\t1.0\t1.0\t"
                "truthMate:10-90:+\n"
                "sample_rta2\t9\tuncontained\t0.8\t2\t1\ttruthOther\t0.5\t0.8\t"
                "truthOther:0-80:+\n"
            )
            component_per_record = root / "component.per_record.tsv"
            component_per_record.write_text(
                "record\tlength\tstatus\tcontains_truth\ttruth_kmer_precision\t"
                "novel_kmers\tuncontained_truth_kmer_supported\t"
                "best_truth_kmer_transcript\tbest_truth_kmer_coverage\t"
                "best_truth_record_kmer_fraction\thits\n"
                "MinTx_cp10\t100\tcontains_truth\t1\t1.0\t0\t0\ttruthMate\t"
                "1.0\t1.0\ttruthMate:0-100:+\n"
            )
            truth = root / "truth.fa"
            truth.write_text(
                f">truthMate\n{'A' * 100}\n"
                f">truthOther\n{'C' * 100}\n"
            )
            summary = root / "summary.tsv"
            mate = root / "mate.tsv"
            mate_relation = root / "mate_relation.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={applied}",
                    "--out",
                    str(summary),
                    "--mate-summary-out",
                    str(mate),
                    "--mate-relation-summary-out",
                    str(mate_relation),
                    "--per-record",
                    f"sample={per_record}",
                    "--component-per-record",
                    f"sample={component_per_record}",
                    "--truth",
                    f"sample={truth}",
                ],
                check=True,
            )

            mate_rows = read_tsv(mate)
            self.assertEqual(len(mate_rows), 1)
            row = mate_rows[0]
            self.assertEqual(row["mate_kind"], "sequence_after_max_shared")
            self.assertEqual(row["component_id"], "7")
            self.assertEqual(row["mate_record_idx"], "9")
            self.assertEqual(row["mate_record_path"], "u1,u2,u3")
            self.assertEqual(row["mate_record_id"], "MinTx_cp10")
            self.assertEqual(row["mate_truth_status"], "contains_truth")
            self.assertEqual(row["mate_truth_class"], "truth_supported")
            self.assertEqual(row["mate_contains_truth"], "1")
            self.assertEqual(row["mate_best_truth_kmer_transcript"], "truthMate")
            self.assertEqual(row["mate_best_truth_kmer_coverage"], "1.0")
            self.assertEqual(row["mate_truth_hit_transcript"], "truthMate")
            self.assertEqual(row["mate_terminal_truth_gap"], "0")
            self.assertEqual(row["mate_missing_truth_side"], "none")
            self.assertEqual(row["mate_gap_delta_evaluated"], "2")
            self.assertEqual(row["mate_gap_improved_source_rows"], "2")
            self.assertEqual(row["mate_gap_worsened_source_rows"], "0")
            self.assertEqual(row["mate_gap_unchanged_source_rows"], "0")
            self.assertEqual(row["mate_terminal_gap_delta_min"], "-20.000000")
            self.assertEqual(row["mate_terminal_gap_delta_median"], "-20.000000")
            self.assertEqual(row["mate_terminal_gap_delta_max"], "-20.000000")
            self.assertEqual(row["mate_same_transcript_gap_delta_evaluated"], "1")
            self.assertEqual(row["mate_same_transcript_gap_improved_source_rows"], "1")
            self.assertEqual(row["mate_same_transcript_gap_worsened_source_rows"], "0")
            self.assertEqual(row["mate_same_transcript_gap_unchanged_source_rows"], "0")
            self.assertEqual(row["mate_same_transcript_terminal_gap_delta_min"], "-20.000000")
            self.assertEqual(row["final_step_rows"], "2")
            self.assertEqual(row["source_records"], "2")
            self.assertEqual(row["source_record_idxs"], "1;2")
            self.assertEqual(row["source_record_paths"], "u1,u2")
            self.assertEqual(row["mate_path_relation_majority"], "mate_extends_source_right")
            self.assertEqual(row["mate_path_relation_counts"], "mate_extends_source_right:2")
            self.assertEqual(row["mate_path_mate_extends_source_rows"], "2")
            self.assertEqual(row["mate_path_source_extends_mate_rows"], "0")
            self.assertEqual(row["mate_path_internal_variant_rows"], "0")
            self.assertEqual(row["mate_path_terminal_overlap_rows"], "0")
            self.assertEqual(row["mate_path_shared_units_median"], "2.000000")
            self.assertEqual(row["mate_path_source_unique_units_median"], "0.000000")
            self.assertEqual(row["mate_path_mate_unique_units_median"], "1.000000")
            self.assertEqual(row["steps"], "1")
            self.assertEqual(row["sides"], "prefix;suffix")
            self.assertEqual(row["truth_evaluated"], "2")
            self.assertEqual(row["truth_supported"], "1")
            self.assertEqual(row["contains_truth"], "1")
            self.assertEqual(row["truth_uncontained"], "1")
            self.assertEqual(row["truth_uncontained_truth_kmer_supported"], "1")
            self.assertEqual(row["truth_uncontained_novel"], "1")
            self.assertEqual(row["shared_bases_median"], "6.000000")
            self.assertEqual(row["shared_fraction_median"], "0.600000")
            self.assertEqual(row["source_bridge_support_sum_median"], "40.000000")
            self.assertEqual(row["source_mean_cov_median"], "16.000000")
            self.assertEqual(row["extension_bases_median"], "6.000000")
            self.assertEqual(row["sequence_after_bases_median"], "8.000000")

            relation_rows = {
                (row["mate_kind"], row["mate_path_relation"]): row
                for row in read_tsv(mate_relation)
            }
            specific = relation_rows[
                ("sequence_after_max_shared", "mate_extends_source_right")
            ]
            self.assertEqual(specific["mate_rows"], "2")
            self.assertEqual(specific["final_step_rows"], "2")
            self.assertEqual(specific["source_records"], "2")
            self.assertEqual(specific["truth_evaluated"], "2")
            self.assertEqual(specific["truth_supported"], "1")
            self.assertEqual(specific["truth_uncontained"], "1")
            self.assertEqual(specific["mate_path_shared_units_median"], "2.000000")
            self.assertEqual(specific["mate_path_mate_unique_units_median"], "1.000000")
            self.assertEqual(specific["shared_fraction_median"], "0.600000")
            aggregate = relation_rows[("all_mates", "mate_extends_source_right")]
            self.assertEqual(aggregate["mate_rows"], "2")
            self.assertEqual(aggregate["truth_uncontained_truth_kmer_supported"], "1")

    def test_mate_relation_guard_summary_models_apply_time_guards(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "applied.tsv"
            fields = [
                "record_idx",
                "record_path",
                "component_id",
                "step",
                "side",
                "extension_bases",
                "source_bridge_support_sum",
                "source_mean_cov",
                "sequence_after_max_same_component_shared_record_idx",
                "sequence_after_max_same_component_shared_record_path",
                "sequence_after_max_same_component_shared_bases",
                "sequence_after_max_same_component_shared_fraction",
                "sequence_after",
            ]
            rows = [
                {
                    "record_idx": "1",
                    "record_path": "u1,u2",
                    "component_id": "7",
                    "step": "1",
                    "side": "suffix",
                    "extension_bases": "5",
                    "source_bridge_support_sum": "40",
                    "source_mean_cov": "20.0",
                    "sequence_after_max_same_component_shared_record_idx": "10",
                    "sequence_after_max_same_component_shared_record_path": "u1,u2,u3",
                    "sequence_after_max_same_component_shared_bases": "12",
                    "sequence_after_max_same_component_shared_fraction": "0.70",
                    "sequence_after": "AAAAAA",
                },
                {
                    "record_idx": "2",
                    "record_path": "u1,uX,u3",
                    "component_id": "7",
                    "step": "1",
                    "side": "prefix",
                    "extension_bases": "4",
                    "source_bridge_support_sum": "30",
                    "source_mean_cov": "18.0",
                    "sequence_after_max_same_component_shared_record_idx": "11",
                    "sequence_after_max_same_component_shared_record_path": "u1,uY,u3",
                    "sequence_after_max_same_component_shared_bases": "8",
                    "sequence_after_max_same_component_shared_fraction": "0.60",
                    "sequence_after": "CCCCCC",
                },
                {
                    "record_idx": "3",
                    "record_path": "u9,u10",
                    "component_id": "8",
                    "step": "1",
                    "side": "suffix",
                    "extension_bases": "3",
                    "source_bridge_support_sum": "20",
                    "source_mean_cov": "15.0",
                    "sequence_after": "GGGGGG",
                },
            ]
            with applied.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                for row in rows:
                    writer.writerow({field: row.get(field, "") for field in fields})

            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\thits\n"
                "sample_rta1\t6\ttruth_contained\t1.0\t0\t0\ttruthExt\t1.0\t1.0\t"
                "truthExt:0-100:+\n"
                "sample_rta2\t6\tuncontained\t0.8\t2\t1\ttruthVar\t0.5\t0.8\t"
                "truthVar:5-80:+\n"
                "sample_rta3\t6\tcontains_truth\t1.0\t0\t0\ttruthNoMate\t1.0\t1.0\t"
                "truthNoMate:0-100:+\n"
            )
            truth = root / "truth.fa"
            truth.write_text(
                f">truthExt\n{'A' * 100}\n"
                f">truthVar\n{'C' * 100}\n"
                f">truthNoMate\n{'G' * 100}\n"
            )
            summary = root / "summary.tsv"
            guard_summary = root / "guard.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={applied}",
                    "--out",
                    str(summary),
                    "--mate-relation-guard-summary-out",
                    str(guard_summary),
                    "--per-record",
                    f"sample={per_record}",
                    "--truth",
                    f"sample={truth}",
                ],
                check=True,
            )

            rows_by_guard = {row["guard"]: row for row in read_tsv(guard_summary)}
            any_guard = rows_by_guard["any"]
            self.assertEqual(any_guard["mate_kind"], "sequence_after_max_shared")
            self.assertEqual(any_guard["final_step_rows"], "3")
            self.assertEqual(any_guard["mate_evaluated_rows"], "2")
            self.assertEqual(any_guard["no_mate_rows"], "1")
            self.assertEqual(any_guard["guard_pass_rows"], "2")
            self.assertEqual(any_guard["guard_fail_rows"], "0")
            self.assertEqual(any_guard["effective_pass_rows"], "3")
            self.assertEqual(any_guard["effective_reject_rows"], "0")
            self.assertEqual(
                any_guard["mate_relation_counts"],
                "internal_variant_same_ends:1;mate_extends_source_right:1",
            )
            self.assertEqual(any_guard["truth_supported"], "2")
            self.assertEqual(any_guard["truth_uncontained"], "1")
            self.assertEqual(any_guard["effective_pass_truth_evaluated"], "3")

            non_internal = rows_by_guard["non-internal-variant"]
            self.assertEqual(non_internal["guard_pass_rows"], "1")
            self.assertEqual(non_internal["guard_fail_rows"], "1")
            self.assertEqual(non_internal["effective_pass_rows"], "2")
            self.assertEqual(non_internal["effective_reject_rows"], "1")
            self.assertEqual(
                non_internal["guard_pass_relation_counts"],
                "mate_extends_source_right:1",
            )
            self.assertEqual(
                non_internal["guard_fail_relation_counts"],
                "internal_variant_same_ends:1",
            )
            self.assertEqual(non_internal["guard_fail_truth_uncontained"], "1")
            self.assertEqual(non_internal["effective_pass_truth_supported"], "2")
            self.assertEqual(non_internal["effective_pass_truth_uncontained"], "0")
            self.assertEqual(non_internal["no_mate_truth_supported"], "1")

            extension_or_overlap = rows_by_guard["terminal-extension-or-overlap"]
            self.assertEqual(extension_or_overlap["guard_pass_rows"], "1")
            self.assertEqual(extension_or_overlap["guard_fail_rows"], "1")
            self.assertEqual(extension_or_overlap["effective_pass_rows"], "2")
            self.assertEqual(extension_or_overlap["guard_fail_truth_uncontained"], "1")

            overlap = rows_by_guard["terminal-overlap"]
            self.assertEqual(overlap["guard_pass_rows"], "0")
            self.assertEqual(overlap["guard_fail_rows"], "2")
            self.assertEqual(overlap["effective_pass_rows"], "1")
            self.assertEqual(overlap["guard_fail_truth_supported"], "1")
            self.assertEqual(overlap["guard_fail_truth_uncontained"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
