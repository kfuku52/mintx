#!/usr/bin/env python3
"""Tests for summarize_read_terminal_candidates.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_read_terminal_candidates.py")


class SummarizeReadTerminalCandidatesTest(unittest.TestCase):
    def test_summarizes_candidates_and_truth_annotations(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "record_idx\trecord_path\tcomponent_id\tside\toverlap\t"
                "compatible_support\tconflicts\textension_bases\t"
                "trimmed_extension_bases\traw_trimmed_bases\traw_status\t"
                "novel_kmer_fraction\tintroduced_kmers\tintroduced_novel_kmers\t"
                "introduced_novel_kmer_fraction\tnovelty_status\tstatus\t"
                "extension_sequence\tcandidate_sequence\t"
                "component_introduced_novel_kmer_fraction\t"
                "candidate_contains_same_component_records\t"
                "candidate_contained_by_same_component_records\t"
                "candidate_max_same_component_shared_fraction\t"
                "candidate_terminal_same_component_shared_fraction\t"
                "extension_same_component_shared_fraction\tsource_bases\t"
                "source_component_anchor_parts\tsource_bridge_edges\t"
                "source_graph_fill_fraction\tsource_bridge_support_sum\t"
                "source_mean_cov\n"
                "1\t0,1,2\t7\tprefix\t12\t4\t0\t9\t6\t3\tguaranteed\t"
                "0.02\t5\t0\t0.0\tsource_local_pass\taccepted\tAAACCC\t"
                "AAACCCGG\t0.0\t1\t0\t0.75\t0.50\t1.0\t100\t2\t"
                "3\t0.333333\t30\t4.5\n"
                "2\t3,4\t7\tsuffix\t8\t2\t1\t7\t4\t3\trecounted\t"
                "0.31\t4\t3\t0.75\trejected\tnovelty_rejected\tTTGG\t"
                "CCAATT\t0.5\t0\t2\t0.25\t0.00\t0.2\t200\t1\t"
                "1\t0.0\t5\t1.5\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "sample_rt1\t8\ttruth_contained\t1.0\t0\t0\ttruthA\t1.0\t1.0\n"
                "sample_rt2\t6\tuncontained\t0.6\t3\t1\ttruthB\t0.4\t0.7\n"
            )
            boundary_records = root / "boundary_records.tsv"
            boundary_records.write_text(
                "label\tsource\trecord\tstatus\ttruth_status\ttruth_class\t"
                "container_idx\tcontainer_relation\tcontainer_component_match\n"
                "sample\tboundary.fa\tMinTx_bj1\texisting_contained_rejected\t"
                "truth_contained\ttruth_supported\t1\texact\ttrue\n"
                "sample\tboundary.fa\tMinTx_bj2\texisting_contained_rejected\t"
                "truth_contained\ttruth_supported\t2\tprefix\ttrue\n"
                "sample\tboundary.fa\tMinTx_bj3\texisting_contained_rejected\t"
                "uncontained\ttruth_uncontained\t2\texact\tfalse\n"
                "sample\tboundary.fa\tMinTx_bj4\texisting_contained_rejected\t"
                "uncontained\ttruth_uncontained\t3\texact\ttrue\n"
            )
            summary = root / "summary.tsv"
            records = root / "records.tsv"
            strata = root / "strata.tsv"
            gates = root / "gates.tsv"
            compound_gates = root / "compound_gates.tsv"
            fasta = root / "candidates.fa"
            unmatched = root / "boundary_unmatched.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--out",
                    str(summary),
                    "--records-out",
                    str(records),
                    "--strata-out",
                    str(strata),
                    "--gate-summary-out",
                    str(gates),
                    "--gate-field",
                    "source_mean_cov",
                    "--compound-gate-summary-out",
                    str(compound_gates),
                    "--compound-gate",
                    (
                        "source_mean_cov>=4.5+"
                        "candidate_terminal_same_component_shared_fraction<=0.5"
                    ),
                    "--candidate-fasta-out",
                    str(fasta),
                    "--per-record",
                    f"sample={per_record}",
                    "--boundary-container-records",
                    f"sample={boundary_records}",
                    "--boundary-container-unmatched-out",
                    str(unmatched),
                ],
                check=True,
            )

            summary_rows = read_tsv(summary)
            self.assertEqual(len(summary_rows), 1)
            row = summary_rows[0]
            self.assertEqual(row["rows"], "2")
            self.assertEqual(row["prefix_rows"], "1")
            self.assertEqual(row["suffix_rows"], "1")
            self.assertEqual(row["accepted"], "1")
            self.assertEqual(row["novelty_rejected"], "1")
            self.assertEqual(row["support_rejected"], "0")
            self.assertEqual(row["raw_guaranteed"], "1")
            self.assertEqual(row["raw_recounted"], "1")
            self.assertEqual(row["novelty_local_pass"], "0")
            self.assertEqual(row["novelty_source_local_pass"], "1")
            self.assertEqual(row["novelty_source_rejected_status"], "0")
            self.assertEqual(row["component_introduced_novel_fraction_min"], "0.000000")
            self.assertEqual(row["component_introduced_novel_fraction_median"], "0.250000")
            self.assertEqual(row["component_introduced_novel_fraction_max"], "0.500000")
            self.assertEqual(row["candidate_contains_same_component_records_sum"], "1")
            self.assertEqual(row["candidate_contains_same_component_rows"], "1")
            self.assertEqual(row["candidate_contained_by_same_component_records_sum"], "2")
            self.assertEqual(row["candidate_contained_by_same_component_rows"], "1")
            self.assertEqual(
                row["candidate_max_same_component_shared_fraction_min"], "0.250000"
            )
            self.assertEqual(
                row["candidate_max_same_component_shared_fraction_median"], "0.500000"
            )
            self.assertEqual(
                row["candidate_max_same_component_shared_fraction_max"], "0.750000"
            )
            self.assertEqual(
                row["candidate_terminal_same_component_shared_fraction_min"],
                "0.000000",
            )
            self.assertEqual(
                row["candidate_terminal_same_component_shared_fraction_median"],
                "0.250000",
            )
            self.assertEqual(
                row["candidate_terminal_same_component_shared_fraction_max"],
                "0.500000",
            )
            self.assertEqual(row["extension_same_component_shared_fraction_min"], "0.200000")
            self.assertEqual(
                row["extension_same_component_shared_fraction_median"], "0.600000"
            )
            self.assertEqual(row["extension_same_component_shared_fraction_max"], "1.000000")
            self.assertEqual(row["source_bases_min"], "100.000000")
            self.assertEqual(row["source_bases_median"], "150.000000")
            self.assertEqual(row["source_bases_max"], "200.000000")
            self.assertEqual(row["source_component_anchor_parts_min"], "1.000000")
            self.assertEqual(row["source_component_anchor_parts_median"], "1.500000")
            self.assertEqual(row["source_component_anchor_parts_max"], "2.000000")
            self.assertEqual(row["source_bridge_edges_min"], "1.000000")
            self.assertEqual(row["source_bridge_edges_median"], "2.000000")
            self.assertEqual(row["source_bridge_edges_max"], "3.000000")
            self.assertEqual(row["source_graph_fill_fraction_min"], "0.000000")
            self.assertEqual(row["source_graph_fill_fraction_median"], "0.166666")
            self.assertEqual(row["source_graph_fill_fraction_max"], "0.333333")
            self.assertEqual(row["source_bridge_support_sum_min"], "5.000000")
            self.assertEqual(row["source_bridge_support_sum_median"], "17.500000")
            self.assertEqual(row["source_bridge_support_sum_max"], "30.000000")
            self.assertEqual(row["source_mean_cov_min"], "1.500000")
            self.assertEqual(row["source_mean_cov_median"], "3.000000")
            self.assertEqual(row["source_mean_cov_max"], "4.500000")
            self.assertEqual(row["boundary_container_source_rows"], "1")
            self.assertEqual(row["boundary_container_source_accepted"], "1")
            self.assertEqual(row["boundary_container_source_novelty_rejected"], "0")
            self.assertEqual(row["boundary_container_source_support_rejected"], "0")
            self.assertEqual(row["boundary_container_source_local_pass"], "1")
            self.assertEqual(row["boundary_container_source_source_local_pass"], "1")
            self.assertEqual(row["boundary_container_source_extension_bases_sum"], "9")
            self.assertEqual(row["boundary_container_records_sum"], "1")
            self.assertEqual(row["boundary_container_exact_records_sum"], "1")
            self.assertEqual(row["boundary_container_same_component_records_sum"], "1")
            self.assertEqual(row["boundary_container_truth_supported_records_sum"], "1")
            self.assertEqual(row["boundary_container_truth_uncontained_records_sum"], "0")
            self.assertEqual(
                row["boundary_container_source_candidate_truth_supported_records"], "1"
            )
            self.assertEqual(
                row["boundary_container_source_candidate_truth_uncontained_records"], "0"
            )
            self.assertEqual(row["boundary_container_input_records"], "2")
            self.assertEqual(row["boundary_container_input_unique_containers"], "2")
            self.assertEqual(row["boundary_container_matched_records"], "1")
            self.assertEqual(row["boundary_container_matched_unique_containers"], "1")
            self.assertEqual(row["boundary_container_unmatched_records"], "1")
            self.assertEqual(row["boundary_container_unmatched_unique_containers"], "1")
            self.assertEqual(
                row["boundary_container_unmatched_truth_supported_records"], "0"
            )
            self.assertEqual(
                row["boundary_container_unmatched_truth_uncontained_records"], "1"
            )
            self.assertEqual(row["truth_evaluated_records"], "2")
            self.assertEqual(row["truth_supported_records"], "1")
            self.assertEqual(row["truth_contained_records"], "1")
            self.assertEqual(row["truth_uncontained_records"], "1")
            self.assertEqual(row["truth_uncontained_truth_kmer_supported_records"], "1")
            self.assertEqual(row["truth_uncontained_novel_records"], "1")
            self.assertEqual(row["accepted_truth_supported_records"], "1")
            self.assertEqual(row["local_pass_truth_supported_records"], "1")
            self.assertEqual(row["source_local_pass_truth_supported_records"], "1")
            self.assertEqual(row["source_local_pass_truth_uncontained_records"], "0")

            parsed = {row["candidate_id"]: row for row in read_tsv(records)}
            self.assertEqual(parsed["sample_rt1"]["truth_status"], "truth_contained")
            self.assertEqual(parsed["sample_rt1"]["truth_class"], "truth_supported")
            self.assertEqual(parsed["sample_rt1"]["boundary_container_source"], "true")
            self.assertEqual(parsed["sample_rt1"]["boundary_container_records"], "1")
            self.assertEqual(parsed["sample_rt1"]["boundary_container_exact_records"], "1")
            self.assertEqual(parsed["sample_rt1"]["boundary_container_ids"], "MinTx_bj1")
            self.assertEqual(parsed["sample_rt2"]["truth_status"], "uncontained")
            self.assertEqual(parsed["sample_rt2"]["truth_class"], "truth_uncontained")
            self.assertEqual(parsed["sample_rt2"]["truth_novel_kmers"], "3")
            self.assertEqual(parsed["sample_rt2"]["boundary_container_source"], "false")
            self.assertEqual(parsed["sample_rt2"]["boundary_container_records"], "0")
            unmatched_rows = read_tsv(unmatched)
            self.assertEqual(len(unmatched_rows), 1)
            self.assertEqual(unmatched_rows[0]["record"], "MinTx_bj4")
            self.assertEqual(unmatched_rows[0]["container_idx"], "3")
            self.assertEqual(unmatched_rows[0]["boundary_container_matched"], "false")

            strata_rows = {row["strata_key"]: row for row in read_tsv(strata)}
            self.assertEqual(
                set(strata_rows),
                {
                    "side=prefix,status=accepted,novelty_status=source_local_pass,"
                    "truth_class=truth_supported",
                    "side=suffix,status=novelty_rejected,novelty_status=rejected,"
                    "truth_class=truth_uncontained",
                },
            )
            prefix = strata_rows[
                "side=prefix,status=accepted,novelty_status=source_local_pass,"
                "truth_class=truth_supported"
            ]
            self.assertEqual(prefix["rows"], "1")
            self.assertEqual(prefix["accepted"], "1")
            self.assertEqual(prefix["truth_supported_records"], "1")
            suffix = strata_rows[
                "side=suffix,status=novelty_rejected,novelty_status=rejected,"
                "truth_class=truth_uncontained"
            ]
            self.assertEqual(suffix["rows"], "1")
            self.assertEqual(suffix["truth_uncontained_records"], "1")
            self.assertEqual(suffix["truth_uncontained_novel_records"], "1")

            gate_rows = {
                (row["field"], row["direction"], row["threshold"]): row
                for row in read_tsv(gates)
            }
            source_gate = gate_rows[("source_mean_cov", "min", "4.500000")]
            self.assertEqual(source_gate["numeric_records"], "2")
            self.assertEqual(source_gate["truth_supported_total"], "1")
            self.assertEqual(source_gate["truth_supported_kept"], "1")
            self.assertEqual(source_gate["truth_supported_recall"], "1.000000")
            self.assertEqual(source_gate["truth_uncontained_total"], "1")
            self.assertEqual(source_gate["truth_uncontained_dropped"], "1")
            self.assertEqual(source_gate["truth_uncontained_drop_rate"], "1.000000")
            self.assertEqual(source_gate["accepted_kept"], "1")
            self.assertEqual(source_gate["novelty_rejected_kept"], "0")

            compound_rows = {row["gate"]: row for row in read_tsv(compound_gates)}
            compound_gate = compound_rows[
                "source_mean_cov>=4.500000+"
                "candidate_terminal_same_component_shared_fraction<=0.500000"
            ]
            self.assertEqual(compound_gate["term_count"], "2")
            self.assertEqual(compound_gate["numeric_records"], "2")
            self.assertEqual(compound_gate["truth_supported_total"], "1")
            self.assertEqual(compound_gate["truth_supported_kept"], "1")
            self.assertEqual(compound_gate["truth_uncontained_total"], "1")
            self.assertEqual(compound_gate["truth_uncontained_dropped"], "1")
            self.assertEqual(compound_gate["accepted_kept"], "1")
            self.assertEqual(compound_gate["novelty_rejected_kept"], "0")

            text = fasta.read_text()
            self.assertIn(">sample_rt1 ", text)
            self.assertIn("AAACCCGG\n", text)
            self.assertIn(">sample_rt2 ", text)
            self.assertIn("CCAATT\n", text)

    def test_counts_support_rejected_boundary_container_sources(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "record_idx\trecord_path\tcomponent_id\tside\textension_bases\t"
                "trimmed_extension_bases\traw_status\tnovelty_status\tstatus\t"
                "candidate_sequence\n"
                "1\t0,1,2\t7\tprefix\t9\t9\tguaranteed\tglobal_pass\t"
                "support_rejected\tAAACCCGG\n"
            )
            boundary_records = root / "boundary_records.tsv"
            boundary_records.write_text(
                "label\tsource\trecord\tstatus\ttruth_status\ttruth_class\t"
                "container_idx\tcontainer_relation\tcontainer_component_match\n"
                "sample\tboundary.fa\tMinTx_bj1\texisting_contained_rejected\t"
                "truth_contained\ttruth_supported\t1\texact\ttrue\n"
            )
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--out",
                    str(summary),
                    "--boundary-container-records",
                    f"sample={boundary_records}",
                ],
                check=True,
            )

            row = read_tsv(summary)[0]
            self.assertEqual(row["rows"], "1")
            self.assertEqual(row["accepted"], "0")
            self.assertEqual(row["novelty_rejected"], "0")
            self.assertEqual(row["support_rejected"], "1")
            self.assertEqual(row["boundary_container_source_rows"], "1")
            self.assertEqual(row["boundary_container_source_support_rejected"], "1")
            self.assertEqual(row["boundary_container_matched_records"], "1")
            self.assertEqual(row["boundary_container_unmatched_records"], "0")
            self.assertEqual(row["boundary_container_truth_supported_records_sum"], "1")

    def test_label_specific_truth_join(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            seed43_candidates = root / "seed43.tsv"
            seed47_candidates = root / "seed47.tsv"
            for path, sequence in [
                (seed43_candidates, "AAAAAA"),
                (seed47_candidates, "CCCCCC"),
            ]:
                path.write_text(
                    "record_idx\trecord_path\tcomponent_id\tside\textension_bases\t"
                    "trimmed_extension_bases\traw_status\tnovel_kmer_fraction\t"
                    "introduced_novel_kmer_fraction\tnovelty_status\tstatus\t"
                    "candidate_sequence\n"
                    f"1\t0,1\t1\tprefix\t4\t4\tguaranteed\t0.0\t0.0\t"
                    f"local_pass\taccepted\t{sequence}\n"
                )
            seed43_truth = root / "seed43.per_record.tsv"
            seed47_truth = root / "seed47.per_record.tsv"
            seed43_truth.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "seed43_rt1\t6\tuncontained\t0.8\t1\t1\ttruth43\t0.5\t0.8\n"
            )
            seed47_truth.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "seed47_rt1\t6\ttruth_contained\t1.0\t0\t0\ttruth47\t1.0\t1.0\n"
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
                ],
                check=True,
            )

            parsed = {(row["label"], row["candidate_id"]): row for row in read_tsv(records)}
            self.assertEqual(
                parsed[("seed43", "seed43_rt1")]["truth_class"],
                "truth_uncontained",
            )
            self.assertEqual(
                parsed[("seed47", "seed47_rt1")]["truth_class"],
                "truth_supported",
            )

    def test_recommends_terminal_shared_replay_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "record_idx\trecord_path\tcomponent_id\tside\tstatus\t"
                "novelty_status\tcandidate_terminal_same_component_shared_fraction\t"
                "candidate_sequence\n"
                "1\t0,1\t1\tprefix\taccepted\tsource_local_pass\t0.2\tAAACCC\n"
                "2\t2,3\t1\tprefix\taccepted\tsource_local_pass\t0.8\tAAAGGG\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "sample_rt1\t6\ttruth_contained\t1.0\t0\t0\ttruthA\t1.0\t1.0\n"
                "sample_rt2\t6\tuncontained\t0.9\t0\t1\ttruthB\t0.7\t0.8\n"
            )
            summary = root / "summary.tsv"
            recommendations = root / "recommendations.tsv"
            variant_plan = root / "variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--out",
                    str(summary),
                    "--gate-field",
                    "candidate_terminal_same_component_shared_fraction",
                    "--recommendation-out",
                    str(recommendations),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--recommendation-require-max-shared-path-relation",
                    "terminal-extension-or-overlap",
                    "--per-record",
                    f"sample={per_record}",
                ],
                check=True,
            )

            rows = read_tsv(recommendations)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["recommended"], "true")
            self.assertEqual(row["recommendation_status"], "recommended")
            self.assertEqual(
                row["gate"],
                "candidate_terminal_same_component_shared_fraction<=0.200000",
            )
            self.assertEqual(row["truth_supported_kept"], "1")
            self.assertEqual(row["truth_uncontained_dropped"], "1")
            self.assertIn(
                "--mintx-component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction 0.2",
                row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction 0.2",
                row["compare_arg"],
            )
            self.assertEqual(
                row["required_report_sum"],
                "component_path_read_terminal_extended_paths>=1",
            )
            self.assertEqual(
                row["candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                row["required_eval_sum_delta"],
                "interval_covered_75_recall>=0",
            )
            self.assertEqual(
                row["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=-1",
            )

            plan = read_tsv(variant_plan)
            self.assertEqual(plan[0]["compare_variant"], row["compare_variant"])
            self.assertIn("--compare-variant", plan[0]["compare_variant_arg"])
            self.assertEqual(plan[0]["compare_arg"], row["compare_arg"])
            self.assertEqual(plan[0]["required_report_sum"], row["required_report_sum"])
            self.assertEqual(plan[0]["candidate_delta_gate"], row["candidate_delta_gate"])
            self.assertEqual(
                plan[0]["required_eval_sum_delta"],
                row["required_eval_sum_delta"],
            )
            self.assertEqual(
                plan[0]["required_summary_sum_delta"],
                row["required_summary_sum_delta"],
            )

    def test_recommendation_prefers_partial_containing_gate_on_tie(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "record_idx\trecord_path\tcomponent_id\tside\tstatus\t"
                "novelty_status\tsource_mean_cov\t"
                "candidate_max_same_component_shared_fraction\t"
                "candidate_contains_same_component_records\tcandidate_sequence\n"
                "1\t0,1\t1\tprefix\taccepted\tsource_local_pass\t5\t0.4\t1\tAAACCC\n"
                "2\t2,3\t1\tprefix\taccepted\tsource_local_pass\t5\t0.4\t0\tAAAGGG\n"
                "3\t4,5\t1\tprefix\taccepted\tsource_local_pass\t0\t0.9\t0\tTTTGGG\n"
                "4\t6,7\t1\tprefix\tnovelty_rejected\trejected\t5\t0.9\t3\tCCCGGG\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "sample_rt1\t6\ttruth_contained\t1.0\t0\t0\ttruthA\t1.0\t1.0\n"
                "sample_rt2\t6\ttruth_contained\t1.0\t0\t0\ttruthB\t1.0\t1.0\n"
                "sample_rt3\t6\tuncontained\t0.9\t0\t1\ttruthC\t0.7\t0.8\n"
            )
            summary = root / "summary.tsv"
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--out",
                    str(summary),
                    "--gate-field",
                    "source_mean_cov",
                    "--gate-field",
                    "candidate_max_same_component_shared_fraction",
                    "--recommendation-out",
                    str(recommendations),
                    "--per-record",
                    f"sample={per_record}",
                ],
                check=True,
            )

            row = read_tsv(recommendations)[0]
            self.assertEqual(row["recommended"], "true")
            self.assertEqual(row["gate"], "source_mean_cov>=5.000000")
            self.assertEqual(row["truth_supported_recall"], "1.000000")
            self.assertEqual(row["truth_uncontained_dropped"], "1")
            self.assertEqual(row["accepted_kept"], "2")
            self.assertEqual(row["candidate_contains_same_component_records_kept"], "4")
            self.assertEqual(row["candidate_contains_same_component_rows_kept"], "2")

    def test_recommends_contained_record_replay_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "record_idx\trecord_path\tcomponent_id\tside\tstatus\t"
                "novelty_status\tcandidate_contains_same_component_records\t"
                "candidate_sequence\n"
                "1\t0,1\t1\tprefix\taccepted\tsource_local_pass\t1\tAAACCC\n"
                "2\t2,3\t1\tprefix\taccepted\tsource_local_pass\t0\tAAAGGG\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "sample_rt1\t6\ttruth_contained\t1.0\t0\t0\ttruthA\t1.0\t1.0\n"
                "sample_rt2\t6\tuncontained\t0.9\t0\t1\ttruthB\t0.7\t0.8\n"
            )
            summary = root / "summary.tsv"
            recommendations = root / "recommendations.tsv"
            variant_plan = root / "variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--out",
                    str(summary),
                    "--gate-field",
                    "candidate_contains_same_component_records",
                    "--recommendation-out",
                    str(recommendations),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--recommendation-require-max-shared-path-relation",
                    "terminal-extension-or-overlap",
                    "--per-record",
                    f"sample={per_record}",
                ],
                check=True,
            )

            rows = read_tsv(recommendations)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["recommended"], "true")
            self.assertEqual(row["recommendation_status"], "recommended")
            self.assertEqual(
                row["gate"],
                "candidate_contains_same_component_records>=1.000000",
            )
            self.assertEqual(row["truth_supported_kept"], "1")
            self.assertEqual(row["truth_uncontained_dropped"], "1")
            self.assertIn(
                "--mintx-component-read-terminal-extend-prefix-min-contained-records 1",
                row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-suffix-min-contained-records 1",
                row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-require-max-shared-path-relation terminal-extension-or-overlap",
                row["compare_arg"],
            )
            self.assertIn(
                "--component-read-terminal-extend-require-max-shared-path-relation terminal-extension-or-overlap",
                row["mintx_arg"],
            )
            self.assertEqual(
                row["required_report_sum"],
                "component_path_read_terminal_extended_paths>=1",
            )
            self.assertEqual(
                row["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=-1",
            )

            plan = read_tsv(variant_plan)
            self.assertEqual(plan[0]["compare_arg"], row["compare_arg"])
            self.assertEqual(plan[0]["compare_variant"], row["compare_variant"])
            self.assertIn("candidate_contains_same_component_records", plan[0]["compare_variant"])
            self.assertIn("guard_terminal-extension-or-overlap", plan[0]["compare_variant"])

    def test_recommends_novelty_replay_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "record_idx\trecord_path\tcomponent_id\tside\tstatus\t"
                "novelty_status\tnovel_kmer_fraction\t"
                "introduced_novel_kmer_fraction\t"
                "component_introduced_novel_kmer_fraction\tcandidate_sequence\n"
                "1\t0,1\t1\tprefix\taccepted\tlocal_pass\t0.6\t0.7\t1.0\tAAACCC\n"
                "2\t2,3\t1\tprefix\tnovelty_rejected\trejected\t0.1\t0.2\t0.0\tAAAGGG\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "sample_rt1\t6\ttruth_contained\t1.0\t0\t0\ttruthA\t1.0\t1.0\n"
                "sample_rt2\t6\tuncontained\t0.9\t0\t1\ttruthB\t0.7\t0.8\n"
            )
            summary = root / "summary.tsv"
            recommendations = root / "recommendations.tsv"
            variant_plan = root / "variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--out",
                    str(summary),
                    "--gate-field",
                    "component_introduced_novel_kmer_fraction",
                    "--compound-gate",
                    "novel_kmer_fraction>=0.6+introduced_novel_kmer_fraction>=0.7",
                    "--recommendation-out",
                    str(recommendations),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--per-record",
                    f"sample={per_record}",
                ],
                check=True,
            )

            row = read_tsv(recommendations)[0]
            self.assertEqual(row["recommended"], "true")
            self.assertEqual(row["term_count"], "2")
            self.assertEqual(
                row["gate"],
                "novel_kmer_fraction>=0.600000+"
                "introduced_novel_kmer_fraction>=0.700000",
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-min-novel-kmer-fraction 0.6",
                row["compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-min-local-novel-kmer-fraction 0.7",
                row["compare_arg"],
            )

            plan = read_tsv(variant_plan)
            self.assertEqual(plan[0]["compare_arg"], row["compare_arg"])
            self.assertIn("rtgate_sample", plan[0]["compare_variant"])
            self.assertEqual(
                plan[0]["required_report_sum"],
                "component_path_read_terminal_extended_paths>=1",
            )
            self.assertEqual(
                plan[0]["candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                plan[0]["required_eval_sum_delta"],
                "interval_covered_75_recall>=0",
            )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
