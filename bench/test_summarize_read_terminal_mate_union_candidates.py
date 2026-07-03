#!/usr/bin/env python3
"""Tests for summarize_read_terminal_mate_union_candidates.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_read_terminal_mate_union_candidates.py")


class SummarizeReadTerminalMateUnionCandidatesTest(unittest.TestCase):
    def test_summarizes_candidate_source_truth_deltas(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "union_mode\tapplied_id\trecord_idx\tcomponent_id\tside\t"
                "mate_record_id\tpath_relation\tpath_shared_units\t"
                "path_source_unique_units\tpath_mate_unique_units\t"
                "path_one_ended_branch_risk\tpath_one_ended_divergence_units\t"
                "source_bases\tmate_bases\tanchor_bases\t"
                "overlap_bases\tadded_bases\tcandidate_bases\t"
                "candidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_bridge_evidence_bases\t"
                "candidate_contains_component_anchor_score\t"
                "candidate_contains_extra_anchor_score\tcandidate_sequence\n"
                "cand1\tsequence_after_max_shared\tanchor\tanchor_union_candidate\t"
                "source_left_mate_right\tsample_rta1\t1\t7\tprefix\t"
                "MinTx_cp2\tmate_extends_source_suffix\t0\t0\t0\t0\t0\t"
                "100\t120\t80\t80\t20\t120\t2\t1\t80\t160\t80\tAAAACCCC\n"
                "cand2\tsequence_after_max_shared\tanchor\tanchor_union_candidate\t"
                "mate_left_source_right\tsample_rta2\t2\t7\tsuffix\t"
                "MinTx_cp3\tinternal_variant_same_ends\t0\t0\t0\t0\t0\t"
                "90\t105\t70\t70\t15\t105\t1\t0\t70\t70\t0\tCCCCGGGG\n"
            )
            candidate_per_record = root / "candidate.per_record.tsv"
            candidate_per_record.write_text(
                "record\tlength\tstatus\tcontains_truth\ttruth_kmer_precision\t"
                "novel_kmers\tuncontained_truth_kmer_supported\t"
                "best_truth_kmer_transcript\tbest_truth_kmer_coverage\t"
                "best_truth_record_kmer_fraction\thits\n"
                "cand1\t120\ttruth_contained\t0\t1.0\t0\t0\ttruthA\t0.8\t1.0\t"
                "truthA:0-120:+\n"
                "cand2\t105\tuncontained\t0\t0.9\t3\t1\ttruthB\t0.4\t0.7\t"
                "truthB:20-80:+\n"
            )
            source_per_record = root / "source.per_record.tsv"
            source_per_record.write_text(
                "record\tlength\tstatus\tcontains_truth\ttruth_kmer_precision\t"
                "novel_kmers\tuncontained_truth_kmer_supported\t"
                "best_truth_kmer_transcript\tbest_truth_kmer_coverage\t"
                "best_truth_record_kmer_fraction\thits\n"
                "sample_rta1\t100\tuncontained\t0\t1.0\t0\t1\ttruthA\t0.6\t0.8\t"
                "truthA:10-90:+\n"
                "sample_rta2\t90\ttruth_contained\t0\t1.0\t0\t0\ttruthB\t0.5\t1.0\t"
                "truthB:0-100:+\n"
            )
            truth = root / "truth.fa"
            truth.write_text(
                f">truthA\n{'A' * 120}\n"
                f">truthB\n{'C' * 100}\n"
            )
            summary = root / "summary.tsv"
            records = root / "records.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--candidate-per-record",
                    f"sample={candidate_per_record}",
                    "--source-per-record",
                    f"sample={source_per_record}",
                    "--truth",
                    f"sample={truth}",
                    "--out",
                    str(summary),
                    "--records-out",
                    str(records),
                ],
                check=True,
            )

            rows = read_tsv(summary)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["rows"], "2")
            self.assertEqual(row["unique_candidate_sequences"], "2")
            self.assertEqual(row["source_truth_supported"], "1")
            self.assertEqual(row["candidate_truth_supported"], "1")
            self.assertEqual(row["source_truth_uncontained"], "1")
            self.assertEqual(row["candidate_truth_uncontained"], "1")
            self.assertEqual(row["candidate_uncontained_truth_kmer_supported"], "1")
            self.assertEqual(row["candidate_uncontained_novel"], "1")
            self.assertEqual(row["extra_candidate_rows"], "1")
            self.assertEqual(row["extra_candidate_truth_evaluated"], "1")
            self.assertEqual(row["extra_candidate_truth_supported"], "1")
            self.assertEqual(row["extra_candidate_contains_truth"], "0")
            self.assertEqual(row["extra_candidate_truth_uncontained"], "0")
            self.assertEqual(row["extra_candidate_uncontained_novel"], "0")
            self.assertEqual(row["extra_truth_class_improved"], "1")
            self.assertEqual(row["extra_truth_class_worsened"], "0")
            self.assertEqual(row["extra_truth_class_unchanged"], "0")
            self.assertEqual(row["extra_terminal_gap_improved"], "1")
            self.assertEqual(row["extra_terminal_gap_worsened"], "0")
            self.assertEqual(row["extra_terminal_gap_unchanged"], "0")
            self.assertEqual(row["extra_terminal_gap_delta_evaluated"], "1")
            self.assertEqual(row["extra_terminal_path_candidate_rows"], "1")
            self.assertEqual(row["extra_terminal_path_candidate_truth_evaluated"], "1")
            self.assertEqual(row["extra_terminal_path_candidate_truth_supported"], "1")
            self.assertEqual(row["extra_terminal_path_candidate_contains_truth"], "0")
            self.assertEqual(row["extra_terminal_path_candidate_truth_uncontained"], "0")
            self.assertEqual(row["extra_terminal_path_candidate_uncontained_novel"], "0")
            self.assertEqual(row["extra_terminal_path_truth_class_improved"], "1")
            self.assertEqual(row["extra_terminal_path_truth_class_worsened"], "0")
            self.assertEqual(row["extra_terminal_path_truth_class_unchanged"], "0")
            self.assertEqual(row["extra_terminal_path_terminal_gap_improved"], "1")
            self.assertEqual(row["extra_terminal_path_terminal_gap_worsened"], "0")
            self.assertEqual(row["extra_terminal_path_terminal_gap_unchanged"], "0")
            self.assertEqual(row["extra_terminal_path_terminal_gap_delta_evaluated"], "1")
            self.assertEqual(row["truth_class_improved"], "1")
            self.assertEqual(row["truth_class_worsened"], "1")
            self.assertEqual(row["terminal_gap_improved"], "1")
            self.assertEqual(row["terminal_gap_worsened"], "1")
            self.assertEqual(row["terminal_gap_unchanged"], "0")
            self.assertEqual(row["source_terminal_gap_evaluated"], "2")
            self.assertEqual(row["candidate_terminal_gap_evaluated"], "2")
            self.assertEqual(row["terminal_gap_delta_evaluated"], "2")
            self.assertEqual(row["coverage_delta_min"], "-0.100000")
            self.assertEqual(row["coverage_delta_median"], "0.050000")
            self.assertEqual(row["coverage_delta_max"], "0.200000")
            self.assertEqual(row["record_fraction_delta_median"], "-0.050000")
            self.assertEqual(row["terminal_gap_delta_min"], "-40.000000")
            self.assertEqual(row["terminal_gap_delta_median"], "0.000000")
            self.assertEqual(row["terminal_gap_delta_max"], "40.000000")
            self.assertEqual(row["source_terminal_gap_median"], "20.000000")
            self.assertEqual(row["candidate_terminal_gap_median"], "20.000000")
            self.assertEqual(row["added_bases_median"], "17.500000")
            self.assertEqual(row["anchor_bases_median"], "75.000000")
            self.assertEqual(row["candidate_contains_component_records_median"], "1.500000")
            self.assertEqual(row["candidate_contains_component_records_max"], "2.000000")
            self.assertEqual(row["candidate_contains_extra_component_records_median"], "0.500000")
            self.assertEqual(row["candidate_contains_extra_component_records_max"], "1.000000")
            self.assertEqual(row["candidate_bridge_evidence_bases_median"], "75.000000")
            self.assertEqual(row["candidate_bridge_evidence_bases_max"], "80.000000")
            self.assertEqual(row["candidate_contains_component_anchor_score_median"], "115.000000")
            self.assertEqual(row["candidate_contains_component_anchor_score_max"], "160.000000")
            self.assertEqual(row["candidate_contains_extra_anchor_score_median"], "40.000000")
            self.assertEqual(row["candidate_contains_extra_anchor_score_max"], "80.000000")

            parsed = {row["candidate_id"]: row for row in read_tsv(records)}
            self.assertEqual(parsed["cand1"]["truth_class_delta"], "improved")
            self.assertEqual(parsed["cand1"]["coverage_delta"], "0.200000")
            self.assertEqual(parsed["cand1"]["source_terminal_truth_gap"], "40")
            self.assertEqual(parsed["cand1"]["candidate_terminal_truth_gap"], "0")
            self.assertEqual(parsed["cand1"]["terminal_gap_delta"], "-40.000000")
            self.assertEqual(parsed["cand1"]["terminal_gap_delta_class"], "improved")
            self.assertEqual(parsed["cand2"]["truth_class_delta"], "worsened")
            self.assertEqual(parsed["cand2"]["terminal_gap_delta"], "40.000000")
            self.assertEqual(parsed["cand2"]["terminal_gap_delta_class"], "worsened")
            self.assertEqual(parsed["cand2"]["candidate_novel_kmers"], "3")

    def test_recommends_top_passing_mate_union_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "union_mode\tapplied_id\trecord_idx\tcomponent_id\tside\t"
                "mate_record_id\tpath_relation\tpath_shared_units\t"
                "path_source_unique_units\tpath_mate_unique_units\t"
                "path_one_ended_branch_risk\tpath_one_ended_divergence_units\t"
                "source_bases\tmate_bases\tanchor_bases\t"
                "overlap_bases\tadded_bases\tcandidate_bases\t"
                "candidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_bridge_evidence_bases\t"
                "candidate_contains_component_anchor_score\t"
                "candidate_contains_extra_anchor_score\tcandidate_sequence\n"
                "bad1\tsequence_after_max_shared\tanchor\tanchor_union_candidate\t"
                "source_left_mate_right\tbad_source\t1\t7\tprefix\t"
                "MinTx_cp2\tinternal_variant_same_ends\t0\t0\t0\t0\t0\t"
                "100\t120\t80\t80\t20\t120\t1\t0\t80\t80\t0\tAAAACCCC\n"
                "good1\textension_shared\tanchor\tanchor_union_candidate\t"
                "source_left_mate_right\tgood_source\t2\t8\tprefix\t"
                "MinTx_cp3\tmate_extends_source_suffix\t0\t0\t0\t0\t0\t"
                "100\t140\t90\t90\t40\t140\t2\t1\t90\t180\t90\tGGGGTTTT\n"
                "good2\textension_shared\tanchor\tanchor_union_candidate\t"
                "source_left_mate_right\tgood_source2\t3\t8\tprefix\t"
                "MinTx_cp4\tshared_prefix\t1\t1\t1\t1\t2\t"
                "100\t150\t85\t85\t50\t150\t2\t1\t85\t170\t85\tTTTTGGGG\n"
            )
            candidate_per_record = root / "candidate.per_record.tsv"
            candidate_per_record.write_text(
                "record\tlength\tstatus\tcontains_truth\ttruth_kmer_precision\t"
                "novel_kmers\tuncontained_truth_kmer_supported\t"
                "best_truth_kmer_transcript\tbest_truth_kmer_coverage\t"
                "best_truth_record_kmer_fraction\thits\n"
                "bad1\t120\tuncontained\t0\t0.9\t2\t1\ttruthA\t0.5\t0.7\t"
                "truthA:20-80:+\n"
                "good1\t140\ttruth_contained\t0\t1.0\t0\t0\ttruthB\t0.9\t1.0\t"
                "truthB:0-140:+\n"
                "good2\t150\ttruth_contained\t0\t1.0\t0\t0\ttruthC\t0.95\t1.0\t"
                "truthC:0-150:+\n"
            )
            source_per_record = root / "source.per_record.tsv"
            source_per_record.write_text(
                "record\tlength\tstatus\tcontains_truth\ttruth_kmer_precision\t"
                "novel_kmers\tuncontained_truth_kmer_supported\t"
                "best_truth_kmer_transcript\tbest_truth_kmer_coverage\t"
                "best_truth_record_kmer_fraction\thits\n"
                "bad_source\t100\ttruth_contained\t0\t1.0\t0\t0\ttruthA\t0.7\t1.0\t"
                "truthA:0-100:+\n"
                "good_source\t100\tuncontained\t0\t1.0\t0\t1\ttruthB\t0.6\t0.8\t"
                "truthB:10-120:+\n"
                "good_source2\t100\tuncontained\t0\t1.0\t0\t1\ttruthC\t0.5\t0.8\t"
                "truthC:20-120:+\n"
            )
            truth = root / "truth.fa"
            truth.write_text(
                f">truthA\n{'A' * 100}\n"
                f">truthB\n{'C' * 140}\n"
                f">truthC\n{'G' * 150}\n"
            )
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--candidate-per-record",
                    f"sample={candidate_per_record}",
                    "--source-per-record",
                    f"sample={source_per_record}",
                    "--truth",
                    f"sample={truth}",
                    "--out",
                    str(root / "summary.tsv"),
                    "--recommendation-out",
                    str(recommendations),
                    "--min-candidate-truth-evaluated",
                    "1",
                    "--min-candidate-contains-extra-component-records",
                    "1",
                    "--min-candidate-contains-extra-anchor-score",
                    "80",
                    "--min-extra-terminal-path-candidate-truth-supported",
                    "1",
                    "--min-extra-terminal-path-truth-class-improved",
                    "1",
                    "--min-extra-terminal-path-terminal-gap-improved",
                    "1",
                    "--min-extra-one-ended-path-candidate-truth-supported",
                    "1",
                    "--min-extra-one-ended-path-truth-class-improved",
                    "1",
                    "--min-extra-one-ended-path-terminal-gap-improved",
                    "1",
                    "--min-extra-one-ended-path-coverage-improved",
                    "1",
                    "--min-extra-one-ended-path-same-truth-hit",
                    "1",
                    "--min-truth-class-improved",
                    "1",
                    "--min-terminal-gap-improved",
                    "1",
                    "--max-extra-terminal-path-candidate-truth-uncontained",
                    "0",
                    "--max-extra-terminal-path-truth-class-worsened",
                    "0",
                    "--max-extra-terminal-path-terminal-gap-worsened",
                    "0",
                    "--max-extra-one-ended-path-candidate-truth-uncontained",
                    "0",
                    "--max-extra-one-ended-path-truth-class-worsened",
                    "0",
                    "--max-extra-one-ended-path-terminal-gap-worsened",
                    "0",
                    "--max-extra-one-ended-path-coverage-worsened",
                    "0",
                    "--max-extra-one-ended-path-changed-truth-hit",
                    "0",
                    "--max-truth-class-worsened",
                    "0",
                    "--max-terminal-gap-worsened",
                    "0",
                    "--max-candidate-uncontained-novel",
                    "0",
                    "--summary-filter",
                    "sample=species=arabidopsis",
                    "--summary-filter",
                    "sample=scenario=degraded",
                ],
                check=True,
            )

            rows = read_tsv(recommendations)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["recommended"], "true")
            self.assertEqual(rows[0]["recommendation_status"], "recommended")
            self.assertEqual(rows[0]["mate_kind"], "extension_shared")
            self.assertEqual(rows[0]["candidate_contains_component_records_max"], "2.000000")
            self.assertEqual(rows[0]["candidate_contains_extra_component_records_max"], "1.000000")
            self.assertEqual(rows[0]["candidate_contains_extra_anchor_score_max"], "90.000000")
            self.assertEqual(rows[0]["extra_terminal_path_candidate_truth_supported"], "1")
            self.assertEqual(rows[0]["extra_terminal_path_truth_class_improved"], "1")
            self.assertEqual(rows[0]["extra_terminal_path_terminal_gap_improved"], "1")
            self.assertEqual(rows[0]["extra_one_ended_path_candidate_rows"], "1")
            self.assertEqual(rows[0]["extra_one_ended_path_candidate_truth_supported"], "1")
            self.assertEqual(rows[0]["extra_one_ended_path_truth_class_improved"], "1")
            self.assertEqual(rows[0]["extra_one_ended_path_terminal_gap_improved"], "1")
            self.assertEqual(rows[0]["extra_one_ended_path_coverage_improved"], "1")
            self.assertEqual(rows[0]["extra_one_ended_path_coverage_worsened"], "0")
            self.assertEqual(rows[0]["extra_one_ended_path_coverage_delta_evaluated"], "1")
            self.assertEqual(rows[0]["extra_one_ended_path_same_truth_hit"], "1")
            self.assertEqual(rows[0]["extra_one_ended_path_changed_truth_hit"], "0")
            self.assertEqual(rows[0]["extra_one_ended_path_truth_hit_evaluated"], "1")
            self.assertEqual(rows[0]["extra_one_ended_path_branch_risk_rows"], "1")
            self.assertEqual(
                rows[0]["extra_one_ended_path_branch_risk_candidate_truth_uncontained"],
                "0",
            )
            self.assertEqual(
                rows[0]["extra_one_ended_path_branch_risk_truth_class_worsened"],
                "0",
            )
            self.assertEqual(
                rows[0]["extra_one_ended_path_branch_risk_coverage_worsened"],
                "0",
            )
            self.assertEqual(
                rows[0]["extra_one_ended_path_branch_risk_divergence_units_median"],
                "2.000000",
            )
            self.assertEqual(
                rows[0]["extra_one_ended_path_branch_risk_divergence_units_max"],
                "2.000000",
            )
            self.assertEqual(
                rows[0]["extra_one_ended_path_branch_risk_source_unique_units_max"],
                "1.000000",
            )
            self.assertEqual(
                rows[0]["extra_one_ended_path_branch_risk_mate_unique_units_max"],
                "1.000000",
            )
            self.assertEqual(
                rows[0]["extra_one_ended_path_branch_risk_extra_anchor_score_max"],
                "85.000000",
            )
            self.assertEqual(rows[0]["one_ended_branch_risk_rescue_rows"], "1")
            self.assertEqual(
                rows[0]["one_ended_branch_risk_rescue_candidate_truth_supported"],
                "1",
            )
            self.assertEqual(
                rows[0]["one_ended_branch_risk_rescue_truth_class_improved"],
                "1",
            )
            self.assertEqual(
                rows[0]["one_ended_branch_risk_rescue_truth_class_worsened"],
                "0",
            )
            self.assertEqual(
                rows[0]["one_ended_branch_risk_rescue_coverage_improved"],
                "1",
            )
            self.assertEqual(
                rows[0]["one_ended_branch_risk_rescue_coverage_worsened"],
                "0",
            )
            self.assertEqual(
                rows[0]["one_ended_branch_risk_rescue_divergence_units_max"],
                "2.000000",
            )
            self.assertEqual(rows[0]["truth_class_improved"], "2")
            self.assertEqual(rows[0]["terminal_gap_improved"], "2")
            self.assertEqual(
                rows[0]["required_report_sum"],
                "read_terminal_mate_union_summary_terminal_gap_improved>=1",
            )
            self.assertEqual(
                rows[0]["candidate_delta_gate"],
                "recall_failure_completion_extend_then_stitch_transcripts<=-1",
            )
            self.assertEqual(
                rows[0]["required_eval_sum_delta"],
                "interval_covered_75_recall>=0",
            )
            self.assertEqual(
                rows[0]["required_summary_sum_delta"],
                "recall_failure_completion_extend_then_stitch_transcripts<=-1",
            )
            self.assertEqual(rows[0]["group"], "species=arabidopsis,scenario=degraded")
            self.assertEqual(
                rows[0]["summary_filter_args"],
                "--variant-delta-summary-filter species=arabidopsis "
                "--variant-delta-summary-filter scenario=degraded",
            )

            failed = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--candidate-per-record",
                    f"sample={candidate_per_record}",
                    "--source-per-record",
                    f"sample={source_per_record}",
                    "--truth",
                    f"sample={truth}",
                    "--out",
                    str(root / "summary.rejected.tsv"),
                    "--recommendation-out",
                    str(root / "recommendations.rejected.tsv"),
                    "--min-candidate-contains-truth",
                    "1",
                    "--require-recommendation",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn("no mate-union recommendation", failed.stderr)
            rejected = read_tsv(root / "recommendations.rejected.tsv")
            self.assertEqual(rejected[0]["recommended"], "false")
            self.assertIn(
                "candidate_contains_truth_below_min",
                rejected[0]["recommendation_reason"],
            )

            failed_extra = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--candidate-per-record",
                    f"sample={candidate_per_record}",
                    "--source-per-record",
                    f"sample={source_per_record}",
                    "--truth",
                    f"sample={truth}",
                    "--out",
                    str(root / "summary.extra_rejected.tsv"),
                    "--recommendation-out",
                    str(root / "recommendations.extra_rejected.tsv"),
                    "--min-candidate-contains-extra-component-records",
                    "2",
                    "--require-recommendation",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(failed_extra.returncode, 0)
            extra_rejected = read_tsv(root / "recommendations.extra_rejected.tsv")
            self.assertEqual(extra_rejected[0]["recommended"], "false")
            self.assertIn(
                "candidate_contains_extra_component_records_below_min",
                extra_rejected[0]["recommendation_reason"],
            )

            failed_extra_score = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--candidate-per-record",
                    f"sample={candidate_per_record}",
                    "--source-per-record",
                    f"sample={source_per_record}",
                    "--truth",
                    f"sample={truth}",
                    "--out",
                    str(root / "summary.extra_score_rejected.tsv"),
                    "--recommendation-out",
                    str(root / "recommendations.extra_score_rejected.tsv"),
                    "--min-candidate-contains-extra-anchor-score",
                    "100",
                    "--require-recommendation",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(failed_extra_score.returncode, 0)
            extra_score_rejected = read_tsv(root / "recommendations.extra_score_rejected.tsv")
            self.assertEqual(extra_score_rejected[0]["recommended"], "false")
            self.assertIn(
                "candidate_contains_extra_anchor_score_below_min",
                extra_score_rejected[0]["recommendation_reason"],
            )

            failed_terminal_path = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--candidate-per-record",
                    f"sample={candidate_per_record}",
                    "--source-per-record",
                    f"sample={source_per_record}",
                    "--truth",
                    f"sample={truth}",
                    "--out",
                    str(root / "summary.terminal_path_rejected.tsv"),
                    "--recommendation-out",
                    str(root / "recommendations.terminal_path_rejected.tsv"),
                    "--min-extra-terminal-path-terminal-gap-improved",
                    "2",
                    "--require-recommendation",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(failed_terminal_path.returncode, 0)
            terminal_path_rejected = read_tsv(
                root / "recommendations.terminal_path_rejected.tsv"
            )
            self.assertEqual(terminal_path_rejected[0]["recommended"], "false")
            self.assertIn(
                "extra_terminal_path_terminal_gap_improved_below_min",
                terminal_path_rejected[0]["recommendation_reason"],
            )

            failed_one_ended_path = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--candidate-per-record",
                    f"sample={candidate_per_record}",
                    "--source-per-record",
                    f"sample={source_per_record}",
                    "--truth",
                    f"sample={truth}",
                    "--out",
                    str(root / "summary.one_ended_path_rejected.tsv"),
                    "--recommendation-out",
                    str(root / "recommendations.one_ended_path_rejected.tsv"),
                    "--min-extra-one-ended-path-terminal-gap-improved",
                    "2",
                    "--require-recommendation",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(failed_one_ended_path.returncode, 0)
            one_ended_path_rejected = read_tsv(
                root / "recommendations.one_ended_path_rejected.tsv"
            )
            self.assertEqual(one_ended_path_rejected[0]["recommended"], "false")
            self.assertIn(
                "extra_one_ended_path_terminal_gap_improved_below_min",
                one_ended_path_rejected[0]["recommendation_reason"],
            )

            failed_one_ended_coverage = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--candidate-per-record",
                    f"sample={candidate_per_record}",
                    "--source-per-record",
                    f"sample={source_per_record}",
                    "--truth",
                    f"sample={truth}",
                    "--out",
                    str(root / "summary.one_ended_coverage_rejected.tsv"),
                    "--recommendation-out",
                    str(root / "recommendations.one_ended_coverage_rejected.tsv"),
                    "--min-extra-one-ended-path-coverage-improved",
                    "2",
                    "--require-recommendation",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(failed_one_ended_coverage.returncode, 0)
            one_ended_coverage_rejected = read_tsv(
                root / "recommendations.one_ended_coverage_rejected.tsv"
            )
            self.assertEqual(one_ended_coverage_rejected[0]["recommended"], "false")
            self.assertIn(
                "extra_one_ended_path_coverage_improved_below_min",
                one_ended_coverage_rejected[0]["recommendation_reason"],
            )

            failed_one_ended_branch_risk = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--candidate-per-record",
                    f"sample={candidate_per_record}",
                    "--source-per-record",
                    f"sample={source_per_record}",
                    "--truth",
                    f"sample={truth}",
                    "--out",
                    str(root / "summary.one_ended_branch_risk_rejected.tsv"),
                    "--recommendation-out",
                    str(root / "recommendations.one_ended_branch_risk_rejected.tsv"),
                    "--min-extra-one-ended-path-candidate-truth-supported",
                    "1",
                    "--max-extra-one-ended-path-branch-risk-rows",
                    "0",
                    "--require-recommendation",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(failed_one_ended_branch_risk.returncode, 0)
            one_ended_branch_risk_rejected = read_tsv(
                root / "recommendations.one_ended_branch_risk_rejected.tsv"
            )
            self.assertEqual(
                one_ended_branch_risk_rejected[0]["recommended"],
                "false",
            )
            self.assertIn(
                "extra_one_ended_path_branch_risk_rows_above_max",
                one_ended_branch_risk_rejected[0]["recommendation_reason"],
            )

            failed_one_ended_branch_divergence = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--candidate-per-record",
                    f"sample={candidate_per_record}",
                    "--source-per-record",
                    f"sample={source_per_record}",
                    "--truth",
                    f"sample={truth}",
                    "--out",
                    str(root / "summary.one_ended_branch_divergence_rejected.tsv"),
                    "--recommendation-out",
                    str(root / "recommendations.one_ended_branch_divergence_rejected.tsv"),
                    "--min-extra-one-ended-path-candidate-truth-supported",
                    "1",
                    "--max-extra-one-ended-path-branch-risk-divergence-units",
                    "1",
                    "--require-recommendation",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(failed_one_ended_branch_divergence.returncode, 0)
            one_ended_branch_divergence_rejected = read_tsv(
                root / "recommendations.one_ended_branch_divergence_rejected.tsv"
            )
            self.assertEqual(
                one_ended_branch_divergence_rejected[0]["recommended"],
                "false",
            )
            self.assertIn(
                "extra_one_ended_path_branch_risk_divergence_units_above_max",
                one_ended_branch_divergence_rejected[0]["recommendation_reason"],
            )

            failed_one_ended_rescue_divergence = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--candidate-per-record",
                    f"sample={candidate_per_record}",
                    "--source-per-record",
                    f"sample={source_per_record}",
                    "--truth",
                    f"sample={truth}",
                    "--out",
                    str(root / "summary.one_ended_rescue_divergence_rejected.tsv"),
                    "--recommendation-out",
                    str(root / "recommendations.one_ended_rescue_divergence_rejected.tsv"),
                    "--min-one-ended-branch-risk-rescue-rows",
                    "1",
                    "--max-one-ended-branch-risk-rescue-divergence-units",
                    "1",
                    "--require-recommendation",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            self.assertNotEqual(failed_one_ended_rescue_divergence.returncode, 0)
            one_ended_rescue_divergence_rejected = read_tsv(
                root / "recommendations.one_ended_rescue_divergence_rejected.tsv"
            )
            self.assertEqual(
                one_ended_rescue_divergence_rejected[0]["recommended"],
                "false",
            )
            self.assertIn(
                "one_ended_branch_risk_rescue_divergence_units_above_max",
                one_ended_rescue_divergence_rejected[0]["recommendation_reason"],
            )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
