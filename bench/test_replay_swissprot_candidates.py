#!/usr/bin/env python3
"""Tests for replay_swissprot_candidates.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("replay_swissprot_candidates.py")


class ReplaySwissProtCandidatesTest(unittest.TestCase):
    def test_replays_only_records_passing_recommended_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq1\t12\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|GOOD\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq2\t12\t0.250000\tambiguous_top_hit\tP2\t"
                "sp|P2|AMB\t40.0\t2.0\tuncontained\ttruth_uncontained\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t1\t1\t1.000000\t1\t1\t1.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q1\nAAACCCGGGTTT\n>q2\nTTTCCCAAAGGG\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn(">base1", replay_text)
            self.assertIn("record_id=q1", replay_text)
            self.assertNotIn("record_id=q2", replay_text)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["status"], "ok")
            self.assertEqual(summary_row["selected_records"], "1")
            self.assertEqual(summary_row["output_records"], "2")
            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["record_id"], "q1")
            self.assertEqual(selected_row["truth_class"], "truth_supported")

    def test_can_require_protein_guidance_class(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq1\t12\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|GOOD\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq2\t12\t1.000000\tambiguous_top_hit\tP2\t"
                "sp|P2|AMB\t78.0\t1.0\tuncontained\ttruth_uncontained\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t1\t1\t1.000000\t1\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q1\nAAACCCGGGTTT\n>q2\nTTTCCCAAAGGG\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--require-protein-guidance-class",
                    "strong_unique",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn("record_id=q1", replay_text)
            self.assertNotIn("record_id=q2", replay_text)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_records"], "1")
            self.assertEqual(summary_row["protein_guidance_required_classes"], "strong_unique")
            self.assertEqual(summary_row["protein_guidance_filtered_records"], "1")
            self.assertEqual(summary_row["selected_strong_unique_records"], "1")
            self.assertEqual(summary_row["selected_strong_unique_fraction"], "1.000000")
            self.assertEqual(summary_row["selected_ambiguous_top_hit_records"], "0")
            self.assertEqual(summary_row["selected_ambiguous_top_hit_fraction"], "0.000000")
            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["protein_guidance_class"], "strong_unique")

    def test_can_require_candidate_label(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "read_terminal\tsummary.tsv\tcomponent_boundary_join_candidates\tbj1\t12\t"
                "1.000000\tstrong_unique\tP1\tsp|P1|BJ\t80.0\t60.0\t"
                "truth_contained\ttruth_supported\n"
                "read_terminal\tsummary.tsv\tcomponent_read_terminal_candidates\trt1\t12\t"
                "1.000000\tstrong_unique\tP2\tsp|P2|RT\t90.0\t70.0\t"
                "truth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t0\t0\t0.000000\t0\n"
                "read_terminal\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t1\t1\t1.000000\t0\t0\t0.000000\t0\n"
            )
            boundary_join = root / "boundary_join.fa"
            boundary_join.write_text(">bj1\nCCCCAAAAGGGG\n")
            read_terminal = root / "read_terminal.fa"
            read_terminal.write_text(">rt1\nAAACCCGGGTTT\n")
            base = root / "base.fa"
            base.write_text(">base1\nGGGG\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"component_boundary_join_candidates={boundary_join}",
                    "--candidate-fasta",
                    f"component_read_terminal_candidates={read_terminal}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--require-candidate-label",
                    "component_read_terminal_candidates",
                    "--require-recommendation-label",
                    "read_terminal",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn("record_id=rt1", replay_text)
            self.assertNotIn("record_id=bj1", replay_text)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["recommendation_label"], "read_terminal")
            self.assertEqual(summary_row["recommendation_required_labels"], "read_terminal")
            self.assertEqual(
                summary_row["candidate_label_required"],
                "component_read_terminal_candidates",
            )
            self.assertEqual(summary_row["candidate_label_filtered_records"], "1")
            self.assertEqual(summary_row["selected_records"], "1")
            selected_row = read_tsv(selected)[0]
            self.assertEqual(
                selected_row["candidate_label"],
                "component_read_terminal_candidates",
            )

    def test_can_filter_by_min_top_query_cover_fraction(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\thigh\t12\t0.900000\tstrong_unique\tP1\t"
                "sp|P1|HIGH\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tlow\t12\t0.400000\tstrong_unique\tP2\t"
                "sp|P2|LOW\t70.0\t50.0\tuncontained\ttruth_uncontained\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t0.100000\t"
                "top_query_cover_fraction>=0.100000\t1\t1\t1.000000\t1\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">high\nAAACCCGGGTTT\n>low\nTTTCCCAAAGGG\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--min-top-query-cover-fraction",
                    "0.8",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn("record_id=high", replay_text)
            self.assertNotIn("record_id=low", replay_text)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["min_top_query_cover_fraction"], "0.800000")
            self.assertEqual(summary_row["top_query_cover_filtered_records"], "1")
            self.assertEqual(summary_row["selected_records"], "1")

    def test_can_filter_by_min_read_terminal_source_mean_cov(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\t"
                "read_terminal_source_mean_cov\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\thigh_cov\t12\t0.900000\tstrong_unique\t"
                "7.500000\tP1\tsp|P1|HIGH\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tlow_cov\t12\t0.900000\tstrong_unique\t"
                "2.000000\tP2\tsp|P2|LOW\t70.0\t50.0\tuncontained\ttruth_uncontained\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t0.100000\t"
                "top_query_cover_fraction>=0.100000\t1\t1\t1.000000\t1\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">high_cov\nAAACCCGGGTTT\n>low_cov\nTTTCCCAAAGGG\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--min-read-terminal-source-mean-cov",
                    "5.0",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn("record_id=high_cov", replay_text)
            self.assertNotIn("record_id=low_cov", replay_text)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["min_read_terminal_source_mean_cov"], "5.000000")
            self.assertEqual(
                summary_row["read_terminal_source_mean_cov_filtered_records"],
                "1",
            )
            self.assertEqual(summary_row["selected_records"], "1")

    def test_can_require_paired_contained_base_flanks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tleft\t12\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tright\t12\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|RIGHT\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tlonely\t12\t1.000000\tstrong_unique\tP2\t"
                "sp|P2|LONELY\t70.0\t50.0\ttruth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t3\t3\t1.000000\t0\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(
                ">left\nAAABASESEQ\n>right\nBASESEQTTT\n>lonely\nCCCLONESEQ\n"
            )
            base = root / "base.fa"
            base.write_text(">base1\nBASESEQ\n>base2\nLONESEQ\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--require-paired-contained-base-flanks",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn("record_id=left", replay_text)
            self.assertIn("record_id=right", replay_text)
            self.assertNotIn("record_id=lonely", replay_text)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["paired_contained_base_flanks_required"], "true")
            self.assertEqual(summary_row["paired_contained_base_flank_groups"], "1")
            self.assertEqual(summary_row["paired_contained_base_flank_filtered_records"], "1")
            self.assertEqual(summary_row["selected_records"], "3")
            self.assertEqual(summary_row["materialized_selected_records"], "2")

    def test_can_drop_unstitched_selected_when_stitching(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tleft\t12\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tright\t12\t1.000000\tstrong_unique\tP2\t"
                "sp|P2|RIGHT\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t0\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">left\nAAABASESEQ\n>right\nBASESEQTTT\n")
            base = root / "base.fa"
            base.write_text(">base1\nBASESEQ\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--stitch-contained-base-flanks",
                    "--stitch-contained-base-flanks-require-same-top-accession",
                    "--drop-unstitched-selected-when-stitching",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn(">base1", replay_text)
            self.assertNotIn("record_id=left", replay_text)
            self.assertNotIn("record_id=right", replay_text)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["stitched_selected_records"], "0")
            self.assertEqual(summary_row["dropped_unstitched_selected_records"], "2")
            self.assertEqual(summary_row["materialized_selected_records"], "0")

    def test_prefers_recommended_row_and_filters_matching_run_label(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tmain.tsv\tmanual\tq_main\t12\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|MAIN\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "read_terminal\treadterm.tsv\tcomponent_read_terminal_candidates\trt1\t12\t"
                "1.000000\tstrong_unique\tP2\tsp|P2|RT\t90.0\t70.0\t"
                "truth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tmain.tsv\tfalse\tno gate passed recommendation floors\t\t\t\t\t"
                "0\t0\t0.000000\t0\t0\t0.000000\t0\n"
                "read_terminal\treadterm.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t1\t1\t1.000000\t0\t0\t0.000000\t0\n"
            )
            manual = root / "manual.fa"
            manual.write_text(">q_main\nCCCC\n")
            read_terminal = root / "read_terminal.fa"
            read_terminal.write_text(">rt1\nAAACCCGGGTTT\n")
            base = root / "base.fa"
            base.write_text(">base1\nGGGG\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={manual}",
                    "--candidate-fasta",
                    f"component_read_terminal_candidates={read_terminal}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn("record_id=rt1", replay_text)
            self.assertNotIn("record_id=q_main", replay_text)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["recommendation_label"], "read_terminal")
            self.assertEqual(summary_row["selected_records"], "1")
            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["run_label"], "read_terminal")
            self.assertEqual(selected_row["candidate_label"], "component_read_terminal_candidates")

    def test_can_dedupe_selected_and_drop_base_records_contained_by_selected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq1\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|Q1\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq2\t7\t1.000000\tstrong_unique\tP2\t"
                "sp|P2|Q2\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq3\t8\t1.000000\tstrong_unique\tP3\t"
                "sp|P3|Q3\t90.0\t70.0\ttruth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t3\t3\t1.000000\t0\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q1\nAACCCCT\n>q2\nAACCCCT\n>q3\nTTGGGGAA\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n>base2\nGGGG\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--dedupe-selected-contained",
                    "--drop-base-contained-by-selected",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertNotIn(">base1", replay_text)
            self.assertNotIn(">base2", replay_text)
            self.assertIn("record_id=q1", replay_text)
            self.assertNotIn("record_id=q2", replay_text)
            self.assertIn("record_id=q3", replay_text)
            selected_rows = read_tsv(selected)
            self.assertEqual([row["record_id"] for row in selected_rows], ["q1", "q3"])
            self.assertEqual(
                [row["output_id"] for row in selected_rows],
                ["swissprot_candidate_replay_1", "swissprot_candidate_replay_2"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_records"], "3")
            self.assertEqual(summary_row["materialized_selected_records"], "2")
            self.assertEqual(summary_row["dropped_selected_contained_records"], "1")
            self.assertEqual(summary_row["retained_base_records"], "0")
            self.assertEqual(summary_row["dropped_base_contained_records"], "2")
            self.assertEqual(summary_row["output_records"], "2")

    def test_can_stitch_selected_flanks_around_contained_base_record(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq_left\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq_right\t7\t1.000000\tstrong_unique\tP2\t"
                "sp|P2|RIGHT\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t0\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q_left\nAAACCCC\n>q_right\nCCCCGGG\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--stitch-contained-base-flanks",
                    "--drop-base-contained-by-selected",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn("AAACCCCGGG", replay_text)
            self.assertNotIn(">base1", replay_text)
            self.assertNotIn("record_id=q_left", replay_text)
            self.assertNotIn("record_id=q_right", replay_text)
            selected_rows = read_tsv(selected)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["record_id"], "stitch_base1")
            self.assertEqual(selected_rows[0]["sequence_bases"], "10")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_records"], "2")
            self.assertEqual(summary_row["materialized_selected_records"], "1")
            self.assertEqual(summary_row["stitched_selected_records"], "1")
            self.assertEqual(summary_row["stitched_selected_added_bases"], "3")
            self.assertEqual(summary_row["dropped_selected_stitched_records"], "2")
            self.assertEqual(summary_row["dropped_base_contained_records"], "1")
            self.assertEqual(summary_row["output_records"], "1")

    def test_same_top_accession_guard_allows_matching_flank_stitch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq_left\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq_right\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|RIGHT\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t0\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q_left\nAAACCCC\n>q_right\nCCCCGGG\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay = root / "replay.fa"
            summary = root / "summary.tsv"
            audit = root / "audit.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--summary-out",
                    str(summary),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit),
                    "--stitch-contained-base-flanks",
                    "--stitch-contained-base-flanks-require-same-top-accession",
                ],
                check=True,
            )

            self.assertIn("AAACCCCGGG", replay.read_text())
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["stitched_selected_records"], "1")
            self.assertEqual(
                summary_row["stitched_selected_same_top_accession_required"],
                "true",
            )
            self.assertEqual(
                summary_row["stitched_selected_same_top_accession_rejected_groups"],
                "0",
            )
            audit_row = read_tsv(audit)[0]
            self.assertEqual(audit_row["same_top_accession_required"], "true")
            self.assertEqual(audit_row["same_top_accession"], "true")
            self.assertEqual(audit_row["top_accessions"], "P1")

    def test_same_top_accession_guard_rejects_mixed_flank_stitch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq_left\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq_right\t7\t1.000000\tstrong_unique\tP2\t"
                "sp|P2|RIGHT\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t0\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q_left\nAAACCCC\n>q_right\nCCCCGGG\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"
            audit = root / "audit.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit),
                    "--stitch-contained-base-flanks",
                    "--stitch-contained-base-flanks-require-same-top-accession",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertNotIn("AAACCCCGGG", replay_text)
            self.assertIn("record_id=q_left", replay_text)
            self.assertIn("record_id=q_right", replay_text)
            self.assertEqual([row["record_id"] for row in read_tsv(selected)], ["q_left", "q_right"])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["stitched_selected_records"], "0")
            self.assertEqual(
                summary_row["stitched_selected_same_top_accession_required"],
                "true",
            )
            self.assertEqual(
                summary_row["stitched_selected_same_top_accession_rejected_groups"],
                "1",
            )
            self.assertEqual(read_tsv(audit), [])

    def test_protein_coordinate_guard_allows_overlapping_same_accession_flanks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttop_subject_start\t"
                "top_subject_end\ttop_subject_monotonic\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq_left\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\t10\t30\ttrue\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq_right\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|RIGHT\t80.0\t60.0\t25\t45\ttrue\ttruth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t0\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q_left\nAAACCCC\n>q_right\nCCCCGGG\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay = root / "replay.fa"
            summary = root / "summary.tsv"
            audit = root / "audit.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--summary-out",
                    str(summary),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit),
                    "--stitch-contained-base-flanks",
                    "--stitch-contained-base-flanks-require-compatible-protein-coordinates",
                ],
                check=True,
            )

            self.assertIn("AAACCCCGGG", replay.read_text())
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["stitched_selected_records"], "1")
            self.assertEqual(
                summary_row["stitched_selected_protein_coordinate_guard_required"],
                "true",
            )
            self.assertEqual(
                summary_row["stitched_selected_protein_coordinate_rejected_groups"],
                "0",
            )
            audit_row = read_tsv(audit)[0]
            self.assertEqual(audit_row["protein_coordinate_guard_required"], "true")
            self.assertEqual(audit_row["protein_coordinate_compatible"], "true")
            self.assertEqual(audit_row["protein_coordinate_gap_aa"], "0")
            self.assertEqual(audit_row["protein_coordinate_intervals"], "q_left:10-30,q_right:25-45")

    def test_protein_coordinate_flank_order_guard_rejects_reversed_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttop_subject_start\t"
                "top_subject_end\ttop_subject_monotonic\ttop_frame\t"
                "top_frame_consistent\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq_left\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\t25\t45\ttrue\t1\ttrue\t"
                "truth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq_right\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|RIGHT\t80.0\t60.0\t10\t30\ttrue\t1\ttrue\t"
                "truth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t0\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q_left\nAAACCCC\n>q_right\nCCCCGGG\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay_without_order = root / "replay.without_order.fa"
            summary_without_order = root / "summary.without_order.tsv"
            audit_without_order = root / "audit.without_order.tsv"
            replay_with_order = root / "replay.with_order.fa"
            selected_with_order = root / "selected.with_order.tsv"
            summary_with_order = root / "summary.with_order.tsv"
            audit_with_order = root / "audit.with_order.tsv"

            common_args = [
                sys.executable,
                str(SCRIPT),
                "--records",
                str(records),
                "--recommendation",
                str(recommendation),
                "--candidate-fasta",
                f"manual={candidates}",
                "--base-assembly",
                str(base),
                "--stitch-contained-base-flanks",
                "--stitch-contained-base-flanks-require-same-top-accession",
                "--stitch-contained-base-flanks-require-compatible-protein-coordinates",
                "--stitch-contained-base-flanks-require-consistent-protein-frames",
                "--drop-base-contained-by-selected",
            ]

            subprocess.run(
                common_args
                + [
                    "--out",
                    str(replay_without_order),
                    "--summary-out",
                    str(summary_without_order),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit_without_order),
                ],
                check=True,
            )
            self.assertIn("AAACCCCGGG", replay_without_order.read_text())
            without_order_summary = read_tsv(summary_without_order)[0]
            self.assertEqual(without_order_summary["stitched_selected_records"], "1")
            without_order_audit = read_tsv(audit_without_order)[0]
            self.assertEqual(without_order_audit["protein_coordinate_compatible"], "true")
            self.assertEqual(without_order_audit["protein_coordinate_flank_order"], "false")

            subprocess.run(
                common_args
                + [
                    "--out",
                    str(replay_with_order),
                    "--selected-out",
                    str(selected_with_order),
                    "--summary-out",
                    str(summary_with_order),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit_with_order),
                    "--audit-rejected-stitch-groups",
                    "--stitch-contained-base-flanks-require-protein-coordinate-flank-order",
                ],
                check=True,
            )
            self.assertNotIn("AAACCCCGGG", replay_with_order.read_text())
            self.assertEqual([row["record_id"] for row in read_tsv(selected_with_order)], ["q_left", "q_right"])
            with_order_summary = read_tsv(summary_with_order)[0]
            self.assertEqual(with_order_summary["stitched_selected_records"], "0")
            self.assertEqual(
                with_order_summary[
                    "stitched_selected_protein_coordinate_order_required"
                ],
                "true",
            )
            self.assertEqual(
                with_order_summary[
                    "stitched_selected_protein_coordinate_order_rejected_groups"
                ],
                "1",
            )
            with_order_audit = read_tsv(audit_with_order)
            self.assertEqual(len(with_order_audit), 1)
            self.assertEqual(
                with_order_audit[0]["guard_rejection"],
                "protein_coordinate_order",
            )
            self.assertEqual(
                with_order_audit[0]["protein_coordinate_flank_order"],
                "false",
            )

    def test_protein_coordinate_flank_order_guard_allows_nested_left_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttop_subject_start\t"
                "top_subject_end\ttop_subject_monotonic\ttop_frame\t"
                "top_frame_consistent\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq_left\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\t15\t25\ttrue\t1\ttrue\t"
                "truth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq_right\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|RIGHT\t80.0\t60.0\t10\t30\ttrue\t1\ttrue\t"
                "truth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t0\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q_left\nAAACCCC\n>q_right\nCCCCGGG\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"
            audit = root / "audit.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit),
                    "--stitch-contained-base-flanks",
                    "--stitch-contained-base-flanks-require-same-top-accession",
                    "--stitch-contained-base-flanks-require-compatible-protein-coordinates",
                    "--stitch-contained-base-flanks-require-protein-coordinate-flank-order",
                    "--stitch-contained-base-flanks-require-consistent-protein-frames",
                    "--drop-base-contained-by-selected",
                ],
                check=True,
            )

            self.assertIn("AAACCCCGGG", replay.read_text())
            self.assertEqual([row["record_id"] for row in read_tsv(selected)], ["stitch_base1"])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["stitched_selected_records"], "1")
            self.assertEqual(
                summary_row["stitched_selected_protein_coordinate_order_rejected_groups"],
                "0",
            )
            audit_row = read_tsv(audit)[0]
            self.assertEqual(audit_row["protein_coordinate_flank_order"], "true")
            self.assertEqual(audit_row["protein_coordinate_left_intervals"], "q_left:15-25")
            self.assertEqual(audit_row["protein_coordinate_right_intervals"], "q_right:10-30")

    def test_protein_coordinate_flank_order_guard_allows_one_aa_slack_when_configured(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttop_subject_start\t"
                "top_subject_end\ttop_subject_monotonic\ttop_frame\t"
                "top_frame_consistent\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq_left\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\t15\t31\ttrue\t1\ttrue\t"
                "truth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq_right\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|RIGHT\t80.0\t60.0\t10\t30\ttrue\t1\ttrue\t"
                "truth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t0\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q_left\nAAACCCC\n>q_right\nCCCCGGG\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay_strict = root / "replay.strict.fa"
            selected_strict = root / "selected.strict.tsv"
            summary_strict = root / "summary.strict.tsv"
            audit_strict = root / "audit.strict.tsv"
            replay_slack = root / "replay.slack.fa"
            selected_slack = root / "selected.slack.tsv"
            summary_slack = root / "summary.slack.tsv"
            audit_slack = root / "audit.slack.tsv"

            common_args = [
                sys.executable,
                str(SCRIPT),
                "--records",
                str(records),
                "--recommendation",
                str(recommendation),
                "--candidate-fasta",
                f"manual={candidates}",
                "--base-assembly",
                str(base),
                "--stitch-contained-base-flanks",
                "--stitch-contained-base-flanks-require-same-top-accession",
                "--stitch-contained-base-flanks-require-compatible-protein-coordinates",
                "--stitch-contained-base-flanks-require-protein-coordinate-flank-order",
                "--stitch-contained-base-flanks-require-consistent-protein-frames",
                "--drop-base-contained-by-selected",
            ]

            subprocess.run(
                common_args
                + [
                    "--out",
                    str(replay_strict),
                    "--selected-out",
                    str(selected_strict),
                    "--summary-out",
                    str(summary_strict),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit_strict),
                ],
                check=True,
            )
            self.assertNotIn("AAACCCCGGG", replay_strict.read_text())
            self.assertEqual([row["record_id"] for row in read_tsv(selected_strict)], ["q_left", "q_right"])
            strict_summary = read_tsv(summary_strict)[0]
            self.assertEqual(
                strict_summary["stitched_selected_protein_coordinate_order_slack_aa"],
                "0",
            )
            self.assertEqual(
                strict_summary[
                    "stitched_selected_protein_coordinate_order_rejected_groups"
                ],
                "1",
            )
            self.assertEqual(read_tsv(audit_strict), [])

            subprocess.run(
                common_args
                + [
                    "--out",
                    str(replay_slack),
                    "--selected-out",
                    str(selected_slack),
                    "--summary-out",
                    str(summary_slack),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit_slack),
                    "--stitch-contained-base-flanks-protein-coordinate-flank-order-slack-aa",
                    "1",
                ],
                check=True,
            )
            self.assertIn("AAACCCCGGG", replay_slack.read_text())
            self.assertEqual([row["record_id"] for row in read_tsv(selected_slack)], ["stitch_base1"])
            slack_summary = read_tsv(summary_slack)[0]
            self.assertEqual(
                slack_summary["stitched_selected_protein_coordinate_order_slack_aa"],
                "1",
            )
            self.assertEqual(
                slack_summary[
                    "stitched_selected_protein_coordinate_order_rejected_groups"
                ],
                "0",
            )
            audit_row = read_tsv(audit_slack)[0]
            self.assertEqual(audit_row["protein_coordinate_flank_order_slack_aa"], "1")
            self.assertEqual(audit_row["protein_coordinate_flank_order"], "true")

    def test_protein_coordinate_guard_rejects_distant_same_accession_flanks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttop_subject_start\t"
                "top_subject_end\ttop_subject_monotonic\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq_left\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\t10\t20\ttrue\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq_right\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|RIGHT\t80.0\t60.0\t50\t60\ttrue\ttruth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t0\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q_left\nAAACCCC\n>q_right\nCCCCGGG\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"
            audit = root / "audit.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit),
                    "--stitch-contained-base-flanks",
                    "--stitch-contained-base-flanks-require-compatible-protein-coordinates",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertNotIn("AAACCCCGGG", replay_text)
            self.assertEqual([row["record_id"] for row in read_tsv(selected)], ["q_left", "q_right"])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["stitched_selected_records"], "0")
            self.assertEqual(
                summary_row["stitched_selected_protein_coordinate_guard_required"],
                "true",
            )
            self.assertEqual(
                summary_row["stitched_selected_protein_coordinate_rejected_groups"],
                "1",
            )
            self.assertEqual(read_tsv(audit), [])

    def test_protein_coordinate_guard_allows_one_aa_gap_when_configured(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttop_subject_start\t"
                "top_subject_end\ttop_subject_monotonic\ttop_frame\t"
                "top_frame_consistent\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq_left\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\t10\t20\ttrue\t1\ttrue\t"
                "truth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq_right\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|RIGHT\t80.0\t60.0\t22\t32\ttrue\t1\ttrue\t"
                "truth_contained\ttruth_supported\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t0\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q_left\nAAACCCC\n>q_right\nCCCCGGG\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay_strict = root / "replay.strict.fa"
            summary_strict = root / "summary.strict.tsv"
            audit_strict = root / "audit.strict.tsv"
            replay_gap1 = root / "replay.gap1.fa"
            selected_gap1 = root / "selected.gap1.tsv"
            summary_gap1 = root / "summary.gap1.tsv"
            audit_gap1 = root / "audit.gap1.tsv"

            common_args = [
                sys.executable,
                str(SCRIPT),
                "--records",
                str(records),
                "--recommendation",
                str(recommendation),
                "--candidate-fasta",
                f"manual={candidates}",
                "--base-assembly",
                str(base),
                "--stitch-contained-base-flanks",
                "--stitch-contained-base-flanks-require-same-top-accession",
                "--stitch-contained-base-flanks-require-compatible-protein-coordinates",
                "--stitch-contained-base-flanks-require-consistent-protein-frames",
                "--drop-base-contained-by-selected",
            ]

            subprocess.run(
                common_args
                + [
                    "--out",
                    str(replay_strict),
                    "--summary-out",
                    str(summary_strict),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit_strict),
                ],
                check=True,
            )
            strict_summary = read_tsv(summary_strict)[0]
            self.assertEqual(strict_summary["stitched_selected_records"], "0")
            self.assertEqual(
                strict_summary["stitched_selected_protein_coordinate_rejected_groups"],
                "1",
            )
            self.assertNotIn("AAACCCCGGG", replay_strict.read_text())
            self.assertEqual(read_tsv(audit_strict), [])

            subprocess.run(
                common_args
                + [
                    "--out",
                    str(replay_gap1),
                    "--selected-out",
                    str(selected_gap1),
                    "--summary-out",
                    str(summary_gap1),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit_gap1),
                    "--stitch-contained-base-flanks-protein-coordinate-max-gap-aa",
                    "1",
                ],
                check=True,
            )

            self.assertIn("AAACCCCGGG", replay_gap1.read_text())
            self.assertEqual([row["record_id"] for row in read_tsv(selected_gap1)], ["stitch_base1"])
            gap1_summary = read_tsv(summary_gap1)[0]
            self.assertEqual(gap1_summary["stitched_selected_records"], "1")
            self.assertEqual(
                gap1_summary["stitched_selected_protein_coordinate_max_gap_aa"],
                "1",
            )
            self.assertEqual(
                gap1_summary["stitched_selected_protein_coordinate_rejected_groups"],
                "0",
            )
            audit_row = read_tsv(audit_gap1)[0]
            self.assertEqual(audit_row["protein_coordinate_gap_aa"], "1")
            self.assertEqual(audit_row["protein_coordinate_max_gap_aa"], "1")
            self.assertEqual(
                audit_row["protein_coordinate_intervals"],
                "q_left:10-20,q_right:22-32",
            )
            self.assertEqual(audit_row["protein_frames_consistent"], "true")

    def test_required_guard_scope_ignores_shortest_policy_outlier_coordinates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttop_subject_start\t"
                "top_subject_end\ttop_subject_monotonic\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tleft\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\t10\t30\ttrue\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tright_short\t6\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|RIGHT_SHORT\t80.0\t60.0\t25\t45\ttrue\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tright_long\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|RIGHT_LONG\t80.0\t60.0\t100\t120\ttrue\tuncontained\ttruth_uncontained\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t1\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(
                ">left\nAAACCCC\n"
                ">right_short\nCCCCGG\n"
                ">right_long\nCCCCGGG\n"
            )
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay_all = root / "replay.all.fa"
            selected_all = root / "selected.all.tsv"
            summary_all = root / "summary.all.tsv"
            audit_all = root / "audit.all.tsv"
            replay_required = root / "replay.required.fa"
            selected_required = root / "selected.required.tsv"
            summary_required = root / "summary.required.tsv"
            audit_required = root / "audit.required.tsv"

            common_args = [
                sys.executable,
                str(SCRIPT),
                "--records",
                str(records),
                "--recommendation",
                str(recommendation),
                "--candidate-fasta",
                f"manual={candidates}",
                "--base-assembly",
                str(base),
                "--stitch-contained-base-flanks",
                "--stitch-contained-base-flanks-require-same-top-accession",
                "--stitch-contained-base-flanks-require-compatible-protein-coordinates",
                "--stitch-contained-base-flanks-right-policy",
                "shortest",
                "--drop-base-contained-by-selected",
            ]

            subprocess.run(
                common_args
                + [
                    "--out",
                    str(replay_all),
                    "--selected-out",
                    str(selected_all),
                    "--summary-out",
                    str(summary_all),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit_all),
                ],
                check=True,
            )
            all_summary = read_tsv(summary_all)[0]
            self.assertEqual(all_summary["stitched_selected_guard_scope"], "all-flanks")
            self.assertEqual(all_summary["stitched_selected_records"], "0")
            self.assertEqual(
                all_summary["stitched_selected_protein_coordinate_rejected_groups"],
                "1",
            )
            self.assertNotIn("AAACCCCGG", replay_all.read_text())
            self.assertEqual(read_tsv(audit_all), [])

            subprocess.run(
                common_args
                + [
                    "--out",
                    str(replay_required),
                    "--selected-out",
                    str(selected_required),
                    "--summary-out",
                    str(summary_required),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit_required),
                    "--stitch-contained-base-flanks-guard-scope",
                    "required-flanks",
                ],
                check=True,
            )

            self.assertIn("AAACCCCGG", replay_required.read_text())
            selected_rows = read_tsv(selected_required)
            self.assertEqual([row["record_id"] for row in selected_rows], ["stitch_base1"])
            required_summary = read_tsv(summary_required)[0]
            self.assertEqual(
                required_summary["stitched_selected_guard_scope"],
                "required-flanks",
            )
            self.assertEqual(required_summary["stitched_selected_records"], "1")
            self.assertEqual(
                required_summary["stitched_selected_protein_coordinate_rejected_groups"],
                "0",
            )
            self.assertEqual(required_summary["stitched_selected_right_outlier_records"], "1")
            audit_row = read_tsv(audit_required)[0]
            self.assertEqual(audit_row["guard_scope"], "required-flanks")
            self.assertEqual(audit_row["protein_coordinate_compatible"], "true")
            self.assertEqual(
                audit_row["protein_coordinate_intervals"],
                "left:10-30,right_short:25-45",
            )
            self.assertEqual(audit_row["right_outlier_record_ids"], "right_long")

    def test_required_guard_scope_ignores_shortest_policy_outlier_frames(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttop_subject_start\t"
                "top_subject_end\ttop_subject_monotonic\ttop_frame\t"
                "top_frame_consistent\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tleft\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\t10\t30\ttrue\t1\ttrue\t"
                "truth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tright_short\t6\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|RIGHT_SHORT\t80.0\t60.0\t25\t45\ttrue\t1\ttrue\t"
                "truth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tright_long\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|RIGHT_LONG\t80.0\t60.0\t25\t45\ttrue\t0\tfalse\t"
                "uncontained\ttruth_uncontained\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t1\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(
                ">left\nAAACCCC\n"
                ">right_short\nCCCCGG\n"
                ">right_long\nCCCCGGG\n"
            )
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay_all = root / "replay.all.fa"
            summary_all = root / "summary.all.tsv"
            audit_all = root / "audit.all.tsv"
            replay_required = root / "replay.required.fa"
            selected_required = root / "selected.required.tsv"
            summary_required = root / "summary.required.tsv"
            audit_required = root / "audit.required.tsv"

            common_args = [
                sys.executable,
                str(SCRIPT),
                "--records",
                str(records),
                "--recommendation",
                str(recommendation),
                "--candidate-fasta",
                f"manual={candidates}",
                "--base-assembly",
                str(base),
                "--stitch-contained-base-flanks",
                "--stitch-contained-base-flanks-require-same-top-accession",
                "--stitch-contained-base-flanks-require-compatible-protein-coordinates",
                "--stitch-contained-base-flanks-require-consistent-protein-frames",
                "--stitch-contained-base-flanks-right-policy",
                "shortest",
                "--drop-base-contained-by-selected",
            ]

            subprocess.run(
                common_args
                + [
                    "--out",
                    str(replay_all),
                    "--summary-out",
                    str(summary_all),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit_all),
                ],
                check=True,
            )
            all_summary = read_tsv(summary_all)[0]
            self.assertEqual(all_summary["stitched_selected_records"], "0")
            self.assertEqual(
                all_summary["stitched_selected_protein_frame_guard_required"],
                "true",
            )
            self.assertEqual(
                all_summary["stitched_selected_protein_frame_rejected_groups"],
                "1",
            )
            self.assertNotIn("AAACCCCGG", replay_all.read_text())
            self.assertEqual(read_tsv(audit_all), [])

            subprocess.run(
                common_args
                + [
                    "--out",
                    str(replay_required),
                    "--selected-out",
                    str(selected_required),
                    "--summary-out",
                    str(summary_required),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit_required),
                    "--stitch-contained-base-flanks-guard-scope",
                    "required-flanks",
                ],
                check=True,
            )

            self.assertIn("AAACCCCGG", replay_required.read_text())
            self.assertEqual(
                [row["record_id"] for row in read_tsv(selected_required)],
                ["stitch_base1"],
            )
            required_summary = read_tsv(summary_required)[0]
            self.assertEqual(required_summary["stitched_selected_records"], "1")
            self.assertEqual(
                required_summary["stitched_selected_protein_frame_rejected_groups"],
                "0",
            )
            self.assertEqual(required_summary["stitched_selected_right_outlier_records"], "1")
            audit_row = read_tsv(audit_required)[0]
            self.assertEqual(audit_row["guard_scope"], "required-flanks")
            self.assertEqual(audit_row["protein_frames_consistent"], "true")
            self.assertEqual(
                audit_row["protein_frames"],
                "left:1:true,right_short:1:true",
            )
            self.assertEqual(audit_row["right_outlier_record_ids"], "right_long")

    def test_shortest_right_stitch_policy_drops_long_right_outlier(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq_left\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|LEFT\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq_right_short\t6\t1.000000\tstrong_unique\tP2\t"
                "sp|P2|RIGHT_SHORT\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq_right_long\t9\t1.000000\tstrong_unique\tP3\t"
                "sp|P3|RIGHT_LONG\t80.0\t60.0\tuncontained\ttruth_uncontained\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t1\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(
                ">q_left\nAAACCCC\n"
                ">q_right_short\nCCCCGG\n"
                ">q_right_long\nCCCCGGGGG\n"
            )
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"
            audit = root / "audit.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit),
                    "--stitch-contained-base-flanks",
                    "--stitch-contained-base-flanks-right-policy",
                    "shortest",
                    "--drop-base-contained-by-selected",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn("AAACCCCGG", replay_text)
            self.assertNotIn("CCCCGGGGG", replay_text)
            self.assertNotIn("record_id=q_right_long", replay_text)
            selected_rows = read_tsv(selected)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["record_id"], "stitch_base1")
            self.assertEqual(selected_rows[0]["sequence_bases"], "9")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_records"], "3")
            self.assertEqual(summary_row["materialized_selected_records"], "1")
            self.assertEqual(summary_row["stitched_selected_records"], "1")
            self.assertEqual(
                summary_row["stitched_selected_right_policy_shortest_groups"],
                "1",
            )
            self.assertEqual(summary_row["stitched_selected_right_outlier_records"], "1")
            self.assertEqual(summary_row["dropped_selected_stitched_records"], "3")
            self.assertEqual(summary_row["dropped_base_contained_records"], "1")
            audit_rows = read_tsv(audit)
            self.assertEqual(len(audit_rows), 1)
            self.assertEqual(audit_rows[0]["base_id"], "base1")
            self.assertEqual(audit_rows[0]["effective_right_policy"], "shortest")
            self.assertEqual(audit_rows[0]["chosen_left_bases"], "3")
            self.assertEqual(audit_rows[0]["chosen_right_bases"], "2")
            self.assertEqual(
                audit_rows[0]["right_outlier_record_ids"],
                "q_right_long",
            )

    def test_shortest_if_window_only_shortens_bounded_right_groups(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tleft_wide\t7\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|L1\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tright_wide_short\t6\t1.000000\tstrong_unique\tP2\t"
                "sp|P2|RS1\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tright_wide_long\t9\t1.000000\tstrong_unique\tP3\t"
                "sp|P3|RL1\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tleft_bounded\t6\t1.000000\tstrong_unique\tP4\t"
                "sp|P4|L2\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tright_bounded_short\t6\t1.000000\tstrong_unique\tP5\t"
                "sp|P5|RS2\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tright_bounded_long\t7\t1.000000\tstrong_unique\tP6\t"
                "sp|P6|RL2\t80.0\t60.0\tuncontained\ttruth_uncontained\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t5\t5\t1.000000\t1\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(
                ">left_wide\nAAACCCC\n"
                ">right_wide_short\nCCCCGG\n"
                ">right_wide_long\nCCCCGGGGG\n"
                ">left_bounded\nGGTTTT\n"
                ">right_bounded_short\nTTTTAA\n"
                ">right_bounded_long\nTTTTAAA\n"
            )
            base = root / "base.fa"
            base.write_text(">base_wide\nCCCC\n>base_bounded\nTTTT\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"
            audit = root / "audit.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit),
                    "--stitch-contained-base-flanks",
                    "--stitch-contained-base-flanks-right-policy",
                    "shortest-if-window",
                    "--stitch-contained-base-flanks-right-window-min-bases",
                    "2",
                    "--stitch-contained-base-flanks-right-window-max-bases",
                    "3",
                    "--drop-base-contained-by-selected",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn("AAACCCCGGGGG", replay_text)
            self.assertIn("GGTTTTAA", replay_text)
            self.assertNotIn("GGTTTTAAA", replay_text)
            selected_rows = read_tsv(selected)
            self.assertEqual(
                [row["record_id"] for row in selected_rows],
                ["stitch_base_wide", "stitch_base_bounded"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["stitched_selected_records"], "2")
            self.assertEqual(
                summary_row["stitched_selected_right_policy_longest_groups"],
                "1",
            )
            self.assertEqual(
                summary_row["stitched_selected_right_policy_shortest_groups"],
                "1",
            )
            self.assertEqual(summary_row["stitched_selected_right_outlier_records"], "1")
            self.assertEqual(summary_row["dropped_selected_stitched_records"], "6")
            audit_rows = read_tsv(audit)
            self.assertEqual(
                [row["base_id"] for row in audit_rows],
                ["base_wide", "base_bounded"],
            )
            self.assertEqual(
                [row["effective_right_policy"] for row in audit_rows],
                ["longest", "shortest"],
            )
            self.assertEqual(
                [row["chosen_right_bases"] for row in audit_rows],
                ["5", "2"],
            )
            self.assertEqual(
                audit_rows[1]["right_outlier_record_ids"],
                "right_bounded_long",
            )

    def test_shortest_if_terminal_window_requires_suffix_proxy_match(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\t"
                "truth_class\tread_terminal_side\t"
                "read_terminal_suffix_trimmed_extension_bases\t"
                "read_terminal_trimmed_extension_bases\t"
                "read_terminal_source_mean_cov\n"
                "mintx\tsummary.tsv\tmanual\tleft_proxy\t7\t1.000000\t"
                "strong_unique\tP1\tsp|P1|L1\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\t\t\t\t\n"
                "mintx\tsummary.tsv\tmanual\tright_proxy_short\t6\t1.000000\t"
                "strong_unique\tP2\tsp|P2|RS1\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\tsuffix\t2\t2\t10.0\n"
                "mintx\tsummary.tsv\tmanual\tright_proxy_long\t7\t1.000000\t"
                "strong_unique\tP3\tsp|P3|RL1\t80.0\t60.0\tuncontained\t"
                "truth_uncontained\tsuffix\t3\t3\t10.0\n"
                "mintx\tsummary.tsv\tmanual\tleft_no_proxy\t6\t1.000000\t"
                "strong_unique\tP4\tsp|P4|L2\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\t\t\t\t\n"
                "mintx\tsummary.tsv\tmanual\tright_no_proxy_short\t6\t1.000000\t"
                "strong_unique\tP5\tsp|P5|RS2\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\t\t\t\t\n"
                "mintx\tsummary.tsv\tmanual\tright_no_proxy_long\t7\t1.000000\t"
                "strong_unique\tP6\tsp|P6|RL2\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\t\t\t\t\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t5\t5\t1.000000\t1\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(
                ">left_proxy\nAAACCCC\n"
                ">right_proxy_short\nCCCCGG\n"
                ">right_proxy_long\nCCCCGGG\n"
                ">left_no_proxy\nGGTTTT\n"
                ">right_no_proxy_short\nTTTTAA\n"
                ">right_no_proxy_long\nTTTTAAA\n"
            )
            base = root / "base.fa"
            base.write_text(">base_proxy\nCCCC\n>base_no_proxy\nTTTT\n")
            replay = root / "replay.fa"
            summary = root / "summary.tsv"
            audit = root / "audit.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--summary-out",
                    str(summary),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit),
                    "--stitch-contained-base-flanks",
                    "--stitch-contained-base-flanks-right-policy",
                    "shortest-if-terminal-window",
                    "--stitch-contained-base-flanks-right-window-min-bases",
                    "2",
                    "--stitch-contained-base-flanks-right-window-max-bases",
                    "3",
                    "--drop-base-contained-by-selected",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn("AAACCCCGG", replay_text)
            self.assertNotIn("AAACCCCGGG", replay_text)
            self.assertIn("GGTTTTAAA", replay_text)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["stitched_selected_right_policy_shortest_groups"],
                "1",
            )
            self.assertEqual(
                summary_row["stitched_selected_right_policy_longest_groups"],
                "1",
            )
            self.assertEqual(summary_row["stitched_selected_right_outlier_records"], "1")
            audit_rows = read_tsv(audit)
            self.assertEqual(
                [row["effective_right_policy"] for row in audit_rows],
                ["shortest", "longest"],
            )
            self.assertEqual(
                audit_rows[0]["right_outlier_record_ids"],
                "right_proxy_long",
            )

    def test_shortest_if_terminal_window_can_shorten_prefix_flanks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\t"
                "truth_class\tread_terminal_side\t"
                "read_terminal_prefix_trimmed_extension_bases\t"
                "read_terminal_trimmed_extension_bases\t"
                "read_terminal_source_mean_cov\n"
                "mintx\tsummary.tsv\tmanual\tleft_proxy_short\t6\t1.000000\t"
                "strong_unique\tP1\tsp|P1|LS1\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\tprefix\t2\t2\t10.0\n"
                "mintx\tsummary.tsv\tmanual\tleft_proxy_long\t7\t1.000000\t"
                "strong_unique\tP2\tsp|P2|LL1\t80.0\t60.0\tuncontained\t"
                "truth_uncontained\tprefix\t3\t3\t10.0\n"
                "mintx\tsummary.tsv\tmanual\tright_proxy\t6\t1.000000\t"
                "strong_unique\tP3\tsp|P3|R1\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\t\t\t\t\n"
                "mintx\tsummary.tsv\tmanual\tleft_no_proxy_short\t6\t1.000000\t"
                "strong_unique\tP4\tsp|P4|LS2\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\t\t\t\t\n"
                "mintx\tsummary.tsv\tmanual\tleft_no_proxy_long\t7\t1.000000\t"
                "strong_unique\tP5\tsp|P5|LL2\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\t\t\t\t\n"
                "mintx\tsummary.tsv\tmanual\tright_no_proxy\t6\t1.000000\t"
                "strong_unique\tP6\tsp|P6|R2\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\t\t\t\t\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t5\t5\t1.000000\t1\t0\t0.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(
                ">left_proxy_short\nAACCCC\n"
                ">left_proxy_long\nAAACCCC\n"
                ">right_proxy\nCCCCGG\n"
                ">left_no_proxy_short\nGGTTTT\n"
                ">left_no_proxy_long\nGGGTTTT\n"
                ">right_no_proxy\nTTTTAA\n"
            )
            base = root / "base.fa"
            base.write_text(">base_proxy\nCCCC\n>base_no_proxy\nTTTT\n")
            replay = root / "replay.fa"
            summary = root / "summary.tsv"
            audit = root / "audit.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--summary-out",
                    str(summary),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit),
                    "--stitch-contained-base-flanks",
                    "--stitch-contained-base-flanks-left-policy",
                    "shortest-if-terminal-window",
                    "--stitch-contained-base-flanks-left-window-min-bases",
                    "2",
                    "--stitch-contained-base-flanks-left-window-max-bases",
                    "3",
                    "--drop-base-contained-by-selected",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn("AACCCCGG", replay_text)
            self.assertNotIn("AAACCCCGG", replay_text)
            self.assertIn("GGGTTTTAA", replay_text)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["stitched_selected_left_policy_shortest_groups"],
                "1",
            )
            self.assertEqual(
                summary_row["stitched_selected_left_policy_longest_groups"],
                "1",
            )
            self.assertEqual(summary_row["stitched_selected_left_outlier_records"], "1")
            self.assertEqual(
                summary_row["stitched_selected_right_policy_longest_groups"],
                "2",
            )
            audit_rows = read_tsv(audit)
            self.assertEqual(
                [row["effective_left_policy"] for row in audit_rows],
                ["shortest", "longest"],
            )
            self.assertEqual(
                [row["chosen_left_bases"] for row in audit_rows],
                ["2", "3"],
            )
            self.assertEqual(
                audit_rows[0]["left_outlier_record_ids"],
                "left_proxy_long",
            )

    def test_stitch_recommendations_can_apply_prefix_policy(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\t"
                "truth_class\tread_terminal_side\t"
                "read_terminal_prefix_trimmed_extension_bases\t"
                "read_terminal_trimmed_extension_bases\t"
                "read_terminal_source_mean_cov\n"
                "mintx\tsummary.tsv\tmanual\tleft_proxy_short\t6\t1.000000\t"
                "strong_unique\tP1\tsp|P1|LS1\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\tprefix\t2\t2\t10.0\n"
                "mintx\tsummary.tsv\tmanual\tleft_proxy_long\t7\t1.000000\t"
                "strong_unique\tP2\tsp|P2|LL1\t80.0\t60.0\tuncontained\t"
                "truth_uncontained\tprefix\t3\t3\t10.0\n"
                "mintx\tsummary.tsv\tmanual\tright_proxy\t6\t1.000000\t"
                "strong_unique\tP3\tsp|P3|R1\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\t\t\t\t\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t2\t2\t1.000000\t1\t0\t0.000000\t0\n"
            )
            stitch_recommendations = root / "stitch_recommendations.tsv"
            stitch_recommendations.write_text(
                "side\trecommended\trecommendation_status\trecommendation_reason\t"
                "safe_shortest_groups\tunsafe_shortest_groups\toutlier_records\t"
                "outlier_truth_supported_records\toutlier_truth_uncontained_records\t"
                "chosen_truth_supported_groups\twindow_min_bases\twindow_max_bases\t"
                "compare_arg\tpanel_arg\n"
                "left\ttrue\trecommended\ttruth_safe_shortest_without_truth_unsafe_shortest\t"
                "1\t0\t1\t0\t1\t2\t2\t3\t\t\n"
                "right\tfalse\tno_recommendation\tno_truth_safe_shortest_groups\t"
                "0\t0\t0\t0\t0\t1\t\t\t\t\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(
                ">left_proxy_short\nAACCCC\n"
                ">left_proxy_long\nAAACCCC\n"
                ">right_proxy\nCCCCGG\n"
            )
            base = root / "base.fa"
            base.write_text(">base_proxy\nCCCC\n")
            replay = root / "replay.fa"
            summary = root / "summary.tsv"
            audit = root / "audit.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--summary-out",
                    str(summary),
                    "--stitch-contained-base-flanks-audit-out",
                    str(audit),
                    "--stitch-contained-base-flanks-recommendations",
                    str(stitch_recommendations),
                    "--drop-base-contained-by-selected",
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn("AACCCCGG", replay_text)
            self.assertNotIn("AAACCCCGG", replay_text)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["stitch_contained_base_flanks_recommendation_status"],
                "applied",
            )
            self.assertEqual(
                summary_row["stitch_contained_base_flanks_recommendation_applied_sides"],
                "left",
            )
            self.assertEqual(
                summary_row["stitch_contained_base_flanks_recommendation_left_policy"],
                "shortest-if-terminal-window",
            )
            self.assertEqual(
                summary_row[
                    "stitch_contained_base_flanks_recommendation_left_window_min_bases"
                ],
                "2",
            )
            self.assertEqual(
                summary_row[
                    "stitch_contained_base_flanks_recommendation_left_window_max_bases"
                ],
                "3",
            )
            self.assertEqual(
                summary_row["stitched_selected_left_policy_shortest_groups"],
                "1",
            )
            audit_rows = read_tsv(audit)
            self.assertEqual(audit_rows[0]["requested_left_policy"], "shortest-if-terminal-window")
            self.assertEqual(audit_rows[0]["effective_left_policy"], "shortest")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
