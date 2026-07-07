#!/usr/bin/env python3
"""Tests for compare.py Swiss-Prot candidate calibration helpers."""

from __future__ import annotations

import argparse
import csv
import tempfile
import unittest
from pathlib import Path

from bench import compare


class CompareSwissProtCandidateCalibrationTest(unittest.TestCase):
    def test_candidate_replay_selected_truth_summary(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            selected = root / "selected.tsv"
            selected.write_text(
                "output_id\n"
                "swissprot_candidate_replay_1\n"
                "swissprot_candidate_replay_2\n"
                "swissprot_candidate_replay_3\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tstatus\tcontains_truth\tbest_truth_kmer_coverage\t"
                "best_truth_record_kmer_fraction\ttruth_kmer_precision\t"
                "best_truth_kmer_transcript\tcontained_in_truth\trecord_kmers\t"
                "truth_kmer_hits\tnovel_kmers\n"
                "swissprot_candidate_replay_1\ttruth_contained\t0\t0.95\t0.90\t1.0\t"
                "tx1\t1\t20\t19\t0\n"
                "swissprot_candidate_replay_2\tuncontained\t1\t0.55\t0.60\t0.8\t"
                "tx2\t0\t20\t11\t2\n"
                "base_1\tuncontained\t0\t1.0\t1.0\t0.7\n"
            )
            records_out = root / "selected_truth.tsv"

            summary = compare.summarize_swissprot_candidate_replay_selected_truth(
                selected,
                per_record,
                records_out,
            )

            self.assertEqual(summary["selected_truth_records"], "2")
            self.assertEqual(summary["selected_truth_missing_records"], "1")
            self.assertEqual(summary["selected_truth_contained_records"], "1")
            self.assertEqual(summary["selected_truth_uncontained_records"], "1")
            self.assertEqual(summary["selected_truth_contains_truth_records"], "1")
            self.assertEqual(summary["selected_truth_near_full_records"], "1")
            self.assertEqual(summary["selected_truth_high_partial_records"], "0")
            self.assertEqual(summary["selected_truth_mid_partial_records"], "1")
            self.assertEqual(summary["selected_truth_low_partial_records"], "0")
            self.assertEqual(
                summary["selected_truth_near_full_output_ids"],
                "swissprot_candidate_replay_1",
            )
            self.assertEqual(
                summary["selected_truth_extension_worklist_output_ids"],
                "swissprot_candidate_replay_1",
            )
            self.assertEqual(
                summary["selected_truth_min_best_truth_kmer_coverage"],
                "0.55",
            )
            self.assertEqual(
                summary["selected_truth_mean_best_truth_kmer_coverage"],
                "0.75",
            )
            self.assertEqual(
                summary["selected_truth_max_best_truth_kmer_coverage"],
                "0.95",
            )
            self.assertEqual(
                summary["selected_truth_mean_best_truth_record_kmer_fraction"],
                "0.75",
            )
            self.assertEqual(
                summary["selected_truth_mean_truth_kmer_precision"],
                "0.9",
            )
            with records_out.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 3)
            self.assertEqual(rows[0]["output_id"], "swissprot_candidate_replay_1")
            self.assertEqual(rows[0]["selected_truth_status"], "truth_contained")
            self.assertEqual(rows[0]["best_truth_kmer_transcript"], "tx1")
            self.assertEqual(rows[0]["selected_truth_completion_class"], "near_full")
            self.assertEqual(rows[0]["selected_truth_extension_priority"], "1")
            self.assertEqual(rows[0]["selected_truth_extension_action"], "extend_near_full")
            self.assertEqual(rows[1]["selected_truth_completion_class"], "mid_partial")
            self.assertEqual(rows[1]["selected_truth_extension_priority"], "")
            self.assertEqual(rows[1]["selected_truth_extension_action"], "not_selected")
            self.assertEqual(rows[2]["selected_truth_status"], "missing_truth_eval")
            self.assertEqual(
                rows[2]["selected_truth_completion_class"],
                "missing_truth_eval",
            )

    def test_summary_fields_include_swissprot_replay_stitch_policy_counters(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "summary.tsv"
            compare.write_summary(
                summary,
                [
                    {
                        "tool": "mintx",
                        "replicate": "1",
                        "status": "ok",
                        "swissprot_candidate_replay_stitch_audit": "audit.tsv",
                        "swissprot_candidate_replay_stitched_selected_left_policy_longest_groups": "8",
                        "swissprot_candidate_replay_stitched_selected_left_policy_shortest_groups": "2",
                        "swissprot_candidate_replay_stitched_selected_left_outlier_records": "3",
                        "swissprot_candidate_replay_stitched_selected_left_outlier_record_bases": "717",
                        "swissprot_candidate_replay_stitched_selected_right_policy_longest_groups": "9",
                        "swissprot_candidate_replay_stitched_selected_right_policy_shortest_groups": "1",
                        "swissprot_candidate_replay_stitched_selected_right_outlier_records": "1",
                        "swissprot_candidate_replay_stitched_selected_right_outlier_record_bases": "949",
                        "swissprot_candidate_replay_stitch_audit_summary_status": "ok",
                        "swissprot_candidate_replay_stitch_audit_summary_rows": "2",
                        "swissprot_candidate_replay_stitch_audit_summary_left_truth_safe_shortest_groups": "1",
                    }
                ],
            )

            with summary.open(newline="") as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))

            self.assertEqual(
                row[
                    "swissprot_candidate_replay_stitched_selected_left_policy_longest_groups"
                ],
                "8",
            )
            self.assertEqual(
                row[
                    "swissprot_candidate_replay_stitched_selected_left_policy_shortest_groups"
                ],
                "2",
            )
            self.assertEqual(
                row["swissprot_candidate_replay_stitched_selected_left_outlier_records"],
                "3",
            )
            self.assertEqual(
                row[
                    "swissprot_candidate_replay_stitched_selected_left_outlier_record_bases"
                ],
                "717",
            )
            self.assertEqual(
                row[
                    "swissprot_candidate_replay_stitched_selected_right_policy_longest_groups"
                ],
                "9",
            )
            self.assertEqual(
                row[
                    "swissprot_candidate_replay_stitched_selected_right_policy_shortest_groups"
                ],
                "1",
            )
            self.assertEqual(
                row["swissprot_candidate_replay_stitched_selected_right_outlier_records"],
                "1",
            )
            self.assertEqual(
                row[
                    "swissprot_candidate_replay_stitched_selected_right_outlier_record_bases"
                ],
                "949",
            )
            self.assertEqual(
                row["swissprot_candidate_replay_stitch_audit"],
                "audit.tsv",
            )
            self.assertEqual(
                row["swissprot_candidate_replay_stitch_audit_summary_status"],
                "ok",
            )
            self.assertEqual(
                row["swissprot_candidate_replay_stitch_audit_summary_rows"],
                "2",
            )
            self.assertEqual(
                row[
                    "swissprot_candidate_replay_stitch_audit_summary_left_truth_safe_shortest_groups"
                ],
                "1",
            )

    def test_calibration_request_auto_enables_summary_and_annotate(self) -> None:
        args = argparse.Namespace(
            mintx_swissprot_guide="off",
            mintx_swissprot_candidate_summary=None,
            mintx_swissprot_candidate_summary_calibration="auto",
            mintx_db_dir=None,
            mintx_swissprot_fasta=None,
            mintx_swissprot_release=None,
            mintx_swissprot_url=None,
            mintx_no_auto_download_db=False,
            mintx_diamond_bin="diamond",
            mintx_swissprot_diamond_threads=1,
            mintx_swissprot_evidence_out=None,
            mintx_swissprot_candidate_fasta=["manual=manual.fa"],
            mintx_swissprot_top_hit_min_bitscore_margin=5.0,
        )

        self.assertEqual(
            compare.mintx_swissprot_candidate_summary_output_value(args),
            "auto",
        )
        self.assertEqual(compare.mintx_swissprot_guide_mode(args), "annotate")
        self.assertEqual(
            compare.mintx_swissprot_args(args, Path("out"), "mintx"),
            [
                "--swissprot-guide",
                "annotate",
                "--diamond-bin",
                "diamond",
                "--swissprot-diamond-threads",
                "1",
                "--swissprot-candidate-fasta",
                "manual=manual.fa",
                "--swissprot-candidate-summary",
                "out/mintx.swissprot.candidates.tsv",
                "--swissprot-top-hit-min-bitscore-margin",
                "5.0",
            ],
        )

    def test_swissprot_summary_auto_enables_native_candidate_surfaces(self) -> None:
        args = argparse.Namespace(
            mintx_swissprot_candidate_summary=None,
            mintx_swissprot_candidate_summary_calibration="auto",
            mintx_swissprot_candidate_replay=None,
            mintx_swissprot_candidate_fasta=[],
            mintx_component_source_sink_candidates=None,
            mintx_component_source_sink_candidate_records=None,
            mintx_component_boundary_join_candidates=None,
            mintx_component_boundary_join_candidate_sweep=None,
            mintx_component_read_terminal_candidates=None,
            mintx_component_read_terminal_candidate_summary=None,
        )

        self.assertEqual(
            compare.mintx_component_source_sink_candidate_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_source_sink_candidate_records_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_boundary_join_candidate_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_read_terminal_candidate_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_read_terminal_candidate_summary_output_value(args),
            "auto",
        )

        args.mintx_component_source_sink_candidates = "source_sink.fa"
        args.mintx_component_source_sink_candidate_records = "source_sink.tsv"
        args.mintx_component_boundary_join_candidates = "boundary.fa"
        self.assertEqual(
            compare.mintx_component_source_sink_candidate_output_value(args),
            "source_sink.fa",
        )
        self.assertEqual(
            compare.mintx_component_source_sink_candidate_records_output_value(args),
            "source_sink.tsv",
        )
        self.assertEqual(
            compare.mintx_component_boundary_join_candidate_output_value(args),
            "boundary.fa",
        )

        args.mintx_component_source_sink_candidates = None
        args.mintx_component_source_sink_candidate_records = None
        args.mintx_component_boundary_join_candidates = None
        args.mintx_swissprot_candidate_fasta = ["manual=manual.fa"]
        self.assertIsNone(
            compare.mintx_component_source_sink_candidate_output_value(args)
        )
        self.assertIsNone(
            compare.mintx_component_source_sink_candidate_records_output_value(args)
        )
        self.assertIsNone(
            compare.mintx_component_boundary_join_candidate_output_value(args)
        )
        self.assertIsNone(
            compare.mintx_component_read_terminal_candidate_output_value(args)
        )
        self.assertIsNone(
            compare.mintx_component_read_terminal_candidate_summary_output_value(args)
        )

    def test_open_read_terminal_flanks_only_changes_candidate_only_scan(self) -> None:
        args = argparse.Namespace(
            mintx_swissprot_candidate_replay_open_read_terminal_flanks=True,
            mintx_component_read_terminal_extend=False,
            mintx_component_read_terminal_extend_direction="prefix",
            mintx_component_read_terminal_extend_min_support=2,
            mintx_component_read_terminal_extend_suffix_min_support=3,
            mintx_component_read_terminal_extend_min_raw_kmer_count=2,
            mintx_component_read_terminal_extend_min_novel_kmer_fraction=0.12,
        )

        self.assertTrue(compare.mintx_swissprot_open_read_terminal_flanks(args))
        self.assertEqual(compare.mintx_read_terminal_candidate_direction(args), "both")
        self.assertEqual(compare.mintx_read_terminal_candidate_min_support(args), 1)
        self.assertEqual(
            compare.mintx_read_terminal_candidate_suffix_min_support(args),
            1,
        )
        self.assertEqual(
            compare.mintx_read_terminal_candidate_min_raw_kmer_count(args),
            1,
        )
        self.assertEqual(
            compare.mintx_read_terminal_candidate_min_novel_kmer_fraction(args),
            0.0,
        )

        args.mintx_component_read_terminal_extend = True
        self.assertFalse(compare.mintx_swissprot_open_read_terminal_flanks(args))
        self.assertEqual(compare.mintx_read_terminal_candidate_direction(args), "prefix")
        self.assertEqual(compare.mintx_read_terminal_candidate_min_support(args), 2)
        self.assertEqual(
            compare.mintx_read_terminal_candidate_suffix_min_support(args),
            3,
        )

    def test_swissprot_sources_and_queries_include_posthoc_read_terminal(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            main_summary = root / "mintx.swissprot.candidates.tsv"
            read_terminal_summary = (
                root / "mintx.component_read_terminal_candidates.swissprot.candidates.tsv"
            )
            read_terminal_fasta = root / "mintx.component_read_terminal_candidates.fa"
            main_summary.write_text("label\tquery_id\n")
            read_terminal_summary.write_text("label\tquery_id\n")
            read_terminal_fasta.write_text(">rt1\nACGT\n")
            args = argparse.Namespace(
                mintx_swissprot_candidate_summary=None,
                mintx_swissprot_candidate_summary_calibration="auto",
                mintx_swissprot_candidate_replay=None,
            )
            report_row = {
                "report_swissprot_candidate_summary": str(main_summary),
                "swissprot_extra_candidate_1_label": "component_read_terminal_candidates",
                "swissprot_extra_candidate_1_query": str(read_terminal_fasta),
                "swissprot_extra_candidate_summary_1_label": "read_terminal",
                "swissprot_extra_candidate_summary_1_path": str(read_terminal_summary),
            }

            self.assertEqual(
                compare.swissprot_candidate_summary_sources(args, root, report_row),
                [
                    ("mintx", main_summary),
                    ("read_terminal", read_terminal_summary),
                ],
            )
            self.assertEqual(
                compare.swissprot_candidate_query_specs(report_row),
                [("component_read_terminal_candidates", read_terminal_fasta)],
            )

    def test_run_candidate_calibration_with_truth(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidate_summary = root / "mintx.swissprot.candidates.tsv"
            candidate_summary.write_text(
                "label\tquery_id\tquery_len\tevidence_path\thits\taccessions\t"
                "top_accession\ttop_subject\ttop_bitscore\tsecond_bitscore\t"
                "top_bitscore_margin\ttop_hit_ambiguous\ttop_hsps\t"
                "top_query_span_nt\ttop_query_cover_fraction\t"
                "top_subject_span_aa\ttop_subject_start\ttop_subject_end\t"
                "top_subject_monotonic\ttop_frame\ttop_frame_consistent\t"
                "protein_guidance_class\n"
                "manual\tq1\t12\tevidence.tsv\t2\tP1\tP1\tsp|P1|GOOD\t"
                "80.0\t20.0\t60.0\tfalse\t2\t12\t1.000000\t4\t1\t4\t"
                "true\t1\ttrue\tstrong_unique\n"
                "manual\tq2\t12\tevidence.tsv\t2\tP2,P3\tP2\tsp|P2|AMB\t"
                "40.0\t38.0\t2.0\ttrue\t1\t3\t0.250000\t1\t1\t1\t"
                "true\t1\ttrue\tambiguous_top_hit\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q1\nAAACCCGGGTTT\n>q2\nTTTCCCAAAGGG\n")
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAACCCGGGTTT\n")
            args = argparse.Namespace(
                mintx_swissprot_candidate_summary=None,
                mintx_swissprot_candidate_summary_calibration="auto",
                mintx_swissprot_candidate_summary_gate_field=[
                    "top_query_cover_fraction"
                ],
                mintx_swissprot_candidate_summary_min_truth_supported_recall=1.0,
                mintx_swissprot_candidate_summary_min_truth_uncontained_drop_rate=1.0,
                mintx_swissprot_candidate_summary_min_truth_supported_total=1,
                mintx_swissprot_candidate_summary_min_truth_uncontained_total=1,
                mintx_swissprot_candidate_summary_replay_preset="full-chase",
                truth=str(truth),
                eval_k=3,
                k=3,
            )
            report_row = {
                "report_swissprot_candidate_summary": str(candidate_summary),
                "report_swissprot_candidate_annotations": "1",
                "report_swissprot_candidate_1_label": "manual",
                "report_swissprot_candidate_1_query": str(candidates),
            }

            result = compare.run_swissprot_candidate_summary_calibration(
                args,
                root,
                report_row,
            )

            self.assertEqual(result["swissprot_candidate_calibration_status"], "ok")
            self.assertEqual(
                result["swissprot_candidate_calibration_truth_status"],
                "ok",
            )
            self.assertEqual(
                result["swissprot_candidate_calibration_truth_eval_count"],
                "1",
            )
            self.assertEqual(result["swissprot_candidate_calibration_rows"], "2")
            self.assertEqual(
                result["swissprot_candidate_calibration_truth_supported_records"],
                "1",
            )
            self.assertEqual(
                result["swissprot_candidate_calibration_truth_uncontained_records"],
                "1",
            )
            self.assertEqual(result["swissprot_candidate_calibration_recommended"], "true")
            self.assertEqual(
                result["swissprot_candidate_calibration_recommended_filter_expression"],
                "top_query_cover_fraction>=1.000000",
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-as-assembly",
                result["swissprot_candidate_calibration_recommended_compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-recommendations auto",
                result["swissprot_candidate_calibration_recommended_compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-same-top-accession",
                result["swissprot_candidate_calibration_recommended_compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-compatible-protein-coordinates",
                result["swissprot_candidate_calibration_recommended_compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-max-gap-aa 1",
                result["swissprot_candidate_calibration_recommended_compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-protein-coordinate-flank-order",
                result["swissprot_candidate_calibration_recommended_compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-consistent-protein-frames",
                result["swissprot_candidate_calibration_recommended_compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-guard-scope required-flanks",
                result["swissprot_candidate_calibration_recommended_compare_arg"],
            )
            self.assertIn(
                "--mintx-component-preset degraded-recall-full-chase",
                result["swissprot_candidate_calibration_recommended_compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-dedupe-selected-contained",
                result["swissprot_candidate_calibration_recommended_compare_arg"],
            )
            self.assertEqual(
                result["swissprot_candidate_calibration_recommended_kept_hit_records"],
                "1",
            )
            self.assertIn(
                "--replay-compare-preset full-chase",
                result["swissprot_candidate_calibration_command"],
            )
            self.assertTrue(
                result[
                    "swissprot_candidate_calibration_recommended_compare_variant"
                ].startswith("swissprot_replay_full-chase_")
            )
            self.assertIn(
                "--compare-variant",
                result[
                    "swissprot_candidate_calibration_recommended_compare_variant_arg"
                ],
            )
            self.assertTrue(
                Path(result["swissprot_candidate_calibration_records"]).exists()
            )
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            args.mintx_swissprot_candidate_replay = "auto"
            args.mintx_swissprot_candidate_replay_as_assembly = True
            args.mintx_swissprot_candidate_replay_require_recommendation = True
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks = True
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_same_top_accession = (
                True
            )
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_compatible_protein_coordinates = (
                True
            )
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_protein_coordinate_max_gap_aa = (
                2
            )
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_protein_coordinate_flank_order = (
                True
            )
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_protein_coordinate_flank_order_slack_aa = (
                1
            )
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_consistent_protein_frames = (
                True
            )
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_guard_scope = (
                "required-flanks"
            )
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_left_policy = (
                "shortest-if-window"
            )
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_left_window_min_bases = (
                10
            )
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_left_window_max_bases = (
                20
            )
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_right_policy = (
                "shortest-if-window"
            )
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_right_window_min_bases = (
                15
            )
            args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_right_window_max_bases = (
                30
            )
            args.mintx_swissprot_candidate_fasta = []

            replay_result = compare.run_swissprot_candidate_replay(
                args,
                root,
                base,
                report_row,
                result,
            )

            self.assertEqual(replay_result["swissprot_candidate_replay_status"], "ok")
            self.assertEqual(
                replay_result["swissprot_candidate_replay_selected_records"],
                "1",
            )
            self.assertEqual(
                replay_result["swissprot_candidate_replay_filter_expression"],
                "top_query_cover_fraction>=1.000000",
            )
            self.assertIn(
                "--stitch-contained-base-flanks-left-policy shortest-if-window",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-left-window-min-bases 10",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-left-window-max-bases 20",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-right-policy shortest-if-window",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-right-window-min-bases 15",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-right-window-max-bases 30",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-audit-out",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-require-same-top-accession",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-require-compatible-protein-coordinates",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-protein-coordinate-max-gap-aa 2",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-require-protein-coordinate-flank-order",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-protein-coordinate-flank-order-slack-aa 1",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-require-consistent-protein-frames",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertIn(
                "--stitch-contained-base-flanks-guard-scope required-flanks",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertTrue(
                Path(replay_result["swissprot_candidate_replay_stitch_audit"]).exists()
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_same_top_accession_required"
                ],
                "true",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_protein_coordinate_guard_required"
                ],
                "true",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_protein_coordinate_order_required"
                ],
                "true",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_protein_coordinate_order_slack_aa"
                ],
                "1",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_guard_scope"
                ],
                "required-flanks",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_protein_frame_guard_required"
                ],
                "true",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_left_policy_longest_groups"
                ],
                "0",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_left_policy_shortest_groups"
                ],
                "0",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_left_outlier_records"
                ],
                "0",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_left_outlier_record_bases"
                ],
                "0",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_right_policy_longest_groups"
                ],
                "0",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_right_policy_shortest_groups"
                ],
                "0",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_right_outlier_records"
                ],
                "0",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitched_selected_right_outlier_record_bases"
                ],
                "0",
            )
            self.assertEqual(
                replay_result["_assembly_override"],
                str(root / "mintx.swissprot_candidate_replay.fa"),
            )

    def test_candidate_replay_lifts_left_stitch_audit_summary(self) -> None:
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
                "mintx\tsummary.tsv\tmanual\tleft_short\t6\t1.000000\t"
                "strong_unique\tP1\tsp|P1|LS\t80.0\t60.0\ttruth_contained\t"
                "truth_supported\tprefix\t2\t2\t10.0\n"
                "mintx\tsummary.tsv\tmanual\tleft_long\t7\t1.000000\t"
                "strong_unique\tP2\tsp|P2|LL\t80.0\t60.0\tuncontained\t"
                "truth_uncontained\tprefix\t3\t3\t10.0\n"
                "mintx\tsummary.tsv\tmanual\tright\t6\t1.000000\t"
                "strong_unique\tP3\tsp|P3|R\t80.0\t60.0\ttruth_contained\t"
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
            candidates = root / "manual.fa"
            candidates.write_text(
                ">left_short\nAACCCC\n"
                ">left_long\nAAACCCC\n"
                ">right\nCCCCGG\n"
            )
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            args = argparse.Namespace(
                mintx_swissprot_candidate_replay="auto",
                mintx_swissprot_candidate_replay_as_assembly=False,
                mintx_swissprot_candidate_replay_require_recommendation=True,
                mintx_swissprot_candidate_replay_dedupe_selected_contained=False,
                mintx_swissprot_candidate_replay_drop_base_contained_by_selected=True,
                mintx_swissprot_candidate_replay_stitch_contained_base_flanks=True,
                mintx_swissprot_candidate_replay_stitch_contained_base_flanks_recommendations="auto",
                mintx_swissprot_candidate_replay_stitch_contained_base_flanks_left_policy="shortest-if-terminal-window",
                mintx_swissprot_candidate_replay_stitch_contained_base_flanks_left_window_min_bases=2,
                mintx_swissprot_candidate_replay_stitch_contained_base_flanks_left_window_max_bases=3,
                mintx_swissprot_candidate_replay_stitch_contained_base_flanks_right_policy="longest",
                mintx_swissprot_candidate_replay_stitch_contained_base_flanks_right_window_min_bases=0,
                mintx_swissprot_candidate_replay_stitch_contained_base_flanks_right_window_max_bases=0,
                mintx_swissprot_candidate_fasta=[],
            )
            report_row = {
                "report_swissprot_candidate_annotations": "1",
                "report_swissprot_candidate_1_label": "manual",
                "report_swissprot_candidate_1_query": str(candidates),
            }
            calibration_result = {
                "swissprot_candidate_calibration_records": str(records),
                "swissprot_candidate_calibration_recommendations": str(recommendation),
            }

            replay_result = compare.run_swissprot_candidate_replay(
                args,
                root,
                base,
                report_row,
                calibration_result,
            )

            self.assertEqual(replay_result["swissprot_candidate_replay_status"], "ok")
            self.assertIn(
                "--stitch-contained-base-flanks-recommendations",
                replay_result["swissprot_candidate_replay_command"],
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_recommendation_auto_probe_status"
                ],
                "ok",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_recommendation_auto_summary_status"
                ],
                "ok",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_recommendation_auto_recommended_sides"
                ],
                "left",
            )
            self.assertNotIn(
                "--stitch-contained-base-flanks-recommendations",
                replay_result[
                    "swissprot_candidate_replay_stitch_recommendation_auto_command"
                ],
            )
            self.assertTrue(
                Path(
                    replay_result[
                        "swissprot_candidate_replay_stitch_recommendation_auto_recommendations"
                    ]
                ).exists()
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_status"
                ],
                "applied",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_applied_sides"
                ],
                "left",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_audit_summary_status"
                ],
                "ok",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_audit_summary_rows"
                ],
                "1",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_audit_summary_left_effective_shortest_groups"
                ],
                "1",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_audit_summary_left_outlier_records"
                ],
                "1",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_audit_summary_left_truth_safe_shortest_groups"
                ],
                "1",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_audit_summary_left_truth_unsafe_shortest_groups"
                ],
                "0",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_audit_recommended_sides"
                ],
                "left",
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_audit_left_recommendation_recommended"
                ],
                "true",
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-left-policy shortest-if-terminal-window",
                replay_result[
                    "swissprot_candidate_replay_stitch_audit_left_recommendation_compare_arg"
                ],
            )
            self.assertEqual(
                replay_result[
                    "swissprot_candidate_replay_stitch_audit_right_recommendation_recommended"
                ],
                "false",
            )
            self.assertTrue(
                Path(
                    replay_result["swissprot_candidate_replay_stitch_audit_summary"]
                ).exists()
            )
            self.assertTrue(
                Path(
                    replay_result["swissprot_candidate_replay_stitch_audit_records"]
                ).exists()
            )
            self.assertTrue(
                Path(
                    replay_result[
                        "swissprot_candidate_replay_stitch_audit_recommendations"
                    ]
                ).exists()
            )


if __name__ == "__main__":
    unittest.main()
