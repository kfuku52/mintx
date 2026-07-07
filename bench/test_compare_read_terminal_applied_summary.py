#!/usr/bin/env python3
"""Tests for compare.py read-terminal applied summary helpers."""

from __future__ import annotations

import argparse
import csv
import tempfile
import unittest
from pathlib import Path

from bench import compare


class CompareReadTerminalAppliedSummaryTest(unittest.TestCase):
    def test_summary_request_enables_auto_applied_tsv_output(self) -> None:
        args = argparse.Namespace(
            mintx_component_read_terminal_applied=None,
            mintx_component_read_terminal_applied_summary="auto",
            mintx_component_read_terminal_mate_union_summary=None,
        )

        self.assertEqual(
            compare.mintx_component_read_terminal_applied_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_read_terminal_applied_args(
                compare.mintx_component_read_terminal_applied_output_value(args),
                Path("out"),
                "mintx",
            ),
            [
                "--component-read-terminal-applied",
                "out/mintx.component_read_terminal_applied.tsv",
            ],
        )
        mate_union_args = argparse.Namespace(
            mintx_component_read_terminal_applied=None,
            mintx_component_read_terminal_applied_summary=None,
            mintx_component_read_terminal_mate_union_summary="auto",
            mintx_component_read_terminal_mate_union_rescue_replay=None,
        )
        self.assertEqual(
            compare.mintx_component_read_terminal_applied_output_value(
                mate_union_args
            ),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_read_terminal_applied_summary_output_value(
                mate_union_args
            ),
            "auto",
        )
        replay_args = argparse.Namespace(
            mintx_component_read_terminal_applied=None,
            mintx_component_read_terminal_applied_summary=None,
            mintx_component_read_terminal_mate_union_summary=None,
            mintx_component_read_terminal_mate_union_rescue_replay="auto",
        )
        self.assertEqual(
            compare.mintx_component_read_terminal_mate_union_summary_output_value(
                replay_args
            ),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_read_terminal_applied_output_value(replay_args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_read_terminal_applied_summary_output_value(
                replay_args
            ),
            "auto",
        )

    def test_run_read_terminal_applied_summary_with_truth(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "mintx.component_read_terminal_applied.tsv"
            fields = [
                "record_idx",
                "record_path",
                "component_id",
                "step",
                "side",
                "extension_bases",
                "sequence_after_max_same_component_shared_record_idx",
                "sequence_after_max_same_component_shared_record_path",
                "sequence_after_max_same_component_shared_bases",
                "sequence_after_max_same_component_shared_fraction",
                "sequence_after",
            ]
            with applied.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                writer.writerow(
                    {
                        "record_idx": "1",
                        "record_path": "u1,u2",
                        "component_id": "7",
                        "step": "1",
                        "side": "prefix",
                        "extension_bases": "6",
                        "sequence_after_max_same_component_shared_record_idx": "2",
                        "sequence_after_max_same_component_shared_record_path": "u1,u2,u3",
                        "sequence_after_max_same_component_shared_bases": "6",
                        "sequence_after_max_same_component_shared_fraction": "0.75",
                        "sequence_after": "AAAAAA",
                    }
                )
            truth = root / "truth.fa"
            truth.write_text(">truthA\nAAAAAA\n")
            args = argparse.Namespace(
                mintx_component_read_terminal_applied=None,
                mintx_component_read_terminal_applied_summary="auto",
                mintx_component_read_terminal_applied_summary_guard=(
                    "terminal-extension-or-overlap"
                ),
                truth=str(truth),
                eval_k=3,
                k=3,
            )

            result = compare.run_read_terminal_applied_summary(args, root)

            self.assertEqual(result["read_terminal_applied_summary_status"], "ok")
            self.assertEqual(result["read_terminal_applied_summary_truth_status"], "ok")
            self.assertEqual(result["read_terminal_applied_summary_rows"], "1")
            self.assertEqual(
                result["read_terminal_applied_summary_final_step_truth_evaluated"],
                "1",
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_target"],
                "terminal-extension-or-overlap",
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_pass_rows"],
                "1",
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_fail_rows"],
                "0",
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_effective_reject_rows"],
                "0",
            )
            self.assertTrue(
                (root / "mintx.component_read_terminal_applied.summary.tsv").exists()
            )
            self.assertTrue(
                (
                    root
                    / "mintx.component_read_terminal_applied.replacement_summary.tsv"
                ).exists()
            )
            self.assertEqual(
                result["read_terminal_applied_summary_replacement_signal"],
                "all_final",
            )
            self.assertEqual(
                result["read_terminal_applied_summary_replacement_truth_contained"],
                "1",
            )
            self.assertTrue(
                (
                    root
                    / "mintx.component_read_terminal_applied.mate_relation_guard_summary.tsv"
                ).exists()
            )

    def test_run_read_terminal_mate_union_summary_with_truth(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "mintx.component_read_terminal_applied.tsv"
            fields = [
                "record_idx",
                "record_path",
                "component_id",
                "step",
                "side",
                "extension_bases",
                "sequence_after_max_same_component_shared_record_idx",
                "sequence_after_max_same_component_shared_record_path",
                "sequence_after_max_same_component_shared_bases",
                "sequence_after_max_same_component_shared_fraction",
                "sequence_after",
            ]
            with applied.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                writer.writerow(
                    {
                        "record_idx": "1",
                        "record_path": "u1,u2",
                        "component_id": "7",
                        "step": "1",
                        "side": "prefix",
                        "extension_bases": "8",
                        "sequence_after_max_same_component_shared_record_idx": "9",
                        "sequence_after_max_same_component_shared_record_path": (
                            "u1,u2,u3"
                        ),
                        "sequence_after_max_same_component_shared_bases": "4",
                        "sequence_after_max_same_component_shared_fraction": "0.5",
                        "sequence_after": "AAAACCCC",
                    }
                )
            (root / "mintx.component_paths.fa").write_text(">MinTx_cp10\nCCCCGGGG\n")
            truth = root / "truth.fa"
            truth.write_text(">truthA\nAAAACCCCGGGG\n")
            args = argparse.Namespace(
                mintx_component_read_terminal_applied=None,
                mintx_component_read_terminal_applied_summary=None,
                mintx_component_read_terminal_applied_summary_guard=(
                    "terminal-extension-or-overlap"
                ),
                mintx_component_read_terminal_mate_union_summary="auto",
                mintx_component_read_terminal_mate_union_min_overlap=4,
                mintx_component_read_terminal_mate_union_alignment_mode="terminal",
                mintx_component_read_terminal_mate_union_mate_kind=[
                    "sequence_after_max_shared"
                ],
                mintx_component_read_terminal_mate_union_require_path_relation=(
                    "terminal_extension_or_overlap"
                ),
                mintx_component_read_terminal_mate_union_fasta_include_contained=False,
                mintx_component_read_terminal_mate_union_summary_require_recommendation=(
                    False
                ),
                truth=str(truth),
                eval_k=3,
                k=3,
            )

            applied_result = compare.run_read_terminal_applied_summary(args, root)
            result = compare.run_read_terminal_mate_union_summary(
                args, root, applied_result
            )

            self.assertEqual(applied_result["read_terminal_applied_summary_status"], "ok")
            self.assertEqual(result["read_terminal_mate_union_summary_status"], "ok")
            self.assertEqual(result["read_terminal_mate_union_probe_status"], "ok")
            self.assertEqual(
                result["read_terminal_mate_union_candidate_truth_status"], "ok"
            )
            self.assertEqual(result["read_terminal_mate_union_summary_rows"], "1")
            self.assertEqual(
                result["read_terminal_mate_union_summary_candidate_truth_evaluated"],
                "1",
            )
            self.assertEqual(
                result["read_terminal_mate_union_summary_terminal_gap_improved"],
                "1",
            )
            self.assertEqual(
                result["read_terminal_mate_union_summary_recommended"], "true"
            )
            self.assertEqual(
                result["read_terminal_mate_union_summary_recommended_mate_kind"],
                "sequence_after_max_shared",
            )
            self.assertTrue(
                (root / "mintx.component_read_terminal_mate_union.summary.tsv").exists()
            )
            self.assertTrue(
                (
                    root
                    / "mintx.component_read_terminal_mate_union_candidates.per_record.tsv"
                ).exists()
            )

    def test_run_read_terminal_mate_union_rescue_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            primary_assembly = root / "mintx.fa"
            primary_assembly.write_text(">existing\nAAAACCCC\n")
            assembly = root / "mintx.component_paths.fa"
            assembly.write_text(">component_only\nCCCCAAAA\n")
            records = root / "mintx.component_read_terminal_mate_union.records.tsv"
            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
                "safe_new\tcomponent_one_ended_terminal_scan\tanchor\t"
                "anchor_union_candidate\tshared_suffix\t1\t2\t0.2\t"
                "unchanged\ttruth_supported\ttruth_contained\t10\t2\t0\t0\n"
                "unsafe_new\tcomponent_one_ended_terminal_scan\tanchor\t"
                "anchor_union_candidate\tshared_suffix\t1\t2\t0.2\t"
                "unchanged\ttruth_uncontained\tuncontained\t10\t1\t0\t0\n"
            )
            candidates = root / "mintx.component_read_terminal_mate_union_candidates.tsv"
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
                "safe_new\tGGGGTTTTAA\tanchor_union_candidate\n"
                "unsafe_new\tTTTTAAAACC\tanchor_union_candidate\n"
            )
            recommendations = (
                root / "mintx.component_read_terminal_mate_union.recommendations.tsv"
            )
            recommendations.write_text(
                "recommended\tmate_kind\talignment_mode\tcandidate_status\n"
                "true\tcomponent_one_ended_terminal_scan\tanchor\t"
                "anchor_union_candidate\n"
            )
            read_terminal_records = (
                root / "mintx.component_read_terminal_candidates.records.tsv"
            )
            read_terminal_records.write_text(
                "candidate_id\tstatus\trecord_idx\tside\tsource_mean_cov\t"
                "source_bridge_support_sum\tcandidate_sequence\n"
                "rt_full\taccepted\t0\tprefix\t9.5\t0\tCCCCGGGGTTTTAA\n"
            )
            truth = root / "truth.fa"
            truth.write_text(">truthA\nAAAACCCCGGGGTTTTAA\n")
            reads = root / "reads.fq"
            reads.write_text("@r1\nAAAACCCC\n+\nIIIIIIII\n")
            args = argparse.Namespace(
                mintx_component_read_terminal_mate_union_rescue_replay="auto",
                mintx_component_read_terminal_mate_union_rescue_replay_select=(
                    "one-ended-branch-risk-rescue"
                ),
                mintx_component_read_terminal_mate_union_rescue_replay_base_assembly="primary-output",
                mintx_component_read_terminal_mate_union_rescue_replay_as_assembly=True,
                mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_gate="eval-safe",
                mintx_component_read_terminal_mate_union_rescue_replay_require_recommendation=True,
                mintx_component_read_terminal_mate_union_rescue_replay_allow_exact_duplicates=False,
                mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_records=True,
                mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_records_min_overlap=3,
                mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates=True,
                mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates_status=[],
                mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates_min_overlap=4,
                mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates_min_source_mean_cov=9.0,
                mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates_min_source_bridge_support_sum=1.0,
                mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates=False,
                mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_min_overlap=3,
                mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_with_assembly_records=True,
                mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_with_assembly_records_min_overlap=3,
                mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_with_component_path_records=True,
                mintx_component_read_terminal_mate_union_rescue_replay_min_candidate_contains_component_records=2,
                mintx_component_read_terminal_mate_union_rescue_replay_min_candidate_contains_extra_component_records=0,
                mintx_component_read_terminal_mate_union_rescue_replay_min_candidate_contains_extra_anchor_score=None,
                mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_output_records=True,
                mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_records=True,
                mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_min_overlap=1000,
                mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_records=True,
                mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_max_add_per_side=480,
                left=str(reads),
                right=None,
                truth=str(truth),
                eval_k=3,
                k=3,
            )
            baseline_result = {
                "eval_status": "ok",
                "eval_full_interval_or_truth_contained_recall": "0.0",
                "eval_partial_or_full_transcript_recall": "0.0",
                "eval_mean_transcript_coverage": "0.0",
                "eval_kmer_recall": "0.0",
                "eval_kmer_precision": "0.0",
                "eval_uncontained_contigs": "1",
                "eval_path_chimeric_rate": "1.0",
            }
            mate_union_result = {
                "read_terminal_mate_union_records": str(records),
                "read_terminal_mate_union_candidates": str(candidates),
                "read_terminal_mate_union_recommendations": str(recommendations),
            }
            read_terminal_candidate_summary = {
                "read_terminal_candidate_summary_records": str(read_terminal_records),
            }

            result = compare.run_read_terminal_mate_union_rescue_replay(
                args,
                root,
                assembly,
                mate_union_result,
                read_terminal_candidate_summary,
                baseline_result,
            )

            self.assertEqual(
                result["read_terminal_mate_union_rescue_replay_status"], "ok"
            )
            self.assertEqual(
                result["read_terminal_mate_union_rescue_replay_base_assembly_mode"],
                "primary-output",
            )
            self.assertEqual(
                result["read_terminal_mate_union_rescue_replay_base_assembly"],
                str(primary_assembly),
            )
            self.assertEqual(
                result["read_terminal_mate_union_rescue_replay_as_assembly"],
                "true",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_as_assembly_gate_status"
                ],
                "passed_eval_safe",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_as_assembly_delta_full_plus"
                ],
                "1",
            )
            self.assertEqual(
                result["read_terminal_mate_union_rescue_replay_selected_record_rows"],
                "2",
            )
            self.assertEqual(
                result["read_terminal_mate_union_rescue_replay_appended_records"],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_input_assembly_stitched_records"
                ],
                "0",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_read_terminal_stitch_candidate_records"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_read_terminal_input_stitched_records"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_assembly_stitch_target_records"
                ],
                "2",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_assembly_stitch_extra_target_records"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_skipped_materialize_gate_candidates"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_max_add_per_side"
                ],
                "80",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_k"
                ],
                "17",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_records"
                ],
                "0",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_min_overlap"
                ],
                "1000",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_records"
                ],
                "0",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_max_add_per_side"
                ],
                "480",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_contained_output_pruned_records"
                ],
                "0",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_contained_output_pruned_bases"
                ],
                "0",
            )
            self.assertEqual(
                result["read_terminal_mate_union_rescue_replay_eval_status"],
                "ok",
            )
            self.assertIn(
                "--min-materialize-candidate-contains-component-records 2",
                result["read_terminal_mate_union_rescue_replay_command"],
            )
            self.assertIn(
                f"--assembly {primary_assembly}",
                result["read_terminal_mate_union_rescue_replay_command"],
            )
            self.assertIn(
                "--stitch-input-assembly-records-min-overlap 3",
                result["read_terminal_mate_union_rescue_replay_command"],
            )
            self.assertIn(
                "--stitch-input-assembly-read-terminal-candidates",
                result["read_terminal_mate_union_rescue_replay_command"],
            )
            self.assertIn(
                f"--stitch-appended-candidates-extra-assembly {assembly}",
                result["read_terminal_mate_union_rescue_replay_command"],
            )
            self.assertIn(
                "--terminal-kmer-extend-k 17",
                result["read_terminal_mate_union_rescue_replay_command"],
            )
            self.assertIn(
                "--terminal-kmer-extend-max-add-per-side 80",
                result["read_terminal_mate_union_rescue_replay_command"],
            )
            self.assertIn(
                "--terminal-kmer-restitch-min-overlap 1000",
                result["read_terminal_mate_union_rescue_replay_command"],
            )
            self.assertIn(
                "--terminal-kmer-restitch-extend-max-add-per-side 480",
                result["read_terminal_mate_union_rescue_replay_command"],
            )
            self.assertEqual(
                result["_assembly_override"],
                str(root / "mintx.component_read_terminal_mate_union_rescue_replay.fa"),
            )
            replay_fasta = (
                root / "mintx.component_read_terminal_mate_union_rescue_replay.fa"
            ).read_text()
            self.assertIn(">existing", replay_fasta)
            self.assertNotIn(">component_only", replay_fasta)
            self.assertIn(">mateunion_rescue|safe_new|", replay_fasta)
            self.assertIn(">mateunion_rescue_read_terminal_input_stitch|", replay_fasta)
            self.assertNotIn("unsafe_new", replay_fasta)

    def test_mate_union_replay_eval_safe_gate_rejects_precision_loss(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            replay = root / "replay.fa"
            replay.write_text(">candidate\nACGT\n")
            args = argparse.Namespace(
                mintx_component_read_terminal_mate_union_rescue_replay_as_assembly=True,
                mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_gate="eval-safe",
                truth=str(root / "truth.fa"),
            )
            result = {
                "read_terminal_mate_union_rescue_replay_status": "ok",
                "read_terminal_mate_union_rescue_replay_appended_records": "1",
                "read_terminal_mate_union_rescue_replay_eval_status": "ok",
                "read_terminal_mate_union_rescue_replay_eval_full_interval_or_truth_contained_recall": "1.0",
                "read_terminal_mate_union_rescue_replay_eval_partial_or_full_transcript_recall": "1.0",
                "read_terminal_mate_union_rescue_replay_eval_mean_transcript_coverage": "1.0",
                "read_terminal_mate_union_rescue_replay_eval_kmer_recall": "1.0",
                "read_terminal_mate_union_rescue_replay_eval_kmer_precision": "0.9",
                "read_terminal_mate_union_rescue_replay_eval_uncontained_contigs": "0",
                "read_terminal_mate_union_rescue_replay_eval_path_chimeric_rate": "0.0",
            }
            baseline_result = {
                "eval_status": "ok",
                "eval_full_interval_or_truth_contained_recall": "0.5",
                "eval_partial_or_full_transcript_recall": "0.5",
                "eval_mean_transcript_coverage": "0.5",
                "eval_kmer_recall": "0.5",
                "eval_kmer_precision": "1.0",
                "eval_uncontained_contigs": "0",
                "eval_path_chimeric_rate": "0.0",
            }

            allowed = (
                compare.read_terminal_mate_union_rescue_replay_as_assembly_allowed(
                    args,
                    result,
                    baseline_result,
                    replay,
                )
            )

            self.assertFalse(allowed)
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_as_assembly_gate_status"
                ],
                "failed_precision_delta",
            )
            self.assertEqual(
                result[
                    "read_terminal_mate_union_rescue_replay_as_assembly_delta_precision"
                ],
                "-0.1",
            )

    def test_summary_metrics_lift_guard_full_truth_counts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            replacement = root / "replacement.tsv"
            guard = root / "guard.tsv"
            write_tsv(summary, [{"rows": "4"}])
            write_tsv(
                replacement,
                [
                    {
                        "signal": "low_relation_lt_0_75",
                        "final_step_rows": "2",
                        "truth_evaluated": "2",
                        "truth_supported": "2",
                        "truth_contained": "1",
                        "contains_truth": "1",
                        "truth_uncontained": "0",
                        "terminal_truth_gap_median": "4",
                    }
                ],
            )
            write_tsv(
                guard,
                [
                    {
                        "guard": "non-internal-variant",
                        "truth_evaluated": "4",
                        "truth_supported": "3",
                        "truth_contained": "2",
                        "contains_truth": "1",
                        "truth_uncontained": "1",
                        "guard_fail_truth_supported": "0",
                        "guard_fail_truth_contained": "0",
                        "guard_fail_contains_truth": "0",
                        "guard_fail_truth_uncontained": "1",
                        "effective_pass_truth_supported": "3",
                        "effective_pass_truth_contained": "2",
                        "effective_pass_contains_truth": "1",
                        "effective_pass_truth_uncontained": "0",
                    }
                ],
            )

            result = compare.read_terminal_applied_summary_metrics(
                summary,
                replacement,
                guard,
                "non-internal-variant",
                "low_relation_lt_0_75",
            )

            self.assertEqual(
                result["read_terminal_applied_summary_replacement_signal"],
                "low_relation_lt_0_75",
            )
            self.assertEqual(
                result["read_terminal_applied_summary_replacement_contains_truth"],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_applied_summary_replacement_terminal_truth_gap_median"
                ],
                "4",
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_truth_contained"], "2"
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_contains_truth"], "1"
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_fail_truth_contained"], "0"
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_fail_contains_truth"], "0"
            )
            self.assertEqual(
                result[
                    "read_terminal_applied_summary_guard_effective_pass_contains_truth"
                ],
                "1",
            )


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = sorted({field for row in rows for field in row})
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    unittest.main()
