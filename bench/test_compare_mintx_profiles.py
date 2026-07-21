#!/usr/bin/env python3
"""Tests for direct MinTx benchmark profiles in compare.py."""

from __future__ import annotations

import csv
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("compare.py")


class CompareMinTxProfilesTest(unittest.TestCase):
    def test_multik_standard_is_default_and_compact_is_explicit(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            default_out = root / "default"
            compact_out = root / "compact"
            common = [
                sys.executable,
                str(SCRIPT),
                "--left",
                str(root / "reads_1.fq"),
                "--tools",
                "mintx_multik",
                "--check-tools-only",
                "--mintx-bin",
                str(root / "missing-mintx"),
            ]
            subprocess.run([*common, "--outdir", str(default_out)], check=True)
            subprocess.run(
                [
                    *common,
                    "--outdir",
                    str(compact_out),
                    "--mintx-multik-read-rescue-output-profile",
                    "compact",
                ],
                check=True,
            )

            default_cmd = shlex.split(read_tsv(default_out / "summary.tsv")[0]["command"])
            compact_cmd = shlex.split(read_tsv(compact_out / "summary.tsv")[0]["command"])
            self.assertEqual(
                flag_value(default_cmd, "--read-rescue-output-profile"), "standard"
            )
            self.assertEqual(
                flag_value(compact_cmd, "--read-rescue-output-profile"), "compact"
            )

    def test_default_direct_profiles_use_distinct_presets_and_stems(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "compare"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--right",
                    str(root / "reads_2.fq"),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx,mintx_unitigs,mintx_isoform_clean,mintx_precise",
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                ],
                check=True,
            )

            rows = {
                row["tool"]: row
                for row in read_tsv(outdir / "summary.tsv")
            }
            self.assertEqual(
                set(rows),
                {"mintx", "mintx_unitigs", "mintx_isoform_clean", "mintx_precise"},
            )

            mintx_cmd = shlex.split(rows["mintx"]["command"])
            unitigs_cmd = shlex.split(rows["mintx_unitigs"]["command"])
            clean_cmd = shlex.split(rows["mintx_isoform_clean"]["command"])
            precise_cmd = shlex.split(rows["mintx_precise"]["command"])
            self.assertEqual(
                flag_value(mintx_cmd, "--primary-output-mode"), "continuous-full"
            )
            self.assertEqual(
                flag_value(unitigs_cmd, "--primary-output-mode"), "unitigs"
            )
            self.assertEqual(
                flag_value(unitigs_cmd, "--component-preset"), "default"
            )
            self.assertEqual(
                flag_value(precise_cmd, "--primary-output-mode"), "continuous-full"
            )
            self.assertEqual(
                flag_value(mintx_cmd, "--component-preset"),
                "degraded-recall-full-chase-noisy",
            )
            self.assertEqual(
                flag_value(clean_cmd, "--component-preset"),
                "default",
            )
            self.assertEqual(
                flag_value(precise_cmd, "--component-preset"),
                "degraded-recall",
            )
            self.assertEqual(flag_value(mintx_cmd, "-o"), str(outdir / "mintx.fa"))
            self.assertEqual(
                flag_value(unitigs_cmd, "-o"), str(outdir / "mintx_unitigs.fa")
            )
            self.assertEqual(
                flag_value(clean_cmd, "-o"),
                str(outdir / "mintx_isoform_clean.fa"),
            )
            self.assertEqual(
                flag_value(precise_cmd, "-o"),
                str(outdir / "mintx_precise.fa"),
            )
            self.assertEqual(
                flag_value(precise_cmd, "--report"),
                str(outdir / "mintx_precise.report.tsv"),
            )
            self.assertEqual(
                flag_value(precise_cmd, "--work-dir"),
                str(outdir / "mintx_precise-buckets"),
            )

    def test_explicit_component_preset_overrides_direct_alias_defaults(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "compare"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx,mintx_isoform_clean,mintx_precise",
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                    "--mintx-component-preset",
                    "large-clean",
                ],
                check=True,
            )

            rows = read_tsv(outdir / "summary.tsv")
            for row in rows:
                self.assertEqual(
                    flag_value(shlex.split(row["command"]), "--component-preset"),
                    "large-clean",
                )

    def test_readext_default_profile_uses_primary_guarded_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "compare"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--right",
                    str(root / "reads_2.fq"),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx_readext",
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                ],
                check=True,
            )

            row = read_tsv(outdir / "summary.tsv")[0]
            cmd = shlex.split(row["command"])
            self.assertEqual(flag_value(cmd, "--component-preset"), "degraded-recall-full-chase-noisy")
            self.assertEqual(flag_value(cmd, "--readext-input"), "primary")
            self.assertEqual(flag_value(cmd, "--readext-direction"), "both")
            self.assertEqual(flag_value(cmd, "--readext-max-add-per-side"), "120")
            self.assertEqual(flag_value(cmd, "--readext-suffix-max-add-per-side"), "120")
            self.assertEqual(flag_value(cmd, "--readext-min-total-added-bases"), "20")

    def test_swissprot_direct_profiles_select_diamond_or_internal_sketch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "compare"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx_swissprot_diamond,mintx_swissprot_sketch",
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                    "--mintx-swissprot-fasta",
                    str(root / "swissprot.fa.gz"),
                ],
                check=True,
            )

            rows = {
                row["tool"]: row
                for row in read_tsv(outdir / "summary.tsv")
            }
            diamond_cmd = shlex.split(rows["mintx_swissprot_diamond"]["command"])
            sketch_cmd = shlex.split(rows["mintx_swissprot_sketch"]["command"])
            self.assertEqual(flag_value(diamond_cmd, "--swissprot-guide"), "annotate")
            self.assertEqual(flag_value(sketch_cmd, "--swissprot-guide"), "sketch")
            self.assertEqual(
                flag_value(diamond_cmd, "-o"),
                str(outdir / "mintx_swissprot_diamond.fa"),
            )
            self.assertEqual(
                flag_value(sketch_cmd, "--report"),
                str(outdir / "mintx_swissprot_sketch.report.tsv"),
            )

    def test_read_remap_direct_profiles_are_accepted_tools(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "compare"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx_remap_bowtie2,mintx_remap_internal",
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                ],
                check=True,
            )

            self.assertEqual(
                {row["tool"] for row in read_tsv(outdir / "summary.tsv")},
                {"mintx_remap_bowtie2", "mintx_remap_internal"},
            )

    def test_swissprot_remap_matrix_profiles_select_both_backends(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "compare"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    (
                        "mintx_swissprot_diamond_bowtie2,"
                        "mintx_swissprot_diamond_internal,"
                        "mintx_swissprot_sketch_bowtie2,"
                        "mintx_swissprot_sketch_internal"
                    ),
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                    "--mintx-swissprot-fasta",
                    str(root / "swissprot.fa.gz"),
                ],
                check=True,
            )

            rows = {
                row["tool"]: row
                for row in read_tsv(outdir / "summary.tsv")
            }
            self.assertEqual(
                set(rows),
                {
                    "mintx_swissprot_diamond_bowtie2",
                    "mintx_swissprot_diamond_internal",
                    "mintx_swissprot_sketch_bowtie2",
                    "mintx_swissprot_sketch_internal",
                },
            )
            for tool, guide, remap in [
                ("mintx_swissprot_diamond_bowtie2", "annotate", "bowtie2"),
                ("mintx_swissprot_diamond_internal", "annotate", "internal"),
                ("mintx_swissprot_sketch_bowtie2", "sketch", "bowtie2"),
                ("mintx_swissprot_sketch_internal", "sketch", "internal"),
            ]:
                cmd = shlex.split(rows[tool]["command"])
                self.assertEqual(flag_value(cmd, "--swissprot-guide"), guide)
                self.assertEqual(
                    compare_profile_remap_method(tool),
                    remap,
                )

    def test_mate_union_preset_expands_probe_and_rescue_flags(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "compare"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--right",
                    str(root / "reads_2.fq"),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx",
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                    "--mintx-component-read-terminal-mate-union-preset",
                    "one-ended-full-chase",
                ],
                check=True,
            )

            [row] = read_tsv(outdir / "summary.tsv")
            cmd = shlex.split(row["command"])
            self.assertIn("--component-read-terminal-applied", cmd)

    def test_mate_union_preset_sets_posthoc_defaults(self) -> None:
        module = load_compare_module()
        args = type(
            "Args",
            (),
            {
                "mintx_component_read_terminal_mate_union_preset": "one-ended-full-chase",
                "mintx_component_read_terminal_mate_union_mate_kind": [],
            },
        )()

        module.apply_mintx_mate_union_preset(args)

        self.assertEqual(args.mintx_component_read_terminal_applied_summary, "auto")
        self.assertEqual(args.mintx_component_read_terminal_mate_union_summary, "auto")
        self.assertEqual(args.mintx_component_read_terminal_mate_union_min_overlap, 12)
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_component_mate_scan,
            "one_ended_terminal",
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_mate_kind,
            ["sequence_after_max_shared", "extension_shared"],
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_fasta_include_contained
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_summary_require_recommendation
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay,
            "auto",
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_require_recommendation
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_gate,
            "eval-safe",
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_records
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_output_records
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_new_contained_records
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_min_record_bases,
            200,
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_records
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_output_records
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_output_records_min_bases,
            1200,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_drop_near_duplicate_output_records_max_diffs,
            2,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_drop_near_duplicate_output_records_min_bases,
            1200,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_rich_replay_records_min_contained_fraction,
            0.8,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_rich_replay_records_min_bases,
            900,
        )

    def test_mate_union_additive_preset_avoids_pruning_defaults(self) -> None:
        module = load_compare_module()
        args = type(
            "Args",
            (),
            {
                "mintx_component_read_terminal_mate_union_preset": (
                    "one-ended-full-chase-additive"
                ),
                "mintx_component_read_terminal_mate_union_mate_kind": [],
            },
        )()

        module.apply_mintx_mate_union_preset(args)

        self.assertEqual(args.mintx_component_read_terminal_mate_union_summary, "auto")
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay,
            "auto",
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_output_records
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_records
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_output_records
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_drop_terminal_kmer_contained_output_records
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_drop_path_overlap_alternative_output_records
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_drop_tail_alternative_output_records
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_records
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_with_assembly_records
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_append
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_require_both_sides
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_min_total_add_bases,
            100,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_max_add_per_side,
            90,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_fallback_max_add_per_side,
            60,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_high_overlap_fraction,
            0.90,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_high_overlap_min_bases,
            1000,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_precision_loss,
            0.0005,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_mean_coverage_delta,
            -0.001,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_uncontained_increase,
            6.0,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_uncontained_increase_per_full_plus_delta,
            300.0,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_path_chimeric_rate_increase,
            0.04,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_path_chimeric_rate_increase_per_full_plus_delta,
            2.0,
        )

    def test_mate_union_preset_preserves_explicit_boolean_overrides(self) -> None:
        module = load_compare_module()
        args = type(
            "Args",
            (),
            {
                "mintx_component_read_terminal_mate_union_preset": (
                    "one-ended-full-chase-additive"
                ),
                "mintx_component_read_terminal_mate_union_mate_kind": [],
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly": False,
                "mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_records": False,
                "mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates": False,
                "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_output_records": False,
            },
        )()

        module.apply_mintx_mate_union_preset(args)

        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_records
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_output_records
        )

    def test_mate_union_preset_preserves_explicit_numeric_overrides(self) -> None:
        module = load_compare_module()
        args = type(
            "Args",
            (),
            {
                "mintx_component_read_terminal_mate_union_preset": (
                    "one-ended-full-chase-additive"
                ),
                "mintx_component_read_terminal_mate_union_mate_kind": [],
                "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_max_add_per_side": 40,
                "_explicit_cli_args": {
                    "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_max_add_per_side"
                },
            },
        )()

        module.apply_mintx_mate_union_preset(args)

        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_max_add_per_side,
            40,
        )

    def test_mate_union_output_change_counter_includes_additive_steps(self) -> None:
        module = load_compare_module()
        self.assertEqual(
            module.read_terminal_mate_union_rescue_replay_output_change_count(
                {
                    "read_terminal_mate_union_rescue_replay_appended_records": "0",
                    "read_terminal_mate_union_rescue_replay_input_assembly_stitched_records": "7",
                    "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_records": "70",
                    "read_terminal_mate_union_rescue_replay_contained_output_pruned_records": "0",
                }
            ),
            77,
        )

    def test_mate_union_eval_safe_gate_rejects_partial_or_full_loss(self) -> None:
        module = load_compare_module()
        args = type(
            "Args",
            (),
            {
                "truth": "truth.fa",
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_full_plus_delta": 0.0,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_partial_or_full_delta": 0.0,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_mean_coverage_delta": 0.0,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_kmer_recall_delta": 0.0,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_precision_loss": 0.001,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_uncontained_increase": 10.0,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_path_chimeric_rate_increase": 0.1,
            },
        )()
        result = {
            "read_terminal_mate_union_rescue_replay_eval_status": "ok",
            "read_terminal_mate_union_rescue_replay_eval_full_interval_or_truth_contained_recall": "0.52",
            "read_terminal_mate_union_rescue_replay_eval_partial_or_full_transcript_recall": "0.80",
            "read_terminal_mate_union_rescue_replay_eval_mean_transcript_coverage": "0.66",
            "read_terminal_mate_union_rescue_replay_eval_kmer_recall": "0.91",
            "read_terminal_mate_union_rescue_replay_eval_kmer_precision": "0.996",
            "read_terminal_mate_union_rescue_replay_eval_uncontained_contigs": "27",
            "read_terminal_mate_union_rescue_replay_eval_path_chimeric_rate": "0.27",
        }
        baseline = {
            "eval_status": "ok",
            "eval_full_interval_or_truth_contained_recall": "0.50",
            "eval_partial_or_full_transcript_recall": "0.84",
            "eval_mean_transcript_coverage": "0.65",
            "eval_kmer_recall": "0.90",
            "eval_kmer_precision": "0.996",
            "eval_uncontained_contigs": "21",
            "eval_path_chimeric_rate": "0.24",
        }

        self.assertFalse(
            module.read_terminal_mate_union_rescue_replay_eval_safe_gate(
                args,
                result,
                baseline,
            )
        )
        self.assertEqual(
            result["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"],
            "failed_partial_or_full_delta",
        )

    def test_mate_union_eval_safe_gate_rejects_uncontained_per_full_gain(self) -> None:
        module = load_compare_module()
        args = type(
            "Args",
            (),
            {
                "truth": "truth.fa",
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_full_plus_delta": 0.0,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_partial_or_full_delta": 0.0,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_mean_coverage_delta": 0.0,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_kmer_recall_delta": 0.0,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_precision_loss": 0.001,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_uncontained_increase": 10.0,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_uncontained_increase_per_full_plus_delta": 200.0,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_path_chimeric_rate_increase": 0.1,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_path_chimeric_rate_increase_per_full_plus_delta": 0.0,
            },
        )()
        result = {
            "read_terminal_mate_union_rescue_replay_eval_status": "ok",
            "read_terminal_mate_union_rescue_replay_eval_full_interval_or_truth_contained_recall": "0.52",
            "read_terminal_mate_union_rescue_replay_eval_partial_or_full_transcript_recall": "0.84",
            "read_terminal_mate_union_rescue_replay_eval_mean_transcript_coverage": "0.66",
            "read_terminal_mate_union_rescue_replay_eval_kmer_recall": "0.91",
            "read_terminal_mate_union_rescue_replay_eval_kmer_precision": "0.996",
            "read_terminal_mate_union_rescue_replay_eval_uncontained_contigs": "27",
            "read_terminal_mate_union_rescue_replay_eval_path_chimeric_rate": "0.27",
        }
        baseline = {
            "eval_status": "ok",
            "eval_full_interval_or_truth_contained_recall": "0.50",
            "eval_partial_or_full_transcript_recall": "0.84",
            "eval_mean_transcript_coverage": "0.65",
            "eval_kmer_recall": "0.90",
            "eval_kmer_precision": "0.996",
            "eval_uncontained_contigs": "21",
            "eval_path_chimeric_rate": "0.24",
        }

        self.assertFalse(
            module.read_terminal_mate_union_rescue_replay_eval_safe_gate(
                args,
                result,
                baseline,
            )
        )
        self.assertEqual(
            result["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"],
            "failed_uncontained_per_full_plus_delta",
        )
        self.assertEqual(
            result[
                "read_terminal_mate_union_rescue_replay_as_assembly_delta_uncontained_per_full_plus"
            ],
            "300",
        )

    def test_read_terminal_posthoc_paths_use_profile_stem(self) -> None:
        module = load_compare_module()
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp)
            args = type(
                "Args",
                (),
                {
                    "mintx_component_read_terminal_candidates": "auto",
                    "mintx_component_read_terminal_candidate_summary": "auto",
                    "mintx_component_read_terminal_support_rejected_replay": None,
                    "mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates": False,
                    "mintx_swissprot_candidate_summary": None,
                    "mintx_component_read_terminal_mate_union_summary": "auto",
                    "mintx_component_read_terminal_applied_summary": "auto",
                    "mintx_component_read_terminal_applied": "auto",
                    "mintx_component_read_terminal_applied_summary_guard": "none",
                    "truth": None,
                },
            )()
            stem = "mintx_swissprot_sketch_internal"

            candidate = module.run_read_terminal_candidate_summary(args, outdir, stem)
            applied = module.run_read_terminal_applied_summary(args, outdir, None, stem)
            mate = module.run_read_terminal_mate_union_summary(args, outdir, {}, stem)

            self.assertEqual(candidate["read_terminal_candidate_summary_status"], "missing_candidates")
            self.assertIn(
                f"{stem}.component_read_terminal_candidates.tsv",
                candidate["read_terminal_candidate_summary_candidates"],
            )
            self.assertEqual(applied["read_terminal_applied_summary_status"], "missing_applied")
            self.assertIn(
                f"{stem}.component_read_terminal_applied.tsv",
                applied["read_terminal_applied_summary_applied"],
            )
            self.assertEqual(mate["read_terminal_mate_union_summary_status"], "missing_applied")
            self.assertIn(
                f"{stem}.component_read_terminal_mate_union.summary.tsv",
                mate["read_terminal_mate_union_summary"],
            )


def flag_value(cmd: list[str], flag: str) -> str:
    return cmd[cmd.index(flag) + 1]


def compare_profile_remap_method(tool: str) -> str:
    module = load_compare_module()
    return module.mintx_profile_read_remap_method(
        type("Args", (), {"read_remap_method": "bowtie2"})(),
        tool,
    )


def load_compare_module():
    import importlib.util

    spec = importlib.util.spec_from_file_location("compare", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
