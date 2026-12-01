#!/usr/bin/env python3
"""Tests for run_near_full_terminal_walk_replay.py."""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("run_near_full_terminal_walk_replay.py")


class RunNearFullTerminalWalkReplayTest(unittest.TestCase):
    def test_counts_repeated_kmers_and_ignores_ambiguous_windows(self) -> None:
        from bench.run_near_full_terminal_walk_replay import fasta_kmer_counts
        self.assertEqual(fasta_kmer_counts(["aaaanAAA"], 3), {"AAA": 3})

    def test_dry_run_writes_probe_materialize_and_eval_commands(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "out"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case",
                    "seedA=component.fa:reads:truth.fa",
                    "--terminal-targets",
                    "targets.tsv",
                    "--outdir",
                    str(outdir),
                    "--probe-selection-preset",
                    "near-full-gap75-branch-prefix35",
                    "--materialization-preset",
                    "near-full-gap75-branch-prefix35-selected",
                    "--dry-run",
                ],
                check=True,
            )

            commands = (outdir / "commands.sh").read_text().splitlines()
            self.assertEqual(len(commands), 3)
            self.assertIn("probe_partial_terminal_walk_extensions.py", commands[0])
            self.assertIn("--selection-preset near-full-gap75-branch-prefix35", commands[0])
            self.assertIn("--selected-out", commands[0])
            self.assertIn("materialize_partial_terminal_extensions.py", commands[1])
            self.assertIn(
                "--materialization-preset near-full-gap75-branch-prefix35-selected",
                commands[1],
            )
            self.assertIn("evaluate_sim.py", commands[2])

    def test_performance_comparison_reads_baseline_and_current(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "out"
            case_dir = outdir / "seedA"
            case_dir.mkdir(parents=True)
            write_eval(case_dir / "eval.tsv", full="0.6", coverage="0.8")
            baseline = root / "baseline.tsv"
            baseline.write_text(
                "cycle\tcases\tfull+contained_recall\tpartial/full_recall\t"
                "mean_transcript_coverage\trecords\tuncontained\tchimeric_rate\n"
                "Cycle674\t1\t0.5\t0.7\t0.75\t10\t2\t0.1\n"
            )
            previous = root / "previous.tsv"
            previous.write_text(
                "cycle\tcases\tfull+contained_recall\tpartial/full_recall\t"
                "mean_transcript_coverage\trecords\tuncontained\tchimeric_rate\n"
                "Cycle683\t1\t0.55\t0.75\t0.78\t11\t1\t0.05\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_performance_comparison(
                outdir / "comparison.tsv",
                "Cycle684",
                [module.Case("seedA", Path("component.fa"), Path("reads"), Path("truth.fa"))],
                baseline_table=baseline,
                baseline_cycle="Cycle674",
                previous_table=previous,
                previous_cycle="Cycle683",
            )

            with (outdir / "comparison.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["cycle"] for row in rows], ["Cycle674", "Cycle683", "Cycle684"])
            self.assertEqual(rows[-1]["full+contained_recall"], "0.6")
            self.assertEqual(rows[-1]["mean_transcript_coverage"], "0.8")

    def test_transcript_delta_summary_reports_status_and_gap_changes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            previous = root / "previous"
            current = root / "current"
            for base, status, coverage, covered, gap in [
                (previous, "partial", "0.75", "75", "25"),
                (current, "full", "0.90", "90", "10"),
            ]:
                case_dir = base / "seedA"
                case_dir.mkdir(parents=True)
                write_per_transcript(
                    case_dir / "per_transcript.tsv",
                    status=status,
                    coverage=coverage,
                    covered=covered,
                    gap=gap,
                )
            write_applied_selected(
                current / "seedA" / "applied_selected.tsv",
                candidate_id="walk1",
                transcript="tx1",
                stop_reason="dominant_branch_ambiguous_prefix",
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_transcript_delta_summary(
                current / "transcript_delta_summary.tsv",
                [module.Case("seedA", Path("component.fa"), Path("reads"), Path("truth.fa"))],
                previous_outdir=previous,
                current_outdir=current,
            )

            with (current / "transcript_delta_summary.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["transcript"], "tx1")
            self.assertEqual(rows[0]["status_delta"], "partial->full")
            self.assertEqual(rows[0]["delta_covered_bases"], "15")
            self.assertEqual(rows[0]["delta_largest_gap_bases"], "-15")
            self.assertEqual(rows[0]["current_applied_candidates"], "walk1")
            self.assertEqual(
                rows[0]["current_applied_stop_reasons"],
                "dominant_branch_ambiguous_prefix",
            )

    def test_candidate_delta_summary_reports_applied_candidate_effects(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            previous = root / "previous"
            current = root / "current"
            for base, status, coverage, covered, gap in [
                (previous, "partial", "0.75", "75", "25"),
                (current, "full", "0.90", "90", "10"),
            ]:
                case_dir = base / "seedA"
                case_dir.mkdir(parents=True)
                write_per_transcript(
                    case_dir / "per_transcript.tsv",
                    status=status,
                    coverage=coverage,
                    covered=covered,
                    gap=gap,
                )
            write_applied_selected(
                current / "seedA" / "applied_selected.tsv",
                candidate_id="walk1",
                transcript="tx1",
                stop_reason="dominant_branch_ambiguous_prefix",
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_candidate_delta_summary(
                current / "candidate_delta_summary.tsv",
                [
                    module.Case(
                        "seedA", Path("component.fa"), Path("reads"), Path("truth.fa")
                    )
                ],
                baseline_outdir=previous,
                current_outdir=current,
            )

            with (current / "candidate_delta_summary.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["impact_baseline"], "previous")
            self.assertEqual(rows[0]["candidate_id"], "walk1")
            self.assertEqual(rows[0]["terminal_record"], "source1")
            self.assertEqual(rows[0]["output_record_name"], "extended1")
            self.assertEqual(rows[0]["terminal_side"], "right")
            self.assertEqual(rows[0]["extension_bases"], "15")
            self.assertEqual(rows[0]["gap_remaining_bases"], "10")
            self.assertEqual(rows[0]["read_support"], "3")
            self.assertEqual(rows[0]["previous_statuses"], "partial")
            self.assertEqual(rows[0]["current_statuses"], "full")
            self.assertEqual(rows[0]["previous_interval_coverages"], "0.75")
            self.assertEqual(rows[0]["current_interval_coverages"], "0.90")
            self.assertEqual(rows[0]["previous_largest_gap_bases"], "25")
            self.assertEqual(rows[0]["current_largest_gap_bases"], "10")
            self.assertEqual(rows[0]["status_deltas"], "partial->full")
            self.assertEqual(rows[0]["effect_class"], "full_plus_gain")
            self.assertEqual(rows[0]["full_plus_gain"], "1")
            self.assertEqual(rows[0]["partial_or_full_gain"], "0")
            self.assertEqual(rows[0]["mean_delta_interval_coverage"], "0.15")
            self.assertEqual(rows[0]["total_delta_covered_bases"], "15")
            self.assertEqual(rows[0]["total_largest_gap_reduction_bases"], "15")
            self.assertEqual(rows[0]["covered_bases_per_extension_base"], "1")
            self.assertEqual(rows[0]["gap_reduction_per_extension_base"], "1")

    def test_input_manifest_reports_read_and_truth_record_counts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            reads = root / "reads"
            reads.mkdir()
            write_fastq(reads / "reads_1.fq", ["AAAA", "CCCC"])
            write_fastq(reads / "reads_2.fq", ["TTTT", "GGGG"])
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAA\n>tx2\nCCCC\n")

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            rows = module.input_manifest_rows(
                [module.Case("seedA", root / "component.fa", reads, truth)]
            )
            module.write_input_manifest(root / "input_manifest.tsv", rows)

            with (root / "input_manifest.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["left_read_records"], "2")
            self.assertEqual(rows[0]["right_read_records"], "2")
            self.assertEqual(rows[0]["truth_records"], "2")

    def test_expected_input_manifest_rejects_mismatched_counts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            expected = root / "expected.tsv"
            expected.write_text(
                "label\tcomponent_fasta\tleft_reads\tleft_read_records\t"
                "right_reads\tright_read_records\ttruth_fasta\ttruth_records\n"
                "seedA\tcomponent.fa\treads/reads_1.fq\t2\t"
                "reads/reads_2.fq\t2\ttruth.fa\t2\n"
            )
            actual_rows = [
                {
                    "label": "seedA",
                    "component_fasta": "component.fa",
                    "left_reads": "reads/reads_1.fq",
                    "left_read_records": "3",
                    "right_reads": "reads/reads_2.fq",
                    "right_read_records": "2",
                    "truth_fasta": "truth.fa",
                    "truth_records": "2",
                }
            ]

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            with self.assertRaises(SystemExit) as raised:
                module.validate_expected_input_manifest(expected, actual_rows)
            self.assertIn("seedA.left_read_records", str(raised.exception))

    def test_candidate_effect_summary_groups_effect_classes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidate_delta = root / "candidate_delta.tsv"
            candidate_delta.write_text(
                "label\timpact_baseline\tcandidate_id\twalk_stop_reason\ttranscripts\t"
                "transcript_count\tstatus_deltas\teffect_class\tfull_plus_gain\t"
                "partial_or_full_gain\tmean_delta_interval_coverage\t"
                "total_delta_covered_bases\ttotal_largest_gap_reduction_bases\n"
                "seedA\tbase\twalk1\tdead_end\ttx1\t1\tpartial->full\t"
                "full_plus_gain\t1\t0\t0.1\t20\t20\n"
                "seedA\tbase\twalk2\tdead_end\ttx2\t1\tunchanged\t"
                "coverage_gain\t0\t0\t0.05\t7\t7\n"
                "seedA\tbase\twalk3\tdead_end\ttx3\t1\tunchanged\t"
                "no_measured_effect\t0\t0\t0\t0\t0\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_candidate_effect_summary(
                root / "candidate_effect_summary.tsv", candidate_delta
            )

            with (root / "candidate_effect_summary.tsv").open() as handle:
                rows = {
                    row["effect_class"]: row
                    for row in csv.DictReader(handle, delimiter="\t")
                }
            self.assertEqual(rows["full_plus_gain"]["candidate_rows"], "1")
            self.assertEqual(rows["full_plus_gain"]["full_plus_gain"], "1")
            self.assertEqual(rows["coverage_gain"]["total_delta_covered_bases"], "7")
            self.assertEqual(rows["no_measured_effect"]["candidate_rows"], "1")

    def test_candidate_residual_summary_reports_partial_coverage_gaps(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidate_delta = root / "candidate_delta.tsv"
            candidate_delta.write_text(
                "label\tcandidate_id\teffect_class\ttranscripts\tcurrent_statuses\t"
                "terminal_record\toutput_record_name\tterminal_side\textension_bases\tgap_remaining_bases\t"
                "current_largest_gap_bases\ttotal_delta_covered_bases\t"
                "total_largest_gap_reduction_bases\t"
                "covered_bases_per_extension_base\tgap_reduction_per_extension_base\n"
                "seedA\twalk1\tcoverage_gain\ttx1\tpartial\tsource1\textended1\tleft\t76\t125\t"
                "125\t76\t76\t1\t1\n"
                "seedA\twalk2\tfull_plus_gain\ttx2\tfull\tsource2\textended2\tright\t140\t0\t"
                "0\t140\t140\t1\t1\n"
                "seedA\twalk3\tno_measured_effect\ttx3\tpartial\tsource3\textended3\tright\t90\t90\t"
                "90\t0\t0\t0\t0\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_candidate_residual_summary(
                root / "candidate_residual_summary.tsv", candidate_delta
            )

            with (root / "candidate_residual_summary.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["candidate_id"], "walk1")
            self.assertEqual(rows[0]["terminal_record"], "source1")
            self.assertEqual(rows[0]["output_record_name"], "extended1")
            self.assertEqual(rows[0]["next_stage_source_record"], "extended1")
            self.assertEqual(rows[0]["max_current_largest_gap_bases"], "125")
            self.assertEqual(rows[0]["next_stage_hint"], "residual_gap_bridge_or_extend")

    def test_candidate_residual_next_stage_plan_points_to_materialized_source(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            reads = root / "reads"
            reads.mkdir()
            residual = root / "candidate_residual_summary.tsv"
            residual.write_text(
                "label\tcandidate_id\ttranscripts\tnext_stage_hint\t"
                "next_stage_source_record\tterminal_side\tgap_remaining_bases\n"
                "seedA\twalk1\ttx1\tresidual_gap_bridge_or_extend\t"
                "extended1\tleft\t125\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_candidate_residual_next_stage_plan(
                root / "candidate_residual_next_stage_plan.tsv",
                residual,
                [module.Case("seedA", Path("component.fa"), reads, Path("truth.fa"))],
                root,
            )

            with (root / "candidate_residual_next_stage_plan.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 2)
            by_variant = {row["plan_variant"]: row for row in rows}
            self.assertEqual(
                set(by_variant), {"read_overlap_default", "read_derived_target_tail"}
            )
            default = by_variant["read_overlap_default"]
            tail = by_variant["read_derived_target_tail"]
            self.assertEqual(default["source_record"], "extended1")
            self.assertEqual(default["side"], "left")
            self.assertEqual(default["max_extension_bases"], "125")
            self.assertEqual(
                default["component_fasta"],
                str(root / "seedA" / "mintx.materialized_walk_gap75.fa"),
            )
            self.assertEqual(
                default["out"],
                str(
                    root
                    / "seedA"
                    / "residual_next_stage"
                    / "walk1.read_overlap_default.tsv"
                ),
            )
            self.assertIn("--source-record extended1", default["command"])
            self.assertIn("--summary-out", default["command"])
            self.assertIn("--replay-out", default["command"])
            self.assertIn("--allow-terminal-target-tail-completion", tail["command"])
            self.assertIn("--derive-terminal-targets-from-read-kmers", tail["command"])
            self.assertIn("--max-terminal-target-tail-bases 125", tail["command"])
            self.assertIn("--derived-terminal-target-audit-out", tail["command"])

    def test_candidate_residual_neighborhood_summary_reports_sibling_gap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case_dir = root / "seedA"
            case_dir.mkdir()
            residual = root / "candidate_residual_summary.tsv"
            residual.write_text(
                "label\tcandidate_id\ttranscripts\tnext_stage_source_record\t"
                "terminal_side\n"
                "seedA\twalk1\ttx1\textended1\tleft\n"
            )
            (case_dir / "per_transcript.tsv").write_text(
                "transcript\tleft_gap_bases\tright_gap_bases\tlargest_gap_bases\thits\n"
                "tx1\t125\t0\t125\t"
                "extended1:125-294:+;siblingA:336-437:+;siblingB:427-1465:+\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_candidate_residual_neighborhood_summary(
                root / "candidate_residual_neighborhood_summary.tsv",
                residual,
                [module.Case("seedA", Path("component.fa"), root, Path("truth.fa"))],
                current_outdir=root,
            )

            with (root / "candidate_residual_neighborhood_summary.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["source_hit_start"], "125")
            self.assertEqual(rows[0]["source_hit_end"], "294")
            self.assertEqual(rows[0]["nearest_upstream_record"], "")
            self.assertEqual(rows[0]["nearest_downstream_record"], "siblingA")
            self.assertEqual(rows[0]["nearest_downstream_gap_bases"], "42")
            self.assertEqual(
                rows[0]["next_action_hint"],
                "terminal_left_gap_no_upstream_sibling",
            )

    def test_candidate_residual_terminal_kmer_support_reports_expected_read_kmer(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case_dir = root / "seedA"
            reads = root / "reads"
            case_dir.mkdir()
            reads.mkdir()
            residual = root / "candidate_residual_summary.tsv"
            residual.write_text(
                "label\tcandidate_id\ttranscripts\tnext_stage_source_record\t"
                "terminal_side\n"
                "seedA\twalk1\ttx1\textended1\tleft\n"
            )
            (case_dir / "mintx.materialized_walk_gap75.fa").write_text(
                ">extended1\nAACCC\n"
            )
            (case_dir / "per_transcript.tsv").write_text(
                "transcript\thits\n"
                "tx1\textended1:1-6:+\n"
            )
            truth = root / "truth.fa"
            truth.write_text(">tx1\nTAACCCGG\n")
            (reads / "reads_1.fq").write_text("@r1/1\nTAA\n+\n###\n")
            (reads / "reads_2.fq").write_text("@r1/2\nGGG\n+\n###\n")

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_candidate_residual_terminal_kmer_support_summary(
                root / "candidate_residual_terminal_kmer_support.tsv",
                residual,
                [module.Case("seedA", Path("component.fa"), reads, truth)],
                current_outdir=root,
                ks=[3],
            )

            with (root / "candidate_residual_terminal_kmer_support.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["terminal_context"], "AA")
            self.assertEqual(rows[0]["truth_expected_base"], "T")
            self.assertEqual(rows[0]["truth_expected_kmer"], "TAA")
            self.assertEqual(rows[0]["truth_expected_read_count"], "1")
            self.assertEqual(rows[0]["supported_option_bases"], "T")
            self.assertEqual(
                rows[0]["support_class"],
                "truth_expected_kmer_read_supported",
            )

    def test_candidate_residual_terminal_kmer_support_can_audit_multiple_k(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case_dir = root / "seedA"
            reads = root / "reads"
            case_dir.mkdir()
            reads.mkdir()
            residual = root / "candidate_residual_summary.tsv"
            residual.write_text(
                "label\tcandidate_id\ttranscripts\tnext_stage_source_record\t"
                "terminal_side\n"
                "seedA\twalk1\ttx1\textended1\tleft\n"
            )
            (case_dir / "mintx.materialized_walk_gap75.fa").write_text(
                ">extended1\nAACCC\n"
            )
            (case_dir / "per_transcript.tsv").write_text(
                "transcript\thits\n"
                "tx1\textended1:1-6:+\n"
            )
            truth = root / "truth.fa"
            truth.write_text(">tx1\nTAACCCGG\n")
            (reads / "reads_1.fq").write_text("@r1/1\nTAA\n+\n###\n")
            (reads / "reads_2.fq").write_text("@r1/2\nGGG\n+\n###\n")

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_candidate_residual_terminal_kmer_support_summary(
                root / "candidate_residual_terminal_kmer_support.tsv",
                residual,
                [module.Case("seedA", Path("component.fa"), reads, truth)],
                current_outdir=root,
                ks=[2, 3],
            )

            with (root / "candidate_residual_terminal_kmer_support.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["k"] for row in rows], ["2", "3"])
            self.assertEqual(rows[0]["truth_expected_kmer"], "TA")
            self.assertEqual(rows[1]["truth_expected_kmer"], "TAA")

    def test_candidate_residual_terminal_mate_support_reports_truth_window_mate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case_dir = root / "seedA"
            reads = root / "reads"
            case_dir.mkdir()
            reads.mkdir()
            residual = root / "candidate_residual_summary.tsv"
            residual.write_text(
                "label\tcandidate_id\ttranscripts\tnext_stage_source_record\t"
                "terminal_side\n"
                "seedA\twalk1\ttx1\textended1\tleft\n"
            )
            (case_dir / "mintx.materialized_walk_gap75.fa").write_text(
                ">extended1\nAACCC\n"
            )
            (case_dir / "per_transcript.tsv").write_text(
                "transcript\thits\n"
                "tx1\textended1:3-8:+\n"
            )
            truth = root / "truth.fa"
            truth.write_text(">tx1\nTTTAACCCGG\n")
            (reads / "reads_1.fq").write_text("@r1/1\nAACCC\n+\n#####\n")
            (reads / "reads_2.fq").write_text("@r1/2\nTTT\n+\n###\n")

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_candidate_residual_terminal_mate_support_summary(
                root / "candidate_residual_terminal_mate_support.tsv",
                residual,
                [module.Case("seedA", Path("component.fa"), reads, truth)],
                current_outdir=root,
                mate_k=3,
                anchor_bases=5,
                truth_window_bases=3,
            )

            with (root / "candidate_residual_terminal_mate_support.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["anchor_pair_count"], "1")
            self.assertEqual(rows[0]["mate_read_count"], "1")
            self.assertEqual(rows[0]["truth_window_sequence"], "TTT")
            self.assertEqual(rows[0]["truth_window_mate_pair_count"], "1")
            self.assertEqual(rows[0]["support_class"], "truth_window_mate_supported")

    def test_candidate_residual_missing_window_assembly_summary_reports_nearest_only(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case_dir = root / "seedA"
            case_dir.mkdir()
            residual = root / "candidate_residual_summary.tsv"
            residual.write_text(
                "label\tcandidate_id\ttranscripts\tnext_stage_source_record\t"
                "terminal_side\n"
                "seedA\twalk1\ttx1\textended1\tleft\n"
            )
            (case_dir / "per_transcript.tsv").write_text(
                "transcript\tleft_gap_bases\tright_gap_bases\thits\n"
                "tx1\t125\t0\textended1:125-294:+;siblingA:336-437:+\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_candidate_residual_missing_window_assembly_summary(
                root / "candidate_residual_missing_window_assembly.tsv",
                residual,
                [module.Case("seedA", Path("component.fa"), root, Path("truth.fa"))],
                current_outdir=root,
            )

            with (root / "candidate_residual_missing_window_assembly.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["missing_window_start"], "0")
            self.assertEqual(rows[0]["missing_window_end"], "125")
            self.assertEqual(rows[0]["assembly_overlap_bases"], "0")
            self.assertEqual(rows[0]["nearest_record"], "siblingA")
            self.assertEqual(rows[0]["nearest_gap_bases"], "211")
            self.assertEqual(
                rows[0]["support_class"],
                "no_missing_window_overlap_nearest_record_only",
            )

    def test_candidate_residual_recovery_decision_routes_no_support_to_raw_graph(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            residual = root / "candidate_residual_summary.tsv"
            kmer = root / "candidate_residual_terminal_kmer_support.tsv"
            mate = root / "candidate_residual_terminal_mate_support.tsv"
            assembly = root / "candidate_residual_missing_window_assembly.tsv"
            residual.write_text(
                "label\tcandidate_id\ttranscripts\tnext_stage_source_record\t"
                "terminal_side\n"
                "seedA\twalk1\ttx1\textended1\tleft\n"
            )
            kmer.write_text(
                "label\tcandidate_id\ttranscript\tsupport_class\n"
                "seedA\twalk1\ttx1\tno_next_kmer_read_support\n"
            )
            mate.write_text(
                "label\tcandidate_id\ttranscript\tsupport_class\n"
                "seedA\twalk1\ttx1\tanchored_mates_without_truth_window_support\n"
            )
            assembly.write_text(
                "label\tcandidate_id\ttranscript\tsupport_class\n"
                "seedA\twalk1\ttx1\tno_missing_window_overlap_nearest_record_only\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_candidate_residual_recovery_decision_summary(
                root / "candidate_residual_recovery_decision.tsv",
                residual,
                kmer,
                mate,
                assembly,
            )

            with (root / "candidate_residual_recovery_decision.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(
                rows[0]["next_recovery_route"],
                "raw_graph_or_component_recovery_required",
            )
            self.assertIn(
                "no_direct_terminal_kmer_support", rows[0]["blocked_reasons"]
            )
            self.assertIn(
                "anchored_mates_without_truth_window_support",
                rows[0]["blocked_reasons"],
            )

    def test_candidate_residual_component_recovery_plan_points_to_raw_path_seed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            residual = root / "candidate_residual_summary.tsv"
            decision = root / "candidate_residual_recovery_decision.tsv"
            component.write_text(
                ">MinTx_cp163 len=93 path=MinTx_u192 mean_cov=3.12\nAACCC\n"
            )
            residual.write_text(
                "label\tcandidate_id\ttranscripts\tterminal_record\t"
                "next_stage_source_record\tterminal_side\n"
                "seedA\twalk1\ttx1\tMinTx_cp163\textended1\tleft\n"
            )
            decision.write_text(
                "label\tcandidate_id\ttranscripts\tnext_recovery_route\tblocked_reasons\n"
                "seedA\twalk1\ttx1\traw_graph_or_component_recovery_required\t"
                "no_direct_terminal_kmer_support\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_candidate_residual_component_recovery_plan(
                root / "candidate_residual_component_recovery_plan.tsv",
                residual,
                decision,
                [module.Case("seedA", component, root, Path("truth.fa"))],
            )

            with (root / "candidate_residual_component_recovery_plan.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["terminal_record_found"], "true")
            self.assertEqual(rows[0]["terminal_record_path"], "MinTx_u192")
            self.assertEqual(rows[0]["raw_component_seed"], "MinTx_u192:left")
            self.assertEqual(
                rows[0]["recommended_recovery_stage"],
                "component_path_read_terminal_or_boundary_join_replay",
            )
            self.assertEqual(
                rows[0]["blocked_reasons"],
                "no_direct_terminal_kmer_support",
            )

    def test_run_candidate_residual_next_stage_plan_summarizes_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            script = root / "write_outputs.py"
            selected = root / "selected.tsv"
            replay = root / "replay.fa"
            plan = root / "plan.tsv"
            summary = root / "summary.tsv"
            script.write_text(
                "import sys\n"
                "from pathlib import Path\n"
                "Path(sys.argv[1]).write_text('id\\nrow1\\n')\n"
                "Path(sys.argv[2]).write_text('>r1\\nAC\\n>r2\\nGT\\n')\n"
                "Path(sys.argv[3]).write_text("
                "'candidate_rows\\tready_rows\\tderived_terminal_target_tail_rows\\t"
                "selected_derived_terminal_target_tail_rows\\t"
                "selected_terminal_target_tail_completion_rows\\t"
                "selected_terminal_target_tail_completion_bases\\n"
                "3\\t2\\t5\\t4\\t1\\t125\\n')\n"
            )
            tool_summary = root / "tool.summary.tsv"
            plan.write_text(
                "label\tcandidate_id\tplan_variant\ttool\tsource_record\tside\tout\t"
                "selected_out\tsummary_out\tfasta_out\treplay_out\tcommand\n"
                f"seedA\twalk1\tread_derived_target_tail\tmock.py\textended1\tleft\t"
                f"{root / 'out.tsv'}\t"
                f"{selected}\t{tool_summary}\t{root / 'out.fa'}\t"
                f"{replay}\t{sys.executable} {script} {selected} {replay} {tool_summary}\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.run_candidate_residual_next_stage_plan(plan, summary)

            with summary.open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["plan_variant"], "read_derived_target_tail")
            self.assertEqual(rows[0]["returncode"], "0")
            self.assertEqual(rows[0]["candidate_rows"], "3")
            self.assertEqual(rows[0]["ready_rows"], "2")
            self.assertEqual(rows[0]["derived_terminal_target_tail_rows"], "5")
            self.assertEqual(rows[0]["selected_derived_terminal_target_tail_rows"], "4")
            self.assertEqual(rows[0]["selected_terminal_target_tail_completion_rows"], "1")
            self.assertEqual(rows[0]["selected_terminal_target_tail_completion_bases"], "125")
            self.assertEqual(rows[0]["selected_rows"], "1")
            self.assertEqual(rows[0]["replay_records"], "2")

    def test_build_residual_read_overhang_command_uses_strict_gates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            case = module.Case(
                "seedA",
                root / "component.fa",
                root / "reads",
                root / "truth.fa",
            )
            paths = module.case_paths(root / "out", case)
            args = argparse.Namespace(
                candidate_residual_read_overhang_min_anchor_bases=10,
                candidate_residual_read_overhang_min_added_bases=20,
                candidate_residual_read_overhang_min_support=1,
                candidate_residual_read_overhang_max_added_bases=120,
                candidate_residual_read_overhang_mate_source_k=21,
                candidate_residual_read_overhang_min_support_margin=1,
                candidate_residual_read_overhang_require_mate_source_kmer_support=True,
                candidate_residual_read_overhang_require_unique_overhang=True,
            )

            command = module.build_residual_read_overhang_command(case, paths, args)

            self.assertIn("materialize_candidate_residual_read_overhangs.py", command[1])
            self.assertIn("--require-mate-source-kmer-support", command)
            self.assertIn("--require-unique-overhang", command)
            self.assertNotIn("--allow-nested-overhang-family", command)
            self.assertEqual(
                command[command.index("--min-support-margin") + 1],
                "1",
            )

    def test_read_overhang_summary_aggregates_case_statuses(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            cases = [
                module.Case(
                    "seedA",
                    root / "a.fa",
                    root / "readsA",
                    root / "truthA.fa",
                ),
                module.Case(
                    "seedB",
                    root / "b.fa",
                    root / "readsB",
                    root / "truthB.fa",
                ),
            ]
            for case in cases:
                paths = module.case_paths(root / "out", case)
                paths["dir"].mkdir(parents=True)
            (root / "out" / "candidate_delta_summary.tsv").write_text(
                "label\tcandidate_id\ttranscripts\tcurrent_statuses\t"
                "current_covered_bases\tcurrent_largest_gap_bases\n"
                "seedA\twalk1\ttx1\tpartial\t100\t80\n"
            )
            summary_a = module.case_paths(root / "out", cases[0])[
                "residual_read_overhang_summary"
            ]
            summary_a.write_text(
                "plan_rows\teligible_rows\tapplied_rows\tappended_records\t"
                "appended_bases\tunique_overhang_rows\tmate_source_supported_rows\t"
                "risk_class_counts\n"
                "1\t1\t1\t1\t259\t1\t1\t"
                "single_read_unique_overhang_with_mate_source_support:1\n"
            )
            applied_a = module.case_paths(root / "out", cases[0])[
                "residual_read_overhang_applied"
            ]
            applied_a.write_text(
                "label\tcandidate_id\ttranscripts\tstatus\n"
                "seedA\twalk1\ttx1\tapplied\n"
            )
            per_tx_a = module.case_paths(root / "out", cases[0])[
                "residual_read_overhang_per_transcript"
            ]
            per_tx_a.write_text(
                "transcript\tstatus\tcovered_bases\tlargest_gap_bases\n"
                "tx1\tfull\t150\t20\n"
            )
            summary_b = module.case_paths(root / "out", cases[1])[
                "residual_read_overhang_summary"
            ]
            summary_b.write_text(
                "plan_rows\teligible_rows\tapplied_rows\tappended_records\t"
                "appended_bases\tunique_overhang_rows\tmate_source_supported_rows\t"
                "risk_class_counts\n"
                "0\t0\t0\t0\t0\t0\t0\t\n"
            )
            applied_b = module.case_paths(root / "out", cases[1])[
                "residual_read_overhang_applied"
            ]
            applied_b.write_text("label\tcandidate_id\ttranscripts\tstatus\n")
            per_tx_b = module.case_paths(root / "out", cases[1])[
                "residual_read_overhang_per_transcript"
            ]
            per_tx_b.write_text(
                "transcript\tstatus\tcovered_bases\tlargest_gap_bases\n"
            )

            out = root / "out" / "candidate_residual_read_overhang_summary.tsv"
            module.write_candidate_residual_read_overhang_summary(
                out,
                cases,
                root / "out",
            )

            with out.open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(
                [row["label"] for row in rows],
                ["seedA", "seedB", "total"],
            )
            self.assertEqual(rows[2]["applied_rows"], "1")
            self.assertEqual(rows[2]["applied_transcripts"], "1")
            self.assertEqual(rows[2]["full_plus_gain"], "1")
            self.assertEqual(rows[2]["total_delta_covered_bases"], "50")
            self.assertEqual(rows[2]["total_largest_gap_reduction_bases"], "60")
            self.assertEqual(rows[2]["appended_bases"], "259")
            self.assertEqual(rows[2]["status_counts"], "applied:1")
            self.assertEqual(rows[2]["transcript_status_deltas"], "partial->full:1")
            self.assertEqual(
                rows[2]["risk_class_counts"],
                "single_read_unique_overhang_with_mate_source_support:1",
            )

    def test_read_overhang_plan_input_summary_reports_baseline_and_empty_plan(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidate_delta = root / "candidate_delta.tsv"
            candidate_delta.write_text(
                "label\timpact_baseline\teffect_class\n"
                "seedA\tcycle674\tcoverage_gain\n"
                "seedA\tcycle674\tno_measured_effect\n"
                "seedB\tcycle718\tno_measured_effect\n"
            )
            residual = root / "candidate_residual.tsv"
            residual.write_text(
                "label\teffect_class\n"
                "seedA\tcoverage_gain\n"
            )
            plan = root / "component_recovery_plan.tsv"
            plan.write_text(
                "label\tnext_recovery_route\n"
                "seedA\traw_graph_or_component_recovery_required\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            out = root / "plan_input_summary.tsv"
            rows = module.write_candidate_residual_read_overhang_plan_input_summary(
                out,
                candidate_delta,
                residual,
                plan,
                [
                    module.Case(
                        "seedA", Path("component.fa"), Path("readsA"), Path("truth.fa")
                    ),
                    module.Case(
                        "seedB", Path("component.fa"), Path("readsB"), Path("truth.fa")
                    ),
                ],
            )

            self.assertEqual([row["label"] for row in rows], ["seedA", "seedB", "total"])
            self.assertEqual(rows[0]["candidate_delta_rows"], "2")
            self.assertEqual(rows[0]["candidate_delta_impact_baselines"], "cycle674:2")
            self.assertEqual(
                rows[0]["candidate_delta_effect_class_counts"],
                "coverage_gain:1;no_measured_effect:1",
            )
            self.assertEqual(rows[0]["residual_rows"], "1")
            self.assertEqual(rows[0]["component_recovery_plan_rows"], "1")
            self.assertEqual(rows[1]["component_recovery_plan_rows"], "0")
            self.assertEqual(rows[2]["candidate_delta_impact_baselines"], "cycle674:2;cycle718:1")
            self.assertEqual(rows[2]["component_recovery_plan_rows"], "1")

    def test_direct_terminal_partial_overhang_plan_skips_terminal_kmer_sources(
        self,
    ) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        transcripts = {
            "tx_left": {
                "status": "partial",
                "partial_completion_action": "extend_left",
                "interval_coverage": "0.86",
                "hits": "sourceA:45-200:+",
            },
            "tx_terminal_kmer": {
                "status": "partial",
                "partial_completion_action": "extend_left",
                "interval_coverage": "0.89",
                "hits": "sourceB|terminal_kmer_extend|k=17:132-500:+",
            },
            "tx_low": {
                "status": "partial",
                "partial_completion_action": "extend_right",
                "interval_coverage": "0.40",
                "hits": "sourceC:1-120:+",
            },
        }

        rows = module.direct_terminal_partial_read_overhang_plan_rows(
            "seedA",
            transcripts,
            0.8,
            allow_terminal_kmer_extend_sources=False,
        )

        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["candidate_id"], "direct_terminal_overhang_tx_left")
        self.assertEqual(rows[0]["source_record"], "sourceA")
        self.assertEqual(rows[0]["terminal_side"], "left")

        rows = module.direct_terminal_partial_read_overhang_plan_rows(
            "seedA",
            transcripts,
            0.8,
            allow_terminal_kmer_extend_sources=True,
        )

        self.assertEqual(
            [row["candidate_id"] for row in rows],
            [
                "direct_terminal_overhang_tx_left",
                "direct_terminal_overhang_tx_terminal_kmer",
            ],
        )

    def test_direct_terminal_partial_overhang_command_uses_read_overhang_tool(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            case = module.Case(
                "seedA",
                root / "component.fa",
                root / "reads",
                root / "truth.fa",
            )
            paths = module.case_paths(root / "out", case)
            args = argparse.Namespace(
                candidate_residual_read_overhang_min_anchor_bases=10,
                candidate_residual_read_overhang_min_added_bases=20,
                candidate_residual_read_overhang_min_support=1,
                candidate_residual_read_overhang_max_added_bases=120,
                candidate_residual_read_overhang_mate_source_k=21,
                candidate_residual_read_overhang_min_support_margin=1,
                candidate_residual_read_overhang_require_mate_source_kmer_support=True,
                candidate_residual_read_overhang_require_unique_overhang=True,
                direct_terminal_partial_read_overhang_allow_nested_overhang_family=True,
                direct_terminal_partial_read_overhang_min_nested_overhang_family_support=2,
                direct_terminal_partial_read_overhang_nested_overhang_family_max_mismatches=1,
                direct_terminal_partial_read_overhang_nested_overhang_family_top_support_only=True,
            )

            command = module.build_direct_terminal_partial_read_overhang_command(
                case, paths, args
            )

            self.assertIn("materialize_candidate_residual_read_overhangs.py", command[1])
            self.assertIn(
                str(paths["direct_terminal_partial_read_overhang_plan"]),
                command,
            )
            self.assertIn(
                str(paths["direct_terminal_partial_read_overhang_audit"]),
                command,
            )
            self.assertEqual(
                command[command.index("--replay-record-prefix") + 1],
                "direct_terminal_partial_read_overhang",
            )
            self.assertIn("--require-mate-source-kmer-support", command)
            self.assertIn("--require-unique-overhang", command)
            self.assertIn("--allow-nested-overhang-family", command)
            self.assertEqual(
                command[command.index("--min-nested-overhang-family-support") + 1],
                "2",
            )
            self.assertEqual(
                command[command.index("--nested-overhang-family-max-mismatches") + 1],
                "1",
            )
            self.assertIn("--nested-overhang-family-top-support-only", command)

    def test_direct_terminal_partial_gate_can_require_all_case_rows(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        rows = [
            {"label": "seedA", "gate_status": "pass", "reasons": ""},
            {
                "label": "seedB",
                "gate_status": "fail",
                "reasons": "full_plus_delta_below_min",
            },
            {"label": "total", "gate_status": "pass", "reasons": ""},
        ]
        total_only_args = argparse.Namespace(
            direct_terminal_partial_read_overhang_require_all_case_gates=False
        )
        all_case_args = argparse.Namespace(
            direct_terminal_partial_read_overhang_require_all_case_gates=True
        )

        self.assertFalse(
            module.direct_terminal_partial_read_overhang_gate_failed(
                rows,
                total_only_args,
            )
        )
        self.assertTrue(
            module.direct_terminal_partial_read_overhang_gate_failed(
                rows,
                all_case_args,
            )
        )
        self.assertEqual(
            module.direct_terminal_partial_read_overhang_gate_failure_reasons(
                rows,
                all_case_args,
            ),
            "seedB:full_plus_delta_below_min",
        )

    def test_direct_terminal_partial_overhang_summary_reports_transcript_effect(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            case = module.Case(
                "seedA",
                root / "component.fa",
                root / "reads",
                root / "truth.fa",
            )
            paths = module.case_paths(root / "out", case)
            paths["dir"].mkdir(parents=True)
            write_per_transcript(
                paths["per_transcript"],
                status="partial",
                coverage="0.80",
                covered="80",
                gap="20",
            )
            write_per_transcript(
                paths["direct_terminal_partial_read_overhang_per_transcript"],
                status="full",
                coverage="0.95",
                covered="95",
                gap="0",
            )
            paths["direct_terminal_partial_read_overhang_summary"].write_text(
                "plan_rows\teligible_rows\tapplied_rows\tappended_records\t"
                "appended_bases\tunique_overhang_rows\tmate_source_supported_rows\t"
                "risk_class_counts\n"
                "1\t1\t1\t1\t120\t1\t1\t"
                "single_read_unique_overhang_with_mate_source_support:1\n"
            )
            paths["direct_terminal_partial_read_overhang_applied"].write_text(
                "label\tcandidate_id\ttranscripts\tstatus\treplay_record\t"
                "direct_filter_effect_class\tdirect_filter_status_delta\t"
                "direct_filter_delta_covered_bases\t"
                "direct_filter_largest_gap_reduction_bases\t"
                "direct_filter_post_status_counts\t"
                "direct_filter_max_post_largest_gap_bases\n"
                "seedA\tdirect_terminal_overhang_tx1\ttx1\tapplied\t"
                "direct_terminal_partial_read_overhang_1\tfull_plus_gain\t"
                "partial->full:1\t15\t20\tfull:1\t0\n"
            )
            paths["direct_terminal_partial_read_overhang"].write_text(
                ">source1\nAACCGGTT\n"
                ">direct_terminal_partial_read_overhang_1 source=source1\n"
                "TTTTAACCGGTT\n"
            )

            row = module.direct_terminal_partial_read_overhang_summary_row(paths)

            self.assertEqual(row["applied_transcripts"], "1")
            self.assertEqual(row["full_plus_gain"], "1")
            self.assertEqual(row["partial_or_full_gain"], "0")
            self.assertEqual(row["total_delta_covered_bases"], "15")
            self.assertEqual(row["total_largest_gap_reduction_bases"], "20")
            self.assertEqual(row["transcript_status_deltas"], "partial->full:1")
            self.assertEqual(row["appended_records"], "1")
            self.assertEqual(row["direct_filter_effect_class_counts"], "full_plus_gain:1")
            self.assertEqual(
                row["direct_filter_status_delta_counts"],
                "partial->full:1",
            )
            self.assertEqual(row["direct_filter_delta_covered_bases"], "15")
            self.assertEqual(row["direct_filter_largest_gap_reduction_bases"], "20")
            self.assertEqual(row["direct_filter_max_post_largest_gap_bases"], "0")

    def test_direct_terminal_partial_filter_marks_non_improving_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            case = module.Case(
                "seedA",
                root / "component.fa",
                root / "reads",
                root / "truth.fa",
            )
            paths = module.case_paths(root / "out", case)
            paths["dir"].mkdir(parents=True)
            write_per_transcript(
                paths["per_transcript"],
                status="partial",
                coverage="0.80",
                covered="80",
                gap="20",
            )
            write_per_transcript(
                paths["direct_terminal_partial_read_overhang_per_transcript"],
                status="partial",
                coverage="0.80",
                covered="80",
                gap="20",
            )
            paths["direct_terminal_partial_read_overhang_applied"].write_text(
                "label\tcandidate_id\ttranscripts\tstatus\treplay_record\n"
                "seedA\tdirect_terminal_overhang_tx1\ttx1\tapplied\t"
                "direct_terminal_partial_read_overhang_1\n"
            )

            rows = module.direct_terminal_partial_read_overhang_filtered_rows(paths)

            self.assertEqual(rows[0]["status"], "filtered_no_transcript_effect")
            self.assertEqual(
                module.rejected_replay_records(rows),
                {"direct_terminal_partial_read_overhang_1"},
            )

    def test_direct_terminal_partial_filter_mode_can_require_full_plus_gain(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            case = module.Case(
                "seedA",
                root / "component.fa",
                root / "reads",
                root / "truth.fa",
            )
            paths = module.case_paths(root / "out", case)
            paths["dir"].mkdir(parents=True)
            write_per_transcript(
                paths["per_transcript"],
                status="partial",
                coverage="0.80",
                covered="80",
                gap="20",
            )
            write_per_transcript(
                paths["direct_terminal_partial_read_overhang_per_transcript"],
                status="partial",
                coverage="0.90",
                covered="90",
                gap="10",
            )
            paths["direct_terminal_partial_read_overhang_applied"].write_text(
                "label\tcandidate_id\ttranscripts\tstatus\treplay_record\n"
                "seedA\tdirect_terminal_overhang_tx1\ttx1\tapplied\t"
                "direct_terminal_partial_read_overhang_1\n"
            )

            any_effect_rows = module.direct_terminal_partial_read_overhang_filtered_rows(
                paths,
                "any-effect",
            )
            full_plus_rows = module.direct_terminal_partial_read_overhang_filtered_rows(
                paths,
                "full-plus",
            )
            full_plus_near_gap_rows = (
                module.direct_terminal_partial_read_overhang_filtered_rows(
                    paths,
                    "full-plus",
                    10,
                )
            )
            full_plus_tight_gap_rows = (
                module.direct_terminal_partial_read_overhang_filtered_rows(
                    paths,
                    "full-plus",
                    9,
                )
            )

            self.assertEqual(any_effect_rows[0]["status"], "applied")
            self.assertEqual(
                any_effect_rows[0]["direct_filter_effect_class"],
                "coverage_gain",
            )
            self.assertEqual(
                any_effect_rows[0]["direct_filter_delta_covered_bases"],
                "10",
            )
            self.assertEqual(
                any_effect_rows[0]["direct_filter_largest_gap_reduction_bases"],
                "10",
            )
            self.assertEqual(
                full_plus_rows[0]["status"],
                "filtered_no_transcript_effect",
            )
            self.assertEqual(
                full_plus_rows[0]["direct_filter_post_status_counts"],
                "partial:1",
            )
            self.assertEqual(
                full_plus_rows[0]["direct_filter_max_post_largest_gap_bases"],
                "10",
            )
            self.assertEqual(full_plus_near_gap_rows[0]["status"], "applied")
            self.assertEqual(
                full_plus_tight_gap_rows[0]["status"],
                "filtered_no_transcript_effect",
            )

    def test_direct_terminal_partial_near_full_gap_worklist_reports_kept_coverage_gain(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            case = module.Case(
                "seedA",
                root / "component.fa",
                root / "reads",
                root / "truth.fa",
            )
            paths = module.case_paths(root / "out", case)
            paths["dir"].mkdir(parents=True)
            paths["direct_terminal_partial_read_overhang_applied"].write_text(
                "label\tcandidate_id\ttranscripts\tstatus\tsource_record\t"
                "replay_record\tdirect_filter_effect_class\t"
                "direct_filter_delta_covered_bases\t"
                "direct_filter_largest_gap_reduction_bases\n"
                "seedA\tdirect_terminal_overhang_tx1\ttx1\tapplied\t"
                "source1\tdirect_terminal_partial_read_overhang_1\t"
                "coverage_gain\t90\t90\n"
                "seedA\tdirect_terminal_overhang_tx2\ttx2\tapplied\t"
                "source2\tdirect_terminal_partial_read_overhang_2\t"
                "full_plus_gain\t24\t24\n"
            )
            paths["direct_terminal_partial_read_overhang_per_transcript"].write_text(
                "transcript\tstatus\tpartial_completion_class\t"
                "partial_missing_side\tinterval_coverage\tcovered_bases\t"
                "uncovered_bases\tleft_gap_bases\tright_gap_bases\t"
                "largest_gap_bases\tbest_kmer_record\n"
                "tx1\tpartial\thigh_partial\tright\t0.82\t350\t79\t2\t77\t"
                "77\tdirect_terminal_partial_read_overhang_1\n"
                "tx2\tfull\tfull\tnone\t1.0\t429\t0\t0\t0\t0\t"
                "direct_terminal_partial_read_overhang_2\n"
            )

            rows = module.direct_terminal_partial_near_full_gap_worklist_rows(paths, 80)

            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["transcript"], "tx1")
            self.assertEqual(rows[0]["largest_gap_bases"], "77")
            self.assertEqual(rows[0]["next_stage_action"], "bridge_right_residual_gap")
            self.assertEqual(
                rows[0]["best_kmer_record"],
                "direct_terminal_partial_read_overhang_1",
            )

    def test_direct_terminal_partial_gap_bridge_plan_uses_replay_record_source(
        self,
    ) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        row = module.direct_terminal_partial_gap_bridge_plan_row(
            {
                "label": "seedA",
                "candidate_id": "direct_terminal_overhang_tx1",
                "transcript": "tx1",
                "partial_missing_side": "right",
                "best_kmer_record": "direct_terminal_partial_read_overhang_1",
                "replay_record": "direct_terminal_partial_read_overhang_1",
                "interval_coverage": "0.82",
                "largest_gap_bases": "77",
            }
        )

        self.assertEqual(row["candidate_id"], "direct_gap_bridge_tx1")
        self.assertEqual(
            row["source_record"],
            "direct_terminal_partial_read_overhang_1",
        )
        self.assertEqual(row["terminal_side"], "right")
        self.assertEqual(row["partial_completion_action"], "extend_right")
        self.assertEqual(row["bridge_source"], "direct_terminal_overhang_tx1")

    def test_direct_terminal_partial_post_bridge_near_full_rows_report_residuals(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            case = module.Case(
                "seedA",
                root / "component.fa",
                root / "reads",
                root / "truth.fa",
            )
            paths = module.case_paths(root / "out", case)
            paths["dir"].mkdir(parents=True)
            paths["direct_terminal_partial_gap_bridge_per_transcript"].write_text(
                "transcript\tstatus\tpartial_completion_class\tpartial_missing_side\t"
                "interval_coverage\tcovered_bases\tuncovered_bases\tleft_gap_bases\t"
                "right_gap_bases\tlargest_gap_bases\tbest_kmer_record\thits\n"
                "tx1\tpartial\thigh_partial\tmixed\t0.87\t170\t30\t20\t10\t"
                "30\tMinTx_cp1|terminal_kmer_extend|k=17\t"
                "MinTx_cp1|terminal_kmer_extend|k=17:20-190:+;MinTx_cp2:40-200:+\n"
                "tx2\tpartial\thigh_partial\tright\t0.50\t100\t100\t0\t100\t"
                "100\tMinTx_cp3\tMinTx_cp3:1-100:+\n"
            )

            rows = module.direct_terminal_partial_post_bridge_near_full_rows(
                paths,
                80,
                0.6,
            )

            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["transcript"], "tx1")
            self.assertEqual(rows[0]["next_stage_action"], "bridge_mixed_residual_gap")
            self.assertEqual(rows[0]["terminal_kmer_extend_best_record"], "true")
            self.assertEqual(
                rows[0]["hit_records"],
                "MinTx_cp1|terminal_kmer_extend|k=17;MinTx_cp2",
            )

    def test_post_bridge_near_full_max_gap_can_override_direct_gap_ceiling(
        self,
    ) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        inherited = argparse.Namespace(
            direct_terminal_partial_near_full_gap_worklist_max_gap=180,
            direct_terminal_partial_post_bridge_near_full_max_gap=None,
        )
        overridden = argparse.Namespace(
            direct_terminal_partial_near_full_gap_worklist_max_gap=180,
            direct_terminal_partial_post_bridge_near_full_max_gap=280,
        )

        self.assertEqual(module.post_bridge_near_full_max_gap(inherited), 180)
        self.assertEqual(module.post_bridge_near_full_max_gap(overridden), 280)

    def test_post_bridge_mixed_context_reports_sibling_bounds(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            case = module.Case(
                "seedA",
                root / "component.fa",
                root / "reads",
                root / "truth.fa",
            )
            paths = module.case_paths(root / "out", case)
            paths["dir"].mkdir(parents=True)
            (root / "out" / "direct_terminal_partial_post_bridge_near_full_worklist.tsv").write_text(
                "label\ttranscript\tpartial_missing_side\tinterval_coverage\t"
                "left_gap_bases\tright_gap_bases\tlargest_gap_bases\t"
                "best_kmer_record\thit_records\n"
                "seedA\ttx1\tmixed\t0.88\t20\t10\t40\t"
                "source1\tupA;source1;downB\n"
            )
            paths["direct_terminal_partial_gap_bridge_per_transcript"].write_text(
                "transcript\thits\n"
                "tx1\tupA:1-100:+;source1:120-220:+;downB:240-320:+\n"
            )

            rows = module.direct_terminal_partial_post_bridge_mixed_context_rows(paths)

            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["source_hit_start"], "120")
            self.assertEqual(rows[0]["nearest_upstream_record"], "upA")
            self.assertEqual(rows[0]["nearest_upstream_gap_bases"], "20")
            self.assertEqual(rows[0]["nearest_downstream_record"], "downB")
            self.assertEqual(rows[0]["nearest_downstream_gap_bases"], "20")
            self.assertEqual(rows[0]["mixed_context_class"], "bounded_by_gapped_siblings")

    def test_post_bridge_mixed_stitch_candidate_uses_sequence_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            case = module.Case(
                "seedA",
                root / "component.fa",
                root / "reads",
                root / "truth.fa",
            )
            paths = module.case_paths(root / "out", case)
            paths["dir"].mkdir(parents=True)
            (root / "out" / "direct_terminal_partial_post_bridge_near_full_worklist.tsv").write_text(
                "label\ttranscript\tpartial_missing_side\tinterval_coverage\t"
                "left_gap_bases\tright_gap_bases\tlargest_gap_bases\t"
                "best_kmer_record\thit_records\n"
                "seedA\ttx1\tmixed\t0.88\t20\t10\t40\t"
                "source1\tupA;source1;downB\n"
            )
            paths["direct_terminal_partial_gap_bridge"].write_text(
                ">upA\nAAAACCCC\n"
                ">source1\nGGGGTTTT\n"
                ">downB\nTTTTCCCC\n"
            )
            paths["direct_terminal_partial_gap_bridge_per_transcript"].write_text(
                "transcript\thits\n"
                "tx1\tupA:1-100:+;source1:120-220:+;downB:200-320:+\n"
            )

            rows = module.direct_terminal_partial_post_bridge_mixed_stitch_candidate_rows(
                paths
            )

            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["mixed_context_class"], "bounded_by_gapped_siblings")
            self.assertEqual(rows[0]["upstream_gap_bases"], "20")
            self.assertEqual(rows[0]["source_downstream_sequence_overlap_bases"], "4")
            self.assertEqual(
                rows[0]["candidate_status"],
                "overlap_bound_with_residual_gap",
            )
            self.assertEqual(
                rows[0]["stitch_action"],
                "stitch_overlap_then_bridge_gap",
            )

    def test_materialize_mixed_stitch_candidate_orients_and_merges(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        row = module.materialize_mixed_stitch_candidate(
            {
                "label": "seedA",
                "candidate_id": "cand1",
                "transcript": "tx1",
                "source_record": "source1",
                "source_orientation": "+",
                "upstream_record": "upA",
                "upstream_orientation": "-",
                "downstream_record": "downB",
                "downstream_orientation": "+",
                "upstream_source_sequence_overlap_bases": "8",
                "source_downstream_sequence_overlap_bases": "4",
                "candidate_status": "overlap_stitchable",
                "stitch_action": "stitch_overlapping_siblings",
            },
            {
                "upA": "GGGGTTTT",
                "source1": "AAAACCCC",
                "downB": "CCCCGGGG",
            },
            1,
        )

        self.assertEqual(row["status"], "applied")
        self.assertEqual(row["replay_record"], "direct_terminal_partial_post_bridge_mixed_stitch_1")
        self.assertEqual(row["stitched_records"], "upA;source1;downB")
        self.assertEqual(row["stitched_sequence"], "AAAACCCCGGGG")

    def test_mixed_gap_evidence_counts_single_and_pair_links(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        row = module.mixed_gap_evidence_row(
            {
                "label": "seedA",
                "candidate_id": "cand1",
                "transcript": "tx1",
            },
            "upstream_source",
            "upA",
            "source1",
            12,
            "AAAACCCCGGGG",
            "TTTTACACGCGC",
            [
                ("AAAACCCCTTTTACAC", "NNNNNNNN"),
                ("AAAACCCC", "TTTTACAC"),
                ("CCCCCCCC", "GGGGGGGG"),
            ],
            5,
        )

        self.assertEqual(row["single_read_link_support"], "1")
        self.assertEqual(row["read_pair_link_support"], "2")
        self.assertEqual(row["gap_bridge_evidence_class"], "single_read_spans_gap")
        self.assertEqual(row["terminal_left_kmer"], "CGGGG")
        self.assertEqual(row["terminal_right_kmer"], "TTTTA")
        self.assertEqual(row["terminal_single_read_link_support"], "0")
        self.assertEqual(row["terminal_read_pair_link_support"], "0")
        self.assertEqual(
            row["terminal_gap_bridge_evidence_class"],
            "no_read_pair_gap_bridge",
        )

    def test_materialize_mixed_gap_bridge_uses_terminal_read_insert(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        row = module.materialize_mixed_gap_bridge_evidence(
            {
                "label": "seedA",
                "candidate_id": "cand1",
                "transcript": "tx1",
                "gap_side": "source_downstream",
                "left_record": "leftA",
                "right_record": "rightB",
                "gap_bases": "12",
                "terminal_left_kmer": "AAA",
                "terminal_right_kmer": "CCC",
                "terminal_gap_bridge_evidence_class": "single_read_spans_gap",
            },
            {
                "leftA": "GGGAAA",
                "rightB": "CCCGGG",
            },
            list(
                module.oriented_named_reads_from_pairs(
                    [
                        ("AAATTTCCC", "GGGCCC"),
                        ("AAATTTCCC", "TTTAAA"),
                        ("AAAGGGCCC", "AAAGGG"),
                    ]
                )
            ),
            1,
            read_pairs=[
                ("AAATTTCCC", "GGGCCC"),
                ("AAATTTCCC", "TTTAAA"),
                ("AAAGGGCCC", "AAAGGG"),
            ],
        )

        self.assertEqual(row["status"], "applied")
        self.assertEqual(row["selected_bridge_insert_sequence"], "TTT")
        self.assertEqual(row["selected_bridge_support"], "2")
        self.assertEqual(row["distinct_bridge_inserts"], "2")
        self.assertEqual(row["selected_bridge_insert_gap_delta"], "-9")
        self.assertEqual(row["selected_bridge_insert_gap_fraction"], "0.25")
        self.assertEqual(row["selected_bridge_mate_any_terminal_support"], "2")
        self.assertEqual(row["selected_bridge_mate_left_terminal_support"], "1")
        self.assertEqual(row["selected_bridge_mate_right_terminal_support"], "1")
        self.assertEqual(row["selected_bridge_mate_both_terminal_support"], "0")
        self.assertEqual(row["stitched_sequence"], "GGGAAATTTCCCGGG")

    def test_materialize_mixed_gap_bridge_skips_short_insert_for_gap(
        self,
    ) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        row = module.materialize_mixed_gap_bridge_evidence(
            {
                "label": "seedA",
                "candidate_id": "cand1",
                "transcript": "tx1",
                "gap_side": "source_downstream",
                "left_record": "leftA",
                "right_record": "rightB",
                "gap_bases": "12",
                "terminal_left_kmer": "AAA",
                "terminal_right_kmer": "CCC",
                "terminal_gap_bridge_evidence_class": "single_read_spans_gap",
            },
            {
                "leftA": "GGGAAA",
                "rightB": "CCCGGG",
            },
            list(
                module.oriented_named_reads_from_pairs(
                    [
                        ("AAATTTCCC", "GGGCCC"),
                        ("AAATTTCCC", "AAACCC"),
                    ]
                )
            ),
            1,
            read_pairs=[
                ("AAATTTCCC", "GGGCCC"),
                ("AAATTTCCC", "AAACCC"),
            ],
            min_insert_gap_fraction=0.9,
        )

        self.assertEqual(row["status"], "bridge_insert_shorter_than_gap")
        self.assertEqual(row["selected_bridge_insert_sequence"], "TTT")
        self.assertEqual(row["selected_bridge_support"], "2")
        self.assertEqual(row["selected_bridge_insert_gap_delta"], "-9")
        self.assertEqual(row["selected_bridge_insert_gap_fraction"], "0.25")
        self.assertEqual(row["selected_bridge_mate_any_terminal_support"], "2")
        self.assertEqual(row["selected_bridge_mate_left_terminal_support"], "1")
        self.assertEqual(row["selected_bridge_mate_right_terminal_support"], "2")
        self.assertEqual(row["selected_bridge_mate_both_terminal_support"], "1")
        self.assertEqual(row["stitched_sequence"], "")

    def test_mixed_gap_bridge_priority_classifies_candidate_actions(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        near_complete = module.mixed_gap_bridge_priority_row(
            {
                "label": "seedA",
                "candidate_id": "near1",
                "transcript": "tx1",
                "gap_side": "source_downstream",
                "gap_bases": "100",
                "selected_bridge_insert_bases": "95",
                "selected_bridge_insert_gap_delta": "-5",
                "selected_bridge_insert_gap_fraction": "0.95",
                "selected_bridge_support": "3",
                "distinct_bridge_inserts": "1",
                "selected_bridge_mate_any_terminal_support": "0",
                "selected_bridge_mate_left_terminal_support": "0",
                "selected_bridge_mate_right_terminal_support": "0",
                "selected_bridge_mate_both_terminal_support": "0",
                "status": "applied",
            }
        )
        mate_both = module.mixed_gap_bridge_priority_row(
            {
                "label": "seedA",
                "candidate_id": "pair1",
                "transcript": "tx2",
                "gap_side": "source_downstream",
                "gap_bases": "120",
                "selected_bridge_insert_bases": "40",
                "selected_bridge_insert_gap_delta": "-80",
                "selected_bridge_insert_gap_fraction": "0.333333333333",
                "selected_bridge_support": "2",
                "distinct_bridge_inserts": "1",
                "selected_bridge_mate_any_terminal_support": "2",
                "selected_bridge_mate_left_terminal_support": "2",
                "selected_bridge_mate_right_terminal_support": "1",
                "selected_bridge_mate_both_terminal_support": "1",
                "status": "bridge_insert_shorter_than_gap",
            }
        )
        unsupported = module.mixed_gap_bridge_priority_row(
            {
                "label": "seedA",
                "candidate_id": "none1",
                "transcript": "tx3",
                "gap_side": "source_downstream",
                "selected_bridge_support": "0",
                "status": "skipped_terminal_evidence",
            }
        )

        self.assertEqual(near_complete["priority_class"], "near_complete_insert")
        self.assertEqual(
            near_complete["next_action_hint"],
            "evaluate_strict_bridge_materialization",
        )
        self.assertEqual(
            mate_both["priority_class"],
            "mate_both_terminal_supported",
        )
        self.assertEqual(
            mate_both["next_action_hint"],
            "try_pair_consensus_gap_completion",
        )
        self.assertEqual(
            unsupported["priority_class"],
            "unsupported_terminal_bridge",
        )
        self.assertGreater(
            float(near_complete["priority_score"]),
            float(mate_both["priority_score"]),
        )
        self.assertGreater(
            float(mate_both["priority_score"]),
            float(unsupported["priority_score"]),
        )

    def test_residual_partial_priority_ranks_full_kmer_small_gap(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        full_kmer = module.residual_partial_priority_row(
            "seedA",
            {
                "transcript": "tx_full_kmer",
                "gene_id": "gene1",
                "status": "partial",
                "partial_completion_class": "high_partial",
                "partial_completion_action": "bridge_gap",
                "partial_missing_side": "mixed",
                "interval_coverage": "0.94",
                "single_record_coverage": "0.80",
                "kmer_coverage": "1.0",
                "full_kmer": "1",
                "truth_contained_in_assembly": "0",
                "hit_contigs": "2",
                "best_kmer_record": "contig1",
                "best_kmer_record_transcript_fraction": "0.94",
                "covered_bases": "940",
                "uncovered_bases": "60",
                "left_gap_bases": "0",
                "right_gap_bases": "60",
                "largest_gap_bases": "60",
                "covered_intervals": "1-940",
            },
        )
        terminal = module.residual_partial_priority_row(
            "seedA",
            {
                "transcript": "tx_terminal",
                "gene_id": "gene2",
                "status": "partial",
                "partial_completion_class": "mid_partial",
                "partial_completion_action": "extend_right",
                "partial_missing_side": "right",
                "interval_coverage": "0.75",
                "single_record_coverage": "0.75",
                "kmer_coverage": "0.72",
                "full_kmer": "0",
                "truth_contained_in_assembly": "0",
                "hit_contigs": "1",
                "best_kmer_record": "contig2",
                "best_kmer_record_transcript_fraction": "0.75",
                "covered_bases": "300",
                "uncovered_bases": "100",
                "left_gap_bases": "0",
                "right_gap_bases": "100",
                "largest_gap_bases": "100",
                "covered_intervals": "1-300",
            },
        )
        contained = module.residual_partial_priority_row(
            "seedA",
            {
                "transcript": "tx_contained",
                "gene_id": "gene3",
                "status": "partial",
                "partial_completion_class": "high_partial",
                "partial_completion_action": "inspect",
                "partial_missing_side": "mixed",
                "interval_coverage": "0.80",
                "single_record_coverage": "0.80",
                "kmer_coverage": "0.78",
                "full_kmer": "0",
                "truth_contained_in_assembly": "1",
                "hit_contigs": "1",
                "largest_gap_bases": "180",
                "uncovered_bases": "180",
            },
        )

        self.assertEqual(full_kmer["priority_class"], "full_kmer_small_gap")
        self.assertEqual(
            full_kmer["next_action_hint"],
            "target_interval_stitch_or_boundary_fix",
        )
        self.assertEqual(
            terminal["priority_class"],
            "terminal_extension_candidate",
        )
        self.assertEqual(contained["priority_class"], "contained_partial")
        self.assertGreater(
            float(contained["priority_score"]),
            float(full_kmer["priority_score"]),
        )
        self.assertGreater(
            float(full_kmer["priority_score"]),
            float(terminal["priority_score"]),
        )

    def test_full_kmer_partial_boundary_diagnostic_splits_gap_modes(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        internal = module.full_kmer_partial_boundary_row(
            "seedA",
            {
                "transcript": "tx_internal",
                "gene_id": "gene1",
                "interval_coverage": "0.84",
                "kmer_coverage": "1.0",
                "hit_contigs": "2",
                "best_kmer_record": "contig1",
                "covered_bases": "640",
                "uncovered_bases": "125",
                "left_gap_bases": "2",
                "right_gap_bases": "1",
                "largest_gap_bases": "122",
                "covered_intervals": "2-488;610-764",
            },
        )
        terminal = module.full_kmer_partial_boundary_row(
            "seedA",
            {
                "transcript": "tx_terminal",
                "gene_id": "gene2",
                "interval_coverage": "0.57",
                "kmer_coverage": "1.0",
                "hit_contigs": "1",
                "best_kmer_record": "contig2",
                "covered_bases": "238",
                "uncovered_bases": "176",
                "left_gap_bases": "6",
                "right_gap_bases": "170",
                "largest_gap_bases": "170",
                "covered_intervals": "6-244",
            },
        )

        self.assertEqual(internal["covered_interval_count"], "2")
        self.assertEqual(internal["internal_gap_count"], "1")
        self.assertEqual(internal["internal_gap_bases"], "121")
        self.assertEqual(internal["boundary_gap_bases"], "3")
        self.assertEqual(internal["diagnostic_class"], "internal_interval_gap")
        self.assertEqual(
            internal["next_action_hint"],
            "stitch_internal_interval_boundary",
        )
        self.assertEqual(terminal["covered_interval_count"], "1")
        self.assertEqual(terminal["internal_gap_count"], "0")
        self.assertEqual(terminal["boundary_gap_bases"], "176")
        self.assertEqual(terminal["diagnostic_class"], "terminal_boundary_gap")
        self.assertEqual(
            terminal["next_action_hint"],
            "extend_terminal_boundary",
        )
        self.assertGreater(
            float(internal["diagnostic_score"]),
            float(terminal["diagnostic_score"]),
        )

    def test_full_kmer_internal_interval_stitch_requires_sequence_overlap(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        row = {
            "transcript": "tx_internal",
            "gene_id": "gene1",
            "status": "partial",
            "full_kmer": "1",
            "interval_coverage": "0.84",
            "kmer_coverage": "1.0",
            "hit_contigs": "2",
            "best_kmer_record": "left",
            "covered_bases": "640",
            "uncovered_bases": "125",
            "left_gap_bases": "2",
            "right_gap_bases": "1",
            "largest_gap_bases": "122",
            "covered_intervals": "2-488;610-764",
            "hits": "left:2-488:+;right:610-764:+",
        }

        applied = module.full_kmer_internal_interval_stitch_rows_for_transcript(
            "seedA",
            row,
            {"left": "AAAACCCC", "right": "CCCCGGGG"},
            min_overlap=4,
            replay_index=1,
        )
        skipped = module.full_kmer_internal_interval_stitch_rows_for_transcript(
            "seedA",
            row,
            {"left": "AAAACCCC", "right": "TTTTGGGG"},
            min_overlap=4,
            replay_index=1,
        )

        self.assertEqual(len(applied), 1)
        self.assertEqual(applied[0]["status"], "applied")
        self.assertEqual(applied[0]["internal_gap_bases"], "121")
        self.assertEqual(applied[0]["suffix_prefix_overlap_bases"], "4")
        self.assertEqual(applied[0]["stitched_sequence"], "AAAACCCCGGGG")
        self.assertEqual(len(skipped), 1)
        self.assertEqual(
            skipped[0]["status"],
            "internal_gap_without_sequence_overlap",
        )
        self.assertEqual(skipped[0]["replay_record"], "")

    def test_full_kmer_internal_interval_gap_bridge_evidence_and_guard(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        row = {
            "transcript": "tx_internal",
            "gene_id": "gene1",
            "status": "partial",
            "full_kmer": "1",
            "interval_coverage": "0.84",
            "kmer_coverage": "1.0",
            "hit_contigs": "2",
            "best_kmer_record": "left",
            "covered_bases": "640",
            "uncovered_bases": "125",
            "left_gap_bases": "2",
            "right_gap_bases": "1",
            "largest_gap_bases": "122",
            "covered_intervals": "2-488;610-764",
            "hits": "left:2-488:+;right:610-764:+",
        }
        records = {"left": "AAAACCCC", "right": "GGGGTTTT"}
        candidates = module.full_kmer_internal_interval_gap_bridge_candidates(
            "seedA",
            row,
            records,
        )
        evidence = module.full_kmer_internal_interval_gap_bridge_evidence_row(
            candidates[0],
            records,
            [("AACCCCGGGGTT", "TTTTAAAA")],
            4,
        )
        guarded = module.materialize_mixed_gap_bridge_evidence(
            evidence,
            records,
            [("read1/1", "AACCCCGGGGTT")],
            replay_index=1,
            min_insert_gap_fraction=0.75,
            replay_prefix="full_kmer_internal_interval_gap_bridge",
        )
        applied = module.materialize_mixed_gap_bridge_evidence(
            evidence,
            records,
            [("read1/1", "AACCCCGGGGTT")],
            replay_index=1,
            min_insert_gap_fraction=0.0,
            replay_prefix="full_kmer_internal_interval_gap_bridge",
        )

        self.assertEqual(len(candidates), 1)
        self.assertEqual(candidates[0]["gap_side"], "internal_interval")
        self.assertEqual(evidence["terminal_left_kmer"], "CCCC")
        self.assertEqual(evidence["terminal_right_kmer"], "GGGG")
        self.assertEqual(evidence["terminal_single_read_link_support"], "1")
        self.assertEqual(guarded["status"], "bridge_insert_shorter_than_gap")
        self.assertEqual(guarded["selected_bridge_insert_bases"], "")
        self.assertEqual(applied["status"], "applied")
        self.assertEqual(
            applied["replay_record"],
            "full_kmer_internal_interval_gap_bridge_1",
        )

    def test_local_path_bridge_can_supply_pair_only_insert(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        path = module.local_path_bridge_between_kmers(
            [("read1/1", "AAAACCCCTT"), ("read1/2", "CCCCTTTTGGGG")],
            "CCCC",
            "GGGG",
            4,
            max_steps=20,
        )
        evidence = {
            "label": "seedA",
            "candidate_id": "candidate1",
            "transcript": "tx1",
            "gap_side": "internal_interval",
            "left_record": "left",
            "right_record": "right",
            "gap_bases": "4",
            "k": "4",
            "terminal_left_kmer": "CCCC",
            "terminal_right_kmer": "GGGG",
            "terminal_gap_bridge_evidence_class": "paired_reads_bridge_gap",
        }
        row = module.materialize_mixed_gap_bridge_evidence(
            evidence,
            {"left": "AAAACCCC", "right": "GGGGAAAA"},
            [],
            replay_index=1,
            local_path_reads=[
                ("read1/1", "AAAACCCCTT"),
                ("read1/2", "CCCCTTTTGGGG"),
            ],
            min_insert_gap_fraction=0.75,
            replay_prefix="full_kmer_internal_interval_gap_bridge",
        )

        self.assertIsNotNone(path)
        self.assertEqual(path["insert_sequence"], "TTTT")
        self.assertEqual(row["status"], "applied")
        self.assertEqual(row["selected_bridge_source"], "local_path_insert")
        self.assertEqual(row["selected_bridge_insert_sequence"], "TTTT")
        self.assertEqual(row["selected_bridge_local_path_steps"], "8")

    def test_local_path_bridge_can_skip_short_repeat_shortcut(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        reads = [
            ("shortcut", "AAAACCGGGG"),
            ("long1", "AAAACCTTTA"),
            ("long2", "CCTTTAAACC"),
            ("long3", "TTTAAACCGGGG"),
        ]

        unconstrained = module.local_path_bridge_between_kmers(
            reads,
            "AACC",
            "GGGG",
            4,
            max_steps=20,
        )
        constrained = module.local_path_bridge_between_kmers(
            reads,
            "AACC",
            "GGGG",
            4,
            max_steps=20,
            min_insert_bases=7,
        )
        overrun_rejected = module.local_path_bridge_between_kmers(
            reads,
            "AACC",
            "GGGG",
            4,
            max_steps=20,
            min_insert_bases=7,
            max_insert_bases=7,
        )
        rejected_path, rejected_summary = module.local_path_bridge_search_between_kmers(
            reads,
            "AACC",
            "GGGG",
            4,
            max_steps=20,
            min_insert_bases=7,
            max_insert_bases=7,
        )

        self.assertIsNotNone(unconstrained)
        self.assertEqual(unconstrained["insert_sequence"], "")
        self.assertIsNotNone(constrained)
        self.assertEqual(constrained["insert_sequence"], "TTTAAACC")
        self.assertIsNone(overrun_rejected)
        self.assertIsNone(rejected_path)
        self.assertEqual(rejected_summary["candidate_count"], 3)
        self.assertEqual(rejected_summary["shorter_count"], 1)
        self.assertEqual(rejected_summary["overrun_count"], 2)
        self.assertEqual(rejected_summary["best_shorter_insert_bases"], 0)
        self.assertEqual(rejected_summary["best_shorter_min_edge_support"], 2)
        self.assertEqual(rejected_summary["best_overrun_insert_bases"], 8)
        self.assertEqual(rejected_summary["best_overrun_min_edge_support"], 1)
        self.assertEqual(rejected_summary["candidate_insert_bases"], [0, 8, 16])
        self.assertEqual(rejected_summary["candidate_min_edge_supports"], [2, 1, 1])
        self.assertEqual(rejected_summary["candidate_length_step_gcd"], "8")

    def test_gap_closest_probe_can_apply_guard_rejected_local_path(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        reads = [
            ("shortcut", "AAAACCGGGG"),
            ("long1", "AAAACCTTTA"),
            ("long2", "CCTTTAAACC"),
            ("long3", "TTTAAACCGGGG"),
        ]
        evidence = {
            "label": "seedA",
            "candidate_id": "candidate1",
            "transcript": "tx1",
            "gap_side": "internal_interval",
            "left_record": "left",
            "right_record": "right",
            "gap_bases": "7",
            "k": "4",
            "terminal_left_kmer": "AACC",
            "terminal_right_kmer": "GGGG",
            "terminal_gap_bridge_evidence_class": "paired_reads_bridge_gap",
        }

        guarded = module.materialize_mixed_gap_bridge_evidence(
            evidence,
            {"left": "TTTTAACC", "right": "GGGGAAAA"},
            [],
            replay_index=1,
            local_path_reads=reads,
            min_insert_gap_fraction=0.75,
            replay_prefix="full_kmer_internal_interval_gap_bridge",
        )
        probe = module.materialize_mixed_gap_bridge_evidence(
            evidence,
            {"left": "TTTTAACC", "right": "GGGGAAAA"},
            [],
            replay_index=1,
            local_path_reads=reads,
            min_insert_gap_fraction=0.75,
            replay_prefix="full_kmer_internal_interval_gap_closest_probe",
            force_gap_closest_local_path=True,
        )

        self.assertEqual(guarded["status"], "no_read_bridge_insert")
        self.assertEqual(probe["status"], "applied")
        self.assertEqual(probe["selected_bridge_source"], "gap_closest_local_path_probe")
        self.assertEqual(probe["selected_bridge_insert_sequence"], "TTTAAACC")
        self.assertEqual(probe["selected_bridge_insert_gap_delta"], "1")

    def test_gap_closest_probe_artifact_row_blocks_uncontained_repeat_copy(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        row = module.full_kmer_internal_interval_gap_closest_probe_artifact_row(
            "yeast_seed1",
            {
                "candidate_id": "full_kmer_internal_gap_tx_left_right",
                "transcript": "tx1",
                "gap_bases": "121",
                "selected_bridge_insert_bases": "122",
                "selected_bridge_insert_gap_delta": "1",
                "selected_bridge_local_path_gap_closest_pair_span_in_library_support": "18",
                "selected_bridge_local_path_best_pair_span_insert_bases": "86",
                "selected_bridge_local_path_repeat_copy_conflict_class": (
                    "pair_span_prefers_different_repeat_copy"
                ),
                "selected_bridge_exact_source_near_gap_count": "0",
                "selected_bridge_fuzzy_source_near_gap_count": "0",
            },
            "full_kmer_internal_interval_gap_closest_probe_1",
            {
                "status": "uncontained",
                "length": "762",
                "best_truth_kmer_transcript": "tx1",
                "best_truth_kmer_coverage": "0.995",
                "truth_kmer_precision": "1.0",
                "uncontained_truth_kmer_supported": "1",
            },
            existed_in_base=False,
        )

        self.assertEqual(row["record_delta_class"], "new_record")
        self.assertEqual(
            row["artifact_class"],
            "uncontained;uncontained_truth_kmer_supported",
        )
        self.assertEqual(
            row["recommended_action"],
            "block_until_independent_near_gap_or_repeat_copy_evidence",
        )

    def test_filter_gap_closest_probe_records_removes_blocked_records(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        kept, rows = module.filter_gap_closest_probe_records(
            "seedA",
            [
                ("base_record", "AAAA"),
                ("probe_blocked detail", "CCCC"),
                ("probe_kept", "GGGG"),
            ],
            [
                {
                    "label": "seedA",
                    "replay_record": "probe_blocked",
                    "candidate_id": "candidate1",
                    "transcript": "tx1",
                    "artifact_class": "uncontained",
                    "recommended_action": (
                        "block_until_independent_near_gap_or_repeat_copy_evidence"
                    ),
                },
                {
                    "label": "seedA",
                    "replay_record": "probe_kept",
                    "candidate_id": "candidate2",
                    "transcript": "tx2",
                    "artifact_class": "no_record_artifact",
                    "recommended_action": "eligible_for_broader_probe_gate",
                },
            ],
        )

        self.assertEqual([header for header, _ in kept], ["base_record", "probe_kept"])
        self.assertEqual([row["filter_status"] for row in rows], ["blocked", "kept_for_safe_probe"])

    def test_gap_closest_safe_probe_summary_counts_blocked_and_kept(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        artifacts = [
            {
                "label": "seedA",
                "replay_record": "probe_blocked",
                "artifact_class": "uncontained",
            },
            {
                "label": "seedA",
                "replay_record": "probe_kept",
                "artifact_class": "no_record_artifact",
            },
            {
                "label": "seedB",
                "replay_record": "probe_other",
                "artifact_class": "chimeric",
            },
        ]
        filters = [
            {
                "label": "seedA",
                "filter_status": "blocked",
                "recommended_action": "block_until_evidence",
            },
            {
                "label": "seedA",
                "filter_status": "kept_for_safe_probe",
                "recommended_action": "eligible_for_broader_probe_gate",
            },
            {
                "label": "seedB",
                "filter_status": "blocked",
                "recommended_action": "block_until_evidence",
            },
        ]

        seed_a = module.full_kmer_internal_interval_gap_closest_safe_probe_summary_row(
            "seedA",
            artifacts,
            filters,
            {"gate_status": "pass", "reasons": ""},
        )
        total = module.full_kmer_internal_interval_gap_closest_safe_probe_summary_row(
            "total",
            artifacts,
            filters,
            {"gate_status": "fail", "reasons": "reason1"},
        )

        self.assertEqual(seed_a["raw_applied_records"], "2")
        self.assertEqual(seed_a["artifact_records"], "1")
        self.assertEqual(seed_a["blocked_records"], "1")
        self.assertEqual(seed_a["kept_probe_records"], "1")
        self.assertEqual(seed_a["safe_gate_status"], "pass")
        self.assertEqual(total["raw_applied_records"], "3")
        self.assertEqual(total["artifact_records"], "2")
        self.assertEqual(total["blocked_records"], "2")
        self.assertEqual(total["safe_gate_reasons"], "reason1")

    def test_gap_closest_blocked_evidence_worklist_requires_independent_evidence(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        row = module.gap_closest_blocked_evidence_worklist_row(
            {
                "label": "yeast_seed1",
                "candidate_id": "candidate1",
                "transcript": "YER011W_mRNA",
                "replay_record": "probe1",
                "gap_bases": "121",
                "selected_bridge_insert_bases": "122",
                "selected_bridge_insert_gap_delta": "1",
                "selected_bridge_local_path_best_pair_span_insert_bases": "86",
                "selected_bridge_local_path_repeat_copy_conflict_class": (
                    "pair_span_prefers_different_repeat_copy"
                ),
                "selected_bridge_local_path_repeat_copy_step_delta": "1",
                "selected_bridge_local_path_repeat_copy_pair_span_support_margin": "3",
                "selected_bridge_local_path_gap_closest_pair_span_in_library_support": "18",
                "selected_bridge_exact_source_near_gap_count": "0",
                "selected_bridge_fuzzy_source_near_gap_count": "0",
                "artifact_class": "uncontained;uncontained_truth_kmer_supported",
            }
        )

        self.assertEqual(row["recommended_evidence"], "independent_near_gap_source;repeat_copy_pair_span_override")
        self.assertEqual(row["priority_score"], "191")
        self.assertEqual(row["repeat_copy_step_delta"], "1")

    def test_gap_closest_pair_span_override_audit_reports_support_deficit(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        row = module.gap_closest_pair_span_override_audit_row(
            "yeast_seed1",
            {
                "candidate_id": "candidate1",
                "transcript": "YER011W_mRNA",
                "replay_record": "probe1",
                "gap_bases": "121",
                "selected_bridge_pair_span_library_median": "310",
                "selected_bridge_local_path_candidate_insert_bases": "14;50;86;122;158;194",
                "selected_bridge_local_path_candidate_pair_span_in_library_supports": "0;15;21;18;5;1",
                "selected_bridge_local_path_candidate_pair_span_medians": "237;260;294;330;366;402",
            },
        )

        self.assertEqual(row["gap_closest_insert_bases"], "122")
        self.assertEqual(row["gap_closest_support"], "18")
        self.assertEqual(row["best_pair_span_insert_bases"], "86")
        self.assertEqual(row["best_pair_span_support"], "21")
        self.assertEqual(row["support_deficit_to_tie"], "3")
        self.assertEqual(row["support_deficit_to_win"], "4")
        self.assertEqual(row["override_status"], "gap_closest_support_deficit")

    def test_terminal_pair_bridge_geometry_counts_same_and_split_mates(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        geometry = module.terminal_pair_bridge_geometry(
            [
                ("TTAACGGGGGCTTACC", "GGGGAACC"),
                ("TTAACGTT", "GGCTTAGG"),
                ("GGCTTAGG", "TTAACGTT"),
            ],
            "AACG",
            "CTTA",
        )

        self.assertEqual(geometry["any"], 3)
        self.assertEqual(geometry["same_read"], 1)
        self.assertEqual(geometry["split_mate"], 2)
        self.assertEqual(geometry["left_read1_right_read2"], 1)
        self.assertEqual(geometry["left_read2_right_read1"], 1)
        self.assertEqual(geometry["same_read_insert_bases"], [4])

    def test_local_path_pair_span_summary_scores_candidate_insert_lengths(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        read_pair = ("AACCGTTA", module.reverse_complement("TTGGCCTA"))
        summary = {
            "candidate_insert_bases": [2, 4],
            "candidate_insert_sequences": ["TT", "TTTT"],
            "candidate_min_edge_supports": [3, 2],
            "candidate_length_step_gcd": "2",
        }

        module.add_local_path_pair_span_summary(
            summary,
            "AACCGTTA",
            "TTGGCCTA",
            [read_pair],
            {"reference": "AACCGTTATTTTGGCCTA"},
            gap_bases=4,
        )

        self.assertEqual(summary["pair_span_library_median"], 18)
        self.assertEqual(summary["candidate_pair_span_supports"], [1, 1])
        self.assertEqual(summary["candidate_pair_span_medians"], [18, 20])
        self.assertEqual(summary["candidate_pair_span_in_library_supports"], [1, 0])
        self.assertEqual(summary["best_pair_span_insert_bases"], 2)
        self.assertEqual(summary["best_pair_span_support"], 1)
        self.assertEqual(summary["best_pair_span_gap_delta"], -2)
        self.assertEqual(summary["best_pair_span_gap_fraction"], "0.5")
        self.assertEqual(summary["gap_closest_insert_bases"], 4)
        self.assertEqual(summary["gap_closest_gap_delta"], 0)
        self.assertEqual(summary["gap_closest_min_edge_support"], 2)
        self.assertEqual(summary["gap_closest_pair_span_support"], 1)
        self.assertEqual(summary["gap_closest_pair_span_median"], 20)
        self.assertEqual(summary["gap_closest_pair_span_in_library_support"], 0)
        self.assertEqual(
            summary["repeat_copy_conflict_class"],
            "pair_span_prefers_different_repeat_copy",
        )
        self.assertEqual(summary["repeat_copy_step_delta"], 1)
        self.assertEqual(summary["repeat_copy_pair_span_support_margin"], 1)

    def test_repeat_copy_worklist_row_recommends_independent_evidence(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        row = module.full_kmer_internal_repeat_copy_worklist_row(
            {
                "label": "yeast_seed1",
                "candidate_id": "candidate1",
                "transcript": "YER011W_mRNA",
                "gap_bases": "121",
                "selected_bridge_local_path_repeat_copy_conflict_class": (
                    "pair_span_prefers_different_repeat_copy"
                ),
                "selected_bridge_local_path_repeat_copy_step_delta": "1",
                "selected_bridge_local_path_repeat_copy_pair_span_support_margin": "3",
                "selected_bridge_exact_source_near_gap_count": "0",
                "status": "bridge_insert_shorter_than_gap",
            }
        )

        self.assertIsNotNone(row)
        assert row is not None
        self.assertEqual(
            row["recommended_action"],
            "require_independent_repeat_copy_or_non_exact_bridge",
        )
        self.assertEqual(row["priority_score"], "109")

    def test_bridge_exact_source_summary_reports_near_gap_sources(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        summary = module.bridge_exact_source_summary(
            {"record1": "AAAACCCCTTTT", "record2": "AAAAGGGGGGTTTT"},
            [("read1/1", "AAAACCTTTT")],
            "AAAA",
            "TTTT",
            gap_bases=4,
        )

        self.assertEqual(summary["source_count"], 3)
        self.assertEqual(summary["near_gap_count"], 3)
        self.assertEqual(summary["best_type"], "record")
        self.assertEqual(summary["best_name"], "record1")
        self.assertEqual(summary["best_insert_bases"], 4)
        self.assertEqual(summary["best_gap_delta"], 0)
        self.assertEqual(summary["near_gap_insert_bases"], [4, 6, 2])
        self.assertEqual(
            summary["near_gap_names"],
            ["record:record1", "record:record2", "read:read1/1"],
        )

    def test_bridge_fuzzy_source_summary_reports_near_gap_sources(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        summary = module.bridge_fuzzy_source_summary(
            {"record1": "ACGACCCCTGAA"},
            [("read1/1", "GGGGACGTCCCCCCCCCCCCTGCA")],
            "ACGT",
            "TGCA",
            gap_bases=4,
            max_flank_mismatches=1,
        )

        self.assertEqual(summary["max_flank_mismatches"], 1)
        self.assertEqual(summary["source_count"], 2)
        self.assertEqual(summary["near_gap_count"], 1)
        self.assertEqual(summary["best_type"], "record")
        self.assertEqual(summary["best_name"], "record1")
        self.assertEqual(summary["best_insert_bases"], 4)
        self.assertEqual(summary["best_gap_delta"], 0)
        self.assertEqual(summary["best_flank_mismatches"], 2)
        self.assertEqual(summary["near_gap_insert_bases"], [4])
        self.assertEqual(summary["near_gap_names"], ["record:record1"])
        self.assertEqual(summary["near_gap_flank_mismatches"], [2])

    def test_direct_terminal_partial_post_bridge_gap_bridge_plan_uses_side_rows(
        self,
    ) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        right = module.direct_terminal_partial_post_bridge_gap_bridge_plan_row(
            {
                "label": "seedA",
                "transcript": "tx1",
                "partial_missing_side": "right",
                "best_kmer_record": "MinTx_cp30",
                "interval_coverage": "0.86",
                "largest_gap_bases": "141",
                "next_stage_action": "bridge_right_residual_gap",
            }
        )
        mixed = {
            "label": "seedA",
            "transcript": "tx2",
            "partial_missing_side": "mixed",
            "best_kmer_record": "MinTx_cp31",
            "interval_coverage": "0.87",
            "largest_gap_bases": "120",
            "next_stage_action": "bridge_mixed_residual_gap",
        }

        self.assertEqual(right["candidate_id"], "direct_post_bridge_gap_bridge_tx1")
        self.assertEqual(right["source_record"], "MinTx_cp30")
        self.assertEqual(right["terminal_side"], "right")
        self.assertEqual(right["partial_completion_action"], "extend_right")
        self.assertEqual(right["bridge_source"], "bridge_right_residual_gap")
        self.assertNotIn(mixed["partial_missing_side"], {"left", "right"})

    def test_post_bridge_gap_bridge_plan_rejects_terminal_kmer_extend_sources(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            outdir = root / "out"
            outdir.mkdir()
            case = module.Case("seedA", Path("component.fa"), Path("reads"), Path("truth.fa"))
            module.case_paths(outdir, case)["dir"].mkdir(parents=True)
            (outdir / "direct_terminal_partial_post_bridge_near_full_worklist.tsv").write_text(
                "label\ttranscript\tpartial_missing_side\tbest_kmer_record\t"
                "interval_coverage\tlargest_gap_bases\tnext_stage_action\n"
                "seedA\ttx1\tleft\tMinTx_cp1|terminal_kmer_extend|k=17\t"
                "0.88\t132\tbridge_left_residual_gap\n"
                "seedA\ttx2\tright\tMinTx_cp2\t0.86\t141\t"
                "bridge_right_residual_gap\n"
            )
            args = argparse.Namespace(
                direct_terminal_partial_post_bridge_gap_bridge_allow_terminal_kmer_extend_sources=False
            )

            module.write_direct_terminal_partial_post_bridge_gap_bridge_plans(
                [case],
                outdir,
                args,
            )

            paths = module.case_paths(outdir, case)
            with paths["direct_terminal_partial_post_bridge_gap_bridge_plan"].open() as handle:
                plan_rows = list(csv.DictReader(handle, delimiter="\t"))
            with paths["direct_terminal_partial_post_bridge_gap_bridge_reject"].open() as handle:
                reject_rows = list(csv.DictReader(handle, delimiter="\t"))

            self.assertEqual([row["transcripts"] for row in plan_rows], ["tx2"])
            self.assertEqual([row["transcripts"] for row in reject_rows], ["tx1"])
            self.assertEqual(
                reject_rows[0]["reject_reason"],
                "terminal_kmer_extend_source_disallowed",
            )

    def test_read_overhang_as_assembly_gate_accepts_safe_gain(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        args = read_overhang_gate_args()
        row = module.candidate_residual_read_overhang_as_assembly_gate_row(
            "seedA",
            {
                "full_interval_or_truth_contained_recall": "0.54",
                "partial_or_full_transcript_recall": "0.92",
                "mean_transcript_coverage": "0.765",
                "uncontained_contigs": "15",
                "path_chimeric_rate": "0.081967",
                "assembly_records": "183",
            },
            {
                "full_interval_or_truth_contained_recall": "0.56",
                "partial_or_full_transcript_recall": "0.92",
                "mean_transcript_coverage": "0.766",
                "uncontained_contigs": "15",
                "path_chimeric_rate": "0.08152",
                "assembly_records": "184",
            },
            args,
        )

        self.assertEqual(row["gate_status"], "pass")
        self.assertEqual(row["reasons"], "")
        self.assertEqual(row["full_plus_delta"], "0.02")
        self.assertEqual(row["uncontained_delta"], "0")
        self.assertEqual(row["records_delta"], "1")

    def test_read_overhang_as_assembly_gate_rejects_uncontained_increase(self) -> None:
        sys.path.insert(0, str(Path(__file__).parent))
        import run_near_full_terminal_walk_replay as module

        args = read_overhang_gate_args()
        row = module.candidate_residual_read_overhang_as_assembly_gate_row(
            "seedA",
            {
                "full_interval_or_truth_contained_recall": "0.54",
                "partial_or_full_transcript_recall": "0.92",
                "mean_transcript_coverage": "0.765",
                "uncontained_contigs": "15",
                "path_chimeric_rate": "0.081967",
                "assembly_records": "183",
            },
            {
                "full_interval_or_truth_contained_recall": "0.56",
                "partial_or_full_transcript_recall": "0.92",
                "mean_transcript_coverage": "0.766",
                "uncontained_contigs": "17",
                "path_chimeric_rate": "0.08152",
                "assembly_records": "184",
            },
            args,
        )

        self.assertEqual(row["gate_status"], "fail")
        self.assertIn("uncontained_increase_above_max", row["reasons"])

    def test_candidate_reject_ids_default_to_no_measured_effect(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidate_delta = root / "candidate_delta.tsv"
            candidate_delta.write_text(
                "label\tcandidate_id\teffect_class\n"
                "seedA\twalk1\tno_measured_effect\n"
                "seedA\twalk2\tcoverage_gain\n"
                "seedB\twalk3\tno_measured_effect\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            reject_ids = module.candidate_reject_ids_by_label(candidate_delta, [])
            self.assertEqual(reject_ids, {"seedA": {"walk1"}, "seedB": {"walk3"}})

    def test_filter_selected_candidates_preserves_header(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "walk_selected.tsv"
            destination = root / "walk_selected.filtered.tsv"
            source.write_text(
                "candidate_id\tstatus\ttranscripts\n"
                "walk1\twalk_candidate\ttx1\n"
                "walk2\twalk_candidate\ttx2\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            summary = module.filter_selected_candidates(
                "seedA", source, destination, {"walk1"}
            )

            with destination.open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(summary["label"], "seedA")
            self.assertEqual(summary["input_rows"], "2")
            self.assertEqual(summary["output_rows"], "1")
            self.assertEqual(summary["rejected_rows"], "1")
            self.assertEqual(
                rows,
                [
                    {
                        "candidate_id": "walk2",
                        "status": "walk_candidate",
                        "transcripts": "tx2",
                    }
                ],
            )


def write_eval(path: Path, *, full: str, coverage: str) -> None:
    values = {
        "full_interval_or_truth_contained_recall": full,
        "partial_or_full_transcript_recall": "0.9",
        "mean_transcript_coverage": coverage,
        "assembly_records": "12",
        "uncontained_contigs": "1",
        "path_chimeric_rate": "0.02",
    }
    with path.open("w") as handle:
        handle.write("metric\tvalue\n")
        for metric, value in values.items():
            handle.write(f"{metric}\t{value}\n")


def read_overhang_gate_args() -> argparse.Namespace:
    return argparse.Namespace(
        candidate_residual_read_overhang_as_assembly_min_full_plus_delta=0.0,
        candidate_residual_read_overhang_as_assembly_min_partial_or_full_delta=0.0,
        candidate_residual_read_overhang_as_assembly_min_mean_coverage_delta=0.0,
        candidate_residual_read_overhang_as_assembly_max_uncontained_increase=0.0,
        candidate_residual_read_overhang_as_assembly_max_chimeric_rate_increase=0.0,
    )


def write_per_transcript(
    path: Path,
    *,
    status: str,
    coverage: str,
    covered: str,
    gap: str,
) -> None:
    fields = [
        "transcript",
        "gene_id",
        "status",
        "interval_coverage",
        "covered_bases",
        "largest_gap_bases",
        "hits",
    ]
    values = {
        "transcript": "tx1",
        "gene_id": "gene1",
        "status": status,
        "interval_coverage": coverage,
        "covered_bases": covered,
        "largest_gap_bases": gap,
        "hits": "contig1:1-10:+",
    }
    path.write_text(
        "\t".join(fields) + "\n" + "\t".join(values[field] for field in fields) + "\n"
    )


def write_applied_selected(
    path: Path,
    *,
    candidate_id: str,
    transcript: str,
    stop_reason: str,
) -> None:
    fields = [
        "candidate_id",
        "transcripts",
        "terminal_record",
        "output_record_name",
        "terminal_side",
        "extension_bases",
        "gap_bases",
        "gap_remaining_bases",
        "read_support",
        "support_margin",
        "branch_points",
        "branch_min_count_ratio",
        "branch_max_second_count",
        "walk_stop_reason",
    ]
    values = {
        "candidate_id": candidate_id,
        "transcripts": transcript,
        "terminal_record": "source1",
        "output_record_name": "extended1",
        "terminal_side": "right",
        "extension_bases": "15",
        "gap_bases": "25",
        "gap_remaining_bases": "10",
        "read_support": "3",
        "support_margin": "2",
        "branch_points": "1",
        "branch_min_count_ratio": "5",
        "branch_max_second_count": "1",
        "walk_stop_reason": stop_reason,
    }
    path.write_text(
        "\t".join(fields) + "\n" + "\t".join(values[field] for field in fields) + "\n"
    )


def write_fastq(path: Path, sequences: list[str]) -> None:
    with path.open("w") as handle:
        for idx, sequence in enumerate(sequences, start=1):
            handle.write(f"@read{idx}\n{sequence}\n+\n{'I' * len(sequence)}\n")


if __name__ == "__main__":
    unittest.main()
