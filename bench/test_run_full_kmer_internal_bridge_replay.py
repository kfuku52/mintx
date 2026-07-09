"""Tests for run_full_kmer_internal_bridge_replay.py."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import bench.run_full_kmer_internal_bridge_replay as runner


class RunFullKmerInternalBridgeReplayTest(unittest.TestCase):
    def test_parser_defaults_keep_safe_diagnostic_profile(self) -> None:
        args = runner.build_parser().parse_args(
            [
                "--assembly",
                "asm.fa",
                "--per-transcript",
                "per.tsv",
                "--left",
                "left.fq",
                "--right",
                "right.fq",
                "--outdir",
                "out",
            ]
        )

        self.assertEqual(args.label, "replay")
        self.assertEqual(args.tool, "mintx")
        self.assertEqual(args.min_gap_bases, 20)
        self.assertEqual(args.min_interval_coverage, 0.60)
        self.assertEqual(args.min_kmer_coverage, 0.90)
        self.assertEqual(args.target_partial_action, ["stitch_or_bridge_internal"])
        self.assertTrue(args.target_full_kmer_only)
        self.assertEqual(args.pair_min_anchor, 8)
        self.assertEqual(args.pair_max_windows_per_target, 5)
        self.assertEqual(args.walk_k, 21)
        self.assertEqual(args.max_states, 200000)
        self.assertEqual(args.materialize_output_name_mode, "legacy")
        self.assertFalse(args.guard_deltas)
        self.assertTrue(args.guard_all_transcripts)
        self.assertTrue(args.guard_fail_on_fail)
        self.assertEqual(args.guard_min_interval_improved_rows, 1)
        self.assertEqual(args.guard_min_full_gain_rows, 0)
        self.assertFalse(args.guard_assembly_deltas)
        self.assertEqual(args.guard_max_chimeric_rate_increase, 0.0)
        self.assertEqual(args.guard_max_uncontained_increase, 0)
        self.assertEqual(args.guard_min_full_contained_increase, 0.0)

    def test_commands_wire_full_kmer_pairwalk_and_materialization_guards(self) -> None:
        args = runner.build_parser().parse_args(
            [
                "--assembly",
                "asm.fa",
                "--per-transcript",
                "per.tsv",
                "--left",
                "left.fq",
                "--right",
                "right.fq",
                "--outdir",
                "out",
                "--label",
                "seed7",
            ]
        )

        _, target_cmd = runner.summarize_targets_command(args, Path("targets.tsv"), Path("targets.summary.tsv"))
        self.assertIn("--full-kmer-only", target_cmd)
        self.assertIn("--partial-only", target_cmd)
        self.assertIn("seed7=per.tsv", target_cmd)
        self.assertIn("stitch_or_bridge_internal", target_cmd)

        _, pair_cmd = runner.pair_windows_command(
            args,
            Path("targets.tsv"),
            Path("pair_windows.tsv"),
            Path("pair_windows.summary.tsv"),
        )
        self.assertIn("--max-windows-per-target", pair_cmd)
        self.assertIn("5", pair_cmd)
        self.assertIn("--min-pair-support", pair_cmd)

        _, local_cmd = runner.local_walk_command(
            args,
            Path("pair_windows.tsv"),
            Path("local_walks.tsv"),
            Path("local_walks.summary.tsv"),
            Path("selected.tsv"),
        )
        self.assertIn("--allow-read-kmer-safe", local_cmd)
        self.assertIn("--no-require-safe", local_cmd)
        self.assertIn("--max-bridge-novel-read-kmers", local_cmd)
        self.assertIn("--max-junction-novel-read-kmers", local_cmd)

        _, materialize_cmd = runner.materialize_command(
            args,
            Path("selected.tsv"),
            Path("replay.fa"),
            Path("applied.tsv"),
            Path("applied.summary.tsv"),
        )
        self.assertIn("--max-junction-novel-read-kmers", materialize_cmd)
        self.assertIn("--min-junction-read-kmer-support-fraction", materialize_cmd)
        self.assertIn("--output-name-mode", materialize_cmd)
        self.assertIn("legacy", materialize_cmd)

        args.guard_deltas = True
        _, guard_cmd = runner.guard_delta_command(
            args,
            Path("targets.tsv"),
            Path("applied.tsv"),
            Path("delta.tsv"),
            Path("delta.summary.tsv"),
        )
        self.assertIn("guard_partial_internal_bridge_deltas.py", " ".join(guard_cmd))
        self.assertIn("--all-transcripts", guard_cmd)
        self.assertIn("--max-interval-worsened-rows", guard_cmd)
        self.assertIn("--min-interval-improved-rows", guard_cmd)
        self.assertIn("--fail-on-guard-fail", guard_cmd)
        self.assertIn("1", guard_cmd)
        self.assertIn("--min-full-gain-rows", guard_cmd)

        args.guard_assembly_deltas = True
        _, baseline_eval_cmd = runner.evaluate_command(
            args,
            Path("asm.fa"),
            Path("baseline.eval.tsv"),
            "baseline",
        )
        self.assertIn("evaluate_sim.py", " ".join(baseline_eval_cmd))
        self.assertTrue(any(value.endswith("baseline.per_transcript.tsv") for value in baseline_eval_cmd))

        _, assembly_guard_cmd = runner.guard_assembly_delta_command(
            args,
            Path("baseline.eval.tsv"),
            Path("replay.eval.tsv"),
            Path("assembly_delta.summary.tsv"),
        )
        self.assertIn("guard_replay_assembly_deltas.py", " ".join(assembly_guard_cmd))
        self.assertIn("--max-chimeric-rate-increase", assembly_guard_cmd)
        self.assertIn("--max-uncontained-increase", assembly_guard_cmd)
        self.assertIn("--min-full-contained-increase", assembly_guard_cmd)
        self.assertIn("--fail-on-guard-fail", assembly_guard_cmd)

    def test_target_command_can_disable_full_kmer_filter(self) -> None:
        args = runner.build_parser().parse_args(
            [
                "--assembly",
                "asm.fa",
                "--per-transcript",
                "per.tsv",
                "--left",
                "left.fq",
                "--right",
                "right.fq",
                "--outdir",
                "out",
                "--no-target-full-kmer-only",
                "--target-partial-action",
                "extend_mixed_then_stitch",
            ]
        )

        _, target_cmd = runner.summarize_targets_command(
            args,
            Path("targets.tsv"),
            Path("targets.summary.tsv"),
        )

        self.assertNotIn("--full-kmer-only", target_cmd)
        self.assertIn("extend_mixed_then_stitch", target_cmd)

    def test_prefix_metrics_accepts_metric_value_and_row_tsv(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            metric_path = Path(tmpdir) / "metric.tsv"
            metric_path.write_text("metric\tvalue\nrows\t2\nselected\t1\n")
            row_path = Path(tmpdir) / "row.tsv"
            row_path.write_text("tool\tfull\nmintx\t0.083\n")

            self.assertEqual(
                runner.prefix_metrics("m_", metric_path),
                {"m_rows": "2", "m_selected": "1"},
            )
            self.assertEqual(
                runner.prefix_metrics("r_", row_path),
                {"r_tool": "mintx", "r_full": "0.083"},
            )


if __name__ == "__main__":
    unittest.main()
