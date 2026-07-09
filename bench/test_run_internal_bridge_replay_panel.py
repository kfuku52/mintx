"""Tests for run_internal_bridge_replay_panel.py."""

from __future__ import annotations

import unittest
from pathlib import Path

import bench.run_internal_bridge_replay_panel as panel


class RunInternalBridgeReplayPanelTest(unittest.TestCase):
    def make_args(self):
        return panel.build_parser().parse_args(
            [
                "--manifest",
                "manifest.tsv",
                "--outdir",
                "panel",
                "--cycle",
                "786",
            ]
        )

    def test_replay_command_uses_manifest_paths_and_guard_overrides(self) -> None:
        args = self.make_args()
        row = {
            "label": "seed7",
            "assembly": "asm.fa",
            "per_transcript": "per.tsv",
            "left": "left.fq",
            "right": "right.fq",
            "truth": "truth.fa",
            "guard_min_interval_improved_rows": "0",
            "guard_min_full_gain_rows": "1",
            "target_partial_action": "extend_left;extend_right",
            "target_full_kmer_only": "false",
        }
        args.guard_assembly_deltas = True

        cmd = panel.replay_command(args, row, Path("panel/seed7"))

        self.assertIn("run_full_kmer_internal_bridge_replay.py", " ".join(cmd))
        self.assertIn("--guard-deltas", cmd)
        self.assertIn("--guard-all-transcripts", cmd)
        self.assertIn("--materialize-output-name-mode", cmd)
        self.assertIn("endpoint-gene-majority", cmd)
        self.assertIn("--guard-min-interval-improved-rows", cmd)
        self.assertEqual(cmd[cmd.index("--guard-min-interval-improved-rows") + 1], "0")
        self.assertIn("--guard-assembly-deltas", cmd)
        self.assertIn("--guard-min-full-gain-rows", cmd)
        self.assertEqual(cmd[cmd.index("--guard-min-full-gain-rows") + 1], "1")
        self.assertIn("--target-partial-action", cmd)
        self.assertIn("extend_left", cmd)
        self.assertIn("extend_right", cmd)
        self.assertIn("--no-target-full-kmer-only", cmd)
        self.assertIn("asm.fa", cmd)
        self.assertIn("per.tsv", cmd)

    def test_panel_and_aggregate_rows_lift_guard_and_quality_metrics(self) -> None:
        args = self.make_args()
        row = panel.panel_row(
            args,
            "seed7",
            0,
            Path("out/seed7"),
            {
                "target_target_rows": "2",
                "applied_applied_rows": "1",
                "guard_guard_status": "pass",
                "eval_full_transcript_recall": "0.0833333",
                "eval_full_interval_or_truth_contained_recall": "0.0833333",
                "eval_path_chimeric_rate": "0",
                "eval_uncontained_contigs": "0",
                "gene_called_truth_transcript_recall": "0.75",
                "gene_same_truth_gene_pair_recall": "0.771",
                "guard_interval_improved_rows": "1",
                "guard_interval_worsened_rows": "0",
                "guard_kmer_improved_rows": "3",
                "guard_kmer_worsened_rows": "0",
                "guard_full_gain_rows": "1",
                "guard_full_loss_rows": "0",
                "assembly_guard_guard_status": "pass",
            },
        )

        self.assertEqual(row["status"], "pass")
        self.assertEqual(row["quality_status"], "pass")
        self.assertEqual(row["targets"], "2")
        self.assertEqual(row["same_gene_pair_recall"], "0.771")

        aggregate = panel.aggregate_row(786, [row])
        self.assertEqual(aggregate["cycle"], "Cycle786")
        self.assertEqual(aggregate["passed_runs"], "1")
        self.assertEqual(aggregate["total_targets"], "2")
        self.assertEqual(aggregate["total_full_gain"], "1")
        self.assertEqual(aggregate["mean_same_gene_pair_recall"], "0.771")

    def test_quality_gate_fails_uncontained_or_chimeric_runs(self) -> None:
        args = self.make_args()

        row = panel.panel_row(
            args,
            "seed11",
            0,
            Path("out/seed11"),
            {
                "guard_guard_status": "pass",
                "assembly_guard_guard_status": "fail",
                "eval_path_chimeric_rate": "0.01",
                "eval_uncontained_contigs": "1",
            },
        )

        self.assertEqual(row["quality_status"], "fail")
        self.assertEqual(row["status"], "fail")


if __name__ == "__main__":
    unittest.main()
