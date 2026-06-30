#!/usr/bin/env python3
"""Tests for probe_component_terminal_trim.py helpers."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace


SCRIPT = Path(__file__).with_name("probe_component_terminal_trim.py")


def load_module():
    spec = importlib.util.spec_from_file_location("probe_component_terminal_trim", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class ProbeComponentTerminalTrimTest(unittest.TestCase):
    def test_trim_variants_adds_baseline_and_grid(self) -> None:
        module = load_module()

        variants = module.trim_variants(
            [64],
            [2],
            [0, 1],
            [8],
            include_baseline=True,
            include_presets=["degraded-clean"],
        )

        self.assertEqual([variant.label for variant in variants], [
            "baseline",
            "preset_degraded-clean",
            "trim_s64_r2_c0_b8",
            "trim_s64_r2_c1_b8",
        ])
        self.assertEqual(variants[1].terminal_trim_preset, "degraded-clean")
        self.assertEqual(variants[1].max_bases, 16)

    def test_build_compare_cmd_passes_terminal_trim_options(self) -> None:
        module = load_module()
        args = SimpleNamespace(
            left="left.fq",
            right="right.fq",
            truth="truth.fa",
            outdir="out",
            mintx_bin="target/release/mintx",
            eval_k=31,
            threads=2,
            read_remap=True,
            per_transcript_details=True,
            revcomp_left=False,
            revcomp_right=True,
            k=31,
            min_count=6,
            min_len=200,
            counter="bucket",
            minimizer_len=12,
            buckets=128,
            max_bucket_kmers=1000,
            split_buckets=8,
            max_split_depth=4,
            bucket_overflow="chunk",
            merge_fan_in=32,
            component_preset="large-degraded",
            extra_compare_args="--repeats 2",
        )
        variant = module.TrimVariant("trim_s64_r2_c1_b16", True, 64, 2, 1, 16)

        cmd = module.build_compare_cmd(args, variant, Path("run"))

        self.assertIn("--mintx-component-paths", cmd)
        self.assertIn("--mintx-revcomp-right", cmd)
        self.assertIn("--read-remap", cmd)
        self.assertIn("--per-transcript-details", cmd)
        self.assertEqual(cmd[cmd.index("--tools") + 1], "mintx")
        self.assertEqual(cmd[cmd.index("--k") + 1], "31")
        self.assertEqual(cmd[cmd.index("--min-count") + 1], "6")
        self.assertIn("--mintx-component-terminal-trim-weak-kmers", cmd)
        self.assertEqual(
            cmd[cmd.index("--mintx-component-terminal-trim-count-slack") + 1],
            "1",
        )
        self.assertEqual(cmd[-2:], ["--repeats", "2"])

    def test_build_compare_cmd_passes_named_preset(self) -> None:
        module = load_module()
        args = SimpleNamespace(
            left="left.fq",
            right=None,
            truth=None,
            outdir="out",
            mintx_bin="target/release/mintx",
            eval_k=None,
            threads=1,
            read_remap=False,
            per_transcript_details=False,
            revcomp_left=False,
            revcomp_right=False,
            k=31,
            min_count=6,
            min_len=200,
            counter="memory",
            minimizer_len=12,
            buckets=256,
            max_bucket_kmers=1_000_000,
            split_buckets=16,
            max_split_depth=8,
            bucket_overflow="chunk",
            merge_fan_in=64,
            component_preset="large-degraded",
            extra_compare_args="",
        )
        variant = module.TrimVariant(
            "preset_degraded-clean",
            True,
            64,
            2,
            0,
            16,
            terminal_trim_preset="degraded-clean",
        )

        cmd = module.build_compare_cmd(args, variant, Path("run"))

        self.assertEqual(
            cmd[cmd.index("--mintx-component-terminal-trim-preset") + 1],
            "degraded-clean",
        )
        self.assertNotIn("--mintx-component-terminal-trim-weak-kmers", cmd)

    def test_add_baseline_deltas_marks_pass_flags(self) -> None:
        module = load_module()
        args = SimpleNamespace(
            max_full_recall_loss=0.01,
            max_kmer_precision_loss=0.001,
            max_uncontained_increase=0,
            max_chimeric_rate_increase=0.0,
            max_seconds_ratio=1.10,
            max_rss_ratio=1.05,
        )
        rows = [
            {
                "variant": "baseline",
                "seconds": "2.0",
                "peak_rss_bytes": "100",
                "assembly_bases": "1000",
                "eval_path_full_recall": "0.90",
                "eval_kmer_precision": "1.0",
                "eval_uncontained_contigs": "0",
                "eval_path_chimeric_rate": "0",
            },
            {
                "variant": "trim_s64_r2_c0_b8",
                "seconds": "2.1",
                "peak_rss_bytes": "101",
                "assembly_bases": "950",
                "eval_path_full_recall": "0.895",
                "eval_kmer_precision": "1.0",
                "eval_uncontained_contigs": "0",
                "eval_path_chimeric_rate": "0",
            },
        ]

        module.add_baseline_deltas(rows, args)

        self.assertEqual(rows[1]["seconds_vs_baseline"], "1.05")
        self.assertEqual(rows[1]["rss_vs_baseline"], "1.01")
        self.assertEqual(rows[1]["assembly_bases_vs_baseline"], "0.95")
        self.assertEqual(rows[1]["eval_path_full_recall_delta"], "-0.005")
        self.assertEqual(rows[1]["quality_pass"], "true")
        self.assertEqual(rows[1]["resource_pass"], "true")

    def test_read_result_row_loads_mintx_summary(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = Path(tmp)
            (run_dir / "summary.tsv").write_text(
                "tool\tstatus\tseconds\tpeak_rss_bytes\t"
                "report_component_path_terminal_trimmed_paths\n"
                "mintx\tok\t1.5\t123\t2\n"
            )
            variant = module.TrimVariant("trim_s64_r2_c0_b8", True, 64, 2, 0, 8)

            row = module.read_result_row(run_dir, variant, "0", ["compare"])

        self.assertEqual(row["variant"], "trim_s64_r2_c0_b8")
        self.assertEqual(row["status"], "ok")
        self.assertEqual(row["seconds"], "1.5")
        self.assertEqual(row["report_component_path_terminal_trimmed_paths"], "2")


if __name__ == "__main__":
    unittest.main()
