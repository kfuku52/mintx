#!/usr/bin/env python3
"""Tests for run_mintx_readext.py helpers."""

from __future__ import annotations

import argparse
import importlib.util
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("run_mintx_readext.py")
SPEC = importlib.util.spec_from_file_location("run_mintx_readext", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class RunMintxReadextTests(unittest.TestCase):
    def test_parser_defaults_are_primary_guarded_readext(self) -> None:
        parser = MODULE.build_parser()
        args = parser.parse_args(["--left", "reads_1.fq", "--outdir", "out"])

        self.assertEqual(args.readext_input, "primary")
        self.assertEqual(args.readext_direction, "both")
        self.assertEqual(args.readext_max_add_per_side, 120)
        self.assertEqual(args.readext_suffix_max_add_per_side, 120)
        self.assertEqual(args.readext_min_total_added_bases, 20)
        self.assertEqual(args.primary_output_mode, "component-paths")

    def test_extension_command_forwards_orientation_and_guards(self) -> None:
        args = argparse.Namespace(
            left="reads_1.fq",
            right="reads_2.fq",
            revcomp_left=False,
            revcomp_right=True,
            readext_k=25,
            readext_min_anchor=35,
            readext_max_overlap=140,
            readext_min_support=1,
            readext_suffix_min_support=2,
            readext_min_raw_kmer_count=2,
            readext_min_novel_kmer_fraction=0.12,
            readext_max_iters=20,
            readext_max_add_per_side=1000,
            readext_min_total_added_bases=20,
            readext_suffix_max_add_per_side=16,
            readext_direction="prefix",
        )

        cmd = MODULE.build_extension_command(
            args,
            Path("raw.fa"),
            Path("extended.fa"),
            Path("extension.report.tsv"),
            Path("extension.records.tsv"),
        )

        self.assertIn("--revcomp-right", cmd)
        self.assertEqual(cmd[cmd.index("--right") + 1], "reads_2.fq")
        self.assertEqual(cmd[cmd.index("--record-report") + 1], "extension.records.tsv")
        self.assertEqual(cmd[cmd.index("--min-raw-kmer-count") + 1], "2")
        self.assertEqual(cmd[cmd.index("--suffix-min-support") + 1], "2")
        self.assertEqual(cmd[cmd.index("--min-novel-kmer-fraction") + 1], "0.12")
        self.assertEqual(cmd[cmd.index("--min-total-added-bases") + 1], "20")
        self.assertEqual(cmd[cmd.index("--suffix-max-add-per-side") + 1], "16")
        self.assertEqual(cmd[cmd.index("--direction") + 1], "prefix")

    def test_mintx_command_uses_component_output(self) -> None:
        args = argparse.Namespace(
            mintx_bin="mintx",
            left="reads_1.fq",
            right="reads_2.fq",
            k=25,
            min_count=4,
            min_len=200,
            counter="memory",
            minimizer_len=12,
            buckets=256,
            max_bucket_kmers=1_000_000,
            split_buckets=16,
            max_split_depth=8,
            bucket_overflow="chunk",
            merge_fan_in=64,
            component_preset="degraded-recall",
            component_prune_source_sink_rescue=False,
            primary_output_mode="component-paths",
            revcomp_left=False,
            revcomp_right=True,
        )

        cmd = MODULE.build_mintx_command(
            args,
            Path("out"),
            Path("raw_component.fa"),
            Path("raw.report.tsv"),
        )

        self.assertIn("--component-paths", cmd)
        self.assertEqual(cmd[cmd.index("--primary-output-mode") + 1], "component-paths")
        self.assertEqual(cmd[cmd.index("--component-preset") + 1], "degraded-recall")
        self.assertNotIn("--component-prune-source-sink-rescue", cmd)
        self.assertIn("--revcomp-right", cmd)

    def test_mintx_command_forwards_source_sink_rescue_prune_probe(self) -> None:
        args = argparse.Namespace(
            mintx_bin="mintx",
            left="reads_1.fq",
            right=None,
            k=25,
            min_count=4,
            min_len=200,
            counter="memory",
            minimizer_len=12,
            buckets=256,
            max_bucket_kmers=1_000_000,
            split_buckets=16,
            max_split_depth=8,
            bucket_overflow="chunk",
            merge_fan_in=64,
            component_preset="degraded-recall-full-chase-noisy",
            component_prune_source_sink_rescue=True,
            primary_output_mode="component-paths",
            revcomp_left=False,
            revcomp_right=False,
        )

        cmd = MODULE.build_mintx_command(
            args,
            Path("out"),
            Path("raw_component.fa"),
            Path("raw.report.tsv"),
        )

        self.assertIn("--component-prune-source-sink-rescue", cmd)


if __name__ == "__main__":
    unittest.main()
