#!/usr/bin/env python3
"""Tests for run_stitched_pack_panel.py."""

from __future__ import annotations

import argparse
import csv
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from bench import run_stitched_pack_panel as panel


class RunStitchedPackPanelTest(unittest.TestCase):
    def test_parse_positive_ints(self) -> None:
        self.assertEqual(panel.parse_positive_ints("1,2,5", "--overlap-edges"), [1, 2, 5])
        with self.assertRaises(SystemExit):
            panel.parse_positive_ints("0", "--overlap-edges")
        with self.assertRaises(SystemExit):
            panel.parse_positive_ints("", "--overlap-edges")

    def test_run_materialize_builds_overlap_specific_manifest_row(self) -> None:
        args = argparse.Namespace(
            outdir=Path("/tmp/out"),
            k=25,
            min_anchor_kmers=3,
            min_pack_records=3,
            max_pack_records=4,
            max_packs_per_group=3,
            min_linked_pair_fraction=0.5,
            min_total_pair_link_reads=1,
            max_selected_jaccard=0.8,
            max_selected_union_records=5,
            min_selected_pack_stitch_links=1,
            spacer_bases=100,
            materializer_backend="python",
            mintx_bin=Path("target/release/mintx"),
            measure_materializer_resources=False,
            materializer_warmup_runs=0,
            materializer_resource_repeats=1,
        )
        row = {
            "dataset": "seed 1",
            "label": "candidate",
            "assembly": "assembly.fa",
            "left": "left.fq",
            "right": "right.fq",
            "truth": "truth.fa",
            "summary": "summary.tsv",
        }
        with mock.patch.object(panel.subprocess, "run") as run:
            out = panel.run_materialize(row, 2, args)

        self.assertEqual(out["dataset"], "seed 1")
        self.assertEqual(out["tool"], "candidate_overlap2")
        self.assertEqual(out["truth"], "truth.fa")
        self.assertEqual(out["summary"], "summary.tsv")
        self.assertTrue(out["assembly"].endswith("seed_1_candidate_overlap2.fa"))
        command = run.call_args.args[0]
        self.assertEqual(command[command.index("--stitch-preset") + 1], "manual")
        self.assertIn("--min-selected-pack-stitch-overlap-edges", command)
        self.assertIn("2", command)

    def test_run_materialize_uses_rust_backend(self) -> None:
        args = argparse.Namespace(
            outdir=Path("/tmp/out"),
            k=25,
            min_anchor_kmers=3,
            min_pack_records=3,
            max_pack_records=4,
            max_packs_per_group=3,
            min_linked_pair_fraction=0.5,
            min_total_pair_link_reads=1,
            max_selected_jaccard=0.8,
            max_selected_union_records=5,
            min_selected_pack_stitch_links=1,
            spacer_bases=100,
            materializer_backend="rust",
            mintx_bin=Path("target/release/mintx"),
            measure_materializer_resources=False,
            materializer_warmup_runs=0,
            materializer_resource_repeats=1,
        )
        row = {
            "dataset": "seed1",
            "label": "rust",
            "assembly": "assembly.fa",
            "left": "left.fq",
            "right": "right.fq",
            "truth": "truth.fa",
            "summary": "summary.tsv",
        }
        with mock.patch.object(panel.subprocess, "run") as run:
            panel.run_materialize(row, 2, args)

        self.assertEqual(
            run.call_args.args[0][:2],
            ["target/release/mintx", "stitch"],
        )

    def test_run_materialize_enables_exact_overlap_paths(self) -> None:
        args = argparse.Namespace(
            outdir=Path("/tmp/out"),
            k=25,
            min_anchor_kmers=3,
            min_pack_records=3,
            max_pack_records=4,
            max_packs_per_group=3,
            min_linked_pair_fraction=0.5,
            min_total_pair_link_reads=1,
            max_selected_jaccard=0.8,
            max_selected_union_records=5,
            min_selected_pack_stitch_links=1,
            spacer_bases=100,
            emit_exact_overlap_paths=True,
            exact_path_min_overlap_bases=0,
            min_exact_path_records=2,
            max_exact_paths_per_group=6,
            materializer_backend="rust",
            mintx_bin=Path("target/release/mintx"),
            measure_materializer_resources=False,
            materializer_warmup_runs=0,
            materializer_resource_repeats=1,
        )
        row = {
            "dataset": "seed1",
            "label": "rust",
            "assembly": "assembly.fa",
            "left": "left.fq",
            "right": "right.fq",
            "truth": "truth.fa",
            "summary": "summary.tsv",
        }
        with mock.patch.object(panel.subprocess, "run") as run:
            output = panel.run_materialize(row, 2, args)

        command = run.call_args.args[0]
        self.assertEqual(output["tool"], "rust_overlap2_exactpaths6")
        self.assertIn("--emit-exact-overlap-paths", command)
        self.assertEqual(command[command.index("--max-exact-paths-per-group") + 1], "6")

    def test_run_materialize_enables_read_thread_paths(self) -> None:
        args = argparse.Namespace(
            outdir=Path("/tmp/out"),
            k=25,
            min_anchor_kmers=3,
            min_pack_records=3,
            max_pack_records=4,
            max_packs_per_group=3,
            min_linked_pair_fraction=0.5,
            min_total_pair_link_reads=1,
            max_selected_jaccard=0.8,
            max_selected_union_records=5,
            min_selected_pack_stitch_links=1,
            spacer_bases=100,
            emit_exact_overlap_paths=False,
            emit_read_thread_paths=True,
            read_thread_anchor_bases=25,
            read_thread_min_support=2,
            read_thread_max_connector_bases=100,
            max_read_thread_paths_per_group=3,
            extend_materialized_path_terminals=True,
            terminal_extension_max_bases=8,
            terminal_extension_min_support=2,
            residual_select_materialized_paths=True,
            max_materialized_paths_per_group=3,
            materialized_paths_only=True,
            materializer_backend="rust",
            mintx_bin=Path("target/release/mintx"),
            measure_materializer_resources=False,
            materializer_warmup_runs=0,
            materializer_resource_repeats=1,
        )
        row = {
            "dataset": "seed1",
            "label": "rust",
            "assembly": "assembly.fa",
            "left": "left.fq",
            "right": "right.fq",
            "truth": "truth.fa",
            "summary": "summary.tsv",
        }
        with mock.patch.object(panel.subprocess, "run") as run:
            output = panel.run_materialize(row, 2, args)

        command = run.call_args.args[0]
        self.assertEqual(
            output["tool"],
            "rust_overlap2_threads3_term8s2_residual3_only",
        )
        self.assertIn("--emit-read-thread-paths", command)
        self.assertEqual(command[command.index("--read-thread-min-support") + 1], "2")
        self.assertIn("--extend-materialized-path-terminals", command)
        self.assertEqual(command[command.index("--terminal-extension-max-bases") + 1], "8")
        self.assertIn("--residual-select-materialized-paths", command)
        self.assertIn("--materialized-paths-only", command)

    def test_parse_peak_rss_bytes_supports_macos_and_gnu_time(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "time.log"
            log.write_text("  12345678  maximum resident set size\n")
            self.assertEqual(panel.parse_peak_rss_bytes(log), 12345678)
            log.write_text("Maximum resident set size (kbytes): 4321\n")
            self.assertEqual(panel.parse_peak_rss_bytes(log), 4321 * 1024)

    def test_aggregate_run_results_uses_median_time_and_max_rss(self) -> None:
        results = [
            panel.RunResult(0.9, 0, 10, Path("slow.log")),
            panel.RunResult(0.1, 0, 20, Path("fast.log")),
            panel.RunResult(0.2, 0, 15, Path("median.log")),
        ]
        result = panel.aggregate_run_results(results)
        self.assertEqual(result.seconds, 0.2)
        self.assertEqual(result.peak_rss_bytes, 20)
        self.assertEqual(result.log, Path("median.log"))

    def test_pipeline_resource_summary_combines_sequential_stage_peak(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source_assembly = root / "source.fa"
            source_assembly.write_text(">a\nACGT\n")
            source_summary = root / "source.tsv"
            with source_summary.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    delimiter="\t",
                    fieldnames=["tool", "status", "assembly", "seconds", "peak_rss_bytes"],
                )
                writer.writeheader()
                writer.writerow(
                    {
                        "tool": "mintx",
                        "status": "ok",
                        "assembly": str(source_assembly),
                        "seconds": "1.25",
                        "peak_rss_bytes": "100",
                    }
                )
            result = panel.RunResult(
                seconds=0.5,
                returncode=0,
                peak_rss_bytes=250,
                log=root / "stage.log",
            )
            out = root / "combined.tsv"
            panel.write_pipeline_resource_summary(
                row={"summary": str(source_summary), "assembly": str(source_assembly)},
                tool="mintx_stitch",
                assembly=root / "stitched.fa",
                result=result,
                out=out,
            )
            with out.open(newline="") as handle:
                combined = next(csv.DictReader(handle, delimiter="\t"))

        self.assertEqual(combined["tool"], "mintx_stitch")
        self.assertEqual(combined["seconds"], "1.75")
        self.assertEqual(combined["peak_rss_bytes"], "250")
        self.assertEqual(combined["base_peak_rss_bytes"], "100")
        self.assertEqual(combined["stitch_peak_rss_bytes"], "250")


if __name__ == "__main__":
    unittest.main()
