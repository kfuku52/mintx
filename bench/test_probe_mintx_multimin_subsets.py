#!/usr/bin/env python3
"""Tests for probe_mintx_multimin_subsets.py helpers."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace


SCRIPT = Path(__file__).with_name("probe_mintx_multimin_subsets.py")


def load_module():
    spec = importlib.util.spec_from_file_location("probe_mintx_multimin_subsets", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class ProbeMintxMultiminSubsetsTest(unittest.TestCase):
    def test_parse_counts_sorts_and_deduplicates(self) -> None:
        module = load_module()

        self.assertEqual(module.parse_counts("6,3,4,3"), [3, 4, 6])

    def test_generate_all_subsets_respects_size_bounds(self) -> None:
        module = load_module()

        subsets = module.generate_subsets([3, 4, 5], "all", min_size=2, max_size=3)

        self.assertEqual(subsets, [(3, 4), (3, 5), (4, 5), (3, 4, 5)])

    def test_generate_adjacent_subsets_keeps_windows(self) -> None:
        module = load_module()

        subsets = module.generate_subsets([3, 4, 5, 6], "adjacent", min_size=2, max_size=3)

        self.assertEqual(subsets, [(3, 4), (4, 5), (5, 6), (3, 4, 5), (4, 5, 6)])

    def test_build_compare_cmd_passes_multimin_options(self) -> None:
        module = load_module()
        args = SimpleNamespace(
            left="left.fq",
            right="right.fq",
            truth="truth.fa",
            mintx_bin="target/release/mintx",
            eval_k=25,
            revcomp_left=False,
            revcomp_right=True,
            threads=2,
            k=31,
            merge_min_len=500,
            component_preset="large-clean",
            terminal_trim_k=31,
            terminal_trim_scan_kmers=64,
            terminal_trim_min_run=2,
            terminal_trim_count_slack=1,
            multimin_jobs=4,
            counter="memory",
            minimizer_len=12,
            buckets=256,
            max_bucket_kmers=1_000_000,
            split_buckets=16,
            max_split_depth=8,
            bucket_overflow="chunk",
            merge_fan_in=64,
            drop_contained=True,
            terminal_trim_weak_kmers=True,
        )

        cmd = module.build_compare_cmd(args, (3, 4), Path("out"))

        self.assertIn("--mintx-multimin-counts", cmd)
        self.assertEqual(cmd[cmd.index("--mintx-multimin-counts") + 1], "3,4")
        self.assertIn("--mintx-revcomp-right", cmd)
        self.assertIn("--mintx-multimin-drop-contained", cmd)
        self.assertIn("--mintx-multimin-terminal-trim-weak-kmers", cmd)

    def test_add_full_subset_deltas(self) -> None:
        module = load_module()
        rows = [
            {
                "subset": "3,4",
                "seconds": "2.0",
                "peak_rss_bytes": "30",
                "eval_full_interval_or_truth_contained_recall": "0.8",
                "eval_kmer_precision": "1.0",
                "eval_uncontained_contigs": "0",
                "report_multimin_output_records": "20",
                "report_multimin_output_bases": "1000",
            },
            {
                "subset": "3,4,5,6",
                "seconds": "4.0",
                "peak_rss_bytes": "60",
                "eval_full_interval_or_truth_contained_recall": "0.9",
                "eval_kmer_precision": "1.0",
                "eval_uncontained_contigs": "1",
                "report_multimin_output_records": "40",
                "report_multimin_output_bases": "2000",
            },
        ]

        module.add_full_subset_deltas(rows, [3, 4, 5, 6])

        self.assertEqual(rows[0]["seconds_vs_full"], "0.5")
        self.assertEqual(rows[0]["rss_vs_full"], "0.5")
        self.assertEqual(rows[0]["full_recall_delta"], "-0.1")
        self.assertEqual(rows[0]["uncontained_delta"], "-1")
        self.assertEqual(rows[0]["output_bases_vs_full"], "0.5")

    def test_read_result_row_loads_existing_summary(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = Path(tmp)
            (run_dir / "summary.tsv").write_text(
                "tool\tstatus\tseconds\tpeak_rss_bytes\n"
                "mintx_multimin\tok\t1.5\t123\n"
            )

            row = module.read_result_row(run_dir, (3, 4), 0)

        self.assertEqual(row["subset"], "3,4")
        self.assertEqual(row["status"], "ok")
        self.assertEqual(row["seconds"], "1.5")
        self.assertEqual(row["peak_rss_bytes"], "123")


if __name__ == "__main__":
    unittest.main()
