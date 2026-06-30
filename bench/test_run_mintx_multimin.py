#!/usr/bin/env python3
"""Tests for run_mintx_multimin.py merge helpers."""

from __future__ import annotations

import importlib.util
import csv
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from types import SimpleNamespace


SCRIPT = Path(__file__).with_name("run_mintx_multimin.py")


def load_module():
    spec = importlib.util.spec_from_file_location("run_mintx_multimin", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class RunMintxMultiminTest(unittest.TestCase):
    def test_parse_min_counts_sorts_and_deduplicates(self) -> None:
        module = load_module()

        self.assertEqual(module.parse_min_counts("6,3,4,3"), [3, 4, 6])

    def test_resolve_min_counts_applies_named_presets(self) -> None:
        module = load_module()

        self.assertEqual(module.resolve_min_counts("manual", "6,3,4"), [3, 4, 6])
        self.assertEqual(module.resolve_min_counts("high-recall", "6"), [3, 4, 5, 6])
        self.assertEqual(module.resolve_min_counts("low-resource", "3"), [4, 5, 6])

    def test_merge_filters_short_duplicates_and_contained_records(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            m3 = root / "m3.fa"
            m4 = root / "m4.fa"
            m3.write_text(
                ">short\nACGT\n"
                ">dup\nAAAACCCCGGGGTTTT\n"
                ">contained\nCCCCGGGG\n"
            )
            m4.write_text(
                ">dup_again\nAAAACCCCGGGGTTTT\n"
                ">longer\nTTTTCCCCGGGGAAAA\n"
            )

            records, stats = module.merge_component_fastas(
                [(3, m3), (4, m4)],
                min_len=8,
                drop_contained=True,
            )

            self.assertEqual([name for name, _ in records], ["m3|dup", "m4|longer"])
            self.assertEqual(stats.input_records, 5)
            self.assertEqual(stats.min_len_filtered_records, 1)
            self.assertEqual(stats.duplicate_filtered_records, 1)
            self.assertEqual(stats.contained_filtered_records, 1)
            self.assertEqual(stats.output_records, 2)
            self.assertEqual(stats.input_records_by_count[3], 3)
            self.assertEqual(stats.input_records_by_count[4], 2)
            self.assertEqual(stats.min_len_filtered_records_by_count[3], 1)
            self.assertEqual(stats.duplicate_filtered_records_by_count[4], 1)
            self.assertEqual(stats.contained_filtered_records_by_count[3], 1)
            self.assertEqual(stats.output_records_by_count[3], 1)
            self.assertEqual(stats.output_records_by_count[4], 1)

    def test_weak_terminal_trim_cut_uses_kminus1_cutpoint(self) -> None:
        module = load_module()
        seq = "ACGTAGCTAGGCTACGATCGTTAGCCGATTAACCGG"
        counts = Counter(
            {
                module.canonical_dna(seq[idx : idx + 5]): 20
                for idx in range(0, len(seq) - 5 + 1)
            }
        )
        for idx in range(24, 27):
            counts[module.canonical_dna(seq[idx : idx + 5])] = 2

        cut = module.weak_terminal_trim_cut(
            seq,
            counts,
            k=5,
            scan_kmers=16,
            min_run=2,
            max_count=3,
            min_len=10,
        )

        self.assertEqual(cut, 28)

    def test_weak_terminal_trim_cut_respects_min_len(self) -> None:
        module = load_module()
        seq = "ACGTAGCTAGGCTACGATCGTTAGCC"
        counts = Counter(
            {
                module.canonical_dna(seq[idx : idx + 5]): 1
                for idx in range(0, len(seq) - 5 + 1)
            }
        )

        cut = module.weak_terminal_trim_cut(
            seq,
            counts,
            k=5,
            scan_kmers=16,
            min_run=2,
            max_count=3,
            min_len=25,
        )

        self.assertIsNone(cut)

    def test_run_min_count_jobs_preserves_min_count_order(self) -> None:
        module = load_module()
        calls: list[int] = []
        original = module.run_min_count_job

        def fake_run_min_count_job(_args, _outdir, min_count):
            calls.append(min_count)
            return {
                "min_count": str(min_count),
                "returncode": "0",
                "seconds": f"0.{min_count}",
                "component_fasta": f"m{min_count}.fa",
                "report": f"m{min_count}.tsv",
                "command": f"mintx m{min_count}",
            }

        module.run_min_count_job = fake_run_min_count_job
        try:
            rows = module.run_min_count_jobs(
                SimpleNamespace(jobs=2),
                Path("unused"),
                [3, 4, 5, 6],
            )
        finally:
            module.run_min_count_job = original

        self.assertCountEqual(calls, [3, 4, 5, 6])
        self.assertEqual([row["min_count"] for row in rows], ["3", "4", "5", "6"])

    def test_write_report_records_jobs(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "report.tsv"
            args = SimpleNamespace(
                k=31,
                min_len=200,
                merge_min_len=500,
                drop_contained=True,
                terminal_trim_weak_kmers=True,
                terminal_trim_k=31,
                terminal_trim_scan_kmers=64,
                terminal_trim_min_run=2,
                terminal_trim_count_slack=1,
                component_preset="large-clean",
                counts_preset="low-resource",
                jobs=3,
            )
            stats = module.MergeStats(output_records=2, output_bases=100)
            stats.output_records_by_count.update({3: 1, 4: 1})
            stats.output_bases_by_count.update({3: 60, 4: 40})
            module.write_report(
                out,
                args,
                [3, 4, 5],
                [{"seconds": "1.000"}, {"seconds": "2.000"}, {"seconds": "3.000"}],
                stats,
                status="ok",
            )

            metrics = dict(
                line.rstrip("\n").split("\t", 1)
                for line in out.read_text().splitlines()[1:]
            )
            self.assertEqual(metrics["multimin_jobs"], "3")
            self.assertEqual(metrics["multimin_counts_preset"], "low-resource")
            self.assertEqual(metrics["multimin_internal_seconds_sum"], "6.000")
            self.assertEqual(metrics["multimin_output_records_by_count"], "3:1,4:1,5:0")
            self.assertEqual(metrics["multimin_output_bases_by_count"], "3:60,4:40,5:0")

    def test_write_contribution_summary_records_min_count_counters(self) -> None:
        module = load_module()
        stats = module.MergeStats()
        stats.input_records_by_count.update({3: 4, 4: 2})
        stats.min_len_filtered_records_by_count.update({3: 1})
        stats.duplicate_filtered_records_by_count.update({4: 1})
        stats.contained_filtered_records_by_count.update({3: 2})
        stats.terminal_trimmed_records_by_count.update({4: 1})
        stats.terminal_trimmed_bases_by_count.update({4: 7})
        stats.output_records_by_count.update({3: 1, 4: 1})
        stats.output_bases_by_count.update({3: 100, 4: 200})

        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "contribution.tsv"
            module.write_contribution_summary(out, [3, 4], stats)
            with out.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))

        self.assertEqual([row["min_count"] for row in rows], ["3", "4"])
        self.assertEqual(rows[0]["input_records"], "4")
        self.assertEqual(rows[0]["output_records"], "1")
        self.assertEqual(rows[1]["input_records"], "2")
        self.assertEqual(rows[1]["output_records"], "1")


if __name__ == "__main__":
    unittest.main()
