#!/usr/bin/env python3
"""Tests for extend_terminal_reads.py."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("extend_terminal_reads.py")
SPEC = importlib.util.spec_from_file_location("extend_terminal_reads", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


class ExtendTerminalReadsTests(unittest.TestCase):
    def test_prefix_extension_uses_read_suffix_overlap(self) -> None:
        reads = ["AAACCC", "AAACCC"]
        records = [("rec1", "CCCGGG")]
        config = MODULE.ExtendConfig(
            k=3,
            min_anchor=3,
            max_overlap=6,
            min_support=1,
            min_raw_kmer_count=2,
            max_iters=4,
            max_add_per_side=20,
            direction="prefix",
        )
        _, suffix_index = MODULE.build_terminal_indexes(
            reads, config.min_anchor, config.max_overlap, use_prefix=False, use_suffix=True
        )
        raw_counts = MODULE.count_raw_kmers(reads, config.k)

        extended, stats = MODULE.extend_records(records, {}, suffix_index, raw_counts, config)

        self.assertEqual(extended[0][1], "AAACCCGGG")
        self.assertEqual(stats["read_terminal_extend_prefix_added_bases"], "3")

    def test_record_rows_capture_per_record_extension_details(self) -> None:
        reads = ["GGGAAA", "CCCTTT"]
        records = [("rec1 old_header_note", "AAACCC")]
        config = MODULE.ExtendConfig(
            k=3,
            min_anchor=3,
            max_overlap=3,
            min_support=1,
            min_raw_kmer_count=1,
            max_iters=4,
            max_add_per_side=20,
            direction="both",
        )
        prefix_index, suffix_index = MODULE.build_terminal_indexes(
            reads, config.min_anchor, config.max_overlap, use_prefix=True, use_suffix=True
        )
        raw_counts = MODULE.count_raw_kmers(reads, config.k)
        rows: list[dict[str, str]] = []

        extended, stats = MODULE.extend_records(
            records,
            prefix_index,
            suffix_index,
            raw_counts,
            config,
            record_rows=rows,
        )

        self.assertEqual(extended[0][1], "GGGAAACCCTTT")
        self.assertEqual(stats["read_terminal_extend_changed_records"], "1")
        self.assertEqual(rows[0]["record"], "rec1")
        self.assertEqual(rows[0]["original_header"], "rec1 old_header_note")
        self.assertEqual(rows[0]["original_bases"], "6")
        self.assertEqual(rows[0]["final_bases"], "12")
        self.assertEqual(rows[0]["prefix_added_bases"], "3")
        self.assertEqual(rows[0]["suffix_added_bases"], "3")
        self.assertEqual(rows[0]["total_added_bases"], "6")
        self.assertEqual(rows[0]["changed"], "1")
        self.assertEqual(rows[0]["accepted"], "1")
        self.assertEqual(rows[0]["attempted_total_added_bases"], "6")

    def test_min_total_added_bases_rejects_small_final_extensions(self) -> None:
        reads = ["AAACCC", "AAACCC"]
        records = [("rec1", "CCCGGG")]
        config = MODULE.ExtendConfig(
            k=3,
            min_anchor=3,
            max_overlap=6,
            min_support=1,
            min_raw_kmer_count=2,
            max_iters=4,
            max_add_per_side=20,
            direction="prefix",
            min_total_added_bases=4,
        )
        _, suffix_index = MODULE.build_terminal_indexes(
            reads, config.min_anchor, config.max_overlap, use_prefix=False, use_suffix=True
        )
        raw_counts = MODULE.count_raw_kmers(reads, config.k)
        rows: list[dict[str, str]] = []

        extended, stats = MODULE.extend_records(
            records,
            {},
            suffix_index,
            raw_counts,
            config,
            record_rows=rows,
        )

        self.assertEqual(extended[0][1], "CCCGGG")
        self.assertEqual(stats["read_terminal_extend_changed_records"], "0")
        self.assertEqual(stats["read_terminal_extend_min_total_added_rejected_records"], "1")
        self.assertEqual(stats["read_terminal_extend_min_total_added_rejected_bases"], "3")
        self.assertEqual(rows[0]["changed"], "0")
        self.assertEqual(rows[0]["accepted"], "0")
        self.assertEqual(rows[0]["rejected_reason"], "min_total_added_bases")
        self.assertEqual(rows[0]["attempted_total_added_bases"], "3")

    def test_raw_kmer_guard_trims_unsupported_outer_prefix_bases(self) -> None:
        reads = ["GAAACCC", "AAACCC", "AAACCC"]
        records = [("rec1", "CCCGGG")]
        config = MODULE.ExtendConfig(
            k=3,
            min_anchor=3,
            max_overlap=7,
            min_support=1,
            min_raw_kmer_count=2,
            max_iters=4,
            max_add_per_side=20,
            direction="prefix",
        )
        _, suffix_index = MODULE.build_terminal_indexes(
            reads, config.min_anchor, config.max_overlap, use_prefix=False, use_suffix=True
        )
        raw_counts = MODULE.count_raw_kmers(reads, config.k)

        extended, stats = MODULE.extend_records(records, {}, suffix_index, raw_counts, config)

        self.assertEqual(extended[0][1], "AAACCCGGG")
        self.assertEqual(stats["read_terminal_extend_prefix_added_bases"], "3")

    def test_min_novel_kmer_fraction_rejects_redundant_prefix(self) -> None:
        reads = ["AAACCCAAACCC", "AAACCCAAACCC"]
        records = [("rec1", "AAACCCAAACCC")]
        config = MODULE.ExtendConfig(
            k=3,
            min_anchor=3,
            max_overlap=6,
            min_support=1,
            min_raw_kmer_count=2,
            max_iters=4,
            max_add_per_side=20,
            direction="prefix",
            min_novel_kmer_fraction=0.01,
        )
        _, suffix_index = MODULE.build_terminal_indexes(
            reads, config.min_anchor, config.max_overlap, use_prefix=False, use_suffix=True
        )
        raw_counts = MODULE.count_raw_kmers(reads, config.k)

        extended, stats = MODULE.extend_records(records, {}, suffix_index, raw_counts, config)

        self.assertEqual(extended[0][1], "AAACCCAAACCC")
        self.assertEqual(stats["read_terminal_extend_prefix_added_bases"], "0")

    def test_suffix_support_and_cap_are_independent(self) -> None:
        reads = ["CCCGGG"]
        records = [("rec1", "AAACCC")]
        prefix_index, _ = MODULE.build_terminal_indexes(
            reads, min_anchor=3, max_overlap=6, use_prefix=True, use_suffix=False
        )
        raw_counts = MODULE.count_raw_kmers(reads, k=3)
        strict_suffix_config = MODULE.ExtendConfig(
            k=3,
            min_anchor=3,
            max_overlap=6,
            min_support=1,
            min_raw_kmer_count=1,
            max_iters=4,
            max_add_per_side=20,
            direction="suffix",
            suffix_min_support=2,
        )
        capped_suffix_config = MODULE.ExtendConfig(
            k=3,
            min_anchor=3,
            max_overlap=6,
            min_support=1,
            min_raw_kmer_count=1,
            max_iters=4,
            max_add_per_side=20,
            direction="suffix",
            suffix_max_add_per_side=2,
        )
        uncapped_suffix_config = MODULE.ExtendConfig(
            k=3,
            min_anchor=3,
            max_overlap=6,
            min_support=1,
            min_raw_kmer_count=1,
            max_iters=4,
            max_add_per_side=20,
            direction="suffix",
            suffix_max_add_per_side=3,
        )

        strict_extended, strict_stats = MODULE.extend_records(
            records, prefix_index, {}, raw_counts, strict_suffix_config
        )
        capped_extended, capped_stats = MODULE.extend_records(
            records, prefix_index, {}, raw_counts, capped_suffix_config
        )
        uncapped_extended, uncapped_stats = MODULE.extend_records(
            records, prefix_index, {}, raw_counts, uncapped_suffix_config
        )

        self.assertEqual(strict_extended[0][1], "AAACCC")
        self.assertEqual(strict_stats["read_terminal_extend_suffix_added_bases"], "0")
        self.assertEqual(capped_extended[0][1], "AAACCC")
        self.assertEqual(capped_stats["read_terminal_extend_suffix_added_bases"], "0")
        self.assertEqual(uncapped_extended[0][1], "AAACCCGGG")
        self.assertEqual(uncapped_stats["read_terminal_extend_suffix_added_bases"], "3")

    def test_cli_writes_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            assembly = tmpdir / "assembly.fa"
            reads = tmpdir / "reads.fq"
            output = tmpdir / "extended.fa"
            report = tmpdir / "report.tsv"
            record_report = tmpdir / "records.tsv"
            assembly.write_text(">rec1\nCCCGGG\n")
            reads.write_text("@r1\nAAACCC\n+\nIIIIII\n@r2\nAAACCC\n+\nIIIIII\n")

            status = MODULE.main(
                [
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(reads),
                    "--out",
                    str(output),
                    "--report",
                    str(report),
                    "--record-report",
                    str(record_report),
                    "--k",
                    "3",
                    "--min-anchor",
                    "3",
                    "--max-overlap",
                    "6",
                    "--min-raw-kmer-count",
                    "2",
                    "--min-total-added-bases",
                    "3",
                ]
            )

            self.assertEqual(status, 0)
            self.assertIn("AAACCCGGG", output.read_text())
            self.assertIn("read_terminal_extend_prefix_added_bases\t3", report.read_text())
            self.assertIn("read_terminal_extend_min_total_added_bases\t3", report.read_text())
            self.assertIn("prefix_added_bases", record_report.read_text())
            self.assertIn("rec1\trec1\t", record_report.read_text())


if __name__ == "__main__":
    unittest.main()
