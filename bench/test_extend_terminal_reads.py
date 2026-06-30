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

    def test_cli_writes_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            assembly = tmpdir / "assembly.fa"
            reads = tmpdir / "reads.fq"
            output = tmpdir / "extended.fa"
            report = tmpdir / "report.tsv"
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
                    "--k",
                    "3",
                    "--min-anchor",
                    "3",
                    "--max-overlap",
                    "6",
                    "--min-raw-kmer-count",
                    "2",
                ]
            )

            self.assertEqual(status, 0)
            self.assertIn("AAACCCGGG", output.read_text())
            self.assertIn("read_terminal_extend_prefix_added_bases\t3", report.read_text())


if __name__ == "__main__":
    unittest.main()
