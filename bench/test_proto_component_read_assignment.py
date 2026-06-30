#!/usr/bin/env python3
"""Tests for proto_component_read_assignment.py."""

from __future__ import annotations

import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("proto_component_read_assignment.py")


def load_module():
    spec = importlib.util.spec_from_file_location("proto_component_read_assignment", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


class ProtoComponentReadAssignmentTest(unittest.TestCase):
    def test_fractional_assignment_splits_near_best_hits(self) -> None:
        module = load_module()

        assignments = module.choose_fractional_assignments(
            module.Counter({0: 10, 1: 8, 2: 4}),
            min_hit_kmers=2,
            max_records=4,
            min_hit_ratio=0.8,
        )

        self.assertEqual([record_idx for record_idx, _ in assignments], [0, 1])
        self.assertAlmostEqual(assignments[0][1], 10 / 18)
        self.assertAlmostEqual(assignments[1][1], 8 / 18)

    def test_assign_reads_fractional_mode_accepts_shared_read(self) -> None:
        module = load_module()
        records = [
            module.FastaRecord("r0", "r0", "AAAACCCCGGGG"),
            module.FastaRecord("r1", "r1", "AAAACCCCTTTT"),
        ]
        index = module.build_record_kmer_index(records, k=4, max_kmer_records=4)

        with tempfile.TemporaryDirectory() as tmp:
            reads = Path(tmp) / "reads.fa"
            reads.write_text(">read1\nAAAACCCC\n")
            counts, stats = module.assign_reads(
                [reads],
                index,
                4,
                2,
                1,
                1.0,
                "fractional",
                4,
                1.0,
            )

        self.assertEqual(stats["assigned_reads"], 1)
        self.assertEqual(stats["fractional_assignments"], 2)
        self.assertAlmostEqual(counts[0], 0.5)
        self.assertAlmostEqual(counts[1], 0.5)

    def test_combined_pair_mode_sums_mate_hits(self) -> None:
        module = load_module()
        records = [
            module.FastaRecord("r0", "r0", "AAAACCCCGGGG"),
            module.FastaRecord("r1", "r1", "AAAACCCCTTTT"),
        ]
        index = module.build_record_kmer_index(records, k=4, max_kmer_records=4)

        with tempfile.TemporaryDirectory() as tmp:
            left = Path(tmp) / "left.fa"
            right = Path(tmp) / "right.fa"
            left.write_text(">read1/1\nAAAACCCC\n")
            right.write_text(">read1/2\nCCCGGGG\n")
            counts, stats = module.assign_read_pairs(
                left,
                right,
                index,
                4,
                2,
                1,
                1.0,
                "combined",
                "hard",
                0,
                0.0,
            )

        self.assertEqual(stats["assigned_pairs"], 1)
        self.assertEqual(counts[0], 1)
        self.assertEqual(counts[1], 0)


if __name__ == "__main__":
    unittest.main()
