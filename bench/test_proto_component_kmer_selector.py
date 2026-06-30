#!/usr/bin/env python3
"""Tests for proto_component_kmer_selector.py."""

from __future__ import annotations

import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("proto_component_kmer_selector.py")


def load_module():
    spec = importlib.util.spec_from_file_location("proto_component_kmer_selector", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


class ProtoComponentKmerSelectorTest(unittest.TestCase):
    def test_evidence_bonus_can_change_selection_order(self) -> None:
        module = load_module()
        records = [
            module.FastaRecord("strong_kmer", "strong_kmer", "A" * 100, (1,), (10,), 10, 0.0),
            module.FastaRecord("strong_evidence", "strong_evidence", "C" * 100, (2,), (9,), 9, 20.0),
        ]

        selected = module.select_blended_cover(
            records,
            budget_bases=100,
            record_penalty=0,
            blend_weight=0.0,
            min_novel_kmer_fraction=0.0,
        )

        self.assertEqual([record.name for record in selected], ["strong_evidence"])

    def test_reads_scaled_evidence_bonus_tsv(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "evidence.tsv"
            path.write_text(
                "name\tpair_link_external_support_sum\tread_kmer_value_per_base\n"
                "cp1\t3\t1.5\n"
                "cp2\tbad\t2.0\n"
            )

            specs = module.parse_evidence_bonus_specs(
                ["pair_link_external_support_sum:10", "read_kmer_value_per_base:4"]
            )
            bonuses = module.read_evidence_bonus(path, "name", specs)

        self.assertAlmostEqual(bonuses["cp1"], 36.0)
        self.assertAlmostEqual(bonuses["cp2"], 8.0)

    def test_summary_reports_total_evidence_bonus(self) -> None:
        module = load_module()
        selected = [
            module.FastaRecord("r1", "r1", "A" * 10, (), (), 0, 1.25),
            module.FastaRecord("r2", "r2", "C" * 20, (), (), 0, 2.5),
        ]

        row = module.summarize_selection("label", 100, 0.0, selected)

        self.assertEqual(row["total_evidence_bonus"], "3.75")


if __name__ == "__main__":
    unittest.main()
