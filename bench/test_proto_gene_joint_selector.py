#!/usr/bin/env python3

from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("proto_gene_joint_selector.py")
SPEC = importlib.util.spec_from_file_location("proto_gene_joint_selector", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


class JointSelectorTests(unittest.TestCase):
    def record(self, name: str, seq: str, suffix: str = ""):
        return MODULE.Record(name, f"{name} {suffix}".strip(), seq)

    def test_uses_minimum_record_cover_across_record_types(self) -> None:
        records = [
            self.record("MinTx_c0_g1_i1", "AAAACCCC"),
            self.record(
                "MinTx_c0_g1_i2",
                "AAAACCCCGGGG",
                "component_spanning_proper_mate_selected=1 "
                "original_candidate=candidate1 proper_mate_support=4",
            ),
        ]
        selected = MODULE.select_records(records, 4, 1.0, "evidence-shortest")
        self.assertEqual([record.name for record in selected], ["MinTx_c0_g1_i2"])

    def test_keeps_proper_mate_variants_atomic(self) -> None:
        suffix = (
            "component_spanning_proper_mate_selected=1 "
            "original_candidate=candidate1 proper_mate_support=4"
        )
        records = [
            self.record("MinTx_c0_g1_i1", "AAAACCCC", suffix),
            self.record("MinTx_c0_g1_i2", "CCCCGGGG", suffix),
            self.record("MinTx_c0_g1_i3", "AAAACCCCGGGG"),
        ]
        selected = MODULE.select_records(records, 4, 1.0, "evidence-shortest")
        self.assertEqual([record.name for record in selected], ["MinTx_c0_g1_i3"])

    def test_fractional_target_can_choose_a_smaller_cover(self) -> None:
        records = [
            self.record("MinTx_c0_g1_i1", "AAAACCCCGGGG"),
            self.record("MinTx_c0_g1_i2", "GGGGTTTT"),
        ]
        selected = MODULE.select_records(records, 4, 0.7, "shortest")
        self.assertEqual([record.name for record in selected], ["MinTx_c0_g1_i2"])

    def test_fractional_target_ranks_qualifying_subsets_by_evidence(self) -> None:
        records = [
            self.record(
                "MinTx_c0_g1_i1",
                "AAAACCCC",
                "component_spanning_proper_mate_selected=1 "
                "original_candidate=candidate1 proper_mate_unique_support=4",
            ),
            self.record(
                "MinTx_c0_g1_i2",
                "AAAACCCCGGGG",
                "component_spanning_proper_mate_selected=1 "
                "original_candidate=candidate2 proper_mate_unique_support=1",
            ),
        ]
        selected = MODULE.select_records(records, 4, 0.5, "evidence-shortest")
        self.assertEqual([record.name for record in selected], ["MinTx_c0_g1_i1"])

    def test_source_endpoint_cover_avoids_cartesian_path_expansion(self) -> None:
        def proper(name: str, path: str, support: int):
            return self.record(
                name,
                "AAAACCCCGGGG",
                "component_spanning_proper_mate_selected=1 "
                f"original_candidate={name} proper_mate_unique_support={support} "
                f"proper_mate_source_path={path}",
            )

        records = [
            proper("MinTx_c0_g1_i1", "a+,b+", 4),
            proper("MinTx_c0_g1_i2", "a+,c+", 3),
            proper("MinTx_c0_g1_i3", "d+,b+", 2),
            proper("MinTx_c0_g1_i4", "d+,c+", 2),
        ]
        selected = MODULE.select_records(
            records, 4, 1.0, "evidence-shortest", "source-endpoints"
        )
        self.assertEqual(
            [record.name for record in selected],
            ["MinTx_c0_g1_i1", "MinTx_c0_g1_i4"],
        )

    def test_source_paths_are_orientation_canonical(self) -> None:
        self.assertEqual(
            MODULE.canonical_source_path(("b-", "a-")),
            MODULE.canonical_source_path(("a+", "b+")),
        )


if __name__ == "__main__":
    unittest.main()
