#!/usr/bin/env python3
"""Tests for proto_component_overlap_compact.py."""

from __future__ import annotations

import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("proto_component_overlap_compact.py")


def load_module():
    spec = importlib.util.spec_from_file_location("proto_component_overlap_compact", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


class ProtoComponentOverlapCompactTest(unittest.TestCase):
    def test_compacts_unique_approximate_suffix_prefix_overlap(self) -> None:
        module = load_module()
        records = [
            module.FastaRecord("left", "left", "AAAACCCCGGGG"),
            module.FastaRecord("right", "right", "CCCTGGGGTTTT"),
            module.FastaRecord("other", "other", "TATATATATA"),
        ]

        compacted, merges = module.compact_records(
            records,
            min_overlap=8,
            max_overlap=8,
            min_identity=0.875,
            seed_k=3,
            max_prefix_hits=4,
            max_iterations=1,
            same_component_only=False,
        )

        self.assertEqual(merges, 1)
        self.assertEqual(len(compacted), 2)
        self.assertIn("AAAACCCCGGGGTTTT", [record.seq for record in compacted])

    def test_tied_prefix_hits_are_not_compacted(self) -> None:
        module = load_module()
        records = [
            module.FastaRecord("left", "left", "AAAACCCCGGGG"),
            module.FastaRecord("right_a", "right_a", "CCCCGGGGTTTT"),
            module.FastaRecord("right_b", "right_b", "CCCCGGGGAAAA"),
        ]

        compacted, merges = module.compact_records(
            records,
            min_overlap=8,
            max_overlap=8,
            min_identity=1.0,
            seed_k=4,
            max_prefix_hits=4,
            max_iterations=1,
            same_component_only=False,
        )

        self.assertEqual(merges, 0)
        self.assertEqual(len(compacted), 3)

    def test_same_component_only_requires_component_id(self) -> None:
        module = load_module()
        records = [
            module.FastaRecord("left", "left", "AAAACCCCGGGG"),
            module.FastaRecord("right", "right", "CCCCGGGGTTTT"),
        ]

        compacted, merges = module.compact_records(
            records,
            min_overlap=8,
            max_overlap=8,
            min_identity=1.0,
            seed_k=4,
            max_prefix_hits=4,
            max_iterations=1,
            same_component_only=True,
        )

        self.assertEqual(merges, 0)
        self.assertEqual([record.name for record in compacted], ["left", "right"])

    def test_merge_tsv_records_diagnostic_features(self) -> None:
        module = load_module()
        records = [
            module.FastaRecord(
                "left",
                "left component_id=7 parts=1 min_bridge_support=0 bridge_edges=0 "
                "graph_fill_edges=0 mean_cov=3.0 path=MinTx_u1",
                "AAAACCCCGGGG",
            ),
            module.FastaRecord(
                "right",
                "right component_id=8 parts=2 min_bridge_support=2 bridge_edges=1 "
                "graph_fill_edges=0 mean_cov=5.0 path=MinTx_u1,MinTx_u2",
                "CCCCGGGGTTTT",
            ),
        ]

        compacted, events = module.compact_records_with_events(
            records,
            min_overlap=8,
            max_overlap=8,
            min_identity=1.0,
            seed_k=4,
            max_prefix_hits=4,
            max_iterations=1,
            same_component_only=False,
        )

        self.assertEqual(len(compacted), 1)
        self.assertEqual(len(events), 1)
        self.assertEqual(events[0].shared_unitigs, 1)
        self.assertEqual(events[0].left_component_id, "7")
        self.assertEqual(events[0].right_component_id, "8")
        self.assertEqual(events[0].right_min_bridge_support, 2)

        with tempfile.TemporaryDirectory() as tmpdir:
            merge_tsv = Path(tmpdir) / "merge.tsv"
            module.write_merge_tsv(merge_tsv, events)
            text = merge_tsv.read_text()
        self.assertIn("same_component", text)
        self.assertIn("\tfalse\t", text)

    def test_reject_both_singleton_filter(self) -> None:
        module = load_module()
        records = [
            module.FastaRecord(
                "left",
                "left min_bridge_support=0 path=MinTx_u1",
                "AAAACCCCGGGG",
            ),
            module.FastaRecord(
                "right",
                "right min_bridge_support=0 path=MinTx_u2",
                "CCCCGGGGTTTT",
            ),
        ]

        compacted, merges = module.compact_records(
            records,
            min_overlap=8,
            max_overlap=8,
            min_identity=1.0,
            seed_k=4,
            max_prefix_hits=4,
            max_iterations=1,
            same_component_only=False,
            reject_both_singleton=True,
        )

        self.assertEqual(merges, 0)
        self.assertEqual(len(compacted), 2)

    def test_min_shared_unitigs_filter(self) -> None:
        module = load_module()
        records = [
            module.FastaRecord(
                "left",
                "left path=MinTx_u1,MinTx_u2",
                "AAAACCCCGGGG",
            ),
            module.FastaRecord(
                "right",
                "right path=MinTx_u2,MinTx_u3",
                "CCCCGGGGTTTT",
            ),
        ]

        compacted, merges = module.compact_records(
            records,
            min_overlap=8,
            max_overlap=8,
            min_identity=1.0,
            seed_k=4,
            max_prefix_hits=4,
            max_iterations=1,
            same_component_only=False,
            min_shared_unitigs=1,
        )

        self.assertEqual(merges, 1)
        self.assertEqual(len(compacted), 1)


if __name__ == "__main__":
    unittest.main()
