#!/usr/bin/env python3
"""Tests for probe_component_fit_prune.py helpers."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("probe_component_fit_prune.py")


def load_module():
    spec = importlib.util.spec_from_file_location("probe_component_fit_prune", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class ProbeComponentFitPruneTest(unittest.TestCase):
    def test_flatten_confidence_truth_summary_prefixes_tiers(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "summary.tsv"
            path.write_text(
                "tier\trecords\ttruth_contained_fraction\tuncontained_fraction\t"
                "pair_consistency_rate_median\n"
                "soft\t3\t0.667\t0.333\t12.5\n"
            )

            flattened = module.flatten_confidence_truth_summary(path)

            self.assertEqual(flattened["confidence_truth_soft_records"], "3")
            self.assertEqual(
                flattened["confidence_truth_soft_truth_contained_fraction"], "0.667"
            )
            self.assertEqual(flattened["confidence_truth_soft_uncontained_fraction"], "0.333")
            self.assertEqual(
                flattened["confidence_truth_soft_pair_consistency_rate_median"], "12.5"
            )


if __name__ == "__main__":
    unittest.main()
