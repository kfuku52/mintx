#!/usr/bin/env python3
"""Tests for summarize_labeled_approx_overlap_candidates.py."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_labeled_approx_overlap_candidates.py")


def load_module():
    spec = importlib.util.spec_from_file_location(
        "summarize_labeled_approx_overlap_candidates", SCRIPT
    )
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class SummarizeLabeledApproxOverlapCandidatesTest(unittest.TestCase):
    def test_summarizes_truth_classes_and_rule_tradeoffs(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "labeled.tsv"
            path.write_text(
                "\t".join(
                    [
                        "phase",
                        "selected",
                        "candidate_truth_class",
                        "candidate_truth_safe",
                        "cross_pair_support",
                        "overlap",
                        "solid_fraction",
                        "left_bridge_support_sum",
                        "right_bridge_support_sum",
                        "left_graph_fill_fraction",
                        "right_graph_fill_fraction",
                    ]
                )
                + "\n"
                + "initial\ttrue\tcontained\t1\t0\t10\t0.20\t1\t1\t0.0\t0.0\n"
                + "initial\ttrue\tkmer_mixed\t0\t0\t12\t0.10\t0\t2\t0.5\t0.0\n"
                + "initial\ttrue\tunsupported\t0\t3\t40\t0.90\t2\t2\t0.0\t0.0\n"
                + "initial\tfalse\tkmer_supported_single_group\t1\t0\t8\t0.00\t1\t1\t0.0\t0.0\n"
            )
            summaries = module.summarize_grouped(str(path), module.read_rows(path))

        by_phase = {row["phase"]: row for row in summaries}
        summary = by_phase["all"]
        self.assertEqual(summary["rows"], "4")
        self.assertEqual(summary["selected"], "3")
        self.assertEqual(summary["selected_safe"], "1")
        self.assertEqual(summary["selected_unsafe"], "2")
        self.assertEqual(summary["selected_contained"], "1")
        self.assertEqual(summary["selected_kmer_mixed"], "1")
        self.assertEqual(summary["selected_unsupported"], "1")
        self.assertEqual(summary["unselected_safe"], "1")
        self.assertEqual(summary["rule_pair0_selected_rejected"], "2")
        self.assertEqual(summary["rule_pair0_selected_safe_rejected"], "1")
        self.assertEqual(summary["rule_pair0_selected_unsafe_rejected"], "1")
        self.assertEqual(summary["rule_pair0_selected_safe_loss"], "1")
        self.assertEqual(summary["rule_pair0_selected_unsafe_recall"], "0.5")
        self.assertEqual(summary["rule_pair0_selected_unsafe_minus_safe"], "0")
        self.assertEqual(summary["rule_pair0_and_solid_lt0p5_selected_rejected"], "2")
        self.assertEqual(summary["rule_either_source_bridge0_selected_rejected"], "1")


if __name__ == "__main__":
    unittest.main()
