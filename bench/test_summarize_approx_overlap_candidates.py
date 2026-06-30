#!/usr/bin/env python3
"""Tests for summarize_approx_overlap_candidates.py."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_approx_overlap_candidates.py")


def load_module():
    spec = importlib.util.spec_from_file_location("summarize_approx_overlap_candidates", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class SummarizeApproxOverlapCandidatesTest(unittest.TestCase):
    def test_summarizes_all_and_phase_rows(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "candidates.tsv"
            path.write_text(
                "\t".join(
                    [
                        "phase",
                        "selected",
                        "path_compatible",
                        "cross_pair_support",
                        "overlap",
                        "solid_fraction",
                        "left_bridge_support_sum",
                        "right_bridge_support_sum",
                        "left_graph_fill_fraction",
                        "right_graph_fill_fraction",
                        "left_mean_cov",
                        "right_mean_cov",
                        "left_source_count",
                        "right_source_count",
                    ]
                )
                + "\n"
                + "refill_pass_1\ttrue\tfalse\t0\t10\t0.20\t0\t2\t0.50\t0.00\t5.0\t6.0\t1\t2\n"
                + "refill_pass_1\ttrue\ttrue\t3\t30\t1.00\t3\t0\t0.00\t1.00\t7.0\t8.0\t1\t1\n"
                + "refill_pass_2\tfalse\tfalse\t0\t12\t0.00\t0\t0\t0.00\t0.00\t1.0\t1.0\t1\t1\n"
                + "refill_pass_2\ttrue\tfalse\t1\t18\t0.40\t0\t0\t0.25\t0.75\t3.0\t4.0\t2\t1\n"
            )

            summaries = module.summarize_file(path, [0.25, 0.5], [15, 20])

        by_phase = {row["phase"]: row for row in summaries}
        self.assertEqual(by_phase["all"]["rows"], "4")
        self.assertEqual(by_phase["all"]["selected"], "3")
        self.assertEqual(by_phase["all"]["selected_noncompatible"], "2")
        self.assertEqual(by_phase["all"]["selected_pair_support_zero"], "1")
        self.assertEqual(by_phase["all"]["selected_overlap_lt_15"], "1")
        self.assertEqual(by_phase["all"]["selected_solid_fraction_lt_0p25"], "1")
        self.assertEqual(
            by_phase["all"]["selected_solid_fraction_lt_0p5_overlap_lt_20"],
            "2",
        )
        self.assertEqual(by_phase["all"]["selected_left_bridge_support_sum_zero"], "2")
        self.assertEqual(by_phase["all"]["selected_right_bridge_support_sum_zero"], "2")
        self.assertEqual(by_phase["all"]["selected_both_bridge_support_sum_zero"], "1")
        self.assertEqual(by_phase["all"]["selected_either_bridge_support_sum_zero"], "3")
        self.assertEqual(
            by_phase["all"]["selected_either_graph_fill_fraction_positive"], "3"
        )
        self.assertEqual(by_phase["all"]["selected_left_graph_fill_fraction_mean"], "0.25")
        self.assertEqual(by_phase["all"]["selected_left_mean_cov_mean"], "5")
        self.assertEqual(by_phase["refill_pass_2"]["rows"], "2")
        self.assertEqual(by_phase["refill_pass_2"]["selected"], "1")


if __name__ == "__main__":
    unittest.main()
