#!/usr/bin/env python3
"""Tests for search_labeled_approx_overlap_rules.py."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("search_labeled_approx_overlap_rules.py")


def load_module():
    spec = importlib.util.spec_from_file_location(
        "search_labeled_approx_overlap_rules", SCRIPT
    )
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class SearchLabeledApproxOverlapRulesTest(unittest.TestCase):
    def test_single_rule_ranks_clean_unsafe_recall_first(self) -> None:
        module = load_module()
        rows = [
            row("1", "1", 0, 0.9),
            row("1", "1", 5, 0.8),
            row("1", "0", 0, 0.1),
            row("1", "0", 3, 0.1),
            row("1", "0", 0, 0.7),
            row("0", "0", 0, 0.0),
        ]

        results = module.search_rules(
            [candidate for candidate in rows if candidate["selected"] == "1"],
            features=["solid_fraction", "cross_pair_support"],
            max_terms=1,
            include_or=False,
            threshold_limit=16,
            min_rejected=1,
            min_unsafe_recall=0.0,
            max_safe_loss=1.0,
            safe_loss_weight=1.0,
        )

        best = results[0]
        self.assertEqual(best.rule, "solid_fraction <= 0.7")
        self.assertEqual(best.unsafe_rejected, 3)
        self.assertEqual(best.safe_rejected, 0)
        self.assertEqual(best.rejected, 3)

    def test_two_term_and_can_reduce_safe_loss(self) -> None:
        module = load_module()
        rows = [
            row("1", "1", 0, 0.9),
            row("1", "1", 2, 0.2),
            row("1", "0", 0, 0.2),
            row("1", "0", 0, 0.3),
            row("1", "0", 2, 0.8),
        ]

        results = module.search_rules(
            rows,
            features=["solid_fraction", "cross_pair_support"],
            max_terms=2,
            include_or=False,
            threshold_limit=16,
            min_rejected=1,
            min_unsafe_recall=0.0,
            max_safe_loss=1.0,
            safe_loss_weight=1.0,
        )

        best = results[0]
        self.assertIn("cross_pair_support <= 0", best.rule)
        self.assertIn("solid_fraction <= 0.3", best.rule)
        self.assertEqual(best.combinator, "and")
        self.assertEqual(best.unsafe_rejected, 2)
        self.assertEqual(best.safe_rejected, 0)
        self.assertEqual(best.rejected, 2)

    def test_three_term_and_can_use_source_bridge_alias(self) -> None:
        module = load_module()
        rows = [
            row("1", "1", 0, 0.2, bridge=5),
            row("1", "1", 0, 0.9, bridge=20),
            row("1", "1", 2, 0.2, bridge=20),
            row("1", "0", 0, 0.2, bridge=20),
            row("1", "0", 0, 0.3, bridge=15),
        ]

        results = module.search_rules(
            rows,
            features=[
                "solid_fraction",
                "cross_pair_support",
                "bridge_support_sum_total",
            ],
            max_terms=3,
            include_or=False,
            threshold_limit=16,
            min_rejected=1,
            min_unsafe_recall=0.0,
            max_safe_loss=0.0,
            safe_loss_weight=1.0,
        )

        best = results[0]
        self.assertEqual(best.terms, 3)
        self.assertIn("cross_pair_support <= 0", best.rule)
        self.assertIn("solid_fraction <=", best.rule)
        self.assertIn("bridge_support_sum_total >=", best.rule)
        self.assertEqual(best.unsafe_rejected, 2)
        self.assertEqual(best.safe_rejected, 0)

    def test_cli_writes_rule_table(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "labeled.tsv"
            path.write_text(
                "selected\tcandidate_truth_safe\tcross_pair_support\tsolid_fraction\n"
                "true\t1\t0\t0.9\n"
                "true\t0\t0\t0.1\n"
                "true\t0\t1\t0.1\n"
            )
            rows = module.read_rows(path)

        results = module.search_rules(
            rows,
            features=["solid_fraction"],
            max_terms=1,
            include_or=False,
            threshold_limit=16,
            min_rejected=1,
            min_unsafe_recall=0.0,
            max_safe_loss=1.0,
            safe_loss_weight=1.0,
        )
        formatted = module.format_result(results[0], rows)
        self.assertEqual(formatted["selected"], "3")
        self.assertEqual(formatted["selected_unsafe_rejected"], "2")
        self.assertEqual(formatted["selected_safe_rejected"], "0")


def row(
    selected: str,
    safe: str,
    pair: int,
    solid: float,
    *,
    bridge: int | None = None,
) -> dict[str, str]:
    values = {
        "selected": selected,
        "candidate_truth_safe": safe,
        "cross_pair_support": str(pair),
        "solid_fraction": str(solid),
    }
    if bridge is not None:
        values["source_bridge_support_sum_total"] = str(bridge)
    return values


if __name__ == "__main__":
    unittest.main()
