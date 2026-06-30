#!/usr/bin/env python3
"""Tests for filter_approx_overlap_rules_by_guard_candidates.py."""

from __future__ import annotations

import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("filter_approx_overlap_rules_by_guard_candidates.py")


def load_module():
    spec = importlib.util.spec_from_file_location(
        "filter_approx_overlap_rules_by_guard_candidates", SCRIPT
    )
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class FilterApproxOverlapRulesByGuardCandidatesTest(unittest.TestCase):
    def test_parse_three_term_and_rule(self) -> None:
        module = load_module()

        rule = module.parse_rule(
            "(bridge_support_sum_total >= 12) AND "
            "(cross_pair_support <= 0) AND "
            "(solid_fraction <= 0.5)",
            "and",
        )

        self.assertTrue(
            rule.matches(
                {
                    "bridge_support_sum_total": 12.0,
                    "cross_pair_support": 0.0,
                    "solid_fraction": 0.5,
                }
            )
        )
        self.assertFalse(
            rule.matches(
                {
                    "bridge_support_sum_total": 12.0,
                    "cross_pair_support": 1.0,
                    "solid_fraction": 0.5,
                }
            )
        )

    def test_cli_annotates_selected_guard_rejections(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rules = root / "rules.tsv"
            guard = root / "guard.tsv"
            out = root / "out.tsv"
            rules.write_text(
                "rule\tterms\tcombinator\n"
                "bridge_support_sum_total >= 12\t1\tsingle\n"
            )
            guard.write_text(
                "selected\tleft_bridge_support_sum\tright_bridge_support_sum\n"
                "true\t6\t6\n"
                "true\t4\t5\n"
                "false\t20\t20\n"
            )

            rc = module.main_with_args_for_test(
                ["--rules", str(rules), "--guard-candidates", str(guard), "--out", str(out)]
            ) if hasattr(module, "main_with_args_for_test") else None

            if rc is None:
                import subprocess

                subprocess.run(
                    [
                        "python3",
                        str(SCRIPT),
                        "--rules",
                        str(rules),
                        "--guard-candidates",
                        str(guard),
                        "--out",
                        str(out),
                    ],
                    check=True,
                )

            with out.open(newline="") as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(row["guard_selected"], "2")
            self.assertEqual(row["guard_rejected"], "1")
            self.assertEqual(row["guard_rejected_fraction"], "0.5")


if __name__ == "__main__":
    unittest.main()
