#!/usr/bin/env python3
"""Tests for compare.py read-terminal applied summary helpers."""

from __future__ import annotations

import argparse
import csv
import tempfile
import unittest
from pathlib import Path

from bench import compare


class CompareReadTerminalAppliedSummaryTest(unittest.TestCase):
    def test_summary_request_enables_auto_applied_tsv_output(self) -> None:
        args = argparse.Namespace(
            mintx_component_read_terminal_applied=None,
            mintx_component_read_terminal_applied_summary="auto",
        )

        self.assertEqual(
            compare.mintx_component_read_terminal_applied_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_read_terminal_applied_args(
                compare.mintx_component_read_terminal_applied_output_value(args),
                Path("out"),
                "mintx",
            ),
            [
                "--component-read-terminal-applied",
                "out/mintx.component_read_terminal_applied.tsv",
            ],
        )

    def test_run_read_terminal_applied_summary_with_truth(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "mintx.component_read_terminal_applied.tsv"
            fields = [
                "record_idx",
                "record_path",
                "component_id",
                "step",
                "side",
                "extension_bases",
                "sequence_after_max_same_component_shared_record_idx",
                "sequence_after_max_same_component_shared_record_path",
                "sequence_after_max_same_component_shared_bases",
                "sequence_after_max_same_component_shared_fraction",
                "sequence_after",
            ]
            with applied.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                writer.writerow(
                    {
                        "record_idx": "1",
                        "record_path": "u1,u2",
                        "component_id": "7",
                        "step": "1",
                        "side": "prefix",
                        "extension_bases": "6",
                        "sequence_after_max_same_component_shared_record_idx": "2",
                        "sequence_after_max_same_component_shared_record_path": "u1,u2,u3",
                        "sequence_after_max_same_component_shared_bases": "6",
                        "sequence_after_max_same_component_shared_fraction": "0.75",
                        "sequence_after": "AAAAAA",
                    }
                )
            truth = root / "truth.fa"
            truth.write_text(">truthA\nAAAAAA\n")
            args = argparse.Namespace(
                mintx_component_read_terminal_applied=None,
                mintx_component_read_terminal_applied_summary="auto",
                mintx_component_read_terminal_applied_summary_guard=(
                    "terminal-extension-or-overlap"
                ),
                truth=str(truth),
                eval_k=3,
                k=3,
            )

            result = compare.run_read_terminal_applied_summary(args, root)

            self.assertEqual(result["read_terminal_applied_summary_status"], "ok")
            self.assertEqual(result["read_terminal_applied_summary_truth_status"], "ok")
            self.assertEqual(result["read_terminal_applied_summary_rows"], "1")
            self.assertEqual(
                result["read_terminal_applied_summary_final_step_truth_evaluated"],
                "1",
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_target"],
                "terminal-extension-or-overlap",
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_pass_rows"],
                "1",
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_fail_rows"],
                "0",
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_effective_reject_rows"],
                "0",
            )
            self.assertTrue(
                (root / "mintx.component_read_terminal_applied.summary.tsv").exists()
            )
            self.assertTrue(
                (
                    root
                    / "mintx.component_read_terminal_applied.mate_relation_guard_summary.tsv"
                ).exists()
            )

    def test_summary_metrics_lift_guard_full_truth_counts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            guard = root / "guard.tsv"
            write_tsv(summary, [{"rows": "4"}])
            write_tsv(
                guard,
                [
                    {
                        "guard": "non-internal-variant",
                        "truth_evaluated": "4",
                        "truth_supported": "3",
                        "truth_contained": "2",
                        "contains_truth": "1",
                        "truth_uncontained": "1",
                        "guard_fail_truth_supported": "0",
                        "guard_fail_truth_contained": "0",
                        "guard_fail_contains_truth": "0",
                        "guard_fail_truth_uncontained": "1",
                        "effective_pass_truth_supported": "3",
                        "effective_pass_truth_contained": "2",
                        "effective_pass_contains_truth": "1",
                        "effective_pass_truth_uncontained": "0",
                    }
                ],
            )

            result = compare.read_terminal_applied_summary_metrics(
                summary, guard, "non-internal-variant"
            )

            self.assertEqual(
                result["read_terminal_applied_summary_guard_truth_contained"], "2"
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_contains_truth"], "1"
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_fail_truth_contained"], "0"
            )
            self.assertEqual(
                result["read_terminal_applied_summary_guard_fail_contains_truth"], "0"
            )
            self.assertEqual(
                result[
                    "read_terminal_applied_summary_guard_effective_pass_contains_truth"
                ],
                "1",
            )


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = sorted({field for row in rows for field in row})
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    unittest.main()
