#!/usr/bin/env python3
"""Tests for compare.py read-terminal candidate summary helpers."""

from __future__ import annotations

import argparse
import csv
import tempfile
import unittest
from pathlib import Path

from bench import compare


class CompareReadTerminalCandidateSummaryTest(unittest.TestCase):
    def test_summary_request_enables_auto_candidate_tsv_output(self) -> None:
        args = argparse.Namespace(
            mintx_component_read_terminal_candidates=None,
            mintx_component_read_terminal_candidate_summary="auto",
        )

        self.assertEqual(
            compare.mintx_component_read_terminal_candidate_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_read_terminal_candidates_args(
                compare.mintx_component_read_terminal_candidate_output_value(args),
                Path("out"),
                "mintx",
            ),
            [
                "--component-read-terminal-candidates",
                "out/mintx.component_read_terminal_candidates.tsv",
            ],
        )

    def test_run_read_terminal_candidate_summary_with_truth_and_compound_gate(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "mintx.component_read_terminal_candidates.tsv"
            fields = [
                "record_idx",
                "record_path",
                "component_id",
                "side",
                "extension_bases",
                "trimmed_extension_bases",
                "raw_status",
                "novel_kmer_fraction",
                "introduced_novel_kmer_fraction",
                "novelty_status",
                "status",
                "candidate_terminal_same_component_shared_fraction",
                "source_mean_cov",
                "candidate_sequence",
            ]
            with candidates.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                writer.writerow(
                    {
                        "record_idx": "1",
                        "record_path": "u1,u2",
                        "component_id": "7",
                        "side": "prefix",
                        "extension_bases": "6",
                        "trimmed_extension_bases": "6",
                        "raw_status": "guaranteed",
                        "novel_kmer_fraction": "0.0",
                        "introduced_novel_kmer_fraction": "0.0",
                        "novelty_status": "source_local_pass",
                        "status": "accepted",
                        "candidate_terminal_same_component_shared_fraction": "0.5",
                        "source_mean_cov": "4.5",
                        "candidate_sequence": "AAAAAA",
                    }
                )
                writer.writerow(
                    {
                        "record_idx": "2",
                        "record_path": "u3,u4",
                        "component_id": "7",
                        "side": "prefix",
                        "extension_bases": "6",
                        "trimmed_extension_bases": "6",
                        "raw_status": "guaranteed",
                        "novel_kmer_fraction": "0.0",
                        "introduced_novel_kmer_fraction": "0.0",
                        "novelty_status": "rejected",
                        "status": "novelty_rejected",
                        "candidate_terminal_same_component_shared_fraction": "0.9",
                        "source_mean_cov": "1.5",
                        "candidate_sequence": "CCCCCC",
                    }
                )
            truth = root / "truth.fa"
            truth.write_text(">truthA\nAAAAAA\n")
            args = argparse.Namespace(
                mintx_component_read_terminal_candidates=None,
                mintx_component_read_terminal_candidate_summary="auto",
                mintx_component_read_terminal_candidate_summary_gate_field=[
                    "source_mean_cov"
                ],
                mintx_component_read_terminal_candidate_summary_compound_gate=[
                    (
                        "source_mean_cov>=4.5+"
                        "candidate_terminal_same_component_shared_fraction<=0.5"
                    )
                ],
                truth=str(truth),
                eval_k=3,
                k=3,
            )

            result = compare.run_read_terminal_candidate_summary(args, root)

            self.assertEqual(result["read_terminal_candidate_summary_status"], "ok")
            self.assertEqual(result["read_terminal_candidate_summary_truth_status"], "ok")
            self.assertEqual(result["read_terminal_candidate_summary_rows"], "2")
            self.assertEqual(
                result["read_terminal_candidate_summary_truth_supported_records"],
                "1",
            )
            self.assertEqual(
                result["read_terminal_candidate_summary_truth_uncontained_records"],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_best_compound_gate_truth_supported_kept"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_best_compound_gate_truth_uncontained_dropped"
                ],
                "1",
            )
            self.assertTrue(
                (root / "mintx.component_read_terminal_candidates.summary.tsv").exists()
            )
            self.assertTrue(
                (
                    root
                    / "mintx.component_read_terminal_candidates.compound_gates.tsv"
                ).exists()
            )


if __name__ == "__main__":
    unittest.main()
