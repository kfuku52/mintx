#!/usr/bin/env python3
"""Tests for partial interval metric placement in matrix.py."""

from __future__ import annotations

import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import matrix


class MatrixPartialMetricsTest(unittest.TestCase):
    def test_partial_interval_metrics_are_preferred_for_all_eval_prefixes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "matrix.tsv"
            matrix.write_matrix(
                out,
                [
                    {
                        "variant": "v1",
                        "eval_full_transcript_recall": "0.5",
                        "eval_interval_covered_50_recall": "0.75",
                        "eval_mean_transcript_coverage": "0.8",
                        "path_eval_interval_covered_75_transcripts": "3",
                        "path_eval_mean_transcript_coverage": "0.7",
                        "component_eval_partial_interval_transcripts": "2",
                        "component_eval_mean_transcript_coverage": "0.6",
                    }
                ],
            )

            with out.open(newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                header = reader.fieldnames or []
                row = next(reader)

            self.assertLess(
                header.index("eval_interval_covered_50_recall"),
                header.index("eval_mean_transcript_coverage"),
            )
            self.assertLess(
                header.index("path_eval_interval_covered_75_transcripts"),
                header.index("path_eval_mean_transcript_coverage"),
            )
            self.assertLess(
                header.index("component_eval_partial_interval_transcripts"),
                header.index("component_eval_mean_transcript_coverage"),
            )
            self.assertEqual(row["eval_interval_covered_50_recall"], "0.75")
            self.assertEqual(row["path_eval_interval_covered_75_transcripts"], "3")
            self.assertEqual(row["component_eval_partial_interval_transcripts"], "2")


if __name__ == "__main__":
    unittest.main()
