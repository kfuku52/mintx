#!/usr/bin/env python3
"""Tests for summarize_kmer_exact_block_trim_rules.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_kmer_exact_block_trim_rules.py")


class SummarizeKmerExactBlockTrimRulesTest(unittest.TestCase):
    def test_truth_free_rule_summary(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            features = root / "features.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            fields = [
                "transcript",
                "status",
                "source_record",
                "trim_left",
                "trim_right",
                "exact_block_transcript_fraction",
                "exact_block_record_fraction",
                "selected_by_oracle_gate",
                "left_trim_read_kmer_mean",
                "left_next_read_kmer_mean",
                "right_trim_read_kmer_mean",
                "right_prev_read_kmer_mean",
                "body_read_kmer_mean",
                "terminal_overhang_to_body_ratio",
                "best_other_kmer_jaccard",
                "best_other_record",
            ]
            rows = [
                ["tx1", "partial", "rec1", "12", "0", "0.92", "0.98", "1", "0", "1.2", "0", "5", "2.0", "0", "0.97", "rec2"],
                ["tx2", "full", "rec2", "0", "0", "0.95", "1", "0", "0", "1.1", "0", "5", "2.0", "0", "0.98", "rec1"],
                ["tx3", "partial", "rec3", "14", "0", "0.93", "0.98", "0", "0", "1.2", "0", "5", "2.0", "0", "0.80", "rec4"],
            ]
            features.write_text(
                "\t".join(fields) + "\n" + "\n".join("\t".join(row) for row in rows) + "\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--features",
                    f"toy={features}",
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--cycle",
                    "660",
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["rule_selected"], "1")
            self.assertEqual(summary_row["true_positive"], "1")
            self.assertEqual(summary_row["false_positive"], "0")
            self.assertEqual(summary_row["false_negative"], "0")
            selected_rows = read_tsv(selected)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["transcript"], "tx1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
