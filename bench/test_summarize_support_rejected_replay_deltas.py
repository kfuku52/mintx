#!/usr/bin/env python3
"""Tests for summarize_support_rejected_replay_deltas.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_support_rejected_replay_deltas.py")


class SummarizeSupportRejectedReplayDeltasTest(unittest.TestCase):
    def test_summarizes_changed_transcripts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.per_transcript.tsv"
            replay = root / "replay.per_transcript.tsv"
            selected = root / "selected.tsv"
            header = (
                "transcript\tgene_id\tcopy_group\tlength\tstatus\t"
                "interval_coverage\tkmer_coverage\tfull_interval\tfull_kmer\t"
                "left_gap_bases\tright_gap_bases\tlargest_gap_bases\t"
                "covered_intervals\thits\n"
            )
            baseline.write_text(
                header
                + "tx1\tg1\tcg1\t100\tpartial\t0.40\t0.50\t0\t0\t20\t40\t40\t"
                "20-59\told1\n"
                + "tx2\tg2\tcg2\t100\tmissing\t0.00\t0.10\t0\t0\t100\t100\t100\t"
                "\t\n"
                + "tx3\tg3\tcg3\t100\tfull\t1.00\t1.00\t1\t1\t0\t0\t0\t"
                "0-99\told3\n"
            )
            replay.write_text(
                header
                + "tx1\tg1\tcg1\t100\tpartial\t0.55\t0.65\t0\t0\t20\t25\t25\t"
                "20-74\tnew1\n"
                + "tx2\tg2\tcg2\t100\tpartial\t0.26\t0.30\t0\t0\t80\t80\t80\t"
                "80-99\tnew2\n"
                + "tx3\tg3\tcg3\t100\tpartial\t0.90\t0.95\t0\t1\t5\t5\t10\t"
                "5-94\tnew3\n"
            )
            selected.write_text(
                "candidate_id\tadded_bases\textension_bases\n"
                "rt1\t34\t\n"
                "rt2\t\t5\n"
            )
            summary = root / "summary.tsv"
            records = root / "records.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--baseline-per-transcript",
                    str(baseline),
                    "--replay-per-transcript",
                    str(replay),
                    "--selected",
                    str(selected),
                    "--out",
                    str(summary),
                    "--records-out",
                    str(records),
                    "--label",
                    "smoke",
                ],
                check=True,
            )

            row = read_tsv(summary)[0]
            self.assertEqual(row["label"], "smoke")
            self.assertEqual(row["selected_rows"], "2")
            self.assertEqual(row["selected_added_bases"], "39")
            self.assertEqual(row["transcripts"], "3")
            self.assertEqual(row["changed_transcripts"], "3")
            self.assertEqual(row["interval_improved_transcripts"], "2")
            self.assertEqual(row["interval_worsened_transcripts"], "1")
            self.assertEqual(row["kmer_improved_transcripts"], "2")
            self.assertEqual(row["kmer_worsened_transcripts"], "1")
            self.assertEqual(row["status_improved_transcripts"], "1")
            self.assertEqual(row["status_worsened_transcripts"], "1")
            self.assertEqual(row["terminal_gap_improved_transcripts"], "2")
            self.assertEqual(row["terminal_gap_worsened_transcripts"], "1")
            self.assertEqual(row["full_interval_before"], "1")
            self.assertEqual(row["full_interval_after"], "0")
            self.assertEqual(row["full_interval_delta"], "-1")
            self.assertEqual(row["interval_50_before"], "1")
            self.assertEqual(row["interval_50_after"], "2")
            self.assertEqual(row["interval_50_delta"], "1")
            self.assertEqual(row["interval_25_before"], "2")
            self.assertEqual(row["interval_25_after"], "3")
            self.assertEqual(row["interval_25_delta"], "1")
            self.assertEqual(row["max_interval_coverage_delta"], "0.260000")
            self.assertEqual(row["max_terminal_gap_improvement"], "40.000000")
            self.assertEqual(row["target_transcripts"], "1")
            self.assertEqual(row["target_changed_transcripts"], "1")
            self.assertEqual(row["target_interval_improved_transcripts"], "1")
            self.assertEqual(row["target_terminal_gap_improved_transcripts"], "1")
            self.assertEqual(row["target_interval_50_converted_transcripts"], "1")
            self.assertEqual(row["target_interval_25_converted_transcripts"], "0")
            self.assertEqual(row["target_completion_bucket_changed_transcripts"], "1")
            self.assertEqual(row["target_completion_bucket_resolved_transcripts"], "0")
            self.assertEqual(row["target_terminal_gap_delta_sum"], "-15.000000")
            self.assertEqual(row["target_uncovered_delta_sum"], "-15.000000")
            self.assertEqual(row["completion_hit_partial_transcripts_before"], "1")
            self.assertEqual(row["completion_hit_partial_transcripts_after"], "2")
            self.assertEqual(row["completion_hit_partial_transcripts_delta"], "1")
            self.assertEqual(row["completion_extend_transcripts_delta"], "1")
            self.assertEqual(row["completion_low_coverage_expand_transcripts_delta"], "0")

            delta_rows = read_tsv(records)
            self.assertEqual([row["transcript"] for row in delta_rows], ["tx2", "tx1", "tx3"])
            self.assertEqual(delta_rows[0]["status_delta"], "1")
            self.assertEqual(delta_rows[0]["interval_coverage_delta"], "0.260000")
            self.assertEqual(delta_rows[0]["interval_25_delta"], "1")
            self.assertEqual(delta_rows[1]["terminal_gap_delta"], "-15.000000")
            self.assertEqual(delta_rows[1]["completion_bucket_before"], "low_coverage_expand")
            self.assertEqual(delta_rows[1]["completion_bucket_after"], "terminal_extend")
            self.assertEqual(delta_rows[1]["target_partial"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
