#!/usr/bin/env python3
"""Tests for summarize_mate_union_replay_ablation.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_mate_union_replay_ablation.py")


class SummarizeMateUnionReplayAblationTest(unittest.TestCase):
    def test_summarizes_replay_deltas_and_stage_counts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [
                    {
                        "tool": "mintx",
                        "status": "ok",
                        "seconds": "1.25",
                        "peak_rss_bytes": str(32 * 1024 * 1024),
                        "eval_full_interval_or_truth_contained_recall": "0.50",
                        "eval_partial_or_full_transcript_recall": "0.84",
                        "eval_mean_transcript_coverage": "0.65",
                        "eval_kmer_precision": "0.99",
                        "eval_uncontained_contigs": "21",
                        "eval_path_chimeric_rate": "0.20",
                        "read_terminal_mate_union_rescue_replay_eval_full_interval_or_truth_contained_recall": "0.52",
                        "read_terminal_mate_union_rescue_replay_eval_partial_or_full_transcript_recall": "0.80",
                        "read_terminal_mate_union_rescue_replay_eval_mean_transcript_coverage": "0.66",
                        "read_terminal_mate_union_rescue_replay_eval_kmer_precision": "0.98",
                        "read_terminal_mate_union_rescue_replay_eval_uncontained_contigs": "27",
                        "read_terminal_mate_union_rescue_replay_eval_path_chimeric_rate": "0.27",
                        "read_terminal_mate_union_rescue_replay_as_assembly_gate_status": "failed_partial_or_full_delta",
                        "read_terminal_mate_union_rescue_replay_as_assembly": "false",
                        "read_terminal_mate_union_rescue_replay_appended_records": "0",
                        "read_terminal_mate_union_rescue_replay_input_assembly_stitched_records": "7",
                        "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_records": "70",
                        "read_terminal_mate_union_rescue_replay_contained_output_pruned_records": "0",
                    }
                ],
            )
            out = root / "ablation.tsv"
            md = root / "ablation.md"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--variant",
                    f"default={summary}",
                    "--out",
                    str(out),
                    "--markdown-out",
                    str(md),
                ],
                check=True,
            )

            [row] = read_tsv(out)
            self.assertEqual(row["label"], "default")
            self.assertEqual(row["peak_rss_mib"], "32")
            self.assertEqual(row["delta_full_plus"], "0.02")
            self.assertEqual(row["delta_partial_or_full"], "-0.04")
            self.assertEqual(row["delta_uncontained"], "6")
            self.assertEqual(row["input_assembly_stitched_records"], "7")
            self.assertEqual(row["terminal_kmer_extend_records"], "70")
            self.assertIn("failed_partial_or_full_delta", md.read_text())


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
