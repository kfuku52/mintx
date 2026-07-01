#!/usr/bin/env python3
"""Tests for compare.py recall-failure summary helpers."""

from __future__ import annotations

import argparse
import csv
import tempfile
import unittest
from pathlib import Path

from bench import compare


class CompareRecallFailureSummaryTest(unittest.TestCase):
    def test_opportunity_request_enables_auto_summary(self) -> None:
        args = argparse.Namespace(
            recall_failure_summary=None,
            recall_failure_opportunity_out="auto",
            recall_failure_opportunity_plan_out=None,
        )

        self.assertEqual(compare.recall_failure_summary_output_value(args), "auto")

    def test_opportunity_plan_request_enables_auto_summary(self) -> None:
        args = argparse.Namespace(
            recall_failure_summary=None,
            recall_failure_opportunity_out=None,
            recall_failure_opportunity_plan_out="auto",
        )

        self.assertEqual(compare.recall_failure_summary_output_value(args), "auto")

    def test_run_recall_failure_summary_with_opportunities(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            per_transcript = root / "mintx.per_transcript.tsv"
            write_tsv(
                per_transcript,
                [
                    tx_row(
                        "terminal",
                        "0.85",
                        "0.86",
                        left_gap="120",
                        right_gap="5",
                        largest_gap="120",
                        uncovered="125",
                        intervals="120-995",
                    ),
                    tx_row(
                        "internal",
                        "0.70",
                        "0.95",
                        full_kmer="1",
                        largest_gap="300",
                        uncovered="300",
                        intervals="0-350;650-1000",
                    ),
                    tx_row("full", "1.0", "1.0", full_interval="1"),
                ],
            )
            args = argparse.Namespace(
                recall_failure_summary="auto",
                recall_failure_opportunity_out="auto",
                recall_failure_opportunity_plan_out="auto",
                recall_failure_full_threshold=0.9,
                recall_failure_near_margin=0.1,
                recall_failure_min_partial_coverage=0.5,
            )

            result = compare.run_recall_failure_summary(
                args,
                "mintx",
                root,
                per_transcript,
                None,
            )

            self.assertEqual(result["recall_failure_summary_status"], "ok")
            self.assertEqual(result["recall_failure_completion_hit_partial_transcripts"], "2")
            self.assertEqual(result["recall_failure_completion_extend_transcripts"], "1")
            self.assertEqual(result["recall_failure_completion_kmer_ordering_transcripts"], "1")
            self.assertTrue((root / "mintx.recall_failures.tsv").exists())
            opportunities = root / "mintx.partial_completion_opportunities.tsv"
            self.assertTrue(opportunities.exists())
            by_tx = {row["transcript"]: row for row in read_tsv(opportunities)}
            self.assertEqual(by_tx["terminal"]["completion_bucket"], "terminal_extend")
            self.assertEqual(by_tx["internal"]["completion_bucket"], "kmer_ordering")
            opportunity_plan = root / "mintx.partial_completion_plan.tsv"
            self.assertEqual(
                result["recall_failure_opportunity_plan"],
                str(opportunity_plan),
            )
            self.assertTrue(opportunity_plan.exists())
            plan_rows = read_tsv(opportunity_plan)
            self.assertEqual(plan_rows[0]["completion_bucket"], "terminal_extend")
            self.assertEqual(
                plan_rows[0]["candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertIn(
                "--opportunity-plan-out",
                result["recall_failure_summary_command"],
            )

    def test_run_recall_failure_summary_requires_per_transcript(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = argparse.Namespace(
                recall_failure_summary="auto",
                recall_failure_opportunity_out=None,
                recall_failure_opportunity_plan_out=None,
                recall_failure_full_threshold=0.9,
                recall_failure_near_margin=0.1,
                recall_failure_min_partial_coverage=0.5,
            )

            result = compare.run_recall_failure_summary(
                args,
                "mintx",
                root,
                root / "missing.tsv",
                None,
            )

            self.assertEqual(
                result["recall_failure_summary_status"], "missing_per_transcript"
            )
            self.assertTrue((root / "mintx.recall_failures.log").exists())


def tx_row(
    transcript: str,
    interval: str,
    kmer: str,
    *,
    full_interval: str = "0",
    full_kmer: str = "0",
    hits: str = "1",
    left_gap: str = "0",
    right_gap: str = "0",
    largest_gap: str = "0",
    uncovered: str = "0",
    intervals: str = "",
) -> dict[str, str]:
    return {
        "transcript": transcript,
        "gene_id": transcript,
        "copy_group": transcript,
        "expression_weight": "1",
        "fragment_count": "1",
        "length": "1000",
        "status": "full" if full_interval == "1" else "partial",
        "interval_coverage": interval,
        "kmer_coverage": kmer,
        "full_interval": full_interval,
        "full_kmer": full_kmer,
        "truth_contained_in_assembly": "0",
        "hit_contigs": hits,
        "uncovered_bases": uncovered,
        "left_gap_bases": left_gap,
        "right_gap_bases": right_gap,
        "largest_gap_bases": largest_gap,
        "covered_intervals": intervals,
        "hits": "",
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
