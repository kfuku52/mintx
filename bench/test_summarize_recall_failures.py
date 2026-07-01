#!/usr/bin/env python3
"""Tests for summarize_recall_failures.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_recall_failures.py")


class SummarizeRecallFailuresTest(unittest.TestCase):
    def test_classifies_transcript_and_record_failure_modes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            per_transcript = root / "per_transcript.tsv"
            per_record = root / "per_record.tsv"
            out = root / "summary.tsv"
            write_tsv(
                per_transcript,
                [
                    tx_row("full", "0.95", "0.95", full_interval="1", fragments="10", expr="2"),
                    tx_row(
                        "contained",
                        "0.40",
                        "0.40",
                        truth_contained="1",
                        fragments="20",
                        expr="1",
                    ),
                    tx_row(
                        "missing_fullk",
                        "0.00",
                        "0.93",
                        full_kmer="1",
                        hits="0",
                        left_gap="1000",
                        right_gap="1000",
                        largest_gap="1000",
                        fragments="30",
                        expr="1",
                    ),
                    tx_row(
                        "terminal_near",
                        "0.85",
                        "0.86",
                        left_gap="120",
                        right_gap="5",
                        largest_gap="120",
                        fragments="40",
                        expr="1",
                    ),
                    tx_row(
                        "internal_partial",
                        "0.70",
                        "0.72",
                        left_gap="20",
                        right_gap="30",
                        largest_gap="80",
                        fragments="50",
                        expr="1",
                    ),
                    tx_row(
                        "low_hit",
                        "0.20",
                        "0.30",
                        left_gap="400",
                        right_gap="400",
                        largest_gap="400",
                        fragments="60",
                        expr="1",
                    ),
                ],
            )
            write_tsv(
                per_record,
                [
                    rec_row("truth_contained"),
                    rec_row("uncontained", novel="3", truth_supported="0", multi_gene="1"),
                    rec_row("uncontained", novel="0", truth_supported="1", multi_copy="1", copy_ambig="1"),
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case",
                    f"case1:{per_transcript}:{per_record}",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["label"], "case1")
            self.assertEqual(row["transcripts"], "6")
            self.assertEqual(row["full_or_contained_transcripts"], "2")
            self.assertEqual(row["full_or_contained_recall"], "0.333333333333")
            self.assertEqual(row["full_interval_transcripts"], "1")
            self.assertEqual(row["truth_contained_transcripts"], "1")
            self.assertEqual(row["full_kmer_not_full_or_contained"], "1")
            self.assertEqual(row["missing_full_kmer_transcripts"], "1")
            self.assertEqual(row["terminal_near_miss_transcripts"], "1")
            self.assertEqual(row["terminal_near_miss_left_transcripts"], "1")
            self.assertEqual(row["terminal_near_miss_right_transcripts"], "0")
            self.assertEqual(row["terminal_near_miss_both_transcripts"], "0")
            self.assertEqual(row["terminal_truncation_transcripts"], "1")
            self.assertEqual(row["terminal_truncation_left_transcripts"], "1")
            self.assertEqual(row["terminal_truncation_right_transcripts"], "0")
            self.assertEqual(row["terminal_truncation_both_transcripts"], "0")
            self.assertEqual(row["internal_or_mixed_partial_transcripts"], "1")
            self.assertEqual(row["low_coverage_hit_transcripts"], "1")
            self.assertEqual(row["completion_hit_partial_transcripts"], "3")
            self.assertEqual(row["completion_high_coverage_partial_transcripts"], "2")
            self.assertEqual(row["completion_near_full_partial_transcripts"], "1")
            self.assertEqual(row["completion_extend_transcripts"], "1")
            self.assertEqual(row["completion_extend_left_transcripts"], "1")
            self.assertEqual(row["completion_stitch_bridge_transcripts"], "1")
            self.assertEqual(row["completion_missing_sequence_transcripts"], "3")
            self.assertEqual(row["completion_low_coverage_expand_transcripts"], "1")
            self.assertEqual(row["completion_no_hit_full_kmer_transcripts"], "1")
            self.assertEqual(row["fragment_weighted_full_or_contained_recall"], "0.142857142857")
            self.assertEqual(row["expression_weighted_full_or_contained_recall"], "0.428571428571")
            self.assertEqual(row["records"], "3")
            self.assertEqual(row["record_uncontained"], "2")
            self.assertEqual(row["record_uncontained_novel_kmer"], "1")
            self.assertEqual(row["record_uncontained_truth_kmer_supported"], "1")
            self.assertEqual(row["record_kmer_multi_gene"], "1")
            self.assertEqual(row["record_kmer_multi_copy_group"], "1")
            self.assertEqual(row["record_copy_ambiguous"], "1")

    def test_accepts_case_without_per_record(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            per_transcript = root / "per_transcript.tsv"
            out = root / "summary.tsv"
            write_tsv(per_transcript, [tx_row("full", "1.0", "1.0", full_interval="1")])

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case",
                    f"case2:{per_transcript}",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["full_or_contained_recall"], "1")
            self.assertEqual(row["records"], "")

    def test_splits_terminal_truncations_by_gap_side(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            per_transcript = root / "per_transcript.tsv"
            out = root / "summary.tsv"
            write_tsv(
                per_transcript,
                [
                    tx_row("left", "0.70", "0.72", left_gap="90", right_gap="10", largest_gap="90"),
                    tx_row("right", "0.70", "0.72", left_gap="10", right_gap="90", largest_gap="90"),
                    tx_row("both", "0.70", "0.72", left_gap="90", right_gap="90", largest_gap="90"),
                    tx_row("internal", "0.70", "0.72", left_gap="10", right_gap="20", largest_gap="80"),
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case",
                    f"case3:{per_transcript}",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["terminal_truncation_transcripts"], "3")
            self.assertEqual(row["terminal_truncation_left_transcripts"], "1")
            self.assertEqual(row["terminal_truncation_right_transcripts"], "1")
            self.assertEqual(row["terminal_truncation_both_transcripts"], "1")
            self.assertEqual(row["internal_or_mixed_partial_transcripts"], "1")

    def test_writes_completion_opportunities(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            per_transcript = root / "per_transcript.tsv"
            out = root / "summary.tsv"
            opportunities = root / "opportunities.tsv"
            opportunity_plan = root / "opportunity_plan.tsv"
            write_tsv(
                per_transcript,
                [
                    tx_row(
                        "left_terminal",
                        "0.85",
                        "0.86",
                        left_gap="120",
                        right_gap="5",
                        largest_gap="120",
                        length="1000",
                        uncovered="125",
                        intervals="120-995",
                    ),
                    tx_row(
                        "internal_kmer_full",
                        "0.70",
                        "0.95",
                        full_kmer="1",
                        left_gap="0",
                        right_gap="0",
                        largest_gap="300",
                        length="1000",
                        uncovered="300",
                        intervals="0-350;650-1000",
                    ),
                    tx_row(
                        "mixed",
                        "0.70",
                        "0.72",
                        left_gap="20",
                        right_gap="30",
                        largest_gap="80",
                        length="1000",
                        uncovered="130",
                        intervals="20-500;580-970",
                    ),
                    tx_row(
                        "missing_kmer_full",
                        "0.00",
                        "0.93",
                        full_kmer="1",
                        hits="0",
                        length="1000",
                        uncovered="1000",
                    ),
                    tx_row("full", "1.0", "1.0", full_interval="1"),
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case",
                    f"case4:{per_transcript}",
                    "--out",
                    str(out),
                    "--opportunity-out",
                    str(opportunities),
                    "--opportunity-plan-out",
                    str(opportunity_plan),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["completion_hit_partial_transcripts"], "3")
            self.assertEqual(row["completion_near_full_partial_transcripts"], "1")
            self.assertEqual(row["completion_kmer_ordering_transcripts"], "1")
            self.assertEqual(row["completion_extend_then_stitch_transcripts"], "1")
            self.assertEqual(row["completion_stitch_bridge_transcripts"], "2")
            self.assertEqual(row["completion_residual_gap_bases"], "555")
            self.assertEqual(row["completion_terminal_gap_bases"], "175")
            self.assertEqual(row["completion_internal_gap_bases"], "380")
            self.assertEqual(row["completion_mean_residual_gap_bases"], "185")

            by_tx = {row["transcript"]: row for row in read_tsv(opportunities)}
            self.assertNotIn("full", by_tx)
            self.assertEqual(by_tx["left_terminal"]["completion_bucket"], "terminal_extend")
            self.assertEqual(by_tx["left_terminal"]["high_coverage_partial"], "1")
            self.assertEqual(by_tx["left_terminal"]["near_full_partial"], "1")
            self.assertEqual(
                by_tx["left_terminal"]["primary_completion_action"], "extend_left"
            )
            self.assertEqual(by_tx["left_terminal"]["missing_side"], "left")
            self.assertEqual(by_tx["internal_kmer_full"]["completion_bucket"], "kmer_ordering")
            self.assertEqual(
                by_tx["internal_kmer_full"]["primary_completion_action"],
                "stitch_or_bridge_kmer_ordering",
            )
            self.assertEqual(by_tx["mixed"]["completion_bucket"], "terminal_extend_then_stitch")
            self.assertEqual(by_tx["mixed"]["missing_side"], "mixed")
            self.assertEqual(by_tx["mixed"]["internal_gap_bases"], "80")
            self.assertEqual(by_tx["missing_kmer_full"]["completion_bucket"], "no_hit_kmer_full")

            plan_rows = read_tsv(opportunity_plan)
            self.assertEqual(len(plan_rows), 4)
            self.assertEqual(
                [row["completion_bucket"] for row in plan_rows],
                [
                    "terminal_extend",
                    "terminal_extend_then_stitch",
                    "kmer_ordering",
                    "no_hit_kmer_full",
                ],
            )
            terminal = plan_rows[0]
            self.assertEqual(terminal["priority_rank"], "1")
            self.assertEqual(terminal["completion_family"], "extend")
            self.assertEqual(terminal["missing_side"], "left")
            self.assertEqual(terminal["transcripts"], "1")
            self.assertEqual(terminal["near_full_partial_transcripts"], "1")
            self.assertEqual(terminal["total_terminal_gap_bases"], "125")
            self.assertEqual(
                terminal["backlog_metric"],
                "recall_failure_completion_extend_transcripts",
            )
            self.assertEqual(
                terminal["candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                terminal["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(terminal["suggested_next_step"], "source_terminal_extend")
            mixed = plan_rows[1]
            self.assertEqual(mixed["completion_family"], "extend_then_stitch")
            self.assertEqual(mixed["total_internal_gap_bases"], "80")
            self.assertEqual(mixed["mean_interval_coverage"], "0.7")


def tx_row(
    transcript: str,
    interval: str,
    kmer: str,
    *,
    full_interval: str = "0",
    full_kmer: str = "0",
    truth_contained: str = "0",
    hits: str = "1",
    left_gap: str = "0",
    right_gap: str = "0",
    largest_gap: str = "0",
    fragments: str = "1",
    expr: str = "1",
    length: str = "",
    uncovered: str = "",
    intervals: str = "",
    hits_detail: str = "",
) -> dict[str, str]:
    return {
        "transcript": transcript,
        "gene_id": transcript,
        "copy_group": transcript,
        "expression_weight": expr,
        "fragment_count": fragments,
        "length": length,
        "status": "full" if full_interval == "1" else ("partial" if hits != "0" else "missing"),
        "interval_coverage": interval,
        "kmer_coverage": kmer,
        "full_interval": full_interval,
        "full_kmer": full_kmer,
        "truth_contained_in_assembly": truth_contained,
        "hit_contigs": hits,
        "uncovered_bases": uncovered,
        "left_gap_bases": left_gap,
        "right_gap_bases": right_gap,
        "largest_gap_bases": largest_gap,
        "covered_intervals": intervals,
        "hits": hits_detail,
    }


def rec_row(
    status: str,
    *,
    novel: str = "0",
    truth_supported: str = "0",
    multi_gene: str = "0",
    multi_copy: str = "0",
    copy_ambig: str = "0",
) -> dict[str, str]:
    return {
        "record": status,
        "status": status,
        "novel_kmers": novel,
        "uncontained_truth_kmer_supported": truth_supported,
        "kmer_multi_gene": multi_gene,
        "kmer_multi_copy_group": multi_copy,
        "copy_ambiguous": copy_ambig,
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
