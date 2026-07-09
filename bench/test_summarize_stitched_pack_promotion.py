#!/usr/bin/env python3
"""Tests for summarize_stitched_pack_promotion.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_stitched_pack_promotion.py")


class SummarizeStitchedPackPromotionTest(unittest.TestCase):
    def test_recommends_safe_single_record_gain(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            leaderboard = root / "leaderboard.tsv"
            safety = root / "safety.tsv"
            out = root / "promotion.tsv"
            write_leaderboard(leaderboard, candidate_single="0.70", candidate_records="1.2")
            write_safety(safety, gate_pass="1")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--leaderboard",
                    str(leaderboard),
                    "--baseline-label",
                    "baseline",
                    "--candidate-label",
                    "candidate",
                    "--safety-summary",
                    str(safety),
                    "--out",
                    str(out),
                    "--min-single-record-delta",
                    "0.05",
                ],
                check=True,
            )

            row = read_tsv(out)[0]

        self.assertEqual(row["promote"], "1")
        self.assertEqual(row["reasons"], "")
        self.assertEqual(row["delta_single_record_supported_tx"], "0.1")
        self.assertEqual(row["delta_records_per_supported_tx"], "-0.2")

    def test_rejects_failed_safety_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            leaderboard = root / "leaderboard.tsv"
            safety = root / "safety.tsv"
            out = root / "promotion.tsv"
            write_leaderboard(leaderboard, candidate_single="0.70", candidate_records="1.2")
            write_safety(safety, gate_pass="0")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--leaderboard",
                    str(leaderboard),
                    "--baseline-label",
                    "baseline",
                    "--candidate-label",
                    "candidate",
                    "--safety-summary",
                    str(safety),
                    "--out",
                    str(out),
                ],
                check=True,
            )

            row = read_tsv(out)[0]

        self.assertEqual(row["promote"], "0")
        self.assertIn("safety_gate_failed", row["reasons"])


def write_leaderboard(path: Path, candidate_single: str, candidate_records: str) -> None:
    fields = [
        "tool_label",
        "mean_eval_gene_isoform_coverage_hit_called_truth_transcript_recall",
        "mean_eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction",
        "mean_eval_gene_isoform_coverage_hit_mean_records_per_supported_transcript",
        "mean_eval_gene_isoform_coverage_hit_mean_extra_records_per_supported_transcript",
        "mean_eval_gene_isoform_coverage_hit_output_gene_group_purity",
        "mean_eval_gene_isoform_coverage_hit_truth_gene_split_rate",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerow(row("baseline", "1", "0.60", "1.4", "0.4", "1", "0"))
        writer.writerow(row("candidate", "1", candidate_single, candidate_records, "0.3", "1", "0"))


def row(
    label: str,
    complete: str,
    single: str,
    records: str,
    extra: str,
    purity: str,
    split: str,
) -> dict[str, str]:
    return {
        "tool_label": label,
        "mean_eval_gene_isoform_coverage_hit_called_truth_transcript_recall": complete,
        "mean_eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction": single,
        "mean_eval_gene_isoform_coverage_hit_mean_records_per_supported_transcript": records,
        "mean_eval_gene_isoform_coverage_hit_mean_extra_records_per_supported_transcript": extra,
        "mean_eval_gene_isoform_coverage_hit_output_gene_group_purity": purity,
        "mean_eval_gene_isoform_coverage_hit_truth_gene_split_rate": split,
    }


def write_safety(path: Path, gate_pass: str) -> None:
    fields = [
        "stitched_records",
        "kmer_multi_truth_gene_records",
        "kmer_multi_truth_gene_record_fraction",
        "mean_transcript_kmer_fraction_weighted",
        "gate_pass",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerow(
            {
                "stitched_records": "10",
                "kmer_multi_truth_gene_records": "0",
                "kmer_multi_truth_gene_record_fraction": "0",
                "mean_transcript_kmer_fraction_weighted": "0.95",
                "gate_pass": gate_pass,
            }
        )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
