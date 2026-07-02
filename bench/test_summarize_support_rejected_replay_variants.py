#!/usr/bin/env python3
"""Tests for summarize_support_rejected_replay_variants.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_support_rejected_replay_variants.py")


class SummarizeSupportRejectedReplayVariantsTest(unittest.TestCase):
    def test_recommends_best_safe_variant(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.eval.tsv"
            write_metric_tsv(
                baseline,
                {
                    "kmer_recall": "0.100000",
                    "mean_transcript_coverage": "0.200000",
                    "uncontained_contigs": "0",
                },
            )
            write_variant(
                root / "strict_local",
                selected_rows=1,
                added_bases=34,
                kmer_precision="1.0",
                kmer_recall="0.101000",
                mean_transcript_coverage="0.201000",
                uncontained_contigs="0",
                changed_transcripts=5,
                kmer_improved_transcripts=5,
                terminal_gap_delta_sum="-34.000000",
            )
            write_variant(
                root / "both_source_local",
                selected_rows=2,
                added_bases=60,
                kmer_precision="1.0",
                kmer_recall="0.103000",
                mean_transcript_coverage="0.204000",
                uncontained_contigs="0",
                changed_transcripts=8,
                kmer_improved_transcripts=8,
                terminal_gap_delta_sum="-60.000000",
            )
            write_variant(
                root / "unsafe",
                selected_rows=3,
                added_bases=90,
                kmer_precision="1.0",
                kmer_recall="0.105000",
                mean_transcript_coverage="0.206000",
                uncontained_contigs="1",
                changed_transcripts=10,
                kmer_improved_transcripts=10,
                terminal_gap_delta_sum="-90.000000",
            )
            out = root / "variants.tsv"
            recommendation = root / "recommendation.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"strict_local={root / 'strict_local'}",
                    f"both_source_local={root / 'both_source_local'}",
                    f"unsafe={root / 'unsafe'}",
                    "--baseline-eval",
                    str(baseline),
                    "--out",
                    str(out),
                    "--recommendation-out",
                    str(recommendation),
                    "--replay-arg",
                    "both_source_local=--side prefix,suffix",
                ],
                check=True,
            )

            rows = {row["variant"]: row for row in read_tsv(out)}
            self.assertEqual(rows["both_source_local"]["recommended"], "true")
            self.assertEqual(rows["both_source_local"]["recommendation_rank"], "1")
            self.assertEqual(rows["both_source_local"]["recommendation_status"], "recommended")
            self.assertEqual(rows["both_source_local"]["kmer_recall_delta"], "0.003000")
            self.assertEqual(
                rows["both_source_local"]["mean_transcript_coverage_delta"],
                "0.004000",
            )
            self.assertEqual(rows["both_source_local"]["replay_args"], "--side prefix,suffix")
            self.assertEqual(rows["strict_local"]["recommendation_rank"], "2")
            self.assertEqual(rows["strict_local"]["recommendation_status"], "passing")
            self.assertEqual(rows["unsafe"]["recommendation_status"], "rejected")
            self.assertEqual(
                rows["unsafe"]["recommendation_reason"],
                "uncontained_delta_above_max",
            )

            recommendation_rows = read_tsv(recommendation)
            self.assertEqual(len(recommendation_rows), 1)
            self.assertEqual(recommendation_rows[0]["variant"], "both_source_local")


def write_variant(
    path: Path,
    *,
    selected_rows: int,
    added_bases: int,
    kmer_precision: str,
    kmer_recall: str,
    mean_transcript_coverage: str,
    uncontained_contigs: str,
    changed_transcripts: int,
    kmer_improved_transcripts: int,
    terminal_gap_delta_sum: str,
) -> None:
    path.mkdir()
    write_tsv(
        path / "replay_summary.tsv",
        ["candidate_rows", "eligible_rows", "selected_rows", "added_bases"],
        [
            {
                "candidate_rows": "10",
                "eligible_rows": str(selected_rows),
                "selected_rows": str(selected_rows),
                "added_bases": str(added_bases),
            }
        ],
    )
    write_metric_tsv(
        path / "replay.eval.tsv",
        {
            "kmer_precision": kmer_precision,
            "kmer_recall": kmer_recall,
            "mean_transcript_coverage": mean_transcript_coverage,
            "uncontained_contigs": uncontained_contigs,
        },
    )
    write_tsv(
        path / "replay_delta_summary.tsv",
        [
            "changed_transcripts",
            "interval_improved_transcripts",
            "kmer_improved_transcripts",
            "terminal_gap_improved_transcripts",
            "terminal_gap_delta_sum",
            "full_interval_delta",
            "interval_75_delta",
            "interval_50_delta",
        ],
        [
            {
                "changed_transcripts": str(changed_transcripts),
                "interval_improved_transcripts": "1",
                "kmer_improved_transcripts": str(kmer_improved_transcripts),
                "terminal_gap_improved_transcripts": "1",
                "terminal_gap_delta_sum": terminal_gap_delta_sum,
                "full_interval_delta": "0",
                "interval_75_delta": "0",
                "interval_50_delta": "0",
            }
        ],
    )


def write_metric_tsv(path: Path, metrics: dict[str, str]) -> None:
    write_tsv(
        path,
        ["metric", "value"],
        [{"metric": metric, "value": value} for metric, value in metrics.items()],
    )


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
