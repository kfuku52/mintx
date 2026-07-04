#!/usr/bin/env python3
"""Tests for summarize_terminal_branch_retention.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_branch_retention.py")


class SummarizeTerminalBranchRetentionTest(unittest.TestCase):
    def test_recommends_retains_and_extends_when_source_hits_are_preserved(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "applied.tsv"
            applied.write_text(
                applied_header()
                + applied_row(
                    bridge_id="bridge1",
                    output_record="branch1",
                    extension_bases=40,
                )
            )
            source = root / "source.per_record.tsv"
            source.write_text(per_record_header() + per_record_row("sourceA", "truth_contained", "tx1:10-80:+;tx2:20-90:+"))
            branch = root / "branch.per_record.tsv"
            branch.write_text(per_record_header() + per_record_row("branch1", "truth_contained", "tx1:10-120:+;tx2:20-130:+"))
            per_tx = root / "per_transcript.tsv"
            per_tx.write_text("transcript\tlength\n" "tx1\t150\n" "tx2\t160\n")
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--applied",
                    str(applied),
                    "--source-per-record",
                    str(source),
                    "--branch-per-record",
                    str(branch),
                    "--per-transcript",
                    str(per_tx),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["recommendation"], "branch_retains_and_extends")
            self.assertEqual(row["retained_source_hit_transcripts"], "tx1;tx2")
            self.assertEqual(row["lost_source_hit_transcripts"], "")
            self.assertEqual(row["retained_terminal_gap_improved_rows"], "2")
            self.assertEqual(row["min_retained_terminal_side_gap_delta"], "-40")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["rows_retaining_all_source_hits"], "1")
            self.assertEqual(summary_row["rows_branch_retains_and_extends"], "1")

    def test_rejects_branch_that_loses_source_isoform_hit(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "applied.tsv"
            applied.write_text(
                applied_header()
                + applied_row(
                    bridge_id="bridge1",
                    output_record="branch1",
                    extension_bases=40,
                )
            )
            source = root / "source.per_record.tsv"
            source.write_text(per_record_header() + per_record_row("sourceA", "truth_contained", "tx1:10-80:+;tx2:20-90:+"))
            branch = root / "branch.per_record.tsv"
            branch.write_text(per_record_header() + per_record_row("branch1", "truth_contained", "tx1:10-120:+"))
            per_tx = root / "per_transcript.tsv"
            per_tx.write_text("transcript\tlength\n" "tx1\t150\n" "tx2\t160\n")
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--applied",
                    str(applied),
                    "--source-per-record",
                    str(source),
                    "--branch-per-record",
                    str(branch),
                    "--per-transcript",
                    str(per_tx),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["recommendation"], "reject_loses_source_branch")
            self.assertEqual(row["retained_source_hit_transcripts"], "tx1")
            self.assertEqual(row["lost_source_hit_transcripts"], "tx2")
            self.assertEqual(row["source_retention_fraction"], "0.5")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["rows_losing_source_hits"], "1")
            self.assertEqual(summary_row["rows_reject_loses_source_branch"], "1")
            self.assertEqual(summary_row["unique_lost_transcripts"], "tx2")


def applied_header() -> str:
    return "\t".join(
        [
            "applied_id",
            "status",
            "bridge_id",
            "gene_id",
            "transcripts",
            "terminal_record",
            "terminal_side",
            "output_record",
            "selected_terminal_extension_bases",
            "branch_extension_bases",
            "candidate_bases",
        ]
    ) + "\n"


def applied_row(*, bridge_id: str, output_record: str, extension_bases: int) -> str:
    return "\t".join(
        [
            "1",
            "applied",
            bridge_id,
            "geneA",
            "tx1;tx2",
            "sourceA",
            "right",
            output_record,
            str(extension_bases),
            str(extension_bases),
            "120",
        ]
    ) + "\n"


def per_record_header() -> str:
    return "\t".join(
        [
            "record",
            "status",
            "truth_kmer_precision",
            "best_truth_kmer_transcript",
            "best_truth_kmer_coverage",
            "hits",
        ]
    ) + "\n"


def per_record_row(record: str, status: str, hits: str) -> str:
    return "\t".join([record, status, "1", "tx1", "0.5", hits]) + "\n"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
