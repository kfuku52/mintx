#!/usr/bin/env python3
"""Tests for probe_partial_terminal_pair_windows.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("probe_partial_terminal_pair_windows.py")


class ProbePartialTerminalPairWindowsTest(unittest.TestCase):
    def test_reports_left_exact_boundary_pair_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tsafe;calibration\tfull\tleft\t10\t"
                "rec1\t+\tleft_terminal_extend\t0.7\t0.8\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@r1/1\nTTTAAAATTT\n+\n##########\n")
            right.write_text("@r1/2\nGGGGTTTTGG\n+\n##########\n")
            out = root / "windows.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--label",
                    "seedA",
                    "--side",
                    "left",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--min-anchor",
                    "4",
                    "--max-anchor",
                    "4",
                    "--max-terminal-offset",
                    "2",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "terminal_pair_window_candidate")
            self.assertEqual(rows[0]["target_status"], "full")
            self.assertEqual(rows[0]["terminal_side"], "left")
            self.assertEqual(rows[0]["terminal_anchor_offset"], "0")
            self.assertEqual(rows[0]["boundary_kmer"], "AAAA")
            self.assertEqual(rows[0]["pair_support"], "1")
            self.assertEqual(rows[0]["exact_boundary_pair_support"], "1")
            self.assertEqual(rows[0]["window_pair_support_gain"], "0")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_pair_window_candidate_rows"], "1")
            self.assertEqual(summary_row["full_status_target_rows"], "1")
            self.assertEqual(summary_row["full_status_eligible_rows"], "1")
            self.assertEqual(summary_row["full_status_terminal_pair_window_candidate_rows"], "1")
            self.assertEqual(summary_row["safe_terminal_pair_window_candidate_rows"], "1")
            self.assertEqual(summary_row["left_terminal_pair_window_candidate_rows"], "1")
            self.assertEqual(summary_row["exact_boundary_pair_supported_rows"], "1")
            self.assertEqual(summary_row["full_status_exact_boundary_pair_supported_rows"], "1")

    def test_reports_right_window_only_pair_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=10\nAAAACCCCTT\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tregression_review\tright\t10\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@r1/1\nGGGCCCCAAA\n+\n##########\n")
            right.write_text("@r1/2\nTTTTGGGGTT\n+\n##########\n")
            out = root / "windows.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--label",
                    "seedA",
                    "--side",
                    "right",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--min-anchor",
                    "4",
                    "--max-anchor",
                    "4",
                    "--max-terminal-offset",
                    "2",
                    "--no-scan-revcomp-reads",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "terminal_pair_window_candidate")
            self.assertEqual(rows[0]["terminal_side"], "right")
            self.assertEqual(rows[0]["terminal_anchor_offset"], "2")
            self.assertEqual(rows[0]["boundary_kmer"], "CCCC")
            self.assertEqual(rows[0]["pair_support"], "1")
            self.assertEqual(rows[0]["exact_boundary_pair_support"], "0")
            self.assertEqual(rows[0]["window_pair_support_gain"], "1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_pair_window_candidate_rows"], "1")
            self.assertEqual(summary_row["window_only_pair_supported_rows"], "1")
            self.assertEqual(summary_row["right_terminal_pair_window_candidate_rows"], "1")

    def test_can_prefer_exact_boundary_over_stronger_internal_window(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=10\nAAAACCCCTT\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\t\tright\t10\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@exact/1\nGGGGCCTTAA\n+\n##########\n"
                "@internal1/1\nGGGCCCCAAA\n+\n##########\n"
                "@internal2/1\nTTTCCCCAAA\n+\n##########\n"
            )
            right.write_text(
                "@exact/2\nAACCGGTTAA\n+\n##########\n"
                "@internal1/2\nTTTTGGGGTT\n+\n##########\n"
                "@internal2/2\nTTTTGGGGTT\n+\n##########\n"
            )
            out = root / "windows.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--label",
                    "seedA",
                    "--side",
                    "right",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--min-anchor",
                    "4",
                    "--max-anchor",
                    "4",
                    "--max-terminal-offset",
                    "2",
                    "--prefer-exact-boundary",
                    "--no-scan-revcomp-reads",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "terminal_pair_window_candidate")
            self.assertEqual(rows[0]["terminal_anchor_offset"], "0")
            self.assertEqual(rows[0]["boundary_kmer"], "CCTT")
            self.assertEqual(rows[0]["pair_support"], "1")
            self.assertEqual(rows[0]["exact_boundary_pair_support"], "1")
            self.assertEqual(rows[0]["window_pair_support_gain"], "0")
            self.assertIn("CCCC", rows[0]["pair_support_profile"])
            profile_entries = rows[0]["pair_support_profile"].split(";")
            self.assertEqual(len(profile_entries), len(set(profile_entries)))

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["prefer_exact_boundary"], "true")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


if __name__ == "__main__":
    unittest.main()
