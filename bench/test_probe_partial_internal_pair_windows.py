#!/usr/bin/env python3
"""Tests for probe_partial_internal_pair_windows.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("probe_partial_internal_pair_windows.py")


class ProbePartialInternalPairWindowsTest(unittest.TestCase):
    def test_reports_exact_boundary_pair_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=8 path=a\n"
                "AAAACCCC\n"
                ">right len=8 path=b\n"
                "GGGGTTTT\n"
            )
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tgap_rank\tgap_bases\t"
                "left_record\tright_record\tleft_orientation\tright_orientation\t"
                "bridge_action\tinterval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tsafe;calibration\t1\t100\tleft\tright\t+\t+\t"
                "bridge_internal_gap\t0.7\t0.8\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@r1/1\nTTTCCCCAAA\n+\n##########\n")
            right.write_text("@r1/2\nAAAGGGGTTT\n+\n##########\n")
            out = root / "windows.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--bridge-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--label",
                    "seedA",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--min-anchor",
                    "4",
                    "--max-anchor",
                    "4",
                    "--max-left-offset",
                    "2",
                    "--max-right-offset",
                    "2",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "pair_window_candidate")
            self.assertEqual(rows[0]["left_anchor_offset"], "0")
            self.assertEqual(rows[0]["right_anchor_offset"], "0")
            self.assertEqual(rows[0]["pair_support"], "1")
            self.assertEqual(rows[0]["exact_boundary_pair_support"], "1")
            self.assertEqual(rows[0]["window_pair_support_gain"], "0")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["pair_window_candidate_rows"], "1")
            self.assertEqual(summary_row["exact_boundary_pair_supported_rows"], "1")
            self.assertEqual(summary_row["window_only_pair_supported_rows"], "0")

    def test_reports_window_only_pair_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=10 path=a\n"
                "AAAACCCCTT\n"
                ">right len=10 path=b\n"
                "TTAAAAGGGG\n"
            )
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tgap_rank\tgap_bases\t"
                "left_record\tright_record\tleft_orientation\tright_orientation\t"
                "bridge_action\tinterval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tsafe\t1\t100\tleft\tright\t+\t+\t"
                "bridge_internal_gap\t0.7\t0.8\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@r1/1\nTTTCCCCAAA\n+\n##########\n")
            right.write_text("@r1/2\nGGGAAAATTT\n+\n##########\n")
            out = root / "windows.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--bridge-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--label",
                    "seedA",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--min-anchor",
                    "4",
                    "--max-anchor",
                    "4",
                    "--max-left-offset",
                    "4",
                    "--max-right-offset",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "pair_window_candidate")
            self.assertEqual(rows[0]["left_anchor_offset"], "2")
            self.assertEqual(rows[0]["right_anchor_offset"], "2")
            self.assertEqual(rows[0]["pair_support"], "1")
            self.assertEqual(rows[0]["exact_boundary_pair_support"], "0")
            self.assertEqual(rows[0]["window_pair_support_gain"], "1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["safe_pair_window_candidate_rows"], "1")
            self.assertEqual(summary_row["window_only_pair_supported_rows"], "1")

    def test_can_emit_multiple_ranked_windows_per_target(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=10 path=a\n"
                "AAAACCCCTT\n"
                ">right len=10 path=b\n"
                "TTAAAAGGGG\n"
            )
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tgap_rank\tgap_bases\t"
                "left_record\tright_record\tleft_orientation\tright_orientation\t"
                "bridge_action\tinterval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tsafe\t1\t100\tleft\tright\t+\t+\t"
                "bridge_internal_gap\t0.7\t0.8\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@r1/1\nTTTCCCCAAA\n+\n##########\n")
            right.write_text("@r1/2\nGGGAAAATTT\n+\n##########\n")
            out = root / "windows.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--bridge-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--label",
                    "seedA",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--min-anchor",
                    "3",
                    "--max-anchor",
                    "4",
                    "--max-left-offset",
                    "4",
                    "--max-right-offset",
                    "4",
                    "--max-windows-per-target",
                    "2",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 2)
            self.assertEqual([row["window_rank"] for row in rows], ["1", "2"])
            self.assertEqual(rows[0]["anchor_bases"], "4")
            self.assertEqual(rows[1]["anchor_bases"], "3")
            self.assertEqual(rows[0]["source_target_row"], rows[1]["source_target_row"])

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["pair_window_candidate_rows"], "2")
            self.assertEqual(summary_row["max_windows_per_target"], "2")

    def test_probes_reverse_oriented_left_record_in_transcript_order(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=8 path=a\n"
                "GGGGTTTT\n"
                ">right len=8 path=b\n"
                "GGGGTTTT\n"
            )
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tgap_rank\tgap_bases\t"
                "left_record\tright_record\tleft_orientation\tright_orientation\t"
                "bridge_action\tinterval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tsafe\t1\t100\tleft\tright\t-\t+\t"
                "bridge_internal_gap_orientation_conflict\t0.7\t0.8\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@r1/1\nTTTCCCCAAA\n+\n##########\n")
            right.write_text("@r1/2\nAAAGGGGTTT\n+\n##########\n")
            out = root / "windows.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--bridge-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--label",
                    "seedA",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--min-anchor",
                    "4",
                    "--max-anchor",
                    "4",
                    "--max-left-offset",
                    "2",
                    "--max-right-offset",
                    "2",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "pair_window_candidate")
            self.assertEqual(row["left_orientation"], "-")
            self.assertEqual(row["right_orientation"], "+")
            self.assertEqual(row["left_anchor_offset"], "0")
            self.assertEqual(row["right_anchor_offset"], "0")
            self.assertEqual(row["pair_support"], "1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["unsupported_orientation_rows"], "0")
            self.assertEqual(summary_row["pair_window_candidate_rows"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


if __name__ == "__main__":
    unittest.main()
