#!/usr/bin/env python3
"""Tests for select_partial_internal_bridge_candidates.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("select_partial_internal_bridge_candidates.py")


class SelectPartialInternalBridgeCandidatesTest(unittest.TestCase):
    def test_selects_gap_consistent_safe_read_pair_supported_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=8 path=a\n"
                "AAAACCCC\n"
                ">right len=8 path=b\n"
                "GGGGTTTT\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tanchor_bases\tgap_bases\tbridge_bases\t"
                "bridge_sequence\tread_support\tpair_support\n"
                "c1\tseedA\tgene1\ttx1\tsafe;calibration\tcandidate\tleft\tright\t"
                "8\t2\t2\tTT\t2\t1\n"
                "c2\tseedA\tgene1\ttx2\tregression_review\tcandidate\tleft\tright\t"
                "8\t2\t2\tTT\t2\t1\n"
                "c3\tseedA\tgene1\ttx3\tcalibration\tcandidate\tleft\tright\t"
                "8\t2\t5\tTTAAA\t4\t2\n"
            )
            out = root / "selected.tsv"
            summary = root / "summary.tsv"
            fasta = root / "selected.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--candidates",
                    str(candidates),
                    "--component-fasta",
                    str(component),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(fasta),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["bridge_sequence"], "TT")
            self.assertEqual(rows[0]["safe_rows"], "1")
            self.assertEqual(rows[0]["regression_review_rows"], "1")
            self.assertEqual(rows[0]["transcripts"], "tx1;tx2")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "3")
            self.assertEqual(summary_row["candidate_groups"], "2")
            self.assertEqual(summary_row["selected_groups"], "1")
            self.assertEqual(summary_row["gap_consistent_groups"], "1")

            fasta_rows = read_fasta(fasta)
            self.assertEqual(fasta_rows[0][1], "AAAACCCCTTGGGGTTTT")

    def test_requires_safe_role_by_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tanchor_bases\tgap_bases\tbridge_bases\t"
                "bridge_sequence\tread_support\tpair_support\n"
                "c1\tseedA\tgene1\ttx1\tcalibration\tcandidate\tleft\tright\t"
                "8\t2\t2\tTT\t2\t1\n"
            )
            out = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--candidates",
                    str(candidates),
                    "--component-fasta",
                    str(component),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out), [])
            self.assertEqual(read_tsv(summary)[0]["selected_groups"], "0")

    def test_short_gap_consistent_rescue_can_bypass_safe_and_pair_gates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tanchor_bases\tgap_bases\tbridge_bases\t"
                "bridge_sequence\tread_support\tpair_support\n"
                "c1\tseedA\tgene1\ttx1\t\tcandidate\tleft\tright\t"
                "8\t4\t4\tTTAA\t2\t0\n"
            )
            out = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--candidates",
                    str(candidates),
                    "--component-fasta",
                    str(component),
                    "--min-pair-support",
                    "1",
                    "--max-gap-consistent-short-bridge-bases",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["selection_mode"], "gap_consistent_short_rescue")
            self.assertIn("short_exact_gap_rescue", rows[0]["selection_reason"])

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_groups"], "1")
            self.assertEqual(summary_row["selected_safe_groups"], "0")
            self.assertEqual(summary_row["gap_consistent_short_groups"], "1")
            self.assertEqual(summary_row["selected_gap_consistent_short_groups"], "1")
            self.assertEqual(summary_row["max_gap_consistent_short_bridge_bases"], "4")

    def test_short_gap_consistent_rescue_rejects_over_cap_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tanchor_bases\tgap_bases\tbridge_bases\t"
                "bridge_sequence\tread_support\tpair_support\n"
                "c1\tseedA\tgene1\ttx1\t\tcandidate\tleft\tright\t"
                "8\t6\t6\tTTAACC\t2\t0\n"
            )
            out = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--candidates",
                    str(candidates),
                    "--component-fasta",
                    str(component),
                    "--min-pair-support",
                    "1",
                    "--max-gap-consistent-short-bridge-bases",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out), [])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["gap_consistent_short_groups"], "0")
            self.assertEqual(summary_row["selected_gap_consistent_short_groups"], "0")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    header = ""
    parts = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith(">"):
                if header:
                    records.append((header, "".join(parts)))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header:
        records.append((header, "".join(parts)))
    return records


if __name__ == "__main__":
    unittest.main()
