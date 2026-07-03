#!/usr/bin/env python3
"""Tests for probe_partial_internal_bridges.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("probe_partial_internal_bridges.py")


class ProbePartialInternalBridgesTest(unittest.TestCase):
    def test_recovers_read_spanning_bridge_sequence(self) -> None:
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
                "seedA\tgene1\ttx1\tsafe;calibration\t1\t2\tleft\tright\t+\t+\t"
                "bridge_internal_gap\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "@r1\n"
                "TTTACCCCTTGGGGAAA\n"
                "+\n"
                "#################\n"
            )
            out = root / "candidates.tsv"
            summary = root / "summary.tsv"
            fasta = root / "bridged.fa"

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
                    str(reads),
                    "--min-anchor",
                    "4",
                    "--max-anchor",
                    "4",
                    "--max-bridge-bases",
                    "8",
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
            self.assertEqual(rows[0]["status"], "candidate")
            self.assertEqual(rows[0]["bridge_sequence"], "TT")
            self.assertEqual(rows[0]["read_support"], "1")
            self.assertEqual(rows[0]["bridged_len"], "18")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["selected_safe_rows"], "1")
            self.assertEqual(summary_row["top_transcript"], "tx1")

            fasta_rows = read_fasta(fasta)
            self.assertEqual(fasta_rows[0][1], "AAAACCCCTTGGGGTTTT")

    def test_reports_pair_support_without_sequence_candidate(self) -> None:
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
                "seedA\tgene1\ttx1\tregression_review\t1\t100\tleft\tright\t+\t+\t"
                "bridge_internal_gap\t0.7\t0.8\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@r1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@r1/2\nGGGGTTTT\n+\n########\n")
            out = root / "candidates.tsv"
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
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "pair_supported_no_sequence")
            self.assertEqual(rows[0]["pair_support"], "1")
            self.assertEqual(rows[0]["read_support"], "0")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "0")
            self.assertEqual(summary_row["pair_supported_rows"], "1")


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
