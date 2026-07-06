#!/usr/bin/env python3
"""Tests for extract_partial_terminal_mate_sequences.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("extract_partial_terminal_mate_sequences.py")


class ExtractPartialTerminalMateSequencesTest(unittest.TestCase):
    def test_extracts_opposite_mate_from_terminal_anchor_pair(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\ttarget_status\tstatus\t"
                "terminal_side\tboundary_kmer\tpair_support\n"
                "pw1\tseedA\tgene1\ttx1\tsafe;calibration\tfull\t"
                "terminal_pair_window_candidate\tleft\tAAAAC\t2\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@p1/1\nTTTAAAACGG\n+\n##########\n"
                "@p2/1\nCCCCGTTTTT\n+\n##########\n"
            )
            right.write_text(
                "@p1/2\nGGGGCCCCGG\n+\n##########\n"
                "@p2/2\nAACCCCGGGG\n+\n##########\n"
            )
            out = root / "mates.tsv"
            summary = root / "summary.tsv"
            fasta = root / "mates.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-pair-windows",
                    str(windows),
                    "--label",
                    "seedA",
                    "--side",
                    "left",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--min-mate-bases",
                    "5",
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
            self.assertEqual(len(rows), 2)
            self.assertEqual({row["mate_sequence"] for row in rows}, {"GGGGCCCCGG", "AACCCCGGGG"})
            self.assertNotIn("TTTAAAACGG", {row["mate_sequence"] for row in rows})
            self.assertEqual({row["transcripts"] for row in rows}, {"tx1"})
            self.assertEqual({row["guard_roles"] for row in rows}, {"safe;calibration"})
            self.assertEqual({row["target_statuses"] for row in rows}, {"full"})

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "2")
            self.assertEqual(summary_row["full_status_candidate_rows"], "2")
            self.assertEqual(summary_row["safe_candidate_rows"], "2")
            self.assertEqual(summary_row["source_pair_count"], "2")

            fasta_rows = read_fasta(fasta)
            self.assertEqual(len(fasta_rows), 2)
            self.assertIn("target_statuses=full", fasta_rows[0][0])

    def test_rejects_groups_without_safe_rows_by_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_side\tboundary_kmer\tpair_support\n"
                "pw1\tseedA\tgene1\ttx1\tregression_review\t"
                "terminal_pair_window_candidate\tright\tAAAAC\t1\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@p1/1\nTTTAAAACGG\n+\n##########\n")
            right.write_text("@p1/2\nGGGGTTTTAA\n+\n##########\n")
            out = root / "mates.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-pair-windows",
                    str(windows),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--min-mate-bases",
                    "5",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out), [])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "0")
            self.assertEqual(summary_row["rejected_no_safe_groups"], "1")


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
