#!/usr/bin/env python3
"""Tests for materialize_partial_terminal_stitches.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_partial_terminal_stitches.py")


class MaterializePartialTerminalStitchesTest(unittest.TestCase):
    def test_materializes_ordered_record_and_extension_parts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=8\n"
                "AAAACCCC\n"
                ">right len=8\n"
                "CCCCGGGG\n"
            )
            extensions = root / "extensions.tsv"
            extensions.write_text(
                "candidate_id\tstatus\tterminal_side\tterminal_record\t"
                "extension_sequence\n"
                "ext1\tcandidate\tright\tright\tTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\ttranscripts\tstitch_parts\t"
                "min_overlap_bases\n"
                "sel1\tseedA\tgene1\ttx1\trecord:left;extension:ext1\t4\n"
            )
            out = root / "stitched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(extensions),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            records = read_fasta(out)
            self.assertEqual(records[-1][0].split()[0], "partial_terminal_stitch_1")
            self.assertEqual(records[-1][1], "AAAACCCCGGGGTT")

            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["overlap_profile"], "4")
            self.assertEqual(applied_row["min_observed_overlap"], "4")
            self.assertEqual(applied_row["stitched_len"], "14")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["added_records"], "1")

    def test_rejects_short_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "TTTTGGGG\n"
            )
            extensions = root / "extensions.tsv"
            extensions.write_text(
                "candidate_id\tstatus\tterminal_side\tterminal_record\t"
                "extension_sequence\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\ttranscripts\tstitch_parts\t"
                "min_overlap_bases\n"
                "sel1\tseedA\tgene1\ttx1\trecord:left;record:right\t3\n"
            )
            out = root / "stitched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(extensions),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "short_overlap")
            self.assertIn("overlap_below_min", applied_row["reject_reason"])
            self.assertEqual(read_tsv(summary)[0]["short_overlap_rows"], "1")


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
