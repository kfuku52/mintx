#!/usr/bin/env python3
"""Tests for materialize_partial_terminal_mate_chains.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_partial_terminal_mate_chains.py")


class MaterializePartialTerminalMateChainsTest(unittest.TestCase):
    def test_materializes_reciprocal_best_chain_and_singleton(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "mates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscripts\tguard_roles\ttarget_statuses\tstatus\t"
                "mate_sequence\n"
                "m1\tseedA\tgene1\ttx1\tsafe\tfull\tmate_sequence_candidate\tAAAACCCC\n"
                "m2\tseedA\tgene1\ttx1\tcalibration\tfull\tmate_sequence_candidate\tCCCCGGGG\n"
                "m3\tseedA\tgene1\ttx1\tregression_review\tpartial\tmate_sequence_candidate\tGGGGTTTT\n"
                "m4\tseedA\tgene1\ttx2\tsafe\tpartial\tmate_sequence_candidate\tACACACAC\n"
            )
            fasta = root / "mates.fa"
            fasta.write_text(
                ">m1\nAAAACCCC\n"
                ">m2\nCCCCGGGG\n"
                ">m3\nGGGGTTTT\n"
                ">m4\nACACACAC\n"
            )
            out = root / "chains.tsv"
            summary = root / "summary.tsv"
            chain_fasta = root / "chains.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--candidates",
                    str(candidates),
                    "--candidate-fasta",
                    str(fasta),
                    "--min-overlap",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(chain_fasta),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual([row["status"] for row in rows], ["chained", "unchained"])
            self.assertEqual(rows[0]["source_candidate_ids"], "m1;m2;m3")
            self.assertEqual(rows[0]["overlap_profile"], "4;4")
            self.assertEqual(rows[0]["chain_bases"], "16")
            self.assertEqual(rows[0]["compacted_bases"], "8")
            self.assertEqual(rows[0]["guard_roles"], "safe;calibration;regression_review")
            self.assertEqual(rows[0]["target_statuses"], "full;partial")
            self.assertEqual(rows[1]["source_candidate_ids"], "m4")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["input_candidate_rows"], "4")
            self.assertEqual(summary_row["selected_edges"], "2")
            self.assertEqual(summary_row["selected_chain_rows"], "1")
            self.assertEqual(summary_row["unchained_rows"], "1")
            self.assertEqual(summary_row["output_records"], "2")
            self.assertEqual(summary_row["full_status_output_records"], "1")

            fasta_rows = read_fasta(chain_fasta)
            self.assertEqual(fasta_rows[0][1], "AAAACCCCGGGGTTTT")
            self.assertIn("target_statuses=full;partial", fasta_rows[0][0])
            self.assertEqual(fasta_rows[1][1], "ACACACAC")

    def test_ignores_non_candidate_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "mates.tsv"
            candidates.write_text(
                "candidate_id\tstatus\tlabel\tgene_id\ttranscripts\tguard_roles\n"
                "m1\tmate_sequence_candidate\tseedA\tgene1\ttx1\tsafe\n"
                "m2\trejected\tseedA\tgene1\ttx1\tsafe\n"
            )
            fasta = root / "mates.fa"
            fasta.write_text(">m1\nAAAACCCC\n>m2\nCCCCGGGG\n")
            out = root / "chains.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--candidates",
                    str(candidates),
                    "--candidate-fasta",
                    str(fasta),
                    "--min-overlap",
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
            self.assertEqual(rows[0]["status"], "unchained")
            self.assertEqual(rows[0]["source_candidate_ids"], "m1")
            self.assertEqual(read_tsv(summary)[0]["input_candidate_rows"], "1")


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
