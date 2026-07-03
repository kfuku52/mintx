#!/usr/bin/env python3
"""Tests for select_partial_terminal_walk_candidates.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("select_partial_terminal_walk_candidates.py")


class SelectPartialTerminalWalkCandidatesTest(unittest.TestCase):
    def test_deduplicates_walk_candidates_by_extended_sequence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "extension_bases\tpath_min_edge_count\twalk_k\t"
                "terminal_walk_priority_score\n"
                "walk1\tseedA\tgene1\ttx1\tsafe;calibration\twalk_candidate\t"
                "right_terminal_extend\tright\t20\trec1\t6\t2\t21\t10\n"
                "walk2\tseedA\tgene1\ttx2\tregression_review\twalk_candidate\t"
                "right_terminal_extend\tright\t25\trec2\t6\t1\t21\t9\n"
                "walk3\tseedA\tgene1\ttx3\tcalibration\twalk_candidate\t"
                "right_terminal_extend\tright\t12\trec3\t4\t1\t21\t7\n"
            )
            fasta = root / "walks.fa"
            fasta.write_text(
                ">walk1 len=14\nAAAACCCCGGGGTT\n"
                ">walk2 len=14\nAAAACCCCGGGGTT\n"
                ">walk3 len=12\nTTTTCCCCAAAA\n"
            )
            out = root / "selected.tsv"
            summary = root / "summary.tsv"
            selected_fasta = root / "selected.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--candidates",
                    str(candidates),
                    "--candidate-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(selected_fasta),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["selected_id"], "selected_partial_terminal_walk_1")
            self.assertEqual(rows[0]["transcripts"], "tx1;tx2")
            self.assertEqual(rows[0]["guard_roles"], "safe;calibration;regression_review")
            self.assertEqual(rows[0]["source_candidate_ids"], "walk1;walk2")
            self.assertEqual(rows[0]["source_candidate_count"], "2")
            self.assertEqual(rows[0]["safe_rows"], "1")
            self.assertEqual(rows[0]["min_gap_bases"], "20")
            self.assertEqual(rows[0]["max_gap_bases"], "25")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["walk_candidate_rows"], "3")
            self.assertEqual(summary_row["candidate_sequences"], "2")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["duplicate_candidate_rows"], "1")
            self.assertEqual(summary_row["rejected_no_safe_sequences"], "1")

            fasta_rows = read_fasta(selected_fasta)
            self.assertEqual(fasta_rows[0][0].split()[0], "selected_partial_terminal_walk_1")
            self.assertEqual(fasta_rows[0][1], "AAAACCCCGGGGTT")

    def test_can_select_without_safe_requirement(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "extension_bases\tpath_min_edge_count\twalk_k\n"
                "walk1\tseedA\tgene1\ttx1\tregression_review\twalk_candidate\t"
                "right_terminal_extend\tright\t20\trec1\t6\t1\t21\n"
            )
            fasta = root / "walks.fa"
            fasta.write_text(">walk1 len=14\nAAAACCCCGGGGTT\n")
            out = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--candidates",
                    str(candidates),
                    "--candidate-fasta",
                    str(fasta),
                    "--min-safe-rows",
                    "0",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["guard_roles"], "regression_review")
            self.assertEqual(read_tsv(summary)[0]["selected_rows"], "1")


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
