#!/usr/bin/env python3
"""Tests for probe_read_terminal_mate_unions.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("probe_read_terminal_mate_unions.py")


class ProbeReadTerminalMateUnionsTest(unittest.TestCase):
    def test_writes_terminal_overlap_union_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "applied.tsv"
            applied.write_text(
                "record_idx\trecord_path\tcomponent_id\tstep\tside\t"
                "sequence_after_max_same_component_shared_record_idx\t"
                "sequence_after_max_same_component_shared_record_path\t"
                "sequence_after_max_same_component_shared_bases\t"
                "sequence_after_max_same_component_shared_fraction\t"
                "sequence_after\n"
                "1\tpathA\t7\t1\tprefix\t9\tmatePath\t4\t0.5\tAAAACCCC\n"
                "2\tpathB\t7\t1\tsuffix\t10\tmateNoOverlap\t0\t0.0\tTTTT\n"
            )
            component_fasta = root / "components.fa"
            component_fasta.write_text(
                ">MinTx_cp10\nCCCCGGGG\n"
                ">MinTx_cp11\nAAAA\n"
            )
            candidates = root / "candidates.tsv"
            fasta = root / "candidates.fa"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={applied}",
                    "--component-fasta",
                    f"sample={component_fasta}",
                    "--out",
                    str(candidates),
                    "--fasta-out",
                    str(fasta),
                    "--summary-out",
                    str(summary),
                    "--min-overlap",
                    "4",
                    "--mate-kind",
                    "sequence_after_max_shared",
                ],
                check=True,
            )

            rows = read_tsv(candidates)
            self.assertEqual(len(rows), 2)
            union = rows[0]
            self.assertEqual(union["candidate_status"], "union_candidate")
            self.assertEqual(union["union_mode"], "source_then_mate")
            self.assertEqual(union["mate_record_id"], "MinTx_cp10")
            self.assertEqual(union["overlap_bases"], "4")
            self.assertEqual(union["added_bases"], "4")
            self.assertEqual(union["candidate_bases"], "12")
            self.assertEqual(union["candidate_sequence"], "AAAACCCCGGGG")

            rejected = rows[1]
            self.assertEqual(rejected["candidate_status"], "no_terminal_overlap")
            self.assertEqual(rejected["candidate_sequence"], "")

            fasta_text = fasta.read_text()
            self.assertIn(">sample_rta1_sequence_after_max_shared_MinTx_cp10", fasta_text)
            self.assertIn("AAAACCCCGGGG\n", fasta_text)
            self.assertNotIn("sample_rta2", fasta_text)

            summary_rows = {
                (row["mate_kind"], row["candidate_status"]): row
                for row in read_tsv(summary)
            }
            self.assertEqual(
                summary_rows[
                    ("sequence_after_max_shared", "union_candidate")
                ]["fasta_records"],
                "1",
            )
            self.assertEqual(
                summary_rows[
                    ("sequence_after_max_shared", "no_terminal_overlap")
                ]["rows"],
                "1",
            )

    def test_writes_anchor_extension_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "applied.tsv"
            applied.write_text(
                "record_idx\trecord_path\tcomponent_id\tstep\tside\t"
                "sequence_after_max_same_component_shared_record_idx\t"
                "sequence_after_max_same_component_shared_record_path\t"
                "sequence_after_max_same_component_shared_bases\t"
                "sequence_after_max_same_component_shared_fraction\t"
                "sequence_after\n"
                "1\tpathA\t7\t1\tprefix\t9\tmatePath\t8\t0.7\tGGGAAAACCCC\n"
            )
            component_fasta = root / "components.fa"
            component_fasta.write_text(">MinTx_cp10\nTTTAAAACCCCTTTT\n")
            candidates = root / "candidates.tsv"
            fasta = root / "candidates.fa"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={applied}",
                    "--component-fasta",
                    f"sample={component_fasta}",
                    "--out",
                    str(candidates),
                    "--fasta-out",
                    str(fasta),
                    "--summary-out",
                    str(summary),
                    "--min-overlap",
                    "8",
                    "--mate-kind",
                    "sequence_after_max_shared",
                    "--alignment-mode",
                    "anchor",
                ],
                check=True,
            )

            rows = read_tsv(candidates)
            self.assertEqual(len(rows), 2)
            extension = next(
                row for row in rows if row["candidate_status"] == "anchor_union_candidate"
            )
            self.assertEqual(extension["alignment_mode"], "anchor")
            self.assertEqual(extension["union_mode"], "source_left_mate_right")
            self.assertEqual(extension["source_anchor_start"], "3")
            self.assertEqual(extension["mate_anchor_start"], "3")
            self.assertEqual(extension["anchor_bases"], "8")
            self.assertEqual(extension["added_bases"], "4")
            self.assertEqual(extension["candidate_sequence"], "GGGAAAACCCCTTTT")

            nonextension = next(
                row for row in rows if row["candidate_status"] == "anchor_nonextension"
            )
            self.assertEqual(nonextension["union_mode"], "mate_left_source_right")

            fasta_text = fasta.read_text()
            self.assertIn("candidate_status=anchor_union_candidate", fasta_text)
            self.assertIn("GGGAAAACCCCTTTT\n", fasta_text)
            self.assertNotIn("TTTAAAACCCC\n", fasta_text)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
