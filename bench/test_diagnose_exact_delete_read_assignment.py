#!/usr/bin/env python3
"""Tests for diagnose_exact_delete_read_assignment.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("diagnose_exact_delete_read_assignment.py")


class DiagnoseExactDeleteReadAssignmentTest(unittest.TestCase):
    def test_assigns_pairs_to_source_segment_or_target_skip_junction(self) -> None:
        source = "AAAACCCCGGGGTTTT"
        target = "AAAATTTT"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(f">MinTx_cp1\n{source}\n>MinTx_cp2\n{target}\n")
            confidence = root / "confidence.tsv"
            confidence.write_text(
                "record_id\ttier\tcomponent_id\t"
                "exact_internal_delete_sources\t"
                "best_exact_internal_delete_source_record_id\t"
                "max_exact_internal_delete_bases\t"
                "best_exact_internal_delete_source_len\t"
                "exact_internal_delete_abundance_fraction_ratio\t"
                "exact_internal_delete_source_to_target_fit_error_ratio\n"
                "MinTx_cp1\thard\t1\t0\tnone\t0\t0\t0\t0\n"
                "MinTx_cp2\tsoft\t1\t1\tMinTx_cp1\t8\t16\t0.1\t10\n"
            )
            structure = root / "structure.tsv"
            structure.write_text(
                "record_id\ttruth_status\tinternal_gap_class\n"
                "MinTx_cp2\tuncontained\ttruth_deletion_like\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@source/1\nCCCCGG\n+\nIIIIII\n"
                "@target/1\nAAATTT\n+\nIIIIII\n"
                "@none/1\nAAAA\n+\nIIII\n"
            )
            right.write_text(
                "@source/2\nGGGGTT\n+\nIIIIII\n"
                "@target/2\nAATTTT\n+\nIIIIII\n"
                "@none/2\nTTTT\n+\nIIII\n"
            )
            out = root / "assignment.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--confidence",
                    str(confidence),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--structure",
                    str(structure),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                ],
                check=True,
            )

            rows = list(read_tsv(out))
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["record_id"], "MinTx_cp2")
            self.assertEqual(row["source_record_id"], "MinTx_cp1")
            self.assertEqual(row["truth_status"], "uncontained")
            self.assertEqual(row["internal_gap_class"], "truth_deletion_like")
            self.assertEqual(row["deleted_bases"], "8")
            self.assertEqual(row["source_signature_kmers"], "3")
            self.assertEqual(row["target_signature_kmers"], "2")
            self.assertEqual(row["input_pairs"], "3")
            self.assertEqual(row["signature_hit_pairs"], "2")
            self.assertEqual(row["source_assigned_pairs"], "1")
            self.assertEqual(row["target_assigned_pairs"], "1")
            self.assertEqual(row["no_signature_hit_pairs"], "1")

            summary_rows = {
                (row["truth_status"], row["internal_gap_class"]): row
                for row in read_tsv(summary)
            }
            grouped = summary_rows[("uncontained", "truth_deletion_like")]
            self.assertEqual(grouped["candidates"], "1")
            self.assertEqual(grouped["source_assigned_pairs"], "1")
            self.assertEqual(grouped["target_assigned_pairs"], "1")


def read_tsv(path: Path):
    with path.open(newline="") as handle:
        rows = [line for line in handle if line.strip() and not line.startswith("#")]
    return csv.DictReader(rows, delimiter="\t")


if __name__ == "__main__":
    unittest.main()
