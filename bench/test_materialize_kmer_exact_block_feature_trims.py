#!/usr/bin/env python3
"""Tests for materialize_kmer_exact_block_feature_trims.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_kmer_exact_block_feature_trims.py")


class MaterializeKmerExactBlockFeatureTrimsTest(unittest.TestCase):
    def test_appends_rule_selected_trim(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            selected = root / "selected.tsv"
            out = root / "out.fa"
            summary = root / "summary.tsv"
            assembly.write_text(">rec1 full header\nTTAAAACC\n>rec2\nGGGG\n")
            selected.write_text(
                "\t".join(["rule_selected", "source_record", "transcript", "trim_left", "trim_right"])
                + "\n"
                + "\t".join(["1", "rec1 full header", "tx1", "2", "2"])
                + "\n"
                + "\t".join(["0", "rec2", "tx2", "1", "0"])
                + "\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            fasta = out.read_text()
            self.assertIn(">rec1 full header\nTTAAAACC\n", fasta)
            self.assertIn(">kmer_exact_block_feature_trim|source=rec1|transcript=tx1|left=2|right=2\nAAAA\n", fasta)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["rule_selected_rows"], "1")
            self.assertEqual(summary_row["appended_records"], "1")
            self.assertEqual(summary_row["duplicate_records"], "0")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
