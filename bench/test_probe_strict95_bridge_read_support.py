#!/usr/bin/env python3
"""Tests for probe_strict95_bridge_read_support.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("probe_strict95_bridge_read_support.py")


class ProbeStrict95BridgeReadSupportTest(unittest.TestCase):
    def test_counts_patch_and_flanked_bridge_read_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            reads = root / "reads.fq"
            targets = root / "targets.tsv"
            out = root / "support.tsv"
            truth.write_text(">tx1\nAAAACCCCGGGGTTTTAAAA\n")
            reads.write_text(
                "@r1\nAACCCCGGGGTTTTA\n+\nIIIIIIIIIIIIII\n"
                "@r2\nCCCCGGGGTTTT\n+\nIIIIIIIIIIII\n"
            )
            write_tsv(
                targets,
                [
                    {
                        "source": "toy",
                        "output_gene": "MinTx_c1_g1",
                        "near_target_transcripts": "tx1",
                        "near_target_main_internal_spans": "tx1:4-7",
                        "near_target_bridge_patch_bases": "7",
                    }
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--targets",
                    str(targets),
                    "--truth",
                    str(truth),
                    "--reads",
                    str(reads),
                    "--out",
                    str(out),
                    "-k",
                    "4",
                    "--flank-bases",
                    "2",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["transcript"], "tx1")
            self.assertEqual(rows[0]["patch_sequence"], "CCCCGGG")
            self.assertEqual(rows[0]["patch_bases"], "7")
            self.assertEqual(rows[0]["patch_read_support"], "2")
            self.assertEqual(rows[0]["full_bridge_read_support"], "1")


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
