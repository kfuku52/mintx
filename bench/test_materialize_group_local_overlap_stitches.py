#!/usr/bin/env python3
"""Tests for materialize_group_local_overlap_stitches.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_group_local_overlap_stitches.py")


class MaterializeGroupLocalOverlapStitchesTest(unittest.TestCase):
    def test_adds_same_group_exact_overlap_stitch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            out = root / "stitched.fa"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGG\n"
                ">MinTx_c1_g1_i2\nGGGGTTTTAAAA\n"
                ">MinTx_c2_g1_i1\nGGGGCCCCAAAA\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--min-overlap",
                    "4",
                    "--max-overlap",
                    "4",
                    "--max-path-records",
                    "2",
                ],
                check=True,
            )

            records = read_fasta(out)
            metrics = read_metrics(summary)

        self.assertIn("MinTx_c1_g1_i3", records)
        self.assertEqual(records["MinTx_c1_g1_i3"], "AAAACCCCGGGGTTTTAAAA")
        self.assertIn("MinTx_c1_g1_i4", records)
        self.assertEqual(records["MinTx_c1_g1_i4"], "GGGGTTTTAAAACCCCGGGG")
        self.assertNotIn("MinTx_c2_g1_i2", records)
        self.assertEqual(metrics["input_records"], "3")
        self.assertEqual(metrics["stitched_records"], "2")
        self.assertEqual(metrics["groups_with_stitches"], "1")


def read_fasta(path: Path) -> dict[str, str]:
    records = {}
    name = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(parts)
                name = line[1:].split()[0]
                parts = []
            elif name is not None:
                parts.append(line)
    if name is not None:
        records[name] = "".join(parts)
    return records


def read_metrics(path: Path) -> dict[str, str]:
    with path.open(newline="") as handle:
        return {row["metric"]: row["value"] for row in csv.DictReader(handle, delimiter="\t")}


if __name__ == "__main__":
    unittest.main()
