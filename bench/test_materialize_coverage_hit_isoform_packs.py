#!/usr/bin/env python3
"""Tests for materialize_coverage_hit_isoform_packs.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_coverage_hit_isoform_packs.py")


class MaterializeCoverageHitIsoformPacksTest(unittest.TestCase):
    def test_packs_multi_record_min_cover_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            coverage = root / "coverage.tsv"
            out = root / "packed.fa"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCC\n"
                ">MinTx_c1_g1_i2\nGGGGTTTT\n"
                ">MinTx_c1_g1_i3\nCCCCGGGG\n"
            )
            write_tsv(
                coverage,
                [
                    {
                        "output_gene": "MinTx_c1_g1",
                        "supported_transcript_min_cover_record_ids": (
                            "tx1:MinTx_c1_g1_i1,MinTx_c1_g1_i2;tx2:MinTx_c1_g1_i3"
                        ),
                    }
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--coverage-hit",
                    str(coverage),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--spacer-bases",
                    "4",
                ],
                check=True,
            )

            records = read_fasta(out)
            metrics = read_tsv(summary)[0]

        self.assertEqual(records["MinTx_c1_g1_i4"], "AAAACCCCNNNNGGGGTTTT")
        self.assertNotIn("MinTx_c1_g1_i5", records)
        self.assertEqual(metrics["input_records"], "3")
        self.assertEqual(metrics["packed_records"], "1")
        self.assertEqual(metrics["supported_transcript_rows"], "2")
        self.assertEqual(metrics["multi_record_pack_rows"], "1")
        self.assertEqual(metrics["single_record_skipped_rows"], "1")

    def test_can_include_single_record_packs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            coverage = root / "coverage.tsv"
            out = root / "packed.fa"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n")
            write_tsv(
                coverage,
                [
                    {
                        "output_gene": "MinTx_c1_g1",
                        "supported_transcript_min_cover_record_ids": "tx1:MinTx_c1_g1_i1",
                    }
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--coverage-hit",
                    str(coverage),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--include-single-record-packs",
                ],
                check=True,
            )

            records = read_fasta(out)
            metrics = read_tsv(summary)[0]

        self.assertEqual(records["MinTx_c1_g1_i1"], "AAAACCCC")
        self.assertEqual(metrics["duplicate_sequence_rows"], "1")
        self.assertEqual(metrics["packed_records"], "0")


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fields: list[str] = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name: str | None = None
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


if __name__ == "__main__":
    unittest.main()
