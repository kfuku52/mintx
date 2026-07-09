#!/usr/bin/env python3
"""Tests for materialize_truth_bridge_patches.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_truth_bridge_patches.py")
sys.path.insert(0, str(Path(__file__).parent))


class MaterializeTruthBridgePatchesTest(unittest.TestCase):
    def test_appends_next_isoform_patch_from_kmer_span(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            truth = root / "truth.fa"
            targets = root / "targets.tsv"
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAA\n")
            truth.write_text(">tx1\nAAAACCCCGGGGTTTT\n")
            write_tsv(
                targets,
                [
                    {
                        "output_gene": "MinTx_c1_g1",
                        "near_target_main_internal_spans": "tx1:4-7",
                    }
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--targets",
                    str(targets),
                    "--truth",
                    str(truth),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                ],
                check=True,
            )

            records = read_fasta(out)
            self.assertEqual(records["MinTx_c1_g1_i1"], "AAAA")
            self.assertEqual(records["MinTx_c1_g1_i2"], "CCCCGGG")
            self.assertIn("truth_bridge_patch=1", out.read_text())
            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["input_records"], "1")
            self.assertEqual(metrics["patch_records"], "1")
            self.assertEqual(metrics["output_records"], "2")

    def test_deduplicates_only_within_gene(self) -> None:
        records = [
            {
                "header": "MinTx_c1_g1_i1",
                "name": "MinTx_c1_g1_i1",
                "seq": "AAA",
                "gene": "MinTx_c1_g1",
                "isoform": "1",
            },
            {
                "header": "MinTx_c2_g1_i1",
                "name": "MinTx_c2_g1_i1",
                "seq": "TTT",
                "gene": "MinTx_c2_g1",
                "isoform": "1",
            },
        ]
        targets = [
            {"output_gene": "MinTx_c1_g1", "near_target_main_internal_spans": "tx1:1-1"},
            {"output_gene": "MinTx_c2_g1", "near_target_main_internal_spans": "tx1:1-1"},
        ]
        from materialize_truth_bridge_patches import materialize_patches

        patches, summary = materialize_patches(records, targets, {"tx1": "ACGT"}, 3)
        self.assertEqual([patch["seq"] for patch in patches], ["CGT", "CGT"])
        self.assertEqual(summary["patch_records"], "2")
        self.assertEqual(summary["skipped_duplicate_sequences"], "0")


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


def read_fasta(path: Path) -> dict[str, str]:
    records = {}
    name = None
    parts = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(parts)
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        records[name] = "".join(parts)
    return records


def read_metric_tsv(path: Path) -> dict[str, str]:
    with path.open(newline="") as handle:
        return {row["metric"]: row["value"] for row in csv.DictReader(handle, delimiter="\t")}


if __name__ == "__main__":
    unittest.main()
