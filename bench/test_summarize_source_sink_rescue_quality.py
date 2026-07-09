#!/usr/bin/env python3
"""Tests for summarize_source_sink_rescue_quality.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_source_sink_rescue_quality.py")


class SummarizeSourceSinkRescueQualityTest(unittest.TestCase):
    def test_joins_rescue_header_with_gene_assignment_and_component_context(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            per_record = root / "per_record.tsv"
            gene_per_record = root / "gene.tsv"
            records_out = root / "records.tsv"
            rules_out = root / "rules.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1 len=120 min_bridge_support=8 bridge_support_sum=80 mean_cov=40 path=plain\nAAAA\n"
                ">MinTx_c1_g1_i2 len=110 min_bridge_support=2 bridge_support_sum=20 mean_cov=30 path=source_sink_rescue:foo\nAAAA\n"
            )
            write_tsv(
                per_record,
                [
                    {"record": "MinTx_c1_g1_i1", "status": "truth_contained", "length": "120"},
                    {
                        "record": "MinTx_c1_g1_i2",
                        "status": "uncontained",
                        "length": "110",
                        "best_truth_kmer_coverage": "0.5",
                        "truth_kmer_precision": "0.9",
                    },
                ],
            )
            write_tsv(
                gene_per_record,
                [
                    {
                        "record_id": "MinTx_c1_g1_i2",
                        "assigned": "1",
                        "truth_gene": "g1",
                        "truth_transcript": "g1_i2",
                        "record_kmer_fraction": "0.8",
                        "transcript_kmer_fraction": "0.6",
                    }
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--per-record",
                    str(per_record),
                    "--gene-per-record",
                    str(gene_per_record),
                    "--records-out",
                    str(records_out),
                    "--rules-out",
                    str(rules_out),
                ],
                check=True,
            )

            records = read_tsv(records_out)
            self.assertEqual(len(records), 1)
            self.assertEqual(records[0]["same_component_nonrescue_records"], "1")
            self.assertEqual(records[0]["same_component_stronger_nonrescue_records"], "1")
            self.assertEqual(records[0]["truth_transcript"], "g1_i2")
            rules = {row["rule"]: row for row in read_tsv(rules_out)}
            self.assertEqual(rules["stronger_nonrescue_same_component"]["drop_assigned"], "1")


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fields = list(dict.fromkeys(field for row in rows for field in row))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
