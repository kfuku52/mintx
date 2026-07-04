#!/usr/bin/env python3
"""Tests for summarize_terminal_branch_carrier_proxy.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_branch_carrier_proxy.py")


class SummarizeTerminalBranchCarrierProxyTest(unittest.TestCase):
    def test_rejects_branch_that_duplicates_existing_carrier_suffix(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source_fasta = root / "source.fa"
            source_fasta.write_text(
                ">source\n"
                "AAAACCCC\n"
                ">carrier\n"
                "AAAACCCCGGGGTTTT\n"
            )
            branch_fasta = root / "branch.fa"
            branch_fasta.write_text(
                ">source\n"
                "AAAACCCC\n"
                ">carrier\n"
                "AAAACCCCGGGGTTTT\n"
                ">branch1\n"
                "AAAACCCCGGGG\n"
            )
            applied = root / "applied.tsv"
            applied.write_text(
                applied_header()
                + applied_row(
                    output_record="branch1",
                    containing_records="carrier:+:0",
                    extension_bases=4,
                )
            )
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--applied",
                    str(applied),
                    "--source-fasta",
                    str(source_fasta),
                    "--branch-fasta",
                    str(branch_fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "3",
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["proxy_recommendation"], "reject_existing_carrier_branch")
            self.assertEqual(row["best_carrier_record"], "carrier")
            self.assertEqual(row["best_carrier_extension_match_bases"], "4")
            self.assertEqual(row["carrier_duplicate_extension"], "true")
            self.assertEqual(row["branch_novel_kmers"], "0")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["carrier_duplicate_extension_rows"], "1")
            self.assertEqual(summary_row["requires_branch_validation_rows"], "0")

    def test_requires_validation_for_extension_not_covered_by_carrier(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source_fasta = root / "source.fa"
            source_fasta.write_text(
                ">source\n"
                "AAAACCCC\n"
                ">carrier\n"
                "AAAACCCCGGGGTTTT\n"
            )
            branch_fasta = root / "branch.fa"
            branch_fasta.write_text(
                ">source\n"
                "AAAACCCC\n"
                ">carrier\n"
                "AAAACCCCGGGGTTTT\n"
                ">branch1\n"
                "AAAACCCCAAAA\n"
            )
            applied = root / "applied.tsv"
            applied.write_text(
                applied_header()
                + applied_row(
                    output_record="branch1",
                    containing_records="carrier:+:0",
                    extension_bases=4,
                )
            )
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--applied",
                    str(applied),
                    "--source-fasta",
                    str(source_fasta),
                    "--branch-fasta",
                    str(branch_fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "3",
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["proxy_recommendation"], "requires_branch_validation")
            self.assertEqual(row["best_carrier_extension_match_bases"], "0")
            self.assertEqual(row["carrier_duplicate_extension"], "false")
            self.assertGreater(int(row["branch_novel_kmers"]), 0)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["carrier_duplicate_extension_rows"], "0")
            self.assertEqual(summary_row["requires_branch_validation_rows"], "1")


def applied_header() -> str:
    return "\t".join(
        [
            "applied_id",
            "status",
            "bridge_id",
            "gene_id",
            "transcripts",
            "terminal_record",
            "terminal_side",
            "output_record",
            "selected_terminal_extension_bases",
            "selected_component_containing_records",
        ]
    ) + "\n"


def applied_row(*, output_record: str, containing_records: str, extension_bases: int) -> str:
    return "\t".join(
        [
            "1",
            "applied",
            "bridge1",
            "geneA",
            "tx1",
            "source",
            "right",
            output_record,
            str(extension_bases),
            containing_records,
        ]
    ) + "\n"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
