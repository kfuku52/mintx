#!/usr/bin/env python3
"""Tests for summarize_terminal_branch_validation.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_branch_validation.py")


class SummarizeTerminalBranchValidationTest(unittest.TestCase):
    def test_rejects_existing_carrier_branch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            proxy = root / "proxy.tsv"
            proxy.write_text(proxy_header() + proxy_row("bridge1", "reject_existing_carrier_branch", 20, 20, 0))
            bridges = root / "bridges.tsv"
            bridges.write_text(bridge_header() + bridge_row("bridge1", unsupported=0))
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            run(proxy, bridges, out, summary)

            row = read_tsv(out)[0]
            self.assertEqual(row["validation_recommendation"], "reject_existing_carrier_branch")
            self.assertEqual(row["validation_reason"], "carrier_duplicate_extension")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["reject_existing_carrier_branch_rows"], "1")

    def test_rejects_unsupported_novel_tail(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            proxy = root / "proxy.tsv"
            proxy.write_text(proxy_header() + proxy_row("bridge1", "requires_branch_validation", 70, 40, 5))
            bridges = root / "bridges.tsv"
            bridges.write_text(bridge_header() + bridge_row("bridge1", unsupported=12))
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            run(proxy, bridges, out, summary)

            row = read_tsv(out)[0]
            self.assertEqual(row["validation_recommendation"], "reject_unsupported_novel_tail")
            self.assertIn("branch_novel_kmers", row["validation_reason"])
            self.assertIn("selected_read_unsupported_kmers", row["validation_reason"])
            self.assertIn("unvalidated_tail_bases", row["validation_reason"])
            self.assertEqual(row["unvalidated_tail_bases"], "30")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["reject_unsupported_novel_tail_rows"], "1")
            self.assertEqual(summary_row["max_unvalidated_tail_bases"], "30")

    def test_validates_clean_nonduplicate_branch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            proxy = root / "proxy.tsv"
            proxy.write_text(proxy_header() + proxy_row("bridge1", "requires_branch_validation", 40, 40, 0))
            bridges = root / "bridges.tsv"
            bridges.write_text(bridge_header() + bridge_row("bridge1", unsupported=0))
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            run(proxy, bridges, out, summary)

            row = read_tsv(out)[0]
            self.assertEqual(row["validation_recommendation"], "validated_branch")
            self.assertEqual(row["validation_reason"], "passes_read_novel_tail_validation")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["validated_branch_rows"], "1")


def run(proxy: Path, bridges: Path, out: Path, summary: Path) -> None:
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--proxy",
            str(proxy),
            "--bridges",
            str(bridges),
            "--out",
            str(out),
            "--summary-out",
            str(summary),
        ],
        check=True,
    )


def proxy_header() -> str:
    return "\t".join(
        [
            "applied_id",
            "proxy_recommendation",
            "bridge_id",
            "gene_id",
            "transcripts",
            "terminal_record",
            "terminal_side",
            "output_record",
            "extension_bases",
            "selected_terminal_extension_bases",
            "branch_novel_kmers",
            "branch_novel_kmer_fraction",
            "carrier_duplicate_extension",
        ]
    ) + "\n"


def proxy_row(
    bridge_id: str,
    recommendation: str,
    extension_bases: int,
    selected_extension_bases: int,
    novel_kmers: int,
) -> str:
    return "\t".join(
        [
            "1",
            recommendation,
            bridge_id,
            "geneA",
            "tx1",
            "source",
            "right",
            "branch",
            str(extension_bases),
            str(selected_extension_bases),
            str(novel_kmers),
            "0.1" if novel_kmers else "0",
            "true" if recommendation == "reject_existing_carrier_branch" else "false",
        ]
    ) + "\n"


def bridge_header() -> str:
    return "\t".join(
        [
            "bridge_id",
            "selected_read_kmers",
            "selected_read_supported_kmers",
            "selected_read_unsupported_kmers",
            "selected_read_support_fraction",
            "selected_read_internal_unsupported_base_span_count",
            "selected_read_longest_unsupported_base_span_bases",
            "selected_read_unsupported_base_spans",
            "selected_terminal_extension_read_unsupported_kmers",
            "selected_terminal_extension_read_support_fraction",
        ]
    ) + "\n"


def bridge_row(bridge_id: str, *, unsupported: int) -> str:
    return "\t".join(
        [
            bridge_id,
            "100",
            str(100 - unsupported),
            str(unsupported),
            "1" if unsupported == 0 else "0.88",
            "0" if unsupported == 0 else "2",
            "0" if unsupported == 0 else "31",
            "" if unsupported == 0 else "10:20;30:40",
            "0",
            "1",
        ]
    ) + "\n"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
