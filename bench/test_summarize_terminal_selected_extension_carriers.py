#!/usr/bin/env python3
"""Tests for summarize_terminal_selected_extension_carriers.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_selected_extension_carriers.py")


class SummarizeTerminalSelectedExtensionCarriersTest(unittest.TestCase):
    def test_classifies_right_extension_carrier_duplicate_and_signature_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "source.fa"
            fasta.write_text(
                ">source\n"
                "AAAACCCC\n"
                ">carrier\n"
                "AAAACCCCGGGG\n"
            )
            bridges = root / "bridges.tsv"
            bridges.write_text(
                bridge_header()
                + bridge_row("dup", "right", "AAAACCCCGG", "carrier:+:0")
                + bridge_row("sig", "right", "AAAACCCCTT", "carrier:+:0")
            )
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            run(bridges, fasta, out, summary)

            rows = {row["bridge_id"]: row for row in read_tsv(out)}
            self.assertEqual(
                rows["dup"]["signature_recommendation"],
                "carrier_duplicate_selected_extension",
            )
            self.assertEqual(rows["dup"]["best_carrier_extension_match_bases"], "2")
            self.assertEqual(rows["sig"]["signature_recommendation"], "source_signature_candidate")
            self.assertEqual(rows["sig"]["best_carrier_extension_match_bases"], "0")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["carrier_duplicate_selected_extension_rows"], "1")
            self.assertEqual(summary_row["source_signature_candidate_rows"], "1")

    def test_classifies_left_extension_against_carrier_prefix(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "source.fa"
            fasta.write_text(
                ">source\n"
                "CCCCAAAA\n"
                ">carrier\n"
                "GGGGCCCCAAAA\n"
            )
            bridges = root / "bridges.tsv"
            bridges.write_text(
                bridge_header()
                + bridge_row("left_dup", "left", "GGCCCCAAAA", "carrier:+:4")
            )
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            run(bridges, fasta, out, summary)

            row = read_tsv(out)[0]
            self.assertEqual(row["selected_terminal_extension_sequence"], "GG")
            self.assertEqual(
                row["signature_recommendation"],
                "carrier_duplicate_selected_extension",
            )
            self.assertEqual(row["best_carrier_extension_match_bases"], "2")

    def test_filters_and_reports_not_ready(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "source.fa"
            fasta.write_text(
                ">source\n"
                "AAAACCCC\n"
            )
            bridges = root / "bridges.tsv"
            bridges.write_text(
                bridge_header()
                + bridge_row(
                    "keep",
                    "right",
                    "AAAACCCCGG",
                    "",
                    ready=False,
                    transcripts="tx1;tx2",
                )
                + bridge_row("drop", "right", "AAAACCCCGG", "", gene="geneB")
            )
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--bridges",
                    str(bridges),
                    "--source-fasta",
                    str(fasta),
                    "--gene-id",
                    "geneA",
                    "--transcript",
                    "tx2",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual([row["bridge_id"] for row in rows], ["keep"])
            self.assertEqual(rows[0]["signature_recommendation"], "not_ready")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["not_ready_rows"], "1")
            self.assertEqual(summary_row["gene_id_filter"], "geneA")
            self.assertEqual(summary_row["transcript_filter"], "tx2")


def run(bridges: Path, fasta: Path, out: Path, summary: Path) -> None:
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--bridges",
            str(bridges),
            "--source-fasta",
            str(fasta),
            "--out",
            str(out),
            "--summary-out",
            str(summary),
        ],
        check=True,
    )


def bridge_header() -> str:
    return "\t".join(
        [
            "bridge_id",
            "gene_id",
            "transcripts",
            "source_kind",
            "source_component_record",
            "target_kind",
            "target_component_record",
            "terminal_boundary_side",
            "bridge_sequence",
            "materialization_ready",
            "selected_terminal_extension_bases",
            "selected_terminal_extension_read_unsupported_kmers",
            "selected_terminal_extension_read_support_fraction",
            "selected_component_contained",
            "selected_component_novel_kmers",
            "selected_component_containing_records",
        ]
    ) + "\n"


def bridge_row(
    bridge_id: str,
    side: str,
    sequence: str,
    carriers: str,
    *,
    ready: bool = True,
    gene: str = "geneA",
    transcripts: str = "tx1",
) -> str:
    return "\t".join(
        [
            bridge_id,
            gene,
            transcripts,
            "terminal",
            "source",
            "mate",
            "mateA",
            side,
            sequence,
            "true" if ready else "false",
            "2",
            "0",
            "1",
            "true",
            "0",
            carriers,
        ]
    ) + "\n"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
