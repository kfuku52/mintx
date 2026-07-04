#!/usr/bin/env python3
"""Tests for materialize_terminal_branch_preserving_bridges.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_terminal_branch_preserving_bridges.py")


class MaterializeTerminalBranchPreservingBridgesTest(unittest.TestCase):
    def test_appends_component_contained_bridge_without_suppressing_source(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">source\n"
                "AAAACCCC\n"
                ">carrier\n"
                "AAAACCCCGGGGTTTT\n"
            )
            bridges = root / "bridges.tsv"
            bridges.write_text(
                bridge_header()
                + bridge_row(
                    bridge_id="bridge1",
                    source_record="source",
                    bridge_sequence="AAAACCCCGGGG",
                    extension_bases=4,
                )
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--bridges",
                    str(bridges),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                    "--source-record",
                    "source",
                ],
                check=True,
            )

            self.assertEqual(
                [record[0] for record in read_fasta(out)],
                ["source", "carrier", "terminal_branch_preserving_bridge_1"],
            )
            row = read_tsv(applied)[0]
            self.assertEqual(row["status"], "applied")
            self.assertEqual(row["terminal_record"], "source")
            self.assertEqual(row["branch_extension_bases"], "4")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["added_records"], "1")

    def test_skips_exact_duplicate_sequence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">source\n"
                "AAAACCCC\n"
                ">existing_branch\n"
                "AAAACCCCGGGG\n"
            )
            bridges = root / "bridges.tsv"
            bridges.write_text(
                bridge_header()
                + bridge_row(
                    bridge_id="bridge1",
                    source_record="source",
                    bridge_sequence="AAAACCCCGGGG",
                    extension_bases=4,
                )
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--bridges",
                    str(bridges),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual(
                [record[0] for record in read_fasta(out)],
                ["source", "existing_branch"],
            )
            row = read_tsv(applied)[0]
            self.assertEqual(row["status"], "filtered_duplicate_sequence_rows")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_rows"], "0")
            self.assertEqual(summary_row["filtered_duplicate_sequence_rows"], "1")

    def test_selected_terminal_mode_keeps_only_supported_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">source\n"
                "AAAACCCC\n"
            )
            bridges = root / "bridges.tsv"
            bridges.write_text(
                bridge_header()
                + bridge_row(
                    bridge_id="bridge1",
                    source_record="source",
                    bridge_sequence="AAAACCCCGGGGTTTT",
                    extension_bases=4,
                )
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--bridges",
                    str(bridges),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                    "--extension-mode",
                    "selected-terminal",
                ],
                check=True,
            )

            records = read_fasta(out)
            self.assertEqual(records[-1][1], "AAAACCCCGGGG")
            row = read_tsv(applied)[0]
            self.assertEqual(row["candidate_bases"], "12")
            self.assertEqual(row["branch_extension_bases"], "4")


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
            "selected_terminal_extension_bases",
            "selected_terminal_extension_read_unsupported_kmers",
            "selected_terminal_extension_read_support_fraction",
            "selected_component_contained",
            "selected_component_containing_records",
            "selected_component_novel_kmers",
            "materialization_ready",
        ]
    ) + "\n"


def bridge_row(
    *,
    bridge_id: str,
    source_record: str,
    bridge_sequence: str,
    extension_bases: int,
) -> str:
    return "\t".join(
        [
            bridge_id,
            "geneA",
            "tx1;tx2",
            "terminal",
            source_record,
            "mate",
            "mateA",
            "right",
            bridge_sequence,
            str(extension_bases),
            "0",
            "1",
            "true",
            "carrier:+:0",
            "0",
            "true",
        ]
    ) + "\n"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    header = ""
    parts = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith(">"):
                if header:
                    records.append((header, "".join(parts)))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header:
        records.append((header, "".join(parts)))
    return records


if __name__ == "__main__":
    unittest.main()
