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

    def test_candidate_id_filter_has_specific_summary_count(self) -> None:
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
                    bridge_sequence="AAAACCCCGGGG",
                    extension_bases=4,
                )
                + bridge_row(
                    bridge_id="bridge2",
                    source_record="source",
                    bridge_sequence="AAAACCCCTTTT",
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
                    "--candidate-id",
                    "bridge2",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual(rows[0]["status"], "filtered_candidate_id_rows")
            self.assertEqual(rows[1]["status"], "applied")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_candidate_id_rows"], "1")
            self.assertEqual(summary_row["filtered_source_rows"], "0")

    def test_validation_tsv_filters_unvalidated_branches(self) -> None:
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
                    bridge_sequence="AAAACCCCGGGG",
                    extension_bases=4,
                )
                + bridge_row(
                    bridge_id="bridge2",
                    source_record="source",
                    bridge_sequence="AAAACCCCTTTT",
                    extension_bases=4,
                )
                + bridge_row(
                    bridge_id="bridge3",
                    source_record="source",
                    bridge_sequence="AAAACCCCAAAG",
                    extension_bases=4,
                )
            )
            validation = root / "validation.tsv"
            validation.write_text(
                validation_header()
                + validation_row(
                    "bridge1",
                    "validated_branch",
                    "passes_read_novel_tail_validation",
                )
                + validation_row(
                    "bridge2",
                    "reject_existing_carrier_branch",
                    "carrier_duplicate_extension",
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
                    "--validation",
                    str(validation),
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
                ["source", "terminal_branch_preserving_bridge_1"],
            )
            rows = read_tsv(applied)
            self.assertEqual([row["status"] for row in rows], [
                "applied",
                "filtered_validation_rows",
                "filtered_missing_validation_rows",
            ])
            self.assertEqual(rows[0]["validation_recommendation"], "validated_branch")
            self.assertEqual(rows[1]["validation_reason"], "carrier_duplicate_extension")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["validation_rows"], "2")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["filtered_validation_rows"], "1")
            self.assertEqual(summary_row["filtered_missing_validation_rows"], "1")

    def test_custom_validation_acceptance_overrides_default(self) -> None:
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
                    bridge_sequence="AAAACCCCGGGG",
                    extension_bases=4,
                )
            )
            validation = root / "validation.tsv"
            validation.write_text(
                validation_header()
                + validation_row(
                    "bridge1",
                    "validated_branch",
                    "passes_read_novel_tail_validation",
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
                    "--validation",
                    str(validation),
                    "--validation-accept-recommendation",
                    "manual_pass",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(applied)[0]
            self.assertEqual(row["status"], "filtered_validation_rows")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["validation_accept_recommendations"], "manual_pass")
            self.assertEqual(summary_row["applied_rows"], "0")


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


def validation_header() -> str:
    return "\t".join(
        [
            "bridge_id",
            "validation_recommendation",
            "validation_reason",
        ]
    ) + "\n"


def validation_row(bridge_id: str, recommendation: str, reason: str) -> str:
    return "\t".join([bridge_id, recommendation, reason]) + "\n"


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
