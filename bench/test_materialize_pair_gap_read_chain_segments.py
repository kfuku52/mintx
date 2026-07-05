#!/usr/bin/env python3
"""Tests for materialize_pair_gap_read_chain_segments.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_pair_gap_read_chain_segments.py")
READY_STATUS = "pair_gap_unique_read_chain_undercovered_seed_bridge_candidate"


class MaterializePairGapReadChainSegmentsTest(unittest.TestCase):
    def test_appends_read_chain_subinterval_to_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">terminalA\nAAAATTTT\n>other\nGGGG\n")
            bridges = root / "bridges.tsv"
            bridges.write_text(
                bridge_header()
                + "\t".join(
                    [
                        "c1",
                        READY_STATUS,
                        "cycleX",
                        "gene1",
                        "tx1",
                        "terminalA",
                        "AAAACCCCGGGGTTTT",
                        "4-14",
                        "true",
                        "true",
                        "true",
                        "1",
                        "2",
                        "10",
                    ]
                )
                + "\n"
            )
            segments = root / "segments.tsv"
            selected = root / "selected.tsv"
            fasta = root / "segments.fa"
            summary = root / "summary.tsv"
            replay = root / "replay.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--bridges",
                    str(bridges),
                    "--min-segment-bases",
                    "6",
                    "--segments-out",
                    str(segments),
                    "--selected-out",
                    str(selected),
                    "--fasta-out",
                    str(fasta),
                    "--summary-out",
                    str(summary),
                    "--out",
                    str(replay),
                ],
                check=True,
            )

            rows = read_tsv(segments)
            self.assertEqual(rows[0]["materialization_ready"], "true")
            self.assertEqual(rows[0]["selected"], "true")
            self.assertEqual(rows[0]["materialize_status"], "appended")
            self.assertEqual(rows[0]["segment_sequence"], "CCCCGGGGTT")
            self.assertEqual(rows[0]["materialized_record"], "pair_gap_read_chain_segment_1")

            self.assertEqual(read_fasta(fasta)[0][1], "CCCCGGGGTT")
            replay_records = read_fasta(replay)
            self.assertEqual(
                [header.split()[0] for header, _seq in replay_records],
                ["terminalA", "other", "pair_gap_read_chain_segment_1"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_segment_rows"], "1")
            self.assertEqual(summary_row["appended_bases"], "10")
            self.assertEqual(summary_row["output_records"], "3")

    def test_skips_segment_already_present_in_component_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">terminalA\nAAAATTTT\n>existing\nCCCCGGGGTT\n")
            bridges = root / "bridges.tsv"
            bridges.write_text(
                bridge_header()
                + "\t".join(
                    [
                        "c1",
                        READY_STATUS,
                        "cycleX",
                        "gene1",
                        "tx1",
                        "terminalA",
                        "AAAACCCCGGGGTTTT",
                        "4-14",
                        "true",
                        "true",
                        "true",
                        "1",
                        "2",
                        "10",
                    ]
                )
                + "\n"
            )
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--bridges",
                    str(bridges),
                    "--min-segment-bases",
                    "6",
                    "--segments-out",
                    str(root / "segments.tsv"),
                    "--selected-out",
                    str(root / "selected.tsv"),
                    "--summary-out",
                    str(summary),
                    "--out",
                    str(root / "replay.fa"),
                ],
                check=True,
            )

            row = read_tsv(root / "segments.tsv")[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(row["materialize_reason"], "existing_sequence")
            self.assertEqual(row["existing_sequence_record"], "existing")
            self.assertEqual(row["existing_sequence_orientation"], "+")
            self.assertEqual(row["existing_sequence_offset"], "0")
            self.assertEqual(row["terminal_record_overlap_bases"], "0")
            self.assertEqual(read_tsv(root / "selected.tsv"), [])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_segment_rows"], "0")
            self.assertEqual(summary_row["materialize_reason_counts"], "existing_sequence:1")

    def test_reports_segment_already_present_in_terminal_record(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">terminalA\nAAAACCCCGGGGTT\n>other\nACAC\n")
            bridges = root / "bridges.tsv"
            bridges.write_text(
                bridge_header()
                + "\t".join(
                    [
                        "c1",
                        READY_STATUS,
                        "cycleX",
                        "gene1",
                        "tx1",
                        "terminalA",
                        "AAAACCCCGGGGTTTT",
                        "4-14",
                        "true",
                        "true",
                        "true",
                        "1",
                        "2",
                        "10",
                    ]
                )
                + "\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--bridges",
                    str(bridges),
                    "--min-segment-bases",
                    "6",
                    "--segments-out",
                    str(root / "segments.tsv"),
                    "--selected-out",
                    str(root / "selected.tsv"),
                    "--summary-out",
                    str(root / "summary.tsv"),
                    "--out",
                    str(root / "replay.fa"),
                ],
                check=True,
            )

            row = read_tsv(root / "segments.tsv")[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(row["materialize_reason"], "existing_terminal_record_sequence")
            self.assertEqual(row["existing_sequence_record"], "terminalA")
            self.assertEqual(row["existing_sequence_orientation"], "+")
            self.assertEqual(row["existing_sequence_offset"], "4")
            self.assertEqual(row["terminal_record_overlap_bases"], "10")
            self.assertEqual(read_tsv(root / "selected.tsv"), [])
            summary_row = read_tsv(root / "summary.tsv")[0]
            self.assertEqual(
                summary_row["materialize_reason_counts"],
                "existing_terminal_record_sequence:1",
            )


def bridge_header() -> str:
    return (
        "candidate_id\tstatus\tlabel\tgene_id\ttranscript\tterminal_record\t"
        "read_context_sequence\tpair_gap_path_low_run_read_chain_span\t"
        "pair_gap_path_low_run_read_chain_pass\tpair_gap_bridging_pair_support_pass\t"
        "pair_gap_path_low_run_local_path_pass\tpair_gap_read_support_fraction\t"
        "pair_gap_path_low_run_read_chain_pair_count\t"
        "pair_gap_path_low_run_read_chain_covered_bases\n"
    )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header = ""
    parts: list[str] = []
    for raw in path.read_text().splitlines():
        if raw.startswith(">"):
            if header:
                records.append((header, "".join(parts)))
            header = raw[1:]
            parts = []
        else:
            parts.append(raw.strip())
    if header:
        records.append((header, "".join(parts)))
    return records


if __name__ == "__main__":
    unittest.main()
