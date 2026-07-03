#!/usr/bin/env python3
"""Tests for materialize_partial_terminal_bridge_stitches.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_partial_terminal_bridge_stitches.py")


class MaterializePartialTerminalBridgeStitchesTest(unittest.TestCase):
    def test_stitches_bridge_to_terminal_and_retains_terminal_by_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">bridgeA len=8\nAAAACCCC\n"
                ">terminalA len=8\nCCCCGGGG\n"
                ">other\nTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "bridge_id\tmaterialization_ready\tselected\tlabel\tgene_id\ttranscripts\t"
                "guard_roles\tmaterialized_record\n"
                "b1\ttrue\ttrue\tseedA\tgene1\ttx1\tsafe;calibration\tbridgeA\n"
                "b2\ttrue\ttrue\tseedA\tgene1\ttx1\tsafe\tmissingBridge\n"
            )
            bridge_fasta = root / "bridges.fa"
            bridge_fasta.write_text(">bridgeA\nAAAACCCC\n")
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\t"
                "terminal_record\trecord_orientation\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\tleft\t"
                "terminalA\t+\n"
            )
            out = root / "stitches.tsv"
            summary = root / "summary.tsv"
            stitch_fasta = root / "stitches.fa"
            drops = root / "drops.txt"
            replay = root / "replay.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--selected-bridges",
                    str(selected),
                    "--bridge-fasta",
                    str(bridge_fasta),
                    "--terminal-pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--label",
                    "seedA",
                    "--min-overlap",
                    "4",
                    "--max-overlap",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(root / "selected_out.tsv"),
                    "--fasta-out",
                    str(stitch_fasta),
                    "--drop-list-out",
                    str(drops),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "micro_overlap_stitch")
            self.assertEqual(rows[0]["overlap_bases"], "4")
            self.assertEqual(rows[0]["stitched_bases"], "12")
            self.assertEqual(rows[0]["stitch_sequence"], "AAAACCCCGGGG")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["ready_stitch_rows"], "1")
            self.assertEqual(summary_row["selected_stitch_rows"], "1")
            self.assertEqual(summary_row["dropped_component_records"], "1")
            self.assertEqual(summary_row["replay_records"], "3")
            self.assertEqual(summary_row["drop_terminal_records"], "false")
            self.assertEqual(summary_row["terminal_drop_policy"], "retain")
            self.assertEqual(summary_row["terminal_contained_stitch_rows"], "1")
            self.assertEqual(summary_row["terminal_dropped_records"], "0")

            self.assertEqual(read_fasta(stitch_fasta)[0][1], "AAAACCCCGGGG")
            self.assertEqual(drops.read_text().splitlines(), ["bridgeA"])
            replay_names = [record[0].split()[0] for record in read_fasta(replay)]
            self.assertEqual(replay_names, ["terminalA", "other", "partial_terminal_bridge_stitch_1"])

    def test_contained_policy_drops_terminal_that_is_inside_stitch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">bridgeA len=8\nAAAACCCC\n"
                ">terminalA len=8\nCCCCGGGG\n"
                ">other\nTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "materialization_ready\tselected\tlabel\tgene_id\ttranscripts\t"
                "guard_roles\tmaterialized_record\n"
                "true\ttrue\tseedA\tgene1\ttx1\tsafe\tbridgeA\n"
            )
            bridge_fasta = root / "bridges.fa"
            bridge_fasta.write_text(">bridgeA\nAAAACCCC\n")
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\t"
                "terminal_record\trecord_orientation\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\tleft\t"
                "terminalA\t+\n"
            )
            summary = root / "summary.tsv"
            drops = root / "drops.txt"
            replay = root / "replay.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--selected-bridges",
                    str(selected),
                    "--bridge-fasta",
                    str(bridge_fasta),
                    "--terminal-pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--min-overlap",
                    "4",
                    "--max-overlap",
                    "4",
                    "--terminal-drop-policy",
                    "contained",
                    "--out",
                    str(root / "stitches.tsv"),
                    "--summary-out",
                    str(summary),
                    "--drop-list-out",
                    str(drops),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_drop_policy"], "contained")
            self.assertEqual(summary_row["terminal_contained_stitch_rows"], "1")
            self.assertEqual(summary_row["terminal_dropped_records"], "1")
            self.assertEqual(summary_row["dropped_component_records"], "2")
            self.assertEqual(drops.read_text().splitlines(), ["bridgeA", "terminalA"])
            replay_names = [record[0].split()[0] for record in read_fasta(replay)]
            self.assertEqual(replay_names, ["other", "partial_terminal_bridge_stitch_1"])

    def test_reports_no_overlap_without_selected_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">bridgeA\nAAAATTTT\n>terminalA\nCCCCGGGG\n")
            selected = root / "selected.tsv"
            selected.write_text(
                "materialization_ready\tselected\tlabel\tgene_id\ttranscripts\t"
                "guard_roles\tmaterialized_record\n"
                "true\ttrue\tseedA\tgene1\ttx1\tsafe\tbridgeA\n"
            )
            bridge_fasta = root / "bridges.fa"
            bridge_fasta.write_text(">bridgeA\nAAAATTTT\n")
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\t"
                "terminal_record\trecord_orientation\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\tleft\t"
                "terminalA\t+\n"
            )
            out = root / "stitches.tsv"
            selected_out = root / "selected_out.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--selected-bridges",
                    str(selected),
                    "--bridge-fasta",
                    str(bridge_fasta),
                    "--terminal-pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--min-overlap",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected_out),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(selected_out), [])
            self.assertEqual(read_tsv(out)[0]["status"], "no_micro_overlap")
            self.assertEqual(read_tsv(summary)[0]["selected_stitch_rows"], "0")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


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
