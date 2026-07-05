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

    def test_default_max_overlap_accepts_long_exact_consolidation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">bridgeA len=30\nAAAAAAAAAACCCCCCCCCCCCCCCCCCCC\n"
                ">terminalA len=30\nCCCCCCCCCCCCCCCCCCCCGGGGGGGGGG\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "materialization_ready\tselected\tlabel\tgene_id\ttranscripts\t"
                "guard_roles\tmaterialized_record\n"
                "true\ttrue\tseedA\tgene1\ttx1\tsafe\tbridgeA\n"
            )
            bridge_fasta = root / "bridges.fa"
            bridge_fasta.write_text(">bridgeA\nAAAAAAAAAACCCCCCCCCCCCCCCCCCCC\n")
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\t"
                "terminal_record\trecord_orientation\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\tright\t"
                "terminalA\t+\n"
            )
            out = root / "stitches.tsv"
            summary = root / "summary.tsv"
            stitch_fasta = root / "stitches.fa"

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
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(stitch_fasta),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "micro_overlap_stitch")
            self.assertEqual(rows[0]["overlap_bases"], "20")
            self.assertEqual(rows[0]["stitched_bases"], "40")
            self.assertEqual(
                rows[0]["stitch_sequence"],
                "AAAAAAAAAACCCCCCCCCCCCCCCCCCCCGGGGGGGGGG",
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["max_overlap"], "340")
            self.assertEqual(summary_row["selected_stitch_rows"], "1")
            self.assertEqual(read_fasta(stitch_fasta)[0][1], rows[0]["stitch_sequence"])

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

    def test_selected_stitch_id_filters_materialization_only(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">bridgeA len=8\nAAAACCCC\n"
                ">terminalA len=8\nCCCCGGGG\n"
                ">bridgeB len=8\nTTTTGGGG\n"
                ">terminalB len=8\nGGGGAAAA\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "materialization_ready\tselected\tlabel\tgene_id\ttranscripts\t"
                "guard_roles\tmaterialized_record\n"
                "true\ttrue\tseedA\tgene1\ttx1\tsafe\tbridgeA\n"
                "true\ttrue\tseedA\tgene1\ttx1\tsafe\tbridgeB\n"
            )
            bridge_fasta = root / "bridges.fa"
            bridge_fasta.write_text(
                ">bridgeA\nAAAACCCC\n"
                ">bridgeB\nTTTTGGGG\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\t"
                "terminal_record\trecord_orientation\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\tleft\t"
                "terminalA\t+\n"
                "w2\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\tleft\t"
                "terminalB\t+\n"
            )
            out = root / "stitches.tsv"
            summary = root / "summary.tsv"
            selected_out = root / "selected_out.tsv"
            stitch_fasta = root / "stitches.fa"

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
                    "--selected-stitch-id",
                    "partial_terminal_bridge_stitch_candidate_2",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected_out),
                    "--fasta-out",
                    str(stitch_fasta),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(
                sum(row["status"] == "micro_overlap_stitch" for row in rows),
                2,
            )
            selected_rows = read_tsv(selected_out)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(
                selected_rows[0]["stitch_id"],
                "partial_terminal_bridge_stitch_candidate_2",
            )
            self.assertEqual(selected_rows[0]["source_bridge"], "bridgeB")
            self.assertEqual(read_fasta(stitch_fasta)[0][1], "TTTTGGGGAAAA")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["ready_stitch_rows"], "2")
            self.assertEqual(summary_row["selection_candidate_rows"], "1")
            self.assertEqual(summary_row["selected_stitch_rows"], "1")
            self.assertEqual(
                summary_row["selected_stitch_id_filters"],
                "partial_terminal_bridge_stitch_candidate_2",
            )
            self.assertEqual(summary_row["selected_stitch_id_filtered_rows"], "1")

    def test_max_target_added_bases_filters_materialization_only(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">bridgeA len=8\nAAAACCCC\n"
                ">terminalA len=8\nCCCCGGGG\n"
                ">bridgeB len=8\nTTTTGGGG\n"
                ">terminalB len=8\nTTTTGGGG\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "materialization_ready\tselected\tlabel\tgene_id\ttranscripts\t"
                "guard_roles\tmaterialized_record\n"
                "true\ttrue\tseedA\tgene1\ttx1\tsafe\tbridgeA\n"
                "true\ttrue\tseedA\tgene1\ttx1\tsafe\tbridgeB\n"
            )
            bridge_fasta = root / "bridges.fa"
            bridge_fasta.write_text(
                ">bridgeA\nAAAACCCC\n"
                ">bridgeB\nTTTTGGGG\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\t"
                "terminal_record\trecord_orientation\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\tleft\t"
                "terminalA\t+\n"
                "w2\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\tleft\t"
                "terminalB\t+\n"
            )
            out = root / "stitches.tsv"
            summary = root / "summary.tsv"
            selected_out = root / "selected_out.tsv"
            stitch_fasta = root / "stitches.fa"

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
                    "8",
                    "--max-target-added-bases",
                    "0",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected_out),
                    "--fasta-out",
                    str(stitch_fasta),
                ],
                check=True,
            )

            rows = read_tsv(out)
            ready_rows = [row for row in rows if row["materialization_ready"] == "true"]
            self.assertEqual(len(ready_rows), 2)
            self.assertEqual(
                sorted(row["target_added_bases"] for row in ready_rows),
                ["0", "4"],
            )

            selected_rows = read_tsv(selected_out)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["source_bridge"], "bridgeB")
            self.assertEqual(selected_rows[0]["target_added_bases"], "0")
            self.assertEqual(read_fasta(stitch_fasta)[0][1], "TTTTGGGG")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["ready_stitch_rows"], "2")
            self.assertEqual(summary_row["selection_candidate_rows"], "1")
            self.assertEqual(summary_row["selected_stitch_rows"], "1")
            self.assertEqual(summary_row["selected_target_added_bases"], "0")
            self.assertEqual(summary_row["max_target_added_bases"], "0")
            self.assertEqual(summary_row["target_added_bases_filtered_rows"], "1")

    def test_materialized_name_skips_existing_component_and_bridge_names(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">bridgeA len=8\nAAAACCCC\n"
                ">terminalA len=8\nCCCCGGGG\n"
                ">partial_terminal_bridge_stitch_1 len=4\nTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "materialization_ready\tselected\tlabel\tgene_id\ttranscripts\t"
                "guard_roles\tmaterialized_record\n"
                "true\ttrue\tseedA\tgene1\ttx1\tsafe\tbridgeA\n"
            )
            bridge_fasta = root / "bridges.fa"
            bridge_fasta.write_text(
                ">bridgeA\nAAAACCCC\n"
                ">partial_terminal_bridge_stitch_2\nACAC\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\t"
                "terminal_record\trecord_orientation\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\tleft\t"
                "terminalA\t+\n"
            )
            out = root / "stitches.tsv"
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
                    "--out",
                    str(out),
                    "--summary-out",
                    str(root / "summary.tsv"),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            selected_rows = [row for row in read_tsv(out) if row["selected"] == "true"]
            self.assertEqual(selected_rows[0]["materialized_record"], "partial_terminal_bridge_stitch_3")
            replay_names = [record[0].split()[0] for record in read_fasta(replay)]
            self.assertEqual(len(replay_names), len(set(replay_names)))
            self.assertIn("partial_terminal_bridge_stitch_3", replay_names)

    def test_pair_supported_terminal_rows_are_opt_in(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">bridgeA len=8\nAAAACCCC\n"
                ">terminalA len=8\nCCCCGGGG\n"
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
                "terminal_record\trecord_orientation\tpair_support\t"
                "exact_boundary_pair_support\n"
                "w1\tseedA\tgene1\ttx1\t\tterminal_pair_window_candidate\tleft\t"
                "terminalA\t+\t2\t2\n"
            )

            default_summary = root / "default.summary.tsv"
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
                    "--out",
                    str(root / "default.tsv"),
                    "--summary-out",
                    str(default_summary),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(default_summary)[0]["terminal_rows"], "0")

            accepted_summary = root / "accepted.summary.tsv"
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
                    "--allow-pair-supported-terminal-rows",
                    "--min-terminal-exact-boundary-pair-support",
                    "2",
                    "--out",
                    str(root / "accepted.tsv"),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            row = read_tsv(root / "accepted.tsv")[0]
            self.assertEqual(row["materialization_ready"], "true")
            self.assertEqual(row["target_pair_support"], "2")
            self.assertEqual(row["target_exact_boundary_pair_support"], "2")
            summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(summary_row["terminal_rows"], "1")
            self.assertEqual(summary_row["selected_stitch_rows"], "1")
            self.assertEqual(summary_row["allow_pair_supported_terminal_rows"], "true")
            self.assertEqual(
                summary_row["min_terminal_exact_boundary_pair_support"], "2"
            )

    def test_chain_status_bridge_rows_are_opt_in(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">terminalA len=8\nCCCCGGGG\n"
                ">other\nTTTT\n"
            )
            chains = root / "chains.tsv"
            chains.write_text(
                "output_id\tstatus\tlabel\tgene_id\ttranscripts\tguard_roles\n"
                "chainA\tchained\tseedA\tgene1\ttx1\t\n"
            )
            bridge_fasta = root / "chains.fa"
            bridge_fasta.write_text(">chainA\nAAAACCCC\n")
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\t"
                "terminal_record\trecord_orientation\texact_boundary_pair_support\n"
                "w1\tseedA\tgene1\ttx1\t\tterminal_pair_window_candidate\tleft\t"
                "terminalA\t+\t2\n"
            )

            default_summary = root / "default.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--selected-bridges",
                    str(chains),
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
                    "--allow-pair-supported-terminal-rows",
                    "--min-terminal-exact-boundary-pair-support",
                    "2",
                    "--out",
                    str(root / "default.tsv"),
                    "--summary-out",
                    str(default_summary),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(default_summary)[0]["bridge_segments"], "0")

            accepted_summary = root / "accepted.summary.tsv"
            accepted_out = root / "accepted.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--selected-bridges",
                    str(chains),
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
                    "--allow-chain-status-bridges",
                    "--allow-pair-supported-terminal-rows",
                    "--min-terminal-exact-boundary-pair-support",
                    "2",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            row = read_tsv(accepted_out)[0]
            self.assertEqual(row["source_bridge"], "chainA")
            self.assertEqual(row["source_component_record"], "chainA")
            self.assertEqual(row["materialization_ready"], "true")
            summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(summary_row["bridge_segments"], "1")
            self.assertEqual(summary_row["chain_status_bridge_rows"], "1")
            self.assertEqual(summary_row["allow_chain_status_bridges"], "true")

    def test_component_novel_stitch_kmers_require_read_support_when_enabled(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">terminalA len=8\nCCCCGGGG\n")
            chains = root / "chains.tsv"
            chains.write_text(
                "output_id\tstatus\tlabel\tgene_id\ttranscripts\tguard_roles\n"
                "chainA\tunchained\tseedA\tgene1\ttx1\t\n"
            )
            bridge_fasta = root / "chains.fa"
            bridge_fasta.write_text(">chainA\nAAAACCCC\n")
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\t"
                "terminal_record\trecord_orientation\tpair_support\t"
                "exact_boundary_pair_support\n"
                "w1\tseedA\tgene1\ttx1\t\tterminal_pair_window_candidate\tleft\t"
                "terminalA\t+\t2\t2\n"
            )
            right = root / "right.fq"
            right.write_text("@r1/2\nGGGG\n+\n####\n")

            left_one = root / "left_one.fq"
            left_one.write_text("@r1/1\nAAAACCCC\n+\n########\n")
            rejected_out = root / "rejected.tsv"
            rejected_summary = root / "rejected.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--selected-bridges",
                    str(chains),
                    "--bridge-fasta",
                    str(bridge_fasta),
                    "--terminal-pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_one),
                    "--right",
                    str(right),
                    "--stitch-read-kmer-support-k",
                    "4",
                    "--min-stitch-component-novel-read-count",
                    "2",
                    "--min-stitch-component-novel-read-supported-kmers",
                    "4",
                    "--min-stitch-component-novel-read-supported-fraction",
                    "0.0",
                    "--min-overlap",
                    "4",
                    "--max-overlap",
                    "4",
                    "--allow-chain-status-bridges",
                    "--allow-pair-supported-terminal-rows",
                    "--min-terminal-exact-boundary-pair-support",
                    "2",
                    "--out",
                    str(rejected_out),
                    "--summary-out",
                    str(rejected_summary),
                ],
                check=True,
            )
            rejected_row = read_tsv(rejected_out)[0]
            self.assertEqual(
                rejected_row["status"], "component_novel_read_support_filtered"
            )
            self.assertEqual(rejected_row["materialization_ready"], "false")
            self.assertEqual(read_tsv(rejected_summary)[0]["selected_stitch_rows"], "0")

            left_two = root / "left_two.fq"
            left_two.write_text(
                "@r1/1\nAAAACCCC\n+\n########\n"
                "@r2/1\nAAAACCCC\n+\n########\n"
            )
            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--selected-bridges",
                    str(chains),
                    "--bridge-fasta",
                    str(bridge_fasta),
                    "--terminal-pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_two),
                    "--right",
                    str(right),
                    "--stitch-read-kmer-support-k",
                    "4",
                    "--min-stitch-component-novel-read-count",
                    "2",
                    "--min-stitch-component-novel-read-supported-kmers",
                    "4",
                    "--min-stitch-component-novel-read-supported-fraction",
                    "0.0",
                    "--min-overlap",
                    "4",
                    "--max-overlap",
                    "4",
                    "--allow-chain-status-bridges",
                    "--allow-pair-supported-terminal-rows",
                    "--min-terminal-exact-boundary-pair-support",
                    "2",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )
            accepted_row = read_tsv(accepted_out)[0]
            self.assertEqual(accepted_row["status"], "micro_overlap_stitch")
            self.assertEqual(accepted_row["materialization_ready"], "true")
            self.assertEqual(accepted_row["stitch_component_novel_kmers"], "4")
            self.assertEqual(
                accepted_row["stitch_component_novel_read_supported_kmers"], "4"
            )
            self.assertEqual(
                accepted_row["stitch_component_novel_read_support_fraction"], "1"
            )
            summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(summary_row["selected_stitch_rows"], "1")
            self.assertEqual(
                summary_row["min_stitch_component_novel_read_count"], "2"
            )
            self.assertEqual(
                summary_row["min_stitch_component_novel_read_supported_kmers"], "4"
            )

    def test_cross_label_terminal_rows_are_opt_in(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">bridgeA len=8\nAAAACCCC\n"
                ">terminalA len=8\nCCCCGGGG\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "materialization_ready\tselected\tlabel\tgene_id\ttranscripts\t"
                "guard_roles\tmaterialized_record\n"
                "true\ttrue\tcycleA\tgene1\ttx1\tsafe\tbridgeA\n"
            )
            bridge_fasta = root / "bridges.fa"
            bridge_fasta.write_text(">bridgeA\nAAAACCCC\n")
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\t"
                "terminal_record\trecord_orientation\n"
                "w1\tcycleB\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\tleft\t"
                "terminalA\t+\n"
            )

            default_summary = root / "default.summary.tsv"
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
                    "--out",
                    str(root / "default.tsv"),
                    "--summary-out",
                    str(default_summary),
                ],
                check=True,
            )

            summary_row = read_tsv(default_summary)[0]
            self.assertEqual(summary_row["candidate_pairs"], "0")
            self.assertEqual(summary_row["selected_stitch_rows"], "0")

            accepted_summary = root / "accepted.summary.tsv"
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
                    "--allow-cross-label-terminal-rows",
                    "--out",
                    str(root / "accepted.tsv"),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(summary_row["candidate_pairs"], "1")
            self.assertEqual(summary_row["selected_stitch_rows"], "1")
            self.assertEqual(summary_row["allow_cross_label_terminal_rows"], "true")

    def test_reverse_complement_terminal_first_stitch_is_opt_in(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">bridgeA len=8\nAAAACCCC\n"
                ">terminalA len=8\nAAAAGGGG\n"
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
                    "--allow-reverse-complement-bridge-stitches",
                    "--allow-terminal-first-stitches",
                    "--out",
                    str(root / "stitches.tsv"),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            selected_rows = [
                row for row in read_tsv(root / "stitches.tsv") if row["selected"] == "true"
            ]
            self.assertEqual(len(selected_rows), 1)
            row = selected_rows[0]
            self.assertEqual(row["source_orientation"], "-")
            self.assertEqual(row["stitch_order"], "terminal_to_bridge")
            self.assertEqual(row["overlap_bases"], "4")
            self.assertEqual(row["stitch_sequence"], "AAAAGGGGTTTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["allow_reverse_complement_bridge_stitches"], "true"
            )
            self.assertEqual(summary_row["allow_terminal_first_stitches"], "true")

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
