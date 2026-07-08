#!/usr/bin/env python3
"""Tests for probe_partial_terminal_walk_extensions.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("probe_partial_terminal_walk_extensions.py")


class ProbePartialTerminalWalkExtensionsTest(unittest.TestCase):
    def test_recovers_right_terminal_walk_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tsafe;calibration\tright\t6\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nCCCCGGGGTT\n+\n##########\n")
            empty_reads = root / "empty.fq"
            empty_reads.write_text("")
            out = root / "walks.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"
            fasta = root / "walks.fa"
            union_fasta = root / "union.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--label",
                    "seedA",
                    "--side",
                    "right",
                    "--left",
                    str(reads),
                    "--right",
                    str(empty_reads),
                    "--walk-k",
                    "4",
                    "--min-edge-count",
                    "1",
                    "--max-extension-bases",
                    "10",
                    "--out",
                    str(out),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(fasta),
                    "--union-fasta-out",
                    str(union_fasta),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "walk_candidate")
            self.assertEqual(rows[0]["terminal_side"], "right")
            self.assertEqual(rows[0]["extension_sequence"], "GGGGTT")
            self.assertEqual(rows[0]["extension_bases"], "6")
            self.assertEqual(rows[0]["gap_remaining_bases"], "0")
            self.assertEqual(rows[0]["gap_closed_fraction"], "1")
            self.assertEqual(rows[0]["path_min_edge_count"], "1")
            self.assertEqual(rows[0]["extended_len"], "14")
            selected_rows = read_tsv(selected)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["candidate_id"], "partial_terminal_walk_1")
            self.assertEqual(selected_rows[0]["status"], "walk_candidate")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["walk_candidate_rows"], "1")
            self.assertEqual(summary_row["safe_walk_candidate_rows"], "1")
            self.assertEqual(summary_row["right_walk_candidate_rows"], "1")
            self.assertEqual(summary_row["single_edge_walk_candidate_rows"], "1")
            self.assertEqual(summary_row["top_gap_remaining_bases"], "0")
            self.assertEqual(summary_row["top_gap_closed_fraction"], "1")
            self.assertEqual(summary_row["top_transcript"], "tx1")

            fasta_rows = read_fasta(fasta)
            self.assertEqual(fasta_rows[0][0].split()[0], "partial_terminal_walk_1")
            self.assertEqual(fasta_rows[0][1], "AAAACCCCGGGGTT")
            union_rows = read_fasta(union_fasta)
            self.assertEqual([row[0].split()[0] for row in union_rows], ["rec1", "partial_terminal_walk_1"])
            self.assertEqual([row[1] for row in union_rows], ["AAAACCCC", "AAAACCCCGGGGTT"])

    def test_recovers_reverse_oriented_right_terminal_walk_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nGGGGTTTT\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tsafe\tright\t6\t"
                "rec1\t-\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nCCCCGGGGTT\n+\n##########\n")
            empty_reads = root / "empty.fq"
            empty_reads.write_text("")
            out = root / "walks.tsv"
            summary = root / "summary.tsv"
            fasta = root / "walks.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--label",
                    "seedA",
                    "--side",
                    "right",
                    "--left",
                    str(reads),
                    "--right",
                    str(empty_reads),
                    "--walk-k",
                    "4",
                    "--min-edge-count",
                    "1",
                    "--max-extension-bases",
                    "10",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(fasta),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "walk_candidate")
            self.assertEqual(rows[0]["record_orientation"], "-")
            self.assertEqual(rows[0]["seed"], "CCCC")
            self.assertEqual(rows[0]["extension_sequence"], "GGGGTT")
            self.assertEqual(read_fasta(fasta)[0][1], "AAAACCCCGGGGTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["unsupported_orientation_rows"], "0")
            self.assertEqual(summary_row["walk_candidate_rows"], "1")

    def test_marks_ambiguous_walk(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tregression_review\tright\t6\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "@r1\nCCCCGAAA\n+\n########\n"
                "@r2\nCCCCTAAA\n+\n########\n"
            )
            empty_reads = root / "empty.fq"
            empty_reads.write_text("")
            out = root / "walks.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--side",
                    "right",
                    "--left",
                    str(reads),
                    "--right",
                    str(empty_reads),
                    "--walk-k",
                    "4",
                    "--min-edge-count",
                    "1",
                    "--max-extension-bases",
                    "10",
                    "--no-scan-revcomp-reads",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "ambiguous_walk")
            self.assertEqual(rows[0]["extension_sequence"], "")
            self.assertEqual(rows[0]["walk_stop_reason"], "branch")
            self.assertEqual(rows[0]["branch_choice_counts"], "1;1")
            self.assertEqual(rows[0]["branch_choice_kmers"], "CCCG;CCCT")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["walk_candidate_rows"], "0")
            self.assertEqual(summary_row["ambiguous_rows"], "1")

    def test_can_emit_gap_bounded_ambiguous_prefix_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\t\tright\t3\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "@r1\nCCCCGAAC\n+\n########\n"
                "@r2\nCCCCGAAT\n+\n########\n"
            )
            empty_reads = root / "empty.fq"
            empty_reads.write_text("")
            out = root / "walks.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"
            fasta = root / "walks.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--side",
                    "right",
                    "--left",
                    str(reads),
                    "--right",
                    str(empty_reads),
                    "--walk-k",
                    "4",
                    "--min-edge-count",
                    "1",
                    "--max-extension-bases",
                    "10",
                    "--no-scan-revcomp-reads",
                    "--allow-gap-bounded-ambiguous-prefix",
                    "--max-ambiguous-prefix-gap-overrun-bases",
                    "0",
                    "--out",
                    str(out),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(fasta),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "walk_candidate")
            self.assertEqual(rows[0]["extension_sequence"], "GAA")
            self.assertEqual(rows[0]["extension_bases"], "3")
            self.assertEqual(rows[0]["path_min_edge_count"], "2")
            self.assertEqual(rows[0]["walk_status"], "ambiguous_prefix")
            self.assertEqual(rows[0]["walk_stop_reason"], "ambiguous_prefix_gap_bound")
            self.assertEqual(rows[0]["extended_len"], "11")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["walk_candidate_rows"], "1")
            self.assertEqual(summary_row["right_walk_candidate_rows"], "1")
            self.assertEqual(summary_row["ambiguous_rows"], "0")
            self.assertEqual(summary_row["gap_bounded_ambiguous_prefix_rows"], "1")
            self.assertEqual(summary_row["allow_gap_bounded_ambiguous_prefix"], "true")
            self.assertEqual(summary_row["max_ambiguous_prefix_gap_overrun_bases"], "0")

            fasta_rows = read_fasta(fasta)
            self.assertEqual(fasta_rows[0][0].split()[0], "partial_terminal_walk_1")
            self.assertEqual(fasta_rows[0][1], "AAAACCCCGAA")

    def test_can_emit_dominant_ambiguous_prefix_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\t\tright\t2\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "".join(f"@r{i}\nCCCCGAAA\n+\n########\n" for i in range(6))
                + "@alt\nCCCCGTTT\n+\n########\n"
            )
            empty_reads = root / "empty.fq"
            empty_reads.write_text("")
            out = root / "walks.tsv"
            summary = root / "summary.tsv"
            fasta = root / "walks.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--side",
                    "right",
                    "--left",
                    str(reads),
                    "--right",
                    str(empty_reads),
                    "--walk-k",
                    "4",
                    "--min-edge-count",
                    "1",
                    "--max-extension-bases",
                    "10",
                    "--min-gap-closed-fraction",
                    "0.5",
                    "--allow-dominant-ambiguous-prefix",
                    "--min-dominant-ambiguous-prefix-count-ratio",
                    "5",
                    "--max-dominant-ambiguous-prefix-second-count",
                    "1",
                    "--min-dominant-ambiguous-prefix-extension-bases",
                    "1",
                    "--min-dominant-ambiguous-prefix-gap-closed-fraction",
                    "0.5",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(fasta),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "walk_candidate")
            self.assertEqual(rows[0]["walk_status"], "ambiguous_prefix")
            self.assertEqual(rows[0]["walk_stop_reason"], "dominant_branch_ambiguous_prefix")
            self.assertEqual(rows[0]["extension_sequence"], "G")
            self.assertEqual(rows[0]["gap_closed_fraction"], "0.5")
            self.assertEqual(rows[0]["branch_choice_counts"], "6;1")
            self.assertEqual(rows[0]["branch_choice_kmers"], "CCGA;CCGT")
            self.assertEqual(read_fasta(fasta)[0][1], "AAAACCCCG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["walk_candidate_rows"], "1")
            self.assertEqual(summary_row["allow_dominant_ambiguous_prefix"], "true")

    def test_gap_bounded_ambiguous_prefix_obeys_overrun_cap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\t\tright\t2\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "@r1\nCCCCGAAC\n+\n########\n"
                "@r2\nCCCCGAAT\n+\n########\n"
            )
            empty_reads = root / "empty.fq"
            empty_reads.write_text("")
            out = root / "walks.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--side",
                    "right",
                    "--left",
                    str(reads),
                    "--right",
                    str(empty_reads),
                    "--walk-k",
                    "4",
                    "--min-edge-count",
                    "1",
                    "--max-extension-bases",
                    "10",
                    "--no-scan-revcomp-reads",
                    "--allow-gap-bounded-ambiguous-prefix",
                    "--max-ambiguous-prefix-gap-overrun-bases",
                    "0",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "ambiguous_walk")
            self.assertEqual(rows[0]["extension_sequence"], "")
            self.assertEqual(rows[0]["walk_stop_reason"], "branch")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["walk_candidate_rows"], "0")
            self.assertEqual(summary_row["ambiguous_rows"], "1")
            self.assertEqual(summary_row["gap_bounded_ambiguous_prefix_rows"], "0")

    def test_can_continue_through_dominant_branch_when_enabled(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\t\tright\t6\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "@r1\nCCCCGAAA\n+\n########\n"
                "@r2\nCCCCGAAA\n+\n########\n"
                "@r3\nCCCCGAAA\n+\n########\n"
                "@r4\nCCCCGAAA\n+\n########\n"
                "@r5\nCCCCTAAA\n+\n########\n"
            )
            empty_reads = root / "empty.fq"
            empty_reads.write_text("")
            out = root / "walks.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--side",
                    "right",
                    "--left",
                    str(reads),
                    "--right",
                    str(empty_reads),
                    "--walk-k",
                    "4",
                    "--min-edge-count",
                    "1",
                    "--max-extension-bases",
                    "10",
                    "--no-scan-revcomp-reads",
                    "--allow-dominant-branch",
                    "--min-dominant-branch-edge-count",
                    "3",
                    "--min-dominant-branch-count-ratio",
                    "3",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "walk_candidate")
            self.assertEqual(rows[0]["extension_sequence"], "GAAA")
            self.assertEqual(rows[0]["walk_stop_reason"], "dominant_branch_dead_end")
            self.assertEqual(rows[0]["branch_points"], "1")
            self.assertEqual(rows[0]["branch_min_count_ratio"], "4")
            self.assertEqual(rows[0]["branch_max_second_count"], "1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["walk_candidate_rows"], "1")
            self.assertEqual(summary_row["dominant_branch_walk_candidate_rows"], "1")
            self.assertEqual(summary_row["single_edge_walk_candidate_rows"], "0")
            self.assertEqual(summary_row["top_gap_remaining_bases"], "2")
            self.assertEqual(summary_row["top_gap_closed_fraction"], "0.666666666667")
            self.assertEqual(summary_row["top_branch_points"], "1")
            self.assertEqual(summary_row["top_branch_min_count_ratio"], "4")
            self.assertEqual(summary_row["top_branch_max_second_count"], "1")
            self.assertEqual(summary_row["allow_dominant_branch"], "true")
            self.assertEqual(summary_row["max_dominant_branch_second_count"], "-1")

    def test_dominant_branch_second_count_guard_rejects_supported_alternate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\t\tright\t6\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "@r1\nCCCCGAAA\n+\n########\n"
                "@r2\nCCCCGAAA\n+\n########\n"
                "@r3\nCCCCGAAA\n+\n########\n"
                "@r4\nCCCCGAAA\n+\n########\n"
                "@r5\nCCCCTAAA\n+\n########\n"
                "@r6\nCCCCTAAA\n+\n########\n"
            )
            empty_reads = root / "empty.fq"
            empty_reads.write_text("")
            out = root / "walks.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--side",
                    "right",
                    "--left",
                    str(reads),
                    "--right",
                    str(empty_reads),
                    "--walk-k",
                    "4",
                    "--min-edge-count",
                    "1",
                    "--max-extension-bases",
                    "10",
                    "--no-scan-revcomp-reads",
                    "--allow-dominant-branch",
                    "--min-dominant-branch-edge-count",
                    "3",
                    "--min-dominant-branch-count-ratio",
                    "1",
                    "--max-dominant-branch-second-count",
                    "1",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "ambiguous_walk")
            self.assertEqual(rows[0]["walk_stop_reason"], "branch")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["walk_candidate_rows"], "0")
            self.assertEqual(summary_row["ambiguous_rows"], "1")
            self.assertEqual(summary_row["max_dominant_branch_second_count"], "1")

    def test_min_gap_closed_fraction_filters_short_walk(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\t\tright\t8\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nCCCCGGGG\n+\n########\n")
            empty_reads = root / "empty.fq"
            empty_reads.write_text("")
            out = root / "walks.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"
            fasta = root / "walks.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--side",
                    "right",
                    "--left",
                    str(reads),
                    "--right",
                    str(empty_reads),
                    "--walk-k",
                    "4",
                    "--min-edge-count",
                    "1",
                    "--max-extension-bases",
                    "10",
                    "--min-gap-closed-fraction",
                    "0.75",
                    "--out",
                    str(out),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(fasta),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "gap_fraction_filtered")
            self.assertEqual(rows[0]["extension_sequence"], "GGGG")
            self.assertEqual(rows[0]["extension_bases"], "4")
            self.assertEqual(rows[0]["gap_remaining_bases"], "4")
            self.assertEqual(rows[0]["gap_closed_fraction"], "0.5")
            self.assertEqual(rows[0]["path_min_edge_count"], "1")
            self.assertEqual(rows[0]["extended_len"], "0")
            self.assertEqual(read_tsv(selected), [])

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["walk_candidate_rows"], "0")
            self.assertEqual(summary_row["gap_fraction_filtered_rows"], "1")
            self.assertEqual(summary_row["min_gap_closed_fraction"], "0.75")
            self.assertEqual(read_fasta(fasta), [])

    def test_near_full_gap75_preset_sets_walk_controls(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\t\tright\t6\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nCCCCGGGGTT\n+\n##########\n")
            empty_reads = root / "empty.fq"
            empty_reads.write_text("")
            out = root / "walks.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--selection-preset",
                    "near-full-gap75",
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--label",
                    "seedA",
                    "--left",
                    str(reads),
                    "--right",
                    str(empty_reads),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selection_preset"], "near-full-gap75")
            self.assertEqual(summary_row["walk_k"], "21")
            self.assertEqual(summary_row["max_extension_bases"], "300")
            self.assertEqual(summary_row["min_gap_closed_fraction"], "0.75")
            self.assertEqual(summary_row["allow_dominant_branch"], "true")
            self.assertEqual(summary_row["max_dominant_branch_points"], "2")
            self.assertEqual(summary_row["allow_gap_bounded_ambiguous_prefix"], "true")
            self.assertEqual(summary_row["max_ambiguous_prefix_gap_overrun_bases"], "20")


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
