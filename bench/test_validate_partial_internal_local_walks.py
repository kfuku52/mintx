#!/usr/bin/env python3
"""Tests for validate_partial_internal_local_walks.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("validate_partial_internal_local_walks.py")


class ValidatePartialInternalLocalWalksTest(unittest.TestCase):
    def test_extracts_offset_bridge_and_writes_selected_row(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=10 path=a\n"
                "AAAACCCCTT\n"
                ">right len=10 path=b\n"
                "TTAAAAGGGG\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tgap_bases\tpair_support\tanchor_bases\t"
                "left_anchor_offset\tright_anchor_offset\n"
                "w1\tseedA\tgene1\ttx1\tsafe;calibration\tpair_window_candidate\t"
                "left\tright\t3\t5\t4\t2\t2\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text("@r1/1\nCCCCTTGGGTTAAAA\n+\n###############\n")
            right_reads.write_text("@r1/2\nTACGTACGTACGTAC\n+\n###############\n")
            out = root / "validations.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--walk-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "validated_local_walk")
            self.assertEqual(row["bridge_sequence"], "GGG")
            self.assertEqual(row["bridge_matches_gap"], "true")
            self.assertEqual(row["materialization_ready"], "true")

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["bridge_sequence"], "GGG")
            self.assertEqual(selected_row["bridge_bases"], "3")
            self.assertEqual(selected_row["safe_rows"], "1")
            self.assertEqual(selected_row["transcripts"], "tx1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["validated_rows"], "1")
            self.assertEqual(summary_row["materialization_ready_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")

    def test_deduplicates_equivalent_selected_local_walks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=10 path=a\n"
                "AAAACCCCTT\n"
                ">right len=10 path=b\n"
                "TTAAAAGGGG\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tgap_bases\tpair_support\tanchor_bases\t"
                "left_anchor_offset\tright_anchor_offset\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tpair_window_candidate\t"
                "left\tright\t3\t5\t4\t2\t2\n"
                "w2\tseedA\tgene1\ttx2\tsafe\tpair_window_candidate\t"
                "left\tright\t3\t5\t4\t2\t2\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text("@r1/1\nCCCCTTGGGTTAAAA\n+\n###############\n")
            right_reads.write_text("@r1/2\nTACGTACGTACGTAC\n+\n###############\n")
            out = root / "validations.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--walk-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            rows = read_tsv(selected)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["candidate_rows"], "2")
            self.assertEqual(rows[0]["safe_rows"], "2")
            self.assertEqual(rows[0]["transcripts"], "tx1;tx2")
            self.assertEqual(rows[0]["source_candidate_ids"], "local_walk_1;local_walk_2")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["materialization_ready_rows"], "2")
            self.assertEqual(summary_row["selected_rows"], "1")

    def test_read_kmer_safe_bridge_can_bypass_safe_role_requirement(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=10 path=a\n"
                "AAAACCCCTT\n"
                ">right len=10 path=b\n"
                "TTAAAAGGGG\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tgap_bases\tpair_support\tanchor_bases\t"
                "left_anchor_offset\tright_anchor_offset\n"
                "w1\tseedA\tgene1\ttx1\t\tpair_window_candidate\t"
                "left\tright\t3\t5\t4\t2\t2\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text("@r1/1\nCCCCTTGGGTTAAAA\n+\n###############\n")
            right_reads.write_text("@r1/2\nTACGTACGTACGTAC\n+\n###############\n")
            out = root / "validations.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--walk-k",
                    "4",
                    "--read-kmer-safety-k",
                    "2",
                    "--allow-read-kmer-safe",
                    "--no-require-safe",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "validated_local_walk")
            self.assertEqual(row["bridge_sequence"], "GGG")
            self.assertEqual(row["read_kmer_safety_pass"], "true")
            self.assertEqual(row["read_kmer_safety_promoted"], "true")
            self.assertEqual(row["materialization_ready"], "true")

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["safe_rows"], "0")
            self.assertEqual(selected_row["read_kmer_safety_promoted_rows"], "1")
            self.assertEqual(selected_row["bridge_novel_read_kmers"], "0")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["read_kmer_safety_promoted_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")

    def test_materialized_endpoint_extension_guard_blocks_short_endpoint(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left materialized_partial_terminal_extension=true extension_bases=3\n"
                "AAAACCCCTT\n"
                ">right len=10 path=b\n"
                "TTAAAAGGGG\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tgap_bases\tpair_support\tanchor_bases\t"
                "left_anchor_offset\tright_anchor_offset\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tpair_window_candidate\t"
                "left\tright\t3\t5\t4\t2\t2\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text("@r1/1\nCCCCTTGGGTTAAAA\n+\n###############\n")
            right_reads.write_text("@r1/2\nTACGTACGTACGTAC\n+\n###############\n")
            out = root / "validations.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--walk-k",
                    "4",
                    "--min-materialized-endpoint-extension-bases",
                    "10",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "validated_local_walk")
            self.assertEqual(row["bridge_sequence"], "GGG")
            self.assertEqual(row["left_materialized_endpoint"], "true")
            self.assertEqual(row["left_materialized_endpoint_extension_bases"], "3")
            self.assertEqual(row["materialized_endpoint_guard_pass"], "false")
            self.assertEqual(row["pre_junction_materialization_ready"], "true")
            self.assertEqual(row["materialization_ready"], "false")

            self.assertEqual(read_tsv(selected), [])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["materialized_endpoint_guard_rejected_rows"], "1")
            self.assertEqual(summary_row["min_materialized_endpoint_extension_bases"], "10")
            self.assertEqual(summary_row["selected_rows"], "0")

    def test_component_novel_pair_support_gate_filters_low_pair_local_walk(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=10 path=a\n"
                "AAAACCCCTT\n"
                ">right len=10 path=b\n"
                "TTAAAAGGGG\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tgap_bases\tpair_support\tanchor_bases\t"
                "left_anchor_offset\tright_anchor_offset\n"
                "w1\tseedA\tgene1\ttx1\t\tpair_window_candidate\t"
                "left\tright\t3\t5\t4\t2\t2\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text("@r1/1\nCCCCTTGGGTTAAAA\n+\n###############\n")
            right_reads.write_text("@r1/2\nTACGTACGTACGTAC\n+\n###############\n")
            out = root / "validations.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--walk-k",
                    "4",
                    "--read-kmer-safety-k",
                    "2",
                    "--allow-read-kmer-safe",
                    "--no-require-safe",
                    "--low-pair-component-novel-pair-support-below",
                    "20",
                    "--component-novel-kmer-k",
                    "3",
                    "--min-component-novel-pair-support",
                    "2",
                    "--min-low-pair-component-novel-pair-supported-kmers",
                    "1",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "validated_local_walk")
            self.assertEqual(row["bridge_sequence"], "GGG")
            self.assertEqual(row["component_novel_kmer_status"], "fail")
            self.assertEqual(row["component_novel_pair_supported_kmers"], "0")
            self.assertEqual(row["component_novel_pair_support_pass"], "false")
            self.assertEqual(row["materialization_ready"], "false")

            self.assertEqual(read_tsv(selected), [])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["component_novel_pair_support_rejected_rows"], "1")
            self.assertEqual(summary_row["materialization_ready_rows"], "0")
            self.assertEqual(summary_row["selected_rows"], "0")

    def test_reports_no_walk_without_selected_row(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tgap_bases\tpair_support\tanchor_bases\t"
                "left_anchor_offset\tright_anchor_offset\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tpair_window_candidate\t"
                "left\tright\t2\t2\t4\t0\t0\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text("@r1/1\nCCCCAAAA\n+\n########\n")
            right_reads.write_text("@r1/2\nTTTTAAAA\n+\n########\n")
            out = root / "validations.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--walk-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out)[0]["status"], "no_local_walk")
            self.assertEqual(read_tsv(selected), [])
            self.assertEqual(read_tsv(summary)[0]["selected_rows"], "0")

    def test_extracts_reverse_oriented_left_bridge(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=10 path=a\n"
                "AAGGGGTTTT\n"
                ">right len=10 path=b\n"
                "TTAAAAGGGG\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tleft_orientation\tright_orientation\t"
                "gap_bases\tpair_support\tanchor_bases\tleft_anchor_offset\t"
                "right_anchor_offset\n"
                "w1\tseedA\tgene1\ttx1\tsafe;calibration\tpair_window_candidate\t"
                "left\tright\t-\t+\t3\t5\t4\t2\t2\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text("@r1/1\nCCCCTTGGGTTAAAA\n+\n###############\n")
            right_reads.write_text("@r1/2\nTACGTACGTACGTAC\n+\n###############\n")
            out = root / "validations.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--walk-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "validated_local_walk")
            self.assertEqual(row["left_seed"], "CCCC")
            self.assertEqual(row["bridge_sequence"], "GGG")
            self.assertEqual(row["left_orientation"], "-")

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["left_orientation"], "-")
            self.assertEqual(selected_row["right_orientation"], "+")
            self.assertEqual(selected_row["bridge_sequence"], "GGG")

    def test_selects_gap_shrink_stitch_only_when_enabled(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=10 path=a\n"
                "AAAACCCCTT\n"
                ">right len=10 path=b\n"
                "TTAAAAGGGG\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tgap_bases\tpair_support\tanchor_bases\t"
                "left_anchor_offset\tright_anchor_offset\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tpair_window_candidate\t"
                "left\tright\t4\t5\t4\t2\t2\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text("@r1/1\nCCCCTTGGGTTAAAA\n+\n###############\n")
            right_reads.write_text("@r1/2\nTACGTACGTACGTAC\n+\n###############\n")
            out = root / "validations.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--walk-k",
                    "4",
                    "--allow-gap-shrink-stitches",
                    "--max-gap-shrink-bases",
                    "2",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "walk_length_mismatch")
            self.assertEqual(row["gap_shrink_bases"], "1")
            self.assertEqual(row["materialization_ready"], "true")

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["bridge_sequence"], "GGG")
            self.assertIn("allow_gap_shrink_stitches<=2bp", selected_row["selection_reason"])
            self.assertEqual(read_tsv(summary)[0]["gap_shrink_ready_rows"], "1")

    def test_existing_final_sequence_is_not_selected(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=10 path=a\n"
                "AAAACCCCTT\n"
                ">right len=10 path=b\n"
                "TTAAAAGGGG\n"
                ">existing len=23 path=c\n"
                "AAAACCCCTTGGGTTAAAAGGGG\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tgap_bases\tpair_support\tanchor_bases\t"
                "left_anchor_offset\tright_anchor_offset\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tpair_window_candidate\t"
                "left\tright\t3\t5\t4\t2\t2\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text("@r1/1\nCCCCTTGGGTTAAAA\n+\n###############\n")
            right_reads.write_text("@r1/2\nTACGTACGTACGTAC\n+\n###############\n")
            out = root / "validations.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--walk-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "validated_local_walk")
            self.assertEqual(row["bridge_sequence"], "GGG")
            self.assertEqual(row["pre_junction_materialization_ready"], "true")
            self.assertEqual(row["final_sequence_already_present"], "true")
            self.assertEqual(row["materialization_ready"], "false")

            self.assertEqual(read_tsv(selected), [])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["existing_sequence_ready_rows"], "1")
            self.assertEqual(summary_row["materialization_ready_rows"], "0")
            self.assertEqual(summary_row["selected_rows"], "0")

    def test_read_kmer_safety_rejects_unobserved_gap_shrink_bridge(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACC\n"
                ">right\n"
                "AATT\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tgap_bases\tpair_support\tanchor_bases\t"
                "left_anchor_offset\tright_anchor_offset\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tpair_window_candidate\t"
                "left\tright\t5\t5\t2\t0\t0\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text(
                "@r1/1\nCCGAC\n+\n#####\n"
                "@r2/1\nACTAA\n+\n#####\n"
            )
            right_reads.write_text("@r1/2\nTGTGT\n+\n#####\n")
            out = root / "validations.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--walk-k",
                    "2",
                    "--allow-gap-shrink-stitches",
                    "--max-gap-shrink-bases",
                    "2",
                    "--read-kmer-safety-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "walk_length_mismatch")
            self.assertEqual(row["bridge_sequence"], "GACT")
            self.assertEqual(row["bridge_novel_read_kmers"], "1")
            self.assertEqual(row["read_kmer_safety_pass"], "false")
            self.assertEqual(row["materialization_ready"], "false")

            self.assertEqual(read_tsv(selected), [])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["read_kmer_safety_rejected_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "0")

    def test_junction_read_kmer_safety_rejects_unobserved_final_context(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACC\n"
                ">right\n"
                "GGTT\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tgap_bases\tpair_support\tanchor_bases\t"
                "left_anchor_offset\tright_anchor_offset\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tpair_window_candidate\t"
                "left\tright\t2\t5\t2\t0\t0\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text("@r1/1\nCCTTGG\n+\n######\n")
            right_reads.write_text("@r1/2\nAAAAAA\n+\n######\n")
            out = root / "validations.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--walk-k",
                    "2",
                    "--junction-read-kmer-safety-k",
                    "4",
                    "--no-scan-revcomp-reads",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "validated_local_walk")
            self.assertEqual(row["bridge_sequence"], "TT")
            self.assertEqual(row["pre_junction_materialization_ready"], "true")
            self.assertEqual(row["junction_read_kmer_safety_pass"], "false")
            self.assertEqual(row["materialization_ready"], "false")

            self.assertEqual(read_tsv(selected), [])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["junction_read_kmer_safety_rejected_rows"], "1")
            self.assertEqual(summary_row["materialization_ready_rows"], "0")
            self.assertEqual(summary_row["selected_rows"], "0")

    def test_pair_supported_junction_slack_selects_read_safe_bridge(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACC\n"
                ">right\n"
                "GGTT\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "left_record\tright_record\tgap_bases\tpair_support\tanchor_bases\t"
                "left_anchor_offset\tright_anchor_offset\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tpair_window_candidate\t"
                "left\tright\t2\t5\t2\t0\t0\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text("@r1/1\nCCTTGG\n+\n######\n")
            right_reads.write_text("@r1/2\nAAAAAA\n+\n######\n")
            out = root / "validations.tsv"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--walk-k",
                    "2",
                    "--read-kmer-safety-k",
                    "2",
                    "--junction-read-kmer-safety-k",
                    "4",
                    "--allow-pair-supported-junction-slack",
                    "--junction-slack-min-pair-support",
                    "5",
                    "--junction-slack-max-novel-read-kmers",
                    "2",
                    "--junction-slack-min-read-kmer-support-fraction",
                    "0.6",
                    "--no-scan-revcomp-reads",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "validated_local_walk")
            self.assertEqual(row["bridge_sequence"], "TT")
            self.assertEqual(row["read_kmer_safety_pass"], "true")
            self.assertEqual(row["junction_read_kmer_safety_pass"], "false")
            self.assertEqual(row["junction_slack_applied"], "true")
            self.assertEqual(row["materialization_ready"], "true")

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["junction_slack_rows"], "1")
            self.assertIn("junction_slack_pair_support>=5", selected_row["selection_reason"])

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["junction_slack_rows"], "1")
            self.assertEqual(summary_row["junction_read_kmer_safety_rejected_rows"], "0")
            self.assertEqual(summary_row["materialization_ready_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


if __name__ == "__main__":
    unittest.main()
