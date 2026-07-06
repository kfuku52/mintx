#!/usr/bin/env python3
"""Tests for probe_partial_terminal_extensions.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("probe_partial_terminal_extensions.py")


class ProbePartialTerminalExtensionsTest(unittest.TestCase):
    def test_recovers_right_terminal_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tsafe;calibration\tright\t4\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "@r1\nCCCCGGGG\n+\n########\n"
                "@r2\nCCCCGG\n+\n######\n"
            )
            out = root / "candidates.tsv"
            summary = root / "summary.tsv"
            fasta = root / "extensions.fa"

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
                    "--left",
                    str(reads),
                    "--min-anchor",
                    "4",
                    "--max-overlap",
                    "4",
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
            self.assertEqual(rows[0]["status"], "candidate")
            self.assertEqual(rows[0]["terminal_side"], "right")
            self.assertEqual(rows[0]["extension_sequence"], "GGGG")
            self.assertEqual(rows[0]["gap_after_extension_bases"], "0")
            self.assertEqual(rows[0]["gap_closed_fraction"], "1")
            self.assertEqual(rows[0]["read_support"], "2")
            self.assertEqual(rows[0]["exact_read_support"], "1")
            self.assertEqual(rows[0]["support_margin"], "2")
            self.assertEqual(rows[0]["terminal_materialized_chain_depth"], "0")
            self.assertEqual(rows[0]["extended_len"], "12")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["selected_safe_rows"], "1")
            self.assertEqual(summary_row["positive_support_margin_rows"], "1")
            self.assertEqual(summary_row["full_status_candidate_rows"], "0")
            self.assertEqual(summary_row["full_status_positive_margin_rows"], "0")
            self.assertEqual(summary_row["full_status_nonpositive_margin_rows"], "0")
            self.assertEqual(summary_row["full_status_conflict_rows"], "0")
            self.assertEqual(summary_row["positive_distant_support_margin_rows"], "1")
            self.assertEqual(summary_row["positive_margin_rows"], "1")
            self.assertEqual(summary_row["gap_closed_rows"], "1")
            self.assertEqual(summary_row["positive_margin_gap_closed_rows"], "1")
            self.assertEqual(summary_row["min_anchor_overlap_rows"], "1")
            self.assertEqual(summary_row["positive_margin_min_anchor_overlap_rows"], "1")
            self.assertEqual(
                summary_row["positive_margin_non_min_anchor_overlap_rows"], "0"
            )
            self.assertEqual(summary_row["recursive_candidate_rows"], "0")
            self.assertEqual(summary_row["recursive_positive_margin_rows"], "0")
            self.assertEqual(summary_row["recursive_gap_closed_rows"], "0")
            self.assertEqual(summary_row["recursive_positive_margin_gap_closed_rows"], "0")
            self.assertEqual(
                summary_row["recursive_positive_margin_min_anchor_overlap_rows"], "0"
            )
            self.assertEqual(
                summary_row[
                    "recursive_positive_margin_non_min_anchor_overlap_rows"
                ],
                "0",
            )
            self.assertEqual(summary_row["right_candidate_rows"], "1")
            self.assertEqual(
                summary_row["right_positive_margin_non_min_anchor_overlap_rows"], "0"
            )
            self.assertEqual(
                summary_row["left_positive_margin_non_min_anchor_overlap_rows"], "0"
            )
            self.assertEqual(summary_row["top_gap_after_extension_bases"], "0")
            self.assertEqual(summary_row["top_gap_closed_fraction"], "1")
            self.assertEqual(summary_row["top_support_margin"], "2")
            self.assertEqual(summary_row["top_transcript"], "tx1")

            fasta_rows = read_fasta(fasta)
            self.assertEqual(fasta_rows[0][1], "AAAACCCCGGGG")

    def test_summary_reports_non_min_anchor_positive_margin(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tsafe\tfull\tright\t4\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nCCCCGGGG\n+\n########\n")
            out = root / "candidates.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(reads),
                    "--min-anchor",
                    "3",
                    "--max-overlap",
                    "4",
                    "--max-extension-bases",
                    "10",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["target_status"], "full")
            self.assertEqual(row["status"], "candidate")
            self.assertEqual(row["overlap_bases"], "4")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["full_status_candidate_rows"], "1")
            self.assertEqual(summary_row["full_status_positive_margin_rows"], "1")
            self.assertEqual(summary_row["full_status_nonpositive_margin_rows"], "0")
            self.assertEqual(summary_row["full_status_conflict_rows"], "0")
            self.assertEqual(
                summary_row["full_status_positive_margin_min_anchor_overlap_rows"], "0"
            )
            self.assertEqual(
                summary_row[
                    "full_status_positive_margin_non_min_anchor_overlap_rows"
                ],
                "1",
            )
            self.assertEqual(summary_row["min_anchor_overlap_rows"], "0")
            self.assertEqual(summary_row["positive_margin_min_anchor_overlap_rows"], "0")
            self.assertEqual(
                summary_row["positive_margin_non_min_anchor_overlap_rows"], "1"
            )
            self.assertEqual(
                summary_row["right_positive_margin_non_min_anchor_overlap_rows"], "1"
            )
            self.assertEqual(
                summary_row["left_positive_margin_non_min_anchor_overlap_rows"], "0"
            )
            self.assertEqual(summary_row["top_overlap_bases"], "4")

    def test_summary_reports_full_status_nonpositive_margin_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nAAAACCCC\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tstatus\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\t\tfull\tright\t4\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "@r1\nCCCCGGGG\n+\n########\n"
                "@r2\nCCCCTTTT\n+\n########\n"
            )
            out = root / "candidates.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(reads),
                    "--min-anchor",
                    "4",
                    "--max-overlap",
                    "4",
                    "--max-extension-bases",
                    "10",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["target_status"], "full")
            self.assertEqual(row["status"], "candidate")
            self.assertEqual(row["support_margin"], "0")
            self.assertEqual(row["distant_support_margin"], "0")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["full_status_candidate_rows"], "1")
            self.assertEqual(summary_row["full_status_positive_margin_rows"], "0")
            self.assertEqual(summary_row["full_status_nonpositive_margin_rows"], "1")
            self.assertEqual(summary_row["full_status_conflict_rows"], "1")

    def test_recovers_left_terminal_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nCCCCGGGG\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tregression_review\tleft\t4\t"
                "rec1\t+\tleft_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nAAAACCCC\n+\n########\n")
            out = root / "candidates.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(reads),
                    "--min-anchor",
                    "4",
                    "--max-overlap",
                    "4",
                    "--max-extension-bases",
                    "10",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "candidate")
            self.assertEqual(rows[0]["terminal_side"], "left")
            self.assertEqual(rows[0]["extension_sequence"], "AAAA")
            self.assertEqual(rows[0]["gap_after_extension_bases"], "0")
            self.assertEqual(rows[0]["gap_closed_fraction"], "1")
            self.assertEqual(rows[0]["read_support"], "1")
            self.assertEqual(rows[0]["support_margin"], "1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_regression_review_rows"], "1")
            self.assertEqual(summary_row["left_candidate_rows"], "1")

    def test_recovers_reverse_oriented_right_terminal_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nGGGGTTTT\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tsafe\tright\t4\t"
                "rec1\t-\tright_terminal_extend_reverse\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nAAAACCCCGGGG\n+\n############\n")
            out = root / "candidates.tsv"
            summary = root / "summary.tsv"
            fasta = root / "extensions.fa"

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
                    "--left",
                    str(reads),
                    "--min-anchor",
                    "4",
                    "--max-overlap",
                    "4",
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

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "candidate")
            self.assertEqual(row["record_orientation"], "-")
            self.assertEqual(row["terminal_side"], "right")
            self.assertEqual(row["extension_sequence"], "GGGGTTTT")

            fasta_rows = read_fasta(fasta)
            self.assertEqual(fasta_rows[0][1], "AAAACCCCGGGGTTTT")

    def test_reports_near_and_distant_extension_conflicts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nCCCCGGGG\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tsafe\tleft\t4\t"
                "rec1\t+\tleft_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "@r1\nAAAACCCC\n+\n########\n"
                "@r2\nAAATCCCC\n+\n########\n"
                "@r3\nTTTTCCCC\n+\n########\n"
            )
            out = root / "candidates.tsv"
            summary = root / "summary.tsv"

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
                    "--left",
                    str(reads),
                    "--min-anchor",
                    "4",
                    "--max-overlap",
                    "4",
                    "--max-extension-bases",
                    "10",
                    "--near-conflict-mismatches",
                    "1",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["extension_sequence"], "AAAT")
            self.assertEqual(row["read_support"], "1")
            self.assertEqual(row["conflicting_read_count"], "2")
            self.assertEqual(row["support_margin"], "-1")
            self.assertEqual(row["near_conflicting_read_count"], "1")
            self.assertEqual(row["distant_conflicting_read_count"], "1")
            self.assertEqual(row["distant_support_margin"], "0")

    def test_mate_containment_breaks_near_conflict_tie(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1 len=8\nCCCCGGGG\n")
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\tsafe\tleft\t4\t"
                "rec1\t+\tleft_terminal_extend\t0.7\t0.8\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@r1/1\nAAAACCCC\n+\n########\n"
                "@r2/1\nAAATCCCC\n+\n########\n"
            )
            right.write_text(
                "@r1/2\nAAAACCCCGGGG\n+\n############\n"
                "@r2/2\nTTTTAAAA\n+\n########\n"
            )
            out = root / "candidates.tsv"
            summary = root / "summary.tsv"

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
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--min-anchor",
                    "4",
                    "--max-overlap",
                    "4",
                    "--max-extension-bases",
                    "10",
                    "--near-conflict-mismatches",
                    "1",
                    "--mate-containment-min-bases",
                    "8",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["extension_sequence"], "AAAA")
            self.assertEqual(row["conflicting_read_count"], "1")
            self.assertEqual(row["near_conflicting_read_count"], "1")
            self.assertEqual(row["distant_conflicting_read_count"], "0")
            self.assertEqual(row["distant_support_margin"], "1")
            self.assertEqual(row["mate_containment_support"], "1")

    def test_reports_recursive_positive_margin_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">rec1 len=8 materialized_partial_terminal_extension=true terminal_record=seed0\n"
                "AAAACCCC\n"
            )
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tguard_roles\tterminal_side\tgap_bases\t"
                "terminal_record\trecord_orientation\tterminal_action\t"
                "interval_coverage\tkmer_coverage\n"
                "seedA\tgene1\ttx1\t\tright\t4\t"
                "rec1\t+\tright_terminal_extend\t0.7\t0.8\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nCCCCGGGG\n+\n########\n")
            out = root / "candidates.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(reads),
                    "--min-anchor",
                    "4",
                    "--max-overlap",
                    "4",
                    "--max-extension-bases",
                    "10",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "candidate")
            self.assertEqual(row["terminal_materialized_chain_depth"], "1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["positive_margin_rows"], "1")
            self.assertEqual(summary_row["gap_closed_rows"], "1")
            self.assertEqual(summary_row["positive_margin_gap_closed_rows"], "1")
            self.assertEqual(summary_row["min_anchor_overlap_rows"], "1")
            self.assertEqual(summary_row["positive_margin_min_anchor_overlap_rows"], "1")
            self.assertEqual(
                summary_row["positive_margin_non_min_anchor_overlap_rows"], "0"
            )
            self.assertEqual(summary_row["recursive_candidate_rows"], "1")
            self.assertEqual(summary_row["recursive_positive_margin_rows"], "1")
            self.assertEqual(summary_row["recursive_gap_closed_rows"], "1")
            self.assertEqual(summary_row["recursive_positive_margin_gap_closed_rows"], "1")
            self.assertEqual(
                summary_row["recursive_positive_margin_min_anchor_overlap_rows"], "1"
            )
            self.assertEqual(
                summary_row[
                    "recursive_positive_margin_non_min_anchor_overlap_rows"
                ],
                "0",
            )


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
