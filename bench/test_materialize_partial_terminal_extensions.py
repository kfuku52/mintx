#!/usr/bin/env python3
"""Tests for materialize_partial_terminal_extensions.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_partial_terminal_extensions.py")


class MaterializePartialTerminalExtensionsTest(unittest.TestCase):
    def test_requires_safe_role_by_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\tregression_review\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual([row[0].split()[0] for row in read_fasta(out)], ["rec1"])
            self.assertEqual(read_tsv(applied)[0]["status"], "filtered_role")
            self.assertEqual(read_tsv(summary)[0]["filtered_role_rows"], "1")

    def test_rejects_full_status_min_overlap_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\t"
                "target_status\tstatus\tterminal_record\trecord_orientation\t"
                "terminal_side\textension_sequence\textension_bases\t"
                "gap_bases\tread_support\tsupport_margin\t"
                "distant_support_margin\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tfull\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t10\t4\t4\t4\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--no-require-safe",
                    "--min-candidate-overlap-bases",
                    "4",
                    "--reject-full-status-min-overlap-candidates",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual([row[0].split()[0] for row in read_fasta(out)], ["rec1"])
            self.assertEqual(
                read_tsv(applied)[0]["status"],
                "filtered_full_status_min_overlap",
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_full_status_min_overlap_rows"], "1")
            self.assertEqual(
                summary_row["reject_full_status_min_overlap_candidates"], "true"
            )

    def test_rejects_full_status_nonpositive_margin_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\t"
                "target_status\tstatus\tterminal_record\trecord_orientation\t"
                "terminal_side\textension_sequence\textension_bases\t"
                "gap_bases\tread_support\tsupport_margin\t"
                "distant_support_margin\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tfull\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t10\t1\t0\t0\t6\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--no-require-safe",
                    "--min-candidate-overlap-bases",
                    "4",
                    "--reject-full-status-nonpositive-margin-candidates",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual([row[0].split()[0] for row in read_fasta(out)], ["rec1"])
            self.assertEqual(
                read_tsv(applied)[0]["status"],
                "filtered_full_status_nonpositive_margin",
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["filtered_full_status_nonpositive_margin_rows"], "1"
            )
            self.assertEqual(
                summary_row["reject_full_status_nonpositive_margin_candidates"],
                "true",
            )

    def test_near_closed_read_kmer_safe_candidate_can_bypass_safe_role(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t2\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-near-closed-read-kmer-safe",
                    "--min-near-closed-read-kmer-safe-gap-closed-fraction",
                    "1.0",
                    "--max-near-closed-read-kmer-safe-gap-remaining-bases",
                    "0",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "near_closed_read_kmer_safe",
            )
            self.assertEqual(rows[0]["read_kmer_safety_status"], "pass")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["filtered_role_rows"], "0")
            self.assertEqual(summary_row["near_closed_read_kmer_safe_rows"], "1")
            self.assertEqual(summary_row["applied_near_closed_read_kmer_safe_rows"], "1")
            self.assertEqual(summary_row["allow_near_closed_read_kmer_safe"], "true")

    def test_exact_closed_read_kmer_safe_terminal_extension_bypasses_safe_role(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t2\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-exact-closed-read-kmer-safe-terminal-extension",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "exact_closed_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_role_rows"], "0")
            self.assertEqual(summary_row["near_closed_read_kmer_safe_rows"], "0")
            self.assertEqual(summary_row["exact_closed_read_kmer_safe_rows"], "1")
            self.assertEqual(
                summary_row["applied_exact_closed_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row["allow_exact_closed_read_kmer_safe_terminal_extension"],
                "true",
            )

    def test_exact_closed_terminal_extension_reason_can_bypass_mate_containment(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t2\t2\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-exact-closed-read-kmer-safe-terminal-extension",
                    "--min-candidate-mate-containment-support",
                    "1",
                    "--allow-exact-closed-read-kmer-safe-mate-bypass",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "exact_closed_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "exact_closed_read_kmer_safe",
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_mate_containment_rows"], "0")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")

    def test_trimmed_exact_closed_read_kmer_safe_terminal_extension_is_separate_reason(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGT\t3\t2\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-trimmed-exact-closed-read-kmer-safe-terminal-extension",
                    "--max-exact-closed-read-kmer-safe-trim-overrun-bases",
                    "1",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["extension_sequence"], "GG")
            self.assertEqual(rows[0]["extension_trimmed_overrun_bases"], "1")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "trimmed_exact_closed_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["trimmed_exact_closed_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row["applied_trimmed_exact_closed_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row[
                    "allow_trimmed_exact_closed_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_trimmed_exact_chained_read_kmer_safe_requires_prefix_and_chain(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">base\nAAAATTTT\n"
                ">cycle1_1 materialized_partial_terminal_extension=true terminal_record=base\n"
                "AAAACCCC\n"
            )
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "cycle1_1\t+\tright\tGGT\t3\t2\t2\t4\n"
            )

            no_prefix_out = root / "no_prefix.fa"
            no_prefix_applied = root / "no_prefix.applied.tsv"
            no_prefix_summary = root / "no_prefix.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-trimmed-exact-chained-read-kmer-safe-terminal-extension",
                    "--max-exact-closed-read-kmer-safe-trim-overrun-bases",
                    "1",
                    "--out",
                    str(no_prefix_out),
                    "--applied-out",
                    str(no_prefix_applied),
                    "--summary-out",
                    str(no_prefix_summary),
                ],
                check=True,
            )
            no_prefix_rows = read_tsv(no_prefix_applied)
            self.assertEqual(no_prefix_rows[0]["status"], "filtered_role")
            self.assertEqual(
                read_tsv(no_prefix_summary)[0][
                    "trimmed_exact_chained_read_kmer_safe_rows"
                ],
                "0",
            )

            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-trimmed-exact-chained-read-kmer-safe-terminal-extension",
                    "--terminal-record-prefix",
                    "cycle1_",
                    "--max-exact-closed-read-kmer-safe-trim-overrun-bases",
                    "1",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["extension_sequence"], "GG")
            self.assertEqual(rows[0]["terminal_materialized_chain_depth"], "1")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "trimmed_exact_chained_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["trimmed_exact_chained_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row["applied_trimmed_exact_chained_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row[
                    "allow_trimmed_exact_chained_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_near_exact_chained_read_kmer_safe_terminal_extension_bypasses_safe_role(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">round1_rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "round1_rec1\t+\tright\tGGG\t3\t4\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--terminal-record-prefix",
                    "round1_",
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-near-exact-chained-read-kmer-safe-terminal-extension",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "near_exact_chained_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(rows[0]["gap_remaining_bases"], "1")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_role_rows"], "0")
            self.assertEqual(
                summary_row["near_exact_chained_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row["applied_near_exact_chained_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row[
                    "allow_near_exact_chained_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_near_exact_chained_read_kmer_safe_requires_prefix_filter(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">round1_rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "round1_rec1\t+\tright\tGGG\t3\t4\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-near-exact-chained-read-kmer-safe-terminal-extension",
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
            self.assertEqual(rows[0]["status"], "filtered_role")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_role_rows"], "1")
            self.assertEqual(
                summary_row["near_exact_chained_read_kmer_safe_rows"], "0"
            )

    def test_near_full_conflict_free_read_kmer_safe_can_bypass_mate_floor(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGGGG\t6\t7\t7\t0\t0\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-near-full-conflict-free-read-kmer-safe-terminal-extension",
                    "--min-near-full-conflict-free-read-kmer-safe-support",
                    "7",
                    "--min-near-full-conflict-free-read-kmer-safe-gap-closed-fraction",
                    "0.8",
                    "--min-near-full-conflict-free-read-kmer-safe-extension-bases",
                    "6",
                    "--max-near-full-conflict-free-read-kmer-safe-gap-remaining-bases",
                    "1",
                    "--min-candidate-read-support",
                    "3",
                    "--min-candidate-support-margin",
                    "3",
                    "--min-candidate-distant-support-margin",
                    "3",
                    "--min-candidate-mate-containment-support",
                    "3",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "near_full_conflict_free_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "near_full_conflict_free_read_kmer_safe",
            )
            self.assertEqual(rows[0]["gap_remaining_bases"], "1")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["near_full_conflict_free_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row["applied_near_full_conflict_free_read_kmer_safe_rows"],
                "1",
            )
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(
                summary_row[
                    "allow_near_full_conflict_free_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_left_near_full_singleton_read_kmer_safe_bypasses_global_floors(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nGGGGAA\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\tterminal_action\t"
                "extension_sequence\textension_bases\tgap_bases\tread_support\t"
                "exact_read_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tleft\tleft_terminal_extend\tGGGG\t4\t6\t1\t1\t0\t0\t0\t5\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-left-near-full-singleton-read-kmer-safe-terminal-extension",
                    "--min-left-near-full-singleton-read-kmer-safe-overlap-bases",
                    "5",
                    "--min-left-near-full-singleton-read-kmer-safe-gap-closed-fraction",
                    "0.6",
                    "--min-left-near-full-singleton-read-kmer-safe-extension-bases",
                    "4",
                    "--max-left-near-full-singleton-read-kmer-safe-extension-bases",
                    "4",
                    "--max-left-near-full-singleton-read-kmer-safe-gap-remaining-bases",
                    "2",
                    "--min-candidate-read-support",
                    "3",
                    "--min-candidate-support-margin",
                    "3",
                    "--min-candidate-distant-support-margin",
                    "3",
                    "--min-candidate-mate-containment-support",
                    "3",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["gap_remaining_bases"], "2")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "left_near_full_singleton_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(
                rows[0]["support_bypass_reason"],
                "left_near_full_singleton_read_kmer_safe",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "left_near_full_singleton_read_kmer_safe",
            )
            self.assertEqual(read_fasta(out)[-1][1], "GGGGAAAACCCC")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["left_near_full_singleton_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row[
                    "applied_left_near_full_singleton_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(summary_row["support_bypassed_rows"], "1")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(
                summary_row[
                    "allow_left_near_full_singleton_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_left_tiny_gap_singleton_read_kmer_safe_bypasses_global_floors(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nGGGGGAA\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\tterminal_action\t"
                "extension_sequence\textension_bases\tgap_bases\tread_support\t"
                "exact_read_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tleft\tleft_terminal_extend\tGGGGG\t5\t6\t1\t1\t0\t0\t0\t6\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-left-tiny-gap-singleton-read-kmer-safe-terminal-extension",
                    "--min-left-tiny-gap-singleton-read-kmer-safe-overlap-bases",
                    "6",
                    "--min-left-tiny-gap-singleton-read-kmer-safe-gap-closed-fraction",
                    "0.8",
                    "--min-left-tiny-gap-singleton-read-kmer-safe-extension-bases",
                    "5",
                    "--max-left-tiny-gap-singleton-read-kmer-safe-extension-bases",
                    "5",
                    "--max-left-tiny-gap-singleton-read-kmer-safe-gap-remaining-bases",
                    "1",
                    "--min-candidate-read-support",
                    "3",
                    "--min-candidate-support-margin",
                    "3",
                    "--min-candidate-distant-support-margin",
                    "3",
                    "--min-candidate-mate-containment-support",
                    "3",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["gap_remaining_bases"], "1")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "left_tiny_gap_singleton_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(
                rows[0]["support_bypass_reason"],
                "left_tiny_gap_singleton_read_kmer_safe",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "left_tiny_gap_singleton_read_kmer_safe",
            )
            self.assertEqual(read_fasta(out)[-1][1], "GGGGGAAAACCCC")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["left_tiny_gap_singleton_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row["applied_left_tiny_gap_singleton_read_kmer_safe_rows"],
                "1",
            )
            self.assertEqual(summary_row["support_bypassed_rows"], "1")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(
                summary_row[
                    "allow_left_tiny_gap_singleton_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_trimmed_terminal_walk_exact_read_kmer_safe_can_bypass_global_floors(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\twalk_stop_reason\t"
                "branch_points\textension_sequence\textension_bases\tgap_bases\t"
                "path_min_edge_count\tmate_containment_support\toverlap_bases\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\t"
                "rec1\t+\tright\tdead_end\t0\tGGGG\t4\t2\t2\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-walk-candidates",
                    "--allow-walk-stop-reason",
                    "dead_end",
                    "--allow-trimmed-terminal-walk-exact-read-kmer-safe-terminal-extension",
                    "--min-trimmed-terminal-walk-exact-read-kmer-safe-edge-count",
                    "2",
                    "--max-trimmed-terminal-walk-exact-read-kmer-safe-overrun-bases",
                    "2",
                    "--min-candidate-read-support",
                    "3",
                    "--min-candidate-support-margin",
                    "3",
                    "--min-candidate-distant-support-margin",
                    "3",
                    "--min-candidate-mate-containment-support",
                    "3",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["extension_sequence"], "GG")
            self.assertEqual(rows[0]["extension_trimmed_overrun_bases"], "2")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(
                rows[0]["support_bypass_reason"],
                "trimmed_terminal_walk_exact_read_kmer_safe",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "trimmed_terminal_walk_exact_read_kmer_safe",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["trimmed_terminal_walk_exact_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row[
                    "applied_trimmed_terminal_walk_exact_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(summary_row["support_bypassed_rows"], "1")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(summary_row["trimmed_overrun_bases"], "2")
            self.assertEqual(
                summary_row[
                    "allow_trimmed_terminal_walk_exact_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_bounded_terminal_walk_read_kmer_safe_can_bypass_global_floors(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\twalk_stop_reason\t"
                "branch_points\textension_sequence\textension_bases\tgap_bases\t"
                "path_min_edge_count\tmate_containment_support\toverlap_bases\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\t"
                "rec1\t+\tright\tdead_end\t0\tGGGG\t4\t8\t2\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-walk-candidates",
                    "--allow-walk-stop-reason",
                    "dead_end",
                    "--allow-bounded-terminal-walk-read-kmer-safe-terminal-extension",
                    "--min-bounded-terminal-walk-read-kmer-safe-edge-count",
                    "2",
                    "--min-bounded-terminal-walk-read-kmer-safe-gap-closed-fraction",
                    "0.5",
                    "--min-bounded-terminal-walk-read-kmer-safe-extension-bases",
                    "4",
                    "--max-bounded-terminal-walk-read-kmer-safe-gap-remaining-bases",
                    "4",
                    "--min-candidate-read-support",
                    "3",
                    "--min-candidate-support-margin",
                    "3",
                    "--min-candidate-distant-support-margin",
                    "3",
                    "--min-candidate-mate-containment-support",
                    "3",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["gap_remaining_bases"], "4")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "bounded_terminal_walk_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(
                rows[0]["support_bypass_reason"],
                "bounded_terminal_walk_read_kmer_safe",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "bounded_terminal_walk_read_kmer_safe",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["bounded_terminal_walk_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row["applied_bounded_terminal_walk_read_kmer_safe_rows"],
                "1",
            )
            self.assertEqual(summary_row["support_bypassed_rows"], "1")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(
                summary_row[
                    "allow_bounded_terminal_walk_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_long_gap_terminal_walk_read_kmer_safe_can_bypass_global_floors(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\twalk_stop_reason\t"
                "branch_points\textension_sequence\textension_bases\tgap_bases\t"
                "path_min_edge_count\tmate_containment_support\toverlap_bases\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\t"
                "rec1\t+\tright\tdead_end\t0\tGGGG\t4\t200\t2\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-walk-candidates",
                    "--allow-walk-stop-reason",
                    "dead_end",
                    "--allow-long-gap-terminal-walk-read-kmer-safe-terminal-extension",
                    "--min-long-gap-terminal-walk-read-kmer-safe-edge-count",
                    "2",
                    "--min-long-gap-terminal-walk-read-kmer-safe-extension-bases",
                    "4",
                    "--max-long-gap-terminal-walk-read-kmer-safe-gap-remaining-bases",
                    "200",
                    "--min-candidate-read-support",
                    "3",
                    "--min-candidate-support-margin",
                    "3",
                    "--min-candidate-distant-support-margin",
                    "3",
                    "--min-candidate-mate-containment-support",
                    "3",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["gap_remaining_bases"], "196")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "long_gap_terminal_walk_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(
                rows[0]["support_bypass_reason"],
                "long_gap_terminal_walk_read_kmer_safe",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "long_gap_terminal_walk_read_kmer_safe",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["long_gap_terminal_walk_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row[
                    "applied_long_gap_terminal_walk_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(summary_row["support_bypassed_rows"], "1")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(
                summary_row[
                    "allow_long_gap_terminal_walk_read_kmer_safe_terminal_extension"
                ],
                "true",
            )
            self.assertEqual(
                summary_row["min_long_gap_terminal_walk_read_kmer_safe_edge_count"],
                "2",
            )
            self.assertEqual(
                summary_row[
                    "min_long_gap_terminal_walk_read_kmer_safe_extension_bases"
                ],
                "4",
            )
            self.assertEqual(
                summary_row[
                    "max_long_gap_terminal_walk_read_kmer_safe_gap_remaining_bases"
                ],
                "200",
            )

    def test_long_left_terminal_walk_read_kmer_safe_can_bypass_global_floors(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nCCCCAAAA\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nGGGGCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\tterminal_action\t"
                "walk_stop_reason\tbranch_points\textension_sequence\t"
                "extension_bases\tgap_bases\tpath_min_edge_count\t"
                "mate_containment_support\toverlap_bases\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\t"
                "rec1\t+\tleft\tleft_terminal_extend\tdead_end\t0\t"
                "GGGG\t4\t8\t2\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-walk-candidates",
                    "--allow-walk-stop-reason",
                    "dead_end",
                    "--allow-long-left-terminal-walk-read-kmer-safe-terminal-extension",
                    "--min-long-left-terminal-walk-read-kmer-safe-edge-count",
                    "2",
                    "--min-long-left-terminal-walk-read-kmer-safe-extension-bases",
                    "4",
                    "--max-long-left-terminal-walk-read-kmer-safe-gap-remaining-bases",
                    "4",
                    "--min-candidate-read-support",
                    "3",
                    "--min-candidate-support-margin",
                    "3",
                    "--min-candidate-distant-support-margin",
                    "3",
                    "--min-candidate-mate-containment-support",
                    "3",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["gap_remaining_bases"], "4")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "long_left_terminal_walk_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(
                rows[0]["support_bypass_reason"],
                "long_left_terminal_walk_read_kmer_safe",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "long_left_terminal_walk_read_kmer_safe",
            )
            self.assertEqual(read_fasta(out)[-1][1], "GGGGCCCCAAAA")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["long_left_terminal_walk_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row[
                    "applied_long_left_terminal_walk_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(summary_row["support_bypassed_rows"], "1")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(
                summary_row[
                    "allow_long_left_terminal_walk_read_kmer_safe_terminal_extension"
                ],
                "true",
            )
            self.assertEqual(
                summary_row["min_long_left_terminal_walk_read_kmer_safe_edge_count"],
                "2",
            )
            self.assertEqual(
                summary_row[
                    "min_long_left_terminal_walk_read_kmer_safe_extension_bases"
                ],
                "4",
            )
            self.assertEqual(
                summary_row[
                    "max_long_left_terminal_walk_read_kmer_safe_gap_remaining_bases"
                ],
                "4",
            )

    def test_short_left_terminal_walk_read_kmer_safe_can_bypass_global_floors(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nCCCCAAAA\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nGGGGCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\tterminal_action\t"
                "walk_stop_reason\tbranch_points\textension_sequence\t"
                "extension_bases\tgap_bases\tpath_min_edge_count\t"
                "mate_containment_support\toverlap_bases\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\t"
                "rec1\t+\tleft\tleft_terminal_extend\tdead_end\t0\t"
                "GGGG\t4\t8\t2\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-walk-candidates",
                    "--allow-walk-stop-reason",
                    "dead_end",
                    "--allow-short-left-terminal-walk-read-kmer-safe-terminal-extension",
                    "--min-short-left-terminal-walk-read-kmer-safe-edge-count",
                    "2",
                    "--min-short-left-terminal-walk-read-kmer-safe-extension-bases",
                    "4",
                    "--max-short-left-terminal-walk-read-kmer-safe-extension-bases",
                    "4",
                    "--max-short-left-terminal-walk-read-kmer-safe-gap-remaining-bases",
                    "4",
                    "--min-candidate-read-support",
                    "3",
                    "--min-candidate-support-margin",
                    "3",
                    "--min-candidate-distant-support-margin",
                    "3",
                    "--min-candidate-mate-containment-support",
                    "3",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["gap_remaining_bases"], "4")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "short_left_terminal_walk_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(
                rows[0]["support_bypass_reason"],
                "short_left_terminal_walk_read_kmer_safe",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "short_left_terminal_walk_read_kmer_safe",
            )
            self.assertEqual(read_fasta(out)[-1][1], "GGGGCCCCAAAA")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["short_left_terminal_walk_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row[
                    "applied_short_left_terminal_walk_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(summary_row["support_bypassed_rows"], "1")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(
                summary_row[
                    "allow_short_left_terminal_walk_read_kmer_safe_terminal_extension"
                ],
                "true",
            )
            self.assertEqual(
                summary_row["min_short_left_terminal_walk_read_kmer_safe_edge_count"],
                "2",
            )
            self.assertEqual(
                summary_row[
                    "min_short_left_terminal_walk_read_kmer_safe_extension_bases"
                ],
                "4",
            )
            self.assertEqual(
                summary_row[
                    "max_short_left_terminal_walk_read_kmer_safe_extension_bases"
                ],
                "4",
            )
            self.assertEqual(
                summary_row[
                    "max_short_left_terminal_walk_read_kmer_safe_gap_remaining_bases"
                ],
                "4",
            )

    def test_single_edge_short_left_terminal_walk_read_kmer_safe_can_bypass_global_floors(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nCCCCAAAA\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nGGGGCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\tterminal_action\t"
                "walk_stop_reason\tbranch_points\textension_sequence\t"
                "extension_bases\tgap_bases\tpath_min_edge_count\t"
                "mate_containment_support\toverlap_bases\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\t"
                "rec1\t+\tleft\tleft_terminal_extend\tdead_end\t0\t"
                "GGGG\t4\t8\t1\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-walk-candidates",
                    "--allow-walk-stop-reason",
                    "dead_end",
                    "--allow-single-edge-short-left-terminal-walk-read-kmer-safe-terminal-extension",
                    "--min-single-edge-short-left-terminal-walk-read-kmer-safe-extension-bases",
                    "4",
                    "--max-single-edge-short-left-terminal-walk-read-kmer-safe-extension-bases",
                    "4",
                    "--max-single-edge-short-left-terminal-walk-read-kmer-safe-gap-remaining-bases",
                    "4",
                    "--min-candidate-read-support",
                    "2",
                    "--min-candidate-support-margin",
                    "2",
                    "--min-candidate-distant-support-margin",
                    "2",
                    "--min-candidate-mate-containment-support",
                    "2",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["read_support"], "1")
            self.assertEqual(rows[0]["gap_remaining_bases"], "4")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "single_edge_short_left_terminal_walk_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(
                rows[0]["support_bypass_reason"],
                "single_edge_short_left_terminal_walk_read_kmer_safe",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "single_edge_short_left_terminal_walk_read_kmer_safe",
            )
            self.assertEqual(read_fasta(out)[-1][1], "GGGGCCCCAAAA")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "single_edge_short_left_terminal_walk_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_single_edge_short_left_terminal_walk_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(summary_row["support_bypassed_rows"], "1")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(
                summary_row[
                    "allow_single_edge_short_left_terminal_walk_read_kmer_safe_terminal_extension"
                ],
                "true",
            )
            self.assertEqual(
                summary_row[
                    "min_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases"
                ],
                "4",
            )
            self.assertEqual(
                summary_row[
                    "max_single_edge_short_left_terminal_walk_read_kmer_safe_extension_bases"
                ],
                "4",
            )
            self.assertEqual(
                summary_row[
                    "max_single_edge_short_left_terminal_walk_read_kmer_safe_gap_remaining_bases"
                ],
                "4",
            )

    def test_strong_pair_read_kmer_safe_terminal_extension_bypasses_safe_role(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t8\t6\t1\t1\t5\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-strong-pair-read-kmer-safe-terminal-extension",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "strong_pair_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(rows[0]["read_kmer_safety_status"], "pass")
            self.assertEqual(rows[0]["gap_remaining_bases"], "4")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_role_rows"], "0")
            self.assertEqual(summary_row["strong_pair_read_kmer_safe_rows"], "1")
            self.assertEqual(
                summary_row["applied_strong_pair_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row[
                    "allow_strong_pair_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_strong_pair_read_kmer_safe_requires_mate_containment(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t8\t6\t1\t1\t4\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-strong-pair-read-kmer-safe-terminal-extension",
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
            self.assertEqual(rows[0]["status"], "filtered_role")
            self.assertEqual(rows[0]["read_kmer_safety_status"], "pass")
            self.assertEqual(rows[0]["read_kmer_safe_promotion_reason"], "")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_role_rows"], "1")
            self.assertEqual(summary_row["strong_pair_read_kmer_safe_rows"], "0")

    def test_trimmed_strong_pair_exact_read_kmer_safe_terminal_extension(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGGG\t5\t3\t5\t1\t1\t3\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-trimmed-strong-pair-exact-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "4",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "3",
                    "--max-trimmed-strong-pair-exact-read-kmer-safe-overrun-bases",
                    "2",
                    "--max-candidate-trim-overrun-bases",
                    "2",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["extension_sequence"], "GGG")
            self.assertEqual(rows[0]["extension_trimmed_overrun_bases"], "2")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "trimmed_strong_pair_exact_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["trimmed_strong_pair_exact_read_kmer_safe_rows"], "1"
            )
            self.assertEqual(
                summary_row[
                    "applied_trimmed_strong_pair_exact_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(summary_row["trimmed_overrun_bases"], "2")

    def test_trimmed_strong_pair_exact_requires_bounded_overrun(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGGG\t5\t3\t5\t1\t1\t3\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-trimmed-strong-pair-exact-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "4",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "3",
                    "--max-trimmed-strong-pair-exact-read-kmer-safe-overrun-bases",
                    "1",
                    "--max-candidate-trim-overrun-bases",
                    "2",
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
            self.assertEqual(rows[0]["status"], "filtered_role")
            self.assertEqual(rows[0]["extension_trimmed_overrun_bases"], "2")
            self.assertEqual(rows[0]["read_kmer_safe_promotion_reason"], "")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["trimmed_strong_pair_exact_read_kmer_safe_rows"], "0"
            )
            self.assertEqual(summary_row["filtered_role_rows"], "1")

    def test_chained_trimmed_exact_strong_pair_requires_prefix(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">round1_rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "round1_rec1\t+\tright\tGGGGGG\t6\t4\t4\t0\t0\t4\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--terminal-record-prefix",
                    "round1_",
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-chained-trimmed-exact-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "4",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "4",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "4",
                    "--max-trimmed-strong-pair-exact-read-kmer-safe-overrun-bases",
                    "2",
                    "--max-candidate-trim-overrun-bases",
                    "2",
                    "--max-candidate-gap-overrun-bases",
                    "0",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["extension_sequence"], "GGGG")
            self.assertEqual(rows[0]["gap_overrun_bases"], "0")
            self.assertEqual(rows[0]["extension_trimmed_overrun_bases"], "2")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "chained_trimmed_exact_strong_pair_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "chained_trimmed_exact_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_chained_trimmed_exact_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )

    def test_conflict_free_long_strong_pair_terminal_extension_bypasses_safe_role(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t12\t4\t0\t0\t4\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-conflict-free-long-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "4",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "4",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "4",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "conflict_free_long_strong_pair_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["conflict_free_long_strong_pair_read_kmer_safe_rows"],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_conflict_free_long_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )

    def test_conflict_free_long_strong_pair_requires_no_conflicts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t12\t4\t1\t1\t4\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-conflict-free-long-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "4",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "4",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "4",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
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
            self.assertEqual(rows[0]["status"], "filtered_role")
            self.assertEqual(rows[0]["read_kmer_safe_promotion_reason"], "")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["conflict_free_long_strong_pair_read_kmer_safe_rows"],
                "0",
            )
            self.assertEqual(summary_row["filtered_role_rows"], "1")

    def test_conflict_free_long_strong_pair_requires_min_extension_bases(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t12\t4\t0\t0\t4\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-conflict-free-long-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "4",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "4",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "4",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--min-strong-pair-read-kmer-safe-extension-bases",
                    "5",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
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
            self.assertEqual(rows[0]["status"], "filtered_role")
            self.assertEqual(rows[0]["read_kmer_safe_promotion_reason"], "")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["conflict_free_long_strong_pair_read_kmer_safe_rows"],
                "0",
            )
            self.assertEqual(
                summary_row["min_strong_pair_read_kmer_safe_extension_bases"],
                "5",
            )
            self.assertEqual(summary_row["filtered_role_rows"], "1")

    def test_chained_conflict_free_long_strong_pair_requires_prefix(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">round1_rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "round1_rec1\t+\tright\tGGGG\t4\t12\t4\t0\t0\t4\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--terminal-record-prefix",
                    "round1_",
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-chained-conflict-free-long-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "4",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "4",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "4",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "chained_conflict_free_long_strong_pair_read_kmer_safe_terminal_extension",
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "chained_conflict_free_long_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_chained_conflict_free_long_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )

    def test_chained_conflict_free_long_strong_pair_rejects_without_prefix(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">round1_rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "round1_rec1\t+\tright\tGGGG\t4\t12\t4\t0\t0\t4\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-chained-conflict-free-long-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "4",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "4",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "4",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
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
            self.assertEqual(rows[0]["status"], "filtered_role")
            self.assertEqual(rows[0]["read_kmer_safe_promotion_reason"], "")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "chained_conflict_free_long_strong_pair_read_kmer_safe_rows"
                ],
                "0",
            )
            self.assertEqual(summary_row["filtered_role_rows"], "1")

    def test_append_conflict_free_shared_strong_pair_requires_append_mode(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t12\t2\t0\t0\t2\t4\n"
                "ext2\tseedA\tgene1\ttx2\t\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t12\t2\t0\t0\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-conflict-free-shared-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "2",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "2",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "2",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
                    "--min-equivalent-candidate-transcripts",
                    "2",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["transcripts"], "tx1;tx2")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "append_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(len(read_fasta(out)), 2)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_conflict_free_shared_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_append_conflict_free_shared_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )

    def test_append_conflict_free_shared_strong_pair_rejects_suppression_mode(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t12\t2\t0\t0\t2\t4\n"
                "ext2\tseedA\tgene1\ttx2\t\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t12\t2\t0\t0\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-conflict-free-shared-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "2",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "2",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "2",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
                    "--min-equivalent-candidate-transcripts",
                    "2",
                    "--suppress-extended-terminal-records",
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
            self.assertEqual(
                [row["status"] for row in rows],
                ["filtered_role", "filtered_role"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_conflict_free_shared_strong_pair_read_kmer_safe_rows"
                ],
                "0",
            )
            self.assertEqual(summary_row["filtered_role_rows"], "2")

    def test_append_conflict_free_singleton_strong_pair_applies_singleton(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t12\t3\t0\t0\t3\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "3",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "3",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "3",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["transcripts"], "tx1")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "append_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(len(read_fasta(out)), 2)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_append_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )

    def test_append_conflict_free_singleton_rejects_equivalent_transcript_group(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t12\t3\t0\t0\t3\t4\n"
                "ext2\tseedA\tgene1\ttx2\t\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t12\t3\t0\t0\t3\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "3",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "3",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "3",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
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
            self.assertEqual(rows[0]["status"], "filtered_equivalent_transcripts")
            self.assertEqual(rows[0]["transcripts"], "tx1;tx2")
            self.assertEqual(
                rows[0]["reject_reason"],
                "singleton_equivalent_candidate_transcripts",
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_append_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "0",
            )
            self.assertEqual(summary_row["filtered_equivalent_transcripts_rows"], "1")

    def test_append_chained_conflict_free_singleton_requires_prefix_match(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">chain_source_1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "chain_source_1\t+\tright\tGGGG\t4\t12\t1\t0\t0\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-chained-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension",
                    "--terminal-record-prefix",
                    "chain_source_",
                    "--min-strong-pair-read-kmer-safe-support",
                    "1",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "1",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "1",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension",
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )

    def test_append_chained_conflict_free_singleton_rejects_without_prefix(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">chain_source_1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "chain_source_1\t+\tright\tGGGG\t4\t12\t1\t0\t0\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-chained-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "1",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "1",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "1",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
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
            self.assertEqual(rows[0]["status"], "filtered_role")
            self.assertEqual(rows[0]["read_kmer_safe_promotion_reason"], "")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_chained_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "0",
            )
            self.assertEqual(summary_row["filtered_role_rows"], "1")

    def test_append_rechained_conflict_free_singleton_requires_chain_depth(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">base\nAAAATTTT\n"
                ">chain_source_1 materialized_partial_terminal_extension=true terminal_record=base\n"
                "AAAACCCC\n"
                ">chain_source_2 materialized_partial_terminal_extension=true terminal_record=chain_source_1\n"
                "AAAACCCCGG\n"
            )
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "chain_source_2\t+\tright\tGG\t2\t10\t1\t0\t0\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-rechained-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension",
                    "--terminal-record-prefix",
                    "chain_source_",
                    "--min-strong-pair-read-kmer-safe-support",
                    "1",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "1",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "1",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--min-strong-pair-read-kmer-safe-extension-bases",
                    "2",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "allow_append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension"
                ],
                "true",
            )
            self.assertEqual(
                summary_row[
                    "min_append_rechained_conflict_free_singleton_terminal_depth"
                ],
                "2",
            )

    def test_append_rechained_conflict_free_singleton_rejects_shallow_chain(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">base\nAAAATTTT\n"
                ">chain_source_1 materialized_partial_terminal_extension=true terminal_record=base\n"
                "AAAACCCC\n"
            )
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "chain_source_1\t+\tright\tGG\t2\t10\t1\t0\t0\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-rechained-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension",
                    "--terminal-record-prefix",
                    "chain_source_",
                    "--min-strong-pair-read-kmer-safe-support",
                    "1",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "1",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "1",
                    "--min-strong-pair-read-kmer-safe-gap-closed-fraction",
                    "0.2",
                    "--min-strong-pair-read-kmer-safe-extension-bases",
                    "2",
                    "--max-strong-pair-read-kmer-safe-gap-remaining-bases",
                    "100",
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
            self.assertEqual(rows[0]["status"], "filtered_role")
            self.assertEqual(rows[0]["read_kmer_safe_promotion_reason"], "")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_rechained_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "0",
            )
            self.assertEqual(summary_row["filtered_role_rows"], "1")

    def test_append_near_closed_conflict_free_singleton_applies_low_support_pair(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGGGGGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGGGGGGGG\t10\t20\t1\t0\t0\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-near-closed-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "1",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "1",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "1",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGGGGGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "allow_append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_append_near_closed_conflict_free_singleton_rejects_long_remaining_gap(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGGGGGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGGGGGGGG\t10\t70\t1\t0\t0\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-near-closed-conflict-free-singleton-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-strong-pair-read-kmer-safe-support",
                    "1",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "1",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "1",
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
            self.assertEqual(rows[0]["status"], "filtered_role")
            self.assertEqual(rows[0]["read_kmer_safe_promotion_reason"], "")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_near_closed_conflict_free_singleton_strong_pair_read_kmer_safe_rows"
                ],
                "0",
            )
            self.assertEqual(summary_row["filtered_role_rows"], "1")

    def test_append_near_closed_conflict_free_shared_applies_equivalent_group(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGGGGGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGGGGGGGG\t10\t20\t1\t0\t0\t1\t4\n"
                "ext2\tseedA\tgene1\ttx2\t\tcandidate\t"
                "rec1\t+\tright\tGGGGGGGGGG\t10\t20\t1\t0\t0\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-near-closed-conflict-free-shared-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-equivalent-candidate-transcripts",
                    "2",
                    "--min-strong-pair-read-kmer-safe-support",
                    "1",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "1",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "1",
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
            self.assertEqual(len([row for row in rows if row["status"] == "applied"]), 1)
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["transcripts"], "tx1;tx2")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGGGGGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "allow_append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_append_near_closed_conflict_free_shared_rejects_singleton_group(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGGGGGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGGGGGGGG\t10\t20\t1\t0\t0\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-near-closed-conflict-free-shared-strong-pair-read-kmer-safe-terminal-extension",
                    "--min-equivalent-candidate-transcripts",
                    "2",
                    "--min-strong-pair-read-kmer-safe-support",
                    "1",
                    "--min-strong-pair-read-kmer-safe-support-margin",
                    "1",
                    "--min-strong-pair-read-kmer-safe-mate-containment-support",
                    "1",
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
            self.assertEqual(rows[0]["status"], "filtered_equivalent_transcripts")
            self.assertEqual(rows[0]["reject_reason"], "min_equivalent_candidate_transcripts")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_append_near_closed_conflict_free_shared_strong_pair_read_kmer_safe_rows"
                ],
                "0",
            )

    def test_append_bounded_conflict_strong_pair_applies_with_mate_support(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGGGGGGGGGGGGGGGGGGGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGGGGGGGGGGGGGGGGGG\t20\t100\t2\t1\t1\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGGGGGGGGGGGGGGGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["append_bounded_conflict_strong_pair_read_kmer_safe_rows"],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_append_bounded_conflict_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "allow_append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_append_bounded_conflict_strong_pair_can_bypass_global_gates(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGGGGGGGGGGGGGGGGGGGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGGGGGGGGGGGGGGGGGG\t20\t100\t1\t0\t0\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension",
                    "--allow-append-bounded-conflict-strong-pair-gate-bypass",
                    "--min-append-bounded-conflict-strong-pair-read-support",
                    "1",
                    "--min-append-bounded-conflict-strong-pair-support-margin",
                    "1",
                    "--min-candidate-read-support",
                    "3",
                    "--min-candidate-support-margin",
                    "3",
                    "--min-candidate-distant-support-margin",
                    "3",
                    "--min-candidate-mate-containment-support",
                    "3",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "append_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(
                rows[0]["support_bypass_reason"],
                "append_bounded_conflict_strong_pair_read_kmer_safe",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "append_bounded_conflict_strong_pair_read_kmer_safe",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGGGGGGGGGGGGGGGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["support_bypassed_rows"], "1")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(
                summary_row["applied_support_bypassed_rows"],
                "1",
            )
            self.assertEqual(
                summary_row["applied_mate_containment_bypassed_rows"],
                "1",
            )
            self.assertEqual(
                summary_row["allow_append_bounded_conflict_strong_pair_gate_bypass"],
                "true",
            )

    def test_append_bounded_conflict_strong_pair_rejects_excess_conflicts(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGGGGGGGGGGGGGGGGGGGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGGGGGGGGGGGGGGGGGGG\t20\t100\t3\t2\t2\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension",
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
            self.assertEqual(rows[0]["status"], "filtered_role")
            self.assertEqual(rows[0]["read_kmer_safe_promotion_reason"], "")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["append_bounded_conflict_strong_pair_read_kmer_safe_rows"],
                "0",
            )
            self.assertEqual(summary_row["filtered_role_rows"], "1")

    def test_append_chained_bounded_conflict_requires_prefix_and_chain(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">cycle1_1 materialized_partial_terminal_extension=true terminal_record=rec0\n"
                "AAAACCCC\n"
            )
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGGGGGGGGGGGGGGGGGGGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "cycle1_1\t+\tright\tGGGGGGGGGGGGGGGGGGGG\t20\t100\t2\t1\t1\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-chained-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension",
                    "--terminal-record-prefix",
                    "cycle1_",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "append_chained_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGGGGGGGGGGGGGGGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_chained_bounded_conflict_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "applied_append_chained_bounded_conflict_strong_pair_read_kmer_safe_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "allow_append_chained_bounded_conflict_strong_pair_read_kmer_safe_terminal_extension"
                ],
                "true",
            )

    def test_append_chained_bounded_conflict_rejects_without_prefix(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">cycle1_1 materialized_partial_terminal_extension=true terminal_record=rec0\n"
                "AAAACCCC\n"
            )
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGGGGGGGGGGGGGGGGGGGGGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "cycle1_1\t+\tright\tGGGGGGGGGGGGGGGGGGGG\t20\t100\t2\t1\t1\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-append-chained-bounded-conflict-strong-pair-read-kmer-safe-terminal-extension",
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
            self.assertEqual(rows[0]["status"], "filtered_role")
            self.assertEqual(rows[0]["read_kmer_safe_promotion_reason"], "")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "append_chained_bounded_conflict_strong_pair_read_kmer_safe_rows"
                ],
                "0",
            )
            self.assertEqual(summary_row["filtered_role_rows"], "1")

    def test_exact_closed_read_kmer_safe_can_bypass_mate_containment_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t2\t2\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-near-closed-read-kmer-safe",
                    "--min-near-closed-read-kmer-safe-gap-closed-fraction",
                    "1.0",
                    "--max-near-closed-read-kmer-safe-gap-remaining-bases",
                    "0",
                    "--min-candidate-mate-containment-support",
                    "1",
                    "--allow-exact-closed-read-kmer-safe-mate-bypass",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "near_closed_read_kmer_safe",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "exact_closed_read_kmer_safe",
            )
            self.assertEqual(rows[0]["mate_containment_support"], "0")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_mate_containment_rows"], "0")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(summary_row["applied_mate_containment_bypassed_rows"], "1")
            self.assertEqual(
                summary_row["allow_exact_closed_read_kmer_safe_mate_bypass"],
                "true",
            )

    def test_exact_closed_read_kmer_safe_mate_confirmed_singleton_bypasses_support_gates(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t2\t1\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-near-closed-read-kmer-safe",
                    "--min-near-closed-read-kmer-safe-gap-closed-fraction",
                    "1.0",
                    "--max-near-closed-read-kmer-safe-gap-remaining-bases",
                    "0",
                    "--min-candidate-read-support",
                    "2",
                    "--min-candidate-support-margin",
                    "2",
                    "--min-candidate-distant-support-margin",
                    "2",
                    "--min-candidate-mate-containment-support",
                    "1",
                    "--allow-exact-closed-read-kmer-safe-mate-confirmed-singleton",
                    "--max-exact-closed-read-kmer-safe-mate-confirmed-singleton-bases",
                    "2",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["support_bypass_reason"],
                "exact_closed_read_kmer_safe_mate_confirmed_singleton",
            )
            self.assertEqual(rows[0]["read_support"], "1")
            self.assertEqual(rows[0]["mate_containment_support"], "1")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_support_rows"], "0")
            self.assertEqual(summary_row["filtered_support_margin_rows"], "0")
            self.assertEqual(summary_row["support_bypassed_rows"], "1")
            self.assertEqual(summary_row["applied_support_bypassed_rows"], "1")
            self.assertEqual(
                summary_row[
                    "allow_exact_closed_read_kmer_safe_mate_confirmed_singleton"
                ],
                "true",
            )
            self.assertEqual(
                summary_row[
                    "max_exact_closed_read_kmer_safe_mate_confirmed_singleton_bases"
                ],
                "2",
            )
            self.assertEqual(
                summary_row[
                    "max_exact_closed_read_kmer_safe_mate_confirmed_support"
                ],
                "1",
            )

    def test_exact_closed_read_kmer_safe_mate_confirmed_support_bypass_is_bounded(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t2\t2\t0\t0\t2\t4\n"
            )
            base_cmd = [
                sys.executable,
                str(SCRIPT),
                "--component-fasta",
                str(component),
                "--terminal-extensions",
                str(candidates),
                "--left",
                str(reads),
                "--read-kmer-safety-k",
                "3",
                "--allow-exact-closed-read-kmer-safe-terminal-extension",
                "--min-candidate-read-support",
                "3",
                "--min-candidate-support-margin",
                "3",
                "--min-candidate-distant-support-margin",
                "3",
                "--min-candidate-mate-containment-support",
                "3",
                "--allow-exact-closed-read-kmer-safe-mate-confirmed-singleton",
                "--allow-exact-closed-read-kmer-safe-mate-bypass",
                "--max-exact-closed-read-kmer-safe-mate-confirmed-singleton-bases",
                "2",
            ]

            default_out = root / "default.fa"
            default_applied = root / "default.applied.tsv"
            default_summary = root / "default.summary.tsv"
            subprocess.run(
                base_cmd
                + [
                    "--out",
                    str(default_out),
                    "--applied-out",
                    str(default_applied),
                    "--summary-out",
                    str(default_summary),
                ],
                check=True,
            )
            default_rows = read_tsv(default_applied)
            self.assertEqual(default_rows[0]["status"], "filtered_support")
            self.assertEqual(default_rows[0]["support_bypass_reason"], "")

            bounded_out = root / "bounded.fa"
            bounded_applied = root / "bounded.applied.tsv"
            bounded_summary = root / "bounded.summary.tsv"
            subprocess.run(
                base_cmd
                + [
                    "--max-exact-closed-read-kmer-safe-mate-confirmed-support",
                    "2",
                    "--out",
                    str(bounded_out),
                    "--applied-out",
                    str(bounded_applied),
                    "--summary-out",
                    str(bounded_summary),
                ],
                check=True,
            )

            bounded_rows = read_tsv(bounded_applied)
            self.assertEqual(bounded_rows[0]["status"], "applied")
            self.assertEqual(
                bounded_rows[0]["support_bypass_reason"],
                "exact_closed_read_kmer_safe_mate_confirmed_low_support",
            )
            self.assertEqual(
                bounded_rows[0]["mate_containment_bypass_reason"],
                "exact_closed_read_kmer_safe",
            )
            self.assertEqual(read_fasta(bounded_out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(bounded_summary)[0]
            self.assertEqual(summary_row["support_bypassed_rows"], "1")
            self.assertEqual(summary_row["applied_support_bypassed_rows"], "1")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(
                summary_row[
                    "max_exact_closed_read_kmer_safe_mate_confirmed_support"
                ],
                "2",
            )

    def test_near_closed_mate_confirmed_low_support_bypasses_support_and_mate_gates(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCCCTT\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "support_margin\tdistant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "near_low\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tTT\t2\t4\t1\t0\t1\t0\t1\t4\n"
            )
            base_cmd = [
                sys.executable,
                str(SCRIPT),
                "--component-fasta",
                str(component),
                "--terminal-extensions",
                str(candidates),
                "--left",
                str(reads),
                "--read-kmer-safety-k",
                "3",
                "--allow-near-closed-read-kmer-safe",
                "--min-near-closed-read-kmer-safe-gap-closed-fraction",
                "0.5",
                "--max-near-closed-read-kmer-safe-gap-remaining-bases",
                "2",
                "--min-candidate-read-support",
                "3",
                "--min-candidate-support-margin",
                "3",
                "--min-candidate-distant-support-margin",
                "3",
                "--min-candidate-mate-containment-support",
                "3",
                "--min-candidate-gap-closed-fraction",
                "0.5",
                "--max-candidate-gap-overrun-bases",
                "0",
                "--max-candidate-gap-remaining-bases",
                "2",
            ]

            strict_out = root / "strict.fa"
            strict_applied = root / "strict.applied.tsv"
            strict_summary = root / "strict.summary.tsv"
            subprocess.run(
                base_cmd
                + [
                    "--out",
                    str(strict_out),
                    "--applied-out",
                    str(strict_applied),
                    "--summary-out",
                    str(strict_summary),
                ],
                check=True,
            )
            strict_rows = read_tsv(strict_applied)
            self.assertEqual(strict_rows[0]["status"], "filtered_support")
            self.assertEqual(
                strict_rows[0]["read_kmer_safe_promotion_reason"],
                "near_closed_read_kmer_safe",
            )

            capped_out = root / "capped.fa"
            capped_applied = root / "capped.applied.tsv"
            capped_summary = root / "capped.summary.tsv"
            subprocess.run(
                base_cmd
                + [
                    "--allow-near-closed-read-kmer-safe-mate-confirmed-low-support",
                    "--max-near-closed-read-kmer-safe-mate-confirmed-extension-bases",
                    "1",
                    "--out",
                    str(capped_out),
                    "--applied-out",
                    str(capped_applied),
                    "--summary-out",
                    str(capped_summary),
                ],
                check=True,
            )
            capped_rows = read_tsv(capped_applied)
            self.assertEqual(capped_rows[0]["status"], "filtered_support")

            bypass_out = root / "bypass.fa"
            bypass_applied = root / "bypass.applied.tsv"
            bypass_summary = root / "bypass.summary.tsv"
            subprocess.run(
                base_cmd
                + [
                    "--allow-near-closed-read-kmer-safe-mate-confirmed-low-support",
                    "--max-near-closed-read-kmer-safe-mate-confirmed-extension-bases",
                    "2",
                    "--out",
                    str(bypass_out),
                    "--applied-out",
                    str(bypass_applied),
                    "--summary-out",
                    str(bypass_summary),
                ],
                check=True,
            )

            rows = read_tsv(bypass_applied)
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(
                rows[0]["support_bypass_reason"],
                "near_closed_read_kmer_safe_mate_confirmed_low_support",
            )
            self.assertEqual(
                rows[0]["mate_containment_bypass_reason"],
                "near_closed_read_kmer_safe_mate_confirmed_low_support",
            )
            self.assertEqual(read_fasta(bypass_out)[-1][1], "AAAACCCCTT")
            summary_row = read_tsv(bypass_summary)[0]
            self.assertEqual(summary_row["support_bypassed_rows"], "1")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "1")
            self.assertEqual(
                summary_row[
                    "allow_near_closed_read_kmer_safe_mate_confirmed_low_support"
                ],
                "true",
            )
            self.assertEqual(
                summary_row[
                    "max_near_closed_read_kmer_safe_mate_confirmed_extension_bases"
                ],
                "2",
            )

    def test_exact_closed_read_kmer_safe_trim_overrun_cap_is_bounded(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "distant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGTT\t4\t2\t2\t0\t0\t2\t4\n"
            )
            base_cmd = [
                sys.executable,
                str(SCRIPT),
                "--component-fasta",
                str(component),
                "--terminal-extensions",
                str(candidates),
                "--left",
                str(reads),
                "--read-kmer-safety-k",
                "3",
                "--allow-exact-closed-read-kmer-safe-terminal-extension",
                "--min-candidate-read-support",
                "3",
                "--min-candidate-support-margin",
                "3",
                "--min-candidate-distant-support-margin",
                "3",
                "--min-candidate-mate-containment-support",
                "3",
                "--allow-exact-closed-read-kmer-safe-mate-confirmed-singleton",
                "--allow-exact-closed-read-kmer-safe-mate-bypass",
                "--max-exact-closed-read-kmer-safe-mate-confirmed-support",
                "2",
                "--max-candidate-trim-overrun-bases",
                "1",
            ]

            default_out = root / "default.fa"
            default_applied = root / "default.applied.tsv"
            default_summary = root / "default.summary.tsv"
            subprocess.run(
                base_cmd
                + [
                    "--out",
                    str(default_out),
                    "--applied-out",
                    str(default_applied),
                    "--summary-out",
                    str(default_summary),
                ],
                check=True,
            )
            default_rows = read_tsv(default_applied)
            self.assertEqual(default_rows[0]["status"], "filtered_support")
            self.assertEqual(default_rows[0]["extension_trimmed_overrun_bases"], "0")
            self.assertEqual(
                read_tsv(default_summary)[0][
                    "max_exact_closed_read_kmer_safe_trim_overrun_bases"
                ],
                "-1",
            )

            bounded_out = root / "bounded.fa"
            bounded_applied = root / "bounded.applied.tsv"
            bounded_summary = root / "bounded.summary.tsv"
            subprocess.run(
                base_cmd
                + [
                    "--max-exact-closed-read-kmer-safe-trim-overrun-bases",
                    "2",
                    "--out",
                    str(bounded_out),
                    "--applied-out",
                    str(bounded_applied),
                    "--summary-out",
                    str(bounded_summary),
                ],
                check=True,
            )

            bounded_rows = read_tsv(bounded_applied)
            self.assertEqual(bounded_rows[0]["status"], "applied")
            self.assertEqual(bounded_rows[0]["extension_sequence"], "GG")
            self.assertEqual(bounded_rows[0]["extension_trimmed_overrun_bases"], "2")
            self.assertEqual(
                bounded_rows[0]["read_kmer_safe_promotion_reason"],
                "exact_closed_read_kmer_safe_terminal_extension",
            )
            self.assertEqual(
                bounded_rows[0]["support_bypass_reason"],
                "exact_closed_read_kmer_safe_mate_confirmed_low_support",
            )
            self.assertEqual(
                bounded_rows[0]["mate_containment_bypass_reason"],
                "exact_closed_read_kmer_safe",
            )
            self.assertEqual(read_fasta(bounded_out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(bounded_summary)[0]
            self.assertEqual(summary_row["trimmed_overrun_rows"], "1")
            self.assertEqual(summary_row["trimmed_overrun_bases"], "2")
            self.assertEqual(
                summary_row["max_exact_closed_read_kmer_safe_trim_overrun_bases"],
                "2",
            )

    def test_exact_closed_read_kmer_safe_singleton_support_bypass_respects_max_bases(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t2\t1\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-near-closed-read-kmer-safe",
                    "--min-near-closed-read-kmer-safe-gap-closed-fraction",
                    "1.0",
                    "--max-near-closed-read-kmer-safe-gap-remaining-bases",
                    "0",
                    "--min-candidate-read-support",
                    "2",
                    "--min-candidate-support-margin",
                    "2",
                    "--min-candidate-distant-support-margin",
                    "2",
                    "--min-candidate-mate-containment-support",
                    "1",
                    "--allow-exact-closed-read-kmer-safe-mate-confirmed-singleton",
                    "--max-exact-closed-read-kmer-safe-mate-confirmed-singleton-bases",
                    "1",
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
            self.assertEqual(rows[0]["status"], "filtered_support")
            self.assertEqual(rows[0]["support_bypass_reason"], "")
            self.assertEqual(rows[0]["reject_reason"], "min_candidate_read_support")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_support_rows"], "1")
            self.assertEqual(summary_row["support_bypassed_rows"], "0")
            self.assertEqual(
                summary_row[
                    "max_exact_closed_read_kmer_safe_mate_confirmed_singleton_bases"
                ],
                "1",
            )

    def test_exact_closed_read_kmer_safe_singleton_support_bypass_requires_mate(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t2\t1\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-near-closed-read-kmer-safe",
                    "--min-near-closed-read-kmer-safe-gap-closed-fraction",
                    "1.0",
                    "--max-near-closed-read-kmer-safe-gap-remaining-bases",
                    "0",
                    "--min-candidate-read-support",
                    "2",
                    "--min-candidate-support-margin",
                    "2",
                    "--min-candidate-distant-support-margin",
                    "2",
                    "--min-candidate-mate-containment-support",
                    "1",
                    "--allow-exact-closed-read-kmer-safe-mate-confirmed-singleton",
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
            self.assertEqual(rows[0]["status"], "filtered_support")
            self.assertEqual(rows[0]["support_bypass_reason"], "")
            self.assertEqual(rows[0]["reject_reason"], "min_candidate_read_support")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_support_rows"], "1")
            self.assertEqual(summary_row["support_bypassed_rows"], "0")
            self.assertEqual(summary_row["applied_support_bypassed_rows"], "0")

    def test_exact_closed_read_kmer_safe_mate_bypass_requires_exact_gap_close(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tmate_containment_support\t"
                "overlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t4\t2\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-near-closed-read-kmer-safe",
                    "--min-near-closed-read-kmer-safe-gap-closed-fraction",
                    "0.5",
                    "--max-near-closed-read-kmer-safe-gap-remaining-bases",
                    "2",
                    "--min-candidate-mate-containment-support",
                    "1",
                    "--allow-exact-closed-read-kmer-safe-mate-bypass",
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
            self.assertEqual(rows[0]["status"], "filtered_mate_containment")
            self.assertEqual(
                rows[0]["read_kmer_safe_promotion_reason"],
                "near_closed_read_kmer_safe",
            )
            self.assertEqual(rows[0]["mate_containment_bypass_reason"], "")
            self.assertEqual(rows[0]["reject_reason"], "min_candidate_mate_containment_support")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_mate_containment_rows"], "1")
            self.assertEqual(summary_row["mate_containment_bypassed_rows"], "0")
            self.assertEqual(summary_row["applied_mate_containment_bypassed_rows"], "0")

    def test_near_closed_read_kmer_safe_requires_remaining_gap_cap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t4\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-near-closed-read-kmer-safe",
                    "--min-near-closed-read-kmer-safe-gap-closed-fraction",
                    "0.5",
                    "--max-near-closed-read-kmer-safe-gap-remaining-bases",
                    "0",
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
            self.assertEqual(rows[0]["status"], "filtered_role")
            self.assertEqual(rows[0]["read_kmer_safety_status"], "pass")
            self.assertEqual(rows[0]["read_kmer_safe_promotion_reason"], "")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_role_rows"], "1")
            self.assertEqual(summary_row["near_closed_read_kmer_safe_rows"], "0")

    def test_materializes_reverse_oriented_candidate_when_allowed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nGGGGTTTT\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\tregression_review\tcandidate\t"
                "rec1\t-\tright\tGGGG\t4\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--no-require-safe",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            records = read_fasta(out)
            self.assertEqual(records[-1][1], "AAAACCCCGGGG")
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["transcripts"], "tx1")
            self.assertEqual(read_tsv(summary)[0]["applied_regression_review_rows"], "1")

    def test_rejects_existing_extended_sequence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">rec1\n"
                "AAAACCCC\n"
                ">existing\n"
                "AAAACCCCGG\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(applied)[0]["status"], "existing_sequence")
            self.assertEqual(read_tsv(summary)[0]["existing_sequence_rows"], "1")
            self.assertEqual([row[0].split()[0] for row in read_fasta(out)], ["rec1", "existing"])

    def test_existing_extended_sequence_can_absorb_source_when_requested(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">rec1\n"
                "AAAACCCC\n"
                ">existing\n"
                "AAAACCCCGG\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--allow-existing-sequence-source-absorption",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["output_record_name"], "existing")
            self.assertEqual(applied_row["existing_sequence_absorbed"], "true")
            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["candidate_id"], "ext1")
            self.assertEqual(selected_row["output_record_name"], "existing")
            self.assertEqual([row[0].split()[0] for row in read_fasta(out)], ["existing"])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["existing_sequence_rows"], "0")
            self.assertEqual(summary_row["existing_sequence_absorbed_rows"], "1")
            self.assertEqual(summary_row["suppressed_terminal_records"], "1")
            self.assertEqual(summary_row["suppressed_terminal_record_names"], "rec1")
            self.assertEqual(
                summary_row["allow_existing_sequence_source_absorption"], "true"
            )

    def test_aggregates_equivalent_extended_sequence_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t1\t4\n"
                "ext2\tseedA\tgene1\ttx2\tsafe;calibration\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t3\t5\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            records = read_fasta(out)
            self.assertEqual([row[0].split()[0] for row in records], ["rec1", "partial_terminal_extension_1"])
            self.assertEqual(records[-1][1], "AAAACCCCGG")
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["candidate_id"], "ext1;ext2")
            self.assertEqual(applied_row["transcripts"], "tx1;tx2")
            self.assertEqual(applied_row["guard_roles"], "safe;calibration")
            self.assertEqual(applied_row["read_support"], "3")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "2")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["existing_sequence_rows"], "0")

    def test_min_candidate_read_support_filters_low_support_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\toverlap_bases\n"
                "low\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t1\t4\n"
                "high\tseedA\tgene1\ttx2\tsafe\tcandidate\t"
                "rec1\t+\tright\tTT\t2\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--min-candidate-read-support",
                    "2",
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
            self.assertEqual([row["status"] for row in rows], ["filtered_support", "applied"])
            self.assertEqual(rows[0]["candidate_id"], "low")
            self.assertEqual(rows[0]["reject_reason"], "min_candidate_read_support")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_support_rows"], "1")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["min_candidate_read_support"], "2")

    def test_min_candidate_support_margin_filters_tied_conflicts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\tconflicting_read_count\toverlap_bases\n"
                "tied\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t2\t2\t4\n"
                "clear\tseedA\tgene1\ttx2\tsafe\tcandidate\t"
                "rec1\t+\tright\tTT\t2\t2\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--min-candidate-support-margin",
                    "1",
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
            self.assertEqual([row["status"] for row in rows], ["filtered_support_margin", "applied"])
            self.assertEqual(rows[0]["reject_reason"], "min_candidate_support_margin")
            self.assertEqual(rows[0]["support_margin"], "0")
            self.assertEqual(rows[1]["candidate_id"], "clear")
            self.assertEqual(rows[1]["support_margin"], "2")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_support_margin_rows"], "1")
            self.assertEqual(summary_row["filtered_support_rows"], "0")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["min_candidate_support_margin"], "1")

    def test_min_candidate_distant_support_margin_allows_near_conflict_tie(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\tconflicting_read_count\t"
                "near_conflicting_read_count\tdistant_conflicting_read_count\toverlap_bases\n"
                "near\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t1\t1\t1\t0\t4\n"
                "distant\tseedA\tgene1\ttx2\tsafe\tcandidate\t"
                "rec1\t+\tright\tTT\t2\t1\t1\t0\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--min-candidate-support-margin",
                    "0",
                    "--min-candidate-distant-support-margin",
                    "1",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = {row["candidate_id"]: row for row in read_tsv(applied)}
            self.assertEqual(rows["near"]["status"], "applied")
            self.assertEqual(rows["near"]["support_margin"], "0")
            self.assertEqual(rows["near"]["distant_support_margin"], "1")
            self.assertEqual(rows["distant"]["status"], "filtered_distant_support_margin")
            self.assertEqual(rows["distant"]["reject_reason"], "min_candidate_distant_support_margin")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_distant_support_margin_rows"], "1")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["min_candidate_distant_support_margin"], "1")

    def test_min_candidate_mate_containment_support_filters_unpaired_extensions(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\tmate_containment_support\toverlap_bases\n"
                "unpaired\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t3\t1\t4\n"
                "paired\tseedA\tgene1\ttx2\tsafe\tcandidate\t"
                "rec1\t+\tright\tTT\t2\t3\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--min-candidate-mate-containment-support",
                    "2",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual([row["status"] for row in rows], ["filtered_mate_containment", "applied"])
            self.assertEqual(rows[0]["candidate_id"], "unpaired")
            self.assertEqual(rows[0]["mate_containment_support"], "1")
            self.assertEqual(rows[0]["reject_reason"], "min_candidate_mate_containment_support")
            self.assertEqual(rows[1]["candidate_id"], "paired")
            self.assertEqual(rows[1]["mate_containment_support"], "2")
            selected_rows = read_tsv(selected)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["status"], "applied")
            self.assertEqual(selected_rows[0]["candidate_id"], "paired")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_mate_containment_rows"], "1")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["min_candidate_mate_containment_support"], "2")
            self.assertEqual(summary_row["top_mate_containment_support"], "2")
            self.assertEqual(summary_row["selected_out"], str(selected))

    def test_requires_materialized_partial_terminal_source_when_requested(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">base\n"
                "AAAACCCC\n"
                ">chain len=8 materialized_partial_terminal_extension=true "
                "gene_id=gene1 transcript=tx1;tx2 terminal_side=right\n"
                "TTTTCCCC\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\toverlap_bases\n"
                "plain\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "base\t+\tright\tGG\t2\t2\t4\n"
                "continued\tseedA\tgene1\ttx2\tsafe\tcandidate\t"
                "chain\t+\tright\tTT\t2\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--require-materialized-partial-terminal-source",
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
            self.assertEqual(
                [row["status"] for row in rows],
                ["filtered_materialized_partial_terminal_source", "applied"],
            )
            self.assertEqual(rows[0]["candidate_id"], "plain")
            self.assertEqual(rows[0]["terminal_materialized_chain_depth"], "0")
            self.assertEqual(
                rows[0]["reject_reason"],
                "require_materialized_partial_terminal_source",
            )
            self.assertEqual(rows[1]["candidate_id"], "continued")
            self.assertEqual(rows[1]["terminal_materialized_chain_depth"], "1")
            self.assertEqual(read_fasta(out)[-1][1], "TTTTCCCCTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_materialized_partial_terminal_source_rows"], "1")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["require_materialized_partial_terminal_source"], "true")

    def test_allows_same_gene_exact_closed_materialized_source_when_requested(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">base\n"
                "AAAACCCC\n"
                ">chain len=8 materialized_partial_terminal_extension=true "
                "gene_id=gene1 transcript=tx1;tx2 terminal_record=base "
                "terminal_side=right\n"
                "TTTTCCCC\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "support_margin\tdistant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "shared\tseedA\tgene1\ttx3\t\tcandidate\t"
                "chain\t+\tright\tTT\t2\t2\t2\t0\t2\t0\t2\t4\n"
            )
            reads = root / "reads.fa"
            reads.write_text(">read1\nCCCCTT\n")

            base_cmd = [
                sys.executable,
                str(SCRIPT),
                "--component-fasta",
                str(component),
                "--terminal-extensions",
                str(candidates),
                "--require-materialized-partial-terminal-source",
                "--read-kmer-safety-k",
                "3",
                "--left",
                str(reads),
                "--allow-exact-closed-read-kmer-safe-terminal-extension",
                "--min-candidate-gap-closed-fraction",
                "1.0",
                "--max-candidate-gap-overrun-bases",
                "0",
                "--max-candidate-gap-remaining-bases",
                "0",
            ]

            strict_out = root / "strict.fa"
            strict_applied = root / "strict.applied.tsv"
            strict_summary = root / "strict.summary.tsv"
            subprocess.run(
                base_cmd
                + [
                    "--out",
                    str(strict_out),
                    "--applied-out",
                    str(strict_applied),
                    "--summary-out",
                    str(strict_summary),
                ],
                check=True,
            )
            strict_rows = read_tsv(strict_applied)
            self.assertEqual(
                strict_rows[0]["status"],
                "filtered_materialized_partial_terminal_source",
            )
            self.assertEqual(
                strict_rows[0]["read_kmer_safe_promotion_reason"],
                "exact_closed_read_kmer_safe_terminal_extension",
            )

            shared_out = root / "shared.fa"
            shared_applied = root / "shared.applied.tsv"
            shared_summary = root / "shared.summary.tsv"
            subprocess.run(
                base_cmd
                + [
                    "--allow-same-gene-exact-closed-materialized-terminal-source",
                    "--out",
                    str(shared_out),
                    "--applied-out",
                    str(shared_applied),
                    "--summary-out",
                    str(shared_summary),
                ],
                check=True,
            )

            shared_rows = read_tsv(shared_applied)
            self.assertEqual(shared_rows[0]["status"], "applied")
            self.assertEqual(shared_rows[0]["terminal_materialized_chain_depth"], "1")
            self.assertEqual(read_fasta(shared_out)[-1][1], "TTTTCCCCTT")
            summary_row = read_tsv(shared_summary)[0]
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(
                summary_row[
                    "allow_same_gene_exact_closed_materialized_terminal_source"
                ],
                "true",
            )
            self.assertEqual(
                summary_row[
                    "min_same_gene_exact_closed_materialized_terminal_source_chain_depth"
                ],
                "1",
            )

    def test_allows_same_gene_near_closed_materialized_source_when_requested(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">base\n"
                "AAAACCCC\n"
                ">chain len=8 materialized_partial_terminal_extension=true "
                "gene_id=gene1 transcript=tx1;tx2 terminal_record=base "
                "terminal_side=right\n"
                "TTTTCCCC\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "support_margin\tdistant_conflicting_read_count\tmate_containment_support\t"
                "overlap_bases\n"
                "shared\tseedA\tgene1\ttx3\t\tcandidate\t"
                "chain\t+\tright\tTT\t2\t4\t2\t0\t2\t0\t2\t4\n"
            )
            reads = root / "reads.fa"
            reads.write_text(">read1\nCCCCTT\n")

            base_cmd = [
                sys.executable,
                str(SCRIPT),
                "--component-fasta",
                str(component),
                "--terminal-extensions",
                str(candidates),
                "--require-materialized-partial-terminal-source",
                "--read-kmer-safety-k",
                "3",
                "--left",
                str(reads),
                "--allow-near-closed-read-kmer-safe",
                "--min-near-closed-read-kmer-safe-gap-closed-fraction",
                "0.5",
                "--max-near-closed-read-kmer-safe-gap-remaining-bases",
                "2",
                "--min-candidate-gap-closed-fraction",
                "0.5",
                "--max-candidate-gap-overrun-bases",
                "0",
                "--max-candidate-gap-remaining-bases",
                "2",
            ]

            strict_out = root / "strict.fa"
            strict_applied = root / "strict.applied.tsv"
            strict_summary = root / "strict.summary.tsv"
            subprocess.run(
                base_cmd
                + [
                    "--out",
                    str(strict_out),
                    "--applied-out",
                    str(strict_applied),
                    "--summary-out",
                    str(strict_summary),
                ],
                check=True,
            )
            strict_rows = read_tsv(strict_applied)
            self.assertEqual(
                strict_rows[0]["status"],
                "filtered_materialized_partial_terminal_source",
            )
            self.assertEqual(
                strict_rows[0]["read_kmer_safe_promotion_reason"],
                "near_closed_read_kmer_safe",
            )

            capped_out = root / "capped.fa"
            capped_applied = root / "capped.applied.tsv"
            capped_summary = root / "capped.summary.tsv"
            subprocess.run(
                base_cmd
                + [
                    "--allow-same-gene-near-closed-materialized-terminal-source",
                    "--max-same-gene-materialized-terminal-source-extension-bases",
                    "1",
                    "--out",
                    str(capped_out),
                    "--applied-out",
                    str(capped_applied),
                    "--summary-out",
                    str(capped_summary),
                ],
                check=True,
            )
            capped_rows = read_tsv(capped_applied)
            self.assertEqual(
                capped_rows[0]["status"],
                "filtered_materialized_partial_terminal_source",
            )

            shared_out = root / "shared.fa"
            shared_applied = root / "shared.applied.tsv"
            shared_summary = root / "shared.summary.tsv"
            subprocess.run(
                base_cmd
                + [
                    "--allow-same-gene-near-closed-materialized-terminal-source",
                    "--max-same-gene-materialized-terminal-source-extension-bases",
                    "2",
                    "--out",
                    str(shared_out),
                    "--applied-out",
                    str(shared_applied),
                    "--summary-out",
                    str(shared_summary),
                ],
                check=True,
            )

            shared_rows = read_tsv(shared_applied)
            self.assertEqual(shared_rows[0]["status"], "applied")
            self.assertEqual(shared_rows[0]["terminal_materialized_chain_depth"], "1")
            self.assertEqual(
                shared_rows[0]["read_kmer_safe_promotion_reason"],
                "near_closed_read_kmer_safe",
            )
            self.assertEqual(shared_rows[0]["gap_remaining_bases"], "2")
            self.assertEqual(read_fasta(shared_out)[-1][1], "TTTTCCCCTT")
            summary_row = read_tsv(shared_summary)[0]
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(
                summary_row[
                    "allow_same_gene_near_closed_materialized_terminal_source"
                ],
                "true",
            )
            self.assertEqual(
                summary_row[
                    "min_same_gene_near_closed_materialized_terminal_source_chain_depth"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "max_same_gene_materialized_terminal_source_extension_bases"
                ],
                "2",
            )

    def test_min_candidate_overlap_filters_short_terminal_anchors(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\tconflicting_read_count\toverlap_bases\n"
                "short\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t3\t0\t3\n"
                "long\tseedA\tgene1\ttx2\tsafe\tcandidate\t"
                "rec1\t+\tright\tTT\t2\t3\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--min-candidate-overlap-bases",
                    "4",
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
            self.assertEqual([row["status"] for row in rows], ["filtered_overlap", "applied"])
            self.assertEqual(rows[0]["candidate_id"], "short")
            self.assertEqual(rows[0]["reject_reason"], "min_candidate_overlap_bases")
            self.assertEqual(rows[1]["candidate_id"], "long")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_overlap_rows"], "1")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["min_candidate_overlap_bases"], "4")

    def test_min_candidate_gap_closed_fraction_filters_small_closure(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\tconflicting_read_count\toverlap_bases\t"
                "gap_closed_fraction\n"
                "small\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t3\t0\t4\t0.05\n"
                "large\tseedA\tgene1\ttx2\tsafe\tcandidate\t"
                "rec1\t+\tright\tTT\t2\t3\t0\t4\t0.25\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--min-candidate-gap-closed-fraction",
                    "0.1",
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
            self.assertEqual([row["status"] for row in rows], ["filtered_gap_closed", "applied"])
            self.assertEqual(rows[0]["candidate_id"], "small")
            self.assertEqual(rows[0]["reject_reason"], "min_candidate_gap_closed_fraction")
            self.assertEqual(rows[1]["candidate_id"], "large")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_gap_closed_rows"], "1")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["min_candidate_gap_closed_fraction"], "0.1")

    def test_min_candidate_gap_closed_bases_filters_tiny_closure(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\tconflicting_read_count\t"
                "overlap_bases\n"
                "tiny\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t100\t3\t0\t4\n"
                "useful\tseedA\tgene1\ttx2\tsafe\tcandidate\t"
                "rec1\t+\tright\tTTTTTT\t6\t100\t3\t0\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--min-candidate-gap-closed-bases",
                    "5",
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
            self.assertEqual(
                [row["status"] for row in rows],
                ["filtered_gap_closed_bases", "applied"],
            )
            self.assertEqual(rows[0]["candidate_id"], "tiny")
            self.assertEqual(rows[0]["reject_reason"], "min_candidate_gap_closed_bases")
            self.assertEqual(rows[1]["candidate_id"], "useful")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCTTTTTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_gap_closed_bases_rows"], "1")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["min_candidate_gap_closed_bases"], "5")

    def test_max_candidate_gap_overrun_filters_extension_past_gap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\toverlap_bases\n"
                "over\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t1\t3\t4\n"
                "inside\tseedA\tgene1\ttx2\tsafe\tcandidate\t"
                "rec1\t+\tright\tTT\t2\t2\t3\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--max-candidate-gap-overrun-bases",
                    "0",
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
            self.assertEqual([row["status"] for row in rows], ["filtered_gap_overrun", "applied"])
            self.assertEqual(rows[0]["candidate_id"], "over")
            self.assertEqual(rows[0]["gap_overrun_bases"], "1")
            self.assertEqual(rows[0]["reject_reason"], "max_candidate_gap_overrun_bases")
            self.assertEqual(rows[1]["candidate_id"], "inside")
            self.assertEqual(rows[1]["gap_overrun_bases"], "0")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_gap_overrun_rows"], "1")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["max_candidate_gap_overrun_bases"], "0")

    def test_can_trim_small_extension_overrun_to_terminal_gap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\toverlap_bases\n"
                "trim\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGGTT\t4\t2\t3\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--max-candidate-trim-overrun-bases",
                    "2",
                    "--max-candidate-gap-overrun-bases",
                    "0",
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
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["extension_sequence"], "GG")
            self.assertEqual(rows[0]["extension_bases"], "2")
            self.assertEqual(rows[0]["gap_overrun_bases"], "0")
            self.assertEqual(rows[0]["gap_remaining_bases"], "0")
            self.assertEqual(rows[0]["extension_trimmed_overrun_bases"], "2")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["trimmed_overrun_rows"], "1")
            self.assertEqual(summary_row["trimmed_overrun_bases"], "2")
            self.assertEqual(summary_row["max_candidate_trim_overrun_bases"], "2")

    def test_can_suppress_terminal_record_contained_by_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">rec1\n"
                "AAAACCCC\n"
                ">rec2\n"
                "TTTT\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--suppress-extended-terminal-records",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            records = read_fasta(out)
            self.assertEqual([row[0].split()[0] for row in records], ["rec2", "partial_terminal_extension_1"])
            self.assertEqual(records[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["added_records"], "0")
            self.assertEqual(summary_row["added_bases"], "2")
            self.assertEqual(summary_row["suppressed_terminal_records"], "1")
            self.assertEqual(summary_row["suppressed_terminal_bases"], "8")
            self.assertEqual(summary_row["suppressed_terminal_record_names"], "rec1")
            self.assertEqual(summary_row["suppress_extended_terminal_records"], "true")

    def test_can_limit_suppression_to_matching_promotion_reason(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">rec1\n"
                "AAAACCCC\n"
                ">rec2\n"
                "TTTT\n"
            )
            reads = root / "reads.fa"
            reads.write_text(">r1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tgap_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGGT\t3\t2\t2\t4\n"
            )

            matching_out = root / "matching.fa"
            matching_applied = root / "matching.applied.tsv"
            matching_summary = root / "matching.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-trimmed-exact-closed-read-kmer-safe-terminal-extension",
                    "--max-exact-closed-read-kmer-safe-trim-overrun-bases",
                    "1",
                    "--suppress-extended-terminal-records",
                    "--suppress-extended-terminal-records-promotion-reason",
                    "trimmed_exact_closed_read_kmer_safe_terminal_extension",
                    "--out",
                    str(matching_out),
                    "--applied-out",
                    str(matching_applied),
                    "--summary-out",
                    str(matching_summary),
                ],
                check=True,
            )

            records = read_fasta(matching_out)
            self.assertEqual(
                [row[0].split()[0] for row in records],
                ["rec2", "partial_terminal_extension_1"],
            )
            matching_summary_row = read_tsv(matching_summary)[0]
            self.assertEqual(
                matching_summary_row["suppressed_terminal_records"], "1"
            )
            self.assertEqual(
                matching_summary_row[
                    "suppress_extended_terminal_records_promotion_reasons"
                ],
                "trimmed_exact_closed_read_kmer_safe_terminal_extension",
            )

            mismatch_out = root / "mismatch.fa"
            mismatch_applied = root / "mismatch.applied.tsv"
            mismatch_summary = root / "mismatch.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-trimmed-exact-closed-read-kmer-safe-terminal-extension",
                    "--max-exact-closed-read-kmer-safe-trim-overrun-bases",
                    "1",
                    "--suppress-extended-terminal-records",
                    "--suppress-extended-terminal-records-promotion-reason",
                    "exact_closed_read_kmer_safe_terminal_extension",
                    "--out",
                    str(mismatch_out),
                    "--applied-out",
                    str(mismatch_applied),
                    "--summary-out",
                    str(mismatch_summary),
                ],
                check=True,
            )

            records = read_fasta(mismatch_out)
            self.assertEqual(
                [row[0].split()[0] for row in records],
                ["rec1", "rec2", "partial_terminal_extension_1"],
            )
            mismatch_summary_row = read_tsv(mismatch_summary)[0]
            self.assertEqual(
                mismatch_summary_row["suppressed_terminal_records"], "0"
            )
            self.assertEqual(mismatch_summary_row["added_records"], "1")

            preserved_out = root / "preserved.fa"
            preserved_applied = root / "preserved.applied.tsv"
            preserved_summary = root / "preserved.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--allow-trimmed-exact-closed-read-kmer-safe-terminal-extension",
                    "--max-exact-closed-read-kmer-safe-trim-overrun-bases",
                    "1",
                    "--suppress-extended-terminal-records",
                    "--suppress-extended-terminal-records-promotion-reason",
                    "trimmed_exact_closed_read_kmer_safe_terminal_extension",
                    "--preserve-suppressed-terminal-record",
                    "rec1",
                    "--out",
                    str(preserved_out),
                    "--applied-out",
                    str(preserved_applied),
                    "--summary-out",
                    str(preserved_summary),
                ],
                check=True,
            )

            records = read_fasta(preserved_out)
            self.assertEqual(
                [row[0].split()[0] for row in records],
                ["rec1", "rec2", "partial_terminal_extension_1"],
            )
            preserved_summary_row = read_tsv(preserved_summary)[0]
            self.assertEqual(
                preserved_summary_row["suppressed_terminal_records"], "0"
            )
            self.assertEqual(
                preserved_summary_row["preserve_suppressed_terminal_records"],
                "rec1",
            )

    def test_output_names_continue_after_highest_existing_prefix_index(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">partial_terminal_extension_2\n"
                "AAAACCCC\n"
                ">partial_terminal_extension_4\n"
                "TTTTGGGG\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "partial_terminal_extension_2\t+\tright\tGG\t2\t2\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(root / "summary.tsv"),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual(rows[-1]["output_record_name"], "partial_terminal_extension_5")
            records = read_fasta(out)
            self.assertEqual(records[-1][0].split()[0], "partial_terminal_extension_5")

    def test_can_materialize_terminal_walk_candidate_when_enabled(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "record_orientation\twalk_k\textension_bases\textension_sequence\t"
                "path_min_edge_count\twalk_stop_reason\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t2\trec1\t+\t21\t2\tGG\t3\tmax_extension\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--allow-walk-candidates",
                    "--no-require-safe",
                    "--min-candidate-path-edge-count",
                    "2",
                    "--allow-walk-stop-reason",
                    "max_extension",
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
            self.assertEqual(rows[-1]["status"], "applied")
            self.assertEqual(rows[-1]["source_status"], "walk_candidate")
            self.assertEqual(rows[-1]["walk_stop_reason"], "max_extension")
            self.assertEqual(rows[-1]["read_support"], "3")
            records = read_fasta(out)
            self.assertEqual(records[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_walk_rows"], "1")
            self.assertEqual(summary_row["allow_walk_candidates"], "true")
            self.assertEqual(summary_row["allow_walk_stop_reasons"], "max_extension")
            self.assertEqual(summary_row["min_candidate_path_edge_count"], "2")

    def test_near_full_gap75_selected_preset_materializes_selected_walks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "record_orientation\twalk_k\textension_bases\tgap_remaining_bases\t"
                "gap_closed_fraction\textension_sequence\tpath_min_edge_count\t"
                "walk_stop_reason\tbranch_points\tbranch_min_count_ratio\t"
                "branch_max_second_count\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t8\trec1\t+\t21\t6\t2\t0.75\tGGGGTT\t1\t"
                "dominant_branch_dead_end\t2\t2\t1\n"
                "walk2\tseedA\tgene2\ttx2\t\twalk_candidate\tright_terminal_extend\t"
                "right\t8\trec1\t+\t21\t6\t2\t0.75\tTTTTGG\t1\t"
                "dominant_branch_dead_end\t2\t1.5\t1\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--materialization-preset",
                    "near-full-gap75-selected",
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            by_candidate = {row["candidate_id"]: row for row in rows}
            self.assertEqual(by_candidate["walk1"]["status"], "applied")
            self.assertEqual(by_candidate["walk1"]["source_status"], "walk_candidate")
            self.assertEqual(
                by_candidate["walk1"]["walk_stop_reason"], "dominant_branch_dead_end"
            )
            self.assertEqual(by_candidate["walk2"]["status"], "filtered_branch")
            selected_rows = read_tsv(selected)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["candidate_id"], "walk1")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGGTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["materialization_preset"], "near-full-gap75-selected")
            self.assertEqual(summary_row["require_safe"], "false")
            self.assertEqual(summary_row["allow_walk_candidates"], "true")
            self.assertEqual(
                summary_row["allow_walk_stop_reasons"],
                "dead_end;dominant_branch_dead_end",
            )
            self.assertEqual(summary_row["min_candidate_path_edge_count"], "1")
            self.assertEqual(summary_row["max_candidate_branch_points"], "2")
            self.assertEqual(summary_row["min_candidate_branch_count_ratio"], "2.0")
            self.assertEqual(summary_row["max_candidate_branch_second_count"], "1")
            self.assertEqual(summary_row["min_candidate_gap_closed_fraction"], "0.75")
            self.assertEqual(summary_row["max_candidate_gap_overrun_bases"], "0")

    def test_branch_prefix35_preset_materializes_dominant_ambiguous_prefix(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "record_orientation\twalk_k\textension_bases\tgap_remaining_bases\t"
                "gap_closed_fraction\textension_sequence\tpath_min_edge_count\t"
                "walk_stop_reason\tbranch_points\tbranch_min_count_ratio\t"
                "branch_max_second_count\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t8\trec1\t+\t21\t3\t5\t0.375\tGGG\t1\t"
                "dominant_branch_ambiguous_prefix\t2\t5\t1\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--materialization-preset",
                    "near-full-gap75-branch-prefix35-selected",
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(rows[0]["walk_stop_reason"], "dominant_branch_ambiguous_prefix")
            self.assertEqual(read_tsv(selected)[0]["candidate_id"], "walk1")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["materialization_preset"],
                "near-full-gap75-branch-prefix35-selected",
            )
            self.assertEqual(
                summary_row["allow_walk_stop_reasons"],
                "dead_end;dominant_branch_dead_end;dominant_branch_ambiguous_prefix",
            )
            self.assertEqual(summary_row["min_candidate_branch_count_ratio"], "2.0")
            self.assertEqual(summary_row["min_candidate_gap_closed_fraction"], "0.35")

    def test_branch_prefix35_preset_filters_gap_bound_ambiguous_prefix(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "record_orientation\twalk_k\textension_bases\tgap_remaining_bases\t"
                "gap_closed_fraction\textension_sequence\tpath_min_edge_count\t"
                "walk_stop_reason\tbranch_points\tbranch_min_count_ratio\t"
                "branch_max_second_count\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t8\trec1\t+\t21\t8\t0\t1.0\tGGGGGGGG\t7\t"
                "dominant_branch_ambiguous_prefix_gap_bound\t2\t17\t1\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--materialization-preset",
                    "near-full-gap75-branch-prefix35-selected",
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual(rows[0]["status"], "filtered_walk_stop_reason")
            self.assertEqual(
                rows[0]["walk_stop_reason"],
                "dominant_branch_ambiguous_prefix_gap_bound",
            )
            self.assertEqual(rows[0]["reject_reason"], "allow_walk_stop_reason")
            self.assertEqual(read_tsv(selected), [])
            self.assertEqual(read_fasta(out), [("rec1", "AAAACCCC")])

    def test_branch_metadata_guard_filters_weak_dominant_walk(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "record_orientation\twalk_k\textension_bases\textension_sequence\t"
                "path_min_edge_count\twalk_stop_reason\tbranch_points\t"
                "branch_min_count_ratio\tbranch_max_second_count\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t10\trec1\t+\t21\t2\tGG\t4\tdominant_branch_max_extension\t"
                "1\t5\t1\n"
                "walk2\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t10\trec1\t+\t21\t2\tTT\t4\tdominant_branch_max_extension\t"
                "2\t2\t3\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--allow-walk-candidates",
                    "--allow-walk-stop-reason",
                    "dominant_branch_max_extension",
                    "--max-candidate-branch-points",
                    "1",
                    "--min-candidate-branch-count-ratio",
                    "3",
                    "--max-candidate-branch-second-count",
                    "1",
                    "--no-require-safe",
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
            self.assertEqual([row["status"] for row in rows], ["filtered_branch", "applied"])
            self.assertEqual(rows[0]["candidate_id"], "walk2")
            self.assertEqual(rows[0]["reject_reason"], "candidate_branch_metadata")
            self.assertEqual(rows[1]["candidate_id"], "walk1")
            self.assertEqual(rows[1]["branch_points"], "1")
            self.assertEqual(rows[1]["branch_min_count_ratio"], "5")
            self.assertEqual(rows[1]["branch_max_second_count"], "1")
            records = read_fasta(out)
            self.assertEqual(records[-1][1], "AAAACCCCGG")
            header_attrs = fasta_header_attrs(records[-1][0])
            self.assertEqual(header_attrs["walk_stop_reason"], "dominant_branch_max_extension")
            self.assertEqual(header_attrs["branch_points"], "1")
            self.assertEqual(header_attrs["branch_min_count_ratio"], "5")
            self.assertEqual(header_attrs["branch_max_second_count"], "1")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_walk_rows"], "1")
            self.assertEqual(summary_row["filtered_branch_rows"], "1")
            self.assertEqual(summary_row["max_candidate_branch_points"], "1")
            self.assertEqual(summary_row["min_candidate_branch_count_ratio"], "3.0")
            self.assertEqual(summary_row["max_candidate_branch_second_count"], "1")

    def test_walk_candidate_stop_reason_filter_rejects_unlisted_reason(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "record_orientation\twalk_k\textension_bases\textension_sequence\t"
                "path_min_edge_count\twalk_stop_reason\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t2\trec1\t+\t21\t2\tGG\t3\tmax_extension\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--allow-walk-candidates",
                    "--no-require-safe",
                    "--allow-walk-stop-reason",
                    "dead_end",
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
            self.assertEqual(rows[-1]["status"], "filtered_walk_stop_reason")
            self.assertEqual(rows[-1]["walk_stop_reason"], "max_extension")
            records = read_fasta(out)
            self.assertEqual([record[0].split()[0] for record in records], ["rec1"])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_rows"], "0")
            self.assertEqual(summary_row["filtered_walk_stop_reason_rows"], "1")
            self.assertEqual(summary_row["allow_walk_stop_reasons"], "dead_end")

    def test_walk_chain_continuation_requires_matching_materialized_source(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">chain1 materialized_partial_terminal_extension=true "
                "gene_id=gene1 transcript=tx1 terminal_side=right\n"
                "AAAACCCC\n"
                ">plain1\n"
                "GGGGTTTT\n"
            )
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "record_orientation\twalk_k\textension_bases\textension_sequence\t"
                "path_min_edge_count\twalk_stop_reason\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t10\tchain1\t+\t21\t2\tGG\t2\tmax_extension\n"
                "walk2\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t10\tplain1\t+\t21\t2\tCC\t2\tmax_extension\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--allow-walk-candidates",
                    "--allow-walk-stop-reason",
                    "max_extension",
                    "--require-walk-chain-continuation",
                    "--no-require-safe",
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
            self.assertEqual([row["status"] for row in rows], ["filtered_walk_chain_continuation", "applied"])
            self.assertEqual(rows[0]["terminal_record"], "plain1")
            self.assertEqual(rows[0]["reject_reason"], "require_walk_chain_continuation")
            self.assertEqual(rows[1]["terminal_record"], "chain1")
            records = read_fasta(out)
            self.assertEqual(records[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_walk_rows"], "1")
            self.assertEqual(summary_row["filtered_walk_chain_continuation_rows"], "1")
            self.assertEqual(summary_row["require_walk_chain_continuation"], "true")

    def test_candidate_filters_narrow_walk_materialization(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n>rec2\nTTTTGGGG\n")
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "record_orientation\twalk_k\textension_bases\textension_sequence\t"
                "path_min_edge_count\twalk_stop_reason\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t10\trec1\t+\t21\t2\tGG\t2\tdead_end\n"
                "walk2\tseedA\tgene2\ttx2\t\twalk_candidate\tright_terminal_extend\t"
                "right\t10\trec2\t+\t21\t2\tCC\t2\tdead_end\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--allow-walk-candidates",
                    "--allow-walk-stop-reason",
                    "dead_end",
                    "--candidate-id",
                    "walk2",
                    "--gene-id",
                    "gene2",
                    "--transcript",
                    "tx2",
                    "--terminal-record",
                    "rec2",
                    "--no-require-safe",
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
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["candidate_id"], "walk2")
            self.assertEqual(rows[0]["status"], "applied")
            records = read_fasta(out)
            self.assertEqual(records[-1][1], "TTTTGGGGCC")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "1")
            self.assertEqual(summary_row["candidate_id_filters"], "walk2")
            self.assertEqual(summary_row["gene_id_filters"], "gene2")
            self.assertEqual(summary_row["transcript_filters"], "tx2")
            self.assertEqual(summary_row["terminal_record_filters"], "rec2")

    def test_terminal_record_prefix_filter_selects_chained_sources(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">round1_rec1\nAAAACCCC\n>base_rec2\nTTTTGGGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "round1_rec1\t+\tright\tGG\t2\t1\t4\n"
                "ext2\tseedA\tgene2\ttx2\t\tcandidate\t"
                "base_rec2\t+\tright\tCC\t2\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--terminal-record-prefix",
                    "round1_",
                    "--no-require-safe",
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
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["candidate_id"], "ext1")
            self.assertEqual(rows[0]["status"], "applied")
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "1")
            self.assertEqual(summary_row["terminal_record_prefix_filters"], "round1_")

    def test_equivalent_candidate_transcript_floor_filters_singleton_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "record_orientation\twalk_k\textension_bases\textension_sequence\t"
                "path_min_edge_count\twalk_stop_reason\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t10\trec1\t+\t21\t2\tGG\t1\tdead_end\n"
                "walk2\tseedA\tgene1\ttx2\t\twalk_candidate\tright_terminal_extend\t"
                "right\t10\trec1\t+\t21\t2\tGG\t1\tdead_end\n"
                "walk3\tseedA\tgene1\ttx3\t\twalk_candidate\tright_terminal_extend\t"
                "right\t10\trec1\t+\t21\t2\tTT\t1\tdead_end\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--allow-walk-candidates",
                    "--allow-walk-stop-reason",
                    "dead_end",
                    "--min-equivalent-candidate-transcripts",
                    "2",
                    "--no-require-safe",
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
            self.assertEqual([row["status"] for row in rows], ["applied", "filtered_equivalent_transcripts"])
            self.assertEqual(rows[0]["candidate_id"], "walk1;walk2")
            self.assertEqual(rows[0]["transcripts"], "tx1;tx2")
            self.assertEqual(rows[1]["candidate_id"], "walk3")
            self.assertEqual(rows[1]["reject_reason"], "min_equivalent_candidate_transcripts")
            records = read_fasta(out)
            self.assertEqual(records[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_walk_rows"], "1")
            self.assertEqual(summary_row["filtered_equivalent_transcripts_rows"], "1")
            self.assertEqual(summary_row["min_equivalent_candidate_transcripts"], "2")

    def test_max_candidate_extension_bases_filters_long_walk(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "record_orientation\twalk_k\textension_bases\textension_sequence\t"
                "path_min_edge_count\twalk_stop_reason\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t20\trec1\t+\t21\t4\tGGGG\t1\tdead_end\n"
                "walk2\tseedA\tgene1\ttx2\t\twalk_candidate\tright_terminal_extend\t"
                "right\t20\trec1\t+\t21\t6\tTTTTTT\t1\tdead_end\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--allow-walk-candidates",
                    "--allow-walk-stop-reason",
                    "dead_end",
                    "--max-candidate-extension-bases",
                    "4",
                    "--no-require-safe",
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
            self.assertEqual([row["status"] for row in rows], ["filtered_extension_bases", "applied"])
            self.assertEqual(rows[0]["reject_reason"], "max_candidate_extension_bases")
            records = read_fasta(out)
            self.assertEqual(records[-1][1], "AAAACCCCGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_walk_rows"], "1")
            self.assertEqual(summary_row["filtered_extension_bases_rows"], "1")
            self.assertEqual(summary_row["max_candidate_extension_bases"], "4")

    def test_max_candidate_gap_remaining_filters_far_walk(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "walks.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_action\tterminal_side\tgap_bases\tterminal_record\t"
                "record_orientation\twalk_k\textension_bases\textension_sequence\t"
                "path_min_edge_count\twalk_stop_reason\n"
                "walk1\tseedA\tgene1\ttx1\t\twalk_candidate\tright_terminal_extend\t"
                "right\t20\trec1\t+\t21\t4\tGGGG\t1\tmax_extension\n"
                "walk2\tseedA\tgene1\ttx2\t\twalk_candidate\tright_terminal_extend\t"
                "right\t10\trec1\t+\t21\t8\tTTTTTTTT\t1\tmax_extension\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--allow-walk-candidates",
                    "--allow-walk-stop-reason",
                    "max_extension",
                    "--max-candidate-gap-remaining-bases",
                    "5",
                    "--no-require-safe",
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
            self.assertEqual([row["status"] for row in rows], ["filtered_gap_remaining", "applied"])
            self.assertEqual(rows[0]["gap_remaining_bases"], "16")
            self.assertEqual(rows[0]["reject_reason"], "max_candidate_gap_remaining_bases")
            self.assertEqual(rows[1]["gap_remaining_bases"], "2")
            records = read_fasta(out)
            self.assertEqual(records[-1][1], "AAAACCCCTTTTTTTT")
            attrs = fasta_header_attrs(records[-1][0])
            self.assertEqual(attrs["gap_remaining_bases"], "2")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_walk_rows"], "1")
            self.assertEqual(summary_row["filtered_gap_remaining_rows"], "1")
            self.assertEqual(summary_row["top_gap_remaining_bases"], "2")
            self.assertEqual(summary_row["max_candidate_gap_remaining_bases"], "5")

    def test_read_kmer_safe_candidate_can_bypass_safe_role_requirement(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\tregression_review\tcandidate\t"
                "rec1\t+\tright\tGGGG\t4\t2\t4\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nAAAACCCCGGGG\n+\n############\n")
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "4",
                    "--allow-read-kmer-safe",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGGGG")
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["read_kmer_safety_status"], "pass")
            self.assertEqual(applied_row["novel_extension_context_kmers"], "0")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["read_kmer_safety_promoted_rows"], "1")
            self.assertEqual(summary_row["applied_regression_review_rows"], "1")

    def test_read_kmer_safety_rejects_novel_extension_context(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\tsafe\tcandidate\t"
                "rec1\t+\tright\tTTTT\t4\t2\t4\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nAAAACCCCGGGG\n+\n############\n")
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "4",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "read_kmer_unsafe")
            self.assertEqual(applied_row["read_kmer_safety_status"], "fail")
            self.assertGreater(int(applied_row["novel_extension_context_kmers"]), 0)
            self.assertEqual(read_tsv(summary)[0]["read_kmer_safety_rejected_rows"], "1")
            self.assertEqual([row[0].split()[0] for row in read_fasta(out)], ["rec1"])

    def test_component_novel_pair_support_promotes_non_safe_terminal_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">pairA/1\nCCGG\n>pairB/1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\tmate_containment_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t2\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--component-novel-kmer-k",
                    "3",
                    "--min-component-novel-pair-support",
                    "2",
                    "--min-component-novel-pair-supported-kmers",
                    "2",
                    "--min-component-novel-pair-supported-fraction",
                    "1.0",
                    "--allow-component-novel-pair-supported",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["component_novel_kmer_status"], "pass")
            self.assertEqual(applied_row["component_novel_kmers"], "2")
            self.assertEqual(applied_row["component_novel_pair_supported_kmers"], "2")
            self.assertEqual(
                applied_row["component_novel_pair_support_promotion_reason"],
                "component_novel_pair_supported_terminal_extension",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["component_novel_pair_support_promoted_rows"], "1")
            self.assertEqual(
                summary_row["applied_component_novel_pair_support_promoted_rows"], "1"
            )

    def test_component_novel_pair_support_rejects_single_pair_novelty(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAAACCCC\n")
            reads = root / "reads.fa"
            reads.write_text(">pairA/1\nCCGG\n")
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\tmate_containment_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tGG\t2\t2\t1\t4\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--component-novel-kmer-k",
                    "3",
                    "--min-component-novel-pair-support",
                    "2",
                    "--min-component-novel-pair-supported-kmers",
                    "2",
                    "--min-component-novel-pair-supported-fraction",
                    "1.0",
                    "--allow-component-novel-pair-supported",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "component_novel_pair_support_unsafe")
            self.assertEqual(applied_row["component_novel_kmer_status"], "fail")
            self.assertEqual(applied_row["component_novel_pair_supported_kmers"], "0")
            self.assertEqual(applied_row["reject_reason"], "component_novel_pair_support_failed")
            self.assertEqual(read_tsv(summary)[0]["component_novel_pair_support_unsafe_rows"], "1")
            self.assertEqual([row[0].split()[0] for row in read_fasta(out)], ["rec1"])

    def test_secondary_component_novel_pair_support_can_rescue_high_absolute_support(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">rec1\nAAA\n")
            reads = root / "reads.fa"
            reads.write_text(
                ">pairA/1\nCCGG\n"
                ">pairB/1\nCCGG\n"
                ">pairC/1\nAAACC\n"
                ">pairD/1\nGGTT\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_record\trecord_orientation\tterminal_side\textension_sequence\t"
                "extension_bases\tread_support\tmate_containment_support\toverlap_bases\n"
                "ext1\tseedA\tgene1\ttx1\t\tcandidate\t"
                "rec1\t+\tright\tCCGGTT\t6\t2\t1\t3\n"
            )
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--terminal-extensions",
                    str(candidates),
                    "--left",
                    str(reads),
                    "--read-kmer-safety-k",
                    "3",
                    "--component-novel-kmer-k",
                    "3",
                    "--min-component-novel-pair-support",
                    "2",
                    "--min-component-novel-pair-supported-kmers",
                    "3",
                    "--min-component-novel-pair-supported-fraction",
                    "0.6",
                    "--secondary-min-component-novel-pair-supported-kmers",
                    "2",
                    "--secondary-min-component-novel-pair-supported-fraction",
                    "0.3",
                    "--no-scan-revcomp-reads",
                    "--allow-component-novel-pair-supported",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["component_novel_kmers"], "6")
            self.assertEqual(applied_row["component_novel_pair_supported_kmers"], "2")
            self.assertEqual(
                applied_row["component_novel_pair_support_reason"],
                "secondary_component_novel_pair_support",
            )
            self.assertEqual(read_fasta(out)[-1][1], "AAACCGGTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["secondary_min_component_novel_pair_supported_kmers"], "2"
            )
            self.assertEqual(
                summary_row["secondary_min_component_novel_pair_supported_fraction"], "0.3"
            )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def fasta_header_attrs(header: str) -> dict[str, str]:
    attrs = {}
    for part in header.split()[1:]:
        if "=" in part:
            key, value = part.split("=", 1)
            attrs[key] = value
    return attrs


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
