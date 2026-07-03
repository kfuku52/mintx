#!/usr/bin/env python3
"""Tests for probe_read_terminal_mate_unions.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("probe_read_terminal_mate_unions.py")


class ProbeReadTerminalMateUnionsTest(unittest.TestCase):
    def test_writes_terminal_overlap_union_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "applied.tsv"
            applied.write_text(
                "record_idx\trecord_path\tcomponent_id\tstep\tside\t"
                "sequence_after_max_same_component_shared_record_idx\t"
                "sequence_after_max_same_component_shared_record_path\t"
                "sequence_after_max_same_component_shared_bases\t"
                "sequence_after_max_same_component_shared_fraction\t"
                "sequence_after\n"
                "1\tu1,u2\t7\t1\tprefix\t9\tu1,u2,u3\t4\t0.5\tAAAACCCC\n"
                "2\tu4\t7\t1\tsuffix\t10\tu5\t0\t0.0\tTTTT\n"
            )
            component_fasta = root / "components.fa"
            component_fasta.write_text(
                ">MinTx_cp10\nCCCCGGGG\n"
                ">MinTx_cp11\nAAAA\n"
            )
            candidates = root / "candidates.tsv"
            fasta = root / "candidates.fa"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={applied}",
                    "--component-fasta",
                    f"sample={component_fasta}",
                    "--out",
                    str(candidates),
                    "--fasta-out",
                    str(fasta),
                    "--summary-out",
                    str(summary),
                    "--min-overlap",
                    "4",
                    "--mate-kind",
                    "sequence_after_max_shared",
                ],
                check=True,
            )

            rows = read_tsv(candidates)
            self.assertEqual(len(rows), 2)
            union = rows[0]
            self.assertEqual(union["candidate_status"], "union_candidate")
            self.assertEqual(union["union_mode"], "source_then_mate")
            self.assertEqual(union["mate_record_id"], "MinTx_cp10")
            self.assertEqual(union["path_relation"], "mate_extends_source_right")
            self.assertEqual(union["path_shared_units"], "2.000000")
            self.assertEqual(union["path_mate_unique_units"], "1.000000")
            self.assertEqual(union["overlap_bases"], "4")
            self.assertEqual(union["added_bases"], "4")
            self.assertEqual(union["candidate_bases"], "12")
            self.assertEqual(union["candidate_contains_component_records"], "2")
            self.assertEqual(union["candidate_contains_component_record_ids"], "MinTx_cp10,MinTx_cp11")
            self.assertEqual(union["candidate_contains_extra_component_records"], "1")
            self.assertEqual(union["candidate_contains_extra_component_record_ids"], "MinTx_cp11")
            self.assertEqual(union["candidate_bridge_evidence_bases"], "4")
            self.assertEqual(union["candidate_contains_component_anchor_score"], "8")
            self.assertEqual(union["candidate_contains_extra_anchor_score"], "4")
            self.assertEqual(union["candidate_sequence"], "AAAACCCCGGGG")

            rejected = rows[1]
            self.assertEqual(rejected["candidate_status"], "no_terminal_overlap")
            self.assertEqual(rejected["path_relation"], "disjoint")
            self.assertEqual(rejected["candidate_sequence"], "")

            fasta_text = fasta.read_text()
            self.assertIn(">sample_rta1_sequence_after_max_shared_MinTx_cp10", fasta_text)
            self.assertIn("AAAACCCCGGGG\n", fasta_text)
            self.assertNotIn("sample_rta2", fasta_text)

            summary_rows = {
                (row["mate_kind"], row["candidate_status"]): row
                for row in read_tsv(summary)
            }
            self.assertEqual(
                summary_rows[
                    ("sequence_after_max_shared", "union_candidate")
                ]["path_relation_majority"],
                "mate_extends_source_right",
            )
            self.assertEqual(
                summary_rows[
                    ("sequence_after_max_shared", "union_candidate")
                ]["path_mate_extends_source_rows"],
                "1",
            )
            self.assertEqual(
                summary_rows[
                    ("sequence_after_max_shared", "union_candidate")
                ]["fasta_records"],
                "1",
            )
            self.assertEqual(
                summary_rows[
                    ("sequence_after_max_shared", "union_candidate")
                ]["candidate_contains_component_records_max"],
                "2.000000",
            )
            self.assertEqual(
                summary_rows[
                    ("sequence_after_max_shared", "union_candidate")
                ]["candidate_contains_extra_component_records_max"],
                "1.000000",
            )
            self.assertEqual(
                summary_rows[
                    ("sequence_after_max_shared", "union_candidate")
                ]["candidate_bridge_evidence_bases_max"],
                "4.000000",
            )
            self.assertEqual(
                summary_rows[
                    ("sequence_after_max_shared", "union_candidate")
                ]["candidate_contains_extra_anchor_score_max"],
                "4.000000",
            )
            self.assertEqual(
                summary_rows[
                    ("sequence_after_max_shared", "no_terminal_overlap")
                ]["rows"],
                "1",
            )

    def test_writes_anchor_extension_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "applied.tsv"
            applied.write_text(
                "record_idx\trecord_path\tcomponent_id\tstep\tside\t"
                "sequence_after_max_same_component_shared_record_idx\t"
                "sequence_after_max_same_component_shared_record_path\t"
                "sequence_after_max_same_component_shared_bases\t"
                "sequence_after_max_same_component_shared_fraction\t"
                "sequence_after\n"
                "1\tpathA\t7\t1\tprefix\t9\tmatePath\t8\t0.7\tGGGAAAACCCC\n"
            )
            component_fasta = root / "components.fa"
            component_fasta.write_text(">MinTx_cp10\nTTTAAAACCCCTTTT\n")
            candidates = root / "candidates.tsv"
            fasta = root / "candidates.fa"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={applied}",
                    "--component-fasta",
                    f"sample={component_fasta}",
                    "--out",
                    str(candidates),
                    "--fasta-out",
                    str(fasta),
                    "--summary-out",
                    str(summary),
                    "--min-overlap",
                    "8",
                    "--mate-kind",
                    "sequence_after_max_shared",
                    "--alignment-mode",
                    "anchor",
                ],
                check=True,
            )

            rows = read_tsv(candidates)
            self.assertEqual(len(rows), 2)
            extension = next(
                row for row in rows if row["candidate_status"] == "anchor_union_candidate"
            )
            self.assertEqual(extension["alignment_mode"], "anchor")
            self.assertEqual(extension["union_mode"], "source_left_mate_right")
            self.assertEqual(extension["source_anchor_start"], "3")
            self.assertEqual(extension["mate_anchor_start"], "3")
            self.assertEqual(extension["anchor_bases"], "8")
            self.assertEqual(extension["added_bases"], "4")
            self.assertEqual(extension["candidate_sequence"], "GGGAAAACCCCTTTT")

            nonextension = next(
                row for row in rows if row["candidate_status"] == "anchor_nonextension"
            )
            self.assertEqual(nonextension["union_mode"], "mate_left_source_right")

            fasta_text = fasta.read_text()
            self.assertIn("candidate_status=anchor_union_candidate", fasta_text)
            self.assertIn("GGGAAAACCCCTTTT\n", fasta_text)
            self.assertNotIn("TTTAAAACCCC\n", fasta_text)

    def test_path_relation_filter_rejects_internal_variants(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "applied.tsv"
            applied.write_text(
                "record_idx\trecord_path\tcomponent_id\tstep\tside\t"
                "sequence_after_max_same_component_shared_record_idx\t"
                "sequence_after_max_same_component_shared_record_path\t"
                "sequence_after_max_same_component_shared_bases\t"
                "sequence_after_max_same_component_shared_fraction\t"
                "sequence_after\n"
                "1\tu1,u2,u3\t7\t1\tprefix\t9\tu1,u4,u3\t8\t0.7\tGGGAAAACCCC\n"
            )
            component_fasta = root / "components.fa"
            component_fasta.write_text(">MinTx_cp10\nTTTAAAACCCCTTTT\n")
            candidates = root / "candidates.tsv"
            fasta = root / "candidates.fa"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={applied}",
                    "--component-fasta",
                    f"sample={component_fasta}",
                    "--out",
                    str(candidates),
                    "--fasta-out",
                    str(fasta),
                    "--summary-out",
                    str(summary),
                    "--min-overlap",
                    "8",
                    "--mate-kind",
                    "sequence_after_max_shared",
                    "--alignment-mode",
                    "anchor",
                    "--require-path-relation",
                    "terminal_extension_or_overlap",
                ],
                check=True,
            )

            rows = read_tsv(candidates)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["candidate_status"], "path_relation_filtered")
            self.assertEqual(row["path_relation"], "internal_variant_same_ends")
            self.assertEqual(row["candidate_sequence"], "")
            self.assertEqual(fasta.read_text(), "")

            summary_rows = read_tsv(summary)
            self.assertEqual(len(summary_rows), 1)
            self.assertEqual(summary_rows[0]["candidate_status"], "path_relation_filtered")
            self.assertEqual(summary_rows[0]["path_internal_variant_rows"], "1")
            self.assertEqual(summary_rows[0]["fasta_records"], "0")

    def test_component_mate_scan_adds_one_ended_terminal_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            applied = root / "applied.tsv"
            applied.write_text(
                "record_idx\trecord_path\tcomponent_id\tstep\tside\t"
                "sequence_after_max_same_component_shared_record_idx\t"
                "sequence_after_max_same_component_shared_record_path\t"
                "sequence_after_max_same_component_shared_bases\t"
                "sequence_after_max_same_component_shared_fraction\t"
                "sequence_after\n"
                "1\tu1,u2\t7\t1\tprefix\t\t\t0\t0.0\tGGGAAAACCCC\n"
            )
            component_fasta = root / "components.fa"
            component_fasta.write_text(
                ">MinTx_cp2 path=u1,u2\nGGGAAAACCCC\n"
                ">MinTx_cp3 path=u1,u3\nTTTAAAACCCCTTTT\n"
                ">MinTx_cp4 path=u1\nAAAA\n"
            )
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={applied}",
                    "--component-fasta",
                    f"sample={component_fasta}",
                    "--out",
                    str(candidates),
                    "--summary-out",
                    str(summary),
                    "--min-overlap",
                    "8",
                    "--alignment-mode",
                    "anchor",
                    "--mate-kind",
                    "sequence_after_max_shared",
                    "--component-mate-scan",
                    "one_ended_terminal",
                    "--fasta-include-contained",
                ],
                check=True,
            )

            rows = read_tsv(candidates)
            extension = next(
                row
                for row in rows
                if row["mate_kind"] == "component_one_ended_terminal_scan"
                and row["candidate_status"] == "anchor_union_candidate"
            )
            self.assertEqual(extension["mate_record_id"], "MinTx_cp3")
            self.assertEqual(extension["path_relation"], "shared_prefix")
            self.assertEqual(extension["path_one_ended_branch_risk"], "1")
            self.assertEqual(extension["path_one_ended_divergence_units"], "2.000000")
            self.assertEqual(extension["candidate_sequence"], "GGGAAAACCCCTTTT")
            self.assertEqual(extension["candidate_contains_extra_component_records"], "1")
            self.assertEqual(extension["candidate_contains_extra_component_record_ids"], "MinTx_cp4")

            summary_rows = {
                (row["mate_kind"], row["candidate_status"]): row
                for row in read_tsv(summary)
            }
            scan_summary = summary_rows[
                ("component_one_ended_terminal_scan", "anchor_union_candidate")
            ]
            self.assertEqual(scan_summary["path_one_ended_terminal_rows"], "1")
            self.assertEqual(scan_summary["path_shared_prefix_rows"], "1")
            self.assertEqual(scan_summary["path_one_ended_branch_risk_rows"], "1")
            self.assertEqual(
                scan_summary["path_one_ended_divergence_units_median"],
                "2.000000",
            )
            self.assertEqual(
                scan_summary["path_one_ended_divergence_units_max"],
                "2.000000",
            )
            self.assertEqual(scan_summary["candidate_contains_extra_component_records_max"], "1.000000")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
