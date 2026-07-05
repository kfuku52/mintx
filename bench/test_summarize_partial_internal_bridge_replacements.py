#!/usr/bin/env python3
"""Tests for summarize_partial_internal_bridge_replacements.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_partial_internal_bridge_replacements.py")


class SummarizePartialInternalBridgeReplacementsTest(unittest.TestCase):
    def test_reports_bridge_contained_and_nonbridge_contained_endpoint_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "TTTTGGGA\n"
                ">unique\n"
                "ACGTACGT\n"
                ">partial_internal_bridge_1\n"
                "AAAACCCCTTTTTGGGA\n"
                ">duplicate_container\n"
                "CCCTTTTGGGAAA\n"
                ">partial_internal_bridge_2\n"
                "ACGTACGTCCAAAACCCC\n"
            )
            applied = root / "applied.tsv"
            applied.write_text(
                "status\tleft_record\tright_record\toutput_record_name\tselected_id\t"
                "reject_reason\n"
                "applied\tleft\tright\tpartial_internal_bridge_1\tsel1\t\n"
                "applied\tunique\tleft\tpartial_internal_bridge_2\tsel2\t\n"
                "existing_sequence\tleft\tright\t\tsel3\tmaterialized_sequence_already_present\n"
                "conflict\tleft\tunique\t\tsel4\trecord_reused\n"
            )
            out = root / "replacement.tsv"
            summary = root / "replacement.summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--applied",
                    str(applied),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "3",
                ],
                check=True,
            )

            rows = {row["endpoint_record"]: row for row in read_tsv(out)}
            self.assertEqual(rows["left"]["recommendation"], "requires_interval_guard")
            self.assertEqual(rows["left"]["kmer_redundant"], "true")
            self.assertEqual(rows["left"]["containing_bridge_record_count"], "2")
            self.assertEqual(rows["left"]["existing_sequence_rows"], "1")
            self.assertEqual(rows["left"]["conflict_rows"], "1")

            self.assertEqual(rows["right"]["recommendation"], "requires_interval_guard")
            self.assertEqual(rows["right"]["containing_nonbridge_record_count"], "1")
            self.assertEqual(rows["right"]["containing_bridge_record_count"], "1")

            self.assertEqual(rows["unique"]["recommendation"], "requires_interval_guard")
            self.assertEqual(rows["unique"]["applied_bridge_rows"], "1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["endpoint_rows"], "3")
            self.assertEqual(summary_row["kmer_redundant_rows"], "3")
            self.assertEqual(summary_row["automatic_suppression_rows"], "0")
            self.assertEqual(summary_row["bridge_pair_validated_suppression_rows"], "0")
            self.assertEqual(summary_row["guarded_suppression_rows"], "0")
            self.assertEqual(summary_row["requires_interval_guard_rows"], "3")

    def test_marks_pair_supported_bridge_endpoints_as_validated_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
                ">partial_internal_bridge_1\n"
                "AAAACCCCGGGGTTTT\n"
            )
            applied = root / "applied.tsv"
            applied.write_text(
                "status\tleft_record\tright_record\toutput_record_name\t"
                "component_novel_kmers\tcomponent_novel_pair_supported_kmers\t"
                "component_novel_pair_supported_fraction\n"
                "applied\tleft\tright\tpartial_internal_bridge_1\t10\t8\t0.8\n"
            )
            out = root / "replacement.tsv"
            summary = root / "replacement.summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--applied",
                    str(applied),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "3",
                ],
                check=True,
            )

            rows = {row["endpoint_record"]: row for row in read_tsv(out)}
            self.assertEqual(
                rows["left"]["recommendation"],
                "bridge_pair_validated_suppression_candidate",
            )
            self.assertEqual(rows["left"]["bridge_pair_validated_suppression_ready"], "true")
            self.assertEqual(rows["left"]["max_applied_bridge_component_novel_kmers"], "10")
            self.assertEqual(rows["right"]["recommendation"], rows["left"]["recommendation"])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["bridge_pair_validated_suppression_rows"], "2")
            self.assertEqual(summary_row["requires_interval_guard_rows"], "0")

    def test_marks_count_supported_bridge_endpoints_as_validated_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
                ">partial_internal_bridge_1\n"
                "AAAACCCCGGGGTTTT\n"
            )
            applied = root / "applied.tsv"
            applied.write_text(
                "status\tleft_record\tright_record\toutput_record_name\t"
                "component_novel_kmers\tcomponent_novel_pair_supported_kmers\t"
                "component_novel_pair_supported_fraction\n"
                "applied\tleft\tright\tpartial_internal_bridge_1\t84\t32\t0.38\n"
            )
            out = root / "replacement.tsv"
            summary = root / "replacement.summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--applied",
                    str(applied),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "3",
                    "--min-bridge-component-novel-pair-supported-kmers-for-count",
                    "20",
                    "--min-bridge-component-novel-pair-supported-count-fraction",
                    "0.3",
                ],
                check=True,
            )

            rows = {row["endpoint_record"]: row for row in read_tsv(out)}
            self.assertEqual(
                rows["left"]["recommendation"],
                "bridge_pair_count_validated_suppression_candidate",
            )
            self.assertEqual(rows["left"]["bridge_pair_validated_suppression_ready"], "false")
            self.assertEqual(
                rows["left"]["bridge_pair_count_validated_suppression_ready"],
                "true",
            )
            self.assertEqual(rows["right"]["recommendation"], rows["left"]["recommendation"])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["bridge_pair_validated_suppression_rows"], "0")
            self.assertEqual(summary_row["bridge_pair_count_validated_suppression_rows"], "2")
            self.assertEqual(summary_row["requires_interval_guard_rows"], "0")

    def test_marks_filtered_support_nonmaterialized_endpoints_as_guarded(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">guarded\n"
                "AAAACCCC\n"
                ">plain\n"
                "GGGTTTTA\n"
                ">materialized\n"
                "CCCCAAAA\n"
                ">mat_right\n"
                "TTTCCCCA\n"
                ">partial_internal_bridge_1\n"
                "AAAACCCCGGGTTTTA\n"
                ">partial_internal_bridge_2\n"
                "CCCCAAAATTTCCCCA\n"
            )
            applied = root / "applied.tsv"
            applied.write_text(
                "status\tleft_record\tright_record\toutput_record_name\t"
                "left_materialized_endpoint\tright_materialized_endpoint\n"
                "applied\tguarded\tplain\tpartial_internal_bridge_1\tfalse\tfalse\n"
                "filtered_pair_support\tguarded\tplain\t\tfalse\tfalse\n"
                "applied\tmaterialized\tmat_right\tpartial_internal_bridge_2\ttrue\tfalse\n"
                "filtered_pair_support\tmaterialized\tmat_right\t\ttrue\tfalse\n"
            )
            out = root / "replacement.tsv"
            summary = root / "replacement.summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--applied",
                    str(applied),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "3",
                ],
                check=True,
            )

            rows = {row["endpoint_record"]: row for row in read_tsv(out)}
            self.assertEqual(rows["guarded"]["recommendation"], "guarded_suppression_candidate")
            self.assertEqual(rows["guarded"]["materialized_endpoint"], "false")
            self.assertEqual(rows["materialized"]["recommendation"], "requires_interval_guard")
            self.assertEqual(rows["materialized"]["materialized_endpoint"], "true")
            self.assertEqual(rows["materialized"]["materialized_endpoint_sides"], "left")
            self.assertEqual(read_tsv(summary)[0]["guarded_suppression_rows"], "3")

    def test_keeps_endpoint_with_unique_kmers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
                ">partial_internal_bridge_1\n"
                "AAAAGGGGTTTT\n"
            )
            applied = root / "applied.tsv"
            applied.write_text(
                "status\tleft_record\tright_record\toutput_record_name\n"
                "applied\tleft\tright\tpartial_internal_bridge_1\n"
            )
            out = root / "replacement.tsv"
            summary = root / "replacement.summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--applied",
                    str(applied),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                ],
                check=True,
            )

            rows = {row["endpoint_record"]: row for row in read_tsv(out)}
            self.assertEqual(rows["left"]["recommendation"], "keep_unique_kmers")
            self.assertEqual(rows["left"]["kmer_redundant"], "false")
            self.assertEqual(read_tsv(summary)[0]["keep_unique_kmer_rows"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
