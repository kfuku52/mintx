#!/usr/bin/env python3
"""Tests for apply_partial_internal_bridge_replacements.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("apply_partial_internal_bridge_replacements.py")


class ApplyPartialInternalBridgeReplacementsTest(unittest.TestCase):
    def test_suppresses_automatic_replacement_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">keep\n"
                "AAAACCCC\n"
                ">drop\n"
                "GGGGTTTT\n"
                ">review\n"
                "CCCCAAAA\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "endpoint_record\trecommendation\n"
                "drop\tautomatic_suppression_candidate\n"
                "review\trequires_interval_guard\n"
            )
            out = root / "pruned.fa"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--replacement-candidates",
                    str(candidates),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual([record[0] for record in read_fasta(out)], ["keep", "review"])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["input_records"], "3")
            self.assertEqual(summary_row["output_records"], "2")
            self.assertEqual(summary_row["suppressed_records"], "1")
            self.assertEqual(summary_row["deferred_suppression_records"], "0")
            self.assertEqual(summary_row["suppressed_record_names"], "drop")

    def test_defers_automatic_candidates_without_remaining_container(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">keep\n"
                "AAAACCCC\n"
                ">drop_a\n"
                "GGGGTTTT\n"
                ">drop_b\n"
                "GGGGTTTTAAAA\n"
                ">stable_drop\n"
                "CCCCAAAA\n"
                ">container\n"
                "TTTTCCCCAAAA\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "endpoint_record\trecommendation\tcontaining_nonbridge_records\n"
                "drop_a\tautomatic_suppression_candidate\tdrop_b\n"
                "drop_b\tautomatic_suppression_candidate\tdrop_a\n"
                "stable_drop\tautomatic_suppression_candidate\tcontainer\n"
            )
            out = root / "pruned.fa"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--replacement-candidates",
                    str(candidates),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual(
                [record[0] for record in read_fasta(out)],
                ["keep", "drop_a", "drop_b", "container"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["suppressed_records"], "1")
            self.assertEqual(summary_row["suppressed_record_names"], "stable_drop")
            self.assertEqual(summary_row["deferred_suppression_records"], "2")

    def test_suppresses_guarded_candidates_with_remaining_bridge_container(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">keep\n"
                "AAAACCCC\n"
                ">guarded_drop\n"
                "GGGGTTTT\n"
                ">guarded_defer\n"
                "CCCCAAAA\n"
                ">bridge_keep\n"
                "TTTTGGGGTTTT\n"
                ">bridge_drop\n"
                "AAAACCCCAAAA\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "endpoint_record\trecommendation\tcontaining_bridge_records\n"
                "guarded_drop\tguarded_suppression_candidate\tbridge_keep\n"
                "guarded_defer\tguarded_suppression_candidate\tbridge_drop\n"
                "bridge_drop\tguarded_suppression_candidate\tguarded_defer\n"
            )
            out = root / "pruned.fa"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--replacement-candidates",
                    str(candidates),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--suppress-recommendation",
                    "guarded_suppression_candidate",
                ],
                check=True,
            )

            self.assertEqual(
                [record[0] for record in read_fasta(out)],
                ["keep", "guarded_defer", "bridge_keep", "bridge_drop"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["suppressed_records"], "1")
            self.assertEqual(summary_row["suppressed_record_names"], "guarded_drop")
            self.assertEqual(summary_row["deferred_suppression_records"], "2")

    def test_suppresses_bridge_pair_validated_candidates_with_remaining_bridge_container(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">keep\n"
                "AAAACCCC\n"
                ">validated_drop\n"
                "GGGGTTTT\n"
                ">validated_defer\n"
                "CCCCAAAA\n"
                ">bridge_keep\n"
                "TTTTGGGGTTTT\n"
                ">bridge_drop\n"
                "AAAACCCCAAAA\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "endpoint_record\trecommendation\tcontaining_bridge_records\n"
                "validated_drop\tbridge_pair_validated_suppression_candidate\tbridge_keep\n"
                "validated_defer\tbridge_pair_validated_suppression_candidate\tbridge_drop\n"
                "bridge_drop\tbridge_pair_validated_suppression_candidate\tvalidated_defer\n"
            )
            out = root / "pruned.fa"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--replacement-candidates",
                    str(candidates),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--suppress-recommendation",
                    "bridge_pair_validated_suppression_candidate",
                ],
                check=True,
            )

            self.assertEqual(
                [record[0] for record in read_fasta(out)],
                ["keep", "validated_defer", "bridge_keep", "bridge_drop"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["suppressed_records"], "1")
            self.assertEqual(summary_row["suppressed_record_names"], "validated_drop")
            self.assertEqual(summary_row["deferred_suppression_records"], "2")

    def test_suppresses_bridge_pair_count_validated_candidates_with_remaining_bridge_container(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            assembly.write_text(
                ">keep\n"
                "AAAACCCC\n"
                ">count_drop\n"
                "GGGGTTTT\n"
                ">count_defer\n"
                "CCCCAAAA\n"
                ">bridge_keep\n"
                "TTTTGGGGTTTT\n"
                ">bridge_drop\n"
                "AAAACCCCAAAA\n"
            )
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "endpoint_record\trecommendation\tcontaining_bridge_records\n"
                "count_drop\tbridge_pair_count_validated_suppression_candidate\tbridge_keep\n"
                "count_defer\tbridge_pair_count_validated_suppression_candidate\tbridge_drop\n"
                "bridge_drop\tbridge_pair_count_validated_suppression_candidate\tcount_defer\n"
            )
            out = root / "pruned.fa"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--replacement-candidates",
                    str(candidates),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--suppress-recommendation",
                    "bridge_pair_count_validated_suppression_candidate",
                ],
                check=True,
            )

            self.assertEqual(
                [record[0] for record in read_fasta(out)],
                ["keep", "count_defer", "bridge_keep", "bridge_drop"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["suppressed_records"], "1")
            self.assertEqual(summary_row["suppressed_record_names"], "count_drop")
            self.assertEqual(summary_row["deferred_suppression_records"], "2")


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
