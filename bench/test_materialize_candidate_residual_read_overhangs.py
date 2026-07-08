#!/usr/bin/env python3
"""Tests for materialize_candidate_residual_read_overhangs.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_candidate_residual_read_overhangs.py")


class MaterializeCandidateResidualReadOverhangsTest(unittest.TestCase):
    def test_appends_left_overhang_candidate_from_short_terminal_anchor(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            assembly = root / "assembly.fa"
            left = root / "reads_1.fq"
            right = root / "reads_2.fq"
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            plan.write_text(
                "label\tcandidate_id\ttranscripts\tsource_record\tterminal_side\n"
                "seedA\tres1\ttx1\tsource1\tleft\n"
            )
            assembly.write_text(">source1\nAACCGGTT\n")
            left.write_text("@r1/1\nTTTTAAAACCGG\n+\n############\n")
            right.write_text("@r1/2\nCCAACCGGTTA\n+\n###########\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    str(plan),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                    "--min-anchor-bases",
                    "4",
                    "--min-added-bases",
                    "4",
                    "--mate-source-k",
                    "4",
                    "--require-mate-source-kmer-support",
                    "--require-unique-overhang",
                    "--min-support-margin",
                    "1",
                ],
                check=True,
            )

            records = read_fasta(out)
            self.assertEqual(
                [record[0].split()[0] for record in records],
                ["source1", "residual_read_overhang_1"],
            )
            self.assertEqual(records[1][1], "TTTTAAAACCGGTT")
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["selected_overhang_sequence"], "TTTTAA")
            self.assertEqual(applied_row["distinct_overhangs"], "1")
            self.assertEqual(applied_row["selected_unique_overhang"], "true")
            self.assertEqual(applied_row["selected_mate_source_kmer_hits"], "1")
            self.assertEqual(
                applied_row["risk_class"],
                "single_read_unique_overhang_with_mate_source_support",
            )
            self.assertEqual(read_tsv(summary)[0]["appended_records"], "1")

    def test_unique_overhang_gate_rejects_competing_overhangs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            assembly = root / "assembly.fa"
            left = root / "reads_1.fq"
            right = root / "reads_2.fq"
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"
            audit = root / "audit.tsv"

            plan.write_text(
                "label\tcandidate_id\ttranscripts\tsource_record\tterminal_side\n"
                "seedA\tres1\ttx1\tsource1\tleft\n"
            )
            assembly.write_text(">source1\nAACCGGTT\n")
            left.write_text(
                "@r1/1\nTTTTAAAACCGG\n+\n############\n"
                "@r2/1\nGGGGAAAACCGG\n+\n############\n"
            )
            right.write_text(
                "@r1/2\nCCAACCGGTTA\n+\n###########\n"
                "@r2/2\nCCAACCGGTTA\n+\n###########\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    str(plan),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                    "--overhang-audit-out",
                    str(audit),
                    "--min-anchor-bases",
                    "4",
                    "--min-added-bases",
                    "4",
                    "--mate-source-k",
                    "4",
                    "--require-mate-source-kmer-support",
                    "--require-unique-overhang",
                    "--min-support-margin",
                    "0",
                ],
                check=True,
            )

            self.assertEqual(len(read_fasta(out)), 1)
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "nonunique_overhang")
            self.assertEqual(applied_row["distinct_overhangs"], "2")
            self.assertEqual(applied_row["support_margin"], "0")
            self.assertEqual(read_tsv(summary)[0]["appended_records"], "0")
            audit_rows = read_tsv(audit)
            self.assertEqual(len(audit_rows), 2)
            self.assertEqual(
                [row["selected_overhang"] for row in audit_rows],
                ["true", "false"],
            )
            self.assertEqual(
                [row["mate_source_kmer_hits"] for row in audit_rows],
                ["1", "1"],
            )

    def test_overhang_selection_prefers_mate_source_support_on_tie(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            assembly = root / "assembly.fa"
            left = root / "reads_1.fq"
            right = root / "reads_2.fq"
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            plan.write_text(
                "label\tcandidate_id\ttranscripts\tsource_record\tterminal_side\n"
                "seedA\tres1\ttx1\tsource1\tright\n"
            )
            assembly.write_text(">source1\nAACCGGTT\n")
            left.write_text(
                "@r1/1\nCCCCCCCC\n+\n########\n"
                "@r2/1\nAACCAAAA\n+\n########\n"
            )
            right.write_text(
                "@r1/2\nAACCGGTTTTTT\n+\n############\n"
                "@r2/2\nAACCGGTTAAAA\n+\n############\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    str(plan),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                    "--min-anchor-bases",
                    "4",
                    "--min-added-bases",
                    "4",
                    "--mate-source-k",
                    "4",
                    "--require-unique-overhang",
                    "--min-support-margin",
                    "0",
                ],
                check=True,
            )

            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["selected_overhang_sequence"], "AAAA")
            self.assertEqual(applied_row["selected_mate_source_kmer_hits"], "1")
            self.assertEqual(applied_row["status"], "nonunique_overhang")

    def test_nested_overhang_family_can_relax_unique_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            assembly = root / "assembly.fa"
            left = root / "reads_1.fq"
            right = root / "reads_2.fq"
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            plan.write_text(
                "label\tcandidate_id\ttranscripts\tsource_record\tterminal_side\n"
                "seedA\tres1\ttx1\tsource1\tleft\n"
            )
            assembly.write_text(">source1\nAACCGGTT\n")
            left.write_text(
                "@r1/1\nTTTTAAAACCGG\n+\n############\n"
                "@r2/1\nTTAAAACCGG\n+\n##########\n"
            )
            right.write_text(
                "@r1/2\nCCAACCGGTTA\n+\n###########\n"
                "@r2/2\nCCAACCGGTTA\n+\n###########\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    str(plan),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                    "--min-anchor-bases",
                    "4",
                    "--min-added-bases",
                    "4",
                    "--mate-source-k",
                    "4",
                    "--require-mate-source-kmer-support",
                    "--require-unique-overhang",
                    "--min-support-margin",
                    "1",
                    "--allow-nested-overhang-family",
                ],
                check=True,
            )

            records = read_fasta(out)
            self.assertEqual(len(records), 2)
            self.assertEqual(records[1][1], "TTTTAAAACCGGTT")
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["support_margin"], "0")
            self.assertEqual(applied_row["distinct_overhangs"], "2")
            self.assertEqual(applied_row["selected_unique_overhang"], "false")
            self.assertEqual(applied_row["selected_nested_overhang_family"], "true")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["appended_records"], "1")
            self.assertEqual(summary_row["nested_overhang_family_rows"], "1")

    def test_right_nested_overhang_family_uses_prefix_alignment(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            assembly = root / "assembly.fa"
            left = root / "reads_1.fq"
            right = root / "reads_2.fq"
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            plan.write_text(
                "label\tcandidate_id\ttranscripts\tsource_record\tterminal_side\n"
                "seedA\tres1\ttx1\tsource1\tright\n"
            )
            assembly.write_text(">source1\nAACCGGTT\n")
            left.write_text(
                "@r1/1\nAACCAAAA\n+\n########\n"
                "@r2/1\nAACCAAAA\n+\n########\n"
            )
            right.write_text(
                "@r1/2\nAACCGGTTTTTTAA\n+\n##############\n"
                "@r2/2\nAACCGGTTTT\n+\n##########\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    str(plan),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                    "--min-anchor-bases",
                    "4",
                    "--min-added-bases",
                    "2",
                    "--mate-source-k",
                    "4",
                    "--require-mate-source-kmer-support",
                    "--require-unique-overhang",
                    "--min-support-margin",
                    "1",
                    "--allow-nested-overhang-family",
                ],
                check=True,
            )

            records = read_fasta(out)
            self.assertEqual(len(records), 2)
            self.assertEqual(records[1][1], "AACCGGTTTTTTAA")
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["support_margin"], "0")
            self.assertEqual(applied_row["distinct_overhangs"], "2")
            self.assertEqual(applied_row["selected_nested_overhang_family"], "true")
            self.assertEqual(read_tsv(summary)[0]["nested_overhang_family_rows"], "1")

    def test_top_support_fuzzy_nested_family_ignores_lower_support_noise(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            assembly = root / "assembly.fa"
            left = root / "reads_1.fq"
            right = root / "reads_2.fq"
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            plan.write_text(
                "label\tcandidate_id\ttranscripts\tsource_record\tterminal_side\n"
                "seedA\tres1\ttx1\tsource1\tleft\n"
            )
            assembly.write_text(">source1\nAACCGGTT\n")
            left.write_text(
                "@r1/1\nTTTTAAAACCGG\n+\n############\n"
                "@r2/1\nTTTTAAAACCGG\n+\n############\n"
                "@r3/1\nTTATAAAACCGG\n+\n############\n"
                "@r4/1\nTTATAAAACCGG\n+\n############\n"
                "@r5/1\nGGGGTTTTAAAACCGG\n+\n################\n"
            )
            right.write_text(
                "@r1/2\nCCAACCGGTTA\n+\n###########\n"
                "@r2/2\nCCAACCGGTTA\n+\n###########\n"
                "@r3/2\nCCAACCGGTTA\n+\n###########\n"
                "@r4/2\nCCAACCGGTTA\n+\n###########\n"
                "@r5/2\nCCAACCGGTTA\n+\n###########\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    str(plan),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                    "--min-anchor-bases",
                    "4",
                    "--min-added-bases",
                    "4",
                    "--mate-source-k",
                    "4",
                    "--require-mate-source-kmer-support",
                    "--require-unique-overhang",
                    "--min-support-margin",
                    "1",
                    "--allow-nested-overhang-family",
                    "--min-nested-overhang-family-support",
                    "2",
                    "--nested-overhang-family-max-mismatches",
                    "1",
                    "--nested-overhang-family-top-support-only",
                ],
                check=True,
            )

            records = read_fasta(out)
            self.assertEqual(len(records), 2)
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["selected_overhang_support"], "2")
            self.assertGreaterEqual(int(applied_row["distinct_overhangs"]), 3)
            self.assertEqual(applied_row["support_margin"], "0")
            self.assertEqual(applied_row["selected_nested_overhang_family"], "true")
            self.assertEqual(read_tsv(summary)[0]["nested_overhang_family_rows"], "1")

    def test_mate_source_support_gate_can_reject_single_read_overhang(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            assembly = root / "assembly.fa"
            left = root / "reads_1.fq"
            right = root / "reads_2.fq"
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            plan.write_text(
                "label\tcandidate_id\ttranscripts\tsource_record\tterminal_side\n"
                "seedA\tres1\ttx1\tsource1\tleft\n"
            )
            assembly.write_text(">source1\nAACCGGTT\n")
            left.write_text("@r1/1\nTTTTAAAACCGG\n+\n############\n")
            right.write_text("@r1/2\nGGGGCCCC\n+\n########\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    str(plan),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                    "--min-anchor-bases",
                    "4",
                    "--min-added-bases",
                    "4",
                    "--mate-source-k",
                    "4",
                    "--require-mate-source-kmer-support",
                ],
                check=True,
            )

            self.assertEqual(len(read_fasta(out)), 1)
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "no_mate_source_kmer_support")
            self.assertEqual(applied_row["selected_mate_source_kmer_hits"], "0")
            self.assertEqual(read_tsv(summary)[0]["appended_records"], "0")

    def test_reports_no_overhang_without_anchor_context(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            plan = root / "plan.tsv"
            assembly = root / "assembly.fa"
            left = root / "reads_1.fq"
            right = root / "reads_2.fq"
            out = root / "out.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            plan.write_text(
                "label\tcandidate_id\ttranscripts\tsource_record\tterminal_side\n"
                "seedA\tres1\ttx1\tsource1\tright\n"
            )
            assembly.write_text(">source1\nAACCGGTT\n")
            left.write_text("@r1/1\nTTTTAAAA\n+\n########\n")
            right.write_text("@r1/2\nGGGGCCCC\n+\n########\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--plan",
                    str(plan),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                    "--min-anchor-bases",
                    "4",
                    "--min-added-bases",
                    "4",
                ],
                check=True,
            )

            self.assertEqual(len(read_fasta(out)), 1)
            self.assertEqual(read_tsv(applied)[0]["status"], "no_overhang")
            self.assertEqual(read_tsv(summary)[0]["appended_records"], "0")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    header = ""
    seq_parts = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if header:
                records.append((header, "".join(seq_parts)))
            header = line[1:]
            seq_parts = []
        else:
            seq_parts.append(line.strip())
    if header:
        records.append((header, "".join(seq_parts)))
    return records


if __name__ == "__main__":
    unittest.main()
