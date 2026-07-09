#!/usr/bin/env python3
"""Tests for materialize_pair_graph_isoform_packs.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_pair_graph_isoform_packs.py")


class MaterializePairGraphIsoformPacksTest(unittest.TestCase):
    def test_selects_connected_within_gene_pack(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGG\n"
                ">MinTx_c1_g1_i2\nTTTTGGGGCCCC\n"
                ">MinTx_c1_g1_i3\nCCCCAAAATTTT\n"
                ">MinTx_c2_g1_i1\nGGGGAAAACCCC\n"
            )
            left.write_text(
                "@r1/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@r2/1\nTTTTGGGG\n+\nFFFFFFFF\n"
            )
            right.write_text(
                "@r1/2\nTTTTGGGG\n+\nFFFFFFFF\n"
                "@r2/2\nCCCCAAAA\n+\nFFFFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "2",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--max-packs-per-group",
                    "1",
                    "--min-linked-pair-fraction",
                    "0.5",
                    "--spacer-bases",
                    "4",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            records = read_fasta(out)
            selected = [row for row in read_tsv(detail) if row["status"] == "selected"]
            metrics = read_tsv(summary)[0]

        self.assertIn("MinTx_c1_g1_i4", records)
        self.assertEqual(records["MinTx_c1_g1_i4"], "AAAACCCCGGGGNNNNTTTTGGGGCCCCNNNNCCCCAAAATTTT")
        self.assertEqual(len(selected), 1)
        self.assertEqual(selected[0]["output_gene"], "MinTx_c1_g1")
        self.assertEqual(metrics["selected_packs"], "1")
        self.assertEqual(metrics["groups_with_selected_packs"], "1")

    def test_filters_disconnected_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGG\n"
                ">MinTx_c1_g1_i2\nTTTTGGGGCCCC\n"
                ">MinTx_c1_g1_i3\nCCCCAAAATTTT\n"
            )
            left.write_text("@r1/1\nAAAACCCC\n+\nFFFFFFFF\n")
            right.write_text("@r1/2\nAAAACCCC\n+\nFFFFFFFF\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "2",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(detail) if row["status"] == "selected"]
            metrics = read_tsv(summary)[0]

        self.assertEqual(selected, [])
        self.assertEqual(metrics["selected_packs"], "0")

    def test_caps_selected_union_records_per_gene(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGG\n"
                ">MinTx_c1_g1_i2\nTTTTGGGGCCCC\n"
                ">MinTx_c1_g1_i3\nCCCCAAAATTTT\n"
                ">MinTx_c1_g1_i4\nGGGGTTTTAAAA\n"
            )
            left.write_text(
                "@r1/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@r2/1\nTTTTGGGG\n+\nFFFFFFFF\n"
                "@r3/1\nCCCCAAAA\n+\nFFFFFFFF\n"
            )
            right.write_text(
                "@r1/2\nTTTTGGGG\n+\nFFFFFFFF\n"
                "@r2/2\nCCCCAAAA\n+\nFFFFFFFF\n"
                "@r3/2\nGGGGTTTT\n+\nFFFFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "2",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--max-packs-per-group",
                    "2",
                    "--max-selected-union-records",
                    "3",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(detail) if row["status"] == "selected"]
            filtered = [row for row in read_tsv(detail) if row["status"] == "selection_union_filtered"]
            metrics = read_tsv(summary)[0]

        self.assertEqual(len(selected), 1)
        self.assertGreaterEqual(len(filtered), 1)
        self.assertEqual(metrics["selected_packs"], "1")

    def test_caps_selected_max_size_packs_per_gene(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGG\n"
                ">MinTx_c1_g1_i2\nTTTTGGGGCCCC\n"
                ">MinTx_c1_g1_i3\nCCCCAAAATTTT\n"
                ">MinTx_c1_g1_i4\nGGGGTTTTAAAA\n"
            )
            left.write_text(
                "@r1/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@r2/1\nTTTTGGGG\n+\nFFFFFFFF\n"
                "@r3/1\nCCCCAAAA\n+\nFFFFFFFF\n"
                "@r4/1\nAAAACCCC\n+\nFFFFFFFF\n"
            )
            right.write_text(
                "@r1/2\nTTTTGGGG\n+\nFFFFFFFF\n"
                "@r2/2\nCCCCAAAA\n+\nFFFFFFFF\n"
                "@r3/2\nGGGGTTTT\n+\nFFFFFFFF\n"
                "@r4/2\nCCCCAAAA\n+\nFFFFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "2",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "4",
                    "--max-packs-per-group",
                    "2",
                    "--max-selected-max-size-packs",
                    "1",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(detail) if row["status"] == "selected"]
            metrics = read_tsv(summary)[0]

        self.assertEqual(len(selected), 2)
        self.assertEqual(
            sum(1 for row in selected if row["pack_record_count"] == "4"),
            1,
        )
        self.assertEqual(metrics["max_selected_max_size_packs"], "1")

    def test_reports_exact_overlap_path_shape(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCC\n"
                ">MinTx_c1_g1_i2\nCCCCGGGG\n"
                ">MinTx_c1_g1_i3\nGGGGTTTT\n"
            )
            left.write_text(
                "@r1/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@r2/1\nCCCCGGGG\n+\nFFFFFFFF\n"
            )
            right.write_text(
                "@r1/2\nCCCCGGGG\n+\nFFFFFFFF\n"
                "@r2/2\nGGGGTTTT\n+\nFFFFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--min-pack-overlap-bases",
                    "4",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(detail) if row["status"] == "selected"]
            metrics = read_tsv(summary)[0]

        self.assertEqual(len(selected), 1)
        self.assertEqual(selected[0]["terminal_overlap_edges"], "2")
        self.assertEqual(selected[0]["max_terminal_overlap_bases"], "4")
        self.assertEqual(selected[0]["max_overlap_path_records"], "3")
        self.assertEqual(selected[0]["overlap_path_fraction"], "1")
        self.assertEqual(metrics["min_pack_overlap_bases"], "4")

    def test_overlap_path_bonus_can_choose_more_path_like_pack(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCC\n"
                ">MinTx_c1_g1_i2\nCCCCGGGG\n"
                ">MinTx_c1_g1_i3\nGGGGTTTT\n"
                ">MinTx_c1_g1_i4\nTTTTAAAA\n"
            )
            left.write_text(
                "@r1/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@r2/1\nCCCCGGGG\n+\nFFFFFFFF\n"
                "@r3/1\nCCCCGGGG\n+\nFFFFFFFF\n"
                "@r4/1\nAAAACCCC\n+\nFFFFFFFF\n"
            )
            right.write_text(
                "@r1/2\nCCCCGGGG\n+\nFFFFFFFF\n"
                "@r2/2\nGGGGTTTT\n+\nFFFFFFFF\n"
                "@r3/2\nTTTTAAAA\n+\nFFFFFFFF\n"
                "@r4/2\nTTTTAAAA\n+\nFFFFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--max-packs-per-group",
                    "1",
                    "--max-selected-jaccard",
                    "1.0",
                    "--min-pack-overlap-bases",
                    "4",
                    "--overlap-path-score-bonus",
                    "1000",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(detail) if row["status"] == "selected"]

        self.assertEqual(len(selected), 1)
        self.assertEqual(
            selected[0]["pack_records"],
            "MinTx_c1_g1_i1,MinTx_c1_g1_i2,MinTx_c1_g1_i3",
        )
        self.assertEqual(selected[0]["max_overlap_path_records"], "3")

    def test_reports_candidate_external_pair_links(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAAAC\n"
                ">MinTx_c1_g1_i2\nCCCCCG\n"
                ">MinTx_c1_g1_i3\nGGGGGT\n"
                ">MinTx_c1_g1_i4\nTTTTTA\n"
                ">MinTx_c1_g1_i5\nACACAG\n"
            )
            left.write_text(
                "@ab/1\nAAAAA\n+\nFFFFF\n"
                "@bc/1\nCCCCC\n+\nFFFFF\n"
                "@ad/1\nAAAAA\n+\nFFFFF\n"
            )
            right.write_text(
                "@ab/2\nCCCCC\n+\nFFFFF\n"
                "@bc/2\nGGGGG\n+\nFFFFF\n"
                "@ad/2\nTTTTT\n+\nFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "5",
                    "--min-anchor-kmers",
                    "1",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--min-linked-pair-fraction",
                    "0.5",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            rows = read_tsv(detail)
            candidate = next(
                row
                for row in rows
                if row["pack_records"]
                == "MinTx_c1_g1_i1,MinTx_c1_g1_i2,MinTx_c1_g1_i3"
            )

        self.assertEqual(candidate["total_pair_link_reads"], "2")
        self.assertEqual(candidate["external_pair_link_reads"], "1")
        self.assertEqual(candidate["internal_pair_link_fraction"], "0.666667")

    def test_external_link_penalty_can_choose_closed_pack(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAAAC\n"
                ">MinTx_c1_g1_i2\nCCCCCG\n"
                ">MinTx_c1_g1_i3\nGGGGGT\n"
                ">MinTx_c1_g1_i4\nTTTTTA\n"
                ">MinTx_c1_g1_i5\nACACAG\n"
            )
            left_reads = []
            right_reads = []
            read_index = 0

            def add_pairs(left_seq: str, right_seq: str, count: int) -> None:
                nonlocal read_index
                for _ in range(count):
                    read_index += 1
                    left_reads.append(f"@r{read_index}/1\n{left_seq}\n+\nFFFFF\n")
                    right_reads.append(f"@r{read_index}/2\n{right_seq}\n+\nFFFFF\n")

            add_pairs("AAAAA", "CCCCC", 5)
            add_pairs("AAAAA", "GGGGG", 5)
            add_pairs("CCCCC", "GGGGG", 5)
            add_pairs("AAAAA", "TTTTT", 5)
            add_pairs("CCCCC", "TTTTT", 5)
            add_pairs("TTTTT", "ACACA", 10)
            left.write_text("".join(left_reads))
            right.write_text("".join(right_reads))

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "5",
                    "--min-anchor-kmers",
                    "1",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--max-packs-per-group",
                    "1",
                    "--max-selected-jaccard",
                    "1.0",
                    "--external-link-penalty",
                    "5",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(detail) if row["status"] == "selected"]
            metrics = read_tsv(summary)[0]

        self.assertEqual(len(selected), 1)
        self.assertEqual(
            selected[0]["pack_records"],
            "MinTx_c1_g1_i1,MinTx_c1_g1_i2,MinTx_c1_g1_i3",
        )
        self.assertEqual(metrics["external_link_penalty"], "5")

    def test_reports_core_and_variable_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAAAC\n"
                ">MinTx_c1_g1_i2\nCCCCCG\n"
                ">MinTx_c1_g1_i3\nGGGGGT\n"
                ">MinTx_c1_g1_i4\nTTTTTA\n"
            )
            left.write_text(
                "@ab/1\nAAAAA\n+\nFFFFF\n"
                "@ac/1\nAAAAA\n+\nFFFFF\n"
                "@ad/1\nAAAAA\n+\nFFFFF\n"
                "@bc/1\nCCCCC\n+\nFFFFF\n"
            )
            right.write_text(
                "@ab/2\nCCCCC\n+\nFFFFF\n"
                "@ac/2\nGGGGG\n+\nFFFFF\n"
                "@ad/2\nTTTTT\n+\nFFFFF\n"
                "@bc/2\nGGGGG\n+\nFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "5",
                    "--min-anchor-kmers",
                    "1",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--max-packs-per-group",
                    "1",
                    "--core-records-per-group",
                    "1",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(detail) if row["status"] == "selected"]
            metrics = read_tsv(summary)[0]

        self.assertEqual(len(selected), 1)
        self.assertEqual(selected[0]["core_records"], "MinTx_c1_g1_i1")
        self.assertEqual(selected[0]["core_record_count"], "1")
        self.assertEqual(selected[0]["variable_record_count"], "2")
        self.assertEqual(metrics["core_records_per_group"], "1")

    def test_variable_target_penalty_can_choose_core_branch_pack(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAAAC\n"
                ">MinTx_c1_g1_i2\nCCCCCG\n"
                ">MinTx_c1_g1_i3\nGGGGGT\n"
                ">MinTx_c1_g1_i4\nTTTTTA\n"
            )
            left_reads = []
            right_reads = []
            read_index = 0

            def add_pairs(left_seq: str, right_seq: str, count: int) -> None:
                nonlocal read_index
                for _ in range(count):
                    read_index += 1
                    left_reads.append(f"@r{read_index}/1\n{left_seq}\n+\nFFFFF\n")
                    right_reads.append(f"@r{read_index}/2\n{right_seq}\n+\nFFFFF\n")

            add_pairs("AAAAA", "CCCCC", 8)
            add_pairs("AAAAA", "GGGGG", 8)
            add_pairs("AAAAA", "TTTTT", 8)
            add_pairs("CCCCC", "GGGGG", 8)
            add_pairs("CCCCC", "TTTTT", 8)
            add_pairs("GGGGG", "TTTTT", 8)
            left.write_text("".join(left_reads))
            right.write_text("".join(right_reads))

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "5",
                    "--min-anchor-kmers",
                    "1",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "4",
                    "--max-packs-per-group",
                    "1",
                    "--core-records-per-group",
                    "2",
                    "--core-record-score-bonus",
                    "1000",
                    "--target-variable-records",
                    "1",
                    "--variable-target-penalty",
                    "1000",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(detail) if row["status"] == "selected"]
            metrics = read_tsv(summary)[0]

        self.assertEqual(len(selected), 1)
        self.assertEqual(selected[0]["core_record_count"], "2")
        self.assertEqual(selected[0]["variable_record_count"], "1")
        self.assertEqual(metrics["target_variable_records"], "1")

    def test_candidate_core_records_are_inferred_from_candidate_cooccurrence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAAAC\n"
                ">MinTx_c1_g1_i2\nCCCCCG\n"
                ">MinTx_c1_g1_i3\nGGGGGT\n"
                ">MinTx_c1_g1_i4\nTTTTTA\n"
            )
            left.write_text(
                "@ab/1\nAAAAA\n+\nFFFFF\n"
                "@ac/1\nAAAAA\n+\nFFFFF\n"
                "@ad/1\nAAAAA\n+\nFFFFF\n"
                "@bc/1\nCCCCC\n+\nFFFFF\n"
                "@bd/1\nCCCCC\n+\nFFFFF\n"
            )
            right.write_text(
                "@ab/2\nCCCCC\n+\nFFFFF\n"
                "@ac/2\nGGGGG\n+\nFFFFF\n"
                "@ad/2\nTTTTT\n+\nFFFFF\n"
                "@bc/2\nGGGGG\n+\nFFFFF\n"
                "@bd/2\nTTTTT\n+\nFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "5",
                    "--min-anchor-kmers",
                    "1",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--max-packs-per-group",
                    "1",
                    "--candidate-core-records-per-group",
                    "2",
                    "--candidate-core-min-fraction",
                    "0.5",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(detail) if row["status"] == "selected"]
            metrics = read_tsv(summary)[0]

        self.assertEqual(len(selected), 1)
        self.assertEqual(selected[0]["core_records"], "MinTx_c1_g1_i1,MinTx_c1_g1_i2")
        self.assertEqual(selected[0]["core_record_count"], "2")
        self.assertEqual(metrics["candidate_core_records_per_group"], "2")

    def test_candidate_core_score_can_choose_consensus_core_pack(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAAAC\n"
                ">MinTx_c1_g1_i2\nCCCCCG\n"
                ">MinTx_c1_g1_i3\nGGGGGT\n"
                ">MinTx_c1_g1_i4\nTTTTTA\n"
            )
            left_reads = []
            right_reads = []
            read_index = 0

            def add_pairs(left_seq: str, right_seq: str, count: int) -> None:
                nonlocal read_index
                for _ in range(count):
                    read_index += 1
                    left_reads.append(f"@r{read_index}/1\n{left_seq}\n+\nFFFFF\n")
                    right_reads.append(f"@r{read_index}/2\n{right_seq}\n+\nFFFFF\n")

            add_pairs("AAAAA", "CCCCC", 5)
            add_pairs("AAAAA", "GGGGG", 5)
            add_pairs("CCCCC", "GGGGG", 5)
            add_pairs("AAAAA", "TTTTT", 4)
            add_pairs("CCCCC", "TTTTT", 4)
            add_pairs("GGGGG", "TTTTT", 10)
            left.write_text("".join(left_reads))
            right.write_text("".join(right_reads))

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "5",
                    "--min-anchor-kmers",
                    "1",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--max-packs-per-group",
                    "1",
                    "--candidate-core-records-per-group",
                    "2",
                    "--candidate-core-min-fraction",
                    "0.5",
                    "--core-record-score-bonus",
                    "1000",
                    "--target-variable-records",
                    "1",
                    "--variable-target-penalty",
                    "1000",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            selected = [row for row in read_tsv(detail) if row["status"] == "selected"]

        self.assertEqual(len(selected), 1)
        self.assertEqual(selected[0]["core_record_count"], "2")
        self.assertEqual(selected[0]["variable_record_count"], "1")

    def test_drop_selected_shared_records_materializes_effective_pack_parts(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCC\n"
                ">MinTx_c1_g1_i2\nTTTTGGGG\n"
                ">MinTx_c1_g1_i3\nCCCCAAAA\n"
                ">MinTx_c1_g1_i4\nGGGGTTTT\n"
            )
            left.write_text(
                "@r1/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@r2/1\nTTTTGGGG\n+\nFFFFFFFF\n"
                "@r3/1\nCCCCAAAA\n+\nFFFFFFFF\n"
            )
            right.write_text(
                "@r1/2\nTTTTGGGG\n+\nFFFFFFFF\n"
                "@r2/2\nCCCCAAAA\n+\nFFFFFFFF\n"
                "@r3/2\nGGGGTTTT\n+\nFFFFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "2",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--max-packs-per-group",
                    "2",
                    "--max-selected-jaccard",
                    "1.0",
                    "--drop-selected-shared-records",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            rows = read_tsv(detail)
            selected = [row for row in rows if row["status"] == "selected"]
            duplicate = [row for row in rows if row["status"] == "duplicate_sequence"]
            metrics = read_tsv(summary)[0]

        self.assertEqual(len(selected), 1)
        self.assertEqual(len(duplicate), 1)
        self.assertEqual(selected[0]["effective_pack_record_count"], "3")
        self.assertLess(int(duplicate[0]["effective_pack_record_count"]), 3)
        self.assertNotEqual(duplicate[0]["dropped_shared_records"], "")
        self.assertEqual(metrics["drop_selected_shared_records"], "True")
        self.assertGreater(int(metrics["selected_shared_records_dropped"]), 0)

    def test_suppress_packed_source_records_omits_materialized_sources(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGG\n"
                ">MinTx_c1_g1_i2\nTTTTGGGGCCCC\n"
                ">MinTx_c1_g1_i3\nCCCCAAAATTTT\n"
                ">MinTx_c2_g1_i1\nGGGGAAAACCCC\n"
            )
            left.write_text(
                "@r1/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@r2/1\nTTTTGGGG\n+\nFFFFFFFF\n"
            )
            right.write_text(
                "@r1/2\nTTTTGGGG\n+\nFFFFFFFF\n"
                "@r2/2\nCCCCAAAA\n+\nFFFFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "2",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--max-packs-per-group",
                    "1",
                    "--min-linked-pair-fraction",
                    "0.5",
                    "--spacer-bases",
                    "4",
                    "--suppress-packed-source-records",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            records = read_fasta(out)
            metrics = read_tsv(summary)[0]

        self.assertNotIn("MinTx_c1_g1_i1", records)
        self.assertNotIn("MinTx_c1_g1_i2", records)
        self.assertNotIn("MinTx_c1_g1_i3", records)
        self.assertIn("MinTx_c2_g1_i1", records)
        self.assertIn("MinTx_c1_g1_i4", records)
        self.assertEqual(metrics["suppress_packed_source_records"], "True")
        self.assertEqual(metrics["suppressed_source_records"], "3")
        self.assertEqual(metrics["output_records"], "2")

    def test_selected_pack_kmer_jaccard_filters_sequence_redundant_pack(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCC\n"
                ">MinTx_c1_g1_i2\nCCCCGGGG\n"
                ">MinTx_c1_g1_i3\nGGGGTTTT\n"
                ">MinTx_c1_g1_i4\nAAAACCCA\n"
                ">MinTx_c1_g1_i5\nCCCGGGGG\n"
                ">MinTx_c1_g1_i6\nGGGGTTTA\n"
            )
            left.write_text(
                "@r1/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@r2/1\nCCCCGGGG\n+\nFFFFFFFF\n"
                "@r3/1\nAAAACCCA\n+\nFFFFFFFF\n"
                "@r4/1\nCCCGGGGG\n+\nFFFFFFFF\n"
            )
            right.write_text(
                "@r1/2\nCCCCGGGG\n+\nFFFFFFFF\n"
                "@r2/2\nGGGGTTTT\n+\nFFFFFFFF\n"
                "@r3/2\nCCCGGGGG\n+\nFFFFFFFF\n"
                "@r4/2\nGGGGTTTA\n+\nFFFFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-pack-records",
                    "3",
                    "--max-pack-records",
                    "3",
                    "--max-packs-per-group",
                    "2",
                    "--max-selected-jaccard",
                    "1.0",
                    "--max-selected-pack-kmer-jaccard",
                    "0.5",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            rows = read_tsv(detail)
            selected = [row for row in rows if row["status"] == "selected"]
            filtered = [
                row
                for row in rows
                if row["status"] == "selection_pack_kmer_jaccard_filtered"
            ]
            metrics = read_tsv(summary)[0]

        self.assertEqual(len(selected), 1)
        self.assertEqual(len(filtered), 1)
        self.assertGreater(float(filtered[0]["selected_pack_max_prior_kmer_jaccard"]), 0.5)
        self.assertEqual(metrics["max_selected_pack_kmer_jaccard"], "0.5")
        self.assertEqual(metrics["selected_pack_kmer_jaccard_filtered"], "1")

    def test_stitch_selected_packs_emits_linked_pack_component(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCC\n"
                ">MinTx_c1_g1_i2\nCCCCGGGG\n"
                ">MinTx_c1_g1_i3\nGGGGTTTT\n"
                ">MinTx_c1_g1_i4\nTTTTAAAA\n"
            )
            left.write_text(
                "@ab1/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@ab2/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@ab3/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@cd1/1\nGGGGTTTT\n+\nFFFFFFFF\n"
                "@cd2/1\nGGGGTTTT\n+\nFFFFFFFF\n"
                "@cd3/1\nGGGGTTTT\n+\nFFFFFFFF\n"
                "@bc1/1\nCCCCGGGG\n+\nFFFFFFFF\n"
            )
            right.write_text(
                "@ab1/2\nCCCCGGGG\n+\nFFFFFFFF\n"
                "@ab2/2\nCCCCGGGG\n+\nFFFFFFFF\n"
                "@ab3/2\nCCCCGGGG\n+\nFFFFFFFF\n"
                "@cd1/2\nTTTTAAAA\n+\nFFFFFFFF\n"
                "@cd2/2\nTTTTAAAA\n+\nFFFFFFFF\n"
                "@cd3/2\nTTTTAAAA\n+\nFFFFFFFF\n"
                "@bc1/2\nGGGGTTTT\n+\nFFFFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-pack-records",
                    "2",
                    "--max-pack-records",
                    "2",
                    "--max-packs-per-group",
                    "2",
                    "--max-selected-jaccard",
                    "1.0",
                    "--stitch-selected-packs",
                    "--min-selected-pack-stitch-links",
                    "1",
                    "--spacer-bases",
                    "4",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            records = read_fasta(out)
            rows = read_tsv(detail)
            selected = [row for row in rows if row["status"] == "selected"]
            stitched_members = [row for row in rows if row["status"] == "stitched_member"]
            metrics = read_tsv(summary)[0]

        self.assertIn("MinTx_c1_g1_i5", records)
        self.assertGreaterEqual(records["MinTx_c1_g1_i5"].count("NNNN"), 2)
        self.assertEqual(len(selected), 1)
        self.assertGreaterEqual(int(selected[0]["effective_pack_record_count"]), 3)
        self.assertEqual(len(stitched_members), 2)
        self.assertEqual(metrics["stitch_selected_packs"], "True")
        self.assertEqual(metrics["stitched_pack_records"], "1")
        self.assertEqual(metrics["stitched_pack_members"], "2")

    def test_stitch_overlap_edge_filter_blocks_unordered_pack_component(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "asm.fa"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "packs.fa"
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCC\n"
                ">MinTx_c1_g1_i2\nCCCCGGGG\n"
                ">MinTx_c1_g1_i3\nGGGGTTTT\n"
                ">MinTx_c1_g1_i4\nTTTTAAAA\n"
            )
            left.write_text(
                "@ab1/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@ab2/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@ab3/1\nAAAACCCC\n+\nFFFFFFFF\n"
                "@cd1/1\nGGGGTTTT\n+\nFFFFFFFF\n"
                "@cd2/1\nGGGGTTTT\n+\nFFFFFFFF\n"
                "@cd3/1\nGGGGTTTT\n+\nFFFFFFFF\n"
                "@bc1/1\nCCCCGGGG\n+\nFFFFFFFF\n"
            )
            right.write_text(
                "@ab1/2\nCCCCGGGG\n+\nFFFFFFFF\n"
                "@ab2/2\nCCCCGGGG\n+\nFFFFFFFF\n"
                "@ab3/2\nCCCCGGGG\n+\nFFFFFFFF\n"
                "@cd1/2\nTTTTAAAA\n+\nFFFFFFFF\n"
                "@cd2/2\nTTTTAAAA\n+\nFFFFFFFF\n"
                "@cd3/2\nTTTTAAAA\n+\nFFFFFFFF\n"
                "@bc1/2\nGGGGTTTT\n+\nFFFFFFFF\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--out",
                    str(out),
                    "--detail-out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-pack-records",
                    "2",
                    "--max-pack-records",
                    "2",
                    "--max-packs-per-group",
                    "2",
                    "--max-selected-jaccard",
                    "1.0",
                    "--stitch-selected-packs",
                    "--min-selected-pack-stitch-links",
                    "1",
                    "--min-selected-pack-stitch-overlap-edges",
                    "1",
                    "--no-scan-revcomp-reads",
                ],
                check=True,
            )

            rows = read_tsv(detail)
            selected = [row for row in rows if row["status"] == "selected"]
            filtered = [row for row in rows if row["status"] == "stitch_overlap_filtered"]
            metrics = read_tsv(summary)[0]

        self.assertEqual(len(selected), 2)
        self.assertEqual(len(filtered), 1)
        self.assertEqual(filtered[0]["terminal_overlap_edges"], "0")
        self.assertEqual(metrics["stitched_pack_records"], "0")
        self.assertEqual(metrics["selected_pack_stitch_overlap_filtered"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(parts)
                name = line[1:].split()[0]
                parts = []
            elif name is not None:
                parts.append(line)
    if name is not None:
        records[name] = "".join(parts)
    return records


if __name__ == "__main__":
    unittest.main()
