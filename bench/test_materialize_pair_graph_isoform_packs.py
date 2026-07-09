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
