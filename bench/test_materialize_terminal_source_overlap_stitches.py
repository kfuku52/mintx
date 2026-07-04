#!/usr/bin/env python3
"""Tests for materialize_terminal_source_overlap_stitches.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_terminal_source_overlap_stitches.py")


class MaterializeTerminalSourceOverlapStitchesTest(unittest.TestCase):
    def test_materializes_explicit_source_signature_overlap_stitch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "components.fa"
            component.write_text(">sourceA\nAAAACCCCGTAC\n>other\nTTTT\n")
            source_pairs = root / "source_pairs.tsv"
            source_pairs.write_text(
                "candidate_id\tclassification\tlabel\tgene_id\ttranscript\tterminal_record\t"
                "terminal_side\tboundary_kmers\tmate_read_names\tmate_sequence\tselection_reason\n"
                "cand1\tsource_signature_candidate\tcycleX\tgene1\ttx1\tsourceA\t"
                "right\tAAAA\tread2/2\tCCCCGTACTTGA\tseeded\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCCGTAC\n+\n############\n"
                "@read2/1\nTTTTAAAAGGGG\n+\n############\n"
            )
            right.write_text(
                "@read1/2\nTCAAGTACGGGG\n+\n############\n"
                "@read2/2\nCCCCGTACTTGA\n+\n############\n"
            )
            out = root / "stitches.tsv"
            summary = root / "summary.tsv"
            fasta = root / "stitches.fa"
            replay = root / "replay.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--source-pairs",
                    str(source_pairs),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--classification",
                    "noncarrier_mate_candidate",
                    "--classification",
                    "source_signature_candidate",
                    "--min-source-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(fasta),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["materialization_ready"], "true")
            self.assertEqual(row["selected"], "true")
            self.assertEqual(row["source_pair_classification"], "source_signature_candidate")
            self.assertEqual(row["source_overlap_bases"], "8")
            self.assertEqual(row["extension_bases"], "4")
            self.assertEqual(row["component_novel_kmers"], "4")
            self.assertEqual(row["read_support_fraction"], "1")
            self.assertEqual(row["stitch_sequence"], "AAAACCCCGTACTTGA")
            self.assertEqual(row["materialized_record"], "terminal_source_overlap_stitch_1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_source_pair_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["dropped_source_records"], "1")
            self.assertEqual(summary_row["source_pair_classifications"], "noncarrier_mate_candidate;source_signature_candidate")

            self.assertEqual(read_fasta(fasta)[0][1], "AAAACCCCGTACTTGA")
            replay_records = read_fasta(replay)
            self.assertEqual(
                [header.split()[0] for header, _seq in replay_records],
                ["other", "terminal_source_overlap_stitch_1"],
            )

    def test_default_classification_excludes_source_signature_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "components.fa"
            component.write_text(">sourceA\nAAAACCCCGTAC\n")
            source_pairs = root / "source_pairs.tsv"
            source_pairs.write_text(
                "candidate_id\tclassification\tlabel\tgene_id\ttranscript\tterminal_record\t"
                "terminal_side\tboundary_kmers\tmate_read_names\tmate_sequence\n"
                "cand1\tsource_signature_candidate\tcycleX\tgene1\ttx1\tsourceA\t"
                "right\tAAAA\tread1/2\tCCCCGTACTTGA\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCCGTAC\n+\n############\n")
            right.write_text("@read1/2\nCCCCGTACTTGA\n+\n############\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--source-pairs",
                    str(source_pairs),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--min-source-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(root / "stitches.tsv"),
                    "--summary-out",
                    str(root / "summary.tsv"),
                    "--replay-out",
                    str(root / "replay.fa"),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(root / "stitches.tsv"), [])
            summary_row = read_tsv(root / "summary.tsv")[0]
            self.assertEqual(summary_row["candidate_source_pair_rows"], "0")
            self.assertEqual(summary_row["selected_rows"], "0")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header = ""
    parts: list[str] = []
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
