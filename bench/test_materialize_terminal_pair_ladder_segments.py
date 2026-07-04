#!/usr/bin/env python3
"""Tests for materialize_terminal_pair_ladder_segments.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_terminal_pair_ladder_segments.py")


class MaterializeTerminalPairLadderSegmentsTest(unittest.TestCase):
    def test_materializes_pair_consistent_predecessor_ladder(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "components.fa"
            component.write_text(">terminalA\nAAAACCCC\n")
            source_pairs = root / "source_pairs.tsv"
            source_pairs.write_text(
                "candidate_id\tclassification\tlabel\tgene_id\ttranscript\tterminal_record\t"
                "terminal_side\tboundary_kmers\tmate_read_names\tmate_sequence\tselection_reason\n"
                "pair1\tnoncarrier_mate_candidate\tcycleX\tgene1\ttx1\tterminalA\t"
                "right\tCCCC\tread2/2\tGGGGTTTT\tseeded\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nTTTTAAAA\n+\n########\n"
                "@read2/1\nAAAACCCC\n+\n########\n"
            )
            right.write_text(
                "@read1/2\nCCCCGGGG\n+\n########\n"
                "@read2/2\nGGGGTTTT\n+\n########\n"
            )
            out = root / "segments.tsv"
            summary = root / "summary.tsv"
            fasta = root / "segments.fa"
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
                    "--min-anchor-overlap-bases",
                    "4",
                    "--min-mate-overlap-bases",
                    "4",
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

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["direction"], "predecessor")
            self.assertEqual(rows[0]["anchor_overlap_bases"], "4")
            self.assertEqual(rows[0]["mate_overlap_bases"], "4")
            self.assertEqual(rows[0]["segment_sequence"], "CCCCGGGGTTTT")
            self.assertEqual(rows[0]["materialization_ready"], "true")
            self.assertEqual(rows[0]["selected"], "true")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["ladder_candidate_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["selected_bases"], "12")

            fasta_records = read_fasta(fasta)
            self.assertEqual(fasta_records[0][1], "CCCCGGGGTTTT")
            replay_records = read_fasta(replay)
            self.assertEqual([record[0].split()[0] for record in replay_records], ["terminalA", "terminal_pair_ladder_segment_1"])

    def test_requires_ladder_overlap_on_both_mates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "components.fa"
            component.write_text(">terminalA\nAAAACCCC\n")
            source_pairs = root / "source_pairs.tsv"
            source_pairs.write_text(
                "candidate_id\tclassification\tlabel\tgene_id\ttranscript\tterminal_record\t"
                "terminal_side\tboundary_kmers\tmate_read_names\tmate_sequence\tselection_reason\n"
                "pair1\tnoncarrier_mate_candidate\tcycleX\tgene1\ttx1\tterminalA\t"
                "right\tCCCC\tread2/2\tGGGGTTTT\tseeded\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nTTTTAAAA\n+\n########\n"
                "@read2/1\nAAAACCCC\n+\n########\n"
            )
            right.write_text(
                "@read1/2\nCCCCAAAA\n+\n########\n"
                "@read2/2\nGGGGTTTT\n+\n########\n"
            )
            out = root / "segments.tsv"
            summary = root / "summary.tsv"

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
                    "--min-anchor-overlap-bases",
                    "4",
                    "--min-mate-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out), [])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["ladder_candidate_rows"], "0")
            self.assertEqual(summary_row["selected_rows"], "0")

    def test_extends_predecessor_ladder_across_multiple_pairs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "components.fa"
            component.write_text(">terminalA\nAAAACCCC\n")
            source_pairs = root / "source_pairs.tsv"
            source_pairs.write_text(
                "candidate_id\tclassification\tlabel\tgene_id\ttranscript\tterminal_record\t"
                "terminal_side\tboundary_kmers\tmate_read_names\tmate_sequence\tselection_reason\n"
                "pair1\tnoncarrier_mate_candidate\tcycleX\tgene1\ttx1\tterminalA\t"
                "right\tCCCC\tread3/2\tGGGGTTTT\tseeded\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nGGGGTTTT\n+\n########\n"
                "@read2/1\nTTTTAAAA\n+\n########\n"
                "@read3/1\nAAAACCCC\n+\n########\n"
            )
            right.write_text(
                "@read1/2\nAAAACCCC\n+\n########\n"
                "@read2/2\nCCCCGGGG\n+\n########\n"
                "@read3/2\nGGGGTTTT\n+\n########\n"
            )
            out = root / "segments.tsv"
            summary = root / "summary.tsv"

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
                    "--max-ladder-pairs",
                    "3",
                    "--min-anchor-overlap-bases",
                    "4",
                    "--min-mate-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["ladder_pair_count"], "3")
            self.assertEqual(row["ladder_pairs"], "read1;read2;read3")
            self.assertEqual(row["ladder_pair"], "read1;read2")
            self.assertEqual(row["anchor_overlap_profile"], "4;4")
            self.assertEqual(row["mate_overlap_profile"], "4;4")
            self.assertEqual(row["segment_sequence"], "AAAACCCCGGGGTTTT")
            self.assertEqual(row["selected"], "true")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["max_ladder_pair_count"], "3")
            self.assertEqual(summary_row["selected_bases"], "16")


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
