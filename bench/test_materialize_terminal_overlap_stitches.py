#!/usr/bin/env python3
"""Tests for materialize_terminal_overlap_stitches.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_terminal_overlap_stitches.py")


class MaterializeTerminalOverlapStitchesTest(unittest.TestCase):
    def test_materializes_pair_threaded_overlap_path(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "components.fa"
            component.write_text(
                ">left transcripts=txA terminal_side=left\nAAAACCCC\n"
                ">middle transcripts=txA terminal_side=left\nCCCCGGGG\n"
                ">right transcripts=txA terminal_side=left\nGGGGTTTT\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text(
                "@read1/1\nAAAACCCCGGGGTTTT\n+\n################\n"
                "@read2/1\nAAAACCCCGGGGTTTT\n+\n################\n"
            )
            right_reads.write_text(
                "@read1/2\nAAAACCCCGGGGTTTT\n+\n################\n"
                "@read2/2\nAAAACCCCGGGGTTTT\n+\n################\n"
            )
            out = root / "stitches.tsv"
            summary = root / "summary.tsv"
            fasta = root / "stitches.fa"
            replay = root / "replay.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--min-overlap-bases",
                    "4",
                    "--min-added-bases",
                    "4",
                    "--max-path-records",
                    "3",
                    "--thread-k",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--drop-source-records",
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

            selected = [row for row in read_tsv(out) if row["selected"] == "true"]
            self.assertEqual(len(selected), 1)
            self.assertEqual(selected[0]["source_records"], "left;middle;right")
            self.assertEqual(selected[0]["overlap_profile"], "4;4")
            self.assertEqual(selected[0]["min_pair_thread_support"], "2")
            self.assertEqual(selected[0]["stitch_sequence"], "AAAACCCCGGGGTTTT")
            self.assertEqual(selected[0]["source_target_records"], "txA")
            self.assertEqual(selected[0]["source_terminal_sides"], "left")
            self.assertEqual(selected[0]["materialized_record"], "terminal_overlap_stitch_1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["selected_stitches_with_inherited_targets"], "1")
            self.assertEqual(summary_row["selected_inherited_target_records"], "txA")
            self.assertEqual(summary_row["dropped_source_records"], "3")
            self.assertEqual(summary_row["output_records"], "1")
            fasta_records = read_fasta(fasta)
            self.assertEqual(fasta_records[0][1], "AAAACCCCGGGGTTTT")
            self.assertIn("transcripts=txA", fasta_records[0][0])
            self.assertIn("terminal_side=left", fasta_records[0][0])
            replay_records = read_fasta(replay)
            self.assertEqual(replay_records[0][0].split()[0], "terminal_overlap_stitch_1")
            self.assertIn("transcripts=txA", replay_records[0][0])

    def test_rejects_overlap_without_pair_thread_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "components.fa"
            component.write_text(">left\nAAAACCCC\n>right\nCCCCGGGA\n")
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nCCCCCCCC\n+\n########\n"
            )
            right_reads.write_text(
                "@read1/2\nCCCCCCCC\n+\n########\n"
                "@read2/2\nCCCCGGGA\n+\n########\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--min-overlap-bases",
                    "4",
                    "--min-added-bases",
                    "4",
                    "--thread-k",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--min-read-kmer-support-fraction",
                    "0",
                    "--min-pair-thread-support",
                    "1",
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
            self.assertEqual(summary_row["ready_edge_rows"], "0")
            self.assertEqual(summary_row["selected_rows"], "0")

    def test_preserves_requested_source_record_when_dropping_sources(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "components.fa"
            component.write_text(">left\nAAAACCCC\n>middle\nCCCCGGGG\n>right\nGGGGTTTT\n")
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text(
                "@read1/1\nAAAACCCCGGGGTTTT\n+\n################\n"
                "@read2/1\nAAAACCCCGGGGTTTT\n+\n################\n"
            )
            right_reads.write_text(
                "@read1/2\nAAAACCCCGGGGTTTT\n+\n################\n"
                "@read2/2\nAAAACCCCGGGGTTTT\n+\n################\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--min-overlap-bases",
                    "4",
                    "--min-added-bases",
                    "4",
                    "--max-path-records",
                    "3",
                    "--thread-k",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--drop-source-records",
                    "--preserve-source-record",
                    "middle",
                    "--out",
                    str(root / "stitches.tsv"),
                    "--summary-out",
                    str(root / "summary.tsv"),
                    "--selected-out",
                    str(root / "selected.tsv"),
                    "--drop-list-out",
                    str(root / "drops.txt"),
                    "--replay-out",
                    str(root / "replay.fa"),
                ],
                check=True,
            )

            selected = read_tsv(root / "selected.tsv")
            self.assertEqual(len(selected), 1)
            self.assertEqual(selected[0]["source_records"], "left;middle;right")
            self.assertEqual((root / "drops.txt").read_text().splitlines(), ["left", "right"])
            replay_names = [header.split()[0] for header, _seq in read_fasta(root / "replay.fa")]
            self.assertEqual(replay_names, ["middle", "terminal_overlap_stitch_1"])
            summary_row = read_tsv(root / "summary.tsv")[0]
            self.assertEqual(summary_row["dropped_source_records"], "2")
            self.assertEqual(summary_row["preserved_source_records"], "1")
            self.assertEqual(summary_row["preserve_source_records"], "middle")
            self.assertEqual(summary_row["selected_out"], str(root / "selected.tsv"))
            self.assertEqual(summary_row["drop_list_out"], str(root / "drops.txt"))

    def test_drops_non_source_records_contained_in_selected_stitch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "components.fa"
            component.write_text(
                ">left\nAAAACCCC\n"
                ">middle\nCCCCGGGG\n"
                ">right\nGGGGTTTT\n"
                ">contained\nAACCCCGG\n"
            )
            left_reads = root / "left.fq"
            right_reads = root / "right.fq"
            left_reads.write_text(
                "@read1/1\nAAAACCCCGGGGTTTT\n+\n################\n"
                "@read2/1\nAAAACCCCGGGGTTTT\n+\n################\n"
            )
            right_reads.write_text(
                "@read1/2\nAAAACCCCGGGGTTTT\n+\n################\n"
                "@read2/2\nAAAACCCCGGGGTTTT\n+\n################\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left_reads),
                    "--right",
                    str(right_reads),
                    "--min-overlap-bases",
                    "4",
                    "--min-added-bases",
                    "4",
                    "--max-path-records",
                    "3",
                    "--thread-k",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--drop-source-records",
                    "--drop-contained-source-records",
                    "--out",
                    str(root / "stitches.tsv"),
                    "--summary-out",
                    str(root / "summary.tsv"),
                    "--drop-list-out",
                    str(root / "drops.txt"),
                    "--replay-out",
                    str(root / "replay.fa"),
                ],
                check=True,
            )

            self.assertEqual(
                (root / "drops.txt").read_text().splitlines(),
                ["contained", "left", "middle", "right"],
            )
            replay_names = [header.split()[0] for header, _seq in read_fasta(root / "replay.fa")]
            self.assertEqual(replay_names, ["terminal_overlap_stitch_1"])
            summary_row = read_tsv(root / "summary.tsv")[0]
            self.assertEqual(summary_row["dropped_source_records"], "4")
            self.assertEqual(summary_row["selected_source_records_dropped"], "3")
            self.assertEqual(summary_row["contained_source_records_dropped"], "1")
            self.assertEqual(summary_row["contained_source_record_bases_dropped"], "8")
            self.assertEqual(summary_row["drop_contained_source_records"], "true")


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
