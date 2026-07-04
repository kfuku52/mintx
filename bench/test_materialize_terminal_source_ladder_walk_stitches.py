#!/usr/bin/env python3
"""Tests for materialize_terminal_source_ladder_walk_stitches.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_terminal_source_ladder_walk_stitches.py")


class MaterializeTerminalSourceLadderWalkStitchesTest(unittest.TestCase):
    def test_materializes_unique_source_ladder_walk_stitch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "components.fa"
            component.write_text(">source\nAAAACCCC\n>ladder\nGGGGTTTT\n>other\nACAC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nCCCCGGGG\n+\n########\n"
                "@read2/1\nAAAACCCCGGGGTTTT\n+\n################\n"
            )
            right.write_text(
                "@read1/2\nAAAACCCC\n+\n########\n"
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
                    "--source-record",
                    "source",
                    "--target-record",
                    "ladder",
                    "--target-orientation",
                    "+",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--walk-k",
                    "4",
                    "--min-path-edge-count",
                    "1",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--pair-thread-k",
                    "4",
                    "--min-terminal-pair-thread-support",
                    "1",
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
            self.assertEqual(row["materialize_reason"], "unique_read_graph_source_ladder_stitch")
            self.assertEqual(row["walk_sequence"], "CCCCGGGG")
            self.assertEqual(row["path_min_edge_count"], "3")
            self.assertEqual(row["read_support_fraction"], "1")
            self.assertEqual(row["terminal_pair_thread_support"], "2")
            self.assertEqual(row["best_pair_thread_support"], "2")
            self.assertEqual(row["stitch_sequence"], "AAAACCCCGGGGTTTT")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["dropped_records"], "2")
            self.assertEqual(summary_row["output_records"], "2")
            self.assertEqual(read_fasta(fasta)[0][1], "AAAACCCCGGGGTTTT")
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(replay)],
                ["other", "terminal_source_ladder_walk_stitch_1"],
            )

    def test_rejects_low_edge_walk_and_preserves_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "components.fa"
            component.write_text(">source\nAAAACCCC\n>ladder\nGGGGTTTT\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nCCCCGGGG\n+\n########\n")
            right.write_text("@read1/2\nAAAACCCC\n+\n########\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--source-record",
                    "source",
                    "--target-record",
                    "ladder",
                    "--target-orientation",
                    "+",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--walk-k",
                    "4",
                    "--min-path-edge-count",
                    "2",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--pair-thread-k",
                    "4",
                    "--min-terminal-pair-thread-support",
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

            row = read_tsv(root / "stitches.tsv")[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(row["materialize_reason"], "path_edge_count")
            self.assertEqual(row["path_min_edge_count"], "1")
            self.assertEqual(row["terminal_pair_thread_support"], "1")
            self.assertEqual(read_tsv(root / "summary.tsv")[0]["selected_rows"], "0")
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(root / "replay.fa")],
                ["source", "ladder"],
            )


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
