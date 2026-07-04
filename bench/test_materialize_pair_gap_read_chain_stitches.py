#!/usr/bin/env python3
"""Tests for materialize_pair_gap_read_chain_stitches.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_pair_gap_read_chain_stitches.py")


class MaterializePairGapReadChainStitchesTest(unittest.TestCase):
    def test_stitches_segment_onto_source_and_drops_source_by_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">sourceA\nAAAACCCCGGGG\n>other\nTTTT\n")
            segments = root / "segments.tsv"
            segments.write_text(
                segment_header()
                + "\t".join(
                    [
                        "seg1",
                        "true",
                        "true",
                        "cand1",
                        "cycleX",
                        "gene1",
                        "tx1",
                        "sourceA",
                        "CCCCGGGGTT",
                        "2",
                        "1",
                    ]
                )
                + "\n"
            )
            stitches = root / "stitches.tsv"
            selected = root / "selected.tsv"
            fasta = root / "stitches.fa"
            drops = root / "drops.txt"
            summary = root / "summary.tsv"
            replay = root / "replay.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--segments",
                    str(segments),
                    "--min-overlap-bases",
                    "8",
                    "--stitches-out",
                    str(stitches),
                    "--selected-out",
                    str(selected),
                    "--fasta-out",
                    str(fasta),
                    "--drop-list-out",
                    str(drops),
                    "--summary-out",
                    str(summary),
                    "--out",
                    str(replay),
                ],
                check=True,
            )

            row = read_tsv(stitches)[0]
            self.assertEqual(row["materialization_ready"], "true")
            self.assertEqual(row["selected"], "true")
            self.assertEqual(row["materialize_status"], "appended")
            self.assertEqual(row["overlap_bases"], "8")
            self.assertEqual(row["extension_bases"], "2")
            self.assertEqual(row["stitch_sequence"], "AAAACCCCGGGGTT")
            self.assertEqual(row["materialized_record"], "pair_gap_read_chain_stitch_1")

            self.assertEqual(read_fasta(fasta)[0][1], "AAAACCCCGGGGTT")
            self.assertEqual(drops.read_text().splitlines(), ["sourceA"])
            replay_records = read_fasta(replay)
            self.assertEqual(
                [header.split()[0] for header, _seq in replay_records],
                ["other", "pair_gap_read_chain_stitch_1"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_stitch_rows"], "1")
            self.assertEqual(summary_row["dropped_source_records"], "1")
            self.assertEqual(summary_row["output_records"], "2")
            self.assertEqual(summary_row["output_bases"], "18")

    def test_rejects_short_suffix_prefix_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">sourceA\nAAAACCCCGGGG\n")
            segments = root / "segments.tsv"
            segments.write_text(
                segment_header()
                + "\t".join(
                    [
                        "seg1",
                        "true",
                        "true",
                        "cand1",
                        "cycleX",
                        "gene1",
                        "tx1",
                        "sourceA",
                        "GGGGTT",
                        "2",
                        "1",
                    ]
                )
                + "\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--segments",
                    str(segments),
                    "--min-overlap-bases",
                    "5",
                    "--stitches-out",
                    str(root / "stitches.tsv"),
                    "--selected-out",
                    str(root / "selected.tsv"),
                    "--summary-out",
                    str(root / "summary.tsv"),
                    "--out",
                    str(root / "replay.fa"),
                ],
                check=True,
            )

            row = read_tsv(root / "stitches.tsv")[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(row["materialize_reason"], "short_suffix_prefix_overlap")
            self.assertEqual(read_tsv(root / "selected.tsv"), [])

    def test_rescues_missing_source_with_all_best_suffix_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">sourceA\nAAAACCCCGGGG\n"
                ">sourceB\nTTTTCCCCGGGG\n"
                ">other\nACAC\n"
            )
            segments = root / "segments.tsv"
            segments.write_text(
                segment_header()
                + "\t".join(
                    [
                        "seg1",
                        "true",
                        "true",
                        "cand1",
                        "cycleX",
                        "gene1",
                        "tx1",
                        "missingSource",
                        "CCCCGGGGTT",
                        "2",
                        "1",
                    ]
                )
                + "\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--segments",
                    str(segments),
                    "--min-overlap-bases",
                    "8",
                    "--source-rescue-mode",
                    "all-best",
                    "--stitches-out",
                    str(root / "stitches.tsv"),
                    "--selected-out",
                    str(root / "selected.tsv"),
                    "--summary-out",
                    str(root / "summary.tsv"),
                    "--out",
                    str(root / "replay.fa"),
                ],
                check=True,
            )

            selected = read_tsv(root / "selected.tsv")
            self.assertEqual(
                [row["source_component_record"] for row in selected],
                ["sourceA", "sourceB"],
            )
            self.assertEqual(
                {row["source_resolution"] for row in selected},
                {"overlap_rescue"},
            )
            self.assertEqual(
                [row["stitch_sequence"] for row in selected],
                ["AAAACCCCGGGGTT", "TTTTCCCCGGGGTT"],
            )
            summary_row = read_tsv(root / "summary.tsv")[0]
            self.assertEqual(summary_row["selected_stitch_rows"], "2")
            self.assertEqual(summary_row["source_rescue_mode"], "all-best")

    def test_unique_best_source_rescue_rejects_ambiguous_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">sourceA\nAAAACCCCGGGG\n>sourceB\nTTTTCCCCGGGG\n")
            segments = root / "segments.tsv"
            segments.write_text(
                segment_header()
                + "\t".join(
                    [
                        "seg1",
                        "true",
                        "true",
                        "cand1",
                        "cycleX",
                        "gene1",
                        "tx1",
                        "missingSource",
                        "CCCCGGGGTT",
                        "2",
                        "1",
                    ]
                )
                + "\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--segments",
                    str(segments),
                    "--min-overlap-bases",
                    "8",
                    "--source-rescue-mode",
                    "unique-best",
                    "--stitches-out",
                    str(root / "stitches.tsv"),
                    "--selected-out",
                    str(root / "selected.tsv"),
                    "--summary-out",
                    str(root / "summary.tsv"),
                    "--out",
                    str(root / "replay.fa"),
                ],
                check=True,
            )

            row = read_tsv(root / "stitches.tsv")[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(row["source_resolution"], "ambiguous_overlap_rescue")
            self.assertEqual(row["materialize_reason"], "ambiguous_source_overlap_rescue")
            self.assertIn("sourceA:overlap=8", row["source_overlap_rescue_candidates"])
            self.assertEqual(read_tsv(root / "selected.tsv"), [])


def segment_header() -> str:
    return (
        "segment_id\tmaterialization_ready\tselected\tcandidate_id\tlabel\tgene_id\t"
        "transcript\tterminal_record\tsegment_sequence\tread_chain_pair_count\t"
        "read_support_fraction\n"
    )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header = ""
    parts: list[str] = []
    for raw in path.read_text().splitlines():
        if raw.startswith(">"):
            if header:
                records.append((header, "".join(parts)))
            header = raw[1:]
            parts = []
        else:
            parts.append(raw.strip())
    if header:
        records.append((header, "".join(parts)))
    return records


if __name__ == "__main__":
    unittest.main()
