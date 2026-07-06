#!/usr/bin/env python3
"""Tests for build_terminal_target_tail_candidates.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("build_terminal_target_tail_candidates.py")


class BuildTerminalTargetTailCandidatesTest(unittest.TestCase):
    def test_builds_read_derived_tail_only_with_protein_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nAAAACCCC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nCCCGG\n+\n#####\n")
            right.write_text("@read1/2\nAAAACCCC\n+\n########\n")
            empty_records = root / "empty.tsv"
            empty_records.write_text(
                "hits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
            )

            rejected_out = root / "rejected.tsv"
            rejected_fasta = root / "rejected.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--source-record",
                    "source",
                    "--target-record",
                    "target1",
                    "--side",
                    "right",
                    "--read-kmer-support-k",
                    "4",
                    "--max-tail-bases",
                    "2",
                    "--require-terminal-target-protein-support",
                    "--terminal-target-protein-records",
                    f"empty={empty_records}",
                    "--out",
                    str(rejected_out),
                    "--fasta-out",
                    str(rejected_fasta),
                ],
                check=True,
            )
            rejected_row = read_tsv(rejected_out)[0]
            self.assertEqual(rejected_row["tail_sequence"], "GG")
            self.assertEqual(rejected_row["status"], "terminal_target_protein_support")
            self.assertEqual(rejected_fasta.read_text(), "")

            protein_records = root / "protein.tsv"
            protein_records.write_text(
                "hits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
                "1\t0.950000\tstrong_unique\ttrue\ttarget1\n"
            )
            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            accepted_fasta = root / "accepted.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--source-record",
                    "source",
                    "--target-record",
                    "target1",
                    "--side",
                    "right",
                    "--read-kmer-support-k",
                    "4",
                    "--max-tail-bases",
                    "2",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-full-status",
                    "--require-terminal-target-protein-strong-unique",
                    "--min-terminal-target-protein-top-query-cover-fraction",
                    "0.9",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                    "--fasta-out",
                    str(accepted_fasta),
                ],
                check=True,
            )

            accepted_row = read_tsv(accepted_out)[0]
            self.assertEqual(accepted_row["status"], "ready")
            self.assertEqual(accepted_row["tail_sequence"], "GG")
            self.assertEqual(accepted_row["target_sequence"], "AAAACCCCGG")
            self.assertEqual(accepted_row["protein_supported"], "true")
            self.assertEqual(accepted_row["protein_records"], "1")
            self.assertEqual(read_fasta(accepted_fasta), [("target1", "AAAACCCCGG")])
            summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(summary_row["ready_rows"], "1")
            self.assertEqual(summary_row["output_fasta_records"], "1")

            source_mismatch_records = root / "source_mismatch.tsv"
            source_mismatch_records.write_text(
                "query_id\thits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
                "other_source\t1\t0.950000\tstrong_unique\ttrue\ttarget1\n"
            )
            source_mismatch_out = root / "source_mismatch.tsv.out"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--source-record",
                    "source",
                    "--target-record",
                    "target1",
                    "--side",
                    "right",
                    "--read-kmer-support-k",
                    "4",
                    "--max-tail-bases",
                    "2",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-source-match",
                    "--terminal-target-protein-records",
                    f"mismatch={source_mismatch_records}",
                    "--out",
                    str(source_mismatch_out),
                ],
                check=True,
            )
            source_mismatch_row = read_tsv(source_mismatch_out)[0]
            self.assertEqual(
                source_mismatch_row["status"],
                "terminal_target_protein_support",
            )
            self.assertEqual(source_mismatch_row["protein_source_matched"], "false")

            source_match_records = root / "source_match.tsv"
            source_match_records.write_text(
                "query_id\thits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
                "source\t1\t0.950000\tstrong_unique\ttrue\ttarget1\n"
            )
            source_match_out = root / "source_match.tsv.out"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--source-record",
                    "source",
                    "--target-record",
                    "target1",
                    "--side",
                    "right",
                    "--read-kmer-support-k",
                    "4",
                    "--max-tail-bases",
                    "2",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-source-match",
                    "--terminal-target-protein-records",
                    f"match={source_match_records}",
                    "--out",
                    str(source_match_out),
                ],
                check=True,
            )
            source_match_row = read_tsv(source_match_out)[0]
            self.assertEqual(source_match_row["status"], "ready")
            self.assertEqual(source_match_row["protein_source_matched"], "true")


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
                    records.append((header.split()[0], "".join(parts)))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header:
        records.append((header.split()[0], "".join(parts)))
    return records


if __name__ == "__main__":
    unittest.main()
