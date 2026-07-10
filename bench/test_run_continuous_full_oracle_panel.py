#!/usr/bin/env python3
"""Tests for run_continuous_full_oracle_panel.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("run_continuous_full_oracle_panel.py")


class RunContinuousFullOraclePanelTest(unittest.TestCase):
    def test_aggregates_tool_rows_over_datasets(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(">tx gene_id=g1\nAAACCCGGGTTT\n")
            exact = root / "exact.fa"
            exact.write_text(">full\nAAACCCGGGTTT\n")
            partial = root / "partial.fa"
            partial.write_text(">part\nAAACCC\n")
            reads = root / "reads.fq"
            write_fastq(reads, ["AAACCCGGGTTT"] * 2)
            manifest = root / "manifest.tsv"
            write_tsv(
                manifest,
                [
                    {
                        "dataset": "seed1",
                        "tool": "tool_a",
                        "truth": truth,
                        "assembly": exact,
                        "left": reads,
                        "right": reads,
                    },
                    {
                        "dataset": "seed2",
                        "tool": "tool_a",
                        "truth": truth,
                        "assembly": partial,
                        "left": reads,
                        "right": reads,
                    },
                ],
            )
            outdir = root / "out"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--manifest",
                    str(manifest),
                    "--outdir",
                    str(outdir),
                    "-k",
                    "3",
                ],
                check=True,
            )

            row = read_tsv(outdir / "leaderboard.tsv")[0]
            self.assertEqual(row["cycle"], "Cycle892")
            self.assertEqual(row["datasets"], "2")
            self.assertEqual(row["truth_transcripts"], "2")
            self.assertEqual(row["exact_full_1record_count"], "1")
            self.assertEqual(row["exact_full_1record_recall"], "0.5")
            self.assertEqual(row["read_dbg_exact_path_recall"], "1")
            self.assertEqual(row["read_dbg_full90_recall"], "1")


def write_fastq(path: Path, sequences: list[str]) -> None:
    with path.open("w") as handle:
        for index, sequence in enumerate(sequences):
            handle.write(f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n")


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
