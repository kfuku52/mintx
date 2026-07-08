#!/usr/bin/env python3
"""Tests for run_near_full_terminal_walk_replay.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("run_near_full_terminal_walk_replay.py")


class RunNearFullTerminalWalkReplayTest(unittest.TestCase):
    def test_dry_run_writes_probe_materialize_and_eval_commands(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "out"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case",
                    "seedA=component.fa:reads:truth.fa",
                    "--terminal-targets",
                    "targets.tsv",
                    "--outdir",
                    str(outdir),
                    "--probe-selection-preset",
                    "near-full-gap75-branch-prefix35",
                    "--materialization-preset",
                    "near-full-gap75-branch-prefix35-selected",
                    "--dry-run",
                ],
                check=True,
            )

            commands = (outdir / "commands.sh").read_text().splitlines()
            self.assertEqual(len(commands), 3)
            self.assertIn("probe_partial_terminal_walk_extensions.py", commands[0])
            self.assertIn("--selection-preset near-full-gap75-branch-prefix35", commands[0])
            self.assertIn("--selected-out", commands[0])
            self.assertIn("materialize_partial_terminal_extensions.py", commands[1])
            self.assertIn(
                "--materialization-preset near-full-gap75-branch-prefix35-selected",
                commands[1],
            )
            self.assertIn("evaluate_sim.py", commands[2])

    def test_performance_comparison_reads_baseline_and_current(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "out"
            case_dir = outdir / "seedA"
            case_dir.mkdir(parents=True)
            write_eval(case_dir / "eval.tsv", full="0.6", coverage="0.8")
            baseline = root / "baseline.tsv"
            baseline.write_text(
                "cycle\tcases\tfull+contained_recall\tpartial/full_recall\t"
                "mean_transcript_coverage\trecords\tuncontained\tchimeric_rate\n"
                "Cycle674\t1\t0.5\t0.7\t0.75\t10\t2\t0.1\n"
            )
            previous = root / "previous.tsv"
            previous.write_text(
                "cycle\tcases\tfull+contained_recall\tpartial/full_recall\t"
                "mean_transcript_coverage\trecords\tuncontained\tchimeric_rate\n"
                "Cycle683\t1\t0.55\t0.75\t0.78\t11\t1\t0.05\n"
            )

            sys.path.insert(0, str(Path(__file__).parent))
            import run_near_full_terminal_walk_replay as module

            module.write_performance_comparison(
                outdir / "comparison.tsv",
                "Cycle684",
                [module.Case("seedA", Path("component.fa"), Path("reads"), Path("truth.fa"))],
                baseline_table=baseline,
                baseline_cycle="Cycle674",
                previous_table=previous,
                previous_cycle="Cycle683",
            )

            with (outdir / "comparison.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["cycle"] for row in rows], ["Cycle674", "Cycle683", "Cycle684"])
            self.assertEqual(rows[-1]["full+contained_recall"], "0.6")
            self.assertEqual(rows[-1]["mean_transcript_coverage"], "0.8")


def write_eval(path: Path, *, full: str, coverage: str) -> None:
    values = {
        "full_interval_or_truth_contained_recall": full,
        "partial_or_full_transcript_recall": "0.9",
        "mean_transcript_coverage": coverage,
        "assembly_records": "12",
        "uncontained_contigs": "1",
        "path_chimeric_rate": "0.02",
    }
    with path.open("w") as handle:
        handle.write("metric\tvalue\n")
        for metric, value in values.items():
            handle.write(f"{metric}\t{value}\n")


if __name__ == "__main__":
    unittest.main()
