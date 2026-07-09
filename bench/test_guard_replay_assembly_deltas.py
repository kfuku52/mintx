"""Tests for guard_replay_assembly_deltas.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("guard_replay_assembly_deltas.py")


class GuardReplayAssemblyDeltasTest(unittest.TestCase):
    def test_passes_when_full_improves_without_chimeric_or_uncontained_regression(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            replay = root / "replay.tsv"
            summary = root / "summary.tsv"
            baseline.write_text(
                "metric\tvalue\n"
                "full_interval_or_truth_contained_recall\t0.05\n"
                "full_transcript_recall\t0.04\n"
                "path_chimeric_rate\t0.50\n"
                "uncontained_contigs\t10\n"
            )
            replay.write_text(
                "metric\tvalue\n"
                "full_interval_or_truth_contained_recall\t0.08\n"
                "full_transcript_recall\t0.07\n"
                "path_chimeric_rate\t0.48\n"
                "uncontained_contigs\t10\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--baseline-eval",
                    str(baseline),
                    "--replay-eval",
                    str(replay),
                    "--summary-out",
                    str(summary),
                    "--min-full-contained-increase",
                    "0.02",
                    "--fail-on-guard-fail",
                ],
                check=True,
            )

            row = read_tsv(summary)[0]
            self.assertEqual(row["guard_status"], "pass")
            self.assertEqual(row["delta_full_contained"], "0.03")
            self.assertEqual(row["delta_uncontained"], "0")

    def test_fails_on_chimeric_or_uncontained_regression(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            baseline = root / "baseline.tsv"
            replay = root / "replay.tsv"
            summary = root / "summary.tsv"
            baseline.write_text(
                "eval_full_interval_or_truth_contained_recall\teval_path_chimeric_rate\teval_uncontained_contigs\n"
                "0.05\t0.50\t10\n"
            )
            replay.write_text(
                "eval_full_interval_or_truth_contained_recall\teval_path_chimeric_rate\teval_uncontained_contigs\n"
                "0.08\t0.51\t11\n"
            )

            proc = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--baseline-eval",
                    str(baseline),
                    "--replay-eval",
                    str(replay),
                    "--summary-out",
                    str(summary),
                    "--fail-on-guard-fail",
                ],
                check=False,
            )

            self.assertEqual(proc.returncode, 1)
            row = read_tsv(summary)[0]
            self.assertEqual(row["guard_status"], "fail")
            self.assertEqual(row["delta_chimeric_rate"], "0.01")
            self.assertEqual(row["delta_uncontained"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


if __name__ == "__main__":
    unittest.main()
