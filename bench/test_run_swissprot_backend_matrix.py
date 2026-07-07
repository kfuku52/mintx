#!/usr/bin/env python3
"""Tests for run_swissprot_backend_matrix.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("run_swissprot_backend_matrix.py")


class RunSwissProtBackendMatrixTest(unittest.TestCase):
    def test_dry_run_writes_profiles_and_skips_missing_bowtie2(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "matrix"
            missing = root / "missing-bowtie2"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--outdir",
                    str(outdir),
                    "--cycle",
                    "Cycle604",
                    "--dry-run",
                    "--bowtie2",
                    str(missing),
                    "--bowtie2-build",
                    str(missing),
                ],
                check=True,
            )

            rows = {row["tool"]: row for row in read_tsv(outdir / "summary.tsv")}
            self.assertEqual(
                set(rows),
                {
                    "mintx_swissprot_sketch_internal",
                    "mintx_swissprot_sketch_bowtie2",
                    "mintx_swissprot_diamond_internal",
                    "mintx_swissprot_diamond_bowtie2",
                },
            )
            self.assertEqual(rows["mintx_swissprot_sketch_internal"]["status"], "dry_run")
            self.assertEqual(rows["mintx_swissprot_sketch_internal"]["cycle"], "Cycle604")
            self.assertEqual(rows["mintx_swissprot_diamond_internal"]["swissprot_backend"], "diamond")
            self.assertEqual(rows["mintx_swissprot_sketch_internal"]["read_remap_backend"], "internal")
            self.assertEqual(rows["mintx_swissprot_sketch_internal"]["dataset_label"], "dataset")
            self.assertEqual(rows["mintx_swissprot_sketch_bowtie2"]["status"], "skipped")
            self.assertIn("missing", rows["mintx_swissprot_diamond_bowtie2"]["skip_reason"])

    def test_dry_run_accepts_multiple_dataset_specs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "matrix"
            missing = root / "missing-bowtie2"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--dataset",
                    f"arabidopsis={root / 'a_1.fq'},{root / 'a_2.fq'},{root / 'a.fa'}",
                    "--dataset",
                    f"yeast={root / 'y_1.fq'},{root / 'y_2.fq'},{root / 'y.fa'}",
                    "--outdir",
                    str(outdir),
                    "--dry-run",
                    "--bowtie2",
                    str(missing),
                    "--bowtie2-build",
                    str(missing),
                ],
                check=True,
            )

            rows = read_tsv(outdir / "summary.tsv")
            labels = {row["dataset_label"] for row in rows}
            self.assertEqual(labels, {"arabidopsis", "yeast"})
            self.assertEqual(len(rows), 8)
            arabidopsis = [row for row in rows if row["dataset_label"] == "arabidopsis"]
            self.assertTrue(all(row["left"].endswith("a_1.fq") for row in arabidopsis))
            command_text = (outdir / "command.txt").read_text()
            self.assertIn("arabidopsis", command_text)
            self.assertIn("yeast", command_text)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
