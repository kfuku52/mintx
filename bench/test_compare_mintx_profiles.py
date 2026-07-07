#!/usr/bin/env python3
"""Tests for direct MinTx benchmark profiles in compare.py."""

from __future__ import annotations

import csv
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("compare.py")


class CompareMinTxProfilesTest(unittest.TestCase):
    def test_default_direct_profiles_use_distinct_presets_and_stems(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "compare"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--right",
                    str(root / "reads_2.fq"),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx,mintx_precise",
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                ],
                check=True,
            )

            rows = {
                row["tool"]: row
                for row in read_tsv(outdir / "summary.tsv")
            }
            self.assertEqual(set(rows), {"mintx", "mintx_precise"})

            mintx_cmd = shlex.split(rows["mintx"]["command"])
            precise_cmd = shlex.split(rows["mintx_precise"]["command"])
            self.assertEqual(
                flag_value(mintx_cmd, "--component-preset"),
                "degraded-recall-full-chase-noisy",
            )
            self.assertEqual(
                flag_value(precise_cmd, "--component-preset"),
                "degraded-recall",
            )
            self.assertEqual(flag_value(mintx_cmd, "-o"), str(outdir / "mintx.fa"))
            self.assertEqual(
                flag_value(precise_cmd, "-o"),
                str(outdir / "mintx_precise.fa"),
            )
            self.assertEqual(
                flag_value(precise_cmd, "--report"),
                str(outdir / "mintx_precise.report.tsv"),
            )
            self.assertEqual(
                flag_value(precise_cmd, "--work-dir"),
                str(outdir / "mintx_precise-buckets"),
            )

    def test_explicit_component_preset_overrides_direct_alias_defaults(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "compare"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx,mintx_precise",
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                    "--mintx-component-preset",
                    "large-clean",
                ],
                check=True,
            )

            rows = read_tsv(outdir / "summary.tsv")
            for row in rows:
                self.assertEqual(
                    flag_value(shlex.split(row["command"]), "--component-preset"),
                    "large-clean",
                )

    def test_swissprot_direct_profiles_select_diamond_or_internal_sketch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "compare"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx_swissprot_diamond,mintx_swissprot_sketch",
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                    "--mintx-swissprot-fasta",
                    str(root / "swissprot.fa.gz"),
                ],
                check=True,
            )

            rows = {
                row["tool"]: row
                for row in read_tsv(outdir / "summary.tsv")
            }
            diamond_cmd = shlex.split(rows["mintx_swissprot_diamond"]["command"])
            sketch_cmd = shlex.split(rows["mintx_swissprot_sketch"]["command"])
            self.assertEqual(flag_value(diamond_cmd, "--swissprot-guide"), "annotate")
            self.assertEqual(flag_value(sketch_cmd, "--swissprot-guide"), "sketch")
            self.assertEqual(
                flag_value(diamond_cmd, "-o"),
                str(outdir / "mintx_swissprot_diamond.fa"),
            )
            self.assertEqual(
                flag_value(sketch_cmd, "--report"),
                str(outdir / "mintx_swissprot_sketch.report.tsv"),
            )

    def test_read_remap_direct_profiles_are_accepted_tools(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "compare"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx_remap_bowtie2,mintx_remap_internal",
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                ],
                check=True,
            )

            self.assertEqual(
                {row["tool"] for row in read_tsv(outdir / "summary.tsv")},
                {"mintx_remap_bowtie2", "mintx_remap_internal"},
            )

    def test_swissprot_remap_matrix_profiles_select_both_backends(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "compare"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    (
                        "mintx_swissprot_diamond_bowtie2,"
                        "mintx_swissprot_diamond_internal,"
                        "mintx_swissprot_sketch_bowtie2,"
                        "mintx_swissprot_sketch_internal"
                    ),
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                    "--mintx-swissprot-fasta",
                    str(root / "swissprot.fa.gz"),
                ],
                check=True,
            )

            rows = {
                row["tool"]: row
                for row in read_tsv(outdir / "summary.tsv")
            }
            self.assertEqual(
                set(rows),
                {
                    "mintx_swissprot_diamond_bowtie2",
                    "mintx_swissprot_diamond_internal",
                    "mintx_swissprot_sketch_bowtie2",
                    "mintx_swissprot_sketch_internal",
                },
            )
            for tool, guide, remap in [
                ("mintx_swissprot_diamond_bowtie2", "annotate", "bowtie2"),
                ("mintx_swissprot_diamond_internal", "annotate", "internal"),
                ("mintx_swissprot_sketch_bowtie2", "sketch", "bowtie2"),
                ("mintx_swissprot_sketch_internal", "sketch", "internal"),
            ]:
                cmd = shlex.split(rows[tool]["command"])
                self.assertEqual(flag_value(cmd, "--swissprot-guide"), guide)
                self.assertEqual(
                    compare_profile_remap_method(tool),
                    remap,
                )


def flag_value(cmd: list[str], flag: str) -> str:
    return cmd[cmd.index(flag) + 1]


def compare_profile_remap_method(tool: str) -> str:
    import importlib.util

    spec = importlib.util.spec_from_file_location("compare", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module.mintx_profile_read_remap_method(
        type("Args", (), {"read_remap_method": "bowtie2"})(),
        tool,
    )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
