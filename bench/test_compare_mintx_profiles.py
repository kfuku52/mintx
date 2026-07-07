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

    def test_mate_union_preset_expands_probe_and_rescue_flags(self) -> None:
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
                    "mintx",
                    "--check-tools-only",
                    "--mintx-bin",
                    str(root / "missing-mintx"),
                    "--mintx-component-read-terminal-mate-union-preset",
                    "one-ended-full-chase",
                ],
                check=True,
            )

            [row] = read_tsv(outdir / "summary.tsv")
            cmd = shlex.split(row["command"])
            self.assertIn("--component-read-terminal-applied", cmd)

    def test_mate_union_preset_sets_posthoc_defaults(self) -> None:
        module = load_compare_module()
        args = type(
            "Args",
            (),
            {
                "mintx_component_read_terminal_mate_union_preset": "one-ended-full-chase",
                "mintx_component_read_terminal_mate_union_mate_kind": [],
            },
        )()

        module.apply_mintx_mate_union_preset(args)

        self.assertEqual(args.mintx_component_read_terminal_applied_summary, "auto")
        self.assertEqual(args.mintx_component_read_terminal_mate_union_summary, "auto")
        self.assertEqual(args.mintx_component_read_terminal_mate_union_min_overlap, 12)
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_component_mate_scan,
            "one_ended_terminal",
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_mate_kind,
            ["sequence_after_max_shared", "extension_shared"],
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_fasta_include_contained
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_summary_require_recommendation
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay,
            "auto",
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_require_recommendation
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_gate,
            "eval-safe",
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_records
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_output_records
        )

    def test_mate_union_additive_preset_avoids_pruning_defaults(self) -> None:
        module = load_compare_module()
        args = type(
            "Args",
            (),
            {
                "mintx_component_read_terminal_mate_union_preset": (
                    "one-ended-full-chase-additive"
                ),
                "mintx_component_read_terminal_mate_union_mate_kind": [],
            },
        )()

        module.apply_mintx_mate_union_preset(args)

        self.assertEqual(args.mintx_component_read_terminal_mate_union_summary, "auto")
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay,
            "auto",
        )
        self.assertTrue(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_output_records
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_records
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_output_records
        )
        self.assertFalse(
            args.mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_with_assembly_records
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_precision_loss,
            0.0005,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_uncontained_increase,
            6.0,
        )
        self.assertEqual(
            args.mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_path_chimeric_rate_increase,
            0.04,
        )

    def test_mate_union_output_change_counter_includes_additive_steps(self) -> None:
        module = load_compare_module()
        self.assertEqual(
            module.read_terminal_mate_union_rescue_replay_output_change_count(
                {
                    "read_terminal_mate_union_rescue_replay_appended_records": "0",
                    "read_terminal_mate_union_rescue_replay_input_assembly_stitched_records": "7",
                    "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_records": "70",
                    "read_terminal_mate_union_rescue_replay_contained_output_pruned_records": "0",
                }
            ),
            77,
        )


def flag_value(cmd: list[str], flag: str) -> str:
    return cmd[cmd.index(flag) + 1]


def compare_profile_remap_method(tool: str) -> str:
    module = load_compare_module()
    return module.mintx_profile_read_remap_method(
        type("Args", (), {"read_remap_method": "bowtie2"})(),
        tool,
    )


def load_compare_module():
    import importlib.util

    spec = importlib.util.spec_from_file_location("compare", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
