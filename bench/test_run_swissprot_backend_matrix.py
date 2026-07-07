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
            comparisons = read_tsv(outdir / "backend_comparison.tsv")
            self.assertEqual(
                {
                    (row["read_remap_backend"], row["status"])
                    for row in comparisons
                },
                {("internal", "dry_run"), ("bowtie2", "skipped")},
            )
            internal = [
                row for row in comparisons if row["read_remap_backend"] == "internal"
            ][0]
            self.assertEqual(internal["cycle"], "Cycle604")
            self.assertEqual(internal["sketch_status"], "dry_run")
            self.assertEqual(internal["diamond_status"], "dry_run")
            remap_comparisons = read_tsv(outdir / "remap_backend_comparison.tsv")
            self.assertEqual(
                {
                    (row["swissprot_backend"], row["status"])
                    for row in remap_comparisons
                },
                {("sketch", "skipped"), ("diamond", "skipped")},
            )
            sketch = [
                row for row in remap_comparisons if row["swissprot_backend"] == "sketch"
            ][0]
            self.assertEqual(sketch["cycle"], "Cycle604")
            self.assertEqual(sketch["internal_status"], "dry_run")
            self.assertEqual(sketch["bowtie2_status"], "skipped")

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
            self.assertNotIn("--mintx-swissprot-candidate-summary", command_text)

    def test_dry_run_forwards_candidate_summary_when_requested(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "matrix"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--outdir",
                    str(outdir),
                    "--dry-run",
                    "--mintx-swissprot-candidate-summary",
                    "auto",
                    "--bowtie2",
                    str(root / "missing-bowtie2"),
                    "--bowtie2-build",
                    str(root / "missing-bowtie2-build"),
                ],
                check=True,
            )

            command_text = (outdir / "command.txt").read_text()
            self.assertIn("--mintx-swissprot-candidate-summary auto", command_text)

    def test_dry_run_accepts_profile_subset(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "matrix"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--outdir",
                    str(outdir),
                    "--dry-run",
                    "--profiles",
                    "mintx_swissprot_sketch_internal",
                ],
                check=True,
            )

            rows = read_tsv(outdir / "summary.tsv")
            self.assertEqual(
                [row["tool"] for row in rows],
                ["mintx_swissprot_sketch_internal"],
            )
            command_text = (outdir / "command.txt").read_text()
            self.assertIn("--tools mintx_swissprot_sketch_internal", command_text)
            self.assertNotIn("mintx_swissprot_diamond_internal", command_text)

    def test_dry_run_rejects_unknown_profile(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            proc = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--left",
                    str(root / "reads_1.fq"),
                    "--outdir",
                    str(root / "matrix"),
                    "--dry-run",
                    "--profiles",
                    "mintx_swissprot_unknown",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )

            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("unknown --profiles", proc.stderr)

    def test_matrix_row_preserves_risk_and_gate_metrics(self) -> None:
        import importlib.util

        spec = importlib.util.spec_from_file_location("matrix", SCRIPT)
        module = importlib.util.module_from_spec(spec)
        assert spec.loader is not None
        spec.loader.exec_module(module)

        row = module.matrix_row(
            {
                "tool": "mintx_swissprot_sketch_internal",
                "status": "ok",
                "eval_uncontained_contigs": "27",
                "eval_path_chimeric_rate": "0.2708",
                "read_terminal_mate_union_rescue_replay_as_assembly_gate_status": "passed_eval_safe",
                "read_terminal_mate_union_rescue_replay_as_assembly_delta_uncontained": "6",
                "read_terminal_mate_union_rescue_replay_as_assembly_delta_uncontained_per_full_plus": "300",
                "read_terminal_mate_union_rescue_replay_as_assembly_delta_path_chimeric_rate": "0.0348783",
                "read_terminal_mate_union_rescue_replay_as_assembly_delta_path_chimeric_rate_per_full_plus": "1.74391",
                "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_records": "41",
                "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_total_bases": "1145",
                "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_max_add_per_side": "60",
            },
            module.DatasetSpec("arabidopsis", "reads_1.fq", "reads_2.fq", "truth.fa"),
            "Cycle619",
        )

        self.assertEqual(row["cycle"], "Cycle619")
        self.assertEqual(row["eval_uncontained_contigs"], "27")
        self.assertEqual(row["eval_path_chimeric_rate"], "0.2708")
        self.assertEqual(
            row["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"],
            "passed_eval_safe",
        )
        self.assertEqual(
            row[
                "read_terminal_mate_union_rescue_replay_as_assembly_delta_uncontained_per_full_plus"
            ],
            "300",
        )
        self.assertEqual(
            row[
                "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_total_bases"
            ],
            "1145",
        )

    def test_backend_comparison_rows_report_ratios_and_deltas(self) -> None:
        import importlib.util

        spec = importlib.util.spec_from_file_location("matrix", SCRIPT)
        module = importlib.util.module_from_spec(spec)
        assert spec.loader is not None
        spec.loader.exec_module(module)

        rows = module.backend_comparison_rows(
            [
                {
                    "cycle": "Cycle605",
                    "dataset_label": "arabidopsis",
                    "tool": "mintx_swissprot_sketch_internal",
                    "swissprot_backend": "sketch",
                    "read_remap_backend": "internal",
                    "status": "ok",
                    "seconds": "10",
                    "peak_rss_bytes": str(20 * 1024 * 1024),
                    "eval_full_interval_or_truth_contained_recall": "0.5",
                    "eval_interval_covered_75_recall": "0.75",
                    "eval_mean_transcript_coverage": "0.7",
                },
                {
                    "cycle": "Cycle605",
                    "dataset_label": "arabidopsis",
                    "tool": "mintx_swissprot_diamond_internal",
                    "swissprot_backend": "diamond",
                    "read_remap_backend": "internal",
                    "status": "ok",
                    "seconds": "25",
                    "peak_rss_bytes": str(80 * 1024 * 1024),
                    "eval_full_interval_or_truth_contained_recall": "0.55",
                    "eval_interval_covered_75_recall": "0.8",
                    "eval_mean_transcript_coverage": "0.72",
                },
            ]
        )

        self.assertEqual(len(rows), 1)
        row = rows[0]
        self.assertEqual(row["status"], "ok")
        self.assertEqual(row["diamond_to_sketch_seconds_ratio"], "2.5")
        self.assertEqual(row["sketch_peak_rss_mib"], "20.0")
        self.assertEqual(row["diamond_peak_rss_mib"], "80.0")
        self.assertEqual(row["diamond_to_sketch_rss_ratio"], "4")
        self.assertEqual(row["diamond_minus_sketch_full_contained_recall"], "0.05")
        self.assertEqual(row["diamond_minus_sketch_partial_or_full_recall"], "0.05")
        self.assertEqual(row["diamond_minus_sketch_mean_transcript_coverage"], "0.02")

    def test_remap_backend_comparison_rows_report_ratios_and_deltas(self) -> None:
        import importlib.util

        spec = importlib.util.spec_from_file_location("matrix", SCRIPT)
        module = importlib.util.module_from_spec(spec)
        assert spec.loader is not None
        spec.loader.exec_module(module)

        rows = module.remap_backend_comparison_rows(
            [
                {
                    "cycle": "Cycle616",
                    "dataset_label": "arabidopsis",
                    "tool": "mintx_swissprot_sketch_internal",
                    "swissprot_backend": "sketch",
                    "read_remap_backend": "internal",
                    "status": "ok",
                    "seconds": "10",
                    "peak_rss_bytes": str(20 * 1024 * 1024),
                    "eval_full_interval_or_truth_contained_recall": "0.5",
                    "eval_interval_covered_75_recall": "0.75",
                    "eval_mean_transcript_coverage": "0.7",
                },
                {
                    "cycle": "Cycle616",
                    "dataset_label": "arabidopsis",
                    "tool": "mintx_swissprot_sketch_bowtie2",
                    "swissprot_backend": "sketch",
                    "read_remap_backend": "bowtie2",
                    "status": "ok",
                    "seconds": "15",
                    "peak_rss_bytes": str(30 * 1024 * 1024),
                    "eval_full_interval_or_truth_contained_recall": "0.5",
                    "eval_interval_covered_75_recall": "0.76",
                    "eval_mean_transcript_coverage": "0.71",
                },
            ]
        )

        self.assertEqual(len(rows), 1)
        row = rows[0]
        self.assertEqual(row["status"], "ok")
        self.assertEqual(row["bowtie2_to_internal_seconds_ratio"], "1.5")
        self.assertEqual(row["internal_peak_rss_mib"], "20.0")
        self.assertEqual(row["bowtie2_peak_rss_mib"], "30.0")
        self.assertEqual(row["bowtie2_to_internal_rss_ratio"], "1.5")
        self.assertEqual(row["bowtie2_minus_internal_full_contained_recall"], "0")
        self.assertEqual(row["bowtie2_minus_internal_partial_or_full_recall"], "0.01")
        self.assertEqual(row["bowtie2_minus_internal_mean_transcript_coverage"], "0.01")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
