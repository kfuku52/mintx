#!/usr/bin/env python3
"""Tests for run_default_feature_validation.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("run_default_feature_validation.py")


class RunDefaultFeatureValidationTest(unittest.TestCase):
    def test_dry_run_writes_all_variant_commands(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            reads = root / "reads"
            reads.mkdir()
            for name in ["reads_1.fq", "reads_2.fq", "reads.transcripts.fa"]:
                (reads / name).write_text("@x\nACGT\n+\nIIII\n")
            outdir = root / "out"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--dataset",
                    f"local={reads}",
                    "--outdir",
                    str(outdir),
                    "--dry-run",
                ],
                check=True,
            )

            commands = (outdir / "commands.sh").read_text().splitlines()
            self.assertEqual(len(commands), 8)
            self.assertTrue(any("no-mintx" in command for command in commands))
            self.assertTrue(any("one-ended-full-chase-additive" in command for command in commands))

    def test_summary_adds_deltas(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            outdir = root / "out"
            for variant, records in [("default", "10"), ("no_terminal", "12")]:
                run_dir = outdir / "local" / variant
                run_dir.mkdir(parents=True)
                write_summary(run_dir / "summary.tsv", records=records)
            for variant in [
                "no_path",
                "no_tail",
                "no_terminal_no_path",
                "no_terminal_no_tail",
                "no_path_no_tail",
                "no_recent_prunes",
            ]:
                run_dir = outdir / "local" / variant
                run_dir.mkdir(parents=True)
                write_summary(run_dir / "summary.tsv", records="10")

            sys.path.insert(0, str(Path(__file__).parent))
            import run_default_feature_validation as module

            module.write_summary(outdir, [module.Dataset("local", root)])

            with (outdir / "combined_ablation_summary.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            no_terminal = next(row for row in rows if row["variant"] == "no_terminal")
            self.assertEqual(no_terminal["delta_records"], "2")


def write_summary(path: Path, *, records: str) -> None:
    fields = [
        "status",
        "seconds",
        "peak_rss_bytes",
        "eval_full_interval_or_truth_contained_recall",
        "eval_partial_or_full_transcript_recall",
        "eval_mean_transcript_coverage",
        "eval_full_transcript_kmer_recall",
        "eval_kmer_precision",
        "eval_uncontained_contigs",
        "assembly_records",
        "assembly_bases",
        "read_terminal_mate_union_rescue_replay_status",
        "read_terminal_mate_union_rescue_replay_terminal_kmer_contained_output_pruned_records",
        "read_terminal_mate_union_rescue_replay_path_overlap_alternative_output_pruned_records",
        "read_terminal_mate_union_rescue_replay_tail_alternative_output_pruned_records",
    ]
    values = {
        "status": "ok",
        "seconds": "1.0",
        "peak_rss_bytes": "1048576",
        "eval_full_interval_or_truth_contained_recall": "0.5",
        "eval_partial_or_full_transcript_recall": "0.8",
        "eval_mean_transcript_coverage": "0.7",
        "eval_full_transcript_kmer_recall": "0.6",
        "eval_kmer_precision": "1.0",
        "eval_uncontained_contigs": "3",
        "assembly_records": records,
        "assembly_bases": "1000",
        "read_terminal_mate_union_rescue_replay_status": "ok",
        "read_terminal_mate_union_rescue_replay_terminal_kmer_contained_output_pruned_records": "1",
        "read_terminal_mate_union_rescue_replay_path_overlap_alternative_output_pruned_records": "2",
        "read_terminal_mate_union_rescue_replay_tail_alternative_output_pruned_records": "3",
    }
    path.write_text("\t".join(fields) + "\n" + "\t".join(values[f] for f in fields) + "\n")


if __name__ == "__main__":
    unittest.main()
