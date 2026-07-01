#!/usr/bin/env python3
"""Tests for run_real_read_panel.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("run_real_read_panel.py")


class RunRealReadPanelTest(unittest.TestCase):
    def test_custom_sample_dry_run_writes_manifest_and_commands(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                "\n".join(
                    [
                        ">tx1 gene:gene1 transcript_biotype:protein_coding",
                        "ACGTACGTACGTACGTACGTACGTACGTACGT",
                        ">tx2 gene:gene2 transcript_biotype:protein_coding",
                        "TGCATGCATGCATGCATGCATGCATGCATGCA",
                    ]
                )
                + "\n"
            )
            left = root / "reads_1.fq.gz"
            right = root / "reads_2.fq.gz"
            left.write_bytes(b"not used in dry-run")
            right.write_bytes(b"not used in dry-run")
            samples = root / "samples.tsv"
            samples.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "scientific_name",
                        "transcript_fasta",
                        "left",
                        "right",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-real",
                        "ensembl",
                        "plants",
                        "local_species",
                        "Local species",
                        str(fasta),
                        str(left),
                        str(right),
                        "protein_coding",
                        "2",
                        "20",
                    ]
                )
                + "\n"
            )
            outdir = root / "panel"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--sample-tsv",
                    str(samples),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx,mintx_adaptive",
                    "--read-remap",
                    "--bowtie2",
                    "/opt/mintx-bench/bin/bowtie2",
                    "--bowtie2-build",
                    "/opt/mintx-bench/bin/bowtie2-build",
                    "--per-record-details",
                    "--mintx-component-read-terminal-post-prefix-graft-min-replaced-sources",
                    "2",
                    "--mintx-component-read-terminal-extend-require-max-shared-path-relation",
                    "terminal-extension-or-overlap",
                    "--dry-run",
                ],
                check=True,
            )

            manifest = read_tsv(outdir / "real_read_manifest.tsv")
            self.assertEqual(len(manifest), 1)
            self.assertEqual(manifest[0]["sample_id"], "local-real")
            self.assertEqual(manifest[0]["left"], str(left))
            self.assertEqual(manifest[0]["right"], str(right))

            commands = read_tsv(outdir / "real_read_commands.tsv")
            self.assertEqual([row["stage"] for row in commands], ["prepare", "reads", "compare"])
            self.assertEqual([row["status"] for row in commands], ["dry_run", "local", "dry_run"])
            self.assertIn("prepare_real_transcriptome.py", commands[0]["command"])
            self.assertIn("local-reads", commands[1]["command"])
            self.assertIn("compare.py", commands[2]["command"])
            self.assertIn("--truth", commands[2]["command"])
            self.assertIn("--per-record-details", commands[2]["command"])
            self.assertIn(
                "--mintx-component-read-terminal-post-prefix-graft-min-replaced-sources 2",
                commands[2]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-require-max-shared-path-relation terminal-extension-or-overlap",
                commands[2]["command"],
            )
            self.assertIn("--read-remap", commands[2]["command"])
            self.assertIn("--bowtie2 /opt/mintx-bench/bin/bowtie2", commands[2]["command"])
            self.assertIn(
                "--bowtie2-build /opt/mintx-bench/bin/bowtie2-build",
                commands[2]["command"],
            )

    def test_compare_variants_dry_run_write_labeled_compare_commands(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            left = root / "reads_1.fq.gz"
            right = root / "reads_2.fq.gz"
            left.write_bytes(b"not used in dry-run")
            right.write_bytes(b"not used in dry-run")
            samples = root / "samples.tsv"
            samples.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "scientific_name",
                        "transcript_fasta",
                        "left",
                        "right",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-real",
                        "ensembl",
                        "plants",
                        "local_species",
                        "Local species",
                        str(fasta),
                        str(left),
                        str(right),
                        "protein_coding",
                        "1",
                        "20",
                    ]
                )
                + "\n"
            )
            outdir = root / "panel"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--sample-tsv",
                    str(samples),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx_multimin",
                    "--compare-variant",
                    "high",
                    "--mintx-multimin-counts-preset high-recall",
                    "--compare-variant",
                    "low",
                    "--mintx-multimin-counts-preset low-resource",
                    "--variant-summary-out",
                    str(outdir / "variant_summary.tsv"),
                    "--variant-summary-baseline",
                    "high",
                    "--variant-summary-uncontained-metric",
                    "eval_uncontained_novel_kmer_contigs",
                    "--variant-summary-max-quality-loss",
                    "0.01",
                    "--variant-summary-metric",
                    "remap_per_assembly_mbase",
                    "--variant-summary-require-report-sum",
                    "component_path_read_terminal_extended_paths>=1",
                    "--dry-run",
                ],
                check=True,
            )

            manifest = read_tsv(outdir / "real_read_manifest.tsv")
            self.assertEqual([row["compare_variant"] for row in manifest], ["high", "low"])
            self.assertTrue(manifest[0]["compare_dir"].endswith("/high"))
            self.assertTrue(manifest[1]["compare_dir"].endswith("/low"))

            commands = read_tsv(outdir / "real_read_commands.tsv")
            compare_commands = [row for row in commands if row["stage"] == "compare"]
            self.assertEqual([row["compare_variant"] for row in compare_commands], ["high", "low"])
            self.assertIn("--mintx-multimin-counts-preset high-recall", compare_commands[0]["command"])
            self.assertIn("--mintx-multimin-counts-preset low-resource", compare_commands[1]["command"])

            variant_summary_commands = [
                row for row in commands if row["stage"] == "variant_summary"
            ]
            self.assertEqual(len(variant_summary_commands), 1)
            self.assertEqual(variant_summary_commands[0]["status"], "dry_run")
            self.assertEqual(variant_summary_commands[0]["compare_variant"], "high")
            self.assertIn("summarize_compare_variants.py", variant_summary_commands[0]["command"])
            self.assertIn("real_read_summary.tsv", variant_summary_commands[0]["command"])
            self.assertIn("--baseline-variant high", variant_summary_commands[0]["command"])
            self.assertIn(
                "--uncontained-metric eval_uncontained_novel_kmer_contigs",
                variant_summary_commands[0]["command"],
            )
            self.assertIn("--max-quality-loss 0.01", variant_summary_commands[0]["command"])
            self.assertIn("--metric remap_per_assembly_mbase", variant_summary_commands[0]["command"])
            self.assertIn(
                "--require-report-sum 'component_path_read_terminal_extended_paths>=1'",
                variant_summary_commands[0]["command"],
            )

    def test_compare_only_requires_existing_reads_and_truth(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            left = root / "reads_1.fq.gz"
            right = root / "reads_2.fq.gz"
            left.write_bytes(b"not used")
            right.write_bytes(b"not used")
            samples = root / "samples.tsv"
            samples.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "scientific_name",
                        "transcript_fasta",
                        "left",
                        "right",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-real",
                        "ensembl",
                        "plants",
                        "local_species",
                        "Local species",
                        str(fasta),
                        str(left),
                        str(right),
                        "protein_coding",
                        "1",
                        "20",
                    ]
                )
                + "\n"
            )
            outdir = root / "panel"
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--sample-tsv",
                    str(samples),
                    "--outdir",
                    str(outdir),
                    "--tools",
                    "mintx",
                    "--compare-only",
                ],
                text=True,
                capture_output=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("compare inputs are missing", result.stderr)
            self.assertIn("real_transcripts.fa", result.stderr)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
