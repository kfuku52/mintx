#!/usr/bin/env python3
"""Tests for run_real_panel.py."""

from __future__ import annotations

import csv
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("run_real_panel.py")


class RunRealPanelTest(unittest.TestCase):
    def test_custom_reference_dry_run_writes_manifest_and_commands(self) -> None:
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
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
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
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "fresh:uniform:0",
                    "--seeds",
                    "7,11",
                    "--fragments",
                    "12",
                    "--read-remap",
                    "--bowtie2",
                    "/opt/mintx-bench/bin/bowtie2",
                    "--bowtie2-build",
                    "/opt/mintx-bench/bin/bowtie2-build",
                    "--per-record-details",
                    "--recall-failure-summary",
                    "auto",
                    "--recall-failure-opportunity-out",
                    "auto",
                    "--recall-failure-opportunity-plan-out",
                    "auto",
                    "--mintx-component-read-terminal-post-prefix-graft-min-replaced-sources",
                    "2",
                    "--mintx-component-read-terminal-post-prefix-graft-min-contained-records",
                    "3",
                    "--mintx-component-read-terminal-extend-require-max-shared-path-relation",
                    "terminal-extension-or-overlap",
                    "--mintx-component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction",
                    "0.2",
                    "--mintx-component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction",
                    "0.3",
                    "--mintx-component-read-terminal-extend-prefix-min-contained-records",
                    "1",
                    "--mintx-component-read-terminal-extend-suffix-min-contained-records",
                    "2",
                    "--mintx-component-read-terminal-applied-summary",
                    "auto",
                    "--mintx-component-read-terminal-applied-summary-guard",
                    "non-internal-variant",
                    "--mintx-component-read-terminal-applied-summary-replacement-signal",
                    "low_relation_lt_0_75",
                    "--mintx-component-read-terminal-candidate-summary",
                    "auto",
                    "--mintx-component-read-terminal-candidate-summary-gate-field",
                    "source_mean_cov",
                    "--mintx-component-read-terminal-candidate-summary-compound-gate",
                    "source_mean_cov>=44+candidate_terminal_same_component_shared_fraction<=0.2",
                    "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation",
                    "terminal-extension-or-overlap",
                    "--mintx-component-read-terminal-support-rejected-replay",
                    "auto",
                    "--mintx-component-read-terminal-support-rejected-replay-as-assembly",
                    "--mintx-component-read-terminal-support-rejected-replay-status",
                    "support_rejected,novelty_rejected",
                    "--mintx-component-read-terminal-support-rejected-replay-novelty-status",
                    "local_pass,source_rejected",
                    "--mintx-component-read-terminal-support-rejected-replay-side",
                    "prefix,suffix",
                    "--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases",
                    "60",
                    "--mintx-component-read-terminal-support-rejected-replay-allow-shorter-sequence-added-bases",
                    "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-max-same-component-shared-fraction",
                    "0.45",
                    "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-terminal-same-component-shared-fraction",
                    "0.005",
                    "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-source-mean-cov",
                    "1.5",
                    "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-max-component-introduced-novel-kmers",
                    "30",
                    "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-max-trimmed-extension-bases",
                    "30",
                    "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-max-same-component-shared-path-relation",
                    "shared_suffix",
                    "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-terminal-same-component-shared-path-relation",
                    "shared_suffix",
                    "--mintx-component-read-terminal-support-rejected-native-replay",
                    "--mintx-component-read-terminal-support-rejected-native-replay-min-extension-bases",
                    "2",
                    "--mintx-component-read-terminal-support-rejected-native-replay-max-extension-bases",
                    "55",
                    "--mintx-component-read-terminal-support-rejected-stitch",
                    "auto",
                    "--mintx-component-read-terminal-support-rejected-stitch-source-extension-copy-sources",
                    "--mintx-component-read-terminal-support-rejected-stitch-require-overlap-covers-source-extension",
                    "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-records",
                    "1",
                    "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-extra-records",
                    "0",
                    "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-read-pair-bridge-score",
                    "12",
                    "--mintx-component-read-terminal-mate-union-summary",
                    "auto",
                    "--mintx-component-read-terminal-mate-union-min-overlap",
                    "12",
                    "--mintx-component-read-terminal-mate-union-alignment-mode",
                    "anchor",
                    "--mintx-component-read-terminal-mate-union-component-mate-scan",
                    "one_ended_terminal",
                    "--mintx-component-read-terminal-mate-union-mate-kind",
                    "sequence_after_max_shared",
                    "--mintx-component-read-terminal-mate-union-mate-kind",
                    "extension_shared",
                    "--mintx-component-read-terminal-mate-union-require-path-relation",
                    "terminal_extension_or_overlap",
                    "--mintx-component-read-terminal-mate-union-fasta-include-contained",
                    "--mintx-component-read-terminal-mate-union-summary-require-recommendation",
                    "--mintx-component-read-terminal-mate-union-summary-min-candidate-truth-evaluated",
                    "2",
                    "--mintx-component-read-terminal-mate-union-summary-min-candidate-truth-supported",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-truth",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-component-records",
                    "2",
                    "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-extra-component-records",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-extra-anchor-score",
                    "50",
                    "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-candidate-truth-supported",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-truth-class-improved",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-terminal-gap-improved",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-candidate-truth-supported",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-truth-class-improved",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-terminal-gap-improved",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-coverage-improved",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-same-truth-hit",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-truth-class-improved",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-terminal-gap-improved",
                    "1",
                    "--mintx-component-read-terminal-mate-union-summary-min-coverage-delta-median",
                    "0.01",
                    "--mintx-component-read-terminal-mate-union-summary-max-truth-class-worsened",
                    "0",
                    "--mintx-component-read-terminal-mate-union-summary-max-terminal-gap-worsened",
                    "0",
                    "--mintx-component-read-terminal-mate-union-summary-max-candidate-truth-uncontained",
                    "0",
                    "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-candidate-truth-uncontained",
                    "0",
                    "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-truth-class-worsened",
                    "0",
                    "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-terminal-gap-worsened",
                    "0",
                    "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-candidate-truth-uncontained",
                    "0",
                    "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-truth-class-worsened",
                    "0",
                    "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-terminal-gap-worsened",
                    "0",
                    "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-coverage-worsened",
                    "0",
                    "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-changed-truth-hit",
                    "0",
                    "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-branch-risk-rows",
                    "0",
                    "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-branch-risk-divergence-units",
                    "6",
                    "--mintx-component-read-terminal-mate-union-summary-max-candidate-uncontained-novel",
                    "0",
                    "--mintx-component-prune-exact-delete-preset",
                    "guarded-isolated",
                    "--mintx-component-prune-exact-delete-soft-normal-only",
                    "--dry-run",
                ],
                check=True,
            )

            manifest = read_tsv(outdir / "panel_manifest.tsv")
            self.assertEqual(len(manifest), 2)
            self.assertEqual(manifest[0]["panel_id"], "local-panel")
            self.assertEqual(manifest[0]["scenario"], "fresh")
            self.assertEqual(manifest[1]["seed"], "11")

            commands = read_tsv(outdir / "panel_commands.tsv")
            self.assertEqual([row["stage"] for row in commands], ["prepare", "simulate", "compare", "simulate", "compare"])
            self.assertTrue(all(row["status"] == "dry_run" for row in commands))
            self.assertIn("prepare_real_transcriptome.py", commands[0]["command"])
            self.assertIn("compare.py", commands[-1]["command"])
            self.assertIn("--per-record-details", commands[-1]["command"])
            self.assertIn("--recall-failure-summary auto", commands[-1]["command"])
            self.assertIn(
                "--recall-failure-opportunity-out auto",
                commands[-1]["command"],
            )
            self.assertIn(
                "--recall-failure-opportunity-plan-out auto",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-post-prefix-graft-min-replaced-sources 2",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-post-prefix-graft-min-contained-records 3",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-require-max-shared-path-relation terminal-extension-or-overlap",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction 0.2",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction 0.3",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-prefix-min-contained-records 1",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-suffix-min-contained-records 2",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-applied-summary auto",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-applied-summary-guard non-internal-variant",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-applied-summary-replacement-signal low_relation_lt_0_75",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-candidate-summary auto",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-candidate-summary-gate-field source_mean_cov",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-candidate-summary-compound-gate "
                "'source_mean_cov>=44+candidate_terminal_same_component_shared_fraction<=0.2'",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation "
                "terminal-extension-or-overlap",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay auto",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-as-assembly",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-status "
                "support_rejected,novelty_rejected",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-novelty-status "
                "local_pass,source_rejected",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-side prefix,suffix",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases 60",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-allow-shorter-sequence-added-bases",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-max-same-component-shared-fraction 0.45",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-terminal-same-component-shared-fraction 0.005",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-source-mean-cov 1.5",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-max-component-introduced-novel-kmers 30",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-max-trimmed-extension-bases 30",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-max-same-component-shared-path-relation shared_suffix",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-terminal-same-component-shared-path-relation shared_suffix",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-native-replay",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-native-replay-min-extension-bases 2",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-native-replay-max-extension-bases 55",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-stitch auto",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-stitch-source-extension-copy-sources",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-stitch-require-overlap-covers-source-extension",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-records 1",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-extra-records 0",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-read-pair-bridge-score 12",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary auto",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-min-overlap 12",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-alignment-mode anchor",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-component-mate-scan one_ended_terminal",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-mate-kind sequence_after_max_shared",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-mate-kind extension_shared",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-require-path-relation terminal_extension_or_overlap",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-fasta-include-contained",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-coverage-improved 1",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-same-truth-hit 1",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-coverage-worsened 0",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-changed-truth-hit 0",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-branch-risk-rows 0",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-branch-risk-divergence-units 6",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-require-recommendation",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-candidate-truth-evaluated 2",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-candidate-truth-supported 1",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-truth 1",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-component-records 2",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-extra-component-records 1",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-extra-anchor-score 50",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-candidate-truth-supported 1",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-truth-class-improved 1",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-terminal-gap-improved 1",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-truth-class-improved 1",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-terminal-gap-improved 1",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-min-coverage-delta-median 0.01",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-max-truth-class-worsened 0",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-max-terminal-gap-worsened 0",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-max-candidate-truth-uncontained 0",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-candidate-truth-uncontained 0",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-truth-class-worsened 0",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-terminal-gap-worsened 0",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary-max-candidate-uncontained-novel 0",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-prune-exact-delete-preset guarded-isolated",
                commands[-1]["command"],
            )
            self.assertIn(
                "--mintx-component-prune-exact-delete-soft-normal-only",
                commands[-1]["command"],
            )
            self.assertIn("--read-remap", commands[-1]["command"])
            self.assertIn("--bowtie2 /opt/mintx-bench/bin/bowtie2", commands[-1]["command"])
            self.assertIn(
                "--bowtie2-build /opt/mintx-bench/bin/bowtie2-build",
                commands[-1]["command"],
            )

    def test_swissprot_replay_recommendations_dry_run_records_panel_stage(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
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
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "fresh:uniform:0",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--compare-extra",
                    "--mintx-swissprot-candidate-summary-calibration auto",
                    "--swissprot-replay-recommendations-out",
                    str(outdir / "swissprot_replay.aggregate.tsv"),
                    "--swissprot-replay-recommendations-recommendation-out",
                    str(outdir / "swissprot_replay.rank1.tsv"),
                    "--swissprot-replay-recommendations-variant-plan-out",
                    str(outdir / "swissprot_replay.variant_plan.tsv"),
                    "--swissprot-replay-recommendations-next-replay-worklist-out",
                    str(outdir / "swissprot_next_replay.worklist.tsv"),
                    "--swissprot-replay-recommendations-next-replay-worklist-omit-panel-args",
                    "--swissprot-replay-recommendations-group-by",
                    "columns",
                    "--swissprot-replay-recommendations-group-column",
                    "species",
                    "--swissprot-replay-recommendations-min-runs",
                    "2",
                    "--swissprot-replay-recommendations-min-input-rows",
                    "3",
                    "--swissprot-replay-recommendations-min-truth-supported-total",
                    "2",
                    "--swissprot-replay-recommendations-min-truth-supported-recall",
                    "0.95",
                    "--swissprot-replay-recommendations-min-truth-uncontained-dropped",
                    "1",
                    "--swissprot-replay-recommendations-min-truth-uncontained-drop-rate",
                    "0.5",
                    "--swissprot-replay-recommendations-next-replay-baseline-variant",
                    "baseline",
                    "--swissprot-replay-recommendations-next-replay-strict-delta-out",
                    str(outdir / "swissprot_replay.strict_delta.tsv"),
                    "--swissprot-replay-recommendations-require-recommendation",
                    "--dry-run",
                ],
                check=True,
            )

            commands = read_tsv(outdir / "panel_commands.tsv")
            compare_command = next(row for row in commands if row["stage"] == "compare")
            self.assertIn(
                "--mintx-swissprot-candidate-summary-calibration auto",
                compare_command["command"],
            )
            swissprot_commands = [
                row
                for row in commands
                if row["stage"] == "swissprot_replay_recommendations"
            ]
            self.assertEqual(len(swissprot_commands), 1)
            self.assertEqual(swissprot_commands[0]["status"], "dry_run")
            command = swissprot_commands[0]["command"]
            self.assertIn("summarize_swissprot_replay_recommendations.py", command)
            self.assertIn(
                f"--summary panel={outdir / 'panel_summary.tsv'}",
                command,
            )
            self.assertIn(
                f"--out {outdir / 'swissprot_replay.aggregate.tsv'}",
                command,
            )
            self.assertIn(
                f"--recommendation-out {outdir / 'swissprot_replay.rank1.tsv'}",
                command,
            )
            self.assertIn(
                f"--variant-plan-out {outdir / 'swissprot_replay.variant_plan.tsv'}",
                command,
            )
            self.assertIn(
                f"--next-replay-worklist-out {outdir / 'swissprot_next_replay.worklist.tsv'}",
                command,
            )
            self.assertIn("--next-replay-worklist-omit-panel-args", command)
            self.assertIn("--tool mintx", command)
            self.assertIn("--require-calibration-status ok", command)
            self.assertIn("--group-by columns", command)
            self.assertIn("--group-column species", command)
            self.assertIn("--min-runs 2", command)
            self.assertIn("--min-input-rows 3", command)
            self.assertIn("--min-truth-supported-total 2", command)
            self.assertIn("--min-truth-supported-recall 0.95", command)
            self.assertIn("--min-truth-uncontained-dropped 1", command)
            self.assertIn("--min-truth-uncontained-drop-rate 0.5", command)
            self.assertIn("--next-replay-baseline-variant baseline", command)
            self.assertIn(
                f"--next-replay-strict-delta-out {outdir / 'swissprot_replay.strict_delta.tsv'}",
                command,
            )
            self.assertIn("--require-recommendation", command)

    def test_swissprot_replay_worklist_omit_panel_args_requires_worklist(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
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
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "fresh:uniform:0",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--swissprot-replay-recommendations-out",
                    str(outdir / "swissprot_replay.aggregate.tsv"),
                    "--swissprot-replay-recommendations-next-replay-worklist-omit-panel-args",
                    "--dry-run",
                ],
                check=False,
                capture_output=True,
                text=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn(
                "--swissprot-replay-recommendations-next-replay-worklist-omit-panel-args",
                result.stderr,
            )

    def test_swissprot_replay_worklist_requires_handoff_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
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
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "fresh:uniform:0",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--swissprot-replay-recommendations-out",
                    str(outdir / "swissprot_replay.aggregate.tsv"),
                    "--swissprot-replay-recommendations-next-replay-worklist-out",
                    str(outdir / "swissprot_next_replay.worklist.tsv"),
                    "--dry-run",
                ],
                check=False,
                capture_output=True,
                text=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn(
                "--swissprot-replay-recommendations-recommendation-out",
                result.stderr,
            )

    def test_swissprot_next_replay_args_in_registers_compare_and_delta(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
                        "protein_coding",
                        "1",
                        "20",
                    ]
                )
                + "\n"
            )
            variant_plan = root / "swissprot_replay.variant_plan.tsv"
            variant_plan.write_text(
                "group\trecommended\tcompare_variant\tcompare_arg\trequired_report_sum\n"
                "species=arabidopsis\ttrue\tswissprot_replay_arabidopsis\t"
                "--mintx-swissprot-candidate-replay auto\t"
                "swissprot_candidate_replay_materialized_selected_records>=1\n"
            )
            rank1 = root / "swissprot_replay.rank1.tsv"
            strict_delta = root / "swissprot_replay.strict_delta.tsv"
            next_replay_args = shlex.join(
                [
                    "--compare-variant",
                    "default",
                    "",
                    "--compare-variant-plan",
                    str(variant_plan),
                    "--variant-delta-new",
                    "swissprot_replay_arabidopsis",
                    "--variant-delta-tool",
                    "mintx",
                    "--variant-delta-summary-filter-groups",
                    str(rank1),
                    "--variant-delta-summary-filter-group-compare-variant",
                    "swissprot_replay_arabidopsis",
                    "--variant-delta-out",
                    str(strict_delta),
                ]
            )
            rank1.write_text(
                "group\trecommended\tcompare_variant\trequired_report_sum\t"
                "replay_rank_profile\treplay_rank_priority\t"
                "next_replay_panel_args\n"
                "species=arabidopsis\ttrue\tswissprot_replay_default_arabidopsis\t"
                "swissprot_candidate_replay_materialized_selected_records>=1\t"
                "default\t2\t"
                "--compare-variant default ''\n"
                "species=arabidopsis\ttrue\tswissprot_replay_arabidopsis\t"
                "swissprot_candidate_replay_materialized_selected_records>=1\t"
                "full-chase-noisy\t0\t"
                f"{next_replay_args}\n"
            )
            outdir = root / "panel"
            strict_delta_override = outdir / "next.strict_delta.tsv"
            audit_out = outdir / "swissprot_next_replay.audit.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "fresh:uniform:0",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--swissprot-replay-recommendations-next-replay-args-in",
                    str(rank1),
                    "--swissprot-replay-recommendations-next-replay-rank-profile",
                    "full-chase-noisy",
                    "--swissprot-replay-recommendations-next-replay-max-rank-priority",
                    "0",
                    "--swissprot-replay-recommendations-next-replay-strict-delta-out",
                    str(strict_delta_override),
                    "--swissprot-replay-recommendations-next-replay-audit-out",
                    str(audit_out),
                    "--dry-run",
                ],
                check=True,
            )

            commands = read_tsv(outdir / "panel_commands.tsv")
            compare_rows = [row for row in commands if row["stage"] == "compare"]
            self.assertEqual(
                [row["compare_variant"] for row in compare_rows],
                ["default", "swissprot_replay_arabidopsis"],
            )
            self.assertEqual(
                [row["swissprot_next_replay_rank_profile"] for row in compare_rows],
                ["full-chase-noisy", "full-chase-noisy"],
            )
            self.assertEqual(
                [row["swissprot_next_replay_rank_priority"] for row in compare_rows],
                ["0", "0"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay auto",
                compare_rows[1]["command"],
            )
            variant_delta = next(row for row in commands if row["stage"] == "variant_delta")
            self.assertEqual(
                variant_delta["compare_variant"],
                "default->swissprot_replay_arabidopsis",
            )
            self.assertIn(f"--summary-filter-groups {rank1}", variant_delta["command"])
            self.assertIn(
                "--summary-filter-group-compare-variant swissprot_replay_arabidopsis",
                variant_delta["command"],
            )
            self.assertEqual(
                variant_delta["swissprot_next_replay_compare_variant"],
                "swissprot_replay_arabidopsis",
            )
            self.assertEqual(
                variant_delta["swissprot_next_replay_rank_profile"],
                "full-chase-noisy",
            )
            self.assertEqual(variant_delta["swissprot_next_replay_rank_priority"], "0")
            self.assertIn(
                "--require-new-report-sum "
                "'swissprot_candidate_replay_materialized_selected_records>=1'",
                variant_delta["command"],
            )
            self.assertIn(f"--out {strict_delta_override}", variant_delta["command"])
            audit = read_tsv(audit_out)[0]
            self.assertEqual(audit["source_path"], str(rank1))
            self.assertEqual(audit["source_line"], "3")
            self.assertEqual(audit["group"], "species=arabidopsis")
            self.assertEqual(audit["compare_variant"], "swissprot_replay_arabidopsis")
            self.assertEqual(
                audit["required_report_sum"],
                "swissprot_candidate_replay_materialized_selected_records>=1",
            )
            self.assertEqual(audit["replay_rank_profile"], "full-chase-noisy")
            self.assertEqual(audit["replay_rank_priority"], "0")
            self.assertEqual(audit["applied_variant_delta_base"], "default")
            self.assertEqual(
                audit["applied_variant_delta_new"],
                "swissprot_replay_arabidopsis",
            )
            self.assertEqual(
                audit["applied_variant_delta_out"],
                str(strict_delta_override),
            )
            self.assertEqual(audit["applied_compare_variant_plan_paths"], str(variant_plan))
            self.assertEqual(audit["applied_summary_filter_group_paths"], str(rank1))

    def test_swissprot_next_replay_worklist_in_expands_ranked_runner_args(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
                        "protein_coding",
                        "1",
                        "20",
                    ]
                )
                + "\n"
            )
            variant_plan = root / "swissprot_replay.variant_plan.tsv"
            variant_plan.write_text(
                "group\trecommended\tcompare_variant\tcompare_arg\trequired_report_sum\n"
                "species=arabidopsis\ttrue\tswissprot_replay_arabidopsis\t"
                "--mintx-swissprot-candidate-replay auto\t"
                "swissprot_candidate_replay_materialized_selected_records>=1\n"
            )
            rank1 = root / "swissprot_replay.rank1.tsv"
            strict_delta = root / "swissprot_replay.strict_delta.tsv"
            next_replay_args = shlex.join(
                [
                    "--compare-variant",
                    "default",
                    "",
                    "--compare-variant-plan",
                    str(variant_plan),
                    "--variant-delta-new",
                    "swissprot_replay_arabidopsis",
                    "--variant-delta-tool",
                    "mintx",
                    "--variant-delta-summary-filter-groups",
                    str(rank1),
                    "--variant-delta-summary-filter-group-compare-variant",
                    "swissprot_replay_arabidopsis",
                    "--variant-delta-out",
                    str(strict_delta),
                ]
            )
            rank1.write_text(
                "group\trecommended\tcompare_variant\trequired_report_sum\t"
                "replay_rank_profile\treplay_rank_priority\t"
                "next_replay_panel_args\n"
                "species=arabidopsis\ttrue\tswissprot_replay_arabidopsis\t"
                "swissprot_candidate_replay_materialized_selected_records>=1\t"
                "full-chase-noisy\t0\t"
                f"{next_replay_args}\n"
            )
            worklist = root / "swissprot_replay.next_replay.worklist.tsv"
            worklist_strict_delta = root / "worklist.next.strict_delta.tsv"
            worklist_audit = root / "worklist.next.audit.tsv"
            worklist.write_text(
                "group\trecommended\tcompare_variant\trequired_report_sum\t"
                "replay_rank_profile\treplay_rank_priority\t"
                "next_replay_args_in\tnext_replay_group_arg\t"
                "next_replay_rank_profile_arg\t"
                "next_replay_max_rank_priority_arg\t"
                "next_replay_strict_delta_out\tnext_replay_audit_out\n"
                "species=arabidopsis\ttrue\tswissprot_replay_arabidopsis\t"
                "swissprot_candidate_replay_materialized_selected_records>=1\t"
                "full-chase-noisy\t0\t"
                f"{rank1}\tspecies=arabidopsis\tfull-chase-noisy\t0\t"
                f"{worklist_strict_delta}\t{worklist_audit}\n"
            )
            outdir = root / "panel"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "fresh:uniform:0",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--swissprot-replay-recommendations-next-replay-worklist-in",
                    str(worklist),
                    "--swissprot-replay-recommendations-next-replay-group",
                    "species=arabidopsis",
                    "--dry-run",
                ],
                check=True,
            )

            commands = read_tsv(outdir / "panel_commands.tsv")
            variant_delta = next(row for row in commands if row["stage"] == "variant_delta")
            self.assertIn(f"--out {worklist_strict_delta}", variant_delta["command"])
            self.assertEqual(
                variant_delta["swissprot_next_replay_rank_profile"],
                "full-chase-noisy",
            )
            self.assertEqual(variant_delta["swissprot_next_replay_rank_priority"], "0")
            self.assertEqual(
                variant_delta["swissprot_next_replay_worklist_source_path"],
                str(worklist),
            )
            self.assertEqual(
                variant_delta["swissprot_next_replay_worklist_source_line"],
                "2",
            )
            self.assertEqual(
                variant_delta["swissprot_next_replay_worklist_rank_profile"],
                "full-chase-noisy",
            )
            audit = read_tsv(worklist_audit)[0]
            self.assertEqual(audit["source_path"], str(rank1))
            self.assertEqual(audit["source_line"], "2")
            self.assertEqual(audit["worklist_source_path"], str(worklist))
            self.assertEqual(audit["worklist_source_line"], "2")
            self.assertEqual(audit["worklist_replay_rank_profile"], "full-chase-noisy")
            self.assertEqual(audit["group"], "species=arabidopsis")
            self.assertEqual(audit["replay_rank_profile"], "full-chase-noisy")
            self.assertEqual(audit["replay_rank_priority"], "0")
            self.assertEqual(audit["applied_variant_delta_out"], str(worklist_strict_delta))

    def test_compare_variants_dry_run_write_labeled_compare_commands(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
                        "protein_coding",
                        "1",
                        "20",
                    ]
                )
                + "\n"
            )
            outdir = root / "panel"
            variant_plan = root / "variant_plan.tsv"
            variant_plan.write_text(
                "compare_variant\tcompare_arg\trecommended\n"
                "\t\tfalse\n"
                "guard_non-internal-variant\t"
                "--mintx-component-read-terminal-extend-require-max-shared-path-relation non-internal-variant\t"
                "true\n"
            )
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx_multimin",
                    "--compare-variant",
                    "high",
                    "--mintx-multimin-counts-preset high-recall",
                    "--compare-variant",
                    "low",
                    "--mintx-multimin-counts-preset low-resource",
                    "--compare-variant-plan",
                    str(variant_plan),
                    "--variant-summary-out",
                    str(outdir / "variant_summary.tsv"),
                    "--variant-summary-baseline",
                    "high",
                    "--variant-summary-uncontained-metric",
                    "eval_uncontained_novel_kmer_contigs",
                    "--variant-summary-max-quality-loss",
                    "0.01",
                    "--variant-summary-selection-metric",
                    "interval_covered_75_recall",
                    "--variant-summary-min-selection-delta",
                    "0.02",
                    "--variant-summary-require-report-sum",
                    "multimin_output_records>=1",
                    "--variant-delta-out",
                    str(outdir / "strict_delta.tsv"),
                    "--variant-delta-base",
                    "high",
                    "--variant-delta-new",
                    "low",
                    "--variant-delta-tool",
                    "mintx_multimin",
                    "--variant-delta-summary-filter",
                    "scenario=degraded",
                    "--variant-delta-require-new-report",
                    "multimin_counts_preset=low-resource",
                    "--variant-delta-require-new-report-sum",
                    "multimin_output_records>=1",
                    "--variant-delta-require-aggregate-eval-sum-delta",
                    "uncontained_contigs<=-1",
                    "--variant-delta-require-aggregate-summary-sum-delta",
                    "recall_failure_completion_extend_transcripts<=-1",
                    "--variant-delta-require-aggregate-summary-sum-delta",
                    "read_terminal_mate_union_summary_terminal_gap_improved>=1",
                    "--variant-delta-require-aggregate-summary-sum-delta",
                    "read_terminal_applied_summary_replacement_contains_truth>=1",
                    "--variant-delta-report-sum-groups-out",
                    str(outdir / "report_sum_groups.tsv"),
                    "--variant-delta-report-sum-group-by",
                    "species",
                    "--variant-delta-report-sum-require-passing-group",
                    "--variant-delta-filter-to-report-sum-passing-groups",
                    "--variant-delta-compare-groups-out",
                    str(outdir / "delta_groups.tsv"),
                    "--variant-delta-compare-group-by",
                    "species",
                    "--variant-delta-compare-group-require-passing-group",
                    "--variant-delta-filter-to-compare-passing-groups",
                    "--variant-delta-summary-filter-groups",
                    str(outdir / "post_prefix_graft.variant_plan.tsv"),
                    "--variant-delta-summary-filter-group-compare-variant",
                    "low",
                    "--variant-delta-require-summary-filter-group-candidate-delta-gates",
                    "--variant-delta-filter-to-partial-completion-plan-recommendations",
                    "--variant-delta-require-partial-completion-candidate-delta-gates",
                    "--variant-delta-filter-to-read-terminal-candidate-recommendations",
                    "--variant-delta-filter-to-boundary-join-candidate-sweep-recommendations",
                    "--variant-delta-filter-to-read-terminal-mate-union-recommendations",
                    "--variant-delta-filter-to-read-terminal-applied-replacement-signal-recommendations",
                    "--variant-delta-filter-to-read-terminal-guard-effects-recommendations",
                    "--variant-delta-filter-to-read-terminal-support-rejected-replay-recommendations",
                    "--partial-completion-plan-summary-out",
                    str(outdir / "partial_completion_plan_summary.tsv"),
                    "--partial-completion-plan-summary-per-run-out",
                    str(outdir / "partial_completion_plan_summary.per_run.tsv"),
                    "--partial-completion-plan-summary-recommendation-out",
                    str(outdir / "partial_completion_plan_summary.recommendations.tsv"),
                    "--partial-completion-plan-summary-next-branch-worklist-out",
                    str(outdir / "partial_completion_plan_summary.next_branch.worklist.tsv"),
                    "--partial-completion-plan-summary-next-branch-worklist-stage",
                    "read_terminal_candidate_recommendations",
                    "--partial-completion-plan-summary-next-branch-worklist-status",
                    "ready",
                    "--partial-completion-plan-summary-next-branch-worklist-max-replay-order",
                    "1",
                    "--partial-completion-plan-summary-recommendation-required-report-sum",
                    "next",
                    "--partial-completion-plan-summary-recommendation-required-eval-sum-delta",
                    "full_transcript_kmer_coverage_gap<=-0.03",
                    "--partial-completion-plan-summary-recommendation-min-full-recovery-coverage-gap-improvement",
                    "0.05",
                    "--partial-completion-plan-summary-recommendation-split-by-next-stage",
                    "--partial-completion-plan-summary-next-recommendation-stage",
                    "read_terminal_candidate_recommendations",
                    "--partial-completion-plan-summary-group-by",
                    "columns",
                    "--partial-completion-plan-summary-group-column",
                    "species",
                    "--partial-completion-plan-summary-family",
                    "extend",
                    "--partial-completion-plan-summary-bucket",
                    "terminal_extend",
                    "--partial-completion-plan-summary-min-runs",
                    "2",
                    "--partial-completion-plan-summary-min-input-rows",
                    "3",
                    "--partial-completion-plan-summary-next-branch-min-runs",
                    "2",
                    "--partial-completion-plan-summary-next-branch-min-input-rows",
                    "3",
                    "--partial-completion-plan-summary-min-transcripts",
                    "4",
                    "--partial-completion-plan-summary-min-high-coverage-partial-transcripts",
                    "3",
                    "--partial-completion-plan-summary-min-near-full-partial-transcripts",
                    "2",
                    "--partial-completion-plan-summary-min-full-kmer-transcripts",
                    "1",
                    "--partial-completion-plan-summary-fail-on-missing",
                    "--partial-completion-plan-summary-require-recommendation",
                    "--post-prefix-graft-variant-plan-out",
                    str(outdir / "post_prefix_graft.variant_plan.tsv"),
                    "--post-prefix-graft-base-compare-arg",
                    (
                        "--mintx-component-read-terminal-extend "
                        "--mintx-component-read-terminal-extend-direction both"
                    ),
                    "--post-prefix-graft-compare-variant",
                    "postprefix_safe",
                    "--post-prefix-graft-min-anchor-bases",
                    "90",
                    "--post-prefix-graft-min-added-bases",
                    "70",
                    "--post-prefix-graft-max-patches",
                    "5",
                    "--post-prefix-graft-min-replaced-sources",
                    "2",
                    "--post-prefix-graft-min-contained-records",
                    "4",
                    "--post-prefix-graft-required-report-sum",
                    "component_path_read_terminal_extended_paths>=1",
                    "--post-prefix-graft-required-eval-sum-delta",
                    "interval_covered_75_recall>=0",
                    "--post-prefix-graft-candidate-delta-gate",
                    "recall_failure_completion_extend_transcripts<=-1",
                    "--post-prefix-graft-required-summary-sum-delta",
                    "recall_failure_completion_extend_transcripts<=-1",
                    "--post-prefix-graft-variant-plan-filter-to-partial-completion-plan-recommendations",
                    "--post-prefix-graft-variant-plan-require-recommendation",
                    "--read-terminal-candidate-recommendations-out",
                    str(outdir / "readterm_candidate_recommendations.tsv"),
                    "--read-terminal-candidate-recommendations-per-run-out",
                    str(outdir / "readterm_candidate_recommendations.per_run.tsv"),
                    "--read-terminal-candidate-recommendations-recommendation-out",
                    str(outdir / "readterm_candidate_recommendations.rank1.tsv"),
                    "--read-terminal-candidate-recommendations-variant-plan-out",
                    str(outdir / "readterm_candidate_recommendations.variant_plan.tsv"),
                    "--read-terminal-candidate-recommendations-group-by",
                    "columns",
                    "--read-terminal-candidate-recommendations-group-column",
                    "species",
                    "--read-terminal-candidate-recommendations-min-runs",
                    "2",
                    "--read-terminal-candidate-recommendations-min-input-rows",
                    "3",
                    "--read-terminal-candidate-recommendations-min-truth-supported-total",
                    "2",
                    "--read-terminal-candidate-recommendations-min-truth-supported-recall",
                    "0.95",
                    "--read-terminal-candidate-recommendations-min-truth-uncontained-dropped",
                    "1",
                    "--read-terminal-candidate-recommendations-min-truth-uncontained-drop-rate",
                    "0.5",
                    "--read-terminal-candidate-recommendations-fail-on-missing",
                    "--read-terminal-candidate-recommendations-require-recommendation",
                    "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations",
                    "--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases",
                    "60",
                    "--read-terminal-support-rejected-replay-recommendations-out",
                    str(outdir / "readterm_support_rejected_replay.tsv"),
                    "--read-terminal-support-rejected-replay-recommendations-per-run-out",
                    str(outdir / "readterm_support_rejected_replay.per_run.tsv"),
                    "--read-terminal-support-rejected-replay-recommendations-recommendation-out",
                    str(outdir / "readterm_support_rejected_replay.rank1.tsv"),
                    "--read-terminal-support-rejected-replay-recommendations-variant-plan-out",
                    str(outdir / "readterm_support_rejected_replay.variant_plan.tsv"),
                    "--read-terminal-support-rejected-replay-recommendations-variant-plan-compare-arg-suffix=--mintx-component-read-terminal-support-rejected-replay-allow-shorter-sequence-added-bases",
                    "--read-terminal-support-rejected-replay-recommendations-group-by",
                    "columns",
                    "--read-terminal-support-rejected-replay-recommendations-group-column",
                    "species",
                    "--read-terminal-support-rejected-replay-recommendations-min-runs",
                    "2",
                    "--read-terminal-support-rejected-replay-recommendations-min-input-rows",
                    "3",
                    "--read-terminal-support-rejected-replay-recommendations-min-selected-rows",
                    "2",
                    "--read-terminal-support-rejected-replay-recommendations-min-selected-added-bases",
                    "60",
                    "--read-terminal-support-rejected-replay-recommendations-min-kmer-recall-delta",
                    "0.0001",
                    "--read-terminal-support-rejected-replay-recommendations-min-mean-transcript-coverage-delta",
                    "0.00001",
                    "--read-terminal-support-rejected-replay-recommendations-min-kmer-improved-transcripts",
                    "2",
                    "--read-terminal-support-rejected-replay-recommendations-min-terminal-gap-improved-transcripts",
                    "1",
                    "--read-terminal-support-rejected-replay-recommendations-min-target-terminal-gap-improved-transcripts",
                    "1",
                    "--read-terminal-support-rejected-replay-recommendations-max-target-terminal-gap-worsened-transcripts",
                    "0",
                    "--read-terminal-support-rejected-replay-recommendations-required-eval-sum-delta",
                    "interval_covered_75_recall>=0",
                    "--read-terminal-support-rejected-replay-recommendations-candidate-delta-gate",
                    "read_terminal_support_rejected_replay_delta_kmer_improved_transcripts>=1",
                    "--read-terminal-support-rejected-replay-recommendations-required-summary-sum-delta",
                    "read_terminal_support_rejected_replay_delta_interval_worsened_transcripts<=0",
                    "--read-terminal-support-rejected-replay-recommendations-fail-on-missing",
                    "--read-terminal-support-rejected-replay-recommendations-require-recommendation",
                    "--read-terminal-mate-union-recommendations-out",
                    str(outdir / "readterm_mate_union_recommendations.tsv"),
                    "--read-terminal-mate-union-recommendations-per-run-out",
                    str(outdir / "readterm_mate_union_recommendations.per_run.tsv"),
                    "--read-terminal-mate-union-recommendations-recommendation-out",
                    str(outdir / "readterm_mate_union_recommendations.rank1.tsv"),
                    "--read-terminal-mate-union-recommendations-variant-plan-out",
                    str(outdir / "readterm_mate_union_recommendations.variant_plan.tsv"),
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-select",
                    "all-union-candidates",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-base-assembly",
                    "primary-output",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-as-assembly",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-as-assembly-gate",
                    "eval-safe",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-input-assembly-records",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-input-assembly-records-min-overlap",
                    "125",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-appended-candidates",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-appended-candidates-min-overlap",
                    "31",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records-min-overlap",
                    "47",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-appended-candidates-with-component-path-records",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-drop-contained-output-records",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-min-candidate-contains-component-records",
                    "2",
                    "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-min-candidate-contains-extra-component-records",
                    "0",
                    "--read-terminal-mate-union-recommendations-group-by",
                    "columns",
                    "--read-terminal-mate-union-recommendations-group-column",
                    "species",
                    "--read-terminal-mate-union-recommendations-min-runs",
                    "2",
                    "--read-terminal-mate-union-recommendations-min-input-rows",
                    "3",
                    "--read-terminal-mate-union-recommendations-min-recommended-runs",
                    "2",
                    "--read-terminal-mate-union-recommendations-max-rejected-runs",
                    "0",
                    "--read-terminal-mate-union-recommendations-min-candidate-truth-evaluated",
                    "2",
                    "--read-terminal-mate-union-recommendations-min-candidate-truth-supported",
                    "1",
                    "--read-terminal-mate-union-recommendations-min-candidate-contains-truth",
                    "1",
                    "--read-terminal-mate-union-recommendations-min-candidate-contains-component-records",
                    "2",
                    "--read-terminal-mate-union-recommendations-min-candidate-contains-extra-component-records",
                    "1",
                    "--read-terminal-mate-union-recommendations-min-candidate-contains-extra-anchor-score",
                    "50",
                    "--read-terminal-mate-union-recommendations-min-extra-terminal-path-candidate-truth-supported",
                    "1",
                    "--read-terminal-mate-union-recommendations-min-extra-terminal-path-truth-class-improved",
                    "1",
                    "--read-terminal-mate-union-recommendations-min-extra-terminal-path-terminal-gap-improved",
                    "1",
                    "--read-terminal-mate-union-recommendations-min-extra-one-ended-path-candidate-truth-supported",
                    "1",
                    "--read-terminal-mate-union-recommendations-min-extra-one-ended-path-truth-class-improved",
                    "1",
                    "--read-terminal-mate-union-recommendations-min-extra-one-ended-path-terminal-gap-improved",
                    "1",
                    "--read-terminal-mate-union-recommendations-min-extra-one-ended-path-coverage-improved",
                    "1",
                    "--read-terminal-mate-union-recommendations-min-extra-one-ended-path-same-truth-hit",
                    "1",
                    "--read-terminal-mate-union-recommendations-min-truth-class-improved",
                    "1",
                    "--read-terminal-mate-union-recommendations-min-terminal-gap-improved",
                    "2",
                    "--read-terminal-mate-union-recommendations-min-coverage-delta-median",
                    "0.01",
                    "--read-terminal-mate-union-recommendations-max-truth-class-worsened",
                    "0",
                    "--read-terminal-mate-union-recommendations-max-terminal-gap-worsened",
                    "0",
                    "--read-terminal-mate-union-recommendations-max-candidate-truth-uncontained",
                    "0",
                    "--read-terminal-mate-union-recommendations-max-extra-terminal-path-candidate-truth-uncontained",
                    "0",
                    "--read-terminal-mate-union-recommendations-max-extra-terminal-path-truth-class-worsened",
                    "0",
                    "--read-terminal-mate-union-recommendations-max-extra-terminal-path-terminal-gap-worsened",
                    "0",
                    "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-candidate-truth-uncontained",
                    "0",
                    "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-truth-class-worsened",
                    "0",
                    "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-terminal-gap-worsened",
                    "0",
                    "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-coverage-worsened",
                    "0",
                    "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-changed-truth-hit",
                    "0",
                    "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-branch-risk-rows",
                    "0",
                    "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-branch-risk-divergence-units",
                    "6",
                    "--read-terminal-mate-union-recommendations-max-candidate-uncontained-novel",
                    "0",
                    "--read-terminal-mate-union-recommendations-fail-on-missing",
                    "--read-terminal-mate-union-recommendations-require-recommendation",
                    "--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations",
                    "--read-terminal-applied-replacement-signals-out",
                    str(outdir / "readterm_replacement_signals.tsv"),
                    "--read-terminal-applied-replacement-signals-per-run-out",
                    str(outdir / "readterm_replacement_signals.per_run.tsv"),
                    "--read-terminal-applied-replacement-signals-recommendation-out",
                    str(outdir / "readterm_replacement_signals.rank1.tsv"),
                    "--read-terminal-applied-replacement-signals-variant-plan-out",
                    str(outdir / "readterm_replacement_signals.variant_plan.tsv"),
                    "--read-terminal-applied-replacement-signals-group-by",
                    "columns",
                    "--read-terminal-applied-replacement-signals-group-column",
                    "species",
                    "--read-terminal-applied-replacement-signals-signal",
                    "low_relation_lt_0_75",
                    "--read-terminal-applied-replacement-signals-min-runs",
                    "2",
                    "--read-terminal-applied-replacement-signals-min-input-rows",
                    "3",
                    "--read-terminal-applied-replacement-signals-min-final-step-rows",
                    "3",
                    "--read-terminal-applied-replacement-signals-min-truth-evaluated",
                    "2",
                    "--read-terminal-applied-replacement-signals-min-truth-supported",
                    "1",
                    "--read-terminal-applied-replacement-signals-min-truth-contained",
                    "1",
                    "--read-terminal-applied-replacement-signals-min-contains-truth",
                    "1",
                    "--read-terminal-applied-replacement-signals-min-truth-supported-rate",
                    "0.5",
                    "--read-terminal-applied-replacement-signals-min-contains-truth-rate",
                    "0.01",
                    "--read-terminal-applied-replacement-signals-max-truth-uncontained",
                    "10",
                    "--read-terminal-applied-replacement-signals-max-truth-uncontained-rate",
                    "0.5",
                    "--read-terminal-applied-replacement-signals-max-truth-uncontained-novel",
                    "0",
                    "--read-terminal-applied-replacement-signals-fail-on-missing",
                    "--read-terminal-applied-replacement-signals-require-recommendation",
                    "--read-terminal-applied-replacement-signals-filter-to-partial-completion-plan-recommendations",
                    "--boundary-join-candidate-sweeps-out",
                    str(outdir / "boundary_join_candidate_sweeps.tsv"),
                    "--boundary-join-candidate-sweeps-per-run-out",
                    str(outdir / "boundary_join_candidate_sweeps.per_run.tsv"),
                    "--boundary-join-candidate-sweeps-recommendation-out",
                    str(outdir / "boundary_join_candidate_sweeps.rank1.tsv"),
                    "--boundary-join-candidate-sweeps-variant-plan-out",
                    str(outdir / "boundary_join_candidate_sweeps.variant_plan.tsv"),
                    "--boundary-join-candidate-sweeps-base-compare-arg",
                    (
                        "--mintx-component-boundary-join-max-patches 8 "
                        "--mintx-component-boundary-join-min-local-fit-abundance-fraction 0"
                    ),
                    "--boundary-join-candidate-sweeps-compare-variant-prefix",
                    "bjfitquick",
                    "--boundary-join-candidate-sweeps-group-by",
                    "columns",
                    "--boundary-join-candidate-sweeps-group-column",
                    "species",
                    "--boundary-join-candidate-sweeps-thresholds",
                    "0,0.1",
                    "--boundary-join-candidate-sweeps-min-positive-recall",
                    "0.95",
                    "--boundary-join-candidate-sweeps-min-truth-supported-recall",
                    "0.99",
                    "--boundary-join-candidate-sweeps-min-truth-contained-recall",
                    "0.99",
                    "--boundary-join-candidate-sweeps-min-records",
                    "20",
                    "--boundary-join-candidate-sweeps-min-runs",
                    "2",
                    "--boundary-join-candidate-sweeps-min-input-rows",
                    "3",
                    "--boundary-join-candidate-sweeps-min-truth-supported-records",
                    "1",
                    "--boundary-join-candidate-sweeps-min-truth-uncontained-records",
                    "1",
                    "--boundary-join-candidate-sweeps-min-consolidating-records",
                    "2",
                    "--boundary-join-candidate-sweeps-min-kept-consolidating-records",
                    "1",
                    "--boundary-join-candidate-sweeps-min-truth-supported-consolidating-records",
                    "1",
                    "--boundary-join-candidate-sweeps-recommend",
                    "--boundary-join-candidate-sweeps-fail-on-missing",
                    "--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations",
                    "--read-terminal-guard-effects-out",
                    str(outdir / "readterm_guard_effects.tsv"),
                    "--read-terminal-guard-effects-per-run-out",
                    str(outdir / "readterm_guard_effects.per_run.tsv"),
                    "--read-terminal-guard-effects-recommendation-out",
                    str(outdir / "readterm_guard_effects.recommendations.tsv"),
                    "--read-terminal-guard-effects-single-recommendation-out",
                    str(outdir / "readterm_guard_effects.single_recommendation.tsv"),
                    "--read-terminal-guard-effects-variant-plan-out",
                    str(outdir / "readterm_guard_effects.variant_plan.tsv"),
                    "--read-terminal-guard-effects-group-by",
                    "columns",
                    "--read-terminal-guard-effects-group-column",
                    "species",
                    "--read-terminal-guard-effects-guard",
                    "non-internal-variant",
                    "--read-terminal-guard-effects-recommend",
                    "--read-terminal-guard-effects-require-recommendation",
                    "--read-terminal-guard-effects-require-single-recommendation",
                    "--read-terminal-guard-effects-filter-to-partial-completion-plan-recommendations",
                    "--read-terminal-guard-effects-min-input-rows",
                    "3",
                    "--read-terminal-guard-effects-min-contains-truth-retention",
                    "0.99",
                    "--read-terminal-guard-effects-min-truth-uncontained-reject-rows",
                    "1",
                    "--read-terminal-guard-effects-min-truth-uncontained-reject-fraction",
                    "0.5",
                    "--dry-run",
                ],
                check=True,
            )

            manifest = read_tsv(outdir / "panel_manifest.tsv")
            self.assertEqual(
                [row["compare_variant"] for row in manifest],
                ["high", "low", "guard_non-internal-variant"],
            )
            self.assertTrue(manifest[0]["compare_dir"].endswith("/high"))
            self.assertTrue(manifest[1]["compare_dir"].endswith("/low"))
            self.assertTrue(
                manifest[2]["compare_dir"].endswith("/guard_non-internal-variant")
            )

            commands = read_tsv(outdir / "panel_commands.tsv")
            compare_commands = [row for row in commands if row["stage"] == "compare"]
            self.assertEqual(
                [row["compare_variant"] for row in compare_commands],
                ["high", "low", "guard_non-internal-variant"],
            )
            self.assertIn("--mintx-multimin-counts-preset high-recall", compare_commands[0]["command"])
            self.assertIn("--mintx-multimin-counts-preset low-resource", compare_commands[1]["command"])
            self.assertIn(
                "--mintx-component-read-terminal-extend-require-max-shared-path-relation non-internal-variant",
                compare_commands[2]["command"],
            )
            for row in compare_commands:
                self.assertIn("--recall-failure-summary auto", row["command"])
                self.assertIn("--recall-failure-opportunity-out auto", row["command"])
                self.assertIn(
                    "--recall-failure-opportunity-plan-out auto",
                    row["command"],
                )
                self.assertIn(
                    "--mintx-component-boundary-join-candidate-sweep auto",
                    row["command"],
                )
                self.assertIn(
                    "--mintx-component-boundary-join-candidate-sweep-thresholds 0,0.1",
                    row["command"],
                )
                self.assertIn(
                    "--mintx-component-read-terminal-candidate-summary auto",
                    row["command"],
                )
                self.assertIn(
                    "--mintx-component-read-terminal-applied-summary auto",
                    row["command"],
                )
                self.assertIn(
                    "--mintx-component-read-terminal-mate-union-summary auto",
                    row["command"],
                )
                self.assertIn(
                    "--mintx-component-read-terminal-support-rejected-replay auto",
                    row["command"],
                )
                self.assertIn(
                    "--mintx-component-read-terminal-support-rejected-replay-status "
                    "support_rejected,novelty_rejected",
                    row["command"],
                )
                self.assertIn(
                    "--mintx-component-read-terminal-support-rejected-replay-novelty-status "
                    "local_pass,source_rejected",
                    row["command"],
                )
                self.assertIn(
                    "--mintx-component-read-terminal-support-rejected-replay-side prefix,suffix",
                    row["command"],
                )
                self.assertIn(
                    "--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases 60",
                    row["command"],
                )

            variant_summary_commands = [
                row for row in commands if row["stage"] == "variant_summary"
            ]
            self.assertEqual(len(variant_summary_commands), 1)
            self.assertEqual(variant_summary_commands[0]["status"], "dry_run")
            self.assertEqual(variant_summary_commands[0]["compare_variant"], "high")
            self.assertIn("summarize_compare_variants.py", variant_summary_commands[0]["command"])
            self.assertIn("--baseline-variant high", variant_summary_commands[0]["command"])
            self.assertIn(
                "--uncontained-metric eval_uncontained_novel_kmer_contigs",
                variant_summary_commands[0]["command"],
            )
            self.assertIn("--max-quality-loss 0.01", variant_summary_commands[0]["command"])
            self.assertIn(
                "--selection-metric interval_covered_75_recall",
                variant_summary_commands[0]["command"],
            )
            self.assertIn(
                "--min-selection-delta 0.02",
                variant_summary_commands[0]["command"],
            )
            self.assertIn(
                "--require-report-sum 'multimin_output_records>=1'",
                variant_summary_commands[0]["command"],
            )

            report_sum_commands = [
                row for row in commands if row["stage"] == "variant_report_sum_groups"
            ]
            self.assertEqual(len(report_sum_commands), 1)
            self.assertEqual(report_sum_commands[0]["status"], "dry_run")
            self.assertEqual(report_sum_commands[0]["compare_variant"], "low")
            self.assertIn(
                "summarize_mintx_report_sum_groups.py",
                report_sum_commands[0]["command"],
            )
            self.assertIn("--filter tool=mintx_multimin", report_sum_commands[0]["command"])
            self.assertIn("--filter compare_variant=low", report_sum_commands[0]["command"])
            self.assertIn("--filter status=ok", report_sum_commands[0]["command"])
            self.assertIn("--filter scenario=degraded", report_sum_commands[0]["command"])
            self.assertIn("--group-by species", report_sum_commands[0]["command"])
            self.assertIn(
                "--require-sum 'multimin_output_records>=1'",
                report_sum_commands[0]["command"],
            )
            self.assertIn("--require-passing-group", report_sum_commands[0]["command"])
            self.assertIn("--passing-only", report_sum_commands[0]["command"])

            delta_group_commands = [
                row for row in commands if row["stage"] == "variant_delta_compare_groups"
            ]
            self.assertEqual(len(delta_group_commands), 1)
            self.assertEqual(delta_group_commands[0]["status"], "dry_run")
            self.assertEqual(delta_group_commands[0]["compare_variant"], "high->low")
            self.assertIn(
                "summarize_compare_variant_delta_groups.py",
                delta_group_commands[0]["command"],
            )
            self.assertIn("--baseline-variant high", delta_group_commands[0]["command"])
            self.assertIn("--candidate-variant low", delta_group_commands[0]["command"])
            self.assertIn("--filter tool=mintx_multimin", delta_group_commands[0]["command"])
            self.assertIn("--filter status=ok", delta_group_commands[0]["command"])
            self.assertIn("--filter scenario=degraded", delta_group_commands[0]["command"])
            self.assertIn("--group-by species", delta_group_commands[0]["command"])
            self.assertIn("--pair-key panel_id", delta_group_commands[0]["command"])
            self.assertIn("--pair-key scenario", delta_group_commands[0]["command"])
            self.assertIn("--pair-key seed", delta_group_commands[0]["command"])
            self.assertIn("--pair-key tool", delta_group_commands[0]["command"])
            self.assertIn("--pair-key replicate", delta_group_commands[0]["command"])
            self.assertIn(
                "--require-report-sum 'multimin_output_records>=1'",
                delta_group_commands[0]["command"],
            )
            self.assertIn(
                "--require-eval-sum-delta 'uncontained_contigs<=-1'",
                delta_group_commands[0]["command"],
            )
            self.assertIn(
                "--require-summary-sum-delta "
                "'recall_failure_completion_extend_transcripts<=-1'",
                delta_group_commands[0]["command"],
            )
            self.assertIn(
                "--require-summary-sum-delta "
                "'read_terminal_mate_union_summary_terminal_gap_improved>=1'",
                delta_group_commands[0]["command"],
            )
            self.assertIn(
                "--require-summary-sum-delta "
                "'read_terminal_applied_summary_replacement_contains_truth>=1'",
                delta_group_commands[0]["command"],
            )
            self.assertIn("--require-passing-group", delta_group_commands[0]["command"])
            self.assertIn("--passing-only", delta_group_commands[0]["command"])

            delta_commands = [row for row in commands if row["stage"] == "variant_delta"]
            self.assertEqual(len(delta_commands), 1)
            self.assertEqual(delta_commands[0]["status"], "dry_run")
            self.assertEqual(delta_commands[0]["compare_variant"], "high->low")
            self.assertIn("summarize_mintx_run_deltas.py", delta_commands[0]["command"])
            self.assertIn("--summary-filter tool=mintx_multimin", delta_commands[0]["command"])
            self.assertIn("--summary-filter scenario=degraded", delta_commands[0]["command"])
            self.assertIn("--base-summary-filter compare_variant=high", delta_commands[0]["command"])
            self.assertIn("--new-summary-filter compare_variant=low", delta_commands[0]["command"])
            self.assertIn("--summary-key panel_id", delta_commands[0]["command"])
            self.assertIn(
                "--require-new-report multimin_counts_preset=low-resource",
                delta_commands[0]["command"],
            )
            self.assertIn(
                "--require-new-report-sum 'multimin_output_records>=1'",
                delta_commands[0]["command"],
            )
            self.assertIn(
                "--require-aggregate-eval-sum-delta 'uncontained_contigs<=-1'",
                delta_commands[0]["command"],
            )
            self.assertIn(
                "--require-aggregate-summary-sum-delta "
                "'recall_failure_completion_extend_transcripts<=-1'",
                delta_commands[0]["command"],
            )
            self.assertIn(
                "--require-aggregate-summary-sum-delta "
                "'read_terminal_mate_union_summary_terminal_gap_improved>=1'",
                delta_commands[0]["command"],
            )
            self.assertIn(
                "--require-aggregate-summary-sum-delta "
                "'read_terminal_applied_summary_replacement_contains_truth>=1'",
                delta_commands[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups {outdir / 'report_sum_groups.tsv'}",
                delta_commands[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups {outdir / 'delta_groups.tsv'}",
                delta_commands[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups {outdir / 'post_prefix_graft.variant_plan.tsv'}",
                delta_commands[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups "
                f"{outdir / 'partial_completion_plan_summary.recommendations.tsv'}",
                delta_commands[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage read_terminal_candidate_recommendations",
                delta_commands[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-compare-variant low",
                delta_commands[0]["command"],
            )
            self.assertIn(
                "--require-summary-filter-group-candidate-delta-gates",
                delta_commands[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups "
                f"{outdir / 'readterm_candidate_recommendations.rank1.tsv'}",
                delta_commands[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups "
                f"{outdir / 'boundary_join_candidate_sweeps.rank1.tsv'}",
                delta_commands[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups "
                f"{outdir / 'readterm_mate_union_recommendations.rank1.tsv'}",
                delta_commands[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups "
                f"{outdir / 'readterm_replacement_signals.rank1.tsv'}",
                delta_commands[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups "
                f"{outdir / 'readterm_guard_effects.recommendations.tsv'}",
                delta_commands[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups "
                f"{outdir / 'readterm_support_rejected_replay.rank1.tsv'}",
                delta_commands[0]["command"],
            )

            plan_summary_commands = [
                row for row in commands if row["stage"] == "partial_completion_plan_summary"
            ]
            self.assertEqual(len(plan_summary_commands), 1)
            self.assertEqual(plan_summary_commands[0]["status"], "dry_run")
            self.assertLess(
                commands.index(plan_summary_commands[0]),
                commands.index(delta_commands[0]),
            )
            self.assertIn(
                "summarize_partial_completion_plans.py",
                plan_summary_commands[0]["command"],
            )
            self.assertIn("panel_summary.tsv", plan_summary_commands[0]["command"])
            self.assertIn(
                f"--out {outdir / 'partial_completion_plan_summary.tsv'}",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                f"--per-run-out {outdir / 'partial_completion_plan_summary.per_run.tsv'}",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                f"--recommendation-out {outdir / 'partial_completion_plan_summary.recommendations.tsv'}",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                f"--next-branch-worklist-out "
                f"{outdir / 'partial_completion_plan_summary.next_branch.worklist.tsv'}",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--next-branch-worklist-stage read_terminal_candidate_recommendations",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--next-branch-worklist-status ready",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--next-branch-worklist-max-replay-order 1",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--recommendation-required-report-sum next",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--recommendation-required-eval-sum-delta "
                "'full_transcript_kmer_coverage_gap<=-0.03'",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--recommendation-min-full-recovery-coverage-gap-improvement 0.05",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--recommendation-split-by-next-stage",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--boundary-join-candidate-sweeps-base-compare-arg",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--mintx-component-boundary-join-max-patches 8 "
                "--mintx-component-boundary-join-min-local-fit-abundance-fraction 0",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--post-prefix-graft-base-compare-arg",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-direction both",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--post-prefix-graft-compare-variant postprefix_safe",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--post-prefix-graft-min-anchor-bases 90",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--post-prefix-graft-min-added-bases 70",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--post-prefix-graft-max-patches 5",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--post-prefix-graft-min-replaced-sources 2",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--post-prefix-graft-min-contained-records 4",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--post-prefix-graft-required-report-sum "
                "'component_path_read_terminal_extended_paths>=1'",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--post-prefix-graft-required-eval-sum-delta "
                "'interval_covered_75_recall>=0'",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--post-prefix-graft-candidate-delta-gate "
                "'recall_failure_completion_extend_transcripts<=-1'",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--post-prefix-graft-required-summary-sum-delta "
                "'recall_failure_completion_extend_transcripts<=-1'",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--next-recommendation-stage read_terminal_candidate_recommendations",
                plan_summary_commands[0]["command"],
            )
            self.assertIn("--tool mintx", plan_summary_commands[0]["command"])
            self.assertIn("--group-by columns", plan_summary_commands[0]["command"])
            self.assertIn("--group-column species", plan_summary_commands[0]["command"])
            self.assertIn("--completion-family extend", plan_summary_commands[0]["command"])
            self.assertIn("--completion-bucket terminal_extend", plan_summary_commands[0]["command"])
            self.assertIn("--min-runs 2", plan_summary_commands[0]["command"])
            self.assertIn("--min-input-rows 3", plan_summary_commands[0]["command"])
            self.assertIn(
                "--next-branch-min-runs 2",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--next-branch-min-input-rows 3",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--next-branch-read-terminal-candidate-relation-guard "
                "terminal-extension-or-overlap",
                plan_summary_commands[0]["command"],
            )
            self.assertIn("--min-transcripts 4", plan_summary_commands[0]["command"])
            self.assertIn(
                "--min-high-coverage-partial-transcripts 3",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--min-near-full-partial-transcripts 2",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--min-full-kmer-transcripts 1",
                plan_summary_commands[0]["command"],
            )
            self.assertIn("--fail-on-missing", plan_summary_commands[0]["command"])
            self.assertIn("--require-recommendation", plan_summary_commands[0]["command"])

            post_prefix_plan_commands = [
                row for row in commands if row["stage"] == "post_prefix_graft_variant_plan"
            ]
            self.assertEqual(len(post_prefix_plan_commands), 1)
            self.assertEqual(post_prefix_plan_commands[0]["status"], "dry_run")
            self.assertLess(
                commands.index(plan_summary_commands[0]),
                commands.index(post_prefix_plan_commands[0]),
            )
            self.assertLess(
                commands.index(post_prefix_plan_commands[0]),
                commands.index(delta_commands[0]),
            )
            self.assertIn(
                "write_post_prefix_graft_variant_plan.py",
                post_prefix_plan_commands[0]["command"],
            )
            self.assertIn(
                f"--out {outdir / 'post_prefix_graft.variant_plan.tsv'}",
                post_prefix_plan_commands[0]["command"],
            )
            self.assertIn(
                "--base-compare-arg=--mintx-component-read-terminal-extend",
                post_prefix_plan_commands[0]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-direction both",
                post_prefix_plan_commands[0]["command"],
            )
            self.assertIn(
                f"--recommendation-in {outdir / 'partial_completion_plan_summary.recommendations.tsv'}",
                post_prefix_plan_commands[0]["command"],
            )
            self.assertIn(
                "--recommendation-next-stage read_terminal_candidate_recommendations",
                post_prefix_plan_commands[0]["command"],
            )
            self.assertIn("--require-recommendation", post_prefix_plan_commands[0]["command"])
            self.assertIn("--compare-variant postprefix_safe", post_prefix_plan_commands[0]["command"])
            self.assertIn("--min-anchor-bases 90", post_prefix_plan_commands[0]["command"])
            self.assertIn("--min-added-bases 70", post_prefix_plan_commands[0]["command"])
            self.assertIn("--max-patches 5", post_prefix_plan_commands[0]["command"])
            self.assertIn("--min-replaced-sources 2", post_prefix_plan_commands[0]["command"])
            self.assertIn("--min-contained-records 4", post_prefix_plan_commands[0]["command"])
            self.assertIn(
                "--required-report-sum "
                "'component_path_read_terminal_extended_paths>=1'",
                post_prefix_plan_commands[0]["command"],
            )
            self.assertIn(
                "--required-eval-sum-delta 'interval_covered_75_recall>=0'",
                post_prefix_plan_commands[0]["command"],
            )
            self.assertIn(
                "--candidate-delta-gate "
                "'recall_failure_completion_extend_transcripts<=-1'",
                post_prefix_plan_commands[0]["command"],
            )
            self.assertIn(
                "--required-summary-sum-delta "
                "'recall_failure_completion_extend_transcripts<=-1'",
                post_prefix_plan_commands[0]["command"],
            )

            candidate_recommendation_commands = [
                row
                for row in commands
                if row["stage"] == "read_terminal_candidate_recommendations"
            ]
            self.assertEqual(len(candidate_recommendation_commands), 1)
            self.assertEqual(candidate_recommendation_commands[0]["status"], "dry_run")
            self.assertLess(
                commands.index(candidate_recommendation_commands[0]),
                commands.index(delta_commands[0]),
            )
            self.assertIn(
                "summarize_read_terminal_candidate_recommendations.py",
                candidate_recommendation_commands[0]["command"],
            )
            self.assertIn("panel_summary.tsv", candidate_recommendation_commands[0]["command"])
            self.assertIn(
                f"--out {outdir / 'readterm_candidate_recommendations.tsv'}",
                candidate_recommendation_commands[0]["command"],
            )
            self.assertIn(
                f"--per-run-out {outdir / 'readterm_candidate_recommendations.per_run.tsv'}",
                candidate_recommendation_commands[0]["command"],
            )
            self.assertIn(
                f"--recommendation-out {outdir / 'readterm_candidate_recommendations.rank1.tsv'}",
                candidate_recommendation_commands[0]["command"],
            )
            self.assertIn(
                f"--variant-plan-out {outdir / 'readterm_candidate_recommendations.variant_plan.tsv'}",
                candidate_recommendation_commands[0]["command"],
            )
            self.assertIn("--tool mintx", candidate_recommendation_commands[0]["command"])
            self.assertIn("--group-by columns", candidate_recommendation_commands[0]["command"])
            self.assertIn("--group-column species", candidate_recommendation_commands[0]["command"])
            self.assertIn("--min-runs 2", candidate_recommendation_commands[0]["command"])
            self.assertIn("--min-input-rows 3", candidate_recommendation_commands[0]["command"])
            self.assertIn(
                "--min-truth-supported-total 2",
                candidate_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-truth-supported-recall 0.95",
                candidate_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-truth-uncontained-dropped 1",
                candidate_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-truth-uncontained-drop-rate 0.5",
                candidate_recommendation_commands[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups {outdir / 'partial_completion_plan_summary.recommendations.tsv'}",
                candidate_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage read_terminal_candidate_recommendations",
                candidate_recommendation_commands[0]["command"],
            )
            self.assertIn("--fail-on-missing", candidate_recommendation_commands[0]["command"])
            self.assertIn("--require-recommendation", candidate_recommendation_commands[0]["command"])

            support_rejected_replay_commands = [
                row
                for row in commands
                if row["stage"]
                == "read_terminal_support_rejected_replay_recommendations"
            ]
            self.assertEqual(len(support_rejected_replay_commands), 1)
            self.assertEqual(support_rejected_replay_commands[0]["status"], "dry_run")
            self.assertLess(
                commands.index(support_rejected_replay_commands[0]),
                commands.index(delta_commands[0]),
            )
            support_rejected_command = support_rejected_replay_commands[0]["command"]
            self.assertIn(
                "summarize_support_rejected_replay_panel.py",
                support_rejected_command,
            )
            self.assertIn("panel_summary.tsv", support_rejected_command)
            self.assertIn(
                f"--out {outdir / 'readterm_support_rejected_replay.tsv'}",
                support_rejected_command,
            )
            self.assertIn(
                f"--per-run-out {outdir / 'readterm_support_rejected_replay.per_run.tsv'}",
                support_rejected_command,
            )
            self.assertIn(
                f"--recommendation-out {outdir / 'readterm_support_rejected_replay.rank1.tsv'}",
                support_rejected_command,
            )
            self.assertIn(
                f"--variant-plan-out {outdir / 'readterm_support_rejected_replay.variant_plan.tsv'}",
                support_rejected_command,
            )
            self.assertIn(
                "--variant-plan-compare-arg-suffix="
                "--mintx-component-read-terminal-support-rejected-replay-allow-shorter-sequence-added-bases",
                support_rejected_command,
            )
            self.assertIn("--tool mintx", support_rejected_command)
            self.assertIn("--group-by columns", support_rejected_command)
            self.assertIn("--group-column species", support_rejected_command)
            self.assertIn("--min-runs 2", support_rejected_command)
            self.assertIn("--min-input-rows 3", support_rejected_command)
            self.assertIn("--min-selected-rows 2", support_rejected_command)
            self.assertIn("--min-selected-added-bases 60", support_rejected_command)
            self.assertIn("--min-kmer-recall-delta 0.0001", support_rejected_command)
            self.assertIn(
                "--min-mean-transcript-coverage-delta 1e-05",
                support_rejected_command,
            )
            self.assertIn("--min-kmer-improved-transcripts 2", support_rejected_command)
            self.assertIn(
                "--min-terminal-gap-improved-transcripts 1",
                support_rejected_command,
            )
            self.assertIn(
                "--min-target-terminal-gap-improved-transcripts 1",
                support_rejected_command,
            )
            self.assertIn(
                "--max-target-terminal-gap-worsened-transcripts 0",
                support_rejected_command,
            )
            self.assertIn(
                "--required-eval-sum-delta 'interval_covered_75_recall>=0'",
                support_rejected_command,
            )
            self.assertIn(
                "--candidate-delta-gate "
                "'read_terminal_support_rejected_replay_delta_kmer_improved_transcripts>=1'",
                support_rejected_command,
            )
            self.assertIn(
                "--required-summary-sum-delta "
                "'read_terminal_support_rejected_replay_delta_interval_worsened_transcripts<=0'",
                support_rejected_command,
            )
            self.assertIn("--fail-on-missing", support_rejected_command)
            self.assertIn("--require-recommendation", support_rejected_command)

            mate_union_recommendation_commands = [
                row
                for row in commands
                if row["stage"] == "read_terminal_mate_union_recommendations"
            ]
            self.assertEqual(len(mate_union_recommendation_commands), 1)
            self.assertEqual(mate_union_recommendation_commands[0]["status"], "dry_run")
            self.assertLess(
                commands.index(mate_union_recommendation_commands[0]),
                commands.index(delta_commands[0]),
            )
            self.assertIn(
                "summarize_read_terminal_mate_union_recommendations.py",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "panel_summary.tsv",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                f"--out {outdir / 'readterm_mate_union_recommendations.tsv'}",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                f"--per-run-out {outdir / 'readterm_mate_union_recommendations.per_run.tsv'}",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                f"--recommendation-out {outdir / 'readterm_mate_union_recommendations.rank1.tsv'}",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                f"--variant-plan-out {outdir / 'readterm_mate_union_recommendations.variant_plan.tsv'}",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn("--variant-plan-rescue-replay", mate_union_recommendation_commands[0]["command"])
            self.assertIn(
                "--variant-plan-rescue-replay-select all-union-candidates",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-base-assembly primary-output",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-as-assembly",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-as-assembly-gate eval-safe",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-stitch-input-assembly-records",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-stitch-input-assembly-records-min-overlap 125",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-stitch-appended-candidates",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-stitch-appended-candidates-min-overlap 31",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records-min-overlap 47",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-stitch-appended-candidates-with-component-path-records",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-drop-contained-output-records",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-min-candidate-contains-component-records 2",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--variant-plan-rescue-replay-min-candidate-contains-extra-component-records 0",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn("--tool mintx", mate_union_recommendation_commands[0]["command"])
            self.assertIn("--group-by columns", mate_union_recommendation_commands[0]["command"])
            self.assertIn("--group-column species", mate_union_recommendation_commands[0]["command"])
            self.assertIn(
                f"--summary-filter-groups {outdir / 'partial_completion_plan_summary.recommendations.tsv'}",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage read_terminal_mate_union_recommendations",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn("--min-runs 2", mate_union_recommendation_commands[0]["command"])
            self.assertIn(
                "--min-input-rows 3",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-recommended-runs 2",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn("--max-rejected-runs 0", mate_union_recommendation_commands[0]["command"])
            self.assertIn(
                "--min-candidate-truth-evaluated 2",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-candidate-truth-supported 1",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-candidate-contains-truth 1",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-candidate-contains-component-records 2",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-candidate-contains-extra-component-records 1",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-candidate-contains-extra-anchor-score 50",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-extra-terminal-path-candidate-truth-supported 1",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-extra-terminal-path-truth-class-improved 1",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-extra-terminal-path-terminal-gap-improved 1",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-extra-one-ended-path-coverage-improved 1",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-extra-one-ended-path-same-truth-hit 1",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-truth-class-improved 1",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-terminal-gap-improved 2",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--min-coverage-delta-median 0.01",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--max-truth-class-worsened 0",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--max-terminal-gap-worsened 0",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--max-candidate-truth-uncontained 0",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--max-extra-terminal-path-candidate-truth-uncontained 0",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--max-extra-terminal-path-truth-class-worsened 0",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--max-extra-terminal-path-terminal-gap-worsened 0",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--max-extra-one-ended-path-coverage-worsened 0",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--max-extra-one-ended-path-changed-truth-hit 0",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--max-extra-one-ended-path-branch-risk-rows 0",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--max-extra-one-ended-path-branch-risk-divergence-units 6",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn(
                "--max-candidate-uncontained-novel 0",
                mate_union_recommendation_commands[0]["command"],
            )
            self.assertIn("--fail-on-missing", mate_union_recommendation_commands[0]["command"])
            self.assertIn(
                "--require-recommendation",
                mate_union_recommendation_commands[0]["command"],
            )

            replacement_signal_commands = [
                row
                for row in commands
                if row["stage"] == "read_terminal_applied_replacement_signals"
            ]
            self.assertEqual(len(replacement_signal_commands), 1)
            self.assertEqual(replacement_signal_commands[0]["status"], "dry_run")
            self.assertLess(
                commands.index(replacement_signal_commands[0]),
                commands.index(delta_commands[0]),
            )
            self.assertIn(
                "summarize_read_terminal_applied_replacement_signals.py",
                replacement_signal_commands[0]["command"],
            )
            self.assertIn("panel_summary.tsv", replacement_signal_commands[0]["command"])
            self.assertIn(
                f"--out {outdir / 'readterm_replacement_signals.tsv'}",
                replacement_signal_commands[0]["command"],
            )
            self.assertIn(
                f"--per-run-out {outdir / 'readterm_replacement_signals.per_run.tsv'}",
                replacement_signal_commands[0]["command"],
            )
            self.assertIn(
                f"--recommendation-out {outdir / 'readterm_replacement_signals.rank1.tsv'}",
                replacement_signal_commands[0]["command"],
            )
            self.assertIn(
                f"--variant-plan-out {outdir / 'readterm_replacement_signals.variant_plan.tsv'}",
                replacement_signal_commands[0]["command"],
            )
            self.assertIn("--tool mintx", replacement_signal_commands[0]["command"])
            self.assertIn("--group-by columns", replacement_signal_commands[0]["command"])
            self.assertIn("--group-column species", replacement_signal_commands[0]["command"])
            self.assertIn(
                f"--summary-filter-groups {outdir / 'partial_completion_plan_summary.recommendations.tsv'}",
                replacement_signal_commands[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage read_terminal_candidate_recommendations",
                replacement_signal_commands[0]["command"],
            )
            self.assertIn("--signal low_relation_lt_0_75", replacement_signal_commands[0]["command"])
            self.assertIn("--min-runs 2", replacement_signal_commands[0]["command"])
            self.assertIn("--min-input-rows 3", replacement_signal_commands[0]["command"])
            self.assertIn("--min-final-step-rows 3", replacement_signal_commands[0]["command"])
            self.assertIn("--min-truth-evaluated 2", replacement_signal_commands[0]["command"])
            self.assertIn("--min-truth-supported 1", replacement_signal_commands[0]["command"])
            self.assertIn("--min-truth-contained 1", replacement_signal_commands[0]["command"])
            self.assertIn("--min-contains-truth 1", replacement_signal_commands[0]["command"])
            self.assertIn("--min-truth-supported-rate 0.5", replacement_signal_commands[0]["command"])
            self.assertIn("--min-contains-truth-rate 0.01", replacement_signal_commands[0]["command"])
            self.assertIn("--max-truth-uncontained 10", replacement_signal_commands[0]["command"])
            self.assertIn("--max-truth-uncontained-rate 0.5", replacement_signal_commands[0]["command"])
            self.assertIn("--max-truth-uncontained-novel 0", replacement_signal_commands[0]["command"])
            self.assertIn("--fail-on-missing", replacement_signal_commands[0]["command"])
            self.assertIn("--require-recommendation", replacement_signal_commands[0]["command"])

            boundary_join_commands = [
                row for row in commands if row["stage"] == "boundary_join_candidate_sweeps"
            ]
            self.assertEqual(len(boundary_join_commands), 1)
            self.assertEqual(boundary_join_commands[0]["status"], "dry_run")
            self.assertLess(
                commands.index(boundary_join_commands[0]),
                commands.index(delta_commands[0]),
            )
            self.assertIn(
                "aggregate_boundary_join_candidate_sweeps.py",
                boundary_join_commands[0]["command"],
            )
            self.assertIn("panel_summary.tsv", boundary_join_commands[0]["command"])
            self.assertIn(
                f"--out {outdir / 'boundary_join_candidate_sweeps.tsv'}",
                boundary_join_commands[0]["command"],
            )
            self.assertIn(
                f"--per-run-out {outdir / 'boundary_join_candidate_sweeps.per_run.tsv'}",
                boundary_join_commands[0]["command"],
            )
            self.assertIn(
                f"--recommendation-out {outdir / 'boundary_join_candidate_sweeps.rank1.tsv'}",
                boundary_join_commands[0]["command"],
            )
            self.assertIn(
                f"--variant-plan-out {outdir / 'boundary_join_candidate_sweeps.variant_plan.tsv'}",
                boundary_join_commands[0]["command"],
            )
            self.assertIn("--base-compare-arg", boundary_join_commands[0]["command"])
            self.assertIn(
                "--mintx-component-boundary-join-max-patches 8",
                boundary_join_commands[0]["command"],
            )
            self.assertIn(
                "--mintx-component-boundary-join-min-local-fit-abundance-fraction 0",
                boundary_join_commands[0]["command"],
            )
            self.assertIn("--compare-variant-prefix bjfitquick", boundary_join_commands[0]["command"])
            self.assertIn("--group-by columns", boundary_join_commands[0]["command"])
            self.assertIn("--group-column species", boundary_join_commands[0]["command"])
            self.assertIn(
                f"--summary-filter-groups {outdir / 'partial_completion_plan_summary.recommendations.tsv'}",
                boundary_join_commands[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage boundary_join_candidate_sweeps",
                boundary_join_commands[0]["command"],
            )
            self.assertIn("--thresholds 0,0.1", boundary_join_commands[0]["command"])
            self.assertIn("--min-positive-recall 0.95", boundary_join_commands[0]["command"])
            self.assertIn(
                "--min-truth-supported-recall 0.99",
                boundary_join_commands[0]["command"],
            )
            self.assertIn(
                "--min-truth-contained-recall 0.99",
                boundary_join_commands[0]["command"],
            )
            self.assertIn("--min-records 20", boundary_join_commands[0]["command"])
            self.assertIn("--min-runs 2", boundary_join_commands[0]["command"])
            self.assertIn("--min-input-rows 3", boundary_join_commands[0]["command"])
            self.assertIn(
                "--min-truth-supported-records 1",
                boundary_join_commands[0]["command"],
            )
            self.assertIn(
                "--min-truth-uncontained-records 1",
                boundary_join_commands[0]["command"],
            )
            self.assertIn(
                "--min-consolidating-records 2",
                boundary_join_commands[0]["command"],
            )
            self.assertIn(
                "--min-kept-consolidating-records 1",
                boundary_join_commands[0]["command"],
            )
            self.assertIn(
                "--min-truth-supported-consolidating-records 1",
                boundary_join_commands[0]["command"],
            )
            self.assertIn("--recommend", boundary_join_commands[0]["command"])
            self.assertIn("--fail-on-missing", boundary_join_commands[0]["command"])
            self.assertIn("--require-recommendation", boundary_join_commands[0]["command"])

            guard_effect_commands = [
                row for row in commands if row["stage"] == "read_terminal_guard_effects"
            ]
            self.assertEqual(len(guard_effect_commands), 1)
            self.assertEqual(guard_effect_commands[0]["status"], "dry_run")
            self.assertLess(
                commands.index(guard_effect_commands[0]),
                commands.index(delta_commands[0]),
            )
            self.assertIn(
                "summarize_read_terminal_guard_effects.py",
                guard_effect_commands[0]["command"],
            )
            self.assertIn("panel_summary.tsv", guard_effect_commands[0]["command"])
            self.assertIn(
                f"--out {outdir / 'readterm_guard_effects.tsv'}",
                guard_effect_commands[0]["command"],
            )
            self.assertIn(
                f"--recommendation-out {outdir / 'readterm_guard_effects.recommendations.tsv'}",
                guard_effect_commands[0]["command"],
            )
            self.assertIn(
                f"--single-recommendation-out {outdir / 'readterm_guard_effects.single_recommendation.tsv'}",
                guard_effect_commands[0]["command"],
            )
            self.assertIn(
                f"--variant-plan-out {outdir / 'readterm_guard_effects.variant_plan.tsv'}",
                guard_effect_commands[0]["command"],
            )
            self.assertIn("--group-by columns", guard_effect_commands[0]["command"])
            self.assertIn("--group-column species", guard_effect_commands[0]["command"])
            self.assertIn(
                f"--summary-filter-groups {outdir / 'partial_completion_plan_summary.recommendations.tsv'}",
                guard_effect_commands[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage read_terminal_candidate_recommendations",
                guard_effect_commands[0]["command"],
            )
            self.assertIn("--guard non-internal-variant", guard_effect_commands[0]["command"])
            self.assertIn("--recommend", guard_effect_commands[0]["command"])
            self.assertIn("--require-recommendation", guard_effect_commands[0]["command"])
            self.assertIn("--require-single-recommendation", guard_effect_commands[0]["command"])
            self.assertIn("--min-input-rows 3.0", guard_effect_commands[0]["command"])
            self.assertIn(
                "--min-contains-truth-retention 0.99",
                guard_effect_commands[0]["command"],
            )
            self.assertIn(
                "--min-truth-uncontained-reject-rows 1.0",
                guard_effect_commands[0]["command"],
            )
            self.assertIn(
                "--min-truth-uncontained-reject-fraction 0.5",
                guard_effect_commands[0]["command"],
            )

    def test_compare_variant_plan_required_report_sum_feeds_delta_gates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
                        "protein_coding",
                        "1",
                        "20",
                    ]
                )
                + "\n"
            )
            missing_plan = root / "missing_variant_plan.tsv"
            missing = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(root / "missing_plan_panel"),
                    "--scenario",
                    "fresh:uniform:0",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--compare-variant",
                    "default",
                    "",
                    "--compare-variant-plan",
                    str(missing_plan),
                    "--variant-delta-out",
                    str(root / "missing_plan_strict_delta.tsv"),
                    "--dry-run",
                ],
                text=True,
                capture_output=True,
            )
            self.assertNotEqual(missing.returncode, 0)
            self.assertIn(
                "--compare-variant-plan does not exist",
                missing.stderr,
            )

            variant_plan = root / "variant_plan.tsv"
            variant_plan.write_text(
                "compare_variant\tcompare_arg\trequired_report_sum\t"
                "required_eval_sum_delta\tcandidate_delta_gate\n"
                "bj rescue\t"
                "--mintx-component-boundary-join-max-patches 8\t"
                "component_path_boundary_join_nonconsolidating_rescued_paths>=1;"
                "component_path_boundary_join_patch_paths>=1;"
                "read_terminal_mate_union_summary_terminal_gap_improved>=1;"
                "read_terminal_applied_summary_replacement_final_step_rows>=1\t"
                "uncontained_contigs<=0\t"
                "recall_failure_completion_extend_transcripts<=-1\n"
            )
            outdir = root / "panel"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "fresh:uniform:0",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--compare-variant",
                    "default",
                    "",
                    "--compare-variant-plan",
                    str(variant_plan),
                    "--variant-summary-out",
                    str(outdir / "variant_summary.tsv"),
                    "--variant-delta-out",
                    str(outdir / "strict_delta.tsv"),
                    "--variant-delta-new",
                    "bj rescue",
                    "--variant-delta-tool",
                    "mintx",
                    "--variant-delta-report-sum-groups-out",
                    str(outdir / "report_sum_groups.tsv"),
                    "--variant-delta-compare-groups-out",
                    str(outdir / "delta_groups.tsv"),
                    "--dry-run",
                ],
                check=True,
            )

            commands = read_tsv(outdir / "panel_commands.tsv")
            baseline_compare_commands = [
                row
                for row in commands
                if row["stage"] == "compare" and row["compare_variant"] == "default"
            ]
            self.assertEqual(len(baseline_compare_commands), 1)
            compare_command = next(
                row
                for row in commands
                if row["stage"] == "compare" and row["compare_variant"] == "bj-rescue"
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary auto",
                compare_command["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-applied-summary auto",
                compare_command["command"],
            )
            self.assertIn("--recall-failure-summary auto", compare_command["command"])
            self.assertIn("--recall-failure-opportunity-out auto", compare_command["command"])
            self.assertIn(
                "--recall-failure-opportunity-plan-out auto",
                compare_command["command"],
            )
            report_sum_command = next(
                row for row in commands if row["stage"] == "variant_report_sum_groups"
            )
            delta_group_command = next(
                row for row in commands if row["stage"] == "variant_delta_compare_groups"
            )
            variant_summary_command = next(
                row for row in commands if row["stage"] == "variant_summary"
            )
            delta_command = next(row for row in commands if row["stage"] == "variant_delta")
            self.assertIn(
                "--new-summary-filter compare_variant=bj-rescue",
                delta_command["command"],
            )
            self.assertIn(
                "--candidate-variant bj-rescue",
                delta_group_command["command"],
            )
            for requirement in [
                "component_path_boundary_join_nonconsolidating_rescued_paths>=1",
                "component_path_boundary_join_patch_paths>=1",
                "read_terminal_mate_union_summary_terminal_gap_improved>=1",
                "read_terminal_applied_summary_replacement_final_step_rows>=1",
            ]:
                self.assertIn(f"--require-sum '{requirement}'", report_sum_command["command"])
                self.assertIn(
                    f"--variant-require-report-sum 'bj-rescue:{requirement}'",
                    variant_summary_command["command"],
                )
                self.assertIn(
                    f"--require-new-report-sum '{requirement}'",
                    delta_command["command"],
                )
            self.assertIn(
                "--require-eval-sum-delta 'uncontained_contigs<=0'",
                delta_group_command["command"],
            )
            self.assertIn(
                "--require-summary-sum-delta "
                "'recall_failure_completion_extend_transcripts<=-1'",
                delta_group_command["command"],
            )
            self.assertIn(
                "--require-aggregate-eval-sum-delta 'uncontained_contigs<=0'",
                delta_command["command"],
            )
            self.assertIn(
                "--require-aggregate-summary-sum-delta "
                "'recall_failure_completion_extend_transcripts<=-1'",
                delta_command["command"],
            )

    def test_variant_delta_new_infers_from_summary_filter_group_variant(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
                        "protein_coding",
                        "1",
                        "20",
                    ]
                )
                + "\n"
            )
            variant_plan = root / "variant_plan.tsv"
            variant_plan.write_text(
                "compare_variant\tcompare_arg\trequired_report_sum\t"
                "candidate_delta_gate\n"
                "extend rescue\t"
                "--mintx-component-read-terminal-extend\t"
                "component_path_read_terminal_extended_paths>=1\t"
                "recall_failure_completion_extend_transcripts<=-1\n"
                "mate rescue\t"
                "--mintx-component-read-terminal-mate-union-enable\t"
                "read_terminal_mate_union_summary_terminal_gap_improved>=1\t"
                "recall_failure_completion_stitch_transcripts<=-1\n"
            )
            recommendations = root / "candidate.rank1.tsv"
            recommendations.write_text(
                "group\trecommended\trecommendation_status\tcompare_variant\t"
                "next_recommendation_stage\trequired_report_sum\n"
                "all\ttrue\trecommended\textend rescue\t"
                "read_terminal_candidate_recommendations\t"
                "component_path_read_terminal_extended_paths>=1\n"
            )
            outdir = root / "panel"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "fresh:uniform:0",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--compare-variant",
                    "default",
                    "",
                    "--compare-variant-plan",
                    str(variant_plan),
                    "--read-terminal-candidate-recommendations-recommendation-out",
                    str(recommendations),
                    "--variant-delta-filter-to-read-terminal-candidate-recommendations",
                    "--variant-delta-out",
                    str(outdir / "strict_delta.tsv"),
                    "--dry-run",
                ],
                check=True,
            )

            commands = read_tsv(outdir / "panel_commands.tsv")
            delta_command = next(row for row in commands if row["stage"] == "variant_delta")
            self.assertIn(
                "--new-summary-filter compare_variant=extend-rescue",
                delta_command["command"],
            )
            self.assertIn(
                "--summary-filter-group-compare-variant extend-rescue",
                delta_command["command"],
            )
            self.assertIn(
                "--require-new-report-sum "
                "'component_path_read_terminal_extended_paths>=1'",
                delta_command["command"],
            )
            self.assertNotIn(
                "read_terminal_mate_union_summary_terminal_gap_improved",
                delta_command["command"],
            )

    def test_variant_delta_direct_summary_filter_plan_auto_scopes_variant(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
                        "protein_coding",
                        "1",
                        "20",
                    ]
                )
                + "\n"
            )
            variant_plan = root / "variant_plan.tsv"
            variant_plan.write_text(
                "group\trecommended\tcompare_variant\tcompare_arg\t"
                "required_report_sum\tcandidate_delta_gate\n"
                "all\ttrue\textend rescue\t"
                "--mintx-component-read-terminal-extend\t"
                "component_path_read_terminal_extended_paths>=1\t"
                "recall_failure_completion_extend_transcripts<=-1\n"
                "all\ttrue\tmate rescue\t"
                "--mintx-component-read-terminal-mate-union-enable\t"
                "read_terminal_mate_union_summary_terminal_gap_improved>=1\t"
                "recall_failure_completion_stitch_transcripts<=-1\n"
            )
            outdir = root / "panel"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "fresh:uniform:0",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--compare-variant",
                    "default",
                    "",
                    "--compare-variant-plan",
                    str(variant_plan),
                    "--variant-delta-summary-filter-groups",
                    str(variant_plan),
                    "--variant-delta-out",
                    str(outdir / "strict_delta.tsv"),
                    "--variant-delta-new",
                    "extend rescue",
                    "--dry-run",
                ],
                check=True,
            )

            commands = read_tsv(outdir / "panel_commands.tsv")
            delta_command = next(row for row in commands if row["stage"] == "variant_delta")
            self.assertIn(
                f"--summary-filter-groups {variant_plan}",
                delta_command["command"],
            )
            self.assertIn(
                "--summary-filter-group-compare-variant extend-rescue",
                delta_command["command"],
            )
            self.assertIn(
                "--require-new-report-sum "
                "'component_path_read_terminal_extended_paths>=1'",
                delta_command["command"],
            )
            self.assertIn(
                "--require-aggregate-summary-sum-delta "
                "'recall_failure_completion_extend_transcripts<=-1'",
                delta_command["command"],
            )
            self.assertNotIn(
                "read_terminal_mate_union_summary_terminal_gap_improved",
                delta_command["command"],
            )
            self.assertNotIn(
                "recall_failure_completion_stitch_transcripts",
                delta_command["command"],
            )

    def test_boundary_recommendation_filter_reuses_existing_rank1_without_base_compare_arg(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
                        "protein_coding",
                        "1",
                        "20",
                    ]
                )
                + "\n"
            )
            variant_plan = root / "boundary.variant_plan.tsv"
            variant_plan.write_text(
                "compare_variant\tcompare_arg\trequired_report_sum\t"
                "candidate_delta_gate\n"
                "boundary rescue\t"
                "--mintx-component-boundary-join-max-patches 8 "
                "--mintx-component-boundary-join-min-local-fit-abundance-fraction 0.2\t"
                "component_path_boundary_join_patch_paths>=1\t"
                "recall_failure_completion_stitch_bridge_transcripts<=-1\n"
            )
            recommendations = root / "boundary.rank1.tsv"
            recommendations.write_text(
                "group\trecommended\trecommendation_status\tcompare_variant\t"
                "next_recommendation_stage\trequired_report_sum\n"
                "all\ttrue\trecommended\tboundary rescue\t"
                "boundary_join_candidate_sweeps\t"
                "component_path_boundary_join_patch_paths>=1\n"
            )
            outdir = root / "panel"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "fresh:uniform:0",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--compare-variant",
                    "default",
                    "",
                    "--compare-variant-plan",
                    str(variant_plan),
                    "--boundary-join-candidate-sweeps-recommendation-out",
                    str(recommendations),
                    "--boundary-join-candidate-sweeps-group-by",
                    "all",
                    "--variant-delta-filter-to-boundary-join-candidate-sweep-recommendations",
                    "--variant-delta-out",
                    str(outdir / "strict_delta.tsv"),
                    "--dry-run",
                ],
                check=True,
            )

            commands = read_tsv(outdir / "panel_commands.tsv")
            delta_command = next(row for row in commands if row["stage"] == "variant_delta")
            self.assertIn(
                "--new-summary-filter compare_variant=boundary-rescue",
                delta_command["command"],
            )
            self.assertIn(
                f"--summary-filter-groups {recommendations}",
                delta_command["command"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage boundary_join_candidate_sweeps",
                delta_command["command"],
            )
            self.assertIn(
                "--summary-filter-group-compare-variant boundary-rescue",
                delta_command["command"],
            )
            self.assertIn(
                "--require-new-report-sum "
                "'component_path_boundary_join_patch_paths>=1'",
                delta_command["command"],
            )

    def test_partial_completion_plan_summary_auto_enables_recall_sidecars(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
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
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--partial-completion-plan-summary-out",
                    str(outdir / "partial_completion_plan_summary.tsv"),
                    "--partial-completion-plan-summary-recommendation-out",
                    str(outdir / "partial_completion_plan_summary.recommendations.tsv"),
                    "--partial-completion-plan-summary-recommendation-required-report-sum",
                    "next",
                    "--partial-completion-plan-summary-family",
                    "extend_then_stitch",
                    "--dry-run",
                ],
                check=True,
            )

            commands = read_tsv(outdir / "panel_commands.tsv")
            compare_commands = [row for row in commands if row["stage"] == "compare"]
            self.assertEqual(len(compare_commands), 1)
            self.assertIn("--recall-failure-summary auto", compare_commands[0]["command"])
            self.assertIn(
                "--recall-failure-opportunity-out auto",
                compare_commands[0]["command"],
            )
            self.assertIn(
                "--recall-failure-opportunity-plan-out auto",
                compare_commands[0]["command"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-mate-union-summary auto",
                compare_commands[0]["command"],
            )
            plan_summary_commands = [
                row for row in commands if row["stage"] == "partial_completion_plan_summary"
            ]
            self.assertEqual(len(plan_summary_commands), 1)
            self.assertEqual(plan_summary_commands[0]["status"], "dry_run")
            self.assertIn(
                "--recommendation-required-report-sum next",
                plan_summary_commands[0]["command"],
            )
            self.assertIn(
                "--completion-family extend_then_stitch",
                plan_summary_commands[0]["command"],
            )

            bucket_outdir = root / "panel_bucket"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(bucket_outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--partial-completion-plan-summary-out",
                    str(bucket_outdir / "partial_completion_plan_summary.tsv"),
                    "--partial-completion-plan-summary-recommendation-out",
                    str(bucket_outdir / "partial_completion_plan_summary.recommendations.tsv"),
                    "--partial-completion-plan-summary-recommendation-required-report-sum",
                    "next",
                    "--partial-completion-plan-summary-bucket",
                    "terminal_extend",
                    "--dry-run",
                ],
                check=True,
            )
            bucket_commands = read_tsv(bucket_outdir / "panel_commands.tsv")
            bucket_compare = [row for row in bucket_commands if row["stage"] == "compare"]
            self.assertEqual(len(bucket_compare), 1)
            self.assertNotIn(
                "--mintx-component-read-terminal-mate-union-summary auto",
                bucket_compare[0]["command"],
            )

            stage_outdir = root / "panel_stage"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(stage_outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--partial-completion-plan-summary-out",
                    str(stage_outdir / "partial_completion_plan_summary.tsv"),
                    "--partial-completion-plan-summary-recommendation-out",
                    str(
                        stage_outdir
                        / "partial_completion_plan_summary.recommendations.tsv"
                    ),
                    "--partial-completion-plan-summary-recommendation-required-report-sum",
                    "next",
                    "--partial-completion-plan-summary-next-recommendation-stage",
                    "read_terminal_candidate_recommendations",
                    "--dry-run",
                ],
                check=True,
            )
            stage_commands = read_tsv(stage_outdir / "panel_commands.tsv")
            stage_compare = [row for row in stage_commands if row["stage"] == "compare"]
            self.assertEqual(len(stage_compare), 1)
            self.assertNotIn(
                "--mintx-component-read-terminal-mate-union-summary auto",
                stage_compare[0]["command"],
            )
            stage_plan_summary = [
                row
                for row in stage_commands
                if row["stage"] == "partial_completion_plan_summary"
            ]
            self.assertEqual(len(stage_plan_summary), 1)
            self.assertIn(
                "--next-recommendation-stage read_terminal_candidate_recommendations",
                stage_plan_summary[0]["command"],
            )

            existing_recommendations = root / "existing_partial_recommendations.tsv"
            existing_recommendations.write_text(
                "group\trecommended\tnext_recommendation_stage\n"
                "all\ttrue\tread_terminal_candidate_recommendations\n"
            )
            reuse_outdir = root / "panel_reuse_partial_recommendations"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(reuse_outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--partial-completion-plan-summary-recommendation-in",
                    str(existing_recommendations),
                    "--read-terminal-candidate-recommendations-out",
                    str(reuse_outdir / "read_terminal_candidate_recommendations.tsv"),
                    "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations",
                    "--dry-run",
                ],
                check=True,
            )
            reuse_commands = read_tsv(reuse_outdir / "panel_commands.tsv")
            self.assertFalse(
                [
                    row
                    for row in reuse_commands
                    if row["stage"] == "partial_completion_plan_summary"
                ]
            )
            read_terminal_reuse = [
                row
                for row in reuse_commands
                if row["stage"] == "read_terminal_candidate_recommendations"
            ]
            self.assertEqual(len(read_terminal_reuse), 1)
            self.assertIn(
                f"--summary-filter-groups {existing_recommendations}",
                read_terminal_reuse[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage read_terminal_candidate_recommendations",
                read_terminal_reuse[0]["command"],
            )

            terminal_extend_calibration_outdir = (
                root / "panel_terminal_extend_calibration_reuse"
            )
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(terminal_extend_calibration_outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--partial-completion-plan-summary-recommendation-in",
                    str(existing_recommendations),
                    "--variant-delta-out",
                    str(terminal_extend_calibration_outdir / "strict_delta.tsv"),
                    "--variant-delta-base",
                    "base",
                    "--variant-delta-new",
                    "candidate",
                    "--read-terminal-extend-calibration-out-prefix",
                    str(terminal_extend_calibration_outdir / "terminal_extend"),
                    "--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations",
                    "--variant-delta-filter-to-read-terminal-extend-calibration-recommendations",
                    "--dry-run",
                ],
                check=True,
            )
            terminal_extend_calibration_commands = read_tsv(
                terminal_extend_calibration_outdir / "panel_commands.tsv"
            )
            relation_guard_arg = (
                "--mintx-component-read-terminal-candidate-summary-recommendation-"
                "require-max-shared-path-relation terminal-extension-or-overlap"
            )
            terminal_extend_compare_commands = [
                row
                for row in terminal_extend_calibration_commands
                if row["stage"] == "compare"
            ]
            self.assertTrue(terminal_extend_compare_commands)
            self.assertTrue(
                any(
                    relation_guard_arg in row["command"]
                    for row in terminal_extend_compare_commands
                )
            )
            self.assertFalse(
                [
                    row
                    for row in terminal_extend_calibration_commands
                    if row["stage"] == "partial_completion_plan_summary"
                ]
            )
            for stage in [
                "read_terminal_candidate_recommendations",
                "read_terminal_applied_replacement_signals",
                "read_terminal_guard_effects",
            ]:
                stage_commands = [
                    row
                    for row in terminal_extend_calibration_commands
                    if row["stage"] == stage
                ]
                self.assertEqual(len(stage_commands), 1)
                self.assertIn(
                    f"--summary-filter-groups {existing_recommendations}",
                    stage_commands[0]["command"],
                )
                self.assertIn(
                    "--summary-filter-group-next-stage "
                    "read_terminal_candidate_recommendations",
                    stage_commands[0]["command"],
                )
            terminal_extend_prefix = (
                terminal_extend_calibration_outdir / "terminal_extend"
            )
            terminal_extend_candidate = next(
                row
                for row in terminal_extend_calibration_commands
                if row["stage"] == "read_terminal_candidate_recommendations"
            )
            self.assertIn(
                f"--out {terminal_extend_prefix}.candidate.tsv",
                terminal_extend_candidate["command"],
            )
            self.assertIn(
                f"--recommendation-out {terminal_extend_prefix}.candidate.rank1.tsv",
                terminal_extend_candidate["command"],
            )
            self.assertIn(
                f"--variant-plan-out {terminal_extend_prefix}.candidate.variant_plan.tsv",
                terminal_extend_candidate["command"],
            )
            terminal_extend_replacement = next(
                row
                for row in terminal_extend_calibration_commands
                if row["stage"] == "read_terminal_applied_replacement_signals"
            )
            self.assertIn(
                f"--out {terminal_extend_prefix}.replacement.tsv",
                terminal_extend_replacement["command"],
            )
            self.assertIn(
                f"--recommendation-out {terminal_extend_prefix}.replacement.rank1.tsv",
                terminal_extend_replacement["command"],
            )
            self.assertIn(
                f"--variant-plan-out {terminal_extend_prefix}.replacement.variant_plan.tsv",
                terminal_extend_replacement["command"],
            )
            terminal_extend_guard = next(
                row
                for row in terminal_extend_calibration_commands
                if row["stage"] == "read_terminal_guard_effects"
            )
            self.assertIn(
                f"--out {terminal_extend_prefix}.guard.tsv",
                terminal_extend_guard["command"],
            )
            self.assertIn(
                f"--recommendation-out {terminal_extend_prefix}.guard.recommendations.tsv",
                terminal_extend_guard["command"],
            )
            self.assertIn(
                f"--variant-plan-out {terminal_extend_prefix}.guard.variant_plan.tsv",
                terminal_extend_guard["command"],
            )
            terminal_extend_delta = [
                row
                for row in terminal_extend_calibration_commands
                if row["stage"] == "variant_delta"
            ]
            self.assertEqual(len(terminal_extend_delta), 1)
            self.assertIn(
                f"--summary-filter-groups {terminal_extend_prefix}.candidate.rank1.tsv",
                terminal_extend_delta[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups {terminal_extend_prefix}.replacement.rank1.tsv",
                terminal_extend_delta[0]["command"],
            )
            self.assertIn(
                f"--summary-filter-groups {terminal_extend_prefix}.guard.recommendations.tsv",
                terminal_extend_delta[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage read_terminal_candidate_recommendations",
                terminal_extend_delta[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-compare-variant candidate",
                terminal_extend_delta[0]["command"],
            )
            for command in [
                terminal_extend_candidate["command"],
                terminal_extend_replacement["command"],
                terminal_extend_guard["command"],
            ]:
                self.assertIn("--require-recommendation", command)

            terminal_extend_calibration_any_outdir = (
                root / "panel_terminal_extend_calibration_any"
            )
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(terminal_extend_calibration_any_outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--partial-completion-plan-summary-recommendation-in",
                    str(existing_recommendations),
                    "--read-terminal-extend-calibration-out-prefix",
                    str(terminal_extend_calibration_any_outdir / "terminal_extend"),
                    "--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations",
                    "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation",
                    "any",
                    "--dry-run",
                ],
                check=True,
            )
            terminal_extend_calibration_any_commands = read_tsv(
                terminal_extend_calibration_any_outdir / "panel_commands.tsv"
            )
            self.assertFalse(
                [
                    row
                    for row in terminal_extend_calibration_any_commands
                    if row["stage"] == "compare"
                    and relation_guard_arg in row["command"]
                ]
            )

            branch_delta_outdir = root / "panel_branch_candidate_delta"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(branch_delta_outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--variant-delta-out",
                    str(branch_delta_outdir / "strict_delta.tsv"),
                    "--variant-delta-base",
                    "base",
                    "--variant-delta-new",
                    "candidate",
                    "--read-terminal-candidate-recommendations-out",
                    str(branch_delta_outdir / "read_terminal_candidate_recommendations.tsv"),
                    "--read-terminal-candidate-recommendations-recommendation-out",
                    str(branch_delta_outdir / "read_terminal_candidate_recommendations.rank1.tsv"),
                    "--variant-delta-filter-to-read-terminal-candidate-recommendations",
                    "--dry-run",
                ],
                check=True,
            )
            branch_delta_commands = read_tsv(branch_delta_outdir / "panel_commands.tsv")
            branch_delta = [
                row for row in branch_delta_commands if row["stage"] == "variant_delta"
            ]
            self.assertEqual(len(branch_delta), 1)
            self.assertIn(
                f"--summary-filter-groups "
                f"{branch_delta_outdir / 'read_terminal_candidate_recommendations.rank1.tsv'}",
                branch_delta[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage read_terminal_candidate_recommendations",
                branch_delta[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-compare-variant candidate",
                branch_delta[0]["command"],
            )

            existing_branch_recommendations = root / "existing_branch_rank1.tsv"
            existing_branch_recommendations.write_text(
                "group\trecommended\tnext_recommendation_stage\n"
                "all\ttrue\tread_terminal_candidate_recommendations\n"
            )
            branch_reuse_outdir = root / "panel_reuse_branch_candidate_delta"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(branch_reuse_outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--variant-delta-out",
                    str(branch_reuse_outdir / "strict_delta.tsv"),
                    "--variant-delta-base",
                    "base",
                    "--variant-delta-new",
                    "candidate",
                    "--read-terminal-candidate-recommendations-recommendation-out",
                    str(existing_branch_recommendations),
                    "--variant-delta-filter-to-read-terminal-candidate-recommendations",
                    "--dry-run",
                ],
                check=True,
            )
            branch_reuse_commands = read_tsv(branch_reuse_outdir / "panel_commands.tsv")
            self.assertFalse(
                [
                    row
                    for row in branch_reuse_commands
                    if row["stage"] == "read_terminal_candidate_recommendations"
                ]
            )
            branch_reuse_delta = [
                row for row in branch_reuse_commands if row["stage"] == "variant_delta"
            ]
            self.assertEqual(len(branch_reuse_delta), 1)
            self.assertIn(
                f"--summary-filter-groups {existing_branch_recommendations}",
                branch_reuse_delta[0]["command"],
            )

            existing_support_replay_recommendations = (
                root / "existing_support_rejected_replay_rank1.tsv"
            )
            existing_support_replay_recommendations.write_text(
                "group\trecommended\tnext_recommendation_stage\n"
                "all\ttrue\tread_terminal_support_rejected_replay_recommendations\n"
            )
            support_replay_reuse_outdir = (
                root / "panel_reuse_support_rejected_replay_delta"
            )
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(support_replay_reuse_outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--variant-delta-out",
                    str(support_replay_reuse_outdir / "strict_delta.tsv"),
                    "--variant-delta-base",
                    "base",
                    "--variant-delta-new",
                    "candidate",
                    "--read-terminal-support-rejected-replay-recommendations-recommendation-out",
                    str(existing_support_replay_recommendations),
                    "--variant-delta-filter-to-read-terminal-support-rejected-replay-recommendations",
                    "--variant-delta-summary-filter-group-next-stage",
                    "read_terminal_support_rejected_replay_recommendations",
                    "--dry-run",
                ],
                check=True,
            )
            support_replay_reuse_commands = read_tsv(
                support_replay_reuse_outdir / "panel_commands.tsv"
            )
            self.assertFalse(
                [
                    row
                    for row in support_replay_reuse_commands
                    if row["stage"]
                    == "read_terminal_support_rejected_replay_recommendations"
                ]
            )
            support_replay_reuse_delta = [
                row
                for row in support_replay_reuse_commands
                if row["stage"] == "variant_delta"
            ]
            self.assertEqual(len(support_replay_reuse_delta), 1)
            self.assertIn(
                f"--summary-filter-groups {existing_support_replay_recommendations}",
                support_replay_reuse_delta[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage "
                "read_terminal_support_rejected_replay_recommendations",
                support_replay_reuse_delta[0]["command"],
            )

            stage_metadata_recommendations = root / "stage_metadata_partial.tsv"
            stage_metadata_recommendations.write_text(
                "group\trecommended\tsummary_filter_group_next_stage\n"
                "all\ttrue\tread_terminal_candidate_recommendations\n"
            )
            stage_metadata_outdir = root / "panel_stage_metadata_partial_delta"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(stage_metadata_outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--variant-delta-out",
                    str(stage_metadata_outdir / "strict_delta.tsv"),
                    "--variant-delta-base",
                    "base",
                    "--variant-delta-new",
                    "candidate",
                    "--variant-delta-filter-to-partial-completion-plan-recommendations",
                    "--partial-completion-plan-summary-recommendation-in",
                    str(stage_metadata_recommendations),
                    "--dry-run",
                ],
                check=True,
            )
            stage_metadata_commands = read_tsv(
                stage_metadata_outdir / "panel_commands.tsv"
            )
            stage_metadata_delta = [
                row for row in stage_metadata_commands if row["stage"] == "variant_delta"
            ]
            self.assertEqual(len(stage_metadata_delta), 1)
            self.assertIn(
                f"--summary-filter-groups {stage_metadata_recommendations}",
                stage_metadata_delta[0]["command"],
            )
            self.assertIn(
                "--summary-filter-group-next-stage read_terminal_candidate_recommendations",
                stage_metadata_delta[0]["command"],
            )

            missing_branch_recommendations = root / "missing_branch_rank1.tsv"
            missing_branch = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(root / "panel_missing_branch_candidate_delta"),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--variant-delta-out",
                    str(root / "missing_branch_strict_delta.tsv"),
                    "--variant-delta-base",
                    "base",
                    "--variant-delta-new",
                    "candidate",
                    "--read-terminal-candidate-recommendations-recommendation-out",
                    str(missing_branch_recommendations),
                    "--variant-delta-filter-to-read-terminal-candidate-recommendations",
                    "--dry-run",
                ],
                text=True,
                capture_output=True,
            )
            self.assertNotEqual(missing_branch.returncode, 0)
            self.assertIn(
                "--read-terminal-candidate-recommendations-recommendation-out "
                "does not exist",
                missing_branch.stderr,
            )

            missing_recommendations = root / "missing_partial_recommendations.tsv"
            missing = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(root / "panel_missing_partial_recommendations"),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--partial-completion-plan-summary-recommendation-in",
                    str(missing_recommendations),
                    "--read-terminal-candidate-recommendations-out",
                    str(root / "missing_read_terminal_candidate_recommendations.tsv"),
                    "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations",
                    "--dry-run",
                ],
                text=True,
                capture_output=True,
            )
            self.assertNotEqual(missing.returncode, 0)
            self.assertIn(
                "--partial-completion-plan-summary-recommendation-in does not exist",
                missing.stderr,
            )

            mixed_recommendations = root / "mixed_partial_recommendations.tsv"
            mixed_recommendations.write_text(
                "group\trecommended\tnext_recommendation_stage\n"
                "all\ttrue\tread_terminal_candidate_recommendations\n"
                "all\ttrue\tboundary_join_candidate_sweeps\n"
            )
            mixed = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(root / "panel_mixed_partial_recommendations"),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--variant-delta-out",
                    str(root / "mixed_strict_delta.tsv"),
                    "--variant-delta-base",
                    "base",
                    "--variant-delta-new",
                    "candidate",
                    "--variant-delta-filter-to-partial-completion-plan-recommendations",
                    "--partial-completion-plan-summary-recommendation-in",
                    str(mixed_recommendations),
                    "--dry-run",
                ],
                text=True,
                capture_output=True,
            )
            self.assertNotEqual(mixed.returncode, 0)
            self.assertIn(
                "mixed --partial-completion-plan-summary-recommendation-in "
                "requires explicit --variant-delta-summary-filter-group-next-stage",
                mixed.stderr,
            )

            ambiguous_outdir = root / "panel_ambiguous_stage"
            ambiguous = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--panel",
                    "none",
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(ambiguous_outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--fragments",
                    "12",
                    "--tools",
                    "mintx",
                    "--variant-delta-out",
                    str(ambiguous_outdir / "strict_delta.tsv"),
                    "--variant-delta-base",
                    "base",
                    "--variant-delta-new",
                    "candidate",
                    "--variant-delta-filter-to-partial-completion-plan-recommendations",
                    "--partial-completion-plan-summary-out",
                    str(ambiguous_outdir / "partial_completion_plan_summary.tsv"),
                    "--partial-completion-plan-summary-recommendation-out",
                    str(
                        ambiguous_outdir
                        / "partial_completion_plan_summary.recommendations.tsv"
                    ),
                    "--partial-completion-plan-summary-recommendation-split-by-next-stage",
                    "--dry-run",
                ],
                text=True,
                capture_output=True,
            )
            self.assertNotEqual(ambiguous.returncode, 0)
            self.assertIn(
                "requires a single partial follow-up stage",
                ambiguous.stderr,
            )

    def test_compare_only_requires_existing_simulation_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "local.fa"
            fasta.write_text(
                ">tx1 gene:gene1 transcript_biotype:protein_coding\n"
                "ACGTACGTACGTACGTACGTACGTACGTACGT\n"
            )
            refs = root / "refs.tsv"
            refs.write_text(
                "\t".join(
                    [
                        "label",
                        "provider",
                        "division",
                        "species",
                        "transcript_fasta",
                        "include_biotype",
                        "max_transcripts",
                        "min_transcript_len",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "local-panel",
                        "ensembl",
                        "plants",
                        "local_species",
                        str(fasta),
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
                    "--reference-tsv",
                    str(refs),
                    "--outdir",
                    str(outdir),
                    "--scenario",
                    "degraded:exponential-3prime:3",
                    "--seeds",
                    "7",
                    "--tools",
                    "mintx_multimin",
                    "--compare-only",
                ],
                text=True,
                capture_output=True,
            )

        self.assertNotEqual(result.returncode, 0)
        self.assertIn("compare inputs are missing", result.stderr)
        self.assertIn("Run without --compare-only first", result.stderr)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
