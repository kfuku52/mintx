#!/usr/bin/env python3
"""Tests for materialize_read_bridge_patches.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_read_bridge_patches.py")


class MaterializeReadBridgePatchesTest(unittest.TestCase):
    def test_appends_supported_novel_read_window(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            targets = root / "targets.tsv"
            reads = root / "reads.fq"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n")
            targets.write_text(
                "output_gene\tnear_target_bridge_patch_bases\tnear_target_count\n"
                "MinTx_c1_g1\t6\t1\n"
            )
            reads.write_text(
                "@r1\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
                "@r2\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
                "@r3\nTTTTTTTTTT\n+\nIIIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--targets",
                    str(targets),
                    "--reads",
                    str(reads),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-support",
                    "2",
                ],
                check=True,
            )

            fasta = read_fasta(out)
            self.assertEqual(fasta["MinTx_c1_g1_i1"], "AAAACCCC")
            self.assertEqual(fasta["MinTx_c1_g1_i2"], "AAAGGG")
            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["patch_records"], "1")
            self.assertEqual(metrics["skipped_no_candidates"], "0")
            rows = read_tsv(candidates)
            self.assertEqual(rows[0]["sequence"], "AAAGGG")
            self.assertEqual(rows[0]["support"], "2")

    def test_collapses_shifted_selected_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            targets = root / "targets.tsv"
            reads = root / "reads.fq"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            gene_summary = root / "gene_summary.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n")
            targets.write_text(
                "output_gene\tnear_target_bridge_patch_bases\tnear_target_count\n"
                "MinTx_c1_g1\t6\t1\n"
            )
            reads.write_text(
                "@r1\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
                "@r2\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
                "@r3\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--targets",
                    str(targets),
                    "--reads",
                    str(reads),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "--gene-summary-out",
                    str(gene_summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--candidate-multiplier",
                    "3",
                    "--collapse-overlap-bases",
                    "3",
                ],
                check=True,
            )

            rows = read_tsv(candidates)
            self.assertEqual([row["sequence"] for row in rows], ["AAAGGG"])
            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["patch_records"], "1")

    def test_collapses_similar_novel_kmer_families(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            targets = root / "targets.tsv"
            reads = root / "reads.fq"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n")
            targets.write_text(
                "output_gene\tnear_target_bridge_patch_bases\tnear_target_count\n"
                "MinTx_c1_g1\t6\t1\n"
            )
            reads.write_text(
                "@r1\nAAAAGGG\n+\nIIIIIII\n"
                "@r2\nAAAAGGG\n+\nIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--targets",
                    str(targets),
                    "--reads",
                    str(reads),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--candidate-multiplier",
                    "2",
                    "--collapse-novel-jaccard",
                    "0.5",
                ],
                check=True,
            )

            rows = read_tsv(candidates)
            self.assertEqual([row["sequence"] for row in rows], ["AAAGGG"])
            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["patch_records"], "1")
            self.assertEqual(metrics["collapse_novel_jaccard"], "0.5")

    def test_filters_candidates_without_marginal_novel_kmers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            targets = root / "targets.tsv"
            reads = root / "reads.fq"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n")
            targets.write_text(
                "output_gene\tnear_target_bridge_patch_bases\tnear_target_count\n"
                "MinTx_c1_g1\t6\t1\n"
            )
            reads.write_text(
                "@r1\nAAAAGGG\n+\nIIIIIII\n"
                "@r2\nAAAAGGG\n+\nIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--targets",
                    str(targets),
                    "--reads",
                    str(reads),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--candidate-multiplier",
                    "2",
                    "--min-marginal-novel-kmers",
                    "1",
                ],
                check=True,
            )

            rows = read_tsv(candidates)
            self.assertEqual([row["sequence"] for row in rows], ["AAAGGG"])
            self.assertEqual(rows[0]["selection_ordinal"], "1")
            self.assertEqual(rows[0]["marginal_novel_kmers"], "3")
            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["patch_records"], "1")
            self.assertEqual(metrics["min_marginal_novel_kmers"], "1")

    def test_scans_all_output_genes_without_target_tsv(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            gene_summary = root / "gene_summary.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n>MinTx_c2_g1_i1\nTATATATA\n")
            reads.write_text(
                "@r1\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
                "@r2\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--scan-all-output-genes",
                    "--reads",
                    str(reads),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "--gene-summary-out",
                    str(gene_summary),
                    "-k",
                    "4",
                    "--default-patch-bases",
                    "6",
                    "--min-anchor-kmers",
                    "1",
                    "--min-support",
                    "2",
                ],
                check=True,
            )

            fasta = read_fasta(out)
            self.assertEqual(fasta["MinTx_c1_g1_i2"], "AAAGGG")
            rows = read_tsv(candidates)
            self.assertEqual(rows[0]["output_gene"], "MinTx_c1_g1")
            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["target_mode"], "scan_all_output_genes")
            self.assertEqual(metrics["target_rows"], "2")
            gene_rows = {row["output_gene"]: row for row in read_tsv(gene_summary)}
            self.assertEqual(gene_rows["MinTx_c1_g1"]["selected_candidates"], "1")
            self.assertEqual(gene_rows["MinTx_c1_g1"]["selected_lengths"], "6:1")
            self.assertEqual(gene_rows["MinTx_c2_g1"]["selected_candidates"], "0")

    def test_scan_all_respects_target_gene_allowlist(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            allowlist = root / "allowlist.tsv"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            gene_summary = root / "gene_summary.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n>MinTx_c2_g1_i1\nGGGGTTTT\n")
            reads.write_text(
                "@r1\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
                "@r2\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
                "@r3\nGGGGAAATTT\n+\nIIIIIIIIII\n"
                "@r4\nGGGGAAATTT\n+\nIIIIIIIIII\n"
            )
            allowlist.write_text(
                "output_gene\tnear_below_target_count\n"
                "MinTx_c1_g1\t0\n"
                "MinTx_c2_g1\t1\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--scan-all-output-genes",
                    "--target-gene-allowlist",
                    str(allowlist),
                    "--target-gene-allowlist-positive-column",
                    "near_below_target_count",
                    "--reads",
                    str(reads),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "--gene-summary-out",
                    str(gene_summary),
                    "-k",
                    "4",
                    "--default-patch-bases",
                    "6",
                    "--min-anchor-kmers",
                    "1",
                    "--min-support",
                    "2",
                ],
                check=True,
            )

            fasta = read_fasta(out)
            self.assertNotIn("MinTx_c1_g1_i2", fasta)
            self.assertEqual(fasta["MinTx_c2_g1_i2"], "AAAGGG")
            rows = read_tsv(candidates)
            self.assertEqual([row["output_gene"] for row in rows], ["MinTx_c2_g1"])
            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["target_rows"], "2")
            self.assertEqual(metrics["target_genes"], "1")
            self.assertEqual(metrics["target_gene_allowlist"], "1")
            self.assertEqual(metrics["skipped_not_in_allowlist"], "1")
            gene_rows = {row["output_gene"]: row for row in read_tsv(gene_summary)}
            self.assertEqual(set(gene_rows), {"MinTx_c2_g1"})

    def test_filters_candidates_without_unique_novel_kmers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            targets = root / "targets.tsv"
            reads = root / "reads.fq"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n>MinTx_c2_g1_i1\nAAGGAGGG\n")
            targets.write_text(
                "output_gene\tnear_target_bridge_patch_bases\tnear_target_count\n"
                "MinTx_c1_g1\t6\t1\n"
            )
            reads.write_text(
                "@r1\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
                "@r2\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--targets",
                    str(targets),
                    "--reads",
                    str(reads),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-support",
                    "2",
                    "--min-unique-novel-kmers",
                    "4",
                ],
                check=True,
            )

            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["patch_records"], "0")

    def test_filters_candidates_without_both_mate_sides(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            targets = root / "targets.tsv"
            reads = root / "reads.fq"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n")
            targets.write_text(
                "output_gene\tnear_target_bridge_patch_bases\tnear_target_count\n"
                "MinTx_c1_g1\t6\t1\n"
            )
            reads.write_text(
                "@r1/1\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
                "@r2/1\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--targets",
                    str(targets),
                    "--reads",
                    str(reads),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-support",
                    "2",
                    "--min-mate-sides",
                    "2",
                ],
                check=True,
            )

            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["patch_records"], "0")

    def test_counts_paired_mate_gene_anchor_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            targets = root / "targets.tsv"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n")
            targets.write_text(
                "output_gene\tnear_target_bridge_patch_bases\tnear_target_count\n"
                "MinTx_c1_g1\t6\t1\n"
            )
            left.write_text(
                "@r1/1\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
                "@r2/1\nAAAAGGGCCC\n+\nIIIIIIIIII\n"
            )
            right.write_text(
                "@r1/2\nTTTTAAAATTTT\n+\nIIIIIIIIIIII\n"
                "@r2/2\nTTTTAAAATTTT\n+\nIIIIIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--targets",
                    str(targets),
                    "--reads",
                    str(left),
                    "--reads",
                    str(right),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-support",
                    "2",
                    "--min-pair-mate-anchor-kmers",
                    "1",
                    "--min-pair-mate-anchor-support",
                    "2",
                ],
                check=True,
            )

            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["patch_records"], "1")
            rows = read_tsv(candidates)
            self.assertEqual(rows[0]["pair_mate_anchor_support"], "2")

    def test_counts_window_flank_bridge_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            targets = root / "targets.tsv"
            reads = root / "reads.fq"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n")
            targets.write_text(
                "output_gene\tnear_target_bridge_patch_bases\tnear_target_count\n"
                "MinTx_c1_g1\t4\t1\n"
            )
            reads.write_text(
                "@r1\nAAAACCGGCCCC\n+\nIIIIIIIIIIII\n"
                "@r2\nAAAACCGGCCCC\n+\nIIIIIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--targets",
                    str(targets),
                    "--reads",
                    str(reads),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-support",
                    "2",
                    "--min-window-flank-anchor-kmers",
                    "1",
                    "--min-window-flank-sides",
                    "2",
                    "--min-window-flank-support",
                    "2",
                ],
                check=True,
            )

            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["patch_records"], "1")
            rows = read_tsv(candidates)
            self.assertEqual(rows[0]["sequence"], "CCGG")
            self.assertEqual(rows[0]["window_both_flank_support"], "2")

    def test_filters_candidates_without_window_flank_bridge_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            targets = root / "targets.tsv"
            reads = root / "reads.fq"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n")
            targets.write_text(
                "output_gene\tnear_target_bridge_patch_bases\tnear_target_count\n"
                "MinTx_c1_g1\t6\t1\n"
            )
            reads.write_text(
                "@r1\nAAAAGGG\n+\nIIIIIII\n"
                "@r2\nAAAAGGG\n+\nIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--targets",
                    str(targets),
                    "--reads",
                    str(reads),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-support",
                    "2",
                    "--min-window-flank-anchor-kmers",
                    "1",
                    "--min-window-flank-sides",
                    "2",
                    "--min-window-flank-support",
                    "2",
                ],
                check=True,
            )

            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["patch_records"], "0")

    def test_counts_window_flank_union_support_across_reads(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            targets = root / "targets.tsv"
            reads = root / "reads.fq"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n")
            targets.write_text(
                "output_gene\tnear_target_bridge_patch_bases\tnear_target_count\n"
                "MinTx_c1_g1\t4\t1\n"
            )
            reads.write_text(
                "@r1\nAAAACCGG\n+\nIIIIIIII\n"
                "@r2\nCCGGCCCC\n+\nIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--targets",
                    str(targets),
                    "--reads",
                    str(reads),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-support",
                    "2",
                    "--min-window-flank-anchor-kmers",
                    "1",
                    "--min-window-flank-union-sides",
                    "2",
                    "--min-window-flank-side-support",
                    "1",
                ],
                check=True,
            )

            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["patch_records"], "1")
            rows = read_tsv(candidates)
            self.assertEqual(rows[0]["sequence"], "CCGG")
            self.assertEqual(rows[0]["window_both_flank_support"], "0")
            self.assertEqual(rows[0]["window_flank_union_sides"], "2")
            self.assertEqual(rows[0]["window_flank_min_side_support"], "1")

    def test_rescues_low_side_flank_candidate_with_pair_mate_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            targets = root / "targets.tsv"
            left = root / "left.fq"
            right = root / "right.fq"
            out = root / "patched.fa"
            candidates = root / "candidates.tsv"
            summary = root / "summary.tsv"
            assembly.write_text(">MinTx_c1_g1_i1\nAAAACCCC\n")
            targets.write_text(
                "output_gene\tnear_target_bridge_patch_bases\tnear_target_count\n"
                "MinTx_c1_g1\t4\t1\n"
            )
            left.write_text(
                "@r1/1\nAAAACCGG\n+\nIIIIIIII\n"
                "@r2/1\nCCGGCCCC\n+\nIIIIIIII\n"
            )
            right.write_text(
                "@r1/2\nTTTTAAAATTTT\n+\nIIIIIIIIIIII\n"
                "@r2/2\nTTTTAAAATTTT\n+\nIIIIIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--assembly",
                    str(assembly),
                    "--targets",
                    str(targets),
                    "--reads",
                    str(left),
                    "--reads",
                    str(right),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidate-out",
                    str(candidates),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "1",
                    "--min-support",
                    "2",
                    "--min-pair-mate-anchor-kmers",
                    "1",
                    "--min-window-flank-anchor-kmers",
                    "1",
                    "--min-window-flank-union-sides",
                    "2",
                    "--min-window-flank-side-support",
                    "2",
                    "--rescue-window-flank-side-support",
                    "1",
                    "--rescue-window-flank-pair-mate-support",
                    "2",
                ],
                check=True,
            )

            metrics = read_metric_tsv(summary)
            self.assertEqual(metrics["patch_records"], "1")
            rows = read_tsv(candidates)
            self.assertEqual(rows[0]["window_flank_min_side_support"], "1")
            self.assertEqual(rows[0]["pair_mate_anchor_support"], "2")
            self.assertEqual(rows[0]["flank_side_support_rescued"], "1")


def read_fasta(path: Path) -> dict[str, str]:
    records = {}
    name = None
    parts = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(parts)
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        records[name] = "".join(parts)
    return records


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_metric_tsv(path: Path) -> dict[str, str]:
    with path.open(newline="") as handle:
        return {row["metric"]: row["value"] for row in csv.DictReader(handle, delimiter="\t")}


if __name__ == "__main__":
    unittest.main()
