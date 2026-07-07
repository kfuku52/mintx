#!/usr/bin/env python3
"""Tests for stitch_support_rejected_replay.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("stitch_support_rejected_replay.py")


class StitchSupportRejectedReplayTest(unittest.TestCase):
    def test_stitches_suffix_replay_to_exact_prefix_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=9 path=a\n"
                "AAACCCGGG\n"
                ">rec2 len=8 path=b\n"
                "GGGTTTAA\n"
                ">rec3 len=6 path=c\n"
                "CCCCCC\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tadded_bases\t"
                "source_mean_cov\tcomponent_introduced_novel_kmers\n"
                "rt1\t0\tMinTx_u1\tsuffix\t3\t5.5\t3\n"
            )
            out = root / "stitched.fa"
            summary = root / "summary.tsv"
            selected_out = root / "stitched.selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(fasta),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected_out),
                    "--min-overlap-bases",
                    "3",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "AAACCCGGGTTTAA")
            self.assertEqual(parsed[1][1], "GGGTTTAA")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "1")
            self.assertEqual(summary_row["stitched_rows"], "1")
            self.assertEqual(summary_row["added_bases"], "5")
            self.assertEqual(summary_row["rejected_overlap"], "0")

            stitched_row = read_tsv(selected_out)[0]
            self.assertEqual(stitched_row["candidate_id"], "rt1")
            self.assertEqual(stitched_row["source_record_idx"], "0")
            self.assertEqual(stitched_row["target_record_idx"], "1")
            self.assertEqual(stitched_row["overlap_bases"], "3")
            self.assertEqual(stitched_row["added_bases"], "5")
            self.assertEqual(stitched_row["source_mean_cov"], "5.5")

    def test_source_extension_copy_can_be_stitch_source(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">source len=8 path=a\n"
                "AAAACCCC\n"
                ">target len=8 path=b\n"
                "GGGGTTTT\n"
                ">source_extension_copy_rt1 len=12 source_record_idx=0 relation=suffix_added\n"
                "AAAACCCCGGGG\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tsequence_mode\t"
                "added_bases\n"
                "rt1\t0\tMinTx_u1\tsuffix\tcopy_source_extension\t4\n"
            )
            out = root / "stitched.fa"
            summary = root / "summary.tsv"
            selected_out = root / "stitched.selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(fasta),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected_out),
                    "--min-overlap-bases",
                    "4",
                    "--source-extension-copy-sources",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "AAAACCCC")
            self.assertEqual(parsed[2][1], "AAAACCCCGGGGTTTT")

            stitched_row = read_tsv(selected_out)[0]
            self.assertEqual(stitched_row["source_record_idx"], "2")
            self.assertEqual(stitched_row["source_record_kind"], "source_extension_copy")
            self.assertEqual(stitched_row["target_record_idx"], "1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["source_extension_copy_sources"], "true")
            self.assertEqual(summary_row["source_extension_copy_source_rows"], "1")
            self.assertEqual(
                summary_row["source_extension_copy_source_candidate_rows"], "1"
            )
            self.assertEqual(
                summary_row["source_extension_copy_source_stitched_rows"], "1"
            )
            self.assertEqual(
                summary_row["source_extension_copy_source_added_bases"], "4"
            )

    def test_contained_source_copy_can_prefix_stitch_source(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">left_piece len=8 path=left\n"
                "GGGGAAAA\n"
                ">source len=8 path=source\n"
                "AAAACCCC\n"
                ">contained_source_copy_rt1 len=8 source_record_idx=1 relation=candidate_contained_by_source\n"
                "AAAACCCC\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tsequence_mode\t"
                "added_bases\n"
                "rt1\t1\tMinTx_u1\tsuffix\tcopy_contained_source\t8\n"
            )
            out = root / "stitched.fa"
            summary = root / "summary.tsv"
            selected_out = root / "stitched.selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(fasta),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected_out),
                    "--min-overlap-bases",
                    "4",
                    "--contained-source-copy-sources",
                    "--allow-prefix-stitches",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[2][1], "GGGGAAAACCCC")
            self.assertIn("support_rejected_stitch_direction=prefix", parsed[2][0])

            stitched_row = read_tsv(selected_out)[0]
            self.assertEqual(stitched_row["source_record_idx"], "2")
            self.assertEqual(stitched_row["source_record_kind"], "contained_source_copy")
            self.assertEqual(stitched_row["stitch_direction"], "prefix")
            self.assertEqual(stitched_row["target_record_idx"], "0")
            self.assertEqual(stitched_row["added_bases"], "4")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["contained_source_copy_sources"], "true")
            self.assertEqual(summary_row["contained_source_copy_source_rows"], "1")
            self.assertEqual(summary_row["contained_source_copy_source_stitched_rows"], "1")
            self.assertEqual(summary_row["prefix_stitched_rows"], "1")
            self.assertEqual(summary_row["prefix_stitched_added_bases"], "4")

    def test_source_extension_copy_overlap_must_cover_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">source len=8 path=a\n"
                "AAAACCCC\n"
                ">short_target len=8 path=b\n"
                "GGTTTTTT\n"
                ">covered_target len=8 path=c\n"
                "CCCCGGGG\n"
                ">source_extension_copy_rt1 len=12 source_record_idx=0 relation=suffix_added\n"
                "AAAACCCCGGGG\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tsequence_mode\t"
                "added_bases\n"
                "rt1\t0\tMinTx_u1\tsuffix\tcopy_source_extension\t4\n"
            )
            out = root / "stitched.fa"
            summary = root / "summary.tsv"
            candidates_out = root / "candidates.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(fasta),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--candidates-out",
                    str(candidates_out),
                    "--min-overlap-bases",
                    "2",
                    "--source-extension-copy-sources",
                    "--require-overlap-covers-source-extension",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[3][1], "AAAACCCCGGGG")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["require_overlap_covers_source_extension"], "true"
            )
            self.assertEqual(summary_row["candidate_rows"], "0")
            self.assertEqual(summary_row["stitched_rows"], "0")
            self.assertEqual(summary_row["rejected_source_extension_overlap"], "1")

            candidate_rows = read_tsv(candidates_out)
            self.assertEqual(candidate_rows[0]["target_record_idx"], "1")
            self.assertEqual(
                candidate_rows[0]["status"], "rejected_source_extension_overlap"
            )

    def test_min_overlap_rejects_short_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=9 path=a\n"
                "AAACCCGGG\n"
                ">rec2 len=8 path=b\n"
                "GGGTTTAA\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tadded_bases\n"
                "rt1\t0\tMinTx_u1\tsuffix\t3\n"
            )
            out = root / "stitched.fa"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(fasta),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--min-overlap-bases",
                    "4",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "AAACCCGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "0")
            self.assertEqual(summary_row["stitched_rows"], "0")
            self.assertEqual(summary_row["rejected_overlap"], "1")

    def test_junction_read_support_filters_unsupported_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=9 path=a\n"
                "AAACCCGGG\n"
                ">rec2 len=8 path=b\n"
                "GGGTTTAA\n"
                ">rec3 len=8 path=c\n"
                "GGGAAAAA\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tadded_bases\n"
                "rt1\t0\tMinTx_u1\tsuffix\t3\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nCCCGGGTTT\n+\nIIIIIIIII\n")
            out = root / "stitched.fa"
            summary = root / "summary.tsv"
            selected_out = root / "stitched.selected.tsv"
            candidates_out = root / "stitched.candidates.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(fasta),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected_out),
                    "--candidates-out",
                    str(candidates_out),
                    "--min-overlap-bases",
                    "3",
                    "--left",
                    str(reads),
                    "--min-junction-read-support",
                    "1",
                    "--min-junction-anchor",
                    "3",
                    "--max-junction-anchor",
                    "3",
                ],
                check=True,
            )

            selected_rows = read_tsv(selected_out)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["target_record_idx"], "1")
            self.assertEqual(selected_rows[0]["junction_read_support"], "1")
            self.assertEqual(selected_rows[0]["junction_anchor"], "3")
            self.assertEqual(selected_rows[0]["junction_bridge_sequence"], "GGGTTT")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "1")
            self.assertEqual(summary_row["stitched_rows"], "1")
            self.assertEqual(summary_row["rejected_junction_read_support"], "1")
            self.assertEqual(summary_row["selected_junction_read_support_sum"], "1")

            candidate_rows = read_tsv(candidates_out)
            self.assertEqual(
                [(row["target_record_idx"], row["status"]) for row in candidate_rows],
                [("1", "selected"), ("2", "rejected_junction_read_support")],
            )
            self.assertEqual(candidate_rows[0]["selected"], "true")
            self.assertEqual(candidate_rows[1]["selected"], "false")
            self.assertEqual(candidate_rows[1]["junction_read_support"], "0")

    def test_junction_supported_max_anchor_filters_short_only_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=8 path=a\n"
                "AAAACCCC\n"
                ">rec2 len=8 path=b\n"
                "CCCCGGGG\n"
                ">rec3 len=8 path=c\n"
                "CCCCTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tadded_bases\n"
                "rt1\t0\tMinTx_u1\tsuffix\t4\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "@good\nCCCCGGGG\n+\nIIIIIIII\n"
                "@short\nCCTT\n+\nIIII\n"
            )
            out = root / "stitched.fa"
            summary = root / "summary.tsv"
            selected_out = root / "stitched.selected.tsv"
            candidates_out = root / "stitched.candidates.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(fasta),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected_out),
                    "--candidates-out",
                    str(candidates_out),
                    "--min-overlap-bases",
                    "4",
                    "--left",
                    str(reads),
                    "--min-junction-read-support",
                    "1",
                    "--min-junction-anchor",
                    "2",
                    "--max-junction-anchor",
                    "4",
                    "--min-junction-supported-max-anchor",
                    "4",
                ],
                check=True,
            )

            selected_rows = read_tsv(selected_out)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["target_record_idx"], "1")
            self.assertEqual(selected_rows[0]["junction_max_supported_anchor"], "4")
            self.assertEqual(selected_rows[0]["junction_support_profile"], "2:1;3:1;4:1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "1")
            self.assertEqual(summary_row["rejected_junction_supported_max_anchor"], "1")
            self.assertEqual(summary_row["selected_junction_supported_max_anchor_max"], "4")

            candidate_rows = read_tsv(candidates_out)
            self.assertEqual(
                [(row["target_record_idx"], row["status"]) for row in candidate_rows],
                [("1", "selected"), ("2", "rejected_junction_supported_max_anchor")],
            )
            self.assertEqual(candidate_rows[1]["junction_support_profile"], "2:1")

    def test_junction_pair_support_filters_unpaired_anchor(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=8 path=a\n"
                "AAAACCCC\n"
                ">rec2 len=8 path=b\n"
                "CCCCGGGG\n"
                ">rec3 len=8 path=c\n"
                "CCCCTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tadded_bases\n"
                "rt1\t0\tMinTx_u1\tsuffix\t4\n"
            )
            left = root / "left.fq"
            left.write_text("@l1\nAAAACCCC\n+\nIIIIIIII\n")
            right = root / "right.fq"
            right.write_text("@r1\nCCCC\n+\nIIII\n")
            out = root / "stitched.fa"
            summary = root / "summary.tsv"
            selected_out = root / "stitched.selected.tsv"
            candidates_out = root / "stitched.candidates.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(fasta),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected_out),
                    "--candidates-out",
                    str(candidates_out),
                    "--min-overlap-bases",
                    "4",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--revcomp-right",
                    "--min-junction-read-support",
                    "0",
                    "--min-junction-anchor",
                    "4",
                    "--max-junction-anchor",
                    "4",
                    "--min-junction-pair-support",
                    "1",
                ],
                check=True,
            )

            selected_rows = read_tsv(selected_out)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["target_record_idx"], "1")
            self.assertEqual(selected_rows[0]["junction_pair_support"], "1")
            self.assertEqual(selected_rows[0]["junction_pair_anchor"], "4")
            self.assertEqual(selected_rows[0]["junction_pair_support_profile"], "4:1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "1")
            self.assertEqual(summary_row["stitched_rows"], "1")
            self.assertEqual(summary_row["rejected_junction_pair_support"], "1")
            self.assertEqual(summary_row["junction_pair_supported_rows"], "1")
            self.assertEqual(summary_row["selected_junction_pair_support_sum"], "1")

            candidate_rows = read_tsv(candidates_out)
            self.assertEqual(
                [(row["target_record_idx"], row["status"]) for row in candidate_rows],
                [("1", "selected"), ("2", "rejected_junction_pair_support")],
            )

    def test_min_consolidated_extra_records_requires_partial_absorption(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=8 path=a\n"
                "AAAACCCC\n"
                ">rec2 len=8 path=b\n"
                "CCCCGGGG\n"
                ">rec3 len=4 path=c\n"
                "GGGG\n"
                ">rec4 len=8 path=d\n"
                "CCCCTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tadded_bases\n"
                "rt1\t0\tMinTx_u1\tsuffix\t4\n"
            )
            out = root / "stitched.fa"
            summary = root / "summary.tsv"
            selected_out = root / "stitched.selected.tsv"
            candidates_out = root / "stitched.candidates.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(fasta),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected_out),
                    "--candidates-out",
                    str(candidates_out),
                    "--min-overlap-bases",
                    "4",
                    "--min-consolidated-extra-records",
                    "1",
                ],
                check=True,
            )

            selected_rows = read_tsv(selected_out)
            self.assertEqual(selected_rows[0]["target_record_idx"], "1")
            self.assertEqual(selected_rows[0]["target_consolidated"], "true")
            self.assertEqual(selected_rows[0]["consolidated_records"], "2")
            self.assertEqual(selected_rows[0]["consolidated_extra_records"], "1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "1")
            self.assertEqual(summary_row["selected_consolidated_records_sum"], "2")
            self.assertEqual(
                summary_row["selected_consolidated_extra_records_sum"], "1"
            )
            self.assertEqual(summary_row["rejected_consolidated_extra_records"], "1")

            candidate_rows = read_tsv(candidates_out)
            self.assertEqual(
                [(row["target_record_idx"], row["status"]) for row in candidate_rows],
                [("1", "selected"), ("3", "rejected_consolidated_extra_records")],
            )

    def test_min_consolidated_read_pair_bridge_score_filters_weak_join(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=8 path=a\n"
                "AAAACCCC\n"
                ">rec2 len=8 path=b\n"
                "CCCCGGGG\n"
                ">rec3 len=4 path=c\n"
                "GGGG\n"
                ">rec4 len=8 path=d\n"
                "CCCCTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tadded_bases\n"
                "rt1\t0\tMinTx_u1\tsuffix\t4\n"
            )
            left = root / "left.fq"
            left.write_text("@l1\nAAAACCCCGGGG\n+\nIIIIIIIIIIII\n")
            right = root / "right.fq"
            right.write_text("@r1\nGGGG\n+\nIIII\n")
            out = root / "stitched.fa"
            summary = root / "summary.tsv"
            selected_out = root / "stitched.selected.tsv"
            candidates_out = root / "stitched.candidates.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(fasta),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected_out),
                    "--candidates-out",
                    str(candidates_out),
                    "--min-overlap-bases",
                    "4",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--min-junction-anchor",
                    "4",
                    "--max-junction-anchor",
                    "4",
                    "--min-consolidated-read-pair-bridge-score",
                    "2",
                ],
                check=True,
            )

            selected_rows = read_tsv(selected_out)
            self.assertEqual(selected_rows[0]["target_record_idx"], "1")
            self.assertEqual(
                selected_rows[0]["consolidated_read_pair_bridge_score"], "2"
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["selected_consolidated_read_pair_bridge_score_sum"], "2"
            )
            self.assertEqual(
                summary_row["rejected_consolidated_read_pair_bridge_score"], "1"
            )

            candidate_rows = read_tsv(candidates_out)
            self.assertEqual(
                [(row["target_record_idx"], row["status"]) for row in candidate_rows],
                [
                    ("1", "selected"),
                    ("3", "rejected_consolidated_read_pair_bridge_score"),
                ],
            )

    def test_source_context_annotates_stitch_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=8 path=a\n"
                "AAAACCCC\n"
                ">rec2 len=8 path=b\n"
                "CCCCGGGG\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tadded_bases\t"
                "source_mean_cov\tcomponent_introduced_novel_kmers\n"
                "rt1\t0\tMinTx_u1\tsuffix\t4\t5.5\t3\n"
            )
            source_context = root / "source_context.tsv"
            source_context.write_text(
                "candidate_id\ttruth_class\ttruth_best_truth_kmer_coverage\t"
                "boundary_container_records\t"
                "boundary_container_truth_supported_records\t"
                "boundary_container_truth_uncontained_records\t"
                "candidate_contains_same_component_records\t"
                "candidate_contained_by_same_component_records\t"
                "candidate_max_same_component_shared_fraction\t"
                "candidate_terminal_same_component_shared_fraction\t"
                "candidate_max_same_component_shared_path_relation\t"
                "candidate_terminal_same_component_shared_path_relation\n"
                "rt1\ttruth_supported\t0.42\t2\t2\t0\t1\t0\t0.75\t0.25\t"
                "terminal_extension\tterminal_overlap\n"
            )
            out = root / "stitched.fa"
            summary = root / "summary.tsv"
            selected_out = root / "stitched.selected.tsv"
            candidates_out = root / "stitched.candidates.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(fasta),
                    "--selected",
                    str(selected),
                    "--source-context",
                    str(source_context),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected_out),
                    "--candidates-out",
                    str(candidates_out),
                    "--min-overlap-bases",
                    "4",
                ],
                check=True,
            )

            selected_rows = read_tsv(selected_out)
            self.assertEqual(selected_rows[0]["source_context_truth_class"], "truth_supported")
            self.assertEqual(
                selected_rows[0]["source_context_boundary_container_records"], "2"
            )
            self.assertEqual(
                selected_rows[0][
                    "source_context_candidate_max_same_component_shared_fraction"
                ],
                "0.75",
            )

            candidate_rows = read_tsv(candidates_out)
            self.assertEqual(
                candidate_rows[0][
                    "source_context_candidate_terminal_same_component_shared_path_relation"
                ],
                "terminal_overlap",
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_source_context_rows"], "1")
            self.assertEqual(
                summary_row["selected_source_context_truth_supported_rows"], "1"
            )
            self.assertEqual(
                summary_row["selected_source_context_boundary_container_rows"], "1"
            )
            self.assertEqual(
                summary_row["selected_source_context_same_component_shared_rows"], "1"
            )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header = ""
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    records.append((header, "".join(parts)))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header:
        records.append((header, "".join(parts)))
    return records


if __name__ == "__main__":
    unittest.main()
