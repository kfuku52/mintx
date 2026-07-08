#!/usr/bin/env python3
"""Tests for evaluate_sim.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("evaluate_sim.py")


class EvaluateSimTest(unittest.TestCase):
    def test_interval_partial_recovery_counts_are_reported(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(
                ">tx_full gene_id=g1 copy_group=g1\nTTTTGGGGAA\n"
                ">tx_partial gene_id=g2 copy_group=g2\nAAAACCCCGG\n"
            )
            assembly = root / "asm.fa"
            assembly.write_text(">full\nTTTTGGGGAA\n>partial\nAAAAC\n")
            out = root / "eval.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--truth",
                    str(truth),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "-k",
                    "3",
                ],
                check=True,
            )

            metrics = read_metric_tsv(out)
            details = root / "details.tsv"
            self.assertEqual(float(metrics["full_transcript_recall"]), 0.5)
            self.assertEqual(int(float(metrics["interval_covered_transcripts"])), 2)
            self.assertEqual(float(metrics["interval_covered_recall"]), 1.0)
            self.assertEqual(int(float(metrics["partial_or_full_transcripts"])), 2)
            self.assertEqual(float(metrics["partial_or_full_transcript_recall"]), 1.0)
            self.assertEqual(int(float(metrics["partial_interval_transcripts"])), 1)
            self.assertEqual(float(metrics["partial_interval_recall"]), 0.5)
            self.assertEqual(int(float(metrics["high_partial_interval_transcripts"])), 0)
            self.assertEqual(float(metrics["high_partial_interval_recall"]), 0.0)
            self.assertEqual(int(float(metrics["mid_partial_interval_transcripts"])), 1)
            self.assertEqual(float(metrics["mid_partial_interval_recall"]), 0.5)
            self.assertEqual(int(float(metrics["low_partial_interval_transcripts"])), 0)
            self.assertEqual(float(metrics["low_partial_interval_recall"]), 0.0)
            self.assertEqual(int(float(metrics["interval_covered_25_transcripts"])), 2)
            self.assertEqual(float(metrics["interval_covered_25_recall"]), 1.0)
            self.assertEqual(int(float(metrics["interval_covered_50_transcripts"])), 2)
            self.assertEqual(float(metrics["interval_covered_50_recall"]), 1.0)
            self.assertEqual(int(float(metrics["interval_covered_75_transcripts"])), 1)
            self.assertEqual(float(metrics["interval_covered_75_recall"]), 0.5)
            self.assertEqual(float(metrics["single_record_full_recall"]), 0.5)
            self.assertEqual(float(metrics["mean_single_record_coverage"]), 0.75)

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--truth",
                    str(truth),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--per-transcript-out",
                    str(details),
                    "-k",
                    "3",
                ],
                check=True,
            )
            detail_rows = {row["transcript"]: row for row in read_tsv(details)}
            self.assertEqual(detail_rows["tx_full"]["partial_completion_class"], "full")
            self.assertEqual(detail_rows["tx_full"]["partial_completion_priority"], "0")
            self.assertEqual(
                detail_rows["tx_partial"]["partial_completion_class"], "mid_partial"
            )
            self.assertEqual(detail_rows["tx_partial"]["partial_completion_priority"], "2")
            self.assertEqual(detail_rows["tx_partial"]["partial_completion_action"], "extend_right")
            self.assertEqual(detail_rows["tx_partial"]["partial_missing_side"], "right")
            self.assertEqual(detail_rows["tx_full"]["best_kmer_record"], "full")
            self.assertEqual(detail_rows["tx_partial"]["best_kmer_record"], "partial")
            self.assertGreater(
                float(detail_rows["tx_partial"]["best_kmer_record_transcript_fraction"]),
                0.0,
            )
            self.assertEqual(
                detail_rows["tx_partial"]["best_kmer_record_record_fraction"], "1.0"
            )
            self.assertEqual(
                detail_rows["tx_partial"]["best_kmer_record_exact_block_bases"], "5"
            )
            self.assertEqual(
                detail_rows["tx_partial"]["best_kmer_record_trim_right_bases"], "0"
            )
            self.assertEqual(
                detail_rows["tx_partial"]["best_kmer_record_truth_right_gap_bases"], "5"
            )

    def test_fragment_supported_metrics_ignore_unobserved_truth(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(
                ">tx1 gene_id=g1 copy_group=g1 expression_weight=10 expression_fraction=1 fragment_count=10 fragment_fraction=1\n"
                "ACGTACGTACGTACGT\n"
                ">tx2 gene_id=g2 copy_group=g2 expression_weight=0 expression_fraction=0 fragment_count=0 fragment_fraction=0\n"
                "TTTTCCCCAAAAGGGG\n"
            )
            assembly = root / "asm.fa"
            assembly.write_text(">contig1\nGGGACGTACGTACGTACGTTTT\n")
            out = root / "eval.tsv"
            details = root / "details.tsv"
            record_details = root / "records.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--truth",
                    str(truth),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--per-transcript-out",
                    str(details),
                    "--per-record-out",
                    str(record_details),
                    "-k",
                    "3",
                ],
                check=True,
            )

            metrics = read_metric_tsv(out)
            self.assertEqual(float(metrics["full_transcript_recall"]), 0.0)
            self.assertEqual(float(metrics["truth_contained_in_assembly_recall"]), 0.5)
            self.assertEqual(float(metrics["full_interval_or_truth_contained_recall"]), 0.5)
            self.assertEqual(float(metrics["path_exact_recall"]), 0.0)
            self.assertEqual(float(metrics["path_full_recall"]), 0.5)
            self.assertEqual(float(metrics["single_record_full_recall"]), 0.5)
            self.assertEqual(float(metrics["mean_single_record_coverage"]), 0.5)
            self.assertEqual(float(metrics["path_isoform_inflation"]), 0.5)
            self.assertEqual(int(float(metrics["path_chimeric_records"])), 0)
            self.assertEqual(float(metrics["path_chimeric_rate"]), 0.0)
            self.assertEqual(int(float(metrics["fragment_supported_transcripts"])), 1)
            self.assertEqual(float(metrics["fragment_supported_full_transcript_recall"]), 0.0)
            self.assertEqual(float(metrics["fragment_weighted_full_transcript_recall"]), 0.0)
            self.assertEqual(
                float(metrics["fragment_weighted_truth_contained_in_assembly_recall"]), 1.0
            )
            self.assertEqual(
                float(metrics["fragment_weighted_full_interval_or_truth_contained_recall"]), 1.0
            )
            self.assertEqual(float(metrics["truth_expression_weight_sum"]), 10.0)
            self.assertEqual(float(metrics["expression_weighted_transcript_fraction"]), 0.5)
            self.assertEqual(
                float(metrics["expression_weighted_full_interval_or_truth_contained_recall"]), 1.0
            )
            detail_rows = read_tsv(details)
            self.assertIn("fragment_count", detail_rows[0])
            self.assertIn("single_record_coverage", detail_rows[0])
            self.assertIn("truth_exact_path", detail_rows[0])
            self.assertIn("truth_contained_in_assembly", detail_rows[0])
            self.assertEqual(detail_rows[0]["fragment_count"], "10")
            self.assertEqual(detail_rows[0]["single_record_coverage"], "1.0")
            self.assertEqual(detail_rows[0]["truth_exact_path"], "0")
            self.assertEqual(detail_rows[0]["truth_contained_in_assembly"], "1")
            record_rows = read_tsv(record_details)
            self.assertEqual(record_rows[0]["record"], "contig1")
            self.assertEqual(record_rows[0]["status"], "contains_truth")
            self.assertEqual(record_rows[0]["contained_in_truth"], "0")
            self.assertEqual(record_rows[0]["contains_truth"], "1")
            self.assertEqual(record_rows[0]["contained_truth_transcripts"], "tx1:+")
            self.assertIn("truth_kmer_precision", record_rows[0])
            self.assertEqual(record_rows[0]["best_truth_kmer_transcript"], "tx1")

    def test_path_metrics_split_exact_full_and_chimeric_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(
                ">tx1 gene_id=g1 copy_group=g1\nAAAACCCC\n"
                ">tx2 gene_id=g2 copy_group=g2\nCCGGTTAA\n"
            )
            assembly = root / "asm.fa"
            assembly.write_text(">exact_tx1\nAAAACCCC\n>chimera\nAAAAGGTT\n")
            out = root / "eval.tsv"
            details = root / "details.tsv"
            records = root / "records.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--truth",
                    str(truth),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--per-transcript-out",
                    str(details),
                    "--per-record-out",
                    str(records),
                    "-k",
                    "3",
                ],
                check=True,
            )

            metrics = read_metric_tsv(out)
            self.assertEqual(float(metrics["path_exact_recall"]), 0.5)
            self.assertEqual(float(metrics["path_full_recall"]), 0.5)
            self.assertEqual(float(metrics["single_record_full_recall"]), 0.5)
            self.assertEqual(int(float(metrics["path_full_records"])), 1)
            self.assertEqual(float(metrics["path_full_record_fraction"]), 0.5)
            self.assertEqual(float(metrics["path_isoform_inflation"]), 1.0)
            self.assertEqual(int(float(metrics["path_chimeric_records"])), 1)
            self.assertEqual(float(metrics["path_chimeric_rate"]), 0.5)

            detail_rows = {row["transcript"]: row for row in read_tsv(details)}
            self.assertEqual(detail_rows["tx1"]["truth_exact_path"], "1")
            self.assertEqual(detail_rows["tx2"]["truth_exact_path"], "0")

            record_rows = {row["record"]: row for row in read_tsv(records)}
            self.assertEqual(record_rows["exact_tx1"]["status"], "truth_contained")
            self.assertEqual(record_rows["chimera"]["status"], "uncontained")

    def test_kmer_mixing_flags_noncontained_multi_gene_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            tx1 = "ACGTTGCAACGTAGCTA"
            tx2 = "TTACCGGATCCGTAAGC"
            truth.write_text(
                f">tx1 gene_id=g1 copy_group=c1\n{tx1}\n"
                f">tx2 gene_id=g2 copy_group=c2\n{tx2}\n"
            )
            assembly = root / "asm.fa"
            assembly.write_text(f">mixed\n{tx1[:10]}{tx2[-10:]}\n")
            out = root / "eval.tsv"
            records = root / "records.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--truth",
                    str(truth),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--per-record-out",
                    str(records),
                    "--record-kmer-hit-min-fraction",
                    "0.25",
                    "-k",
                    "5",
                ],
                check=True,
            )

            metrics = read_metric_tsv(out)
            self.assertEqual(int(float(metrics["kmer_multi_gene_records"])), 1)
            self.assertEqual(int(float(metrics["kmer_multi_copy_group_records"])), 1)
            self.assertEqual(int(float(metrics["kmer_multi_gene_noncontained_records"])), 1)
            self.assertEqual(int(float(metrics["kmer_chimeric_candidate_records"])), 1)
            self.assertEqual(float(metrics["kmer_chimeric_candidate_record_fraction"]), 1.0)

            record_rows = {row["record"]: row for row in read_tsv(records)}
            self.assertEqual(record_rows["mixed"]["status"], "uncontained")
            self.assertEqual(record_rows["mixed"]["kmer_hit_transcripts"], "2")
            self.assertEqual(record_rows["mixed"]["kmer_hit_genes"], "2")
            self.assertEqual(record_rows["mixed"]["kmer_hit_copy_groups"], "2")
            self.assertEqual(record_rows["mixed"]["kmer_multi_gene"], "1")
            self.assertEqual(record_rows["mixed"]["kmer_multi_copy_group"], "1")
            self.assertEqual(record_rows["mixed"]["kmer_hit_gene_names"], "g1,g2")
            self.assertEqual(record_rows["mixed"]["kmer_hit_copy_group_names"], "c1,c2")

    def test_uncontained_truth_kmer_supported_records_are_split_from_novel_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(
                ">tx1 gene_id=g1 copy_group=c1\nTAAACCCA\n"
                ">tx2 gene_id=g2 copy_group=c2\nCCAGGGT\n"
            )
            assembly = root / "asm.fa"
            assembly.write_text(">supported\nAAACCCAGGG\n>novel\nAAATTTGGG\n")
            out = root / "eval.tsv"
            records = root / "records.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--truth",
                    str(truth),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--per-record-out",
                    str(records),
                    "-k",
                    "3",
                ],
                check=True,
            )

            metrics = read_metric_tsv(out)
            self.assertEqual(int(float(metrics["uncontained_contigs"])), 2)
            self.assertEqual(int(float(metrics["uncontained_truth_kmer_supported_contigs"])), 1)
            self.assertEqual(float(metrics["uncontained_truth_kmer_supported_fraction"]), 0.5)
            self.assertEqual(int(float(metrics["uncontained_novel_kmer_contigs"])), 1)
            self.assertEqual(float(metrics["uncontained_novel_kmer_fraction"]), 0.5)

            record_rows = {row["record"]: row for row in read_tsv(records)}
            self.assertEqual(record_rows["supported"]["status"], "uncontained")
            self.assertEqual(record_rows["supported"]["novel_kmers"], "0")
            self.assertEqual(record_rows["supported"]["uncontained_truth_kmer_supported"], "1")
            self.assertEqual(record_rows["novel"]["uncontained_truth_kmer_supported"], "0")
            self.assertGreater(int(record_rows["novel"]["novel_kmers"]), 0)


def read_metric_tsv(path: Path) -> dict[str, str]:
    with path.open(newline="") as handle:
        return {row["metric"]: row["value"] for row in csv.DictReader(handle, delimiter="\t")}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
