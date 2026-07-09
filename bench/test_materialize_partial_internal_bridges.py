#!/usr/bin/env python3
"""Tests for materialize_partial_internal_bridges.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_partial_internal_bridges.py")


class MaterializePartialInternalBridgesTest(unittest.TestCase):
    def test_materializes_selected_bridge_after_left_record(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=8 path=a\n"
                "AAAACCCC\n"
                ">right len=8 path=b\n"
                "GGGGTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\ttranscripts\tbridged_len\n"
                "sel1\tseedA\tgene1\tleft\tright\tTT\t2\t2\t8\t2\t1\t2\t1\t1\t"
                "1\ttx1;tx2\t18\n"
            )
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            records = read_fasta(out)
            self.assertEqual([record[0].split()[0] for record in records], ["left", "partial_internal_bridge_1", "right"])
            self.assertEqual(records[1][1], "AAAACCCCTTGGGGTTTT")

            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["output_record_name"], "partial_internal_bridge_1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["input_records"], "2")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["added_records"], "1")

    def test_rejects_reused_source_or_target(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
                ">other\n"
                "CCCCAAAA\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\ttranscripts\tbridged_len\n"
                "sel1\tseedA\tgene1\tleft\tright\tTT\t2\t2\t8\t2\t1\t1\t1\t0\t"
                "1\ttx1\t18\n"
                "sel2\tseedA\tgene1\tleft\tother\tAA\t2\t2\t8\t2\t1\t1\t1\t0\t"
                "1\ttx2\t18\n"
            )
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual([row["status"] for row in rows], ["applied", "conflict"])
            self.assertEqual(read_tsv(summary)[0]["conflict_rows"], "1")

    def test_allow_record_reuse_materializes_shared_endpoint_bridge(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
                ">other\n"
                "CCCCAAAA\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\ttranscripts\tbridged_len\n"
                "sel1\tseedA\tgene1\tleft\tright\tTT\t2\t2\t8\t2\t8\t1\t1\t0\t"
                "1\ttx1\t18\n"
                "sel2\tseedA\tgene1\tleft\tother\tAA\t2\t2\t8\t2\t7\t1\t1\t0\t"
                "1\ttx2\t18\n"
            )
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--allow-record-reuse",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual([row["status"] for row in rows], ["applied", "applied"])
            self.assertEqual(rows[1]["left_record_reused"], "true")
            self.assertEqual(rows[1]["right_record_reused"], "false")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_rows"], "2")
            self.assertEqual(summary_row["conflict_rows"], "0")
            self.assertEqual(summary_row["applied_record_reuse_rows"], "1")
            self.assertEqual(summary_row["rejected_record_reuse_rows"], "0")
            self.assertEqual(summary_row["allow_record_reuse"], "true")

    def test_avoids_existing_materialized_record_name(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">partial_internal_bridge_1\n"
                "AAAACCCCGGGGTTTT\n"
                ">right\n"
                "GGGGTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\ttranscripts\tbridged_len\n"
                "sel1\tseedA\tgene1\tleft\tright\tTT\t2\t2\t8\t2\t1\t1\t1\t0\t"
                "1\ttx1\t18\n"
            )
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            record_names = [record[0].split()[0] for record in read_fasta(out)]
            self.assertIn("partial_internal_bridge_1", record_names)
            self.assertIn("partial_internal_bridge_2", record_names)
            self.assertEqual(read_tsv(applied)[0]["output_record_name"], "partial_internal_bridge_2")

    def test_endpoint_gene_majority_name_uses_larger_mintx_endpoint_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">MinTx_c0_g1_i1\n"
                "AAAACCCC\n"
                ">MinTx_c0_g2_i1\n"
                "GGGGTTTT\n"
                ">MinTx_c0_g2_i2\n"
                "GGGGAAAA\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\ttranscripts\tbridged_len\n"
                "sel1\tseedA\tgene1\tMinTx_c0_g1_i1\tMinTx_c0_g2_i1\tTT\t2\t2\t"
                "8\t2\t1\t1\t1\t0\t1\ttx1\t18\n"
            )
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--output-name-mode",
                    "endpoint-gene-majority",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            record_names = [record[0].split()[0] for record in read_fasta(out)]
            self.assertEqual(record_names[1], "MinTx_c0_g2_i3")
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["output_record_name"], "MinTx_c0_g2_i3")
            self.assertEqual(read_tsv(summary)[0]["output_name_mode"], "endpoint-gene-majority")

    def test_materializes_reverse_oriented_left_record(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=10 path=a\n"
                "AAGGGGTTTT\n"
                ">right len=10 path=b\n"
                "TTAAAAGGGG\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "left_orientation\tright_orientation\tbridge_sequence\tbridge_bases\t"
                "gap_bases\tanchor_bases\tread_support\tpair_support\tcandidate_rows\t"
                "safe_rows\tregression_review_rows\tcalibration_rows\ttranscripts\t"
                "bridged_len\n"
                "sel1\tseedA\tgene1\tleft\tright\t-\t+\tGGG\t3\t3\t4\t2\t5\t1\t"
                "1\t0\t1\ttx1\t23\n"
            )
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            records = read_fasta(out)
            self.assertEqual(records[1][1], "AAAACCCCTTGGGTTAAAAGGGG")

            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["left_orientation"], "-")
            self.assertEqual(applied_row["right_orientation"], "+")

    def test_rejects_materialized_sequence_that_already_exists(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">existing_bridge\n"
                "AAAACCCCTTGGGGTTTT\n"
                ">right\n"
                "GGGGTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\ttranscripts\tbridged_len\n"
                "sel1\tseedA\tgene1\tleft\tright\tTT\t2\t2\t8\t2\t1\t1\t1\t0\t"
                "1\ttx1\t18\n"
            )
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual([record[0].split()[0] for record in read_fasta(out)], ["left", "existing_bridge", "right"])
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "existing_sequence")
            self.assertEqual(applied_row["reject_reason"], "materialized_sequence_already_present")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_rows"], "0")
            self.assertEqual(summary_row["existing_sequence_rows"], "1")

    def test_junction_read_kmer_safety_rejects_unsupported_context(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\ttranscripts\tbridged_len\n"
                "sel1\tseedA\tgene1\tleft\tright\tTT\t2\t2\t8\t2\t1\t1\t1\t0\t"
                "1\ttx1\t18\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nAAAACCCC\n+\n!!!!!!!!\n@r2\nGGGGTTTT\n+\n!!!!!!!!\n")
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--left",
                    str(reads),
                    "--junction-read-kmer-safety-k",
                    "4",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual([record[0].split()[0] for record in read_fasta(out)], ["left", "right"])
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "junction_read_kmer_unsafe")
            self.assertEqual(applied_row["reject_reason"], "junction_read_kmer_safety_failed")
            self.assertEqual(applied_row["junction_read_kmer_safety_status"], "fail")
            self.assertGreater(int(applied_row["novel_junction_context_kmers"]), 0)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["junction_read_kmer_safety_rejected_rows"], "1")
            self.assertEqual(summary_row["junction_read_kmer_safety_enabled"], "true")
            self.assertEqual(summary_row["applied_rows"], "0")

    def test_junction_read_kmer_safety_allows_supported_context(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\ttranscripts\tbridged_len\n"
                "sel1\tseedA\tgene1\tleft\tright\tTT\t2\t2\t8\t2\t1\t1\t1\t0\t"
                "1\ttx1\t18\n"
            )
            reads = root / "reads.fq"
            reads.write_text("@r1\nAAAACCCCTTGGGGTTTT\n+\n!!!!!!!!!!!!!!!!!!\n")
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--left",
                    str(reads),
                    "--junction-read-kmer-safety-k",
                    "4",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual(read_fasta(out)[1][1], "AAAACCCCTTGGGGTTTT")
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "applied")
            self.assertEqual(applied_row["junction_read_kmer_safety_status"], "pass")
            self.assertEqual(applied_row["novel_junction_context_kmers"], "0")
            self.assertEqual(read_tsv(summary)[0]["applied_rows"], "1")

    def test_rejects_materialized_endpoint_when_guard_enabled(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left len=8 materialized_partial_terminal_extension=true\n"
                "AAAACCCC\n"
                ">right len=8 path=b\n"
                "GGGGTTTT\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\ttranscripts\tbridged_len\n"
                "sel1\tseedA\tgene1\tleft\tright\tTT\t2\t2\t8\t2\t1\t1\t1\t0\t"
                "1\ttx1\t18\n"
            )
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--reject-materialized-endpoints",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            self.assertEqual([record[0].split()[0] for record in read_fasta(out)], ["left", "right"])
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["status"], "materialized_endpoint")
            self.assertEqual(applied_row["reject_reason"], "materialized_endpoint_rejected")
            self.assertEqual(applied_row["left_materialized_endpoint"], "true")
            self.assertEqual(applied_row["right_materialized_endpoint"], "false")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["applied_rows"], "0")
            self.assertEqual(summary_row["materialized_endpoint_rejected_rows"], "1")
            self.assertEqual(summary_row["reject_materialized_endpoints"], "true")

    def test_min_selected_pair_support_filters_low_support_bridge(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">left\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
                ">left2\n"
                "TTTTCCCC\n"
                ">right2\n"
                "CCCCAAAA\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\ttranscripts\tbridged_len\n"
                "low\tseedA\tgene1\tleft\tright\tTT\t2\t2\t8\t2\t4\t1\t1\t0\t"
                "1\ttx1\t18\n"
                "high\tseedA\tgene1\tleft2\tright2\tAA\t2\t2\t8\t2\t7\t1\t1\t0\t"
                "1\ttx2\t18\n"
            )
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--min-selected-pair-support",
                    "5",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual([row["status"] for row in rows], ["filtered_pair_support", "applied"])
            self.assertEqual(rows[0]["selected_id"], "low")
            self.assertEqual(rows[0]["reject_reason"], "min_selected_pair_support")
            self.assertEqual(rows[1]["selected_id"], "high")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_pair_support_rows"], "1")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["min_selected_pair_support"], "5")

    def test_min_materialized_endpoint_extension_bases_filters_short_terminal_endpoint(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">short_mat materialized_partial_terminal_extension=true extension_bases=3\n"
                "AAAACCCC\n"
                ">right\n"
                "GGGGTTTT\n"
                ">long_mat materialized_partial_terminal_extension=true extension_bases=17\n"
                "TTTTCCCC\n"
                ">right2\n"
                "CCCCAAAA\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\ttranscripts\tbridged_len\n"
                "short\tseedA\tgene1\tshort_mat\tright\tTT\t2\t2\t8\t2\t21\t1\t1\t0\t"
                "1\ttx1\t18\n"
                "long\tseedA\tgene1\tlong_mat\tright2\tAA\t2\t2\t8\t2\t21\t1\t1\t0\t"
                "1\ttx2\t18\n"
            )
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--min-materialized-endpoint-extension-bases",
                    "10",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual([row["status"] for row in rows], ["materialized_endpoint_extension", "applied"])
            self.assertEqual(rows[0]["reject_reason"], "min_materialized_endpoint_extension_bases")
            self.assertEqual(rows[0]["left_materialized_endpoint_extension_bases"], "3")
            self.assertEqual(rows[1]["left_materialized_endpoint_extension_bases"], "17")
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(out)],
                ["short_mat", "right", "long_mat", "partial_internal_bridge_1", "right2"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["materialized_endpoint_extension_rejected_rows"], "1")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["min_materialized_endpoint_extension_bases"], "10")

    def test_low_pair_support_bridge_read_kmer_floor_filters_short_low_pair_bridge(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">low_short_left\n"
                "AAAACCCC\n"
                ">low_short_right\n"
                "GGGGTTTT\n"
                ">high_short_left\n"
                "TTTTCCCC\n"
                ">high_short_right\n"
                "CCCCAAAA\n"
                ">low_long_left\n"
                "ACACACAC\n"
                ">low_long_right\n"
                "TGTGTGTG\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\tbridge_read_kmers\t"
                "transcripts\tbridged_len\n"
                "low_short\tseedA\tgene1\tlow_short_left\tlow_short_right\tTT\t2\t2\t8\t2\t"
                "16\t1\t1\t0\t1\t17\ttx1\t18\n"
                "high_short\tseedA\tgene1\thigh_short_left\thigh_short_right\tAA\t2\t2\t8\t2\t"
                "22\t1\t1\t0\t1\t17\ttx2\t18\n"
                "low_long\tseedA\tgene1\tlow_long_left\tlow_long_right\tGG\t2\t2\t8\t2\t"
                "12\t1\t1\t0\t1\t41\ttx3\t18\n"
            )
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--min-selected-pair-support",
                    "10",
                    "--low-pair-support-below",
                    "20",
                    "--min-low-pair-bridge-read-kmers",
                    "40",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual(
                [row["status"] for row in rows],
                ["filtered_low_pair_bridge_read_kmers", "applied", "applied"],
            )
            self.assertEqual(rows[0]["selected_id"], "low_short")
            self.assertEqual(rows[0]["reject_reason"], "min_low_pair_bridge_read_kmers")
            self.assertEqual(rows[1]["selected_id"], "high_short")
            self.assertEqual(rows[2]["selected_id"], "low_long")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["filtered_low_pair_bridge_read_kmers_rows"], "1")
            self.assertEqual(summary_row["applied_rows"], "2")
            self.assertEqual(summary_row["low_pair_support_below"], "20")
            self.assertEqual(summary_row["min_low_pair_bridge_read_kmers"], "40")

    def test_low_pair_component_novel_pair_support_filters_single_pair_novelty(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">low_left\n"
                "AAAACCCC\n"
                ">low_right\n"
                "GGGGTTTT\n"
                ">high_left\n"
                "ACACACAC\n"
                ">high_right\n"
                "TGTGTGTG\n"
            )
            reads = root / "reads.fa"
            reads.write_text(
                ">low_pair/1\n"
                "CCCCTTGGGG\n"
                ">high_pair_a/1\n"
                "CACACGGTG\n"
                ">high_pair_b/1\n"
                "CACACGGTG\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "selected_id\tlabel\tgene_id\tleft_record\tright_record\t"
                "bridge_sequence\tbridge_bases\tgap_bases\tanchor_bases\t"
                "read_support\tpair_support\tcandidate_rows\tsafe_rows\t"
                "regression_review_rows\tcalibration_rows\ttranscripts\tbridged_len\n"
                "low\tseedA\tgene1\tlow_left\tlow_right\tTT\t2\t2\t8\t1\t"
                "0\t1\t0\t0\t0\ttx1\t18\n"
                "high\tseedA\tgene1\thigh_left\thigh_right\tGG\t2\t2\t8\t1\t"
                "0\t1\t0\t0\t0\ttx2\t18\n"
            )
            out = root / "patched.fa"
            applied = root / "applied.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--selected",
                    str(selected),
                    "--left",
                    str(reads),
                    "--no-scan-revcomp-reads",
                    "--low-pair-component-novel-pair-support-below",
                    "1",
                    "--component-novel-kmer-k",
                    "3",
                    "--min-component-novel-pair-support",
                    "2",
                    "--min-low-pair-component-novel-pair-supported-kmers",
                    "1",
                    "--min-low-pair-component-novel-pair-supported-fraction",
                    "0.5",
                    "--out",
                    str(out),
                    "--applied-out",
                    str(applied),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(applied)
            self.assertEqual(
                [row["status"] for row in rows],
                ["component_novel_pair_support_unsafe", "applied"],
            )
            self.assertEqual(rows[0]["selected_id"], "low")
            self.assertEqual(rows[0]["reject_reason"], "component_novel_pair_support_failed")
            self.assertEqual(rows[0]["component_novel_kmers"], "4")
            self.assertEqual(rows[0]["component_novel_pair_supported_kmers"], "0")
            self.assertEqual(rows[1]["selected_id"], "high")
            self.assertEqual(rows[1]["component_novel_pair_supported_kmers"], "2")
            self.assertEqual(rows[1]["component_novel_pair_supported_fraction"], "1")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["component_novel_pair_support_rejected_rows"], "1")
            self.assertEqual(summary_row["applied_rows"], "1")
            self.assertEqual(summary_row["low_pair_component_novel_pair_support_below"], "1")
            self.assertEqual(summary_row["component_novel_kmer_k"], "3")
            self.assertEqual(summary_row["min_component_novel_pair_support"], "2")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    header = ""
    parts = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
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
