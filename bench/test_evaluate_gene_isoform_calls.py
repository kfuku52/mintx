#!/usr/bin/env python3
from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from bench import evaluate_gene_isoform_calls as eval_calls


class EvaluateGeneIsoformCallsTest(unittest.TestCase):
    def test_parse_mintx_and_trinity_gene_groups(self) -> None:
        self.assertEqual(
            eval_calls.parse_output_call("MinTx_c42_g3_i2", "mintx"),
            ("MinTx_c42_g3", "MinTx_c42_g3_i2"),
        )
        self.assertEqual(
            eval_calls.parse_output_call("TRINITY_DN1_c0_g2_i7", "trinity"),
            ("TRINITY_DN1_c0_g2", "TRINITY_DN1_c0_g2_i7"),
        )
        self.assertEqual(
            eval_calls.parse_output_call("NODE_1_length_200_cov_9.0", "rnaspades"),
            ("NODE_1_length_200_cov_9.0", "NODE_1_length_200_cov_9.0"),
        )

    def test_parse_external_tool_gene_groups(self) -> None:
        self.assertEqual(
            eval_calls.parse_output_call(
                "NODE_17_length_731_cov_110.93_g4_i2",
                "rnaspades",
            ),
            (
                "NODE_17_length_731_cov_110.93_g4",
                "NODE_17_length_731_cov_110.93_g4_i2",
            ),
        )
        self.assertEqual(
            eval_calls.parse_output_call("rb_E12.L.5", "rnabloom"),
            ("rb_E12", "rb_E12_i5"),
        )
        self.assertEqual(
            eval_calls.parse_output_call("Graph_42_3_3198.98", "translig"),
            ("Graph_42", "Graph_42_i3"),
        )
        self.assertEqual(eval_calls.parser_name("rna-bloom"), "rnabloom")
        self.assertEqual(eval_calls.parser_name("TransLiG2"), "translig")
        self.assertEqual(
            eval_calls.parse_output_call("rb_E12.L.5", "rnabloom", "record"),
            ("rb_E12.L.5", "rb_E12.L.5"),
        )
        self.assertEqual(eval_calls.parser_name("rnabloom", "record"), "record")

    def test_evaluates_pure_multi_isoform_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            truth = tmpdir / "truth.fa"
            assembly = tmpdir / "asm.fa"
            out = tmpdir / "metrics.tsv"
            truth.write_text(
                ">g1_i1 gene_id=g1\nAAAACCCCGGGGTTTT\n"
                ">g1_i2 gene_id=g1\nAAAACCCCGGGGAAAA\n"
                ">g2_i1 gene_id=g2\nTTTTGGGGCCCCAAAA\n"
            )
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGGTTTT\n"
                ">MinTx_c1_g1_i2\nAAAACCCCGGGGAAAA\n"
                ">MinTx_c2_g1_i1\nTTTTGGGGCCCCAAAA\n"
            )

            self.assertEqual(
                eval_calls.main(
                    [
                        "--truth",
                        str(truth),
                        "--assembly",
                        str(assembly),
                        "--tool",
                        "mintx",
                        "--out",
                        str(out),
                        "-k",
                        "4",
                    ]
                ),
                0,
            )
            metrics = read_metrics(out)

        self.assertEqual(metrics["output_gene_group_purity"], "1.0")
        self.assertEqual(metrics["output_gene_group_merge_rate"], "0.0")
        self.assertEqual(metrics["truth_gene_split_rate"], "0.0")
        self.assertEqual(metrics["multi_isoform_gene_complete_call_recall"], "1.0")
        self.assertEqual(metrics["coverage_hit_mean_records_per_supported_transcript"], "1.0")
        self.assertEqual(
            metrics["coverage_hit_single_record_supported_transcript_fraction"],
            "1.0",
        )

    def test_multi_hit_metrics_count_shared_isoform_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            truth = tmpdir / "truth.fa"
            assembly = tmpdir / "asm.fa"
            out = tmpdir / "metrics.tsv"
            coverage = tmpdir / "coverage.tsv"
            truth.write_text(
                ">g1_i1 gene_id=g1\nAAAACCCCGGGGTTTT\n"
                ">g1_i2 gene_id=g1\nAAAACCCCGGGGAAAA\n"
            )
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGG\n"
            )

            self.assertEqual(
                eval_calls.main(
                    [
                        "--truth",
                        str(truth),
                        "--assembly",
                        str(assembly),
                        "--tool",
                        "mintx",
                        "--out",
                        str(out),
                        "-k",
                        "4",
                    ]
                ),
                0,
            )
            metrics = read_metrics(out)

        self.assertEqual(metrics["called_truth_transcript_recall"], "0.5")
        self.assertEqual(metrics["multi_isoform_gene_complete_call_recall"], "0.0")
        self.assertEqual(metrics["multi_hit_called_truth_transcript_recall"], "1.0")
        self.assertEqual(
            metrics["multi_hit_multi_isoform_gene_complete_call_recall"],
            "1.0",
        )
        self.assertEqual(metrics["multi_hit_output_gene_group_purity"], "1.0")
        self.assertEqual(
            metrics["coverage_hit_multi_isoform_gene_complete_call_recall"],
            "0.0",
        )

    def test_coverage_hit_metrics_count_output_gene_union_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            truth = tmpdir / "truth.fa"
            assembly = tmpdir / "asm.fa"
            out = tmpdir / "metrics.tsv"
            coverage = tmpdir / "coverage.tsv"
            truth.write_text(
                ">g1_i1 gene_id=g1\nAAAACCCCGGGGTTTT\n"
                ">g1_i2 gene_id=g1\nAAAACCCCGGGGAAAA\n"
            )
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGG\n"
                ">MinTx_c1_g1_i2\nGGGGTTTT\n"
                ">MinTx_c1_g1_i3\nGGGGAAAA\n"
            )

            self.assertEqual(
                eval_calls.main(
                    [
                        "--truth",
                        str(truth),
                        "--assembly",
                        str(assembly),
                        "--tool",
                        "mintx",
                        "--out",
                        str(out),
                        "--coverage-hit-diagnostics-out",
                        str(coverage),
                        "-k",
                        "4",
                        "--coverage-hit-min-transcript-kmer-fraction",
                        "0.95",
                    ]
                ),
                0,
            )
            metrics = read_metrics(out)
            coverage_rows = read_tsv(coverage)

        self.assertEqual(metrics["coverage_hit_called_truth_transcript_recall"], "1.0")
        self.assertEqual(metrics["coverage_hit_output_gene_group_purity"], "1.0")
        self.assertEqual(metrics["coverage_hit_output_gene_group_merge_rate"], "0.0")
        self.assertEqual(metrics["coverage_hit_truth_gene_split_rate"], "0.0")
        self.assertEqual(
            metrics["coverage_hit_multi_isoform_gene_complete_call_recall"],
            "1.0",
        )
        self.assertEqual(metrics["coverage_hit_mean_records_per_supported_transcript"], "1.5")
        self.assertEqual(
            metrics["coverage_hit_single_record_supported_transcript_fraction"],
            "0.5",
        )
        self.assertEqual(metrics["coverage_hit_mean_extra_records_per_supported_transcript"], "0.5")
        self.assertEqual(coverage_rows[0]["output_gene"], "MinTx_c1_g1")
        self.assertEqual(coverage_rows[0]["supported_transcript_count"], "2")
        self.assertEqual(coverage_rows[0]["supported_genes"], "g1")
        self.assertEqual(coverage_rows[0]["merged"], "false")
        self.assertEqual(
            coverage_rows[0]["supported_transcript_min_cover_records"],
            "g1_i1:1;g1_i2:2",
        )
        self.assertEqual(
            coverage_rows[0]["supported_transcript_min_cover_record_ids"],
            "g1_i1:MinTx_c1_g1_i1;g1_i2:MinTx_c1_g1_i1,MinTx_c1_g1_i3",
        )
        self.assertEqual(
            coverage_rows[0]["mean_min_cover_records_per_supported_transcript"],
            "1.5",
        )
        self.assertIn("g1_i1:", coverage_rows[0]["supported_transcript_fractions"])
        self.assertIn("MinTx_c1_g1_i2", coverage_rows[0]["contributing_records"])
        self.assertIn("g1_i1:left=0:right=0:internal=0", coverage_rows[0]["top_transcript_gaps"])
        self.assertIn("g1_i2:left=0:right=0:internal=0", coverage_rows[0]["top_transcript_gaps"])

    def test_coverage_gap_summary_counts_terminal_and_internal_gaps(self) -> None:
        seq = "AAAACAAAGAAATAAA"
        covered = {
            eval_calls.canonical_kmer("CAAA"),
            eval_calls.canonical_kmer("AAAG"),
            eval_calls.canonical_kmer("AGAA"),
            eval_calls.canonical_kmer("GAAA"),
            eval_calls.canonical_kmer("AAAT"),
        }

        gaps = eval_calls.coverage_gap_summary(seq, covered, 4)

        self.assertEqual(gaps["left_missing_kmers"], 4)
        self.assertEqual(gaps["right_missing_kmers"], 3)
        self.assertEqual(gaps["internal_missing_kmers"], 1)
        self.assertEqual(gaps["covered_runs"], 2)
        self.assertEqual(gaps["internal_missing_spans"], "6-6")

    def test_detects_merged_output_gene_group(self) -> None:
        truth_records = {
            "tx1": eval_calls.FastaRecord("tx1", "AAAACCCCGGGG", {"gene_id": "g1"}),
            "tx2": eval_calls.FastaRecord("tx2", "TTTTGGGGCCCC", {"gene_id": "g2"}),
        }
        assembly_records = {
            "MinTx_c1_g1_i1": eval_calls.FastaRecord("MinTx_c1_g1_i1", "AAAACCCCGGGG", {}),
            "MinTx_c1_g1_i2": eval_calls.FastaRecord("MinTx_c1_g1_i2", "TTTTGGGGCCCC", {}),
        }
        calls = {
            name: eval_calls.parse_output_call(name, "mintx") for name in assembly_records
        }
        truth_gene = {"tx1": "g1", "tx2": "g2"}
        truth_kmers = {name: eval_calls.kmers(record.seq, 4) for name, record in truth_records.items()}
        assignments = [
            eval_calls.assign_record(
                name,
                record.seq,
                calls[name],
                truth_kmers,
                truth_gene,
                4,
                0.2,
            )
            for name, record in assembly_records.items()
        ]
        metrics = eval_calls.summarize(
            [assignment for assignment in assignments if assignment is not None],
            truth_records,
            truth_gene,
            assembly_records,
            calls,
        )

        self.assertEqual(metrics["merged_output_gene_groups"], 1)
        self.assertEqual(metrics["output_gene_group_purity"], 0.0)

    def test_writes_split_diagnostics(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            truth = tmpdir / "truth.fa"
            assembly = tmpdir / "asm.fa"
            out = tmpdir / "metrics.tsv"
            splits = tmpdir / "splits.tsv"
            truth.write_text(
                ">g1_i1 gene_id=g1\nAAAACCCCGGGGTTTT\n"
                ">g1_i2 gene_id=g1\nAAAACCCCGGGGAAAA\n"
            )
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGGTTTT\n"
                ">MinTx_c1_g2_i1\nAAAACCCCGGGGAAAA\n"
            )

            self.assertEqual(
                eval_calls.main(
                    [
                        "--truth",
                        str(truth),
                        "--assembly",
                        str(assembly),
                        "--tool",
                        "mintx",
                        "--out",
                        str(out),
                        "--split-diagnostics-out",
                        str(splits),
                        "-k",
                        "4",
                    ]
                ),
                0,
            )
            rows = read_tsv(splits)

        self.assertEqual(rows[0]["truth_gene"], "g1")
        self.assertEqual(rows[0]["output_gene_groups"], "2")
        self.assertEqual(rows[0]["split"], "true")
        self.assertEqual(rows[0]["components"], "MinTx_c1")
        self.assertGreater(int(rows[0]["max_inter_group_shared_kmers"]), 0)


def read_metrics(path: Path) -> dict[str, str]:
    rows = {}
    for line in path.read_text().splitlines()[1:]:
        key, value = line.split("\t")
        rows[key] = value
    return rows


def read_tsv(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    return [
        dict(zip(header, line.split("\t")))
        for line in lines[1:]
    ]


if __name__ == "__main__":
    unittest.main()
