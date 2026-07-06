#!/usr/bin/env python3
"""Tests for summarize_swissprot_candidate_summary.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_swissprot_candidate_summary.py")


class SummarizeSwissProtCandidateSummaryTest(unittest.TestCase):
    def test_summarizes_truth_join_and_recommends_safe_numeric_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            swissprot_summary = root / "candidate_summary.tsv"
            swissprot_summary.write_text(
                "label\tquery_id\tquery_len\tevidence_path\thits\taccessions\t"
                "top_accession\ttop_subject\ttop_bitscore\tsecond_bitscore\t"
                "top_bitscore_margin\ttop_hit_ambiguous\ttop_hsps\t"
                "top_query_span_nt\ttop_query_cover_fraction\t"
                "top_subject_span_aa\ttop_subject_start\ttop_subject_end\t"
                "top_subject_monotonic\ttop_frame\ttop_frame_consistent\t"
                "protein_guidance_class\n"
                "manual\tq1\t300\tevidence.tsv\t2\tP1\tP1\tsp|P1|GOOD\t"
                "80.0\t20.0\t60.0\tfalse\t2\t270\t0.900000\t90\t1\t90\t"
                "true\t1\ttrue\tstrong_unique\n"
                "manual\tq2\t300\tevidence.tsv\t2\tP2,P3\tP2\tsp|P2|AMB\t"
                "50.0\t48.0\t2.0\ttrue\t1\t240\t0.800000\t80\t1\t80\t"
                "true\t1\ttrue\tambiguous_top_hit\n"
                "manual\tq3\t240\tevidence.tsv\t0\t\t\t\t"
                "0.0\t0.0\t0.0\tfalse\t0\t0\t0.000000\t0\t0\t0\t"
                "false\t0\tfalse\tno_hit\n"
                "manual\tq4\t360\tevidence.tsv\t3\tP4\tP4\tsp|P4|BAD\t"
                "70.0\t10.0\t60.0\tfalse\t3\t72\t0.200000\t24\t1\t24\t"
                "false\t1\ttrue\tdiscordant_hsps\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "q1\t300\ttruth_contained\t1.0\t0\t0\ttx1\t1.0\t1.0\n"
                "q2\t300\tuncontained\t0.5\t12\t0\ttx2\t0.4\t0.7\n"
                "q4\t360\tuncontained\t1.0\t0\t1\ttx4\t0.8\t1.0\n"
            )
            summary = root / "summary.tsv"
            records = root / "records.tsv"
            strata = root / "strata.tsv"
            gates = root / "gates.tsv"
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={swissprot_summary}",
                    "--out",
                    str(summary),
                    "--records-out",
                    str(records),
                    "--strata-out",
                    str(strata),
                    "--gate-summary-out",
                    str(gates),
                    "--gate-field",
                    "top_query_cover_fraction",
                    "--recommendation-out",
                    str(recommendations),
                    "--per-record",
                    f"sample={per_record}",
                    "--min-truth-supported-recall",
                    "1.0",
                    "--min-truth-uncontained-drop-rate",
                    "1.0",
                    "--min-truth-uncontained-total",
                    "2",
                ],
                check=True,
            )

            summary_rows = read_tsv(summary)
            self.assertEqual(len(summary_rows), 1)
            row = summary_rows[0]
            self.assertEqual(row["rows"], "4")
            self.assertEqual(row["records_with_hits"], "3")
            self.assertEqual(row["strong_unique_records"], "1")
            self.assertEqual(row["ambiguous_top_hit_records"], "1")
            self.assertEqual(row["discordant_hsps_records"], "1")
            self.assertEqual(row["no_hit_records"], "1")
            self.assertEqual(row["truth_evaluated_records"], "3")
            self.assertEqual(row["truth_supported_records"], "1")
            self.assertEqual(row["truth_uncontained_records"], "2")
            self.assertEqual(row["truth_uncontained_truth_kmer_supported_records"], "1")
            self.assertEqual(row["strong_unique_truth_supported_records"], "1")
            self.assertEqual(row["ambiguous_top_hit_truth_uncontained_records"], "1")
            self.assertEqual(row["discordant_hsps_truth_uncontained_records"], "1")
            self.assertEqual(row["top_query_cover_fraction_median"], "0.500000")

            record_rows = read_tsv(records)
            by_record = {record["record_id"]: record for record in record_rows}
            self.assertEqual(by_record["q1"]["truth_class"], "truth_supported")
            self.assertEqual(by_record["q2"]["truth_class"], "truth_uncontained")
            self.assertEqual(by_record["q3"]["truth_class"], "unknown")

            gate_rows = read_tsv(gates)
            gate_by_threshold = {row["threshold"]: row for row in gate_rows}
            self.assertEqual(gate_by_threshold["0.900000"]["truth_supported_kept"], "1")
            self.assertEqual(gate_by_threshold["0.900000"]["truth_uncontained_dropped"], "2")
            self.assertEqual(
                gate_by_threshold["0.900000"][
                    "truth_uncontained_truth_kmer_supported_dropped"
                ],
                "1",
            )

            recommendation_rows = read_tsv(recommendations)
            self.assertEqual(len(recommendation_rows), 1)
            recommendation = recommendation_rows[0]
            self.assertEqual(recommendation["recommended"], "true")
            self.assertEqual(recommendation["field"], "top_query_cover_fraction")
            self.assertEqual(recommendation["threshold"], "0.900000")
            self.assertEqual(recommendation["truth_supported_recall"], "1.000000")
            self.assertEqual(recommendation["truth_uncontained_drop_rate"], "1.000000")
            self.assertTrue(
                recommendation["compare_variant"].startswith(
                    "swissprot_replay_sample_top_query_cover_fraction_ge_0.900000"
                )
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-as-assembly",
                recommendation["compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-recommendations auto",
                recommendation["compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-guard-scope required-flanks",
                recommendation["compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-consistent-protein-frames",
                recommendation["compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-max-gap-aa 1",
                recommendation["compare_arg"],
            )
            self.assertIn("--compare-variant", recommendation["compare_variant_arg"])
            self.assertEqual(recommendation["panel_arg"], recommendation["compare_arg"])

            full_chase_summary = root / "summary.full_chase.tsv"
            full_chase_recommendations = root / "recommendations.full_chase.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={swissprot_summary}",
                    "--out",
                    str(full_chase_summary),
                    "--recommendation-out",
                    str(full_chase_recommendations),
                    "--gate-field",
                    "top_query_cover_fraction",
                    "--per-record",
                    f"sample={per_record}",
                    "--min-truth-supported-recall",
                    "1.0",
                    "--min-truth-uncontained-drop-rate",
                    "1.0",
                    "--min-truth-uncontained-total",
                    "2",
                    "--replay-compare-preset",
                    "full-chase",
                ],
                check=True,
            )
            full_chase = read_tsv(full_chase_recommendations)[0]
            self.assertTrue(
                full_chase["compare_variant"].startswith(
                    "swissprot_replay_full-chase_sample_"
                )
            )
            self.assertIn(
                "--mintx-component-preset degraded-recall-full-chase",
                full_chase["compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-dedupe-selected-contained",
                full_chase["compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-max-gap-aa 1",
                full_chase["compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-protein-coordinate-flank-order",
                full_chase["compare_arg"],
            )
            self.assertNotIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-flank-order-slack-aa",
                full_chase["compare_arg"],
            )
            self.assertEqual(full_chase["kept_hit_records"], "1")
            self.assertIn(
                "--mintx-component-preset degraded-recall-full-chase",
                full_chase["panel_arg"],
            )

            noisy_summary = root / "summary.full_chase_noisy.tsv"
            noisy_recommendations = root / "recommendations.full_chase_noisy.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={swissprot_summary}",
                    "--out",
                    str(noisy_summary),
                    "--recommendation-out",
                    str(noisy_recommendations),
                    "--gate-field",
                    "top_query_cover_fraction",
                    "--per-record",
                    f"sample={per_record}",
                    "--min-truth-supported-recall",
                    "1.0",
                    "--min-truth-uncontained-drop-rate",
                    "1.0",
                    "--min-truth-uncontained-total",
                    "2",
                    "--replay-compare-preset",
                    "full-chase-noisy",
                ],
                check=True,
            )
            full_chase_noisy = read_tsv(noisy_recommendations)[0]
            self.assertIn(
                "--mintx-component-preset degraded-recall-full-chase-noisy",
                full_chase_noisy["compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-max-gap-aa 3",
                full_chase_noisy["compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-protein-coordinate-flank-order",
                full_chase_noisy["compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-flank-order-slack-aa 1",
                full_chase_noisy["compare_arg"],
            )
            self.assertIn(
                "--mintx-swissprot-candidate-replay-dedupe-selected-contained",
                full_chase_noisy["compare_arg"],
            )

    def test_full_chase_recommendations_require_a_retained_protein_hit(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            swissprot_summary = root / "candidate_summary.tsv"
            swissprot_summary.write_text(
                "label\tquery_id\tquery_len\tevidence_path\thits\taccessions\t"
                "top_accession\ttop_subject\ttop_bitscore\tsecond_bitscore\t"
                "top_bitscore_margin\ttop_hit_ambiguous\ttop_hsps\t"
                "top_query_span_nt\ttop_query_cover_fraction\t"
                "top_subject_span_aa\ttop_subject_start\ttop_subject_end\t"
                "top_subject_monotonic\ttop_frame\ttop_frame_consistent\t"
                "protein_guidance_class\n"
                "read_terminal\trt_good\t100\tev.tsv\t0\t\t\t\t"
                "0.0\t0.0\t0.0\tfalse\t0\t0\t0.000000\t0\t0\t0\t"
                "false\t0\tfalse\tno_hit\n"
                "read_terminal\trt_bad\t100\tev.tsv\t0\t\t\t\t"
                "0.0\t0.0\t0.0\tfalse\t0\t0\t0.000000\t0\t0\t0\t"
                "false\t0\tfalse\tno_hit\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "rt_good\t100\ttruth_contained\t1.0\t0\t0\ttx1\t1.0\t1.0\n"
                "rt_bad\t100\tuncontained\t0.5\t12\t0\ttx2\t0.5\t0.7\n"
            )
            summary = root / "summary.tsv"
            gates = root / "gates.tsv"
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={swissprot_summary}",
                    "--out",
                    str(summary),
                    "--gate-summary-out",
                    str(gates),
                    "--recommendation-out",
                    str(recommendations),
                    "--per-record",
                    f"sample={per_record}",
                    "--min-truth-uncontained-total",
                    "1",
                    "--replay-compare-preset",
                    "full-chase",
                ],
                check=True,
            )

            self.assertEqual(read_tsv(gates)[0]["kept_hit_records"], "0")
            recommendation = read_tsv(recommendations)[0]
            self.assertEqual(recommendation["recommended"], "false")
            self.assertEqual(
                recommendation["reason"],
                "no gate passed recommendation floors",
            )

    def test_joins_read_terminal_records_and_recommends_less_equal_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            swissprot_summary = root / "candidate_summary.tsv"
            swissprot_summary.write_text(
                "label\tquery_id\tquery_len\tevidence_path\thits\taccessions\t"
                "top_accession\ttop_subject\ttop_bitscore\tsecond_bitscore\t"
                "top_bitscore_margin\ttop_hit_ambiguous\ttop_hsps\t"
                "top_query_span_nt\ttop_query_cover_fraction\t"
                "top_subject_span_aa\ttop_subject_start\ttop_subject_end\t"
                "top_subject_monotonic\ttop_frame\ttop_frame_consistent\t"
                "protein_guidance_class\n"
                "component_read_terminal_candidates\trt_good1\t100\tev.tsv\t0\t\t\t\t"
                "0.0\t0.0\t0.0\tfalse\t0\t0\t0.000000\t0\t0\t0\t"
                "false\t0\tfalse\tno_hit\n"
                "component_read_terminal_candidates\trt_good2\t100\tev.tsv\t0\t\t\t\t"
                "0.0\t0.0\t0.0\tfalse\t0\t0\t0.000000\t0\t0\t0\t"
                "false\t0\tfalse\tno_hit\n"
                "component_read_terminal_candidates\trt_bad\t100\tev.tsv\t0\t\t\t\t"
                "0.0\t0.0\t0.0\tfalse\t0\t0\t0.000000\t0\t0\t0\t"
                "false\t0\tfalse\tno_hit\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "rt_good1\t100\ttruth_contained\t1.0\t0\t0\ttx1\t1.0\t1.0\n"
                "rt_good2\t100\ttruth_contained\t1.0\t0\t0\ttx2\t1.0\t1.0\n"
                "rt_bad\t100\tuncontained\t0.9\t3\t0\ttx3\t0.5\t0.9\n"
            )
            read_terminal_records = root / "read_terminal.records.tsv"
            read_terminal_records.write_text(
                "candidate_id\tside\ttrimmed_extension_bases\tcompatible_support\t"
                "source_mean_cov\n"
                "rt_good1\tprefix\t8\t1\t12.0\n"
                "rt_good2\tsuffix\t12\t1\t10.0\n"
                "rt_bad\tsuffix\t26\t1\t11.0\n"
            )
            summary = root / "summary.tsv"
            records = root / "records.tsv"
            gates = root / "gates.tsv"
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"read_terminal={swissprot_summary}",
                    "--out",
                    str(summary),
                    "--records-out",
                    str(records),
                    "--gate-summary-out",
                    str(gates),
                    "--gate-field",
                    "read_terminal_suffix_trimmed_extension_bases:<=",
                    "--recommendation-out",
                    str(recommendations),
                    "--per-record",
                    f"read_terminal={per_record}",
                    "--read-terminal-records",
                    f"read_terminal={read_terminal_records}",
                    "--min-truth-supported-recall",
                    "1.0",
                    "--min-truth-uncontained-drop-rate",
                    "1.0",
                    "--min-truth-uncontained-total",
                    "1",
                ],
                check=True,
            )

            by_record = {row["record_id"]: row for row in read_tsv(records)}
            self.assertEqual(
                by_record["rt_good1"]["read_terminal_trimmed_extension_bases"],
                "8",
            )
            self.assertEqual(
                by_record["rt_good1"][
                    "read_terminal_prefix_trimmed_extension_bases"
                ],
                "8",
            )
            self.assertEqual(
                by_record["rt_good1"][
                    "read_terminal_suffix_trimmed_extension_bases"
                ],
                "0",
            )
            self.assertEqual(
                by_record["rt_good2"][
                    "read_terminal_suffix_trimmed_extension_bases"
                ],
                "12",
            )
            self.assertEqual(by_record["rt_bad"]["read_terminal_side"], "suffix")

            gate_rows = read_tsv(gates)
            gate_by_threshold = {row["threshold"]: row for row in gate_rows}
            self.assertEqual(gate_by_threshold["12.000000"]["direction"], "<=")
            self.assertEqual(
                gate_by_threshold["12.000000"]["truth_supported_kept"],
                "2",
            )
            self.assertEqual(
                gate_by_threshold["12.000000"]["truth_uncontained_dropped"],
                "1",
            )

            recommendation = read_tsv(recommendations)[0]
            self.assertEqual(recommendation["recommended"], "true")
            self.assertEqual(
                recommendation["field"],
                "read_terminal_suffix_trimmed_extension_bases",
            )
            self.assertEqual(recommendation["direction"], "<=")
            self.assertEqual(recommendation["threshold"], "12.000000")
            self.assertIn("_le_12.000000", recommendation["compare_variant"])

    def test_joins_mate_chain_records_for_full_status_gate_audits(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            swissprot_summary = root / "candidate_summary.tsv"
            swissprot_summary.write_text(
                "label\tquery_id\tquery_len\tevidence_path\thits\taccessions\t"
                "top_accession\ttop_subject\ttop_bitscore\tsecond_bitscore\t"
                "top_bitscore_margin\ttop_hit_ambiguous\ttop_hsps\t"
                "top_query_span_nt\ttop_query_cover_fraction\t"
                "top_subject_span_aa\ttop_subject_start\ttop_subject_end\t"
                "top_subject_monotonic\ttop_frame\ttop_frame_consistent\t"
                "protein_guidance_class\n"
                "full_status_mate_chains\tmc_full\t132\tev.tsv\t1\tP1\tP1\tsp|P1|FULL\t"
                "42.0\t0.0\t42.0\tfalse\t1\t120\t0.909091\t40\t1\t40\t"
                "true\t1\ttrue\tstrong_unique\n"
                "full_status_mate_chains\tmc_partial\t75\tev.tsv\t0\t\t\t\t"
                "0.0\t0.0\t0.0\tfalse\t0\t0\t0.000000\t0\t0\t0\t"
                "false\t0\tfalse\tno_hit\n"
            )
            per_record = root / "per_record.tsv"
            per_record.write_text(
                "record\tlength\tstatus\ttruth_kmer_precision\tnovel_kmers\t"
                "uncontained_truth_kmer_supported\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tbest_truth_record_kmer_fraction\n"
                "mc_full\t132\ttruth_contained\t1.0\t0\t0\ttx8\t0.9\t1.0\n"
                "mc_partial\t75\tuncontained\t0.5\t12\t0\ttx3\t0.2\t0.5\n"
            )
            mate_chains = root / "mate_chains.tsv"
            mate_chains.write_text(
                "output_id\tstatus\tlabel\tgene_id\ttranscripts\tguard_roles\t"
                "target_statuses\tsource_candidate_ids\tsource_candidate_count\t"
                "overlap_profile\tmin_overlap_bases\tsource_bases\tchain_bases\t"
                "compacted_bases\tsequence_md5\tselection_reason\n"
                "mc_full\tchained\tcycle381\ttx8\ttx8\t\tfull\tm1;m2\t2\t59\t59\t"
                "150\t132\t18\tabc\treciprocal_best_exact_overlap>=20\n"
                "mc_partial\tunchained\tcycle381\ttx3\ttx3\t\tpartial\tm3\t1\t\t0\t"
                "75\t75\t0\tdef\tno_selected_overlap\n"
            )
            summary = root / "summary.tsv"
            records = root / "records.tsv"
            gates = root / "gates.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"full_status_mate_chains={swissprot_summary}",
                    "--out",
                    str(summary),
                    "--records-out",
                    str(records),
                    "--gate-summary-out",
                    str(gates),
                    "--gate-field",
                    "mate_chain_chain_bases",
                    "--per-record",
                    f"full_status_mate_chains={per_record}",
                    "--mate-chain-records",
                    f"full_status_mate_chains={mate_chains}",
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["mate_chain_records"], "2")
            self.assertEqual(summary_row["mate_chain_full_status_records"], "1")

            by_record = {row["record_id"]: row for row in read_tsv(records)}
            self.assertEqual(by_record["mc_full"]["mate_chain_status"], "chained")
            self.assertEqual(by_record["mc_full"]["mate_chain_target_statuses"], "full")
            self.assertEqual(by_record["mc_full"]["mate_chain_full_status"], "true")
            self.assertEqual(by_record["mc_full"]["mate_chain_chain_bases"], "132")
            self.assertEqual(by_record["mc_partial"]["mate_chain_full_status"], "false")

            gate_by_threshold = {row["threshold"]: row for row in read_tsv(gates)}
            self.assertEqual(gate_by_threshold["132.000000"]["truth_supported_kept"], "1")
            self.assertEqual(
                gate_by_threshold["132.000000"]["truth_uncontained_dropped"],
                "1",
            )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
