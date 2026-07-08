#!/usr/bin/env python3
"""Tests for materialize_read_terminal_mate_union_rescue.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_read_terminal_mate_union_rescue.py")


class MaterializeReadTerminalMateUnionRescueTest(unittest.TestCase):
    def test_materializes_recommended_nonduplicate_rescue_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            recommendation = root / "rank1.tsv"
            assembly = root / "assembly.fa"
            out = root / "replay.fa"
            summary = root / "summary.tsv"
            selected_records = root / "selected.records.tsv"
            selected_candidates = root / "selected.candidates.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
                "safe_dup\tcomponent_one_ended_terminal_scan\tanchor\t"
                "anchor_union_candidate\tshared_prefix\t1\t4\t0.1\t"
                "improved\ttruth_supported\ttruth_contained\t8\t0\t0\n"
                "safe_new\tcomponent_one_ended_terminal_scan\tanchor\t"
                "anchor_union_candidate\tshared_suffix\t1\t2\t0.2\t"
                "unchanged\ttruth_uncontained\tuncontained\t10\t1\t50\n"
                "unsafe_new\tcomponent_one_ended_terminal_scan\tanchor\t"
                "anchor_union_candidate\tshared_suffix\t1\t2\t0.2\t"
                "unchanged\ttruth_uncontained\tuncontained\t10\t0\t0\n"
                "other_group\tsequence_after_max_shared\tanchor\t"
                "anchor_union_candidate\tshared_suffix\t1\t2\t0.2\t"
                "unchanged\ttruth_uncontained\tuncontained\t10\t1\t50\n"
                "too_divergent\tcomponent_one_ended_terminal_scan\tanchor\t"
                "anchor_union_candidate\tshared_suffix\t1\t6\t0.2\t"
                "unchanged\ttruth_uncontained\tuncontained\t10\t1\t50\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
                "safe_dup\tAAAACCCC\tanchor_union_candidate\n"
                "safe_new\tGGGGTTTTAA\tanchor_union_candidate\n"
                "unsafe_new\tTTTTAAAACC\tanchor_union_candidate\n"
                "other_group\tCCCCGGGGAA\tanchor_union_candidate\n"
                "too_divergent\tTTTTGGGGAA\tanchor_union_candidate\n"
            )
            recommendation.write_text(
                "group\trecommended\tmate_kind\talignment_mode\tcandidate_status\n"
                "all\ttrue\tcomponent_one_ended_terminal_scan\tanchor\t"
                "anchor_union_candidate\n"
            )
            assembly.write_text(">existing\nAAAACCCC\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--recommendation",
                    str(recommendation),
                    "--select-one-ended-branch-risk-rescue",
                    "--min-materialize-candidate-contains-extra-component-records",
                    "1",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-records-out",
                    str(selected_records),
                    "--selected-candidates-out",
                    str(selected_candidates),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_record_rows"], "3")
            self.assertEqual(summary_row["selected_candidate_rows"], "3")
            self.assertEqual(
                summary_row["materialize_status_counts"], "appended:1;skipped:2"
            )
            self.assertEqual(
                summary_row["materialize_reason_counts"],
                (
                    "candidate_contains_extra_component_records_below_min:1;"
                    "exact_duplicate:1;selected_nonduplicate:1"
                ),
            )
            self.assertEqual(summary_row["appended_records"], "1")
            self.assertEqual(summary_row["appended_bases"], "10")
            self.assertEqual(summary_row["skipped_exact_duplicate_candidates"], "1")
            self.assertEqual(summary_row["skipped_materialize_gate_candidates"], "1")
            self.assertEqual(summary_row["selected_candidate_truth_supported"], "1")
            self.assertEqual(summary_row["selected_candidate_truth_uncontained"], "2")
            self.assertEqual(summary_row["selected_truth_class_improved"], "1")
            self.assertEqual(summary_row["selected_coverage_improved"], "3")
            self.assertEqual(summary_row["appended_candidate_truth_supported"], "0")
            self.assertEqual(summary_row["appended_candidate_truth_uncontained"], "1")
            self.assertEqual(summary_row["appended_divergence_units_max"], "2.000000")

            selected = {row["candidate_id"]: row for row in read_tsv(selected_records)}
            self.assertEqual(selected["safe_dup"]["materialize_reason"], "exact_duplicate")
            self.assertEqual(selected["safe_new"]["materialize_status"], "appended")
            self.assertEqual(
                selected["unsafe_new"]["materialize_reason"],
                "candidate_contains_extra_component_records_below_min",
            )
            self.assertNotIn("other_group", selected)
            self.assertNotIn("too_divergent", selected)

            selected_candidate_ids = {
                row["candidate_id"] for row in read_tsv(selected_candidates)
            }
            self.assertEqual(selected_candidate_ids, {"safe_dup", "safe_new", "unsafe_new"})
            fasta = out.read_text()
            self.assertIn(">existing", fasta)
            self.assertIn(">mateunion_rescue|safe_new|", fasta)
            self.assertNotIn("unsafe_new", fasta)
            self.assertNotIn("other_group", fasta)

    def test_all_union_audit_reports_duplicate_and_gate_reasons(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            out = root / "replay.fa"
            summary = root / "summary.tsv"
            selected_records = root / "selected.records.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
                "union_dup\tcomponent_any_shared\tanchor\t"
                "anchor_union_candidate\tshared_suffix\t1\t4\t0.0\t"
                "unchanged\ttruth_uncontained\tuncontained\t8\t0\t0\n"
                "union_gate\tcomponent_any_shared\tanchor\t"
                "union_candidate\tshared_suffix\t1\t4\t0.0\t"
                "unchanged\ttruth_uncontained\tuncontained\t10\t0\t0\n"
                "missing\tcomponent_any_shared\tanchor\tmissing_mate\t"
                "missing_path\t0\t0\t0.0\tunchanged\ttruth_uncontained\t"
                "uncontained\t0\t0\t0\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
                "union_dup\tAAAACCCC\tanchor_union_candidate\n"
                "union_gate\tGGGGTTTTAA\tunion_candidate\n"
                "missing\t\tmissing_mate\n"
            )
            assembly.write_text(">existing\nAAAACCCC\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--min-materialize-candidate-contains-extra-component-records",
                    "1",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-records-out",
                    str(selected_records),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_record_rows"], "2")
            self.assertEqual(summary_row["selected_candidate_rows"], "2")
            self.assertEqual(summary_row["appended_records"], "0")
            self.assertEqual(summary_row["skipped_exact_duplicate_candidates"], "1")
            self.assertEqual(summary_row["skipped_materialize_gate_candidates"], "1")
            self.assertEqual(summary_row["materialize_status_counts"], "skipped:2")
            self.assertEqual(
                summary_row["materialize_reason_counts"],
                "candidate_contains_extra_component_records_below_min:1;exact_duplicate:1",
            )
            selected = {row["candidate_id"]: row for row in read_tsv(selected_records)}
            self.assertEqual(set(selected), {"union_dup", "union_gate"})
            self.assertEqual(
                selected["union_gate"]["materialize_reason"],
                "candidate_contains_extra_component_records_below_min",
            )

    def test_terminal_kmer_extension_can_reject_newly_contained_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
            )
            assembly.write_text(">short\nACGT\n>long\nTACGT\n")
            reads.write_text("@r1\nTACGT\n+\n!!!!!\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--terminal-kmer-extend-left",
                    str(reads),
                    "--terminal-kmer-extend-k",
                    "3",
                    "--terminal-kmer-extend-min-count",
                    "1",
                    "--terminal-kmer-extend-max-add-per-side",
                    "1",
                    "--terminal-kmer-extend-reject-new-contained-records",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_kmer_extend_records"], "1")
            self.assertEqual(
                summary_row["terminal_kmer_extend_rejected_new_contained_records"],
                "1",
            )
            self.assertEqual(
                summary_row["terminal_kmer_extend_rejected_new_contained_bases"],
                "2",
            )
            fasta = out.read_text()
            self.assertIn(">short\nACGT\n", fasta)
            self.assertNotIn(">short|terminal_kmer_extend", fasta)

    def test_terminal_kmer_extension_can_fallback_after_new_contained_reject(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
            )
            assembly.write_text(">core\nCCGG\n>long\nAACCGGTT\n")
            reads.write_text("@r1\nAACCGGTT\n+\n!!!!!!!!\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--terminal-kmer-extend-left",
                    str(reads),
                    "--terminal-kmer-extend-k",
                    "4",
                    "--terminal-kmer-extend-min-count",
                    "1",
                    "--terminal-kmer-extend-max-add-per-side",
                    "2",
                    "--terminal-kmer-extend-reject-new-contained-records",
                    "--terminal-kmer-extend-reject-fallback-max-add-per-side",
                    "1",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_kmer_extend_records"], "1")
            self.assertEqual(
                summary_row["terminal_kmer_extend_rejected_new_contained_records"],
                "0",
            )
            self.assertEqual(
                summary_row["terminal_kmer_extend_reject_fallback_records"],
                "1",
            )
            self.assertEqual(
                summary_row["terminal_kmer_extend_reject_fallback_bases"],
                "2",
            )
            fasta = out.read_text()
            self.assertIn(
                ">core|terminal_kmer_extend|k=4|min_count=1|prefix=1|suffix=1\nACCGGT\n",
                fasta,
            )
            self.assertIn(">long\nAACCGGTT\n", fasta)

    def test_terminal_kmer_extension_can_reject_high_overlap_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
            )
            assembly.write_text(">core\nCCGG\n>neighbor\nAACCGGAA\n")
            reads.write_text("@r1\nAACCGGTT\n+\n!!!!!!!!\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--terminal-kmer-extend-left",
                    str(reads),
                    "--terminal-kmer-extend-k",
                    "4",
                    "--terminal-kmer-extend-min-count",
                    "1",
                    "--terminal-kmer-extend-max-add-per-side",
                    "2",
                    "--terminal-kmer-extend-reject-high-overlap-fraction",
                    "0.75",
                    "--terminal-kmer-extend-reject-high-overlap-min-bases",
                    "6",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_kmer_extend_records"], "0")
            self.assertEqual(
                summary_row["terminal_kmer_extend_rejected_high_overlap_records"],
                "1",
            )
            self.assertEqual(
                summary_row["terminal_kmer_extend_rejected_high_overlap_bases"],
                "4",
            )
            fasta = out.read_text()
            self.assertIn(">core\nCCGG\n", fasta)
            self.assertNotIn(">core|terminal_kmer_extend", fasta)

    def test_terminal_kmer_extension_can_skip_short_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
            )
            assembly.write_text(">short\nACGT\n>long\nACGTACGT\n")
            reads.write_text("@r1\nTACGTACGTA\n+\n!!!!!!!!!!\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--terminal-kmer-extend-left",
                    str(reads),
                    "--terminal-kmer-extend-k",
                    "3",
                    "--terminal-kmer-extend-min-count",
                    "1",
                    "--terminal-kmer-extend-max-add-per-side",
                    "1",
                    "--terminal-kmer-extend-min-record-bases",
                    "6",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_kmer_extend_skipped_short_records"], "1")
            self.assertEqual(summary_row["terminal_kmer_extend_skipped_short_bases"], "4")
            self.assertEqual(summary_row["terminal_kmer_extend_min_record_bases"], "6")
            fasta = out.read_text()
            self.assertIn(">short\nACGT\n", fasta)
            self.assertNotIn(">short|terminal_kmer_extend", fasta)

    def test_component_record_gate_allows_source_mate_consolidation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            out = root / "replay.fa"
            summary = root / "summary.tsv"
            selected_records = root / "selected.records.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
                "pair_safe\tcomponent_all_scan\tanchor\t"
                "anchor_union_candidate\tdisjoint\t0\t0\t0.2\t"
                "unchanged\ttruth_supported\ttruth_contained\t10\t2\t0\t0\n"
                "single_skip\tcomponent_all_scan\tanchor\t"
                "anchor_union_candidate\tdisjoint\t0\t0\t0.1\t"
                "unchanged\ttruth_uncontained\tuncontained\t10\t1\t0\t0\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
                "pair_safe\tGGGGTTTTAA\tanchor_union_candidate\n"
                "single_skip\tTTTTAAAACC\tanchor_union_candidate\n"
            )
            assembly.write_text(">existing\nAAAACCCC\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--min-materialize-candidate-contains-component-records",
                    "2",
                    "--min-materialize-candidate-contains-extra-component-records",
                    "0",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-records-out",
                    str(selected_records),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_record_rows"], "2")
            self.assertEqual(summary_row["appended_records"], "1")
            self.assertEqual(summary_row["skipped_materialize_gate_candidates"], "1")
            self.assertEqual(
                summary_row["materialize_reason_counts"],
                "candidate_contains_component_records_below_min:1;selected_nonduplicate:1",
            )
            selected = {row["candidate_id"]: row for row in read_tsv(selected_records)}
            self.assertEqual(selected["pair_safe"]["materialize_status"], "appended")
            self.assertEqual(
                selected["single_skip"]["materialize_reason"],
                "candidate_contains_component_records_below_min",
            )
            fasta = out.read_text()
            self.assertIn(">mateunion_rescue|pair_safe|", fasta)
            self.assertNotIn("single_skip", fasta)

    def test_can_stitch_appended_candidates_by_exact_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
                "left\tcomponent_all_scan\tanchor\tanchor_union_candidate\t"
                "disjoint\t0\t0\t0.2\tunchanged\ttruth_supported\t"
                "truth_contained\t8\t2\t0\t0\n"
                "right\tcomponent_all_scan\tanchor\tanchor_union_candidate\t"
                "disjoint\t0\t0\t0.2\tunchanged\ttruth_supported\t"
                "truth_contained\t8\t2\t0\t0\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
                "left\tAAAACCCC\tanchor_union_candidate\n"
                "right\tCCCCGGGG\tanchor_union_candidate\n"
            )
            assembly.write_text(">existing\nTTTT\n>tail\nGGGGTTTT\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--min-materialize-candidate-contains-component-records",
                    "2",
                    "--min-materialize-candidate-contains-extra-component-records",
                    "0",
                    "--stitch-appended-candidates",
                    "--stitch-appended-candidates-min-overlap",
                    "4",
                    "--stitch-appended-candidates-with-assembly-records",
                    "--stitch-appended-candidates-with-assembly-records-min-overlap",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["appended_records"], "2")
            self.assertEqual(summary_row["stitched_candidate_records"], "1")
            self.assertEqual(summary_row["stitched_candidate_bases"], "12")
            self.assertEqual(summary_row["stitched_candidate_overlap_min"], "4")
            self.assertEqual(summary_row["stitched_candidate_overlap_max"], "4")
            self.assertEqual(summary_row["assembly_stitched_records"], "1")
            self.assertEqual(summary_row["assembly_stitched_bases"], "16")
            self.assertEqual(summary_row["assembly_stitched_overlap_min"], "4")
            self.assertEqual(summary_row["assembly_stitched_overlap_max"], "4")
            fasta = out.read_text()
            self.assertIn(">mateunion_rescue|left|", fasta)
            self.assertIn(">mateunion_rescue|right|", fasta)
            self.assertIn(">mateunion_rescue_stitch|left|right|overlap=4", fasta)
            self.assertIn(">mateunion_rescue_assembly_stitch|", fasta)
            self.assertIn("AAAACCCCGGGG", fasta)
            self.assertIn("AAAACCCCGGGGTTTT", fasta)

    def test_can_stitch_input_assembly_records_by_exact_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
            )
            candidates.write_text("candidate_id\tcandidate_sequence\tcandidate_status\n")
            assembly.write_text(">left\nAAAACCCC\n>right\nCCCCGGGG\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--stitch-input-assembly-records",
                    "--stitch-input-assembly-records-min-overlap",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["input_assembly_records"], "2")
            self.assertEqual(summary_row["input_assembly_stitched_records"], "1")
            self.assertEqual(summary_row["input_assembly_stitched_bases"], "12")
            self.assertEqual(summary_row["input_assembly_stitched_overlap_min"], "4")
            self.assertEqual(summary_row["input_assembly_stitched_overlap_max"], "4")
            fasta = out.read_text()
            self.assertIn(">left", fasta)
            self.assertIn(">right", fasta)
            self.assertIn(">mateunion_rescue_input_assembly_stitch|", fasta)
            self.assertIn("AAAACCCCGGGG", fasta)

    def test_can_stitch_input_assembly_to_guarded_read_terminal_candidates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            read_terminal_records = root / "read_terminal.records.tsv"
            assembly = root / "assembly.fa"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
            )
            candidates.write_text("candidate_id\tcandidate_sequence\tcandidate_status\n")
            read_terminal_records.write_text(
                "candidate_id\tstatus\trecord_idx\tside\tsource_mean_cov\t"
                "source_bridge_support_sum\tcandidate_sequence\n"
                "highcov\taccepted\t1\tprefix\t9.5\t0\tCCCCGGGG\n"
                "bridge\taccepted\t2\tprefix\t3.0\t2\tGGGGTTTT\n"
                "lowcov\taccepted\t3\tprefix\t3.0\t0\tTTTTAAAA\n"
                "rejected\tsupport_rejected\t4\tsuffix\t12.0\t0\tAAAAGGGG\n"
            )
            assembly.write_text(">left\nAAAACCCC\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--stitch-input-assembly-read-terminal-candidates",
                    str(read_terminal_records),
                    "--stitch-input-assembly-read-terminal-candidates-min-overlap",
                    "4",
                    "--stitch-input-assembly-read-terminal-candidates-min-source-mean-cov",
                    "9",
                    "--stitch-input-assembly-read-terminal-candidates-min-source-bridge-support-sum",
                    "1",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["read_terminal_stitch_candidate_records"], "2")
            self.assertEqual(summary_row["read_terminal_input_stitched_records"], "2")
            self.assertEqual(summary_row["read_terminal_input_stitched_bases"], "24")
            self.assertEqual(
                summary_row["read_terminal_input_stitched_overlap_min"], "4"
            )
            self.assertEqual(
                summary_row["read_terminal_input_stitched_overlap_max"], "4"
            )
            fasta = out.read_text()
            self.assertIn(">left", fasta)
            self.assertIn(">mateunion_rescue_read_terminal_input_stitch|", fasta)
            self.assertIn("AAAACCCCGGGG", fasta)
            self.assertIn("CCCCGGGGTTTT", fasta)
            self.assertNotIn("TTTTAAAA", fasta)
            self.assertNotIn("AAAAGGGG", fasta)

    def test_can_extend_output_records_with_unique_terminal_read_kmers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
            )
            candidates.write_text("candidate_id\tcandidate_sequence\tcandidate_status\n")
            assembly.write_text(">core\nAAACCC\n")
            reads.write_text(
                "@r1\nTAAACCCG\n+\nIIIIIIII\n"
                "@r2\nTAAACCCG\n+\nIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--terminal-kmer-extend-left",
                    str(reads),
                    "--terminal-kmer-extend-k",
                    "4",
                    "--terminal-kmer-extend-min-count",
                    "2",
                    "--terminal-kmer-extend-max-add-per-side",
                    "1",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_kmer_extend_records"], "1")
            self.assertEqual(summary_row["terminal_kmer_extend_prefix_bases"], "1")
            self.assertEqual(summary_row["terminal_kmer_extend_suffix_bases"], "1")
            self.assertEqual(summary_row["terminal_kmer_extend_total_bases"], "2")
            self.assertEqual(summary_row["terminal_kmer_extend_k"], "4")
            self.assertEqual(summary_row["terminal_kmer_extend_min_count"], "2")
            self.assertEqual(summary_row["terminal_kmer_extend_max_add_per_side"], "1")
            self.assertEqual(summary_row["terminal_kmer_extend_read_records"], "2")
            fasta = out.read_text()
            self.assertIn(">core|terminal_kmer_extend|k=4|min_count=2|", fasta)
            self.assertIn("TAAACCCG", fasta)

    def test_terminal_kmer_extension_can_append_both_sided_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
            )
            candidates.write_text("candidate_id\tcandidate_sequence\tcandidate_status\n")
            assembly.write_text(">core\nAAACCC\n>suffix_only\nAAACCG\n")
            reads.write_text(
                "@r1\nTAAACCCG\n+\nIIIIIIII\n"
                "@r2\nTAAACCCG\n+\nIIIIIIII\n"
                "@r3\nAAACCGT\n+\nIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--terminal-kmer-extend-left",
                    str(reads),
                    "--terminal-kmer-extend-k",
                    "4",
                    "--terminal-kmer-extend-min-count",
                    "2",
                    "--terminal-kmer-extend-max-add-per-side",
                    "1",
                    "--terminal-kmer-extend-append",
                    "--terminal-kmer-extend-require-both-sides",
                    "--terminal-kmer-extend-min-record-bases",
                    "6",
                    "--terminal-kmer-extend-min-total-add-bases",
                    "2",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_kmer_extend_records"], "1")
            self.assertEqual(summary_row["terminal_kmer_extend_min_total_add_bases"], "2")
            fasta = out.read_text()
            self.assertIn(">core\nAAACCC\n", fasta)
            self.assertIn(">core|terminal_kmer_extend|k=4|min_count=2|", fasta)
            self.assertIn("TAAACCCG", fasta)
            self.assertIn(">suffix_only\nAAACCG\n", fasta)
            self.assertNotIn(">suffix_only|terminal_kmer_extend", fasta)

    def test_terminal_kmer_extension_can_filter_small_total_additions(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
            )
            candidates.write_text("candidate_id\tcandidate_sequence\tcandidate_status\n")
            assembly.write_text(">core\nAAACCC\n")
            reads.write_text(
                "@r1\nTAAACCCG\n+\nIIIIIIII\n"
                "@r2\nTAAACCCG\n+\nIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--terminal-kmer-extend-left",
                    str(reads),
                    "--terminal-kmer-extend-k",
                    "4",
                    "--terminal-kmer-extend-min-count",
                    "2",
                    "--terminal-kmer-extend-max-add-per-side",
                    "1",
                    "--terminal-kmer-extend-append",
                    "--terminal-kmer-extend-min-total-add-bases",
                    "3",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_kmer_extend_records"], "0")
            self.assertEqual(
                summary_row["terminal_kmer_extend_total_add_filtered_records"],
                "1",
            )
            self.assertEqual(
                summary_row["terminal_kmer_extend_total_add_filtered_bases"],
                "2",
            )
            self.assertNotIn("|terminal_kmer_extend|", out.read_text())

    def test_can_drop_records_contained_by_terminal_kmer_extensions(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
            )
            candidates.write_text("candidate_id\tcandidate_sequence\tcandidate_status\n")
            assembly.write_text(">core\nAAACCC\n>contained_elsewhere\nAAC\n")
            reads.write_text(
                "@r1\nTAAACCCG\n+\nIIIIIIII\n"
                "@r2\nTAAACCCG\n+\nIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--terminal-kmer-extend-left",
                    str(reads),
                    "--terminal-kmer-extend-k",
                    "4",
                    "--terminal-kmer-extend-min-count",
                    "2",
                    "--terminal-kmer-extend-max-add-per-side",
                    "1",
                    "--terminal-kmer-extend-append",
                    "--terminal-kmer-extend-require-both-sides",
                    "--terminal-kmer-extend-min-record-bases",
                    "6",
                    "--terminal-kmer-extend-min-total-add-bases",
                    "2",
                    "--drop-terminal-kmer-contained-output-records",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_kmer_extend_records"], "1")
            self.assertEqual(
                summary_row["terminal_kmer_contained_output_pruned_records"], "1"
            )
            self.assertEqual(
                summary_row["terminal_kmer_contained_output_pruned_bases"], "6"
            )
            fasta = out.read_text()
            self.assertNotIn(">core\nAAACCC\n", fasta)
            self.assertIn(">core|terminal_kmer_extend|k=4|min_count=2|", fasta)
            self.assertIn(">contained_elsewhere\nAAC\n", fasta)

    def test_can_drop_path_overlap_alternative_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
            )
            candidates.write_text("candidate_id\tcandidate_sequence\tcandidate_status\n")
            shared_path = ",".join(f"MinTx_u{i}" for i in range(1, 10))
            weak_path = f"{shared_path},MinTx_u10"
            strong_path = f"{shared_path},MinTx_u11"
            weak_long_path = ",".join(f"MinTx_u{i}" for i in range(21, 31))
            longer_lower_support_path = (
                ",".join(f"MinTx_u{i}" for i in range(21, 30)) + ",MinTx_u31"
            )
            weak_near_path = ",".join(f"MinTx_u{i}" for i in range(41, 51))
            near_lower_support_path = (
                ",".join(f"MinTx_u{i}" for i in range(41, 50)) + ",MinTx_u51"
            )
            source_sink_path = f"source_sink_selected_tail_prefix:candidate=1|{weak_path}"
            stronger_source_sink_path = (
                f"source_sink_selected_tail_prefix:candidate=2|{strong_path}"
            )
            assembly.write_text(
                "\n".join(
                    [
                        (
                            ">weak len=1000 unitigs=10 bridge_support_sum=100 "
                            f"mean_cov=20.0 path={weak_path}"
                        ),
                        "A" * 1000,
                        (
                            ">strong len=950 unitigs=10 bridge_support_sum=110 "
                            f"mean_cov=21.0 path={strong_path}"
                        ),
                        "C" * 950,
                        (
                            ">weak_long_keep len=1000 unitigs=10 "
                            "bridge_support_sum=100 mean_cov=20.0 "
                            f"path={weak_long_path}"
                        ),
                        "G" * 1000,
                        (
                            ">longer_lower_support len=1085 unitigs=10 "
                            "bridge_support_sum=99 mean_cov=19.9 "
                            f"path={longer_lower_support_path}"
                        ),
                        "T" * 1085,
                        (
                            ">weak_near_drop len=1000 unitigs=10 "
                            "bridge_support_sum=100 mean_cov=20.0 "
                            f"path={weak_near_path}"
                        ),
                        "G" * 1000,
                        (
                            ">near_lower_support len=1036 unitigs=10 "
                            "bridge_support_sum=99 mean_cov=19.9 "
                            f"path={near_lower_support_path}"
                        ),
                        "T" * 1036,
                        (
                            ">source_sink_keep len=1000 unitigs=10 "
                            "bridge_support_sum=100 "
                            f"mean_cov=20.0 path={source_sink_path}"
                        ),
                        "A" * 1000,
                        (
                            ">source_sink_alt len=950 unitigs=10 "
                            "bridge_support_sum=120 "
                            f"mean_cov=22.0 path={stronger_source_sink_path}"
                        ),
                        "C" * 950,
                        "",
                    ]
                )
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--drop-path-overlap-alternative-output-records",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["path_overlap_alternative_output_pruned_records"], "2"
            )
            self.assertEqual(
                summary_row["path_overlap_alternative_output_pruned_bases"], "2000"
            )
            fasta = out.read_text()
            self.assertNotIn(">weak ", fasta)
            self.assertIn(">strong ", fasta)
            self.assertIn(">weak_long_keep ", fasta)
            self.assertIn(">longer_lower_support ", fasta)
            self.assertNotIn(">weak_near_drop ", fasta)
            self.assertIn(">near_lower_support ", fasta)
            self.assertIn(">source_sink_keep ", fasta)
            self.assertIn(">source_sink_alt ", fasta)

    def test_can_drop_tail_alternative_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
            )
            candidates.write_text("candidate_id\tcandidate_sequence\tcandidate_status\n")
            shared_source_sink = ",".join(f"MinTx_u{i}" for i in range(1, 11))
            longer_source_sink = f"{shared_source_sink},MinTx_u11"
            shorter_source_sink = f"{shared_source_sink},MinTx_u12"
            low_tail = "MinTx_u21,MinTx_u22,MinTx_u23,MinTx_u24"
            longer_low_tail = "MinTx_u21,MinTx_u22,MinTx_u23,MinTx_u25"
            assembly.write_text(
                "\n".join(
                    [
                        (
                            ">source_sink_long_keep len=1326 unitigs=11 "
                            "bridge_support_sum=547 mean_cov=39.10 "
                            "path=source_sink_selected_tail_prefix:candidate=1,"
                            f"bases=5|{longer_source_sink}|read_terminal_prefix=5"
                        ),
                        "A" * 1326,
                        (
                            ">source_sink_short_drop len=1233 unitigs=11 "
                            "bridge_support_sum=681 mean_cov=41.70 "
                            "path=source_sink_selected_tail_prefix:candidate=2,"
                            f"bases=5|{shorter_source_sink}|read_terminal_prefix=5"
                        ),
                        "C" * 1233,
                        (
                            ">low_tail_drop len=1216 unitigs=4 "
                            "bridge_support_sum=61 mean_cov=18.95 "
                            f"path={low_tail}|read_terminal_prefix=1"
                        ),
                        "G" * 1216,
                        (
                            ">low_tail_long_keep len=1325 unitigs=4 "
                            "bridge_support_sum=64 mean_cov=19.02 "
                            f"path={longer_low_tail}|read_terminal_prefix=1"
                        ),
                        "T" * 1325,
                        "",
                    ]
                )
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--drop-tail-alternative-output-records",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["tail_alternative_output_pruned_records"], "2"
            )
            self.assertEqual(
                summary_row["tail_alternative_output_pruned_bases"],
                str(1233 + 1216),
            )
            fasta = out.read_text()
            self.assertIn(">source_sink_long_keep ", fasta)
            self.assertNotIn(">source_sink_short_drop ", fasta)
            self.assertNotIn(">low_tail_drop ", fasta)
            self.assertIn(">low_tail_long_keep ", fasta)

    def test_terminal_kmer_extension_defaults_use_shorter_k_and_wider_cap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
            )
            candidates.write_text("candidate_id\tcandidate_sequence\tcandidate_status\n")
            assembly.write_text(">core\nAAACCC\n")
            reads.write_text(
                "@r1\nTAAACCCG\n+\nIIIIIIII\n"
                "@r2\nTAAACCCG\n+\nIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--terminal-kmer-extend-left",
                    str(reads),
                    "--terminal-kmer-extend-min-count",
                    "2",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_kmer_extend_k"], "17")
            self.assertEqual(summary_row["terminal_kmer_extend_max_add_per_side"], "80")
            self.assertEqual(summary_row["terminal_kmer_extend_total_bases"], "0")

    def test_can_restitch_after_terminal_kmer_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
            )
            candidates.write_text("candidate_id\tcandidate_sequence\tcandidate_status\n")
            assembly.write_text(">left\nAAAACCC\n>right\nCCCGGG\n")
            reads.write_text(
                "@r1\nTTAAAACCCGGGTT\n+\nIIIIIIIIIIIIII\n"
                "@r2\nTTAAAACCCGGGTT\n+\nIIIIIIIIIIIIII\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--terminal-kmer-extend-left",
                    str(reads),
                    "--terminal-kmer-extend-k",
                    "4",
                    "--terminal-kmer-extend-min-count",
                    "2",
                    "--terminal-kmer-extend-max-add-per-side",
                    "1",
                    "--terminal-kmer-restitch-records",
                    "--terminal-kmer-restitch-min-overlap",
                    "4",
                    "--terminal-kmer-restitch-extend-records",
                    "--terminal-kmer-restitch-extend-max-add-per-side",
                    "1",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_kmer_restitch_records"], "1")
            self.assertEqual(summary_row["terminal_kmer_restitch_bases"], "12")
            self.assertEqual(summary_row["terminal_kmer_restitch_overlap_min"], "5")
            self.assertEqual(summary_row["terminal_kmer_restitch_overlap_max"], "5")
            self.assertEqual(summary_row["terminal_kmer_restitch_min_overlap"], "4")
            self.assertEqual(summary_row["terminal_kmer_restitch_extend_records"], "1")
            self.assertEqual(
                summary_row["terminal_kmer_restitch_extend_total_bases"], "1"
            )
            self.assertEqual(
                summary_row["terminal_kmer_restitch_extend_max_add_per_side"], "1"
            )
            fasta = out.read_text()
            self.assertIn(">mateunion_rescue_terminal_kmer_restitch_", fasta)
            self.assertIn("|terminal_kmer_extend|k=4|min_count=2|", fasta)
            self.assertIn("AAAACCCGGGTT", fasta)

    def test_can_drop_contained_output_records_after_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "candidate_bases\n"
                "short\tcomponent_all_scan\tanchor\tunion_candidate\t5\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
                "short\tAACCC\tunion_candidate\n"
            )
            assembly.write_text(">long\nTTAAAACCCGGGTT\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--drop-contained-output-records",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["appended_records"], "1")
            self.assertEqual(summary_row["contained_output_pruned_records"], "1")
            self.assertEqual(summary_row["contained_output_pruned_bases"], "5")
            self.assertEqual(summary_row["replay_records"], "1")
            fasta = out.read_text()
            self.assertIn(">long", fasta)
            self.assertNotIn(">mateunion_rescue_", fasta)

    def test_can_limit_contained_output_drop_by_record_length(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "candidate_bases\n"
                "short\tcomponent_all_scan\tanchor\tunion_candidate\t5\n"
                "long\tcomponent_all_scan\tanchor\tunion_candidate\t12\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
                "short\tAACCC\tunion_candidate\n"
                "long\tTTAAAACCCGGG\tunion_candidate\n"
            )
            assembly.write_text(">container\nGGTTAAAACCCGGGAA\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--drop-contained-output-records",
                    "--drop-contained-output-records-min-bases",
                    "10",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["appended_records"], "2")
            self.assertEqual(summary_row["contained_output_pruned_records"], "1")
            self.assertEqual(summary_row["contained_output_pruned_bases"], "12")
            fasta = out.read_text()
            self.assertIn(">mateunion_rescue|short", fasta)
            self.assertNotIn(">mateunion_rescue|long", fasta)

    def test_can_drop_same_length_near_duplicate_output_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "candidate_bases\n"
                "keep\tcomponent_all_scan\tanchor\tunion_candidate\t12\n"
                "near\tcomponent_all_scan\tanchor\tunion_candidate\t12\n"
                "short\tcomponent_all_scan\tanchor\tunion_candidate\t6\n"
                "different_length\tcomponent_all_scan\tanchor\tunion_candidate\t13\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
                "keep\tAAAACCCCGGGG\tunion_candidate\n"
                "near\tAAAACCCCGGGA\tunion_candidate\n"
                "short\tTTTTTA\tunion_candidate\n"
                "different_length\tAAAACCCCGGGGA\tunion_candidate\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--select-all-union-candidates",
                    "--drop-near-duplicate-output-records-max-diffs",
                    "1",
                    "--drop-near-duplicate-output-records-min-bases",
                    "10",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["near_duplicate_output_pruned_records"], "1")
            self.assertEqual(summary_row["near_duplicate_output_pruned_bases"], "12")
            self.assertEqual(summary_row["near_duplicate_output_max_diffs"], "1")
            self.assertEqual(summary_row["near_duplicate_output_min_bases"], "10")
            fasta = out.read_text()
            self.assertIn(">mateunion_rescue|keep", fasta)
            self.assertNotIn(">mateunion_rescue|near", fasta)
            self.assertIn(">mateunion_rescue|short", fasta)
            self.assertIn(">mateunion_rescue|different_length", fasta)

    def test_can_drop_contained_rich_replay_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "candidate_bases\n"
                "rich\tcomponent_all_scan\tanchor\tunion_candidate\t10\n"
                "extension\tcomponent_all_scan\tanchor\tunion_candidate\t12\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
                "rich\tAAAACCCCGG\tunion_candidate\n"
                "extension\tAAAACCCCGGTT\tunion_candidate\n"
            )
            assembly.write_text(">anchor\nAAAACCCC\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--drop-contained-rich-replay-records-min-contained-fraction",
                    "0.8",
                    "--drop-contained-rich-replay-records-min-bases",
                    "10",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["contained_rich_replay_pruned_records"], "1")
            self.assertEqual(summary_row["contained_rich_replay_pruned_bases"], "10")
            self.assertEqual(
                summary_row["contained_rich_replay_min_contained_fraction"], "0.8"
            )
            self.assertEqual(summary_row["contained_rich_replay_min_bases"], "10")
            fasta = out.read_text()
            self.assertIn(">anchor", fasta)
            self.assertNotIn(">mateunion_rescue|rich", fasta)
            self.assertIn(">mateunion_rescue|extension", fasta)

    def test_can_stitch_appended_candidates_to_extra_assembly_targets(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            candidates = root / "candidates.tsv"
            assembly = root / "assembly.fa"
            extra_assembly = root / "component_paths.fa"
            out = root / "replay.fa"
            summary = root / "summary.tsv"

            records.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "path_relation\tpath_one_ended_branch_risk\t"
                "path_one_ended_divergence_units\tcoverage_delta\t"
                "truth_class_delta\tcandidate_truth_class\tcandidate_truth_status\t"
                "candidate_bases\tcandidate_contains_component_records\t"
                "candidate_contains_extra_component_records\t"
                "candidate_contains_extra_anchor_score\n"
                "left\tcomponent_all_scan\tanchor\tanchor_union_candidate\t"
                "disjoint\t0\t0\t0.2\tunchanged\ttruth_supported\t"
                "truth_contained\t8\t2\t0\t0\n"
                "right\tcomponent_all_scan\tanchor\tanchor_union_candidate\t"
                "disjoint\t0\t0\t0.2\tunchanged\ttruth_supported\t"
                "truth_contained\t8\t2\t0\t0\n"
            )
            candidates.write_text(
                "candidate_id\tcandidate_sequence\tcandidate_status\n"
                "left\tAAAACCCC\tanchor_union_candidate\n"
                "right\tCCCCGGGG\tanchor_union_candidate\n"
            )
            assembly.write_text(">existing\nTTTT\n")
            extra_assembly.write_text(">tail\nGGGGTTTT\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--candidates",
                    str(candidates),
                    "--assembly",
                    str(assembly),
                    "--select-all-union-candidates",
                    "--min-materialize-candidate-contains-component-records",
                    "2",
                    "--min-materialize-candidate-contains-extra-component-records",
                    "0",
                    "--stitch-appended-candidates",
                    "--stitch-appended-candidates-min-overlap",
                    "4",
                    "--stitch-appended-candidates-with-assembly-records",
                    "--stitch-appended-candidates-with-assembly-records-min-overlap",
                    "4",
                    "--stitch-appended-candidates-extra-assembly",
                    str(extra_assembly),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["input_assembly_records"], "1")
            self.assertEqual(summary_row["assembly_stitch_target_records"], "2")
            self.assertEqual(summary_row["assembly_stitch_extra_target_records"], "1")
            self.assertEqual(summary_row["assembly_stitched_records"], "1")
            self.assertEqual(summary_row["assembly_stitched_bases"], "16")
            fasta = out.read_text()
            self.assertIn(">existing", fasta)
            self.assertNotIn(">tail", fasta)
            self.assertIn(">mateunion_rescue_assembly_stitch|", fasta)
            self.assertIn("AAAACCCCGGGGTTTT", fasta)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
