#!/usr/bin/env python3
"""Tests for compare.py read-terminal candidate summary helpers."""

from __future__ import annotations

import argparse
import csv
import gzip
import tempfile
import unittest
from pathlib import Path

from bench import compare


class CompareReadTerminalCandidateSummaryTest(unittest.TestCase):
    def test_summary_request_enables_auto_candidate_tsv_output(self) -> None:
        args = argparse.Namespace(
            mintx_component_read_terminal_candidates=None,
            mintx_component_read_terminal_candidate_summary="auto",
            mintx_component_read_terminal_support_rejected_replay=None,
        )

        self.assertEqual(
            compare.mintx_component_read_terminal_candidate_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_read_terminal_candidates_args(
                compare.mintx_component_read_terminal_candidate_output_value(args),
                Path("out"),
                "mintx",
            ),
            [
                "--component-read-terminal-candidates",
                "out/mintx.component_read_terminal_candidates.tsv",
            ],
        )

    def test_support_rejected_replay_request_enables_required_sidecars(self) -> None:
        args = argparse.Namespace(
            mintx_component_read_terminal_candidates=None,
            mintx_component_read_terminal_candidate_summary=None,
            mintx_component_read_terminal_support_rejected_replay="auto",
            mintx_component_source_sink_candidates=None,
            mintx_component_source_sink_candidate_records=None,
            mintx_component_boundary_join_candidates=None,
            mintx_component_boundary_join_candidate_sweep=None,
        )

        self.assertEqual(
            compare.mintx_component_read_terminal_candidate_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_read_terminal_candidate_summary_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_boundary_join_candidate_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_boundary_join_candidate_sweep_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_source_sink_candidate_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_source_sink_candidates_args(
                compare.mintx_component_source_sink_candidate_output_value(args),
                Path("out"),
                "mintx",
            ),
            [
                "--component-source-sink-candidates",
                "out/mintx.source_sink_candidates.fa",
            ],
        )
        self.assertEqual(
            compare.mintx_component_source_sink_candidate_records_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_source_sink_candidate_records_args(
                compare.mintx_component_source_sink_candidate_records_output_value(args),
                Path("out"),
                "mintx",
            ),
            [
                "--component-source-sink-candidate-records",
                "out/mintx.source_sink_candidates.records.tsv",
            ],
        )

    def test_partial_target_filter_skips_when_explicit_filter_is_set(self) -> None:
        args = argparse.Namespace(
            mintx_component_read_terminal_support_rejected_replay_candidate_filter_from_partial_targets="auto",
            mintx_component_read_terminal_support_rejected_replay_candidate_filter_tsv="manual.tsv",
            truth="truth.fa",
            eval_k=None,
            k=31,
        )

        result = compare.run_support_rejected_partial_target_filter(
            args,
            Path("out"),
            Path("component.fa"),
            Path("records.tsv"),
            Path("baseline.eval.tsv"),
            Path("baseline.per_transcript.tsv"),
            Path("replay.log"),
        )

        self.assertEqual(
            result[
                "read_terminal_support_rejected_replay_partial_target_filter_status"
            ],
            "skipped_explicit_filter",
        )

    def test_partial_target_filter_requires_truth(self) -> None:
        args = argparse.Namespace(
            mintx_component_read_terminal_support_rejected_replay_candidate_filter_from_partial_targets="auto",
            mintx_component_read_terminal_support_rejected_replay_candidate_filter_tsv=None,
            truth=None,
            eval_k=None,
            k=31,
        )

        result = compare.run_support_rejected_partial_target_filter(
            args,
            Path("out"),
            Path("component.fa"),
            Path("records.tsv"),
            Path("baseline.eval.tsv"),
            Path("baseline.per_transcript.tsv"),
            Path("replay.log"),
        )

        self.assertEqual(
            result[
                "read_terminal_support_rejected_replay_partial_target_filter_status"
            ],
            "missing_truth",
        )

    def test_partial_target_filter_relation_prune_keeps_only_source_extensions(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">rec0 path=stale\nGGGG\n"
                ">rec1 path=source|rank=1\nAAACCC\n"
            )
            records = root / "records.tsv"
            write_tsv(
                records,
                [
                    {
                        "candidate_id": "keep_suffix",
                        "record_idx": "0",
                        "record_path": "source|rank=1",
                        "component_id": "c1",
                        "side": "suffix",
                        "status": "support_rejected",
                        "compatible_support": "2",
                        "trimmed_extension_bases": "3",
                        "extension_bases": "3",
                        "candidate_sequence": "AAACCCTTT",
                    },
                    {
                        "candidate_id": "drop_contained",
                        "record_idx": "1",
                        "record_path": "source|rank=1",
                        "component_id": "c1",
                        "side": "suffix",
                        "status": "support_rejected",
                        "compatible_support": "2",
                        "trimmed_extension_bases": "3",
                        "extension_bases": "3",
                        "candidate_sequence": "AAAC",
                    },
                ],
            )
            filter_path = root / "filter.tsv"
            write_tsv(
                filter_path,
                [
                    {
                        "candidate_id": "keep_suffix",
                        "record_idx": "0",
                        "record_path": "source|rank=1",
                        "component_id": "c1",
                        "side": "suffix",
                        "status": "support_rejected",
                        "compatible_support": "2",
                        "trimmed_extension_bases": "3",
                        "extension_bases": "3",
                    },
                    {
                        "candidate_id": "drop_contained",
                        "record_idx": "1",
                        "record_path": "source|rank=1",
                        "component_id": "c1",
                        "side": "suffix",
                        "status": "support_rejected",
                        "compatible_support": "2",
                        "trimmed_extension_bases": "3",
                        "extension_bases": "3",
                    },
                ],
            )

            result = compare.prune_support_rejected_partial_target_filter_by_relation(
                filter_path,
                records,
                component,
                resolve_by_path=True,
            )

            kept = read_tsv(filter_path)
            audit = read_tsv(filter_path.with_suffix(".relation_audit.tsv"))
            self.assertEqual(result["raw_rows"], "2")
            self.assertEqual(result["relation_kept_rows"], "1")
            self.assertEqual(result["relation_pruned_rows"], "1")
            self.assertEqual(kept[0]["candidate_id"], "keep_suffix")
            self.assertEqual(
                kept[0]["replay_candidate_sequence_relation"],
                "suffix_added",
            )
            self.assertEqual(kept[0]["replay_candidate_sequence_added_bases"], "3")
            self.assertEqual(kept[0]["replay_source_resolution"], "path_exact")
            self.assertEqual(len(audit), 2)
            self.assertIn(
                "candidate_contained_by_source:1",
                result["relation_counts"],
            )

    def test_source_sink_terminal_tail_replay_request_enables_required_sidecars(
        self,
    ) -> None:
        args = argparse.Namespace(
            mintx_component_read_terminal_support_rejected_replay=None,
            mintx_source_sink_terminal_tail_replay="auto",
            mintx_component_source_sink_candidates=None,
            mintx_component_source_sink_candidate_records=None,
        )

        self.assertEqual(
            compare.mintx_component_source_sink_candidate_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_component_source_sink_candidate_records_output_value(args),
            "auto",
        )
        self.assertEqual(
            compare.mintx_source_sink_terminal_tail_replay_path("auto", Path("out"), "mintx"),
            Path("out/mintx.source_sink_terminal_tail_replay.fa"),
        )

    def test_run_source_sink_candidate_eval_with_truth(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "mintx.source_sink_candidates.fa"
            candidates.write_text(">cand1\nAAACCC\n")
            component_fasta = root / "mintx.component_paths.fa"
            component_fasta.write_text(">comp1 len=10\nTTAAACCCGG\n>comp2 len=10\nTTCCCGGGAA\n")
            records = root / "mintx.source_sink_candidates.records.tsv"
            records.write_text(
                "candidate_idx\tcomponent_id\tstatus\tterminal_supported\t"
                "source_terminal_supported\tsink_terminal_supported\t"
                "terminal_graph_fill\tstrict_edge_supported\tselected_similar\t"
                "sequence_bases\tsequence\n"
                "0\t0\tselected_similar\ttrue\ttrue\ttrue\tfalse\ttrue\ttrue\t6\tAAACCC\n"
                "1\t0\tpair_rejected\tfalse\ttrue\tfalse\tfalse\tfalse\tfalse\t6\tGGGTTT\n"
                "2\t0\tpair_rescued\ttrue\ttrue\ttrue\tfalse\ttrue\tfalse\t6\tCCCGGG\n"
            )
            truth = root / "truth.fa"
            truth.write_text(">truth1\nAAACCC\n")
            args = argparse.Namespace(
                mintx_component_source_sink_candidates="auto",
                mintx_component_source_sink_candidate_records="auto",
                mintx_component_read_terminal_support_rejected_replay=None,
                truth=str(truth),
                eval_k=3,
                k=3,
            )

            result = compare.run_source_sink_candidate_eval(args, root)

            self.assertEqual(result["source_sink_candidate_status"], "ok")
            self.assertEqual(result["source_sink_candidate_records_status"], "ok")
            self.assertEqual(result["source_sink_candidate_records_rows"], "3")
            self.assertEqual(result["source_sink_candidate_records_selected_similar"], "1")
            self.assertEqual(result["source_sink_candidate_records_pair_rejected"], "1")
            self.assertEqual(result["source_sink_candidate_records_pair_rescued"], "1")
            self.assertEqual(result["source_sink_candidate_records_selected_similar_true"], "1")
            self.assertEqual(
                result["source_sink_candidate_records_component_relation_status"], "ok"
            )
            self.assertEqual(result["source_sink_candidate_records_with_sequence"], "3")
            self.assertEqual(
                result["source_sink_candidate_records_contained_by_component_records"], "2"
            )
            self.assertEqual(
                result[
                    "source_sink_candidate_records_pair_rescued_contained_by_component_records"
                ],
                "1",
            )
            self.assertEqual(
                result["source_sink_candidate_records_pair_rescued_candidate_only_bases"],
                "0",
            )
            self.assertEqual(
                result["source_sink_candidate_records_pair_rescued_component_only_bases"],
                "4",
            )
            self.assertEqual(
                result[
                    "source_sink_candidate_records_pair_rescued_component_longer_candidate_records"
                ],
                "1",
            )
            self.assertEqual(result["source_sink_candidate_eval_status"], "ok")
            self.assertEqual(result["source_sink_candidate_assembly_records"], "1")
            self.assertEqual(result["source_sink_candidate_eval_full_transcript_recall"], "1.0")
            self.assertTrue(Path(result["source_sink_candidate_per_record"]).exists())
            self.assertTrue(
                Path(result["source_sink_candidate_records_component_relation"]).exists()
            )
            relation_rows = list(
                csv.DictReader(
                    Path(result["source_sink_candidate_records_component_relation"]).open(),
                    delimiter="\t",
                )
            )
            pair_rescued = next(row for row in relation_rows if row["status"] == "pair_rescued")
            self.assertEqual(pair_rescued["candidate_only_bases"], "0")
            self.assertEqual(pair_rescued["component_only_bases"], "4")
            self.assertEqual(pair_rescued["candidate_length_delta_bases"], "-4")

    def test_source_sink_relation_reports_terminal_restore_tail_opportunities(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component_fasta = root / "mintx.component_paths.fa"
            component_fasta.write_text(">comp1 len=6\nAAACCC\n>comp2 len=6\nGGGTTT\n")
            rows = [
                {
                    "candidate_idx": "0",
                    "component_id": "0",
                    "status": "pair_rescued",
                    "path": "a",
                    "sequence": "AAACCCGG",
                },
                {
                    "candidate_idx": "1",
                    "component_id": "0",
                    "status": "pair_rescued",
                    "path": "b",
                    "sequence": "AAACCCTTT",
                },
                {
                    "candidate_idx": "2",
                    "component_id": "1",
                    "status": "terminal_supported",
                    "path": "c",
                    "sequence": "CCCGGGTTT",
                },
            ]
            relation_out = root / "relations.tsv"
            handoff_out = root / "terminal_tail_handoff.tsv"

            result = compare.source_sink_candidate_component_relation_metrics(
                rows,
                component_fasta,
                relation_out,
                handoff_out,
                k=3,
            )

            self.assertEqual(result["source_sink_candidate_records_component_relation_k"], "3")
            self.assertEqual(
                result["source_sink_candidate_records_terminal_tail_handoff"],
                str(handoff_out),
            )
            self.assertEqual(
                result["source_sink_candidate_records_terminal_tail_handoff_records"],
                "3",
            )
            self.assertEqual(
                result[
                    "source_sink_candidate_records_terminal_tail_handoff_short_tail_records"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "source_sink_candidate_records_terminal_tail_handoff_solid_tail_candidate_records"
                ],
                "2",
            )
            self.assertEqual(
                result["source_sink_candidate_records_terminal_restore_component_records"],
                "3",
            )
            self.assertEqual(
                result[
                    "source_sink_candidate_records_terminal_restore_k_possible_component_records"
                ],
                "2",
            )
            self.assertEqual(
                result[
                    "source_sink_candidate_records_terminal_restore_short_tail_component_records"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "source_sink_candidate_records_pair_rescued_terminal_restore_component_records"
                ],
                "2",
            )
            self.assertEqual(
                result[
                    "source_sink_candidate_records_pair_rescued_terminal_restore_tail_kmer_windows"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "source_sink_candidate_records_pair_rescued_terminal_restore_short_tail_component_records"
                ],
                "1",
            )

            relation_rows = list(
                csv.DictReader(relation_out.open(), delimiter="\t")
            )
            by_idx = {row["candidate_idx"]: row for row in relation_rows}
            self.assertEqual(by_idx["0"]["terminal_restore_side"], "suffix")
            self.assertEqual(by_idx["0"]["terminal_restore_bases"], "2")
            self.assertEqual(by_idx["0"]["terminal_restore_tail_kmer_windows"], "0")
            self.assertEqual(by_idx["0"]["terminal_restore_k_possible"], "false")
            self.assertEqual(by_idx["0"]["terminal_restore_sequence"], "GG")
            self.assertEqual(by_idx["1"]["terminal_restore_side"], "suffix")
            self.assertEqual(by_idx["1"]["terminal_restore_bases"], "3")
            self.assertEqual(by_idx["1"]["terminal_restore_tail_kmer_windows"], "1")
            self.assertEqual(by_idx["1"]["terminal_restore_k_possible"], "true")
            self.assertEqual(by_idx["1"]["terminal_restore_sequence"], "TTT")
            self.assertEqual(by_idx["2"]["terminal_restore_side"], "prefix")
            self.assertEqual(by_idx["2"]["terminal_restore_bases"], "3")
            self.assertEqual(by_idx["2"]["terminal_restore_tail_kmer_windows"], "1")
            self.assertEqual(by_idx["2"]["terminal_restore_k_possible"], "true")
            self.assertEqual(by_idx["2"]["terminal_restore_sequence"], "CCC")

            handoff_rows = list(
                csv.DictReader(handoff_out.open(), delimiter="\t")
            )
            handoff_by_idx = {row["candidate_idx"]: row for row in handoff_rows}
            self.assertEqual(handoff_by_idx["0"]["handoff_class"], "short_tail_read_pair")
            self.assertEqual(handoff_by_idx["0"]["tail_sequence"], "GG")
            self.assertEqual(
                handoff_by_idx["1"]["handoff_class"],
                "solid_tail_restore_candidate",
            )
            self.assertEqual(handoff_by_idx["1"]["tail_sequence"], "TTT")
            self.assertEqual(handoff_by_idx["2"]["tail_side"], "prefix")
            self.assertEqual(handoff_by_idx["2"]["tail_sequence"], "CCC")

    def test_source_sink_terminal_tail_read_support_counts_bridge_reads(self) -> None:
        suffix_row = {
            "candidate_idx": "1",
            "status": "pair_rescued",
            "best_component_name": "comp1",
            "tail_side": "suffix",
            "tail_sequence": "TTT",
            "candidate_sequence": "AAACCCTTT",
            "handoff_class": "short_tail_read_pair",
        }
        prefix_row = {
            "candidate_idx": "2",
            "status": "terminal_supported",
            "best_component_name": "comp2",
            "tail_side": "prefix",
            "tail_sequence": "GGG",
            "candidate_sequence": "GGGAAACCC",
            "handoff_class": "short_tail_read_pair",
        }
        reads = [
            "CCCTTTAA",
            "AACCCAAA",
            "TTGGGAAAC",
            "GGGAAATTT",
        ]

        suffix_support = compare.source_sink_terminal_tail_read_support_row(
            suffix_row,
            reads,
            min_anchor=3,
            max_anchor=4,
            min_support=1,
        )
        prefix_support = compare.source_sink_terminal_tail_read_support_row(
            prefix_row,
            reads,
            min_anchor=3,
            max_anchor=4,
            min_support=1,
        )

        self.assertEqual(suffix_support["best_anchor"], "3")
        self.assertEqual(suffix_support["best_bridge_read_matches"], "1")
        self.assertEqual(suffix_support["bridge_read_supported"], "true")
        self.assertEqual(suffix_support["best_bridge_sequence"], "CCCTTT")
        self.assertEqual(prefix_support["best_anchor"], "3")
        self.assertEqual(prefix_support["best_bridge_read_matches"], "2")
        self.assertEqual(prefix_support["bridge_read_supported"], "true")
        self.assertEqual(prefix_support["best_bridge_sequence"], "GGGAAA")

    def test_read_support_reads_gzipped_fastx_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fq = root / "reads.fq.gz"
            fa = root / "reads.fa.gz"
            with gzip.open(fq, "wt") as handle:
                handle.write("@r1\nAAACCC\n+\nIIIIII\n")
            with gzip.open(fa, "wt") as handle:
                handle.write(">r2\nGGGTTT\n")

            self.assertEqual(compare.read_fastx_sequences_for_compare(fq), ["AAACCC"])
            self.assertEqual(compare.read_fastx_sequences_for_compare(fa), ["GGGTTT"])

    def test_run_support_rejected_replay_forwards_variant_filters(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component_fasta = root / "mintx.component_paths.fa"
            component_fasta.write_text(">rec1 len=6 path=a\nAAACCC\n")
            records = root / "mintx.component_read_terminal_candidates.records.tsv"
            fields = [
                "candidate_id",
                "record_idx",
                "side",
                "compatible_support",
                "trimmed_extension_bases",
                "novelty_status",
                "status",
                "candidate_sequence",
                "boundary_container_source",
                "boundary_container_records",
                "boundary_container_exact_records",
                "boundary_container_same_component_records",
                "source_bridge_support_sum",
                "extension_sequence",
                "overlap",
            ]
            with records.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=fields,
                    delimiter="\t",
                    lineterminator="\n",
                )
                writer.writeheader()
                writer.writerow(
                    {
                        "candidate_id": "rt_prefix",
                        "record_idx": "0",
                        "side": "prefix",
                        "compatible_support": "1",
                        "trimmed_extension_bases": "3",
                        "novelty_status": "source_rejected",
                        "status": "novelty_rejected",
                        "candidate_sequence": "GGGAAACCC",
                        "boundary_container_source": "false",
                        "boundary_container_records": "0",
                        "boundary_container_exact_records": "0",
                        "boundary_container_same_component_records": "0",
                        "source_bridge_support_sum": "2",
                        "extension_sequence": "GGG",
                        "overlap": "3",
                    }
                )
                writer.writerow(
                    {
                        "candidate_id": "rt_suffix",
                        "record_idx": "0",
                        "side": "suffix",
                        "compatible_support": "1",
                        "trimmed_extension_bases": "3",
                        "novelty_status": "local_pass",
                        "status": "support_rejected",
                        "candidate_sequence": "AAACCCTTT",
                        "boundary_container_source": "false",
                        "boundary_container_records": "0",
                        "boundary_container_exact_records": "0",
                        "boundary_container_same_component_records": "0",
                        "source_bridge_support_sum": "2",
                        "extension_sequence": "TTT",
                        "overlap": "3",
                    }
                )
            args = argparse.Namespace(
                mintx_component_read_terminal_support_rejected_replay="auto",
                mintx_component_read_terminal_support_rejected_replay_as_assembly=True,
                mintx_component_read_terminal_support_rejected_replay_status=[
                    "support_rejected,novelty_rejected"
                ],
                mintx_component_read_terminal_support_rejected_replay_novelty_status=[
                    "local_pass,source_rejected"
                ],
                mintx_component_read_terminal_support_rejected_replay_side=[
                    "prefix,suffix"
                ],
                mintx_component_read_terminal_support_rejected_replay_min_boundary_container_records=0,
                mintx_component_read_terminal_support_rejected_replay_min_selected_sides_per_record=2,
                mintx_component_read_terminal_support_rejected_replay_min_source_bridge_support_sum=1,
                mintx_component_read_terminal_support_rejected_replay_min_source_mean_cov=0.0,
                mintx_component_read_terminal_support_rejected_replay_max_component_introduced_novel_kmers=0,
                mintx_component_read_terminal_support_rejected_replay_same_component_rescue_novel_kmer_bypass_min_source_bridge_support_sum=4,
                mintx_component_read_terminal_support_rejected_replay_allow_non_boundary_source=True,
                mintx_component_read_terminal_support_rejected_replay_allow_non_exact_boundary=False,
                mintx_component_read_terminal_support_rejected_replay_allow_cross_component_boundary=False,
                mintx_component_read_terminal_support_rejected_replay_same_component_rescue_append_no_source_subsequence=True,
                mintx_component_read_terminal_support_rejected_replay_resolve_record_idx_by_path=True,
                mintx_component_read_terminal_support_rejected_replay_copy_source_extension_rows=True,
                truth=None,
                eval_k=3,
                k=3,
            )

            result = compare.run_read_terminal_support_rejected_replay(
                args,
                root,
                component_fasta,
                {"read_terminal_candidate_summary_records": str(records)},
            )

            replay_fasta = (
                root / "mintx.component_read_terminal_support_rejected_replay.fa"
            )
            self.assertEqual(
                result["read_terminal_support_rejected_replay_status"],
                "ok",
            )
            self.assertEqual(
                result["read_terminal_support_rejected_replay_selected_rows"],
                "2",
            )
            self.assertEqual(
                result["read_terminal_support_rejected_replay_added_bases"],
                "6",
            )
            self.assertIn(
                "--min-boundary-container-records 0",
                result["read_terminal_support_rejected_replay_command"],
            )
            self.assertIn(
                "--min-selected-sides-per-record 2",
                result["read_terminal_support_rejected_replay_command"],
            )
            self.assertIn(
                "--min-source-bridge-support-sum 1",
                result["read_terminal_support_rejected_replay_command"],
            )
            self.assertIn(
                "--min-source-mean-cov 0",
                result["read_terminal_support_rejected_replay_command"],
            )
            self.assertIn(
                "--max-component-introduced-novel-kmers 0",
                result["read_terminal_support_rejected_replay_command"],
            )
            self.assertIn(
                "--allow-non-boundary-source",
                result["read_terminal_support_rejected_replay_command"],
            )
            self.assertIn(
                "--same-component-rescue-append-no-source-subsequence",
                result["read_terminal_support_rejected_replay_command"],
            )
            self.assertIn(
                "--resolve-record-idx-by-path",
                result["read_terminal_support_rejected_replay_command"],
            )
            self.assertIn(
                "--copy-source-extension-rows",
                result["read_terminal_support_rejected_replay_command"],
            )
            self.assertIn(
                "--same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum 4",
                result["read_terminal_support_rejected_replay_command"],
            )
            self.assertIn(
                "--rejected-out",
                result["read_terminal_support_rejected_replay_command"],
            )
            self.assertEqual(
                result["read_terminal_support_rejected_replay_pre_side_filter_selected_rows"],
                "2",
            )
            self.assertTrue(
                Path(result["read_terminal_support_rejected_replay_applied"]).exists()
            )
            self.assertTrue(
                Path(result["read_terminal_support_rejected_replay_rejected"]).exists()
            )
            self.assertEqual(result["_assembly_override"], str(replay_fasta))
            replay_text = replay_fasta.read_text()
            self.assertIn("source_extension_copy_rt_prefix", replay_text)
            self.assertIn("source_extension_copy_rt_suffix", replay_text)

    def test_run_read_terminal_candidate_summary_with_truth_and_compound_gate(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "mintx.component_read_terminal_candidates.tsv"
            fields = [
                "record_idx",
                "record_path",
                "component_id",
                "side",
                "extension_bases",
                "trimmed_extension_bases",
                "raw_status",
                "novel_kmer_fraction",
                "introduced_novel_kmer_fraction",
                "novelty_status",
                "status",
                "candidate_terminal_same_component_shared_fraction",
                "source_mean_cov",
                "candidate_sequence",
            ]
            with candidates.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                writer.writerow(
                    {
                        "record_idx": "1",
                        "record_path": "u1,u2",
                        "component_id": "7",
                        "side": "prefix",
                        "extension_bases": "6",
                        "trimmed_extension_bases": "6",
                        "raw_status": "guaranteed",
                        "novel_kmer_fraction": "0.0",
                        "introduced_novel_kmer_fraction": "0.0",
                        "novelty_status": "source_local_pass",
                        "status": "accepted",
                        "candidate_terminal_same_component_shared_fraction": "0.5",
                        "source_mean_cov": "4.5",
                        "candidate_sequence": "AAAAAA",
                    }
                )
                writer.writerow(
                    {
                        "record_idx": "2",
                        "record_path": "u3,u4",
                        "component_id": "7",
                        "side": "prefix",
                        "extension_bases": "6",
                        "trimmed_extension_bases": "6",
                        "raw_status": "guaranteed",
                        "novel_kmer_fraction": "0.0",
                        "introduced_novel_kmer_fraction": "0.0",
                        "novelty_status": "rejected",
                        "status": "novelty_rejected",
                        "candidate_terminal_same_component_shared_fraction": "0.9",
                        "source_mean_cov": "1.5",
                        "candidate_sequence": "CCCCCC",
                    }
                )
            truth = root / "truth.fa"
            truth.write_text(">truthA\nAAAAAA\n")
            boundary_records = root / "mintx.component_boundary_join_candidate_records.tsv"
            boundary_records.write_text(
                "label\tsource\trecord\tstatus\ttruth_status\ttruth_class\t"
                "container_idx\tcontainer_relation\tcontainer_component_match\n"
                "mintx\tboundary.fa\tMinTx_bj1\texisting_contained_rejected\t"
                "truth_contained\ttruth_supported\t1\texact\ttrue\n"
                "mintx\tboundary.fa\tMinTx_bj2\texisting_contained_rejected\t"
                "uncontained\ttruth_uncontained\t3\texact\ttrue\n"
            )
            args = argparse.Namespace(
                mintx_component_read_terminal_candidates=None,
                mintx_component_read_terminal_candidate_summary="auto",
                mintx_component_read_terminal_candidate_summary_gate_field=[
                    "source_mean_cov"
                ],
                mintx_component_read_terminal_candidate_summary_compound_gate=[
                    (
                        "source_mean_cov>=4.5+"
                        "candidate_terminal_same_component_shared_fraction<=0.5"
                    )
                ],
                truth=str(truth),
                eval_k=3,
                k=3,
            )

            result = compare.run_read_terminal_candidate_summary(args, root)

            self.assertEqual(result["read_terminal_candidate_summary_status"], "ok")
            self.assertEqual(result["read_terminal_candidate_summary_truth_status"], "ok")
            self.assertEqual(result["read_terminal_candidate_summary_rows"], "2")
            self.assertEqual(
                result["read_terminal_candidate_summary_boundary_container_records"],
                str(boundary_records),
            )
            unmatched_path = (
                root
                / "mintx.component_read_terminal_candidates.boundary_container_unmatched.tsv"
            )
            self.assertEqual(
                result["read_terminal_candidate_summary_boundary_container_unmatched"],
                str(unmatched_path),
            )
            self.assertTrue(unmatched_path.exists())
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_boundary_container_source_rows"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_boundary_container_source_accepted"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_boundary_container_records_sum"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_boundary_container_truth_supported_records_sum"
                ],
                "1",
            )
            self.assertEqual(
                result["read_terminal_candidate_summary_boundary_container_input_records"],
                "2",
            )
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_boundary_container_input_unique_containers"
                ],
                "2",
            )
            self.assertEqual(
                result["read_terminal_candidate_summary_boundary_container_matched_records"],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_boundary_container_unmatched_records"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_boundary_container_unmatched_truth_uncontained_records"
                ],
                "1",
            )
            self.assertEqual(
                result["read_terminal_candidate_summary_truth_supported_records"],
                "1",
            )
            self.assertEqual(
                result["read_terminal_candidate_summary_truth_uncontained_records"],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_best_compound_gate_truth_supported_kept"
                ],
                "1",
            )
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_best_compound_gate_truth_uncontained_dropped"
                ],
                "1",
            )
            self.assertEqual(
                result["read_terminal_candidate_summary_recommended"],
                "true",
            )
            self.assertEqual(
                result["read_terminal_candidate_summary_recommended_status"],
                "recommended",
            )
            self.assertEqual(
                result["read_terminal_candidate_summary_recommended_gate"],
                "source_mean_cov>=4.500000",
            )
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_recommended_truth_supported_recall"
                ],
                "1.000000",
            )
            self.assertEqual(
                result[
                    "read_terminal_candidate_summary_recommended_truth_uncontained_dropped"
                ],
                "1",
            )
            self.assertIn(
                "--component-read-terminal-extend-min-source-mean-cov 4.5",
                result["read_terminal_candidate_summary_recommended_mintx_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-min-source-mean-cov 4.5",
                result["read_terminal_candidate_summary_recommended_compare_arg"],
            )
            self.assertEqual(
                result["read_terminal_candidate_summary_recommended_panel_arg"],
                result["read_terminal_candidate_summary_recommended_compare_arg"],
            )
            self.assertTrue(
                (root / "mintx.component_read_terminal_candidates.summary.tsv").exists()
            )
            self.assertTrue(
                (
                    root
                    / "mintx.component_read_terminal_candidates.compound_gates.tsv"
                ).exists()
            )
            recommendation_path = (
                root / "mintx.component_read_terminal_candidates.recommendations.tsv"
            )
            variant_plan_path = (
                root / "mintx.component_read_terminal_candidates.variant_plan.tsv"
            )
            self.assertTrue(recommendation_path.exists())
            self.assertTrue(variant_plan_path.exists())
            with variant_plan_path.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["recommended"], "true")
            self.assertEqual(
                rows[0]["compare_variant"],
                "rtgate_mintx_source_mean_cov_4.500000",
            )
            self.assertIn("--compare-variant", rows[0]["compare_variant_arg"])

    def test_run_read_terminal_candidate_summary_surfaces_contained_gate_args(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "mintx.component_read_terminal_candidates.tsv"
            fields = [
                "record_idx",
                "record_path",
                "component_id",
                "side",
                "extension_bases",
                "trimmed_extension_bases",
                "raw_status",
                "novel_kmer_fraction",
                "introduced_novel_kmer_fraction",
                "novelty_status",
                "status",
                "candidate_contains_same_component_records",
                "candidate_sequence",
            ]
            with candidates.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
                )
                writer.writeheader()
                writer.writerow(
                    {
                        "record_idx": "1",
                        "record_path": "u1,u2",
                        "component_id": "7",
                        "side": "prefix",
                        "extension_bases": "6",
                        "trimmed_extension_bases": "6",
                        "raw_status": "guaranteed",
                        "novel_kmer_fraction": "0.0",
                        "introduced_novel_kmer_fraction": "0.0",
                        "novelty_status": "source_local_pass",
                        "status": "accepted",
                        "candidate_contains_same_component_records": "1",
                        "candidate_sequence": "AAAAAA",
                    }
                )
                writer.writerow(
                    {
                        "record_idx": "2",
                        "record_path": "u3,u4",
                        "component_id": "7",
                        "side": "prefix",
                        "extension_bases": "6",
                        "trimmed_extension_bases": "6",
                        "raw_status": "guaranteed",
                        "novel_kmer_fraction": "0.0",
                        "introduced_novel_kmer_fraction": "0.0",
                        "novelty_status": "rejected",
                        "status": "novelty_rejected",
                        "candidate_contains_same_component_records": "0",
                        "candidate_sequence": "CCCCCC",
                    }
                )
            truth = root / "truth.fa"
            truth.write_text(">truthA\nAAAAAA\n")
            args = argparse.Namespace(
                mintx_component_read_terminal_candidates=None,
                mintx_component_read_terminal_candidate_summary="auto",
                mintx_component_read_terminal_candidate_summary_gate_field=[
                    "candidate_contains_same_component_records"
                ],
                mintx_component_read_terminal_candidate_summary_compound_gate=[],
                truth=str(truth),
                eval_k=3,
                k=3,
            )

            result = compare.run_read_terminal_candidate_summary(args, root)

            self.assertEqual(result["read_terminal_candidate_summary_status"], "ok")
            self.assertEqual(
                result["read_terminal_candidate_summary_recommended_gate"],
                "candidate_contains_same_component_records>=1.000000",
            )
            self.assertIn(
                "--component-read-terminal-extend-prefix-min-contained-records 1",
                result["read_terminal_candidate_summary_recommended_mintx_arg"],
            )
            self.assertIn(
                "--component-read-terminal-extend-suffix-min-contained-records 1",
                result["read_terminal_candidate_summary_recommended_mintx_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-prefix-min-contained-records 1",
                result["read_terminal_candidate_summary_recommended_compare_arg"],
            )
            self.assertIn(
                "--mintx-component-read-terminal-extend-suffix-min-contained-records 1",
                result["read_terminal_candidate_summary_recommended_panel_arg"],
            )


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
