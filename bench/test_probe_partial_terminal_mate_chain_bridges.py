#!/usr/bin/env python3
"""Tests for probe_partial_terminal_mate_chain_bridges.py."""

from __future__ import annotations

import csv
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from types import SimpleNamespace


SCRIPT = Path(__file__).with_name("probe_partial_terminal_mate_chain_bridges.py")
if str(SCRIPT.parent) not in sys.path:
    sys.path.insert(0, str(SCRIPT.parent))
MODULE_SPEC = importlib.util.spec_from_file_location(
    "probe_partial_terminal_mate_chain_bridges_for_test",
    SCRIPT,
)
BRIDGES = importlib.util.module_from_spec(MODULE_SPEC)
sys.modules[MODULE_SPEC.name] = BRIDGES
assert MODULE_SPEC.loader is not None
MODULE_SPEC.loader.exec_module(BRIDGES)


class ProbePartialTerminalMateChainBridgesTest(unittest.TestCase):
    def test_contained_order_preset_requires_that_family(self) -> None:
        args = SimpleNamespace(
            partial_to_full_selection_preset=(
                "degraded-terminal-mate-contained-order-v1"
            )
        )

        BRIDGES.apply_partial_to_full_selection_preset(args)

        self.assertFalse(args.require_safe)
        self.assertTrue(args.require_selected_terminal_bridge)
        self.assertEqual(args.terminal_orientations, "plus")
        self.assertEqual(args.mate_orientations, "both")
        self.assertTrue(args.allow_selected_zero_novel_mate_chain_order_bridge)
        self.assertTrue(
            args.require_selected_zero_novel_mate_chain_order_bridge
        )
        self.assertFalse(
            getattr(args, "allow_selected_paired_mate_chain_bridge", False)
        )
        self.assertFalse(
            getattr(
                args,
                "allow_selected_zero_novel_contained_mate_subpath_bridge",
                False,
            )
        )

    def test_pair_supported_chain_preset_requires_that_family(self) -> None:
        args = SimpleNamespace(
            partial_to_full_selection_preset=(
                "degraded-terminal-mate-pair-supported-chain-v1"
            )
        )

        BRIDGES.apply_partial_to_full_selection_preset(args)

        self.assertFalse(args.require_safe)
        self.assertTrue(args.require_selected_terminal_bridge)
        self.assertEqual(args.terminal_orientations, "plus")
        self.assertEqual(args.mate_orientations, "both")
        self.assertTrue(args.allow_selected_paired_mate_chain_bridge)
        self.assertTrue(args.require_selected_paired_mate_chain_bridge)
        self.assertEqual(args.max_selected_paired_mate_chain_gap_bases, 80)
        self.assertEqual(args.max_selected_paired_mate_chain_path_edge_count, 2)
        self.assertEqual(
            args.max_selected_paired_mate_chain_single_source_pair_supported_kmers,
            0,
        )
        self.assertEqual(
            args.min_selected_paired_mate_chain_component_novel_pair_supported_kmers,
            30,
        )
        self.assertEqual(
            args.min_selected_paired_mate_chain_component_novel_pair_supported_fraction,
            0.5,
        )
        self.assertFalse(
            getattr(args, "allow_selected_zero_novel_mate_chain_order_bridge", False)
        )
        self.assertFalse(
            getattr(
                args,
                "allow_selected_zero_novel_contained_mate_subpath_bridge",
                False,
            )
        )

    def test_overlap_closed_pair_chain_preset_requires_zero_gap_family(self) -> None:
        args = SimpleNamespace(
            partial_to_full_selection_preset=(
                "degraded-terminal-mate-overlap-closed-pair-chain-v1"
            )
        )

        BRIDGES.apply_partial_to_full_selection_preset(args)

        self.assertFalse(args.require_safe)
        self.assertTrue(args.require_selected_terminal_bridge)
        self.assertEqual(args.terminal_orientations, "plus")
        self.assertEqual(args.mate_orientations, "both")
        self.assertTrue(args.allow_selected_paired_mate_chain_bridge)
        self.assertTrue(args.require_selected_paired_mate_chain_bridge)
        self.assertEqual(args.max_selected_paired_mate_chain_gap_bases, 0)
        self.assertEqual(args.max_selected_paired_mate_chain_path_edge_count, 2)
        self.assertEqual(
            args.max_selected_paired_mate_chain_single_source_pair_supported_kmers,
            0,
        )
        self.assertEqual(
            args.min_selected_paired_mate_chain_component_novel_pair_supported_kmers,
            7,
        )
        self.assertEqual(
            args.min_selected_paired_mate_chain_component_novel_pair_supported_fraction,
            0.3,
        )
        self.assertFalse(
            getattr(args, "allow_selected_zero_novel_mate_chain_order_bridge", False)
        )
        self.assertFalse(
            getattr(
                args,
                "allow_selected_zero_novel_contained_mate_subpath_bridge",
                False,
            )
        )

    def test_paired_mate_chain_bridge_can_require_pair_supported_near_gap(
        self,
    ) -> None:
        args = SimpleNamespace(
            allow_selected_paired_mate_chain_bridge=True,
            min_selected_paired_mate_chain_total_source_candidate_count=3,
            min_selected_paired_mate_chain_max_overlap_bases=50,
            max_selected_paired_mate_chain_gap_bases=2,
            max_selected_paired_mate_chain_path_edge_count=2,
            max_selected_paired_mate_chain_single_source_pair_supported_kmers=0,
            min_selected_paired_mate_chain_component_novel_pair_supported_kmers=100,
            min_selected_paired_mate_chain_component_novel_pair_supported_fraction=0.75,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "mate",
            "source_component_record": "mateA",
            "target_component_record": "mateB",
            "terminal_record_occurrences": "0",
            "selected_terminal_extension_bases": "0",
            "selected_component_novel_kmers": "150",
            "selected_component_contained": "false",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "source_mate_source_candidate_count": "1",
            "target_mate_source_candidate_count": "2",
            "source_mate_min_overlap_bases": "0",
            "target_mate_min_overlap_bases": "53",
            "path_min_edge_count": "2",
            "gap_equivalent_bases": "2",
            "selected_component_novel_single_source_pair_supported_kmers": "0",
            "selected_component_novel_pair_supported_kmers": "118",
            "selected_component_novel_pair_supported_fraction": "0.786",
        }

        self.assertTrue(
            BRIDGES.paired_mate_chain_bridge_selection_allowed(row, args)
        )

        weak_pair = {**row, "selected_component_novel_pair_supported_kmers": "99"}
        self.assertFalse(
            BRIDGES.paired_mate_chain_bridge_selection_allowed(weak_pair, args)
        )
        wide_gap = {**row, "gap_equivalent_bases": "3"}
        self.assertFalse(
            BRIDGES.paired_mate_chain_bridge_selection_allowed(wide_gap, args)
        )
        long_path = {**row, "path_min_edge_count": "3"}
        self.assertFalse(
            BRIDGES.paired_mate_chain_bridge_selection_allowed(long_path, args)
        )
        single_source_supported = {
            **row,
            "selected_component_novel_single_source_pair_supported_kmers": "1",
        }
        self.assertFalse(
            BRIDGES.paired_mate_chain_bridge_selection_allowed(
                single_source_supported,
                args,
            )
        )

    def test_annotates_swissprot_full_status_mate_chain_bridge_evidence(
        self,
    ) -> None:
        args = SimpleNamespace(
            swissprot_protein_class=["strong_unique"],
            swissprot_min_top_query_cover_fraction=0.9,
            protein_fallback_min_source_target_seed_pair_support=1,
            protein_fallback_min_terminal_exact_boundary_pair_support=1,
            protein_fallback_max_terminal_gap_bases=200,
        )
        rows = [
            {
                "status": "no_local_walk",
                "source_kind": "terminal",
                "source_record": "terminalA",
                "source_orientation": "+",
                "source_terminal_exact_boundary_pair_support": "4",
                "source_terminal_gap_bases": "90",
                "target_kind": "mate",
                "target_record": "mate_full",
                "target_orientation": "+",
                "source_target_seed_pair_support": "2",
            },
            {
                "status": "no_local_walk",
                "source_kind": "terminal",
                "source_record": "terminalA",
                "source_orientation": "+",
                "source_terminal_exact_boundary_pair_support": "4",
                "source_terminal_gap_bases": "90",
                "target_kind": "mate",
                "target_record": "mate_weak",
                "target_orientation": "+",
                "source_target_seed_pair_support": "2",
            },
        ]
        records = {
            "mate_full": {
                "record_id": "mate_full",
                "protein_guidance_class": "strong_unique",
                "top_query_cover_fraction": "0.95",
                "top_bitscore": "80.0",
                "top_accession": "PCHAIN8",
                "mate_chain_full_status": "true",
            },
            "mate_weak": {
                "record_id": "mate_weak",
                "protein_guidance_class": "strong_unique",
                "top_query_cover_fraction": "0.50",
                "top_bitscore": "20.0",
                "top_accession": "PWEAK",
                "mate_chain_full_status": "true",
            },
        }

        BRIDGES.annotate_swissprot_bridge_evidence(rows, records, args)
        BRIDGES.annotate_protein_fallback_evidence(rows, args)

        self.assertEqual(
            rows[0]["target_swissprot_protein_guidance_class"],
            "strong_unique",
        )
        self.assertEqual(rows[0]["target_swissprot_mate_chain_full_status"], "true")
        self.assertEqual(rows[0]["bridge_swissprot_protein_supported"], "true")
        self.assertEqual(
            rows[0]["bridge_swissprot_full_status_protein_supported"],
            "true",
        )
        self.assertEqual(rows[0]["protein_fallback_eligible"], "true")
        self.assertEqual(rows[0]["protein_fallback_gate"], "eligible")
        self.assertEqual(rows[1]["bridge_swissprot_protein_supported"], "false")
        self.assertEqual(
            rows[1]["bridge_swissprot_full_status_protein_supported"],
            "false",
        )
        self.assertEqual(rows[1]["protein_fallback_eligible"], "false")
        self.assertEqual(
            rows[1]["protein_fallback_gate"],
            "no_full_status_protein_support",
        )

    def test_low_closure_high_novel_terminal_extension_filter_is_shape_specific(
        self,
    ) -> None:
        args = SimpleNamespace(
            reject_selected_low_closure_high_novel_terminal_extension=True,
            min_selected_low_closure_high_novel_terminal_gap_closed_fraction=0.15,
            max_selected_low_closure_high_novel_terminal_component_novel_fraction=0.5,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "terminal",
            "selected_terminal_extension_bases": "161",
            "selected_terminal_gap_closed_fraction": "0.115",
            "selected_component_novel_fraction": "0.631",
        }

        self.assertTrue(
            BRIDGES.low_closure_high_novel_terminal_extension_filtered(
                row,
                args,
                None,
            )
        )
        low_novel = {**row, "selected_component_novel_fraction": "0.49"}
        self.assertFalse(
            BRIDGES.low_closure_high_novel_terminal_extension_filtered(
                low_novel,
                args,
                None,
            )
        )
        enough_closure = {**row, "selected_terminal_gap_closed_fraction": "0.181"}
        self.assertFalse(
            BRIDGES.low_closure_high_novel_terminal_extension_filtered(
                enough_closure,
                args,
                None,
            )
        )
        mate_to_mate = {**row, "target_kind": "mate"}
        self.assertFalse(
            BRIDGES.low_closure_high_novel_terminal_extension_filtered(
                mate_to_mate,
                args,
                None,
            )
        )

    def test_fallback_no_local_walk_materializes_only_strong_terminal_mate_pair(
        self,
    ) -> None:
        terminal = BRIDGES.Segment(
            kind="terminal",
            record="terminalA",
            component_record="terminalA",
            seq="AAACCC",
            terminal_sides="right",
            label="seedA",
            gene_id="gene1",
            transcripts="tx1",
            guard_roles="",
            terminal_exact_boundary_pair_support="3",
            terminal_gap_bases="6",
        )
        mate = BRIDGES.Segment(
            kind="mate",
            record="mate1",
            component_record="mate1",
            seq="GGGTTT",
            terminal_sides="",
            label="seedA",
            gene_id="gene1",
            transcripts="tx1",
            guard_roles="",
            mate_status="unchained",
            mate_source_candidate_count="1",
        )
        args = SimpleNamespace(
            fallback_no_local_walk_k=3,
            fallback_no_local_walk_min_source_target_seed_pair_support=1,
            fallback_no_local_walk_min_source_exact_boundary_pair_support=2,
            fallback_no_local_walk_max_terminal_gap_bases=10,
            fallback_no_local_walk_min_chained_target_candidate_count=3,
            fallback_no_local_walk_min_chained_target_overlap_bases=20,
            fallback_no_local_walk_require_full_status_protein_support=False,
            max_extension_bases=20,
            max_states=1000,
            max_paths=10,
            ready_min_path_edge_count=1,
            require_safe=True,
            scan_revcomp_reads=False,
            swissprot_protein_class=["strong_unique"],
            swissprot_min_top_query_cover_fraction=0.9,
            selected_read_kmer_support_k=3,
            selected_component_kmer_k=3,
        )
        source = BRIDGES.OrientedSegment(terminal, "+", terminal.seq)
        target = BRIDGES.OrientedSegment(mate, "+", mate.seq)
        fallback_graph = BRIDGES.build_kmer_graph(["CCCGGG"], 3, 1, False)

        row = BRIDGES.fallback_no_local_walk_result_row(
            source,
            target,
            fallback_graph,
            "ACCC",
            "GGGT",
            args,
            None,
            None,
            None,
            [("TTACCCAA", "AAGGGTAA")],
        )

        self.assertIsNotNone(row)
        assert row is not None
        self.assertEqual(row["status"], "fallback_local_walk_bridge")
        self.assertEqual(row["walk_k"], "3")
        self.assertEqual(row["bridge_sequence"], "AAACCCGGGTTT")
        self.assertEqual(row["terminal_boundary_extension_bases"], "6")
        self.assertEqual(row["materialization_ready"], "false")

        self.assertIsNone(
            BRIDGES.fallback_no_local_walk_result_row(
                source,
                target,
                fallback_graph,
                "ACCC",
                "GGGT",
                args,
                None,
                None,
                None,
                [("TTACCCAA", "AACCCAAA")],
            )
        )

        high_gap = BRIDGES.Segment(
            **{**terminal.__dict__, "terminal_gap_bases": "11"}
        )
        self.assertIsNone(
            BRIDGES.fallback_no_local_walk_result_row(
                BRIDGES.OrientedSegment(high_gap, "+", high_gap.seq),
                target,
                fallback_graph,
                "ACCC",
                "GGGT",
                args,
                None,
                None,
                None,
                [("TTACCCAA", "AAGGGTAA")],
            )
        )

        weak_chain = BRIDGES.Segment(
            **{
                **mate.__dict__,
                "mate_status": "chained",
                "mate_source_candidate_count": "2",
                "mate_min_overlap_bases": "20",
            }
        )
        self.assertIsNone(
            BRIDGES.fallback_no_local_walk_result_row(
                source,
                BRIDGES.OrientedSegment(weak_chain, "+", weak_chain.seq),
                fallback_graph,
                "ACCC",
                "GGGT",
                args,
                None,
                None,
                None,
                [("TTACCCAA", "AAGGGTAA")],
            )
        )

        args.fallback_no_local_walk_require_full_status_protein_support = True
        self.assertIsNone(
            BRIDGES.fallback_no_local_walk_result_row(
                source,
                target,
                fallback_graph,
                "ACCC",
                "GGGT",
                args,
                None,
                None,
                None,
                [("TTACCCAA", "AAGGGTAA")],
            )
        )

        protein_mate = BRIDGES.Segment(
            **{
                **mate.__dict__,
                "swissprot_protein_guidance_class": "strong_unique",
                "swissprot_top_query_cover_fraction": "0.95",
                "swissprot_mate_chain_full_status": "true",
            }
        )
        protein_row = BRIDGES.fallback_no_local_walk_result_row(
            source,
            BRIDGES.OrientedSegment(protein_mate, "+", protein_mate.seq),
            fallback_graph,
            "ACCC",
            "GGGT",
            args,
            None,
            None,
            None,
            [("TTACCCAA", "AAGGGTAA")],
        )
        self.assertIsNotNone(protein_row)

    def test_terminal_boundary_extension_gate_rejects_redundant_left_target(self) -> None:
        terminal = BRIDGES.Segment(
            kind="terminal",
            record="terminalA",
            component_record="terminalA",
            seq="AAAACCC",
            terminal_sides="left",
            label="seedA",
            gene_id="gene1",
            transcripts="tx1",
            guard_roles="",
        )
        mate = BRIDGES.Segment(
            kind="mate",
            record="mate1",
            component_record="mate1",
            seq="TTTAAA",
            terminal_sides="",
            label="seedA",
            gene_id="gene1",
            transcripts="tx1",
            guard_roles="",
        )

        extended = BRIDGES.terminal_boundary_info(
            BRIDGES.OrientedSegment(mate, "+", "TTTAAA"),
            BRIDGES.OrientedSegment(terminal, "-", "GGGTTTT"),
            "TTTAAAACCC",
        )
        self.assertEqual(extended["terminal_boundary_side"], "left")
        self.assertEqual(extended["terminal_record_offset"], "3")
        self.assertEqual(extended["terminal_boundary_extension_bases"], "3")

        redundant = BRIDGES.terminal_boundary_info(
            BRIDGES.OrientedSegment(mate, "+", "GGG"),
            BRIDGES.OrientedSegment(terminal, "-", "GGGTTTT"),
            "AAAACCCGGG",
        )
        self.assertEqual(redundant["terminal_record_offset"], "0")
        self.assertEqual(redundant["terminal_boundary_extension_bases"], "0")

        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=False,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "terminal",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "terminal_boundary_extension_bases": "0",
            "bridge_sequence": "AAACCC",
        }
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))
        row["terminal_boundary_extension_bases"] = "3"
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        args.selected_trim_left_bases = 2
        args.selected_trim_right_bases = 2
        row["bridge_sequence"] = "ACG"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_selected_bridge_id_filter_restricts_selection(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=False,
            require_selected_terminal_boundary_extension=True,
            selected_bridge_id=["candidate_keep"],
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
        )
        row = {
            "bridge_id": "candidate_skip",
            "source_kind": "mate",
            "target_kind": "terminal",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "terminal_boundary_extension_bases": "3",
            "bridge_sequence": "AAACCC",
        }

        self.assertFalse(BRIDGES.selected_bridge_id_filter_allowed(row, args))
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["bridge_id"] = "candidate_keep"
        self.assertTrue(BRIDGES.selected_bridge_id_filter_allowed(row, args))
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        args.selected_bridge_id = []
        row["bridge_id"] = "candidate_skip"
        self.assertTrue(BRIDGES.selected_bridge_id_filter_allowed(row, args))

    def test_materialized_records_apply_selected_end_trim(self) -> None:
        row = {
            "materialized_record": "bridge1",
            "bridged_bases": "10",
            "label": "seedA",
            "gene_id": "gene1",
            "source_component_record": "terminalA",
            "source_orientation": "+",
            "target_component_record": "mate1",
            "target_orientation": "+",
            "walk_k": "5",
            "walk_extension_bases": "2",
            "overlap_equivalent_bases": "3",
            "path_min_edge_count": "1",
            "bridge_sequence": "NNAAAACCCC",
            "selected_trim_left_bases": "2",
            "selected_trim_right_bases": "4",
        }

        records = BRIDGES.materialized_records([row])

        self.assertEqual(len(records), 1)
        self.assertEqual(records[0].seq, "AAAA")
        self.assertIn("len=4", records[0].header)
        self.assertIn("trim_left_bases=2", records[0].header)
        self.assertIn("trim_right_bases=4", records[0].header)

    def test_dropped_component_records_can_drop_only_contained_terminals(self) -> None:
        rows = [
            {
                "source_kind": "terminal",
                "source_component_record": "terminalA",
                "target_kind": "mate",
                "target_component_record": "mate1",
                "terminal_record_occurrences": "1",
            },
            {
                "source_kind": "terminal",
                "source_component_record": "terminalB",
                "target_kind": "mate",
                "target_component_record": "mate2",
                "terminal_record_occurrences": "0",
            },
        ]

        self.assertEqual(
            BRIDGES.dropped_component_records(
                rows,
                drop_terminal_records=False,
                drop_selected_contained_terminal_records=True,
            ),
            {"terminalA", "mate1", "mate2"},
        )
        self.assertEqual(
            BRIDGES.dropped_component_records(
                rows,
                drop_terminal_records=False,
                drop_selected_contained_terminal_records=False,
            ),
            {"mate1", "mate2"},
        )

    def test_read_kmer_trim_finds_first_supported_left_kmer(self) -> None:
        sequence = "ACACACACGTTTGGCA"
        counts = Counter(
            {
                BRIDGES.canonical_kmer("ACACGTTT"): 2,
                BRIDGES.canonical_kmer("GTTTGGCA"): 3,
            }
        )

        left, right = BRIDGES.read_kmer_trim_bases(
            sequence,
            8,
            3,
            "left",
            counts,
        )

        self.assertEqual(left, 8)
        self.assertEqual(right, 0)

    def test_read_kmer_trim_respects_right_only_without_supported_kmer(self) -> None:
        sequence = "ACACACACGTTTGGCA"

        left, right = BRIDGES.read_kmer_trim_bases(
            sequence,
            8,
            3,
            "right",
            Counter(),
        )

        self.assertEqual(left, 0)
        self.assertEqual(right, len(sequence))

    def test_select_materialization_rows_records_read_kmer_trim(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=False,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=3,
            selected_read_kmer_trim_ends="left",
            require_selected_read_kmer_trim=False,
        )
        row = {
            "materialization_ready": "true",
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_component_record": "terminalA",
            "target_component_record": "mateA",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "terminal_boundary_extension_bases": "8",
            "path_min_edge_count": "1",
            "source_orientation": "+",
            "target_orientation": "+",
            "source_record": "terminalA",
            "target_record": "mateA",
            "bridge_sequence": "ACACACACGTTTGGCA",
        }
        counts = Counter({BRIDGES.canonical_kmer("GTTTGGCA"): 3})

        selected = BRIDGES.select_materialization_rows([row], args, set(), counts)

        self.assertEqual(len(selected), 1)
        self.assertEqual(selected[0]["selected_trim_left_bases"], "8")
        self.assertEqual(selected[0]["selected_read_kmer_trim_left_bases"], "8")
        self.assertEqual(selected[0]["added_bases"], "8")
        self.assertEqual(selected[0]["materialized_bases"], "8")

        args.require_selected_read_kmer_trim = True
        untrimmed_counts = Counter({BRIDGES.canonical_kmer("ACACACAC"): 3})
        self.assertEqual(
            BRIDGES.select_materialization_rows([row.copy()], args, set(), untrimmed_counts),
            [],
        )

    def test_gapless_component_novel_floor_only_relaxes_gapless_rows(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=80,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            require_safe=False,
            walk_k=13,
            ready_min_path_edge_count=2,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=None,
            max_selected_read_longest_unsupported_base_span_bases=None,
            min_selected_terminal_extension_read_kmer_support_fraction=1.0,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=True,
            min_selected_component_novel_kmers=20,
            gapless_component_novel_max_gap_equivalent_bases=0,
            gapless_min_selected_component_novel_kmers=13,
            min_selected_component_novel_fraction=0.03,
            max_selected_component_novel_kmers=200,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "terminal_boundary_extension_bases": "92",
            "selected_terminal_extension_bases": "92",
            "bridge_sequence": "A" * 120,
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "1",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_terminal_extension_carrier_duplicate": "false",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "13",
            "selected_component_novel_fraction": "0.035",
        }

        self.assertTrue(BRIDGES.selected_row_allowed(row, args))
        self.assertEqual(BRIDGES.effective_min_selected_component_novel_kmers(row, args), 13)

        gapped = row.copy()
        gapped["gap_equivalent_bases"] = "1"
        self.assertFalse(BRIDGES.selected_row_allowed(gapped, args))
        self.assertEqual(
            BRIDGES.effective_min_selected_component_novel_kmers(gapped, args),
            20,
        )

    def test_endpoint_evidence_gates_require_source_pair_and_target_chain_support(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            require_selected_terminal_boundary_extension=True,
            min_selected_source_exact_boundary_pair_support=7,
            min_selected_target_mate_source_candidate_count=3,
            min_selected_target_mate_min_overlap_bases=60,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=80,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            require_safe=False,
            walk_k=13,
            ready_min_path_edge_count=2,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=None,
            max_selected_read_longest_unsupported_base_span_bases=None,
            min_selected_terminal_extension_read_kmer_support_fraction=1.0,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=True,
            min_selected_component_novel_kmers=13,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=0.03,
            max_selected_component_novel_kmers=200,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_terminal_exact_boundary_pair_support": "7",
            "target_mate_source_candidate_count": "3",
            "target_mate_min_overlap_bases": "60",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "80",
            "terminal_boundary_extension_bases": "172",
            "selected_terminal_extension_bases": "172",
            "bridge_sequence": "A" * 220,
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "1",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_terminal_extension_carrier_duplicate": "false",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "13",
            "selected_component_novel_fraction": "0.037",
        }

        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        weak_source = row.copy()
        weak_source["source_terminal_exact_boundary_pair_support"] = "6"
        self.assertFalse(BRIDGES.selected_row_allowed(weak_source, args))

        weak_target_count = row.copy()
        weak_target_count["target_mate_source_candidate_count"] = "2"
        self.assertFalse(BRIDGES.selected_row_allowed(weak_target_count, args))

        weak_target_overlap = row.copy()
        weak_target_overlap["target_mate_min_overlap_bases"] = "59"
        self.assertFalse(BRIDGES.selected_row_allowed(weak_target_overlap, args))

        self.assertIn(
            "source_exact_boundary_pair_support>=7",
            BRIDGES.selection_reason(args),
        )
        self.assertIn(
            "target_mate_source_candidate_count>=3",
            BRIDGES.selection_reason(args),
        )
        self.assertIn(
            "target_mate_min_overlap_bases>=60",
            BRIDGES.selection_reason(args),
        )

    def test_component_selection_evidence_marks_contained_and_novel_kmers(self) -> None:
        args = SimpleNamespace(
            selected_component_kmer_k=4,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
        )
        evidence = BRIDGES.build_component_selection_evidence(
            [BRIDGES.FastaRecord("component1", "AAAACCCCGGGG")],
            args,
        )
        rows = [
            {"bridge_sequence": "AACCCCGG"},
            {"bridge_sequence": "AACCCCTT"},
        ]

        BRIDGES.annotate_component_selection_evidence(rows, args, None, evidence)

        self.assertEqual(rows[0]["selected_component_contained"], "true")
        self.assertEqual(rows[0]["selected_component_novel_kmers"], "0")
        self.assertEqual(rows[0]["selected_component_containing_record_count"], "1")
        self.assertEqual(rows[0]["selected_component_containing_records"], "component1:+:2")
        self.assertEqual(rows[1]["selected_component_contained"], "false")
        self.assertEqual(rows[1]["selected_component_containing_record_count"], "0")
        self.assertEqual(rows[1]["selected_component_containing_records"], "")
        self.assertGreater(int(rows[1]["selected_component_novel_kmers"]), 0)

    def test_component_selection_evidence_records_reverse_containment(self) -> None:
        args = SimpleNamespace(
            selected_component_kmer_k=4,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
        )
        evidence = BRIDGES.build_component_selection_evidence(
            [BRIDGES.FastaRecord("component1", "AAAACCCCGGGG")],
            args,
        )
        rows = [{"bridge_sequence": "GGGGTTTT"}]

        BRIDGES.annotate_component_selection_evidence(rows, args, None, evidence)

        self.assertEqual(rows[0]["selected_component_contained"], "true")
        self.assertEqual(rows[0]["selected_component_containing_records"], "component1:-:4")

    def test_component_selection_filters_reject_contained_and_too_novel_rows(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=False,
            require_selected_terminal_source=False,
            require_selected_terminal_boundary_extension=False,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            max_selected_component_novel_kmers=None,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "terminal_boundary_extension_bases": "10",
            "bridge_sequence": "AAAACCCCGGGG",
            "selected_component_contained": "true",
            "selected_component_novel_kmers": "0",
            "selected_component_novel_fraction": "0",
        }
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.reject_selected_component_contained = False
        args.require_selected_component_novel_kmers = True
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_kmers"] = "3"
        row["selected_component_novel_fraction"] = "0.3"
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        args.min_selected_component_novel_fraction = 0.4
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_fraction"] = "0.5"
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        args.min_selected_component_novel_fraction = None
        args.max_selected_component_novel_kmers = 2
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.max_selected_component_novel_kmers = None
        args.min_selected_component_novel_kmers = 4
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_kmers"] = "4"
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

    def test_partial_to_full_selection_preset_sets_terminal_mate_graph_guards(self) -> None:
        args = SimpleNamespace(
            partial_to_full_selection_preset="degraded-terminal-mate-graph-retain-v1",
            require_safe=True,
            mate_orientations="plus",
            allow_selected_paired_mate_chain_bridge=False,
            reject_selected_reverse_mate_zero_novel_terminal_bridge=False,
            reject_selected_terminal_source_reverse_mate_unpaired_novel_bridge=False,
            allow_selected_mate_terminal_pair_supported_extension_bridge=False,
            allow_selected_short_gap_mate_terminal_pair_supported_extension_bridge=False,
            drop_terminal_records=True,
        )

        BRIDGES.apply_partial_to_full_selection_preset(args)

        self.assertFalse(args.require_safe)
        self.assertEqual(args.terminal_orientations, "plus")
        self.assertEqual(args.mate_orientations, "both")
        self.assertTrue(args.require_selected_terminal_bridge)
        self.assertEqual(args.min_selected_source_target_seed_pair_support, 1)
        self.assertEqual(args.min_selected_read_kmer_support_fraction, 1.0)
        self.assertEqual(args.max_selected_read_unsupported_kmers, 0)
        self.assertTrue(args.allow_selected_paired_mate_chain_bridge)
        self.assertTrue(args.reject_selected_reverse_mate_zero_novel_terminal_bridge)
        self.assertTrue(
            args.reject_selected_terminal_source_reverse_mate_unpaired_novel_bridge
        )
        self.assertTrue(args.allow_selected_mate_terminal_pair_supported_extension_bridge)
        self.assertTrue(
            args.allow_selected_short_gap_mate_terminal_pair_supported_extension_bridge
        )
        self.assertFalse(args.drop_terminal_records)

    def test_reverse_mate_zero_novel_terminal_bridge_rejects_general_selection(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=False,
            require_selected_terminal_source=False,
            require_selected_terminal_boundary_extension=False,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=None,
            max_selected_read_unsupported_kmers=None,
            max_selected_read_internal_unsupported_base_spans=None,
            max_selected_read_longest_unsupported_base_span_bases=None,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_reverse_mate_zero_novel_terminal_bridge=True,
            allow_selected_anchored_reverse_mate_zero_novel_terminal_extension=False,
            min_selected_anchored_reverse_mate_zero_novel_terminal_extension_bases=120,
            max_selected_anchored_reverse_mate_zero_novel_terminal_extension_gap_bases=80,
            min_selected_anchored_reverse_mate_zero_novel_terminal_extension_source_exact_boundary_pair_support=5,
            min_selected_anchored_reverse_mate_zero_novel_terminal_extension_seed_pair_support=1,
            min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_candidate_count=2,
            min_selected_anchored_reverse_mate_zero_novel_terminal_extension_chained_target_overlap_bases=50,
            min_selected_anchored_reverse_mate_zero_novel_terminal_extension_read_support_fraction=1.0,
            max_selected_anchored_reverse_mate_zero_novel_terminal_extension_read_unsupported_kmers=0,
            min_selected_anchored_reverse_mate_zero_novel_terminal_extension_terminal_read_support_fraction=1.0,
            max_selected_anchored_reverse_mate_zero_novel_terminal_extension_terminal_read_unsupported_kmers=0,
            reject_selected_component_contained=False,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_supported_kmers=None,
            min_selected_component_novel_pair_supported_fraction=None,
            min_selected_component_novel_source_pair_supported_kmers=None,
            min_selected_component_novel_source_pair_supported_fraction=None,
            max_selected_component_novel_kmers=None,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_component_record": "terminalA",
            "target_component_record": "mateA",
            "target_orientation": "-",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "140",
            "source_terminal_exact_boundary_pair_support": "5",
            "source_target_seed_pair_support": "1",
            "target_mate_status": "chained",
            "target_mate_source_candidate_count": "2",
            "target_mate_min_overlap_bases": "50",
            "bridge_sequence": "AAAACCCC",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_terminal_extension_read_support_fraction": "1",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_novel_kmers": "0",
            "selected_component_contained": "false",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_anchored_reverse_mate_zero_novel_terminal_extension = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["target_mate_min_overlap_bases"] = "49"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["target_mate_min_overlap_bases"] = "50"
        row["target_orientation"] = "+"
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

    def test_terminal_source_reverse_mate_unpaired_novel_bridge_rejects_selection(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=False,
            require_selected_terminal_source=False,
            require_selected_terminal_boundary_extension=False,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=None,
            max_selected_read_unsupported_kmers=None,
            max_selected_read_internal_unsupported_base_spans=None,
            max_selected_read_longest_unsupported_base_span_bases=None,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_reverse_mate_zero_novel_terminal_bridge=False,
            reject_selected_terminal_source_reverse_mate_unpaired_novel_bridge=True,
            reject_selected_component_contained=False,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_supported_kmers=None,
            min_selected_component_novel_pair_supported_fraction=None,
            min_selected_component_novel_source_pair_supported_kmers=None,
            min_selected_component_novel_source_pair_supported_fraction=None,
            max_selected_component_novel_kmers=None,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_component_record": "terminalA",
            "target_component_record": "mateA",
            "target_orientation": "-",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "terminal_boundary_extension_bases": "0",
            "bridge_sequence": "AAAACCCC",
            "selected_component_novel_kmers": "21",
            "selected_component_novel_pair_supported_kmers": "0",
            "selected_component_contained": "false",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_pair_supported_kmers"] = "1"
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

    def test_mate_terminal_pair_supported_extension_bypasses_global_read_gate(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=30,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            min_selected_terminal_extension_read_kmer_support_fraction=1.0,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_reverse_mate_zero_novel_terminal_bridge=False,
            reject_selected_terminal_source_reverse_mate_unpaired_novel_bridge=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=True,
            min_selected_component_novel_kmers=200,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_supported_kmers=120,
            min_selected_component_novel_pair_supported_fraction=0.9,
            min_selected_component_novel_source_pair_supported_kmers=10,
            min_selected_component_novel_source_pair_supported_fraction=0.1,
            max_selected_component_novel_kmers=100,
            allow_selected_mate_terminal_pair_supported_extension_bridge=True,
            max_selected_mate_terminal_pair_supported_extension_gap_bases=80,
            min_selected_mate_terminal_pair_supported_extension_bases=120,
            min_selected_mate_terminal_pair_supported_extension_gap_closed_fraction=0.1,
            min_selected_mate_terminal_pair_supported_extension_seed_pair_support=1,
            min_selected_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support=2,
            min_selected_mate_terminal_pair_supported_extension_chained_source_candidate_count=3,
            min_selected_mate_terminal_pair_supported_extension_chained_source_overlap_bases=30,
            max_selected_mate_terminal_pair_supported_extension_component_novel_kmers=180,
            min_selected_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers=60,
            min_selected_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction=0.45,
            min_selected_mate_terminal_pair_supported_extension_read_support_fraction=0.98,
            max_selected_mate_terminal_pair_supported_extension_read_unsupported_kmers=4,
            max_selected_mate_terminal_pair_supported_extension_read_internal_unsupported_base_spans=1,
            max_selected_mate_terminal_pair_supported_extension_read_longest_unsupported_base_span_bases=30,
            min_selected_mate_terminal_pair_supported_extension_terminal_read_support_fraction=0.96,
            max_selected_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers=4,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "terminal",
            "source_component_record": "mateA",
            "target_component_record": "terminalA",
            "target_orientation": "+",
            "source_mate_status": "chained",
            "source_mate_source_candidate_count": "3",
            "source_mate_min_overlap_bases": "36",
            "terminal_record_occurrences": "1",
            "target_terminal_exact_boundary_pair_support": "2",
            "source_target_seed_pair_support": "1",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "32",
            "terminal_boundary_extension_bases": "152",
            "selected_terminal_extension_bases": "152",
            "selected_terminal_gap_closed_fraction": "0.363",
            "bridge_sequence": "AAAACCCCGGGG",
            "selected_read_support_fraction": "0.995",
            "selected_read_unsupported_kmers": "4",
            "selected_read_internal_unsupported_base_span_count": "1",
            "selected_read_longest_unsupported_base_span_bases": "25",
            "selected_terminal_extension_read_support_fraction": "0.969",
            "selected_terminal_extension_read_unsupported_kmers": "4",
            "selected_component_novel_kmers": "152",
            "selected_component_novel_pair_supported_kmers": "91",
            "selected_component_novel_pair_supported_fraction": "0.599",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "0",
            "selected_component_contained": "false",
        }

        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_pair_supported_kmers"] = "59"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_pair_supported_kmers"] = "91"
        row["selected_terminal_gap_closed_fraction"] = "0.069"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_short_gap_mate_terminal_pair_supported_extension_uses_local_read_gate(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=0,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_source_target_seed_pair_support=1,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            min_selected_terminal_extension_read_kmer_support_fraction=1.0,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_reverse_mate_zero_novel_terminal_bridge=False,
            reject_selected_terminal_source_reverse_mate_unpaired_novel_bridge=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=True,
            min_selected_component_novel_kmers=200,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_supported_kmers=120,
            min_selected_component_novel_pair_supported_fraction=0.9,
            min_selected_component_novel_source_pair_supported_kmers=10,
            min_selected_component_novel_source_pair_supported_fraction=0.1,
            max_selected_component_novel_kmers=40,
            allow_selected_mate_terminal_pair_supported_extension_bridge=False,
            allow_selected_short_gap_mate_terminal_pair_supported_extension_bridge=True,
            max_selected_short_gap_mate_terminal_pair_supported_extension_gap_bases=5,
            min_selected_short_gap_mate_terminal_pair_supported_extension_bases=70,
            max_selected_short_gap_mate_terminal_pair_supported_extension_bases=119,
            min_selected_short_gap_mate_terminal_pair_supported_extension_gap_closed_fraction=0.03,
            min_selected_short_gap_mate_terminal_pair_supported_extension_target_exact_boundary_pair_support=2,
            max_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_kmers=90,
            min_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_kmers=50,
            min_selected_short_gap_mate_terminal_pair_supported_extension_component_novel_pair_supported_fraction=0.6,
            min_selected_short_gap_mate_terminal_pair_supported_extension_read_support_fraction=0.988,
            max_selected_short_gap_mate_terminal_pair_supported_extension_read_unsupported_kmers=2,
            max_selected_short_gap_mate_terminal_pair_supported_extension_read_internal_unsupported_base_spans=1,
            max_selected_short_gap_mate_terminal_pair_supported_extension_read_longest_unsupported_base_span_bases=28,
            min_selected_short_gap_mate_terminal_pair_supported_extension_terminal_read_support_fraction=1.0,
            max_selected_short_gap_mate_terminal_pair_supported_extension_terminal_read_unsupported_kmers=0,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "terminal",
            "source_component_record": "mateA",
            "target_component_record": "terminalA",
            "target_orientation": "+",
            "source_mate_status": "unchained",
            "source_mate_source_candidate_count": "1",
            "terminal_record_occurrences": "1",
            "target_terminal_exact_boundary_pair_support": "2",
            "source_target_seed_pair_support": "0",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "4",
            "terminal_boundary_extension_bases": "79",
            "selected_terminal_extension_bases": "79",
            "selected_terminal_gap_closed_fraction": "0.037",
            "bridge_sequence": "AAAACCCCGGGG",
            "selected_read_support_fraction": "0.989",
            "selected_read_unsupported_kmers": "2",
            "selected_read_internal_unsupported_base_span_count": "1",
            "selected_read_longest_unsupported_base_span_bases": "26",
            "selected_terminal_extension_read_support_fraction": "1",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_novel_kmers": "79",
            "selected_component_novel_pair_supported_kmers": "51",
            "selected_component_novel_pair_supported_fraction": "0.646",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "0",
            "selected_component_contained": "false",
        }

        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        weak_pair = row.copy()
        weak_pair["selected_component_novel_pair_supported_kmers"] = "49"
        self.assertFalse(BRIDGES.selected_row_allowed(weak_pair, args))

        weak_terminal_read = row.copy()
        weak_terminal_read["selected_terminal_extension_read_support_fraction"] = "0.999"
        self.assertFalse(BRIDGES.selected_row_allowed(weak_terminal_read, args))

        long_gap = row.copy()
        long_gap["gap_equivalent_bases"] = "6"
        self.assertFalse(BRIDGES.selected_row_allowed(long_gap, args))

    def test_component_novel_pair_support_gate_counts_distinct_pairs(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=False,
            require_selected_terminal_source=False,
            require_selected_terminal_boundary_extension=False,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            selected_component_kmer_k=4,
            reject_selected_component_contained=False,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=1,
            min_selected_component_novel_pair_supported_fraction=1.0,
            max_selected_component_novel_kmers=None,
        )
        read_pairs = [
            ("AAAACCCCGTTT", "TTTT"),
            ("CCCGTTTGGGG", "AAAA"),
        ]
        pair_counts = BRIDGES.selected_component_read_pair_counts(read_pairs, args)
        evidence = BRIDGES.build_component_selection_evidence(
            [BRIDGES.FastaRecord("component1", "AAAACCCC")],
            args,
            pair_counts,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "bridge_sequence": "AAAACCCCGTTT",
        }

        BRIDGES.annotate_component_selection_evidence([row], args, None, evidence)

        novel = int(row["selected_component_novel_kmers"])
        self.assertGreater(novel, 0)
        self.assertEqual(row["selected_component_novel_pair_supported_kmers"], str(novel))
        self.assertEqual(row["selected_component_novel_pair_supported_fraction"], "1")
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        args.min_selected_component_novel_pair_support = 3
        BRIDGES.annotate_component_selection_evidence([row], args, None, evidence)

        self.assertEqual(row["selected_component_novel_pair_supported_kmers"], "0")
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_component_novel_source_pair_support_gate_requires_source_anchor(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=False,
            require_selected_terminal_source=False,
            require_selected_terminal_boundary_extension=False,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            selected_component_kmer_k=4,
            reject_selected_component_contained=False,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=None,
            min_selected_component_novel_pair_supported_fraction=None,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=1,
            min_selected_component_novel_source_pair_supported_fraction=1.0,
            max_selected_component_novel_kmers=None,
            scan_revcomp_reads=True,
        )
        read_pairs = [
            ("GGGGAAAATTTT", "CCCGTTT"),
            ("TTTTAAAAGGGG", "AAACCCGTTT"),
            ("AAAACCCGTTT", "GGGG"),
        ]
        pair_kmer_sets = BRIDGES.selected_component_read_pair_kmer_sets(
            read_pairs,
            args,
        )
        evidence = BRIDGES.build_component_selection_evidence(
            [BRIDGES.FastaRecord("component1", "AAAACCCC")],
            args,
            BRIDGES.selected_component_read_pair_counts_from_kmer_sets(pair_kmer_sets),
            read_pairs,
            pair_kmer_sets,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_seed": "AAAA",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "bridge_sequence": "AAAACCCCGTTT",
        }

        BRIDGES.annotate_component_selection_evidence([row], args, None, evidence)

        novel = int(row["selected_component_novel_kmers"])
        self.assertGreater(novel, 0)
        self.assertEqual(
            row["selected_component_novel_source_pair_supported_kmers"],
            str(novel),
        )
        self.assertEqual(
            row["selected_component_novel_source_pair_supported_fraction"],
            "1",
        )
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        args.min_selected_component_novel_source_pair_support = 3
        BRIDGES.annotate_component_selection_evidence([row], args, None, evidence)

        self.assertEqual(row["selected_component_novel_source_pair_supported_kmers"], "0")
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_component_novel_target_and_dual_seed_pair_support_are_annotated(
        self,
    ) -> None:
        args = SimpleNamespace(
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            selected_component_kmer_k=4,
            min_selected_component_novel_pair_support=1,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_target_pair_support=2,
            scan_revcomp_reads=False,
        )
        read_pairs = [
            ("AAAA", "CCCGTGA"),
            ("AAAA", "CCCGTGA"),
            ("TTTT", "CCCGTGA"),
            ("TTTT", "CCCGTGA"),
        ]
        pair_kmer_sets = BRIDGES.selected_component_read_pair_kmer_sets(
            read_pairs,
            args,
        )
        evidence = BRIDGES.build_component_selection_evidence(
            [BRIDGES.FastaRecord("component1", "AAAACCCC")],
            args,
            BRIDGES.selected_component_read_pair_counts_from_kmer_sets(pair_kmer_sets),
            read_pairs,
            pair_kmer_sets,
        )
        row = {
            "source_seed": "AAAA",
            "target_seed": "TTTT",
            "bridge_sequence": "AAAACCCCGTGA",
        }

        BRIDGES.annotate_component_selection_evidence([row], args, None, evidence)

        novel = int(row["selected_component_novel_kmers"])
        self.assertGreater(novel, 0)
        self.assertEqual(
            row["selected_component_novel_source_pair_supported_kmers"],
            str(novel),
        )
        self.assertEqual(
            row["selected_component_novel_target_pair_supported_kmers"],
            str(novel),
        )
        self.assertEqual(
            row["selected_component_novel_dual_seed_pair_supported_kmers"],
            str(novel),
        )
        self.assertEqual(
            row["selected_component_novel_dual_seed_pair_supported_fraction"],
            "1",
        )
        self.assertEqual(
            row["selected_component_novel_target_pair_supported_base_spans"],
            "5:12",
        )
        self.assertEqual(
            row["selected_component_novel_dual_seed_pair_supported_base_spans"],
            "5:12",
        )
        self.assertEqual(
            row["selected_component_novel_target_pair_supported_prefix_bases"],
            "0",
        )
        self.assertEqual(
            row["selected_component_novel_target_pair_supported_suffix_bases"],
            "7",
        )

        args.min_selected_component_novel_target_pair_support = 3
        BRIDGES.annotate_component_selection_evidence([row], args, None, evidence)

        self.assertEqual(row["selected_component_novel_target_pair_supported_kmers"], "0")
        self.assertEqual(row["selected_component_novel_dual_seed_pair_supported_kmers"], "0")
        self.assertEqual(
            row["selected_component_novel_target_pair_supported_base_spans"],
            "",
        )
        self.assertEqual(
            row["selected_component_novel_dual_seed_pair_supported_suffix_bases"],
            "0",
        )

    def test_fallback_alternate_walk_evidence_scores_noncurrent_path(self) -> None:
        terminal = BRIDGES.Segment(
            kind="terminal",
            record="terminalA",
            component_record="terminalA",
            seq="GGGAAA",
            terminal_sides="right",
            label="seedA",
            gene_id="gene1",
            transcripts="tx1",
            guard_roles="safe",
        )
        mate = BRIDGES.Segment(
            kind="mate",
            record="mate1",
            component_record="mate1",
            seq="TTTCCC",
            terminal_sides="",
            label="seedA",
            gene_id="gene1",
            transcripts="tx1",
            guard_roles="safe",
        )
        args = SimpleNamespace(
            max_extension_bases=12,
            max_states=1000,
            max_paths=8,
            ready_min_path_edge_count=99,
            require_safe=True,
            scan_revcomp_reads=False,
            fallback_alternate_max_paths=8,
            fallback_alternate_max_node_visits=4,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=3,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            selected_read_kmer_support_k=3,
            selected_read_kmer_support_min_count=1,
            selected_read_unsupported_island_trim="none",
            selected_component_kmer_k=3,
            min_selected_component_novel_pair_support=1,
            min_selected_component_novel_source_pair_support=1,
            min_selected_component_novel_target_pair_support=1,
        )
        source = BRIDGES.OrientedSegment(terminal, "+", terminal.seq)
        target = BRIDGES.OrientedSegment(mate, "+", mate.seq)
        graph = {
            "AAA": {"AAC": 2, "AAG": 2},
            "AAC": {"ACC": 2},
            "ACC": {"CCT": 2},
            "CCT": {"CTT": 2},
            "CTT": {"TTT": 2},
            "AAG": {"AGG": 2},
            "AGG": {"GGT": 2},
            "GGT": {"GTT": 2},
            "GTT": {"TTT": 2},
        }
        current_walk = BRIDGES.WalkPath(
            sequence="AAACCTTT",
            extension_bases=5,
            min_edge_count=2,
            states_visited=8,
            paths_found=2,
            state_limit_hit=False,
        )
        row = BRIDGES.result_row(
            source,
            target,
            "fallback_local_walk_bridge",
            "AAA",
            "TTT",
            current_walk,
            args,
            [],
            walk_k=3,
        )
        read_pairs = [
            ("AAA", "AAAGGTTT"),
            ("TTT", "AAAGGTTT"),
        ]
        pair_kmer_sets = BRIDGES.selected_component_read_pair_kmer_sets(
            read_pairs,
            args,
        )
        evidence = BRIDGES.build_component_selection_evidence(
            [
                BRIDGES.FastaRecord("terminalA", terminal.seq),
                BRIDGES.FastaRecord("mate1", mate.seq),
            ],
            args,
            BRIDGES.selected_component_read_pair_counts_from_kmer_sets(pair_kmer_sets),
            read_pairs,
            pair_kmer_sets,
        )
        BRIDGES.annotate_fallback_alternate_walk_evidence(
            row,
            source,
            target,
            graph,
            args,
            "AAA",
            "TTT",
            None,
            BRIDGES.selected_read_kmer_support_counts(
                [read for pair in read_pairs for read in pair],
                args,
            ),
            evidence,
            read_pairs,
            3,
        )

        self.assertEqual(row["fallback_alternate_walk_rows"], "1")
        self.assertEqual(
            row["fallback_alternate_best_target_pair_supported_base_spans"],
            "4:10",
        )
        self.assertEqual(
            row["fallback_alternate_best_dual_seed_pair_supported_base_spans"],
            "4:10",
        )
        self.assertEqual(row["fallback_alternate_best_component_novel_kmers"], "4")

    def test_source_anchored_zero_extension_stitch_bypasses_seed_extension_and_max_novel(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=2,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_added_bases=None,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=0.99,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=0.5,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=30,
            min_selected_component_novel_source_pair_supported_fraction=0.3,
            max_selected_component_novel_kmers=10,
            allow_selected_source_anchored_zero_extension_stitch=False,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_terminal_exact_boundary_pair_support": "3",
            "target_mate_source_candidate_count": "2",
            "target_mate_min_overlap_bases": "43",
            "source_target_seed_pair_support": "0",
            "source_bases": "5",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "28",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "bridge_sequence": "AAAACCCCGGGGTTTT",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "135",
            "selected_component_novel_fraction": "0.8",
            "selected_component_novel_pair_supported_kmers": "135",
            "selected_component_novel_pair_supported_fraction": "1",
            "selected_component_novel_source_pair_supported_kmers": "48",
            "selected_component_novel_source_pair_supported_fraction": "0.355555555556",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_source_anchored_zero_extension_stitch = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))
        selected = BRIDGES.select_materialization_rows(
            [
                row
                | {
                    "materialization_ready": "true",
                    "source_component_record": "terminalA",
                    "target_component_record": "mateA",
                    "source_bases": "5",
                    "path_min_edge_count": "1",
                    "source_orientation": "+",
                    "target_orientation": "-",
                    "source_record": "terminalA",
                    "target_record": "mateA",
                }
            ],
            args,
            set(),
            None,
        )
        self.assertEqual(len(selected), 1)
        self.assertEqual(selected[0]["added_bases"], "11")
        self.assertEqual(selected[0]["materialized_bases"], "16")

        args.min_selected_added_bases = 12
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.min_selected_added_bases = 11
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        args.min_selected_added_bases = None
        row["selected_component_novel_source_pair_supported_kmers"] = "29"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_source_pair_supported_kmers"] = "48"
        row["target_mate_min_overlap_bases"] = "39"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_source_anchored_contained_terminal_extension_bypasses_seed_and_max_novel(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=2,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=0.99,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=0.5,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=30,
            min_selected_component_novel_source_pair_supported_fraction=0.3,
            max_selected_component_novel_kmers=10,
            allow_selected_source_anchored_zero_extension_stitch=False,
            allow_selected_contained_terminal_boundary_extension=False,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_terminal_exact_boundary_pair_support": "3",
            "target_mate_source_candidate_count": "2",
            "target_mate_min_overlap_bases": "43",
            "source_target_seed_pair_support": "0",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "28",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "135",
            "bridge_sequence": "AAAACCCCGGGGTTTT",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "1",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "135",
            "selected_component_novel_fraction": "0.8",
            "selected_component_novel_pair_supported_kmers": "135",
            "selected_component_novel_pair_supported_fraction": "1",
            "selected_component_novel_source_pair_supported_kmers": "48",
            "selected_component_novel_source_pair_supported_fraction": "0.355555555556",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_contained_terminal_boundary_extension = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_source_pair_supported_fraction"] = "0.29"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_low_novel_seed_pair_terminal_extension_bypasses_singleton_pair_gates(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=0.99,
            max_selected_read_unsupported_kmers=1,
            max_selected_read_internal_unsupported_base_spans=1,
            max_selected_read_longest_unsupported_base_span_bases=15,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=1,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=0.5,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=30,
            min_selected_component_novel_source_pair_supported_fraction=0.3,
            max_selected_component_novel_kmers=10,
            allow_selected_source_anchored_zero_extension_stitch=False,
            allow_selected_contained_terminal_boundary_extension=False,
            allow_selected_low_novel_seed_pair_terminal_extension=False,
            max_selected_low_novel_seed_pair_component_novel_kmers=1,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "target_mate_status": "unchained",
            "source_terminal_exact_boundary_pair_support": "2",
            "target_mate_source_candidate_count": "1",
            "target_mate_min_overlap_bases": "0",
            "source_target_seed_pair_support": "1",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "51",
            "terminal_boundary_extension_bases": "126",
            "selected_terminal_extension_bases": "126",
            "bridge_sequence": "AAAACCCCGGGGTTTT",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "1",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "1",
            "selected_component_novel_fraction": "0.0025",
            "selected_component_novel_pair_supported_kmers": "0",
            "selected_component_novel_pair_supported_fraction": "0",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "0",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_low_novel_seed_pair_terminal_extension = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_kmers"] = "2"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_kmers"] = "1"
        row["source_target_seed_pair_support"] = "0"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["source_target_seed_pair_support"] = "1"
        row["target_mate_status"] = "chained"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["target_mate_status"] = "unchained"
        row["selected_read_unsupported_kmers"] = "1"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_retained_terminal_target_zero_novel_bridge_bypasses_source_and_extension(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=0.5,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=30,
            min_selected_component_novel_source_pair_supported_fraction=0.3,
            max_selected_component_novel_kmers=1,
            allow_selected_source_anchored_zero_extension_stitch=False,
            allow_selected_contained_terminal_boundary_extension=False,
            allow_selected_low_novel_seed_pair_terminal_extension=False,
            max_selected_low_novel_seed_pair_component_novel_kmers=1,
            allow_selected_retained_terminal_target_zero_novel_bridge=False,
            max_selected_retained_terminal_target_gap_bases=1,
            min_selected_retained_terminal_target_exact_boundary_pair_support=1,
            drop_selected_contained_terminal_records=False,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "terminal",
            "source_terminal_exact_boundary_pair_support": "0",
            "target_terminal_exact_boundary_pair_support": "1",
            "target_terminal_gap_bases": "1",
            "target_mate_source_candidate_count": "0",
            "target_mate_min_overlap_bases": "0",
            "source_target_seed_pair_support": "1",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "51",
            "terminal_record_occurrences": "1",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "bridge_sequence": "AAAACCCCGGGGTTTT",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "0",
            "selected_component_novel_fraction": "0",
            "selected_component_novel_pair_supported_kmers": "0",
            "selected_component_novel_pair_supported_fraction": "1",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "1",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_retained_terminal_target_zero_novel_bridge = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        args.drop_selected_contained_terminal_records = True
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.drop_selected_contained_terminal_records = False
        row["target_terminal_gap_bases"] = "2"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["target_terminal_gap_bases"] = "1"
        row["selected_read_unsupported_kmers"] = "1"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_terminal_target_pair_supported_mate_bridge_bypasses_guarded_gates(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=0.5,
            min_selected_component_novel_source_pair_supported_kmers=30,
            min_selected_component_novel_source_pair_supported_fraction=0.3,
            max_selected_component_novel_kmers=1,
            allow_selected_source_anchored_zero_extension_stitch=False,
            allow_selected_contained_terminal_boundary_extension=False,
            allow_selected_low_novel_seed_pair_terminal_extension=False,
            max_selected_low_novel_seed_pair_component_novel_kmers=1,
            allow_selected_retained_terminal_target_zero_novel_bridge=False,
            max_selected_retained_terminal_target_gap_bases=1,
            min_selected_retained_terminal_target_exact_boundary_pair_support=1,
            allow_selected_terminal_target_pair_supported_mate_bridge=False,
            max_selected_terminal_target_pair_supported_mate_bridge_gap_bases=30,
            max_selected_terminal_target_pair_supported_mate_bridge_component_novel_kmers=15,
            min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_kmers=9,
            min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_fraction=1.0,
            min_selected_terminal_target_pair_supported_mate_bridge_target_exact_boundary_pair_support=1,
            min_selected_terminal_target_pair_supported_mate_bridge_chained_source_overlap_bases=60,
            drop_terminal_records=False,
            drop_selected_contained_terminal_records=False,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "terminal",
            "source_component_record": "partial_terminal_mate_single_296",
            "target_component_record": "partial_terminal_extension_11",
            "source_terminal_exact_boundary_pair_support": "0",
            "target_terminal_exact_boundary_pair_support": "1",
            "target_terminal_gap_bases": "9",
            "source_mate_status": "unchained",
            "source_mate_source_candidate_count": "1",
            "source_mate_min_overlap_bases": "0",
            "target_mate_source_candidate_count": "0",
            "target_mate_min_overlap_bases": "0",
            "source_target_seed_pair_support": "0",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "23",
            "terminal_record_occurrences": "1",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "bridge_sequence": "AAAACCCCGGGGTTTTAAAACCCC",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "14",
            "selected_component_novel_fraction": "0.06",
            "selected_component_novel_pair_supported_kmers": "14",
            "selected_component_novel_pair_supported_fraction": "1",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "0",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_terminal_target_pair_supported_mate_bridge = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        args.drop_terminal_records = True
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.drop_terminal_records = False
        row["selected_component_novel_pair_supported_fraction"] = "0.99"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_pair_supported_fraction"] = "1"
        row["gap_equivalent_bases"] = "31"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["gap_equivalent_bases"] = "23"
        row["source_mate_status"] = "chained"
        row["source_mate_source_candidate_count"] = "2"
        row["source_mate_min_overlap_bases"] = "20"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["source_mate_min_overlap_bases"] = "60"
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

    def test_paired_mate_chain_bridge_bypasses_terminal_gates(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=0.5,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=30,
            min_selected_component_novel_source_pair_supported_fraction=0.3,
            max_selected_component_novel_kmers=1,
            allow_selected_source_anchored_zero_extension_stitch=False,
            allow_selected_contained_terminal_boundary_extension=False,
            allow_selected_low_novel_seed_pair_terminal_extension=False,
            max_selected_low_novel_seed_pair_component_novel_kmers=1,
            allow_selected_retained_terminal_target_zero_novel_bridge=False,
            max_selected_retained_terminal_target_gap_bases=1,
            min_selected_retained_terminal_target_exact_boundary_pair_support=1,
            allow_selected_paired_mate_chain_bridge=False,
            min_selected_paired_mate_chain_total_source_candidate_count=3,
            min_selected_paired_mate_chain_max_overlap_bases=20,
            drop_selected_contained_terminal_records=False,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "mate",
            "source_component_record": "partial_terminal_mate_single_294",
            "target_component_record": "partial_terminal_mate_chain_38",
            "source_terminal_exact_boundary_pair_support": "0",
            "target_mate_source_candidate_count": "2",
            "target_mate_min_overlap_bases": "29",
            "source_mate_source_candidate_count": "1",
            "source_mate_min_overlap_bases": "0",
            "source_target_seed_pair_support": "0",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "33",
            "terminal_record_occurrences": "0",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "bridge_sequence": "AAAACCCCGGGGTTTTAAAACCCC",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "44",
            "selected_component_novel_fraction": "0.2",
            "selected_component_novel_pair_supported_kmers": "31",
            "selected_component_novel_pair_supported_fraction": "0.70",
            "selected_component_novel_source_pair_supported_kmers": "31",
            "selected_component_novel_source_pair_supported_fraction": "0.70",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_paired_mate_chain_bridge = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["target_mate_min_overlap_bases"] = "19"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["target_mate_min_overlap_bases"] = "29"
        row["target_mate_source_candidate_count"] = "1"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["target_mate_source_candidate_count"] = "2"
        row["selected_component_novel_source_pair_supported_kmers"] = "29"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_source_pair_supported_kmers"] = "31"
        row["selected_component_contained"] = "true"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_low_novel_chained_mate_bridge_bypasses_terminal_and_max_novel_gates(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=1,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=True,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=1,
            min_selected_component_novel_pair_supported_kmers=1,
            min_selected_component_novel_pair_supported_fraction=1.0,
            min_selected_component_novel_source_pair_support=1,
            min_selected_component_novel_source_pair_supported_kmers=1,
            min_selected_component_novel_source_pair_supported_fraction=1.0,
            max_selected_component_novel_kmers=1,
            allow_selected_source_anchored_zero_extension_stitch=False,
            allow_selected_contained_terminal_boundary_extension=False,
            allow_selected_low_novel_seed_pair_terminal_extension=False,
            max_selected_low_novel_seed_pair_component_novel_kmers=1,
            allow_selected_retained_terminal_target_zero_novel_bridge=False,
            max_selected_retained_terminal_target_gap_bases=1,
            min_selected_retained_terminal_target_exact_boundary_pair_support=1,
            allow_selected_terminal_target_pair_supported_mate_bridge=False,
            max_selected_terminal_target_pair_supported_mate_bridge_gap_bases=30,
            max_selected_terminal_target_pair_supported_mate_bridge_component_novel_kmers=15,
            min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_kmers=9,
            min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_fraction=1.0,
            min_selected_terminal_target_pair_supported_mate_bridge_target_exact_boundary_pair_support=1,
            min_selected_terminal_target_pair_supported_mate_bridge_chained_source_overlap_bases=60,
            allow_selected_mate_terminal_zero_novel_extension_bridge=False,
            max_selected_mate_terminal_zero_novel_extension_gap_bases=30,
            min_selected_mate_terminal_zero_novel_extension_bases=100,
            min_selected_mate_terminal_zero_novel_extension_seed_pair_support=1,
            min_selected_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support=1,
            min_selected_mate_terminal_zero_novel_extension_chained_source_candidate_count=2,
            min_selected_mate_terminal_zero_novel_extension_chained_overlap_bases=50,
            allow_selected_low_novel_chained_mate_bridge=False,
            max_selected_low_novel_chained_mate_bridge_gap_bases=20,
            max_selected_low_novel_chained_mate_bridge_component_novel_kmers=20,
            min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_kmers=10,
            min_selected_low_novel_chained_mate_bridge_component_novel_pair_supported_fraction=1.0,
            min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_kmers=10,
            min_selected_low_novel_chained_mate_bridge_component_novel_source_pair_supported_fraction=1.0,
            min_selected_low_novel_chained_mate_bridge_chained_source_candidate_count=2,
            min_selected_low_novel_chained_mate_bridge_chained_overlap_bases=50,
            allow_selected_paired_mate_chain_bridge=False,
            min_selected_paired_mate_chain_total_source_candidate_count=3,
            min_selected_paired_mate_chain_max_overlap_bases=20,
            allow_selected_high_sourcepair_paired_mate_chain_bridge=False,
            min_selected_high_sourcepair_paired_mate_chain_total_source_candidate_count=5,
            min_selected_high_sourcepair_paired_mate_chain_min_overlap_bases=30,
            max_selected_high_sourcepair_paired_mate_chain_component_novel_kmers=30,
            min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_kmers=6,
            min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_fraction=0.2,
            min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_kmers=20,
            min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_fraction=0.8,
            allow_selected_seed_pair_mate_singleton_bridge=False,
            min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers=20,
            min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction=0.5,
            allow_selected_low_novel_seed_pair_mate_singleton_bridge=False,
            max_selected_low_novel_seed_pair_mate_singleton_component_novel_kmers=15,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_kmers=10,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_fraction=1.0,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers=10,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction=1.0,
            allow_selected_near_gap_pair_supported_mate_singleton_bridge=False,
            max_selected_near_gap_pair_supported_mate_singleton_gap_bases=1,
            max_selected_near_gap_pair_supported_mate_singleton_component_novel_kmers=150,
            min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers=60,
            min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction=0.5,
            allow_selected_tight_gap_pair_supported_mate_singleton_bridge=False,
            max_selected_tight_gap_pair_supported_mate_singleton_gap_bases=20,
            max_selected_tight_gap_pair_supported_mate_singleton_component_novel_kmers=20,
            min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers=10,
            min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction=1.0,
            allow_selected_zero_novel_mate_chain_order_bridge=False,
            max_selected_zero_novel_mate_chain_order_gap_bases=20,
            min_selected_zero_novel_mate_chain_order_overlap_bases=1,
            min_selected_zero_novel_mate_chain_order_chained_source_candidate_count=2,
            min_selected_zero_novel_mate_chain_order_chained_overlap_bases=50,
            allow_selected_zero_novel_contained_mate_subpath_bridge=False,
            min_selected_zero_novel_contained_mate_subpath_gap_bases=1,
            max_selected_zero_novel_contained_mate_subpath_gap_bases=80,
            min_selected_zero_novel_contained_mate_subpath_bases=50,
            min_selected_zero_novel_contained_mate_subpath_path_edge_count=2,
            min_selected_zero_novel_contained_mate_subpath_containing_record_count=1,
            reject_selected_zero_novel_contained_stitch_subpaths=False,
            drop_selected_contained_terminal_records=False,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "mate",
            "source_component_record": "partial_terminal_mate_single_163",
            "target_component_record": "partial_terminal_mate_chain_73",
            "source_terminal_exact_boundary_pair_support": "0",
            "source_mate_status": "unchained",
            "target_mate_status": "chained",
            "source_mate_source_candidate_count": "1",
            "source_mate_min_overlap_bases": "0",
            "target_mate_source_candidate_count": "2",
            "target_mate_min_overlap_bases": "58",
            "source_target_seed_pair_support": "0",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "14",
            "terminal_record_occurrences": "0",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "bridge_sequence": "AAAACCCCGGGGTTTTAAAACCCC",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "17",
            "selected_component_novel_fraction": "0.07",
            "selected_component_novel_pair_supported_kmers": "17",
            "selected_component_novel_pair_supported_fraction": "1",
            "selected_component_novel_source_pair_supported_kmers": "17",
            "selected_component_novel_source_pair_supported_fraction": "1",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_low_novel_chained_mate_bridge = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_pair_supported_fraction"] = "0.99"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_pair_supported_fraction"] = "1"
        row["selected_component_novel_kmers"] = "21"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_kmers"] = "17"
        row["gap_equivalent_bases"] = "21"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["gap_equivalent_bases"] = "14"
        row["target_mate_min_overlap_bases"] = "49"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["target_mate_min_overlap_bases"] = "58"
        row["source_mate_source_candidate_count"] = "2"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_zero_novel_terminal_mate_junction_bridge_bypasses_extension_and_novel_gate(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=1,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=True,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=1,
            min_selected_component_novel_pair_supported_kmers=1,
            min_selected_component_novel_pair_supported_fraction=1.0,
            min_selected_component_novel_source_pair_support=1,
            min_selected_component_novel_source_pair_supported_kmers=1,
            min_selected_component_novel_source_pair_supported_fraction=1.0,
            max_selected_component_novel_kmers=1,
            allow_selected_zero_novel_terminal_mate_junction_bridge=False,
            max_selected_zero_novel_terminal_mate_junction_gap_bases=160,
            max_selected_zero_novel_terminal_mate_junction_terminal_source_gap_bases=0,
            min_selected_zero_novel_terminal_mate_junction_source_exact_boundary_pair_support=3,
            min_selected_zero_novel_terminal_mate_junction_target_exact_boundary_pair_support=1,
            min_selected_zero_novel_terminal_mate_junction_source_target_seed_pair_support=2,
            min_selected_zero_novel_terminal_mate_junction_chained_source_candidate_count=3,
            min_selected_zero_novel_terminal_mate_junction_chained_overlap_bases=20,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "terminal",
            "source_component_record": "partial_terminal_mate_single_154",
            "target_component_record": "partial_terminal_extension_39",
            "source_terminal_exact_boundary_pair_support": "0",
            "target_terminal_exact_boundary_pair_support": "1",
            "source_mate_status": "unchained",
            "target_mate_status": "",
            "source_mate_source_candidate_count": "1",
            "source_mate_min_overlap_bases": "0",
            "target_mate_source_candidate_count": "0",
            "target_mate_min_overlap_bases": "0",
            "source_target_seed_pair_support": "2",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "138",
            "terminal_record_occurrences": "1",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "bridge_sequence": "AAAACCCCGGGGTTTT",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_terminal_extension_carrier_duplicate": "false",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "0",
            "selected_component_novel_fraction": "0",
            "selected_component_novel_pair_supported_kmers": "0",
            "selected_component_novel_pair_supported_fraction": "1",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "1",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_zero_novel_terminal_mate_junction_bridge = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["source_target_seed_pair_support"] = "1"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["source_mate_status"] = "chained"
        row["source_mate_source_candidate_count"] = "3"
        row["source_mate_min_overlap_bases"] = "20"
        row["source_target_seed_pair_support"] = "0"
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["selected_read_unsupported_kmers"] = "1"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        terminal_source = row.copy()
        terminal_source.update(
            {
                "source_kind": "terminal",
                "target_kind": "mate",
                "source_component_record": "terminalA",
                "target_component_record": "mateA",
                "source_terminal_exact_boundary_pair_support": "3",
                "target_terminal_exact_boundary_pair_support": "0",
                "source_mate_status": "",
                "target_mate_status": "unchained",
                "source_mate_source_candidate_count": "0",
                "source_mate_min_overlap_bases": "0",
                "target_mate_source_candidate_count": "1",
                "target_mate_min_overlap_bases": "0",
                "selected_read_unsupported_kmers": "0",
                "gap_equivalent_bases": "0",
            }
        )
        self.assertTrue(BRIDGES.selected_row_allowed(terminal_source, args))

        terminal_source["gap_equivalent_bases"] = "1"
        self.assertFalse(BRIDGES.selected_row_allowed(terminal_source, args))

    def test_long_pair_supported_terminal_mate_gap_allows_pair_supported_long_gap(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_safe=False,
            walk_k=13,
            ready_min_path_edge_count=2,
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=1,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=True,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=1,
            min_selected_component_novel_pair_supported_kmers=1,
            min_selected_component_novel_pair_supported_fraction=1.0,
            min_selected_component_novel_source_pair_support=1,
            min_selected_component_novel_source_pair_supported_kmers=1,
            min_selected_component_novel_source_pair_supported_fraction=1.0,
            max_selected_component_novel_kmers=1,
            allow_selected_zero_novel_terminal_mate_junction_bridge=False,
            max_selected_zero_novel_terminal_mate_junction_gap_bases=160,
            max_selected_zero_novel_terminal_mate_junction_terminal_source_gap_bases=0,
            min_selected_zero_novel_terminal_mate_junction_source_exact_boundary_pair_support=3,
            min_selected_zero_novel_terminal_mate_junction_target_exact_boundary_pair_support=1,
            min_selected_zero_novel_terminal_mate_junction_source_target_seed_pair_support=2,
            min_selected_zero_novel_terminal_mate_junction_chained_source_candidate_count=3,
            min_selected_zero_novel_terminal_mate_junction_chained_overlap_bases=20,
            allow_selected_long_pair_supported_terminal_mate_gap_bridge=True,
            max_selected_long_pair_supported_terminal_mate_gap_bases=600,
            min_selected_long_pair_supported_terminal_mate_source_exact_boundary_pair_support=1,
            min_selected_long_pair_supported_terminal_mate_chained_target_candidate_count=3,
            min_selected_long_pair_supported_terminal_mate_chained_target_overlap_bases=30,
            min_selected_long_pair_supported_terminal_mate_component_novel_kmers=200,
            max_selected_long_pair_supported_terminal_mate_component_novel_kmers=260,
            min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_kmers=200,
            min_selected_long_pair_supported_terminal_mate_component_novel_pair_supported_fraction=0.95,
            min_selected_long_pair_supported_terminal_mate_read_support_fraction=0.989,
            max_selected_long_pair_supported_terminal_mate_read_unsupported_kmers=9,
            max_selected_long_pair_supported_terminal_mate_read_internal_unsupported_base_spans=1,
            max_selected_long_pair_supported_terminal_mate_read_longest_unsupported_base_span_bases=35,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_orientation": "+",
            "target_orientation": "+",
            "source_component_record": "terminalA",
            "target_component_record": "mateA",
            "source_terminal_exact_boundary_pair_support": "1",
            "target_terminal_exact_boundary_pair_support": "0",
            "source_mate_status": "",
            "target_mate_status": "chained",
            "source_mate_source_candidate_count": "0",
            "source_mate_min_overlap_bases": "0",
            "target_mate_source_candidate_count": "3",
            "target_mate_min_overlap_bases": "31",
            "source_target_seed_pair_support": "0",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "552",
            "terminal_record_occurrences": "1",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "bridge_sequence": "A" * 922,
            "selected_read_support_fraction": "0.989977728285",
            "selected_read_unsupported_kmers": "9",
            "selected_read_internal_unsupported_base_span_count": "1",
            "selected_read_longest_unsupported_base_span_bases": "33",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_terminal_extension_carrier_duplicate": "false",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "230",
            "selected_component_novel_fraction": "0.256124721604",
            "selected_component_novel_pair_supported_kmers": "221",
            "selected_component_novel_pair_supported_fraction": "0.960869565217",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "0",
        }

        self.assertTrue(
            BRIDGES.long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
                row,
                args,
            )
        )
        self.assertFalse(
            BRIDGES.zero_novel_terminal_mate_junction_bridge_selection_allowed(row, args)
        )
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))
        self.assertIn(
            "allow_long_pair_supported_terminal_mate_gap_bridge",
            BRIDGES.selection_reason(args),
        )

        reverse_target = row.copy()
        reverse_target["target_orientation"] = "-"
        self.assertFalse(
            BRIDGES.long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
                reverse_target,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(reverse_target, args))

        weak_pair_support = row.copy()
        weak_pair_support["selected_component_novel_pair_supported_fraction"] = "0.94"
        self.assertFalse(
            BRIDGES.long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
                weak_pair_support,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(weak_pair_support, args))

        long_island = row.copy()
        long_island["selected_read_longest_unsupported_base_span_bases"] = "36"
        self.assertFalse(
            BRIDGES.long_pair_supported_terminal_mate_gap_bridge_selection_allowed(
                long_island,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(long_island, args))

    def test_long_terminal_mate_extension_bridge_bypasses_novel_cap_only_with_full_support(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=5,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=2,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=120,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=True,
            min_selected_component_novel_kmers=30,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=1,
            min_selected_component_novel_pair_supported_kmers=30,
            min_selected_component_novel_pair_supported_fraction=1.0,
            min_selected_component_novel_source_pair_support=1,
            min_selected_component_novel_source_pair_supported_kmers=30,
            min_selected_component_novel_source_pair_supported_fraction=1.0,
            max_selected_component_novel_kmers=1,
            allow_selected_long_terminal_mate_extension_bridge=False,
            min_selected_long_terminal_mate_extension_bases=100,
            min_selected_long_terminal_mate_extension_gap_closed_fraction=1.0,
            max_selected_long_terminal_mate_extension_gap_bases=160,
            max_selected_long_terminal_mate_extension_component_novel_kmers=30,
            min_selected_long_terminal_mate_extension_component_novel_pair_supported_fraction=1.0,
            min_selected_long_terminal_mate_extension_component_novel_source_pair_supported_fraction=1.0,
            reject_selected_reverse_mate_zero_novel_long_extension=True,
            min_selected_long_terminal_mate_extension_source_exact_boundary_pair_support=3,
            min_selected_long_terminal_mate_extension_seed_pair_support=1,
            min_selected_long_terminal_mate_extension_chained_target_candidate_count=3,
            min_selected_long_terminal_mate_extension_chained_target_overlap_bases=50,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_component_record": "partial_terminal_extension_29",
            "target_component_record": "partial_terminal_mate_single_298",
            "target_orientation": "+",
            "source_terminal_exact_boundary_pair_support": "4",
            "target_terminal_exact_boundary_pair_support": "0",
            "source_terminal_gap_bases": "156",
            "target_terminal_gap_bases": "0",
            "source_mate_status": "",
            "target_mate_status": "unchained",
            "source_mate_source_candidate_count": "0",
            "source_mate_min_overlap_bases": "0",
            "target_mate_source_candidate_count": "1",
            "target_mate_min_overlap_bases": "0",
            "source_target_seed_pair_support": "1",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "118",
            "terminal_record_occurrences": "1",
            "terminal_boundary_extension_bases": "193",
            "selected_terminal_extension_bases": "193",
            "selected_terminal_gap_closed_fraction": "1",
            "bridge_sequence": "A" * 345,
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "1",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_terminal_extension_carrier_duplicate": "false",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "25",
            "selected_component_novel_fraction": "0.072",
            "selected_component_novel_pair_supported_kmers": "25",
            "selected_component_novel_pair_supported_fraction": "1",
            "selected_component_novel_source_pair_supported_kmers": "25",
            "selected_component_novel_source_pair_supported_fraction": "1",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_long_terminal_mate_extension_bridge = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_source_pair_supported_fraction"] = "0.99"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_source_pair_supported_fraction"] = "1"
        row["source_target_seed_pair_support"] = "0"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["source_target_seed_pair_support"] = "1"
        row["selected_terminal_gap_closed_fraction"] = "0.99"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_terminal_gap_closed_fraction"] = "1"
        row["gap_equivalent_bases"] = "161"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["gap_equivalent_bases"] = "118"
        row["target_mate_status"] = "chained"
        row["target_mate_source_candidate_count"] = "3"
        row["target_mate_min_overlap_bases"] = "50"
        row["selected_component_novel_kmers"] = "0"
        row["selected_component_novel_pair_supported_fraction"] = "0"
        row["selected_component_novel_source_pair_supported_fraction"] = "0"
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["target_orientation"] = "-"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.reject_selected_reverse_mate_zero_novel_long_extension = False
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        args.reject_selected_reverse_mate_zero_novel_long_extension = True
        row["target_orientation"] = "+"
        row["target_mate_source_candidate_count"] = "2"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_high_sourcepair_paired_mate_chain_bridge_bypasses_terminal_gates(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=1,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=0.5,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=30,
            min_selected_component_novel_source_pair_supported_fraction=0.3,
            max_selected_component_novel_kmers=1,
            allow_selected_source_anchored_zero_extension_stitch=False,
            allow_selected_contained_terminal_boundary_extension=False,
            allow_selected_low_novel_seed_pair_terminal_extension=False,
            max_selected_low_novel_seed_pair_component_novel_kmers=1,
            allow_selected_retained_terminal_target_zero_novel_bridge=False,
            max_selected_retained_terminal_target_gap_bases=1,
            min_selected_retained_terminal_target_exact_boundary_pair_support=1,
            allow_selected_paired_mate_chain_bridge=False,
            min_selected_paired_mate_chain_total_source_candidate_count=3,
            min_selected_paired_mate_chain_max_overlap_bases=20,
            allow_selected_high_sourcepair_paired_mate_chain_bridge=False,
            min_selected_high_sourcepair_paired_mate_chain_total_source_candidate_count=5,
            min_selected_high_sourcepair_paired_mate_chain_min_overlap_bases=30,
            max_selected_high_sourcepair_paired_mate_chain_component_novel_kmers=30,
            min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_kmers=6,
            min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_fraction=0.2,
            min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_kmers=20,
            min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_fraction=0.8,
            allow_selected_seed_pair_mate_singleton_bridge=False,
            min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers=20,
            min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction=0.5,
            drop_selected_contained_terminal_records=False,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "mate",
            "source_component_record": "partial_terminal_mate_chain_77",
            "target_component_record": "partial_terminal_mate_chain_12",
            "source_terminal_exact_boundary_pair_support": "0",
            "target_mate_source_candidate_count": "3",
            "target_mate_min_overlap_bases": "30",
            "source_mate_status": "chained",
            "target_mate_status": "chained",
            "source_mate_source_candidate_count": "2",
            "source_mate_min_overlap_bases": "67",
            "source_target_seed_pair_support": "0",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "14",
            "terminal_record_occurrences": "0",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "bridge_sequence": "AAAACCCCGGGGTTTTAAAACCCC",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "27",
            "selected_component_novel_fraction": "0.117",
            "selected_component_novel_pair_supported_kmers": "6",
            "selected_component_novel_pair_supported_fraction": "0.222",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "0",
            "selected_component_novel_single_source_pair_supported_kmers": "27",
            "selected_component_novel_single_source_pair_supported_fraction": "1",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_high_sourcepair_paired_mate_chain_bridge = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_single_source_pair_supported_fraction"] = "0.79"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_single_source_pair_supported_fraction"] = "1"
        row["target_mate_status"] = "unchained"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["target_mate_status"] = "chained"
        row["selected_component_novel_kmers"] = "31"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_seed_pair_mate_singleton_bridge_bypasses_terminal_gates(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=0.5,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=30,
            min_selected_component_novel_source_pair_supported_fraction=0.3,
            max_selected_component_novel_kmers=1,
            allow_selected_source_anchored_zero_extension_stitch=False,
            allow_selected_contained_terminal_boundary_extension=False,
            allow_selected_low_novel_seed_pair_terminal_extension=False,
            max_selected_low_novel_seed_pair_component_novel_kmers=1,
            allow_selected_retained_terminal_target_zero_novel_bridge=False,
            max_selected_retained_terminal_target_gap_bases=1,
            min_selected_retained_terminal_target_exact_boundary_pair_support=1,
            allow_selected_paired_mate_chain_bridge=False,
            min_selected_paired_mate_chain_total_source_candidate_count=3,
            min_selected_paired_mate_chain_max_overlap_bases=20,
            allow_selected_seed_pair_mate_singleton_bridge=False,
            min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers=20,
            min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction=0.5,
            drop_selected_contained_terminal_records=False,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "mate",
            "source_component_record": "partial_terminal_mate_single_99",
            "target_component_record": "partial_terminal_mate_single_294",
            "source_terminal_exact_boundary_pair_support": "0",
            "target_mate_source_candidate_count": "1",
            "target_mate_min_overlap_bases": "0",
            "source_mate_status": "unchained",
            "target_mate_status": "unchained",
            "source_mate_source_candidate_count": "1",
            "source_mate_min_overlap_bases": "0",
            "source_target_seed_pair_support": "1",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "48",
            "terminal_record_occurrences": "0",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "bridge_sequence": "AAAACCCCGGGGTTTTAAAACCCC",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "39",
            "selected_component_novel_fraction": "0.21",
            "selected_component_novel_pair_supported_kmers": "26",
            "selected_component_novel_pair_supported_fraction": "0.66",
            "selected_component_novel_source_pair_supported_kmers": "22",
            "selected_component_novel_source_pair_supported_fraction": "0.56",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_seed_pair_mate_singleton_bridge = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["source_target_seed_pair_support"] = "0"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["source_target_seed_pair_support"] = "1"
        row["selected_component_novel_source_pair_supported_kmers"] = "19"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_source_pair_supported_kmers"] = "22"
        row["selected_component_novel_source_pair_supported_fraction"] = "0.49"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_source_pair_supported_fraction"] = "0.56"
        row["target_mate_status"] = "chained"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_low_novel_seed_pair_mate_singleton_bridge_bypasses_component_gates(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=0.5,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=30,
            min_selected_component_novel_source_pair_supported_fraction=0.3,
            max_selected_component_novel_kmers=1,
            allow_selected_source_anchored_zero_extension_stitch=False,
            allow_selected_contained_terminal_boundary_extension=False,
            allow_selected_low_novel_seed_pair_terminal_extension=False,
            max_selected_low_novel_seed_pair_component_novel_kmers=1,
            allow_selected_retained_terminal_target_zero_novel_bridge=False,
            max_selected_retained_terminal_target_gap_bases=1,
            min_selected_retained_terminal_target_exact_boundary_pair_support=1,
            allow_selected_paired_mate_chain_bridge=False,
            min_selected_paired_mate_chain_total_source_candidate_count=3,
            min_selected_paired_mate_chain_max_overlap_bases=20,
            allow_selected_seed_pair_mate_singleton_bridge=False,
            min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers=20,
            min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction=0.5,
            allow_selected_low_novel_seed_pair_mate_singleton_bridge=False,
            max_selected_low_novel_seed_pair_mate_singleton_component_novel_kmers=15,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_kmers=10,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_fraction=1.0,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers=10,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction=1.0,
            drop_selected_contained_terminal_records=False,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "mate",
            "source_component_record": "partial_terminal_mate_single_221",
            "target_component_record": "partial_terminal_mate_single_149",
            "source_terminal_exact_boundary_pair_support": "0",
            "target_mate_source_candidate_count": "1",
            "target_mate_min_overlap_bases": "0",
            "source_mate_status": "unchained",
            "target_mate_status": "unchained",
            "source_mate_source_candidate_count": "1",
            "source_mate_min_overlap_bases": "0",
            "source_target_seed_pair_support": "1",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "46",
            "terminal_record_occurrences": "0",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "bridge_sequence": "AAAACCCCGGGGTTTTAAAACCCC",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "11",
            "selected_component_novel_fraction": "0.08",
            "selected_component_novel_pair_supported_kmers": "11",
            "selected_component_novel_pair_supported_fraction": "1",
            "selected_component_novel_source_pair_supported_kmers": "11",
            "selected_component_novel_source_pair_supported_fraction": "1",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_low_novel_seed_pair_mate_singleton_bridge = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_pair_supported_fraction"] = "0.99"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_pair_supported_fraction"] = "1"
        row["selected_component_novel_kmers"] = "16"
        row["selected_component_novel_pair_supported_kmers"] = "16"
        row["selected_component_novel_source_pair_supported_kmers"] = "16"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_near_gap_pair_supported_mate_singleton_bridge_bypasses_source_pair_gate(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=0.5,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=30,
            min_selected_component_novel_source_pair_supported_fraction=0.3,
            max_selected_component_novel_kmers=1,
            allow_selected_source_anchored_zero_extension_stitch=False,
            allow_selected_contained_terminal_boundary_extension=False,
            allow_selected_low_novel_seed_pair_terminal_extension=False,
            max_selected_low_novel_seed_pair_component_novel_kmers=1,
            allow_selected_retained_terminal_target_zero_novel_bridge=False,
            max_selected_retained_terminal_target_gap_bases=1,
            min_selected_retained_terminal_target_exact_boundary_pair_support=1,
            allow_selected_terminal_target_pair_supported_mate_bridge=False,
            max_selected_terminal_target_pair_supported_mate_bridge_gap_bases=30,
            max_selected_terminal_target_pair_supported_mate_bridge_component_novel_kmers=15,
            min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_kmers=9,
            min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_fraction=1.0,
            min_selected_terminal_target_pair_supported_mate_bridge_target_exact_boundary_pair_support=1,
            min_selected_terminal_target_pair_supported_mate_bridge_chained_source_overlap_bases=60,
            allow_selected_paired_mate_chain_bridge=False,
            min_selected_paired_mate_chain_total_source_candidate_count=3,
            min_selected_paired_mate_chain_max_overlap_bases=20,
            allow_selected_high_sourcepair_paired_mate_chain_bridge=False,
            min_selected_high_sourcepair_paired_mate_chain_total_source_candidate_count=5,
            min_selected_high_sourcepair_paired_mate_chain_min_overlap_bases=30,
            max_selected_high_sourcepair_paired_mate_chain_component_novel_kmers=30,
            min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_kmers=6,
            min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_fraction=0.2,
            min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_kmers=20,
            min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_fraction=0.8,
            allow_selected_seed_pair_mate_singleton_bridge=False,
            min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers=20,
            min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction=0.5,
            allow_selected_low_novel_seed_pair_mate_singleton_bridge=False,
            max_selected_low_novel_seed_pair_mate_singleton_component_novel_kmers=15,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_kmers=10,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_fraction=1.0,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers=10,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction=1.0,
            allow_selected_near_gap_pair_supported_mate_singleton_bridge=False,
            max_selected_near_gap_pair_supported_mate_singleton_gap_bases=1,
            max_selected_near_gap_pair_supported_mate_singleton_component_novel_kmers=150,
            min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers=60,
            min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction=0.5,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "mate",
            "source_component_record": "partial_terminal_mate_single_147",
            "target_component_record": "partial_terminal_mate_single_249",
            "source_terminal_exact_boundary_pair_support": "0",
            "source_mate_status": "unchained",
            "target_mate_status": "unchained",
            "source_mate_source_candidate_count": "1",
            "target_mate_source_candidate_count": "1",
            "source_mate_min_overlap_bases": "0",
            "target_mate_min_overlap_bases": "0",
            "source_target_seed_pair_support": "0",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "1",
            "terminal_record_occurrences": "0",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "bridge_sequence": "AAAACCCCGGGGTTTTAAAACCCC",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "137",
            "selected_component_novel_fraction": "0.58",
            "selected_component_novel_pair_supported_kmers": "75",
            "selected_component_novel_pair_supported_fraction": "0.547445255474",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "0",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_near_gap_pair_supported_mate_singleton_bridge = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["gap_equivalent_bases"] = "2"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["gap_equivalent_bases"] = "1"
        row["selected_component_novel_pair_supported_kmers"] = "59"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_pair_supported_kmers"] = "75"
        row["selected_component_novel_pair_supported_fraction"] = "0.49"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_pair_supported_fraction"] = "0.547445255474"
        row["source_mate_status"] = "chained"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_tight_gap_pair_supported_mate_singleton_bridge_requires_strong_pair_support(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            min_selected_source_exact_boundary_pair_support=2,
            min_selected_target_mate_source_candidate_count=1,
            min_selected_target_mate_min_overlap_bases=40,
            min_selected_source_target_seed_pair_support=1,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=0.5,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=30,
            min_selected_component_novel_source_pair_supported_fraction=0.3,
            max_selected_component_novel_kmers=1,
            allow_selected_source_anchored_zero_extension_stitch=False,
            allow_selected_contained_terminal_boundary_extension=False,
            allow_selected_low_novel_seed_pair_terminal_extension=False,
            max_selected_low_novel_seed_pair_component_novel_kmers=1,
            allow_selected_retained_terminal_target_zero_novel_bridge=False,
            max_selected_retained_terminal_target_gap_bases=1,
            min_selected_retained_terminal_target_exact_boundary_pair_support=1,
            allow_selected_terminal_target_pair_supported_mate_bridge=False,
            max_selected_terminal_target_pair_supported_mate_bridge_gap_bases=30,
            max_selected_terminal_target_pair_supported_mate_bridge_component_novel_kmers=15,
            min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_kmers=9,
            min_selected_terminal_target_pair_supported_mate_bridge_component_novel_pair_supported_fraction=1.0,
            min_selected_terminal_target_pair_supported_mate_bridge_target_exact_boundary_pair_support=1,
            min_selected_terminal_target_pair_supported_mate_bridge_chained_source_overlap_bases=60,
            allow_selected_paired_mate_chain_bridge=False,
            min_selected_paired_mate_chain_total_source_candidate_count=3,
            min_selected_paired_mate_chain_max_overlap_bases=20,
            allow_selected_high_sourcepair_paired_mate_chain_bridge=False,
            min_selected_high_sourcepair_paired_mate_chain_total_source_candidate_count=5,
            min_selected_high_sourcepair_paired_mate_chain_min_overlap_bases=30,
            max_selected_high_sourcepair_paired_mate_chain_component_novel_kmers=30,
            min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_kmers=6,
            min_selected_high_sourcepair_paired_mate_chain_component_novel_pair_supported_fraction=0.2,
            min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_kmers=20,
            min_selected_high_sourcepair_paired_mate_chain_single_source_pair_supported_fraction=0.8,
            allow_selected_seed_pair_mate_singleton_bridge=False,
            min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers=20,
            min_selected_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction=0.5,
            allow_selected_low_novel_seed_pair_mate_singleton_bridge=False,
            max_selected_low_novel_seed_pair_mate_singleton_component_novel_kmers=15,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_kmers=10,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_pair_supported_fraction=1.0,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_kmers=10,
            min_selected_low_novel_seed_pair_mate_singleton_component_novel_source_pair_supported_fraction=1.0,
            allow_selected_near_gap_pair_supported_mate_singleton_bridge=False,
            max_selected_near_gap_pair_supported_mate_singleton_gap_bases=1,
            max_selected_near_gap_pair_supported_mate_singleton_component_novel_kmers=150,
            min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers=60,
            min_selected_near_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction=0.5,
            allow_selected_tight_gap_pair_supported_mate_singleton_bridge=False,
            max_selected_tight_gap_pair_supported_mate_singleton_gap_bases=6,
            max_selected_tight_gap_pair_supported_mate_singleton_component_novel_kmers=160,
            min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_kmers=120,
            min_selected_tight_gap_pair_supported_mate_singleton_component_novel_pair_supported_fraction=0.9,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "mate",
            "source_component_record": "partial_terminal_mate_single_136",
            "target_component_record": "partial_terminal_mate_single_126",
            "source_terminal_exact_boundary_pair_support": "0",
            "source_mate_status": "unchained",
            "target_mate_status": "unchained",
            "source_mate_source_candidate_count": "1",
            "target_mate_source_candidate_count": "1",
            "source_mate_min_overlap_bases": "0",
            "target_mate_min_overlap_bases": "0",
            "source_target_seed_pair_support": "0",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "6",
            "terminal_record_occurrences": "0",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "bridge_sequence": "AAAACCCCGGGGTTTTAAAACCCCGGGGTTTTAAAACCCC",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "142",
            "selected_component_novel_fraction": "1",
            "selected_component_novel_pair_supported_kmers": "129",
            "selected_component_novel_pair_supported_fraction": "0.908450704225",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "0",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.allow_selected_tight_gap_pair_supported_mate_singleton_bridge = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        row["gap_equivalent_bases"] = "7"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["gap_equivalent_bases"] = "6"
        row["selected_component_novel_pair_supported_kmers"] = "119"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_pair_supported_kmers"] = "129"
        row["selected_component_novel_pair_supported_fraction"] = "0.899"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_component_novel_pair_supported_fraction"] = "0.908450704225"
        row["target_mate_source_candidate_count"] = "2"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

    def test_min_terminal_extension_bases_filter_rejects_short_extensions(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            min_selected_terminal_extension_bases=11,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=None,
            max_selected_read_unsupported_kmers=None,
            max_selected_read_internal_unsupported_base_spans=None,
            max_selected_read_longest_unsupported_base_span_bases=None,
            selected_read_unsupported_island_trim="none",
            min_selected_terminal_extension_read_kmer_support_fraction=None,
            max_selected_terminal_extension_read_unsupported_kmers=None,
            reject_selected_terminal_extension_carrier_duplicate=False,
            avoid_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=False,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_fraction=None,
            max_selected_component_novel_kmers=None,
            require_safe=False,
            walk_k=13,
            ready_min_path_edge_count=2,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_record": "terminalA",
            "target_record": "mateA",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "7",
            "terminal_boundary_extension_bases": "10",
            "selected_terminal_extension_bases": "10",
            "bridge_sequence": "AAAACCCCGGGG",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))
        args.min_selected_terminal_extension_bases = 10
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))
        self.assertIn(
            "terminal_extension_bases>=10",
            BRIDGES.selection_reason(args),
        )

    def test_terminal_gap_geometry_filters_short_and_overrun_extensions(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            min_selected_terminal_extension_bases=10,
            min_selected_terminal_gap_closed_fraction=0.5,
            max_selected_terminal_gap_overrun_bases=20,
            max_selected_terminal_gap_remaining_bases=100,
            require_safe=False,
            walk_k=13,
            ready_min_path_edge_count=2,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            selected_read_unsupported_island_trim="none",
            min_selected_read_kmer_support_fraction=None,
            max_selected_read_unsupported_kmers=None,
            max_selected_read_internal_unsupported_base_spans=None,
            max_selected_read_longest_unsupported_base_span_bases=None,
            min_selected_terminal_extension_read_kmer_support_fraction=None,
            max_selected_terminal_extension_read_unsupported_kmers=None,
            avoid_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=False,
            require_selected_component_novel_kmers=False,
            min_selected_component_novel_kmers=None,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=None,
            max_selected_component_novel_kmers=None,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_terminal_gap_bases": "120",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "terminal_boundary_extension_bases": "80",
            "selected_terminal_extension_bases": "80",
            "bridge_sequence": "A" * 160,
        }

        BRIDGES.annotate_terminal_gap_selection_evidence([row])
        self.assertEqual(row["selected_terminal_gap_closed_fraction"], "0.666666666667")
        self.assertEqual(row["selected_terminal_gap_overrun_bases"], "0")
        self.assertEqual(row["selected_terminal_gap_remaining_bases"], "40")
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

        short = row.copy()
        short["selected_terminal_extension_bases"] = "50"
        BRIDGES.annotate_terminal_gap_selection_evidence([short])
        self.assertFalse(BRIDGES.selected_row_allowed(short, args))
        self.assertEqual(short["selected_terminal_gap_remaining_bases"], "70")

        overrun = row.copy()
        overrun["selected_terminal_extension_bases"] = "145"
        BRIDGES.annotate_terminal_gap_selection_evidence([overrun])
        self.assertFalse(BRIDGES.selected_row_allowed(overrun, args))
        self.assertEqual(overrun["selected_terminal_gap_overrun_bases"], "25")

        remaining = row.copy()
        remaining["selected_terminal_extension_bases"] = "15"
        BRIDGES.annotate_terminal_gap_selection_evidence([remaining])
        self.assertFalse(BRIDGES.selected_row_allowed(remaining, args))
        self.assertEqual(remaining["selected_terminal_gap_remaining_bases"], "105")

        self.assertIn(
            "terminal_gap_closed_fraction>=0.5",
            BRIDGES.selection_reason(args),
        )
        self.assertIn(
            "terminal_gap_overrun_bases<=20",
            BRIDGES.selection_reason(args),
        )
        self.assertIn(
            "terminal_gap_remaining_bases<=100",
            BRIDGES.selection_reason(args),
        )

    def test_read_kmer_support_evidence_counts_unsupported_kmers(self) -> None:
        args = SimpleNamespace(
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=4,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            selected_read_kmer_support_k=4,
            selected_read_kmer_support_min_count=2,
        )
        counts = BRIDGES.selected_read_kmer_support_counts(
            ["AAAACCCC", "AAAACCCC"],
            args,
        )
        rows = [
            {"bridge_sequence": "AAAACCCC"},
            {"bridge_sequence": "AAAAGTGT"},
        ]

        BRIDGES.annotate_read_kmer_support_evidence(rows, args, None, counts)

        self.assertEqual(rows[0]["selected_read_kmers"], "5")
        self.assertEqual(rows[0]["selected_read_supported_kmers"], "5")
        self.assertEqual(rows[0]["selected_read_unsupported_kmers"], "0")
        self.assertEqual(rows[0]["selected_read_support_fraction"], "1")
        self.assertEqual(rows[0]["selected_read_unsupported_kmer_run_count"], "0")
        self.assertEqual(rows[0]["selected_read_unsupported_base_span_count"], "0")
        self.assertEqual(rows[0]["selected_read_supported_prefix_bases"], "8")
        self.assertEqual(rows[0]["selected_read_supported_suffix_bases"], "8")
        self.assertEqual(rows[1]["selected_read_kmers"], "5")
        self.assertLess(float(rows[1]["selected_read_support_fraction"]), 1.0)
        self.assertGreater(int(rows[1]["selected_read_unsupported_kmers"]), 0)
        self.assertEqual(rows[1]["selected_read_unsupported_kmer_run_offsets"], "1:5")
        self.assertEqual(rows[1]["selected_read_unsupported_base_spans"], "1:8")
        self.assertEqual(rows[1]["selected_read_internal_unsupported_base_span_count"], "0")
        self.assertEqual(rows[1]["selected_read_longest_unsupported_base_span_bases"], "7")
        self.assertEqual(rows[1]["selected_read_supported_prefix_bases"], "1")
        self.assertEqual(rows[1]["selected_read_supported_suffix_bases"], "0")

    def test_read_kmer_support_profile_localizes_internal_base_span(self) -> None:
        sequence = "AAAACCCCGGGGTTTT"
        counts = Counter()
        for offset in (0, 1, 2, 9, 10, 11, 12):
            counts[BRIDGES.canonical_kmer(sequence[offset : offset + 4])] = 2

        profile = BRIDGES.read_kmer_support_profile(sequence, 4, 2, counts)

        self.assertEqual(profile["selected_read_unsupported_kmer_run_offsets"], "4:9")
        self.assertEqual(profile["selected_read_unsupported_base_spans"], "4:12")
        self.assertEqual(profile["selected_read_internal_unsupported_base_span_count"], "1")
        self.assertEqual(profile["selected_read_longest_unsupported_base_span_bases"], "8")
        self.assertEqual(profile["selected_read_supported_prefix_bases"], "4")
        self.assertEqual(profile["selected_read_supported_suffix_bases"], "4")

    def test_terminal_extension_support_is_measured_apart_from_terminal_body(self) -> None:
        args = SimpleNamespace(
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=4,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            selected_read_kmer_support_k=4,
            selected_read_kmer_support_min_count=2,
            selected_read_unsupported_island_trim="none",
        )
        row = {
            "bridge_sequence": "AAAACCCCGGGG",
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_bases": "8",
            "target_bases": "4",
            "terminal_boundary_side": "right",
            "terminal_record_offset": "0",
        }
        counts = Counter()
        for kmer in ("GGGG",):
            counts[BRIDGES.canonical_kmer(kmer)] = 2

        BRIDGES.annotate_read_kmer_support_evidence([row], args, None, counts)
        self.assertLess(float(row["selected_read_support_fraction"]), 1.0)

        BRIDGES.annotate_terminal_extension_read_kmer_support_evidence(
            [row],
            args,
            None,
            counts,
        )

        self.assertEqual(row["selected_terminal_extension_bases"], "4")
        self.assertEqual(row["selected_terminal_extension_read_support_fraction"], "1")
        self.assertEqual(row["selected_terminal_extension_read_unsupported_kmers"], "0")

    def test_contained_ambiguous_terminal_extension_support_uses_longer_overhang(
        self,
    ) -> None:
        args = SimpleNamespace(
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=4,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            selected_read_kmer_support_k=4,
            selected_read_kmer_support_min_count=2,
            selected_read_unsupported_island_trim="none",
            allow_selected_contained_terminal_boundary_extension=False,
        )
        row = {
            "bridge_sequence": "TTTTGGGGAAAACCCC",
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_bases": "8",
            "target_bases": "4",
            "terminal_boundary_side": "right;left",
            "terminal_record_offset": "8",
            "terminal_record_occurrences": "1",
        }
        counts = Counter()
        extension = "TTTTGGGG"
        for offset in range(0, len(extension) - 4 + 1):
            counts[BRIDGES.canonical_kmer(extension[offset : offset + 4])] = 2

        self.assertEqual(BRIDGES.terminal_extension_sequence(row, args, None), "")

        args.allow_selected_contained_terminal_boundary_extension = True
        BRIDGES.annotate_terminal_extension_read_kmer_support_evidence(
            [row],
            args,
            None,
            counts,
        )

        self.assertEqual(row["selected_terminal_extension_bases"], "8")
        self.assertEqual(row["selected_terminal_extension_read_support_fraction"], "1")
        self.assertEqual(row["selected_terminal_extension_read_unsupported_kmers"], "0")

    def test_terminal_extension_carrier_duplicate_filter_rejects_carrier_copy(self) -> None:
        args = SimpleNamespace(
            selected_component_kmer_k=4,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            selected_read_unsupported_island_trim="none",
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=False,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=None,
            max_selected_read_unsupported_kmers=None,
            max_selected_read_internal_unsupported_base_spans=None,
            max_selected_read_longest_unsupported_base_span_bases=None,
            min_selected_terminal_extension_read_kmer_support_fraction=None,
            max_selected_terminal_extension_read_unsupported_kmers=None,
            reject_selected_terminal_extension_carrier_duplicate=True,
            reject_selected_component_contained=False,
            require_selected_component_novel_kmers=False,
            max_selected_component_novel_kmers=None,
        )
        evidence = BRIDGES.build_component_selection_evidence(
            [
                BRIDGES.FastaRecord("terminalA", "AAAACCCC"),
                BRIDGES.FastaRecord("carrierA", "AAAACCCCGGGG"),
            ],
            args,
        )
        row = {
            "materialization_ready": "true",
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_component_record": "terminalA",
            "target_component_record": "mateA",
            "source_bases": "8",
            "target_bases": "2",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "terminal_boundary_side": "right",
            "terminal_record_offset": "0",
            "terminal_boundary_extension_bases": "2",
            "path_min_edge_count": "1",
            "source_orientation": "+",
            "target_orientation": "+",
            "source_record": "terminalA",
            "target_record": "mateA",
            "bridge_sequence": "AAAACCCCGG",
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "1",
            "selected_terminal_extension_read_unsupported_kmers": "0",
        }

        BRIDGES.annotate_component_selection_evidence([row], args, None, evidence)
        BRIDGES.annotate_selected_terminal_extension_carrier_evidence(
            [row],
            args,
            None,
            evidence,
        )

        self.assertEqual(row["selected_component_contained"], "true")
        self.assertEqual(BRIDGES.terminal_extension_sequence(row, args, None), "GG")
        self.assertEqual(row["selected_terminal_extension_carrier_duplicate"], "true")
        self.assertEqual(row["selected_terminal_extension_best_carrier_record"], "carrierA")
        self.assertEqual(row["selected_terminal_extension_best_carrier_match_bases"], "2")
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.reject_selected_terminal_extension_carrier_duplicate = False
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

    def test_left_terminal_carrier_duplicate_uses_containing_offset(self) -> None:
        args = SimpleNamespace(
            selected_component_kmer_k=4,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            selected_read_unsupported_island_trim="none",
        )
        evidence = BRIDGES.build_component_selection_evidence(
            [
                BRIDGES.FastaRecord("terminalA", "AAAACCCC"),
                BRIDGES.FastaRecord("carrierA", "AAAACCCCTTGGAAAACCCC"),
            ],
            args,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "terminal",
            "source_component_record": "mateA",
            "target_component_record": "terminalA",
            "source_bases": "2",
            "target_bases": "8",
            "terminal_boundary_side": "left",
            "terminal_record_offset": "2",
            "source_orientation": "+",
            "target_orientation": "+",
            "bridge_sequence": "GGAAAACCCC",
        }

        BRIDGES.annotate_component_selection_evidence([row], args, None, evidence)
        BRIDGES.annotate_selected_terminal_extension_carrier_evidence(
            [row],
            args,
            None,
            evidence,
        )

        self.assertEqual(BRIDGES.terminal_extension_sequence(row, args, None), "GG")
        self.assertEqual(row["selected_component_containing_records"], "carrierA:+:10")
        self.assertEqual(row["selected_terminal_extension_best_carrier_source_offset"], "12")
        self.assertEqual(row["selected_terminal_extension_carrier_duplicate"], "true")

    def test_carrier_avoidance_selects_unique_nonduplicate_walk(self) -> None:
        args = SimpleNamespace(
            walk_k=4,
            max_extension_bases=8,
            max_states=10000,
            max_paths=2,
            carrier_avoidance_max_paths=8,
            carrier_avoidance_max_node_visits=4,
            ready_min_path_edge_count=1,
            require_safe=False,
            avoid_selected_terminal_extension_carrier_duplicate=True,
            selected_component_kmer_k=4,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=4,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            selected_read_kmer_support_k=4,
            selected_read_kmer_support_min_count=1,
            selected_read_unsupported_island_trim="none",
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=False,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=None,
            max_selected_read_unsupported_kmers=None,
            max_selected_read_internal_unsupported_base_spans=None,
            max_selected_read_longest_unsupported_base_span_bases=None,
            min_selected_terminal_extension_read_kmer_support_fraction=None,
            max_selected_terminal_extension_read_unsupported_kmers=None,
            reject_selected_terminal_extension_carrier_duplicate=True,
            reject_selected_component_contained=False,
            require_selected_component_novel_kmers=False,
            max_selected_component_novel_kmers=None,
        )
        source = BRIDGES.OrientedSegment(
            BRIDGES.Segment(
                kind="terminal",
                record="terminalA",
                component_record="terminalA",
                seq="AAAACCCC",
                terminal_sides="right",
                label="seedA",
                gene_id="gene1",
                transcripts="tx1",
                guard_roles="",
            ),
            "+",
            "AAAACCCC",
        )
        target = BRIDGES.OrientedSegment(
            BRIDGES.Segment(
                kind="mate",
                record="mateA",
                component_record="mateA",
                seq="TTTTGGGG",
                terminal_sides="",
                label="seedA",
                gene_id="gene1",
                transcripts="tx1",
                guard_roles="",
            ),
            "+",
            "TTTTGGGG",
        )
        reads = ["CCCCGGGGTTTT"] * 3 + ["CCCCAAAATTTT"]
        graph = BRIDGES.build_kmer_graph(reads, args.walk_k, 1, False)
        read_support_counts = BRIDGES.selected_read_kmer_support_counts(reads, args)
        evidence = BRIDGES.build_component_selection_evidence(
            [
                BRIDGES.FastaRecord("terminalA", "AAAACCCC"),
                BRIDGES.FastaRecord("carrierA", "AAAACCCCGGGGTTTTGGGG"),
            ],
            args,
        )

        row = BRIDGES.probe_pair(
            source,
            target,
            graph,
            None,
            args,
            None,
            read_support_counts,
            evidence,
        )

        self.assertEqual(row["status"], "local_walk_bridge")
        self.assertEqual(row["materialization_ready"], "true")
        self.assertEqual(row["bridge_sequence"], "AAAACCCCAAAATTTTGGGG")
        self.assertEqual(row["selected_terminal_extension_carrier_duplicate"], "false")
        self.assertEqual(row["carrier_avoidance_status"], "accepted_nonduplicate_path")
        self.assertEqual(row["carrier_avoidance_rejected_paths"], "1")
        self.assertEqual(row["carrier_avoidance_accepted_paths"], "1")

    def test_unsupported_island_trim_keeps_right_terminal_extension_prefix(self) -> None:
        args = SimpleNamespace(
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=4,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            selected_read_kmer_support_k=4,
            selected_read_kmer_support_min_count=2,
            selected_read_unsupported_island_trim="terminal-extension",
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            require_selected_terminal_boundary_extension=True,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=None,
            max_selected_read_unsupported_kmers=None,
            max_selected_read_internal_unsupported_base_spans=None,
            max_selected_read_longest_unsupported_base_span_bases=None,
            min_selected_terminal_extension_read_kmer_support_fraction=None,
            max_selected_terminal_extension_read_unsupported_kmers=None,
            reject_selected_component_contained=False,
            require_selected_component_novel_kmers=False,
            max_selected_component_novel_kmers=None,
        )
        row = {
            "materialization_ready": "true",
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_component_record": "terminalA",
            "target_component_record": "mateA",
            "source_bases": "8",
            "target_bases": "4",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "terminal_boundary_side": "right",
            "terminal_record_offset": "0",
            "terminal_boundary_extension_bases": "12",
            "path_min_edge_count": "1",
            "source_orientation": "+",
            "target_orientation": "+",
            "source_record": "terminalA",
            "target_record": "mateA",
            "bridge_sequence": "TTTTGGGGAAAACCCCGGGG",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "0",
        }
        counts = Counter()
        extension = "AAAACCCCGGGG"
        for offset in range(0, 5):
            counts[BRIDGES.canonical_kmer(extension[offset : offset + 4])] = 2

        BRIDGES.annotate_read_unsupported_island_trim([row], args, None, counts)
        trim = BRIDGES.selected_trim_bases(row, args, None)

        self.assertEqual(row["selected_read_unsupported_island_trim_right_bases"], "7")
        self.assertEqual(trim["right"], 7)
        self.assertEqual(BRIDGES.trim_sequence_by_bases(row, trim), "TTTTGGGGAAAAC")

        BRIDGES.annotate_terminal_extension_read_kmer_support_evidence(
            [row],
            args,
            None,
            counts,
        )
        self.assertEqual(row["selected_terminal_extension_bases"], "5")
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

    def test_right_terminal_extension_bounds_survive_left_end_trim(self) -> None:
        args = SimpleNamespace(
            selected_trim_left_bases=2,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=4,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
        )
        row = {
            "bridge_sequence": "AAAACCCCGGGG",
            "source_kind": "terminal",
            "target_kind": "mate",
            "source_bases": "8",
            "target_bases": "4",
            "terminal_boundary_side": "right",
            "terminal_record_offset": "0",
        }

        self.assertEqual(BRIDGES.terminal_extension_sequence(row, args, None), "GGGG")

    def test_read_kmer_support_filters_by_fraction_and_unsupported_kmers(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=False,
            require_selected_terminal_source=False,
            require_selected_terminal_boundary_extension=False,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=0.9,
            max_selected_read_unsupported_kmers=0,
            reject_selected_component_contained=False,
            require_selected_component_novel_kmers=False,
            max_selected_component_novel_kmers=None,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "terminal_boundary_extension_bases": "10",
            "bridge_sequence": "AAAACCCCGGGG",
            "selected_read_support_fraction": "0.8",
            "selected_read_unsupported_kmers": "0",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "0",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_read_support_fraction"] = "1.0"
        row["selected_read_unsupported_kmers"] = "1"
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_read_unsupported_kmers"] = "0"
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

    def test_read_kmer_support_filters_internal_and_longest_unsupported_spans(self) -> None:
        args = SimpleNamespace(
            require_selected_terminal_bridge=False,
            require_selected_terminal_source=False,
            require_selected_terminal_boundary_extension=False,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=None,
            max_selected_read_unsupported_kmers=None,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=None,
            reject_selected_component_contained=False,
            require_selected_component_novel_kmers=False,
            max_selected_component_novel_kmers=None,
        )
        row = {
            "source_kind": "terminal",
            "target_kind": "mate",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "0",
            "terminal_boundary_extension_bases": "10",
            "bridge_sequence": "AAAACCCCGGGG",
            "selected_read_support_fraction": "1.0",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "1",
            "selected_read_longest_unsupported_base_span_bases": "8",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "0",
        }

        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        row["selected_read_internal_unsupported_base_span_count"] = "0"
        args.max_selected_read_longest_unsupported_base_span_bases = 7
        self.assertFalse(BRIDGES.selected_row_allowed(row, args))

        args.max_selected_read_longest_unsupported_base_span_bases = 8
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))

    def test_side_aware_left_terminal_bridge_outputs_forward_sequence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">partial_terminal_mate_bridge_1\nGCGC\n"
                ">terminalA\nAAAACCC\n"
                ">terminalB\nCCCCAAA\n"
                ">mate1\nTTTAAA\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_side\tterminal_record\trecord_orientation\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\t"
                "left\tterminalA\t+\n"
                "w2\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\t"
                "left\tterminalB\t+\n"
            )
            chains = root / "chains.tsv"
            chains.write_text(
                "output_id\tstatus\tlabel\tgene_id\ttranscripts\tguard_roles\n"
                "mate1\tunchained\tseedA\tgene1\ttx1\tsafe\n"
            )
            chain_fasta = root / "chains.fa"
            chain_fasta.write_text(">mate1\nTTTAAA\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@r1\nGGGTTTTAAA\n+\n##########\n")
            right.write_text("")
            out = root / "bridges.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"
            fasta = root / "bridges.fa"
            replay = root / "replay.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--mate-chains",
                    str(chains),
                    "--mate-chain-fasta",
                    str(chain_fasta),
                    "--label",
                    "seedA",
                    "--side",
                    "left",
                    "--terminal-record",
                    "terminalA",
                    "--selected-bridge-id",
                    "terminal_mate_bridge_candidate_1",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--walk-k",
                    "4",
                    "--ready-min-path-edge-count",
                    "1",
                    "--max-extension-bases",
                    "2",
                    "--terminal-orientations",
                    "side-aware",
                    "--require-selected-terminal-bridge",
                    "--require-selected-terminal-source",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--fasta-out",
                    str(fasta),
                    "--replay-out",
                    str(replay),
                    "--drop-terminal-records",
                ],
                check=True,
            )

            selected_rows = read_tsv(selected)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["source_record"], "terminalA")
            self.assertEqual(selected_rows[0]["source_orientation"], "-")
            self.assertEqual(selected_rows[0]["target_record"], "mate1")
            self.assertEqual(selected_rows[0]["materialized_record"], "partial_terminal_mate_bridge_2")
            self.assertEqual(selected_rows[0]["bridge_sequence"], "TTTAAAACCC")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["terminal_orientations"], "side-aware")
            self.assertEqual(summary_row["mate_orientations"], "both")
            self.assertEqual(summary_row["require_safe"], "true")
            self.assertEqual(summary_row["scan_revcomp_reads"], "true")
            self.assertEqual(summary_row["terminal_record_filters"], "terminalA")
            self.assertEqual(
                summary_row["selected_bridge_id_filters"],
                "terminal_mate_bridge_candidate_1",
            )
            self.assertEqual(summary_row["selected_bridge_id_filtered_rows"], "1")
            self.assertEqual(summary_row["input_terminal_rows"], "1")
            self.assertEqual(summary_row["selected_bridge_rows"], "1")
            self.assertEqual(summary_row["selected_terminal_boundary_extension_bases"], "3")
            self.assertEqual(summary_row["selected_added_bases"], "3")

            self.assertEqual(read_fasta(fasta)[0][1], "TTTAAAACCC")
            replay_records = read_fasta(replay)
            bridge_records = [
                record
                for record in replay_records
                if record[0].split()[0] == "partial_terminal_mate_bridge_2"
            ]
            self.assertEqual(bridge_records[0][1], "TTTAAAACCC")

    def test_selects_reverse_oriented_terminal_to_mate_bridge_and_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">prefix|terminalA len=10\nAAAACCCGGG\n"
                ">prefix|mate1 len=9\nTTTAAACCC\n"
                ">unrelated\nGATCGATC\n"
            )
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_side\tterminal_record\trecord_orientation\n"
                "w1\tseedA\tgene1\ttx1\tsafe;calibration\t"
                "terminal_pair_window_candidate\tleft\tterminalA\t+\n"
            )
            chains = root / "chains.tsv"
            chains.write_text(
                "output_id\tstatus\tlabel\tgene_id\ttranscripts\tguard_roles\n"
                "mate1\tunchained\tseedA\tgene1\ttx1\tsafe\n"
            )
            chain_fasta = root / "chains.fa"
            chain_fasta.write_text(">mate1\nTTTAAACCC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@r1\nAAACCCGGGTTTAAA\n+\n###############\n")
            right.write_text("")
            out = root / "bridges.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"
            fasta = root / "bridges.fa"
            drops = root / "drops.txt"
            replay = root / "replay.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--mate-chains",
                    str(chains),
                    "--mate-chain-fasta",
                    str(chain_fasta),
                    "--label",
                    "seedA",
                    "--side",
                    "left",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--walk-k",
                    "5",
                    "--ready-min-path-edge-count",
                    "1",
                    "--max-extension-bases",
                    "3",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--fasta-out",
                    str(fasta),
                    "--drop-list-out",
                    str(drops),
                    "--replay-out",
                    str(replay),
                    "--drop-terminal-records",
                ],
                check=True,
            )

            selected_rows = read_tsv(selected)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["source_record"], "terminalA")
            self.assertEqual(selected_rows[0]["target_record"], "mate1")
            self.assertEqual(selected_rows[0]["target_orientation"], "-")
            self.assertEqual(selected_rows[0]["overlap_equivalent_bases"], "3")
            self.assertEqual(selected_rows[0]["bridge_sequence"], "AAAACCCGGGTTTAAA")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["ready_bridge_rows"], "1")
            self.assertEqual(summary_row["selected_bridge_rows"], "1")
            self.assertEqual(summary_row["dropped_component_records"], "2")
            self.assertEqual(summary_row["replay_records"], "2")

            self.assertEqual(read_fasta(fasta)[0][1], "AAAACCCGGGTTTAAA")
            self.assertEqual(
                drops.read_text().splitlines(),
                ["prefix|mate1", "prefix|terminalA"],
            )
            replay_records = read_fasta(replay)
            self.assertEqual([record[0].split()[0] for record in replay_records], ["unrelated", "partial_terminal_mate_bridge_1"])

    def test_keeps_nonready_rows_out_of_selected_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">terminalA\nAAAACCCGGG\n>mate1\nTTTAAACCC\n")
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_side\tterminal_record\trecord_orientation\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\t"
                "left\tterminalA\t+\n"
            )
            chains = root / "chains.tsv"
            chains.write_text(
                "output_id\tstatus\tlabel\tgene_id\ttranscripts\tguard_roles\n"
                "mate1\tunchained\tseedA\tgene1\ttx1\tsafe\n"
            )
            chain_fasta = root / "chains.fa"
            chain_fasta.write_text(">mate1\nTTTAAACCC\n")
            empty = root / "empty.fq"
            empty.write_text("")
            out = root / "bridges.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--mate-chains",
                    str(chains),
                    "--mate-chain-fasta",
                    str(chain_fasta),
                    "--left",
                    str(empty),
                    "--right",
                    str(empty),
                    "--walk-k",
                    "5",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(selected), [])
            self.assertEqual(read_tsv(summary)[0]["selected_bridge_rows"], "0")
            self.assertTrue(all(row["materialization_ready"] == "false" for row in read_tsv(out)))

    def test_selected_overlap_and_gap_filters_keep_ready_rows_out(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">terminalA\nAAAACCCGGG\n>mate1\nTTTAAACCC\n")
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_side\tterminal_record\trecord_orientation\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\t"
                "left\tterminalA\t+\n"
            )
            chains = root / "chains.tsv"
            chains.write_text(
                "output_id\tstatus\tlabel\tgene_id\ttranscripts\tguard_roles\n"
                "mate1\tunchained\tseedA\tgene1\ttx1\tsafe\n"
            )
            chain_fasta = root / "chains.fa"
            chain_fasta.write_text(">mate1\nTTTAAACCC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@r1\nAAACCCGGGTTTAAA\n+\n###############\n")
            right.write_text("")
            out = root / "bridges.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-pair-windows",
                    str(windows),
                    "--component-fasta",
                    str(component),
                    "--mate-chains",
                    str(chains),
                    "--mate-chain-fasta",
                    str(chain_fasta),
                    "--label",
                    "seedA",
                    "--side",
                    "left",
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--walk-k",
                    "5",
                    "--ready-min-path-edge-count",
                    "1",
                    "--max-extension-bases",
                    "3",
                    "--require-selected-terminal-bridge",
                    "--require-selected-terminal-source",
                    "--min-selected-overlap-equivalent-bases",
                    "4",
                    "--max-selected-gap-equivalent-bases",
                    "0",
                    "--min-selected-terminal-extension-bases",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["materialization_ready"], "true")
            self.assertEqual(rows[0]["overlap_equivalent_bases"], "3")
            self.assertEqual(read_tsv(selected), [])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selection_candidate_rows"], "1")
            self.assertEqual(summary_row["selection_pass_rows"], "0")
            self.assertEqual(summary_row["selected_overlap_filtered_rows"], "1")
            self.assertEqual(summary_row["selected_gap_filtered_rows"], "0")
            self.assertEqual(summary_row["require_selected_terminal_bridge"], "true")
            self.assertEqual(summary_row["require_selected_terminal_source"], "true")
            self.assertEqual(summary_row["selected_terminal_source_filtered_rows"], "0")
            self.assertEqual(summary_row["min_selected_overlap_equivalent_bases"], "4")
            self.assertEqual(summary_row["max_selected_gap_equivalent_bases"], "0")
            self.assertEqual(summary_row["min_selected_terminal_extension_bases"], "4")
            self.assertEqual(summary_row["selected_terminal_extension_bases_filtered_rows"], "0")

    def test_source_target_seed_pair_support_gate_requires_paired_thread(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">terminalA\nAAAACCCC\n>mate1\nGGGGTTTT\n")
            windows = root / "windows.tsv"
            windows.write_text(
                "row_id\tlabel\tgene_id\ttranscript\tguard_roles\tstatus\t"
                "terminal_side\tterminal_record\trecord_orientation\n"
                "w1\tseedA\tgene1\ttx1\tsafe\tterminal_pair_window_candidate\t"
                "right\tterminalA\t+\n"
            )
            chains = root / "chains.tsv"
            chains.write_text(
                "output_id\tstatus\tlabel\tgene_id\ttranscripts\tguard_roles\n"
                "mate1\tunchained\tseedA\tgene1\ttx1\tsafe\n"
            )
            chain_fasta = root / "chains.fa"
            chain_fasta.write_text(">mate1\nGGGGTTTT\n")
            left = root / "left.fq"
            left.write_text("@r1\nAAAACCCCGGGGTTTT\n+\n################\n")
            right = root / "right.fq"
            right.write_text("@r1\nGGGGAAAA\n+\n########\n")
            out = root / "bridges.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            base_cmd = [
                sys.executable,
                str(SCRIPT),
                "--terminal-pair-windows",
                str(windows),
                "--component-fasta",
                str(component),
                "--mate-chains",
                str(chains),
                "--mate-chain-fasta",
                str(chain_fasta),
                "--label",
                "seedA",
                "--left",
                str(left),
                "--right",
                str(right),
                "--walk-k",
                "4",
                "--ready-min-path-edge-count",
                "1",
                "--max-extension-bases",
                "8",
                "--require-selected-terminal-bridge",
                "--require-selected-terminal-source",
                "--require-selected-terminal-boundary-extension",
                "--min-selected-source-target-seed-pair-support",
                "1",
                "--out",
                str(out),
                "--summary-out",
                str(summary),
                "--selected-out",
                str(selected),
            ]
            subprocess.run(base_cmd, check=True)

            selected_rows = read_tsv(selected)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["source_target_seed_pair_support"], "1")
            self.assertIn(
                "source_target_seed_pair_support>=1",
                selected_rows[0]["selection_reason"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_bridge_rows"], "1")
            self.assertEqual(
                summary_row["selected_source_target_seed_pair_support_filtered_rows"], "0"
            )
            self.assertEqual(summary_row["min_selected_source_target_seed_pair_support"], "1")

            right.write_text("@r1\nTTTTAAAA\n+\n########\n")
            subprocess.run(base_cmd, check=True)

            self.assertEqual(read_tsv(selected), [])
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selection_candidate_rows"], "2")
            self.assertEqual(summary_row["selection_pass_rows"], "0")
            self.assertEqual(
                summary_row["selected_source_target_seed_pair_support_filtered_rows"], "1"
            )

    def test_zero_novel_mate_chain_order_bridge_bypasses_terminal_and_novel_gates(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_safe=False,
            walk_k=13,
            ready_min_path_edge_count=2,
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            require_selected_terminal_boundary_extension=True,
            min_selected_source_exact_boundary_pair_support=5,
            min_selected_target_mate_source_candidate_count=3,
            min_selected_target_mate_min_overlap_bases=60,
            min_selected_source_target_seed_pair_support=1,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=0,
            min_selected_terminal_extension_bases=25,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=0.99,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=True,
            min_selected_component_novel_kmers=20,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=0.1,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=1.0,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=20,
            min_selected_component_novel_source_pair_supported_fraction=1.0,
            max_selected_component_novel_kmers=0,
            allow_selected_zero_novel_mate_chain_order_bridge=True,
            require_selected_zero_novel_mate_chain_order_bridge=False,
            max_selected_zero_novel_mate_chain_order_gap_bases=0,
            min_selected_zero_novel_mate_chain_order_overlap_bases=5,
            min_selected_zero_novel_mate_chain_order_chained_source_candidate_count=2,
            min_selected_zero_novel_mate_chain_order_chained_overlap_bases=70,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "mate",
            "source_component_record": "partial_terminal_mate_chain_84",
            "target_component_record": "partial_terminal_mate_single_217",
            "source_mate_status": "chained",
            "target_mate_status": "unchained",
            "source_mate_source_candidate_count": "2",
            "target_mate_source_candidate_count": "1",
            "source_mate_min_overlap_bases": "74",
            "target_mate_min_overlap_bases": "0",
            "terminal_record_occurrences": "0",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "overlap_equivalent_bases": "5",
            "gap_equivalent_bases": "0",
            "bridge_sequence": "A" * 146,
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_terminal_extension_carrier_duplicate": "false",
            "selected_component_contained": "true",
            "selected_component_novel_kmers": "0",
            "selected_component_novel_fraction": "0",
            "selected_component_novel_pair_supported_kmers": "0",
            "selected_component_novel_pair_supported_fraction": "1",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "1",
        }

        self.assertTrue(
            BRIDGES.zero_novel_mate_chain_order_bridge_selection_allowed(row, args)
        )
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))
        self.assertIn(
            "allow_zero_novel_mate_chain_order_bridge",
            BRIDGES.selection_reason(args),
        )

        args.require_selected_zero_novel_mate_chain_order_bridge = True
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))
        self.assertIn(
            "require_zero_novel_mate_chain_order_bridge",
            BRIDGES.selection_reason(args),
        )

        generic_mate_row = row.copy()
        generic_mate_row["selected_component_contained"] = "false"
        generic_mate_row["selected_component_novel_kmers"] = "25"
        generic_mate_row["selected_component_novel_fraction"] = "0.2"
        self.assertFalse(BRIDGES.selected_row_allowed(generic_mate_row, args))

        gapped = row.copy()
        gapped["gap_equivalent_bases"] = "1"
        self.assertFalse(
            BRIDGES.zero_novel_mate_chain_order_bridge_selection_allowed(gapped, args)
        )
        self.assertFalse(BRIDGES.selected_row_allowed(gapped, args))

        not_contained = row.copy()
        not_contained["selected_component_contained"] = "false"
        self.assertFalse(
            BRIDGES.zero_novel_mate_chain_order_bridge_selection_allowed(
                not_contained,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(not_contained, args))

        unthreaded = row.copy()
        unthreaded["source_mate_status"] = "unchained"
        unthreaded["source_mate_source_candidate_count"] = "1"
        self.assertFalse(
            BRIDGES.zero_novel_mate_chain_order_bridge_selection_allowed(
                unthreaded,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(unthreaded, args))

    def test_zero_novel_contained_mate_subpath_bridge_bypasses_terminal_and_gap_gates(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_safe=False,
            walk_k=13,
            ready_min_path_edge_count=2,
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            require_selected_terminal_boundary_extension=True,
            min_selected_source_exact_boundary_pair_support=5,
            min_selected_target_mate_source_candidate_count=3,
            min_selected_target_mate_min_overlap_bases=60,
            min_selected_source_target_seed_pair_support=1,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=25,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=0.99,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=True,
            min_selected_component_novel_kmers=20,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=0.1,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=1.0,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=20,
            min_selected_component_novel_source_pair_supported_fraction=1.0,
            max_selected_component_novel_kmers=0,
            allow_selected_zero_novel_mate_chain_order_bridge=False,
            max_selected_zero_novel_mate_chain_order_gap_bases=0,
            min_selected_zero_novel_mate_chain_order_overlap_bases=5,
            min_selected_zero_novel_mate_chain_order_chained_source_candidate_count=2,
            min_selected_zero_novel_mate_chain_order_chained_overlap_bases=70,
            allow_selected_zero_novel_contained_mate_subpath_bridge=True,
            min_selected_zero_novel_contained_mate_subpath_gap_bases=100,
            max_selected_zero_novel_contained_mate_subpath_gap_bases=260,
            min_selected_zero_novel_contained_mate_subpath_bases=240,
            min_selected_zero_novel_contained_mate_subpath_path_edge_count=3,
            min_selected_zero_novel_contained_mate_subpath_containing_record_count=2,
            reject_selected_zero_novel_contained_stitch_subpaths=False,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "mate",
            "source_component_record": "partial_terminal_mate_single_204",
            "target_component_record": "partial_terminal_mate_single_218",
            "source_mate_status": "unchained",
            "target_mate_status": "unchained",
            "source_mate_source_candidate_count": "1",
            "target_mate_source_candidate_count": "1",
            "source_mate_min_overlap_bases": "0",
            "target_mate_min_overlap_bases": "0",
            "source_terminal_exact_boundary_pair_support": "0",
            "target_terminal_exact_boundary_pair_support": "0",
            "source_target_seed_pair_support": "0",
            "terminal_record_occurrences": "0",
            "terminal_boundary_extension_bases": "0",
            "selected_terminal_extension_bases": "0",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "196",
            "path_min_edge_count": "3",
            "bridge_sequence": "A" * 240,
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "0",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_terminal_extension_carrier_duplicate": "false",
            "selected_component_contained": "true",
            "selected_component_containing_record_count": "2",
            "selected_component_containing_records": "componentA:+:0;componentB:+:17",
            "selected_component_novel_kmers": "0",
            "selected_component_novel_fraction": "0",
            "selected_component_novel_pair_supported_kmers": "0",
            "selected_component_novel_pair_supported_fraction": "1",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "1",
        }

        self.assertTrue(
            BRIDGES.zero_novel_contained_mate_subpath_bridge_selection_allowed(
                row,
                args,
            )
        )
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))
        self.assertIn(
            "allow_zero_novel_contained_mate_subpath_bridge",
            BRIDGES.selection_reason(args),
        )

        short_gap = row.copy()
        short_gap["gap_equivalent_bases"] = "99"
        self.assertFalse(
            BRIDGES.zero_novel_contained_mate_subpath_bridge_selection_allowed(
                short_gap,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(short_gap, args))

        short_subpath = row.copy()
        short_subpath["bridge_sequence"] = "A" * 239
        self.assertFalse(
            BRIDGES.zero_novel_contained_mate_subpath_bridge_selection_allowed(
                short_subpath,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(short_subpath, args))

        long_gap = row.copy()
        long_gap["gap_equivalent_bases"] = "261"
        self.assertFalse(
            BRIDGES.zero_novel_contained_mate_subpath_bridge_selection_allowed(
                long_gap,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(long_gap, args))

        weak_path = row.copy()
        weak_path["path_min_edge_count"] = "2"
        self.assertFalse(
            BRIDGES.zero_novel_contained_mate_subpath_bridge_selection_allowed(
                weak_path,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(weak_path, args))

        novel = row.copy()
        novel["selected_component_novel_kmers"] = "1"
        self.assertFalse(
            BRIDGES.zero_novel_contained_mate_subpath_bridge_selection_allowed(
                novel,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(novel, args))

        single_carrier = row.copy()
        single_carrier["selected_component_containing_record_count"] = "1"
        self.assertFalse(
            BRIDGES.zero_novel_contained_mate_subpath_bridge_selection_allowed(
                single_carrier,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(single_carrier, args))

        args.reject_selected_zero_novel_contained_stitch_subpaths = True
        plain_carrier = row.copy()
        self.assertTrue(
            BRIDGES.zero_novel_contained_mate_subpath_bridge_selection_allowed(
                plain_carrier,
                args,
            )
        )
        self.assertFalse(
            BRIDGES.zero_novel_contained_mate_subpath_stitch_subpath_filtered(
                plain_carrier,
                args,
            )
        )

        stitch_absorbed = row.copy()
        stitch_absorbed["selected_component_containing_records"] = (
            "componentA:+:0;partial_terminal_bridge_stitch_3:+:159"
        )
        self.assertTrue(
            BRIDGES.zero_novel_contained_mate_subpath_base_selection_allowed(
                stitch_absorbed,
                args,
            )
        )
        self.assertTrue(
            BRIDGES.zero_novel_contained_mate_subpath_stitch_subpath_filtered(
                stitch_absorbed,
                args,
            )
        )
        self.assertFalse(
            BRIDGES.zero_novel_contained_mate_subpath_bridge_selection_allowed(
                stitch_absorbed,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(stitch_absorbed, args))

    def test_mate_terminal_zero_novel_extension_bypasses_source_and_novel_gates(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_safe=False,
            walk_k=13,
            ready_min_path_edge_count=2,
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            require_selected_terminal_boundary_extension=True,
            min_selected_source_exact_boundary_pair_support=5,
            min_selected_target_mate_source_candidate_count=3,
            min_selected_target_mate_min_overlap_bases=60,
            min_selected_source_target_seed_pair_support=1,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=25,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=0.99,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=True,
            min_selected_component_novel_kmers=20,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=0.1,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=1.0,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=20,
            min_selected_component_novel_source_pair_supported_fraction=1.0,
            max_selected_component_novel_kmers=1,
            allow_selected_mate_terminal_zero_novel_extension_bridge=True,
            max_selected_mate_terminal_zero_novel_extension_gap_bases=100,
            min_selected_mate_terminal_zero_novel_extension_bases=50,
            min_selected_mate_terminal_zero_novel_extension_seed_pair_support=2,
            min_selected_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support=2,
            min_selected_mate_terminal_zero_novel_extension_chained_source_candidate_count=3,
            min_selected_mate_terminal_zero_novel_extension_chained_overlap_bases=50,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "terminal",
            "source_component_record": "partial_terminal_mate_chain_26",
            "target_component_record": "partial_terminal_mate_bridge_15",
            "source_mate_status": "chained",
            "source_mate_source_candidate_count": "3",
            "source_mate_min_overlap_bases": "53",
            "target_mate_source_candidate_count": "0",
            "target_mate_min_overlap_bases": "0",
            "source_terminal_exact_boundary_pair_support": "0",
            "target_terminal_exact_boundary_pair_support": "5",
            "source_target_seed_pair_support": "2",
            "terminal_record_occurrences": "1",
            "terminal_boundary_extension_bases": "186",
            "selected_terminal_extension_bases": "186",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "71",
            "path_min_edge_count": "3",
            "bridge_sequence": "A" * 669,
            "selected_read_support_fraction": "1",
            "selected_read_unsupported_kmers": "0",
            "selected_read_internal_unsupported_base_span_count": "0",
            "selected_read_longest_unsupported_base_span_bases": "0",
            "selected_terminal_extension_read_support_fraction": "1",
            "selected_terminal_extension_read_unsupported_kmers": "0",
            "selected_terminal_extension_carrier_duplicate": "false",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "0",
            "selected_component_novel_fraction": "0",
            "selected_component_novel_pair_supported_kmers": "0",
            "selected_component_novel_pair_supported_fraction": "1",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "1",
        }

        self.assertTrue(
            BRIDGES.mate_terminal_zero_novel_extension_bridge_selection_allowed(
                row,
                args,
            )
        )
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))
        self.assertIn(
            "allow_mate_terminal_zero_novel_extension_bridge",
            BRIDGES.selection_reason(args),
        )

        novel = row.copy()
        novel["selected_component_novel_kmers"] = "1"
        self.assertFalse(
            BRIDGES.mate_terminal_zero_novel_extension_bridge_selection_allowed(
                novel,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(novel, args))

        weak_boundary = row.copy()
        weak_boundary["target_terminal_exact_boundary_pair_support"] = "1"
        self.assertFalse(
            BRIDGES.mate_terminal_zero_novel_extension_bridge_selection_allowed(
                weak_boundary,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(weak_boundary, args))

        weak_mate = row.copy()
        weak_mate["source_mate_min_overlap_bases"] = "49"
        self.assertFalse(
            BRIDGES.mate_terminal_zero_novel_extension_bridge_selection_allowed(
                weak_mate,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(weak_mate, args))

    def test_singleton_mate_terminal_zero_novel_extension_allows_short_read_island(
        self,
    ) -> None:
        args = SimpleNamespace(
            require_safe=False,
            walk_k=13,
            ready_min_path_edge_count=2,
            require_selected_terminal_bridge=True,
            require_selected_terminal_source=True,
            require_selected_terminal_boundary_extension=True,
            min_selected_source_exact_boundary_pair_support=5,
            min_selected_target_mate_source_candidate_count=3,
            min_selected_target_mate_min_overlap_bases=60,
            min_selected_source_target_seed_pair_support=2,
            min_selected_overlap_equivalent_bases=0,
            max_selected_gap_equivalent_bases=160,
            min_selected_terminal_extension_bases=25,
            min_selected_terminal_gap_closed_fraction=None,
            max_selected_terminal_gap_overrun_bases=None,
            max_selected_terminal_gap_remaining_bases=None,
            selected_trim_left_bases=0,
            selected_trim_right_bases=0,
            selected_read_kmer_trim_k=8,
            selected_read_kmer_trim_min_count=0,
            selected_read_kmer_trim_ends="both",
            require_selected_read_kmer_trim=False,
            min_selected_read_kmer_support_fraction=1.0,
            max_selected_read_unsupported_kmers=0,
            max_selected_read_internal_unsupported_base_spans=0,
            max_selected_read_longest_unsupported_base_span_bases=0,
            min_selected_terminal_extension_read_kmer_support_fraction=0.99,
            max_selected_terminal_extension_read_unsupported_kmers=0,
            reject_selected_terminal_extension_carrier_duplicate=False,
            reject_selected_component_contained=True,
            require_selected_component_novel_kmers=True,
            min_selected_component_novel_kmers=20,
            gapless_component_novel_max_gap_equivalent_bases=None,
            gapless_min_selected_component_novel_kmers=None,
            min_selected_component_novel_fraction=0.1,
            min_selected_component_novel_pair_support=2,
            min_selected_component_novel_pair_supported_kmers=20,
            min_selected_component_novel_pair_supported_fraction=1.0,
            min_selected_component_novel_source_pair_support=2,
            min_selected_component_novel_source_pair_supported_kmers=20,
            min_selected_component_novel_source_pair_supported_fraction=1.0,
            max_selected_component_novel_kmers=1,
            allow_selected_mate_terminal_zero_novel_extension_bridge=False,
            max_selected_mate_terminal_zero_novel_extension_gap_bases=100,
            min_selected_mate_terminal_zero_novel_extension_bases=50,
            min_selected_mate_terminal_zero_novel_extension_seed_pair_support=2,
            min_selected_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support=2,
            min_selected_mate_terminal_zero_novel_extension_chained_source_candidate_count=3,
            min_selected_mate_terminal_zero_novel_extension_chained_overlap_bases=50,
            allow_selected_singleton_mate_terminal_zero_novel_extension_bridge=True,
            min_selected_singleton_mate_terminal_zero_novel_extension_seed_pair_support=1,
            min_selected_singleton_mate_terminal_zero_novel_extension_target_exact_boundary_pair_support=4,
            min_selected_singleton_mate_terminal_zero_novel_extension_read_support_fraction=0.98,
            max_selected_singleton_mate_terminal_zero_novel_extension_read_unsupported_kmers=9,
            max_selected_singleton_mate_terminal_zero_novel_extension_read_internal_unsupported_base_spans=1,
            max_selected_singleton_mate_terminal_zero_novel_extension_read_longest_unsupported_base_span_bases=40,
            min_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_support_fraction=0.93,
            max_selected_singleton_mate_terminal_zero_novel_extension_terminal_read_unsupported_kmers=9,
        )
        row = {
            "source_kind": "mate",
            "target_kind": "terminal",
            "source_orientation": "+",
            "target_orientation": "+",
            "source_component_record": "partial_terminal_mate_single_178",
            "target_component_record": "partial_terminal_mate_bridge_27",
            "source_mate_status": "unchained",
            "source_mate_source_candidate_count": "1",
            "source_mate_min_overlap_bases": "0",
            "target_mate_source_candidate_count": "0",
            "target_mate_min_overlap_bases": "0",
            "source_terminal_exact_boundary_pair_support": "0",
            "target_terminal_exact_boundary_pair_support": "4",
            "source_target_seed_pair_support": "1",
            "terminal_record_occurrences": "1",
            "terminal_boundary_extension_bases": "173",
            "selected_terminal_extension_bases": "173",
            "overlap_equivalent_bases": "0",
            "gap_equivalent_bases": "98",
            "path_min_edge_count": "2",
            "bridge_sequence": "A" * 842,
            "selected_read_support_fraction": "0.988997555012",
            "selected_read_unsupported_kmers": "9",
            "selected_read_internal_unsupported_base_span_count": "1",
            "selected_read_longest_unsupported_base_span_bases": "33",
            "selected_terminal_extension_read_support_fraction": "0.939597315436",
            "selected_terminal_extension_read_unsupported_kmers": "9",
            "selected_terminal_extension_carrier_duplicate": "false",
            "selected_component_contained": "false",
            "selected_component_novel_kmers": "0",
            "selected_component_novel_fraction": "0",
            "selected_component_novel_pair_supported_kmers": "0",
            "selected_component_novel_pair_supported_fraction": "1",
            "selected_component_novel_source_pair_supported_kmers": "0",
            "selected_component_novel_source_pair_supported_fraction": "1",
        }

        self.assertTrue(
            BRIDGES.singleton_mate_terminal_zero_novel_extension_bridge_selection_allowed(
                row,
                args,
            )
        )
        self.assertTrue(
            BRIDGES.mate_terminal_zero_novel_extension_bridge_selection_allowed(
                row,
                args,
            )
        )
        self.assertTrue(BRIDGES.selected_row_allowed(row, args))
        self.assertIn(
            "allow_singleton_mate_terminal_zero_novel_extension_bridge",
            BRIDGES.selection_reason(args),
        )

        weak_boundary = row.copy()
        weak_boundary["target_terminal_exact_boundary_pair_support"] = "3"
        self.assertFalse(
            BRIDGES.singleton_mate_terminal_zero_novel_extension_bridge_selection_allowed(
                weak_boundary,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(weak_boundary, args))

        reverse_target = row.copy()
        reverse_target["target_orientation"] = "-"
        self.assertFalse(
            BRIDGES.singleton_mate_terminal_zero_novel_extension_bridge_selection_allowed(
                reverse_target,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(reverse_target, args))

        long_island = row.copy()
        long_island["selected_read_longest_unsupported_base_span_bases"] = "41"
        self.assertFalse(
            BRIDGES.singleton_mate_terminal_zero_novel_extension_bridge_selection_allowed(
                long_island,
                args,
            )
        )
        self.assertFalse(BRIDGES.selected_row_allowed(long_island, args))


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
