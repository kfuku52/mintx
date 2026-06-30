#!/usr/bin/env python3
"""Tests for run_mintx_adaptive.py selector helpers."""

from __future__ import annotations

import argparse
import importlib.util
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("run_mintx_adaptive.py")


def load_module():
    spec = importlib.util.spec_from_file_location("run_mintx_adaptive", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def selector_args(mode: str) -> argparse.Namespace:
    return argparse.Namespace(
        selector_mode=mode,
        degraded_read_len_cutoff=95.0,
        degraded_ratio_cutoff=0.15,
        long_read_len_cutoff=95.0,
        read_len_cutoff=70.0,
        ratio_cutoff=0.06,
    )


def command_args(**overrides) -> argparse.Namespace:
    values = dict(
        mintx_bin="mintx",
        left="left.fq",
        right="right.fq",
        counter="bucket",
        minimizer_len=10,
        buckets=64,
        max_bucket_kmers=1_000_000,
        split_buckets=16,
        max_split_depth=8,
        bucket_overflow="chunk",
        merge_fan_in=64,
        revcomp_left=False,
        revcomp_right=False,
        bridges=False,
        pair_links=False,
        components=False,
        path_max_output_bases=0,
        path_max_output_read_base_fraction=0.0,
        path_compact_refill_passes=0,
        path_min_novel_kmer_fraction=0.0,
        path_output_mode="ranked",
        path_read_kmer_weight_cap=20,
        path_read_kmer_cover_candidate_limit=0,
        path_read_kmer_cover_record_penalty=0,
        path_bridge_cover_tail_pure_graph_fill=False,
        path_bridge_cover_tail_pure_graph_fill_max_len=0,
        path_bridge_cover_tail_pure_graph_fill_max_mean_cov=0.0,
        path_overlap_compact_min_overlap=0,
        path_overlap_compact_max_overlap=0,
        path_approx_overlap_compact_min_overlap=0,
        path_approx_overlap_compact_max_overlap=0,
        path_approx_overlap_compact_min_identity=0.0,
        path_approx_overlap_compact_seed_k=15,
        path_approx_overlap_compact_max_prefix_hits=32,
        path_approx_overlap_compact_max_iterations=1,
        path_approx_overlap_compact_min_candidate_score_margin=0,
        path_approx_overlap_compact_revcomp=False,
        path_approx_overlap_compact_revcomp_max_overlap=0,
        path_approx_overlap_compact_require_path_compatible_below_overlap=0,
        path_approx_overlap_compact_noncompatible_min_pair_support=0,
        path_approx_overlap_compact_noncompatible_pair_support_below_overlap=0,
        path_approx_overlap_compact_noncompatible_pair_reciprocal_best=False,
        path_approx_overlap_compact_noncompatible_min_pair_dominance=0.0,
        path_approx_overlap_compact_noncompatible_min_source_bridge_support_sum=0,
        path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum=0,
        path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction=0.0,
        path_approx_overlap_compact_noncompatible_risk_preset="none",
        path_approx_overlap_compact_noncompatible_source_bridge_support_below_overlap=0,
        path_approx_overlap_compact_noncompatible_min_solid_junction_kmers=0,
        path_approx_overlap_compact_noncompatible_solid_junction_below_overlap=0,
        path_approx_overlap_compact_min_solid_junction_kmers=0,
        path_approx_overlap_compact_min_solid_junction_fraction=0.0,
        path_approx_overlap_candidates_tsv=None,
        path_near_contained_identity=0.0,
        path_near_contained_max_overhang=0,
        path_near_contained_seed_k=10,
        path_near_contained_max_len=0,
        path_near_contained_forward_only=False,
        path_prune_pure_graph_fill_max_len=0,
        path_prune_pure_graph_fill_max_mean_cov=0.0,
        path_prune_pure_graph_fill_keep_min_bridge_support_sum=0,
        path_skip_pure_graph_fill_max_len=0,
        path_skip_pure_graph_fill_max_mean_cov=0.0,
        path_graph_fill_unbridged_endpoints=False,
        path_graph_fill_after_bridge_cover=False,
        path_graph_fill_reciprocal_best=False,
        path_graph_fill_max_coverage_ratio=0.0,
        path_graph_fill_min_pair_support=0,
        path_graph_fill_pair_span_bonus=0,
        component_output_mode="ranked",
        component_max_output_bases=0,
        component_read_kmer_weight_cap=20,
        component_read_kmer_cover_candidate_limit=0,
        component_read_kmer_cover_record_penalty=0,
        component_read_kmer_cover_repeat_component_penalty_fraction=1.0,
        component_read_kmer_cover_total_weight=0.0,
        component_read_kmer_cover_replacement_weight=0.0,
        component_read_kmer_cover_external_pair_bonus_weight=0.0,
        component_min_novel_kmer_fraction=0.0,
        component_min_residual_coverage_fraction=0.0,
        component_min_fit_abundance_fraction=0.0,
        component_prune_low_fit_abundance_fraction=0.0,
        component_prune_high_fit_residual_fraction=0.0,
        component_prune_fit_soft_only=False,
        component_prune_exact_delete_preset="none",
        component_prune_exact_delete_min_deleted_bases=0,
        component_prune_exact_delete_max_source_targets=0,
        component_prune_exact_delete_max_abundance_fraction_ratio=0.0,
        component_prune_exact_delete_max_target_unique_kmers=0,
        component_prune_exact_delete_soft_normal_only=False,
        component_stitch_overlap_bases=16,
        component_contained_trim_bases=4,
        component_near_duplicate_max_diffs=1,
        component_approx_overlap_compact_min_overlap=0,
        component_approx_overlap_compact_max_overlap=0,
        component_approx_overlap_compact_min_identity=0.0,
        component_approx_overlap_compact_seed_k=10,
        component_approx_overlap_compact_max_prefix_hits=32,
        component_approx_overlap_compact_max_iterations=1,
        component_approx_overlap_compact_cross_component=False,
        component_approx_overlap_compact_cross_min_pair_support=1,
        component_approx_overlap_compact_preselect=False,
        component_terminal_trim_preset="manual",
        component_terminal_trim_weak_kmers=False,
        component_terminal_trim_scan_kmers=64,
        component_terminal_trim_min_run=2,
        component_terminal_trim_count_slack=0,
        component_terminal_trim_max_bases=8,
        low_depth_output="component",
    )
    values.update(overrides)
    return argparse.Namespace(**values)


class RunMintxAdaptiveSelectorTest(unittest.TestCase):
    def test_auto_selects_degraded_component_for_high_ratio_long_reads(self) -> None:
        module = load_module()

        variant, reason = module.choose_variant(selector_args("auto"), 100.0, 0.28, False)

        self.assertEqual(variant, module.DEGRADED_COMPONENT_VARIANT)
        self.assertEqual(reason, "degraded_ratio_ge_cutoff")

    def test_auto_falls_back_to_public_long_variant_below_degraded_ratio(self) -> None:
        module = load_module()

        variant, reason = module.choose_variant(selector_args("auto"), 100.0, 0.12, False)

        self.assertEqual(variant, module.PUBLIC_REMAP_LONG_VARIANT)
        self.assertEqual(reason, "mean_read_len_ge_long_cutoff")

    def test_degraded_mode_forces_degraded_component_variant(self) -> None:
        module = load_module()

        variant, reason = module.choose_variant(selector_args("degraded"), 75.0, 0.01, True)

        self.assertEqual(variant, module.DEGRADED_COMPONENT_VARIANT)
        self.assertEqual(reason, "selector_mode_degraded")

    def test_component_terminal_trim_preset_is_forwarded(self) -> None:
        module = load_module()
        args = argparse.Namespace(
            component_terminal_trim_preset="degraded-clean",
            component_terminal_trim_weak_kmers=False,
            component_terminal_trim_scan_kmers=64,
            component_terminal_trim_min_run=2,
            component_terminal_trim_count_slack=0,
            component_terminal_trim_max_bases=16,
        )

        cmd = module.component_terminal_trim_command_args(args)

        self.assertEqual(
            cmd,
            [
                "--component-terminal-trim-preset",
                "degraded-clean",
                "--component-terminal-trim-scan-kmers",
                "64",
                "--component-terminal-trim-min-run",
                "2",
                "--component-terminal-trim-count-slack",
                "0",
                "--component-terminal-trim-max-bases",
                "16",
            ],
        )

    def test_component_extra_filter_gates_are_forwarded(self) -> None:
        module = load_module()
        args = argparse.Namespace(
            component_min_residual_coverage_fraction=0.25,
            component_min_fit_abundance_fraction=0.125,
        )

        cmd = module.component_extra_filter_command_args(args)

        self.assertEqual(
            cmd,
            [
                "--component-min-residual-coverage-fraction",
                "0.25",
                "--component-min-fit-abundance-fraction",
                "0.125",
            ],
        )

    def test_trace_outputs_are_forwarded_to_final_command(self) -> None:
        module = load_module()
        args = command_args(bridges=True, pair_links=True, components=True)

        cmd = module.final_variant_cmd(
            args,
            Path("out"),
            module.LOW_DEPTH_VARIANT,
            "coverage",
            2,
        )

        self.assertIn("--bridges", cmd)
        self.assertIn("out/mintx_adaptive.bridges.tsv", cmd)
        self.assertIn("--pair-links", cmd)
        self.assertIn("out/mintx_adaptive.pair_links.tsv", cmd)
        self.assertIn("--components", cmd)
        self.assertIn("out/mintx_adaptive.components.tsv", cmd)

    def test_component_external_pair_bonus_weight_is_forwarded(self) -> None:
        module = load_module()
        args = command_args(component_read_kmer_cover_external_pair_bonus_weight=15.0)

        cmd = module.final_variant_cmd(
            args,
            Path("out"),
            module.LOW_DEPTH_VARIANT,
            "coverage",
            2,
        )

        flag_idx = cmd.index("--component-read-kmer-cover-external-pair-bonus-weight")
        self.assertEqual(cmd[flag_idx + 1], "15")

    def test_component_exact_delete_prune_is_forwarded(self) -> None:
        module = load_module()
        args = command_args(
            component_prune_exact_delete_preset="guarded-isolated",
            component_prune_exact_delete_min_deleted_bases=240,
            component_prune_exact_delete_max_source_targets=1,
            component_prune_exact_delete_max_abundance_fraction_ratio=0.001,
            component_prune_exact_delete_max_target_unique_kmers=0,
            component_prune_exact_delete_soft_normal_only=True,
        )

        cmd = module.final_variant_cmd(
            args,
            Path("out"),
            module.LOW_DEPTH_VARIANT,
            "coverage",
            2,
        )

        preset_idx = cmd.index("--component-prune-exact-delete-preset")
        self.assertEqual(cmd[preset_idx + 1], "guarded-isolated")
        min_deleted_idx = cmd.index("--component-prune-exact-delete-min-deleted-bases")
        self.assertEqual(cmd[min_deleted_idx + 1], "240")
        max_targets_idx = cmd.index("--component-prune-exact-delete-max-source-targets")
        self.assertEqual(cmd[max_targets_idx + 1], "1")
        ratio_idx = cmd.index("--component-prune-exact-delete-max-abundance-fraction-ratio")
        self.assertEqual(cmd[ratio_idx + 1], "0.001")
        unique_idx = cmd.index("--component-prune-exact-delete-max-target-unique-kmers")
        self.assertEqual(cmd[unique_idx + 1], "0")
        self.assertIn("--component-prune-exact-delete-soft-normal-only", cmd)

    def test_path_noncompatible_pair_gate_is_forwarded(self) -> None:
        module = load_module()
        args = command_args(
            path_approx_overlap_compact_noncompatible_min_pair_support=2,
            path_approx_overlap_compact_noncompatible_pair_support_below_overlap=60,
            path_approx_overlap_compact_noncompatible_pair_reciprocal_best=True,
            path_approx_overlap_compact_noncompatible_min_pair_dominance=0.25,
        )

        cmd = module.final_variant_cmd(
            args,
            Path("out"),
            module.PUBLIC_REMAP_VARIANT,
            "coverage",
            2,
        )

        flag_idx = cmd.index("--path-approx-overlap-compact-noncompatible-min-pair-support")
        self.assertEqual(cmd[flag_idx + 1], "2")
        below_idx = cmd.index(
            "--path-approx-overlap-compact-noncompatible-pair-support-below-overlap"
        )
        self.assertEqual(cmd[below_idx + 1], "60")
        self.assertIn(
            "--path-approx-overlap-compact-noncompatible-pair-reciprocal-best",
            cmd,
        )
        dominance_idx = cmd.index("--path-approx-overlap-compact-noncompatible-min-pair-dominance")
        self.assertEqual(cmd[dominance_idx + 1], "0.25")

    def test_path_noncompatible_source_bridge_gate_is_forwarded(self) -> None:
        module = load_module()
        args = command_args(
            path_approx_overlap_compact_noncompatible_min_source_bridge_support_sum=2,
            path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum=11,
            path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction=0.8,
            path_approx_overlap_compact_noncompatible_risk_preset="source-graph-low-evidence-v1",
            path_approx_overlap_compact_noncompatible_source_bridge_support_below_overlap=20,
        )

        cmd = module.final_variant_cmd(
            args,
            Path("out"),
            module.PUBLIC_REMAP_VARIANT,
            "coverage",
            2,
        )

        support_idx = cmd.index(
            "--path-approx-overlap-compact-noncompatible-min-source-bridge-support-sum"
        )
        self.assertEqual(cmd[support_idx + 1], "2")
        max_support_idx = cmd.index(
            "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum"
        )
        self.assertEqual(cmd[max_support_idx + 1], "11")
        graph_fill_idx = cmd.index(
            "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum-min-graph-fill-fraction"
        )
        self.assertEqual(cmd[graph_fill_idx + 1], "0.8")
        risk_idx = cmd.index("--path-approx-overlap-compact-noncompatible-risk-preset")
        self.assertEqual(cmd[risk_idx + 1], "source-graph-low-evidence-v1")
        below_idx = cmd.index(
            "--path-approx-overlap-compact-noncompatible-source-bridge-support-below-overlap"
        )
        self.assertEqual(cmd[below_idx + 1], "20")

    def test_path_noncompatible_solid_junction_gate_is_forwarded(self) -> None:
        module = load_module()
        args = command_args(
            path_approx_overlap_compact_noncompatible_min_solid_junction_kmers=2,
            path_approx_overlap_compact_noncompatible_solid_junction_below_overlap=60,
        )

        cmd = module.final_variant_cmd(
            args,
            Path("out"),
            module.PUBLIC_REMAP_VARIANT,
            "coverage",
            2,
        )

        kmers_idx = cmd.index(
            "--path-approx-overlap-compact-noncompatible-min-solid-junction-kmers"
        )
        self.assertEqual(cmd[kmers_idx + 1], "2")
        below_idx = cmd.index(
            "--path-approx-overlap-compact-noncompatible-solid-junction-below-overlap"
        )
        self.assertEqual(cmd[below_idx + 1], "60")

    def test_path_solid_junction_gate_is_forwarded(self) -> None:
        module = load_module()
        args = command_args(
            path_approx_overlap_compact_min_solid_junction_kmers=3,
            path_approx_overlap_compact_min_solid_junction_fraction=1.0,
        )

        cmd = module.final_variant_cmd(
            args,
            Path("out"),
            module.PUBLIC_REMAP_VARIANT,
            "coverage",
            2,
        )

        kmers_idx = cmd.index("--path-approx-overlap-compact-min-solid-junction-kmers")
        self.assertEqual(cmd[kmers_idx + 1], "3")
        fraction_idx = cmd.index("--path-approx-overlap-compact-min-solid-junction-fraction")
        self.assertEqual(cmd[fraction_idx + 1], "1")

    def test_path_candidate_score_margin_is_forwarded(self) -> None:
        module = load_module()
        args = command_args(path_approx_overlap_compact_min_candidate_score_margin=4)

        cmd = module.final_variant_cmd(
            args,
            Path("out"),
            module.PUBLIC_REMAP_VARIANT,
            "coverage",
            2,
        )

        margin_idx = cmd.index("--path-approx-overlap-compact-min-candidate-score-margin")
        self.assertEqual(cmd[margin_idx + 1], "4")

    def test_path_candidate_diagnostics_tsv_is_forwarded(self) -> None:
        module = load_module()
        args = command_args(path_approx_overlap_candidates_tsv="out/candidates.tsv")

        cmd = module.final_variant_cmd(
            args,
            Path("out"),
            module.PUBLIC_REMAP_VARIANT,
            "coverage",
            2,
        )

        tsv_idx = cmd.index("--path-approx-overlap-candidates-tsv")
        self.assertEqual(cmd[tsv_idx + 1], "out/candidates.tsv")

    def test_d001624_density_preset_sets_near_contained_identity(self) -> None:
        module = load_module()
        args = command_args(path_approx_overlap_compact_seed_k=None)

        module.apply_d001624_density_preset(args)

        self.assertEqual(args.path_near_contained_identity, 0.90)

    def test_d001624_density_preset_preserves_near_contained_override(self) -> None:
        module = load_module()
        args = command_args(
            path_approx_overlap_compact_seed_k=None,
            path_near_contained_identity=0.92,
        )

        module.apply_d001624_density_preset(args)

        self.assertEqual(args.path_near_contained_identity, 0.92)


if __name__ == "__main__":
    unittest.main()
