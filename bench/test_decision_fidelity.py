from __future__ import annotations

import random
import tempfile
import unittest
from pathlib import Path

from bench import evaluate_decision_fidelity as evaluate
from bench import generate_decision_fidelity_panel as generate
from bench import summarize_decision_fidelity as summarize


class DecisionFidelityTests(unittest.TestCase):
    def test_gene_categories_have_all_decision_classes(self) -> None:
        genes = [f"g{index}" for index in range(100)]
        categories = generate.assign_gene_categories(genes, random.Random(7))
        counts = {}
        for value in categories.values():
            category = str(value["category"])
            counts[category] = counts.get(category, 0) + 1
        self.assertEqual(counts["gene_de"], 15)
        self.assertEqual(counts["isoform_switch"], 10)
        self.assertEqual(counts["both"], 5)
        self.assertEqual(counts["null"], 70)

    def test_condition_b_changes_only_requested_decision_axes(self) -> None:
        records = [
            generate.FastaRecord("g1_i1", "g1_i1 gene_id=g1", "A" * 200, "g1"),
            generate.FastaRecord("g1_i2", "g1_i2 gene_id=g1", "C" * 200, "g1"),
            generate.FastaRecord("g2_i1", "g2_i1 gene_id=g2", "G" * 200, "g2"),
            generate.FastaRecord("g2_i2", "g2_i2 gene_id=g2", "T" * 200, "g2"),
        ]
        base = {"g1_i1": 80.0, "g1_i2": 20.0, "g2_i1": 70.0, "g2_i2": 30.0}
        categories = {
            "g1": {"category": "isoform_switch", "condition_b_multiplier": 1.0},
            "g2": {"category": "gene_de", "condition_b_multiplier": 4.0},
        }
        a = generate.perturb_weights(records, categories, base, "A", random.Random(1))
        b = generate.perturb_weights(records, categories, base, "B", random.Random(1))
        g1_a = a["g1_i1"] / (a["g1_i1"] + a["g1_i2"])
        g1_b = b["g1_i1"] / (b["g1_i1"] + b["g1_i2"])
        self.assertGreater(g1_a, 0.7)
        self.assertLess(g1_b, 0.3)
        g2_ratio = (b["g2_i1"] + b["g2_i2"]) / (a["g2_i1"] + a["g2_i2"])
        self.assertAlmostEqual(g2_ratio, 4.0, places=8)

    def test_ambiguity_records_preserve_ids_and_change_sequences(self) -> None:
        records = []
        for gene in range(20):
            for isoform in range(2):
                sequence = "ACGT"[(gene + isoform) % 4] * 300
                name = f"g{gene}_i{isoform}"
                records.append(
                    generate.FastaRecord(
                        name, f"{name} gene_id=g{gene}", sequence, f"g{gene}"
                    )
                )
        ambiguous = generate.make_ambiguity_records(records, 3)
        self.assertEqual([row.name for row in records], [row.name for row in ambiguous])
        self.assertEqual([row.gene for row in records], [row.gene for row in ambiguous])
        self.assertTrue(
            any(a.sequence != b.sequence for a, b in zip(records, ambiguous))
        )

    def test_core_decision_metrics(self) -> None:
        self.assertAlmostEqual(evaluate.matthews(8, 1, 9, 2), 0.7035264707)
        self.assertEqual(evaluate.average_precision([1, 0], [0.0, 0.0]), 0.5)
        self.assertAlmostEqual(
            evaluate.average_precision([1, 0, 1], [0.9, 0.8, 0.7]),
            (1.0 + 2.0 / 3.0) / 2.0,
        )
        self.assertAlmostEqual(
            evaluate.concordance_correlation([0, 1, 2], [0, 1, 2]),
            1.0,
        )
        self.assertAlmostEqual(evaluate.spearman([1, 1, 2], [2, 2, 3]), 1.0)

    def test_isoform_switch_score_is_gene_total_invariant(self) -> None:
        truth_genes = {
            "g1": {"is_isoform_switch": "1"},
            "g2": {"is_isoform_switch": "0"},
        }
        truth_isoforms = [
            {
                "truth_gene": "g1",
                "truth_transcript": "g1_i1",
                "condition": "A",
                "mean_proportion": "0.8",
            },
            {
                "truth_gene": "g1",
                "truth_transcript": "g1_i2",
                "condition": "A",
                "mean_proportion": "0.2",
            },
            {
                "truth_gene": "g1",
                "truth_transcript": "g1_i1",
                "condition": "B",
                "mean_proportion": "0.2",
            },
            {
                "truth_gene": "g1",
                "truth_transcript": "g1_i2",
                "condition": "B",
                "mean_proportion": "0.8",
            },
            {
                "truth_gene": "g2",
                "truth_transcript": "g2_i1",
                "condition": "A",
                "mean_proportion": "0.5",
            },
            {
                "truth_gene": "g2",
                "truth_transcript": "g2_i2",
                "condition": "A",
                "mean_proportion": "0.5",
            },
            {
                "truth_gene": "g2",
                "truth_transcript": "g2_i1",
                "condition": "B",
                "mean_proportion": "0.5",
            },
            {
                "truth_gene": "g2",
                "truth_transcript": "g2_i2",
                "condition": "B",
                "mean_proportion": "0.5",
            },
        ]
        design = [
            {"sample_id": "A1", "condition": "A"},
            {"sample_id": "A2", "condition": "A"},
            {"sample_id": "B1", "condition": "B"},
            {"sample_id": "B2", "condition": "B"},
        ]
        counts = {
            "g1_i1": {"A1": 80, "A2": 160, "B1": 40, "B2": 20},
            "g1_i2": {"A1": 20, "A2": 40, "B1": 160, "B2": 80},
            "g2_i1": {"A1": 50, "A2": 100, "B1": 75, "B2": 25},
            "g2_i2": {"A1": 50, "A2": 100, "B1": 75, "B2": 25},
        }
        _, scores = evaluate.evaluate_isoforms(
            truth_genes, truth_isoforms, design, counts
        )
        self.assertAlmostEqual(scores["g1"]["effect"], 0.6)
        self.assertAlmostEqual(scores["g2"]["effect"], 0.0)
        self.assertGreater(scores["g1"]["score"], scores["g2"]["score"])

    def test_pareto_dominance_uses_quality_and_resources(self) -> None:
        better = {
            "gene_de_mcc": "0.9",
            "isoform_switch_auprc": "0.8",
            "log2_fold_change_concordance": "0.9",
            "gene_de_false_positive_rate": "0.01",
            "effect_direction_reversal_rate": "0",
            "end_to_end_seconds": "10",
            "end_to_end_peak_rss_bytes": "100",
        }
        worse = {
            "gene_de_mcc": "0.8",
            "isoform_switch_auprc": "0.7",
            "log2_fold_change_concordance": "0.8",
            "gene_de_false_positive_rate": "0.02",
            "effect_direction_reversal_rate": "0.1",
            "end_to_end_seconds": "20",
            "end_to_end_peak_rss_bytes": "200",
        }
        tradeoff = dict(worse, end_to_end_seconds="5")
        self.assertTrue(summarize.dominates(better, worse))
        self.assertFalse(summarize.dominates(better, tradeoff))
        keys = summarize.pareto_case_keys(
            [
                {"case_id": "c1", "tool": "fast", "pareto": 1},
                {"case_id": "c1", "tool": "slow", "pareto": 0},
                {"case_id": "c2", "tool": "quality", "pareto": "1"},
            ]
        )
        self.assertEqual(keys, {("c1", "fast"), ("c2", "quality")})

    def test_paired_uncertainty_bootstraps_seed_clusters(self) -> None:
        rows = []
        for seed in ("1", "2"):
            for scenario in ("clean", "degraded"):
                case = f"seed{seed}_{scenario}"
                for tool, mcc in (("mintx", 0.7), ("rnaspades", 0.8)):
                    row = {
                        "tool": tool,
                        "case_id": case,
                        "seed": seed,
                        "scenario": scenario,
                    }
                    for metric in summarize.PRIMARY_METRICS:
                        row[metric] = str(
                            mcc if metric in summarize.HIGHER_IS_BETTER else 1.0 - mcc
                        )
                    rows.append(row)
        paired = summarize.paired_vs_mintx(rows, 20, 7)
        mcc = next(
            row
            for row in paired
            if row["comparison_tool"] == "rnaspades" and row["metric"] == "gene_de_mcc"
        )
        self.assertEqual(mcc["paired_cases"], 4)
        self.assertEqual(mcc["paired_seeds"], 2)
        self.assertEqual(mcc["bootstrap_unit"], "seed")

    def test_replacement_runs_override_profiles_and_add_ablation(self) -> None:
        base = [
            {"case_id": "c1", "tool": "mintx", "value": "old"},
            {"case_id": "c1", "tool": "trinity", "value": "external"},
        ]
        replacement = [
            {"case_id": "c1", "tool": "mintx", "value": "product"},
            {"case_id": "c1", "tool": "mintx_unitigs", "value": "legacy"},
        ]
        rows = summarize.merge_run_rows(base, replacement)
        by_tool = {row["tool"]: row for row in rows}
        self.assertEqual(by_tool["mintx"]["value"], "product")
        self.assertEqual(by_tool["mintx_unitigs"]["value"], "legacy")
        self.assertEqual(by_tool["trinity"]["value"], "external")

    def test_later_replacement_rows_win(self) -> None:
        base = [{"case_id": "c1", "tool": "mintx_unitigs", "value": "old"}]
        replacements = [
            {"case_id": "c1", "tool": "mintx_unitigs", "value": "min-count-2"},
            {"case_id": "c1", "tool": "mintx_unitigs", "value": "matched"},
        ]
        rows = summarize.merge_run_rows(base, replacements)
        self.assertEqual(rows[0]["value"], "matched")

    def test_mintx_acceptance_requires_quality_and_two_x_speedup(self) -> None:
        rows = []
        for tool, mcc, switch, seconds in (
            ("mintx", 0.90, 0.90, 1.0),
            ("rnaspades", 0.91, 0.92, 3.0),
        ):
            row = {
                "tool": tool,
                "gene_de_mcc": str(mcc),
                "isoform_switch_auprc": str(switch),
            }
            for metric in summarize.PRIMARY_METRICS:
                row.setdefault(metric, "0")
            row["end_to_end_seconds"] = str(seconds)
            rows.append(row)
        checks = summarize.mintx_acceptance_checks(rows)
        overall = next(
            row for row in checks if row["check"] == "mintx_overall_acceptance"
        )
        self.assertEqual(overall["status"], "pass")
        rows[0]["isoform_switch_auprc"] = "0.80"
        failed = summarize.mintx_acceptance_checks(rows)
        overall = next(
            row for row in failed if row["check"] == "mintx_overall_acceptance"
        )
        self.assertEqual(overall["status"], "fail")

    def test_generator_writes_truth_effect_tables(self) -> None:
        records = [
            generate.FastaRecord("g1_i1", "g1_i1 gene_id=g1", "A" * 200, "g1"),
            generate.FastaRecord("g1_i2", "g1_i2 gene_id=g1", "C" * 200, "g1"),
        ]
        categories = {
            "g1": {"category": "isoform_switch", "condition_b_multiplier": 1.0}
        }
        sample_rows = [
            {"sample_id": "A1", "condition": "A"},
            {"sample_id": "A2", "condition": "A"},
            {"sample_id": "B1", "condition": "B"},
            {"sample_id": "B2", "condition": "B"},
        ]
        weights = {
            "A1": {"g1_i1": 80, "g1_i2": 20},
            "A2": {"g1_i1": 80, "g1_i2": 20},
            "B1": {"g1_i1": 20, "g1_i2": 80},
            "B2": {"g1_i1": 20, "g1_i2": 80},
        }
        with tempfile.TemporaryDirectory() as root:
            gene_path = Path(root) / "genes.tsv"
            isoform_path = Path(root) / "isoforms.tsv"
            generate.write_truth_effects(
                gene_path,
                isoform_path,
                records,
                categories,
                sample_rows,
                weights,
            )
            genes = evaluate.read_tsv(gene_path)
            isoforms = evaluate.read_tsv(isoform_path)
        self.assertEqual(genes[0]["is_gene_de"], "0")
        self.assertEqual(genes[0]["is_isoform_switch"], "1")
        self.assertEqual(len(isoforms), 4)


if __name__ == "__main__":
    unittest.main()
