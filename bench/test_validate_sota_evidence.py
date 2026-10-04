from __future__ import annotations

import csv
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

from bench import validate_sota_evidence as sota


def table(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


class SotaEvidenceTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.provenance = {"engine": "v2", "source_revision": "fixture-revision",
                           "binary_sha256": "a" * 64, "configuration_sha256": "c" * 64}
        self.tools = ["mintx-v2", *sota.BASELINES]
        self.plan = {"frozen_at": "2026-10-02T00:00:00Z", "candidate_provenance": self.provenance,
                     "development_biological_samples": ["development-biosample"],
                     "development_accessions": ["DRR016127"], "samples": [],
                     "panel_specification": {"minimum_independent_samples": 6, "minimum_species": 3,
                         "minimum_samples_per_organism_group": {"plant": 2, "human": 2, "other_animal": 2},
                         "minimum_read_lengths": 2, "minimum_strand_protocols": 2, "minimum_full_depth_samples": 1,
                         "required_synthetic_conditions": sorted(sota.SYNTHETIC_CONDITIONS),
                         "required_spike_truth_kinds": ["SIRV", "ERCC"]}}
        self.manifest = {"schema_version": 1, "claim_scope": sota.CLAIM,
                         "candidate_tool": "mintx-v2", "baseline_tools": list(sota.BASELINES),
                         "candidate_provenance": self.provenance, "holdout_plan": "plan.json", "real": []}
        metrics = self.fields(3)
        for i in range(6):
            sample = f"sample-{i}"
            self.plan["samples"].append({"sample_id": sample, "biological_sample_id": f"bio-{i}",
                "accessions": [f"run-{i}"], "species": ("Arabidopsis", "Human", "Mouse")[i // 2],
                "organism_group": ("plant", "human", "other_animal")[i // 2],
                "read_length": 100 if i % 2 else 150, "strand_protocol": "reverse" if i % 2 else "unstranded",
                "depth": "full" if i == 0 else "subsample"})
            signature = hashlib.sha256(sample.encode()).hexdigest()
            comparison = f"{sample}.comparison.tsv"
            table(self.root / comparison, [{"tool": tool, **(self.fields(4) if tool == "mintx-v2" else metrics)} for tool in self.tools])
            population = f"{sample}.population.tsv"
            table(self.root / population, [{"transcript": f"tx-{j}", "length": 100, "expressed": 1} for j in range(10)])
            pafs = {}
            for tool in self.tools:
                path = self.root / f"{sample}.{tool}.paf"
                count = 4 if tool == "mintx-v2" else 3
                path.write_text("".join(f"query-{j}\t100\t0\t100\t+\ttx-{j}\t100\t0\t100\t100\t100\t60\n" for j in range(count)))
                pafs[tool] = path.name
            resources = f"{sample}.resources.tsv"
            table(self.root / resources, [{"tool": tool, "replicate": j, "status": "ok",
                "seconds": 50 if tool == "mintx-v2" else 100, "peak_ram_gib": 3 if tool == "mintx-v2" else 10,
                "threads": 8, "environment_signature": "e" * 64, "input_signature": signature,
                "binary_sha256": "a" * 64 if tool == "mintx-v2" else "b" * 64,
                "command": "mintx --engine v2 --threads 8" if tool == "mintx-v2" else f"{tool} --threads 8"}
                for tool in self.tools for j in range(3)])
            self.manifest["real"].append({"sample_id": sample, "biological_sample_id": f"bio-{i}",
                "accessions": [f"run-{i}"], "comparison": comparison,
                "population": population, "pafs": pafs, "resource_runs": resources,
                "input_signature": signature, "evaluation_started_at": "2026-10-03T00:00:00Z"})
        synthetic = {}
        for tool in self.tools:
            path = self.root / f"synthetic.{tool}.tsv"
            table(path, [{"metric": name, "value": value} for name, value in {
                "full_transcript_recall": 0.9, "partial_or_full_transcript_recall": 0.95,
                "kmer_recall": 0.98, "kmer_precision": 0.99, "path_chimeric_rate": 0.001}.items()])
            synthetic[tool] = path.name
        self.manifest["synthetic"] = [{"dataset": "fixture-synthetic", "candidate_provenance": self.provenance,
                                       "metrics": synthetic, "conditions": sorted(sota.SYNTHETIC_CONDITIONS)}]
        for kind, fields in (
            ("spike_in", {"spike_recall": 0.9, "spike_precision": 0.99, "abundance_spearman": 0.95, "chimera_rate": 0.001}),
            ("abundance", {"abundance_rank_spearman_mean": 0.95, "top_decile_overlap_mean": 0.95, "reference_tpm_covered_fraction_mean": 0.95}),
            ("decision", {"gene_de_mcc": 0.9, "isoform_switch_auprc": 0.9, "dtu_reproducibility": 0.9}),
        ):
            table(self.root / f"{kind}.tsv", [{"tool": tool, **fields} for tool in self.tools])
            self.manifest[kind] = [{"dataset": f"fixture-{kind}", "candidate_provenance": self.provenance,
                                    "metrics": f"{kind}.tsv", "truth_kinds": ["SIRV", "ERCC"] if kind == "spike_in" else []}]

    @staticmethod
    def fields(count: int) -> dict:
        return {"status": "ok", "evaluation_signature": "f" * 64,
            "reference_90_recall": count / 10, "expressed_90_recall": count / 10,
            "reference_transcripts": 10, "expressed_tpm1_transcripts": 10,
            "reference_bidirectional_90_recovered": count, "reference_bidirectional_90_recall": count / 10,
            "expressed_bidirectional_90_recovered": count, "expressed_bidirectional_90_recall": count / 10,
            "remap_proper_pair_rate": 0.9, "fragment_explanation_rate": 0.95,
            "splice_junction_precision": 0.95, "expressed_splice_junction_recall": 0.8, "busco_complete_percent": 90,
            "chimera_candidate_rate": 0.001, "strict_chimera_candidate_rate": 0.001, "ultra_chimera_candidate_rate": 0.001,
            "chimera_candidate_sequences": 1, "strict_chimera_candidate_sequences": 1, "ultra_chimera_candidate_sequences": 1,
            "assembly_seconds": 50 if count == 4 else 100, "peak_ram_gib": 3 if count == 4 else 10}

    def run_check(self) -> dict:
        (self.root / "plan.json").write_text(json.dumps(self.plan))
        self.manifest["holdout_plan_sha256"] = sota.sha256(self.root / "plan.json")
        path = self.root / "manifest.json"
        path.write_text(json.dumps(self.manifest))
        return sota.EvidenceCheck(path).run()

    def test_complete_frozen_fixture_passes_and_reports_paired_gains(self) -> None:
        result = self.run_check()
        self.assertEqual(result["status"], "pass", result["errors"] or result["failures"])
        self.assertTrue(result["sota_established"])
        self.assertEqual(len(result["sample_intervals"]), 8)
        self.assertEqual(result["paired_recovery"][0]["gained_transcripts"], ["tx-3"])
        self.assertEqual(result["paired_recovery"][0]["lost"], 0)

    def test_another_subsample_seed_is_not_an_independent_sample(self) -> None:
        self.plan["samples"][1]["biological_sample_id"] = "bio-0"
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertFalse(result["sota_established"])
        self.assertTrue(any("independent" in error for error in result["errors"]))

    def test_development_overlap_is_a_failed_holdout(self) -> None:
        self.plan["development_accessions"].append("run-0")
        result = self.run_check()
        self.assertEqual(result["status"], "fail")
        self.assertIn("unused_accessions", {failure["check"] for failure in result["failures"]})

    def test_result_sample_must_match_the_declared_biosample(self) -> None:
        self.manifest["real"][0]["biological_sample_id"] = "development-biosample"
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertTrue(any("sample identity differs" in error for error in result["errors"]))

    def test_missing_supporting_panel_never_passes(self) -> None:
        del self.manifest["abundance"]
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertIn("missing mandatory abundance evidence", result["errors"])

    def test_missing_external_comparator_is_insufficient(self) -> None:
        self.manifest["baseline_tools"].remove("trinity")
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertFalse(result["sota_established"])

    def test_candidate_cannot_change_after_freezing(self) -> None:
        self.manifest["candidate_provenance"] = {**self.provenance, "binary_sha256": "d" * 64}
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertTrue(any("frozen candidate" in error for error in result["errors"]))

    def test_legacy_supporting_measurements_are_insufficient(self) -> None:
        self.manifest["abundance"][0]["candidate_provenance"] = {**self.provenance, "engine": "legacy"}
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertTrue(any("legacy results" in error for error in result["errors"]))

    def test_development_summary_cannot_establish_sota_even_when_metrics_win(self) -> None:
        path = self.root / "failure-summary.tsv"
        table(path, [{"mintx_bi90": 4, "sota_bi90": 3, "intersection": 3, "mintx_only": 1, "sota_only": 0}])
        result = sota.development_summary([self.root / "sample-0.comparison.tsv"], path, "mintx-v2", list(sota.BASELINES))
        self.assertEqual(result["status"], "development_only")
        self.assertFalse(result["sota_established"])
        self.assertEqual(result["gaps"][0]["expressed_bidirectional_90_recovered"]["candidate_minus_baseline"], 1)

    def test_diluted_chimera_rate_does_not_hide_more_errors(self) -> None:
        path = self.root / "sample-0.comparison.tsv"
        with path.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        rows[0]["chimera_candidate_sequences"] = 2
        rows[0]["chimera_candidate_rate"] = 0.0005
        table(path, rows)
        result = self.run_check()
        self.assertEqual(result["status"], "fail")
        self.assertIn("chimera_candidate_sequences", {failure["check"] for failure in result["failures"]})

    def test_reported_recovery_must_match_actual_paf_set(self) -> None:
        path = self.root / "sample-0.mintx-v2.paf"
        path.write_text("".join(path.read_text().splitlines(keepends=True)[:3]))
        result = self.run_check()
        self.assertEqual(result["status"], "fail")
        self.assertIn("reference_recovery_reproduced", {failure["check"] for failure in result["failures"]})

    def test_two_resource_repeats_are_insufficient(self) -> None:
        path = self.root / "sample-0.resources.tsv"
        with path.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        table(path, [row for row in rows if not (row["tool"] == "mintx-v2" and row["replicate"] == "2")])
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertTrue(any("three resource repeats" in error for error in result["errors"]))

    def test_pre_freeze_evaluation_is_not_holdout_evidence(self) -> None:
        self.manifest["real"][0]["evaluation_started_at"] = "2026-10-01T00:00:00Z"
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertTrue(any("after freezing" in error for error in result["errors"]))

    def test_bootstrap_resamples_samples_and_is_reproducible(self) -> None:
        values = [-0.1, 0.2, 0.1, 0.15, 0.3, 0.0]
        first = sota.bootstrap_interval(values, comparisons=8, iterations=1000)
        self.assertEqual(first, sota.bootstrap_interval(values, comparisons=8, iterations=1000))
        self.assertEqual(first["samples"], 6)
        self.assertLessEqual(first["lower"], first["mean"])
        self.assertGreaterEqual(first["upper"], first["mean"])
        tied = sota.bootstrap_interval([0] * 6, comparisons=8, iterations=1000)
        self.assertEqual(tied["lower"], 0)

    def test_malformed_paf_is_not_silently_ignored(self) -> None:
        path = self.root / "broken.paf"
        path.write_text("not a paf\n")
        with self.assertRaisesRegex(ValueError, "malformed PAF"):
            sota.reciprocal90(path, {"tx": (100, True)})


if __name__ == "__main__":
    unittest.main()
