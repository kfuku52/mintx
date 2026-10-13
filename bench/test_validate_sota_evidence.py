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
        self.candidate_command = ["mintx", "assemble", "--engine", "v2", "--v2-min-count", "3",
                                  "--v2-threads", "8", "--left", "left.fq", "--right", "right.fq",
                                  "--output", "assembly.fa"]
        self.provenance = {"engine": "v2", "source_revision": "fixture-revision",
                           "binary_sha256": "a" * 64, "candidate_command": self.candidate_command,
                           "configuration_sha256": sota.candidate_configuration_sha256(self.candidate_command)}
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
            assemblies = {}
            for tool in self.tools:
                assembly = self.root / f"{sample}.{tool}.fa"
                count = 4 if tool == "mintx-v2" else 3
                assembly.write_text("".join(f">query-{j}\n{'A' * 100}\n" for j in range(count)))
                assemblies[tool] = {"assembly": assembly.name, "assembly_sha256": sota.sha256(assembly)}
            table(self.root / comparison, [{"tool": tool, **assemblies[tool],
                **(self.fields(4) if tool == "mintx-v2" else metrics)} for tool in self.tools])
            evaluation_inputs = {"evaluation_schema_version": sota.evaluation.EVALUATION_SCHEMA_VERSION,
                "alignment_parameters": {"reference": list(sota.evaluation.REFERENCE_ALIGNMENT_OPTIONS),
                    "genome_index": list(sota.evaluation.GENOME_INDEX_OPTIONS),
                    "genome": list(sota.evaluation.GENOME_ALIGNMENT_OPTIONS), "remap": ["-k", "1"]},
                "skip_reference": False, "skip_chimera": False, "skip_remap": False}
            for name in ("left", "right", "reference_cdna", "reference_genome", "reference_gtf", "salmon_quant",
                         "minimap2", "bowtie2", "bowtie2_build"):
                artifact = self.root / f"{sample}.{name}.fixture"
                artifact.write_text(f"{sample}:{name}\n")
                evaluation_inputs[name] = (sota.evaluation.executable_manifest(str(artifact))
                    if name in ("minimap2", "bowtie2", "bowtie2_build")
                    else sota.evaluation.file_manifest(artifact))
            evaluation_signature = sota.evaluation.manifest_signature(evaluation_inputs)
            evaluation_document = f"{sample}.evaluation_inputs.json"
            (self.root / evaluation_document).write_text(json.dumps({"evaluation_schema_version": sota.evaluation.EVALUATION_SCHEMA_VERSION,
                "evaluation_signature": evaluation_signature, "inputs": evaluation_inputs}))
            self._set_column(comparison, "evaluation_signature", evaluation_signature)
            population = f"{sample}.population.tsv"
            table(self.root / population, [{"transcript": f"tx-{j}", "length": 100, "expressed": 1} for j in range(10)])
            pafs = {}
            for tool in self.tools:
                path = self.root / f"{sample}.{tool}.paf"
                count = 4 if tool == "mintx-v2" else 3
                path.write_text("".join(f"query-{j}\t100\t0\t100\t+\ttx-{j}\t100\t0\t100\t100\t100\t60\n" for j in range(count)))
                pafs[tool] = path.name
            resources = f"{sample}.resources.tsv"
            resource_rows = []
            for tool in self.tools:
                for j in range(3):
                    command = self.candidate_command if tool == "mintx-v2" else [tool, "--threads", "8"]
                    record = {"tool": tool, "replicate": j, "status": "ok", **assemblies[tool],
                        "seconds": 50 if tool == "mintx-v2" else 100, "peak_ram_gib": 3 if tool == "mintx-v2" else 10,
                        "threads": 8, "environment_signature": "e" * 64, "input_signature": signature,
                        "binary_sha256": "a" * 64 if tool == "mintx-v2" else "b" * 64,
                        "command": command}
                    receipt = f"{sample}.{tool}.{j}.execution.json"
                    (self.root / receipt).write_text(json.dumps(record))
                    resource_rows.append({**record, "command": sota.shlex.join(command), "run_record": receipt})
            table(self.root / resources, resource_rows)
            self.manifest["real"].append({"sample_id": sample, "biological_sample_id": f"bio-{i}",
                "accessions": [f"run-{i}"], "comparison": comparison,
                "population": population, "pafs": pafs, "resource_runs": resources,
                "input_signature": signature, "evaluation_started_at": "2026-10-03T00:00:00Z",
                "candidate_execution": f"{sample}.mintx-v2.0.execution.json",
                "evaluation_inputs": evaluation_document})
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

    def _set_column(self, name: str, column: str, value: str) -> None:
        path = self.root / name
        rows = sota.acceptance.read_rows(path)
        for row in rows:
            row[column] = value
        table(path, rows)

    def mutate_evaluation(self, change, *, rebind: bool = True) -> None:
        sample = self.manifest["real"][0]
        path = self.root / sample["evaluation_inputs"]
        document = json.loads(path.read_text())
        change(document)
        if rebind:
            document["evaluation_signature"] = sota.evaluation.manifest_signature(document["inputs"])
            self._set_column(sample["comparison"], "evaluation_signature", document["evaluation_signature"])
        path.write_text(json.dumps(document))

    def test_real_quality_requires_actual_evaluation_document(self) -> None:
        del self.manifest["real"][0]["evaluation_inputs"]
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertFalse(result["sota_established"])

    def test_relocated_or_swapped_identical_read_bytes_are_not_independent_samples(self) -> None:
        before, after = self.manifest["real"][:2]
        original = json.loads((self.root / before["evaluation_inputs"]).read_text())
        path = self.root / after["evaluation_inputs"]
        changed = json.loads(path.read_text())
        for target, source in (("left", "right"), ("right", "left")):
            changed["inputs"][target]["sha256"] = original["inputs"][source]["sha256"]
        changed["evaluation_signature"] = sota.evaluation.manifest_signature(changed["inputs"])
        path.write_text(json.dumps(changed))
        self._set_column(after["comparison"], "evaluation_signature", changed["evaluation_signature"])
        self.assertNotEqual(before["input_signature"], after["input_signature"])
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertTrue(any("identical raw paired-read bytes" in error for error in result["errors"]))

    def test_historical_evaluation_schemas_do_not_pass_rehashed_evidence(self) -> None:
        for version in (2, 3):
            with self.subTest(version=version):
                self.mutate_evaluation(lambda d: (d.update(evaluation_schema_version=version),
                    d["inputs"].update(evaluation_schema_version=version)))
                result = self.run_check()
                self.assertEqual(result["status"], "insufficient_evidence")
                self.assertFalse(result["sota_established"])

    def test_forward_only_query_and_mismatched_index_options_are_rejected(self) -> None:
        sample = self.manifest["real"][0]
        original = json.loads((self.root / sample["evaluation_inputs"]).read_text())
        for scope, options in (("genome", ["-x", "splice:hq", "-uf"]),
                               ("genome", ["-x", "splice", "-u", "b"]),
                               ("genome_index", ["-d"]),
                               ("genome_index", ["-x", "splice", "-d"])):
            with self.subTest(scope=scope, options=options):
                (self.root / sample["evaluation_inputs"]).write_text(json.dumps(original))
                self.mutate_evaluation(lambda d: d["inputs"]["alignment_parameters"].update({scope: options}))
                self.assertEqual(self.run_check()["status"], "insufficient_evidence")

    def test_tampered_evaluation_signature_and_cross_row_drift_are_rejected(self) -> None:
        self.mutate_evaluation(lambda d: d.update(evaluation_signature="0" * 64), rebind=False)
        self.assertEqual(self.run_check()["status"], "insufficient_evidence")
        self.mutate_evaluation(lambda d: None)
        sample = self.manifest["real"][0]
        path = self.root / sample["comparison"]
        rows = sota.acceptance.read_rows(path)
        rows[-1]["evaluation_signature"] = "1" * 64
        table(path, rows)
        self.assertEqual(self.run_check()["status"], "insufficient_evidence")

    def test_required_quality_stages_and_identity_digests_cannot_be_omitted(self) -> None:
        sample = self.manifest["real"][0]
        original = json.loads((self.root / sample["evaluation_inputs"]).read_text())
        invalid = [(key, True) for key in ("skip_reference", "skip_chimera", "skip_remap")]
        invalid += [(key, None) for key in ("reference_cdna", "reference_genome", "reference_gtf", "salmon_quant")]
        for key, value in invalid:
            with self.subTest(key=key):
                (self.root / sample["evaluation_inputs"]).write_text(json.dumps(original))
                self.mutate_evaluation(lambda d: d["inputs"].update({key: value}))
                self.assertEqual(self.run_check()["status"], "insufficient_evidence")
        for key in ("left", "right", "reference_cdna", "reference_genome", "reference_gtf", "salmon_quant",
                    "minimap2", "bowtie2", "bowtie2_build"):
            with self.subTest(digest=key):
                (self.root / sample["evaluation_inputs"]).write_text(json.dumps(original))
                self.mutate_evaluation(lambda d: d["inputs"][key].update(sha256="invalid"))
                self.assertEqual(self.run_check()["status"], "insufficient_evidence")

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

    def resource_rows(self) -> tuple[Path, list[dict]]:
        path = self.root / self.manifest["real"][0]["resource_runs"]
        with path.open() as handle:
            return path, list(csv.DictReader(handle, delimiter="\t"))

    def test_quality_changing_repeat_options_cannot_share_a_declared_config_hash(self) -> None:
        path, rows = self.resource_rows()
        for row in rows:
            if row["tool"] == "mintx-v2":
                row["command"] = row["command"].replace("--v2-min-count 3", f"--v2-min-count {2 + 100 * int(row['replicate'])}")
        table(path, rows)
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertFalse(result["sota_established"])
        self.assertTrue(any("resource command differs from frozen configuration" in error for error in result["errors"]))

    def test_actual_resource_execution_cannot_hide_behind_an_unchanged_table_command(self) -> None:
        path = self.root / "sample-0.mintx-v2.1.execution.json"
        record = json.loads(path.read_text())
        record["command"][record["command"].index("--v2-min-count") + 1] = "102"
        path.write_text(json.dumps(record))
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertTrue(any("actual candidate execution differs" in error for error in result["errors"]))

    def test_quality_producer_configuration_is_bound_even_if_every_resource_row_matches(self) -> None:
        original = self.root / "sample-0.mintx-v2.0.execution.json"
        record = json.loads(original.read_text())
        record["command"][record["command"].index("--v2-min-count") + 1] = "202"
        quality = self.root / "sample-0.quality-producer.json"
        quality.write_text(json.dumps(record))
        self.manifest["real"][0]["candidate_execution"] = quality.name
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertTrue(any("actual candidate execution differs" in error for error in result["errors"]))

    def test_old_manifest_without_actual_command_evidence_is_insufficient(self) -> None:
        del self.provenance["candidate_command"]
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertFalse(result["sota_established"])

    def test_missing_quality_or_resource_receipt_never_passes(self) -> None:
        del self.manifest["real"][0]["candidate_execution"]
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertFalse(result["sota_established"])

    def test_resource_table_without_execution_receipts_is_insufficient(self) -> None:
        path, rows = self.resource_rows()
        for row in rows:
            row.pop("run_record")
        table(path, rows)
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertFalse(result["sota_established"])

    def test_observed_inner_command_is_checked_against_the_frozen_command(self) -> None:
        path = self.root / "sample-0.mintx-v2.1.execution.json"
        record = json.loads(path.read_text())
        actual = record["command"][:]
        actual[actual.index("--v2-min-count") + 1] = "102"
        record["inner"] = {"status": "ok", "command": actual}
        path.write_text(json.dumps(record))
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertTrue(any("observed inner candidate command differs" in error for error in result["errors"]))

    def test_native_execution_rss_bytes_are_supported(self) -> None:
        path = self.root / "sample-0.mintx-v2.1.execution.json"
        record = json.loads(path.read_text())
        record["peak_rss_bytes"] = record.pop("peak_ram_gib") * 2**30
        record["inner"] = {"status": "ok", "command": record["command"]}
        path.write_text(json.dumps(record))
        result = self.run_check()
        self.assertEqual(result["status"], "pass", result["errors"] or result["failures"])

    def test_declared_configuration_digest_is_recomputed_from_command(self) -> None:
        self.provenance["configuration_sha256"] = "c" * 64
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertTrue(any("frozen configuration hash" in error for error in result["errors"]))

    def test_equivalent_spellings_and_relocated_paths_match_the_same_configuration(self) -> None:
        path, rows = self.resource_rows()
        for row in rows:
            if row["tool"] == "mintx-v2":
                # Executable/output relocation, order, short aliases and equals
                # spellings do not change the semantic command contract.
                row["command"] = ("/relocated/mintx assemble -o '/other output/run.fa' -2 /other/right.fq "
                                  "--v2-threads=8 -1 /other/left.fq --v2-min-count=3 --engine=v2")
        table(path, rows)
        result = self.run_check()
        self.assertEqual(result["status"], "pass", result["errors"] or result["failures"])

    def test_unknown_duplicate_and_conflicting_engine_options_are_rejected(self) -> None:
        for suffix, error in ((" --mystery-option 1", "unknown"),
                              (" --v2-min-count=3", "duplicate"),
                              (" --engine legacy", "duplicate"),
                              (" -o other.fa", "duplicate"),
                              (" --v2-balanced=true", "takes no value")):
            with self.subTest(suffix=suffix):
                with self.assertRaisesRegex(ValueError, error):
                    sota.normalized_candidate_command(sota.shlex.join(self.candidate_command) + suffix)

    def test_semantic_options_and_sidecar_presence_are_not_discarded(self) -> None:
        baseline = sota.candidate_configuration_sha256(self.candidate_command)
        for suffix in (" --revcomp-right", " --v2-read-store store", " --v2-resolve-thread-gaps"):
            with self.subTest(suffix=suffix):
                self.assertNotEqual(baseline, sota.candidate_configuration_sha256(sota.shlex.join(self.candidate_command) + suffix))
        first = self.candidate_command + ["--v2-terminal-extension-dominance", "3.0"]
        second = self.candidate_command + ["--v2-terminal-extension-dominance=3"]
        self.assertEqual(sota.candidate_configuration_sha256(first), sota.candidate_configuration_sha256(second))
        with self.assertRaisesRegex(ValueError, "integer"):
            sota.normalized_candidate_command(self.candidate_command + ["--v2-k", "27.5"])

    def test_standalone_frontend_is_supported_without_conflating_main_cli_defaults(self) -> None:
        command = ["mintx-v2", "-1", "left.fq", "-o", "out.fa", "--min-count", "3"]
        normalized = sota.normalized_candidate_command(command)
        self.assertEqual(normalized["frontend"], "standalone-v2")
        self.assertNotEqual(sota.candidate_configuration_sha256(command), sota.candidate_configuration_sha256(self.candidate_command))

    def test_repeated_long_read_inputs_retain_cardinality(self) -> None:
        one = self.candidate_command + ["--long-read", "a.fa"]
        two = one + ["--long-read", "b.fa"]
        self.assertNotEqual(sota.candidate_configuration_sha256(one), sota.candidate_configuration_sha256(two))

    def test_repeat_output_must_be_the_quality_evaluated_artifact(self) -> None:
        for tool in ("mintx-v2", "rnaspades"):
            with self.subTest(tool=tool):
                path = self.root / f"sample-0.{tool}.1.execution.json"
                original = path.read_text()
                record = json.loads(original)
                different = self.root / "different.fa"
                different.write_text(">different\n" + "C" * 100 + "\n")
                record.update(assembly=different.name, assembly_sha256=sota.sha256(different))
                path.write_text(json.dumps(record))
                result = self.run_check()
                self.assertEqual(result["status"], "insufficient_evidence")
                self.assertTrue(any("quality-evaluated assembly" in error for error in result["errors"]))
                path.write_text(original)

    def test_resource_numbers_must_match_actual_execution(self) -> None:
        path, rows = self.resource_rows()
        rows[0]["seconds"] = "49"
        table(path, rows)
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertTrue(any("measurements differ from actual execution" in error for error in result["errors"]))

    def test_quality_artifact_hash_is_verified_from_contents(self) -> None:
        (self.root / "sample-0.mintx-v2.fa").write_text(">changed\n" + "C" * 100 + "\n")
        result = self.run_check()
        self.assertEqual(result["status"], "insufficient_evidence")
        self.assertTrue(any("assembly hash mismatch" in error for error in result["errors"]))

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
