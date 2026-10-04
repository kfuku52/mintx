from __future__ import annotations

import csv
import tempfile
import unittest
from pathlib import Path

from bench import validate_v2_acceptance as acceptance


class V2AcceptanceTests(unittest.TestCase):
    def test_real_gates_include_proper_pair_and_resources(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "comparison_full.tsv"
            fields = {
                "reference_90_recall": 0.8,
                "expressed_90_recall": 0.8,
                "reference_transcripts": 1000,
                "expressed_tpm1_transcripts": 1000,
                "reference_bidirectional_90_recovered": 750,
                "reference_bidirectional_90_recall": 0.75,
                "expressed_bidirectional_90_recovered": 750,
                "expressed_bidirectional_90_recall": 0.75,
                "remap_proper_pair_rate": 0.9,
                "fragment_explanation_rate": 0.95,
                "splice_junction_precision": 0.95,
                "expressed_splice_junction_recall": 0.8,
                "busco_complete_percent": 90,
                "chimera_candidate_rate": 0.01,
                "strict_chimera_candidate_rate": 0.005,
                "ultra_chimera_candidate_rate": 0.001,
                "chimera_candidate_sequences": 10,
                "strict_chimera_candidate_sequences": 5,
                "ultra_chimera_candidate_sequences": 1,
                "assembly_seconds": 100,
                "peak_ram_gib": 10,
            }
            self.write_tools(path, fields, {**fields, "assembly_seconds": 70, "peak_ram_gib": 5})
            gates = acceptance.real_gates(path, "rnaspades", "mintx-v2")
            self.assertTrue(all(gate.passed for gate in gates))
            self.assertIn("remap_proper_pair_rate", {gate.metric for gate in gates})
            # The previous one-direction tolerance could conceal this loss.
            candidate = {**fields, "assembly_seconds": 70, "peak_ram_gib": 5,
                         "expressed_bidirectional_90_recovered": 749,
                         "expressed_bidirectional_90_recall": 0.749}
            self.write_tools(path, fields, candidate)
            failed = {g.metric for g in acceptance.real_gates(path, "rnaspades", "mintx-v2") if not g.passed}
            self.assertEqual(failed, {"expressed_bidirectional_90_recovered", "expressed_bidirectional_90_recall"})
            # More output must not dilute an increased chimera count.
            candidate = {**fields, "assembly_seconds": 70, "peak_ram_gib": 5,
                         "chimera_candidate_sequences": 11, "chimera_candidate_rate": 0.009}
            self.write_tools(path, fields, candidate)
            failed = {g.metric for g in acceptance.real_gates(path, "rnaspades", "mintx-v2") if not g.passed}
            self.assertEqual(failed, {"chimera_candidate_sequences"})
            candidate["expressed_tpm1_transcripts"] = 900
            self.write_tools(path, fields, candidate)
            self.assertIn("expressed_tpm1_transcripts", {g.metric for g in acceptance.real_gates(path, "rnaspades", "mintx-v2") if not g.passed})

    def test_non_finite_measurement_is_rejected(self) -> None:
        with self.assertRaisesRegex(SystemExit, "non-finite"):
            acceptance.number({"tool": "mintx-v2", "recall": "inf"}, "recall")

    def test_non_finite_synthetic_measurement_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "synthetic.tsv"
            path.write_text("metric\tvalue\nfull_transcript_recall\tnan\n")
            with self.assertRaisesRegex(SystemExit, "non-finite"):
                acceptance.read_metric_value_table(path)

    def test_duplicate_tools_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "results.tsv"
            path.write_text("tool\tstatus\nrnaspades\tok\nrnaspades\tok\n")
            with self.assertRaisesRegex(SystemExit, "duplicate"):
                acceptance.index_tools(path)

    def test_nonpositive_resources_and_invalid_recall_are_rejected(self) -> None:
        with self.assertRaisesRegex(SystemExit, "positive"):
            acceptance.ratio_row_gate("real", "x", "assembly_seconds",
                                      {"assembly_seconds": "0"}, {"assembly_seconds": "0"}, 0.75)
        with self.assertRaisesRegex(SystemExit, "within"):
            acceptance.require_metric({"full_transcript_recall": 2.0}, "full_transcript_recall")

    def test_summary_fails_one_regression(self) -> None:
        gates = [
            acceptance.Gate("synthetic", "x", "recall", 0.9, 0.8, ">= baseline", False)
        ]
        summary = acceptance.summarize(gates)
        self.assertEqual(summary["status"], "fail")
        self.assertEqual(summary["failed"], 1)

    @staticmethod
    def write_tools(path: Path, baseline: dict[str, float], candidate: dict[str, float]) -> None:
        fields = ["tool", *baseline]
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerow({"tool": "rnaspades", **baseline})
            writer.writerow({"tool": "mintx-v2", **candidate})


if __name__ == "__main__":
    unittest.main()
