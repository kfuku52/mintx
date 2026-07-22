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
                "remap_proper_pair_rate": 0.9,
                "fragment_explanation_rate": 0.95,
                "splice_junction_precision": 0.95,
                "expressed_splice_junction_recall": 0.8,
                "busco_complete_percent": 90,
                "chimera_candidate_rate": 0.01,
                "strict_chimera_candidate_rate": 0.005,
                "ultra_chimera_candidate_rate": 0.001,
                "assembly_seconds": 100,
                "peak_ram_gib": 10,
            }
            self.write_tools(path, fields, {**fields, "assembly_seconds": 70, "peak_ram_gib": 5})
            gates = acceptance.real_gates(path, "rnaspades", "mintx-v2")
            self.assertTrue(all(gate.passed for gate in gates))
            self.assertIn("remap_proper_pair_rate", {gate.metric for gate in gates})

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
