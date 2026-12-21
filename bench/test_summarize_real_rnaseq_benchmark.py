from __future__ import annotations

import unittest

from bench import summarize_real_rnaseq_benchmark as summary


class RealRnaSummaryTests(unittest.TestCase):
    @staticmethod
    def row() -> dict[str, str]:
        return {
            "tool": "mintx-v2", "status": "ok", "assembly_seconds": "50", "peak_ram_gib": "3",
            "total_sequences": "100", "total_bases": "10000", "n50": "100", "busco_n": "10",
            "reference_90_recall": "0.5", "expressed_90_recall": "0.5",
            "reference_transcripts": "100", "expressed_tpm1_transcripts": "10",
            "reference_bidirectional_90_recovered": "40", "reference_bidirectional_90_recall": "0.4",
            "expressed_bidirectional_90_recovered": "4", "expressed_bidirectional_90_recall": "0.4",
            "chimera_candidate_rate": "0.01", "strict_chimera_candidate_rate": "0.01", "ultra_chimera_candidate_rate": "0.01",
            "remap_mate_rate": "0.9", "remap_pair_any_rate": "0.9", "remap_pair_both_rate": "0.8",
            "remap_proper_pair_rate": "0.7", "fragment_explanation_rate": "0.8",
            "splice_junction_precision": "0.9", "splice_junction_recall": "0.9", "expressed_splice_junction_recall": "0.9",
            "redundant_sequence_fraction": "0.1", "busco_complete_percent": "90", "busco_single_percent": "80",
            "busco_duplicated_percent": "10", "busco_fragmented_percent": "0", "busco_missing_percent": "10",
        }

    def test_default_summary_uses_current_runner_tools(self) -> None:
        self.assertEqual(summary.ORDER, ["mintx-v3", "rnaspades", "rnabloom"])
        self.assertEqual(summary.DISPLAY["mintx-v3"], "MinTx v3")

    def test_recovery_count_rate_mismatch_is_rejected(self) -> None:
        row = self.row()
        summary.validate_row(row)
        row["expressed_bidirectional_90_recovered"] = "5"
        with self.assertRaisesRegex(SystemExit, "inconsistent"):
            summary.validate_row(row)

    def test_historical_summary_without_bi90_columns_stays_readable(self) -> None:
        row = self.row()
        for key in tuple(row):
            if "bidirectional" in key:
                del row[key]
        summary.validate_row(row)

    def test_partial_bi90_measurement_is_rejected(self) -> None:
        row = self.row()
        row["reference_bidirectional_90_recall"] = ""
        with self.assertRaisesRegex(SystemExit, "incomplete"):
            summary.validate_row(row)

    def test_non_finite_resource_or_busco_is_rejected(self) -> None:
        for key in ("assembly_seconds", "busco_complete_percent"):
            row = self.row()
            row[key] = "inf"
            with self.assertRaises(SystemExit):
                summary.validate_row(row)

    def test_duplicate_success_and_failure_cannot_silently_pick_success(self) -> None:
        with self.assertRaisesRegex(SystemExit, "duplicate"):
            summary.index_rows([{"tool": "rnaspades", "status": "ok"}, {"tool": "rnaspades", "status": "failed"}])

    def test_mismatched_quality_evaluation_inputs_are_rejected(self) -> None:
        with self.assertRaisesRegex(SystemExit, "input signatures"):
            summary.validate_quality_signatures([{"evaluation_signature": "a" * 64}, {"evaluation_signature": "b" * 64}])
        self.assertIsNone(summary.validate_quality_signatures([{}, {}]))


if __name__ == "__main__":
    unittest.main()
