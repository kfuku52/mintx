import unittest

from bench.evaluate_continuous_full_panel import aggregate_by_tool


class EvaluateContinuousFullPanelTest(unittest.TestCase):
    def test_aggregate_uses_truth_and_record_denominators(self):
        rows = [
            {
                "cycle": "Cycle899",
                "tool": "mintx",
                "truth_transcripts": 10,
                "truth_kmers": 100,
                "assembly_records": 20,
                "assembly_kmers": 200,
                "exact_full_1record_count": 4,
                "single_record_full90_count": 8,
                "mean_best_1record_coverage": 0.8,
                "chimeric_records": 2,
                "uncontained_records": 3,
                "kmer_precision": 0.9,
                "kmer_recall": 0.7,
            },
            {
                "cycle": "Cycle899",
                "tool": "mintx",
                "truth_transcripts": 30,
                "truth_kmers": 300,
                "assembly_records": 20,
                "assembly_kmers": 100,
                "exact_full_1record_count": 6,
                "single_record_full90_count": 12,
                "mean_best_1record_coverage": 0.4,
                "chimeric_records": 1,
                "uncontained_records": 2,
                "kmer_precision": 0.6,
                "kmer_recall": 0.5,
            },
        ]
        result = aggregate_by_tool(rows)[0]
        self.assertEqual(result["truth_transcripts"], 40)
        self.assertEqual(result["assembly_records"], 40)
        self.assertEqual(result["exact_full_1record_recall"], 0.25)
        self.assertEqual(result["single_record_full90_recall"], 0.5)
        self.assertAlmostEqual(result["mean_best_1record_coverage"], 0.5)
        self.assertEqual(result["chimeric_rate"], 0.075)
        self.assertEqual(result["uncontained_records"], 5)
        self.assertAlmostEqual(result["kmer_precision"], 0.8)
        self.assertAlmostEqual(result["kmer_recall"], 0.55)


if __name__ == "__main__":
    unittest.main()
