from __future__ import annotations

import unittest

from bench import score_fragment_candidate_views as score


class FragmentCandidateViewTests(unittest.TestCase):
    def test_sparse_index_recovers_all_exact_mapping_starts(self) -> None:
        candidates = [
            score.Candidate(0, "MinTx_c0", "gene_a", "AAACCCAAACCC"),
            score.Candidate(1, "MinTx_c0", "gene_a", "GGGAAATTTCCC"),
        ]
        index = score.candidate_index(candidates, 3, 4)
        self.assertEqual(
            score.exact_mappings("AAACCC", candidates, index, 3),
            [(0, 0), (0, 6)],
        )

    def test_ordered_placements_preserve_multiple_locations(self) -> None:
        placements = score.ordered_placements(
            [(0, 2), (0, 12), (1, 4)],
            [(0, 20), (1, 3), (1, 14)],
            6,
        )
        self.assertEqual(placements, [(0, 24), (0, 14), (1, 16)])


if __name__ == "__main__":
    unittest.main()
