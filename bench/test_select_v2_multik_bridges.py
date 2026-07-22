from __future__ import annotations

import unittest

from bench.select_v2_multik_bridges import novel_boundaries


class SelectV2MultikBridgesTests(unittest.TestCase):
    def test_only_high_k_to_low_k_transitions_become_boundaries(self) -> None:
        self.assertEqual(novel_boundaries(300, [(20, 120), (150, 280)], 31), [20, 135, 280])
        self.assertEqual(novel_boundaries(300, [(0, 180), (160, 300)], 31), [])
        self.assertEqual(novel_boundaries(300, [], 31), [])


if __name__ == "__main__":
    unittest.main()
