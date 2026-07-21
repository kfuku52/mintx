#!/usr/bin/env python3

import importlib.util
import sys
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("split_read_discontinuous_contigs.py")
SPEC = importlib.util.spec_from_file_location("split_read_discontinuous_contigs", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


class SplitReadDiscontinuousContigsTests(unittest.TestCase):
    def test_places_breakpoint_in_middle_of_unsupported_base_interval(self) -> None:
        counts = [3, 3, 0, 0, 0, 3, 3]
        self.assertEqual(
            MODULE.supported_breakpoints(
                counts, k=5, max_count=0, min_run=3, min_flank_kmers=2
            ),
            [5],
        )

    def test_ignores_terminal_and_short_unsupported_runs(self) -> None:
        self.assertEqual(
            MODULE.supported_breakpoints(
                [0, 0, 2, 0, 2, 0, 0],
                k=5,
                max_count=0,
                min_run=2,
                min_flank_kmers=1,
            ),
            [],
        )

    def test_preserves_both_sides_when_splitting(self) -> None:
        self.assertEqual(
            MODULE.split_sequence("AAAACCCC", [4], min_fragment_len=4),
            [(0, 4, "AAAA"), (4, 8, "CCCC")],
        )


if __name__ == "__main__":
    unittest.main()
