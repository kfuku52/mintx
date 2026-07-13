import importlib.util
import sys
import unittest
from pathlib import Path


MODULE_PATH = Path(__file__).with_name("probe_proper_mate_position_support.py")
SPEC = importlib.util.spec_from_file_location("position_probe", MODULE_PATH)
assert SPEC and SPEC.loader
PROBE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = PROBE
SPEC.loader.exec_module(PROBE)


class ProperMatePositionSupportTests(unittest.TestCase):
    def test_proper_placements_require_order_and_span(self):
        left = [PROBE.Mapping(0, 10), PROBE.Mapping(1, 20)]
        right = [PROBE.Mapping(0, 210), PROBE.Mapping(0, 500), PROBE.Mapping(1, 10)]
        self.assertEqual(
            PROBE.proper_placements(left, right, 100, 180, 340),
            [(0, 10, 310)],
        )

    def test_quantile_and_zero_run_are_deterministic(self):
        self.assertEqual(PROBE.quantile([1, 2, 3, 4, 5], 0.5), 3)
        self.assertEqual(PROBE.max_zero_run([0, 0, 1, 0, 0, 0, 2]), 3)

    def test_best_single_class_cover_uses_weighted_classes(self):
        records = [("a", b"A"), ("b", b"A"), ("c", b"A")]
        classes = {(0, 1), (0, 2)}
        name, fraction = PROBE.best_single_class_cover(
            0,
            classes,
            {(0, 1): 8, (0, 2): 2},
            records,
            {"b", "c"},
        )
        self.assertEqual(name, "b")
        self.assertEqual(fraction, 0.8)


if __name__ == "__main__":
    unittest.main()
