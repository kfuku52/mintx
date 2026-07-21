import importlib.util
import sys
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("probe_terminal_read_polish.py")


def load_module():
    spec = importlib.util.spec_from_file_location("probe_terminal_read_polish", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


class TerminalReadPolishTests(unittest.TestCase):
    def test_confident_internal_anchor_trims_and_corrects_bad_prefix(self) -> None:
        module = load_module()
        true = "CACAAGA" + "ACGT" * 30
        assembly = "TTTTTTT" + "TTTTTTT" + true[7:]
        votes = {}
        for coordinate, base in enumerate(true):
            votes[coordinate + 7] = module.collections.Counter({base: 4})

        result = module.apply_end_votes(
            assembly,
            votes,
            4,
            min_support=2,
            winner_ratio=2.0,
            min_confident_run=25,
        )

        self.assertEqual(result.sequence, true)
        self.assertEqual(result.trimmed, 7)
        self.assertEqual(result.corrected, 7)

    def test_unchanged_supported_end_is_not_rewritten(self) -> None:
        module = load_module()
        sequence = "ACGT" * 30
        votes = {
            coordinate: module.collections.Counter({base: 3})
            for coordinate, base in enumerate(sequence[:50])
        }

        result = module.apply_end_votes(
            sequence,
            votes,
            3,
            min_support=2,
            winner_ratio=2.0,
            min_confident_run=25,
        )

        self.assertEqual(result.sequence, sequence)
        self.assertEqual(result.trimmed, 0)
        self.assertEqual(result.corrected, 0)

    def test_low_complexity_terminal_uses_internal_read_anchor(self) -> None:
        module = load_module()
        endpoint = "TTTTTTTTTCTTTT" + "AGAAACAACAGAAGATGATC" + "ACGT" * 20
        read = "CACAAGA" + endpoint[14:]

        path = module.terminal_path_from_read(
            endpoint,
            read,
            shift=7,
            anchor_k=19,
            seed_hits=8,
            complexity_window=15,
        )

        self.assertIsNotNone(path)
        assert path is not None
        self.assertEqual(path.sequence, "CACAAGA" + endpoint[14:])
        self.assertEqual(path.trimmed, 14)
        self.assertEqual(path.added, 7)

    def test_complex_terminal_is_not_replaced(self) -> None:
        module = load_module()
        endpoint = "ACGTGCACTGATCGA" + "ACGT" * 20
        read = "CACAAGA" + endpoint[14:]

        path = module.terminal_path_from_read(
            endpoint,
            read,
            shift=7,
            anchor_k=19,
            seed_hits=8,
            complexity_window=15,
        )

        self.assertIsNone(path)

    def test_internal_read_start_cannot_delete_a_long_terminal(self) -> None:
        module = load_module()
        endpoint = "T" * 20 + "ACGT" * 30
        read = endpoint[40:]

        path = module.terminal_path_from_read(
            endpoint,
            read,
            shift=40,
            anchor_k=19,
            seed_hits=8,
            complexity_window=15,
            max_net_trim=15,
        )

        self.assertIsNone(path)


if __name__ == "__main__":
    unittest.main()
