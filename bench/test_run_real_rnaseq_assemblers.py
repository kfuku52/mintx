from __future__ import annotations

import unittest

from bench import run_real_rnaseq_assemblers as runner


class RunRealRnaSeqAssemblersTests(unittest.TestCase):
    def test_single_path_profile_adds_no_component_flow_flags(self) -> None:
        self.assertEqual(runner.v2_path_profile_flags("single", 1.0, 16_384), [])

    def test_balanced_profile_uses_measured_risk_limits(self) -> None:
        flags = runner.v2_path_profile_flags("balanced", 1.5, 8_192)
        self.assertIn("--v2-balanced", flags)
        self.assertIn("--v2-component-flow", flags)
        self.assertEqual(flag_value(flags, "--v2-component-flow-min-coverage"), "1.5")
        self.assertEqual(flag_value(flags, "--v2-component-flow-max-paths"), "8192")
        self.assertEqual(
            flag_value(flags, "--v2-component-flow-max-non-dominant"), "6"
        )
        self.assertEqual(
            flag_value(flags, "--v2-component-flow-max-unsupported"), "4"
        )

    def test_conservative_profile_uses_stricter_risk_limits(self) -> None:
        flags = runner.v2_path_profile_flags("conservative", 1.0, 16_384)
        self.assertEqual(
            flag_value(flags, "--v2-component-flow-max-non-dominant"), "3"
        )
        self.assertEqual(
            flag_value(flags, "--v2-component-flow-max-unsupported"), "2"
        )

    def test_unknown_profile_is_rejected(self) -> None:
        with self.assertRaises(ValueError):
            runner.v2_path_profile_flags("unknown", 1.0, 16_384)


def flag_value(command: list[str], flag: str) -> str:
    return command[command.index(flag) + 1]


if __name__ == "__main__":
    unittest.main()
