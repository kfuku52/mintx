from __future__ import annotations

import unittest
from pathlib import Path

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

    def test_spectral_correction_opt_out_is_forwarded_to_v2(self) -> None:
        self.assertEqual(
            runner.v2_spectral_correction_flag(False),
            "--v2-no-spectral-correction",
        )
        self.assertEqual(
            runner.v2_spectral_correction_flag(True),
            "--v2-spectral-correction",
        )

    def test_local_refinement_modes_are_forwarded_with_isolated_artifacts(self) -> None:
        output = Path("/benchmark/mintx-v2-local")
        self.assertEqual(runner.v2_local_refinement_flags("off", output), [])
        audit = runner.v2_local_refinement_flags("audit", output)
        self.assertEqual(flag_value(audit, "--v2-read-store"), str(output / "read-store"))
        self.assertEqual(
            flag_value(audit, "--v2-active-regions"),
            str(output / "active-regions.tsv"),
        )
        self.assertNotIn("--v2-apply-active-regions", audit)
        apply = runner.v2_local_refinement_flags("apply", output)
        self.assertIn("--v2-apply-active-regions", apply)
        graph_audit = runner.v2_local_refinement_flags("graph-audit", output)
        self.assertEqual(flag_value(graph_audit, "--v2-local-repair"), str(output / "local-repair.tsv"))
        self.assertEqual(flag_value(graph_audit, "--v2-weak-tip-regions"), str(output / "weak-tip-regions.tsv"))
        self.assertNotIn("--v2-apply-local-repair", graph_audit)
        self.assertNotIn("--v2-active-regions", graph_audit)
        self.assertIn("--v2-apply-local-repair", runner.v2_local_refinement_flags("graph-apply", output))

    def test_unknown_local_refinement_mode_is_rejected(self) -> None:
        with self.assertRaises(ValueError):
            runner.v2_local_refinement_flags("unsafe", Path("/benchmark"))


def flag_value(command: list[str], flag: str) -> str:
    return command[command.index(flag) + 1]


if __name__ == "__main__":
    unittest.main()
