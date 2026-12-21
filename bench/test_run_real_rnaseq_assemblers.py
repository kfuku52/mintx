from __future__ import annotations

import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bench import run_real_rnaseq_assemblers as runner


class RunRealRnaSeqAssemblersTests(unittest.TestCase):
    def test_linux_timing_and_timeout_without_external_time(self) -> None:
        with tempfile.TemporaryDirectory() as temp, patch.object(sys, "platform", "linux"):
            d = Path(temp)
            for script, timeout, code in [
                ("print(1)", None, 0),
                ("raise SystemExit(3)", 10, 3),
                ("import time; time.sleep(30)", 0.05, None),
            ]:
                result = runner.run_timed(
                    command=[sys.executable, "-c", script], cwd=d, log_path=d/"run.log",
                    monitored_dir=d, env=os.environ.copy(), timeout_seconds=timeout,
                )
                self.assertEqual(result["timed_out"], code is None)
                if code is not None:
                    self.assertEqual(result["returncode"], code)
                    self.assertGreater(result["peak_rss_bytes"], 0)
                    self.assertGreaterEqual(result["cpu_seconds"], 0)
                else:
                    self.assertNotEqual(result["returncode"], 0)

    def test_v3_is_isolated_from_v2_and_selects_external_tool_directory(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp).resolve()
            args = [
                "run_real_rnaseq_assemblers.py",
                "--left", str(root / "r1.fq"),
                "--right", str(root / "r2.fq"),
                "--mintx-bin", str(root / "mintx"),
                "--root", str(root),
                "--tools", "mintx-v3,rnaspades",
                "--organism", "prokaryote", "--high-depth", "on",
                "--fragment-storage", "auto", "--scratch-dir", str(root),
                "--threads", "3",
                "--tool-bin-dir", str(root / "native"),
                "--min-free-gb", "0",
            ]
            for name in ("r1.fq", "r2.fq", "mintx"):
                (root / name).touch()
            (root / "native").mkdir()
            (root / "native" / "rnaspades.py").touch()
            calls = []

            def execute(*, command, env, **kwargs):
                self.assertEqual(env["PATH"].split(os.pathsep)[0], str(root / "native"))
                calls.append(command)
                dest = Path(flag_value(command, "-o"))
                if "--engine" in command:
                    self.assertEqual(flag_value(command, "--engine"), "v3")
                    self.assertEqual(flag_value(command, "--organism"), "prokaryote")
                    self.assertEqual(flag_value(command, "--high-depth"), "on")
                    self.assertEqual(flag_value(command, "--fragment-storage"), "auto")
                    self.assertEqual(flag_value(command, "--scratch-dir"), str(root))
                    self.assertEqual(flag_value(command, "--threads"), "3")
                    self.assertEqual(flag_value(command, "-1"), str(root / "r1.fq"))
                    self.assertEqual(flag_value(command, "-2"), str(root / "r2.fq"))
                    self.assertFalse(any(arg.startswith("--v2-") for arg in command))
                    for flag in ("--report", "--component-confidence"):
                        self.assertEqual(Path(flag_value(command, flag)).parent, dest.parent)
                else:
                    self.assertNotIn("--organism", command)
                    self.assertNotIn("--high-depth", command)
                    self.assertNotIn("--fragment-storage", command)
                    self.assertNotIn("--scratch-dir", command)
                    self.assertEqual(command[0], str(root / "native" / "rnaspades.py"))
                    dest.mkdir()
                    dest = dest / "transcripts.fasta"
                dest.write_text(">assembled\nACGT\n")
                return dict(returncode=0, timed_out=False, seconds=1, peak_rss_bytes=10, peak_work_bytes=5)

            with (
                patch.object(sys, "argv", args),
                patch.object(runner, "probe_version", return_value="test"),
                patch.object(runner, "run_timed", side_effect=execute),
            ):
                self.assertEqual(runner.main(), 0)
                self.assertEqual(runner.main(), 0)
                for path, error in [
                    (root / "mintx", "tool_sha256"),
                    (root / "native" / "rnaspades.py", "tool_sha256"),
                    (root / "r1.fq", "left_sha256"),
                    (root / "r2.fq", "right_sha256"),
                    (root / "assemblies" / "mintx-v3.fa", "cached assembly changed"),
                ]:
                    old = path.read_bytes()
                    path.write_bytes(b"changed")
                    with self.assertRaisesRegex(SystemExit, error):
                        runner.main()
                    path.write_bytes(old)
                args[args.index("--high-depth") + 1] = "off"
                with self.assertRaisesRegex(SystemExit, "command changed"):
                    runner.main()
            self.assertEqual(len(calls), 2)
            for name in ("mintx-v3", "rnaspades"):
                self.assertEqual((root / "assemblies" / f"{name}.fa").read_text(), ">assembled\nACGT\n")

    def test_group_memory_counts_only_the_requested_process_group(self) -> None:
        with patch.object(runner.subprocess, "check_output", return_value=" 3 400\n3 100\n4 600\n"):
            self.assertEqual(runner.process_group_rss(3), 500 * 1024)
            self.assertEqual(runner.process_group_rss(6), 0)

    def test_fragment_writes_are_independent_of_work_directory_size(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            report = Path(temp) / "report.tsv"
            self.assertEqual(runner.fragment_metrics(report), {})
            report.write_text("threads\t4\nfragment_scratch_bytes\t43210\nfragment_storage\tdisk\n")
            self.assertEqual(runner.fragment_metrics(report), {
                "fragment_scratch_bytes": "43210", "fragment_storage": "disk",
            })

    def test_native_version_and_assembly_share_an_isolated_workdir(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp).resolve()
            for name in ("r1", "r2", "mintx"):
                (root / name).touch()
            tool = root / "TransLiG"
            tool.write_text("""#!/bin/sh
set -eu
test "${PWD##*/}" = translig
if [ "$1" = -v ]; then touch version_checked; exit 0; fi
test -f version_checked
while [ "$1" != "-o" ]; do shift; done
mkdir "$2"
echo '>ok' > "$2/TransLiG.fa"
echo AC >> "$2/TransLiG.fa"
""")
            tool.chmod(0o700)
            args = ["runner", "--root", str(root), "--mintx-bin", str(root / "mintx"),
                    "--tools", "translig", "--translig-bin", str(tool), "--tool-bin-dir", str(root),
                    "--min-free-gb", "0",
                    "--left", str(root / "r1"), "--right", str(root / "r2")]
            with patch.object(sys, "argv", args):
                self.assertEqual(runner.main(), 0)
            self.assertEqual((root / "assemblies/translig.fa").read_text(), ">ok\nAC\n")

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
