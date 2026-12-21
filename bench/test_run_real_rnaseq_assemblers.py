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

    def test_mintx_and_external_tools_receive_only_their_own_arguments(self) -> None:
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
                self.assertNotIn("--engine", command)
                if command[0] == str(root / "mintx"):
                    self.assertEqual(command[1], "assemble")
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

    def test_retired_profiles_are_rejected_before_creating_work(self) -> None:
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp) / "output"
            args = ["runner", "--left", __file__, "--right", __file__,
                    "--mintx-bin", __file__, "--root", str(root)]
            for tool in ("mintx-standard", "mintx-compact", "mintx-v2"):
                with self.subTest(tool=tool), patch.object(sys, "argv", [*args, "--tools", tool]):
                    with self.assertRaisesRegex(SystemExit, "unknown tools"):
                        runner.main()
            for flag in ("--v2-threads", "--v2-path-profile", "--mintx-v2-label", "--mintx-standard-label"):
                with self.subTest(flag=flag), patch.object(sys, "argv", [*args, flag, "4"]), patch.object(sys, "stderr"):
                    with self.assertRaises(SystemExit) as error:
                        runner.main()
                    self.assertEqual(error.exception.code, 2)
            self.assertFalse(root.exists())


def flag_value(command: list[str], flag: str) -> str:
    return command[command.index(flag) + 1]


if __name__ == "__main__":
    unittest.main()
