#!/usr/bin/env python3
"""Tests for rerun_mintx_matrix.py."""

from __future__ import annotations

import csv
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("rerun_mintx_matrix.py")


class RerunMinTxMatrixTest(unittest.TestCase):
    def test_reruns_rewritten_matrix_command_and_writes_summary(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_matrix(root / "base-31" / "matrix.tsv", command_for(root / "base-31"))
            out = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "31",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            report = root / "new-31" / "bucket" / "mintx.report.tsv"
            self.assertEqual(report.read_text(), "metric\tvalue\nphase_total_ms\t7\n")
            log = root / "new-31" / "bucket" / "rerun.log"
            self.assertIn("wrote", log.read_text())
            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "ok")
            self.assertEqual(rows[0]["returncode"], "0")
            self.assertIn(str(root / "new-31"), rows[0]["command"])
            self.assertNotIn(str(root / "base-31" / "bucket" / "mintx.report.tsv"), rows[0]["command"])

    def test_dry_run_does_not_execute_command(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_matrix(root / "base-37" / "matrix.tsv", command_for(root / "base-37"))
            out = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seeds",
                    "37",
                    "--dry-run",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            self.assertFalse((root / "new-37" / "bucket" / "mintx.report.tsv").exists())
            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "dry_run")
            self.assertIn(str(root / "new-37"), rows[0]["command"])

    def test_skip_existing_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_matrix(root / "base-43" / "matrix.tsv", command_for(root / "base-43"))
            existing = root / "new-43" / "bucket" / "mintx.report.tsv"
            existing.parent.mkdir(parents=True)
            existing.write_text("already\n")
            out = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "43",
                    "--skip-existing-report",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            self.assertEqual(existing.read_text(), "already\n")
            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "skipped")

    def test_set_arg_replaces_existing_value_and_appends_missing_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            old_flag = "--component-boundary-join-rescue-min-bridge-support-sum"
            new_flag = "--component-boundary-join-rescue-min-local-fit-abundance-fraction"
            write_matrix(
                root / "base-47" / "matrix.tsv",
                command_for(root / "base-47", [old_flag, "0"]),
            )
            out = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "47",
                    "--dry-run",
                    f"--set-arg={old_flag}=1000",
                    f"--set-arg={new_flag}=0.1",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            command = read_tsv(out)[0]["command"]
            args = shlex.split(command)
            old_indices = [idx for idx, arg in enumerate(args) if arg == old_flag]
            self.assertEqual(old_indices, [args.index(old_flag)])
            self.assertEqual(args[old_indices[0] + 1], "1000")
            self.assertEqual(args[args.index(new_flag) + 1], "0.1")

    def test_append_arg_adds_valueless_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            flag = "--component-boundary-join-rescue-allow-graph-fill-free"
            write_matrix(root / "base-59" / "matrix.tsv", command_for(root / "base-59"))
            out = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "59",
                    "--dry-run",
                    f"--append-arg={flag}",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            args = shlex.split(read_tsv(out)[0]["command"])
            self.assertEqual(args.count(flag), 1)
            self.assertEqual(args[-1], flag)


def command_for(run_root: Path, extra_args: list[str] | None = None) -> str:
    report = run_root / "bucket" / "mintx.report.tsv"
    code = (
        "from pathlib import Path; import sys; "
        "p=Path(sys.argv[-1]); p.parent.mkdir(parents=True, exist_ok=True); "
        "p.write_text('metric\\tvalue\\nphase_total_ms\\t7\\n'); print('wrote', p)"
    )
    return shlex.join([sys.executable, "-c", code, *(extra_args or []), str(report)])


def write_matrix(path: Path, command: str) -> None:
    path.parent.mkdir(parents=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=["variant", "command"])
        writer.writeheader()
        writer.writerow({"variant": "bucket", "command": command})


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
