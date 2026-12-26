#!/usr/bin/env python3
"""Exercise the single-report CLIs while their input readers change --out."""

from __future__ import annotations

import io
import os
import sys
import tempfile
import unittest
from collections.abc import Iterator
from contextlib import redirect_stderr, redirect_stdout
from importlib import import_module
from pathlib import Path
from types import ModuleType
from unittest.mock import patch


SUMMARY = (
    b"tool\ttool_label\tcompare_variant\tstatus\treport_count\n"
    b"demo\tbase\tdefault\tok\t0\n"
    b"demo\tnext\tcandidate\tok\t1\n"
)


def commands(summary: Path, metadata: Path) -> Iterator[tuple[str, list[str]]]:
    common = ["--summary", str(summary)]
    yield "public_operating_points", [*common, "--baseline-label", "base"]
    yield "public_panel", ["--aggregate", "data", str(metadata), str(summary)]
    yield "tool_leaderboard", common
    yield "compare_variants", common
    yield "compare_variant_delta_groups", [
        *common,
        "--baseline-variant", "default",
        "--candidate-variant", "candidate",
        "--pair-key", "tool",
        "--require-report-sum", "count>=1",
    ]
    yield "mintx_report_sum_groups", [*common, "--metric", "count"]


class ReportPreflightTest(unittest.TestCase):
    def test_destination_during_input_read(self) -> None:
        prefix = f"{__package__}." if __package__ else ""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary, metadata = root / "input.tsv", root / "metadata.json"
            for name, args in commands(summary, metadata):
                cli = import_module(f"{prefix}summarize_{name}")
                for change in ("edit", "delete", "create", "symlink", "hardlink"):
                    with self.subTest(cli=name, change=change):
                        summary.write_bytes(SUMMARY)
                        metadata.write_bytes(b"{}")
                        out = root / f"{name}-{change}.tsv"
                        self.check_change(cli, args, change, summary, out)
                        self.assertEqual(summary.read_bytes(), SUMMARY)
                        self.assertEqual(metadata.read_bytes(), b"{}")

    def check_change(
        self, cli: ModuleType, args: list[str], change: str, summary: Path, out: Path
    ) -> None:
        if change != "create":
            out.write_bytes(b"old")
        reader = "read_metadata" if hasattr(cli, "read_metadata") else "read_inputs"
        read = getattr(cli, reader)

        def read_with_change(*args, **kwargs):
            if change in ("edit", "create"):
                out.write_bytes(b"concurrent update")
            else:
                out.unlink()
                if change == "symlink":
                    out.symlink_to(summary)
                elif change == "hardlink":
                    os.link(summary, out)
            return read(*args, **kwargs)

        stdout, stderr = io.StringIO(), io.StringIO()
        argv = [cli.__name__, *args, "--out", str(out)]
        with patch.object(sys, "argv", argv), patch.object(cli, reader, read_with_change):
            with redirect_stdout(stdout), redirect_stderr(stderr), self.assertRaises(SystemExit) as error:
                cli.main()
        self.assertIn(f"--out {out}: destination changed", str(error.exception))
        self.assertEqual(stdout.getvalue(), "")
        self.assertEqual(stderr.getvalue(), "")
        if change == "delete":
            self.assertFalse(os.path.lexists(out))
        elif change in ("symlink", "hardlink"):
            self.assertTrue(out.samefile(summary))
            self.assertEqual(out.is_symlink(), change == "symlink")
        else:
            self.assertEqual(out.read_bytes(), b"concurrent update")


if __name__ == "__main__":
    unittest.main()
