#!/usr/bin/env python3
"""Regression tests for report inputs replaced between stat and open."""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if __package__:
    from .mintx_metrics import _metric_rows, read_wide_tsv
    from .summarize_public_operating_points import open_summary
    from .summarize_public_panel import read_utf8
else:
    from mintx_metrics import _metric_rows, read_wide_tsv
    from summarize_public_operating_points import open_summary
    from summarize_public_panel import read_utf8


def summary_rows(path: Path) -> list[dict[str, str]]:
    with open_summary(path) as reader:
        return list(reader)


TEXT = 'name\tvalue\r\nx\t"a\r\nb"\r\n'
ROWS = [{"name": "x", "value": "a\r\nb"}]
METRICS = [(1, ["name", "value"]), (3, ["x", "a\r\nb"])]
READERS = {
    "wide": (read_wide_tsv, (["name", "value"], ROWS)),
    "metrics": (lambda path: list(_metric_rows(path)), METRICS),
    "summary": (summary_rows, ROWS),
    "panel": (lambda path: read_utf8(path, newline="").read(), TEXT),
}


def read_during_swap(name: str, path: Path) -> None:
    swapped = False

    def swap(event, args):
        nonlocal swapped
        if event == "open" and args[0] == str(path) and not swapped:
            swapped = True
            path.with_name("replacement").replace(path)

    sys.addaudithook(swap)
    read, expected = READERS[name]
    unittest.TestCase().assertEqual(read(path), expected)


class ReportInputTest(unittest.TestCase):
    def test_replacement_at_open(self) -> None:
        # Isolate each audit hook and bound even a blocking FIFO open.
        for name in READERS:
            for kind in ("fifo", "fifo-link", "device", "regular", "regular-link"):
                with self.subTest(reader=name, kind=kind), tempfile.TemporaryDirectory() as tmp:
                    path = Path(tmp) / "input.tsv"
                    path.write_bytes(b"old\n")
                    replacement = path.with_name("replacement")
                    target = path.with_name("target")
                    if kind == "fifo":
                        os.mkfifo(replacement)
                    elif kind == "fifo-link":
                        os.mkfifo(target)
                        replacement.symlink_to(target)
                    elif kind == "device":
                        replacement.symlink_to(os.devnull)
                    elif kind == "regular":
                        replacement.write_bytes(TEXT.encode("utf-8-sig"))
                    else:
                        target.write_bytes(TEXT.encode("utf-8-sig"))
                        replacement.symlink_to(target)

                    result = subprocess.run(
                        [sys.executable, "-B", __file__, "--swap", name, path],
                        capture_output=True, text=True, timeout=3,
                    )
                    self.assertFalse(os.path.lexists(replacement))
                    if kind.startswith("regular"):
                        self.assertEqual(result.returncode, 0, result.stderr)
                        self.assertEqual(result.stderr, "")
                    else:
                        self.assertEqual(result.returncode, 1, result.stderr)
                        self.assertEqual(result.stderr, f"{path}: not a regular file\n")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--swap"]:
        read_during_swap(sys.argv[2], Path(sys.argv[3]))
    else:
        unittest.main()
