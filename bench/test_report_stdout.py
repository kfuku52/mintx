"""Exercise report writes and the interpreter's final stdout flush."""

import io
import os
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from itertools import product
from pathlib import Path

if __package__:
    from .mintx_metrics import print_output_path, write_lf_tsv
else:
    from mintx_metrics import print_output_path, write_lf_tsv


class ReportStdoutTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root / "mintx.report.tsv").write_bytes(b"count\t1\n")

        # Close the reader before starting any child, even for a one-line write.
        reader, writer = os.pipe()
        os.close(reader)
        self.addCleanup(os.close, writer)
        readonly = os.open(os.devnull, os.O_RDONLY)
        self.addCleanup(os.close, readonly)
        self.stdout_fds = {"closed pipe": writer, "read-only": readonly}
        self.modes = list(product(self.stdout_fds, (False, True)))
        self.modes.append(("closed stream", False))
        if os.name == "posix":
            self.modes.append(("absent fd", False))

    def commands(self, label):
        (self.root / "cycle.tsv").write_bytes(f"cycle\n{label}\n".encode())
        runs = ("--base-pattern", ".", "--new-pattern", ".", "--variant", ".", "--seed", label)
        return {
            "compare_mintx_runs": (*runs, "--counter-key", "count", "--phase-key", "count"),
            "summarize_mintx_run_deltas": (
                *runs, "--eval-name", "mintx.report.tsv", "--eval-metric", "count", "--report-metric", "count",
            ),
            "render_cycle_comparison": ("cycle.tsv",),
        }

    def cli(self, tool, args, mode=None, unbuffered=False):
        script = Path(__file__).with_name(tool + ".py")
        command = [sys.executable, "-B", script, *args]
        if mode == "absent fd":
            command = ["/bin/sh", "-c", 'exec "$@" 1>&-', "sh", *command]
        elif mode == "closed stream":
            command[2:2] = ["-c", """
import os, runpy, sys
sys.argv.pop(0)
sys.path.insert(0, os.path.dirname(sys.argv[0]))
sys.stdout.close()
runpy.run_path(sys.argv[0], run_name="__main__")
"""]
        return subprocess.run(
            command, cwd=self.root, stdout=self.stdout_fds.get(mode, subprocess.PIPE),
            stderr=subprocess.PIPE, timeout=5,
            env={**os.environ, "PYTHONIOENCODING": "ascii:strict", "PYTHONUNBUFFERED": "1" if unbuffered else ""},
        )

    def control(self, tool, args):
        result = self.cli(tool, args)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stderr, b"")
        return result.stdout

    def assert_stdout_failure(self, result):
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertRegex(result.stderr, rb"\Astdout: [^\r\n]+\n\Z")

    def test_report_stdout(self):
        for size in (1, 65536):
            label = "x" * size
            for tool, args in self.commands(label).items():
                self.assertIn(label.encode(), self.control(tool, args))
                for name, unbuffered in self.modes:
                    with self.subTest(tool=tool, size=size, stdout=name, unbuffered=unbuffered):
                        self.assert_stdout_failure(self.cli(tool, args, name, unbuffered))

    def test_saved_reports_survive_failed_path_announcement(self):
        for tool, args in self.commands("A").items():
            silent = tool == "render_cycle_comparison"
            out = self.root / ("表.tsv" if tool == "compare_mintx_runs" else "report.txt")
            command = (*args, "--out", out.name)
            announcement = f"{out.name}\n".encode("ascii", "backslashreplace")
            self.assertEqual(self.control(tool, command), b"" if silent else announcement)
            expected = out.read_bytes()
            self.assertTrue(expected.endswith(b"\n"))
            for name, unbuffered in self.modes:
                with self.subTest(tool=tool, stdout=name, unbuffered=unbuffered):
                    out.write_bytes(b"old")
                    result = self.cli(tool, command, name, unbuffered)
                    if silent:
                        self.assertEqual(result.returncode, 0, result.stderr)
                        self.assertEqual(result.stderr, b"")
                    else:
                        self.assert_stdout_failure(result)
                    self.assertEqual(out.read_bytes(), expected)

    def test_caller_owns_replacement_stream(self):
        class FailedFlush(io.StringIO):
            def flush(self):
                raise OSError("flush failed")

        stream = FailedFlush()
        write_lf_tsv(stream, ["key"], [])
        with redirect_stdout(stream), self.assertRaisesRegex(SystemExit, "stdout: flush failed"):
            print_output_path(Path("report.tsv"))
        self.assertEqual(stream.getvalue(), "key\nreport.tsv\n")

    def test_streaming_and_unrelated_errors(self):
        stream = io.StringIO()

        def rows():
            self.assertEqual(stream.getvalue(), "key\n")
            yield {"key": "value"}
            self.assertEqual(stream.getvalue(), "key\nvalue\n")
            raise OSError("input failed")

        with redirect_stdout(stream), self.assertRaisesRegex(OSError, "input failed"):
            write_lf_tsv(stream, ["key"], rows())
        stream.close()
        with self.assertRaises(ValueError):
            write_lf_tsv(stream, ["key"], [])
        with open(os.devnull, "r") as other, self.assertRaises(io.UnsupportedOperation):
            write_lf_tsv(other, ["key"], [])


if __name__ == "__main__":
    unittest.main()
