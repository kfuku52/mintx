"""Exercise file argument parsing in the summary CLIs with synthetic inputs."""

import csv
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


BENCH = Path(__file__).resolve().parent
BASE = "./inputs//測定=1.tsv"
NEW = "./inputs//測定=2.tsv"
META = "./inputs//情報=1.json"
GROUPS = "./inputs//groups=1.tsv"
CASES = {
    "public_operating_points": ["--summary", BASE, "--baseline-label", "tool/", "--include-baseline"],
    "tool_leaderboard": ["--summary", BASE],
    "compare_variants": ["--summary", BASE],
    "mintx_report_sum_groups": ["--summary", BASE, "--metric", "count"],
    "compare_variant_delta_groups": [
        "--summary", BASE, "--summary", NEW,
        "--baseline-variant", "default", "--candidate-variant", "alt/",
        "--pair-key", "tool", "--require-report-sum", "count>=1",
    ],
    "mintx_run_deltas": [
        "--base-summary", BASE, "--new-summary", NEW,
        "--summary-filter-groups", GROUPS, "--summary-label", "pair/",
    ],
    "cycle_performance": ["--snapshot", f"cycle/={BASE}", "--markdown-out", "report.md"],
    "public_panel": [
        "--aggregate", "set/", META, BASE,
        "--single", "one/", META, BASE, "tool/",
        "--tool-variant", BASE, "tool/", "variant/",
    ],
}


def invalid_inputs():
    for name, args in CASES.items():
        for index, arg in enumerate(args):
            path = arg.removeprefix("cycle/=")
            if path not in (BASE, NEW, META, GROUPS):
                continue
            for suffix in ("/", "/."):
                bad = args.copy()
                bad[index] += suffix
                yield name, bad, path + suffix


class ReportInputPaths(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root / "inputs").mkdir()
        header = "tool\tstatus\tcompare_variant\treport_count\tseconds\n"
        for path, variant in [(BASE, "default"), (NEW, "alt/")]:
            (self.root / path).write_text(header + f"tool/\tok\t{variant}\t2\t4\n", encoding="utf-8")
        (self.root / META).write_text("{}", encoding="utf-8")
        (self.root / GROUPS).write_text("group\trecommended\nall\ttrue\n", encoding="utf-8")

    def cli(self, name, args):
        return subprocess.run(
            [sys.executable, "-B", BENCH / f"summarize_{name}.py", *args, "--out", "report.tsv"],
            cwd=self.root, capture_output=True, encoding="utf-8",
        )

    def encoded_cli(self, script, args, encoding):
        return subprocess.run(
            [sys.executable, "-B", BENCH / f"{script}.py", *args],
            cwd=self.root, capture_output=True, env={**os.environ, "PYTHONIOENCODING": encoding},
        )

    def test_summary_output_paths(self):
        for name, args in CASES.items():
            with self.subTest(name=name):
                reference = self.cli(name, args)
                self.assertEqual(reference.returncode, 0, reference.stderr)
                outputs = {"report.tsv": "./測定.é"}
                if name == "cycle_performance":
                    outputs["report.md"] = "./測定.é.md"
                args = [outputs.get(arg, arg) for arg in [*args, "--out", "report.tsv"]]
                for path in outputs.values():
                    (self.root / path).unlink(missing_ok=True)
                result = self.encoded_cli(f"summarize_{name}", args, "ascii:strict")
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stderr, b"")
                expected = "".join(f"{Path(path)}\n" for path in outputs.values())
                self.assertEqual(result.stdout, expected.encode("ascii", "backslashreplace"))
                for original, path in outputs.items():
                    self.assertEqual((self.root / path).read_bytes(), (self.root / original).read_bytes())

    def test_compare_output_path_and_mismatch(self):
        for run, count in [("base", 1), ("new", 2)]:
            directory = self.root / run / "bucket"
            directory.mkdir(parents=True)
            (directory / "mintx.report.tsv").write_text(f"count\t{count}\n", encoding="utf-8")
        args = [
            "--base-pattern", "base", "--new-pattern", "new", "--seed", "1",
            "--counter-key", "count", "--phase-key", "count", "--fail-on-mismatch",
        ]
        streamed = self.encoded_cli("compare_mintx_runs", args, "ascii:strict")
        self.assertEqual(streamed.returncode, 1, streamed.stderr)
        self.assertIn(b"counter_mismatch\t", streamed.stdout)
        output = self.root / "測定.é"
        for encoding, expected in [
            ("utf-8:strict", "測定.é\n".encode()),
            ("ascii:strict", b"\\u6e2c\\u5b9a.\\xe9\n"),
            ("latin-1:strict", b"\\u6e2c\\u5b9a.\xe9\n"),
            ("ascii:replace", b"??.?\n"),
        ]:
            with self.subTest(encoding=encoding):
                output.unlink(missing_ok=True)
                result = self.encoded_cli("compare_mintx_runs", [*args, "--out", "./測定.é"], encoding)
                self.assertEqual(result.returncode, 1)
                self.assertEqual(result.stderr, b"")
                self.assertEqual(result.stdout, expected)
                self.assertEqual(output.read_bytes(), streamed.stdout.replace(b"\n", b"\r\n"))

    def test_invalid_input_leaves_outputs_untouched(self):
        outputs = [self.root / "report.tsv", self.root / "report.md"]
        for name, args, path in invalid_inputs():
            for existing in (True, False):
                with self.subTest(name=name, args=args, existing=existing):
                    for output in outputs:
                        if existing:
                            output.write_bytes(b"original")
                        else:
                            output.unlink(missing_ok=True)
                    result = self.cli(name, args)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn(path, result.stderr)
                    self.assertNotIn("Traceback", result.stderr)
                    for output in outputs:
                        if existing:
                            self.assertEqual(output.read_bytes(), b"original")
                        else:
                            self.assertFalse(output.exists())

    def test_valid_inputs(self):
        (self.root / "link.tsv").symlink_to(BASE)
        os.link(self.root / BASE, self.root / "hard.tsv")
        output = self.root / "report.tsv"
        for name, args in CASES.items():
            with self.subTest(name=name):
                output.unlink(missing_ok=True)
                keep_spelling = name in ("compare_variants", "mintx_report_sum_groups")
                if keep_spelling:
                    args = [*args, "--summary", "link.tsv", "--summary", "hard.tsv"]
                result = self.cli(name, args)
                self.assertEqual(result.returncode, 0, result.stderr)
                with output.open(encoding="utf-8", newline="") as report:
                    rows = list(csv.DictReader(report, delimiter="\t"))
                self.assertTrue(rows)
                if keep_spelling:
                    self.assertEqual(rows[0]["source_paths"], BASE)
                if name == "public_panel":
                    self.assertEqual([row["tool_variant"] for row in rows], ["variant/", "variant/"])
                if name == "cycle_performance":
                    self.assertEqual(rows[0]["current_label"], "cycle/")
                    self.assertTrue((self.root / "report.md").read_bytes())
