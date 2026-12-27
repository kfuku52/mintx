#!/usr/bin/env python3
"""Tests for compare_mintx_runs.py."""

from __future__ import annotations

import csv
import errno
import hashlib
import os
import subprocess
import sys
import tempfile
import unittest
from collections.abc import Callable
from pathlib import Path
from unittest import mock

if __package__:
    from . import compare_mintx_runs as compare
    from .mintx_metrics import write_report_tsv
else:
    import compare_mintx_runs as compare
    from mintx_metrics import write_report_tsv


SCRIPT = Path(__file__).with_name("compare_mintx_runs.py")


class CompareMinTxRunsTest(unittest.TestCase):
    def invoke_cli(self, root: Path, *args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [
                sys.executable,
                str(SCRIPT),
                "--base-pattern",
                str(root / "base-{seed}"),
                "--new-pattern",
                str(root / "new-{seed}"),
                *args,
            ],
            cwd=root,
            capture_output=True,
            text=True,
            timeout=10,
        )

    def run_cli(self, root: Path, *args: str, expected_exit: int = 0) -> list[dict[str, str]]:
        result = self.invoke_cli(root, *args)
        self.assertEqual(result.returncode, expected_exit, result.stderr)
        return list(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))

    def assert_output_conflict(self, root: Path, source: Path, out: Path, *args: str) -> None:
        original = source.read_bytes()
        result = self.invoke_cli(root, *args, "--out", str(out))
        self.assertEqual(source.read_bytes(), original)
        self.assertTrue((root / out).samefile(source))
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, "")
        self.assertIn(f"--out {out}", result.stderr)
        self.assertIn(str(source), result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    def test_empty_patterns_preserve_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "comparison.tsv"
            for args in (
                ("--base-pattern", ""), ("--new-pattern=",),
                ("--base-pattern=", "--base-pattern", "base"),
                ("--new-pattern", "{seed:.0}"),
            ):
                with self.subTest(args=args):
                    out.write_bytes(b"keep")
                    result = self.invoke_cli(root, "--seed", "31", *args, "--out", str(out))
                    self.assertNotEqual(result.returncode, 0)
                    self.assertEqual(result.stdout, "")
                    self.assertEqual(out.read_bytes(), b"keep")
                    self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)
                    self.assertIn("pattern", result.stderr)
                    self.assertIn("empty", result.stderr)

    def test_patterns_preserve_dot_and_whitespace(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_report(root, "ms\t4\n")
            write_report(root / " ", "ms\t6\n")
            _, total = self.run_cli(
                root, "--seed", "31", "--phase-key", "ms", "--base-pattern", ".", "--new-pattern", " ",
            )
            self.assertEqual((total["base"], total["new"]), ("4", "6"))

    def test_invalid_patterns_preserve_output(self) -> None:
        for option, pattern in (
            ("--base-pattern", "broken-{seed"),
            ("--new-pattern", "run-{}"),
            ("--base-pattern", "base-{seed:03d}"),
            ("--new-pattern", "new-{seed.missing}"),
            ("--base-pattern", "base-{seed[name]}"),
        ):
            with self.subTest(option=option, pattern=pattern), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                out = root / "comparison.tsv"
                out.write_bytes(b"previous comparison\n")
                result = self.invoke_cli(root, "--seed", "31", option, pattern, "--out", str(out))
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertEqual(out.read_bytes(), b"previous comparison\n")
                self.assertNotIn("Traceback", result.stderr)
                self.assertIn("invalid pattern", result.stderr)
                self.assertIn(pattern, result.stderr)
                self.assertIn("{seed}", result.stderr)

    def test_unknown_pattern_key(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            result = self.invoke_cli(Path(tmp), "--seed", "31", "--new-pattern", "new-{other}")
            self.assertNotEqual(result.returncode, 0)
            self.assertEqual(result.stdout, "")
            self.assertEqual(result.stderr, "unknown format key in pattern: 'other'\n")

    def test_patterns_support_string_formatting_and_escaped_braces(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_report(root / "base-{031}", "phase_total_ms\t4\n")
            write_report(root / "new-31", "phase_total_ms\t6\n")
            _, total = self.run_cli(
                root, "--seed", "31", "--phase-key", "phase_total_ms",
                "--base-pattern", "base-{{{seed:0>3}}}", "--new-pattern", "new-{seed!s}",
            )
            self.assertEqual((total["base"], total["new"]), ("4", "6"))

    def test_out_rejects_reports_and_principal_files_on_either_side(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for seed in ("31", "37"):
                for side in ("base", "new"):
                    write_run(root / f"{side}-{seed}" / "bucket", "same\n", "10", "3", "7", "11")

            args = ("--seeds", "31", "--seed", "37")
            for side in ("base", "new"):
                for name in ("mintx.report.tsv", "mintx.fa"):
                    with self.subTest(side=side, name=name):
                        source = root / f"{side}-37" / "bucket" / name
                        out = source if side == "base" else Path("new-37") / ".." / source.relative_to(root)
                        self.assert_output_conflict(root, source, out, *args)

    def test_out_does_not_create_a_missing_selected_input(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            run = root / "new-31"
            principal = run / "bucket" / "mintx.paths.fa"
            report = run / "bucket" / "mintx.report.tsv"
            for source, out in (
                (principal, principal), (principal, principal / "copy"),
                (report, report / ".." / "copy"), (report, run),
            ):
                with self.subTest(out=out):
                    result = self.invoke_cli(root, "--seed", "31", "-o", str(out))
                    self.assertNotEqual(result.returncode, 0)
                    self.assertEqual(result.stdout, "")
                    self.assertIn(f"--out {out}", result.stderr)
                    self.assertIn(f"input file {source}", result.stderr)
                    self.assertNotIn("Traceback", result.stderr)
                    self.assertFalse(run.exists())

    def test_out_rejects_links_to_custom_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            run = root / "base-31"
            write_run(run, "same\n", "10", "3", "7", "11")
            report = (run / "mintx.report.tsv").rename(run / "metrics.tsv")
            fasta = (run / "mintx.fa").rename(run / "selected.fa")
            args = (
                "--seed", "31",
                "--variant", ".",
                "--report-name", report.name,
                "--principal-file", fasta.name,
            )
            with self.subTest(link="symlink"):
                alias = root / "report-link.tsv"
                alias.symlink_to(report)
                self.assert_output_conflict(root, report, alias, *args)
            with self.subTest(link="hardlink"):
                alias = root / "fasta-link.tsv"
                os.link(fasta, alias)
                self.assert_output_conflict(root, fasta, alias, *args)

    def test_out_replaces_unrelated_neighbor_and_preserves_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side in ("base", "new"):
                write_run(root / f"{side}-31" / "bucket", "same\n", "10", "3", "7", "11")
            inputs = {path: path.read_bytes() for path in root.glob("*/bucket/*")}
            out = root / "new-31" / "bucket" / "comparison.tsv"
            out.write_text("previous comparison\n")
            args = ("--seed", "31", "--phase-key", "phase_total_ms")
            expected = self.run_cli(root, *args)
            result = self.invoke_cli(root, *args, "--out", str(out))
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout, f"{out}\n")
            self.assertEqual(read_tsv(out), expected)
            for path, original in inputs.items():
                self.assertEqual(path.read_bytes(), original)

    def test_unencodable_seed_preserves_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side in ("base", "new"):
                (root / side).mkdir()
                (root / side / "mintx.report.tsv").write_bytes(b"metric\tvalue\ncount\t3\nms\t4\n")
            out = root / "report.tsv"
            for previous in (None, b"previous comparison\n"):
                with self.subTest(previous=previous):
                    if previous is not None:
                        out.write_bytes(previous)
                    result = self.invoke_cli(
                        root, "--base-pattern", "base", "--new-pattern", "new", "--variant", ".",
                        "--seed", os.fsdecode(b"bad-\xff"), "--principal-file", "x",
                        "--counter-key", "count", "--phase-key", "ms", "--out", out.name,
                    )
                    self.assertNotEqual(result.returncode, 0)
                    self.assertEqual(result.stdout, "")
                    self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)
                    self.assertIn(f"--out {out.name}", result.stderr)
                    self.assertIn("utf-8", result.stderr)
                    if previous is None:
                        self.assertFalse(out.exists())
                    else:
                        self.assertEqual(out.read_bytes(), previous)

    def test_headerless_first_row_engine_mismatch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side, engine in (("base", "v3"), ("new", "long-consensus")):
                write_report(root / f"{side}-31", f"engine\t{engine}\nphase_total_ms\t4\n")

            counter, seed, total = self.run_cli(
                root, "--seed", "31", "--counter-key", "engine", "--phase-key", "phase_total_ms",
                "--fail-on-mismatch", expected_exit=1,
            )
            self.assertEqual((counter["row_type"], counter["item"]), ("counter_mismatch", "engine"))
            self.assertEqual(counter["status"], "different")
            self.assertEqual((counter["base"], counter["new"]), ("v3", "long-consensus"))
            self.assertEqual(seed["status"], "mismatch")
            self.assertEqual((total["status"], total["base"], total["new"]), ("ok", "4", "4"))

    def test_single_row_timing_and_report_headers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_report(root / "base-31", "phase_total_ms\t4")
            for report in (
                "phase_total_ms\t6",
                "\ufeffphase_total_ms\t6",
                "\ufeffvalue\tmetric\n6\tphase_total_ms\n",
                "metric\tvalue\nphase_total_ms\t6\n",
                "key\tvalue\nphase_total_ms\t6\n",
                "value\tkey\n6\tphase_total_ms\n",
                "value\tmetric\n6\tphase_total_ms\n",
                "unit\tvalue\tmetric\nms\t6\tphase_total_ms\n",
                "unit\tunit\tvalue\tmetric\nms\ts\t6\tphase_total_ms\n",
                "other\tvalue\tmetric\nphase_total_ms\t7\t\nms\t6\tphase_total_ms\n",
                "label\tamount\tunit\nphase_total_ms\t6\tms\n",
                "label\tamount\tunit\tunit\nphase_total_ms\t6\tms\ts\n",
                "label\tunit\tunit\tvalue\nphase_total_ms\tms\ts\t6\n",
                "label\tamount\tmetric\tvalue\nphase_total_ms\t6\t\t\n",
            ):
                with self.subTest(report=report):
                    write_report(root / "new-31", report)
                    _, total = self.run_cli(
                        root, "--seed", "31", "--phase-key", "phase_total_ms",
                        "--counter-key", "metric", "--counter-key", "key", "--counter-key", "value",
                        "--fail-on-mismatch",
                    )
                    self.assertEqual((total["status"], total["base"], total["new"]), ("ok", "4", "6"))

    def test_incomplete_named_pairs_cannot_match_a_counter(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_report(root / "base-31", "count\t7\n")
            for report in (
                "metric\tvalue\ncount\n",
                "metric\tother\tvalue\ncount\t7\t\n",
                "other\tvalue\tmetric\ncount\t7\t\n",
                "key\tother\tvalue\ncount\t7\n",
                "other\tvalue\tkey\ncount\t7\n",
            ):
                with self.subTest(report=report):
                    write_report(root / "new-31", report)
                    counter, seed, total = self.run_cli(
                        root, "--seed", "31", "--counter-key", "count", "--phase-key", "count",
                        "--fail-on-mismatch", expected_exit=1,
                    )
                    self.assertEqual((counter["row_type"], counter["item"]), ("counter_mismatch", "count"))
                    self.assertEqual((counter["status"], counter["base"], counter["new"]), ("missing", "7", ""))
                    self.assertEqual(seed["status"], "mismatch")
                    self.assertEqual((total["status"], total["new"]), ("missing", ""))

    def test_single_counter_against_missing_or_empty_data(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_report(root / "new-31", "engine\tv3")
            for report in (None, "", "value\tmetric\n\tengine\nunused\t\n"):
                with self.subTest(report=report):
                    if report is not None:
                        write_report(root / "base-31", report)
                    counter, _, total = self.run_cli(
                        root, "--seed", "31", "--counter-key", "engine", "--counter-key", "unused",
                        "--phase-key", "phase_total_ms",
                    )
                    self.assertEqual((counter["status"], counter["base"], counter["new"]), ("missing", "", "v3"))
                    self.assertEqual(total["status"], "missing")

    def test_invalid_report_inputs_preserve_output(self) -> None:
        oversized = b"x" * (csv.field_size_limit() + 1)
        for content, diagnostic in (
            (b'count\t"42', "1: invalid TSV"),
            (b'count\t"4"2\n', "1: invalid TSV"),
            (b"metric\tvalue\ncount\t42\t0\n", "2: expected 2 columns, got 3"),
            (b'count\t42\nnote\t"two\nlines"\t\n', "3: expected 2 columns, got 3"),
            (b"label\tamount\tunit\ncount\t42\tx\ty\n", "2: expected 3 columns, got 4"),
            (b"metric\tvalue\tvalue\ncount\t2\t42\n", "1: duplicate header 'value'"),
            (b"\xef\xbb\xbf\nmetric\tvalue\tmetric\nother\t42\tcount\n", "2: duplicate header 'metric'"),
            (b"key\tkey\tvalue\nother\tcount\t42\n", "1: duplicate header 'key'"),
            (b"label\tamount\tamount\ncount\t2\t42\n", "1: duplicate header 'amount'"),
            (b"label\tunit\tunit\tvalue\ncount\t2\t42\t\n", "1: duplicate header 'unit'"),
            (b"count\t42\nother\t\xff\n", "invalid UTF-8"),
            (b"count\t42\nother\t" + oversized, "field larger than field limit"),
        ):
            with self.subTest(diagnostic=diagnostic), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                write_report(root / "base-31", "count\t42\n")
                path = root / "new-31" / "bucket" / "mintx.report.tsv"
                path.parent.mkdir(parents=True)
                path.write_bytes(content)
                out = root / "comparison.tsv"
                out.write_bytes(b"previous comparison\n")
                result = self.invoke_cli(
                    root, "--seed", "31", "--counter-key", "count", "--phase-key", "count",
                    "--fail-on-mismatch", "--out", str(out),
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)
                self.assertNotIn("Traceback", result.stderr)
                self.assertIn(str(path), result.stderr)
                self.assertIn(diagnostic, result.stderr)
                self.assertEqual(out.read_bytes(), b"previous comparison\n")

    def test_empty_metric_keys_preserve_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_report(root / "base-1", "pair_link_edges\t1\nms\t3\n")
            write_report(root / "new-1", "pair_link_edges\t2\nms\t3\n")
            out = root / "comparison.tsv"
            common = ("--seed", "1", "--fail-on-mismatch", "--out", str(out))
            for option in ("--counter-key", "--phase-key"):
                for args in (
                    (option, "", "--phase-key", "ms"),
                    (f"{option}=",),
                    (option, "ms", f"{option}="),
                    (option, "", option, "ms", "--base-pattern", "{unknown}"),
                ):
                    with self.subTest(args=args):
                        out.write_bytes(b"keep")
                        result = self.invoke_cli(root, *common, *args)
                        self.assertEqual(result.returncode, 2, result.stderr)
                        self.assertEqual(result.stdout, "")
                        self.assertIn(f"argument {option}:", result.stderr)
                        self.assertNotIn("Traceback", result.stderr)
                        self.assertEqual(out.read_bytes(), b"keep")

    def test_metric_keys_preserve_whitespace(self) -> None:
        for key in (" ", " padded "):
            with self.subTest(key=key), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                write_report(root / "base-1", f"{key}\t1\n")
                write_report(root / "new-1", f"{key}\t2\n")
                counter, _, phase = self.run_cli(
                    root, "--seed", "1", "--counter-key", key, "--phase-key", key, "--fail-on-mismatch",
                    expected_exit=1,
                )
                self.assertEqual((counter["item"], counter["status"]), (key, "different"))
                self.assertEqual((phase["item"], phase["base"], phase["new"]), (key, "1", "2"))

    def test_run_file_options_reject_directory_spellings(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            run = root / "new-1" / "bucket"
            (run / "d").mkdir(parents=True)
            (run / "d/data").write_bytes(b"count\t42\n")
            (run / "link").symlink_to("d/data")
            existing, absent = root / "keep.tsv", root / "absent.tsv"
            existing.write_bytes(b"keep")
            for option in ("--principal-file", "--report-name"):
                for name, out in (
                    ("d/data/", existing), ("link/.", absent), ("missing/", existing),
                    ("missing/..", absent), ("", existing),
                ):
                    with self.subTest(option=option, name=name):
                        result = self.invoke_cli(
                            root, "--seed", "1", option, "d/data", option, name, "--out", str(out),
                        )
                        self.assertEqual(result.returncode, 2, result.stderr)
                        self.assertEqual(result.stdout, "")
                        self.assertNotIn("Traceback", result.stderr)
                        self.assertIn(f"argument {option}:", result.stderr)
                        self.assertIn(repr(name), result.stderr)
                        self.assertEqual(existing.read_bytes(), b"keep")
                        self.assertFalse(absent.exists())

    def test_principal_file_preserves_literal_mismatch_labels(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side in ("base", "new"):
                directory = root / f"{side}-1" / "d"
                directory.mkdir(parents=True)
                (directory / "data").write_bytes(side.encode())
            rows = self.run_cli(
                root, "--seed", "1", "--variant", ".",
                "--principal-file", "./d//data", "--principal-file", "d/data",
            )
            labels = [row["item"] for row in rows if row["row_type"] == "file_mismatch"]
            self.assertEqual(labels, ["./d//data", "d/data"])

    def test_report_paths_distinguish_links_and_nonregular_files(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side in ("base", "new"):
                report = write_report(root / f"{side}-1", 'note\t"one\t""two""\nthree"\ncount\t42\n')
                report.with_name("linked.tsv").symlink_to(report.name)
            args = ("--seed", "1", "--counter-key", "note", "--phase-key", "count")
            seed, total = self.run_cli(
                root, *args, "--report-name", "linked.tsv", "--principal-file", "linked.tsv",
                "--require-all", "--fail-on-mismatch",
            )
            self.assertEqual((seed["status"], total["new"]), ("ok", "42"))

            run = root / "new-1" / "bucket"
            (run / "directory").mkdir()
            os.mkfifo(run / "fifo")
            (run / "broken").symlink_to("absent")
            out = root / "comparison.tsv"
            out.write_bytes(b"keep")
            for name, reason in (
                ("directory", "not a regular file"),
                ("fifo", "not a regular file"),
                ("broken", "broken symlink"),
                ("broken/report.tsv", "broken symlink"),
            ):
                with self.subTest(name=name):
                    result = self.invoke_cli(root, *args, "--report-name", name, "--out", str(out))
                    self.assertNotEqual(result.returncode, 0)
                    self.assertEqual(result.stdout, "")
                    self.assertEqual(result.stderr, f"{run / name}: {reason}\n")
                    self.assertEqual(out.read_bytes(), b"keep")

    def test_duplicate_metrics_rejected_before_writing_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "comparison.tsv"
            out.write_text("previous comparison\n")
            for report, line in (
                ("engine\tv3\nengine\tlong-consensus\n", 2),
                ("metric\tvalue\nengine\t\nengine\tv3\n", 3),
                ("metric\tother\tvalue\nengine\tv3\t\nengine\tv3\tv3\n", 3),
                ("value\tmetric\nv3\tengine\n\nv3\tengine\n", 4),
            ):
                with self.subTest(report=report):
                    path = write_report(root / "new-31", report)
                    result = self.invoke_cli(root, "--seed", "31", "--out", str(out))
                    self.assertNotEqual(result.returncode, 0)
                    self.assertEqual(result.stdout, "")
                    self.assertIn(f"{path}:{line}", result.stderr)
                    self.assertIn("duplicate", result.stderr.lower())
                    self.assertIn("engine", result.stderr)
                    self.assertNotIn("Traceback", result.stderr)
                    self.assertEqual(out.read_text(), "previous comparison\n")

    def test_summarizes_matching_outputs_and_phase_totals(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for seed, base_total, new_total, base_count, new_count in [
                ("31", "10", "8", "3", "2"),
                ("37", "20", "25", "5", "4"),
            ]:
                write_run(root / f"base-{seed}" / "bucket", "same\n", base_total, base_count, "7", "11")
                write_run(root / f"new-{seed}" / "bucket", "same\n", new_total, new_count, "7", "11")

            out = root / "ab.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seeds",
                    "31,37",
                    "--principal-file",
                    "mintx.fa",
                    "--counter-key",
                    "pair_link_edges",
                    "--counter-key",
                    "component_paths",
                    "--phase-key",
                    "phase_total_ms",
                    "--phase-key",
                    "phase_count_kmers_ms",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            seed_rows = [row for row in rows if row["row_type"] == "seed"]
            self.assertEqual([row["status"] for row in seed_rows], ["ok", "ok"])
            self.assertEqual(seed_rows[0]["note"], "files_equal=true;counters_equal=true")

            phase_rows = {(row["row_type"], row["item"]): row for row in rows}
            total = phase_rows[("phase_total", "phase_total_ms")]
            self.assertEqual(total["base"], "30")
            self.assertEqual(total["new"], "33")
            self.assertEqual(total["delta"], "3")
            self.assertEqual(total["ratio"], "1.1")

            count = phase_rows[("phase_total", "phase_count_kmers_ms")]
            self.assertEqual(count["base"], "8")
            self.assertEqual(count["new"], "6")
            self.assertEqual(count["delta"], "-2")

    def test_phase_totals_require_finite_sums_and_delta(self) -> None:
        large = str(int(1e308))
        for base, new, expected in (
            ("1", "1e308", ("missing", "2", "", "", "")),
            ("1e308", "1", ("missing", "", "2", "", "")),
            ("-1e308", "1", ("missing", "", "2", "", "")),
            ("-5e307", "5e307", ("missing", f"-{large}", large, "", "-1")),
            ("0", "2", ("ok", "0", "4", "4", "")),
            ("1e-310", "1", ("ok", "2e-310", "2", "2", "")),
            ("-2", "0", ("ok", "-4", "0", "4", "0")),
        ):
            with self.subTest(base=base, new=new), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                for seed in ("1", "2"):
                    write_report(root / f"base-{seed}", f"count\t{base}\n")
                    write_report(root / f"new-{seed}", f"count\t{new}\n")
                args = ("--seeds", "1,2", "--phase-key", "count")
                code = 0 if expected[0] == "ok" else 1
                rows = self.run_cli(root, *args, "--fail-on-mismatch", expected_exit=code)
                self.assertEqual(rows, self.run_cli(root, *args))
                first, second, total = rows
                self.assertEqual((first["status"], second["status"]), ("ok", "ok"))
                self.assertEqual(total["row_type"], "phase_total")
                self.assertEqual(total["note"], "base_seen=2;new_seen=2;seeds=2")
                fields = ("status", "base", "new", "delta", "ratio")
                self.assertEqual(tuple(total[field] for field in fields), expected)

    def test_reports_file_and_counter_mismatches(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root / "base-31" / "bucket", "base\n", "10", "3", "7", "11")
            write_run(root / "new-31" / "bucket", "new\n", "8", "2", "9", "11")

            out = root / "ab.tsv"
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "31",
                    "--principal-file",
                    "mintx.fa",
                    "--counter-key",
                    "pair_link_edges",
                    "--counter-key",
                    "component_paths",
                    "--phase-key",
                    "phase_total_ms",
                    "--out",
                    str(out),
                    "--fail-on-mismatch",
                ],
                check=False,
            )
            self.assertEqual(result.returncode, 1)

            rows = read_tsv(out)
            by_type = {row["row_type"]: row for row in rows}
            self.assertEqual(by_type["seed"]["status"], "mismatch")
            self.assertEqual(by_type["seed"]["note"], "files_equal=false;counters_equal=false")
            self.assertEqual(by_type["file_mismatch"]["item"], "mintx.fa")
            self.assertEqual(by_type["file_mismatch"]["status"], "different")
            self.assertEqual(by_type["counter_mismatch"]["item"], "pair_link_edges")
            self.assertEqual(by_type["counter_mismatch"]["base"], "7")
            self.assertEqual(by_type["counter_mismatch"]["new"], "9")

    def test_invalid_principal_files_preserve_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side in ("base", "new"):
                run = root / f"{side}-1"
                run.mkdir()
                (run / "mintx.report.tsv").write_text("count\t1\nphase\t5\n")
                (run / "directory").mkdir()
                os.mkfifo(run / "fifo")
                (run / "broken").symlink_to("missing")
                (run / "cycle").symlink_to("cycle")
                (run / "file").touch()
            (root / "new-1" / "link").symlink_to("fifo")
            out = root / "comparison.tsv"
            args = ("--seed", "1", "--variant", ".", "--counter-key", "count", "--phase-key", "phase")
            for side, name, reason in (
                ("base", "directory", "not a regular file"),
                ("base", "fifo", "not a regular file"),
                ("base", "broken", "broken symlink"),
                ("base", "broken/data", "broken symlink"),
                ("base", "cycle", "link"),
                ("base", "file/data", os.strerror(errno.ENOTDIR)),
                ("new", "link", "not a regular file"),
            ):
                path = root / f"{side}-1" / name
                for options in ((), ("--fail-on-mismatch", "--out", str(out))):
                    with self.subTest(name=name, options=options):
                        out.write_bytes(b"previous comparison\n")
                        result = self.invoke_cli(root, *args, "--principal-file", name, *options)
                        self.assertNotEqual(result.returncode, 0)
                        self.assertEqual(result.stdout, "")
                        self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)
                        self.assertIn(str(path), result.stderr)
                        self.assertIn(reason, result.stderr)
                        self.assertNotIn("Traceback", result.stderr)
                        self.assertEqual(out.read_bytes(), b"previous comparison\n")

    def test_principal_rejects_nonregular_descriptors(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "data"
            path.write_bytes(b"original")
            fifo = path.with_name("fifo")
            link = path.with_name("link")
            device = path.with_name("device")
            os.mkfifo(fifo)
            link.symlink_to(fifo)
            device.symlink_to(os.devnull)
            real_open = os.open

            def open_replacement(name, flags):
                self.assertEqual(Path(name), path)
                # Fail before opening a writerless FIFO if nonblocking mode regresses.
                self.assertTrue(flags & os.O_NONBLOCK)
                return real_open(replacement, flags)

            for replacement in (fifo, link, device):
                with self.subTest(replacement=replacement), mock.patch.object(os, "open", open_replacement):
                    with self.assertRaises(SystemExit) as error:
                        compare.principal_sha256(path)
                    self.assertEqual(str(error.exception), f"{path}: not a regular file")

    def test_principal_io_errors_report_the_selected_path(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "data"
            path.touch()
            link = path.with_name("link")
            link.symlink_to(path.name)
            real_stat = Path.stat

            def fail_follow(entry, *, follow_symlinks=True):
                # Path.lstat() may delegate to stat(follow_symlinks=False).
                if not follow_symlinks:
                    return real_stat(entry, follow_symlinks=False)
                raise PermissionError("stat failed")

            for selected, operation, failure in (
                (path, "lstat", PermissionError("lstat failed")),
                (link, "stat", fail_follow),
            ):
                with self.subTest(operation=operation), mock.patch.object(
                    Path, operation, autospec=True, side_effect=failure
                ) as lookup:
                    with self.assertRaises(SystemExit) as error:
                        compare.principal_sha256(selected)
                    lookup.assert_called_with(selected)
                    self.assertEqual(str(error.exception), f"{selected}: {operation} failed")

            reader = mock.mock_open()
            reader.return_value.read.side_effect = OSError("read failed")
            for operation, failure in (
                ("open", mock.patch.object(compare, "open", side_effect=FileNotFoundError("open failed"))),
                ("read", mock.patch.object(compare, "open", reader)),
            ):
                with self.subTest(operation=operation), failure:
                    with self.assertRaises(SystemExit) as error:
                        compare.principal_sha256(path)
                    self.assertEqual(str(error.exception), f"{path}: {operation} failed")

    def test_empty_file_and_regular_symlink_are_present(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side in ("base", "new"):
                write_report(root / f"{side}-1", "count\t1\nphase\t5\n")
            base = root / "base-1" / "bucket" / "data"
            new = root / "new-1" / "bucket" / "data"
            base.touch()
            target = new.with_name("target")
            target.touch()
            new.symlink_to(target.name)
            args = (
                "--seed", "1", "--principal-file", "data", "--counter-key", "count",
                "--phase-key", "phase", "--require-all", "--fail-on-mismatch",
            )
            seed, total = self.run_cli(root, *args)
            self.assertEqual((seed["status"], total["status"]), ("ok", "ok"))
            target.write_bytes(b"changed")
            mismatch, _, _ = self.run_cli(root, *args, expected_exit=1)
            self.assertEqual((mismatch["status"], mismatch["new_path"]), ("different", str(new)))
            self.assertEqual(mismatch["base_sha256"], hashlib.sha256(b"").hexdigest())
            self.assertEqual(mismatch["new_sha256"], hashlib.sha256(b"changed").hexdigest())

    def test_ignores_principal_files_missing_from_both_runs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root / "base-31" / "bucket", "same\n", "10", "3", "7", "11")
            write_run(root / "new-31" / "bucket", "same\n", "8", "2", "7", "11")

            out = root / "ab.tsv"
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
                    "--principal-file",
                    "mintx.fa",
                    "--principal-file",
                    "mintx.paths.fa",
                    "--counter-key",
                    "pair_link_edges",
                    "--phase-key",
                    "phase_total_ms",
                    "--out",
                    str(out),
                    "--fail-on-mismatch",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertFalse(any(row["row_type"] == "file_mismatch" for row in rows))
            seed = next(row for row in rows if row["row_type"] == "seed")
            self.assertEqual(seed["status"], "ok")

    def test_require_all_applies_to_default_files_and_counters(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side in ("base", "new"):
                write_run(root / f"{side}-31" / "bucket", "same\n", "10", "3", "7", "11")
            args = ["--seed", "31", "--phase-key", "phase_total_ms", "--fail-on-mismatch"]

            rows = self.run_cli(root, *args)
            self.assertEqual([row["row_type"] for row in rows], ["seed", "phase_total"])
            self.assertEqual(rows[0]["status"], "ok")
            self.assertEqual(rows[0]["note"], "files_equal=true;counters_equal=true")

            rows = self.run_cli(root, *args, "--require-all", expected_exit=1)
            statuses = {(row["row_type"], row["item"]): row["status"] for row in rows}
            self.assertEqual(statuses[("file_mismatch", "mintx.paths.fa")], "missing")
            self.assertEqual(statuses[("counter_mismatch", "pair_fragments")], "missing")
            self.assertEqual(statuses[("seed", "summary")], "mismatch")
            self.assertEqual(statuses[("phase_total", "phase_total_ms")], "ok")

    def test_require_all_reports_selected_absences_and_only_fails_on_request(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for side in ("base", "new"):
                write_run(root / f"{side}-31" / "bucket", "same\n", "10", "3", "7", "11")
            args = [
                "--seed", "31",
                "--principal-file", "extra.fa",
                "--counter-key", "extra_count",
                "--phase-key", "phase_total_ms",
            ]
            rows = self.run_cli(root, *args, "--fail-on-mismatch")
            self.assertEqual([row["row_type"] for row in rows], ["seed", "phase_total"])

            rows = self.run_cli(root, *args, "--require-all")
            failed = self.run_cli(root, *args, "--require-all", "--fail-on-mismatch", expected_exit=1)
            self.assertEqual(rows, failed)
            self.assertEqual(
                [(row["row_type"], row["seed"], row["item"], row["status"]) for row in rows],
                [
                    ("file_mismatch", "31", "extra.fa", "missing"),
                    ("counter_mismatch", "31", "extra_count", "missing"),
                    ("seed", "31", "summary", "mismatch"),
                    ("phase_total", "", "phase_total_ms", "ok"),
                ],
            )
            file_row, counter_row, seed, _ = rows
            for side in ("base", "new"):
                self.assertEqual(file_row[side], "missing")
                self.assertEqual(file_row[f"{side}_path"], str(root / f"{side}-31" / "bucket" / "extra.fa"))
                self.assertEqual(file_row[f"{side}_sha256"], "")
                self.assertEqual(counter_row[side], "")
            self.assertEqual(seed["note"], "files_equal=false;counters_equal=false")

    def test_one_sided_absences_always_count_as_mismatches(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root / "base-31" / "bucket", "same\n", "10", "3", "", "11")
            write_run(root / "new-31" / "bucket", "same\n", "10", "3", "0", "11")
            (root / "base-31" / "bucket" / "extra.fa").write_text("base\n")
            args = [
                "--seed", "31",
                "--principal-file", "extra.fa",
                "--counter-key", "pair_link_edges",
                "--phase-key", "phase_total_ms",
                "--fail-on-mismatch",
            ]
            rows = self.run_cli(root, *args, expected_exit=1)
            self.assertEqual(rows, self.run_cli(root, *args, "--require-all", expected_exit=1))
            self.assertEqual(
                [(row["row_type"], row["status"], row["base"], row["new"]) for row in rows[:2]],
                [
                    ("file_mismatch", "missing", "present", "missing"),
                    ("counter_mismatch", "missing", "", "0"),
                ],
            )

    def test_repeated_files_and_counters_count_once_per_seed_in_first_seen_order(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for seed in ("2", "1"):
                for side, count in (("base", "1"), ("new", "2")):
                    run = root / f"{side}-{seed}"
                    write_report(run, f"count\t{count}\nphase\t5\n")
                    (run / "bucket" / "data").write_text(side)
            rows = self.run_cli(
                root, "--seeds", "2,1", "--require-all", "--fail-on-mismatch",
                "--principal-file", "data", "--principal-file", "absent/item", "--principal-file", "data",
                "--counter-key", "count", "--counter-key", "absent", "--counter-key", "count",
                "--phase-key", "phase", expected_exit=1,
            )
            per_seed = [
                ("file_mismatch", "data", "different"),
                ("file_mismatch", "absent/item", "missing"),
                ("counter_mismatch", "count", "different"),
                ("counter_mismatch", "absent", "missing"),
                ("seed", "summary", "mismatch"),
            ]
            expected = [(seed, *item) for seed in ("2", "1") for item in per_seed]
            expected.append(("", "phase_total", "phase", "ok"))
            self.assertEqual(
                [(row["seed"], row["row_type"], row["item"], row["status"]) for row in rows], expected,
            )

    def test_duplicate_seeds_and_phase_keys_count_once_in_first_seen_order(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for seed, base, new in [("37", "20", "25"), ("31", "10", "8"), ("19", "5", "2")]:
                write_run(root / f"base-{seed}" / "bucket", "same\n", base, "4", "7", "11")
                write_run(root / f"new-{seed}" / "bucket", "same\n", new, "2", "7", "11")
            rows = self.run_cli(
                root,
                "--seed", "19",
                "--seeds", "37, 31,37, ",
                "--seed", " 31 ",
                "--seed", "19",
                "--principal-file", "mintx.fa",
                "--counter-key", "pair_link_edges",
                "--phase-key", "phase_total_ms",
                "--phase-key", "phase_count_kmers_ms",
                "--phase-key", "phase_total_ms",
                "--require-all",
                "--fail-on-mismatch",
            )
            self.assertEqual([row["seed"] for row in rows if row["row_type"] == "seed"], ["37", "31", "19"])
            totals = [row for row in rows if row["row_type"] == "phase_total"]
            self.assertEqual(
                [(row["item"], row["base"], row["new"], row["delta"], row["ratio"]) for row in totals],
                [("phase_total_ms", "35", "35", "0", "1"), ("phase_count_kmers_ms", "12", "6", "-6", "0.5")],
            )
            for total in totals:
                self.assertEqual(total["status"], "ok")
                self.assertEqual(total["note"], "base_seen=3;new_seen=3;seeds=3")

    def test_duplicate_inputs_preserve_missing_phase_status_and_partial_totals(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for seed, new_total in [("31", "8"), ("37", "")]:
                write_run(root / f"base-{seed}" / "bucket", "same\n", "10", "3", "7", "11")
                write_run(root / f"new-{seed}" / "bucket", "same\n", new_total, "3", "7", "11")
            args = [
                "--seeds", "31,31",
                "--seeds", "37,37",
                "--principal-file", "mintx.fa",
                "--counter-key", "pair_link_edges",
                "--phase-key", "phase_total_ms",
                "--phase-key", "phase_total_ms",
                "--fail-on-mismatch",
            ]
            rows = self.run_cli(root, *args, expected_exit=1)
            self.assertEqual(rows, self.run_cli(root, *args, "--require-all", expected_exit=1))
            self.assertEqual([row["status"] for row in rows], ["ok", "ok", "missing"])
            total = rows[-1]
            self.assertEqual(total["row_type"], "phase_total")
            self.assertEqual((total["base"], total["new"]), ("20", "8"))
            self.assertEqual(total["ratio"], "0.4")
            self.assertEqual(total["note"], "base_seen=2;new_seen=1;seeds=2")


class WriteReportTsvTest(unittest.TestCase):
    def test_late_row_errors_preserve_output(self) -> None:
        def rows_with_error_after_rollover():
            # The header and line endings push 1 MiB of data past the spool limit.
            for _ in range(256):
                yield {"value": "x" * 4096}
            yield {"value": "\udcff"}

        for previous in (None, b"keep\n"):
            for rows, reason in (
                (({"value": value} for value in ("first", "\udcff")), "utf-8"),
                (rows_with_error_after_rollover(), "utf-8"),
                (iter([{"value": "first"}, {"extra": "second"}]), "'extra'"),
                (iter([{"value": "first"}, ("second",)]), "invalid TSV row"),
                (csv.DictReader(["value", "first", '"unfinished'], strict=True), "unexpected end of data"),
            ):
                with self.subTest(previous=previous, rows=rows), tempfile.TemporaryDirectory() as tmp:
                    out = Path(tmp) / "report.tsv"
                    if previous is not None:
                        out.write_bytes(previous)
                    with self.assertRaises(SystemExit) as error:
                        write_report_tsv(out, ["value"], rows)
                    self.assertIn(f"--out {out}", str(error.exception))
                    self.assertIn(reason, str(error.exception))
                    if previous is None:
                        self.assertFalse(out.exists())
                    else:
                        self.assertEqual(out.read_bytes(), previous)

    def test_rechecks_destination_after_consuming_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "report.tsv"

            def rows():
                yield {"value": "first"}
                out.mkdir()

            with self.assertRaises(SystemExit) as error:
                write_report_tsv(out, ["value"], rows())
            self.assertEqual(str(error.exception), f"--out {out} is not a regular file")

    def assert_rejects_change(self, out: Path, change: Callable[[], object]) -> None:
        def rows():
            yield {"value": "first"}
            change()

        with self.assertRaises(SystemExit) as error:
            write_report_tsv(out, ["value"], rows())
        self.assertIn(f"--out {out}", str(error.exception))
        self.assertIn("changed", str(error.exception))

    def test_preserves_created_edited_deleted_and_replaced_reports(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "report.tsv"
            self.assert_rejects_change(out, lambda: out.write_bytes(b"first"))
            self.assertEqual(out.read_bytes(), b"first")

            # Force a distinct mtime even on a coarse clock, keeping the size.
            os.utime(out, (1, 1))
            self.assert_rejects_change(out, lambda: out.write_bytes(b"other"))
            self.assertEqual(out.read_bytes(), b"other")

            replacement = out.with_name("replacement.tsv")
            replacement.write_bytes(b"third")
            os.utime(replacement, ns=(out.stat().st_atime_ns, out.stat().st_mtime_ns))
            self.assert_rejects_change(out, lambda: replacement.replace(out))
            self.assertEqual(out.read_bytes(), b"third")

            self.assert_rejects_change(out, out.unlink)
            self.assertFalse(os.path.lexists(out))

    def test_rejects_report_redirected_to_another_file(self) -> None:
        for symlink in (False, True):
            with self.subTest(symlink=symlink), tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp) / "report.tsv"
                other = out.with_name("valuable.tsv")
                out.write_bytes(b"previous")
                other.write_bytes(b"valuable")

                def redirect():
                    out.unlink()
                    if symlink:
                        out.symlink_to(other.name)
                    else:
                        os.link(other, out)

                self.assert_rejects_change(out, redirect)
                self.assertTrue(out.samefile(other))
                self.assertEqual(out.is_symlink(), symlink)
                self.assertEqual(other.read_bytes(), b"valuable")

    def test_rejects_redirected_parent_before_creating_missing_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second = root / "first", root / "second"
            first.mkdir()
            second.mkdir()
            parent = root / "current"
            parent.symlink_to(first.name)

            def redirect():
                parent.unlink()
                parent.symlink_to(second.name)

            self.assert_rejects_change(parent / "new" / "report.tsv", redirect)
            self.assertTrue(parent.samefile(second))
            self.assertFalse((first / "new").exists())
            self.assertFalse((second / "new").exists())

    def test_rechecks_dangling_link_after_exclusive_creation(self) -> None:
        for filled in (False, True):
            with self.subTest(filled=filled), tempfile.TemporaryDirectory() as tmp:
                out = Path(tmp) / "link.tsv"
                target = out.with_name("new.tsv")
                out.symlink_to(target.name)
                real_open = os.open

                def redirect_on_open(name, *args, **kwargs):
                    fd = real_open(name, *args, **kwargs)
                    if Path(name) == target:
                        out.unlink()
                        out.symlink_to("other.tsv")
                        if filled:
                            target.write_bytes(b"other writer")
                    return fd

                with mock.patch.object(os, "open", redirect_on_open):
                    with self.assertRaises(SystemExit) as error:
                        write_report_tsv(out, ["value"], [{"value": "first"}])
                self.assertIn(f"--out {out}", str(error.exception))
                self.assertEqual(os.readlink(out), "other.tsv")
                self.assertFalse(out.exists())
                if filled:
                    self.assertEqual(target.read_bytes(), b"other writer")
                else:
                    self.assertFalse(target.exists())

    def test_existing_report_behind_missing_parent_and_dotdot(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "report.tsv"
            target.write_bytes(b"old")
            missing = target.with_name("missing")
            out = missing / ".." / target.name
            self.assert_rejects_change(out, lambda: target.write_bytes(b"edited"))
            self.assertEqual(target.read_bytes(), b"edited")
            self.assertFalse(missing.exists())

            def rows():
                yield {"value": "café\r\nx"}
                self.assertFalse(missing.exists())

            write_report_tsv(out, ["value"], rows(), lf_records=True)
            self.assertTrue(out.samefile(target))
            self.assertEqual(target.read_bytes(), b'value\n"caf\xc3\xa9\r\nx"\n')

    def test_creates_dangling_link_target_without_bypassing_invalid_components(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "new.tsv"
            out = target.with_name("link.tsv")
            out.symlink_to("missing/../new.tsv")
            with self.assertRaises(SystemExit) as error:
                write_report_tsv(out, ["value"], [{"value": "first"}])
            self.assertIn(f"--out {out}", str(error.exception))
            self.assertTrue(out.is_symlink())
            self.assertFalse(target.exists())

            out.unlink()
            out.symlink_to(target.name)
            write_report_tsv(out, ["value"], [{"value": "first"}])
            self.assertTrue(out.is_symlink())
            self.assertEqual(target.read_bytes(), b"value\r\nfirst\r\n")

    def test_writes_exact_bytes_through_links(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "report.tsv"
            target.write_bytes(b"old" * 100)
            alias = target.with_name("alias.tsv")
            os.link(target, alias)
            link = target.with_name("link.tsv")
            link.symlink_to(alias.name)
            rows = [{"name": "café\t1", "value": 'a"b\r\nc'}, {"name": "empty"}]
            write_report_tsv(link, ["name", "value"], rows)
            self.assertTrue(link.is_symlink())
            self.assertTrue(alias.samefile(target))
            self.assertEqual(target.read_bytes(), b'name\tvalue\r\n"caf\xc3\xa9\t1"\t"a""b\r\nc"\r\nempty\t\r\n')

    def test_large_one_shot_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "nested" / "report.tsv"
            payload = "café" * 1024

            def rows():
                row = {"payload": payload}
                for i in range(1024):
                    row["index"] = str(i)
                    yield row
                self.assertFalse(out.parent.exists())

            write_report_tsv(out, ["index", "payload"], rows())
            with out.open("rb") as handle:
                self.assertEqual(handle.readline(), b"index\tpayload\r\n")
                for i in range(1024):
                    self.assertEqual(handle.readline(), f"{i}\t{payload}\r\n".encode())
                self.assertEqual(handle.read(1), b"")


def write_report(run_dir: Path, text: str) -> Path:
    path = run_dir / "bucket" / "mintx.report.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def write_run(
    run_dir: Path,
    fasta_text: str,
    phase_total: str,
    phase_count: str,
    pair_links: str,
    component_paths: str,
) -> None:
    run_dir.mkdir(parents=True)
    (run_dir / "mintx.fa").write_text(fasta_text)
    write_tsv(
        run_dir / "mintx.report.tsv",
        [
            {"metric": "phase_total_ms", "value": phase_total},
            {"metric": "phase_count_kmers_ms", "value": phase_count},
            {"metric": "pair_link_edges", "value": pair_links},
            {"metric": "component_paths", "value": component_paths},
        ],
    )


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=["metric", "value"])
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
