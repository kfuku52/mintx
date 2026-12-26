#!/usr/bin/env python3
"""Tests for summarize_compare_variants.py."""

from __future__ import annotations

import csv
import errno
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if __package__:
    from . import summarize_compare_variants as variants
else:
    import summarize_compare_variants as variants


SCRIPT = Path(__file__).with_name("summarize_compare_variants.py")


class SummaryFilesTest(unittest.TestCase):
    def setUp(self) -> None:
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.panel = self.root / "panel.tsv"
        self.panel.write_bytes(
            b"tool\tcompare_variant\tstatus\treport_count\n"
            b"test\tdefault\tok\t0\n"
            b"test\tcandidate\tok\t2\n"
        )
        self.out = self.root / "results" / "nested" / "summary.tsv"

    def run_cli(self, *args: str | bytes | Path) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, SCRIPT, *args], capture_output=True, text=True, timeout=5
        )

    def summarize(self, *paths: str | Path) -> dict[str, str]:
        args = [arg for path in paths for arg in ("--summary", path)]
        result = self.run_cli(*args, "--out", self.out, "--require-report-sum", "count>=3")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, f"{self.out}\n")
        self.assertEqual(result.stderr, "")
        return next(row for row in read_tsv(self.out) if row["compare_variant"] == "candidate")

    def assert_cli_error(
        self, result: subprocess.CompletedProcess[str], path: Path, reason: str
    ) -> None:
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, "")
        self.assertNotIn("Traceback", result.stderr)
        self.assertIn(str(path), result.stderr)
        self.assertIn(reason, result.stderr)

    def assert_metric_error(
        self, options: list[str], *details: str, existing: bool = False
    ) -> None:
        if existing:
            self.out.parent.mkdir(parents=True, exist_ok=True)
            self.out.write_bytes(b"previous result\n")
        result = self.run_cli("--summary", self.panel, "--out", self.out, *options)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, "")
        self.assertNotIn("Traceback", result.stderr)
        for detail in details:
            self.assertIn(detail, result.stderr)
        if existing:
            self.assertEqual(self.out.read_bytes(), b"previous result\n")
        else:
            self.assertFalse(self.out.parent.exists())

    def test_repeated_files_keep_first_path_and_do_not_inflate_report_sum(self) -> None:
        link = self.root / "link.tsv"
        link.symlink_to(self.panel)
        hard = self.root / "hard.tsv"
        hard.hardlink_to(self.panel)
        first = f"{self.root}/./{link.name}"
        self.summarize(first)
        expected = self.out.read_bytes()
        candidate = self.summarize(first, self.panel, hard, first)
        self.assertEqual(candidate["source_paths"], first)
        self.assertEqual(candidate["paired_groups"], "1")
        self.assertEqual(candidate["required_report_sums"], "report_count=2>=3")
        self.assertEqual(candidate["recommended"], "false")
        self.assertEqual(self.out.read_bytes(), expected)

    def test_distinct_files_with_identical_bytes_count_separately(self) -> None:
        other = self.root / "second.tsv"
        other.write_bytes(self.panel.read_bytes())
        candidate = self.summarize(self.panel, other)
        self.assertEqual(candidate["source_paths"], f"{self.panel},{other}")
        self.assertEqual(candidate["paired_groups"], "2")
        self.assertEqual(candidate["required_report_sums"], "report_count=4>=3")
        self.assertEqual(candidate["recommended"], "true")

    def test_bom_preserves_output_bytes_in_nested_destination(self) -> None:
        self.summarize(self.panel)
        expected = self.out.read_bytes()
        self.panel.write_bytes(b"\xef\xbb\xbf" + self.panel.read_bytes())
        self.summarize(self.panel)
        self.assertEqual(self.out.read_bytes(), expected)

    def test_tool_names_survive_blank_lines_and_a_header_only_summary(self) -> None:
        empty = self.root / "empty.tsv"
        empty.write_bytes(b"tool\tstatus\n")
        self.panel.write_bytes(b'tool\tstatus\n" test "\tok\n\ntest\tok\n"two\nlines"\tok\n')
        result = self.run_cli("--summary", empty, "--summary", self.panel, "--out", self.out)
        self.assertEqual(result.returncode, 0, result.stderr)
        names = [row["tool"] for row in read_tsv(self.out)]
        self.assertCountEqual(names, [" test ", "test", "two\nlines"])

    def test_render_errors_leave_outputs_untouched(self) -> None:
        existing = self.root / "existing.tsv"
        existing.write_bytes(b"previous result\n")
        link = self.root / "link.tsv"
        link.symlink_to(existing)
        hard = self.root / "hard.tsv"
        hard.hardlink_to(existing)
        for option in ("--baseline-variant", "--quality-metric", "--metric"):
            for out in (self.out, existing, link, hard):
                with self.subTest(option=option, out=out):
                    result = self.run_cli(
                        "--summary", self.panel, "--out", out,
                        "--require-report-sum", "count>=3", option, b"bad-\xff",
                    )
                    self.assert_cli_error(result, out, "--out")
                    self.assertEqual(len(result.stderr.splitlines()), 1)
                    self.assertFalse(self.out.parent.exists())
                    self.assertEqual(existing.read_bytes(), b"previous result\n")
                    self.assertEqual(link.readlink(), existing)
                    self.assertTrue(hard.samefile(existing))

    def test_valid_utf8_report_updates_linked_output_in_place(self) -> None:
        target = self.root / "target.tsv"
        target.write_bytes(b"previous result\n")
        hard = self.root / "hard.tsv"
        hard.hardlink_to(target)
        link = self.root / "link.tsv"
        link.symlink_to(hard)
        metric = '測定\t"値"\r\n次'
        result = self.run_cli(
            "--summary", self.panel, "--out", link, "--require-report-sum", "count>=3",
            "--metric", metric, "--quality-metric", metric,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, f"{link}\n")
        self.assertEqual(result.stderr, "")
        self.assertEqual(link.readlink(), hard)
        self.assertTrue(hard.samefile(target))
        self.assertIn('"mean_測定\t""値""\r\n次"'.encode("utf-8"), target.read_bytes())
        _, candidate = read_tsv(target)
        self.assertEqual(candidate["quality_metric"], metric)
        self.assertEqual(candidate[f"mean_{metric}"], "")
        self.assertEqual(candidate["required_report_sums"], "report_count=2>=3")

    def test_write_tsv_ignores_unselected_fields_and_keeps_crlf(self) -> None:
        row = {"tool": "test", "mean_score": "2", "mean_other": "\udcff"}
        variants.write_tsv(self.out, [row], ["score"])
        fields = variants.BASE_FIELDS + variants.metric_fields(["score"])
        expected = "\t".join(fields) + "\r\n" + "\t".join(row.get(k, "") for k in fields) + "\r\n"
        self.assertEqual(self.out.read_bytes(), expected.encode("utf-8"))

    def test_output_must_not_alias_any_input(self) -> None:
        other = self.root / "second.tsv"
        original = self.panel.read_bytes()
        other.write_bytes(original)
        link = self.root / "link.tsv"
        link.symlink_to(other)
        hard = self.root / "hard.tsv"
        hard.hardlink_to(other)
        for out in (other, link, hard, self.root / "new" / ".." / other.name):
            with self.subTest(out=out):
                result = self.run_cli("--summary", self.panel, "--summary", other, "--out", out)
                self.assert_cli_error(result, out, "--out")
                self.assertIn("conflicts with input file", result.stderr)
                self.assertEqual(other.read_bytes(), original)
                self.assertFalse((self.root / "new").exists())

    def test_nonregular_inputs_and_outputs(self) -> None:
        fifo = self.root / "pipe"
        os.mkfifo(fifo)
        for path in (self.root, fifo):
            with self.subTest(source=path):
                result = self.run_cli("--summary", path, "--out", self.out)
                self.assert_cli_error(result, path, "not a regular file")
                self.assertFalse(self.out.parent.exists())
            with self.subTest(out=path):
                result = self.run_cli("--summary", self.panel, "--out", path)
                self.assert_cli_error(result, path, "not a regular file")
                self.assertIn("--out", result.stderr)

    def test_missing_summary_does_not_create_output_directories(self) -> None:
        missing = self.root / "missing.tsv"
        result = self.run_cli("--summary", missing, "--out", self.out)
        self.assert_cli_error(result, missing, os.strerror(errno.ENOENT))
        self.assertFalse(self.out.parent.exists())

    def test_conflicting_metric_fields_leave_output_untouched(self) -> None:
        self.panel.write_text(
            "tool\tcompare_variant\tstatus\tseconds\tratio_seconds\tdelta_seconds\n"
            "test\tdefault\tok\t1\t1\t0\n"
            "test\tslow\tok\t4\t1\t0\n"
        )
        for metric, options in (
            ("ratio_seconds", ["--metric", "ratio_seconds"]),
            ("delta_seconds", ["--metric", "delta_seconds"]),
            ("ratio_seconds", ["--selection-metric", "ratio_seconds"]),
            ("ratio_seconds", ["--quality-metric", "ratio_seconds"]),
            ("delta_seconds", ["--precision-metric", "delta_seconds"]),
            ("delta_seconds", ["--uncontained-metric", "delta_seconds"]),
            ("ratio_seconds", ["--require-report-sum", "ratio_seconds>=1"]),
            ("delta_seconds", ["--variant-require-report-sum", "slow:delta_seconds>=0"]),
        ):
            with self.subTest(options=options):
                self.assert_metric_error(
                    ["--max-seconds-ratio", "2", *options],
                    "'seconds'",
                    repr(metric),
                    f"mean_{metric}",
                    existing=True,
                )

    def test_numeric_auto_selection_rejects_ratio_collision_before_creating_output(self) -> None:
        self.panel.write_text(
            "tool\tcompare_variant\tstatus\tseconds\tratio_seconds\n"
            "test\tdefault\tok\t1\t1\n"
            "test\tslow\tok\t4\t1\n"
        )
        self.assert_metric_error(
            ["--include-all-numeric", "--max-seconds-ratio", "2"],
            "'seconds'",
            "'ratio_seconds'",
            "mean_ratio_seconds",
        )

    def test_blank_tool_rejected_before_numeric_auto_selection(self) -> None:
        self.panel.write_bytes(b"tool\tstatus\tseconds\tratio_seconds\n\tok\t1\t1\n")
        result = self.run_cli("--summary", self.panel, "--out", self.out, "--include-all-numeric")
        self.assert_cli_error(result, self.panel, "data row 1: blank tool")
        self.assertFalse(self.out.parent.exists())

    def test_empty_selection_metric_cannot_read_an_unrelated_delta(self) -> None:
        self.panel.write_text(
            "tool\tcompare_variant\tstatus\teval_score\tdelta_eval_score\n"
            "test\tdefault\tok\t\t1\n"
            "test\tcandidate\tok\t\t2\n"
        )
        self.assert_metric_error(
            ["--include-all-numeric", "--selection-metric", "score"],
            "'eval_score'",
            "'delta_eval_score'",
            "mean_delta_eval_score",
        )

    def test_reserved_metric_names_are_cli_errors(self) -> None:
        for name in (
            "tool", "compare_variant", "status", "_identity_key", "_source_paths", "_summary_path"
        ):
            with self.subTest(name=name):
                self.assert_metric_error(["--metric", name], "reserved", repr(name))
        for options in (
            ["--include-all-numeric", "--metric", "status"],
            ["--selection-metric", "status"],
            ["--include-all-numeric", "--require-report-sum", "status>=0"],
            ["--variant-require-report-sum", "candidate:status>=0"],
            ["--quality-metric", "status"],
            ["--precision-metric", "status"],
            ["--uncontained-metric", "status"],
        ):
            with self.subTest(options=options):
                self.assert_metric_error(options, "reserved", "'status'")

    def test_numeric_auto_selection_preserves_pairing_and_identity_metrics(self) -> None:
        self.panel.write_text(
            "tool\tcompare_variant\tstatus\tseed\tdegradation_strength\treplicate\t"
            "_identity_key\t_source_paths\tseconds\tscore\n"
            "007\t1\tok\t3\t0.4\t1\t10\t20\t1\t5\n"
            "007\t2\tok\t3\t0.4\t1\t11\t21\t4\t7\n"
        )
        result = self.run_cli(
            "--summary", self.panel, "--out", self.out, "--include-all-numeric",
            "--baseline-variant", "1", "--max-seconds-ratio", "2",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        baseline, slow = read_tsv(self.out)
        self.assertEqual((baseline["tool"], baseline["compare_variant"]), ("007", "1"))
        self.assertEqual((slow["tool"], slow["compare_variant"]), ("007", "2"))
        self.assertEqual(slow["paired_groups"], "1")
        self.assertEqual(slow["mean_seed"], "3")
        self.assertEqual(slow["mean_degradation_strength"], "0.4")
        self.assertEqual(slow["mean_replicate"], "1")
        self.assertEqual(slow["mean_ratio_seconds"], "4")
        self.assertEqual(slow["mean_delta_score"], "2")
        self.assertEqual(slow["selection_reason"], "seconds_ratio")
        self.assertEqual(slow["recommended"], "false")
        for name in ("tool", "compare_variant", "status", "_identity_key", "_source_paths"):
            self.assertNotIn(f"mean_{name}", slow)

    def test_repeated_and_nonconflicting_metric_names(self) -> None:
        self.panel.write_text(
            "tool\tcompare_variant\tstatus\tseconds\tratio_seconds\tscore\t"
            "ratio_score\tdelta_other\n"
            "test\tdefault\tok\t1\t1\t2\t3\t4\n"
            "test\tslow\tok\t4\t1\t5\t6\t7\n"
        )
        result = self.run_cli(
            "--summary", self.panel, "--out", self.out, "--max-seconds-ratio", "2",
            "--metric", "seconds", "--metric", "score", "--metric", "score",
            "--selection-metric", "score", "--metric", "ratio_score", "--metric", "delta_other",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        with self.out.open(newline="") as handle:
            fields = next(csv.reader(handle, delimiter="\t"))
        self.assertEqual(len(fields), len(set(fields)))
        _, slow = read_tsv(self.out)
        self.assertEqual(slow["mean_ratio_seconds"], "4")
        self.assertEqual(slow["mean_delta_score"], "3")
        self.assertEqual(slow["mean_ratio_score"], "6")
        self.assertEqual(slow["mean_delta_other"], "7")
        self.assertEqual(slow["recommended"], "false")

    def test_standalone_ratio_seconds_is_not_timing_evidence(self) -> None:
        self.panel.write_text(
            "tool\tcompare_variant\tstatus\tratio_seconds\n"
            "test\tdefault\tok\t1\n"
            "test\ta\tok\t4\n"
            "test\tb\tok\t1\n"
        )
        result = self.run_cli("--summary", self.panel, "--out", self.out, "--include-all-numeric")
        self.assertEqual(result.returncode, 0, result.stderr)
        _, first, second = read_tsv(self.out)
        self.assertEqual(first["compare_variant"], "a")
        self.assertEqual(first["mean_ratio_seconds"], "4")
        self.assertEqual(first["recommended"], "true")
        self.assertEqual(second["recommended"], "false")

    def test_nonfinite_thresholds_are_cli_errors(self) -> None:
        for option, value in (
            ("--max-quality-loss", "nan"),
            ("--max-precision-loss", "inf"),
            ("--max-uncontained-delta", "-inf"),
            ("--max-seconds-ratio", "1e999"),
            ("--max-rss-ratio", "nan"),
            ("--min-selection-delta", "-inf"),
            ("--require-report-sum", "count>=inf"),
            ("--variant-require-report-sum", "candidate:count>=nan"),
        ):
            with self.subTest(option=option):
                out = self.root / f"{option}.tsv"
                result = self.run_cli(
                    "--summary",
                    self.panel,
                    "--out",
                    out,
                    "--selection-metric",
                    "report_count",
                    f"{option}={value}",
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(option, result.stderr)
                self.assertIn("finite", result.stderr)
                self.assertNotIn("Traceback", result.stderr)
                self.assertFalse(out.exists())

    def test_invalid_output_parent_and_symlink_loop(self) -> None:
        loop = self.root / "loop"
        loop.symlink_to(loop)
        for out in (self.panel / "result.tsv", loop):
            with self.subTest(out=out):
                result = self.run_cli("--summary", self.panel, "--out", out)
                self.assert_cli_error(result, out, "--out")

    def test_malformed_summary_leaves_existing_output_untouched(self) -> None:
        bad = self.root / "bad.tsv"
        out = self.root / "existing.tsv"
        for data, reason in (
            (b"", "missing TSV header"),
            (b"tool\t \n", "blank header"),
            (b"tool\treport_count\treport_count\ntest\t2\t4\n", "duplicate header"),
            (b"tool\t_summary_path\n", "_summary_path"),
            (b"status\n", "missing required header 'tool'"),
            (b"tool_label\tstatus\ntest\tok\n", "missing required header 'tool'"),
            (b'tool\n""\n', "data row 1: blank tool"),
            (
                b'tool\ttool_label\tstatus\n"two\nlines"\tx\tok\n\n" \t "\ty\tfailed\n',
                "data row 2: blank tool",
            ),
            (b"tool\tstatus\ntest\n", "line 2: expected 2 columns, got 1"),
            (b"tool\tstatus\n\tok\textra\n", "line 2: expected 2 columns, got 3"),
            (b'tool\tstatus\ntest\t"ok\n', "invalid TSV"),
            (b"tool\n\xff\n", "invalid UTF-8"),
        ):
            with self.subTest(data=data):
                out.write_bytes(b"previous result\n")
                bad.write_bytes(data)
                result = self.run_cli("--summary", self.panel, "--summary", bad, "--out", out)
                self.assert_cli_error(result, bad, reason)
                self.assertEqual(out.read_bytes(), b"previous result\n")


class ThresholdEvidenceTest(unittest.TestCase):
    def summarize(
        self, metric: str, variants: dict[str, list[str]], *options: str, **fixed_metrics: str
    ) -> dict[str, dict[str, str]]:
        with tempfile.TemporaryDirectory() as tmp:
            panel = Path(tmp) / "panel.tsv"
            out = Path(tmp) / "summary.tsv"
            records = [
                {
                    "tool": "test",
                    "compare_variant": variant,
                    "status": "ok",
                    "seed": str(seed),
                    **fixed_metrics,
                    metric: value,
                }
                for variant, values in variants.items()
                for seed, value in enumerate(values)
            ]
            write_tsv(panel, records)
            result = subprocess.run(
                [sys.executable, SCRIPT, "--summary", panel, "--out", out, *options],
                capture_output=True,
                text=True,
                timeout=5,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stderr, "")
            return {item["compare_variant"]: item for item in read_tsv(out)}

    def assert_rejected(self, item: dict[str, str], reason: str) -> None:
        self.assertEqual(item["passes_thresholds"], "false")
        self.assertEqual(item["recommended"], "false")
        self.assertEqual(item["selection_status"], "rejected")
        self.assertIn(reason, item["selection_reason"])
        self.assertNotIn("threshold_failed", item["selection_reason"])

    def test_report_sum_needs_every_group_and_a_finite_total(self) -> None:
        variants = {
            "default": ["", ""],
            "partial": ["3", ""],
            "bad": ["3", "invalid"],
            "nan": ["3", "NaN"],
            "infinite": ["inf", "0"],
            "overflow": ["1e308", "1e308"],
            "valid": ["3", "0"],
        }
        rows = self.summarize("report_count", variants, "--require-report-sum", "count>=3")
        for name in ("partial", "bad", "nan", "infinite", "overflow"):
            with self.subTest(name=name):
                self.assert_rejected(rows[name], "report_sum_requirement")
                self.assertEqual(rows[name]["required_report_sums_pass"], "false")
                self.assertEqual(rows[name]["failed_report_sum_requirements"], "report_count>=3")
                issue = "missing" if name in ("partial", "bad") else "nonfinite"
                self.assertEqual(rows[name]["required_report_sums"], f"report_count={issue}>=3")
        self.assertEqual(rows["valid"]["required_report_sums"], "report_count=3>=3")
        self.assertEqual(rows["valid"]["recommended"], "true")
        self.assertEqual(rows["default"]["required_report_sums_pass"], "true")
        self.assertEqual(rows["default"]["failed_report_sum_requirements"], "")

    def test_zero_report_sum_and_repeated_variant_gates(self) -> None:
        rows = self.summarize(
            "report_count",
            {"default": ["", ""], "missing": ["", ""], "zero": ["0"]},
            "--allow-incomplete-variants",
            "--include-all-numeric",
            "--require-report-sum",
            "count>=0",
            "--variant-require-report-sum",
            "missing:report_count>=0",
            "--variant-require-report-sum",
            "missing:count>=-1",
        )
        self.assert_rejected(rows["missing"], "report_sum_requirement")
        self.assertEqual(
            rows["missing"]["failed_report_sum_requirements"], "report_count>=0,report_count>=-1"
        )
        self.assertNotIn("report_count=0", rows["missing"]["required_report_sums"])
        self.assertEqual(rows["zero"]["required_report_sums"], "report_count=0>=0")
        self.assertEqual(rows["zero"]["recommended"], "true")

    def test_quality_requires_finite_paired_deltas(self) -> None:
        variants = {
            "default": ["0", "-1e308"],
            "missing": ["0", ""],
            "nan": ["0", "NaN"],
            "infinite": ["inf", "0"],
            "overflow": ["0", "1e308"],
            "valid": ["0", "0"],
        }
        rows = self.summarize("eval_full_transcript_recall", variants)
        for name in ("missing", "nan", "infinite", "overflow"):
            with self.subTest(name=name):
                self.assert_rejected(rows[name], "missing_or_nonfinite_quality_delta")
        self.assertEqual(rows["valid"]["recommended"], "true")

    def test_explicit_quality_without_any_measurements(self) -> None:
        metric = "eval_full_transcript_recall"
        rows = self.summarize(metric, {"default": [""], "test": [""]}, "--quality-metric", metric)
        self.assert_rejected(rows["test"], "missing_or_nonfinite_quality_delta")

    def test_optional_deltas_can_be_absent_but_not_nonfinite(self) -> None:
        for metric, reason in (
            ("eval_kmer_precision", "nonfinite_precision_delta"),
            ("eval_uncontained_contigs", "nonfinite_uncontained_delta"),
        ):
            with self.subTest(metric=metric):
                variants = {"default": ["0", "0"], "absent": ["", ""], "bad": ["0", "nan"]}
                rows = self.summarize(metric, variants)
                self.assert_rejected(rows["bad"], reason)
                self.assertEqual(rows["absent"]["recommended"], "true")

    def test_delta_limits_use_unrounded_extrema(self) -> None:
        for option, cap, field, limit, reason in (
            ("--quality-metric", "--max-quality-loss", "min", "-1", "quality_loss"),
            ("--precision-metric", "--max-precision-loss", "min", "-1", "precision_loss"),
            ("--uncontained-metric", "--max-uncontained-delta", "max", "1", "uncontained_increase"),
        ):
            with self.subTest(cap=cap):
                rows = self.summarize(
                    "report_count",
                    {"default": ["0"], "at": [limit], "over": [limit + ".000000000003"]},
                    "--metric", "report_count", option, "report_count", cap, "1",
                )
                self.assertEqual(rows["over"][f"{field}_delta_report_count"], limit)
                self.assert_rejected(rows["over"], reason)
                self.assertEqual(rows["at"]["recommended"], "true")

    def test_ratio_caps_require_every_included_pair(self) -> None:
        for metric, option, reason in (
            ("seconds", "--max-seconds-ratio", "seconds_ratio"),
            ("peak_rss_bytes", "--max-rss-ratio", "rss_ratio"),
        ):
            with self.subTest(metric=metric):
                variants = {
                    "default": ["1", "1e-308"],
                    "partial": ["0", ""],
                    "missing": ["", ""],
                    "nan": ["0", "nan"],
                    "overflow": ["0", "-1e308"],
                    "zero": ["0"],
                }
                rows = self.summarize(metric, variants, option, "1", "--allow-incomplete-variants")
                for name in ("partial", "missing", "nan", "overflow"):
                    self.assert_rejected(rows[name], f"missing_or_nonfinite_{reason}")
                self.assertEqual(rows["zero"][f"mean_ratio_{metric}"], "0")
                self.assertEqual(rows["zero"]["recommended"], "true")
                absent = self.summarize("other", {"default": ["1"], "test": ["1"]}, option, "1")
                self.assert_rejected(absent["test"], reason)

    def test_ratio_caps_apply_to_the_mean(self) -> None:
        for metric, option, reason in (
            ("seconds", "--max-seconds-ratio", "seconds_ratio"),
            ("peak_rss_bytes", "--max-rss-ratio", "rss_ratio"),
        ):
            with self.subTest(metric=metric):
                variants = {
                    "default": ["1", "2"],
                    "at_cap": ["0", "4"],
                    "over_cap": ["3", "0"],
                    "just_over": ["1.000000000006", "2"],
                }
                rows = self.summarize(metric, variants, option, "1")
                self.assertEqual(rows["at_cap"]["recommended"], "true")
                self.assertEqual(rows["at_cap"][f"mean_ratio_{metric}"], "1")
                self.assert_rejected(rows["over_cap"], reason)
                self.assertEqual(rows["over_cap"]["selection_reason"], reason)
                self.assertEqual(rows["just_over"][f"mean_ratio_{metric}"], "1")
                self.assert_rejected(rows["just_over"], reason)

    def test_unusable_baseline_ratio_only_blocks_enabled_cap(self) -> None:
        for denominator in ("", "0", "inf"):
            with self.subTest(denominator=denominator):
                variants = {"default": ["1", denominator], "test": ["1", "0"]}
                capped = self.summarize("seconds", variants, "--max-seconds-ratio", "1")
                self.assert_rejected(capped["test"], "seconds_ratio")
                uncapped = self.summarize("seconds", variants, "--max-seconds-ratio", "0")
                self.assertEqual(uncapped["test"]["recommended"], "true")

    def test_min_selection_delta_rejects_nonfinite_improvements(self) -> None:
        variants = {
            "default": ["1e308"],
            "bad": ["-1e308"],
            "nan": ["nan"],
            "missing": [""],
            "valid": ["0"],
        }
        rows = self.summarize(
            "eval_score",
            variants,
            "--selection-metric",
            "score",
            "--selection-metric-direction",
            "min",
            "--min-selection-delta",
            "1",
        )
        for name in ("bad", "nan", "missing"):
            with self.subTest(name=name):
                self.assert_rejected(rows[name], "selection_metric_delta")
        self.assertEqual(rows["valid"]["recommended"], "true")
        self.assertEqual(rows["default"]["passes_thresholds"], "true")

    def test_selection_rank_and_minimum_use_unrounded_deltas(self) -> None:
        for direction, sign in (("max", ""), ("min", "-")):
            variants = {"default": ["0"], "a": [sign + "0.9999999999997"], "z": [sign + "1"]}
            options = ("--selection-metric", "report_count", "--selection-metric-direction", direction)
            with self.subTest(direction=direction, minimum=None):
                rows = self.summarize("report_count", variants, *options)
                self.assertEqual(rows["a"]["selection_metric_mean_delta"], sign + "1")
                self.assertEqual(rows["a"]["selection_metric_improvement"], "1")
                self.assertEqual(rows["z"]["recommended"], "true")
                self.assertEqual(rows["a"]["selection_rank"], "2")
            with self.subTest(direction=direction, minimum=1):
                gated = self.summarize("report_count", variants, *options, "--min-selection-delta", "1")
                self.assert_rejected(gated["a"], "selection_metric_delta")
                self.assertEqual(gated["z"]["recommended"], "true")

    def test_speed_rank_and_tiebreak_use_unrounded_ratios(self) -> None:
        variants = {"default": ["1"], "a": ["1.000000000003"], "z": ["1"], "b": ["1"]}
        for options in ((), ("--selection-metric", "report_count")):
            with self.subTest(options=options):
                rows = self.summarize("seconds", variants, *options, report_count="0")
                self.assertEqual(rows["a"]["mean_ratio_seconds"], "1")
                self.assertEqual(rows["b"]["recommended"], "true")
                self.assertEqual(rows["z"]["selection_rank"], "2")
                self.assertEqual(rows["a"]["selection_rank"], "3")

    def test_optional_ranking_prefers_finite_evidence(self) -> None:
        for metric, value, options in (
            ("seconds", "-inf", []),
            ("eval_score", "inf", ["--selection-metric", "score"]),
        ):
            with self.subTest(metric=metric):
                variants = {"default": ["1"], "bad": [value], "valid": ["1"]}
                rows = self.summarize(metric, variants, *options)
                self.assertEqual(rows["bad"]["selection_status"], "passing_candidate")
                self.assertEqual(rows["valid"]["recommended"], "true")

    def test_infinite_denominator_cannot_produce_a_zero_selection_metric(self) -> None:
        rows = self.summarize(
            "eval_mean_transcript_coverage",
            {"default": ["1"], "invalid": ["inf"]},
            "--selection-metric",
            "full_interval_or_truth_contained_conversion_rate",
            "--selection-metric-direction",
            "min",
            "--min-selection-delta",
            "0",
            eval_full_interval_or_truth_contained_recall="0.5",
        )
        self.assert_rejected(rows["invalid"], "missing_or_nonfinite_selection_metric_delta")
        self.assertEqual(rows["invalid"]["selection_metric_improvement"], "")


class SummarizeCompareVariantsTest(unittest.TestCase):
    def test_variant_deltas_and_threshold_flags(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("7", "high", "0.90", "10.0", "1000", "0"),
                    row("7", "low", "0.88", "8.0", "700", "0"),
                    row("7", "tiny", "0.80", "6.0", "600", "2"),
                    row("11", "high", "1.00", "20.0", "2000", "0"),
                    row("11", "low", "0.98", "14.0", "1500", "0"),
                    row("11", "tiny", "0.90", "12.0", "1400", "1"),
                ],
            )
            out = root / "variant_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--baseline-variant",
                    "high",
                    "--max-quality-loss",
                    "0.03",
                    "--max-precision-loss",
                    "0",
                    "--max-uncontained-delta",
                    "0",
                ],
                check=True,
            )

            rows = {(item["tool"], item["compare_variant"]): item for item in read_tsv(out)}
            high = rows[("mintx_multimin", "high")]
            self.assertEqual(high["selection_rank"], "")
            self.assertEqual(high["recommended"], "false")
            self.assertEqual(high["selection_status"], "baseline_reference")

            low = rows[("mintx_multimin", "low")]
            self.assertEqual(low["passes_thresholds"], "true")
            self.assertEqual(low["selection_rank"], "1")
            self.assertEqual(low["recommended"], "true")
            self.assertEqual(low["selection_status"], "recommended")
            self.assertEqual(low["paired_groups"], "2")
            self.assertEqual(low["mean_delta_eval_full_interval_or_truth_contained_recall"], "-0.02")
            self.assertEqual(low["mean_ratio_seconds"], "0.75")
            self.assertEqual(low["mean_ratio_peak_rss_bytes"], "0.725")

            tiny = rows[("mintx_multimin", "tiny")]
            self.assertEqual(tiny["passes_thresholds"], "false")
            self.assertEqual(tiny["recommended"], "false")
            self.assertEqual(tiny["selection_status"], "rejected")
            self.assertIn("quality_loss", tiny["selection_reason"])
            self.assertIn("uncontained_increase", tiny["selection_reason"])
            self.assertEqual(tiny["max_delta_eval_uncontained_contigs"], "2")

    def test_auto_quality_metric_falls_back_to_remap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "real_read_summary.tsv"
            write_tsv(
                summary,
                [
                    remap_row("default", "0.50", "5.0"),
                    remap_row("compact", "0.49", "4.0"),
                ],
            )
            out = root / "variant_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--baseline-variant",
                    "default",
                    "--max-quality-loss",
                    "0.02",
                ],
                check=True,
            )

            rows = {(item["tool"], item["compare_variant"]): item for item in read_tsv(out)}
            compact = rows[("mintx_adaptive", "compact")]
            self.assertEqual(compact["quality_metric"], "remap_overall_alignment_rate")
            self.assertEqual(compact["passes_thresholds"], "true")
            self.assertEqual(compact["recommended"], "true")
            self.assertEqual(compact["mean_delta_remap_overall_alignment_rate"], "-0.01")

    def test_incomplete_variant_is_rejected_by_default(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("7", "high", "0.90", "10.0", "1000", "0"),
                    row("7", "subset", "0.91", "9.0", "900", "0"),
                    row("11", "high", "1.00", "20.0", "2000", "0"),
                ],
            )
            out = root / "variant_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--baseline-variant",
                    "high",
                ],
                check=True,
            )

            rows = {(item["tool"], item["compare_variant"]): item for item in read_tsv(out)}
            subset = rows[("mintx_multimin", "subset")]
            self.assertEqual(subset["expected_baseline_groups"], "2")
            self.assertEqual(subset["groups"], "1")
            self.assertEqual(subset["missing_variant_groups"], "1")
            self.assertEqual(subset["passes_thresholds"], "false")
            self.assertEqual(subset["recommended"], "false")
            self.assertIn("missing_variant_groups", subset["selection_reason"])

            out_allowed = root / "variant_summary_allowed.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out_allowed),
                    "--baseline-variant",
                    "high",
                    "--allow-incomplete-variants",
                ],
                check=True,
            )
            allowed_rows = {
                (item["tool"], item["compare_variant"]): item for item in read_tsv(out_allowed)
            }
            self.assertEqual(allowed_rows[("mintx_multimin", "subset")]["passes_thresholds"], "true")
            self.assertEqual(allowed_rows[("mintx_multimin", "subset")]["recommended"], "true")

    def test_report_sum_requirement_rejects_noop_variant(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("7", "base", "0.90", "10.0", "1000", "0", read_terminal_paths="0"),
                    row("7", "noop", "0.90", "9.0", "900", "0", read_terminal_paths="0"),
                    row("7", "active", "0.90", "9.5", "950", "0", read_terminal_paths="2"),
                    row("11", "base", "1.00", "20.0", "2000", "0", read_terminal_paths="0"),
                    row("11", "noop", "1.00", "19.0", "1900", "0", read_terminal_paths="0"),
                    row("11", "active", "1.00", "18.0", "1800", "0", read_terminal_paths="3"),
                ],
            )
            out = root / "variant_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--baseline-variant",
                    "base",
                    "--require-report-sum",
                    "component_path_read_terminal_extended_paths>=1",
                ],
                check=True,
            )

            rows = {(item["tool"], item["compare_variant"]): item for item in read_tsv(out)}
            active = rows[("mintx_multimin", "active")]
            self.assertEqual(active["passes_thresholds"], "true")
            self.assertEqual(active["recommended"], "true")
            self.assertEqual(
                active["required_report_sums"],
                "report_component_path_read_terminal_extended_paths=5>=1",
            )

            noop = rows[("mintx_multimin", "noop")]
            self.assertEqual(noop["passes_thresholds"], "false")
            self.assertEqual(noop["recommended"], "false")
            self.assertIn("report_sum_requirement", noop["selection_reason"])
            self.assertEqual(
                noop["failed_report_sum_requirements"],
                "report_component_path_read_terminal_extended_paths>=1",
            )

    def test_variant_report_sum_requirement_applies_only_to_named_variant(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("7", "base", "0.90", "10.0", "1000", "0"),
                    row("7", "bridge", "0.90", "9.0", "900", "0", boundary_patch_paths="2"),
                    row("7", "extend", "0.90", "8.0", "800", "0", read_terminal_paths="3"),
                    row("7", "bridge_noop", "0.90", "7.0", "700", "0"),
                ],
            )
            out = root / "variant_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--baseline-variant",
                    "base",
                    "--variant-require-report-sum",
                    "bridge:component_path_boundary_join_patch_paths>=1",
                    "--variant-require-report-sum",
                    "extend:component_path_read_terminal_extended_paths>=1",
                    "--variant-require-report-sum",
                    "bridge_noop:component_path_boundary_join_patch_paths>=1",
                ],
                check=True,
            )

            rows = {(item["tool"], item["compare_variant"]): item for item in read_tsv(out)}
            bridge = rows[("mintx_multimin", "bridge")]
            self.assertEqual(bridge["passes_thresholds"], "true")
            self.assertEqual(
                bridge["required_report_sums"],
                "report_component_path_boundary_join_patch_paths=2>=1",
            )
            self.assertEqual(bridge["failed_report_sum_requirements"], "")

            extend = rows[("mintx_multimin", "extend")]
            self.assertEqual(extend["passes_thresholds"], "true")
            self.assertEqual(
                extend["required_report_sums"],
                "report_component_path_read_terminal_extended_paths=3>=1",
            )
            self.assertEqual(extend["failed_report_sum_requirements"], "")

            bridge_noop = rows[("mintx_multimin", "bridge_noop")]
            self.assertEqual(bridge_noop["passes_thresholds"], "false")
            self.assertEqual(bridge_noop["recommended"], "false")
            self.assertIn("report_sum_requirement", bridge_noop["selection_reason"])
            self.assertEqual(
                bridge_noop["failed_report_sum_requirements"],
                "report_component_path_boundary_join_patch_paths>=1",
            )

    def test_selection_metric_ranks_passing_variants_by_partial_recovery_delta(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("7", "base", "0.90", "10.0", "1000", "4", interval75="0.70"),
                    row("7", "fast", "0.90", "8.0", "800", "3", interval75="0.71"),
                    row("7", "partial", "0.90", "9.0", "900", "1", interval75="0.75"),
                    row("11", "base", "0.90", "10.0", "1000", "4", interval75="0.70"),
                    row("11", "fast", "0.90", "8.0", "800", "3", interval75="0.71"),
                    row("11", "partial", "0.90", "9.0", "900", "1", interval75="0.76"),
                ],
            )
            default_out = root / "variant_summary_default.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(default_out),
                    "--baseline-variant",
                    "base",
                ],
                check=True,
            )
            default_rows = {
                (item["tool"], item["compare_variant"]): item for item in read_tsv(default_out)
            }
            self.assertEqual(default_rows[("mintx_multimin", "fast")]["recommended"], "true")

            selected_out = root / "variant_summary_selected.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(selected_out),
                    "--baseline-variant",
                    "base",
                    "--selection-metric",
                    "interval_covered_75_recall",
                ],
                check=True,
            )
            selected_rows = {
                (item["tool"], item["compare_variant"]): item for item in read_tsv(selected_out)
            }
            fast = selected_rows[("mintx_multimin", "fast")]
            partial = selected_rows[("mintx_multimin", "partial")]
            self.assertEqual(partial["recommended"], "true")
            self.assertEqual(partial["selection_rank"], "1")
            self.assertEqual(partial["selection_metric"], "eval_interval_covered_75_recall")
            self.assertEqual(partial["selection_metric_mean_delta"], "0.055")
            self.assertEqual(partial["selection_metric_improvement"], "0.055")
            self.assertEqual(partial["mean_delta_eval_interval_covered_75_recall"], "0.055")
            self.assertEqual(fast["recommended"], "false")
            self.assertEqual(fast["selection_status"], "passing_candidate")

            gated_out = root / "variant_summary_selected_gated.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(gated_out),
                    "--baseline-variant",
                    "base",
                    "--selection-metric",
                    "interval_covered_75_recall",
                    "--min-selection-delta",
                    "0.05",
                ],
                check=True,
            )
            gated_rows = {
                (item["tool"], item["compare_variant"]): item for item in read_tsv(gated_out)
            }
            gated_fast = gated_rows[("mintx_multimin", "fast")]
            gated_partial = gated_rows[("mintx_multimin", "partial")]
            self.assertEqual(gated_partial["recommended"], "true")
            self.assertEqual(gated_partial["selection_min_delta"], "0.05")
            self.assertEqual(gated_fast["passes_thresholds"], "false")
            self.assertEqual(gated_fast["recommended"], "false")
            self.assertEqual(gated_fast["selection_status"], "rejected")
            self.assertEqual(gated_fast["selection_metric_mean_delta"], "0.01")
            self.assertEqual(gated_fast["selection_metric_improvement"], "0.01")
            self.assertIn("selection_metric_delta", gated_fast["selection_reason"])

            lower_is_better_out = root / "variant_summary_selected_min_direction.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(lower_is_better_out),
                    "--baseline-variant",
                    "base",
                    "--selection-metric",
                    "uncontained_contigs",
                    "--selection-metric-direction",
                    "min",
                    "--min-selection-delta",
                    "2",
                ],
                check=True,
            )
            lower_is_better_rows = {
                (item["tool"], item["compare_variant"]): item
                for item in read_tsv(lower_is_better_out)
            }
            min_fast = lower_is_better_rows[("mintx_multimin", "fast")]
            min_partial = lower_is_better_rows[("mintx_multimin", "partial")]
            self.assertEqual(min_partial["recommended"], "true")
            self.assertEqual(min_partial["selection_metric_mean_delta"], "-3")
            self.assertEqual(min_partial["selection_metric_improvement"], "3")
            self.assertEqual(min_fast["passes_thresholds"], "false")
            self.assertEqual(min_fast["selection_metric_mean_delta"], "-1")
            self.assertEqual(min_fast["selection_metric_improvement"], "1")
            self.assertIn("selection_metric_delta", min_fast["selection_reason"])

    def test_selection_metric_can_use_partial_to_full_conversion_gap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row(
                        "7",
                        "base",
                        "0.40",
                        "10.0",
                        "1000",
                        "0",
                        mean_coverage="0.80",
                        full_kmer="0.50",
                        mean_kmer_coverage="0.90",
                    ),
                    row(
                        "7",
                        "fast",
                        "0.42",
                        "8.0",
                        "800",
                        "0",
                        mean_coverage="0.81",
                        full_kmer="0.52",
                        mean_kmer_coverage="0.91",
                    ),
                    row(
                        "7",
                        "closer",
                        "0.48",
                        "9.0",
                        "900",
                        "0",
                        mean_coverage="0.76",
                        full_kmer="0.64",
                        mean_kmer_coverage="0.88",
                    ),
                ],
            )
            out = root / "variant_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(out),
                    "--baseline-variant",
                    "base",
                    "--selection-metric",
                    "full_interval_or_truth_contained_coverage_gap",
                    "--selection-metric-direction",
                    "min",
                    "--min-selection-delta",
                    "0.05",
                ],
                check=True,
            )

            rows = {(item["tool"], item["compare_variant"]): item for item in read_tsv(out)}
            closer = rows[("mintx_multimin", "closer")]
            fast = rows[("mintx_multimin", "fast")]
            self.assertEqual(closer["recommended"], "true")
            self.assertEqual(closer["selection_rank"], "1")
            self.assertEqual(
                closer["selection_metric"],
                "eval_full_interval_or_truth_contained_coverage_gap",
            )
            self.assertEqual(closer["mean_eval_full_interval_or_truth_contained_coverage_gap"], "0.28")
            self.assertEqual(
                closer["mean_delta_eval_full_interval_or_truth_contained_coverage_gap"],
                "-0.12",
            )
            self.assertEqual(closer["selection_metric_improvement"], "0.12")
            self.assertEqual(fast["passes_thresholds"], "false")
            self.assertEqual(fast["selection_metric_improvement"], "0.01")
            self.assertIn("selection_metric_delta", fast["selection_reason"])
            self.assertEqual(
                closer["mean_eval_full_transcript_kmer_conversion_rate"],
                "0.727272727273",
            )


def row(
    seed: str,
    variant: str,
    recall: str,
    seconds: str,
    rss: str,
    uncontained: str,
    *,
    read_terminal_paths: str = "",
    boundary_patch_paths: str = "",
    boundary_rescued_paths: str = "",
    interval75: str = "",
    mean_coverage: str = "",
    full_kmer: str = "",
    mean_kmer_coverage: str = "",
) -> dict[str, str]:
    item = {
        "panel_id": "arabidopsis",
        "provider": "ensembl",
        "division": "plants",
        "species": "arabidopsis_thaliana",
        "scenario": "degraded",
        "seed": seed,
        "compare_variant": variant,
        "tool": "mintx_multimin",
        "status": "ok",
        "seconds": seconds,
        "peak_rss_bytes": rss,
        "eval_full_interval_or_truth_contained_recall": recall,
        "eval_kmer_precision": "1.0",
        "eval_uncontained_contigs": uncontained,
        "report_component_path_read_terminal_extended_paths": read_terminal_paths,
        "report_component_path_boundary_join_patch_paths": boundary_patch_paths,
        "report_component_path_boundary_join_nonconsolidating_rescued_paths": boundary_rescued_paths,
    }
    if interval75:
        item["eval_interval_covered_75_recall"] = interval75
    if mean_coverage:
        item["eval_mean_transcript_coverage"] = mean_coverage
    if full_kmer:
        item["eval_full_transcript_kmer_recall"] = full_kmer
    if mean_kmer_coverage:
        item["eval_mean_transcript_kmer_coverage"] = mean_kmer_coverage
    return item


def remap_row(variant: str, remap: str, seconds: str) -> dict[str, str]:
    return {
        "sample_id": "human",
        "provider": "gencode",
        "species": "human",
        "compare_variant": variant,
        "tool": "mintx_adaptive",
        "status": "ok",
        "seconds": seconds,
        "remap_overall_alignment_rate": remap,
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
