#!/usr/bin/env python3
"""Tests for summarize_mintx_report_sum_groups.py."""

from __future__ import annotations

import csv
import os
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_mintx_report_sum_groups.py")
DELTAS_SCRIPT = Path(__file__).with_name("summarize_mintx_run_deltas.py")


class SummarizeMintxReportSumGroupsTest(unittest.TestCase):
    def summarize(
        self, rows: list[dict[str, str]], *args: str, expected_exit: int = 0
    ) -> list[dict[str, str]]:
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "summary.tsv"
            out = Path(tmp) / "groups.tsv"
            write_tsv(summary, rows)
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    *args,
                    "--out",
                    str(out),
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, expected_exit, result.stderr)
            self.assertEqual(result.stdout, f"{out}\n")
            self.assertEqual(result.stderr, "")
            return read_tsv(out)

    def test_empty_metric_names_preserve_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "out.tsv"
            write_tsv(summary, [{"report_": "1", "report_count": "2"}])
            for args in (("--metric", ""), ("--metric", "count", "--metric=")):
                with self.subTest(args=args):
                    out.write_bytes(b"keep")
                    result = subprocess.run(
                        [
                            sys.executable, str(SCRIPT), "--summary", str(summary),
                            "--out", str(out), "--require-passing-group", *args,
                        ],
                        capture_output=True, text=True, timeout=5,
                    )
                    self.assertEqual(result.returncode, 2, result.stderr)
                    self.assertEqual(result.stdout, "")
                    self.assertIn("argument --metric: metric name must not be empty", result.stderr)
                    self.assertEqual(out.read_bytes(), b"keep")

    def test_metric_names_preserve_whitespace(self) -> None:
        rows = self.summarize(
            [{"report_": "1", "report_ ": "2", "report_ padded ": "3", "tag": ""}],
            "--metric", "report_", "--metric= ", "--metric", " padded ", "--filter", "tag=",
        )
        self.assertCountEqual(
            [(row["metric"], row["sum"]) for row in rows],
            [("report_", "1"), (" ", "2"), (" padded ", "3")],
        )

    def test_count_gate_requires_numeric_rows_and_a_finite_sum(self) -> None:
        for values, numeric, nonzero, total, passes in (
            (["2", "3"], "2", "2", "5", True),
            (["0"], "1", "0", "0", True),
            ([""], "0", "0", "0", False),
            (["bad"], "0", "0", "0", False),
            (["NaN"], "0", "0", "0", False),
            (["1e308", "1e308"], "2", "2", "inf", False),
            (["2", "", "bad", "NaN", "inf", "0"], "2", "1", "2", True),
        ):
            with self.subTest(values=values):
                [group] = self.summarize(
                    [{"report_count": value} for value in values],
                    "--metric",
                    "count",
                    "--require-passing-group",
                    expected_exit=0 if passes else 1,
                )
                self.assertEqual(group["passes_min_sum"], "true" if passes else "false")
                self.assertEqual(group["rows"], str(len(values)))
                self.assertEqual(group["numeric_rows"], numeric)
                self.assertEqual(group["nonzero_rows"], nonzero)
                self.assertEqual(group["sum"], total)

    def test_report_header_wins_even_for_zero_blank_or_invalid_cells(self) -> None:
        for args in (("--metric", "count", "--min-sum", "2"), ("--require-sum", "count>=2")):
            for value, numeric in (("0", "1"), ("", "0"), ("bad", "0")):
                with self.subTest(args=args, value=value):
                    [item] = self.summarize(
                        [{"report_count": value, "count": "3"}],
                        *args, "--require-passing-group", expected_exit=1,
                    )
                    self.assertEqual(item["metric"], "count")
                    self.assertEqual(item["metric_column"], "report_count")
                    self.assertEqual(item["numeric_rows"], numeric)
                    self.assertEqual(item["sum"], "0")
                    self.assertEqual(item["passes_min_sum"], "false")

    def test_explicit_report_column_and_bare_fallback(self) -> None:
        rows = self.summarize(
            [{"count": "2", "report_score": "3", "report_report_score": "0"}],
            "--metric", "count", "--min-sum", "2",
            "--require-sum", "report_score>=3", "--require-passing-group",
        )
        self.assertCountEqual(
            [(item["metric"], item["metric_column"], item["sum"]) for item in rows],
            [("count", "count", "2"), ("report_score", "report_score", "3")],
        )

    def test_only_the_report_prefix_qualifies_a_metric(self) -> None:
        for metric in ("eval_score", "summary_score"):
            column = f"report_{metric}"
            for args in (
                ("--metric", metric, "--min-sum", "3"),
                ("--require-sum", f"{metric}>=3"),
            ):
                with self.subTest(args=args):
                    [item] = self.summarize([{column: "3"}], *args, "--require-passing-group")
                    self.assertEqual((item["metric"], item["metric_column"]), (metric, column))
                    self.assertEqual(item["sum"], "3")

    def test_report_sum_matches_wide_summary_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary, out, replay = root / "summary.tsv", root / "groups.tsv", root / "replay.tsv"
            summary.write_text("seed\tcount\treport_count\n1\t0\t3\n")
            result = run_count_gate(out, summary)
            self.assertEqual(result.returncode, 0, result.stderr)
            [group] = read_tsv(out)
            self.assertEqual(group["metric"], "count")
            self.assertEqual(group["metric_column"], "report_count")
            self.assertEqual(group["sum"], "3")
            self.assertEqual(group["passes_min_sum"], "true")

            result = subprocess.run(
                [
                    sys.executable, str(DELTAS_SCRIPT),
                    "--base-summary", str(summary), "--new-summary", str(summary),
                    "--summary-key", "seed", "--summary-filter-groups", str(out),
                    "--require-new-report-sum", f"{group['metric']}>={group['min_sum']}",
                    "--out", str(replay),
                ],
                capture_output=True, text=True, timeout=5,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            [gate] = [
                item for item in read_tsv(replay)
                if item["row_type"] == "new_report_sum_requirement"
            ]
            self.assertEqual(
                (gate["metric"], gate["status"], gate["new"]), ("count", "ok", group["sum"])
            )

    def test_summary_files_must_resolve_the_same_report_column(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second, out = root / "first.tsv", root / "second.tsv", root / "groups.tsv"
            first.write_text("count\treport_count\n9\t1\n")
            second.write_text("report_count\n1\n")
            result = run_count_gate(out, first, second)
            self.assertEqual(result.returncode, 0, result.stderr)
            [item] = read_tsv(out)
            self.assertEqual((item["metric_column"], item["sum"]), ("report_count", "2"))

            second.write_text("count\n")
            for paths in ((first, second), (second, first)):
                with self.subTest(paths=paths):
                    out.write_bytes(b"keep")
                    result = run_count_gate(out, *paths)
                    self.assertEqual(result.returncode, 1)
                    self.assertEqual(result.stdout, "")
                    for detail in (str(first), str(second), "report_count"):
                        self.assertIn(detail, result.stderr)
                    self.assertEqual(out.read_bytes(), b"keep")

    def test_min_sum_round_trips_without_changing_gate_status(self) -> None:
        for score, minimum, expected_exit in (
            ("1000000000000", "1000000000001", 1),
            ("1", "1.000000000002", 1),
            ("-1.000000000002", "-1.000000000002", 0),
        ):
            rows = [{"report_score": score}]
            for args in (
                ("--metric", "score", "--min-sum", minimum),
                ("--require-sum", f"score>={minimum}"),
            ):
                with self.subTest(args=args):
                    [group] = self.summarize(
                        rows, *args, "--require-passing-group", expected_exit=expected_exit
                    )
                    self.assertEqual(float(group["min_sum"]), float(minimum))
                    self.assertEqual(
                        group["passes_min_sum"], "false" if expected_exit else "true"
                    )
                    [replay] = self.summarize(
                        rows, "--require-sum", f"score>={group['min_sum']}",
                        "--require-passing-group", expected_exit=expected_exit,
                    )
                    self.assertEqual(replay["passes_min_sum"], group["passes_min_sum"])

    def test_ordinary_min_sums_stay_compact(self) -> None:
        report = self.summarize(
            [{"report_score": "3", "report_count": "4"}],
            "--metric", "score", "--min-sum", "2.5000", "--require-sum", "count>=4.0",
        )
        self.assertEqual(
            {r["metric"]: r["min_sum"] for r in report}, {"score": "2.5", "count": "4"}
        )

    def test_rank_uses_unrounded_sums_for_passing_and_failing_groups(self) -> None:
        rows = [
            {"batch": "a", "report_count": "1000000000001"},
            {"batch": "z", "report_count": "1000000000002"},
        ]
        for minimum, passes in (("0", "true"), ("1000000000003", "false")):
            with self.subTest(minimum=minimum):
                report = self.summarize(
                    rows, "--metric", "count", "--group-by", "batch", "--min-sum", minimum
                )
                self.assertEqual(
                    [(r["group"], r["sum"], r["passes_min_sum"]) for r in report],
                    [("batch=z", "1e+12", passes), ("batch=a", "1e+12", passes)],
                )

    def test_grouped_float_sums_rank_before_metric_and_group_names(self) -> None:
        rows = [
            {"batch": "z", "alpha": "0.5", "report_zeta": "0.75"},
            {"batch": "z", "alpha": "0.5", "report_zeta": "0.2500000000005"},
            {"batch": "a", "alpha": "1", "report_zeta": "1"},
        ]
        report = self.summarize(
            rows, "--metric", "zeta", "--metric", "alpha", "--group-by", "batch",
            "--min-sum", "1.0000000000005", "--passing-only",
        )
        self.assertEqual(
            [(r["metric"], r["group"], r["sum"]) for r in report],
            [
                ("zeta", "batch=z", "1"),
                ("alpha", "batch=a", "1"),
                ("alpha", "batch=z", "1"),
                ("zeta", "batch=a", "1"),
            ],
        )

    def test_rank_keeps_passes_first_stable_ties_and_overflow_last(self) -> None:
        report = self.summarize(
            [
                {"small": "-1", "large": "2", "missing": "", "overflow": "1e308"},
                {"small": "", "large": "bad", "missing": "NaN", "overflow": "1e308"},
            ],
            "--metric", "overflow", "--metric", "missing", "--metric", "small",
            "--require-sum", "large>=4", "--require-sum", "large>=3", "--require-sum", "small>=-1",
        )
        self.assertEqual(
            [(r["metric"], r["min_sum"], r["sum"]) for r in report],
            [
                ("small", "-1", "-1"),
                ("large", "4", "2"),
                ("large", "3", "2"),
                ("missing", "0", "0"),
                ("small", "0", "-1"),
                ("overflow", "0", "inf"),
            ],
        )

    def test_filtered_groups_need_valid_sums_for_every_metric(self) -> None:
        rows = [
            {"batch": "missing", "report_count": "2", "report_extra": ""},
            {"batch": "overflow", "report_count": "1", "report_extra": "1e308"},
            {"batch": "overflow", "report_count": "1", "report_extra": "1e308"},
            {"batch": "zero", "report_count": "0", "report_extra": "0"},
        ]
        args = ("--metric", "count", "--group-by", "batch", "--require-sum", "extra>=-1")
        passing = self.summarize(rows, *args, "--passing-only", "--require-passing-group")
        self.assertEqual(
            [(item["group"], item["metric"]) for item in passing],
            [("batch=zero", "count"), ("batch=zero", "extra")],
        )

        for flags, expected_exit in (((), 0), (("--require-passing-group",), 1)):
            with self.subTest(flags=flags):
                report = self.summarize(
                    rows, *args, "--filter", "batch=missing", *flags, expected_exit=expected_exit
                )
                self.assertEqual(
                    {item["metric"]: item["passes_min_sum"] for item in report},
                    {"count": "true", "extra": "false"},
                )

    def test_group_by_rejects_equals_before_writing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "out.tsv"
            summary.write_text("tag\ttag=kind\tcount\nother\tblue\t1\nkind=blue\tred\t9\n")
            for options, existing in (
                (("--group-by", "tag=kind"), False),
                (("--group-by", "tag", "--group-by=tag=kind"), True),
            ):
                with self.subTest(options=options):
                    if existing:
                        out.write_bytes(b"keep me")
                    result = subprocess.run(
                        [
                            sys.executable, str(SCRIPT), "--summary", str(summary),
                            "--metric", "count", "--out", str(out), *options,
                        ],
                        capture_output=True,
                        text=True,
                        timeout=5,
                    )
                    self.assertEqual(result.returncode, 2, result.stderr)
                    self.assertEqual(result.stdout, "")
                    self.assertIn("argument --group-by:", result.stderr)
                    self.assertIn("tag=kind", result.stderr)
                    if existing:
                        self.assertEqual(out.read_bytes(), b"keep me")
                    else:
                        self.assertFalse(out.exists())

    def test_summary_filters_round_trip(self) -> None:
        tags = [
            "two words", "sample's", '"quoted"', "a\tb", r"a\b", "a\rb", "$tag", "*?[ab]",
            "kind=blue", " kind='blue' ",
        ]
        groups = self.summarize(
            [{"tag": tag, "tag=kind": "blue", "other key": "Y", "count": "1"} for tag in tags],
            "--metric", "count", "--group-by", "tag", "--group-by", "other key",
        )
        option = "--variant-delta-summary-filter"
        for tag, group in zip(sorted(tags), groups, strict=True):
            with self.subTest(tag=tag):
                self.assertEqual(group["group"], f"tag={tag},other key=Y")
                expected = [option, f"tag={tag}", option, "other key=Y"]
                self.assertEqual(shlex.split(group["summary_filters"]), expected)
                self.assertEqual(group["summary_filters"], shlex.join(expected))

    def test_identical_display_labels_do_not_merge_group_gates(self) -> None:
        rows = [
            {"a": "X", "b": "Y,b=Z", "count": "0", "extra": "2"},
            {"a": "X,b=Y", "b": "Z", "count": "12", "extra": "0"},
        ]
        args = (
            "--group-by", "a", "--group-by", "b",
            "--require-sum", "count>=10", "--require-passing-group",
        )
        label = "a=X,b=Y,b=Z"
        [passing] = self.summarize(rows, *args, "--passing-only")
        self.assertEqual(passing["sum"], "12")
        self.assertEqual(
            passing["summary_filters"],
            "--variant-delta-summary-filter a=X,b=Y --variant-delta-summary-filter b=Z",
        )
        report = self.summarize(rows, *args)
        self.assertEqual([(r["group"], r["sum"]) for r in report], [(label, "12"), (label, "0")])
        split = self.summarize(
            rows, *args, "--require-sum", "extra>=1", "--passing-only", expected_exit=1
        )
        self.assertEqual(split, [])

    def test_bom_quoted_fields_blank_cells_and_empty_lines(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "summary.tsv"
            out = Path(tmp) / "groups.tsv"
            summary.write_bytes(
                b'\xef\xbb\xbf"count"\tnote\r\n\r\n"2"\t"tab\t""quote""\r\nnewline"\r\n\r\n\t\r\n'
            )
            result = run_count_gate(out, summary)
            self.assertEqual(result.returncode, 0, result.stderr)
            [group] = read_tsv(out)
            self.assertEqual((group["rows"], group["numeric_rows"], group["sum"]), ("2", "1", "2"))
            self.assertEqual(group["summary_filters"], "")

    def test_invalid_summaries_fail_before_writing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            good = root / "good.tsv"
            good.write_bytes(b"count\n42\n")
            out = root / "groups.tsv"
            (root / "directory").mkdir()
            os.mkfifo(root / "fifo")
            (root / "loop").symlink_to("loop")
            cases = {
                "empty": b"",
                "duplicate": b"count\tcount\n0\t42\n",
                "blank": b"count\t\n42\t0\n",
                "whitespace": b"count\t  \n42\t0\n",
                "reserved": b"count\t_source_path\n42\tfake\n",
                "short": b"count\tnote\n42\n",
                "quoted_empty": b'count\tnote\n42\ta\n""\n',
                "long": b"count\n42\textra\n",
                "quoting": b'count\tnote\n42\t"unclosed\n',
                "encoding": b"count\n\xff\n",
                "wrong_metric": b"other\n42\n",
            }
            for name, data in cases.items():
                (root / name).write_bytes(data)
            for name in [*cases, "missing", "directory", "fifo", "loop"]:
                with self.subTest(name=name):
                    bad = root / name
                    out.write_bytes(b"keep me")
                    result = run_count_gate(out, good, bad)
                    self.assertNotEqual(result.returncode, 0)
                    self.assertEqual(result.stdout, "")
                    self.assertIn(str(bad), result.stderr)
                    self.assertEqual(len(result.stderr.splitlines()), 1, result.stderr)
                    self.assertEqual(out.read_bytes(), b"keep me")

    def test_out_cannot_overwrite_any_summary_even_when_gate_fails(self) -> None:
        for kind in ("same", "symlink", "hardlink"):
            with self.subTest(kind=kind), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                other = root / "other.tsv"
                summary = root / "summary.tsv"
                other.write_bytes(b"report_count\n0\n")
                summary.write_bytes(b"report_count\n1\n")
                out = root / "out.tsv"
                if kind == "same":
                    out = summary
                elif kind == "symlink":
                    out.symlink_to(summary)
                else:
                    out.hardlink_to(summary)
                original = out.lstat()

                result = run_count_gate(out, other, summary)

                self.assertEqual(summary.read_bytes(), b"report_count\n1\n")
                self.assertEqual(other.read_bytes(), b"report_count\n0\n")
                self.assertEqual(out.lstat().st_ino, original.st_ino)
                self.assertTrue(out.samefile(summary))
                self.assertEqual(out.is_symlink(), kind == "symlink")
                self.assertNotEqual(result.returncode, 0)
                self.assertEqual(result.stdout, "")
                self.assertEqual(
                    result.stderr.strip(), f"--out {out} conflicts with input file {summary}"
                )

    def test_repeated_summary_cannot_satisfy_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            summary.write_bytes(b"report_count\n1\n")
            symlink = root / "symlink.tsv"
            hardlink = root / "hardlink.tsv"
            symlink.symlink_to(summary)
            hardlink.hardlink_to(summary)

            spellings = (summary, symlink, hardlink, f"{root}/./summary.tsv")
            for index, first in enumerate(spellings):
                with self.subTest(first=first):
                    out = root / f"groups-{index}.tsv"
                    result = run_count_gate(out, first, summary)

                    self.assertEqual(result.returncode, 1, result.stderr)
                    self.assertEqual(result.stdout, f"{out}\n")
                    self.assertEqual(result.stderr, "")
                    [group] = read_tsv(out)
                    self.assertEqual(group["sum"], "1")
                    self.assertEqual(group["rows"], "1")
                    self.assertEqual(group["numeric_rows"], "1")
                    self.assertEqual(group["nonzero_rows"], "1")
                    self.assertEqual(group["passes_min_sum"], "false")
                    self.assertEqual(group["source_paths"], str(first))

    def test_identical_files_and_repeated_rows_are_additive(self) -> None:
        for data, expected in ((b"report_count\n1\n", "2"), (b"report_count\n1\n1\n", "4")):
            with self.subTest(expected=expected), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                first = root / "a.tsv"
                second = root / "b.tsv"
                first.write_bytes(data)
                second.write_bytes(data)
                out = root / "groups.tsv"

                result = run_count_gate(out, second, first)

                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout, f"{out}\n")
                self.assertEqual(result.stderr, "")
                [group] = read_tsv(out)
                self.assertEqual(group["sum"], expected)
                self.assertEqual(group["rows"], expected)
                self.assertEqual(group["passes_min_sum"], "true")
                self.assertEqual(group["source_paths"], f"{first},{second}")

    def test_groups_report_sums_and_filter_hints(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("arabidopsis", "degraded", "base", "0"),
                    row("arabidopsis", "degraded", "guarded", "2"),
                    row("arabidopsis", "fresh", "guarded", "0"),
                    row("yeast", "degraded", "guarded", "1"),
                    row("yeast", "degraded", "other", "9"),
                ],
            )

            out = root / "report_groups.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--filter",
                    "tool=mintx",
                    "--filter",
                    "compare_variant=guarded",
                    "--group-by",
                    "scenario",
                    "--group-by",
                    "species",
                    "--metric",
                    "component_path_exact_delete_pruned_paths",
                    "--min-sum",
                    "1",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(
                [item["group"] for item in rows],
                [
                    "scenario=degraded,species=arabidopsis",
                    "scenario=degraded,species=yeast",
                    "scenario=fresh,species=arabidopsis",
                ],
            )
            first = rows[0]
            self.assertEqual(
                first["metric_column"],
                "report_component_path_exact_delete_pruned_paths",
            )
            self.assertEqual(first["min_sum"], "1")
            self.assertEqual(first["passes_min_sum"], "true")
            self.assertEqual(first["rows"], "1")
            self.assertEqual(first["numeric_rows"], "1")
            self.assertEqual(first["nonzero_rows"], "1")
            self.assertEqual(first["sum"], "2")
            self.assertEqual(
                first["summary_filters"],
                "--variant-delta-summary-filter scenario=degraded "
                "--variant-delta-summary-filter species=arabidopsis",
            )
            self.assertEqual(rows[2]["passes_min_sum"], "false")

    def test_passing_only_and_prefixed_metric(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("arabidopsis", "degraded", "guarded", "0"),
                    row("yeast", "degraded", "guarded", "3"),
                ],
            )

            out = root / "passing.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--filter",
                    "compare_variant=guarded",
                    "--group-by",
                    "species",
                    "--metric",
                    "report_component_path_exact_delete_pruned_paths",
                    "--min-sum",
                    "1",
                    "--passing-only",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["group"], "species=yeast")
            self.assertEqual(rows[0]["sum"], "3")

    def test_passing_only_requires_all_metrics_for_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    {
                        **row("arabidopsis", "degraded", "guarded", "2"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "0",
                    },
                    {
                        **row("yeast", "degraded", "guarded", "2"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "3",
                    },
                ],
            )

            out = root / "passing_requirements.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--filter",
                    "compare_variant=guarded",
                    "--group-by",
                    "species",
                    "--require-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-sum",
                    "component_path_exact_delete_prune_tier_protected_paths>=1",
                    "--passing-only",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(
                {(item["group"], item["metric"]) for item in rows},
                {
                    ("species=yeast", "component_path_exact_delete_pruned_paths"),
                    (
                        "species=yeast",
                        "component_path_exact_delete_prune_tier_protected_paths",
                    ),
                },
            )

    def test_require_sum_accepts_multiple_metrics(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    {
                        **row("arabidopsis", "degraded", "guarded", "2"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "1",
                    },
                    {
                        **row("yeast", "degraded", "guarded", "0"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "4",
                    },
                ],
            )

            out = root / "requirements.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--filter",
                    "compare_variant=guarded",
                    "--group-by",
                    "species",
                    "--require-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-sum",
                    "component_path_exact_delete_prune_tier_protected_paths>=2",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {(item["group"], item["metric"]): item for item in read_tsv(out)}
            pruned = rows[("species=arabidopsis", "component_path_exact_delete_pruned_paths")]
            self.assertEqual(pruned["passes_min_sum"], "true")
            self.assertEqual(pruned["min_sum"], "1")
            tier = rows[
                (
                    "species=arabidopsis",
                    "component_path_exact_delete_prune_tier_protected_paths",
                )
            ]
            self.assertEqual(tier["passes_min_sum"], "false")
            self.assertEqual(tier["sum"], "1")

    def test_require_passing_group_checks_all_metrics_per_group(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    {
                        **row("arabidopsis", "degraded", "guarded", "2"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "3",
                    },
                    {
                        **row("yeast", "degraded", "guarded", "2"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "0",
                    },
                ],
            )

            out = root / "passing_group.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--filter",
                    "compare_variant=guarded",
                    "--group-by",
                    "species",
                    "--require-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-sum",
                    "component_path_exact_delete_prune_tier_protected_paths>=1",
                    "--require-passing-group",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 4)
            self.assertEqual(rows[0]["group"], "species=arabidopsis")

    def test_require_passing_group_fails_when_no_group_passes_every_metric(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    {
                        **row("arabidopsis", "degraded", "guarded", "2"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "0",
                    },
                    {
                        **row("yeast", "degraded", "guarded", "0"),
                        "report_component_path_exact_delete_prune_tier_protected_paths": "2",
                    },
                ],
            )

            out = root / "no_passing_group.tsv"
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--filter",
                    "compare_variant=guarded",
                    "--group-by",
                    "species",
                    "--require-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-sum",
                    "component_path_exact_delete_prune_tier_protected_paths>=1",
                    "--require-passing-group",
                    "--out",
                    str(out),
                ],
                check=False,
            )

            self.assertEqual(result.returncode, 1)
            rows = read_tsv(out)
            self.assertEqual(len(rows), 4)
            self.assertIn("false", {row["passes_min_sum"] for row in rows})


def run_count_gate(out: Path, *summaries: Path | str) -> subprocess.CompletedProcess[str]:
    command = [sys.executable, str(SCRIPT)]
    for summary in summaries:
        command.extend(["--summary", str(summary)])
    return subprocess.run(
        [*command, "--require-sum", "count>=2", "--require-passing-group", "--out", str(out)],
        capture_output=True,
        text=True,
        timeout=5,
    )


def row(species: str, scenario: str, variant: str, pruned: str) -> dict[str, str]:
    return {
        "species": species,
        "scenario": scenario,
        "seed": "1",
        "compare_variant": variant,
        "tool": "mintx",
        "status": "ok",
        "report_component_path_exact_delete_pruned_paths": pruned,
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
