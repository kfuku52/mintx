#!/usr/bin/env python3
"""Tests for summarize_compare_variant_delta_groups.py."""

from __future__ import annotations

import csv
import errno
import os
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if __package__:
    from . import summarize_compare_variant_delta_groups as groups
    from .mintx_metrics import write_report_tsv
else:
    import summarize_compare_variant_delta_groups as groups
    from mintx_metrics import write_report_tsv


SCRIPT = Path(__file__).with_name("summarize_compare_variant_delta_groups.py")
DELTAS_SCRIPT = Path(__file__).with_name("summarize_mintx_run_deltas.py")
COUNT_HEADER = "compare_variant\tseed\tcount\n"
COUNT_TSV = COUNT_HEADER + "base\t1\t0\nguarded\t1\t1\n"
COUNT_GATE = ("--require-report-sum", "count>=1")


class SummarizeCompareVariantDeltaGroupsTest(unittest.TestCase):
    def test_repeated_summary_uses_first_path_once(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary, out = root / "input.tsv", root / "out.tsv"
            summary.write_text(COUNT_TSV)
            symlink, hardlink = root / "symlink.tsv", root / "hardlink.tsv"
            symlink.symlink_to(summary)
            os.link(summary, hardlink)

            for first in (summary, symlink, hardlink):
                with self.subTest(first=first):
                    result = run_summary(
                        first, out, "--summary", str(summary), *COUNT_GATE,
                        "--require-passing-group",
                    )
                    self.assertEqual(result.returncode, 0, result.stderr)
                    (item,) = read_tsv(out)
                    self.assertEqual(item["source_paths"], str(first))
                    self.assertEqual(item["paired_rows"], "1")
                    self.assertEqual(item["candidate_sum"], "1")

    def test_independent_summaries_count_each_pair_once(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second, out = root / "a.tsv", root / "b.tsv", root / "out.tsv"
            first.write_text(COUNT_TSV)
            second.write_text(COUNT_HEADER + "base\t2\t0\nguarded\t2\t3\n")
            result = run_summary(
                first, out, "--summary", str(second), "--summary", str(first),
                "--require-report-sum", "count>=5", "--require-passing-group",
            )
            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stderr, "")
            (item,) = read_tsv(out)
            self.assertEqual(item["source_paths"], f"{first},{second}")
            self.assertEqual(item["paired_rows"], "2")
            self.assertEqual(item["candidate_sum"], "4")
            self.assertEqual(item["passes_requirement"], "false")

    def test_distinct_summaries_still_reject_duplicate_pairs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second, out = root / "a.tsv", root / "b.tsv", root / "out.tsv"
            first.write_text(COUNT_TSV)
            for data in (COUNT_TSV, COUNT_HEADER + "guarded\t1\t2\n"):
                with self.subTest(data=data):
                    second.write_text(data)
                    result = run_summary(first, out, "--summary", str(second), *COUNT_GATE)
                    self.assertEqual(result.returncode, 1)
                    self.assertEqual(result.stderr, "duplicate pair key: seed=1\n")
                    self.assertFalse(out.exists())

    def test_missing_summary_preserves_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, missing, out = root / "a.tsv", root / "missing.tsv", root / "out.tsv"
            first.write_text(COUNT_TSV)
            out.write_bytes(b"keep")
            result = run_summary(first, out, "--summary", str(missing), *COUNT_GATE)
            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stderr, f"{missing}: {os.strerror(errno.ENOENT)}\n")
            self.assertEqual(out.read_bytes(), b"keep")

    def test_out_cannot_alias_any_summary(self) -> None:
        for name in ("first", "second", "symlink", "hardlink"):
            with self.subTest(out=name), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                first, second, out = root / "first", root / "second", root / name
                first.write_text(COUNT_HEADER + "base\t1\t0\n")
                second.write_text(COUNT_HEADER + "guarded\t1\t1\n")
                original = first.read_bytes(), second.read_bytes()
                (root / "symlink").symlink_to(second)
                (root / "hardlink").hardlink_to(second)
                result = run_summary(first, out, "--summary", str(second), *COUNT_GATE)
                source = first if out == first else second
                self.assertEqual(result.returncode, 1)
                self.assertEqual(result.stderr, f"--out {out} conflicts with input file {source}\n")
                self.assertEqual((first.read_bytes(), second.read_bytes()), original)

    def test_invalid_summary_preserves_output(self) -> None:
        header = COUNT_HEADER.encode()
        cases = [
            (b"compare_variant\tseed\n", "report metric column not found"),
            (header.rstrip() + b"\tcount\nguarded\t1\t0\t1\n", "duplicate header 'count'"),
            (header.rstrip() + b"\t_source_path\n", "reserved header '_source_path'"),
            (header + b"unused\t1\n", "line 2: expected 3 columns, got 2"),
            (header + b"unused\t1\t1\textra\n", "line 2: expected 3 columns, got 4"),
            (header + b'base\t1\t"0', "invalid TSV"),
            (header + b"base\t1\t\xff\n", "invalid UTF-8"),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second, out = root / "first.tsv", root / "second.tsv", root / "out.tsv"
            first.write_text(COUNT_HEADER + "base\t1\t0\n")
            for data, diagnostic in cases:
                with self.subTest(diagnostic=diagnostic):
                    second.write_bytes(data)
                    out.write_bytes(b"keep")
                    result = run_summary(first, out, "--summary", str(second), *COUNT_GATE)
                    self.assertEqual(result.returncode, 1)
                    self.assertTrue(result.stderr.startswith(f"{second}: "), result.stderr)
                    self.assertIn(diagnostic, result.stderr)
                    self.assertEqual(out.read_bytes(), b"keep")

    def test_late_render_error_preserves_output(self) -> None:
        for bad_row in ({"group": "abc\udcff"}, {"extra": "unexpected"}):
            for name in ("missing", "missing/out", "existing", "symlink", "hardlink"):
                with self.subTest(row=bad_row, out=name), tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    target, out = root / "existing", root / name
                    target.write_bytes(b"keep")
                    (root / "symlink").symlink_to(target)
                    (root / "hardlink").hardlink_to(target)

                    with self.assertRaises(SystemExit) as error:
                        groups.write_tsv(out, [{"group": "valid"}, bad_row])

                    self.assertIn(f"--out {out}: ", str(error.exception))
                    self.assertFalse((root / "missing").exists())
                    self.assertEqual(target.read_bytes(), b"keep")
                    self.assertTrue((root / "symlink").is_symlink())
                    self.assertTrue((root / "hardlink").samefile(target))

    def test_report_bytes_preserve_field_newlines_and_record_separators(self) -> None:
        rows = [{"group": "a\rb", "source_paths": 'é\t"c"\r\nd'}]
        header = "\t".join(groups.FIELDNAMES).encode()
        tabs = b"\t" * (len(groups.FIELDNAMES) - 1)
        record = b'"a\rb"' + tabs + '"é\t""c""\r\nd"'.encode()
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "report.tsv"
            groups.write_tsv(out, rows)
            self.assertEqual(out.read_bytes(), header + b"\n" + record + b"\n")
            write_report_tsv(out, groups.FIELDNAMES, rows)
            self.assertEqual(out.read_bytes(), header + b"\r\n" + record + b"\r\n")

    def test_fifo_paths_fail_without_blocking(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "out.tsv"
            summary.write_text(COUNT_TSV)
            out.write_bytes(b"keep")
            fifo, link = Path(tmp) / "fifo", Path(tmp) / "link"
            os.mkfifo(fifo)
            link.symlink_to(fifo)
            for src, dst in [(fifo, out), (summary, fifo), (summary, link)]:
                with self.subTest(src=src, dst=dst):
                    result = run_summary(src, dst, *COUNT_GATE)
                    label = str(src) if src == fifo else f"--out {dst}"
                    self.assertEqual(result.returncode, 1)
                    self.assertEqual(result.stderr, f"{label}: not a regular file\n")
                    self.assertEqual(out.read_bytes(), b"keep")

    def test_missing_component_cannot_hide_dangling_output_symlink(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "summary.tsv"
            summary.write_text(COUNT_TSV)
            link = root / "p" / "out"
            link.parent.mkdir()
            link.symlink_to("../absent")
            out = root / "new" / ".." / "p" / "out"

            result = run_summary(summary, out, *COUNT_GATE)

            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stderr, f"--out {out}: not a regular file\n")
            self.assertTrue(link.is_symlink())
            self.assertFalse((root / "absent").exists())

    def test_bom_and_regular_file_symlinks(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary, out = root / "summary.tsv", root / "out.tsv"
            (root / "input").write_text(COUNT_TSV, encoding="utf-8-sig")
            summary.symlink_to(root / "input")
            (root / "output").touch()
            out.symlink_to(root / "output")
            result = run_summary(summary, out, *COUNT_GATE, "--require-passing-group")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(out.is_symlink())
            (item,) = read_tsv(root / "output")
            self.assertEqual(item["source_paths"], str(summary))
            self.assertEqual(item["candidate_sum"], "1")
            self.assertEqual(item["summary_filters"], "")

    def test_group_by_rejects_equals_before_writing(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "out.tsv"
            summary.write_text(
                "compare_variant\tseed\ttag\ttag=kind\tcount\n"
                "base\t1\tother\tblue\t0\n"
                "guarded\t1\tother\tblue\t1\n"
            )
            for options, existing in (
                (("--group-by", "tag=kind"), False),
                (("--group-by", "tag", "--group-by=tag=kind"), True),
            ):
                with self.subTest(options=options):
                    if existing:
                        out.write_bytes(b"keep me")
                    result = run_summary(summary, out, *COUNT_GATE, *options)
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
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "out.tsv"
            write_tsv(
                summary,
                [
                    {
                        "tag": tag,
                        "tag=kind": "blue",
                        "other key": "Y",
                        "compare_variant": variant,
                        "seed": "1",
                        "count": "1",
                    }
                    for tag in tags
                    for variant in ("base", "guarded")
                ],
            )
            result = run_summary(
                summary, out, *COUNT_GATE, "--group-by", "tag", "--group-by", "other key",
                "--pair-key", "tag=kind",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            groups = read_tsv(out)

        option = "--variant-delta-summary-filter"
        for tag, group in zip(sorted(tags), groups, strict=True):
            with self.subTest(tag=tag):
                self.assertEqual(group["group"], f"tag={tag},other key=Y")
                expected = [option, f"tag={tag}", option, "other key=Y"]
                self.assertEqual(shlex.split(group["summary_filters"]), expected)
                self.assertEqual(group["summary_filters"], shlex.join(expected))

    def test_passing_flags_distinguish_groups_with_the_same_display_name(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "summary.tsv"
            out = Path(tmp) / "out.tsv"
            write_tsv(
                summary,
                [
                    {
                        "a": a,
                        "b": b,
                        "seed": "1",
                        "compare_variant": variant,
                        "eval_loss": loss,
                        "report_count": "1",
                    }
                    for a, b, variant, loss in [
                        ("X,b=Y", "Z", "base", "2"),
                        ("X,b=Y", "Z", "guarded", "1"),
                        ("X", "Y,b=Z", "base", "2"),
                        ("X", "Y,b=Z", "guarded", "3"),
                    ]
                ],
            )
            options = [
                "--group-by", "a",
                "--group-by", "b",
                "--require-eval-sum-delta", "loss<=0",
                "--require-report-sum", "count>=1",
                "--require-passing-group",
            ]
            passing = "--variant-delta-summary-filter a=X,b=Y --variant-delta-summary-filter b=Z"
            failing = "--variant-delta-summary-filter a=X --variant-delta-summary-filter b=Y,b=Z"
            ranked = [
                ("eval", passing),
                ("report", failing),
                ("report", passing),
                ("eval", failing),
            ]
            for passing_only in (False, True):
                with self.subTest(passing_only=passing_only):
                    flags = ["--passing-only"] if passing_only else []
                    result = run_summary(summary, out, *options, *flags)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    rows = read_tsv(out)
                    self.assertEqual({item["group"] for item in rows}, {"a=X,b=Y,b=Z"})
                    self.assertEqual(
                        [(item["source"], item["summary_filters"]) for item in rows],
                        [("eval", passing), ("report", passing)] if passing_only else ranked,
                    )

    def test_index_rows_reports_empty_key_without_source_path(self) -> None:
        with self.assertRaises(SystemExit) as error:
            groups.index_rows([{"id": ""}], ["id"])
        self.assertEqual(error.exception.code, "selected row missing key columns: id")

    def test_matching_empty_pair_components_cannot_pass(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "out.tsv"
            summary.write_text(
                "compare_variant\tseed\ttag\tcount\n"
                "base\t\tb\t4\n"
                "guarded\t\tb\t5\n"
            )
            result = run_summary(
                summary, out, "--pair-key", "tag", *COUNT_GATE, "--require-passing-group"
            )
            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stdout, "")
            self.assertEqual(result.stderr, f"{summary}: baseline row missing key columns: seed\n")
            self.assertFalse(out.exists())

    def test_passing_only_checks_unmatched_groups_before_writing(self) -> None:
        header = "compare_variant\tseed\ttag\tgroup\tcount\n"
        cases = [
            ("base\t1\t\tz\t0\n", "baseline", "tag"),
            ("guarded\t\t\tz\t1\n", "candidate", "seed, tag"),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second, out = root / "first.tsv", root / "second.tsv", root / "out.tsv"
            first.write_text(header + "base\t1\tb\ta\t0\nguarded\t1\tb\ta\t1\n")
            for invalid, side, missing in cases:
                with self.subTest(side=side):
                    second.write_text(header + invalid)
                    out.write_bytes(b"keep")
                    result = run_summary(
                        first, out, "--summary", str(second),
                        "--group-by", "group", "--pair-key", "tag",
                        *COUNT_GATE, "--passing-only", "--require-passing-group",
                    )
                    self.assertEqual(result.returncode, 1)
                    self.assertEqual(result.stdout, "")
                    self.assertEqual(
                        result.stderr, f"{second}: {side} row missing key columns: {missing}\n"
                    )
                    self.assertEqual(out.read_bytes(), b"keep")

    def test_pair_keys_use_exact_values_only_on_selected_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "out.tsv"
            summary.write_text(
                "compare_variant\tseed\tgroup\tkeep\tside\tcount\n"
                "base\t\t\tn\tb\t0\n"
                "base\t\t\ty\tc\t0\n"
                "guarded\t\t\ty\tb\t1\n"
                "other\t\t\ty\tc\t1\n"
                "base\t \t\ty\tb\t0\n"
                "guarded\t \t\ty\tc\t1\n"
                "base\t0\t\ty\tb\t0\n"
                "guarded\t0\t\ty\tc\t2\n"
                "base\t雪\t\ty\tb\t0\n"
                "guarded\t雪\t\ty\tc\t3\n"
                "base\tx\tunmatched\ty\tb\t0\n"
                "guarded\t x\tunmatched\ty\tc\t4\n",
                encoding="utf-8",
            )
            result = run_summary(
                summary, out, "--group-by", "group", "--filter", "keep=y",
                "--base-filter", "side=b", "--candidate-filter", "side=c",
                *COUNT_GATE, "--require-passing-group",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            paired, unmatched = read_tsv(out)
            self.assertEqual(paired["group"], "group=")
            self.assertEqual(paired["paired_rows"], "3")
            self.assertEqual(paired["candidate_sum"], "6")
            self.assertEqual(paired["passes_requirement"], "true")
            self.assertEqual(unmatched["paired_rows"], "0")
            self.assertEqual(unmatched["missing_baseline_rows"], "1")
            self.assertEqual(unmatched["missing_candidate_rows"], "1")
            self.assertEqual(unmatched["passes_requirement"], "false")

    def test_duplicate_pair_diagnostic_follows_sorted_group_order(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "summary.tsv"
            out = Path(tmp) / "out.tsv"
            write_tsv(
                summary,
                [
                    row("yeast", "2", "base", "0", "0", "0"),
                    row("yeast", "2", "base", "0", "0", "0"),
                    row("arabidopsis", "1", "guarded", "0", "0", "0"),
                    row("arabidopsis", "1", "guarded", "0", "0", "0"),
                ],
            )
            result = run_summary(
                summary, out,
                "--group-by", "species",
                "--pair-key", "tool",
                "--require-eval-sum-delta", "uncontained_contigs<=0",
                "--passing-only",
            )
            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stderr, "duplicate pair key: seed=1,tool=mintx\n")
            self.assertFalse(out.exists())

    def test_nonfinite_aggregates_fail_requirements(self) -> None:
        cases = [
            ("report-sum", "value>=1", ["0", "0"], ["1e308", "1e308"], "candidate_sum"),
            ("summary-sum-delta", "value<=0", ["1e308", "1e308"], ["0", "0"], "base_sum"),
            ("eval-sum-delta", "value>=0", ["0", "0"], ["1e308", "1e308"], "candidate_sum"),
            ("eval-sum-delta", "value>=0", ["-1e308"], ["1e308"], "delta_sum"),
            ("summary-sum-delta", "value<=0", ["1e308"], ["-1e308"], "delta_sum"),
            ("eval-sum-delta", "value>=0", ["-1e308", "1e308"], ["1e308", "-1e308"], "delta_mean"),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "summary.tsv"
            out = Path(tmp) / "out.tsv"
            for gate, requirement, base, candidate, field in cases:
                with self.subTest(gate=gate, field=field):
                    write_tsv(
                        summary,
                        [
                            {"seed": str(seed), "compare_variant": variant, "value": value}
                            for variant, values in [("base", base), ("guarded", candidate)]
                            for seed, value in enumerate(values)
                        ],
                    )
                    result = run_summary(
                        summary, out, f"--require-{gate}", requirement, "--require-passing-group"
                    )
                    self.assertEqual(result.returncode, 1, result.stderr)
                    self.assertEqual(result.stderr, "")
                    (item,) = read_tsv(out)
                    self.assertEqual(item["numeric_rows"], str(len(base)))
                    self.assertEqual(item[field], "")
                    self.assertEqual(item["passes_requirement"], "false")

    def test_groups_report_activity_and_eval_delta_requirements(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("arabidopsis", "1", "base", "0.80", "4", "0", "3"),
                    row("arabidopsis", "1", "guarded", "0.80", "2", "2", "1"),
                    row("yeast", "1", "base", "0.70", "3", "0", "2"),
                    row("yeast", "1", "guarded", "0.70", "4", "1", "2"),
                ],
            )

            out = root / "nested" / "delta_groups.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--baseline-variant",
                    "base",
                    "--candidate-variant",
                    "guarded",
                    "--filter",
                    "tool=mintx",
                    "--group-by",
                    "species",
                    "--pair-key",
                    "species",
                    "--pair-key",
                    "seed",
                    "--pair-key",
                    "tool",
                    "--require-report-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-eval-sum-delta",
                    "uncontained_contigs<=-1",
                    "--require-summary-sum-delta",
                    "recall_failure_completion_extend_transcripts<=-1",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            by_key = {(item["group"], item["row_type"]): item for item in rows}
            arabidopsis_eval = by_key[("species=arabidopsis", "eval_sum_delta")]
            self.assertEqual(arabidopsis_eval["requirement"], "delta<=-1")
            self.assertEqual(arabidopsis_eval["passes_requirement"], "true")
            self.assertEqual(arabidopsis_eval["base_sum"], "4")
            self.assertEqual(arabidopsis_eval["candidate_sum"], "2")
            self.assertEqual(arabidopsis_eval["delta_sum"], "-2")
            self.assertEqual(
                arabidopsis_eval["required_eval_sum_delta"],
                "uncontained_contigs<=-1",
            )
            self.assertEqual(
                arabidopsis_eval["summary_filters"],
                "--variant-delta-summary-filter species=arabidopsis",
            )

            arabidopsis_report = by_key[("species=arabidopsis", "report_sum")]
            self.assertEqual(arabidopsis_report["requirement"], "sum>=1")
            self.assertEqual(arabidopsis_report["passes_requirement"], "true")
            self.assertEqual(arabidopsis_report["candidate_sum"], "2")
            self.assertEqual(arabidopsis_report["candidate_nonzero_rows"], "1")
            self.assertEqual(
                arabidopsis_report["required_report_sum"],
                "component_path_exact_delete_pruned_paths>=1",
            )
            for item in (arabidopsis_eval, arabidopsis_report):
                self.assertEqual(item["candidate_delta_gate"], "")
                self.assertEqual(item["required_summary_sum_delta"], "")

            yeast_eval = by_key[("species=yeast", "eval_sum_delta")]
            self.assertEqual(yeast_eval["passes_requirement"], "false")
            self.assertEqual(yeast_eval["delta_sum"], "1")
            yeast_report = by_key[("species=yeast", "report_sum")]
            self.assertEqual(yeast_report["passes_requirement"], "true")

            arabidopsis_summary = by_key[("species=arabidopsis", "summary_sum_delta")]
            self.assertEqual(arabidopsis_summary["source"], "summary")
            self.assertEqual(
                arabidopsis_summary["metric"],
                "recall_failure_completion_extend_transcripts",
            )
            self.assertEqual(arabidopsis_summary["base_sum"], "3")
            self.assertEqual(arabidopsis_summary["candidate_sum"], "1")
            self.assertEqual(arabidopsis_summary["delta_sum"], "-2")
            self.assertEqual(
                arabidopsis_summary["candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                arabidopsis_summary["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(arabidopsis_summary["passes_requirement"], "true")

            yeast_summary = by_key[("species=yeast", "summary_sum_delta")]
            self.assertEqual(yeast_summary["delta_sum"], "0")
            self.assertEqual(yeast_summary["passes_requirement"], "false")

            passing = root / "passing.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--baseline-variant",
                    "base",
                    "--candidate-variant",
                    "guarded",
                    "--filter",
                    "tool=mintx",
                    "--group-by",
                    "species",
                    "--pair-key",
                    "species",
                    "--pair-key",
                    "seed",
                    "--pair-key",
                    "tool",
                    "--require-report-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-eval-sum-delta",
                    "uncontained_contigs<=-1",
                    "--require-summary-sum-delta",
                    "recall_failure_completion_extend_transcripts<=-1",
                    "--passing-only",
                    "--require-passing-group",
                    "--out",
                    str(passing),
                ],
                check=True,
            )
            passing_rows = read_tsv(passing)
            self.assertEqual({item["group"] for item in passing_rows}, {"species=arabidopsis"})

    def test_require_passing_group_fails_when_no_group_satisfies_all_requirements(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("arabidopsis", "1", "base", "0.80", "4", "0"),
                    row("arabidopsis", "1", "guarded", "0.79", "5", "2"),
                ],
            )
            out = root / "failed.tsv"
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--baseline-variant",
                    "base",
                    "--candidate-variant",
                    "guarded",
                    "--group-by",
                    "species",
                    "--pair-key",
                    "species",
                    "--pair-key",
                    "seed",
                    "--pair-key",
                    "tool",
                    "--require-report-sum",
                    "component_path_exact_delete_pruned_paths>=1",
                    "--require-eval-sum-delta",
                    "uncontained_contigs<=-1",
                    "--require-passing-group",
                    "--out",
                    str(out),
                ],
                check=False,
            )
            self.assertEqual(result.returncode, 1)
            rows = read_tsv(out)
            self.assertIn("false", {row["passes_requirement"] for row in rows})

    def test_eval_and_report_gates_replay_their_own_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary, out, replay = root / "summary.tsv", root / "groups.tsv", root / "replay.tsv"
            summary.write_text(
                "seed\tcompare_variant\tscore\teval_score\treport_score\tsummary_score\n"
                "1\tbase\t4\t5\t0\t0\n"
                "1\tguarded\t0\t8\t4\t1\n"
            )
            gate = "score>=2.0000000000000004"
            result = run_summary(
                summary, out,
                "--require-eval-sum-delta", gate,
                "--require-report-sum", gate,
                "--require-summary-sum-delta", "score<=-4",
                "--require-passing-group",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            by_source = {item["source"]: item for item in read_tsv(out)}
            self.assertEqual(
                {source: item["metric_column"] for source, item in by_source.items()},
                {"eval": "eval_score", "report": "report_score", "summary": "score"},
            )
            self.assertEqual({item["metric"] for item in by_source.values()}, {"score"})
            self.assertEqual(by_source["eval"]["required_eval_sum_delta"], gate)
            self.assertEqual(by_source["report"]["required_report_sum"], gate)
            self.assertEqual(by_source["eval"]["delta_sum"], "3")
            self.assertEqual(by_source["report"]["candidate_sum"], "4")
            self.assertEqual(by_source["summary"]["delta_sum"], "-4")

            result = subprocess.run(
                [
                    sys.executable, str(DELTAS_SCRIPT),
                    "--base-summary", str(summary), "--new-summary", str(summary),
                    "--base-summary-filter", "compare_variant=base",
                    "--new-summary-filter", "compare_variant=guarded",
                    "--summary-key", "seed", "--summary-filter-groups", str(out),
                    "--out", str(replay),
                ],
                capture_output=True, text=True, timeout=5,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            requirements = {item["row_type"]: item for item in read_tsv(replay)}
            for kind, field, value in (
                ("eval_sum_delta", "delta", "3"),
                ("report_sum", "new", "4"),
            ):
                item = requirements[f"summary_filter_group_{kind}_requirement"]
                self.assertEqual(
                    (item["metric"], item["status"], item[field]), ("score", "ok", value)
                )

    def test_eval_and_report_do_not_fall_back_on_zero_blank_or_invalid_cells(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "groups.tsv"
            for value, numeric in (("0", "1"), ("", "0"), ("bad", "0")):
                with self.subTest(value=value):
                    summary.write_text(
                        "seed\tcompare_variant\treport_score\teval_score\tscore\n"
                        "1\tbase\t0\t0\t0\n"
                        f"1\tguarded\t{value}\t{value}\t3\n"
                    )
                    result = run_summary(
                        summary, out,
                        "--require-eval-sum-delta", "score>=2",
                        "--require-report-sum", "score>=2",
                        "--require-passing-group",
                    )
                    self.assertEqual(result.returncode, 1, result.stderr)
                    self.assertEqual(result.stderr, "")
                    rows = read_tsv(out)
                    self.assertCountEqual(
                        [item["metric_column"] for item in rows], ["eval_score", "report_score"]
                    )
                    for item in rows:
                        self.assertEqual(item["numeric_rows"], numeric)
                        self.assertEqual(item["candidate_sum"], "0")
                        self.assertEqual(item["passes_requirement"], "false")

    def test_bare_fallback_and_explicit_source_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "groups.tsv"
            summary.write_text(
                "seed\tcompare_variant\tcount\teval_score\teval_eval_score\t"
                "report_score\treport_report_score\n"
                "1\tbase\t0\t0\t0\t0\t0\n"
                "1\tguarded\t1\t2\t0\t3\t0\n"
            )
            result = run_summary(
                summary, out, *COUNT_GATE,
                "--require-eval-sum-delta", "count>=1",
                "--require-eval-sum-delta", "eval_score>=2",
                "--require-report-sum", "report_score>=3",
                "--require-passing-group",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = read_tsv(out)
            self.assertCountEqual(
                [item["metric"] for item in rows], ["count", "count", "eval_score", "report_score"]
            )
            for item in rows:
                self.assertEqual(item["metric_column"], item["metric"])

    def test_only_the_requested_source_prefix_qualifies_a_metric(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "groups.tsv"
            for option, metric, column in (
                ("--require-report-sum", "eval_score", "report_eval_score"),
                ("--require-report-sum", "summary_score", "report_summary_score"),
                ("--require-eval-sum-delta", "report_score", "eval_report_score"),
                ("--require-eval-sum-delta", "summary_score", "eval_summary_score"),
            ):
                with self.subTest(option=option, metric=metric):
                    summary.write_text(
                        f"seed\tcompare_variant\t{column}\n1\tbase\t0\n1\tguarded\t3\n"
                    )
                    result = run_summary(
                        summary, out, option, f"{metric}>=3", "--require-passing-group"
                    )
                    self.assertEqual(result.returncode, 0, result.stderr)
                    [item] = read_tsv(out)
                    self.assertEqual((item["metric"], item["metric_column"]), (metric, column))
                    self.assertEqual(item["passes_requirement"], "true")

    def test_inconsistent_eval_and_report_columns_preserve_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bare, both, out = root / "bare.tsv", root / "both.tsv", root / "groups.tsv"
            bare.write_text(COUNT_TSV)
            both.write_text("compare_variant\tseed\tcount\teval_count\treport_count\n")
            for option, prefix in (
                ("--require-eval-sum-delta", "eval"),
                ("--require-report-sum", "report"),
            ):
                for first, second in ((bare, both), (both, bare)):
                    with self.subTest(option=option, first=first):
                        out.write_bytes(b"keep")
                        result = run_summary(
                            first, out, "--summary", str(second), option, "count>=1"
                        )
                        self.assertEqual(result.returncode, 1)
                        self.assertEqual(result.stdout, "")
                        for detail in (str(bare), str(both), f"{prefix}_count"):
                            self.assertIn(detail, result.stderr)
                        self.assertEqual(out.read_bytes(), b"keep")

    def test_summary_delta_prefix_fallback_round_trips_through_run_deltas(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary = Path(tmp) / "summary.tsv"
            groups_path = Path(tmp) / "groups.tsv"
            deltas = Path(tmp) / "deltas.tsv"
            summary.write_text("id\tcompare_variant\tsummary_gain\n1\tbase\t10\n1\tnew\t11\n")
            subprocess.run(
                [
                    sys.executable, str(SCRIPT),
                    "--summary", str(summary),
                    "--baseline-variant", "base",
                    "--candidate-variant", "new",
                    "--pair-key", "id",
                    "--require-summary-sum-delta", "gain>=1",
                    "--require-passing-group",
                    "--out", str(groups_path),
                ],
                check=True,
                capture_output=True,
                timeout=5,
            )
            (group,) = read_tsv(groups_path)
            self.assertEqual(group["metric"], "gain")
            self.assertEqual(group["metric_column"], "summary_gain")
            self.assertEqual(group["requirement"], "delta>=1")
            self.assertEqual(group["candidate_delta_gate"], "summary_gain>=1")
            self.assertEqual(group["required_summary_sum_delta"], "summary_gain>=1")

            result = subprocess.run(
                [
                    sys.executable, str(DELTAS_SCRIPT),
                    "--base-summary", str(summary),
                    "--new-summary", str(summary),
                    "--base-summary-filter", "compare_variant=base",
                    "--new-summary-filter", "compare_variant=new",
                    "--summary-key", "id",
                    "--summary-filter-groups", str(groups_path),
                    "--require-summary-filter-group-candidate-delta-gates",
                    "--out", str(deltas),
                ],
                capture_output=True,
                text=True,
                timeout=5,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            requirements = [
                item for item in read_tsv(deltas)
                if item["row_type"] == "aggregate_summary_sum_delta_requirement"
            ]
            self.assertCountEqual(
                [item["note"].split(";", 1)[0] for item in requirements],
                [
                    "summary_filter_group_candidate_delta_gate",
                    "summary_filter_group_required_summary_sum_delta",
                ],
            )
            for item in requirements:
                self.assertEqual(item["metric"], "summary_gain")
                self.assertEqual(item["status"], "ok")
                self.assertEqual(item["delta"], "1")

    def test_summary_delta_gates_preserve_exact_keys_and_threshold_precision(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            summary, out = Path(tmp) / "summary.tsv", Path(tmp) / "out.tsv"
            summary.write_text(
                "seed\tcompare_variant\tgain\tsummary_gain\tsummary_cost\n"
                "1\tbase\t10\t11\t0\n"
                "1\tguarded\t11\t10\t1\n"
            )
            result = run_summary(
                summary, out,
                "--require-summary-sum-delta", "gain>=1",
                "--require-summary-sum-delta", "summary_gain<=-1",
                "--require-summary-sum-delta", "cost<=1.0000000000000002",
                "--require-passing-group",
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            by_metric = {item["metric"]: item for item in read_tsv(out)}
            for metric, column, comparison in [
                ("gain", "gain", ">=1"),
                ("summary_gain", "summary_gain", "<=-1"),
                ("cost", "summary_cost", "<=1.0000000000000002"),
            ]:
                with self.subTest(metric=metric):
                    item = by_metric[metric]
                    self.assertEqual(item["metric_column"], column)
                    self.assertEqual(item["requirement"], f"delta{comparison}")
                    self.assertEqual(item["candidate_delta_gate"], f"{column}{comparison}")
                    self.assertEqual(item["required_summary_sum_delta"], f"{column}{comparison}")

    def test_summary_delta_requirement_can_be_used_without_eval_or_report_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            summary = root / "panel_summary.tsv"
            write_tsv(
                summary,
                [
                    row("arabidopsis", "1", "base", "0.80", "4", "0", "3"),
                    row("arabidopsis", "1", "guarded", "0.80", "2", "2", "1"),
                    row("yeast", "1", "base", "0.70", "3", "0", "2"),
                    row("yeast", "1", "guarded", "0.70", "4", "1", "2"),
                ],
            )

            out = root / "summary_only.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--baseline-variant",
                    "base",
                    "--candidate-variant",
                    "guarded",
                    "--group-by",
                    "species",
                    "--pair-key",
                    "species",
                    "--pair-key",
                    "seed",
                    "--pair-key",
                    "tool",
                    "--require-summary-sum-delta",
                    "recall_failure_completion_extend_transcripts<=-1",
                    "--passing-only",
                    "--require-passing-group",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual({item["row_type"] for item in rows}, {"summary_sum_delta"})
            self.assertEqual({item["group"] for item in rows}, {"species=arabidopsis"})


def run_summary(summary: Path, out: Path, *options: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--summary", str(summary),
            "--baseline-variant", "base",
            "--candidate-variant", "guarded",
            "--pair-key", "seed",
            "--out", str(out),
            *options,
        ],
        capture_output=True,
        text=True,
        timeout=5,
    )


def row(
    species: str,
    seed: str,
    variant: str,
    recall: str,
    uncontained: str,
    pruned: str,
    extend_backlog: str = "0",
) -> dict[str, str]:
    return {
        "species": species,
        "seed": seed,
        "tool": "mintx",
        "compare_variant": variant,
        "eval_full_transcript_recall": recall,
        "eval_uncontained_contigs": uncontained,
        "report_component_path_exact_delete_pruned_paths": pruned,
        "recall_failure_completion_extend_transcripts": extend_backlog,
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
